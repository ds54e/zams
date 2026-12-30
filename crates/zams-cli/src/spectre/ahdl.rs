//! Validate the selected Verilog-A translation units once, before any
//! hierarchy or analysis pass can discard their declaring cards.
mod cache;
mod classify;
mod sandbox;

use crate::{cards::CampaignSources, compile, deck::LibraryRequest, Result};
use classify::{classify, Class};
use sandbox::{relative, Files, MAX_BYTES};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    sync::{Arc, Mutex, OnceLock},
};
use zams_vams::{TokenKind, TopItem};

const MAX_DEPTH: usize = 32;
const HEADERS: [(&str, &str, &str); 2] = [
    (
        "constants.vams",
        include_str!("ahdl/constants.vams"),
        "5383e343b4273a452701bc60350f931c3050259e184d1a01c8e60f8556c1f7eb",
    ),
    (
        "disciplines.vams",
        include_str!("ahdl/disciplines.vams"),
        "802d8ab060b7d1d612990b227d33483bb5b6d3e7e8a9373d6a174eae74cf7fe9",
    ),
];

#[derive(Default, Clone)]
pub(super) struct Sources {
    deck: PathBuf,
    dir: PathBuf,
    state: Arc<Mutex<State>>,
}

#[derive(Default)]
struct State {
    files: Files,
    units: BTreeMap<String, Arc<Unit>>,
}

pub(crate) struct Module {
    pub(crate) name: String,
    pub(super) ports: usize,
    pub(super) parameters: BTreeSet<String>,
}

pub(crate) struct Unit {
    pub(crate) modules: Vec<Module>,
    pub(super) key: String,
    deck_root: PathBuf,
    dependencies: BTreeSet<PathBuf>,
    request: OnceLock<LibraryRequest>,
}

impl Unit {
    pub(crate) fn request(&self) -> Result<&LibraryRequest> {
        if let Some(request) = self.request.get() {
            return Ok(request);
        }
        let cache = compile::cache_dir(&Default::default())?;
        let request = cache::prebuilt(&cache, &self.deck_root, self)?;
        Ok(self.request.get_or_init(|| request))
    }
}

impl Sources {
    pub(super) fn set_deck(&mut self, path: &Path, dir: &Path) {
        if self.deck.as_os_str().is_empty() {
            self.deck = path.into();
            let dir = if dir.as_os_str().is_empty() {
                Path::new(".")
            } else {
                dir
            };
            self.dir = dir.into();
        }
    }

    pub(super) fn load(
        &self,
        caller: &Path,
        args: &str,
        inputs: &mut BTreeSet<PathBuf>,
        campaign: Option<&CampaignSources>,
    ) -> Result<Arc<Unit>> {
        let (file, tail) = crate::cards::include_file(args, true)?;
        if !tail.is_empty() {
            return Err("expected one Verilog-A file".into());
        }
        let file = relative(file)?;
        if !matches!(
            Path::new(&file).extension().and_then(|s| s.to_str()),
            Some("va" | "vams")
        ) {
            return Err("expected a .va or .vams source file".into());
        }
        let mut state = self
            .state
            .lock()
            .map_err(|_| "AHDL source cache unavailable")?;
        let State { files, units } = &mut *state;
        if files.root.as_os_str().is_empty() {
            files.root = zams_api::clean_canonicalize(&self.dir)?;
        }
        let root = if caller == self.deck {
            file
        } else {
            // Spectre includes already carry canonical physical origins.
            let dir = caller
                .parent()
                .and_then(|dir| crate::canonical_relative(dir, &files.root))
                .ok_or("ahdl_include origin outside the pinned deck root")?;
            relative(dir.join(file).to_str().ok_or("non-UTF-8 AHDL path")?)?
        };
        let unit = match units.entry(root) {
            std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let unit = Translation::read(entry.key(), files, campaign)?;
                entry.insert(Arc::new(unit))
            }
        };
        inputs.extend(unit.dependencies.iter().cloned());
        Ok(unit.clone())
    }
}

// One translation can reach a subset of the deck's snapshots. Only its
// transitive inputs belong in this key, even when roots share headers.
#[derive(Default)]
struct Translation {
    closure: BTreeMap<String, Arc<[u8]>>,
    dependencies: BTreeSet<PathBuf>,
    stack: Vec<String>,
    constants: bool,
    text: String,
    expanded: usize,
}

impl Translation {
    fn read(root: &str, files: &mut Files, campaign: Option<&CampaignSources>) -> Result<Unit> {
        for (name, source, pin) in HEADERS {
            if compile::digest(source.replace("\r\n", "\n").as_bytes())? != pin {
                return Err(format!("invalid built-in SHA-256 for {name}").into());
            }
        }
        let mut translation = Self::default();
        translation.expand(root, files, campaign)?;
        let ast = zams_vams::parse_vams(&translation.text)
            .map_err(|ds| crate::deck::vams_diagnostics(Path::new(root), ds))?;
        match classify(&ast) {
            Class::Unsupported => return Err("Unsupported Verilog-A construct or module".into()),
            Class::VamsEventDriven => {
                return Err("VamsEventDriven requires an event-driven backend".into())
            }
            Class::OsdiCompatible => (),
        }
        let diagnostics = zams_vams::lint_source(
            &ast,
            zams_vams::LintConfig {
                strict_discontinuity: false,
            },
        )
        .into_iter()
        .filter(|d| d.severity == zams_vams::Severity::Error)
        .collect::<Vec<_>>();
        if !diagnostics.is_empty() {
            return Err(crate::deck::vams_diagnostics(Path::new(root), diagnostics).into());
        }
        let mut modules = Vec::new();
        for item in ast.items {
            if let TopItem::Module(m) = item {
                if !zams_solve::SpiceTemplate::spectre_circuit_name(&m.name) {
                    return Err(format!("invalid Spectre module name {}", m.name).into());
                }
                modules.push(Module {
                    name: m.name,
                    ports: m.ports.len(),
                    parameters: m
                        .params
                        .into_iter()
                        .filter(|p| !p.local)
                        .map(|p| p.name.to_ascii_lowercase())
                        .collect(),
                });
            }
        }
        Ok(Unit {
            key: cache::key(root, &translation.closure, cache::RECIPE)?,
            modules,
            dependencies: translation.dependencies,
            deck_root: files.root.clone(),
            request: OnceLock::new(),
        })
    }

    fn header(
        &mut self,
        path: &str,
        files: &mut Files,
        campaign: Option<&CampaignSources>,
    ) -> Result<bool> {
        let leaf = path.rsplit('/').next().unwrap_or(path);
        let Some((name, _, pin)) = HEADERS.into_iter().find(|h| h.0 == leaf) else {
            return Ok(false);
        };
        // Neither the including directory nor the deck may override a
        // standard header. An identical copy contributes only the virtual pin.
        for candidate in [path, name] {
            if let Some(bytes) = files.read(candidate, true, campaign)? {
                if compile::digest(&bytes[..])? != pin {
                    return Err(format!("{candidate}: shadowed {name} SHA-256 mismatch").into());
                }
                self.dependencies.insert(files.root.join(candidate));
            }
            if path == name {
                break;
            }
        }
        // The parser implements the electrical discipline and access functions.
        self.constants |= name == "constants.vams";
        Ok(true)
    }

    fn expand(
        &mut self,
        path: &str,
        files: &mut Files,
        campaign: Option<&CampaignSources>,
    ) -> Result<()> {
        if self.stack.len() > MAX_DEPTH {
            return Err(format!("Verilog-A include depth exceeds {MAX_DEPTH} at {path}").into());
        }
        if self.stack.iter().any(|file| file == path) {
            return Err(format!("cyclic Verilog-A include at {path}").into());
        }
        if self.header(path, files, campaign)? {
            return Ok(());
        }
        let bytes = files
            .read(path, false, campaign)?
            .ok_or("missing Verilog-A source")?;
        if bytes.contains(&0) {
            return Err(format!("{path}: NUL in AHDL source").into());
        }
        self.dependencies.insert(files.root.join(path));
        self.closure.insert(path.to_owned(), bytes.clone());
        // Also bound expansion of a small graph with repeated include edges.
        self.expanded += bytes.len().max(1);
        if self.expanded > MAX_BYTES {
            return Err("Verilog-A include expansion exceeds 64 MiB".into());
        }
        let text = std::str::from_utf8(&bytes)
            .map_err(|_| format!("{path}: expected UTF-8 source"))?
            .trim_start_matches('\u{feff}');
        self.stack.push(path.to_owned());
        let mut start = 0;
        if text.contains('`') {
            // A directive token consumes its entire line. Lex standard numeric
            // macros as identifiers of identical width so multiple occurrences
            // in one expression retain their original byte offsets.
            let masked = text.replace("`M_", "$M_").replace("`P_", "$P_");
            let tokens = zams_vams::tokenize(&masked)
                .map_err(|ds| crate::deck::vams_diagnostics(Path::new(path), ds))?;
            for token in tokens {
                let span = token.span;
                let raw = &text[span.start..span.end];
                match token.kind {
                    TokenKind::Directive { name, rest } if name == "include" => {
                        let at = |e| format!("{path}:{}: {e}", span.line);
                        let (file, tail) = crate::cards::include_file(&rest, true).map_err(at)?;
                        if !rest.starts_with('"')
                            || !tail.is_empty()
                            || raw.contains("`M_")
                            || raw.contains("`P_")
                        {
                            return Err(format!(
                                "{path}:{}: expected `include \"file\"",
                                span.line
                            )
                            .into());
                        }
                        let file = relative(file).map_err(at)?;
                        let child = path
                            .rsplit_once('/')
                            .map_or_else(|| file.clone(), |(dir, _)| format!("{dir}/{file}"));
                        self.text.push_str(&text[start..span.start]);
                        self.expand(&child, files, campaign).map_err(at)?;
                    }
                    TokenKind::Directive { name, .. } => {
                        return Err(format!(
                            "{path}:{}: unsupported Verilog-A directive or macro `{name}",
                            span.line
                        )
                        .into());
                    }
                    TokenKind::Ident(_) if raw.contains('`') => {
                        let value = HEADERS[0]
                            .1
                            .lines()
                            .find_map(|line| {
                                let (name, value) =
                                    line.strip_prefix("`define ")?.split_once(' ')?;
                                (self.constants && raw.strip_prefix('`') == Some(name))
                                    .then_some(value)
                            })
                            .ok_or_else(|| {
                                format!("{path}:{}: unsupported macro {raw}", span.line)
                            })?;
                        self.text.push_str(&text[start..span.start]);
                        self.text.push_str(value);
                    }
                    _ => continue,
                }
                start = span.end;
            }
        }
        self.text.push_str(&text[start..]);
        self.stack.pop();
        Ok(())
    }
}

#[cfg(test)]
mod tests;
