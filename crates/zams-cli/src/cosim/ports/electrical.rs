//! Common, bounded electrical boundary syntax. Resolve capacitance from
//! literal driver arguments before constructing the analog circuit.
use super::{boundary, hierarchy, sv_name, tokens, BTreeMap, BTreeSet, Result};
use crate::cosim::{Flags, HdlProject};
use std::{
    path::{Path, PathBuf},
    sync::Arc,
};

pub(crate) struct Pad {
    pub cap: f64,
    pub relative: bool,
    pub reads_pad_voltage: bool,
    pub passive_receivers: Arc<BTreeSet<String>>,
}

fn location(path: &Path, src: &str, word: &str) -> String {
    let offset = word.as_ptr() as usize - src.as_ptr() as usize;
    let line = 1 + src[..offset].bytes().filter(|&b| b == b'\n').count();
    format!("{}:{line}", path.display())
}

// Splice headers into the enclosing module for the syntax checks, retaining
// the original source of each token for diagnostics.
struct Source {
    path: PathBuf,
    text: String,
    headers: Vec<(usize, Source)>,
}

#[derive(Default)]
struct Scanner {
    dirs: Vec<PathBuf>,
    stack: Vec<PathBuf>,
    eenet: bool,
    unsupported: Option<String>,
}

impl Scanner {
    fn sources(flags: &Flags, includes: &[PathBuf]) -> Result<Vec<Source>> {
        let project = HdlProject::read(flags, includes)?;
        let paths = project
            .paths(crate::cosim::Language::Sv)
            .iter()
            .map(|p| zams_api::clean_canonicalize(p))
            .collect::<std::io::Result<Vec<_>>>()?;
        let mut scan = Self {
            dirs: project.includes,
            ..Self::default()
        };
        crate::cosim::filelist::add_source_dirs(&mut scan.dirs, &paths);
        let sources = paths
            .into_iter()
            .map(|path| scan.read(path))
            .collect::<Result<_>>()?;
        // Other designs can still rely on backend-specific preprocessing.
        if scan.eenet {
            if let Some(error) = scan.unsupported {
                return Err(error.into());
            }
            for (name, value) in project.defines.iter().filter_map(|d| d.split_once('=')) {
                if let Some(word) = tokens(value)
                    .into_iter()
                    .find(|w| matches!(*w, "bind" | "force" | "alias" | "tran"))
                {
                    return Err(format!(
                        "COSIM-SV-UNSUPPORTED: --define {name}: {word} is unsupported with EEnet"
                    )
                    .into());
                }
            }
        }
        Ok(sources)
    }

    fn header(&mut self, path: &Path, operand: &str) -> Result<Option<Source>> {
        let name = operand
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .ok_or("expected a quoted include path")?;
        let file = path
            .parent()
            .into_iter()
            .chain(self.dirs.iter().map(PathBuf::as_path))
            .map(|dir| dir.join(name))
            .find(|file| file.is_file())
            .ok_or("header not found")?;
        let file = zams_api::clean_canonicalize(&file)?;
        if self.stack.contains(&file) {
            // A guarded include can refer back to an enclosing file.
            return Ok(None);
        }
        if self.stack.len() >= 64 {
            return Err("include nesting exceeds 64 files".into());
        }
        self.read(file).map(Some)
    }

    fn read(&mut self, path: PathBuf) -> Result<Source> {
        let text = super::read_sv(&path)?;
        let mut headers = Vec::new();
        self.stack.push(path.clone());
        let words = tokens(&text);
        self.eenet |= words.contains(&"EEnet");
        // A bind target can itself be a macro. Reject the keyword regardless
        // of the operand, even outside the selected top.
        if let Some(&word) = words.iter().find(|&&w| w == "bind") {
            self.unsupported.get_or_insert_with(|| {
                format!(
                    "COSIM-SV-UNSUPPORTED: {}: COSIM-UDN-DRIVER: bind is unsupported with EEnet",
                    location(&path, &text, word)
                )
            });
        }
        for (i, pair) in words.windows(2).enumerate() {
            if pair != ["`", "include"] {
                continue;
            }
            let operand = words.get(i + 2).copied().unwrap_or_default();
            match self.header(&path, operand) {
                Ok(Some(header)) => headers.push((i, header)),
                Ok(None) => (),
                Err(e) => {
                    self.unsupported.get_or_insert_with(|| {
                        format!(
                            "COSIM-SV-UNSUPPORTED: {}: cannot scan `include {operand}: {e}",
                            location(&path, &text, pair[0])
                        )
                    });
                }
            }
        }
        self.stack.pop();
        Ok(Source {
            path,
            text,
            headers,
        })
    }
}

impl Source {
    fn append<'a>(&'a self, unit: &mut Vec<&'a str>, files: &mut Vec<(&'a Path, &'a str)>) {
        files.push((&self.path, &self.text));
        let words = tokens(&self.text);
        let mut start = 0;
        for (i, header) in &self.headers {
            unit.extend_from_slice(&words[start..*i]);
            header.append(unit, files);
            start = i + 3;
        }
        unit.extend_from_slice(&words[start..]);
    }
}

fn units<'a>(sources: &'a [Source], files: &mut Vec<(&'a Path, &'a str)>) -> Vec<Vec<&'a str>> {
    sources
        .iter()
        .map(|source| {
            let mut unit = Vec::new();
            source.append(&mut unit, files);
            unit
        })
        .collect()
}

fn origin(files: &[(&Path, &str)], word: &str) -> String {
    let &(path, src) = files
        .iter()
        .find(|(_, src)| src.as_bytes().as_ptr_range().contains(&word.as_ptr()))
        .expect("token belongs to an electrical source");
    location(path, src, word)
}

fn identifiers<'a>(words: &'a [&'a str]) -> impl Iterator<Item = &'a str> {
    words
        .iter()
        .copied()
        .filter(|w| w.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '_' | '\\')))
        .map(sv_name)
}

fn plain_name(word: &str) -> bool {
    word.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
}

// Accept only side-effect-free expressions we can consume in full. In
// particular a user function may write a global or an output argument.
fn simple_expr(mut words: &[&str]) -> bool {
    let mut operand = true;
    let mut depth = 0;
    while let Some((&word, rest)) = words.split_first() {
        words = rest;
        match (operand, word) {
            (true, "!" | "~") => continue,
            (true, "$bitstoreal" | "$realtobits") if rest.starts_with(&["("]) => continue,
            (true, "(") => {
                depth += 1;
                continue;
            }
            (false, ")") if depth > 0 => {
                depth -= 1;
                continue;
            }
            (true, w) if plain_name(w) => (),
            (true, w) if w.parse::<u64>().is_ok() => {
                if let [".", fraction, tail @ ..] = rest {
                    if fraction.parse::<u64>().is_err() {
                        return false;
                    }
                    words = tail;
                }
            }
            (false, "&" | "|" | "^" | "+" | "-" | "*" | "/" | "<" | ">") => (),
            (false, "=" | "!") if rest.starts_with(&["="]) => words = &rest[1..],
            _ => return false,
        }
        operand = !operand;
    }
    !operand && depth == 0
}

// Only the declared name is exempt. Initializers, dimensions with signal
// references and more complex declarations must not hide a use.
fn declared_signal<'a>(part: &[&'a str]) -> Option<&'a str> {
    let (&name, kind) = part.split_last()?;
    let kind = match kind {
        ["input" | "output", rest @ ..] => rest,
        _ => kind,
    };
    let kind = match kind {
        [ty @ .., "[", msb, ":", lsb, "]"]
            if msb.parse::<u64>().is_ok() && lsb.parse::<u64>().is_ok() =>
        {
            ty
        }
        _ => kind,
    };
    (plain_name(name) && (super::logic_kind(kind) || kind == ["real"])).then_some(name)
}

// Prove passivity from complete use coverage, never from the absence of
// a known path to a driver. Propagate every unclassified use (including
// electrical constructors) back through all simple assignments.
fn passive_receivers<'a>(words: &[&'a str], units: &[Vec<&'a str>]) -> BTreeSet<String> {
    let mut ports = BTreeSet::new();
    let mut pending = Vec::new();
    // Macro expansion can introduce references absent from the token stream.
    // A child can also use a hierarchical reference back into the DUT.
    for unit in units {
        for pair in unit.windows(2) {
            match pair {
                ["`", "timescale" | "default_nettype"] => (),
                ["`", _] => return ports,
                [".", name] => pending.push(sv_name(name)),
                _ => (),
            }
        }
    }
    let header = match words {
        [_, "automatic" | "static", _, tail @ ..] | [_, _, tail @ ..] => {
            super::after_header_imports_and_parameters(tail)
        }
        _ => return ports,
    };
    let Some(header) = header.strip_prefix(&["("]) else {
        return ports;
    };
    let end = boundary(header, &[")"]);
    let [")", ";", body @ ..] = &header[end..] else {
        return ports;
    };
    let mut fields = &header[..end];
    while !fields.is_empty() {
        let (part, tail) = fields.split_at(boundary(fields, &[","]));
        if let Some(name) = declared_signal(part) {
            ports.insert(name.to_owned());
        } else {
            pending.extend(identifiers(part));
        }
        fields = tail.get(1..).unwrap_or_default();
    }

    let mut inputs = BTreeMap::<_, Vec<_>>::new();
    // Skip only complete, unconditional module items. Everything in the
    // gaps (including nested statements) is a potential feedback use.
    let mut offset = 0;
    for start in hierarchy::module_items(body) {
        let item = &body[start..];
        // A subroutine can contain procedural assign without begin/end.
        if matches!(item[0], "function" | "task" | "class") {
            break;
        }
        if !matches!(
            item[0],
            "assign" | "wire" | "logic" | "reg" | "bit" | "real" | "tri"
        ) {
            continue;
        }
        let Some(end) = item.iter().position(|&w| w == ";") else {
            break;
        };
        match &item[..end] {
            ["assign", dst, "=", rhs @ ..] if plain_name(dst) && simple_expr(rhs) => {
                inputs.entry(*dst).or_default().extend(identifiers(rhs));
            }
            ["assign", ..] => continue,
            decl => {
                if decl
                    .split(|&w| w == ",")
                    .any(|part| declared_signal(part).is_none())
                {
                    continue;
                }
            }
        }
        pending.extend(identifiers(&body[offset..start]));
        offset = start + end + 1;
    }
    pending.extend(identifiers(&body[offset..]));
    while let Some(name) = pending.pop() {
        ports.remove(name);
        if let Some(deps) = inputs.remove(name) {
            pending.extend(deps);
        }
    }
    ports
}

pub(crate) fn electrical(
    flags: &Flags,
    includes: &[PathBuf],
    shapes: &BTreeMap<String, usize>,
) -> Result<BTreeMap<String, Pad>> {
    let mut result = BTreeMap::new();
    let sources = Scanner::sources(flags, includes)?;
    let mut files = Vec::new();
    let units = units(&sources, &mut files);
    for all in &units {
        let modules = hierarchy::modules(all);
        let top = flags
            .get("--top")
            .map(String::as_str)
            .or_else(|| (modules.len() == 1).then(|| *modules.keys().next().unwrap()));
        let Some(top) = top else { continue };
        let Some(&Some(words)) = modules.get(top) else {
            continue;
        };
        let mut passive = None;
        for (name, &size) in shapes {
            let unsupported = |word: &str| {
                let at = origin(&files, word);
                format!("COSIM-SV-UNSUPPORTED: {at}: COSIM-UDN-DRIVER: {name}: unsupported electrical boundary near {word}")
            };
            let imported = all
                .windows(4)
                .any(|w| w == ["zams_norton_pkg", ":", ":", "*"]);
            let Some(pos) = words.iter().position(|w| sv_name(w) == name) else {
                continue;
            };
            // An ANSI declaration can carry its direction and type across commas.
            let before = &words[..pos];
            let header = if before.last() == Some(&",") {
                let start = before
                    .iter()
                    .rposition(|w| matches!(*w, "input" | "inout" | "output"))
                    .unwrap_or(0);
                before[start..]
                    .iter()
                    .position(|w| matches!(*w, "EEnet" | "norton_net" | "interconnect"))
                    .map_or(before, |n| &before[..=start + n])
            } else {
                before
            };
            let ee = header.ends_with(&["EEnet"]);
            if let Some(&word) = header
                .iter()
                .rev()
                .take_while(|&&w| w != "," && w != "(")
                .find(|&&w| w == "EE_pkg")
            {
                return Err(unsupported(word).into());
            }
            if ee
                && header.ends_with(&[":", ":", "EEnet"])
                && !header.ends_with(&["zams_norton_pkg", ":", ":", "EEnet"])
            {
                return Err(unsupported(words[pos]).into());
            }
            if ee && !header.ends_with(&["zams_norton_pkg", ":", ":", "EEnet"]) && !imported {
                return Err(unsupported(words[pos]).into());
            }
            if let Some(&word) = all
                .windows(2)
                .find(|w| w[0] == "nettype" || (w[0] == "import" && w[1] == "EE_pkg"))
                .map(|w| &w[0])
            {
                return Err(unsupported(word).into());
            }
            if let Some(&word) = words.iter().find(|&&w| w == "EE_pkg") {
                return Err(unsupported(word).into());
            }
            if !ee && !header.ends_with(&["norton_net"]) && !header.ends_with(&["interconnect"]) {
                if !matches!(header.last(), Some(&"wire" | &"]"))
                    && header
                        .iter()
                        .rev()
                        .take_while(|&&w| w != "," && w != "(")
                        .any(|&w| w == "inout")
                {
                    return Err(unsupported(words[pos]).into());
                }
                continue;
            }
            if ee {
                // A generated child can connect the pad without naming it.
                if let Some(w) = words.windows(2).find(|w| *w == [".", "*"]) {
                    return Err(unsupported(w[0]).into());
                }
                // The harness instantiates the selected top as "dut".
                for unit in &units {
                    if let Some(w) = unit.windows(3).find(|w| {
                        (sv_name(w[0]) == top || sv_name(w[0]) == "dut")
                            && w[1] == "."
                            && sv_name(w[2]) == name
                    }) {
                        return Err(unsupported(w[0]).into());
                    }
                }
            }
            let mut caps = vec![Vec::new(); size.max(1)];
            let mut relative = vec![false; caps.len()];
            let mut reads_pad_voltage = vec![false; caps.len()];
            for (i, &word) in words.iter().enumerate().skip(pos + 1) {
                if sv_name(word) != name {
                    continue;
                }
                let prev = &words[..i];
                let tail = &words[i + 1..];
                let (select, tail) = if let ["[", k, "]", tail @ ..] = tail {
                    (*k, tail)
                } else {
                    ("0", tail)
                };
                let index = select.parse::<usize>().ok();
                if matches!(tail, [".", "V" | "G" | "J", ..])
                    && (!matches!(tail, [".", _, "=", ..])
                        || matches!(tail, [".", _, "=", "=", ..]))
                {
                    if tail[1] == "V" {
                        for (k, read) in reads_pad_voltage.iter_mut().enumerate() {
                            *read |= index.is_none_or(|idx| idx == k);
                        }
                    }
                    continue;
                }
                // Native Norton interconnects can collect child contributions.
                // Portable Norton lowering checks its own connection limits.
                if !ee
                    && matches!(prev.last(), Some(&"(" | &"," | &"."))
                    && matches!(tail.first(), Some(&")" | &"," | &"("))
                {
                    continue;
                }
                if !prev.ends_with(&["assign"])
                    || (ee
                        && size == 0
                        && !hierarchy::module_items(words).any(|start| start + 1 == i))
                {
                    return Err(unsupported(word).into());
                }
                let Some(rhs) = tail.strip_prefix(&["="]) else {
                    return Err(unsupported(word).into());
                };
                let call = rhs
                    .strip_prefix(&["zams_norton_pkg", ":", ":"])
                    .unwrap_or(rhs);
                if call.get(boundary(call, &["?", ";"])) == Some(&"?") {
                    // reject_struct_conditionals checks native Xezim support
                    // after backend selection. EEnet needs a fixed constructor.
                    if !ee {
                        continue;
                    }
                    return Err(format!("{}: COSIM-UDN-TERNARY", unsupported(word)).into());
                }
                let [ctor @ ("ee_supply" | "ee_abs" | "norton_thv" | "norton_isrc" | "norton_pair"), "(", args @ ..] =
                    call
                else {
                    return Err(unsupported(word).into());
                };
                let end = boundary(args, &[")"]);
                if !args[end..].starts_with(&[")", ";"]) {
                    return Err(unsupported(word).into());
                }
                if ee && *ctor == "norton_pair" {
                    return Err(unsupported(word).into());
                }
                if !ctor.starts_with("ee_") {
                    continue;
                }
                if !ee {
                    return Err(unsupported(word).into());
                }
                let mut fields = &args[..end];
                for _ in 0..3 {
                    fields = fields
                        .get(boundary(fields, &[","]) + 1..)
                        .ok_or_else(|| unsupported(word))?;
                }
                let cap = fields.concat().replace('_', "").parse::<f64>().ok()
                    .filter(|v| v.is_finite() && *v >= 0.)
                    .ok_or_else(|| format!(
                        "COSIM-EE-CAP: {}: {name} requires a fixed, nonnegative capacitance literal",
                        origin(&files, word)
                    ))?;
                // The host stamps one capacitor per assignment per pad.
                // Additional driver slots depend on SV elaboration.
                if cap > 0. && !super::lower::slot_loops(words, i - 1, select)?.is_empty() {
                    return Err(format!(
                        "COSIM-EE-CAP: {}: {name}: generate loop may repeat nonzero capacitance on one pad",
                        origin(&files, word)
                    ).into());
                }
                for k in 0..caps.len() {
                    if index.is_none_or(|idx| idx == k) {
                        caps[k].push(cap);
                        relative[k] |= *ctor == "ee_supply";
                    }
                }
            }
            if ee {
                let passive =
                    passive.get_or_insert_with(|| Arc::new(passive_receivers(words, &units)));
                for (i, c) in caps.into_iter().enumerate() {
                    let key = if size == 0 {
                        name.clone()
                    } else {
                        format!("{name}[{i}]")
                    };
                    let cap = zams_solve::norton_sum(c);
                    if !cap.is_finite() {
                        return Err(format!("COSIM-EE-CAP: sum overflows on {key}").into());
                    }
                    result.insert(
                        key,
                        Pad {
                            cap,
                            relative: relative[i],
                            reads_pad_voltage: reads_pad_voltage[i],
                            passive_receivers: passive.clone(),
                        },
                    );
                }
            }
        }
    }
    Ok(result)
}

pub(super) fn screen_foreign(
    flags: &Flags,
    includes: &[PathBuf],
    mapped: &super::Mappings<'_>,
) -> Result<()> {
    let sources = Scanner::sources(flags, includes)?;
    let mut files = Vec::new();
    for all in units(&sources, &mut files) {
        let modules = hierarchy::modules(&all);
        for (name, words) in modules {
            if flags.get("--top").is_some_and(|s| s != name) {
                continue;
            }
            let Some(words) = words else { continue };
            for w in words.windows(3) {
                if let ["inout", ty, pin] = w {
                    if !matches!(
                        *ty,
                        "wire"
                            | "logic"
                            | "reg"
                            | "tri"
                            | "bit"
                            | "["
                            | "interconnect"
                            | "EEnet"
                            | "norton_net"
                            | "zams_norton_pkg"
                    ) && (mapped.contains_key(*pin)
                        || *pin == ":" && words.iter().any(|n| mapped.contains_key(*n)))
                    {
                        return Err(format!(
                            "COSIM-SV-UNSUPPORTED: {}: foreign electrical nettype {ty}",
                            origin(&files, ty)
                        )
                        .into());
                    }
                }
            }
        }
    }
    Ok(())
}
