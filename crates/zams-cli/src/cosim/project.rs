//! HDL units retain compilation order. Only SystemVerilog participates in SV
//! preprocessing, port discovery and source rewriting.
use super::{filelist, Backend, DigitalBackend, Flags, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use zams_cli::cosim_config::reader::Json;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Language {
    Sv,
    Vhdl,
    Veryl,
}

impl Language {
    pub fn of(path: &Path) -> Self {
        match path
            .extension()
            .and_then(|s| s.to_str())
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            Some("vhd" | "vhdl") => Self::Vhdl,
            Some("veryl") => Self::Veryl,
            _ if path.ends_with("Veryl.toml") => Self::Veryl,
            _ => Self::Sv,
        }
    }
}

#[derive(Clone, Debug)]
pub(super) struct DigitalUnit {
    pub language: Language,
    pub path: PathBuf,
}

#[derive(Clone, Debug)]
pub(super) struct TopRef {
    pub language: Language,
    pub name: String,
}

#[derive(Clone, Debug)]
pub(super) struct HdlProject {
    pub units: Vec<DigitalUnit>,
    pub top: TopRef,
    pub bindings: Bindings,
    pub includes: Vec<PathBuf>,
    pub defines: Vec<String>,
    pub filelists: Vec<PathBuf>,
}

impl HdlProject {
    pub fn read(flags: &Flags, includes: &[PathBuf]) -> Result<Self> {
        let mut list = match flags.get("-f") {
            Some(path) => filelist::FileList::read(Path::new(path))?,
            None => filelist::FileList::default(),
        };
        list.includes.extend_from_slice(includes);
        if let Some(values) = flags.get("--define") {
            list.defines.extend(values.split('\0').map(str::to_owned));
        }
        let mut units: Vec<_> = list
            .sources
            .into_iter()
            .chain(flags.get("vhdl").map(PathBuf::from))
            .map(|path| DigitalUnit {
                language: Language::of(&path),
                path,
            })
            .collect();
        if let Some(path) = flags.get("--sv").map(PathBuf::from) {
            // An explicit SV source can have an arbitrary filename. VHDL
            // dependencies are always identified by their extension.
            units.push(DigitalUnit {
                language: if Language::of(&path) == Language::Vhdl {
                    Language::Vhdl
                } else {
                    Language::Sv
                },
                path,
            });
        }
        if let Some(path) = flags.get("--veryl") {
            units.push(DigitalUnit {
                language: Language::Veryl,
                path: path.into(),
            });
        }
        let name = flags.get("--top").cloned().unwrap_or_default();
        let language = if units.iter().any(|u| u.language == Language::Sv) {
            Language::Sv
        } else {
            units.first().map_or(Language::Sv, |u| u.language)
        };
        Ok(Self {
            units,
            top: TopRef { language, name },
            bindings: Bindings::default(),
            includes: list.includes,
            defines: list.defines,
            filelists: list.filelists,
        })
    }

    pub fn paths(&self, language: Language) -> Vec<PathBuf> {
        self.units
            .iter()
            .filter(|u| u.language == language)
            .map(|u| u.path.clone())
            .collect()
    }

    pub fn has(&self, language: Language) -> bool {
        self.units.iter().any(|u| u.language == language)
    }

    pub fn validate(&self, id: BackendId) -> Result<()> {
        for unit in &self.units {
            if !id.languages().contains(&unit.language) {
                return Err(crate::outcome::input(format!(
                    "COSIM-HDL-UNSUPPORTED: {} does not support {} source {}{}",
                    id.name(),
                    match unit.language {
                        Language::Sv => "SystemVerilog",
                        Language::Veryl => "Veryl",
                        Language::Vhdl => "VHDL",
                    },
                    unit.path.display(),
                    if unit.language == Language::Vhdl {
                        ". Use Xezim for SV-top VHDL"
                    } else {
                        ""
                    }
                )));
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum BackendId {
    Icarus,
    Xezim,
    Verilator,
    Celox,
    VerylRunner,
    Cmd,
    SvCmd,
}

impl BackendId {
    pub fn controller(name: &str) -> Self {
        match name {
            "celox" => Self::Celox,
            "veryl" => Self::VerylRunner,
            "cmd" => Self::Cmd,
            _ => unreachable!("validated V4 controller"),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Icarus => "icarus",
            Self::Xezim => "xezim",
            Self::Verilator => "verilator",
            Self::Celox => "celox",
            Self::VerylRunner => "veryl",
            Self::Cmd => "cmd",
            Self::SvCmd => "sv-cmd",
        }
    }

    fn languages(self) -> &'static [Language] {
        use Language::*;
        match self {
            Self::Xezim => &[Sv, Vhdl],
            Self::Icarus | Self::Verilator | Self::SvCmd => &[Sv],
            Self::Celox => &[Sv, Veryl],
            Self::VerylRunner => &[Veryl],
            // A custom V4 peer supplies its own language adapter.
            Self::Cmd => &[Sv, Veryl, Vhdl],
        }
    }
}

impl Backend {
    pub fn id(&self) -> BackendId {
        match self {
            Self::Sv(DigitalBackend::Icarus(_)) => BackendId::Icarus,
            Self::Sv(DigitalBackend::Xezim(_)) => BackendId::Xezim,
            Self::Sv(DigitalBackend::Cmd(_)) => BackendId::SvCmd,
            Self::Verilator(_) => BackendId::Verilator,
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) enum InputBinding {
    Connect,
    Tie(String),
    Open,
    UseDefault,
}

#[derive(Clone, Default, Debug)]
pub(super) struct Bindings(pub BTreeMap<String, InputBinding>);

impl Bindings {
    pub fn json(&self) -> String {
        let rows = self
            .0
            .iter()
            .map(|(port, binding)| {
                let kind = match binding {
                    InputBinding::Connect => "connect",
                    InputBinding::Tie(_) => "tie",
                    InputBinding::Open => "open",
                    InputBinding::UseDefault => "use_default",
                };
                let value = match binding {
                    InputBinding::Tie(v) => format!(",\"value\":{}", crate::quoted(v)),
                    _ => String::new(),
                };
                format!(
                    r#"{{"port":{},"kind":"{kind}"{value}}}"#,
                    crate::quoted(port)
                )
            })
            .collect::<Vec<_>>();
        format!("[{}]", rows.join(","))
    }
}

#[derive(Default)]
pub(super) struct InputPolicy {
    unmapped_open: bool,
    open: Vec<String>,
    defaults: Vec<String>,
    ties: BTreeMap<String, String>,
}

impl InputPolicy {
    pub fn parse(j: &mut Json<'_>) -> Result<Self> {
        let mut policy = Self::default();
        j.object(|key, j| {
            match key {
                "unmapped" => {
                    policy.unmapped_open = match j.string()?.as_str() {
                        "error" => false,
                        "open" => true,
                        _ => return Err("bindings.unmapped expects error or open".into()),
                    }
                }
                "open" => policy.open = j.array(|j| j.string())?,
                "use_default" => policy.defaults = j.array(|j| j.string())?,
                "tie" => j.object(|name, j| {
                    let literal = if j.rest().starts_with('"') {
                        j.string()?
                    } else {
                        j.number()?.to_owned()
                    };
                    if !constant(&literal) {
                        return Err(format!(
                            "COSIM-INPUT-TIE: expected an integer or SV bit literal for {name}"
                        )
                        .into());
                    }
                    policy.ties.insert(name.to_owned(), literal);
                    Ok(())
                })?,
                _ => return Err(format!("unknown input binding field {key}").into()),
            }
            Ok(())
        })?;
        Ok(policy)
    }

    pub fn resolve(
        &self,
        top: &TopRef,
        inputs: &BTreeSet<&str>,
        defaults: &BTreeSet<&str>,
        connected: &BTreeSet<&str>,
        backend: BackendId,
    ) -> Result<Bindings> {
        use InputBinding::*;
        let mut result = Bindings::default();
        let mut assign = |name: &str, binding: InputBinding| -> Result<()> {
            let pin = format!("{}.{name}", top.name);
            if !inputs.contains(name) {
                return Err(format!("COSIM-INPUT-UNKNOWN: no input {pin}").into());
            }
            let default = defaults.contains(name);
            match binding {
                UseDefault if !default => {
                    return Err(format!("COSIM-INPUT-DEFAULT: {pin} has no default").into())
                }
                Open if top.language == Language::Vhdl && !default => {
                    return Err(
                        format!("COSIM-INPUT-OPEN: VHDL input {pin} requires a default").into(),
                    )
                }
                Open if top.language == Language::Sv && default && backend != BackendId::Xezim => {
                    return Err(format!(
                        "COSIM-INPUT-OPEN: {} cannot guarantee an open defaulted input {pin}",
                        backend.name()
                    )
                    .into())
                }
                UseDefault if backend == BackendId::Verilator => {
                    return Err(format!(
                        "COSIM-INPUT-DEFAULT: Verilator cannot preserve the default for {pin}"
                    )
                    .into())
                }
                _ => (),
            }
            if matches!(binding, Open | Tie(_)) && top.language == Language::Sv {
                super::map::identifier(name)?;
            }
            if result.0.insert(name.into(), binding).is_some() {
                return Err(format!("COSIM-INPUT-DUPLICATE: multiple bindings for {pin}").into());
            }
            Ok(())
        };
        for name in inputs.intersection(connected) {
            assign(name, Connect)?;
        }
        for (name, value) in &self.ties {
            assign(name, Tie(value.clone()))?;
        }
        for name in &self.defaults {
            assign(name, UseDefault)?;
        }
        for pattern in &self.open {
            let bulk = pattern.contains(['*', '?']);
            let mut matched = false;
            for &name in inputs.iter().filter(|name| glob(pattern, name)) {
                if bulk && defaults.contains(name) {
                    return Err(format!("COSIM-INPUT-UNBOUND: open pattern {pattern:?} covers defaulted input {}.{name}. Bind it explicitly", top.name).into());
                }
                assign(name, Open)?;
                matched = true;
            }
            if !matched {
                return Err(format!(
                    "COSIM-INPUT-NO-MATCH: open pattern {pattern:?} matched no inputs on {}",
                    top.name
                )
                .into());
            }
        }
        for &name in inputs {
            if result.0.contains_key(name) {
                continue;
            }
            if !self.unmapped_open || defaults.contains(name) {
                return Err(format!(
                    "COSIM-INPUT-UNBOUND: explicitly bind input {}.{name}{} in structure.ports or structure.bindings",
                    top.name,
                    if defaults.contains(name) {
                        " with a default value"
                    } else {
                        ""
                    }
                )
                .into());
            }
            if top.language == Language::Vhdl {
                return Err(format!(
                    "COSIM-INPUT-OPEN: VHDL input {}.{name} requires a default",
                    top.name
                )
                .into());
            }
            if top.language == Language::Sv {
                super::map::identifier(name)?;
            }
            result.0.insert(name.into(), Open);
        }
        Ok(result)
    }
}

// Constants are emitted verbatim into generated HDL. Accept no expressions,
// identifiers, comments, whitespace or extra tokens.
fn constant(value: &str) -> bool {
    let decimal = |s: &str| !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit());
    let Some((size, body)) = value.split_once('\'') else {
        return decimal(value.strip_prefix('-').unwrap_or(value));
    };
    if size.is_empty() && matches!(body, "0" | "1" | "x" | "X" | "z" | "Z") {
        return true;
    }
    if !size.is_empty() && (!decimal(size) || !matches!(size.parse::<u32>(), Ok(1..=1048576))) {
        return false;
    }
    let body = body.strip_prefix(['s', 'S']).unwrap_or(body);
    let Some((base, digits)) = body.as_bytes().split_first() else {
        return false;
    };
    let radix = match base.to_ascii_lowercase() {
        b'b' => 2,
        b'o' => 8,
        b'd' => 10,
        b'h' => 16,
        _ => return false,
    };
    !digits.is_empty()
        && digits[0] != b'_'
        && digits
            .iter()
            .all(|&b| (b as char).is_digit(radix) || matches!(b, b'_' | b'x' | b'X' | b'z' | b'Z'))
}

// V4 has no expression evaluator. An explicit size gives the wire width,
// while plain 0 and 1 designate scalar inputs.
pub(super) fn tie_bits(value: &str) -> Result<Vec<u8>> {
    let literal = value.to_ascii_lowercase().replace('_', "");
    let (width, digits) = match literal.split_once('\'') {
        Some((size, body)) if !size.is_empty() => (
            size.parse::<usize>()?,
            body.strip_prefix('s').unwrap_or(body),
        ),
        _ if matches!(literal.as_str(), "0" | "1" | "'0" | "'1" | "'x" | "'z") => {
            return Ok(vec![*literal.as_bytes().last().unwrap()]);
        }
        _ => return Err("COSIM-INPUT-TIE: V4 vector constants need an explicit width".into()),
    };
    let (base, digits) = digits.split_at(1);
    let mut bits = Vec::with_capacity(width);
    if base == "d" {
        let n = digits
            .parse::<u128>()
            .map_err(|_| "COSIM-INPUT-TIE: invalid V4 decimal constant")?;
        bits.extend((0..width.min(128)).map(|i| b'0' + ((n >> i) & 1) as u8));
    } else {
        let count = match base {
            "b" => 1,
            "o" => 3,
            "h" => 4,
            _ => return Err("invalid V4 constant radix".into()),
        };
        for d in digits.bytes().rev() {
            if bits.len() >= width {
                break;
            }
            if matches!(d, b'x' | b'z') {
                bits.extend(std::iter::repeat_n(d, count));
            } else {
                let v = (d as char)
                    .to_digit(16)
                    .ok_or("invalid V4 constant digit")?;
                bits.extend((0..count).map(|i| b'0' + ((v >> i) & 1) as u8));
            }
        }
    }
    let pad = match bits.last() {
        Some(b'x' | b'z') => *bits.last().unwrap(),
        _ => b'0',
    };
    bits.resize(width, pad);
    Ok(bits)
}

fn glob(pattern: &str, name: &str) -> bool {
    let (p, n) = (pattern.as_bytes(), name.as_bytes());
    let (mut i, mut j, mut star) = (0, 0, None);
    while j < n.len() {
        if p.get(i) == Some(&b'*') {
            i += 1;
            star = Some((i, j));
        } else if p.get(i).is_some_and(|&b| b == b'?' || b == n[j]) {
            i += 1;
            j += 1;
        } else if let Some((next, pos)) = star {
            i = next;
            j = pos + 1;
            star = Some((next, j));
        } else {
            return false;
        }
    }
    p[i..].iter().all(|&b| b == b'*')
}

#[cfg(test)]
mod tests {
    use super::*;
    use InputBinding::*;

    #[test]
    fn v4_ties_are_sized_and_sent_least_significant_bit_first() -> Result<()> {
        assert_eq!(tie_bits("1")?, b"1");
        assert_eq!(tie_bits("6'h2d")?, b"101101");
        assert_eq!(tie_bits("5'd9")?, b"10010");
        assert_eq!(tie_bits("4'bz_01")?, b"10zz");
        assert!(tie_bits("14").is_err());
        Ok(())
    }

    #[test]
    fn typed_units_follow_nested_lists_and_backend_capabilities() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let root = dir.0.join("root.f");
        std::fs::write(&root, "-f child.f lib.VHDL\n")?;
        std::fs::write(dir.0.join("child.f"), "pkg.sv alu.vhd")?;
        let flags = Flags::from([
            ("-f".into(), root.display().to_string()),
            ("--top".into(), "dut".into()),
            ("--sv".into(), "top.sv".into()),
        ]);
        let project = HdlProject::read(&flags, &[])?;
        assert_eq!(project.top.name, "dut");
        assert_eq!(project.top.language, Language::Sv);
        assert_eq!(
            project.units.iter().map(|u| u.language).collect::<Vec<_>>(),
            [Language::Sv, Language::Vhdl, Language::Vhdl, Language::Sv]
        );
        project.validate(BackendId::Xezim)?;
        for id in [BackendId::Icarus, BackendId::Verilator, BackendId::Celox] {
            assert!(project
                .validate(id)
                .unwrap_err()
                .to_string()
                .contains("COSIM-HDL-UNSUPPORTED"));
        }
        let veryl = HdlProject::read(&Flags::from([("--veryl".into(), "core.veryl".into())]), &[])?;
        veryl.validate(BackendId::Celox)?;
        assert_eq!(veryl.top.language, Language::Veryl);
        Ok(())
    }

    #[test]
    fn explicit_input_resolution_rejects_missing_overlapping_and_unsafe_bindings() -> Result<()> {
        let top = TopRef {
            name: "top".into(),
            language: Language::Sv,
        };
        let resolve = |text| {
            InputPolicy::parse(&mut Json::new(text, "bindings"))?.resolve(
                &top,
                &BTreeSet::from(["a", "scan_i", "scan_en", "rst", "en"]),
                &BTreeSet::from(["rst"]),
                &BTreeSet::from(["a"]),
                BackendId::Xezim,
            )
        };
        for (text, diagnostic) in [
            (r#"{}"#, "COSIM-INPUT-UNBOUND"),
            (r#"{"unmapped":"open"}"#, "COSIM-INPUT-UNBOUND"),
            (r#"{"open":["scan_*","r*"]}"#, "COSIM-INPUT-UNBOUND"),
            (r#"{"open":["spare*"]}"#, "COSIM-INPUT-NO-MATCH"),
            (r#"{"open":["scan_*","scan_?"]}"#, "COSIM-INPUT-DUPLICATE"),
            (r#"{"tie":{"a":1}}"#, "COSIM-INPUT-DUPLICATE"),
            (r#"{"tie":{"en":"1); endmodule"}}"#, "COSIM-INPUT-TIE"),
            (r#"{"use_default":["en"]}"#, "COSIM-INPUT-DEFAULT"),
        ] {
            let err = resolve(text).unwrap_err();
            assert!(err.to_string().contains(diagnostic), "{text}: {err}");
        }
        let table = resolve(r#"{"open":["scan_*"],"use_default":["rst"],"tie":{"en":"1'b1"}}"#)?;
        assert_eq!(table.0["a"], Connect);
        assert_eq!(table.0["scan_i"], Open);
        assert_eq!(table.0["scan_en"], Open);
        assert_eq!(table.0["rst"], UseDefault);
        assert_eq!(table.0["en"], Tie("1'b1".into()));
        Ok(())
    }

    #[test]
    fn explicit_open_obeys_the_formal_language_and_backend() -> Result<()> {
        let policy = InputPolicy::parse(&mut Json::new(r#"{"open":["p"]}"#, "bindings"))?;
        let resolve = |language, backend, default| {
            policy.resolve(
                &TopRef {
                    name: "t".into(),
                    language,
                },
                &BTreeSet::from(["p"]),
                &if default {
                    BTreeSet::from(["p"])
                } else {
                    BTreeSet::new()
                },
                &BTreeSet::new(),
                backend,
            )
        };
        assert!(resolve(Language::Vhdl, BackendId::Cmd, false).is_err());
        assert_eq!(resolve(Language::Vhdl, BackendId::Cmd, true)?.0["p"], Open);
        assert_eq!(resolve(Language::Sv, BackendId::Xezim, true)?.0["p"], Open);
        for id in [
            BackendId::Icarus,
            BackendId::Verilator,
            BackendId::Celox,
            BackendId::SvCmd,
        ] {
            assert!(resolve(Language::Sv, id, true).is_err());
        }
        Ok(())
    }
}
