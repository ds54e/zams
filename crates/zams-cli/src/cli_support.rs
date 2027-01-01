//! Shared command-line parsing, SPICE names, and tool discovery.
use crate::{env_compat, expr, osdi_dir};
pub(super) use std::collections::BTreeMap;
use std::error::Error;
pub(super) use std::path::{Path, PathBuf};
pub(super) use std::{env, fs};

pub type Result<T> = std::result::Result<T, Box<dyn Error>>;
pub(crate) const PS: f64 = 1e-12;

pub(crate) fn strip_bom(src: &str) -> &str {
    src.strip_prefix('\u{feff}').unwrap_or(src)
}

// Both restricted TOML dialects treat the first # as the start of a comment.
pub(crate) fn config_lines(src: &str) -> impl Iterator<Item = (usize, &str)> {
    strip_bom(src).lines().enumerate().filter_map(|(i, line)| {
        let line = line.split('#').next()?.trim();
        (!line.is_empty()).then_some((i + 1, line))
    })
}

pub(crate) fn quoted_list(values: impl IntoIterator<Item = impl AsRef<str>>) -> String {
    values
        .into_iter()
        .map(|s| crate::quoted(s.as_ref()))
        .collect::<Vec<_>>()
        .join(",")
}

pub(crate) fn json_number(value: Option<f64>) -> String {
    value
        .filter(|x| x.is_finite())
        .map_or_else(|| "null".into(), |x| x.to_string())
}

pub(crate) fn deterministic_report(
    schema: &str,
    command: &str,
    input: Option<(&str, &[u8])>,
    threads: usize,
    status: zams_cli::json_envelope::Status,
    payload: &str,
) -> Result<String> {
    use zams_cli::json_envelope::{Envelope, Provenance};
    Envelope {
        schema,
        status,
        payload,
        provenance: Provenance {
            command,
            input,
            threads: threads.try_into()?,
            deterministic: true,
        },
    }
    .json()
}

pub(crate) fn number(flag: &str, value: &str) -> Result<f64> {
    expr::scalar(value)
        .map_err(|_| format!("{flag} requires a finite number, got {value:?}").into())
}

// Commands with a positional netlist accept arbitrary file names. Only the
// ambiguous bare-deck and recorded-wave syntaxes need an extension hint.
pub(crate) struct DeckGrammar {
    commands: &'static [&'static str],
    extensions: &'static [&'static str],
}

pub(crate) const DECK_GRAMMAR: DeckGrammar = DeckGrammar {
    commands: &[
        "sim",
        "rom",
        "reduce",
        "emir",
        "pmic",
        "aging",
        "tran",
        "op",
        "dc",
        "ac",
        "noise",
        "stb",
        "eye",
        "sens",
        "rf",
        "mc",
        "yield",
        "six-sigma",
        "why",
        "why convergence",
        "check --erc",
        "soa",
        "tf",
        "gm-id",
        "xf",
        "pz",
        "dcmatch",
        "acmatch",
        "tranmatch",
        "hbmatch",
        "stbmatch",
        "four",
        "fft",
        "check-bin",
        "sp",
        "hb",
        "osc",
        "pss",
        "pac",
        "pnoise",
        "check",
        "envlp",
    ],
    extensions: &["sp", "spice", "cir", "ckt", "scs", "net"],
};

impl DeckGrammar {
    pub fn positional(&self, cmd: &str, arg: &str) -> Option<&'static str> {
        if matches!((cmd, arg), ("why", "convergence")) {
            return None;
        }
        (self.commands.contains(&cmd) && !arg.starts_with('-')).then_some("--netlist")
    }
    fn bare(&self, name: &str) -> bool {
        !name.starts_with('-')
            && Path::new(name)
                .extension()
                .and_then(|s| s.to_str())
                .is_some_and(|ext| {
                    self.extensions
                        .iter()
                        .any(|hint| ext.eq_ignore_ascii_case(hint))
                })
    }
}

/// Whether `zams check <rest>` names the `si` subcommand rather than a deck
/// file literally called `si`. A second positional (the SI report) or a help
/// request always selects the subcommand; otherwise an existing regular file
/// `si` keeps its historical meaning as a positional deck.
pub(crate) fn check_si(rest: &[String]) -> bool {
    let Some((first, tail)) = rest.split_first() else {
        return false;
    };
    if first != "si" {
        return false;
    }
    let help = tail.iter().any(|a| a == "--help" || a == "-h");
    let report = tail.iter().any(|a| !a.starts_with('-'))
        && tail
            .iter()
            .all(|a| !a.starts_with('-') || matches!(a.as_str(), "--json" | "--channel"));
    help || report || !Path::new(first).is_file()
}

pub(crate) fn deck_name(name: &str) -> bool {
    DECK_GRAMMAR.bare(name)
}

pub(crate) fn osdi_paths(value: &str) -> impl Iterator<Item = &str> {
    value.split('\0').flat_map(|arg| {
        let single = Path::new(arg).is_file();
        arg.split(move |c| !single && c == ',')
            .map(move |p| if single { p } else { p.trim() })
    })
}

#[cfg(test)]
// Quantize the round-trip decimal voltages with integer division. A binary
// quotient can land on either side of a code edge, and adding an epsilon
// would promote genuine inputs just below the edge.
pub(crate) fn ideal_sar_code(input: f64, vref: f64, bits: u8) -> u16 {
    let levels = 1u32 << bits;
    if input <= 0. {
        return 0;
    }
    if input >= vref {
        return (levels - 1) as u16;
    }
    fn decimal(value: f64) -> (u128, i32) {
        let text = format!("{value:e}");
        let (mantissa, exponent) = text.split_once('e').unwrap();
        let digits = mantissa.replace('.', "");
        // The shortest binary64 round trip has at most 17 significant digits.
        let significand = digits.parse::<u128>().unwrap() * 10u128.pow(17 - digits.len() as u32);
        (significand, exponent.parse().unwrap())
    }
    let (vin, input_exp) = decimal(input);
    let (reference, ref_exp) = decimal(vref);
    let gap = (ref_exp - input_exp) as u32;
    if gap > 5 {
        return 0; // Below one LSB even at 16 bits.
    }
    ((vin << bits) / (reference * 10u128.pow(gap))) as u16
}

// Simulator output uses plain decimal fields, without SPICE scale suffixes.
pub(crate) fn sample_number(field: &str, value: &str) -> Result<f64> {
    value
        .parse::<f64>()
        .ok()
        .filter(|n| n.is_finite())
        .ok_or_else(|| format!("{field} requires a finite number, got {value:?}").into())
}

pub(crate) fn parse_flags(
    args: impl IntoIterator<Item = String>,
    allowed: &[&str],
) -> Result<Option<BTreeMap<String, String>>> {
    parse_flags_with(args, allowed, |_, _| false)
}

pub(crate) fn on_off(flags: &BTreeMap<String, String>, flag: &str) -> Result<Option<bool>> {
    match flags.get(flag).map(String::as_str) {
        None => Ok(None),
        Some("" | "on") => Ok(Some(true)),
        Some("off") => Ok(Some(false)),
        Some(value) => Err(format!("{flag} requires on or off, got {value:?}").into()),
    }
}

pub(crate) fn parse_flags_with(
    args: impl IntoIterator<Item = String>,
    allowed: &[&str],
    collect_repeated: impl FnMut(&str, &str) -> bool,
) -> Result<Option<BTreeMap<String, String>>> {
    parse_flags_with_inputs(args, allowed, collect_repeated, |arg| {
        Err(format!("unknown option {arg}").into())
    })
}

pub(crate) fn parse_flags_with_inputs(
    args: impl IntoIterator<Item = String>,
    allowed: &[&str],
    mut collect_repeated: impl FnMut(&str, &str) -> bool,
    positional: impl Fn(&str) -> Result<&'static str>,
) -> Result<Option<BTreeMap<String, String>>> {
    let mut args = args.into_iter().peekable();
    let mut flags = BTreeMap::new();
    while let Some(flag) = args.next() {
        if matches!(flag.as_str(), "-h" | "--help") {
            return Ok(None);
        }
        if !flag.starts_with('-') {
            let key = positional(&flag)?;
            if flags.insert(key.to_owned(), flag).is_some() {
                return Err(format!("duplicate input for {key}").into());
            }
            continue;
        }
        if let Some(path) = flag.strip_prefix("--profile=") {
            if path.is_empty()
                || !allowed.contains(&"--profile")
                || flags.insert("--profile".into(), path.into()).is_some()
            {
                return Err(crate::Exit::Usage.error("expected --profile[=FILE] once"));
            }
            continue;
        }
        if let Some(bound) = flag.strip_prefix("--allow-negative-cap-clamp=") {
            const FLAG: &str = "--allow-negative-cap-clamp";
            if bound.is_empty()
                || !allowed.contains(&FLAG)
                || flags.insert(FLAG.into(), bound.into()).is_some()
            {
                return Err(
                    crate::Exit::Usage.error("expected --allow-negative-cap-clamp[=FARADS] once")
                );
            }
            continue;
        }
        if let Some(preset) = flag.strip_prefix("--preset=") {
            if allowed.contains(&"--preset") {
                if flags
                    .insert("--preset".to_owned(), preset.to_owned())
                    .is_some()
                {
                    return Err("duplicate --preset".into());
                }
                continue;
            }
        }
        let extraction = allowed.contains(&"--parasitics")
            && matches!(flag.as_str(), "--collapse-shorts" | "--dspf");
        if !extraction && !allowed.contains(&flag.as_str()) {
            return Err(format!("unknown option {flag}").into());
        }
        if flag == "--islands" {
            args.next_if(|next| next == "report");
        }
        // These analysis modes accept an optional operand.
        let bare_mode = matches!(
            flag.as_str(),
            "--pac" | "--pxf" | "--pnoise" | "--nf" | "--blocker" | "--load-pull"
        ) && args
            .peek()
            .is_none_or(|next| next.starts_with("--") || next == "-h");
        let value = if bare_mode
            || matches!(
                flag.as_str(),
                "--collapse-shorts"
                    | "--adjoint"
                    | "--erc"
                    | "--values"
                    | "--raw-ascii"
                    | "--strict-dc-float"
                    | "--allow-negative-cap-clamp"
                    | "--thermal-audit"
                    | "--json"
                    | "--spef"
                    | "--p1db"
                    | "--poles-only"
                    | "--hot-s"
                    | "--mixed-mode"
                    | "--ngspice-compat"
                    | "--sweep"
                    | "--sp"
                    | "--spectrum"
                    | "--imd3"
                    | "--high-sigma"
                    | "--auto-stop"
                    | "--scaled-sigma"
                    | "--resume"
                    | "--no-clobber"
                    | "--no-wave"
                    | "--profile"
                    | "--phase-counters"
                    | "--op-info"
                    | "--islands"
                    | "--envelope"
                    | "--adaptive"
                    | "--periodic"
                    | "--all-op"
                    | "--loops"
                    | "--tian"
                    | "--recycle"
                    | "--modal-cert"
                    | "--fra"
                    | "--flicker"
                    | "--noise-flicker"
                    | "--uic"
                    | "--autonomous"
                    | "--poincare"
                    | "--power-breakdown"
                    | "--major-carry-only"
                    | "--cross-check"
                    | "--verify-ngspice"
                    | "--live"
                    | "--no-prune"
                    | "--align"
                    | "--bins"
                    | "--tdnoise"
                    | "--comparator"
            ) {
            String::new()
        } else {
            args.next()
                .filter(|s| !s.is_empty() && !s.starts_with("--") && s != "-h")
                .ok_or_else(|| format!("missing value for {flag}"))?
        };
        // Resolve once so input tracking and the RC reader agree on the
        // physical file. CLI operands are relative to the invocation directory.
        let value = if matches!(flag.as_str(), "--netlist" | "--parasitics" | "--dspf")
            && value.contains('\\')
        {
            crate::cards::deck_name(Path::new("."), &value).into_owned()
        } else {
            value
        };
        if matches!(flag.as_str(), "--set" | "--temp" | "--osdi") {
            collect_override(&mut flags, flag, &value)?;
        } else if !collect_repeated(&flag, &value) && flags.insert(flag.clone(), value).is_some() {
            return Err(format!("repeated option {flag}").into());
        }
    }
    // A zero per-node capacitance is a no-op. Normalize it after duplicate
    // checks and before extraction, transient pruning and shunt stamping.
    if flags
        .get("--cmin")
        .is_some_and(|v| expr::scalar(v).ok() == Some(0.))
    {
        flags.remove("--cmin");
    }
    Ok(Some(flags))
}

// A NUL cannot occur in argv. Preserve assignment order and comma lists.
pub(crate) fn collect_override(
    flags: &mut BTreeMap<String, String>,
    flag: String,
    value: &str,
) -> Result<()> {
    if flag == "--osdi" && osdi_paths(value).any(str::is_empty) {
        return Err("empty path in --osdi".into());
    }
    let separator = if flag == "--temp" { ',' } else { '\0' };
    let values = flags.entry(flag).or_default();
    if !values.is_empty() {
        values.push(separator);
    }
    values.push_str(value);
    Ok(())
}

pub(crate) fn regular_output_path(path: &Path) -> std::io::Result<PathBuf> {
    // Path::file_name strips a trailing separator or "/.". For a missing
    // destination that would silently create a file at a directory operand.
    if path.file_name().is_some_and(|name| {
        !path
            .as_os_str()
            .as_encoded_bytes()
            .ends_with(name.as_encoded_bytes())
    }) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("expected an output filename: {}", path.display()),
        ));
    }
    zams_cli::publish::regular_output_path(path)
}

// Resolve directory aliases, but never turn a final link into a writable target.
pub(crate) fn output_path(path: &Path) -> Result<PathBuf> {
    match regular_output_path(path) {
        Err(e) if path.is_symlink() => Err(format!("output could overwrite input: {e}").into()),
        result => Ok(result?),
    }
}

// Undo escape_spice_name in reverse order so a literal "%2e" stays literal.
pub(crate) fn spice_spelling(name: &str) -> String {
    name.replace("%2e", ".").replace("%25", "%")
}

// Topology edits must protect every possible match of a printed spelling,
// including ambiguous names. Most terminals have no escaped components.
pub(crate) fn protected_node(names: &std::collections::HashSet<&str>, node: &str) -> bool {
    names.contains(node) || (node.contains('%') && names.contains(spice_spelling(node).as_str()))
}

// A literal dot can occur in any component, including an instance name.
// Canonical paths take precedence. Only use a printed spelling if it
// identifies one path and no exact match exists anywhere in the deck.
pub(crate) fn spice_name<'a>(
    names: impl Iterator<Item = &'a String>,
    requested: &str,
) -> Result<Option<&'a str>> {
    let requested = requested.to_ascii_lowercase();
    let mut found = None;
    let mut ambiguous = false;
    for name in names {
        if name == &requested {
            return Ok(Some(name));
        }
        if ambiguous || !name.contains('%') {
            continue;
        }
        // A card inside a subcircuit has a canonical parent prefix
        // followed by a relative path. Any component of that path can
        // still use its literal spelling, including instance names.
        let suffix = name
            .split_inclusive('.')
            .try_fold(requested.as_str(), |rest, part| {
                rest.strip_prefix(part)
                    .or_else(|| rest.strip_prefix(&spice_spelling(part)))
            });
        if suffix == Some("") {
            ambiguous = found.is_some_and(|other| other != name.as_str());
            found = Some(name.as_str());
        }
    }
    if ambiguous {
        return Err(format!(
            "ambiguous SPICE name {requested}, escape literal dots with %2e and percent with %25"
        )
        .into());
    }
    Ok(found)
}

#[cfg(unix)]
mod scratch {
    use super::*;
    use std::io::{self, Read, Write};
    use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
    use std::sync::{LazyLock, Mutex};

    // Restrict reclamation to the same host even on mounts with local locks.
    // Linux boot IDs distinguish cloned hosts and change on reboot, so
    // scratch from earlier boots is left for manual cleanup.
    static HOST: LazyLock<Option<[u8; 32]>> = LazyLock::new(|| {
        #[cfg(target_os = "linux")]
        let id = fs::read("/proc/sys/kernel/random/boot_id").ok()?;
        #[cfg(not(target_os = "linux"))]
        let id = {
            let out = crate::env_compat::child_command("/usr/bin/uname")
                .arg("-n")
                .output()
                .ok()?;
            out.status.success().then_some(out.stdout)?
        };
        (!id.is_empty()).then(|| zams_cli::pdk_install::sha256_bytes(&id))
    });

    struct Lease {
        dir: fs::File, // Pin the inode, including while its name is replaced.
        marker: Option<fs::File>,
        // A child sim can still be writing after its parent check has died.
        parent: Option<fs::File>,
    }
    static LIVE: Mutex<BTreeMap<PathBuf, Lease>> = Mutex::new(BTreeMap::new());

    fn scratch_name(path: &Path) -> bool {
        let Some(name) = path
            .file_name()
            .and_then(|n| n.to_str())
            .and_then(|n| n.strip_prefix("zams-"))
        else {
            return false;
        };
        name.split('-').count() == 3
            && name
                .split('-')
                .all(|v| !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()))
    }

    fn marker(path: &Path, dir: &fs::Metadata) -> PathBuf {
        let name = path.file_name().unwrap().to_string_lossy();
        path.with_file_name(format!(".{name}.scratch-{}-{}", dir.dev(), dir.ino()))
    }

    fn marked_root(mark: &Path) -> Option<PathBuf> {
        let name = mark.file_name()?.to_str()?.strip_prefix('.')?;
        let (root, id) = name.split_once(".scratch-")?;
        let (dev, ino) = id.split_once('-')?;
        dev.parse::<u64>().ok()?;
        ino.parse::<u64>().ok()?;
        scratch_name(Path::new(root)).then(|| mark.with_file_name(root))
    }

    fn same(a: &fs::Metadata, b: &fs::Metadata) -> bool {
        a.file_type() == b.file_type() && a.dev() == b.dev() && a.ino() == b.ino()
    }

    fn open_marker(path: &Path, uid: u32) -> io::Result<fs::File> {
        let meta = path.symlink_metadata()?;
        if !meta.is_file()
            || meta.uid() != uid
            || meta.nlink() != 1
            || !matches!(meta.len(), 0 | 32)
        {
            return Err(io::Error::other("invalid scratch marker"));
        }
        let file = fs::File::options().read(true).write(true).open(path)?;
        if !same(&meta, &file.metadata()?) {
            return Err(io::Error::other("scratch marker changed"));
        }
        Ok(file)
    }

    fn mark(path: &Path, dir: &fs::Metadata) -> Result<fs::File> {
        let host = HOST.as_ref().ok_or("unknown scratch host")?;
        // Directory locks can be local to an NFS client. Lock a regular
        // read/write file inside the private root before exposing its name.
        let tmp = path.join("lease");
        let mut file = fs::File::options()
            .read(true)
            .write(true)
            .create_new(true)
            .mode(0o600)
            .open(&tmp)?;
        file.write_all(host)?;
        file.try_lock_shared()?;
        fs::rename(tmp, marker(path, dir))?;
        Ok(file)
    }

    fn linked(mark: &Path, file: &fs::File) -> bool {
        let Ok(meta) = file.metadata() else {
            return false;
        };
        mark.symlink_metadata()
            .is_ok_and(|now| same(&now, &meta) && now.nlink() == 1)
    }

    fn remove(path: &Path, dir: &fs::Metadata, lock: Option<&fs::File>) {
        let mark = marker(path, dir);
        if lock.is_some_and(|file| !linked(&mark, file)) {
            return;
        }
        // Never follow a replacement at either name. Leave the marker in
        // place on a cleanup error so another run can retry.
        if path.symlink_metadata().is_ok_and(|now| same(&now, dir))
            && fs::remove_dir_all(path).is_err()
        {
            return;
        }
        if lock.is_some_and(|file| linked(&mark, file)) {
            let _ = fs::remove_file(mark);
        }
    }

    fn reap(parent: &Path, uid: u32) -> io::Result<()> {
        for entry in fs::read_dir(parent)?.flatten() {
            let mark = entry.path();
            let Some(path) = marked_root(&mark) else {
                continue;
            };
            let Ok(mut file) = open_marker(&mark, uid) else {
                continue;
            };
            if file.try_lock().is_err() {
                continue;
            }
            // Legacy empty markers used a directory lock. Only discard
            // those when the directory is already gone.
            let mut host = [0; 32];
            let local = file.read_exact(&mut host).is_ok() && HOST.as_ref() == Some(&host);
            match path.symlink_metadata() {
                Ok(dir)
                    if local
                        && dir.is_dir()
                        && dir.uid() == uid
                        && dir.mode() & 0o077 == 0
                        && marker(&path, &dir) == mark =>
                {
                    remove(&path, &dir, Some(&file));
                }
                Err(e)
                    if e.kind() == io::ErrorKind::NotFound
                        && (local || file.metadata().is_ok_and(|m| m.len() == 0))
                        && linked(&mark, &file) =>
                {
                    let _ = fs::remove_file(mark);
                }
                _ => (),
            }
            // A concurrent fork can keep the descriptor open until exec.
            let _ = file.unlock();
        }
        Ok(())
    }

    pub(super) fn stage(parent: &Path, path: &Path) -> Result<Scratch> {
        let outer = if let Some(root) = parent
            .parent()
            .filter(|root| parent.ends_with("stage") && scratch_name(root))
        {
            let dir = root.symlink_metadata()?;
            // Each sibling needs a fresh open file description. Unlocking a
            // duplicate in release() would also release the sibling's flock.
            match open_marker(&marker(root, &dir), dir.uid()) {
                Ok(file) => {
                    file.try_lock_shared()?;
                    Some(file)
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => None,
                Err(e) => return Err(e.into()),
            }
        } else {
            None
        };
        let dir = fs::File::open(path.join("."))?;
        let meta = dir.metadata()?;
        // Compile and view export rename this child directly into place.
        // Let mkdir apply the caller's umask while the root stays private.
        let stage = path.join("stage");
        fs::create_dir(&stage)?;
        // Retain ordinary scope cleanup on filesystems without locks.
        let marker = mark(path, &meta).ok();
        LIVE.lock().unwrap().insert(
            stage.clone(),
            Lease {
                dir,
                marker,
                parent: outer,
            },
        );
        // Remember both output and cache when writers alternate between them.
        static RECENT: Mutex<[PathBuf; 2]> = Mutex::new([PathBuf::new(), PathBuf::new()]);
        let mut recent = RECENT.lock().unwrap();
        if !recent.iter().any(|dir| dir == parent) {
            recent.swap(0, 1);
            recent[0] = parent.to_owned();
            drop(recent);
            let _ = reap(parent, meta.uid());
        }
        Ok(Scratch(stage))
    }

    pub(super) fn release(stage: &Path) -> bool {
        let Some(lease) = LIVE.lock().unwrap().remove(stage) else {
            return false;
        };
        // A nested writer may still hold its shared lock.
        let can_remove = lease
            .marker
            .as_ref()
            .is_none_or(|file| file.unlock().is_ok() && file.try_lock().is_ok());
        if can_remove {
            if let Ok(dir) = lease.dir.metadata() {
                remove(stage.parent().unwrap(), &dir, lease.marker.as_ref());
            }
            if let Some(file) = lease.marker {
                let _ = file.unlock();
            }
        }
        if let Some(parent) = lease.parent {
            let _ = parent.unlock();
        }
        true
    }

    #[test]
    fn interrupted_scratch_waits_for_nested_writers() -> Result<()> {
        // Simulate process exit without running Scratch::drop. Unlock explicitly
        // since a concurrent test's child can briefly inherit the descriptors.
        let interrupt = |scratch: &Scratch| -> Result<()> {
            let lease = LIVE.lock().unwrap().remove(&scratch.0).unwrap();
            lease.marker.unwrap().unlock()?;
            if let Some(parent) = lease.parent {
                parent.unlock()?;
            }
            Ok(())
        };
        let root = Scratch::new()?;
        let uid = root.0.metadata()?.uid();
        let check = Scratch::in_dir(&root.0)?;
        let sim = Scratch::in_dir(&check.0)?;
        let raw = sim.0.join("plots.raw");
        fs::write(&raw, b"partial")?;
        interrupt(&check)?;
        reap(&root.0, uid)?;
        assert_eq!(fs::read(&raw)?, b"partial");
        interrupt(&sim)?;
        reap(&root.0, uid)?;
        assert_eq!(fs::read_dir(&root.0)?.count(), 0);
        Ok(())
    }

    #[test]
    fn scratch_release_preserves_sibling_parent_lock() -> Result<()> {
        let root = Scratch::new()?;
        let parent = Scratch::in_dir(&root.0)?;
        let stage = parent.0.clone();
        let first = Scratch::in_dir(&stage)?;
        let first_dir = first.0.parent().unwrap().to_owned();
        let second = Scratch::in_dir(&stage)?;
        let raw = second.0.join("plots.raw");
        fs::write(&raw, b"partial")?;

        // The parent's own lock would mask a lost sibling lock.
        drop(parent);
        drop(first);
        assert!(!first_dir.try_exists()?);
        let dir = stage.parent().unwrap();
        let meta = dir.metadata()?;
        let probe = open_marker(&marker(dir, &meta), meta.uid())?;
        assert!(matches!(
            probe.try_lock(),
            Err(fs::TryLockError::WouldBlock)
        ));
        reap(&root.0, meta.uid())?;
        reap(&stage, meta.uid())?;
        assert_eq!(fs::read(&raw)?, b"partial");

        drop(second);
        assert_eq!(fs::read_dir(&stage)?.count(), 0);
        probe.try_lock()?;
        probe.unlock()?;
        reap(&root.0, meta.uid())?;
        assert_eq!(fs::read_dir(&root.0)?.count(), 0);
        Ok(())
    }

    #[test]
    fn scratch_release_unlocks_inherited_descriptors() -> Result<()> {
        let root = Scratch::new()?;
        let stage = Scratch::in_dir(&root.0)?;
        let dir = stage.0.parent().unwrap();
        let meta = dir.metadata()?;
        let probe = open_marker(&marker(dir, &meta), meta.uid())?;
        // Keep both open file descriptions alive as a fork would.
        let _inherited = {
            let live = LIVE.lock().unwrap();
            let lease = &live[&stage.0];
            (
                lease.marker.as_ref().unwrap().try_clone()?,
                lease.parent.as_ref().unwrap().try_clone()?,
            )
        };
        drop(stage);
        probe.try_lock()?;
        probe.unlock()?;
        let private = root.0.parent().unwrap().to_owned();
        drop(root);
        assert!(!private.exists());
        Ok(())
    }

    #[test]
    fn scratch_reaper_protects_live_unmarked_and_substituted_paths() -> Result<()> {
        use std::os::unix::fs::{symlink, DirBuilderExt};
        let root = Scratch::new()?;
        let live = Scratch::in_dir(&root.0)?;
        let old = live.0.parent().unwrap().to_owned();
        let meta = old.metadata()?;
        assert_eq!(meta.mode() & 0o077, 0);
        let file_lock = open_marker(&marker(&old, &meta), meta.uid())?;
        assert!(matches!(
            file_lock.try_lock(),
            Err(fs::TryLockError::WouldBlock)
        ));
        let other = root.0.join("zams-99999999-123456789-0");
        fs::DirBuilder::new().mode(0o700).create(&other)?;
        let file = other.join("wave");
        fs::write(&file, [])?;
        let link = root.0.join("zams-99999999-123456789-1");
        symlink(&other, &link)?;
        let uid = root.0.metadata()?.uid();
        reap(&root.0, uid)?;
        assert!(live.0.is_dir() && file.is_file() && link.is_symlink());
        symlink(&file, marker(&other, &other.metadata()?))?;
        reap(&root.0, uid)?;
        assert!(file.is_file());

        fs::rename(&old, root.0.join("moved"))?;
        fs::create_dir(&old)?;
        drop(live);
        assert!(old.is_dir());
        Ok(())
    }

    #[test]
    fn published_scratch_uses_default_directory_permissions() -> Result<()> {
        let root = Scratch::new()?;
        let reference = root.0.join("reference");
        fs::create_dir(&reference)?;
        let stage = Scratch::in_dir(&root.0)?;
        let private = stage.0.parent().unwrap().to_owned();
        let published = root.0.join("published");
        fs::rename(&stage.0, &published)?;
        drop(stage);
        assert_eq!(
            published.metadata()?.mode() & 0o777,
            reference.metadata()?.mode() & 0o777
        );
        assert!(!private.exists());
        assert_eq!(fs::read_dir(&root.0)?.count(), 2);
        Ok(())
    }

    #[test]
    fn scratch_reaper_checks_host_and_reclaims_orphan_markers() -> Result<()> {
        let root = Scratch::new()?;
        let uid = root.0.metadata()?.uid();
        let stage = Scratch::in_dir(&root.0)?;
        let dir = stage.0.parent().unwrap();
        let mark = marker(dir, &dir.metadata()?);
        let lease = LIVE.lock().unwrap().remove(&stage.0).unwrap();
        lease.marker.unwrap().unlock()?;
        let host = fs::read(&mark)?;
        for contents in [vec![0; 32], Vec::new()] {
            fs::write(&mark, contents)?;
            reap(&root.0, uid)?;
            assert!(stage.0.is_dir() && mark.is_file());
        }
        fs::write(&mark, host)?;
        fs::remove_dir_all(dir)?;
        reap(&root.0, uid)?;
        assert!(!mark.exists());
        Ok(())
    }

    #[test]
    fn scratch_reaper_waits_for_interrupted_processes() -> Result<()> {
        use std::io::{BufRead, BufReader};
        use std::os::unix::process::ExitStatusExt;
        use std::process::{Command, Stdio};

        let thread = std::thread::current();
        let name = thread.name().unwrap();
        if env::var("CLI_TEST_CHILD").as_deref() == Ok(name) {
            let stage = Scratch::in_dir(Path::new("."))?;
            fs::write(stage.0.join("partial"), b"live")?;
            println!("\nready");
            io::stdin().read_exact(&mut [0])?;
            return Ok(());
        }
        let root = Scratch::new()?;
        let uid = root.0.metadata()?.uid();
        // Use TERM and KILL because some shells keep an inherited SIGINT
        // ignored even after trap - INT.
        for (signal, number) in [("TERM", 15), ("KILL", 9)] {
            let mut child = Command::new("sh")
                .args(["-c", r#"trap - INT TERM; exec "$@""#, "sh"])
                .arg(env::current_exe()?)
                .args(["--exact", name, "--nocapture"])
                .env("CLI_TEST_CHILD", name)
                .current_dir(&root.0)
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .spawn()?;
            let out = BufReader::new(child.stdout.take().unwrap());
            assert!(out.lines().any(|line| line.unwrap() == "ready"));
            reap(&root.0, uid)?;
            let dir = fs::read_dir(&root.0)?
                .flatten()
                .map(|e| e.path())
                .find(|p| p.is_dir())
                .unwrap();
            assert_eq!(fs::read(dir.join("stage/partial"))?, b"live");
            assert!(Command::new("sh")
                .args(["-c", r#"kill -s "$1" "$2""#, "sh", signal])
                .arg(child.id().to_string())
                .status()?
                .success());
            assert_eq!(child.wait()?.signal(), Some(number));
            reap(&root.0, uid)?;
            assert_eq!(fs::read_dir(&root.0)?.count(), 0);
        }
        Ok(())
    }
}

// A long descendant can retain its verbatim prefix while its short parent
// loses it. Compare canonical components after matching the same drive, never
// by textual prefix or by discarding a UNC server/share.
pub(crate) fn canonical_relative<'a>(path: &'a Path, root: &Path) -> Option<&'a Path> {
    use std::path::{Component, Prefix};

    if let Ok(relative) = path.strip_prefix(root) {
        return Some(relative);
    }
    let mut path = path.components();
    let mut root = root.components();
    let (Some(Component::Prefix(a)), Some(Component::Prefix(b))) = (path.next(), root.next())
    else {
        return None;
    };
    match (a.kind(), b.kind()) {
        (Prefix::Disk(x), Prefix::VerbatimDisk(y)) | (Prefix::VerbatimDisk(x), Prefix::Disk(y))
            if x == y =>
        {
            path.as_path().strip_prefix(root.as_path()).ok()
        }
        _ => None,
    }
}

pub(crate) struct Scratch(pub(crate) PathBuf);
impl Scratch {
    pub(crate) fn new() -> Result<Self> {
        Self::in_dir(&std::path::absolute(env::temp_dir())?)
    }

    pub(crate) fn in_dir(parent: &Path) -> Result<Self> {
        // Keep cleanup tied to the name we claimed. Canonicalizing the new
        // leaf after creation could redirect Drop if that name was replaced.
        let parent = if parent.as_os_str().is_empty() {
            env::current_dir()?
        } else {
            zams_api::clean_canonicalize(parent)?
        };
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos();
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let builder = &mut fs::DirBuilder::new();
        #[cfg(unix)]
        std::os::unix::fs::DirBuilderExt::mode(builder, 0o700);
        loop {
            let id = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let path = parent.join(format!("zams-{}-{stamp}-{id}", std::process::id()));
            match builder.create(&path) {
                Ok(()) => {
                    #[cfg(unix)]
                    return scratch::stage(&parent, &path).inspect_err(|_| {
                        let _ = fs::remove_dir(&path);
                    });
                    #[cfg(not(unix))]
                    return Ok(Self(path));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e.into()),
            }
        }
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        #[cfg(unix)]
        if scratch::release(&self.0) {
            return;
        }
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(crate) fn ngspice_binary(explicit: Option<&Path>) -> Result<PathBuf> {
    let candidate = find_ngspice(explicit)?;
    if zams_api::clean_canonicalize(&candidate)?
        == zams_api::clean_canonicalize(&env::current_exe()?)?
        || crate::env_compat::child_command(&candidate)
            .arg("--version")
            .output()
            .is_ok_and(|out| {
                [out.stdout, out.stderr].iter().any(|b| {
                    String::from_utf8_lossy(b)
                        .to_ascii_lowercase()
                        .contains("zams ")
                })
            })
    {
        return Err("ngspice verification requires an independent simulator, found Zams".into());
    }
    Ok(candidate)
}

fn find_ngspice(explicit: Option<&Path>) -> Result<PathBuf> {
    let bundled = env_compat::bundled_ngspice(&osdi_dir(explicit)?);
    if bundled.is_file() || explicit.is_some() || env_compat::OSDI_DIR.get().is_some() {
        return zams_api::clean_canonicalize(&bundled)
            .map_err(|e| format!("ngspice {}: {e}", bundled.display()).into());
    }
    env::split_paths(&env::var_os("PATH").unwrap_or_default())
        .filter(|dir| dir.is_absolute())
        .map(|dir| env_compat::executable_path(dir.join("ngspice")))
        .find(|path| path.is_file())
        .ok_or_else(|| "cannot find ngspice in bundle or on PATH".into())
}

#[cfg(test)]
pub(crate) fn ngspice_windows_path(path: &str) -> String {
    let tool = crate::compile::windows_tool_path(path);
    let name = tool.to_string_lossy();
    if name.starts_with(r"\\?\") {
        return name.into_owned();
    }
    name.replace('\\', "/")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    fn ngspice47(dir: Option<&Path>) -> Result<PathBuf> {
        let binary = ngspice_binary(dir)?;
        let v = std::process::Command::new(&binary)
            .arg("--version")
            .output()?;
        if !v.status.success()
            || !String::from_utf8_lossy(&v.stdout)
                .split_whitespace()
                .any(|s| s == "ngspice-47")
        {
            return Err(format!("expected ngspice-47 at {}", binary.display()).into());
        }
        Ok(binary)
    }

    // ngspice control lines use backslashes as escapes. Windows canonicalization
    // also adds a verbatim prefix that belongs to the filesystem API.
    fn ngspice_path(path: &Path) -> String {
        let path = path.to_string_lossy();
        if cfg!(windows) {
            ngspice_windows_path(&path)
        } else {
            path.into_owned()
        }
    }

    #[cfg(unix)]
    #[test]
    fn explicit_ngspice_bundle_checks_the_exact_version() -> Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let bundle = Scratch::new()?;
        let binary = env_compat::bundled_ngspice(&bundle.0);
        fs::create_dir_all(binary.parent().unwrap())?;
        for version in ["ngspice-470", "ngspice-47"] {
            fs::write(&binary, format!("#!/bin/sh\necho '** {version} **'\n"))?;
            fs::set_permissions(&binary, fs::Permissions::from_mode(0o755))?;
            assert_eq!(ngspice47(Some(&bundle.0)).is_ok(), version == "ngspice-47");
        }
        Ok(())
    }

    #[test]
    fn ngspice_library_paths_preserve_native_filenames() {
        for (input, windows) in [
            (r"model kit\subdir/dev.osdi", "model kit/subdir/dev.osdi"),
            (r"C:\models\dev.osdi", "C:/models/dev.osdi"),
            (r"\\?\C:\models\dev.osdi", "C:/models/dev.osdi"),
            (r"\\host\share\dev.osdi", "//host/share/dev.osdi"),
            (r"\\?\UNC\host\share\dev.osdi", "//host/share/dev.osdi"),
        ] {
            assert_eq!(ngspice_windows_path(input), windows);
            let expected = if cfg!(windows) { windows } else { input };
            assert_eq!(ngspice_path(Path::new(input)), expected);
        }
    }

    #[cfg(windows)]
    #[test]
    fn canonical_relative_matches_only_the_same_drive_and_directory() {
        let path = Path::new(r"\\?\C:\kit\lib\model.va");
        assert_eq!(
            canonical_relative(path, Path::new(r"C:\kit")),
            Some(Path::new(r"lib\model.va"))
        );
        for other in [r"D:\kit", r"C:\ki", r"\\server\share\kit"] {
            assert!(canonical_relative(path, Path::new(other)).is_none());
        }
    }

    #[test]
    fn cli_preserves_windows_paths_as_single_arguments() -> Result<()> {
        let netlist = r"C:\Design Files\回路.sp";
        let bundle = r"\\server\model kits\osdi";
        let report = r"\\?\D:\Run 1\result.json";
        let flags = parse_flags(
            ["--netlist", netlist, "--osdi-dir", bundle, "--out", report].map(String::from),
            &["--netlist", "--osdi-dir", "--out"],
        )?
        .unwrap();
        assert_eq!(flags["--netlist"], netlist);
        assert_eq!(flags["--osdi-dir"], bundle);
        assert_eq!(flags["--out"], report);
        Ok(())
    }

    #[test]
    fn multi_osdi_flags_preserve_order_and_reject_empty_paths() -> Result<()> {
        let parse =
            |args: &[&str]| parse_flags(args.iter().map(|s| s.to_string()), &["--osdi", "--probe"]);
        let flags = parse(&["--osdi", "z, a b", "--probe", "v(out)", "--osdi", "c,d"])?.unwrap();
        assert_eq!(flags["--osdi"], "z, a b\0c,d");
        let drive = r"C:\Model Kit\a.osdi";
        let unc = r"\\host\share\b.osdi";
        let flags = parse(&["--osdi", drive, "--osdi", unc])?.unwrap();
        assert_eq!(flags["--osdi"], format!("{drive}\0{unc}"));
        for bad in [",a", "b,", "a, ,c", "a,,b"] {
            assert!(parse(&["--osdi", "first", "--osdi", bad]).is_err());
        }
        assert!(parse(&["--probe", "x", "--probe", "y"]).is_err());
        Ok(())
    }

    #[test]
    fn sar_decimal_edges_distinguish_adjacent_floats_at_every_width() {
        for bits in 1..=16 {
            let levels = 1u32 << bits;
            // Vref = levels * 100 uV. Decimal division can round down at
            // the boundary, but an epsilon would also promote next_down().
            let reference = f64::from(levels) / 10000.;
            for code in [1, levels / 2, levels - 1] {
                let edge = f64::from(code) / 10000.;
                assert_eq!(
                    ideal_sar_code(edge.next_down(), reference, bits),
                    (code - 1) as u16
                );
                assert_eq!(ideal_sar_code(edge, reference, bits), code as u16);
                assert_eq!(ideal_sar_code(edge.next_up(), reference, bits), code as u16);
            }
            assert_eq!(
                ideal_sar_code(reference, reference, bits),
                (levels - 1) as u16
            );
            assert_eq!(ideal_sar_code(f64::MIN_POSITIVE, reference, bits), 0);
        }
    }
}
