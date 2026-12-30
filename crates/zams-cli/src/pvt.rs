mod pruning;
mod shared;
mod tuning;
use crate::{output_path, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::{env, thread};

const HELP: &str =
    "Usage: zams study sim --corner NAME=FILE.sp [--corner NAME=FILE.sp ...] [--jobs N] [OPTIONS]
       zams study mc --netlist FILE --analysis dc|ac|tran --runs N --seed N --campaign DIR [OPTIONS]
       zams study corner --netlist FILE --analysis dc|ac|tran --extract wcd|wcc --spec LIMIT [OPTIONS]
       zams study pss --corner TT=tt.sp [--corner SS=ss.sp --corner FF=ff.sp]
           --probe 'v(out)' --vctrl V1,V2,... [--source Vctrl] [--period GUESS]
           [--start SEC] [--max-newton N] [--jobs N] [--threads N] [--osdi FILE] [--parasitics FILE]
           [--typed-vams FILE [--top MODULE]]
{corner} in flag values and deck paths expands to the corner name.
For sim and pss, --threads (1..256) controls solver workers per job.
For mc, --threads controls independent trials. See zams study mc --help.
For rare failures add --high-sigma and --spec. Use --scaled-sigma for extrapolation only.
study pss runs autonomous shooting at each voltage of the named DC voltage source
(default Vctrl). Supply distinct, monotone voltages in volts. The output CSV
includes peak-to-peak swing, half-swing amplitude and signed df/dV in Hz/V.
K_VCO uses a local three-voltage quadratic fit (one-sided at the endpoints),
or the secant for a two-voltage sweep.
For cold HB trim use study pss --engine hb --trim tcxo|vcxo|dco with --probe,
--fund HZ and --harmonics K or an HB card. --period can replace --fund.
  tcxo   --temp C,... [--ref-temp 25] [--fit-order 1] fits ppm at order 1..5
         using at least order+2 temperatures.
  vcxo   --source Vctrl --vctrl V,... checks the adjoint gain within 1% of df/dV.
  dco    --code-param NAME --bits 10..14 --band LO,HI scans every code.
         --major-carry-only checks binary carries and leaves monotonic null.
--initial-amplitude V sets the seed. --cross-check adds a shooting comparison.
--temp C[,C...] overrides SPICE temperature in Celsius (repeat or comma-separate).
--set NAME=VALUE overrides a SPICE parameter. Repeat for other names.
For sim, use comma-separated values to sweep, e.g. --temp -40,27,125 --set vdd=1.6,1.8.
For a cold operating-point sweep use study sim --analysis op --probe 'v(out)'
  [--worst max|min] [--prune [--source Vdd] [--prune-safety F]] [--json].
  --prune selects OP and screens each named grid using a boundary adjoint
  and conservative DC voltage intervals for grounded passive RC networks.
  The first DC voltage source is the default. F pads the radius (>=1, default 1).
  Every face, tie and unbounded point is solved. Smooth nonlinear decks run
  exhaustively. Default worst is max. Use -o FILE.json for all point records.
  --threads limits parallel points. Each cold solve uses one solver thread.
For shooting pss, supply scalar overrides and use --vctrl for the voltage sweep. Remaining options
are passed to the analysis. Results are grouped in the supplied corner order.
Use {corner} in output paths. Each file must be distinct from all other
outputs and inputs, including those of other corners.
With sim --json-out -, the corners array contains a name and a runs array
for each corner in order. A failed corner has no runs. Single-corner --profile
keeps the native sim report for timing comparisons.";

struct Corner {
    name: String,
    file: String,
    // Keep options paired so a filename such as -o cannot become a flag.
    options: Vec<(String, String)>,
}

impl Corner {
    fn value(&self, flag: &str) -> Option<&str> {
        self.options
            .iter()
            .find(|(key, _)| key == flag)
            .map(|(_, value)| value.as_str())
    }

    fn args(&self) -> impl Iterator<Item = &String> {
        self.options.iter().flat_map(|(flag, value)| {
            std::iter::once(flag).chain((!value.is_empty()).then_some(value))
        })
    }
}

pub(crate) fn parse_corner(val: &str, names: &mut BTreeSet<String>) -> Result<(String, String)> {
    let (name, file) = val
        .split_once('=')
        .ok_or("expected --corner NAME=FILE.sp")?;
    if name.is_empty()
        || !name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || "_-.".contains(c))
        || matches!(name, "." | "..")
        || file.is_empty()
        || !names.insert(name.to_owned())
    {
        return Err(format!("invalid or duplicate corner {val:?}").into());
    }
    Ok((name.to_owned(), file.replace("{corner}", name)))
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    if matches!(args.first().map(String::as_str), Some("--help" | "-h")) {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    }
    let mut args = args.into_iter();
    if args
        .as_slice()
        .first()
        .is_some_and(|s| s == "mc" || s == "corner")
    {
        return crate::analysis::campaign::run(args.as_slice()[0] == "corner", args.skip(1));
    }
    let analysis = if args.as_slice().first().is_some_and(|a| a.starts_with("--")) {
        "sim".to_owned()
    } else {
        args.next()
            .filter(|s| matches!(s.as_str(), "sim" | "pss"))
            .ok_or("study requires sim, mc or pss")?
    };
    if matches!(
        args.as_slice().first().map(String::as_str),
        Some("--help" | "-h")
    ) {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    }
    let mut jobs = None;
    let mut prune = false;
    let mut corners = Vec::new();
    let mut names = BTreeSet::new();
    let mut common = Vec::new();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--prune" if analysis == "sim" => {
                if std::mem::replace(&mut prune, true) {
                    return Err("duplicate --prune".into());
                }
            }
            "--corner" => {
                let val = args.next().ok_or("missing --corner NAME=FILE.sp")?;
                corners.push(parse_corner(&val, &mut names)?);
            }
            "--jobs" if jobs.is_none() => {
                jobs = Some(
                    args.next()
                        .and_then(|s| crate::integer::<usize>(&s).ok())
                        .filter(|&n| n > 0)
                        .ok_or("--jobs requires a positive integer")?,
                );
            }
            "--jobs" | "--netlist" => return Err(format!("unexpected {arg} in study").into()),
            "--autonomous" | "--major-carry-only" | "--cross-check" if analysis == "pss" => {
                common.push((arg, String::new()))
            }
            flag if analysis == "pss" && flag.starts_with("--vctrl=")
                || analysis == "sim" && flag.starts_with("--preset=") =>
            {
                let (key, value) = flag.split_once('=').unwrap();
                common.push((key.into(), value.into()));
            }
            flag if analysis == "sim"
                && crate::sim::is_switch(flag)
                && args
                    .as_slice()
                    .first()
                    .is_none_or(|s| s.starts_with("--") || matches!(s.as_str(), "-h" | "-o")) =>
            {
                common.push((arg, String::new()))
            }
            "--soa" | "--profile" | "--phase-counters" | "--noise-flicker" | "--uic"
            | "--raw-ascii" | "--incremental" | "--verify-cold" | "--verbose"
            | "--collapse-shorts"
                if analysis == "sim" =>
            {
                common.push((arg, String::new()))
            }
            "--verify-ngspice" => common.push((arg, String::new())),
            _ => {
                let val = args
                    .next()
                    .filter(|s| !s.starts_with("--"))
                    .ok_or_else(|| format!("missing value for {arg}"))?;
                common.push((arg, val));
            }
        }
    }
    // Bound the Cartesian product before replicating common options per corner.
    let mut temperatures = 0usize;
    let mut points = corners.len();
    for (key, value) in &common {
        match key.as_str() {
            "--temp" => temperatures += value.split(',').count(),
            "--set" | "--vctrl" => points = points.saturating_mul(value.split(',').count()),
            _ => {}
        }
    }
    crate::limits::points("PVT sweep", points.saturating_mul(temperatures.max(1)))?;
    let corners: Vec<_> = corners
        .into_iter()
        .map(|(name, file)| {
            let options = common
                .iter()
                .map(|(flag, value)| (flag.clone(), value.replace("{corner}", &name)))
                .collect();
            Corner {
                name,
                file,
                options,
            }
        })
        .collect();
    let first = corners
        .first()
        .ok_or("study requires at least one --corner")?;
    check_output_paths(&analysis, &corners)?;
    if analysis == "sim" && (prune || first.value("--analysis") == Some("op")) {
        return pruning::run(&corners, jobs, prune);
    }
    let jobs = jobs.unwrap_or_else(|| thread::available_parallelism().map_or(1, usize::from));
    if analysis == "pss" {
        return tuning::run(&corners, jobs);
    }
    let executable = env::current_exe()?;
    let json = crate::outcome::json() || corners.iter().all(|c| c.value("--json-out") == Some("-"));
    let soa = first.value("--soa").is_some();
    // Keep file writers, diagnostics and unsupported decks on the original
    // child path. The in-process path stages complete reports before emitting
    // anything, so it can also fall back after a late binding or solve error.
    let mut reports = shared::reports(&corners, jobs).map(Vec::into_iter);
    // A child's stdout is a preview. Assemble the study from complete
    // reports before applying the parent invocation's own row limit.
    let scratch = (json && reports.is_none())
        .then(crate::Scratch::new)
        .transpose()
        .map_err(crate::outcome::output)?;
    let execute = |corner: &Corner| -> io::Result<_> {
        let mut child = Command::new(&executable);
        child.env("ZAMS_NGSPICE_COMPAT", "native");
        child
            .args([&analysis, "--netlist", &corner.file])
            .args(corner.args())
            .args(crate::cards::startup_args());
        if let Some(dir) = &scratch {
            let path = dir.0.join(format!("{}.json", corner.name));
            // Even when publication fails, stdout carries the child's diagnostics.
            let mut output = child.arg("--json").arg("-o").arg(&path).output()?;
            if matches!(output.status.code(), Some(0 | 1 | 5)) {
                output.stdout = std::fs::read(path)?;
            } else if !crate::outcome::json() {
                output.stdout.clear();
            }
            Ok(output)
        } else {
            child.output()
        }
    };
    let profile = first.value("--profile").is_some();
    let grouped = json && (crate::outcome::json() || !profile || corners.len() != 1);
    let mut legacy = Vec::new();
    if grouped {
        write!(
            crate::outcome::stdout(),
            "{{{}\"corners\":[",
            crate::JSON_V1_PREFIX
        )?;
    }
    let mut failed = Vec::new();
    let mut exit = crate::Exit::Ok;
    for batch in corners.chunks(jobs) {
        thread::scope(|scope| -> Result<()> {
            let runs: Vec<_> = batch
                .iter()
                .map(|corner| {
                    reports
                        .is_none()
                        .then(|| scope.spawn(move || execute(corner)))
                })
                .collect();
            for (corner, run) in batch.iter().zip(runs) {
                let name = &corner.name;
                let output = match run {
                    Some(handle) => handle.join().map_err(|_| "corner worker panicked")??,
                    None => reports
                        .as_mut()
                        .and_then(Iterator::next)
                        .ok_or("missing corner report")?,
                };
                let report = (json && !output.stdout.is_empty())
                    .then(|| std::str::from_utf8(&output.stdout))
                    .transpose()?
                    .map(str::trim);
                let fields = report
                    .filter(|_| crate::outcome::json() || soa)
                    .map(crate::machine::object)
                    .transpose()?
                    .unwrap_or_default();
                if crate::outcome::json() {
                    let mut parent = crate::outcome::report();
                    if let Some(items) = fields.get("diagnostics") {
                        parent
                            .diagnostics
                            .extend(crate::machine::corner_items(name, items)?);
                    }
                    if let Some(items) = fields.get("artifacts") {
                        parent
                            .artifacts
                            .extend(crate::machine::corner_items(name, items)?);
                    }
                }
                let report = report.filter(|_| matches!(output.status.code(), Some(0 | 1 | 5)));
                let summary = report
                    .map(|text| crate::sim::summary::read(text, |j| j.skip_value(8)))
                    .transpose()
                    .map_err(|e| format!("corner {name}: {e}"))?;
                if grouped {
                    if name != &first.name {
                        write!(crate::outcome::stdout(), ",")?;
                    }
                    // SOA puts every monitor in one summary, with checks at point zero.
                    // Give that point a run so check indices remain distinct across corners.
                    let soa_run = fields
                        .get("summary")
                        .filter(|_| soa)
                        .map(|s| format!("[{s}]"));
                    let runs = soa_run.as_deref().or_else(|| summary.and_then(|s| s.runs));
                    print_corner(name, report, runs, fields.get("checks").copied())?;
                    // Profile consumers also look up timings by corner name.
                    if profile
                        && !crate::outcome::json()
                        && !matches!(name.as_str(), "corners" | "schema_version")
                    {
                        legacy.push(format!(
                            "{}:{}",
                            crate::quoted(name),
                            report.unwrap_or("null")
                        ));
                    }
                } else {
                    if !json && (output.status.success() || !output.stdout.is_empty()) {
                        writeln!(crate::outcome::stdout(), "[{name}]")?;
                    }
                    crate::outcome::stdout().write_all(&output.stdout)?;
                }
                if !output.stderr.is_empty() {
                    let message = String::from_utf8_lossy(&output.stderr);
                    if output.status.success() {
                        // Native load receipts precede the corner report, just
                        // as they do when shared::reports loads in-process.
                        let mut lines = message.as_ref();
                        while lines.starts_with("OSDI realpath=") {
                            let Some((receipt, rest)) = lines.split_once('\n') else {
                                break;
                            };
                            writeln!(io::stderr(), "{receipt}")?;
                            lines = rest;
                        }
                        if !lines.is_empty() {
                            writeln!(io::stderr(), "[{name}] {lines}")?;
                        }
                    } else {
                        let detail = message.strip_prefix("zams: ").unwrap_or(&message);
                        writeln!(io::stderr(), "zams: [{name}] {}", detail.trim_end())?;
                    }
                }
                if !output.status.success() {
                    exit = exit.merge(crate::Exit::from_code(output.status.code()));
                    failed.push(name.clone());
                }
            }
            Ok(())
        })?;
    }
    if grouped {
        write!(crate::outcome::stdout(), "]")?;
        for field in legacy {
            write!(crate::outcome::stdout(), ",{field}")?;
        }
        writeln!(crate::outcome::stdout(), "}}")?;
    }
    if failed.is_empty() {
        Ok(())
    } else {
        Err(exit.error(format!("failed corners: {}", failed.join(", "))))
    }
}

// Forward the run array verbatim so a sweep is never nested as one run.
fn print_corner(
    name: &str,
    report: Option<&str>,
    runs: Option<&str>,
    checks: Option<&str>,
) -> io::Result<()> {
    write!(
        crate::outcome::stdout(),
        "{{\"name\":{},\"runs\":",
        crate::quoted(name)
    )?;
    let Some(text) = report else {
        write!(crate::outcome::stdout(), "[],\"failed\":true}}")?;
        return Ok(());
    };
    if let Some(runs) = runs {
        write!(crate::outcome::stdout(), "{runs}")?;
        if crate::outcome::json() {
            let checks = checks.unwrap_or("[]");
            write!(crate::outcome::stdout(), r#","checks":{checks}"#)?;
        }
        write!(crate::outcome::stdout(), "}}")?;
    } else {
        write!(crate::outcome::stdout(), "[{text}]}}")?;
    }
    Ok(())
}

// A canonical path covers symlinks and not-yet-created leaves. Existing
// files may also have several names pointing at the same inode.
#[derive(Default)]
struct Destinations {
    paths: BTreeSet<PathBuf>,
    #[cfg(unix)]
    files: BTreeSet<(u64, u64)>,
}

#[cfg(unix)]
fn identity(meta: &std::fs::Metadata) -> (u64, u64) {
    use std::os::unix::fs::MetadataExt;
    (meta.dev(), meta.ino())
}

impl Destinations {
    // Match sim::flight_record_path. A multi-point run writes one file per
    // point and never opens the unsuffixed path.
    fn flight_records(&mut self, path: &Path, points: usize) -> Result<()> {
        if points <= 1 {
            return self.insert(path);
        }
        let stem = path
            .file_stem()
            .ok_or("--flight-record requires a file name")?;
        for point in 0..points {
            let mut name = stem.to_owned();
            name.push(format!(".p{point}"));
            if let Some(ext) = path.extension() {
                name.push(".");
                name.push(ext);
            }
            self.insert(&path.with_file_name(name))?;
        }
        Ok(())
    }

    fn insert(&mut self, path: &Path) -> Result<()> {
        let dest = output_path(path)?;
        let unique = match dest.symlink_metadata() {
            Ok(meta) => {
                // output_path resolves live links. A remaining link is
                // dangling and a direct writer could follow it on creation.
                if !meta.is_file() {
                    return Err(
                        format!("PVT output must be a regular file: {}", path.display()).into(),
                    );
                }
                #[cfg(unix)]
                {
                    self.files.insert(identity(&meta))
                }
                #[cfg(not(unix))]
                true
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => true,
            Err(e) => return Err(e.into()),
        };
        if !unique || !self.paths.insert(dest.clone()) {
            return Err(format!(
                "duplicate PVT output {} (use {{corner}} in output paths)",
                dest.display()
            )
            .into());
        }
        Ok(())
    }

    fn check_inputs(&self, inputs: &BTreeSet<PathBuf>) -> Result<()> {
        for path in inputs {
            let collision = self.paths.contains(path);
            #[cfg(unix)]
            let collision = collision
                || (!self.files.is_empty() && self.files.contains(&identity(&path.metadata()?)));
            if collision {
                return Err(format!("PVT output would overwrite input {}", path.display()).into());
            }
        }
        Ok(())
    }
}

fn check_output_paths(analysis: &str, corners: &[Corner]) -> Result<()> {
    let mut outputs = Destinations::default();
    for corner in corners {
        for (flag, value) in &corner.options {
            match flag.as_str() {
                "--json-out" if analysis == "sim" && value == "-" => {}
                "--raw-out" | "--wave-out" | "--csv-out" | "--json-out" | "-o" | "--out"
                | "--save-state" | "--info-out" => outputs.insert(Path::new(value))?,
                _ => {}
            }
        }
    }
    // Only sim can write files without an explicit destination. A probe
    // suppresses .control writers. Preserve normal per-corner diagnostics
    // when there is no file to protect.
    if outputs.paths.is_empty()
        && corners.iter().all(|c| {
            c.value("--flight-record").is_none()
                && (analysis != "sim"
                    || c.value("--probe").is_some()
                    || matches!(Path::new(&c.file).try_exists(), Ok(false)))
        })
    {
        return Ok(());
    }

    let mut inputs = BTreeSet::new();
    let mut missing = BTreeSet::new();
    for corner in corners {
        // Select the same transient sweep as the child. Other Spectre
        // analyses can have independent axes in the same corner file.
        let mut cards = crate::cards::Cards::load_with_line_meters(
            Path::new(&corner.file),
            false,
            Some("tran"),
            false,
        )?;
        let mut flags = BTreeMap::new();
        for (key, value) in &corner.options {
            if matches!(key.as_str(), "--temp" | "--set" | "--osdi") {
                crate::collect_override(&mut flags, key.clone(), value)?;
            } else {
                flags.insert(key.clone(), value.clone());
            }
        }
        crate::deck::apply_overrides(&mut cards, &flags)?;
        if analysis == "sim" && cards.control.present {
            flags.insert("--netlist".into(), corner.file.clone());
            let control = crate::sim::control::requests(&cards, &flags)?;
            // An explicit raw output was already registered above and
            // suppresses every deck request, just as it does in sim.
            if !flags.contains_key("--raw-out") {
                for request in control.requests {
                    outputs.insert(&request.file)?;
                }
            }
        }
        inputs.extend(cards.inputs.iter().cloned());
        // Spectre keeps embedded SPICE cards in its templates, outside cards.lines.
        let has_nport = cards
            .lines
            .iter()
            .any(|line| crate::cards::split(&line.text).0.starts_with(['y', 'Y']));
        let flight = corner.value("--flight-record");
        if cards.has_deferred_cards() || !cards.spectre.is_empty() || has_nport || flight.is_some()
        {
            let seed = corner
                .value("--param-seed")
                .map(crate::integer)
                .transpose()?
                .unwrap_or(0);
            let template = crate::front::Template::new(&cards, seed)?;
            if let Some(path) = flight {
                outputs.flight_records(Path::new(path), template.point_count())?;
            }
            for index in 0..template.point_count() {
                let (deck, _, _, _, _, _, rf, ..) = template.elaborate(index, &mut inputs)?;
                for instance in rf.nports {
                    match instance.file.canonicalize() {
                        Ok(path) => {
                            inputs.insert(path);
                        }
                        // Let sim diagnose the file in its own corner. Reserve
                        // the missing leaf so another job cannot create it.
                        Err(e) if e.kind() == io::ErrorKind::NotFound => {
                            if let Ok(path) = output_path(&instance.file) {
                                missing.insert(path);
                            }
                        }
                        Err(e) => {
                            return Err(format!(
                                "corner {}: {}: {e}",
                                corner.name,
                                instance.file.display()
                            )
                            .into())
                        }
                    }
                }
                for path in deck.libraries {
                    inputs.insert(path.canonicalize()?);
                }
            }
        } else {
            for (cmd, path) in cards.lines.iter().map(|l| crate::cards::split(&l.text)) {
                if cmd.eq_ignore_ascii_case("pre_osdi") {
                    inputs.insert(Path::new(path).canonicalize()?);
                }
            }
        }
        for (flag, value) in &corner.options {
            match flag.as_str() {
                "--osdi" => {
                    for path in crate::osdi_paths(value) {
                        inputs.insert(Path::new(path).canonicalize()?);
                    }
                }
                "--parasitics" | "--dspf" | "--vams" | "--typed-vams" | "--restart"
                | "--restore" => {
                    inputs.insert(Path::new(value).canonicalize()?);
                }
                _ => {}
            }
        }
    }
    if let Some(path) = outputs.paths.intersection(&missing).next() {
        return Err(format!("PVT output would overwrite input {}", path.display()).into());
    }
    outputs.check_inputs(&inputs)
}
