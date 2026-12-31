//! Sign off a frozen set of externally selected paths against standalone ngspice.
use std::io::{self, Write as _};
mod circuit;
mod clock;
mod input;
mod measure;
mod power;
mod sdf;
use crate::{
    compile::file_digest,
    parse_flags,
    rc::{slice::Extraction, Network},
    source_text::{open_input_file, read_regular_string},
    Result, Scratch,
};
use circuit::{Design, PathCircuit};
use input::{Dump, TimingPath};
use measure::Bench;
use sdf::Sdf;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    fs,
    num::NonZeroUsize,
    path::{Path, PathBuf},
};
use zams_cli::{
    json_envelope::{Envelope, Provenance, Status},
    pdk_install::{hex, sha256_bytes},
    quote_json as q,
};

fn digest(data: &[u8]) -> String {
    hex(&sha256_bytes(data))
}
fn object<T>(values: &BTreeMap<String, T>, render: impl Fn(&T) -> String) -> String {
    values
        .iter()
        .map(|(k, v)| format!("{}:{}", q(k), render(v)))
        .collect::<Vec<_>>()
        .join(",")
}
struct Options {
    file: String,
    min: usize,
    step: f64,
    stop: f64,
    flags: BTreeMap<String, String>,
}
fn parse(args: Vec<String>) -> Result<Option<Options>> {
    if args.iter().any(|a| a == "--preset") {
        return Err("--preset is incompatible with STA paths: mx lumps coupling capacitors".into());
    }
    let Some(mut flags) = parse_flags(
        args,
        &[
            "--sta-paths",
            "--min-paths",
            "--threads",
            "--max-step",
            "--stop",
            "--json",
            "--sdf",
            "--osdi",
        ],
    )?
    else {
        return Ok(None);
    };
    flags.entry("--threads".into()).or_insert("1".into());
    crate::analysis::threads(&flags)?;
    let min = flags
        .get("--min-paths")
        .map_or(Ok(100), |v| v.parse::<usize>())?;
    let time = |key, default| {
        flags
            .get(key)
            .map_or(Ok(default), |v| crate::number(key, v))
    };
    let step = time("--max-step", 1e-12)?;
    let stop = time("--stop", 4e-9)?;
    if min == 0 || !(step > 0. && stop > step && stop.is_finite()) {
        return Err("invalid --min-paths, --max-step or --stop".into());
    }
    Ok(Some(Options {
        file: flags["--sta-paths"].clone(),
        min,
        step,
        stop,
        flags,
    }))
}

fn prepare<'a>(
    opts: &Options,
    d: &'a Dump,
    hashes: &mut BTreeMap<String, String>,
) -> Result<Design<'a>> {
    let power = d.validate(opts.min)?;
    let terminals: BTreeMap<_, _> = d
        .pins
        .values()
        .map(|p| (p.name.to_ascii_lowercase(), p.net.clone()))
        .collect();
    if terminals.len() != d.pins.len() {
        return Err("case-ambiguous pins".into());
    }
    let rc = Extraction::bind(Network::load_wires(&d.files["spef"])?, &terminals)?;
    let scratch = Scratch::new()?;
    // Scope ngspice startup files to its own working directory.
    let reference = scratch.0.join("ngspice");
    fs::create_dir(&reference)?;
    let ng = crate::ngspice_binary(None)?;
    hashes.insert("ngspice".into(), file_digest(&ng)?);
    let mut flags = BTreeMap::from([("--threads".to_owned(), opts.flags["--threads"].clone())]);
    if let Some(paths) = opts.flags.get("--osdi") {
        let mut init = String::new();
        for (i, path) in crate::osdi_paths(paths).enumerate() {
            let name = format!("model{i}.osdi");
            let staged = reference.join(&name);
            io::copy(
                &mut open_input_file(Path::new(path))?,
                &mut fs::File::create(&staged)?,
            )?;
            hashes.insert(name.clone(), file_digest(&staged)?);
            // .spiceinit runs before deck parsing. pre_osdi belongs to a
            // deck control block and is not a startup command.
            writeln!(init, "osdi ./{name}")?;
        }
        fs::write(reference.join(".spiceinit"), init)?;
        flags.insert("--osdi".into(), paths.clone());
    }
    let models = zams_api::clean_canonicalize(&d.files["models"])?;
    let cells = zams_api::clean_canonicalize(&d.files["cells"])?;
    let library = circuit::subckts(&read_regular_string(&cells)?, cells.parent().unwrap())?;
    let ports = library.ports;
    // Keep the hashed input immutable and give both solvers identical bytes
    // under the same deterministic include name in their working directories.
    let cells = if let Some(text) = library.normalized {
        let name = format!("cells-{}.sp", digest(text.as_bytes()));
        fs::write(scratch.0.join(&name), &text)?;
        fs::write(reference.join(&name), &text)?;
        PathBuf::from(name)
    } else {
        cells
    };
    let mut header = format!("OpenSTA path\n.lib \"{}\" {}\n.include \"{}\"\n.temp {}\n.option reltol=1e-5\nVrail vdd 0 {}\n",
        models.display(), d.section, cells.display(), d.corner["nom_temperature"], d.vdd()
    );
    power.stamp(&mut header)?;
    let bench = Bench {
        scratch,
        flags,
        ng,
        step: opts.step,
        stop: opts.stop,
        launch: opts.stop / 4.,
        header,
    };
    let mut drivers = BTreeMap::new();
    for pin in d.pins.values().filter(|pin| pin.driver) {
        drivers
            .entry(pin.net.as_str())
            .and_modify(|p| *p = None)
            .or_insert(Some(pin));
    }
    Ok(Design {
        dump: d,
        fanin: circuit::combinational_fanin(d)?,
        power,
        cell_driven: d
            .pins
            .values()
            .filter(|pin| pin.driver && !pin.cell.is_empty())
            .map(|pin| pin.net.as_str())
            .collect(),
        drivers,
        rc,
        ports,
        bench,
    })
}
fn combine(a: Status, b: Status) -> Status {
    if [a, b].contains(&Status::Fail) {
        Status::Fail
    } else if a == Status::Pass && b == Status::Pass {
        Status::Pass
    } else {
        Status::Inconclusive
    }
}
fn slack(setup: bool, required: f64, arrival: f64) -> f64 {
    if setup {
        required - arrival
    } else {
        arrival - required
    }
}
fn evaluate(
    design: &Design<'_>,
    path: &TimingPath,
    sdf: &mut Sdf,
) -> Result<(Status, String, f64)> {
    let circuit = PathCircuit::new(design, path)?;
    let (vector, quiet) = circuit.quiet()?;
    let gate = |trial: &measure::Trial| {
        design
            .bench
            .gate(trial, &circuit.probes)
            .unwrap_or_else(|e| {
                (
                    Status::Inconclusive,
                    format!(
                        r#"{{"status":"INCONCLUSIVE","zams_delay":{:e},"reason":{}}}"#,
                        trial.delay(),
                        q(&design.bench.reason(e))
                    ),
                )
            })
    };
    let (qs, qjson) = gate(&quiet);
    let launch = path.points[0].arrival;
    let sta = path.points.last().unwrap().arrival - launch;
    let gap = quiet.delay() - sta;
    let quiet_slack = slack(design.dump.setup, path.required, launch + quiet.delay());
    // A later failure must not hide a measured quiet mismatch.
    let mut fields = format!(
        r#""quiet":{qjson},"sta_delay":{sta:e},"sta_gap":{gap:e},"launch_arrival":{launch:e},"required":{:e},"required_source":"opensta","quiet_slack":{quiet_slack:e},"vector":{{{}}}"#,
        path.required,
        object(&vector, bool::to_string)
    );
    let (aligned, drivers, estimated) = match circuit.aligned(&vector, &quiet) {
        Ok(pair) => pair,
        Err(e) => {
            write!(
                fields,
                r#","timing_met":null,"aligned":{{"status":"INCONCLUSIVE","reason":{}}}"#,
                q(&design.bench.reason(e))
            )?;
            return Ok((combine(qs, Status::Inconclusive), fields, gap));
        }
    };
    let (aligned_status, ajson) = gate(&aligned);
    let mut status = combine(qs, aligned_status);
    let aligned_slack = slack(design.dump.setup, path.required, launch + aligned.delay());
    let timing_met = if estimated {
        status = combine(status, Status::Inconclusive);
        "null"
    } else if aligned_slack >= 0. {
        "true"
    } else {
        "false"
    };
    write!(
        fields,
        r#","aligned":{ajson},"aligned_gap":{:e},"slack":{aligned_slack:e},"timing_met":{},"aggressors":[{drivers}]"#,
        aligned.delay() - sta,
        timing_met
    )?;
    match circuit.attribution(&vector, &quiet, &aligned) {
        Ok(stages) => {
            write!(fields, r#","stages":[{stages}]"#)?;
            if estimated {
                fields.push_str(r#","reason":"Missing clock period. Diagnostic assumes 50% duty cycle. Repeat OpenSTA extraction.""#);
            }
        }
        Err(e) => {
            status = combine(status, Status::Inconclusive);
            write!(fields, r#","reason":{}"#, q(&design.bench.reason(e)))?;
        }
    }
    if status == Status::Pass {
        sdf.record(path, &aligned.times, design.dump.setup);
    }
    Ok((status, fields, gap))
}
fn stats(mut gaps: Vec<(f64, &str)>) -> String {
    if gaps.is_empty() {
        return r#"{"p50":null,"p95":null,"max":null,"outliers":[]}"#.into();
    }
    gaps.sort_by(|a, b| a.0.total_cmp(&b.0));
    let percentile = |p: usize| gaps[(p * gaps.len()).div_ceil(100) - 1].0;
    let mut magnitude: Vec<_> = gaps.iter().map(|(v, _)| v.abs()).collect();
    magnitude.sort_by(f64::total_cmp);
    let limit = magnitude[(95 * gaps.len()).div_ceil(100) - 1];
    let outliers = gaps
        .iter()
        .filter(|(v, _)| v.abs() >= limit)
        .map(|(v, k)| format!(r#"{{"endpoint":{},"gap":{v:e}}}"#, q(k)))
        .collect::<Vec<_>>()
        .join(",");
    format!(
        r#"{{"p50":{:e},"p95":{:e},"max":{:e},"outliers":[{outliers}]}}"#,
        percentile(50),
        percentile(95),
        percentile(100)
    )
}
fn execute(opts: Options) -> Result<Status> {
    let text = crate::source_text::read_input_text(
        Path::new(&opts.file),
        crate::source_text::MAX_DATA_BYTES,
    )?;
    let d = Dump::parse(&text, Path::new(&opts.file).parent().unwrap())?;
    if let Some(output) = opts.flags.get("--sdf") {
        let target = crate::output_path(Path::new(output))?;
        let models = opts
            .flags
            .get("--osdi")
            .into_iter()
            .flat_map(|paths| crate::osdi_paths(paths))
            .map(Path::new);
        if d.files
            .values()
            .map(PathBuf::as_path)
            .chain([Path::new(&opts.file)])
            .chain(models)
            .any(|path| zams_api::clean_canonicalize(path).is_ok_and(|p| p == target))
        {
            return Err(crate::Exit::Usage.error("--sdf would overwrite a signoff input"));
        }
    }
    let mut hashes = d.hashes.clone();
    hashes.insert("paths".into(), digest(text.as_bytes()));
    // A special file named by the dump is an input error, just like a
    // special file passed directly to --sta-paths.
    let design = match prepare(&opts, &d, &mut hashes) {
        Err(e)
            if e.downcast_ref::<io::Error>()
                .is_some_and(|e| e.kind() == io::ErrorKind::InvalidInput) =>
        {
            return Err(e)
        }
        result => result,
    };
    let mut status = if design.is_ok() {
        Status::Pass
    } else {
        Status::Inconclusive
    };
    let mut sdf = Sdf::default();
    let mut rows = Vec::new();
    let mut gaps = Vec::new();
    let mut passed = 0;
    for path in &d.paths {
        let result = match &design {
            Ok(design) => evaluate(design, path, &mut sdf).map_err(|e| design.bench.reason(e)),
            Err(e) => Err(e.to_string()),
        };
        let (s, fields) = match result {
            Ok((s, fields, gap)) => {
                gaps.push((gap, path.endpoint.as_str()));
                (s, fields)
            }
            Err(e) => (
                Status::Inconclusive,
                format!(r#""timing_met":null,"reason":{}"#, q(&e)),
            ),
        };
        passed += usize::from(s == Status::Pass);
        status = combine(status, s);
        rows.push(format!(
            r#"{{"endpoint":{},"status":"{}",{fields}}}"#,
            q(&path.endpoint),
            s.label()
        ));
    }
    if let Some(file) = opts.flags.get("--sdf") {
        sdf.write(file, &d.top).map_err(crate::outcome::output)?;
    }
    let input_error = design
        .as_ref()
        .err()
        .map(|e| q(&e.to_string()))
        .unwrap_or_else(|| "null".to_owned());
    let payload = format!(
        r#"{{"input_error":{input_error},"total":{},"passed":{passed},"min_paths":{},"unannotated":{},"mode":"{}","max_step":{:e},"stop":{:e},"corner":{{{}}},"section":{},"hashes":{{{}}},"attribution_order":["table","wire","slew","coupling"],"sta_gap":{},"paths":[{}],"sdf_conflicts":[{}]}}"#,
        rows.len(),
        opts.min,
        d.unannotated,
        if d.setup { "setup" } else { "hold" },
        opts.step,
        opts.stop,
        object(&d.corner, f64::to_string),
        q(&d.section),
        object(&hashes, |s| q(s)),
        stats(gaps),
        rows.join(","),
        sdf.conflicts.join(",")
    );
    let report = Envelope {
        schema: "zams.sta_paths/1",
        status,
        // This is a serial, ordered path campaign. --threads controls
        // workers inside each simulation, as for check --manifest.
        provenance: Provenance {
            command: "check --sta-paths",
            input: Some((&opts.file, text.as_bytes())),
            threads: NonZeroUsize::MIN,
            deterministic: true,
        },
        payload: &payload,
    };
    writeln!(crate::outcome::stdout(), "{}", report.json()?)?;
    Ok(status)
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(options) = parse(args)? else {
        println!("{}", super::HELP);
        return Ok(());
    };
    crate::outcome::phase(crate::Exit::Input);
    let status = execute(options)?;
    let exit = match status {
        Status::Pass => crate::Exit::Ok,
        Status::Fail => crate::Exit::Fail,
        _ => crate::Exit::Inconclusive,
    };
    crate::outcome::check(crate::outcome::Check::new("sta_paths", "agreement", exit));
    Ok(())
}

#[test]
fn extracted_net_lookup_folds_case_without_dump_normalization() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("stub.spef");
    fs::write(
        &path,
        "*C_UNIT 1 FF\n*D_NET Unused 5\n*CAP\n1 Unused:1 5\n*END\n",
    )?;
    let rc = Extraction::bind(Network::load_wires(&path)?, &BTreeMap::new())?;
    assert!(rc.has_net("Unused"));
    assert!(rc.has_net("unused"));
    assert!(!rc.has_net("absent"));
    Ok(())
}

#[test]
fn early_arrival_violates_hold_but_meets_setup() {
    let required = 100e-12;
    let arrival = 80e-12;
    assert!((slack(false, required, arrival) + 20e-12).abs() < 1e-18);
    assert!((slack(true, required, arrival) - 20e-12).abs() < 1e-18);
    assert!(!slack(false, required, required).is_sign_negative());
}
