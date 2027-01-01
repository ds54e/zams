//! Cold, same-binary transient replays on sim's lossless print grid.
use crate::{
    compile::digest, deck, help, machine, outcome, parse_flags_with_inputs,
    probe_core::crossing_coordinate, quoted, regular_output_path, Exit, Result, Scratch,
};
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{BufReader, Write},
    path::Path,
    process::Command,
};
use zams_cli::{cosim_config::reader::Json, pdk_install::hex, publish, xwf2::Reader};
use zams_solve::determinism_cert::{
    certify_reproducibility, CertReport, CertRun, CertVerdict,
    DeterminismClass::{D0StrictZeroUlp, D1SameBinaryCrossThread},
    IsaTier, Preset,
};

const HELP: &str = "Usage: zams cert FILE.sp --probe NODE [--preset cx|ax] [--thread-set 1,4] [--out FILE] [--json]
       zams cert FILE.sp --verify FILE [--json]
Alias: zams check --cert FILE.sp [OPTIONS]
Certify one transient voltage on the .tran print grid. D0 repeats the 1-worker
solve. D1 compares worker counts in the same binary. Both require zero ULP
across times, voltages and the first midrange crossing time (first sample
for a flat signal). Signed zeros differ. No cross-preset accuracy claim.
  --probe NODE          Select one node, e.g. out or 'v(out)'.
  --preset cx|ax     Use this sim preset for every solve (default cx).
  --thread-set LIST        Distinct counts from 1 through 256 including 1 and
                        at least one other count (default 1,4).
  --out FILE            Save a passing JSON certificate with binary64 bits.
  --verify FILE         Repeat the saved settings and compare all bits and
                        SHA-256 digests. Explicit settings must match.
  --json                Report checks and digests in zams.result/3.
Exit 1 on mismatch, 2 on usage errors and 3 on invalid input.";

pub(super) fn handles(args: &[String]) -> bool {
    let mut words = args.iter().filter(|s| *s != "--json" && !help::is_help(s));
    match words.next().map(String::as_str) {
        Some("cert") => true,
        Some("check") => words.any(|s| s == "--cert"),
        _ => false,
    }
}

struct Plan {
    probe: String,
    preset: Preset,
    threads: Vec<usize>,
}

impl Plan {
    fn new(probe: &str, preset: &str, workers: &str) -> Result<Self> {
        let (node, reference) = deck::voltage_terminals(probe)?;
        if reference.is_some() {
            return Err("--probe requires one voltage node".into());
        }
        let probe = deck::Probe::Voltage(node.to_ascii_lowercase()).to_string();
        use crate::solver_options::{Preset as TransientPreset, Surface};
        let inputs = BTreeMap::from([("--preset".into(), preset.to_owned())]);
        let solver = Surface::Cert.resolve(&inputs)?;
        let preset = match solver.preset {
            TransientPreset::Cx => Preset::Cx,
            TransientPreset::Ax => Preset::Ax,
            TransientPreset::Mx | TransientPreset::Vx => {
                return Err("--preset requires cx or ax".into())
            }
        };
        let mut threads = workers
            .split(',')
            .map(|n| crate::analysis::worker_count("--thread-set", n))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        threads.sort_unstable();
        if threads.len() < 2 || threads[0] != 1 || threads.windows(2).any(|w| w[0] == w[1]) {
            return Err(
                "thread set requires distinct counts including 1 and another worker count".into(),
            );
        }
        Ok(Self {
            probe,
            preset,
            threads,
        })
    }

    fn preset_name(&self) -> &'static str {
        match self.preset {
            Preset::Cx => "cx",
            Preset::Ax => "ax",
            Preset::Mx => "mx",
        }
    }

    fn thread_list(&self) -> String {
        self.threads
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",")
    }

    fn from_flags(flags: &BTreeMap<String, String>, saved: Option<&Self>) -> Result<Self> {
        let value = |key| flags.get(key).map(String::as_str);
        let probe = value("--probe")
            .or_else(|| saved.map(|p| p.probe.as_str()))
            .ok_or("missing --probe NODE")?;
        let preset = value("--preset").unwrap_or_else(|| saved.map_or("cx", Self::preset_name));
        let defaults = saved.map(Self::thread_list);
        let workers = value("--thread-set")
            .or(defaults.as_deref())
            .unwrap_or("1,4");
        Self::new(probe, preset, workers)
    }

    // Use the ordinary transient command so both preset expansions,
    // device models and initial conditions follow sim, with no shared state.
    fn solve(&self, exe: &Path, deck: &Path, threads: usize) -> Result<(Trace, TrialStats)> {
        let dir = Scratch::new()?;
        let path = dir.0.join("print.zwf");
        let output = Command::new(exe)
            .args(["sim", "--netlist"])
            .arg(deck)
            .args(["--probe", &self.probe, "--preset", self.preset_name()])
            .args(["--threads", &threads.to_string()])
            .args(["--wave-grid", "print", "--wave-out"])
            .arg(&path)
            .args(["--json", "--phase-counters"])
            .args(crate::cards::startup_args())
            .output()?;
        let diagnostics = outcome::child_diagnostics(&output.stderr);
        if !output.status.success() {
            return Err(Exit::from_code(output.status.code()).error(format!(
                "{threads}-worker transient failed: {}",
                String::from_utf8_lossy(diagnostics).trim()
            )));
        }
        let text = std::str::from_utf8(&output.stdout)?;
        let stats = TrialStats::parse(text, threads)?;
        outcome::report().observe_child(text, Some(threads))?;
        let mut wave = Reader::open(File::open(path)?)?;
        if wave.run_count() != 1 || wave.rows() == 0 {
            return Err(outcome::input("cert requires a single nonempty .tran run"));
        }
        let column = wave
            .labels()
            .iter()
            .position(|label| label.eq_ignore_ascii_case(&self.probe))
            .ok_or_else(|| outcome::input(format!("missing probe {}", self.probe)))?;
        let times = wave.samples(wave.time_column()?, 0..wave.rows())?;
        let waveform = wave.samples(column, 0..wave.rows())?;
        let spec_seconds = midrange_time(&times, &waveform)?;
        let trace = Trace {
            times,
            waveform,
            spec_seconds,
        };
        Ok((trace, stats))
    }

    fn certify(&self, exe: &Path, deck: &Path, binary_id: &str) -> Result<Certification> {
        let (mut traces, trials): (Vec<_>, Vec<_>) = std::iter::once(1)
            .chain(self.threads.iter().copied())
            .map(|n| self.solve(exe, deck, n))
            .collect::<Result<_>>()?;
        // Include both baselines in the span, even when they differ and
        // lie on opposite sides of a multi-worker sample.
        let runs = traces
            .iter()
            .zip(&trials)
            .map(|(trace, stats)| trace.run(self, binary_id, stats.threads))
            .collect::<Vec<_>>();
        let d0 = certify_reproducibility(D0StrictZeroUlp, &runs[..2]);
        let d1 = certify_reproducibility(D1SameBinaryCrossThread, &runs);
        Ok(Certification {
            first: traces.swap_remove(0),
            trials,
            d0,
            d1,
        })
    }
}

struct Certification {
    first: Trace,
    trials: Vec<TrialStats>,
    d0: CertReport,
    d1: CertReport,
}

// sim reports its solver budget even for a serial-sized problem. Keep the
// measured last-step matrix size alongside it, including both D0 trials.
struct TrialStats {
    threads: usize,
    structural_nnz: usize,
}

impl TrialStats {
    fn parse(text: &str, requested: usize) -> Result<Self> {
        let doc = machine::object(text)?;
        if doc.get("schema") != Some(&r#""zams.result/3""#)
            || doc.get("command") != Some(&r#""sim""#)
        {
            return Err("expected a zams.result/3 sim report".into());
        }
        let provenance = machine::object(doc.get("provenance").ok_or("missing sim provenance")?)?;
        let threads = provenance
            .get("threads")
            .ok_or("missing sim threads")?
            .parse()?;
        if threads != requested {
            return Err(format!("sim reported {threads} threads, requested {requested}").into());
        }
        let runs = machine::array(doc.get("runs").ok_or("missing sim runs")?)?;
        let [run] = runs.as_slice() else {
            return Err(outcome::input("cert requires a single .tran run"));
        };
        let run = machine::object(run)?;
        let counters = machine::object(
            run.get("phase_counters")
                .ok_or("missing sim phase counters")?,
        )?;
        let structural_nnz = counters
            .get("structural_nnz")
            .ok_or("missing sim structural_nnz")?
            .parse()?;
        Ok(Self {
            threads,
            structural_nnz,
        })
    }

    fn json(&self) -> String {
        format!(
            r#"{{"threads":{},"structural_nnz":{}}}"#,
            self.threads, self.structural_nnz
        )
    }
}

#[test]
fn trial_requires_matching_child_threads() {
    let report = r#"{
        "schema":"zams.result/3","command":"sim","provenance":{"threads":4},
        "runs":[{"phase_counters":{"structural_nnz":11}}]
    }"#;
    let stats = TrialStats::parse(report, 4).unwrap();
    assert_eq!((stats.threads, stats.structural_nnz), (4, 11));
    for field in ["", r#""threads":1"#, r#""threads":"4""#] {
        let changed = report.replace(r#""threads":4"#, field);
        assert!(TrialStats::parse(&changed, 4).is_err());
    }
}

// Measure on the recorded grid, independent of adaptive step locations.
fn midrange_time(times: &[f64], wave: &[f64]) -> Result<f64> {
    let lo = wave.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = wave.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let level = lo.midpoint(hi);
    if wave[0] == level {
        return Ok(times[0]);
    }
    for (t, v) in times.windows(2).zip(wave.windows(2)) {
        if (v[0] < level && v[1] >= level) || (v[0] > level && v[1] <= level) {
            return Ok(crossing_coordinate(t[0], t[1], v[0], v[1], level));
        }
    }
    Err("missing transient midrange crossing".into())
}

struct Trace {
    times: Vec<f64>,
    waveform: Vec<f64>,
    spec_seconds: f64,
}

impl Trace {
    fn run<'a>(&'a self, plan: &Plan, binary_id: &'a str, threads: usize) -> CertRun<'a> {
        CertRun {
            preset: plan.preset,
            threads,
            binary_id,
            isa: IsaTier::compiled(),
            times: &self.times,
            waveform: &self.waveform,
            spec_seconds: self.spec_seconds,
        }
    }
}

// Big-endian binary64 words give each value exactly 16 hex digits, sign first.
fn bits(values: &[f64]) -> Vec<u8> {
    values.iter().flat_map(|x| x.to_be_bytes()).collect()
}

fn decode_bits(token: &str) -> Result<Vec<f64>> {
    let s = token
        .strip_prefix('"')
        .and_then(|s| s.strip_suffix('"'))
        .ok_or("expected a hexadecimal string")?;
    let (words, tail) = s.as_bytes().as_chunks::<16>();
    if words.is_empty() || !tail.is_empty() || !s.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("expected 16 hex digits per sample".into());
    }
    words
        .iter()
        .map(|word| {
            let bits = u64::from_str_radix(std::str::from_utf8(word)?, 16)?;
            Ok(f64::from_bits(bits))
        })
        .collect()
}

struct Saved<'a> {
    fields: BTreeMap<String, &'a str>,
    plan: Plan,
    trace: Trace,
}

impl<'a> Saved<'a> {
    fn parse(text: &'a str) -> Result<Self> {
        let mut fields = machine::object(text)?;
        let times = decode_bits(fields.remove("time_bits").ok_or("missing time_bits")?)?;
        let waveform = decode_bits(
            fields
                .remove("waveform_bits")
                .ok_or("missing waveform_bits")?,
        )?;
        let get = |key: &str| {
            fields
                .get(key)
                .copied()
                .ok_or_else(|| format!("missing {key}"))
        };
        let string = |key: &str| -> Result<_> { Json::new(get(key)?, "certificate").string() };
        if string("schema")? != "zams.determinism_cert/1" || string("status")? != "PASS" {
            return Err("expected a passing zams.determinism_cert/1 certificate".into());
        }
        let plan = Plan::new(
            &string("probe")?,
            &string("preset")?,
            &machine::array(get("thread_set")?)?.join(","),
        )?;
        let [spec_seconds] = decode_bits(get("timing_bits")?)?[..] else {
            return Err("expected one timing measurement".into());
        };
        Ok(Self {
            fields,
            plan,
            trace: Trace {
                times,
                waveform,
                spec_seconds,
            },
        })
    }
}

fn check(name: &str, report: &CertReport, mismatch: Option<&str>) -> bool {
    let mut check = outcome::Check::new(name, "determinism", Exit::Ok);
    check.reason = match &report.verdict {
        CertVerdict::Fail(reasons) => Some(format!("{reasons:?}")),
        CertVerdict::Pass => mismatch.map(|field| format!("certificate mismatch in {field}")),
    };
    let passed = check.reason.is_none();
    if !passed {
        check.exit = Exit::Fail;
    }
    check.value = Some(report.max_ulp_diff as f64);
    check.max = Some(0.);
    check.unit = Some("ULP");
    outcome::check(check);
    passed
}

fn arguments(mut args: Vec<String>) -> Result<Option<BTreeMap<String, String>>> {
    // Normalize the check alias before resolving help or positional decks.
    let index = args
        .iter()
        .position(|a| a != "--json" && !help::is_help(a))
        .ok_or("missing cert command")?;
    args.swap(0, index);
    if args[0] == "check" {
        args[0] = "cert".into();
        args.remove(
            args.iter()
                .position(|a| a == "--cert")
                .ok_or("missing --cert")?,
        );
    }
    help::normalize(&mut args)?;
    let mut allowed = vec![
        "--netlist",
        "--probe",
        "--thread-set",
        "--out",
        "--verify",
        "--json",
    ];
    allowed.extend(crate::solver_options::transient_flags(
        crate::solver_options::Surface::Cert,
    ));
    parse_flags_with_inputs(
        args.into_iter().skip(1),
        &allowed,
        |_, _| false,
        |_| Ok("--netlist"),
    )
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = arguments(args)? else {
        writeln!(outcome::stdout(), "{HELP}")?;
        return Ok(());
    };
    let deck = Path::new(
        flags
            .get("--netlist")
            .ok_or("cert requires a transient deck")?,
    );
    if flags.contains_key("--out") && flags.contains_key("--verify") {
        return Err("specify only one of --out and --verify".into());
    }
    let saved_text = flags
        .get("--verify")
        .map(fs::read_to_string)
        .transpose()
        .map_err(outcome::input)?;
    let saved = saved_text
        .as_deref()
        .map(Saved::parse)
        .transpose()
        .map_err(|e| outcome::input(format!("invalid certificate: {e}")))?;
    let plan = Plan::from_flags(&flags, saved.as_ref().map(|s| &s.plan))?;

    outcome::phase(Exit::Input);
    let out = flags
        .get("--out")
        .map(|s| regular_output_path(Path::new(s)))
        .transpose()
        .map_err(outcome::output)?;
    if let Some(path) = out.as_ref().filter(|path| path.exists()) {
        // The child solves bind external networks after parsing the cards.
        let loaded = deck::load_transient_deck(deck, &flags)?;
        if loaded.inputs.contains(path) {
            return Err(outcome::output(format!(
                "output would overwrite input {}",
                path.display()
            )));
        }
    }
    let deck_id = digest(BufReader::new(File::open(deck)?))?;
    outcome::phase(Exit::Exec);
    let exe = std::env::current_exe()?;
    let binary_id = digest(BufReader::new(File::open(&exe)?))?;
    let Certification {
        first,
        trials,
        d0,
        d1,
    } = plan.certify(&exe, deck, &binary_id)?;
    let reference = first.run(&plan, &binary_id, trials[0].threads);
    let d0_pass = check("D0StrictZeroUlp", &d0, None);
    let d1_pass = check("D1SameBinaryCrossThread", &d1, None);
    let mut max_ulp_diff = d0.max_ulp_diff.max(d1.max_ulp_diff);
    let times = bits(reference.times);
    let waveform = bits(reference.waveform);
    let grid_digest = digest(&times[..])?;
    let waveform_digest = digest(&waveform[..])?;
    let timing_digest = digest(&reference.spec_seconds.to_be_bytes()[..])?;
    let preset = plan.preset_name();
    let threads = plan.thread_list();
    let trials = trials
        .iter()
        .map(TrialStats::json)
        .collect::<Vec<_>>()
        .join(",");
    let summary = [
        ("preset", quoted(preset)),
        ("probe", quoted(&plan.probe)),
        ("thread_set", format!("[{threads}]")),
        ("trials", format!("[{trials}]")),
        ("isa_tier", quoted(&format!("{:?}", reference.isa))),
        ("binary_id", quoted(&binary_id)),
        ("deck_sha256", quoted(&deck_id)),
        (
            "classes",
            format!(r#"["{D0StrictZeroUlp:?}","{D1SameBinaryCrossThread:?}"]"#),
        ),
        ("samples", reference.times.len().to_string()),
        ("grid_digest", quoted(&grid_digest)),
        ("waveform_digest", quoted(&waveform_digest)),
        ("timing_metric", quoted("first_midrange_crossing")),
        ("timing_s", format!("{:e}", reference.spec_seconds)),
        (
            "timing_bits",
            quoted(&hex(&reference.spec_seconds.to_be_bytes())),
        ),
        ("timing_digest", quoted(&timing_digest)),
    ];
    // Bind the worker list and probe as well as the samples, even if a changed
    // setting happens to produce exactly the same waveform.
    let fields = summary
        .iter()
        .map(|(key, value)| format!(r#""{key}":{value}"#))
        .collect::<Vec<_>>()
        .join(",");
    let header = format!(
        r#""schema":"zams.determinism_cert/1","status":"PASS",{fields},"max_ulp_diff":{max_ulp_diff},"certificate_digest":"{}""#,
        digest(fields.as_bytes())?
    );
    let verified = if let Some(saved) = saved {
        let replay = certify_reproducibility(
            D0StrictZeroUlp,
            &[reference, saved.trace.run(&saved.plan, &binary_id, 1)],
        );
        max_ulp_diff = max_ulp_diff.max(replay.max_ulp_diff);
        let expected = format!("{{{header}}}");
        let expected = machine::object(&expected)?;
        let mismatch = expected
            .keys()
            .chain(saved.fields.keys())
            .find(|key| expected.get(*key) != saved.fields.get(*key));
        Some(check("verify", &replay, mismatch.map(String::as_str)))
    } else {
        None
    };
    let passed = d0_pass && d1_pass && verified.unwrap_or(true);
    if passed {
        // Check the same evidence before any PASS escapes to a certificate
        // file or plain stdout, even when no JSON summary was requested.
        let manifest = machine::manifest(&outcome::report(), true)?;
        if !manifest.verdict.is_pass()
            || manifest.resolved_policy.is_none_or(|p| p.preset != preset)
        {
            return Err(outcome::execution(
                "incomplete or inconsistent certificate provenance",
            ));
        }
    }
    outcome::phase(Exit::Output);
    if let Some(path) = out.filter(|_| passed) {
        let certificate = format!(
            r#"{{{header},"time_bits":"{}","waveform_bits":"{}"}}"#,
            hex(&times),
            hex(&waveform)
        );
        publish::write_atomic_synced(&path, certificate.as_bytes()).map_err(outcome::output)?;
        outcome::artifact(&path, &path, true).map_err(outcome::output)?;
    }
    if outcome::json() {
        for (key, value) in summary {
            outcome::field(key, value);
        }
        outcome::field("max_ulp_diff", max_ulp_diff.to_string());
    } else {
        let status = |ok| if ok { "PASS" } else { "FAIL" };
        let mut out = outcome::stdout();
        writeln!(
            out,
            "{} preset={preset} isa_tier={:?} probe={} workers={threads} samples={}",
            status(passed),
            reference.isa,
            plan.probe,
            reference.times.len()
        )?;
        writeln!(
            out,
            "D0StrictZeroUlp={} D1SameBinaryCrossThread={} max_ulp_diff={max_ulp_diff}",
            status(d0_pass),
            status(d1_pass)
        )?;
        if let Some(verified) = verified {
            writeln!(out, "verify={}", status(verified))?;
        }
        writeln!(out, "waveform_digest={waveform_digest}")?;
        writeln!(
            out,
            "timing_digest={timing_digest} timing_s={:e}",
            reference.spec_seconds
        )?;
    }
    if !passed {
        return Err(Exit::Fail.error("determinism certificate mismatch"));
    }
    Ok(())
}
