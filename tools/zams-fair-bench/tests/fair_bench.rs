use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
    str,
    sync::atomic::{AtomicUsize, Ordering},
};

const GOLD: &str = "time_s,v(out),code\n0,0,9\n4e-12,1,7\n8e-12,0,13\n";
const SHIFT: &str = "time_s,v(out),code\n0,0.125,9\n4e-12,1.125,7\n8e-12,0.125,13\n";
const BUDGET: &[&str] = &["--max-mv", "125", "--rms-mv", "125", "--max-ps", "0.51"];

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("fair test {}-{id}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let f = Self(dir);
        f.write("deck.sp", "plain title\nV1 out 0 1\n.tran 1p 8p\n.end\n");
        f.write("gold", GOLD);
        f.write("other", SHIFT);
        f
    }

    fn write(&self, path: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(path), data).unwrap();
    }

    fn cli(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams-fair-bench"));
        cmd.current_dir(&self.0);
        cmd
    }

    fn imports(&self) -> Command {
        let mut cmd = self.cli();
        cmd.args([
            "--csv",
            "ref",
            "1",
            "gold",
            "--csv",
            "device",
            "8",
            "other",
            "--reference",
            "ref",
        ]);
        cmd
    }

    #[cfg(unix)]
    fn program(&self, name: &str, script: &str) {
        use std::os::unix::fs::PermissionsExt;
        // Keep the writable descriptor out of the test process. A concurrent
        // fork can otherwise inherit it and make exec fail with ETXTBSY.
        let status = Command::new("/bin/sh")
            .args(["-c", r#"printf '%s' "$1" > "$2""#, "sh"])
            .arg(format!("#!/bin/sh\nset -eu\n{script}\n"))
            .arg(self.0.join(name))
            .status()
            .unwrap();
        assert!(status.success());
        fs::set_permissions(self.0.join(name), fs::Permissions::from_mode(0o700)).unwrap();
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn success(cmd: &mut Command) -> (String, String) {
    let output = cmd.output().unwrap();
    assert!(output.status.success(), "{output:?}");
    (
        String::from_utf8(output.stdout).unwrap(),
        String::from_utf8(output.stderr).unwrap(),
    )
}

fn failure(cmd: &mut Command, reason: &str) {
    let Output {
        status,
        stdout,
        stderr,
    } = cmd.output().unwrap();
    assert!(
        !status.success() && stdout.is_empty(),
        "unexpected success report: {stdout:?}"
    );
    let message = str::from_utf8(&stderr).unwrap();
    assert!(
        message.contains(reason),
        "expected {reason:?} in {message:?}"
    );
}

fn number(json: &str, key: &str) -> f64 {
    let tail = json.rsplit_once(&format!("\"{key}\":")).unwrap().1;
    tail.split([',', '}', ']']).next().unwrap().parse().unwrap()
}

#[test]
fn deterministic_import_reports_show_units_codes_and_no_phantom_speedup() {
    let f = Fixture::new();
    let mut cmd = f.imports();
    cmd.args(BUDGET).args(["--code", "code"]);
    let (json, md) = success(&mut cmd);
    assert_eq!((json.clone(), md.clone()), success(&mut cmd));
    assert!(json
        .starts_with(r#"{"schema":"zams.fair-bench/1","reference":"ref","reference_threads":1,"#));
    assert!(json.contains(r#""order":[]"#));
    assert_eq!(
        json.matches(r#""wall_ns":[],"wall_ms":null,"paired_speedup":null"#)
            .count(),
        2
    );
    assert_eq!(number(&json, "max_abs_mv"), 125.);
    assert_eq!(number(&json, "rms_mv"), 125.);
    assert!((number(&json, "max_crossing_ps") - 0.5).abs() < 1e-12);
    assert_eq!(number(&json, "crossings"), 2.);
    assert!(json.contains(r#""codes":"3/3""#));
    assert!(md.contains("Reference **ref (1T)**"));
    assert!(md.contains(
        "| device (import) | 8 | 0 | — | — | — | 125.0000 | 125.0000 | 0.5000 | 3/3 | — |"
    ));
    assert!(md.contains("Median ms | IQR ms") && md.contains("Max Δ ps"));
    let (out, err) = success(cmd.args(["--json", "out.json", "--markdown", "table.md"]));
    assert!(out.is_empty() && err.is_empty());
    assert_eq!(fs::read_to_string(f.0.join("out.json")).unwrap(), json);
    assert_eq!(fs::read_to_string(f.0.join("table.md")).unwrap(), md);
}

#[test]
fn integrated_rms_and_peak_include_knots_only_in_the_candidate() {
    let f = Fixture::new();
    f.write("gold", "time,v(out)\n0,0\n8e-12,0\n");
    f.write("other", "time,v(out)\n0,0\n1e-12,0.125\n8e-12,0\n");
    let (json, _) = success(f.imports().args(["--max-mv", "125", "--rms-mv", "73"]));
    assert_eq!(number(&json, "max_abs_mv"), 125.);
    assert!((number(&json, "rms_mv") - 125. / 3_f64.sqrt()).abs() < 1e-12);
    assert!(json.contains(r#""max_crossing_ps":null"#));
    failure(
        f.imports().args(["--max-mv", "124", "--rms-mv", "73"]),
        "max mV",
    );
    failure(
        f.imports().args(["--max-mv", "125", "--rms-mv", "72"]),
        "RMS mV",
    );
    failure(f.imports().args(["--max-ps", "1"]), "no crossing");
}

#[test]
fn every_limit_is_inclusive_and_missing_or_reversed_edges_fail_closed() {
    let f = Fixture::new();
    failure(
        f.imports()
            .args(["--max-mv", "125", "--rms-mv", "125", "--max-ps", "0.49"]),
        "crossing ps",
    );
    f.write("other", GOLD.replace(",7\n", ",6\n"));
    failure(f.imports().args(["--code", "code"]), "2/3 matched");
    f.write("other", "time,v(out)\n0,0\n8e-12,1\n");
    failure(f.imports().args(BUDGET), "crossing count");
    f.write("other", "time,v(out)\n0,1\n4e-12,0\n8e-12,1\n");
    failure(f.imports().args(BUDGET), "direction");
    f.write("other", "time,v(out)\n0,0\n4e-12,1\n");
    failure(f.imports().args(BUDGET), "time coverage");
}

#[test]
fn rising_edges_decode_msb_first_sar_bus_on_distinct_grids() {
    let f = Fixture::new();
    f.write(
        "gold",
        "time,v(out),msb,lsb\n0,0,0,1\n2,1,0,1\n4,0,1,0\n6,1,1,0\n",
    );
    let other = "time,lsb,v(out),msb\n0,1,0,0\n1,1,0.5,0\n2,1,1,0\n4,0,0,1\n6,0,1,1\n";
    f.write("other", other);
    let mut cmd = f.imports();
    cmd.args(["--bits", "msb,lsb"]);
    let (json, _) = success(&mut cmd);
    assert!(json.contains(r#""codes":"2/2""#));
    f.write("other", other.replace("6,0,1,1", "6,1,1,1"));
    failure(&mut cmd, "1/2 matched");
}

const HEADER: &str = "Title: Mock\nPlotname: Transient Analysis\nFlags: real\nNo. Variables: 3\nNo. Points: 3   \nVariables:\n0 time time\n1 V(OUT) voltage\n2 code voltage\n";

#[test]
fn real_spice3_ascii_and_binary_samples_are_equivalent_and_complete() {
    let f = Fixture::new();
    f.write(
        "gold",
        format!("{HEADER}Values:\n0 0\n0\n9\n\n1 4e-12 1 7\n2 8e-12 0 13\n"),
    );
    let mut raw = format!("{HEADER}Binary:\n").into_bytes();
    for x in [0_f64, 0., 9., 4e-12, 1., 7., 8e-12, 0., 13.] {
        raw.extend(x.to_ne_bytes());
    }
    f.write("other", &raw);
    let mut cmd = f.imports();
    cmd.args(["--code", "code", "--max-ps", "0"]);
    let (json, _) = success(&mut cmd);
    assert!(json
        .contains(r#""max_abs_mv":0,"rms_mv":0,"crossings":2,"max_crossing_ps":0,"codes":"3/3""#));
    raw.push(0);
    f.write("other", &raw);
    failure(&mut cmd, "byte count");
    raw.truncate(raw.len() - 2);
    f.write("other", &raw);
    failure(&mut cmd, "byte count");
    f.write(
        "other",
        format!("{HEADER}Values:\n0 0 0 9\n1 4e-12 NaN 7\n2 8e-12 0 13\n"),
    );
    failure(&mut cmd, "non-finite");
    f.write(
        "other",
        format!("{HEADER}Values:\n0 0 0 9\n1 4e-12 1 7\n2 8e-12 0 13\n{HEADER}"),
    );
    failure(&mut cmd, "multiple plots");
}

#[test]
fn invalid_inputs_never_publish_a_success() {
    let f = Fixture::new();
    for (broken, reason) in [
        ("time,v(out)\n0,0\n1,NaN\n", "non-finite"),
        ("time,v(out),junk\n0,0,inf\n1,1,2\n", "non-finite"),
        ("time,v(out)\n0,0\n0,1\n", "strictly increasing"),
        ("time,v(out)\n0,0\n1\n", "short CSV"),
        ("time,v(out)\n0,0\n1,1,2\n", "extra CSV"),
        ("time,v(out),V(OUT)\n0,0,0\n", "duplicate"),
        ("time,v(wrong)\n0,0\n1,1\n", "missing signal"),
        ("time,v(out)\n0,0\n", "two samples"),
        (
            "time,v(out)\n0,0\n1,1e308\n8e-12,0\n",
            "strictly increasing",
        ),
        ("time,v(out)\n0,0\n4e-12,1e308\n8e-12,0\n", "non-finite"),
    ] {
        f.write("other", broken);
        failure(
            f.imports()
                .args(["--json", "pass.json", "--markdown", "pass.md"]),
            reason,
        );
        assert!(!f.0.join("pass.json").exists() && !f.0.join("pass.md").exists());
    }
    f.write("other", GOLD.replace(",7\n", ",7.5\n"));
    failure(f.imports().args(["--code", "code"]), "exact integer");
    for flag in ["--max-mv", "--rms-mv", "--max-ps", "--threshold-v"] {
        failure(f.imports().args([flag, "NaN"]), "invalid");
    }
    failure(f.imports().args(["--max-ps", "-1"]), "invalid");
    failure(f.imports().args(["--runs", "0"]), "positive");
    failure(f.imports().args(["--csv", "ref", "1", "gold"]), "duplicate");
}

#[cfg(unix)]
mod processes {
    use super::*;
    use zams_fair_bench::Plan;

    const ZAMS: &str = r#"
[ "$1" = sim ]
shift
model=none
profile=no
while [ "$#" -gt 0 ]; do
  case "$1" in
    --netlist) [ -f "$2" ]; cd "${2%/*}" ;;
    --wave-grid) [ "$2" = accepted ] ;;
    --probe) [ "$2" = 'v(out)' ] ;;
    --preset) preset=$2 ;;
    --threads) threads=$2 ;;
    --osdi) model=$2 ;;
    --raw-out) output=$2 ;;
    --profile) profile=yes; shift; continue ;;
    *) exit 99 ;;
  esac
  shift 2
done
[ "$threads" = "$OMP_NUM_THREADS" ]
echo "$preset $threads $model $profile" >> calls
if [ "$profile" = yes ] && [ ! -f missing ]; then
  echo 'startup_timings={"parse_ns":100,"osdi_load_ns":123,"qualify_ns":0,"build_ns":20,"solve_ns":1}' >&2
fi
first=0
if [ -f flip ] && [ "$threads" = 8 ]; then first=-0; fi
if [ -f pause ]; then sleep 0.02; fi
printf 'time_s,v(out)\n0,%s\n4e-12,1\n8e-12,0\n' "$first" > "$output"
"#;

    fn zams(f: &Fixture) -> Command {
        f.program("mock zams", ZAMS);
        let mut cmd = f.cli();
        cmd.args([
            "--netlist",
            "deck.sp",
            "--zams",
            "./mock zams",
            "--presets",
            "cx",
            "--runs",
            "2",
        ]);
        cmd
    }

    fn wall_times(section: &str) -> Vec<u64> {
        section
            .split_once(r#""wall_ns":["#)
            .unwrap()
            .1
            .split_once(']')
            .unwrap()
            .0
            .split(',')
            .map(|v| v.parse().unwrap())
            .collect()
    }

    #[test]
    fn actual_invocations_alternate_pairs_and_include_setup_in_wall_statistics() {
        let f = Fixture::new();
        f.write("pause", "");
        let (json, md) = success(zams(&f).args([
            "--threads",
            "1,4,8",
            "--profile",
            "--osdi-override",
            "my model.osdi",
        ]));
        let ordered = [1, 4, 1, 8, 8, 1, 4, 1]
            .map(|n| format!("cx {n} my model.osdi yes\n"))
            .join("");
        assert_eq!(fs::read_to_string(f.0.join("calls")).unwrap(), ordered);
        assert!(json.contains(
            r#""order":[["cx-1t","cx-4t"],["cx-1t","cx-8t"],["cx-8t","cx-1t"],["cx-4t","cx-1t"]]"#
        ));
        assert_eq!(json.matches(r#""osdi_load_ns":123"#).count(), 8);
        assert_eq!(json.matches(r#""bit_parity":"1/4/8T match""#).count(), 3);
        assert!(md.contains("Zams profile medians") && md.contains("parsing, model load"));
        let sections: Vec<_> = json.split(r#""adapter":"zams""#).skip(1).collect();
        let base = wall_times(sections[0]);
        let peer = wall_times(sections[1]);
        assert_eq!(base.len(), 4);
        assert_eq!(peer.len(), 2);
        // The mock claims just one nanosecond of solve time. The entire sleep counts.
        assert!(base.iter().chain(&peer).all(|&n| n >= 15_000_000));
        let (wall, speed) = sections[1].split_once(r#""paired_speedup":"#).unwrap();
        let median = (peer[0] + peer[1]) as f64 * 0.5e-6;
        let iqr = peer[0].abs_diff(peer[1]) as f64 * 0.5e-6;
        let ratio = (base[0] as f64 / peer[0] as f64 + base[3] as f64 / peer[1] as f64) / 2.;
        assert!((number(wall, "median") - median).abs() < 1e-9);
        assert!((number(wall, "iqr") - iqr).abs() < 1e-9);
        assert!((number(speed, "median") - ratio).abs() < 1e-12);
    }

    #[test]
    fn parity_checks_bits_even_when_analog_errors_are_zero() {
        let f = Fixture::new();
        f.write("flip", "");
        failure(
            &mut zams(&f),
            "cx-8t run 1: bit parity failed against cx-1t",
        );
    }

    #[test]
    fn profiling_rejects_missing_or_inconsistent_evidence() {
        let f = Fixture::new();
        let mut cmd = zams(&f);
        cmd.arg("--profile");
        f.program("mock zams", &format!("{ZAMS}\necho 'sim threads=1' >&2"));
        failure(
            &mut cmd,
            "cx-4t run 1: Zams reported a different thread count",
        );
        f.program("mock zams", &ZAMS.replace("parse_ns", "build_ns"));
        failure(&mut cmd, "duplicate timing key");
        f.write("missing", "");
        failure(&mut cmd, "missing startup_timings");
    }

    #[test]
    fn all_presets_group_parity_separately_and_a_timed_report_renders_identically() {
        let f = Fixture::new();
        f.program(
            "mock",
            &ZAMS.replace(
                "first=0",
                "first=0\nif [ \"$preset\" = mx ]; then first=-0; fi",
            ),
        );
        let path = |name| f.0.join(name).display().to_string();
        let args = [
            "--netlist",
            &path("deck.sp"),
            "--zams",
            &path("mock"),
            "--runs",
            "1",
            "--reference",
            "ax-4t",
        ];
        let plan = Plan::parse(args.map(String::from)).unwrap();
        let report = plan.run().unwrap();
        let json = report.json();
        let md = report.markdown();
        assert_eq!(json, report.json());
        assert_eq!(md, report.markdown());
        assert!(md.contains("Reference **ax-4t (4T)**"));
        assert_eq!(md.matches("1/4/8T match").count(), 9);
        for preset in ["cx", "ax", "mx"] {
            assert_eq!(json.matches(&format!(r#""mode":"{preset}""#)).count(), 3);
        }
    }

    #[test]
    fn ngspice_modes_apply_thread_controls_and_require_confirmed_klu() {
        let f = Fixture::new();
        let mock = r#"
[ "$1" = -n ] && [ "$2" = -b ] && [ "$3" = -r ] || exit 74
[ "$OMP_NUM_THREADS" = 4 ]
grep -Fx 'set num_threads=4' "$5" >/dev/null
grep -Fx '.save v(out)' "$5" >/dev/null
if grep -Fx '.option klu' "$5" >/dev/null; then
    echo klu >> calls
    echo 'Using KLU as Direct Linear Solver'
else
    echo default >> calls
    echo 'Using SPARSE 1.3 as Direct Linear Solver'
fi
cut -d, -f1,2 gold > "$4"
"#;
        f.program("ng", mock);
        let mut cmd = f.cli();
        cmd.args([
            "--netlist",
            "deck.sp",
            "--ngspice",
            "./ng",
            "--ngspice-threads",
            "4",
            "--reference",
            "ngspice-default-4t",
            "--runs",
            "2",
        ]);
        let (json, md) = success(&mut cmd);
        assert_eq!(
            fs::read_to_string(f.0.join("calls")).unwrap(),
            "default\nklu\nklu\ndefault\n"
        );
        assert!(json.contains(r#""mode":"klu","source":"./ng","threads":4"#));
        assert!(md.contains("ngspice-default-4t (4T)"));
        f.program("ng", &mock.replace("cut -d, -f1,2", "cat"));
        failure(&mut cmd, "expected 2 output columns, got 3");
        f.program("ng", &mock.replace("Using KLU", "Using SPARSE"));
        failure(&mut cmd, "did not confirm KLU");
        f.write(
            "deck.sp",
            "Title\n.control\nset num_threads=1\n.endc\n.end\n",
        );
        failure(&mut cmd, "without .control");
    }

    #[test]
    fn import_is_never_timed_and_every_command_repeat_must_pass() {
        let f = Fixture::new();
        let mut cmd = f.cli();
        cmd.args([
            "--netlist",
            "deck.sp",
            "--command",
            "gpu",
            "8",
            "./wrapper",
            "--csv",
            "archive",
            "1",
            "gold",
            "--reference",
            "archive",
            "--runs",
            "2",
        ]);
        f.program(
            "wrapper",
            r#"
[ "$3" = 8 ] && [ "$OMP_NUM_THREADS" = 8 ] && [ -f "$1" ] || exit 72
echo 'diagnostic on stdout'
cat gold > "$2"
"#,
        );
        let (json, md) = success(&mut cmd);
        assert_eq!(json.matches(r#""paired_speedup":null"#).count(), 2);
        assert_eq!(wall_times(&json).len(), 2);
        assert!(md.contains("archive (import) | 1 | 0 |"));
        f.program("wrapper", r#"cat gold > "$2"; exit 7"#);
        failure(&mut cmd, "exit status: 7");
        f.program("wrapper", r#"printf 'time,v(out)\n0,NaN\n1,1\n' > "$2""#);
        failure(&mut cmd, "non-finite sample");
        f.program(
            "wrapper",
            r#"if [ ! -e stale ]; then cat gold > "$2"; touch stale; fi"#,
        );
        failure(&mut cmd, "run 2: reading fresh waveform");
        f.program(
            "wrapper",
            r#"if [ -e repeat ]; then cat other > "$2"; else cat gold > "$2"; touch repeat; fi"#,
        );
        failure(&mut cmd, "gpu run 2: max mV");
    }
}

mod baseline;
mod commercial;
#[cfg(unix)]
mod k7;
mod pre48;
