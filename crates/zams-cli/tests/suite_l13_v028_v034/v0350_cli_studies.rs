//! Rebuilt DC curves, interactive measurements and waveform endpoints.
#[path = "../support/variation.rs"]
mod support;
use support::{
    json::{parse, Json},
    Fixture,
};

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-10, "{actual} != {expected}");
}

fn study(f: &Fixture, command: &str, seed: &str, extra: &[&str], code: i32) -> Json {
    let mut args = vec![
        "study",
        command,
        "--netlist",
        "test.sp",
        "--analysis",
        "dc",
        "--json",
    ];
    args.extend(["--threads", "2", "--seed", seed]);
    args.extend(extra);
    let doc = parse(&f.run(&args, code));
    assert_eq!(doc["exit_code"].number(), f64::from(code));
    doc
}

fn curve(axis: &str) -> Fixture {
    // The swept load draws from an ideal source. Neither it nor temperature
    // should change the divider voltage within a die.
    Fixture::new(&format!(
        "one draw per curve
Vin in 0 {{agauss(1,0.1,1)}}
R1 in out 1k
R2 out 0 1k
Rload in 0 27
.dc {axis} 27 127 50
.meas dc v27 find v(out) at=27
.meas dc v77 find v(out) at=77
.meas dc v127 find v(out) at=127
.end"
    ))
}

#[test]
fn mc_rebuilt_dc_uses_the_random_source_at_the_first_sample() {
    for axis in ["temp", "Rload"] {
        let f = curve(axis);
        let mut args = vec!["mc", "--netlist", "test.sp", "--analysis", "dc"];
        args.extend(["--runs", "4", "--seed", "10"]);
        let csv = f.run(&args, 0);
        let mut draws = vec![];
        for line in csv.lines().skip(1) {
            let row: Vec<f64> = line
                .split(',')
                .skip(2)
                .map(|v| v.parse().unwrap())
                .collect();
            close(row[0], row[1]);
            close(row[0], row[2]);
            draws.push(row[0]);
        }
        assert_eq!(draws.len(), 4);
        assert!(draws[0] != draws[1]);
    }
}

#[test]
fn corners_use_the_same_injected_draw_at_every_dc_sample() {
    for axis in ["temp", "Rload"] {
        let f = curve(axis);
        for (mode, limit, code, expected) in [("wcc", "0.8", 0, 0.65), ("wcd", "0.4", 1, 0.5)] {
            // The failing WCD spec returns the zero draw without a search.
            for seed in ["0", "19"] {
                let specs = ["v27", "v77", "v127"].map(|m| format!("{m} < {limit}"));
                let mut args = vec!["--extract", mode];
                for spec in &specs {
                    args.extend(["--spec", spec]);
                }
                let report = study(&f, "corner", seed, &args, code);
                let results = report["summary"]["results"].array();
                assert_eq!(results.len(), 3);
                for row in results {
                    close(row["value"].number(), expected);
                }
            }
        }
    }
}

#[test]
fn corner_probe_and_measurement_use_the_same_final_bias_for_gradients() {
    let f = Fixture::new(
        "two independent draws
V1 in 0 {agauss(1,0.1,1)}
V2 ref 0 {agauss(0,0.1,1)}
R1 in out 1k
R2 out ref 1k
.dc R1 1k 3k 1k
.meas dc last find v(out) at=3k
.end",
    );
    let mut args = vec!["--extract", "wcc", "--probe", "v(out)"];
    args.extend(["--spec", "v(out) < 1", "--spec", "last < 1"]);
    let doc = study(&f, "corner", "19", &args, 0);
    // At 3k the two source weights are 1/4 and 3/4, versus 1/2 each at 1k.
    let results = doc["summary"]["results"].array();
    assert_eq!(results.len(), 2);
    for row in results {
        close(row["value"].number(), 0.25 + 3. * 0.025 * 10_f64.sqrt());
    }
}

#[test]
fn high_sigma_rebuilds_every_dc_sample_at_the_pilot_and_proposal_draws() {
    for axis in ["temp", "Rload"] {
        let f = curve(axis);
        // A 32-draw budget intentionally leaves the confidence interval wide.
        let mut args = vec!["--high-sigma", "--runs", "32"];
        for limit in ["v27 < 0.8", "v77 < 0.8", "v127 < 0.8"] {
            args.extend(["--spec", limit]);
        }
        for seed in ["10", "19"] {
            let mut args = args.clone();
            args.extend(["--campaign", seed]);
            let report = study(&f, "mc", seed, &args, 5);
            let point = &report["summary"]["points"].array()[0];
            let centers = point["centers"].array();
            assert_eq!(centers.len(), 3);
            for center in centers {
                // Invert the linear proposal to recover the zero-draw bias.
                close(0.8 - center.at(0) * 0.05, 0.5);
            }
            let specs = point["per_spec"].array();
            assert_eq!(specs.len(), 3);
            assert!(specs[0]["p_hat"].number() > 0.);
            for spec in &specs[1..] {
                assert_eq!(spec["p_hat"].number(), specs[0]["p_hat"].number());
            }
        }
    }
}

#[test]
fn lowered_dc_axes_are_inherited_by_both_alter_cases() {
    for (sweep, at, n) in [
        ("R1 1k 3k 1k Vin 1 3 1", "3k", 3),
        ("temp 27 127 50", "127", 1),
    ] {
        let f = Fixture::new(&format!(
            "alter sweep
Vin in 0 1
R1 in out 1k
R2 out 0 1k
.dc {sweep}
.meas dc last find v(out) at={at}
.alter
R2 out 0 3k
.end"
        ));
        let report = parse(&f.run(&["test.sp", "--json"], 0));
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2 * n);
        for (i, run) in runs.iter().enumerate() {
            assert_eq!(run["coordinates"]["alter"].number(), (i / n) as f64);
            assert_eq!(run["points"].number(), 3.);
            let r1 = if n == 3 { 3. } else { 1. };
            let r2 = if i < n { 1. } else { 3. };
            let input = (1 + i % n) as f64;
            close(run["measurements"]["last"].number(), input * r2 / (r1 + r2));
        }
    }
}

#[test]
fn set_sweeps_are_outer_to_rebuilt_dc_curves() {
    for (sweep, at) in [("R2 1k 3k 1k", "3k"), ("temp 27 127 50", "127")] {
        let f = Fixture::new(&format!(
            "parameters outside the bias curve
.param ra=1k
Vin in 0 1
R1 in out {{ra}}
R2 out 0 3k
.dc {sweep}
.meas dc last find v(out) at={at}
.end"
        ));
        let doc = parse(&f.run(&["test.sp", "--set", "ra=1k,3k", "--json"], 0));
        let runs = doc["runs"].array();
        assert_eq!(runs.len(), 2);
        for (run, expected) in runs.iter().zip([0.75, 0.5]) {
            assert_eq!(run["points"].number(), 3.);
            close(run["measurements"]["last"].number(), expected);
        }
    }
}

#[test]
fn control_option_temp_applies_before_alter() {
    let f = Fixture::new(
        "control temperature
V1 x 0 {temper}
R1 x 0 1k
.op
.meas dc tempval find v(x) at=0
.control
option temp=127
run
.endc
.alter
R1 x 0 3k
.end",
    );
    let report = parse(&f.run(&["test.sp", "--json"], 0));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    for run in runs {
        close(run["measurements"]["tempval"].number(), 127.);
    }
}

#[test]
fn control_meas_uses_accepted_steps_and_leaves_print_vectors_alone() {
    let f = Fixture::new(
        "coarse print grid
V1 in 0 PULSE(0 1 1n 1p 1p 4n 8n)
R1 in out 1k
C1 out 0 200f
.tran 1n 4n
.meas tran reference trig v(in) val=0.5 rise=1 targ v(out) val=0.5 rise=1
.meas tran current min i(v1)
.control
run
meas tran delay trig v(in) val=0.5 rise=1 targ v(out) val=0.5 rise=1
measure tran low min i(v1)
let doubled = 2*v(out)
meas tran derived max doubled
if delay < 0
  meas tran skipped when v(out)=2
end
.endc
.end",
    );
    for args in [&["test.sp", "--json"][..], &["-b", "test.sp", "--json"]] {
        let doc = parse(&f.run(args, 0));
        let run = &doc["runs"].array()[0];
        assert_eq!(run["points"].number(), 5.);
        let m = &run["measurements"];
        let delay = m["delay"].number();
        assert!((delay / m["reference"].number() - 1.).abs() < 1e-3);
        assert!((delay / 139.4e-12 - 1.).abs() < 1e-3, "{delay}");
        close(m["low"].number(), m["current"].number());
        assert!(m["low"].number() < -0.0009);
        assert!((m["derived"].number() - 2.).abs() < 1e-5);
        assert!(matches!(m, Json::Object(map) if !map.contains_key("skipped")));
    }
}

#[test]
fn unresolved_control_meas_keeps_later_measurements_steps_and_writes() {
    let f = Fixture::new(
        "continue after a missing crossing
.step param level list 1 2
V1 in 0 PWL(0 0 1n {level})
R1 in 0 1k
.tran 1n 5n
.control
run
meas tran miss when v(in)=1.5
meas tran scaled param='miss*2'
meas tran peak max v(in)
let doubled = 2*v(in)
meas tran also_missing when doubled=5
meas tran derived max doubled
write after.raw v(in)
.endc
.end",
    );
    let report = parse(&f.run(&["test.sp", "--json"], 5));
    assert_eq!(report["status"].string(), "INCONCLUSIVE");
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    for (run, x) in runs.iter().zip([1., 2.]) {
        let m = &run["measurements"];
        if x == 1. {
            assert!(matches!(m["miss"], Json::Null));
            assert!(matches!(m["scaled"], Json::Null));
        } else {
            assert!((m["miss"].number() / 0.75e-9 - 1.).abs() < 1e-6);
            assert!((m["scaled"].number() / 1.5e-9 - 1.).abs() < 1e-6);
        }
        assert!(matches!(m["also_missing"], Json::Null));
        close(m["peak"].number(), x);
        close(m["derived"].number(), 2. * x);
    }
    assert_eq!(report["diagnostics"].array().len(), 4);
    assert!(!f.bytes("after.raw").is_empty());
}

#[test]
fn invalid_draw_in_padded_chunk_counts_only_when_requested() {
    let f = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/1076/rare.sp"
    ));
    // The first bad draw is 2156, in the same chunk as the last good
    // requested draw, 2146. Extending must reuse that complete chunk.
    let run = |runs: &str, resume: bool, code| {
        let mut args = vec![
            "--probe",
            "v(a)",
            "--spec",
            "v(a) < 0.4",
            "--campaign",
            "camp",
            "--runs",
            runs,
        ];
        if resume {
            args.push("--resume");
        }
        study(&f, "mc", "1", &args, code)
    };
    let short = run("2147", false, 0);
    let overall = &short["summary"]["overall"];
    assert_eq!(overall["solver_failures"].number(), 0.);
    assert_eq!(overall["metrics"].array()[0]["count"].number(), 2147.);
    let full = run("5000", true, 4);
    let overall = &full["summary"]["overall"];
    assert_eq!(overall["solver_failures"].number(), 2.);
    assert_eq!(overall["metrics"].array()[0]["count"].number(), 4998.);
    close(overall["yield"].number(), 0.9726);
    let files =
        || ["report.json", "report.csv", "trials.zlg"].map(|name| f.bytes(&format!("camp/{name}")));
    let saved = files();
    run("5000", true, 4);
    assert!(files() == saved);
}

#[test]
fn invalid_sampled_device_is_local_to_one_transient_trial() {
    let f = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/1076/diode.sp"
    ));
    let mut args = vec!["study", "mc", "--netlist", "test.sp", "--analysis", "tran"];
    args.extend([
        "--probe",
        "v(a)",
        "--runs",
        "16",
        "--seed",
        "1",
        "--campaign",
        "camp",
    ]);
    f.run(&args, 4);
    let doc = parse(std::str::from_utf8(&f.bytes("camp/report.json")).unwrap());
    assert_eq!(doc["overall"]["solver_failures"].number(), 1.);
    assert_eq!(doc["overall"]["metrics"].array()[0]["count"].number(), 15.);
}

#[test]
fn strict_gaussian_axis_tie_allows_wcd_and_importance_sampling() {
    let f = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/1077/sum.sp"
    ));
    let mut args = vec!["--probe", "v(o)", "--spec", "v(o) < 3", "--extract", "wcd"];
    let doc = study(&f, "corner", "1", &args, 0);
    let row = &doc["summary"]["results"].array()[0];
    assert_eq!(row["status"].string(), "PASS");
    close(row["beta"].number(), 3. / 1.36_f64.sqrt());
    args.truncate(4);
    args.extend(["--high-sigma", "--runs", "2048", "--campaign", "rare"]);
    let doc = study(&f, "mc", "1", &args, 0);
    let row = &doc["summary"]["points"].array()[0];
    assert_eq!(row["status"].string(), "verified");
    assert!((row["p_hat"].number() - 0.005049).abs() < 0.001);
}

#[test]
fn campaign_missing_metrics_count_trials_and_preserve_verdict_priority() {
    let f = Fixture::new(
        "missing crossings
Vin in 0 1
R1 in 0 1k
.dc Vin 0 1 0.1
.meas dc peak max v(in)
.meas dc miss when v(in)=3
.meas dc missing when v(in)=4
.end",
    );
    for (dir, extra, code) in [
        ("open", &[][..], 5),
        ("open", &["--resume"], 5),
        ("pass", &["--spec", "peak < 2"], 5),
        ("fail", &["--spec", "peak < 0"], 1),
    ] {
        let mut args = vec!["--campaign", dir, "--runs", "3", "--temp", "27,77"];
        args.extend(extra);
        let doc = study(&f, "mc", "10", &args, code);
        let summary = &doc["summary"];
        assert_eq!(summary["overall"]["unresolved"].number(), 6.);
        for point in summary["points"].array() {
            assert_eq!(point["unresolved"].number(), 3.);
            assert_eq!(point["solver_failures"].number(), 0.);
            assert_eq!(point["metrics"].array()[0]["count"].number(), 3.);
        }
        let inconclusive = doc["checks"]
            .array()
            .iter()
            .filter(|check| check["status"].string() == "INCONCLUSIVE")
            .count();
        assert_eq!(inconclusive, 2);
    }
}

#[test]
fn campaign_solver_failures_outrank_unresolved_measurements() {
    let f = Fixture::new(
        "solver and missing measurements
Vdraw draw 0 {agauss(0.5,1,1)}
Rcheck draw draw r='1k*(v(draw)-0.25)'
Rtop draw out 1k
Rbot out 0 2k
.meas dc never find v(out) at=1
.end",
    );
    let doc = study(&f, "mc", "7", &["--campaign", "mixed", "--runs", "16"], 4);
    let overall = &doc["summary"]["overall"];
    assert_eq!(overall["solver_failures"].number(), 9.);
    assert_eq!(overall["unresolved"].number(), 7.);
    assert_eq!(doc["checks"].array()[0]["status"].string(), "INCONCLUSIVE");
}

fn spike() -> Fixture {
    let f = Fixture::new("");
    let file = std::fs::File::create(f.0.join("spike.zwf")).unwrap();
    let mut wave = zams_cli::xwf2::Writer::new(file, &["time_s".into(), "v(x)".into()]).unwrap();
    // Recording a femtosecond tick count rounds one ulp above decimal 7 ns.
    for row in [[0., 0.], [7_000_000. * 1e-15, 9.], [8e-9, 0.]] {
        wave.row(&row).unwrap();
    }
    wave.finish().unwrap();
    f
}

#[test]
fn zoom_and_raw_include_the_decimal_end_sample() {
    let f = spike();
    for (start, count) in [("0", 2), ("7n", 1)] {
        let flags = ["--probe", "v(x)", "--start", start, "--end", "7n"];
        let zoom = f.run(&[&["wave", "zoom", "spike.zwf"][..], &flags].concat(), 0);
        let row: Vec<_> = zoom.lines().nth(1).unwrap().split(',').collect();
        assert_eq!(row[0].parse::<usize>().unwrap(), count);
        close(row[2].parse().unwrap(), 9.);
        let file = format!("spike-{start}.raw");
        let mut args = vec![
            "wave",
            "export",
            "spike.zwf",
            "--format",
            "raw",
            "--out",
            &file,
        ];
        args.extend(flags);
        f.run(&args, 0);
        let raw = f.bytes(&file);
        let marker = b"Binary:\n";
        let offset = raw.windows(marker.len()).position(|s| s == marker).unwrap() + marker.len();
        let header = std::str::from_utf8(&raw[..offset]).unwrap();
        assert!(header.contains(&format!("No. Points: {count}\n")));
        assert_eq!(raw.len() - offset, count * 16);
        close(
            f64::from_le_bytes(raw[raw.len() - 8..].try_into().unwrap()),
            9.,
        );
    }
    f.run(
        &[
            "wave",
            "zoom",
            "spike.zwf",
            "--probe",
            "v(bad)",
            "--start",
            "0",
            "--end",
            "7n",
        ],
        3,
    );
}

#[test]
fn wave_meas_distinguishes_unresolved_from_bad_input() {
    let f = spike();
    let run = |card, code| {
        parse(&f.run(
            &["wave", "meas", "spike.zwf", "--meas", card, "--json"],
            code,
        ))
    };
    let report = run(".meas tran miss when v(x)=12", 5);
    assert_eq!(report["status"].string(), "INCONCLUSIVE");
    assert!(matches!(
        report["summary"]["measurements"]["miss"],
        Json::Null
    ));
    assert!(report["diagnostics"].array()[0]["message"]
        .string()
        .contains("did not resolve"));
    run("tran bad when v(absent)=12", 3);
    run("tran bad find v(x)", 3);
}
