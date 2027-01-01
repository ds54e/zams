#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    process::{Command, Output},
};

fn mc(deck: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("mc-spec");
    fs::write(dir.join("dut.sp"), deck).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["mc", "--netlist", "dut.sp"])
        .args(args)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}

fn report(output: Output, success: bool) -> String {
    assert_eq!(output.status.success(), success, "{output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn field(table: &json::Json, name: &str) -> f64 {
    let table = &table["runs"].array()[0]["table"];
    let columns = table["columns"].array();
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].array().len(), columns.len());
    let index = columns
        .iter()
        .position(|s| s["name"].string() == name)
        .unwrap_or_else(|| panic!("missing {name}: {columns:?}"));
    rows[0].at(index)
}

const DELAY: &str = "fixed delay
Vin in 0 1
R1 in 0 1k
.tran 10p 400p
.meas tran delay trig at=0 targ at=200p
.end";
const TRAN: &[&str] = &["--analysis", "tran", "--runs", "103", "--json"];

#[test]
fn finite_delay_can_have_zero_yield() {
    let args = [TRAN, &["--spec", "delay < 100p"]].concat();
    let table = json::parse(&report(mc(DELAY, &args), true));
    for (name, expected) in [
        ("trials", 103.),
        ("converged", 103.),
        ("delay_count", 103.),
        ("delay_mean", 200e-12),
        ("delay_finite_fraction", 1.),
        ("finite_fraction", 1.),
        ("unresolved", 0.),
        ("solver_failures", 0.),
        ("spec_1_passed", 0.),
        ("spec_1_yield", 0.),
        ("passed", 0.),
        ("yield", 0.),
    ] {
        assert_eq!(field(&table, name), expected, "{name}");
    }
}

#[test]
fn no_spec_reports_only_finite_fractions() {
    for flags in [&["--format", "csv"][..], &["--json"]] {
        let args = ["--analysis", "tran", "--runs", "7", "--report", "summary"];
        let text = report(mc(DELAY, &[&args[..], flags].concat()), true);
        assert!(text.contains("delay_finite_fraction"), "{text}");
        assert!(!text.contains("yield"), "{text}");
    }
}

#[test]
fn unresolved_and_failed_trials_stay_in_every_denominator() {
    let deck = "four outcomes
Vdraw draw 0 1
Vin in 0 PWL(0 0 1u 1)
Bproduct scaled 0 V=v(in)*v(draw)
Rcheck draw draw r='1k*(v(draw)-0.25)'
.meas tran selected when v(scaled)=1 rise=1
.tran 10n 1u
.end";
    let args = [
        "--analysis",
        "tran",
        "--source",
        "Vdraw",
        "--mean",
        "0.5",
        "--sigma",
        "1",
        "--seed",
        "123",
        "--runs",
        "64",
    ];
    let full = report(mc(deck, &args), false);
    let mut counts = [0u32; 4];
    for line in full.lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        let outcome = match fields[2] {
            "ok" if fields[3].parse::<f64>().unwrap() < 600e-9 => 0,
            "ok" => 1,
            "unresolved" => 2,
            "failed" => 3,
            _ => panic!("{line}"),
        };
        counts[outcome] += 1;
    }
    assert!(counts.iter().all(|&n| n > 0), "{counts:?}");
    let [pass, fail, unresolved, errors] = counts.map(f64::from);
    assert_eq!(pass + fail + unresolved + errors, 64.);
    let summary = |jobs| {
        let args = [
            &args[..],
            &[
                "--spec",
                "selected < 600n",
                "--report",
                "summary",
                "--json",
                "--jobs",
                jobs,
            ],
        ]
        .concat();
        report(mc(deck, &args), false)
    };
    let text = summary("1");
    assert_eq!(text, summary("8"));
    let table = json::parse(&text);
    for (name, expected) in [
        ("trials", 64.),
        ("converged", 64. - errors),
        ("solver_failures", errors),
        ("unresolved", unresolved),
        ("finite_fraction", (pass + fail) / 64.),
        ("source_value_finite_fraction", 1.),
        ("selected_finite_fraction", (pass + fail) / 64.),
        ("spec_1_passed", pass),
        ("spec_1_yield", pass / 64.),
        ("passed", pass),
        ("yield", pass / 64.),
    ] {
        assert_eq!(field(&table, name), expected, "{name}");
    }
}

#[test]
fn repeated_specs_use_spice_scales_and_joint_trial_intersection() {
    let deck = "random bias
V1 in 0 1
R1 in 0 1k
V2 ref 0 1.5u
.dc V1 0 1 1
.end";
    let args = [
        "--probe",
        "v(in),v(ref)",
        "--runs",
        "257",
        "--source",
        "V1",
        "--mean",
        "0",
        "--sigma",
        "2m",
    ];
    let run = |extra: &[&str]| report(mc(deck, &[&args[..], extra].concat()), true);
    let full = run(&["--threads", "1"]);
    let mut counts = [0u32; 3];
    for (i, line) in full.lines().skip(1).enumerate() {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields[0], i.to_string());
        let v: f64 = fields[2].parse().unwrap();
        assert_eq!(v, fields[1].parse::<f64>().unwrap());
        counts[0] += u32::from(v > 100e-12);
        counts[1] += u32::from(v < 2e-3);
        counts[2] += u32::from(v > 100e-12 && v < 2e-3);
    }
    let [above, below, both] = counts.map(f64::from);
    assert!(both > 0. && both < above && both < below);
    let specs = [
        "--json",
        "--spec",
        "V(IN) > 100p",
        "--spec",
        "v(in) < 2m",
        "--spec",
        "v(ref) >= 1500n",
        "--spec",
        "v(ref) <= 1.5u",
        "--spec",
        "v(in) < 10k",
        "--spec",
        "v(in) > -1Meg",
    ];
    let summary = run(&[&specs[..], &["--threads", "1"]].concat());
    for workers in ["1", "4", "8", "20", "32", "256", "auto"] {
        let flags = ["--analysis", "op", "--threads", workers, "--jobs", workers];
        assert_eq!(full, run(&flags));
        assert_eq!(summary, run(&[&specs[..], &flags].concat()));
    }
    assert_eq!(full, run(&["--threads", "4", "--jobs", "32"]));
    let table = json::parse(&summary);
    for (i, n) in [above, below, 257., 257., 257., 257.].iter().enumerate() {
        assert_eq!(field(&table, &format!("spec_{}_passed", i + 1)), *n);
        assert_eq!(field(&table, &format!("spec_{}_yield", i + 1)), n / 257.);
    }
    assert_eq!(field(&table, "passed"), both);
    assert_eq!(field(&table, "yield"), both / 257.);
}

#[test]
fn rejects_invalid_specs_and_worker_counts_before_output() {
    for extra in [
        ["--spec", "delay = 1p"],
        ["--spec", "delay > NaN"],
        ["--spec", "typo < 100p"],
        ["--jobs", "0"],
        ["--jobs", "257"],
        ["--threads", "257"],
    ] {
        let output = mc(DELAY, &[TRAN, &extra].concat());
        assert!(
            !output.status.success()
                && json::parse(std::str::from_utf8(&output.stdout).unwrap())["runs"]
                    .array()
                    .is_empty(),
            "{output:?}"
        );
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(extra[0]),
            "{output:?}"
        );
    }
}

fn unresolved(output: Output) -> String {
    assert_eq!(output.status.code(), Some(5), "{output:?}");
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn missing_conditional_measurement_keeps_other_specs_aligned() {
    let deck = "conditional measurement
.param z=agauss(0,1,1)
V1 in 0 {z}
.if z >= 0
.meas dc selected find v(in) at=0
.endif
.meas dc other find v(in) at=0
.end";
    let args = [
        "--runs",
        "32",
        "--spec",
        "selected >= 0",
        "--spec",
        "other < 1Meg",
        "--json",
    ];
    let text = unresolved(mc(deck, &args));
    assert_eq!(
        text,
        unresolved(mc(deck, &[&args[..], &["--analysis", "op"]].concat()))
    );
    let table = json::parse(&text);
    let missing = field(&table, "unresolved");
    assert!(missing > 0. && missing < 32.);
    assert_eq!(field(&table, "converged"), 32.);
    assert_eq!(field(&table, "solver_failures"), 0.);
    assert_eq!(field(&table, "spec_1_passed"), 32. - missing);
    assert_eq!(field(&table, "spec_2_passed"), 32.);
    assert_eq!(field(&table, "yield"), (32. - missing) / 32.);
}

const EXCLUSIVE: &str = "exclusive cards
.param z=agauss(0,1,1)
V1 in 0 {z}
.if z > 0
.meas dc positive find v(in) at=0
.else
.meas dc nonpositive find v(in) at=0
.endif
.end";
const EXCLUSIVE_ARGS: &[&str] = &[
    "--runs",
    "32",
    "--spec",
    "positive > 0",
    "--spec",
    "nonpositive <= 0",
    "--json",
];

#[test]
fn disjoint_conditional_measurements_cannot_jointly_pass() {
    let run = |jobs| unresolved(mc(EXCLUSIVE, &[EXCLUSIVE_ARGS, &["--jobs", jobs]].concat()));
    let text = run("1");
    assert_eq!(text, run("8"));
    let table = json::parse(&text);
    let positive = field(&table, "spec_1_passed");
    assert!(positive > 0. && positive < 32.);
    assert_eq!(field(&table, "spec_2_passed"), 32. - positive);
    assert_eq!(field(&table, "unresolved"), 32.);
    assert_eq!(field(&table, "solver_failures"), 0.);
    assert_eq!(field(&table, "yield"), 0.);
}

#[test]
fn mc_raw_keeps_conditional_spec_columns_in_trial_order() {
    let dir = test_dir::create("mc-spec-raw");
    let summary = unresolved(mc(EXCLUSIVE, EXCLUSIVE_ARGS));
    let export = |jobs: &str, flag: &str| {
        let path = dir.join(format!("trials-{jobs}.raw"));
        let args = [
            EXCLUSIVE_ARGS,
            &["--jobs", jobs, flag, path.to_str().unwrap()],
        ]
        .concat();
        let exported = unresolved(mc(EXCLUSIVE, &args));
        let doc = json::parse(&exported);
        let expected_path = zams_api::clean_canonicalize(&path).unwrap();
        assert_eq!(
            doc["artifacts"].array()[0]["path"].string(),
            expected_path.to_str().unwrap()
        );
        assert_eq!(
            exported.split_once(r#""artifacts":"#).unwrap().0,
            summary.split_once(r#""artifacts":"#).unwrap().0
        );
        fs::read(path).unwrap()
    };
    let bytes = export("1", "--raw-out");
    assert_eq!(bytes, export("4", "-o"));
    fs::remove_dir_all(dir).unwrap();

    let mut input = bytes.as_slice();
    let mut positive = 0;
    for i in 0..32 {
        let marker = b"Binary:\n";
        let end = input
            .windows(marker.len())
            .position(|w| w == marker)
            .unwrap()
            + marker.len();
        let header = std::str::from_utf8(&input[..end]).unwrap();
        assert!(header.contains(&format!(
            "Plotname: Monte Carlo Operating Point Trial {i}\n"
        )));
        assert!(header.contains("Flags: real\nNo. Variables: 2\n"));
        let names = header.split_once("\nVariables:\n").unwrap().1;
        let mut values = [0.; 2];
        for (index, value) in values.iter_mut().enumerate() {
            let start = end + index * 8;
            *value = f64::from_le_bytes(input[start..start + 8].try_into().unwrap());
        }
        let pos = names.find("\tpositive\tnotype\n").unwrap();
        let neg = names.find("\tnonpositive\tnotype\n").unwrap();
        let [p, n] = if pos < neg {
            values
        } else {
            [values[1], values[0]]
        };
        assert!(
            (p.is_finite() && p > 0. && n.is_nan()) || (p.is_nan() && n.is_finite() && n <= 0.)
        );
        positive += usize::from(p.is_finite());
        input = &input[end + 16..];
    }
    assert!(input.is_empty());
    assert!((1..32).contains(&positive));
    let table = json::parse(&summary);
    assert_eq!(field(&table, "spec_1_passed"), positive as f64);
    assert_eq!(field(&table, "yield"), 0.);
}

#[test]
fn late_singular_corner_keeps_both_summaries_before_nonzero_exit() {
    let deck = "swept constraint
.step param bias list 0 1
V1 in 0 0
.if bias > 0
V2 in 0 {bias}
.endif
R1 in 0 1k
.end";
    let run = |jobs| {
        let output = mc(
            deck,
            &[
                "--runs",
                "3",
                "--probe",
                "v(in)",
                "--spec",
                "v(in) < 2",
                "--jobs",
                jobs,
            ],
        );
        assert!(String::from_utf8_lossy(&output.stderr).contains("MC solver failures: 3"));
        report(output, false)
    };
    let csv = run("1");
    assert_eq!(csv, run("2"));
    let mut lines = csv.lines();
    let header = lines.next().unwrap();
    assert!(header.ends_with("trials,converged,unresolved,solver_failures,finite_fraction,spec_1_passed,spec_1_yield,passed,yield"));
    assert!(lines.next().unwrap().ends_with(",3,3,0,0,1,3,1,3,1"));
    assert!(lines.next().unwrap().ends_with(",3,0,0,3,0,0,0,0,0"));
    assert!(lines.next().is_none());
}
