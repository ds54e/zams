//! Finite-policy ground truth, bounded failure and real mixed-signal replay.
use std::{
    env, fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        let id = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = env::temp_dir().join(format!("rescue-test-{}-{id}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(["rescue", "--out-rtl", "rescue.sv"])
            .args(args)
            .output()
            .unwrap()
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn report(run: Output) -> String {
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let json = String::from_utf8(run.stdout).unwrap();
    assert!(json.starts_with(r#"{"schema_version":1,"#));
    json
}

// Closed-form solution of the example's first-order linear ramp then hold.
// Use units of ticks and LSBs to stay independent of the simulator/RTL code.
fn rc_score(input: f64, policy: u8) -> (u16, u8) {
    let tau: f64 = 1.12;
    let rise: f64 = 0.01;
    let mut voltage = 8.;
    let mut previous = 8.;
    let mut code: u16 = 0;
    let mut index = 0;
    let mut ticks = 0;
    for bit in (0..4).rev() {
        let trial = code | (1 << bit);
        let wait = u8::from(bit != 3 && policy & (1 << index) != 0);
        ticks += 1 + wait;
        let target = f64::from(trial);
        let slope = (target - previous) / rise;
        voltage = target - slope * tau + (voltage - previous + slope * tau) * (-rise / tau).exp();
        voltage = target + (voltage - target) * ((rise - f64::from(1 + wait)) / tau).exp();
        previous = target;
        let high = input > voltage;
        if high {
            code = trial;
        }
        if bit < 3 {
            index = index * 2 + 1 + u8::from(high);
        }
    }
    (code.abs_diff(input.floor() as u16), ticks)
}

#[test]
fn rescue_documents_the_cold_start_reference_and_requires_icarus() {
    let f = Fixture::new();
    let help = f.run(&["--help"]);
    assert!(help.status.success(), "{help:?}");
    assert!(help.stderr.is_empty());
    let short = f.run(&["-h"]);
    assert!(short.status.success() && short.stderr.is_empty());
    assert_eq!(short.stdout, help.stdout);
    assert!(!f.0.join("rescue.sv").exists());
    let help = String::from_utf8(help.stdout).unwrap();
    for text in [help.as_str(), include_str!("../../examples/rescue.md")] {
        assert!(text.contains("ngspice-47") && text.contains("Icarus"));
        assert!(text.contains("internal cold-start reference"));
    }
    let run = f.run(&["--demo", "--sv-backend", "xezim"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("rescue supports only the icarus"));
}

#[test]
fn all_128_scores_match_the_rc_solution_including_infeasible_deadlines() {
    let f = Fixture::new();
    fs::write(f.0.join("rescue.sv"), "previous RTL").unwrap();
    let json = report(f.run(&[
        "--demo",
        "--inputs",
        "0.190625,0.621875",
        "--max-extra-ticks",
        "0",
    ]));
    let table = (0..128)
        .map(|word| {
            let (a, t) = rc_score(3.05, word);
            let (b, u) = rc_score(9.95, word);
            format!("[{},{}]", a.max(b), t.max(u))
        })
        .collect::<Vec<_>>()
        .join(",");
    assert!(json.contains(&format!(r#""policy_scores_error_lsb_and_ticks":[{table}]"#)));
    assert!(json.contains(r#""cold_start_conversions":256"#));
    assert!(json.contains(r#""status":"no_policy_on_grid","rtl":null"#));
    assert_eq!(
        fs::read_to_string(f.0.join("rescue.sv")).unwrap(),
        "previous RTL"
    );
}

#[test]
fn smaller_windows_enumerate_only_the_reachable_tree_depth() {
    let f = Fixture::new();
    for (window, policies) in [("1", 2), ("2", 8)] {
        let json = report(f.run(&[
            "--demo", "--window", window, "--vdiff", "0,vin", "--inputs", "0.9",
        ]));
        assert!(
            json.contains(&format!(
                r#""policies":{policies},"cold_start_conversions":{policies},"feasible_policies":0"#
            )),
            "{json}"
        );
    }
}

#[test]
fn rejects_windows_outside_the_bounds_and_input_overwrites() {
    let f = Fixture::new();
    for args in [
        vec!["--demo", "--window", "4"],
        vec!["--demo", "--bits", "1", "--window", "2"],
        vec!["--demo", "--window", "0"],
        vec!["--demo", "--max-extra-ticks", "3"],
        vec!["--demo", "--inputs", "NaN"],
        vec!["--demo", "--tick", "0"],
    ] {
        let run = f.run(&args);
        assert!(!run.status.success() && run.stdout.is_empty(), "{args:?}");
    }
    let deck = include_str!("../../examples/rescue_rc.sp");
    fs::write(f.0.join("rescue.sv"), deck).unwrap();
    let run = f.run(&["--netlist", "rescue.sv", "--inputs", "0.9"]);
    assert!(!run.status.success());
    assert_eq!(fs::read_to_string(f.0.join("rescue.sv")).unwrap(), deck);
}

#[test]
#[ignore = "requires ngspice-47 and Icarus Verilog"]
fn closed_loop_wait_depends_on_the_previous_comparator_pin() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        include_str!("../../examples/rescue_rc.sp"),
    )
    .unwrap();
    let json = report(f.run(&["--netlist", "rc.sp", "--inputs", "0.190625,0.621875"]));
    assert!(
        json.contains(r#""status":"verified","policy":2,"#),
        "{json}"
    );
    assert!(json.contains(
        r#""baseline_max_error_lsb":2,"baseline_worst_ticks":4,"max_error_lsb":0,"worst_ticks":5"#
    ));
    assert!(fs::read_to_string(f.0.join("rescue.sv"))
        .unwrap()
        .contains("POLICY = 7'd2"));

    fs::write(f.0.join("rescue.sv"), "previous RTL").unwrap();
    let run = f.run(&[
        "--netlist",
        "rc.sp",
        "--inputs",
        "0.190625,0.621875",
        "--validation-inputs",
        "0.315625",
    ]);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("independent replay failed"));
    assert_eq!(
        fs::read_to_string(f.0.join("rescue.sv")).unwrap(),
        "previous RTL"
    );
}

#[test]
#[ignore = "release demo exhausts 128 policies and replays 216 inputs with ngspice-47 and Icarus"]
fn full_demo_rescues_the_held_out_grid() {
    let f = Fixture::new();
    let json = report(f.run(&["--demo"]));
    assert!(json.contains(r#""cold_start_conversions":2048"#));
    assert!(json.contains(r#""inputs":216,"baseline_max_error_lsb":2,"baseline_worst_ticks":4,"max_error_lsb":1,"worst_ticks":6"#),"{json}");
}

#[test]
fn library_plant_scores_decimal_boundaries_and_rejects_aliased_outputs() {
    let f = Fixture::new();
    fs::write(
        f.0.join("cell.lib"),
        ".lib tt\n.subckt cell dac\nR1 dac q.n 1k\nC1 q.n 0 10f\n.ends\n.endl tt",
    )
    .unwrap();
    fs::write(
        f.0.join("plant.sp"),
        "RC\n.lib cell.lib tt\nRvin vin 0 1g\nX.1 dac cell\n.tran 10p 10n\n.end",
    )
    .unwrap();
    fs::write(f.0.join("rescue.sv"), "untouched").unwrap();
    let run = |pair, input| {
        f.run(&[
            "--netlist",
            "plant.sp",
            "--vdiff",
            pair,
            "--vref",
            "1.6",
            "--window",
            "1",
            "--inputs",
            input,
        ])
    };
    // The grounded positive input makes every decision low. The reported
    // error is exactly the ideal code and no policy can meet the bound.
    for (input, code) in [
        ("0.29999999999999993", 2),
        ("300m", 3),
        ("0.30000000000000004", 3),
        ("1.6", 15),
    ] {
        for pair in ["0,x.1.q.n", "gnd,x%2e1.q%2en"] {
            let json = report(run(pair, input));
            assert!(
                json.contains(&format!(
                    r#""policy_scores_error_lsb_and_ticks":[[{code},4],[{code},5]]"#
                )),
                "{json}"
            );
            assert!(json.contains("no_policy_on_grid"));
        }
    }
    let bad = run("x.1.q.n,x%2e1.q%2en", "300m");
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("two distinct nodes"));
    assert_eq!(
        fs::read_to_string(f.0.join("rescue.sv")).unwrap(),
        "untouched"
    );
}
