use std::collections::BTreeMap;
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("multiverse")
        .args(args)
        .output()
        .unwrap()
}

fn rows(output: &Output) -> BTreeMap<usize, Vec<f64>> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut lines = std::str::from_utf8(&output.stdout).unwrap().lines();
    assert_eq!(
        lines.next(),
        Some("branch,load_s,onset_s,load_v,vdiff_v,decision")
    );
    let mut rows = BTreeMap::new();
    for line in lines {
        let mut fields = line.split(',');
        let id = fields.next().unwrap().parse().unwrap();
        let row: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
        assert_eq!(row.len(), 5);
        assert!(row.iter().all(|v| v.is_finite()));
        assert_eq!(row[4], f64::from(row[3] > 0.));
        assert!(rows.insert(id, row).is_none(), "repeated branch {id}");
    }
    rows
}

const RC_SWEEP: &[&str] = &[
    "--netlist",
    "tests/analysis/multiverse_rc.sp",
    "--load-node",
    "out",
    "--vdiff",
    "out,threshold",
    "--fork",
    "1e-9",
    "--strobe",
    "3e-9",
    "--phase-step",
    "5e-10",
    "--rise",
    "1e-10",
    "--max-load",
    "0.005",
    "--loads",
    "4",
    "--phases",
    "3",
];

#[test]
fn rc_sweep_preserves_load_and_phase_across_workers() {
    let serial = rows(&run(&[RC_SWEEP, &["--workers", "1"]].concat()));
    let parallel = rows(&run(&[RC_SWEEP, &["--workers", "3"]].concat()));
    assert_eq!(serial, parallel);
    assert_eq!(serial.len(), 12);
    for (id, row) in &serial {
        assert_eq!(row[0], 0.005 * ((id / 3 + 1) as f64 / 4.));
        assert_eq!(row[1], 1e-9 + 5e-10 * (id % 3) as f64);
        assert!((row[2] - 0.4 - row[3]).abs() < 1e-12);
        if id % 3 > 0 {
            assert!(
                row[2] > serial[&(id - 1)][2],
                "later onset should reduce droop"
            );
        }
        if *id >= 3 {
            assert!(
                row[2] < serial[&(id - 3)][2],
                "larger load should increase droop"
            );
        }
    }
    assert_eq!(serial[&0][4], 1.);
    assert_eq!(serial[&11][4], 0.);
}

#[test]
fn invalid_sweep_fails_before_dispatch() {
    for (flag, value) in [
        ("--workers", "0"),
        ("--load-node", "missing"),
        ("--phases", "0"),
        ("--phase-step", "2"),
        ("--max-load", "NaN"),
        ("--vdiff", "out,gnd,out"),
    ] {
        let mut args = RC_SWEEP.to_vec();
        if let Some(i) = args.iter().position(|&s| s == flag) {
            args[i + 1] = value;
        } else {
            args.extend([flag, value]);
        }
        let output = run(&args);
        assert!(!output.status.success(), "{args:?}");
        assert!(output.stdout.split(|&c| c == b'\n').count() <= 2);
    }
}

#[test]
#[ignore = "release demo requires KT-5 OSDI models and ngspice-47"]
fn ldo_sar_512_branches_match_16_cold_replays() {
    let output = run(&["--demo"]);
    let rows = rows(&output);
    assert_eq!(rows.len(), 512);
    for id in 0..512 {
        assert_eq!(rows[&id][0], 0.025 * ((id / 32 + 1) as f64 / 16.));
        assert_eq!(rows[&id][1], 8e-9 + 50e-12 * (id % 32) as f64);
    }
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(
        log.contains("cold ngspice-47 matched 16/16 sampled branches"),
        "{log}"
    );
    let mut high = 0;
    for i in 0..16 {
        let id = i * 511 / 15;
        let bit = rows[&id][4] as usize;
        assert!(
            log.contains(&format!("cold branch={id} decision={bit} ")),
            "{log}"
        );
        high += bit;
    }
    assert!(
        (1..16).contains(&high),
        "sampled decisions must exercise both outcomes"
    );
}

#[test]
fn delayed_law_replays_the_same_history_for_each_load() {
    let mut args = RC_SWEEP.to_vec();
    args.extend([
        "--typed-vams",
        "tests/analysis/multiverse_delay.vams",
        "--workers",
        "3",
    ]);
    let sweep = rows(&run(&args));
    assert_eq!(sweep.len(), 12);
    // An isolated branch must match the same load after earlier branches
    // have advanced the simulator and changed the delayed voltage history.
    let loads = args.iter().position(|s| *s == "--loads").unwrap();
    args[loads + 1] = "1";
    let isolated = rows(&run(&args));
    assert_eq!(sweep[&9], isolated[&0]);
    assert!(sweep[&0][2] > sweep[&9][2]);
    assert!(sweep[&0][2] < rows(&run(RC_SWEEP))[&0][2]);
}

#[test]
fn dotted_load_and_readout_accept_literal_and_escaped_spellings() {
    let expected = rows(&run(RC_SWEEP));
    for (load, pair) in [
        ("x.1.out.q", "x.1.out.q,threshold"),
        ("x%2e1.out%2eq", "x%2e1.out%2eq,threshold"),
    ] {
        let mut args = RC_SWEEP.to_vec();
        args[1] = "tests/analysis/multiverse_dotted.sp";
        args[3] = load;
        args[5] = pair;
        assert_eq!(rows(&run(&args)), expected);
    }
}

#[test]
fn one_and_twenty_workers_produce_identical_branch_bits() {
    for delayed in [false, true] {
        let sweep = |workers| {
            let mut args = RC_SWEEP.to_vec();
            let i = args.iter().position(|&s| s == "--loads").unwrap();
            args[i + 1] = "8";
            args.extend(["--workers", workers]);
            if delayed {
                args.extend(["--typed-vams", "tests/analysis/multiverse_delay.vams"]);
            } else {
                args[1] = "tests/analysis/multiverse_dotted.sp";
                args[3] = "x.1.out.q";
                args[5] = "x%2e1.out%2eq,threshold";
            }
            // Rows stream in completion order. Compare every bit by branch ID.
            let data = rows(&run(&args));
            assert_eq!(data.len(), 24);
            data.into_iter()
                .map(|(id, row)| (id, row.into_iter().map(f64::to_bits).collect::<Vec<_>>()))
                .collect::<Vec<_>>()
        };
        assert_eq!(sweep("1"), sweep("20"));
    }
}

#[test]
fn typed_delay_cannot_be_silently_omitted_from_cold_replay() {
    let out = run(&[
        RC_SWEEP,
        &[
            "--typed-vams",
            "tests/analysis/multiverse_delay.vams",
            "--verify-ngspice",
        ],
    ]
    .concat());
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("self-contained SPICE deck"));
}
