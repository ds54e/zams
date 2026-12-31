//! Exercise the executable and independent cold simulators, without solver
//! checkpoint or campaign calls in the reference paths.
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{collections::BTreeSet, fs, path::PathBuf, process::Command};
use zams_cli::pdk_install::{hex, sha256_bytes};
use zams_solve::{CircuitBuilder, NortonPortId, Simulator, SpiceTemplate};

const RC: &str = "Startup from a ramp
.param r=1k pull=10k
Vdd in 0 PWL(0 0 1n 1.2)
Rdrive in out {r}
Rbias out 0 {pull}
Cload out 0 2p
.option method=gear
.tran 100p 10n
.end
";

const ADC: &str = "Clocked differential sampler
Vclk clk 0 PULSE(0 1.2 2.2n 100p 100p 2n 5n)
Rpos vip 0 10meg
Rneg vin 0 10meg
Spos qp vip clk 0 pass
Sneg qn vin clk 0 pass
.model pass SW(Ron=50 Roff=1e12 Vt=0.6 Vh=0.01)
Cp qp 0 25f
Cn qn 0 25f
Rp qp 0 2meg
Rn qn 0 2meg
.tran 100p 8n
.end
";

struct Case(PathBuf);
impl Case {
    fn new() -> Self {
        let c = Self(test_dir::create("zams-fork"));
        fs::write(c.0.join("rc.sp"), RC).unwrap();
        fs::write(c.0.join("adc.sp"), ADC).unwrap();
        fs::write(
            c.0.join("op.sp"),
            "DC only\nV1 a 0 1\nR1 a 0 1k\n.op\n.end\n",
        )
        .unwrap();
        c
    }

    fn output(&self, args: &[&str], code: i32) -> std::process::Output {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        out
    }

    fn call(&self, args: &[&str], code: i32) -> String {
        String::from_utf8(self.output(args, code).stdout).unwrap()
    }

    fn verified(&self, args: &[&str]) -> Json {
        let run = |n| {
            self.call(
                &[args, &["--verify-cold", "--threads", n, "--json"]].concat(),
                0,
            )
        };
        let one = run("1");
        let file = args
            .windows(2)
            .find(|a| a[0] == "-o")
            .map(|a| self.0.join(a[1]));
        let full = || file.as_ref().map(|p| fs::read(p).unwrap());
        let serial = full();
        assert_eq!(one, run("4"));
        assert_eq!(serial, full());
        let doc = json::parse(&one);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["status"].string(), "PASS");
        assert_eq!(doc["checks"].array()[0]["name"].string(), "cold_max_ulp");
        assert_eq!(doc["checks"].array()[0]["value"].number(), 0.);
        assert!(doc["summary"]["prefix_steps"].number() > 0.);
        assert!(doc["diagnostics"].array().is_empty());
        doc
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn cold(deck: &str, names: &[&str]) -> (Simulator, Vec<NortonPortId>) {
    let template = SpiceTemplate::from_stream(deck.lines().skip(1).map(|s| (s, None))).unwrap();
    let config = template.point(0).unwrap().transient_config().unwrap();
    let mut circuit = CircuitBuilder::new().build().unwrap();
    let mut ports = vec![];
    circuit
        .apply_parameters_with(&template, 0, &[], &Default::default(), |_, b| {
            for name in names {
                let node = b.existing_node(name).unwrap();
                ports.push(b.norton_port(node, None, 0.01, 0.)?);
            }
            Ok(())
        })
        .unwrap();
    (
        Simulator::new(circuit, config, vec![], true).unwrap(),
        ports,
    )
}

fn step(sim: &mut Simulator, end: f64) {
    let (step, _) = sim.step(end).unwrap();
    sim.recycle_step(step);
}

fn check_leaf(sim: &Simulator, run: &Json, hash: &[u8]) {
    assert_eq!(sim.time.to_bits(), 10e-9_f64.to_bits());
    let v = sim.voltage(sim.circuit.node("out").unwrap());
    assert_eq!(run["final_v"].number().to_bits(), v.to_bits());
    assert_eq!(run["accepted_steps"].number(), sim.stats.accepted as f64);
    assert_eq!(run["waveform_sha256"].string(), hex(hash));
}

#[test]
fn pattern_source_matches_explicit_knots_in_design_commands() {
    let c = Case::new();
    let run = |wave: &str| {
        let deck = format!(
            "Binary pattern\n.param r=1k hi=1 tb=0.25n\nV1 in 0 {wave}\n\
             R1 in out {{r}}\nR2 out 0 1k\nC1 out 0 1p\n.tran 10p 5n\n.end"
        );
        fs::write(c.0.join("bits.sp"), deck).unwrap();
        [
            c.call(&["delta", "bits.sp", "bits.sp"], 0),
            c.call(
                &[
                    "fork", "campaign", "bits.sp", "--at", "1n", "--branch", "r=1k", "--probe",
                    "v(out)",
                ],
                0,
            ),
            c.call(
                &[
                    "opt",
                    "bits.sp",
                    "--param",
                    "r=100:10k",
                    "--objective",
                    "v(out)=0.4",
                    "--budget",
                    "40",
                ],
                0,
            ),
            c.call(
                &[
                    "yield", "bits.sp", "--node", "out", "--vary", "r=50", "--upper", "0.6",
                ],
                0,
            ),
        ]
    };
    let pattern = run("pAt({hi} 0 0 0.125n 0.125n {tb} B1011)");
    let knots = run("pwl(0 1 0.1875n 1 0.3125n 0 0.4375n 0 0.5625n 1 1n 1)");
    assert_eq!(pattern, knots);
}

#[test]
fn issue_1549_fork_source_supplies_impulse_but_free_plate_keeps_charge() {
    let c = Case::new();
    let deck = "* loaded step
.param a=1
V1 in 0 {a}
R1 in out 1k
C1 in out 0.1p
C2 out 0 1p
R2 out 0 1k
.tran 10p 6n
.end";
    fs::write(c.0.join("rc.sp"), deck).unwrap();
    let fork = c.verified(&[
        "fork", "campaign", "rc.sp", "--at", "2n", "--branch", "a=1.5", "--probe", "v(out)",
    ]);
    // Feedthrough is 0.5 V * C1/(C1+C2), followed by a 0.55 ns decay.
    let expected = 0.75 - (0.25 - 0.5 / 11.) * (-4_f64 / 0.55).exp();
    let actual = fork["runs"].array()[0]["final_v"].number();
    assert!((actual - expected).abs() < 1e-6, "{actual}");
    let step = deck.replace("{a}", "PWL(0 1 2n 1 2n 1.5)");
    fs::write(c.0.join("rc.sp"), step).unwrap();
    let csv = c.call(&["sim", "rc.sp", "--probe", "v(out)"], 0);
    let pwl: f64 = csv
        .lines()
        .last()
        .unwrap()
        .split_once(',')
        .unwrap()
        .1
        .parse()
        .unwrap();
    assert!((pwl - actual).abs() < 1e-6);
}

#[test]
fn issue_1549_fork_load_edit_releases_gate_plates_on_fixed_rails() {
    let c = Case::new();
    for caps in ["cgso=0.3n cgdo=0.3n", "tox=4n"] {
        let deck = format!(
            "* load edit
.param load=10f
VDD vdd 0 1.8
Vin in 0 0
Mn out in 0 0 nm w=1u l=.2u
Mp out in vdd vdd pm w=2u l=.2u
C1 out 0 {{load}}
.model nm nmos(level=1 vto=0.4 kp=200u {caps})
.model pm pmos(level=1 vto=-0.4 kp=100u {caps})
.tran 1p 3n
.end"
        );
        fs::write(c.0.join("inv.sp"), deck).unwrap();
        let fork = c.verified(&[
            "fork", "campaign", "inv.sp", "--at", "2n", "--branch", "load=20f", "--probe", "v(out)",
        ]);
        assert!((fork["runs"].array()[0]["final_v"].number() - 1.8).abs() < 1e-6);
    }
}

#[test]
fn campaign_gear_all_rows_match_literal_cold_edits() {
    let c = Case::new();
    let args = [
        "fork",
        "campaign",
        "rc.sp",
        "--at",
        "4n",
        "--probe",
        "v(out)",
        "--branch",
        "r=2k,pull=4k",
        "--branch",
        "r=1k,pull=1k",
        "--branch",
        "r=5k,pull=1k",
        "--branch",
        "r=500,pull=5k",
    ];
    let doc = c.verified(&args);
    let summary = &doc["summary"];
    assert_eq!(summary["mode"].string(), "campaign");
    assert_eq!(
        summary["steps_saved"].number(),
        3. * summary["prefix_steps"].number()
    );
    let mut distinct = BTreeSet::new();
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 4);
    for (i, run) in runs.iter().enumerate() {
        let literal = args[8 + 2 * i].replace(',', " ");
        let (mut sim, _) = cold(RC, &[]);
        let mut bytes = vec![];
        let mut record = |sim: &Simulator| {
            bytes.extend(sim.time.to_le_bytes());
            for v in sim.x.iter() {
                bytes.extend(v.to_le_bytes());
            }
        };
        record(&sim);
        for end in [4e-9, 10e-9] {
            while sim.time < end {
                step(&mut sim, end);
                record(&sim);
            }
            if end == 4e-9 {
                let seed = sim.jump_seed().unwrap();
                sim.circuit = cold(&RC.replace("r=1k pull=10k", &literal), &[]).0.circuit;
                sim.jump_from(&seed).unwrap();
                record(&sim);
            }
        }
        sim.finish_transient().unwrap();
        check_leaf(&sim, run, &sha256_bytes(&bytes));
        assert!(distinct.insert(run["waveform_sha256"].string()));
        assert_eq!(
            run["accepted_steps"].number(),
            summary["prefix_steps"].number() + run["suffix_steps"].number()
        );
    }
}

#[test]
fn included_source_edits_cannot_change_the_time_grid() {
    let c = Case::new();
    fs::write(c.0.join("rail.inc"), ".param supply=0.1 tmax=100p\n").unwrap();
    fs::write(
        c.0.join("jump.sp"),
        r#"Parametric source
.include "rail.inc"
Vdd in 0 {supply}
R1 in out 1k
C1 out 0 2p
.tran 1n 8n 0 {tmax}
.save v(out)
.end
"#,
    )
    .unwrap();
    let args = [
        "fork", "jump.sp", "--at", "2n", "--probe", "v(in)", "--branch", "supply=1", "--branch",
    ];
    let valid = [&args[..], &["supply=0.3"]].concat();
    let verified = c.verified(&valid);
    let ordinary = json::parse(&c.call(&[&valid[..], &["--json"]].concat(), 0));
    assert!(matches!(ordinary["summary"]["cold_verified"], Json::False));
    assert!(ordinary["checks"].array().is_empty());
    for (i, v) in [1., 0.3].into_iter().enumerate() {
        let run = &ordinary["runs"].array()[i];
        assert_eq!(run["final_v"].number(), v);
        assert_eq!(
            run["waveform_sha256"].string(),
            verified["runs"].array()[i]["waveform_sha256"].string()
        );
    }
    let invalid = json::parse(&c.call(
        &[&args[..], &["tmax=500p", "--threads", "4", "--json"]].concat(),
        3,
    ));
    assert!(invalid["runs"].array().is_empty());
    assert!(invalid["diagnostics"].array()[0]["message"]
        .string()
        .contains("analysis"));
}

#[test]
fn tree_matches_cold_paths_and_restores_the_parent_load() {
    let c = Case::new();
    let doc = c.verified(&[
        "fork",
        "tree",
        "rc.sp",
        "--probe",
        "v(out)",
        "--at",
        "4n",
        "--branch",
        "out=1m,0",
        "--branch",
        "OUT=2m,1m",
        "--at",
        "7n",
        "--branch",
        "out=0,0",
        "--branch",
        "out=0,-1m,8n",
    ]);
    let summary = &doc["summary"];
    assert_eq!(summary["nodes"].number(), 7.);
    assert!(summary["steps_saved"].number() > 3. * summary["prefix_steps"].number());
    assert_eq!(summary["campaign_sha256"].string().len(), 64);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 4);
    let mut distinct = BTreeSet::new();
    for (i, run) in runs.iter().enumerate() {
        let (mut sim, ports) = cold(RC, &["out"]);
        let (g, j) = if i < 2 { (1e-3, 0.) } else { (2e-3, 1e-3) };
        let pulse = i % 2 == 1;
        let mut hash = [0; 32];
        let mut record = |sim: &Simulator| {
            let mut bytes = hash.to_vec();
            bytes.extend(sim.time.to_le_bytes());
            bytes.extend((sim.x.len() as u64).to_le_bytes());
            for v in sim.x.iter() {
                bytes.extend(v.to_le_bytes());
            }
            hash = sha256_bytes(&bytes);
        };
        for end in [4e-9, 7e-9, 8e-9, 10e-9] {
            if end == 8e-9 && !pulse {
                continue;
            }
            while sim.time < end {
                record(&sim);
                step(&mut sim, end);
            }
            if end == 4e-9 || end == 8e-9 {
                sim.set_norton_drive(ports[0], g, j).unwrap();
            } else if end == 7e-9 {
                sim.set_norton_drive(ports[0], 0., if pulse { -1e-3 } else { 0. })
                    .unwrap();
            }
        }
        sim.finish_transient().unwrap();
        record(&sim);
        check_leaf(&sim, run, &hash);
        assert!(distinct.insert(hash));
    }
}

#[test]
fn sar_drives_the_switched_deck_and_the_output_polarity_decides_the_code() {
    let c = Case::new();
    let options = [
        "fork",
        "zoom",
        "adc.sp",
        "--from",
        "2n",
        "--to",
        "4n",
        "--step",
        "10p",
        "--inputs",
        "vip,vin",
        "--bits",
        "4",
        "--vref",
        "1",
        "--lsb-bits",
        "2",
        "--zoom-window",
        "20m",
        "--vin",
        "0.17",
        "--vin",
        "0.49",
        "--vin",
        "0.65",
        "--vin",
        "0.91",
        "--probe",
    ];
    let doc = c.verified(&[&options[..], &["v(qp,qn)"]].concat());
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 4);
    for (run, code) in runs.iter().zip([2., 7., 10., 14.]) {
        assert_eq!(run["code"].number(), code);
        assert!(run["fast_rnm_decisions"].number() >= 1.);
        assert!(run["spice_zoom_decisions"].number() >= 2.);
        assert_eq!(
            run["fast_rnm_decisions"].number() + run["spice_zoom_decisions"].number(),
            4.
        );
        assert!(run["window_steps"].number() >= 400.);
    }
    assert_eq!(runs[1]["spice_zoom_decisions"].number(), 3.);
    let reversed = json::parse(&c.call(&[&options[..], &["v(qn,qp)", "--json"]].concat(), 0));
    for (normal, reverse) in runs.iter().zip(reversed["runs"].array()) {
        assert_ne!(normal["code"].number(), reverse["code"].number());
    }
}

#[test]
fn resumed_window_matches_every_fine_cold_endpoint() {
    let c = Case::new();
    let args = [
        "fork",
        "zoom",
        "adc.sp",
        "--from",
        "2n",
        "--to",
        "4n",
        "--step",
        "10p",
        "--probe",
        "v(qp,qn)",
        "--inputs",
        "vip,vin",
        "--bits",
        "1",
        "--vref",
        "1",
        "--vin",
        "0.75",
        "-o",
        "window.json",
    ];
    let doc = c.verified(&args);
    let full = json::parse(&fs::read_to_string(c.0.join("window.json")).unwrap());
    let run = &full["runs"].array()[0];
    assert_eq!(run["code"].number(), 1.);
    assert_eq!(
        doc["runs"].array()[0]["window_hash"].string(),
        run["window_hash"].string()
    );
    let rows = run["table"]["rows"].array();
    let (mut sim, ports) = cold(ADC, &["vip", "vin"]);
    let p = sim.circuit.node("qp").unwrap();
    let n = sim.circuit.node("qn").unwrap();
    sim.advance(2e-9).unwrap();
    assert_eq!(
        doc["summary"]["prefix_steps"].number(),
        sim.stats.accepted as f64
    );
    sim.config.max_step = sim.config.max_step.min(10e-12);
    // Vdac = 0.5 V. Bias a 250 mV differential at a 500 mV common mode.
    for (port, v) in ports.into_iter().zip([0.625, 0.375]) {
        sim.set_norton_drive(port, 1e-3, 1e-3 * v).unwrap();
    }
    let mut samples = rows.iter();
    loop {
        if sim.time == 4e-9 {
            sim.finish_transient().unwrap();
        }
        let row = samples.next().unwrap();
        assert_eq!(row.at(0), 0.);
        assert_eq!(row.at(1).to_bits(), sim.time.to_bits());
        assert_eq!(
            row.at(2).to_bits(),
            (sim.voltage(p) - sim.voltage(n)).to_bits()
        );
        if sim.time == 4e-9 {
            break;
        }
        let before = sim.time;
        step(&mut sim, 4e-9);
        assert!(sim.time > before && sim.time - before <= 10e-12 + 1e-24);
    }
    assert!(samples.next().is_none());
    assert!(rows.first().unwrap().at(2).abs() < 1e-6);
    assert!(rows.last().unwrap().at(2) > 0.24);
}

#[test]
fn zoom_help_uses_fork_only_with_a_deck() {
    let c = Case::new();
    let retired = c.output(&["zoom", "--help"], 2);
    let err = String::from_utf8_lossy(&retired.stderr);
    assert!(err.contains("zoom replaced_by wave zoom"), "{err}");
    let retired = c.output(&["zoom", "adc.sp", "--help"], 2);
    assert!(String::from_utf8_lossy(&retired.stderr).contains("zoom FILE.sp replaced_by fork zoom"));
    assert_eq!(
        c.call(&["fork", "zoom", "adc.sp", "--help"], 0),
        c.call(&["fork", "zoom", "--help"], 0)
    );
}

#[test]
fn fork_help_aliases_and_observation_only_window() {
    let c = Case::new();
    for mode in ["campaign", "tree", "zoom"] {
        let help = c.call(&["fork", mode, "--help"], 0);
        assert!(help.contains(&format!("zams fork {mode} FILE.sp")));
        assert!(help.contains("--verify-cold"));
    }
    let text = c.call(
        &[
            "fork", "rc.sp", "--at", "0", "--branch", "r=2k", "--probe", "v(out)",
        ],
        0,
    );
    assert!(text.contains("r=2k") && text.contains(" V"));
    let window = [
        "zoom", "adc.sp", "--from", "2n", "--to", "4n", "--step", "10p", "--probe", "v(clk)",
    ];
    let obs = c.verified(&[&["fork"][..], &window].concat());
    let run = &obs["runs"].array()[0];
    assert!(run["final_v"].number() > 1.);
    assert!(run["window_steps"].number() >= 200.);
    assert_eq!(run["table"]["rows"].array().len(), 20);
    assert_eq!(
        run["table"]["total_rows"].number(),
        1. + run["window_steps"].number()
    );
    assert!(c
        .call(&["wave", "zoom", "--help"], 0)
        .contains("wave zoom FILE.zwf"));
}

#[test]
fn data_sweep_is_not_a_single_transient_deck_point() {
    let c = Case::new();
    let deck = RC.replace(
        ".tran 100p 10n",
        ".tran 100p 10n sweep data=loads\n.data loads r\n2k\n3k\n.enddata",
    );
    fs::write(c.0.join("sweep.sp"), deck).unwrap();
    for mode in [
        "campaign sweep.sp --at 2n --branch r=1k",
        "tree sweep.sp --at 1n --branch out=0,0 --at 2n --branch out=0,0",
        "zoom sweep.sp --from 1n --to 4n --step 1n --probe v(out)",
    ] {
        let args = format!("fork {mode} --json");
        let report = c.call(&args.split_whitespace().collect::<Vec<_>>(), 3);
        assert!(
            report.contains("fork requires a single transient deck point"),
            "{report}"
        );
        assert!(json::parse(&report)["runs"].array().is_empty());
    }
}

#[test]
fn bad_times_branches_decks_and_zoom_inputs_fail_before_results() {
    let c = Case::new();
    let reject = |args: &[&str], code| {
        let doc = json::parse(&c.call(&[&["fork"], args, &["--json"]].concat(), code));
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(!doc["diagnostics"].array().is_empty());
        assert!(doc["runs"].array().is_empty());
    };
    for at in ["-1p", "10n", "11n", "NaN", "inf", "1e999"] {
        reject(&["campaign", "rc.sp", "--at", at, "--branch", "r=1k"], 2);
        reject(
            &[
                "tree", "rc.sp", "--at", "1n", "--branch", "out=0,0", "--at", at, "--branch",
                "out=1m,0",
            ],
            2,
        );
        reject(
            &[
                "zoom", "rc.sp", "--from", at, "--to", "10n", "--step", "10p", "--probe", "v(out)",
            ],
            2,
        );
    }
    reject(&["campaign", "rc.sp", "--at", "1n"], 2);
    for branch in ["", "r=", "r=1k,", "=2k", "r=1k,R=2k", "r=NaN"] {
        reject(&["campaign", "rc.sp", "--at", "1n", "--branch", branch], 2);
    }
    reject(
        &["campaign", "rc.sp", "--at", "1n", "--branch", "missing=1k"],
        3,
    );
    reject(&["campaign", "op.sp", "--at", "1n", "--branch", "r=1k"], 3);
    reject(
        &[
            "tree", "op.sp", "--at", "1n", "--branch", "a=0,0", "--at", "2n", "--branch", "a=1m,0",
        ],
        3,
    );
    reject(
        &[
            "zoom", "op.sp", "--from", "1n", "--to", "2n", "--step", "1p", "--probe", "v(a)",
        ],
        3,
    );
    reject(
        &[
            "tree", "rc.sp", "--at", "1n", "--at", "2n", "--branch", "out=1m,0",
        ],
        2,
    );
    reject(
        &[
            "tree",
            "rc.sp",
            "--at",
            "1n",
            "--branch",
            "out=0,0,3n",
            "--at",
            "2n",
            "--branch",
            "out=1m,0",
        ],
        2,
    );
    let window = [
        "zoom", "adc.sp", "--from", "2n", "--to", "4n", "--step", "10p", "--probe", "v(clk)",
    ];
    for invalid in [
        ["--inputs", "vip,vin"],
        ["--vin", "0.5"],
        ["--threads", "0"],
        ["--step", "0"],
    ] {
        reject(&[&window[..], &invalid].concat(), 2);
    }
}

const DRAIN_EDGE: &str = "saturated MOS drain displacement
.param rl=2k
Vd vdd 0 1.8
Vin g 0 PULSE(0.6 1.0 0.1n 0.2n 0.1n 50n 100n)
M1 d g 0 0 nm w=100u l=1u
Rd vdd d {rl}
.model nm nmos level=1 vto=0.45 kp=1u tox=4n
.tran 1p 0.29n
.end
";

#[test]
fn mos1_charge_in_fork_delta_and_rpc_matches_sim() {
    use std::{io::Write, process::Stdio};
    let c = Case::new();
    for (model, expected) in [("tox=4n", 1.77191), ("cox=8.6325m", 2.69271)] {
        let deck = DRAIN_EDGE.replace("tox=4n", model);
        fs::write(c.0.join("d.sp"), &deck).unwrap();
        let trace = c.call(&["sim", "d.sp", "--probe", "v(d)"], 0);
        let reference: f64 = trace
            .lines()
            .last()
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        assert!((reference - expected).abs() < 1e-5);
        let fork = c.verified(&[
            "fork", "campaign", "d.sp", "--at", "0.01n", "--branch", "rl=2k", "--probe", "v(d)",
        ]);
        let delta = json::parse(&c.call(&["delta", "d.sp", "d.sp", "--json"], 0));
        let mut rpc = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["rpc", "--stdio"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        writeln!(rpc.stdin.take().unwrap(),r#"{{"jsonrpc":"2.0","id":1,"method":"session.open","params":{{}}}}
{{"jsonrpc":"2.0","id":2,"method":"session.load_deck","params":{{"session":1,"titled":true,"deck":{deck:?}}}}}
{{"jsonrpc":"2.0","id":3,"method":"sim.run","params":{{"session":1,"analysis":"tran"}}}}"#).unwrap();
        let output = rpc.wait_with_output().unwrap();
        assert!(output.status.success());
        let reply = json::parse(
            std::str::from_utf8(&output.stdout)
                .unwrap()
                .lines()
                .last()
                .unwrap(),
        );
        let endpoints = [
            fork["runs"].array()[0]["final_v"].number(),
            delta["summary"]["endpoints"]["v(d)"].number(),
            reply["result"]["metrics"]["final"]["v(d)"].number(),
        ];
        assert_eq!(endpoints, [reference; 3], "{model}");
    }
}

#[test]
fn mos1_charge_prevents_false_sigma_pass() {
    let c = Case::new();
    fs::write(c.0.join("d.sp"), DRAIN_EDGE).unwrap();
    // The nominal drain is below either lower limit, so an MPP search
    // starting from a passing design is undefined.
    for args in [
        vec![
            "yield",
            "d.sp",
            "--node",
            "d",
            "--vary",
            "rl=300",
            "--analysis",
            "tran",
            "--lower",
            "2",
            "--target-sigma",
            "3",
            "--samples",
            "1024",
            "--threads",
            "8",
        ],
        vec![
            "opt",
            "d.sp",
            "--objective",
            "v(d)>=2.5",
            "--param",
            "rl=1k:2k:100",
            "--sigma",
            "3",
            "--budget",
            "10",
        ],
    ] {
        let out = c.output(&args, 4);
        let msg = String::from_utf8(out.stderr).unwrap();
        assert!(msg.contains("strictly safe nominal"), "{msg}");
    }
}
