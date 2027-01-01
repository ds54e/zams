//! Exercise both public audit modes and compare with ordinary adaptive sim.
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, path::PathBuf, process::Command};

const DETECTOR: &str = "Pulsed diode peak detector with a leaky hold capacitor
Vin in 0 PULSE(0 1.8 8n 1n 1n 1n 128n)
Rin in a 150
D1 a out rect
Chold out 0 6p
Rleak out 0 2meg
.model rect D(is=1e-14)
.options reltol=1e-9 abstol=1e-16 vntol=1e-12
.tran 1n 64n
.end
";

const INVERTER: &str = "MOS1 inverter driving an RLC load
Vdd vdd 0 1.2
Vin in 0 PULSE(0 1.2 0.25n 0.5n 0.5n 0.5n 10n)
M1 x in 0 0 nf w=10u l=1u
M2 x in vdd vdd pf w=20u l=1u
Cx x 0 0.1p
R1 x lead 40
L1 lead out 1n
C1 out 0 0.32p
.model nf nmos level=1 vto=0.36 kp=200u lambda=0.03
.model pf pmos level=1 vto=-0.36 kp=100u lambda=0.03
.options reltol=1e-9 abstol=1e-16 vntol=1e-12
.tran 31.25p 2n
.end
";

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        let dir = test_dir::create("dwr transient");
        fs::write(dir.join("detector.sp"), DETECTOR).unwrap();
        Self(dir)
    }

    fn run(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }

    fn audit(&self, deck: &str, tol: &str, code: i32) -> Json {
        let run = |threads| {
            self.run(
                &[
                    "sim",
                    "--dwr-audit",
                    deck,
                    "--probe",
                    "v(out)",
                    "--dwr-tol",
                    tol,
                    "--threads",
                    threads,
                    "--json",
                ],
                code,
            )
        };
        let one = run("1");
        assert_eq!(one, run("4"));
        json::parse(&one)
    }

    // Ordinary LTE control with two tight step ceilings, without an adjoint
    // or the audit's replay mesh. Read the actual final sample from the CSV.
    fn reference(&self, deck: &str, stop: f64, max_step: &str) -> f64 {
        // Both decks end with a two-argument .tran card.
        let deck = deck.replace("\n.end", &format!(" 0 {max_step}\n.end"));
        fs::write(self.0.join("tight.sp"), deck).unwrap();
        let csv = self.run(
            &[
                "sim", "tight.sp", "--probe", "v(out)", "--method", "trbdf2", "--tral", "off",
            ],
            0,
        );
        let (t, v) = csv.lines().last().unwrap().split_once(',').unwrap();
        assert_eq!(t.parse::<f64>().unwrap(), stop);
        v.parse().unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn diode_audit_tracks_tight_sim_and_is_worker_independent() {
    let case = Case::new();
    let tol = 2e-5;
    let reference = case.reference(DETECTOR, 64e-9, "0.5p");
    assert!((reference - case.reference(DETECTOR, 64e-9, "1p")).abs() < 0.001 * tol);
    for (command, mode) in [("sim", "--dwr-audit"), ("check", "--dwr")] {
        let audit = |n| {
            case.run(
                &[
                    command,
                    mode,
                    "detector.sp",
                    "--probe",
                    "v(out)",
                    "--dwr-tol",
                    "2e-5",
                    "--threads",
                    n,
                    "--json",
                ],
                0,
            )
        };
        let one = audit("1");
        assert_eq!(one, audit("4"));
        assert_eq!(one, audit("8"));
        let doc = json::parse(&one);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["command"].string(), command);
        assert_eq!(doc["status"].string(), "PASS");
        assert!(doc["diagnostics"].array().is_empty());
        let s = &doc["summary"];
        let coarse = s["coarse_goal"].number();
        let refined = s["refined_goal"].number();
        let eta = s["eta_dwr"].number();
        let bound = s["certified_bound"].number();
        let change = s["reference_goal"].number() - refined;
        let error = reference - refined;
        eprintln!("{command} reference={reference:e} coarse={coarse:e} refined={refined:e} true correction={error:e} eta_dwr={eta:e} bound={bound:e}");
        assert!((coarse - reference).abs() > tol);
        assert!(s["coarse_bound"].number() > tol);
        assert!(error.abs() <= bound && bound <= tol);
        assert!((0.9..=1.1).contains(&(eta / error)));
        assert!(bound < 3. * error.abs());
        assert_eq!(s["effectivity_index"].number(), eta / change);
        assert_eq!(s["bound_ratio"].number(), bound / change.abs());
        assert!((change - error).abs() < 0.1 * error.abs());
        assert!(s["rounds"].number() > 1.);
        assert!(s["refined_steps"].number() > s["coarse_steps"].number());
        // The controller requests extra replay subdivisions near the pulse.
        assert!(s["reference_steps"].number() > 4. * s["refined_steps"].number());
        assert_eq!(s["digest"].string().len(), 64);
        let check = &doc["checks"].array()[0];
        assert_eq!(check["value"].number(), bound);
        assert_eq!(check["max"].number(), tol);
        assert_eq!(check["status"].string(), "PASS");
    }
}

#[test]
fn mos1_inverter_at_decimal_source_corners() {
    let case = Case::new();
    fs::write(case.0.join("inverter.sp"), INVERTER).unwrap();
    let reference = case.reference(INVERTER, 2e-9, "0.05p");
    assert!((reference - case.reference(INVERTER, 2e-9, "0.1p")).abs() < 1e-9);
    let audit = |n| {
        case.run(
            &[
                "sim",
                "--netlist",
                "inverter.sp",
                "--probe",
                "v(out)",
                "--dwr-audit",
                "--dwr-tol",
                "20u",
                "--threads",
                n,
                "--json",
            ],
            0,
        )
    };
    let one = audit("1");
    assert_eq!(one, audit("4"));
    let result = json::parse(&one);
    let s = &result["summary"];
    let tol = s["tolerance"].number();
    let error = reference - s["refined_goal"].number();
    assert!((reference - s["coarse_goal"].number()).abs() > tol);
    assert!(error.abs() <= s["certified_bound"].number());
    assert!(s["certified_bound"].number() <= tol);
    assert!((0.9..=1.1).contains(&(s["eta_dwr"].number() / error)));
}

#[test]
fn rc_ramps_pass_with_both_estimate_and_replay_inside_tolerance() {
    let case = Case::new();
    for (name, rise, step, stop) in [("slow.sp", 10., 0.5, 9.), ("fast.sp", 1., 0.1, 4.)] {
        let deck = format!(
            "RC ramp
V1 a 0 PWL(0 0 {rise}n 1)
R1 a out 1k
C1 out 0 1p
.tran {step}n {stop}n
.end"
        );
        fs::write(case.0.join(name), deck).unwrap();
        let doc = case.audit(name, "1e-2", 0);
        assert_eq!(doc["status"].string(), "PASS");
        let s = &doc["summary"];
        // Unit ramp response for RC = 1 ns, followed by exponential settling.
        let t = f64::min(rise, stop);
        let truth = (t + (-t).exp_m1() * (t - stop).exp()) / rise;
        let refined = s["refined_goal"].number();
        let reference = s["reference_goal"].number();
        let change = reference - refined;
        assert!((reference - truth).abs() < 1e-8);
        assert!((refined - truth).abs() < 1e-4);
        assert_eq!(s["rounds"].number(), 1.);
        let estimate = s["coarse_bound"].number();
        let bound = s["certified_bound"].number();
        assert_eq!(estimate < change.abs(), name == "slow.sp");
        assert_eq!(bound, estimate.max(change.abs()));
        assert_eq!(s["bound_ratio"].number(), bound / change.abs());
        assert_eq!(
            s["effectivity_index"].number(),
            s["eta_dwr"].number() / change
        );
        let check = &doc["checks"].array()[0];
        assert_eq!(check["value"].number(), bound);
        assert_eq!(check["margin"].number(), 1e-2 - bound);
    }
    // On the slow ramp only the indicator sum fits this tighter tolerance.
    let doc = case.audit("slow.sp", "1.1e-6", 5);
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains("did not meet tolerance"));
    assert!(doc["checks"].array().is_empty());
}

#[test]
fn settled_rc_passes_with_a_roundoff_bound() {
    let case = Case::new();
    // At 60 ns the 1 V replay gave zero change, while the 1.2 V
    // replay had the opposite sign to the 1.6e-18 V correction.
    for (high, stop) in [(1., 40), (1., 60), (1.2, 60)] {
        let deck = format!(
            "Settled RC load
V1 in 0 PWL(0 0 1n {high})
R1 in out 1k
C1 out 0 1p
.tran 1n {stop}n
.end"
        );
        fs::write(case.0.join("settled.sp"), deck).unwrap();
        let audit = |n| {
            case.run(
                &[
                    "sim",
                    "--dwr-audit",
                    "settled.sp",
                    "--probe",
                    "v(out)",
                    "--dwr-tol",
                    "1m",
                    "--threads",
                    n,
                    "--json",
                ],
                0,
            )
        };
        let one = audit("1");
        assert_eq!(one, audit("4"));
        assert_eq!(one, audit("8"));
        let doc = json::parse(&one);
        assert_eq!(doc["status"].string(), "PASS");
        let s = &doc["summary"];
        let refined = s["refined_goal"].number();
        let reference = s["reference_goal"].number();
        let floor = 64. * f64::EPSILON * reference.abs().max(refined.abs()).max(1.);
        let change = reference - refined;
        assert!((refined - high).abs() <= floor);
        assert!(change.abs() <= floor);
        assert!(s["eta_dwr"].number().abs() <= floor);
        assert!(matches!(s["effectivity_index"], Json::Null));
        assert!(matches!(s["bound_ratio"], Json::Null));
        let bound = s["certified_bound"].number();
        assert!((floor..=1e-3).contains(&bound));
        let check = &doc["checks"].array()[0];
        assert_eq!(check["value"].number(), bound);
        assert_eq!(check["margin"].number(), 1e-3 - bound);
    }
}

fn ring(step: u32, stop: f64) -> String {
    format!(
        "Ring
V1 in 0 PWL(0 0 10p 1)
R1 in x 1
L1 x out 10n
C1 out 0 1p
.tran {step}n {stop}n
.end"
    )
}

#[test]
fn underresolved_ring_with_positive_effectivity_still_withholds_the_certificate() {
    let case = Case::new();
    // The correction points the right way, but the replay moves by 9.31 mV
    // against only 6.55 uV of absolute indicators. Both fit the tolerance.
    fs::write(case.0.join("ring.sp"), ring(2, 20.9)).unwrap();
    let doc = case.audit("ring.sp", "1e-2", 5);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains("inconsistent with the estimated bound"));
    assert!(doc["checks"].array().is_empty());
    assert!(matches!(&doc["summary"], Json::Object(fields) if fields.is_empty()));
}

#[test]
fn underresolved_ring_is_inconclusive_even_when_fixed_replays_agree() {
    let case = Case::new();
    // At 10 rad/ns the fixed pilot and quarter-step replay both damp
    // the ring to 1 V. The two stops gave opposite effectivity signs.
    let a = 0.05_f64;
    let w = (100. - a * a).sqrt();
    let primitive = |t: f64| {
        let (sin, cos) = (w * t).sin_cos();
        (-a * t).exp() * ((w - a * a / w) * sin - 2. * a * cos) / 100.
    };
    for (step, stop) in [(10, 24.3889518), (2, 20.612627)] {
        // Average the exact unit step response over the 10 ps ramp.
        let truth = 1. - (primitive(stop) - primitive(stop - 0.01)) / 0.01;
        assert!((truth - 0.89650).abs() < 1e-6);
        fs::write(case.0.join("ring.sp"), ring(step, stop)).unwrap();
        for (command, mode) in [("sim", "--dwr-audit"), ("check", "--dwr")] {
            let audit = |n| {
                case.run(
                    &[
                        command,
                        mode,
                        "ring.sp",
                        "--probe",
                        "v(out)",
                        "--dwr-tol",
                        "1m",
                        "--threads",
                        n,
                        "--json",
                    ],
                    5,
                )
            };
            let one = audit("1");
            assert_eq!(one, audit("4"));
            assert_eq!(one, audit("8"));
            let doc = json::parse(&one);
            assert_eq!(doc["status"].string(), "INCONCLUSIVE");
            assert!(doc["checks"].array().is_empty());
            assert!(!one.contains("certified_bound") && !one.contains("refined_goal"));
            let message = doc["diagnostics"].array()[0]["message"].string();
            let correction: f64 = message
                .strip_prefix("DWR replay difference ")
                .and_then(|s| s.split_once(' '))
                .and_then(|(v, _)| v.parse().ok())
                .unwrap_or_else(|| panic!("{one}"));
            assert!((1. + correction - truth).abs() < 1e-4, "{message}");
        }
        // Even when the 104 mV correction fits the user's tolerance,
        // the positive adjoint correction points the wrong way.
        let out = case.run(
            &[
                "sim",
                "--dwr-audit",
                "ring.sp",
                "--probe",
                "v(out)",
                "--dwr-tol",
                "0.2",
                "--json",
            ],
            5,
        );
        assert!(
            out.contains("effectivity") && !out.contains("certified_bound"),
            "{out}"
        );
    }
}

#[test]
fn invalid_or_uncertified_goals_withhold_the_certificate() {
    let case = Case::new();
    let reject = |deck, args: &[&str], code, reason: &str| {
        let argv = [&["check", "--dwr", "--netlist", deck, "--json"][..], args].concat();
        let out = case.run(&argv, code);
        let doc = json::parse(&out);
        assert_eq!(doc["exit_code"].number(), f64::from(code));
        assert_eq!(
            doc["status"].string(),
            if code == 5 { "INCONCLUSIVE" } else { "ERROR" }
        );
        assert!(doc["checks"].array().is_empty());
        assert!(
            doc["diagnostics"].array()[0]["message"]
                .string()
                .contains(reason),
            "{out}"
        );
        assert!(!out.contains("refined_goal") && !out.contains("certified_bound"));
    };
    for tol in ["0", "-1", "NaN", "inf"] {
        reject(
            "detector.sp",
            &["--probe", "v(out)", "--dwr-tol", tol],
            2,
            "--dwr-tol",
        );
    }
    reject("detector.sp", &["--dwr-tol", "1m"], 2, "--probe");
    reject("detector.sp", &["--probe", "v(out)"], 2, "--dwr-tol");
    reject(
        "detector.sp",
        &["--probe", "v(missing)", "--dwr-tol", "1m"],
        3,
        "missing",
    );
    reject(
        "detector.sp",
        &["--probe", "i(Vin)", "--dwr-tol", "1m"],
        2,
        "voltage",
    );
    let limited = |n| {
        [
            "--probe",
            "v(out)",
            "--dwr-tol",
            "1e-30",
            "--dwr-max-rounds",
            n,
        ]
    };
    reject("detector.sp", &limited("0"), 2, "--dwr-max-rounds");
    reject(
        "detector.sp",
        &limited("2"),
        5,
        "budget exhausted after 2 rounds",
    );
    // On the coarse detector mesh the absolute indicators just meet 96 mV,
    // but the finer forward solve disagrees by more than that.
    reject(
        "detector.sp",
        &[
            "--probe",
            "v(out)",
            "--dwr-tol",
            "0.096",
            "--dwr-max-rounds",
            "1",
        ],
        5,
        "replay difference",
    );
    fs::write(
        case.0.join("jump.sp"),
        "Jump\nVin in 0 PWL(0 0 0.5n 0 0.5n 1 1n 1)\nR1 in out 1k\nC1 out 0 1p\n.tran 0.2n 1n\n.end\n",
    )
    .unwrap();
    reject(
        "jump.sp",
        &["--probe", "v(out)", "--dwr-tol", "1"],
        5,
        "uncertified DWR path",
    );
    for (card, reason) in [(".op", ".tran"), (".tran 1n 64n uic", "DC bias")] {
        fs::write(
            case.0.join("bad.sp"),
            DETECTOR.replace(".tran 1n 64n", card),
        )
        .unwrap();
        reject(
            "bad.sp",
            &["--probe", "v(out)", "--dwr-tol", "1m"],
            3,
            reason,
        );
    }
}

#[test]
fn differential_dc_goal_needs_only_the_pilot_and_has_no_effectivity() {
    let case = Case::new();
    fs::write(
        case.0.join("dc.sp"),
        "DC\nV1 hi 0 1.5\nV2 lo 0 0.5\n.tran 3n 9n 0 2n\n.end\n",
    )
    .unwrap();
    let args = |tol| {
        [
            "sim",
            "dc.sp",
            "--dwr-audit",
            "--probe",
            "v(hi,lo)",
            "--dwr-tol",
            tol,
            "--dwr-max-rounds",
            "1",
        ]
    };
    let result = case.run(&[&args("1e-8")[..], &["--json"]].concat(), 0);
    let doc = json::parse(&result);
    let s = &doc["summary"];
    assert_eq!(s["coarse_goal"].number(), 1.);
    assert_eq!(s["refined_goal"].number(), 1.);
    assert_eq!(s["coarse_steps"].number(), 5.);
    assert_eq!(s["rounds"].number(), 1.);
    assert!(matches!(s["effectivity_index"], Json::Null));
    assert!(case.run(&args("1e-8"), 0).contains("eta_dwr="));

    let out = case.run(&[&args("1e-16")[..], &["--json"]].concat(), 5);
    assert!(out.contains("round-off floor") && !out.contains("certified_bound"));
}
