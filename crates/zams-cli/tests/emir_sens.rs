//! Central differences use the ordinary EM/IR report, with no adjoint flags.
#[path = "support/variation.rs"]
mod support;
use std::fs;
use support::{
    json::{parse, Json},
    Fixture,
};

const GRID: &[&str] = &[
    "emir",
    "test.sp",
    "--spef",
    "grid.spef",
    "--pad",
    "pad",
    "--limits",
    "metal.toml",
];
const R: [f64; 3] = [4., 6., 5.];
const RTH: f64 = 128.;
const HEAT: &[&str] = &["--solver", "amg", "--self-heating", "--tcr", "0.04"];
const DIRECT: &str = "Parallel feeds with a moving pad and reversed third wire
Vdd src 0 1
Rpad src pad 0.3
Iload load 0 pwl(0 60m 10n 120m)
Rtap tap 0 60
Cload load 0 1n
.option method=trbdf2
.tran 0.1n 10n
.end
";

fn extraction(f: &Fixture, [a, b, c]: [f64; 3]) {
    fs::write(
        f.0.join("grid.spef"),
        format!(
            "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET pad 0
*RES
1 pad tap {a} W=2u L=40u layer=M1
2 tap load {b} W=1u L=30u layer=M1
3 load pad {c} W=3u L=50u layer=M1
*END
"
        ),
    )
    .unwrap();
}

fn fixture(deck: &str) -> Fixture {
    let f = Fixture::new(deck);
    extraction(&f, R);
    fs::write(
        f.0.join("metal.toml"),
        "[M1]\navg=\"200 mA/um\"\nrms=\"220 mA/um\"\npeak=\"250 mA/um\"\n",
    )
    .unwrap();
    f
}

fn result(f: &Fixture, extra: &[&str], threads: &str, code: i32) -> String {
    f.run(
        &[GRID, extra, &["--threads", threads, "--json"]].concat(),
        code,
    )
}

fn adjoint(f: &Fixture, extra: &[&str], code: i32) -> Json {
    let options = [extra, &["--sens"]].concat();
    let one = result(f, &options, "1", code);
    assert_eq!(one, result(f, &options, "4", code));
    let report = parse(&one);
    let s = &report["summary"]["sensitivities"];
    assert_eq!(s["method"].string(), "adjoint");
    let readouts = if extra.contains(&"--self-heating") {
        3.
    } else {
        2.
    };
    assert_eq!(
        s["transpose_solves"].number(),
        readouts * s["reverse_stages"].number()
    );
    report
}

fn close(got: f64, expected: f64) {
    let relative = ((got - expected) / expected).abs();
    assert!(
        relative <= 1e-4,
        "{got:e} vs {expected:e}, relative error {relative:e}"
    );
}

fn row(metric: &Json, i: usize) -> &Json {
    let rows = metric["wires"].array();
    assert_eq!(rows.len(), R.len());
    let row = rows
        .iter()
        .find(|r| r["segment_index"].number() == i as f64)
        .unwrap();
    assert_eq!(row["segment_id"].string(), (i + 1).to_string());
    assert_eq!(row["r_ohm"].number(), R[i]);
    row
}

fn perturb(f: &Fixture, i: usize, delta: f64) {
    let mut r = R;
    r[i] += delta;
    extraction(f, r);
}

#[test]
fn emir_sens_power_grid_central_fd_and_worker_bits() {
    certify_power_grid(DIRECT);
}

#[test]
fn emir_sens_interior_peak_central_fd_and_worker_bits() {
    // The load capacitor delays the peak past the source maximum at 2.5 ns.
    let sine = DIRECT.replace("pwl(0 60m 10n 120m)", "sin(75m 45m 100meg)");
    let time = certify_power_grid(&sine);
    assert!((4e-9..4.2e-9).contains(&time));
}

fn certify_power_grid(deck: &str) -> f64 {
    let f = fixture(deck);
    let original = f.bytes("grid.spef");
    let doc = adjoint(&f, &[], 0);
    let s = &doc["summary"]["sensitivities"];
    let (ir, em) = (&s["ir_drop"], &s["em"]);
    assert_eq!(ir["node"].string(), "load");
    assert_eq!(em["segment_id"].string(), "3");
    assert!(em["i_seg_a"].number() < 0.);
    assert!(s["reverse_stages"].number() > 2.);
    assert_eq!(f.bytes("grid.spef"), original);
    let forward = || {
        let json = result(&f, &[], "1", 0);
        assert!(!json.contains("sensitivities"));
        let doc = parse(&json);
        let segments = doc["summary"]["segments"].array();
        let max = |key: &str| segments.iter().map(|r| r[key].number()).fold(0., f64::max);
        (max("v_drop_v"), max("i_peak_a"))
    };
    assert_eq!(forward(), (ir["peak_v"].number(), em["peak_a"].number()));
    let mut impacts = Vec::new();
    for (i, r) in R.into_iter().enumerate() {
        let h = r * 1e-4;
        let [plus, minus] = [h, -h].map(|d| {
            perturb(&f, i, d);
            forward()
        });
        let dv = (plus.0 - minus.0) / (2. * h);
        let di = (plus.1 - minus.1) / (2. * h);
        close(row(ir, i)["d_ir_drop_v_per_ohm"].number(), dv);
        close(row(ir, i)["fractional_impact"].number(), dv * r);
        close(
            row(ir, i)["d_ir_drop_v_per_m"].number(),
            -dv * r / [2e-6, 1e-6, 3e-6][i],
        );
        close(row(em, i)["d_i_peak_a_per_ohm"].number(), di);
        close(row(em, i)["d_i_seg_a_per_ohm"].number(), -di);
        impacts.push((i, (dv * r).abs()));
    }
    impacts.sort_by(|a, b| b.1.total_cmp(&a.1));
    for (entry, (i, _)) in ir["wires"].array().iter().zip(impacts) {
        assert_eq!(entry["segment_index"].number(), i as f64);
    }
    assert_eq!(ir["wires"].array()[0]["segment_id"].string(), "3");
    ir["time_s"].number()
}

#[test]
fn emir_sens_self_heating_central_fd_and_worker_bits() {
    // At short times the full-window steady value wins. A slow ramp makes
    // the backward Euler peak hotter and exercises its history pullback.
    for (load, tran, basis) in [
        ("120m", "1n 10n", "steady"),
        ("pwl(0 10m 2u 120m)", "100n 2u", "transient"),
    ] {
        let f = fixture(&format!(
            "Rail-relative grid
Rpad pad 0 0.3
Iload load 0 {load}
Itap tap 0 10m
.tran {tran}
.end
"
        ));
        let doc = adjoint(&f, &[HEAT, &["--rth-ambient", "128"]].concat(), 0);
        let t = &doc["summary"]["sensitivities"]["temperature"];
        assert_eq!(t["basis"].string(), basis);
        assert_eq!(t["segment_id"].string(), "3");
        let forward = |rth: f64| {
            let value = rth.to_string();
            let args = [HEAT, &["--rth-ambient", &value]].concat();
            let report = parse(&result(&f, &args, "1", 0));
            let h = &report["summary"]["self_heating"];
            h["max_delta_t_k"]
                .number()
                .max(h["peak_transient_delta_t_k"].number())
        };
        close(t["peak_delta_t_k"].number(), forward(RTH));
        let h = RTH * 1e-4;
        let drth = (forward(RTH + h) - forward(RTH - h)) / (2. * h);
        close(t["d_t_max_d_rth_w"].number(), drth);
        let shunts = t["thermal_resistances"].array();
        assert_eq!(shunts.len(), R.len());
        assert_eq!(shunts[0]["segment_id"].string(), "3");
        close(shunts[0]["fractional_impact"].number(), RTH * drth);
        for shunt in &shunts[1..] {
            assert_eq!(shunt["d_t_max_d_rth_w"].number(), 0.);
        }
        let mut largest = (0, 0.);
        for (i, r) in R.into_iter().enumerate() {
            let h = r * 1e-4;
            let [plus, minus] = [h, -h].map(|d| {
                perturb(&f, i, d);
                forward(RTH)
            });
            let dt = (plus - minus) / (2. * h);
            close(row(t, i)["d_t_max_k_per_ohm"].number(), dt);
            close(row(t, i)["fractional_impact"].number(), r * dt);
            if (r * dt).abs() > largest.1 {
                largest = (i, (r * dt).abs());
            }
        }
        assert_eq!(
            t["wires"].array()[0]["segment_index"].number(),
            largest.0 as f64
        );
    }
}

#[test]
fn emir_sens_dc_alias_and_human_ranking_preserve_inconclusive_checks() {
    let f = fixture("Supply\nVpad pad 0 1\nIload load 0 120m\nItap tap 0 10m\n.end\n");
    let doc = adjoint(&f, &["--self-heating"], 5);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    let s = &doc["summary"]["sensitivities"];
    assert_eq!(s["reverse_stages"].number(), 1.);
    let power = 5. * (1.24_f64 / 15.).powi(2);
    close(
        s["temperature"]["peak_delta_t_k"].number(),
        power * 100. / (1. - 0.0039 * power * 100.),
    );
    assert_eq!(
        result(&f, &["--thermal-sens"], "4", 5),
        result(&f, &["--self-heating", "--sens"], "1", 5)
    );
    let text = f.run(&[GRID, &["--thermal-sens"]].concat(), 5);
    for marker in [
        "Worst IR drop",
        "Peak wire current",
        "Peak temperature rise",
        "Rth",
        "1. pad/3",
    ] {
        assert!(text.contains(marker), "{text}");
    }
}

#[test]
fn emir_sens_parallel_dspf_ties_and_thermal_failures_keep_extraction_identity() {
    let f = fixture("Supply\nVpad pad 0 1\nIload load 0 20m\n.tran 1n 4n\n.end\n");
    fs::write(
        f.0.join("parallel.dspf"),
        "R9 pad load 2 W=2u layer=M1\nR2 load pad 2 W=1u layer=M1\n",
    )
    .unwrap();
    let text = f.run(
        &[
            "emir",
            "test.sp",
            "--dspf",
            "parallel.dspf",
            "--pad",
            "pad",
            "--limits",
            "metal.toml",
            "--thermal-sens",
            "--max-delta-t",
            "0.001",
            "--json",
        ],
        1,
    );
    let doc = parse(&text);
    assert_eq!(doc["status"].string(), "FAIL");
    let s = &doc["summary"]["sensitivities"];
    let ir = s["ir_drop"]["wires"].array();
    assert_eq!(ir[0]["segment_id"].string(), "R9");
    assert_eq!(ir[1]["segment_id"].string(), "R2");
    for r in ir {
        close(r["d_ir_drop_v_per_ohm"].number(), 0.005);
    }
    // Both arms carry 10 mA. The selected arm's explicit -I/R term
    // opposes redistribution from the other arm.
    assert_eq!(s["em"]["segment_id"].string(), "R9");
    for r in s["em"]["wires"].array() {
        let sign = if r["segment_id"].string() == "R9" {
            -1.
        } else {
            1.
        };
        close(r["d_i_seg_a_per_ohm"].number(), sign * 0.0025);
    }
    assert_eq!(s["temperature"]["segment_id"].string(), "R9");
    assert_eq!(doc["summary"]["self_heating"]["violators"].array().len(), 2);
}

#[test]
fn emir_sens_rejects_bad_options_and_unsupported_decks() {
    let f = fixture(DIRECT);
    for extra in [
        &["--sens", "--sens"][..],
        &["--thermal-sens", "--self-heating"],
        &["--sens", "--thermal-audit"],
        &["--sens", "--tcr", "0.1"],
        &["--thermal-sens", "--rth-ambient", "-1"],
        &["--sens", "--tc1", "0.1"],
        &["--sens", "--threads", "0"],
    ] {
        let doc = parse(&f.run(&[GRID, extra, &["--json"]].concat(), 2));
        assert_eq!(doc["status"].string(), "ERROR");
    }
    for body in [
        "D1 load 0 dm\n.model dm d",
        "L1 tap 0 1n",
        ".tran 1n 10n uic",
    ] {
        let deck = format!("Unsupported\nVpad pad 0 1\nIload load 0 1m\n{body}\n.end\n");
        fs::write(f.0.join("test.sp"), deck).unwrap();
        let text = result(&f, &["--sens"], "1", 3);
        assert!(!text.contains("sensitivities"));
        assert_eq!(parse(&text)["status"].string(), "ERROR");
    }
}

#[test]
fn certified_pdn_and_sensitivities_share_the_dc_operating_point() {
    let f = fixture("Supply\nVpad pad 0 1\nIload load 0 120m\nItap tap 0 10m\n.end\n");
    let direct = adjoint(&f, &["--pdn-solver", "direct", "--self-heating"], 5);
    for solver in ["amg", "ldlt"] {
        let report = adjoint(&f, &["--pdn-solver", solver, "--self-heating"], 5);
        let summary = &report["summary"];
        assert_eq!(summary["pdn_solver"].string(), solver);
        assert!(matches!(summary["certified"], Json::True));
        for (metric, key) in [
            ("ir_drop", "d_ir_drop_v_per_ohm"),
            ("em", "d_i_peak_a_per_ohm"),
            ("temperature", "d_t_max_k_per_ohm"),
        ] {
            for i in 0..R.len() {
                close(
                    row(&summary["sensitivities"][metric], i)[key].number(),
                    row(&direct["summary"]["sensitivities"][metric], i)[key].number(),
                );
            }
        }
    }
}
