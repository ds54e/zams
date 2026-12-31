//! Perturb physical SPICE cards and re-solve through the ordinary dc/ac CLI.
//! Neither reference path invokes the incremental or PEX adjoint.
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, path::PathBuf, process::Command};

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        Self(test_dir::create("delta adjoint"))
    }

    fn deck(&self, name: &str, body: &str) {
        fs::write(self.0.join(name), body).unwrap();
    }

    fn run(&self, args: &[&str], exit: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(exit), "{args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }

    fn ranked(&self, flags: &[&str]) -> Json {
        let run = |n| {
            self.run(
                &[&["delta"][..], flags, &["--threads", n, "--json"]].concat(),
                0,
            )
        };
        let serial = run("1");
        assert_eq!(serial, run("4"));
        assert_eq!(serial, run("8"));
        let doc = json::parse(&serial);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["command"].string(), "delta");
        assert_eq!(doc["status"].string(), "COMPLETED");
        assert!(doc["diagnostics"].array().is_empty());
        let s = &doc["summary"];
        assert_eq!(s["adjoint_sha256"].string().len(), 64);
        let rows = doc["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len(), 1);
        assert_eq!(
            rows[0].array().last().unwrap().number(),
            s["value"].number()
        );
        let mut previous = f64::INFINITY;
        for row in s["elements"].array() {
            let impact = row["impact"].number();
            assert_eq!(
                impact,
                row["sensitivity"].number() * row["nominal"].number()
            );
            assert!(impact.abs() <= previous);
            previous = impact.abs();
        }
        doc
    }

    // Real, imaginary, dB, local phase (rad), DC voltage or AC magnitude.
    fn cold(&self, body: &str, probe: &str, freq: Option<&str>) -> [f64; 5] {
        self.deck("cold.sp", body);
        let mut args = vec![
            if freq.is_some() { "ac" } else { "dc" },
            "cold.sp",
            "--probe",
            probe,
            "--json",
        ];
        if let Some(hz) = freq {
            args.extend(["--start", hz]);
        }
        let doc = json::parse(&self.run(&args, 0));
        let row = &doc["runs"].array()[0]["table"]["rows"].array()[0];
        let (re, im, value) = if freq.is_some() {
            (row.at(1), row.at(2), row.at(3))
        } else {
            (row.at(0), 0., row.at(0))
        };
        [re, im, 20. * value.abs().log10(), im.atan2(re), value]
    }

    fn compare(
        &self,
        summary: &Json,
        deck: &str,
        probe: &str,
        freq: Option<&str>,
        parameters: &[(&str, f64)],
        tolerance: f64,
    ) {
        let reference = self.cold(deck, probe, freq);
        for (result, expected) in [
            (summary["transfer"]["re"].number(), reference[0]),
            (summary["transfer"]["im"].number(), reference[1]),
            (summary["value"].number(), reference[4]),
        ] {
            assert!((result - expected).abs() < 1e-10, "{result} vs {expected}");
        }
        let rows = summary["elements"].array();
        assert_eq!(rows.len(), parameters.len());
        let mut peak = 0_f64;
        for &(name, nominal) in parameters {
            let row = rows
                .iter()
                .find(|r| r["name"].string().eq_ignore_ascii_case(name))
                .unwrap();
            assert!((row["nominal"].number() / nominal - 1.).abs() < 1e-14);
            let h = nominal * 1e-5;
            let line = deck
                .lines()
                .find(|s| s.split_whitespace().next() == Some(name))
                .unwrap();
            let (pins, _) = line.rsplit_once(' ').unwrap();
            let perturb = |p: f64| {
                let body = deck.replace(line, &format!("{pins} {p:e}"));
                self.cold(&body, probe, freq)
            };
            let lo = perturb(nominal - h);
            let hi = perturb(nominal + h);
            for (i, key) in ["d_re", "d_im", "d_db", "d_phase_rad", "sensitivity"]
                .iter()
                .enumerate()
            {
                if summary["mode"].string() == "pex_adjoint" && i != 4 {
                    continue;
                }
                let fd = (hi[i] - lo[i]) / (2. * h);
                let actual = row[key].number();
                if fd == 0. {
                    assert_eq!(actual, 0., "{name} {key}");
                } else {
                    let relative = ((actual - fd) / fd).abs();
                    assert!(
                        relative <= tolerance,
                        "{name} {key} {actual:e} vs FD {fd:e}, relative {relative:e}"
                    );
                    peak = peak.max(relative);
                }
            }
        }
        println!(
            "{} {freq:?} {probe}, {} elements, max relative FD error {peak:e}",
            summary["mode"].string(),
            rows.len()
        );
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const RLC: &str = "RLC with two drives and signed transconductance
Vin in 0 DC 1.2 AC 1 11
E1 pin 0 in 0 1.1
R1 pin x 145
L1 x a 310n
C1 a 0 25p
R2 a out 330
C2 out 0 12p
R3 out 0 900
Iref 0 a 250u AC 0.4m 27
G1 out 0 a 0 0.7m
.end
";

#[test]
fn mandatory_assertions_bind_both_eco_inputs_and_the_extracted_deck() {
    let c = Case::new();
    let divider = "Asserted divider
V1 a 0 DC 1 AC 1
R1 a b 1k
R2 b 0 1k
.tran 1n 5n
.assert v(b) max=0.25
.end";
    c.deck("bad.sp", divider);
    c.deck("ok.sp", &divider.replace("0.25", "0.75"));
    let check = |flags: &[&str], exit| {
        let run = |n| {
            c.run(
                &[
                    &["delta"][..],
                    flags,
                    &["--probe", "v(b)", "--threads", n, "--json"],
                ]
                .concat(),
                exit,
            )
        };
        let serial = run("1");
        assert_eq!(serial, run("4"));
        assert_eq!(serial, run("8"));
        let doc = json::parse(&serial);
        let verdict = if exit == 1 { "FAIL" } else { "PASS" };
        assert_eq!(doc["status"].string(), verdict);
        assert!(doc["checks"].array().iter().any(|m| {
            m["kind"].string() == "assert"
                && m["status"].string() == verdict
                && matches!(m["binding"], Json::True)
        }));
    };
    for (base, edit, exit) in [
        ("bad.sp", "bad.sp", 1),
        ("bad.sp", "ok.sp", 1),
        ("ok.sp", "bad.sp", 1),
        ("ok.sp", "ok.sp", 0),
    ] {
        check(&[base, edit, "--sens"], exit);
    }
    for (deck, exit) in [("bad.sp", 1), ("ok.sp", 0)] {
        check(
            &[deck, "--pex-sens", "--freq", "1meg", "--pex-tag", "R1,b,M1"],
            exit,
        );
    }
}

#[test]
fn dc_short_preserves_voltage_and_resistance_sensitivity() {
    let c = Case::new();
    for short in ["L1 a c 1n", "V1 a c 0"] {
        let deck = format!("DC short\nI1 a 0 2m\nR1 a 0 3k\n{short}\nR3 c 0 900\n.end");
        c.deck("short.sp", &deck);
        let doc = c.ranked(&["short.sp", "short.sp", "--sens", "--probe", "v(c)"]);
        let s = &doc["summary"];
        // The two resistors are parallel at DC. Differentiate -I (R1 || R3).
        assert!((s["value"].number() + 18. / 13.).abs() < 1e-12);
        let r3 = s["elements"]
            .array()
            .iter()
            .find(|r| r["name"].string() == "r3")
            .unwrap();
        assert!((r3["sensitivity"].number() + 0.2 / 169.).abs() < 1e-15);
        for key in ["forward_residual", "adjoint_residual"] {
            assert!(s[key].number() <= 1e-13);
        }
    }
}

#[test]
fn edited_rlc_phasor_and_dc_match_cold_central_differences() {
    let c = Case::new();
    let base = RLC
        .replace("in 0 1.1", "in 0 1.0")
        .replace("0.7m", "0.5m")
        .replace("145", "100")
        .replace("310n", "250n")
        .replace("12p", "7p")
        .replace("R2 a out 330\nC2 out 0 7p", "C2 out 0 7p\nR2 a out 330");
    c.deck("base.sp", &base);
    c.deck("edited.sp", RLC);
    let params = [
        ("E1", 1.1),
        ("R1", 145.),
        ("L1", 310e-9),
        ("C1", 25e-12),
        ("R2", 330.),
        ("C2", 12e-12),
        ("R3", 900.),
        ("G1", 0.7e-3),
    ];
    for freq in [None, Some("30meg")] {
        let mut args = vec!["base.sp", "edited.sp", "--sens", "--probe", "v(out)"];
        if let Some(hz) = freq {
            args.extend(["--freq", hz]);
        }
        let doc = c.ranked(&args);
        let s = &doc["summary"];
        assert_eq!(s["mode"].string(), "woodbury_reuse");
        // L and C edits do not change the DC stamp.
        assert_eq!(
            s["woodbury_rank"].number(),
            if freq.is_some() { 5. } else { 3. }
        );
        assert!(matches!(s["fallback_reason"], Json::Null));
        assert_eq!(s["new_factorizations"].number(), 0.);
        for key in ["forward_residual", "adjoint_residual"] {
            assert!(s[key].number() <= 1e-13);
        }
        c.compare(s, RLC, "v(out)", freq, &params, 1e-4);
    }
}

const MESH: &str = "MOS driver with extracted signal, aggressor and coupling
Vdd vdd 0 1.8
Vin in 0 DC 0.74 AC 1
Vag ag 0 DC 0 AC 0.3 60
.model NM NMOS level=1 kp=140u vto=0.43 lambda=0.1
M1 out:0 in 0 0 NM w=15u l=1u
Rbias vdd out:2 4k
Rw1 out:0 out:1 175
Rw2 out:1 out:2 300
Rg ag ag:1 240
Cg1 out:1 0 0.7p
Cg2 out:2 0 1.5p
Cag ag:1 0 2.2p
Cc1 out:2 ag:1 0.3p
Cc2 out:1 ag:1 0.9p
.end
";

#[test]
fn issue_1994_mos1_gate_and_junction_charges_match_cold_ac_sensitivities() {
    let c = Case::new();
    for caps in ["tox=4n", "cbd=5f", "tox=4n cbd=5f cbs=4f cjsw=1n"] {
        let deck = format!(
            "MOS1 driver with extracted wire
.model n nmos level=1 vto=0.45 kp=200u lambda=0.05 {caps}
Vdd vdd 0 1.8
Vin in 0 DC 0.9 AC 1
Rl vdd x 3k
M1 x in 0 0 n w=4u l=0.18u pd=2u ps=2u
R1 x x:1 100
C1 x:1 0 20f
.end"
        );
        c.deck("driver.sp", &deck);
        let doc = c.ranked(&[
            "driver.sp",
            "--pex-sens",
            "--probe",
            "v(x:1)",
            "--freq",
            "1g",
        ]);
        c.compare(
            &doc["summary"],
            &deck,
            "v(x:1)",
            Some("1g"),
            &[("Rl", 3e3), ("R1", 100.), ("C1", 20e-15)],
            1e-3,
        );
    }
}

#[test]
fn nonlinear_pex_mesh_matches_cold_bias_and_ac_and_conserves_budgets() {
    let c = Case::new();
    c.deck("mesh.sp", MESH);
    let mut args = vec![
        "--pex-sens",
        "mesh.sp",
        "--probe",
        "v(out:2)",
        "--freq",
        "100meg",
    ];
    for annotation in [
        "Rw1,Out,M1",
        "Rw2,Out,M2",
        "Rg,Ag,M1",
        "Cg1,Out,M1",
        "Cg2,Out,M2",
        "Cag,Ag,M2",
        "Cc1,Out,M2,Ag",
        "Cc2,Out,M1,Ag",
    ] {
        args.extend(["--pex-tag", annotation]);
    }
    let doc = c.ranked(&args);
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "pex_adjoint");
    assert_eq!(s["work"]["dc_transposes"].number(), 2.);
    assert_eq!(s["work"]["complex_transposes"].number(), 1.);
    assert_eq!(s["work"]["ac_forward_solves"].number(), 1.);
    c.compare(
        s,
        MESH,
        "v(out:2)",
        Some("100meg"),
        &[
            ("Rw1", 175.),
            ("Rw2", 300.),
            ("Rg", 240.),
            ("Cg1", 0.7e-12),
            ("Cg2", 1.5e-12),
            ("Cag", 2.2e-12),
            ("Cc1", 0.3e-12),
            ("Cc2", 0.9e-12),
        ],
        1e-3,
    );
    let elements = s["elements"].array();
    let nets = s["nets"].array();
    assert_eq!(nets.len(), 2);
    assert_eq!(s["layers"].array().len(), 2);
    assert!((s["total"]["fraction"].number() - 1.).abs() < 1e-14);
    for net in nets {
        let members = elements
            .iter()
            .filter(|e| e["net"].string() == net["net"].string());
        let sum: f64 = members.clone().map(|e| e["impact"].number()).sum();
        assert_eq!(net["total"]["count"].number(), members.count() as f64);
        assert!((net["total"]["impact"].number() - sum).abs() < 1e-14);
    }
    let pairs = s["coupling_pairs"].array();
    assert_eq!(pairs.len(), 1);
    let pair = &pairs[0];
    assert_eq!(pair["victim_net"].string(), "Out");
    assert_eq!(pair["aggressor_net"].string(), "Ag");
    assert_eq!(pair["total"]["count"].number(), 2.);
    let coupled: f64 = elements
        .iter()
        .filter(|e| e["kind"].string() == "coupling_c")
        .map(|e| e["impact"].number())
        .sum();
    assert!((pair["total"]["impact"].number() - coupled).abs() < 1e-14);
}

#[test]
fn current_only_drive_keeps_dc_sign_and_small_ac_terms_between_cancelling_sources() {
    let c = Case::new();
    let body = "Three drives
Ia 0 p DC 0 AC 1e16
Ib 0 p DC -0.5 AC 1
Ic 0 p DC 0 AC 1e16 180
R1 p 0 2
.end
";
    c.deck("a.sp", &body.replace("R1 p 0 2", "R1 p 0 1"));
    c.deck("b.sp", body);
    for (freq, value) in [(None, -1.), (Some("1kHz"), 2.)] {
        let mut args = vec!["a.sp", "b.sp", "--sens", "--probe", "v(p)"];
        if let Some(hz) = freq {
            args.extend(["--freq", hz]);
        }
        let doc = c.ranked(&args);
        let s = &doc["summary"];
        assert_eq!(s["value"].number(), value);
        assert_eq!(s["elements"].array()[0]["sensitivity"].number(), value / 2.);
    }
}

#[test]
fn rank_limit_falls_back_and_keeps_parallel_branches_distinct() {
    let c = Case::new();
    let mut deck = String::from("Parallel bank\nV1 in 0 1\nRload out 0 1k\n");
    for i in 0..96 {
        deck.push_str(&format!("Rw{i} in out 96k\n"));
    }
    c.deck("base.sp", &deck);
    c.deck("edit.sp", &deck.replace("96k", "192k"));
    let args = ["--sens", "base.sp", "--probe", "v(out,in)", "edit.sp"];
    let doc = c.ranked(&args);
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "cold_fallback");
    assert_eq!(s["woodbury_rank"].number(), 96.);
    assert_eq!(s["new_factorizations"].number(), 1.);
    assert_eq!(s["fallback_reason"].string(), "rank_exceeded");
    assert_eq!(s["elements"].array().len(), 97);
    assert!((s["value"].number() + 2. / 3.).abs() < 1e-13);
    let plain = c.run(&[&["delta"][..], &args].concat(), 0);
    assert!(plain.contains("woodbury_rank=96 fallback_reason=rank_exceeded"));
    assert!(plain.contains("d_phase_rad="));
}

#[test]
fn inline_rc_includes_parallel_coupling_and_resolves_ground_on_either_pin() {
    let c = Case::new();
    let mut deck = MESH.replace("Cg1 out:1 0", "Cg1 0 out:1");
    let mut caps = String::new();
    for i in 0..192 {
        caps.push_str(&format!("Cside{i} out:1 ag:1 0.1f\n"));
    }
    deck = deck.replace(".end", &caps);
    c.deck("mesh.sp", &deck);
    let args = [
        "mesh.sp",
        "--pex-sens",
        "--probe",
        "v(out:2)",
        "--freq",
        "1e8",
    ];
    let doc = c.ranked(&args);
    let s = &doc["summary"];
    assert_eq!(s["elements"].array().len(), 201);
    assert_eq!(s["coupling_pairs"].array().len(), 1);
    let pair = &s["coupling_pairs"].array()[0];
    assert_eq!(pair["victim_net"].string(), "out");
    assert_eq!(pair["aggressor_net"].string(), "ag");
    assert_eq!(pair["total"]["count"].number(), 194.);
    let signal = s["nets"]
        .array()
        .iter()
        .find(|r| r["net"].string() == "out")
        .unwrap();
    assert_eq!(signal["ground_c"]["count"].number(), 2.);
    assert_eq!(signal["wire_r"]["count"].number(), 2.);
    let cold = c.cold(&deck, "v(out:2)", Some("1e8"));
    assert!((s["value"].number() - cold[4]).abs() < 1e-10);
    let plain = c.run(&[&["delta"][..], &args].concat(), 0);
    assert!(plain.contains("victim_net=out aggressor_net=ag count=194"));
}

#[test]
fn hierarchy_and_include_resolve_before_eco_matching() {
    let c = Case::new();
    c.deck(
        "divider.inc",
        ".subckt div p q top=1k\nRhi p q {top}\nRlo q 0 1k\n.ends\n",
    );
    let deck = "Parametric divider\n.include divider.inc\nVin in 0 2\nX1 in out div top=1k\n.end\n";
    c.deck("a.sp", deck);
    c.deck("b.sp", &deck.replace("top=1k", "top=3k"));
    let doc = c.ranked(&["a.sp", "b.sp", "--sens", "--probe", "V(OUT)"]);
    let s = &doc["summary"];
    assert_eq!(s["woodbury_rank"].number(), 1.);
    assert!((s["value"].number() - 0.5).abs() < 1e-14);
    let top = s["elements"]
        .array()
        .iter()
        .find(|e| e["name"].string() == "x1.rhi")
        .unwrap();
    assert!((top["sensitivity"].number() + 0.000125).abs() < 1e-15);
}

#[test]
fn reject_invalid_controls_probes_topology_drives_and_tags() {
    let c = Case::new();
    c.deck("a", RLC);
    c.deck("b", MESH);
    c.deck("moved", &RLC.replace("R2 a out", "R2 in out"));
    c.deck("drive", &RLC.replace("AC 1 11", "AC 2 11"));
    c.deck("noac", "DC only\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n");
    let fail = |args: &[&str], exit| {
        let doc = json::parse(&c.run(&[&["delta"][..], args, &["--json"]].concat(), exit));
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(doc["runs"].array().is_empty());
        assert!(!doc["diagnostics"].array().is_empty());
    };
    let eco = ["a", "a", "--sens", "--probe", "v(out)"];
    let pex = ["--pex-sens", "b", "--freq", "100meg", "--probe", "v(out:1)"];
    for invalid in [
        &["--freq"][..],
        &["--freq", "-1"],
        &["--freq", "nan"],
        &["--freq", "5garbage"],
        &["--freq", "0"],
        &["--freq", "1meg", "--freq", "2meg"],
        &["--threads", "0"],
        &["--threads", "257"],
        &["--probe", "v(in)"],
        &["--pex-sens"],
        &["--sens"],
        &["--unknown"],
        &["--pex-tag", "R1,Out,M1"],
    ] {
        fail(&[&eco[..], invalid].concat(), 2);
    }
    fail(&eco[..3], 2);
    fail(&pex[..4], 2);
    fail(&["--pex-sens", "b", "--probe", "v(out:1)"], 2);
    fail(&["--sens", "a", "a", "--probe", "i(Vin)"], 2);
    fail(&[&pex[..], &["a"]].concat(), 2);
    fail(&[&pex[..], &["--pex-tag", "Cc1,Out"]].concat(), 2);
    fail(
        &[
            &pex[..],
            &["--pex-tag", "Rw1,x,M1", "--pex-tag", "rw1,y,M2"],
        ]
        .concat(),
        2,
    );
    for other in ["moved", "drive", "b"] {
        fail(&["a", other, "--sens", "--probe", "v(out)"], 3);
    }
    for probe in ["v(nope)", "v(out,nope)", "v(out,out)"] {
        fail(&[&eco[..4], &[probe]].concat(), 3);
    }
    fail(&[&pex[..5], &["v(missing)"]].concat(), 3);
    fail(
        &["--pex-sens", "noac", "--freq", "1k", "--probe", "v(out)"],
        3,
    );
    for spec in [
        "Rbad,x,M1",
        "Vin,x,M1",
        "Cc1,out,M1",
        "Cc1,out,M1,out",
        "Rw1,out,M1,ag",
    ] {
        fail(&[&pex[..], &["--pex-tag", spec]].concat(), 3);
    }
}
