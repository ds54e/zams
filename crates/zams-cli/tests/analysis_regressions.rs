use std::{fs, path::PathBuf, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        Self(test_dir::create("analysis"))
    }

    fn deck(&self, src: &str) {
        fs::write(self.0.join("case.sp"), src).unwrap();
    }

    // Numeric commands emit round-trip decimals. Compare every output byte,
    // including the signs of zeros and the order of the rows.
    fn run(&self, args: &[&str]) -> String {
        let mut reference = None;
        for threads in ["1", "4", "8"] {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.0)
                .args(args)
                .args(["--threads", threads])
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{args:?} {threads}T: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            let rows = String::from_utf8(out.stdout).unwrap();
            if let Some(expected) = &reference {
                assert_eq!(&rows, expected, "{args:?} {threads}T");
            } else {
                reference = Some(rows);
            }
        }
        reference.unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn alter_replaces_the_positional_controlled_source_gain() {
    let c = Case::new();
    for (card, edit, initial) in [
        ("E1 o 0 a 0 2", "e1 gain = 4", 2.),
        ("G1 0 o a 0 1m", "g1 gain = 2m", 1.),
        ("G1 0 o a 0 1m", "@g1[gain] = 2m", 1.),
        ("F1 0 o Vin 1", "f1 gain = 2", -1.),
        ("H1 o 0 Vin 1k", "h1 gain = 2k", -1.),
        ("G1 (0 o) (a 0) {1m * 1} m=3 td=0", "@g1[gain] = 2m", 3.),
        ("F1 0 o Vin m=2 {1 + 0}", "@f1[gain] = 2", -2.),
        ("H1 o 0 Vin {500 + 500}", "@h1[gain] = 2k", -1.),
    ] {
        c.deck(&format!("alter the gain\nVin a 0 1\nRin a 0 1k\n{card}\nRL o 0 1k\n.control\nop\nprint v(o)\nalter {edit}\nop\nprint v(o)\n.endc\n.end\n"));
        let rows = c.run(&["case.sp"]);
        let values: Vec<_> = rows
            .lines()
            .filter_map(|line| line.strip_prefix("v(o) = "))
            .map(|v| v.parse::<f64>().unwrap())
            .collect();
        assert_eq!(values, [initial, initial * 2.], "{card}");
    }
}

#[test]
fn only_transient_analyses_apply_deck_startup_options() {
    let c = Case::new();
    let spice = "bias and AC cards beside a transient with UIC
.param rr=agauss(1k,10,1)
V1 in 0 1 ac 1
R1 in out 1k
R2 out 0 {rr}
C1 out 0 1n ic=0
.op
.dc V1 0 1 0.5
.ac dec 1 1k 1k
.noise v(out) V1 dec 1 1k 1k
.tran 10n 1u uic
.end
";
    let spectre = "simulator lang=spectre
V1 (in 0) vsource dc=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=1k
sweep dc dev=V1 param=dc start=0 stop=1 step=0.5
run tran step=10n stop=1u skipdc=yes
";
    let compare = |src: &str, option: &str, args: &[&str]| {
        c.deck(src);
        let rows = c.run(args);
        c.deck(&src.replace(option, ""));
        assert_eq!(rows, c.run(args), "{args:?}");
        rows
    };
    for args in [
        &["op", "case.sp"][..],
        &["dc", "case.sp", "--probe", "v(out)"],
        &["ac", "case.sp", "--probe", "v(out)"],
        &["noise", "case.sp"],
        &["sens", "case.sp", "--probe", "v(out)"],
        &["mismatch", "dc", "case.sp", "--probe", "v(out)"],
    ] {
        compare(spice, " uic", args);
    }
    for analysis in ["op", "dc", "ac"] {
        compare(
            spice,
            " uic",
            &[
                "mc",
                "case.sp",
                "--analysis",
                analysis,
                "--probe",
                "v(out)",
                "--runs",
                "2",
            ],
        );
    }
    let rows = compare(
        spectre,
        " skipdc=yes",
        &["dc", "case.sp", "--probe", "v(out)"],
    );
    assert_eq!(rows.lines().last(), Some("1,0.5"));
    let invalid = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&c.0)
        .args(["dc", "case.sp", "--probe", "v(out)", "--uic"])
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("--uic"));
}

#[test]
fn nport_round_trips_a_measured_band_with_an_isolated_dc_anchor() {
    let c = Case::new();
    let ports = "P1 in 0 port=1 z0=50\nP2 out 0 port=2 z0=50\n.end\n";
    let filter = "3rd-order 2.4 GHz LC bandpass filter
L1 in a 10n
C1 a b 0.44p
R1 b m 0.5
C2 m 0 4.4p
L2 m c 1n
R2 c 0 0.05
L3 m d 10n
C3 d e 0.44p
R3 e out 0.5
";
    let cap = "100 pF series capacitor\nC1 in out 100p\n";
    let s21 = |freq: &str| {
        let rows = c.run(&[
            "sp",
            "--netlist",
            "case.sp",
            "--start",
            freq,
            "--stop",
            freq,
            "--points",
            "1",
            "--scale",
            "lin",
        ]);
        let mut fields = rows.lines().last().unwrap().split(',').skip(5);
        [(); 2].map(|_| fields.next().unwrap().parse::<f64>().unwrap())
    };
    for (circuit, start, stop, points, freq) in [
        (filter, "2g", "2.9g", "201", "2.4g"),
        (filter, "2g", "2.9g", "801", "2.4g"),
        (filter, "1.5g", "3.5g", "201", "2.4g"),
        (filter, "1g", "4g", "301", "2.4g"),
        (cap, "300meg", "6g", "201", "1g"),
    ] {
        c.deck(&format!("{circuit}{ports}"));
        let direct = s21(freq);
        c.run(&[
            "sp",
            "--netlist",
            "case.sp",
            "--start",
            start,
            "--stop",
            stop,
            "--points",
            points,
            "--scale",
            "lin",
            "--touchstone",
            "raw.s2p",
        ]);
        let raw = fs::read_to_string(c.0.join("raw.s2p")).unwrap();
        let mut file = String::new();
        for line in raw.lines() {
            file.push_str(line);
            file.push('\n');
            if line.starts_with('#') {
                file.push_str("0 1 0 0 0 0 0 1 0\n");
            }
        }
        fs::write(c.0.join("t.s2p"), file).unwrap();
        c.deck(&format!(
            "read back\nY1 in 0 out 0 nport file=\"t.s2p\"\n{ports}"
        ));
        let fitted = s21(freq);
        for (a, b) in fitted.into_iter().zip(direct) {
            assert!((a - b).abs() < 1e-6, "{start} {points}: {a} vs {b}");
        }
    }
}

#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[test]
fn psp103_miller_margins_are_independent_of_the_low_frequency_tail() {
    let dir = osdi_dir::osdi_dir();
    let psp = dir.join("osdi/psp103.osdi");
    let lib = dir.join("ihp_sg13g2/models/cornerMOSlv.lib");
    if !psp.is_file() || !lib.is_file() {
        eprintln!("skipping live PSP103 test without SG13G2 bundle");
        return;
    }
    let c = Case::new();
    let src = format!(
        "two-stage Miller op amp in unity feedback, SG13G2
.lib \"{}\" mos_tt_mismatch
Vdd vdd 0 1.2
Ib vdd b 20u
Vin p 0 0.6
Xm1 x fb s 0 sg13_lv_nmos w=10u l=0.5u mm_ok=1
Xm2 o1 p s 0 sg13_lv_nmos w=10u l=0.5u mm_ok=1
Xm3 x x vdd vdd sg13_lv_pmos w=10u l=0.5u mm_ok=1
Xm4 o1 x vdd vdd sg13_lv_pmos w=10u l=0.5u mm_ok=1
Xm5 s b 0 0 sg13_lv_nmos w=10u l=1u m=2 mm_ok=1
Xm6 b b 0 0 sg13_lv_nmos w=10u l=1u mm_ok=1
Xm7 o o1 vdd vdd sg13_lv_pmos w=40u l=0.3u mm_ok=1
Xm8 o b 0 0 sg13_lv_nmos w=10u l=1u m=4 mm_ok=1
Rz o1 z 1k
Cc z o 1p
Cl o 0 2p
Vp o fb 0
.stb Vp dec 20 1k 10g
.end
",
        lib.display()
    );
    let solve = |deck: &str| {
        c.deck(deck);
        let rows = c.run(&[
            "mismatch",
            "stb",
            "case.sp",
            "--osdi",
            psp.to_str().unwrap(),
        ]);
        ["unity_gain_hz", "phase_margin_deg", "gain_margin_db"].map(|metric| {
            let row = rows
                .lines()
                .find(|line| line.starts_with(&format!("\"{metric}\",")))
                .unwrap();
            let mut fields = row.split(',').skip(1);
            [(); 2].map(|_| fields.next().unwrap().parse::<f64>().unwrap())
        })
    };
    for deck in [src.clone(), src.replace("20u", "10u")] {
        let low = solve(&deck);
        let high = solve(&deck.replace("20 1k", "20 1meg"));
        for (a, b) in low.into_iter().flatten().zip(high.into_iter().flatten()) {
            assert!(a > 0. && (a / b - 1.).abs() < 1e-6, "{a} vs {b}");
        }
        if deck == src {
            for (a, b) in low
                .into_iter()
                .flatten()
                .zip([40.345e6, 0.541e6, 55.94, 0.30034, 20.56, 0.281])
            {
                assert!((a / b - 1.).abs() < 0.002, "{a} vs {b}");
            }
        }
    }
}

#[path = "support/json.rs"]
mod json;

#[test]
fn separate_switch_landings_can_bound_the_same_step() {
    let c = Case::new();
    let src = "half bridge with break-before-make thresholds, 1 ns gate edges
Vin vin 0 1
Vg g 0 pulse(0 1 0 1n 1n 9n 20n)
S1 vin sw g 0 hi
S2 sw 0 0 g lo
Rsw sw 0 10k
R1 sw out 100
C1 out 0 10p
.model hi sw(ron=10 roff=1meg vt=0.55 vh=0)
.model lo sw(ron=10 roff=1meg vt=-0.40 vh=0)
.tran 0.2n 30n
.end
";
    for (step, threshold) in [
        ("0.2n", "0.55"),
        ("0.4n", "0.55"),
        ("0.2n", "0.51"),
        ("0.19n", "0.55"),
    ] {
        c.deck(&src.replace("0.2n", step).replace("0.55", threshold));
        let rows = c.run(&[
            "swcap",
            "case.sp",
            "--objective",
            "event:2",
            "--param",
            "s1.vt,s2.vt",
            "--json",
        ]);
        let report = json::parse(&rows);
        let summary = &report["summary"];
        let expected = threshold.parse::<f64>().unwrap() * 1e-9;
        assert_eq!(summary["event_count"].number(), 6.);
        assert!((summary["events"].array()[0]["time"].number() - 4e-10).abs() < 1e-21);
        assert!((summary["nominal"].number() - expected).abs() < 1e-21);
        let derivatives = summary["sensitivities"].array();
        assert!((derivatives[0]["derivative"].number() - 1e-9).abs() < 1e-21);
        assert!(derivatives[1]["derivative"].number().abs() < 1e-21);
    }
    c.deck(&src.replace("0.55", "0.40"));
    for threads in ["1", "4", "8"] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&c.0)
            .args([
                "swcap",
                "case.sp",
                "--objective",
                "event:2",
                "--param",
                "s1.vt",
                "--threads",
                threads,
            ])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(5));
        assert!(String::from_utf8_lossy(&out.stderr).contains("ambiguous switch event"));
    }
}
