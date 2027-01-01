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
