use std::process::{Command, Output};

fn ledger(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(["ledger", "--netlist", "tests/analysis/ledger_rc.sp"])
        .args(args)
        .output()
        .unwrap()
}

fn report(args: &[&str]) -> String {
    let run = ledger(args);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8(run.stdout).unwrap()
}

#[test]
fn rc_discharge_reconciles_device_and_window_corrections() {
    let text = report(&["--vdiff", "OUT,gnd"]);
    let mut lines = text.lines();
    let headline = lines.next().unwrap();
    let (nominal, rest) = headline
        .split_once(" = ")
        .unwrap()
        .1
        .split_once(" +- ")
        .unwrap();
    let nominal: f64 = nominal.parse().unwrap();
    let error: f64 = rest.split_whitespace().next().unwrap().parse().unwrap();
    assert!(headline.starts_with("Estimated") && nominal > (-1_f64).exp());
    assert!((0.9..1.1).contains(&(error / (nominal - (-1_f64).exp()))));
    assert!(lines.next().unwrap().contains("Signed correction (V)"));
    let mut end = 0_f64;
    let mut signed = 0.;
    let mut windows = std::collections::BTreeMap::new();
    let mut last_step = 0.;
    for line in lines.by_ref().take_while(|l| !l.starts_with("Device |")) {
        let fields: Vec<f64> = line.split(" | ").map(|s| s.parse().unwrap()).collect();
        assert_eq!(fields[0], end);
        assert!(fields[1] > end);
        last_step = fields[1] - end;
        windows.insert((end.to_bits(), fields[1].to_bits()), (fields[2], 0.));
        end = fields[1];
        signed += fields[2];
    }
    assert_eq!(end, 1e-9);
    assert_eq!(signed, -error);
    let mut devices = std::collections::BTreeMap::<_, f64>::new();
    for line in lines {
        let fields: Vec<_> = line.split(" | ").collect();
        assert_eq!(fields.len(), 4);
        let key = (
            fields[1].parse::<f64>().unwrap().to_bits(),
            fields[2].parse::<f64>().unwrap().to_bits(),
        );
        let contribution = fields[3].parse::<f64>().unwrap();
        windows.get_mut(&key).unwrap().1 += contribution;
        *devices.entry(fields[0]).or_default() += contribution;
    }
    for (total, sum) in windows.values() {
        assert!((total - sum).abs() <= 4. * f64::EPSILON * total.abs());
    }
    // The RC port splits the terminal correction in the admittance ratio G : C/h.
    let fraction = (1. / 1e3) / (1. / 1e3 + 1e-12 / last_step);
    assert!((devices["xdecay.r1"] / signed - fraction).abs() < 1e-12);
    assert!((devices["xdecay.c1"] / signed - (1. - fraction)).abs() < 1e-12);
    assert_eq!(devices["rquiet"], 0.);
}

#[test]
fn threshold_withholds_estimate_and_blame_on_a_mesh_induced_flip() {
    // exp(-1) < threshold < nominal BE. The tighter replay changes the bit.
    let text = report(&["--probe", "v(out)", "--threshold", "0.3695"]);
    assert!(
        text.contains("Uncertified") && text.contains("LatchFlip"),
        "{text}"
    );
    assert!(!text.contains("+-") && !text.contains("Device |"));
    let text = report(&["--probe", "v(quiet)", "--threshold", "2"]);
    assert!(text.contains("Uncertified") && text.contains("UnresolvedDecision"));
}

#[test]
fn branch_probes_and_validation_use_measurement_units_and_strobe() {
    let text = report(&["--probe", "i(Vquiet)", "--strobe", "20p"]);
    assert!(text
        .lines()
        .next()
        .unwrap()
        .contains(" A (first-order estimate)"));
    assert!(text.contains("Signed correction (A)"));
    for args in [
        vec!["--probe", "v(missing)"],
        vec!["--probe", "v(out)", "--vdiff", "out,0"],
        vec!["--vdiff", "0,gnd"],
        vec!["--vdiff", "out,0", "--strobe", "2n"],
        vec!["--probe", "v(out)", "--threshold", "NaN"],
        vec![],
    ] {
        let run = ledger(&args);
        assert!(!run.status.success() && run.stdout.is_empty(), "{args:?}");
    }
}

#[test]
fn transmission_line_delay_is_rejected_before_reporting_an_estimate() {
    let scratch = std::env::temp_dir().join(format!("ledger-delay-{}.sp", std::process::id()));
    std::fs::write(
        &scratch,
        "delayed line\nV1 a 0 1\nT1 a 0 b 0 z0=50 td=1n\nRload b 0 50\n.tran 10p 2n\n.end",
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["ledger", "--probe", "v(b)", "--netlist"])
        .arg(&scratch)
        .output()
        .unwrap();
    std::fs::remove_file(scratch).unwrap();
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("delay history"),
        "{out:?}"
    );
}

fn strobe_report(file: &str, deck: &str) -> String {
    let dir = crate::test_dir::create("ledger");
    let path = dir.join(file);
    std::fs::write(&path, deck).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["ledger", "--probe", "v(out)", "--netlist"])
        .arg(path)
        .output()
        .unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    assert!(
        run.status.success(),
        "{file}: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    let text = String::from_utf8(run.stdout).unwrap();
    assert!(
        text.starts_with("Estimated v(out)") && text.contains("Device |"),
        "{text}"
    );
    text
}

fn contributions(text: &str, name: &str) -> Vec<f64> {
    let mut values = Vec::new();
    for line in text
        .lines()
        .skip_while(|l| !l.starts_with("Device |"))
        .skip(1)
    {
        let (label, rest) = line.split_once(" | ").unwrap();
        let value: f64 = rest.rsplit(" | ").next().unwrap().parse().unwrap();
        if label == "[remainder]" {
            assert!(value.abs() < 1e-18, "{line}");
        }
        if label == name {
            values.push(value);
        }
    }
    let windows = text
        .lines()
        .skip(2)
        .take_while(|l| !l.starts_with("Device |"))
        .count();
    assert_eq!(values.len(), windows, "{name}");
    assert!(values.iter().any(|v| *v != 0.), "{name}");
    values
}

#[test]
fn led_b_matches_led_r_in_every_window() {
    let b = strobe_report("led_b.sp", include_str!("ledger/led_b.sp"));
    let r = strobe_report("led_r.sp", include_str!("ledger/led_r.sp"));
    let behavioral = contributions(&b, "b1");
    let resistor = contributions(&r, "r1");
    assert_eq!(behavioral.len(), resistor.len());
    for (b, r) in behavioral.iter().zip(resistor) {
        assert!((b - r).abs() < 1e-15, "{b} vs {r}");
    }
}

#[test]
fn led_w_uses_the_settled_contact_and_preserves_the_control_branch() {
    let scs = include_str!("ledger/led_w.scs");
    let spice = scs.replace("simulator lang=spice", "ledger switch");
    // Vctrl supplies the load, so I(Vctrl) is negative and W1 settles off.
    let off = strobe_report("led_w.scs", scs);
    let w = contributions(&off, "w1");
    let sp = strobe_report("led_w.sp", &spice);
    assert_eq!(w, contributions(&sp, "w1"));

    // Force the primitive path with a Spectre element. Reverse the control
    // current so the settled state differs from the default OFF.
    let mixed = format!("simulator lang=spectre\nrquiet (quiet 0) resistor r=1k\n{scs}");
    // In branch mode the SPICE W also owns a series sense source. Put an
    // OFF voltage switch before it to check the shared switch index.
    let branch = spice.replace(
        "W1 in out",
        ".options switch=branch
S1 quiet 0 ctrl 0 smod
.model smod sw(vt=0.5 vh=0.1 ron=1k roff=1meg)
Rq quiet 0 1k
W1 in out",
    );
    for (file, deck) in [
        ("mixed.scs", mixed),
        ("on.sp", spice),
        ("branch.sp", branch),
    ] {
        let on = strobe_report(file, &deck.replace("Vctrl ctrl 0 1", "Vctrl ctrl 0 -1"));
        contributions(&on, "w1");
    }
}

#[test]
fn controlled_sources_share_current_inputs_without_repeating_the_source_stamps() {
    let text = strobe_report(
        "controls.sp",
        "shared current reference
V1 in 0 PULSE(0 1 0 1n 1n 10n 20n)
F1 0 out Vsen 1
G1 0 out in out 1m
E1 y 0 in out 1
Ry y out 1k
H1 z 0 Vsen 1k
Rz z out 1k
B1 0 out I={i(Vsen)+i(E1)+i(H1)}
Vsen x out 0
R0 in x 1k
C1 out 0 1p
.tran 0.5n 5n
.end",
    );
    for name in ["b1", "e1", "f1", "g1", "h1", "vsen"] {
        contributions(&text, name);
    }
}

#[test]
fn mutual_inductance_owns_only_the_cross_flux() {
    let text = strobe_report(
        "coupled.sp",
        "coupled windings
V1 in 0 PULSE(0 1 0 1n 1n 10n 20n)
R1 in a 10
L1 a 0 10n
L2 out 0 20n
K12 L1 L2 0.5
R2 out 0 20
.tran 0.5n 5n
.end",
    );
    contributions(&text, "k12");
}
