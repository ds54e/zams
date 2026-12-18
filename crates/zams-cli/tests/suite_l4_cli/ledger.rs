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
