//! Exercise the real CLI, including presentation flags and published artifacts.
#[path = "support/wave_a.rs"]
mod wave_a;
use wave_a::{json, Bench};

// Two binary-weighted DAC trials charge the hold node, followed by a MOS reset.
// The period is 2^-23 seconds, so the print grid and all three PULSE
// schedules land on the same binary64 instants, including later cycles.
const PERIOD: &str = "119.20928955078125n";
const SAR: &str = "Clocked DAC and nonlinear comparator
.param t=119.20928955078125n
Vdd dd 0 1.2
Vmsb msb 0 PULSE(0.1 1.1 0 {t/8} {t/8} {t/8} {t})
Vlsb lsb 0 PULSE(0.1 1.1 {t/4} {t/8} {t/8} {t/8} {t})
Vreset rst 0 PULSE(0 1 {t/2} {t/8} {t/8} {t/8} {t})
Rmsb msb hold 1k
Rlsb lsb hold 2k
Rbleed hold 0 8k
Chold hold 0 500f
Mreset hold rst 0 0 sense w=2u l=1u
Mcmp out hold 0 0 sense w=1u l=1u
Rload dd out 1k
Cout out 0 500f
.model sense nmos level=1 vto=0.35 kp=0.04
.tran {t/8} {8*t} 0 {t/128}
.end
";

const OSCILLATOR: &str = "Free running quadrature oscillator
Cx x 0 1p
Cy y 0 1p
Gx x 0 y 0 70.68583470577u
Gy 0 y x 0 70.68583470577u
.ic v(x)=1 v(y)=0
.tran 12.5n 800n 0 250p uic
.end
";

#[test]
fn clocked_conversions_match_serial_and_are_worker_independent() {
    let b = Bench::new();
    // Bound the step tightly enough for all seven seams to certify under cx.
    b.put("sar.sp", &SAR.replace("{t/128}", "{t/1024}"));
    let args = ["sim", "sar.sp", "--probe", "v(hold),v(out),i(vdd)"];
    let record = ["--json", "-o", "out.csv", "-o", "out.zwf", "-o", "out.raw"];
    let files = || ["out.csv", "out.zwf", "out.raw"].map(|file| b.read(file));
    let plain = b.run(&args, 0).stdout;
    let baseline = b.run(&[&args[..], &record].concat(), 0);
    let reference = files();
    let csv = std::str::from_utf8(&plain).unwrap();
    let output: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(2).unwrap().parse().unwrap())
        .collect();
    assert_eq!(output.len(), 64);
    assert!(output.iter().any(|&v| v < 0.1));
    assert!(output.iter().any(|&v| v > 1.1));

    for workers in ["1", "4"] {
        let clock = ["--clock-period", PERIOD, "--threads", workers, "--verbose"];
        let run = b.run(&[&args[..], &clock, &record].concat(), 0);
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(
            log.contains(&format!("clock windows=8 workers={workers}")),
            "{log}"
        );
        assert!(log.contains("certified=7 sequential=0"), "{log}");
        assert!(!log.contains("fallback=serial"), "{log}");
        // Include the complete JSON envelope and the full-precision binary
        // samples. Reuse the paths so even artifact metadata must agree.
        assert_eq!(
            wave_a::result::serial_provenance(std::str::from_utf8(&run.stdout).unwrap()).as_bytes(),
            baseline.stdout
        );
        assert_eq!(files(), reference);
        assert_eq!(b.run(&[&args[..], &clock].concat(), 0).stdout, plain);
    }
}

#[test]
fn clock_windows_honor_tran_start_on_both_grids() {
    let b = Bench::new();
    let period = 2_f64.powi(-23);
    for (grid, divisor) in [("print", 8.), ("accepted", 257.)] {
        // The print grid lands on pulse knots. The accepted grid starts
        // inside a ramp in the third cycle, between solver endpoints.
        let deck = SAR.replace(" 0 {t/128}", &format!(" {{2*t+t/{divisor}}} {{t/128}}"));
        b.put("sar.sp", &deck);
        let args = [
            "sim",
            "sar.sp",
            "--probe",
            "v(msb),v(hold)",
            "--wave-grid",
            grid,
            "-o",
            "a.csv",
            "-o",
            "a.zwf",
        ];
        b.run(&args, 0);
        let reference = [b.read("a.csv"), b.read("a.zwf")];
        let csv = std::str::from_utf8(&reference[0]).unwrap();
        let mut first = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|s| s.parse::<f64>().unwrap());
        assert_eq!(first.next().unwrap(), period * (2. + 1. / divisor));
        assert!((first.next().unwrap() - (0.1 + 8. / divisor)).abs() < 1e-12);
        for workers in ["1", "4"] {
            let clock = ["--clock-period", PERIOD, "--threads", workers, "--verbose"];
            let run = b.run(&[&args[..], &clock].concat(), 0);
            let log = String::from_utf8(run.stderr).unwrap();
            assert!(log.contains("clock windows=8"), "{log}");
            assert!(!log.contains("fallback=serial"), "{log}");
            assert_eq!(reference, [b.read("a.csv"), b.read("a.zwf")]);
        }
    }

    // The envelope command reports whole cycles and requires a zero start.
    let run = b.run(
        &[
            "sim",
            "sar.sp",
            "--probe",
            "v(hold)",
            "--fixed-clock",
            PERIOD,
        ],
        3,
    );
    assert!(String::from_utf8_lossy(&run.stderr).contains("requires .tran from zero"));
}

#[test]
fn partial_final_cycle_preserves_measurements_and_dense_print_samples() {
    let b = Bench::new();
    let partial = SAR
        .replace(PERIOD, "100n")
        .replace("{8*t}", "{8.25*t}")
        .replace("{t/128}", "{t/1024}")
        .replace(
            ".end",
            ".meas tran peak max v(hold)\n.meas tran cmp when v(out)=0.7 fall=3\n.end",
        );
    b.put("partial.sp", &partial);
    for grid in ["accepted", "print"] {
        let args = [
            "sim",
            "partial.sp",
            "--probe",
            "v(hold),v(out),i(vdd)",
            "--json",
            "--wave-grid",
            grid,
            "-o",
            "a.zwf",
            "-o",
            "a.csv",
        ];
        let baseline = b.run(&args, 0);
        let reference = [b.read("a.csv"), b.read("a.zwf")];
        let doc = json::parse(std::str::from_utf8(&baseline.stdout).unwrap());
        let tran = &doc["runs"].array()[0];
        assert!(tran["measurements"]["peak"].number() > 0.7);
        assert!(tran["measurements"]["cmp"].number() > 200e-9);
        assert!(tran["t_last"].number() > 800e-9);
        assert_eq!(tran["t_last"].number(), tran["tstop"].number());

        let clock = ["--clock-period", "100n", "--threads", "4", "--verbose"];
        let run = b.run(&[&args[..], &clock].concat(), 0);
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(log.contains("certified=7 sequential=0"), "{log}");
        // Some decimal print instants land just inside an accepted step.
        // Certification alone cannot reconstruct its dense interpolant.
        assert_eq!(log.contains("fallback=serial"), grid == "print", "{log}");
        assert_eq!(
            baseline.stdout,
            wave_a::result::serial_provenance(std::str::from_utf8(&run.stdout).unwrap()).as_bytes()
        );
        assert_eq!(reference, [b.read("a.csv"), b.read("a.zwf")]);
    }
}

fn check_accepted_corners(deck: &str, probe: &str, options: &[&str], expected_jumps: usize) {
    let record = |clock: &[&str]| {
        let b = Bench::new();
        b.put("corner.sp", deck);
        let args = [
            "sim",
            "corner.sp",
            "--probe",
            probe,
            "--wave-grid",
            "accepted",
            "--wave-out",
            "w.zwf",
            "-o",
            "w.csv",
            "--raw-out",
            "w.raw",
        ];
        let run = b.run(&[&args[..], options, clock].concat(), 0);
        let files = ["w.zwf", "w.csv", "w.raw"].map(|file| b.read(file));
        (files, String::from_utf8(run.stderr).unwrap())
    };
    let (reference, _) = record(&[]);
    // Exercise a real current jump. ZWF and CSV keep both limits, while
    // RAW replaces the incoming sample with the outgoing one.
    let rows = std::str::from_utf8(&reference[1])
        .unwrap()
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap());
    let jumps = rows
        .clone()
        .zip(rows.skip(1))
        .filter(|((t, i), (u, j))| t == u && i != j)
        .count();
    assert_eq!(jumps, expected_jumps, "{options:?}");

    let (actual, log) = record(&["--clock-period", PERIOD, "--threads", "4", "--verbose"]);
    if expected_jumps == 0 {
        assert!(log.contains("clock windows=8"), "{log}");
        assert!(!log.contains("fallback=serial"), "{log}");
    } else {
        assert!(
            log.contains("fallback=serial reason=two-sided samples required"),
            "{options:?} {log}"
        );
    }
    for (i, format) in ["ZWF", "CSV", "RAW"].iter().enumerate() {
        assert!(
            actual[i] == reference[i],
            "{format} differs for {options:?}"
        );
    }
}

#[test]
fn accepted_stacked_pulse_preserves_both_current_limits() {
    let deck = "Stacked pulse
.param t=119.20928955078125n
Vcm inn 0 0.6
Vd inp inn PULSE(0 1 0 {t/8} {t/8} {t/8} {t})
C1 inp 0 1p
.tran {t/8} {8*t}
.end
";
    // Four changes of slope per period, including the initial ramp.
    check_accepted_corners(deck, "i(vd)", &[], 32);

    // Exercise the other source terminal and capacitor plate through a
    // jumper, a DC offset and a zero-volt probe in reverse netlist order.
    let chain = deck.replace("Vd inp inn", "Vd inn inp").replace(
        "C1 inp 0 1p",
        "C1 0 plate 1p\nVtap plate tap 0\nVshift mid tap DC 0.25\nRlink mid inp 0",
    );
    check_accepted_corners(&chain, "i(vd)", &[], 32);
}

#[test]
fn accepted_driven_gate_preserves_both_current_limits() {
    let deck = "Driven MOS gate
.param t=119.20928955078125n
Vg gate 0 PULSE(0 1 0 {t/8} {t/8} {t/8} {t})
M1 0 gate 0 0 sense w=2u l=1u
.model sense nmos level=1 vto=0.35 kp=0.04 cox=3m
.tran {t/8} {8*t}
.end
";
    for method in ["be", "trbdf2"] {
        check_accepted_corners(deck, "i(vg)", &["--method", method], 32);
    }
    check_accepted_corners(deck, "i(vg)", &["--method", "trap"], 0);
    // Reduced Gear uses TR-BDF2 at positive-time corners only.
    check_accepted_corners(deck, "i(vg)", &["--method", "gear", "--preset", "ax"], 31);
}

#[test]
fn accepted_table_preserves_current_jumps_with_zero_capacitance_at_dc() {
    let deck = "Tabulated charge
.param t=119.20928955078125n
Vd inp 0 PULSE(0 1 0 {t/8} {t/8} {t/8} {t})
C1 inp 0 TABLE (0 0.5 1) (300) (0 0 1p)
.tran {t/8} {8*t}
.end
";
    // Trap and Gear project at 0.5 V on each ramp. BE and TR-BDF2
    // project at the two source corners with nonzero capacitance.
    for method in ["trap", "gear", "be", "trbdf2"] {
        check_accepted_corners(deck, "i(vd)", &["--method", method], 16);
    }
}

#[test]
fn accepted_windows_do_not_follow_ground_or_finite_resistance() {
    let deck = "Separate rails
.param t=119.20928955078125n
Vd in 0 PULSE(0 1 0 {t/8} {t/8} {t/8} {t})
Vbias bias 0 0.6
Cbias bias 0 1p
R1 in gate 1k
M1 0 gate 0 0 sense w=2u l=1u
.model sense nmos level=1 vto=0.35 kp=0.04 cgso=1n
.tran {t/8} {8*t}
.end
";
    check_accepted_corners(deck, "i(vd)", &["--method", "be"], 0);
}

#[test]
fn oscillator_rejection_restores_the_original_adaptive_mesh() {
    let b = Bench::new();
    b.put("osc.sp", OSCILLATOR);
    let args = ["sim", "osc.sp", "--probe", "v(x),v(y)"];
    let plain = b.run(&args, 0);
    let clock = ["--clock-period", "100n", "--threads", "4", "--verbose"];
    let run = b.run(&[&args[..], &clock].concat(), 0);
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(log.contains("certified=0 sequential=7"), "{log}");
    assert!(log.contains("first_rejection=Mismatch"), "{log}");
    assert!(log.contains("fallback=serial"), "{log}");
    assert_eq!(run.stdout, plain.stdout);
    assert_eq!(
        std::str::from_utf8(&plain.stdout).unwrap().lines().count(),
        65
    );
}

#[test]
fn invalid_clock_period_is_an_input_error() {
    let b = Bench::new();
    b.put("dc.sp", "DC only\nV1 a 0 1\nR1 a 0 1k\n.op\n.end\n");
    for extra in [
        &["-1n"][..],
        &["0"],
        &["NaN"],
        &["inf"],
        &["1e999"],
        &["1e-300"],
        &[],
        &["--threads", "2"],
        &["1p", "--actimes", "1p"],
        &["1p", "--stbtimes", "1p"],
        &["1p", "--clock-period", "2p"],
        &["1p", "--incremental"],
    ] {
        let args = [&["sim", "d.sp", "--json", "--clock-period"][..], extra].concat();
        let run = b.run(&args, 3);
        let doc = json::parse(std::str::from_utf8(&run.stdout).unwrap());
        assert_eq!(doc["exit_code"].number(), 3.);
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "INPUT");
        assert!(String::from_utf8(run.stderr)
            .unwrap()
            .contains("--clock-period"));
    }
    b.run(&["sim", "d.sp", "--clock-period"], 3);
    b.run(&["sim", "dc.sp", "--clock-period", "1n", "--json"], 3);
}
