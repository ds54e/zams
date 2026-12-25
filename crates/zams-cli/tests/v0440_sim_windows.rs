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
    b.put("sar.sp", SAR);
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
        assert_eq!(run.stdout, baseline.stdout);
        assert_eq!(files(), reference);
        assert_eq!(b.run(&[&args[..], &clock].concat(), 0).stdout, plain);
    }
}

#[test]
fn partial_final_cycle_preserves_measurements_and_dense_print_samples() {
    let b = Bench::new();
    let partial = SAR
        .replace(PERIOD, "100n")
        .replace("{8*t}", "{8.25*t}")
        .replace("{t/128}", "{t/32}")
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
        assert_eq!(baseline.stdout, run.stdout);
        assert_eq!(reference, [b.read("a.csv"), b.read("a.zwf")]);
    }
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
