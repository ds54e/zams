use std::{fs, process::Command};

#[path = "../support/test_dir.rs"]
mod test_dir;

const SINE: &str = "* Same delayed tone, two identical drives
V1 x 0 SIN(-5m 5 1meg 100n 0 90)
B1 y 0 V={-5m+5*cos(2*pi*1meg*max(time-100n,0))}
R1 x y 1k
I1 0 z SIN(-5u 5m 1meg 100n 0 90)
R2 z 0 1k
.tran 50n 1u
.options reltol=1e-8 vntol=1e-10
.end
";

fn simulate(deck: &str) -> String {
    let dir = test_dir::create("zams-409");
    fs::write(dir.join("sine.sp"), deck).unwrap();
    let run = |flags: &[&str]| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["sim", "--netlist", "sine.sp"])
            .args(["--probe", "v(x),v(y),v(z),i(v1)"])
            .args(flags)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let csv = run(&[]);
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::bundled_ngspice(&bundle).is_file()
        || Command::new("ngspice").arg("--version").output().is_ok()
    {
        assert_eq!(run(&["--verify-ngspice"]), csv);
    }
    fs::remove_dir_all(dir).unwrap();
    csv
}

fn delayed_tone(t: f64) -> f64 {
    -0.005 + 5. * (std::f64::consts::TAU * 1e6 * (t - 100e-9).max(0.)).cos()
}

fn samples(csv: &str) -> impl Iterator<Item = [f64; 5]> + '_ {
    let mut rows = csv.lines();
    assert_eq!(rows.next(), Some("time_s,v(x),v(y),v(z),i(v1)"));
    rows.map(|line| {
        let mut fields = line.split(',');
        let row = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        assert_eq!(fields.next(), None);
        row
    })
}

#[test]
fn issue_409_delayed_sine_print_grid_matches_both_drives_and_kcl() {
    let csv = simulate(SINE);
    assert_eq!(samples(&csv).count(), 20);
    for (index, [t, x, y, z, i]) in samples(&csv).enumerate() {
        assert!((t - (index + 1) as f64 * 50e-9).abs() < 1e-21);
        let expected = delayed_tone(t);
        for v in [x, y, z] {
            assert!((v - expected).abs() < 1e-10, "at {t:e}: {v} vs {expected}");
        }
        assert!((i + (x - y) / 1e3).abs() < 1e-12, "at {t:e}: {x} {y} {i}");
    }
}

#[test]
fn issue_409_resistive_divider_samples_nonzero_branch_current() {
    let csv = simulate(
        "Loaded sine with a distinct DC bias
V1 x 0 DC 2 SIN(-5m 5 1meg 100n 0 90)
R1 x y 1k
R2 y z 1k
R3 z 0 1k
.tran 37n 1u
.end",
    );
    assert_eq!(samples(&csv).count(), 28);
    for [t, x, y, z, i] in samples(&csv) {
        let expected = delayed_tone(t);
        assert!((x - expected).abs() < 1e-10, "at {t:e}: {x} vs {expected}");
        assert!((y - 2. * expected / 3.).abs() < 1e-10);
        assert!((z - expected / 3.).abs() < 1e-10);
        assert!((i + expected / 3e3).abs() < 1e-12);
    }
}
