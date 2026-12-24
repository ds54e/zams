#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fmt::Write,
    fs,
    process::{Command, Output},
};
use zams_solve::{passive::check_sample_causality, Complex64 as C};

fn import(samples: &[C], policy: &str) -> Output {
    let dir = test_dir::create("m29-import");
    let mut file = "# MHz S RI R 50\n".to_string();
    for (i, z) in samples.iter().enumerate() {
        writeln!(file, "{i} {} {}", z.re, z.im).unwrap();
    }
    fs::write(dir.join("dut.s1p"), file).unwrap();
    fs::write(dir.join("test.sp"),format!("measured load\nP1 a 0 port=1\nYdut a 0 nport file=\"dut.s1p\" {policy}\n.sp lin 5 1meg 3meg\n.end")).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["sp", "--netlist", "test.sp"])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}

#[test]
fn raw_phase_is_order_independent() {
    let hz: Vec<_> = (0..=48).map(|i| i as f64 * 1e6).collect();
    let delay: Vec<_> = hz
        .iter()
        .map(|&f| {
            let (s, c) = (-f * 2e-7).sin_cos();
            C::new(c, s) * 0.8
        })
        .collect();
    check_sample_causality(&hz, &delay, 1).unwrap();
    let good = import(&delay, "");
    assert!(
        good.status.success(),
        "{}",
        String::from_utf8_lossy(&good.stderr)
    );
    let advance = delay.iter().map(|z| z.conj()).collect::<Vec<_>>();
    let conjugated = hz
        .iter()
        .map(|&f| C::new(0.9, 0.) / C::new(1., -f / 4e6))
        .collect();
    for raw in [advance, conjugated] {
        // This check takes no fitted samples or order. The CLI must
        // preserve the phase diagnostic even when a causal fit fails.
        assert!(check_sample_causality(&hz, &raw, 1)
            .unwrap_err()
            .to_string()
            .contains("nport_noncausal"));
        let out = import(&raw, "");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains(r#""code":"nport_noncausal""#),
            "{err}"
        );
    }
}

#[test]
fn strict_and_clipped() {
    for gain in [1.0008, 1.05] {
        let raw = [C::new(gain, 0.); 16];
        let strict = import(&raw, "");
        assert!(
            !strict.status.success()
                && String::from_utf8_lossy(&strict.stderr).contains("nport_passivity")
        );
        let clip = import(&raw, "passivity=clip");
        assert!(
            clip.status.success(),
            "{}",
            String::from_utf8_lossy(&clip.stderr)
        );
    }
}

#[test]
fn clipping_cannot_hide_a_bad_holdout() {
    // All training points project to unity. A deep notch only at the
    // reserved frequencies must still fail, even with exact training RMS.
    let mut raw = [C::new(1.05, 0.); 16];
    for i in [3, 8, 13] {
        raw[i].re = 0.5;
    }
    let out = import(&raw, "passivity=clip");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        err.contains("nport_fit_residual") && err.contains("clip_distance"),
        "{err}"
    );
    assert!(err.contains("\"limit_db\":-50"), "{err}");
}

#[test]
fn delayed_one_pole_pulse_area() {
    // S21=S12=0.8 exp(-20 ns s)/(1+s/(2 pi 200 MHz)).
    let dir = test_dir::create("delayed-one-pole");
    let mut file = "# MHz S RI R 50\n".to_string();
    for k in 0..=2000 {
        let f = 5. * k as f64;
        let (s, c) = (-std::f64::consts::TAU * f * 0.02).sin_cos();
        let h = C::new(c, s) * 0.8 / C::new(1., f / 200.);
        writeln!(file, "{f} 0 0 {0} {1} {0} {1} 0 0", h.re, h.im).unwrap();
    }
    fs::write(dir.join("dut.s2p"), file).unwrap();
    fs::write(
        dir.join("test.sp"),
        r#"Delayed one-pole channel
V1 s 0 PULSE(0 1 1n 50p 50p 1n 100n)
Rs s a 50
Ydut a 0 y 0 nport file="dut.s2p"
Rl y 0 50
.tran 5n 60n
.meas tran area integ v(y)
.end"#,
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["sim", "--netlist", "test.sp"])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{log}");
    let area: f64 = log
        .lines()
        .find_map(|line| line.strip_prefix("area = "))
        .unwrap_or_else(|| panic!("{log}"))
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((area / 4.2e-10 - 1.).abs() <= 0.01, "{area:e}");
    fs::remove_dir_all(dir).unwrap();
}
