//! Cold paired sweeps, including DC, linearization and ROM certification.
//! Run the ignored case in release under flock -x /tmp/zams-bench.lock.
use std::fmt::Write;
use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend, parse_netlist, AcDispatchKind, Circuit, Complex64 as Z, Node, NoisePoint,
    Result, GROUND,
};

// A common-source stage with a distributed drain load. Contacts on opposite
// faces, four conducting layers, interlayer vias, lateral and vertical CC.
// The supply impedance makes both mesh ports move in the adjoint, so
// dropping the off-diagonal terms of the noise covariance changes the PSD.
fn amplifier(side: usize, first: &str, extra: &str) -> Result<(Circuit, Node)> {
    let mut deck = String::from(
        ".model n nmos level=1 kp=250u vto=0.4 lambda=0.06 cbd=15f cgdo=0.1n
.model noisy r kf=1e-18 af=1 ef=1
.model quiet r isnoisy=0
Vdd supply 0 1.8
Rs supply sense 25
Vload sense dd 0
Vin in 0 0.65 ac 2 37
M1 out in 0 0 n w=12u l=0.18u
Cout out 0 30f
",
    );
    let plane = side * side;
    for i in 0..4 * plane {
        let (x, y, z) = (i % side, i / side % side, i / plane);
        writeln!(deck, "Cg{i} a{i} 0 {}e-18", 420 + 13 * (i % 13) + 30 * z).unwrap();
        for (stride, live) in [(1, x > 0), (side, y > 0), (plane, z > 0)] {
            if live {
                let j = i - stride;
                let r = if i == 1 {
                    first
                } else if stride == plane {
                    "512"
                } else if (i + stride) % 3 == 0 {
                    "768"
                } else {
                    "1024"
                };
                writeln!(
                    deck,
                    "R{i}_{j} a{i} a{j} {r}\nC{i}_{j} a{i} a{j} {}e-18",
                    100 + 11 * (i % 7)
                )
                .unwrap();
            }
        }
        if x % 8 == 3 && y % 8 == 3 && (z == 0 || z == 3) {
            let pin = if z == 0 { "dd" } else { "out" };
            writeln!(deck, "Rt{i} {pin} a{i} 512\nCt{i} {pin} a{i} 0.25f").unwrap();
        }
    }
    deck.push_str(extra);
    let c = parse_netlist(&deck)?;
    let out = c.node("out").unwrap();
    Ok((c, out))
}

fn grid(count: usize) -> Vec<f64> {
    (0..count)
        .map(|i| 10_f64.powf(1. + 8. * i as f64 / (count - 1) as f64))
        .collect()
}

struct Sweep {
    ac: Vec<Z>,
    noise: Vec<NoisePoint>,
    times: [Duration; 2],
}

fn direct(c: &Circuit, out: Node, hz: &[f64], workers: usize) -> Result<Sweep> {
    let start = Instant::now();
    let ac =
        c.map_ac_frequencies_ref(hz, Some("vin"), workers, &Backend::Auto, |pt| pt.x[out.0])?;
    let ac_time = start.elapsed();
    let start = Instant::now();
    let noise = c.noise_sweep_with_workers(hz, (out, GROUND), "vin", workers, &Backend::Auto)?;
    Ok(Sweep {
        ac,
        noise,
        times: [ac_time, start.elapsed()],
    })
}

fn modal(c: &Circuit, out: Node, hz: &[f64], workers: usize, expected: usize) -> Result<Sweep> {
    let start = Instant::now();
    let ac = c.modal_ac_sweep(hz, (out, GROUND), Some("vin"), workers, &Backend::Auto)?;
    let ac_time = start.elapsed();
    assert_eq!(ac.interior_rows, expected, "AC");
    let start = Instant::now();
    let noise = c.modal_noise_sweep(hz, (out, GROUND), "vin", workers, &Backend::Auto)?;
    let noise_time = start.elapsed();
    assert_eq!(noise.interior_rows, expected, "noise");
    assert_eq!(noise.modes, ac.modes);
    if expected > 0 {
        assert!((1..expected / 4).contains(&ac.modes));
    }
    eprintln!(
        "{}T {} rows to {} modes, AC {ac_time:?}, noise {noise_time:?}",
        workers, expected, ac.modes
    );
    Ok(Sweep {
        ac: ac.points,
        noise: noise.points,
        times: [ac_time, noise_time],
    })
}

// Match the control VM's INTNOIZ power-law interpolation on the log grid.
// Check both integrated mean square and the reported RMS.
fn integrated(noise: &[NoisePoint], psd: impl Fn(&NoisePoint) -> f64) -> f64 {
    noise
        .windows(2)
        .map(|w| {
            let (f, g) = (w[0].frequency_hz, w[1].frequency_hz);
            let (a, b) = (psd(&w[0]), psd(&w[1]));
            if a == b {
                return a * (g - f);
            }
            let ratio = (g / f).ln();
            let exponent = 1. + (b / a).ln() / ratio;
            if exponent.abs() < 1e-10 {
                a * f * ratio
            } else {
                a * f * (exponent * ratio).exp_m1() / exponent
            }
        })
        .sum()
}

impl Sweep {
    fn totals(&self) -> [f64; 4] {
        let input = integrated(&self.noise, |p| p.input_psd);
        let output = integrated(&self.noise, |p| p.output_psd);
        [input, output, input.sqrt(), output.sqrt()]
    }

    fn assert_bits(&self, other: &Self) {
        let bits = |s: &Self| {
            s.ac.iter()
                .zip(&s.noise)
                .flat_map(|(z, p)| [z.re, z.im, p.frequency_hz, p.input_psd, p.output_psd])
                .chain(s.totals())
                .map(f64::to_bits)
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(self), bits(other));
    }

    fn check(&self, reduced: &Self, hz: &[f64]) -> [f64; 4] {
        for s in [self, reduced] {
            assert_eq!(s.ac.len(), hz.len());
            assert_eq!(s.noise.len(), hz.len());
        }
        let mut worst = [0_f64; 4];
        let relative = |a: f64, b: f64| {
            assert!(a > 0. && b > 0. && a.is_finite() && b.is_finite());
            (b - a).abs() / a
        };
        for (i, &f) in hz.iter().enumerate() {
            let (a, b) = (self.ac[i], reduced.ac[i]);
            let (u, v) = (self.noise[i], reduced.noise[i]);
            assert_eq!(f.to_bits(), u.frequency_hz.to_bits());
            assert_eq!(f.to_bits(), v.frequency_hz.to_bits());
            let err = (b - a).abs() / a.abs();
            assert!(err.is_finite());
            worst[0] = worst[0].max(err);
            worst[1] = worst[1].max(relative(u.output_psd, v.output_psd));
            worst[2] = worst[2].max(relative(u.input_psd, v.input_psd));
        }
        for (a, b) in self.totals().into_iter().zip(reduced.totals()) {
            worst[3] = worst[3].max(relative(a, b));
        }
        eprintln!(
            "max_rel AC={:e} ONOISE={:e} INOISE={:e} INTNOIZ={:e}",
            worst[0], worst[1], worst[2], worst[3]
        );
        assert!(worst.iter().all(|&x| x < 1e-6));
        worst
    }
}

#[test]
fn modal_ac_and_thermal_noise() -> Result<()> {
    let (c, out) = amplifier(16, "1024", "")?;
    let hz = grid(51);
    assert_eq!(c.ac_dispatch_kind(&Backend::Auto)?, AcDispatchKind::Lu);
    let baseline = modal(&c, out, &hz, 1, 1024)?;
    let full = direct(&c, out, &hz, 1)?;
    full.check(&baseline, &hz);
    for workers in [4, 8] {
        baseline.assert_bits(&modal(&c, out, &hz, workers, 1024)?);
        full.assert_bits(&direct(&c, out, &hz, workers)?);
    }
    Ok(())
}

#[test]
fn differential_deck_drive_and_repeated_frequencies() -> Result<()> {
    let (c, out) = amplifier(8, "1024", "")?;
    let dd = c.node("dd").unwrap();
    let hz = [1e9, 10., 0., 1e6, 10.];
    let direct =
        c.map_ac_frequencies_ref(&hz, None, 1, &Backend::Auto, |pt| pt.x[out.0] - pt.x[dd.0])?;
    let modal = c.modal_ac_sweep(&hz, (out, dd), None, 8, &Backend::Auto)?;
    assert_eq!(modal.interior_rows, 256);
    assert_eq!(modal.points.len(), hz.len());
    for (a, b) in direct.into_iter().zip(modal.points) {
        assert!((a - b).abs() < 1e-6 * a.abs());
    }
    Ok(())
}

#[test]
fn interior_traps_keep_full_lu_bits() -> Result<()> {
    let hz = grid(23);
    for (first, extra) in [
        ("1024", ""),
        ("1024 temp=80", ""),
        ("noisy r=1024", ""),
        ("quiet r=1024", ""),
        ("1024", "T1 out 0 far 0 Z0=50 TD=1n\nRl far 0 1000\n"),
    ] {
        let (c, out) = amplifier(8, first, extra)?;
        let reference = direct(&c, out, &hz, 1)?;
        if first == "1024" && extra.is_empty() {
            // The identical mesh must qualify before the probe is bound.
            reference.check(&modal(&c, out, &hz, 4, 256)?, &hz);
            // Exceed the Krylov budget after the structural checks pass.
            let wide = [10., 1e6, 1e9, 1e13];
            direct(&c, out, &wide, 1)?.assert_bits(&modal(&c, out, &wide, 4, 0)?);
            let sibling = c.clone();
            let interior = sibling.node("a0").unwrap();
            direct(&c, interior, &hz, 1)?.assert_bits(&modal(&c, interior, &hz, 4, 0)?);
        }
        reference.assert_bits(&modal(&c, out, &hz, 8, 0)?);
    }
    Ok(())
}

#[test]
#[ignore = "16,384 RC nodes, paired release timing under /tmp/zams-bench.lock"]
fn benchmark_modal_ac_and_noise() -> Result<()> {
    let (c, out) = amplifier(64, "1024", "")?;
    let hz = grid(201);
    let workers = 8;
    let reduced = modal(&c, out, &hz, workers, 16384)?;
    let full = direct(&c, out, &hz, workers)?;
    let worst = full.check(&reduced, &hz);
    for (i, analysis) in ["AC", "noise"].iter().enumerate() {
        let direct = full.times[i].as_secs_f64();
        let modal = reduced.times[i].as_secs_f64();
        let error = if i == 0 {
            worst[0]
        } else {
            worst[1..].iter().copied().fold(0., f64::max)
        };
        eprintln!("{analysis} 8T F=201 direct={direct:.9}s modal={modal:.9}s speedup={:.3}x max_rel={error:e}",direct/modal);
    }
    Ok(())
}
