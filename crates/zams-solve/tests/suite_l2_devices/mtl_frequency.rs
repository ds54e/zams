use std::{array, f64::consts::TAU};
use zams_solve::{
    linear::{self, Backend},
    passive::{DjordjevicSarkar, PassiveModel, RlgcLine},
    *,
};

#[allow(unused_imports)]
use crate::osdi_dir;

const ONE: Complex64 = Complex64::new(1., 0.);
type C = Complex64;

fn line(m: usize, coupled: bool) -> (RlgcLine, DjordjevicSarkar) {
    let matrix = |scale: f64, diagonal: f64, increment: f64, mutual: f64| {
        (0..m * m)
            .map(|k| {
                let (i, j) = (k / m, k % m);
                scale
                    * if i == j {
                        diagonal + increment * i as f64
                    } else if coupled {
                        mutual / i.abs_diff(j) as f64
                    } else {
                        0.
                    }
            })
            .collect()
    };
    (
        RlgcLine {
            length: 0.018,
            r: matrix(1., 7., 6., 1.1),
            l: matrix(1e-9, 230., 47., 48.),
            g: matrix(1e-3, 4., 2., -0.7),
            c: matrix(1e-12, 120., -11., -18.),
            rs: None,
            gd: None,
        },
        DjordjevicSarkar {
            f_low: 20e6,
            f_high: 18e9,
            delta_c: matrix(1e-12, 29., 9., -6.),
        },
    )
}

// Independent integration of positive Debye susceptibilities over log(rate).
fn debye(f: f64, d: &DjordjevicSarkar) -> C {
    let n = 2048;
    let mut sum = C::default();
    for k in 0..=n {
        let rate = d.f_low * (d.f_high / d.f_low).powf(f64::from(k) / f64::from(n));
        let weight = if k == 0 || k == n {
            1.
        } else if k % 2 == 0 {
            2.
        } else {
            4.
        };
        sum += ONE / C::new(1., f / rate) * weight;
    }
    sum * (1. / f64::from(3 * n))
}

fn sqrt(z: C) -> C {
    let re = ((z.abs() + z.re) * 0.5).sqrt();
    if z.re >= 0. {
        C::new(re, z.im / (2. * re))
    } else {
        let im = ((z.abs() - z.re) * 0.5).sqrt().copysign(z.im);
        C::new(z.im / (2. * im), im)
    }
}

#[test]
fn diagonal_analytic_all_sizes_and_signed_frequencies() -> Result<()> {
    let mut worst = 0.0_f64;
    for m in 1..=4 {
        let (line, d) = line(m, false);
        let model = PassiveModel::from_rlgc_frequency(&line, 50., Some(d.clone()))?;
        for f in [0., 1e3, d.f_low, 750e6, d.f_high, 75e9] {
            let s = model.frequency_scattering(f)?;
            let conjugate = model.frequency_scattering(-f)?;
            let jw = C::new(0., TAU * f);
            let weight = debye(f, &d);
            for i in 0..2 * m {
                let idx = (i % m) * (m + 1);
                let z = ONE * line.r[idx] + jw * line.l[idx];
                let y = ONE * line.g[idx] + jw * (ONE * line.c[idx] + weight * d.delta_c[idx]);
                let zc = sqrt(z / y);
                let rho = (zc - ONE * 50.) / (zc + ONE * 50.);
                let gamma = sqrt(z * y) * line.length;
                let (sin, cos) = (-gamma.im).sin_cos();
                let travel = C::new(cos, sin) * (-gamma.re).exp();
                let den = ONE - rho * rho * travel * travel;
                for j in 0..2 * m {
                    let k = i * 2 * m + j;
                    let expected = if i == j {
                        rho * (ONE - travel * travel) / den
                    } else if i % m == j % m {
                        travel * (ONE - rho * rho) / den
                    } else {
                        C::default()
                    };
                    assert_eq!(conjugate[k], s[k].conj());
                    worst = worst.max((s[k] - expected).abs());
                }
            }
        }
    }
    eprintln!("diagonal analytic max |dS| = {worst:e}");
    assert!(worst <= 1e-10);
    Ok(())
}

// Linear shooting BVP in conductor coordinates [V, Zref I]. Integrate eight
// initial basis states with RK4, then impose the incoming waves at both ends.
fn shooting(line: &RlgcLine, d: &DjordjevicSarkar, f: f64, steps: usize) -> Result<Vec<C>> {
    let jw = C::new(0., TAU * f);
    let w = debye(f, d);
    let rhs = |state: &[C; 8]| {
        let mut rate = [C::default(); 8];
        for i in 0..4 {
            for j in 0..4 {
                let k = i * 4 + j;
                let z = ONE * line.r[k] + jw * line.l[k];
                let y = ONE * line.g[k] + jw * (ONE * line.c[k] + w * d.delta_c[k]);
                rate[i] -= z * state[4 + j] * (1. / 50.);
                rate[i + 4] -= y * state[j] * 50.;
            }
        }
        rate
    };
    let mut boundary = linear::Matrix::new(16);
    let mut outgoing = [[C::default(); 8]; 8];
    let h = line.length / steps as f64;
    for j in 0..8 {
        let mut start = [C::default(); 8];
        start[j] = ONE;
        let mut state = start;
        for _ in 0..steps {
            let stage = |k: &[C; 8], dt: f64| array::from_fn(|i| state[i] + k[i] * dt);
            let a = rhs(&state);
            let b = rhs(&stage(&a, h / 2.));
            let c = rhs(&stage(&b, h / 2.));
            let e = rhs(&stage(&c, h));
            for i in 0..8 {
                state[i] += (a[i] + b[i] * 2. + c[i] * 2. + e[i]) * (h / 6.);
            }
        }
        for i in 0..8 {
            let (v, zi) = if i < 4 {
                (start[i], start[4 + i])
            } else {
                (state[i - 4], state[i] * -1.)
            };
            let a = (v + zi) * 0.5;
            boundary.add(i, j, a.re);
            boundary.add(i, j + 8, -a.im);
            boundary.add(i + 8, j, a.im);
            boundary.add(i + 8, j + 8, a.re);
            outgoing[i][j] = (v - zi) * 0.5;
        }
    }
    let mut s = vec![C::default(); 64];
    for j in 0..8 {
        let mut drive = [0.; 16];
        drive[j] = 1.;
        let (x, _) = linear::solve(&boundary, &drive, &Backend::Sparse)?;
        for i in 0..8 {
            for k in 0..8 {
                s[8 * i + j] += outgoing[i][k] * C::new(x[k], x[8 + k]);
            }
        }
    }
    Ok(s)
}

#[test]
fn noncommuting_eight_port_boundary_value_problem() -> Result<()> {
    let (line, d) = line(4, true);
    let commutator: f64 = (0..4)
        .map(|k| line.l[k] * line.c[4 * k + 1] - line.c[k] * line.l[4 * k + 1])
        .sum();
    assert!(commutator.abs() > 1e-19);
    let model = PassiveModel::from_rlgc_frequency(&line, 50., Some(d.clone()))?;
    let mut worst = 0.0_f64;
    for f in [0., 2e7, 0.9e9, 4.3e9] {
        let s = model.scattering(f);
        let coarse = shooting(&line, &d, f, 128)?;
        let fine = shooting(&line, &d, f, 256)?;
        for i in 0..8 {
            for j in 0..8 {
                let k = 8 * i + j;
                assert_eq!(s[k], s[8 * j + i]);
                assert!((coarse[k] - fine[k]).abs() < 1e-8);
                worst = worst.max((fine[k] - s[k]).abs());
            }
        }
        // Cholesky of I - S^H S. This example has strictly positive loss.
        let mut chol = [[C::default(); 8]; 8];
        for i in 0..8 {
            for j in 0..=i {
                let mut v = ONE * f64::from(i == j);
                for k in 0..8 {
                    v -= s[8 * k + i].conj() * s[8 * k + j];
                }
                for k in 0..j {
                    v -= chol[i][k] * chol[j][k].conj();
                }
                chol[i][j] = if i == j {
                    assert!(v.re > 0. && v.im.abs() < 1e-14);
                    ONE * v.re.sqrt()
                } else {
                    v / chol[j][j]
                };
            }
        }
    }
    eprintln!("4-conductor BVP max |dS| = {worst:e}");
    assert!(worst <= 1e-8);
    Ok(())
}

fn bits(z: C) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

#[test]
fn shorted_guard_matches_zero_volt_terminations() -> Result<()> {
    let line = RlgcLine {
        length: 0.2,
        r: vec![10., 0., 0., 10.],
        l: vec![250e-9, 25e-9, 25e-9, 250e-9],
        g: vec![0.; 4],
        c: vec![100e-12, -10e-12, -10e-12, 100e-12],
        rs: None,
        gd: None,
    };
    let model = std::sync::Arc::new(PassiveModel::from_rlgc_frequency(&line, 50., None)?);
    let mut empty = CircuitBuilder::new();
    for invalid in [(Node(0), Node(0), 50.), (GROUND, GROUND, 0.)] {
        assert!(empty.passive_nport(&[invalid; 4], model.clone()).is_err());
    }
    let run = |meters, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [src, a, z] = ["src", "a", "z"].map(|s| b.node(s));
        b.named_voltage("vin", src, GROUND, Source::Dc(1.), ONE)?;
        b.resistor(src, a, 48.);
        b.resistor(z, GROUND, 50.);
        let [near, far] = if meters {
            ["g", "h"].map(|s| {
                let p = b.node(s);
                b.voltage(p, GROUND, Source::Dc(0.));
                (p, GROUND, 50.)
            })
        } else {
            [(GROUND, GROUND, 50.), (a, a, 50.)]
        };
        let ports = [(a, GROUND, 50.), near, (z, GROUND, 50.), far];
        b.passive_nport(&ports, model.clone())?;
        let c = b.build()?;
        let op = c.dc(0., &Backend::Auto)?;
        assert!((op[a.0] - 0.52).abs() < 1e-12);
        c.map_ac_frequencies(&[1., 1e8, 5e8], None, workers, &Backend::Auto, |pt| {
            pt.x[a.0]
        })
    };
    let serial = run(false, 1)?;
    let parallel = run(false, 4)?;
    for ((v, other), reference) in serial.into_iter().zip(parallel).zip(run(true, 1)?) {
        assert_eq!(bits(v), bits(other));
        assert!((v - reference).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn sg13g2_lna_against_refined_ngspice47_debye_ladder() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.exists() {
        eprintln!("SG13G2 model bundle unavailable");
        return Ok(());
    }
    let mut deck = parse_spice_str(include_str!("../support/rlgc/mtl-lna.sp"), Some(&root))?;
    // Match the SP front end: evaluate the line directly on the frequency grid.
    deck.frequency_lines = true;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    let mut b = unsafe { deck.circuit_builder()? };
    for (name, bias) in [("in", 0.8), ("out", 0.)] {
        let p = b.node(name);
        b.rf_port(p, GROUND, 50., bias)?;
    }
    let c = b.build()?;
    let rows: Vec<Vec<f64>> = include_str!("../support/rlgc/mtl-lna.tsv")
        .lines()
        .skip(1)
        .map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect())
        .collect();
    let hz: Vec<_> = rows.iter().map(|r| r[0]).collect();
    assert_eq!(hz.len(), 9);
    let sweep = |workers| {
        c.set_osdi_workers(workers);
        c.port_sweep_with_workers(&hz, workers, &Backend::Auto)
    };
    let mut worst = 0.0_f64;
    for ((p, q), row) in sweep(1)?.into_iter().zip(sweep(20)?).zip(&rows) {
        for i in 0..2 {
            for j in 0..2 {
                let idx = 1 + 2 * (2 * i + j);
                worst = worst.max((p.s[i][j] - C::new(row[idx], row[idx + 1])).abs());
                assert_eq!(bits(p.s[i][j]), bits(q.s[i][j]));
                assert_eq!(bits(p.c_b[i][j]), bits(q.c_b[i][j]));
            }
        }
    }
    eprintln!("SG13G2 LNA max |dS| = {worst:e}");
    assert!(worst <= 1e-3);
    Ok(())
}

#[test]
fn terminated_mtl_dc_ac_xf_stb_hb_and_nyquist_noise() -> Result<()> {
    let (line, d) = line(4, true);
    let model = PassiveModel::from_rlgc_frequency(&line, 50., Some(d))?;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..8).map(|i| b.node(&format!("p{i}"))).collect();
    for &p in &nodes {
        b.resistor(p, GROUND, 50.);
    }
    let ports: Vec<_> = nodes.iter().map(|&p| (p, GROUND, 50.)).collect();
    b.passive_nport(&ports, model.clone().into())?;
    let input = nodes[0];
    let far = nodes[4];
    let f0 = 1e9;
    let dc = 0.002;
    let amplitude = 0.001;
    let source = AnalyticWaveform::parse("sin", &[dc, amplitude, f0], 1e-12, 1. / f0)?;
    b.named_current("drive", GROUND, input, Source::Analytic(source), ONE)?;
    let c = b.build()?;
    let op = c.dc(0., &Backend::Auto)?;
    let s0 = model.frequency_scattering(0.)?;
    assert!((op[far.0] - 25. * dc * s0[4 * 8].re).abs() < 1e-12);
    let frequencies: Vec<_> = (1..=41).map(|i| f64::from(i) * f0 / 10.).collect();
    let readout = (input, GROUND);
    let mut serial = None;
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let ac = c.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |pt| {
            pt.x[input.0]
        })?;
        let xf = c.xf_sweep_with_workers(&frequencies, readout, workers, &Backend::Auto)?;
        let noise =
            c.noise_sweep_with_workers(&frequencies, readout, "drive", workers, &Backend::Auto)?;
        let hb = c.harmonic_balance(f0, 2)?;
        let expected = model.frequency_scattering(f0)?[4 * 8] * C::new(0., -12.5 * amplitude);
        assert!((hb.harmonics[1][far.0] - expected).abs() < 1e-10);
        let mut result = Vec::new();
        for (i, &f) in frequencies.iter().enumerate() {
            let zin = (ONE + model.frequency_scattering(f)?[0]) * 25.;
            assert!((ac[i] - zin).abs() < 1e-10);
            assert!((xf.points[i].gains[0] - zin).abs() < 1e-10);
            let nyquist = 4. * 1.380649e-23 * 300.15 * zin.re;
            assert!((noise[i].output_psd / nyquist - 1.).abs() < 1e-10);
            result.extend(bits(ac[i]));
            result.extend(bits(xf.points[i].gains[0]));
            result.push(noise[i].output_psd.to_bits());
        }
        for z in hb.harmonics.into_iter().flatten() {
            result.extend(bits(z));
        }
        if let Some(previous) = &serial {
            assert_eq!(previous, &result);
        }
        serial = Some(result);
    }
    // Matching the six spectator ports reduces the active pair to its
    // principal S block. A zero-volt probe joins the near and far terminals.
    let mut b = CircuitBuilder::new();
    let ports: Vec<_> = (0..8)
        .map(|i| (b.node(&format!("p{i}")), GROUND, 50.))
        .collect();
    for &(p, _, r) in &ports {
        b.resistor(p, GROUND, r);
    }
    b.passive_nport(&ports, model.clone().into())?;
    b.named_voltage(
        "probe",
        ports[0].0,
        ports[4].0,
        Source::Dc(0.),
        C::default(),
    )?;
    let c = b.build()?;
    let sweep = |workers| c.stb_sweep_with_workers(&frequencies, "probe", workers, &Backend::Auto);
    for (a, b) in sweep(1)?.into_iter().zip(sweep(20)?) {
        assert_eq!(bits(a.return_ratio), bits(b.return_ratio));
        let s = model.frequency_scattering(a.frequency_hz)?;
        assert!((a.return_ratio + s[4] / (ONE + s[0])).abs() < 1e-10);
    }
    Ok(())
}

#[test]
fn matrix_domains_and_rank_deficient_dc() -> Result<()> {
    let (mut line, d) = line(4, true);
    line.g.fill(0.);
    line.r = vec![1.; 16];
    let model = PassiveModel::from_rlgc_frequency(&line, 50., Some(d.clone()))?;
    let s = model.scattering(0.);
    // Every entry of R(I + R/(2 Zref))^-1 is identical for rank-one R.
    let rho = line.length / (100. + 4. * line.length);
    for i in 0..8 {
        for j in 0..8 {
            let expected = if i / 4 == j / 4 {
                rho
            } else {
                f64::from(i % 4 == j % 4) - rho
            };
            assert!((s[8 * i + j] - ONE * expected).abs() < 2e-15);
        }
    }
    for bad in [
        DjordjevicSarkar {
            delta_c: vec![-1.; 16],
            ..d.clone()
        },
        DjordjevicSarkar {
            delta_c: vec![1.; 4],
            ..d.clone()
        },
        DjordjevicSarkar {
            f_low: 0.,
            ..d.clone()
        },
        DjordjevicSarkar {
            f_high: d.f_low,
            ..d.clone()
        },
        DjordjevicSarkar {
            f_high: f64::NAN,
            ..d.clone()
        },
    ] {
        assert!(PassiveModel::from_rlgc_frequency(&line, 50., Some(bad)).is_err());
    }
    line.l.fill(1.);
    assert!(PassiveModel::from_rlgc_frequency(&line, 50., None).is_err());
    let (mut line, _) = self::line(4, true);
    line.c[7] = line.c[13] * 0.9;
    assert!(line.scattering(0., 50.).is_err());
    Ok(())
}

#[test]
fn lossless_and_high_attenuation_eight_ports() -> Result<()> {
    let (mut lossless, _) = line(4, true);
    lossless.r.fill(0.);
    lossless.g.fill(0.);
    let model = PassiveModel::from_rlgc_frequency(&lossless, 50., None)?;
    for f in [0., 1e9, 17e9] {
        let s = model.frequency_scattering(f)?;
        for i in 0..8 {
            for j in 0..8 {
                let gram = (0..8).fold(C::default(), |v, k| v + s[8 * k + i].conj() * s[8 * k + j]);
                assert!((gram - ONE * f64::from(i == j)).abs() < 2e-13);
            }
        }
    }
    let (mut lossy, d) = line(4, true);
    lossy.length = 1e5;
    let model = PassiveModel::from_rlgc_frequency(&lossy, 50., Some(d))?;
    for f in [0., 1e9] {
        let s = model.frequency_scattering(f)?;
        assert!(s.iter().all(|z| z.is_finite() && z.abs() <= 1.));
        assert!(s[..4].iter().any(|z| z.abs() > 1e-3));
        for row in s.as_chunks::<8>().0.iter().take(4) {
            assert!(row[4..].iter().all(|z| z.abs() < 1e-290));
        }
    }
    Ok(())
}

#[test]
fn mtl_cards_in_both_spice_readers() -> Result<()> {
    let body = "Vsrc s 0 1\nRs s a 50\nO1 (a 0 b 0 x 0 y 0) feed\nR1 b 0 50\nR2 x 0 50\nR3 y 0 50\n.model feed MTL(len=1 r11=10 r12=2 r22=14 l11=250n l12=40n l22=310n c11=110p c12=-8p c22=90p flo=1meg fhi=10G dc11=10p dc22=15p)";
    let parse =
        |s: &str| unsafe { parse_spice_str(&format!("MTL feed\n{s}"), None)?.build_circuit() };
    for c in [parse_netlist(body)?, parse(body)?] {
        // At DC, the victim loop has total series resistance 114 ohms.
        let op = c.dc(0., &Backend::Auto)?;
        let drive = 1. / (110. - 4. / 114.);
        assert!((op[c.node("y").unwrap().0] + 100. * drive / 114.).abs() < 1e-12);
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        sim.advance(1e-10)?;
        assert!((sim.voltage(sim.circuit.node("y").unwrap()) + 100. * drive / 114.).abs() < 1e-10);
    }
    for bad in [
        body.replace("dc22=15p", "dc22=-15p"),
        body.replace("c11=110p", "c11=110p c11=120p"),
        body.replace("l12=40n", "l21=40n"),
        body.replace("l22=310n", "l33=310n"),
        body.replace("fhi=10G", ""),
        body.replace("x 0 y 0)", "x 0) y 0"),
    ] {
        assert!(parse_netlist(&bad).is_err());
        assert!(parse(&bad).is_err());
    }
    Ok(())
}

// B = D Q with unequal conductor scales and a dense Householder Q. Build
// physical series and shunt matrices with inverse congruences. The first
// modes share flight time and normalized DC series loss; skin loss (or G
// for the Debye case) must resolve the remaining eigenspace.
fn congruent_line(perm: &[usize], debye: bool) -> (RlgcLine, Option<DjordjevicSarkar>) {
    let m = perm.len();
    let q = |i: usize, k: usize| {
        let norm_squared = (1..=m).map(|v| v * v).sum::<usize>();
        f64::from(i == k) - (2 * (1 + i) * (1 + k)) as f64 / norm_squared as f64
    };
    let matrix = |series: bool, diag: &dyn Fn(usize) -> f64| {
        let mut a = vec![0.; m * m];
        for i in 0..m {
            for j in 0..=i {
                let (p, r) = (perm[i], perm[j]);
                let scale = (1. + 0.25 * p as f64) * (1. + 0.25 * r as f64);
                let value = (0..m).map(|k| q(p, k) * q(r, k) * diag(k)).sum::<f64>();
                a[i * m + j] = if series { value / scale } else { value * scale };
                a[j * m + i] = a[i * m + j];
            }
        }
        a
    };
    let c = |k: usize| 80e-12 * (1. + 0.15 * k as f64);
    let l = |k: usize| match k {
        3 => 36e-18,
        2 => 25e-18 * (1. + 32. * f64::EPSILON),
        _ => 25e-18,
    } / c(k);
    let line = RlgcLine {
        length: 0.35,
        l: matrix(true, &l),
        c: matrix(false, &c),
        r: matrix(true, &|k| 60e6 * l(k)),
        g: matrix(false, &|k| 0.007 + k as f64 * 0.002),
        rs: (!debye).then(|| matrix(true, &|k| 1e-5 * (1 + k) as f64)),
        gd: (!debye).then(|| matrix(false, &|k| 1e-14 * (2 + k) as f64)),
    };
    (
        line,
        debye.then(|| DjordjevicSarkar {
            delta_c: matrix(false, &|k| (3 + k) as f64 * 1e-12),
            f_low: 1e6,
            f_high: 2e9,
        }),
    )
}

#[test]
fn modal_scalar_network_vs_redheffer_and_conductor_permutations() -> Result<()> {
    let mut worst = 0_f64;
    for m in 2..=4 {
        let identity: Vec<_> = (0..m).collect();
        let hz: Vec<_> = (1..=24).map(|i| 2.1e6 * (i * i) as f64).collect();
        for debye in [false, true] {
            let (line, ds) = congruent_line(&identity, debye);
            let exact = PassiveModel::from_rlgc_frequency(&line, 50., ds)?;
            let mut permutations = vec![Vec::new()];
            for k in 0..m {
                permutations = permutations
                    .into_iter()
                    .flat_map(|p| {
                        (0..=k).map(move |i| {
                            let mut perm = p.clone();
                            perm.insert(i, k);
                            perm
                        })
                    })
                    .collect();
            }
            for perm in permutations {
                let (line, ds) = congruent_line(&perm, debye);
                let model = if debye {
                    line.transient_model(ds.as_ref())?
                } else {
                    let grid: Vec<_> = (0..=100).map(|i| i as f64 * 2e6).collect();
                    PassiveModel::from_rlgc(&line, 50., &grid, 10)?
                };
                let mut b = CircuitBuilder::new();
                let mut ports = Vec::new();
                for end in 0..2 {
                    let ret = b.node(&format!("return{end}"));
                    b.resistor(ret, GROUND, 31.);
                    for k in 0..m {
                        let p = b.node(&format!("p{end}_{k}"));
                        b.rf_port(p, ret, 50., if k == 0 && end == 0 { 2. } else { 0. })?;
                        ports.push((p, ret));
                    }
                }
                model.stamp(&mut b, &ports)?;
                let c = b.build()?;
                let port = |i: usize| (i / m) * m + perm[i % m];
                let dc = c.dc(0., &Backend::Auto)?;
                let oracle = exact.frequency_scattering(0.)?;
                for (i, &(p, n)) in ports.iter().enumerate() {
                    let reflected = dc[p.0] - dc[n.0] - f64::from(i == 0);
                    let err = (reflected - oracle[port(i) * 2 * m + port(0)].re).abs();
                    assert!(err <= 1e-11, "M={m} perm={perm:?} DC dS={err:e}");
                    worst = worst.max(err);
                }
                let sweep = |workers| c.port_sweep_with_workers(&hz, workers, &Backend::Auto);
                for (one, twenty) in sweep(1)?.iter().zip(sweep(20)?) {
                    let oracle = exact.frequency_scattering(one.frequency_hz)?;
                    for i in 0..2 * m {
                        for j in 0..2 * m {
                            let a = one.s[i][j];
                            let b = twenty.s[i][j];
                            assert_eq!(bits(a), bits(b));
                            let ds = (a - oracle[port(i) * 2 * m + port(j)]).abs();
                            worst = worst.max(ds);
                            assert!(
                                ds <= 1e-11,
                                "M={m} perm={perm:?} f={} dS={ds:e}",
                                one.frequency_hz
                            );
                        }
                    }
                }
            }
        }
    }
    eprintln!("Maximum modal |dS| vs Redheffer across conductor permutations: {worst:e}");
    Ok(())
}

#[test]
fn modal_off_diagonal_threshold_is_relative_to_each_coefficient() -> Result<()> {
    let mut line = RlgcLine {
        length: 0.25,
        r: vec![1., 0., 0., 1.],
        l: vec![250e-9, 0., 0., 350e-9],
        c: vec![100e-12, 0., 0., 100e-12],
        g: vec![0.; 4],
        rs: None,
        gd: None,
    };
    // R has a wider spectral gap than LC. The nondegenerate LC axes must
    // still determine where the series coupling is measured.
    line.r[3] = 0.25;
    for (eps, allowed) in [(64., true), (65., false)] {
        line.r[1] = eps * f64::EPSILON;
        line.r[2] = line.r[1];
        let result = line.transient_model(None);
        if allowed {
            assert!(matches!(result?, zams_solve::passive::RlgcModel::Modal(_)));
        } else {
            assert!(matches!(
                result?,
                zams_solve::passive::RlgcModel::Fitted { .. }
            ));
        }
    }
    Ok(())
}
