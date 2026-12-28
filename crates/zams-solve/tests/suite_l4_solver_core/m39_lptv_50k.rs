//! Run with M39_LARGE=1 and --test-threads=1 for the full RSS sweep.
use std::{f64::consts::TAU, time::Instant};
use zams_solve::{
    floquet::{ForcedOrbit, NoiseSource, NoiseSpectrum, Shooting},
    linear::Backend,
    sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend},
    AnalyticWaveform, Circuit, CircuitBuilder, Complex64 as Z, Config, DeviceEval, EvalFlags,
    EvalPoint, HarmonicBalance, LocalStamp, Method, Node, PowerLaw, Result, Simulator, Source,
    GROUND,
};

fn tone() -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[0., 1., 1., 0., 0., 90.],
        1e-3,
        1.,
    )?))
}

// g(t) = modulation*cos(2pi t), with zero nominal signal bias.
struct Pump([Node; 2], f64);
impl DeviceEval for Pump {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn hb_voltage_regions(&self, _: &mut Vec<f64>) -> Option<[Node; 2]> {
        Some([self.0[0], GROUND])
    }
    fn noise_capability(&self) -> zams_solve::NoiseCapability {
        zams_solve::NoiseCapability::WhiteOnly
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[1] = self.1 * p.x[0] * p.x[1];
        s.jf[2] = self.1 * p.x[1];
        s.jf[3] = self.1 * p.x[0];
        EvalFlags::default()
    }
}
const K: usize = 7;
const HZ: f64 = 0.25;
const MOD: f64 = 0.04;

fn mesh(n: usize, width: usize, workers: usize) -> Result<(Circuit, HarmonicBalance)> {
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..n).map(|i| b.node(&format!("x{i}"))).collect();
    let pump = b.node("pump");
    b.voltage(pump, GROUND, tone()?);
    for (i, &x) in nodes.iter().enumerate() {
        b.resistor(x, GROUND, 1.);
        b.capacitor(x, GROUND, 0.03);
        if i % width != 0 {
            b.resistor(x, nodes[i - 1], 4.);
        }
        if i >= width {
            b.resistor(x, nodes[i - width], 4.);
        }
        if width == n && i > 1 {
            b.vccs(GROUND, x, nodes[0], GROUND, 0.01);
        }
        b.device(Box::new(Pump([pump, x], MOD)));
    }
    b.named_current("in", GROUND, nodes[0], Source::Dc(0.), Z::default())?;
    for &x in &nodes[..2] {
        b.rf_port(x, GROUND, 1., 0.)?;
    }
    let c = b.build()?;
    c.set_osdi_workers(workers);
    // Exact HB solution. Pump branch current and all signal voltages vanish.
    let mut harmonics = vec![vec![Z::default(); n + 2]; K + 1];
    harmonics[1][pump.0].re = 0.5;
    Ok((
        c,
        HarmonicBalance {
            harmonics,
            frequency_hz: 1.,
            fft_size: 32,
        },
    ))
}

fn drive(n: usize) -> Vec<Z> {
    let mut b = vec![Z::default(); n + 2];
    b[0].re = 1.;
    b
}
fn bits(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

// Independent analytic Fourier stamps for the whole conversion matrix.
// The pump MNA equations are included even though the carrier RHS is zero.
fn direct(n: usize, width: usize) -> Result<(Vec<Z>, usize)> {
    let d = n + 2;
    let size = d * (2 * K + 1);
    let mut p = CscPattern {
        n: size,
        col_ptr: vec![0],
        row_idx: vec![],
    };
    let mut values = Vec::new();
    for h in 0..=2 * K {
        for j in 0..d {
            let col = h * d + j;
            let mut add = |i, z| {
                p.row_idx.push(i);
                values.push(z);
            };
            if j < n {
                let mut g = if j < 2 { 2. } else { 1. };
                if h > 0 {
                    add(col - d, Z::new(MOD / 2., 0.));
                }
                for (active, offset) in [
                    (j >= width, -(width as isize)),
                    (j % width != 0, -1),
                    (j % width + 1 < width, 1),
                    (j + width < n, width as isize),
                ] {
                    if active {
                        g += 0.25;
                        add(col.wrapping_add_signed(offset), Z::new(-0.25, 0.));
                    }
                }
                add(col, Z::new(g, TAU * (HZ + h as f64 - K as f64) * 0.03));
                if h < 2 * K {
                    add(col + d, Z::new(MOD / 2., 0.));
                }
            } else {
                add(h * d + if j == n { n + 1 } else { n }, Z::new(1., 0.));
            }
            p.col_ptr.push(values.len());
        }
    }
    let mut lu = ComplexGpLu::analyze(&p)?;
    lu.factor(&values)?;
    let mut x = vec![Z::default(); size];
    x[K * d].re = 1.;
    lu.solve(&mut x, &mut vec![Z::default(); size]);
    let stats = lu.stats();
    Ok((x, stats.nnz_l + stats.nnz_u))
}

#[test]
fn m39_direct_parity_and_kill() -> Result<()> {
    let n = 1000;
    let (c, hb) = mesh(n, 25, 1)?;
    let start = Instant::now();
    let (bands, stats) = c.hb_pac_plan(&hb)?.pac_at_band(HZ, 0, &drive(n))?;
    let elapsed = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let (reference, nnz) = direct(n, 25)?;
    let baseline = start.elapsed().as_secs_f64();
    let peak = reference.iter().map(|z| z.abs()).fold(0., f64::max);
    let error = bands
        .iter()
        .flatten()
        .zip(reference)
        .map(|(&a, b)| (a - b).abs())
        .fold(0., f64::max);
    eprintln!("M39 direct {baseline:.6}s nnz={nnz} matrix-free {elapsed:.6}s {stats:?} speedup={:.3} max_error={error:e}",baseline/elapsed);
    assert!(error <= 1e-9 * peak);
    if std::env::var_os("CI").is_none() {
        eprintln!("[TIMING_ENFORCED] m39_direct_parity_and_kill");
        assert!(baseline >= 3. * elapsed);
    } else {
        eprintln!("[TIMING_CI_REPORT] m39_direct_parity_and_kill");
    }
    Ok(())
}

fn shoot(c: &Circuit, workers: usize) -> Result<ForcedOrbit> {
    let sim = Simulator::new(
        c.clone(),
        Config {
            method: Method::TrBdf2,
            initial_step: 0.125,
            max_step: 0.125,
            adaptive: false,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        false,
    )?;
    ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: 1.,
            atol: 1e-10,
            rtol: 1e-8,
            max_newton: 8,
        },
    )
}

fn loop_circuit(n: usize, pumped: bool) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let q = b.node("n");
    b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
    b.resistor(p, GROUND, 1.);
    b.resistor(q, GROUND, 1.);
    b.vccs(p, GROUND, q, GROUND, 0.5);
    let fixed = if pumped {
        // Force the Tian experiments through the periodic boundary solve.
        let control = b.node("pump");
        b.voltage(control, GROUND, tone()?);
        b.device(Box::new(Pump([control, p], 0.25)));
        5
    } else {
        3
    };
    for i in fixed..n {
        let x = b.private_node();
        // Both tolerance endpoints keep the distribution fixed across sizes.
        let r = if pumped {
            1. + 0.001 * (2. * (i % 2) as f64 - 1.)
        } else {
            1.
        };
        b.resistor(x, GROUND, r);
        b.capacitor(x, GROUND, 1.);
        b.vccs(GROUND, x, q, GROUND, 0.25);
        b.vccs(p, GROUND, x, GROUND, 0.5 / n as f64);
    }
    b.build()
}

fn peak_kib() -> usize {
    std::fs::read_to_string("/proc/self/status")
        .unwrap_or_default()
        .lines()
        .find(|l| l.starts_with("VmHWM:"))
        .and_then(|l| l.split_whitespace().nth(1)?.parse().ok())
        .unwrap_or_default()
}

#[test]
fn m39_scaling_1k_50k() -> Result<()> {
    let large = std::env::var("M39_LARGE").as_deref() == Ok("1");
    let mut first = None;
    for n in [1000, 5000, 10000, 50000] {
        if n > 1000 && !large {
            break;
        }
        let mut run = |workers| -> Result<Vec<[u64; 2]>> {
            let start = Instant::now();
            let (c, hb) = mesh(n, n, workers)?;
            let plan = c.hb_pac_plan(&hb)?;
            let (pac, stats) = plan.pac_at_band(HZ, 0, &drive(n))?;
            let (pxf, pxf_stats) = plan.pxf_with_stats(HZ, (Node(1), GROUND))?;
            assert!((pac[K][1] - pxf.points[K].gains[0]).abs() < 1e-9 * pac[K][1].abs());
            let mut out: Vec<_> = pac.iter().flatten().copied().map(bits).collect();
            out.extend(
                pxf.points
                    .iter()
                    .flat_map(|p| p.gains.iter())
                    .copied()
                    .map(bits),
            );
            drop(plan);
            let sp = c.hb_sp_plan(&hb)?;
            let rows = sp.sweep_rows(&[HZ], &[0], &[1])?;
            assert!((rows[0].s[0][0] - pac[K][1] * 2.).abs() < 1e-9);
            out.extend(rows[0].s[0].iter().copied().map(bits));
            let full = sp.sweep_full(&[HZ], &[0])?;
            for (&a, &b) in rows[0].s[0].iter().zip(&full[0].s[1]) {
                assert!((a - b).abs() < 1e-9);
            }
            out.extend(full[0].s.iter().flatten().copied().map(bits));
            drop(sp);
            drop(c);
            let c = loop_circuit(n, true)?;
            let orbit = shoot(&c, workers)?;
            let report = orbit.pstb_with_workers(&[HZ, 0.5], "probe", workers)?;
            out.extend(report.points.iter().map(|p| bits(p.return_ratio)));
            out.extend(report.multipliers.into_iter().map(bits));
            out.extend(report.residuals.into_iter().map(|r| bits(Z::new(r, 0.))));
            let rss = peak_kib();
            let intervals = orbit.samples().count() - 1;
            let newton = orbit.newton_iterations();
            eprintln!("M39 n={n} workers={workers} PAC {stats:?} PXF {pxf_stats:?} PSP row {:?} full {:?} PSTB intervals={intervals} newton={newton} products={} nnz={} VmHWM={rss} KiB elapsed={:.3}s",rows[0].stats,full[0].stats,report.products,report.factor_nnz,start.elapsed().as_secs_f64());
            if cfg!(target_os = "linux") {
                assert!(rss > 0);
            }
            assert!(rss <= 32 * 1024 * 1024);
            let counts = [
                stats.iterations,
                pxf_stats.iterations,
                rows[0].stats.iterations,
                full[0].stats.iterations,
                report.products,
            ];
            for (count, &base) in counts.into_iter().zip(first.get_or_insert(counts).iter()) {
                assert!(count <= 2 * base);
            }
            Ok(out)
        };

        let serial = run(1)?;
        for workers in (if n == 1000 { 2 } else { 20 })..=20 {
            let parallel = run(workers)?;
            assert!(
                serial == parallel,
                "worker mismatch n={n} workers={workers}"
            );
        }
    }
    Ok(())
}

fn norm2(z: Z) -> f64 {
    z.re * z.re + z.im * z.im
}
fn relative(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs(), "{a:e} vs {b:e}");
}

#[test]
fn m39_pxf_rebuilds_modulated_pnoise() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, x, y] = ["pump", "x", "y"].map(|s| b.node(s));
    b.voltage(p, GROUND, tone()?);
    b.resistor(x, GROUND, 1.);
    b.resistor(y, GROUND, 2.);
    b.resistor(x, y, 3.);
    b.capacitor(x, GROUND, 0.12);
    b.device(Box::new(Pump([p, x], 0.35)));
    for (name, node) in [("id", x), ("ig", y)] {
        b.named_current(name, GROUND, node, Source::Dc(0.), Z::default())?;
    }
    let c = b.build()?;
    let hb = c.harmonic_balance(1., K)?;
    let plan = c.hb_pac_plan(&hb)?;
    let probe = (x, y);
    let xf = plan.pxf(HZ, probe)?;
    let shot = shoot(&c, 1)?;
    let sidebands = [-2, -1, 0, 1, 2];
    let shooting = shot.pxf(HZ, probe, &sidebands)?;
    for (j, node) in [x, y].into_iter().enumerate() {
        let mut rhs = vec![Z::default(); c.initial().len()];
        rhs[node.0].re = 1.;
        let peak = xf
            .points
            .iter()
            .map(|pt| pt.gains[j].abs())
            .fold(0., f64::max);
        for (i, pt) in xf.points.iter().enumerate() {
            let (response, _) = plan.pac_at_band(HZ, i as i32 - K as i32, &rhs)?;
            let h = response[K][x.0] - response[K][y.0];
            assert!((h - pt.gains[j]).abs() <= 1e-9 * peak);
        }
        let peak = shooting
            .points
            .iter()
            .map(|pt| pt.gains[j].abs())
            .fold(0., f64::max);
        for (&l, pt) in sidebands.iter().zip(&shooting.points) {
            let h = shot.pac(pt.frequency_hz, &rhs, probe, -l)?.sideband;
            assert!(
                (h - pt.gains[j]).abs() <= 1e-9 * peak,
                "{l} {h:?} {:?}",
                pt.gains[j]
            );
        }
    }

    // The eleventh pump harmonic lies outside the retained transfer
    // window. Its convolution must still enter the stationary noise fold.
    let amplitude = |t: f64| 1. + 0.5 * (TAU * t).cos() + 0.3 * (11. * TAU * t).cos();
    for hz in [HZ, 0.5] {
        let table = c.hb_noise_transfers(&hb, hz, probe)?;
        let limit = (hb.pnoise_sample_count() / 2) as i32;
        let folded = |r: i32, j: usize| {
            let mut h = Z::default();
            for (i, pt) in table.points.iter().enumerate() {
                let l = i as i32 - K as i32;
                let coefficient = match (r - l).abs() {
                    0 => 1.,
                    1 => 0.25,
                    11 => 0.15,
                    _ => 0.,
                };
                h += pt.gains[j] * coefficient;
            }
            h
        };
        for flicker in [false, true] {
            let psd = c
                .hb_pnoise(&hb, hz, probe, |t, _| {
                    let pwr = amplitude(t).powi(2);
                    let noise = if flicker {
                        NoiseSpectrum::Flicker(PowerLaw { pwr, exp: 1. })
                    } else {
                        NoiseSpectrum::White(pwr)
                    };
                    Ok(vec![NoiseSource::between(x, GROUND, noise)])
                })?
                .output_psd;
            let density = |f: f64| if flicker { 1. / f.abs() } else { 1. };
            let rebuilt: f64 = (1 - limit..limit)
                .map(|r| norm2(folded(r, 0)) * density(hz + r as f64))
                .sum();
            relative(rebuilt, psd);
            let wrong: f64 = table
                .points
                .iter()
                .map(|pt| norm2(pt.gains[0]) * 1.17 * density(pt.frequency_hz))
                .sum();
            assert!((wrong - psd).abs() > 1e-3 * psd);
        }
        let pair = c.hb_pnoise(&hb, hz, probe, |t, _| {
            Ok(vec![NoiseSource {
                rows: vec![],
                spectrum: NoiseSpectrum::DrainGate(zams_osdi::DrainGate {
                    drain: x.0 as u32,
                    gate: y.0 as u32,
                    source: zams_osdi::abi::GROUND,
                    drain_amplitude: amplitude(t),
                    gate_amplitude: amplitude(t),
                    tau: 1. / TAU,
                }),
            }])
        })?;
        let rebuilt: f64 = (1 - limit..limit)
            .map(|r| {
                let f = hz + r as f64;
                norm2(folded(r, 0) + folded(r, 1) * Z::new(0., f / f.hypot(1.)))
            })
            .sum();
        relative(rebuilt, pair.output_psd);
        // Landmine 5 retains drain/gate coherence but drops modulation.
        let stationary: f64 = table
            .points
            .iter()
            .map(|pt| {
                let f = pt.frequency_hz;
                1.17 * norm2(pt.gains[0] + pt.gains[1] * Z::new(0., f / f.hypot(1.)))
            })
            .sum();
        assert!((stationary - pair.output_psd).abs() > 0.01 * pair.output_psd);
    }
    Ok(())
}

#[test]
fn m39_sparse_hb_floating_and_fast_charge() -> Result<()> {
    // Exercise the sparse HB certificate above both the charge and step
    // limits. The additional passive sections do not alter the probe.
    let mut large = CircuitBuilder::new();
    let pump = large.node("pump");
    large.voltage(pump, GROUND, tone()?);
    let mut readout = GROUND;
    for i in 0..1024 {
        let node = large.private_node();
        large.resistor(node, GROUND, 1.);
        if i < 257 {
            large.capacitor(node, GROUND, 1.);
        }
        if i == 0 {
            readout = node;
            large.device(Box::new(Pump([pump, node], 0.2)));
        }
    }
    // A dependent pair of charge rows and a time constant of 0.1 us.
    let a = large.private_node();
    let b = large.private_node();
    large.resistor(a, GROUND, 1.);
    large.resistor(b, GROUND, 1.);
    large.capacitor(a, b, 1.);
    let fast = large.private_node();
    large.resistor(fast, GROUND, 1.);
    large.capacitor(fast, GROUND, 1e-7);
    let large = large.build()?;
    let orbit = large.harmonic_balance(1., 3)?;
    let noise = large.hb_pnoise(&orbit, HZ, readout, |_, _| {
        Ok(vec![NoiseSource::between(
            readout,
            GROUND,
            NoiseSpectrum::White(1.),
        )])
    })?;
    assert!(noise.output_psd > 0. && noise.output_psd.is_finite());

    Ok(())
}

#[test]
fn m39_clamped_reversing_diode() -> Result<()> {
    // A clamped reversing diode has unit branch-current transfer.
    // Integrate |exp(sin(t))-1| analytically across both half cycles.
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let branch = b.voltage(d, GROUND, tone()?);
    b.diode(d, GROUND, 1e-12, 1.);
    b.named_current("shot", GROUND, d, Source::Dc(0.), Z::default())?;
    let c = b.build()?;
    let hb = c.harmonic_balance(1., 19)?;
    let mut term = 1.;
    let mut sum = term;
    for i in 1..=12 {
        term /= f64::from(2 * i + 1).powi(2);
        sum += term;
    }
    for hz in [HZ, 0.5] {
        let h = c.hb_noise_transfers(&hb, hz, (branch, GROUND))?;
        let measured = c.hb_pnoise(&hb, hz, branch, |_, bias| {
            Ok(c.diode_white_noise(0, bias)
                .map(|(p, n, s)| NoiseSource::between(p, n, NoiseSpectrum::White(s)))
                .collect())
        })?;
        relative(
            measured.output_psd,
            norm2(h.points[19].gains[0]) * 2. * 1.602176634e-19 * 1e-12 * 4. / TAU * sum,
        );
    }
    Ok(())
}

#[test]
fn m39_pstb_cap_straddle() -> Result<()> {
    let grid = [0., 0.125, 0.25, 1.];
    for n in [63, 64, 65, 1000] {
        let c = loop_circuit(n, false)?;
        let reference = c.stb_sweep(&grid, "probe", &Backend::Auto)?;
        let orbit = shoot(&c, 1)?;
        let r = orbit.pstb(&grid, "probe")?;
        for (a, b) in r.points.iter().zip(reference) {
            assert!((a.return_ratio - b.return_ratio).abs() <= 1e-9);
        }
        assert_eq!(r.complete, n <= 64);
        assert_eq!(r.multipliers.len(), if r.complete { n } else { 8 });
        if !r.complete {
            assert_eq!(r.residuals.len(), 8);
            assert!(r.residuals.iter().all(|&x| x <= 1e-9));
            assert!(r.multipliers.iter().all(|z| z.abs() > 0.3));
        }
    }
    // Four oscillatory RC pairs, including one nearly lossless pair.
    for n in [63, 64, 65] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let q = b.node("q");
        b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
        b.resistor(p, GROUND, 1.);
        b.resistor(q, GROUND, 1.);
        for i in 0..4 {
            let a = b.private_node();
            let z = b.private_node();
            for v in [a, z] {
                b.resistor(v, GROUND, if i == 0 { 1e8 } else { 2. + i as f64 });
                b.capacitor(v, GROUND, 1.);
            }
            let w = 0.03 + 0.2 * i as f64;
            b.vccs(a, GROUND, z, GROUND, w);
            b.vccs(GROUND, z, a, GROUND, w);
        }
        for _ in 11..n {
            let v = b.private_node();
            b.resistor(v, GROUND, 1.);
        }
        let orbit = shoot(&b.build()?, 1)?;
        let r = orbit.pstb(&[], "probe")?;
        let mut modes = orbit.leading_floquet()?;
        assert_eq!(modes.len(), 8);
        assert!(modes.iter().all(|z| z.im.abs() > 0.01));
        assert!((modes[0].abs() - 1.).abs() < 1e-6);
        for &mu in r.multipliers.iter().filter(|z| z.abs() >= 1e-6) {
            let j = (0..modes.len())
                .min_by(|&a, &b| (mu - modes[a]).abs().total_cmp(&(mu - modes[b]).abs()))
                .unwrap();
            let other = modes.swap_remove(j);
            let ratio = mu / other;
            assert!(ratio.im.atan2(ratio.re).to_degrees().abs() <= 1.);
            assert!((mu - other).abs() <= 1e-9);
        }
        assert!(modes.is_empty());
    }
    // A dense cluster near unity cannot be certified in 96 products.
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let q = b.node("q");
    b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
    b.resistor(p, GROUND, 1.);
    b.resistor(q, GROUND, 1.);
    for i in 0..512 {
        let v = b.private_node();
        b.capacitor(v, GROUND, 1.);
        b.resistor(v, GROUND, 1e5 / (1. + i as f64));
    }
    let orbit = shoot(&b.build()?, 1)?;
    let err = orbit.pstb(&[], "probe").unwrap_err();
    assert!(
        matches!(err, zams_solve::api::AmsError::FloquetUnresolved(_)),
        "{err}"
    );
    assert!(err.to_string().contains("96 products"));
    let noise = orbit.pnoise(
        HZ,
        p,
        zams_solve::floquet::NoiseReadout::TimeAverage,
        |_, _| Ok(vec![]),
    );
    assert!(matches!(
        noise,
        Err(zams_solve::api::AmsError::FloquetUnresolved(_))
    ));
    eprintln!("M39 cluster {err}");
    Ok(())
}

#[test]
fn m39_probe_refusal() -> Result<()> {
    for growing in [true, false] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let q = b.node("n");
        let x = b.node("internal");
        b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
        b.resistor(p, GROUND, 1.);
        b.resistor(q, GROUND, 1.);
        b.resistor(x, GROUND, 1.);
        b.capacitor(x, GROUND, 1.);
        b.capacitor(x, p, 0.1);
        b.vccs(GROUND, x, q, GROUND, 0.5);
        b.vccs(p, GROUND, x, GROUND, 1.);
        b.vccs(GROUND, x, x, GROUND, if growing { 1.25 } else { 0.75 });
        let orbit = shoot(&b.build()?, 1)?;
        let r = orbit.pstb(&[HZ], "probe");
        if growing {
            assert!(
                matches!(r, Err(zams_solve::api::AmsError::UnstableProbeRemainder)),
                "{r:?}"
            );
        } else {
            assert!(r?.points[0].return_ratio.is_finite());
        }
    }
    Ok(())
}

#[test]
fn m39_reversing_rc_diode() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, d] = ["pump", "d"].map(|s| b.node(s));
    b.voltage(p, GROUND, tone()?);
    b.resistor(p, d, 1.);
    b.capacitor(d, GROUND, 0.08);
    b.diode(d, GROUND, 0.25, 0.25);
    b.named_current("shot", GROUND, d, Source::Dc(0.), Z::default())?;
    let c = b.build()?;
    const ORDER: usize = 19;
    let hb = c.harmonic_balance(1., ORDER)?;
    for hz in [HZ, 0.5] {
        let h = c.hb_noise_transfers(&hb, hz, (d, GROUND))?;
        assert!(h.points[ORDER + 1].gains[0].abs() > 0.01 * h.points[ORDER].gains[0].abs());
        let measured = c
            .hb_pnoise(&hb, hz, d, |_, bias| {
                Ok(c.diode_white_noise(0, bias)
                    .map(|(p, n, s)| NoiseSource::between(p, n, NoiseSpectrum::White(s)))
                    .collect())
            })?
            .output_psd;
        // Independent midpoint quadrature resolves the two cusps of |I|.
        // Synthesize the real orbit and the complex PXF envelope by Horner.
        const N: usize = 1 << 17;
        let (mut average, mut weighted) = (0., 0.);
        let mut signs = [false; 2];
        for i in 0..N {
            let theta = TAU * (i as f64 + 0.5) / N as f64;
            let z = Z::new(theta.cos(), theta.sin());
            let ac = hb.harmonics[1..]
                .iter()
                .rev()
                .fold(Z::default(), |a, v| (a + v[d.0]) * z);
            let v = hb.harmonics[0][d.0].re + 2. * ac.re;
            signs[usize::from(v > 0.)] = true;
            let density = 2. * 1.602176634e-19 * 0.25 * (v / 0.25).exp_m1().abs();
            // The common phase exp(-i K theta) cancels in the power.
            let envelope = h
                .points
                .iter()
                .fold(Z::default(), |a, pt| a * z + pt.gains[0]);
            weighted += density * norm2(envelope);
            average += density;
        }
        assert_eq!(signs, [true; 2]);
        relative(weighted / N as f64, measured);
        let stationary =
            average / N as f64 * h.points.iter().map(|pt| norm2(pt.gains[0])).sum::<f64>();
        assert!((stationary - measured).abs() > 0.01 * measured);
    }
    Ok(())
}

#[test]
fn m39_shooting_spread() -> Result<()> {
    for (n, spread) in [(200, 0.01), (400, 0.01), (1000, 0.001)] {
        let mut b = CircuitBuilder::new();
        let [p, q] = ["p", "n"].map(|s| b.node(s));
        b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
        b.resistor(p, GROUND, 1.);
        b.resistor(q, GROUND, 1.);
        for i in 0..n - 3 {
            let x = b.private_node();
            let r = 1. + spread * (2. * i as f64 / (n - 4) as f64 - 1.);
            b.resistor(x, GROUND, r);
            b.capacitor(x, GROUND, 1.);
            b.vccs(GROUND, x, q, GROUND, 0.25);
            b.vccs(p, GROUND, x, GROUND, 0.5 / n as f64);
        }
        let orbit = shoot(&b.build()?, 1)?;
        let report = orbit.pstb(&[HZ], "probe")?;
        assert!((0.36..0.38).contains(&report.multipliers[0].abs()));
        if report.complete {
            assert!(n <= 512);
            assert_eq!(report.multipliers.len(), n);
            assert!(report.residuals.is_empty());
        } else {
            assert_eq!(report.residuals.len(), 8);
            assert!(report.residuals.iter().all(|&x| x <= 1e-9));
        }
        eprintln!(
            "M39 spread n={n} complete={} products={}",
            report.complete, report.products
        );
        let noise = orbit.pnoise(
            HZ,
            p,
            zams_solve::floquet::NoiseReadout::TimeAverage,
            |_, _| {
                Ok(vec![NoiseSource::between(
                    p,
                    GROUND,
                    NoiseSpectrum::White(1.),
                )])
            },
        )?;
        assert!(noise > 0. && noise.is_finite());
    }
    Ok(())
}

#[test]
fn m39_miller_amplifier_shared_supply() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [vdd, p, q, mid, x] = ["vdd", "out", "in", "mid", "independent"].map(|s| b.node(s));
    b.voltage(vdd, GROUND, Source::Dc(1.));
    b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
    b.resistor(q, GROUND, 1.);
    b.resistor(mid, vdd, 1.);
    b.resistor(p, vdd, 1.);
    b.vccs(GROUND, mid, q, GROUND, 2.);
    b.vccs(p, GROUND, mid, GROUND, 2.);
    b.capacitor(mid, p, 0.2);
    b.capacitor(p, GROUND, 0.1);
    // Negative conductance relative to the same ideal supply.
    b.resistor(x, vdd, 1.);
    b.vccs(vdd, x, x, vdd, 1.25);
    b.capacitor(x, GROUND, 1.);
    let c = b.build()?;
    let grid = [0., HZ, 0.5];
    let expected = c.stb_sweep(&grid, "probe", &Backend::Auto)?;
    let report = shoot(&c, 1)?.pstb(&grid, "probe")?;
    assert!((report.multipliers[0].abs() - 0.25_f64.exp()).abs() < 1e-4);
    for (point, reference) in report.points.iter().zip(expected) {
        assert!((point.return_ratio - reference.return_ratio).abs() < 1e-9);
    }
    Ok(())
}

#[test]
fn m39_nonnormal_shooting_cannot_hide_marginal_or_growing_mode() -> Result<()> {
    for growth in [-1e-12, 0.02] {
        let mut b = CircuitBuilder::new();
        let [p, q, x] = ["p", "n", "x"].map(|s| b.node(s));
        b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
        b.resistor(p, GROUND, 1.);
        b.resistor(q, GROUND, 1.);
        b.capacitor(x, GROUND, 1.);
        b.vccs(GROUND, x, x, GROUND, growth);
        for i in 0..996 {
            let y = b.private_node();
            b.resistor(y, GROUND, 1.);
            b.capacitor(y, GROUND, 1.);
            // Unilateral gain changes the eigenvectors but leaves the
            // independent pole at x unchanged.
            if i == 0 {
                b.vccs(GROUND, y, x, GROUND, 100.);
            }
        }
        let orbit = shoot(&b.build()?, 1)?;
        let result = orbit.pnoise(
            HZ,
            p,
            zams_solve::floquet::NoiseReadout::TimeAverage,
            |_, _| Ok(vec![]),
        );
        let err = result.unwrap_err();
        assert!(
            err.to_string().contains("stable orbit") || err.to_string().contains("undecidable"),
            "{err}"
        );
    }
    Ok(())
}

// A driven readout forces mesh refinement even when the added stage is LTI.
// Each stage is outside the readout path but still affects orbit stability.
fn sparse_hb_stage(stage: impl FnOnce(&mut CircuitBuilder, Node, Node)) -> Result<f64> {
    hb_stage(257, stage)
}

fn hb_stage(loads: usize, stage: impl FnOnce(&mut CircuitBuilder, Node, Node)) -> Result<f64> {
    let mut b = CircuitBuilder::new();
    let [pump, readout, vdd] = ["pump", "readout", "vdd"].map(|s| b.node(s));
    b.voltage(pump, GROUND, tone()?);
    b.voltage(vdd, GROUND, Source::Dc(1.));
    b.device(Box::new(Pump([pump, readout], 0.2)));
    for i in 0..loads {
        let x = if i == 0 { readout } else { b.private_node() };
        // The supply would join all these loads into a single large block
        // if its voltage and unused branch current were not eliminated.
        b.resistor(x, if i == 0 { GROUND } else { vdd }, 1.);
        b.capacitor(x, GROUND, 1.);
    }
    stage(&mut b, vdd, pump);
    let c = b.build()?;
    let hb = c.harmonic_balance(1., 3)?;
    Ok(c.hb_pnoise(&hb, HZ, readout, |_, _| {
        Ok(vec![NoiseSource::between(
            readout,
            GROUND,
            NoiseSpectrum::White(1.),
        )])
    })?
    .output_psd)
}

#[test]
fn m39_sparse_hb_supply_charge() -> Result<()> {
    for floating in [true, false] {
        let psd = sparse_hb_stage(|b, vdd, _| {
            let a = b.private_node();
            b.resistor(a, vdd, 1.);
            if floating {
                let z = b.private_node();
                b.resistor(z, vdd, 1.);
                b.capacitor(a, z, 1.);
            } else {
                b.capacitor(a, GROUND, 1e-7);
            }
        })?;
        assert!(psd > 0. && psd.is_finite());
    }
    Ok(())
}

#[test]
fn m39_sparse_hb_miller_and_fast_gm() -> Result<()> {
    for (miller, pumped) in [(true, false), (false, false), (true, true), (false, true)] {
        let psd = sparse_hb_stage(|b, _, pump| {
            let a = b.private_node();
            let z = b.private_node();
            b.resistor(a, GROUND, 1.);
            b.resistor(z, GROUND, 1.);
            b.vccs(z, GROUND, a, GROUND, 4.);
            if pumped {
                b.device(Box::new(Pump([pump, a], 0.1)));
            }
            // At zero pump the Miller determinant is 1 + 6sC.
            // With two grounded capacitors the poles are (-1 +/- 4i)/C.
            if miller {
                b.capacitor(a, z, 0.2);
            } else {
                b.vccs(GROUND, a, z, GROUND, 4.);
                b.capacitor(a, GROUND, 1e-7);
                b.capacitor(z, GROUND, 1e-7);
            }
        })?;
        assert!(psd > 0. && psd.is_finite());
    }
    Ok(())
}

#[test]
fn m39_sparse_hb_rejects_fast_growing_pole_on_slow_block() {
    // At 1 Hz the fast pole maps within roundoff of an algebraic zero.
    // det(G) = (1 + g)(g - 3) - g² < 0 for coupling conductance g,
    // so the two grounded capacitors give poles of opposite sign.
    for (resistance, cap) in [(1., 3e-15), (10., 1e-14)] {
        let err = sparse_hb_stage(|b, _, _| {
            let slow = b.private_node();
            let fast = b.private_node();
            b.resistor(slow, GROUND, 1.);
            b.capacitor(slow, GROUND, 1.);
            b.resistor(slow, fast, resistance);
            b.vccs(GROUND, fast, fast, GROUND, 3.);
            b.capacitor(fast, GROUND, cap);
        })
        .unwrap_err();
        assert!(err.to_string().contains("stable orbit"), "{err}");
    }
}

#[test]
fn m39_hb_rejects_pumped_fast_growth() {
    // The 0.1 S pump cannot change the sign of either pole. Exercise
    // both dense and sparse pencils with either diagonal modulated.
    for loads in [257, 1] {
        for cap in [1e-16, 1e-20] {
            for pump_fast in [false, true] {
                let err = hb_stage(loads, |b, _, pump| {
                    let slow = b.private_node();
                    let fast = b.private_node();
                    b.resistor(slow, GROUND, 1.);
                    b.capacitor(slow, GROUND, 1.);
                    b.resistor(slow, fast, 1.);
                    b.vccs(GROUND, fast, fast, GROUND, 3.);
                    b.capacitor(fast, GROUND, cap);
                    b.device(Box::new(Pump(
                        [pump, if pump_fast { fast } else { slow }],
                        0.1,
                    )));
                })
                .unwrap_err();
                assert!(err.to_string().contains("non-decaying"), "{err}");
            }
        }
    }
}

#[test]
fn m39_hb_rejects_fast_growth_masked_by_floating_cap() {
    // det(G + s C) = cap*s² + (cap - 1)*s - 2. The positive root
    // approaches 1/cap even though both rows of C have O(1) entries.
    for loads in [257, 1] {
        for cap in [1e-14, 3e-15, 1e-20] {
            let err = hb_stage(loads, |b, _, _| {
                let a = b.private_node();
                let z = b.private_node();
                b.resistor(a, GROUND, 1.);
                b.resistor(z, GROUND, 1.);
                b.vccs(GROUND, z, z, GROUND, 3.);
                b.capacitor(a, z, 1.);
                b.capacitor(z, GROUND, cap);
            })
            .unwrap_err();
            let msg = err.to_string();
            assert!(
                msg.contains("stable orbit") || msg.contains("non-decaying"),
                "{err}"
            );
        }
    }
}

#[test]
fn m39_sparse_hb_rejects_growing_and_unresolved_supply_modes() {
    for (gm, cap) in [(1.02, 1.), (1.02, 1e-7), (1. - 1e-12, 1.)] {
        let err = sparse_hb_stage(|b, vdd, _| {
            let x = b.private_node();
            b.resistor(x, vdd, 1.);
            b.vccs(vdd, x, x, vdd, gm);
            b.capacitor(x, GROUND, cap);
        })
        .unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("stable orbit")
                || msg.contains("undecidable")
                || msg.contains("non-decaying"),
            "{err}"
        );
    }
}

#[test]
fn m39_shooting_spread_resolved_leader() -> Result<()> {
    const N: usize = 1000;
    for growth in [-0.005_f64, 0.02] {
        let mut b = CircuitBuilder::new();
        let [p, q, vdd, x] = ["p", "n", "vdd", "x"].map(|s| b.node(s));
        b.named_voltage("probe", p, q, Source::Dc(0.), Z::default())?;
        b.voltage(vdd, GROUND, Source::Dc(1.));
        b.resistor(p, vdd, 1.);
        b.resistor(q, GROUND, 1.);
        b.resistor(x, vdd, 1.);
        b.vccs(vdd, x, x, vdd, 1. + growth);
        b.capacitor(x, GROUND, 1.);
        for i in 0..N - 6 {
            let y = b.private_node();
            let r = 1. + 0.001 * (2. * i as f64 / (N - 7) as f64 - 1.);
            b.resistor(y, GROUND, r);
            b.capacitor(y, GROUND, 1.);
            b.vccs(GROUND, y, q, GROUND, 0.25);
            b.vccs(p, GROUND, y, GROUND, 0.5 / N as f64);
        }
        let orbit = shoot(&b.build()?, 1)?;
        let report = orbit.pstb(&[HZ], "probe")?;
        assert!(!report.complete);
        assert_eq!(report.residuals.len(), 8);
        eprintln!(
            "M39 growth={growth} leader={:?} products={}",
            report.multipliers[0], report.products
        );
        assert!((report.multipliers[0] - Z::new(growth.exp(), 0.)).abs() < 1e-7);
        assert!(report.residuals.iter().all(|&r| r <= 1e-9));
        let noise = orbit.pnoise(
            HZ,
            p,
            zams_solve::floquet::NoiseReadout::TimeAverage,
            |_, _| {
                Ok(vec![NoiseSource::between(
                    p,
                    GROUND,
                    NoiseSpectrum::White(1.),
                )])
            },
        );
        if growth < 0. {
            let psd = noise?;
            assert!(psd > 0. && psd.is_finite());
        } else {
            let err = noise.unwrap_err();
            assert!(err.to_string().contains("stable orbit"), "{err}");
        }
    }
    Ok(())
}
