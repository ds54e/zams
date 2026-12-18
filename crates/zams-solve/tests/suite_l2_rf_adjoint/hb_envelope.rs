//! Slow-time dynamics, fast-phase reconstruction, and deterministic replay.
use std::{f64::consts::TAU, sync::Arc};
use zams_solve::{passive::PassiveModel, Complex64 as Z, *};

const F0: f64 = 1_048_576.;
const T: f64 = 1. / F0;
const DT: f64 = 2. * T;

fn sine(bias: f64, amplitude: f64) -> Source {
    Source::Analytic(AnalyticWaveform::parse("sin", &[bias, amplitude, F0], T / 128., T).unwrap())
}

fn exp(z: Z) -> Z {
    let (s, c) = z.im.sin_cos();
    Z::new(c, s) * z.re.exp()
}

#[test]
fn tiny_carrier_over_dc_follows_drive_and_charge_history() -> Result<()> {
    for (cap, amplitude, on) in [(0., 2e-15, 1.), (DT, 2e-15, 1.), (DT, 2., 1e-15)] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.current(GROUND, out, sine(1., amplitude));
        b.resistor(out, GROUND, 1.);
        if cap > 0. {
            b.capacitor(out, GROUND, cap);
        }
        let gains = [0., on, -0.5 * on, 0., 0.];
        let frames = b.build()?.hb_envelope(F0, 1, DT, &gains)?;
        let (mut prev, mut older) = (Z::default(), Z::default());
        for (frame, gain) in frames.iter().zip(gains) {
            let beta = cap / (2. * DT);
            let expected = (Z::new(0., -0.5 * amplitude * gain) + (prev * 4. - older) * beta)
                / Z::new(1. + 3. * beta, TAU * F0 * cap);
            let actual = frame.harmonics[1][out.0];
            assert!(
                (actual - expected).abs() <= 1e-27,
                "{actual:?} vs {expected:?}"
            );
            (prev, older) = (expected, prev);
        }
    }
    Ok(())
}

#[test]
fn modulated_damped_rlc_matches_continuous_envelope() -> Result<()> {
    // Parallel RLC, with poles -gamma +/- j*omega. From zero state, drive
    // with (1-cos(gamma*tau))*sin(omega*t), including both sidebands.
    let omega = TAU * F0;
    let gamma = 1. / (1024. * DT);
    let cap = 0.5 / gamma;
    let inductance = 1. / (cap * (omega * omega + gamma * gamma));
    let mut b = CircuitBuilder::new();
    let out = b.node("tank");
    b.current(GROUND, out, sine(0., 1.));
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, cap);
    let coil = b.inductor(out, GROUND, inductance);
    let gains: Vec<_> = (0..=2048)
        .map(|n| 1. - (gamma * DT * n as f64).cos())
        .collect();
    let trace = b.build()?.hb_envelope(F0, 1, DT, &gains)?;

    // Convolve each drive exponential with each residue of the physical
    // impedances V/I=s/[C(s-p)(s-p*)], IL/I=1/[LC(s-p)(s-p*)].
    let mut peak = [0_f64; 2];
    let mut error = [0_f64; 2];
    for (n, frame) in trace.iter().enumerate() {
        let t = n as f64 * DT;
        let mut expected = [Z::default(); 2];
        for pole in [Z::new(-gamma, omega), Z::new(-gamma, -omega)] {
            let lambda = pole - Z::new(0., omega);
            let mut integral = Z::default();
            for (offset, weight) in [(0., 1.), (gamma, -0.5), (-gamma, -0.5)] {
                let s = Z::new(0., offset);
                integral += (exp(s * t) - exp(lambda * t)) / (s - lambda) * weight;
            }
            let common = Z::new(0., -0.5) * integral / ((pole - pole.conj()) * cap);
            expected[0] += common * pole;
            expected[1] += common * inductance.recip();
        }
        for (j, node) in [out, coil].into_iter().enumerate() {
            peak[j] = peak[j].max(expected[j].abs());
            error[j] = error[j].max((frame.harmonics[1][node.0] - expected[j]).abs());
        }
    }
    for (name, (error, peak)) in ["tank voltage", "inductor current"]
        .into_iter()
        .zip(error.into_iter().zip(peak))
    {
        let relative = error / peak;
        eprintln!("RLC {name} peak-normalized error {relative:e}");
        assert!(relative <= 1e-6, "{name}: {relative:e}");
    }
    Ok(())
}

#[test]
fn rectified_charge_drives_the_dc_branch_current() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let branch = b.voltage(gate, GROUND, sine(2., 1.));
    let beta = 7e-8;
    b.nonlinear_capacitor(NonlinearCapacitor::new(gate, GROUND, 1e-7, beta));
    let gains = [0.2, 0.4, 0.9, 0.35, 0., 0.];
    let trace = b.build()?.hb_envelope(F0, 3, DT, &gains)?;
    // Mean of beta*(2 + A*sin(phi))^3 varies by 3*beta*A^2.
    let charge_change = |a: f64, b: f64| 3. * beta * (a * a - b * b);
    for n in 1..trace.len() {
        let expected = -(3. * charge_change(gains[n], gains[n - 1])
            - charge_change(gains[n - 1], gains[n.saturating_sub(2)]))
            / (2. * DT);
        let current = trace[n].harmonics[0][branch.0];
        assert!(
            (current.re - expected).abs() < 1e-12,
            "step {n}: {current:?} vs {expected}"
        );
    }
    Ok(())
}

struct FixedCharge([Node; 2]);
impl DeviceEval for FixedCharge {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn evaluate(&self, _: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
        // This constant is large enough that 3*q - 4*q + q loses a whole
        // coulomb. Its two exact pairwise differences are both zero.
        let q = (2_f64).powi(52) + 1.;
        stamp.q.copy_from_slice(&[q, -q]);
        EvalFlags::default()
    }
}

fn same_bits(a: &HarmonicBalance, b: &HarmonicBalance) {
    assert_eq!(a.harmonics.len(), b.harmonics.len());
    for (a, b) in a.harmonics.iter().zip(&b.harmonics) {
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(b) {
            assert_eq!(
                [a.re.to_bits(), a.im.to_bits()],
                [b.re.to_bits(), b.im.to_bits()]
            );
        }
    }
}

#[test]
fn stationary_rf_orbit_has_zero_drift_with_static_bias_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let drive = b.node("drive");
    let out = b.node("out");
    b.voltage(drive, GROUND, sine(0.5, 0.2));
    b.resistor(drive, out, 100.);
    b.device(Box::new(FixedCharge([out, GROUND])));
    b.nonlinear_capacitor(NonlinearCapacitor::new(drive, GROUND, 2e-9, 3e-10));
    let circuit = b.build()?;
    let initial = circuit.harmonic_balance(F0, 3)?;
    for frame in circuit.hb_envelope(F0, 3, DT, &[1.; 24])? {
        same_bits(&frame, &initial);
    }
    Ok(())
}

fn amplifier(source: Source) -> Result<(Circuit, Node)> {
    // Common-source RF stage. A bypassed source resistor stores the
    // rectified bias throughout the burst and its decay.
    let mut b = CircuitBuilder::new();
    let [rail, drain, gate, source_node] = ["rail", "drain", "gate", "source"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(3.));
    b.voltage(gate, GROUND, source);
    b.resistor(rail, drain, 2200.);
    b.resistor(source_node, GROUND, 680.);
    b.capacitor(source_node, GROUND, 12. * DT / 680.);
    b.capacitor(drain, GROUND, 18e-12);
    b.mos1(Mos1::new(MosType::Nmos, drain, gate, source_node, GROUND));
    Ok((b.build()?, drain))
}

fn burst(t: f64) -> f64 {
    let duration = 48. * DT;
    if t < duration {
        0.5 * (1. - (TAU * t / duration).cos())
    } else {
        0.
    }
}

#[test]
fn modulated_pa_burst_vs_transient_and_parallel_replay() -> Result<()> {
    let (c, drain) = amplifier(sine(1.1, 0.35))?;
    let gains: Vec<_> = (0..=64).map(|n| burst(n as f64 * DT)).collect();
    let k = 12;
    c.set_osdi_workers(1);
    let frames = c.hb_envelope(F0, k, DT, &gains)?;
    c.set_osdi_workers(20);
    let parallel = c.hb_envelope(F0, k, DT, &gains)?;
    assert_eq!(frames.len(), gains.len());
    assert_eq!(parallel.len(), frames.len());
    for (a, b) in frames.iter().zip(&parallel) {
        same_bits(a, b);
    }

    // Independently drive .tran with the physical modulated carrier. Compare
    // across all carrier phases during attack, peak, release and bias recovery.
    let per_step = 512;
    let dt = DT / per_step as f64;
    let count = (gains.len() - 1) * per_step;
    let source = Source::Pwl(
        (0..=count)
            .map(|n| {
                let t = n as f64 * dt;
                (t, 1.1 + 0.35 * burst(t) * (TAU * F0 * t).sin())
            })
            .collect(),
    );
    let (c, out) = amplifier(source)?;
    let mut tran = Simulator::new(
        c,
        Config {
            method: Method::SpiceTrap,
            adaptive: false,
            max_step: dt,
            initial_step: dt,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let bias = tran.x[out.0];
    let mut peak = 0_f64;
    let mut error = 0_f64;
    for n in 1..=count {
        let t = n as f64 * dt;
        tran.advance(t)?;
        let left = (n - 1) / per_step;
        let fraction = (n - left * per_step) as f64 / per_step as f64;
        let mut voltage = 0.;
        for h in 0..=k {
            let a = frames[left].harmonics[h][drain.0];
            let b = frames[left + 1].harmonics[h][drain.0];
            let coefficient = a + (b - a) * fraction;
            voltage += if h == 0 {
                coefficient.re
            } else {
                2. * (coefficient * exp(Z::new(0., TAU * F0 * t * h as f64))).re
            };
        }
        error = error.max((voltage - tran.x[out.0]).abs());
        peak = peak.max((tran.x[out.0] - bias).abs());
    }
    assert!(peak > 0.3);
    assert!(frames[24].harmonics[2][drain.0].abs() > 0.005);
    eprintln!("PA burst peak-normalized waveform error {:e}", error / peak);
    assert!(error / peak <= 0.01);
    Ok(())
}

#[test]
fn rejects_invalid_grids_and_each_distributed_element() -> Result<()> {
    let (c, _) = amplifier(sine(1.1, 0.2))?;
    for dt in [0., -DT, f64::INFINITY, f64::NAN, DT.next_down()] {
        let err = c.hb_envelope(F0, 3, dt, &[1.]).unwrap_err();
        assert!(err.to_string().contains("1/(2*dtau)"), "{dt}: {err}");
    }
    for gains in [&[][..], &[0., f64::NAN], &[f64::INFINITY]] {
        let err = c.hb_envelope(F0, 3, DT, gains).unwrap_err();
        assert!(err.to_string().contains("drive gains"), "{gains:?}: {err}");
    }
    for kind in ["tline", "delay tap", "passive channel"] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.voltage(p, GROUND, sine(0., 1.));
        b.resistor(n, GROUND, 50.);
        match kind {
            "tline" => {
                b.tline(Tline {
                    p1: p,
                    n1: GROUND,
                    p2: n,
                    n2: GROUND,
                    z0: 50.,
                    td: T / 8.,
                })?;
            }
            "delay tap" => {
                b.delay_tap(T / 8.)?;
            }
            _ => {
                let model = PassiveModel::from_modes(vec![0., 0.], vec![0., 1., 1., 0.], vec![])?;
                b.passive_nport(&[(p, GROUND, 50.), (n, GROUND, 50.)], Arc::new(model))?;
            }
        }
        let err = b.build()?.hb_envelope(F0, 3, DT, &[1.]).unwrap_err();
        assert!(
            err.to_string().contains("distributed or delay"),
            "{kind}: {err}"
        );
    }
    Ok(())
}

fn adaptive_options(h: f64, atol: f64) -> EnvelopeOptions {
    EnvelopeOptions {
        initial_step: h,
        min_step: DT / 128.,
        max_step: h,
        atol,
        rtol: 0.,
    }
}

fn check_mesh(trace: &EnvelopeTrace, stop: f64, corners: &[f64]) {
    assert_eq!(trace.times.first(), Some(&0.));
    assert_eq!(trace.times.last(), Some(&stop));
    assert_eq!(trace.points.len(), trace.times.len());
    assert_eq!(trace.work.outer_steps + 1, trace.times.len());
    assert!(trace.times.windows(2).all(|p| p[1] > p[0]));
    for w in trace.times.windows(3) {
        let r = (w[2] - w[1]) / (w[1] - w[0]);
        assert!(
            r > 0. && (corners.contains(&w[1]) || r <= 2.),
            "{w:?}, r={r}"
        );
    }
}

#[test]
fn adaptive_rlc_refinement_is_second_order() -> Result<()> {
    // Drive a parallel RLC with a linear ramp on [0,stop]. Its two poles
    // give an independent closed form for both MNA storage variables.
    let omega = TAU * F0;
    let stop = 2048. * DT;
    let gamma = 2. / stop;
    let cap = 0.5 / gamma;
    let inductance = 1. / (cap * (omega * omega + gamma * gamma));
    let mut b = CircuitBuilder::new();
    let v = b.node("tank");
    b.current(GROUND, v, sine(0., 1.));
    b.resistor(v, GROUND, 1.);
    b.capacitor(v, GROUND, cap);
    let i = b.inductor(v, GROUND, inductance);
    let c = b.build()?;
    let ramp = Source::Pwl(vec![(0., 0.), (2. * stop, 2.)]);
    let mut previous = None;
    for h in [64. * DT, 32. * DT, 16. * DT] {
        let opt = EnvelopeOptions {
            initial_step: h / 8.,
            ..adaptive_options(stop / 3., cap * (h / stop).powi(3))
        };
        let trace = c.hb_envelope_adaptive(F0, 1, stop, &ramp, opt)?;
        check_mesh(&trace, stop, &[]);
        assert!(trace
            .times
            .windows(3)
            .any(|w| w[2] - w[1] > 1.5 * (w[1] - w[0])));
        let mut peak = [0_f64; 2];
        let mut err = [0_f64; 2];
        for (&t, frame) in trace.times.iter().zip(&trace.points) {
            let mut exact = [Z::default(); 2];
            for pole in [Z::new(-gamma, omega), Z::new(-gamma, -omega)] {
                let lambda = pole - Z::new(0., omega);
                let integral =
                    ((exp(lambda * t) - Z::new(1., 0.)) / lambda - Z::new(t, 0.)) / (lambda * stop);
                let common = Z::new(0., -0.5) * integral / ((pole - pole.conj()) * cap);
                exact[0] += common * pole;
                exact[1] += common * inductance.recip();
            }
            for (j, row) in [v, i].iter().enumerate() {
                err[j] = err[j].max((frame.harmonics[1][row.0] - exact[j]).abs());
                peak[j] = peak[j].max(exact[j].abs());
            }
        }
        let errors = [err[0] / peak[0], err[1] / peak[1]];
        let max_h = trace
            .times
            .windows(2)
            .map(|p| p[1] - p[0])
            .fold(0., f64::max);
        if let Some((coarse, coarse_h)) = previous {
            for (old, new) in std::iter::zip(coarse, errors) {
                let reduction: f64 = old / new;
                let refinement: f64 = coarse_h / max_h;
                let order = reduction.ln() / refinement.ln();
                eprintln!("adaptive RLC order {order:.3}, max h={max_h:e}, relative error {new:e}");
                assert!((1.75..2.25).contains(&order), "RLC order {order}");
            }
        }
        previous = Some((errors, max_h));
    }
    Ok(())
}

#[test]
fn adaptive_bursts_reduce_total_work_and_replay_bit_exactly() -> Result<()> {
    // The tank rings down in the long idle intervals, so the uniform solver
    // must still do actual linear solves after the gain returns to zero.
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let cap = 8. * DT;
    b.current(GROUND, out, sine(0., 1.));
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, cap);
    b.inductor(out, GROUND, 1. / (cap * (TAU * F0).powi(2)));
    let c = b.build()?;
    let pulse = Source::Pulse(PulseWaveform {
        lo: 0.,
        hi: 1.,
        delay: 32. * DT,
        rise: 48. * DT,
        width: 16. * DT,
        fall: 48. * DT,
        period: 512. * DT,
    });
    let count = 1024;
    let stop = count as f64 * DT;
    let gains: Vec<_> = (0..=count).map(|n| pulse.value(n as f64 * DT)).collect();
    let (pa, drain) = amplifier(sine(1.1, 0.35))?;
    for (c, out, k, atol) in [(c, out, 5, cap * 1e-3), (pa, drain, 12, 1e-11)] {
        let opt = adaptive_options(64. * DT, atol);
        c.set_osdi_workers(1);
        let (uniform, work) = c.hb_envelope_with_work(F0, k, DT, &gains)?;
        assert_eq!(work.outer_steps, count);
        let result = c.hb_envelope_adaptive(F0, k, stop, &pulse, opt)?;
        let corners = [32., 80., 96., 144., 544., 592., 608., 656.].map(|t| t * DT);
        check_mesh(&result, stop, &corners);
        eprintln!(
            "long-idle bursts K={k}: adaptive {:?}, uniform {work:?}",
            result.work
        );
        assert!(result.work.outer_steps * 2 <= work.outer_steps);
        assert!(result.work.hb_linear_solves < work.hb_linear_solves);
        assert!(result.work.rejected_steps > 0);
        // Exact landing at every PULSE corner across two periods. Compare the
        // resonant response throughout each ramp and decay with the fine grid.
        for cycle in [0, 512] {
            for n in [32, 80, 96, 144] {
                assert!(result.times.contains(&((n + cycle) as f64 * DT)));
            }
        }
        let mut err = 0_f64;
        for (&t, p) in result.times.iter().zip(&result.points) {
            let n = (t / DT) as usize;
            let left = uniform[n].harmonics[1][out.0];
            let right = uniform[(n + 1).min(count)].harmonics[1][out.0];
            err = err
                .max((p.harmonics[1][out.0] - (left + (right - left) * (t / DT - n as f64))).abs());
        }
        assert!(err < 0.006, "peak absolute burst error {err}");
        c.set_osdi_workers(20);
        let replay = c.hb_envelope_adaptive(F0, k, stop, &pulse, opt)?;
        assert_eq!(replay.work, result.work);
        assert_eq!(
            replay.times.iter().map(|t| t.to_bits()).collect::<Vec<_>>(),
            result.times.iter().map(|t| t.to_bits()).collect::<Vec<_>>()
        );
        for (a, b) in result.points.iter().zip(&replay.points) {
            same_bits(a, b);
        }
    }
    Ok(())
}

#[test]
fn adaptive_rejected_steps_preserve_rectified_charge_on_both_grids() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let branch = b.voltage(gate, GROUND, sine(2., 1.));
    let beta = 7e-8;
    b.nonlinear_capacitor(NonlinearCapacitor::new(gate, GROUND, 1e-7, beta));
    let circuit = b.build()?;
    let corners = [7.25, 19.125, 26.625, 35.75].map(|n| n * DT);
    let pwl = Source::Pwl(corners.into_iter().zip([0.2, 0.9, 0.35, 0.6]).collect());
    let stop = 40. * DT;
    let trace =
        circuit.hb_envelope_adaptive(F0, 3, stop, &pwl, adaptive_options(12. * DT, beta * 0.01))?;
    check_mesh(&trace, stop, &corners);
    assert!(trace.work.rejected_steps > 0);
    for corner in corners {
        assert!(trace.times.contains(&corner));
    }
    for n in 1..trace.times.len() {
        let (t, p) = (trace.times[n], trace.times[n - 1]);
        let h = t - p;
        let dq = |a: f64, b: f64| 3. * beta * (pwl.value(a).powi(2) - pwl.value(b).powi(2));
        let rate = dq(t, p) / h;
        let derivative = if n == 1 || corners.contains(&t) || corners.contains(&p) {
            rate
        } else {
            let older = trace.times[n - 2];
            let ratio = h / (p - older);
            rate + (rate - dq(p, older) / (p - older)) * (ratio / (1. + ratio))
        };
        let measured = trace.points[n].harmonics[0][branch.0].re;
        assert!(
            (measured + derivative).abs() < 1e-10,
            "at {t:e}: {measured} vs {}",
            -derivative
        );
    }
    Ok(())
}

#[test]
fn adaptive_stationary_corners_and_work_counts() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.current(GROUND, out, sine(1., 0.2));
    b.resistor(out, GROUND, 1.);
    let c = b.build()?;
    let stop = (4. * DT).next_up();
    let gain = Source::Pwl(vec![(0., 1.), (4. * DT, 1.), (stop, 1.)]);
    let opt = adaptive_options(8. * DT, 1e-15);
    let trace = c.hb_envelope_adaptive(F0, 1, stop, &gain, opt)?;
    assert_eq!(trace.times, [0., 4. * DT, stop]);
    assert_eq!(
        trace.work,
        EnvelopeWork {
            outer_steps: 2,
            rejected_steps: 0,
            hb_linear_solves: 1
        }
    );
    let stationary = c.harmonic_balance(F0, 1)?;
    for p in &trace.points {
        same_bits(p, &stationary);
    }
    Ok(())
}

#[test]
fn adaptive_reports_invalid_input_and_lte_at_the_step_floor() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    b.voltage(gate, GROUND, sine(1., 1.));
    b.nonlinear_capacitor(NonlinearCapacitor::new(gate, GROUND, 1e-7, 1e-7));
    let c = b.build()?;
    let ramp = Source::Pwl(vec![(0., 0.), (DT, 1.)]);
    let opt = EnvelopeOptions {
        min_step: DT,
        ..adaptive_options(DT, 1e-12)
    };
    let err = c.hb_envelope_adaptive(F0, 3, DT, &ramp, opt).unwrap_err();
    assert!(err.to_string().contains("LTE"), "{err}");
    for bad in [
        EnvelopeOptions {
            min_step: 0.,
            ..opt
        },
        EnvelopeOptions {
            max_step: DT / 2.,
            ..opt
        },
        EnvelopeOptions {
            rtol: f64::NAN,
            ..opt
        },
        EnvelopeOptions { atol: 0., ..opt },
    ] {
        assert!(c.hb_envelope_adaptive(F0, 3, DT, &ramp, bad).is_err());
    }
    assert!(c
        .hb_envelope_adaptive(F0, 3, DT, &Source::Pwl(vec![]), opt)
        .is_err());
    Ok(())
}

#[test]
fn adaptive_restart_after_adjacent_corners_and_presplit_roundoff_tail() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.current(GROUND, v, sine(0., 1.));
    b.resistor(v, GROUND, 1.);
    let c = b.build()?;
    let corner: f64 = 0.7e-9;
    let adjacent = corner.next_up();
    let h = 0.1e-9;
    let stop = 1e-9;
    let gain = Source::Pwl(vec![(0., 1.), (corner, 1.), (adjacent, 1.), (0.8e-9, 1.)]);
    let opt = EnvelopeOptions {
        min_step: h,
        ..adaptive_options(h, 1e-12)
    };
    let trace = c.hb_envelope_adaptive(F0, 1, stop, &gain, opt)?;
    let i = trace.times.iter().position(|&t| t == corner).unwrap();
    assert_eq!(trace.times[i + 1], adjacent);
    assert_eq!(trace.times[i + 2], 0.8e-9);
    assert!(trace.work.outer_steps <= 14, "{:?}", trace.times);
    // With smooth startup from the 0.7 ns corner, explicitly split the
    // nearly full step before 0.8 ns instead of accepting a one-ULP tail.
    let gain = Source::Pwl(vec![(corner, 1.), (0.8e-9, 1.)]);
    let trace = c.hb_envelope_adaptive(F0, 1, stop, &gain, opt)?;
    let i = trace.times.iter().position(|&t| t == corner).unwrap();
    assert_eq!(trace.times[i + 1], corner.midpoint(0.8e-9));
    assert_eq!(trace.times[i + 2], 0.8e-9);
    Ok(())
}

#[test]
fn adaptive_trace_checks_frame_and_byte_budgets() -> Result<()> {
    // A small circuit exceeds the frame count. With 128 rows and 32 harmonics
    // per frame, even 4096 frames would exceed the retained spectrum budget.
    for (rows, k, steps) in [(1, 1, 100_000), (128, 31, 4096)] {
        let mut b = CircuitBuilder::new();
        for row in 0..rows {
            let v = b.node(&format!("v{row}"));
            b.resistor(v, GROUND, 1.);
            if row == 0 {
                b.current(GROUND, v, sine(0., 1.));
            }
        }
        let err = b
            .build()?
            .hb_envelope_adaptive(
                F0,
                k,
                f64::from(steps) * DT,
                &Source::Dc(1.),
                adaptive_options(DT, 1e-12),
            )
            .unwrap_err();
        assert!(
            err.to_string()
                .contains("trace exceeds frame or byte budget"),
            "{err}"
        );
    }
    Ok(())
}
