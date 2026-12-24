//! Independent switching and resonator oracles for the autonomous solvers.
use zams_solve::{adjoint::GuardId, floquet::*, *};

const LO: f64 = 0.4;
const HI: f64 = 0.7;
fn rc(n: usize, workers: usize, low: f64, high: f64, buffer: bool) -> Simulator {
    monitored_rc(n, workers, low, high, buffer, None)
}
fn monitored_rc(
    n: usize,
    workers: usize,
    low: f64,
    high: f64,
    buffer: bool,
    peak: Option<f64>,
) -> Simulator {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let supply = b.node("supply");
    b.voltage(supply, GROUND, Source::Dc(1.));
    b.resistor(supply, x, 1.);
    b.capacitor(x, GROUND, 1.);
    b.ic(x, 0.5);
    let y = if buffer {
        let y = b.node("sense");
        b.vccs(GROUND, y, x, GROUND, 1.);
        b.resistor(y, GROUND, 1.);
        y
    } else {
        x
    };
    b.switch(Switch {
        p: x,
        n: GROUND,
        control: Some((y, GROUND)),
        ron: 0.25,
        roff: 100.,
        threshold: (high + low) * 0.5,
        hysteresis: (high - low) * 0.5,
        on: false,
    });
    if let Some(peak) = peak {
        // A non-loading filtered copy of x. Its maximum occurs after the
        // main contact closes and shifts under mesh refinement.
        let z = b.node("filtered");
        b.capacitor(z, GROUND, 0.1);
        b.vccs(z, GROUND, z, x, 1.);
        b.switch(Switch {
            p: supply,
            n: GROUND,
            control: Some((z, GROUND)),
            ron: 10.,
            roff: 100.,
            threshold: peak - 0.01,
            hysteresis: 0.01,
            on: false,
        });
    }
    Simulator::new(
        b.build().unwrap(),
        Config {
            method: Method::TrBdf2,
            initial_step: 1. / n as f64,
            max_step: 1. / n as f64,
            adaptive: false,
            atol: 1e-12,
            rtol: 1e-10,
            osdi_workers: workers,
            ..Default::default()
        },
        vec![],
        false,
    )
    .unwrap()
}
fn shoot(s: &Simulator) -> std::result::Result<HybridOrbit, zams_solve::adjoint::CellError> {
    HybridOrbit::shoot(
        s,
        Shooting {
            period: 1.,
            max_newton: 8,
            atol: 1e-10,
            rtol: 1e-9,
        },
        (GuardId::Switch(0), Logic::High),
    )
}
fn close(x: f64, y: f64, tol: f64) {
    assert!((x / y - 1.).abs() < tol, "{x:e} vs {y:e}");
}

#[test]
fn rc_hysteretic_ppv_matches_closed_form_across_both_events() {
    let mut period = 0.;
    let mut variance = 0.;
    let mut wrong = 0.;
    for (a, b, g) in [(LO, HI, 1.01), (HI, LO, 5.)] {
        let (u, v) = (1. - g * a, 1. - g * b);
        period += (u / v).ln() / g;
        let integral = (v.powi(-2) - u.powi(-2)) / (2. * g);
        variance += integral * (4. * 1.380649e-23 * 300.15 * g) * 0.5;
        wrong += integral * (4. * 1.380649e-23 * 300.15 * 1.01) * 0.5;
    }
    assert!((wrong / variance - 1.).abs() > 0.01);
    let o = shoot(&rc(1024, 1, LO, HI, false)).unwrap();
    close(o.period, period, 1e-5);
    assert!((o.period - period).abs() < (o.coarse_period - period).abs());
    assert_eq!(o.events.len(), 2);
    let states: Vec<_> = o.tape.samples().collect();
    for (s, i) in states
        .windows(2)
        .filter(|s| s[1].0 > s[0].0)
        .zip(&o.intervals)
    {
        let g = if s[1].1[0] > s[0].1[0] { 1.01 } else { 5. };
        let rate = 1. - g * (s[1].1[0] + s[0].1[0]) * 0.5;
        close(i.gain[0] / (i.end - i.start), 1. / rate, 1e-3);
    }
    close(o.phase_diffusion(&[]).unwrap().c, variance / period, 1e-3);
}

use std::{f64::consts::TAU, sync::Arc};
use zams_solve::{oscillator::*, passive::PassiveModel, Complex64 as Z};

fn threshold() -> ThresholdNoise {
    ThresholdNoise {
        guard: GuardId::Switch(0),
        rms_v: 1e-5,
        bandwidth_hz: 100.,
    }
}

#[test]
fn threshold_noise_matches_finite_difference_and_refuses_unbounded_white() {
    let o = shoot(&rc(2048, 1, LO, HI, false)).unwrap();
    let mut variance = 0.;
    for (i, e) in o.events.iter().enumerate() {
        let (x, before, after) = if i == 0 {
            (LO, 5., 1.01)
        } else {
            (HI, 1.01, 5.)
        };
        let weight = (1. - before * x).recip() - (1. - after * x).recip();
        close(e.threshold_weight, weight, 1e-3);
        close(e.before[0], (1. - before * x).recip(), 1e-3);
        close(e.after[0], (1. - after * x).recip(), 1e-3);
        let eps = 1e-5;
        let [a, b] = [eps, -eps].map(|d| {
            let (lo, hi) = if i == 0 { (LO + d, HI) } else { (LO, HI + d) };
            shoot(&rc(2048, 1, lo, hi, false)).unwrap().period
        });
        close(e.threshold_weight, (a - b) / (2. * eps), 1e-3);
        variance += (threshold().rms_v * weight).powi(2);
    }
    close(
        o.threshold_variance(&[threshold()]).unwrap(),
        variance,
        1e-3,
    );
    for bw in [0., 1., f64::NAN] {
        assert!(o
            .threshold_variance(&[ThresholdNoise {
                bandwidth_hz: bw,
                ..threshold()
            }])
            .is_err());
    }
    let noisy = shoot(&rc(2048, 1, LO, HI, true)).unwrap();
    assert!(noisy
        .phase_diffusion(&[])
        .unwrap_err()
        .to_string()
        .contains("unbounded"));
}

struct Limiter(Node);
impl DeviceEval for Limiter {
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.0)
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
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(vec![])
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let x = p.x[0];
        s.f[0] = x * (-0.06 + x * x / 300.);
        s.jf[0] = -0.06 + x * x / 100.;
        EvalFlags::default()
    }
}
fn tank(
    em: Option<PassiveModel>,
    parallel: bool,
    load: Option<SeriesLoad>,
) -> Result<(Circuit, AutoHb)> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.capacitor(x, GROUND, 1.);
    b.device(Box::new(Limiter(x)));
    if let Some(model) = em {
        let y = b.node("ref");
        b.voltage(y, GROUND, Source::Dc(0.));
        b.passive_nport_lumped(&[(x, GROUND, 1.), (y, GROUND, 1.)], Arc::new(model))?;
    } else if parallel {
        b.resistor(x, GROUND, 20.);
        b.inductor(x, GROUND, 1.);
    } else {
        let y = b.node("y");
        b.resistor(x, y, 0.05);
        b.inductor(y, GROUND, 1.);
    }
    if let Some(load) = load {
        load.stamp(&mut b, (x, GROUND));
    }
    Ok((
        b.build()?,
        AutoHb {
            probe: (x, GROUND),
            harmonics: 7,
            frequency_band_hz: (0.9 / TAU, 1.1 / TAU),
            initial_amplitude: 0.1,
        },
    ))
}
fn s2p() -> Result<PassiveModel> {
    // Series impedance 0.05 + j omega, 1-ohm power waves.
    // Cover the complete fine shooting mesh (255 harmonics) as well as HB.
    let hz: Vec<_> = (0..=80)
        .map(|k| k as f64 / 40.)
        .chain([4., 8., 16., 32., 64.])
        .collect();
    let one = Z::new(1., 0.);
    let samples: Vec<_> = hz
        .iter()
        .flat_map(|f| {
            let t = Z::new(2., 0.) / Z::new(2.05, TAU * f);
            [one - t, t, t, one - t]
        })
        .collect();
    let model = PassiveModel::fit(2, &hz, &samples, 1, Some(&[0., 0.]))?;
    model.check_lumped_realization(&hz)?;
    Ok(model)
}

#[test]
fn em_s2p_tank_matches_native_rlc_frequency_and_bosma_phase_noise() -> Result<()> {
    let solve = |model, workers| -> Result<_> {
        let (c, opt) = tank(model, false, None)?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance_auto(opt)?;
        let noise = c.hb_auto_pnoise(&hb)?;
        let df = 1e-6;
        let phase = c.hb_auto_pnoise_at(&hb, df)?.phase_psd;
        close(phase, 2. * noise.c * (hb.frequency_hz / df).powi(2), 1e-3);
        Ok([hb.frequency_hz, noise.c, phase])
    };
    let native = solve(None, 1)?;
    let model = s2p()?;
    let em = solve(Some(model.clone()), 1)?;
    assert!(em[1] > 0.);
    close(em[0], native[0], 1e-6);
    close(em[1], native[1], 1e-3);
    for workers in [2, 4, 8, 12, 20] {
        assert_eq!(
            solve(Some(model.clone()), workers)?.map(f64::to_bits),
            em.map(f64::to_bits)
        );
    }
    let delayed = PassiveModel::from_modes(vec![1., 0.], vec![0., 1., 1., 0.], vec![])?;
    assert!(tank(Some(delayed), false, None).is_err());
    assert!(solve(Some(model.with_measured_band(1.)?), 1)
        .unwrap_err()
        .to_string()
        .contains("out-of-band"));
    Ok(())
}

#[test]
fn measured_tank_sidebands_conserve_white_and_offset_noise() -> Result<()> {
    let (c, opt) = tank(Some(s2p()?), false, None)?;
    let hb = c.harmonic_balance_auto(opt)?;
    let white = c.hb_auto_white_parts(&hb)?;
    let h0 = c.hb_auto_frequency_noise(&hb)?.h0;
    close(white.iter().map(|p| p.power).sum(), h0, 1e-8);
    close(h0, 2. * c.hb_auto_pnoise(&hb)?.c, 1e-8);
    let df = 1e-6;
    let (point, parts) = c.hb_auto_pnoise_parts(&hb, df)?;
    for side in [-1, 1] {
        assert!(parts
            .iter()
            .any(|p| p.contributor.as_ref() == "nport[0]" && p.sideband == side && p.power > 0.));
    }
    let sy = parts.iter().map(|p| p.power).sum::<f64>();
    close(sy * (hb.frequency_hz / df).powi(2), point.phase_psd, 1e-8);
    Ok(())
}

// Direct integration of the driven nonlinear tank, without a phase reduction.
// At the drive strobe a locked solution approaches a fixed point. Just
// outside lock it traverses the bottleneck and slips by a complete turn.
fn transient_locks(hz: f64, peak: f64, side: f64) -> bool {
    const N: usize = 160;
    let h = 1. / (hz * N as f64);
    let wave: Vec<_> = (0..=2 * N)
        .map(|k| peak * (TAU * k as f64 / (2 * N) as f64).cos())
        .collect();
    let (mut v, mut i) = (0., -side * 2.);
    let rhs = |x: f64, y: f64, j: f64| 0.01 * x * (1. - x * x / 3.) - y + j;
    let mut previous = v;
    let mut span = 0.;
    for cycle in 0..180000 {
        for j in (0..2 * N).step_by(2) {
            let a = rhs(v, i, wave[j]);
            let vb = v + 0.5 * h * a;
            let b = rhs(vb, i + 0.5 * h * v, wave[j + 1]);
            let vc = v + 0.5 * h * b;
            let c = rhs(vc, i + 0.5 * h * vb, wave[j + 1]);
            let vd = v + h * c;
            let d = rhs(vd, i + h * vc, wave[j + 2]);
            i += h * (v + 2. * (vb + vc) + vd) / 6.;
            v += h * (a + 2. * (b + c) + d) / 6.;
        }
        if i * side > 1. {
            return false;
        }
        if cycle > 160000 {
            span += (v - previous).abs();
        }
        previous = v;
    }
    span < 0.015
}

#[test]
fn vswr_pull_and_adler_edges_match_transient_locking() -> Result<()> {
    let (c, opt) = tank(None, true, None)?;
    let hb = c.harmonic_balance_auto(opt)?;
    let peak = 0.1 * 1e-3;
    let half = c.lock_half_range(&hb, opt.probe, 1, peak)?;
    close(half, hb.frequency_hz * 1e-3 / 40., 1e-3);
    assert!(c.lock_half_range(&hb, opt.probe, 1, 1.).is_err());
    for side in [-1., 1.] {
        let at = |ratio| hb.frequency_hz + side * ratio * half;
        assert!(transient_locks(at(0.981), peak, side));
        assert!(!transient_locks(at(1.019), peak, side));
        let lines = pulling_spectrum(1, hb.frequency_hz, at(1.5), half)?;
        assert!(
            lines.len() > 3
                && lines
                    .iter()
                    .skip(1)
                    .all(|(f, _)| (*f - at(1.5)) * side < 0.)
        );
        assert!((lines.iter().map(|(_, a)| a * a).sum::<f64>() - 1.).abs() < 1e-12);
    }
    let mut reference = None;
    for s in [1., 2., 4.] {
        for angle in [0., 90., 180., 270.] {
            let point = vswr_point::<api::AmsError>(1000., s, angle, hb.frequency_hz, |load| {
                let (c, opt) = tank(None, true, Some(load))?;
                let loaded = c.harmonic_balance_auto(opt)?;
                Ok((c, loaded, opt.probe))
            })?;
            let z = point.load.impedance(point.frequency_hz);
            let r = Z::new(1000., 0.);
            let gamma = (z - r) / (z + r);
            assert!((gamma - Z::unit_degrees(angle) * ((s - 1.) / (s + 1.))).abs() <= 1e-9);
            assert!(point.power_w > 0.);
            if s == 1. {
                let bits = [point.frequency_hz, point.power_w].map(f64::to_bits);
                assert_eq!(*reference.get_or_insert(bits), bits);
            }
        }
    }
    Ok(())
}

#[test]
fn hybrid_grazing_and_path_change_refuse_and_replay_bit_exact_1_4_12_20t() {
    use zams_solve::adjoint::{CellError, CellTape};
    let mut s = rc(1024, 1, LO, HI, false);
    let supply = s.circuit.node("supply").unwrap();
    let switch = s.circuit.switch_mut(0);
    switch.control = Some((supply, GROUND));
    switch.threshold = 1.;
    switch.hysteresis = 0.;
    assert!(matches!(shoot(&s), Err(CellError::Grazing(_))));
    // The second contact fires only on the refined mesh. Verify the
    // discrete itineraries independently before exercising the closure gate.
    let setup = |n| {
        let mut sim = monitored_rc(n, 1, LO, HI, false, Some(0.66925));
        sim.advance(4.).unwrap();
        sim
    };
    let counts = [16, 32].map(|n| {
        let mut sim = setup(n);
        let mut record =
            || CellTape::record_to_section(&mut sim, 9., GuardId::Switch(0), Logic::Low).unwrap();
        record();
        record().path().events.len()
    });
    assert_eq!(counts, [2, 4]);
    let failure = HybridOrbit::shoot(
        &setup(16),
        Shooting {
            period: 1.,
            max_newton: 8,
            atol: 1e-10,
            rtol: 1e-9,
        },
        (GuardId::Switch(0), Logic::Low),
    )
    .err();
    assert!(
        matches!(failure, Some(CellError::PathChanged(_))),
        "{failure:?}"
    );
    let mut reference = None;
    for workers in [1, 2, 4, 8, 12, 20] {
        let o = shoot(&rc(1024, workers, LO, HI, false)).unwrap();
        let mut values = vec![
            o.period,
            o.coarse_period,
            o.border_error,
            o.phase_diffusion(&[threshold()]).unwrap().c,
            o.timing_noise(&[threshold()]).unwrap().1,
        ];
        values.extend(&o.p0);
        for m in o.multipliers {
            values.extend([m.re, m.im]);
        }
        for e in o.events {
            values.extend([e.time, e.threshold_weight]);
            values.extend(e.normalization);
            values.extend(e.before);
            values.extend(e.after);
        }
        for i in o.intervals {
            values.extend([i.start, i.end]);
            values.extend(i.gain);
        }
        let bits: Vec<_> = values.into_iter().map(f64::to_bits).collect();
        assert_eq!(*reference.get_or_insert_with(|| bits.clone()), bits);
    }
}

#[test]
fn shooting_bosma_fold_converges_to_hb() -> Result<()> {
    let (c, opt) = tank(Some(s2p()?), false, None)?;
    let hb = c.harmonic_balance_auto(opt)?;
    let reference = c.hb_auto_pnoise(&hb)?.c;
    let period = hb.frequency_hz.recip();
    let mut s = Simulator::new(
        c,
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            max_step: period / 512.,
            initial_step: period / 512.,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let phase = -TAU / 6.;
    s.x = (0..hb.harmonics[0].len())
        .map(|i| {
            hb.harmonics.iter().enumerate().fold(0., |sum, (k, v)| {
                let (sin, cos) = (phase * k as f64).sin_cos();
                sum + if k == 0 {
                    v[i].re
                } else {
                    2. * (v[i].re * cos - v[i].im * sin)
                }
            })
        })
        .collect();
    let shot = AutonomousOrbit::shoot(
        &s,
        AutonomousShooting {
            shooting: Shooting {
                period,
                max_newton: 12,
                atol: 1e-12,
                rtol: 1e-7,
            },
            probe: opt.probe.0,
            v_cross: s.x[0],
            min_swing: 0.1,
            intervals: 256,
            mesh_rtol: 1e-3,
        },
    )?;
    close(shot.phase_diffusion()?.c, reference, 1e-3);
    close(
        shot.phase_noise_at(1e-6)?.phase_psd,
        2. * reference * (hb.frequency_hz / 1e-6).powi(2),
        1e-3,
    );
    Ok(())
}

#[test]
fn three_stage_switched_ring() {
    let mut b = CircuitBuilder::new();
    let supply = b.node("rail");
    b.voltage(supply, GROUND, Source::Dc(1.));
    let nodes = ["a", "b", "c"].map(|key| b.node(key));
    for (i, &node) in nodes.iter().enumerate() {
        b.capacitor(node, GROUND, 1.);
        b.resistor(supply, node, 1.);
        b.ic(node, [0.25, 0.75, 0.3][i]);
        b.switch(Switch {
            p: node,
            n: GROUND,
            control: Some((nodes[(i + 2) % 3], GROUND)),
            ron: 0.25,
            roff: 100.,
            threshold: 0.5,
            hysteresis: 0.1,
            on: i == 2,
        });
    }
    let mut sim = Simulator::new(
        b.build().unwrap(),
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            max_step: 1. / 2048.,
            initial_step: 1. / 2048.,
            atol: 1e-12,
            rtol: 1e-10,
            ..Default::default()
        },
        vec![],
        false,
    )
    .unwrap();
    sim.advance(12.).unwrap();
    let orbit = shoot(&sim).unwrap();
    assert_eq!(orbit.events.len(), 6);
    assert!(orbit.phase_diffusion(&[]).unwrap().c > 0.);
}
