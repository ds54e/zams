use std::f64::consts::TAU;
use zams_solve::{linear::Backend, *};

const TD: f64 = 2.37e-9;
const START: f64 = 0.41e-9;
const PEAK: f64 = 0.83e-9;
const END: f64 = 1.94e-9;

fn pulse(t: f64) -> f64 {
    if t <= START || t >= END {
        0.
    } else if t <= PEAK {
        (t - START) / (PEAK - START)
    } else {
        (END - t) / (END - PEAK)
    }
}

fn transient(td: f64) -> Result<(Simulator, DelayTap)> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., 0.), (START, 0.), (PEAK, 1.), (END, 0.)]),
    );
    let tap = b.delay_tap(td)?;
    b.vccs(tap.a, GROUND, input, GROUND, -1.);
    let sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: false,
            initial_step: 4e-9,
            max_step: 4e-9,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    Ok((sim, tap))
}

#[test]
fn shifted_pwl_corners_and_prearrival() -> Result<()> {
    let (mut sim, tap) = transient(TD)?;
    let mut corners = Vec::new();
    while sim.time < 7e-9 {
        let (s, _) = sim.step(7e-9)?;
        assert!(s.end - s.start <= TD);
        for (t, y) in [
            (s.start + s.middle * (s.end - s.start), s.stage[tap.y.0]),
            (s.end, s.last[tap.y.0]),
        ] {
            assert!((y - pulse(t - TD)).abs() <= 1e-12, "t={t:e} y={y:e}");
            if t <= START + TD {
                assert!(y.abs() <= 1e-12);
            }
        }
        corners.push(s.end);
    }
    for launch in [START, PEAK, END] {
        assert!(
            corners.iter().any(|&t| (t - (launch + TD)).abs() <= 1e-15),
            "{corners:?}"
        );
    }
    Ok(())
}

#[test]
fn disk_resume_30_segments_keeps_every_stage_bit_exact() -> Result<()> {
    let (mut reference, _) = transient(TD)?;
    let (mut resumed, _) = transient(TD)?;
    for segment in 1..=30 {
        let mut bytes = Vec::new();
        resumed.save_analog(&mut bytes)?;
        assert!(bytes.starts_with(b"ZAMSCKP\0"));
        assert!(bytes.windows(8).any(|b| b == b"TLINHST1"));
        resumed = transient(TD)?.0;
        resumed.restart_analog(bytes.as_slice())?;
        let limit = f64::from(segment) * 0.203e-9;
        while reference.time < limit {
            let a = reference.step(limit)?.0;
            let b = resumed.step(limit)?.0;
            for (x, y) in [(a.middle, b.middle), (a.end, b.end)] {
                assert_eq!(x.to_bits(), y.to_bits());
            }
            for (x, y) in [
                (&*a.first, &*b.first),
                (&a.stage[..], &b.stage[..]),
                (&*a.last, &*b.last),
            ] {
                assert!(x
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(y.iter().map(|v| v.to_bits())));
            }
            assert_eq!(reference.trajectory_hash, resumed.trajectory_hash);
        }
    }
    Ok(())
}

#[test]
fn zero_delay_aliases_the_algebraic_input() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    for td in [-1., f64::NAN, f64::INFINITY] {
        assert!(builder.delay_tap(td).is_err());
    }
    let (mut sim, tap) = transient(0.)?;
    assert_eq!(tap.a, tap.y);
    assert!(!sim.circuit.has_delay_history());
    let mut reference = CircuitBuilder::new();
    let input = reference.node("in");
    reference.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., 0.), (START, 0.), (PEAK, 1.), (END, 0.)]),
    );
    let algebraic = reference.aux_unknown();
    reference.vccs(algebraic, GROUND, algebraic, input, 1.);
    let mut reference = Simulator::new(reference.build()?, sim.config.clone(), vec![], true)?;
    for t in [START, 0.67e-9, PEAK, 1.13e-9, END] {
        sim.advance(t)?;
        reference.advance(t)?;
        assert_eq!(sim.x[tap.y.0].to_bits(), reference.x[algebraic.0].to_bits());
    }
    Ok(())
}

fn phase(hz: f64) -> Complex64 {
    let (s, c) = (-TAU * hz * TD).sin_cos();
    Complex64::new(c, s)
}

// u(x) = x^7. A DC offset produces nonzero launch coefficients in all seven
// harmonics and conversion gains in both positive and negative PAC sidebands.
struct SeventhPower([Node; 2]);

impl DeviceEval for SeventhPower {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        out.clear(2);
        out.f[1] = -point.x[0].powi(7);
        out.jf[2] = -7. * point.x[0].powi(6);
        EvalFlags::default()
    }
}

#[test]
fn dc_ac_xf_hb_and_signed_pac_phase() -> Result<()> {
    let f0 = 71e6;
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let tap = b.delay_tap(TD)?;
    let sin = AnalyticWaveform::parse("sin", &[1., 1., f0], 1e-10, 1e-7)?;
    let drive = b.named_voltage(
        "vin",
        input,
        GROUND,
        Source::Analytic(sin),
        Complex64::new(1., 0.),
    )?;
    b.device(Box::new(SeventhPower([input, tap.a])));
    let c = b.build()?;
    let dc = c.dc(0., &Backend::Sparse)?;
    assert!((dc[tap.y.0] - 1.).abs() <= 1e-10);
    let frequencies: Vec<_> = (0..=7).map(|k| f64::from(k) * f0).collect();
    let ac = c.map_ac_frequencies(&frequencies, Some("vin"), 1, &Backend::Sparse, |pt| {
        pt.x[tap.y.0]
    })?;
    let xf = c.xf_sweep(&frequencies, (tap.y, GROUND), &Backend::Sparse)?;
    for ((&hz, y), point) in frequencies.iter().zip(ac).zip(xf.points) {
        let expected = phase(hz) * 7.;
        assert!((y - expected).abs() <= 1e-10);
        assert!((point.gains[0] - expected).abs() <= 1e-10);
    }
    let orbit = c.harmonic_balance(f0, 7)?;
    for (h, x) in orbit.harmonics.iter().enumerate() {
        // (1 + sin(wt))^7 = 2^-7 e^-7jz (1 + e^jz)^14, z=wt-pi/2.
        let binomial = (1..=(7 - h)).fold(1., |v, j| v * (15 - j) as f64 / j as f64);
        let (s, co) = (-(h as f64) * TAU / 4.).sin_cos();
        let launch = Complex64::new(co, s) * (binomial / 128.);
        assert!((x[tap.a.0] - launch).abs() <= 1e-10, "launch h={h}");
        assert!(
            (x[tap.y.0] - launch * phase(h as f64 * f0)).abs() <= 1e-10,
            "output h={h}"
        );
    }
    let mut rhs = vec![Complex64::default(); dc.len()];
    rhs[drive.0] = Complex64::new(1., 0.);
    let probe = f0 * 0.37;
    let bands = c.hb_pac(&orbit, probe, &rhs)?;
    for (i, x) in bands.iter().enumerate() {
        let h = i as i32 - 7;
        if h.abs() <= 6 {
            assert!(x[tap.a.0].abs() > 0.01);
        }
        assert!(
            (x[tap.y.0] - phase(probe + f64::from(h) * f0) * x[tap.a.0]).abs() <= 1e-10,
            "PAC h={h}"
        );
    }
    Ok(())
}

#[test]
fn cascaded_taps_and_tline_replay_distinct_jump_limits() -> Result<()> {
    // A cold start launches a step at t=0. Drive the matched line from an
    // ideal buffer so its port current cannot load the first tap.
    let build = |second_td| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let first = b.delay_tap(1.)?;
        b.current(GROUND, first.a, Source::Dc(1.));
        let p = b.node("near");
        let q = b.node("far");
        b.vcvs(p, GROUND, first.y, GROUND, 1.);
        b.tline(Tline {
            p1: p,
            n1: GROUND,
            p2: q,
            n2: GROUND,
            z0: 50.,
            td: 0.5,
        })?;
        b.resistor(q, GROUND, 50.);
        let second = b.delay_tap(second_td)?;
        b.vccs(second.a, GROUND, q, GROUND, -1.);
        let sim = Simulator::new(
            b.build()?,
            Config {
                adaptive: false,
                initial_step: 2.,
                max_step: 2.,
                ..Config::default()
            },
            vec![],
            false,
        )?;
        Ok((sim, first, second))
    };
    let (mut sim, first, second) = build(0.75)?;
    sim.advance(1.)?;
    assert_eq!((sim.voltage(first.y), sim.voltage(second.y)), (1., 0.));
    let mut checkpoint = Vec::new();
    sim.save_analog(&mut checkpoint)?;
    assert!(build(0.76)?.0.restart_analog(&checkpoint[..]).is_err());
    let mut restarted = build(0.75)?.0;
    restarted.restart_analog(&checkpoint[..])?;
    for (t, expected) in [(1.5, 0.), (2.25_f64.next_down(), 0.), (2.25, 1.)] {
        sim.advance(t)?;
        restarted.advance(t)?;
        assert_eq!(sim.trajectory_hash, restarted.trajectory_hash);
        assert!((sim.voltage(second.y) - expected).abs() <= 1e-12);
    }
    Ok(())
}

#[test]
fn sub_tolerance_ramp_propagates_through_two_taps() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let first = b.delay_tap(TD)?;
    // Keep the downstream peak distinct from the upstream end of the ramp.
    let second = b.delay_tap(0.97e-9)?;
    // A nonzero background slope hides the tiny launch from both the
    // flat-to-moving heuristic and the ordinary absolute slope tolerance.
    b.current(GROUND, second.a, Source::Pwl(vec![(0., 0.), (10e-9, 1.)]));
    b.current(
        GROUND,
        first.a,
        Source::Pwl(vec![(0., 0.), (START, 0.), (PEAK, 1e-8), (END, 0.)]),
    );
    b.vccs(second.a, GROUND, first.y, GROUND, -1.);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: false,
            initial_step: 1e-9,
            max_step: 1e-9,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let mut corners = Vec::new();
    while sim.time < 7e-9 {
        let step = sim.step(7e-9)?.0;
        corners.push(step.end);
        let launch = step.end - second.td;
        let expected = launch.max(0.) / 10e-9 + 1e-8 * pulse(launch - TD);
        assert!((sim.voltage(second.y) - expected).abs() < 1e-12);
    }
    for t in [START, PEAK, END] {
        assert!(
            corners
                .iter()
                .any(|&end| (end - (t + TD + second.td)).abs() <= 1e-15),
            "{corners:?}"
        );
    }
    Ok(())
}

#[test]
fn independent_sine_taps_have_bounded_arrivals() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    b.voltage(
        input,
        GROUND,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., 1., 1e9],
            37e-12,
            100e-9,
        )?),
    );
    for td in [37e-12, 113.3e-12] {
        let tap = b.delay_tap(td)?;
        b.vccs(tap.a, GROUND, input, GROUND, -1.);
    }
    let circuit = b.build()?;
    for method in [
        Method::TrBdf2,
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::Gear2,
    ] {
        let mut sim = Simulator::new(
            circuit.clone(),
            Config {
                method,
                adaptive: false,
                initial_step: 37e-12,
                max_step: 37e-12,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut arrivals = 0;
        for _ in 0..10_000 {
            let next = sim.circuit.next_break(sim.time);
            let step = sim.step(100e-9)?.0;
            arrivals += usize::from(next == Some(step.end));
            if sim.time == 100e-9 {
                assert!(arrivals < 6000, "{arrivals} arrivals");
                break;
            }
        }
        assert_eq!(
            sim.time, 100e-9,
            "excessive steps with {method:?} and {arrivals} arrivals"
        );
    }
    Ok(())
}

#[test]
fn linear_delayed_sources_reject_partial_sensitivity_tables() -> Result<()> {
    for voltage_output in [true, false] {
        // E/G TD bind the linear input to a solver tap and control the
        // voltage or current stamp from its delayed output.
        let mut b = CircuitBuilder::new();
        let (input, out) = (b.node("in"), b.node("out"));
        b.voltage(input, GROUND, Source::Dc(1.));
        let tap = b.delay_tap(1e-9)?;
        b.vccs(tap.a, GROUND, input, GROUND, -2.);
        if voltage_output {
            b.vcvs(out, GROUND, tap.y, GROUND, 1.);
        } else {
            b.vccs(out, GROUND, tap.y, GROUND, 1.);
        }
        b.resistor(out, GROUND, 50.);
        let circuit = b.build()?;
        let pair = (out, GROUND);
        for result in [
            circuit.dc_sensitivity(pair, &Backend::Auto),
            circuit.ac_sensitivity(&[1e8], pair, &Backend::Auto),
        ] {
            assert!(result.unwrap_err().to_string().contains("(TD)"));
        }
    }
    Ok(())
}

#[test]
fn consecutive_nonzero_slope_changes_reach_the_cascaded_tap() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let first = b.delay_tap(4.)?;
    // All source+second-delay arrivals follow the 4..7 s interval,
    // leaving exactly one secant between consecutive upstream kinks.
    let second = b.delay_tap(11.375)?;
    b.current(
        GROUND,
        first.a,
        Source::Pwl(vec![(0., 0.), (1., 1.), (2., 3.), (3., 4.)]),
    );
    b.vccs(second.a, GROUND, first.y, GROUND, -1.);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    // Steps end exactly on the upstream corners, and on the following
    // secant used to recognize each change from slope 1 to 2 and back.
    for t in 1..=7 {
        sim.advance(f64::from(t))?;
    }
    let mut scheduled = vec![];
    while sim.time < 19. {
        let next = sim.circuit.next_break(sim.time);
        let step = sim.step(19.)?.0;
        if next == Some(step.end) {
            scheduled.push(step.end);
        }
    }
    for launch in [1., 2.] {
        let arrival = launch + first.td + second.td;
        assert!(
            scheduled.contains(&arrival),
            "missing {arrival} in {scheduled:?}"
        );
    }
    Ok(())
}

#[test]
fn trbdf2_checks_launch_secants_even_when_its_stage_lies_on_the_chord() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let tap = b.delay_tap(10.)?;
    b.smooth_current(GROUND, tap.a, |t| {
        let u = (t - 1.).max(0.);
        // C1 at t=1. At u=GAMMA and u=1 the voltage equals u, so
        // the embedded algebraic interpolation check sees zero defect.
        let v = u * u * (1. + GAMMA - u) / GAMMA;
        let slope = u * (2. * (1. + GAMMA) - 3. * u) / GAMMA;
        (v, slope)
    });
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::TrBdf2,
            adaptive: true,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    assert_eq!(sim.step(1.)?.0.end, 1.);
    assert!(sim.step(2.)?.0.end < 2.);
    assert!(sim.stats.lte_rejected > 0);
    Ok(())
}
