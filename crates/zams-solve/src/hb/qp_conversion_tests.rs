use super::*;
use crate::{
    AnalyticWaveform, CircuitBuilder, DelayTap, DeviceEval, EvalFlags, EvalPoint, LocalStamp,
    QpLattice, Source, XfSource,
};

const F1: f64 = 1.;
const F2: f64 = std::f64::consts::SQRT_2;
const CENTER: f64 = -0.3125;
const CHARGE: f64 = 0.09;
const DELAY: f64 = 0.17;
const FEEDBACK: f64 = 0.12;
const ONE: Z = Z::new(1., 0.);
const RECT: QpLattice = QpLattice::Box {
    k1_max: 1,
    k2_max: 2,
};
const DIAMOND: QpLattice = QpLattice::Diamond { order: 2 };

// The orbit has v = a = 0, but the cubic p²(v + beta*a) couples probe
// sidebands in both directions. Feedback exercises repeated conversion.
struct Mixer {
    nodes: [Node; 3],
    feedback: f64,
}

impl DeviceEval for Mixer {
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        row == 2 && (col != 2 || self.feedback != 0.)
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        self.resist_entry(row, col)
    }
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let x = p.x[0];
        let signal = p.x[1] + self.feedback * p.x[2];
        s.f[2] = -x * x * signal;
        s.q[2] = CHARGE * s.f[2];
        for (i, g) in [-2. * x * signal, -x * x, -self.feedback * x * x]
            .into_iter()
            .enumerate()
        {
            s.jf[6 + i] = g;
            s.jq[6 + i] = CHARGE * g;
        }
        EvalFlags::default()
    }
}

struct Fixture {
    circuit: Circuit,
    pump: Node,
    input: Node,
    tap: DelayTap,
}

fn mixer(second: bool, feedback: f64) -> Result<Fixture> {
    let mut b = CircuitBuilder::new();
    let pump = b.node("p");
    let input = b.node("v");
    let tap = b.delay_tap(DELAY)?;
    for (hz, amplitude, degrees) in [(F1, 0.8, 111.), (F2, 0.5, 53.)] {
        if hz == F2 && !second {
            continue;
        }
        let tone = AnalyticWaveform::parse("sin", &[0., amplitude, hz, 0., 0., degrees], 1e-3, 1.)?;
        b.current(GROUND, pump, Source::Analytic(tone));
    }
    b.named_current("probe", GROUND, input, Source::Dc(0.), ONE)?;
    b.resistor(pump, GROUND, 1.);
    b.resistor(input, GROUND, 1.);
    b.device(Box::new(Mixer {
        nodes: [pump, input, tap.a],
        feedback,
    }));
    Ok(Fixture {
        circuit: b.build()?,
        pump,
        input,
        tap,
    })
}

// Analytic coefficients of [0.8 cos(theta1+21°) + 0.5 cos(theta2-37°)]².
fn quadratic(a: i32, b: i32) -> Z {
    let magnitude = match (a.abs(), b.abs()) {
        (0, 0) => (0.8 * 0.8 + 0.5 * 0.5) / 2.,
        (2, 0) => 0.8 * 0.8 / 4.,
        (0, 2) => 0.5 * 0.5 / 4.,
        (1, 1) => 0.8 * 0.5 / 2.,
        _ => 0.,
    };
    let (s, c) = (21. * f64::from(a) - 37. * f64::from(b))
        .to_radians()
        .sin_cos();
    Z::new(c, s) * magnitude
}

fn delay(hz: f64) -> Z {
    let (s, c) = (-TAU * hz * DELAY).sin_cos();
    Z::new(c, s)
}

fn keys(lattice: QpLattice) -> Vec<(i32, i32)> {
    let (x, y) = match lattice {
        QpLattice::Box { k1_max, k2_max } => (k1_max as i32, k2_max as i32),
        QpLattice::Diamond { order } => (order as i32, order as i32),
    };
    let mut keys = Vec::new();
    for a in -x..=x {
        for b in -y..=y {
            if matches!(lattice, QpLattice::Box { .. }) || a.abs() + b.abs() <= x {
                keys.push((a, b));
            }
        }
    }
    keys
}

fn close(got: Z, want: Z, tolerance: f64) {
    assert!(
        (got - want).abs() <= tolerance,
        "{got:?} != {want:?}, tolerance {tolerance:e}"
    );
}

#[test]
fn cubic_signed_conversion_and_worker_reproducibility() -> Result<()> {
    let Fixture {
        circuit,
        tap,
        input,
        ..
    } = mixer(true, 0.)?;
    let phasor = Z::new(0.43, -0.77);
    let mut rhs = vec![Z::default(); 4];
    rhs[input.0] = phasor;
    for lattice in [RECT, DIAMOND] {
        let run = |workers| -> Result<Vec<Z>> {
            circuit.set_osdi_workers(workers);
            let orbit = circuit.harmonic_balance_qp(F1, F2, lattice)?;
            let keys = keys(lattice);
            assert!(orbit.signed_indices().eq(keys.iter().copied()));
            let pac = circuit.hb_qpac(&orbit, CENTER, &rhs)?;
            let pxf = circuit.hb_qpxf(&orbit, CENTER, (tap.y, GROUND))?;
            assert_eq!(pxf.sources, [XfSource::Current("probe".into())]);
            assert_eq!(keys.len(), pac.len());
            assert_eq!(keys.len(), pxf.points.len());
            for (i, &(a, b)) in keys.iter().enumerate() {
                let hz = CENTER + f64::from(a) * F1 + f64::from(b) * F2;
                assert!((hz - pxf.points[i].frequency_hz).abs() < 1e-15);
                let gain = quadratic(a, b) * Z::new(1., TAU * hz * CHARGE) * delay(hz);
                let want = gain * phasor;
                close(
                    pac[i][tap.y.0],
                    want,
                    if want == Z::default() {
                        1e-14
                    } else {
                        1e-10 * want.abs()
                    },
                );
                let want = quadratic(-a, -b) * Z::new(1., TAU * CENTER * CHARGE) * delay(CENTER);
                close(
                    pxf.points[i].gains[0],
                    want,
                    if want == Z::default() {
                        1e-14
                    } else {
                        1e-10 * want.abs()
                    },
                );
            }
            Ok(pac
                .into_iter()
                .flatten()
                .chain(pxf.points.into_iter().flat_map(|p| p.gains))
                .collect())
        };
        let bits = |v: Vec<Z>| {
            v.into_iter()
                .map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(run(1)?), bits(run(20)?));
    }
    Ok(())
}

// Explicit dense complex MNA from the four circuit equations. The expected
// wave stamp is a unilateral delay and the charge factor belongs to row h.
fn dense_matrix(f: &Fixture, keys: &[(i32, i32)]) -> Vec<Vec<Z>> {
    let n = 4 * keys.len();
    let mut m = vec![vec![Z::default(); n]; n];
    for (h, &(a, b)) in keys.iter().enumerate() {
        let row = |node: Node| 4 * h + node.0;
        let hz = CENTER + f64::from(a) * F1 + f64::from(b) * F2;
        for node in [f.pump, f.input, f.tap.a, f.tap.y] {
            m[row(node)][row(node)] = ONE;
        }
        m[row(f.tap.y)][row(f.tap.a)] -= delay(hz);
        for (l, &(u, v)) in keys.iter().enumerate() {
            let gain = quadratic(a - u, b - v) * Z::new(1., TAU * hz * CHARGE);
            m[row(f.tap.a)][4 * l + f.input.0] -= gain;
            m[row(f.tap.a)][4 * l + f.tap.a.0] -= gain * FEEDBACK;
        }
    }
    m
}

fn inner(x: &[Z], y: &[Z]) -> Z {
    x.iter()
        .zip(y)
        .fold(Z::default(), |s, (&a, &b)| s + a.conj() * b)
}

#[test]
fn dense_complex_adjoint_identity_and_same_window_forward_parity() -> Result<()> {
    let f = mixer(true, FEEDBACK)?;
    for lattice in [RECT, DIAMOND] {
        // The signed feedback capacitance has no decay certificate.
        // Keep the dense adjoint identity independent of publication.
        assert!(f.circuit.harmonic_balance_qp(F1, F2, lattice).is_err());
        let orbit = f.circuit.project_qp(F1, F2, lattice, None)?;
        let system = projected_conversion(&f.circuit, &orbit)?;
        let keys = keys(lattice);
        let m = dense_matrix(&f, &keys);
        let vector = |phase: f64| {
            (0..m.len())
                .map(|i| {
                    let t = (i + 1) as f64;
                    Z::new((t * phase).sin(), (t * (phase + 0.2)).cos())
                })
                .collect::<Vec<_>>()
        };
        let (x, readout) = (vector(0.67), vector(2.77));
        let ax: Vec<_> = m
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&x)
                    .fold(Z::default(), |s, (&a, &b)| s + a * b)
            })
            .collect();
        // A = D + E. Pick y = D^-H readout, so the production operator
        // gives A^H y = readout + E^H y without any iterative solve.
        let mut y = readout.clone();
        system.precondition(&mut y, Operator::Adjoint);
        let ahy: Vec<_> = system
            .mixing_product(&y, Operator::Adjoint)
            .into_iter()
            .zip(&readout)
            .map(|(e, &r)| e + r)
            .collect();
        let lhs = inner(&y, &ax);
        let rhs = inner(&ahy, &x);
        let defect = (lhs - rhs).abs() / lhs.abs().max(rhs.abs());
        assert!(
            defect <= 1e-12,
            "{lattice:?} inner-product defect {defect:e}"
        );
        for (i, &v) in ahy.iter().enumerate() {
            let adj = m
                .iter()
                .zip(&y)
                .fold(Z::default(), |s, (row, &w)| s + row[i].conj() * w);
            close(adj, v, 1e-12);
        }
        let mut diagonal: Vec<_> = ax
            .iter()
            .zip(system.mixing_product(&x, Operator::Forward))
            .map(|(&a, e)| a - e)
            .collect();
        system.precondition(&mut diagonal, Operator::Forward);
        for (&got, &want) in diagonal.iter().zip(&x) {
            close(got, want, 1e-12);
        }
        let (_, drives) = f.circuit.xf_drives();
        let points = system.pxf(&f.circuit.output_selector((f.tap.y, f.input))?, &drives)?;
        assert_eq!(points.len(), keys.len());
        let mut worst = 0_f64;
        for (l, point) in points.iter().enumerate() {
            let mut drive = vec![Z::default(); m.len()];
            drive[4 * l + f.input.0] = ONE;
            let forward = system.solve(drive, Operator::Forward)?;
            let center = 4 * (keys.len() / 2);
            let gain = forward[center + f.tap.y.0] - forward[center + f.input.0];
            let (a, b) = keys[l];
            // Squaring the pump preserves the parity of a+b at each mixing step.
            if (a + b) % 2 == 0 {
                let relative = (point.gains[0] - gain).abs() / gain.abs();
                assert!(
                    relative <= 1e-9,
                    "{lattice:?} input ({a},{b}) parity {relative:e}"
                );
                worst = worst.max(relative);
            } else {
                close(gain, Z::default(), 1e-14);
                close(point.gains[0], Z::default(), 1e-14);
            }
        }
        eprintln!("{lattice:?} inner-product defect {defect:e}, max forward/adjoint relative error {worst:e}");
    }
    Ok(())
}

fn projected_conversion(c: &Circuit, orbit: &crate::QpHarmonicBalance) -> Result<Conversion> {
    let plan = c.prepare_qp_conversion(orbit, Some(CENTER), 1)?;
    plan.factor(
        c,
        orbit
            .signed_indices()
            .map(|(a, b)| CENTER + f64::from(a).mul_add(F1, f64::from(b) * F2)),
    )
}

#[test]
fn one_tone_limit_matches_pac_and_pxf() -> Result<()> {
    let f = mixer(false, FEEDBACK)?;
    let (driven, seed) = f.circuit.driven_hb(F1, 2, None)?;
    let hb = HarmonicBalance {
        frequency_hz: F1,
        harmonics: driven.stationary_counted(seed)?.0,
        fft_size: driven.system.n,
    };
    let drive = f.circuit.ac_rhs(Some("probe"))?;
    let output = (f.tap.y, GROUND);
    let single = super::parity::reference(&f.circuit, &hb, CENTER)?;
    let orbit = f.circuit.project_qp(F1, F2, DIAMOND, None)?;
    let two = projected_conversion(&f.circuit, &orbit)?;
    let selector = f.circuit.output_selector(output)?;
    let (_, drives) = f.circuit.xf_drives();
    let pac = single.pac(&f.circuit, &drive)?;
    let pxf = single.pxf(&selector, &drives)?;
    let qp = two.pac(&f.circuit, &drive)?;
    let xf = two.pxf(&selector, &drives)?;
    for (i, (a, b)) in orbit.signed_indices().enumerate() {
        let h = (a + 2) as usize;
        for (j, &z) in qp[i].iter().enumerate() {
            close(z, if b == 0 { pac[h][j] } else { Z::default() }, 1e-12);
        }
        close(
            xf[i].gains[0],
            if b == 0 {
                pxf[h].gains[0]
            } else {
                Z::default()
            },
            1e-12,
        );
    }
    Ok(())
}

// The orbit is independent of this small-signal capacitance because v=0.
// On both unshifted grids T_m(cos(theta)) aliases to cos(2 theta). Only
// comparison of nonzero differences on phase-shifted grids resolves it.
struct AliasedCharge {
    nodes: [Node; 2],
    degree: usize,
}
impl DeviceEval for AliasedCharge {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let (x, v) = (p.x[0], p.x[1]);
        let (mut prev, mut t) = (1., x);
        let (mut dprev, mut dt) = (0., 1.);
        for _ in 1..self.degree {
            (dprev, dt) = (dt, 2. * (t + x * dt) - dprev);
            (prev, t) = (t, 2. * x * t - prev);
        }
        s.q[1] = 1e-18 * t * v;
        s.jq[2] = 1e-18 * dt * v;
        s.jq[3] = 1e-18 * t;
        EvalFlags::default()
    }
}

#[test]
fn shifted_grids_reject_aliased_charge_jacobian_on_either_axis() -> Result<()> {
    for (hz, degree) in [(F1, 8 * 17 - 2), (F2, 16 * 33 - 2)] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let v = b.node("v");
        let tone = AnalyticWaveform::parse("sin", &[0., 1., hz, 0., 0., 90.], 1e-3, 1.)?;
        b.current(GROUND, p, Source::Analytic(tone));
        b.resistor(p, GROUND, 1.);
        b.resistor(v, GROUND, 1.);
        b.device(Box::new(AliasedCharge {
            nodes: [p, v],
            degree,
        }));
        let c = b.build()?;
        assert!(c.harmonic_balance_qp(F1, F2, RECT).is_err());
        let orbit = c.project_qp(F1, F2, RECT, None)?;
        for result in [
            c.hb_qpac(&orbit, CENTER, &[ONE, ONE]).map(|_| ()),
            c.hb_qpxf(&orbit, CENTER, (v, GROUND)).map(|_| ()),
        ] {
            let err = result.unwrap_err();
            assert!(
                err.to_string().contains("unresolved HB PAC Jacobian"),
                "{err}"
            );
        }
    }
    Ok(())
}

#[test]
fn overlap_uses_actual_lattice_differences_and_rejects_invalid_input() -> Result<()> {
    let f = mixer(true, 0.)?;
    let c = &f.circuit;
    let drive = c.ac_rhs(Some("probe"))?;
    let mut orbit = c.harmonic_balance_qp(F1, F2, QpLattice::Diamond { order: 1 })?;
    for center in [0., F1, -(F2 - F1) / 2., (F1 + F2).next_up() / 2.] {
        let err = c.hb_qpac(&orbit, center, &drive).unwrap_err();
        assert!(err.to_string().contains("overlapping"), "{err}");
    }
    for center in [2_f64.powi(60), -2_f64.powi(60)] {
        for err in [
            c.hb_qpac(&orbit, center, &drive).unwrap_err(),
            c.hb_qpxf(&orbit, center, (f.tap.y, GROUND)).unwrap_err(),
        ] {
            assert!(err.to_string().contains("after adding the center"), "{err}");
        }
    }
    // (+2,+2) is in the rectangular difference set but outside the diamond's.
    c.hb_qpac(&orbit, F1 + F2, &drive)?;
    let rect = c.harmonic_balance_qp(F1, F2, RECT)?;
    let err = c.hb_qpxf(&rect, F1 + F2, (f.tap.y, GROUND)).unwrap_err();
    assert!(err.to_string().contains("overlapping"), "{err}");
    assert!(c.hb_qpac(&orbit, f64::NAN, &drive).is_err());
    assert!(c.hb_qpac(&orbit, CENTER, &drive[1..]).is_err());
    assert!(c.hb_qpxf(&orbit, CENTER, (Node(1000), GROUND)).is_err());
    orbit.indices.remove(1);
    assert!(c.hb_qpac(&orbit, CENTER, &drive).is_err());
    Ok(())
}

#[test]
fn qpac_and_qpxf_accept_an_expanded_orbit() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 2.);
    let tone = AnalyticWaveform::parse("sin", &[0., 1., F1], 1e-3, 1.)?;
    b.named_current("probe", GROUND, out, Source::Analytic(tone), ONE)?;
    let c = b.build()?;
    let orbit = c.harmonic_balance_qp_with_options(
        F1,
        F2,
        QpLattice::Box {
            k1_max: 8,
            k2_max: 4,
        },
        crate::QpOptions::default(),
    )?;
    assert_eq!(orbit.fft_size, [64, 32]);
    let center = orbit.signed_indices().position(|k| k == (0, 0)).unwrap();
    let pac = c.hb_qpac(&orbit, CENTER, &[ONE])?;
    let pxf = c.hb_qpxf(&orbit, CENTER, (out, GROUND))?;
    assert_eq!(pac[center][out.0], ONE * 2.);
    assert_eq!(pxf.points[center].gains[0], ONE * 2.);
    Ok(())
}

#[test]
fn qp_conversion_rejects_overflowing_bias_and_invalid_signed_index() -> Result<()> {
    let f = mixer(true, 0.)?;
    let c = &f.circuit;
    let drive = c.ac_rhs(Some("probe"))?;
    let mut orbit = c.harmonic_balance_qp(F1, F2, DIAMOND)?;
    let original = orbit.harmonics[1][f.input.0];
    orbit.harmonics[1][f.input.0] = Z::new(f64::MAX, 0.);
    let err = c.hb_qpac(&orbit, CENTER, &drive).unwrap_err();
    assert!(
        err.to_string().contains("non-finite HB phase state"),
        "{err}"
    );
    orbit.harmonics[1][f.input.0] = original;
    orbit.indices[1] = (1, i32::MIN);
    assert!(c.hb_qpac(&orbit, CENTER, &drive).is_err());
    assert!(!orbit.signed_indices().any(|(_, b)| b == i32::MIN));
    Ok(())
}

#[test]
fn qp_conversion_rechecks_a_supplied_orbit_on_the_receiving_circuit() -> Result<()> {
    // At zero bias the independent RC branch has identical coefficients
    // for both signs of its pole. Only the first circuit is stable.
    let circuit = |gain| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let pump = b.node("pump");
        let x = b.node("x");
        let tone = AnalyticWaveform::parse("sin", &[0., 1., F1], 1e-3, 1.)?;
        b.current(GROUND, pump, Source::Analytic(tone));
        b.resistor(pump, GROUND, 1.);
        b.resistor(x, GROUND, 1.);
        b.capacitor(x, GROUND, 1.);
        b.vccs(GROUND, x, x, GROUND, gain);
        Ok((b.build()?, pump))
    };
    let (stable, _) = circuit(0.)?;
    let orbit = stable.harmonic_balance_qp(F1, F2, DIAMOND)?;
    let (unstable, pump) = circuit(2.)?;
    let pac = unstable.hb_qpac(&orbit, CENTER, &[ONE, Z::default()]);
    let pxf = unstable.hb_qpxf(&orbit, CENTER, (pump, GROUND));
    for err in [pac.err(), pxf.err()] {
        let err = err.expect("conversion accepted an unstable pump");
        assert!(err.to_string().contains("unstable orbit"), "{err}");
    }
    Ok(())
}
