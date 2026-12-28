//! A memoryless cubic driven by two independently phased current sources.
use super::*;
use crate::{
    AnalyticWaveform, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source, Tline,
    GROUND,
};
use std::{
    collections::HashSet,
    sync::{Arc, Mutex},
    thread::ThreadId,
};

const F1: f64 = 1e6;
const F2: f64 = F1 * std::f64::consts::SQRT_2;
const A: f64 = 0.8;
const A3: f64 = 1.25;
const DELAY: f64 = 0.13 / F1;
const BOX: QpLattice = QpLattice::Box {
    k1_max: 3,
    k2_max: 3,
};
const DIAMOND: QpLattice = QpLattice::Diamond { order: 3 };

struct Cubic {
    nodes: [Node; 2],
    charge: f64,
}

impl DeviceEval for Cubic {
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        (row, col) == (1, 0)
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        self.charge != 0. && self.resist_entry(row, col)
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
        self.charge != 0.
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[1] = -A3 * p.x[0].powi(3);
        s.jf[2] = -3. * A3 * p.x[0].powi(2);
        s.q[1] = self.charge * s.f[1];
        s.jq[2] = self.charge * s.jf[2];
        EvalFlags::default()
    }
}

fn mixer(b: f64, charge: f64, delay: bool) -> Result<(Circuit, Node, Node)> {
    let mut builder = CircuitBuilder::new();
    let p = builder.node("in");
    let mixer = builder.node("mix");
    for (hz, peak, degrees) in [(F1, A, 90.), (F2, b, 90.)] {
        let tone = AnalyticWaveform::parse("sin", &[0., peak, hz, 0., 0., degrees], 1e-9, 1.)?;
        builder.current(GROUND, p, Source::Analytic(tone));
    }
    builder.resistor(p, GROUND, 1.);
    builder.device(Box::new(Cubic {
        nodes: [p, mixer],
        charge,
    }));
    let out = if delay {
        let out = builder.node("out");
        builder.tline(Tline {
            p1: mixer,
            n1: GROUND,
            p2: out,
            n2: GROUND,
            z0: 1.,
            td: DELAY,
        })?;
        out
    } else {
        mixer
    };
    // A matched line presents one ohm at its input at every signed frequency.
    builder.resistor(out, GROUND, 1.);
    Ok((builder.build()?, p, out))
}

fn close(actual: Z, expected: Z, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual:?} vs {expected:?}, tolerance {tol:e}"
    );
}

fn bits(z: &Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

#[test]
fn mixer_reltol_controls_shifted_grid_truncation() -> Result<()> {
    let deck = "Vcc vcc 0 3
                Vlo lp ln SIN(0 0.1 10meg)
                Rl1 lp lb 1k
                Rl2 ln lb 1k
                Vlb lb 0 2
                Vrf r 0 SIN(0.8 0.01 9.3meg)
                Q1 c1 lp t qn
                Q2 c2 ln t qn
                Q3 t r e qn
                Re e 0 100
                R1 vcc c1 1k
                R2 vcc c2 1k
                C1 c1 0 5p
                C2 c2 0 5p
                .model qn npn(is=1e-16 bf=100 vaf=50 cje=0.1p cjc=0.05p tf=5p)";
    let lattice = QpLattice::Box {
        k1_max: 15,
        k2_max: 3,
    };
    let strict = crate::parse_netlist(&format!("{deck}\n.options reltol=1e-6"))?;
    let err = strict
        .harmonic_balance_qp(10e6, 9.3e6, lattice)
        .unwrap_err();
    assert!(err.to_string().contains("exceeds 1e-6"), "{err}");

    // The difference tone is harmonic seven of the common 10 us period.
    let reference = crate::parse_netlist(deck)?;
    let [p, n] = ["c1", "c2"].map(|name| reference.probe_node(name).unwrap().0);
    let shot = super::super::core_tests::shooting_peak(reference, 10e-6, 7, |x| x[p] - x[n])?;
    let run = |workers| -> Result<_> {
        let c = crate::parse_netlist(deck)?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance_qp(10e6, 9.3e6, lattice)?;
        assert!((1e-6..=1e-5).contains(&hb.truncation_defect));
        // Differential 700 kHz peak from shooting over the common 10 us period.
        let [a, b] =
            ["c1", "c2"].map(|name| hb.coefficient(1, -1, c.probe_node(name).unwrap()).unwrap());
        let peak = (a - b) * 2.;
        assert!((peak.abs() - 0.034675).abs() < 1e-6, "{peak:?}");
        assert!((peak - shot).abs() < 1e-7, "{peak:?} vs {shot:?}");
        Ok((
            hb.truncation_defect.to_bits(),
            hb.harmonics.iter().flatten().map(bits).collect::<Vec<_>>(),
        ))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn cubic_im3_peak_amplitudes_and_thread_reproducibility() -> Result<()> {
    let b = 0.375;
    let (c, _, out) = mixer(b, 0., false)?;
    for shape in [DIAMOND, BOX] {
        c.set_osdi_workers(1);
        let orbit = c.harmonic_balance_qp(F1, F2, shape)?;
        c.set_osdi_workers(20);
        let parallel = c.harmonic_balance_qp(F1, F2, shape)?;
        assert_eq!(orbit.indices, parallel.indices);
        assert_eq!(
            orbit.indices.len(),
            match shape {
                QpLattice::Diamond { .. } => 13,
                _ => 25,
            }
        );
        for (x, y) in orbit
            .harmonics
            .iter()
            .flatten()
            .zip(parallel.harmonics.iter().flatten())
        {
            assert_eq!(
                [x.re.to_bits(), x.im.to_bits()],
                [y.re.to_bits(), y.im.to_bits()]
            );
        }
        for (a, k, peak) in [
            (2, -1, 0.75 * A3 * A * A * b),
            (-1, 2, 0.75 * A3 * A * b * b),
        ] {
            close(
                orbit.coefficient(a, k, out).unwrap() * 2.,
                Z::new(peak, 0.),
                1e-12,
            );
        }
        assert!(orbit.coefficient(2, 2, out).is_some() == matches!(shape, QpLattice::Box { .. }));
    }
    Ok(())
}

#[test]
fn signed_charge_and_delay_at_negative_physical_frequency() -> Result<()> {
    let b = 0.375;
    let charge = 0.3 / (TAU * F1);
    let (c, _, out) = mixer(b, charge, true)?;
    c.set_osdi_workers(1);
    let orbit = c.harmonic_balance_qp(F1, F2, DIAMOND)?;
    c.set_osdi_workers(20);
    let parallel = c.harmonic_balance_qp(F1, F2, DIAMOND)?;
    let words = |orbit: &QpHarmonicBalance| {
        std::iter::once(orbit.truncation_defect.to_bits())
            .chain(orbit.harmonics.iter().flatten().flat_map(bits))
            .collect::<Vec<_>>()
    };
    assert_eq!(words(&orbit), words(&parallel));
    let hz = F1 - 2. * F2; // (1,-2) belongs to the stored half.
    let response = Z::new(1., TAU * hz * charge) * super::super::phase(-TAU * hz * DELAY);
    let expected = response * (0.375 * A3 * A * b * b);
    close(orbit.coefficient(1, -2, out).unwrap(), expected, 1e-12);
    close(
        orbit.coefficient(-1, 2, out).unwrap(),
        expected.conj(),
        1e-12,
    );
    Ok(())
}

#[test]
fn qp_preconditioner_matches_fresh_stamps_at_zero_ulp() -> Result<()> {
    use super::super::Matrix;

    let mut g = Matrix::new(2);
    g.add(0, 0, 2.);
    g.add(1, 0, 1.);
    g.add(1, 1, 4.);
    let mut c = Matrix::new(2);
    c.add(1, 1, -1e-7);
    let samples = [(g.clone(), c), (g.clone(), Matrix::new(2))];
    for lattice in [BOX, QpLattice::Diamond { order: 4 }] {
        let grid = Torus::new(F1, F2, lattice)?;
        let count = grid.indices.len();
        let waves: Vec<_> = grid
            .omega
            .iter()
            .map(|&w| {
                // Combining these gains before adding them to G would retain
                // the unit off-diagonal entry instead of rounding it away.
                vec![
                    (1, 0, Z::new(1e16, 0.)),
                    (1, 0, Z::new(-1e16, 0.)),
                    (1, 0, Z::new(0.25, w * 1e-8)),
                ]
            })
            .collect();
        let run = |workers, prepared: bool| -> Result<Vec<u64>> {
            let mut blocks = Blocks::new(&g, count)?;
            let plan = prepared
                .then(|| QpPreconditioner::prepare(&blocks, waves.clone()))
                .transpose()?;
            let mut words = Vec::new();
            // Repeat an identical refresh, then change the charge mean.
            for (step, jacobians) in [&samples[..], &samples[..], &samples[..1]]
                .into_iter()
                .enumerate()
            {
                if let Some(plan) = &plan {
                    plan.factor(&mut blocks, workers, &grid, jacobians)?;
                } else {
                    blocks.factor(workers, jacobians, &waves, |i| grid.omega[i])?;
                }
                for (i, block) in blocks.factors.iter().enumerate() {
                    let (a, b) = grid.indices[i];
                    let w = TAU * f64::from(a).mul_add(F1, f64::from(b) * F2);
                    let mean_c = -1e-7 / jacobians.len() as f64;
                    let expected = [
                        Z::new(2., w * 0.),
                        Z::new(0.25, w * 1e-8),
                        Z::new(4., w * mean_c),
                    ];
                    assert!(
                        block.values.iter().map(bits).eq(expected.iter().map(bits)),
                        "band ({a},{b})"
                    );
                    assert_eq!(
                        block.lu.stats().factor_calls,
                        1 + u64::from(step == 2 && i != 0)
                    );
                    words.extend(block.values.iter().flat_map(bits));
                }
                let rhs = vec![vec![Z::new(-0., 1.), Z::new(2., -0.)]; count];
                words.extend(blocks.solve(rhs).into_iter().map(f64::to_bits));
            }
            assert!(words.contains(&(-0.0_f64).to_bits()));
            Ok(words)
        };
        let reference = run(1, false)?;
        for (workers, prepared) in [(20, false), (1, true), (20, true)] {
            assert_eq!(
                run(workers, prepared)?,
                reference,
                "{lattice:?} {workers} {prepared}"
            );
        }
    }
    Ok(())
}

#[test]
fn qp_parallel_block_means_match_ordered_gathers_and_fresh_lu() -> Result<()> {
    use super::super::{ComplexGpLu, Matrix};

    let grid = Torus::new(F1, F2, BOX)?;
    let phases = grid.size.iter().product::<usize>();
    // Enough entries for twenty row partitions, with a short final range.
    let dim = 259;
    let mut pattern = Matrix::new(dim);
    for i in 0..dim {
        for j in [i, (i + 1) % dim, (i + 2) % dim] {
            pattern.add(i, j, 1.);
        }
    }
    let mut samples = Vec::new();
    for t in 0..phases {
        let mut g = Matrix::new(dim);
        let mut c = Matrix::new(dim);
        for i in 0..dim {
            g.add(i, i, 4. + i as f64 / 17.);
            // Cancellation across phases and an equally sized stamp that
            // moves outside the target row on alternate phases.
            if t < 3 {
                g.add(i, (i + 1) % dim, [1e16, 1., -1e16][t]);
            }
            g.add(i, (i + 2 + t % 2) % dim, -0.25);
            c.add(i, (i + t % 3) % dim, -1e-9);
        }
        g.freeze();
        samples.push((g, c));
    }
    let count = grid.indices.len();
    let rhs = vec![vec![Z::new(-0., 1.); dim]; count];
    let mut blocks = Blocks::new(&pattern, count)?;
    let plan = QpPreconditioner::prepare(&blocks, vec![vec![]; count])?;
    // Shrink to one sample, then reuse the same buffers for the full grid.
    for samples in [&samples[..], &samples[3..4], &samples[..]] {
        let mut mean = Vec::new();
        for j in 0..dim {
            let pat = &blocks.pattern;
            for &i in &pat.row_idx[pat.col_ptr[j]..pat.col_ptr[j + 1]] {
                let mut sum = Z::default();
                for (g, c) in samples {
                    sum += Z::new(g.get(i, j), c.get(i, j));
                }
                mean.push(Z::new(
                    sum.re / samples.len() as f64,
                    sum.im / samples.len() as f64,
                ));
            }
        }
        let mut expected = rhs.clone();
        for (&omega, column) in grid.omega.iter().zip(&mut expected) {
            let values: Vec<_> = mean.iter().map(|v| Z::new(v.re, omega * v.im)).collect();
            let mut lu = ComplexGpLu::analyze(&blocks.pattern)?;
            lu.factor(&values)?;
            lu.solve(column, &mut vec![Z::default(); dim]);
        }
        for workers in [1, 20] {
            plan.factor(&mut blocks, workers, &grid, samples)?;
            for (block, &omega) in blocks.factors.iter().zip(&grid.omega) {
                for (a, v) in block.values.iter().zip(&mean) {
                    assert_eq!(bits(a), bits(&Z::new(v.re, omega * v.im)));
                }
            }
            let mut actual = rhs.clone();
            blocks.solve_into(&mut actual, &mut Vec::new());
            assert!(actual
                .iter()
                .flatten()
                .map(bits)
                .eq(expected.iter().flatten().map(bits)));
        }
    }
    Ok(())
}

#[test]
fn qp_preconditioner_refreshes_signed_dc_and_resolves_close_beats() -> Result<()> {
    use super::super::Matrix;

    // Just outside the alias guard. The (1,-1) bin has negative frequency
    // even though its first index is positive.
    let delta = 128. * f64::EPSILON;
    let grid = Torus::new(
        1.,
        1. + delta,
        QpLattice::Box {
            k1_max: 4,
            k2_max: 2,
        },
    )?;
    let count = grid.indices.len();
    let beat = grid.indices.binary_search(&(1, -1)).unwrap();
    let mut g = Matrix::new(1);
    g.add(0, 0, 2.);
    let mut c = Matrix::new(1);
    c.add(0, 0, -0.25);
    let resistive = [(g.clone(), Matrix::new(1))];
    let reactive = [(g.clone(), c)];
    let run = |workers| -> Result<_> {
        let mut blocks = Blocks::new(&g, count)?;
        let plan = QpPreconditioner::prepare(&blocks, vec![vec![]; count])?;
        let mut words = Vec::new();
        // At DC the only change in either direction is the zero sign.
        for (samples, calls, dc_im, beat_im) in [
            (&resistive, 1, 0., -0.),
            (&reactive, 2, -0., TAU * delta * 0.25),
            (&reactive, 2, -0., TAU * delta * 0.25),
            (&resistive, 3, 0., -0.),
        ] {
            plan.factor(&mut blocks, workers, &grid, samples)?;
            for (i, block) in blocks.factors.iter().enumerate() {
                assert_eq!(block.lu.stats().factor_calls, calls, "band {i}");
                words.extend(bits(&block.values[0]));
            }
            for (i, im) in [(0, dc_im), (beat, beat_im)] {
                assert_eq!(bits(&blocks.factors[i].values[0]), bits(&Z::new(2., im)));
            }
            let rhs = vec![vec![Z::new(1., -0.)]; count];
            words.extend(blocks.solve(rhs).into_iter().map(f64::to_bits));
        }
        Ok(words)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn qp_preconditioner_reports_first_singular_band_and_recovers() -> Result<()> {
    use super::super::Matrix;

    let grid = Torus::new(F1, F2, BOX)?;
    let count = grid.indices.len();
    let first = grid.indices.binary_search(&(1, -1)).unwrap();
    let second = grid.indices.binary_search(&(3, 2)).unwrap();
    // Off-diagonal wave stamps in reverse CSC order. At unit conductance
    // two separate worker partitions encounter a zero determinant.
    let waves: Vec<_> = (0..count)
        .map(|i| {
            let gain = if i == first || i == second { 1. } else { 0.5 };
            vec![(0, 1, Z::new(0., gain)), (1, 0, Z::new(0., -gain))]
        })
        .collect();
    let mut pattern = Matrix::new(2);
    for i in 0..2 {
        pattern.add(i, i, 1.);
        pattern.add(i, 1 - i, 1.);
    }
    let samples = |conductance| {
        let mut g = Matrix::new(2);
        g.add(0, 0, conductance);
        g.add(1, 1, conductance);
        [(g, Matrix::new(2))]
    };
    let good = samples(2.);
    let singular = samples(1.);
    let rhs = vec![vec![Z::new(1., -0.), Z::new(-0., 2.)]; count];
    let mut fresh = Blocks::new(&pattern, count)?;
    fresh.factor(1, &good, &waves, |i| grid.omega[i])?;
    let reference = fresh
        .solve(rhs.clone())
        .into_iter()
        .map(f64::to_bits)
        .collect::<Vec<_>>();
    let plan = QpPreconditioner::prepare(&fresh, waves)?;
    for workers in [1, 20] {
        let mut blocks = Blocks::new(&pattern, count)?;
        plan.factor(&mut blocks, workers, &grid, &good)?;
        for _ in 0..2 {
            let err = plan
                .factor(&mut blocks, workers, &grid, &singular)
                .unwrap_err();
            assert!(
                err.to_string()
                    .contains(&format!("harmonic {first} preconditioner")),
                "{err}"
            );
        }
        // A failed pass can leave a mixture of old, invalid and updated LUs.
        plan.factor(&mut blocks, workers, &grid, &good)?;
        let restored = blocks
            .solve(rhs.clone())
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>();
        assert_eq!(restored, reference);
    }
    Ok(())
}

#[test]
fn qp_preconditioner_rejects_missing_or_inconsistent_wave_slots() -> Result<()> {
    let mut g = super::super::Matrix::new(2);
    g.add(0, 0, 2.);
    g.add(1, 1, 4.);
    let blocks = Blocks::new(&g, 2)?;
    let a = (0, 0, Z::new(1., 0.));
    let b = (1, 1, Z::new(1., 0.));
    let missing = (1, 0, Z::new(1., 0.));
    for waves in [
        vec![vec![a]],
        vec![vec![missing], vec![missing]],
        vec![vec![a, b], vec![b, a]],
        vec![vec![a], vec![]],
    ] {
        assert!(QpPreconditioner::prepare(&blocks, waves).is_err());
    }
    Ok(())
}

#[test]
fn vanishing_probe_matches_pac_and_zero_probe_matches_hb() -> Result<()> {
    let charge = 0.1 / (TAU * F1);
    let (pump, p, _) = mixer(0., charge, false)?;
    let hb = pump.harmonic_balance(F1, 3)?;
    let zero = pump.harmonic_balance_qp(F1, F2, BOX)?;
    for (&(a, b), block) in zero.indices.iter().zip(&zero.harmonics) {
        for (i, &v) in block.iter().enumerate() {
            close(
                v,
                if b == 0 {
                    hb.harmonics[a as usize][i]
                } else {
                    Z::default()
                },
                1e-11,
            );
        }
    }
    let mut rhs = vec![Z::default(); hb.harmonics[0].len()];
    rhs[p.0].re = 1.;
    let pac = pump.hb_pac(&hb, F2, &rhs)?;
    // Divide out the actual Fourier drive. An identically zero mixing
    // sideband then fails even as the probe amplitude approaches zero.
    for peak in [2e-5, 2e-6] {
        let (weak, _, _) = mixer(peak, charge, false)?;
        let orbit = weak.harmonic_balance_qp(F1, F2, BOX)?;
        for (i, block) in pac.iter().enumerate() {
            for (j, &v) in block.iter().enumerate() {
                close(
                    orbit.coefficient(i as i32 - 3, 1, Node(j)).unwrap() * (2. / peak),
                    v,
                    1e-9,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn commensurability_and_grid_limits() {
    // 3*f1=2*f2 aliases distinct retained bins, including conjugate pairs.
    for hz in [1.5, 1.5 * (1. + 60. * f64::EPSILON)] {
        assert!(Torus::new(1., hz, DIAMOND).is_err());
    }
    assert!(Torus::new(1., 1.5 * (1. + 68. * f64::EPSILON), DIAMOND).is_ok());
    assert!(Torus::new(1., 1.5, QpLattice::Diamond { order: 2 }).is_ok());
    assert!(Torus::new(
        1.,
        1.5,
        QpLattice::Box {
            k1_max: 2,
            k2_max: 2
        }
    )
    .is_err());
    assert_eq!(
        Torus::new(F1, F2, QpLattice::Diamond { order: 7 })
            .unwrap()
            .size,
        [32, 32]
    );
    for order in [0, 8, usize::MAX] {
        assert!(Torus::new(F1, F2, QpLattice::Diamond { order }).is_err());
    }
    for hz in [0., -1., f64::NAN, f64::INFINITY, f64::MAX] {
        assert!(Torus::new(F1, hz, BOX).is_err());
    }
}

#[test]
fn explicit_options_match_legacy_coefficients_and_defect_bit_for_bit() -> Result<()> {
    let (c, _, _) = mixer(0.375, 0.3 / (TAU * F1), true)?;
    for lattice in [BOX, QpLattice::Diamond { order: 7 }] {
        let legacy = c.harmonic_balance_qp(F1, F2, lattice)?;
        let orbit = c.harmonic_balance_qp_with_options(F1, F2, lattice, QpOptions::default())?;
        assert_eq!(orbit.fft_size, legacy.fft_size);
        assert_eq!(orbit.indices, legacy.indices);
        assert_eq!(
            orbit.truncation_defect.to_bits(),
            legacy.truncation_defect.to_bits()
        );
        for (block, reference) in orbit.harmonics.iter().zip(legacy.harmonics) {
            assert_eq!(block.len(), reference.len());
            for (z, r) in block.iter().zip(reference) {
                assert_eq!(
                    [z.re.to_bits(), z.im.to_bits()],
                    [r.re.to_bits(), r.im.to_bits()]
                );
            }
        }
    }
    Ok(())
}

#[test]
fn explicit_sample_caps_allow_4096_and_8192_point_solves() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    let cap = 0.25 / (TAU * F1);
    b.capacitor(out, GROUND, cap);
    for hz in [F1, F2] {
        let tone = AnalyticWaveform::parse("sin", &[0., A, hz, 0., 0., 90.], 1e-9, 1.)?;
        b.current(GROUND, out, Source::Analytic(tone));
    }
    let sim = Simulator::new(b.build()?, crate::Config::default(), vec![], true)?;
    for (k1_max, cap_samples, size) in [(8, 4096, [64, 64]), (16, 8192, [128, 64])] {
        let lattice = QpLattice::Box { k1_max, k2_max: 8 };
        let err = sim.harmonic_balance_qp(F1, F2, lattice).unwrap_err();
        assert!(err.to_string().contains("1024 samples"), "{err}");
        let options = QpOptions {
            max_samples: cap_samples,
            ..Default::default()
        };
        let orbit = sim.harmonic_balance_qp_with_options(F1, F2, lattice, options)?;
        assert_eq!(orbit.fft_size, size);
        assert!(orbit.truncation_defect <= 1e-6);
        for (a, k, hz) in [(1, 0, F1), (0, 1, F2)] {
            close(
                orbit.coefficient(a, k, out).unwrap(),
                Z::new(A / 2., 0.) / Z::new(1., TAU * hz * cap),
                1e-14,
            );
        }
    }
    Ok(())
}

#[test]
fn options_reject_excess_samples_bytes_and_odd_verification_work() -> Result<()> {
    let (c, _, _) = mixer(0.375, 0., false)?;
    let options = QpOptions::default();
    let reject = |lattice, opts, message: &str| {
        let err = c
            .harmonic_balance_qp_with_options(F1, F2, lattice, opts)
            .unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
    };
    for max_samples in [4095, 8193, usize::MAX] {
        reject(
            BOX,
            QpOptions {
                max_samples,
                ..options
            },
            "max_samples",
        );
    }
    for max_bytes in [0, 512 * 1024 * 1024 + 1, usize::MAX] {
        reject(
            BOX,
            QpOptions {
                max_bytes,
                ..options
            },
            "max_bytes",
        );
    }
    // The coarse waveforms alone fit, but the odd verification grid does not.
    reject(
        BOX,
        QpOptions {
            max_bytes: 64 * 1024,
            ..options
        },
        "incremental memory",
    );
    let large = QpLattice::Box {
        k1_max: 16,
        k2_max: 8,
    };
    reject(
        large,
        QpOptions {
            max_samples: 8191,
            ..options
        },
        "8191 samples",
    );
    reject(
        QpLattice::Diamond { order: usize::MAX },
        options,
        "bounded lattice orders",
    );
    // A 1024 x 8 torus has the same coarse count as 128 x 64, but its
    // 2049-point direct DFT dominates verification.
    reject(
        QpLattice::Box {
            k1_max: 128,
            k2_max: 1,
        },
        QpOptions {
            max_samples: 8192,
            ..options
        },
        "odd-DFT",
    );
    Ok(())
}

#[test]
fn allocation_preflight_counts_parallel_sources_and_elements() -> Result<()> {
    let circuit = |sources: usize, resistors: usize| -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        for _ in 0..sources {
            b.current(GROUND, p, Source::Dc(1.));
        }
        for _ in 0..resistors {
            b.resistor(p, GROUND, 2.);
        }
        b.build()
    };
    let lattice = QpLattice::Diamond { order: 1 };
    let check = |c: &Circuit, max_bytes| {
        QpOptions {
            max_bytes,
            ..Default::default()
        }
        .check_grid(c, lattice)
    };
    let single = circuit(0, 0)?;
    // Find the budget of this exact grid and matrix pattern on this platform.
    let (mut lo, mut hi) = (1, QpOptions::default().max_bytes);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if check(&single, mid).is_ok() {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    check(&single, lo)?;
    const COUNT: usize = 256;
    for (c, bytes_per_element) in [
        // A private source tuple and its independent DC bias.
        (
            circuit(COUNT, 0)?,
            size_of::<(Node, Node, Source)>() + size_of::<f64>(),
        ),
        // Each resistor also has a separate linear branch stamp.
        (
            circuit(0, COUNT)?,
            size_of::<(Node, Node, f64)>() + size_of::<(Node, Node, Node, Node, f64)>(),
        ),
    ] {
        let err = check(&c, lo + COUNT * bytes_per_element - 1).unwrap_err();
        assert!(err.to_string().contains("exceeds max_bytes"), "{err}");
    }
    Ok(())
}

#[test]
fn conversion_preflights_both_jacobian_grids_before_sampling() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..28).map(|i| b.node(&format!("n{i}"))).collect();
    for (i, &node) in nodes.iter().enumerate() {
        b.resistor(node, GROUND, 1.);
        for &other in &nodes[..i] {
            b.resistor(node, other, 1.);
        }
    }
    let c = b.build()?;
    let lattice = QpLattice::Box {
        k1_max: 4,
        k2_max: 8,
    };
    let (size, _) = QpOptions::default().check_grid(&c, lattice)?;
    let grid = Torus::from_size(F1, F2, lattice, size)?;
    let rhs = vec![Z::default(); nodes.len()];
    let orbit = QpHarmonicBalance {
        frequencies_hz: [F1, F2],
        fft_size: size,
        harmonics: vec![rhs.clone(); grid.indices.len()],
        indices: grid.indices,
        truncation_defect: 0.,
    };
    // This orbit fits the solve budget. Conversion retains 2,048 coarse
    // and 8,385 fine Jacobians for the same 784 matrix slots.
    for err in [
        c.hb_qpac(&orbit, 0.3125 * F1, &rhs).unwrap_err(),
        c.hb_qpxf(&orbit, 0.3125 * F1, (nodes[0], GROUND))
            .unwrap_err(),
        // The budget must reject the request before constructing the selector.
        c.hb_qpxf(&orbit, 0.3125 * F1, (Node(nodes.len()), GROUND))
            .unwrap_err(),
    ] {
        assert!(err.to_string().contains("exceeds max_bytes"), "{err}");
    }
    Ok(())
}

#[test]
fn expanded_torus_still_rejects_omitted_cubic_sidebands() -> Result<()> {
    let (c, _, _) = mixer(0.375, 0.3 / (TAU * F1), false)?;
    let lattice = QpLattice::Box {
        k1_max: 32,
        k2_max: 1,
    };
    let err = c
        .harmonic_balance_qp_with_options(F1, F2, lattice, QpOptions::default())
        .unwrap_err();
    assert!(err.to_string().contains("exceeds 1e-5"), "{err}");
    Ok(())
}

#[test]
fn expanded_torus_resolves_nonlinear_mixing_and_charge() -> Result<()> {
    let b = 0.375;
    let charge = 0.3 / (TAU * F1);
    let (c, _, out) = mixer(b, charge, false)?;
    let lattice = QpLattice::Box {
        k1_max: 16,
        k2_max: 8,
    };
    let orbit = c.harmonic_balance_qp_with_options(
        F1,
        F2,
        lattice,
        QpOptions {
            max_samples: 8192,
            ..Default::default()
        },
    )?;
    assert_eq!(orbit.fft_size, [128, 64]);
    let w = TAU * (F1 - 2. * F2);
    close(
        orbit.coefficient(1, -2, out).unwrap(),
        Z::new(1., w * charge) * (0.375 * A3 * A * b * b),
        1e-12,
    );
    assert!(orbit.truncation_defect <= 1e-6);
    Ok(())
}

#[test]
fn linear_rc_separates_close_tones_and_preserves_a_sub_ulp_drive() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    let out = builder.node("out");
    let f2 = F1 * (1. + 5e-13);
    let cap = 0.5 / (TAU * F1);
    builder.resistor(out, GROUND, 1.);
    builder.capacitor(out, GROUND, cap);
    // The two frequencies lie inside the single-tone matching tolerance.
    for (offset, peak, hz, deg) in [(1., A, F1, 90.), (0., 1e-18, f2, 0.)] {
        let sine = AnalyticWaveform::parse("sin", &[offset, peak, hz, 0., 0., deg], 1e-9, 1.)?;
        builder.current(GROUND, out, Source::Analytic(sine));
    }
    let orbit = builder.build()?.harmonic_balance_qp(F1, f2, BOX)?;
    let expected = Z::new(0., -0.5e-18) / Z::new(1., TAU * f2 * cap);
    close(orbit.coefficient(0, 1, out).unwrap(), expected, 1e-32);
    close(
        orbit.coefficient(1, 0, out).unwrap(),
        Z::new(0.5 * A, 0.) / Z::new(1., 0.5),
        1e-14,
    );
    close(orbit.coefficient(0, 0, out).unwrap(), Z::new(1., 0.), 1e-14);
    assert_eq!(orbit.coefficient(1, -1, out), Some(Z::default()));
    Ok(())
}

#[test]
fn truncation_rejects_missing_cubic_sidebands() -> Result<()> {
    let (c, _, _) = mixer(0.375, 0.3 / (TAU * F1), false)?;
    for lattice in [
        QpLattice::Diamond { order: 2 },
        QpLattice::Box {
            k1_max: 3,
            k2_max: 1,
        },
    ] {
        let err = c.harmonic_balance_qp(F1, F2, lattice).unwrap_err();
        assert!(err.to_string().contains("truncation defect"), "{err}");
    }
    Ok(())
}

#[test]
fn psp103_lo_mixer_is_bit_exact_at_one_and_twenty_workers(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    use crate::{osdi_dir, parse_spice_str};
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("PSP103 QP HB test skipped because the model bundle is unavailable");
        return Ok(());
    }
    let lo = 16e6;
    let rf = lo * 17. / 16.;
    let probe = 0.0007;
    let pump_text = include_str!("../../tests/support/hb-pxf/psp103.sp")
        .replace("SIN(0.55 0.1", "SIN(0.55 0.14");
    let build = |text: &str| -> std::result::Result<Circuit, Box<dyn std::error::Error>> {
        let mut deck = parse_spice_str(text, Some(&root))?;
        deck.libraries.push(root.join("osdi/psp103.osdi"));
        Ok(unsafe { deck.build_circuit()? })
    };
    let pump = build(&pump_text)?;
    let c = build(&pump_text.replace(
        "Vprobe gate lo DC 0",
        &format!("Vprobe gate lo SIN(0 {probe} {rf})"),
    ))?;
    let out = c.node("out").unwrap();
    let lattice = QpLattice::Box {
        k1_max: 15,
        k2_max: 3,
    };
    c.set_osdi_workers(1);
    let serial = c.harmonic_balance_qp(lo, rf, lattice)?;
    c.set_osdi_workers(20);
    let parallel = c.harmonic_balance_qp(lo, rf, lattice)?;
    // Compare the weak RF response with a separate one-tone LO orbit and
    // small-signal conversion solve, including the phase of the SIN drive.
    let pump_orbit = pump.harmonic_balance(lo, 31)?;
    let pac = pump.hb_pac(&pump_orbit, rf, &pump.ac_rhs(Some("vprobe"))?)?;
    for k in [-2, -1, 0, 1, 2] {
        let reference = pac[(31 + k) as usize][out.0] * Z::new(0., -0.5 * probe);
        assert!(reference.abs() > 1e-7);
        close(
            serial.coefficient(k, 1, out).unwrap(),
            reference,
            1e-3 * reference.abs(),
        );
    }
    eprintln!(
        "PSP103 QP HB truncation defect {:.6e}",
        serial.truncation_defect
    );
    assert!(serial.truncation_defect <= 1e-6);
    assert_eq!(
        serial.truncation_defect.to_bits(),
        parallel.truncation_defect.to_bits()
    );
    for (a, b) in serial
        .harmonics
        .iter()
        .flatten()
        .zip(parallel.harmonics.iter().flatten())
    {
        assert_eq!(
            [a.re.to_bits(), a.im.to_bits()],
            [b.re.to_bits(), b.im.to_bits()]
        );
    }
    Ok(())
}

// The joint-ramp Newton predictor from DC has no output term. Its product
// error grows as G*damping^2, defeating the line search even at the smallest ramp step.
// With the pump established the same mixer is linear in the RF amplitude.
struct ProductMixer {
    nodes: [Node; 3],
    sample_threads: Arc<Mutex<HashSet<ThreadId>>>,
}

impl DeviceEval for ProductMixer {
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
        false
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        if p.x[0].abs() > 0.7 && p.x[1].abs() > 0.1 {
            self.sample_threads
                .lock()
                .unwrap()
                .insert(std::thread::current().id());
        }
        s.f[2] = -1e9 * p.x[0] * p.x[1];
        s.jf[6] = -1e9 * p.x[1];
        s.jf[7] = -1e9 * p.x[0];
        EvalFlags::default()
    }
}

#[test]
fn pump_first_continuation_recovers_a_failed_joint_ramp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [lo, rf, out] = ["lo", "rf", "out"].map(|s| b.node(s));
    for (node, hz) in [(lo, F1), (rf, F2)] {
        let tone = AnalyticWaveform::parse("sin", &[0., 1., hz, 0., 0., 90.], 1e-9, 1.)?;
        b.current(GROUND, node, Source::Analytic(tone));
    }
    for node in [lo, rf, out] {
        b.resistor(node, GROUND, 1.);
    }
    let sample_threads = Arc::new(Mutex::new(HashSet::new()));
    b.device(Box::new(ProductMixer {
        nodes: [lo, rf, out],
        sample_threads: sample_threads.clone(),
    }));
    let circuit = b.build()?;
    circuit.set_osdi_workers(20);
    let orbit = circuit.harmonic_balance_qp(
        F1,
        F2,
        QpLattice::Box {
            k1_max: 1,
            k2_max: 1,
        },
    )?;
    assert!(sample_threads.lock().unwrap().len() > 1);
    for k in [-1, 1] {
        close(
            orbit.coefficient(1, k, out).unwrap(),
            Z::new(0.25e9, 0.),
            1e-5,
        );
    }
    Ok(())
}

// T_m(cos(theta)) = cos(m*theta). When m is the doubled grid size,
// every unshifted sample sees +1, and every half-shifted sample sees -1.
struct AliasedHarmonic {
    nodes: Vec<Node>,
    doublings: usize,
}

impl DeviceEval for AliasedHarmonic {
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
        false
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let harmonic = |x| {
            let (mut v, mut dv) = (x, 1.);
            for _ in 0..self.doublings {
                dv *= 4. * v;
                v = 2. * v * v - 1.;
            }
            (v, dv)
        };
        let (v, dv) = harmonic(p.x[0]);
        let out = p.x.len() - 1;
        let (u, du) = if out == 2 { harmonic(p.x[1]) } else { (1., 0.) };
        s.f[out] = 1e-3 * v * u;
        s.jf[out * p.x.len()] = 1e-3 * dv * u;
        if out == 2 {
            s.jf[out * p.x.len() + 1] = 1e-3 * v * du;
        }
        EvalFlags::default()
    }
}

#[test]
fn verification_shifts_both_axes_of_rectangular_grid() -> Result<()> {
    for (hz, doublings) in [(F1, 4), (F2, 5), (F1, 5)] {
        let mut b = CircuitBuilder::new();
        let p = b.node("in");
        let out = b.node("out");
        let tone = AnalyticWaveform::parse("sin", &[0., 1., hz, 0., 0., 90.], 1e-9, 1.)?;
        b.current(GROUND, p, Source::Analytic(tone));
        b.resistor(p, GROUND, 1.);
        b.resistor(out, GROUND, 1.);
        b.device(Box::new(AliasedHarmonic {
            nodes: vec![p, out],
            doublings,
        }));
        let err = b
            .build()?
            .harmonic_balance_qp(
                F1,
                F2,
                QpLattice::Box {
                    k1_max: 1,
                    k2_max: 2,
                },
            )
            .unwrap_err();
        assert!(err.to_string().contains("truncation defect"), "{err}");
    }
    Ok(())
}

#[test]
fn verification_rejects_even_cross_term_alias() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, z, out] = ["a", "z", "out"].map(|name| b.node(name));
    for (node, hz) in [(a, F1), (z, F2)] {
        let tone = AnalyticWaveform::parse("sin", &[0., 1., hz, 0., 0., 90.], 1e-9, 1.)?;
        b.voltage(node, GROUND, Source::Analytic(tone));
    }
    b.resistor(out, GROUND, 1.);
    // T16(a) T16(z) is +1 on both the 8x8 and half-shifted 16x16 grids.
    b.device(Box::new(AliasedHarmonic {
        nodes: vec![a, z, out],
        doublings: 4,
    }));
    let err = b
        .build()?
        .harmonic_balance_qp(F1, F2, QpLattice::Diamond { order: 1 })
        .unwrap_err();
    assert!(err.to_string().contains("truncation defect"), "{err}");
    Ok(())
}

#[test]
fn two_femtoamp_drives_survive_nonlinear_continuation_at_one_amp_dc() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [out, a, z] = ["out", "a", "z"].map(|name| b.node(name));
    for node in [out, a, z] {
        b.resistor(node, GROUND, 1.);
    }
    b.device(Box::new(Cubic {
        nodes: [a, z],
        charge: 0.,
    }));
    b.current(GROUND, out, Source::Dc(1.));
    for hz in [F1, F2] {
        let tone = AnalyticWaveform::parse("sin", &[0., 1e-15, hz], 1e-9, 1.)?;
        b.current(GROUND, out, Source::Analytic(tone));
    }
    let orbit = b.build()?.harmonic_balance_qp(F1, F2, DIAMOND)?;
    for (a, b) in [(0, 1), (1, 0)] {
        close(
            orbit.coefficient(a, b, out).unwrap(),
            Z::new(0., -5e-16),
            1e-26,
        );
    }
    Ok(())
}

#[test]
fn weak_current_drive_resolves_against_a_biased_nonlinear_input() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [input, out] = ["in", "out"].map(|name| b.node(name));
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Cubic {
        nodes: [input, out],
        charge: 0.,
    }));
    let peak = 1e-7;
    let tone = AnalyticWaveform::parse("sin", &[1., peak, F1], 1e-9, 1.)?;
    b.current(GROUND, input, Source::Analytic(tone));
    let circuit = b.build()?;
    let hb = circuit.harmonic_balance(F1, 3)?;
    let orbit = circuit.harmonic_balance_qp(F1, F2, DIAMOND)?;
    let fundamental = Z::new(0., -0.5 * peak);
    for (node, expected) in [(input, fundamental), (out, fundamental * (3. * A3))] {
        close(hb.harmonics[1][node.0], expected, peak * 1e-6);
        close(
            orbit.coefficient(1, 0, node).unwrap(),
            expected,
            peak * 1e-6,
        );
    }
    Ok(())
}

#[test]
fn mid_frequency_sine_is_a_third_source() -> Result<()> {
    let f2 = F1 * (1. + 5e-13);
    for third in [(F1 + f2) / 2., F1.next_up()] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        for hz in [F1, f2, third] {
            let tone = AnalyticWaveform::parse("sin", &[0., 1., hz], 1e-9, 1.)?;
            b.current(GROUND, out, Source::Analytic(tone));
        }
        let err = b.build()?.harmonic_balance_qp(F1, f2, BOX).unwrap_err();
        assert!(
            err.to_string()
                .contains(&format!("SIN frequency {third} Hz")),
            "{err}"
        );
    }
    Ok(())
}

struct Square([Node; 2]);
impl DeviceEval for Square {
    fn nodes(&self) -> &[Node] {
        &self.0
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
        let gain = 2_f64.powi(60);
        let ac = gain * (p.x[0] - 1.);
        s.f[1] = -ac * ac;
        s.jf[2] = -2. * ac * gain;
        EvalFlags::default()
    }
}

fn biased_square() -> Result<(CircuitBuilder, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let input = b.node("control");
    let out = b.node("out");
    let tone = AnalyticWaveform::parse("sin", &[1., 2_f64.powi(-60), F1, 0., 0., 90.], 1e-9, 1.)?;
    b.voltage(input, GROUND, Source::Analytic(tone));
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Square([input, out])));
    Ok((b, input, out))
}

#[test]
fn load_pull_rejects_sub_ulp_drive_at_nonlinear_input() -> Result<()> {
    let (builder, _, out) = biased_square()?;
    let err = builder
        .build()?
        .harmonic_balance_load_pull(F1, (out, GROUND), 50., &[Z::default(); 2])
        .unwrap_err();
    assert!(err.to_string().contains("retained AC rounds"), "{err}");
    Ok(())
}

#[test]
fn rejects_sub_ulp_drive_at_nonlinear_input() -> Result<()> {
    let (mut b, _, _) = biased_square()?;
    let other = b.node("second tone");
    let second = AnalyticWaveform::parse("sin", &[0., 1., F2], 1e-9, 1.)?;
    b.voltage(other, GROUND, Source::Analytic(second));
    // The exact square is (1 + cos(2 theta))/2. Both the stamp and
    // its derivative instead vanish if the terminal rounds to one.
    let err = b.build()?.harmonic_balance_qp(F1, F2, DIAMOND).unwrap_err();
    assert!(err.to_string().contains("retained AC rounds"), "{err}");
    Ok(())
}

#[test]
fn visible_pump_cannot_hide_a_collapsed_tone_on_the_same_input() -> Result<()> {
    for (pump_hz, probe_hz) in [(F1, F2), (F2, F1)] {
        let mut b = CircuitBuilder::new();
        let [pump, input, out] = ["pump", "input", "out"].map(|s| b.node(s));
        for (p, n, dc, peak, hz) in [
            (pump, GROUND, 1., 0.125, pump_hz),
            (input, pump, 0., 2_f64.powi(-60), probe_hz),
        ] {
            let tone = AnalyticWaveform::parse("sin", &[dc, peak, hz], 1e-9, 1.)?;
            b.voltage(p, n, Source::Analytic(tone));
        }
        b.resistor(out, GROUND, 1.);
        b.device(Box::new(Cubic {
            nodes: [input, out],
            charge: 0.,
        }));
        let err = b.build()?.harmonic_balance_qp(F1, F2, DIAMOND).unwrap_err();
        assert!(err.to_string().contains("retained AC rounds"), "{err}");
    }
    Ok(())
}

fn check_weak_im3(supplies: &[f64], direct: bool) -> Result<()> {
    // Matched 50 ohm ports, Vout(open) = 4 Vin - 0.4 Vin^3.
    // At -75 dBm the IM3 term is only a few ulps of the supply.
    struct Amplifier {
        nodes: [Node; 2],
        gain: f64,
    }
    impl DeviceEval for Amplifier {
        fn resist_entry(&self, row: usize, col: usize) -> bool {
            (row, col) == (1, 0)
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
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let v = p.x[0];
            s.f[1] = self.gain * (-4. * v + 0.4 * v.powi(3));
            s.jf[2] = self.gain * (-4. + 1.2 * v * v);
            EvalFlags::default()
        }
    }

    let pin = -75.;
    let peak = (0.1 * 10_f64.powf(pin / 10.)).sqrt();
    let f2 = 1.025e6;
    let run = |supply, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [input, rail, mid, out] = ["in", "rail", "mid", "out"].map(|name| b.node(name));
        b.resistor(input, GROUND, 50.);
        for hz in [F1, f2] {
            let tone = AnalyticWaveform::parse("sin", &[0., peak / 50., hz], 1e-9, 1.)?;
            b.current(GROUND, input, Source::Analytic(tone));
        }
        b.voltage(rail, GROUND, Source::Dc(supply));
        let (terminal, gain) = if direct {
            // Norton equivalent with the capacitor directly on the drain.
            b.resistor(rail, mid, 50.);
            (mid, 1. / 50.)
        } else {
            let amp = b.node("amp");
            let branch = b.voltage(amp, rail, Source::Dc(0.));
            b.resistor(amp, mid, 50.);
            (branch, 1.)
        };
        b.device(Box::new(Amplifier {
            nodes: [input, terminal],
            gain,
        }));
        b.capacitor(mid, out, 1e-6);
        b.resistor(out, GROUND, 50.);
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance_qp(F1, f2, DIAMOND)?;
        close(
            orbit.coefficient(0, 0, mid).unwrap(),
            Z::new(supply, 0.),
            1e-12,
        );
        for (a, b, hz) in [(1, 0, 2. * F1 - f2), (0, 1, 2. * f2 - F1)] {
            let fund = orbit.coefficient(a, b, out).unwrap();
            let im3 = orbit.coefficient(2 * a - b, 2 * b - a, out).unwrap();
            // Peak cubic product times the series RC divider, then
            // divide by two for the positive-frequency coefficient.
            let expected = 0.75 * 0.4 * peak.powi(3) * 25. / 100_f64.hypot(1. / (TAU * hz * 1e-6));
            let iip3 = pin + 10. * (fund.abs() / im3.abs()).log10();
            assert!(
                (im3.abs() / expected - 1.).abs() < 1e-4,
                "{supply} V, {im3:?}"
            );
            assert!((iip3 - 21.2494).abs() < 0.001, "{supply} V, {iip3} dBm");
        }
        Ok(orbit
            .harmonics
            .iter()
            .flatten()
            .map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect::<Vec<_>>())
    };
    for &supply in supplies {
        assert_eq!(run(supply, 1)?, run(supply, 20)?);
    }
    Ok(())
}

#[test]
fn weak_im3_through_a_dc_block_is_independent_of_supply() -> Result<()> {
    check_weak_im3(&[0., 28.], false)
}

#[test]
fn weak_im3_with_dc_block_directly_on_nonlinear_drain() -> Result<()> {
    check_weak_im3(&[28., 48.], true)
}

#[test]
fn two_tone_krylov_reuses_grid_and_matches_fresh_products_bitwise() -> Result<()> {
    use super::super::{pack, scratch::HbMatvec, unpack};
    let run = |workers| -> Result<_> {
        let (c, _, _) = mixer(0.375, 1e-8, false)?;
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance_qp(F1, F2, BOX)?;
        let grid = Torus::new(F1, F2, BOX)?;
        let count = grid.indices.len();
        let dim = c.core.init.len();
        let (bias, _) = c.hb_drives([F1, F2], BOX.orders())?;
        let (local, dc, _) = c.hb_bias(bias)?;
        let dc_jacobian = local.transient_jacobians(0., &dc)?;
        let mut blocks = Blocks::new(&dc_jacobian.0, count)?;
        let system = QpSystem {
            dc_jacobian,
            offset: vec![0.; dim],
            devices: HbDevices::new(&local),
            workers: local.into_phase_workers(grid.size.iter().product())?,
            grid,
            drive: vec![vec![Z::default(); dim]; count],
            preconditioner: QpPreconditioner::prepare(&blocks, vec![vec![]; count])?,
        };
        let x = orbit.harmonics;
        let mut phases = PhaseGrid::default();
        system.grid.synthesize_ac_into(&x, &mut phases);
        let mut batches = Vec::new();
        let samples = system.sample(&mut phases, &x[0], SampleMode::Newton, None, &mut batches)?;
        system.factor(&mut blocks, &samples.jacobians)?;
        let mut scratch = HbMatvec::default();
        let mut out = vec![f64::NAN; (2 * count - 1) * dim];
        let mut storage = None;
        let mut words = Vec::new();
        for v in [pack(&x), vec![-0.; out.len()], pack(&x)] {
            scratch.apply_into(&v, &mut out, &blocks, |direction, grid, r| {
                system.product_into(direction, &samples.jacobians, grid, r);
            });
            let grid = &scratch.grid;
            let ptrs = (
                scratch.input[0].as_ptr(),
                grid.states[0].as_ptr(),
                grid.flow[0].as_ptr(),
                grid.charge[0].as_ptr(),
                grid.bins.f.as_ptr(),
                grid.bins.q.as_ptr(),
                grid.bins.column.as_ptr(),
            );
            assert_eq!(*storage.get_or_insert(ptrs), ptrs);
            let mut r = Spectrum::new();
            system.product_into(
                &unpack(&v, dim),
                &samples.jacobians,
                &mut PhaseGrid::default(),
                &mut r,
            );
            let reference = blocks.solve(r);
            for (actual, expected) in out.iter().zip(reference) {
                assert_eq!(actual.to_bits(), expected.to_bits());
                words.push(actual.to_bits());
            }
        }
        Ok(words)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn qp_preconditioner_parallel_substitution_matches_serial_lu_bits() -> Result<()> {
    use super::super::{Matrix, Operator};
    let grid = Torus::new(F1, F2, BOX)?;
    let count = grid.indices.len();
    // Uneven partitions, enough sparse entries to dispatch all 20 workers.
    let dim = 432;
    let mut g = Matrix::new(dim);
    let mut c = Matrix::new(dim);
    for i in 0..dim {
        g.add(i, i, 2.);
        if i > 1 {
            g.add(i, i - 1, -0.25);
            c.add(i, i, -1e-8);
        }
    }
    let mut blocks = Blocks::new(&g, count)?;
    let plan = QpPreconditioner::prepare(&blocks, vec![vec![]; count])?;
    let samples = [(g, c)];
    let mut rhs = vec![vec![Z::new(-0., -0.); dim]; count];
    for (i, band) in rhs.iter_mut().enumerate() {
        band[1] = Z::new(i as f64, -1.);
        band[dim - 1] = Z::new(0.75, 0.25);
    }
    let mut work = Vec::new();
    let mut serial = Vec::new();
    for workers in [1, 20] {
        plan.factor(&mut blocks, workers, &grid, &samples)?;
        let mut words = Vec::new();
        for (first, op) in [(1, Operator::Forward), (0, Operator::Adjoint)] {
            let mut expected = rhs.clone();
            let mut scratch = vec![Z::default(); dim];
            for (factor, column) in blocks.factors.iter().zip(&mut expected).skip(first) {
                match op {
                    Operator::Forward => factor.lu.solve(column, &mut scratch),
                    Operator::Adjoint => {
                        column.iter_mut().for_each(|z| *z = z.conj());
                        factor.lu.solve_transpose(column, &mut scratch);
                        column.iter_mut().for_each(|z| *z = z.conj());
                    }
                }
            }
            let mut actual = rhs.clone();
            blocks.solve_bands(first, &mut actual[first..], &mut work, op);
            assert_eq!(work.len(), workers * dim);
            let expected: Vec<_> = expected.iter().flatten().flat_map(bits).collect();
            assert!(actual
                .iter()
                .flatten()
                .flat_map(bits)
                .eq(expected.iter().copied()));
            // Conversion stores the same bands contiguously.
            let mut flat = rhs.concat();
            blocks
                .solves
                .apply(&mut flat[first * dim..], dim, &mut work, |i, column, w| {
                    op.solve(&blocks.factors[first + i].lu, column, w);
                });
            assert!(flat.iter().flat_map(bits).eq(expected.iter().copied()));
            words.extend(expected);
        }
        assert!(words.contains(&(-0_f64).to_bits()));
        if workers == 1 {
            serial = words;
        } else {
            assert_eq!(words, serial);
        }
    }
    Ok(())
}

#[test]
fn imd3_differential_intercepts_and_unblocked_gain() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    let [mid, input, out] = ["mid", "in", "out"].map(|s| builder.node(s));
    let peak = 0.05_f64;
    for (p, n, hz, phase) in [(mid, GROUND, F2, 27.), (input, mid, F1, 73.)] {
        let w = AnalyticWaveform::parse("sin", &[0., peak, hz, 0., 0., phase], 1e-9, 1.)?;
        builder.voltage(p, n, Source::Analytic(w));
    }
    // V(out,in) = x + A3 x³. Each carrier has three times its adjacent
    // IM3 contribution, falling to one when the other tone is muted.
    builder.resistor(out, GROUND, 1.);
    builder.vccs(GROUND, out, input, GROUND, 2.);
    builder.device(Box::new(Cubic {
        nodes: [input, out],
        charge: 0.,
    }));
    let c = builder.build()?;
    let im3 = 0.75 * A3 * peak.powi(3);
    let carrier = peak + 3. * im3;
    let gap = 10. * (carrier / im3).log10();
    let pin = 10. * (125. * peak * peak / 40.).log10();
    let pout = 10. * (500. * carrier * carrier / 75.).log10();
    for lattice in [
        DIAMOND,
        QpLattice::Box {
            k1_max: 4,
            k2_max: 3,
        },
    ] {
        let report = c.hb_imd3([F2, F1], lattice, (out, input), 40., 75.)?;
        assert_eq!(report.orbit.frequencies_hz, [F1, F2]);
        assert_eq!(report.im2_diff_dbc, None);
        assert!(report.residual_inf < 1e-12);
        let change = 20. * (carrier / (peak + im3)).log10();
        assert!((report.blocker_gain_db - change).abs() < 1e-10);
        for i in 0..2 {
            assert!((report.metrics.iip3_dbm[i] - pin - gap).abs() < 1e-9);
            assert!((report.metrics.oip3_dbm[i] - pout - gap).abs() < 1e-9);
            assert!(report.im3_drift_db[i] < 1e-9);
        }
    }
    let (current, _, node) = mixer(A, 0., false)?;
    assert!(current
        .hb_imd3([F1, F2], DIAMOND, (node, GROUND), 50., 50.)
        .is_err());
    Ok(())
}

#[test]
fn phased_equal_tones_have_symmetric_im3_and_input_intercept() -> Result<()> {
    // Unit terminations give y = G x + A3 x³. Extrapolate the linear
    // fundamental and cubic IM3 in peak volts at each of two input levels.
    let gain = 2.;
    let f2 = F1 + 100.;
    let intercept = (4. * gain / (3. * A3)).sqrt();
    for peak in [0.025_f64, 0.05] {
        let mut builder = CircuitBuilder::new();
        let [input, out] = ["in", "out"].map(|name| builder.node(name));
        for (hz, angle) in [(F1, 117.), (f2, 63.)] {
            let tone = AnalyticWaveform::parse("sin", &[0., peak, hz, 0., 0., angle], 1e-9, 1.)?;
            builder.current(GROUND, input, Source::Analytic(tone));
        }
        builder.resistor(input, GROUND, 1.);
        builder.resistor(out, GROUND, 1.);
        builder.vccs(GROUND, out, input, GROUND, gain);
        builder.device(Box::new(Cubic {
            nodes: [input, out],
            charge: 0.,
        }));
        let c = builder.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let hb = c.harmonic_balance_qp(F1, f2, DIAMOND)?;
            let coeff = |a, b| hb.coefficient(a, b, out).unwrap();
            let lower = coeff(2, -1);
            let upper = coeff(-1, 2);
            close(
                lower,
                phase(81_f64.to_radians()) * (0.375 * A3 * peak.powi(3)),
                1e-14,
            );
            close(upper, lower.conj(), 1e-14);
            for (fund, im3) in [(coeff(1, 0), lower), (coeff(0, 1), upper)] {
                // The two equal tones add 9/4 A3 V³ to each peak fundamental.
                let linear = fund.abs() - 3. * im3.abs();
                let iip3 = peak * (linear / im3.abs()).sqrt();
                assert!((iip3 / intercept - 1.).abs() < 1e-10, "IIP3={iip3}");
            }
            Ok((
                hb.truncation_defect.to_bits(),
                hb.harmonics.iter().flatten().map(bits).collect::<Vec<_>>(),
            ))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn periodic_pulse_pump_continues_all_orders_into_high_gain_mixer() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [lo, rf, out] = ["lo", "rf", "out"].map(|s| b.node(s));
    b.current(
        GROUND,
        lo,
        Source::Pulse(crate::PulseWaveform {
            lo: -1.,
            hi: 1.,
            delay: 0.,
            rise: 0.5 / F1,
            width: 0.,
            fall: 0.5 / F1,
            period: 1. / F1,
        }),
    );
    let tone = AnalyticWaveform::parse("sin", &[0., 1., F2, 0., 0., 90.], 1e-9, 1.)?;
    b.current(GROUND, rf, Source::Analytic(tone));
    for node in [lo, rf, out] {
        b.resistor(node, GROUND, 1.);
    }
    b.device(Box::new(ProductMixer {
        nodes: [lo, rf, out],
        sample_threads: Default::default(),
    }));
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance_qp(
            F1,
            F2,
            QpLattice::Box {
                k1_max: 3,
                k2_max: 1,
            },
        )?;
        for h in [1, 3] {
            let expected = -8e9 / (TAU * f64::from(h)).powi(2);
            for side in [-1, 1] {
                close(
                    orbit.coefficient(h, side, out).unwrap(),
                    Z::new(expected, 0.),
                    1e-5,
                );
            }
        }
        Ok(orbit
            .harmonics
            .iter()
            .flatten()
            .map(bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn driven_hb_rejects_a_harmonic_aliasing_to_dc_on_both_radix_two_grids() -> Result<()> {
    // T_1024(cos(theta)) looks like DC both at Newton phases and on
    // the 1024-point verification grid, even with 4x oversampling.
    let mut b = CircuitBuilder::new();
    let [pump, out] = ["pump", "out"].map(|name| b.node(name));
    let wave = AnalyticWaveform::parse("sin", &[0., 1., F1, 0., 0., 90.], 1e-9, 1.)?;
    b.voltage(pump, GROUND, Source::Analytic(wave));
    b.resistor(out, GROUND, 1.);
    b.resistor(pump, out, 10.);
    b.device(Box::new(AliasedHarmonic {
        nodes: vec![pump, out],
        doublings: 10,
    }));
    let c = b.build()?;
    for factor in [1, 4] {
        let err = c
            .harmonic_balance_with_oversampling(F1, 1, factor)
            .unwrap_err();
        assert!(err.to_string().contains("harmonic truncation"), "{err}");
    }
    Ok(())
}
