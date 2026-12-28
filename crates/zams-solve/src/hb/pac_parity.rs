//! Scalar reference for the public conversion and noise parity tests.
use super::super::{phase, shifted_harmonics, synthesize, Matrix};
use super::*;

pub(in super::super) fn bits(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

pub(in super::super) fn four_way(run: impl Fn(usize, bool) -> Result<Vec<u64>>) -> Result<()> {
    let baseline = run(1, true)?;
    assert!(!baseline.is_empty());
    for (case, words) in [
        ("baseline 20T", run(20, true)?),
        ("candidate 1T", run(1, false)?),
        ("candidate 20T", run(20, false)?),
    ] {
        assert_eq!(words.len(), baseline.len(), "{case}");
        for (i, (a, b)) in words.iter().zip(&baseline).enumerate() {
            assert_eq!(a, b, "{case} vs baseline 1T at word {i}");
        }
    }
    Ok(())
}

// Original scalar synthesis, per-coordinate Matrix::get and complete FFTs.
// The factorization and subsequent solves are common to both paths.
pub(in super::super) fn reference(
    circuit: &Circuit,
    orbit: &HarmonicBalance,
    hz: f64,
) -> Result<Conversion> {
    let k = orbit.harmonics.len() - 1;
    let knees = ChargeKnees::new(circuit, &orbit.harmonics);
    let n = knees.grid(k);
    let offset = TAU * std::f64::consts::FRAC_1_SQRT_2 / n as f64;
    let mut local = circuit.worker_clone()?;
    local.hb_instantaneous();
    let sample = |x: &[Vec<Z>], count| {
        synthesize(x, count)
            .iter()
            .map(|state| local.transient_jacobians(0., state))
            .collect::<Result<Vec<_>>>()
    };
    let fine = sample(&orbit.harmonics, (2 * n).max(64) + 1)?;
    let coarse = sample(&shifted_harmonics(&orbit.harmonics, offset), n)?;
    let pattern = CscPattern::from_matrix(&fine[0].0)?.pattern;
    let mut shifts: Vec<_> = (1..=2 * k)
        .map(|d| MixingShift {
            pairs: (d..=2 * k).map(|hi| (hi - d, hi)).collect(),
            terms: vec![],
        })
        .collect();
    let mut means = Vec::new();
    let mut constant = Some(Vec::new());
    let bins: Vec<_> = (0..=2 * k)
        .map(|h| FourierBin {
            fine: h,
            coarse: h,
            derotate: phase(-(h as f64) * offset),
        })
        .collect();
    let layout = ConversionLayout {
        knees,
        bins,
        pairs: Vec::new(),
    };
    for (col, range) in pattern.col_ptr.windows(2).enumerate() {
        for &row in &pattern.row_idx[range[0]..range[1]] {
            let gather = |samples: &[Jacobian], charge| {
                samples
                    .iter()
                    .map(|(g, c)| Z::new(if charge { c } else { g }.get(row, col), 0.))
                    .collect::<Vec<_>>()
            };
            let mut g = gather(&fine, false);
            let mut c = gather(&fine, true);
            let mut check_g = gather(&coarse, false);
            let mut check_c = gather(&coarse, true);
            if let Some(entries) = &mut constant {
                if g.iter().chain(&check_g).all(|&z| z == g[0])
                    && c.iter().chain(&check_c).all(|&z| z == c[0])
                {
                    entries.push((g[0].re, c[0].re));
                } else {
                    constant = None;
                }
            }
            for (a, b, knee) in [
                (&mut g, &mut check_g, false),
                (&mut c, &mut check_c, layout.knees.contains(row, col)),
            ] {
                if let Some(h) = checked_spectrum(a, b, &layout, knee, &|a, b| {
                    fft(b, false);
                    fft(a, false);
                })? {
                    return Err(unresolved_harmonic(h, b.len(), a.len()));
                }
            }
            means.push((g[0].re, c[0].re));
            for (i, shift) in shifts.iter_mut().enumerate() {
                let (g, c) = (g[i + 1], c[i + 1]);
                if g != Z::default() || c != Z::default() {
                    shift.terms.push(Coupling { row, col, g, c });
                }
            }
        }
    }
    PreparedConversion {
        pattern,
        prototype: OnceLock::new(),
        terms: Arc::new(ConversionTerms {
            open: Default::default(),
            means,
            constant,
            shifts,
            tail_samples: vec![],
        }),
    }
    .at_center(circuit, orbit.frequency_hz, k, hz)
}

#[test]
fn blocked_synthesis_four_way_zero_ulp() -> Result<()> {
    // Two full blocks and a short final one. Signed zeros follow nonzero rows.
    let mut x = vec![vec![Z::default(); 519]; 2];
    for (h, band) in x.iter_mut().enumerate() {
        for (i, z) in band.iter_mut().enumerate() {
            *z = if i % 3 == 1 {
                Z::new(-0., if h == 0 { -0. } else { 0. })
            } else {
                Z::new((i as f64 - 9.) / 7., h as f64 / 13.)
            };
        }
    }
    four_way(|workers, baseline| {
        let mut grid = GridTransform::new(workers);
        let mut words = vec![];
        for n in [32, 65, 16] {
            let states = if baseline {
                synthesize(&x, n)
            } else {
                grid.synthesize(&x, n)?
            };
            // The odd DFT accumulates into +0. The radix-two butterflies
            // produce both signs for this row.
            assert_eq!(
                states
                    .iter()
                    .any(|s| s[1].to_bits() == (-0.0_f64).to_bits()),
                n.is_power_of_two()
            );
            words.extend(states.into_iter().flatten().map(f64::to_bits));
        }
        Ok(words)
    })
}

#[test]
fn changing_slots_and_zero_rows_four_way_zero_ulp() -> Result<()> {
    let dim = 263;
    let samples: Vec<_> = (0..7)
        .map(|phase| {
            let mut g = Matrix::new(dim);
            let mut c = Matrix::new(dim);
            for i in 0..dim {
                let mut row = vec![(1, -0.), (3, 2.), (5, -2.)];
                row.remove(phase % 3);
                g.replace_row(i, row);
                if i % 2 == 0 {
                    c.replace_row(i, vec![(1 + phase % 5, -0.), (6, 0.25)]);
                }
            }
            if phase % 2 == 0 {
                g.freeze();
                c.freeze();
            }
            (g, c)
        })
        .collect();
    four_way(|workers, baseline| {
        let mut words = vec![];
        let mut grid = GridTransform::new(workers);
        for col in 1..=6 {
            let fill = |row, bins: &mut [Z]| {
                let mut slots = CsrToCscSlots::default();
                for (pair, sample) in bins.as_chunks_mut::<2>().0.iter_mut().zip(&samples) {
                    let (g, c) = if baseline {
                        (
                            Z::new(sample.0.get(row, col), 0.),
                            Z::new(sample.1.get(row, col), 0.),
                        )
                    } else {
                        slots.gather(row, col, sample)
                    };
                    *pair = [g, c];
                }
                Ok(())
            };
            grid.run(dim, 2 * samples.len(), fill, |_, bins, ()| {
                words.extend(bins.iter().copied().flat_map(bits))
            })?;
        }
        Ok(words)
    })
}

#[test]
fn zero_slots_still_transform_both_jacobians() -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let dim = 263;
    let mut g = Matrix::new(dim);
    let c = Matrix::new(dim);
    // The empty dot products give the negative zero used in the flow stamp.
    for (row, value) in c.product(&vec![1.; dim]).into_iter().enumerate() {
        g.replace_row(row, vec![(row, value)]);
    }
    let sample = (g, c);
    let calls = AtomicUsize::new(0);
    let system = PreparedConversion::from_grid(
        vec![sample.clone(); 65],
        vec![sample; 16],
        ConversionLayout {
            knees: ChargeKnees::default(),
            bins: vec![FourierBin {
                fine: 0,
                coarse: 0,
                derotate: Z::new(1., -0.),
            }],
            pairs: vec![],
        },
        false,
        GridTransform::new(20),
        |fine, coarse| {
            calls.fetch_add(1, Ordering::Relaxed);
            fft(coarse, false);
            fft(fine, false);
        },
    )
    .map_err(GridError::into_error)?;
    assert_eq!(calls.load(Ordering::Relaxed), 2 * dim);
    let constant = system.terms.constant.as_ref().unwrap();
    assert_eq!(constant.len(), dim);
    for &(g, c) in constant {
        assert_eq!(g.to_bits(), (-0.0_f64).to_bits());
        assert_eq!(c.to_bits(), 0.0_f64.to_bits());
    }
    Ok(())
}
