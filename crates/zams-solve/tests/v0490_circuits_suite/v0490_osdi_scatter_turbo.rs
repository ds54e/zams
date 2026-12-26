//! Five-private-row OSDI Schur stamps at the reduced Newton boundary.
//! Inputs here have already had the time-integration coefficient applied.

use std::hint::black_box;
use std::time::{Duration, Instant};
use zams_solve::{NewtonTiming, Result};

struct Bank {
    pins: Vec<Vec<u32>>,
    slots: Vec<u32>,
    values: Vec<([f64; 4], [f64; 16])>,
    rhs: Vec<f64>,
    matrix: Vec<(usize, f64)>,
}

impl Bank {
    fn new(count: usize, n: usize) -> Self {
        let mut pins = Vec::new();
        let mut values = Vec::new();
        let mut pairs = Vec::new();
        // Two rails, local nets, ties and all four boundary sizes. Keep
        // the final row separate to observe zero writes on a -0 seed.
        let terms = [1e16, -0., 1., -1e16, 3e-15, 0., -7.25, 4e-9, -1.];
        for d in 0..count {
            let net = |i| (2 + i % (n - 3)) as u32;
            let mut rows = vec![(d % 2) as u32, net(d / 3), net(d * 7), net(d * 7 + 1)];
            rows.truncate(match d % 13 {
                0 => 1,
                1 => 2,
                2..=6 => 3,
                _ => 4,
            });
            let mut rhs = std::array::from_fn(|i| terms[(d + i) % terms.len()]);
            let mut jac = std::array::from_fn(|i| terms[(d + 5 * i) % terms.len()]);
            if d + 2 == count {
                rows = vec![n as u32 - 1; 4];
                rhs = [-0., 0., -0., -0.];
                jac = std::array::from_fn(|i| if i % 2 == 0 { -0. } else { 0. });
            } else if d + 1 == count {
                // Force the last tile, lane and coefficient to contribute.
                rows = vec![0, 1, 2, 3];
                rhs[3] = 3e18;
                jac[15] = -3e18;
            }
            for &r in &rows {
                pairs.extend(rows.iter().map(|&c| (r, c)));
            }
            pins.push(rows);
            values.push((rhs, jac));
        }
        let mut pattern = pairs.clone();
        pattern.sort_unstable();
        pattern.dedup();
        let mut slots: Vec<_> = pairs
            .iter()
            .map(|pair| pattern.binary_search(pair).unwrap() as u32)
            .collect();
        let seed = |i| if i % 3 == 0 { 0.125 } else { -0. };
        let mut matrix: Vec<_> = pattern
            .iter()
            .enumerate()
            .map(|(i, &(_, c))| (c as usize, seed(i)))
            .collect();
        // A sparse layout with long untouched runs and a high matrix slot.
        if n >= 65_536 {
            let last = matrix.len() as u32 - 1;
            matrix.resize(n, (0, 0.125));
            for slot in &mut slots {
                if *slot == last {
                    *slot = (n - 1) as u32;
                }
            }
        }
        matrix.last_mut().unwrap().1 = -0.;
        let mut rhs: Vec<_> = (0..n).map(seed).collect();
        rhs[n - 1] = -0.;
        Self {
            pins,
            slots,
            values,
            rhs,
            matrix,
        }
    }

    fn compile(
        &self,
        reference: bool,
    ) -> impl Fn(&mut [f64], &mut [(usize, f64)], usize) -> Result<()> {
        NewtonTiming::osdi_scatter_replay(
            self.rhs.len(),
            self.matrix.len(),
            &self.pins,
            &self.slots,
            &self.values,
            reference,
        )
    }

    fn scalar(&self, rhs: &mut [f64], matrix: &mut [(usize, f64)]) {
        let mut slots = self.slots.iter();
        for (rows, (f, jac)) in self.pins.iter().zip(&self.values) {
            for (i, &r) in rows.iter().enumerate() {
                rhs[r as usize] += f[i];
                for j in 0..rows.len() {
                    let slot = *slots.next().unwrap() as usize;
                    let v = jac[4 * i + j];
                    if !matrix.is_empty() && v != 0. {
                        matrix[slot].1 += v;
                    }
                }
            }
        }
        assert!(slots.next().is_none());
    }
}

fn bits(rhs: &[f64], matrix: &[(usize, f64)]) -> Vec<u64> {
    rhs.iter()
        .map(|v| v.to_bits())
        .chain(
            matrix
                .iter()
                .flat_map(|&(col, v)| [col as u64, v.to_bits()]),
        )
        .collect()
}

#[test]
fn scatter_matches_release_and_scalar_at_one_four_eight_threads() -> Result<()> {
    // Include a partial tile, the last encodable source, and both fallbacks.
    for (count, n) in [
        (17, 7),
        (1415, 642),
        (4096, 643),
        (4097, 643),
        (129, 65_536),
        (129, 65_537),
    ] {
        let bank = Bank::new(count, n);
        let baseline = bank.compile(true);
        let optimized = bank.compile(false);
        for jacobian in [true, false] {
            let seed = || {
                (
                    bank.rhs.clone(),
                    if jacobian {
                        bank.matrix.clone()
                    } else {
                        vec![]
                    },
                )
            };
            let (mut rhs, mut matrix) = seed();
            bank.scalar(&mut rhs, &mut matrix);
            assert_eq!(rhs[n - 1].to_bits(), 0.0f64.to_bits());
            if jacobian {
                assert_eq!(matrix.last().unwrap().1.to_bits(), (-0.0f64).to_bits());
            }
            let expected = bits(&rhs, &matrix);
            for workers in [1, 4, 8] {
                for (name, scatter) in [("baseline", &baseline), ("optimized", &optimized)] {
                    let (mut rhs, mut matrix) = seed();
                    scatter(&mut rhs, &mut matrix, workers)?;
                    let got = bits(&rhs, &matrix);
                    assert_eq!(got.len(), expected.len());
                    for (i, (a, b)) in got.iter().zip(&expected).enumerate() {
                        assert_eq!(
                            a, b,
                            "{name}, {count} devices, {workers}T, jacobian={jacobian}, word {i}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

/// Run with flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
/// -p zams-solve --test v0490_circuits_suite -- v0490_osdi_scatter_turbo:: --ignored --nocapture
#[test]
#[ignore = "paired release scatter benchmark"]
fn paired_release_scatter() -> Result<()> {
    // At SAR scale the compact scheduler may use fewer than eight workers.
    // The full tile bank also exercises the eight-worker dispatch.
    measure_bank(1415, 642)?;
    measure_bank(4096, 2048)
}

fn measure_bank(count: usize, n: usize) -> Result<()> {
    const PASSES: usize = 1000;
    let bank = Bank::new(count, n);
    let plans = [bank.compile(true), bank.compile(false)];
    eprintln!(
        "{count} devices, {n} rows, {} Jacobian writes, {PASSES} passes, median of 7 pairs",
        bank.slots.len()
    );
    for workers in [1, 4, 8] {
        for jacobian in [true, false] {
            let run = |index: usize, passes| -> Result<_> {
                let mut rhs = bank.rhs.clone();
                let mut matrix = if jacobian {
                    bank.matrix.clone()
                } else {
                    vec![]
                };
                let start = Instant::now();
                for _ in 0..passes {
                    plans[index](black_box(&mut rhs), black_box(&mut matrix), workers)?;
                }
                Ok((start.elapsed(), bits(&rhs, &matrix)))
            };
            assert_eq!(run(0, 20)?.1, run(1, 20)?.1);
            let mut samples = [[Duration::ZERO; 7]; 2];
            for round in 0..7 {
                let first = round % 2;
                let a = run(first, PASSES)?;
                let b = run(1 - first, PASSES)?;
                assert_eq!(a.1, b.1);
                samples[first][round] = a.0;
                samples[1 - first][round] = b.0;
            }
            let [old, new] = samples.map(|mut times| {
                times.sort_unstable();
                times[3].as_secs_f64() * 1e3
            });
            let mode = if jacobian { "Jacobian + RHS" } else { "RHS" };
            eprintln!(
                "{workers}T budget, {mode}, 405dff43 {old:.6} ms, optimized {new:.6} ms, {:.3}×",
                old / new
            );
        }
    }
    Ok(())
}
