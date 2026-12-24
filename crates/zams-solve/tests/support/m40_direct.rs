//! Test-only full signed complex block Jacobian. The shunt convolution
//! is analytic, so the direct baseline pays no sampling or FFT overhead.
use super::*;
use std::{
    alloc::{GlobalAlloc, Layout, System},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::Instant,
};
use zams_solve::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};

struct Meter;
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
#[global_allocator]
static ALLOC: Meter = Meter;
// SAFETY: all allocations and deallocations forward unchanged to System.
// Counters use no memory from the allocator they instrument.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            PEAK.fetch_max(LIVE.fetch_add(l.size(), Relaxed) + l.size(), Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        LIVE.fetch_sub(l.size(), Relaxed);
        unsafe { System.dealloc(p, l) }
    }
}

fn measured<T>(run: impl FnOnce() -> Result<T>) -> Result<(T, f64, usize)> {
    let base = LIVE.load(Relaxed);
    PEAK.store(base, Relaxed);
    let start = Instant::now();
    let x = run()?;
    Ok((x, start.elapsed().as_secs_f64(), PEAK.load(Relaxed) - base))
}

const N: usize = 500;
const WIDTH: usize = 20;
const AMP: f64 = 0.003;
const K: i32 = 3;
const B: usize = 25;
fn drive(i: usize) -> f64 {
    AMP * (1. + (i % 7) as f64 / 10.)
}
fn links(i: usize) -> impl Iterator<Item = usize> {
    [
        i.checked_sub(WIDTH),
        i.checked_sub(1).filter(|_| !i.is_multiple_of(WIDTH)),
        Some(i + 1).filter(|j| !j.is_multiple_of(WIDTH)),
        Some(i + WIDTH).filter(|&j| j < N),
    ]
    .into_iter()
    .flatten()
}

fn direct(keys: &[(i32, i32)]) -> Result<Vec<Z>> {
    let mut pattern = CscPattern {
        n: N * B,
        col_ptr: vec![0],
        row_idx: vec![],
    };
    // Node-major blocks. Only the shunts mix frequencies.
    let mut diagonal = Vec::new();
    for i in 0..N {
        for j in 0..B {
            let rows = &mut pattern.row_idx;
            rows.extend(links(i).filter(|&k| k < i).map(|k| k * B + j));
            diagonal.push(rows.len());
            rows.extend(i * B..(i + 1) * B);
            rows.extend(links(i).filter(|&k| k > i).map(|k| k * B + j));
            pattern.col_ptr.push(rows.len());
        }
    }
    let mut lu = ComplexGpLu::analyze(&pattern)?;
    let mut values = vec![Z::new(-0.25, 0.); pattern.row_idx.len()];
    let mut x = vec![Z::default(); N * B];
    let mut work = x.clone();
    let mut r = x.clone();
    let slot = |a: i32, b: i32| ((a + 2 * K) * (4 * K + 1) + b + 2 * K) as usize;
    let mut first = true;
    for gain in [0.25, 0.75, 1.] {
        for step in 0..12 {
            let mut converged = true;
            // With identical sine phases the peak is at (π/2,π/2).
            // Use the same row scales and tolerances as QpSystem::newton_sample.
            let peaks: Vec<_> = x
                .as_chunks::<B>()
                .0
                .iter()
                .map(|state| {
                    keys.iter()
                        .zip(state)
                        .map(|(&(a, b), z)| match (a + b).rem_euclid(4) {
                            0 => z.re,
                            1 => -z.im,
                            2 => -z.re,
                            _ => z.im,
                        })
                        .sum::<f64>()
                        .abs()
                })
                .collect();
            for (i, state) in x.as_chunks::<B>().0.iter().enumerate() {
                let mut square = [Z::default(); 169];
                for (&(a, b), &v) in keys.iter().zip(state) {
                    for (&(c, d), &u) in keys.iter().zip(state) {
                        square[slot(a + c, b + d)] += u * v;
                    }
                }
                let g = 1. + 0.25 * links(i).count() as f64;
                let peak = g * peaks[i]
                    + 3. * peaks[i].powi(3)
                    + links(i).map(|k| 0.25 * peaks[k]).sum::<f64>();
                for (j, &(a, b)) in keys.iter().enumerate() {
                    let col = i * B + j;
                    let mut residual = state[j] * g;
                    for k in links(i) {
                        residual -= x[k * B + j] * 0.25;
                    }

                    for (l, &(c, d)) in keys.iter().enumerate() {
                        residual += square[slot(a - c, b - d)] * state[l];
                        values[diagonal[col] + l] = square[slot(c - a, d - b)] * 3.;
                    }
                    values[diagonal[col] + j].re += g;
                    let tol = if a.abs() + b.abs() == 1 {
                        let rhs = 0.5 * gain * drive(i);
                        let scale = residual.abs() + rhs;
                        residual.im += rhs * f64::from(a + b);
                        (1e-11 * scale + 32. * f64::EPSILON * (peak + rhs)).min(1e-6 * scale)
                    } else {
                        32. * f64::EPSILON * peak
                    };
                    r[col] = residual;
                    converged &= residual.abs() <= tol;
                }
            }
            if converged {
                break;
            }
            assert!(step < 11);
            if first {
                lu.factor(&values)?;
                first = false;
            } else {
                lu.refactor(&values)?;
            }
            lu.solve(&mut r, &mut work);
            for (x, &dx) in x.iter_mut().zip(&r) {
                *x -= dx;
            }
        }
    }
    Ok(x)
}

pub(super) fn compare() -> Result<()> {
    // Isolate the process-wide peak from the other integration tests.
    if std::env::var_os("M40_ISOLATED").is_none() {
        let status = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                std::thread::current().name().unwrap(),
                "--nocapture",
                "--test-threads=1",
            ])
            .env("M40_ISOLATED", "1")
            .status()
            .unwrap();
        assert!(status.success());
        return Ok(());
    }
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..N).map(|i| b.node(&format!("v{i}"))).collect();
    for (i, &v) in nodes.iter().enumerate() {
        for hz in F {
            b.current(GROUND, v, sine(hz, drive(i))?);
        }
        b.resistor(v, GROUND, 1.);
        b.device(Box::new(Shunt([v])));
        for j in links(i).filter(|&j| j < i) {
            b.resistor(v, nodes[j], 4.);
        }
    }
    let circuit = b.build()?;
    let solve = |threads| {
        circuit.set_osdi_workers(threads);
        circuit.harmonic_balance_qp(F[0], F[1], QpLattice::Diamond { order: K as usize })
    };
    let (hb, t, m) = measured(|| solve(1))?;
    let keys = hb.signed_indices().collect::<Vec<_>>();
    assert_eq!((keys.len(), hb.harmonics[0].len()), (B, N));
    eprintln!("QPHB {t:.6}s {m} B");
    let (reference, td, md) = measured(|| direct(&keys))?;
    eprintln!(
        "direct {td:.6}s {md} B speedup {:.3} memory {:.5}",
        td / t,
        m as f64 / md as f64
    );
    for (i, &node) in nodes.iter().enumerate() {
        for (j, &(a, b)) in keys.iter().enumerate() {
            assert!((hb.coefficient(a, b, node).unwrap() - reference[i * B + j]).abs() < 1e-13);
        }
    }
    assert!(td >= 3. * t && 100 * m <= 35 * md);
    let bits = |o: &QpHarmonicBalance| {
        o.harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
            .chain([o.truncation_defect.to_bits()])
            .collect::<Vec<_>>()
    };
    let words = bits(&hb);
    for threads in 2..=20 {
        assert_eq!(bits(&solve(threads)?), words, "{threads} workers");
    }
    Ok(())
}
