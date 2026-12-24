//! PEX P1 isolated-leaf tests for the two-axis bounded-RAM streaming noise
//! scheduler.

use std::time::Instant;

use zams_solve::linear::noise_stream::{
    stream_accumulate, NoiseStreamError, NoiseStreamPlan, SWEEP_CHUNKS, TAPE_BUDGET_BYTES,
};

// ---------- constants shared across the cliff proofs ------------------------

const BYTES_PER_SOURCE_TEST: usize = 128;

// ---------- helpers ---------------------------------------------------------

fn det_density(_f: usize, s: usize) -> f64 {
    let bits = (s as u64).wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(1);
    let frac = (bits >> 12) as f64 / (1u64 << 52) as f64;
    0.25 + frac
}

fn det_transfer(f: usize, s: usize) -> f64 {
    let bits = ((f as u64).wrapping_mul(0xC2B2AE3D27D4EB4F))
        .wrapping_add((s as u64).wrapping_mul(0x165667B19E3779F9));
    let frac = (bits >> 12) as f64 / (1u64 << 52) as f64;
    0.5 + frac
}

fn naive_reference(n_freqs: usize, n_sources: usize) -> Vec<f64> {
    (0..n_freqs)
        .map(|f| {
            let mut sum = 0.0f64;
            for s in 0..n_sources {
                sum += det_density(f, s) * det_transfer(f, s);
            }
            sum
        })
        .collect()
}

fn prepare_slab_det(start: usize, end: usize) -> Vec<f64> {
    (start..end).map(|s| det_density(0, s)).collect()
}

// ---------- A. plan-level cliff proof ---------------------------------------

#[test]
fn cliff_49_933_sources_retires() {
    assert_cliff(49_933);
}

#[test]
fn cliff_52_429_sources_retires() {
    assert_cliff(52_429);
}

#[test]
fn cliff_524_289_sources_retires() {
    assert_cliff(524_289);
}

#[test]
fn cliff_1_000_000_sources_retires() {
    assert_cliff(1_000_000);
}

fn assert_cliff(n_sources: usize) {
    let n_freqs = 1000;
    let plan = NoiseStreamPlan::build(n_freqs, n_sources, BYTES_PER_SOURCE_TEST)
        .expect("plan must build for all cliff cases");

    assert_eq!(
        plan.freq_chunks().len(),
        SWEEP_CHUNKS,
        "freq chunks must stay at {SWEEP_CHUNKS} regardless of source count",
    );
    assert_eq!(plan.factors(), 20, "20 factors — one per freq chunk");
    assert_eq!(
        plan.refactors(),
        980,
        "refactors = n_freqs - n_chunks = 1000 - 20",
    );
    assert!(
        plan.peak_tape_bytes() <= TAPE_BUDGET_BYTES,
        "peak tape {} exceeds 8 MiB budget at n_sources={}",
        plan.peak_tape_bytes(),
        n_sources,
    );

    let chunks = plan.freq_chunks();
    assert_eq!(chunks.first().unwrap().0, 0);
    assert_eq!(chunks.last().unwrap().1, n_freqs);
    for pair in chunks.windows(2) {
        assert_eq!(pair[0].1, pair[1].0, "chunks must be contiguous");
    }
    let mut lens: Vec<usize> = chunks.iter().map(|&(a, b)| b - a).collect();
    lens.sort_unstable();
    assert!(lens.last().unwrap() - lens.first().unwrap() <= 1);

    let mut cursor = 0usize;
    let mut slab_count = 0usize;
    for (start, end) in plan.slabs() {
        assert_eq!(start, cursor);
        assert!(end > start);
        assert!(end <= n_sources);
        assert!(end - start <= plan.slab_size());
        cursor = end;
        slab_count += 1;
    }
    assert_eq!(cursor, n_sources);
    assert!(slab_count >= 1);
}

// ---------- B. exact reference parity --------------------------------------

#[test]
fn reference_parity_bit_exact_descriptor_order() {
    let n_freqs = 37;
    let n_sources = 4_321;
    let plan = NoiseStreamPlan::build(n_freqs, n_sources, BYTES_PER_SOURCE_TEST).unwrap();

    let got = stream_accumulate(&plan, 1, prepare_slab_det, det_transfer).unwrap();
    let want = naive_reference(n_freqs, n_sources);

    assert_eq!(got.len(), want.len());
    for f in 0..n_freqs {
        assert_eq!(
            got[f].to_bits(),
            want[f].to_bits(),
            "bit-exact mismatch at f={f}: got={}, want={}",
            got[f],
            want[f],
        );
        let rel = (got[f] - want[f]).abs() / want[f].abs().max(1.0);
        assert!(rel < 1e-14);
    }
}

#[test]
fn reference_parity_covers_all_cliff_chunk_boundaries() {
    let n_freqs = 60;
    let n_sources = 2_000;
    let plan = NoiseStreamPlan::build(n_freqs, n_sources, BYTES_PER_SOURCE_TEST).unwrap();
    assert_eq!(plan.freq_chunks().len(), SWEEP_CHUNKS);

    let got = stream_accumulate(&plan, 4, prepare_slab_det, det_transfer).unwrap();
    let want = naive_reference(n_freqs, n_sources);
    for f in 0..n_freqs {
        assert_eq!(got[f].to_bits(), want[f].to_bits());
    }
}

// ---------- C. 1..20T 0-ULP determinism -------------------------------------

#[test]
fn zero_ulp_determinism_across_thread_counts_60k_sources() {
    let n_freqs = 100;
    let n_sources = 60_000;
    let plan = NoiseStreamPlan::build(n_freqs, n_sources, BYTES_PER_SOURCE_TEST).unwrap();
    assert_eq!(plan.freq_chunks().len(), SWEEP_CHUNKS);

    let t0 = Instant::now();
    let baseline = stream_accumulate(&plan, 1, prepare_slab_det, det_transfer).unwrap();
    let elapsed_1t = t0.elapsed();
    let total_ops = (n_freqs as f64) * (n_sources as f64);
    eprintln!(
        "noise_stream 60k×100 single-thread {:.2?} ({:.2} Mops/s)",
        elapsed_1t,
        total_ops / elapsed_1t.as_secs_f64() / 1.0e6,
    );

    for &threads in &[2usize, 4, 8, 20] {
        let got = stream_accumulate(&plan, threads, prepare_slab_det, det_transfer).unwrap();
        for f in 0..n_freqs {
            assert_eq!(
                got[f].to_bits(),
                baseline[f].to_bits(),
                "0-ULP break at threads={threads}, f={f}: got={}, base={}",
                got[f],
                baseline[f],
            );
        }
    }
}

// ---------- D. fail-closed negative paths -----------------------------------

#[test]
fn err_on_zero_bytes_per_source() {
    let err = NoiseStreamPlan::build(10, 10, 0).unwrap_err();
    assert_eq!(err, NoiseStreamError::InvalidBytesPerSource);
}

#[test]
fn err_on_zero_dimensions() {
    assert_eq!(
        NoiseStreamPlan::build(0, 10, 128).unwrap_err(),
        NoiseStreamError::InvalidDimensions,
    );
    assert_eq!(
        NoiseStreamPlan::build(10, 0, 128).unwrap_err(),
        NoiseStreamError::InvalidDimensions,
    );
}

#[test]
fn err_on_nan_density() {
    let plan = NoiseStreamPlan::build(4, 32, 128).unwrap();
    let err = stream_accumulate(
        &plan,
        2,
        |start, end| {
            let mut v: Vec<f64> = (start..end).map(|s| det_density(0, s)).collect();
            v[0] = f64::NAN;
            v
        },
        det_transfer,
    )
    .unwrap_err();
    match err {
        NoiseStreamError::NonFiniteOrNegative {
            freq_idx,
            source_idx,
        } => {
            assert_eq!(freq_idx, usize::MAX);
            assert_eq!(source_idx, 0);
        }
        other => panic!("expected NonFiniteOrNegative, got {other:?}"),
    }
}

#[test]
fn err_on_inf_transfer() {
    let plan = NoiseStreamPlan::build(4, 32, 128).unwrap();
    let err = stream_accumulate(&plan, 2, prepare_slab_det, |f, s| {
        if f == 2 && s == 7 {
            f64::INFINITY
        } else {
            det_transfer(f, s)
        }
    })
    .unwrap_err();
    assert_eq!(
        err,
        NoiseStreamError::NonFiniteOrNegative {
            freq_idx: 2,
            source_idx: 7,
        },
    );
}

#[test]
fn err_on_negative_density() {
    let plan = NoiseStreamPlan::build(4, 16, 128).unwrap();
    let err = stream_accumulate(
        &plan,
        1,
        |start, end| {
            let mut v: Vec<f64> = (start..end).map(|s| det_density(0, s)).collect();
            v[3] = -1.0e-12;
            v
        },
        det_transfer,
    )
    .unwrap_err();
    match err {
        NoiseStreamError::NonFiniteOrNegative {
            freq_idx,
            source_idx,
        } => {
            assert_eq!(freq_idx, usize::MAX);
            assert_eq!(source_idx, 3);
        }
        other => panic!("expected NonFiniteOrNegative, got {other:?}"),
    }
}

#[test]
fn err_on_negative_psd_contribution() {
    let plan = NoiseStreamPlan::build(4, 16, 128).unwrap();
    let err = stream_accumulate(&plan, 1, prepare_slab_det, |f, s| {
        if f == 1 && s == 5 {
            -1.0e-9
        } else {
            det_transfer(f, s)
        }
    })
    .unwrap_err();
    assert_eq!(
        err,
        NoiseStreamError::NonFiniteOrNegative {
            freq_idx: 1,
            source_idx: 5,
        },
    );
}

// ---------- E. bounded-tape invariant at every cliff point ------------------

#[test]
fn single_source_larger_than_budget_degrades_safely() {
    let huge = TAPE_BUDGET_BYTES + 1;
    let plan = NoiseStreamPlan::build(8, 3, huge).unwrap();
    assert_eq!(plan.slab_size(), 1);
    assert_eq!(plan.peak_tape_bytes(), huge);
}
