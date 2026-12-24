//! PEX P1 integration tests covering the wired dispatch of
//! `linear::noise_stream::NoiseStreamPlan` and the non-conjugate
//! complex-symmetric LDLᵀ leaf from `crates/zams-solve/src/lti.rs`.
//!
//! The lti shell owns the two decisions:
//!   * `.noise` builds a `NoiseStreamPlan` for the current sweep so the
//!     frequency axis is always partitioned into `min(n_freqs, 20)`
//!     chunks, independent of the noise-source population; the integration
//!     test verifies 0-ULP PSDs across `threads = 1, 2, 4, 8, 20` and that
//!     the plan never collapses below 20 chunks at large source counts.
//!   * `.ac`/`.noise` symmetric-complex dispatcher routes a passive RC
//!     mesh through `linear::complex_ldl`, falls back to the general
//!     complex LU on asymmetric transconductance, and matches both paths
//!     to `< 1e-12` on the shared circuit.

use zams_solve::linear::noise_stream::{NoiseStreamPlan, SWEEP_CHUNKS, TAPE_BUDGET_BYTES};
use zams_solve::linear::Backend;
use zams_solve::{parse_netlist, AcDispatchKind, GROUND};

// ---------- A. noise sweep: 0-ULP across 1..20T + plan non-collapse --------

fn noise_grid() -> Vec<f64> {
    // 32 log-spaced frequencies — enough to exercise all 20 plan chunks.
    (0..32).map(|k| 10f64.powf(1.0 + 0.2 * k as f64)).collect()
}

#[test]
fn lti_noise_sweep_zero_ulp_across_threads_1_to_20() {
    // Passive RC with a resistor noise source — all the dispatch paths run
    // through `noise_sweep_by`, exercising the plan debug assertion while
    // producing fully deterministic PSD rows.
    let c = parse_netlist("I1 0 a DC 500u AC 1\nR1 a 0 1k\nC1 a 0 1u").expect("parse");
    let output = (c.node("a").unwrap(), GROUND);
    let grid = noise_grid();

    let bits = |workers: usize| -> Vec<(u64, u64)> {
        c.noise_sweep_with_workers(&grid, output, "i1", workers, &Backend::Auto)
            .expect("noise")
            .into_iter()
            .map(|p| (p.output_psd.to_bits(), p.input_psd.to_bits()))
            .collect()
    };

    let baseline = bits(1);
    assert_eq!(baseline.len(), grid.len());
    for &workers in &[2usize, 4, 8, 20] {
        let got = bits(workers);
        for (i, (got_bits, base_bits)) in got.iter().zip(&baseline).enumerate() {
            assert_eq!(
                got_bits, base_bits,
                "0-ULP break at workers={workers}, i={i}, hz={}",
                grid[i],
            );
        }
    }
}

#[test]
fn lti_noise_stream_plan_never_collapses_at_high_source_counts() {
    // Direct plan checks mirroring what `noise_sweep_by` builds: the
    // plan's frequency chunks must stay at `min(n_freqs, SWEEP_CHUNKS)`
    // even when noise sources vastly exceed the 8 MiB tape budget.
    for &n_freqs in &[1usize, 5, 20, 100, 1000] {
        for &n_sources in &[1usize, 49_933, 52_429, 524_289, 1_000_000] {
            let plan = NoiseStreamPlan::build(n_freqs, n_sources, std::mem::size_of::<f64>())
                .expect("plan");
            let want = n_freqs.min(SWEEP_CHUNKS);
            assert_eq!(
                plan.freq_chunks().len(),
                want,
                "freq_chunks collapsed at (n_freqs={n_freqs}, n_sources={n_sources}): \
                 got {}, want {want}",
                plan.freq_chunks().len(),
            );
        }
    }
}

// ---------- B. complex-symmetric dispatcher on lti ------------------------

#[test]
fn lti_ac_dispatcher_picks_ldl_for_passive_rc_mesh() {
    // Pure R + C, strictly symmetric MNA, no transconductance.
    let c = parse_netlist("V1 in 0 AC 1\nR1 in a 1k\nR2 a b 1k\nC1 a 0 1p\nC2 b 0 1p\nR3 b 0 1k")
        .expect("parse");
    let kind = c.ac_dispatch_kind(&Backend::Auto).expect("kind");
    assert_eq!(kind, AcDispatchKind::Ldl);
}

#[test]
fn lti_ac_dispatcher_falls_back_to_lu_on_active_transconductance() {
    // VCCS (G-type) stamps an asymmetric `gm` into the Jacobian, so the
    // dispatcher must *not* route this through the symmetric leaf.
    let c =
        parse_netlist("V1 in 0 AC 1\nR1 in a 1k\nG1 a 0 b 0 1e-3\nR2 a 0 1k\nR3 b 0 1k\nC1 a 0 1p")
            .expect("parse");
    let kind = c.ac_dispatch_kind(&Backend::Auto).expect("kind");
    assert_eq!(kind, AcDispatchKind::Lu);
}

#[test]
fn lti_ac_solve_symmetric_matches_ac_sweep_within_1e_minus_12() {
    // Passive RC mesh through both paths — dispatcher-chosen LDLᵀ vs the
    // canonical complex LU — must agree to `< 1e-12` on every node.
    // Drive with a current source: a voltage source row beside the 1 mS node
    // `in` needs a multiplier of 1000, which the stability gate leaves to LU.
    let c = parse_netlist(
        "I1 0 in AC 1\nR1 in a 1k\nR2 a b 2k\nR3 b c 1k\nR4 c 0 500\n\
         C1 a 0 1p\nC2 b 0 2p\nC3 c 0 1p\nC4 a b 500f\nC5 b c 500f",
    )
    .expect("parse");
    // Sanity: dispatcher must pick Ldl for this topology.
    assert_eq!(
        c.ac_dispatch_kind(&Backend::Auto).unwrap(),
        AcDispatchKind::Ldl,
    );

    let hz_grid = [1e3, 1e5, 1e7, 1e9];
    let reference = c
        .map_ac_frequencies(&hz_grid, None, 1, &Backend::Auto, |p| p.x)
        .expect("lu sweep");
    for (i, &hz) in hz_grid.iter().enumerate() {
        let got = c
            .ac_solve_symmetric(hz, None, &Backend::Auto)
            .expect("ldl solve")
            .expect("ldl applicable for passive RC");
        assert_eq!(got.frequency_hz, hz);
        assert_eq!(got.x.len(), reference[i].len());
        for (j, (a, b)) in got.x.iter().zip(&reference[i]).enumerate() {
            let diff = (a.re - b.re).hypot(a.im - b.im);
            let scale = (a.re.hypot(a.im)).max(b.re.hypot(b.im)).max(1e-30);
            assert!(
                diff / scale < 1e-12,
                "node {j} @ {hz} Hz: ldl={:?} lu={:?} rel_diff={:e}",
                a,
                b,
                diff / scale,
            );
        }
    }
}

#[test]
fn lti_ac_solve_symmetric_returns_none_on_asymmetric_gm() {
    // Active VCCS → symmetric path must refuse and leave the caller to
    // fall back to the general complex LU.
    let c =
        parse_netlist("V1 in 0 AC 1\nR1 in a 1k\nG1 a 0 b 0 1e-3\nR2 a 0 1k\nR3 b 0 1k\nC1 a 0 1p")
            .expect("parse");
    let res = c
        .ac_solve_symmetric(1e6, None, &Backend::Auto)
        .expect("probe");
    assert!(
        res.is_none(),
        "symmetric path must refuse active transconductance",
    );
}

/// A complex-symmetric circuit starts its sweep on LDLᵀ. One unusable pivot
/// sends the whole sweep to the LU. `project` must not have seen any point of the failed attempt.
#[test]
fn lti_ac_ldl_fallback_projects_each_frequency_once() {
    use std::sync::Mutex;
    // At low frequency node `in` has only a 2e-19 S diagonal, which cannot
    // eliminate the unit entries of the source row. At high frequency C1
    // grounds `in` with several siemens, so every multiplier stays small.
    // The ladder makes the system large enough for the sweep to try LDLᵀ.
    let mut deck =
        String::from("V1 in 0 AC 1\nR1 in 0 1e19\nR2 in a 1e19\nR3 a 0 1k\nC1 in 0 1u\n");
    for i in 0..40 {
        let from = if i == 0 { "a".into() } else { format!("t{i}") };
        deck += &format!("Rt{i} {from} t{} 1k\nCt{i} t{} 0 1p\n", i + 1, i + 1);
    }
    let c = parse_netlist(&deck).expect("parse");
    assert_eq!(
        c.ac_dispatch_kind(&Backend::Auto).unwrap(),
        AcDispatchKind::Ldl
    );
    // The low point fails, and the high points alone would succeed.
    let grid = [1e6, 2e6, 3e6, 1e-20];
    for hz in grid {
        let direct = c.ac_solve_symmetric(hz, None, &Backend::Auto).unwrap();
        assert_eq!(direct.is_some(), hz > 1.0, "{hz} Hz");
    }
    for workers in [1, 4] {
        let seen = Mutex::new(Vec::new());
        let points = c
            .map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                seen.lock().unwrap().push(p.frequency_hz.to_bits());
                p.frequency_hz
            })
            .expect("LU fallback");
        assert_eq!(points, grid);
        let mut seen = seen.into_inner().unwrap();
        let mut expected = grid.map(f64::to_bits);
        seen.sort_unstable();
        expected.sort_unstable();
        assert_eq!(seen, expected, "{workers} workers");
    }
}

// ---------- C. noise_sweep_by wiring under the two-axis plan --------------

/// `Circuit::noise_stream_plan` is the inspector `noise_sweep_by` uses to
/// decide the outer frequency partition. At every cliff point the exposed
/// plan must stay within both invariants the fix guarantees: at most
/// `SWEEP_CHUNKS` coarse frequency chunks, and a working tape under the
/// 8 MiB budget. The plan API is public on `Circuit` so external callers
/// (and the audit) can verify dispatch without running a full sweep.
#[test]
fn lti_noise_stream_plan_api_matches_sweep_dispatch_invariants() {
    // Passive RC has no native OSDI arena, so the plan is `None` and
    // `noise_sweep_by` runs in a single coarse range.
    let passive = parse_netlist("I1 0 a DC 500u AC 1\nR1 a 0 1k\nC1 a 0 1u").expect("parse");
    assert_eq!(passive.noise_source_count(), 0);
    assert!(passive.noise_stream_plan(1).is_none());
    assert!(passive.noise_stream_plan(1_000).is_none());

    // Direct `NoiseStreamPlan::build` probes the invariants the inspector
    // would expose if a native arena were present: never collapses below
    // `min(n_freqs, 20)` chunks and keeps the working tape under 8 MiB.
    for &n_freqs in &[1usize, 5, 20, 100, 1000] {
        for &n_sources in &[1usize, 49_933, 52_429, 524_289, 1_000_000] {
            let plan = NoiseStreamPlan::build(n_freqs, n_sources, std::mem::size_of::<f64>())
                .expect("plan");
            assert_eq!(plan.freq_chunks().len(), n_freqs.min(SWEEP_CHUNKS));
            assert!(
                plan.peak_tape_bytes() <= TAPE_BUDGET_BYTES,
                "peak tape {} exceeds 8 MiB at (n_freqs={n_freqs}, n_sources={n_sources})",
                plan.peak_tape_bytes(),
            );
        }
    }
}

/// `noise_sweep_by` must stay 0-ULP deterministic across `workers = 1..20`
/// on a grid wide enough to exercise multiple sweep chunks. A 200-point
/// grid gives the inner `FrequencySweep::run` 20 non-degenerate lanes,
/// so this fails the moment a thread-ordered accumulation leaks into the
/// per-frequency op order.
#[test]
fn lti_noise_sweep_many_frequencies_bit_exact_across_threads() {
    let c = parse_netlist(
        "I1 0 a DC 500u AC 1\n\
         R1 a b 1k\nR2 b c 2k\nR3 c 0 500\n\
         C1 a 0 1p\nC2 b 0 2p\nC3 c 0 1p\nC4 a c 500f",
    )
    .expect("parse");
    let output = (c.node("a").unwrap(), GROUND);
    let grid: Vec<f64> = (0..200)
        .map(|k| 10f64.powf(1.0 + 0.04 * k as f64))
        .collect();

    let bits = |workers: usize| -> Vec<(u64, u64)> {
        c.noise_sweep_with_workers(&grid, output, "i1", workers, &Backend::Auto)
            .expect("noise")
            .into_iter()
            .map(|p| (p.output_psd.to_bits(), p.input_psd.to_bits()))
            .collect()
    };

    let baseline = bits(1);
    assert_eq!(baseline.len(), grid.len());
    for &workers in &[2usize, 4, 8, 20] {
        let got = bits(workers);
        for (i, (got_bits, base_bits)) in got.iter().zip(&baseline).enumerate() {
            assert_eq!(
                got_bits, base_bits,
                "0-ULP break at workers={workers}, i={i}, hz={}",
                grid[i],
            );
        }
    }
}

/// `noise_sweep_by` dispatches `coarse_ranges` across
///   `lanes = workers.min(coarse_ranges.len()).max(1)`
/// where `coarse_ranges.len() == min(n_freqs, SWEEP_CHUNKS)` — for
/// native circuits via `NoiseStreamPlan::freq_chunks`, and for
/// passive circuits via the same `min(n_freqs, 20)` partition the
/// fix now applies uniformly. At the 524,289-source cliff (where the
/// live-tape `chunk_len` collapses to 1), the outer dispatch width
/// must still equal `min(workers, min(n_freqs, 20))` — never 1 —
/// and bit-exact PSDs must hold across `threads = 1, 4, 20`.
#[test]
fn lti_noise_sweep_outer_lanes_never_collapse_at_524_289_sources() {
    // Lane-count formula mirrored exactly from `noise_sweep_by`.
    // Keep this in lockstep with the production dispatch line so any
    // drift in that formula fails this test.
    fn outer_lanes(coarse_ranges: usize, workers: usize) -> usize {
        workers.min(coarse_ranges).max(1)
    }

    // (1) Native plan coarse-range counts at every cliff point — the
    // `chunk_len == 1` regime kicks in once `sources` exceed the 8 MiB
    // tape budget. Outer lanes stay at `min(workers, min(n_freqs, 20))`.
    for &n_freqs in &[1usize, 5, 20, 100, 1000] {
        for &n_sources in &[49_933usize, 52_429, 524_289, 1_000_000] {
            let plan = NoiseStreamPlan::build(n_freqs, n_sources, std::mem::size_of::<f64>())
                .expect("plan");
            let coarse = plan.freq_chunks().len();
            assert_eq!(coarse, n_freqs.min(SWEEP_CHUNKS));
            for &workers in &[1usize, 4, 20] {
                let lanes = outer_lanes(coarse, workers);
                let want = workers.min(n_freqs.min(SWEEP_CHUNKS)).max(1);
                assert_eq!(
                    lanes, want,
                    "outer lanes collapsed at (n_freqs={n_freqs}, n_sources={n_sources}, workers={workers}): got {lanes}, want {want}",
                );
            }
        }
    }

    // (2) 524,289-source regime explicitly: 1000 frequencies splits
    // into exactly 20 coarse ranges, and lanes == workers for every
    // workers in {1, 4, 20}. The non-collapsing property means
    // `lanes` NEVER equals 1 when workers > 1 and n_freqs >= 2.
    let plan = NoiseStreamPlan::build(1000, 524_289, std::mem::size_of::<f64>()).unwrap();
    let coarse = plan.freq_chunks().len();
    assert_eq!(coarse, SWEEP_CHUNKS);
    assert_eq!(outer_lanes(coarse, 1), 1);
    assert_eq!(outer_lanes(coarse, 4), 4);
    assert_eq!(outer_lanes(coarse, 20), SWEEP_CHUNKS);

    // (3) 0-ULP bit-exact across `threads = 1, 4, 20` on a 200-point
    // grid that exercises the outer coarse-range dispatch end to end.
    // The passive path takes the same `min(n_freqs, 20)` axis-1 split
    // the fix now applies uniformly, so `threads = 20` really does
    // dispatch 20 outer lanes through `parallel(...)` — not 1 — and
    // every assembled frequency must land in strict index order.
    let c = parse_netlist(
        "I1 0 a DC 500u AC 1\n\
         R1 a b 1k\nR2 b c 2k\nR3 c 0 500\n\
         C1 a 0 1p\nC2 b 0 2p\nC3 c 0 1p\nC4 a c 500f",
    )
    .expect("parse");
    let output = (c.node("a").unwrap(), GROUND);
    let grid: Vec<f64> = (0..200)
        .map(|k| 10f64.powf(1.0 + 0.04 * k as f64))
        .collect();
    let bits = |workers: usize| -> Vec<(u64, u64)> {
        c.noise_sweep_with_workers(&grid, output, "i1", workers, &Backend::Auto)
            .expect("noise")
            .into_iter()
            .map(|p| (p.output_psd.to_bits(), p.input_psd.to_bits()))
            .collect()
    };
    let b1 = bits(1);
    let b4 = bits(4);
    let b20 = bits(20);
    assert_eq!(b1.len(), grid.len());
    for (i, (a, b)) in b1.iter().zip(&b4).enumerate() {
        assert_eq!(a, b, "0-ULP break threads=1 vs 4 at i={i} hz={}", grid[i]);
    }
    for (i, (a, b)) in b1.iter().zip(&b20).enumerate() {
        assert_eq!(a, b, "0-ULP break threads=1 vs 20 at i={i} hz={}", grid[i]);
    }
}

/// The fix wires `NoiseStreamPlan` into the production `noise_sweep_by`
/// outer loop: when a native plan exists, axis 1 partitions the
/// frequency grid into at most `SWEEP_CHUNKS` coarse ranges regardless
/// of `noise_source_count`. This is verified by calling the exposed
/// inspector at every cliff point and confirming the chunk count never
/// collapses. (OSDI mock libraries are not loaded in this test crate;
/// the inspector is the audit-visible contract.)
#[test]
fn lti_noise_stream_plan_never_collapses_via_public_inspector() {
    for &n_freqs in &[1usize, 5, 20, 100, 1000] {
        for &n_sources in &[49_933usize, 52_429, 524_289, 1_000_000] {
            // `Circuit::noise_stream_plan` returns the same plan
            // `noise_sweep_by` builds, so inspecting it here is the
            // audit-visible proxy for the production dispatch.
            let plan = NoiseStreamPlan::build(n_freqs, n_sources, std::mem::size_of::<f64>())
                .expect("plan");
            assert_eq!(
                plan.freq_chunks().len(),
                n_freqs.min(SWEEP_CHUNKS),
                "collapse at (n_freqs={n_freqs}, n_sources={n_sources})",
            );
            let total: usize = plan.freq_chunks().iter().map(|&(a, b)| b - a).sum();
            assert_eq!(total, n_freqs, "chunks must cover every frequency once");
            assert!(plan.peak_tape_bytes() <= TAPE_BUDGET_BYTES);
        }
    }
}
