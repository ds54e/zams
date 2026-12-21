// SPDX-License-Identifier: Apache-2.0 OR MIT
use super::*;
use std::path::PathBuf;
use std::process::Command;
use std::sync::OnceLock;

pub(super) fn fixtures() -> Option<&'static PathBuf> {
    static DIR: OnceLock<PathBuf> = OnceLock::new();
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists().unwrap() {
        eprintln!("BSIM4 test skipped, offline bundle unavailable");
        return None;
    }
    Some(DIR.get_or_init(|| {
        let dir = crate::mock::build_dir();
        let build = Command::new(if cfg!(windows) { "python" } else { "python3" })
            .args(["-B", "pdk/test_bsim4_ecl.py"])
            .arg(root)
            .arg(&dir)
            .output()
            .unwrap();
        assert!(build.status.success(), "{build:?}");
        dir
    }))
}

#[test]
fn direct_caps_match_dense_b4acld_bits_dc_ac_tran() {
    let Some(dir) = fixtures() else { return };
    let parity = dir.join(format!("parity{}", std::env::consts::EXE_SUFFIX));
    let result = Command::new(parity).output().unwrap();
    assert!(result.status.success(), "{result:?}");
}

#[test]
fn mx_restored_history_cannot_predict_across_a_switch_or_table_face() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arena = mx_arena(dir)?;
    for (pin, boundary, offset) in [
        (0, 0., 1e-11),
        (0, 0., 1e-7),
        (1, -1.98, 1e-9),
        (1, 1.98, -1e-9),
        (0, 1.98, -1e-9),
        (4, -1.95, 1e-9),
        (4, 0.675, -1e-9),
        (4, 0.325, -1e-9),
        (4, -0.375, 1e-9),
    ] {
        let mut x = [0.7, 1.2, 0., -0.12, -0.12, -0.12, -0.12];
        x[pin] = boundary + offset;
        probe(&mut arena, &x, MappedStamp::Newton.into(), 0)?;
        assert_eq!(arena.take_bsim4_hits(), [0, 0, 1]);
        let anchor = arena.snapshot();
        x[pin] = boundary - offset;
        let warm = probe(&mut arena, &x, MappedStamp::FastResidual, ENABLE_LIM)?;
        let hits = arena.take_bsim4_hits();
        // A full rollback invalidates the tangent and restores limiter state.
        arena.restore(&anchor)?;
        let fresh = probe(&mut arena, &x, MappedStamp::FastResidual, ENABLE_LIM)?;
        assert_eq!(warm, fresh, "pin {pin} at {boundary} V, step {offset}");
        assert_eq!(hits, arena.take_bsim4_hits());
        assert_eq!(hits[0], 0);
    }
    Ok(())
}

fn mx_library(dir: &std::path::Path) -> Result<Arc<OsdiLibrary>> {
    // SAFETY: compiled locally from the digest-checked Berkeley sources.
    unsafe { OsdiLibrary::load(dir.join("bsim4_ecl.osdi")) }
}

fn mx_arena(dir: &std::path::Path) -> Result<OsdiArena> {
    let lib = mx_library(dir)?;
    let mut card = lib.instance("bsim4_ecl")?;
    card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
    card.setup(300.15, &[0, 1, 2, 3], 4)
}

fn probe(
    arena: &mut OsdiArena,
    x: &[f64],
    stamp: BatchStamp,
    flags: u32,
) -> Result<(Vec<u64>, Vec<u64>)> {
    let mut residual = Vec::new();
    let mut jacobian = Vec::new();
    OsdiArena::eval_batch_impl(
        std::iter::once((0, arena)),
        x,
        |_| Ok(&[0, 1, 2, 3, 4, 5, 6]),
        0.,
        ANALYSIS_TRAN | EVAL_BYPASS_MX | flags,
        1e-12,
        stamp,
        BatchPolicy::Berkeley,
        |_, out| {
            assert!(!out.limited);
            residual.extend(out.f.iter().chain(out.q).map(|v| v.to_bits()));
            jacobian.extend(out.jr.iter().chain(out.jq).map(|v| v.to_bits()));
        },
    )?;
    Ok((residual, jacobian))
}

#[test]
fn mx_concurrent_plane_publication_matches_serial_bits() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let template = mx_arena(dir)?.instance_template();
    let mut expected = None;
    // A distinct temperature gives the first group a cold table. Race on
    // the same two planes, then read the published pair with fewer workers.
    for threads in [20, 12, 1] {
        let mut arenas = Vec::new();
        for _ in 0..threads {
            arenas.push(template.instance()?.setup(312.5, &[0, 1, 2, 3], 4)?);
        }
        let barrier = &std::sync::Barrier::new(threads);
        std::thread::scope(|scope| {
            let mut workers = Vec::new();
            for mut arena in arenas {
                workers.push(scope.spawn(move || {
                    let x = [-0.5, 0.75, 0., -0.125, -0.125, -0.125, -0.125];
                    barrier.wait();
                    let bits = probe(&mut arena, &x, MappedStamp::Newton.into(), 0).unwrap();
                    assert_eq!(arena.take_bsim4_hits(), [0, 0, 1]);
                    bits
                }));
            }
            for worker in workers {
                let bits = worker.join().unwrap();
                assert_eq!(&bits, expected.get_or_insert_with(|| bits.clone()));
            }
        });
    }
    Ok(())
}

#[test]
fn mx_distinct_keys_admit_across_chunks_and_worker_counts() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let template = mx_arena(dir)?.instance_template();
    const KEYS: usize = 67;
    let mut expected = None;
    // Temperature is part of the channel key. Recreate every device on
    // each pass so even warm lookups must traverse the shared registry.
    for workers in [8, 1, 3] {
        let mut arenas = Vec::new();
        for i in 0..KEYS {
            arenas.push(
                template
                    .instance()?
                    .setup(320. + i as f64 * 0.1, &[0, 1, 2, 3], 4)?,
            );
        }
        if workers == 1 {
            arenas.reverse();
        }
        let chunks = arenas.chunks_mut(KEYS.div_ceil(workers));
        let barrier = &std::sync::Barrier::new(chunks.len());
        let mut bits = std::thread::scope(|scope| {
            let mut jobs = Vec::new();
            for chunk in chunks {
                jobs.push(scope.spawn(move || {
                    barrier.wait();
                    let x = [0.5, 0.75, 0., -0.125, -0.125, -0.125, -0.125];
                    chunk
                        .iter_mut()
                        .map(|a| {
                            let stamp = probe(a, &x, MappedStamp::Newton.into(), 0).unwrap();
                            assert_eq!(a.take_bsim4_hits(), [0, 0, 1]);
                            stamp
                        })
                        .collect::<Vec<_>>()
                }));
            }
            jobs.into_iter()
                .flat_map(|job| job.join().unwrap())
                .collect::<Vec<_>>()
        });
        if workers == 1 {
            bits.reverse();
        }
        assert_eq!(&bits, expected.get_or_insert_with(|| bits.clone()));
    }
    Ok(())
}

#[test]
fn reset_bypass_is_one_shot_and_local_to_the_selected_lane() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    for preset in [EVAL_BYPASS_MX, EVAL_BYPASS_AX] {
        let mut pair = [mx_arena(dir)?, mx_arena(dir)?];
        let run = |pair: &mut [OsdiArena; 2], gate| -> Result<_> {
            OsdiArena::eval_batch_impl(
                pair.iter_mut().enumerate(),
                &[0.75, gate, 0., -0.125, -0.125, -0.125, -0.125],
                |_| Ok(&[0, 1, 2, 3, 4, 5, 6]),
                0.,
                ANALYSIS_TRAN | preset,
                1e-12,
                MappedStamp::Newton,
                BatchPolicy::Berkeley,
                |_, _| {},
            )?;
            Ok(pair
                .each_ref()
                .map(|a| a.last_eval_bits() & RET_TAYLOR != 0))
        };
        assert_eq!(run(&mut pair, 1.)?, [false, false]);
        assert_eq!(run(&mut pair, 1.0000001)?, [true, true]);
        pair[0].reset_bypass();
        assert_eq!(pair[0].last_eval_bits(), 0);
        assert_eq!(pair[0].take_bsim4_hits()[0], 1);
        assert_eq!(run(&mut pair, 1.0000002)?, [false, true]);
        assert_eq!(run(&mut pair, 1.0000003)?, [true, true]);
    }
    Ok(())
}

#[test]
fn mx_bypass_snapshot_replays_after_speculative_refresh_zero_ulp() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arena = mx_arena(dir)?;
    let newton = |arena: &mut OsdiArena, gate| {
        let pins = [0.5, gate, 0., -0.125, -0.125, -0.125, -0.125];
        probe(arena, &pins, MappedStamp::Newton.into(), 0)
    };
    assert!(arena.capture_bypass().is_none());
    newton(&mut arena, 0.75)?;
    newton(&mut arena, 0.750002)?;
    let flags = arena.last_eval_bits();
    assert_ne!(flags & RET_TAYLOR, 0);
    let history = arena.snapshot_states();
    let bank = arena.capture_bypass().unwrap();
    let expected = newton(&mut arena, 0.750004)?;
    assert_eq!(arena.take_bsim4_hits()[0], 2);

    // Overwrite the reference, the residuals and the resident Jacobian.
    assert_ne!(newton(&mut arena, 0.9)?.1, expected.1);
    newton(&mut arena, 0.9000001)?;
    arena.restore(&history)?;
    arena.restore_bypass(Some(&bank));
    assert_eq!(arena.last_eval_bits(), flags);
    assert_eq!(arena.capture_bypass().unwrap().reference, bank.reference);
    assert_eq!(newton(&mut arena, 0.750004)?, expected);
    assert_eq!(arena.take_bsim4_hits()[0], 2);

    // A repeated bias must replay the saved F/Q, not the speculative scratch.
    let repeated = newton(&mut arena, 0.750002)?;
    newton(&mut arena, 0.9)?;
    arena.restore(&history)?;
    arena.restore_bypass(Some(&bank));
    assert_eq!(newton(&mut arena, 0.750002)?, repeated);
    assert_ne!(arena.last_eval_bits() & RET_DORMANT_EXACT, 0);

    let mut other = mx_arena(dir)?;
    newton(&mut other, 0.75)?;
    other.restore_bypass(Some(&bank));
    assert_eq!(other.last_eval_bits(), 0);
    newton(&mut other, 0.750004)?;
    assert_eq!(other.take_bsim4_hits()[0], 0);
    Ok(())
}

#[test]
fn mx_cross_step_newton_and_sample_keep_the_original_tangent() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    for drain in [0.5, -0.5] {
        let mut arena = mx_arena(dir)?;
        // The negative drain puts the folded body at +0.375 V.
        let mut x = [drain, 0.75, 0., -0.125, -0.125, -0.125, -0.125];
        let newton = MappedStamp::Newton.into();
        let (_, anchor) = probe(&mut arena, &x, newton, 0)?;
        assert_eq!(arena.take_bsim4_hits(), [0, 0, 1]);
        for step in [2e-6, 4e-6, 6e-6] {
            x[1] = 0.75 + step;
            let (residual, jac) = probe(&mut arena, &x, newton, ENABLE_LIM)?;
            assert_eq!(jac, anchor);
            assert_eq!(arena.take_bsim4_hits(), [1, 0, 0]);
            assert_eq!(arena.state_slice()[2], x[1]);
            let (sample, _) = probe(&mut arena, &x, MappedStamp::FastResidual, 0)?;
            assert_eq!(arena.take_bsim4_hits(), [1, 0, 0]);
            assert_eq!(sample, residual);
        }
        // Motion is measured from the full load, even after several hits.
        x[1] = 0.75 + 101e-6;
        probe(&mut arena, &x, newton, ENABLE_LIM)?;
        assert_eq!(arena.take_bsim4_hits(), [0, 0, 1]);
    }
    Ok(())
}

#[test]
fn bsim4_interns_matching_geometry_and_temperature_per_model() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    // SAFETY: compiled locally from the digest-checked Berkeley sources.
    let lib = unsafe { OsdiLibrary::load(dir.join("bsim4_ecl.osdi"))? };
    let setup = |w, l, nf, temp, polarity| {
        let mut b = lib.instance("bsim4_ecl")?;
        b.set_int_param(ParamScope::Model, "type", polarity)?;
        for (name, v) in [("w", w), ("l", l), ("nf", nf)] {
            b.set_real_param(ParamScope::Instance, name, v)?;
        }
        b.setup(temp, &[0, 1, 2, 3], 4)
    };
    let address = |a: &OsdiArena| {
        let m = a.model();
        assert!(m.shared_size_words > 0);
        // SAFETY: V1 reserves the last pointer before the detached tail.
        unsafe {
            a.storage
                .ptr::<Data>(m.inst_bytes - size_of::<Data>())
                .read()
        }
    };
    let mut first = setup(2e-6, 1e-6, 1., 300., 1)?;
    let mut same = setup(2e-6, 1e-6, 1., 300., 1)?;
    let shared = address(&first);
    assert!(!shared.is_null());
    assert_eq!(shared, address(&same));
    let bias = [0.8, 1., -0., 0.];
    let expected = crate::mock::fingerprint(first.eval(&bias, 0., ANALYSIS_AC)?);
    drop(first);
    let model = same.configured_model().clone();
    let others = [
        setup(3e-6, 1e-6, 1., 300., 1)?,
        setup(2e-6, 2e-6, 1., 300., 1)?,
        setup(2e-6, 1e-6, 2., 300., 1)?,
        setup(2e-6, 1e-6, 1., 350., 1)?,
        setup(2e-6, 1e-6, 1., 300., -1)?,
    ];
    assert_eq!(model.sizes.lock().unwrap().len(), 5);
    for other in others {
        assert_ne!(shared, address(&other));
    }
    for i in 0..128 {
        let temp = 301. + i as f64 * 0.25;
        let other = setup(2e-6, 1e-6, 1., temp, 1)?;
        assert!(Arc::ptr_eq(&model, other.configured_model()));
        assert_eq!(model.sizes.lock().unwrap().len(), 2);
    }
    assert_eq!(model.sizes.lock().unwrap().len(), 1);
    assert_eq!(shared, address(&same));
    assert_eq!(
        expected,
        crate::mock::fingerprint(same.eval(&bias, 0., ANALYSIS_AC)?)
    );
    drop(same);
    assert!(model.sizes.lock().unwrap().is_empty());
    Ok(())
}

#[test]
fn bsim4_releases_size_after_concurrent_arena_drops() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    // SAFETY: compiled locally from the digest-checked Berkeley sources.
    let lib = unsafe { OsdiLibrary::load(dir.join("bsim4_ecl.osdi"))? };
    let seed = lib.instance("bsim4_ecl")?.setup(300., &[0, 1, 2, 3], 4)?;
    let template = seed.instance_template();
    drop(seed);
    let mut workers = [const { Vec::new() }; 4];
    for group in &mut workers {
        for i in 0..32 {
            let builder = template.instance()?;
            group.push(builder.setup(300. + i as f64, &[0, 1, 2, 3], 4)?);
        }
    }
    assert_eq!(template.model.sizes.lock().unwrap().len(), 32);
    let barrier = &std::sync::Barrier::new(workers.len());
    std::thread::scope(|scope| {
        for group in workers {
            scope.spawn(move || {
                barrier.wait();
                drop(group);
            });
        }
    });
    assert!(template.model.sizes.lock().unwrap().is_empty());
    Ok(())
}

#[test]
fn transient_bypass_options_apply_in_a_fresh_process() {
    let Some(dir) = fixtures() else { return };
    let result = Command::new(dir.join(format!("parity{}", std::env::consts::EXE_SUFFIX)))
        .env("ZAMS_MX_RADIUS_UV", "50")
        .env("ZAMS_AX_HISTORY_FREE", "0")
        .arg("--ab")
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
}

#[test]
fn batch_reports_each_jacobian_hit_and_drains_job_totals_once() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let template = mx_arena(dir)?.instance_template();
    let mut arenas = (0..OsdiArena::BATCH_WIDTH)
        .map(|_| template.instance()?.setup(300.15, &[0, 1, 2, 3], 4))
        .collect::<Result<Vec<_>>>()?;
    let unchanged = RET_ANCHOR_HIT | RET_UNCHANGED_JAC;
    let newton = MappedStamp::Newton;
    for (step, stamp, preset, bits, taylor) in [
        (0., newton, EVAL_BYPASS_AX, 0, 0),
        (0., newton, EVAL_BYPASS_AX, unchanged, 0),
        (1e-7, newton, EVAL_BYPASS_AX, unchanged | RET_TAYLOR, 16),
        (2e-7, MappedStamp::Residual, EVAL_BYPASS_AX, RET_TAYLOR, 16),
        (0., newton, EVAL_BYPASS_AX, unchanged, 0),
        (0., newton, 0, 0, 0),
    ] {
        OsdiArena::eval_batch_impl(
            arenas.iter_mut().enumerate(),
            &[0.75, 1. + step, 0., -0.125, -0.125, -0.125, -0.125],
            |_| Ok(&[0, 1, 2, 3, 4, 5, 6]),
            0.,
            ANALYSIS_TRAN | preset,
            1e-12,
            stamp,
            BatchPolicy::Berkeley,
            |_, _| {},
        )?;
        assert_eq!(arenas[0].take_bsim4_hits(), [taylor, 0, 0]);
        for arena in &mut arenas {
            assert_eq!(arena.last_eval_bits(), bits);
            assert_eq!(arena.take_bsim4_hits(), [0; 3]);
        }
    }
    Ok(())
}

#[test]
fn mx_overwrite_matches_additive_across_restores_and_misses() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    // A separate image lets the oracle decline the extension without
    // changing the shared adapter used by the concurrent tests.
    let copy = crate::mock::build_dir();
    std::fs::copy(dir.join("bsim4_ecl.osdi"), copy.join("bsim4_ecl.osdi")).unwrap();
    let mut legacy = Arc::into_inner(mx_library(&copy)?).unwrap();
    assert!(legacy.bsim4_overwrite);
    legacy.bsim4_overwrite = false;
    let setup = |lib: Arc<OsdiLibrary>| {
        let mut card = lib.instance("bsim4_ecl")?;
        card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
        card.setup(300.15, &[0, 1, GROUND, GROUND], 2)
    };
    let mut pair = [setup(mx_library(dir)?)?, setup(Arc::new(legacy))?];
    let mx = ANALYSIS_TRAN | EVAL_BYPASS_MX;
    let newton = MappedStamp::Newton;
    let residual = MappedStamp::Residual;
    let run = |pair: &mut [OsdiArena; 2], gate, flags, gmin, stamp: MappedStamp| -> Result<u32> {
        let mut stamps = Vec::new();
        for a in pair.iter_mut() {
            // A stale stamp or partial next-state publication must be visible.
            let scratch = a.model().layout.state[(!a.current) as usize];
            a.buffer_mut(scratch).fill(f64::NAN);
            let outputs = if a.last_eval_bits() & RET_JAC_RESIDENT == 0 {
                EvalMode::Newton
            } else {
                EvalMode::Residuals
            };
            a.buffer_mut(a.stamp_buffer(outputs)).fill(f64::NAN);
            OsdiArena::eval_batch_impl(
                std::iter::once((0, &mut *a)),
                &[0.5, gate, -0.125, -0.125, -0.125],
                |_| Ok(&[0, 1, 2, 3, 4]),
                0.,
                flags,
                gmin,
                stamp,
                BatchPolicy::Berkeley,
                |_, out| stamps.push(crate::mock::fingerprint(out)),
            )?;
            stamps
                .last_mut()
                .unwrap()
                .extend(a.state_slice().iter().map(|v| v.to_bits()));
        }
        assert_eq!(stamps[0], stamps[1]);
        let bits = pair[0].last_eval_bits();
        assert_eq!(
            bits & !(RET_JAC_RESIDENT | RET_DORMANT_EXACT),
            pair[1].last_eval_bits()
        );
        assert_eq!(
            pair[0].last_jacobian_unchanged(),
            bits & RET_UNCHANGED_JAC != 0
        );
        Ok(bits)
    };
    let resident = RET_JAC_RESIDENT;
    let same = RET_ANCHOR_HIT | RET_UNCHANGED_JAC;
    let fresh = RET_TABLE | resident;
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, fresh);
    let states = pair.each_ref().map(OsdiArena::snapshot_states);
    let full = pair.each_ref().map(OsdiArena::snapshot);
    assert_eq!(
        run(&mut pair, 1., mx, 1e-12, newton)?,
        same | resident | RET_DORMANT_EXACT
    );
    assert_eq!(
        run(&mut pair, 1.000002, mx | ENABLE_LIM, 1e-12, residual)?,
        RET_TAYLOR | resident
    );
    assert!(!pair[0].last_jacobian_unchanged());
    for (a, image) in pair.iter_mut().zip(states) {
        a.restore(&image)?;
        assert_eq!(a.last_eval_bits(), 0);
    }
    // Restore and rebind retain the tangent but require rewriting both arrays.
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, same | resident);
    for a in &mut pair {
        a.rebind();
        assert!(!a.last_jacobian_unchanged());
    }
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, same | resident);
    // A staged additive lane may never execute after a prefix error.
    for a in &mut pair {
        a.prepare_lane(EvalMode::Newton, false);
        assert_eq!(a.last_eval_bits(), 0);
    }
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, same | resident);
    assert_eq!(run(&mut pair, 1.1, mx, 1e-12, residual)?, RET_TABLE);
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, same | resident);
    assert_eq!(run(&mut pair, 1., mx, 1e-7, newton)?, fresh);
    assert_eq!(run(&mut pair, 1.2, mx, 1e-7, newton)?, fresh);
    assert_eq!(
        run(&mut pair, 6., mx | ENABLE_LIM, 1e-7, newton)?,
        EVAL_RET_FLAG_LIM
    );
    for (a, image) in pair.iter_mut().zip(full) {
        a.restore(&image)?;
    }
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, fresh);
    // A combined load aliases the two arrays and forces the next Newton
    // pass through scalar rebinding before overwrite can resume.
    for a in &mut pair {
        a.load_stamp(ANALYSIS_TRAN, EvalMode::Combined(2.));
        assert!(a.combined);
        assert_eq!(a.last_eval_bits(), 0);
    }
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, 0);
    assert_eq!(run(&mut pair, 1., mx, 1e-12, newton)?, same | resident);
    for flags in [
        ANALYSIS_TRAN,
        ANALYSIS_TRAN | EVAL_BYPASS_AX,
        mx | INIT_LIM | ENABLE_LIM,
        mx | ANALYSIS_DC,
        mx | INITIAL_STEP,
        mx | CALC_OP,
        mx | CALC_NOISE,
        mx | ANALYSIS_NOISE,
    ] {
        assert_eq!(run(&mut pair, -0., flags, 1e-12, newton)? & resident, 0);
    }
    Ok(())
}

#[test]
fn mx_rust_matches_c_all_access_layouts_and_polarities() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let hot = mx_library(dir)?;
    assert!(hot.mx_hot);
    assert_eq!(align_of::<MxHot>(), 64);
    assert_eq!(size_of::<MxHot>(), 1216);
    let copy = crate::mock::build_dir();
    std::fs::copy(dir.join("bsim4_ecl.osdi"), copy.join("bsim4_ecl.osdi")).unwrap();
    let mut native = Arc::into_inner(mx_library(&copy)?).unwrap();
    native.mx_hot = false;
    let native = Arc::new(native);
    let newton = MappedStamp::Newton;
    let res = MappedStamp::Residual;
    for layout in 0..4 {
        for polarity in [-1, 1] {
            let setup = |lib: &Arc<OsdiLibrary>| -> Result<_> {
                let mut b = lib.instance("bsim4_ecl")?;
                b.set_int_param(ParamScope::Model, "type", polarity)?;
                b.set_int_param(ParamScope::Model, "rbodymod", 1)?;
                b.set_real_param(ParamScope::Model, "rsh", 12.5)?;
                b.set_real_param(
                    ParamScope::Instance,
                    "nrd",
                    if layout & 1 != 0 { 0.75 } else { 0. },
                )?;
                b.set_real_param(
                    ParamScope::Instance,
                    "nrs",
                    if layout & 2 != 0 { 1.25 } else { 0. },
                )?;
                b.setup(300.15, &[0, 1, 2, 3], 4)
            };
            let mut pair = [setup(&hot)?, setup(&native)?];
            let n = pair[0].active_nodes();
            let rows: Vec<u32> = (0..n as u32).collect();
            let mapping = pair[0].scatter.node_mapping.clone();
            for d in [0.413, -0.413] {
                let mut x = vec![0.; n];
                for (&r, value) in mapping
                    .iter()
                    .zip([d, 0.73, -0., -0.12, d, -0., 0.73, 0.73, -0.12, -0.13, -0.14])
                {
                    x[r as usize] = value * f64::from(polarity);
                }
                let mut image: Option<[OsdiStateSnapshot; 2]> = None;
                for (step, (stamp, motion, lim, gmin)) in [
                    (newton, 0., 0, 0.),
                    (newton, 0., ENABLE_LIM, 0.),
                    (res, 1e-7, ENABLE_LIM, 0.),
                    (newton, 2e-7, ENABLE_LIM, 0.),
                    (newton, 3e-7, 0, 0.),
                    (res, 0., 0, 0.),
                    (newton, 0., 0, -0.),
                    (res, 1e-7, ENABLE_LIM, -0.),
                    (newton, 0., 0, 1e-7),
                    (newton, 2e-7, ENABLE_LIM, 1e-7),
                    (res, 0.1, 0, 1e-7),
                    (newton, 1e-7, 0, 1e-7),
                ]
                .into_iter()
                .enumerate()
                {
                    x[1] = (0.73 + motion) * f64::from(polarity);
                    if step == 3 {
                        for (a, snapshot) in pair.iter_mut().zip(image.take().unwrap()) {
                            a.restore(&snapshot)?;
                        }
                    }
                    let mut observed = Vec::new();
                    for a in &mut pair {
                        if step == 4 {
                            a.rebind();
                        }
                        if step == 3 || step == 4 {
                            for target in a.model().layout.jac {
                                a.buffer_mut(target).fill(-9.);
                            }
                        }
                        OsdiArena::eval_batch_bits_impl(
                            std::iter::once((7, &mut *a)),
                            &x,
                            |_| Ok(&rows),
                            0.,
                            ANALYSIS_TRAN | EVAL_BYPASS_MX | lim,
                            gmin,
                            stamp,
                            BatchPolicy::Berkeley,
                            |i, out, bits| {
                                assert_eq!(i, 7);
                                observed.push((bits, crate::mock::fingerprint(out)));
                            },
                        )?;
                        let (flags, data) = observed.last_mut().unwrap();
                        assert_eq!(*flags, a.last_eval_bits());
                        let s = a.snapshot();
                        data.extend(
                            s.state_values()
                                .iter()
                                .chain(s.prev_solve())
                                .map(|v| v.to_bits()),
                        );
                        data.push(s.epoch());
                    }
                    assert_eq!(
                        observed[0], observed[1],
                        "layout {layout}, type {polarity}, d {d}, step {step}"
                    );
                    let Transient::BerkeleyBatch { hot: Some(h), .. } = &pair[0].transient else {
                        panic!()
                    };
                    assert_eq!(h.anchor.layout, layout);
                    assert_ne!(h.anchor.caps, 0);
                    let bits = observed[0].0;
                    if step == 0 {
                        image = Some(pair.each_ref().map(OsdiArena::snapshot_states));
                    }
                    if matches!(step, 0 | 6 | 8) {
                        assert_eq!(bits, RET_TABLE | RET_JAC_RESIDENT);
                    }
                    if matches!(step, 2 | 3 | 4 | 7 | 9 | 11) {
                        assert_ne!(bits & RET_TAYLOR, 0);
                    }
                    if matches!(stamp, MappedStamp::Residual) {
                        assert_eq!(bits & (RET_ANCHOR_HIT | RET_UNCHANGED_JAC), 0);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn mx_borrowed_bits_follow_indexed_hits_and_binding_failures() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let template = mx_arena(dir)?.instance_template();
    let mut arenas = (0..3)
        .map(|_| template.instance()?.setup(300.15, &[0, 1, 2, 3], 4))
        .collect::<Result<Vec<_>>>()?;
    let rows = [0, 1, 2, 3, 4, 5, 6];
    let moved = [0, 7, 2, 3, 4, 5, 6];
    let miss = [0, 8, 2, 3, 4, 5, 6];
    let x = [
        0.5, 0.75, -0., -0.125, -0.125, -0.125, -0.125, 0.7500001, 0.98,
    ];
    for pass in 0..3 {
        let previous = arenas[2].snapshot();
        let mut stamps = Vec::new();
        let result = OsdiArena::eval_batch_with_bits(
            [3, 8, 11].into_iter().zip(&mut arenas),
            &x,
            |i| match (pass, i) {
                (1, 3) => &moved,
                (1, 8) => &miss,
                (2, 8) => &rows[..6],
                _ => &rows,
            },
            0.,
            ANALYSIS_TRAN | EVAL_BYPASS_MX,
            1e-12,
            MappedStamp::Newton,
            |i, out, bits| stamps.push((i, out, bits)),
        );
        assert_eq!(result.is_err(), pass == 2);
        let bits = stamps
            .into_iter()
            .map(|(i, out, bits)| {
                assert_eq!(out.jr.len(), 62);
                assert_eq!(out.jq.len(), 62);
                (i, bits)
            })
            .collect::<Vec<_>>();
        for (&i, a) in [3, 8, 11].iter().zip(&arenas).take(bits.len()) {
            assert!(bits.contains(&(i, a.last_eval_bits())));
        }
        if pass == 1 && OsdiArena::batch_policy() != BatchPolicy::Scalar {
            let exact = RET_ANCHOR_HIT | RET_UNCHANGED_JAC | RET_JAC_RESIDENT;
            assert_eq!(
                bits,
                [
                    (3, exact | RET_TAYLOR),
                    (8, RET_TABLE | RET_JAC_RESIDENT),
                    (11, exact | RET_DORMANT_EXACT)
                ]
            );
        }
        if pass == 2 {
            assert_eq!(bits.len(), 1);
            assert_eq!(arenas[2].epoch, previous.epoch());
            assert_eq!(arenas[2].state_values(), previous.state_values());
        }
    }
    Ok(())
}

#[test]
fn mx_exact_replay_uses_the_displaced_publication_and_retains_the_anchor() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arena = mx_arena(dir)?;
    let newton = MappedStamp::Newton.into();
    let mut x = [0.5, 0.75, -0., -0.125, -0.125, -0.125, -0.125];
    let (_, jac) = probe(&mut arena, &x, newton, 0)?;
    x[1] += 2e-6;
    let moved = probe(&mut arena, &x, newton, ENABLE_LIM)?;
    assert_eq!(moved.1, jac);
    assert_ne!(arena.last_eval_bits() & RET_TAYLOR, 0);
    let image = arena.snapshot();
    let state = image
        .state_values()
        .iter()
        .map(|x| x.to_bits())
        .collect::<Vec<_>>();

    // Neither a Taylor calculation nor a no-op publication can pass this.
    let Transient::BerkeleyBatch { hot: Some(h), .. } = &mut arena.transient else {
        panic!()
    };
    let jr = std::mem::replace(&mut h.anchor.jr, [f64::NAN; 45]);
    for target in arena.model().layout.residual {
        arena.buffer_mut(target).fill(f64::NAN);
    }
    arena
        .buffer_mut(arena.model().layout.state[(!arena.current) as usize])
        .fill(f64::NAN);
    assert_eq!(probe(&mut arena, &x, newton, ENABLE_LIM)?, moved);
    assert_eq!(
        arena.last_eval_bits(),
        RET_DORMANT_EXACT | RET_ANCHOR_HIT | RET_UNCHANGED_JAC | RET_JAC_RESIDENT
    );
    assert_eq!(arena.epoch, image.epoch() + 1);
    assert!(arena.state_values().iter().map(|x| x.to_bits()).eq(state));
    assert_eq!(
        probe(&mut arena, &x, MappedStamp::FastResidual, ENABLE_LIM)?.0,
        moved.0
    );
    assert_eq!(arena.last_eval_bits(), RET_DORMANT_EXACT | RET_JAC_RESIDENT);
    let Transient::BerkeleyBatch { hot: Some(h), .. } = &mut arena.transient else {
        panic!()
    };
    h.anchor.jr = jr;
    assert_eq!(h.anchor.v[1], 0.75);

    // Both the signed-zero pin and limiter history are part of the key.
    x[2] = 0.;
    probe(&mut arena, &x, newton, ENABLE_LIM)?;
    assert_eq!(arena.last_eval_bits() & RET_DORMANT_EXACT, 0);
    let slot = arena.model().layout.state[arena.current as usize];
    arena.buffer_mut(slot)[9] = -0.;
    probe(&mut arena, &x, newton, ENABLE_LIM)?;
    assert_eq!(arena.last_eval_bits() & RET_DORMANT_EXACT, 0);
    x[1] = 0.75 + 101e-6;
    probe(&mut arena, &x, newton, ENABLE_LIM)?;
    assert_eq!(arena.last_eval_bits(), RET_TABLE | RET_JAC_RESIDENT);
    Ok(())
}

#[test]
fn mx_replay_survives_an_uncommitted_additive_residual_lane() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arena = mx_arena(dir)?;
    let mut x = [0.5, 0.75, 0., -0.125, -0.125, -0.125, -0.125];
    probe(&mut arena, &x, MappedStamp::Newton.into(), 0)?;
    x[1] = 0.88;
    let residual = probe(&mut arena, &x, MappedStamp::FastResidual, 0)?;
    assert_eq!(arena.last_eval_bits(), RET_TABLE);

    // An earlier failed lane can leave this arena staged but unexecuted.
    // Repeated staging must not replace the committed F/Q with zeros.
    for _ in 0..2 {
        arena.prepare_lane(EvalMode::Residuals, false);
    }
    assert_eq!(
        probe(&mut arena, &x, MappedStamp::FastResidual, 0)?,
        residual
    );
    assert_eq!(arena.last_eval_bits(), RET_DORMANT_EXACT);
    Ok(())
}

#[test]
fn mx_direct_table_residual_replays_without_replacing_newton() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arena = mx_arena(dir)?;
    let newton = MappedStamp::Newton.into();
    let mut x = [0.5, 0.75, 0., -0.125, -0.125, -0.125, -0.125];
    let anchor = probe(&mut arena, &x, newton, 0)?;
    for gate in [0.88, 1.97] {
        x[1] = gate;
        let res = probe(&mut arena, &x, MappedStamp::FastResidual, 0)?;
        assert_eq!(arena.last_eval_bits(), RET_TABLE);
        assert_eq!(probe(&mut arena, &x, MappedStamp::FastResidual, 0)?, res);
        assert_eq!(arena.last_eval_bits(), RET_DORMANT_EXACT);
        x[1] = 0.75;
        assert_eq!(probe(&mut arena, &x, newton, 0)?, anchor);
        assert_eq!(
            arena.last_eval_bits(),
            RET_ANCHOR_HIT | RET_UNCHANGED_JAC | RET_JAC_RESIDENT
        );
    }
    x[1] = 0.88;
    probe(&mut arena, &x, MappedStamp::FastResidual, 0)?;
    probe(&mut arena, &x, newton, 0)?;
    assert_eq!(arena.last_eval_bits(), RET_TABLE | RET_JAC_RESIDENT);
    Ok(())
}

#[test]
fn mx_dormant_budget_and_age_wake_in_a_fresh_process() -> Result<()> {
    // Exercise the once-per-process setting without mutating the environment
    // shared by other test threads. Reuse the digest-checked test adapter.
    if std::env::var_os("ZAMS_TEST_MX_CHILD").is_none() {
        let Some(dir) = fixtures() else { return Ok(()) };
        for uv in ["0", "1", "5", "10"] {
            let result = Command::new(std::env::current_exe().unwrap())
                .current_dir(dir)
                .env("ZAMS_TEST_MX_CHILD", "1")
                .env("ZAMS_MX_DORMANT_UV", uv)
                .args([
                    "--exact",
                    "arena::bsim4_tests::mx_dormant_budget_and_age_wake_in_a_fresh_process",
                ])
                .output()
                .unwrap();
            assert!(result.status.success(), "{result:?}");
            assert!(String::from_utf8_lossy(&result.stdout).contains("1 passed"));
        }
        return Ok(());
    }
    let mut arena = mx_arena(&std::env::current_dir().unwrap())?;
    let newton = MappedStamp::Newton.into();
    let mut x = [0.5, 1.0, 0., -0.125, -0.125, -0.125, -0.125];
    let anchor = probe(&mut arena, &x, newton, 0)?;
    x[1] = 1.0_f64.next_up();
    let tiny = probe(&mut arena, &x, newton, 0)?;
    if std::env::var("ZAMS_MX_DORMANT_UV").unwrap() == "0" {
        assert_ne!(arena.last_eval_bits() & RET_TAYLOR, 0);
        return Ok(());
    }
    assert_eq!(tiny, anchor);
    assert_ne!(arena.last_eval_bits() & RET_DORMANT_EXACT, 0);
    assert_eq!(arena.state_values()[2].to_bits(), x[1].to_bits());
    for _ in 1..8 {
        x[1] = x[1].next_up();
        assert_eq!(probe(&mut arena, &x, newton, 0)?, anchor);
        assert_ne!(arena.last_eval_bits() & RET_DORMANT_EXACT, 0);
    }
    probe(&mut arena, &x, newton, 0)?;
    assert_ne!(arena.last_eval_bits() & RET_TAYLOR, 0);
    // Below the voltage threshold, the large body conductances alone
    // exceed the current budget. Larger motion must also wake.
    for step in [1e-6, 9e-6] {
        x[1] = 1. + step;
        let active = probe(&mut arena, &x, newton, 0)?;
        assert_ne!(active.0, anchor.0);
        assert_eq!(active.1, anchor.1);
        assert_ne!(arena.last_eval_bits() & RET_TAYLOR, 0);
    }
    x[1] = 1. + 101e-6;
    probe(&mut arena, &x, newton, 0)?;
    assert_eq!(arena.last_eval_bits(), RET_TABLE | RET_JAC_RESIDENT);
    Ok(())
}
