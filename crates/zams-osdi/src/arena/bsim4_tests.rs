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
        .arg("--ab")
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
}

#[test]
fn configured_cards_keep_independent_bypass_budgets() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let lib = mx_library(dir)?;
    let setup = |radius, reltol, abstol| {
        let mut card = lib.instance("bsim4_ecl")?;
        card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
        card.set_bypass_options(radius, true)?;
        card.set_newton_tolerances(reltol, abstol, 1e-6)?;
        card.setup(300.15, &[0, 1, 2, 3], 4)
    };
    // Keep every model live and probe after the last setter call.
    let mut cards = [
        setup(40., 2e-4, 1e-12)?,
        setup(80., 2e-4, 1e-12)?,
        setup(40., 4e-4, 1e-12)?,
        setup(40., 2e-4, 2e-12)?,
        setup(40., 4e-4, 2e-12)?,
    ];
    let mut budgets = Vec::new();
    for (a, radius) in cards.iter_mut().zip([40., 80., 40., 40., 40.]) {
        probe(
            a,
            &[0.5, 1., 0., -0.125, -0.125, -0.125, -0.125],
            MappedStamp::Newton.into(),
            0,
        )?;
        let Transient::BerkeleyBatch { hot: Some(hot), .. } = &a.transient else {
            panic!("missing Berkeley hot reference")
        };
        assert_eq!(hot.anchor.radius, radius / 1e6);
        budgets.push(hot.anchor.budget);
    }
    // ngspice 47 b4ld.c current convergence uses reltol * |I| + abstol.
    // Scaling both terms by a power of two scales the reserve exactly.
    assert_eq!(budgets[0], budgets[1]);
    assert!(budgets[2] > budgets[0] && budgets[3] > budgets[0]);
    assert_eq!(budgets[4], 2. * budgets[0]);
    Ok(())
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

// Exercise the complete V1 callback with the Rust hot extension disabled.
fn native_mx_library(dir: &std::path::Path) -> Result<Arc<OsdiLibrary>> {
    let copy = crate::mock::build_dir();
    std::fs::copy(dir.join("bsim4_ecl.osdi"), copy.join("bsim4_ecl.osdi")).unwrap();
    let mut native = Arc::into_inner(mx_library(&copy)?).unwrap();
    native.mx_hot = false;
    Ok(Arc::new(native))
}

fn mx_access_arena(lib: &Arc<OsdiLibrary>, layout: u8, polarity: i32) -> Result<OsdiArena> {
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
}

#[test]
fn shared_channel_keeps_individual_access_currents_and_limiter_states() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let lib = mx_library(dir)?;
    let bindings: [[u32; 9]; 16] =
        std::array::from_fn(|i| std::array::from_fn(|j| (i * 9 + j) as u32));
    let run = |policy| -> Result<_> {
        let mut devices = (0..16)
            .map(|_| mx_access_arena(&lib, 3, 1))
            .collect::<Result<Vec<_>>>()?;
        let mut trace = Vec::new();
        // Distinct external drain drops prevent whole-stamp replay. Leave
        // one shared channel at the end of a full four- or eight-wide pack.
        for (unique, gate, flags, stamp) in [
            (0, 0.9, ANALYSIS_DC | ANALYSIS_STATIC, MappedStamp::Newton),
            (4, 1.1, ANALYSIS_TRAN, MappedStamp::Transient(1e9)),
            (8, 1.1, ANALYSIS_TRAN, MappedStamp::Residual),
            (0, -0.5, ANALYSIS_TRAN, MappedStamp::Newton),
            (0, 5., ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Newton),
        ] {
            let mut x = Vec::new();
            for i in 0..16 {
                let d = 0.8 + i as f64 * 0.01;
                let g = gate + i.min(unique) as f64 * 0.02;
                // Change only one junction at a time at the negative gate bias.
                let sb = if gate < 0. && i == 1 { -0.03 } else { -0.12 };
                let db = if gate < 0. && i == 3 { -0.04 } else { -0.11 };
                x.extend([d, g, 0., -0.07, 0.75, 0., -0.1, sb, db]);
            }
            OsdiArena::eval_batch_impl(
                devices.iter_mut().enumerate(),
                &x,
                |i| Ok(&bindings[i]),
                1e-9,
                flags,
                1e-12,
                stamp,
                policy,
                |_, out| {
                    assert_eq!(out.limited, flags & ENABLE_LIM != 0);
                    trace.extend(crate::mock::fingerprint(out));
                },
            )?;
            for a in &devices {
                trace.extend(a.state_slice().iter().map(|x| x.to_bits()));
            }
        }
        Ok(trace)
    };
    assert_eq!(run(BatchPolicy::Berkeley)?, run(BatchPolicy::Scalar)?);
    Ok(())
}

fn check_mx_taylor_batch(stamp: BatchStamp, limiting: u32) -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let setup = |lib: Arc<OsdiLibrary>| {
        (0..OsdiArena::BATCH_WIDTH + 4)
            .map(|i| mx_access_arena(&lib, (i % 4) as u8, 1))
            .collect::<Result<Vec<_>>>()
    };
    let mut hot = setup(mx_library(dir)?)?;
    let mut native = setup(native_mx_library(dir)?)?;
    let mut bindings = Vec::new();
    for a in &hot {
        let mut rows = vec![0; a.active_nodes()];
        for (&row, index) in a
            .scatter
            .node_mapping
            .iter()
            .zip([0, 1, 2, 3, 0, 2, 1, 1, 3, 4, 5])
        {
            rows[row as usize] = index;
        }
        bindings.push(rows);
    }
    // First warm every layout, then run an all-hit call. Finally force
    // one native miss between direct and speculative hits in a full run.
    for step in 0..3 {
        let request = if step == 0 {
            MappedStamp::Newton.into()
        } else {
            stamp
        };
        if step == 2 {
            bindings[4][1] = 6;
        }
        let x = [
            0.413,
            0.73 + f64::from(step) * 1e-7,
            -0.,
            -0.12,
            -0.13,
            -0.14,
            0.93,
        ];
        let run = |arenas: &mut [OsdiArena]| -> Result<_> {
            let mut observed = Vec::new();
            OsdiArena::eval_batch_bits_impl(
                arenas.iter_mut().enumerate(),
                &x,
                |i| Ok(&bindings[i]),
                0.,
                ANALYSIS_TRAN | EVAL_BYPASS_MX | if step == 0 { 0 } else { limiting },
                1e-12,
                request,
                BatchPolicy::Berkeley,
                |i, out, bits| {
                    assert_eq!(i, observed.len());
                    if step != 0 && !(step == 2 && i == 4) {
                        let jac = matches!(stamp.0, MappedStamp::Newton);
                        let extra = if jac {
                            RET_ANCHOR_HIT | RET_UNCHANGED_JAC
                        } else {
                            0
                        };
                        assert_eq!(bits, RET_TAYLOR | RET_JAC_RESIDENT | extra);
                        assert_eq!((out.jr.is_empty(), out.jq.is_empty()), (!jac, !jac));
                    } else {
                        assert_eq!(bits & RET_TAYLOR, 0);
                    }
                    observed.push((bits, crate::mock::fingerprint(out)));
                },
            )?;
            assert_eq!(observed.len(), arenas.len());
            for ((bits, data), a) in observed.iter_mut().zip(arenas) {
                assert_eq!(*bits, a.last_eval_bits());
                data.extend(
                    a.state_slice()
                        .iter()
                        .chain(a.storage.values(a.prev_solve()))
                        .map(|v| v.to_bits()),
                );
                data.extend(a.take_bsim4_hits());
            }
            Ok(observed)
        };
        assert_eq!(run(&mut hot)?, run(&mut native)?, "step {step}");
        if step == 0 {
            for (i, a) in hot.iter().enumerate() {
                assert_eq!(a.mx_hot_affine_anchor().unwrap().layout, (i % 4) as u8);
            }
        }
    }
    Ok(())
}

#[test]
fn mx_residual_taylor_matches_native_zero_ulp_all_layouts() -> Result<()> {
    check_mx_taylor_batch(MappedStamp::FastResidual, ENABLE_LIM)
}

#[test]
fn mx_resident_newton_taylor_matches_native_zero_ulp_all_layouts() -> Result<()> {
    check_mx_taylor_batch(MappedStamp::Newton.into(), 0)
}

#[test]
fn mx_abandoned_taylor_preserves_replay_and_resident_slots() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut a = mx_arena(dir)?;
    let newton = MappedStamp::Newton.into();
    let mut x = [0.413, 0.73, -0., -0.12, -0.12, -0.13, -0.14];
    let (original, _) = probe(&mut a, &x, newton, 0)?;
    let saved = a.snapshot_states();
    // Slot zero is inactive in layout 0. A clear or reload of either
    // resident matrix would replace the marker with positive zero.
    assert_eq!(a.mx_hot_affine_anchor().unwrap().layout, 0);
    for target in a.model().layout.jac {
        a.storage.values_mut(target)[0] = -0.;
    }
    // Stage behind a native lane and abandon the tail as on callback error.
    let mut moved = x;
    moved[1] += 1e-7;
    a.prepare_local(&moved)?;
    a.clear_input_suffix();
    assert!(matches!(
        a.mx_predict(EvalMode::Residuals, ANALYSIS_TRAN, 1e-12, true),
        Ok(mx_hot::Prediction::StagedTaylor)
    ));
    assert!(same_state(a.state_slice(), saved.state_values()));
    assert_eq!(probe(&mut a, &x, newton, 0)?.0, original);
    assert_ne!(a.last_eval_bits() & RET_DORMANT_EXACT, 0);

    for stamp in [MappedStamp::FastResidual, newton] {
        x[1] += 1e-7;
        probe(&mut a, &x, stamp, 0)?;
        assert_ne!(a.last_eval_bits() & RET_TAYLOR, 0);
        for target in a.model().layout.jac {
            assert_eq!(a.storage.values(target)[0].to_bits(), (-0_f64).to_bits());
        }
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
    let native = native_mx_library(dir)?;
    let newton = MappedStamp::Newton;
    let res = MappedStamp::Residual;
    for layout in 0..4 {
        for polarity in [-1, 1] {
            let mut pair = [
                mx_access_arena(&hot, layout, polarity)?,
                mx_access_arena(&native, layout, polarity)?,
            ];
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
        if pass == 1 && arenas[0].config().batch != BatchPolicy::Scalar {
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
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arena = mx_arena(dir)?;
    let newton = MappedStamp::Newton.into();
    let mut x = [0.5, 1.0, 0., -0.125, -0.125, -0.125, -0.125];
    let anchor = probe(&mut arena, &x, newton, 0)?;
    x[1] = 1.0_f64.next_up();
    // Even a one-ULP change must update the Taylor residual. Exact
    // replays are valid only while the bias remains bit-identical.
    for _ in 0..9 {
        probe(&mut arena, &x, newton, 0)?;
        assert_ne!(arena.last_eval_bits() & RET_TAYLOR, 0);
        assert_eq!(arena.state_values()[2].to_bits(), x[1].to_bits());
        x[1] = x[1].next_up();
    }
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

#[test]
fn mx_hot_affine_anchor_tracks_reference_across_branches() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut a = mx_arena(dir)?;
    let mut x = [0.5, 0.75, -0., -0.125, -0.125, -0.125, -0.125];
    let newton = MappedStamp::Newton.into();
    assert!(a.mx_hot_affine_anchor().is_none());
    probe(&mut a, &x, MappedStamp::FastResidual, 0)?;
    assert!(a.mx_hot_affine_anchor().is_none());
    let base = probe(&mut a, &x, newton, 0)?;
    let key = a.mx_hot_affine_anchor().unwrap();
    assert_eq!(
        key.external.map(f64::to_bits),
        [0.5, 0.75, -0., -0.125].map(f64::to_bits)
    );
    assert_eq!(key.layout, 0);
    assert!(key.radius >= 6e-6);
    assert_eq!(key.gmin, 1e-12);
    assert_eq!(key.generation, a.epoch);

    // A real affine displacement updates charge and preserves the tangent.
    x[1] += 6e-6;
    assert!(a.mx_hot_affine_hit(key.generation, &x, key.gmin, true));
    assert!(!a.mx_hot_affine_hit(key.generation, &x, 1e-8, true));
    assert!(!a.mx_hot_affine_hit(key.generation, &x[..4], key.gmin, true));
    let mut internal = x;
    internal[4] += 2. * key.radius;
    assert!(!a.mx_hot_affine_hit(key.generation, &internal, key.gmin, false));
    assert_eq!(a.epoch, key.generation);
    let moved = probe(&mut a, &x, newton, ENABLE_LIM)?;
    assert_ne!(&base.0[7..], &moved.0[7..]);
    assert_eq!(base.1, moved.1);
    assert_eq!(a.mx_hot_affine_anchor(), Some(key));
    let image = a.snapshot_states();
    let bank = a.capture_bypass().unwrap();
    a.reset_bypass();
    assert!(a.mx_hot_affine_anchor().is_none());
    assert!(!a.mx_hot_affine_hit(key.generation, &x, key.gmin, false));
    a.restore_bypass(Some(&bank));
    assert_eq!(a.mx_hot_affine_anchor(), Some(key));

    x[1] = 0.9;
    probe(&mut a, &x, MappedStamp::FastResidual, 0)?;
    assert!(a.mx_hot_affine_anchor().is_none());
    probe(&mut a, &x, newton, 0)?;
    let refreshed = a.mx_hot_affine_anchor().unwrap();
    assert_ne!(key.generation, refreshed.generation);
    assert!(!a.mx_hot_affine_hit(key.generation, &x, key.gmin, false));
    // Mismatched limiter history cannot authenticate the saved publication.
    a.restore_bypass(Some(&bank));
    assert!(a.mx_hot_affine_anchor().is_none());
    a.restore(&image)?;
    a.restore_bypass(Some(&bank));
    assert_eq!(a.mx_hot_affine_anchor(), Some(key));
    probe(&mut a, &x, newton, 0)?;
    assert!(a.mx_hot_affine_anchor().unwrap().generation > refreshed.generation);

    x[1] = 6.;
    OsdiArena::eval_batch_impl(
        std::iter::once((0, &mut a)),
        &x,
        |_| Ok(&[0, 1, 2, 3, 4, 5, 6]),
        0.,
        ANALYSIS_TRAN | EVAL_BYPASS_MX | ENABLE_LIM,
        key.gmin,
        MappedStamp::Residual,
        BatchPolicy::Berkeley,
        |_, out| assert!(out.limited),
    )?;
    assert!(a.mx_hot_affine_anchor().is_none());
    Ok(())
}

#[test]
fn mx_limiter_dirty_tracks_bits_and_independent_snapshots() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut a = mx_arena(dir)?;
    let mut x = [0.5, 0.75, 0., -0.125, -0.125, -0.125, -0.125];
    let newton = MappedStamp::Newton.into();
    probe(&mut a, &x, newton, 0)?;
    let mut saved = a.snapshot_states();
    let epoch = saved.epoch();
    let state_epoch = saved.state_epoch();
    let active = a.current;
    probe(&mut a, &x, newton, 0)?;
    assert_ne!(a.last_eval_bits() & RET_DORMANT_EXACT, 0);
    assert_eq!(a.current, active);
    assert!(!a.limiter_dirty(&saved));
    a.snapshot_states_into(&mut saved);
    assert!(saved.epoch() > epoch);
    assert_eq!(saved.state_epoch(), state_epoch);

    x[1] += 4e-6;
    probe(&mut a, &x, newton, 0)?;
    assert_ne!(a.last_eval_bits() & RET_TAYLOR, 0);
    assert!(a.limiter_dirty(&saved));
    let moved = a.snapshot_states();
    a.restore(&saved)?;
    assert!(!a.limiter_dirty(&saved));
    assert!(a.limiter_dirty(&moved));
    assert!(same_state(a.state_slice(), saved.state_values()));

    // Direct history replacement need not issue an evaluation epoch.
    // The only difference in these two images is one signed zero.
    assert_eq!(a.state_slice()[9].to_bits(), 0);
    let slot = a.model().layout.state[a.current as usize];
    a.buffer_mut(slot)[9] = -0.;
    assert!(a.limiter_dirty(&saved));
    let negative = a.snapshot_states();
    assert_eq!(negative.epoch(), saved.epoch());
    a.restore(&saved)?;
    assert_eq!(a.state_slice()[9].to_bits(), 0);
    a.restore(&negative)?;
    assert_eq!(a.state_slice()[9].to_bits(), (-0_f64).to_bits());
    let positive = saved.clone();
    a.snapshot_states_into(&mut saved);
    assert!(same_state(saved.state_values(), negative.state_values()));
    assert!(a.limiter_dirty(&positive));
    a.restore(&positive)?;
    assert_eq!(a.state_slice()[9].to_bits(), 0);
    a.restore(&moved)?;
    assert!(same_state(a.state_slice(), moved.state_values()));
    a.restore(&saved)?;
    assert!(same_state(a.state_slice(), negative.state_values()));
    Ok(())
}

#[test]
fn mx_limiter_mask_distinguishes_replay_and_signed_zero_in_one_chunk() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let mut arenas = [mx_arena(dir)?, mx_arena(dir)?, mx_arena(dir)?];
    let load = |arenas: &mut [OsdiArena], gate, sb| {
        let rows = [
            [0, 1, 2, 3, 3, 2, 3],
            [0, 4, 2, 3, 3, 2, 3],
            [0, 1, 2, 3, 3, 5, 3],
        ];
        OsdiArena::eval_batch_impl(
            arenas.iter_mut().enumerate(),
            &[0.5, 0.75, 0., -0.125, gate, sb],
            |i| Ok(&rows[i]),
            0.,
            ANALYSIS_TRAN | EVAL_BYPASS_MX,
            1e-12,
            MappedStamp::Newton,
            BatchPolicy::Berkeley,
            |_, out| assert!(!out.limited),
        )
    };
    load(&mut arenas, 0.75, 0.)?;
    let saved = arenas.each_ref().map(OsdiArena::snapshot_states);
    load(&mut arenas, 0.750004, -0.)?;
    assert_eq!(arenas[2].state_slice()[6].to_bits(), (-0_f64).to_bits());
    assert_eq!(arenas[2].state_slice(), saved[2].state_values());
    assert_eq!(
        OsdiArena::limiter_dirty_mask(arenas.iter().zip(&saved)),
        0b110
    );
    for (a, image) in arenas.iter_mut().zip(&saved) {
        a.restore(image)?;
    }
    assert_eq!(arenas[2].state_slice()[6].to_bits(), 0);
    assert_eq!(OsdiArena::limiter_dirty_mask(arenas.iter().zip(&saved)), 0);
    Ok(())
}

fn residual_trace(lanes: &mut [OsdiArena], start: usize) -> Result<Vec<Vec<u64>>> {
    let count = lanes.len();
    let mut trace = vec![Vec::new(); count];
    let rows: Vec<_> = (0..count)
        .map(|i| [0, 1, 2, 3, 4, 5, 6].map(|j| 7 * i as u32 + j))
        .collect();
    for pass in 0..17 {
        let x: Vec<_> = (start..start + count)
            .flat_map(|i| {
                let d = ((i + pass) % 17) as f64 / 8. - 1.;
                [d, 0.9 + d * 0.35, -0., -0.1, -0.09, -0.1, -0.12]
            })
            .collect();
        let mut emitted = 0;
        OsdiArena::eval_mapped_batch(
            lanes,
            &x,
            rows.iter().map(|r| r.as_slice()),
            0.,
            ANALYSIS_TRAN | if pass % 2 == 0 { ENABLE_LIM } else { 0 },
            1e-12,
            MappedStamp::Residual,
            |out| {
                assert!(out.jr.is_empty() && out.jq.is_empty());
                trace[emitted].extend(crate::mock::fingerprint(out));
                emitted += 1;
            },
        )?;
        assert_eq!(emitted, count);
        for (sample, lane) in trace.iter_mut().zip(&*lanes) {
            sample.extend(lane.state_slice().iter().map(|v| v.to_bits()));
        }
    }
    Ok(trace)
}

#[test]
fn berkeley_and_scalar_residuals_match_bits_across_batch_and_worker_boundaries() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let lib = mx_library(dir)?;
    let run = |config, count: usize, workers: usize| -> Result<_> {
        let mut slab = InstanceSlab::new_with_config(&lib, "bsim4_ecl", count, config)?;
        let mut arenas = (0..count)
            .map(|_| {
                let mut card = slab.take(None)?;
                card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
                card.setup(300.15, &[0, 1, 2, 3], 4)
            })
            .collect::<Result<Vec<_>>>()?;
        std::thread::scope(|scope| {
            let mut jobs = Vec::new();
            let mut rest = arenas.as_mut_slice();
            for worker in 0..workers {
                let start = worker * count / workers;
                let len = (worker + 1) * count / workers - start;
                let (lanes, tail) = rest.split_at_mut(len);
                rest = tail;
                jobs.push(scope.spawn(move || residual_trace(lanes, start)));
            }
            let mut trace = Vec::with_capacity(count);
            for job in jobs {
                trace.extend(job.join().unwrap()?);
            }
            Ok(trace)
        })
    };
    assert_eq!(OsdiArenaConfig::default(), OsdiArenaConfig::auto(false));
    let t = OsdiArena::BATCH_WIDTH;
    for count in [1, t - 1, t, t + 1] {
        let ordinary = run(OsdiArenaConfig::auto(false), count, 1)?;
        let fast = run(OsdiArenaConfig::auto(true), count, 1)?;
        // Direct currents differ in rounding on this sweep. Ignoring the
        // switch would otherwise let every equality below pass.
        assert_ne!(ordinary, fast);
        for workers in [1, 4, 8] {
            for batch in [BatchPolicy::Berkeley, BatchPolicy::Scalar] {
                for (fast_residual, expected) in [(false, &ordinary), (true, &fast)] {
                    let config = OsdiArenaConfig {
                        batch,
                        fast_residual,
                    };
                    let actual = run(config, count, workers)?;
                    assert_eq!(actual.len(), count);
                    for (i, (a, b)) in actual.iter().zip(expected).enumerate() {
                        assert_eq!(
                            a, b,
                            "{config:?}, {count} lanes, {workers} workers, lane {i}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn mixed_berkeley_residual_modes_keep_their_own_rounding() -> Result<()> {
    let Some(dir) = fixtures() else { return Ok(()) };
    let lib = mx_library(dir)?;
    let make = |fast| {
        let mut card = lib.instance_with_config("bsim4_ecl", OsdiArenaConfig::auto(fast))?;
        card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
        card.setup(300.15, &[0, 1, 2, 3], 4)
    };
    let mut lanes = [make(false)?, make(true)?];
    let mut mixed = [make(false)?, make(true)?];
    let [a, b] = &mut lanes;
    let (ordinary, fast) = std::thread::scope(|scope| {
        let job = scope.spawn(|| residual_trace(std::slice::from_mut(a), 0));
        let fast = residual_trace(std::slice::from_mut(b), 1);
        (job.join().unwrap(), fast)
    });
    let expected = [ordinary?.remove(0), fast?.remove(0)];
    assert_eq!(residual_trace(&mut mixed, 0)?, expected);
    Ok(())
}
