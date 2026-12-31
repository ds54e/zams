use super::*;
use std::sync::OnceLock;

use crate::mock::{self, fingerprint};

fn devices() -> &'static [Arc<OsdiLibrary>; 2] {
    static LIBS: OnceLock<[Arc<OsdiLibrary>; 2]> = OnceLock::new();
    LIBS.get_or_init(|| {
        let dir = mock::build_dir();
        ["diode", "mos4"].map(|name| {
            mock::compile(
                &dir,
                &format!("mock_{name}.c"),
                name,
                &["-DBATCH_PROBE"],
                true,
            );
            // SAFETY: these audited fixtures have only scalar state and
            // descriptor-declared Jacobian pointer slots.
            unsafe { OsdiLibrary::load(dir.join(format!("{name}.osdi"))) }.unwrap()
        })
    })
}

// Check both public batch allocation paths using the actual loader addresses.
fn assert_packed_stamps(arenas: &[OsdiArena]) {
    let mut next = arenas[0].storage.ptr::<u8>(0).addr()
        + arenas
            .iter()
            .map(|a| a.model().layout.native_stride)
            .sum::<usize>();
    for a in arenas {
        let l = &a.model().layout;
        assert!(Arc::ptr_eq(&arenas[0].storage.memory, &a.storage.memory));
        assert!(a.storage.ptr::<CacheLine>(0).is_aligned());
        assert_eq!(a.storage.values(l.residual[0]).as_ptr().addr(), next);
        next += l.stamp_stride;
    }
}

#[test]
fn mixed_batch_matches_scalar_bits_and_replays_independent_snapshots() {
    let [diode, mos] = devices();
    let setup = |mut b: InstanceBuilder| {
        if b.num_terminals() == 4 {
            b.set_real_param(ParamScope::Instance, "rd", 5.).unwrap();
            b.set_int_param(ParamScope::Instance, "stateful_mode", 1)
                .unwrap();
            b.setup(300., &[0, 1, GROUND, GROUND], 2).unwrap()
        } else {
            b.setup(300., &[0, 1], 2).unwrap()
        }
    };
    let mut scalar = [
        setup(diode.instance("diode").unwrap()),
        setup(mos.instance("mos4").unwrap()),
        setup(diode.instance("diode").unwrap()),
    ];
    let templates = scalar.each_ref().map(OsdiArena::instance_template);
    let mut batch: Vec<_> = InstanceTemplate::builders(templates.iter())
        .unwrap()
        .map(setup)
        .collect();
    assert_packed_stamps(&batch);
    let initial: [&[f64]; 3] = [&[0.1, -0.], &[0.9, 0.7, 0.85], &[0.42, 0.03]];
    let trial: [&[f64]; 3] = [&[1.2, -0.], &[0.8, 4., 0.75], &[0.95, 0.05]];
    let flags = ANALYSIS_TRAN | ENABLE_LIM;
    for (i, a) in batch.iter_mut().enumerate() {
        let prime = |a: &mut OsdiArena| {
            fingerprint(
                a.eval_residuals_with_gmin(initial[i], 0., flags, 1e-12)
                    .unwrap(),
            )
        };
        assert_eq!(prime(a), prime(&mut scalar[i]));
    }
    let start: Vec<_> = batch.iter().map(OsdiArena::snapshot).collect();
    assert!(batch[0].restore(&start[2]).is_err());

    let run = |arenas: &mut [OsdiArena]| {
        // Keep all outputs borrowed until the last native loader has run.
        let outputs: Vec<_> = arenas
            .iter_mut()
            .zip(trial)
            .map(|(a, v)| a.eval(v, 1e-9, flags).unwrap())
            .collect();
        assert!(outputs[0].limited && outputs[2].limited);
        outputs.into_iter().map(fingerprint).collect::<Vec<_>>()
    };
    let expected = run(&mut scalar);
    assert_ne!(expected[0], expected[2]);
    assert_eq!(run(&mut batch), expected);

    // Restore in reverse order after both the native history and the
    // committed solve/state buffers changed. Rebind each device's own slots.
    for (a, image) in batch.iter_mut().zip(&start).rev() {
        a.restore(image).unwrap();
        assert_eq!(a.snapshot().epoch(), image.epoch());
    }
    assert_eq!(run(&mut batch), expected);
    for (a, reference) in batch.iter().zip(&scalar) {
        let state_bits = |a: &OsdiArena| {
            let s = a.snapshot();
            s.state_values()
                .iter()
                .chain(s.prev_solve())
                .map(|v| v.to_bits())
                .collect::<Vec<_>>()
        };
        assert_eq!(state_bits(a), state_bits(reference));
    }
}

#[test]
fn mapped_batch_clears_additive_stamps_between_modes() {
    let [diode, _] = devices();
    let mut arenas: Vec<_> = diode
        .instances(&["diode"; 3])
        .unwrap()
        .into_iter()
        .map(|b| b.setup(300., &[1, 0], 2).unwrap())
        .collect();
    // Independent zero-bias derivatives from mock_diode.c.
    let g = 1e-12 / 0.026;
    let c = 0.01 + 0.001 * g;
    let matrix = |v: f64| [v, -v, -v, v].map(f64::to_bits);
    for a in &mut arenas {
        let out = a.eval(&[1.2, 0.], 0., ANALYSIS_TRAN | ENABLE_LIM).unwrap();
        assert!(out.limited && out.lim_rhs_react[0] != 0.);
    }
    for flags in [ANALYSIS_TRAN, ANALYSIS_DC | ANALYSIS_STATIC, ANALYSIS_TRAN] {
        for a in &mut arenas {
            let out = a
                .eval_mapped_stamp(&[0., -0.], &[1, 0], 1e-9, flags, 1e-12, MappedStamp::Newton)
                .unwrap();
            for slice in [out.f, out.q, out.lim_rhs_resist, out.lim_rhs_react] {
                assert_eq!(slice.len(), 2);
                assert!(slice.iter().all(|v| v.to_bits() == 0));
            }
            assert!(out.jr.iter().map(|v| v.to_bits()).eq(matrix(g)));
            let jq = if flags & ANALYSIS_STATIC == 0 {
                matrix(c)
            } else {
                [0; 4]
            };
            assert!(out.jq.iter().map(|v| v.to_bits()).eq(jq));
        }
    }
}

#[test]
fn batch_conserves_charge_and_jacobian_columns_including_ground() {
    let [_, mos] = devices();
    let mut arenas: Vec<_> = mos
        .instances(&["mos4"; 4])
        .unwrap()
        .into_iter()
        .enumerate()
        .map(|(i, mut b)| {
            b.set_real_param(ParamScope::Instance, "rd", if i % 2 == 0 { 0. } else { 5. })
                .unwrap();
            let source = if i < 2 { 2 } else { GROUND };
            b.setup(300., &[0, 1, source, source], 3).unwrap()
        })
        .collect();
    assert_packed_stamps(&arenas);
    for (i, a) in arenas.iter_mut().enumerate() {
        let mut v = vec![0.5; a.active_nodes()];
        v[1] = 1. + i as f64 * 0.1;
        a.eval(&v, 1e-9, ANALYSIS_TRAN).unwrap();
    }
    for a in &arenas {
        let layout = &a.model().layout;
        let q = &a.storage.values(layout.residual[1])[..=a.active_nodes()];
        assert!(q[1] > 0.);
        assert!(q.iter().sum::<f64>().abs() < 1e-17);
        let jq = a.storage.values(layout.jac[1]);
        assert!(jq.iter().any(|&v| v != 0.));
        let (ok, max) = crate::purity::conservation(a.scatter(), jq, 1e-12);
        assert!(ok, "largest column imbalance {max}");
    }
}

#[test]
fn native_batch_stops_at_failed_lane_and_replays_hidden_state() {
    let [_, mos] = devices();
    let mut arenas: Vec<_> = mos
        .instances(&["mos4"; 4])
        .unwrap()
        .into_iter()
        .map(|mut b| {
            b.set_int_param(ParamScope::Instance, "stateful_mode", 1)
                .unwrap();
            b.setup(300., &[0, 1, GROUND, GROUND], 2).unwrap()
        })
        .collect();
    let initial: Vec<_> = arenas.iter().map(OsdiArena::snapshot).collect();
    let rows = &[0, 1][..];
    let run = |arenas: &mut [OsdiArena], time, bindings: [&[u32]; 4]| {
        let mut outputs = Vec::new();
        let result = OsdiArena::eval_mapped_batch_with_native(
            arenas,
            &[-0., 0.9],
            bindings.into_iter(),
            time,
            ANALYSIS_TRAN,
            1e-12,
            MappedStamp::Newton,
            true,
            |o| outputs.push(fingerprint(o)),
        );
        (result, outputs)
    };
    // Failure in a valid lane takes precedence over a bad row discovered
    // while staging the rest of the chunk. No failed state is committed.
    let (status, prefix) = run(&mut arenas, -1., [rows, &[0], rows, rows]);
    assert_eq!(
        status,
        Err(OsdiError::EvalFailed {
            flags: EVAL_RET_FLAG_FATAL
        })
    );
    assert!(prefix.is_empty());
    for (i, (a, image)) in arenas.iter_mut().zip(&initial).enumerate() {
        assert_eq!(a.epoch != image.epoch(), i == 0);
        assert_eq!(a.snapshot().prev_solve(), image.prev_solve());
        a.restore(image).unwrap();
    }

    let (status, prefix) = run(&mut arenas, 42., [rows; 4]);
    assert_eq!(
        status,
        Err(OsdiError::EvalFailed {
            flags: EVAL_RET_FLAG_STOP
        })
    );
    assert_eq!(prefix.len(), 1);
    for (i, (a, image)) in arenas.iter_mut().zip(&initial).enumerate() {
        let after = a.snapshot();
        assert_eq!(after.epoch() != image.epoch(), i < 2);
        if i == 0 {
            assert_eq!(after.prev_solve()[0].to_bits(), (-0_f64).to_bits());
        } else {
            assert_eq!(after.prev_solve(), image.prev_solve());
            assert_eq!(after.state_values(), image.state_values());
        }
        a.restore(image).unwrap();
    }
    let (status, replay) = run(&mut arenas, 1., [rows; 4]);
    status.unwrap();
    assert_eq!(replay, vec![prefix[0].clone(); 4]);

    // A bad row cannot advance that lane or any later instance.
    let epochs: Vec<_> = arenas.iter().map(|a| a.epoch).collect();
    let (status, prefix) = run(&mut arenas, 2., [rows, rows, &[0, 2], rows]);
    assert!(status.is_err());
    assert_eq!(prefix.len(), 2);
    assert!(
        arenas
            .iter()
            .zip(epochs)
            .enumerate()
            .all(|(i, (a, e))| (a.epoch != e) == (i < 2))
    );
}

#[test]
fn mapped_batch_mixed_runs_match_scalar_stamps_state_and_signed_zero() {
    let [diode, mos] = devices();
    let build = || {
        (0..37)
            .map(|i| {
                if i == 17 {
                    return diode
                        .instance("diode")
                        .unwrap()
                        .setup(300., &[0, 1], 2)
                        .unwrap();
                }
                let mut b = mos.instance("mos4").unwrap();
                if i % 2 == 0 {
                    b.set_real_param(ParamScope::Instance, "rd", 5.).unwrap();
                }
                b.setup(300., &[0, 1, GROUND, GROUND], 2).unwrap()
            })
            .collect::<Vec<_>>()
    };
    let mut batch = build();
    let mut scalar = build();
    let rows: Vec<_> = batch
        .iter()
        .enumerate()
        .map(|(i, a)| {
            if a.active_nodes() == 3 {
                &[0, 1, 2][..]
            } else if i % 3 == 0 {
                &[1, 0][..]
            } else {
                &[0, 1][..]
            }
        })
        .collect();
    let bits = |a: &OsdiArena| {
        let s = a.snapshot();
        s.prev_solve()
            .iter()
            .chain(s.state_values())
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    for (flags, stamp) in [
        (
            ANALYSIS_TRAN | ENABLE_LIM | INIT_LIM,
            MappedStamp::Transient(1e9),
        ),
        (ANALYSIS_TRAN, MappedStamp::Residual),
        (ANALYSIS_DC | ANALYSIS_STATIC, MappedStamp::Newton),
        (ANALYSIS_AC, MappedStamp::Newton),
        (ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Newton),
    ] {
        let x = [-0., 1.3, 0.5];
        let expected: Vec<_> = scalar
            .iter_mut()
            .zip(&rows)
            .map(|(a, r)| {
                fingerprint(
                    a.eval_mapped_stamp(&x, r, 1e-9, flags, 1e-12, stamp)
                        .unwrap(),
                )
            })
            .collect();
        let mut actual = Vec::new();
        OsdiArena::eval_mapped_batch_with_native(
            &mut batch,
            &x,
            rows.iter().copied(),
            1e-9,
            flags,
            1e-12,
            stamp,
            true,
            |o| actual.push(o),
        )
        .unwrap();
        assert!(actual.into_iter().map(fingerprint).eq(expected));
        assert!(batch.iter().map(bits).eq(scalar.iter().map(bits)));
        assert_eq!(
            batch[0].snapshot().prev_solve()[0].to_bits(),
            (-0_f64).to_bits()
        );
    }
}

#[test]
fn mapped_batch_requires_exact_environment_opt_in() {
    // Isolate the process-wide setting without mutating other tests' environment.
    const EXPECT: &str = "ZAMS_TEST_EXPECT_BATCH";
    let Ok(expected) = std::env::var(EXPECT) else {
        for (value, mode) in [
            (None, "scalar"),
            (Some("0"), "scalar"),
            (Some("true"), "scalar"),
            (Some("1"), "native"),
        ] {
            let mut cmd = std::process::Command::new(std::env::current_exe().unwrap());
            cmd.args(["--exact", std::thread::current().name().unwrap()])
                .env(EXPECT, mode)
                .env_remove("ZAMS_OSDI_BATCH");
            if let Some(value) = value {
                cmd.env("ZAMS_OSDI_BATCH", value);
            }
            let output = cmd.output().unwrap();
            assert!(output.status.success(), "{value:?}: {output:?}");
        }
        return;
    };

    // Only the native singleton callback returns FINISH at t=43.
    let [_, mos] = devices();
    let mut arena = mos
        .instance("mos4")
        .unwrap()
        .setup(300., &[0, 1, GROUND, GROUND], 2)
        .unwrap();
    let result = OsdiArena::eval_mapped_batch(
        std::slice::from_mut(&mut arena),
        &[0., 0.9],
        std::iter::once(&[0, 1][..]),
        43.,
        ANALYSIS_TRAN,
        1e-12,
        MappedStamp::Newton,
        |_| {},
    );
    if expected == "native" {
        assert_eq!(
            result,
            Err(OsdiError::EvalFailed {
                flags: EVAL_RET_FLAG_FINISH
            })
        );
    } else {
        result.unwrap();
    }
}

#[test]
fn zams_osdi_eval_batch_v1_singleton_failure_after_full_chunks() {
    let [_, mos] = devices();
    let width = OsdiArena::BATCH_WIDTH;
    let mut batch: Vec<_> = mos
        .instances(&vec!["mos4"; 2 * width + 1])
        .unwrap()
        .into_iter()
        .map(|b| b.setup(300., &[0, 1, GROUND, GROUND], 2).unwrap())
        .collect();
    let rows = &[0, 1][..];
    let run = |arenas: &mut [OsdiArena], n: usize, native: bool| {
        let mut outputs = Vec::new();
        let status = OsdiArena::eval_mapped_batch_with_native(
            arenas,
            &[-0., 0.9],
            std::iter::repeat_n(rows, n),
            43.,
            ANALYSIS_TRAN,
            1e-12,
            MappedStamp::Newton,
            native,
            |o| outputs.push(fingerprint(o)),
        );
        (status, outputs)
    };
    assert_eq!(run(&mut [], 0, true), (Ok(()), vec![]));
    let initial: Vec<_> = batch.iter().map(OsdiArena::snapshot).collect();
    let count = batch.len();
    for n in [0, count - 1, count + 1] {
        let (status, outputs) = run(&mut batch, n, true);
        assert!(matches!(status, Err(OsdiError::LayoutMismatch(_))));
        assert!(outputs.is_empty());
        assert!(
            batch
                .iter()
                .zip(&initial)
                .all(|(a, s)| a.epoch == s.epoch())
        );
    }

    // Only a native singleton reports FINISH at this time. A scalar
    // tail or a lost partial chunk would incorrectly report success.
    let mut scalar = mos
        .instance("mos4")
        .unwrap()
        .setup(300., &[0, 1, GROUND, GROUND], 2)
        .unwrap();
    let expected = fingerprint(
        scalar
            .eval_mapped_stamp(
                &[-0., 0.9],
                rows,
                43.,
                ANALYSIS_TRAN,
                1e-12,
                MappedStamp::Newton,
            )
            .unwrap(),
    );
    for n in [1, count] {
        let (status, outputs) = run(&mut batch[..n], n, true);
        assert_eq!(
            status,
            Err(OsdiError::EvalFailed {
                flags: EVAL_RET_FLAG_FINISH
            })
        );
        assert_eq!(outputs, vec![expected.clone(); n - 1]);
        for (i, (a, s)) in batch.iter_mut().zip(&initial).enumerate() {
            let image = a.snapshot();
            assert_eq!(image.epoch() != s.epoch(), i < n);
            if i < n - 1 {
                assert_eq!(image.prev_solve()[0].to_bits(), (-0_f64).to_bits());
                assert_eq!(image.state_values(), scalar.state_values());
            } else {
                assert_eq!(image.prev_solve(), s.prev_solve());
                assert_eq!(image.state_values(), s.state_values());
            }
            a.restore(s).unwrap();
        }
    }
    assert_eq!(run(&mut batch[..1], 1, false), (Ok(()), vec![expected]));
}

#[test]
fn bsim4_replays_only_identical_fingers_in_each_original_chunk() -> Result<()> {
    let Some(dir) = bsim4_tests::fixtures() else {
        return Ok(());
    };
    // Isolate the instrumented library from the other tests using this fixture.
    let path = mock::build_dir().join("bsim4_ecl.osdi");
    std::fs::copy(dir.join("bsim4_ecl.osdi"), &path).unwrap();
    // SAFETY: locally built from the pinned Berkeley sources.
    let mut lib = Arc::into_inner(unsafe { OsdiLibrary::load(path)? }).unwrap();

    // Observe actual V1 lane counts while forwarding to the unmodified adapter.
    static NATIVE: OnceLock<EvalBatch> = OnceLock::new();
    static COUNTS: Mutex<Vec<u32>> = Mutex::new(Vec::new());
    use std::sync::atomic::{AtomicU32, Ordering};
    static PREFIX: AtomicU32 = AtomicU32::new(u32::MAX);
    unsafe extern "C" fn count(
        lanes: *mut BatchLane,
        n: u32,
        paras: *mut OsdiSimParas,
        time: f64,
        flags: u32,
        jac: u32,
    ) {
        COUNTS.lock().unwrap().push(n);
        // A truncated callback leaves the next lane's initial fatal bit set.
        let n = n.min(PREFIX.swap(u32::MAX, Ordering::Relaxed));
        // SAFETY: forward the original arguments with the library still live.
        unsafe { NATIVE.get().unwrap()(lanes, n, paras, time, flags, jac) }
    }
    NATIVE.set(lib.eval_batch.replace(count).unwrap()).unwrap();
    let lib = Arc::new(lib);
    check_finger_replay(&lib, &COUNTS, false)?;
    check_finger_replay(&lib, &COUNTS, true)?;
    check_taylor_fingers(&lib, &COUNTS, EVAL_BYPASS_AX)?;
    check_taylor_fingers(&lib, &COUNTS, EVAL_BYPASS_MX)?;
    check_mixed_fingers(&lib, &COUNTS)?;
    COUNTS.lock().unwrap().clear();
    let mut batch = (0..6)
        .map(|_| {
            let mut b = lib.instance("bsim4_ecl")?;
            b.set_int_param(ParamScope::Model, "rbodymod", 1)?;
            b.setup(300.15, &[0, 1, 2, 3], 4)
        })
        .collect::<Result<Vec<_>>>()?;
    let rows = [0, 1, 2, 3, 4, 5, 6];
    let moved = [0, 7, 2, 3, 4, 5, 6];
    let miss = [0, 8, 2, 3, 4, 5, 6];
    let mut emitted = Vec::new();
    for pass in 0..2 {
        let prior = batch.iter().map(OsdiArena::snapshot).collect::<Vec<_>>();
        if pass == 1 {
            PREFIX.store(1, Ordering::Relaxed);
        }
        let result = OsdiArena::eval_batch_bits_impl(
            batch.iter_mut().enumerate(),
            &[
                0.5, 0.75, -0., -0.125, -0.125, -0.125, -0.125, 0.7500001, 0.95,
            ],
            |i| {
                Ok(if pass == 0 {
                    &rows
                } else if i % 2 == 0 {
                    &moved
                } else {
                    &miss
                })
            },
            0.,
            ANALYSIS_TRAN | EVAL_BYPASS_MX,
            1e-12,
            MappedStamp::Newton,
            BatchPolicy::Berkeley,
            |i, _, bits| emitted.push((i, bits)),
        );
        if pass == 0 {
            result?;
            emitted.clear();
        } else {
            assert!(result.is_err());
            let predicted = RET_TAYLOR | RET_ANCHOR_HIT | RET_UNCHANGED_JAC | RET_JAC_RESIDENT;
            assert_eq!(
                emitted,
                [
                    (0, predicted),
                    (1, RET_TABLE | RET_JAC_RESIDENT),
                    (2, predicted)
                ]
            );
            assert_eq!(batch[3].epoch, prior[3].epoch() + 1);
            assert_eq!(batch[3].last_eval_bits(), 0);
            for (i, a) in batch.iter().enumerate().skip(3) {
                let s = a.snapshot();
                assert_eq!(s.prev_solve(), prior[i].prev_solve());
                assert_eq!(s.state_values(), prior[i].state_values());
                if i > 3 {
                    assert_eq!(s.epoch(), prior[i].epoch());
                    assert_eq!(a.last_eval_bits(), RET_TABLE | RET_JAC_RESIDENT);
                }
            }
        }
    }
    assert_eq!(*COUNTS.lock().unwrap(), [6, 3]);
    Ok(())
}

fn check_finger_replay(lib: &Arc<OsdiLibrary>, counts: &Mutex<Vec<u32>>, body: bool) -> Result<()> {
    let private = if body { 3 } else { 0 };
    let n = 18 + private;
    let setup = |i: usize| {
        let mut b = lib.instance("bsim4_ecl")?;
        if body {
            b.set_int_param(ParamScope::Model, "rbodymod", 1)?;
        }
        // Give each finger its own circuit rows for BI, SB and DB.
        let mut a = b.setup(300., &[0, 1, 2, 3], (5 + private * i) as u32)?;
        let mut prev = [0.; 12];
        if (1..=12).contains(&i) {
            prev[i - 1] = -0.;
        }
        a.restore_state_values(&prev);
        Ok(a)
    };
    let mut batch = (0..n).map(setup).collect::<Result<Vec<_>>>()?;
    let mut scalar = (0..n).map(setup).collect::<Result<Vec<_>>>()?;
    assert!(batch[0].replayable_finger());
    assert_eq!(batch[0].active_nodes(), 4 + private);
    let mut bindings: Vec<_> = batch
        .iter()
        .map(|a| a.scatter.local_to_external.clone())
        .collect();
    // Swapping gathered voltages preserves the terminal key. Lanes 14 and 15
    // must still choose their own leader despite matching lane 0's history.
    bindings[0].swap(0, 2);
    bindings[13][2] = 4;
    let rows = |i: usize| bindings[i].as_slice();
    let mut x = vec![0.; 5 + private * n];
    x[4] = -0.;
    // In the second chunk only 16 and 17 are twins. Distinguish each
    // private voltage independently, even when only its zero sign differs.
    for j in 0..private {
        x[rows(18 + j)[4 + j] as usize] = -0.;
    }
    let bits = |a: &OsdiArena| {
        let s = a.snapshot();
        s.prev_solve()
            .iter()
            .chain(s.state_values())
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    let start: Vec<_> = batch.iter().map(OsdiArena::snapshot).collect();
    for (k, (flags, stamp)) in [
        (
            ANALYSIS_TRAN | ENABLE_LIM | INIT_LIM,
            MappedStamp::Transient(1e9),
        ),
        (ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Residual),
        (ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Newton),
        (ANALYSIS_DC | ANALYSIS_STATIC, MappedStamp::Newton),
        (ANALYSIS_AC, MappedStamp::Newton),
        (ANALYSIS_NOISE, MappedStamp::Newton),
        (ANALYSIS_TRAN | CALC_OP, MappedStamp::Newton),
        (ANALYSIS_TRAN | CALC_NOISE, MappedStamp::Residual),
    ]
    .into_iter()
    .enumerate()
    {
        x[..4].copy_from_slice(&[1.5, 4.5 - k as f64, 0., -0.1]);
        let gmin = (k + 1) as f64 * 1e-12;
        let dc = flags & ANALYSIS_STATIC != 0;
        if dc {
            // Clear every reference finger, including followers. Different
            // NaN payloads catch copying the leader's stale JQ during replay.
            for (i, (a, reference)) in batch.iter_mut().zip(&mut scalar).enumerate() {
                let jq = a.model().layout.jac[1];
                reference.buffer_mut(jq).fill(0.);
                a.buffer_mut(jq)
                    .fill(f64::from_bits(f64::NAN.to_bits() + i as u64));
            }
        }
        let expected = scalar
            .iter_mut()
            .enumerate()
            .map(|(i, a)| {
                a.eval_mapped_stamp(&x, rows(i), 1e-9, flags, gmin, stamp)
                    .map(fingerprint)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut actual = Vec::new();
        OsdiArena::eval_batch_impl(
            batch.iter_mut().enumerate(),
            &x,
            |i| Ok(rows(i)),
            1e-9,
            flags,
            gmin,
            stamp,
            BatchPolicy::Berkeley,
            |i, out| {
                assert_eq!(i, actual.len());
                if dc {
                    assert!(out.jq.iter().all(|v| v.to_bits() == 0));
                } else if flags == ANALYSIS_AC {
                    assert!(out.jq.iter().all(|v| v.is_finite()));
                    assert!(out.jq.iter().any(|&v| v != 0.));
                }
                actual.push(out);
            },
        )?;
        assert!(actual.into_iter().map(fingerprint).eq(expected));
        if dc {
            for (i, a) in batch.iter().enumerate() {
                let jq = a.storage.values(a.model().layout.jac[1]);
                assert!(
                    jq.iter()
                        .all(|v| v.to_bits() == f64::NAN.to_bits() + i as u64)
                );
            }
        }
        assert!(batch.iter().map(bits).eq(scalar.iter().map(bits)));
        let lanes = std::mem::take(&mut *counts.lock().unwrap());
        if k == 0 {
            // Even INIT_LIM must distinguish all twelve signed-zero histories.
            assert_eq!(lanes, [15, 1 + private as u32]);
        } else if flags & (ANALYSIS_NOISE | CALC_NOISE | CALC_OP) != 0 {
            assert_eq!(lanes, [16, 2 + private as u32]);
        } else {
            assert_eq!(lanes, [3, 1 + private as u32]);
        }
    }
    for (a, s) in batch.iter_mut().zip(&start).rev() {
        assert!(a.epoch > s.epoch());
        a.restore(s)?;
        assert!(
            a.state_values()
                .iter()
                .map(|v| v.to_bits())
                .eq(s.state_values().iter().map(|v| v.to_bits()))
        );
    }

    // A partial indexed run straddles the original boundary. All four
    // inputs match, but the two chunks must each evaluate their own leader.
    let mut emitted = Vec::new();
    OsdiArena::eval_batch_impl(
        batch.iter_mut().enumerate().skip(14).take(4),
        &x,
        |i| Ok(rows(i)),
        1e-9,
        ANALYSIS_TRAN | ENABLE_LIM,
        1e-12,
        MappedStamp::Newton,
        BatchPolicy::Berkeley,
        |i, _| emitted.push(i),
    )?;
    assert_eq!(emitted, [14, 15, 16, 17]);
    assert_eq!(std::mem::take(&mut *counts.lock().unwrap()), [1, 1]);
    Ok(())
}

fn check_taylor_fingers(
    lib: &Arc<OsdiLibrary>,
    counts: &Mutex<Vec<u32>>,
    preset: u32,
) -> Result<()> {
    let setup = || {
        let mut b = lib.instance("bsim4_ecl")?;
        b.set_int_param(ParamScope::Model, "rbodymod", 1)?;
        b.setup(300.15, &[0, 1, 2, 3], 4)
    };
    let mut pair = [setup()?, setup()?];
    let run = |pair: &mut [OsdiArena], gate: f64, stamp, flags, expected| -> Result<_> {
        let mut outputs = Vec::new();
        OsdiArena::eval_batch_impl(
            pair.iter_mut().enumerate(),
            &[0.75, gate, 0., -0.125, -0.125, -0.125, -0.125],
            |_| Ok(&[0, 1, 2, 3, 4, 5, 6]),
            0.,
            ANALYSIS_TRAN | preset | flags,
            1e-12,
            stamp,
            BatchPolicy::Berkeley,
            |_, out| outputs.push(fingerprint(out)),
        )?;
        let actual = std::mem::take(&mut *counts.lock().unwrap());
        if expected == 0 {
            assert!(actual.is_empty());
        } else {
            assert_eq!(actual, [expected]);
        }
        Ok(outputs)
    };
    // AX replays the leader. MX evaluates both fingers independently.
    let mx = preset == EVAL_BYPASS_MX;
    let lanes = if mx { 2 } else { 1 };
    let full = [0, 0, u64::from(mx)];
    let anchor = run(&mut pair, 1., MappedStamp::Newton, 0, lanes)?;
    assert_eq!(anchor[0], anchor[1]);
    for a in &mut pair {
        assert_eq!(a.take_bsim4_hits(), full);
    }
    let history = pair[0].state_slice().to_vec();
    let rollback = pair[1].snapshot_states();
    let probe = 1. + if mx { 9.9e-5 } else { 5e-7 };
    // Both MX lanes predict independently before the V1 call.
    let first = run(
        &mut pair,
        probe,
        MappedStamp::Residual,
        ENABLE_LIM,
        u32::from(!mx),
    )?;
    assert_eq!(first[0], first[1]);
    for a in &mut pair {
        assert_eq!(a.take_bsim4_hits(), [1, 0, 0]);
    }
    // An out-of-range cutoff must preserve the tangent across a state rollback.
    run(&mut pair[1..], -2., MappedStamp::Residual, 0, 1)?;
    assert_eq!(pair[1].take_bsim4_hits(), [0, 1, 0]);
    pair[1].restore(&rollback)?;
    let again = run(
        &mut pair[1..],
        probe,
        MappedStamp::Residual,
        ENABLE_LIM,
        u32::from(!mx),
    )?;
    assert_eq!(again[0], first[0]);
    assert_eq!(pair[1].take_bsim4_hits(), [1, 0, 0]);

    // Both presets accept a slightly different, still unlimited limiter history.
    pair[0].restore_state_values(&history);
    let mut changed = history.clone();
    changed[2] += 1e-7;
    pair[1].restore_state_values(&changed);
    run(
        &mut pair,
        probe,
        MappedStamp::Residual,
        ENABLE_LIM,
        if mx { 0 } else { 2 },
    )?;
    assert_eq!(pair[0].take_bsim4_hits(), [1, 0, 0]);
    assert_eq!(pair[1].take_bsim4_hits(), [1, 0, 0]);

    // Matching pins and history alone cannot justify replay after only
    // one finger has refreshed its Jacobian at a different bias.
    run(&mut pair[1..], 1.1, MappedStamp::Newton, 0, 1)?;
    assert_eq!(pair[1].take_bsim4_hits(), full);
    for a in &mut pair {
        a.restore_state_values(&history);
    }
    run(
        &mut pair,
        probe,
        MappedStamp::Residual,
        ENABLE_LIM,
        if mx { 1 } else { 2 },
    )?;
    assert_eq!(pair[0].take_bsim4_hits(), [1, 0, 0]);
    assert_eq!(pair[1].take_bsim4_hits(), full);
    Ok(())
}

fn check_mixed_fingers(lib: &Arc<OsdiLibrary>, counts: &Mutex<Vec<u32>>) -> Result<()> {
    // Identical bias alone is insufficient. Include an explicit default,
    // a different card, a separate terminal and two private access networks.
    let mut mixed = Vec::new();
    for i in 0..9 {
        let mut b = lib.instance("bsim4_ecl")?;
        let mut pins = [0, 1, 2, 3];
        match i {
            1 => b.set_real_param(ParamScope::Instance, "m", 1.)?,
            2 => b.set_int_param(ParamScope::Model, "tnoimod", 1)?,
            3 => pins[1] = 6,
            4 | 5 => b.set_int_param(ParamScope::Model, "rdsmod", 1)?,
            // Deliberately collide with lane 0's terminal key.
            8 => pins = [0, 1, 3, 131],
            _ => {}
        }
        mixed.push(b.setup(if i == 6 { 301. } else { 300. }, &pins, 4)?);
    }
    assert!(mixed[4].active_nodes() > 4);
    assert_ne!(mixed[0].scatter.terminal_key, mixed[3].scatter.terminal_key);
    assert_eq!(mixed[0].scatter.terminal_key, mixed[8].scatter.terminal_key);
    let bindings: Vec<_> = mixed
        .iter()
        .map(|a| a.scatter.local_to_external.clone())
        .collect();
    OsdiArena::eval_mapped_batch_with_native(
        &mut mixed,
        &[0.; 132],
        bindings.iter().map(Vec::as_slice),
        0.,
        ANALYSIS_TRAN,
        1e-12,
        MappedStamp::Newton,
        true,
        |_| {},
    )?;
    // The two access networks also match on every private voltage.
    assert_eq!(*counts.lock().unwrap(), [7]);
    Ok(())
}

#[test]
fn concurrent_arena_configs_are_isolated() -> Result<()> {
    let [_, mos] = devices();
    let native = OsdiArenaConfig {
        batch: BatchPolicy::Native,
        fast_residual: false,
    };
    let solo = OsdiArenaConfig {
        batch: BatchPolicy::Scalar,
        fast_residual: true,
    };
    let build = |cfg| {
        mos.instance_with_config("mos4", cfg)?
            .setup(300., &[0, 1, GROUND, GROUND], 2)
    };
    let mut arenas = [build(native)?, build(solo)?];
    let start = std::sync::Barrier::new(2);
    let eval = |arenas: &mut [OsdiArena]| {
        // Only a singleton V1 callback returns FINISH at this time.
        OsdiArena::eval_mapped_batch(
            arenas,
            &[0., 0.9],
            std::iter::repeat_n(&[0, 1][..], arenas.len()),
            43.,
            ANALYSIS_TRAN,
            1e-12,
            MappedStamp::Residual,
            |_| {},
        )
    };
    let finish = Err(OsdiError::EvalFailed {
        flags: EVAL_RET_FLAG_FINISH,
    });
    std::thread::scope(|scope| {
        for (arena, expected) in arenas.iter_mut().zip([finish.clone(), Ok(())]) {
            let start = &start;
            scope.spawn(move || {
                start.wait();
                for _ in 0..32 {
                    assert_eq!(eval(std::slice::from_mut(arena)), expected);
                }
            });
        }
    });
    // The same image and configured model must still split at the policy
    // boundary in a single call, even after rebuilding worker instances.
    let templates = arenas.each_ref().map(OsdiArena::instance_template);
    let mut workers = InstanceTemplate::grouped_builders(templates.iter())?
        .map(|b| b.setup(300., &[0, 1, GROUND, GROUND], 2))
        .collect::<Result<Vec<_>>>()?;
    assert_eq!([workers[0].config(), workers[1].config()], [native, solo]);
    assert_eq!(eval(&mut workers), finish);
    workers.reverse();
    assert_eq!(eval(&mut workers), finish);
    Ok(())
}
