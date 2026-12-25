// SPDX-License-Identifier: Apache-2.0 OR MIT
use super::*;

const AX: u32 = ANALYSIS_TRAN | EVAL_BYPASS_AX;
const PINS: [f64; 7] = [0.75, 1., -0., -0.125, -0.125, -0.125, -0.125];

fn device(lib: &Arc<OsdiLibrary>) -> Result<OsdiArena> {
    let mut b = lib.instance("bsim4_ecl")?;
    b.set_int_param(ParamScope::Model, "rbodymod", 1)?;
    b.setup(300.15, &[0, 1, 2, 3], 4)
}

impl OsdiArena {
    fn ax_generation(&self) -> Option<u64> {
        (self.transient.resident() == EVAL_BYPASS_AX).then(|| self.stamp_gen())
    }
}

fn matrix(a: &OsdiArena) -> Vec<u64> {
    a.model()
        .layout
        .jac
        .into_iter()
        .flat_map(|b| a.storage.values(b))
        .map(|x| x.to_bits())
        .collect()
}

#[test]
fn ax_generation_certifies_physical_slots_and_refreshes_rhs() -> Result<()> {
    let Some(dir) = bsim4_tests::fixtures() else {
        return Ok(());
    };
    let lib = load_berkeley_fixture(dir)?;
    assert!(lib.has_ax_resident_jacobian());
    if OsdiArena::batch_override() == Some(false) {
        return Ok(());
    }
    let mut a = device(&lib)?;
    let mut pins = PINS;
    let first = a.eval_transient_stamp(&pins, 0., AX, 1e-12, 1e9)?;
    let fq: Vec<_> = first.f.iter().chain(first.q).map(|x| x.to_bits()).collect();
    let expected = matrix(&a);
    let initial = a.stamp_gen();
    assert_eq!(a.ax_generation(), Some(initial));
    // Sentinels make even a redundant write to an inactive cell observable.
    for b in a.model().layout.jac {
        a.storage.values_mut(b).fill(42.);
    }
    pins[1] += 1e-7;
    let moved = a.eval_transient_stamp(&pins, 1e-12, AX | ENABLE_LIM, 1e-12, 1e9)?;
    assert!(moved.jr.iter().chain(moved.jq).all(|&x| x == 42.));
    assert_ne!(
        fq,
        moved
            .f
            .iter()
            .chain(moved.q)
            .map(|x| x.to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(a.stamp_gen(), initial);
    assert_ne!(a.last_eval_bits() & RET_TAYLOR, 0);
    for k in [1e9_f64.next_up(), 0., -0.] {
        let before = a.stamp_gen();
        a.eval_transient_stamp(&pins, 1e-12, AX, 1e-12, k)?;
        assert!(a.stamp_gen() > before);
        assert_eq!(matrix(&a), expected);
        a.eval_transient_stamp(&pins, 1e-12, AX, 1e-12, k)?;
        assert_eq!(a.ax_generation(), Some(a.stamp_gen()));
    }
    let mut key = None;
    OsdiArena::eval_batch_with_stamp_gen(
        std::iter::once((0, &mut a)),
        &pins,
        |_| &[0, 1, 2, 3, 4, 5, 6],
        0.,
        AX,
        1e-12,
        MappedStamp::Transient(-0.),
        |_, _, _, generation| key = generation,
    )?;
    assert_eq!(key, Some(a.stamp_gen()));
    for invalidate in [
        OsdiArena::rebind,
        OsdiArena::reset_bypass,
        |a: &mut OsdiArena| a.clear_stamp(EvalMode::Newton),
        |a: &mut OsdiArena| a.clear_stamp(EvalMode::Residuals),
    ] {
        let before = a.stamp_gen();
        invalidate(&mut a);
        assert!(a.stamp_gen() > before && a.ax_generation().is_none());
        a.eval_transient_stamp(&PINS, 0., AX, 1e-12, -0.)?;
        assert_eq!(matrix(&a), expected);
    }
    // At identical voltages changing only the preset or gmin still
    // requires an independent certification of the resident arrays.
    for (flags, gmin) in [
        (AX, 0.),
        (AX, -0.),
        (ANALYSIS_TRAN | EVAL_BYPASS_MX, -0.),
        (AX, -0.),
        (ANALYSIS_TRAN, -0.),
        (AX, -0.),
        (ANALYSIS_STATIC | EVAL_BYPASS_AX, -0.),
    ] {
        let before = a.stamp_gen();
        a.eval_transient_stamp(&PINS, 0., flags, gmin, -0.)?;
        assert!(a.stamp_gen() > before);
        assert_eq!(a.ax_generation().is_some(), flags == AX);
    }
    Ok(())
}

#[test]
fn ax_rollback_leaves_slots_untouched_until_the_next_newton_stamp() -> Result<()> {
    let Some(dir) = bsim4_tests::fixtures() else {
        return Ok(());
    };
    let mut a = device(&load_berkeley_fixture(dir)?)?;
    let eval = |a: &mut OsdiArena, gate| {
        let mut v = PINS;
        v[1] = gate;
        OsdiArena::eval_batch_impl(
            std::iter::once((0, a)),
            &v,
            |_| Ok(&[0, 1, 2, 3, 4, 5, 6]),
            0.,
            AX,
            1e-12,
            MappedStamp::Newton,
            BatchPolicy::Berkeley,
            |_, _| {},
        )
    };
    eval(&mut a, 1.)?;
    let mut states = a.snapshot_states();
    let scratch = states.state_values().as_ptr();
    let full = a.snapshot();
    let bank = a.capture_bypass().unwrap();
    let expected = matrix(&a);
    let saved = a.stamp_gen();
    for branch in 0..3 {
        eval(&mut a, 1.25)?;
        let abandoned = matrix(&a);
        assert_ne!(abandoned, expected);
        let speculative = a.stamp_gen();
        assert!(speculative > saved);
        match branch {
            0 => a.restore(&states)?,
            1 => a.restore(&full)?,
            _ => a.restore_bypass(Some(&bank)),
        }
        assert_eq!(matrix(&a), abandoned);
        assert!(a.stamp_gen() > speculative && a.ax_generation().is_none());
        a.snapshot_states_into(&mut states);
        assert_eq!(states.state_values().as_ptr(), scratch);
        eval(&mut a, 1.)?;
        assert_eq!(matrix(&a), expected);
        assert!(a.ax_generation().unwrap() > speculative);
        a.snapshot_states_into(&mut states);
        assert_eq!(states.state_values().as_ptr(), scratch);
    }
    // Even an unchanged limiter epoch cannot certify the live Jacobian.
    let generation = a.stamp_gen();
    a.restore(&states)?;
    assert!(a.stamp_gen() > generation && a.ax_generation().is_none());
    for b in a.model().layout.jac {
        a.storage.values_mut(b).fill(42.);
    }
    eval(&mut a, 1.)?;
    assert_eq!(matrix(&a), expected);
    assert!(a.ax_generation().is_some());
    Ok(())
}

#[test]
fn ax_batches_match_additive_v1_including_tied_pins_and_finger_replay() -> Result<()> {
    let Some(dir) = bsim4_tests::fixtures() else {
        return Ok(());
    };
    // Decline just the new symbol on an isolated copy. The old MX marker
    // must never opt an AX call into overwrite by itself.
    let copy = crate::mock::build_dir();
    std::fs::copy(dir.join("bsim4_ecl.osdi"), copy.join("bsim4_ecl.osdi")).unwrap();
    let mut old = Arc::into_inner(load_berkeley_fixture(&copy)?).unwrap();
    assert!(old.bsim4_overwrite);
    old.ax_resident = false;
    let setup = |lib: Arc<OsdiLibrary>| {
        (0..35)
            .map(|i| {
                let mut b = lib.instance("bsim4_ecl")?;
                b.set_int_param(ParamScope::Model, "type", if i % 2 == 0 { 1 } else { -1 })?;
                b.set_int_param(ParamScope::Model, "rbodymod", 1)?;
                b.set_real_param(ParamScope::Model, "rsh", 12.5)?;
                b.set_real_param(ParamScope::Instance, "nrd", f64::from((i / 2) & 1))?;
                b.set_real_param(ParamScope::Instance, "nrs", f64::from((i / 4) & 1))?;
                b.set_bypass_options(100., i % 3 != 0)?;
                b.setup(300.15, &[0, 1, GROUND, GROUND], 2)
            })
            .collect::<Result<Vec<_>>>()
    };
    let mut pair = [setup(load_berkeley_fixture(dir)?)?, setup(Arc::new(old))?];
    let bindings: Vec<_> = pair[0]
        .iter()
        .map(|a| {
            let mut rows = vec![0; a.active_nodes()];
            for (&r, pin) in a
                .scatter
                .node_mapping
                .iter()
                .zip([0, 1, 2, 2, 0, 2, 1, 1, 3, 4, 5])
            {
                if r != GROUND {
                    rows[r as usize] = pin;
                }
            }
            rows
        })
        .collect();
    let newton = MappedStamp::Transient(1e9);
    for (gate, preset, gmin, stamp) in [
        (1., AX, 0., newton),
        (1., AX, 0., newton),
        (1.0000001, AX | ENABLE_LIM, 0., MappedStamp::Residual),
        (1.0000002, AX | ENABLE_LIM, 0., newton),
        (1.0000002, AX, -0., newton),
        (1.125, AX, -0., MappedStamp::Residual),
        (1.0000002, AX, -0., newton),
        (6., AX | ENABLE_LIM, 1e-12, newton),
        (1., ANALYSIS_TRAN | EVAL_BYPASS_MX, 1e-12, newton),
        (1., AX, 1e-12, newton),
        (1., ANALYSIS_TRAN, 1e-12, newton),
        (1., AX, 1e-12, newton),
    ] {
        let run = |batch: &mut [OsdiArena]| -> Result<Vec<_>> {
            let mut out = Vec::new();
            OsdiArena::eval_batch_bits_impl(
                batch.iter_mut().enumerate(),
                &[0.75, gate, -0., -0.125, -0.13, -0.14],
                |i| Ok(&bindings[i]),
                0.,
                preset,
                gmin,
                stamp,
                BatchPolicy::Berkeley,
                |_, stamp, bits| out.push((crate::mock::fingerprint(stamp), bits)),
            )?;
            for ((values, _), device) in out.iter_mut().zip(batch) {
                values.extend(device.state_slice().iter().map(|v| v.to_bits()));
            }
            Ok(out)
        };
        assert_eq!(run(&mut pair[0])?, run(&mut pair[1])?);
        assert!(pair[1].iter().all(|a| a.ax_generation().is_none()));
    }
    Ok(())
}
