use super::*;
use std::sync::OnceLock;

use crate::mock::{self, fingerprint};

fn devices() -> &'static [Arc<OsdiLibrary>; 2] {
    static LIBS: OnceLock<[Arc<OsdiLibrary>; 2]> = OnceLock::new();
    LIBS.get_or_init(|| {
        let dir = mock::build_dir();
        ["diode", "mos4"].map(|name| {
            mock::compile(&dir, &format!("mock_{name}.c"), name, &[], true);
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
