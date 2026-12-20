// SPDX-License-Identifier: Apache-2.0 OR MIT
//! Exercise solver batch dispatch and threshold offsets at the arena boundary.
#[path = "support/bsim4_ecl.rs"]
mod berkeley;
#[path = "support/mock.rs"]
mod mock;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::{env, process::Command, sync::Arc};
use zams_osdi::abi::*;
use zams_osdi::{
    InstanceEvalOutput, MappedStamp, OsdiArena, OsdiError, OsdiLibrary, ParamScope::Instance,
    QualificationCache, Result,
};

#[test]
fn four_lane_tail_requires_native_opt_in() -> Result<()> {
    // Match the solver's resistor probe. Only a four-lane V1 call at t=42
    // returns STOP on the second lane. The process caches its policy.
    const PROBE: &str = "ZAMS_TEST_MISMATCH_PROBE";
    let Some(path) = env::var_os(PROBE) else {
        let dir = mock::build_dir();
        mock::compile(
            &dir,
            "mock_resistor.c",
            "probe",
            &["-DMOCK_BATCH", "-DBATCH_PROBE"],
            true,
        );
        for value in [None, Some("0"), Some("1")] {
            let mut cmd = Command::new(env::current_exe().unwrap());
            cmd.args(["--exact", std::thread::current().name().unwrap()])
                .env(PROBE, dir.join("probe.osdi"))
                .env_remove("ZAMS_OSDI_BATCH");
            if let Some(value) = value {
                cmd.env("ZAMS_OSDI_BATCH", value);
            }
            let output = cmd.output().unwrap();
            assert!(output.status.success(), "batch={value:?} {output:?}");
        }
        return Ok(());
    };
    // SAFETY: the parent built the local resistor fixture.
    let lib = unsafe { OsdiLibrary::load(path)? };
    let mut devices = lib
        .instances(&["resistor"; 20])?
        .into_iter()
        .map(|b| b.setup(300., &[0, GROUND], 1))
        .collect::<Result<Vec<_>>>()?;
    let mut emitted = 0;
    let result = OsdiArena::eval_mapped_batch(
        &mut devices,
        &[0.1],
        std::iter::repeat_n(&[0][..], 20),
        42.,
        ANALYSIS_DC | ANALYSIS_STATIC,
        1e-12,
        MappedStamp::Newton,
        |_| emitted += 1,
    );
    if env::var("ZAMS_OSDI_BATCH").as_deref() == Ok("1") {
        assert_eq!(
            result,
            Err(OsdiError::EvalFailed {
                flags: EVAL_RET_FLAG_STOP
            })
        );
        assert_eq!(emitted, 17);
    } else {
        result?;
        assert_eq!(emitted, 20);
    }
    Ok(())
}

#[test]
fn bsim4_mismatch_offsets_match_scalar_stamps_and_states_zero_ulp() -> Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    // SAFETY: locally built from the pinned Berkeley bundle.
    let lib = unsafe { OsdiLibrary::load(path)? };
    let cache = QualificationCache::default();
    let build = || {
        lib.instances(&["bsim4_ecl"; 6])?
            .into_iter()
            .zip([0.01, -0.01, 0.01, 0., -0.01, 0.])
            .map(|(mut b, offset)| {
                for (name, value) in [("w", 1e-6), ("l", 0.5e-6), ("delvto", offset)] {
                    b.set_real_param(Instance, name, value)?;
                }
                b.setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, &cache)
            })
            .collect::<Result<Vec<_>>>()
    };
    let mut scalar = build()?;
    let mut batch = build()?;
    assert!(Arc::ptr_eq(
        batch[0].configured_model(),
        batch[1].configured_model()
    ));
    let rows = &[0, 1][..];
    for (gate, flags, stamp) in [
        (0.9, ANALYSIS_DC | ANALYSIS_STATIC, MappedStamp::Newton),
        (4.5, ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Transient(1e9)),
        (0.7, ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Residual),
        (1.1, ANALYSIS_TRAN, MappedStamp::Newton),
    ] {
        let x = [0.1, gate];
        let expected = scalar
            .iter_mut()
            .map(|a| {
                a.eval_mapped_stamp(&x, rows, 1e-9, flags, 1e-12, stamp)
                    .map(mock::fingerprint)
            })
            .collect::<Result<Vec<_>>>()?;
        if flags & ANALYSIS_DC != 0 {
            assert_ne!(expected[0][0], expected[1][0]);
            assert_eq!(expected[0], expected[2]);
        }
        let mut actual = Vec::new();
        OsdiArena::eval_mapped_batch_with_native(
            &mut batch,
            &x,
            std::iter::repeat_n(rows, 6),
            1e-9,
            flags,
            1e-12,
            stamp,
            true,
            |out| actual.push(mock::fingerprint(out)),
        )?;
        assert_eq!(actual, expected);
        for (a, b) in batch.iter().zip(&scalar) {
            let state = |a: &OsdiArena| {
                let s = a.snapshot();
                assert_eq!(s.state_values().len(), 12);
                s.state_values()
                    .iter()
                    .chain(s.prev_solve())
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>()
            };
            assert_eq!(state(a), state(b));
        }
    }
    Ok(())
}
