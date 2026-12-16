// SPDX-License-Identifier: Apache-2.0 OR MIT
//! Exercise the compiled Berkeley descriptor directly, without a solver dependency.
#[path = "support/bsim4_ecl.rs"]
mod berkeley;
#[path = "bsim4_ecl/hosts.rs"]
mod hosts;
#[path = "bsim4_ecl/noise.rs"]
mod noise;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::sync::Arc;
use zams_osdi::abi::{ANALYSIS_AC, ANALYSIS_DC, ANALYSIS_TRAN};
use zams_osdi::{OsdiLibrary, ParamScope::Model, Result};

fn measurements(lib: &Arc<OsdiLibrary>, gate: f64) -> Result<Vec<u64>> {
    let mut card = lib.instance("bsim4_ecl")?;
    card.set_int_param(Model, "fnoimod", 0)?;
    card.set_real_param(Model, "kf", 1e-25)?;
    card.set_real_param(Model, "ef", 0.85)?;
    let mut device = card.setup(300.15, &[0, 1, 2, 3], 4)?;
    let bias = [0.8, gate, 0., 0.];
    let mut values = Vec::new();
    for (analysis, time, v) in [
        (ANALYSIS_DC, 0., bias),
        (ANALYSIS_AC, 0., bias),
        (ANALYSIS_TRAN, 1e-9, [0.75, gate + 0.1, 0., 0.]),
    ] {
        let stamp = device.eval(&v, time, analysis)?;
        assert!(stamp.f[0] > 0.);
        for slice in [stamp.f, stamp.q, stamp.jr, stamp.jq] {
            assert!(slice.iter().any(|&x| x != 0.));
            values.extend_from_slice(slice);
        }
    }
    noise::record(&mut device, &bias, &mut values)?;
    assert!(values.iter().all(|v| v.is_finite()));
    Ok(values.into_iter().map(f64::to_bits).collect())
}

fn load_berkeley() -> Result<Option<Arc<OsdiLibrary>>> {
    let Some(path) = berkeley::library() else {
        return Ok(None);
    };
    // SAFETY: built from the digest-checked sources with the local wrapper.
    let lib = unsafe { OsdiLibrary::load(path)? };
    Ok(Some(lib))
}

#[test]
fn grounded_drain_qualifies_both_mos_polarities() -> Result<()> {
    use zams_osdi::abi::GROUND;
    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    // Exercise grounded, source-tied and independent bulk terminals.
    for sign in [1, -1] {
        for body in [GROUND, 1, 2] {
            for temperature in [233.15, 300.15, 398.15] {
                for w in [0.5e-6, 1e-6, 2e-6, 5e-6, 10e-6] {
                    for l in [0.18e-6, 0.5e-6, 1e-6] {
                        let mut card = lib.instance("bsim4_ecl")?;
                        card.set_int_param(Model, "type", sign)?;
                        card.set_real_param(zams_osdi::ParamScope::Instance, "w", w)?;
                        card.set_real_param(zams_osdi::ParamScope::Instance, "l", l)?;
                        card.setup(temperature, &[GROUND, 0, 1, body], 3)?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn bsim4_ecl_dc_ac_tran_noise_1t_20t_zero_ulp() -> Result<()> {
    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    let gates = (0..20).map(|i| 0.9 + f64::from(i) * 0.02);
    let serial = gates
        .clone()
        .map(|v| measurements(&lib, v))
        .collect::<Result<Vec<_>>>()?;
    std::thread::scope(|scope| {
        let lib = &lib;
        let workers: Vec<_> = gates
            .map(|v| scope.spawn(move || measurements(lib, v)))
            .collect();
        for (worker, expected) in workers.into_iter().zip(serial) {
            assert_eq!(worker.join().unwrap()?, expected);
        }
        Ok(())
    })
}

fn limiter_trace(lib: &Arc<OsdiLibrary>) -> Result<Vec<u64>> {
    use zams_osdi::abi::{ENABLE_LIM, INIT_LIM};
    let mut device = lib.instance("bsim4_ecl")?.setup(300.15, &[0, 1, 2, 3], 4)?;
    let mut trace = vec![];
    for (i, v) in [
        [2., 9., 0., 1.],
        [9., 12., 0., 1.5],
        [-2., -3., 0., -8.],
        [-0.8, 1., 0., 0.],
    ]
    .into_iter()
    .enumerate()
    {
        let flags = ANALYSIS_TRAN | ENABLE_LIM | if i == 0 { INIT_LIM } else { 0 };
        let out = device.eval(&v, 0., flags)?;
        if i == 0 {
            assert!(out.limited);
        }
        trace.push(out.limited as u64);
        for slice in [
            out.f,
            out.q,
            out.jr,
            out.jq,
            out.lim_rhs_resist,
            out.lim_rhs_react,
        ] {
            trace.extend(slice.iter().map(|v| v.to_bits()));
        }
        trace.extend(device.snapshot().state_values().iter().map(|v| v.to_bits()));
    }
    Ok(trace)
}

#[test]
fn bsim4_ecl_o2_and_null_limiters_zero_ulp() -> Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let reference = path.with_file_name("reference.osdi");
    let build = std::process::Command::new("python3")
        .args([
            "-B",
            "-c",
            r#"
import sys, tempfile
from pathlib import Path
sys.path.insert(0, 'pdk')
from prepare_bsim4_ecl import build
root, dest = map(Path, sys.argv[1:])
with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
    build(root, dest, Path(tmp), optimize=("-O2",))
"#,
        ])
        .arg(osdi_dir::osdi_dir())
        .arg(&reference)
        .output()
        .unwrap();
    assert!(build.status.success(), "{build:?}");
    // Both objects come from the same pinned inputs. Only this test loads
    // the second object, so its callback table can be changed in isolation.
    let optimized = unsafe { OsdiLibrary::load(path)? };
    let baseline = unsafe { OsdiLibrary::load(&reference)? };
    for gate in [0.9, 1., 1.28] {
        assert_eq!(
            measurements(&baseline, gate)?,
            measurements(&optimized, gate)?
        );
    }
    let trace = limiter_trace(&optimized)?;
    assert_eq!(trace, limiter_trace(&baseline)?);
    unsafe {
        let native = libloading::Library::new(reference).unwrap();
        let table = native
            .get::<*mut zams_osdi::abi::OsdiLimFunction>(b"OSDI_LIM_TABLE")
            .unwrap();
        for i in 0..3 {
            (*table.add(i)).func_ptr = std::ptr::null_mut();
            assert_eq!(trace, limiter_trace(&baseline)?);
        }
    }
    Ok(())
}

#[test]
fn bsim4_ecl_gmin_stepping_and_compact_replay() -> Result<()> {
    use zams_osdi::abi::{ENABLE_LIM, INIT_LIM};
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let lib = unsafe { OsdiLibrary::load(path)? };
    assert_eq!(lib.version(), zams_osdi::AbiVersion::V0_4);
    for name in ["trnqsmod", "acnqsmod"] {
        for scope in [Model, zams_osdi::ParamScope::Instance] {
            let mut card = lib.instance("bsim4_ecl")?;
            card.set_int_param(scope, name, 1)?;
            assert!(card.setup(300.15, &[0, 1, 2, 3], 4).is_err());
        }
    }
    let mut a = lib.instance("bsim4_ecl")?.setup(300.15, &[0, 1, 2, 3], 4)?;
    assert!(a.stateless_instance());
    let v = [0.8, 1., 0., 0.];
    a.eval(&v, 0., ANALYSIS_DC | ENABLE_LIM | INIT_LIM)?;
    let image = a.snapshot();
    assert!(image.inst_bytes().is_empty());
    assert_eq!(
        size_of_val(image.state_values()) + size_of_val(image.prev_solve()),
        184
    );
    let compact = a.snapshot_states();
    assert!(compact.inst_bytes().is_empty() && compact.prev_solve().is_empty());
    assert_eq!(compact.state_values(), image.state_values());
    let mut branch = |gmin, snapshot| -> Result<_> {
        a.restore(snapshot)?;
        let out = a.eval_with_gmin(&v, 0., ANALYSIS_DC | ENABLE_LIM, gmin)?;
        let bits: Vec<_> = [
            out.f,
            out.q,
            out.jr,
            out.jq,
            out.lim_rhs_resist,
            out.lim_rhs_react,
        ]
        .into_iter()
        .flatten()
        .map(|v| v.to_bits())
        .collect();
        a.eval(&[-0.5, 0.2, 0., -1.], 0., ANALYSIS_DC)?;
        Ok(bits)
    };
    let nominal = branch(1e-12, &image)?;
    assert_ne!(nominal, branch(1e-5, &image)?);
    assert_eq!(nominal, branch(1e-12, &image)?);
    assert_eq!(nominal, branch(1e-12, &compact)?);
    a.restore(&compact)?;
    a.restore(&image)?;
    assert_eq!(a.snapshot().prev_solve(), image.prev_solve());
    Ok(())
}

#[test]
fn quasi_static_charge_and_tangent_do_not_depend_on_time() -> Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let lib = unsafe { OsdiLibrary::load(path)? };
    let mut device = lib.instance("bsim4_ecl")?.setup(300.15, &[0, 1, 2, 3], 4)?;
    assert!(!device.charge_may_depend_on_time());
    assert!(!device.stamp_may_depend_on_time());
    let mut sample = |v: &[f64], t| -> Result<Vec<u64>> {
        let out = device.eval_dae_with_gmin(v, t, ANALYSIS_TRAN, 1e-12, true)?;
        assert!(out.q.iter().any(|&v| v != 0.));
        assert!(out.jq.iter().any(|&v| v != 0.));
        Ok([out.f, out.q, out.jr, out.jq]
            .into_iter()
            .flatten()
            .map(|v| v.to_bits())
            .collect())
    };
    let bias = [0.8, 1., 0., 0.];
    let first = sample(&bias, 0.)?;
    assert_ne!(first, sample(&[0., 0.4, 0.8, 0.], 1e-10)?);
    assert_eq!(first, sample(&bias, 2e-10)?);
    Ok(())
}
