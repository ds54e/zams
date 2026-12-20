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
