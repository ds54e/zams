// SPDX-License-Identifier: Apache-2.0 OR MIT
//! Exercise the compiled Berkeley descriptor directly, without a solver dependency.
#[path = "support/bsim4_ecl.rs"]
mod berkeley;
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

#[test]
fn bsim4_ecl_dc_ac_tran_noise_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    // SAFETY: built from the digest-checked sources with the local wrapper.
    let lib = unsafe { OsdiLibrary::load(path)? };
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
