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
        if analysis == ANALYSIS_TRAN {
            // Also compare the solver paths that omit CALC_OP and CALC_NOISE.
            for jac in [true, false] {
                let out = device.eval_dae_with_gmin(&v, time, analysis, 1e-12, jac)?;
                values.extend_from_slice(out.f);
                values.extend_from_slice(out.q);
                if jac {
                    values.extend_from_slice(out.jr);
                    values.extend_from_slice(out.jq);
                }
            }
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
fn bsim4_ecl_drain_tied_to_bulk_qualifies() -> Result<()> {
    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    let mut card = lib.instance("bsim4_ecl")?;
    card.set_int_param(Model, "capmod", 2)?;
    card.set_real_param(Model, "xpart", 0.)?;
    card.setup(300.15, &[0, 1, 2, 0], 3)?.qualify()
}

#[test]
fn bsim4_ecl_clamped_newton_repeats_from_the_same_limiter_inputs() -> Result<()> {
    use zams_osdi::{PurityReport, abi::ENABLE_LIM};
    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    let mut device = lib.instance("bsim4_ecl")?.setup(300.15, &[0, 1, 2, 3], 4)?;
    assert!(device.stateless_instance() && !device.stamp_may_depend_on_time());
    let zero = [0.; 4];
    device.eval(&zero, 0., ANALYSIS_DC)?;
    let start = device.snapshot();
    for bias in [[0.6, 1.8, 0., 0.], [0.6, 0., 0., 0.9]] {
        let flags = ANALYSIS_DC | ENABLE_LIM;
        assert!(device.eval(&bias, 0., flags)?.limited);
        let first = device.snapshot();
        device.eval(&bias, 0., flags)?;
        assert_ne!(device.state_slice(), first.state_values());
        device.restore(&start)?;
        let report = PurityReport::probe_at(&mut device, &bias, &zero, 1e-9)?;
        assert_eq!(report.num_states, 12);
        assert!(report.periodic_memoryless() && report.time_independent);
        assert!(report.repeatable && report.limiter_replays, "{report:?}");
        assert!(!report.bias_independent);
        assert_eq!(device.state_slice(), start.state_values());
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

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
fn check_x86_isa(path: &std::path::Path, march: &str) {
    // Only the original archive build ships both dispatched kernels.
    let portable = march == "x86-64";
    let dump = std::process::Command::new("objdump")
        .args(["-d", "-w"])
        .arg(path)
        .env("LC_ALL", "C")
        .output();
    if let Err(e) = &dump
        && e.kind() == std::io::ErrorKind::NotFound
    {
        eprintln!("objdump unavailable, skipping ISA inspection");
        return;
    }
    let dump = dump.unwrap();
    assert!(dump.status.success());
    let (mut vex, mut evex) = (false, false);
    let mut symbol = "";
    let text = String::from_utf8_lossy(&dump.stdout);
    for line in text.lines() {
        if let Some((_, name)) = line.strip_suffix(">:").and_then(|s| s.split_once('<')) {
            symbol = name;
            continue;
        }
        let Some((addr, insn)) = line.trim_start().split_once(':') else {
            continue;
        };
        if !addr.bytes().all(|b| b.is_ascii_hexdigit()) {
            continue;
        }
        match insn
            .split_ascii_whitespace()
            .find(|b| !matches!(*b, "26" | "2e" | "36" | "3e" | "64" | "65" | "67"))
        {
            Some("c4" | "c5") => vex = true,
            Some("62") => {
                assert!(!portable || symbol.ends_with("_avx512"), "{symbol}: {line}");
                evex = true;
            }
            _ => continue,
        }
        assert!(
            !portable || symbol.ends_with("_avx2") || symbol.ends_with("_avx512"),
            "{symbol}: {line}"
        );
        assert!(!insn.contains("vfm") && !insn.contains("vfnm"), "{line}");
    }
    assert_eq!((vex, evex), (march != "x86-64-v2", portable), "{march}");
}

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
#[test]
fn bsim4_ecl_baseline_vs_v3_zero_ulp() -> Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    // Never load a forced v3 object on a host with missing or masked features.
    let detect = berkeley::python()
        .current_dir("pdk")
        .args([
            "-B",
            "-c",
            "from prepare_bsim4_ecl import host_march; print(host_march())",
        ])
        .output()
        .unwrap();
    assert!(detect.status.success(), "{detect:?}");
    let build = |march: &str| {
        let dest = path.with_file_name(format!("{march}.osdi"));
        let output = berkeley::python()
            .args(["-B", "pdk/prepare_bsim4_ecl.py", "--march", march])
            .arg(osdi_dir::osdi_dir())
            .arg(&dest)
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        check_x86_isa(&dest, march);
        // SAFETY: both objects are built locally from the pinned Berkeley inputs.
        unsafe { OsdiLibrary::load(dest) }
    };
    let baseline = build("x86-64")?;
    check_x86_isa(&path, "x86-64-v2");
    let fast = path.with_extension("x86-64-v3.osdi");
    check_x86_isa(&fast, "x86-64-v3");
    if detect.stdout == b"x86-64\n" {
        return Ok(());
    }
    assert_eq!(detect.stdout, b"x86-64-v3\n");
    let v3 = build("x86-64-v3")?;
    assert_eq!(
        OsdiLibrary::file_sha256(&path).unwrap(),
        v3.sha256().unwrap()
    );
    assert_eq!(load_berkeley()?.unwrap().sha256(), v3.sha256());
    for gate in [0.9, 1., 1.28] {
        assert_eq!(measurements(&baseline, gate)?, measurements(&v3, gate)?);
    }
    assert_eq!(limiter_trace(&baseline)?, limiter_trace(&v3)?);
    Ok(())
}

#[test]
fn bsim4_ecl_o2_and_null_limiters_zero_ulp() -> Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let reference = path.with_file_name("reference.osdi");
    let mut command = berkeley::python();
    command.args(["-B", "pdk/prepare_bsim4_ecl.py"]);
    // Keep the oracle a single image so the direct limiter edits below
    // address the same mapping as the OSDI loader.
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    command.args(["--march", "x86-64-v2"]);
    let build = command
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

#[test]
fn sky130_batch_residual_opt_in_preserves_charge_and_limiter_history() -> Result<()> {
    use zams_osdi::{MappedStamp, OsdiArena, abi::ENABLE_LIM};
    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    let setup = || {
        let mut card = lib.instance("bsim4_ecl")?;
        card.set_int_param(Model, "rbodymod", 1)?;
        card.setup(300.15, &[0, 1, 2, 3], 4)
    };
    let mut scalar = setup()?;
    let mut batch = [setup()?];
    let rows = [0, 1, 2, 3, 4, 5, 6];
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let mut rounded = false;
    for i in -8..=8 {
        let d = f64::from(i) * 0.125;
        let v = [d, 0.9 + d * 0.35, 0., -0.1, -0.09, -0.1, -0.12];
        for flags in [ANALYSIS_TRAN, ANALYSIS_TRAN | ENABLE_LIM] {
            let stamp = MappedStamp::Residual;
            let reference = scalar.eval_mapped_stamp(&v, &rows, 0., flags, 1e-12, stamp)?;
            OsdiArena::eval_mapped_batch_with_native(
                &mut batch,
                &v,
                std::iter::once(rows.as_slice()),
                0.,
                flags,
                1e-12,
                stamp,
                true,
                |out| {
                    assert!(!out.limited && !reference.limited);
                    assert!(out.jr.is_empty() && out.jq.is_empty());
                    assert_eq!(bits(out.q), bits(reference.q));
                    for (&a, &b) in out.f.iter().zip(reference.f) {
                        assert!((a - b).abs() <= 1e-15_f64.max(1e-13 * b.abs()));
                        rounded |= a.to_bits() != b.to_bits();
                    }
                },
            )?;
            assert_eq!(
                bits(scalar.snapshot().state_values()),
                bits(batch[0].snapshot().state_values())
            );
        }
    }
    let enabled = std::env::var_os("ZAMS_BSIM4_FAST_RESIDUAL").is_some_and(|v| v == "1");
    assert_eq!(rounded, enabled);
    Ok(())
}

#[test]
fn bsim4_ecl_native_batch_matches_scalar_at_one_and_twenty_threads() -> Result<()> {
    use zams_osdi::abi::{ANALYSIS_STATIC, ENABLE_LIM, INIT_LIM};
    use zams_osdi::{InstanceEvalOutput, MappedStamp, OsdiArena};
    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    let trace = |index: usize, batch: bool, count: usize| -> Result<Vec<u64>> {
        let mut devices = lib
            .instances(&vec!["bsim4_ecl"; count])?
            .into_iter()
            .enumerate()
            .map(|(i, mut b)| {
                b.set_real_param(zams_osdi::ParamScope::Instance, "w", (i + 1) as f64 * 1e-6)?;
                b.setup(300.15, &[0, 1, 2, 3], 4)
            })
            .collect::<Result<Vec<_>>>()?;
        let x = [0.8, 0.9 + index as f64 * 0.02, -0., 0., 2.];
        let rows: Vec<_> = [[0, 1, 2, 3], [2, 1, 0, 3], [0, 4, 3, 2]]
            .into_iter()
            .cycle()
            .take(count)
            .collect();
        let mut bits = Vec::new();
        for (flags, stamp) in [
            (
                ANALYSIS_DC | ANALYSIS_STATIC | ENABLE_LIM | INIT_LIM,
                MappedStamp::Newton,
            ),
            (ANALYSIS_TRAN | ENABLE_LIM, MappedStamp::Transient(1e9)),
            (ANALYSIS_TRAN, MappedStamp::Residual),
            (ANALYSIS_AC, MappedStamp::Newton),
        ] {
            let mut record = |out: InstanceEvalOutput<'_>| {
                bits.push(out.limited as u64);
                for slice in [
                    out.f,
                    out.q,
                    out.jr,
                    out.jq,
                    out.lim_rhs_resist,
                    out.lim_rhs_react,
                ] {
                    bits.extend(slice.iter().map(|v| v.to_bits()));
                }
            };
            if batch {
                OsdiArena::eval_mapped_batch_with_native(
                    &mut devices,
                    &x,
                    rows.iter().map(|r| &r[..]),
                    1e-9,
                    flags,
                    1e-6,
                    stamp,
                    true,
                    record,
                )?;
            } else {
                for (a, r) in devices.iter_mut().zip(&rows) {
                    record(a.eval_mapped_stamp(&x, r, 1e-9, flags, 1e-6, stamp)?);
                }
            }
            for a in &devices {
                let image = a.snapshot();
                bits.extend(
                    image
                        .state_values()
                        .iter()
                        .chain(image.prev_solve())
                        .map(|v| v.to_bits()),
                );
            }
        }
        Ok(bits)
    };
    // Full chunks, a one-lane tail and a partial final chunk.
    for count in [0, 1, 16, 17, 32, 33, 35] {
        assert_eq!(
            trace(0, true, count)?,
            trace(0, false, count)?,
            "count {count}"
        );
    }
    let reference = (0..20)
        .map(|i| trace(i, false, 3))
        .collect::<Result<Vec<_>>>()?;
    for (i, expected) in reference.iter().enumerate() {
        assert_eq!(&trace(i, true, 3)?, expected);
    }
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..20)
            .map(|i| scope.spawn(move || trace(i, true, 3)))
            .collect();
        for (worker, expected) in workers.into_iter().zip(reference) {
            assert_eq!(worker.join().unwrap()?, expected);
        }
        Ok(())
    })
}

#[test]
fn shared_bsim4_model_back_to_back_dc_tran_ac_noise_matches_fresh_devices() -> Result<()> {
    use std::sync::Barrier;
    use zams_osdi::{OsdiArena, ParamScope::Instance, abi::ANALYSIS_NOISE};

    let Some(lib) = load_berkeley()? else {
        return Ok(());
    };
    let build = |i: usize| {
        let mut b = lib.instance("bsim4_ecl")?;
        b.set_int_param(Model, "tnoimod", 2)?;
        b.set_int_param(Model, "fnoimod", 0)?;
        b.set_real_param(Model, "kf", 1e-25)?;
        b.set_real_param(Instance, "w", (1. + i as f64) * 1e-6)?;
        b.set_real_param(Instance, "l", [0.5e-6, 1e-6][i % 2])?;
        b.setup(250.15 + 15. * i as f64, &[0, 1, 2, 3], 4)
    };
    let sample = |a: &mut OsdiArena, reverse: bool, analysis| -> Result<Vec<u64>> {
        let bias = if reverse {
            [-0., 1.1, 0.7, -0.1]
        } else {
            [0.8, 1., 0., 0.]
        };
        let mut values = Vec::new();
        if analysis == ANALYSIS_NOISE {
            let before = a.snapshot();
            let grid = [1., 1e3, 1e9];
            let tape = a.noise_tape(&bias, &grid)?;
            let pair = tape.drain_gate.unwrap();
            assert_eq!(
                (pair.drain, pair.source),
                if reverse { (2, 0) } else { (0, 2) }
            );
            values.extend([pair.drain_amplitude, pair.gate_amplitude, pair.tau]);
            for i in 0..grid.len() {
                let row = tape.densities(i).unwrap();
                assert!(row[tape.model_flicker.unwrap()] > 0.);
                values.extend_from_slice(row);
            }
            let after = a.snapshot();
            assert_eq!(before.epoch(), after.epoch());
            for (saved, restored) in [
                (before.prev_solve(), after.prev_solve()),
                (before.state_values(), after.state_values()),
            ] {
                assert!(
                    saved
                        .iter()
                        .map(|v| v.to_bits())
                        .eq(restored.iter().map(|v| v.to_bits()))
                );
            }
        } else {
            let time = if analysis == ANALYSIS_TRAN { 1e-9 } else { 0. };
            let out = a.eval(&bias, time, analysis)?;
            assert!(!out.limited);
            for slice in [
                out.f,
                out.q,
                out.jr,
                out.jq,
                out.lim_rhs_resist,
                out.lim_rhs_react,
            ] {
                values.extend_from_slice(slice);
            }
            for name in ["id", "gm", "cgg", "corl_mode"] {
                values.push(a.get_opvar(name)?);
            }
            values.extend_from_slice(a.snapshot().state_values());
        }
        assert!(values.iter().all(|v| v.is_finite()));
        Ok(values.into_iter().map(f64::to_bits).collect())
    };

    // Establish each reference with no other device alive on this card.
    const WORKERS: usize = 8;
    let sequence: Vec<_> = [false, true]
        .into_iter()
        .flat_map(|reverse| {
            [ANALYSIS_DC, ANALYSIS_TRAN, ANALYSIS_AC, ANALYSIS_NOISE]
                .map(|analysis| (reverse, analysis))
        })
        .collect();
    let mut references = Vec::new();
    for i in 0..WORKERS {
        let mut trace = Vec::new();
        for &(reverse, analysis) in &sequence {
            trace.push(sample(&mut build(i)?, reverse, analysis)?);
        }
        references.push(trace);
    }
    assert_ne!(references[0], references[1]);

    let anchor = build(0)?;
    let shared = anchor.configured_model();
    let start = Barrier::new(WORKERS);
    std::thread::scope(|scope| {
        let mut jobs = Vec::new();
        for (i, expected) in references.into_iter().enumerate() {
            let (start, sequence) = (&start, &sequence);
            jobs.push(scope.spawn(move || -> Result<()> {
                start.wait();
                let mut device = build(i)?;
                assert!(Arc::ptr_eq(shared, device.configured_model()));
                for _ in 0..8 {
                    for (&(reverse, analysis), reference) in sequence.iter().zip(&expected) {
                        assert_eq!(
                            &sample(&mut device, reverse, analysis)?,
                            reference,
                            "device {i}, reverse {reverse}, analysis {analysis}"
                        );
                    }
                }
                Ok(())
            }));
        }
        for job in jobs {
            job.join().unwrap()?;
        }
        Ok(())
    })
}
