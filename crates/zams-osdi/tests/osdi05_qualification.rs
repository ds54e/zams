//! Offline qualification against the C ABI, including both 0.5 accept signatures.
#[path = "support/mock.rs"]
mod mock;

use std::mem::{offset_of, size_of};
use std::sync::Arc;
use zams_osdi::abi::*;
use zams_osdi::{AbiVersion, InstanceEvalOutput, OsdiArena, OsdiError, OsdiLibrary, Result};

fn fixture(flags: &[&str]) -> Result<Arc<OsdiLibrary>> {
    let dir = mock::build_dir();
    mock::compile(&dir, "mock_compat.c", "compat", flags, true);
    // SAFETY: the checked-in C fixtures use valid allocations even for malformed metadata.
    unsafe { OsdiLibrary::load(dir.join("compat.osdi")) }
}

#[test]
fn qualification_shares_only_seed_independent_setup() -> Result<()> {
    for dependent in [false, true] {
        let lib = fixture(if dependent { &["-DSEED_PROBE"] } else { &[] })?;
        let dir = mock::build_dir().join("certificates");
        let cache = zams_osdi::QualificationCache::with_disk_cache(&dir);
        let setup = |seed| -> Result<_> {
            let mut builder = lib.instance("resistor")?;
            builder.set_entity_seed(seed);
            builder.setup_cached(300., &[0, 1], 2, 300.15, 1e-12, &cache)
        };
        let first = setup(17)?;
        let second = setup(42)?;
        assert_eq!((first.entity_seed(), second.entity_seed()), (17, 42));
        assert_eq!(first.same_pure_setup(&second), !dependent);
        assert_eq!(
            std::ptr::eq(first.purity_report(), second.purity_report()),
            !dependent
        );
        assert_eq!(
            std::fs::read_dir(dir).unwrap().count(),
            if dependent { 2 } else { 1 }
        );
    }
    Ok(())
}

#[test]
fn seed_probe_is_specific_to_instance_settings_temperature_and_wiring() -> Result<()> {
    let lib = fixture(&["-DSIGMA_PROBE"])?;
    let cache = zams_osdi::QualificationCache::default();
    let setup = |seed, sigma, temperature, terminals: &[u32]| -> Result<_> {
        let mut builder = lib.instance("resistor")?;
        builder.set_entity_seed(seed);
        if let Some(value) = sigma {
            builder.set_real_param(zams_osdi::ParamScope::Instance, "sigma", value)?;
        }
        builder.setup_cached(temperature, terminals, 4, 300.15, 1e-12, &cache)
    };
    // Omitted sigma defaults to zero. Only this first setup was probed.
    let first = setup(17, None, 300., &[0, 1])?;
    let mut second = setup(42, Some(0.2), 300., &[0, 1])?;
    let mut third = setup(73, Some(0.2), 300., &[0, 1])?;
    assert!(!std::ptr::eq(first.purity_report(), second.purity_report()));
    assert!(!std::ptr::eq(second.purity_report(), third.purity_report()));
    assert!(!second.same_pure_setup(&third));
    assert_ne!(
        second.eval(&[1., 0.], 0., ANALYSIS_DC)?.f[0],
        third.eval(&[1., 0.], 0., ANALYSIS_DC)?.f[0]
    );
    for (temperature, pins) in [(301., [0, 1]), (300., [2, 3])] {
        let a = setup(17, None, temperature, &pins)?;
        let b = setup(42, None, temperature, &pins)?;
        assert!(!std::ptr::eq(a.purity_report(), b.purity_report()));
    }
    let repeat = setup(42, None, 300., &[0, 1])?;
    assert!(std::ptr::eq(first.purity_report(), repeat.purity_report()));
    Ok(())
}

#[test]
fn vbic_internal_thermal_wire_does_not_increase_native_terminal_count() -> Result<()> {
    let lib = fixture(&["-DVBIC_TERMINAL_PROBE"])?;
    // The mock fails setup if it sees more than four descriptor terminals.
    let arena = lib
        .instance("vbic13_4t")?
        .setup(300., &[0, 1, 2, 3, 7], 8)?;
    assert_eq!(arena.scatter().local_to_external, [0, 1, 2, 3, 7]);
    Ok(())
}

#[test]
fn stateful_osdi_accept_or_initial_step_precludes_memoryless_shooting() -> Result<()> {
    for flag in ["-DACCEPT_PROBE", "-DFLAGS=4"] {
        let lib = fixture(&["-DSTRIDE=400", "-DACCEPT_STATE", flag])?;
        let a = lib.instance("resistor_2")?.setup(300., &[0, 1], 2)?;
        assert_eq!(a.num_states(), 1);
        assert_ne!(a.has_accept(), a.has_events());
        let report = a.purity_report();
        assert!(report.repeatable && report.bias_independent);
        assert!(!report.unlimited_memoryless, "{flag}");
    }
    Ok(())
}

#[test]
fn descriptor_stride_dispatches_the_correct_jacobian_and_accept_abi() -> Result<()> {
    assert_eq!(offset_of!(OsdiInitInfo05, entity_seed), 16);
    assert_eq!(offset_of!(OsdiSimInfo05, dt), 72);
    assert_eq!(offset_of!(OsdiDescriptor05, module_flags), 344);
    assert_eq!(offset_of!(OsdiDescriptor05Values, jacobian_values), 360);
    assert_eq!(offset_of!(OsdiDescriptor05Accept, accept), 368);
    assert_eq!(offset_of!(OsdiDescriptor05Ext, accept), 368);
    assert_eq!(offset_of!(OsdiDescriptor05Ext, discontinuity_offset), 392);

    for (stride, rust_size) in [
        (360, size_of::<OsdiDescriptor05>()),
        (368, size_of::<OsdiDescriptor05Values>()),
        (376, size_of::<OsdiDescriptor05Accept>()),
        (400, size_of::<OsdiDescriptor05Ext>()),
    ] {
        assert_eq!(rust_size, stride);
        let define = format!("-DSTRIDE={stride}");
        let mut flags = vec![define.as_str(), "-DFLAGS=17"];
        if stride >= 368 {
            flags.extend(["-DDIRECT_VALUES", "-DDIRECT_CHARGE"]);
        }
        if stride >= 376 {
            flags.extend(["-DSTEP_PROBE", "-DACCEPT_PROBE"]);
        }
        let lib = fixture(&flags)?;
        assert_eq!(lib.version(), AbiVersion::V0_5);
        let rows = lib.model_info().collect::<Vec<_>>();
        assert_eq!(rows.len(), if stride == 360 { 1 } else { 2 });
        for (i, row) in rows.iter().enumerate() {
            let last = i + 1 == rows.len();
            assert_eq!(row.name, ["resistor", "resistor_2"][i]);
            assert_eq!(row.descriptor_size, stride);
            assert_eq!(row.uses_abstime, last);
            let mut a = lib.instance(row.name)?.setup(300., &[0, 1], 2)?;
            let accept = last && stride >= 376;
            assert_eq!(a.has_accept(), accept);
            assert_eq!(
                a.module_flags(),
                if last {
                    MODULEFLAG_COMPACT | MODULEFLAG_ABSTIME
                } else {
                    0
                }
            );
            let dc = a.eval(&[1., 0.], 0., ANALYSIS_DC)?;
            assert_eq!(dc.f, [0.001, -0.001]);
            assert_eq!(dc.bound_step, None);
            a.set_transient_origin(Some(1.))?;
            let out = a.eval(&[1., 0.], 1.125, ANALYSIS_TRAN)?;
            assert_eq!(out.jr, [0.001, -0.001, -0.001, 0.001]);
            if stride >= 368 {
                assert_eq!(out.q, [1e-12, -1e-12]);
                assert_eq!(out.jq, [1e-12, -1e-12, -1e-12, 1e-12]);
            }
            a.accept_step(1.125)?;
            a.set_transient_origin(Some(1.125))?;
            let next = a.eval(&[0.; 2], 1.25, ANALYSIS_TRAN)?;
            assert_eq!(next.f[0], if accept { -0.001125 } else { 0. });
        }
    }
    Ok(())
}

#[test]
fn abstime_and_bound_step_are_read_on_each_transient_evaluation() -> Result<()> {
    // mock_compat reserves 'bound' for noise. Advertise its unused rd slot
    // instead, and install the wrapper through the platform's single initializer.
    let dir = mock::build_dir();
    let source = dir.join("bounds.c");
    std::fs::write(
        &source,
        r#"
#include "exports.h"
static void install(void);
MOCK_INIT(init_bounds) { install(); }
#undef MOCK_INIT
#define MOCK_INIT(name) static void name(void)
#define TIME_DEPENDENT
#define FLAGS 1
#include "mock_compat.c"

static uint32_t bounded(void *h, void *i, void *m, OsdiSimInfo *s) {
    uint32_t ret = eval05(h, i, m, s);
    double t = s->abstime;
    ((Instance *)i)->rd = t == 0. ? INFINITY : t == 2. ? 0. :
        t == 3. ? -1. : t == 4. ? NAN : t / 8.;
    return ret;
}
static void install(void) {
    init_compat();
    OsdiDescriptor d;
    memcpy(&d, OSDI_DESCRIPTORS[0].prefix, PREFIX_SIZE);
    d.bound_step_offset = OFF(rd);
    d.eval = bounded;
    memcpy(OSDI_DESCRIPTORS[0].prefix, &d, PREFIX_SIZE);
}
"#,
    )
    .unwrap();
    mock::compile(&dir, source.to_str().unwrap(), "bounds", &[], true);
    // SAFETY: the wrapper writes a declared, aligned double in the fixture instance.
    let lib = unsafe { OsdiLibrary::load(dir.join("bounds.osdi"))? };
    assert_eq!(lib.version(), AbiVersion::V0_5);
    let mut a = lib.instance("resistor")?.setup(300., &[0, 1], 2)?;
    assert!(a.model_uses_abstime());
    assert!(!a.purity_report().periodic_memoryless());
    let dc = a.eval(&[1., 0.], 0., ANALYSIS_DC)?;
    assert_eq!(dc.bound_step, None);
    assert_eq!(dc.f[0], 0.001);
    for t in [0.25, 0.5, 0.125] {
        let out = a.eval(&[1., 0.], t, ANALYSIS_TRAN)?;
        assert_eq!(out.bound_step, Some(t / 8.));
        assert_eq!(out.f, [0.001 + t, -(0.001 + t)]);
    }
    let saved = a.snapshot();
    for t in [2., 3., 4.] {
        assert_eq!(
            a.eval(&[0.; 2], t, ANALYSIS_TRAN).unwrap_err(),
            OsdiError::InvalidDescriptor("nonpositive or NaN bound_step".into())
        );
        a.restore(&saved)?;
        assert_eq!(a.get_opvar("current")?, 0.126);
    }
    Ok(())
}

fn image_bits(a: &OsdiArena) -> Vec<u64> {
    let image = a.snapshot();
    // Only compare initialized values. Private bytes can contain C padding.
    assert!(!image.inst_bytes().is_empty());
    image
        .state_values()
        .iter()
        .chain(image.prev_solve())
        .map(|x| x.to_bits())
        .collect()
}

fn trial_trace(lib: &Arc<OsdiLibrary>, lane: usize) -> Result<Vec<u64>> {
    let mut a = lib.instance("resistor_2")?.setup(300., &[0, 1], 2)?;
    let dt = (lane + 1) as f64 / 256.;
    let bias = [lane as f64 / 32., -0.];
    a.set_transient_origin(Some(0.))?;
    let mut trace = mock::fingerprint(a.eval(&bias, dt, ANALYSIS_TRAN)?);
    let pending = a.snapshot_states();
    assert_eq!(pending.state_values(), [dt]);
    let before = image_bits(&a);
    a.accept_step(dt)?;
    assert_eq!(a.state_slice(), [1. + dt]);
    let accepted = a.snapshot();
    let after = image_bits(&a);
    assert_ne!(before, after);
    a.set_transient_origin(Some(dt))?;
    let end = dt + 0.0625;
    let advance = |a: &mut OsdiArena| -> Result<_> {
        let out = a.eval(&[0.; 2], end, ANALYSIS_TRAN)?;
        assert_eq!(out.f, [-0.0010625, 0.0010625]);
        let mut bits = mock::fingerprint(out);
        a.accept_step(end)?;
        assert_eq!(a.state_slice(), [2. + end]);
        bits.extend(image_bits(a));
        Ok(bits)
    };
    let reference = advance(&mut a)?;

    // Reject a valid speculative endpoint, then trigger the C callback's
    // fatal path which deliberately poisons its private accept counter.
    a.restore(&accepted)?;
    a.eval(&[1., 0.], dt + 0.25, ANALYSIS_TRAN)?;
    a.restore(&accepted)?;
    assert!(a.accept_step(dt + 0.25).is_err());
    assert_eq!(image_bits(&a), after);
    assert_eq!(
        a.eval(&bias, dt + 0.5, ANALYSIS_TRAN).unwrap_err(),
        OsdiError::EvalFailed {
            flags: EVAL_RET_FLAG_FATAL
        }
    );
    assert!(a.accept_step(dt + 0.5).is_err());
    a.restore(&accepted)?;
    assert_eq!(a.snapshot().epoch(), accepted.epoch());
    assert_eq!(advance(&mut a)?, reference);

    // Restore the pending callback, including its original dt and both state
    // buffers, after changing the solver's transient origin.
    a.restore(&pending)?;
    assert_eq!(a.snapshot().epoch(), pending.epoch());
    assert_eq!(image_bits(&a), before);
    assert!(a.accept_step(end).is_err());
    a.accept_step(dt)?;
    assert!(a.accept_step(dt).is_err());
    assert_eq!(image_bits(&a), after);
    assert_eq!(advance(&mut a)?, reference);
    trace.extend(before);
    trace.extend(after);
    trace.extend(reference);
    Ok(trace)
}

#[test]
fn pending_accepted_and_rejected_images_replay_at_one_and_eight_threads_zero_ulp() -> Result<()> {
    let lib = fixture(&[
        "-DSTRIDE=400",
        "-DSTEP_PROBE",
        "-DACCEPT_PROBE",
        "-DACCEPT_STATE",
        "-DDIRECT_VALUES",
        "-DDIRECT_CHARGE",
    ])?;
    let run = |workers: usize| {
        std::thread::scope(|scope| {
            let lib = &lib;
            let handles: Vec<_> = (0..workers)
                .map(|w| {
                    scope.spawn(move || {
                        (w * 32 / workers..(w + 1) * 32 / workers)
                            .map(|lane| trial_trace(lib, lane))
                            .collect::<Result<Vec<_>>>()
                    })
                })
                .collect();
            let mut traces = Vec::new();
            for handle in handles {
                traces.extend(handle.join().unwrap()?);
            }
            Ok::<_, OsdiError>(traces)
        })
    };
    assert_eq!(run(1)?, run(8)?);
    Ok(())
}

#[test]
fn malformed_headers_and_corrupted_descriptor_tails_fail_closed() {
    let rejected = |flags: &[&str]| fixture(flags).err().expect("accepted invalid OSDI library");
    assert_eq!(
        rejected(&["-DMISSING_SIZE"]),
        OsdiError::MissingSymbol("OSDI_DESCRIPTOR_SIZE")
    );
    assert_eq!(rejected(&["-DEMPTY_ARRAY"]), OsdiError::NullDescriptor);
    for stride in [359, 377, 408] {
        let err = rejected(&[&format!("-DBAD_SIZE={stride}")]);
        assert!(
            matches!(&err, OsdiError::LayoutMismatch(msg) if msg.contains(&format!("descriptor size {stride}"))),
            "{err}"
        );
    }
    // Corrupt only the second descriptor. A valid prefix must never cause a
    // partially usable library to escape validation.
    for (flag, expected) in [
        (
            "-DBAD_VALUE_KIND",
            OsdiError::InvalidDescriptor("invalid jacobian_values flags".into()),
        ),
        (
            "-DMISSING_VALUE",
            OsdiError::InvalidDescriptor("inconsistent jacobian_values contribution".into()),
        ),
        (
            "-DBAD_VALUE_OFFSET",
            OsdiError::LayoutMismatch("overlapping control fields".into()),
        ),
        (
            "-DTRANSITION",
            OsdiError::UnsupportedFeature("transition".into()),
        ),
        (
            "-DDISCONTINUITY",
            OsdiError::UnsupportedFeature("discontinuity".into()),
        ),
    ] {
        assert_eq!(
            rejected(&["-DSTRIDE=400", "-DDIRECT_VALUES", flag]),
            expected,
            "{flag}"
        );
    }
    assert_eq!(
        rejected(&["-DSTRIDE=376", "-DBAD_NODE"]),
        OsdiError::InvalidNodeIndex { index: 2, count: 2 }
    );
}
