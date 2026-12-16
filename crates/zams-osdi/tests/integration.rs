#[path = "support/bsim4_ecl.rs"]
mod berkeley;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Arc, OnceLock};
use zams_osdi::abi::*;
use zams_osdi::{
    AbiVersion, InstanceBuilder, InstanceEvalOutput, MappedStamp, OsdiArena, OsdiError,
    OsdiLibrary, OsdiStateSnapshot, ParamScope::*, Purity, PurityReport, SlotClass,
};

#[path = "support/layout.rs"]
mod layout;

#[path = "support/mock.rs"]
mod mock;
use mock::{fingerprint, gcc};

struct Fixtures(PathBuf);
fn fixtures() -> &'static Fixtures {
    static BUILT: OnceLock<Fixtures> = OnceLock::new();
    BUILT.get_or_init(|| {
        let dir = mock::build_dir();
        gcc(
            &dir,
            "mock_resistor.c",
            "snapshot_offsets",
            &["-DREPORT_SNAPSHOT_FIELDS"],
            false,
        );
        for (out, flag) in [
            ("wrong_c", "-DWRONG_C"),
            ("arity", "-DWRONG_LIMIT_ARITY"),
            ("lim_len", "-DMISSING_LIMIT_LEN"),
        ] {
            gcc(&dir, "mock_diode.c", out, &[flag], true);
        }
        gcc(
            &dir,
            "mock_domains.c",
            "electrical_names",
            &["-DELECTRICAL_PORT_NAMES"],
            true,
        );
        for name in ["resistor", "diode", "mos4", "domains"] {
            gcc(&dir, &format!("mock_{name}.c"), name, &[], true)
        }
        for (out, flag) in [
            ("wrong_g", "-DWRONG_G"),
            ("wrong_residual", "-DWRONG_RESIDUAL"),
            ("card_wrong_g", "-DCARD_WRONG_G"),
            ("constant_charge", "-DCONSTANT_CHARGE"),
            ("small_charge", "-DMISSING_CHARGE_RETURN"),
            ("transient_history", "-DTRANSIENT_HISTORY"),
            ("limited_transient_history", "-DLIMITED_TRANSIENT_HISTORY"),
            ("high_bias_history", "-DHIGH_BIAS_HISTORY"),
            ("eval_flags", "-DREPORT_EVAL_FLAGS"),
            ("time_dependent", "-DTIME_DEPENDENT"),
            ("time_step_history", "-DTIME_STEP_HISTORY"),
        ] {
            gcc(&dir, "mock_resistor.c", out, &[flag], true);
        }
        gcc(&dir, "mock_resistor.c", "v4", &["-DVERSION_04"], true);
        for (out, flags) in [
            (
                "flat_flow",
                vec!["-DVERSION_04", "-DCOLORED_FLOW", "-DFLAT_FLOW_FD"],
            ),
            ("zero_flicker", vec!["-DVERSION_04", "-DZERO_COLORED_PSD"]),
            ("band_colored", vec!["-DVERSION_04", "-DBAND_COLORED_PSD"]),
            ("colored_flow", vec!["-DVERSION_04", "-DCOLORED_FLOW"]),
            (
                "wrong_noise_transfer",
                vec!["-DVERSION_04", "-DCOLORED_FLOW", "-DWRONG_G"],
            ),
            (
                "wrong_noise_fd",
                vec!["-DVERSION_04", "-DCOLORED_FLOW", "-DWRONG_FLOW_FD"],
            ),
        ] {
            gcc(&dir, "mock_resistor.c", out, &flags, true);
        }
        for (out, flag) in [
            ("zero_vsb", "-DZERO_VSB_ERROR"),
            ("certificate_faults", "-DCERTIFICATE_FAULTS"),
            ("active_n", "-DACTIVE_G_ERROR=1"),
            ("active_p", "-DACTIVE_G_ERROR=-1"),
        ] {
            gcc(&dir, "mock_mos4.c", out, &[flag], true);
        }
        for (out, flag) in [
            ("negative_noise", "-DBAD_COLORED_PSD"),
            ("nan_noise", "-DBAD_WHITE_PSD"),
        ] {
            gcc(&dir, "mock_resistor.c", out, &["-DVERSION_04", flag], true);
        }
        for (out, flag) in [
            ("null_units", "-DNULL_RESIDUAL_UNITS"),
            ("empty_units", "-DEMPTY_RESIDUAL_UNITS"),
            ("no_electrical_rows", "-DNO_ELECTRICAL_ROWS"),
            ("bad_version", "-DBAD_VERSION"),
            ("missing", "-DMISSING_DESCRIPTOR"),
            ("unresolved", "-DUNRESOLVED_SYMBOL"),
            ("charge", "-DNONCONSERVING"),
            ("offset", "-DBAD_OFFSET"),
            ("overlap", "-DBAD_OVERLAP"),
            ("node", "-DBAD_NODE"),
            ("null", "-DNULL_EVAL"),
            ("size", "-DWRONG_SIZE"),
        ] {
            gcc(&dir, "mock_bad_abi.c", out, &[flag], true);
        }
        for (out, flags) in [("layout3", &[][..]), ("layout4", &["-DVERSION_04"][..])] {
            gcc(&dir, "layout.c", out, flags, false)
        }
        Fixtures(dir)
    })
}
fn open(name: &str) -> zams_osdi::Result<Arc<OsdiLibrary>> {
    // These are the audited C fixtures built above. Their private state consists
    // only of initialized scalar values and the declared fixed pointer fields.
    unsafe { OsdiLibrary::load(fixtures().0.join(format!("{name}.osdi"))) }
}
fn builder(name: &str) -> InstanceBuilder {
    open(name).unwrap().instance(name).unwrap()
}

#[test]
fn bsim_versions_follow_the_descriptor_type() -> zams_osdi::Result<()> {
    let dir = mock::build_dir();
    for (model, dotted, numeric) in [("bsim3v3", "3.2.4", 3.24), ("bsim4va", "4.8.3", 4.83)] {
        let define = format!(r#"-DMODEL_NAME="{model}""#);
        for real in [true, false] {
            let mut flags = vec![define.as_str()];
            if real {
                flags.push("-DREAL_VERSION");
            }
            let name = format!("{model}-{real}");
            gcc(&dir, "mock_bsim.c", &name, &flags, true);
            // The fixture exposes the same card with either scalar version type.
            let lib = unsafe { OsdiLibrary::load(dir.join(format!("{name}.osdi")))? };
            let mut b = lib.instance(model)?;
            b.set_string_param(Model, "VERSION", dotted)?;
            if real {
                assert_eq!(b.get_real_param(Model, "version")?, numeric);
                b.set_string_param(Model, "version", "3.3.0")?;
                assert_eq!(b.get_real_param(Model, "version")?, 3.3);
                assert!(b.set_string_param(Model, "version", "3..4").is_err());
            } else {
                assert_eq!(b.get_string_param(Model, "version")?, dotted);
                b.set_param_numeric(Model, "version", numeric)?;
                assert_eq!(b.get_string_param(Model, "version")?, numeric.to_string());
                assert!(b.set_param_numeric(Model, "version", f64::NAN).is_err());
            }
        }
    }
    Ok(())
}

fn mos(rd: f64, mode: i32, term: &[u32]) -> OsdiArena {
    let mut b = builder("mos4");
    b.set_real_param(Instance, "rd", rd).unwrap();
    b.set_int_param(Instance, "stateful_mode", mode).unwrap();
    b.setup(300.15, term, 100).unwrap()
}

#[test]
fn c_abi_every_field_and_flag() {
    for (v4, name) in [(false, "layout3"), (true, "layout4")] {
        let out = Command::new(fixtures().0.join(name)).output().unwrap();
        assert!(out.status.success());
        assert_eq!(String::from_utf8(out.stdout).unwrap(), layout::expected(v4));
    }
}
#[test]
fn version_first_and_required_metadata() {
    for (name, want) in [
        (
            "bad_version",
            OsdiError::UnsupportedVersion {
                major: 99,
                minor: 0,
            },
        ),
        ("missing", OsdiError::MissingSymbol("OSDI_DESCRIPTORS")),
        ("null", OsdiError::InvalidDescriptor("null eval".into())),
        ("node", OsdiError::InvalidNodeIndex { index: 2, count: 2 }),
    ] {
        assert_eq!(open(name).err().unwrap(), want);
    }
    for name in ["size", "overlap", "offset"] {
        assert!(matches!(open(name), Err(OsdiError::LayoutMismatch(_))))
    }
}
#[cfg(unix)]
#[test]
fn unresolved_symbol_is_reported_at_load() {
    assert!(
        matches!(open("unresolved"), Err(OsdiError::LoadFailed(message))
        if message.contains("missing_runtime_symbol"))
    );
}

#[test]
fn v4_walks_full_descriptor_array() {
    let lib = open("v4").unwrap();
    assert_eq!(lib.version(), AbiVersion::V0_4);
    assert_eq!(
        lib.model_names().collect::<Vec<_>>(),
        ["resistor", "resistor_2"]
    );
    let mut a = lib
        .instance("resistor_2")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    assert_eq!(
        a.eval(&[1., 0.], 0., ANALYSIS_DC).unwrap().f,
        [0.001, -0.001]
    );
}

fn open_compat(name: &str, defines: &[&str]) -> zams_osdi::Result<Arc<OsdiLibrary>> {
    gcc(&fixtures().0, "mock_compat.c", name, defines, true);
    open(name)
}

#[test]
fn official_v4_abstime_outside_probe_window() {
    let lib = open_compat("official", &["-DMINOR=4", "-DSTRIDE=352", "-DFLAGS=1"]).unwrap();
    assert_eq!(lib.version(), AbiVersion::V0_4);
    let mut arena = lib
        .instance("resistor_2")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    assert!(arena.model_uses_abstime());
    assert_eq!(
        arena.noise_capability(),
        zams_osdi::NoiseCapability::Colored
    );
    for time in [0., 1e-9, 2e-9] {
        assert_eq!(
            arena.eval(&[1., 0.], time, ANALYSIS_TRAN).unwrap().f,
            [0.001, -0.001]
        );
    }
    let report = PurityReport::probe(&mut arena, 1e-9).unwrap();
    assert!(report.repeatable && report.bias_independent && report.snapshot_replays);
    assert!(!report.time_independent && !report.unlimited_pure && !report.periodic_memoryless());
    assert_eq!(
        arena.eval(&[1., 0.], 3e-9, ANALYSIS_TRAN).unwrap().f,
        [0.002, -0.002]
    );
}

#[test]
fn v5_strides_callbacks_and_per_model_flags() {
    for (name, stride, flags, uses_abstime) in [
        ("v5_single", "-DSTRIDE=360", "-DFLAGS=0", false),
        ("v5_compact", "-DSTRIDE=368", "-DFLAGS=16", false),
        ("v5_extended", "-DSTRIDE=400", "-DFLAGS=17", true),
    ] {
        let lib = open_compat(name, &[stride, flags]).unwrap();
        assert_eq!(lib.version(), AbiVersion::V0_5);
        let names = ["resistor", "resistor_2"];
        let expected = if name == "v5_single" {
            &names[..1]
        } else {
            &names[..]
        };
        assert_eq!(lib.model_names().collect::<Vec<_>>(), expected);
        for &model in expected {
            let mut arena = lib
                .instance(model)
                .unwrap()
                .setup(300., &[0, 1], 2)
                .unwrap();
            let timed = uses_abstime && model == "resistor_2";
            assert_eq!(arena.model_uses_abstime(), timed);
            assert_eq!(arena.purity_report().time_independent, !timed);
            assert_eq!(arena.purity_report().periodic_memoryless(), !timed);
            assert_eq!(
                arena.eval(&[1., 0.], 0., ANALYSIS_DC).unwrap().f,
                [0.001, -0.001]
            );
            assert_eq!(
                arena.noise_capability(),
                zams_osdi::NoiseCapability::Colored
            );
            let tape = arena.noise_tape(&[1., 0.], &[1.]).unwrap();
            assert_eq!(tape.densities(0).unwrap()[0], 1e-18);
        }
    }
}

#[test]
fn unsupported_descriptor_features_fail_closed() {
    for (name, flags, feature) in [
        ("v4_delay", ["-DMINOR=4", "-DABSDELAY"], "absdelay"),
        ("v5_delay", ["-DSTRIDE=360", "-DABSDELAY"], "absdelay"),
        (
            "v5_transition",
            ["-DSTRIDE=400", "-DTRANSITION"],
            "transition",
        ),
        (
            "v5_discontinuity",
            ["-DSTRIDE=400", "-DDISCONTINUITY"],
            "discontinuity",
        ),
        ("v5_hidden", ["-DSTRIDE=400", "-DFLAGS=2"], "hidden_state"),
        ("v5_initial", ["-DSTRIDE=368", "-DFLAGS=4"], "initial_step"),
        ("v5_final", ["-DSTRIDE=360", "-DFLAGS=8"], "final_step"),
    ] {
        assert_eq!(
            open_compat(name, &flags).err(),
            Some(OsdiError::UnsupportedFeature(feature.into())),
            "{name}"
        );
    }
    for (name, minor, stride) in [
        ("v4_unknown", "-DMINOR=4", "-DSTRIDE=352"),
        ("v5_unknown", "-DMINOR=5", "-DSTRIDE=360"),
    ] {
        assert!(
            matches!(
                open_compat(name, &[minor, stride, "-DFLAGS=32"]),
                Err(OsdiError::UnsupportedFeature(_))
            ),
            "{name}"
        );
    }
}

#[test]
fn descriptor_version_and_stride_are_checked_before_array_lookup() {
    for (minor, size) in [(4, 368), (5, 352), (5, 364), (5, 376), (5, 4104)] {
        let name = format!("v{minor}_size_{size}");
        let result = open_compat(
            &name,
            &[&format!("-DMINOR={minor}"), &format!("-DBAD_SIZE={size}")],
        );
        assert!(
            matches!(result, Err(OsdiError::LayoutMismatch(_))),
            "{name}"
        );
    }
    assert_eq!(
        open_compat("v5_missing_size", &["-DMISSING_SIZE"]).err(),
        Some(OsdiError::MissingSymbol("OSDI_DESCRIPTOR_SIZE"))
    );
    assert_eq!(
        open_compat("v6", &["-DMINOR=6"]).err(),
        Some(OsdiError::UnsupportedVersion { major: 0, minor: 6 })
    );
}

#[test]
fn eval_modes_request_their_native_calculations() {
    let mut a = open("eval_flags")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    let residuals = CALC_RESIST_RESIDUAL | CALC_REACT_RESIDUAL;
    let jacobians = CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN;
    let rhs = CALC_RESIST_LIM_RHS | CALC_REACT_LIM_RHS;
    for limit in [0, ENABLE_LIM] {
        let flags = ANALYSIS_TRAN | limit | jacobians | CALC_OP | CALC_NOISE | rhs;
        let expected = ANALYSIS_TRAN | residuals | limit | if limit == 0 { 0 } else { rhs };
        a.eval_with_gmin(&[1., 0.], 1e-9, flags, 1e-10).unwrap();
        assert_eq!(
            a.get_opvar("current").unwrap(),
            f64::from(flags | residuals)
        );
        a.eval_newton_with_gmin(&[1., 0.], 1e-9, flags, 1e-10)
            .unwrap();
        assert_eq!(
            a.get_opvar("current").unwrap(),
            f64::from(expected | jacobians)
        );
        a.eval_residuals_with_gmin(&[1., 0.], 1e-9, flags, 1e-10)
            .unwrap();
        assert_eq!(a.get_opvar("current").unwrap(), f64::from(expected));
    }
}

#[test]
fn numeric_integer_parameters_accept_roundoff_but_reject_fractional_values() {
    let mut b = builder("resistor");
    let ratio = 300e-6 / 100e-6;
    assert!(ratio < 3.);
    for (value, expected) in [
        (ratio, 3),
        (-ratio, -3),
        (3.0_f64.next_up(), 3),
        (f64::from(i32::MIN), i32::MIN),
        (f64::from(i32::MAX), i32::MAX),
    ] {
        b.set_param_numeric(Model, "scale", value).unwrap();
        assert_eq!(b.get_int_param(Model, "scale").unwrap(), expected);
    }
    for value in [
        2.9,
        -2.9,
        1e-12,
        3.0000001,
        f64::from(i32::MIN) - 1.,
        f64::from(i32::MAX) + 1.,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
    ] {
        assert!(b.set_param_numeric(Model, "scale", value).is_err());
    }
    b.set_param_numeric(Model, "scale", ratio).unwrap();
    let mut a = b.setup(300., &[0, 1], 2).unwrap();
    let out = a.eval(&[0.1, 0.], 0., ANALYSIS_DC).unwrap();
    assert!((out.f[0] - 300e-6).abs() < 1e-18);
}

#[test]
fn instance_integer_roundoff_does_not_change_real_parameters_or_truncate_fractions() {
    let mut b = builder("mos4");
    let ratio = 300e-6 / 100e-6;
    b.set_param_numeric(Instance, "rd", ratio).unwrap();
    b.set_param_numeric(Instance, "stateful_mode", ratio)
        .unwrap();
    assert!(b.set_param_numeric(Instance, "stateful_mode", 2.9).is_err());
    assert_eq!(b.get_int_param(Instance, "stateful_mode").unwrap(), 3);
    assert_eq!(
        b.get_real_param(Instance, "rd").unwrap().to_bits(),
        ratio.to_bits()
    );
}

#[test]
fn transient_probes_require_identical_pure_instance_settings() {
    let a = builder("resistor").setup(300., &[0, 1], 2).unwrap();
    let template = a.instance_template();
    let copy = |temperature, terminals: &[u32], label| {
        let mut b = template.instance().unwrap();
        if let Some(label) = label {
            b.set_string_param(Instance, "label", label).unwrap();
        }
        b.setup(temperature, terminals, 2).unwrap()
    };
    assert!(a.same_pure_setup(&copy(300., &[0, 1], None)));
    assert!(!a.same_pure_setup(&copy(301., &[0, 1], None)));
    assert!(!a.same_pure_setup(&copy(300., &[0, GROUND], None)));
    assert!(!a.same_pure_setup(&copy(300., &[0, 1], Some("other"))));
}

#[test]
fn resistor_parameters_setup_opvar_and_lifetime() {
    let lib = open("resistor").unwrap();
    assert_eq!(lib.version(), AbiVersion::V0_3);
    assert!(matches!(
        lib.instance("absent"),
        Err(OsdiError::UnknownModel(_))
    ));
    let mut b = lib.instance("resistor").unwrap();
    drop(lib);
    b.set_real_param(Model, "resistance", 20.).unwrap();
    b.set_int_param(Model, "scale", 2).unwrap();
    b.set_string_param(Model, "label", "shared").unwrap();
    b.set_string_param(Instance, "label", "r1").unwrap();
    assert_eq!(b.get_int_param(Model, "scale").unwrap(), 2);
    assert_eq!(b.get_real_param(Model, "R").unwrap(), 20.);
    assert!(matches!(
        b.set_int_param(Model, "R", 2),
        Err(OsdiError::UnsupportedFeature(_))
    ));
    assert!(matches!(
        b.get_real_param(Model, "oops"),
        Err(OsdiError::UnknownParam(_))
    ));
    let mut a = b.setup(300., &[7, 9], 10).unwrap();
    let image = a.snapshot();
    assert_eq!(image.epoch(), 0);
    assert_eq!(a.purity_report().purity, Purity::Pure);
    let o = a.eval(&[3., 1.], 0., ANALYSIS_DC).unwrap();
    assert_eq!(o.f, [0.2, -0.2]);
    assert_eq!(o.jr, [0.1, -0.1, -0.1, 0.1]);
    assert_eq!(o.q, [0.; 2]);
    assert_eq!(o.jq, [0.; 4]);
    assert_eq!(o.bound_step, None);
    assert_eq!(a.get_opvar("current").unwrap(), 0.2);
    let epoch = a.snapshot().epoch();
    assert_eq!(
        a.dc_opvars(&[2., 1.], ["CURRENT", "r", "absent"]).unwrap(),
        [Some(0.1), None, None]
    );
    assert!(a.dc_opvars(&[], ["current"]).is_err());
    assert_eq!(a.snapshot().epoch(), epoch);
    assert_eq!(a.get_opvar("current").unwrap(), 0.2);
    a.restore(&image).unwrap();
    assert_eq!(a.get_string_param(Instance, "label").unwrap(), "r1");
    assert_eq!(a.get_string_param(Model, "label").unwrap(), "shared");
    assert_eq!(a.get_opvar("current").unwrap(), 0.);
}

#[test]
fn errors_are_owned_and_foreign_snapshots_rejected() {
    let mut b = builder("resistor");
    b.set_real_param(Model, "R", 0.).unwrap();
    match b.setup(300., &[0, 1], 2).err().unwrap() {
        OsdiError::SetupFailed {
            stage,
            flags,
            errors,
        } => {
            assert_eq!((stage, flags), ("model", 0));
            assert_eq!(errors.len(), 1);
            assert_eq!(errors[0].parameter_id, Some(1));
            assert_eq!(errors[0].code, INIT_ERR_OUT_OF_BOUNDS);
        }
        e => panic!("{e}"),
    }
    let mut a = builder("diode").setup(300., &[0, 1], 2).unwrap();
    let mut other = builder("diode").setup(300., &[0, 1], 2).unwrap();
    assert!(matches!(
        other.restore(&a.snapshot()),
        Err(OsdiError::LayoutMismatch(_))
    ));
    assert!(matches!(
        a.eval(&[0.], 0., 0),
        Err(OsdiError::LayoutMismatch(_))
    ));
    assert!(!a.stateless_instance());
    a.eval(&[0.1, 0.], 0., ANALYSIS_DC).unwrap();
    let before = a.snapshot();
    let id = a.get_opvar("id").unwrap();
    assert!(matches!(
        a.eval(&[0., 0.], -1., 0),
        Err(OsdiError::EvalFailed {
            flags: EVAL_RET_FLAG_FATAL
        })
    ));
    a.restore(&before).unwrap();
    assert_eq!(a.get_opvar("id").unwrap(), id);
}

// Check every entry of both dense assembled Jacobians, including structural zeros.
fn finite_difference(a: &mut OsdiArena, v: &[f64], tol: f64) {
    let n = v.len();
    let o = a.eval(v, 0., ANALYSIS_DC).unwrap();
    let mut jr = vec![0.; n * n];
    let mut jq = jr.clone();
    for (k, &(r, c)) in o.scatter.jacobian.iter().enumerate() {
        if r != GROUND && c != GROUND {
            jr[r as usize * n + c as usize] += o.jr[k];
            jq[r as usize * n + c as usize] += o.jq[k];
        }
    }
    for c in 0..n {
        let mut v = v.to_vec();
        let h = 1e-6;
        v[c] += h;
        let plus = a.eval(&v, 0., ANALYSIS_DC).unwrap();
        let (f, q) = (plus.f.to_vec(), plus.q.to_vec());
        v[c] -= 2. * h;
        let minus = a.eval(&v, 0., ANALYSIS_DC).unwrap();
        for r in 0..n {
            for (fd, expected) in [
                ((f[r] - minus.f[r]) / (2. * h), jr[r * n + c]),
                ((q[r] - minus.q[r]) / (2. * h), jq[r * n + c]),
            ] {
                assert!(
                    (fd - expected).abs() <= tol,
                    "row {r} col {c}: FD {fd} vs {expected}"
                );
            }
        }
    }
}

#[test]
fn diode_raw_derivatives_charge_and_limiter() {
    let mut a = builder("diode").setup(300., &[2, 3], 4).unwrap();
    let report = a.purity_report();
    assert!(matches!(report.purity, Purity::Stateful { .. }));
    assert!(!report.bias_independent);
    assert_eq!(report.num_states, 1);
    assert!(report.unlimited_pure);
    assert!(report.limiter_replays && report.snapshot_replays);
    assert_eq!(report.max_col_sum, 0.);
    report.require_charge_conservation().unwrap();
    finite_difference(&mut a, &[0.55, 0.03], 1e-7);
    let initial = a.snapshot();
    let sequence = |a: &mut OsdiArena| {
        let mut outputs = Vec::new();
        for (k, v) in [0.1, 1.2, 0.55].into_iter().enumerate() {
            let o = a
                .eval(&[v, 0.], 0., ENABLE_LIM | if k == 0 { INIT_LIM } else { 0 })
                .unwrap();
            if k == 0 {
                assert_eq!(o.bound_step, Some(1e-9 / (1. + 0.6 * 0.6)));
            }
            if k < 2 {
                assert!(o.limited);
                assert_ne!(o.lim_rhs_resist[0], 0.);
                assert_ne!(o.lim_rhs_react[0], 0.);
            }
            outputs.push(fingerprint(o))
        }
        outputs
    };
    let first = sequence(&mut a);
    a.restore(&initial).unwrap();
    assert_eq!(sequence(&mut a), first);
    let o = a.eval(&[0.3, 0.], 0., ANALYSIS_DC).unwrap();
    assert!(!o.limited);
    assert_eq!(o.lim_rhs_resist, [0.; 2]);
    assert_eq!(o.lim_rhs_react, [0.; 2]);
}

#[test]
fn mos_collapse_kcl_and_derivatives() {
    for rd in [0., 5.] {
        let mut a = mos(rd, 0, &[8, 9, 10, 11]);
        assert_eq!(a.node_names(), ["d", "g", "s", "b", "di"]);
        let mut v = vec![0.6, 1.2, 0.1, 0.0];
        if rd == 0. {
            assert_eq!(a.active_nodes(), 4);
            assert_eq!(a.collapsed_pairs(), [(0, 4)]);
            assert_eq!(a.scatter().node_mapping, [0, 1, 2, 3, 0]);
            assert_eq!(a.scatter().external_node(4).unwrap(), 8);
        } else {
            assert_eq!(a.active_nodes(), 5);
            assert!(a.collapsed_pairs().is_empty());
            assert_eq!(a.scatter().external_node(4).unwrap(), 100);
            v.push(0.4);
        }
        finite_difference(&mut a, &v, 1e-6);
        let o = a.eval(&v, 0., 0).unwrap();
        assert!(o.f.iter().sum::<f64>().abs() < 1e-15);
        assert!(o.q.iter().sum::<f64>().abs() < 1e-15);
        assert!(o.f[0] > 0.);
        assert_eq!(a.active_node_names(), &a.node_names()[..a.active_nodes()]);
        assert!(a.purity_report().charge_conserved);
        assert_eq!(a.num_states(), 1);
    }
}
#[test]
fn grounded_collapsed_and_tied_nodes() {
    let mut a = mos(0., 0, &[GROUND, 1, 2, 2]);
    assert_eq!(a.active_nodes(), 2);
    assert_eq!(a.active_node_names(), ["g", "s"]);
    assert_eq!(a.scatter().node_mapping, [GROUND, 0, 1, 1, GROUND]);
    assert_eq!(a.scatter().external_node(4).unwrap(), GROUND);
    finite_difference(&mut a, &[1.2, 0.2], 1e-6);
    assert!(a.purity_report().charge_conserved);
    let mut ground = builder("resistor")
        .setup(300., &[GROUND, GROUND], 0)
        .unwrap();
    assert_eq!(ground.active_nodes(), 0);
    assert!(ground.eval(&[], 0., 0).unwrap().f.is_empty());
}
#[test]
fn load_rejects_inconsistent_derivatives_and_noise() {
    open("colored_flow").unwrap();
    for (library, check) in [
        ("zero_vsb", "dQ/dV"),
        ("flat_flow", "dF/dV row 0 col 1"),
        ("active_n", "dF/dV"),
        ("active_p", "dF/dV"),
        ("wrong_noise_transfer", "dF/dV"),
        ("wrong_noise_fd", "dF/dV"),
        ("wrong_g", "dF/dV"),
        ("wrong_residual", "dF/dV"),
        ("wrong_c", "dQ/dV"),
        ("nan_noise", "PSD"),
        ("negative_noise", "PSD"),
    ] {
        assert!(
            matches!(open(library), Err(OsdiError::QualificationFailed { reason, .. }) if reason.contains(check)),
            "{library}"
        );
    }
}

#[test]
fn frozen_rhs_detects_missing_small_signal_diagonals() {
    let lib = open("domains").unwrap();
    for (fault, derivative) in [(2, "dF/dV"), (3, "dQ/dV")] {
        let mut builder = lib.instance("domains").unwrap();
        builder.set_int_param(Instance, "fault", fault).unwrap();
        assert!(matches!(builder.setup(300.15, &[0, 1, 2], 3),
            Err(OsdiError::QualificationFailed { reason, .. }) if reason.contains(derivative)));
    }
}

#[test]
fn conservation_requires_electrical_residual_metadata() {
    for (fixture, message) in [
        ("null_units", "missing residual_units"),
        ("empty_units", "missing residual_units"),
        ("no_electrical_rows", "no electrical rows"),
    ] {
        assert!(
            matches!(open(fixture), Err(OsdiError::InvalidDescriptor(reason)) if reason.contains(message))
        );
    }
}

#[test]
fn internal_electrical_column_leaks_fail_qualification_and_limited_purity() {
    let lib = open("domains").unwrap();
    let mut b = lib.instance("domains").unwrap();
    b.set_int_param(Instance, "fault", 4).unwrap();
    assert!(matches!(b.setup(300.15, &[0, 1, 2], 3),
        Err(OsdiError::QualificationFailed { reason, .. }) if reason.contains("nonconserving charge Jacobian column")));
    let mut b = lib.instance("domains").unwrap();
    b.set_int_param(Instance, "fault", 5).unwrap();
    let arena = b.setup(300.15, &[0, 1, 2], 3).unwrap();
    assert_eq!(arena.node_names()[0], "t");
    assert_eq!(arena.scatter().slot_class[0], SlotClass::Terminal);
    assert_eq!(
        arena.purity_report().require_charge_conservation(),
        Err(OsdiError::ChargeNotConserved { max_col_sum: 1e-13 })
    );
}

#[test]
fn small_signal_charge_transfer_into_a_terminal_uses_the_transient_rhs() {
    let lib = open("domains").unwrap();
    let mut b = lib.instance("domains").unwrap();
    b.set_int_param(Instance, "fault", 7).unwrap();
    assert!(matches!(b.setup(300.15, &[0, 1, 2], 3),
        Err(OsdiError::QualificationFailed { reason, .. }) if reason.contains("dQ/dV row 0 col 5")));
}

#[test]
fn flow_charge_stamp_must_match_the_residual_derivative() {
    let lib = open("domains").unwrap();
    let mut b = lib.instance("domains").unwrap();
    b.set_int_param(Instance, "fault", 6).unwrap();
    assert!(matches!(b.setup(300.15, &[0, 1, 2], 3),
        Err(OsdiError::QualificationFailed { reason, .. }) if reason.contains("dQ/dV row 5 col 4")));
}

#[test]
fn thermal_storage_cannot_cancel_an_electrical_charge_defect() {
    use SlotClass::*;
    let lib = open("domains").unwrap();
    // The heat and electrical rows can be distinct, tied, or grounded. An
    // unconnected temperature pin still supplies a local dQ/dT column.
    let separate = &[Terminal, Thermal, Internal, Flow, SmallSignal][..];
    let tied = &[Thermal, Internal, Flow, SmallSignal][..];
    for (pins, classes) in [
        (&[0, GROUND, 2][..], separate),
        (&[0, GROUND, 0], tied),
        (&[GROUND, 1, 2], separate),
        (&[0, GROUND], separate),
    ] {
        for fault in [0, 1] {
            let mut b = lib.instance("domains").unwrap();
            b.set_int_param(Instance, "fault", fault).unwrap();
            let arena = b.setup(300.15, pins, 3).unwrap();
            assert_eq!(arena.scatter().slot_class, classes);
            let result = arena.purity_report().require_charge_conservation();
            if fault == 0 {
                result.unwrap();
            } else {
                assert_eq!(
                    result,
                    Err(OsdiError::ChargeNotConserved { max_col_sum: 1e-13 })
                );
            }
        }
    }
}

#[test]
fn electrical_terminals_named_dt_and_tnode_participate_in_charge_conservation() {
    let arena = open("electrical_names")
        .unwrap()
        .instance("domains")
        .unwrap()
        .setup(300.15, &[0, 1, 2], 3)
        .unwrap();
    let map = arena.scatter();
    for pin in [0, 1] {
        assert_eq!(
            map.slot_class[map.node_mapping[pin] as usize],
            SlotClass::Terminal
        );
    }
    arena.purity_report().require_charge_conservation().unwrap();
}

#[test]
fn nonconserving_charge_is_reported() {
    // The diode has an extra 0.125 F in one stamped column. The second
    // fixture has balanced derivatives but an uncompensated constant charge.
    for (library, check, magnitude) in [
        ("charge", "nonconserving charge Jacobian column", "1.25e-1"),
        ("constant_charge", "nonconserving charge,", "1e-14"),
    ] {
        let err = open(library).err().expect("invalid model loaded");
        assert!(
            matches!(&err, OsdiError::QualificationFailed { reason, .. }
                if reason.contains(check) && reason.contains(magnitude)),
            "{err}"
        );
    }
}

#[test]
fn missing_ten_femtofarad_return_is_reported() {
    assert!(
        matches!(open("small_charge"), Err(OsdiError::QualificationFailed { reason, .. })
            if reason.contains("nonconserving charge"))
    );
}

#[test]
fn configured_card_is_qualified_after_overrides() {
    let library = open("card_wrong_g").unwrap();
    let mut builder = library.instance("resistor").unwrap();
    builder.set_int_param(Model, "scale", 2).unwrap();
    assert!(
        matches!(builder.setup(300., &[0,1], 2), Err(OsdiError::QualificationFailed { reason, .. }) if reason.contains("dF/dV"))
    );
}

#[test]
fn geometry_probe_uses_collapsed_intrinsic_nodes_and_restores_state() {
    let mut a = mos(0., 0, &[0, 1, 2, 3]);
    let v = [0.2, 1., 0., 0.];
    let expected = fingerprint(a.eval(&v, 0., ANALYSIS_TRAN).unwrap());
    let start = a.snapshot();
    let sample = zams_osdi::binning::BinSample::at_bias(&mut a, &v, 4, 1, &[0, 1, 2, 3]).unwrap();
    assert!((sample.gm - 0.002).abs() < 1e-14);
    assert_eq!(sample.charges, [-0.0016, 0.0046, -0.003, 0.]);
    a.qualify().unwrap();
    assert_eq!(a.snapshot().epoch(), start.epoch());
    assert_eq!(
        fingerprint(a.eval(&v, 0., ANALYSIS_TRAN).unwrap()),
        expected
    );
}

#[test]
fn transient_time_dependence_is_reported() {
    let a = open("time_dependent")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    let report = a.purity_report();
    assert_eq!(report.num_states, 0);
    assert!(!report.time_independent && !report.unlimited_pure);
    assert!(report.repeatable && report.bias_independent && report.snapshot_replays);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
}

#[test]
fn transient_history_that_requires_a_time_step_is_reported() {
    let a = open("time_step_history")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    let report = a.purity_report();
    assert!(report.repeatable && report.bias_independent);
    assert!(!report.time_independent && report.snapshot_replays);
    assert!(!report.unlimited_pure);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
}

#[test]
fn transient_only_history_replays_from_snapshot() {
    let a = open("transient_history")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    let report = a.purity_report();
    assert!(!report.repeatable && !report.bias_independent);
    assert!(!report.unlimited_pure);
    assert!(report.snapshot_replays);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
}

#[test]
fn declared_limiter_can_advance_at_the_upper_probe_bias() {
    let mut arena = builder("diode").setup(300., &[0, GROUND], 1).unwrap();
    let report = arena.purity_report();
    assert_eq!(report.num_states, 1);
    assert!(!report.bias_independent);
    assert!(report.repeatable && report.snapshot_replays);
    let flags = ANALYSIS_TRAN | ENABLE_LIM;
    assert!(arena.eval(&[0.75], 1e-9, flags).unwrap().limited);
    let first = arena.snapshot();
    arena.eval(&[0.75], 1e-9, flags).unwrap();
    assert!(arena.snapshot().state_values()[0] > first.state_values()[0]);
}

#[test]
fn repeated_high_bias_exposes_hidden_history_and_replays() {
    let mut arena = open("high_bias_history")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    let high = [0.75, 0.];
    arena.eval(&high, 1e-9, ANALYSIS_TRAN).unwrap();
    let image = arena.snapshot();
    let expected = fingerprint(arena.eval(&high, 1e-9, ANALYSIS_TRAN).unwrap());
    assert_ne!(
        expected,
        fingerprint(arena.eval(&high, 1e-9, ANALYSIS_TRAN).unwrap())
    );
    arena.restore(&image).unwrap();
    let report = PurityReport::probe_at(&mut arena, &[0., 0.], &high, 1e-9).unwrap();
    assert_eq!(arena.snapshot().epoch(), image.epoch());
    assert_eq!(
        expected,
        fingerprint(arena.eval(&high, 1e-9, ANALYSIS_TRAN).unwrap())
    );
    assert!(report.snapshot_replays);
    assert_eq!(report.num_states, 0);
    assert!(!report.repeatable);
    assert!(!report.unlimited_pure);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
}

#[test]
fn transient_limiter_history_without_declared_states_is_reported() {
    let a = open("limited_transient_history")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    let report = a.purity_report();
    assert_eq!(report.num_states, 0);
    assert!(!report.repeatable && report.snapshot_replays);
    assert!(report.unlimited_pure);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
}

#[test]
fn limiter_history_changes_a_after_b_and_replays_from_snapshot() {
    let mut a = builder("diode").setup(300., &[0, 1], 2).unwrap();
    let at_a = [0.9, 0.0];
    let at_b = [0.5, 0.0];
    let report = PurityReport::probe_at(&mut a, &at_a, &at_b, 1e-9).unwrap();
    assert!(!report.bias_independent && report.snapshot_replays);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
    let flags = ANALYSIS_DC | ENABLE_LIM;
    let first = fingerprint(a.eval(&at_a, 0., flags).unwrap());
    a.eval(&at_b, 0., flags).unwrap();
    assert_ne!(first, fingerprint(a.eval(&at_a, 0., flags).unwrap()));
}

#[test]
fn mapped_transient_matches_local_bias_and_replays_limiter_bits() {
    let mut a = builder("diode").setup(300., &[0, 1], 2).unwrap();
    let start = a.snapshot();
    let mut run = |mapped| {
        a.restore(&start).unwrap();
        let mut trace = Vec::new();
        for (i, voltage) in [0.9, 0.5, -0., 0.75, 0.8].into_iter().enumerate() {
            let flags = ANALYSIS_TRAN | if i == 2 { 0 } else { ENABLE_LIM };
            let time = i as f64 * 1e-12;
            let jac = i % 2 == 0;
            let out = if mapped {
                a.eval_dae_mapped(&[0., 1., voltage], &[2, 0], time, flags, 1e-12, jac)
            } else {
                a.eval_dae_with_gmin(&[voltage, 0.], time, flags, 1e-12, jac)
            };
            trace.extend(fingerprint(out.unwrap()));
            let image = a.snapshot();
            trace.extend(
                image
                    .state_values()
                    .iter()
                    .chain(image.prev_solve())
                    .map(|v| v.to_bits()),
            );
        }
        trace
    };
    assert_eq!(run(false), run(true));
    for rows in [&[0][..], &[0, 2]] {
        assert!(
            a.eval_dae_mapped(&[0.; 2], rows, 0., ANALYSIS_TRAN, 0., true)
                .is_err()
        );
    }
}

#[test]
fn compact_mapped_stamps_preserve_bias_and_limiter_history() {
    let mut a = mos(5., 0, &[7, 3, GROUND, GROUND]);
    let rows = a.scatter().local_to_external.clone();
    assert_eq!(rows, [7, 3, 100]);
    let start = a.snapshot();
    let mut run = |mapped| {
        a.restore(&start).unwrap();
        let mut trace = Vec::new();
        for (gate, stamp) in [
            (4., MappedStamp::Transient(1e9)),
            (-0., MappedStamp::Residual),
            (0.8, MappedStamp::Newton),
        ] {
            let flags = ANALYSIS_TRAN | ENABLE_LIM;
            let v = [0.9, gate, 0.875];
            let out = if mapped {
                let mut x = [f64::NAN; 101];
                x[7] = v[0];
                x[3] = v[1];
                x[100] = v[2];
                a.eval_mapped_stamp(&x, &rows, 0., flags, 1e-12, stamp)
            } else {
                match stamp {
                    MappedStamp::Transient(k) => a.eval_transient_stamp(&v, 0., flags, 1e-12, k),
                    MappedStamp::Residual => a.eval_dae_with_gmin(&v, 0., flags, 1e-12, false),
                    MappedStamp::Newton => a.eval_dae_with_gmin(&v, 0., flags, 1e-12, true),
                }
            };
            trace.extend(fingerprint(out.unwrap()));
            let image = a.snapshot();
            trace.extend(
                image
                    .state_values()
                    .iter()
                    .chain(image.prev_solve())
                    .map(|v| v.to_bits()),
            );
        }
        trace
    };
    assert_eq!(run(false), run(true));
    let before = a.snapshot();
    for invalid in [&[7, 3][..], &[7, 3, u32::MAX]] {
        assert!(
            a.eval_mapped_stamp(
                &[0.; 101],
                invalid,
                0.,
                ANALYSIS_TRAN,
                1e-12,
                MappedStamp::Transient(1e9)
            )
            .is_err()
        );
        let after = a.snapshot();
        assert_eq!(before.prev_solve(), after.prev_solve());
        assert_eq!(before.state_values(), after.state_values());
    }
}

#[test]
fn alternating_stateful_timelines_replay_bit_exactly() {
    let mut a = mos(5., 1, &[0, 1, 2, 3]);
    assert!(matches!(a.purity_report().purity, Purity::Stateful { .. }));
    assert!(a.purity_report().snapshot_replays);
    let start = a.snapshot();
    let mut images = [start.clone(), start.clone()];
    let biases = [[0.7, 1.2, 0.9], [1.4, 0.8, 1.1]];
    fn step(a: &mut OsdiArena, image: &mut OsdiStateSnapshot, v: f64) -> Vec<u64> {
        a.restore(image).unwrap();
        let result = fingerprint(a.eval(&[0.5, v, 0.1, 0., 0.3], 0., ANALYSIS_DC).unwrap());
        *image = a.snapshot();
        result
    }
    let reference: Vec<Vec<_>> = biases
        .iter()
        .map(|seq| {
            let mut image = start.clone();
            seq.iter().map(|&v| step(&mut a, &mut image, v)).collect()
        })
        .collect();
    for k in 0..3 {
        for t in 0..2 {
            assert_eq!(step(&mut a, &mut images[t], biases[t][k]), reference[t][k]);
        }
    }
    assert_ne!(images[0].prev_solve(), images[1].prev_solve());
    assert_ne!(images[0].epoch(), images[1].epoch());
    let before = a.snapshot();
    assert!(PurityReport::probe_at(&mut a, &[0.; 5], &[1.], 1e-12).is_err());
    let after = a.snapshot();
    assert_eq!(before.epoch(), after.epoch());
    assert_eq!(before.state_values(), after.state_values());
    assert_eq!(before.prev_solve(), after.prev_solve());
    let v = [0.5, 1.2, 0.1, 0., 0.3];
    let output = fingerprint(a.eval(&v, 0., ANALYSIS_DC).unwrap());
    a.restore(&before).unwrap();
    assert_eq!(output, fingerprint(a.eval(&v, 0., ANALYSIS_DC).unwrap()));
}

#[test]
fn limiter_table_is_validated_before_setup() {
    assert_eq!(
        open("lim_len").err().unwrap(),
        OsdiError::MissingSymbol("OSDI_LIM_TABLE_LEN")
    );
    assert_eq!(
        open("arity").err().unwrap(),
        OsdiError::UnsupportedFeature("limiter pnjlim/1".into())
    );
}

#[test]
fn fetlim_and_bias_history_probe() {
    let mut a = mos(0., 0, &[10, 11, 12, 13]);
    let o = a
        .eval(&[0.6, 1.7, 0.1, 0.0], 0., ENABLE_LIM | INIT_LIM)
        .unwrap();
    assert!(o.limited);
    assert_ne!(o.lim_rhs_resist[0], 0.);
    assert_ne!(o.lim_rhs_react[1], 0.);
    assert_eq!(a.snapshot().state_values(), [0.5]);
    let history = mos(0., 2, &[10, 11, 12, 13]);
    let report = history.purity_report();
    assert!(report.repeatable && report.snapshot_replays);
    assert!(!report.unlimited_pure);
    assert!(!report.bias_independent);
    assert!(matches!(report.purity, Purity::Stateful { .. }));
}

#[test]
fn snapshot_sanitizes_native_pointer_ranges() {
    let out = Command::new(fixtures().0.join("snapshot_offsets"))
        .output()
        .unwrap();
    assert!(out.status.success());
    let offsets: Vec<usize> = String::from_utf8(out.stdout)
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let mut b = builder("resistor");
    b.set_string_param(Instance, "label", "native slot")
        .unwrap();
    let a = b.setup(300., &[0, 1], 2).unwrap();
    let image = a.snapshot();
    for (off, count) in [(offsets[0], 4), (offsets[2], 1)] {
        // The C offsets identify initialized, sanitized pointer slots.
        assert!(
            image.inst_bytes()[off..off + count * size_of::<*mut f64>()]
                .iter()
                .all(|byte| unsafe { byte.assume_init() } == 0)
        );
    }
    // Diode has the same two-node fixture layout and binds every reactive pointer.
    let image = builder("diode").setup(300., &[0, 1], 2).unwrap().snapshot();
    let jq = offsets[1];
    assert!(
        image.inst_bytes()[jq..jq + 4 * size_of::<*mut f64>()]
            .iter()
            .all(|byte| unsafe { byte.assume_init() } == 0)
    );
}

#[test]
fn batch_instances_have_disjoint_storage_and_independent_lifetimes() {
    let lib = open("v4").unwrap();
    let mut builders = lib.instances(&["resistor", "resistor_2"]).unwrap();
    drop(lib);
    let mut b = builders.pop().unwrap();
    assert_eq!(b.num_terminals(), 2);
    assert_eq!(b.node_names(), ["p", "n"]);
    b.set_real_param(Model, "R", 10.).unwrap();
    let mut right = b.setup(300., &[0, 1], 2).unwrap();
    let mut left = builders.pop().unwrap().setup(300., &[0, 1], 2).unwrap();
    let initial = left.snapshot();
    let worker = std::thread::spawn(move || {
        for k in 0..100 {
            let v = f64::from(k);
            assert_eq!(right.eval(&[v, 0.], 0., 0).unwrap().f[0], v * 0.1);
        }
    });
    for k in 0..100 {
        let v = f64::from(k);
        assert_eq!(left.eval(&[v, 0.], 0., 0).unwrap().f[0], v * 0.001);
    }
    worker.join().unwrap();
    left.restore(&initial).unwrap();
    assert_eq!(left.eval(&[1., 0.], 0., 0).unwrap().f, [0.001, -0.001]);
}

fn missing_default_bundle() -> bool {
    std::env::var_os("ZAMS_OSDI_DIR").is_none() && !osdi_dir::osdi_dir().try_exists().unwrap()
}

fn native_library(file: &str) -> zams_osdi::Result<Arc<OsdiLibrary>> {
    let root = osdi_dir::osdi_dir();
    let path = root.join("osdi").join(format!("{file}.osdi"));
    unsafe { OsdiLibrary::load(path) }
}

// Keep the historical regression name for the test inventory. The Berkeley
// descriptor must qualify and reproduce the zero-bias junction tangent.
#[test]
fn k5_qualifies_all_native_libraries_bsim4va_zero_bias_verdict() -> zams_osdi::Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let library = unsafe { OsdiLibrary::load(path)? };
    let mut arena = library
        .instance("bsim4_ecl")?
        .setup(300.15, &[0, 1, 2, 3], 4)?;
    arena.purity_report().require_charge_conservation()?;
    let mut bias = vec![0.; arena.active_nodes()];
    bias[0] = -0.75;
    bias[1] = -1.;
    let start = arena.snapshot();
    let out = arena.eval(&bias, 0., ANALYSIS_TRAN).unwrap();
    let stamp: f64 = out
        .scatter
        .jacobian
        .iter()
        .zip(out.jq)
        .filter_map(|(&(r, c), &q)| ((r, c) == (2, 2)).then_some(q))
        .sum();
    let [plus, minus] = [1e-6, -1e-6].map(|step| {
        arena.restore(&start).unwrap();
        bias[2] = step;
        arena.eval(&bias, 0., ANALYSIS_TRAN).unwrap().q[2]
    });
    let fd = (plus - minus) / 2e-6;
    assert!(
        (fd - stamp).abs() <= 1e-19 + 1e-3 * fd.abs(),
        "stamp {stamp:e}, FD {fd:e}"
    );
    Ok(())
}

#[test]
fn k5_qualifies_native_correlated_noise_cards() {
    if missing_default_bundle() {
        return;
    }
    for (file, model, switch) in [
        ("bsimbulk", "bsimbulk", "tnoimod"),
        ("hicumL2", "hicumL2va", "flcono"),
    ] {
        let library = native_library(file).unwrap();
        let mut builder = library.instance(model).unwrap();
        builder.set_int_param(Model, switch, 1).unwrap();
        let count = builder.num_terminals() as u32;
        let pins = (0..count).collect::<Vec<_>>();
        builder.setup(300.15, &pins, count).unwrap();
    }
}

#[test]
fn k5_qualifies_all_native_libraries_other_default_cards() {
    if missing_default_bundle() {
        return;
    }
    // Together with the zero-bias BSIM4 regression these cover all 15 DSOs.
    for (file, descriptor) in [
        ("asmhemt", "asmhemt"),
        ("bsimbulk", "bsimbulk"),
        ("bsimcmg", "bsimcmg_va"),
        ("bsimsoi", "bsimsoi_va"),
        ("hicumL2", "hicumL2va"),
        ("juncap200", "JUNCAP200"),
        ("mextram505", "bjt505_va"),
        ("mosvar", "mosvar"),
        ("psp103", "PSP103VA"),
        ("psp103_nqs", "PSPNQS103VA"),
        ("psp103t", "PSP103TVA"),
        ("r3_cmc", "r3_cmc"),
        ("resistor", "va_res"),
        ("vbic_1p3", "vbic13_4t"),
    ] {
        let library = native_library(file).unwrap_or_else(|error| panic!("{file}: {error}"));
        let builder = library.instance(descriptor).unwrap();
        let count = builder.num_terminals() as u32;
        let pins = (0..count).collect::<Vec<_>>();
        let arena = builder.setup(300.15, &pins, count).unwrap();
        arena.purity_report().require_charge_conservation().unwrap();
    }
}

fn live_library(file: &str) -> Option<Arc<OsdiLibrary>> {
    let path = osdi_dir::osdi_dir()
        .join("osdi")
        .join(format!("{file}.osdi"));
    if osdi_dir::configured_dir().is_none() && !path.try_exists().unwrap() {
        eprintln!("OSDI fixture unavailable at {}", path.display());
        return None;
    }
    Some(unsafe { OsdiLibrary::load(&path) }.unwrap_or_else(|e| panic!("{}: {e}", path.display())))
}

#[test]
fn asmhemt_charge_conservation() {
    let Some(library) = live_library("asmhemt") else {
        return;
    };
    let arena = library
        .instance("asmhemt")
        .unwrap()
        .setup(300.15, &[0, 1, 2, 3, 4], 5)
        .unwrap();
    assert_eq!(
        arena.scatter().slot_class[arena.scatter().node_mapping[4] as usize],
        SlotClass::Thermal
    );
    arena.purity_report().require_charge_conservation().unwrap();
}

#[test]
fn live_openvaf_osdi_0_4_resistor() {
    let Some(res_lib) = live_library("resistor") else {
        return;
    };
    assert_eq!(res_lib.version(), AbiVersion::V0_4);
    let mut rb = res_lib.instance("va_res").unwrap();
    rb.set_real_param(Instance, "r", 200.).unwrap();
    let mut r = rb.setup(300.15, &[0, 1], 2).unwrap();
    let rout = r.eval(&[2., 0.], 0., 0).unwrap();
    assert!((rout.f[0] - 0.01).abs() < 1e-12);
    assert!((rout.f[1] + 0.01).abs() < 1e-12);
    assert!(r.purity_report().charge_conserved);
}

#[test]
fn live_openvaf_psp103_eval_modes_match_bit_for_bit() {
    // PSP103VA requires libm.so.6 RTLD_GLOBAL preload (0 DT_NEEDED entries in OpenVAF-r .osdi).
    let Some(psp_lib) = live_library("psp103") else {
        return;
    };
    assert_eq!(psp_lib.version(), AbiVersion::V0_4);
    let mut pb = psp_lib.instance("PSP103VA").unwrap();
    assert_eq!(pb.num_terminals(), 4);
    assert_eq!(pb.node_names().len(), 13);
    pb.set_real_param(Instance, "l", 0.13e-6).unwrap();
    pb.set_real_param(Instance, "w", 1.0e-6).unwrap();
    let mut psp = pb.setup(300.15, &[0, 1, 2, 3], 4).unwrap();
    assert!(
        psp.active_nodes() < 13,
        "expected PSP103 internal node collapsing"
    );
    assert!(
        psp.active_node_names()
            .iter()
            .any(|name| name == "flow(NOII)")
    );
    let report = psp.purity_report();
    assert!(
        report.repeatable && report.snapshot_replays && report.charge_conserved,
        "{report:?}"
    );
    let mut v = vec![0.0; psp.active_nodes()];
    v[0] = 1.2; // D
    v[1] = 1.2; // G
    let pout = psp.eval(&v, 0., 0).unwrap();
    assert!(pout.f.iter().all(|x| x.is_finite()));
    assert!(pout.q.iter().all(|x| x.is_finite()));
    assert!(pout.jr.iter().all(|x| x.is_finite()));
    assert!(pout.jq.iter().all(|x| x.is_finite()));
    let kcl_sum: f64 = pout.f.iter().sum();
    assert!(kcl_sum.abs() < 1e-12 * (1. + pout.f.iter().map(|x| x.abs()).sum::<f64>()));
    assert!(
        pout.f[0].abs() > 1e-9,
        "expected nonzero NMOS drain current, got {}",
        pout.f[0]
    );
    let start = psp.snapshot();
    v[1] = 0.9;
    for flags in [
        ANALYSIS_DC,
        ANALYSIS_TRAN,
        ANALYSIS_TRAN | ENABLE_LIM,
        ANALYSIS_TRAN | ENABLE_LIM | INIT_LIM,
    ] {
        psp.restore(&start).unwrap();
        let full = psp.eval_with_gmin(&v, 1e-9, flags, 1e-10).unwrap();
        let expected_residuals = fingerprint(InstanceEvalOutput {
            jr: &[],
            jq: &[],
            ..full
        });
        let expected_full = fingerprint(full);

        psp.restore(&start).unwrap();
        let newton = psp.eval_newton_with_gmin(&v, 1e-9, flags, 1e-10).unwrap();
        assert_eq!(fingerprint(newton), expected_full);

        psp.restore(&start).unwrap();
        let residuals = psp
            .eval_residuals_with_gmin(&v, 1e-9, flags, 1e-10)
            .unwrap();
        assert!(residuals.jr.is_empty() && residuals.jq.is_empty());
        assert_eq!(fingerprint(residuals), expected_residuals);

        psp.restore(&start).unwrap();
        let dae = psp
            .eval_dae_with_gmin(&v, 1e-9, flags, 1e-10, false)
            .unwrap();
        assert!(dae.jr.is_empty() && dae.jq.is_empty());
        assert_eq!(fingerprint(dae), expected_residuals);
        // A subsequent Newton evaluation must refresh both Jacobians.
        let upgraded = psp
            .eval_dae_with_gmin(&v, 1e-9, flags, 1e-10, true)
            .unwrap();
        assert_eq!(fingerprint(upgraded), expected_full);
    }
}

#[test]
#[ignore = "requires the archived PSP103 OSDI library"]
fn psp_param_probe_leaves_live_instance_intact() {
    use zams_osdi::ParamProbe;

    let root = osdi_dir::osdi_dir();
    let lib = unsafe { OsdiLibrary::load(root.join("osdi/psp103.osdi")) }.unwrap();
    let mut b = lib.instance("PSP103VA").unwrap();
    b.set_real_param(Instance, "l", 0.13e-6).unwrap();
    let mut device = b.setup(300.15, &[0, 1, GROUND, GROUND], 2).unwrap();
    let mut v = vec![0.; device.active_nodes()];
    v[0] = 1.2;
    v[1] = 0.8;
    let before = device.eval(&v, 0., ANALYSIS_TRAN).unwrap().f.to_vec();
    let epoch = device.snapshot().epoch();
    for _ in 0..3 {
        let mut probe = ParamProbe::new(&mut device, "DELVTO", 1e-6).unwrap();
        assert!(
            probe
                .partial(&v, 0.)
                .unwrap()
                .iter()
                .any(|&(df, _)| df != 0.)
        );
        assert!(matches!(
            ParamProbe::new(&mut device, "l", 0.2e-6),
            Err(OsdiError::SetupFailed { .. })
        ));
    }
    assert_eq!(device.snapshot().epoch(), epoch);
    assert_eq!(device.eval(&v, 0., ANALYSIS_TRAN).unwrap().f, before);
}

#[test]
fn descriptor_rejection_includes_provably_zero_flicker_power() {
    let mut arena = open("zero_flicker")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, GROUND], 1)
        .unwrap();
    assert!(!arena.white_noise(&[2.], 0.).unwrap().has_nonzero_colored);
    assert_eq!(
        arena.noise_capability(),
        zams_osdi::NoiseCapability::Colored
    );
    let err = arena.require_white_noise_declarations().unwrap_err();
    assert!(err.to_string().contains("declared 1/f"), "{err}");
}

#[test]
fn noise_capability_distinguishes_empty_and_untyped_descriptors() {
    let mut silent = open("resistor")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, GROUND], 1)
        .unwrap();
    assert_eq!(
        silent.noise_capability(),
        zams_osdi::NoiseCapability::WhiteOnly
    );
    let mut untyped = open("domains")
        .unwrap()
        .instance("domains")
        .unwrap()
        .setup(300., &[0, 1, 2], 3)
        .unwrap();
    assert_eq!(
        untyped.noise_capability(),
        zams_osdi::NoiseCapability::Unknown
    );
    assert!(untyped.require_white_noise_declarations().is_err());
}

#[test]
fn sampled_zeros_do_not_certify_a_colored_spectrum() {
    let lib = open("band_colored").unwrap();
    for hz in [1., 1e3, 1e6, 1e9, 2.] {
        let mut b = lib.instance("resistor").unwrap();
        b.set_real_param(Model, "resistance", hz).unwrap();
        let mut arena = b.setup(300., &[0, GROUND], 1).unwrap();
        let sample = arena.white_noise(&[2.], 0.).unwrap();
        assert!(sample.has_nonzero_colored, "{hz}");
        assert!(arena.spectral_noise(&[2.], hz).unwrap()[1].2 > 0.);
        assert_eq!(sample.sources[0].density, 0.5 * 5e-18);
    }
}

#[test]
fn typed_white_sources_use_descriptor_nodes_and_preserve_accepted_bias() {
    let mut arena = open("v4")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300.15, &[7, GROUND], 8)
        .unwrap();
    arena.eval(&[1.], 0., 0).unwrap();
    let before = arena.snapshot();
    let sample = arena.white_noise(&[2.], 1e-9).unwrap();
    assert!(sample.has_nonzero_colored);
    assert_eq!(sample.sources.len(), 4);
    for (src, expected) in sample.sources.iter().zip([
        ("idid", 0, 0.5 * 5e-18, 1.),
        ("flicker", 2, 0.25 * 5e-18, 1.),
        ("igig", 3, 0.125 * 5e-18, -1.),
        ("unlisted", 4, 0.125 * 5e-18, 1.),
    ]) {
        assert_eq!(
            (src.name.as_str(), src.descriptor_index, src.density),
            (expected.0, expected.1, expected.2)
        );
        assert_eq!(src.rows, [(7, expected.3)]);
    }
    // The spectral path includes the unprojected colored source at its
    // actual analysis frequency, including both terminals after scatter.
    for hz in [1., 1e3, 1e6] {
        let spectrum = arena.spectral_noise(&[2.], hz).unwrap();
        assert_eq!(spectrum.len(), 5);
        assert_eq!(spectrum[1], (7, GROUND, 1e-15 / hz));
        assert_eq!(spectrum[3], (GROUND, 7, 0.125 * 5e-18));
    }
    assert_eq!(sample.c_igid_squared, None);
    assert_eq!(arena.snapshot().epoch(), before.epoch());
    assert_eq!(arena.get_opvar("current").unwrap(), 0.001);
}

#[test]
fn tape_uses_one_eval_per_device_and_restores_bias_on_load_error() {
    let lib = open("v4").unwrap();
    let grid = [1., 30., 1e3, 1e6];
    let mut evaluations = 0;
    let device_count = 3;
    for row in 0..device_count {
        let mut arena = lib
            .instance("resistor")
            .unwrap()
            .setup(300.15, &[row, GROUND], 10)
            .unwrap();
        arena.eval(&[1.], 0., 0).unwrap();
        let before = arena.snapshot().epoch();
        // Rejected grids must not consume any of the evaluation epochs below.
        assert_eq!(
            arena.noise_tape(&[2.], &[1e6, 1., 30., 1.]).unwrap_err(),
            OsdiError::NonIncreasingNoiseFrequency {
                index: 1,
                previous_hz: 1e6,
                hz: 1.,
            }
        );
        let tape = arena.noise_tape(&[2.], &grid).unwrap();
        assert_eq!(arena.snapshot().epoch(), before);
        assert_eq!(arena.get_opvar("current").unwrap(), 0.001);
        arena.eval(&[3.], 0., 0).unwrap();
        // Successful eval epochs are never reissued, even after a restore.
        evaluations += arena.snapshot().epoch() - before - 1;
        // The first load overflows the fixture's 1/f spectrum on a valid grid.
        let before_error = arena.snapshot().epoch();
        assert!(matches!(
            arena.noise_tape(&[4.], &[f64::from_bits(1), 1.]),
            Err(OsdiError::InvalidDescriptor(reason)) if reason.contains("PSD")
        ));
        assert_eq!(arena.snapshot().epoch(), before_error);
        assert_eq!(arena.get_opvar("current").unwrap(), 0.003);
        drop(arena);
        assert_eq!(tape.frequencies(), grid);
        assert_eq!(tape.sources()[3], ("igig".to_owned(), GROUND, row));
        for (i, hz) in grid.iter().enumerate() {
            let psd = tape.densities(i).unwrap();
            assert_eq!((psd[1], psd[3]), (1e-15 / hz, 0.125 * 5e-18));
        }
        assert!(tape.densities(grid.len()).is_none());
    }
    assert_eq!(evaluations, u64::from(device_count));
}

#[test]
fn scoped_probe_preserves_shared_card_and_live_sibling_state() {
    use zams_osdi::ParamProbe;

    let lib = open("mos4").unwrap();
    let mut b = lib.instance("mos4").unwrap();
    b.set_real_param(Model, "delvto", 0.02).unwrap();
    let terms = &[0, 1, GROUND, GROUND];
    let mut target = b.setup(300.15, terms, 2).unwrap();
    let mut sibling = target
        .instance_template()
        .instance()
        .unwrap()
        .setup(300.15, terms, 2)
        .unwrap();
    assert!(Arc::ptr_eq(
        target.configured_model(),
        sibling.configured_model()
    ));

    let v = &[0.8, 0.9];
    let before = fingerprint(sibling.eval(v, 0., ANALYSIS_TRAN).unwrap());
    let saved = sibling.snapshot();
    let ids = sibling.get_opvar("ids").unwrap().to_bits();
    let target_epoch = target.snapshot().epoch();
    let mut probe = ParamProbe::new_scoped(&mut target, Model, "delvto", 1e-5).unwrap();
    let df = probe.partial(v, 0.).unwrap()[0].0;
    assert!((df + 0.01 * (0.9 - 0.42)).abs() < 1e-12);
    assert_eq!(target.snapshot().epoch(), target_epoch);
    assert_eq!(sibling.get_real_param(Model, "delvto").unwrap(), 0.02);
    assert_eq!(sibling.get_opvar("ids").unwrap().to_bits(), ids);
    let after = sibling.snapshot();
    assert_eq!(after.epoch(), saved.epoch());
    assert_eq!(after.state_values(), saved.state_values());
    assert_eq!(after.prev_solve(), saved.prev_solve());
    assert_eq!(
        fingerprint(sibling.eval(v, 0., ANALYSIS_TRAN).unwrap()),
        before
    );

    // An explicit instance override still wins over the perturbed model default.
    let mut b = target.instance_template().instance().unwrap();
    b.set_real_param(Instance, "delvto", 0.03).unwrap();
    let mut overridden = b.setup(300.15, terms, 2).unwrap();
    let mut probe = ParamProbe::new_scoped(&mut overridden, Model, "delvto", 1e-5).unwrap();
    assert!(probe.partial(v, 0.).unwrap().iter().all(|&p| p == (0., 0.)));
}

#[test]
fn shared_models_keep_strings_alive_and_isolate_cards() {
    let lib = open("resistor").unwrap();
    let make = |label: &str, temp, gmin| {
        let mut b = lib.instance("resistor").unwrap();
        b.set_string_param(Model, "label", label).unwrap();
        b.setup_with_gmin(temp, &[0, 1], 2, 300.15, gmin, None)
            .unwrap()
    };
    let first = make("common", 300., 1e-12);
    let mut second = make("common", 350., 1e-12);
    assert!(Arc::ptr_eq(
        first.configured_model(),
        second.configured_model()
    ));
    for different in [make("other", 300., 1e-12), make("common", 300., 1e-10)] {
        assert!(!Arc::ptr_eq(
            first.configured_model(),
            different.configured_model()
        ));
    }
    drop(first);
    let snapshot = second.snapshot();
    second.restore(&snapshot).unwrap();
    assert_eq!(
        second.get_string_param(Instance, "label").unwrap(),
        "common"
    );
    assert_eq!(second.get_string_param(Model, "label").unwrap(), "common");
}

#[test]
fn ten_thousand_mos_share_one_native_model_blob() {
    let lib = open("mos4").unwrap();
    let mut builders = lib.instances(&vec!["mos4"; 10_000]).unwrap().into_iter();
    let mut devices = vec![
        builders
            .next()
            .unwrap()
            .setup(300., &[0, 1, 2, 3], 4)
            .unwrap(),
    ];
    let report = devices[0].purity_report().clone();
    for b in builders {
        devices.push(
            b.setup_with_report(300., &[0, 1, 2, 3], 4, 300.15, Some(&report))
                .unwrap(),
        );
    }
    let model = devices[0].configured_model();
    assert!(
        devices
            .iter()
            .all(|d| Arc::ptr_eq(d.configured_model(), model))
    );
    let bytes = model.storage_bytes();
    assert!(bytes > 0);
    println!(
        "10,000 MOS model blobs: {} bytes unshared, {} bytes shared",
        bytes * devices.len(),
        bytes
    );
}

#[test]
fn dae_residual_and_newton_use_the_same_static_or_dynamic_equations() {
    let mut arena = open("eval_flags")
        .unwrap()
        .instance("resistor")
        .unwrap()
        .setup(300., &[0, 1], 2)
        .unwrap();
    for analysis in [ANALYSIS_DC | ANALYSIS_STATIC, ANALYSIS_TRAN, ANALYSIS_AC] {
        for jacobian in [false, true] {
            let out = arena
                .eval_dae_with_gmin(&[1., 0.], 0., analysis, 1e-12, jacobian)
                .unwrap();
            assert_eq!(out.jr.is_empty(), !jacobian);
            assert_eq!(out.jq.is_empty(), !jacobian);
            let flags = arena.get_opvar("current").unwrap() as u32;
            assert_eq!(
                flags & CALC_REACT_JACOBIAN != 0,
                analysis & ANALYSIS_STATIC == 0
            );
            assert_eq!(
                flags & CALC_RESIST_JACOBIAN != 0,
                jacobian || analysis & ANALYSIS_STATIC == 0
            );
        }
    }
}

// The first epoch issued after setup counts eval callbacks even though every
// qualification path restores the entry epoch and all observable history.
fn setup_evals(mut arena: OsdiArena) -> u64 {
    let entry = arena.snapshot();
    assert_eq!(entry.epoch(), 0);
    assert!(
        entry
            .prev_solve()
            .iter()
            .chain(entry.state_values())
            .all(|&v| v == 0.)
    );
    arena
        .eval(&vec![0.; arena.active_nodes()], 0., ANALYSIS_DC)
        .unwrap();
    arena.snapshot().epoch() - 1
}

#[test]
fn cached_arenas_keep_distinct_snapshot_owners() {
    let lib = open("certificate_faults").unwrap();
    let cache = zams_osdi::QualificationCache::default();
    let build = || {
        lib.instance("mos4")
            .unwrap()
            .setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, &cache)
            .unwrap()
    };
    let mut first = build();
    let mut cached = build();
    let mut image = first.snapshot();
    assert!(cached.restore(&image).is_err());
    cached.snapshot_states_into(&mut image);
    cached.restore(&image).unwrap();
    assert!(first.restore(&image).is_err());
}

#[test]
fn every_cache_hit_witnesses_transient_stamp_and_rejects_faults() {
    let lib = open("certificate_faults").unwrap();
    let cache = zams_osdi::QualificationCache::default();
    let build = |rd, offset| {
        let mut b = lib.instance("mos4").unwrap();
        b.set_real_param(Instance, "rd", rd).unwrap();
        b.set_real_param(Instance, "delvto", offset).unwrap();
        b.setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, &cache)
    };
    assert!(setup_evals(build(0., 0.).unwrap()) > 1);
    // Identical compact mapping but a different raw collapse flag.
    assert!(matches!(
        build(-1., 0.),
        Err(OsdiError::QualificationFailed { .. })
    ));
    assert!(setup_evals(build(1., 0.).unwrap()) > 1);
    // A caller-supplied report has no parameter key.
    let good = build(1., 0.).unwrap();
    let mut edited = lib.instance("mos4").unwrap();
    edited.set_real_param(Instance, "rd", -1.).unwrap();
    assert!(matches!(
        edited.setup_with_report(
            300.,
            &[0, 1, GROUND, GROUND],
            2,
            300.15,
            Some(good.purity_report())
        ),
        Err(OsdiError::QualificationFailed { .. })
    ));
    // Positive and negative rd now have the same wiring and collapse flag.
    assert!(matches!(
        build(-1., 0.),
        Err(OsdiError::QualificationFailed { .. })
    ));
    for offset in [0.001, 0.002] {
        assert!(setup_evals(build(1., offset).unwrap()) > 1);
        assert_eq!(setup_evals(build(1., offset).unwrap()), 1);
    }
    // An unrecognized native implementation can also switch its DC
    // derivative at a small Pelgrom offset. A transient witness alone passes.
    let err = build(1., 0.003)
        .err()
        .expect("accepted an incorrect DC Jacobian");
    assert!(err.to_string().contains("dF/dV"), "{err}");
    for (offset, message) in [
        (10., "nonfinite transient"), // NaN in the discarded ground residual
        (11., "ChargeNotConserved"),
        (12., "snapshot replay mismatch"),
        (13., "nonconserving charge, sum"), // constant offset on the discarded ground row
    ] {
        let err = build(1., offset).err().expect("faulty instance accepted");
        assert!(err.to_string().contains(message), "{err}");
        assert_eq!(setup_evals(build(1., 0.).unwrap()), 1);
    }
}

#[test]
fn hand_passed_report_witnesses_default_instance_settings() {
    let lib = open("certificate_faults").unwrap();
    let pins = &[0, 1, GROUND, GROUND];
    let good = lib.instance("mos4").unwrap().setup(300., pins, 2).unwrap();
    let setup = |offset| {
        let mut b = lib.instance("mos4").unwrap();
        b.set_real_param(Model, "delvto", offset).unwrap();
        b.setup_with_gmin(300., pins, 2, 300.15, 1e-12, Some(good.purity_report()))
    };
    assert_eq!(setup_evals(setup(0.).unwrap()), 1);
    for (offset, message) in [
        (12., "snapshot replay mismatch"),
        (13., "nonconserving charge, sum"),
    ] {
        let err = setup(offset).err().expect("faulty instance accepted");
        assert!(err.to_string().contains(message), "{err}");
    }
}

#[test]
fn certificate_uses_descriptor_image_discrete_inputs_wiring_and_simparams() {
    let lib = open("v4").unwrap();
    let other = open("resistor").unwrap();
    let cache = zams_osdi::QualificationCache::default();
    let build = |lib: &Arc<OsdiLibrary>, name, pins: &[u32], r, label, temp, tnom, gmin| {
        let mut b = lib.instance(name).unwrap();
        b.set_real_param(Model, "resistance", r).unwrap();
        b.set_string_param(Instance, "label", label).unwrap();
        setup_evals(b.setup_cached(temp, pins, 100, tnom, gmin, &cache).unwrap())
    };
    assert!(build(&lib, "resistor", &[0, 1], 100., "a", 300., 300., 1e-12) > 1);
    assert_eq!(
        build(&lib, "resistor", &[8, 4], 100., "a", 300., 300., 1e-12),
        1
    );
    for count in [
        build(&other, "resistor", &[0, 1], 100., "a", 300., 300., 1e-12),
        build(&lib, "resistor_2", &[0, 1], 100., "a", 300., 300., 1e-12),
        build(&lib, "resistor", &[0, 1], 101., "a", 300., 300., 1e-12),
        build(&lib, "resistor", &[0, 1], 100., "b", 300., 300., 1e-12),
        build(&lib, "resistor", &[0], 100., "a", 300., 300., 1e-12),
        build(&lib, "resistor", &[0, 0], 100., "a", 300., 300., 1e-12),
        build(&lib, "resistor", &[GROUND, 0], 100., "a", 300., 300., 1e-12),
        build(&lib, "resistor", &[0, 1], 100., "a", 301., 300., 1e-12),
        build(&lib, "resistor", &[0, 1], 100., "a", 300., 301., 1e-12),
        build(&lib, "resistor", &[0, 1], 100., "a", 300., 300., 1e-10),
    ] {
        assert!(count > 1, "incorrect certificate hit");
    }
}

#[test]
fn unlimited_high_bias_detects_a_limited_visit_to_the_same_bias() {
    let arena = mos(0., 5, &[0, 1, GROUND, GROUND]);
    let report = arena.purity_report();
    assert!(!report.unlimited_pure && !report.periodic_memoryless());
    assert!(report.repeatable && report.snapshot_replays);
}

#[test]
fn saturated_certificate_cache_evicts_oldest_and_reuses_new_classes() {
    let lib = open("resistor").unwrap();
    let cache = zams_osdi::QualificationCache::default();
    let build = |temp| {
        setup_evals(
            lib.instance("resistor")
                .unwrap()
                .setup_cached(temp, &[0, GROUND], 1, 300., 1e-12, &cache)
                .unwrap(),
        )
    };
    for temp in 300..1324 {
        assert!(build(f64::from(temp)) > 1);
    }
    assert!(build(1324.) > 1);
    assert_eq!(build(1324.), 1);
    assert_eq!(build(301.), 1);
    assert!(build(300.) > 1);
}

#[test]
fn live_openvaf_tests_report_missing_configured_models() {
    // Run each test with its own environment so parallel tests keep their bundle.
    let exe = std::env::current_exe().unwrap();
    let missing = exe.join("missing-bundle");
    for (test, file) in [
        ("live_openvaf_osdi_0_4_resistor", "resistor.osdi"),
        (
            "live_openvaf_psp103_eval_modes_match_bit_for_bit",
            "psp103.osdi",
        ),
    ] {
        let result = Command::new(&exe)
            .args(["--exact", test, "--nocapture"])
            .env("ZAMS_OSDI_DIR", &missing)
            .output()
            .unwrap();
        let error = String::from_utf8_lossy(&result.stderr);
        let path = missing.join("osdi").join(file);
        assert!(
            !result.status.success() && error.contains(&*path.to_string_lossy()),
            "{error}"
        );
    }
}

#[test]
fn osdi_bundle_override_precedence() {
    for (preferred, legacy, expected) in [
        (Some("new"), Some("old"), Some("new")),
        (Some("new"), None, Some("new")),
        (None, Some("old"), None),
        (Some(""), Some("old"), None),
        (None, None, None),
    ] {
        let selected = osdi_dir::select_dir(|key| match key {
            "ZAMS_OSDI_DIR" => preferred.map(Into::into),
            "XEZIM_AMS_OSDI_DIR" => legacy.map(Into::into),
            _ => panic!("unexpected variable {key}"),
        });
        assert_eq!(selected.as_deref(), expected.map(Path::new));
    }
}

#[test]
fn bsim4_card_and_zero_bias_junctions() -> zams_osdi::Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let lib = unsafe { OsdiLibrary::load(path)? };
    for sign in [-1., 1.] {
        let mut card = lib.instance("BSIM4_ECL")?;
        for (name, value) in [("type", sign), ("VTHO", sign * 0.6), ("binunit", 2.)] {
            card.set_param_numeric(Model, name, value)?;
        }
        for (name, value) in [
            ("W", 4e-6),
            ("L", 0.5e-6),
            ("NF", 2.),
            ("M", 3.),
            ("AD", 1e-12),
            ("AS", 4e-12),
            ("PD", 6e-6),
            ("PS", 5e-6),
            ("delvt0", 0.01),
        ] {
            card.set_param_numeric(Instance, name, value)?;
        }
        assert_eq!(card.get_real_param(Model, "vth0")?, sign * 0.6);
        assert_eq!(card.get_int_param(Model, "binunit")?, 2);
        assert_eq!(card.get_real_param(Instance, "m")?, 3.);
        assert_eq!(card.get_real_param(Instance, "delvto")?, 0.01);
        for (name, value) in [
            ("nf", 1.5),
            ("M", 0.),
            ("L", f64::NAN),
            ("vth0", 0.5),
            ("bad", 1.),
        ] {
            assert!(card.set_param_numeric(Instance, name, value).is_err());
        }
        assert!(card.set_param_numeric(Model, "type", 0.).is_err());
        let mut arena = card.setup(320., &[0, 1, 2, 3], 4)?;
        assert_eq!(arena.active_nodes(), 4);
        for pin in [0, 2] {
            let mut v = [0., sign, 0., 0.];
            v[2 - pin] = sign * 0.4;
            let state = arena.snapshot();
            let out = arena.eval(&v, 0., ANALYSIS_AC)?;
            let c: f64 = out
                .scatter
                .jacobian
                .iter()
                .zip(out.jq)
                .filter(|&(&(r, j), _)| (r, j) == (pin as u32, pin as u32))
                .map(|(_, c)| c)
                .sum();
            let [hi, lo] = [1e-6, -1e-6].map(|delta| {
                arena.restore(&state).unwrap();
                v[pin] = delta;
                arena.eval(&v, 1e-9, ANALYSIS_TRAN).unwrap().q[pin]
            });
            let fd = (hi - lo) / 2e-6;
            assert!(
                c > 0. && (c - fd).abs() < 1e-19 + 1e-3 * c,
                "{sign} {pin} {c:e} vs {fd:e}"
            );
        }
    }
    Ok(())
}

#[test]
fn bsim4_tied_pin_queries_restore_the_native_map_and_bias() -> zams_osdi::Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let lib = unsafe { OsdiLibrary::load(path)? };
    let mut full = lib.instance("bsim4_ecl")?.setup(300.15, &[0, 1, 2, 3], 4)?;
    let mut tied =
        full.instance_template()
            .instance()?
            .setup(300.15, &[0, 0, GROUND, GROUND], 1)?;
    let out = tied.eval(&[1.], 0., ANALYSIS_DC | ANALYSIS_STATIC)?;
    let original = [out.f[0], out.q[0]].map(f64::to_bits);
    let before = tied.snapshot();
    let names = [
        "id", "vgs", "vds", "vbs", "gm", "gmbs", "gds", "cgg", "qg", "qd", "qs", "qb",
    ];
    let independent = full
        .dc_opvars(&[1., 1., 0., 0.], names)?
        .map(Option::unwrap);
    let queried = tied.dc_opvars(&[1.], names)?.map(Option::unwrap);
    assert_eq!(independent.map(f64::to_bits), queried.map(f64::to_bits));
    assert_ne!(queried[4], 0.);
    assert_eq!(&queried[1..4], &[1., 1., 0.]);
    assert!(queried[8..].iter().sum::<f64>().abs() < 1e-25);
    assert!(
        full.eval(&[1., 1., 0., 0.], 0., ANALYSIS_DC)?
            .f
            .iter()
            .sum::<f64>()
            .abs()
            < 1e-16
    );
    assert_eq!(tied.get_opvar("GM")?, queried[4]);
    assert!(tied.get_opvar("not_an_output").is_err());
    assert!(tied.dc_opvars(&[f64::NAN], names).is_err());
    let after = tied.snapshot();
    assert_eq!(before.epoch(), after.epoch());
    assert_eq!(before.prev_solve(), after.prev_solve());
    let out = tied.eval(&[1.], 0., ANALYSIS_DC | ANALYSIS_STATIC)?;
    assert_eq!(original, [out.f[0], out.q[0]].map(f64::to_bits));
    Ok(())
}

#[test]
fn bsim4_channel_noise_frozen_bias_and_multiplicity() -> zams_osdi::Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let lib = unsafe { OsdiLibrary::load(path)? };
    for sign in [-1., 1.] {
        let measure = |m, kf| -> zams_osdi::Result<_> {
            let mut card = lib.instance("bsim4_ecl")?;
            for (key, value) in [
                ("type", sign),
                ("vth0", sign * 0.55),
                ("tnoimod", 0.),
                ("fnoimod", 0.),
                ("kf", kf),
                ("ef", 0.85),
            ] {
                card.set_param_numeric(Model, key, value)?;
            }
            for (key, value) in [("m", m), ("w", 2e-6), ("l", 0.5e-6)] {
                card.set_param_numeric(Instance, key, value)?;
            }
            let mut arena = card.setup(300.15, &[9, 3, GROUND, GROUND], 10)?;
            assert!(arena.supports_bsim4_noise());
            assert_eq!(
                arena.noise_capability() == zams_osdi::NoiseCapability::WhiteOnly,
                kf == 0.
            );
            arena.eval(&[sign * 0.5, sign * 0.7], 0., ANALYSIS_DC)?;
            let before = arena.snapshot();
            let bias = [sign * 0.8, sign];
            let sample = arena.white_noise(&bias, 0.)?;
            let channel = sample.bsim4_channel.unwrap();
            assert_eq!((channel.drain, channel.source), (9, GROUND));
            assert_eq!(channel.exponent, 0.85);
            assert!(channel.thermal > 0.);
            assert_eq!(channel.flicker > 0., kf > 0.);
            assert_eq!(sample.has_nonzero_colored, kf > 0.);
            assert_eq!(
                sample
                    .sources
                    .iter()
                    .find(|s| s.name == "thermal")
                    .unwrap()
                    .density,
                channel.thermal
            );
            let grid = [1., 1e3, 1e7];
            let tape = arena.noise_tape(&bias, &grid)?;
            for (i, hz) in grid.into_iter().enumerate() {
                let psd = |name| {
                    tape.densities(i).unwrap()[tape
                        .sources()
                        .iter()
                        .position(|(s, _, _)| s == name)
                        .unwrap()]
                };
                assert_eq!(psd("thermal"), channel.thermal);
                let expected = channel.flicker / hz.powf(channel.exponent);
                assert!((psd("flicker") - expected).abs() <= 1e-13 * expected);
            }
            assert_eq!(arena.snapshot().epoch(), before.epoch());
            assert_eq!(arena.snapshot().prev_solve(), before.prev_solve());
            Ok([channel.thermal, channel.flicker])
        };
        let one = measure(1., 1e-25)?;
        for (a, b) in one.into_iter().zip(measure(3., 1e-25)?) {
            assert!((b / a - 3.).abs() < 1e-12, "{a} {b}");
        }
        assert_eq!(measure(1., 0.)?, [one[0], 0.]);
    }
    Ok(())
}

#[test]
fn model_and_qualification_caches_use_exact_setup_inputs() {
    let lib = open("v4").unwrap();
    let cache = zams_osdi::QualificationCache::default();
    let sim = [300., 300., 1e-12];
    let build = |name, r, scale, label, reverse, [temp, tnom, gmin]: [f64; 3]| {
        let mut b = lib.instance(name).unwrap();
        if reverse {
            b.set_real_param(Model, "R", 999.).unwrap();
            b.set_string_param(Model, "label", label).unwrap();
            b.set_int_param(Model, "scale", scale).unwrap();
            b.set_real_param(Model, "resistance", r).unwrap();
        } else {
            b.set_real_param(Model, "r", r).unwrap();
            b.set_int_param(Model, "scale", scale).unwrap();
            b.set_string_param(Model, "label", label).unwrap();
        }
        b.setup_cached(temp, &[0, 1], 2, tnom, gmin, &cache)
    };
    let first = build("resistor", 100., 1, "a", false, sim).unwrap();
    let model = first.configured_model().clone();
    let full = setup_evals(first);
    assert!(full > 1);
    let check = |a: OsdiArena, shared, evals| {
        assert_eq!(Arc::ptr_eq(&model, a.configured_model()), shared);
        assert_eq!(setup_evals(a), evals);
    };
    check(build("resistor", 100., 1, "a", true, sim).unwrap(), true, 1);
    // Operating temperature changes qualification only. Tnom changes both keys.
    let warmer = [sim[0].next_up(), sim[1], sim[2]];
    check(
        build("resistor", 100., 1, "a", true, warmer).unwrap(),
        true,
        full,
    );
    let nominal = [sim[0], sim[1].next_up(), sim[2]];
    let gmin = [sim[0], sim[1], sim[2].next_up()];
    for miss in [
        build("resistor", 100., 1, "a", false, nominal),
        build("resistor", 100., 1, "a", false, gmin),
        build("resistor", 100_f64.next_up(), 1, "a", false, sim),
        build("resistor", 100., 2, "a", false, sim),
        build("resistor", 100., 1, "b", false, sim),
        build("resistor_2", 100., 1, "a", false, sim),
    ] {
        check(miss.unwrap(), false, full);
    }
    // An omitted scale has the same native value but a different given flag.
    let mut b = lib.instance("resistor").unwrap();
    b.set_real_param(Model, "r", 100.).unwrap();
    b.set_string_param(Model, "label", "a").unwrap();
    check(
        b.setup_cached(300., &[0, 1], 2, 300., 1e-12, &cache)
            .unwrap(),
        false,
        full,
    );
    assert!(build("resistor", -1., 1, "bad", true, sim).is_err());
    check(
        build("resistor", 100., 1, "a", false, sim).unwrap(),
        true,
        1,
    );
}

#[test]
fn shared_certificates_keep_common_mode_declarations_local() {
    let lib = open("resistor").unwrap();
    let cache = zams_osdi::QualificationCache::default();
    let build = || {
        lib.instance("resistor")
            .unwrap()
            .setup_cached(300., &[0, 1], 2, 300., 1e-12, &cache)
            .unwrap()
    };
    let a = build();
    let mut b = std::thread::scope(|scope| scope.spawn(build).join().unwrap());
    assert!(std::ptr::eq(a.purity_report(), b.purity_report()));
    b.declare_common_mode(&["p", "n"]).unwrap();
    assert_eq!(b.purity_report().gauge_slots, [0, 1]);
    assert!(a.purity_report().gauge_slots.is_empty());
    assert!(build().purity_report().gauge_slots.is_empty());
}

mod batch_allocations {
    use super::*;
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::cell::Cell;

    struct CountingAllocator;
    #[global_allocator]
    static ALLOCATOR: CountingAllocator = CountingAllocator;
    thread_local! {
        static CALLS: Cell<Option<usize>> = const { Cell::new(None) };
    }

    // Count only this test thread. GlobalAlloc's default realloc and
    // alloc_zeroed both go through alloc.
    unsafe impl GlobalAlloc for CountingAllocator {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            let _ = CALLS.try_with(|calls| {
                if let Some(n) = calls.get() {
                    calls.set(Some(n + 1));
                }
            });
            // SAFETY: forward the caller's layout and return System's pointer.
            unsafe { System.alloc(layout) }
        }

        unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
            // SAFETY: all allocations above come from System.
            unsafe { System.dealloc(ptr, layout) }
        }
    }

    fn measured<T>(f: impl FnOnce() -> T) -> (T, usize) {
        CALLS.set(Some(0));
        let result = f();
        (result, CALLS.replace(None).unwrap())
    }

    #[test]
    fn purity_probe_reuses_digest_buffers() {
        let mut arena = builder("resistor").setup(300., &[0, 1], 2).unwrap();
        let (_, snapshot_calls) = measured(|| arena.snapshot());
        let (report, calls) =
            measured(|| PurityReport::probe_at(&mut arena, &[0., 0.], &[1., 0.], 1e-9).unwrap());
        assert_eq!(report.purity, Purity::Pure);
        // Two A-B-A sequences and two comparison buffers cover all evaluations.
        assert!(calls <= snapshot_calls + 8, "{calls} probe allocations");
    }

    #[test]
    fn identical_and_distinct_batches_reuse_setup_scratch_and_preserve_bits() {
        const N: usize = 1024;
        let lib = open("mos4").unwrap();
        let cache = zams_osdi::QualificationCache::default();
        let setup = |b: InstanceBuilder| {
            b.setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, &cache)
                .unwrap()
        };
        let width = |i: usize| 1e-6 + i as f64 * 1e-9;
        let bits =
            |a: &mut OsdiArena| fingerprint(a.eval(&[0.8, 0.9], 1e-9, ANALYSIS_TRAN).unwrap());

        // Populate certificates with independent scalar setups. Drop all native
        // owners so the batch has to configure each distinct model itself.
        let expected: Vec<_> = (0..N)
            .map(|i| {
                let mut b = lib.instance("mos4").unwrap();
                b.set_real_param(Model, "l", 1e-6).unwrap();
                b.set_real_param(Model, "w", width(i)).unwrap();
                bits(&mut setup(b))
            })
            .collect();
        assert_ne!(expected[0], expected[N - 1]);

        for distinct in [false, true] {
            let card = |i| if distinct { i } else { 0 };
            let (mut builders, batch_calls) = measured(|| lib.instances(&["mos4"; N]).unwrap());
            assert!(batch_calls <= 12, "{batch_calls} batch allocations");
            for (i, b) in builders.iter_mut().enumerate() {
                b.set_real_param(Model, "w", width(card(i))).unwrap();
                b.set_real_param(Model, "l", 1e-6).unwrap();
            }
            let mut devices = Vec::with_capacity(N);
            let mut builders = builders.into_iter();
            devices.push(setup(builders.next().unwrap()));
            let (_, calls) = measured(|| {
                for b in builders {
                    devices.push(setup(b));
                }
            });
            // Hits need no heap scratch. Misses own one key each, plus
            // occasional growth of the bounded weak model table.
            let budget = if distinct { N - 1 + 16 } else { 0 };
            assert!(
                calls <= budget,
                "distinct={distinct}, {calls} setup allocations"
            );
            for (i, a) in devices.iter_mut().enumerate() {
                assert_eq!(bits(a), expected[card(i)]);
            }
        }
    }
}
