//! Exercise command handlers with their binding checks and exit classifications.
use crate::{analysis::campaign::study, machine, outcome, Exit, Result, Scratch};
use std::{
    env, fs,
    process::{Command, ExitCode},
};

const TEST_SHA: &str = "0123456789abcdef0123456789abcdef01234567";

#[test]
fn clean_version_matches_release_bytes() {
    assert_eq!(
        crate::version_line(Some(TEST_SHA), "false"),
        concat!("zams ", include_str!("../../../VERSION"))
    );
}

#[test]
fn dirty_version_marks_the_commit_and_fails_release_comparison() {
    let release = concat!("zams ", include_str!("../../../VERSION"));
    let dirty = crate::version_line(Some(TEST_SHA), "true");
    assert_eq!(dirty, format!("{release} {TEST_SHA}-dirty"));
    assert_ne!(dirty, release);
}

#[test]
fn archive_version_preserves_package_only_format_with_or_without_sha() {
    for sha in [None, Some(TEST_SHA)] {
        assert_eq!(
            crate::version_line(sha, "null"),
            concat!("zams ", include_str!("../../../VERSION"))
        );
    }
}

// The invocation report and solver settings are process-wide. Re-run just this
// test in a scratch directory so parallel tests never share either one.
pub(crate) fn isolated(vars: &[(&str, &str)], test: impl FnOnce() -> Result<()>) -> Result<()> {
    let thread = std::thread::current();
    let name = thread.name().unwrap();
    if env::var("CLI_TEST_CHILD").as_deref() == Ok(name) {
        outcome::start(true, None);
        return test();
    }
    let dir = Scratch::new()?;
    let output = Command::new(env::current_exe()?)
        .args(["--exact", name])
        .current_dir(&dir.0)
        .env("CLI_TEST_CHILD", name)
        .envs(vars.iter().copied())
        .output()?;
    assert!(
        output.status.success() && String::from_utf8_lossy(&output.stdout).contains("1 passed"),
        "{output:?}"
    );
    Ok(())
}

fn actimes(time: &str, extra: &[&str]) -> Result<()> {
    let mut args = [
        "sim",
        "--netlist",
        "d.sp",
        "--probe",
        "v(out)",
        "--actimes",
        time,
    ]
    .into_iter()
    .chain(extra.iter().copied())
    .map(str::to_owned)
    .collect();
    machine::prepare(&mut args)?;
    crate::dispatch(args)
}

#[test]
fn actimes_enforces_deck_assertions() -> Result<()> {
    isolated(&[], || {
        fs::write(
            "d.sp",
            "bias\nV1 out 0 DC 1 AC 1\nR1 out 0 1k\n.tran 1n 2n\n\
             .ac lin 1 1k 1k\n.assert v(out) max=0.5\n.end\n",
        )?;
        actimes("2n", &[])?;
        let report = outcome::report();
        assert_eq!(report.exit, Exit::Fail);
        assert_eq!(report.checks[0].kind, "assert");
        assert_eq!(report.checks[0].point, Some(0));
        Ok(())
    })
}

#[test]
fn actimes_accepts_settled_rc_after_31_time_constants() -> Result<()> {
    isolated(&[], || {
        fs::write(
            "d.sp",
            "RC
V1 in 0 PWL(0 0 1u 0 1.001u 1) AC 1
R1 in out 1k
C1 out 0 1n
.tran 10n 50u
.ac lin 1 1k 1k
.end
",
        )?;
        actimes("32u", &[])?;
        let report = outcome::report();
        assert_eq!(report.exit, Exit::Ok);
        assert!(report.fields["actimes"].contains(r#""ac":{"columns""#));
        Ok(())
    })
}

fn check_settled_pdn(volts: u32, capacitance: &str) -> Result<()> {
    isolated(&[], || {
        fs::write(
            "d.sp",
            format!(
                "DC supply
V1 in 0 DC {volts} AC 1
R1 in a 10m
L1 a out 1n
C1 out 0 {capacitance}
RL out 0 100
.tran 10n 50u
.ac lin 1 1k 1k
.end
"
            ),
        )?;
        actimes("50u", &[])?;
        let report = outcome::report();
        assert_eq!(report.exit, Exit::Ok);
        let result = &report.fields["actimes"];
        assert!(result.contains(r#""di":0e0,"#), "{result}");
        assert!(result.contains(r#""ac":{"columns""#), "{result}");
        Ok(())
    })
}

#[test]
fn actimes_ignores_pdn_roundoff_in_current_growth() -> Result<()> {
    check_settled_pdn(1, "10u")
}

#[test]
fn actimes_ignores_pdn_roundoff_above_one_pa_in_recapture() -> Result<()> {
    check_settled_pdn(12, "100u")
}

#[test]
fn actimes_rejects_csv_before_opening_the_deck() -> Result<()> {
    isolated(&[], || {
        let err = actimes("1u", &["-o", "out.csv"]).unwrap_err();
        assert_eq!(outcome::classify(err.as_ref()), Exit::Usage);
        assert!(err.to_string().contains(".csv"));
        assert!(!std::path::Path::new("out.csv").exists());
        Ok(())
    })
}

#[test]
fn actimes_validates_solver_environment() -> Result<()> {
    let key = format!("{}OSDI_BATCH", crate::env_compat::PREFIX);
    isolated(&[(&key, "7")], || {
        let err =
            crate::env_compat::validate_startup(env::vars_os().map(|(key, _)| key)).unwrap_err();
        assert_eq!(outcome::classify(err.as_ref()), Exit::Usage);
        assert!(err.to_string().contains(&key));
        Ok(())
    })
}

fn study_report(mode: &str, plan: &str) -> Result<outcome::Outcome> {
    fs::write("plan.json", plan)?;
    let status = study::run(&[mode.into(), "plan.json".into()])?;
    assert_eq!(status, ExitCode::SUCCESS);
    Ok(std::mem::take(&mut *outcome::report()))
}

#[test]
fn study_classifies_resistance_failure_during_assertion_transient() -> Result<()> {
    isolated(&[], || {
        // The resistor is valid at DC and turns negative during the assertion.
        fs::write(
            "d.sp",
            "assertion transient
.param code=0
Vbl q 0 {code}
Vqb qb 0 0.25
Vctrl ctrl 0 PWL(0 1 1n -1)
Rbad q 0 r='1k*v(ctrl)'
.tran 1n 2n
.assert v(q) max=2
.end
",
        )?;
        let Err(err) = study_report(
            "trim",
            r#"{"deck":"d.sp","analysis":"op","probe":"v(q)",
            "code_param":"code","code_min":0,"code_max":2,"target":1,"tol":0}"#,
        ) else {
            panic!("trim accepted negative resistance");
        };
        assert_eq!(outcome::classify(err.as_ref()), Exit::Exec);
        assert!(err.to_string().contains("rbad: behavioral resistance"));

        let mc = study_report(
            "sram",
            r#"{"vdd":1,"runs":2,"write":{
            "deck":"d.sp","sweep_source":"Vbl","probe_q":"v(q)","probe_qb":"v(qb)"}}"#,
        )?;
        assert_eq!(mc.exit, Exit::Fail);
        let y = &mc.fields["sram_yield"];
        assert!(y.contains(r#""passed":0,"failed":2,"unresolved":2"#), "{y}");
        Ok(())
    })
}

#[test]
fn sram_checks_nominal_and_counts_failed_assertions_in_yield() -> Result<()> {
    isolated(&[], || {
        // The write sweep always flips at 0.25 V. Only the sampled rail can fail.
        fs::write(
            "d.sp",
            "write
Vbl q 0 0
Vqb qb 0 0.25
Vdd dd 0 {agauss(1,0.2,1)}
R1 dd 0 1k
.tran 1n 2n
.assert v(dd) max=0.99
.end
",
        )?;
        let plan = r#"{"vdd":1,"runs":8,"seed":7,"write":{
            "deck":"d.sp","sweep_source":"Vbl","probe_q":"v(q)","probe_qb":"v(qb)"}}"#;
        let nominal = study_report("sram", &plan.replace(r#""runs":8"#, r#""runs":1"#))?;
        assert_eq!(nominal.exit, Exit::Fail);
        assert!(nominal
            .checks
            .iter()
            .any(|c| c.kind == "assert" && c.exit == Exit::Fail));
        let mc = study_report("sram", plan)?;
        assert_eq!(mc.exit, Exit::Fail);
        assert_eq!(mc.checks.len(), 1);
        let y = &mc.fields["sram_yield"];
        assert!(y.contains(r#""passed":3,"failed":5,"unresolved":5"#), "{y}");
        assert!(y.contains(r#""joint_yield":0.375"#), "{y}");
        Ok(())
    })
}

#[test]
fn trim_checks_only_selected_codes_before_dc_start() -> Result<()> {
    isolated(&[], || {
        fs::write(
            "d.sp",
            "trim
.param code=0 offset=0
V1 out 0 {code+offset}
V2 bias 0 {code}
R1 out 0 1k
.tran 1n 2n
.dc V2 1 2 1
.biaschk v(bias) max=1.5
.end
",
        )?;
        let report = study_report(
            "trim",
            r#"{"deck":"d.sp","analysis":"dc","probe":"v(out)",
            "code_param":"code","code_min":0,"code_max":3,"target":2,"tol":0,
            "corners":[{"name":"one","params":{"offset":1}},{"name":"two"}]}"#,
        )?;
        assert_eq!(report.exit, Exit::Fail);
        let checks: Vec<_> = report
            .checks
            .iter()
            .filter(|c| c.kind == "assert")
            .map(|c| (c.point, c.value, c.exit))
            .collect();
        assert_eq!(
            checks,
            [
                (Some(0), Some(1.), Exit::Ok),
                (Some(1), Some(2.), Exit::Fail)
            ]
        );
        Ok(())
    })
}

#[test]
fn trim_preserves_coded_deck_diagnostics() -> Result<()> {
    isolated(&[], || {
        fs::write(
            "d.sp",
            "trim\n.param code=0\n.dspf_include \"bad.dspf\"\nV1 out 0 {code}\n.end\n",
        )?;
        fs::write(
            "bad.dspf",
            "*|DSPF 1.0\n.subckt missing a b\nR1 a b 1k\n.ends\n",
        )?;
        let Err(err) = study_report(
            "trim",
            r#"{"deck":"d.sp","analysis":"op","probe":"v(out)",
            "code_param":"code","code_min":0,"code_max":2,"target":1,"tol":0}"#,
        ) else {
            panic!("invalid DSPF accepted");
        };
        let coded = err.downcast::<outcome::CodedError>()?;
        assert_eq!(coded.exit, Exit::Input);
        assert_eq!((coded.code, coded.line), ("STITCH-007", Some(3)));
        assert!(coded.file.ends_with("bad.dspf"));
        assert!(coded
            .message
            .starts_with(r#"trim corner "nominal": code 0: "#));
        Ok(())
    })
}

#[test]
fn faults_checks_only_the_golden_deck() -> Result<()> {
    isolated(&[], || {
        let plan = r#"{"deck":"d.sp","analysis":"op","probe":"v(out)","detect_delta":0.5,
            "faults":[{"name":"high","kind":"param","param":"rail","value":2}]}"#;
        for (limit, expected) in [(0.5, Exit::Fail), (1.5, Exit::Ok)] {
            fs::write(
                "d.sp",
                format!(
                    "fault\n.param rail=1\nV1 out 0 {{rail}}\nR1 out 0 1k\n\
                         .tran 1n 2n\n.assert v(out) max={limit}\n.end\n"
                ),
            )?;
            let report = study_report("faults", plan)?;
            assert_eq!(report.exit, expected);
            assert_eq!(report.checks.len(), 1);
            assert_eq!(report.checks[0].value, Some(1.));
        }
        Ok(())
    })
}

#[test]
fn bsim4_version_literals_and_warnings() -> Result<()> {
    // Capture the real stderr writer in a fresh copy of this test binary.
    // Repeated instances of a card must not repeat its diagnostic.
    let releases = [
        ("", false),
        ("4.5", true),
        ("4.500000e+0", true),
        ("4.50", true),
        ("4.500000e+0", true),
        ("4.5.0", true),
        ("4.6", true),
        ("4.62", true),
        ("4.6.5", true),
        ("4.7", true),
        ("4.8", false),
        ("4.8.0", false),
        ("4.8.3", false),
        ("4.83", false),
        ("4.8.12", false),
    ];
    let thread = std::thread::current();
    let name = thread.name().unwrap();
    if env::var("CLI_TEST_CHILD").as_deref() != Ok(name) {
        let output = Command::new(env::current_exe()?)
            .args(["--exact", name])
            .env("CLI_TEST_CHILD", name)
            .output()?;
        assert!(output.status.success(), "{output:?}");
        let stderr = String::from_utf8(output.stderr)?;
        let expected = releases.iter().filter(|(_, warn)| *warn).map(|&(raw, _)| {
            // SKY130A scientific notation is normalized in the diagnostic only.
            let version = if raw == "4.500000e+0" { "4.5" } else { raw };
            format!("warning: BSIM4 version={version} evaluated with 4.8.3 equations")
        });
        assert_eq!(
            stderr.lines().collect::<Vec<_>>(),
            expected.collect::<Vec<_>>()
        );
        return Ok(());
    }

    let dir = Scratch::new()?;
    let path = dir.0.join("versions.sp");
    let load = |raw: &str| -> Result<_> {
        let field = if raw.is_empty() {
            String::new()
        } else {
            format!("version={raw}")
        };
        fs::write(
            &path,
            format!(
                "version routing\n.model n nmos level=54 {field}\nVd d 0 1\n\
             M1 d d 0 0 n w=2u l=1u\nM2 d d 0 0 n w=1u l=1u\n.end"
            ),
        )?;
        let deck = crate::deck::load_deck(&path, &Default::default())?;
        let model = &deck.models["n"];
        assert_eq!(model.model_type, "bsim4_ecl");
        assert_eq!(
            model
                .strings
                .iter()
                .find(|(k, _)| k == "version")
                .map(|(_, v)| v.as_str()),
            (!raw.is_empty()).then_some(raw)
        );
        deck.circuit()
    };
    for (raw, _) in releases {
        load(raw)?;
    }
    // A dangling exponent sign fails before model selection.
    let malformed = load("4.500000e+").unwrap_err().to_string();
    assert!(
        malformed.contains("expected model parameter and value near version"),
        "{malformed}"
    );
    for raw in [
        "4.8.x",
        "4..5",
        "4.5.",
        "4.50.1",
        "4.9",
        "4.900000e+0",
        "bogus",
    ] {
        let error = load(raw).unwrap_err().to_string();
        assert!(
            error.contains(&format!("unsupported BSIM4 version={raw},")),
            "{raw}: {error}"
        );
    }
    Ok(())
}
