//! Regression coverage for behavioral contributions through Verilog-A emission.

use zams_vams::{compile_vams, AccessKind, AnalogElement, AnalogIr};

fn compile(contribution: &str) -> AnalogIr {
    let src = format!(
        "module model(inout electrical p, n, sense);
            parameter real level = 1.8;
            parameter real td = 1n, rise = 2n, fall = 4n;
            analog {contribution}
        endmodule"
    );
    compile_vams(&src, &Default::default()).unwrap().analog_ir
}

#[test]
fn transition_folds_timing_and_defaults_fall_to_rise() {
    for (args, expected_fall) in [("level, td, rise", 2e-9), ("level, td, rise, fall", 4e-9)] {
        let ir = compile(&format!("V(p,n) <+ transition({args});"));
        let [AnalogElement::Transition {
            p,
            n,
            target,
            delay,
            tr,
            tf,
            ..
        }] = ir.elements.as_slice()
        else {
            panic!("unexpected lowering: {:?}", ir.elements);
        };
        assert_eq!(
            (p.as_str(), n.as_str(), target.as_str()),
            ("p", "n", "level")
        );
        assert_eq!((*delay, *tr, *tf), (1e-9, 2e-9, expected_fall));
        let va = ir.emit_openvaf_va();
        assert!(
            va.contains(&format!("V(p, n) <+ transition({args});")),
            "{va}"
        );
    }
}

#[test]
fn transition_distinguishes_omitted_edges_from_explicit_zero() {
    for (args, expected) in [
        ("level", (0., 1e-12, 1e-12)),
        ("level, td", (1e-9, 1e-12, 1e-12)),
        ("level, td, 0", (1e-9, 0., 0.)),
        ("level, td, rise, 0", (1e-9, 2e-9, 0.)),
    ] {
        let ir = compile(&format!("V(p,n) <+ transition({args});"));
        let [AnalogElement::Transition { delay, tr, tf, .. }] = ir.elements.as_slice() else {
            panic!("unexpected lowering: {:?}", ir.elements);
        };
        assert_eq!((*delay, *tr, *tf), expected, "{args}");
        let va = ir.emit_openvaf_va();
        assert!(
            va.contains(&format!("V(p, n) <+ transition({args});")),
            "{va}"
        );
    }
}

#[test]
fn ddt_keeps_differential_sense_separate_from_output() {
    let ir = compile("I(p,n) <+ 3*ddt(V(sense,p));");
    let [AnalogElement::Ddt {
        p,
        n,
        arg_p,
        arg_n,
        gain,
        ..
    }] = ir.elements.as_slice()
    else {
        panic!("unexpected lowering: {:?}", ir.elements);
    };
    assert_eq!((p.as_str(), n.as_str()), ("p", "n"));
    assert_eq!((arg_p.as_str(), arg_n.as_str()), ("sense", "p"));
    assert_eq!(*gain, 3.0);
    let va = ir.emit_openvaf_va();
    assert!(va.contains("I(p, n) <+ (3 * ddt(V(sense, p)));"), "{va}");
}

fn check_behavioral_current(rhs: &str) {
    let contribution = format!("I(p, n) <+ {rhs};");
    let ir = compile(&contribution);
    assert!(
        matches!(
            ir.elements.as_slice(),
            [AnalogElement::BehavioralContrib { kind: AccessKind::Current, p, n, rhs: lowered, .. }]
                if p == "p" && n == "n" && lowered == rhs
        ),
        "{:?}",
        ir.elements
    );
    let va = ir.emit_openvaf_va();
    assert!(va.contains(&contribution), "{va}");
}

#[test]
fn absdelay_preserves_delay_and_optional_maxdelay() {
    check_behavioral_current("absdelay(V(sense, n), td)");
    check_behavioral_current("absdelay(V(sense, n), td, fall)");
}

#[test]
fn absdelay_accepts_inclusive_bounds_and_a_bounded_variable_delay() {
    check_behavioral_current("absdelay(V(sense, n), 0, 0)");
    check_behavioral_current("absdelay(V(sense, n), rise, rise)");
    check_behavioral_current("absdelay(V(sense, n), V(p, n), fall)");
}

#[test]
fn absdelay_diagnostics_distinguish_the_delay_from_its_bound() {
    for (args, token, code, reason) in [
        (
            "late, limit",
            "late",
            "VAMS-ELAB007",
            "between zero and maxdelay",
        ),
        ("V(p, n)", "V", "VAMS-TYPE001", "time-independent"),
        ("0, V(p, n)", "V", "VAMS-TYPE001", "time-independent"),
        ("0, -limit", "-", "VAMS-TYPE001", "nonnegative"),
    ] {
        let src = format!(
            "module model(inout electrical p, n);
                parameter real limit = 1n, late = 2*limit;
                analog I(p,n) <+ absdelay(V(p,n), {args});
            endmodule"
        );
        let errors = compile_vams(&src, &Default::default()).unwrap_err();
        let err = &errors[0];
        assert_eq!(err.code, code, "{args}: {err}");
        assert!(err.message.contains(reason), "{args}: {err}");
        assert_eq!(err.span.start, src.rfind(token).unwrap(), "{args}: {err}");
        assert_eq!(&src[err.span.start..err.span.end], token);
    }
}

#[test]
fn idt_preserves_initial_condition_and_reset_expression() {
    check_behavioral_current("idt(V(sense, n))");
    check_behavioral_current("idt(V(sense, n), level, (V(p, n) > 0))");
}

#[test]
fn malformed_inputs_have_sliceable_diagnostics_and_bounded_nesting() {
    let duplicate = zams_vams::parse_vams("module m; genvar i,i; endmodule").unwrap_err();
    assert!(duplicate[0].message.contains("duplicate genvar"));
    for body in [
        format!("I(p) <+ {}1;", "-".repeat(5000)),
        format!("I(p) <+ {}1;", "1+".repeat(5000)),
        format!("I(p) <+ {}1;", "sin(".repeat(5000)),
        format!("{} I(p) <+ 1;", "begin ".repeat(5000)),
        "I(p) <+ π;".into(),
        "I(p) <+ V(p[1]);".into(),
        "I(p) <+ laplace_nd(V(p), {1,}, {1,2});".into(),
        "I(p) <+ idt(V(p),0,);".into(),
        "@(above(sqrt(-1))) ;".into(),
        "@(timer(-1n,1p)) ;".into(),
    ] {
        let src = format!("module m(inout electrical p); analog {body} endmodule");
        let errors = zams_vams::parse_vams(&src).unwrap_err();
        assert!(!errors.is_empty());
        for error in errors {
            assert!(
                src.get(error.span.start..error.span.end).is_some(),
                "{error}"
            );
        }
    }
}

#[test]
fn analysis_names_survive_emission_and_invalid_queries_are_rejected() {
    for name in ["dc", "tran", "ac", "noise"] {
        let call = format!("analysis(\"{name}\")");
        let va = compile(&format!("I(p) <+ {call} ? V(n) : 0;")).emit_openvaf_va();
        assert!(va.contains(&call), "{va}");
    }
    for query in [
        "analysis()",
        "analysis(V(p))",
        r#"analysis("dc", 1)"#,
        r#"analysis("")"#,
    ] {
        let src = format!("module m(inout electrical p); analog I(p) <+ {query}; endmodule");
        let err = compile_vams(&src, &Default::default()).unwrap_err();
        assert!(err[0].message.contains("analysis"), "{err:?}");
    }
}
