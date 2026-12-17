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
fn idt_preserves_initial_condition_and_reset_expression() {
    check_behavioral_current("idt(V(sense, n))");
    check_behavioral_current("idt(V(sense, n), level, (V(p, n) > 0))");
}
