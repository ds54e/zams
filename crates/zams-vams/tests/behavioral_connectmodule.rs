use zams_vams::{compile_vams, lint_source, parse_vams, AnalogStmt, Expr, PortDir, TopItem};

const SENSE: &str = "
    connectmodule sense #(parameter real threshold=0.7) (q, pin);
        output q;
        input pin;
        bits q;
        pad pin;
        assign q = V(pin) > threshold;
    endconnectmodule
    connectrules links;
        connect sense #(.threshold(0.8)) (pad, bits);
    endconnectrules
    discipline bits; domain discrete; enddiscipline
    discipline pad; potential Voltage; flow Current; enddiscipline";

#[test]
fn continuous_drive_binds_body_ports_and_forward_disciplines() {
    let file = parse_vams(SENSE).unwrap();
    let TopItem::ConnectModule(cm) = &file.items[0] else {
        panic!()
    };
    assert_eq!(cm.ports[0].dir, Some(PortDir::Output));
    assert_eq!(cm.ports[0].discipline.as_deref(), Some("bits"));
    assert_eq!(cm.ports[1].dir, Some(PortDir::Input));
    assert_eq!(cm.ports[1].discipline.as_deref(), Some("pad"));
    let [drive] = cm.assignments.as_slice() else {
        panic!()
    };
    assert_eq!(drive.lhs, "q");
    assert_eq!(&SENSE[drive.lhs_span.start..drive.lhs_span.end], "q");
    assert!(
        matches!(&drive.rhs, Expr::Binary { lhs, .. } if matches!(lhs.as_ref(), Expr::Branch(b) if b.p == "pin"))
    );
    assert!(lint_source(&file, Default::default()).is_empty());

    let src = format!(
        "{SENSE}
        module sink(input bits d); endmodule
        module top; pad x; sink u(x); endmodule"
    );
    let out = compile_vams(&src, &Default::default()).unwrap();
    let [inserted] = out.inserted_connectmodules.as_slice() else {
        panic!()
    };
    assert_eq!(inserted.connectmodule, "sense");
    assert_eq!(inserted.params["threshold"], 0.8);
}

#[test]
fn analog_bridges_keep_contributions_and_event_drives_without_builtin_supply() {
    let src = "
        connectmodule drive(input logic d, output electrical a);
            parameter real high=1.2;
            analog V(a) <+ transition(d ? high : 0, 0, 1n);
        endconnectmodule
        connectmodule sample(input electrical a, output logic d);
            analog @(cross(V(a)-0.6)) d = V(a) > 0.6;
        endconnectmodule
        connectrules links;
            connect drive (wire, electrical);
            connect sample (electrical, logic);
        endconnectrules";
    let file = parse_vams(src).unwrap();
    let errors = lint_source(&file, Default::default());
    assert!(errors.is_empty(), "{errors:?}");
    let [TopItem::ConnectModule(drive), TopItem::ConnectModule(sample), _] = file.items.as_slice()
    else {
        panic!()
    };
    assert!(
        matches!(&drive.analog_blocks[0].body, AnalogStmt::Contribute { lhs, rhs: Expr::Call { name, .. }, .. } if lhs.p == "a" && name == "transition")
    );
    assert!(
        matches!(&sample.analog_blocks[0].body, AnalogStmt::Event { body, .. } if matches!(body.as_ref(), AnalogStmt::Assign { lhs, .. } if lhs == "d"))
    );
}

#[test]
fn discipline_errors_point_to_the_drive_accessor_or_rule() {
    for (before, after, token) in [
        ("assign q", "assign pin", "pin"),
        ("assign q", "assign missing", "missing"),
        ("V(pin)", "V(q)", "V"),
        ("(pad, bits)", "(bits, pad)", "bits"),
        ("(pad, bits)", "(pad, thermal)", "thermal"),
        (
            "assign q = V(pin) > threshold;",
            "analog @(initial_step) pin = 0;",
            "pin",
        ),
    ] {
        let src = SENSE.replace(before, after);
        let file = parse_vams(&src).unwrap();
        let errors = lint_source(&file, Default::default());
        assert_eq!(errors.len(), 1, "{src}: {errors:?}");
        let error = &errors[0];
        assert_eq!(error.code, "VAMS-L002", "{error}");
        assert_eq!(&src[error.span.start..error.span.end], token, "{error}");
    }
}

#[test]
fn malformed_continuous_drives_are_rejected() {
    for bad in ["assign = 0;", "assign q 0;", "assign q = ;", "assign q = 1"] {
        let src = SENSE.replace("assign q = V(pin) > threshold;", bad);
        assert!(parse_vams(&src).is_err(), "{src}");
    }
}
