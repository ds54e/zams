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

const LIBRARY: &str = "
discipline bits; domain discrete; enddiscipline
discipline pad; potential Voltage; flow Current; enddiscipline
connectmodule drive(input bits d, output pad a);
    parameter real vsup=2, vlo=vsup/8, vhi=vsup-vlo;
    parameter real tr=10p, tf=2*tr, r_on=30, r_off=1G;
    analog V(a) <+ transition(d == 1'b1 ? vhi : vlo, 0, 2*tr, tf+tr);
endconnectmodule
connectmodule feedback(input pad a, output bits q);
    parameter real vsup=2, vlo=vsup/4, vhi=vsup-vlo;
    analog begin
        @(above(vlo-V(a))) q = 1'b0;
        @(cross(V(a)-vhi,+1)) q = 1;
    end
endconnectmodule";

#[test]
fn mixed_disciplines_lower_the_selected_body_after_rule_overrides() {
    use zams_api::{AmsManifest, Direction};
    use zams_vams::connect::SenseEvent;
    let src = format!(
        "{LIBRARY}
        discipline unrelated; domain discrete; enddiscipline
        connectrules links;
            connect other (unrelated, electrical);
            connect drive #(.vsup(4), .tr(20p), .r_on(25), .r_off(2G)) (bits, pad);
            connect feedback #(.vsup(4), .vlo(0.5)) (pad,bits);
        endconnectrules
        module controller(output bits tx, input bits rx); endmodule
        module top; electrical a,b; controller u(a,b); endmodule"
    );
    let opts = Default::default();
    let out = compile_vams(&src, &opts).unwrap();
    let parsed = parse_vams(&src).unwrap();
    let from_ast = zams_vams::elaborate(&parsed, &opts).unwrap();
    assert_eq!(
        from_ast.inserted_connectmodules,
        out.inserted_connectmodules
    );
    assert_eq!(
        AmsManifest::parse(&out.ams_toml).unwrap().content_hash(),
        out.manifest.content_hash()
    );
    let [drive, sense] = out.inserted_connectmodules.as_slice() else {
        panic!()
    };
    assert_eq!(drive.direction, Direction::L2e);
    assert_eq!(drive.connectmodule, "drive");
    let m = drive.logic_model.unwrap();
    assert_eq!((m.vsup, m.rhi, m.rlo, m.rz), (4., 25., 25., 2e9));
    assert_eq!(m.drive_ratios, [0.125, 0.875]);
    assert!((m.tr.unwrap() - 40e-12).abs() < 1e-24);
    assert!((m.tf.unwrap() - 60e-12).abs() < 1e-24);
    assert_eq!(sense.direction, Direction::E2l);
    assert_eq!(sense.connectmodule, "feedback");
    let m = sense.logic_model.unwrap();
    assert_eq!(m.events, [SenseEvent::Above, SenseEvent::Cross]);
    assert_eq!((m.low_ratio, m.high_ratio), (0.125, 0.875));
    let overrides = [("vsup".into(), 4.), ("vlo".into(), 0.5)].into();
    assert_eq!(
        parsed.logic_connectmodule("feedback", &overrides).unwrap(),
        m
    );
}

#[test]
fn event_thresholds_and_single_comparators_come_from_expressions() {
    use zams_vams::connect::SenseEvent;
    for literal in ["1'bX", "1'bz", "1'b10"] {
        let src = LIBRARY.replace("1'b0", literal);
        let errors = parse_vams(&src).unwrap_err();
        let span = errors[0].span;
        assert_eq!(&src[span.start..span.end], literal);
    }
    for body in [
        "assign q = V(a) > trip;",
        "analog @(cross(V(a)-trip)) q = V(a) > trip;",
        "analog begin @(above(V(a)-trip)) q = 1; @(cross(trip-V(a),1)) q = 0; end",
    ] {
        let src = format!(
            "connectmodule c(input electrical a, output logic q);
            parameter real vsup=1.2, trip=vsup/2; {body} endconnectmodule"
        );
        let model = parse_vams(&src)
            .unwrap()
            .logic_connectmodule("c", &Default::default())
            .unwrap();
        assert_eq!((model.low_ratio, model.high_ratio), (0.5, 0.5));
        assert_eq!(
            model.events[1],
            if body.contains("above") {
                SenseEvent::Above
            } else {
                SenseEvent::Cross
            }
        );
    }
}

#[test]
fn continuous_comparators_respect_equality_in_both_operand_orders() {
    for (expr, at_trip) in [
        ("V(a) > 1", false),
        ("1 < V(a)", false),
        ("V(a) >= 1", true),
        ("1 <= V(a)", true),
    ] {
        let src = format!(
            "connectmodule c(input electrical a, output logic q);
             assign q = {expr}; endconnectmodule"
        );
        let model = parse_vams(&src)
            .unwrap()
            .logic_connectmodule("c", &Default::default())
            .unwrap();
        let sample = |pad| model.initial_event(pad, model.vsup, model.vss);
        assert_eq!(sample(1_f64.next_down()), Some(false), "{expr}");
        assert_eq!(sample(1.), Some(at_trip), "{expr}");
        assert_eq!(sample(1_f64.next_up()), Some(true), "{expr}");
        assert_eq!(model.initial_event(2., 3.6, 0.), Some(at_trip), "{expr}");
    }
}

#[test]
fn event_comparisons_do_not_become_continuous_assignments() {
    let lower = |expr: &str| {
        let src = format!(
            "connectmodule c(input electrical a, output logic q);
             analog @(cross(V(a)-1)) q = {expr}; endconnectmodule"
        );
        parse_vams(&src)
            .unwrap()
            .logic_connectmodule("c", &Default::default())
    };
    let model = lower("V(a) > 1").unwrap();
    assert_eq!(model.initial_event(1.5, 1.8, 0.), None);
    for expr in ["V(a) >= 1", "1 <= V(a)"] {
        let error = lower(expr).unwrap_err();
        assert!(error.message.contains("inclusive comparison"), "{error}");
    }
}

#[test]
fn invalid_library_bindings_are_located_in_the_source() {
    for (before, after, name, reason) in [
        ("r_on=30", "r_on=0", "drive", "r_on"),
        ("r_off=1G", "r_off=-1", "drive", "r_off"),
        ("tf=2*tr", "tf=-1p", "drive", "tf"),
        ("vhi=vsup-vlo", "vhi=vsup+vlo", "drive", "vhi"),
        ("2*tr, tf+tr", "-tr, tf+tr", "drive", "transition rise"),
        (
            "vlo-V(a)",
            "V(a)-vlo",
            "feedback",
            "unsupported connectmodule",
        ),
        (
            "+1)) q = 1",
            "-1)) q = 0",
            "feedback",
            "multiple connectmodule guards",
        ),
    ] {
        let src = LIBRARY.replace(before, after);
        let err = parse_vams(&src)
            .unwrap()
            .logic_connectmodule(name, &Default::default())
            .unwrap_err();
        assert!(err.span.line > 1 && err.message.contains(reason), "{err}");
    }
}

#[test]
fn directional_guards_preserve_polarity_and_the_bound_signal() {
    use zams_vams::connect::SenseEvent;
    let src = "connectmodule rx(input electrical a, input electrical b, output logic q);
        parameter real vss=0.2, vsup=2.2, trip=1.2;
        analog @(above(-(trip - V(a)))) q = 1;
        endconnectmodule";
    let lower = |src: &str| {
        parse_vams(src)
            .unwrap()
            .logic_connectmodule("rx", &Default::default())
    };
    let m = lower(src).unwrap();
    assert_eq!(m.events, [SenseEvent::Disabled, SenseEvent::Above]);
    assert_eq!(m.initial_event(1.2, 2.2, 0.2), None);
    assert_eq!(m.initial_event(1.3, 2.2, 0.2), Some(true));
    assert_eq!(m.initial_event(1.3, 3.2, 0.2), None);
    let different_pad = src.replace(
        "endconnectmodule",
        "analog @(cross(V(b)-0.6,-1)) q = 0; endconnectmodule",
    );
    let error = lower(&different_pad).unwrap_err();
    assert!(error.message.contains("same input and output"), "{error}");
    let wrong_comparison = src.replace("q = 1", "q = V(b) > trip");
    let error = lower(&wrong_comparison).unwrap_err();
    assert!(
        error.message.contains("unsupported connectmodule"),
        "{error}"
    );
}

#[test]
fn direct_library_binding_checks_override_values_and_port_disciplines() {
    let ast = parse_vams(LIBRARY).unwrap();
    for (key, value) in [
        ("typo", 1.),
        ("vsup", f64::INFINITY),
        ("r_on", 0.),
        ("tr", -1.),
    ] {
        let error = ast
            .logic_connectmodule("drive", &[(key.into(), value)].into())
            .unwrap_err();
        assert!(error.message.contains(key), "{error}");
    }
    let invalid =
        parse_vams("connectmodule c(input electrical a, output electrical b); endconnectmodule")
            .unwrap();
    let error = invalid
        .logic_connectmodule("c", &Default::default())
        .unwrap_err();
    assert!(error.message.contains("logic and electrical"), "{error}");
}

#[test]
fn bidirectional_bridge_uses_referenced_logic_port_and_per_parameter_override_status() {
    let src = "connectmodule pad(input logic en, inout electrical a, inout logic d);
            parameter real vsup=2, copy=vsup;
            localparam real high = $param_given(copy) ? 0.5 : ($param_given(vsup) ? copy : copy/2);
            analog begin
                V(a) <+ transition(d ? high : 0, 0, 1p);
                @(above(+V(a)-vsup/2)) d = 1;
            end
        endconnectmodule
        connectrules links; connect pad #(.vsup(2)) (electrical,logic); endconnectrules
        module dig(inout logic d); endmodule
        module top; electrical io; dig u(io); endmodule";
    let ast = parse_vams(src).unwrap();
    let default = ast.logic_connectmodule("pad", &Default::default()).unwrap();
    assert_eq!(default.drive_ratios, [0., 0.5]);
    let out = compile_vams(src, &Default::default()).unwrap();
    let inserted = &out.inserted_connectmodules[0];
    assert_eq!(inserted.direction, zams_api::Direction::Bidir);
    assert_eq!(inserted.connectmodule, "pad");
    let model = inserted.logic_model.unwrap();
    assert_eq!(model.drive_ratios, [0., 1.]);
    assert_eq!(model.initial_event(1.1, 2., 0.), Some(true));
}
