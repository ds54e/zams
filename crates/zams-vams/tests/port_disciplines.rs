//! Port declarations and mixed-signal boundaries through the public frontend.

use zams_api::Direction;
use zams_vams::{compile_vams, parse_vams, PortDir, Severity, TopItem};

#[test]
fn split_declarations_preserve_header_order_and_apply_directions_by_name() {
    for body in [
        "electrical a, b; logic d, q; output q, a; input d; inout b;",
        "output q, a; input d; inout b; electrical a, b; logic d, q;",
    ] {
        let src = format!("module m(d, a, b, q); {body} endmodule");
        let ast = parse_vams(&src).unwrap();
        let TopItem::Module(module) = &ast.items[0] else {
            panic!("expected module");
        };
        let ports: Vec<_> = module
            .ports
            .iter()
            .map(|p| (p.name.as_str(), p.dir, p.discipline.as_deref()))
            .collect();
        assert_eq!(
            ports,
            [
                ("d", Some(PortDir::Input), Some("logic")),
                ("a", Some(PortDir::Output), Some("electrical")),
                ("b", Some(PortDir::Inout), Some("electrical")),
                ("q", Some(PortDir::Output), Some("logic")),
            ],
            "{body}"
        );
    }
}

#[test]
fn completing_a_port_direction_rejects_a_changed_discipline_at_the_new_type() {
    for (original, conflicting) in [("logic", "electrical"), ("electrical", "logic")] {
        for dir in ["input", "output", "inout"] {
            let src = format!("module m({original} pin);\n  {dir} {conflicting} pin; endmodule");
            let errors = parse_vams(&src).unwrap_err();
            let [err] = errors.as_slice() else {
                panic!("expected one diagnostic for {src}, got {errors:?}");
            };
            assert_eq!((err.severity, err.code), (Severity::Error, "VAMS-L002"));
            assert_eq!(err.span.line, 2);
            assert_eq!(&src[err.span.start..err.span.end], conflicting);
            assert!(err.message.contains("port 'pin'"));
            assert!(err.message.contains(&format!("expected '{original}'")));
            assert!(err.message.contains(&format!("actual '{conflicting}'")));
        }
    }
}

#[test]
fn electrical_child_directions_determine_bridges_on_internal_logic_nets() {
    // No logic port supplies a direction. Two separate electrical ports on
    // the shared net must produce a single bidirectional bridge.
    let src = "
        module cell(load, source, pad);
          electrical load, source, pad;
          input load; output source; inout pad;
        endmodule
        module top;
          logic tx, rx, io, shared;
          electrical local_a, local_b, local_c;
          cell first(tx, rx, io);
          cell second(.source(shared), .pad(local_a), .load(shared));
          cell third(local_a, local_b, local_c);
        endmodule";
    let out = compile_vams(src, &Default::default()).unwrap();
    assert_eq!(out.inserted_connectmodules.len(), 4);
    assert_eq!(out.manifest.boundaries.len(), 4);
    for (path, direction, from, to) in [
        ("top.tx", Direction::L2e, "logic", "electrical"),
        ("top.rx", Direction::E2l, "electrical", "logic"),
        ("top.io", Direction::Bidir, "logic", "electrical"),
        ("top.shared", Direction::Bidir, "logic", "electrical"),
    ] {
        let bridge = out
            .inserted_connectmodules
            .iter()
            .find(|cm| cm.net_hier_path == path)
            .unwrap_or_else(|| panic!("missing bridge on {path}"));
        assert_eq!(bridge.direction, direction, "{path}");
        assert_eq!(bridge.from_discipline, from, "{path}");
        assert_eq!(bridge.to_discipline, to, "{path}");
        assert!(
            out.manifest
                .boundaries
                .iter()
                .any(|b| b.hier_path == path && b.direction == direction),
            "{path}"
        );
    }
}
