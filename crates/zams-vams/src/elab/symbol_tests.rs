use super::*;
use crate::{compile_typed_vams, compile_vams, AnalogElement};

const WIDTH: usize = 128;

fn leaf_declarations() -> String {
    let ports = (0..WIDTH).map(|i| format!("p{i}")).collect::<Vec<_>>();
    let ports = ports.join(", ");
    let mut src = format!("module leaf({ports});\ninout {ports};\nelectrical {ports};\n");
    for i in 0..WIDTH {
        writeln!(src, "electrical n{i};").unwrap();
        writeln!(src, "parameter real r{i} = 1;").unwrap();
        writeln!(src, "branch (n{i}, p{i}) b{i};").unwrap();
    }
    src
}

#[test]
fn large_instances_match_explicit_ir_and_flat_typed_law() {
    let mut src = leaf_declarations();
    for i in (0..WIDTH).rev() {
        writeln!(src, "analog I(b{i}) <+ V(b{i}) / r{i};").unwrap();
    }
    src.push_str("endmodule\nmodule top(inout electrical z, a);\n");
    let mut flat = String::from("module top(inout electrical z, a);\n");
    let mut expected = AnalogIr {
        module_name: "top_analog".into(),
        nodes: vec!["z".into(), "a".into()],
        ..Default::default()
    };
    for (cell, pins, base) in [("u", ["z", "a"], 2), ("v", ["a", "z"], 200)] {
        let mut overrides = Vec::new();
        let mut connections = Vec::new();
        for i in 0..WIDTH {
            let r = base + i;
            overrides.push(format!(".r{i}({r})"));
            connections.push(format!(".p{i}({})", pins[i % 2]));
            let param = format!("top_{cell}_r{i}");
            expected.params.insert(param.clone(), r as f64);
            expected
                .parameter_declarations
                .push(format!("localparam real {param} = {r};"));
        }
        overrides.reverse();
        connections.reverse();
        writeln!(
            src,
            "leaf #({}) {cell}({});",
            overrides.join(","),
            connections.join(",")
        )
        .unwrap();

        for i in (0..WIDTH).rev() {
            let pin = pins[i % 2];
            let node = format!("top_{cell}_n{i}");
            let branch = format!("top_{cell}_b{i}");
            let r = base + i;
            writeln!(
                flat,
                "electrical {node}; analog I({node}, {pin}) <+ V({node}, {pin}) / {r};"
            )
            .unwrap();
            expected.internal_nodes.push(node.clone());
            expected
                .branches
                .insert(branch.clone(), (node.clone(), pin.into()));
            expected.elements.push(AnalogElement::Resistor {
                instance: format!("top_{cell}"),
                p: node,
                n: pin.into(),
                rhs: format!("(V({branch}) / top_{cell}_r{i})"),
                branch: Some(branch),
                resistance: r as f64,
            });
        }
    }
    expected.internal_nodes.sort();
    src.push_str("endmodule");
    flat.push_str("endmodule");
    let opts = ElaborateOptions::default();
    let output = compile_vams(&src, &opts).unwrap();
    assert!(output.diagnostics.is_empty());
    assert_eq!(output.analog_ir, expected);
    let typed = compile_typed_vams(&src, &opts).unwrap();
    let reference = compile_typed_vams(&flat, &opts).unwrap();
    let mut nodes = Vec::new();
    for cell in ["u", "v"] {
        for i in (0..WIDTH).rev() {
            nodes.push(format!("top_{cell}_n{i}"));
        }
    }
    nodes.insert(1, "a".into());
    nodes.insert(3, "z".into());
    assert_eq!(typed.nodes(), nodes);
    assert_eq!(typed.fingerprint(), reference.fingerprint());
}

#[test]
fn large_scope_preserves_duplicate_and_reference_diagnostics() {
    let mut src = leaf_declarations();
    let start = src.len();
    src.push_str("electrical n127;\nparameter real r127 = 2;\nbranch (p1) b127, b127;\n");
    src.push_str("analog I(missing) <+ absent;\nendmodule");
    let span = |token: &str, offset: usize| {
        let start = offset + src[offset..].find(token).unwrap();
        let line = src[..start].matches('\n').count() + 1;
        let col = start - src[..start].rfind('\n').unwrap();
        Span::new(line, col, start, start + token.len())
    };
    let first_net = span("n127", 0);
    let first_branch = span("b127", 0);
    let duplicate = span("b127", start);
    for (errors, code) in [
        (
            compile_vams(&src, &Default::default()).unwrap_err(),
            "VAMS-ELAB007",
        ),
        (
            compile_typed_vams(&src, &Default::default()).unwrap_err(),
            "VAMS-TYPE001",
        ),
    ] {
        let branch_error = |span| {
            Diagnostic::error(
                "VAMS-ELAB011",
                span,
                format!(
                    "duplicate branch name 'b127' (first declared at line {}, column {})",
                    first_branch.line, first_branch.col
                ),
            )
        };
        let expected = [
            Diagnostic::error(
                "VAMS-ELAB007",
                span("parameter", start),
                "duplicate parameter declaration 'r127'",
            ),
            Diagnostic::error(
                "VAMS-ELAB011",
                span("n127", start),
                format!(
                    "module 'leaf' has a duplicate net declaration 'n127' \
                     (first declared at line {}, column {})",
                    first_net.line, first_net.col
                ),
            ),
            branch_error(duplicate),
            branch_error(span("b127", duplicate.end)),
            Diagnostic::error(
                code,
                span("I(missing)", start),
                "undeclared branch terminal 'missing' (no branch with that name in this scope)",
            ),
            Diagnostic::error(
                code,
                span("absent", start),
                "undeclared identifier 'absent' in analog expression (unresolved parameter or constant)",
            ),
        ];
        assert_eq!(errors, expected);
    }
}

#[test]
fn large_instance_reports_invalid_overrides_at_each_value() {
    let mut src = leaf_declarations();
    src.push_str("localparam real fixed = r127;\nendmodule\nmodule top(inout electrical x);\n");
    let line = src.lines().count() + 1;
    let start = src.len();
    let call = "leaf #(.r127(2), .r127(34), .fixed(56), .unknown(78)) u(";
    src.push_str(call);
    src.push_str(&["x"; WIDTH].join(","));
    src.push_str("); endmodule");
    let expected = [
        ("34", "duplicate parameter override r127 on top.u"),
        ("56", "cannot override localparam fixed on top.u"),
        ("78", "unknown parameter override unknown on top.u"),
    ]
    .map(|(token, message)| {
        let pos = call.find(token).unwrap();
        Diagnostic::error(
            "VAMS-ELAB007",
            Span::new(line, pos + 1, start + pos, start + pos + token.len()),
            message,
        )
    });
    let opts = ElaborateOptions::default();
    assert_eq!(compile_vams(&src, &opts).unwrap_err(), expected);
    assert_eq!(compile_typed_vams(&src, &opts).unwrap_err(), expected);
}
