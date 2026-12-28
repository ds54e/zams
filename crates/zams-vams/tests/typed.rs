#[path = "typed/laplace.rs"]
mod laplace;

use zams_vams::{
    compile_typed_vams, compile_typed_vams_for_circuit,
    typed::{Capabilities, Trigger},
    AccessKind, BinaryOp, TypedAnalogIr,
};

fn compile(statements: &str) -> TypedAnalogIr {
    let src =
        format!("module device(inout electrical a,b,c); analog begin {statements} end endmodule");
    compile_typed_vams(&src, &Default::default()).unwrap()
}

#[test]
fn conditional_kind_changes_reset_only_the_selected_path() {
    for (body, off, on) in [
        ("I(a) <+ 1; if (V(c)) V(a) <+ 2; I(a) <+ 3;", 4., 3.),
        (
            "I(a) <+ 1; if (V(c)) begin V(a) <+ 2; I(a) <+ 3; end",
            1.,
            3.,
        ),
        (
            "I(a) <+ 1; if (V(c)) begin if (V(b)) V(a) <+ 2; end I(a) <+ 3;",
            4.,
            3.,
        ),
    ] {
        let mut opts = zams_vams::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let src = format!("module m(inout electrical a,b,c); analog begin {body} end endmodule");
        let ir = compile_typed_vams(&src, &opts).unwrap();
        assert!(ir
            .contributions()
            .iter()
            .all(|r| r.kind == AccessKind::Current));
        for (c, expected) in [(0., off), (1., on)] {
            let bias: Vec<_> = ir
                .nodes()
                .iter()
                .map(|node| if node == "c" { c } else { 1. })
                .collect();
            let result = ir.evaluate(&bias).unwrap();
            assert_eq!(
                result.branches.iter().map(|r| r.f).sum::<f64>(),
                expected,
                "{body}"
            );
        }
    }
}

#[test]
fn conditional_state_reset_requires_replacement_on_every_path() {
    for term in ["ddt(V(a))", "white_noise(1)", "flicker_noise(1, 1)"] {
        let ir = compile(&format!(
            "I(a) <+ {term}; if (V(c)) V(a) <+ 1; else V(a) <+ 2;"
        ));
        assert_eq!(ir.contributions().len(), 1);
        assert_eq!(ir.contributions()[0].kind, AccessKind::Voltage);
        assert!(!ir.capabilities().contains(Capabilities::DDT));
        assert!(ir.noise_rows().is_empty() && ir.flicker_rows().is_empty());
        let src = format!(
            "module m(inout electrical a,c); analog begin
            I(a) <+ {term}; if (V(c)) V(a) <+ 1; I(a) <+ 3; end endmodule"
        );
        let err = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert!(err[0].message.contains("conditional reset"), "{err:?}");
    }
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "actual {actual:e}, expected {expected:e}, tolerance {tolerance:e}"
    );
}

fn check_fd(ir: &TypedAnalogIr, bias: &[f64]) {
    let center = ir.evaluate(bias).unwrap();
    let h = 1e-5;
    for col in 0..bias.len() {
        let mut x = bias.to_vec();
        x[col] += h;
        let plus = ir.evaluate(&x).unwrap();
        x[col] = bias[col] - h;
        let minus = ir.evaluate(&x).unwrap();
        for (i, row) in center.branches.iter().enumerate() {
            let (plus, minus) = (&plus.branches[i], &minus.branches[i]);
            close(row.df_dv[col], (plus.f - minus.f) / (2. * h), 1e-7);
            close(row.dq_dv[col], (plus.q - minus.q) / (2. * h), 1e-7);
        }
    }
}

#[test]
fn duplicate_module_reports_the_second_definition() {
    let src = "module load(inout electrical p); analog I(p) <+ V(p); endmodule
module load(inout electrical p); analog I(p) <+ 2*V(p); endmodule";
    let errors = zams_vams::compile_typed_vams_for_circuit(src, &Default::default()).unwrap_err();
    assert_eq!(errors[0].code, "VAMS-ELAB011");
    assert_eq!(errors[0].span.line, 2);
    assert!(errors[0].message.contains("duplicate module 'load'"));
}

#[test]
fn duplicate_modules_keep_the_original_location_even_with_other_lint_errors() {
    let src = "  module cell; endmodule
module Cell; endmodule
module cell(input typo p); endmodule
  module cell; endmodule
module top; endmodule";
    let opts = zams_vams::ElaborateOptions {
        top_module: Some("top".into()),
        ..Default::default()
    };
    for errors in [
        compile_typed_vams(src, &opts).unwrap_err(),
        zams_vams::compile_typed_vams_for_circuit(src, &opts).unwrap_err(),
        zams_vams::compile_vams(src, &opts).unwrap_err(),
    ] {
        let duplicates: Vec<_> = errors.iter().filter(|d| d.code == "VAMS-ELAB011").collect();
        assert_eq!(duplicates.len(), 2, "{errors:?}");
        for (d, location) in duplicates.iter().zip([(3, 1), (4, 3)]) {
            assert_eq!((d.span.line, d.span.col), location);
            assert!(d.message.contains("duplicate module 'cell'"));
            assert!(d.message.contains("first defined at line 1, column 3"));
        }
        assert!(errors.iter().any(|d| d.code == "VAMS-L002"));
    }
}

#[test]
fn hierarchy_binds_parameters_terminals_and_both_jacobians() {
    let src = "module leaf(inout electrical p,n,g);
      parameter real k=1;
      analog begin
        I(p,n) <+ k*(exp(V(p,n))*V(g,n) + ddt(V(p,n)**3 - 2*V(g,n))) / 2;
        V(g) <+ -ddt(V(n,p)) + 0.5;
      end
    endmodule
    module top(inout electrical a,b,c);
      parameter real gain=2;
      leaf #(.k(2*gain)) x(.p(a),.g(c),.n(b));
      leaf y(b,a,c);
    endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.capabilities().bits(), Capabilities::DDT);
    assert_eq!(ir.nodes(), ["a", "b", "c"]);
    assert_eq!(ir.contributions().len(), 4);
    let branch = &ir.contributions()[0];
    assert_eq!(
        (branch.kind, branch.positive, branch.negative),
        (AccessKind::Current, Some(0), Some(1))
    );
    let branch = &ir.contributions()[1];
    assert_eq!(
        (branch.kind, branch.positive, branch.negative),
        (AccessKind::Voltage, Some(2), None)
    );
    let bias = [-0.2, 0.3, 1.4];
    let rows = ir.evaluate(&bias).unwrap().branches;
    for (i, p, n, k) in [(0, 0, 1, 2.), (2, 1, 0, 0.5)] {
        let v = bias[p] - bias[n];
        let w = bias[2] - bias[n];
        let e = k * v.exp();
        let row = &rows[i];
        close(row.f, e * w, 1e-8);
        close(row.q, k * (v.powi(3) - 2. * w), 1e-8);
        for (col, df, dq) in [
            (p, e * w, 3. * k * v * v),
            (n, -e * (w + 1.), k * (2. - 3. * v * v)),
            (2, e, -2. * k),
        ] {
            close(row.df_dv[col], df, 1e-8);
            close(row.dq_dv[col], dq, 1e-8);
        }
        close(rows[i + 1].f, 0.5, 1e-8);
        close(rows[i + 1].q, v, 1e-8);
        assert_eq!(rows[i + 1].df_dv, [0.; 3]);
        close(rows[i + 1].dq_dv[p], 1., 1e-8);
        close(rows[i + 1].dq_dv[n], -1., 1e-8);
    }
    check_fd(&ir, &bias);
}

#[test]
fn memoryless_builtins_and_variable_exponent() {
    let ir = compile(
        "I(a,b) <+ sin(V(a))*cos(V(b)) - ln(V(b))/sqrt(V(a)) + pow(V(a),V(b)) + tanh(V(a,b));
                      I(a) <+ 7; I(b) <+ V(a,a);",
    );
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::MEMORYLESS | Capabilities::ADJOINT
    );
    let bias = [1.3_f64, 0.8_f64];
    let [a, b] = bias;
    let t = (a - b).tanh();
    let val = ir.evaluate(&bias).unwrap();
    let row = &val.branches[0];
    close(
        row.f,
        a.sin() * b.cos() - b.ln() / a.sqrt() + a.powf(b) + t,
        1e-8,
    );
    close(
        row.df_dv[0],
        a.cos() * b.cos() + 0.5 * b.ln() / a.powf(1.5) + b * a.powf(b - 1.) + 1. - t * t,
        1e-8,
    );
    close(
        row.df_dv[1],
        -a.sin() * b.sin() - 1. / (b * a.sqrt()) + a.powf(b) * a.ln() - 1. + t * t,
        1e-8,
    );
    assert_eq!(row.q, 0.);
    assert_eq!(row.dq_dv, [0.; 2]);
    assert_eq!(val.branches[1].f, 7.);
    assert_eq!(val.branches[2].df_dv, [0.; 2]);
    check_fd(&ir, &bias);
}

#[test]
fn limexp_tangent_and_newton_replay_match_the_exact_exponential_at_convergence() {
    let ir = compile("I(a) <+ limexp(V(a))/exp(40); I(b) <+ ddt(limexp(V(b)));");
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::LIMEXP | Capabilities::DDT | Capabilities::ADJOINT
    );
    let bias = [42., -1.];
    let first = ir.evaluate_with_limits(&bias, 300.15, None).unwrap();
    assert!(first.limited);
    assert_eq!(first.limiter_points, [40., -1.]);
    close(first.branches[0].f, 3., 1e-8);
    close(first.branches[0].df_dv[0], 1., 1e-8);
    close(first.branches[1].q, (-1f64).exp(), 1e-8);
    close(first.branches[1].dq_dv[1], (-1f64).exp(), 1e-8);
    check_fd(&ir, &bias);
    let second = ir
        .evaluate_with_limits(&bias, 300.15, Some(&first.limiter_points))
        .unwrap();
    assert!(second.limited);
    assert_eq!(second.limiter_points, [41., -1.]);
    let settled = ir
        .evaluate_with_limits(&bias, 300.15, Some(&second.limiter_points))
        .unwrap();
    assert!(!settled.limited);
    close(settled.branches[0].f, 2f64.exp(), 1e-8);
    close(settled.branches[0].df_dv[0], 2f64.exp(), 1e-8);
    assert_eq!(first, ir.evaluate_with_limits(&bias, 300.15, None).unwrap());
}

#[test]
fn rejects_unsupported_syntax_and_invalid_derivative_forms_at_the_source() {
    for (expr, token) in [
        ("idt(V(b))", "idt"),
        ("laplace_nd(1,2)", "laplace_nd"),
        ("zi_np(1,2)", "zi_np"),
        ("ddt()", "ddt"),
        ("limexp(1,2)", "limexp"),
        ("mystery(V(a))", "mystery"),
        ("gain", "gain"),
        ("I(a,b)", "I"),
        ("ddt(ddt(V(a)))", "ddt"),
        ("V(b) * ddt(V(a))", "*"),
        ("1 / ddt(V(a))", "/"),
        ("sin(ddt(V(a)))", "sin"),
        ("1 ? V(a) : idt(1)", "idt"),
    ] {
        let src = format!("module d(inout electrical a,b);\nanalog I(a) <+ {expr}; endmodule");
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(err.code, "VAMS-TYPE001", "{expr}: {err}");
        assert_eq!(&src[err.span.start..err.span.end], token, "{expr}");
    }
    for stmt in ["@(cross(V(a))) I(a) <+ 1;", "sample = V(a);"] {
        let src = format!("module d(inout electrical a); analog {stmt} endmodule");
        assert!(
            compile_typed_vams(&src, &Default::default()).is_err(),
            "{stmt}"
        );
    }
}

#[test]
fn invalid_bias_state_and_numeric_domains_report_errors() {
    let ir = compile("I(a) <+ sqrt(V(a)) + limexp(V(a));");
    for bad in [&[][..], &[0., 1.], &[f64::NAN], &[f64::INFINITY]] {
        assert_eq!(ir.evaluate(bad).unwrap_err().code, "VAMS-EVAL001");
    }
    for bad in [&[][..], &[f64::NAN]] {
        assert_eq!(
            ir.evaluate_with_limits(&[1.], 300.15, Some(bad))
                .unwrap_err()
                .code,
            "VAMS-EVAL001"
        );
    }
    for x in [-1., 0.] {
        assert_eq!(ir.evaluate(&[x]).unwrap_err().code, "VAMS-EVAL002");
    }
}

#[test]
fn typed_parameter_constraints_report_the_unsupported_keyword() {
    for (keyword, bounds) in [("from", "[1:10]"), ("exclude", "0")] {
        let src = format!(
            "module d(inout electrical a); parameter real r=0 {keyword} {bounds};
             analog I(a) <+ V(a)/r; endmodule"
        );
        let error = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(error.code, "VAMS-TYPE001");
        assert_eq!(&src[error.span.start..error.span.end], keyword);
    }
}

#[test]
fn typed_source_rejects_unevaluated_directives_and_incomplete_calls() {
    let src = "module m(inout electrical p); analog I(p) <+ exp(V(p)); endmodule";
    for directive in ["`include \"user.va\"", "`ifdef OMIT_MODEL"] {
        let errors =
            compile_typed_vams(&format!("{directive}\n{src}"), &Default::default()).unwrap_err();
        assert_eq!(errors[0].code, "VAMS-TYPE001");
    }
    let ir = compile_typed_vams(
        &format!("`include \"disciplines.vams\"\n{src}"),
        &Default::default(),
    )
    .unwrap();
    assert!(ir.capabilities().contains(Capabilities::MEMORYLESS));
    for cap in [Capabilities::TRAL, Capabilities::CHECKPOINT] {
        assert!(!ir.capabilities().contains(cap));
    }
    let malformed = src.replace("exp(V(p))", "exp(V(p),)");
    assert!(compile_typed_vams(&malformed, &Default::default()).is_err());
}

#[test]
fn internal_nodes_retain_component_boundaries_and_public_port_names() {
    let src = "module leaf(inout electrical p);
      electrical m; analog I(m,p) <+ V(m,p); endmodule
      module mid(inout electrical p); leaf b(p); endmodule
      module top(inout electrical top_a_b_m);
      leaf a_b(top_a_b_m); mid a(top_a_b_m); endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.nodes().len(), 3);
    let rows = ir.contributions();
    assert_ne!(rows[0].positive, rows[1].positive);
    assert_eq!(rows[0].negative, rows[1].negative);
    assert_eq!(ir.nodes()[rows[0].negative.unwrap()], "top_a_b_m");
    let values = ir.evaluate(&[0.5, 0.1, -0.2]).unwrap();
    let a = rows[0].positive.unwrap();
    let b = rows[1].positive.unwrap();
    assert_eq!(
        (values.branches[0].df_dv[a], values.branches[0].df_dv[b]),
        (1., 0.)
    );
    assert_eq!(
        (values.branches[1].df_dv[a], values.branches[1].df_dv[b]),
        (0., 1.)
    );
}

#[test]
fn integer_parameters_and_child_override_names_are_checked() {
    for (default, change, diagnostic) in [
        ("1.25", "", "integer parameter"),
        ("1", "#(.k(1.5))", "integer parameter"),
        ("1", "#(.typo(2))", "unknown parameter override"),
        ("1", "#(.k(1),.k(2))", "duplicate parameter override"),
    ] {
        let src = format!(
            "module leaf(inout electrical p); parameter integer k={default};
            analog I(p) <+ k; endmodule
            module top(inout electrical p); leaf {change} a(p); endmodule"
        );
        let errs = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert!(
            errs.iter().any(|e| e.message.contains(diagnostic)),
            "{errs:?}"
        );
    }
}

#[test]
fn explicit_ground_on_a_top_port_remains_the_reference() {
    let src = "module top(inout electrical p, vss);
        ground vss;
        analog I(p, vss) <+ V(p, vss);
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), ["p"]);
    assert_eq!(ir.contributions()[0].negative, None);
}

#[test]
fn branch_terminals_are_checked_in_the_declaring_module() {
    for stmt in [
        "I(typo,p) <+ 1",
        "I(p,typo) <+ 1",
        "I(p) <+ V(typo,p)",
        "I(p) <+ V(p,typo)",
    ] {
        let src = format!("module leaf(inout electrical p);\nanalog {stmt};\nendmodule\nmodule top(inout electrical typo); leaf x(typo); endmodule");
        let ds = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert!(
            ds.iter()
                .any(|d| d.span.line == 2 && d.message.contains("typo")),
            "{ds:?}"
        );
    }
    let ir = compile_typed_vams("module leaf(inout electrical p,n); electrical mid; analog begin I(p,mid) <+ V(p,gnd); I(mid,n) <+ V(mid,0); end endmodule
    module top(inout electrical a); leaf x(a,gnd); endmodule", &Default::default()).unwrap();
    assert_eq!(ir.nodes().len(), 2);
    assert_eq!(ir.contributions()[1].negative, None);
    assert_eq!(ir.evaluate(&[2., 0.5]).unwrap().branches[0].f, 2.);
}

#[test]
fn conditional_statements_join_oriented_currents_and_skip_inactive_domains() {
    let ir = compile(
        "if (V(a) >= 0) begin
                        I(b,c) <+ V(a);
                        if (V(a) != 0) I(b,c) <+ sqrt(V(a));
                     end else begin
                        I(b,c) <+ -sqrt(-V(a));
                        I(c,b) <+ 3*V(a);
                     end",
    );
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::PIECEWISE | Capabilities::MEMORYLESS
    );
    ir.validate_current_law().unwrap();
    assert_eq!(ir.nodes(), ["a", "b", "c"]);
    assert_eq!(ir.contributions().len(), 2);
    for (x, f, slope, reverse, reverse_slope) in [
        (4., 6., 1.25, 0., 0.),
        (0., 0., 1., 0., 0.),
        (-4., -2., 0.25, -12., 3.),
    ] {
        let rows = ir.evaluate(&[x, 0., 0.]).unwrap().branches;
        assert_eq!((rows[0].f, rows[1].f), (f, reverse));
        assert_eq!(rows[0].df_dv, [slope, 0., 0.]);
        assert_eq!(rows[1].df_dv, [reverse_slope, 0., 0.]);
    }
    check_fd(&ir, &[4., 0., 0.]);
    check_fd(&ir, &[-4., 0., 0.]);
}

#[test]
fn ternary_charge_uses_active_jacobian_and_both_structural_dependencies() {
    let mut opts = zams_vams::ElaborateOptions::default();
    opts.lint.strict_discontinuity = false;
    let ir = compile_typed_vams(
        "module m(inout electrical a,b,c); analog I(a) <+ ddt(V(a) > 0 ? ln(V(b)) : V(c) < 0 ? V(c)**2 : 7); endmodule",
        &opts,
    ).unwrap();
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::PIECEWISE | Capabilities::DDT
    );
    assert_eq!(ir.validate_current_law().unwrap_err().code, "VAMS-TYPE004");
    assert_eq!(ir.charge_inputs(), [vec![Some(0), Some(1), Some(2), None]]);
    for (bias, q, gradient) in [
        ([1., 1., -2.], 0., [0., 1., 0.]),
        ([0., -1., -2.], 4., [0., 0., -4.]),
        ([-1., -1., 0.], 7., [0.; 3]),
    ] {
        let value = ir.evaluate(&bias).unwrap();
        assert_eq!(value.branches[0].q, q);
        assert_eq!(value.branches[0].dq_dv, gradient);
    }
    assert!(ir.evaluate(&[1., -1., 0.]).is_err());
}

#[test]
fn thermal_voltage_scales_charge_as_a_bias_independent_gain() {
    let ir = compile("I(a) <+ $vt + $vt()*ddt(V(a));");
    for t in [200., 300.15, 410.] {
        let vt = 1.380649e-23 * t / 1.602176634e-19;
        let value = ir.evaluate_at_temperature(&[2.], t).unwrap();
        let row = &value.branches[0];
        close(row.f, vt, 1e-15);
        close(row.q, 2. * vt, 1e-15);
        close(row.dq_dv[0], vt, 1e-15);
        assert_eq!(row.df_dv, [0.]);
    }
    assert_eq!(
        ir.evaluate(&[2.]),
        ir.evaluate_at_temperature(&[2.], 300.15)
    );
    assert!(ir.evaluate_at_temperature(&[2.], 0.).is_err());
}

#[test]
fn logical_guards_short_circuit_out_of_domain_operands() {
    let mut options = zams_vams::ElaborateOptions::default();
    options.lint.strict_discontinuity = false;
    let ir = compile_typed_vams(
        "module d(inout electrical a); analog begin
            I(a) <+ (V(a) > 0 && ln(V(a)) >= 0) ? V(a) : 0;
            I(a) <+ V(a) <= 0 || ln(V(a)) > 0; end endmodule",
        &options,
    )
    .unwrap();
    assert_eq!(ir.validate_current_law().unwrap_err().code, "VAMS-TYPE004");
    for (x, expected, slope) in [(-1., 0., 0.), (1., 1., 1.), (2., 2., 1.)] {
        let rows = ir.evaluate(&[x]).unwrap().branches;
        assert_eq!(rows[0].f, expected);
        assert_eq!(rows[0].df_dv, [slope]);
        assert_eq!(rows[1].f, f64::from(x != 1.));
        assert_eq!(rows[1].df_dv, [0.]);
    }
}

#[test]
fn conditional_voltage_contributions_still_require_a_voltage_unknown() {
    let off = compile("if (0) V(a,b) <+ 1; else I(a,b) <+ 1;");
    off.validate_current_law().unwrap();
    assert_eq!(off.contributions().len(), 1);
    assert_eq!(off.evaluate(&[0., 0.]).unwrap().branches[0].f, 1.);

    let ir = compile("if (1) V(a,b) <+ 1; else I(a,b) <+ 1;");
    assert_eq!(ir.contributions().len(), 1);
    assert!(ir
        .validate_current_law()
        .unwrap_err()
        .message
        .contains("I(p,n)"));
}

#[test]
fn invalid_named_connections_and_localparam_overrides_are_diagnosed() {
    for (src, message) in [
        ("module m(inout electrical p,p); analog I(p) <+ 1; endmodule", "duplicate port declaration p"),
        ("connectmodule cm(input logic d, output electrical a); localparam real vsup=1.8; endconnectmodule
          connectrules cr; connect cm #(.vsup(2)) (logic,electrical); endconnectrules
          module top(inout electrical p); analog I(p) <+ 1; endmodule", "cannot override localparam vsup"),
    ] {
        let ds = compile_typed_vams(src, &Default::default()).unwrap_err();
        assert!(ds.iter().any(|d| d.message.contains(message)), "{ds:?}");
    }
    for (instance, message) in [
        ("leaf x(.p(a),.p(b))", "duplicate port connection p"),
        ("leaf x(.p(a),.q(b))", "unknown named port q"),
        ("leaf #(.gain(3)) x(a)", "cannot override localparam gain"),
        ("leaf #(.bias(3)) x(a)", "cannot override localparam bias"),
    ] {
        let src = format!(
            "module leaf #(localparam real gain=1)(inout electrical p);
localparam integer bias=2; analog I(p) <+ gain + bias; endmodule
module top(inout electrical a,b); {instance}; endmodule"
        );
        let ds = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert!(
            ds.iter()
                .any(|d| d.span.line == 3 && d.message.contains(message)),
            "{ds:?}"
        );
    }
}

#[test]
fn thermal_voltage_and_newton_limiter_use_the_same_operating_temperature() {
    let ir = compile("I(a) <+ $vt * limexp(V(a)) / exp(40);");
    for t in [210., 410.] {
        let vt = t * 1.380649e-23 / 1.602176634e-19;
        let first = ir.evaluate_with_limits(&[41.], t, None).unwrap();
        let next = ir
            .evaluate_with_limits(&[41.], t, Some(&first.limiter_points))
            .unwrap();
        assert!(first.limited && !next.limited);
        close(first.branches[0].f, vt * 2., 1e-15);
        close(next.branches[0].f, vt * 1f64.exp(), 1e-15);
        close(next.branches[0].df_dv[0], vt * 1f64.exp(), 1e-15);
    }
}

#[test]
fn scaled_temperature_gain_meets_zero_at_voltage_threshold() {
    let ir = compile("I(a) <+ (V(a) > 0.0) ? (2.0 * $temperature * V(a)) : 0.0;");
    ir.validate_current_law().unwrap();
    for v in [-0.01_f64, 0., 0.01] {
        let row = &ir.evaluate_at_temperature(&[v], 300.).unwrap().branches[0];
        close(row.f, 600. * v.max(0.), 1e-12);
    }
}

#[test]
fn continuity_uses_finite_parameter_arithmetic_on_either_side_of_the_comparison() {
    let ir = compile(
        "if (V(a,b) > -1) I(a) <+ V(a,b)+1;
         I(b) <+ (3/2 < V(a,b)) ? V(b,a)+1 : 0;
         I(c) <+ ddt(V(a,b) >= 3/2.0 ? V(a,b)-1.5 : 0);",
    );
    ir.validate_current_law().unwrap();
    let rows = ir.evaluate(&[2., 0., 0.]).unwrap().branches;
    assert_eq!((rows[0].f, rows[1].f, rows[2].q), (3., -1., 0.5));
    for expr in [
        "V(a) > -1 ? V(a) : 0",
        "3/2 < V(a) ? V(a)-1.5 : 0",
        "V(a) > 1/0 ? 0 : 0",
        "V(a) > V(b)+1 ? V(a)-1 : 0",
    ] {
        let src = format!("module m(inout electrical a,b); analog I(a) <+ {expr}; endmodule");
        let ds = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(ds[0].code, "VAMS-TYPE004", "{expr}");
        assert_eq!(ds[0].span.start, src.find('?').unwrap());
    }
}

#[test]
fn continuity_only_checks_the_selected_arm_of_a_parameter_guard() {
    let src = "module leaf #(parameter integer enable=1)(inout electrical p);
        analog I(p) <+ enable > 0 ? (V(p) > 0 ? 1 : 0) : V(p);
        endmodule
        module top(inout electrical a); leaf #(.enable(0)) u(a); endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    ir.validate_current_law().unwrap();
    assert_eq!(ir.evaluate(&[-2.]).unwrap().branches[0].f, -2.);

    let active = src.replace(".enable(0)", ".enable(1)");
    let ds = compile_typed_vams(&active, &Default::default()).unwrap_err();
    assert_eq!(ds[0].code, "VAMS-TYPE004");
    assert_eq!(ds[0].span.start, active.rfind('?').unwrap());
}

#[test]
fn continuity_reports_the_switch_and_its_consumer_before_feedback_checks() {
    for (expr, consumer) in [
        ("ddt(SWITCH)", "ddt"),
        ("idt(SWITCH)", "idt"),
        ("absdelay(SWITCH,1n)", "absdelay"),
        ("laplace_nd(SWITCH,{1},{1,1})", "Laplace"),
    ] {
        let expr = expr.replace("SWITCH", "V(p) > 0 ? 1 : 0");
        let src = format!("module m(inout electrical p);\nanalog I(p) <+ {expr}; endmodule");
        let ds = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(ds[0].code, "VAMS-TYPE004", "{ds:?}");
        assert_eq!(ds[0].span.start, src.find('?').unwrap());
        assert!(ds[0].message.contains(consumer), "{ds:?}");
    }
}

#[test]
fn discontinuous_currents_require_a_crossing_diagnostic() {
    for stmt in [
        "if (V(a) > 1 && V(a) < 1.01) I(b) <+ 1;",
        "if (V(a) > 1) I(b) <+ V(a); else I(b) <+ 0;",
        "I(b) <+ V(a) > 0 ? V(b) : 0;",
        "I(b) <+ V(a) > 1 ? 2.0 * $temperature * V(a) : 0;",
        "I(b) <+ (V(a) > 0);",
        "I(b) <+ ddt(V(a) > 0 ? 1 : 0);",
        "I(b) <+ V(a) > 0 ? V(a) * (1 / ($vt - $vt)) : 0;",
        "if (V(a) > 0) I(b) <+ 0**V(a); else I(b) <+ 1;",
    ] {
        let src = format!("module m(inout electrical a,b);\nanalog {stmt}\nendmodule");
        let ds = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert!(
            ds.iter()
                .any(|d| d.code == "VAMS-TYPE004" && d.span.line == 2),
            "{ds:?}"
        );
    }
    let ir = compile("I(b) <+ V(a) > 2 ? V(a)-2 : 0;");
    ir.validate_current_law().unwrap();
    let ir = compile("I(b) <+ V(a) > 58 ? limexp(V(a)) : exp(58);");
    ir.validate_current_law().unwrap();
}

#[test]
fn extra_positional_port_is_reported_at_the_connection() {
    let src = "module leaf(inout electrical a); endmodule
module top(inout electrical x,y);
  leaf inst(x,
            y);
endmodule";
    let diags = compile_typed_vams(src, &Default::default()).unwrap_err();
    assert!(
        diags.iter().any(|d| d.code == "VAMS-ELAB007"
            && d.span.line == 4
            && d.message.contains("extra positional port 2 on top.inst")),
        "{diags:?}"
    );
}

#[test]
fn idt_states_are_independent_dae_unknowns_after_all_node_voltages() {
    let ir = compile("I(a,b) <+ idt(V(a,b) + V(a,b)**3) * (1 + V(c)); I(c) <+ 2*idt(V(c));");
    assert_eq!(ir.nodes(), ["a", "b", "c"]);
    assert_eq!(ir.integrator_sites().len(), 2);
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::DDT | Capabilities::IDT
    );
    let point = ir.evaluate(&[3., 1., 5., 7., 11.]).unwrap();
    assert_eq!(point.branches[0].f, 42.);
    assert_eq!(point.branches[0].df_dv, [0., 0., 7., 6., 0.]);
    assert_eq!(point.branches[1].f, 22.);
    for (eq, f, q, df, dq) in [
        (0, -10., 7., [-13., 13., 0., 0., 0.], [0., 0., 0., 1., 0.]),
        (1, -5., 11., [0., 0., -1., 0., 0.], [0., 0., 0., 0., 1.]),
    ] {
        let row = &point.integrators[eq];
        assert_eq!((row.f, row.q), (f, q));
        assert_eq!(row.df_dv, df);
        assert_eq!(row.dq_dv, dq);
    }
}

#[test]
fn idt_and_delay_diagnostics_identify_the_call_and_reason() {
    for (stmt, token, reason) in [
        ("I(a) <+ idt(V(b));", "idt", "DC-singular"),
        ("V(a) <+ idt(V(b));", "idt", "DC-singular"),
        ("I(a) <+ idt(0);", "idt", "DC-singular"),
        ("I(a) <+ 0.0 / (1 + idt(V(a))**2);", "idt", "DC-singular"),
        (
            "I(a) <+ (0.0 / (1 + V(b)**2)) * idt(V(a));",
            "idt",
            "DC-singular",
        ),
        ("I(a) <+ 0 * idt(V(a));", "idt", "DC-singular"),
        ("I(a) <+ idt(V(a) - V(a));", "idt", "DC-singular"),
        (
            "I(a) <+ idt(V(a,b)); I(b) <+ idt(2*V(b,a));",
            "idt",
            "DC-singular",
        ),
        ("I(a) <+ ddt(idt(V(a)));", "idt", "DC-singular"),
        ("I(a) <+ idt(V(a)) + idt(V(a));", "idt", "DC-singular"),
        ("I(a) <+ idt(V(a), 0, 1);", "idt", "one argument"),
        ("I(a) <+ idt(V(a), V(a));", "idt", "constant"),
        ("if (0) I(a) <+ idt(V(a));", "idt", "conditional"),
        ("if (idt(V(a))) I(a) <+ 0;", "idt", "conditional"),
        ("I(a) <+ 1 ? V(a) : idt(V(a));", "idt", "conditional"),
        ("I(a) <+ 0 && idt(V(a));", "idt", "conditional"),
        (
            "if (1) I(a) <+ absdelay(V(a), 1);",
            "absdelay",
            "conditional",
        ),
    ] {
        let source = format!("module m(inout electrical a,b); analog begin {stmt} end endmodule");
        let errors = compile_typed_vams(&source, &Default::default()).unwrap_err();
        let err = errors
            .iter()
            .find(|d| d.severity == zams_vams::Severity::Error)
            .unwrap();
        assert_eq!(
            &source[err.span.start..err.span.end],
            token,
            "{stmt}: {err}"
        );
        assert!(err.message.contains(reason), "{stmt}: {err}");
    }
}

#[test]
fn idt_dc_feedback_can_pass_through_an_ideal_voltage_constraint_in_the_ir() {
    let ir = compile_typed_vams(
        "module m(inout electrical p); electrical sense;
         analog begin V(sense,p) <+ 0; I(p) <+ idt(V(sense)); end endmodule",
        &Default::default(),
    )
    .unwrap();
    assert_eq!(ir.integrator_sites().len(), 1);
}

#[test]
fn limexp_damps_a_huge_newton_proposal_to_the_logarithmic_increment() {
    let ir = compile("I(a,b) <+ limexp(V(a,b));");
    let proposal = 1e20_f64;
    let alpha = ir.damping(&[0., 0.], &[proposal, 0.], 300.);
    let damped = alpha * proposal;
    assert!(damped > 0. && damped < 80.);
    close(damped, proposal.ln_1p(), 1e-14);
}

#[test]
fn fixed_limexp_has_matching_values_and_slopes_at_the_knee_and_replays() {
    let ir = compile("I(a,b) <+ limexp(V(a,b))/exp(80) + ddt(limexp(V(a,b))/exp(80));");
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::LIMEXP | Capabilities::DDT | Capabilities::ADJOINT
    );
    assert!(ir.damping(&[58., 0.], &[68., 0.], 300.) < 1.);
    // Both proposals cross the knee. Only the second logarithmic increment
    // reaches it, so that proposal may traverse the rest of the linear tail.
    assert!(ir.damping(&[76., 0.], &[100., 0.], 300.) < 1.);
    assert_eq!(ir.damping(&[77., 0.], &[110., 0.], 300.), 1.);
    assert_eq!(ir.damping(&[80., 0.], &[90., 0.], 300.), 1.);
    for x in [58_f64, 79.99, 80., 80.01, 1000.] {
        let bias = [x, 0.];
        let point = ir.evaluate(&bias).unwrap();
        let row = &point.branches[0];
        let (expected, slope) = if x <= 80. {
            ((x - 80.).exp(), (x - 80.).exp())
        } else {
            (1. + (x - 80.), 1.)
        };
        close(row.f, expected, 1e-14 * expected);
        assert_eq!(row.q, row.f);
        close(row.df_dv[0], slope, 1e-14 * slope);
        assert_eq!(row.df_dv[1], -row.df_dv[0]);
        assert_eq!(row.dq_dv, row.df_dv);
        assert!(!point.limited && point.limiter_points.is_empty());
        ir.evaluate(&[-10., 2.]).unwrap();
        assert_eq!(ir.evaluate(&bias).unwrap(), point);
    }
}

#[test]
fn noise_power_has_independent_bias_roots_and_deck_temperature() {
    let ir = compile(
        r#"I(a,b) <+ $temperature() + ddt($temperature * V(b))
                             + white_noise(sqrt(V(c)), "sense")
                             - white_noise(V(c) < 0 ? ln(-V(c)) : $temperature + limexp(V(c)));
                         I(b) <+ white_noise(0);"#,
    );
    assert_eq!(ir.nodes(), ["a", "b", "c"]);
    let rows = ir.noise_rows();
    assert_eq!(rows.len(), 3);
    assert_eq!(
        (rows[0].positive, rows[0].negative, rows[0].label.as_deref()),
        (Some(0), Some(1), Some("sense"))
    );
    assert_eq!(
        (rows[2].positive, rows[2].negative, &rows[2].label),
        (Some(1), None, &None)
    );
    assert!(!ir.capabilities().contains(Capabilities::LIMEXP));
    for t in [200., 375.] {
        let bias = [1., 2., 0.];
        let row = &ir.evaluate_at_temperature(&bias, t).unwrap().branches[0];
        assert_eq!((row.f, row.q), (t, 2. * t));
        assert_eq!(row.dq_dv, [0., t, 0.]);
        // sqrt at zero has a finite PSD even though its voltage derivative is singular.
        assert_eq!(ir.noise_powers(&bias, t).unwrap(), [0., t + 1., 0.]);
        assert_eq!(
            ir.noise_powers(&[1., 2., 1.], t).unwrap(),
            [1., t + 1f64.exp(), 0.]
        );
        assert!(ir.evaluate_at_temperature(&[1., 2., -1.], t).is_ok());
        assert!(ir.noise_powers(&[1., 2., -1.], t).is_err());
    }
    let ir = compile("I(a) <+\n white_noise(V(a));");
    let err = ir.noise_powers(&[-1.], 300.).unwrap_err();
    assert!(err.message.contains("nonnegative") && err.span.line == 2);
}

#[test]
fn rejects_nonadditive_noise_invalid_power_forms_and_deferred_operators() {
    for (stmt, message) in [
        ("I(a) <+ flicker_noise(1);", "flicker_noise(power"),
        ("I(a) <+ flicker_noise(1, 1, 2);", "string literal"),
        ("I(a) <+ flicker_noise(1, ddt(V(a)));", "exponent"),
        ("I(a) <+ 2 * flicker_noise(1, 1);", "additive"),
        ("if (1) I(a) <+ flicker_noise(1, 2);", "unconditional"),
        ("I(a) <+ white_noise();", "white_noise(power"),
        ("I(a) <+ white_noise(1, 2);", "string literal"),
        ("I(a) <+ white_noise(1,2,3);", "white_noise(power"),
        ("I(a) <+ 2 * white_noise(1);", "additive"),
        ("I(a) <+ exp(white_noise(1));", "additive"),
        ("I(a) <+ white_noise(white_noise(1));", "additive"),
        ("I(a) <+ ddt(white_noise(1));", "additive"),
        ("I(a) <+ white_noise(ddt(V(a)));", "power expression"),
        ("I(a) <+ white_noise(idt(V(a)));", "power expression"),
        ("if (1) I(a) <+ white_noise(1);", "unconditional"),
        ("I(a) <+ 1 ? white_noise(1) : 0;", "unconditional"),
        ("V(a) <+ white_noise(1);", "I(p,n)"),
        ("I(a) <+ ddx(ddx(V(a), V(a)), V(a));", "inside ddx"),
        ("I(a) <+ absdelay(V(a),V(a));", "time-independent"),
        ("I(a) <+ $temperature(1);", "no arguments"),
    ] {
        let src = format!("module m(inout electrical a);\nanalog {stmt}\nendmodule");
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(err.code, "VAMS-TYPE001", "{stmt}: {err}");
        assert!(
            err.span.line == 2 && err.message.contains(message),
            "{stmt}: {err}"
        );
    }
}

#[test]
fn ddx_values_and_newton_current_and_charge_partials() {
    let identity = compile("I(a) <+ V(a) + ddx(V(a), V(a));");
    let row = &identity.evaluate(&[0.75]).unwrap().branches[0];
    assert_eq!(row.f, 1.75);
    assert_eq!(row.df_dv, [1.]);

    let ir = compile("I(a,b) <+ ddx(V(a)**2 * V(b), V(a)) + ddt(ddx(V(a,b)**3 * V(c), V(b)));");
    assert!(ir
        .capabilities()
        .contains(Capabilities::ADJOINT | Capabilities::DDT));
    for [a, b, c] in [[-0.8, 0.4, 0.25], [0., 0., 1.], [0.35, -0.2, -1.4]] {
        let x = a - b;
        let row = &ir.evaluate(&[a, b, c]).unwrap().branches[0];
        close(row.f, 2. * a * b, 1e-9);
        close(row.q, -3. * x * x * c, 1e-9);
        for (got, expected) in row
            .df_dv
            .iter()
            .zip([2. * b, 2. * a, 0.])
            .chain(row.dq_dv.iter().zip([-6. * x * c, 6. * x * c, -3. * x * x]))
        {
            close(*got, expected, 1e-6);
        }
    }
    let ir = compile("I(a) <+ ddx(sin(V(a))*cos(V(b)) + exp(V(a,b)) + pow(V(a),V(b)) - ln(V(a))/sqrt(V(b)) + tanh(V(a)), V(a));");
    assert!(ir
        .capabilities()
        .contains(Capabilities::ADJOINT | Capabilities::MEMORYLESS));
    check_fd(&ir, &[1.25, 0.8]);
    let (a, b) = (1.25_f64, 0.8_f64);
    close(
        ir.evaluate(&[a, b]).unwrap().branches[0].f,
        a.cos() * b.cos() + (a - b).exp() + b * a.powf(b - 1.) - 1. / (a * b.sqrt()) + 1.
            - a.tanh().powi(2),
        1e-9,
    );
}

#[test]
fn ddx_power_exponent_has_a_finite_mixed_partial_at_zero_base() {
    let ir = compile("I(a) <+ ddt(ddx(pow(V(a)*V(a), 3+V(b)), V(b)));");
    assert!(ir.capabilities().contains(Capabilities::ADJOINT));
    assert_eq!(ir.nodes(), ["a", "b"]);
    let at_zero = &ir.evaluate(&[0., 0.]).unwrap().branches[0];
    assert_eq!((at_zero.q, &at_zero.dq_dv[..]), (0., &[0., 0.][..]));
    for x in [-0.5_f64, 0.5] {
        let row = &ir.evaluate(&[x, 0.]).unwrap().branches[0];
        let log = (x * x).ln();
        close(row.q, x.powi(6) * log, 1e-9);
        close(row.dq_dv[0], x.powi(5) * (6. * log + 2.), 1e-6);
        close(row.dq_dv[1], x.powi(6) * log * log, 1e-6);
    }
}

#[test]
fn ddx_rejects_nonsmooth_operands_and_invalid_variables_at_source() {
    for bad in [
        "ddx(V(a), V(a))",
        "ddt(V(a))",
        "idt(V(a))",
        "white_noise(1)",
        "flicker_noise(1,1)",
        "V(a)>0",
        "V(a)?1:0",
        "!V(a)",
        "limexp(V(a))",
    ] {
        let src = format!(
            "module m(inout electrical a);\nanalog I(a) <+ ddx(\n {bad}, V(a));\nendmodule"
        );
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(err.span.line, 3, "{bad}: {err}");
        assert!(err.message.contains("ddx"), "{bad}: {err}");
    }
    for var in ["V(a,b)", "I(a)", "2", "V(a)+V(b)"] {
        let src = format!(
            "module m(inout electrical a,b);\nanalog I(a) <+ ddx(V(a),\n {var});\nendmodule"
        );
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert!(
            err.span.line == 3 && err.message.contains("single-ended"),
            "{err}"
        );
    }
}

#[test]
fn ddx_power_with_runtime_zero_exponent_at_zero_bias() {
    let ir = compile("I(a) <+ ddx(pow(V(a), $temperature/$temperature-1), V(a));");
    for v in [-1., 0., 1.] {
        let row = &ir.evaluate(&[v]).unwrap().branches[0];
        assert_eq!((row.f, row.df_dv.as_slice()), (0., &[0.][..]));
    }
}

#[test]
fn nested_absdelay_launches_and_binding_preserve_the_local_jacobian() {
    let src = "module m(inout electrical p); parameter real delay=2n;
      analog I(p) <+ absdelay(absdelay(V(p)**2, delay) + V(p), 3*delay); endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert!(ir.capabilities().contains(Capabilities::ABSDELAY));
    assert!(!ir.capabilities().contains(Capabilities::MEMORYLESS));
    let taps = ir.delay_taps();
    assert_eq!(taps.len(), 2);
    assert_eq!([taps[0].td, taps[1].td], [2e-9, 3. * 2e-9]);
    for site in taps {
        assert_eq!(&src[site.span.start..site.span.end], "absdelay");
    }
    let raw = ir.evaluate(&[3., 4., 5.]).unwrap();
    assert_eq!(raw.branches[0].f, 5.);
    assert_eq!(raw.branches[0].df_dv, [0., 0., 1.]);
    assert_eq!(raw.delay_launches[0].f, -9.);
    assert_eq!(raw.delay_launches[0].df_dv, [-6., 0., 0.]);
    assert_eq!(raw.delay_launches[1].f, -7.);
    assert_eq!(raw.delay_launches[1].df_dv, [-1., -1., 0.]);

    let mut pairs = [(30, 40), (50, 60)].into_iter();
    let (law, terminals) = ir
        .bind_delay_taps(vec![20], |_| Ok(pairs.next().unwrap()))
        .unwrap();
    assert_eq!(terminals, [20, 30, 40, 50, 60]);
    law.validate_current_law().unwrap();
    let rows = law.evaluate(&[3., 9., 4., 7., 5.]).unwrap().branches;
    assert_eq!(rows[0].df_dv, [0., 0., 0., 0., 1.]);
    assert_eq!(law.contributions()[1].positive, Some(1));
    assert_eq!(law.contributions()[2].positive, Some(3));
    assert_eq!(rows[1].df_dv, [-6., 0., 0., 0., 0.]);
    assert_eq!(rows[2].df_dv, [-1., 0., -1., 0., 0.]);
}

#[test]
fn absdelay_checkpoint_requires_replayable_companions() {
    for td in ["0", "2n"] {
        for (expr, excluded) in [
            ("(V(b) > 0 ? V(b) : 0)", Capabilities::PIECEWISE),
            ("idt(V(a))", Capabilities::IDT),
        ] {
            let ir = compile(&format!("I(a) <+ absdelay(V(a), {td}) + {expr};"));
            assert!(ir.capabilities().contains(excluded));
            assert!(!ir.capabilities().contains(Capabilities::CHECKPOINT));
        }
    }
}

#[test]
fn zero_absdelay_evaluates_the_original_expression_bit_for_bit() {
    let plain = compile("I(a) <+ V(a,b)**3 + sin(V(b));");
    let bypass = compile("I(a) <+ absdelay(V(a,b)**3 + sin(V(b)), 0);");
    assert!(bypass.delay_taps().is_empty());
    assert!(bypass.capabilities().contains(Capabilities::CHECKPOINT));
    assert_eq!(
        plain.capabilities().bits() | Capabilities::CHECKPOINT,
        bypass.capabilities().bits()
    );
    assert_eq!(plain.fingerprint(), bypass.fingerprint());
    for bias in [[0., -0.], [-0.65, 0.73], [1e-9, 3.25]] {
        let a = &plain.evaluate(&bias).unwrap().branches[0];
        let b = &bypass.evaluate(&bias).unwrap().branches[0];
        assert_eq!(a.f.to_bits(), b.f.to_bits());
        assert!(a
            .df_dv
            .iter()
            .map(|v| v.to_bits())
            .eq(b.df_dv.iter().map(|v| v.to_bits())));
    }
}

#[test]
fn absdelay_diagnostics_locate_the_bad_duration_or_guarded_call() {
    for (stmt, location, reason) in [
        ("I(a) <+ absdelay(V(a), -2n);", "-", "nonnegative"),
        ("I(a) <+ absdelay(V(a), 1/0);", "/", "time-independent"),
        ("I(a) <+ absdelay(V(a), V(b));", "V", "time-independent"),
        (
            "I(a) <+ absdelay(V(a), $abstime);",
            "$abstime",
            "time-independent",
        ),
        (
            "I(a) <+ V(b) ? absdelay(V(a), 2n) : 0;",
            "absdelay",
            "conditional",
        ),
        ("I(a) <+ absdelay(V(b));", "absdelay", "absdelay(u, td)"),
    ] {
        let src = format!("module m(inout electrical a,b);\nanalog {stmt}\nendmodule");
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(err.span.line, 2);
        assert_eq!(&src[err.span.start..err.span.end], location);
        assert!(err.message.contains(reason), "{err}");
    }
}

#[test]
fn idt_feedback_through_absdelay_uses_its_dc_limit() {
    let ir = compile("I(a) <+ idt(absdelay(V(a), 2n));");
    let value = ir.evaluate(&[3., 4., 5.]).unwrap();
    assert_eq!(value.integrators[0].f, -5.);
    assert_eq!(value.integrators[0].q, 4.);
    assert_eq!(value.delay_launches[0].f, -3.);
}

#[test]
fn typed_fingerprint_tracks_delay_and_law_across_source_edits() {
    let source = "I(a) <+ absdelay(V(b) * 2, 3n);";
    let ir = compile(source);
    let moved = compile(&format!("\n   {}", source.replace("* 2", "*   2")));
    assert_ne!(ir.delay_taps()[0].span, moved.delay_taps()[0].span);
    assert_eq!(ir.fingerprint(), moved.fingerprint());
    for changed in [
        source.replace("3n", "4n"),
        source.replace("* 2", "* 3"),
        source.replace("I(a)", "I(b)"),
    ] {
        assert_ne!(ir.fingerprint(), compile(&changed).fingerprint());
    }
    let bind = |ir: TypedAnalogIr| {
        let nodes = vec![(); ir.nodes().len()];
        ir.bind_delay_taps(nodes, |_| Ok(((), ()))).unwrap().0
    };
    assert_eq!(bind(ir).fingerprint(), bind(moved).fingerprint());
}

#[test]
fn flicker_declaration_survives_intersample_power_underflow() {
    let ir = compile("I(a) <+ flicker_noise(exp(-1e6*(V(b)-0.1)*(V(b)-0.1)),1);");
    // A legacy binding enumerates the rows before asking for any bias.
    // A declaration query completes there and preserves ordinary enumeration.
    let query = |ir: &TypedAnalogIr| {
        zams_api::noise::query_declaration(|| {
            assert!(ir.flicker_rows().is_empty());
            Ok::<_, ()>(())
        })
    };
    assert_eq!(query(&ir), zams_api::noise::NoiseCapability::Colored);
    assert_eq!(ir.flicker_rows().len(), 1);
    assert_eq!(
        ir.noise_capability(),
        zams_api::noise::NoiseCapability::Colored
    );
    let b = ir.nodes().iter().position(|v| v == "b").unwrap();
    let mut x = vec![0.; ir.nodes().len()];
    for i in 0..32 {
        x[b] = (std::f64::consts::TAU * i as f64 / 32.).cos();
        assert_eq!(ir.flicker_powers(&x, 300.).unwrap()[0].0, 0.);
    }
    // The typed binding may expose only its power callback. In a white-only
    // analysis the declaration must win even over an invalid VM input.
    let err =
        zams_api::noise::with_white_noise_requirement("HB PNoise", || ir.flicker_powers(&[], 300.))
            .unwrap_err();
    assert!(err.to_string().contains("declared 1/f"));
    assert_eq!(err.span, ir.flicker_rows()[0].span);
    x[b] = 0.1;
    assert_eq!(ir.flicker_powers(&x, 300.).unwrap()[0].0, 1.);
    assert_eq!(
        query(&compile("I(a) <+ white_noise(1);")),
        zams_api::noise::NoiseCapability::WhiteOnly
    );
}

#[test]
fn legacy_pretty_debug_fingerprint_binds_the_law() {
    let ir = compile("I(a) <+ V(a);");
    let moved = compile("\n    I(a)   <+ V(a);");
    let changed = compile("I(a) <+ -V(a);");
    // FNV over the pretty Debug lines hashed by the legacy writer.
    let legacy = 0x5867_6391_c60e_ef36;
    assert_eq!(ir.legacy_fingerprint(), legacy);
    assert_eq!(moved.legacy_fingerprint(), legacy);
    assert_ne!(ir.fingerprint(), legacy);
    assert_ne!(changed.legacy_fingerprint(), legacy);
}

#[test]
fn division_uses_operand_kinds_and_truncates_toward_zero() {
    for (expr, expected) in [
        ("count/2", 2.),
        ("-count/6", 0.),
        ("-count/+2", -2.),
        ("(+count)/(-2)", -2.),
        ("-count/(-2)", 2.),
        ("((count+2)*3-2)/4", 4.),
        ("(count/2+1)/2", 1.),
        ("count/2.0", 2.5),
        ("count/2e0", 2.5),
        ("count/2E+0", 2.5),
        ("count/2_000m", 2.5),
        ("5.0/2", 2.5),
        ("gain/2", 2.5),
        ("(count+0.0)/2", 2.5),
        ("(1 ? count : 0.0)/2", 2.5),
        ("(1 ? count : 1/0)/2", 2.),
        ("(count > 0)/2", 0.),
        ("sqrt(25)/2", 2.5),
    ] {
        let src = format!(
            "module sink(inout electrical out);
            parameter integer count=5;
            parameter real gain=5;
            analog I(out) <+ ({expr})*1e-4;
            endmodule"
        );
        let ir = compile_typed_vams(&src, &Default::default()).unwrap();
        let row = &ir.evaluate(&[1.]).unwrap().branches[0];
        assert_eq!(row.f.to_bits(), (expected * 1e-4_f64).to_bits(), "{expr}");
        assert_eq!(row.df_dv, [0.], "{expr}");
    }
}

#[test]
fn integer_power_agrees_in_parameters_and_analog_expressions() {
    for (expr, expected) in [
        ("2 ** -1", 0.),
        ("(-2) ** -3", 0.),
        ("(-1) ** -3", -1.),
        ("(-1) ** -2", 1.),
        ("1 ** -5", 1.),
        ("0 ** 0", 1.),
        ("(-2) ** 3", -8.),
        ("2.0 ** -1", 0.5),
        ("2 ** -1.0", 0.5),
        ("pow(2,-1)", 0.5),
    ] {
        let src = format!(
            "module load(inout electrical a);
            localparam k = {expr};
            analog begin
                I(a) <+ k;
                I(a) <+ {expr};
                I(a) <+ ({expr}) / 1;
            end
            endmodule"
        );
        let ir = compile_typed_vams(&src, &Default::default()).unwrap();
        for row in ir.evaluate(&[1.]).unwrap().branches {
            assert_eq!(row.f, expected, "{expr}");
        }
    }
    let ir = compile("I(a) <+ ddx(V(a)**(2 ** -1), V(a));");
    assert_eq!(ir.evaluate(&[-2.]).unwrap().branches[0].f, 0.);
    let ir = compile("I(a) <+ 0 ** -1;");
    assert_eq!(ir.evaluate(&[1.]).unwrap_err().code, "VAMS-EVAL002");
}

#[test]
fn division_preserves_voltage_and_charge_jacobians() {
    let ir = compile(
        "I(a) <+ (5/2)*V(a) + ddt((5/2.0)*V(a));
        I(a) <+ 5/V(a) + V(a)/2;
        I(a) <+ ddx(V(a)**(5/2), V(a));",
    );
    let rows = ir.evaluate(&[2.]).unwrap().branches;
    assert_eq!((rows[0].f, rows[0].q), (4., 5.));
    assert_eq!(
        (&rows[0].df_dv[..], &rows[0].dq_dv[..]),
        (&[2.][..], &[2.5][..])
    );
    assert_eq!((rows[1].f, rows[1].df_dv[0]), (3.5, -0.75));
    assert_eq!((rows[2].f, rows[2].df_dv[0]), (4., 2.));
    check_fd(&ir, &[2.]);
}

#[test]
fn parameter_kinds_follow_defaults_declarations_and_instance_overrides() {
    let src = "module leaf #(parameter n=5, parameter real r=5, parameter integer k=5)(inout electrical p);
        localparam half=n/2;
        localparam integer whole=k/2;
        analog begin
            I(p) <+ half;
            I(p) <+ r/2;
            I(p) <+ whole;
            I(p) <+ absdelay(V(p), (3+n/2)*1n);
        end
        endmodule
        module top(inout electrical p);
        parameter integer count=11;
        localparam real gain=count/2;
        leaf a(p);
        leaf #(.n(gain), .r(count/2), .k(-5.0)) b(p);
        leaf #(.n(-count/2), .r(count/2.0), .k(count/2)) c(p);
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    // Flattening keeps the public parameter map numeric, with the same
    // quotients as the typed expressions on each instance.
    let flat = zams_vams::compile_vams(src, &Default::default())
        .unwrap()
        .analog_ir;
    for (instance, half, whole) in [("a", 2., 2.), ("b", 2.5, -2.), ("c", -2., 2.)] {
        assert_eq!(flat.params[&format!("top_{instance}_half")], half);
        assert_eq!(flat.params[&format!("top_{instance}_whole")], whole);
    }
    assert_eq!(
        ir.delay_taps().iter().map(|s| s.td).collect::<Vec<_>>(),
        [5e-9, 5.5 * 1e-9, 1e-9]
    );
    let rows = ir.evaluate(&[0.; 4]).unwrap().branches;
    assert_eq!(
        rows.iter().map(|r| r.f).collect::<Vec<_>>(),
        [2., 2.5, 2., 0., 2.5, 2.5, -2., 0., -2., 2.75, 2., 0.]
    );
}

#[test]
fn integer_division_checks_only_active_domains() {
    let src = "module dev(inout electrical a);
        parameter integer k=1 ? 5/2 : 1/0;
        analog I(a) <+ V(a) > 0 ? k : 1/0;
        endmodule";
    let mut opts = zams_vams::ElaborateOptions::default();
    opts.lint.strict_discontinuity = false;
    let ir = compile_typed_vams(src, &opts).unwrap();
    assert_eq!(ir.evaluate(&[1.]).unwrap().branches[0].f, 2.);
    let err = ir.evaluate(&[-1.]).unwrap_err();
    assert_eq!(err.code, "VAMS-EVAL002");
    assert_eq!(err.span.start, src.rfind('/').unwrap());
    for invalid in ["1/0", "0/0", "2147483648", "-2147483649", "5/2.0"] {
        let src = src.replace("1 ? 5/2 : 1/0", invalid);
        let err = &compile_typed_vams(&src, &opts).unwrap_err()[0];
        assert_eq!(err.code, "VAMS-ELAB007", "{invalid}");
        assert!(err.message.contains("exact 32-bit integer"), "{err}");
    }
    let ir = compile("I(a) <+ (0 && 1/0) + (1 || 1/0); if (0) I(a) <+ 1/0;");
    assert_eq!(ir.evaluate(&[0.]).unwrap().branches[0].f, 1.);
}

#[test]
fn extracting_capacitors_preserves_static_currents_and_other_charge_laws() {
    let mut ir = compile(
        "I(a,b) <+ V(a,b)/10 + 2*ddt(V(a,b));
         I(a) <+ ddt(V(c));
         I(b) <+ ddt(V(b)*V(b));",
    );
    let mut caps = Vec::new();
    ir.extract_capacitors(|p, n, c| caps.push((p, n, c)));
    assert_eq!(caps, [(Some(0), Some(1), 2.)]);
    let rows = ir.evaluate(&[3., 2., 7.]).unwrap().branches;
    assert_eq!((rows[0].f, rows[0].q), (0.1, 0.));
    assert_eq!(rows[1].q, 7.);
    assert_eq!(rows[2].q, 4.);
    assert_eq!(rows[2].dq_dv[1], 4.);
}

#[test]
fn laplace_gain_folding_respects_explicit_output_tolerance() {
    let mut ir = compile(
        "I(a) <+ 3*laplace_nd(2*V(c), {1, 2}, {1, 1});
         I(b) <+ 3*laplace_nd(2*V(c), {1, 2}, {1, 1}, 1p);",
    );
    ir.fold_laplace_gains();
    let sites = ir.laplace_sites();
    assert_eq!(sites[0].numerator, [6., 12.]);
    assert_eq!(sites[1].numerator, [2., 4.]);
    assert_eq!(ir.nodes(), ["a", "c", "b"]);
    let (bound, _) = ir.bind_laplace_sites(vec![(); 3], |_| Ok(())).unwrap();
    let rows = bound
        .evaluate(&[0., 5., 0., 0., 9., 0., 3.])
        .unwrap()
        .branches;
    assert_eq!(
        [rows[0].f, rows[1].f, rows[2].f, rows[3].f],
        [9., 9., -5., -5.]
    );
}

#[test]
fn gain_between_nested_laplace_calls_is_applied_once() {
    let mut ir = compile("I(a) <+ laplace_nd(2*laplace_nd(V(b), {1}, {1,1}), {3}, {1,2});");
    ir.fold_laplace_gains();
    let sites = ir.laplace_sites();
    assert_eq!(sites[0].output, sites[1].input);
    assert_eq!(sites[0].numerator[0] * sites[1].numerator[0], 6.);
}

#[test]
fn tied_child_ports_accumulate_and_cancel_jacobian_terms() {
    let src = "module leaf(inout electrical p,s,n);
        analog I(p,n) <+ V(p,n)*V(s,n) + ddt(V(p,s)*V(p,n) + V(s,n)**3);
        endmodule
        module top(inout electrical a,b);
            leaf u(.p(a), .s(a), .n(b));
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), ["a", "b"]);
    for bias in [[2., 0.5], [-1., 1.], [1., 1.]] {
        let x = bias[0] - bias[1];
        let row = &ir.evaluate(&bias).unwrap().branches[0];
        // Both factors of the current depend on a, while V(p,s) cancels identically.
        assert_eq!((row.f, row.q), (x * x, x * x * x));
        assert_eq!(row.df_dv, [2. * x, -2. * x]);
        assert_eq!(row.dq_dv, [3. * x * x, -3. * x * x]);
        check_fd(&ir, &bias);
    }
}

#[test]
fn inherited_named_branch_is_checked_once_per_instance_even_when_unused() {
    for body in ["", "analog I(path) <+ V(path);"] {
        let src = format!(
            "discipline sense; potential Voltage; enddiscipline
             module leaf(p,n); branch (p,n) path; {body} endmodule
             module top(inout electrical a,b, inout sense c);
               leaf good(a,b); leaf bad(a,c);
             endmodule"
        );
        let start = src.find("n) path").unwrap();
        for compile in [
            compile_typed_vams,
            zams_vams::compile_typed_vams_for_circuit,
        ] {
            let errors = compile(&src, &Default::default()).unwrap_err();
            assert_eq!(errors.len(), 1, "{errors:?}");
            let d = &errors[0];
            assert_eq!(d.code, "VAMS-L002");
            assert_eq!((d.span.start, d.span.end), (start, start + 1));
            for detail in ["top.bad", "electrical", "sense"] {
                assert!(d.message.contains(detail), "{d}");
            }
            compile(&src.replace("bad(a,c)", "bad(a,0)"), &Default::default()).unwrap();
        }
    }
}

#[test]
fn ground_preserves_the_declared_access_roles() {
    let src = "discipline sense; potential Voltage; enddiscipline
        module m(inout electrical p); sense refpin; ground refpin;
        analog I(p,refpin) <+ 1; endmodule";
    let errors = compile_typed_vams(src, &Default::default()).unwrap_err();
    assert_eq!(errors.len(), 1, "{errors:?}");
    let d = &errors[0];
    assert_eq!(d.code, "VAMS-L002");
    assert_eq!(&src[d.span.start..d.span.end], "I");
    assert!(d.message.contains("no flow nature"), "{d}");
    assert!(d.message.contains("sense"), "{d}");
    let valid = src.replace("I(p,refpin) <+ 1", "I(p) <+ V(p,refpin)");
    let ir = compile_typed_vams(&valid, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), &["p"]);
}

#[test]
fn misspelled_discipline_clauses_point_to_the_keyword_and_recover() {
    let src = "discipline pad; potential Voltage; floow Current; enddiscipline
        discipline sample; doman discrete; enddiscipline
        module m(inout pad p); endmodule";
    for compile in [
        compile_typed_vams,
        zams_vams::compile_typed_vams_for_circuit,
    ] {
        let errors = compile(src, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 2, "{errors:?}");
        for (d, (keyword, name)) in errors.iter().zip([("floow", "pad"), ("doman", "sample")]) {
            assert_eq!(d.code, "VAMS-L002");
            assert_eq!(&src[d.span.start..d.span.end], keyword);
            assert!(
                d.message.contains(keyword) && d.message.contains(name),
                "{d}"
            );
        }
    }
}

#[test]
fn unused_named_branch_requires_connected_terminals() {
    for endpoints in ["spare", "p,spare"] {
        let src = format!(
            "module leaf(p,spare); branch ({endpoints}) path; endmodule
             module top(inout electrical a); leaf u(a); endmodule"
        );
        let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        assert_eq!(d.code, "VAMS-TYPE001");
        assert_eq!(d.span.start, src.rfind("spare").unwrap());
        assert!(d.message.contains("unconnected terminal 'spare'"), "{d}");
    }
}

#[test]
fn unsupported_current_read_identifies_the_rhs_probe() {
    for probe in ["I(path)", "I(p)", "I(n,p)"] {
        let src = format!(
            "module m(inout electrical p,n); branch (p,n) path;
             analog I(p,n) <+ 2 * {probe}; endmodule"
        );
        let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        assert_eq!(d.code, "VAMS-TYPE001");
        assert_eq!(d.span.start, src.rfind(probe).unwrap());
        assert_eq!(&src[d.span.start..d.span.end], "I");
        assert!(
            d.message.contains(probe) && d.message.contains("current unknown"),
            "{d}"
        );
    }
}

#[test]
fn continuity_proof_follows_locals_defined_before_the_guard() {
    let src = "module m(inout electrical a,b); real x, y;
        analog begin
            x = V(a,b);
            y = 2*x;
            I(a,b) <+ x > 0 ? y : -x;
        end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    ir.validate_current_law().unwrap();
    check_fd(&ir, &[0.4, 0.7]);
    check_fd(&ir, &[0.7, 0.4]);
    let bad = src.replace("2*x", "2*x + 1");
    assert_eq!(
        compile_typed_vams(&bad, &Default::default()).unwrap_err()[0].code,
        "VAMS-TYPE004"
    );
}

#[test]
fn saturated_tanh_retains_the_scaled_first_and_second_derivatives() {
    let ir = compile("I(a) <+ 1e17*tanh(V(a)) + ddt(1e17*ddx(tanh(V(a)), V(a)));");
    for x in [-20_f64, 20.] {
        let row = &ir.evaluate(&[x]).unwrap().branches[0];
        let expected = 1e17 / x.cosh().powi(2);
        close(row.df_dv[0], expected, 1e-14);
        close(row.q, expected, 1e-14);
        close(row.dq_dv[0], -2. * x.tanh() * expected, 1e-14);
    }
}

#[test]
fn compound_math_jacobians_and_symbolic_mixed_partials_match_differences() {
    let expr = "atan2(sinh(V(a,b)),cosh(V(b))) + hypot(V(b),V(a)) * tanh(V(a))
                + pow(2+V(a), V(b))/sqrt(1+V(b)*V(b))";
    let ir = compile(&format!(
        "I(a) <+ {expr} + ddt(ddx({expr}, V(a)));
                               I(b) <+ ddx({expr}, V(b));"
    ));
    for bias in [[0.7, -0.4], [-0.6, 0.2]] {
        check_fd(&ir, &bias);
        let rows = ir.evaluate(&bias).unwrap().branches;
        close(rows[0].q, rows[0].df_dv[0], 1e-12);
        close(rows[1].f, rows[0].df_dv[1], 1e-12);
        close(rows[0].dq_dv[1], rows[1].df_dv[0], 1e-12);
    }
}

#[test]
fn piecewise_math_selects_active_slopes_for_current_and_charge() {
    let ir = compile(
        "I(a,b) <+ max(V(a),V(b)) + ddt(abs(V(a,b)) + min(V(a),V(b)));
        I(b) <+ V(a,b)>0 ? V(a,b) : -V(a,b);",
    );
    assert!(ir.capabilities().contains(Capabilities::PIECEWISE));
    for bias in [[0.7, -0.4], [-0.6, 0.2]] {
        check_fd(&ir, &bias);
        let rows = ir.evaluate(&bias).unwrap().branches;
        close(rows[0].f, bias[0].max(bias[1]), 1e-14);
        close(rows[0].q, rows[0].f, 1e-14);
        close(rows[1].f, (bias[0] - bias[1]).abs(), 1e-14);
    }
}

#[test]
fn min_max_ties_and_abs_zero_agree_in_currents_charges_and_events() {
    let src = "module m(inout electrical a,b);
        real sample;
        analog begin
            @(initial_step) sample = min(V(a),V(b));
            I(a,b) <+ min(V(a),V(b));
            I(b) <+ ddt(max(V(a),V(b)));
            I(a) <+ abs(V(a,b));
            I(b) <+ sample;
        end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    for [a, b] in [[-2., -2.], [3., 3.], [0., -0.], [-0., 0.]] {
        let mut slots = [0.];
        ir.fire(0, 0., 300., &[a, b], &mut slots).unwrap();
        let rows = ir.evaluate(&[a, b, slots[0]]).unwrap().branches;
        for value in [rows[0].f, rows[1].q, rows[3].f] {
            assert_eq!(value.to_bits(), b.to_bits());
        }
        assert_eq!(rows[0].df_dv, [0., 1., 0.]);
        assert_eq!(rows[1].dq_dv, [0., 1., 0.]);
        assert_eq!(rows[2].f.to_bits(), 0);
        assert!(rows[2].df_dv.iter().all(|d| d.to_bits() == 0));
    }
}

#[test]
fn piecewise_math_preserves_continuous_joins_and_rejects_jumps() {
    let ir = compile(
        "I(a) <+ V(a) > min(0.0,-0.0) ? max(V(a),0.0) : abs(V(a));
         I(a) <+ ddt(V(a) < 0 ? min(V(a),0.0) : max(-0.0,V(a)));",
    );
    ir.validate_current_law().unwrap();
    assert!(ir.capabilities().contains(Capabilities::PIECEWISE));
    assert!(!ir.capabilities().contains(Capabilities::ADJOINT));
    for expr in ["min(X,2.0)", "max(-1.0,X)", "abs(X)"] {
        let source =
            |e: &str| format!("module m(inout electrical a); analog I(a) <+ {e}; endmodule");
        let jump = source(&expr.replace('X', "(V(a) > 0 ? 1.0 : 0.0)"));
        let ds = compile_typed_vams(&jump, &Default::default()).unwrap_err();
        assert_eq!(ds[0].code, "VAMS-TYPE004");
        assert_eq!(ds[0].span.start, jump.find('?').unwrap());

        let ddx = source(&format!("ddx({},V(a))", expr.replace('X', "V(a)")));
        let ds = compile_typed_vams(&ddx, &Default::default()).unwrap_err();
        assert!(ds[0].message.contains("piecewise expression inside ddx"));
    }
}

#[test]
fn piecewise_math_preserves_non_finite_operand_diagnostics() {
    for expr in [
        "min(X,1.0)",
        "min(1.0,X)",
        "max(X,1.0)",
        "max(1.0,X)",
        "abs(X)",
    ] {
        for (op, x) in [("sqrt", -1.), ("exp", 1000.)] {
            let runtime = expr.replace('X', &format!("{op}(V(a))"));
            let ir = compile(&format!("I(a) <+ {runtime};"));
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                assert_eq!(ir.evaluate(&[bad]).unwrap_err().code, "VAMS-EVAL001");
            }
            let err = ir.evaluate(&[x]).unwrap_err();
            assert_eq!(err.code, "VAMS-EVAL002");
            assert!(err.message.contains(op), "{err}");

            let folded = expr.replace('X', &format!("{op}({x:e})"));
            let src = format!(
                "module m(inout electrical a); parameter real k={folded};
                 analog I(a) <+ k; endmodule"
            );
            let ds = compile_typed_vams(&src, &Default::default()).unwrap_err();
            assert_eq!(ds[0].code, "VAMS-TYPE001");
            assert_eq!(ds[0].span.start, src.find(op).unwrap());
        }
    }
}

#[test]
fn atan2_slopes_remain_representable_when_the_radius_overflows() {
    let ir = compile("I(a) <+ atan2(V(a),V(b)) + ddt(ddx(atan2(V(a),V(b)), V(a)));");
    let x = 1.5e308;
    let row = &ir.evaluate(&[x, x]).unwrap().branches[0];
    close(row.f, std::f64::consts::FRAC_PI_4, 1e-15);
    close(row.df_dv[0] * x, 0.5, 1e-15);
    close(row.df_dv[1] * x, -0.5, 1e-15);
    close(row.q * x, 0.5, 1e-15);
}

#[test]
fn comparator_transition_probes_both_directions_and_holds_the_sample() {
    let src = "module cmp_strongarm(inout electrical inp,inn,out);
        parameter real vhi=1.2, vlo=-0.2, td=5p, tr=30p, tf=40p;
        analog V(out) <+ transition((V(inp,inn)>0.0) ? vhi : vlo, td, tr, tf);
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), ["out", "inp", "inn"]);
    assert_eq!((ir.slot_count(), ir.input_count()), (1, 5));
    assert!(ir.samples_initial_voltage());
    assert!(ir
        .capabilities()
        .contains(Capabilities::EVENTS | Capabilities::TRANSITION | Capabilities::CHECKPOINT));
    assert!(matches!(ir.events()[0].trigger, Trigger::Initial));
    let guards: Vec<_> = ir.expr_crossings().collect();
    assert_eq!(guards.len(), 1);
    let g = guards[0];
    assert_eq!(g.comparison, Some(BinaryOp::Gt));
    assert_eq!((g.direction, g.above, g.tolerance), (0, false, 0.));
    assert_eq!(&src[g.span.start..g.span.end], ">");
    assert!(matches!(
        ir.events()[g.event].trigger,
        Trigger::Crossing {
            p: Some(1),
            n: Some(2),
            level: 0.,
            direction: 0,
            ..
        }
    ));
    let ramp = &ir.transitions()[0];
    assert_eq!((ramp.delay, ramp.rise, ramp.fall), (5e-12, 30e-12, 40e-12));
    let mut slots = [0.];
    ir.fire(0, 0., 300., &[0., 0.5, 0.5], &mut slots).unwrap();
    assert_eq!(slots, [-0.2]);
    // A 100 ps trial step straddles a 30 ps ramp. Probe all the way to
    // equality, then latch the first representable voltage on the new side.
    for (time, input, target) in [
        (100e-12, 0.5f64.next_up(), 1.2),
        (200e-12, 0.5f64.next_down(), -0.2),
    ] {
        let held = slots;
        let v = [0., input, 0.5];
        assert_eq!(
            ir.eval_expr_crossing(g.event, time, 300., &[0., 0.5, 0.5], &slots)
                .unwrap(),
            Some(0.)
        );
        assert_eq!(
            ir.eval_expr_crossing(g.event, time, 300., &v, &slots)
                .unwrap(),
            Some(input - 0.5)
        );
        assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), held);
        ir.fire(g.event, time, 300., &v, &mut slots).unwrap();
        assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [target]);
        let y = ir.evaluate(&[0., input, 0.5, slots[0], 0.375]).unwrap();
        assert_eq!(y.branches[0].f, 0.375);
        assert_eq!(y.branches[0].df_dv, [0., 0., 0., 0., 1.]);
    }
    let key = |s: &str| {
        compile_typed_vams_for_circuit(s, &Default::default())
            .unwrap()
            .fingerprint()
    };
    assert_eq!(ir.fingerprint(), key(&format!("\n{src}")));
    assert_ne!(ir.fingerprint(), key(&src.replace(">0.0", ">=0.0")));
    let bound = ir.bind_laplace_sites(vec![(); 3], |_| Ok(())).unwrap().0;
    assert_eq!(
        bound.validate_current_law().unwrap_err().code,
        "VAMS-BIND001"
    );
    bound.validate_current_law_with_expr_crossings().unwrap();
}

#[test]
fn transition_comparisons_distinguish_arrival_at_zero_from_departure() {
    // Approach equality from each side, hold for a second sample, then leave.
    let inputs = [0., 0.5, 0.5, 1., 0.5, 0.5, 0.];
    for (test, op, targets) in [
        ("V(in)>th", BinaryOp::Gt, [0., 0., 0., 1., 0., 0., 0.]),
        ("V(in)>=th", BinaryOp::Ge, [0., 1., 1., 1., 1., 1., 0.]),
        ("V(in)<th", BinaryOp::Lt, [1., 0., 0., 0., 0., 0., 1.]),
        ("V(in)<=th", BinaryOp::Le, [1., 1., 1., 0., 1., 1., 1.]),
        ("V(in)==th", BinaryOp::Eq, [0., 1., 1., 0., 1., 1., 0.]),
        ("V(in)!=th", BinaryOp::Ne, [1., 0., 0., 1., 0., 0., 1.]),
    ] {
        let src = format!(
            "module m(inout electrical in,out);
            parameter real th=0.5;
            analog I(out)<+transition({test} ? 1 : 0,0,30p);
            endmodule"
        );
        let ir = compile_typed_vams(&src, &Default::default()).unwrap();
        let guard = ir.expr_crossings().next().unwrap();
        assert_eq!(guard.comparison, Some(op));
        assert_eq!(ir.events()[guard.event].comparison, Some(op));
        let mut slots = [0.];
        let mut previous = None;
        for (i, (input, want)) in inputs.into_iter().zip(targets).enumerate() {
            let v = [0., input];
            let t = i as f64;
            let residual = ir
                .eval_expr_crossing(guard.event, t, 300., &v, &slots)
                .unwrap()
                .unwrap();
            assert_eq!(residual, input - 0.5);
            let side = guard.comparison_value(residual);
            assert_eq!(side, Some(want != 0.), "{test} at step {i}");
            if side != previous {
                let event = if i == 0 { 0 } else { guard.event };
                ir.fire(event, t, 300., &v, &mut slots).unwrap();
            }
            assert_eq!(
                ir.transition_targets(&slots, 300.).unwrap(),
                [want],
                "{test} at step {i}"
            );
            previous = side;
        }
    }
}

#[test]
fn projected_threshold_cannot_replace_the_expression_at_a_rounding_boundary() {
    let ir = compile("I(c)<+transition(V(a)+100.0 > 100.5,0,30p);");
    let guard = ir.expr_crossings().next().unwrap();
    let Trigger::Crossing { p, n, level, .. } = ir.events()[guard.event].trigger else {
        panic!("missing projected threshold");
    };
    assert_eq!((p, n, level), (Some(1), None, 0.5));
    let v = [0., level.next_up()];
    assert_eq!(guard.comparison_value(v[1] - level), Some(true));
    let mut slots = [0.];
    let residual = ir
        .eval_expr_crossing(guard.event, 0., 300., &v, &slots)
        .unwrap()
        .unwrap();
    assert_eq!(residual, 0.);
    assert_eq!(guard.comparison_value(residual), Some(false));
    ir.fire(0, 0., 300., &v, &mut slots).unwrap();
    assert_eq!(slots, [0.]);
    assert_eq!(ir.validate_current_law().unwrap_err().code, "VAMS-BIND001");
    ir.validate_current_law_with_expr_crossings().unwrap();
}

#[test]
fn adc_transition_preserves_joined_locals_and_all_fifteen_thresholds() {
    let src = "module adc_ideal_4b(inout electrical vin,out);
        integer code;
        analog begin
            code=0;
            for (integer k=1; k<16; k++) if (V(vin)>=k*0.125) code=k;
            V(out)<+transition(code,0,30p);
        end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), ["vin", "out"]);
    assert_eq!(ir.slot_count(), 1);
    let guards: Vec<_> = ir.expr_crossings().collect();
    assert_eq!(guards.len(), 15);
    let mut slots = [0.];
    ir.fire(0, 0., 300., &[0., 0.], &mut slots).unwrap();
    for falling in [false, true] {
        for i in 1..16 {
            let k = if falling { 16 - i } else { i };
            let g = guards[k - 1];
            assert_eq!(g.comparison, Some(BinaryOp::Ge));
            assert_eq!(g.direction, 0);
            let level = k as f64 * 0.125;
            let v = [level + if falling { -0.0625 } else { 0.0625 }, 0.];
            assert_eq!(
                ir.eval_expr_crossing(g.event, 0., 300., &v, &slots)
                    .unwrap(),
                Some(v[0] - level)
            );
            ir.fire(g.event, 0., 300., &v, &mut slots).unwrap();
            let code = if falling { k - 1 } else { k };
            assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [code as f64]);
        }
    }
}

#[test]
fn dac_transition_combines_comparisons_and_a_clock_enable() {
    let src = "module dac_ideal_4b(inout electrical clk,d0,d1,d2,d3,out);
        real level;
        analog begin
            if (V(clk)>0.75)
                level=(V(d0)>0.5)+2*(V(d1)>0.5)+4*(V(d2)>0.5)+8*(V(d3)>0.5);
            else level=-1.0;
            I(out)<+transition(level/16.0,0,30p);
        end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    ir.validate_current_law_with_expr_crossings().unwrap();
    let guards: Vec<_> = ir.expr_crossings().collect();
    assert_eq!(guards.len(), 5);
    let mut slots = [0.];
    let mut v = [0.; 6];
    ir.fire(0, 0., 300., &v, &mut slots).unwrap();
    assert_eq!(slots, [-1. / 16.]);
    assert_eq!(
        ir.eval_expr_crossing(guards[1].event, 0., 300., &v, &slots)
            .unwrap(),
        None
    );
    v[0] = 1.;
    ir.fire(guards[0].event, 0., 300., &v, &mut slots).unwrap();
    for i in 0..16 {
        let bits = i ^ (i >> 1);
        for j in 1..=4 {
            let bit = f64::from(bits & (1 << (j - 1)) != 0);
            if v[j] != bit {
                v[j] = bit;
                let event = guards[j].event;
                assert_eq!(
                    ir.eval_expr_crossing(event, 0., 300., &v, &slots).unwrap(),
                    Some(bit - 0.5)
                );
                ir.fire(event, 0., 300., &v, &mut slots).unwrap();
            }
        }
        assert_eq!(
            ir.transition_targets(&slots, 300.).unwrap(),
            [f64::from(bits) / 16.]
        );
    }
}

#[test]
fn transition_guards_evaluate_affine_and_nonlinear_operands_only_on_active_paths() {
    let ir = compile("I(c)<+transition(2.0*V(a)-V(b)>1.0 && sqrt(V(a))>V(b),0,30p);");
    let guards: Vec<_> = ir.expr_crossings().collect();
    assert_eq!(guards.len(), 2);
    let mut slots = [0.];
    for (v, lhs, rhs, want) in [
        ([0., -1., 1.], -4., None, 0.),
        ([0., 4., 1.], 6., Some(1.), 1.),
        ([0., 4., 3.], 4., Some(-1.), 0.),
    ] {
        for (g, expected) in guards.iter().zip([Some(lhs), rhs]) {
            assert_eq!(
                ir.eval_expr_crossing(g.event, 0., 300., &v, &slots)
                    .unwrap(),
                expected
            );
        }
        ir.fire(guards[0].event, 0., 300., &v, &mut slots).unwrap();
        assert_eq!(slots, [want]);
    }
    let bad = [0., -1., -4.];
    let err = ir
        .fire(guards[1].event, 0., 300., &bad, &mut slots)
        .unwrap_err();
    assert_eq!(err.code, "VAMS-EVAL002");
    assert_eq!(slots, [0.]);
    assert_eq!(ir.validate_current_law().unwrap_err().code, "VAMS-BIND001");
    ir.validate_current_law_with_expr_crossings().unwrap();
}

#[test]
fn transition_samples_event_operands_atomically_between_voltage_crossings() {
    let src = "module m(inout electrical in,out);
        real count;
        analog begin
            @(timer(1,1)) count=count+1.0;
            I(out)<+transition(V(in)>0 ? 1.0/(count-2.0) : 0.0,0,30p);
            I(out)<+transition(count,0,30p);
        end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.slot_count(), 2);
    let mut slots = [0.; 2];
    ir.fire(1, 0., 300., &[0., 1.], &mut slots).unwrap();
    assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [-0.5, 0.]);
    ir.fire(0, 1., 300., &[0., 1.], &mut slots).unwrap();
    assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [-1., 1.]);
    let err = ir.fire(0, 2., 300., &[0., 1.], &mut slots).unwrap_err();
    assert_eq!(err.code, "VAMS-EVAL002");
    assert_eq!(slots, [1., -1.]);
    ir.fire(0, 2., 300., &[0., -1.], &mut slots).unwrap();
    assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [0., 2.]);
}

#[test]
fn transition_samples_only_after_simultaneous_event_writes() {
    let src = "module m(inout electrical in,out);
        real a,b;
        analog @(initial_step) a=1;
        analog I(out)<+transition(V(in)>0 ? a/b : 0,0,30p);
        analog @(initial_step) b=2;
        analog @(timer(1)) b=0;
        analog @(timer(1)) b=b+a+3;
        analog @(timer(2)) a=2;
        analog @(timer(2)) b=0;
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    let initial: Vec<_> = ir
        .events()
        .iter()
        .enumerate()
        .filter_map(|(i, e)| matches!(e.trigger, Trigger::Initial).then_some(i))
        .collect();
    let v = [0., 1.];
    let mut slots = [0.; 3];
    // The implicit initial sample appears between the two explicit writes.
    assert_eq!(initial, [0, 1, 3]);
    ir.fire_batch(&initial, 0., 300., &v, &mut slots).unwrap();
    assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [0.5]);

    // A transient zero divisor is harmless. A final one rolls back both writes.
    ir.fire_batch(&[4, 5], 1., 300., &v, &mut slots).unwrap();
    assert_eq!(slots, [1., 4., 0.25]);
    let err = ir
        .fire_batch(&[6, 7], 2., 300., &v, &mut slots)
        .unwrap_err();
    assert_eq!(err.code, "VAMS-EVAL002");
    assert_eq!(slots, [1., 4., 0.25]);
}

#[test]
fn explicit_expression_crossings_preserve_direction_tolerance_and_event_writes() {
    let src = "module m(inout electrical x,y,out);
        real held;
        analog begin
            @(cross(V(x)*V(y)-0.25,-1,2p)) held=V(x);
            @(above(sin(V(y)),1p)) held=V(y);
            I(out)<+transition(held,0,30p);
        end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    let guards: Vec<_> = ir.expr_crossings().collect();
    assert_eq!(guards.len(), 2);
    assert_eq!(ir.validate_current_law().unwrap_err().code, "VAMS-BIND001");
    ir.validate_current_law_with_expr_crossings().unwrap();
    assert_eq!(
        (guards[0].direction, guards[0].above, guards[0].tolerance),
        (-1, false, 2e-12)
    );
    assert!(guards[1].above);
    assert_eq!(guards[1].tolerance, 1e-12);
    let v = [0.25, 0.5, 0.];
    let mut slots = [0.];
    for (g, value) in guards.iter().zip([-0.125, 0.5f64.sin()]) {
        assert_eq!(ir.events()[g.event].comparison, None);
        assert_eq!(g.comparison, None);
        assert_eq!(g.comparison_value(value), None);
        assert_eq!(
            ir.eval_expr_crossing(g.event, 0., 300., &v, &slots)
                .unwrap(),
            Some(value)
        );
        ir.fire(g.event, 0., 300., &v, &mut slots).unwrap();
        assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [v[g.event]]);
    }
}

#[test]
fn continuous_transition_targets_fail_closed_even_with_a_discrete_dependency() {
    for target in [
        "V(in) * 2.0",
        "V(in)",
        "saved + V(in)",
        "min(V(in),1.0)",
        "V(in)>0 ? 1.0 : V(in)",
        "(V(in)>0)*V(in)",
        "x",
    ] {
        let src = format!(
            "module m(inout electrical in,out);
            real saved,x;
            analog begin
                @(timer(1n)) saved = V(in);
                x = V(in) + 1.0;
                V(out) <+ transition({target}, 0, 10p, 10p);
            end endmodule"
        );
        for build in [compile_typed_vams, compile_typed_vams_for_circuit] {
            let ds = build(&src, &Default::default()).unwrap_err();
            assert_eq!(ds[0].code, "VAMS-TRANS001", "{target} {ds:?}");
            assert_eq!(&src[ds[0].span.start..ds[0].span.end], "transition");
        }
    }
}
