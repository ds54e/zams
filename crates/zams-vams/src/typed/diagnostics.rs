//! Built-in call diagnostics shared by constant folding, emission and typed evaluation.
use super::Unary;

pub(super) fn continuous_transition(span: crate::Span) -> crate::Diagnostic {
    crate::Diagnostic::error(
        "VAMS-TRANS001",
        span,
        "transition requires a piecewise-constant target. Compare the voltage with a threshold or sample it in an event body",
    )
}

pub(crate) fn arity(name: &str, expected: &str, got: usize) -> String {
    format!("{name} expects {expected}, got {got}")
}

impl Unary {
    pub(super) fn domain_error(self, x: f64, value: f64) -> String {
        match self {
            Self::Ln if x <= 0. => format!("ln requires a positive argument, got {x:?}"),
            Self::Sqrt if x < 0. => format!("sqrt requires a nonnegative argument, got {x:?}"),
            Self::Sqrt if x == 0. => "sqrt derivative is undefined at zero".into(),
            Self::Exp if value.is_finite() => format!("exp derivative overflow at argument {x:?}"),
            Self::Exp => format!("exp overflow at argument {x:?}"),
            Self::Ln => format!("non-finite ln derivative at argument {x:?}"),
            Self::Sqrt => format!("non-finite sqrt derivative at argument {x:?}"),
            _ => "non-finite expression value or derivative".into(),
        }
    }
}

pub(super) fn power_domain_error(base: f64, exponent: f64) -> String {
    if base < 0. && exponent.fract() != 0. {
        format!(
            "pow requires an integer exponent for a negative base, got pow({base:?}, {exponent:?})"
        )
    } else if base == 0. && exponent < 0. {
        format!("pow cannot raise zero to a negative exponent, got {exponent:?}")
    } else {
        format!("pow overflow for base {base:?} and exponent {exponent:?}")
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        compile_typed_vams, compile_typed_vams_for_circuit, compile_vams, parse_vams, Diagnostic,
        ParameterValues, Severity, Span, TopItem,
    };

    fn assert_error(src: &str, err: &Diagnostic, code: &str, token: &str, details: &[&str]) {
        let start = src.rfind(token).unwrap();
        let prefix = &src[..start];
        let line = prefix.matches('\n').count() + 1;
        let col = prefix.rsplit('\n').next().unwrap().len() + 1;
        assert_eq!((err.severity, err.code), (Severity::Error, code), "{err}");
        assert_eq!(
            err.span,
            Span::new(line, col, start, start + token.len()),
            "{err}"
        );
        for detail in details {
            assert!(err.message.contains(detail), "missing {detail:?} in {err}");
        }
    }

    // Check the same operator in the constant folder and in both analog backends.
    fn check_invalid_expression(expr: &str, token: &str, details: &[&str]) {
        for context in ["parameter real result =", "analog I(p) <+"] {
            let src = format!(
                "module m(inout electrical p);\n  parameter integer n=3; parameter real r=2;\n  {context} {expr}; endmodule"
            );
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_error(&src, &errors[0], "VAMS-ELAB007", token, details);
            let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
            assert_error(&src, &errors[0], "VAMS-TYPE001", token, details);
        }
    }

    #[test]
    fn constant_zero_divisors_report_the_operator() {
        for expr in ["1/0", "0/0", "r / -0.0", "1 / (n - 3)", "1 / (n ? 0 : 2)"] {
            check_invalid_expression(expr, "/", &["division by zero"]);
        }
        for expr in ["5 % 0", "n % (1/2)", "n % (3 - n)", "r % -0.0"] {
            check_invalid_expression(expr, "%", &["modulo by zero"]);
        }
    }

    #[test]
    fn nature_tolerance_preserves_the_inner_operator_error() {
        let src = "nature Sense;
  abstol = 1 + (4 % 0); endnature";
        let errors = parse_vams(src).unwrap_err();
        assert_error(
            src,
            &errors[0],
            "VAMS-PAR006",
            "%",
            &["abstol", "modulo by zero"],
        );
    }

    #[test]
    fn negative_shifts_report_the_full_operator() {
        for op in ["<<", ">>", "<<<", ">>>"] {
            check_invalid_expression(&format!("n {op} -1"), op, &["negative shift count"]);
            check_invalid_expression(&format!("n {op} (2-n)"), op, &["negative shift count"]);
        }
    }

    #[test]
    fn integer_only_operators_check_both_kinds_even_in_dead_arms() {
        for op in ["<<", ">>", "&", "|", "^", "^~", "~^", "%"] {
            for expr in [
                format!("r {op} 1"),
                format!("1 {op} 2.0"),
                format!("1 ? 0 : (1 {op} (n ? 1 : r))"),
            ] {
                check_invalid_expression(&expr, op, &["integer operands"]);
            }
        }
        check_invalid_expression("~sqrt(4)", "~", &["bitwise", "integer operand"]);
    }

    #[test]
    fn ternary_requires_compatible_branches_even_when_the_condition_is_known() {
        for expr in [r#"1 ? n : "off""#, r#"0 ? "on" : r"#] {
            check_invalid_expression(expr, "?", &["ternary", "branch types", "numeric", "string"]);
        }
    }

    #[test]
    fn analog_operators_validate_dynamic_operands_and_constant_denominators() {
        for (expr, token, detail) in [
            ("V(p) / (2 - 2)", "/", "division by zero"),
            ("V(p) % (1 - 1)", "%", "modulo by zero"),
            ("white_noise(1 / 0)", "/", "division by zero"),
            ("V(p) << 1", "<<", "integer operands"),
            ("1 & V(p)", "&", "integer operands"),
            (r#"V(p) ? V(p) : "off""#, "?", "mismatched ternary"),
        ] {
            let src = format!("module m(inout electrical p);\nanalog I(p) <+ {expr}; endmodule");
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_error(&src, &errors[0], "VAMS-ELAB007", token, &[detail]);
            let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
            assert_error(&src, &errors[0], "VAMS-TYPE001", token, &[detail]);
        }
    }

    #[test]
    fn guarded_domain_errors_are_checked_only_on_the_active_path() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        for (expr, token, detail) in [
            ("2 / 0", "/", "division by zero"),
            ("1 % 0", "%", "modulo by zero"),
            ("1 << -1", "<<", "negative shift count"),
        ] {
            let src = format!(
                "module m(inout electrical p); parameter integer n=1 ? 5 : {expr};
                 analog begin
                    if (0) I(p) <+ {expr};
                    I(p) <+ (0 && ({expr})) + (V(p) ? n : {expr});
                 end endmodule"
            );
            compile_vams(&src, &opts).unwrap();
            let ir = compile_typed_vams(&src, &opts).unwrap();
            assert_eq!(ir.evaluate(&[1.]).unwrap().branches[0].f, 5.);
            let err = ir.evaluate(&[0.]).unwrap_err();
            assert_error(&src, &err, "VAMS-EVAL002", token, &[detail]);
        }
    }

    #[test]
    fn integer_operators_agree_in_parameters_and_analog_gains() {
        for (expr, expected) in [
            ("1 | 2 ^ 3 & 1", 3.),
            ("1 << 1 + 2", 8.),
            ("~3 & 15", 12.),
            ("5 ^~ 1", -5.),
            ("-7 % 4", -3.),
            ("-2147483648 % -1", 0.),
            ("1 << 32", 0.),
            ("-1 >> 1", 2147483647.),
            ("-1 >>> 99", -1.),
            ("(1 ? 5 : 2.0) / 2", 2.5),
        ] {
            let src = format!(
                "module m(inout electrical p); parameter real k={expr};
                 analog I(p) <+ k + ({expr}) * V(p); endmodule"
            );
            let ir = compile_vams(&src, &Default::default()).unwrap().analog_ir;
            assert_eq!(ir.params["k"], expected, "{expr}");
            let ir = compile_typed_vams(&src, &Default::default()).unwrap();
            let point = ir.evaluate(&[2.]).unwrap();
            assert_eq!(point.branches[0].f, 3. * expected, "{expr}");
            assert_eq!(point.branches[0].df_dv, [expected], "{expr}");
        }
    }

    #[test]
    fn builtin_arity_reports_expected_and_actual_at_the_callee() {
        for (call, expected, got) in [
            ("$vt(1, 2)", "zero or one argument", 2),
            ("$temperature(1, 2)", "no arguments", 2),
            ("exp()", "one argument", 0),
            ("ln(1, 2)", "one argument", 2),
            ("sqrt()", "one argument", 0),
            ("sin(1, 2)", "one argument", 2),
            ("cos()", "one argument", 0),
            ("tanh(1, 2)", "one argument", 2),
            ("limexp()", "one argument", 0),
            ("pow(V(p))", "two arguments", 1),
            ("ddt()", "one argument", 0),
            ("idt(1, 2, 3, 4, 5)", "one argument", 5),
            ("slew()", "one to three arguments", 0),
            ("slew(V(p), 1, -2, 3)", "one to three arguments", 4),
            ("transition(1, 2, 3, 4, 5)", "one to four arguments", 5),
            ("ddx(V(p))", "two arguments", 1),
            ("absdelay(1, 2, 3)", "two arguments", 3),
            ("white_noise()", "one or two arguments", 0),
            ("flicker_noise(1)", "two or three arguments", 1),
            ("laplace_nd(1)", "three or four arguments", 1),
        ] {
            let name = call.split_once('(').unwrap().0;
            let src = format!(
                "module m(inout electrical p);\nanalog I(p) <+ V(p) +\n    {call}; endmodule"
            );
            for compile in [compile_typed_vams, compile_typed_vams_for_circuit] {
                let errors = compile(&src, &Default::default()).unwrap_err();
                assert_error(
                    &src,
                    &errors[0],
                    "VAMS-TYPE001",
                    name,
                    &[name, expected, &format!("got {got}")],
                );
            }
        }
    }

    fn check_system_error(stmt: &str, token: &str, details: &[&str]) {
        let src = format!("module m(inout electrical p);\nanalog begin\n  {stmt};\nend endmodule");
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
            assert_eq!(errors.len(), 1, "{errors:?}");
            assert_error(&src, &errors[0], code, token, details);
        }
    }

    #[test]
    fn system_calls_report_bad_signatures_and_context_at_the_callee() {
        for (stmt, name, reason) in [
            ("I(p) <+ $vt(1, 2)", "$vt", "zero or one argument, got 2"),
            (
                "I(p) <+ $temperature(300)",
                "$temperature",
                "no arguments, got 1",
            ),
            (
                "I(p) <+ sin($abstime(1))",
                "$abstime",
                "no arguments, got 1",
            ),
            ("$bound_step", "$bound_step", "one argument, got 0"),
            ("$bound_step()", "$bound_step", "one argument, got 0"),
            ("$bound_step(1, 2)", "$bound_step", "one argument, got 2"),
            (
                "$discontinuity(0, 1)",
                "$discontinuity",
                "zero or one argument, got 2",
            ),
            ("$unknown(42)", "$unknown", "unsupported system task"),
            ("$finish", "$finish", "unsupported system task"),
            (
                "I(p) <+ $unknown()",
                "$unknown",
                "unsupported system function",
            ),
            (
                "I(p) <+ $unknown",
                "$unknown",
                "unsupported system function",
            ),
            (
                "I(p) <+ $bound_step(1n)",
                "$bound_step",
                "cannot be used as an expression",
            ),
            ("$vt(300)", "$vt", "requires an expression"),
        ] {
            check_system_error(stmt, name, &[name, reason]);
        }
    }

    #[test]
    fn system_calls_report_missing_arguments_without_cascading() {
        check_system_error(
            "$bound_step(,1n)",
            ",",
            &["$bound_step", "missing argument 1"],
        );
        check_system_error("I(p) <+ $vt(300,)", ")", &["$vt", "missing argument 2"]);
    }

    #[test]
    fn system_calls_point_to_non_numeric_operands() {
        for (stmt, name, token, kind) in [
            (r#"I(p) <+ $vt("cold")"#, "$vt", r#""cold""#, "string"),
            (r#"I(p) <+ $vt(sqrt("bad"))"#, "$vt", r#""bad""#, "string"),
            (
                r#"$bound_step(1 ? 1n : "bad")"#,
                "$bound_step",
                r#""bad""#,
                "string",
            ),
            (
                r#"$discontinuity("first")"#,
                "$discontinuity",
                r#""first""#,
                "string",
            ),
            ("I(p) <+ $vt('{300, 310})", "$vt", "'{300, 310}", "array"),
            ("$bound_step({1, 2})", "$bound_step", "{1, 2}", "array"),
        ] {
            check_system_error(stmt, token, &[name, "real scalar", kind]);
        }
    }

    #[test]
    fn system_functions_and_standalone_tasks_survive_emission() {
        let src = "module m(inout electrical p);
            parameter real dt = 1n;
            analog begin
                $bound_step(dt);
                $discontinuity;
                $discontinuity();
                $discontinuity(1);
                I(p) <+ $abstime + $abstime() + $vt + $vt() + $vt(300)
                    + $vt($temperature) + $temperature();
            end endmodule";
        let va = compile_vams(src, &Default::default())
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        for text in [
            "$bound_step(dt);",
            "$discontinuity;",
            "$discontinuity();",
            "$discontinuity(1);",
            "($abstime + $abstime())",
            "+ $vt)",
            "+ $vt())",
            "$vt(300)",
            "$vt($temperature)",
            "$temperature()",
        ] {
            assert!(va.contains(text), "missing {text} in {va}");
        }
        compile_vams(&va, &Default::default()).unwrap();
    }

    #[test]
    fn explicit_thermal_voltage_preserves_temperature_and_voltage_dependence() {
        let src = "module m(inout electrical p);
            parameter real nominal = $vt(300);
            analog I(p) <+ nominal + $vt($temperature + V(p)) - $vt();
            endmodule";
        let k_over_q = 1.380649e-23 / 1.602176634e-19;
        let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
        assert_eq!(ir.params["nominal"], 300. * k_over_q);
        for compile in [compile_typed_vams, compile_typed_vams_for_circuit] {
            let ir = compile(src, &Default::default()).unwrap();
            for kelvin in [250., 400.] {
                let point = ir.evaluate_at_temperature(&[5.], kelvin).unwrap();
                let row = &point.branches[0];
                assert!((row.f - 305. * k_over_q).abs() < 1e-15);
                assert_eq!(row.df_dv, [k_over_q]);
            }
        }
    }

    #[test]
    fn emitted_calls_report_their_own_optional_argument_counts() {
        for (call, expected, got) in [
            ("ln()", "one argument", 0),
            ("pow(2, 3, 4)", "two arguments", 3),
            ("ddx(1)", "two arguments", 1),
            ("ddt()", "one or two arguments", 0),
            ("ddt(1, 2, 3)", "one or two arguments", 3),
            ("idt()", "one to four arguments", 0),
            ("idt(1, 2, 3, 4, 5)", "one to four arguments", 5),
            ("absdelay(1)", "two or three arguments", 1),
            ("slew()", "one to three arguments", 0),
            ("slew(V(p), 1, -2, 3)", "one to three arguments", 4),
            ("transition()", "one to four arguments", 0),
            ("transition(1, 2, 3, 4, 5)", "one to four arguments", 5),
        ] {
            let src =
                format!("module m(inout electrical p);\nanalog I(p) <+ V(p) + {call}; endmodule");
            let name = call.split_once('(').unwrap().0;
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_error(
                &src,
                &errors[0],
                "VAMS-ELAB007",
                name,
                &[name, expected, &format!("got {got}")],
            );
        }
    }

    #[test]
    fn analog_operator_bounds_point_to_the_failing_operand() {
        for (call, token, detail) in [
            ("ddt(V(p), 1 + V(p))", "V", "tolerance"),
            ("idt(V(p), 0, 0, V(p))", "V", "tolerance"),
            ("ddt(V(p), -1p)", "-", "positive"),
            ("idt(V(p), 0, 0, 1/2)", "/", "positive"),
            ("slew(V(p), 0)", "0", "rise rate"),
            ("slew(V(p), -1)", "-", "finite positive constant"),
            ("slew(V(p), 1, 0)", "0", "fall rate"),
            ("slew(V(p), 1e6, 2e6)", "2e6", "finite negative constant"),
            ("slew(V(p), 1/0)", "/", "finite"),
            ("slew(V(p), V(p))", "V", "constant"),
            ("slew(V(p), 1, -1/0)", "/", "finite"),
            ("slew(V(p), 1, V(p))", "V", "constant"),
            ("transition(1, -1p)", "-", "delay"),
            ("transition(1, 0, -1p)", "-", "rise"),
            ("transition(1, 0, 1p, -1p)", "-", "fall"),
        ] {
            let src = format!(
                "module m(inout electrical p);\nanalog I(p) <+ V(p) +\n    {call}; endmodule"
            );
            let name = call.split_once('(').unwrap().0;
            let code = match name {
                "ddt" | "idt" => "VAMS-TYPE001",
                _ => "VAMS-ELAB007",
            };
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_error(&src, &errors[0], code, token, &[name, detail]);
            let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
            assert_error(&src, &errors[0], "VAMS-TYPE001", token, &[name, detail]);
        }
    }

    #[test]
    fn slew_without_rates_passes_through_value_and_derivative() {
        let src = "module m(inout electrical p); analog I(p) <+ slew(V(p)); endmodule";
        for compile in [compile_typed_vams, compile_typed_vams_for_circuit] {
            let ir = compile(src, &Default::default()).unwrap();
            let result = ir.evaluate(&[-2.5]).unwrap();
            assert_eq!(result.branches[0].f, -2.5);
            assert_eq!(result.branches[0].df_dv, [1.]);
        }
    }

    #[test]
    fn slew_accepts_positive_rise_and_negative_fall_rates() {
        let src = "module m(inout electrical p); analog I(p) <+ slew(V(p), 1e6, -2e6); endmodule";
        let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
        assert!(ir.emit_openvaf_va().contains("slew(V(p), 1e6, (-2e6))"));
    }

    #[test]
    fn slew_rates_use_instance_overrides_and_integer_division() {
        let src = "module leaf #(parameter integer n=0)(inout electrical p);
            analog I(p) <+ slew(V(p), 1, n/2);
            endmodule
            module top(inout electrical a); leaf #(.n(-3)) u(a); endmodule";
        let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
        let va = ir.emit_openvaf_va();
        assert!(va.contains("branch (a) top_u_$b0;"), "{va}");
        assert!(
            va.contains("slew(V(top_u_$b0), 1, top_$idiv0(top_u_n, 2))"),
            "{va}"
        );

        let bad = src.replace(".n(-3)", ".n(-1)");
        let errors = compile_vams(&bad, &Default::default()).unwrap_err();
        assert_error(
            &bad,
            &errors[0],
            "VAMS-ELAB007",
            "/",
            &["slew fall rate", "negative"],
        );
    }

    #[test]
    fn valid_analog_calls_preserve_optional_arguments_and_parameter_references() {
        for call in [
            "ddt(V(p))",
            "ddt(V(p), Voltage)",
            "idt(V(p))",
            "idt(V(p), 0)",
            "idt(V(p), 0, V(p))",
            "idt(V(p), 0, V(p), k)",
            "slew(V(p))",
            "slew(V(p), k)",
            "slew(V(p), k, (k / (-2)))",
            "transition(1)",
            "transition(1, 0)",
            "transition(1, 0, k)",
            "transition(1, 0, 0, 0)",
        ] {
            let src = format!(
                "module m(inout electrical p); parameter integer k=3;
                 analog V(p) <+ {call}; endmodule"
            );
            let ir = compile_vams(&src, &Default::default()).unwrap().analog_ir;
            let va = ir.emit_openvaf_va();
            let emitted = call.replace("(k / (-2))", "m_$idiv0(k, (-2))");
            assert!(va.contains(&format!("V(p) <+ {emitted};")), "{va}");
        }
    }

    #[test]
    fn builtin_domains_distinguish_bad_values_from_singular_derivatives() {
        for (call, bias, name, detail) in [
            ("ln(V(p))", 0., "ln", "positive"),
            ("ln(V(p))", -1., "ln", "positive"),
            ("sqrt(V(p))", -1., "sqrt", "nonnegative"),
            ("sqrt(V(p))", 0., "sqrt", "derivative"),
            ("pow(V(p), 0.5)", -1., "pow", "integer exponent"),
            ("pow(V(p), -1)", 0., "pow", "negative exponent"),
            ("pow(V(p), 2)", 1e200, "pow", "overflow"),
            ("pow(V(p), 0.5)", 0., "pow", "derivative"),
            ("pow(-2, V(p))", 2., "pow", "derivative"),
            ("exp(V(p))", 1000., "exp", "overflow"),
            ("limexp(V(p))", f64::MAX, "limexp", "overflow"),
        ] {
            let src = format!(
                "module m(inout electrical p);\nanalog I(p) <+ sin(\n    {call}); endmodule"
            );
            let ir = compile_typed_vams(&src, &Default::default()).unwrap();
            let err = ir.evaluate(&[bias]).unwrap_err();
            assert_error(&src, &err, "VAMS-EVAL002", name, &[name, detail]);
        }
    }

    #[test]
    fn noise_evaluation_points_to_the_failing_call() {
        for (power, name, detail) in [
            ("sqrt(4) + sqrt(V(p))", "sqrt", "nonnegative"),
            ("V(p)", "white_noise", "nonnegative"),
        ] {
            let src = format!(
                "module m(inout electrical p);\nanalog I(p) <+ white_noise({power}); endmodule"
            );
            let ir = compile_typed_vams(&src, &Default::default()).unwrap();
            ir.evaluate(&[-1.]).unwrap();
            let err = ir.noise_powers(&[-1.], 300.).unwrap_err();
            assert_error(&src, &err, "VAMS-EVAL002", name, &[name, detail]);
        }
    }

    #[test]
    fn driver_defaults_keep_the_non_finite_reason_and_builtin_domain() {
        let src = "module driver(output electrical out);\nparameter real k=3+sqrt(-1);\nendmodule";
        let ast = parse_vams(src).unwrap();
        let TopItem::Module(module) = &ast.items[0] else {
            panic!("expected a driver module")
        };
        let Err(err) = ParameterValues::from_defaults(&module.params) else {
            panic!("accepted a non-finite driver default")
        };
        assert_error(
            src,
            &err,
            "VAMS-ELAB007",
            "sqrt",
            &["parameter 'k'", "non-finite", "sqrt", "nonnegative", "-1"],
        );
    }

    #[test]
    fn nested_constant_errors_keep_the_inner_call_and_enclosing_requirement() {
        for (body, name, detail, context) in [
            (
                "parameter real k = 1 ? 0 : sin();",
                "sin",
                "got 0",
                "parameter 'k'",
            ),
            (
                "parameter real k = cos(ln(0));",
                "ln",
                "positive",
                "parameter 'k'",
            ),
            (
                "parameter real k = pow(-1, 0.5);",
                "pow",
                "integer exponent",
                "parameter 'k'",
            ),
            (
                "analog I(p) <+ absdelay(V(p), 1 + sqrt(-1));",
                "sqrt",
                "nonnegative",
                "absdelay",
            ),
            (
                "analog I(p) <+ ddt(V(p), exp(999));",
                "exp",
                "overflow",
                "ddt",
            ),
            (
                "analog I(p) <+ laplace_nd(V(p), {pow(1)}, {1});",
                "pow",
                "got 1",
                "Laplace",
            ),
        ] {
            let src = format!("module m(inout electrical p);\n  {body}\nendmodule");
            let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
            assert_error(
                &src,
                &errors[0],
                "VAMS-TYPE001",
                name,
                &[name, detail, context],
            );
        }
    }

    #[test]
    fn inactive_domains_and_unseeded_boundary_values_remain_valid() {
        let src = "module m(inout electrical p);
            parameter real k = 1 ? sqrt(0) : ln(-1);
            analog I(p) <+ k + sqrt(0) + pow(-2, 2) + (0 && sqrt(V(p)));
            endmodule";
        let ir = compile_typed_vams(src, &Default::default()).unwrap();
        let result = ir.evaluate(&[-1.]).unwrap();
        assert_eq!(result.branches[0].f, 4.);
        assert_eq!(result.branches[0].df_dv, [0.]);
    }
}
