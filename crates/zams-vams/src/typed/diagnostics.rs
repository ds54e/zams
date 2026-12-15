//! Built-in call diagnostics shared by constant folding, emission and typed evaluation.
use super::Unary;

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

    #[test]
    fn builtin_arity_reports_expected_and_actual_at_the_callee() {
        for (call, expected, got) in [
            ("$vt(1)", "no arguments", 1),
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
            ("idt(1, 2)", "one argument", 2),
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
        assert!(ir
            .emit_openvaf_va()
            .contains("slew(V(a), 1, (top_u_n / 2))"));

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
            assert!(va.contains(&format!("V(p) <+ {call};")), "{va}");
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
