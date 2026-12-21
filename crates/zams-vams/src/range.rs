//! Parameter domains are the union of the `from` intervals (all values if
//! omitted), minus every excluded interval or scalar.
use crate::typed::constant::{fold_constant, Parameters};
use crate::{Diagnostic, Expr, ParamDecl, ParamRange, Span};
use std::ops::{Bound, RangeBounds};

pub(crate) fn check_defaults(params: &[ParamDecl], typed: bool, errors: &mut Vec<Diagnostic>) {
    let Some(last) = params.iter().rposition(|p| !p.constraints.is_empty()) else {
        return;
    };
    let code = if typed { "VAMS-TYPE001" } else { "VAMS-PAR016" };
    let mut values = Parameters::new();
    for p in &params[..=last] {
        match p.resolve_default(&values, typed) {
            Ok(mut number) => {
                number.given = Some(false);
                if let Err(d) = p.check_constraints(number.value, &values, code, None) {
                    errors.push(d);
                }
                values.insert(p.name.clone(), number);
            }
            Err(d) if !p.constraints.is_empty() => errors.push(d),
            // Unconstrained defaults may be replaced by instance overrides.
            Err(_) => {}
        }
    }
}

impl ParamDecl {
    pub(crate) fn check_constraints(
        &self,
        value: f64,
        params: &Parameters,
        code: &'static str,
        override_span: Option<Span>,
    ) -> Result<(), Diagnostic> {
        let evaluate = |expr: &Expr| {
            fold_constant(expr, params).map(|n| n.value).map_err(|err| {
                err.diagnostic(
                    code,
                    format!(
                        "expected a finite constant range bound for parameter '{}'",
                        self.name
                    ),
                )
            })
        };
        let bound = |b: &Bound<Expr>| -> Result<Bound<f64>, Diagnostic> {
            Ok(match b {
                Bound::Unbounded => Bound::Unbounded,
                Bound::Included(e) => Bound::Included(evaluate(e)?),
                Bound::Excluded(e) => Bound::Excluded(evaluate(e)?),
            })
        };
        let mut first_from = None;
        let mut included = false;
        let mut excluded = None;
        for constraint in &self.constraints {
            let contains = match &constraint.range {
                ParamRange::Value(e) => evaluate(e)? == value,
                ParamRange::Interval { lower, upper } => {
                    let interval = (bound(lower)?, bound(upper)?);
                    if let Some(reason) = invalid_interval(interval) {
                        return Err(Diagnostic::error(
                            code,
                            constraint.span,
                            format!("{reason} in parameter range constraint for '{}'", self.name),
                        ));
                    }
                    interval.contains(&value)
                }
            };
            if constraint.exclude {
                if contains {
                    excluded.get_or_insert(constraint.span);
                }
            } else {
                first_from.get_or_insert(constraint.span);
                included |= contains;
            }
        }
        if let Some(span) = excluded.or(first_from.filter(|_| !included)) {
            let source = if override_span.is_some() {
                "override"
            } else {
                "default"
            };
            let reason = if excluded.is_some() {
                "excluded"
            } else {
                "out of range"
            };
            let ranges = self.render_constraints(|e| evaluate(e).map(|v| v.to_string()))?;
            return Err(Diagnostic::error(
                code,
                override_span.unwrap_or(span),
                format!(
                    "{source} {value} for parameter '{}' is {reason} (parameter range constraint{ranges})",
                    self.name
                ),
            ));
        }
        Ok(())
    }

    pub(crate) fn render_constraints(
        &self,
        render: impl Fn(&Expr) -> Result<String, Diagnostic>,
    ) -> Result<String, Diagnostic> {
        let mut text = String::new();
        for constraint in &self.constraints {
            text.push_str(if constraint.exclude {
                " exclude "
            } else {
                " from "
            });
            match &constraint.range {
                ParamRange::Value(expr) => text.push_str(&render(expr)?),
                ParamRange::Interval { lower, upper } => {
                    text.push(if matches!(lower, Bound::Included(_)) {
                        '['
                    } else {
                        '('
                    });
                    match lower {
                        Bound::Unbounded => text.push_str("-inf"),
                        Bound::Included(e) | Bound::Excluded(e) => text.push_str(&render(e)?),
                    }
                    text.push(':');
                    match upper {
                        Bound::Unbounded => text.push_str("inf"),
                        Bound::Included(e) | Bound::Excluded(e) => text.push_str(&render(e)?),
                    }
                    text.push(if matches!(upper, Bound::Included(_)) {
                        ']'
                    } else {
                        ')'
                    });
                }
            }
        }
        Ok(text)
    }
}

fn invalid_interval((lo, hi): (Bound<f64>, Bound<f64>)) -> Option<String> {
    use Bound::{Excluded, Included};
    let (Included(a) | Excluded(a), Included(b) | Excluded(b)) = (lo, hi) else {
        return None;
    };
    if a > b {
        Some(format!(
            "inverted bounds (lower bound {a} exceeds upper bound {b})"
        ))
    } else if a == b && !matches!((lo, hi), (Included(_), Included(_))) {
        Some(format!(
            "empty interval (both bounds equal {a} with an open endpoint)"
        ))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use crate::{compile_typed_vams, compile_vams, parse_vams, Severity};

    fn check(value: &str, clauses: &str, error: Option<&str>) {
        let src = format!("module m;\n  parameter real gain={value} {clauses};\nendmodule");
        match error {
            None => {
                parse_vams(&src).unwrap();
            }
            Some(keyword) => {
                let errors = parse_vams(&src).unwrap_err();
                assert_eq!(errors.len(), 1, "{src}: {errors:?}");
                let d = &errors[0];
                assert_eq!(d.severity, Severity::Error);
                assert_eq!(d.span.line, 2);
                assert_eq!(&src[d.span.start..d.span.end], keyword, "{src}");
                assert!(
                    d.message.contains("gain") && d.message.contains("default"),
                    "{d}"
                );
                let reason = if keyword == "from" {
                    "out of range"
                } else {
                    "excluded"
                };
                assert!(d.message.contains(reason), "{d}");
            }
        }
    }

    #[test]
    fn open_and_closed_endpoints_are_independent() {
        for (interval, left, right) in [
            ("[0:2]", None, None),
            ("(0:2)", Some("from"), Some("from")),
            ("[0:2)", None, Some("from")),
            ("(0:2]", Some("from"), None),
        ] {
            let clause = format!("from {interval}");
            check("0", &clause, left);
            check("2", &clause, right);
            check("1", &clause, None);
            check("-1", &clause, Some("from"));
            check("3", &clause, Some("from"));
        }
        check("1", "from [1:1]", None);
    }

    #[test]
    fn semi_infinite_bounds_preserve_the_finite_boundary() {
        check("-2k", "from (-inf:0)", None);
        check("0", "from (-inf:0)", Some("from"));
        check("0", "from (-inf:0]", None);
        check("0", "from (0:inf)", Some("from"));
        check("0", "from [0:inf)", None);
        check("2k", "from [1k:+inf)", None);
        check("-1", "from (-inf:inf) exclude [0:inf)", None);
        check("-1", "exclude (-inf:0)", Some("exclude"));
    }

    #[test]
    fn exclusions_remove_only_matching_values_from_the_union() {
        let clauses = "from [0:4] from [6:9] exclude (1:3] exclude 7";
        for value in ["0", "1", "4", "6", "9"] {
            check(value, clauses, None);
        }
        for value in ["2", "3", "7"] {
            check(value, clauses, Some("exclude"));
        }
        check("5", clauses, Some("from"));
        check("0", "exclude [0:1)", Some("exclude"));
        check("1", "exclude [0:1)", None);
        check("2", "exclude (1+1)", Some("exclude"));
        check("2", "exclude [2:2]", Some("exclude"));
    }

    #[test]
    fn malformed_clauses_point_to_the_bad_bound_or_delimiter() {
        for (clause, token, reason) in [
            ("from [3:1]", "from", "inverted"),
            ("from [0:2] exclude (4:3]", "exclude", "inverted"),
            ("from (1:1]", "from", "empty"),
            ("exclude [1:1)", "exclude", "empty"),
            ("from 2", "2", "start an interval"),
            ("from [0,2]", ",", "':'"),
            ("from [0 2]", "2", "':'"),
            ("from [:2]", ":", "expression"),
            ("from [0:]", "]", "expression"),
            ("from [0:2", ";", "end the interval"),
            ("exclude", ";", "expression"),
            ("from (inf:2]", "inf", "lower bound"),
            ("from [0:-inf)", "-inf", "upper bound"),
            ("from [0:unknown]", "unknown", "constant range bound"),
            ("exclude [0:1/0]", "/", "non-finite"),
        ] {
            let src = format!("module m;\n  parameter real gain=1 {clause};\nendmodule");
            let errors = parse_vams(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{src}: {errors:?}");
            let d = &errors[0];
            assert_eq!(d.span.line, 2, "{clause}");
            assert_eq!(&src[d.span.start..d.span.end], token, "{clause}");
            assert!(
                d.message.contains("gain") && d.message.contains(reason),
                "{d}"
            );
        }
    }

    #[test]
    fn grouped_constraints_use_earlier_parameters_and_survive_emission() {
        let src = "module m #(parameter real limit=4, gain=limit/2 from (0:limit] exclude 1,
                     parameter integer n=3 from [1:inf))(inout electrical p);
                     analog I(p) <+ gain*n; endmodule";
        let out = compile_vams(src, &Default::default()).unwrap();
        assert!(out.diagnostics.is_empty(), "{:?}", out.diagnostics);
        let va = out.analog_ir.emit_openvaf_va();
        assert!(va.contains("from (0:limit] exclude 1"), "{va}");
        assert!(va.contains("from [1:inf)"), "{va}");
        parse_vams(&va).unwrap();
        let ir = compile_typed_vams(src, &Default::default()).unwrap();
        assert_eq!(ir.evaluate(&[0.]).unwrap().branches[0].f, 6.);
    }

    #[test]
    fn instance_overrides_recheck_values_and_dependent_bounds() {
        let template = "module child #(parameter real limit=4, gain=2 from [0:limit] exclude 0)
                         (inout electrical p); analog I(p) <+ gain; endmodule
                        module top(inout electrical p); child #(OVERRIDE) u(p); endmodule";
        for (setting, token) in [(".gain(0)", "0"), (".limit(1)", "from")] {
            let src = template.replace("OVERRIDE", setting);
            for errors in [
                compile_vams(&src, &Default::default()).unwrap_err(),
                compile_typed_vams(&src, &Default::default()).unwrap_err(),
            ] {
                let d = &errors[0];
                assert_eq!(&src[d.span.start..d.span.end], token);
                assert!(d.message.contains("gain"), "{d}");
                if token == "0" {
                    assert_eq!(d.span.start, src.rfind('0').unwrap());
                    assert!(d.message.contains("override"));
                }
            }
        }
        let src = template.replace("OVERRIDE", ".limit(1),.gain(1)");
        compile_vams(&src, &Default::default()).unwrap();
        compile_typed_vams(&src, &Default::default()).unwrap();
    }

    #[test]
    fn connectrule_overrides_recheck_the_final_parameter_environment() {
        let src = "connectmodule pad(inout logic d, inout electrical a);
                     parameter real rail=2, vsup=rail from (0:3];
                   endconnectmodule
                   connectrules cr; connect pad #(.rail(4)) (logic,electrical); endconnectrules
                   module digital(inout logic io); endmodule
                   module top; electrical io; digital u(io); endmodule";
        let errors = compile_vams(src, &Default::default()).unwrap_err();
        assert!(
            errors
                .iter()
                .any(|d| d.message.contains("vsup") && d.message.contains("out of range")),
            "{errors:?}"
        );
        let repaired = src.replace(".rail(4)", ".rail(4), .vsup(3)");
        compile_vams(&repaired, &Default::default()).unwrap();
    }
}
