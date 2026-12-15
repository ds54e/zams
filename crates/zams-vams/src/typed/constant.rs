//! Numeric kinds and finite parameter expressions shared by elaboration and lowering.
use super::diagnostics::{arity, power_domain_error};
use super::{Binary, Expr, NumericKind, Span, Unary, UnaryOp};
use crate::{Diagnostic, ParamDecl};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub(crate) struct Number {
    pub value: f64,
    pub kind: NumericKind,
}

pub(crate) type Parameters = BTreeMap<String, Number>;

impl Number {
    pub(crate) fn declared(
        mut self,
        ty: Option<&str>,
        name: &str,
        span: Span,
    ) -> Result<Self, crate::Diagnostic> {
        self.kind = match ty {
            Some("integer") => {
                if self.value.fract() != 0.
                    || !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&self.value)
                {
                    return Err(crate::Diagnostic::error(
                        "VAMS-ELAB007",
                        span,
                        format!(
                            "integer parameter '{name}' requires an exact 32-bit integer, got {}",
                            self.value
                        ),
                    ));
                }
                NumericKind::Integer
            }
            Some("real") => NumericKind::Real,
            _ => self.kind,
        };
        Ok(self)
    }
}

impl From<f64> for Number {
    fn from(value: f64) -> Self {
        Self {
            value,
            kind: NumericKind::Real,
        }
    }
}

impl NumericKind {
    pub(super) fn promote(self, other: Self) -> Self {
        if self == Self::Real || other == Self::Real {
            Self::Real
        } else {
            Self::Integer
        }
    }

    pub(super) fn binary(self, op: Binary, other: Self) -> Self {
        match op {
            Binary::Add | Binary::Sub | Binary::Mul | Binary::Div | Binary::Pow => {
                self.promote(other)
            }
            _ => Self::Integer,
        }
    }
}

// Keep division by zero non-finite for the caller's source-located domain check.
pub(super) fn integer_div(a: f64, b: f64) -> f64 {
    let quotient = (a / b).trunc();
    // An integer quotient of zero has no sign when promoted back to real.
    if quotient == 0. {
        0.
    } else {
        quotient
    }
}

pub(super) fn integer_pow(base: f64, exponent: f64) -> f64 {
    // Only ±1 have nonzero integral reciprocals. Leave 0 ** -n
    // non-finite for the same active-domain check as integer division.
    if exponent < 0. && base.abs() > 1. {
        0.
    } else {
        base.powf(exponent)
    }
}

pub(crate) fn fold_constant<T: Copy + Into<Number>>(
    expr: &Expr,
    params: &BTreeMap<String, T>,
) -> Result<Number, FoldError> {
    fold(expr, params, true)
}

pub(crate) struct FoldError {
    span: Span,
    reason: String,
}

impl FoldError {
    pub(crate) fn diagnostic(
        self,
        code: &'static str,
        requirement: impl std::fmt::Display,
    ) -> Diagnostic {
        Diagnostic::error(code, self.span, format!("{requirement} ({})", self.reason))
    }
}

impl ParamDecl {
    pub(crate) fn resolve_default(
        &self,
        params: &Parameters,
        typed: bool,
    ) -> Result<Number, Diagnostic> {
        let number = fold_constant(&self.default, params).map_err(|err| {
            let integer = self.ty.as_deref() == Some("integer");
            let code = if typed && !integer {
                "VAMS-TYPE001"
            } else {
                "VAMS-ELAB007"
            };
            let requirement = if integer {
                format!(
                    "integer parameter '{}' requires an exact 32-bit integer",
                    self.name
                )
            } else {
                format!("cannot resolve default for parameter '{}'", self.name)
            };
            err.diagnostic(code, requirement)
        })?;
        number.declared(self.ty.as_deref(), &self.name, self.default.span())
    }
}

// An override replaces the value, but the declaration must still be a
// well-formed parameter expression in the declaring module's scope.
pub(crate) fn check_constant(expr: &Expr, params: &Parameters) -> Result<(), FoldError> {
    fold(expr, params, false).map(|_| ())
}

/// Numeric environment for an event-driven module. Preserve the declared or
/// inferred kind through subsequent parameter and event expressions.
#[derive(Clone)]
pub struct ParameterValues(pub(crate) Parameters);

impl ParameterValues {
    pub fn from_defaults(params: &[ParamDecl]) -> Result<Self, Diagnostic> {
        let mut values = Parameters::new();
        for p in params {
            if values.contains_key(&p.name) {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    p.span,
                    format!("duplicate parameter declaration '{}'", p.name),
                ));
            }
            let number = p.resolve_default(&values, false)?;
            p.check_constraints(number.value, &values, "VAMS-ELAB007", None)?;
            values.insert(p.name.clone(), number);
        }
        Ok(Self(values))
    }

    pub fn evaluate(&self, expr: &Expr) -> Result<f64, Diagnostic> {
        fold_constant(expr, &self.0)
            .map(|n| n.value)
            .map_err(|err| err.diagnostic("VAMS-ELAB007", "expected a finite constant expression"))
    }

    /// Bind a scalar state variable after assignment conversion.
    pub fn with_variable(
        &self,
        name: &str,
        value: f64,
        kind: NumericKind,
        span: Span,
    ) -> Result<Self, Diagnostic> {
        if self.0.contains_key(name) {
            return Err(Diagnostic::error(
                "VAMS-ELAB007",
                span,
                format!("variable '{name}' conflicts with a parameter"),
            ));
        }
        let value = if kind == NumericKind::Integer {
            value.round()
        } else {
            value
        };
        if !value.is_finite()
            || (kind == NumericKind::Integer
                && !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&value))
        {
            return Err(Diagnostic::error(
                "VAMS-ELAB007",
                span,
                format!("assignment to '{name}' is out of range"),
            ));
        }
        let mut result = self.clone();
        result.0.insert(name.to_owned(), Number { value, kind });
        Ok(result)
    }
}

// Check syntax and infer kinds on both paths, but only check the active numeric domain.
fn fold<T: Copy + Into<Number>>(
    expr: &Expr,
    params: &BTreeMap<String, T>,
    active: bool,
) -> Result<Number, FoldError> {
    let eval = |e: &Expr| fold(e, params, active);
    let span = expr.span();
    let invalid = |reason| FoldError { span, reason };
    let result = match expr {
        Expr::Number(value, literal) => Number {
            value: *value,
            kind: literal.kind,
        },
        Expr::Ident(name, _) => (*params
            .get(name)
            .ok_or_else(|| invalid("unresolved parameter".into()))?)
        .into(),
        Expr::Unary { op, expr, .. } => {
            let n = eval(expr)?;
            match op {
                UnaryOp::Pos => n,
                UnaryOp::Neg => Number {
                    value: -n.value,
                    ..n
                },
                UnaryOp::Not => Number {
                    value: f64::from(n.value == 0.),
                    kind: NumericKind::Integer,
                },
            }
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            let a = eval(lhs)?;
            let skip =
                (*op == Binary::And && a.value == 0.) || (*op == Binary::Or && a.value != 0.);
            let b = fold(rhs, params, active && !skip)?;
            let kind = a.kind.binary(*op, b.kind);
            let value = match (op, kind) {
                (Binary::Div, NumericKind::Integer) => integer_div(a.value, b.value),
                (Binary::Pow, NumericKind::Integer) => integer_pow(a.value, b.value),
                _ => op.value(a.value, b.value),
            };
            Number { value, kind }
        }
        Expr::Call { name, args, .. } => {
            let non_finite = |detail: String| invalid(format!("non-finite result — {detail}"));
            let value = if name == "pow" {
                let [a, b] = args.as_slice() else {
                    return Err(invalid(arity(name, "two arguments", args.len())));
                };
                let (base, exponent) = (eval(a)?.value, eval(b)?.value);
                let value = base.powf(exponent);
                if active && !value.is_finite() {
                    return Err(non_finite(power_domain_error(base, exponent)));
                }
                value
            } else {
                let op = Unary::math(name)
                    .ok_or_else(|| invalid("unsupported function in constant expression".into()))?;
                let [a] = args.as_slice() else {
                    return Err(invalid(arity(name, "one argument", args.len())));
                };
                let x = eval(a)?.value;
                let value = op.value(x);
                if active && !value.is_finite() {
                    return Err(non_finite(op.domain_error(x, value)));
                }
                value
            };
            value.into()
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => {
            let select = eval(cond)?.value != 0.;
            let yes = fold(then_expr, params, active && select)?;
            let no = fold(else_expr, params, active && !select)?;
            Number {
                value: if select { yes.value } else { no.value },
                kind: yes.kind.promote(no.kind),
            }
        }
        Expr::Branch(_) => return Err(invalid("branch access in constant expression".into())),
        _ => return Err(invalid("expected a numeric scalar".into())),
    };
    if active && !result.value.is_finite() {
        Err(invalid("non-finite result".into()))
    } else {
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use crate::{compile_typed_vams, compile_vams};

    #[test]
    fn overridden_defaults_still_resolve_names_but_skip_numeric_domains() {
        let src = "module child #(parameter real k=1 ? 2 : missing)(inout electrical p);
                analog I(p) <+ k;
            endmodule
            module top(inout electrical a);
                parameter integer missing=7;
                child #(.k(missing/2)) u(a);
            endmodule";
        for errors in [
            compile_vams(src, &Default::default()).unwrap_err(),
            compile_typed_vams(src, &Default::default()).unwrap_err(),
        ] {
            assert_eq!(errors[0].span.start, src.find("missing").unwrap());
            assert!(errors[0].message.contains("parameter 'k'"));
        }
        let src = src.replace("1 ? 2 : missing", "sqrt(-1)");
        let out = compile_vams(&src, &Default::default()).unwrap();
        assert_eq!(out.analog_ir.params["top_u_k"], 3.);
        let typed = compile_typed_vams(&src, &Default::default()).unwrap();
        assert_eq!(typed.evaluate(&[0.]).unwrap().branches[0].f, 3.);
    }
}
