//! Numeric kinds and finite parameter expressions shared by elaboration and lowering.
use super::{Binary, Expr, NumericKind, Span, Unary, UnaryOp};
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
) -> Result<Number, Span> {
    fold(expr, params, true)
}

// Check syntax and infer kinds on both paths, but only check the active numeric domain.
fn fold<T: Copy + Into<Number>>(
    expr: &Expr,
    params: &BTreeMap<String, T>,
    active: bool,
) -> Result<Number, Span> {
    let eval = |e: &Expr| fold(e, params, active);
    let span = expr.span();
    let result = match expr {
        Expr::Number(value, literal) => Number {
            value: *value,
            kind: literal.kind,
        },
        Expr::Ident(name, _) => (*params.get(name).ok_or(span)?).into(),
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
        Expr::Call { name, args, .. } => match args.as_slice() {
            [a, b] if name == "pow" => eval(a)?.value.powf(eval(b)?.value).into(),
            [a] => Unary::math(name).ok_or(span)?.value(eval(a)?.value).into(),
            _ => return Err(span),
        },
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
        _ => return Err(span),
    };
    if active && !result.value.is_finite() {
        Err(span)
    } else {
        Ok(result)
    }
}
