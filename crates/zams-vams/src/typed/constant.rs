//! Numeric kinds and finite parameter expressions shared by elaboration and lowering.
use super::diagnostics::{arity, power_domain_error};
use super::{Binary, Expr, NumericKind, Span, Unary, UnaryOp};
use crate::{Diagnostic, ParamDecl};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub(crate) struct Number {
    pub value: f64,
    pub kind: NumericKind,
    // Bound at each declaration, independently of the expression's value.
    // Public model parameters leave this to the simulator.
    pub given: Option<bool>,
}

pub(crate) type Parameters = BTreeMap<String, Number>;

impl Number {
    pub(crate) fn new(value: f64, kind: NumericKind) -> Self {
        Self {
            value,
            kind,
            given: None,
        }
    }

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
        Self::new(value, NumericKind::Real)
    }
}

impl NumericKind {
    pub(crate) fn promote(self, other: Self) -> Self {
        if self == Self::Real || other == Self::Real {
            Self::Real
        } else {
            Self::Integer
        }
    }

    // Only these math functions preserve the promoted argument type.
    pub(crate) fn math_result(self, name: &str) -> Self {
        match name {
            "abs" | "min" | "max" => self,
            _ => Self::Real,
        }
    }

    pub(crate) fn unary(self, op: UnaryOp) -> Result<Self, &'static str> {
        match op {
            UnaryOp::BitNot if self != Self::Integer => {
                Err("bitwise '~' requires an integer operand")
            }
            UnaryOp::Not | UnaryOp::BitNot => Ok(Self::Integer),
            UnaryOp::Pos | UnaryOp::Neg => Ok(self),
        }
    }

    pub(crate) fn binary(self, op: Binary, other: Self) -> Result<Self, &'static str> {
        use Binary::*;
        let promoted = self.promote(other);
        match op {
            Add | Sub | Mul | Div | Pow => Ok(promoted),
            Shl | Shr | Ashl | Ashr if promoted == Self::Real => {
                Err("shift requires integer operands")
            }
            BitAnd | BitOr | BitXor | BitXnor if promoted == Self::Real => {
                Err("bitwise operator requires integer operands")
            }
            Mod if promoted == Self::Real => Err("modulo requires integer operands"),
            _ => Ok(Self::Integer),
        }
    }
}

impl Binary {
    pub(crate) fn domain_error(self, rhs: f64) -> Option<&'static str> {
        match self {
            Self::Div if rhs == 0. => Some("division by zero"),
            Self::Mod if rhs == 0. => Some("modulo by zero"),
            Self::Shl | Self::Shr | Self::Ashl | Self::Ashr if rhs < 0. => {
                Some("negative shift count")
            }
            _ => None,
        }
    }
}

// Integer and real scalars promote to a common numeric kind. A string or
// array cannot be converted to that kind, even in an unselected arm.
pub(crate) fn check_ternary(yes: &Expr, no: &Expr) -> Result<(), String> {
    fn kind(expr: &Expr) -> &'static str {
        match expr {
            Expr::StringLit(..) => "string",
            Expr::Array(..) => "array",
            Expr::Ternary { then_expr, .. } => kind(then_expr),
            _ => "numeric",
        }
    }
    let (yes, no) = (kind(yes), kind(no));
    if yes != no {
        return Err(format!("mismatched ternary branch types ({yes} and {no})"));
    }
    Ok(())
}

// The same discrete operations run in parameter folding and both evaluator paths.
#[derive(Clone, Copy, Debug)]
pub(super) enum IntegerOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
}

impl IntegerOp {
    pub(super) fn for_binary(op: Binary, kind: NumericKind) -> Option<Self> {
        match (op, kind) {
            (Binary::Add, NumericKind::Integer) => Some(Self::Add),
            (Binary::Sub, NumericKind::Integer) => Some(Self::Sub),
            (Binary::Mul, NumericKind::Integer) => Some(Self::Mul),
            (Binary::Div, NumericKind::Integer) => Some(Self::Div),
            (Binary::Pow, NumericKind::Integer) => Some(Self::Pow),
            _ => None,
        }
    }

    pub(super) fn value(self, a: f64, b: f64) -> f64 {
        use super::eval::word;
        let (Some(x), Some(y)) = (word(a), word(b)) else {
            return f64::NAN;
        };
        f64::from(match self {
            Self::Add => x.wrapping_add(y),
            Self::Sub => x.wrapping_sub(y),
            Self::Mul => x.wrapping_mul(y),
            Self::Div if y == 0 => return f64::NAN,
            Self::Div => x.wrapping_div(y),
            // Preserve a signed zero for odd positive powers before real promotion.
            Self::Pow if a == 0. && y > 0 && y & 1 != 0 => return a,
            // Only ±1 have nonzero integral reciprocals. Keep 0 ** -n a domain error.
            Self::Pow if y < 0 && x == 0 => return f64::NAN,
            Self::Pow if y < 0 && x != 1 && x != -1 => 0,
            // Binary exponentiation wraps every product, even above 2^53.
            Self::Pow => x.wrapping_pow(y.unsigned_abs()),
        })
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
        // A directly signed literal must fit the declared type even though
        // negation within an integer expression is a wrapping operation.
        if self.ty.as_deref() == Some("integer") {
            if let Expr::Unary {
                op: UnaryOp::Neg,
                expr,
                ..
            } = &self.default
            {
                if let Expr::Number(value, literal) = expr.as_ref() {
                    return Number::new(-value, literal.kind).declared(
                        self.ty.as_deref(),
                        &self.name,
                        self.default.span(),
                    );
                }
            }
        }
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
            let mut number = p.resolve_default(&values, false)?;
            number.given = Some(false);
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
            Unary::Round {
                bias_dependent: false,
            }
            .value(value)
        } else {
            value
        };
        if !value.is_finite() {
            return Err(Diagnostic::error(
                "VAMS-ELAB007",
                span,
                format!("assignment to '{name}' is out of range"),
            ));
        }
        let mut result = self.clone();
        result.0.insert(name.to_owned(), Number::new(value, kind));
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
        Expr::Number(value, literal) => Number::new(*value, literal.kind),
        Expr::Ident(name, _) => (*params
            .get(name)
            .ok_or_else(|| invalid("unresolved parameter".into()))?)
        .into(),
        Expr::Unary { op, expr, .. } => {
            let n = eval(expr)?;
            let kind = n.kind.unary(*op).map_err(|msg| invalid(msg.into()))?;
            let value = match op {
                UnaryOp::Pos => n.value,
                UnaryOp::Neg if kind == NumericKind::Integer => Unary::IntegerNeg.value(n.value),
                UnaryOp::Neg => -n.value,
                UnaryOp::Not => f64::from(n.value == 0.),
                UnaryOp::BitNot => Unary::BitNot.value(n.value),
            };
            Number::new(value, kind)
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            let a = eval(lhs)?;
            let skip =
                (*op == Binary::And && a.value == 0.) || (*op == Binary::Or && a.value != 0.);
            let b = fold(rhs, params, active && !skip)?;
            if active {
                if let Some(detail) = op.domain_error(b.value) {
                    return Err(invalid(format!("non-finite result — {detail}")));
                }
            }
            let kind = a
                .kind
                .binary(*op, b.kind)
                .map_err(|msg| invalid(msg.into()))?;
            let value = match IntegerOp::for_binary(*op, kind) {
                Some(integer) => integer.value(a.value, b.value),
                None => op.value(a.value, b.value),
            };
            Number::new(value, kind)
        }
        Expr::Call { name, args, .. } if name == "$param_given" => {
            let [Expr::Ident(id, _)] = args.as_slice() else {
                return Err(invalid("$param_given requires a parameter name".into()));
            };
            let given = params
                .get(id)
                .and_then(|n| (*n).into().given)
                .ok_or_else(|| invalid(format!("$param_given({id}) is not constant")))?;
            Number::new(f64::from(given), NumericKind::Integer)
        }
        Expr::Call { name, args, .. } => {
            let non_finite = |detail: String| invalid(format!("non-finite result — {detail}"));
            if name == "$vt" {
                let [temperature] = args.as_slice() else {
                    return Err(invalid("$vt without a temperature is not constant".into()));
                };
                (eval(temperature)?.value * super::eval::K_OVER_Q).into()
            } else if let Some(op) = super::BinaryMath::named(name) {
                let [a, b] = args.as_slice() else {
                    return Err(invalid(arity(name, "two arguments", args.len())));
                };
                let (a, b) = (eval(a)?, eval(b)?);
                Number::new(
                    op.value(a.value, b.value),
                    a.kind.promote(b.kind).math_result(name),
                )
            } else if name == "pow" {
                let [a, b] = args.as_slice() else {
                    return Err(invalid(arity(name, "two arguments", args.len())));
                };
                let (base, exponent) = (eval(a)?.value, eval(b)?.value);
                let value = base.powf(exponent);
                if active && !value.is_finite() {
                    return Err(non_finite(power_domain_error(base, exponent)));
                }
                value.into()
            } else {
                let op = Unary::math(name)
                    .ok_or_else(|| invalid("unsupported function in constant expression".into()))?;
                let [a] = args.as_slice() else {
                    return Err(invalid(arity(name, "one argument", args.len())));
                };
                let arg = eval(a)?;
                let kind = arg.kind.math_result(name);
                let value = op.for_kind(kind).value(arg.value);
                if active && !value.is_finite() {
                    return Err(non_finite(op.domain_error(arg.value, value)));
                }
                Number::new(value, kind)
            }
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => {
            check_ternary(then_expr, else_expr).map_err(invalid)?;
            let select = eval(cond)?.value != 0.;
            let yes = fold(then_expr, params, active && select)?;
            let no = fold(else_expr, params, active && !select)?;
            Number::new(
                if select { yes.value } else { no.value },
                yes.kind.promote(no.kind),
            )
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
    use super::IntegerOp;
    use crate::{compile_typed_vams, compile_vams};

    #[test]
    fn integer_math_preserves_kind_in_defaults_and_contributions() {
        for (expr, expected) in [
            ("max(n,2)/2", 2.),
            ("min(n,7)/2", 2.),
            ("abs(-n)/2", 2.),
            ("min(-n,7)/2", -2.),
            ("max(n,2)%2", 1.),
            ("min(abs(-n),7)%2", 1.),
            ("abs(-2147483648)", f64::from(i32::MIN)),
            ("max(n,2.0)/2", 2.5),
            ("min(7.0,n)/2", 2.5),
            ("abs(-5.0)/2", 2.5),
            ("hypot(3,4)/2", 2.5),
            ("pow(n,1)/2", 2.5),
        ] {
            let src = format!(
                "module m(inout electrical p);
                 parameter integer n=5;
                 parameter real k={expr};
                 analog I(p) <+ k + ({expr}) * V(p); endmodule"
            );
            let flat = compile_vams(&src, &Default::default()).unwrap().analog_ir;
            assert_eq!(flat.params["k"], expected, "{expr}");
            let ir = compile_typed_vams(&src, &Default::default()).unwrap();
            let row = &ir.evaluate(&[2.]).unwrap().branches[0];
            assert_eq!(row.f, 3. * expected, "{expr}");
            assert_eq!(row.df_dv, [expected], "{expr}");
        }
    }

    #[test]
    fn integer_math_uses_the_declared_type_of_a_runtime_variable() {
        let src = "module m(inout electrical p);
            integer n;
            analog begin
                n = V(p);
                I(p) <+ max(abs(n),2)/2;
                I(p) <+ min(n,7)%2;
                I(p) <+ max(abs(n),2.0)/2;
            end endmodule";
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let va = compile_vams(src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(
            va.contains("m_$idiv0(max(") && va.contains("m_$imod0(min("),
            "{va}"
        );
        let ir = compile_typed_vams(src, &opts).unwrap();
        let rows = ir.evaluate(&[-5.]).unwrap().branches;
        assert_eq!([rows[0].f, rows[1].f, rows[2].f], [2., -1., 2.5]);
        let invalid = src.replace("min(n,7)%2", "min(n,7.0)%2");
        let errors = compile_typed_vams(&invalid, &opts).unwrap_err();
        assert!(errors[0]
            .message
            .contains("modulo requires integer operands"));
    }

    #[test]
    fn integer_powers_and_division_use_signed_words_before_promotion() {
        // Positive exponent references use Python pow(base, exponent, 2**32)
        // interpreted as signed words. Negative powers truncate toward zero.
        for (expr, expected) in [
            ("(3**40) & 1", 1.),
            ("3**40", 689956897.),
            ("(-3)**41", -2069870691.),
            ("123456789**987654321", -592730539.),
            ("(2**40)/2", 0.),
            ("(2**31)/2", -1073741824.),
            ("(2**31)/(-1)", -2147483648.),
            ("(-1)**(-2147483648)", 1.),
            ("(-1)**(-3)", -1.),
            ("(-2)**(-3)", 0.),
            ("0**0", 1.),
            ("2.0**40", 1099511627776.),
        ] {
            let src = format!(
                "module m(inout electrical p);
                localparam k = {expr};
                analog I(p) <+ {expr}; endmodule"
            );
            let flat = compile_vams(&src, &Default::default()).unwrap().analog_ir;
            assert_eq!(flat.params["k"].to_bits(), f64::to_bits(expected), "{expr}");
            let ir = compile_typed_vams(&src, &Default::default()).unwrap();
            let row = &ir.evaluate(&[0.]).unwrap().branches[0];
            assert_eq!(row.f.to_bits(), expected.to_bits(), "{expr}");
            assert_eq!(row.df_dv, [0.]);
        }
        let modulus = 4294967296.;
        assert_eq!(IntegerOp::Div.value(modulus + 7., modulus - 2.), -3.);
        assert!(IntegerOp::Div.value(1., modulus).is_nan());
        assert!(IntegerOp::Pow.value(0., -1.).is_nan());
    }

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
