//! A voltage-controlled current switch needs crossing events unless its arms
//! meet. For a simple voltage threshold, propagate known values at the switch
//! through the two arm expressions. Unproved joins require an explicit event.
use super::{Binary, Op, TypedAnalogIr, Unary};
use crate::{Diagnostic, Span};

#[derive(Clone, Copy, Default)]
struct Signal {
    varying: bool,
    jump: Option<Span>,
}

// Track the coefficient of a temperature-dependent product symbolically.
// Substituting the largest possible temperature would overflow even for
// ordinary gains like 2 * $temperature. Only a zero factor makes it exact.
#[derive(Clone, Copy)]
enum BoundaryValue {
    Exact(f64),
    Thermal(f64),
}

impl BoundaryValue {
    fn exact(self) -> Option<f64> {
        match self {
            Self::Exact(x) => Some(x),
            Self::Thermal(_) => None,
        }
    }

    fn coefficient(self) -> f64 {
        match self {
            Self::Exact(x) | Self::Thermal(x) => x,
        }
    }

    fn product(self, other: Self) -> Self {
        match (self, other) {
            (Self::Exact(x), Self::Exact(y)) => Self::Exact(x * y),
            (Self::Exact(0.), _) | (_, Self::Exact(0.)) => Self::Exact(0.),
            _ => Self::Thermal(self.coefficient() * other.coefficient()),
        }
    }
}

impl TypedAnalogIr {
    pub(crate) fn validate_current_continuity(&self) -> Result<(), Diagnostic> {
        if !self.capabilities().contains(super::Capabilities::PIECEWISE) {
            return Ok(());
        }
        let constants = self.constant_values();
        let mut signals = vec![Signal::default(); self.ops.len()];
        let mut boundary_values = vec![None; self.ops.len()];
        boundary_values[0] = Some(BoundaryValue::Exact(0.));
        for (i, &(op, span)) in self.ops.iter().enumerate() {
            let signal = match op {
                Op::State(_) | Op::Delayed(_) | Op::Laplace(_) => Signal {
                    varying: true,
                    jump: None,
                },
                Op::Voltage(p, n) => Signal {
                    varying: p != n,
                    jump: None,
                },
                Op::Select { cond, yes, no } if constants[cond].is_some() => {
                    signals[if constants[cond] == Some(0.) { no } else { yes }]
                }
                Op::Select { cond, yes, no } => Signal {
                    varying: signals[cond].varying || signals[yes].varying || signals[no].varying,
                    jump: signals[yes].jump.or(signals[no].jump).or_else(|| {
                        (signals[cond].varying
                            && yes != no
                            && !self.arms_meet(
                                cond,
                                yes,
                                no,
                                &constants,
                                &signals,
                                &mut boundary_values,
                            ))
                        .then_some(span)
                    }),
                },
                Op::Binary(op, a, b) => {
                    let varying = signals[a].varying || signals[b].varying;
                    let boolean = op.is_predicate() || matches!(op, Binary::And | Binary::Or);
                    Signal {
                        varying,
                        jump: signals[a]
                            .jump
                            .or(signals[b].jump)
                            .or((varying && boolean).then_some(span)),
                    }
                }
                Op::Unary(Unary::Not, a) if signals[a].varying => Signal {
                    varying: true,
                    jump: Some(span),
                },
                Op::IntegerDiv(a, b) | Op::IntegerPow(a, b) | Op::PowSlope(_, a, b) => Signal {
                    varying: signals[a].varying || signals[b].varying,
                    jump: signals[a].jump.or(signals[b].jump),
                },
                Op::Unary(_, a) | Op::LimExp { arg: a, .. } => signals[a],
                Op::Constant(_) | Op::Temperature | Op::ThermalVoltage | Op::Guard { .. } => {
                    Signal::default()
                }
            };
            signals[i] = signal;
        }
        let check = |slot: usize, subject: &str| {
            if let Some(span) = signals[slot].jump {
                return Err(Diagnostic::error(
                    "VAMS-TYPE004",
                    span,
                    format!("voltage-dependent {subject} requires continuous branches at the switching threshold"),
                ));
            }
            Ok(())
        };
        for site in &self.laplace_sites {
            check(site.input, "Laplace input")?;
        }
        for site in &self.delay_taps {
            check(site.launch, "absdelay input")?;
        }
        for eq in &self.integrators {
            check(eq.residual, "idt input")?;
        }
        for row in &self.contributions {
            if row.kind == crate::AccessKind::Current {
                check(row.f, "conditional current")?;
                if let Some(q) = row.q {
                    check(q, "ddt input")?;
                }
            }
        }
        Ok(())
    }

    fn arms_meet(
        &self,
        cond: usize,
        yes: usize,
        no: usize,
        constants: &[Option<f64>],
        signals: &[Signal],
        values: &mut [Option<BoundaryValue>],
    ) -> bool {
        let (voltage, threshold) = match self.ops[cond].0 {
            Op::Voltage(..) => (cond, 0.),
            Op::Binary(op, a, b) if op.is_predicate() => match (constants[a], constants[b]) {
                (_, Some(t)) if matches!(self.ops[a].0, Op::Voltage(..)) => (a, t),
                (Some(t), _) if matches!(self.ops[b].0, Op::Voltage(..)) => (b, t),
                _ => return false,
            },
            _ => return false,
        };
        let Op::Voltage(p, n) = self.ops[voltage].0 else {
            unreachable!()
        };
        // Lowering emits both arms after cond. Their only shared external
        // operand is register zero (the implicit missing contribution).
        for i in cond + 1..=yes.max(no) {
            let op = self.ops[i].0;
            let exact = |i: usize| values[i].and_then(BoundaryValue::exact);
            let value = match op {
                Op::Constant(v) => Some(BoundaryValue::Exact(v)),
                Op::Temperature => Some(BoundaryValue::Thermal(1.)),
                Op::LimExp { arg, .. } => {
                    exact(arg).map(|v| BoundaryValue::Exact(super::eval::fixed_limexp(v).0))
                }
                Op::ThermalVoltage => Some(BoundaryValue::Thermal(super::eval::K_OVER_Q)),
                Op::Voltage(a, b) if (a, b) == (p, n) => Some(BoundaryValue::Exact(threshold)),
                Op::Voltage(a, b) if (b, a) == (p, n) => Some(BoundaryValue::Exact(-threshold)),
                Op::Unary(op, a) => exact(a).map(|v| BoundaryValue::Exact(op.value(v))),
                Op::Binary(Binary::Mul, a, b) => {
                    values[a].zip(values[b]).map(|(x, y)| x.product(y))
                }
                // pow(0, 0) is defined as one, but a varying exponent can
                // approach zero along a path with a different limit.
                Op::Binary(Binary::Pow, a, b) | Op::PowSlope(super::PowPartial::Base, a, b)
                    if exact(a) == Some(0.) && exact(b) == Some(0.) && signals[b].varying =>
                {
                    None
                }
                Op::PowSlope(partial, a, b) => exact(a)
                    .zip(exact(b))
                    .map(|(a, b)| BoundaryValue::Exact(partial.value(a, b))),
                Op::IntegerDiv(a, b) => exact(a)
                    .zip(exact(b))
                    .map(|(a, b)| BoundaryValue::Exact(super::integer_div(a, b))),
                Op::IntegerPow(a, b) => exact(a)
                    .zip(exact(b))
                    .map(|(a, b)| BoundaryValue::Exact(super::integer_pow(a, b))),
                Op::Binary(op, a, b) => exact(a)
                    .zip(exact(b))
                    .map(|(a, b)| BoundaryValue::Exact(op.value(a, b))),
                Op::Select { cond, yes, no } => match exact(cond) {
                    Some(v) => values[if v != 0. { yes } else { no }],
                    None if exact(yes).is_some() && exact(yes) == exact(no) => values[yes],
                    None => None,
                },
                _ => None,
            };
            values[i] = value.filter(|v| v.coefficient().is_finite());
        }
        let yes_value = values[yes].and_then(BoundaryValue::exact);
        let meet = yes_value.is_some() && yes_value == values[no].and_then(BoundaryValue::exact);
        // Clear only the scratch registers this proof populated.
        if let Some(written) = values.get_mut(cond + 1..=yes.max(no)) {
            written.fill(None);
        }
        meet
    }
}

impl Binary {
    fn is_predicate(self) -> bool {
        matches!(
            self,
            Self::Lt | Self::Le | Self::Gt | Self::Ge | Self::Eq | Self::Ne
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn logical_operators_do_not_establish_comparison_thresholds() {
        for op in [Binary::And, Binary::Or] {
            let mut ir = TypedAnalogIr::default();
            let mut emit = |op| ir.emit(op, Span::default());
            let v = emit(Op::Voltage(Some(0), None));
            let one = emit(Op::Constant(1.));
            let cond = emit(Op::Binary(op, v, one));
            let yes = emit(Op::Voltage(Some(0), None));
            let no = emit(Op::Constant(1.));
            let signals = vec![Signal::default(); ir.ops.len()];
            let mut values = vec![None; ir.ops.len()];
            assert!(!ir.arms_meet(cond, yes, no, &ir.constant_values(), &signals, &mut values));
        }
    }

    #[test]
    fn a_select_cannot_reuse_another_thresholds_boundary_values() {
        let mut ir = TypedAnalogIr::default();
        let mut emit = |op| ir.emit(op, Span::default());
        let a = emit(Op::Voltage(Some(0), None));
        let shared = emit(Op::Voltage(Some(0), None));
        let b = emit(Op::Voltage(Some(1), None));
        let signals = vec![Signal::default(); ir.ops.len()];
        let mut values = vec![None; ir.ops.len()];
        values[0] = Some(BoundaryValue::Exact(0.));
        // At a=0, the shared read of a meets zero. At b=0 it is unconstrained.
        let constants = ir.constant_values();
        assert!(ir.arms_meet(a, shared, 0, &constants, &signals, &mut values));
        assert!(!ir.arms_meet(b, shared, 0, &constants, &signals, &mut values));
    }
}
