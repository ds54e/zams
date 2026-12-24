//! Forward-mode evaluation with one primal and eight consecutive Jacobian columns.
use super::{
    Binary, EvalScratch, Evaluation, Limiter, Op, PowPartial, TypedAnalogIr, Vm, K_OVER_Q,
};
use std::array;

const LANES: usize = 8;

#[derive(Clone, Copy, Default)]
pub(super) struct Chunk {
    value: f64,
    tangent: [f64; LANES],
}

impl From<f64> for Chunk {
    fn from(value: f64) -> Self {
        Self {
            value,
            tangent: [0.; LANES],
        }
    }
}

impl Chunk {
    fn chain(self, value: f64, slope: f64) -> Self {
        Self {
            value,
            // As in Dual::chain, a zero seed at a vertical tangent gives +0.
            tangent: self.tangent.map(|d| if d == 0. { 0. } else { slope * d }),
        }
    }

    fn binary(self, op: Binary, rhs: Self) -> Self {
        let (a, b) = (self.value, rhs.value);
        let (da, db) = (self.tangent, rhs.tangent);
        // Keep both terms and the scalar operation order even for unseeded
        // lanes. In particular, replacing a zero product by +0 loses its sign.
        let (value, tangent) = match op {
            Binary::Add => (a + b, array::from_fn(|i| da[i] + db[i])),
            Binary::Sub => (a - b, array::from_fn(|i| da[i] - db[i])),
            Binary::Mul => (a * b, array::from_fn(|i| da[i] * b + a * db[i])),
            Binary::Div => {
                let y = a / b;
                (y, array::from_fn(|i| (da[i] - y * db[i]) / b))
            }
            Binary::Pow => {
                let y = a.powf(b);
                let base_slope = b * a.powf(b - 1.);
                let exponent_slope = y * a.ln();
                let tangent = array::from_fn(|i| {
                    let base = if da[i] == 0. || b == 0. {
                        0.
                    } else {
                        base_slope * da[i]
                    };
                    let exponent = if db[i] == 0. || (a == 0. && b > 0.) {
                        0.
                    } else {
                        exponent_slope * db[i]
                    };
                    base + exponent
                });
                (y, tangent)
            }
            // Comparisons, logical, integer and remainder ops have no tangent.
            _ => return op.value(a, b).into(),
        };
        Self { value, tangent }
    }

    fn pow_slope(self, partial: PowPartial, exponent: Self) -> Option<Self> {
        let (a, b) = (self.value, exponent.value);
        if matches!(partial, PowPartial::Base) {
            if b == 0. {
                // PowPartial::eval returns +0 for a locally fixed zero
                // exponent. A seeded exponent can give a different primal
                // (even -0), so let the scalar VM handle that case.
                return (exponent.tangent == [0.; LANES]).then(|| 0.0.into());
            }
            let power = self.binary(Binary::Pow, exponent.binary(Binary::Sub, 1.0.into()));
            return Some(exponent.binary(Binary::Mul, power));
        }
        if a == 0. && b > 0. {
            return Some(self.chain(0., if b > 1. { 0. } else { f64::NEG_INFINITY }));
        }
        let log = a.ln();
        let value = a.powf(b) * log;
        let base_slope = a.powf(b - 1.) * (1. + b * log);
        let tangent = array::from_fn(|i| {
            let base = if self.tangent[i] == 0. {
                0.
            } else {
                base_slope * self.tangent[i]
            };
            base + value * log * exponent.tangent[i]
        });
        Some(Self { value, tangent })
    }
}

impl Vm<'_> {
    fn input(&self, node: Option<usize>, first: usize) -> Chunk {
        let Some(node) = node else {
            return 0.0.into();
        };
        let mut input = Chunk::from(self.inputs[node]);
        if (first..first + LANES).contains(&node) {
            input.tangent[node - first] = 1.;
        }
        input
    }

    fn run_chunk(
        &self,
        ir: &TypedAnalogIr,
        first: usize,
        registers: &mut [Chunk],
        limiter: Limiter<'_>,
        result: &mut Evaluation,
    ) -> Option<()> {
        let input = |node| self.input(node, first);
        let mut index = 0;
        while index < ir.ops.len() {
            let val = match ir.ops[index].0 {
                Op::Constant(x) => x.into(),
                Op::ThermalVoltage => (self.kelvin * K_OVER_Q).into(),
                Op::Temperature => self.kelvin.into(),
                // Only the program's own control flow skips instructions.
                Op::Guard { cond, when, end } => {
                    index = if (registers[cond].value != 0.) == when {
                        index + 1
                    } else {
                        end
                    };
                    continue;
                }
                Op::Select { cond, yes, no } => {
                    registers[if registers[cond].value != 0. { yes } else { no }]
                }
                Op::Voltage(p, n) => input(p).binary(Binary::Sub, input(n)),
                Op::State(site) => input(Some(self.voltages + site)),
                Op::Slot(i) => input(Some(self.slot_offset + i)),
                Op::Transition(i) => input(Some(self.ramp_offset + i)),
                Op::Time => self.time.into(),
                Op::Delayed(site) => input(Some(self.delay_offset + site)),
                Op::Laplace(_) => return None,
                Op::Unary(op, arg) => {
                    let x = registers[arg];
                    let (value, slope) = op.value_slope(x.value);
                    match slope {
                        Some(slope) => x.chain(value, slope),
                        None => value.into(),
                    }
                }
                Op::Integer(op, a, b) => op.value(registers[a].value, registers[b].value).into(),
                Op::Binary(op, a, b) => registers[a].binary(op, registers[b]),
                Op::Math(op, a, b) => {
                    let (a, b) = (registers[a], registers[b]);
                    let (value, tangent) = op.evaluate(a.value, b.value);
                    Chunk {
                        value,
                        tangent: array::from_fn(|i| tangent(a.tangent[i], b.tangent[i])),
                    }
                }
                Op::PowSlope(partial, a, b) => registers[a].pow_slope(partial, registers[b])?,
                Op::LimExp { arg, site } => {
                    let x = registers[arg];
                    let (value, slope) = result.limexp(limiter, site, x.value);
                    x.chain(value, slope)
                }
            };
            if !val.value.is_finite() || val.tangent.iter().any(|d| !d.is_finite()) {
                return None;
            }
            registers[index] = val;
            index += 1;
        }
        Some(())
    }
}

impl TypedAnalogIr {
    pub(super) fn evaluate_chunks(
        &self,
        vm: &Vm<'_>,
        limiter: Limiter<'_>,
        scratch: &mut EvalScratch,
        mut result: Evaluation,
    ) -> Option<Evaluation> {
        let registers = EvalScratch::reset(&mut scratch.chunks, self.ops.len());
        let width = vm.inputs.len();
        // Run one value pass at width zero. Padding lanes have zero seeds
        // and only real columns are copied to the dense output rows.
        for first in (0..width.max(1)).step_by(LANES) {
            vm.run_chunk(self, first, registers, limiter, &mut result)?;
            let count = (width - first).min(LANES);
            for ((f, q), out) in self.output_rows(&mut result) {
                out.f = registers[f].value;
                out.q = registers[q].value;
                out.df_dv[first..first + count].copy_from_slice(&registers[f].tangent[..count]);
                out.dq_dv[first..first + count].copy_from_slice(&registers[q].tangent[..count]);
            }
        }
        Some(result)
    }
}
