//! At DC each idt imposes u = 0 and contributes a free state column.
//! Eliminate known slopes first (including dependent constraints and zero
//! gains). Match the remaining possible slopes without assuming a bias,
//! temperature, port impedance, or a conductance on an auxiliary unknown.
use super::{error, Binary, Op, TypedAnalogIr, Unary};
use crate::{AccessKind, Diagnostic};
use std::collections::{BTreeMap, BTreeSet};

type Row = BTreeMap<usize, Option<f64>>;

// None is an unknown coefficient. A missing matrix entry is an exact zero.
fn add(row: &mut Row, col: usize, delta: Option<f64>) {
    let old = row.get(&col).copied().unwrap_or(Some(0.));
    let sum = old.zip(delta).map(|(a, b)| a + b).filter(|v| v.is_finite());
    if sum == Some(0.) {
        row.remove(&col);
    } else {
        row.insert(col, sum);
    }
}

#[derive(Clone, Copy, Default)]
struct Partial {
    value: Option<f64>,
    slope: Option<f64>,
}

impl Partial {
    fn constant(value: Option<f64>) -> Self {
        Self {
            value,
            slope: Some(0.),
        }
    }

    fn binary(self, op: Binary, rhs: Self) -> Self {
        // At a regular bias a zero numerator makes the whole quotient
        // constant, including when another operator consumes its value.
        if matches!(op, Binary::Div) && self.value == Some(0.) && rhs.value != Some(0.) {
            return Self::constant(Some(0.));
        }
        let value = self.value.zip(rhs.value).map(|(a, b)| op.value(a, b));
        let slopes = self.slope.zip(rhs.slope);
        let slope = match op {
            _ if slopes == Some((0., 0.)) => Some(0.),
            Binary::Add | Binary::Sub => slopes.map(|(a, b)| op.value(a, b)),
            Binary::Mul if self.value == Some(0.) || rhs.value == Some(0.) => Some(0.),
            Binary::Mul => self
                .value
                .zip(rhs.slope)
                .or(rhs.value.zip(self.slope))
                .map(|(k, d)| k * d),
            Binary::Div => self.slope.zip(rhs.value).map(|(d, k)| d / k),
            Binary::Pow if rhs.value == Some(0.) => Some(0.),
            Binary::Pow if rhs.value == Some(1.) => self.slope,
            Binary::Pow => None,
            // Comparison and logical results are locally constant at a regular DC bias.
            _ => Some(0.),
        };
        Self {
            value,
            slope: slope.filter(|v| v.is_finite()),
        }
    }
}

impl TypedAnalogIr {
    fn dc_partials(&self, col: usize, partials: &mut [Partial]) {
        for (i, &(op, _)) in self.ops.iter().enumerate() {
            partials[i] = match op {
                Op::Constant(k) => Partial::constant(Some(k)),
                Op::Slot(_)
                | Op::Transition(_)
                | Op::Time
                | Op::Temperature
                | Op::ThermalVoltage
                | Op::Guard { .. } => Partial::constant(None),
                Op::Voltage(p, n) => Partial {
                    value: (p == n).then_some(0.),
                    slope: Some(f64::from(p == Some(col)) - f64::from(n == Some(col))),
                },
                Op::State(site) => Partial {
                    value: None,
                    slope: Some(f64::from(col == self.nodes.len() + site)),
                },
                Op::Laplace(site) => Partial {
                    value: None,
                    slope: Some(f64::from(col == self.input_count() + site)),
                },
                Op::Delayed(site) => Partial {
                    value: None,
                    slope: Some(f64::from(
                        col == self.nodes.len() + self.integrators.len() + site,
                    )),
                },
                Op::Unary(op, a) => Partial {
                    value: partials[a].value.map(|v| op.value(v)),
                    slope: match op {
                        Unary::Neg => partials[a].slope.map(|v| -v),
                        Unary::Not | Unary::Round { .. } => Some(0.),
                        _ => partials[a].slope.filter(|&v| v == 0.),
                    },
                },
                Op::Integer(op, a, b) => Partial::constant(
                    partials[a]
                        .value
                        .zip(partials[b].value)
                        .map(|(a, b)| op.value(a, b)),
                ),
                Op::Binary(op, a, b) => partials[a].binary(op, partials[b]),
                Op::Math(_, a, b) | Op::PowSlope(_, a, b) => Partial {
                    value: op.constant_value(|r| partials[r].value),
                    slope: (partials[a].slope == Some(0.) && partials[b].slope == Some(0.))
                        .then_some(0.),
                },
                Op::LimExp { arg, .. } => Partial {
                    value: None,
                    slope: partials[arg].slope.filter(|&v| v == 0.),
                },
                Op::Select { cond, yes, no } => match partials[cond].value {
                    Some(v) => partials[if v != 0. { yes } else { no }],
                    None => Partial {
                        value: partials[yes]
                            .value
                            .filter(|v| Some(*v) == partials[no].value),
                        slope: partials[yes]
                            .slope
                            .filter(|v| Some(*v) == partials[no].slope),
                    },
                },
            };
        }
    }

    pub(crate) fn validate_dc_feedback(&self, external: bool) -> Result<(), Diagnostic> {
        // Elaboration owns this check. Bound launch and output rows belong to the solver.
        debug_assert!(!self.laplace_bound);
        let origin = self.laplace_sites.iter().find(|s| s.denominator[0] == 0.);
        if self.integrator_ics().all(|ic| ic.is_some()) && origin.is_none() {
            return Ok(());
        }
        let n = self.nodes.len();
        // A potential contribution constrains a voltage difference and
        // supplies one branch current in KCL. Collect like oriented laws.
        let mut voltage_rows = BTreeMap::new();
        let dc_inputs = self.input_count() + self.laplace_sites.len();

        let mut rows = vec![Row::new(); dc_inputs];
        for (i, row) in rows
            .iter_mut()
            .enumerate()
            .take(self.input_count())
            .skip(self.slot_offset())
        {
            add(row, i, Some(1.));
        }
        let mut stamps = Vec::new();
        for branch in &self.contributions {
            if branch.kind == AccessKind::Voltage {
                let key @ (_, (p, n)) = branch.branch_key();
                let row = *voltage_rows.entry(key).or_insert_with(|| {
                    let r = rows.len();
                    rows.push(Row::new());
                    for (endpoint, sign) in [(p, 1.), (n, -1.)] {
                        if let Some(v) = endpoint {
                            add(&mut rows[v], r, Some(sign));
                            add(&mut rows[r], v, Some(sign));
                        }
                    }
                    r
                });
                stamps.push((row, branch.f, if branch.positive == p { -1. } else { 1. }));
            } else if branch.positive != branch.negative {
                for (endpoint, sign) in [(branch.positive, 1.), (branch.negative, -1.)] {
                    if let Some(r) = endpoint {
                        stamps.push((r, branch.f, sign));
                    }
                }
            }
        }
        for (i, eq) in self.integrators.iter().enumerate() {
            if eq.ic.is_some() {
                add(&mut rows[n + i], n + i, Some(1.));
            } else {
                stamps.push((n + i, eq.residual, 1.));
            }
        }
        for (i, site) in self.delay_taps.iter().enumerate() {
            // The DC limit of y(t) = u(t - td) is y - u = 0.
            let row = n + self.integrators.len() + i;
            add(&mut rows[row], row, Some(1.));
            stamps.push((row, site.launch, 1.));
        }
        // D(0)y - N(0)u = 0. An origin pole leaves y free, so the circuit
        // must independently constrain its input, as for an idt state.
        for (i, site) in self.laplace_sites.iter().enumerate() {
            let row = self.input_count() + i;
            add(&mut rows[row], row, Some(site.denominator[0]));
            if site.numerator[0] != 0. {
                stamps.push((row, site.input, -site.numerator[0]));
            }
        }
        let size = rows.len();
        let mut partials = vec![Partial::default(); self.ops.len()];
        for col in 0..dc_inputs {
            self.dc_partials(col, &mut partials);
            for &(r, slot, sign) in &stamps {
                add(&mut rows[r], col, partials[slot].slope.map(|v| sign * v));
            }
        }
        let top_ports: BTreeSet<_> = self.top_ports.iter().collect();
        let ports: Vec<_> = self
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(i, name)| top_ports.contains(name).then_some(i))
            .collect();
        for &r in &ports {
            rows[r].insert(r, None);
            if external {
                // The bound deck may feed a signal back through other ports.
                for &c in &ports {
                    rows[r].insert(c, None);
                }
            }
        }
        // Eliminate the idt input constraints before the port equations.
        for r in (n..size).chain(0..n) {
            eliminate(&mut rows, r);
        }
        let mut owner = vec![None; size];
        for r in 0..size {
            if !match_row(r, &rows, &mut owner, &mut vec![false; size]) {
                let idt = r.checked_sub(n).and_then(|i| self.integrators.get(i));
                let laplace = r
                    .checked_sub(self.input_count())
                    .and_then(|i| self.laplace_sites.get(i))
                    .filter(|site| site.denominator[0] == 0.);
                if let Some(site) = laplace.or(origin.filter(|_| idt.is_none())) {
                    return Err(error(
                        site.span,
                        "open-loop or DC-singular Laplace origin pole requires feedback",
                    ));
                }
                let site = idt.unwrap_or_else(|| &self.integrators[0]);
                return Err(error(site.span, "open-loop or DC-singular idt: feedback must determine each state independently when its input is zero"));
            }
        }
        Ok(())
    }
}

// Only divide by a bias-independent nonzero coefficient. Unknown entries
// introduced by elimination remain possible edges for structural matching.
fn eliminate(rows: &mut [Row], r: usize) {
    let pivot = rows[r]
        .iter()
        .filter_map(|(&c, &v)| v.map(|v| (c, v)))
        .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()));
    let Some((col, pivot)) = pivot else { return };
    let mut terms = std::mem::take(&mut rows[r]);
    terms.remove(&col);
    for row in rows.iter_mut() {
        if let Some(entry) = row.remove(&col) {
            for (&c, &v) in &terms {
                add(row, c, entry.zip(v).map(|(a, b)| -(a / pivot) * b));
            }
        }
    }
    rows[r].insert(col, Some(pivot));
}

// Find an alternating path from a new equation to a free unknown.
fn match_row(row: usize, rows: &[Row], owner: &mut [Option<usize>], seen: &mut [bool]) -> bool {
    for &col in rows[row].keys() {
        if seen[col] {
            continue;
        }
        seen[col] = true;
        if owner[col].is_none_or(|old| match_row(old, rows, owner, seen)) {
            owner[col] = Some(row);
            return true;
        }
    }
    false
}
