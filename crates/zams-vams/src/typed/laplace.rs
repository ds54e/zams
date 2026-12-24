//! Verilog-AMS 2.4 Laplace filters. Preserve the scalar input and output wiring
//! for a solver-owned transfer stamp. Coefficients are in ascending powers of s.
use super::{
    error, fold_constant, AccessKind, Contribution, Diagnostic, Expr, Op, Parameters, Parts, Scope,
    Span, TypedAnalogIr, Unary,
};
use std::collections::BTreeMap;

const MAX_DEGREE: usize = 8;

pub(crate) fn is_laplace(name: &str) -> bool {
    matches!(
        name,
        "laplace_nd" | "laplace_np" | "laplace_zd" | "laplace_zp"
    )
}

/// One unconditional H(s) = N(s)/D(s) and its scalar register operands.
#[derive(Clone, Debug)]
pub struct LaplaceSite {
    pub numerator: Vec<f64>,
    pub denominator: Vec<f64>,
    pub input: usize,
    pub output: usize,
    pub tolerance: Option<LaplaceTolerance>,
    pub span: Span,
}

/// A concrete tolerance, or a standard nature supplied by disciplines.vams.
#[derive(Clone, Debug, PartialEq)]
pub enum LaplaceTolerance {
    Absolute(f64),
    Nature(String),
}

pub(crate) fn resolve_tolerance(
    operator: &str,
    expr: &Expr,
    params: &Parameters,
    nature_tolerances: &BTreeMap<String, Option<f64>>,
) -> Result<LaplaceTolerance, Diagnostic> {
    let value = match expr {
        Expr::Ident(name, _) if !params.contains_key(name) => match nature_tolerances.get(name) {
            Some(Some(v)) => *v,
            None if crate::lint::ELECTRICAL_NATURES.contains(&name.as_str()) => {
                return Ok(LaplaceTolerance::Nature(name.clone()));
            }
            _ => {
                return Err(error(
                    expr.span(),
                    format!("unresolved {operator} tolerance. Expected a positive constant or a nature with abstol"),
                ))
            }
        },
        _ => {
            fold_constant(expr, params)
                .map_err(|err| {
                    err.diagnostic(
                        "VAMS-TYPE001",
                        format!("expected a finite {operator} constant or parameter expression for the tolerance (abstol)"),
                    )
                })?
                .value
        }
    };
    if value > 0. {
        Ok(LaplaceTolerance::Absolute(value))
    } else {
        Err(error(
            expr.span(),
            format!("{operator} abstol must be positive"),
        ))
    }
}

impl TypedAnalogIr {
    /// Collect constant gains at the transfer before allocating solver
    /// states. A local can share the result across multiple consumers.
    /// Keep shared outputs and explicit output tolerances on
    /// the original side of any external multiplier.
    pub fn fold_laplace_gains(&mut self) {
        if self.laplace_bound || self.laplace_sites.is_empty() {
            return;
        }
        let scale = |site: &mut LaplaceSite, k: f64| {
            if k == 0.
                || !site.numerator.iter().all(|&x| {
                    let y = x * k;
                    y.is_finite() && (x == 0. || y != 0.)
                })
            {
                return false;
            }
            for x in &mut site.numerator {
                *x *= k;
            }
            true
        };
        // Moving an output to its multiplier invalidates the old register.
        // Include direct uses as stamp roots and inputs of nested filters.
        let mut reads = vec![0usize; self.ops.len()];
        for slot in self
            .ops
            .iter()
            .flat_map(|(op, _)| op.operands())
            .chain(
                self.contributions
                    .iter()
                    .flat_map(|row| std::iter::once(row.f).chain(row.q)),
            )
            .chain(self.laplace_sites.iter().map(|site| site.input))
            .chain(self.delay_taps.iter().map(|site| site.launch))
            .chain(self.integrators.iter().map(|eq| eq.residual))
        {
            reads[slot] += 1;
        }
        let mut scaled = self.scaled_operands();
        for (slot, factor) in scaled.iter_mut().enumerate() {
            let Some((k, arg)) = *factor else {
                continue;
            };
            let Op::Laplace(index) = self.ops[arg].0 else {
                continue;
            };
            let site = &mut self.laplace_sites[index];
            if reads[arg] == 1 && site.tolerance.is_none() && scale(site, k) {
                self.ops[arg].0 = Op::Constant(0.);
                self.ops[slot].0 = Op::Laplace(index);
                site.output = slot;
                // A surrounding filter can read this slot as its input.
                *factor = None;
            }
        }
        for site in &mut self.laplace_sites {
            while let Some((k, arg)) = scaled[site.input] {
                if !scale(site, k) {
                    break;
                }
                site.input = arg;
            }
        }
    }

    /// Bind a Laplace partition to solver unknowns. Supply one terminal per typed
    /// node. In site order, `allocate` supplies a launch and then an output for
    /// each transfer function. The IR stamps -input on the launch row and reads
    /// the output. The solver completes the equations a - input = 0 and y - H(s)a = 0.
    ///
    /// After those pairs, allocate one branch current per distinct voltage branch
    /// in first-contribution order. The IR stamps both its KCL and KVL terms.
    /// Event and explicit-IC partitions also use these KVL rows without a filter.
    pub fn bind_laplace_sites<N>(
        mut self,
        mut nodes: Vec<N>,
        mut allocate: impl FnMut(Span) -> Result<N, Diagnostic>,
    ) -> Result<(Self, Vec<N>), Diagnostic> {
        if nodes.len() != self.nodes.len() {
            return Err(error(
                Span::default(),
                "expected one terminal per typed node",
            ));
        }
        if self.laplace_bound
            || (self.laplace_sites.is_empty()
                && self.events.is_empty()
                && self.ramps.is_empty()
                && self.integrators.iter().all(|i| i.ic.is_none()))
        {
            return Ok((self, nodes));
        }
        for (i, site) in self.laplace_sites.iter().enumerate() {
            let launch = nodes.len();
            nodes.extend([allocate(site.span)?, allocate(site.span)?]);
            self.nodes
                .extend([format!("@laplace[{i}].a"), format!("@laplace[{i}].y")]);
            self.ops[site.output].0 = Op::Voltage(Some(launch + 1), None);
            let residual = self.ops.len();
            self.ops
                .push((Op::Unary(Unary::Neg, site.input), site.span));
            self.contributions.push(Contribution {
                branch: super::BranchId::default(),
                always_present: true,
                kind: AccessKind::Current,
                positive: Some(launch),
                negative: None,
                f: residual,
                q: None,
                span: site.span,
            });
        }
        self.bind_voltage_branches(&mut nodes, allocate)?;
        self.laplace_bound = !self.laplace_sites.is_empty();
        Ok((self, nodes))
    }

    fn bind_voltage_branches<N>(
        &mut self,
        nodes: &mut Vec<N>,
        mut allocate: impl FnMut(Span) -> Result<N, Diagnostic>,
    ) -> Result<(), Diagnostic> {
        let mut branches = BTreeMap::new();
        for i in 0..self.contributions.len() {
            let row = &self.contributions[i];
            if row.kind != AccessKind::Voltage {
                continue;
            }
            let (p, n, span) = (row.positive, row.negative, row.span);
            let key @ (id, pair) = row.branch_key();
            let branch = if let Some(&branch) = branches.get(&key) {
                branch
            } else {
                // Use the canonical orientation for both V(p,n) and the KCL current.
                let branch = nodes.len();
                nodes.push(allocate(span)?);
                self.nodes
                    .push(format!("@laplace.branch[{}]", branches.len()));
                branches.insert(key, branch);
                let voltage = self.emit(Op::Voltage(pair.0, pair.1), span);
                let current = self.emit(Op::Voltage(Some(branch), None), span);
                self.contributions.extend([
                    Contribution {
                        branch: id,
                        always_present: true,
                        kind: AccessKind::Current,
                        positive: pair.0,
                        negative: pair.1,
                        f: current,
                        q: None,
                        span,
                    },
                    Contribution {
                        branch: id,
                        always_present: true,
                        kind: AccessKind::Current,
                        positive: Some(branch),
                        negative: None,
                        f: voltage,
                        q: None,
                        span,
                    },
                ]);
                branch
            };
            // KVL is V(p,n) - sum(oriented RHS) = 0, including charge terms.
            let row = &mut self.contributions[i];
            row.kind = AccessKind::Current;
            (row.positive, row.negative) = if (p, n) == pair {
                (None, Some(branch))
            } else {
                (Some(branch), None)
            };
        }
        Ok(())
    }

    pub(super) fn laplace(
        &mut self,
        name: &str,
        args: &[Expr],
        scope: Scope<'_>,
        span: Span,
    ) -> Result<Parts, Diagnostic> {
        let LaplaceArgs {
            input,
            numerator,
            denominator,
            tolerance,
        } = resolve_laplace(name, args, span, scope.params, scope.nature_tolerances)?;
        let input = self.lower_expr(input, scope)?.scalar_arg(input.span())?;
        let output = self.emit(Op::Laplace(self.laplace_sites.len()), span);
        self.laplace_sites.push(LaplaceSite {
            numerator,
            denominator,
            input,
            output,
            tolerance,
            span,
        });
        Ok(Parts::scalar(output, false))
    }
}

pub(crate) struct LaplaceArgs<'a> {
    input: &'a Expr,
    numerator: Vec<f64>,
    denominator: Vec<f64>,
    pub(crate) tolerance: Option<LaplaceTolerance>,
}

// Validate at the use site in both lowerings, after instance overrides.
pub(crate) fn resolve_laplace<'a>(
    name: &str,
    args: &'a [Expr],
    span: Span,
    params: &Parameters,
    nature_tolerances: &BTreeMap<String, Option<f64>>,
) -> Result<LaplaceArgs<'a>, Diagnostic> {
    let (input, num, den, tol) = match args {
        [u, n, d] => (u, n, d, None),
        [u, n, d, t] => (u, n, d, Some(t)),
        _ => {
            return Err(error(
                span,
                format!("expected {name}(input, numerator, denominator [, abstol]) with three or four arguments, got {}", args.len()),
            ))
        }
    };
    let mut numerator = polynomial(num, matches!(name, "laplace_zp" | "laplace_zd"), params)?;
    let denominator = polynomial(den, matches!(name, "laplace_zp" | "laplace_np"), params)?;
    if denominator.last() == Some(&0.) {
        return Err(error(
            den.span(),
            "zero highest Laplace denominator coefficient",
        ));
    }
    while numerator.len() > 1 && numerator.last() == Some(&0.) {
        numerator.pop();
    }
    if numerator.len() > denominator.len() {
        return Err(error(
            num.span(),
            "Laplace numerator degree exceeds denominator degree",
        ));
    }
    if denominator.starts_with(&[0., 0.]) {
        return Err(error(
            den.span(),
            "Laplace supports at most one origin pole",
        ));
    }
    let tolerance = tol
        .map(|t| resolve_tolerance("Laplace", t, params, nature_tolerances))
        .transpose()?;
    Ok(LaplaceArgs {
        input,
        numerator,
        denominator,
        tolerance,
    })
}

fn constant(expr: &Expr, params: &Parameters) -> Result<f64, Diagnostic> {
    fold_constant(expr, params).map(|n| n.value).map_err(|err| {
        err.diagnostic(
            "VAMS-TYPE001",
            "expected a finite Laplace constant or parameter expression",
        )
    })
}

fn polynomial(expr: &Expr, roots: bool, params: &Parameters) -> Result<Vec<f64>, Diagnostic> {
    let Expr::Array(elements, span) = expr else {
        return Err(error(expr.span(), "expected a Laplace constant array"));
    };
    if roots && elements.len() % 2 != 0 {
        return Err(error(
            *span,
            "Laplace roots require (real, imaginary) pairs",
        ));
    }
    if !roots && elements.is_empty() {
        return Err(error(*span, "empty Laplace coefficient array"));
    }
    let max_elements = if roots {
        2 * MAX_DEGREE
    } else {
        MAX_DEGREE + 1
    };
    if elements.len() > max_elements {
        return Err(error(*span, "maximum Laplace degree is 8"));
    }
    let values = elements
        .iter()
        .map(|e| constant(e, params))
        .collect::<Result<Vec<_>, _>>()?;
    if roots {
        expand_roots(&values, *span)
    } else {
        Ok(values)
    }
}

type Root = (f64, f64);

// Find a one-to-one match even for clusters where two roots are both within
// tolerance of one candidate. At degree eight there are at most 4! assignments.
fn pair(positive: &[Root], negative: &mut [Root]) -> bool {
    let Some((&(re, im), rest)) = positive.split_first() else {
        return true;
    };
    let relative = 64. * f64::EPSILON;
    let tolerance = (relative * re).hypot(relative * im);
    for i in 0..negative.len() {
        let (r, j) = negative[i];
        if (re - r).hypot(im + j) <= tolerance {
            negative.swap(0, i);
            if pair(rest, &mut negative[1..]) {
                return true;
            }
            negative.swap(0, i);
        }
    }
    false
}

fn expand_roots(values: &[f64], span: Span) -> Result<Vec<f64>, Diagnostic> {
    let mut roots: Vec<_> = values
        .as_chunks::<2>()
        .0
        .iter()
        .map(|&[re, im]| (re, im))
        .collect();
    roots.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let positive: Vec<_> = roots.iter().copied().filter(|&(_, im)| im > 0.).collect();
    let mut negative: Vec<_> = roots.iter().copied().filter(|&(_, im)| im < 0.).collect();
    if positive.len() != negative.len() || !pair(&positive, &mut negative) {
        return Err(error(span, "Laplace complex roots require conjugate pairs"));
    }

    let mut polynomial = vec![1.];
    let mut multiply = |factor: &[f64]| -> Result<(), Diagnostic> {
        let mut next = vec![0.; polynomial.len() + factor.len() - 1];
        for (i, &a) in polynomial.iter().enumerate() {
            for (j, &b) in factor.iter().enumerate() {
                next[i + j] += a * b;
            }
        }
        if next.last() == Some(&0.) || next.iter().any(|k| !k.is_finite()) {
            return Err(error(span, "unrepresentable Laplace root expansion"));
        }
        polynomial = next;
        Ok(())
    };
    for (r, _) in roots.into_iter().filter(|&(_, im)| im == 0.) {
        if r == 0. {
            multiply(&[0., 1.])?;
        } else {
            multiply(&[1., -1. / r])?;
        }
    }
    for ((re, im), (r, j)) in positive.into_iter().zip(negative) {
        // Symmetrize each accepted pair. Avoid forming |r|² before division.
        let re = re.midpoint(r);
        let im = im.midpoint(-j);
        let scale = re.abs().max(im);
        let (x, y) = (re / scale, im / scale);
        let norm = x * x + y * y;
        let linear = (-2. * x / norm) / scale;
        if linear == 0. && re != 0. {
            return Err(error(span, "unrepresentable Laplace root expansion"));
        }
        multiply(&[1., linear, (norm.recip() / scale) / scale])?;
    }
    Ok(polynomial)
}
