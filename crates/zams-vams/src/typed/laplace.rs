//! Verilog-AMS 2.4 Laplace filters. Preserve the scalar input and output wiring
//! for a solver-owned transfer stamp. Coefficients are in ascending powers of s.
use super::{
    error, AccessKind, Binary, Contribution, Diagnostic, Expr, Op, Parts, Scope, Span, Terminals,
    TypedAnalogIr, Unary, UnaryOp,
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

fn tolerance(expr: &Expr, scope: Scope<'_>) -> Result<LaplaceTolerance, Diagnostic> {
    let value = match expr {
        Expr::Ident(name, _) if !scope.params.contains_key(name) => {
            match scope.nature_tolerances.get(name) {
                Some(Some(v)) => *v,
                None if crate::lint::STANDARD_NATURES.contains(&name.as_str()) => {
                    return Ok(LaplaceTolerance::Nature(name.clone()));
                }
                _ => {
                    return Err(error(
                        expr.span(),
                        "unresolved Laplace tolerance or nature abstol",
                    ))
                }
            }
        }
        _ => constant(expr, scope.params)?,
    };
    if value > 0. {
        Ok(LaplaceTolerance::Absolute(value))
    } else {
        Err(error(expr.span(), "Laplace abstol must be positive"))
    }
}

impl TypedAnalogIr {
    /// Bind a Laplace partition to solver unknowns. Supply one terminal per typed
    /// node. In site order, `allocate` supplies a launch and then an output for
    /// each transfer function. The IR stamps -input on the launch row and reads
    /// the output. The solver completes the equations a - input = 0 and y - H(s)a = 0.
    ///
    /// After those pairs, allocate one branch current per distinct voltage branch
    /// in first-contribution order. The IR stamps both its KCL and KVL terms.
    /// Binding an already bound partition or one without Laplace sites is a no-op.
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
        if self.laplace_bound || self.laplace_sites.is_empty() {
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
                kind: AccessKind::Current,
                positive: Some(launch),
                negative: None,
                f: residual,
                q: None,
                span: site.span,
            });
        }
        self.bind_voltage_branches(&mut nodes, allocate)?;
        self.laplace_bound = true;
        Ok((self, nodes))
    }

    fn bind_voltage_branches<N>(
        &mut self,
        nodes: &mut Vec<N>,
        mut allocate: impl FnMut(Span) -> Result<N, Diagnostic>,
    ) -> Result<(), Diagnostic> {
        let mut branches = BTreeMap::<Terminals, usize>::new();
        for i in 0..self.contributions.len() {
            let row = &self.contributions[i];
            if row.kind != AccessKind::Voltage {
                continue;
            }
            let (p, n, span) = (row.positive, row.negative, row.span);
            let key = (p.max(n), p.min(n));
            let branch = if let Some(&branch) = branches.get(&key) {
                branch
            } else {
                // Use the canonical orientation for both V(p,n) and the KCL current.
                let branch = nodes.len();
                nodes.push(allocate(span)?);
                self.nodes
                    .push(format!("@laplace.branch[{}]", branches.len()));
                branches.insert(key, branch);
                let voltage = self.emit(Op::Voltage(key.0, key.1), span);
                let current = self.emit(Op::Voltage(Some(branch), None), span);
                self.contributions.extend([
                    Contribution {
                        kind: AccessKind::Current,
                        positive: key.0,
                        negative: key.1,
                        f: current,
                        q: None,
                        span,
                    },
                    Contribution {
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
            (row.positive, row.negative) = if (p, n) == key {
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
        let (input, num, den, tol) = match args {
            [u, n, d] => (u, n, d, None),
            [u, n, d, t] => (u, n, d, Some(t)),
            _ => {
                return Err(error(
                    span,
                    format!("expected {name}(input, numerator, denominator [, abstol])"),
                ))
            }
        };
        let mut numerator = polynomial(
            num,
            matches!(name, "laplace_zp" | "laplace_zd"),
            scope.params,
        )?;
        let denominator = polynomial(
            den,
            matches!(name, "laplace_zp" | "laplace_np"),
            scope.params,
        )?;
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
        let tolerance = tol.map(|t| tolerance(t, scope)).transpose()?;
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

fn constant(expr: &Expr, params: &BTreeMap<String, f64>) -> Result<f64, Diagnostic> {
    fold_constant(expr, params, true)
}

// All operands must be constant. Only the selected operands have a numeric domain.
fn fold_constant(
    expr: &Expr,
    params: &BTreeMap<String, f64>,
    active: bool,
) -> Result<f64, Diagnostic> {
    let invalid = || {
        error(
            expr.span(),
            "expected a finite Laplace constant or parameter expression",
        )
    };
    let eval = |e: &Expr| fold_constant(e, params, active);
    let value = match expr {
        Expr::Number(v, _) => *v,
        Expr::Ident(name, _) => *params.get(name).ok_or_else(invalid)?,
        Expr::Unary { op, expr, .. } => {
            let v = eval(expr)?;
            match op {
                UnaryOp::Pos => v,
                UnaryOp::Neg => -v,
                UnaryOp::Not => f64::from(v == 0.),
            }
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            let a = eval(lhs)?;
            let skip = (*op == Binary::And && a == 0.) || (*op == Binary::Or && a != 0.);
            op.value(a, fold_constant(rhs, params, active && !skip)?)
        }
        Expr::Call { name, args, .. } => match args.as_slice() {
            [a, b] if name == "pow" => eval(a)?.powf(eval(b)?),
            [a] => Unary::math(name).ok_or_else(invalid)?.value(eval(a)?),
            _ => return Err(invalid()),
        },
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => {
            // Both arms must be constant even when the selector is known.
            let select = eval(cond)? != 0.;
            let yes = fold_constant(then_expr, params, active && select)?;
            let no = fold_constant(else_expr, params, active && !select)?;
            if select {
                yes
            } else {
                no
            }
        }
        _ => return Err(invalid()),
    };
    if !active || value.is_finite() {
        Ok(value)
    } else {
        Err(invalid())
    }
}

fn polynomial(
    expr: &Expr,
    roots: bool,
    params: &BTreeMap<String, f64>,
) -> Result<Vec<f64>, Diagnostic> {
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
