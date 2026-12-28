//! Extracted RC derivatives in edge order. No device-name lookup or
//! parameter stencil is needed in the inner loop.
use super::*;
use crate::PassiveSchur;

impl Circuit {
    /// One pair (dV/dG, dV/dC) per undirected edge, interleaved in the
    /// derivative vector. An empty frequency list selects DC. Interior
    /// rows, if supplied, must belong exclusively to the passive network.
    pub fn wire_sensitivity(
        &self,
        output: Pair,
        frequencies: &[f64],
        edges: &[Pair],
        interior: &[Node],
        workers: usize,
    ) -> Result<Vec<SensitivityPoint>> {
        self.check_wire_adjoint()?;
        self.reject_osdi_delay()?;
        let n = self.core.init.len();
        let mut internal = vec![false; n];
        for &node in interior {
            *internal
                .get_mut(node.0)
                .ok_or_else(|| error("invalid passive interior node"))? = true;
        }
        let rows = edges
            .iter()
            .map(|&(i, j)| {
                if [i, j].iter().any(|&v| v != GROUND && v.0 >= n) {
                    return Err(error("invalid wire endpoint"));
                }
                Ok((self.residual_row(i), self.residual_row(j)))
            })
            .collect::<Result<Vec<_>>>()?;
        let dv = |v: &[f64], (i, j): Pair| voltage(v, i) - voltage(v, j);
        if frequencies.is_empty() {
            return self.with_sweep_state(|c| {
                let (x, h) =
                    c.dc_adjoint_with(output, &Backend::Auto, |g, rhs, bias, selector| {
                        let (x, h) = solve(g, rhs, &selector, &internal, workers)?;
                        Ok((bias.unwrap_or(x), h))
                    })?;
                let derivatives = edges
                    .iter()
                    .zip(&rows)
                    .flat_map(|(&pair, &row)| {
                        [Z::new(-dv(&x, pair) * dv(&h, row), 0.), Z::default()]
                    })
                    .collect();
                Ok(vec![point(None, Z::new(dv(&x, output), 0.), derivatives)?])
            });
        }
        let path = self.ac_experiment(output, self.ac_rhs(None)?)?;
        self.with_lti(&Backend::Auto, |c, bias, matrix| {
            let dc = c
                .traits()
                .nonlinear()
                .then(|| AdjointLu::factor(&c.jacobians(0., bias)?.0))
                .transpose()?;
            let contract = |hz: f64, x: &[Z], h: &[Z]| {
                if !x.iter().chain(h).all(|v| v.is_finite()) {
                    return Err(error("non-finite AC wire solve"));
                }
                let dual = dc
                    .as_ref()
                    .map(|dc| c.sens_bias_dual(bias, dc, x, h, hz))
                    .transpose()?;
                let derivatives = edges
                    .iter()
                    .zip(&rows)
                    .flat_map(|(&pair, &row)| {
                        let product = difference(h, row) * difference(x, pair);
                        let mut g = product * -1.;
                        if let Some(dual) = &dual {
                            g -= difference(dual, row) * dv(bias, pair);
                        }
                        [g, Z::new(product.im, -product.re) * hz * TAU]
                    })
                    .collect();
                point(Some(hz), difference(x, output), derivatives)
            };
            if interior.is_empty() {
                let mut sample = matrix.sampler(|_, hz, lu, work, _| {
                    let mut x = path.rhs.clone();
                    let mut h = path.selector.clone();
                    lu.solve(&mut x, work);
                    lu.solve_transpose(&mut h, work);
                    contract(hz, &x, &h)
                })?;
                return frequencies.iter().map(|&hz| sample(hz)).collect();
            }
            if !c.channels.is_empty() {
                return Err(error(
                    "passive Schur wire sensitivity does not support scattering channels",
                ));
            }
            let (g, cap) = c.ac_jacobians(0., bias)?;
            // Split into real and imaginary rows and negate the imaginary
            // equations. [G -wC; -wC -G] keeps the passive blocks symmetric,
            // so transpose expansion uses exactly the same interior factors.
            let flags: Vec<_> = internal.iter().copied().cycle().take(2 * n).collect();
            let rhs: Vec<_> = path
                .rhs
                .iter()
                .map(|z| z.re)
                .chain(path.rhs.iter().map(|z| -z.im))
                .collect();
            let selector: Vec<_> = path
                .selector
                .iter()
                .map(|z| z.re)
                .chain(std::iter::repeat_n(0., n))
                .collect();
            let pack = |v: &[f64]| (0..n).map(|i| Z::new(v[i], v[i + n])).collect::<Vec<_>>();
            frequencies
                .iter()
                .map(|&hz| {
                    let mut a = Matrix::new(2 * n);
                    for i in 0..n {
                        for &(j, v) in g.row(i) {
                            a.add(i, j, v);
                            a.add(i + n, j + n, -v);
                        }
                        for &(j, v) in cap.row(i) {
                            a.add(i, j + n, -v * hz * TAU);
                            a.add(i + n, j, -v * hz * TAU);
                        }
                    }
                    let (x, h) = solve(&a, &rhs, &selector, &flags, workers)?;
                    contract(hz, &pack(&x), &pack(&h))
                })
                .collect()
        })
    }
}

// Only the boundary block may contain controlled sources. For a reciprocal
// interior, h_i = A_ii^-1 (selector_i - A_ib h_b), just as for the primal.
fn solve(
    a: &Matrix,
    rhs: &[f64],
    selector: &[f64],
    internal: &[bool],
    workers: usize,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = a.dim();
    let boundary = internal.iter().filter(|&&b| !b).count();
    let mut work = vec![0.; boundary];
    if boundary == n {
        // Only unreduced DC uses Auto here. Honor an explicit passive
        // partition, including the doubled real AC system below.
        if crate::linear::partition_candidate(&Backend::Auto, a) {
            let mut lu = crate::linear::LinearLu::factor(a, &Backend::Auto, workers)?;
            return Ok((lu.solve(rhs)?, lu.solve_transpose(selector)?));
        }
        let lu = AdjointLu::factor(a)?;
        let (mut x, mut h) = (rhs.to_vec(), selector.to_vec());
        lu.solve(&mut x, &mut work)?;
        lu.solve_transpose(&mut h, &mut work)?;
        if !x.iter().chain(&h).all(|v| v.is_finite()) {
            return Err(error("non-finite DC wire solve"));
        }
        return Ok((x, h));
    }
    let mut next = [0, boundary];
    let mut matrix = Matrix::new(n);
    let order: Vec<_> = internal
        .iter()
        .map(|&b| {
            let i = &mut next[b as usize];
            *i += 1;
            *i - 1
        })
        .collect();
    let mut symmetric = true;
    for i in 0..n {
        for &(j, v) in a.row(i) {
            if v != a.get(j, i) {
                if internal[i] || internal[j] {
                    return Err(error("non-reciprocal passive interior in wire sensitivity"));
                }
                symmetric = false;
            }
            matrix.add(order[i], order[j], v);
        }
    }
    let mut block = PassiveSchur::new(matrix, Matrix::new(n), boundary, workers)?;
    let lu = AdjointLu::factor(block.h_red(0.)?)?;
    let mut apply = |b: &[f64], transpose: bool| -> Result<Vec<f64>> {
        let mut packed = vec![0.; n];
        for (&i, &v) in order.iter().zip(b) {
            packed[i] = v;
        }
        let (ports, inner) = packed.split_at(boundary);
        let mut x = if inner.iter().all(|&v| v == 0.) {
            ports.to_vec()
        } else {
            block.reduce_passive_rhs(0., ports, inner)?
        };
        if transpose {
            lu.solve_transpose(&mut x, &mut work)?;
        } else {
            lu.solve(&mut x, &mut work)?;
        }
        let expanded = block.expand_passive_endpoint(0., &x, inner)?;
        x.extend(expanded);
        Ok(order.iter().map(|&i| x[i]).collect())
    };
    // Tiny phase differences near the drive can dominate a capacitor's
    // sensitivity. Refine both solutions against the original stamp so
    // cancellation in the boundary complement does not set their accuracy.
    let mut residual = vec![0.; n];
    let mut refine = |matrix: &Matrix, b: &[f64], transpose| -> Result<Vec<f64>> {
        let mut x = apply(b, transpose)?;
        matrix.compensated_residual(&x, b, &mut residual);
        for (v, correction) in x.iter_mut().zip(apply(&residual, transpose)?) {
            *v += correction;
        }
        Ok(x)
    };
    let x = refine(a, rhs, false)?;
    let h = if symmetric {
        refine(a, selector, true)?
    } else {
        let mut transposed = Matrix::new(n);
        for i in 0..n {
            for &(j, v) in a.row(i) {
                transposed.add(j, i, v);
            }
        }
        refine(&transposed, selector, true)?
    };
    Ok((x, h))
}
