//! Floquet test on the supplied Fourier orbit. Propagate charge perturbations
//! so algebraic voltages and branch currents do not introduce unit multipliers.
use super::{Circuit, Jacobian, Z};
use crate::{
    adjoint::step_linearize, error, passive::eigen, sparse_lu::SparseLuBackend, Node, Result,
    GROUND,
};
use std::collections::BTreeMap;

struct WavePort {
    input: Node,
    launch: Vec<(Node, f64)>,
    group: usize,
}

fn wave_ports(c: &Circuit) -> Result<Vec<WavePort>> {
    let mut ports = BTreeMap::new();
    c.core.for_each_delay_stamp(|_, stamp| {
        for &(row, col, gain) in stamp {
            if col != GROUND {
                ports
                    .entry(row.0)
                    .or_insert_with(Vec::new)
                    .push((col, gain));
            }
        }
        Ok(())
    })?;
    // Each directional delay acts independently. A passive scattering
    // channel may mix all its ports, but its total power gain is at most one.
    let mut ports: Vec<_> = ports
        .into_iter()
        .enumerate()
        .map(|(group, (row, launch))| WavePort {
            input: Node(row),
            launch,
            group,
        })
        .collect();
    let delay_count = ports.len();
    for (index, channel) in c.channels.iter().enumerate() {
        ports.extend(channel.waves.iter().map(|&wave| WavePort {
            input: wave,
            launch: vec![(wave, 1.)],
            group: delay_count + index,
        }));
    }
    Ok(ports)
}

// For each independent propagation operator, bound its incident L2 norm in
// terms of the emitted norms. If a power of this nonnegative gain matrix
// contracts, a cascade is stable even with unity gain at an internal junction.
fn wave_contraction(bound: &[Vec<f64>]) -> bool {
    let mut gain = vec![1.; bound.len()];
    for _ in 0..=bound.len() {
        gain = bound
            .iter()
            .map(|row| row.iter().zip(&gain).map(|(a, b)| a * b).sum())
            .collect();
        if gain.iter().all(|&g| g < 1. - 1e-12) {
            return true;
        }
    }
    false
}

// With the remote waves disconnected, d(delta q)/dt = -G delta x,
// delta q = C delta x. A backward Euler step in charge coordinates is
// B = alpha C (G + alpha C)^-1. Only rows that ever store charge are needed.
fn radius(samples: &[Jacobian], f0: f64, ports: &[WavePort]) -> Result<f64> {
    let dim = samples[0].0.dim();
    let rows: Vec<_> = (0..dim)
        .filter(|&i| {
            samples
                .iter()
                .any(|(_, c)| c.row(i).iter().any(|&(_, v)| v != 0.))
        })
        .collect();
    if rows.is_empty() && ports.is_empty() {
        return Ok(0.);
    }
    let n = rows.len();
    let alpha = samples.len() as f64 * f0;
    let mut phi = vec![vec![0.; n]; n];
    for (i, col) in phi.iter_mut().enumerate() {
        col[i] = 1.;
    }
    let mut rhs = vec![0.; dim];
    let mut work = rhs.clone();
    let groups = ports.last().map_or(0, |p| p.group + 1);
    let mut bound = vec![vec![0_f64; groups]; groups];
    let mut directly_contractive = true;
    for (g, c) in samples {
        let lu = step_linearize(g, c, alpha, &[])?;
        // Delays have unit gain and the passive channels are contractive.
        // If incoming waves excite no charge and the instantaneous return
        // gain is strictly contractive, closing those loops preserves stability.
        // Otherwise this local DAE cannot certify the distributed modes.
        let mut returns = vec![Z::default(); ports.len().pow(2)];
        for (j, port) in ports.iter().enumerate() {
            rhs.fill(0.);
            rhs[port.input.0] = 1.;
            lu.solve(&mut rhs, &mut work);
            if c.product(&rhs).iter().any(|&q| q != 0.) {
                return Err(error(
                    "HB PNoise Floquet stability undecidable for dynamic wave feedback",
                ));
            }
            for (i, output) in ports.iter().enumerate() {
                returns[i * ports.len() + j].re =
                    output.launch.iter().map(|(p, gain)| rhs[p.0] * gain).sum();
            }
        }
        if returns.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite HB PNoise wave response"));
        }
        if !ports.is_empty() {
            directly_contractive &= crate::passive::sigma(&returns, ports.len()) < 1. - 1e-12;
            // The Frobenius norm bounds each block's induced power-wave gain.
            // Take the maximum over the orbit before composing delayed blocks.
            let mut blocks = vec![vec![0_f64; groups]; groups];
            for (row, out) in returns.chunks_exact(ports.len()).zip(ports) {
                for (v, input) in row.iter().zip(ports) {
                    let norm = &mut blocks[out.group][input.group];
                    *norm = norm.hypot(v.re);
                }
            }
            for (peak, sample) in bound.iter_mut().flatten().zip(blocks.iter().flatten()) {
                *peak = peak.max(*sample);
            }
        }

        let mut step = vec![vec![Z::default(); n]; n];
        for (j, &row) in rows.iter().enumerate() {
            rhs.fill(0.);
            rhs[row] = alpha;
            lu.solve(&mut rhs, &mut work);
            for (i, &r) in rows.iter().enumerate() {
                step[i][j].re = c.row(r).iter().map(|&(col, v)| v * rhs[col]).sum();
            }
        }
        if step.iter().flatten().any(|z| !z.is_finite()) {
            return Err(error("non-finite HB PNoise variational step"));
        }
        // A stiff growing pole s can be damped by backward Euler. For its
        // frozen step eigenvalue z = 1/(1-s/alpha), Re(s)>=0 corresponds
        // to |z|²>=Re(z). Reject unresolved growing or oscillatory modes.
        // Exact zeros represent algebraic constraints.
        if eigen(step.clone())?.into_iter().any(|z| {
            z != Z::default()
                && (!z.is_finite()
                    || ((z - Z::new(1., 0.)).norm2() * samples.len() as f64 > 0.25
                        && z.norm2() >= z.re - 32. * f64::EPSILON * z.abs()))
        }) {
            return Err(error(
                "HB PNoise Floquet stability undecidable for an unresolved non-decaying mode",
            ));
        }
        for col in &mut phi {
            let next = step
                .iter()
                .map(|r| r.iter().zip(col.iter()).map(|(a, b)| a.re * b).sum())
                .collect();
            *col = next;
        }
    }
    if !directly_contractive && !wave_contraction(&bound) {
        return Err(error(
            "HB PNoise Floquet stability undecidable for wave feedback",
        ));
    }
    let matrix: Vec<Vec<_>> = (0..n)
        .map(|i| phi.iter().map(|col| Z::new(col[i], 0.)).collect())
        .collect();
    if matrix.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite HB PNoise monodromy"));
    }
    let mut radius = 0_f64;
    for mu in eigen(matrix)? {
        if !mu.is_finite() {
            return Err(error("non-finite HB PNoise Floquet multiplier"));
        }
        radius = radius.max(mu.abs());
    }
    Ok(radius)
}

pub(super) fn check(c: &Circuit, fine: &[Jacobian], coarse: &[Jacobian], f0: f64) -> Result<()> {
    let ports = wave_ports(c)?;
    let fine_radius = radius(fine, f0, &ports)?;
    let coarse_radius = radius(coarse, f0, &ports)?;
    let tol = 8. * f64::EPSILON * fine.len() as f64;
    if fine_radius > 1. + tol {
        return Err(error(
            "HB PNoise requires a stable orbit with all Floquet multipliers inside the unit circle",
        ));
    }
    // Compare the stability margin against the observed first-order mesh
    // error. Fail closed when refinement does not resolve the unit circle.
    if 1. - fine_radius <= tol + (fine_radius - coarse_radius).abs() {
        return Err(error(
            "HB PNoise Floquet stability is numerically undecidable near the unit circle",
        ));
    }
    Ok(())
}
