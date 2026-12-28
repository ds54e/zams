//! Distributed line binding. Ports always enter the solver in end-major order.
use crate::{scaled::Scaled, Result};
use std::collections::BTreeMap;
use zams_solve::{
    passive::{PassiveModel, RlgcLine},
    CircuitBuilder, Node, SourceLine, Tline, GROUND,
};

#[derive(Clone, Copy, PartialEq)]
pub enum Domain {
    Transient,
    Frequency,
}

#[derive(PartialEq)]
pub struct Line {
    pub name: String,
    pub pins: Vec<String>, // signals, shared return, at each end
    pub data: RlgcLine,
    pub origin: Option<SourceLine>,
}

pub fn dimension(n: f64) -> Result<usize> {
    if n.fract() != 0. || !(1.0..=4.0).contains(&n) {
        return Err("RLGC requires N from 1 through 4".into());
    }
    Ok(n as usize)
}

pub fn matrix_values(raw: &str) -> Result<Vec<&str>> {
    let inner = [('[', ']'), ('(', ')')]
        .into_iter()
        .find_map(|(a, b)| raw.strip_prefix(a)?.strip_suffix(b))
        .unwrap_or(raw);
    crate::front::comma_fields(inner)
}

pub fn physical(
    m: usize,
    length: f64,
    mut matrices: BTreeMap<String, Vec<f64>>,
    multiplier: f64,
) -> Result<RlgcLine> {
    let mut matrix = |key: &str| -> Result<Option<Vec<f64>>> {
        let Some(v) = matrices.remove(key) else {
            return Ok(None);
        };
        if v.len() == m * m {
            return Ok(Some(v));
        }
        if v.len() != m * (m + 1) / 2 {
            return Err(format!(
                "RLGC {key} requires a full or lower triangular {m} by {m} matrix"
            )
            .into());
        }
        let mut a = vec![0.; m * m];
        for i in 0..m {
            for j in 0..=i {
                a[i * m + j] = v[i * (i + 1) / 2 + j];
                a[j * m + i] = a[i * m + j];
            }
        }
        Ok(Some(a))
    };
    let mut data = RlgcLine {
        length,
        r: matrix("r")?.unwrap_or_else(|| vec![0.; m * m]),
        l: matrix("l")?.ok_or("missing RLGC inductance matrix")?,
        g: matrix("g")?.unwrap_or_else(|| vec![0.; m * m]),
        c: matrix("c")?.ok_or("missing RLGC capacitance matrix")?,
        rs: matrix("rs")?,
        gd: matrix("gd")?,
    };
    if let Some(key) = matrices.keys().next() {
        return Err(format!("unsupported RLGC parameter {key}").into());
    }
    // Parallel copies share voltage and split current. Scale complete
    // per-unit-length matrices before either realization so mutual and
    // dispersive terms see the same multiplier as the diagonal terms.
    if multiplier != 1. {
        for value in data
            .r
            .iter_mut()
            .chain(&mut data.l)
            .chain(data.rs.iter_mut().flatten())
        {
            *value /= multiplier;
        }
        for value in data
            .g
            .iter_mut()
            .chain(&mut data.c)
            .chain(data.gd.iter_mut().flatten())
        {
            *value *= multiplier;
        }
    }
    Ok(data)
}

impl Line {
    pub fn lossy(&self) -> bool {
        let d = &self.data;
        d.r.iter()
            .chain(&d.g)
            .chain(d.rs.iter().flatten())
            .chain(d.gd.iter().flatten())
            .any(|&v| v != 0.)
    }

    pub fn stamp(
        &self,
        b: &mut CircuitBuilder,
        domain: Domain,
        channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
    ) -> Result<()> {
        let d = &self.data;
        let m = self.pins.len() / 2 - 1;
        let mut ports = Vec::with_capacity(2 * m);
        for end in self.pins.chunks_exact(m + 1) {
            let reference = b.node_at(&end[m], self.origin.as_ref());
            ports.extend(
                end[..m]
                    .iter()
                    .map(|p| (b.node_at(p, self.origin.as_ref()), reference)),
            );
        }
        if domain == Domain::Frequency {
            let model = PassiveModel::from_rlgc_frequency(d, 50., None)?;
            let ports: Vec<_> = ports.into_iter().map(|(p, n)| (p, n, 50.)).collect();
            crate::rf::stamp_channel(b, ports, model.into(), &self.name, channels)?;
            return Ok(());
        }
        if self.lossy() {
            d.transient_model(None)?.stamp(b, &ports)?;
        } else if m == 1 {
            // Z1 selects its exact native Branin realization for scalar LC.
            PassiveModel::from_rlgc(d, 50., &[0., 1.], 0)?.stamp(b, &ports)?;
        } else {
            d.scattering(0., 50.)?; // Validate symmetry, definiteness and length using Z1.
            modal(b, &ports, d)?;
        }
        Ok(())
    }
}

type Matrix = [[f64; 4]; 4];

// Cyclic Jacobi rotations of a real symmetric matrix. Accumulate eigenvectors
// as columns. Pair-relative stopping preserves accuracy for slower modes.
fn diagonalize(mut a: Matrix, m: usize) -> Result<([f64; 4], Matrix)> {
    let mut q = [[0.; 4]; 4];
    for (i, row) in q.iter_mut().enumerate() {
        row[i] = 1.;
    }
    for _ in 0..64 {
        let mut rotated = false;
        for p in 0..m {
            for r in p + 1..m {
                let x = a[p][r];
                if x.abs() <= f64::EPSILON * a[p][p].abs().sqrt() * a[r][r].abs().sqrt() {
                    continue;
                }
                let h = (a[r][r] - a[p][p]) / 2.;
                let t = x / (h + h.hypot(x).copysign(h));
                let c = 1. / t.hypot(1.);
                let s = t * c;
                a[p][p] -= t * x;
                a[r][r] += t * x;
                a[p][r] = 0.;
                a[r][p] = 0.;
                for k in 0..m {
                    if k != p && k != r {
                        let (u, v) = (a[k][p], a[k][r]);
                        a[k][p] = c * u - s * v;
                        a[k][r] = s * u + c * v;
                        a[p][k] = a[k][p];
                        a[r][k] = a[k][r];
                    }
                    let (u, v) = (q[k][p], q[k][r]);
                    q[k][p] = c * u - s * v;
                    q[k][r] = s * u + c * v;
                }
                rotated = true;
            }
        }
        if !rotated {
            let mut order: [usize; 4] = std::array::from_fn(|i| i);
            order[..m].sort_by(|&i, &j| a[i][i].total_cmp(&a[j][j]));
            let mut lambda = order.map(|i| a[i][i]);
            if lambda[..m].iter().any(|v| !v.is_finite() || *v <= 0.) {
                return Err("unrepresentable RLGC modal eigenvalue".into());
            }
            // A repeated eigenvalue has one physical delay. Avoid splitting
            // its wavefront into separate events on account of roundoff.
            let mut first = 0;
            while first < m {
                let mut end = first + 1;
                while end < m && lambda[end] - lambda[first] <= 64. * f64::EPSILON * lambda[end] {
                    end += 1;
                }
                let mean = lambda[first]
                    + lambda[first..end]
                        .iter()
                        .map(|v| (v - lambda[first]) / (end - first) as f64)
                        .sum::<f64>();
                lambda[first..end].fill(mean);
                first = end;
            }
            return Ok((lambda, q.map(|row| order.map(|i| row[i]))));
        }
    }
    Err("RLGC modal eigensolver did not converge".into())
}

fn modal(b: &mut CircuitBuilder, ports: &[(Node, Node)], d: &RlgcLine) -> Result<()> {
    let m = ports.len() / 2;
    // Factor C = D G G^T D with D_ii = sqrt(C_ii). Equilibrating the
    // diagonals before Cholesky also handles conductors in different scales.
    let cap_root: Vec<_> = (0..m).map(|i| d.c[i * m + i].sqrt()).collect();
    let slowness = (0..m)
        .map(|i| d.l[i * m + i].sqrt() * cap_root[i])
        .fold(0., f64::max);
    let mut gamma = [[0.; 4]; 4];
    let mut inductance = [[0.; 4]; 4];
    for i in 0..m {
        for j in 0..m {
            // D L D / slowness^2. Accumulate exponents separately so that
            // representable scaled products do not overflow or underflow.
            inductance[i][j] = Scaled::new(d.l[i * m + j])
                .mul(Scaled::new(cap_root[i]))
                .mul(Scaled::new(cap_root[j]))
                .div(Scaled::new(slowness))
                .div(Scaled::new(slowness))
                .value();
        }
    }
    for i in 0..m {
        for j in 0..=i {
            let x = Scaled::new(d.c[i * m + j])
                .div(Scaled::new(cap_root[i]))
                .div(Scaled::new(cap_root[j]))
                .value()
                - (0..j).map(|k| gamma[i][k] * gamma[j][k]).sum::<f64>();
            gamma[i][j] = if i == j { x.sqrt() } else { x / gamma[j][j] };
        }
    }
    let mut a = [[0.; 4]; 4];
    for i in 0..m {
        for j in 0..=i {
            for k in i..m {
                for h in j..m {
                    a[i][j] += gamma[k][i] * inductance[k][h] * gamma[h][j];
                }
            }
            a[j][i] = a[i][j];
        }
    }
    let (lambda, q) = diagonalize(a, m)?;
    for mode in 0..m {
        // B = D G Q with unit-length columns. u = B^T v and I = B i
        // preserve instantaneous power. Normalization keeps transformer turns
        // near unity and leaves the modal Tline impedance in physical ohms.
        let turns: Vec<f64> = (0..m)
            .map(|i| cap_root[i] * (0..=i).map(|j| gamma[i][j] * q[j][mode]).sum::<f64>())
            .collect();
        let norm = turns.iter().fold(0_f64, |s, &x| s.hypot(x));
        let ends = [0, m].map(|start| {
            let u = b.aux_unknown();
            let i = b.aux_unknown();
            b.vccs(u, GROUND, i, GROUND, -1.);
            b.vccs(i, GROUND, u, GROUND, -1.);
            for (&t, &(p, n)) in turns.iter().zip(&ports[start..]) {
                b.vccs(p, n, i, GROUND, t / norm);
                b.vccs(i, GROUND, p, n, t / norm);
            }
            u
        });
        let delay_per_length = Scaled::new(slowness).mul(Scaled::new(lambda[mode].sqrt()));
        b.tline(Tline {
            p1: ends[0],
            n1: GROUND,
            p2: ends[1],
            n2: GROUND,
            z0: delay_per_length
                .div(Scaled::new(norm))
                .div(Scaled::new(norm))
                .value(),
            td: delay_per_length.mul(Scaled::new(d.length)).value(),
        })?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn modal_network_matches_redheffer_for_noncommuting_matrices() -> Result<()> {
        for m in 1..=4 {
            let matrix = |base, mutual| {
                (0..m * m)
                    .map(|ij| {
                        let (i, j) = (ij / m, ij % m);
                        if i == j {
                            base * (1. + 0.2 * i as f64)
                        } else {
                            mutual * (1 + i + j) as f64
                        }
                    })
                    .collect()
            };
            let d = RlgcLine {
                length: 0.32,
                l: matrix(260e-9, 12e-9),
                c: matrix(100e-12, -3e-12),
                r: vec![0.; m * m],
                g: vec![0.; m * m],
                rs: None,
                gd: None,
            };
            let mut b = CircuitBuilder::new();
            let mut pins = vec![];
            for end in ["near", "far"] {
                let ret = format!("{end}_return");
                let reference = b.node(&ret);
                b.resistor(reference, GROUND, 75.);
                for i in 0..m {
                    let name = format!("{end}{i}");
                    let p = b.node(&name);
                    b.rf_port(p, reference, 50., 0.)?;
                    pins.push(name);
                }
                pins.push(ret);
            }
            let line = Line {
                name: "test".into(),
                pins,
                origin: None,
                data: d,
            };
            line.stamp(&mut b, Domain::Transient, None)?;
            for point in b
                .build()?
                .port_sweep(&[1e6, 3.3e8, 2.4e9], &zams_solve::linear::Backend::Auto)?
            {
                let exact = line.data.scattering(point.frequency_hz, 50.)?;
                for (s, target) in point.s.iter().flatten().zip(exact) {
                    assert!(
                        (*s - target).abs() <= 1e-9,
                        "M={m} {} Hz: {s:?} vs {target:?}",
                        point.frequency_hz
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cluster_only_indistinguishable_delays() -> Result<()> {
        let mut a = [[0.; 4]; 4];
        for (i, ulps) in [180, 33, 0, 17].into_iter().enumerate() {
            a[i][i] = 1. + f64::EPSILON * f64::from(ulps);
        }
        let (v, _) = diagonalize(a, 4)?;
        assert_eq!(v[0], v[1]);
        assert_eq!(v[1], v[2]);
        assert!(v[2] < v[3]);
        Ok(())
    }
}
