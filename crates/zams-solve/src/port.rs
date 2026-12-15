//! Real-reference power waves at differential RF ports.
use super::{
    noise_weight, value, wave_transfer, Circuit, Node, Result, GROUND, ONE, SWEEP_CHUNKS, Z,
};
use crate::error;
use crate::linear::Backend;
use crate::sparse_lu::{NoiseFactor, SparseLuBackend};

type Matrix = Vec<Vec<Z>>;

/// One frequency of DUT parameters. Matrices are indexed `[output][input]` in
/// builder registration order. Noise entries (i, j) use `E[x_i conj(x_j)]`.
#[derive(Clone, Debug)]
pub struct PortPoint {
    pub frequency_hz: f64,
    /// Power-wave scattering parameters with real, per-port reference impedances.
    pub s: Vec<Vec<Z>>,
    /// Admittance in siemens, or `None` for a numerically singular voltage basis.
    pub y: Option<Vec<Vec<Z>>>,
    /// Impedance in ohms, or `None` for a numerically singular current basis.
    pub z: Option<Vec<Vec<Z>>>,
    /// One-sided outgoing noise-wave covariance with matched terminations (W/Hz).
    pub c_b: Vec<Vec<Z>>,
    /// Short-circuit current covariance (A²/Hz), available when Y is defined.
    pub c_y: Option<Vec<Vec<Z>>>,
}

fn zeros(n: usize) -> Matrix {
    vec![vec![Z::default(); n]; n]
}

fn dot(row: &[Z], column: &[Z]) -> Z {
    row.iter()
        .zip(column)
        .fold(Z::default(), |s, (&a, &b)| s + a * b)
}

// These are small port-coordinate transforms, independent of the MNA factors.
// For I - V, account for roundoff from subtracting the incident wave.
fn inverse(mut a: Matrix, roundoff_scale: f64) -> Option<Matrix> {
    let n = a.len();
    let scale = a
        .iter()
        .flatten()
        .map(|v| v.abs())
        .fold(roundoff_scale, f64::max);
    let tol = 64. * f64::EPSILON * n as f64 * scale;
    let mut inv = zeros(n);
    for (i, row) in inv.iter_mut().enumerate() {
        row[i] = ONE;
    }
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        let pivot = a[p][k];
        if pivot.abs() <= tol {
            return None;
        }
        a.swap(k, p);
        inv.swap(k, p);
        for v in a[k][k + 1..].iter_mut().chain(&mut inv[k]) {
            *v = *v / pivot;
        }
        // The pivot column and earlier columns are no longer needed.
        for i in (0..n).filter(|&i| i != k) {
            let factor = a[i][k];
            for j in k + 1..n {
                let term = factor * a[k][j];
                a[i][j] -= term;
            }
            for j in 0..n {
                let term = factor * inv[k][j];
                inv[i][j] -= term;
            }
        }
    }
    Some(inv)
}

// L * R with a diagonal physical-unit scale applied on both sides.
fn parameter(left: &Matrix, right: &Matrix, scale: &[f64]) -> Matrix {
    left.iter()
        .enumerate()
        .map(|(i, row)| {
            (0..row.len())
                .map(|j| {
                    row.iter()
                        .zip(right)
                        .fold(Z::default(), |s, (&v, r)| s + v * r[j])
                        * scale[i]
                        * scale[j]
                })
                .collect()
        })
        .collect()
}

fn inject(rhs: &mut [Z], p: Node, n: Node, gain: f64) {
    if p != GROUND {
        rhs[p.0].re += gain;
    }
    if n != GROUND {
        rhs[n.0].re -= gain;
    }
}

fn outer_sum(c: &mut Matrix, t: &[Z]) {
    for (i, &v) in t.iter().enumerate() {
        for (sum, &u) in c[i][..=i].iter_mut().zip(t) {
            *sum += v * u.conj();
        }
    }
}

fn complete_covariance(c: &mut Matrix) {
    for i in 0..c.len() {
        for j in 0..i {
            c[j][i] = c[i][j].conj();
        }
    }
}

impl Circuit {
    /// Sweep all registered RF ports using up to 20 frequency workers.
    pub fn port_sweep(&self, frequencies: &[f64], backend: &Backend) -> Result<Vec<PortPoint>> {
        self.port_sweep_with_workers(frequencies, SWEEP_CHUNKS, backend)
    }

    /// Return one point per positive frequency, preserving the input order.
    /// At each frequency all port excitations and adjoints share the terminated
    /// circuit's numeric factors. A singular port-coordinate conversion (e.g.
    /// open-circuit Z) leaves the other representations available.
    pub fn port_sweep_with_workers(
        &self,
        frequencies: &[f64],
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<PortPoint>> {
        self.port_sweep_noise(frequencies, workers, false, backend)
    }

    /// Opt in to native BSIM4 and junction flicker. As in ngspice-47 .sp,
    /// explicit Verilog-A and behavioral noise injections always apply.
    pub fn port_sweep_noise(
        &self,
        frequencies: &[f64],
        workers: usize,
        flicker: bool,
        backend: &Backend,
    ) -> Result<Vec<PortPoint>> {
        if self.core.rf_ports.is_empty() || frequencies.is_empty() {
            return Err(error("RF sweep requires ports and frequencies"));
        }
        self.validate_noise_sweep(frequencies, workers)?;
        self.with_lti(backend, |c, bias, matrix| {
            let sources = c.bias_sources(bias, None, flicker)?;
            let mut points = Vec::with_capacity(frequencies.len());
            let mut sweep = matrix.frequency_sweep(workers)?;
            let chunk_len = c.noise_chunk_len();
            for chunk in frequencies.chunks(chunk_len) {
                // Only native noise tapes require a strictly increasing grid.
                // Keep the matrix sweep in caller order, including repeats.
                let sorted =
                    (chunk_len != usize::MAX && !chunk.is_sorted_by(|a, b| a < b)).then(|| {
                        let mut grid = chunk.to_vec();
                        grid.sort_unstable_by(f64::total_cmp);
                        grid.dedup();
                        grid
                    });
                let tapes =
                    c.record_noise_tapes(bias, sorted.as_deref().unwrap_or(chunk), workers)?;
                let rows: Vec<_> = tapes
                    .iter()
                    .flat_map(|t| {
                        t.sources().iter().enumerate().map(move |(i, (_, p, n))| {
                            (
                                c.noise_tape_row(*p),
                                c.noise_tape_row(*n),
                                flicker || t.model_flicker != Some(i),
                            )
                        })
                    })
                    .collect();
                points.extend(
                    sweep.indexed_sweep(chunk, |index, hz, lu, work, scattering| {
                        let builtin = sources.iter().map(|s| Ok((s.p, s.n, s.density(hz)?)));
                        let tape_index = sorted.as_ref().map_or(index, |grid| {
                            grid.partition_point(|&frequency| frequency < hz)
                        });
                        // Each descriptor source drives its equation pair once. For
                        // PSP103 the AC matrix itself transfers the internal NOII flow.
                        let native = rows
                            .iter()
                            .zip(tapes.iter().flat_map(|t| t.densities(tape_index).unwrap()))
                            .filter_map(|(&(p, n, include), &density)| {
                                include.then_some(Ok((p, n, density)))
                            });
                        c.port_point(
                            hz,
                            matrix.noise_factor(lu, hz),
                            work,
                            builtin.chain(native),
                            tapes.iter().filter_map(|t| t.drain_gate),
                            scattering,
                        )
                    })?,
                );
            }
            Ok(points)
        })
    }

    fn port_point(
        &self,
        hz: f64,
        factor: NoiseFactor<'_>,
        work: &mut [Z],
        sources: impl Iterator<Item = Result<(Node, Node, f64)>>,
        pairs: impl Iterator<Item = zams_osdi::DrainGate>,
        scattering: &[Vec<Z>],
    ) -> Result<PortPoint> {
        let ports = &self.core.rf_ports;
        let n = ports.len();
        let roots: Vec<_> = ports.iter().map(|p| p.z0.sqrt()).collect();
        let inv_roots: Vec<_> = ports.iter().map(|p| p.inv_root()).collect();
        let mut v = zeros(n);
        let mut adjoints = Vec::with_capacity(n);
        let mut x = vec![Z::default(); work.len()];
        for (j, port) in ports.iter().enumerate() {
            // Unit normalized Norton current corresponds to an incident wave of 1/2.
            x.fill(Z::default());
            inject(
                &mut x,
                self.residual_row(port.p),
                self.residual_row(port.n),
                inv_roots[j],
            );
            factor.lu.solve(&mut x, work);
            for (i, out) in ports.iter().enumerate() {
                v[i][j] = (value(&x, out.p) - value(&x, out.n)) * inv_roots[i];
            }

            // Bilinear transpose gives the complex transfer directly. Conjugation
            // belongs on the second output in the spectral outer product.
            let mut h = vec![Z::default(); work.len()];
            inject(&mut h, port.p, port.n, inv_roots[j]);
            adjoints.push(factor.refined_adjoint(&h, work)?);
        }
        let mut current = zeros(n);
        let mut s = zeros(n);
        for i in 0..n {
            for j in 0..n {
                let incident = Z::new(f64::from(i == j), 0.);
                current[i][j] = incident - v[i][j];
                s[i][j] = v[i][j] - current[i][j];
            }
        }
        let inv_v = inverse(v.clone(), 0.);
        let y = inv_v.as_ref().map(|a| parameter(&current, a, &inv_roots));
        let z = inverse(current, 1.).map(|a| parameter(&v, &a, &roots));
        let mut c_b = zeros(n);
        let mut c_y = inv_v.as_ref().map(|_| zeros(n));
        let mut b = vec![Z::default(); n];
        let mut isc = b.clone();
        let mut accumulate = |b: &[Z]| {
            outer_sum(&mut c_b, b);
            if let (Some(a), Some(c)) = (&inv_v, &mut c_y) {
                // The short-circuit current is R^(-1/2) V^(-1) b, up to
                // a common sign that cancels in its covariance.
                for (i, row) in a.iter().enumerate() {
                    isc[i] = dot(row, b) * inv_roots[i];
                }
                outer_sum(c, &isc);
            }
        };
        for source in sources {
            let (p, m, density) = source?;
            let amplitude = density.sqrt();
            for (out, h) in b.iter_mut().zip(&adjoints) {
                *out = noise_weight(h, p).difference(noise_weight(h, m)) * amplitude;
            }
            accumulate(&b);
        }
        for pair in pairs {
            for (out, h) in b.iter_mut().zip(&adjoints) {
                *out = self.pair_transfer(pair, h, hz);
            }
            accumulate(&b);
        }
        for (channel, s) in self.channels.iter().zip(scattering) {
            for mode in channel.noise_modes(s, self.core.temperature)? {
                for (out, h) in b.iter_mut().zip(&adjoints) {
                    *out = wave_transfer(h, &channel.waves, &mode);
                }
                accumulate(&b);
            }
        }
        complete_covariance(&mut c_b);
        if let Some(c) = &mut c_y {
            complete_covariance(c);
        }
        if [Some(&s), y.as_ref(), z.as_ref(), Some(&c_b), c_y.as_ref()]
            .into_iter()
            .flatten()
            .any(|matrix| matrix.iter().flatten().any(|v| !v.is_finite()))
        {
            return Err(error(format!("non-finite RF port response at {hz} Hz")));
        }
        Ok(PortPoint {
            frequency_hz: hz,
            s,
            y,
            z,
            c_b,
            c_y,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{mock_fixture, CircuitBuilder};

    #[test]
    fn osdi_port_sweep_preserves_unsorted_and_repeated_frequencies() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        // The compatibility fixture exposes the resistor's 1/f noise source.
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock("compat"))? };
        let p = builder.node("p");
        builder.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        builder.rf_port(p, GROUND, 50., 0.)?;
        let circuit = builder.build()?;
        let low = circuit.port_sweep(&[1.0], &Backend::Auto)?;
        let high = circuit.port_sweep(&[1e6], &Backend::Auto)?;
        assert!(low[0].c_b[0][0].re > high[0].c_b[0][0].re);

        let bits = |point: &PortPoint| {
            let matrices = [
                &point.s,
                point.y.as_ref().unwrap(),
                point.z.as_ref().unwrap(),
                &point.c_b,
                point.c_y.as_ref().unwrap(),
            ];
            let values = matrices.map(|m| [m[0][0].re.to_bits(), m[0][0].im.to_bits()]);
            (point.frequency_hz.to_bits(), values)
        };
        let grid = [1e6, 1.0, 1.0];
        let expected = [bits(&high[0]), bits(&low[0]), bits(&low[0])];
        for points in [
            circuit.port_sweep_with_workers(&grid, 1, &Backend::Auto)?,
            circuit.port_sweep(&grid, &Backend::Auto)?,
        ] {
            assert_eq!(points.iter().map(bits).collect::<Vec<_>>(), expected);
        }
        Ok(())
    }
}
