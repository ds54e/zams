//! Real-reference power waves at differential RF ports.
use super::{
    noise_weight, value, wave_transfer, Circuit, ComplexSum, FrozenMatrix, Node, Result, SweepLane,
    GROUND, ONE, SWEEP_CHUNKS, Z,
};
use crate::error;
use crate::linear::Backend;
use crate::sparse_lu::{NoiseAdjointScratch, SparseLuBackend};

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

// The port basis and MNA dimension are fixed for the entire sweep. Only
// the matrices returned in PortPoint need independent storage per frequency.
pub(super) struct PortScratch {
    roots: Vec<f64>,
    inv_roots: Vec<f64>,
    rhs: Vec<Z>,
    noise: NoiseAdjointScratch,
    adjoints: Vec<Vec<ComplexSum>>,
    v: Matrix,
    current: Matrix,
    elimination: Matrix,
    inv_v: Matrix,
    b: Vec<Z>,
    isc: Vec<Z>,
}

impl PortScratch {
    fn new(circuit: &Circuit, dim: usize) -> Self {
        let ports = &circuit.core.rf_ports;
        let n = ports.len();
        Self {
            roots: ports.iter().map(|p| p.z0.sqrt()).collect(),
            inv_roots: ports.iter().map(|p| p.inv_root()).collect(),
            rhs: vec![Z::default(); dim],
            noise: NoiseAdjointScratch::new(dim),
            adjoints: vec![vec![ComplexSum::default(); dim]; n],
            v: zeros(n),
            current: zeros(n),
            elimination: zeros(n),
            inv_v: zeros(n),
            b: vec![Z::default(); n],
            isc: vec![Z::default(); n],
        }
    }
}

fn dot(row: &[Z], column: &[Z]) -> Z {
    row.iter()
        .zip(column)
        .fold(Z::default(), |s, (&a, &b)| s + a * b)
}

// These are small port-coordinate transforms, independent of the MNA factors.
// For I - V, account for roundoff from subtracting the incident wave.
fn inverse(a: &mut Matrix, inv: &mut Matrix, roundoff_scale: f64) -> bool {
    let n = a.len();
    let scale = a
        .iter()
        .flatten()
        .map(|v| v.abs())
        .fold(roundoff_scale, f64::max);
    let tol = 64. * f64::EPSILON * n as f64 * scale;
    for (i, row) in inv.iter_mut().enumerate() {
        row.fill(Z::default());
        row[i] = ONE;
    }
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        let pivot = a[p][k];
        if pivot.abs() <= tol {
            return false;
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
    true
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
        self.map_port_noise::<false, _>(frequencies, workers, flicker, backend, |p, _| p)
    }

    /// S parameters and the two reflection margins 1 - |Sii|². Near total
    /// reflection the margins retain information lost in the rounded waves.
    /// With noise disabled, only S and the margins are computed.
    pub fn two_port_sweep(
        &self,
        frequencies: &[f64],
        workers: usize,
        noise: bool,
        backend: &Backend,
    ) -> Result<Vec<(PortPoint, [f64; 2])>> {
        if self.core.rf_ports.len() != 2 || frequencies.is_empty() {
            return Err(error("two-port sweep requires two ports and frequencies"));
        }
        if noise {
            return self
                .map_port_noise::<true, _>(frequencies, workers, false, backend, |p, m| (p, m));
        }
        if frequencies
            .iter()
            .any(|f| !f.is_finite() || *f < 0. || f.is_subnormal())
        {
            return Err(error("invalid two-port sweep frequency"));
        }
        self.with_lti(backend, |c, _, matrix| {
            matrix.frequency_sweep(workers)?.run(
                frequencies,
                || Ok(()),
                |_, _, hz, lane| {
                    c.port_point::<false, true>(
                        hz,
                        &matrix,
                        lane,
                        std::iter::empty(),
                        std::iter::empty(),
                    )
                },
            )
        })
    }

    fn map_port_noise<const MARGINS: bool, T: Send>(
        &self,
        frequencies: &[f64],
        workers: usize,
        flicker: bool,
        backend: &Backend,
        project: impl Fn(PortPoint, [f64; 2]) -> T + Sync,
    ) -> Result<Vec<T>> {
        self.reject_osdi_delay()?;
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
                points.extend(sweep.run(
                    chunk,
                    || Ok(()),
                    |_, index, hz, lane| {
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
                        let (point, margins) = c.port_point::<true, MARGINS>(
                            hz,
                            &matrix,
                            lane,
                            builtin.chain(native),
                            tapes.iter().filter_map(|t| t.drain_gate),
                        )?;
                        Ok(project(point, margins))
                    },
                )?);
            }
            Ok(points)
        })
    }

    // The adjoint drive is 1/sqrt(Z0), so the incident power is 1/4.
    // In a reciprocal RLC network the adjoint voltages are also the driven
    // voltages. Sum only real losses, including the other matched load.
    // Neither reactive branches nor the driving termination dissipate DUT power.
    fn reflection_margin(&self, j: usize, h: &[ComplexSum]) -> f64 {
        let port = self.core.rf_ports[j];
        if self.core.passive_rlc && self.switches.is_empty() && self.core.shorts.is_empty() {
            let losses = self.core.resistors.iter().copied().chain(
                self.core
                    .rf_ports
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != j)
                    .map(|(_, p)| (p.p, p.n, p.z0)),
            );
            return 4.
                * losses
                    .map(|(p, n, r)| {
                        let drop = noise_weight(h, p).difference(noise_weight(h, n));
                        drop.power().weighted(r.recip()).value()
                    })
                    .sum::<f64>();
        }

        // Even for a nonreciprocal DUT the diagonal transfer is unchanged
        // by transposition. Use the stamped conductance and keep both words
        // until after forming the signed real power V * conj(I_in).
        let mut voltage = ComplexSum::default();
        voltage.add_scaled(noise_weight(h, self.residual_row(port.p)), ONE);
        voltage.add_scaled(noise_weight(h, self.residual_row(port.n)), ONE * -1.);
        let mut current = ComplexSum::from(ONE * port.inv_root());
        current.add_scaled(voltage, ONE * -port.z0.recip());
        4. * voltage.real_inner(current)
    }

    fn port_point<const NOISE: bool, const MARGINS: bool>(
        &self,
        hz: f64,
        matrix: &FrozenMatrix,
        lane: &mut SweepLane,
        sources: impl Iterator<Item = Result<(Node, Node, f64)>>,
        pairs: impl Iterator<Item = zams_osdi::DrainGate>,
    ) -> Result<(PortPoint, [f64; 2])> {
        let mut margins = [0.; 2];
        let ports = &self.core.rf_ports;
        let n = ports.len();
        let SweepLane {
            lu,
            work,
            scattering,
            port,
            ..
        } = lane;
        let PortScratch {
            roots,
            inv_roots,
            rhs,
            noise,
            adjoints,
            v,
            current,
            elimination,
            inv_v,
            b,
            isc,
        } = port
            .get_or_insert_with(|| Box::new(PortScratch::new(self, work.len())))
            .as_mut();
        for (j, port) in ports.iter().enumerate() {
            // Preserve the AC unit-current drive and normalization order
            // for noise-disabled sweeps, including selected port subsets.
            // Noise sweeps drive a normalized incident wave of 1/2.
            rhs.fill(Z::default());
            inject(
                rhs,
                self.residual_row(port.p),
                self.residual_row(port.n),
                if NOISE { inv_roots[j] } else { 1. },
            );
            lu.solve(rhs, work);
            for (i, out) in ports.iter().enumerate() {
                let drop = value(rhs, out.p) - value(rhs, out.n);
                let normalized = if NOISE { drop } else { drop * inv_roots[j] };
                v[i][j] = normalized * inv_roots[i];
            }

            // Refine before cancellation costs more than five decimal
            // digits, even when the LU pivots themselves are well scaled.
            if MARGINS {
                let u = ComplexSum::from(v[j][j]);
                let mut i = ComplexSum::from(ONE);
                i.add(v[j][j] * -1.);
                margins[j] = 4. * u.real_inner(i);
            }
            let refine = MARGINS && margins[j].abs() < 1e-5;
            if !NOISE && !refine {
                continue;
            }
            // Bilinear transpose gives the complex transfer directly. Conjugation
            // belongs on the second output in the spectral outer product.
            rhs.fill(Z::default());
            inject(rhs, port.p, port.n, inv_roots[j]);
            let h = noise.solve_with_refinement(lu, matrix.noise_tails(hz), rhs, work, refine)?;
            adjoints[j].copy_from_slice(h);
            if refine {
                margins[j] = self.reflection_margin(j, h);
            }
        }
        let mut s = zeros(n);
        for i in 0..n {
            for j in 0..n {
                let incident = Z::new(f64::from(i == j), 0.);
                current[i][j] = incident - v[i][j];
                s[i][j] = v[i][j] - current[i][j];
            }
        }
        if !NOISE {
            if s.iter().flatten().any(|z| !z.is_finite()) {
                return Err(error(format!("non-finite RF port response at {hz} Hz")));
            }
            return Ok((
                PortPoint {
                    frequency_hz: hz,
                    s,
                    y: None,
                    z: None,
                    c_b: Vec::new(),
                    c_y: None,
                },
                margins,
            ));
        }
        elimination.clone_from(v);
        let has_y = inverse(elimination, inv_v, 0.);
        let y = has_y.then(|| parameter(current, inv_v, inv_roots));
        // Current is consumed only after forming Y. The elimination buffer
        // can now hold its inverse, while inv_v is still needed for noise.
        let z = inverse(current, elimination, 1.).then(|| parameter(v, elimination, roots));
        let mut c_b = zeros(n);
        let mut c_y = has_y.then(|| zeros(n));
        let mut accumulate = |b: &[Z]| {
            outer_sum(&mut c_b, b);
            if let Some(c) = &mut c_y {
                // The short-circuit current is R^(-1/2) V^(-1) b, up to
                // a common sign that cancels in its covariance.
                for (i, row) in inv_v.iter().enumerate() {
                    isc[i] = dot(row, b) * inv_roots[i];
                }
                outer_sum(c, isc);
            }
        };
        for source in sources {
            let (p, m, density) = source?;
            let amplitude = density.sqrt();
            for (out, h) in b.iter_mut().zip(adjoints.iter()) {
                *out = noise_weight(h, p).difference(noise_weight(h, m)) * amplitude;
            }
            accumulate(b);
        }
        for pair in pairs {
            for (out, h) in b.iter_mut().zip(adjoints.iter()) {
                *out = self.pair_transfer(pair, h, hz);
            }
            accumulate(b);
        }
        for (channel, s) in self.channels.iter().zip(scattering) {
            for mode in channel.noise_modes(s, self.core.temperature)? {
                for (out, h) in b.iter_mut().zip(adjoints.iter()) {
                    *out = wave_transfer(h, &channel.waves, &mode);
                }
                accumulate(b);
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
        Ok((
            PortPoint {
                frequency_hz: hz,
                s,
                y,
                z,
                c_b,
                c_y,
            },
            margins,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        tests::{baseline_sweep, four_way},
        BiasNoise,
    };
    use super::*;
    use crate::{mock_fixture, CircuitBuilder};

    fn point_bits(p: &PortPoint) -> Vec<u64> {
        let mut words = vec![p.frequency_hz.to_bits()];
        for m in [
            Some(&p.s),
            p.y.as_ref(),
            p.z.as_ref(),
            Some(&p.c_b),
            p.c_y.as_ref(),
        ] {
            words.push(u64::from(m.is_some()));
            if let Some(m) = m {
                for row in m {
                    assert_eq!(row.len(), p.s.len());
                    for z in row {
                        words.extend([z.re.to_bits(), z.im.to_bits()]);
                    }
                }
            }
        }
        words
    }

    // Independent allocating path for built-in sources and passive channels.
    // In particular, build the noise factor once and give each port its own
    // selector and freshly allocated, refined adjoint.
    fn baseline_point(
        c: &Circuit,
        matrix: &FrozenMatrix,
        sources: &[BiasNoise],
        hz: f64,
        lane: &mut SweepLane,
    ) -> Result<PortPoint> {
        let ports = &c.core.rf_ports;
        let n = ports.len();
        let roots: Vec<_> = ports.iter().map(|p| p.z0.sqrt()).collect();
        let inv_roots: Vec<_> = ports.iter().map(|p| p.inv_root()).collect();
        let factor = lane.lu.noise_factor(matrix.noise_tails(hz));
        let mut v = zeros(n);
        let mut adjoints = Vec::new();
        for (j, port) in ports.iter().enumerate() {
            let mut x = vec![Z::default(); lane.work.len()];
            inject(
                &mut x,
                c.residual_row(port.p),
                c.residual_row(port.n),
                inv_roots[j],
            );
            factor.lu.solve(&mut x, &mut lane.work);
            for (i, out) in ports.iter().enumerate() {
                v[i][j] = (value(&x, out.p) - value(&x, out.n)) * inv_roots[i];
            }
            let mut h = vec![Z::default(); lane.work.len()];
            inject(&mut h, port.p, port.n, inv_roots[j]);
            adjoints.push(factor.refined_adjoint(&h, &mut lane.work)?);
        }
        let mut current = zeros(n);
        let mut s = zeros(n);
        for i in 0..n {
            for j in 0..n {
                current[i][j] = Z::new(f64::from(i == j), 0.) - v[i][j];
                s[i][j] = v[i][j] - current[i][j];
            }
        }
        let invert = |mut a, scale| {
            let mut inv = zeros(n);
            inverse(&mut a, &mut inv, scale).then_some(inv)
        };
        let inv_v = invert(v.clone(), 0.);
        let y = inv_v.as_ref().map(|a| parameter(&current, a, &inv_roots));
        let z = invert(current, 1.).map(|a| parameter(&v, &a, &roots));
        let mut c_b = zeros(n);
        let mut c_y = inv_v.as_ref().map(|_| zeros(n));
        let mut accumulate = |b: Vec<Z>| {
            outer_sum(&mut c_b, &b);
            if let (Some(a), Some(c)) = (&inv_v, &mut c_y) {
                let isc: Vec<_> = a
                    .iter()
                    .zip(&inv_roots)
                    .map(|(row, &r)| dot(row, &b) * r)
                    .collect();
                outer_sum(c, &isc);
            }
        };
        for src in sources {
            let amplitude = (src.white + src.flicker.density(hz)?).sqrt();
            accumulate(
                adjoints
                    .iter()
                    .map(|h| noise_weight(h, src.p).difference(noise_weight(h, src.n)) * amplitude)
                    .collect(),
            );
        }
        for (channel, scattering) in c.channels.iter().zip(&lane.scattering) {
            for mode in channel.noise_modes(scattering, c.core.temperature)? {
                accumulate(
                    adjoints
                        .iter()
                        .map(|h| wave_transfer(h, &channel.waves, &mode))
                        .collect(),
                );
            }
        }
        complete_covariance(&mut c_b);
        if let Some(c) = &mut c_y {
            complete_covariance(c);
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

    #[test]
    fn port_scratch_four_way_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, q, r] = ["p", "q", "r"].map(|name| b.node(name));
        b.rf_port(p, r, 37., 0.3)?;
        b.rf_port(r, q, 81., 0.)?;
        b.resistor(r, GROUND, 10.);
        b.resistor(q, r, 120.);
        b.capacitor(p, q, 1.7e-6);
        b.diode_model(
            p,
            r,
            crate::DiodeModel {
                kf: 1e-14,
                ..Default::default()
            },
        )?;
        let model = crate::passive::PassiveModel::from_modes(
            vec![2e-9, 3e-9],
            vec![0.1, 0.3, 0.3, -0.2],
            vec![],
        )?;
        b.passive_nport(&[(p, r, 37.), (r, q, 81.)], model.into())?;
        let c = b.build()?;
        let grid = [0.5, 1e8, 1e8, 2.3e4, 1., 1e7, 1.7].repeat(7);
        for flicker in [false, true] {
            four_way(|baseline, workers| {
                if baseline {
                    c.with_lti(&Backend::Auto, |c, bias, matrix| {
                        let sources = c.bias_sources(bias, None, flicker)?;
                        baseline_sweep(&matrix, &grid, workers, |hz, lane| {
                            Ok(point_bits(&baseline_point(c, &matrix, &sources, hz, lane)?))
                        })
                    })
                } else {
                    Ok(c.port_sweep_noise(&grid, workers, flicker, &Backend::Auto)?
                        .iter()
                        .map(point_bits)
                        .collect())
                }
            })?;
        }
        Ok(())
    }

    #[test]
    fn port_scratch_survives_singular_bases_across_batches() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, q] = ["p", "q"].map(|name| b.node(name));
        b.rf_port(p, GROUND, 50., 0.)?;
        b.rf_port(q, GROUND, 50., 0.)?;
        b.resistor(p, GROUND, 50.);
        b.capacitor(q, GROUND, 1e-3);
        let c = b.build()?;
        c.with_lti(&Backend::Auto, |c, bias, matrix| {
            let sources = c.bias_sources(bias, None, false)?;
            let mut sweep = matrix.frequency_sweep(1)?;
            let mut storage = None;
            for hz in [1., 1e-20, 1e16, 1.] {
                let points = sweep.run(
                    &[hz],
                    || Ok(()),
                    |_, _, hz, lane| {
                        let expected = baseline_point(c, &matrix, &sources, hz, lane)?;
                        let builtin = sources.iter().map(|s| Ok((s.p, s.n, s.density(hz)?)));
                        let (point, _) = c.port_point::<true, false>(
                            hz,
                            &matrix,
                            lane,
                            builtin,
                            std::iter::empty(),
                        )?;
                        assert_eq!(point_bits(&point), point_bits(&expected));
                        assert_eq!(point.c_b[0][1].im.to_bits(), (-0.0_f64).to_bits());
                        Ok(point)
                    },
                )?;
                assert_eq!(points[0].y.is_some(), hz != 1e16);
                assert_eq!(points[0].z.is_some(), hz != 1e-20);
                let scratch = sweep.lanes[0].port.as_ref().unwrap();
                let buffers = (
                    scratch.rhs.as_ptr(),
                    scratch.adjoints[0].as_ptr(),
                    scratch.v[0].as_ptr(),
                );
                assert_eq!(*storage.get_or_insert(buffers), buffers);
            }
            Ok(())
        })
    }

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
