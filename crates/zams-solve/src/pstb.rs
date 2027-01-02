//! Probe-based periodic stability on the accepted shooting mesh.
use super::{ForcedOrbit, ShootingMesh};
use crate::{
    complex::{product_tail, ComplexSum},
    error,
    linear::{parallel_jobs, Matrix},
    sparse_lu::{ComplexGpLu, CscPattern, NoiseAdjointScratch, SparseLuBackend},
    Complex64 as Z, Node, Result, Source, StabilityPoint,
};
use std::f64::consts::TAU;
use std::sync::{Mutex, OnceLock};

// For a structurally constant small-signal circuit the harmonic particular
// solution obeys (G + jw C)x = b exactly.
// This avoids time-integration dispersion in the LTI limit of PAC.
pub(super) struct ConstantPencil {
    pub(super) g: Matrix,
    c: Matrix,
    reactive: bool,
    // Recording can discard a pencil after observing a later stage. Defer
    // analysis (and any structural error) until the first frequency solve.
    pool: OnceLock<Result<Box<PencilPool>>>,
    #[cfg(test)]
    baseline: bool,
}

struct PencilPool {
    dim: usize,
    prototype: ComplexGpLu,
    conductance: Vec<Z>,
    capacitance: Vec<f64>,
    active: Vec<u32>,
    idle: Mutex<Vec<PencilWorkspace>>,
}

struct PencilWorkspace {
    lu: Box<ComplexGpLu>,
    values: Vec<Z>,
    work: Vec<Z>,
    noise: Option<Box<(Vec<Z>, NoiseAdjointScratch)>>,
}

impl PencilWorkspace {
    fn solve(&mut self, rhs: &mut [Z]) -> Result<()> {
        self.lu.solve(rhs, &mut self.work);
        if rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite constant-pencil PAC response"));
        }
        Ok(())
    }
}

impl PencilPool {
    fn analyze(g: &Matrix, c: &Matrix) -> Result<Box<Self>> {
        // The transient flow stamp reserves the full G + sC pattern.
        let pattern = CscPattern::from_matrix(g)?.pattern;
        let mut conductance = Vec::with_capacity(pattern.row_idx.len());
        let mut capacitance = Vec::with_capacity(pattern.row_idx.len());
        let mut active = Vec::new();
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                let charge = c.get(i, j);
                // Only positive zero can be left at the template value.
                if charge.to_bits() != 0 {
                    active.push(
                        u32::try_from(capacitance.len())
                            .map_err(|_| error("constant-pencil CSC slot exceeds u32"))?,
                    );
                }
                conductance.push(Z::new(g.get(i, j), 0.));
                capacitance.push(charge);
            }
        }
        Ok(Box::new(Self {
            dim: pattern.n,
            prototype: ComplexGpLu::analyze(&pattern)?,
            conductance,
            capacitance,
            active,
            idle: Mutex::default(),
        }))
    }

    fn stamp(&self, hz: f64, values: &mut [Z]) {
        // At negative frequencies (including -0) or non-finite inputs even
        // implicit +0 capacitances must participate in both multiplies.
        if hz.is_sign_positive() && hz.is_finite() && self.active.len() < values.len() / 2 {
            values.copy_from_slice(&self.conductance);
            for &slot in &self.active {
                let k = slot as usize;
                values[k].im = (self.capacitance[k] * hz) * TAU;
            }
        } else {
            for ((z, g), &c) in values
                .iter_mut()
                .zip(&self.conductance)
                .zip(&self.capacitance)
            {
                *z = Z::new(g.re, (c * hz) * TAU);
            }
        }
    }

    fn with_factor<T>(
        &self,
        hz: f64,
        solve: impl FnOnce(&mut PencilWorkspace) -> Result<T>,
    ) -> Result<T> {
        self.with_workspace(|ws| {
            self.stamp(hz, &mut ws.values);
            ws.lu.factor(&ws.values)?;
            solve(ws)
        })
    }

    fn with_workspace<T>(
        &self,
        solve: impl FnOnce(&mut PencilWorkspace) -> Result<T>,
    ) -> Result<T> {
        // Only checkout and return run under the lock. Concurrent solves
        // share the symbolic analysis but own all numeric state.
        let idle = self.idle.lock().unwrap().pop();
        let mut ws = match idle {
            Some(ws) => ws,
            None => PencilWorkspace {
                lu: Box::new(self.prototype.new_workspace()?),
                values: vec![Z::default(); self.conductance.len()],
                work: vec![Z::default(); self.dim],
                noise: None,
            },
        };
        let result = solve(&mut ws);
        let mut idle = self.idle.lock().unwrap();
        if idle.len() < 20 {
            idle.push(ws);
        }
        result
    }
}

impl ConstantPencil {
    pub(super) fn new(g: &Matrix, c: &Matrix) -> Self {
        Self {
            g: g.clone(),
            c: c.clone(),
            reactive: (0..c.dim()).any(|i| c.row(i).iter().any(|&(_, v)| v != 0.)),
            pool: OnceLock::new(),
            #[cfg(test)]
            baseline: false,
        }
    }

    pub(super) fn matches(&self, g: &Matrix, c: &Matrix) -> bool {
        (0..g.dim()).all(|i| self.g.row(i) == g.row(i) && self.c.row(i) == c.row(i))
    }

    // Open-port KCL excludes the current of the series probe. With a unit
    // current injected at this terminal, the sum gives the complementary
    // branch response directly. Use it when summing the physical currents
    // is at least as well conditioned as the subtraction from one.
    fn port_current(&self, hz: f64, port: Node, branch: Node, x: &[Z], from_branch: Z) -> Z {
        let mut total = Z::default();
        let mut magnitude = 0.;
        for &(j, g) in self.g.row(port.0) {
            if j != branch.0 {
                let term = Z::new(g, self.c.get(port.0, j) * hz * TAU) * x[j];
                total += term;
                magnitude += term.abs();
            }
        }
        if magnitude <= 1. + x[branch.0].abs() {
            total
        } else {
            from_branch
        }
    }

    pub(super) fn reactive(&self) -> bool {
        self.reactive
    }

    fn pool(&self) -> Result<&PencilPool> {
        self.pool
            .get_or_init(|| PencilPool::analyze(&self.g, &self.c))
            .as_deref()
            .map_err(Clone::clone)
    }

    pub(super) fn noise_adjoint(&self, hz: f64, probe: Node) -> Result<Vec<ComplexSum>> {
        #[cfg(test)]
        if self.baseline {
            return tests::baseline_adjoint(self, hz, probe);
        }
        let pool = self.pool()?;
        pool.with_factor(hz, |ws| {
            let n = pool.dim;
            let (selector, scratch) = ws
                .noise
                .get_or_insert_with(|| {
                    Box::new((vec![Z::default(); n], NoiseAdjointScratch::new(n)))
                })
                .as_mut();
            selector.fill(Z::default());
            selector[probe.0].re = 1.;
            // The LU consumes this iterator only when refinement is needed.
            let tails = pool
                .capacitance
                .iter()
                .map(|&c| Z::new(0., product_tail(c, hz, TAU)));
            Ok(scratch
                .solve(&ws.lu, tails, selector, &mut ws.work)?
                .to_vec())
        })
    }

    pub(super) fn solve_transpose(&self, hz: f64, rhs: &mut [Z]) -> Result<()> {
        self.pool()?.with_factor(hz, |ws| {
            ws.lu.solve_transpose(rhs, &mut ws.work);
            Ok(())
        })
    }

    pub(super) fn solve(&self, hz: f64, rhs: &mut [Z]) -> Result<()> {
        #[cfg(test)]
        if self.baseline {
            return tests::baseline_solve(self, hz, rhs);
        }
        self.pool()?.with_factor(hz, |ws| ws.solve(rhs))
    }
}

/// Sideband-zero loop response and the discrete closed-loop Floquet spectrum.
#[derive(Debug)]
pub struct PstbReport {
    /// Bidirectional Tian return ratios T₀(j2πf), in the requested frequency order.
    pub points: Vec<StabilityPoint>,
    /// Leading one-period multipliers of this orbit, in decreasing order of modulus.
    /// Includes algebraic zeros when complete, otherwise the top eight.
    pub multipliers: Vec<Z>,
    /// Whether all modes were computed.
    pub complete: bool,
    /// Maximum of right and left Arnoldi residuals per root (empty for dense QR).
    pub residuals: Vec<f64>,
    /// Total right and transpose products used for the closed-loop spectrum.
    pub products: usize,
    /// Total stored stage factor entries, counting both diagonals.
    pub factor_nnz: usize,
    /// Largest phase advance (radians) at any requested frequency across an
    /// accepted mesh interval. Zero for an empty sweep or a DC-only sweep.
    pub max_omega_h: f64,
}

impl ForcedOrbit {
    /// Compute up to eight leading multipliers from the shooting mesh.
    pub fn leading_floquet(&self) -> Result<Vec<Z>> {
        let mesh = self.mesh()?;
        // Keep the independent stage-product projection available for
        // comparison with the full small-system QR report.
        if mesh.initial.len() <= super::DENSE_LIMIT {
            return Ok(
                crate::floquet::checked_multipliers(mesh.initial.len(), mesh.products())?.values,
            );
        }
        let mut values = mesh.leading(mesh.workers)?.values;
        values.truncate(8);
        Ok(values)
    }

    /// Measure T₀ at a named independent DC 0 V series probe on this forced orbit.
    /// The two experiments preserve the nominal bias and use PAC sideband zero.
    /// Scalar gain and phase margins describe this projection only. Assess LPTV
    /// stability using the co-reported closed-loop Floquet multipliers.
    ///
    /// Requires a TR-BDF2 shooting mesh and uses Arnoldi above 64 MNA unknowns,
    /// with dense QR fallback through 512 if the projection is unresolved.
    /// Frequencies are in Hz and must lie below the PAC mesh Nyquist limit.
    /// A singular driven response returns an error.
    pub fn pstb(&self, frequencies: &[f64], probe: &str) -> Result<PstbReport> {
        self.pstb_with_workers(frequencies, probe, 1)
    }

    /// Evaluate independent frequency points with 1 through 20 workers.
    pub fn pstb_with_workers(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
    ) -> Result<PstbReport> {
        if let super::ForcedSolution::Channels(h) = &self.0 {
            h.circuit.check_channels("pstb")?;
        }
        self.mesh()?.pstb_with_workers(frequencies, probe, workers)
    }
}

impl ShootingMesh {
    // Drop the series branch equation too, since grounding both ends makes
    // it redundant. Trace actual tangent entries, excluding reserved zeros
    // and ground, so a separate oscillator remains in the closed spectrum.
    fn check_remainder(&self, clamps: [Node; 3], workers: usize) -> Result<()> {
        let dim = self.initial.len();
        // Opening the probe removes its voltage constraint. A supply on one
        // side can no longer pin the opposite terminal through the probe.
        let probe = clamps[2];
        let pinned = self.circuit.pinned_supplies_except(dim, Some(probe));
        // An ideal grounded supply already holds its terminal at AC ground.
        // Replacing its KCL would leave the supply current undetermined.
        let grounded: Vec<_> = clamps
            .into_iter()
            .filter(|&v| !pinned[v.0] && (v == probe || !self.circuit.voltage_driven(v, probe)))
            .collect();
        let terminal = grounded
            .first()
            .ok_or_else(|| error("no free PSTB probe row"))?;
        let mut parent: Vec<_> = (0..dim).collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        let mut recorder = super::StepRecorder::new();
        let mut steps = Vec::new();
        let mut bytes = 0;
        let mut first = &self.initial;
        for s in &self.steps {
            let dense = crate::DenseStep {
                start: s.start,
                end: s.end,
                middle: crate::GAMMA,
                first: first.clone(),
                stage: s.bias.clone(),
                last: s.state.clone(),
                method: crate::Method::TrBdf2,
            };
            let step =
                super::Step::factor(&self.circuit, dense, &mut recorder, &grounded, |g, c| {
                    for i in 0..dim {
                        for &(j, v) in g.row(i).iter().chain(c.row(i)) {
                            if i != j && v != 0. && !pinned[i] && !pinned[j] {
                                let a = root(&mut parent, i);
                                let b = root(&mut parent, j);
                                parent[a] = b;
                            }
                        }
                    }
                })?;
            bytes += step.storage();
            if bytes > super::MESH_BUDGET {
                return Err(error("grounded probe mesh exceeds memory budget"));
            }
            steps.push(step);
            first = &s.state;
        }
        let component = root(&mut parent, terminal.0);
        let rows: Vec<_> = (0..dim)
            .filter(|&i| {
                !grounded.contains(&Node(i)) && !pinned[i] && root(&mut parent, i) == component
            })
            .collect();
        if rows.is_empty() {
            return Ok(());
        }
        let values = super::shooting_spectrum(rows.len(), workers, || {
            let mut scratch = super::StepWorkspace::default();
            let mut x = vec![0.; dim];
            let (rows, steps) = (&rows, &steps);
            move |v: &[f64], transpose| {
                x.fill(0.);
                for (&i, &a) in rows.iter().zip(v) {
                    x[i] = a;
                }
                super::apply_steps(steps, &mut x, transpose, &mut scratch);
                rows.iter().map(|&i| x[i]).collect::<Vec<_>>()
            }
        })?
        .values;
        let tol = super::stability_tolerance(rows.len(), steps.len());
        if values
            .iter()
            .any(|mu| !mu.is_finite() || mu.abs() >= 1. - tol)
        {
            return Err(crate::api::AmsError::UnstableProbeRemainder);
        }
        Ok(())
    }

    fn pstb_with_workers(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
    ) -> Result<PstbReport> {
        let dim = self.initial.len();
        if self.steps.iter().any(|s| s.middle.is_none()) {
            return Err(error(
                "PSTB requires a TR-BDF2 mesh; Backward Euler is unsupported",
            ));
        }
        if !(1..=20).contains(&workers) {
            return Err(error("PSTB requires 1..=20 workers"));
        }
        if frequencies.iter().any(|f| !f.is_finite() || *f < 0.) {
            return Err(error("PSTB frequencies must be finite and nonnegative"));
        }
        if self
            .circuit
            .switches
            .iter()
            .any(|s| s.ron == 0. || !s.roff.is_finite())
        {
            return Err(error("PSTB does not support ideal switches"));
        }
        let (branch, p, n, waveform) = self.circuit.stability_probe(probe)?;
        if !matches!(waveform, Source::Dc(v) if *v == 0.) {
            return Err(error("PSTB requires an independent DC zero-volt probe"));
        }
        let max_h = self
            .steps
            .iter()
            .map(|s| s.end - s.start)
            .fold(0., f64::max);
        let max_hz = frequencies.iter().copied().fold(0., f64::max);
        if self.steps.is_empty() || !(max_hz * self.period).is_finite() {
            return Err(error("invalid PSTB mesh or frequency"));
        }
        if max_hz * max_h >= 0.5 {
            return Err(error("PAC sideband exceeds the orbit mesh Nyquist limit"));
        }
        let ports = [p, n, branch];
        if ports.iter().any(|v| v.0 >= dim) {
            return Err(error("invalid PSTB probe row"));
        }
        self.check_remainder(ports, workers)?;
        let pencil = self.pac_pencil();
        #[cfg(test)]
        let pencil = pencil.filter(|p| !p.baseline);
        let mut points: Vec<_> = frequencies
            .iter()
            .map(|&hz| StabilityPoint {
                frequency_hz: hz,
                return_ratio: Z::default(),
            })
            .collect();
        // Contiguous jobs preserve input order, including the first error.
        // Keep a numeric workspace checked out across both drives and the
        // entire chunk. Mesh PAC can have variable Krylov iteration counts.
        let jobs = if pencil.is_some() {
            workers
        } else {
            4 * workers
        };
        let chunk = points.len().div_ceil(jobs).max(1);
        parallel_jobs(points.chunks_mut(chunk), workers, |part| {
            if let Some(pencil) = pencil {
                let pool = pencil.pool()?;
                pool.with_workspace(|ws| self.pstb_chunk(part, ports, Some((pool, ws))))
            } else {
                self.pstb_chunk(part, ports, None)
            }
        })?;

        let crate::floquet::Spectrum {
            values: multipliers,
            residuals,
            products,
        } = self.leading(workers)?;
        let complete = multipliers.len() == dim;
        if multipliers.iter().any(|mu| !mu.abs().is_finite()) {
            return Err(error("non-finite PSTB Floquet multiplier"));
        }
        Ok(PstbReport {
            complete,
            residuals,
            products,
            factor_nnz: self
                .steps
                .iter()
                .map(|s| s.last.lu.nnz() + s.middle.as_ref().map_or(0, |m| m.stage.lu.nnz()))
                .sum(),
            max_omega_h: TAU * (max_hz * max_h),
            points,
            multipliers,
        })
    }

    fn pstb_chunk(
        &self,
        points: &mut [StabilityPoint],
        [p, n, branch]: [Node; 3],
        mut workspace: Option<(&PencilPool, &mut PencilWorkspace)>,
    ) -> Result<()> {
        let one = Z::new(1., 0.);
        let pencil = self.pac_pencil();
        let mut x = vec![Z::default(); self.initial.len()];
        for point in points {
            let hz = point.frequency_hz;
            if let Some((pool, ws)) = &mut workspace {
                // Repivot at every frequency. Only the RHS changes between
                // the voltage and current experiments at the same frequency.
                pool.stamp(hz, &mut ws.values);
                ws.lu.factor(&ws.values)?;
            }
            let mut apply = |pencil: &ConstantPencil, rhs: &mut [Z]| match &mut workspace {
                Some((_, ws)) => ws.solve(rhs),
                None => pencil.solve(hz, rhs),
            };
            let mut solve = |pin: Node, probes: &[Node], x: &mut [Z]| -> Result<()> {
                x.fill(Z::default());
                if let Some(pencil) = pencil {
                    // Match PAC's residual mapping, including shorted nodes.
                    super::seed_readout(x, (self.residual_rows[pin.0], crate::GROUND), one);
                    return apply(pencil, x);
                }
                x[pin.0] = one;
                let values = self.pac_readouts(hz, x, probes, 0)?;
                for (&node, value) in probes.iter().zip(values) {
                    x[node.0] = value.sideband;
                }
                Ok(())
            };
            solve(branch, &[p, n, branch], &mut x)?;
            let [vp, vn, iv] = [p, n, branch].map(|i| x[i.0]);
            // Moving the 1 A injection from n to p changes only the current
            // through the series short, by +1 A (also at sideband zero).
            // Measure directly the branch current with the larger voltage
            // weight in Tian's denominator. Subtracting nearly equal currents
            // there would lose precision at high loop gain.
            let at_p = vp.abs() >= vn.abs();
            let node = if at_p { p } else { n };
            solve(node, &[node, branch], &mut x)?;
            let (vshort, ib) = (x[node.0], x[branch.0]);
            let mut port_current = if at_p { one - ib } else { one + ib };
            if let Some(pencil) = pencil {
                port_current = pencil.port_current(hz, node, branch, &x, port_current);
            }
            let (ib_p, ib_n) = if at_p {
                (ib, port_current * -1.)
            } else {
                (port_current, ib)
            };
            point.return_ratio = StabilityPoint::tian_ratio([vp, vn, iv], [ib_p, ib_n, vshort]);
            // As in DC-biased STB, cancellation in the voltage experiment
            // can dominate a tiny Tian denominator even with an accurate
            // branch current. Refine all three injections on the same LU.
            if let Some(pencil) =
                pencil.filter(|_| point.return_ratio.abs() * f64::EPSILON.sqrt() > 1.)
            {
                let mut correction = vec![Z::default(); x.len()];
                let mut refined = |pin: Node| -> Result<[Z; 3]> {
                    let drive = (self.residual_rows[pin.0], crate::GROUND);
                    x.fill(Z::default());
                    super::seed_readout(&mut x, drive, one);
                    apply(pencil, &mut x)?;
                    correction.fill(Z::default());
                    super::seed_readout(&mut correction, drive, one);
                    for (i, r) in correction.iter_mut().enumerate() {
                        let mut sum = ComplexSum::from(*r);
                        for &(j, g) in pencil.g.row(i) {
                            let a = Z::new(g, pencil.c.get(i, j) * hz * TAU);
                            sum.add_product(a * -1., x[j]);
                        }
                        *r = sum.value();
                    }
                    apply(pencil, &mut correction)?;
                    Ok([p, n, branch].map(|i| x[i.0] + correction[i.0]))
                };
                let voltage = refined(branch)?;
                let [_, _, ib] = refined(p)?;
                let [_, vs, ineg] = refined(n)?;
                point.return_ratio = StabilityPoint::tian_ratio(voltage, [ib, ineg, vs]);
            }
            if !point.return_ratio.is_finite() {
                return Err(error(format!("undefined PSTB return ratio at {hz} Hz")));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::{ForcedSolution, NoiseReadout, Shooting};
    use super::*;
    use crate::{linear::parallel, CircuitBuilder, Config, Method, Simulator, GROUND};

    // Independent, per-call CSC assembly and analysis from the original solver.
    fn baseline_stamp(
        pencil: &ConstantPencil,
        hz: f64,
        mut record_c: impl FnMut(f64),
    ) -> Result<(CscPattern, Vec<Z>)> {
        let pattern = CscPattern::from_matrix(&pencil.g)?.pattern;
        let mut values = Vec::with_capacity(pattern.row_idx.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                let c = pencil.c.get(i, j);
                record_c(c);
                values.push(Z::new(pencil.g.get(i, j), (c * hz) * TAU));
            }
        }
        Ok((pattern, values))
    }

    fn baseline_factor(
        pencil: &ConstantPencil,
        hz: f64,
        record_c: impl FnMut(f64),
    ) -> Result<ComplexGpLu> {
        let (pattern, values) = baseline_stamp(pencil, hz, record_c)?;
        let mut lu = ComplexGpLu::analyze(&pattern)?;
        lu.factor(&values)?;
        Ok(lu)
    }

    pub(super) fn baseline_solve(pencil: &ConstantPencil, hz: f64, rhs: &mut [Z]) -> Result<()> {
        let lu = baseline_factor(pencil, hz, |_| {})?;
        lu.solve(rhs, &mut vec![Z::default(); rhs.len()]);
        if rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite constant-pencil PAC response"));
        }
        Ok(())
    }

    pub(super) fn baseline_adjoint(
        pencil: &ConstantPencil,
        hz: f64,
        probe: Node,
    ) -> Result<Vec<ComplexSum>> {
        let mut selector = vec![Z::default(); pencil.g.dim()];
        selector[probe.0].re = 1.;
        let mut tails = Vec::new();
        let lu = baseline_factor(pencil, hz, |c| {
            tails.push(Z::new(0., product_tail(c, hz, TAU)))
        })?;
        lu.noise_factor(tails.into_iter())
            .refined_adjoint(&selector, &mut vec![Z::default(); selector.len()])
    }

    fn bits(z: Z) -> [u64; 2] {
        [z.re.to_bits(), z.im.to_bits()]
    }

    fn four_way<T: std::fmt::Debug + PartialEq>(
        run: impl Fn(bool, usize) -> Result<Vec<T>>,
    ) -> Result<()> {
        let reference = run(true, 1)?;
        assert!(!reference.is_empty());
        for (baseline, workers) in [(true, 20), (false, 1), (false, 20)] {
            let actual = run(baseline, workers)?;
            assert_eq!(reference.len(), actual.len());
            for (i, (expected, got)) in reference.iter().zip(actual).enumerate() {
                assert_eq!(*expected, got, "baseline={baseline}, {workers}T, item {i}");
            }
        }
        Ok(())
    }

    #[test]
    fn pstb_pac_and_pnoise_four_way_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, n] = ["p", "n"].map(|name| b.node(name));
        b.resistor(p, GROUND, 2.);
        b.resistor(n, GROUND, 1.);
        b.capacitor(p, n, 0.12);
        b.capacitor(n, GROUND, 0.3);
        b.vccs(p, GROUND, n, GROUND, 0.75);
        b.vccs(n, GROUND, p, GROUND, -0.125);
        b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
        let sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::TrBdf2,
                initial_step: 1. / 32.,
                max_step: 1. / 32.,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        let grid = [3.5, -0., 0.0625, 8.3, 0., 1., 0.125].repeat(6);
        four_way(|baseline, workers| {
            let mut orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    atol: 1e-10,
                    rtol: 1e-8,
                    max_newton: 8,
                },
            )?;
            let ForcedSolution::Mesh(mesh) = &mut orbit.0 else {
                unreachable!()
            };
            // The selection belongs to the shared pencil, including on worker threads.
            mesh.constant_pencil.as_mut().unwrap().baseline = baseline;
            let report = orbit.pstb_with_workers(&grid, "probe", workers)?;
            let mut words = vec![report.max_omega_h.to_bits()];
            for point in report.points {
                words.push(point.frequency_hz.to_bits());
                words.extend(bits(point.return_ratio));
            }
            words.extend(report.multipliers.into_iter().flat_map(bits));
            let mut responses = vec![[0; 5]; grid.len()];
            parallel(&mut responses, workers, 1, |i, out| {
                let hz = grid[i];
                let probe = if i % 2 == 0 { p } else { n };
                let drive = [Z::new(-0., 1.), Z::new(-0.3, 0.4), Z::default()];
                let pac = orbit.pac(hz, &drive, probe, 0)?;
                out[..2].copy_from_slice(&bits(pac.strobe));
                out[2..4].copy_from_slice(&bits(pac.sideband));
                out[4] = orbit
                    .pnoise_devices(hz, probe, NoiseReadout::TimeAverage)?
                    .to_bits();
                Ok(())
            })?;
            words.extend(responses.into_iter().flatten());
            let pencil = orbit.mesh()?.pac_pencil().unwrap();
            assert_eq!(pencil.pool.get().is_none(), baseline);
            Ok(words)
        })
    }

    #[test]
    fn pooled_solve_and_refined_adjoint_four_way_zero_ulp() -> Result<()> {
        // A floating capacitance switches refinement on and off. Change the
        // selector as well as the frequency across uses of the same scratch.
        let mut g = Matrix::new(2);
        g.replace_row(0, vec![(0, 1.), (1, -0.)]);
        g.replace_row(1, vec![(0, 0.), (1, 1.)]);
        let mut c = Matrix::new(2);
        c.replace_row(0, vec![(0, 0.17), (1, -0.17)]);
        c.replace_row(1, vec![(0, -0.17), (1, 0.17)]);
        let grid = [1e6, 0., -0., 0.1, -1e5, 1., 1e6].repeat(12);
        four_way(|baseline, workers| {
            let mut pencil = ConstantPencil::new(&g, &c);
            pencil.baseline = baseline;
            let mut rows = vec![Vec::<u64>::new(); grid.len()];
            parallel(&mut rows, workers, 1, |i, row| {
                let mut rhs = [Z::new(1., -0.), Z::new(-0., -0.25)];
                pencil.solve(grid[i], &mut rhs)?;
                row.extend(rhs.into_iter().flat_map(bits));
                for sum in pencil.noise_adjoint(grid[i], Node(i % 2))? {
                    let value = sum.value();
                    row.extend(bits(value));
                    row.extend(bits(sum.difference(ComplexSum::from(value))));
                }
                Ok(())
            })?;
            if !baseline {
                let idle = pencil.pool()?.idle.lock().unwrap();
                assert!((1..=workers).contains(&idle.len()));
                let calls: u64 = idle.iter().map(|ws| ws.lu.stats().factor_calls).sum();
                assert_eq!(calls, 2 * grid.len() as u64);
                assert!(idle.iter().all(|ws| ws.lu.stats().refactor_calls == 0));
            }
            Ok(rows.into_iter().flatten().collect())
        })
    }

    #[test]
    fn sparse_stamp_and_factor_errors_four_way_zero_ulp() -> Result<()> {
        // A purely capacitive diagonal is singular at DC. Each serial run
        // must recover from both singular and non-finite factors.
        let mut g = Matrix::new(3);
        g.replace_row(0, vec![(0, 1.), (1, -0.), (2, 0.)]);
        g.replace_row(1, vec![(0, -0.), (1, -0.), (2, 0.)]);
        g.replace_row(2, vec![(0, 0.), (1, 0.), (2, 1.)]);
        g.freeze();
        let nan = f64::from_bits(0x7ff8_0000_0000_0042);
        let grid = [
            -0.,
            0.,
            -1.,
            0.5,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            nan,
            1.,
        ]
        .repeat(5);
        for charge in [
            0.,
            f64::from_bits(1),
            -0.3,
            nan,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            let mut c = Matrix::new(3);
            c.replace_row(1, vec![(0, -0.), (1, charge)]);
            c.freeze();
            four_way(|baseline, workers| {
                let mut pencil = ConstantPencil::new(&g, &c);
                pencil.baseline = baseline;
                let mut rows = vec![(vec![], Ok(()), [[0; 2]; 3]); grid.len()];
                parallel(&mut rows, workers, 1, |i, row| {
                    let hz = grid[i];
                    let values = if baseline {
                        baseline_stamp(&pencil, hz, |_| {})?.1
                    } else {
                        let mut values = vec![Z::default(); g.nnz()];
                        pencil.pool()?.stamp(hz, &mut values);
                        values
                    };
                    let mut rhs = [Z::new(1., -0.); 3];
                    let result = pencil.solve(hz, &mut rhs);
                    *row = (
                        values.into_iter().map(bits).collect(),
                        result,
                        rhs.map(bits),
                    );
                    Ok(())
                })?;
                if charge == -0.3 {
                    assert!(rows[0].1.is_err());
                    assert!(rows.last().unwrap().1.is_ok());
                }
                Ok(rows)
            })?;
        }
        Ok(())
    }
}
