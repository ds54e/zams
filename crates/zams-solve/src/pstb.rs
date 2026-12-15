//! Probe-based periodic stability on the accepted shooting mesh.
use super::{ForcedOrbit, PacPoint, ShootingMesh};
use crate::{
    error,
    linear::{parallel, Matrix},
    sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend},
    Complex64 as Z, Node, Result, Source, StabilityPoint,
};
use std::f64::consts::TAU;

pub(super) const MAX_PSTB_UNKNOWNS: usize = 64;

// For a structurally constant small-signal circuit the harmonic particular
// solution obeys (G + jw C)x = b exactly.
// This avoids time-integration dispersion in the LTI limit of PAC.
pub(super) struct ConstantPencil {
    g: Matrix,
    c: Matrix,
}

impl ConstantPencil {
    pub(super) fn new(g: &Matrix, c: &Matrix) -> Self {
        Self {
            g: g.clone(),
            c: c.clone(),
        }
    }

    pub(super) fn matches(&self, g: &Matrix, c: &Matrix) -> bool {
        (0..g.dim()).all(|i| self.g.row(i) == g.row(i) && self.c.row(i) == c.row(i))
    }

    // Open-port KCL excludes the current of the series probe. With a unit
    // current injected at this terminal, the sum gives the complementary
    // branch response directly. Use it when summing the physical currents
    // is at least as well conditioned as the subtraction from one.
    fn port_current(&self, hz: f64, port: Node, branch: Node, x: &[PacPoint], from_branch: Z) -> Z {
        let mut total = Z::default();
        let mut magnitude = 0.;
        for &(j, g) in self.g.row(port.0) {
            if j != branch.0 {
                let term = Z::new(g, self.c.get(port.0, j) * hz * TAU) * x[j].sideband;
                total += term;
                magnitude += term.abs();
            }
        }
        if magnitude <= 1. + x[branch.0].sideband.abs() {
            total
        } else {
            from_branch
        }
    }

    pub(super) fn reactive(&self) -> bool {
        (0..self.c.dim()).any(|i| self.c.row(i).iter().any(|&(_, c)| c != 0.))
    }

    fn factor(&self, hz: f64, mut record_c: impl FnMut(f64)) -> Result<ComplexGpLu> {
        // The transient flow stamp reserves the full G + sC pattern.
        let pattern = CscPattern::from_matrix(&self.g)?.pattern;
        let mut values = Vec::with_capacity(pattern.row_idx.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                let c = self.c.get(i, j);
                record_c(c);
                values.push(Z::new(self.g.get(i, j), (c * hz) * TAU));
            }
        }
        let mut lu = ComplexGpLu::analyze(&pattern)?;
        lu.factor(&values)?;
        Ok(lu)
    }

    pub(super) fn noise_adjoint(
        &self,
        hz: f64,
        probe: Node,
    ) -> Result<Vec<crate::complex::ComplexSum>> {
        let mut selector = vec![Z::default(); self.g.dim()];
        selector[probe.0].re = 1.;
        let mut tails = Vec::new();
        let lu = self.factor(hz, |c| {
            tails.push(Z::new(0., crate::complex::product_tail(c, hz, TAU)))
        })?;
        lu.noise_factor(tails.into_iter())
            .refined_adjoint(&selector, &mut vec![Z::default(); selector.len()])
    }

    pub(super) fn solve(&self, hz: f64, rhs: &mut [Z]) -> Result<()> {
        let lu = self.factor(hz, |_| {})?;
        lu.solve(rhs, &mut vec![Z::default(); rhs.len()]);
        if rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite constant-pencil PAC response"));
        }
        Ok(())
    }
}

/// Sideband-zero loop response and the full discrete closed-loop Floquet spectrum.
#[derive(Debug)]
pub struct PstbReport {
    /// Bidirectional Tian return ratios T₀(j2πf), in the requested frequency order.
    pub points: Vec<StabilityPoint>,
    /// All one-period multipliers of this orbit, in decreasing order of modulus.
    /// Includes zero multipliers of the algebraic MNA variables.
    pub multipliers: Vec<Z>,
    /// Largest phase advance (radians) at any requested frequency across an
    /// accepted mesh interval. Zero for an empty sweep or a DC-only sweep.
    pub max_omega_h: f64,
}

impl ForcedOrbit {
    /// Measure T₀ at a named independent DC 0 V series probe on this forced orbit.
    /// The two experiments preserve the nominal bias and use PAC sideband zero.
    /// Scalar gain and phase margins describe this projection only. Assess LPTV
    /// stability using the co-reported closed-loop Floquet multipliers.
    ///
    /// Requires a TR-BDF2 shooting mesh and supports up to 64 MNA unknowns.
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
        self.mesh()?.pstb_with_workers(frequencies, probe, workers)
    }
}

impl ShootingMesh {
    fn pstb_with_workers(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
    ) -> Result<PstbReport> {
        let dim = self.initial.len();
        if dim > MAX_PSTB_UNKNOWNS {
            return Err(error("PSTB supports at most 64 MNA unknowns"));
        }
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
        let mut voltage = vec![Z::default(); dim];
        let one = Z::new(1., 0.);
        voltage[branch.0] = one;
        let unknowns: Vec<_> = (0..dim).map(Node).collect();
        let mut points: Vec<_> = frequencies
            .iter()
            .map(|&hz| StabilityPoint {
                frequency_hz: hz,
                return_ratio: Z::default(),
            })
            .collect();
        parallel(&mut points, workers, 1, |_, point| {
            let hz = point.frequency_hz;
            let v = self.pac_readouts(hz, &voltage, &[p, n, branch], 0)?;
            let [vp, vn, iv] = [0, 1, 2].map(|i| v[i].sideband);
            // Moving the 1 A injection from n to p changes only the current
            // through the series short, by +1 A (also at sideband zero).
            // Measure directly the branch current with the larger voltage
            // weight in Tian's denominator. Subtracting nearly equal currents
            // there would lose precision at high loop gain.
            let at_p = vp.abs() >= vn.abs();
            let node = if at_p { p } else { n };
            let mut current = vec![Z::default(); dim];
            current[node.0] = one;
            let pair = [node, branch];
            let (readouts, v_index, i_index) = if self.pac_pencil().is_some() {
                (unknowns.as_slice(), node.0, branch.0)
            } else {
                (pair.as_slice(), 0, 1)
            };
            let x = self.pac_readouts(hz, &current, readouts, 0)?;
            let vshort = x[v_index].sideband;
            let ib = x[i_index].sideband;
            let mut port_current = if at_p { one - ib } else { one + ib };
            if let Some(pencil) = self.pac_pencil() {
                port_current = pencil.port_current(hz, node, branch, &x, port_current);
            }
            let (ib_p, ib_n) = if at_p {
                (ib, port_current * -1.)
            } else {
                (port_current, ib)
            };
            point.return_ratio = StabilityPoint::tian_ratio([vp, vn, iv], [ib_p, ib_n, vshort]);
            if !point.return_ratio.is_finite() {
                return Err(error(format!("undefined PSTB return ratio at {hz} Hz")));
            }
            Ok(())
        })?;

        let mut multipliers = self.monodromy_columns()?.spectrum()?;
        multipliers.resize(dim, Z::default());
        if multipliers.iter().any(|mu| !mu.abs().is_finite()) {
            return Err(error("non-finite PSTB Floquet multiplier"));
        }
        multipliers.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
        let max_h = self
            .steps
            .iter()
            .map(|s| s.end - s.start)
            .fold(0., f64::max);
        let max_hz = frequencies.iter().copied().fold(0., f64::max);
        Ok(PstbReport {
            max_omega_h: TAU * (max_hz * max_h),
            points,
            multipliers,
        })
    }
}
