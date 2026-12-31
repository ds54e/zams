//! Moving stability margins for a closed DC loop with a series voltage probe.
//!
//! The sweep and safeguarded Newton iterations use the same frozen G + jωC.
//! Only the two accepted frequencies need parameter stamps. Each injection
//! uses a complex transpose solve, and, for nonlinear circuits, a real and
//! imaginary DC transpose solve. The solve count is independent of the number
//! of requested parameters. Writing the gradients costs linear space.
//!
//! Use [Circuit::stb_adjoint] with a logarithmic [StbSweep]. As with ordinary
//! STB, the band must cover the crossings and the grid must resolve narrow
//! resonances. The independent closed-loop pole check uses the lumped pencil
//! and size limits of [Circuit::pole_zero_with_workers].

use super::lti::{FrozenMatrix, SWEEP_CHUNKS};
use super::{Circuit, DcopCache, NamedSource, Source, SourceMultiplier};
use crate::linear::Backend;
use crate::sparse_lu::{ComplexGpLu, SparseLuBackend};
use crate::{
    error, AcMismatchParameter, AcScale, AcSweep, Complex64 as Z, Node, Result, StabilityPoint,
    StbSweep, XfPath, XfSource, GROUND,
};
use std::f64::consts::{FRAC_PI_2, LN_10, PI, TAU};
use std::sync::Arc;

/// Orient the zero-volt probe from the return terminal to the drive terminal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoopGain {
    /// Bidirectional (Y12 + Y21) / (Y11 + Y22).
    Tian,
    /// Directed double injection (Y12 - Y21) / (Y11 + Y22 + 2 Y21).
    Middlebrook,
}

/// Complex response and partial frequency derivative at a refined crossing.
#[derive(Clone, Copy, Debug)]
pub struct Crossing {
    pub frequency_hz: f64,
    pub return_ratio: Z,
    pub d_t_d_hz: Z,
}

/// Absolute derivatives per unit of a real card parameter.
#[derive(Clone, Debug)]
pub struct MarginGradient {
    pub parameter: String,
    pub nominal: f64,
    /// Fixed-frequency derivatives, including the operating-point shift.
    pub d_t_at_unity: Z,
    pub d_t_at_phase_crossing: Z,
    /// Derivatives of the moving frequencies and margins.
    pub d_unity_gain_hz: f64,
    pub d_phase_margin_deg: f64,
    pub d_phase_crossing_hz: f64,
    pub d_gain_margin_db: f64,
}

#[derive(Debug)]
pub struct StbAdjoint {
    /// Logarithmic search grid in increasing frequency order.
    pub points: Vec<StabilityPoint>,
    pub unity_gain: Crossing,
    pub phase_crossing: Crossing,
    pub phase_margin_deg: f64,
    pub gain_margin_db: f64,
    /// Same order as the requested parameters.
    pub gradients: Vec<MarginGradient>,
}

const ONE: Z = Z::new(1., 0.);
const ROOT_TOL: f64 = 64. * f64::EPSILON;
// Dimensionless slopes per log Hz make the same test meaningful at Hz and GHz.
const MIN_SLOPE: f64 = 1e-7;

#[derive(Clone, Copy)]
struct Probe {
    branch: Node,
    p: Node,
    n: Node,
    mode: LoopGain,
}

/// Reused by all factorizations in one frequency lane.
struct Injections {
    v: Vec<Z>,
    i: Vec<Z>,
    h: Vec<Z>,
}

impl Injections {
    fn new(n: usize) -> Self {
        Self {
            v: vec![Z::default(); n],
            i: vec![Z::default(); n],
            h: vec![Z::default(); n],
        }
    }

    fn sample(
        &mut self,
        probe: Probe,
        matrix: &FrozenMatrix,
        hz: f64,
        lu: &ComplexGpLu,
        work: &mut [Z],
    ) -> Result<Sample> {
        let Self { v, i, h } = self;
        let (b, p, n) = (probe.branch.0, probe.p.0, probe.n.0);
        let mut inject = |x: &mut [Z], row: usize| -> Result<()> {
            x.fill(Z::default());
            x[row] = ONE;
            lu.solve(x, work);
            if x.iter().any(|z| !z.is_finite()) {
                return Err(error(format!("non-finite STB injection at {hz} Hz")));
            }
            Ok(())
        };
        inject(v, b)?;
        inject(i, p)?;
        let (vp, vn, iv, ip) = (v[p], v[n], v[b], i[b]);
        let singular = || error(format!("singular STB probe at {hz} Hz"));
        if (vp - vn - ONE).abs() > f64::EPSILON.sqrt() {
            return Err(singular());
        }

        // For either ratio T + 1 = 1/D. Differentiate D before scaling by
        // -1/D². The unit constraints imply dVp = dVn and dIp = dIn.
        let (t, d, scale, hv, hi) = match probe.mode {
            LoopGain::Tian => {
                inject(i, n)?;
                let (ineg, vs) = (i[b], i[n]);
                if (ip - ineg - ONE).abs() > f64::EPSILON.sqrt() {
                    return Err(singular());
                }
                let (t, d) = StabilityPoint::tian_parts([vp, vn, iv], [ip, ineg, vs]);
                let scale = (ip * vp).abs() + (ineg * vn).abs() + 2. * (iv * vs).abs();
                (t, d, scale, [ip + ineg, vs * -2.], [vp + vn, iv * -2.])
            }
            LoopGain::Middlebrook => {
                let d = ip - vn;
                (
                    (vp - ip) / d,
                    d,
                    ip.abs() + vn.abs(),
                    [ONE * -1., Z::default()],
                    [ONE, Z::default()],
                )
            }
        };
        if !scale.is_finite() || !d.is_finite() || d.abs() <= ROOT_TOL * scale {
            return Err(singular());
        }
        // hᵀ dx/df = -j 2π (A⁻ᵀ h)ᵀ C x for either constant unit drive.
        let mut charge = |x: &[Z], a: usize, b: usize, seed: [Z; 2]| {
            h.fill(Z::default());
            h[a] = seed[0];
            h[b] = seed[1];
            lu.solve_transpose(h, work);
            matrix.charge_product(h, x)
        };
        let q = charge(v, n, b, hv) + charge(i, b, n, hi);
        let d_t_d_hz = (Z::new(-q.im, q.re) / d / d) * TAU;
        let slope = (d_t_d_hz / t) * hz;
        if !t.abs().is_normal() || !d_t_d_hz.is_finite() || !slope.is_finite() {
            return Err(error(format!("unresolved STB phasor or slope at {hz} Hz")));
        }
        Ok(Sample {
            crossing: Crossing {
                frequency_hz: hz,
                return_ratio: t,
                d_t_d_hz,
            },
            slope,
            voltage_node: if vp.abs() > vn.abs() {
                probe.p
            } else {
                probe.n
            },
        })
    }
}

#[derive(Clone, Copy)]
struct Sample {
    crossing: Crossing,
    // d log(T) / d log(f). Real part is log magnitude, imaginary part radians.
    slope: Z,
    // The larger voltage response has magnitude >= 1/2 by the unit constraint.
    voltage_node: Node,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Target {
    Unity,
    Phase,
}

impl Target {
    fn residual(self, sample: Sample) -> f64 {
        let t = sample.crossing.return_ratio;
        match self {
            Self::Unity => t.abs().ln(),
            // Rotate by π so the target lies on the continuous part of atan2.
            Self::Phase => (-t.im).atan2(-t.re),
        }
    }

    fn slope(self, sample: Sample) -> f64 {
        match self {
            Self::Unity => sample.slope.re,
            Self::Phase => sample.slope.im,
        }
    }

    fn refine(
        self,
        mut left: Sample,
        mut right: Sample,
        sample: &mut impl FnMut(f64) -> Result<Sample>,
    ) -> Result<Sample> {
        // Keep a sign bracket even when the Newton step overshoots a pole.
        for _ in 0..80 {
            let (a, b) = (self.residual(left), self.residual(right));
            let x = if a.abs() < b.abs() { left } else { right };
            let r = self.residual(x);
            let slope = self.slope(x);
            let (lo, hi) = (left.crossing.frequency_hz, right.crossing.frequency_hz);
            // At adjacent frequencies injection roundoff can dominate the
            // remaining log residual. As in frozen STB, accept only a small
            // residual in a resolved bracket, never a jump across a pole.
            let adjacent = lo.next_up() >= hi;
            if r.abs() <= ROOT_TOL || (adjacent && r.abs() <= f64::EPSILON.sqrt()) {
                if slope.abs() <= MIN_SLOPE {
                    return Err(error(format!("grazing {self:?} crossing")));
                }
                return Ok(x);
            }
            if adjacent {
                break;
            }
            let next = x.crossing.frequency_hz * (1. - r / slope);
            let trial = sample(if lo < next && next < hi {
                next
            } else {
                lo.midpoint(hi)
            })?;
            if self.residual(trial).is_sign_positive() == a.is_sign_positive() {
                left = trial;
            } else {
                right = trial;
            }
        }
        Err(error(format!("unresolved {self:?} crossing")))
    }

    // A tangent or a close pair of roots can hide between samples of the same
    // sign. Resolve intervening extrema using the exact logarithmic slope.
    fn extremum(
        self,
        mut a: Sample,
        mut b: Sample,
        sample: &mut impl FnMut(f64) -> Result<Sample>,
    ) -> Result<Sample> {
        for _ in 0..56 {
            let (lo, hi) = (a.crossing.frequency_hz, b.crossing.frequency_hz);
            let mid = lo.midpoint(hi);
            if mid == lo || mid == hi {
                break;
            }
            let x = sample(mid)?;
            if self.slope(x).abs() <= ROOT_TOL {
                return Ok(x);
            }
            if self.slope(x).is_sign_positive() == self.slope(a).is_sign_positive() {
                a = x;
            } else {
                b = x;
            }
        }
        Ok(a)
    }

    fn unique(
        self,
        grid: &[Sample],
        sample: &mut impl FnMut(f64) -> Result<Sample>,
    ) -> Result<Sample> {
        let mut root = None;
        for (index, pair) in grid.windows(2).enumerate() {
            let (a, b) = (pair[0], pair[1]);
            let (fa, fb) = (self.residual(a), self.residual(b));
            if self == Self::Phase && (fa - fb).abs() > PI {
                // Skip the atan2 branch cut on the positive real ray.
                continue;
            }
            let (sa, sb) = (self.slope(a), self.slope(b));
            if sa * sb < 0. && fa.signum() == fb.signum() {
                let turn = self.extremum(a, b, sample)?;
                let ft = self.residual(turn);
                if ft.abs() <= 1e-11 {
                    return Err(error(format!("grazing {self:?} crossing")));
                }
                if ft.signum() != fa.signum() && (self != Self::Phase || (ft - fa).abs() < PI) {
                    return Err(error(format!("multiple {self:?} crossings")));
                }
            }
            // Count an on-grid root only on arrival.
            if (index == 0 && fa.abs() <= ROOT_TOL)
                || fb.abs() <= ROOT_TOL
                || (fa.abs() > ROOT_TOL && fa.signum() != fb.signum())
            {
                if root.is_some() {
                    return Err(error(format!("multiple {self:?} crossings")));
                }
                root = Some(self.refine(a, b, sample)?);
            }
        }
        let x = root.ok_or_else(|| error(format!("missing {self:?} crossing")))?;
        if self.slope(x) >= -MIN_SLOPE {
            return Err(error(format!("expected a falling {self:?} crossing")));
        }
        Ok(x)
    }
}

fn search_grid(mut sweep: AcSweep) -> Result<Vec<f64>> {
    sweep.validate()?;
    sweep.points = match sweep.scale {
        AcScale::Dec => sweep.points.max(32),
        AcScale::Oct => sweep.points.max(10),
        AcScale::Lin => return Err(error("STB adjoint needs a logarithmic sweep")),
    };
    let mut grid = sweep.fixed_frequencies()?;
    if grid.last().is_some_and(|&f| f < sweep.stop) {
        grid.push(sweep.stop);
    }
    if grid.len() < 2 {
        return Err(error("STB adjoint needs a nonempty frequency interval"));
    }
    Ok(grid)
}

impl Probe {
    fn locate(
        self,
        matrix: &FrozenMatrix,
        dimension: usize,
        grid: &[f64],
        workers: usize,
    ) -> Result<(Vec<StabilityPoint>, Sample, Sample)> {
        let init = || Ok(Injections::new(dimension));
        let samples =
            matrix.sweep_with_workers(grid, workers, init, |lane, _, hz, lu, work, _| {
                lane.sample(self, matrix, hz, lu, work)
            })?;
        for pair in samples.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            let rotation = b.crossing.return_ratio / a.crossing.return_ratio;
            let width = (b.crossing.frequency_hz / a.crossing.frequency_hz).ln();
            if !rotation.is_finite()
                || rotation.re <= 0.
                || width * a.slope.im.abs().max(b.slope.im.abs()) >= FRAC_PI_2
            {
                return Err(error(
                    "unresolved STB phase turn, refine the frequency grid",
                ));
            }
        }
        let mut lane = init()?;
        let mut sample =
            matrix.sampler(|_, hz, lu, work, _| lane.sample(self, matrix, hz, lu, work))?;
        let u = Target::Unity.unique(&samples, &mut sample)?;
        let g = Target::Phase.unique(&samples, &mut sample)?;
        let points = samples
            .into_iter()
            .map(|s| StabilityPoint {
                frequency_hz: s.crossing.frequency_hz,
                return_ratio: s.crossing.return_ratio,
            })
            .collect();
        Ok((points, u, g))
    }
}

impl Circuit {
    /// Differentiate the unique falling unity and −180° crossings. Reject
    /// missing, unresolved, grazing or multiple crossings, marginal or growing
    /// closed-loop modes, and nonpositive margins. The search uses at least
    /// 32 intervals per decade (10 per octave), including the requested stop.
    ///
    /// The parameter convention is that of [Circuit::ac_mismatch]. MOS1
    /// `.vto` is also accepted for signed `.vth0`. The probe is the sole AC
    /// excitation, so deck AC phasors do not contribute. Use 1..=20 workers.
    pub fn stb_adjoint(
        &self,
        spec: &StbSweep,
        mode: LoopGain,
        parameters: &[AcMismatchParameter],
        workers: usize,
        backend: &Backend,
    ) -> Result<StbAdjoint> {
        if parameters.is_empty() || !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("STB adjoint requires parameters and 1..=20 workers"));
        }
        let (branch, p, n, source) = self.stability_probe(&spec.probe)?;
        if source.value(0.) != 0. || self.source_bias(&spec.probe, 0., false) != Some(0.) {
            return Err(error("STB requires a zero-volt probe"));
        }
        let probe = Probe { branch, p, n, mode };
        let grid = search_grid(spec.sweep)?;
        self.check_ac_sensitivity_devices()?;
        self.reject_bjt_delay()?;
        self.reject_osdi_delay()?;
        let mut axes = parameters.to_vec();
        for axis in &mut axes {
            if let AcMismatchParameter::Primitive(name) = axis {
                if let Some((owner, suffix)) = name.rsplit_once('.') {
                    if suffix.eq_ignore_ascii_case("vto") && self.mos1_instance(owner).is_some() {
                        *name = format!("{owner}.vth0");
                    }
                }
            }
        }

        // Separate workspace so the requested parallelism and the auxiliary
        // current drive never change a caller's solver or source table.
        let mut circuit = self.worker_clone()?;
        circuit.set_osdi_workers(workers);
        let current = (mode == LoopGain::Middlebrook).then(|| circuit.stb_current_drive(p, &axes));
        // Reuse a cold bias across all compatible AC analyses, including both
        // root readouts. Keep this cache local to the private worker.
        DcopCache::new().attach(&mut circuit);
        // Positive scalar margins cannot exclude an unobserved unstable mode.
        let poles = circuit.pole_zero_with_workers(None, (p, n), workers)?;
        if poles
            .poles
            .iter()
            .any(|z| !z.is_finite() || z.re >= -ROOT_TOL * z.abs())
        {
            return Err(error("unstable or marginal closed-loop STB pole"));
        }

        let backend = &backend.limited_workers(workers);
        let (points, u, g) = circuit.with_lti(backend, |_, bias, matrix| {
            probe.locate(&matrix, bias.len(), &grid, workers)
        })?;
        let t = u.crossing.return_ratio;
        let phase_margin_deg = (PI + t.im.atan2(t.re)).to_degrees();
        let gain_margin_db = -20. * g.crossing.return_ratio.abs().log10();
        if u.crossing.frequency_hz >= g.crossing.frequency_hz
            || phase_margin_deg <= 0.
            || gain_margin_db <= 0.
        {
            return Err(error("nonpositive or ambiguous STB margins"));
        }
        // An empty projection column retains the physical derivatives without
        // allocating an identity matrix for an unrelated statistical analysis.
        let (labels, du, dg) = match current {
            None => {
                let hz = [u.crossing.frequency_hz, g.crossing.frequency_hz];
                let response =
                    circuit.stb_mismatch(&hz, &spec.probe, &axes, &[[]], None, backend)?;
                let mut points = response.points.into_iter();
                let mut take = |root: Sample| -> Result<_> {
                    let point = points
                        .next()
                        .ok_or_else(|| error("missing STB derivative"))?;
                    let target = root.crossing.return_ratio;
                    if (point.return_ratio - target).abs() > 1e-10 * target.abs() {
                        return Err(error("inconsistent STB adjoint operating point"));
                    }
                    Ok(point.derivatives)
                };
                (response.parameters, take(u)?, take(g)?)
            }
            Some(current) => {
                let voltage = circuit.xf_source(&spec.probe)?;
                let at = |root: Sample| {
                    let paths = [
                        XfPath {
                            excitation: &[(current.clone(), ONE)],
                            output: (branch, GROUND),
                        },
                        XfPath {
                            excitation: &[(voltage.clone(), ONE)],
                            output: (root.voltage_node, GROUND),
                        },
                    ];
                    let hz = root.crossing.frequency_hz;
                    // Both XF paths include -hᵀ (∂A/∂p) x and the DC adjoint
                    // contraction of -hᵀ (∂A/∂bias) x against -∂Fdc/∂p.
                    let response =
                        circuit.ac_ratio_mismatch(&[hz], paths, &axes, &[[]], None, backend)?;
                    let point = &response.points[0];
                    let (ip, v) = (&point.numerator, &point.denominator);
                    let vn = if root.voltage_node == p {
                        v.output - ONE
                    } else {
                        v.output
                    };
                    let d = ip.output - vn;
                    if ((root.crossing.return_ratio + ONE) * d - ONE).abs() > 1e-10 {
                        return Err(error("inconsistent STB injection adjoints"));
                    }
                    // T + 1 = 1/(Ip - Vn) and dVn = dVp. Either voltage
                    // readout therefore gives the same absolute derivative.
                    let dt = ip
                        .derivatives
                        .iter()
                        .zip(&v.derivatives)
                        .map(|(&di, &dv)| (dv - di) / d / d)
                        .collect::<Vec<_>>();
                    Ok((response.parameters, dt))
                };
                let (labels, du) = at(u)?;
                let (_, dg) = at(g)?;
                (labels, du, dg)
            }
        };
        let gradients = labels
            .into_iter()
            .zip(du)
            .zip(dg)
            .map(|((axis, du), dg)| gradient(axis, u, g, du, dg))
            .collect::<Result<_>>()?;
        Ok(StbAdjoint {
            points,
            unity_gain: u.crossing,
            phase_crossing: g.crossing,
            phase_margin_deg,
            gain_margin_db,
            gradients,
        })
    }

    // Register the unit current RHS for the paired XF adjoints on our private
    // copy. Like FRA's test tone this adds no unknown, load or DC excitation.
    fn stb_current_drive(&mut self, p: Node, axes: &[AcMismatchParameter]) -> XfSource {
        let mut name = "istb_injection".to_owned();
        // A misspelled user axis must never bind to the internal drive.
        while self.core.named_sources.contains_key(&name)
            || self.core.branches.contains_key(&name)
            || axes.iter().any(|axis| {
                matches!(axis, AcMismatchParameter::Primitive(key)
                if key.split('.').next().is_some_and(|s| s.eq_ignore_ascii_case(&name)))
            })
        {
            name.push('_');
        }
        let index = self.core.sources.len();
        self.add_test_tone(p, Source::Dc(0.));
        Arc::make_mut(&mut self.core).named_sources.insert(
            name.clone(),
            NamedSource {
                index,
                ac: Z::default(),
                multiplier: SourceMultiplier::ONE,
            },
        );
        XfSource::Current(name)
    }
}

fn gradient(
    (parameter, nominal): (String, f64),
    u: Sample,
    g: Sample,
    du: Z,
    dg: Z,
) -> Result<MarginGradient> {
    // Implicit differentiation in log frequency. d log T = d log |T| + j dφ.
    // The total real component vanishes at unity and the imaginary one at −π.
    let a = du / u.crossing.return_ratio;
    let b = dg / g.crossing.return_ratio;
    let d_log_u = -a.re / u.slope.re;
    let d_log_g = -b.im / g.slope.im;
    let d_unity_gain_hz = u.crossing.frequency_hz * d_log_u;
    let d_phase_margin_deg = (a.im + u.slope.im * d_log_u).to_degrees();
    let d_phase_crossing_hz = g.crossing.frequency_hz * d_log_g;
    let d_gain_margin_db = -20. / LN_10 * (b.re + g.slope.re * d_log_g);
    if !du.is_finite()
        || !dg.is_finite()
        || [
            nominal,
            d_unity_gain_hz,
            d_phase_margin_deg,
            d_phase_crossing_hz,
            d_gain_margin_db,
        ]
        .iter()
        .any(|d| !d.is_finite())
    {
        return Err(error(format!("non-finite STB derivative for {parameter}")));
    }
    Ok(MarginGradient {
        parameter,
        nominal,
        d_t_at_unity: du,
        d_t_at_phase_crossing: dg,
        d_unity_gain_hz,
        d_phase_margin_deg,
        d_phase_crossing_hz,
        d_gain_margin_db,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_netlist;

    const NAMES: [&str; 9] = [
        "Rc", "Cc", "Rload", "Cload", "M6.w", "M6.l", "M6.vto", "M6.kp", "Rbias",
    ];
    const NOMINAL: [f64; 9] = [200., 3e-12, 30e3, 4e-12, 80e-6, 1e-6, -0.45, 70e-6, 75e3];

    fn axis(name: &str) -> AcMismatchParameter {
        AcMismatchParameter::Primitive(name.into())
    }

    fn band(start: f64, stop: f64) -> StbSweep {
        StbSweep {
            probe: "Vloop".into(),
            sweep: AcSweep {
                scale: AcScale::Dec,
                start,
                stop,
                points: 40,
            },
        }
    }

    // M1/M2 differential pair, M3/M4 mirror, M6 common-source output.
    // M0 sets the M5 tail and M7 sink. A separate M6 model makes its signed
    // VTO and KP independent card axes. Rc and Cc form the Miller branch.
    fn buffer([rc, cc, rl, cl, w, l, vto, kp, rb]: [f64; 9]) -> Result<Circuit> {
        parse_netlist(&format!(
            "* Miller-compensated CMOS unity-gain buffer
.option reltol=1e-12 abstol=1e-17 vntol=1e-14
Vdd dd 0 2.5
Vin ref 0 1.15 AC 1
Vloop out fb 0
Rbias dd b {rb:e}
M0 b b 0 0 n w=10u l=1u
M5 tail b 0 0 n w=20u l=1u
M1 mir fb tail 0 n w=14u l=1u
M2 x ref tail 0 n w=14u l=1u
M3 mir mir dd dd p w=24u l=1u
M4 x mir dd dd p w=24u l=1u
M6 out x dd dd driver w={w:e} l={l:e}
M7 out b 0 0 n w=50u l=1u
Rc x z {rc:e}
Cc z out {cc:e}
Rload out 0 {rl:e}
Cload out 0 {cl:e}
.model n NMOS(level=1 vto=0.43 kp=160u lambda=0.04 tox=15n cgso=2e-10 cgdo=2e-10)
.model p PMOS(level=1 vto=-0.45 kp=70u lambda=0.05 tox=15n cgso=2e-10 cgdo=2e-10)
.model driver PMOS(level=1 vto={vto:e} kp={kp:e} lambda=0.05 tox=15n cgso=2e-10 cgdo=2e-10)"
        ))
    }

    // Independent oracle. Rebuild and rebias each perturbed deck, bisect the
    // ordinary STB responses in Hz using fixed brackets unrelated to Newton.
    fn oracle(circuit: &Circuit, mode: LoopGain, hz: [f64; 2]) -> Result<([f64; 4], [Z; 2])> {
        let sweep = match mode {
            LoopGain::Tian => Circuit::stb_sweep_with_workers,
            LoopGain::Middlebrook => Circuit::directed_stb_sweep_with_workers,
        };
        let eval = |grid: &[f64]| sweep(circuit, grid, "Vloop", 1, &Backend::Sparse);
        let mut lo = [5e6, 35e6];
        let mut hi = [35e6, 160e6];
        let before =
            |s: &[StabilityPoint]| [s[0].return_ratio.abs() > 1., s[1].return_ratio.im < 0.];
        assert_eq!(before(&eval(&lo)?), [true; 2]);
        assert_eq!(before(&eval(&hi)?), [false; 2]);
        for _ in 0..52 {
            let mid = [lo[0].midpoint(hi[0]), lo[1].midpoint(hi[1])];
            for (k, left) in before(&eval(&mid)?).into_iter().enumerate() {
                if left {
                    lo[k] = mid[k];
                } else {
                    hi[k] = mid[k];
                }
            }
        }
        let points = eval(&[lo[0], lo[1], hz[0], hz[1]])?;
        let (u, g) = (points[0].return_ratio, points[1].return_ratio);
        assert!(g.re < 0. && g.im.abs() < 1e-12 && (u.abs() - 1.).abs() < 1e-12);
        Ok((
            [
                lo[0],
                180. + u.im.atan2(u.re).to_degrees(),
                lo[1],
                -20. * g.abs().log10(),
            ],
            [points[2].return_ratio, points[3].return_ratio],
        ))
    }

    fn shifted(j: usize, delta: f64) -> Result<Circuit> {
        let mut p = NOMINAL;
        p[j] += delta;
        buffer(p)
    }

    #[test]
    fn miller_cmos_two_step_rebiased_oracle() -> Result<()> {
        let c = buffer(NOMINAL)?;
        let spec = band(1e3, 500e6);
        for mode in [LoopGain::Tian, LoopGain::Middlebrook] {
            let report = c.stb_adjoint(&spec, mode, &NAMES.map(axis), 1, &Backend::Sparse)?;
            let hz = [
                report.unity_gain.frequency_hz,
                report.phase_crossing.frequency_hz,
            ];
            let values = [hz[0], report.phase_margin_deg, hz[1], report.gain_margin_db];
            println!("{mode:?} [UGBW Hz, PM deg, phase crossing Hz, GM dB] {values:?}");
            let (reference, _) = oracle(&c, mode, hz)?;
            for (value, expected) in values.into_iter().zip(reference) {
                assert!((value / expected - 1.).abs() < 1e-11);
            }
            assert_eq!(report.gradients.len(), NOMINAL.len());
            let mut worst = [0_f64; 6];
            for (j, d) in report.gradients.iter().enumerate() {
                assert!((d.nominal / NOMINAL[j] - 1.).abs() < 1e-14);
                let adj = [
                    d.d_unity_gain_hz,
                    d.d_phase_margin_deg,
                    d.d_phase_crossing_hz,
                    d.d_gain_margin_db,
                ];
                for step in [4e-5, 2e-5] {
                    let h = NOMINAL[j].abs() * step;
                    let (high, plus) = oracle(&shifted(j, h)?, mode, hz)?;
                    let (low, minus) = oracle(&shifted(j, -h)?, mode, hz)?;
                    let mut check = |k: usize, err: f64| {
                        assert!(
                            err <= 1e-6,
                            "{mode:?} {} h/p={step:e} column {k} relative error {err:e}",
                            d.parameter
                        );
                        worst[k] = worst[k].max(err);
                    };
                    for k in 0..4 {
                        let fd = (high[k] - low[k]) / (2. * h);
                        check(k, (adj[k] / fd - 1.).abs());
                    }
                    for (k, dt) in [d.d_t_at_unity, d.d_t_at_phase_crossing]
                        .into_iter()
                        .enumerate()
                    {
                        let fd = (plus[k] - minus[k]) * (0.5 / h);
                        check(4 + k, (dt - fd).abs() / fd.abs());
                    }
                }
            }
            println!(
                "{mode:?} worst relative errors over 9 axes and 2 steps [UGBW, PM, f180, GM, dT at UGBW, dT at f180] {worst:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn freezing_the_bias_loses_bias_and_transistor_gradients() -> Result<()> {
        let c = buffer(NOMINAL)?;
        let spec = band(1e3, 500e6);
        let bias = c.feedback_bias()?.x;
        let adj = c.stb_adjoint(&spec, LoopGain::Tian, &NAMES.map(axis), 1, &Backend::Sparse)?;
        // Change each card while explicitly holding *all* terminal voltages
        // at the nominal OP. This drops just the bias contribution to dY.
        for j in [7, 8] {
            let h = NOMINAL[j] * 4e-5;
            let frozen = |delta| -> Result<_> {
                let r = shifted(j, delta)?.stb_sweep_at_state(
                    &[5e6, 35e6, 160e6],
                    "Vloop",
                    (0., &bias),
                    1,
                )?;
                Ok([r.unity_gain_hz.unwrap(), r.phase_margin_deg.unwrap()])
            };
            let (hi, lo) = (frozen(h)?, frozen(-h)?);
            let d = &adj.gradients[j];
            for (k, full) in [d.d_unity_gain_hz, d.d_phase_margin_deg]
                .into_iter()
                .enumerate()
            {
                let explicit = (hi[k] - lo[k]) / (2. * h);
                let error = (explicit / full - 1.).abs();
                println!(
                    "{} frozen OP {} relative error {error:e}",
                    d.parameter,
                    ["UGBW", "PM"][k]
                );
                assert!(error.is_finite() && error > 0.25);
            }
        }
        Ok(())
    }

    fn bits(r: &StbAdjoint) -> Vec<u64> {
        let mut v = vec![r.phase_margin_deg, r.gain_margin_db];
        for s in &r.points {
            v.extend([s.frequency_hz, s.return_ratio.re, s.return_ratio.im]);
        }
        for x in [r.unity_gain, r.phase_crossing] {
            v.extend([
                x.frequency_hz,
                x.return_ratio.re,
                x.return_ratio.im,
                x.d_t_d_hz.re,
                x.d_t_d_hz.im,
            ]);
        }
        for d in &r.gradients {
            v.extend([
                d.nominal,
                d.d_t_at_unity.re,
                d.d_t_at_unity.im,
                d.d_t_at_phase_crossing.re,
                d.d_t_at_phase_crossing.im,
                d.d_unity_gain_hz,
                d.d_phase_margin_deg,
                d.d_phase_crossing_hz,
                d.d_gain_margin_db,
            ]);
        }
        v.into_iter().map(f64::to_bits).collect()
    }

    #[test]
    fn inspection_preserves_stb_injection_and_transpose_bits() -> Result<()> {
        let c = buffer(NOMINAL)?;
        let (branch, p, n, _) = c.stability_probe("Vloop")?;
        let grid = band(1e3, 500e6).sweep.frequencies()?;
        for mode in [LoopGain::Tian, LoopGain::Middlebrook] {
            let probe = Probe { branch, p, n, mode };
            let run = |observe, workers| {
                c.with_lti(&Backend::Sparse, |_, bias, matrix| {
                    matrix.parallel_sweep(&grid, workers, |hz, lu, work| {
                        if observe {
                            let before = lu.stats();
                            let meta = lu.plan_metadata().unwrap();
                            assert_eq!(meta.dimension, bias.len());
                            assert_eq!(
                                (meta.lower_nnz, meta.upper_nnz),
                                (before.nnz_l, before.nnz_u)
                            );
                            assert_eq!(lu.stats(), before);
                        }
                        let s = Injections::new(bias.len()).sample(probe, &matrix, hz, lu, work)?;
                        let t = s.crossing.return_ratio;
                        let d = s.crossing.d_t_d_hz;
                        Ok([t.re, t.im, d.re, d.im, s.slope.re, s.slope.im].map(f64::to_bits))
                    })
                })
            };
            let expected = run(false, 1)?;
            for (observe, workers) in [(true, 1), (false, 4), (true, 4)] {
                assert_eq!(run(observe, workers)?, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn one_and_four_workers_are_bit_identical() -> Result<()> {
        let c = buffer(NOMINAL)?;
        for mode in [LoopGain::Tian, LoopGain::Middlebrook] {
            let run = |n| {
                c.stb_adjoint(
                    &band(1e3, 500e6),
                    mode,
                    &NAMES.map(axis),
                    n,
                    &Backend::Sparse,
                )
            };
            assert_eq!(bits(&run(1)?), bits(&run(4)?));
        }
        assert!(c.xf_source("istb_injection").is_err());
        Ok(())
    }

    const TWO_POLES: &str = "Vloop p n 0
Rp p 0 1
G1 0 x n 0 1
R1 x 0 1
C1 x 0 1
G2 0 y x 0 1
R2 y 0 1
C2 y 0 1";

    fn reject(deck: &str, message: &str) -> Result<()> {
        let c = parse_netlist(deck)?;
        let err = c
            .stb_adjoint(
                &band(0.01, 4.),
                LoopGain::Tian,
                &[axis("Rp")],
                1,
                &Backend::Sparse,
            )
            .unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
        Ok(())
    }

    #[test]
    fn grazing_and_double_crossings_between_samples() -> Result<()> {
        // T = k s/(1+s)^2 touches unity at ω = 1 for k = 2.
        // Both roots of the slightly higher peak lie in one grid interval.
        for (k, message) in [(2., "grazing Unity"), (2.00001, "multiple Unity")] {
            reject(&format!("{TWO_POLES}\nGa p 0 x y {k}"), message)?;
        }
        // T = (8.5 + 0.5s + s²)/(1+s)^3. Im(T) is proportional to
        // -ω(ω²-5)² and T(j√5) = -1/4. The unity crossing is simple.
        let three =
            format!("{TWO_POLES}\nG3 0 z y 0 1\nR3 z 0 1\nC3 z 0 1\nGa p 0 x 0 1\nGb 0 p y 0 1.5");
        reject(&format!("{three}\nGc p 0 z 0 9"), "grazing Phase")?;
        reject(&format!("{three}\nGc p 0 z 0 9.00001"), "multiple Phase")
    }

    #[test]
    fn directed_probe_cancels_reciprocal_feedthrough_at_grid_endpoints() -> Result<()> {
        // A capacitor across the probe adds equal off-diagonals to the
        // two-port. The directed transfer remains (2-s)/(1+s)².
        let c = parse_netlist(&format!(
            "{TWO_POLES}\nGa p 0 y 0 3\nGb 0 p x 0 1\nCbridge p n 1\nIstb_injection p 0 0"
        ))?;
        let u = ((13_f64.sqrt() - 1.) / 2.).sqrt();
        let mut spec = band(u / TAU, 5_f64.sqrt() / TAU);
        spec.sweep.scale = AcScale::Oct;
        let run = |axes: &[AcMismatchParameter]| {
            c.stb_adjoint(&spec, LoopGain::Middlebrook, axes, 1, &Backend::Auto)
        };
        let r = run(&["Ga", "Cbridge"].map(axis))?;
        assert_eq!(r.unity_gain.frequency_hz, spec.sweep.start);
        assert_eq!(r.phase_crossing.frequency_hz, spec.sweep.stop);
        for (k, root) in [r.unity_gain, r.phase_crossing].into_iter().enumerate() {
            let s = Z::new(0., TAU * root.frequency_hz);
            let inv = ONE / (ONE + s);
            let expected = (ONE * 2. - s) * inv * inv;
            let slope = Z::new(0., -TAU) * (inv * inv + expected * inv * 2.);
            assert!((root.return_ratio - expected).abs() < 1e-13);
            assert!((root.d_t_d_hz - slope).abs() < 1e-12);
            let dt = |d: &MarginGradient| [d.d_t_at_unity, d.d_t_at_phase_crossing][k];
            assert!((dt(&r.gradients[0]) - inv * inv).abs() < 1e-13);
            assert!(dt(&r.gradients[1]).abs() < 1e-13);
        }
        assert!(run(&[axis("istb_injection_.dc")]).is_err());
        assert!(c.xf_source("istb_injection_").is_err());
        Ok(())
    }

    #[test]
    fn missing_crossings_invalid_probes_and_hidden_instability() -> Result<()> {
        reject("Vloop p n 0\nRp p 0 1\nGa p 0 n 0 0.5", "missing Unity")?;
        reject(
            "Vloop p n 0\nRp p 0 1\nCp p 0 1\nGa p 0 n 0 2",
            "missing Phase",
        )?;
        reject("Vloop p n 1\nRp p 0 1", "zero-volt")?;
        reject("Vloop p 0 0\nRp p 0 1", "non-ground")?;
        reject("Iloop p n 0\nRp p 0 1", "unknown independent source")?;
        // These two crossings have positive margins, even with an unrelated
        // negative conductance driving an unobservable pole at +1 rad/s.
        let stable = format!("{TWO_POLES}\nGa p 0 y 0 3\nGb 0 p x 0 1");
        let c = parse_netlist(&stable)?;
        let r = c.stb_adjoint(
            &band(0.01, 4.),
            LoopGain::Tian,
            &[axis("Ga")],
            1,
            &Backend::Sparse,
        )?;
        assert!((r.phase_crossing.frequency_hz * TAU - 5_f64.sqrt()).abs() < 1e-12);
        assert!((r.gain_margin_db - 20. * 2_f64.log10()).abs() < 1e-12);
        reject(
            &format!("{stable}\nRu u 0 1\nCu u 0 1\nGu 0 u u 0 2"),
            "unstable",
        )
    }
}
