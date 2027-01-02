//! Projection of independent stationary processes onto discrete shooting adjoints.
use super::*;
use crate::complex::{ComplexSum, ScaledPower};
use crate::device::NoiseDensity;
#[cfg(test)]
use crate::PowerLaw;
use crate::{Circuit, HbPhaseNoisePoint};
use std::collections::BTreeMap;

// At the strobe the direct term of (G + s C)^-1 is obtained by restricting
// the state to ker C and projecting the equations onto ker C^T. Solve the
// transpose once for the signed probe, then test each coherent injection.
impl ShootingMesh {
    pub(super) fn check_sampled_white(
        &self,
        probe: (Node, Node),
        sources: &[NoiseSource],
    ) -> Result<()> {
        self.circuit.check_white_guard(
            self.start,
            &self.initial,
            &[(probe.0, 1.), (probe.1, -1.)],
            sources,
        )
    }
}

impl Circuit {
    pub(crate) fn check_white_guard(
        &self,
        t: f64,
        x: &[f64],
        normal: &[(Node, f64)],
        sources: &[NoiseSource],
    ) -> Result<()> {
        let n = x.len();
        let mut injections = Vec::new();
        // The strobe may be sampled only here. Validate even silent
        // sources before deciding whether their transfer matters.
        for source in sources {
            if let Some(pair) = source.pair(n)? {
                // In the high-frequency limit drain and induced gate are in
                // quadrature, so neither real transfer can cancel the other.
                let common = self.noise_tape_row(pair.source);
                for (row, active) in [
                    (pair.drain, pair.drain_amplitude > 0.),
                    (pair.gate, pair.gate_amplitude > 0. && pair.tau > 0.),
                ] {
                    if active {
                        injections.push(vec![(self.noise_tape_row(row), 1.), (common, -1.)]);
                    }
                }
            } else {
                // A zero exponent gives white noise. A rising spectrum
                // also needs at least the same high-frequency rejection.
                let active = match source.power_law(n)? {
                    Some(law) => law.pwr > 0. && law.exp <= 0.,
                    None => source.white_density(n)? > 0.,
                };
                if !active {
                    continue;
                }
                injections.push(
                    source
                        .rows
                        .iter()
                        .map(|&(i, w)| (self.residual_row(i), w))
                        .collect(),
                );
            }
        }
        if injections.is_empty() {
            return Ok(());
        }
        let (g, c) = self.transient_jacobians(t, x)?;
        let nodes = self.high_frequency_nodes();
        let unbounded = |reason| {
            error(format!("sampled PNoise cannot exclude unbounded direct white noise feedthrough ({reason}). Model a bandwidth limit before sampling or use --readout average"))
        };
        let direct = white_feedthrough(&g, &c, nodes, normal, &mut injections)
            .map_err(|e| unbounded(e.to_string()))?;
        if direct {
            return Err(unbounded("nonzero high-frequency transfer".into()));
        }
        Ok(())
    }
}

fn white_feedthrough(
    g: &Matrix,
    c: &Matrix,
    nodes: Option<Vec<Node>>,
    normal: &[(Node, f64)],
    injections: &mut [Vec<(Node, f64)>],
) -> Result<bool> {
    let n = g.dim();
    let general = nodes.is_none();
    let nodes = nodes.unwrap_or_else(|| (0..n).map(Node).collect());
    // Number the required adjoint entries first. An ideal voltage source
    // across a capacitor can leave an unused branch multiplier arbitrary.
    let mut indices = vec![GROUND; n];
    let mut index = |node: Node, count: &mut usize| {
        let rep = nodes.get(node.0).copied().unwrap_or(GROUND);
        if rep == GROUND {
            return GROUND;
        }
        let slot = &mut indices[rep.0];
        if *slot == GROUND {
            *slot = Node(*count);
            *count += 1;
        }
        *slot
    };
    let mut dim = 0;
    for (node, _) in injections.iter_mut().flatten() {
        *node = index(*node, &mut dim);
    }
    let required = dim;
    let map: Vec<_> = (0..n).map(|i| index(Node(i), &mut dim)).collect();
    let at = |pin: Node| map.get(pin.0).copied().unwrap_or(GROUND);
    if required == 0 {
        return Ok(false);
    }
    let count = if general { 2 * dim } else { dim };
    let mut equations = vec![(BTreeMap::new(), 0., 0.); count];
    for &(node, sign) in normal {
        let pin = at(node);
        if pin != GROUND {
            equations[pin.0].1 += sign;
        }
    }
    if equations.iter().all(|e| e.1 == 0.) {
        return Ok(false);
    }
    for (i, &r) in map.iter().enumerate() {
        if r == GROUND {
            continue;
        }
        for &(j, a) in g.row(i) {
            if map[j] != GROUND && a != 0. {
                *equations[map[j].0].0.entry(r.0).or_default() += a;
            }
        }
        if general {
            // Device charge need not be a capacitor Laplacian. Impose
            // C^T h = 0 and G^T h + C^T y = probe without assuming symmetry.
            for &(j, a) in c.row(i) {
                if a != 0. {
                    equations[map[j].0].0.insert(dim + r.0, a);
                    equations[dim + map[j].0].0.insert(r.0, a);
                }
            }
        }
    }

    if general {
        // Enforce homogeneous charge and ideal-source constraints before
        // mixing them with G. A free charge multiplier must not leak into
        // a clamped adjoint entry through rounded back substitution.
        crate::circuit::isolate_zero_constraints(&mut equations, count);
    }
    let h = scaled_adjoint(equations, required, general)?;
    for injection in injections {
        let mut gain = ComplexSum::default();
        let mut magnitude = 0.;
        for &(node, w) in injection.iter() {
            if node != GROUND {
                let v = h[node.0];
                gain.add_product(Complex64::new(v, 0.), Complex64::new(w, 0.));
                magnitude += (v * w).abs();
            }
        }
        // Only allow roundoff relative to terms in this coherent projection.
        // A lone nonzero transfer is significant at any impedance scale.
        if !magnitude.is_finite() || gain.value().re.abs() > 64. * f64::EPSILON * magnitude {
            return Ok(true);
        }
    }
    Ok(false)
}

fn scaled_adjoint(
    mut equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    required: usize,
    general: bool,
) -> Result<Vec<f64>> {
    use crate::linear::{constrained_solution, row_divisor};

    let count = equations.len();
    // Equilibrate both dimensions with exact powers of two before pivoting.
    let mut scale = vec![0_f64; count];
    for (row, rhs, _) in &mut equations {
        let d = row_divisor(row.values().map(|v| v.abs()).fold(0., f64::max));
        *rhs /= d;
        for (&j, v) in row {
            *v /= d;
            scale[j] = scale[j].max(v.abs());
        }
    }
    for d in &mut scale {
        *d = row_divisor(*d);
    }
    for (row, _, _) in &mut equations {
        for (&j, v) in row {
            *v /= scale[j];
        }
    }
    let mut h = if general {
        crate::linear::sampled_adjoint(equations, required)?
    } else {
        constrained_solution(equations, count, 0..required, true)?
    };
    for (v, d) in h.iter_mut().zip(scale) {
        *v /= d;
    }
    Ok(h)
}

#[derive(Clone, Copy)]
enum Drive<'a> {
    Harmonic(&'a [ComplexSum], f64),
    Constant,
    Tr,
    End,
}

impl Drive<'_> {
    // Each source can inject into several residual rows coherently.
    fn gain(self, circuit: &Circuit, source: &NoiseSource, weights: &[DriveWeights]) -> ComplexSum {
        let mut gain = ComplexSum::default();
        for &(node, weight) in &source.rows {
            let g = self.weight(weights, circuit.residual_row(node));
            gain.add_scaled(g, Complex64::new(weight, 0.));
        }
        gain
    }

    fn weight(self, weights: &[DriveWeights], row: Node) -> ComplexSum {
        let select: fn(f64, f64) -> f64 = match self {
            Self::Harmonic(h, _) => return h.get(row.0).copied().unwrap_or_default(),
            Self::Constant => |end, tr| end + 2. * tr,
            Self::Tr => |_, tr| tr,
            Self::End => |end, _| end,
        };
        let component = |w: &DriveWeights| {
            select(
                crate::voltage(&w.end, row),
                w.tr.get(row.0).copied().unwrap_or_default(),
            )
        };
        Complex64::new(component(&weights[0]), weights.get(1).map_or(0., component)).into()
    }
}

// A TR-BDF2 endpoint is also the next step's left evaluation. These
// contributions drive the same sample, including across the period seam.
#[derive(Default)]
struct WhiteNode {
    width: f64,
    gain: Vec<Complex64>,
}

impl WhiteNode {
    fn save(&mut self, width: f64, dim: usize, gain: impl Fn(Node) -> Complex64) {
        self.width = width;
        self.gain.clear();
        self.gain.extend((0..dim).map(|i| gain(Node(i))));
    }
}

struct WhiteSample<'a> {
    drive: Drive<'a>,
    width: f64,
    shared: Option<&'a WhiteNode>,
}

impl WhiteSample<'_> {
    fn power(
        &self,
        circuit: &Circuit,
        source: &NoiseSource,
        weights: &[DriveWeights],
        period: f64,
        psd: f64,
    ) -> f64 {
        let mut gain = self.drive.gain(circuit, source, weights);
        if let Drive::Harmonic(_, fraction) = self.drive {
            return Self::weighted_power(fraction, psd, gain.value());
        }
        let mut width = self.width;
        if let Some(node) = self.shared {
            width += node.width;
            for &(row, weight) in &source.rows {
                if let Some(g) = node.gain.get(circuit.residual_row(row).0) {
                    gain.add_product(*g, Complex64::new(weight, 0.));
                }
            }
        }
        Self::weighted_power(period / width, psd, gain.value())
    }

    fn weighted_power(weight: f64, psd: f64, gain: Complex64) -> f64 {
        gain.power().weighted(psd).weighted(weight).value()
    }
}

struct Trace {
    nodes: Vec<Node>,
    exp: f64,
    gains: Vec<Complex64>,
    mean: ComplexSum,
}

impl Trace {
    // The discrete adjoint already includes the quadrature weights.
    fn project(&self, phases: impl IntoIterator<Item = Complex64>) -> Complex64 {
        self.gains
            .iter()
            .zip(phases)
            .fold(Complex64::default(), |sum, (&g, z)| sum + g * z)
    }
}

// Bound retained storage per orbit. Large or shifted grids can always use
// the streaming fold, which visits the same bands and samples in order.
const CACHE_BYTES: usize = 16 << 20;

// A forced average sweeps the carrier, but its harmonic grid and weighted
// means depend only on the accepted mesh. Each mesh always uses either
// the weighted harmonic basis or the centered stage basis for time averages.
// Frequencies outside the cached window use the same scalar kernel.
pub(super) struct FourierBasis {
    first: i64,
    values: Vec<Complex64>,
}

impl FourierBasis {
    fn row(&self, k: i64, n: usize) -> Option<&[Complex64]> {
        let i = usize::try_from(k.checked_sub(self.first)?)
            .ok()?
            .checked_mul(n)?;
        self.values.get(i..)?.get(..n)
    }
}

// A timing adjoint has no carrier demodulation. Only the stationary
// densities depend on offset, so retain one scaled power per band/source.
pub(super) struct PhaseBands {
    white: f64,
    shifts: Vec<f64>,
    exponents: Vec<f64>,
    powers: Vec<ScaledPower>,
}

impl PhaseBands {
    fn fold(&self, hz: f64) -> Result<(f64, f64)> {
        let mut power = 0.;
        let rows = self.powers.chunks_exact(self.exponents.len().max(1));
        for (&shift, row) in self.shifts.iter().zip(rows) {
            let f = (hz + shift).abs();
            for (&gain, &exp) in row.iter().zip(&self.exponents) {
                power += gain.density(f, exp)?;
            }
        }
        Ok((self.white, power))
    }
}

pub(super) struct Projection<'a> {
    circuit: &'a Circuit,
    period: f64,
    start: f64,
    max_step: f64,
    white: f64,
    pub(super) harmonic: Option<Vec<ComplexSum>>,
    seam_phase: Option<Complex64>,
    next: WhiteNode,
    seam: WhiteNode,
    // Time and normalized quadrature width. Stage gains include the width.
    times: Vec<(f64, f64)>,
    traces: Vec<Trace>,
    pairs: Vec<Vec<crate::noise::PairGain>>,
}

impl<'a> Projection<'a> {
    pub(super) fn new(circuit: &'a Circuit, period: f64, start: f64) -> Self {
        Self {
            circuit,
            period,
            start,
            max_step: 0.,
            white: 0.,
            harmonic: None,
            seam_phase: None,
            next: WhiteNode::default(),
            seam: WhiteNode::default(),
            times: Vec::new(),
            traces: Vec::new(),
            pairs: Vec::new(),
        }
    }

    pub(super) fn share_endpoints(&mut self, hz: f64) {
        self.seam_phase = Some(phase(hz, self.period));
    }

    // One real adjoint for timing, real and imaginary adjoints for forced noise.
    pub(super) fn step(
        &mut self,
        step: &Step,
        first: &[f64],
        weights: &[DriveWeights],
        sources: &mut impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<()> {
        let h = step.end - step.start;
        let middle = step
            .middle
            .as_ref()
            .map_or(step.start + h * 0.5, |m| m.time);
        let dim = first.len();
        let w = DenseStep::TR_WEIGHT;
        let mut initialize = self.max_step == 0.;
        self.max_step = self.max_step.max(h);
        let mut sample = |t,
                          bias: &[f64],
                          drive: Option<Drive>,
                          white: Option<WhiteSample<'_>>|
         -> Result<bool> {
            let mut index = 0;
            let mut pair_index = 0;
            for source in sources(t, bias)? {
                if let Some(pair) = source.pair(dim)? {
                    if initialize {
                        self.pairs.push(Vec::new());
                    }
                    if let Some(drive) = drive {
                        let gains = crate::noise::PairGain::new(pair, |r| {
                            drive.weight(weights, self.circuit.noise_tape_row(r))
                        });
                        self.pairs
                            .get_mut(pair_index)
                            .ok_or_else(|| error("extra shooting drain/gate source"))?
                            .push(gains);
                    }
                    pair_index += 1;
                    continue;
                }
                if let Some(law) = source.power_law(dim)? {
                    if initialize {
                        self.traces.push(Trace {
                            nodes: source.rows.iter().map(|r| r.0).collect(),
                            exp: law.exp,
                            gains: Vec::new(),
                            mean: ComplexSum::default(),
                        });
                    }
                    let trace = self
                        .traces
                        .get_mut(index)
                        .filter(|trace| {
                            trace.exp == law.exp
                                && trace
                                    .nodes
                                    .iter()
                                    .copied()
                                    .eq(source.rows.iter().map(|r| r.0))
                        })
                        .ok_or_else(|| error("inconsistent shooting 1/f sources"))?;
                    if let Some(drive) = drive {
                        let gain =
                            drive.gain(self.circuit, &source, weights).value() * law.pwr.sqrt();
                        trace.gains.push(gain);
                        if let Drive::Harmonic(_, fraction) = drive {
                            trace.mean.add_product(gain, Complex64::new(fraction, 0.));
                        }
                    }
                    index += 1;
                } else {
                    let psd = source.white_density(dim)?;
                    if let Some(w) = &white {
                        self.white += w.power(self.circuit, &source, weights, self.period, psd);
                    }
                }
            }
            if index != self.traces.len() || pair_index != self.pairs.len() {
                return Err(error("inconsistent shooting spectral source count"));
            }
            index += pair_index;
            if let Some(drive) = drive.filter(|_| index != 0) {
                let weight = match drive {
                    Drive::Harmonic(_, fraction) => fraction,
                    Drive::Tr => w * h / self.period,
                    Drive::End if step.middle.is_some() => (1. - 2. * w) * h / self.period,
                    _ => h / self.period,
                };
                self.times.push((t - self.start, weight));
            }
            initialize = false;
            Ok(index != 0)
        };
        if let Some(adjoint) = &self.harmonic {
            // The transfer is already demodulated. Each interval contributes
            // its own share of the endpoint width, even across the seam.
            let mut node = |t, bias: &[f64], width| {
                let drive = Drive::Harmonic(adjoint, width / self.period);
                sample(
                    t,
                    bias,
                    Some(drive),
                    Some(WhiteSample {
                        drive,
                        width,
                        shared: None,
                    }),
                )
            };
            if step.middle.is_some() {
                node(middle, &step.bias, w * h)?;
                node(step.end, &step.state, (1. - 2. * w) * h)?;
                node(step.start, first, w * h)?;
            } else {
                node(step.end, &step.state, h)?;
            }
            return Ok(());
        }
        let tr = step.middle.as_ref().map(|_| Drive::Tr);
        let seam_phase = self.seam_phase.filter(|_| tr.is_some());
        let (mid, end, left) = if let Some(z) = seam_phase {
            // Divide each squared adjoint gain by its quadrature width. In
            // reverse order the following step's left gain is already known,
            // except at the seam, where we rotate the last gain to time zero.
            let right = (1. - 2. * w) * h;
            if self.next.gain.is_empty() {
                self.seam.save(right, dim, |row| {
                    z * Drive::End.weight(weights, row).value()
                });
            }
            let mid = WhiteSample {
                drive: Drive::Tr,
                width: w * h,
                shared: None,
            };
            let end = (!self.next.gain.is_empty()).then_some(WhiteSample {
                drive: Drive::End,
                width: right,
                shared: Some(&self.next),
            });
            let left = (step.start == self.start).then_some(WhiteSample {
                drive: Drive::Tr,
                width: w * h,
                shared: Some(&self.seam),
            });
            (mid, end, left)
        } else {
            (
                WhiteSample {
                    drive: Drive::Constant,
                    width: h,
                    shared: None,
                },
                None,
                None,
            )
        };
        let spectral = sample(middle, &step.bias, tr, Some(mid))?;
        if spectral || end.is_some() {
            sample(step.end, &step.state, Some(Drive::End), end)?;
        }
        if (spectral && tr.is_some()) || left.is_some() {
            sample(step.start, first, tr, left)?;
        }
        if seam_phase.is_some() {
            self.next
                .save(w * h, dim, |row| Drive::Tr.weight(weights, row).value());
        }
        Ok(())
    }

    pub(super) fn output_power(
        mut self,
        hz: f64,
        readout: NoiseReadout,
        mesh: &ShootingMesh,
    ) -> Result<f64> {
        // White power already uses the actual interval widths. Keep the
        // sampled 1/f alias sum over the same physical band on both grids.
        if readout == NoiseReadout::Sampled {
            self.max_step = self.max_step.max(mesh.sampled_band_step);
        }
        let (thermal, flicker) = self.fold(hz, Some((readout, mesh)))?;
        let power = thermal + flicker;
        if !power.is_finite() {
            return Err(error("non-finite PNoise spectrum"));
        }
        Ok(power)
    }

    fn window(&self, demod_hz: f64) -> std::ops::RangeInclusive<i64> {
        let nyquist = 0.5 * self.period / self.max_step;
        let center = -demod_hz * self.period;
        (center - nyquist).floor() as i64..=(center + nyquist).ceil() as i64
    }

    fn period_mean(&self, sample: &dyn Fn(usize) -> Complex64) -> Complex64 {
        let mut mean = ComplexSum::default();
        for (j, &(_, weight)) in self.times.iter().enumerate() {
            mean.add_product(sample(j), Complex64::new(weight, 0.));
        }
        mean.value()
    }

    fn centered(&self, shift: f64, row: &mut [Complex64]) {
        for (z, &(t, _)) in row.iter_mut().zip(&self.times) {
            *z = phase(shift, t);
        }
        let mean = self.period_mean(&|j| row[j]);
        for z in row {
            *z -= mean;
        }
    }

    fn basis(&self, hz: f64, workers: usize) -> Result<Option<FourierBasis>> {
        let window = self.window(hz);
        let first = *window.start();
        let rows = window.end().abs_diff(first) as u128 + 1;
        let n = self.times.len();
        if n == 0 || rows * n as u128 > (CACHE_BYTES / size_of::<Complex64>()) as u128 {
            return Ok(None);
        }
        let mut values = vec![Complex64::default(); rows as usize * n];
        let f0 = self.period.recip();
        let workers = crate::linear::workers_for(workers, values.len(), 4096);
        crate::linear::parallel_chunks(&mut values, n, workers, |start, row| {
            let k = first + (start / n) as i64;
            if self.harmonic.is_some() {
                for (z, &(t, w)) in row.iter_mut().zip(&self.times) {
                    *z = phase(k as f64 * f0, t) * w;
                }
            } else if k != 0 {
                self.centered(k as f64 * f0, row);
            }
        })?;
        Ok(Some(FourierBasis { first, values }))
    }

    fn phase_bands(&self, workers: usize) -> Result<Option<PhaseBands>> {
        // Drain/gate correlation depends on the signed offset at every
        // sample, so it must still be evaluated inside the frequency loop.
        if !self.pairs.is_empty() || (self.times.is_empty() && !self.traces.is_empty()) {
            return Ok(None);
        }
        let count = self.traces.len();
        let f0 = self.period.recip();
        let window = self.window(0.);
        let rows = window.end().abs_diff(*window.start()) as u128 + 1;
        let bytes = rows * size_of::<f64>() as u128
            + count as u128 * (size_of::<f64>() as u128 + rows * size_of::<ScaledPower>() as u128);
        if !f0.is_finite() || (count != 0 && bytes > CACHE_BYTES as u128) {
            return Ok(None);
        }
        let mut bands = PhaseBands {
            white: self.white,
            shifts: Vec::new(),
            exponents: self.traces.iter().map(|t| t.exp).collect(),
            powers: Vec::new(),
        };
        if count == 0 {
            return Ok(Some(bands));
        }
        bands.shifts.reserve_exact(rows as usize);
        bands.shifts.extend(
            window
                .map(|k| k as f64 * f0)
                .filter(|&shift| shift.abs() * self.max_step < 0.5),
        );
        bands
            .powers
            .resize(count * bands.shifts.len(), ScaledPower::from(0.));
        // Give each lane its own phase scratch. Parallelize whole rows only,
        // then fold serially in the original band-major, source-minor order.
        let n = self.times.len();
        let lanes = crate::linear::workers_for(workers, n.saturating_mul(bands.shifts.len()), 4096)
            .min((CACHE_BYTES / size_of::<Complex64>() / n).max(1));
        let chunk = bands.shifts.len().div_ceil(lanes).max(1);
        crate::linear::parallel_indexed_jobs(
            bands.powers.chunks_mut(chunk * count),
            lanes,
            |i, rows| {
                let mut phases = Vec::new();
                for (row, &shift) in rows.chunks_mut(count).zip(&bands.shifts[i * chunk..]) {
                    let samples = self.times.iter().map(|&(t, _)| phase(0. + shift, t));
                    if let [trace] = self.traces.as_slice() {
                        row[0] = trace.project(samples).power();
                        continue;
                    }
                    phases.clear();
                    phases.extend(samples);
                    for (p, trace) in row.iter_mut().zip(&self.traces) {
                        *p = trace.project(phases.iter().copied()).power();
                    }
                }
                Ok(())
            },
        )?;
        Ok(Some(bands))
    }

    // The forced adjoint includes output demodulation, so inject at f+k/T.
    // The timing PPV is periodic: Fourier analyze it at k/T alone, but still
    // evaluate the stationary density at |offset+k/T|. The stage solves
    // already include the local integration weights, even on a nonuniform mesh.
    fn fold(&self, hz: f64, forced: Option<(NoiseReadout, &ShootingMesh)>) -> Result<(f64, f64)> {
        let mut thermal = self.white;
        if self.traces.is_empty() && self.pairs.is_empty() {
            return Ok((thermal, 0.));
        }
        let demod_hz = if forced.is_some() { hz } else { 0. };
        if demod_hz * self.max_step >= 0.5 {
            return Err(error("unresolved shooting 1/f frequency at mesh Nyquist"));
        }
        let f0 = self.period.recip();
        let n = self.times.len();
        if n == 0 || !f0.is_finite() || !(self.max_step > 0. && self.max_step.is_finite()) {
            return Err(error("invalid shooting noise grid"));
        }
        let average = forced.filter(|(r, _)| *r == NoiseReadout::TimeAverage);
        let carrier = average.filter(|_| self.harmonic.is_none()).map(|_| {
            self.times
                .iter()
                .map(|&(t, _)| phase(hz, t))
                .collect::<Vec<_>>()
        });
        let basis = if let Some((_, mesh)) = average {
            mesh.noise_basis
                .get_or_init(|| self.basis(hz, mesh.workers))
                .as_ref()
                .map_err(Clone::clone)?
                .as_ref()
        } else {
            None
        };
        let band = |k: i64, scratch: &mut Vec<_>, add: &mut dyn FnMut(bool, f64)| -> Result<()> {
            let shift = k as f64 * f0;
            let drive = demod_hz + shift;
            if drive.abs() * self.max_step >= 0.5 {
                return Ok(());
            }
            // Borrow weighted harmonic rows and the unshifted carrier directly.
            // Allocate scratch only for rows that actually need synthesis.
            let cached = basis.and_then(|b| b.row(k, n));
            let phases: &[Complex64] = if self.harmonic.is_some() {
                cached.unwrap_or_else(|| {
                    scratch.clear();
                    scratch.extend(self.times.iter().map(|&(t, w)| phase(shift, t) * w));
                    scratch
                })
            } else if let Some(carrier) = &carrier {
                if k == 0 {
                    carrier
                } else if let Some(row) = cached {
                    let samples = carrier.iter().zip(row).map(|(&base, &z)| base * z);
                    // A single trace can consume the products in sample order.
                    if let ([trace], []) = (self.traces.as_slice(), self.pairs.as_slice()) {
                        let gain = trace.project(samples);
                        add(false, gain.power().density(drive.abs(), trace.exp)?);
                        return Ok(());
                    }
                    scratch.clear();
                    scratch.extend(samples);
                    scratch
                } else {
                    scratch.resize(n, Complex64::default());
                    self.centered(shift, scratch);
                    for (z, &base) in scratch.iter_mut().zip(carrier) {
                        *z = base * *z;
                    }
                    scratch
                }
            } else {
                scratch.clear();
                scratch.extend(self.times.iter().map(|&(t, _)| phase(drive, t)));
                scratch
            };
            // Remove the weighted mean only at nonzero harmonics.
            let remove_dc = self.harmonic.is_some() && k != 0;
            let project = |sample: &dyn Fn(usize) -> Complex64, mean: Option<Complex64>| {
                let dc = if remove_dc {
                    mean.unwrap_or_else(|| self.period_mean(sample))
                } else {
                    Complex64::default()
                };
                let mut sum = ComplexSum::default();
                for (j, &z) in phases.iter().enumerate() {
                    sum.add_product(sample(j) - dc, z);
                }
                sum.value()
            };
            let f = (hz + shift).abs();
            for pair in &self.pairs {
                add(true, project(&|j| pair[j].at(hz + shift), None).norm2());
            }
            for trace in &self.traces {
                let gain = if self.harmonic.is_some() {
                    project(&|j| trace.gains[j], Some(trace.mean.value()))
                } else {
                    trace.project(phases.iter().copied())
                };
                add(false, gain.power().density(f, trace.exp)?);
            }
            Ok(())
        };

        // Time-varying meshes already parallelize offsets. For a constant
        // pencil split the independent harmonics instead. Keep additions in
        // band-major, source-minor order even with several correlated pairs.
        let window = self.window(demod_hz);
        let count = self.traces.len() + self.pairs.len();
        let workers = average
            .filter(|_| self.harmonic.is_some())
            .map_or(1, |(_, m)| {
                crate::linear::workers_for(m.workers, n.saturating_mul(window.size_hint().0), 4096)
                    .min((CACHE_BYTES / size_of::<Complex64>() / n).max(1))
            });
        let mut power = 0.;
        let mut accumulate = |white, value| {
            if white {
                thermal += value
            } else {
                power += value
            }
        };
        const TILE: usize = 1024;
        if workers == 1 || count > TILE {
            let mut scratch = Vec::new();
            for k in window {
                band(k, &mut scratch, &mut accumulate)?;
            }
        } else {
            for first in window.clone().step_by(TILE / count) {
                let rows = (TILE / count).min(window.end().abs_diff(first) as usize + 1);
                let mut values = [0.; TILE];
                let values = &mut values[..rows * count];
                let chunk = rows.div_ceil(workers);
                crate::linear::parallel_indexed_jobs(
                    values.chunks_mut(chunk * count),
                    workers,
                    |i, part| {
                        let mut scratch = Vec::new();
                        for (j, row) in part.chunks_mut(count).enumerate() {
                            let mut out = row.iter_mut();
                            band(first + (i * chunk + j) as i64, &mut scratch, &mut |_, v| {
                                *out.next().unwrap() = v
                            })?;
                        }
                        Ok(())
                    },
                )?;
                for row in values.chunks(count) {
                    for (i, &v) in row.iter().enumerate() {
                        accumulate(i < self.pairs.len(), v);
                    }
                }
            }
        }
        Ok((thermal, power))
    }
}

impl Circuit {
    pub(crate) fn shooting_noise_order(
        &self,
        f0: f64,
        offset: f64,
        intervals: usize,
    ) -> Result<usize> {
        // White diffusion requires the entire mesh fold. Never reduce it
        // to fit the measurement, even when the carrier itself is in band.
        let order = intervals.saturating_sub(1) / 2;
        if offset == 0. {
            return Ok(order);
        }
        // Positive-offset spectra use symmetric pairs. Reserve room for
        // the upper sideband, including at least the carrier pair.
        self.check_lumped_band(f0, f0 + offset)?;
        let limit = self
            .lumped_channels()
            .iter()
            .filter_map(|c| c.measured_through())
            .fold(f64::INFINITY, f64::min);
        Ok(order.min(((limit - offset) / f0).floor() as usize))
    }
}

impl AutonomousOrbit {
    pub(super) fn lumped_phase_power(&self, offset: f64) -> Result<f64> {
        let channels = self.circuit.lumped_channels();
        if channels.is_empty() {
            return Ok(0.);
        }
        let shot = &self.fine;
        let f0 = shot.period.recip();
        let order = self
            .circuit
            .shooting_noise_order(f0, offset, shot.steps.len())?;
        let weights = self.phase_weights()?;
        // Integrate the PPV at the actual three TR-BDF2 abscissae. The
        // trapezoidal stage contributes the same weight at both ends.
        self.circuit
            .lumped_phase_power(f0, offset, order, |k, row| {
                let mut sum = ComplexSum::default();
                let phase_at = |t| phase(-(k as f64) * f0, t - shot.steps[0].start);
                for (step, w) in shot.steps.iter().rev().zip(weights) {
                    let mid = step.middle.as_ref().unwrap().time;
                    sum.add_product(
                        phase_at(step.start) + phase_at(mid),
                        Complex64::new(w.tr[row.0], 0.),
                    );
                    sum.add_product(phase_at(step.end), Complex64::new(w.end[row.0], 0.));
                }
                sum.value() * f0
            })
    }

    fn phase_power(&self, offset_hz: f64) -> Result<(f64, f64)> {
        if let Some(bands) = self.phase_bands.get() {
            return bands.fold(offset_hz);
        }
        let shot = &self.fine;
        let mut projection = Projection::new(&self.circuit, shot.period, shot.steps[0].start);
        for ((step, (_, first)), weights) in shot
            .steps
            .iter()
            .zip(&self.samples)
            .rev()
            .zip(self.phase_weights()?)
        {
            projection.step(step, first, std::slice::from_ref(weights), &mut |t, x| {
                self.circuit.periodic_device_noise(t, x)
            })?;
        }
        if let Some(bands) = projection.phase_bands(self.workers)? {
            return self.phase_bands.get_or_init(|| bands).fold(offset_hz);
        }
        projection.fold(offset_hz, None)
    }

    /// Linearized one-sided phase noise at a positive offset, including device
    /// flicker. A nonzero mean PPV projection of a 1/f source gives a 1/f³
    /// contribution. Unlike [Self::phase_diffusion], this has no linewidth cutoff.
    pub fn phase_noise_at(&self, offset_hz: f64) -> Result<HbPhaseNoisePoint> {
        if !offset_hz.is_finite() || offset_hz <= 0. {
            return Err(error("expected positive phase noise offset"));
        }
        let shot = &self.fine;
        // Convert integrated timing to fractional frequency (divide by T),
        // then integrate to phase with amplitude gain f0 / offset.
        let (thermal, flicker) = self.phase_power(offset_hz)?;
        let em = self.lumped_phase_power(offset_hz)?;
        shooting_phase_noise(
            shot.period,
            offset_hz,
            thermal + em * shot.period * shot.period,
            flicker,
        )
    }
}

fn shooting_phase_noise(
    period: f64,
    offset_hz: f64,
    thermal: f64,
    flicker: f64,
) -> Result<HbPhaseNoisePoint> {
    let f0 = period.recip();
    let square = f0.powi(2);
    let gain = if square.is_normal() {
        square / offset_hz
    } else {
        (f0 / offset_hz) * f0
    };
    let colored = HbPhaseNoisePoint::scale_power(flicker, gain);
    HbPhaseNoisePoint::from_psd(
        HbPhaseNoisePoint::scale_power(thermal, gain) + colored,
        colored,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config};

    #[test]
    fn sampled_guard_checks_positive_flat_and_rising_power_laws() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1000.);
        let c = b.build()?;
        let check = |pwr, exp| {
            let law = NoiseSpectrum::Flicker(PowerLaw { pwr, exp });
            let src = NoiseSource::between(out, GROUND, law);
            c.check_white_guard(0., &c.initial(), &[(out, 1.)], &[src])
        };
        check(0., 0.)?;
        check(1e-20, 2.)?;
        for exponent in [-1., 0.] {
            assert!(check(1e-20, exponent)
                .unwrap_err()
                .to_string()
                .contains("direct white noise feedthrough"));
        }
        Ok(())
    }

    #[test]
    fn parallel_device_charges_constrain_the_sampled_probe() -> Result<()> {
        // Two gate rows share a loaded output. Their nonreciprocal C
        // block has full rank. The fourth row has no storage at all.
        let mut g = Matrix::new(4);
        let mut c = Matrix::new(4);
        g.add(0, 0, 6.51e-4);
        c.add(0, 0, 207e-15);
        for j in [1, 2] {
            g.add(j, j, 0.046);
            g.add(j, 0, -1.3e-11);
            g.add(0, j, -2.4e-4);
            c.add(j, j, 5.35e-15);
            c.add(j, 0, -3.87e-15);
            c.add(0, j, -2.84e-15);
        }
        g.add(3, 3, 1.);
        for (probe, direct) in [(0, false), (3, true)] {
            let mut sources = [0, 1, 2, 3].map(|i| vec![(Node(i), 1.)]);
            assert_eq!(
                white_feedthrough(&g, &c, None, &[(Node(probe), 1.)], &mut sources)?,
                direct
            );
        }
        Ok(())
    }

    #[test]
    fn sampled_follower_has_a_free_supply_charge_multiplier() -> Result<()> {
        // 0 is clamped by branch 6. The follower and its active load
        // share output 1, with separate gates and private noise poles.
        let mut g = Matrix::new(7);
        let mut c = Matrix::new(7);
        g.add(0, 6, 1.);
        g.add(6, 0, 1.);
        g.add(1, 1, 3.84e-4);
        c.add(1, 1, 206e-15);
        c.add(0, 1, 1.21e-15);
        c.add(0, 2, -2.19e-15);
        for (gate, pole, gain) in [(2, 4, -3.18e-4), (3, 5, 2.94e-4)] {
            g.add(gate, gate, 0.046);
            g.add(1, gate, gain);
            g.add(pole, pole, 1.6e-3);
            c.add(gate, gate, 5.77e-15);
            c.add(gate, 1, -3.14e-15);
            c.add(1, gate, -2.36e-15);
            c.add(1, pole, 1.58e-15);
            c.add(gate, pole, -3.16e-15);
            c.add(pole, pole, 3.16e-15);
        }
        for order in [[0, 1, 2, 3], [1, 3, 2, 0]] {
            let mut sources = order.map(|i| vec![(Node(i), 1.)]);
            assert!(!white_feedthrough(
                &g,
                &c,
                None,
                &[(Node(1), 1.)],
                &mut sources
            )?);
        }
        Ok(())
    }

    #[test]
    fn sampled_device_charge_uses_both_null_spaces_at_any_scale() -> Result<()> {
        // C x = 0 imposes x0 = 2 x1. The sum of both flow equations
        // survives, so an injection between the rows has zero transfer.
        for scale in [1e-24, 1., 1e24] {
            let mut g = Matrix::new(2);
            let mut c = Matrix::new(2);
            for (i, sign) in [(0, 1.), (1, -1.)] {
                g.add(i, i, 1.);
                c.add(i, 0, sign * scale);
                c.add(i, 1, -2. * sign * scale);
            }
            let probe = (Node(0), GROUND);
            for (weight, direct) in [(-1., false), (0., true), (1., true)] {
                let mut injections = [vec![(Node(0), 1.), (Node(1), weight)]];
                assert_eq!(
                    white_feedthrough(
                        &g,
                        &c,
                        None,
                        &[(probe.0, 1.), (probe.1, -1.)],
                        &mut injections
                    )?,
                    direct
                );
            }
        }
        Ok(())
    }

    #[test]
    fn phase_noise_retains_finite_power_at_extreme_offsets() -> Result<()> {
        let point = shooting_phase_noise(1., 1e-200, 1e-300, 2e-300)?;
        assert!((point.phase_psd / 3e100 - 1.).abs() < 1e-14);
        assert!((point.flicker_phase_psd / 2e100 - 1.).abs() < 1e-14);
        let tiny = shooting_phase_noise(1., 1., f64::from_bits(1), 0.)?;
        assert!(tiny.l_dbc_per_hz.is_finite());
        let silent = shooting_phase_noise(1., f64::from_bits(1), 0., 0.)?;
        assert_eq!(silent.phase_psd, 0.);
        assert_eq!(silent.l_dbc_per_hz, f64::NEG_INFINITY);
        Ok(())
    }

    fn clipped_mesh_noise(source: impl Fn(Node, f64) -> NoiseSource) -> Result<f64> {
        let run = |osdi_workers| {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.resistor(out, GROUND, 1.);
            b.capacitor(out, GROUND, 1. / TAU);
            let sim = Simulator::new(
                b.build()?,
                Config {
                    method: Method::BackwardEuler,
                    osdi_workers,
                    initial_step: 0.375,
                    max_step: 0.375,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    max_newton: 3,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
            )?;
            orbit.pnoise(0.25, out, NoiseReadout::TimeAverage, |t, _| {
                Ok(vec![source(out, if t == 1. { 5. } else { 1. })])
            })
        };
        let power = run(1)?;
        assert_eq!(power.to_bits(), run(20)?.to_bits());
        // Undo the common RC transfer at the output frequency.
        Ok(power * (1. + 0.25_f64.powi(2)))
    }

    #[test]
    fn white_density_and_coherent_gain_can_have_opposite_extreme_scales() -> Result<()> {
        for (weight, psd, expected) in [(1e-180, 1e300, 1e-60), (1e180, 1e-300, 1e60)] {
            let power = clipped_mesh_noise(|out, _| NoiseSource {
                rows: vec![(out, weight)],
                spectrum: NoiseSpectrum::White(psd),
            })?;
            assert!((power / expected - 1.).abs() < 1e-12, "{power:e}");
        }
        Ok(())
    }

    fn sideband_power() -> f64 {
        // Endpoint weights (3/8, 3/8, 1/4) give mean 2, so the centered
        // amplitudes are (-1, -1, 3). Only k = ±1 pass Nyquist besides DC.
        (Complex64::new(0.75, 0.) - (phase(1., 0.375) + phase(1., 0.75)) * 0.375).norm2()
    }

    #[test]
    fn stationary_resistor_flicker_does_not_mix_on_a_clipped_mesh() -> Result<()> {
        // A separate pumped diode forces the stage adjoint without
        // providing any path for conversion at the resistor.
        let circuit = crate::parse_netlist(
            "R1 out 0 2
             V2 gate 0 sin(0 0.1 1)
             D2 gate 0 dm
             .model dm d(is=1e-14)",
        )?;
        let out = circuit.probe_node("out").unwrap();
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            let sim = Simulator::new(
                circuit.clone(),
                Config {
                    method,
                    initial_step: 0.03,
                    max_step: 0.03,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    max_newton: 3,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
            )?;
            // Only the unshifted band contributes R² S_i(f), even very
            // close to a harmonic where a spurious 1/f fold dominates.
            let hz = 1. + 1e-9;
            let psd = orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |_, _| {
                Ok(vec![NoiseSource::between(
                    out,
                    GROUND,
                    NoiseSpectrum::Flicker(PowerLaw { pwr: 3., exp: 1. }),
                )])
            })?;
            assert!((psd * hz / 12. - 1.).abs() < 1e-12, "{method:?} {psd}");
        }
        Ok(())
    }

    #[test]
    fn flicker_subtracts_weighted_mean_only_at_nonzero_harmonics() -> Result<()> {
        let actual = clipped_mesh_noise(|out, a| {
            NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::Flicker(PowerLaw {
                    pwr: a * a,
                    exp: 1.,
                }),
            )
        })?;
        let expected = 4. / 0.25 + sideband_power() * (1. / 0.75 + 1. / 1.25);
        assert!((actual - expected).abs() < 1e-12, "{actual} vs {expected}");
        Ok(())
    }

    #[test]
    fn drain_gate_subtracts_weighted_mean_at_each_sideband_frequency() -> Result<()> {
        let actual = clipped_mesh_noise(|out, a| NoiseSource {
            rows: vec![],
            spectrum: NoiseSpectrum::DrainGate(zams_osdi::DrainGate {
                drain: out.0 as u32,
                gate: out.0 as u32,
                source: zams_osdi::abi::GROUND,
                drain_amplitude: a,
                gate_amplitude: a,
                tau: 1. / TAU,
            }),
        })?;
        let density = |f: f64| 1. + f * f / (1. + f * f);
        let expected = 4. * density(0.25) + sideband_power() * (density(-0.75) + density(1.25));
        assert!((actual - expected).abs() < 1e-12, "{actual} vs {expected}");
        Ok(())
    }
}
