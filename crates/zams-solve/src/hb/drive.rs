//! Independent drives and winding constraints for periodic shooting and HB.
use super::{
    error, phase, Circuit, HbInputDiagnostic, Matrix, Result, Source, Spectrum, GROUND, Z,
};
use crate::circuit::{assemble_linear, ChargeModel, SourceLimit, StorageKind};
use crate::complex::ComplexSum;
use crate::detmath;
use crate::{Node, PulseWaveform};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

const MAX_DRIVE_TAIL: f64 = 0.01;

fn duty(p: &PulseWaveform) -> f64 {
    (p.width + 0.5 * (p.rise + p.fall)) / p.period
}

// Represent a wide pulse by its low interval, starting at the falling
// edge of the preceding cycle. Its area can survive even when the high
// duty rounds to exactly one. Subtract the width before the short edges.
fn shorter_pulse(p: PulseWaveform) -> PulseWaveform {
    if duty(&p) <= 0.5 {
        return p;
    }
    let remaining = p.period - p.width - p.rise;
    PulseWaveform {
        lo: p.hi,
        hi: p.lo,
        delay: p.delay % p.period - remaining,
        rise: p.fall,
        fall: p.rise,
        width: (remaining - p.fall).max(0.),
        period: p.period,
    }
}

// The derivative is a pair of opposite rectangular pulses. Factor out
// their common phase before subtracting, so a very narrow pulse retains
// its area even when the two edge phasors would round to the same value.
fn pulse_harmonic(p: &PulseWaveform, h: usize) -> Z {
    let h = h as f64;
    let sinc = |duration: f64| {
        let cycles = h * (duration / p.period);
        if cycles == 0. {
            1.
        } else if cycles == cycles.round() {
            0.
        } else {
            detmath::sin(PI * cycles) / (PI * cycles)
        }
    };
    let rise = sinc(p.rise);
    let fall = if p.rise == p.fall { rise } else { sinc(p.fall) };
    let separation = h * duty(p);
    let (s, c) = detmath::sin_cos(PI * separation);
    let s = if separation == separation.round() {
        0.
    } else {
        s
    };
    let center = p.delay % p.period / p.period + 0.5 * (p.rise / p.period + duty(p));
    phase(-TAU * h * center)
        * Z::new((rise + fall) * s, (fall - rise) * c)
        * ((p.hi - p.lo) / (TAU * h))
}

impl Source {
    /// Number of complete cycles in one HB period. A delayed or prefixed
    /// repeating suffix does not describe the original source at the strobe.
    pub fn pwl_cycles(&self, f0: f64) -> Option<usize> {
        let Source::RepeatingPwl(w) = self else {
            return None;
        };
        let cycles = (f0 * w.period).recip();
        (w.points[w.repeat].0 == 0. && cycles >= 0.5 && crate::circuit::whole_cycles(cycles))
            .then(|| cycles.round() as usize)
    }
}

fn pwl_kernel(x: f64) -> (f64, f64) {
    if x.abs() < 1e-4 {
        (1. - x * x / 6., x * (x * x / 30. - 1. / 3.))
    } else {
        let sinc = detmath::sin(x) / x;
        (sinc, (detmath::cos(x) - sinc) / x)
    }
}

// Integral over each affine segment in coordinates centered at its midpoint.
// The constant and linear terms transform to sinc and i*sinc' respectively.
// Zero-width steps have zero area, including at the periodic seam.
pub(in crate::circuit) fn pwl_term(w: &crate::RepeatingPwl, cycles: usize, k: usize) -> Z {
    if !k.is_multiple_of(cycles) {
        return Z::default();
    }
    let h = (k / cycles) as f64;
    let points = &w.points[w.repeat..];
    // Over an integral number of harmonic cycles the constant part of
    // each ramp integrates to zero and the rest is proportional to b-a.
    // These differences telescope for a continuous, closed waveform.
    // Avoid forcing Newton to resolve trig roundoff in such a null bin.
    if k != 0
        && points[0].1 == points.last().unwrap().1
        && points.windows(2).all(|pair| {
            let dt = pair[1].0 - pair[0].0;
            dt > 0. && crate::circuit::whole_cycles(h * (dt / w.period))
        })
    {
        return Z::default();
    }
    let mut sum = ComplexSum::default();
    // Sampled waveforms often have long runs of identical widths. Only
    // reuse the kernel for an exact match, keeping every midpoint phase.
    let mut width = 0.;
    let mut kernel = (0., 0.);
    for pair in points.windows(2) {
        let [(t, a), (u, b)] = [pair[0], pair[1]];
        let dt = (u - t) / w.period;
        if dt == 0. {
            continue;
        }
        if dt != width {
            width = dt;
            kernel = pwl_kernel(PI * h * dt);
        }
        let (sinc, deriv) = kernel;
        let rotation = if k == 0 {
            Z::new(1., -0.)
        } else {
            phase(-TAU * h * (t / w.period + 0.5 * dt))
        };
        sum.add(rotation * Z::new((a + b) * sinc, (b - a) * deriv) * (0.5 * dt));
    }
    sum.value()
}

pub(super) type FluxRows = BTreeMap<usize, Vec<(usize, f64)>>;

// Only charge differences enter BE and TR-BDF2. Subtract the strobe
// voltages before forming the plate difference, so a small AC signal
// survives even with a large DC bias. The tangent is still exactly C.
struct CenteredCap {
    pins: [Node; 2],
    bias: [f64; 2],
    c: f64,
}

impl crate::DeviceEval for CenteredCap {
    fn nodes(&self) -> &[Node] {
        &self.pins
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn resist_entry(&self, _: usize, _: usize) -> bool {
        false
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_constant_jacobian(&self) -> bool {
        true
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }
    fn evaluate(&self, p: &crate::EvalPoint<'_>, s: &mut crate::LocalStamp) -> crate::EvalFlags {
        let v = (p.x[0] - self.bias[0]) - (p.x[1] - self.bias[1]);
        let c = self.c;
        s.q.copy_from_slice(&[c * v, -c * v]);
        s.jq.copy_from_slice(&[c, -c, -c, c]);
        crate::EvalFlags::default()
    }
}

impl Circuit {
    pub(crate) fn center_shooting_caps(&mut self, seed: &[f64]) -> bool {
        let core = Arc::make_mut(&mut self.core);
        // Replace only complete two-plate linear stamps on this replay.
        // Leave the charge pattern, other storage and native laws intact.
        let mut centered = Vec::new();
        for &(p, n, c) in &core.laws.capacitors {
            if p == GROUND || n == GROUND || p == n || c <= 0. {
                continue;
            }
            // Separately rounded C * V products can hide a small step even at equal bias.
            let bias = [seed[p.0], seed[n.0]];
            if bias == [0.; 2] {
                continue;
            }
            if [(p, n), (n, p)].iter().all(|&(i, j)| {
                core.q.lin.row(i.0).len() == 2
                    && core.q.lin.get(i.0, i.0) == c
                    && core.q.lin.get(i.0, j.0) == -c
            }) {
                for i in [p, n] {
                    core.q.lin.replace_row(i.0, vec![]);
                    core.q.kind[i.0] = StorageKind::Device;
                }
                centered.push(crate::circuit::Device(Arc::new(CenteredCap {
                    pins: [p, n],
                    bias,
                    c,
                })));
            }
        }
        if centered.is_empty() {
            return false;
        }
        core.retire_plans();
        core.native_stamps.take();
        // Mutual flux lives in q.lin. Appending preserves all device indices.
        core.devices.extend(centered);
        core.g.plan = None;
        core.traits.nl_charge = true;
        core.only_diode_charges = false;
        core.pure_osdi_transient = false;
        core.q.sparse_linear_rows = ChargeModel::sparse_rows(&core.q.lin);
        core.q.diagonal_charge = ChargeModel::diagonal(&core.q.lin, &core.q.floating_plate);
        self.workspace = self.fresh_workspace();
        true
    }

    // Keep Newton substeps on the private replay without adding clock events
    // to the switch word or changing the forcing.
    pub(crate) fn add_shooting_breaks(&mut self, times: &[f64]) {
        if !times.is_empty() {
            let breaks = &mut Arc::make_mut(&mut self.core).breaks;
            breaks.extend_from_slice(times);
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
        }
    }

    pub(crate) fn has_winding_chords(&self) -> bool {
        !self.core.dc_chords.is_empty()
    }

    // Summing oriented KVL around a winding loop gives d(sum flux)/dt = 0.
    // Integrate once so the arbitrary circulation is not a Floquet mode.
    // Reuse the DC forest, excluding parallel pairs already integrated by
    // the builder. The charge rows include mutual as well as self flux.
    pub(super) fn loop_flux_rows(&self, charge: &Matrix) -> FluxRows {
        let mut rows = FluxRows::new();
        if !self.has_winding_chords() {
            return rows;
        }
        let ground = charge.dim();
        let mut tree = vec![vec![]; ground + 1];
        let mut chords = Vec::new();
        for &(p, n, branch, _) in &self.core.inductors {
            let (a, b) = (p.0.min(ground), n.0.min(ground));
            if self.core.dc_chords.binary_search(&branch).is_ok() {
                chords.push((a, b, branch.0));
            } else if !self.core.flux_loops.contains_key(&branch) {
                tree[a].push((b, branch.0, 1.));
                tree[b].push((a, branch.0, -1.));
            }
        }
        let mut parent = vec![(0, 0, 0.); tree.len()];
        let mut depth = vec![0usize; tree.len()];
        for root in 0..tree.len() {
            if tree[root].is_empty() || depth[root] != 0 {
                continue;
            }
            depth[root] = 1;
            let mut pending = vec![root];
            while let Some(i) = pending.pop() {
                for &(j, row, sign) in &tree[i] {
                    if depth[j] == 0 {
                        parent[j] = (i, row, sign);
                        depth[j] = depth[i] + 1;
                        pending.push(j);
                    }
                }
            }
        }
        for (mut a, mut b, row) in chords {
            let mut flux = BTreeMap::<usize, f64>::new();
            let mut add = |i, sign: f64| {
                for &(j, q) in charge.row(i) {
                    *flux.entry(j).or_default() += sign * q;
                }
            };
            add(row, 1.);
            while a != b {
                let (end, sign) = if depth[a] > depth[b] {
                    (&mut a, 1.)
                } else {
                    (&mut b, -1.)
                };
                let (next, i, orientation) = parent[*end];
                add(i, sign * orientation);
                *end = next;
            }
            // Leave an exactly singular winding law singular.
            let scale = flux.values().map(|q| q.abs()).fold(0., f64::max);
            let scale = if scale > 0. { scale } else { 1. };
            rows.insert(row, flux.into_iter().map(|(i, q)| (i, q / scale)).collect());
        }
        rows
    }

    // On the private shooting replay, hold the seed's loop flux fixed
    // through Newton, the factored tangent and all small-signal sweeps.
    pub(crate) fn prepare_shooting_flux(&mut self, seed: &[f64]) -> Result<()> {
        if seed.len() != self.core.init.len() {
            return Err(error("invalid winding flux seed dimension"));
        }
        // The builder already stamps self and mutual flux into the linear
        // charge matrix. Integrate the loop using those winding rows.
        let rows = self.loop_flux_rows(&self.core.q.lin);
        let core = Arc::make_mut(&mut self.core);
        core.retire_plans();
        core.native_stamps.take();
        core.dc_chords.clear();
        let laws = &mut core.laws;
        core.kvl.retain(|law| {
            if !rows.contains_key(&law.row.0) {
                return true;
            }
            laws.linear_branches[law.voltage_term].4 = 0.;
            false
        });
        for (i, terms) in rows {
            let row = Node(i);
            let mut flux = 0.;
            for &(j, g) in &terms {
                core.linear_branches.push((row, GROUND, Node(j), GROUND, g));
                flux += g * seed[j];
            }
            self.trapped_flux.push((row, flux));
            core.g.edit().replace_row(i, terms);
            core.q.lin.replace_row(i, vec![]);
            core.q.pat.replace_row(i, vec![]);
            core.q.kind[i] = StorageKind::Linear;
            core.storage_rows[i] = false;
        }
        core.q.pat.freeze();
        core.q.sparse_linear_rows = ChargeModel::sparse_rows(&core.q.lin);
        core.q.diagonal_charge = ChargeModel::diagonal(&core.q.lin, &core.q.floating_plate);
        self.workspace = self.fresh_workspace();
        Ok(())
    }

    // PAC retains z = expr, y = dz/dt so the source perturbation reaches
    // the rate. Only the private y row has the off-diagonal -z charge.
    pub(crate) fn only_rate_storage(&self) -> bool {
        if !self.core.has_periodic_source || self.core.devices.is_empty() || !self.has_storage() {
            return false;
        }
        let mut rows = self.core.storage_rows.clone();
        for d in &self.core.devices {
            if d.0.behavioral_source().is_some() && d.0.has_nonlinear_charge() {
                for (i, &row) in d.0.nodes().iter().enumerate().skip(3) {
                    if row != GROUND && d.0.charge_entry(i, i - 1) {
                        rows[row.0] = false;
                    }
                }
            }
        }
        !rows.contains(&true)
    }

    pub(crate) fn has_prescribed_rates(&self) -> bool {
        self.initial_source_jump() && self.core.smooth.iter().any(|s| s.0 == GROUND)
    }

    // Keep rail currents in their blocks, including the DC returns of
    // controlled sources. Only ground separates these projections.
    fn clock_rows(&self, clocks: impl Iterator<Item = usize>) -> Option<Vec<Node>> {
        let drives: BTreeSet<_> = clocks
            .flat_map(|i| {
                let (p, n, _) = self.core.sources[i];
                [p, n]
            })
            .collect();
        if drives.is_empty() {
            return Some(vec![]);
        }
        let probes: Vec<_> = self.core.kvl.iter().map(|k| k.row).collect();
        let plan = self.connected_components(&probes).ok()?;
        Some(
            plan.components
                .into_iter()
                .filter(|block| block.iter().any(|n| drives.contains(n)))
                .flatten()
                .collect(),
        )
    }

    // Propagate prescribed levels through meters and buffers. This both
    // certifies that a sensed load has no independent state and recovers
    // the exact level at a corner (especially a ramp ending at zero).
    pub(crate) fn clock_voltages(&self, t: f64) -> BTreeMap<Node, f64> {
        fn pin(fixed: &mut BTreeMap<Node, f64>, p: Node, n: Node, v: f64) {
            match (fixed.get(&p), fixed.get(&n)) {
                (Some(&vp), None) => {
                    fixed.insert(n, vp - v);
                }
                (None, Some(&vn)) => {
                    fixed.insert(p, vn + v);
                }
                _ => (),
            }
        }
        let mut fixed = BTreeMap::from([(GROUND, 0.)]);
        let mut drops = Vec::new();
        for (k, i) in self.startup_voltage_sources() {
            if !self.transitions.iter().any(|tr| tr.branch == k.row) {
                let (_, _, p, n, _) = self.core.linear_branches[k.voltage_term];
                let v = self.source_value(crate::circuit::DcTerms::CLEAN, i, t, true);
                drops.push((p, n, v));
            }
        }
        drops.extend(self.ideal_jumpers().map(|(_, p, n)| (p, n, 0.)));
        loop {
            let count = fixed.len();
            for &(p, n, v) in &drops {
                pin(&mut fixed, p, n, v);
            }
            for k in &self.core.kvl {
                let Some(term) = k.control_term else { continue };
                let (_, _, a, b, g) = self.core.linear_branches[term];
                if let (Some(&va), Some(&vb)) = (fixed.get(&a), fixed.get(&b)) {
                    let (_, _, p, n, _) = self.core.linear_branches[k.voltage_term];
                    pin(&mut fixed, p, n, -g * (va - vb));
                }
            }
            if fixed.len() == count {
                return fixed;
            }
        }
    }

    // A rate driving storage needs the incoming limit in the replay.
    // Independent voltages are fixed for this perturbation, but a sensed
    // branch current still connects its load to the controller.
    fn isolated_clock_plates(&self) -> Option<Vec<Node>> {
        if !self.has_storage() {
            return Some(vec![]);
        }
        let mut topology = self.clone();
        let core = Arc::make_mut(&mut topology.core);
        let clocks = &self.core.periodic_current_jumps;
        let mut driven: BTreeSet<_> = core.smooth.iter().flat_map(|s| [s.0, s.1]).collect();
        for (i, (p, n, source)) in core.sources.iter_mut().enumerate() {
            if clocks.contains(&i) && (*p == GROUND || !self.source_branch(p.0)) {
                driven.extend([*p, *n]);
            }
            *source = Source::Dc(0.);
        }
        for source in core.named_sources.values_mut() {
            source.ac = Z::default();
        }
        let plan = topology.connected_components(&[]).ok()?;
        if plan.components.iter().any(|block| {
            block.iter().any(|n| driven.contains(n))
                && block.iter().any(|n| self.has_charge_storage(n.0))
        }) {
            return None;
        }

        // A clock can occur in either terminal's charge law. In particular
        // a DC rail supplies the opposite displacement current.
        let mut rows = BTreeSet::new();
        let mut covered = BTreeSet::new();
        for p in self.prescribed_plates() {
            if p.terms.iter().any(|(i, _)| clocks.contains(i)) {
                rows.insert(Node(p.branch));
                covered.extend([p.row, p.other.0]);
            }
        }
        // Trace uncovered plates back through meters and voltage buffers.
        // Check the opposite row too, even if the clock row alone qualified.
        let remaining = (0..self.core.init.len()).filter(|&i| {
            self.differential(i)
                && (!covered.contains(&i)
                    || self
                        .core
                        .q
                        .lin
                        .row(i)
                        .iter()
                        .any(|(j, _)| !covered.contains(j)))
        });
        let drives = self.capacitive_drives_for(remaining);
        let indirect = self.clock_rows(drives.into_iter().filter(|i| clocks.contains(i)))?;
        if !indirect.is_empty() {
            let fixed = self.clock_voltages(0.);
            if indirect.iter().any(|n| {
                self.has_charge_storage(n.0) && (self.device_storage(n.0) || !fixed.contains_key(n))
            }) {
                return None;
            }
        }
        rows.extend(indirect);
        Some(rows.into_iter().collect())
    }

    // On a private shooting replay, compare missing curvature with the
    // same fourth-order right stencil at both strobes. A step proportional
    // to absolute time changes the truncation error and loses the slope at 0.
    pub(crate) fn prepare_periodic_rates(&mut self, start: f64, period: f64) -> Vec<Node> {
        let plates = if self.core.periodic_current_jumps.is_empty() {
            None
        } else {
            self.isolated_clock_plates()
        };
        let core = Arc::make_mut(&mut self.core);
        let clocks: Arc<[_]> = core
            .periodic_current_jumps
            .iter()
            .map(|&i| core.sources[i].2.clone())
            .collect();
        for source in &mut core.smooth {
            if source.0 != GROUND
                || (clocks.is_empty() && (source.2)(start, SourceLimit::Normal).1.is_some())
            {
                continue;
            }
            let rate = source.2.clone();
            let clocks = clocks.clone();
            source.2 = Arc::new(move |t, limit| {
                if !matches!(limit, SourceLimit::Normal) {
                    return rate(t, limit);
                }
                // Coincident clocks can round to adjacent knots. Use the
                // last one for all outgoing rates and keep the curvature
                // stencil inside the following segment.
                let next = |time| {
                    clocks
                        .iter()
                        .filter_map(|s| s.next_periodic_break(time))
                        .filter(|&edge| edge > time)
                        .fold(f64::INFINITY, f64::min)
                };
                let tol = 8. * f64::EPSILON * t.abs().max(period);
                let mut edge = next(t - tol);
                let mut at = t;
                while edge.is_finite() && (edge - t).abs() <= tol {
                    at = edge;
                    edge = next(at);
                }
                let (v, slope) = rate(at, limit);
                let slope = slope.unwrap_or_else(|| {
                    let h = (period / 512.).min((edge - at) / 8.);
                    let delta = |i| rate(at + i * h, limit).0 - v;
                    (48. * delta(1.) - 36. * delta(2.) + 16. * delta(3.) - 3. * delta(4.))
                        / (12. * h)
                });
                (v, Some(slope))
            });
        }
        // Without stored charge the solve at a slope corner can directly
        // use the outgoing rate. Keep the breakpoint, but avoid recording
        // an incoming endpoint followed by a redundant charge projection.
        if plates.as_ref().is_some_and(Vec::is_empty) {
            self.use_outgoing_rates();
        }
        plates.unwrap_or_default()
    }

    fn use_outgoing_rates(&mut self) {
        let laws = &mut Arc::make_mut(&mut self.core).laws;
        laws.periodic_current_jumps.retain(|&i| {
            matches!(&laws.sources[i].2, Source::RepeatingPwl(p)
                if p.reset_level(p.end()).is_some()
                    || p.points.windows(2).any(|w| w[0].0 == w[1].0 && w[0].1 != w[1].1))
        });
    }

    pub(crate) fn defer_clock_currents(&mut self, rows: &mut Vec<Node>, period: f64) {
        self.use_outgoing_rates();
        // A wrap-only PWL reset coincident with a clock would still
        // project the entire circuit between the final stage and closure.
        // Keep the incoming PWL level on the mesh and recover the reset
        // alongside the currents only for completely algebraic loads.
        for i in 0..self.core.sources.len() {
            let Source::RepeatingPwl(p) = &self.core.sources[i].2 else {
                continue;
            };
            let wrap = p.reset_level(p.end()).is_some();
            // A whole number of decimal clock cycles can miss the strobe
            // by an ulp. Avoid a final C/dt stamp over that gap on replay.
            let cycles = (period / p.period).round().max(1.);
            let aligned = period / cycles;
            let align = p.points[p.repeat].0 == 0.
                && p.period * cycles != period
                && aligned * cycles == period
                && (p.period - aligned).abs() <= 8. * f64::EPSILON * aligned
                && p.points[p.points.len() - 2].0 < aligned;
            if !(wrap || align)
                || p.points
                    .windows(2)
                    .any(|w| w[0].0 == w[1].0 && w[0].1 != w[1].1)
            {
                continue;
            }
            let Some(reset) = self.clock_rows(std::iter::once(i)) else {
                continue;
            };
            if reset.iter().any(|n| self.has_charge_storage(n.0)) {
                continue;
            }
            let laws = &mut Arc::make_mut(&mut self.core).laws;
            if wrap {
                rows.extend(reset);
                laws.periodic_current_jumps.remove(&i);
            }
            if align {
                let Source::RepeatingPwl(p) = &mut laws.sources[i].2 else {
                    unreachable!()
                };
                p.period = aligned;
                p.points.last_mut().unwrap().0 = aligned;
            }
        }
    }

    /// Parseval's identity gives the relative RMS of *all* omitted drive
    /// harmonics, including those between very narrow pulse edges.
    pub fn check_channel_drive(&self, f0: f64, k: usize) -> Result<f64> {
        super::driven_grid(self.needs_fine_hb_grid(), f0, k, 1)?;
        let worst = Self::drive_tail(self.core.sources.iter().map(|s| &s.2), f0, k);
        if worst > MAX_DRIVE_TAIL {
            use zams_api::support::{support, Kind};
            let refusal = support(self.channel_element(Kind::Truncated), "hb").unwrap_err();
            return Err(error(format!(
                "{refusal} engine=hb harmonics={k} harmonic_tail={worst:.8e}"
            )));
        }
        Ok(worst)
    }

    // A projected voltage can stay below a switching threshold on every
    // verification grid. Check the original spectrum at directly driven
    // nonlinear terminals before discarding the source waveforms. Linear
    // loads can still solve each retained harmonic independently.
    pub(super) fn check_nonlinear_drive(&self, inputs: &[usize], f0: f64, k: usize) -> Result<()> {
        let sources = self.core.kvl.iter().filter_map(|law| {
            let index = law.source?;
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            [p, n]
                .iter()
                .any(|pin| inputs.binary_search(&pin.0).is_ok())
                .then_some(&self.core.sources[index].2)
        });
        let tail = Self::drive_tail(sources, f0, k);
        if tail > MAX_DRIVE_TAIL {
            return Err(error(format!(
                "harmonic truncation at K={k}: relative RMS voltage tail {tail:e} at nonlinear input exceeds {MAX_DRIVE_TAIL} (increase harmonics or use pss)"
            )));
        }
        Ok(())
    }

    fn drive_tail<'a>(sources: impl Iterator<Item = &'a Source>, f0: f64, k: usize) -> f64 {
        let mut worst = 0_f64;
        for source in sources {
            let (power, kept) = match source {
                Source::Pulse(p) if p.lo != p.hi => {
                    let p = shorter_pulse(*p);
                    let variance =
                        (p.width + (p.rise + p.fall) / 3.) / p.period - detmath::powi(duty(&p), 2);
                    (
                        detmath::powi(p.hi - p.lo, 2) * variance,
                        (1..=k)
                            .map(|h| 2. * detmath::powi(pulse_harmonic(&p, h).abs(), 2))
                            .sum::<f64>(),
                    )
                }
                Source::RepeatingPwl(w) => {
                    let Some(cycles) = source.pwl_cycles(f0) else {
                        continue;
                    };
                    let mean = pwl_term(w, cycles, 0).re;
                    let power = w
                        .points
                        .windows(2)
                        .map(|p| {
                            let (a, b) = (p[0].1 - mean, p[1].1 - mean);
                            (p[1].0 - p[0].0) / w.period * (a * a + a * b + b * b) / 3.
                        })
                        .sum();
                    (
                        power,
                        (1..=k)
                            .map(|h| 2. * detmath::powi(pwl_term(w, cycles, h).abs(), 2))
                            .sum(),
                    )
                }
                _ => continue,
            };
            if power > 0. {
                worst = worst.max(detmath::sqrt((1. - kept / power).max(0.)));
            }
        }
        worst
    }

    pub(super) fn hb_sin_quadratures(&self, (p, n): (Node, Node), mut tone: Z, degrees: f64) -> Z {
        // A voltage source owns its KVL row. Keep the waveform's Fourier
        // coefficient and its derivatives bit-exact on that branch.
        if n == GROUND && p != GROUND && self.source_branch(p.0) {
            return tone;
        }
        // Current sources add in KCL. Trig roundoff at an exact quarter
        // turn can survive cancellation and look like a weak excitation.
        match degrees.abs() {
            90. | 270. => tone.im = 0.,
            180. => tone.re = 0.,
            _ => {}
        }
        tone
    }

    // Each axis holds positive orders starting at one. Keep SIN-only
    // circuits at one block per axis, independent of the truncation order.
    pub(super) fn hb_drives<const N: usize>(
        &self,
        frequencies: [f64; N],
        orders: [usize; N],
    ) -> Result<(Vec<f64>, [Spectrum; N])> {
        if N == 0 || orders.contains(&0) {
            return Err(
                HbInputDiagnostic::InvalidHarmonics.error("HB drive requires positive orders")
            );
        }
        if frequencies.iter().any(|&f| !f.is_finite() || f <= 0.) {
            return Err(HbInputDiagnostic::InvalidFrequency
                .error("HB drive requires finite positive frequencies"));
        }
        self.hb_validate_devices()?;
        if self.core.sources.is_empty() {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires a SIN or PULSE excitation, but the circuit has no sources",
            ));
        }
        let mut bias = Vec::with_capacity(self.core.sources.len());
        let dim = self.core.init.len();
        // Opposing sources can cancel after a much weaker source was
        // stamped on the same row. Keep its low word through the sum.
        let mut drives: [_; N] = std::array::from_fn(|_| vec![vec![ComplexSum::default(); dim]]);
        let mut assigned = [None; N];
        for (index, (p, n, source)) in self.core.sources.iter().enumerate() {
            let mut pwl = None;
            let mut pulse = None;
            let (axis, dc, fundamental, hz) = match source {
                Source::Dc(v) => (0, *v, Z::default(), 0.),
                Source::Analytic(w) => {
                    let (i, dc, tone) = w.hb_tone(&frequencies).map_err(|e| {
                        if N == 2 && e.to_string().contains("differs from requested") {
                            HbInputDiagnostic::ToneCount
                                .error(format!("QP HB requires exactly two tones: {e}"))
                        } else {
                            e
                        }
                    })?;
                    let tone = w.hb_sin_parameters(frequencies[i]).map_or(tone, |sin| {
                        self.hb_sin_quadratures((*p, *n), tone, sin.phase_degrees)
                    });
                    (i, dc, tone, w.max_frequency())
                }
                Source::Pulse(w) if w.lo == w.hi => (0, w.lo, Z::default(), 0.),
                Source::Pulse(w) => {
                    let hz = w.period.recip();
                    let i = frequencies.iter().position(|&f| {
                        if N == 1 {
                            (hz - f).abs() <= 1e-12 * f
                        } else {
                            hz == f || hz == f.next_up() || hz == f.next_down()
                        }
                    }).ok_or_else(|| error(format!(
                        "PULSE frequency {hz} Hz differs from requested harmonic balance frequencies {frequencies:?}"
                    )))?;
                    drives[i].resize_with(orders[i], || vec![ComplexSum::default(); dim]);
                    let w = shorter_pulse(*w);
                    pulse = Some(w);
                    (
                        i,
                        w.lo + (w.hi - w.lo) * duty(&w),
                        pulse_harmonic(&w, 1),
                        hz,
                    )
                }
                Source::Pwl(_) | Source::RepeatingPwl(_) => {
                    let axis = frequencies
                        .iter()
                        .enumerate()
                        .find_map(|(i, &f)| source.pwl_cycles(f).map(|cycles| (i, cycles)));
                    let (Source::RepeatingPwl(w), Some((i, cycles))) = (source, axis) else {
                        use zams_api::support::{support, Element, Kind};
                        let name = self
                            .core
                            .named_sources
                            .iter()
                            .find(|(_, s)| s.index == index)
                            .map_or("PWL", |(name, _)| name);
                        return Err(error(
                            support(
                                Element {
                                    kind: Kind::Pwl,
                                    name,
                                    origin: None,
                                },
                                "hb",
                            )
                            .unwrap_err()
                            .to_string(),
                        ));
                    };
                    drives[i].resize_with(orders[i], || vec![ComplexSum::default(); dim]);
                    pwl = Some((w, cycles));
                    (
                        i,
                        pwl_term(w, cycles, 0).re,
                        pwl_term(w, cycles, 1),
                        w.period.recip(),
                    )
                }
            };
            if N > 1
                && fundamental != Z::default()
                && assigned[axis].replace(hz).is_some_and(|old| old != hz)
            {
                let kind = if matches!(source, Source::Pulse(_)) {
                    "PULSE"
                } else {
                    "SIN"
                };
                return Err(error(format!(
                    "distinct frequencies assigned to QP axis {} ({kind} frequency {hz} Hz)",
                    frequencies[axis]
                )));
            }
            bias.push(dc);
            let rows = [(self.residual_row(*p), 1.), (self.residual_row(*n), -1.)];
            let stamp = |block: &mut [ComplexSum], tone: Z| {
                for (row, sign) in rows {
                    if row != GROUND {
                        block[row.0].add(tone * sign);
                    }
                }
            };
            stamp(&mut drives[axis][0], fundamental);
            if let Some((w, cycles)) = pwl {
                for (j, block) in drives[axis].iter_mut().enumerate().skip(1) {
                    stamp(block, pwl_term(w, cycles, j + 1));
                }
            }
            if let Some(w) = pulse {
                for (j, block) in drives[axis].iter_mut().enumerate().skip(1) {
                    stamp(block, pulse_harmonic(&w, j + 1));
                }
            }
        }
        let mut finite = true;
        let mut excited = false;
        let mut coefficient = |sum: ComplexSum| {
            let z = sum.value();
            finite &= z.is_finite();
            excited |= z != Z::default();
            z
        };
        let drives = drives.map(|axis| -> Spectrum {
            axis.into_iter()
                .map(|block| block.into_iter().map(&mut coefficient).collect())
                .collect()
        });
        if !finite {
            return Err(error("non-finite harmonic drive"));
        }
        if !excited {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires nonzero forcing from a SIN or PULSE source (use autonomous HB for unforced circuits)",
            ));
        }
        Ok((bias, drives))
    }
}

// Use the voltage drop at an otherwise unused resistor terminal as the
// unknown. If x = T y with x_leaf = y_leaf + y_parent, summing the two
// KCL rows gives T^t F(T y). The open branch then has its own homogeneous
// block. Neither a duplicate voltage in Krylov norms nor a large cancelled
// conductance in the parent row can affect the rest of the solve.
#[derive(Default)]
pub(super) struct OpenResistors(Vec<(usize, usize)>);

impl OpenResistors {
    pub(super) fn rhs(&self, band: &mut [Z]) {
        for &(leaf, parent) in &self.0 {
            band[parent] += band[leaf];
        }
    }

    pub(super) fn restore_refined(&self, h: &mut [ComplexSum]) {
        for &(leaf, parent) in &self.0 {
            let value = h[parent];
            h[leaf].add_scaled(value, Z::new(1., 0.));
        }
    }

    pub(super) fn restore(&self, band: &mut [Z]) {
        for &(leaf, parent) in &self.0 {
            band[leaf] += band[parent];
        }
    }
}

impl Circuit {
    // Only change a private HB worker. Count original stamp terminals,
    // including controls, so even a return lost in the assembled diagonal
    // disqualifies the leaf. Both resistor representations use the pin
    // exactly twice, once in KCL and once in the voltage difference.
    pub(super) fn separate_open_resistors(&mut self) -> Result<OpenResistors> {
        // The HB operator replays linear branches independently of the
        // device spectrum. Use this same split on both sides of an
        // open-stub comparison, even if the replay removes no branches.
        if self.core.g.plan.is_some() {
            Arc::make_mut(&mut self.core).g.plan = None;
        }
        let core = &self.core;
        let mut open = OpenResistors::default();
        if !core.shorts.is_empty()
            || !core.ports.is_empty()
            || !core.wave_rows.is_empty()
            || !core.delay_taps.is_empty()
            || !core.tlines.is_empty()
            || core.traits.osdi
        {
            return Ok(open);
        }
        // Each pair indexes the KCL and voltage terms in the original
        // stamp. A nodal conductance has both in the same term.
        let mut stamps = Vec::new();
        for (i, &(p, n, c, d, g)) in core.linear_branches.iter().enumerate() {
            if p == c && n == d && p != GROUND && n != GROUND && g > 1. {
                stamps.push((i, i));
            }
        }
        // The spectrum front end represents sub-ohm resistors as a
        // self-controlled voltage source, Vp - Vn - R I = 0.
        for law in &core.kvl {
            let Some(control) = law.control_term else {
                continue;
            };
            let (_, _, c, d, gain) = core.linear_branches[control];
            if c == law.row && d == GROUND && gain < 0. && gain > -1. {
                stamps.push((law.voltage_term - 1, law.voltage_term));
            }
        }
        if stamps.is_empty() {
            return Ok(open);
        }
        let dim = core.init.len();
        let mut uses = vec![0usize; dim];
        for &(p, n, c, d, _) in &core.linear_branches {
            for pin in [p, n, c, d] {
                if pin != GROUND {
                    uses[pin.0] += 1;
                }
            }
        }
        for pin in core
            .sources
            .iter()
            .flat_map(|&(p, n, _)| [p, n])
            .chain(core.diodes.iter().flat_map(|d| [d.p, d.n]))
            .chain(
                core.devices
                    .iter()
                    .flat_map(|d| d.0.nodes().iter().copied()),
            )
            .chain(core.smooth.iter().flat_map(|s| [s.0, s.1]))
            .chain(
                core.norton_ports
                    .iter()
                    .flat_map(|p| [p.node, p.return_node, p.ref_node]),
            )
            .chain(core.ic_nodes.iter().copied())
            .chain(core.nodeset.iter().map(|&(pin, _)| pin))
        {
            if pin != GROUND {
                uses[pin.0] = usize::MAX;
            }
        }
        for i in 0..dim {
            for &(j, _) in core.q.lin.row(i) {
                uses[i] = usize::MAX;
                uses[j] = usize::MAX;
            }
        }
        // Leave isolated pairs alone. There is no anchored voltage to
        // restore, and their common mode must still be diagnosed.
        for (current, voltage) in stamps {
            let (p, n, ..) = self.core.linear_branches[current];
            if p == GROUND || n == GROUND {
                continue;
            }
            let (leaf, parent) = match (uses[p.0], uses[n.0]) {
                (2, 2) => continue,
                (2, _) => (p, n),
                (_, 2) => (n, p),
                _ => continue,
            };
            if self.source_branch(leaf.0) || self.core.thermal[leaf.0] {
                continue;
            }
            open.0.push((leaf.0, parent.0));
            // The drop is now measured from zero. Preserve its sign in
            // both the KCL incidence and the controlling voltage.
            let terms = &mut Arc::make_mut(&mut self.core).linear_branches;
            if p == parent {
                terms[current].0 = GROUND;
                terms[voltage].2 = GROUND;
            } else {
                terms[current].1 = GROUND;
                terms[voltage].3 = GROUND;
            }
        }
        if open.0.is_empty() {
            return Ok(open);
        }
        let core = Arc::make_mut(&mut self.core);
        // Replay the original order instead of subtracting the resistor
        // from a rounded diagonal. Keep every physical node and branch ID.
        let entries = core
            .linear_branches
            .iter()
            .flat_map(|&(p, n, c, d, g)| crate::CircuitBuilder::quad(p, n, c, d, g))
            .collect();
        *core.g.edit() = assemble_linear::<false>(dim, entries)?;
        core.retire_plans();
        let workers = self.workspace.lock().unwrap().workers;
        self.workspace = self.fresh_workspace();
        self.set_osdi_workers(workers);
        Ok(open)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CircuitBuilder;

    #[test]
    fn shooting_retry_preserves_mutual_flux_rows() -> Result<()> {
        use crate::floquet::{
            assert_uncentered_newton_limit, DirectForcedOrbit, ForcedOrbit, Shooting,
        };
        use crate::{AnalyticWaveform, Config, Method, Simulator};
        let cfg = Shooting {
            period: 1e-6,
            max_newton: 10,
            atol: 1e-9,
            rtol: 1e-7,
        };
        let h = 1e-9;
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let [input, s, a, vb, p, n] = ["in", "s", "a", "vb", "p", "n"].map(|name| b.node(name));
        let sine = AnalyticWaveform::parse("sin", &[0., 0.01, 1e6], h, cfg.period)?;
        b.voltage(input, GROUND, Source::Analytic(sine));
        b.resistor(input, s, 50.);
        b.capacitor(s, a, 1e-7);
        b.voltage(vb, GROUND, Source::Dc(1.));
        b.resistor(vb, a, 1e3);
        b.diode(a, GROUND, 1e-14, 0.025);
        b.add_osdi_instance("resistor", &[], &[], &[], &[a, GROUND], 25.)?;

        // The parallel primary makes the builder put K directly in q.lin.
        b.resistor(input, p, TAU);
        b.resistor(n, GROUND, TAU);
        let l1 = b.inductor(p, GROUND, 1e-6);
        let l2 = b.inductor(n, GROUND, 1e-6);
        let parallel = b.inductor(p, GROUND, 1e-6);
        b.mutual_inductance("K1", (l1, l2), (1e-6, 1e-6), 0.5);
        let circuit = b.build()?;
        // The builder integrates the loop KVL once. The fixed flux difference
        // removes the neutral circulating current before the stability check.
        assert!(circuit.core.q.lin.row(parallel.0).is_empty());
        assert_eq!(
            circuit.core.g.row(parallel.0),
            &[(l1.0, -1.), (l2.0, -0.5), (parallel.0, 1.)]
        );
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::TrBdf2,
                initial_step: h,
                max_step: h,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            assert_uncentered_newton_limit(&sim, cfg);
            let orbit = ForcedOrbit::shoot(&sim, cfg)?;
            orbit.require_stable()?;
            assert!(orbit.closure_error() <= 1.);

            // Reproduce the retry explicitly and check both full winding rows.
            assert!(sim.circuit.center_shooting_caps(&sim.x));
            for (i, j) in [(l1, l2), (l2, l1)] {
                let q = &circuit.core.q.lin;
                assert_eq!(q.get(i.0, j.0), -5e-7);
                assert_eq!(sim.circuit.core.q.lin.row(i.0), q.row(i.0));
            }
            sim.circuit.set_osdi_workers(osdi_workers);
            let centered = DirectForcedOrbit::shoot(&sim, cfg)?;
            assert_eq!(
                orbit.closure_error().to_bits(),
                centered.closure_error().to_bits()
            );
            let mut reference = centered.samples();
            let mut bits = vec![orbit.closure_error().to_bits()];
            for (t, x) in orbit.samples() {
                // With R = omega L on both windings, Vn/Vin = (11 + 5j)/73.
                let (sin, cos) = (TAU * t / cfg.period).sin_cos();
                let secondary = 0.01 * (11. * sin + 5. * cos) / 73.;
                assert!((x[n.0] - secondary).abs() < 5e-9, "{t:e} {x:?}");
                let (tc, xc) = reference.next().unwrap();
                assert_eq!(t.to_bits(), tc.to_bits());
                assert_eq!(x.len(), xc.len());
                bits.push(t.to_bits());
                for (&v, &vc) in x.iter().zip(xc) {
                    assert_eq!(v.to_bits(), vc.to_bits(), "{t:e}: {v} vs {vc}");
                    bits.push(v.to_bits());
                }
            }
            assert!(reference.next().is_none());
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn equal_plate_bias_preserves_a_one_ulp_charge_step() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, n] = ["p", "n"].map(|name| b.node(name));
        let bias = 1e6_f64;
        let cap = 1e-6;
        b.voltage(n, GROUND, Source::Dc(bias));
        b.resistor(p, n, 1e3);
        b.capacitor(p, n, cap);
        let mut circuit = b.build()?;
        let mut x = circuit.initial();
        assert!(!circuit.center_shooting_caps(&x));
        x[p.0] = bias;
        x[n.0] = bias;
        assert!(circuit.center_shooting_caps(&x));
        x[p.0] = bias.next_up();
        // The two products round to the same charge despite the voltage step.
        assert_eq!(cap * x[p.0], cap * x[n.0]);
        let step = cap * (x[p.0] - x[n.0]);
        for threads in [1, 4] {
            circuit.set_osdi_workers(threads);
            let q = circuit.charges(&x)?;
            assert_eq!([q[p.0], q[n.0]], [step, -step]);
        }
        Ok(())
    }

    #[test]
    fn rate_driving_storage_keeps_its_incoming_limit() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        let pulse = PulseWaveform::from_spice(&[0., 1., 0., 1., 1., 4., 10.], 0.1, 10.)?;
        b.named_voltage("V1", input, GROUND, Source::Pulse(pulse), Z::default())?;
        let rate = b.prescribed_voltage_derivative(input, GROUND, 1).unwrap();
        b.vccs(out, GROUND, rate, GROUND, 1.);
        b.resistor(out, GROUND, 1.);
        b.capacitor(out, GROUND, 1.);
        let mut circuit = b.build()?;
        circuit.prepare_periodic_rates(0., 10.);
        assert!(circuit.before_source_jump(0., 1.).is_some());
        Ok(())
    }

    #[test]
    fn a_clock_with_its_own_storage_keeps_the_incoming_limit() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let pulse = PulseWaveform::from_spice(&[0., 1., 0., 1., 1., 4., 10.], 0.1, 10.)?;
        let branch = b.named_voltage("V1", input, GROUND, Source::Pulse(pulse), Z::default())?;
        b.prescribed_voltage_derivative(input, GROUND, 1).unwrap();
        b.capacitor(input, GROUND, 1.);
        let mut circuit = b.build()?;
        assert_eq!(circuit.prepare_periodic_rates(0., 10.), [branch]);
        assert!(circuit.before_source_jump(0., 1.).is_some());
        Ok(())
    }

    #[test]
    fn clock_return_with_independent_storage_cannot_be_partially_projected() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, rail, out] = ["a", "rail", "out"].map(|s| b.node(s));
        let pulse = PulseWaveform::from_spice(&[0., 1., 0., 1., 1., 4., 10.], 0.1, 10.)?;
        b.named_voltage("V1", a, GROUND, Source::Pulse(pulse), Z::default())?;
        b.named_voltage("VDD", rail, GROUND, Source::Dc(5.), Z::default())?;
        b.prescribed_voltage_derivative(a, GROUND, 1).unwrap();
        b.capacitor(a, rail, 1.);
        b.capacitor(rail, out, 1.);
        b.resistor(out, GROUND, 1.);
        let mut c = b.build()?;
        assert!(c.prepare_periodic_rates(0., 10.).is_empty());
        assert!(c.before_source_jump(0., 1.).is_some());
        Ok(())
    }

    #[test]
    fn clock_plate_currents_and_sensed_outputs_agree_at_every_corner() -> Result<()> {
        use crate::floquet::{ForcedOrbit, PeriodicOrbit, Shooting};
        use crate::{Config, Method, Simulator};
        let run = |load: &str, workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let c = b.node("c");
            let pulse =
                PulseWaveform::from_spice(&[0., 1., 0., 1e-6, 1e-6, 4e-6, 10e-6], 50e-9, 60e-6)?;
            let clock = b
                .named_voltage("V1", a, GROUND, Source::Pulse(pulse), Z::default())?
                .0;
            b.prescribed_voltage_derivative(a, GROUND, 1).unwrap();
            let meter = |b: &mut CircuitBuilder, p, n, dc| {
                b.named_voltage("VS", p, n, Source::Dc(dc), Z::default())
            };
            let (p, n, other, gain) = match load {
                "wrap" | "half" | "half_rounded" | "third_rounded" | "repeat" => {
                    let end = 10e-6_f64.next_down();
                    let knots = match load {
                        "wrap" => vec![(0., 0.), (end, 1.)],
                        "half" => vec![(0., 0.), (5e-6, 1.)],
                        "half_rounded" => vec![(0., 0.), (0.5 * end, 1.)],
                        "third_rounded" => vec![(0., 0.), (end / 3., 1.)],
                        _ => vec![(0., 0.), (1e-6, 1.), (1e-6, 1.), (end, 0.)],
                    };
                    let pwl = Source::timed_pwl(knots, Some(0.), 0.).unwrap();
                    b.named_voltage("V2", c, GROUND, pwl, Z::default())?;
                    b.prescribed_voltage_derivative(c, GROUND, 1).unwrap();
                    (a, GROUND, Node(clock), 1.)
                }
                "supply" => (a, c, meter(&mut b, c, GROUND, 5.)?, -1.),
                "series" => (c, GROUND, meter(&mut b, a, c, 0.)?, -1.),
                "buffer" => (c, GROUND, b.vcvs(c, GROUND, a, GROUND, 2.), 2.),
                "cascade" => {
                    let d = b.node("d");
                    let e = b.node("e");
                    b.vcvs(c, GROUND, a, GROUND, 2.);
                    b.vcvs(d, GROUND, c, GROUND, 2.);
                    (e, GROUND, meter(&mut b, d, e, 0.)?, -4.)
                }
                "sense" => {
                    let vs = meter(&mut b, c, GROUND, 0.)?;
                    let h = b.node("h");
                    b.vcvs(h, GROUND, vs, GROUND, 1e3);
                    b.resistor(h, GROUND, 1e3);
                    (a, c, vs, -1.)
                }
                _ => unreachable!(),
            };
            b.capacitor(p, n, 1e-9);
            let circuit = b.build()?;
            let sense = circuit.node("h");
            let mut sim = Simulator::new(
                circuit,
                Config {
                    osdi_workers: workers,
                    initial_step: 50e-9,
                    max_step: 50e-9,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let cfg = Shooting {
                period: 10e-6,
                max_newton: 10,
                atol: 1e-9,
                rtol: 1e-7,
            };
            let mut bits = vec![];
            let mut check = |samples: Vec<(f64, &[f64])>| {
                for (us, current) in [(0., -1e-3), (1., 0.), (5., 1e-3), (6., 0.), (10., -1e-3)] {
                    let (_, x) = samples
                        .iter()
                        .find(|(t, _)| (t - us * 1e-6).abs() < 1e-18)
                        .unwrap();
                    let input = if matches!(load, "buffer" | "cascade") {
                        0.
                    } else {
                        current
                    };
                    assert!((x[clock] - input).abs() < 1e-12, "{load} {us} {x:?}");
                    assert!(
                        (x[other.0] - gain * current).abs() < 1e-12,
                        "{load} {us} {x:?}"
                    );
                    if let Some(h) = sense {
                        assert!((x[h.0] - 1e3 * x[other.0]).abs() < 1e-12, "{us} {x:?}");
                    }
                    if load == "wrap" {
                        assert!((x[c.0] - (us % 10.) / 10.).abs() < 1e-12, "{us} {x:?}");
                    } else if load == "repeat" {
                        let level = if us == 0. { 0. } else { (10. - us) / 9. };
                        assert!((x[c.0] - level).abs() < 1e-12, "{us} {x:?}");
                    }
                }
                if matches!(load, "half" | "half_rounded" | "third_rounded") {
                    // The sawtooth resets inside the orbit as well as at the
                    // strobe. Check the exact outgoing level on every mesh.
                    let cycles = if load == "third_rounded" { 3 } else { 2 };
                    let period = cfg.period / f64::from(cycles);
                    for i in 0..=cycles {
                        let t = f64::from(i) * period;
                        let (_, x) = samples.iter().find(|(time, _)| *time == t).unwrap();
                        assert_eq!(x[c.0], 0., "sawtooth at {t:e}");
                    }
                    for &(t, x) in &samples {
                        let level = (t / period).fract();
                        assert!((x[c.0] - level).abs() <= 8. * f64::EPSILON, "{t:e} {x:?}");
                    }
                }
                for (t, x) in samples {
                    bits.push(t.to_bits());
                    bits.extend(x.iter().map(|v| v.to_bits()));
                }
            };
            check(ForcedOrbit::shoot(&sim, cfg)?.samples().collect());
            sim.config.method = Method::BackwardEuler;
            let pair = PeriodicOrbit::shoot_events(&sim, cfg, None).unwrap();
            check(pair.coarse.samples().collect());
            check(pair.refined.samples().collect());
            Ok(bits)
        };
        for load in [
            "supply",
            "series",
            "buffer",
            "cascade",
            "sense",
            "wrap",
            "half",
            "half_rounded",
            "third_rounded",
            "repeat",
        ] {
            assert_eq!(run(load, 1)?, run(load, 4)?);
        }
        Ok(())
    }

    #[test]
    fn a_pwl_clock_keeps_its_period_when_three_cycles_miss_the_strobe() -> Result<()> {
        let period = 7e-6_f64;
        let third = period / 3.;
        assert_ne!(third * 3., period);
        let end = third.next_down();
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let wave = Source::timed_pwl(vec![(0., 0.), (end, 1.)], Some(0.), 0.).unwrap();
        b.voltage(input, GROUND, wave);
        let mut circuit = b.build()?;
        circuit.defer_clock_currents(&mut Vec::new(), period);
        assert_eq!(circuit.next_break(0.), Some(end));
        Ok(())
    }

    #[test]
    fn algebraic_rate_keeps_a_pwl_jump_at_the_wrap() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let wave = Source::timed_pwl(vec![(0., 1.), (1., 0.), (2., 1.)], Some(1.), 0.).unwrap();
        b.named_voltage("V1", input, GROUND, wave, Z::default())?;
        b.prescribed_voltage_derivative(input, GROUND, 1).unwrap();
        let mut circuit = b.build()?;
        circuit.prepare_periodic_rates(1., 1.);
        assert!(circuit.before_source_jump(2., 3.).is_some());
        Ok(())
    }

    #[test]
    fn voltage_phasor_and_derivative_survive_opposing_current_drives() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let sine =
            |angle| crate::AnalyticWaveform::parse("sin", &[0., 1., 1., 0., 0., angle], 1e-3, 1.);
        let voltage = sine(90.)?;
        let (_, _, expected) = voltage.hb_tone(&[1.])?;
        let branch = b.named_voltage("v1", out, GROUND, Source::Analytic(voltage), Z::default())?;
        for angle in [90., 270.] {
            b.current(GROUND, out, Source::Analytic(sine(angle)?));
        }
        let circuit = b.build()?;
        let orbit = circuit.harmonic_balance(1., 1)?;
        assert_eq!(orbit.harmonics[1][branch.0], Z::default());
        assert_eq!(orbit.harmonics[1][out.0], expected);
        let axes = [crate::HbMismatchParameter::Primitive("v1.amplitude".into())];
        let report = circuit.hb_mismatch(&orbit, &[1], (out, GROUND), &axes, &[[(0, 1.)]], None)?;
        assert_eq!(report.points[0].derivatives, [expected]);
        Ok(())
    }

    #[test]
    fn opposed_cardinal_sines_cancel_without_erasing_small_phase_offsets() -> Result<()> {
        let circuit = |a, b| {
            let mut builder = CircuitBuilder::new();
            let out = builder.node("out");
            builder.resistor(out, GROUND, 1.);
            for angle in [a, b] {
                let wave =
                    crate::AnalyticWaveform::parse("sin", &[0., 1., 1., 0., 0., angle], 1e-3, 1.)?;
                builder.current(GROUND, out, Source::Analytic(wave));
            }
            builder.build()
        };
        for (a, b) in [(0., 180.), (-90., 90.), (90., 270.)] {
            let err = circuit(a, b)?.harmonic_balance(1., 1).unwrap_err();
            assert_eq!(
                HbInputDiagnostic::from_error(&err),
                Some(HbInputDiagnostic::EmptyExcitation)
            );
        }
        let weak = circuit(0., 180. + 1e-10)?.harmonic_balance(1., 1)?;
        assert!((weak.harmonics[1][0].re + 0.5 * 1e-10_f64.to_radians()).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn triangular_pwl_nulls_do_not_force_the_diode_balance() -> Result<()> {
        for (peak, spacing) in [(50, 2), (40, 5)] {
            let c = crate::parse_netlist(&format!(
                "V1 in 0 0.8
                 R1 in b 2k
                 V3 p 0 PWL(0 0 {peak}n 0.2 100n 0) r=0
                 Rp p b 1k
                 D1 b 0 dd
                 Cb b 0 20p
                 .model dd d is=1e-14 n=1.2"
            ))?;
            let (_, [drive]) = c.hb_drives([10e6], [20])?;
            for (i, bin) in drive.iter().enumerate() {
                assert_eq!(
                    bin.iter().all(|&z| z == Z::default()),
                    (i + 1) % spacing == 0
                );
            }
            let hb = c.harmonic_balance(10e6, 20)?;
            if peak == 50 {
                let v = 2. * hb.harmonics[1][c.node("b").unwrap().0].abs();
                assert!((v - 0.0414224).abs() < 1e-6, "{v}");
            }
        }
        Ok(())
    }

    #[test]
    fn narrow_voltage_drive_cannot_hide_a_conducting_switch() -> Result<()> {
        for wave in [
            "PULSE(0 1.8 100n 1n 1n 9n 1u)",
            "PWL(0 0 100n 0 101n 1.8 110n 1.8 111n 0 1u 0) r=0",
        ] {
            let deck = format!(
                "Vdd vdd 0 1.8
                 Vdn dn 0 {wave}
                 M1 o dn 0 0 nm w=2u l=0.2u
                 .model nm nmos level=1 vto=0.6 kp=200u lambda=0
                 Rp vdd o 30k
                 Cf o 0 100p"
            );
            let c = crate::parse_netlist(&deck)?;
            for k in [9, 15] {
                let err = c.harmonic_balance(1e6, k).unwrap_err();
                assert!(err.to_string().contains("harmonic truncation"), "{err}");
            }
            // The same pulse on a separate linear subcircuit is harmless.
            let isolated = deck.replace("M1 o dn", "Rdn dn 0 1k\nM1 o 0");
            crate::parse_netlist(&isolated)?.harmonic_balance(1e6, 9)?;
        }
        Ok(())
    }

    #[test]
    fn nearly_full_duty_preserves_the_low_triangle() -> Result<()> {
        let edge = 2_f64.powi(-54);
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        b.current(
            GROUND,
            out,
            Source::Pulse(PulseWaveform {
                lo: 1.,
                hi: 0.,
                delay: 0.25,
                rise: edge,
                fall: edge,
                width: 1. - 2. * edge,
                period: 1.,
            }),
        );
        let orbit = b.build()?.harmonic_balance(1., 3)?;
        for (h, block) in orbit.harmonics.iter().enumerate() {
            let expected = phase(-TAU * 0.25 * h as f64) * edge;
            assert!((block[out.0] - expected).abs() < 1e-14 * edge);
        }
        Ok(())
    }

    #[test]
    fn periodic_pulse_sub_grid_area_and_empty_drive_diagnostics() -> Result<()> {
        let edge = 2_f64.powi(-60);
        let pulse = PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 2.25,
            rise: edge,
            width: edge,
            fall: edge,
            period: 1.,
        };
        let circuit = |sources: &[PulseWaveform]| {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.resistor(out, GROUND, 1.);
            for &source in sources {
                b.current(GROUND, out, Source::Pulse(source));
            }
            b.build()
        };
        let c = circuit(&[pulse])?;
        let orbit = c.harmonic_balance(1., 3)?;
        for (h, block) in orbit.harmonics.iter().enumerate() {
            let expected = phase(-0.25 * TAU * h as f64) * (2. * edge);
            assert!((block[0] - expected).abs() < 1e-14 * edge);
        }
        let err = c.harmonic_balance(1.1, 3).unwrap_err();
        assert!(err.to_string().contains("PULSE frequency"), "{err}");
        for c in [
            circuit(&[PulseWaveform { hi: 0., ..pulse }])?,
            circuit(&[pulse, PulseWaveform { hi: -1., ..pulse }])?,
        ] {
            let err = c.harmonic_balance(1., 3).unwrap_err();
            assert_eq!(
                HbInputDiagnostic::from_error(&err),
                Some(HbInputDiagnostic::EmptyExcitation)
            );
        }
        Ok(())
    }
}
