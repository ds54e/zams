use crate::detmath;
use crate::{api::AmsDriverHandle, error, voltage, DenseStep, Logic, Node, Result, SnapshotData};

// Match sort_by(total_cmp) followed by Vec::dedup. Equal sort keys have
// identical bits, but numeric deduplication must keep -0.0 ahead of +0.0.
fn sort_dedup(values: &mut [f64]) -> usize {
    values.sort_unstable_by(f64::total_cmp);
    let mut len = 0;
    for i in 0..values.len() {
        if len == 0 || values[i] != values[len - 1] {
            values[len] = values[i];
            len += 1;
        }
    }
    len
}

// Affine guards fit inline. Nonlinear brackets can contribute arbitrarily
// many cuts, including repeated roots at adjacent bracket endpoints.
struct GuardCuts {
    stack: [f64; 64],
    used: usize,
    spill: Vec<f64>,
}

impl GuardCuts {
    fn new() -> Self {
        Self {
            stack: [0.; 64],
            used: 0,
            spill: Vec::new(),
        }
    }

    fn push(&mut self, value: f64) {
        if self.used < self.stack.len() {
            self.stack[self.used] = value;
            self.used += 1;
        } else {
            if self.spill.is_empty() {
                self.spill.reserve(2 * self.stack.len());
                self.spill.extend_from_slice(&self.stack);
            }
            self.spill.push(value);
        }
    }

    fn sorted_unique(&mut self) -> &[f64] {
        let values = if self.spill.is_empty() {
            &mut self.stack[..self.used]
        } else {
            self.spill.as_mut_slice()
        };
        let len = sort_dedup(values);
        &values[..len]
    }
}

/// Coefficients of g(u) on the normalized interval 0 <= u <= 1.
#[derive(Copy, Clone, Debug)]
pub struct Quadratic {
    pub a: f64,
    pub b: f64,
    pub c: f64,
}
impl Quadratic {
    #[inline]
    pub fn through(y0: f64, ym: f64, y1: f64, m: f64) -> Self {
        let a = ((ym - y0) - m * (y1 - y0)) / (m * (m - 1.));
        Self {
            a,
            b: y1 - y0 - a,
            c: y0,
        }
    }
    #[inline]
    pub fn at(self, u: f64) -> f64 {
        (self.a * u + self.b) * u + self.c
    }
    fn is_finite(self) -> bool {
        self.a.is_finite() && self.b.is_finite() && self.c.is_finite()
    }
    // A stationary contact need not publish a crossing in the forward run.
    pub(crate) fn grazing(self, resolution: f64) -> bool {
        let vertex = -self.b / (2. * self.a);
        ((0. ..=1.).contains(&vertex) && self.at(vertex).abs() <= resolution)
            || (self.a == 0. && self.b == 0. && self.c.abs() <= resolution)
    }
    pub fn roots(self) -> Vec<f64> {
        self.unit_roots().collect()
    }
    fn unit_roots(self) -> impl Iterator<Item = f64> {
        let Self { a, b, c } = self;
        let mut r = [0.; 2];
        let mut len = 0;
        if a.abs() <= f64::EPSILON * b.abs() {
            if b != 0. {
                r[0] = -c / b;
                len = 1;
            }
        } else {
            let d = detmath::mul_add(b, b, -4. * a * c);
            if d >= 0. {
                let q = -0.5 * (b + detmath::sqrt(d).copysign(b));
                if q == 0. {
                    r[0] = -b / (2. * a);
                    len = 1;
                } else {
                    r = [q / a, c / q];
                    len = 2;
                }
            }
        }
        // At most two roots. Preserve total ordering before numeric dedup,
        // including the choice of -0.0 when the two zeros coincide.
        if len == 2 {
            if r[0].total_cmp(&r[1]).is_gt() {
                r.swap(0, 1);
            }
            if r[0] == r[1] {
                len = 1;
            }
        }
        r.into_iter().take(len).filter(|u| (0. ..=1.).contains(u))
    }
}
/// Safeguarded inverse quadratic interpolation with bisection (Brent-Dekker).
pub fn brent(mut a: f64, mut b: f64, tol: f64, f: impl Fn(f64) -> f64) -> Result<f64> {
    let (mut fa, mut fb) = (f(a), f(b));
    if !(tol > 0. && [a, b, tol, fa, fb].iter().all(|x| x.is_finite())) {
        return Err(error("invalid root bracket"));
    }
    if fa == 0. {
        return Ok(a);
    }
    if fb == 0. {
        return Ok(b);
    }
    if fa.is_sign_positive() == fb.is_sign_positive() {
        return Err(error("invalid root bracket"));
    }
    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb)
    }
    let (mut c, mut fc, mut d, mut bisect) = (a, fa, a, true);
    // A flat root can require many interpolations. Force a bisection if
    // the last interpolation failed to halve the bracket. Every probe is
    // strictly interior until the endpoints are adjacent floats.
    let mut force_bisection = false;
    loop {
        let width = (b - a).abs();
        if width <= tol || fb == 0. || a.min(b).next_up() >= a.max(b) {
            return Ok(b);
        }
        let mut s = if fa != fc && fb != fc {
            a * fb * fc / ((fa - fb) * (fa - fc))
                + b * fa * fc / ((fb - fa) * (fb - fc))
                + c * fa * fb / ((fc - fa) * (fc - fb))
        } else {
            b - fb * (b - a) / (fb - fa)
        };
        let bound = (3. * a + b) / 4.;
        let span = if bisect { (b - c).abs() } else { (c - d).abs() };
        bisect = force_bisection
            || !s.is_finite()
            || s <= a.min(b)
            || s >= a.max(b)
            || s < bound.min(b)
            || s > bound.max(b)
            || (s - b).abs() >= span / 2.
            || span < tol;
        if bisect {
            s = a.midpoint(b)
        }
        let fs = f(s);
        if !fs.is_finite() {
            return Err(error("non-finite guard"));
        }
        d = c;
        c = b;
        fc = fb;
        if fa.is_sign_positive() != fs.is_sign_positive() {
            b = s;
            fb = fs
        } else {
            a = s;
            fa = fs
        }
        if fa.abs() < fb.abs() {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut fa, &mut fb)
        }
        force_bisection = !bisect && (b - a).abs() > width * 0.5;
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Threshold {
    /// The caller supplies enough brackets to isolate simple zeros of the
    /// nonlinear expression on each DAE step. Each bracket is refined by Brent.
    Nonlinear {
        measure: fn(&dyn Fn(Node) -> f64) -> f64,
        low: f64,
        high: f64,
        brackets: usize,
    },
    /// Compare the pad relative to a moving electrical reference.
    Differential {
        reference: Node,
        low: f64,
        high: f64,
    },
    /// Square wave of continuous phase, high during the first half cycle.
    Periodic {
        period: f64,
        offset: f64,
    },
    Absolute {
        low: f64,
        high: f64,
    },
    Ratio {
        vdd: Node,
        vss: Node,
        low: f64,
        high: f64,
    },
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuardPolicy {
    Snap,
    X,
}

// Use the default voltage tolerance only to recognize a pad at the
// collapsed rail. A live supply can have much smaller valid thresholds.
pub const STARTUP_VNTOL: f64 = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES[2];

/// Shared power-up convention for ratiometric receivers and physical timing.
pub fn at_collapsed_low_rail(pad: f64, vdd: f64, vss: f64) -> bool {
    vdd <= vss && (pad - vss).abs() <= STARTUP_VNTOL
}

// The first rise from a collapsed rail needs no rearm excursion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
enum Arm {
    Spent = 0,
    Ready = 1,
    Startup = 2,
}

#[derive(Clone, Debug)]
pub struct SsE2l {
    pub pad: Node,
    pub threshold: Threshold,
    pub tx: f64,
    /// Mid-band X dwell in seconds under GuardPolicy::X. Zero inherits `tx`.
    pub tx_x: f64,
    /// For ratio thresholds, force X below this live VDD−VSS span (volts).
    /// Zero disables undervoltage lockout.
    pub min_span: f64,
    pub policy: GuardPolicy,
    pub invasive: bool,
    pub epsilon_g: f64,
    pub epsilon_arm: f64,
    pub part: u32,
    pub slot: u32,
    pub driver: AmsDriverHandle,
    state: Logic,
    armed: [Arm; 2],
    initial_above: bool,
    vams: Option<(crate::vams::EventKind, f64)>,
    actions: Option<SnapshotData<Vec<crate::vams::Assignment>>>,
    pending: Option<(f64, Logic)>,
    replayed: bool,
}
#[derive(Clone, Debug)]
pub struct Crossing {
    pub time: f64,
    pub part: u32,
    pub slot: u32,
    pub driver: AmsDriverHandle,
    pub value: Logic,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct GuardMemory {
    state: Logic,
    armed: [Arm; 2],
    pending: Option<(f64, Logic)>,
    replayed: bool,
}
impl GuardMemory {
    // A snapshot must preserve the sign of a zero deadline, even though
    // ordinary equality (used by the periodic solver) ignores it.
    fn same_bits(self, other: Self) -> bool {
        let pending = |m: Self| m.pending.map(|(t, level)| (t.to_bits(), level));
        self.state == other.state
            && self.armed == other.armed
            && self.replayed == other.replayed
            && pending(self) == pending(other)
    }

    pub(crate) fn encode(self, w: &mut crate::disk_io::Encoder) {
        w.word(self.state as u64);
        // Preserve the two flag bytes of existing guard snapshots.
        w.flag(self.armed[0] == Arm::Ready);
        w.0.push(self.armed[1] as u8);
        // A replay hold has no pending deadline. Keep the existing tags
        // for ordinary idle and timed receivers.
        w.0.push(if self.replayed {
            2
        } else {
            u8::from(self.pending.is_some())
        });
        if let Some((deadline, logic)) = self.pending {
            w.float(deadline);
            w.word(logic as u64);
        }
    }
    pub(crate) fn decode(r: &mut crate::disk_io::Decoder) -> Result<Self> {
        let mut memory = Self {
            state: Logic::from_tag(r.word()?)?,
            armed: [
                if r.flag()? { Arm::Ready } else { Arm::Spent },
                match r.0.split_off_first() {
                    Some(0) => Arm::Spent,
                    Some(1) => Arm::Ready,
                    Some(2) => Arm::Startup,
                    _ => return Err(crate::disk_io::invalid()),
                },
            ],
            pending: None,
            replayed: false,
        };
        match r.0.split_off_first() {
            Some(0) => (),
            Some(1) => memory.pending = Some((r.nonnegative()?, Logic::from_tag(r.word()?)?)),
            Some(2) => memory.replayed = true,
            _ => return Err(crate::disk_io::invalid()),
        }
        Ok(memory)
    }
}

impl SnapshotData<Vec<SsE2l>> {
    /// Trial updates may change only GuardMemory. Keep the snapshot shared
    /// until the first change, then process the remaining guards in place.
    pub(crate) fn try_update_memory(
        &mut self,
        mut update: impl FnMut(&mut SsE2l) -> Result<()>,
    ) -> Result<()> {
        for i in 0..self.len() {
            let mut trial = self[i].clone();
            update(&mut trial)?;
            if !trial.memory().same_bits(self[i].memory()) {
                let guards = &mut self[i..];
                guards[0] = trial;
                for guard in &mut guards[1..] {
                    update(guard)?;
                }
                break;
            }
        }
        Ok(())
    }
}

impl SsE2l {
    pub(crate) fn hash_definition(
        &self,
        layout: &mut crate::fingerprint::Digest,
        params: &mut crate::fingerprint::Digest,
    ) -> Result<()> {
        layout.nodes(&[self.pad]);
        layout.words(&[
            self.part.into(),
            self.slot.into(),
            self.driver.net.0 as u64,
            self.driver.ordinal.into(),
        ]);
        match self.threshold {
            Threshold::Absolute { low, high } => {
                layout.word(0);
                params.numbers(&[low, high]);
            }
            Threshold::Differential {
                reference,
                low,
                high,
            } => {
                layout.word(1);
                layout.nodes(&[reference]);
                params.numbers(&[low, high]);
            }
            Threshold::Ratio {
                vdd,
                vss,
                low,
                high,
            } => {
                layout.word(2);
                layout.nodes(&[vdd, vss]);
                params.numbers(&[low, high]);
            }
            Threshold::Periodic { period, offset } => {
                layout.word(3);
                params.numbers(&[period, offset]);
            }
            Threshold::Nonlinear { .. } => {
                return Err(error("nonlinear guard callback has no portable identity"))
            }
        }
        params.numbers(&[self.tx, self.epsilon_g, self.epsilon_arm]);
        if self.tx_x != 0. {
            params.bytes(b"tx_x");
            params.word(self.tx_x.to_bits());
        }
        if self.min_span != 0. {
            params.bytes(b"min_span");
            params.word(self.min_span.to_bits());
        }
        params.words(&[
            self.policy as u64,
            self.invasive as u64,
            self.initial_above as u64,
        ]);
        params.word(self.vams.is_some() as u64);
        if let Some((kind, tol)) = self.vams {
            params.words(&[kind as u64, tol.to_bits()]);
        }
        layout.word(self.actions().len() as u64);
        for action in self.actions() {
            use crate::vams::{Assignment, Target};
            match *action {
                Assignment::Event { model, event } => {
                    layout.bytes(b"event");
                    layout.words(&[model as u64, event as u64]);
                }
                Assignment::Drive { id, target, .. } => {
                    layout.word(id.0 as u64);
                    match target {
                        Target::Constant(v) => params.word(v.to_bits()),
                        Target::Voltage(p, n) => {
                            layout.bytes(b"sample V(p,n)");
                            layout.nodes(&[p, n]);
                        }
                    }
                }
            }
        }
        Ok(())
    }
    pub(crate) fn memory(&self) -> GuardMemory {
        GuardMemory {
            state: self.state,
            armed: self.armed,
            pending: self.pending,
            replayed: self.replayed,
        }
    }
    pub(crate) fn restore(&mut self, memory: GuardMemory) {
        self.state = memory.state;
        self.armed = memory.armed;
        self.pending = memory.pending;
        self.replayed = memory.replayed;
    }
    pub(crate) fn restore_delivery(&mut self, memory: GuardMemory) {
        let displaced = self.state != memory.state || self.waiting();
        self.restore(memory);
        self.replayed |= displaced && !self.waiting();
    }
    pub fn new(
        pad: Node,
        threshold: Threshold,
        part: u32,
        slot: u32,
        driver: AmsDriverHandle,
    ) -> Self {
        Self {
            pad,
            threshold,
            part,
            slot,
            driver,
            tx: 0.,
            tx_x: 0.,
            min_span: 0.,
            policy: GuardPolicy::Snap,
            invasive: false,
            epsilon_g: 0.,
            epsilon_arm: 0.,
            state: Logic::X,
            armed: [Arm::Ready; 2],
            initial_above: false,
            vams: None,
            actions: None,
            pending: None,
            replayed: false,
        }
    }
    /// Interpret a single voltage threshold as a directional Verilog-AMS event.
    /// The time tolerance is in seconds. A zero requests machine precision.
    /// The simulator reports these crossings to analog callers. In a solver bridge
    /// they run their analog assignments without driving an SV boundary slot.
    pub fn vams_event(mut self, kind: crate::vams::EventKind, time_tol: f64) -> Result<Self> {
        match self.threshold {
            Threshold::Absolute { low, high } | Threshold::Differential { low, high, .. }
                if low.is_finite() && low == high => {}
            _ => {
                return Err(error(
                    "VAMS event requires a single finite voltage threshold",
                ))
            }
        }
        if !time_tol.is_finite() || time_tol < 0. {
            return Err(error("invalid VAMS event tolerance"));
        }
        self.initial_above = kind == crate::vams::EventKind::Above;
        self.vams = Some((kind, time_tol));
        Ok(self)
    }

    /// Set a transition target on every matching event. Stateful contributions
    /// make this an invasive guard so feedback takes effect on the accepted mesh.
    pub fn drive_transition(&mut self, id: crate::vams::TransitionId, target: f64) -> Result<()> {
        self.drive_transition_at(id, target, None)
    }

    /// Register the assignment line that supplies the target when this event fires.
    pub fn drive_transition_at(
        &mut self,
        id: crate::vams::TransitionId,
        target: f64,
        source: Option<crate::SourceLine>,
    ) -> Result<()> {
        if !target.is_finite() {
            return Err(error("invalid VAMS event assignment"));
        }
        self.add_assignment(id, crate::vams::Target::Constant(target), source)
    }

    /// Sample V(p,n) when this event fires and hold it as the transition
    /// target, including throughout any transport delay and output ramp.
    pub fn drive_transition_sampled_at(
        &mut self,
        id: crate::vams::TransitionId,
        p: Node,
        n: Node,
        source: Option<crate::SourceLine>,
    ) -> Result<()> {
        self.add_assignment(id, crate::vams::Target::Voltage(p, n), source)
    }

    fn add_assignment(
        &mut self,
        id: crate::vams::TransitionId,
        target: crate::vams::Target,
        source: Option<crate::SourceLine>,
    ) -> Result<()> {
        self.add_action(crate::vams::Assignment::Drive { id, target, source })
    }

    pub(crate) fn add_action(&mut self, action: crate::vams::Assignment) -> Result<()> {
        if self.vams.is_none() {
            return Err(error("invalid VAMS event assignment"));
        }
        self.actions
            .get_or_insert_with(SnapshotData::default)
            .push(action);
        self.invasive = true;
        Ok(())
    }
    pub(crate) fn actions(&self) -> &[crate::vams::Assignment] {
        self.actions.as_deref().map_or(&[], Vec::as_slice)
    }
    /// Whether crossings from this guard are published to the digital boundary.
    pub fn is_boundary_guard(&self) -> bool {
        self.vams.is_none()
    }
    fn publishes(&self, level: Logic) -> bool {
        self.vams.is_none_or(|(kind, _)| kind.accepts(level))
    }
    pub fn state(&self) -> Logic {
        self.state
    }
    fn uvlo_rails(&self) -> Option<(Node, Node)> {
        if self.min_span > 0. {
            if let Threshold::Ratio { vdd, vss, .. } = self.threshold {
                return Some((vdd, vss));
            }
        }
        None
    }
    fn undervoltage(&self, v: impl Fn(Node) -> f64) -> bool {
        self.uvlo_rails()
            .is_some_and(|(dd, ss)| v(dd) - v(ss) < self.min_span)
    }
    pub(crate) fn can_enter_x(&self) -> bool {
        self.is_boundary_guard() && (self.policy == GuardPolicy::X || self.uvlo_rails().is_some())
    }
    pub(crate) fn same_sample(&self, before: &[f64], after: &[f64]) -> bool {
        let sample = |x: &[f64]| {
            let v = |node| voltage(x, node);
            (self.guards(v), self.undervoltage(v))
        };
        let (a, low) = sample(before);
        let (b, next_low) = sample(after);
        if low != next_low || a == b || !self.can_enter_x() {
            return low == next_low && a == b;
        }
        // Charge projection can move the pad by a few ULPs. Never ignore
        // even that much motion across a trip or an exact landing.
        let scale = voltage(before, self.pad)
            .abs()
            .max(voltage(after, self.pad).abs());
        a.into_iter()
            .zip(b)
            .zip([-self.epsilon_g, self.epsilon_g])
            .all(|((x, y), trip)| {
                (x - y).abs() <= 8. * f64::EPSILON * scale
                    && x.partial_cmp(&trip) == y.partial_cmp(&trip)
            })
    }
    pub(crate) fn replaying_delivery(&self) -> bool {
        self.replayed
    }
    // A clipped replay can start strictly behind an already delivered
    // crossing. Keep the delivery while the signal approaches that same
    // surface. Equality and movement away remain ordinary observations.
    fn approaching_delivery(&self, s: &DenseStep, left: f64, u: f64) -> bool {
        let first = |n| s.node_at(n, left);
        let sample = |n| s.node_at(n, u);
        if let Some((dd, ss)) = self.uvlo_rails() {
            let a = first(dd) - first(ss) - self.min_span;
            let b = sample(dd) - sample(ss) - self.min_span;
            if self.state != Logic::X && a < b && b < 0.
                || self.state == Logic::X && a > b && b > 0.
            {
                return true;
            }
        }
        if self.policy != GuardPolicy::X {
            return false;
        }
        let [lo, hi] = self.guards(first);
        let [l, h] = self.guards(sample);
        match self.state {
            Logic::Low => lo > l && l > -self.epsilon_g,
            Logic::High => hi < h && h < self.epsilon_g,
            Logic::X => lo < l && l < -self.epsilon_g || hi > h && h > self.epsilon_g,
            _ => false,
        }
    }
    pub(crate) fn supply_surface(&self, s: &DenseStep) -> Option<(Quadratic, f64)> {
        let (dd, ss) = self.uvlo_rails()?;
        let margin = |u| (s.node_at(dd, u) - s.node_at(ss, u)) - self.min_span;
        let last = margin(1.);
        Some((
            Quadratic::through(margin(0.), margin(s.middle), last, s.middle),
            last,
        ))
    }
    fn guards(&self, v: impl Fn(Node) -> f64) -> [f64; 2] {
        let p = match self.threshold {
            Threshold::Nonlinear { measure, .. } => {
                // A clipped measurement (e.g. min with a rail) can hide a
                // non-finite input. Check only the nodes the callback reads.
                let invalid = std::cell::Cell::new(false);
                let y = measure(&|n| {
                    let x = v(n);
                    if !x.is_finite() {
                        invalid.set(true);
                    }
                    x
                });
                if invalid.get() {
                    return [f64::NAN; 2];
                }
                y
            }
            Threshold::Differential { reference, .. } => v(self.pad) - v(reference),
            Threshold::Periodic { period, offset } => {
                let phase = (v(self.pad) / period - offset).rem_euclid(1.);
                if !phase.is_finite() {
                    return [f64::NAN; 2];
                }
                return if phase < 0.5 { [1.; 2] } else { [-1.; 2] };
            }
            _ => v(self.pad),
        };
        let (l, h) = match self.threshold {
            Threshold::Periodic { .. } => unreachable!(),
            Threshold::Differential { low, high, .. }
            | Threshold::Absolute { low, high }
            | Threshold::Nonlinear { low, high, .. } => (low, high),
            Threshold::Ratio {
                vdd,
                vss,
                low,
                high,
            } => {
                let s = v(vss);
                let d = v(vdd);
                // Once both thresholds coincide at the rail, solver residue
                // there is a tie. Use the same tie for the dense fit and
                // instantaneous samples so it cannot create a root just
                // before collapse. Keep even tiny positive spans live.
                if self.epsilon_g == 0. && d.is_finite() && at_collapsed_low_rail(p, d, s) {
                    return [0.; 2];
                }
                let span = d - s;
                (s + low * span, s + high * span)
            }
        };
        [p - l, p - h]
    }
    fn samples(&self, s: &DenseStep) -> [[f64; 2]; 3] {
        [&*s.first, &s.stage, &s.last].map(|x| self.guards(|n| voltage(x, n)))
    }
    pub(crate) fn grazing(&self, s: &DenseStep, resolution: f64) -> bool {
        if self
            .supply_surface(s)
            .is_some_and(|(p, _)| p.grazing(resolution))
        {
            return true;
        }
        if matches!(
            self.threshold,
            Threshold::Nonlinear { .. } | Threshold::Periodic { .. }
        ) {
            return false;
        }
        let [first, middle, last] = self.samples(s);
        [
            (0, Logic::Low, -self.epsilon_g),
            (1, Logic::High, self.epsilon_g),
        ]
        .iter()
        .any(|&(i, level, offset)| {
            self.state != level
                && self.publishes(level)
                && Quadratic::through(
                    first[i] - offset,
                    middle[i] - offset,
                    last[i] - offset,
                    s.middle,
                )
                .grazing(resolution)
        })
    }

    // Absolute, differential and ratio guard surfaces are affine in voltage.
    // Every point on the segment has the same sign when both endpoints do.
    pub(crate) fn clear_on_segment(&self, x: &[f64], dc: &[f64]) -> bool {
        if matches!(
            self.threshold,
            Threshold::Nonlinear { .. } | Threshold::Periodic { .. }
        ) {
            return false;
        }
        let first = self.guards(|n| voltage(x, n));
        let last = self.guards(|n| voltage(dc, n));
        let margin = self.epsilon_g.abs().max(self.epsilon_arm.abs()) + 1e-9;
        if let Some((dd, ss)) = self.uvlo_rails() {
            let span = |v: &[f64]| voltage(v, dd) - voltage(v, ss) - self.min_span;
            let (a, b) = (span(x), span(dc));
            if !(a.is_finite() && b.is_finite() && ((a > 0. && b > 0.) || (a < 0. && b < 0.))) {
                return false;
            }
        }
        first.into_iter().zip(last).all(|(a, b)| {
            a.is_finite()
                && b.is_finite()
                && ((a > margin && b > margin) || (a < -margin && b < -margin))
        })
    }
    fn rearm(&mut self, g: [f64; 2]) {
        if g[0] >= self.epsilon_arm {
            self.armed[0] = Arm::Ready;
        }
        if self.armed[1] != Arm::Startup && g[1] <= -self.epsilon_arm {
            self.armed[1] = Arm::Ready;
        }
    }
    fn target(&mut self, v: impl Fn(Node) -> f64) -> Logic {
        let g = self.guards(&v);
        // Initialization and instantaneous jumps have no error channel.
        if !g[0].is_finite() || !g[1].is_finite() {
            self.armed = [Arm::Ready; 2];
            return Logic::X;
        }
        self.rearm(g);
        // Hold the Schmitt decision through its propagation delay. A
        // pending X is not a trip and may still clear on recovery.
        let held = match self.pending {
            Some((_, level @ (Logic::High | Logic::Low))) => level,
            _ => self.state,
        };
        if g == [0.; 2] && (held != Logic::X || self.vams.is_some()) {
            return held;
        }
        if let Threshold::Ratio { vdd, vss, .. } = self.threshold {
            if held == Logic::X
                && self.vams.is_none()
                && self.epsilon_g == 0.
                && at_collapsed_low_rail(v(self.pad), v(vdd), v(vss))
            {
                self.armed[1] = Arm::Startup;
                return Logic::Low;
            }
            if self.armed[1] == Arm::Startup {
                // Moving thresholds can sweep past leakage. Even a low
                // to X transition would trigger a Verilog posedge.
                if v(self.pad) - v(vss) <= STARTUP_VNTOL && g[0] >= -STARTUP_VNTOL {
                    return Logic::Low;
                }
                self.armed[1] = Arm::Ready;
            }
        }
        if g[1] >= self.epsilon_g {
            if self.armed[1] == Arm::Ready {
                Logic::High
            } else {
                self.state
            }
        } else if g[0] <= -self.epsilon_g {
            if self.armed[0] == Arm::Ready {
                Logic::Low
            } else {
                self.state
            }
        } else if self.policy == GuardPolicy::X {
            Logic::X
        } else {
            held
        }
    }
    pub fn initialize(&mut self, x: &[f64]) {
        self.armed = [Arm::Ready; 2];
        self.restore_level(Logic::X);
        let v = |n| voltage(x, n);
        if !self.undervoltage(v) {
            let level = self.target(v);
            self.restore_level(level);
        }
    }
    pub(crate) fn waiting(&self) -> bool {
        self.pending.is_some()
    }
    fn restore_level(&mut self, v: Logic) {
        self.replayed = false;
        self.state = v;
        self.pending = None;
        if v == Logic::Low {
            self.armed[0] = Arm::Spent
        }
        if v == Logic::High {
            self.armed[1] = Arm::Spent
        }
    }
    fn publication(&self, time: f64) -> Crossing {
        Crossing {
            time,
            part: self.part,
            slot: self.slot,
            driver: self.driver,
            value: self.state,
        }
    }
    pub(crate) fn is_above(&self) -> bool {
        self.initial_above
    }
    pub(crate) fn initial_event(&self) -> Option<Crossing> {
        (self.initial_above && self.state == Logic::High).then(|| self.publication(0.))
    }
    fn emit(&mut self, t: f64, value: Logic) -> Crossing {
        self.restore_level(value);
        self.publication(t)
    }
    fn request(&mut self, t: f64, target: Logic) {
        self.replayed = false;
        if target == self.state {
            self.pending = None
        } else if !self.pending.is_some_and(|(_, v)| v == target) {
            let delay = if target == Logic::X && self.tx_x != 0. {
                self.tx_x
            } else {
                self.tx
            };
            self.pending = Some((t + delay, target))
        }
    }
    fn request_sample(&mut self, t: f64, v: impl Fn(Node) -> f64) {
        self.replayed = false;
        if self.undervoltage(&v) {
            // Power loss preempts even an already pending mid-band X. Arm
            // both levels so the pad can return to its pre-lockout level.
            self.armed = [Arm::Ready; 2];
            self.pending = (self.state != Logic::X).then_some((t, Logic::X));
        } else {
            let target = self.target(v);
            self.request(t, target);
        }
    }
    fn flush(&mut self, t: f64) -> Option<Crossing> {
        let (due, value) = self.pending?;
        // The interval endpoint and crossing + dwell can be different
        // roundings of the same instant. Complete the dwell before the
        // next interval can cancel it, without publishing past the cut.
        if !due.is_finite() || due > t.next_up().next_up() {
            return None;
        }
        let previous = self.state;
        let edge = self.emit(due.min(t), value);
        (self.publishes(value)
            && !(self.vams.is_some() && previous == Logic::X && !self.initial_above))
            .then_some(edge)
    }
    pub(crate) fn jump(&mut self, t: f64, x: &[f64]) -> Option<Crossing> {
        self.request_sample(t, |n| voltage(x, n));
        self.flush(t)
    }
    pub fn observe(&mut self, s: &DenseStep) -> Result<Vec<Crossing>> {
        self.observe_interval(s, true)
    }
    pub(crate) fn observe_interval(
        &mut self,
        s: &DenseStep,
        smooth_end: bool,
    ) -> Result<Vec<Crossing>> {
        self.observe_range(s, s.start, s.end, smooth_end)
    }
    // Use the original step and its original root brackets even for a prefix.
    // This keeps the event time and the dwell start bit-identical on replay.
    pub(crate) fn observe_range(
        &mut self,
        s: &DenseStep,
        from: f64,
        through: f64,
        smooth_end: bool,
    ) -> Result<Vec<Crossing>> {
        if let Threshold::Periodic { period, offset } = self.threshold {
            if !period.is_finite() || period <= 0. || !offset.is_finite() {
                return Err(error("invalid periodic guard"));
            }
            let last = voltage(&s.last, self.pad);
            let p = s.polynomial(self.pad);
            if !p.is_finite() {
                return Err(error("non-finite periodic guard"));
            }
            let vertex = -p.b / (2. * p.a);
            let mut lo = p.c.min(last);
            let mut hi = p.c.max(last);
            if (0. ..1.).contains(&vertex) {
                lo = lo.min(p.at(vertex));
                hi = hi.max(p.at(vertex));
            }
            let first = (2. * (lo / period - offset)).ceil();
            let last = (2. * (hi / period - offset)).floor();
            if !first.is_finite()
                || !last.is_finite()
                || first.abs().max(last.abs()) >= (1u64 << 53) as f64
            {
                return Err(error(
                    "periodic guard cycle exceeds floating-point resolution",
                ));
            }
            let mut edges = Vec::new();
            for half in first as i64..=last as i64 {
                let level = (half as f64 * 0.5 + offset) * period;
                for u in (Quadratic {
                    c: p.c - level,
                    ..p
                })
                .unit_roots()
                {
                    let slope = 2. * p.a * u + p.b;
                    let t = s.time_at(u);
                    if slope != 0. && t >= from && t <= through && (u < 1. || smooth_end) {
                        let high = (half % 2 == 0) == (slope > 0.);
                        edges.push((t, if high { Logic::High } else { Logic::Low }));
                    }
                }
            }
            edges.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut out = Vec::new();
            for (t, target) in edges {
                out.extend(self.flush(t));
                self.request(t, target);
            }
            out.extend(self.flush(through));
            return Ok(out);
        }
        // A replay can reverse before reaching the delivered threshold.
        // Split there so each comparison uses the current direction.
        let split_turn = |p: Quadratic, cuts: &mut GuardCuts| {
            let turn = -p.b / (2. * p.a);
            if turn > 0. && turn < 1. {
                cuts.push(turn);
            }
        };
        let mut cuts = GuardCuts::new();
        cuts.push(0.);
        cuts.push(1.);
        // Split at landing and re-arming surfaces independently. An excursion
        // shorter than the re-arm margin cannot publish repeated crossings.
        let levels = [
            (0, -self.epsilon_g),
            (1, self.epsilon_g),
            (0, self.epsilon_arm),
            (1, -self.epsilon_arm),
        ];
        let mut endpoint = None;
        if let Threshold::Nonlinear { brackets, .. } = self.threshold {
            if brackets == 0 {
                return Err(error("nonlinear guard requires a root bracket"));
            }
            let brackets = brackets.max(16);
            for (i, level) in levels {
                let f = |u: f64| self.guards(|n| s.node_at(n, u))[i] - level;
                let mut a = 0.;
                let mut fa = f(a);
                for j in 1..=brackets {
                    let b = j as f64 / brackets as f64;
                    let fb = f(b);
                    if !fa.is_finite() || !fb.is_finite() {
                        return Err(error("non-finite nonlinear guard"));
                    }
                    // An exact grid root can share a bracket with a return
                    // crossing. Probe just inside the open interval so Brent
                    // cannot return the known endpoint for the second root.
                    const TOL: f64 = 4. * f64::EPSILON;
                    let inset = TOL.min(0.5 * (b - a));
                    let probe = if fa == 0. && fb != 0. {
                        Some(a + inset)
                    } else if fb == 0. && fa != 0. {
                        Some(b - inset)
                    } else {
                        None
                    };
                    // A rounded measurement may still be zero at the probe.
                    // In that case use the same vertex search as for a dip.
                    let mut split = probe.map(|u| (u, f(u))).filter(|&(_, y)| y != 0.);
                    if split.is_none() && (fa == 0. || fb == 0. || fa.signum() == fb.signum()) {
                        let mid = f((a + b) * 0.5);
                        if !mid.is_finite() {
                            return Err(error("non-finite nonlinear guard"));
                        }
                        let p = Quadratic::through(fa, mid, fb, 0.5);
                        let u = -p.b / (2. * p.a);
                        if (0. ..1.).contains(&u) {
                            let t = a + (b - a) * u;
                            split = Some((t, f(t)));
                        }
                    }
                    let mut left = a;
                    let mut fleft = fa;
                    for (right, fright) in split.into_iter().chain(std::iter::once((b, fb))) {
                        if !fright.is_finite() {
                            return Err(error("non-finite nonlinear guard"));
                        }
                        if fleft == 0. {
                            cuts.push(left);
                        }
                        if fright == 0. {
                            cuts.push(right);
                        } else if fleft != 0. && fleft.signum() != fright.signum() {
                            cuts.push(brent(left, right, TOL, f)?);
                        }
                        left = right;
                        fleft = fright;
                    }
                    a = b;
                    fa = fb;
                }
            }
        } else if let Some((_, ttol)) = self.vams {
            let g = |u| self.guards(|n| s.node_at(n, u))[1];
            let p = Quadratic::through(g(0.), g(s.middle), g(1.), s.middle);
            if !p.is_finite() {
                return Err(error("non-finite VAMS guard"));
            }
            // A request for a coarse time tolerance must still distinguish
            // nearby roots and preserve the sign of the open intervals.
            crate::vams::cuts(p, (ttol / (s.end - s.start)).min(4. * f64::EPSILON), |u| {
                cuts.push(u)
            });
        } else {
            // Sample the pad and moving rails once per knot. Subtract each
            // level before interpolation to keep the original rounding.
            let [first, middle, last] = self.samples(s);
            endpoint = Some(last);
            // With zero margins, landing and rearming coincide. Keep both
            // signed subtractions for exact zeros, including -0.0.
            let duplicate = self.epsilon_g == 0.
                && self.epsilon_arm == 0.
                && ![first, middle, last].into_iter().flatten().any(|g| g == 0.);
            // Only a low more than the leakage tolerance below VIL
            // releases the provisional low before the pad rises.
            let startup_low = (self.armed[1] == Arm::Startup).then_some((0, -STARTUP_VNTOL));
            for (i, level) in levels[..if duplicate { 2 } else { 4 }]
                .iter()
                .copied()
                .chain(startup_low)
            {
                let p = Quadratic::through(
                    first[i] - level,
                    middle[i] - level,
                    last[i] - level,
                    s.middle,
                );
                if !p.is_finite() {
                    return Err(error("non-finite guard"));
                }
                if self.replayed {
                    split_turn(p, &mut cuts);
                }
                for u in p.unit_roots() {
                    cuts.push(u);
                }
            }
        }
        // A pad following VDD may never cross VIH. Split the first open
        // interval at the leakage limit so the rise is dated there.
        if self.armed[1] == Arm::Startup {
            if let Threshold::Ratio { vss, .. } = self.threshold {
                let margin = |u| s.node_at(self.pad, u) - s.node_at(vss, u) - STARTUP_VNTOL;
                for u in Quadratic::through(margin(0.), margin(s.middle), margin(1.), s.middle)
                    .unit_roots()
                {
                    cuts.push(u);
                }
            }
        }
        // The supply can dip below lockout and recover within one dense
        // step, even while both pad threshold functions keep their signs.
        let supply = self.supply_surface(s);
        if let Some((p, _)) = supply {
            if !p.is_finite() {
                return Err(error("non-finite supply guard"));
            }
            if self.replayed {
                split_turn(p, &mut cuts);
            }
            for u in p.unit_roots() {
                cuts.push(u);
            }
        }
        let cuts = if cuts.used == 2 {
            &[0., 1.][..]
        } else {
            cuts.sorted_unique()
        };
        // An interior start resumes after a crossing already delivered on
        // the original mesh. The shortened step can be past the opposite
        // trip by then. Its first new sample must follow the delivered time
        // or the bridge will discard that return as a duplicate.
        let resume = if from > s.start && from < through {
            from.next_up()
        } else {
            from
        };
        let mut out = vec![];
        for w in cuts.windows(2) {
            let a = s.time_at(w[0]);
            let b = s.time_at(w[1]);
            if b <= from || a > through {
                continue;
            }
            let u = (w[0] + w[1]) * 0.5;
            if self.replayed && self.approaching_delivery(s, w[0], u) {
                continue;
            }
            self.request_sample(a.max(resume), |n| s.node_at(n, u));
            out.extend(self.flush(b.min(through)));
        }
        // Open intervals decide on which side a signal actually lies. At an
        // exact endpoint the following interval distinguishes a crossing from
        // a PWL corner that merely touches the surface.

        if let Some((p, last)) = supply.filter(|_| through >= s.end) {
            if last < 0. {
                return Ok(out);
            }
            if last == 0. && 2. * p.a + p.b > 0. {
                self.request_sample(s.end, |n| s.node_at(n, 1.));
                out.extend(self.flush(s.end));
            }
        }
        if smooth_end && through >= s.end {
            let g = endpoint.unwrap_or_else(|| self.guards(|n| s.node_at(n, 1.)));
            let slope = |i: usize| {
                let h = if matches!(self.threshold, Threshold::Nonlinear { .. }) {
                    1e-4
                } else {
                    0.5
                };
                let mid = self.guards(|n| s.node_at(n, 1. - h))[i];
                let first = self.guards(|n| s.node_at(n, 1. - 2. * h))[i];
                (3. * g[i] - 4. * mid + first) / (2. * h)
            };
            let target = if g[1] == self.epsilon_g && slope(1) > 0. && self.armed[1] == Arm::Ready {
                Some(Logic::High)
            } else if g[0] == -self.epsilon_g && slope(0) < 0. && self.armed[0] == Arm::Ready {
                Some(Logic::Low)
            } else {
                None
            };
            if let Some(target) = target {
                // Both ratio guards can approach zero from the same side
                // when the rails meet. Their slope is not a pad crossing.
                if matches!(self.threshold, Threshold::Ratio { vdd, vss, .. }
                    if voltage(&s.last, vdd) <= voltage(&s.last, vss) && g == [0.; 2])
                {
                    return Ok(out);
                }
                // This slope-qualified landing bypasses target(). Arm the
                // return edge before an assignment can move the threshold
                // back across the signal at this same instant.
                self.rearm(g);
                self.request(s.end, target);
                out.extend(self.flush(s.end));
            }
        }
        Ok(out)
    }
}
/// Crossing monitor; initial logic is sampled without emitting an edge.
pub fn cross(
    pad: Node,
    threshold: Threshold,
    part: u32,
    slot: u32,
    driver: AmsDriverHandle,
) -> SsE2l {
    SsE2l::new(pad, threshold, part, slot, driver)
}
/// As for cross(), also publish an initially asserted high guard at the epoch.
pub fn above(
    pad: Node,
    threshold: Threshold,
    part: u32,
    slot: u32,
    driver: AmsDriverHandle,
) -> SsE2l {
    let mut g = cross(pad, threshold, part, slot, driver);
    g.initial_above = true;
    g
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ratio_receiver() -> SsE2l {
        SsE2l::new(
            Node(0),
            Threshold::Ratio {
                vdd: Node(1),
                vss: Node(2),
                low: 0.25,
                high: 0.75,
            },
            0,
            0,
            AmsDriverHandle {
                net: crate::api::AmsSignalId(0),
                ordinal: 1,
            },
        )
    }

    const SIZES: [usize; 5] = [1, 63, 64, 65, 128];

    #[test]
    fn cut_storage_matches_vec_bits_across_spill_boundary() {
        for n in SIZES {
            for zero in [0.0_f64, -0.0] {
                let mut cuts = GuardCuts::new();
                let mut reference = Vec::new();
                for i in 0..n {
                    let u = match i {
                        0 => zero,
                        64 => -zero,
                        _ => (n - i) as f64 / n as f64,
                    };
                    cuts.push(u);
                    reference.push(u);
                }
                assert_eq!(cuts.spill.capacity() == 0, n <= 64);
                reference.sort_by(f64::total_cmp);
                reference.dedup();
                assert!(
                    cuts.sorted_unique()
                        .iter()
                        .map(|u| u.to_bits())
                        .eq(reference.into_iter().map(f64::to_bits)),
                    "n={n}, zero={zero}"
                );
            }
        }
    }

    #[test]
    fn guard_snapshots_detach_on_deadline_sign_change() -> Result<()> {
        for n in SIZES {
            for zero in [0.0_f64, -0.0] {
                let mut g = ratio_receiver();
                g.pending = Some((zero, Logic::High));
                let saved = SnapshotData::from(vec![g; n]);
                let mut trial = saved.clone();
                trial.try_update_memory(|g| {
                    g.request(1., Logic::High);
                    Ok(())
                })?;
                assert!(std::ptr::eq(&*trial, &*saved));
                let mut visited = 0;
                trial.try_update_memory(|g| {
                    if visited == n / 2 {
                        g.pending = Some((-zero, Logic::High));
                    }
                    visited += 1;
                    Ok(())
                })?;
                assert_eq!(visited, n);
                assert!(!std::ptr::eq(&*trial, &*saved));
                for i in 0..n {
                    let expected = if i == n / 2 { -zero } else { zero };
                    assert_eq!(trial[i].pending.unwrap().0.to_bits(), expected.to_bits());
                    assert_eq!(saved[i].pending.unwrap().0.to_bits(), zero.to_bits());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn shared_guard_replay_matches_serial_bits_on_twenty_threads() -> Result<()> {
        let mut g = ratio_receiver();
        g.threshold = Threshold::Absolute {
            low: 0.5,
            high: 0.5,
        };
        g = g.vams_event(crate::vams::EventKind::Either, 0.)?;
        g.drive_transition(crate::vams::TransitionId(0), -0.)?;
        let cases = SIZES.map(|n| {
            let mut step = DenseStep {
                start: 0.,
                end: 1.,
                middle: 0.5,
                method: crate::Method::TrBdf2,
                first: vec![-0.; n].into(),
                stage: vec![0.; n],
                last: vec![1.; n].into(),
            };
            step.stage[n - 1] = 0.375;
            let mut guard = g.clone();
            guard.pad = Node(n - 1);
            guard.initialize(&step.first);
            (SnapshotData::from(vec![guard]), step)
        });
        let replay = || -> Result<_> {
            let mut times = Vec::new();
            for (saved, step) in &cases {
                let mut trial = saved.clone();
                trial.try_update_memory(|guard| {
                    let edges = guard.observe(step)?;
                    assert_eq!(edges.len(), 1);
                    assert_eq!(edges[0].value, Logic::High);
                    times.push(edges[0].time.to_bits());
                    Ok(())
                })?;
                assert_eq!(trial[0].state(), Logic::High);
                assert!(std::ptr::eq(trial[0].actions(), saved[0].actions()));
            }
            Ok(times)
        };
        let serial = replay()?;
        std::thread::scope(|scope| -> Result<()> {
            let runs = (0..20).map(|_| scope.spawn(replay)).collect::<Vec<_>>();
            for run in runs {
                assert_eq!(run.join().unwrap()?, serial);
            }
            Ok(())
        })?;
        assert!(cases
            .iter()
            .all(|(saved, _)| saved[0].state() == Logic::Low));
        Ok(())
    }

    #[test]
    fn nonlinear_spill_preserves_all_crossings() -> Result<()> {
        let mut g = ratio_receiver();
        // Sixteen triangular cycles. Each of the four surfaces contributes
        // the same 32 grid roots, including repeats at bracket boundaries.
        g.threshold = Threshold::Nonlinear {
            measure: |v| ((16. * v(Node(0))).fract() - 0.5).abs() - 0.25,
            low: 0.,
            high: 0.,
            brackets: 64,
        };
        let step = DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            method: crate::Method::TrBdf2,
            first: vec![0.].into(),
            stage: vec![0.5],
            last: vec![1.].into(),
        };
        g.initialize(&step.first);
        let edges = g.observe(&step)?;
        assert_eq!(edges.len(), 32);
        for (i, edge) in edges.iter().enumerate() {
            assert_eq!(edge.time.to_bits(), ((2 * i + 1) as f64 / 64.).to_bits());
            assert_eq!(
                edge.value,
                if i % 2 == 0 { Logic::Low } else { Logic::High }
            );
        }
        Ok(())
    }

    #[test]
    fn collapsed_supply_starts_low_without_overriding_lockout_or_live_trips() {
        let mut g = ratio_receiver();
        for ground in [0., 1.] {
            g.initialize(&[ground, ground - 1e-9, ground]);
            assert_eq!(g.state(), Logic::Low);
            g.initialize(&[ground; 3]);
            assert_eq!(g.state(), Logic::Low);
            assert!(g.jump(0., &[ground; 3]).is_none());
            assert!(g.jump(1., &[ground, ground + 1., ground]).is_none());
            assert_eq!(
                g.jump(2., &[ground + 0.75, ground + 1., ground])
                    .unwrap()
                    .value,
                Logic::High
            );
        }
        g.min_span = 0.1;
        g.initialize(&[0.; 3]);
        assert_eq!(g.state(), Logic::X);
        g.threshold = Threshold::Absolute { low: 0., high: 0. };
        g.initialize(&[0.]);
        assert_eq!(g.state(), Logic::High);
    }

    #[test]
    fn collapsed_ratio_holds_low_through_landing_and_leakage() -> Result<()> {
        for ground in [0., 0.5] {
            for policy in [GuardPolicy::Snap, GuardPolicy::X] {
                let mut g = ratio_receiver();
                g.policy = policy;
                let sample = |pad, span| [ground + pad, ground + span, ground];
                let mut step = DenseStep {
                    start: 0.,
                    end: 1.,
                    middle: 0.5,
                    method: crate::Method::TrBdf2,
                    first: sample(0.125, 1.).into(),
                    stage: sample(0.0625, 0.5).into(),
                    last: sample(0., 0.).into(),
                };
                g.initialize(&step.first);
                assert!(g.observe(&step)?.is_empty());
                // Roundoff can settle on either side of the common rail.
                let leak = STARTUP_VNTOL / 4.;
                step.start = 1.;
                step.end = 2.;
                step.first = sample(-leak, 0.).into();
                step.stage = sample(0., 0.).into();
                step.last = sample(leak, 0.).into();
                assert!(g.observe(&step)?.is_empty());
                assert!(g.jump(2., &step.last).is_none());
                assert_eq!(g.state(), Logic::Low);
                assert_eq!(g.jump(3., &sample(1., 1.)).unwrap().value, Logic::High);
            }
        }
        Ok(())
    }

    #[test]
    fn collapsed_ratio_does_not_mask_live_thresholds_or_pad_overdrive() {
        let mut g = ratio_receiver();
        for (pad, supply) in [
            (STARTUP_VNTOL / 2., STARTUP_VNTOL / 2.),
            (2. * STARTUP_VNTOL, 0.),
        ] {
            g.initialize(&[0., 1., 0.]);
            assert_eq!(g.jump(1., &[pad, supply, 0.]).unwrap().value, Logic::High);
        }
    }

    #[test]
    fn leakage_at_collapsed_rails_needs_a_real_rising_edge() -> Result<()> {
        for ground in [0., 1.] {
            let mut g = ratio_receiver();
            let pad = ground + 1e-7;
            let ramp = DenseStep {
                start: 0.,
                end: 1e-9,
                middle: 0.5,
                method: crate::Method::TrBdf2,
                first: vec![pad, ground, ground].into(),
                stage: vec![pad, ground + 0.5, ground],
                last: vec![pad, ground + 1., ground].into(),
            };
            g.initialize(&ramp.first);
            assert_eq!(g.state(), Logic::Low);
            assert!(g.jump(0., &ramp.first).is_none());
            assert!(g.observe(&ramp)?.is_empty());
            let high = [ground + 1., ground + 1., ground];
            assert_eq!(g.jump(2e-9, &high).unwrap().value, Logic::High);

            // A simultaneous pad and rail step need not cross below VIH first.
            g.initialize(&ramp.first);
            assert_eq!(g.jump(1e-9, &high).unwrap().value, Logic::High);
            g.initialize(&[pad, pad, ground]);
            assert_eq!(g.state(), Logic::High);
        }
        Ok(())
    }

    #[test]
    fn x_policy_waits_until_the_pad_leaves_the_startup_tolerance() {
        let mut g = ratio_receiver();
        g.policy = GuardPolicy::X;
        g.initialize(&[1e-7, 0., 0.]);
        assert!(g.jump(1e-9, &[1e-7, 2e-7, 0.]).is_none());
        assert_eq!(g.state(), Logic::Low);
        assert_eq!(g.jump(2e-9, &[2e-6, 4e-6, 0.]).unwrap().value, Logic::X);
    }

    #[test]
    fn pad_following_the_supply_ramp_rises_once_despite_initial_leakage() -> Result<()> {
        let mut g = ratio_receiver();
        let ramp = DenseStep {
            start: 0.,
            end: 1e-9,
            middle: 0.5,
            method: crate::Method::TrBdf2,
            first: vec![1e-7, 0., 0.].into(),
            stage: vec![0.5 + 1e-7, 0.5, 0.],
            last: vec![1. + 1e-7, 1., 0.].into(),
        };
        g.initialize(&ramp.first);
        assert_eq!(g.state(), Logic::Low);
        let edges = g.observe(&ramp)?;
        assert_eq!(edges.len(), 1);
        assert_eq!(edges[0].value, Logic::High);
        assert_eq!(g.state(), Logic::High);
        Ok(())
    }

    #[test]
    fn replayed_x_receiver_survives_a_checkpoint_and_reports_a_real_return() -> Result<()> {
        let mut g = ratio_receiver();
        g.policy = GuardPolicy::X;
        g.initialize(&[0.76, 1., 0.]);
        let delivered = g.memory();
        g.jump(0., &[0.74, 1., 0.]);
        g.restore_delivery(delivered);
        let mut bytes = crate::disk_io::Encoder(Vec::new());
        g.memory().encode(&mut bytes);
        g.restore(GuardMemory::decode(&mut crate::disk_io::Decoder(&bytes.0))?);
        let ramp = |start, a, b| DenseStep {
            start,
            end: start + 1.,
            middle: 0.5,
            method: crate::Method::TrBdf2,
            first: [a, 1., 0.].into(),
            stage: vec![(a + b) * 0.5, 1., 0.],
            last: [b, 1., 0.].into(),
        };
        assert!(g.observe(&ramp(0., 0.74, 0.745))?.is_empty());
        assert!(g.observe(&ramp(1., 0.745, 0.76))?.is_empty());
        let edges = g.observe(&ramp(2., 0.76, 0.74))?;
        assert_eq!(edges.len(), 1);
        assert_eq!((edges[0].value, edges[0].time), (Logic::X, 2.5));
        Ok(())
    }

    #[test]
    fn replayed_x_receiver_reconciles_at_a_turn_below_the_threshold() -> Result<()> {
        let mut g = ratio_receiver();
        g.policy = GuardPolicy::X;
        g.initialize(&[0.76, 1., 0.]);
        let delivered = g.memory();
        g.jump(0., &[0.74, 1., 0.]);
        g.restore_delivery(delivered);
        let turn = DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            method: crate::Method::TrBdf2,
            first: [0.74, 1., 0.].into(),
            stage: vec![0.745, 1., 0.],
            last: [0.74, 1., 0.].into(),
        };
        let edges = g.observe(&turn)?;
        assert_eq!(edges.len(), 1);
        assert_eq!((edges[0].value, edges[0].time), (Logic::X, 0.5));
        Ok(())
    }

    #[test]
    fn startup_guard_survives_a_snapshot_and_releases_on_a_jump() -> Result<()> {
        let mut g = ratio_receiver();
        g.epsilon_arm = 0.1;
        g.initialize(&[1e-7, 0., 0.]);
        let mut bytes = crate::disk_io::Encoder(Vec::new());
        g.memory().encode(&mut bytes);
        g.restore(GuardMemory::decode(&mut crate::disk_io::Decoder(&bytes.0))?);
        let at_limit = [STARTUP_VNTOL, STARTUP_VNTOL, 0.];
        assert!(g.jump(1e-9, &at_limit).is_none());
        let above = STARTUP_VNTOL.next_up();
        assert_eq!(
            g.jump(2e-9, &[above, above, 0.]).unwrap().value,
            Logic::High
        );
        Ok(())
    }

    #[test]
    fn startup_rise_does_not_require_a_rearm_excursion() -> Result<()> {
        for leakage in [-1e-7, 0., 1e-7, STARTUP_VNTOL] {
            let mut g = ratio_receiver();
            g.epsilon_arm = 0.6875;
            let ramp = DenseStep {
                start: 0.,
                end: 1e-9,
                middle: 0.5,
                method: crate::Method::TrBdf2,
                first: vec![leakage, 0., 0.].into(),
                stage: vec![0.5 + leakage, 0.5, 0.],
                last: vec![1. + leakage, 1., 0.].into(),
            };
            g.initialize(&ramp.first);
            assert_eq!(g.state(), Logic::Low);
            assert!(g.jump(0., &ramp.first).is_none());
            let edges = g.observe(&ramp)?;
            assert_eq!(edges.len(), 1);
            assert_eq!(edges[0].value, Logic::High);
            assert!((edges[0].time - (STARTUP_VNTOL - leakage) * ramp.end).abs() < 1e-24);

            // Subsequent rises still require the full rearm margin.
            assert!(g.jump(ramp.end, &ramp.last).is_none());
            assert_eq!(g.jump(2e-9, &[0.2, 1., 0.]).unwrap().value, Logic::Low);
            assert!(g.jump(3e-9, &ramp.last).is_none());
            assert!(g.jump(4e-9, &[0., 1., 0.]).is_none());
            assert_eq!(g.jump(5e-9, &ramp.last).unwrap().value, Logic::High);
        }
        Ok(())
    }

    #[test]
    fn negative_leakage_does_not_arm_a_rise_on_collapsed_rails() {
        let mut g = ratio_receiver();
        for leakage in [-STARTUP_VNTOL, -1e-7, -1e-19] {
            let low = [leakage, 0., 0.];
            g.initialize(&low);
            assert!(g.jump(1e-9, &low).is_none());
            assert!(g.jump(2e-9, &[1e-7, 0., 0.]).is_none());
            assert_eq!(g.jump(3e-9, &[1., 1., 0.]).unwrap().value, Logic::High);
        }
    }

    #[test]
    fn snap_holds_pending_edges_in_band_and_filters_true_reversals() {
        for (start, trip, expected) in [(0., 1., Logic::High), (1., 0., Logic::Low)] {
            let mut g = ratio_receiver();
            g.tx = 5.;
            g.initialize(&[start, 1., 0.]);
            let sample = |pad| [pad, 1., 0.];
            assert!(g.jump(1., &sample(trip)).is_none());
            assert!(g.jump(2., &sample(0.5)).is_none());
            assert!(g.jump(3., &sample(start)).is_none());
            assert!(g.flush(6.).is_none());

            // Recovery in the band clears a transient non-finite sample.
            assert!(g.jump(7., &sample(f64::NAN)).is_none());
            assert!(g.jump(8., &sample(0.5)).is_none());
            assert!(!g.waiting());

            assert!(g.jump(10., &sample(trip)).is_none());
            assert!(g.jump(11., &sample(0.5)).is_none());
            assert!(g.jump(14., &sample(0.5)).is_none());
            let edge = g.jump(15., &sample(0.5)).unwrap();
            assert_eq!((edge.time, edge.value), (15., expected));
            assert!(g.jump(16., &sample(start)).is_none());
            g.initialize(&sample(0.5));
            assert_eq!(g.state(), Logic::X);
            assert!(!g.waiting());
        }
    }

    #[test]
    fn coincident_thresholds_keep_the_original_pending_trip() {
        for (start, trip, expected) in [(0., 1., Logic::High), (1., 0., Logic::Low)] {
            let ratio = ratio_receiver();
            let mut absolute = ratio.clone();
            absolute.threshold = Threshold::Absolute {
                low: 0.5,
                high: 0.5,
            };
            for (mut g, tie) in [(absolute, [0.5, 1., 0.]), (ratio, [0.; 3])] {
                g.tx = 5.;
                g.initialize(&[start, 1., 0.]);
                assert!(g.jump(1., &[trip, 1., 0.]).is_none());
                assert!(g.jump(2., &tie).is_none());
                let edge = g.jump(6., &tie).unwrap();
                assert_eq!((edge.time, edge.value), (6., expected));
            }
        }
    }

    #[test]
    fn vams_initializes_at_its_single_threshold_without_an_edge() -> Result<()> {
        let mut g = ratio_receiver();
        g.threshold = Threshold::Absolute {
            low: 0.4,
            high: 0.6,
        };
        assert!(g
            .clone()
            .vams_event(crate::vams::EventKind::Above, 0.)
            .is_err());
        g.threshold = Threshold::Absolute {
            low: 0.5,
            high: 0.5,
        };
        let mut g = g.vams_event(crate::vams::EventKind::Above, 0.)?;
        g.initialize(&[0.5]);
        assert_eq!(g.state(), Logic::X);
        assert!(g.initial_event().is_none());
        Ok(())
    }

    #[test]
    fn midband_x_dwell_supersedes_a_delayed_trip() {
        let mut g = ratio_receiver();
        g.tx = 5.;
        g.tx_x = 2.;
        g.policy = GuardPolicy::X;
        g.initialize(&[0., 1., 0.]);
        assert!(g.jump(1., &[1., 1., 0.]).is_none());
        assert!(g.jump(2., &[0.5, 1., 0.]).is_none());
        assert_eq!(g.flush(4.).unwrap().value, Logic::X);
        assert!(g.flush(6.).is_none());
    }

    #[test]
    fn shortened_step_can_return_after_an_already_delivered_trip() -> Result<()> {
        let mut g = ratio_receiver();
        let mut step = DenseStep {
            start: 0.,
            end: 2.,
            middle: 0.5,
            method: crate::Method::TrBdf2,
            first: vec![0., 1., 0.].into(),
            stage: vec![0.75, 1., 0.],
            last: vec![1.5, 1., 0.].into(),
        };
        g.initialize(&step.first);
        let delivered = g.observe_range(&step, 0., 1., true)?;
        assert_eq!(delivered.len(), 1);
        assert_eq!((delivered[0].time, g.state()), (1., Logic::High));
        step.end = 1.5;
        step.stage[0] = 0.1;
        step.last = vec![0.2, 1., 0.].into();
        let replay = g.observe_range(&step, delivered[0].time, step.end, true)?;
        assert_eq!(replay.len(), 1);
        assert_eq!(replay[0].time, delivered[0].time.next_up());
        assert_eq!(replay[0].value, Logic::Low);
        Ok(())
    }

    #[test]
    fn snap_guard_requires_rearming_before_each_return_crossing() {
        let mut guard = ratio_receiver();
        guard.epsilon_g = 0.125;
        guard.epsilon_arm = 0.6875;
        guard.initialize(&[0., 1., 0.]);
        // Trip at 1/8 and 7/8. Rearming the opposite edge requires
        // a wider excursion to 1/16 or 15/16 respectively.
        let mut sample = |time: f64, pad, expected: Option<Logic>| {
            let edge = guard.jump(time, &[pad, 1., 0.]);
            assert_eq!(
                edge.map(|e| (e.time.to_bits(), e.value)),
                expected.map(|level| (time.to_bits(), level)),
                "pad={pad} at {time}"
            );
        };
        sample(0., 0.875_f64.next_down(), None);
        sample(1., 0.875, Some(Logic::High));
        sample(2., 0.9375_f64.next_down(), None);
        sample(3., 0.125, None);
        sample(4., 0.9375, None);
        sample(5., 0.125_f64.next_up(), None);
        sample(6., 0.125, Some(Logic::Low));
        sample(7., 0.0625 + f64::EPSILON, None);
        sample(8., 0.875, None);
        sample(9., 0.0625, None);
        sample(10., 0.875, Some(Logic::High));
    }

    #[test]
    fn zero_delay_jump_preserves_signed_zero_timestamp() {
        let mut guard = ratio_receiver();
        guard.initialize(&[0., 1., 0.]);
        guard.tx = -0.;
        let edge = guard.jump(-0., &[1., 1., 0.]).unwrap();
        assert_eq!(edge.time.to_bits(), (-0.0_f64).to_bits());
        assert_eq!(edge.value, Logic::High);
    }

    #[test]
    fn dwell_completes_at_a_rounded_interval_endpoint() {
        for target in [Logic::High, Logic::X] {
            let mut g = ratio_receiver();
            g.initialize(&[0., 1., 0.]);
            g.tx = if target == Logic::High { 2e-12 } else { 1e-12 };
            g.tx_x = 2e-12;
            g.request(3e-12, target);
            assert!(g.flush(4.999999e-12).is_none());
            let edge = g.flush(5e-12).unwrap();
            assert_eq!((edge.time, edge.value), (5e-12, target));
            assert!(g.flush(6e-12).is_none());
        }
    }

    #[test]
    fn uvlo_finds_interior_dip_and_rearms_after_power_returns() -> Result<()> {
        let mut g = ratio_receiver();
        g.min_span = 0.25;
        g.tx = 0.125;
        // VDD−VSS = (2u−1)^2. The pad stays above VIH the entire step.
        let step = DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            method: crate::Method::TrBdf2,
            first: vec![2.5, 2., 1.].into(),
            stage: vec![2.5, 1., 1.],
            last: vec![2.5, 2., 1.].into(),
        };
        g.initialize(&step.first);
        let edges = g.observe(&step)?;
        assert_eq!(
            edges.iter().map(|e| (e.time, e.value)).collect::<Vec<_>>(),
            [(0.25, Logic::X), (0.875, Logic::High)]
        );
        assert_eq!(g.state(), Logic::High);
        Ok(())
    }

    #[test]
    fn uvlo_preempts_pending_x_on_jump_and_accepts_exact_minimum_span() {
        let mut g = ratio_receiver();
        g.min_span = 0.25;
        g.tx_x = 1.;
        g.policy = GuardPolicy::X;
        g.initialize(&[2., 2., 2.]);
        assert_eq!(g.state(), Logic::X);
        let mut edges = Vec::new();
        edges.extend(g.jump(0., &[2., 2., 1.75]));
        assert_eq!(g.state(), Logic::High);
        edges.extend(g.jump(1., &[1.5, 2., 1.]));
        assert!(g.waiting());
        edges.extend(g.jump(1.25, &[2., 2., 2.]));
        assert_eq!(g.state(), Logic::X);
        assert!(!g.waiting());
        edges.extend(g.jump(1.5, &[2., 2., 1.75]));
        assert_eq!(
            edges.iter().map(|e| (e.time, e.value)).collect::<Vec<_>>(),
            [(0., Logic::High), (1.25, Logic::X), (1.5, Logic::High)]
        );
    }

    #[test]
    fn optional_guard_parameters_preserve_legacy_definition_hash() -> Result<()> {
        let hash = |g: &SsE2l| -> Result<_> {
            let mut layout = crate::fingerprint::Digest::new();
            let mut params = crate::fingerprint::Digest::new();
            g.hash_definition(&mut layout, &mut params)?;
            Ok((layout.0, params.0))
        };
        let mut g = ratio_receiver();
        let legacy = (0x06d6_d91f_2fcc_e742, 0x9ff2_df1d_fd7d_076f);
        assert_eq!(hash(&g)?, legacy);
        g.min_span = -0.;
        assert_eq!(hash(&g)?, legacy);
        g.min_span = 0.25;
        let uvlo = hash(&g)?;
        assert_ne!(uvlo.1, legacy.1);
        g.min_span = 0.;
        g.tx_x = 0.25;
        let dwell = hash(&g)?;
        assert_ne!(dwell.1, legacy.1);
        assert_ne!(dwell.1, uvlo.1);
        Ok(())
    }
    #[test]
    fn quadratic_stable_near_zero_and_double_root() {
        let p = Quadratic {
            a: 1.,
            b: -0.5,
            c: 1e-30,
        };
        let r = p.roots();
        assert_eq!(r.len(), 2);
        assert!((r[0] - 2e-30).abs() < 1e-45);
        assert_eq!(r[1], 0.5);
        assert_eq!(
            Quadratic {
                a: 1.,
                b: -1.,
                c: 0.25
            }
            .roots(),
            vec![0.5]
        );
        assert!(Quadratic {
            a: 1.,
            b: 0.,
            c: 1.
        }
        .roots()
        .is_empty());
    }
    #[test]
    fn nonlinear_grid_root_does_not_hide_the_return_crossing() -> Result<()> {
        let mut g = ratio_receiver();
        g.threshold = Threshold::Nonlinear {
            measure: |v| (v(Node(0)) - 0.5) * (0.515625 - v(Node(0))),
            low: 0.,
            high: 0.,
            brackets: 16,
        };
        // Reverse the ramp to put the grid root at the other end of the bracket.
        for (first, last, rise, fall) in [(0., 1., 0.5, 0.515625), (1., 0., 0.484375, 0.5)] {
            let step = DenseStep {
                start: 0.,
                end: 1.,
                middle: 0.5,
                method: crate::Method::TrBdf2,
                first: vec![first].into(),
                stage: vec![0.5],
                last: vec![last].into(),
            };
            g.initialize(&step.first);
            let edges = g.observe(&step)?;
            assert_eq!(edges.len(), 2);
            for (edge, (time, value)) in edges.iter().zip([(rise, Logic::High), (fall, Logic::Low)])
            {
                assert_eq!(edge.value, value);
                assert!((edge.time - time).abs() <= 4. * f64::EPSILON);
            }
        }
        Ok(())
    }

    #[test]
    fn brent_progresses_on_flat_roots_and_adjacent_floats() -> Result<()> {
        let root = brent(0., 1., 1e-15, |x| (x - 0.3).powi(9))?;
        assert!((root - 0.3).abs() <= 1e-15);
        let tiny = brent(0., 1., 1e-92, |x| x.powi(3) - 1e-240)?;
        assert!((tiny - 1e-80).abs() <= 1e-92);
        let a = 1.0_f64;
        let b = a.next_up();
        assert_eq!(brent(a, b, 1e-30, |x| if x == a { -2. } else { 1. })?, b);
        assert!(brent(0., 1., 1e-9, |x| (1. + x) * 1e-300).is_err());
        Ok(())
    }

    #[test]
    fn brent_handles_endpoints_bad_brackets_and_flat_derivatives() {
        let f = |x: f64| (x - 0.3125).powi(3);
        assert!((brent(0., 1., 1e-13, f).unwrap() - 0.3125).abs() < 1e-13);
        assert_eq!(brent(0.3125, 1., 1e-13, f).unwrap(), 0.3125);
        assert!(brent(0.5, 1., 1e-13, f).is_err())
    }
}
