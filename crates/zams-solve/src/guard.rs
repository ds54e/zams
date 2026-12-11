use crate::{api::AmsDriverHandle, error, voltage, DenseStep, Logic, Node, Result};

/// Coefficients of g(u) on the normalized interval 0 <= u <= 1.
#[derive(Copy, Clone, Debug)]
pub struct Quadratic {
    pub a: f64,
    pub b: f64,
    pub c: f64,
}
impl Quadratic {
    pub fn through(y0: f64, ym: f64, y1: f64, m: f64) -> Self {
        let a = ((ym - y0) - m * (y1 - y0)) / (m * (m - 1.));
        Self {
            a,
            b: y1 - y0 - a,
            c: y0,
        }
    }
    pub fn at(self, u: f64) -> f64 {
        (self.a * u + self.b) * u + self.c
    }
    // A stationary contact need not publish a crossing in the forward run.
    pub(crate) fn grazing(self, resolution: f64) -> bool {
        let vertex = -self.b / (2. * self.a);
        ((0. ..=1.).contains(&vertex) && self.at(vertex).abs() <= resolution)
            || (self.a == 0. && self.b == 0. && self.c.abs() <= resolution)
    }
    pub fn roots(self) -> Vec<f64> {
        let Self { a, b, c } = self;
        let mut r = vec![];
        if a.abs() <= f64::EPSILON * b.abs() {
            if b != 0. {
                r.push(-c / b)
            }
        } else {
            let d = b.mul_add(b, -4. * a * c);
            if d >= 0. {
                let q = -0.5 * (b + d.sqrt().copysign(b));
                if q == 0. {
                    r.push(-b / (2. * a))
                } else {
                    r.extend([q / a, c / q])
                }
            }
        }
        r.retain(|u| (0. ..=1.).contains(u));
        r.sort_by(f64::total_cmp);
        r.dedup();
        r
    }
}
/// Safeguarded inverse quadratic interpolation with bisection (Brent-Dekker).
pub fn brent(mut a: f64, mut b: f64, tol: f64, f: impl Fn(f64) -> f64) -> Result<f64> {
    let (mut fa, mut fb) = (f(a), f(b));
    if !(tol > 0. && fa.is_finite() && fb.is_finite()) || fa * fb > 0. {
        return Err(error("invalid root bracket"));
    }
    if fa == 0. {
        return Ok(a);
    }
    if fb == 0. {
        return Ok(b);
    }
    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb)
    }
    let (mut c, mut fc, mut d, mut bisect) = (a, fa, a, true);
    for _ in 0..150 {
        if (b - a).abs() <= tol || fb == 0. {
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
        bisect = !s.is_finite()
            || s < bound.min(b)
            || s > bound.max(b)
            || (s - b).abs() >= span / 2.
            || span < tol;
        if bisect {
            s = a + (b - a) * 0.5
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
    }
    Err(error("root iteration limit"))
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
#[derive(Clone, Debug)]
pub struct SsE2l {
    pub pad: Node,
    pub threshold: Threshold,
    pub tx: f64,
    pub policy: GuardPolicy,
    pub invasive: bool,
    pub epsilon_g: f64,
    pub epsilon_arm: f64,
    pub part: u32,
    pub slot: u32,
    pub driver: AmsDriverHandle,
    state: Logic,
    armed: [bool; 2],
    initial_above: bool,
    vams: Option<(crate::vams::EventKind, f64)>,
    actions: Vec<crate::vams::Assignment>,
    pending: Option<(f64, Logic)>,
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
    armed: [bool; 2],
    pending: Option<(f64, Logic)>,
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
        params.words(&[
            self.policy as u64,
            self.invasive as u64,
            self.initial_above as u64,
        ]);
        params.word(self.vams.is_some() as u64);
        if let Some((kind, tol)) = self.vams {
            params.words(&[kind as u64, tol.to_bits()]);
        }
        layout.word(self.actions.len() as u64);
        for action in &self.actions {
            layout.word(action.id.0 as u64);
            params.word(action.target.to_bits());
        }
        Ok(())
    }
    pub(crate) fn memory(&self) -> GuardMemory {
        GuardMemory {
            state: self.state,
            armed: self.armed,
            pending: self.pending,
        }
    }
    pub(crate) fn restore(&mut self, memory: GuardMemory) {
        self.state = memory.state;
        self.armed = memory.armed;
        self.pending = memory.pending;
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
            policy: GuardPolicy::Snap,
            invasive: false,
            epsilon_g: 0.,
            epsilon_arm: 0.,
            state: Logic::X,
            armed: [true; 2],
            initial_above: false,
            vams: None,
            actions: vec![],
            pending: None,
        }
    }
    /// Interpret a single voltage threshold as a directional Verilog-AMS event.
    /// The time tolerance is in seconds. A zero requests machine precision.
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
        if self.vams.is_none() || !target.is_finite() {
            return Err(error("invalid VAMS event assignment"));
        }
        self.actions
            .push(crate::vams::Assignment { id, target, source });
        self.invasive = true;
        Ok(())
    }
    pub(crate) fn actions(&self) -> &[crate::vams::Assignment] {
        &self.actions
    }
    fn publishes(&self, level: Logic) -> bool {
        self.vams.is_none_or(|(kind, _)| kind.accepts(level))
    }
    pub fn state(&self) -> Logic {
        self.state
    }
    fn guards(&self, v: impl Fn(Node) -> f64) -> [f64; 2] {
        let p = match self.threshold {
            Threshold::Nonlinear { measure, .. } => measure(&v),
            Threshold::Differential { reference, .. } => v(self.pad) - v(reference),
            Threshold::Periodic { period, offset } => {
                let phase = (v(self.pad) / period - offset).rem_euclid(1.);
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
                let span = v(vdd) - s;
                (s + low * span, s + high * span)
            }
        };
        [p - l, p - h]
    }
    pub(crate) fn grazing(&self, s: &DenseStep, resolution: f64) -> bool {
        if matches!(
            self.threshold,
            Threshold::Nonlinear { .. } | Threshold::Periodic { .. }
        ) {
            return false;
        }
        let g = |u| self.guards(|node| s.node_at(node, u));
        let (first, middle, last) = (g(0.), g(s.middle), g(1.));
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
        first
            .into_iter()
            .zip(last)
            .all(|(a, b)| (a > margin && b > margin) || (a < -margin && b < -margin))
    }
    fn target(&mut self, g: [f64; 2]) -> Logic {
        if g[0] >= self.epsilon_arm {
            self.armed[0] = true
        }
        if g[1] <= -self.epsilon_arm {
            self.armed[1] = true
        }
        if g[0] == 0. && g[1] == 0. && (self.state != Logic::X || self.vams.is_some()) {
            return self.state;
        }
        if g[1] >= self.epsilon_g {
            if self.armed[1] {
                Logic::High
            } else {
                self.state
            }
        } else if g[0] <= -self.epsilon_g {
            if self.armed[0] {
                Logic::Low
            } else {
                self.state
            }
        } else if self.policy == GuardPolicy::X {
            Logic::X
        } else {
            self.state
        }
    }
    pub fn initialize(&mut self, x: &[f64]) {
        self.armed = [true; 2];
        self.state = Logic::X;
        let g = self.guards(|n| voltage(x, n));
        self.state = if self.vams.is_some() && g[1] == 0. {
            Logic::X
        } else {
            self.target(g)
        };
        self.restore_level(self.state);
    }
    pub(crate) fn waiting(&self) -> bool {
        self.pending.is_some()
    }
    fn restore_level(&mut self, v: Logic) {
        self.state = v;
        self.pending = None;
        if v == Logic::Low {
            self.armed[0] = false
        }
        if v == Logic::High {
            self.armed[1] = false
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
    pub(crate) fn initial_event(&self) -> Option<Crossing> {
        (self.initial_above && self.state == Logic::High).then(|| self.publication(0.))
    }
    fn emit(&mut self, t: f64, value: Logic) -> Crossing {
        self.restore_level(value);
        self.publication(t)
    }
    fn request(&mut self, t: f64, target: Logic) {
        if target == self.state {
            self.pending = None
        } else if !self.pending.is_some_and(|(_, v)| v == target) {
            self.pending = Some((t + self.tx, target))
        }
    }
    fn flush(&mut self, t: f64, out: &mut Vec<Crossing>) {
        if let Some((due, v)) = self.pending {
            if due <= t {
                let previous = self.state;
                let e = self.emit(due, v);
                if self.publishes(v)
                    && !(self.vams.is_some() && previous == Logic::X && !self.initial_above)
                {
                    out.push(e);
                }
            }
        }
    }
    pub(crate) fn jump(&mut self, t: f64, x: &[f64], out: &mut Vec<Crossing>) {
        let target = self.target(self.guards(|n| voltage(x, n)));
        self.request(t, target);
        self.flush(t, out)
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
            let phase = |u| s.node_at(self.pad, u);
            let p = Quadratic::through(phase(0.), phase(s.middle), phase(1.), s.middle);
            let vertex = -p.b / (2. * p.a);
            let mut lo = phase(0.).min(phase(1.));
            let mut hi = phase(0.).max(phase(1.));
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
                .roots()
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
                self.flush(t, &mut out);
                self.request(t, target);
            }
            self.flush(through, &mut out);
            return Ok(out);
        }
        let mut cuts = vec![0., 1.];
        // Split at landing and re-arming surfaces independently. An excursion
        // shorter than the re-arm margin cannot publish repeated crossings.
        let levels = [
            (0, -self.epsilon_g),
            (1, self.epsilon_g),
            (0, self.epsilon_arm),
            (1, -self.epsilon_arm),
        ];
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
                    let mut split = None;
                    if fa.signum() == fb.signum() {
                        let p = Quadratic::through(fa, f((a + b) * 0.5), fb, 0.5);
                        let u = -p.b / (2. * p.a);
                        if (0. ..1.).contains(&u) {
                            split = Some(a + (b - a) * u);
                        }
                    }
                    let mut left = a;
                    let mut fleft = fa;
                    for right in split.into_iter().chain(std::iter::once(b)) {
                        let fright = if right == b { fb } else { f(right) };
                        if fleft == 0. {
                            cuts.push(left);
                        }
                        if fright == 0. || fleft.signum() != fright.signum() {
                            cuts.push(brent(left, right, 4. * f64::EPSILON, f)?);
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
            if ![p.a, p.b, p.c].iter().all(|v| v.is_finite()) {
                return Err(error("non-finite VAMS guard"));
            }
            // A request for a coarse time tolerance must still distinguish
            // nearby roots and preserve the sign of the open intervals.
            crate::vams::cuts(
                p,
                (ttol / (s.end - s.start)).min(4. * f64::EPSILON),
                &mut cuts,
            );
        } else {
            for (i, level) in levels {
                let g = |u| self.guards(|n| s.node_at(n, u))[i] - level;
                cuts.extend(Quadratic::through(g(0.), g(s.middle), g(1.), s.middle).roots());
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut out = vec![];
        for w in cuts.windows(2) {
            let a = s.time_at(w[0]);
            let b = s.time_at(w[1]);
            if b <= from || a > through {
                continue;
            }
            let u = (w[0] + w[1]) * 0.5;
            let target = self.target(self.guards(|n| s.node_at(n, u)));
            self.request(a.max(from), target);
            self.flush(b.min(through), &mut out);
        }
        // Open intervals decide on which side a signal actually lies. At an
        // exact endpoint the following interval distinguishes a crossing from
        // a PWL corner that merely touches the surface.

        if smooth_end && through >= s.end {
            let g = self.guards(|n| s.node_at(n, 1.));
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
            let target = if g[1] == self.epsilon_g && slope(1) > 0. && self.armed[1] {
                Some(Logic::High)
            } else if g[0] == -self.epsilon_g && slope(0) < 0. && self.armed[0] {
                Some(Logic::Low)
            } else {
                None
            };
            if let Some(target) = target {
                self.request(s.end, target);
                self.flush(s.end, &mut out);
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
    fn brent_handles_endpoints_bad_brackets_and_flat_derivatives() {
        let f = |x: f64| (x - 0.3125).powi(3);
        assert!((brent(0., 1., 1e-13, f).unwrap() - 0.3125).abs() < 1e-13);
        assert_eq!(brent(0.3125, 1., 1e-13, f).unwrap(), 0.3125);
        assert!(brent(0.5, 1., 1e-13, f).is_err())
    }
}
