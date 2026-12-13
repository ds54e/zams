use crate::{
    api::{AmsDriverHandle, AmsValue, Coupling},
    circuit::{voltage, Node},
    error, Result,
};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Logic {
    Low,
    High,
    X,
    Z,
}
impl Logic {
    pub(crate) fn from_tag(tag: u64) -> Result<Self> {
        [Self::Low, Self::High, Self::X, Self::Z]
            .get(usize::try_from(tag).map_err(|_| crate::disk_io::invalid())?)
            .copied()
            .ok_or_else(crate::disk_io::invalid)
    }

    pub fn from_value(v: &AmsValue) -> Result<Self> {
        if !matches!(v, AmsValue::Logic { width: 1, .. }) {
            return Err(error("expected one digital bit"));
        }
        Self::from_bit(v, 0)
    }
    pub(crate) fn from_bit(v: &AmsValue, bit: u32) -> Result<Self> {
        let AmsValue::Logic { width, val, xz } = v else {
            return Err(error("expected digital input"));
        };
        let words = width.div_ceil(64) as usize;
        if bit >= *width || val.len() < words || xz.len() < words {
            return Err(error("invalid packed digital input"));
        }
        let word = (bit / 64) as usize;
        let mask = 1 << (bit % 64);
        Ok(match (val[word] & mask != 0, xz[word] & mask != 0) {
            (false, false) => Self::Low,
            (true, false) => Self::High,
            (false, true) => Self::X,
            (true, true) => Self::Z,
        })
    }
    pub fn value(self) -> AmsValue {
        match self {
            Self::Low => AmsValue::scalar_0(),
            Self::High => AmsValue::scalar_1(),
            Self::X => AmsValue::scalar_x(),
            Self::Z => AmsValue::scalar_z(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct SsL2e {
    pub vdd: Node,
    pub pad: Node,
    pub vss: Node,
    pub coupling: Coupling,
    pub resistance: f64,
    pub rz: f64,
    pub transition: f64,
    /// Rising and falling pad ramp durations in seconds. Each defaults to `transition`.
    pub trise: Option<f64>,
    pub tfall: Option<f64>,
    pub supply_tol: f64,
    pub partition: u32,
    pub domain: u32,
    driven: bool,
    start: f64,
    from: [f64; 2],
    to: [f64; 2],
}
impl SsL2e {
    pub(crate) fn encode_ramp(&self, w: &mut crate::disk_io::Encoder) {
        w.flag(self.driven);
        for value in [
            self.start,
            self.from[0],
            self.from[1],
            self.to[0],
            self.to[1],
        ] {
            w.float(value);
        }
    }
    pub(crate) fn decode_ramp(&mut self, r: &mut crate::disk_io::Decoder) -> Result<()> {
        self.driven = r.flag()?;
        self.start = r.finite()?;
        self.from = [r.nonnegative()?, r.nonnegative()?];
        self.to = [r.nonnegative()?, r.nonnegative()?];
        // A logic pin can be pre-driven from its undriven state so both
        // legs have settled at t=0. Keep its original breakpoints on replay.
        if self.start < 0.
            && !(self.driven
                && self.from == [0., 1. / self.rz]
                && self.start + self.ramp_duration() <= 0.)
        {
            return Err(crate::disk_io::invalid());
        }
        Ok(())
    }

    pub fn new(vdd: Node, pad: Node, vss: Node, resistance: f64, coupling: Coupling) -> Self {
        Self {
            vdd,
            pad,
            vss,
            coupling,
            resistance,
            rz: 1e12,
            transition: 0.,
            trise: None,
            tfall: None,
            supply_tol: 0.01,
            partition: 0,
            domain: 0,
            driven: false,
            start: 0.,
            from: [0.; 2],
            to: [0.; 2],
        }
    }
    /// Strength 6 is the nominal (strong) resistance. High-Z strength is open.
    pub fn drive(&mut self, t: f64, logic: Logic, s0: u8, s1: u8) {
        self.from = self.conductances(t);
        self.start = t;
        self.driven = true;
        self.to = self.target(logic, s0, s1);
    }
    pub(crate) fn changes_target(&self, logic: Logic, s0: u8, s1: u8) -> bool {
        let previous = if self.driven {
            self.to
        } else {
            [0., 1. / self.rz]
        };
        previous != self.target(logic, s0, s1)
    }
    fn target(&self, logic: Logic, s0: u8, s1: u8) -> [f64; 2] {
        match logic {
            Logic::High => [f64::from(s1) / (6. * self.resistance), 0.],
            Logic::Low => [0., f64::from(s0) / (6. * self.resistance)],
            Logic::X | Logic::Z => [0., 1. / self.rz],
        }
    }
    pub(crate) fn ramp_duration(&self) -> f64 {
        // Strength-only changes and release to high impedance can move just
        // one leg. A stronger pull-up or weaker pull-down raises the pad.
        if self.to[0] > self.from[0] {
            self.trise
        } else if self.to[0] < self.from[0] || self.to[1] > self.from[1] {
            self.tfall
        } else if self.to[1] < self.from[1] {
            self.trise
        } else {
            None
        }
        .unwrap_or(self.transition)
    }
    pub fn conductances(&self, t: f64) -> [f64; 2] {
        if !self.driven {
            return [0., 1. / self.rz];
        }
        let duration = self.ramp_duration();
        if duration <= 0. || t >= self.start + duration {
            return self.to;
        }
        let u = ((t - self.start) / duration).clamp(0., 1.);
        std::array::from_fn(|i| self.from[i] + u * (self.to[i] - self.from[i]))
    }
    pub(crate) fn slopes(&self, t: f64) -> [f64; 2] {
        let duration = self.ramp_duration();
        if t >= self.start && t < self.start + duration {
            std::array::from_fn(|i| (self.to[i] - self.from[i]) / duration)
        } else {
            [0.; 2]
        }
    }
    pub fn breakpoints(&self) -> [f64; 2] {
        [self.start, self.start + self.ramp_duration()]
    }
    pub fn currents(&self, t: f64, x: &[f64]) -> [f64; 3] {
        let [gp, gn] = self.conductances(t);
        let vp = voltage(x, self.pad);
        let d = gp * (voltage(x, self.vdd) - vp);
        let s = gn * (voltage(x, self.vss) - vp);
        [d, -(d + s), s]
    }
}

/// A host can supply its resolved self-excluded observation directly in
/// BoundaryChange. Standalone controllers can resolve their driver table here.
#[derive(Clone, Debug)]
pub struct SsBidir {
    pub output: SsL2e,
    pub receiver: crate::SsE2l,
    pub self_driver: AmsDriverHandle,
}
impl SsBidir {
    /// Install both sides on the same electrical pad. Register the returned
    /// receiver in Simulator and bind the index to its self-excluded SV slot.
    pub fn wire(self, b: &mut crate::CircuitBuilder) -> Result<(usize, crate::SsE2l)> {
        if self.output.pad != self.receiver.pad || self.self_driver != self.receiver.driver {
            return Err(error("mismatched bidirectional pad or driver handle"));
        }
        Ok((b.l2e(self.output), self.receiver))
    }
    pub fn external(&self, drivers: &[(AmsDriverHandle, Logic, u8, u8)]) -> (Logic, u8, u8) {
        let (mut low, mut high) = (0, 0);
        for &(id, v, s0, s1) in drivers {
            if id == self.self_driver {
                continue;
            }
            if matches!(v, Logic::Low | Logic::X) {
                low = low.max(s0)
            }
            if matches!(v, Logic::High | Logic::X) {
                high = high.max(s1)
            }
        }
        (
            match low.cmp(&high) {
                std::cmp::Ordering::Greater => Logic::Low,
                std::cmp::Ordering::Less => Logic::High,
                _ if low == 0 => Logic::Z,
                _ => Logic::X,
            },
            low,
            high,
        )
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct PortReport {
    pub charge: f64,
    pub return_charge: f64,
    pub dissipation: f64,
    pub conductance: f64,
    pub rail_reference: f64,
    pub reference_time: f64,
    pub reference_slope: f64,
    pub reference_updates: u64,
    interval: [f64; 2],
    current: [f64; 4],
    end_charge: f64,
}
impl PortReport {
    pub(crate) fn encode(&self, w: &mut crate::disk_io::Encoder) {
        for v in [
            self.charge,
            self.return_charge,
            self.dissipation,
            self.conductance,
            self.rail_reference,
            self.reference_time,
            self.reference_slope,
            self.end_charge,
        ]
        .into_iter()
        .chain(self.interval)
        .chain(self.current)
        {
            w.float(v);
        }
        w.word(self.reference_updates);
    }
    pub(crate) fn decode(r: &mut crate::disk_io::Decoder) -> Result<Self> {
        Ok(Self {
            charge: r.finite()?,
            return_charge: r.finite()?,
            dissipation: r.finite()?,
            conductance: r.finite()?,
            rail_reference: r.finite()?,
            reference_time: r.finite()?,
            reference_slope: r.finite()?,
            end_charge: r.finite()?,
            interval: [r.finite()?, r.finite()?],
            current: [r.finite()?, r.finite()?, r.finite()?, r.finite()?],
            reference_updates: r.word()?,
        })
    }

    pub(crate) fn begin(&mut self, start: f64, end: f64, _mid: f64) {
        self.interval = [start, end];
        self.current = [0.; 4];
        self.end_charge = 0.;
        self.conductance = 0.;
    }
    pub(crate) fn add_interval(&mut self, current: [f64; 4], end: f64) {
        for (c, v) in self.current.iter_mut().zip(current) {
            *c += v;
        }
        self.end_charge += end;
    }
    /// The integrated current on a subinterval of the last accepted step.
    /// The full-interval mean is the Norton current supplied to the PDN.
    pub fn charge_between(&self, a: f64, b: f64) -> Result<f64> {
        let [start, end] = self.interval;
        if !(start <= a && a <= b && b <= end && end > start) {
            return Err(error("outside dense port interval"));
        }
        let u = |t| (t - start) / (end - start);
        let [c0, c1, c2, c3] = self.current;
        let primitive =
            |u: f64| (end - start) * u * (c0 + u * (c1 / 2. + u * (c2 / 3. + u * c3 / 4.)));
        let exact = primitive(1.);
        let target = self.end_charge;
        if a == start && b == end {
            return Ok(target);
        }
        let ua = u(a);
        let ub = u(b);
        // Integrate over the requested interval directly. Two positive
        // Gauss weights integrate the cubic exactly and retain narrow pulses.
        let mid = (ua + ub) * 0.5;
        let offset = (ub - ua) / (2. * 3f64.sqrt());
        let current = |v: f64| ((c3 * v + c2) * v + c1) * v + c0;
        let dq = (b - a) * 0.5 * (current(mid - offset) + current(mid + offset));
        let extrema = crate::Quadratic {
            a: 3. * c3,
            b: 2. * c2,
            c: c1,
        }
        .roots();
        let passive = std::iter::once(0.)
            .chain(extrema)
            .chain(std::iter::once(1.))
            .all(|u| {
                current(u) * exact.signum()
                    >= -16. * f64::EPSILON * self.current.iter().map(|c| c.abs()).sum::<f64>()
            });
        // Match the DAE's full-step integral with a monotone correction to
        // the primitive. Its slope at the origin is one. Use the factored
        // difference of primitives to avoid cancellation on short intervals.
        // Backward Euler samples the endpoint only. A passive pulse can
        // therefore have zero discrete charge when its endpoint current is zero.
        if passive && target == 0. {
            return Ok(0.);
        }
        if passive && exact != 0. && exact.signum() == target.signum() {
            let dq = exact.signum() * (dq * exact.signum()).max(0.);
            let fa = (primitive(ua) / exact).clamp(0., 1.);
            let fb = (primitive(ub) / exact).clamp(0., 1.);
            return Ok(if target.abs() >= exact.abs() {
                dq * (1. + (target / exact - 1.) * (fa + fb))
            } else {
                let k = exact / target - 1.;
                dq / ((1. + k * fa) * (1. + k * fb))
            });
        }
        Ok(dq + (target - exact) * (ub - ua))
    }
    pub fn reference_at(&self, t: f64) -> f64 {
        self.rail_reference + (t - self.reference_time) * self.reference_slope
    }
    pub(crate) fn update(&mut self, t: f64, v: f64, tol: f64) {
        if self.reference_updates == 0
            || (v - self.reference_at(t)).abs() > tol * v.abs().max(1e-12)
        {
            self.reference_slope = if self.reference_updates > 0 && t > self.reference_time {
                (v - self.rail_reference) / (t - self.reference_time)
            } else {
                0.
            };
            self.rail_reference = v;
            self.reference_time = t;
            self.reference_updates += 1;
        }
    }
}
pub type PortReports = BTreeMap<(u32, u32), PortReport>;

/// Worst residuals across observed port subintervals. Both currents point into
/// their respective partitions. Voltage and current are sampled maxima. Charge
/// and energy are maxima of the absolute signed integrals on each subinterval.
/// Norton ports use the voltage across the physical terminals for power.
#[derive(Default, Copy, Clone, Debug)]
pub struct Conservation {
    pub intervals: u64,
    pub r_v: f64,
    pub r_i: f64,
    pub r_q: f64,
    pub r_e: f64,
}
impl Conservation {
    /// Three-point Gauss quadrature on a physical sub-interval.
    pub fn observe(&mut self, a: f64, b: f64, mut ports: impl FnMut(f64) -> [(f64, f64); 2]) {
        let mid = (a + b) * 0.5;
        let half = (b - a) * 0.5;
        let offset = (3f64 / 5.).sqrt();
        let (mut q, mut energy) = (0., 0.);
        self.intervals += 1;
        for (u, w) in [(-offset, 5. / 9.), (0., 8. / 9.), (offset, 5. / 9.)] {
            let [(v, i), (z, j)] = ports(mid + half * u);
            self.r_v = self.r_v.max((v - z).abs());
            self.r_i = self.r_i.max((i + j).abs());
            q += half * w * (i + j);
            energy += half * w * (v * i + z * j);
        }
        self.r_q = self.r_q.max(q.abs());
        self.r_e = self.r_e.max(energy.abs());
    }
}
