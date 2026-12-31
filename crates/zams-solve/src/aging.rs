//! Transient stress accumulation with optional duty-cycle BTI recovery.
use crate::detmath;
use crate::{error, DenseStep, Node, Result};

/// Absolute temperatures in K, supplied at strictly increasing times in s,
/// or reconstructed from a live M31 die rise above a specified ambient.
pub enum ThermalHistory {
    Kelvin(Vec<(f64, f64)>),
    Die { rise: Node, ambient_k: f64 },
}

impl ThermalHistory {
    pub fn from_samples(
        device: &str,
        owner: &str,
        unit: &str,
        stop: f64,
        samples: Vec<(f64, f64)>,
    ) -> Result<Self> {
        if !device.eq_ignore_ascii_case(owner) {
            return Err(error("thermal device mismatch"));
        }
        if unit != "K" {
            return Err(error("thermal temperature unit must be K"));
        }
        if !stop.is_finite()
            || stop <= 0.
            || samples.len() < 2
            || samples[0].0 != 0.
            || samples.last().unwrap().0 < stop
            || samples.windows(2).any(|s| s[1].0 <= s[0].0)
            || samples
                .iter()
                .any(|(t, k)| !t.is_finite() || !k.is_finite() || *k <= 0.)
        {
            return Err(error(
                "thermal time_s or temperature_K missing, invalid or stale",
            ));
        }
        Ok(Self::Kelvin(samples))
    }

    fn sampler<'a>(&'a self, step: &'a DenseStep) -> impl Fn(f64) -> Result<f64> + 'a {
        let rise = match self {
            Self::Die { rise, .. } => *rise,
            Self::Kelvin(_) => crate::GROUND,
        };
        let die = node_sampler(step, rise);
        let cursor = std::cell::Cell::new(1);
        move |u| match self {
            Self::Die { ambient_k, .. } => Ok(ambient_k + die(u)),
            Self::Kelvin(rows) => {
                let t = step.time_at(u);
                // Gauss nodes revisit the same interval in nonmonotone order.
                // Exact knots belong to the interval on their left.
                let mut i = cursor.get();
                if i >= rows.len() || t <= rows[i - 1].0 || t > rows[i].0 {
                    i = rows.partition_point(|(time, _)| *time < t).max(1);
                    cursor.set(i);
                }
                let &(b, kb) = rows.get(i).ok_or_else(|| error("stale thermal time_s"))?;
                let (a, ka) = rows[i - 1];
                Ok(ka + (kb - ka) * ((t - a) / (b - a)))
            }
        }
    }
}

// Evaluate each node polynomial before subtraction to preserve rounding.
// As in DenseStep::node_at, the three stored samples take precedence.
fn node_sampler(step: &DenseStep, node: Node) -> impl Fn(f64) -> f64 + '_ {
    let q = step.polynomial(node);
    move |u| {
        step.sample_at(u)
            .map_or_else(|| q.at(u), |x| crate::voltage(x, node))
    }
}

pub struct StressLaw {
    pub a: f64,
    pub ea_ev: f64,
    pub gamma_per_v: f64,
    pub n: f64,
    pub voltage_v: [f64; 2],
    pub temperature_k: [f64; 2],
    /// For HCI the supplied coefficient is per ampere of drain current.
    pub current_a: Option<[f64; 2]>,
}

impl StressLaw {
    pub fn validate(&self) -> Result<()> {
        for (key, v) in [
            ("A", self.a),
            ("Ea", self.ea_ev),
            ("gamma", self.gamma_per_v),
            ("n", self.n),
        ] {
            if !v.is_finite() || v <= 0. || (key == "n" && v > 1.) {
                return Err(error(format!("invalid aging {key}")));
            }
        }
        validate_ranges(self.voltage_v, self.temperature_k, self.current_a)
    }

    fn density(&self, log_a: f64, v: f64, i: f64, k: f64) -> Result<f64> {
        check("Tmin/Tmax", self.temperature_k, k)?;
        check("Vmin/Vmax", self.voltage_v, v)?;
        let mut log_rate = log_a + self.gamma_per_v * v - self.ea_ev / (KB_EV * k);
        if let Some(range) = self.current_a {
            check("Imin/Imax", range, i)?;
            if i == 0. {
                return Ok(0.);
            }
            log_rate += detmath::log(i);
        }
        let d = detmath::exp(log_rate / self.n);
        if !d.is_finite() {
            return Err(error(
                "aging A, gamma, Ea or n causes rate overflow or underflow",
            ));
        }
        Ok(d)
    }
}

const KB_EV: f64 = 8.617333262145e-5;

fn validate_ranges(
    voltage: [f64; 2],
    temperature: [f64; 2],
    current: Option<[f64; 2]>,
) -> Result<()> {
    for (key, range) in [
        ("Vmin/Vmax", Some(voltage)),
        ("Tmin/Tmax", Some(temperature)),
        ("Imin/Imax", current),
    ] {
        if let Some([a, b]) = range {
            if !a.is_finite()
                || !b.is_finite()
                || a < 0.
                || b <= a
                || (key == "Tmin/Tmax" && a == 0.)
            {
                return Err(error(format!("invalid aging {key} range")));
            }
        }
    }
    Ok(())
}

fn check(key: &str, [lo, hi]: [f64; 2], x: f64) -> Result<()> {
    if !(lo..=hi).contains(&x) {
        return Err(error(format!("aging {key} outside validity range: {x}")));
    }
    Ok(())
}

/// Calibrated relaxation of the recoverable share of the BTI shift.
pub struct BtiRecovery {
    pub recovery_fraction: f64,
    pub vth_stress_threshold_v: f64,
    pub recovery_beta: f64,
}

impl BtiRecovery {
    pub fn validate(&self) -> Result<()> {
        if !(0. ..1.).contains(&self.recovery_fraction) {
            return Err(error("invalid aging recovery_fraction"));
        }
        if !self.recovery_beta.is_finite() || self.recovery_beta <= 0. {
            return Err(error("invalid aging recovery_beta"));
        }
        if !self.vth_stress_threshold_v.is_finite() || self.vth_stress_threshold_v < 0. {
            return Err(error("invalid aging vth_stress_threshold_v"));
        }
        Ok(())
    }

    pub fn factor(&self, alpha: f64) -> Result<f64> {
        self.validate()?;
        if !(0. ..=1.).contains(&alpha) {
            return Err(error("invalid aging stress duty"));
        }
        Ok(if alpha == 0. {
            0.
        } else {
            1. - self.recovery_fraction * detmath::pow(1. - alpha, self.recovery_beta)
        })
    }
}

/// Lucky-electron injection. Integrate the rate directly before applying n.
pub struct HciLuckyElectron {
    pub a: f64,
    pub ea_ev: f64,
    pub b_field_v: f64,
    pub vdsat_v: f64,
    pub m_current: f64,
    pub n: f64,
    pub vds_v: [f64; 2],
    pub temperature_k: [f64; 2],
    pub current_a: [f64; 2],
}

impl HciLuckyElectron {
    pub fn validate(&self) -> Result<()> {
        for (key, x) in [
            ("A", self.a),
            ("b_field_v", self.b_field_v),
            ("m_current", self.m_current),
            ("n", self.n),
        ] {
            if !x.is_finite() || x <= 0. {
                return Err(error(format!("invalid aging {key}")));
            }
        }
        if self.n > 1. {
            return Err(error("invalid aging n"));
        }
        if !self.ea_ev.is_finite() {
            return Err(error("invalid aging Ea"));
        }
        if !self.vdsat_v.is_finite() || self.vdsat_v < 0. {
            return Err(error("invalid aging vdsat_v"));
        }
        validate_ranges(self.vds_v, self.temperature_k, Some(self.current_a))
    }

    pub fn rate(&self, vds: f64, id: f64, k: f64) -> Result<f64> {
        self.validate()?;
        self.density(detmath::log(self.a), vds.abs(), id.abs(), k)
    }

    fn density(&self, log_a: f64, v: f64, i: f64, k: f64) -> Result<f64> {
        check("Tmin/Tmax", self.temperature_k, k)?;
        check("Vmin/Vmax", self.vds_v, v)?;
        check("Imin/Imax", self.current_a, i)?;
        if v <= self.vdsat_v || i == 0. {
            return Ok(0.);
        }
        let rate = detmath::exp(
            log_a + self.m_current * detmath::log(i)
                - self.b_field_v / (v - self.vdsat_v)
                - self.ea_ev / (KB_EV * k),
        );
        if !rate.is_finite() {
            return Err(error("aging HCI rate overflow"));
        }
        Ok(rate)
    }
}

#[derive(Default)]
pub struct Damage {
    integral: f64,
    elapsed: f64,
    stressed: f64,
    cuts: Vec<f64>,
    segments: Vec<(f64, f64, f64)>,
}

// Positive abscissae and weights of the 16-point Gauss-Legendre rule.
fn gauss(rate: &impl Fn(f64) -> Result<f64>, a: f64, b: f64) -> Result<f64> {
    let mid = (a + b) * 0.5;
    let half = (b - a) * 0.5;
    let mut sum = 0.;
    for (x, w) in [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.45801677765722737, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657674),
        (0.755404408355003, 0.12462897125553388),
        (0.8656312023878318, 0.09515851168249279),
        (0.9445750230732326, 0.06225352393864789),
        (0.9894009349916499, 0.027152459411754095),
    ] {
        sum += w * (rate(mid - half * x)? + rate(mid + half * x)?);
    }
    Ok(half * sum)
}

fn refine(
    rate: &impl Fn(f64) -> Result<f64>,
    a: f64,
    b: f64,
    coarse: f64,
    floor: f64,
    depth: usize,
) -> Result<f64> {
    let mid = (a + b) * 0.5;
    let left = gauss(rate, a, mid)?;
    let right = gauss(rate, mid, b)?;
    let fine = left + right;
    if fine.is_finite() && (fine - coarse).abs() <= (1e-6 * fine).max(floor) {
        return Ok(fine);
    }
    if !fine.is_finite() || depth == 0 || mid == a || mid == b {
        return Err(error("aging quadrature UNKNOWN: failed to converge"));
    }
    // Rates are nonnegative, so any resolved part bounds the total from below.
    let floor = if floor > 0. {
        floor.max(1e-9 * fine)
    } else {
        0.
    };
    Ok(refine(rate, a, mid, left, floor, depth - 1)?
        + refine(rate, mid, b, right, floor, depth - 1)?)
}

/// Voltage probes for a fixed pair or a symmetric MOS1 gate stress.
#[derive(Clone, Copy)]
pub struct StressVoltage {
    pair: (Node, Node),
    // Alternate source and whether the higher potential is active.
    alternate: Option<(Node, bool)>,
}

impl From<(Node, Node)> for StressVoltage {
    fn from(pair: (Node, Node)) -> Self {
        Self {
            pair,
            alternate: None,
        }
    }
}

impl StressVoltage {
    pub fn mos1(gate: Node, drain: Node, source: Node, pmos: bool) -> Self {
        Self {
            pair: (gate, source),
            alternate: Some((drain, pmos)),
        }
    }

    /// Only a terminal that can become the conducting source needs a
    /// resolved gate bias. A passive DC start can prove that ground stays
    /// the lower (NMOS) or higher (PMOS) terminal for the entire transient.
    /// Damage integration still follows both terminals on every step.
    pub fn resolution_pairs(
        self,
        circuit: &crate::Circuit,
        dc_start: bool,
    ) -> impl Iterator<Item = (Node, Node)> {
        let grounded = self.alternate.is_some_and(|(drain, pmos)| {
            let source = self.pair.1;
            dc_start
                && (source == crate::GROUND || drain == crate::GROUND)
                && circuit
                    .soa_rail_range(if source == crate::GROUND {
                        drain
                    } else {
                        source
                    })
                    .is_some_and(|(lo, hi)| if pmos { hi <= 0. } else { lo >= 0. })
        });
        self.pairs()
            .filter(move |&(_, n)| !grounded || n == crate::GROUND)
    }

    pub fn pairs(self) -> impl Iterator<Item = (Node, Node)> {
        std::iter::once(self.pair).chain(self.alternate.map(|(d, _)| (self.pair.0, d)))
    }
}

impl Damage {
    /// Integrate on each accepted quadratic, splitting at external thermal knots.
    pub fn accept(
        &mut self,
        step: &DenseStep,
        law: &StressLaw,
        history: &ThermalHistory,
        voltage: impl Into<StressVoltage>,
        current: Option<(Node, Node)>,
    ) -> Result<()> {
        if current.is_some() != law.current_a.is_some() {
            return Err(error("aging current_A probe mismatch"));
        }
        law.validate()?;
        let log_a = detmath::log(law.a);
        self.integrate(
            step,
            history,
            voltage.into(),
            current,
            None,
            |v, i, k, _| law.density(log_a, v, i, k),
        )
    }

    pub fn accept_bti(
        &mut self,
        step: &DenseStep,
        law: &StressLaw,
        recovery: &BtiRecovery,
        history: &ThermalHistory,
        voltage: impl Into<StressVoltage>,
    ) -> Result<()> {
        law.validate()?;
        recovery.validate()?;
        if law.current_a.is_some() {
            return Err(error("BTI does not use a current probe"));
        }
        let log_a = detmath::log(law.a);
        self.integrate(
            step,
            history,
            voltage.into(),
            None,
            Some(recovery.vth_stress_threshold_v),
            |v, i, k, stressed| {
                if !stressed && v <= recovery.vth_stress_threshold_v {
                    check("Tmin/Tmax", law.temperature_k, k)?;
                    check("Vmin/Vmax", law.voltage_v, v)?;
                    return Ok(0.);
                }
                law.density(log_a, v, i, k)
            },
        )
    }

    pub fn accept_lucky(
        &mut self,
        step: &DenseStep,
        law: &HciLuckyElectron,
        history: &ThermalHistory,
        voltage: impl Into<StressVoltage>,
        current: (Node, Node),
    ) -> Result<()> {
        law.validate()?;
        let log_a = detmath::log(law.a);
        self.integrate(
            step,
            history,
            voltage.into(),
            Some(current),
            Some(law.vdsat_v),
            |v, i, k, _| law.density(log_a, v, i, k),
        )
    }

    fn integrate(
        &mut self,
        step: &DenseStep,
        history: &ThermalHistory,
        voltage: StressVoltage,
        current: Option<(Node, Node)>,
        threshold: Option<f64>,
        density: impl Fn(f64, f64, f64, bool) -> Result<f64>,
    ) -> Result<()> {
        if step.start != self.elapsed || !step.end.is_finite() || step.end <= step.start {
            return Err(error("duplicate or missing aging interval"));
        }
        if !(0. < step.middle && step.middle < 1.) {
            return Err(error("invalid aging stage time"));
        }
        let len = step.first.len().min(step.stage.len()).min(step.last.len());
        let invalid = |n: Node| n != crate::GROUND && n.0 >= len;
        if voltage.pairs().any(|(p, n)| invalid(p) || invalid(n))
            || current.is_some_and(|(p, n)| invalid(p) || invalid(n))
            || matches!(history,ThermalHistory::Die{rise,..} if invalid(*rise) || *rise==crate::GROUND)
        {
            return Err(error("invalid aging stress or thermal node"));
        }
        let dt = step.end - step.start;
        let pair = |(p, n)| {
            let (p, n) = (node_sampler(step, p), node_sampler(step, n));
            move |u| (p(u) - n(u)).abs()
        };
        let (p, n) = voltage.pair;
        let positive = node_sampler(step, p);
        let negative = node_sampler(step, n);
        let alternate = voltage
            .alternate
            .map(|(d, pmos)| (node_sampler(step, d), pmos));
        let v = |u| {
            let source = negative(u);
            let active = match &alternate {
                Some((d, true)) => source.max(d(u)),
                Some((d, false)) => source.min(d(u)),
                None => source,
            };
            (positive(u) - active).abs()
        };
        let i = current.map(pair);
        let temperature = history.sampler(step);
        let sample = |u, stressed| {
            density(
                v(u),
                i.as_ref().map_or(0., |i| i(u)),
                temperature(u)?,
                stressed,
            )
        };
        // Split absolute-value cusps and check validity at extrema and
        // endpoints too, since Gauss nodes are strictly interior.
        let cuts = &mut self.cuts;
        cuts.clear();
        cuts.extend([0., 1.]);
        let difference =
            |(p, n)| step.sample_polynomial(|x| crate::voltage(x, p) - crate::voltage(x, n));
        // The active source can change even inside a dense step. Split
        // there and at both gate biases' cusps, extrema and duty crossings.
        if let Some((d, _)) = voltage.alternate {
            cuts.extend(difference((d, n)).roots());
        }
        for q in voltage.pairs().chain(current).map(difference) {
            cuts.extend(q.roots());
            let vertex = -0.5 * q.b / q.a;
            if vertex > 0. && vertex < 1. {
                cuts.push(vertex);
            }
        }
        // Each open segment is entirely stressed or entirely relaxed.
        if let Some(t) = threshold {
            for q in voltage.pairs().map(difference) {
                for level in [-t, t] {
                    let mut shifted = q;
                    shifted.c -= level;
                    cuts.extend(shifted.roots());
                }
            }
        }
        if let ThermalHistory::Kelvin(rows) = history {
            let i = rows.partition_point(|(t, _)| *t <= step.start);
            for &(t, _) in rows[i..].iter().take_while(|(t, _)| *t < step.end) {
                cuts.push((t - step.start) / dt);
            }
        } else if let ThermalHistory::Die { rise, .. } = history {
            let q = step.polynomial(*rise);
            let vertex = -0.5 * q.b / q.a;
            if vertex > 0. && vertex < 1. {
                cuts.push(vertex);
            }
        }
        cuts.sort_unstable_by(f64::total_cmp);
        cuts.dedup();
        let initial = sample(0., false)?;
        // A held bias still goes through the same weighted sums and refinement.
        // Check each node separately: equal endpoint differences aren't enough.
        let held = |n| {
            let x = crate::voltage(&step.first, n);
            x == crate::voltage(&step.stage, n) && x == crate::voltage(&step.last, n)
        };
        let constant = voltage.pairs().all(|(p, n)| held(p) && held(n))
            && current.is_none_or(|(p, n)| held(p) && held(n))
            && match history {
                ThermalHistory::Die { rise, .. } => held(*rise),
                ThermalHistory::Kelvin(rows) => matches!(rows.as_slice(),
                    [(a, ka), (b, kb)] if *a == 0. && *b >= step.end && ka == kb),
            };
        // Inside a stressed segment the threshold is already resolved. Testing
        // it again per node would turn rounding into a discontinuous integrand.
        let held_rate = constant.then_some(initial);
        let rate = |u| held_rate.map_or_else(|| sample(u, true), Ok);
        let segments = &mut self.segments;
        segments.clear();
        let mut scale = 0.;
        let mut active = 0.;
        let mut full = true;
        for &[a, b] in cuts.array_windows() {
            sample(b, false)?;
            if let Some(t) = threshold {
                let u = (a + b) * 0.5;
                if v(u) <= t {
                    full = false;
                    continue;
                }
                active += b - a;
            }
            let coarse = gauss(&rate, a, b)?;
            scale += coarse;
            segments.push((a, b, coarse));
        }
        if !scale.is_finite() {
            return Err(error("aging rate integral overflow"));
        }
        // A purely relative test never converges at a fractional power of
        // zero current or among subnormal rates just above saturation. Errors
        // far below the damage of the whole step are immaterial there.
        let floor = if threshold.is_some() {
            (1e-9 * scale).max(f64::MIN_POSITIVE)
        } else {
            0.
        };
        let mut acc = 0.;
        for &(a, b, coarse) in segments.iter() {
            acc += dt * refine(&rate, a, b, coarse, floor, 20)?;
        }
        let integral = self.integral + acc;
        if !integral.is_finite() {
            return Err(error("aging rate integral overflow"));
        }
        if threshold.is_some() {
            self.stressed = if full && self.stressed == step.start {
                step.end
            } else {
                self.stressed + active * dt
            };
        }
        self.integral = integral;
        self.elapsed = step.end;
        Ok(())
    }

    /// Fraction of accepted time above the calibrated voltage threshold.
    pub fn stress_duty(&self) -> f64 {
        if self.elapsed == 0. {
            return 0.;
        }
        (self.stressed / self.elapsed).clamp(0., 1.)
    }

    /// Return the stressed-time integral and the recovered threshold shift.
    pub fn lifetime_bti(&self, seconds: f64, n: f64, recovery: &BtiRecovery) -> Result<(f64, f64)> {
        let (d, shift) = self.lifetime(seconds, n)?;
        Ok((d, shift * recovery.factor(self.stress_duty())?))
    }

    pub fn lifetime(&self, seconds: f64, n: f64) -> Result<(f64, f64)> {
        if !(0. < n && n <= 1.) || !seconds.is_finite() || seconds <= 0. || self.elapsed == 0. {
            return Err(error("invalid aging lifetime_s or n"));
        }
        let d = self.integral * (seconds / self.elapsed);
        let shift = detmath::pow(d, n);
        if !d.is_finite() || !shift.is_finite() {
            return Err(error("invalid aging lifetime_s or n"));
        }
        Ok((d, shift))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Simulator, Source, GROUND};

    fn bias(start: f64, v0: f64, v1: f64) -> DenseStep {
        DenseStep {
            start,
            end: start + 1.,
            middle: 0.5,
            first: [v0, -0.01].into(),
            stage: vec![(v0 + v1) * 0.5, -0.01],
            last: [v1, -0.01].into(),
            method: crate::Method::TrBdf2,
        }
    }

    #[test]
    fn bti_resolution_requires_proof_of_the_active_terminal() -> Result<()> {
        for pmos in [false, true] {
            let mut b = CircuitBuilder::new();
            let gate = b.node("g");
            let out = b.node("out");
            let (p, n) = if pmos { (GROUND, gate) } else { (gate, GROUND) };
            b.voltage(p, n, Source::Pwl(vec![(0., 0.), (1., 1.)]));
            b.resistor(gate, out, 1e3);
            b.capacitor(out, GROUND, 1e-12);
            let c = b.build()?;
            for (d, s) in [(out, GROUND), (GROUND, out)] {
                let v = StressVoltage::mos1(gate, d, s, pmos);
                assert!(v.resolution_pairs(&c, true).eq([(gate, GROUND)]));
                assert!(v.resolution_pairs(&c, false).eq(v.pairs()));
                let opposite = StressVoltage::mos1(gate, d, s, !pmos);
                assert!(opposite.resolution_pairs(&c, true).eq(opposite.pairs()));
            }
        }
        Ok(())
    }

    #[test]
    fn bti_duty_scales_only_the_recoverable_shift() -> Result<()> {
        let law = StressLaw {
            a: 0.2,
            ea_ev: 0.025,
            gamma_per_v: 1.,
            n: 0.5,
            voltage_v: [0., 2.],
            temperature_k: [250., 400.],
            current_a: None,
        };
        let mut recovery = BtiRecovery {
            recovery_fraction: 0.4,
            recovery_beta: 0.5,
            vth_stress_threshold_v: 0.5,
        };
        let history = ThermalHistory::Kelvin(vec![(0., 300.), (2., 300.)]);
        let gate = (Node(0), GROUND);
        let on = bias(0., -1., -1.);
        let mut baseline = Damage::default();
        baseline.accept(&on, &law, &history, gate, None)?;
        let mut ac = Damage::default();
        ac.accept_bti(&on, &law, &recovery, &history, gate)?;
        assert_eq!(ac.stress_duty(), 1.);
        assert_eq!(
            ac.lifetime_bti(2., law.n, &recovery)?,
            baseline.lifetime(2., law.n)?
        );
        ac.accept_bti(&bias(1., 0.5, 0.5), &law, &recovery, &history, gate)?;
        assert_eq!(ac.stress_duty(), 0.5);
        let expected = baseline.lifetime(1., law.n)?.1 * (1. - 0.4 * 0.5_f64.sqrt());
        assert!((ac.lifetime_bti(2., law.n, &recovery)?.1 - expected).abs() < 1e-12);
        let mut ramp = Damage::default();
        ramp.accept_bti(&bias(0., -1., 1.), &law, &recovery, &history, gate)?;
        assert_eq!(ramp.stress_duty(), 0.5);
        let mut idle = Damage::default();
        idle.accept_bti(&bias(0., 0., 0.), &law, &recovery, &history, gate)?;
        assert_eq!(idle.lifetime_bti(1., law.n, &recovery)?, (0., 0.));
        assert_eq!(recovery.factor(0.)?, 0.);
        assert!(recovery.factor(0.01)? >= 1. - recovery.recovery_fraction);
        for fraction in [1., 1.1, -0.1, f64::NAN] {
            recovery.recovery_fraction = fraction;
            assert!(recovery.validate().is_err());
        }
        Ok(())
    }

    #[test]
    fn lucky_electron_cutoff_closed_form_and_cold_acceleration() -> Result<()> {
        let law = HciLuckyElectron {
            a: 2.,
            ea_ev: -0.02,
            b_field_v: 0.6,
            vdsat_v: 0.4,
            m_current: 1.5,
            n: 0.4,
            vds_v: [0., 2.],
            temperature_k: [250., 350.],
            current_a: [0., 0.1],
        };
        let shift = |v, k| -> Result<f64> {
            let history = ThermalHistory::Kelvin(vec![(0., k), (1., k)]);
            let mut damage = Damage::default();
            damage.accept_lucky(
                &bias(0., v, v),
                &law,
                &history,
                (Node(0), GROUND),
                (Node(1), GROUND),
            )?;
            Ok(damage.lifetime(4., law.n)?.1)
        };
        assert_eq!(shift(-0.4, 300.)?, 0.);
        assert_eq!(shift(0.3, 300.)?, 0.);
        assert_eq!(law.rate(1., 0., 300.)?, 0.);
        let rate = 2. * 0.01_f64.powf(1.5) * (-1_f64).exp() * (0.02 / (KB_EV * 300.)).exp();
        assert!((shift(-1., 300.)? - (rate * 4.).powf(0.4)).abs() < 1e-12);
        assert!(shift(1., 250.)? > shift(1., 350.)?);
        assert!(shift(2.1, 300.).is_err());
        assert!(shift(0., 249.).is_err());
        assert!(law.rate(0., 0.11, 300.).is_err());
        Ok(())
    }

    #[test]
    fn lucky_ramps_through_cutoff_and_zero_current_converge() -> Result<()> {
        let history = ThermalHistory::Kelvin(vec![(0., 300.), (1., 300.)]);
        let mut bad = vec![];
        for b in [1e-3, 0.03, 0.42, 5., 40.] {
            for m in [0.3, 0.5, 1., 1.1, 1.5, 2.7] {
                for vdsat in [0., 0.1, 0.4, 0.77] {
                    for a in [1e-20, 0.2, 1e12] {
                        let law = HciLuckyElectron {
                            a,
                            ea_ev: 0.05,
                            b_field_v: b,
                            vdsat_v: vdsat,
                            m_current: m,
                            n: 0.4,
                            vds_v: [0., 2.],
                            temperature_k: [250., 350.],
                            current_a: [0., 0.1],
                        };
                        let mut step = bias(0., -0.13, 1.);
                        step.first = [-0.13, 0.].into();
                        step.stage[1] = -0.005;
                        let mut d = Damage::default();
                        if let Err(e) = d.accept_lucky(
                            &step,
                            &law,
                            &history,
                            (Node(0), GROUND),
                            (Node(1), GROUND),
                        ) {
                            bad.push(format!("b={b} m={m} vdsat={vdsat} a={a}: {e:?}"));
                        }
                    }
                }
            }
        }
        assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
        // With negligible field and thermal factors the integral is
        // the power law A * Imax^m / (m + 1).
        let law = HciLuckyElectron {
            a: 2.,
            ea_ev: 0.,
            b_field_v: 1e-12,
            vdsat_v: 0.,
            m_current: 0.5,
            n: 1.,
            vds_v: [0., 2.],
            temperature_k: [250., 350.],
            current_a: [0., 0.1],
        };
        let mut step = bias(0., 1., 1.);
        step.first = [1., 0.].into();
        step.stage[1] = -0.005;
        let mut d = Damage::default();
        d.accept_lucky(&step, &law, &history, (Node(0), GROUND), (Node(1), GROUND))?;
        let expected = 2. * 0.01_f64.sqrt() / 1.5;
        assert!((d.lifetime(1., 1.)?.0 / expected - 1.).abs() < 1e-6);
        Ok(())
    }

    #[test]
    fn bti_plateau_at_threshold_tolerates_rounding() -> Result<()> {
        let law = StressLaw {
            a: 0.2,
            ea_ev: 0.025,
            gamma_per_v: 1.,
            n: 0.5,
            voltage_v: [0., 2.],
            temperature_k: [250., 400.],
            current_a: None,
        };
        let recovery = BtiRecovery {
            recovery_fraction: 0.4,
            recovery_beta: 0.5,
            vth_stress_threshold_v: 0.5,
        };
        let history = ThermalHistory::Kelvin(vec![(0., 300.), (1., 300.)]);
        for noise in 0..125_u64 {
            let near = |k: u64| f64::from_bits(0.5_f64.to_bits() + k) - 2. * f64::EPSILON * 0.5;
            let mut step = bias(0., near(noise % 5), near(noise / 25));
            step.stage[0] = near(noise / 5 % 5);
            let mut d = Damage::default();
            d.accept_bti(&step, &law, &recovery, &history, (Node(0), GROUND))
                .map_err(|e| error(format!("noise {noise}: {e:?}")))?;
        }
        Ok(())
    }

    #[test]
    fn damage_from_die_rc_tracks_accepted_rise() -> Result<()> {
        let law = StressLaw {
            a: 0.2,
            ea_ev: 0.025851999786435,
            gamma_per_v: 1.,
            n: 0.5,
            voltage_v: [0., 2.],
            temperature_k: [270., 400.],
            current_a: None,
        };
        let mut b = CircuitBuilder::new();
        let tile = b.thermal_node("tile");
        b.rth(tile, GROUND, 100.)?;
        b.cth(tile, GROUND, 1e-8)?;
        b.current(GROUND, tile, Source::Dc(0.01));
        let g = b.node("g");
        b.voltage(g, GROUND, Source::Dc(1.));
        let mut sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        let history = ThermalHistory::Die {
            rise: tile,
            ambient_k: 299.,
        };
        let mut damage = Damage::default();
        sim.peak_soa_with(&[(g, GROUND, false)], 1e-8, |step| {
            damage.accept(step, &law, &history, (g, GROUND), None)?;
            assert!(damage
                .accept(step, &law, &history, (g, GROUND), None)
                .is_err());
            Ok(())
        })?;
        let (d, shift) = damage.lifetime(4., law.n)?;
        assert!((d - 0.16).abs() < 1e-10 && (shift - 0.4).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn cold_bti_underflow_returns_zero() -> Result<()> {
        let law = StressLaw {
            a: 1e-30,
            ea_ev: 2.0,
            gamma_per_v: 0.1,
            n: 0.25,
            voltage_v: [0., 1.],
            temperature_k: [10., 400.],
            current_a: None,
        };
        let d = law.density(law.a.ln(), 0.5, 0., 10.)?;
        assert_eq!(d, 0.);
        Ok(())
    }
}
