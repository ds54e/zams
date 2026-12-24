//! Irreversible stress accumulation. BTI recovery is unmodeled.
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

    fn at(&self, step: &DenseStep, u: f64) -> Result<f64> {
        match self {
            Self::Die { rise, ambient_k } => Ok(ambient_k + step.node_at(*rise, u)),
            Self::Kelvin(rows) => {
                let t = step.time_at(u);
                let i = rows.partition_point(|(time, _)| *time < t).max(1);
                let &(b, kb) = rows.get(i).ok_or_else(|| error("stale thermal time_s"))?;
                let (a, ka) = rows[i - 1];
                Ok(ka + (kb - ka) * ((t - a) / (b - a)))
            }
        }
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
        for (key, range) in [
            ("Vmin/Vmax", Some(self.voltage_v)),
            ("Tmin/Tmax", Some(self.temperature_k)),
            ("Imin/Imax", self.current_a),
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

    fn density(&self, v: f64, i: f64, k: f64) -> Result<f64> {
        const KB_EV: f64 = 8.617333262145e-5;
        let check = |key: &str, [lo, hi]: [f64; 2], x: f64| -> Result<()> {
            if !(lo..=hi).contains(&x) {
                return Err(error(format!("aging {key} outside validity range: {x}")));
            }
            Ok(())
        };
        check("Tmin/Tmax", self.temperature_k, k)?;
        check("Vmin/Vmax", self.voltage_v, v)?;
        let mut log_rate = self.a.ln() + self.gamma_per_v * v - self.ea_ev / (KB_EV * k);
        if let Some(range) = self.current_a {
            check("Imin/Imax", range, i)?;
            if i == 0. {
                return Ok(0.);
            }
            log_rate += i.ln();
        }
        let d = (log_rate / self.n).exp();
        if !d.is_finite() {
            return Err(error(
                "aging A, gamma, Ea or n causes rate overflow or underflow",
            ));
        }
        Ok(d)
    }
}

#[derive(Default)]
pub struct Damage {
    integral: f64,
    elapsed: f64,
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
    depth: usize,
) -> Result<f64> {
    let mid = (a + b) * 0.5;
    let left = gauss(rate, a, mid)?;
    let right = gauss(rate, mid, b)?;
    let fine = left + right;
    if fine.is_finite() && (fine - coarse).abs() <= 1e-6 * fine {
        return Ok(fine);
    }
    if !fine.is_finite() || depth == 0 || mid == a || mid == b {
        return Err(error("aging quadrature UNKNOWN: failed to converge"));
    }
    Ok(refine(rate, a, mid, left, depth - 1)? + refine(rate, mid, b, right, depth - 1)?)
}

impl Damage {
    /// Integrate on each accepted quadratic, splitting at external thermal knots.
    pub fn accept(
        &mut self,
        step: &DenseStep,
        law: &StressLaw,
        history: &ThermalHistory,
        voltage: (Node, Node),
        current: Option<(Node, Node)>,
    ) -> Result<()> {
        if step.start != self.elapsed || step.end <= step.start {
            return Err(error("duplicate or missing aging interval"));
        }
        if current.is_some() != law.current_a.is_some() {
            return Err(error("aging current_A probe mismatch"));
        }
        let invalid = |n: Node| n != crate::GROUND && n.0 >= step.first.len();
        if invalid(voltage.0)
            || invalid(voltage.1)
            || current.is_some_and(|(p, n)| invalid(p) || invalid(n))
            || matches!(history,ThermalHistory::Die{rise,..} if invalid(*rise) || *rise==crate::GROUND)
        {
            return Err(error("invalid aging stress or thermal node"));
        }
        let dt = step.end - step.start;
        let rate = |u| {
            let abs = |(p, n)| (step.node_at(p, u) - step.node_at(n, u)).abs();
            law.density(abs(voltage), current.map_or(0., abs), history.at(step, u)?)
        };
        // Split absolute-value cusps and check validity at extrema and
        // endpoints too, since Gauss nodes are strictly interior.
        let mut cuts = vec![0., 1.];
        for (p, n) in std::iter::once(voltage).chain(current) {
            let q = step.sample_polynomial(|x| crate::voltage(x, p) - crate::voltage(x, n));
            cuts.extend(q.roots());
            let vertex = -0.5 * q.b / q.a;
            if vertex > 0. && vertex < 1. {
                cuts.push(vertex);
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
        rate(0.)?;
        let mut acc = 0.;
        for &[a, b] in cuts.array_windows() {
            rate(b)?;
            acc += dt * refine(&rate, a, b, gauss(&rate, a, b)?, 20)?;
        }
        self.integral += acc;
        self.elapsed = step.end;
        Ok(())
    }

    pub fn lifetime(&self, seconds: f64, n: f64) -> Result<(f64, f64)> {
        let d = self.integral * (seconds / self.elapsed);
        let shift = d.powf(n);
        if !(0. < n && n <= 1.) || seconds <= 0. || !d.is_finite() || !shift.is_finite() {
            return Err(error("invalid aging lifetime_s or n"));
        }
        Ok((d, shift))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Simulator, Source, GROUND};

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
        let d = law.density(0.5, 0., 10.)?;
        assert_eq!(d, 0.);
        Ok(())
    }
}
