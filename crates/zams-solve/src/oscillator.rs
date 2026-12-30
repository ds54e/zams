//! Fixed-VSWR terminations and weak sinusoidal injection on autonomous HB orbits.
use crate::{
    error, Circuit, CircuitBuilder, Complex64 as Z, HarmonicBalance, Node, Result, GROUND,
};
use std::f64::consts::TAU;

// Keep a DC reference between the original port pins even when the
// oscillator drives the port through a coupling capacitor.
const BLEED_OHMS: f64 = 1e9;

#[derive(Clone, Copy, Debug)]
pub struct SeriesLoad {
    pub resistance: f64,
    pub inductance: f64,
    pub capacitance: f64,
}

impl SeriesLoad {
    fn new(z0: f64, gamma: Z, hz: f64) -> Result<Self> {
        let one = Z::new(1., 0.);
        let z = (one + gamma) * z0 / (one - gamma);
        // The series branch supplies the target admittance less the bleed.
        let z = z / (one - z * BLEED_OHMS.recip());
        let omega = TAU * hz;
        let load = Self {
            resistance: z.re,
            inductance: (z.im + z0).max(0.) / omega,
            capacitance: (omega * z0.max(-z.im)).recip(),
        };
        if ![load.resistance, load.capacitance]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
            || !load.inductance.is_finite()
        {
            return Err(error("unrepresentable fixed-VSWR load"));
        }
        Ok(load)
    }

    /// The caller omits the original termination on this port.
    pub fn stamp(self, b: &mut CircuitBuilder, (p, n): (Node, Node)) {
        b.resistor(p, n, BLEED_OHMS);
        let a = b.aux_unknown();
        b.resistor(p, a, self.resistance);
        let c = if self.inductance > 0. {
            let c = b.aux_unknown();
            b.inductor(a, c, self.inductance);
            c
        } else {
            a
        };
        b.capacitor(c, n, self.capacitance);
    }

    pub fn impedance(self, hz: f64) -> Z {
        let w = TAU * hz;
        let series = Z::new(
            self.resistance,
            w * self.inductance - (w * self.capacitance).recip(),
        );
        series / (Z::new(1., 0.) + series * BLEED_OHMS.recip())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PullPoint {
    pub frequency_hz: f64,
    pub gamma: Z,
    /// Average power dissipated in the load over all retained harmonics.
    pub power_w: f64,
    pub load: SeriesLoad,
}

/// Rebuild the termination at the latest oscillation frequency. The closure
/// returns the loaded circuit, its HB solution and the differential load pins.
pub fn vswr_point<E: From<crate::api::AmsError>>(
    z0: f64,
    vswr: f64,
    angle_deg: f64,
    mut hz: f64,
    mut solve: impl FnMut(
        SeriesLoad,
    ) -> std::result::Result<(Circuit, HarmonicBalance, (Node, Node)), E>,
) -> std::result::Result<PullPoint, E> {
    if ![z0, hz, vswr].iter().all(|x| x.is_finite() && *x > 0.)
        || vswr < 1.
        || !angle_deg.is_finite()
    {
        return Err(error("expected positive Z0, frequency and finite VSWR >= 1").into());
    }
    let target = if vswr == 1. {
        Z::default()
    } else {
        Z::unit_degrees(angle_deg) * ((vswr - 1.) / (vswr + 1.))
    };
    let reference = Z::new(z0, 0.);
    for _ in 0..12 {
        let load = SeriesLoad::new(z0, target, hz)?;
        let (c, hb, (p, n)) = solve(load)?;
        hz = hb.frequency_hz;
        let z = load.impedance(hz);
        let gamma = (z - reference) / (z + reference);
        if (gamma - target).abs() <= 1e-9 {
            // The adjoint requires a resolved transverse Floquet spectrum.
            c.hb_auto_adjoint(&hb)?;
            let mut power_w = 0.;
            for (k, block) in hb.harmonics.iter().enumerate().skip(1) {
                let v = |pin: Node| -> Result<Z> {
                    if pin == GROUND {
                        Ok(Z::default())
                    } else {
                        block
                            .get(pin.0)
                            .copied()
                            .ok_or_else(|| error("invalid load terminal"))
                    }
                };
                let z = load.impedance(k as f64 * hz);
                let current = (v(p)? - v(n)?) / z;
                power_w += 2. * z.re * current.norm2();
            }
            if !power_w.is_finite() {
                return Err(error("nonfinite load power").into());
            }
            return Ok(PullPoint {
                frequency_hz: hz,
                gamma,
                power_w,
                load,
            });
        }
    }
    Err(error("fixed-VSWR tuning failed to converge in 12 passes").into())
}

impl Circuit {
    /// Half width in injected Hz for a peak current at harmonic n.
    pub fn lock_half_range(
        &self,
        hb: &HarmonicBalance,
        pins: (Node, Node),
        n: usize,
        peak_a: f64,
    ) -> Result<f64> {
        if n == 0
            || n >= hb.harmonics.len()
            || !peak_a.is_finite()
            || peak_a <= 0.
            || pins.0 == pins.1
        {
            return Err(error(
                "invalid injection terminals, harmonic or peak current",
            ));
        }
        let ppv = self.hb_auto_adjoint(hb)?;
        let bin = &ppv.harmonics[n];
        let at = |node: Node| -> Result<Z> {
            if node == GROUND {
                return Ok(Z::default());
            }
            if node.0 >= bin.len() {
                return Err(error("invalid injection terminal"));
            }
            let row = self.residual_row(node);
            Ok(bin.get(row.0).copied().unwrap_or_default())
        };
        let strength = (at(pins.0)? - at(pins.1)?).abs() * peak_a;
        if !strength.is_finite() || strength > 1e-2 {
            return Err(error("injection exceeds the weak Adler limit"));
        }
        Ok((n as f64) * hb.frequency_hz * strength)
    }
}

/// Normalized line amplitudes, ordered away from the injected tone toward
/// the free-running carrier. Inside lock there is just the injected line.
pub fn pulling_spectrum(
    n: usize,
    f0: f64,
    injected: f64,
    half_range: f64,
) -> Result<Vec<(f64, f64)>> {
    if n != 1
        || ![f0, injected].iter().all(|x| x.is_finite() && *x > 0.)
        || !half_range.is_finite()
        || half_range < 0.
    {
        return Err(error(
            "Adler pulling requires fundamental injection and finite frequencies",
        ));
    }
    let delta = f0 - injected;
    let d = delta.abs();
    if d <= half_range {
        return Ok(vec![(injected, 1.)]);
    }
    if half_range == 0. {
        return Ok(vec![(f0, 1.)]);
    }
    let beat = (d - half_range).sqrt() * (d + half_range).sqrt();
    // Rationalized root avoids cancellation far outside lock.
    let rho = half_range / (d + beat);
    let mut lines = vec![(injected, rho)];
    let mut amplitude = (1. - rho) * (1. + rho);
    let mut power = rho * rho;
    let mut correction = 0.;
    for m in 1..=1_000_000 {
        let frequency = injected + delta.signum() * f64::from(m) * beat;
        if !frequency.is_finite() {
            return Err(error("nonfinite Adler line frequency"));
        }
        lines.push((frequency, amplitude));
        let term = amplitude * amplitude - correction;
        let next = power + term;
        correction = (next - power) - term;
        power = next;
        if (power - 1.).abs() <= 5e-13 {
            return Ok(lines);
        }
        amplitude *= rho;
    }
    Err(error("Adler sideband power unresolved near lock edge"))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn m49_series_load_and_pulling_limits() -> Result<()> {
        for x in [-3., -1., 0., 4.] {
            let target = Z::new(1., x);
            let one = Z::new(1., 0.);
            let load = SeriesLoad::new(1., (target - one) / (target + one), 7.)?;
            assert!((load.impedance(7.) - target).abs() < 1e-13);
            assert_eq!(load.inductance == 0., x <= -1.);
        }
        assert!(pulling_spectrum(2, 1., 2., 0.01).is_err());
        assert_eq!(pulling_spectrum(1, 1., 1.01, 0.02)?, [(1.01, 1.)]);
        for delta in [-0.5, -0.010001, 0.010001, 0.5] {
            let spectrum = pulling_spectrum(1, 1., 1. - delta, 0.01)?;
            assert!((spectrum.iter().map(|(_, a)| a * a).sum::<f64>() - 1.).abs() < 1e-12);
            assert!(spectrum.windows(2).all(|p| (p[1].0 - p[0].0) * delta > 0.));
        }
        Ok(())
    }
}
