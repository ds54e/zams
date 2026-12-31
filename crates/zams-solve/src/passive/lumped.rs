//! Real state equations for undelayed power-wave networks. No dissipative
//! element is synthesized. The original model supplies the Bosma covariance.
use super::*;
use crate::detmath;
use crate::{Circuit, CircuitBuilder, Node, GROUND};
use std::sync::Arc;

impl Mode {
    // MNA diagonal is s*scale+d, off-diagonals +w and -w.
    fn coefficients(&self) -> (f64, f64, f64) {
        let scale = self.pole.abs().recip();
        (scale, -self.pole.re * scale, self.pole.im * scale)
    }
}

impl PassiveModel {
    /// Compare the real state equations with the enforced complex model,
    /// including any samples held out during vector fitting.
    pub fn check_lumped_realization(&self, hz: &[f64]) -> Result<()> {
        if self.delays.iter().any(|&v| v != 0.) || self.rlgc.is_some() || self.through.is_some() {
            return Err(error(
                "lumped nport requires zero delay and a rational model",
            ));
        }
        if self.ports() * self.pole_count() > 64 {
            return Err(error("lumped nport exceeds 64 added states"));
        }
        for &f in hz {
            let mut response: Vec<_> = self.direct.iter().map(|&v| C::new(v, 0.)).collect();
            for mode in &self.modes {
                let (scale, d, w) = mode.coefficients();
                let a = C::new(d, TAU * f * scale);
                let (real, imag) = if mode.pole.im == 0. {
                    (C::new(d, 0.) / a, C::default())
                } else {
                    let det = a * a + C::new(w * w, 0.);
                    (a * (2. * d) / det, C::new(2. * d * w, 0.) / det)
                };
                for (v, r) in response.iter_mut().zip(&mode.residue) {
                    *v += real * r.re - imag * r.im;
                }
            }
            if response
                .iter()
                .zip(self.scattering(f))
                .any(|(&a, b)| !a.is_finite() || !b.is_finite() || (a - b).abs() > 1e-10)
            {
                return Err(error(format!(
                    "lumped nport realization mismatch at {f:e} Hz"
                )));
            }
        }
        Ok(())
    }
}

impl CircuitBuilder {
    /// Stamp an autonomous tank using the same port convention as
    /// [Self::passive_nport]. The wave equations are now local in time.
    pub fn passive_nport_lumped(
        &mut self,
        ports: &[(Node, Node, f64)],
        model: Arc<PassiveModel>,
    ) -> Result<()> {
        if ports.len() != model.ports()
            || ports.iter().any(|&(p, n, r)| {
                !self.valid_port_pair(p, n) || !(r > 0. && r.is_finite() && r.recip().is_finite())
            })
        {
            return Err(error("invalid lumped nport connections or impedance"));
        }
        model.check_lumped_realization(&[0., model.sample_band.map_or(0., |(_, max)| max)])?;
        let count = self.lumped_states + ports.len() * model.pole_count();
        if count > 64 {
            return Err(error("lumped nports exceed 64 added states"));
        }
        self.lumped_states = count;
        let waves: Vec<_> = ports
            .iter()
            .map(|&(p, n, r)| {
                let g = detmath::sqrt(r).recip();
                self.scattering_port(p, n, r, 2. * g, g)
            })
            .collect();
        for (i, &out) in waves.iter().enumerate() {
            for (j, &input) in waves.iter().enumerate() {
                self.vccs(
                    out,
                    GROUND,
                    input,
                    GROUND,
                    model.direct[i * waves.len() + j],
                );
            }
        }
        for mode in &model.modes {
            let (scale, d, w) = mode.coefficients();
            for (j, &input) in waves.iter().enumerate() {
                let real = self.aux_unknown();
                self.capacitor(real, GROUND, scale);
                self.vccs(real, GROUND, real, input, d);
                let imag = (mode.pole.im != 0.).then(|| {
                    let imag = self.aux_unknown();
                    self.capacitor(imag, GROUND, scale);
                    self.vccs(imag, GROUND, imag, GROUND, d);
                    self.vccs(real, GROUND, imag, GROUND, w);
                    self.vccs(imag, GROUND, real, GROUND, -w);
                    imag
                });
                for (i, &out) in waves.iter().enumerate() {
                    let r = mode.residue[i * waves.len() + j];
                    if let Some(imag) = imag {
                        self.vccs(out, GROUND, real, GROUND, 2. * r.re);
                        self.vccs(out, GROUND, imag, GROUND, -2. * r.im);
                    } else {
                        self.vccs(out, GROUND, real, GROUND, r.re);
                    }
                }
            }
        }
        self.lumped_channels.push(Channel::new(waves, 1., model));
        Ok(())
    }
}

impl Circuit {
    pub(crate) fn check_lumped_band(&self, f0: f64, highest: f64) -> Result<()> {
        for channel in self.lumped_channels() {
            let Some((min, max)) = channel.measured_band() else {
                continue;
            };
            if f0 < min {
                return Err(error(format!(
                    "out-of-band lumped nport: fundamental {f0:e} Hz below Touchstone fmin {min:e} Hz"
                )));
            }
            if highest > max {
                return Err(error(format!(
                    "out-of-band lumped nport: {highest:e} Hz exceeds Touchstone fmax {max:e} Hz"
                )));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, Source};

    #[test]
    fn m49_conjugate_stamp_matches_enforced_scattering() -> Result<()> {
        // Unit reference impedances, unit incident wave at each port in
        // turn. The matched Norton drive is two amperes peak.
        let model = Arc::new(PassiveModel::from_modes(
            vec![0.; 2],
            vec![0.1, 0., 0., 0.2],
            vec![Mode {
                pole: C::new(-1., 8.),
                residue: vec![
                    C::new(0.1, 0.2),
                    C::new(0.2, -0.1),
                    C::new(-0.2, 0.1),
                    C::new(0.1, 0.),
                ],
            }],
        )?);
        let grid = [0., 0.3, 8. / TAU, 2., 10.];
        model.check_lumped_realization(&grid)?;
        for j in 0..2 {
            let mut b = CircuitBuilder::new();
            let nodes = [b.node("a"), b.node("b")];
            for &p in &nodes {
                b.resistor(p, GROUND, 1.);
            }
            b.named_current("drive", GROUND, nodes[j], Source::Dc(0.), C::new(2., 0.))?;
            b.passive_nport_lumped(&nodes.map(|p| (p, GROUND, 1.)), model.clone())?;
            let c = b.build()?;
            for point in c.map_ac_frequencies(&grid, None, 1, &Backend::Auto, |p| p)? {
                let s = model.scattering(point.frequency_hz);
                for (i, p) in nodes.iter().enumerate() {
                    let emitted = point.x[p.0] - C::new(f64::from(i == j), 0.);
                    assert!((emitted - s[i * 2 + j]).abs() < 1e-10);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn m49_state_budget_is_cumulative() -> Result<()> {
        let model = Arc::new(PassiveModel::from_modes(
            vec![0.; 2],
            vec![0.; 4],
            vec![Mode {
                pole: C::new(-1., 2.),
                residue: vec![C::new(0.1, 0.); 4],
            }],
        )?);
        let mut b = CircuitBuilder::new();
        let ports = [b.node("a"), b.node("b")].map(|p| (p, GROUND, 1.));
        for _ in 0..16 {
            b.passive_nport_lumped(&ports, model.clone())?;
        }
        assert!(b.passive_nport_lumped(&ports, model).is_err());
        Ok(())
    }
}
