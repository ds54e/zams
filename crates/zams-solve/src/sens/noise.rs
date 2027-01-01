//! One-sided PSD adjoints for independent built-in sources.
use super::*;
use crate::detmath;
use std::collections::HashMap;

fn inject(rhs: &mut [Z], (p, n): Pair, z: Z) {
    if p != GROUND {
        rhs[p.0] += z;
    }
    if n != GROUND {
        rhs[n.0] -= z;
    }
}

impl Circuit {
    // At a short the density vanishes. Its right derivative still drives
    // the KVL row with 4 kT times the card-to-branch resistance scale.
    pub(in crate::circuit) fn short_noise_partial(&self, i: usize, scale: f64) -> (Node, f64) {
        let row = self.residual_row(self.core.resistor_branches[&i]);
        if self
            .core
            .resistor_models
            .get(&i)
            .is_some_and(|m| !m.enabled)
        {
            return (row, 0.);
        }
        let kelvin = self
            .core
            .resistor_temperatures
            .get(&i)
            .copied()
            .unwrap_or(self.core.temperature);
        (row, crate::device::thermal_noise(kelvin, 1.) * scale)
    }

    /// Output PSD and absolute derivatives per flattened card unit. With a
    /// reference source the objective is the input-referred PSD. Values and
    /// derivatives are real (imaginary parts of the table are zero).
    pub fn noise_sensitivity(
        &self,
        frequencies: &[f64],
        output: Pair,
        reference: Option<&str>,
        backend: &Backend,
    ) -> Result<SensitivityTable> {
        self.check_channels("noise-sens")?;
        self.check_ac_sensitivity_devices()?;
        self.check_full_sensitivity()?;
        if self.core.resistor_models.values().any(|m| m.kf != 0.) {
            return Err(error("noise gradients do not support resistor flicker"));
        }
        self.validate_noise_sweep(frequencies, 1)?;
        if self.traits().osdi || !self.switches.is_empty() {
            return Err(error("noise gradients require independent built-in sources without switches, channels or OSDI"));
        }
        if output.0 == output.1 {
            return Err(error("noise output nodes must be distinct"));
        }
        let selector: Vec<_> = self
            .sens_selector(output)?
            .into_iter()
            .map(|v| Z::new(v, 0.))
            .collect();
        let input = reference.map(|s| self.drive_rows(s)).transpose()?;
        self.with_lti(backend, |c, bias, matrix| {
            let parts = c.sens_partials(bias, true)?;
            let index: HashMap<_, _> = parts
                .labels
                .iter()
                .enumerate()
                .map(|(i, (key, _))| (key.as_str(), i))
                .collect();
            if index.len() != parts.labels.len() {
                return Err(error("ambiguous noise parameter name"));
            }
            let dc = AdjointLu::factor(&c.jacobians(0., bias)?.0)?;
            let mut sources = c.noise_at_bias(bias, None)?;
            let expected = c.core.resistors.len()
                + c.core.diodes.len()
                + c.mos1_devices()
                    .map(|m| 1 + usize::from(m.kf != 0.))
                    .sum::<usize>();
            if sources.len() != expected {
                return Err(error("missing noise density derivative for device"));
            }
            sources.extend(c.port_noise().map(|(_, source)| source));

            let points = matrix.parallel_sweep(frequencies, 1, |hz, lu, work| {
                // h = A^-T e. For P = sum S_i |b_i^T h|², accumulate
                // x = A^-1 sum 2 S_i b_i conj(b_i^T h). Then the transfer
                // contribution is Re(-h^T dA x), with no conjugation on h.
                let mut h = selector.clone();
                lu.solve_transpose(&mut h, work);
                let mut x = vec![Z::default(); h.len()];
                let mut psd = 0.;
                for source in &sources {
                    let rows = (source.p, source.n);
                    let transfer = difference(&h, rows);
                    let density = source.density(hz)?;
                    psd += transfer.norm2() * density;
                    inject(&mut x, rows, transfer.conj() * (2. * density));
                }
                let mut scale = 1.;
                if let Some(rows) = input {
                    let gain = difference(&h, rows);
                    scale = 1. / gain.norm2();
                    if !scale.is_finite() || scale <= 0. {
                        return Err(error("undefined noise referral at zero or non-finite gain"));
                    }
                    psd *= scale;
                    inject(&mut x, rows, gain.conj() * (-2. * psd));
                }
                lu.solve(&mut x, work);
                if h.iter().chain(&x).any(|z| !z.is_finite()) {
                    return Err(error("non-finite noise adjoint solve"));
                }
                let mut grad = vec![Z::default(); h.len()];
                c.ac_bias_gradient(bias, &x, &h, hz, &mut grad)?;
                let mut derivatives = vec![Z::default(); parts.labels.len()];
                let weight = |p, n| difference(&h, (c.residual_row(p), c.residual_row(n))).norm2();
                for port in &c.core.sens_devices.ports {
                    let j = index[format!("{}.z0", port.name).as_str()];
                    derivatives[j].re +=
                        weight(port.row, GROUND) * crate::device::thermal_noise(port.kelvin, 1.);
                }
                // Include changes to the strength of the noise generators
                // themselves, both direct and through their operating point.
                let mut diode_weight = Vec::new();
                for d in &c.core.diodes {
                    let (_, i, g) = d.operating_point(bias);
                    let w = weight(d.p, d.n);
                    if i == 0. && w != 0. {
                        return Err(error("non-differentiable shot noise at zero diode current"));
                    }
                    let flicker = if d.kf == 0. || i == 0. {
                        0.
                    } else {
                        d.kf * d.af * detmath::pow(i.abs(), d.af - 1.) / hz
                    };
                    let slope = w * i.signum() * (crate::device::shot_noise(1.) + flicker);
                    inject(&mut grad, (d.p, d.n), Z::new(slope * g, 0.));
                    diode_weight.push(slope);
                }
                for (name, device) in &c.core.sens_devices {
                    match device {
                        Device::Resistor(i, 0., scale) => {
                            let (row, slope) = c.short_noise_partial(*i, *scale);
                            let j = index[name.as_str()];
                            derivatives[j].re += h[row.0].power().weighted(slope).value();
                        }
                        Device::Resistor(i, ..) | Device::DiodeSeries(i, _) => {
                            let (p, n, s) = c.resistor_noise(*i);
                            let sign = if c.core.resistor_branches.contains_key(i) {
                                1.
                            } else {
                                -1.
                            };
                            let j = index[name.as_str()];
                            derivatives[j].re += sign * weight(p, n) * s / parts.labels[j].1;
                        }
                        Device::Diode { index: i, cap } => {
                            let d = &c.core.diodes[*i];
                            let v = voltage(bias, d.p) - voltage(bias, d.n);
                            for (axis, _, partial) in diode_partials(d, v, *cap) {
                                let key = format!("{name}.{axis}");
                                derivatives[index[key.as_str()]].re -=
                                    diode_weight[*i] * partial.rhs;
                            }
                        }
                        Device::Mos1(m, gate, ..) => {
                            let local = m.terminals.map(|node| voltage(bias, node));
                            let (dx, dp) =
                                m.noise_partials(&local, hz, gate.as_ref().map(|g| &g.oxide))?;
                            let w = weight(m.terminals[0], m.terminals[2]);
                            for (node, v) in m.terminals.into_iter().zip(dx) {
                                if node != GROUND {
                                    grad[node.0].re += w * v;
                                }
                            }
                            for (axis, v) in dp {
                                let key = format!("{name}.{axis}");
                                derivatives[index[key.as_str()]].re += w * v;
                            }
                        }
                        _ => {}
                    }
                }
                let mut dual: Vec<_> = grad.iter().map(|z| z.re).collect();
                dc.solve_transpose(&mut dual, &mut Vec::new())?;
                for stamp in &parts.stamps {
                    let (p, n) = stamp.rows;
                    let shift = stamp.dc.weighted(voltage(&dual, p) - voltage(&dual, n));
                    derivatives[stamp.param].re += stamp.ac_matrix(&h, &x, hz).re + shift;
                }
                for d in &mut derivatives {
                    d.re *= scale;
                }
                point(Some(hz), Z::new(psd, 0.), derivatives)
            })?;
            Ok(SensitivityTable {
                parameters: parts.labels,
                points,
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{device::BOLTZMANN, parse_netlist};

    #[test]
    fn jumper_noise_matches_the_series_divider_limit() -> Result<()> {
        let c = parse_netlist(".param rj=0\nV1 a 0 AC 1\nR1 a b 1k\nRJ b o {rj}\nR2 o 0 3k")?;
        let out = (c.node("o").unwrap(), GROUND);
        let thermal = 4. * BOLTZMANN * 300.15;
        // With R = R1 + RJ, S_out / 4kT = R || R2 and S_in / 4kT = R + R²/R2.
        for (reference, psd, series, shunt) in [
            (None, 750., 9. / 16., 1. / 16.),
            (Some("v1"), 4000. / 3., 5. / 3., -1. / 9.),
        ] {
            let run = |threads| -> Result<_> {
                c.set_osdi_workers(threads);
                let table = c.noise_sensitivity(&[1e3], out, reference, &Backend::Auto)?;
                let point = &table.points[0];
                assert!((point.output.re / (thermal * psd) - 1.).abs() < 1e-14);
                for (name, value, slope) in
                    [("r1", 1e3, series), ("rj", 0., series), ("r2", 3e3, shunt)]
                {
                    let j = table.parameters.iter().position(|p| p.0 == name).unwrap();
                    assert_eq!(table.parameters[j].1, value);
                    let d = point.derivatives[j];
                    assert_eq!(d.im, 0.);
                    assert!(
                        (d.re / (thermal * slope) - 1.).abs() < 1e-14,
                        "{name}: {d:?}"
                    );
                }
                Ok(point
                    .derivatives
                    .iter()
                    .map(|d| d.re.to_bits())
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(4)?);
        }
        Ok(())
    }

    #[test]
    fn jumper_noise_uses_local_temperature_and_card_scale_unless_disabled() -> Result<()> {
        for (card, slope) in [
            ("0 temp=85 m=4", 4. * BOLTZMANN * 358.15 / 4.),
            ("quiet r=0", 0.),
        ] {
            let c = parse_netlist(&format!(
                "V1 a 0 AC 1\nRJ a o {card}\nR2 o 0 3k\n.model quiet R(isnoisy=0)"
            ))?;
            let out = (c.node("o").unwrap(), GROUND);
            let table = c.noise_sensitivity(&[1e3], out, None, &Backend::Sparse)?;
            let j = table.parameters.iter().position(|p| p.0 == "rj").unwrap();
            assert_eq!(table.points[0].output, Z::default());
            assert_eq!(table.points[0].derivatives[j], Z::new(slope, 0.));
        }
        Ok(())
    }
}
