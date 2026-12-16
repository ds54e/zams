//! Measured two-terminal Q(V,T) and R(V,T) tables at a fixed device temperature.
use super::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
use crate::{error, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Quantity {
    Charge,
    Resistance,
}

/// A bilinearly interpolated two-terminal passive element. Rows are temperatures
/// in kelvin and columns are branch voltages V(p)-V(n), both in ascending order.
/// Tables hold charge in coulombs or resistance in ohms. Temperature is clamped
/// to its measured range and interpolated once during construction.
#[derive(Clone, Debug)]
pub struct TabulatedPassive {
    nodes: [Node; 2],
    quantity: Quantity,
    temperature: f64,
    voltage: Vec<f64>,
    values: Vec<f64>,
    slopes: Vec<f64>,
}

impl TabulatedPassive {
    /// Q must be nondecreasing with voltage. Outside the table, extend Q
    /// using the nearest differential capacitance.
    pub fn capacitor(
        nodes: [Node; 2],
        temperature: f64,
        voltages: &[f64],
        temperatures: &[f64],
        charges: &[f64],
    ) -> Result<Self> {
        Self::new(
            nodes,
            Quantity::Charge,
            temperature,
            voltages,
            temperatures,
            charges,
        )
    }

    /// R must be positive. Outside the measured voltage range, hold R fixed.
    pub fn resistor(
        nodes: [Node; 2],
        temperature: f64,
        voltages: &[f64],
        temperatures: &[f64],
        resistances: &[f64],
    ) -> Result<Self> {
        Self::new(
            nodes,
            Quantity::Resistance,
            temperature,
            voltages,
            temperatures,
            resistances,
        )
    }

    fn new(
        nodes: [Node; 2],
        quantity: Quantity,
        temperature: f64,
        voltages: &[f64],
        temperatures: &[f64],
        table: &[f64],
    ) -> Result<Self> {
        let ordered = |axis: &[f64]| {
            axis.iter().all(|x| x.is_finite())
                && axis
                    .windows(2)
                    .all(|p| p[1] > p[0] && (p[1] - p[0]).is_finite())
        };
        let n = voltages.len();
        if n < 2
            || temperatures.is_empty()
            || !ordered(voltages)
            || !ordered(temperatures)
            || temperatures[0] <= 0.
            || !temperature.is_finite()
            || temperature <= 0.
            || n.checked_mul(temperatures.len()) != Some(table.len())
        {
            return Err(error(
                "invalid passive table axes, dimensions or temperature",
            ));
        }
        for row in table.chunks_exact(n) {
            if row.iter().any(|x| !x.is_finite())
                || match quantity {
                    Quantity::Resistance => row.iter().any(|&r| r <= 0.),
                    Quantity::Charge => row.windows(2).any(|q| q[1] < q[0]),
                }
            {
                return Err(error(
                    "invalid resistance or nonmonotone charge in passive table",
                ));
            }
        }
        let t = temperature.clamp(temperatures[0], temperatures[temperatures.len() - 1]);
        let lo = temperatures.partition_point(|&k| k <= t) - 1;
        let mut values = table[lo * n..(lo + 1) * n].to_vec();
        if t > temperatures[lo] {
            let fraction = (t - temperatures[lo]) / (temperatures[lo + 1] - temperatures[lo]);
            for (value, &high) in values.iter_mut().zip(&table[(lo + 1) * n..]) {
                let interpolated = (1. - fraction) * *value + fraction * high;
                *value = interpolated.clamp(value.min(high), value.max(high));
            }
        }
        let slopes: Vec<_> = values
            .windows(2)
            .zip(voltages.windows(2))
            .map(|(y, x)| (y[1] - y[0]) / (x[1] - x[0]))
            .collect();
        if slopes.iter().any(|s| !s.is_finite()) {
            return Err(error("nonfinite slope in passive table"));
        }
        Ok(Self {
            nodes,
            quantity,
            temperature,
            voltage: voltages.to_vec(),
            values,
            slopes,
        })
    }
    pub(crate) fn interpolate(&self, v: f64) -> (f64, f64) {
        let last = self.voltage.len() - 1;
        let i = self
            .voltage
            .partition_point(|&x| x <= v)
            .saturating_sub(1)
            .min(last - 1);
        let slope = self.slopes[i];
        // Anchor at the nearest endpoint when extrapolating; all knots reproduce
        // the tabulated value exactly. At interior knots use the right derivative.
        let anchor = if v >= self.voltage[last] { last } else { i };
        if self.quantity == Quantity::Resistance && (v < self.voltage[0] || v > self.voltage[last])
        {
            (self.values[anchor], 0.)
        } else if v == self.voltage[anchor] {
            // Adding a zero interpolation offset can erase a stored -0.0.
            (self.values[anchor], slope)
        } else {
            (
                slope.mul_add(v - self.voltage[anchor], self.values[anchor]),
                slope,
            )
        }
    }
}

impl DeviceEval for TabulatedPassive {
    fn allows_dc_prediction(&self) -> bool {
        // Within each linear R segment, d(V/R)/dV = (R - V R') / R².
        // Its numerator is constant. The extrapolated R is constant too.
        self.quantity == Quantity::Charge
            || self
                .slopes
                .iter()
                .enumerate()
                .all(|(i, slope)| (-slope).mul_add(self.voltage[i], self.values[i]) >= 0.)
    }
    fn charge_corners(&self, corners: &mut Vec<(Node, Node, f64)>) {
        let [p, n] = self.nodes;
        // Extrapolation continues the end slopes, so only interior knots matter.
        for (i, slopes) in self.slopes.windows(2).enumerate() {
            if slopes[0] != slopes[1] {
                corners.push((p, n, self.voltage[i + 1]));
            }
        }
    }
    fn outgoing_capacitance(&self, knee: f64, rising: bool) -> Option<f64> {
        let i = self.voltage.partition_point(|&v| v < knee);
        if self.quantity != Quantity::Charge
            || i == 0
            || i >= self.slopes.len()
            || self.voltage[i] != knee
        {
            return None;
        }
        Some(self.slopes[if rising { i } else { i - 1 }])
    }
    fn hb_voltage_regions(&self, knots: &mut Vec<f64>) -> Option<[Node; 2]> {
        knots.extend_from_slice(&self.voltage);
        Some(self.nodes)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut digest = crate::fingerprint::Digest::new();
        digest.bytes(match self.quantity {
            Quantity::Charge => b"TabulatedQ",
            Quantity::Resistance => b"TabulatedR",
        });
        digest.numbers(&[self.temperature]);
        digest.numbers(&self.voltage);
        digest.numbers(&self.values);
        Some(digest.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn white_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        if self.quantity == Quantity::Charge {
            return Ok(Vec::new());
        }
        let [p, n] = self.nodes;
        let (r, _) = self.interpolate(bias[0] - bias[1]);
        Ok(vec![(p, n, super::thermal_noise(self.temperature, r))])
    }
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn has_nonlinear_resist(&self) -> bool {
        self.quantity == Quantity::Resistance
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.quantity == Quantity::Charge
    }
    fn resist_entry(&self, _: usize, _: usize) -> bool {
        self.has_nonlinear_resist()
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        let v = point.x[0] - point.x[1];
        let (y, dy) = self.interpolate(v);
        match self.quantity {
            Quantity::Charge => out.pair(0., 0., y, dy),
            Quantity::Resistance => {
                let current = v / y;
                out.pair(current, (1. - current * dy) / y, 0., 0.);
            }
        }
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn stamp(device: &TabulatedPassive, v: f64) -> LocalStamp {
        let mut out = LocalStamp::default();
        device.evaluate(
            &EvalPoint {
                x: &[v, 0.],
                time: 0.,
                init_lim: false,
                enable_lim: false,
                tran: true,
            },
            &mut out,
        );
        out
    }
    #[test]
    fn interpolated_stamp_matches_charge_current_and_both_tangents() {
        let nodes = [Node(0), Node(1)];
        let volts = [-1., 0., 0.25, 1.];
        let temps = [280., 320.];
        let cap = TabulatedPassive::capacitor(
            nodes,
            300.,
            &volts,
            &temps,
            &[-2., 0., 0.25, 2.5, -4., 0., 0.75, 4.5],
        )
        .unwrap();
        let res = TabulatedPassive::resistor(
            nodes,
            300.,
            &volts,
            &temps,
            &[8., 10., 11., 14., 12., 14., 16., 22.],
        )
        .unwrap();
        for v in [-2., -0.5, 0.5, 2.] {
            let q = stamp(&cap, v);
            let r = stamp(&res, v);
            let expected_q = if v < 0. { 3. * v } else { 4. * v - 0.5 };
            let expected_r = if v < 0. {
                12. + 2. * v.max(-1.)
            } else {
                12. + 6. * v.min(1.)
            };
            assert_eq!(q.q, [expected_q, -expected_q]);
            let capacitance = if v < 0. { 3. } else { 4. };
            assert_eq!(q.jq[0], capacitance);
            assert_eq!(r.f, [v / expected_r, -v / expected_r]);
            for (d, reactive) in [(&cap, true), (&res, false)] {
                let (plus, minus) = (stamp(d, v + 1e-6), stamp(d, v - 1e-6));
                let (high, low, j) = if reactive {
                    (plus.q[0], minus.q[0], &q.jq)
                } else {
                    (plus.f[0], minus.f[0], &r.jf)
                };
                assert!(((high - low) / 2e-6 - j[0]).abs() < 1e-8);
                assert_eq!(&[j[0], -j[0], -j[0], j[0]], j.as_slice());
            }
        }
        let mut builder = crate::CircuitBuilder::new();
        let p = builder.node("p");
        let n = builder.node("n");
        let source = builder.voltage(p, n, crate::Source::Dc(0.5));
        builder.voltage(n, crate::GROUND, crate::Source::Dc(1.));
        builder.device(Box::new(cap));
        builder.device(Box::new(res));
        let circuit = builder.build().unwrap();
        let x = circuit.dc(0., &crate::linear::Backend::Sparse).unwrap();
        assert!((x[source.0] + 0.5 / 15.).abs() < 1e-12);
        assert_eq!(&circuit.charges(&x).unwrap()[..2], &[1.5, -1.5]);
    }
    #[test]
    fn outgoing_tangent_keeps_the_signed_knot_charge() -> Result<()> {
        let device = TabulatedPassive::capacitor(
            [Node(0), Node(1)],
            300.,
            &[-1., 0., 1.],
            &[300.],
            &[-2., -0., 3.],
        )?;
        for (rising, slope) in [(false, 2.), (true, 3.)] {
            assert_eq!(device.outgoing_capacitance(-0., rising), Some(slope));
            let stamp = stamp(&device, 0.);
            assert_eq!(stamp.q[0].to_bits(), (-0.0_f64).to_bits());
            assert_eq!(stamp.jq[0], 3.);
        }
        Ok(())
    }

    #[test]
    fn table_knots_and_temperature_endpoints_reproduce_measurements() {
        let nodes = [Node(0), Node(1)];
        for (temperature, expected) in [(250., 2.), (280., 2.), (300., 3.), (320., 4.), (400., 4.)]
        {
            let device = TabulatedPassive::capacitor(
                nodes,
                temperature,
                &[0., 0.5, 1.],
                &[280., 320.],
                &[0., 2., 8., 0., 4., 10.],
            )
            .unwrap();
            assert_eq!(stamp(&device, 0.5).q, [expected, -expected]);
        }
    }
    #[test]
    fn noise_uses_resistance_at_bias_and_device_temperature() -> Result<()> {
        use crate::{linear::Backend, CircuitBuilder, Source, GROUND};
        let mut builder = CircuitBuilder::new();
        let n = builder.node("out");
        // At 1 V the table gives R=100 ohm and dI/dV=0.005 S.
        builder.device(Box::new(TabulatedPassive::resistor(
            [n, GROUND],
            350.,
            &[0., 2.],
            &[350.],
            &[50., 150.],
        )?));
        builder.named_current("itest", GROUND, n, Source::Dc(0.01), Default::default())?;
        let c = builder.build()?;
        let point = c.noise_sweep(&[1e3], (n, GROUND), "itest", &Backend::Auto)?[0];
        let expected = 4. * 1.380649e-23 * 350. / 100.;
        assert!((point.input_psd / expected - 1.).abs() < 1e-6);
        assert!((point.output_psd / (expected * 200_f64.powi(2)) - 1.).abs() < 1e-6);
        Ok(())
    }

    #[test]
    fn rejects_unphysical_or_malformed_tables() {
        let nodes = [Node(0), Node(1)];
        for bad in [vec![1., 0.], vec![1., f64::NAN], vec![1.]] {
            assert!(TabulatedPassive::capacitor(nodes, 300., &[0., 1.], &[300.], &bad).is_err());
        }
        assert!(TabulatedPassive::resistor(nodes, 300., &[0., 1.], &[300.], &[1., 0.]).is_err());
        assert!(TabulatedPassive::resistor(nodes, 300., &[1., 1.], &[300.], &[1., 2.]).is_err());
    }
}
