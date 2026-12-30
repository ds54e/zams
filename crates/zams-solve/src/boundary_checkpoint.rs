//! Boundary devices at the accepted ZAMSCKP endpoint. Static definitions
//! come from the fingerprint-checked destination. Only their memory travels.
use super::*;
use crate::disk_io::{invalid, Decoder, Encoder};

impl PortableCheckpoint {
    pub(super) fn encode_boundary(
        &self,
        w: &mut Encoder,
        ports: &[crate::circuit::NortonPort],
    ) -> Result<()> {
        for d in self.drivers.iter() {
            d.encode_ramp(w);
        }
        for g in self.guards.iter() {
            g.encode(w);
        }
        for t in self.transitions.iter() {
            t.encode(w)?;
        }
        for ((n, drive), port) in self.norton.iter().zip(self.norton_drives.iter()).zip(ports) {
            if let Some(c) = port.fixed_cap {
                w.float(c);
            }
            let (g, j) = drive.target;
            for v in [g, j, n.v_pub, n.i_pub, n.charge] {
                w.float(v);
            }
            w.flag(n.rounds.is_some());
            if let Some((at, count)) = n.rounds {
                w.time(at);
                w.word(count.into());
            }
        }
        w.word(self.reports.len() as u64);
        for &((part, domain), report) in self.reports.iter() {
            w.word(part.into());
            w.word(domain.into());
            report.encode(w);
        }
        let c = self.conservation;
        w.word(c.intervals);
        for v in [c.r_v, c.r_i, c.r_q, c.r_e] {
            w.float(v);
        }
        for (port, n) in ports.iter().zip(self.norton.iter()) {
            if !port.levels.is_empty() {
                w.word(n.band as u64);
            }
            if port.slope.is_some() {
                // Tags 0 and 1 retain the original absent/present encoding.
                w.0.push(match n.replayed_slope {
                    Some(replay) if replay.tolerance.is_some() => 4,
                    Some(_) => 3,
                    None => u8::from(n.slope_above.is_some()),
                });
                if let Some(above) = n.slope_above {
                    w.flag(above);
                }
                if let Some(replay) = n.replayed_slope {
                    w.float(replay.rate);
                    if let Some(tolerance) = replay.tolerance {
                        w.float(tolerance);
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn decode_boundary(
        &mut self,
        bytes: &[u8],
        ports: &[crate::circuit::NortonPort],
        ramps: &mut Decoder,
    ) -> Result<()> {
        let mut r = Decoder(bytes);
        for d in Arc::make_mut(&mut self.drivers) {
            d.decode_ramp(&mut r)?;
        }
        for g in Arc::make_mut(&mut self.guards) {
            *g = GuardMemory::decode(&mut r)?;
        }
        for t in Arc::make_mut(&mut self.transitions) {
            t.decode(&mut r)?;
        }
        for ((n, drive), port) in Arc::make_mut(&mut self.norton)
            .iter_mut()
            .zip(Arc::make_mut(&mut self.norton_drives))
            .zip(ports)
        {
            if let Some(c) = port.fixed_cap {
                if r.float()?.to_bits() != c.to_bits() {
                    return Err(invalid());
                }
            }
            let target = crate::circuit::canonical_norton_drive(r.float()?, r.float()?)?;
            *drive = if port.transition > 0. {
                let start = ramps.nonnegative()?;
                let from = crate::circuit::canonical_norton_drive(ramps.float()?, ramps.float()?)?;
                if start > self.time {
                    return Err(invalid());
                }
                crate::NortonRamp::new(start, port.transition, from, target)?
            } else {
                crate::NortonRamp::constant(target)
            };
            n.v_pub = r.finite()?;
            n.i_pub = r.finite()?;
            n.charge = r.finite()?;
            n.rounds = if r.flag()? {
                let at = r.time()?;
                let rounds = r.word()?;
                if !(1..=8).contains(&rounds) {
                    return Err(invalid());
                }
                Some((at, rounds as u8))
            } else {
                None
            };
        }
        self.reports = (0..r.count(136)?)
            .map(|_| Ok(((r.id()?, r.id()?), PortReport::decode(&mut r)?)))
            .collect::<Result<_>>()?;
        self.conservation = crate::Conservation {
            intervals: r.word()?,
            r_v: r.finite()?,
            r_i: r.finite()?,
            r_q: r.finite()?,
            r_e: r.finite()?,
        };
        for (port, n) in ports.iter().zip(Arc::make_mut(&mut self.norton)) {
            if !port.levels.is_empty() {
                n.band = r.size()?;
                if n.band > port.levels.len() {
                    return Err(invalid());
                }
            }
            if port.slope.is_some() {
                let tag =
                    r.0.split_off_first()
                        .copied()
                        .filter(|&t| t <= 4)
                        .ok_or_else(invalid)?;
                n.slope_above = (tag != 0).then(|| r.flag()).transpose()?;
                // Tag 2 has no rate to justify a hold. Tag 3 has only the rate.
                n.replayed_slope = if tag >= 3 {
                    Some(ReplayedSlope {
                        rate: r.finite()?,
                        tolerance: (tag == 4).then(|| r.nonnegative()).transpose()?,
                    })
                } else {
                    None
                };
            }
        }
        if !r.0.is_empty() {
            return Err(invalid());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replayed_slope_round_trips_with_the_incoming_rate() -> Result<()> {
        let mut c = crate::CircuitBuilder::new();
        let pad = c.node("pad");
        c.resistor(pad, crate::GROUND, 1000.);
        c.capacitor(pad, crate::GROUND, 1e-11);
        let id = c.norton_port(pad, 1., f64::MAX, 0.)?;
        c.set_norton_observer(
            id,
            crate::GROUND,
            vec![],
            crate::NortonDirection::Both,
            Some(3e7),
        )?;
        let mut sim = Simulator::new(c.build()?, Config::default(), vec![], true)?;
        for (above, rate, tolerance) in [
            (true, 2.99e7, Some(8e5)),
            (false, 3.01e7, Some(8e5)),
            (true, 2.99e7, None),
        ] {
            sim.norton[id.0].slope_above = Some(above);
            let replay = ReplayedSlope { rate, tolerance };
            sim.norton[id.0].replayed_slope = Some(replay);
            let image = sim.save_bridge_group()?;
            sim.norton[id.0].slope_above = None;
            sim.norton[id.0].replayed_slope = None;
            sim.restore_bridge_group(&image, &mut Decoder(&[]))?;
            assert_eq!(sim.norton[id.0].slope_above, Some(above));
            assert_eq!(sim.norton[id.0].replayed_slope, Some(replay));
            assert_eq!(sim.save_bridge_group()?, image);
        }
        Ok(())
    }

    #[test]
    fn transition_origin_round_trips_signed_zero_and_rejects_nonfinite_values() -> Result<()> {
        let fresh = || Transition::new(Node(0), 1., 0., 4., 8.);
        let mut ramp = fresh();
        ramp.drive(0., -0., 0.01, true, None)?;
        ramp.drive(1., 1., 0.01, false, None)?;
        let mut bytes = Encoder(Vec::new());
        ramp.encode(&mut bytes)?;
        let mut fields = Decoder(&bytes.0);
        assert_eq!(fields.float()?, 1.);
        assert_eq!(fields.float()?.to_bits(), (-0.0_f64).to_bits());

        let mut restored = fresh();
        restored.decode(&mut Decoder(&bytes.0))?;
        let mut encoded = Encoder(Vec::new());
        restored.encode(&mut encoded)?;
        assert_eq!(encoded.0, bytes.0);

        for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            bytes.0[8..16].copy_from_slice(&invalid.to_le_bytes());
            assert!(fresh().decode(&mut Decoder(&bytes.0)).is_err());
        }
        Ok(())
    }

    #[test]
    fn ramp_time_and_conductances_must_be_finite_and_nonnegative() {
        let mut driver = SsL2e::new(
            Node(0),
            Node(1),
            crate::GROUND,
            10.,
            crate::api::Coupling::Pin4,
        );
        for field in 0..5 {
            for invalid in [-1., f64::NAN, f64::INFINITY] {
                let mut bytes = Encoder(Vec::new());
                bytes.flag(true);
                for i in 0..5 {
                    bytes.float(if i == field { invalid } else { 1. });
                }
                assert!(driver.decode_ramp(&mut Decoder(&bytes.0)).is_err());
            }
        }
    }
}
