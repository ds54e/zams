//! Native counterparts of the scalar drivers in zams_ee_pkg.
use super::AnalogSolverBridge;
use crate::{
    api::{AmsValue, BoundaryChange},
    circuit::canonical_norton_drive,
    error, Logic, Result,
};

/// One contribution to an EEnet. Positive current flows into the pad.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EEDriver {
    HiZ,
    Host(f64),
    Thevenin { v: f64, r: f64 },
    Current(f64),
}

impl EEDriver {
    /// Receive the last delivered pad voltage as the sole host contribution.
    /// Before the first delivery there is no host sample. Use readback because
    /// the published Norton J also includes the port's terminal current.
    pub fn receive(bridge: &AnalogSolverBridge, part: u32, slot: u32) -> Result<Option<Self>> {
        Ok(bridge
            .norton_port_readback(part, slot)?
            .map(|(v, _)| Self::Host(v)))
    }

    /// Like ee_thv, a disabled driver ignores even invalid analog inputs.
    pub fn thv(enable: Logic, v: f64, r: f64) -> Result<Self> {
        Self::enabled(enable, Self::Thevenin { v, r })
    }

    pub fn isrc(enable: Logic, i: f64) -> Result<Self> {
        Self::enabled(enable, Self::Current(i))
    }

    fn enabled(enable: Logic, active: Self) -> Result<Self> {
        match enable {
            Logic::Low => Ok(Self::HiZ),
            Logic::High => Ok(active),
            Logic::X | Logic::Z => Err(error("EEnet requires a known enable")),
        }
    }
}

/// Settled pad voltage and the DUT-only Norton pair (S, A).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EEnet {
    pub v: f64,
    pub g: f64,
    pub j: f64,
}

impl EEnet {
    /// Resolve exactly one host voltage and any number of DUT drivers.
    pub fn resolve(drivers: &[EEDriver]) -> Result<Self> {
        let mut host = None;
        let mut g = Vec::new();
        let mut j = Vec::new();
        for &driver in drivers {
            match driver {
                EEDriver::HiZ => {}
                EEDriver::Host(v) => {
                    if !v.is_finite() || host.replace(v).is_some() {
                        return Err(error("invalid or duplicate EEnet host"));
                    }
                }
                EEDriver::Thevenin { v, r } => {
                    if !r.is_finite() || r <= 0. {
                        return Err(error("EEnet requires finite positive resistance"));
                    }
                    let (conductance, current) = canonical_norton_drive(r.recip(), v / r)?;
                    g.push(conductance);
                    j.push(current);
                }
                EEDriver::Current(i) => {
                    if !i.is_finite() {
                        return Err(error("nonfinite EEnet current"));
                    }
                    j.push(i);
                }
            }
        }
        let v = host.ok_or_else(|| error("missing EEnet host"))?;
        let (g, j) = canonical_norton_drive(ee_sum(g), ee_sum(j))?;
        Ok(Self { v, g, j })
    }

    /// Net current injected by the DUT at the received voltage, in amperes.
    pub fn injected_current(self) -> Result<f64> {
        let i = self.j - self.g * self.v;
        if !i.is_finite() {
            return Err(error("nonfinite EEnet injected current"));
        }
        Ok(AmsValue::canonical_f64(i))
    }

    /// Build a simultaneous boundary edit for a bound Norton slot.
    pub fn change(self, slot: u32) -> BoundaryChange {
        BoundaryChange {
            slot,
            value: self.drive(),
            strength: vec![],
            forced_bits: vec![],
        }
    }

    /// The host supplies feedback only and must never drive itself.
    pub fn drive(self) -> AmsValue {
        AmsValue::norton(self.g, self.j)
    }
}

// Match ee_sum independently for G and J. Take the largest magnitude
// first (negative first on ties), then apply Neumaier compensation.
fn ee_sum(mut terms: Vec<f64>) -> f64 {
    terms.sort_unstable_by(|a, b| b.abs().total_cmp(&a.abs()).then_with(|| a.total_cmp(b)));
    let (mut sum, mut correction) = (0_f64, 0.);
    for x in terms {
        let next = sum + x;
        correction += if sum.abs() >= x.abs() {
            (sum - next) + x
        } else {
            (x - next) + sum
        };
        sum = next;
    }
    sum + correction
}

#[cfg(test)]
mod tests {
    use super::*;
    use EEDriver::*;

    #[test]
    fn host_is_feedback_and_disabled_drivers_release() -> Result<()> {
        let off = EEDriver::thv(Logic::Low, f64::NAN, 0.)?;
        let idle = EEDriver::isrc(Logic::Low, f64::INFINITY)?;
        assert_eq!(
            EEnet::resolve(&[Host(2.), off, idle])?.drive(),
            AmsValue::norton(0., 0.)
        );
        let pad = EEnet::resolve(&[
            EEDriver::thv(Logic::High, 4., 2.)?,
            Host(0.75),
            EEDriver::isrc(Logic::High, -0.5)?,
            Thevenin { v: -1., r: 4. },
        ])?;
        assert_eq!(pad.v, 0.75);
        assert_eq!(pad.drive(), AmsValue::norton(0.75, 1.25));
        Ok(())
    }

    #[test]
    fn native_driver_and_receiver_round_trip_on_a_loaded_pad() -> Result<()> {
        use crate::{api::*, CircuitBuilder, Config, Simulator, GROUND};

        let mut builder = CircuitBuilder::new();
        let node = builder.node("pad");
        builder.resistor(node, GROUND, 1000.);
        let port = builder.norton_port(node, 2., 1e-6, 0.)?;
        let sim = Simulator::new(builder.build()?, Config::default(), vec![], true)?;
        let mut bridge = AnalogSolverBridge::new(sim, 1e-12, 4)?;
        let slot = 7;
        bridge.bind_norton_port(
            0,
            slot,
            port,
            AmsDriverHandle {
                net: AmsSignalId(7),
                ordinal: 0,
            },
        )?;
        assert!(EEDriver::receive(&bridge, 0, slot)?.is_none());
        assert!(EEDriver::receive(&bridge, 0, slot + 1).is_err());
        bridge.open(SvTick(0))?;
        let receive = |b: &AnalogSolverBridge| -> Result<EEDriver> {
            EEDriver::receive(b, 0, slot)?.ok_or_else(|| error("missing pad sample"))
        };
        let source = EEDriver::thv(Logic::High, 2., 1000.)?;
        let initial = EEnet::resolve(&[receive(&bridge)?, source])?;
        assert_eq!(initial.v, 0.);
        bridge.settle(PhysTime(0), 1, &[initial.change(slot)])?;
        let loaded = EEnet::resolve(&[receive(&bridge)?, source])?;
        assert!((loaded.v - 1.).abs() < 1e-8);
        assert!((loaded.injected_current()? - 1e-3).abs() < 1e-11);
        assert_eq!(loaded.drive(), initial.drive());

        let release = EEnet::resolve(&[receive(&bridge)?, HiZ])?;
        bridge.settle(PhysTime(0), 2, &[release.change(slot)])?;
        assert_eq!(receive(&bridge)?, Host(0.));
        Ok(())
    }

    #[test]
    fn sv_canary_is_order_independent() -> Result<()> {
        let mut drivers = [
            Host(3.),
            EEDriver::thv(Logic::High, 2., 4.)?,
            EEDriver::thv(Logic::Low, 1., 0.)?,
            Current(-0.5),
            Current(1e-12),
            Current(1e16),
            Current(-1e16),
        ];
        for _ in 0..drivers.len() {
            drivers.rotate_left(1);
            let pad = EEnet::resolve(&drivers)?;
            assert_eq!((pad.v, pad.g, pad.j), (3., 0.25, 1e-12));
        }
        Ok(())
    }

    #[test]
    fn invalid_drivers_and_overflow_fail_resolution() {
        for enable in [Logic::X, Logic::Z] {
            assert!(EEDriver::thv(enable, 1., 1.).is_err());
            assert!(EEDriver::isrc(enable, 1.).is_err());
        }
        assert!(EEnet::resolve(&[HiZ]).is_err());
        assert!(EEnet::resolve(&[Host(f64::NAN)]).is_err());
        for bad in [
            Host(1.),
            Current(f64::NAN),
            Thevenin {
                v: f64::INFINITY,
                r: 1.,
            },
        ] {
            assert!(EEnet::resolve(&[Host(1.), bad]).is_err());
        }
        for r in [0., -1., f64::INFINITY, f64::NAN, f64::from_bits(1)] {
            assert!(EEnet::resolve(&[Host(1.), Thevenin { v: 1., r }]).is_err());
        }
        assert!(EEnet::resolve(&[Host(1.), Current(f64::MAX), Current(f64::MAX)]).is_err());
    }
}
