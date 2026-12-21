//! Keep the original fully qualified regression test names.
mod tests {
    use crate::{api::AmsValue, error, AnalogSolverBridge, Logic, NortonDriver, NortonNet, Result};
    use NortonDriver::*;

    #[test]
    fn host_is_feedback_and_disabled_drivers_release() -> Result<()> {
        let off = NortonDriver::thv(Logic::Low, f64::NAN, 0.)?;
        let idle = NortonDriver::isrc(Logic::Low, f64::INFINITY)?;
        assert_eq!(
            NortonNet::resolve(&[Host(2.), off, idle])?.drive(),
            AmsValue::norton(0., 0.)
        );
        let pad = NortonNet::resolve(&[
            NortonDriver::thv(Logic::High, 4., 2.)?,
            Host(0.75),
            NortonDriver::isrc(Logic::High, -0.5)?,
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
        assert!(NortonDriver::receive(&bridge, 0, slot)?.is_none());
        assert!(NortonDriver::receive(&bridge, 0, slot + 1).is_err());
        bridge.open(SvTick(0))?;
        let receive = |b: &AnalogSolverBridge| -> Result<NortonDriver> {
            NortonDriver::receive(b, 0, slot)?.ok_or_else(|| error("missing pad sample"))
        };
        let source = NortonDriver::thv(Logic::High, 2., 1000.)?;
        let initial = NortonNet::resolve(&[receive(&bridge)?, source])?;
        assert_eq!(initial.v, 0.);
        bridge.settle(PhysTime(0), 1, &[initial.change(slot)])?;
        let loaded = NortonNet::resolve(&[receive(&bridge)?, source])?;
        assert!((loaded.v - 1.).abs() < 1e-8);
        assert!((loaded.injected_current()? - 1e-3).abs() < 1e-11);
        assert_eq!(loaded.drive(), initial.drive());

        let release = NortonNet::resolve(&[receive(&bridge)?, HiZ])?;
        bridge.settle(PhysTime(0), 2, &[release.change(slot)])?;
        assert_eq!(receive(&bridge)?, Host(0.));
        Ok(())
    }

    #[test]
    fn sv_canary_is_order_independent() -> Result<()> {
        let mut drivers = [
            Host(3.),
            NortonDriver::thv(Logic::High, 2., 4.)?,
            NortonDriver::thv(Logic::Low, 1., 0.)?,
            Current(-0.5),
            Current(1e-12),
            Current(1e16),
            Current(-1e16),
        ];
        for _ in 0..drivers.len() {
            drivers.rotate_left(1);
            let pad = NortonNet::resolve(&drivers)?;
            assert_eq!((pad.v, pad.g, pad.j), (3., 0.25, 1e-12));
        }
        Ok(())
    }

    #[test]
    fn invalid_drivers_and_overflow_fail_resolution() {
        for enable in [Logic::X, Logic::Z] {
            assert!(NortonDriver::thv(enable, 1., 1.).is_err());
            assert!(NortonDriver::isrc(enable, 1.).is_err());
        }
        assert!(NortonNet::resolve(&[HiZ]).is_err());
        assert!(NortonNet::resolve(&[Host(f64::NAN)]).is_err());
        for bad in [
            Host(1.),
            Current(f64::NAN),
            Thevenin {
                v: f64::INFINITY,
                r: 1.,
            },
        ] {
            assert!(NortonNet::resolve(&[Host(1.), bad]).is_err());
        }
        for r in [0., -1., f64::INFINITY, f64::NAN, f64::from_bits(1)] {
            assert!(NortonNet::resolve(&[Host(1.), Thevenin { v: 1., r }]).is_err());
        }
        assert!(NortonNet::resolve(&[Host(1.), Current(f64::MAX), Current(f64::MAX)]).is_err());
    }
}
