//! Shared bias cell for the same-binary solve and throughput experiments.
use crate::{Assembler, Builder, Capacitor, Diode, GROUND, Mosfet, Register, Resistor};

pub trait Models:
    Assembler + Register<Resistor> + Register<Capacitor> + Register<Diode> + Register<Mosfet>
{
}
impl<A> Models for A where
    A: Assembler + Register<Resistor> + Register<Capacitor> + Register<Diode> + Register<Mosfet>
{
}

pub const PARAMS: [f64; 12] = [
    1200., 1800., 110., 800., 315., 1.4e-12, 2.0e-12, 7e-10, 1.2, 1.7e-3, 0.32, 2.2e-12,
];

/// Four physical returns, two capacitors, two junctions and a four-pin NMOS.
/// Share temperature and junction parameters across branch stamps.
pub fn cell<A: Models>(b: &mut Builder<A>, base: usize) {
    let [d, g, s, bulk] = [base, base + 1, base + 2, base + 3];
    let load = |i| Resistor {
        pins: [base + i, GROUND],
        resistance: i,
        kelvin: 4,
    };
    let junction = |pins| Diode {
        pins,
        saturation: 7,
        ideality: 8,
        kf: 2e-15,
        af: 1.2,
    };
    b.push(load(0));
    b.push(junction([d, s]));
    b.push(Capacitor {
        pins: [d, s],
        capacitance: 6,
        cubic: 0.6,
    });
    b.push(load(1));
    b.push(Mosfet {
        pins: [d, g, s, bulk],
        beta: 9,
        threshold: 10,
        cox: 11,
    });
    b.push(load(2));
    b.push(Capacitor {
        pins: [g, GROUND],
        capacitance: 5,
        cubic: 0.0,
    });
    b.push(junction([bulk, s]));
    b.push(load(3));
}
