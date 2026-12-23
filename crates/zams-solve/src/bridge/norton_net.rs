//! Native counterparts of the scalar drivers in `zams_norton_pkg`.
//!
//! At the net layer, [`NortonNet::resolve`] combines [`NortonDriver`] contributions
//! with one host voltage. At the solver layer, [`NortonNet::drive`] sends only
//! the DUT pair (G, J) via [`AmsValue::norton`] to the bound `norton_port`.
//! The solved voltage returns through [`NortonDriver::receive`] as feedback.
use super::AnalogSolverBridge;
use crate::{
    api::{AmsValue, BoundaryChange},
    circuit::canonical_norton_drive,
    error, Logic, Result,
};

/// One contribution to a NortonNet. Positive current flows into the pad.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NortonDriver {
    HiZ,
    Host(f64),
    Thevenin {
        v: f64,
        r: f64,
    },
    Current(f64),
    /// An absolute voltage or a fraction of the live supply span.
    Electrical {
        enable: Logic,
        v: f64,
        r: f64,
        c: f64,
        relative: bool,
    },
}

impl NortonDriver {
    /// Receive the last delivered pad voltage as the sole host contribution.
    /// Before the first delivery there is no host sample. Use readback because
    /// the published Norton J also includes the port's terminal current.
    pub fn receive(bridge: &AnalogSolverBridge, part: u32, slot: u32) -> Result<Option<Self>> {
        Ok(bridge
            .norton_port_readback(part, slot)?
            .map(|(v, _)| Self::Host(v)))
    }

    /// Like norton_thv, a disabled driver ignores even invalid analog inputs.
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
            Logic::X | Logic::Z => Err(error("NortonNet requires a known enable")),
        }
    }
}

/// Settled pad voltage and the DUT-only Norton pair (S, A).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NortonNet {
    pub up: f64,
    pub down: f64,
    pub cap: f64,
    pub v: f64,
    pub g: f64,
    pub j: f64,
}

impl NortonNet {
    /// Resolve exactly one host voltage and any number of DUT drivers.
    pub fn resolve(drivers: &[NortonDriver]) -> Result<Self> {
        let mut host = None;
        let (mut up, mut down, mut caps) = (vec![], vec![], vec![]);
        let mut g = Vec::new();
        let mut j = Vec::new();
        for &driver in drivers {
            match driver {
                NortonDriver::HiZ => {}
                NortonDriver::Host(v) => {
                    if !v.is_finite() || host.replace(v).is_some() {
                        return Err(error("invalid or duplicate NortonNet host"));
                    }
                }
                NortonDriver::Thevenin { v, r } => {
                    if !r.is_finite() || r <= 0. {
                        return Err(error("NortonNet requires finite positive resistance"));
                    }
                    let (conductance, current) = canonical_norton_drive(r.recip(), v / r)?;
                    g.push(conductance);
                    j.push(current);
                }
                NortonDriver::Electrical {
                    enable,
                    v,
                    r,
                    c,
                    relative,
                } => {
                    if !c.is_finite() || c < 0. {
                        return Err(error("COSIM-EE-CAP: invalid C"));
                    }
                    caps.push(c);
                    if enable == Logic::Low {
                        continue;
                    }
                    if enable != Logic::High || !v.is_finite() || !r.is_finite() || r <= 0. {
                        return Err(error("invalid EEnet driver"));
                    }
                    if relative {
                        if !(0. ..=1.).contains(&v) {
                            return Err(error("invalid EEnet supply fraction"));
                        }
                        up.push(v / r);
                        down.push((1. - v) / r);
                    } else {
                        g.push(1. / r);
                        j.push(v / r);
                    }
                }
                NortonDriver::Current(i) => {
                    if !i.is_finite() {
                        return Err(error("nonfinite NortonNet current"));
                    }
                    j.push(i);
                }
            }
        }
        let v = host.ok_or_else(|| error("missing NortonNet host"))?;
        let (g, j) = canonical_norton_drive(norton_sum(g), norton_sum(j))?;
        let (up, down, cap) = (norton_sum(up), norton_sum(down), norton_sum(caps));
        if ![up, down, cap].iter().all(|x| x.is_finite()) {
            return Err(error("nonfinite EEnet resolution"));
        }
        Ok(Self {
            v,
            g,
            j,
            up,
            down,
            cap,
        })
    }

    /// Net current injected by the DUT at the received voltage, in amperes.
    pub fn injected_current(self) -> Result<f64> {
        let i = self.j - self.g * self.v;
        if !i.is_finite() {
            return Err(error("nonfinite NortonNet injected current"));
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

// Match norton_sum independently for G and J. Take the largest magnitude
// first (negative first on ties), then apply Neumaier compensation.
pub fn norton_sum(mut terms: Vec<f64>) -> f64 {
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
