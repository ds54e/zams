use super::Publication;
use crate::{
    api::{AmsDriverHandle, AmsValue},
    error, Result, Simulator,
};
use crate::{DenseStep, NortonPortId, Quadratic};

#[derive(Clone, Copy)]
pub(super) struct Binding {
    pub port: NortonPortId,
    pub part: u32,
    pub slot: u32,
    pub driver: AmsDriverHandle,
}

impl Binding {
    pub fn in_band(self, sim: &Simulator, v: f64) -> bool {
        let port = sim.circuit.norton_ports()[self.port.0];
        let previous = sim.norton[self.port.0].v_pub;
        (v - previous).abs() <= port.delta_abs + port.delta_rel * previous.abs()
    }
    pub fn publish(self, sim: &mut Simulator, time: f64, v: f64) -> Result<Publication> {
        let id = self.port.0;
        let (g, j) = sim.circuit.norton_drives[id];
        let g_pub = sim.circuit.norton_ports()[id].g_pub;
        let state = &mut sim.norton[id];
        let current = g * v - j;
        let j_pub = g_pub * v + current;
        if !j_pub.is_finite() {
            return Err(error("non-finite Norton publication"));
        }
        state.v_pub = v;
        state.i_pub = current;
        Ok(Publication {
            time,
            part: self.part,
            slot: self.slot,
            driver: self.driver,
            value: AmsValue::norton(g_pub, j_pub),
        })
    }
    pub fn endpoint(
        self,
        sim: &mut Simulator,
        force: bool,
        events: &mut Vec<Publication>,
    ) -> Result<()> {
        let v = sim.voltage(sim.circuit.norton_ports()[self.port.0].node);
        if force || !self.in_band(sim, v) {
            events.push(self.publish(sim, sim.time, v)?);
        }
        Ok(())
    }
    /// Split at the extremum so a return to the band within one step cannot
    /// hide a crossing. Consume every successive deadband on each monotone arc.
    pub fn observe(
        self,
        sim: &mut Simulator,
        s: &DenseStep,
        include: impl Fn(f64) -> Result<bool>,
        events: &mut Vec<Publication>,
    ) -> Result<()> {
        let port = sim.circuit.norton_ports()[self.port.0];
        let first = s.first[port.node.0];
        if !self.in_band(sim, first) && include(s.start)? {
            events.push(self.publish(sim, s.start, first)?);
        }
        let poly = s.polynomial(port.node);
        let turn = -poly.b / (2. * poly.a);
        let mut left = 0.;
        for right in Some(turn)
            .filter(|u| *u > 0. && *u < 1.)
            .into_iter()
            .chain([1.])
        {
            let end = s.node_at(port.node, right);
            loop {
                let v = sim.norton[self.port.0].v_pub;
                let width = port.delta_abs + port.delta_rel * v.abs();
                let level = v + width.copysign(end - v);
                // A smooth endpoint landing with outward slope is a crossing.
                // At a corner or a tangent the following open arc decides.
                let outward = right == 1.
                    && end != v
                    && end == level
                    && (2. * poly.a + poly.b) * (end - v) > 0.
                    && !sim.circuit.is_corner(s.end);
                if self.in_band(sim, end) && !outward {
                    break;
                }
                if level == v {
                    return Err(error(
                        "Norton voltage tolerance cannot resolve a finite crossing interval",
                    ));
                }
                let root = if level == end {
                    right
                } else {
                    (Quadratic {
                        c: poly.c - level,
                        ..poly
                    })
                    .roots()
                    .into_iter()
                    .find(|u| *u >= left && *u <= right)
                    .map_or_else(
                        || {
                            crate::brent(left, right, 4. * f64::EPSILON, |u| {
                                s.node_at(port.node, u) - level
                            })
                        },
                        Ok,
                    )?
                };
                let time = s.time_at(root);
                if !include(time)? {
                    return Ok(());
                }
                let sampled = s.node_at(port.node, root);
                if sampled == v {
                    return Err(error("Norton voltage crossing below numerical resolution"));
                }
                events.push(self.publish(sim, time, sampled)?);
                left = root;
            }
            left = right;
        }
        Ok(())
    }
}
