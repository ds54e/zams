use super::{
    engine::{Bench, Fixture, Trace, Window},
    oracle::{boundary, capture, crossing},
    Result,
};
use zams_solve::{linear::Backend, voltage, Circuit, Source};

fn step(b: &Bench, ramp: f64) -> f64 {
    let divisions = if b.cell.name == "DFF" { 40. } else { 20. };
    b.spec.step.min(ramp / divisions)
}

// Clock in q before applying the final data vector. The latch can only
// hold different data while closed. The DFF can also hold it at clk=1.
pub fn condition(b: &Bench, mask: usize, q: bool, ramp: f64) -> ([Source; 2], Window) {
    let v = b.spec.rails[0];
    let period = (4. * ramp).max(b.spec.settle * 0.5);
    let mut clk = b.edge(period, ramp, v, true);
    if mask & 2 == 0 {
        clk.extend(b.edge(2. * period, ramp, v, false));
    }
    let mid = 3. * period;
    let high = mask & 1 != 0;
    let data = if high == q {
        Source::Dc(if high { v } else { 0. })
    } else {
        Source::Pwl(b.edge(mid, ramp, v, high))
    };
    let w = Window {
        start: 2.25 * period,
        energy_from: 2.25 * period,
        mid,
        stop: mid + ramp / 2. + b.spec.settle,
        step: step(b, ramp),
        pin: 0,
    };
    ([data, Source::Pwl(clk)], w)
}

pub fn settled(b: &mut Bench, mask: usize, q: bool) -> Result<(Circuit, Vec<f64>)> {
    let v = b.spec.rails[0];
    let (inputs, w) = condition(b, mask, q, 40e-12);
    let c = b.circuit(v, &inputs, Fixture::Load(1e-15))?;
    let out = c.node("q").unwrap();
    let mut sim = b.simulator(c, w.step)?;
    sim.advance(w.stop)?;
    sim.finish_transient()?;
    // Remove displacement current without losing the selected stable branch.
    let x = sim
        .circuit
        .operating_point_at(sim.time, Some(&sim.x), None, &Backend::Sparse)?;
    let target = if q { v } else { 0. };
    for level in [sim.voltage(out), voltage(&x, out)] {
        if (level - target).abs() > 0.01 * v {
            return Err(crate::Exit::Inconclusive.error(format!(
                "unsettled Q={level} V for mask {mask}, expected {target} V"
            )));
        }
    }
    Ok((sim.circuit, x))
}

#[derive(Clone, Copy)]
pub struct Capture {
    pub data: f64,
    pub clock: f64,
    pub rise: bool,
    pub load: f64,
}

impl Capture {
    // First open the slave with opposite data. Even a perfectly symmetric
    // latch at its metastable DC solution is then initialized electrically.
    fn trial(self, b: &mut Bench, probe: Option<(bool, i64)>) -> Result<(Trace, Window)> {
        let s = b.spec;
        let v = s.rails[0];
        let dr = s.ramp(self.data);
        let cr = s.ramp(self.clock);
        let period = (dr.max(cr) * 4.).max(s.settle * 0.5);
        let latch = b.cell.name == "LATCH";
        let target = period * 4.;
        let mut clk = b.edge(period, cr, v, true);
        clk.extend(b.edge(2. * period, cr, v, false));
        let mut d = b.edge(3. * period, dr, v, self.rise);
        if let Some((hold, tick)) = probe {
            let offset = tick as f64 * 1e-15;
            if hold {
                d.extend(b.edge(target + offset, dr, v, !self.rise));
            } else {
                d = b.edge(target - offset, dr, v, self.rise);
            }
            if latch {
                clk.extend(b.edge(2.5 * period, cr, v, true));
            }
        }
        clk.extend(b.edge(target, cr, v, !latch || probe.is_none()));
        let window = Window {
            start: 2.25 * period,
            energy_from: 3.5 * period,
            mid: target,
            stop: target + period + s.settle,
            step: step(b, cr.min(dr)),
            pin: 1,
        };
        let trace = b.transient(
            v,
            &[Source::Pwl(d), Source::Pwl(clk)],
            Fixture::Load(self.load),
            window,
        )?;
        Ok((trace, window))
    }

    pub fn clock_arc(self, b: &mut Bench) -> Result<(Trace, Window)> {
        let (mut t, w) = self.trial(b, None)?;
        t.output.retain(|p| p.0 >= w.start);
        t.current.retain(|p| p.0 >= w.start);
        if !capture(&t.output, b.spec.rails[0], self.rise, w.mid, f64::INFINITY) {
            return Err("invalid reference capture".into());
        }
        Ok((t, w))
    }

    pub fn constraints(self, b: &mut Bench) -> Result<[i64; 2]> {
        let (reference, w) = self.clock_arc(b)?;
        let v = b.spec.rails[0];
        let c2q = crossing(&reference.output, v / 2., self.rise).unwrap() - w.mid;
        let safe = (w.mid / 8. * 1e15).floor() as i64;
        let mut edges = [0; 2];
        for (i, hold) in [false, true].into_iter().enumerate() {
            let mut probe = |tick| -> Result<bool> {
                let (t, w) = self.trial(b, Some((hold, tick)))?;
                let start = t.output.partition_point(|p| p.0 < w.start);
                Ok(capture(&t.output[start..], v, self.rise, w.mid, c2q))
            };
            let edge = boundary(safe, (safe / 8).max(1), &mut probe)?
                .ok_or("no passing/failing pushout bracket")?;
            if !probe(edge)? || probe(edge - 1)? {
                return Err("unstable pushout edge".into());
            }
            edges[i] = edge;
        }
        Ok(edges)
    }
}

// Prepare Q independently of the starting data. With clk high, change
// data after capture, so a falling edge can also see d != iq on a DFF.
pub fn hidden(b: &Bench, pin: usize, before: usize, q: bool, ramp: f64) -> ([Source; 2], Window) {
    let v = b.spec.rails[0];
    let p = (4. * ramp).max(b.spec.settle * 0.5);
    let mut clk = b.edge(p, ramp, v, true);
    if before & 2 == 0 {
        clk.extend(b.edge(2. * p, ramp, v, false));
    }
    let high = before & 1 != 0;
    let mut data = vec![];
    if high != q {
        data.extend(b.edge(3. * p, ramp, v, high));
    }
    if pin == 0 {
        data.extend(b.edge(4. * p, ramp, v, !high));
    } else {
        clk.extend(b.edge(4. * p, ramp, v, before & 2 == 0));
    }
    let d = if data.is_empty() {
        Source::Dc(if high { v } else { 0. })
    } else {
        Source::Pwl(data)
    };
    (
        [d, Source::Pwl(clk)],
        Window {
            start: 3.5 * p,
            energy_from: 3.5 * p,
            mid: 4. * p,
            stop: 4. * p + ramp / 2. + b.spec.settle,
            step: step(b, ramp),
            pin,
        },
    )
}
