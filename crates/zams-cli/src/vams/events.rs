//! Bind discrete VM inputs to private held voltages and transport ramps.
//! The adapter itself is immutable, including across speculative solver forks.
use super::{
    cross, error, AmsDriverHandle, AmsSignalId, Arc, CircuitBuilder, Diagnostic, EventKind, Node,
    Threshold, GROUND,
};
use zams_solve::vams::{EventEvaluator, Trigger as SolverTrigger};
use zams_vams::{typed::Trigger, Span, TypedAnalogIr};

#[derive(Debug)]
struct Adapter {
    ir: Arc<TypedAnalogIr>,
    nodes: Vec<Node>,
    kelvin: f64,
}

impl EventEvaluator for Adapter {
    fn fire(
        &self,
        event: usize,
        time: f64,
        x: &[f64],
        slots: &mut [f64],
    ) -> zams_solve::Result<Vec<f64>> {
        let v: Vec<_> = self
            .nodes
            .iter()
            .map(|n| if *n == GROUND { 0. } else { x[n.0] })
            .collect();
        self.ir
            .fire(event, time, self.kelvin, &v, slots)
            .and_then(|()| self.ir.transition_targets(slots, self.kelvin))
            .map_err(|d| error(d.to_string()))
    }
}

pub(super) fn bind(
    b: &mut CircuitBuilder,
    ir: &Arc<TypedAnalogIr>,
    nodes: &mut Vec<Node>,
    kelvin: f64,
) -> Result<(), Diagnostic> {
    let adapter = Adapter {
        ir: ir.clone(),
        nodes: nodes[..ir.nodes().len()].to_vec(),
        kelvin,
    };
    let mut triggers = vec![];
    let mut initial = vec![0.; ir.slot_count()];
    let diagnostic = |e: zams_solve::api::AmsError| {
        Diagnostic::error("VAMS-BIND001", Span::default(), e.to_string())
    };
    let terminal = |i: Option<usize>| i.map_or(GROUND, |i| nodes[i]);
    for (i, event) in ir.events().iter().enumerate() {
        triggers.push(match event.trigger {
            Trigger::Initial if !ir.samples_initial_voltage() => {
                // Constant initial assignments can seed the very first DC solve.
                ir.fire(i, 0., kelvin, &vec![0.; ir.nodes().len()], &mut initial)?;
                SolverTrigger::Frozen
            }
            Trigger::Initial => SolverTrigger::Initial,
            Trigger::Final => SolverTrigger::Final,
            Trigger::Timer { start, period } => SolverTrigger::Timer { start, period },
            Trigger::Crossing {
                p,
                n,
                level,
                direction,
                above,
                tolerance,
            } => {
                let kind = match (above, direction) {
                    (true, _) => EventKind::Above,
                    (_, 1) => EventKind::Rising,
                    (_, -1) => EventKind::Falling,
                    _ => EventKind::Either,
                };
                let guard = cross(
                    terminal(p),
                    Threshold::Differential {
                        reference: terminal(n),
                        low: level,
                        high: level,
                    },
                    0,
                    i as u32,
                    AmsDriverHandle {
                        net: AmsSignalId(i),
                        ordinal: 0,
                    },
                )
                .vams_event(kind, tolerance)
                .map_err(diagnostic)?;
                SolverTrigger::Guard(guard)
            }
        });
    }
    let mut voltage = |level, delay, rise, fall| {
        let node = b.private_node();
        // Stamp validation reads the initial node vector before the DC
        // solve enforces the held slot and transition voltages.
        b.ic(node, level);
        nodes.push(node);
        b.transition_voltage(node, GROUND, level, delay, rise, fall)
            .map_err(diagnostic)
    };
    let slots = initial
        .iter()
        .map(|&v| voltage(v, 0., 0., 0.))
        .collect::<Result<_, _>>()?;
    let levels = ir.transition_targets(&initial, kelvin)?;
    let ramps = ir
        .transitions()
        .iter()
        .zip(levels)
        .map(|(r, v)| voltage(v, r.delay, r.rise, r.fall))
        .collect::<Result<_, _>>()?;
    b.bind_events(triggers, slots, ramps, Arc::new(adapter))
        .map_err(diagnostic)
}
