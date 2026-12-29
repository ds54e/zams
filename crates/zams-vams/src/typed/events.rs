//! Event bodies use the same guarded register instructions as continuous laws.
//! Each evaluation reads one immutable slot image and returns its blocking writes.
use super::*;
use crate::{AnalogEvent, BinaryOp};
use std::collections::BTreeSet;

/// Event binding for the circuit adapter. Schedule explicit differential
/// `cross` and `above` events in addition to [`TypedAnalogIr::expr_crossings`].
/// For an event in that iterator, always determine the side with
/// [`TypedAnalogIr::eval_expr_crossing`], even if `p`, `n` and `level` give a
/// differential projection. Folding offsets in `V(a) + 100.0 > 100.5` can
/// change the result near equality. Without a projection both terminals are absent.
#[derive(Clone, Copy, Debug)]
pub enum Trigger {
    Initial,
    Final,
    Timer {
        start: f64,
        period: Option<f64>,
    },
    Crossing {
        p: Option<usize>,
        n: Option<usize>,
        level: f64,
        direction: i32,
        above: bool,
        tolerance: f64,
    },
}

/// A signed register expression probed by [`TypedAnalogIr::eval_expr_crossing`].
/// For an implicit `transition` comparison the residual is `lhs - rhs`. Fire
/// when [`Self::comparison_value`] changes. If a rising residual rests at
/// zero, `>=` and `<` change on arrival, `>` and `<=` on departure. Falling
/// reverses those roles. `==` and `!=` change on both arrival and departure.
/// No comparison changes while the residual remains zero.
#[derive(Clone, Copy, Debug)]
pub struct ExprCrossing {
    pub event: usize,
    pub span: Span,
    /// Original comparison operator, or `None` for explicit `cross` and `above`.
    pub comparison: Option<BinaryOp>,
    /// -1 for falling, +1 for rising, 0 for either direction.
    pub direction: i32,
    pub above: bool,
    /// Seconds. Zero asks the solver for machine precision.
    pub tolerance: f64,
}

impl ExprCrossing {
    /// Evaluate the implicit predicate at an active residual. Explicit events
    /// use their own direction and `above` rules and return `None`.
    pub fn comparison_value(&self, residual: f64) -> Option<bool> {
        self.comparison.map(|op| op.value(residual, 0.) != 0.)
    }
}

#[derive(Clone)]
struct Body {
    ops: Vec<(Op, Span)>,
    outputs: Vec<(usize, usize)>,
}

impl Body {
    // Copy the reachable part of a scalar SSA graph, including control
    // dependencies. A guard encloses a live instruction iff the next live
    // register in the backwards walk lies before its end. This also handles
    // extracting a comparison from inside a short-circuited arm.
    fn extract(
        ops: &[(Op, Span)],
        root: usize,
        slot_inputs: impl Iterator<Item = usize>,
    ) -> Result<Self, Diagnostic> {
        let mut live = vec![false; ops.len()];
        live[root] = true;
        let mut next = ops.len();
        let mut voltage = false;
        let mut held = false;
        for (i, &(op, _)) in ops.iter().enumerate().rev() {
            if let Op::Guard { end, .. } = op {
                live[i] = next < end.min(ops.len());
            }
            if live[i] {
                next = i;
                voltage |= matches!(op, Op::Voltage(..));
                held |= matches!(op, Op::Slot(_));
                for arg in op.operands() {
                    live[arg] = true;
                }
            }
        }
        // Preserve the checkpoint layout of slot-only targets, including
        // register zero and all instance live-ins. An unrelated slot must
        // never qualify an otherwise constant target.
        if held && !voltage {
            live[0] = true;
            for i in slot_inputs {
                live[i] = true;
            }
        }
        let mut map = vec![0; ops.len() + 1];
        for (i, &keep) in live.iter().enumerate() {
            map[i + 1] = map[i] + usize::from(keep);
        }
        let mut code = Vec::with_capacity(map[ops.len()]);
        for (&(mut op, span), keep) in ops.iter().zip(live) {
            if !keep {
                continue;
            }
            match &mut op {
                Op::Guard { cond, end, .. } => {
                    *cond = map[*cond];
                    *end = map[(*end).min(ops.len())];
                }
                Op::Select { cond, yes, no } => {
                    *cond = map[*cond];
                    *yes = map[*yes];
                    *no = map[*no];
                }
                Op::Unary(_, a) | Op::LimExp { arg: a, .. } => *a = map[*a],
                Op::Binary(_, a, b)
                | Op::Integer(_, a, b)
                | Op::Math(_, a, b)
                | Op::PowSlope(_, a, b) => {
                    *a = map[*a];
                    *b = map[*b];
                }
                Op::Constant(_)
                | Op::Temperature
                | Op::ThermalVoltage
                | Op::Voltage(..)
                | Op::Slot(_) => {}
                Op::Time | Op::State(_) | Op::Delayed(_) | Op::Laplace(_) | Op::Transition(_) => {
                    return Err(error(
                        span,
                        "event expression requires voltages or discrete state",
                    ));
                }
            }
            code.push((op, span));
        }
        Ok(Self {
            ops: code,
            outputs: vec![(0, map[root])],
        })
    }

    // A comparison absorbs the continuous dependence of its operands.
    // A select, a gain, or an integer store alone cannot do so.
    fn comparisons(&self, span: Span) -> Result<Vec<usize>, Diagnostic> {
        let mut varying = Vec::with_capacity(self.ops.len());
        let mut comparisons = Vec::new();
        let mut held = false;
        for (i, &(op, _)) in self.ops.iter().enumerate() {
            held |= matches!(op, Op::Slot(_));
            let continuous = op.operands().any(|r| varying[r]);
            varying.push(match op {
                Op::Voltage(..) => true,
                Op::Binary(test, ..) if test.is_predicate() && continuous => {
                    comparisons.push(i);
                    false
                }
                Op::Unary(Unary::Round { .. }, _) if continuous => {
                    return Err(diagnostics::continuous_transition(span));
                }
                _ => continuous,
            });
        }
        if varying[self.outputs[0].1] {
            return Err(diagnostics::continuous_transition(span));
        }
        if !held && comparisons.is_empty() {
            return Err(error(span, "transition requires a discrete state input"));
        }
        Ok(comparisons)
    }

    // Recognize a signed voltage difference plus constant offset in the
    // same SSA for explicit events and implicit comparisons. Preserve the
    // polarity of level - V(p) for directional cross and above events.
    fn differential(&self) -> Option<(Option<usize>, Option<usize>, f64)> {
        let mut constants = vec![None; self.ops.len()];
        let mut diff = vec![None; self.ops.len()];
        for (i, &(op, _)) in self.ops.iter().enumerate() {
            constants[i] = match op {
                Op::Select { cond, yes, no } => {
                    constants[cond].and_then(|v| constants[if v != 0. { yes } else { no }])
                }
                _ => op.constant_value(|r| constants[r]),
            };
            diff[i] = match op {
                Op::Voltage(p, n) => Some((p, n, 0.)),
                Op::Unary(Unary::Neg, a) => diff[a].map(|(p, n, l)| (n, p, -l)),
                Op::Binary(sign @ (Binary::Add | Binary::Sub), a, b) => {
                    let sub = sign == Binary::Sub;
                    match (diff[a], diff[b], constants[a], constants[b]) {
                        (Some((p, n, l)), _, _, Some(k)) => {
                            Some((p, n, if sub { l + k } else { l - k }))
                        }
                        (_, Some((p, n, l)), Some(k), _) => {
                            Some(if sub { (n, p, -k - l) } else { (p, n, l - k) })
                        }
                        (Some((p, n, l)), Some((q, m, r)), _, _) if sub && n == m => {
                            Some((p, q, l - r))
                        }
                        _ => None,
                    }
                }
                _ => None,
            };
        }
        diff[self.outputs[0].1].filter(|&(_, _, level)| level.is_finite())
    }
}

// The checkpoint key contains instructions and destination slots, never spans.
impl std::fmt::Debug for Body {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("Body")
            .field(&self.ops.iter().map(|x| x.0).collect::<Vec<_>>())
            .field(&self.outputs)
            .finish()
    }
}

/// All comparisons for one target share this sampling program. Its slot
/// inputs are named variables, so sampling cannot trigger another latch.
#[derive(Clone, Debug)]
pub(super) struct Latch {
    body: Body,
    inputs: Vec<usize>,
}

#[derive(Clone)]
enum Action {
    Write(Body),
    Sample(usize),
}

#[derive(Clone)]
pub struct EventProgram {
    pub span: Span,
    pub trigger: Trigger,
    /// Original operator for an implicit comparison, `None` for explicit events
    /// and initial samples.
    pub comparison: Option<BinaryOp>,
    guard: Option<Body>,
    action: Action,
}

impl EventProgram {
    /// Only explicit assignments independent of terminal voltages can seed
    /// the first bias solve. Earlier blocks may have written their inputs.
    pub fn voltage_free_initializer(&self) -> bool {
        matches!(self.trigger, Trigger::Initial)
            && matches!(&self.action, Action::Write(body)
                if !body.ops.iter().any(|(op, _)| matches!(op, Op::Voltage(..))))
    }
}

impl std::fmt::Debug for EventProgram {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut program = f.debug_tuple("EventProgram");
        program.field(&self.trigger);
        if let Some(op) = self.comparison {
            program.field(&op);
        }
        if let Some(guard) = &self.guard {
            program.field(guard);
        }
        match &self.action {
            Action::Write(body) => program.field(body),
            Action::Sample(latch) => program.field(latch),
        }
        .finish()
    }
}

#[derive(Clone, Debug)]
pub struct TransitionSite {
    pub delay: f64,
    pub rise: f64,
    pub fall: f64,
    body: Body,
}

impl TypedAnalogIr {
    pub fn samples_initial_voltage(&self) -> bool {
        self.events
            .iter()
            .any(|e| matches!(e.trigger, Trigger::Initial) && !e.voltage_free_initializer())
    }
    pub fn events(&self) -> &[EventProgram] {
        &self.events
    }

    /// Implicit comparisons and non-differential explicit crossings in event
    /// order. Use the event index to distinguish these from the differential
    /// `cross` and `above` events in [`Self::events`].
    pub fn expr_crossings(&self) -> impl Iterator<Item = ExprCrossing> + '_ {
        self.events
            .iter()
            .enumerate()
            .filter_map(|(event, program)| {
                let Trigger::Crossing {
                    direction,
                    above,
                    tolerance,
                    ..
                } = program.trigger
                else {
                    return None;
                };
                program.guard.as_ref()?;
                Some(ExprCrossing {
                    event,
                    span: program.span,
                    comparison: program.comparison,
                    direction,
                    above,
                    tolerance,
                })
            })
    }

    /// Probe a signed residual without firing the event. An inactive arm of
    /// a conditional expression has no surface at this bias.
    pub fn eval_expr_crossing(
        &self,
        event: usize,
        time: f64,
        kelvin: f64,
        voltages: &[f64],
        slots: &[f64],
    ) -> Result<Option<f64>, Diagnostic> {
        let Some(guard) = self.events.get(event).and_then(|e| e.guard.as_ref()) else {
            return Err(error(self.top_span, "expected an expression crossing"));
        };
        if voltages.len() != self.nodes.len() || slots.len() != self.slots {
            return Err(error(self.top_span, "invalid event inputs"));
        }
        eval::guard_value(
            &guard.ops,
            guard.outputs[0].1,
            voltages,
            slots,
            time,
            kelvin,
        )
    }

    // Even a differential projection loses the comparison's equality rule
    // and may round differently from the expression.
    pub(super) fn require_voltage_guards(&self) -> Result<(), Diagnostic> {
        for e in &self.events {
            if e.guard.is_some() {
                return Err(Diagnostic::error(
                    "VAMS-BIND001",
                    e.span,
                    "crossing requires an expression guard binding",
                ));
            }
        }
        Ok(())
    }

    pub fn transitions(&self) -> &[TransitionSite] {
        &self.ramps
    }
    pub fn slot_count(&self) -> usize {
        self.slots
    }
    /// Execute one isolated trigger. Use [`Self::fire_batch`] for simultaneous
    /// events. Initial sampling uses the exact bias, including equality.
    ///
    /// Fire an implicit comparison at the bias where its truth value changes.
    /// For a rising residual that rests at zero, sample `>=` and `<` on arrival
    /// at equality and `>` and `<=` on departure at the first positive residual.
    /// For a falling residual swap arrival and departure. For a crossing
    /// without a rest, sample on the outgoing side of the root.
    pub fn fire(
        &self,
        index: usize,
        time: f64,
        kelvin: f64,
        voltages: &[f64],
        slots: &mut [f64],
    ) -> Result<(), Diagnostic> {
        self.fire_batch(&[index], time, kelvin, voltages, slots)
    }

    /// Execute simultaneous events in the supplied source order. Each explicit
    /// body sees earlier blocking writes. Sample each requested or affected
    /// latch once after the last write, including at the initial bias.
    /// A failed batch leaves every slot untouched. Publish the private image
    /// only after the endpoint and any charge projection have been accepted.
    pub fn fire_batch(
        &self,
        indices: &[usize],
        time: f64,
        kelvin: f64,
        voltages: &[f64],
        slots: &mut [f64],
    ) -> Result<(), Diagnostic> {
        if voltages.len() != self.nodes.len() || slots.len() != self.slots {
            return Err(error(self.top_span, "invalid event inputs"));
        }
        let action = |index: usize| {
            self.events
                .get(index)
                .map(|e| &e.action)
                .ok_or_else(|| error(self.top_span, "invalid event index"))
        };
        let execute = |body: &Body, image: &mut [f64]| -> Result<(), Diagnostic> {
            let values = eval::event_values(&body.ops, voltages, image, time, kelvin)?;
            for &(slot, reg) in &body.outputs {
                image[slot] = values[reg];
            }
            Ok(())
        };
        // A single evaluation computes all values before writing any slot.
        if let [index] = indices {
            match action(*index)? {
                Action::Sample(i) => return execute(&self.latches[*i].body, slots),
                Action::Write(body) if self.latches.is_empty() => return execute(body, slots),
                Action::Write(_) => {}
            }
        }
        let mut image = slots.to_vec();
        let mut pending = vec![false; self.latches.len()];
        for &index in indices {
            match action(index)? {
                Action::Write(body) => execute(body, &mut image)?,
                Action::Sample(i) => pending[*i] = true,
            }
        }
        for (latch, requested) in self.latches.iter().zip(pending) {
            if requested
                || latch
                    .inputs
                    .iter()
                    .any(|&i| slots[i].to_bits() != image[i].to_bits())
            {
                execute(&latch.body, &mut image)?;
            }
        }
        slots.copy_from_slice(&image);
        Ok(())
    }

    pub fn transition_targets(&self, slots: &[f64], kelvin: f64) -> Result<Vec<f64>, Diagnostic> {
        if slots.len() != self.slots {
            return Err(error(self.top_span, "invalid event slots"));
        }
        self.ramps
            .iter()
            .map(|r| {
                let values = eval::event_values(&r.body.ops, &[], slots, 0., kelvin)?;
                Ok(values[r.body.outputs[0].1])
            })
            .collect()
    }

    pub(crate) fn allocate_slots(&mut self, names: &BTreeSet<String>) -> BTreeMap<String, usize> {
        names
            .iter()
            .map(|name| {
                let i = self.slots;
                self.slots += 1;
                (name.clone(), i)
            })
            .collect()
    }

    pub(super) fn slot_locals(
        &mut self,
        slots: &BTreeMap<String, usize>,
        variables: &crate::analog::Variables,
    ) -> RefCell<BTreeMap<String, Parts>> {
        RefCell::new(
            slots
                .iter()
                .filter_map(|(name, &i)| {
                    let kind = *variables.get(name)?;
                    Some((
                        name.clone(),
                        Parts::scalar(self.emit(Op::Slot(i), Span::default()), false)
                            .with_kind(kind),
                    ))
                })
                .collect(),
        )
    }

    // A target may refer to a local assigned (and joined) earlier in this
    // block. Lower in that register namespace, then move only the event
    // expression out of the continuous evaluator.
    fn event_expression(&mut self, expr: &Expr, scope: Scope<'_>) -> Result<Body, Diagnostic> {
        let start = self.ops.len();
        let limiters = self.limiter_count;
        let result = self
            .lower_expr(expr, scope.conditional())
            .and_then(|parts| parts.scalar_arg(expr.span()))
            .and_then(|root| {
                let locals = scope.locals.borrow();
                let inputs = scope
                    .slots
                    .keys()
                    .filter_map(|name| locals.get(name).map(|p| p.f));
                Body::extract(&self.ops, root, inputs)
            });
        self.ops.truncate(start);
        self.limiter_count = limiters;
        result
    }

    pub(super) fn event(
        &mut self,
        event: &AnalogEvent,
        body: &AnalogStmt,
        span: Span,
        scope: Scope<'_>,
    ) -> Result<(), Diagnostic> {
        if scope.conditional || scope.in_event {
            return Err(error(span, "nested or conditional event"));
        }
        let args = event.resolve_arguments(Some(scope.params))?;
        let mut expression = None;
        let trigger = match event {
            AnalogEvent::InitialStep { analyses, span } => {
                if !analyses.is_empty() {
                    return Err(error(
                        *span,
                        "analysis-filtered initial_step is unsupported",
                    ));
                }
                Trigger::Initial
            }
            AnalogEvent::FinalStep(_) => Trigger::Final,
            AnalogEvent::Timer { start, period, .. } => Trigger::Timer {
                start: fold_constant(start, scope.params)
                    .map_err(|_| error(span, "timer start must be constant"))?
                    .value,
                period: period
                    .as_ref()
                    .map(|e| fold_constant(e, scope.params).map(|x| x.value))
                    .transpose()
                    .map_err(|_| error(span, "timer period must be constant"))?,
            },
            AnalogEvent::Cross { expr, .. } | AnalogEvent::Above { expr, .. } => {
                let guard = self.event_expression(expr, scope)?;
                let (p, n, level) = if let Some(threshold) = guard.differential() {
                    threshold
                } else {
                    if !guard
                        .ops
                        .iter()
                        .any(|(op, _)| matches!(op, Op::Voltage(..)))
                    {
                        return Err(error(
                            expr.span(),
                            "expected a voltage-dependent crossing expression",
                        ));
                    }
                    expression = Some(guard);
                    (None, None, 0.)
                };
                Trigger::Crossing {
                    p,
                    n,
                    level,
                    direction: args.dir,
                    above: matches!(event, AnalogEvent::Above { .. }),
                    tolerance: args.time_tol.unwrap_or(0.),
                }
            }
        };
        let mut code = Self::default();
        let locals = code.slot_locals(scope.slots, scope.variables);
        code.statement(
            body,
            Scope {
                locals: &locals,
                in_event: true,
                instance: 0,
                ..scope
            },
        )?;
        let outputs = locals
            .into_inner()
            .into_iter()
            .filter_map(|(name, value)| {
                let slot = scope.slots[&name];
                // An unchanged live-in needs no writeback.
                (!matches!(code.ops[value.f].0, Op::Slot(i) if i == slot))
                    .then_some((slot, value.f))
            })
            .collect();
        let span = match event {
            AnalogEvent::Cross { span, .. }
            | AnalogEvent::Above { span, .. }
            | AnalogEvent::Timer { span, .. }
            | AnalogEvent::InitialStep { span, .. }
            | AnalogEvent::FinalStep(span) => *span,
        };
        self.events.push(EventProgram {
            span,
            trigger,
            comparison: None,
            guard: expression,
            action: Action::Write(Body {
                ops: code.ops,
                outputs,
            }),
        });
        Ok(())
    }

    pub(super) fn transition(
        &mut self,
        args: &[Expr],
        span: Span,
        scope: Scope<'_>,
    ) -> Result<Parts, Diagnostic> {
        let (delay, rise, fall) = crate::ir::transition_timing(args, span, scope.params)
            .map_err(|d| error(d.span, d.message))?;
        let site = self.ramps.len();
        let mut body = self.event_expression(&args[0], scope)?;
        let comparisons = body.comparisons(span)?;
        if !comparisons.is_empty() {
            // Sample at the initial bias and at accepted changes of the inputs.
            // Every threshold of this target shares one latch and one program.
            let slot = self.slots;
            self.slots += 1;
            body.outputs[0].0 = slot;
            let latch = self.latches.len();
            self.events.push(EventProgram {
                span,
                trigger: Trigger::Initial,
                comparison: None,
                guard: None,
                action: Action::Sample(latch),
            });
            for i in comparisons {
                let mut guard = Body::extract(&body.ops[..=i], i, std::iter::empty())?;
                let (op, span) = &mut guard.ops[guard.outputs[0].1];
                let Op::Binary(comparison, a, b) = *op else {
                    unreachable!()
                };
                *op = Op::Binary(Binary::Sub, a, b);
                let span = *span;
                let (p, n, level) = guard.differential().unwrap_or((None, None, 0.));
                self.events.push(EventProgram {
                    span,
                    trigger: Trigger::Crossing {
                        p,
                        n,
                        level,
                        direction: 0,
                        above: false,
                        tolerance: 0.,
                    },
                    comparison: Some(comparison),
                    guard: Some(guard),
                    action: Action::Sample(latch),
                });
            }
            let inputs = body
                .ops
                .iter()
                .filter_map(|(op, _)| match op {
                    Op::Slot(i) => Some(*i),
                    _ => None,
                })
                .collect();
            self.latches.push(Latch { body, inputs });
            body = Body {
                ops: vec![(Op::Slot(slot), span)],
                outputs: vec![(site, 0)],
            };
        } else {
            body.outputs[0].0 = site;
        }
        self.ramps.push(TransitionSite {
            delay,
            rise,
            fall,
            body,
        });
        Ok(Parts::scalar(self.emit(Op::Transition(site), span), false))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compile_typed_vams;

    #[test]
    fn blocking_writes_and_inactive_arms_share_the_register_vm() {
        let source = "module m(inout electrical p);
        integer a,b;
        analog @(initial_step) a=2;
        analog begin
            @(timer(1,2)) begin
                a=a+1;
                if (a>0) b=a*2; else b=1/V(p);
            end
            @(final_step) a=b;
            I(p)<+transition(a+b,0,1p);
        end endmodule";
        let ir = compile_typed_vams(source, &Default::default()).unwrap();
        let caps = ir.capabilities();
        assert!(caps.contains(Capabilities::EVENTS | Capabilities::TRANSITION));
        assert!(!caps.contains(Capabilities::MEMORYLESS));
        let mut slots = vec![0.; ir.slot_count()];
        for (i, want) in [[2., 0.], [3., 6.], [6., 6.]].into_iter().enumerate() {
            ir.fire(i, i as f64, 300., &[0.], &mut slots).unwrap();
            assert_eq!(slots, want);
        }
        assert_eq!(ir.transition_targets(&slots, 300.).unwrap(), [12.]);
        let key = |s: &str| {
            compile_typed_vams(s, &Default::default())
                .unwrap()
                .fingerprint()
        };
        assert_eq!(key(source), key(&format!("\n{source}")));
        for changed in ["a=a+2", "a=b+1"] {
            assert_ne!(key(source), key(&source.replace("a=a+1", changed)));
        }
    }

    #[test]
    fn event_writes_do_not_initialize_other_locals() {
        let src = "module m(inout electrical p); real x,y; analog begin
        @(timer(1)) x=x+1; if(V(p)>0) y=x; I(p)<+y; end endmodule";
        let ds = compile_typed_vams(src, &Default::default()).unwrap_err();
        assert!(ds
            .iter()
            .any(|d| d.code == "VAMS-L006" && d.span.start == src.rfind("y;").unwrap()));
    }

    #[test]
    fn slot_only_transitions_keep_the_checkpoint_register_layout() {
        let src = "module m(inout electrical p); real a,b;
            analog begin
                @(initial_step) begin a=1; b=2; end
                I(p)<+transition(a,0,1p);
            end endmodule";
        let ir = compile_typed_vams(src, &Default::default()).unwrap();
        let body = &ir.transitions()[0].body;
        assert!(matches!(
            body.ops.as_slice(),
            [(Op::Constant(0.), _), (Op::Slot(0), _), (Op::Slot(1), _)]
        ));
        assert_eq!(body.outputs, [(0, 1)]);
        assert_eq!(ir.events().len(), 1);
        assert_eq!(ir.slot_count(), 2);
        let constant = src.replace("transition(a", "transition(1");
        assert!(compile_typed_vams(&constant, &Default::default()).is_err());
    }

    #[test]
    fn differential_projection_preserves_cross_and_above_polarity() {
        let src = "module m(inout electrical a,b);
            real delta,x;
            analog begin
                delta=V(a)-V(b);
                @(above(1.0-V(a,b))) x=1;
                @(cross(-V(a,b)+1.0,-1,2p)) x=0;
                I(a)<+transition(delta>1.0 ? 1 : 0,0,30p);
            end endmodule";
        let ir = compile_typed_vams(src, &Default::default()).unwrap();
        ir.validate_current_law_with_expr_crossings().unwrap();
        let err = ir.validate_current_law().unwrap_err();
        assert_eq!(err.code, "VAMS-BIND001");
        assert_eq!(err.span, ir.events()[3].span);
        for (i, event) in ir.events().iter().enumerate() {
            let Trigger::Crossing {
                p,
                n,
                level,
                direction,
                above,
                tolerance,
            } = event.trigger
            else {
                assert_eq!(i, 2);
                continue;
            };
            if i < 2 {
                assert_eq!(event.comparison, None);
                assert_eq!((p, n, level), (Some(1), Some(0), -1.));
                assert_eq!(above, i == 0);
                if i == 1 {
                    assert_eq!((direction, tolerance), (-1, 2e-12));
                }
            } else {
                assert_eq!((p, n, level, direction), (Some(0), Some(1), 1., 0));
            }
        }
        assert_eq!(ir.expr_crossings().next().unwrap().event, 3);

        let explicit = src.replace("delta>1.0 ? 1 : 0", "x");
        let ir = compile_typed_vams(&explicit, &Default::default()).unwrap();
        assert_eq!(ir.expr_crossings().count(), 0);
        ir.validate_current_law().unwrap();
    }
}
