//! Event bodies use the same guarded register instructions as continuous laws.
//! Each evaluation reads one immutable slot image and returns its blocking writes.
use super::*;
use crate::AnalogEvent;
use std::collections::BTreeSet;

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

#[derive(Clone)]
struct Body {
    ops: Vec<(Op, Span)>,
    outputs: Vec<(usize, usize)>,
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

#[derive(Clone)]
pub struct EventProgram {
    pub span: Span,
    pub trigger: Trigger,
    body: Body,
}

impl std::fmt::Debug for EventProgram {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("EventProgram")
            .field(&self.trigger)
            .field(&self.body)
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
        self.events.iter().any(|e| {
            matches!(e.trigger, Trigger::Initial)
                && e.body
                    .ops
                    .iter()
                    .any(|(op, _)| matches!(op, Op::Voltage(..)))
        })
    }
    pub fn events(&self) -> &[EventProgram] {
        &self.events
    }
    pub fn transitions(&self) -> &[TransitionSite] {
        &self.ramps
    }
    pub fn slot_count(&self) -> usize {
        self.slots
    }
    /// Execute a single trigger on the caller's private slot image. Failed
    /// evaluations leave every slot untouched. The solver publishes the image
    /// only after the endpoint and any charge projection have been accepted.
    pub fn fire(
        &self,
        index: usize,
        time: f64,
        kelvin: f64,
        voltages: &[f64],
        slots: &mut [f64],
    ) -> Result<(), Diagnostic> {
        let Some(program) = self.events.get(index) else {
            return Err(error(self.top_span, "invalid event index"));
        };
        if voltages.len() != self.nodes.len() || slots.len() != self.slots {
            return Err(error(self.top_span, "invalid event inputs"));
        }
        let body = &program.body;
        let values = eval::event_values(&body.ops, voltages, slots, time, kelvin)?;
        for &(slot, reg) in &body.outputs {
            slots[slot] = values[reg];
        }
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
                let (p, n, level) = guard(expr, scope)?;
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
            body: Body {
                ops: code.ops,
                outputs,
            },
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
        let mut code = Self::default();
        let locals = code.slot_locals(scope.slots, scope.variables);
        let target = code
            .lower_expr(
                &args[0],
                Scope {
                    locals: &locals,
                    conditional: true,
                    ..scope
                },
            )
            .map_err(|_| error(span, "transition requires a discrete state input"))?
            .scalar_arg(span)?;
        // The program starts with all instance slots. Check the target's
        // actual dependencies so an unrelated event cannot qualify a ramp.
        let mut discrete = Vec::with_capacity(code.ops.len());
        for &(op, _) in &code.ops {
            if matches!(op, Op::Voltage(..)) {
                return Err(error(span, "transition requires a discrete state input"));
            }
            discrete.push(matches!(op, Op::Slot(_)) || op.operands().any(|i| discrete[i]));
        }
        if !discrete[target] {
            return Err(error(span, "transition requires a discrete state input"));
        }
        let site = self.ramps.len();
        self.ramps.push(TransitionSite {
            delay,
            rise,
            fall,
            body: Body {
                ops: code.ops,
                outputs: vec![(site, target)],
            },
        });
        Ok(Parts::scalar(self.emit(Op::Transition(site), span), false))
    }
}

// Reduce a signed voltage difference plus constant offset to the solver's
// differential threshold, preserving polarity for above(level - V(p)).
fn guard(expr: &Expr, scope: Scope<'_>) -> Result<(Option<usize>, Option<usize>, f64), Diagnostic> {
    let constant = |e: &Expr| fold_constant(e, scope.params).map(|x| x.value);
    match expr {
        Expr::Branch(b) if b.kind == AccessKind::Voltage => {
            let ((p, n), _) = scope.terminals(b)?;
            Ok((p, n, 0.))
        }
        Expr::Unary {
            op: UnaryOp::Pos,
            expr,
            ..
        } => guard(expr, scope),
        Expr::Unary {
            op: UnaryOp::Neg,
            expr,
            ..
        } => {
            let (p, n, l) = guard(expr, scope)?;
            Ok((n, p, -l))
        }
        Expr::Binary {
            op: op @ (Binary::Add | Binary::Sub),
            lhs,
            rhs,
            ..
        } => {
            let sub = *op == Binary::Sub;
            if let Ok(k) = constant(rhs) {
                let (p, n, l) = guard(lhs, scope)?;
                return Ok((p, n, if sub { l + k } else { l - k }));
            }
            if let Ok(k) = constant(lhs) {
                let (p, n, l) = guard(rhs, scope)?;
                return Ok(if sub { (n, p, -k - l) } else { (p, n, l - k) });
            }
            let (p, n, l) = guard(lhs, scope)?;
            let (a, b, r) = guard(rhs, scope)?;
            if sub && n == b {
                return Ok((p, a, l - r));
            }
            Err(error(
                expr.span(),
                "expected differential voltage threshold",
            ))
        }
        _ => Err(error(
            expr.span(),
            "expected voltage and constant threshold",
        )),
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
}
