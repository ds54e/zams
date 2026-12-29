//! Bind typed analog laws and scalar event-driven Verilog-AMS modules to a solver circuit. The
//! frontend AST retains event bodies and assignment order. All transient
//! state lives in the simulator, including delayed ramps during rollback.
mod device;
mod events;
pub use device::TypedDevice;

use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
    sync::Arc,
};
use zams_solve::{
    api::{AmsDriverHandle, AmsError, AmsSignalId},
    cross,
    vams::EventKind,
    CircuitBuilder, Node, Result, SourceLine, SsE2l, Threshold, GROUND,
};
use zams_vams::{
    parse_vams, AccessKind, AnalogEvent, AnalogStmt, BinaryOp, BranchAccess, Diagnostic, Expr,
    NumericKind, ParameterValues, Span, TopItem, UnaryOp,
};

fn error(msg: impl Into<String>) -> AmsError {
    AmsError::ProtocolViolation(msg.into())
}

fn source_message(file: &Path, d: Diagnostic) -> String {
    format!(
        "{}:{}:{}: {} [{}]",
        file.display(),
        d.span.line,
        d.span.col,
        d.message,
        d.code
    )
}

// Represent the guard as V(p,n) - level. Reversing the terminals also
// handles above(threshold - V(p,n)) with its original rising polarity.
fn voltage_guard<'a>(
    expr: &'a Expr,
    params: &ParameterValues,
    reference: &impl Fn(&'a BranchAccess) -> std::result::Result<&'a str, Diagnostic>,
) -> std::result::Result<(&'a str, &'a str, f64), Diagnostic> {
    match expr {
        Expr::Branch(b) if b.kind == AccessKind::Voltage => Ok((&b.p, reference(b)?, 0.)),
        Expr::Unary {
            op: UnaryOp::Pos,
            expr,
            ..
        } => voltage_guard(expr, params, reference),
        Expr::Unary {
            op: UnaryOp::Neg,
            expr,
            ..
        } => {
            let (p, n, level) = voltage_guard(expr, params, reference)?;
            Ok((n, p, -level))
        }
        Expr::Binary {
            op: BinaryOp::Add,
            lhs,
            rhs,
            ..
        } => {
            let (guard, value) = if let Ok(value) = params.evaluate(lhs) {
                (rhs, value)
            } else {
                (lhs, params.evaluate(rhs)?)
            };
            let (p, n, offset) = voltage_guard(guard, params, reference)?;
            Ok((p, n, offset - value))
        }
        Expr::Binary {
            op: BinaryOp::Sub,
            lhs,
            rhs,
            ..
        } => {
            if let (Expr::Branch(a), Expr::Branch(b)) = (lhs.as_ref(), rhs.as_ref()) {
                if a.kind == AccessKind::Voltage
                    && b.kind == AccessKind::Voltage
                    && reference(a)? == reference(b)?
                {
                    return Ok((&a.p, &b.p, 0.));
                }
            }
            if let Ok(level) = params.evaluate(lhs) {
                let (p, n, offset) = voltage_guard(rhs, params, reference)?;
                return Ok((n, p, -level - offset));
            }
            let (p, n, offset) = voltage_guard(lhs, params, reference)?;
            Ok((p, n, offset + params.evaluate(rhs)?))
        }
        _ => Err(Diagnostic::error(
            "VAMS-ELAB007",
            expr.span(),
            "expected a voltage difference and a constant threshold",
        )),
    }
}

// A transition operand can scale or select levels using a discrete variable.
// Bind its value at each assignment, never sample it during Newton iteration.
fn state_variable<'a>(
    expr: &'a Expr,
    variables: &BTreeMap<&str, NumericKind>,
    found: &mut Option<&'a str>,
) -> std::result::Result<(), Diagnostic> {
    match expr {
        Expr::Ident(s, _) if variables.contains_key(s.as_str()) => {
            if found.is_some_and(|name| name != s) {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    expr.span(),
                    "transition target depends on multiple state variables",
                ));
            }
            *found = Some(s);
        }
        Expr::Call { args, .. } => {
            for arg in args {
                state_variable(arg, variables, found)?;
            }
        }
        Expr::Unary { expr, .. } => state_variable(expr, variables, found)?,
        Expr::Binary { lhs, rhs, .. } => {
            state_variable(lhs, variables, found)?;
            state_variable(rhs, variables, found)?;
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => {
            for e in [cond, then_expr, else_expr] {
                state_variable(e, variables, found)?;
            }
        }
        _ => {}
    }
    Ok(())
}

fn flatten<'a>(stmt: &'a AnalogStmt, out: &mut Vec<&'a AnalogStmt>) {
    match stmt {
        AnalogStmt::Block { stmts, .. } => {
            for s in stmts {
                flatten(s, out);
            }
        }
        AnalogStmt::Empty(_) => {}
        s => out.push(s),
    }
}

fn statement_span(stmt: &AnalogStmt) -> Span {
    match stmt {
        AnalogStmt::For(header) => header.span,
        AnalogStmt::SystemTask(expr) => expr.span(),
        AnalogStmt::Block { span, .. }
        | AnalogStmt::Contribute { span, .. }
        | AnalogStmt::Assign { span, .. }
        | AnalogStmt::If { span, .. }
        | AnalogStmt::Event { span, .. }
        | AnalogStmt::Empty(span) => *span,
    }
}

/// Install a flat module or connectmodule using identically named circuit nodes.
/// Slots follow source event order. The returned guards go directly into
/// `Simulator::new`. Supported event bodies assign constant expressions to
/// scalar transition targets. Real and integer variables start at zero.
/// Delay, rise, fall and threshold expressions may use module parameters.
/// As in the frontend's analog IR, an omitted rise time defaults to 1 ps
/// and an omitted fall time defaults to the rise time.
pub fn bind_module(
    builder: CircuitBuilder,
    source: &str,
    name: &str,
    part: u32,
) -> Result<(CircuitBuilder, Vec<SsE2l>)> {
    bind_module_at(builder, source, Path::new("<vams>"), name, part)
}

/// Bind a module with its physical filename for driver and assignment diagnostics.
pub fn bind_module_at(
    mut builder: CircuitBuilder,
    source: &str,
    file: &Path,
    name: &str,
    part: u32,
) -> Result<(CircuitBuilder, Vec<SsE2l>)> {
    let mut events = DriverEvents::default();
    bind_driver(&mut builder, source, file, name, part, &mut events)?;
    Ok((builder, events.guards))
}

/// Event slots and guard-to-transition dependencies for one analog island.
#[derive(Default)]
pub struct DriverEvents {
    pub guards: Vec<SsE2l>,
    pub couplings: Vec<[Node; 2]>,
}

/// Append a flat driver in declaration order, retaining module-local electrical nets.
pub fn bind_driver(
    builder: &mut CircuitBuilder,
    source: &str,
    file: &Path,
    name: &str,
    part: u32,
    events: &mut DriverEvents,
) -> Result<()> {
    let ast = parse_vams(source).map_err(|ds| {
        error(
            ds.into_iter()
                .map(|d| source_message(file, d))
                .collect::<Vec<_>>()
                .join("\n"),
        )
    })?;
    bind_parsed_driver(builder, &ast, file, name, part, events)
}

/// Bind a driver parsed when its connect map was loaded.
pub fn bind_parsed_driver(
    builder: &mut CircuitBuilder,
    ast: &zams_vams::SourceFile,
    file: &Path,
    name: &str,
    part: u32,
    events: &mut DriverEvents,
) -> Result<()> {
    let diagnostic = |d| error(source_message(file, d));
    if let Some(d) = zams_vams::lint_source(ast, Default::default())
        .into_iter()
        .find(|d| d.severity == zams_vams::Severity::Error)
    {
        return Err(diagnostic(d));
    }
    let file: Arc<Path> = file.into();
    let location = |span: zams_vams::Span| SourceLine {
        file: file.clone(),
        line: span.line,
    };
    let mut drivers = ast.items.iter().filter_map(|item| match item {
        TopItem::Module(m) if m.name == name => {
            if let Some(instance) = m.instances.first() {
                return Some(Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    instance.span,
                    "flat event drivers do not support module instances",
                )));
            }
            if let Some(block) = m.generate_loops.first() {
                return Some(Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    block.span,
                    "flat event drivers do not support generate loops",
                )));
            }
            Some(Ok((&m.ports, &m.params, &m.nets, &m.analog_blocks)))
        }
        TopItem::ConnectModule(m) if m.name == name => {
            if let Some(assignment) = m.assignments.first() {
                return Some(Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    assignment.lhs_span,
                    "flat event drivers do not support continuous assignments",
                )));
            }
            Some(Ok((&m.ports, &m.params, &m.nets, &m.analog_blocks)))
        }
        _ => None,
    });
    let (ports, params, nets, blocks) = drivers
        .next()
        .ok_or_else(|| {
            error(format!(
                "{}: expected a flat VAMS module named {name}",
                file.display()
            ))
        })?
        .map_err(diagnostic)?;
    if drivers.next().is_some() {
        return Err(error(format!(
            "{}: ambiguous VAMS driver {name} (module and connectmodule)",
            file.display()
        )));
    }
    let disciplines = ast.disciplines();
    // A body declaration may complete a ranged port without repeating its range.
    let mut buses = BTreeSet::new();
    for port in ports {
        if port.bit_range.is_some_and(|r| r.msb != r.lsb) {
            buses.insert(port.name.as_str());
        }
    }
    for net in nets {
        if net.bit_range.is_some_and(|r| r.msb != r.lsb) {
            buses.extend(net.names.iter().map(String::as_str));
        }
    }
    let terminals: BTreeMap<_, _> = ports
        .iter()
        .map(|p| (p.name.as_str(), p.discipline.as_deref()))
        .chain(nets.iter().flat_map(|n| {
            n.names
                .iter()
                .map(|name| (name.as_str(), Some(n.discipline.as_str())))
        }))
        .collect();
    let check = |branch: &BranchAccess| {
        for name in std::iter::once(&branch.p).chain(branch.n.iter()) {
            if buses.contains(name.as_str()) {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    branch.span,
                    format!("flat event driver requires a scalar terminal, got bus '{name}'"),
                ));
            }
            match terminals.get(name.as_str()) {
                Some(Some(disc)) if !disciplines.is_electrical(disc) => return Err(Diagnostic::error(
                    "VAMS-L002", branch.span,
                    format!("analog branch requires an electrical terminal, got '{name}' with discipline '{disc}'"))),
                None if name != "0" && !name.eq_ignore_ascii_case("gnd") => return Err(Diagnostic::error(
                    "VAMS-ELAB007", branch.span, format!("undeclared terminal '{name}'"))),
                _ => {}
            }
        }
        Ok(())
    };
    let mut locals = BTreeMap::new();
    for net in nets
        .iter()
        .filter(|net| disciplines.is_electrical(&net.discipline))
    {
        for name in &net.names {
            if net.ground {
                locals.insert(name.as_str(), Some(GROUND));
            } else if !ports.iter().any(|port| port.name == *name)
                && name != "0"
                && !name.eq_ignore_ascii_case("gnd")
            {
                locals.entry(name.as_str()).or_insert(None);
            }
        }
    }
    let values = ParameterValues::from_defaults(params).map_err(diagnostic)?;
    let variables: BTreeMap<_, _> = nets
        .iter()
        .filter(|n| matches!(n.discipline.as_str(), "integer" | "real"))
        .flat_map(|n| {
            let kind = if n.discipline == "integer" {
                NumericKind::Integer
            } else {
                NumericKind::Real
            };
            n.names
                .iter()
                .filter(|s| !ports.iter().any(|p| p.name == **s))
                .map(move |s| (s.as_str(), kind))
        })
        .collect();
    let mut stmts = vec![];
    for block in blocks {
        flatten(&block.body, &mut stmts);
    }
    // Validate the entire driver before allocating circuit nodes or appending
    // events. Local indices keep contributions and assignments in source order.
    let mut transitions = Vec::new();
    let mut outputs = BTreeMap::<&str, Vec<_>>::new();
    for &s in &stmts {
        let AnalogStmt::Contribute { lhs, rhs, span } = s else {
            continue;
        };
        let Expr::Call {
            name,
            args,
            span: call,
        } = rhs
        else {
            return Err(diagnostic(Diagnostic::error(
                "VAMS-ELAB007",
                rhs.span(),
                "expected transition contribution",
            )));
        };
        if lhs.kind != AccessKind::Voltage || name != "transition" {
            return Err(diagnostic(Diagnostic::error(
                "VAMS-ELAB007",
                *call,
                "expected V(p,n) <+ transition(target[,delay,rise,fall])",
            )));
        }
        check(lhs).map_err(diagnostic)?;
        let timing = values.transition_timing(args, *call).map_err(diagnostic)?;
        let operand = &args[0];
        let mut variable = None;
        state_variable(operand, &variables, &mut variable).map_err(diagnostic)?;
        let initial = if let Some(v) = variable {
            values
                .with_variable(v, 0., variables[v], operand.span())
                .map_err(diagnostic)?
                .evaluate(operand)
        } else {
            values.evaluate(operand)
        }
        .map_err(diagnostic)?;
        if let Some(v) = variable {
            outputs
                .entry(v)
                .or_default()
                .push((transitions.len(), operand));
        }
        transitions.push((lhs, initial, timing, *span));
    }
    let unsupported =
        |s, msg| diagnostic(Diagnostic::error("VAMS-ELAB007", statement_span(s), msg));
    let mut pending = Vec::new();
    for s in stmts {
        if matches!(s, AnalogStmt::Contribute { .. }) {
            continue;
        }
        let AnalogStmt::Event { event, body, .. } = s else {
            return Err(unsupported(s, "expected a cross/above event"));
        };
        let (kind, expr, ttol, vtol) = match event {
            AnalogEvent::Cross {
                expr,
                dir,
                time_tol,
                expr_tol,
                ..
            } => {
                let kind = match values.cross_direction(dir.as_deref()).map_err(diagnostic)? {
                    1 => EventKind::Rising,
                    -1 => EventKind::Falling,
                    0 => EventKind::Either,
                    _ => return Err(unsupported(s, "invalid cross direction")),
                };
                (kind, expr, time_tol, expr_tol)
            }
            AnalogEvent::Above {
                expr,
                time_tol,
                expr_tol,
                ..
            } => (EventKind::Above, expr, time_tol, expr_tol),
            _ => return Err(unsupported(s, "expected a cross/above event")),
        };
        let ttol = values
            .event_tolerance(ttol.as_ref(), "time_tol")
            .map_err(diagnostic)?;
        // The solver refines the voltage root to floating-point resolution.
        values
            .event_tolerance(vtol.as_ref(), "expr_tol")
            .map_err(diagnostic)?;
        let (p, n, level) = voltage_guard(expr, &values, &|branch| {
            check(branch)?;
            // Cancel common references using the same ground as node binding.
            let n = branch.n.as_deref().unwrap_or("0");
            if n.eq_ignore_ascii_case("gnd") || locals.get(n) == Some(&Some(GROUND)) {
                Ok("0")
            } else {
                Ok(n)
            }
        })
        .map_err(diagnostic)?;
        if !level.is_finite() {
            return Err(diagnostic(Diagnostic::error(
                "VAMS-ELAB007",
                expr.span(),
                "non-finite event threshold",
            )));
        }
        let slot = u32::try_from(events.guards.len() + pending.len())
            .map_err(|_| unsupported(s, "too many VAMS events"))?;
        let mut assignments = Vec::new();
        let mut body_stmts = vec![];
        flatten(body, &mut body_stmts);
        for stmt in body_stmts {
            let AnalogStmt::Assign { lhs, rhs, span } = stmt else {
                return Err(unsupported(
                    stmt,
                    "expected event assignment to a transition target",
                ));
            };
            let ids = outputs.get(lhs.as_str()).ok_or_else(|| {
                diagnostic(Diagnostic::error(
                    "VAMS-ELAB007",
                    *span,
                    format!("unknown transition target {lhs}"),
                ))
            })?;
            let value = values.evaluate(rhs).map_err(diagnostic)?;
            let assigned = values
                .with_variable(lhs, value, variables[lhs.as_str()], rhs.span())
                .map_err(diagnostic)?;
            for &(index, operand) in ids {
                assignments.push((
                    index,
                    assigned.evaluate(operand).map_err(diagnostic)?,
                    *span,
                ));
            }
        }
        pending.push((slot, (p, n, level), kind, ttol, assignments));
    }

    // Allocate on first use so an unused declaration adds no floating row.
    let mut node = |builder: &mut CircuitBuilder, name: &str| match locals.get_mut(name) {
        Some(local) => *local.get_or_insert_with(|| builder.private_node()),
        None => builder.node(name),
    };
    let mut bound = Vec::with_capacity(transitions.len());
    for (lhs, initial, (delay, rise, fall), span) in transitions {
        let line = location(span);
        let p = node(builder, &lhs.p);
        let n = lhs.n.as_deref().map_or(GROUND, |s| node(builder, s));
        builder.record_source_line(p, line.clone());
        builder.record_source_line(n, line.clone());
        let id = builder.transition_voltage(p, n, initial, delay, rise, fall)?;
        builder.record_transition_line(id, line)?;
        bound.push((id, if p == GROUND { n } else { p }));
    }
    for (slot, (p, n, level), kind, ttol, assignments) in pending {
        let p = node(builder, p);
        let n = node(builder, n);
        let driver = AmsDriverHandle {
            net: AmsSignalId(slot as usize),
            ordinal: part,
        };
        let mut guard = cross(
            p,
            Threshold::Differential {
                reference: n,
                low: level,
                high: level,
            },
            part,
            slot,
            driver,
        )
        .vams_event(kind, ttol)?;
        for (index, value, span) in assignments {
            let (id, output) = bound[index];
            // The voltage stamp already connects both output terminals.
            events
                .couplings
                .push([if p == GROUND { n } else { p }, output]);
            guard.drive_transition_at(id, value, Some(location(span)))?;
        }
        events.guards.push(guard);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_solve::{Config, Simulator, Source};

    #[test]
    fn flat_driver_does_not_silently_drop_behavior_or_initialize_real_ports() {
        for (src, reason) in [
            (
                "module m(output electrical p);
                for (genvar i=0; i<1; i++) begin : lane
                    analog V(p) <+ transition(1);
                end endmodule",
                "generate",
            ),
            (
                "connectmodule m(input electrical p, output logic q);
                assign q = V(p) > 1; endconnectmodule",
                "continuous assignment",
            ),
            (
                "module m(x,p); input x; real x; output electrical p;
                analog V(p) <+ transition(x); endmodule",
                "unresolved",
            ),
        ] {
            let err = bind_module(CircuitBuilder::new(), src, "m", 0)
                .err()
                .unwrap()
                .to_string();
            assert!(err.contains(reason) && err.contains("<vams>:"), "{err}");
        }
    }

    #[test]
    fn default_parameter_status_and_unary_plus_preserve_driver_threshold() -> Result<()> {
        let src = "module m(input electrical clk, output electrical out);
            parameter real level=0.75;
            real state;
            analog begin
                @(cross(+V(clk) - ($param_given(level) ? 0.25 : level), 1)) state = 1;
                V(out) <+ transition(state, 0, 1p);
            end endmodule";
        let mut b = CircuitBuilder::new();
        let clk = b.node("clk");
        let out = b.node("out");
        b.voltage(clk, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        let (builder, guards) = bind_module(b, src, "m", 1)?;
        let mut sim = Simulator::new(builder.build()?, Config::default(), guards, true)?;
        let events = sim.advance(1e-9)?;
        assert_eq!(events.len(), 1);
        assert!((events[0].time - 7.5e-10).abs() < 1e-15);
        assert_eq!(sim.voltage(out), 1.);
        Ok(())
    }

    #[test]
    fn driver_uses_parameter_and_assignment_kinds_in_guards_and_ramps() -> Result<()> {
        let src = "discipline pin; potential Voltage; enddiscipline
            module driver(input pin clk, output pin out);
              parameter integer k=5/2;
              localparam real threshold=k/4.0;
              integer state;
              analog begin
                @(cross(V(clk)-threshold, 3/2, 0 && 1/0)) state = 5;
                V(out) <+ transition(pow(state/2, 2), 0, 1p);
              end
            endmodule";
        let mut b = CircuitBuilder::new();
        let clk = b.node("clk");
        let out = b.node("out");
        b.voltage(clk, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        let (builder, guards) = bind_module(b, src, "driver", 1)?;
        let mut sim = Simulator::new(builder.build()?, Config::default(), guards, true)?;
        let events = sim.advance(1e-9)?;
        assert_eq!(events.len(), 1);
        assert!((events[0].time - 5e-10).abs() < 1e-15);
        assert_eq!(sim.voltage(out), 4.);
        Ok(())
    }

    #[test]
    fn driver_locates_invalid_parameters_timings_and_terminals() {
        for (body, token, reason) in [
            ("parameter integer k=1.5;", "1.5", "32-bit"),
            ("parameter real k=1 ? 2 : missing;", "missing", "unresolved"),
            ("parameter real k=3+sqrt(-1);", "sqrt", "non-finite"),
            (
                "analog V(out) <+ transition(1, 2p, -1p);",
                "-",
                "transition rise",
            ),
            ("analog @(cross(V(out),1,1+ln(0))) ;", "ln", "time_tol"),
            ("analog @(above(V(out),0,-1)) ;", "-", "expr_tol"),
            ("analog @(above(V(out,bit_in))) ;", "V(", "logic"),
            ("analog V(bad) <+ transition(1);", "V(", "undeclared"),
        ] {
            let src = format!(
                "module driver(input logic bit_in, output electrical out);\n{body}\nendmodule"
            );
            let err = bind_module_at(
                CircuitBuilder::new(),
                &src,
                Path::new("edge.va"),
                "driver",
                1,
            )
            .err()
            .expect("invalid driver")
            .to_string();
            let col = body.find(token).unwrap() + 1;
            assert!(
                err.contains(&format!("edge.va:2:{col}:")) && err.contains(reason),
                "{err}"
            );
        }
    }
}
