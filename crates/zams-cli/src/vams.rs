//! Bind typed analog laws and scalar event-driven Verilog-AMS modules to a solver circuit. The
//! frontend AST retains event bodies and assignment order. All transient
//! state lives in the simulator, including delayed ramps during rollback.
mod device;
pub use device::TypedDevice;

use std::{collections::BTreeMap, path::Path, sync::Arc};
use zams_solve::{
    api::{AmsDriverHandle, AmsError, AmsSignalId},
    cross,
    vams::EventKind,
    CircuitBuilder, Node, Result, SourceLine, SsE2l, Threshold, GROUND,
};
use zams_vams::{
    parse_vams, AccessKind, AnalogEvent, AnalogStmt, BinaryOp, Expr, TopItem, UnaryOp,
};

fn error(msg: impl Into<String>) -> AmsError {
    AmsError::ProtocolViolation(msg.into())
}
type Values = BTreeMap<String, f64>;

fn constant(expr: &Expr, values: &Values) -> Result<f64> {
    let v = match expr {
        Expr::Number(v, _) => *v,
        Expr::Ident(s, _) => *values
            .get(s)
            .ok_or_else(|| error(format!("unknown constant {s}")))?,
        Expr::Call { name, args, .. } if name == "sqrt" && args.len() == 1 => {
            constant(&args[0], values)?.sqrt()
        }
        Expr::Unary { op, expr, .. } => {
            let v = constant(expr, values)?;
            match op {
                UnaryOp::Pos => v,
                UnaryOp::Neg => -v,
                UnaryOp::Not => f64::from(v == 0.),
            }
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            let a = constant(lhs, values)?;
            let b = constant(rhs, values)?;
            match op {
                BinaryOp::Add => a + b,
                BinaryOp::Sub => a - b,
                BinaryOp::Mul => a * b,
                BinaryOp::Div => a / b,
                BinaryOp::Pow => a.powf(b),
                BinaryOp::Eq => f64::from(a == b),
                BinaryOp::Ne => f64::from(a != b),
                BinaryOp::Lt => f64::from(a < b),
                BinaryOp::Le => f64::from(a <= b),
                BinaryOp::Gt => f64::from(a > b),
                BinaryOp::Ge => f64::from(a >= b),
                BinaryOp::And => f64::from(a != 0. && b != 0.),
                BinaryOp::Or => f64::from(a != 0. || b != 0.),
            }
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => constant(
            if constant(cond, values)? != 0. {
                then_expr
            } else {
                else_expr
            },
            values,
        )?,
        _ => return Err(error("expected a constant expression")),
    };
    if v.is_finite() {
        Ok(v)
    } else {
        Err(error("non-finite VAMS expression"))
    }
}

// Represent the guard as V(p,n) - level. Reversing the terminals also
// handles above(threshold - V(p,n)) with its original rising polarity.
fn voltage_guard<'a>(expr: &'a Expr, params: &Values) -> Result<(&'a str, &'a str, f64)> {
    match expr {
        Expr::Branch(b) if b.kind == AccessKind::Voltage => {
            Ok((&b.p, b.n.as_deref().unwrap_or("0"), 0.))
        }
        Expr::Unary {
            op: UnaryOp::Neg,
            expr,
            ..
        } => {
            let (p, n, level) = voltage_guard(expr, params)?;
            Ok((n, p, -level))
        }
        Expr::Binary {
            op: BinaryOp::Add,
            lhs,
            rhs,
            ..
        } => {
            let (guard, value) = if let Ok(value) = constant(lhs, params) {
                (rhs, value)
            } else {
                (lhs, constant(rhs, params)?)
            };
            let (p, n, offset) = voltage_guard(guard, params)?;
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
                    && a.n.as_deref().unwrap_or("0") == b.n.as_deref().unwrap_or("0")
                {
                    return Ok((&a.p, &b.p, 0.));
                }
            }
            if let Ok(level) = constant(lhs, params) {
                let (p, n, offset) = voltage_guard(rhs, params)?;
                return Ok((n, p, -level - offset));
            }
            let (p, n, offset) = voltage_guard(lhs, params)?;
            Ok((p, n, offset + constant(rhs, params)?))
        }
        _ => Err(error(
            "expected a voltage difference and a constant threshold",
        )),
    }
}

// A transition operand can scale or select levels using a discrete variable.
// Bind its value at each assignment, never sample it during Newton iteration.
fn state_variable<'a>(
    expr: &'a Expr,
    variables: &BTreeMap<&str, bool>,
    found: &mut Option<&'a str>,
) -> Result<()> {
    match expr {
        Expr::Ident(s, _) if variables.contains_key(s.as_str()) => {
            if found.is_some_and(|name| name != s) {
                return Err(error(
                    "transition target depends on multiple state variables",
                ));
            }
            *found = Some(s);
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
            ds.iter()
                .map(ToString::to_string)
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
    let file: Arc<Path> = file.into();
    let location = |span: zams_vams::Span| SourceLine {
        file: file.clone(),
        line: span.line,
    };
    let (ports, params, nets, blocks) = ast
        .items
        .iter()
        .find_map(|item| match item {
            TopItem::Module(m) if m.name == name && m.instances.is_empty() => {
                Some((&m.ports, &m.params, &m.nets, &m.analog_blocks))
            }
            TopItem::ConnectModule(m) if m.name == name => {
                Some((&m.ports, &m.params, &m.nets, &m.analog_blocks))
            }
            _ => None,
        })
        .ok_or_else(|| error(format!("expected a flat VAMS module named {name}")))?;
    let mut locals = BTreeMap::new();
    for net in nets.iter().filter(|net| net.discipline == "electrical") {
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
    // Allocate on first use so an unused declaration adds no floating row.
    let mut node = |builder: &mut CircuitBuilder, name: &str| match locals.get_mut(name) {
        Some(local) => *local.get_or_insert_with(|| builder.private_node()),
        None => builder.node(name),
    };
    let mut values = Values::new();
    for param in params {
        values.insert(param.name.clone(), constant(&param.default, &values)?);
    }
    let variables: BTreeMap<_, _> = nets
        .iter()
        .filter(|n| matches!(n.discipline.as_str(), "integer" | "real"))
        .flat_map(|n| {
            n.names
                .iter()
                .map(|s| (s.as_str(), n.discipline == "integer"))
        })
        .collect();
    let mut stmts = vec![];
    for block in blocks {
        flatten(&block.body, &mut stmts);
    }
    let mut outputs = BTreeMap::<&str, Vec<_>>::new();
    for &s in &stmts {
        let AnalogStmt::Contribute { lhs, rhs, span } = s else {
            continue;
        };
        let Expr::Call { name, args, .. } = rhs else {
            return Err(error("expected transition contribution"));
        };
        if lhs.kind != AccessKind::Voltage || name != "transition" || !(1..=4).contains(&args.len())
        {
            return Err(error(
                "expected V(p,n) <+ transition(target[,delay,rise,fall])",
            ));
        }
        let operand = &args[0];
        let mut variable = None;
        state_variable(operand, &variables, &mut variable)?;
        let mut initial_values = values.clone();
        if let Some(v) = variable {
            initial_values.insert(v.into(), 0.);
        }
        let initial = constant(operand, &initial_values)?;
        let arg = |i, default| {
            args.get(i)
                .map(|e| constant(e, &values))
                .transpose()
                .map(|v| v.unwrap_or(default))
        };
        let delay = arg(1, 0.)?;
        let rise = arg(2, 1e-12)?;
        let fall = arg(3, rise)?;
        let line = location(*span);
        let p = node(builder, &lhs.p);
        let n = lhs.n.as_deref().map_or(GROUND, |s| node(builder, s));
        builder.record_source_line(p, line.clone());
        builder.record_source_line(n, line.clone());
        let id = builder.transition_voltage(p, n, initial, delay, rise, fall)?;
        builder.record_transition_line(id, line)?;
        if let Some(v) = variable {
            outputs
                .entry(v)
                .or_default()
                .push((id, operand, if p == GROUND { n } else { p }));
        }
    }
    for s in stmts {
        if matches!(s, AnalogStmt::Contribute { .. }) {
            continue;
        }
        let AnalogStmt::Event { event, body, .. } = s else {
            return Err(error("expected a cross/above event"));
        };
        let (kind, expr, ttol, vtol) = match event {
            AnalogEvent::Cross {
                expr,
                dir,
                time_tol,
                expr_tol,
                ..
            } => {
                let kind = match zams_vams::ir::cross_direction(dir.as_deref(), &values)
                    .map_err(|d| error(format!("{}:{d}", file.display())))?
                {
                    1 => EventKind::Rising,
                    -1 => EventKind::Falling,
                    0 => EventKind::Either,
                    _ => return Err(error("invalid cross direction")),
                };
                (kind, expr, time_tol, expr_tol)
            }
            AnalogEvent::Above {
                expr,
                time_tol,
                expr_tol,
                ..
            } => (EventKind::Above, expr, time_tol, expr_tol),
            _ => return Err(error("expected a cross/above event")),
        };
        let tolerance = |e: &Option<Expr>| -> Result<f64> {
            let tol = e
                .as_ref()
                .map(|e| constant(e, &values))
                .transpose()?
                .unwrap_or(0.);
            if tol < 0. {
                return Err(error("negative event tolerance"));
            }
            Ok(tol)
        };
        let ttol = tolerance(ttol)?;
        // The solver refines the voltage root to floating-point resolution.
        tolerance(vtol)?;
        let (p, n, level) = voltage_guard(expr, &values)?;
        let p = node(builder, p);
        let n = node(builder, n);
        let slot = u32::try_from(events.guards.len()).map_err(|_| error("too many VAMS events"))?;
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
        let mut body_stmts = vec![];
        flatten(body, &mut body_stmts);
        for stmt in body_stmts {
            let AnalogStmt::Assign { lhs, rhs, span } = stmt else {
                return Err(error("expected event assignment to a transition target"));
            };
            let ids = outputs
                .get(lhs.as_str())
                .ok_or_else(|| error(format!("unknown transition target {lhs}")))?;
            let value = constant(rhs, &values)?;
            let mut assigned = values.clone();
            assigned.insert(
                lhs.clone(),
                if variables[lhs.as_str()] {
                    value.round()
                } else {
                    value
                },
            );
            for &(id, operand, output) in ids {
                // The voltage stamp already connects both output terminals.
                events
                    .couplings
                    .push([if p == GROUND { n } else { p }, output]);
                guard.drive_transition_at(
                    id,
                    constant(operand, &assigned)?,
                    Some(location(*span)),
                )?;
            }
        }
        events.guards.push(guard);
    }
    Ok(())
}
