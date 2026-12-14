//! Lowered Analog IR ready for `zams-solve` or OpenVAF `.va` emission.

use crate::ast::*;
use crate::typed::constant::{fold_constant, Number, Parameters};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

/// Lowered analog intermediate representation for an elaborated hierarchy.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AnalogIr {
    pub module_name: String,
    /// External electrical terminals in positional connection order.
    pub nodes: Vec<String>,
    pub internal_nodes: Vec<String>,
    /// Nominal values of all parameters, including flattened localparams.
    pub params: BTreeMap<String, f64>,
    /// Symbolic parameter and localparam declarations in dependency order.
    pub parameter_declarations: Vec<String>,
    pub elements: Vec<AnalogElement>,
}

/// Individual lowered analog primitive or behavioral contribution.
/// Numeric primitive fields describe the default operating point. The symbolic
/// RHS retains parameter dependencies for compilation with model overrides.
#[derive(Clone, Debug, PartialEq)]
pub enum AnalogElement {
    Conditional {
        condition: String,
        then_branch: Vec<AnalogElement>,
        else_branch: Vec<AnalogElement>,
    },
    Resistor {
        instance: String,
        p: String,
        n: String,
        rhs: String,
        resistance: f64,
    },
    Capacitor {
        instance: String,
        p: String,
        n: String,
        rhs: String,
        capacitance: f64,
    },
    VoltageSource {
        instance: String,
        p: String,
        n: String,
        rhs: String,
        voltage: f64,
    },
    CurrentSource {
        instance: String,
        p: String,
        n: String,
        rhs: String,
        current: f64,
    },
    Ddt {
        instance: String,
        p: String,
        n: String,
        rhs: String,
        gain: f64,
        arg_p: String,
        arg_n: String,
    },
    CrossEvent {
        instance: String,
        expr: String,
        arguments: Vec<String>,
        dir: i32,
        time_tol: Option<f64>,
        expr_tol: Option<f64>,
    },
    AboveEvent {
        instance: String,
        expr: String,
        arguments: Vec<String>,
        time_tol: Option<f64>,
        expr_tol: Option<f64>,
    },
    Transition {
        instance: String,
        p: String,
        n: String,
        target: String,
        rhs: String,
        delay: f64,
        tr: f64,
        tf: f64,
    },
    BehavioralContrib {
        instance: String,
        kind: AccessKind,
        p: String,
        n: String,
        rhs: String,
    },
}

impl AnalogIr {
    /// Emits a clean Verilog-A / OpenVAF `.va` module from this lowered IR.
    pub fn emit_openvaf_va(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(out, "`include \"disciplines.vams\"");
        let name = if self.module_name.is_empty() {
            "zams_analog_top"
        } else {
            &self.module_name
        };
        let ports = self.nodes.join(", ");
        let _ = writeln!(out, "module {name}({ports});");
        if !self.nodes.is_empty() {
            let _ = writeln!(out, "  inout {ports};");
            let _ = writeln!(out, "  electrical {ports};");
        }
        if !self.internal_nodes.is_empty() {
            let _ = writeln!(out, "  electrical {};", self.internal_nodes.join(", "));
        }
        for declaration in &self.parameter_declarations {
            let _ = writeln!(out, "  {declaration}");
        }
        let _ = writeln!(out, "  analog begin");
        emit_elements(&mut out, &self.elements, 2);
        let _ = writeln!(out, "  end");
        let _ = writeln!(out, "endmodule");
        out
    }
}

// Verilog-A uses an omitted negative terminal for the reference. Reversing
// a branch negates both reads and contributions, including voltage sources.
fn branch_terminals(p: &str, n: &str) -> Option<(String, bool)> {
    match (p, n) {
        _ if p == n => None,
        ("0", _) => Some((n.to_owned(), true)),
        (_, "0") => Some((p.to_owned(), false)),
        _ => Some((format!("{p}, {n}"), false)),
    }
}

fn access(kind: AccessKind) -> &'static str {
    match kind {
        AccessKind::Voltage => "V",
        AccessKind::Current => "I",
    }
}

fn emit_contribution(
    out: &mut String,
    indent: &str,
    kind: AccessKind,
    p: &str,
    n: &str,
    rhs: &str,
) {
    if let Some((terminals, reversed)) = branch_terminals(p, n) {
        let acc = access(kind);
        if reversed {
            let _ = writeln!(out, "{indent}{acc}({terminals}) <+ -({rhs});");
        } else {
            let _ = writeln!(out, "{indent}{acc}({terminals}) <+ {rhs};");
        }
    }
}

fn emit_elements(out: &mut String, elements: &[AnalogElement], depth: usize) {
    let indent = "  ".repeat(depth);
    for elem in elements {
        match elem {
            AnalogElement::Conditional {
                condition,
                then_branch,
                else_branch,
            } => {
                let _ = writeln!(out, "{indent}if ({condition}) begin");
                emit_elements(out, then_branch, depth + 1);
                if !else_branch.is_empty() {
                    let _ = writeln!(out, "{indent}end else begin");
                    emit_elements(out, else_branch, depth + 1);
                }
                let _ = writeln!(out, "{indent}end");
            }
            AnalogElement::Resistor { p, n, rhs, .. }
            | AnalogElement::Capacitor { p, n, rhs, .. }
            | AnalogElement::CurrentSource { p, n, rhs, .. }
            | AnalogElement::Ddt { p, n, rhs, .. } => {
                emit_contribution(out, &indent, AccessKind::Current, p, n, rhs);
            }
            AnalogElement::VoltageSource { p, n, rhs, .. }
            | AnalogElement::Transition { p, n, rhs, .. } => {
                emit_contribution(out, &indent, AccessKind::Voltage, p, n, rhs);
            }
            AnalogElement::BehavioralContrib {
                kind, p, n, rhs, ..
            } => {
                emit_contribution(out, &indent, *kind, p, n, rhs);
            }
            AnalogElement::CrossEvent {
                expr, arguments, ..
            } => {
                emit_event(out, &indent, "cross", expr, arguments);
            }
            AnalogElement::AboveEvent {
                expr, arguments, ..
            } => {
                emit_event(out, &indent, "above", expr, arguments);
            }
        }
    }
}

fn emit_event(out: &mut String, indent: &str, name: &str, expr: &str, arguments: &[String]) {
    let _ = write!(out, "{indent}@({name}({expr}");
    for arg in arguments {
        let _ = write!(out, ", {arg}");
    }
    out.push_str(")) ;\n");
}

#[derive(Clone, Copy)]
pub(crate) struct EmitScope<'a> {
    pub prefix: &'a str,
    pub params: &'a Parameters,
    pub nature_tolerances: &'a BTreeMap<String, Option<f64>>,
}

// An underscore separates path components. Both escape characters are encoded
// inside components, keeping the generated name a legal Verilog-A identifier.
pub(crate) fn path_component(name: &str) -> String {
    name.replace('$', "$d").replace('_', "$u")
}

pub(crate) fn qualified(prefix: &str, name: &str) -> String {
    format!("{prefix}_{}", path_component(name))
}

pub(crate) fn map_node(
    name: &str,
    port_map: &BTreeMap<String, String>,
    inst_prefix: &str,
) -> String {
    if let Some(mapped) = port_map.get(name) {
        mapped.clone()
    } else if name == "0" || name.eq_ignore_ascii_case("gnd") {
        "0".into()
    } else if inst_prefix.is_empty() {
        name.to_string()
    } else {
        qualified(inst_prefix, name)
    }
}

pub(crate) fn lower_stmt(
    scope: EmitScope<'_>,
    stmt: &AnalogStmt,
    resolve: &crate::elab::NodeResolver<'_>,
    nodes: &mut BTreeSet<String>,
    elements: &mut Vec<AnalogElement>,
) -> Result<(), Diagnostic> {
    let (inst_prefix, params) = (scope.prefix, scope.params);
    let mut node = |branch: &BranchAccess| {
        let (p, n) = branch.resolved_nodes(resolve)?;
        if p != n {
            for name in [&p, &n] {
                if name != "0" {
                    nodes.insert(name.clone());
                }
            }
        }
        Ok((p, n))
    };
    match stmt {
        AnalogStmt::Block { stmts, .. } => {
            for s in stmts {
                lower_stmt(scope, s, resolve, nodes, elements)?;
            }
        }
        AnalogStmt::Event { event, body, .. } => {
            let arguments = |args: &[Option<&Expr>]| {
                args.iter()
                    .flatten()
                    .map(|e| scope.constant(e))
                    .collect::<Result<Vec<_>, _>>()
            };
            let element = match event {
                AnalogEvent::Cross {
                    expr,
                    dir,
                    time_tol,
                    expr_tol,
                    span,
                } => {
                    check_event_body(body, *span)?;
                    AnalogElement::CrossEvent {
                        instance: inst_prefix.to_string(),
                        expr: format_expr(expr, &mut node, scope)?,
                        dir: resolve_direction(dir.as_deref(), params)?,
                        arguments: arguments(&[
                            dir.as_deref(),
                            time_tol.as_ref(),
                            expr_tol.as_ref(),
                        ])?,
                        time_tol: constant_arg(time_tol.as_ref(), params, "time_tol")?,
                        expr_tol: constant_arg(expr_tol.as_ref(), params, "expr_tol")?,
                    }
                }
                AnalogEvent::Above {
                    expr,
                    time_tol,
                    expr_tol,
                    span,
                } => {
                    check_event_body(body, *span)?;
                    AnalogElement::AboveEvent {
                        arguments: arguments(&[time_tol.as_ref(), expr_tol.as_ref()])?,
                        instance: inst_prefix.to_string(),
                        expr: format_expr(expr, &mut node, scope)?,
                        time_tol: constant_arg(time_tol.as_ref(), params, "time_tol")?,
                        expr_tol: constant_arg(expr_tol.as_ref(), params, "expr_tol")?,
                    }
                }
                AnalogEvent::Timer { span, .. } => return Err(unsupported_event("timer", *span)),
                AnalogEvent::InitialStep(span) => {
                    return Err(unsupported_event("initial_step", *span))
                }
                AnalogEvent::FinalStep(span) => return Err(unsupported_event("final_step", *span)),
            };
            elements.push(element);
        }
        AnalogStmt::If {
            cond,
            then_branch,
            else_branch,
            ..
        } => {
            let condition = format_expr(cond, &mut node, scope)?;
            let mut yes = Vec::new();
            let mut no = Vec::new();
            lower_stmt(scope, then_branch, resolve, nodes, &mut yes)?;
            if let Some(branch) = else_branch {
                lower_stmt(scope, branch, resolve, nodes, &mut no)?;
            }
            elements.push(AnalogElement::Conditional {
                condition,
                then_branch: yes,
                else_branch: no,
            });
        }
        AnalogStmt::Contribute { lhs, rhs, .. } => {
            let (p, n) = node(lhs)?;
            if p == n {
                crate::elab::check_shorted_branch(lhs, rhs, params)?;
                if lhs.kind == AccessKind::Voltage {
                    return Ok(());
                }
            }
            let rendered = format_expr(rhs, &mut node, scope)?;
            if let Expr::Call { name, args, span } = rhs {
                if name == "transition" && lhs.kind == AccessKind::Voltage {
                    let (delay, tr, tf) = transition_timing(args, *span, params)?;
                    elements.push(AnalogElement::Transition {
                        instance: inst_prefix.to_string(),
                        p,
                        n,
                        rhs: rendered,
                        target: format_expr(&args[0], &mut node, scope)?,
                        delay,
                        tr,
                        tf,
                    });
                    return Ok(());
                }
            }

            if let Some(elem) = try_lower_primitive(
                inst_prefix,
                lhs.kind,
                (&p, &n),
                rhs,
                &rendered,
                &mut node,
                params,
            ) {
                elements.push(elem);
            } else {
                elements.push(AnalogElement::BehavioralContrib {
                    instance: inst_prefix.to_string(),
                    kind: lhs.kind,
                    p,
                    n,
                    rhs: rendered,
                });
            }
        }
        AnalogStmt::Assign { lhs, span, .. } => {
            return Err(Diagnostic::error(
                "VAMS-ELAB005",
                *span,
                format!("analog IR does not support assignment to variable '{lhs}'"),
            ));
        }
        AnalogStmt::Empty(_) => {}
    }
    Ok(())
}

fn check_event_body(body: &AnalogStmt, span: Span) -> Result<(), Diagnostic> {
    match body {
        AnalogStmt::Empty(_) => Ok(()),
        AnalogStmt::Block { stmts, .. } => stmts.iter().try_for_each(|s| check_event_body(s, span)),
        _ => Err(Diagnostic::error(
            "VAMS-ELAB006",
            span,
            "analog IR does not support a non-empty cross/above event body",
        )),
    }
}

fn constant_arg(
    expr: Option<&Expr>,
    params: &Parameters,
    name: &str,
) -> Result<Option<f64>, Diagnostic> {
    expr.map(|e| {
        eval_with_params(e, params)
            .filter(|v| v.is_finite())
            .ok_or_else(|| {
                Diagnostic::error(
                    "VAMS-ELAB007",
                    e.span(),
                    format!("{name} must be a finite constant"),
                )
            })
    })
    .transpose()
}

fn transition_timing(
    args: &[Expr],
    span: Span,
    params: &Parameters,
) -> Result<(f64, f64, f64), Diagnostic> {
    if !(1..=4).contains(&args.len()) {
        return Err(Diagnostic::error(
            "VAMS-ELAB007",
            span,
            "expected transition(target[, delay, rise, fall])",
        ));
    }
    let delay = constant_arg(args.get(1), params, "transition delay")?.unwrap_or(0.);
    let rise = constant_arg(args.get(2), params, "transition rise")?.unwrap_or(1e-12);
    let fall = constant_arg(args.get(3), params, "transition fall")?.unwrap_or(rise);
    Ok((delay, rise, fall))
}

/// Resolve a cross direction in the parameter environment of its module.
pub fn cross_direction(
    expr: Option<&Expr>,
    params: &BTreeMap<String, f64>,
) -> Result<i32, Diagnostic> {
    resolve_direction(expr, params)
}

fn resolve_direction<T: Copy + Into<Number>>(
    expr: Option<&Expr>,
    params: &BTreeMap<String, T>,
) -> Result<i32, Diagnostic> {
    let Some(e) = expr else { return Ok(0) };
    match eval_with_params(e, params) {
        Some(-1.) => Ok(-1),
        Some(0.) => Ok(0),
        Some(1.) => Ok(1),
        _ => Err(Diagnostic::error(
            "VAMS-ELAB007",
            e.span(),
            "cross direction must be a constant -1, 0, or +1",
        )),
    }
}

fn unsupported_event(name: &str, span: Span) -> Diagnostic {
    Diagnostic::error(
        "VAMS-ELAB004",
        span,
        format!("analog IR does not support the '{name}' event guard"),
    )
}

fn try_lower_primitive(
    inst: &str,
    kind: AccessKind,
    (p, n): (&str, &str),
    rhs: &Expr,
    rendered: &str,
    node: &mut impl FnMut(&BranchAccess) -> Result<(String, String), Diagnostic>,
    params: &Parameters,
) -> Option<AnalogElement> {
    // Constant voltage / current source
    if let Some(val) = eval_with_params(rhs, params) {
        return Some(match kind {
            AccessKind::Voltage => AnalogElement::VoltageSource {
                instance: inst.to_string(),
                rhs: rendered.to_owned(),
                p: p.to_string(),
                n: n.to_string(),
                voltage: val,
            },
            AccessKind::Current => AnalogElement::CurrentSource {
                instance: inst.to_string(),
                rhs: rendered.to_owned(),
                p: p.to_string(),
                n: n.to_string(),
                current: val,
            },
        });
    }

    // I(p,n) <+ V(p,n) / R  => Resistor
    if kind == AccessKind::Current {
        if let Expr::Binary {
            op: BinaryOp::Div,
            lhs: num,
            rhs: den,
            ..
        } = rhs
        {
            if let (Expr::Branch(b), Some(r)) = (num.as_ref(), eval_with_params(den, params)) {
                if b.kind == AccessKind::Voltage && r > 0.0 {
                    let (bp, bn) = node(b).ok()?;
                    if bp == p && bn == n {
                        return Some(AnalogElement::Resistor {
                            instance: inst.to_string(),
                            rhs: rendered.to_owned(),
                            p: p.to_string(),
                            n: n.to_string(),
                            resistance: r,
                        });
                    }
                }
            }
        }

        // I(p,n) <+ C * ddt(V(p,n))  => Capacitor or general Ddt
        if let Expr::Binary {
            op: BinaryOp::Mul,
            lhs,
            rhs,
            ..
        } = rhs
        {
            let (coeff, call) = if let Some(c) = eval_with_params(lhs, params) {
                (Some(c), rhs.as_ref())
            } else if let Some(c) = eval_with_params(rhs, params) {
                (Some(c), lhs.as_ref())
            } else {
                (None, rhs.as_ref())
            };
            if let (Some(c), Expr::Call { name, args, .. }) = (coeff, call) {
                if name == "ddt" && args.len() == 1 {
                    if let Expr::Branch(b) = &args[0] {
                        if b.kind == AccessKind::Voltage {
                            let (bp, bn) = node(b).ok()?;
                            if bp == p && bn == n {
                                return Some(AnalogElement::Capacitor {
                                    instance: inst.to_string(),
                                    rhs: rendered.to_owned(),
                                    p: p.to_string(),
                                    n: n.to_string(),
                                    capacitance: c,
                                });
                            }
                            return Some(AnalogElement::Ddt {
                                instance: inst.to_string(),
                                rhs: rendered.to_owned(),
                                p: p.to_string(),
                                n: n.to_string(),
                                gain: c,
                                arg_p: bp,
                                arg_n: bn,
                            });
                        }
                    }
                }
            }
        }
    }

    None
}

pub(crate) fn eval_with_params<T: Copy + Into<Number>>(
    expr: &Expr,
    params: &BTreeMap<String, T>,
) -> Option<f64> {
    fold_constant(expr, params).ok().map(|n| n.value)
}

impl EmitScope<'_> {
    fn validate_call(
        self,
        name: &str,
        args: &[Expr],
        span: Span,
    ) -> Result<Option<crate::LaplaceTolerance>, Diagnostic> {
        let params = self.params;
        let mut tolerance = None;
        match (name, args) {
            ("transition", _) => {
                transition_timing(args, span, params)?;
            }
            ("absdelay", _) => match args {
                [_, td] => {
                    crate::typed::delay_duration(td, params)?;
                }
                [_, td, max] => {
                    let limit = crate::typed::delay_duration(max, params)?;
                    // The three-argument form also permits a varying delay.
                    if eval_with_params(td, params).is_some_and(|v| v < 0. || v > limit) {
                        return Err(Diagnostic::error(
                            "VAMS-ELAB007",
                            td.span(),
                            "absdelay td must be between zero and maxdelay",
                        ));
                    }
                }
                _ => {
                    return Err(Diagnostic::error(
                        "VAMS-ELAB007",
                        span,
                        "expected absdelay(input, td [, maxdelay])",
                    ))
                }
            },
            // Verilog-A also accepts tolerance, initial condition and reset
            // arguments that the native scalar evaluator cannot bind.
            ("ddt", _) if !(1..=2).contains(&args.len()) => {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    span,
                    "expected ddt(input [, abstol])",
                ))
            }
            ("idt", _) if !(1..=4).contains(&args.len()) => {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    span,
                    "expected idt(input [, initial_condition [, assert [, abstol]]])",
                ))
            }
            ("ddt", [_, tol]) | ("idt", [_, _, _, tol]) => {
                tolerance = Some(crate::typed::resolve_tolerance(
                    name,
                    tol,
                    params,
                    self.nature_tolerances,
                )?);
            }
            _ if crate::typed::is_laplace(name) => {
                tolerance = crate::typed::resolve_laplace(
                    name,
                    args,
                    span,
                    params,
                    self.nature_tolerances,
                )?
                .tolerance;
            }
            _ => {}
        }
        Ok(tolerance)
    }

    pub fn constant(self, expr: &Expr) -> Result<String, Diagnostic> {
        format_expr(
            expr,
            &mut |branch| {
                Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    branch.span,
                    "branch access in constant expression",
                ))
            },
            self,
        )
    }
}

fn format_expr(
    expr: &Expr,
    node: &mut impl FnMut(&BranchAccess) -> Result<(String, String), Diagnostic>,
    scope: EmitScope<'_>,
) -> Result<String, Diagnostic> {
    let (inst, params) = (scope.prefix, scope.params);
    Ok(match expr {
        Expr::Array(values, _) => {
            let elements: Vec<_> = values
                .iter()
                .map(|e| format_expr(e, node, scope))
                .collect::<Result<_, _>>()?;
            format!("'{{{}}}", elements.join(", "))
        }
        Expr::Number(n, literal) if literal.kind == NumericKind::Integer => format!("{n}"),
        Expr::Number(n, _) => format!("{n:e}"),
        Expr::StringLit(s, _) => format!("\"{s}\""),
        Expr::Ident(s, _) if !inst.is_empty() && params.contains_key(s) => qualified(inst, s),
        Expr::Ident(s, _) if params.contains_key(s) || s.starts_with('$') => s.clone(),
        Expr::Ident(s, span) => {
            return Err(Diagnostic::error(
                "VAMS-ELAB007",
                *span,
                format!("unresolved parameter '{s}'"),
            ))
        }
        Expr::Branch(b) => {
            let acc = access(b.kind);
            let (p, n) = node(b)?;
            match branch_terminals(&p, &n) {
                Some((terminals, true)) => format!("(-{acc}({terminals}))"),
                Some((terminals, false)) => format!("{acc}({terminals})"),
                None => "0.0".into(),
            }
        }
        Expr::Call { name, args, span } => {
            let tolerance = scope.validate_call(name, args, *span)?;
            let rendered: Vec<String> = args
                .iter()
                .enumerate()
                .map(|(i, a)| {
                    // Only standard natures exist in the emitted include.
                    if i + 1 == args.len()
                        && matches!(a, Expr::Ident(id, _) if !params.contains_key(id))
                    {
                        match &tolerance {
                            Some(crate::LaplaceTolerance::Absolute(v)) => {
                                return Ok(format!("{v:e}"))
                            }
                            Some(crate::LaplaceTolerance::Nature(n)) => return Ok(n.clone()),
                            None => {}
                        }
                    }
                    if i == 1
                        && matches!(name.as_str(), "laplace_zp" | "laplace_zd")
                        && matches!(a, Expr::Array(zeros, _) if zeros.is_empty())
                    {
                        Ok(String::new()) // LRM null zeros argument.
                    } else {
                        format_expr(a, node, scope)
                    }
                })
                .collect::<Result<_, _>>()?;
            format!("{name}({})", rendered.join(", "))
        }
        Expr::Unary { op, expr, .. } => {
            let sym = match op {
                UnaryOp::Neg => "-",
                UnaryOp::Pos => "+",
                UnaryOp::Not => "!",
            };
            format!("({sym}{})", format_expr(expr, node, scope)?)
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            let sym = match op {
                BinaryOp::Add => "+",
                BinaryOp::Sub => "-",
                BinaryOp::Mul => "*",
                BinaryOp::Div => "/",
                BinaryOp::Pow => "**",
                BinaryOp::Lt => "<",
                BinaryOp::Le => "<=",
                BinaryOp::Gt => ">",
                BinaryOp::Ge => ">=",
                BinaryOp::Eq => "==",
                BinaryOp::Ne => "!=",
                BinaryOp::And => "&&",
                BinaryOp::Or => "||",
            };
            format!(
                "({} {sym} {})",
                format_expr(lhs, node, scope)?,
                format_expr(rhs, node, scope)?
            )
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => format!(
            "({} ? {} : {})",
            format_expr(cond, node, scope)?,
            format_expr(then_expr, node, scope)?,
            format_expr(else_expr, node, scope)?
        ),
    })
}
