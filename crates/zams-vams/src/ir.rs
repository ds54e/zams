//! Lowered Analog IR ready for `zams-solve` or OpenVAF `.va` emission.

use crate::ast::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

/// Lowered analog intermediate representation for an elaborated hierarchy.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AnalogIr {
    pub module_name: String,
    /// External electrical terminals in positional connection order.
    pub nodes: Vec<String>,
    pub internal_nodes: Vec<String>,
    pub params: BTreeMap<String, f64>,
    pub elements: Vec<AnalogElement>,
}

/// Individual lowered analog primitive or behavioral contribution.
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
        resistance: f64,
    },
    Capacitor {
        instance: String,
        p: String,
        n: String,
        capacitance: f64,
    },
    VoltageSource {
        instance: String,
        p: String,
        n: String,
        voltage: f64,
    },
    CurrentSource {
        instance: String,
        p: String,
        n: String,
        current: f64,
    },
    Ddt {
        instance: String,
        p: String,
        n: String,
        gain: f64,
        arg_p: String,
        arg_n: String,
    },
    CrossEvent {
        instance: String,
        expr: String,
        dir: i32,
        time_tol: Option<f64>,
        expr_tol: Option<f64>,
    },
    AboveEvent {
        instance: String,
        expr: String,
        time_tol: Option<f64>,
        expr_tol: Option<f64>,
    },
    Transition {
        instance: String,
        p: String,
        n: String,
        target: String,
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
        for (k, v) in &self.params {
            let _ = writeln!(out, "  parameter real {k} = {v:e};");
        }
        let _ = writeln!(out, "  analog begin");
        emit_elements(&mut out, &self.elements, 2);
        let _ = writeln!(out, "  end");
        let _ = writeln!(out, "endmodule");
        out
    }
}

fn branch_terminals(p: &str, n: &str) -> String {
    if n == "0" {
        p.to_owned()
    } else {
        format!("{p}, {n}")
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
            AnalogElement::Resistor {
                p, n, resistance, ..
            } => {
                let terminals = branch_terminals(p, n);
                let _ = writeln!(
                    out,
                    "{indent}I({terminals}) <+ V({terminals}) / ({resistance:e});"
                );
            }
            AnalogElement::Capacitor {
                p, n, capacitance, ..
            } => {
                let terminals = branch_terminals(p, n);
                let _ = writeln!(
                    out,
                    "{indent}I({terminals}) <+ ({capacitance:e}) * ddt(V({terminals}));"
                );
            }
            AnalogElement::VoltageSource { p, n, voltage, .. } => {
                let terminals = branch_terminals(p, n);
                let _ = writeln!(out, "{indent}V({terminals}) <+ {voltage:e};");
            }
            AnalogElement::CurrentSource { p, n, current, .. } => {
                let terminals = branch_terminals(p, n);
                let _ = writeln!(out, "{indent}I({terminals}) <+ {current:e};");
            }
            AnalogElement::Ddt {
                p,
                n,
                gain,
                arg_p,
                arg_n,
                ..
            } => {
                let terminals = branch_terminals(p, n);
                let input = branch_terminals(arg_p, arg_n);
                let _ = writeln!(
                    out,
                    "{indent}I({terminals}) <+ ({gain:e}) * ddt(V({input}));"
                );
            }
            AnalogElement::CrossEvent {
                expr,
                dir,
                time_tol,
                expr_tol,
                ..
            } => {
                let _ = write!(out, "{indent}@(cross({expr}, {dir}");
                emit_tolerances(out, *time_tol, *expr_tol);
            }
            AnalogElement::AboveEvent {
                expr,
                time_tol,
                expr_tol,
                ..
            } => {
                let _ = write!(out, "{indent}@(above({expr}");
                emit_tolerances(out, *time_tol, *expr_tol);
            }
            AnalogElement::Transition {
                p,
                n,
                target,
                delay,
                tr,
                tf,
                ..
            } => {
                let terminals = branch_terminals(p, n);
                let _ = writeln!(
                    out,
                    "{indent}V({terminals}) <+ transition({target}, {delay:e}, {tr:e}, {tf:e});"
                );
            }
            AnalogElement::BehavioralContrib {
                kind, p, n, rhs, ..
            } => {
                let terminals = branch_terminals(p, n);
                let acc = match kind {
                    AccessKind::Voltage => "V",
                    AccessKind::Current => "I",
                };
                let _ = writeln!(out, "{indent}{acc}({terminals}) <+ {rhs};");
            }
        }
    }
}

fn emit_tolerances(out: &mut String, time_tol: Option<f64>, expr_tol: Option<f64>) {
    for tol in [time_tol, expr_tol].into_iter().flatten() {
        let _ = write!(out, ", {tol:e}");
    }
    out.push_str(")) ;\n");
}

/// Lowers an analog block of a module instance into [`AnalogIr`] elements.
pub(crate) fn lower_analog_block(
    inst_prefix: &str,
    block: &AnalogBlock,
    port_map: &BTreeMap<String, String>,
    params: &BTreeMap<String, f64>,
    nodes: &mut BTreeSet<String>,
    elements: &mut Vec<AnalogElement>,
) -> Result<(), Diagnostic> {
    lower_stmt(inst_prefix, &block.body, port_map, params, nodes, elements)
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
    } else if inst_prefix.is_empty() || name == "0" {
        name.to_string()
    } else {
        qualified(inst_prefix, name)
    }
}

fn lower_stmt(
    inst_prefix: &str,
    stmt: &AnalogStmt,
    port_map: &BTreeMap<String, String>,
    params: &BTreeMap<String, f64>,
    nodes: &mut BTreeSet<String>,
    elements: &mut Vec<AnalogElement>,
) -> Result<(), Diagnostic> {
    let mut node = |name: &str| {
        let name = map_node(name, port_map, inst_prefix);
        if name != "0" {
            nodes.insert(name.clone());
        }
        name
    };
    match stmt {
        AnalogStmt::Block { stmts, .. } => {
            for s in stmts {
                lower_stmt(inst_prefix, s, port_map, params, nodes, elements)?;
            }
        }
        AnalogStmt::Event { event, body, .. } => {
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
                        expr: format_expr(expr, &mut node, inst_prefix, params)?,
                        dir: cross_direction(dir.as_deref(), params)?,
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
                        instance: inst_prefix.to_string(),
                        expr: format_expr(expr, &mut node, inst_prefix, params)?,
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
            let condition = format_expr(cond, &mut node, inst_prefix, params)?;
            let mut yes = Vec::new();
            let mut no = Vec::new();
            lower_stmt(inst_prefix, then_branch, port_map, params, nodes, &mut yes)?;
            if let Some(branch) = else_branch {
                lower_stmt(inst_prefix, branch, port_map, params, nodes, &mut no)?;
            }
            elements.push(AnalogElement::Conditional {
                condition,
                then_branch: yes,
                else_branch: no,
            });
        }
        AnalogStmt::Contribute { lhs, rhs, .. } => {
            let p = node(&lhs.p);
            let n = lhs
                .n
                .as_deref()
                .map(&mut node)
                .unwrap_or_else(|| "0".into());

            if let Expr::Call { name, args, span } = rhs {
                if name == "transition" && lhs.kind == AccessKind::Voltage {
                    let (delay, tr, tf) = transition_timing(args, *span, params)?;
                    elements.push(AnalogElement::Transition {
                        instance: inst_prefix.to_string(),
                        p,
                        n,
                        target: format_expr(&args[0], &mut node, inst_prefix, params)?,
                        delay,
                        tr,
                        tf,
                    });
                    return Ok(());
                }
            }

            if let Some(elem) =
                try_lower_primitive(inst_prefix, lhs.kind, &p, &n, rhs, &mut node, params)
            {
                elements.push(elem);
            } else {
                elements.push(AnalogElement::BehavioralContrib {
                    instance: inst_prefix.to_string(),
                    kind: lhs.kind,
                    p,
                    n,
                    rhs: format_expr(rhs, &mut node, inst_prefix, params)?,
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
    params: &BTreeMap<String, f64>,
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
    params: &BTreeMap<String, f64>,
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
    p: &str,
    n: &str,
    rhs: &Expr,
    node: &mut impl FnMut(&str) -> String,
    params: &BTreeMap<String, f64>,
) -> Option<AnalogElement> {
    // Constant voltage / current source
    if let Some(val) = eval_with_params(rhs, params) {
        return Some(match kind {
            AccessKind::Voltage => AnalogElement::VoltageSource {
                instance: inst.to_string(),
                p: p.to_string(),
                n: n.to_string(),
                voltage: val,
            },
            AccessKind::Current => AnalogElement::CurrentSource {
                instance: inst.to_string(),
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
                    let bp = node(&b.p);
                    let bn =
                        b.n.as_deref()
                            .map(&mut *node)
                            .unwrap_or_else(|| "0".to_string());
                    if bp == p && bn == n {
                        return Some(AnalogElement::Resistor {
                            instance: inst.to_string(),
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
                            let bp = node(&b.p);
                            let bn =
                                b.n.as_deref()
                                    .map(&mut *node)
                                    .unwrap_or_else(|| "0".to_string());
                            if bp == p && bn == n {
                                return Some(AnalogElement::Capacitor {
                                    instance: inst.to_string(),
                                    p: p.to_string(),
                                    n: n.to_string(),
                                    capacitance: c,
                                });
                            }
                            return Some(AnalogElement::Ddt {
                                instance: inst.to_string(),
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

pub(crate) fn eval_with_params(expr: &Expr, params: &BTreeMap<String, f64>) -> Option<f64> {
    match expr {
        Expr::Number(n, _) => Some(*n),
        Expr::Ident(name, _) => params.get(name).copied(),
        Expr::Unary { op, expr, .. } => {
            let v = eval_with_params(expr, params)?;
            Some(match op {
                UnaryOp::Neg => -v,
                UnaryOp::Pos => v,
                UnaryOp::Not => f64::from(v == 0.),
            })
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            let a = eval_with_params(lhs, params)?;
            let b = eval_with_params(rhs, params)?;
            Some(match op {
                BinaryOp::Add => a + b,
                BinaryOp::Sub => a - b,
                BinaryOp::Mul => a * b,
                BinaryOp::Div => a / b,
                BinaryOp::Pow => a.powf(b),
                BinaryOp::Lt => f64::from(u8::from(a < b)),
                BinaryOp::Le => f64::from(u8::from(a <= b)),
                BinaryOp::Gt => f64::from(u8::from(a > b)),
                BinaryOp::Ge => f64::from(u8::from(a >= b)),
                BinaryOp::Eq => f64::from(u8::from(a == b)),
                BinaryOp::Ne => f64::from(u8::from(a != b)),
                BinaryOp::And => f64::from(u8::from(a != 0.0 && b != 0.0)),
                BinaryOp::Or => f64::from(u8::from(a != 0.0 || b != 0.0)),
            })
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => {
            let branch = if eval_with_params(cond, params)? != 0. {
                then_expr
            } else {
                else_expr
            };
            eval_with_params(branch, params)
        }
        _ => None,
    }
}

fn format_expr(
    expr: &Expr,
    node: &mut impl FnMut(&str) -> String,
    inst: &str,
    params: &BTreeMap<String, f64>,
) -> Result<String, Diagnostic> {
    Ok(match expr {
        Expr::Array(values, _) => {
            let elements: Vec<_> = values
                .iter()
                .map(|e| format_expr(e, node, inst, params))
                .collect::<Result<_, _>>()?;
            format!("'{{{}}}", elements.join(", "))
        }
        Expr::Number(n, _) => format!("{n:e}"),
        Expr::StringLit(s, _) => format!("\"{s}\""),
        Expr::Ident(s, _) if !inst.is_empty() && params.contains_key(s) => qualified(inst, s),
        Expr::Ident(s, _) => s.clone(),
        Expr::Branch(b) => {
            let acc = match b.kind {
                AccessKind::Voltage => "V",
                AccessKind::Current => "I",
            };
            let p = node(&b.p);
            if let Some(n) = &b.n {
                let n = node(n);
                format!("{acc}({p}, {n})")
            } else {
                format!("{acc}({p})")
            }
        }
        Expr::Call { name, args, span } => {
            if name == "transition" {
                transition_timing(args, *span, params)?;
            }
            let rendered: Vec<String> = args
                .iter()
                .enumerate()
                .map(|(i, a)| {
                    if i == 1
                        && matches!(name.as_str(), "laplace_zp" | "laplace_zd")
                        && matches!(a, Expr::Array(zeros, _) if zeros.is_empty())
                    {
                        Ok(String::new()) // LRM null zeros argument.
                    } else {
                        format_expr(a, node, inst, params)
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
            format!("({sym}{})", format_expr(expr, node, inst, params)?)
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
                format_expr(lhs, node, inst, params)?,
                format_expr(rhs, node, inst, params)?
            )
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => format!(
            "({} ? {} : {})",
            format_expr(cond, node, inst, params)?,
            format_expr(then_expr, node, inst, params)?,
            format_expr(else_expr, node, inst, params)?
        ),
    })
}
