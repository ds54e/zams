//! Lowered Analog IR ready for `zams-solve` or OpenVAF `.va` emission.

mod integer;
pub(crate) use integer::IntegerHelpers;

use crate::ast::*;
use crate::typed::arity;
use crate::typed::constant::{check_constant, fold_constant, Number, Parameters};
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
    /// Arithmetic helpers followed by symbolic declarations in dependency order.
    /// Top-level parameters that affect generate expansion are frozen as localparams.
    pub parameter_declarations: Vec<String>,
    /// Named branches and instance-local unnamed branches with their oriented terminals.
    pub branches: BTreeMap<String, (String, String)>,
    /// Scalar temporaries scoped to their flattened module instance.
    pub variables: BTreeMap<String, NumericKind>,
    pub elements: Vec<AnalogElement>,
}

/// Individual lowered analog primitive or behavioral contribution.
/// Numeric primitive fields describe the default operating point. The symbolic
/// RHS retains parameter dependencies for compilation with model overrides.
/// A named contribution retains both its branch identity and physical terminals.
#[derive(Clone, Debug, PartialEq)]
pub enum AnalogElement {
    Assign {
        lhs: String,
        rhs: String,
    },
    SystemTask {
        call: String,
    },
    Conditional {
        condition: String,
        then_branch: Vec<AnalogElement>,
        else_branch: Vec<AnalogElement>,
    },
    Resistor {
        instance: String,
        branch: Option<String>,
        p: String,
        n: String,
        rhs: String,
        resistance: f64,
    },
    Capacitor {
        instance: String,
        branch: Option<String>,
        p: String,
        n: String,
        rhs: String,
        capacitance: f64,
    },
    VoltageSource {
        instance: String,
        branch: Option<String>,
        p: String,
        n: String,
        rhs: String,
        voltage: f64,
    },
    CurrentSource {
        instance: String,
        branch: Option<String>,
        p: String,
        n: String,
        rhs: String,
        current: f64,
    },
    Ddt {
        instance: String,
        branch: Option<String>,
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
        branch: Option<String>,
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
        branch: Option<String>,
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
        for (name, (p, n)) in &self.branches {
            // An external short fixes the voltage but leaves the named current
            // observable. OpenVAF needs both endpoints explicit in this case.
            let terminals = match branch_terminals(p, n, None) {
                Some((terminals, _)) => terminals,
                None if p == "0" => {
                    // OpenVAF requires node identifiers in a branch declaration.
                    // '$t' is reserved by the instance path escaping scheme.
                    let node = format!("{name}$tie");
                    let _ = writeln!(out, "  electrical {node};");
                    let _ = writeln!(out, "  ground {node};");
                    format!("{node}, {node}")
                }
                None => format!("{p}, {n}"),
            };
            let _ = writeln!(out, "  branch ({terminals}) {name};");
        }
        for declaration in &self.parameter_declarations {
            let _ = writeln!(out, "  {declaration}");
        }
        // Keep integer stores in real slots so OpenVAF's implicit lround
        // cannot turn an invalid result into a valid zero.
        for name in self.variables.keys() {
            let _ = writeln!(out, "  real {name};");
        }
        let _ = writeln!(out, "  analog begin");
        emit_elements(self, &mut out, &self.elements, 2);
        let _ = writeln!(out, "  end");
        let _ = writeln!(out, "endmodule");
        out
    }
}

// Verilog-A uses an omitted negative terminal for the reference. Reversing
// a branch negates both reads and contributions, including voltage sources.
fn branch_terminals(p: &str, n: &str, name: Option<(&str, bool)>) -> Option<(String, bool)> {
    if let Some((name, reversed)) = name {
        return Some((name.to_owned(), reversed));
    }
    match (p, n) {
        _ if p == n => None,
        ("0", _) => Some((n.to_owned(), true)),
        (_, "0") => Some((p.to_owned(), false)),
        _ => Some((format!("{p}, {n}"), false)),
    }
}

fn emit_contribution(
    ir: &AnalogIr,
    out: &mut String,
    indent: &str,
    kind: AccessKind,
    branch: Option<&str>,
    (p, n): (&str, &str),
    rhs: &str,
) {
    let named = branch.map(|id| {
        let reversed = ir
            .branches
            .get(id)
            .map_or(p == "0" && n != "0", |pair| is_reversed(pair, p));
        (id, reversed)
    });
    if let Some((terminals, reversed)) = branch_terminals(p, n, named) {
        let acc = kind.accessor();
        if reversed {
            let _ = writeln!(out, "{indent}{acc}({terminals}) <+ -({rhs});");
        } else {
            let _ = writeln!(out, "{indent}{acc}({terminals}) <+ {rhs};");
        }
    }
}

fn emit_elements(ir: &AnalogIr, out: &mut String, elements: &[AnalogElement], depth: usize) {
    let indent = "  ".repeat(depth);
    for elem in elements {
        match elem {
            AnalogElement::Assign { lhs, rhs } => {
                let _ = writeln!(out, "{indent}{lhs} = {rhs};");
            }
            AnalogElement::SystemTask { call } => {
                let _ = writeln!(out, "{indent}{call};");
            }
            AnalogElement::Conditional {
                condition,
                then_branch,
                else_branch,
            } => {
                let _ = writeln!(out, "{indent}if ({condition}) begin");
                emit_elements(ir, out, then_branch, depth + 1);
                if !else_branch.is_empty() {
                    let _ = writeln!(out, "{indent}end else begin");
                    emit_elements(ir, out, else_branch, depth + 1);
                }
                let _ = writeln!(out, "{indent}end");
            }
            AnalogElement::Resistor {
                branch, p, n, rhs, ..
            }
            | AnalogElement::Capacitor {
                branch, p, n, rhs, ..
            }
            | AnalogElement::CurrentSource {
                branch, p, n, rhs, ..
            }
            | AnalogElement::Ddt {
                branch, p, n, rhs, ..
            } => {
                emit_contribution(
                    ir,
                    out,
                    &indent,
                    AccessKind::Current,
                    branch.as_deref(),
                    (p, n),
                    rhs,
                );
            }
            AnalogElement::VoltageSource {
                branch, p, n, rhs, ..
            }
            | AnalogElement::Transition {
                branch, p, n, rhs, ..
            } => {
                emit_contribution(
                    ir,
                    out,
                    &indent,
                    AccessKind::Voltage,
                    branch.as_deref(),
                    (p, n),
                    rhs,
                );
            }
            AnalogElement::BehavioralContrib {
                kind,
                branch,
                p,
                n,
                rhs,
                ..
            } => {
                emit_contribution(ir, out, &indent, *kind, branch.as_deref(), (p, n), rhs);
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
    pub noise: Option<&'a NoiseDrives>,
    pub integers: &'a IntegerHelpers,
    pub variables: &'a crate::analog::Variables,
    pub wide_params: &'a BTreeSet<&'a str>,
    pub parameter_default: bool,
    pub exponent_depth: usize,
    pub word_depth: usize,
    pub conditional: bool,
    pub active: bool,
    pub prefix: &'a str,
    pub instance: &'a str,
    pub genvar: Option<&'a str>,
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

// An unnamed pair can be accessed in either direction. A branch declaration
// always puts the non-reference terminal first.
fn is_reversed((positive, negative): &(String, String), p: &str) -> bool {
    let first = if positive == "0" { negative } else { positive };
    p != first
}

pub(crate) struct ResolvedBranch {
    pub p: String,
    pub n: String,
    pub name: Option<String>,
    reversed: bool,
}

impl ResolvedBranch {
    pub fn new(
        branches: &mut BTreeMap<String, (String, String)>,
        p: String,
        n: String,
        name: Option<String>,
        reversed: bool,
    ) -> Self {
        let ground_first = name.as_ref().is_some_and(|id| {
            let pair = branches
                .entry(id.clone())
                .or_insert_with(|| (p.clone(), n.clone()));
            pair.0 == "0" && pair.1 != "0"
        });
        Self {
            p,
            n,
            name,
            reversed: reversed ^ ground_first,
        }
    }

    fn terminals(&self) -> Option<(String, bool)> {
        let named = self.name.as_deref().map(|id| (id, self.reversed));
        branch_terminals(&self.p, &self.n, named)
    }

    fn ddx_unknown(&self, kind: AccessKind) -> Option<(String, bool)> {
        if kind == AccessKind::Current {
            return self.terminals();
        }
        // OpenVAF needs the flattened voltage nodes in branch declaration
        // order. A reversed pair would introduce a negation inside ddx.
        if self.reversed {
            branch_terminals(&self.n, &self.p, None).map(|(nodes, rev)| (nodes, !rev))
        } else {
            branch_terminals(&self.p, &self.n, None)
        }
    }
}

// A noise call used as a value needs its own injection row. Otherwise
// OpenVAF can emit only its transfer column and discard the PSD. Bind
// each call once, at the statement that evaluates its power, so every
// later use of the assigned variable sees the same random process.
#[derive(Default)]
pub(crate) struct NoiseDrives {
    prefix: String,
    next: std::cell::Cell<usize>,
    pending: std::cell::RefCell<Vec<(String, String)>>,
    guards: std::cell::RefCell<Vec<(String, bool)>>,
}

impl NoiseDrives {
    pub fn new(prefix: &str) -> Self {
        Self {
            prefix: prefix.into(),
            ..Self::default()
        }
    }

    fn name(&self, index: usize) -> String {
        format!("{}_$noise{index}", self.prefix)
    }

    fn bind(&self, function: &str, mut args: Vec<String>) -> String {
        // A private injection sits outside the expression selecting it.
        // Guard numeric inputs from the inside out, leaving labels literal.
        let count = if function == "flicker_noise" { 2 } else { 1 };
        for (test, when) in self.guards.borrow().iter().rev() {
            for arg in &mut args[..count] {
                *arg = if *when {
                    format!("({test} ? {arg} : 0.0)")
                } else {
                    format!("({test} ? 0.0 : {arg})")
                };
            }
        }
        let call = format!("{function}({})", args.join(", "));
        let index = self.next.get();
        self.next.set(index + 1);
        let name = self.name(index);
        self.pending.borrow_mut().push((name.clone(), call));
        format!("V({name})")
    }

    fn equation(name: String, rhs: String) -> AnalogElement {
        AnalogElement::BehavioralContrib {
            instance: name.clone(),
            kind: AccessKind::Current,
            branch: None,
            p: name,
            n: "0".into(),
            rhs,
        }
    }

    fn emit(&self, nodes: &mut BTreeSet<String>, elements: &mut Vec<AnalogElement>) {
        for (name, call) in self.pending.borrow_mut().drain(..) {
            nodes.insert(name.clone());
            let rhs = format!("V({name}) - {call}");
            elements.push(Self::equation(name, rhs));
        }
    }

    // Keep power evaluation at the assignment site, even when earlier
    // statements in this arm have changed variables used by the source.
    // In the opposite arm the same private voltage is constrained to zero.
    fn silence(&self, indices: std::ops::Range<usize>, arm: &mut Vec<AnalogElement>) {
        for index in indices {
            let name = self.name(index);
            let rhs = format!("V({name})");
            arm.push(Self::equation(name, rhs));
        }
    }
}

pub(crate) fn lower_stmt(
    scope: EmitScope<'_>,
    stmt: &AnalogStmt,
    resolve: &mut impl FnMut(&BranchAccess) -> Result<ResolvedBranch, Diagnostic>,
    nodes: &mut BTreeSet<String>,
    elements: &mut Vec<AnalogElement>,
) -> Result<(), Diagnostic> {
    let (inst_prefix, params) = (scope.instance, scope.params);
    let plain = EmitScope {
        noise: None,
        ..scope
    };
    let mut node = |branch: &BranchAccess| {
        let resolved = resolve(branch)?;
        if resolved.p != resolved.n || resolved.name.is_some() {
            for name in [&resolved.p, &resolved.n] {
                if name != "0" {
                    nodes.insert(name.clone());
                }
            }
        }
        Ok(resolved)
    };
    match stmt {
        AnalogStmt::Block { stmts, .. } => {
            for s in stmts {
                lower_stmt(scope, s, resolve, nodes, elements)?;
            }
        }
        AnalogStmt::Event { event, body, .. } => {
            let scope = plain;
            let values = event.resolve_arguments(Some(params))?;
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
                        dir: values.dir,
                        arguments: arguments(&[
                            dir.as_deref(),
                            time_tol.as_ref(),
                            expr_tol.as_ref(),
                        ])?,
                        time_tol: values.time_tol,
                        expr_tol: values.expr_tol,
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
                        time_tol: values.time_tol,
                        expr_tol: values.expr_tol,
                    }
                }
                AnalogEvent::Timer { span, .. } => return Err(unsupported_event("timer", *span)),
                AnalogEvent::InitialStep { span, .. } => {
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
            let condition = render_expr(cond, &mut node, scope)?.text;
            if let Some(noise) = scope.noise {
                noise.emit(nodes, elements);
            }
            let next_drive = || scope.noise.map_or(0, |noise| noise.next.get());
            let first = next_drive();
            let mut yes = Vec::new();
            let mut no = Vec::new();
            lower_stmt(
                scope.guarded_by(cond, true),
                then_branch,
                resolve,
                nodes,
                &mut yes,
            )?;
            let middle = next_drive();
            if let Some(branch) = else_branch {
                lower_stmt(
                    scope.guarded_by(cond, false),
                    branch,
                    resolve,
                    nodes,
                    &mut no,
                )?;
            }
            if let Some(noise) = scope.noise {
                noise.silence(first..middle, &mut no);
                noise.silence(middle..next_drive(), &mut yes);
            }
            elements.push(AnalogElement::Conditional {
                condition,
                then_branch: yes,
                else_branch: no,
            });
        }
        AnalogStmt::Contribute { lhs, rhs, .. } => {
            let target = node(lhs)?;
            let negated;
            let mut rhs = rhs;
            if target.p == target.n {
                crate::elab::check_shorted_branch(lhs, rhs, params)?;
                if lhs.kind == AccessKind::Voltage {
                    return Ok(());
                }
                // Emission normally recovers direction from the endpoints.
                // On a tie, fold the local direction into the contribution now.
                if target.reversed {
                    negated = Expr::Unary {
                        op: UnaryOp::Neg,
                        expr: Box::new(rhs.clone()),
                        span: rhs.span(),
                    };
                    rhs = &negated;
                }
            }
            // Bare noise calls already have an injection row. Only a
            // value used in an expression needs a private transfer node.
            let direct = matches!(rhs, Expr::Call { name, .. }
                if matches!(name.as_str(), "white_noise" | "flicker_noise" | "transition"));
            let rendered = format_expr(rhs, &mut node, if direct { plain } else { scope })?;
            if let Expr::Call { name, args, span } = rhs {
                if name == "transition" && lhs.kind == AccessKind::Voltage {
                    let (delay, tr, tf) = transition_timing(args, *span, params)?;
                    elements.push(AnalogElement::Transition {
                        instance: inst_prefix.to_string(),
                        branch: target.name,
                        p: target.p,
                        n: target.n,
                        rhs: rendered,
                        target: format_expr(&args[0], &mut node, plain)?,
                        delay,
                        tr,
                        tf,
                    });
                    return Ok(());
                }
            }

            let primitive = try_lower_primitive(
                inst_prefix,
                lhs.kind,
                &target,
                rhs,
                &rendered,
                &mut node,
                params,
            );
            if let Some(noise) = scope.noise {
                noise.emit(nodes, elements);
            }
            if let Some(elem) = primitive {
                elements.push(elem);
            } else {
                elements.push(AnalogElement::BehavioralContrib {
                    instance: inst_prefix.to_string(),
                    kind: lhs.kind,
                    branch: target.name,
                    p: target.p,
                    n: target.n,
                    rhs: rendered,
                });
            }
        }
        AnalogStmt::SystemTask(call) => {
            elements.push(AnalogElement::SystemTask {
                call: format_expr(call, &mut node, plain)?,
            });
        }
        AnalogStmt::Assign { lhs, rhs, .. } => {
            let mut value = format_expr(rhs, &mut node, scope)?;
            if let Some(noise) = scope.noise {
                noise.emit(nodes, elements);
            }
            if scope.variables[lhs] == NumericKind::Integer && !rhs.is_i32_literal() {
                value = scope.integers.store(&value);
            }
            elements.push(AnalogElement::Assign {
                lhs: scope.variable_name(lhs),
                rhs: value,
            });
        }
        AnalogStmt::For(header) => {
            return Err(Diagnostic::error(
                "VAMS-ELAB014",
                header.span,
                "unexpanded analog for",
            ))
        }
        AnalogStmt::Empty(_) => {}
    }
    Ok(())
}

#[derive(Default)]
pub(crate) struct EventValues {
    pub(crate) dir: i32,
    pub(crate) time_tol: Option<f64>,
    expr_tol: Option<f64>,
}

impl AnalogEvent {
    /// Check self-contained arguments while parsing. Expressions that depend
    /// on parameters or genvars must wait for the actual instance bindings.
    pub(crate) fn resolve_arguments(
        &self,
        params: Option<&Parameters>,
    ) -> Result<EventValues, Diagnostic> {
        let empty = Parameters::new();
        let available = |e: &&Expr| params.is_some() || check_constant(e, &empty).is_ok();
        let params = params.unwrap_or(&empty);
        // Validate constant inputs before reporting any backend limitation.
        // The event backend handles time-varying expressions.
        let input = match self {
            Self::Timer { start, .. } => {
                Some((start, "timer start must be finite and nonnegative"))
            }
            Self::Cross { expr, .. } => Some((expr, "cross expression must be finite")),
            Self::Above { expr, .. } => Some((expr, "above expression must be finite")),
            _ => None,
        };
        if let Some((expr, requirement)) = input.filter(|(e, _)| check_constant(e, params).is_ok())
        {
            check_constant_bound(expr, params, requirement, |v| {
                !matches!(self, Self::Timer { .. }) || v >= 0.
            })?;
        }
        let (name, dir, time_tol, expr_tol) = match self {
            Self::Cross {
                dir,
                time_tol,
                expr_tol,
                ..
            } => ("cross", dir.as_deref(), time_tol, expr_tol),
            Self::Above {
                time_tol, expr_tol, ..
            } => ("above", None, time_tol, expr_tol),
            Self::Timer { period, .. } => {
                if let Some(e) = period.as_ref().filter(available) {
                    check_constant_bound(
                        e,
                        params,
                        "timer period must be a finite positive constant",
                        |v| v > 0.,
                    )?;
                }
                return Ok(EventValues::default());
            }
            Self::InitialStep { .. } | Self::FinalStep(_) => return Ok(EventValues::default()),
        };
        Ok(EventValues {
            dir: resolve_direction(dir.filter(available), params)?,
            time_tol: constant_arg(
                time_tol.as_ref().filter(available),
                params,
                format_args!("{name} time_tol"),
            )?,
            expr_tol: constant_arg(
                expr_tol.as_ref().filter(available),
                params,
                format_args!("{name} expr_tol"),
            )?,
        })
    }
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

impl crate::ParameterValues {
    pub fn cross_direction(&self, expr: Option<&Expr>) -> Result<i32, Diagnostic> {
        resolve_direction(expr, &self.0)
    }

    pub fn event_tolerance(&self, expr: Option<&Expr>, name: &str) -> Result<f64, Diagnostic> {
        Ok(constant_arg(expr, &self.0, name)?.unwrap_or(0.))
    }

    pub fn transition_timing(
        &self,
        args: &[Expr],
        span: Span,
    ) -> Result<(f64, f64, f64), Diagnostic> {
        transition_timing(args, span, &self.0)
    }
}

fn constant_arg(
    expr: Option<&Expr>,
    params: &Parameters,
    name: impl std::fmt::Display,
) -> Result<Option<f64>, Diagnostic> {
    let Some(e) = expr else { return Ok(None) };
    let requirement = || format!("{name} must be a finite nonnegative constant");
    let value = fold_constant(e, params)
        .map_err(|err| err.diagnostic("VAMS-ELAB007", requirement()))?
        .value;
    if value < 0. {
        return Err(Diagnostic::error("VAMS-ELAB007", e.span(), requirement()));
    }
    Ok(Some(value))
}

pub(crate) fn transition_timing(
    args: &[Expr],
    span: Span,
    params: &Parameters,
) -> Result<(f64, f64, f64), Diagnostic> {
    if !(1..=4).contains(&args.len()) {
        return Err(Diagnostic::error(
            "VAMS-ELAB007",
            span,
            arity(
                "transition(target [, delay [, rise [, fall]]])",
                "one to four arguments",
                args.len(),
            ),
        ));
    }
    let delay = constant_arg(args.get(1), params, "transition delay")?.unwrap_or(0.);
    let rise = constant_arg(args.get(2), params, "transition rise")?.unwrap_or(1e-12);
    let fall = constant_arg(args.get(3), params, "transition fall")?.unwrap_or(rise);
    Ok((delay, rise, fall))
}

fn check_constant_bound(
    expr: &Expr,
    params: &Parameters,
    requirement: &str,
    valid: impl FnOnce(f64) -> bool,
) -> Result<(), Diagnostic> {
    let number =
        fold_constant(expr, params).map_err(|err| err.diagnostic("VAMS-ELAB007", requirement))?;
    if !valid(number.value) {
        return Err(Diagnostic::error("VAMS-ELAB007", expr.span(), requirement));
    }
    Ok(())
}

pub(crate) fn validate_slew(
    args: &[Expr],
    span: Span,
    params: &Parameters,
) -> Result<(), Diagnostic> {
    if !(1..=3).contains(&args.len()) {
        return Err(Diagnostic::error(
            "VAMS-ELAB007",
            span,
            arity(
                "slew(expr [, max_pos_slew_rate [, max_neg_slew_rate]])",
                "one to three arguments",
                args.len(),
            ),
        ));
    }
    if let Some(rise) = args.get(1) {
        check_constant_bound(
            rise,
            params,
            "slew rise rate must be a finite positive constant",
            |v| v > 0.,
        )?;
    }
    if let Some(fall) = args.get(2) {
        check_constant_bound(
            fall,
            params,
            "slew fall rate must be a finite negative constant",
            |v| v < 0.,
        )?;
    }
    Ok(())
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
    let requirement = "cross direction must be a constant -1, 0, or +1";
    match fold_constant(e, params)
        .map_err(|err| err.diagnostic("VAMS-ELAB007", requirement))?
        .value
    {
        -1. => Ok(-1),
        0. => Ok(0),
        1. => Ok(1),
        _ => Err(Diagnostic::error("VAMS-ELAB007", e.span(), requirement)),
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
    target: &ResolvedBranch,
    rhs: &Expr,
    rendered: &str,
    node: &mut impl FnMut(&BranchAccess) -> Result<ResolvedBranch, Diagnostic>,
    params: &Parameters,
) -> Option<AnalogElement> {
    let ResolvedBranch { p, n, name, .. } = target;
    // Constant voltage / current source
    if let Some(val) = eval_with_params(rhs, params) {
        return Some(match kind {
            AccessKind::Voltage => AnalogElement::VoltageSource {
                instance: inst.to_string(),
                rhs: rendered.to_owned(),
                branch: name.clone(),
                p: p.clone(),
                n: n.clone(),
                voltage: val,
            },
            AccessKind::Current => AnalogElement::CurrentSource {
                instance: inst.to_string(),
                rhs: rendered.to_owned(),
                branch: name.clone(),
                p: p.clone(),
                n: n.clone(),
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
                    let sense = node(b).ok()?;
                    if sense.p == *p && sense.n == *n {
                        return Some(AnalogElement::Resistor {
                            instance: inst.to_string(),
                            rhs: rendered.to_owned(),
                            branch: name.clone(),
                            p: p.clone(),
                            n: n.clone(),
                            resistance: r,
                        });
                    }
                }
            }
        }

        // Keep the original expression (including an explicit tolerance) for
        // emission. Only a positive, same-branch gain is a passive capacitor.
        let (gain, voltage) = scaled_ddt(rhs, params)?;
        let sense = node(voltage).ok()?;
        if sense.p == *p && sense.n == *n && gain > 0. {
            return Some(AnalogElement::Capacitor {
                instance: inst.to_string(),
                rhs: rendered.to_owned(),
                branch: name.clone(),
                p: p.clone(),
                n: n.clone(),
                capacitance: gain,
            });
        }
        return Some(AnalogElement::Ddt {
            instance: inst.to_string(),
            rhs: rendered.to_owned(),
            branch: name.clone(),
            p: p.clone(),
            n: n.clone(),
            gain,
            arg_p: sense.p,
            arg_n: sense.n,
        });
    }

    None
}

// A derivative is real even when all factors are integer parameters. Fold
// each parameter subtree independently, preserving integer division within it.
fn scaled_ddt<'a>(mut expr: &'a Expr, params: &Parameters) -> Option<(f64, &'a BranchAccess)> {
    let mut gain = 1.0_f64;
    loop {
        match expr {
            Expr::Unary {
                op: UnaryOp::Pos,
                expr: inner,
                ..
            } => expr = inner,
            Expr::Unary {
                op: UnaryOp::Neg,
                expr: inner,
                ..
            } => {
                gain = -gain;
                expr = inner;
            }
            Expr::Binary {
                op: BinaryOp::Mul,
                lhs,
                rhs,
                ..
            } => {
                if let Some(k) = eval_with_params(lhs, params) {
                    gain *= k;
                    expr = rhs;
                } else {
                    gain *= eval_with_params(rhs, params)?;
                    expr = lhs;
                }
            }
            Expr::Binary {
                op: BinaryOp::Div,
                lhs,
                rhs,
                ..
            } => {
                gain /= eval_with_params(rhs, params)?;
                expr = lhs;
            }
            Expr::Call { name, args, .. } if name == "ddt" => {
                let Expr::Branch(b) = args.first()? else {
                    return None;
                };
                return (b.kind == AccessKind::Voltage && gain.is_finite()).then_some((gain, b));
            }
            _ => return None,
        }
    }
}

pub(crate) fn eval_with_params<T: Copy + Into<Number>>(
    expr: &Expr,
    params: &BTreeMap<String, T>,
) -> Option<f64> {
    fold_constant(expr, params).ok().map(|n| n.value)
}

impl EmitScope<'_> {
    pub fn variable_name(self, name: &str) -> String {
        if self.prefix.is_empty() {
            name.to_owned()
        } else {
            qualified(self.prefix, name)
        }
    }

    fn guarded_by(self, test: &Expr, when: bool) -> Self {
        Self {
            active: self.active
                && eval_with_params(test, self.params).is_some_and(|v| (v != 0.) == when),
            conditional: self.conditional || check_constant(test, self.params).is_err(),
            ..self
        }
    }

    fn validate_call(
        self,
        name: &str,
        args: &[Expr],
        span: Span,
    ) -> Result<Option<crate::LaplaceTolerance>, Diagnostic> {
        if self.conditional && crate::typed::is_stateful(name) {
            return Err(Diagnostic::error(
                "VAMS-ELAB007",
                span,
                format!("{name} inside a runtime conditional branch is unsupported"),
            ));
        }
        let params = self.params;
        let mut tolerance = None;
        let wrong_arity = |signature, expected| {
            Diagnostic::error("VAMS-ELAB007", span, arity(signature, expected, args.len()))
        };
        match (name, args) {
            ("transition", _) => {
                transition_timing(args, span, params)?;
            }
            ("slew", _) => validate_slew(args, span, params)?,
            ("absdelay", _) => match args {
                [_, td] => {
                    crate::typed::delay_duration(td, params)?;
                }
                [_, td, max] => {
                    let limit = crate::typed::delay_duration(max, params)?;
                    // The three-argument form also permits a varying delay.
                    if check_constant(td, params).is_ok()
                        && crate::typed::delay_duration(td, params)? > limit
                    {
                        return Err(Diagnostic::error(
                            "VAMS-ELAB007",
                            td.span(),
                            "absdelay td must be between zero and maxdelay",
                        ));
                    }
                }
                _ => {
                    return Err(wrong_arity(
                        "absdelay(input, td [, maxdelay])",
                        "two or three arguments",
                    ))
                }
            },
            // Verilog-A also accepts tolerance, initial condition and reset
            // arguments that the native scalar evaluator cannot bind.
            ("ddt", _) if !(1..=2).contains(&args.len()) => {
                return Err(wrong_arity("ddt(input [, abstol])", "one or two arguments"))
            }
            ("idt", _) if !(1..=4).contains(&args.len()) => {
                return Err(wrong_arity(
                    "idt(input [, initial_condition [, assert [, abstol]]])",
                    "one to four arguments",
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
            ("white_noise" | "flicker_noise", _) => {
                crate::typed::noise_arguments(name, args, span)?;
            }
            ("ddx", [_, Expr::Branch(_)]) => {}
            ("ddx", [_, variable]) => {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    variable.span(),
                    "ddx variable must be a branch access",
                ));
            }
            ("ddx", _) => return Err(wrong_arity("ddx(expr, branch)", "two arguments")),
            _ if args.len() != 1 && crate::typed::is_unary_math(name) => {
                return Err(wrong_arity(name, "one argument"));
            }
            _ if args.len() != 2 && crate::typed::is_binary_math(name) => {
                return Err(wrong_arity(name, "two arguments"));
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
        self.constant_operand(expr).map(|operand| operand.text)
    }

    pub fn constant_operand(self, expr: &Expr) -> Result<Operand, Diagnostic> {
        render_operand(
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
    node: &mut impl FnMut(&BranchAccess) -> Result<ResolvedBranch, Diagnostic>,
    scope: EmitScope<'_>,
) -> Result<String, Diagnostic> {
    render_operand(expr, node, scope).map(|operand| operand.text)
}

pub(crate) struct Operand {
    pub text: String,
    kind: NumericKind,
    // Integer in the source, represented as real in the emitted expression.
    pub wide: bool,
}

fn render_operand(
    expr: &Expr,
    node: &mut impl FnMut(&BranchAccess) -> Result<ResolvedBranch, Diagnostic>,
    scope: EmitScope<'_>,
) -> Result<Operand, Diagnostic> {
    let mut value = render_expr(expr, node, scope)?;
    // OpenVAF can coerce the other arm of ?: or operand of == to bool.
    // Materialize the Verilog-A integer result, leaving conditions intact.
    let boolean = match expr {
        Expr::Unary {
            op: UnaryOp::Not, ..
        } => true,
        Expr::Binary { op, .. } => op.is_predicate() || matches!(op, BinaryOp::And | BinaryOp::Or),
        _ => false,
    };
    if boolean {
        value.text = format!("({} ? 1 : 0)", value.text);
    }
    Ok(value)
}

fn render_guarded_operand(
    expr: &Expr,
    node: &mut impl FnMut(&BranchAccess) -> Result<ResolvedBranch, Diagnostic>,
    scope: EmitScope<'_>,
    test: &str,
    when: bool,
) -> Result<Operand, Diagnostic> {
    let Some(noise) = scope.noise else {
        return render_operand(expr, node, scope);
    };
    noise.guards.borrow_mut().push((test.to_owned(), when));
    let result = render_operand(expr, node, scope);
    noise.guards.borrow_mut().pop();
    result
}

fn render_expr(
    expr: &Expr,
    node: &mut impl FnMut(&BranchAccess) -> Result<ResolvedBranch, Diagnostic>,
    scope: EmitScope<'_>,
) -> Result<Operand, Diagnostic> {
    let (inst, params) = (scope.prefix, scope.params);
    let invalid = |msg| Diagnostic::error("VAMS-ELAB007", expr.span(), msg);
    let mut kind = NumericKind::Real;
    let mut wide = false;
    let helpers = scope.integers;
    let text = match expr {
        Expr::Array(values, _) => {
            let elements: Vec<_> = values
                .iter()
                .map(|e| format_expr(e, node, scope))
                .collect::<Result<_, _>>()?;
            format!("'{{{}}}", elements.join(", "))
        }
        Expr::Number(n, literal) if literal.kind == NumericKind::Integer => {
            kind = literal.kind;
            // OpenVAF rejects the magnitude of i32::MIN even under unary minus.
            wide = *n > f64::from(i32::MAX);
            if wide {
                format!("{n:e}")
            } else {
                format!("{n}")
            }
        }
        Expr::Number(n, _) => format!("{n:e}"),
        Expr::StringLit(s, _) => {
            // Rust debug formatting can introduce Unicode escapes that
            // Verilog-A does not understand (e.g. for combining marks).
            let mut literal = String::from("\"");
            for c in s.chars() {
                match c {
                    '"' => literal.push_str("\\\""),
                    '\\' => literal.push_str("\\\\"),
                    '\n' => literal.push_str("\\n"),
                    '\r' => literal.push_str("\\r"),
                    '\t' => literal.push_str("\\t"),
                    _ => literal.push(c),
                }
            }
            literal.push('"');
            literal
        }
        Expr::Ident(s, span) => {
            let parameter = params.get(s);
            kind = parameter.map_or(NumericKind::Real, |n| n.kind);
            wide = scope.genvar != Some(s) && scope.wide_params.contains(s.as_str());
            match parameter {
                Some(index) if scope.genvar == Some(s) => {
                    // Keep a surrounding unary minus from turning -k into --1.
                    if index.value == f64::from(i32::MIN) {
                        "(-2147483647 - 1)".into()
                    } else if index.value < 0.0 {
                        format!("({})", index.value)
                    } else {
                        index.value.to_string()
                    }
                }
                Some(_) if !inst.is_empty() => qualified(inst, s),
                Some(_) => s.clone(),
                None if scope.variables.contains_key(s) => {
                    kind = scope.variables[s];
                    wide = kind == NumericKind::Integer;
                    scope.variable_name(s)
                }
                None if s.starts_with('$') => s.clone(),
                None => {
                    return Err(Diagnostic::error(
                        "VAMS-ELAB007",
                        *span,
                        format!("unresolved parameter '{s}'"),
                    ))
                }
            }
        }
        Expr::Branch(b) => {
            let acc = b.kind.accessor();
            match node(b)?.terminals() {
                Some((terminals, true)) => format!("(-{acc}({terminals}))"),
                Some((terminals, false)) => format!("{acc}({terminals})"),
                None => "0.0".into(),
            }
        }
        Expr::Call { name, args, .. } if name == "$param_given" => {
            let [Expr::Ident(id, _)] = args.as_slice() else {
                return Err(invalid("$param_given requires a parameter name"));
            };
            let param = params
                .get(id)
                .filter(|_| scope.genvar != Some(id))
                .ok_or_else(|| invalid("$param_given requires a parameter name"))?;
            kind = NumericKind::Integer;
            match param.given {
                Some(given) => u8::from(given).to_string(),
                None => format!("$param_given({id})"),
            }
        }
        Expr::Call { name, args, span } => {
            let tolerance = scope.validate_call(name, args, *span)?;
            if let ("ddx", [arg, Expr::Branch(var)]) = (name.as_str(), args.as_slice()) {
                let value = format_expr(arg, node, scope)?;
                let (terminals, reversed) = node(var)?.ddx_unknown(var.kind).ok_or_else(|| {
                    Diagnostic::error(
                        "VAMS-ELAB007",
                        var.span,
                        "ddx variable has shorted terminals",
                    )
                })?;
                let access = var.kind.accessor();
                let call = format!("ddx({value}, {access}({terminals}))");
                // The unknown must be a bare access, so apply its sign outside ddx.
                return Ok(Operand {
                    text: if reversed { format!("(-{call})") } else { call },
                    kind: NumericKind::Real,
                    wide: false,
                });
            }
            let mut promoted = NumericKind::Integer;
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
                    } else if name == "idt" && i == 2 {
                        // Like an if condition, the reset takes a predicate directly.
                        Ok(render_expr(a, node, scope)?.text)
                    } else {
                        let operand = render_operand(a, node, scope)?;
                        promoted = promoted.promote(operand.kind);
                        Ok(operand.text)
                    }
                })
                .collect::<Result<_, _>>()?;
            if let Some(noise) = scope
                .noise
                .filter(|_| matches!(name.as_str(), "white_noise" | "flicker_noise"))
            {
                return Ok(Operand {
                    text: noise.bind(name, rendered),
                    kind: NumericKind::Real,
                    wide: false,
                });
            }
            let call = format!("{name}({})", rendered.join(", "));
            if name == "analysis" {
                kind = NumericKind::Integer;
                call
            } else {
                kind = promoted.math_result(name);
                // OpenVAF math calls can store a source integer as a real.
                wide = kind == NumericKind::Integer;
                if wide && name == "abs" {
                    helpers.store(&call)
                } else {
                    call
                }
            }
        }
        Expr::Unary { op, expr, .. } => {
            let arg = render_operand(expr, node, scope)?;
            kind = arg.kind.unary(*op).map_err(invalid)?;
            wide = arg.wide && matches!(op, UnaryOp::Neg | UnaryOp::Pos | UnaryOp::BitNot);
            match op {
                UnaryOp::Neg if wide => helpers.negate(&arg.text),
                UnaryOp::Neg => format!("(-{})", arg.text),
                UnaryOp::Pos => format!("(+{})", arg.text),
                UnaryOp::Not => format!("(!{})", arg.text),
                // OpenVAF lowers unary ~ to arithmetic negation.
                UnaryOp::BitNot if wide => {
                    helpers.word_op(scope.word_depth, BinaryOp::BitXnor, &arg.text, "0")
                }
                UnaryOp::BitNot => format!("({} ^~ 0)", arg.text),
            }
        }
        Expr::Binary { op, lhs, rhs, .. } => {
            // Fold before rendering children so we don't register unused helpers.
            // An empty environment excludes model overrides, even transitively.
            if scope.parameter_default
                && matches!(op, BinaryOp::Pow | BinaryOp::Shr | BinaryOp::Ashr)
            {
                if let Ok(Number {
                    value,
                    kind: NumericKind::Integer,
                    ..
                }) = fold_constant(expr, &Parameters::new())
                {
                    // Keep the helper's real representation, including -0 and MIN.
                    return Ok(Operand {
                        text: format!("{value:e}"),
                        kind: NumericKind::Integer,
                        wide: true,
                    });
                }
            }
            let sym = match op {
                BinaryOp::Add => "+",
                BinaryOp::Sub => "-",
                BinaryOp::Mul => "*",
                BinaryOp::Div => "/",
                BinaryOp::Mod => "%",
                BinaryOp::Shl | BinaryOp::Ashl => "<<",
                BinaryOp::Shr | BinaryOp::Ashr => ">>",
                BinaryOp::BitAnd => "&",
                BinaryOp::BitOr => "|",
                BinaryOp::BitXor => "^",
                BinaryOp::BitXnor => "^~",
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
            let left = render_operand(lhs, node, scope)?;
            let rhs_scope = match op {
                BinaryOp::And => scope.guarded_by(lhs, true),
                BinaryOp::Or => scope.guarded_by(lhs, false),
                // OpenVAF binds function arguments in order. Calling the same
                // function inside its second argument overwrites the first.
                BinaryOp::Pow if left.kind == NumericKind::Integer => EmitScope {
                    exponent_depth: scope.exponent_depth + 1,
                    ..scope
                },
                BinaryOp::Add
                | BinaryOp::Sub
                | BinaryOp::Mul
                | BinaryOp::Div
                | BinaryOp::Mod
                | BinaryOp::Shl
                | BinaryOp::Shr
                | BinaryOp::Ashl
                | BinaryOp::Ashr
                | BinaryOp::BitAnd
                | BinaryOp::BitOr
                | BinaryOp::BitXor
                | BinaryOp::BitXnor => EmitScope {
                    word_depth: scope.word_depth + 1,
                    ..scope
                },
                _ => scope,
            };
            let right = match op {
                BinaryOp::And | BinaryOp::Or => {
                    render_guarded_operand(rhs, node, rhs_scope, &left.text, *op == BinaryOp::And)?
                }
                _ => render_operand(rhs, node, rhs_scope)?,
            };
            if scope.active
                && matches!(
                    op,
                    BinaryOp::Div
                        | BinaryOp::Mod
                        | BinaryOp::Shl
                        | BinaryOp::Shr
                        | BinaryOp::Ashl
                        | BinaryOp::Ashr
                )
            {
                if let Some(msg) = eval_with_params(rhs, params).and_then(|v| op.domain_error(v)) {
                    return Err(invalid(msg));
                }
            }
            kind = left.kind.binary(*op, right.kind).map_err(invalid)?;
            let wide_operand = left.wide || right.wide;
            match op {
                BinaryOp::Pow if kind == NumericKind::Integer => {
                    wide = true;
                    helpers.power(
                        scope.exponent_depth,
                        scope.parameter_default,
                        &left.text,
                        &right.text,
                    )
                }
                BinaryOp::Div | BinaryOp::Mod if kind == NumericKind::Integer => {
                    wide = true;
                    helpers.division(scope.word_depth, *op, &left.text, &right.text)
                }
                BinaryOp::Shl | BinaryOp::Shr | BinaryOp::Ashl | BinaryOp::Ashr => {
                    if !left.wide
                        && sym == "<<"
                        && matches!(rhs.as_ref(), Expr::Number(n, _) if (0.0..32.0).contains(n))
                    {
                        format!("({} {sym} {})", left.text, right.text)
                    } else {
                        wide = true;
                        helpers.shift(
                            scope.word_depth,
                            scope.parameter_default,
                            *op,
                            &left.text,
                            &right.text,
                        )
                    }
                }
                BinaryOp::Add
                | BinaryOp::Sub
                | BinaryOp::Mul
                | BinaryOp::BitAnd
                | BinaryOp::BitOr
                | BinaryOp::BitXor
                | BinaryOp::BitXnor
                    if kind == NumericKind::Integer && wide_operand =>
                {
                    wide = true;
                    helpers.word_op(scope.word_depth, *op, &left.text, &right.text)
                }
                _ => format!("({} {sym} {})", left.text, right.text),
            }
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            span,
        } => {
            crate::typed::constant::check_ternary(then_expr, else_expr)
                .map_err(|msg| Diagnostic::error("VAMS-ELAB007", *span, msg))?;
            let test = render_expr(cond, node, scope)?.text;
            let yes =
                render_guarded_operand(then_expr, node, scope.guarded_by(cond, true), &test, true)?;
            let no = render_guarded_operand(
                else_expr,
                node,
                scope.guarded_by(cond, false),
                &test,
                false,
            )?;
            kind = yes.kind.promote(no.kind);
            wide = kind == NumericKind::Integer && (yes.wide || no.wide);
            format!("({test} ? {} : {})", yes.text, no.text)
        }
    };
    Ok(Operand { text, kind, wide })
}

#[cfg(test)]
mod tests {
    use crate::{compile_typed_vams, compile_vams, AnalogElement};

    #[test]
    fn private_noise_guards_cover_both_flicker_arguments_and_the_idle_branch() {
        let source = r#"module amp(inout electrical g,d);
            parameter integer enabled=0;
            real w;
            analog begin
                if (enabled) begin
                    w = V(g)>0 ? 0 : flicker_noise(-V(g), 1/V(g), "f");
                    I(d) <+ w;
                    I(g) <+ w;
                end
            end
        endmodule"#;
        let ir = crate::compile_vams_for_osdi(source, &Default::default())
            .unwrap()
            .analog_ir;
        let va = ir.emit_openvaf_va();
        assert_eq!(ir.internal_nodes.len(), 1);
        let node = &ir.internal_nodes[0];
        let injection = va
            .lines()
            .find(|line| line.contains("flicker_noise("))
            .unwrap();
        assert_eq!(injection.matches("(V(g) > 0) ? 0.0 :").count(), 2, "{va}");
        assert_eq!(va.matches("flicker_noise(").count(), 1);
        assert!(va.contains(&format!("I({node}) <+ V({node});")), "{va}");
    }

    #[test]
    fn unnamed_branches_are_shared_within_an_instance_and_private_between_instances() {
        let src = "module leaf(inout electrical p,n);
                analog V(p,n) <+ 2 * I(n,p);
                analog V(n,p) <+ 1;
            endmodule
            module top(inout electrical a,b);
                analog I(a,b) <+ V(a,b);
                leaf u(a,b);
                for (genvar i=0; i<2; i++) begin : lane
                    leaf u(b,a);
                end
            endmodule";
        let compile = || compile_vams(src, &Default::default()).unwrap().analog_ir;
        let ir = compile();
        assert_eq!(ir, compile());
        let va = ir.emit_openvaf_va();
        assert_eq!(ir.branches.len(), 3);
        assert!(va.contains("I(a, b) <+ V(a, b);"), "{va}");
        for (instance, pair) in [
            ("top_u", "a, b"),
            ("top_lane$g0_u", "b, a"),
            ("top_lane$g1_u", "b, a"),
        ] {
            let branch = format!("{instance}_$b0");
            for line in [
                format!("branch ({pair}) {branch};"),
                format!("V({branch}) <+ (2 * (-I({branch})));"),
                format!("V({branch}) <+ -(1);"),
            ] {
                assert_eq!(va.matches(&line).count(), 1, "{va}");
            }
        }
        crate::parse_vams(&va).unwrap();
    }

    #[test]
    fn flattened_param_given_uses_explicit_binding_even_at_the_default_value() {
        let src = "module leaf #(parameter integer P=3, Q=P)(inout electrical p);
                analog I(p) <+ 10*$param_given(P) + $param_given(Q);
                analog if ($param_given(P)) I(p) <+ P; else I(p) <+ -1;
            endmodule
            module top #(parameter integer value=3)(inout electrical a);
                analog I(a) <+ $param_given(value);
                leaf #(.P(value)) explicit(a);
                leaf implicit(a);
            endmodule";
        let opts = Default::default();
        let ir = compile_vams(src, &opts).unwrap().analog_ir;
        let va = ir.emit_openvaf_va();
        assert_eq!(va.matches("$param_given").count(), 1, "{va}");
        for line in [
            "I(a) <+ $param_given(value);",
            "I(top_explicit_$b0) <+ ((10 * 1) + 0);",
            "if (1) begin",
            "I(top_implicit_$b0) <+ ((10 * 0) + 0);",
            "if (0) begin",
        ] {
            assert!(va.contains(line), "{va}");
        }
        let typed = compile_typed_vams(src, &opts).unwrap();
        let point = typed.evaluate(&[0.]).unwrap();
        let currents: Vec<_> = point.branches.iter().map(|row| row.f).collect();
        assert_eq!(currents, [0., 10., 3., 0., -1.]);
    }

    #[test]
    fn externally_tied_unnamed_branch_keeps_local_orientation() {
        for actual in ["a", "0"] {
            let src = format!(
                "module leaf(inout electrical p,n,o);
                    analog begin
                        I(p,n) <+ 1;
                        I(n,p) <+ 2;
                        I(o) <+ I(p,n) - I(n,p);
                        I(o) <+ I(p) + I(n);
                    end
                endmodule
                module top(inout electrical a,out);
                    leaf u({actual},{actual},out);
                endmodule"
            );
            let ir = compile_vams(&src, &Default::default()).unwrap().analog_ir;
            let va = ir.emit_openvaf_va();
            assert_eq!(ir.branches.len(), 4, "{va}");
            for line in [
                "I(top_u_$b0) <+ 1;",
                "I(top_u_$b0) <+ (-2);",
                "I(top_u_$b1) <+ (I(top_u_$b0) - (-I(top_u_$b0)));",
                "I(top_u_$b1) <+ (I(top_u_$b2) + I(top_u_$b3));",
            ] {
                assert!(va.contains(line), "{va}");
            }
            crate::parse_vams(&va).unwrap();
        }
    }

    #[test]
    fn externally_tied_named_branch_preserves_its_current() {
        for (actual, node) in [("a", "a"), ("0", "top_u_tap$tie")] {
            let src = format!(
                "module leaf(inout electrical p, n, o);
                    branch (p,n) tap;
                    analog begin
                        I(tap) <+ 1;
                        I(o) <+ I(tap);
                    end
                endmodule
                module top(inout electrical out);
                    electrical a;
                    leaf u({actual},{actual},out);
                endmodule"
            );
            let ir = compile_vams(&src, &Default::default()).unwrap().analog_ir;
            let va = ir.emit_openvaf_va();
            assert!(va.contains(&format!("electrical {node};")), "{va}");
            if actual == "0" {
                assert!(va.contains(&format!("ground {node};")), "{va}");
            }
            assert!(
                va.contains(&format!("branch ({node}, {node}) top_u_tap;")),
                "{va}"
            );
            assert!(va.contains("I(top_u_tap) <+ 1;"), "{va}");
            assert!(va.contains("branch (out) top_u_$b0;"), "{va}");
            assert!(va.contains("I(top_u_$b0) <+ I(top_u_tap);"), "{va}");
        }
    }

    #[test]
    fn parallel_named_branches_keep_their_own_voltage_and_current() {
        let src = "module m(inout electrical p, n);
            branch (p, n) a, b;
            analog begin
                V(a) <+ I(a)*10;
                V(b) <+ I(b)*20;
            end endmodule";
        let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
        let va = ir.emit_openvaf_va();
        for (name, gain) in [("a", 10), ("b", 20)] {
            let declaration = format!("branch (p, n) {name};");
            assert_eq!(va.matches(&declaration).count(), 1, "{va}");
            assert!(
                va.contains(&format!("V({name}) <+ (I({name}) * {gain});")),
                "{va}"
            );
        }
        assert!(!va.contains("V(p, n)") && !va.contains("I(p, n)"), "{va}");
    }

    #[test]
    fn analog_event_arguments_use_instance_values_before_backend_checks() {
        for (call, value, token, reason) in [
            ("cross(V(p), k)", "2", "k", "direction"),
            ("above(V(p), 1/k)", "0", "/", "above time_tol"),
            ("timer(0, k)", "0", "k", "timer period"),
        ] {
            let src = format!(
                "module leaf(input electrical p);
                    parameter real k=1;
                    analog @({call}) seen = 1;
                endmodule
                module top(input electrical p);
                    leaf #(.k({value})) u(p);
                endmodule"
            );
            let opts = crate::ElaborateOptions {
                top_module: Some("top".into()),
                ..Default::default()
            };
            for errors in [
                compile_vams(&src, &opts).unwrap_err(),
                compile_typed_vams(&src, &opts).unwrap_err(),
            ] {
                let d = &errors[0];
                assert_eq!(d.code, "VAMS-ELAB007", "{d}");
                assert!(d.message.contains(reason), "{d}");
                assert_eq!(
                    d.span.start,
                    src.find(call).unwrap() + call.find(token).unwrap()
                );
                assert_eq!(&src[d.span.start..d.span.end], token);
            }
        }
    }

    #[test]
    fn derivative_primitives_preserve_gain_kind_terminals_and_tolerance() {
        let src = "module m(inout electrical a,b);
            parameter integer n=5;
            analog begin
                I(a) <+ ddt(V(a));
                I(a) <+ (n/2)*ddt(V(a), Voltage)/4;
                I(a) <+ -ddt(V(b))*n;
                I(a) <+ V(b)*ddt(V(a));
            end endmodule";
        let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
        assert!(matches!(
            ir.elements[0],
            AnalogElement::Capacitor {
                capacitance: 1.,
                ..
            }
        ));
        assert!(matches!(
            ir.elements[1],
            AnalogElement::Capacitor {
                capacitance: 0.5,
                ..
            }
        ));
        assert!(
            matches!(&ir.elements[2], AnalogElement::Ddt {gain: -5., arg_p, arg_n, ..} if arg_p == "b" && arg_n == "0")
        );
        assert!(matches!(
            ir.elements[3],
            AnalogElement::BehavioralContrib { .. }
        ));
        assert!(ir.emit_openvaf_va().contains("ddt(V(a), Voltage)"));
    }

    #[test]
    fn idt_keeps_reset_as_a_condition_but_promotes_nested_numeric_predicates() {
        let src = "module m(inout electrical p);
            parameter integer k=1;
            analog I(p) <+ idt(V(p), k > 0 ? 2 : k < 0, (V(p) > 0) == 2);
            endmodule";
        let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
        let va = ir.emit_openvaf_va();
        let initial = "((k > 0) ? 2 : ((k < 0) ? 1 : 0))";
        let reset = "(((V(p) > 0) ? 1 : 0) == 2)";
        assert!(
            va.contains(&format!("idt(V(p), {initial}, {reset})")),
            "{va}"
        );
    }

    #[test]
    fn nested_operator_errors_identify_the_bad_argument() {
        for (call, token, reason) in [
            ("ddt(V(p), 1+sqrt(-1))", "sqrt", "ddt"),
            ("idt(V(p), 0, 0, 0)", "0", "positive"),
            ("white_noise(1, 42)", "42", "string literal"),
            ("flicker_noise(1)", "flicker_noise", "flicker_noise"),
            ("ddx(V(p), 2)", "2", "variable"),
            ("ddx(V(p), V(0))", "V(0)", "variable"),
            ("limexp(1, 2)", "limexp", "one argument"),
            ("pow(V(p))", "pow", "two arguments"),
        ] {
            let src =
                format!("module m(inout electrical p);\nanalog I(p) <+ V(p) + {call}; endmodule");
            for errors in [
                compile_vams(&src, &Default::default()).unwrap_err(),
                compile_typed_vams(&src, &Default::default()).unwrap_err(),
            ] {
                let d = &errors[0];
                assert_eq!(d.span.start, src.rfind(token).unwrap(), "{d}");
                assert!(d.message.contains(reason), "{d}");
            }
        }
    }

    #[test]
    fn emission_distinguishes_varying_delay_from_invalid_constants() {
        for (statement, token, reason) in [
            ("I(p) <+ 2*absdelay(V(p), 1+sqrt(-1), 2);", "sqrt", "finite"),
            (
                "I(p) <+ 2*transition(1, 0, 1p, -2p);",
                "-",
                "transition fall",
            ),
            ("@(above(V(p), -1p)) ;", "-", "time_tol"),
            ("@(cross(V(p), 1, 0, 1+ln(0))) ;", "ln", "expr_tol"),
            ("@(cross(V(p), 1+1/0)) ;", "/", "direction"),
            ("I(p) <+ V(p) ? ddt(V(p)) : 0;", "ddt", "conditional"),
            ("I(p) <+ V(p) && sin(idt(1));", "idt", "conditional"),
        ] {
            let src = format!("module m(inout electrical p); analog {statement} endmodule");
            let d = &compile_vams(&src, &Default::default()).unwrap_err()[0];
            assert_eq!(d.span.start, src.find(token).unwrap(), "{d}");
            assert!(d.message.contains(reason), "{d}");
        }
        let src = "module m(inout electrical p);
            parameter integer enabled=1;
            analog if (enabled) I(p) <+ absdelay(ddt(V(p)), V(p), 2);
            endmodule";
        let out = compile_vams(src, &Default::default()).unwrap();
        assert!(out
            .analog_ir
            .emit_openvaf_va()
            .contains("absdelay(ddt(V(p)), V(p), 2)"));
    }
}
