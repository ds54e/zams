//! Electrical parameters of an elaborated logic connectmodule.
//!
//! | Resolved bit | Pull-up Gp | Pull-down Gn |
//! |---|---:|---:|
//! | 1 | s1 / (6 Rhi) | 0 |
//! | 0 | 0 | s0 / (6 Rlo) |
//! | X with drive | s1 / (6 Rhi) | s0 / (6 Rlo) |
//! | Z or undriven X | 0 | 1 / Rz |
use crate::ast::{
    AccessKind, AnalogEvent, AnalogStmt, BinaryOp, BranchAccess, ConnectModuleDecl, ConnectRule,
    ConnectRulesDecl, Diagnostic, Expr, NumericKind, PortDecl, PortDir, Span, UnaryOp,
};
use crate::elab::Disciplines;
use crate::lint::ConnectModuleSymbols;
use crate::typed::constant::{fold_constant, Parameters};
use crate::ParameterValues;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use zams_api::AmsValue;

// Use the same built-in domain names for endpoints, rules and bridge ports.
pub(crate) fn canonical_discipline(name: &str) -> &str {
    match name {
        "wire" | "reg" => "logic",
        "norton_t" => "norton",
        "real" => "wreal",
        _ => name,
    }
}

impl Disciplines<'_> {
    // Generic bridge ports and rules may also stand for specialized
    // disciplines, even if only one electrical nature is bound.
    pub(crate) fn compatible(&self, a: &str, b: &str) -> bool {
        self.same_discipline(a, b)
            || match (canonical_discipline(a), canonical_discipline(b)) {
                ("logic", d) | (d, "logic") => self.is_logic(d),
                ("electrical", d) | (d, "electrical") => self.is_electrical(d),
                _ => false,
            }
    }
}

impl ConnectRulesDecl {
    // Keep the same priority as insertion. Locations distinguish repeated
    // rules for the same module and pair with different overrides.
    pub(crate) fn candidate_rules(&self) -> String {
        let mut list = String::new();
        for rule in &self.rules {
            if let ConnectRule::Connect {
                module_name,
                from_discipline,
                to_discipline,
                span,
                ..
            } = rule
            {
                if !list.is_empty() {
                    list.push_str(", ");
                }
                let _ = write!(
                    list,
                    "{module_name} ({from_discipline} -> {to_discipline}) at {span}"
                );
            }
        }
        if list.is_empty() {
            list.push_str("none");
        }
        format!("candidate rules in '{}': {list}", self.name)
    }
}

impl ConnectModuleDecl {
    pub(crate) fn rule_mismatch(
        &self,
        disciplines: &Disciplines<'_>,
        (from, from_span): (&str, Span),
        (to, to_span): (&str, Span),
    ) -> Option<(Span, &'static str)> {
        // A parameter-only model has no signature to check. Don't cascade
        // an unknown port discipline into a second error at every rule.
        if self.ports.is_empty()
            || self.ports.iter().any(|p| {
                p.discipline
                    .as_deref()
                    .is_some_and(|d| !disciplines.contains(d))
            })
        {
            return None;
        }
        let accepts = |port: &PortDecl, disc| {
            port.discipline
                .as_deref()
                .is_none_or(|d| disciplines.compatible(d, disc))
        };
        // Ports may be reordered and a bridge can have additional inputs.
        // An inout may serve either end, but cannot serve both at once.
        let mut mismatch = (from_span, "source");
        for source in &self.ports {
            if source.endpoint_dir() == Some(PortDir::Output) || !accepts(source, from) {
                continue;
            }
            mismatch = (to_span, "destination");
            if self.ports.iter().any(|sink| {
                sink.name != source.name
                    && sink.endpoint_dir() != Some(PortDir::Input)
                    && accepts(sink, to)
            }) {
                return None;
            }
        }
        Some(mismatch)
    }

    pub(crate) fn port_signature(&self) -> String {
        self.ports
            .iter()
            .map(|p| {
                format!(
                    "{} '{}' on {} at {}",
                    p.endpoint_dir().unwrap_or(PortDir::Inout),
                    p.discipline.as_deref().unwrap_or("untyped"),
                    p.name,
                    p.discipline_location()
                )
            })
            .collect::<Vec<_>>()
            .join(", ")
    }

    pub(crate) fn bidirectional_by(
        &self,
        from: &str,
        to: &str,
        matches: impl Fn(&str, &str) -> bool,
    ) -> bool {
        // A bridge can also have input-only supply or enable ports.
        [from, to].into_iter().all(|disc| {
            self.ports.iter().any(|p| {
                p.endpoint_dir() == Some(PortDir::Inout)
                    && p.discipline
                        .as_deref()
                        .is_some_and(|name| matches(name, disc))
            })
        })
    }
}

// Lint and insertion must use the same parameter environment. A rule can
// override an early parameter on which later defaults (e.g. thresholds) depend.
pub(crate) fn parameters(
    module: Option<&ConnectModuleSymbols<'_>>,
    overrides: &[(String, Expr)],
) -> Result<ParameterValues, Diagnostic> {
    let mut values = Parameters::new();
    let evaluate = |name: &str, ty: Option<&str>, expr: &Expr, values: &Parameters, given| {
        let mut number = fold_constant(expr, values).map_err(|err| {
            err.diagnostic(
                if ty == Some("integer") {
                    "VAMS-ELAB007"
                } else {
                    "VAMS-L004"
                },
                format!("cannot resolve connectmodule parameter '{name}'"),
            )
        })?;
        // An alias has its own override status, independent of the RHS.
        number.given = Some(given);
        number.declared(ty, name, expr.span())
    };
    let declarations = module.map_or(&[][..], |cm| cm.decl.params.as_slice());
    for p in declarations {
        let number = evaluate(&p.name, p.ty.as_deref(), &p.default, &values, false)?;
        values.insert(p.name.clone(), number);
    }
    let mut explicit = BTreeMap::new();
    for (index, (name, expr)) in overrides.iter().enumerate() {
        let ty = module
            .and_then(|cm| cm.params.get(name.as_str()))
            .and_then(|p| p.ty.as_deref());
        let number = evaluate(name, ty, expr, &values, true)?;
        values.insert(name.clone(), number);
        explicit.entry(name.as_str()).or_insert(expr.span());
        // Later overrides may read a default derived from this one. Refresh
        // the dependency chain now, preserving all explicit values so far.
        for p in declarations {
            if explicit.contains_key(p.name.as_str()) {
                continue;
            }
            match evaluate(&p.name, p.ty.as_deref(), &p.default, &values, false) {
                Ok(number) => {
                    values.insert(p.name.clone(), number);
                }
                // A later override can replace or repair an invalid default.
                Err(_) if index + 1 < overrides.len() => {
                    values.remove(&p.name);
                }
                Err(d) => return Err(d),
            }
        }
    }
    // Check the final environment after dependent defaults have been refreshed.
    for p in declarations {
        let span = explicit.get(p.name.as_str()).copied();
        p.check_constraints(values[&p.name].value, &values, "VAMS-ELAB007", span)?;
    }
    Ok(ParameterValues(values))
}

// Validate all declared fields, even when a more specific setting or
// behavioral expression takes precedence over one of them.
pub(crate) fn check_electrical(values: &ParameterValues, mut report: impl FnMut(String)) {
    let get = |key: &str| values.0.get(key).map(|n| n.value);
    let vss = get("vss").unwrap_or(0.);
    if let Some(rail) = get("vsup").or(get("vdd")) {
        if rail <= vss || !(rail - vss).is_finite() {
            report(format!(
                "has invalid supply: vsup/vdd ({rail}), vss ({vss})"
            ));
        } else {
            for name in ["vtlo", "vthi", "vlo", "vhi"] {
                if let Some(v) = get(name).filter(|v| !(vss..=rail).contains(v)) {
                    report(format!("threshold {name} ({v}) is outside [{vss}, {rail}]"));
                }
            }
        }
    }
    let low = if get("vtlo").is_some() { "vtlo" } else { "vlo" };
    let high = if get("vthi").is_some() { "vthi" } else { "vhi" };
    if let (Some(lo), Some(hi)) = (get(low), get(high)) {
        if hi <= lo {
            report(format!(
                "has invalid hysteresis thresholds: {high} ({hi}) <= {low} ({lo})"
            ));
        }
    }
    for key in ["tr", "tf"] {
        if get(key).is_some_and(|t| t < 0.) {
            report(format!("has negative transition time {key}"));
        }
    }
    for key in ["rout", "rlo", "rhi", "rz", "r_on", "r_off"] {
        if let Some(r) = get(key).filter(|r| *r <= 0. || !r.recip().is_finite()) {
            report(format!("has invalid impedance {key} = {r}"));
        }
    }
}

impl crate::SourceFile {
    /// Bind a named logic bridge directly from a library (e.g. an amsd IE
    /// card), without requiring a synthetic top module or netlist.
    pub fn logic_connectmodule(
        &self,
        name: &str,
        overrides: &BTreeMap<String, f64>,
    ) -> Result<LogicConnectModule, Diagnostic> {
        let lint = crate::lint::lint_source_inner(self, Default::default(), "VAMS-ELAB007", None);
        if let Some(error) = lint
            .diagnostics
            .into_iter()
            .find(|d| d.severity == crate::Severity::Error)
        {
            return Err(error);
        }
        let cm = lint.connect_modules.get(name).ok_or_else(|| {
            Diagnostic::error(
                "VAMS-L002",
                Span::new(1, 1, 0, 0),
                format!("missing connectmodule '{name}'"),
            )
        })?;
        let disciplines = self.disciplines();
        let span = cm.decl.span;
        let logic = ("logic", span);
        let electrical = ("electrical", span);
        if cm
            .decl
            .rule_mismatch(&disciplines, logic, electrical)
            .is_some()
            && cm
                .decl
                .rule_mismatch(&disciplines, electrical, logic)
                .is_some()
        {
            return Err(Diagnostic::error(
                "VAMS-L002",
                span,
                format!("connectmodule '{name}' requires compatible logic and electrical ports"),
            ));
        }
        let mut params = Vec::new();
        for (key, &value) in overrides {
            let Some(param) = cm
                .params
                .get(key.as_str())
                .filter(|p| !p.local && value.is_finite())
            else {
                return Err(Diagnostic::error(
                    "VAMS-ELAB007",
                    span,
                    format!("invalid parameter override {key} on {name}"),
                ));
            };
            let literal = crate::NumberLiteral {
                kind: NumericKind::Real,
                span: param.default.span(),
            };
            params.push((key.clone(), Expr::Number(value, literal)));
        }
        let values = parameters(Some(cm), &params)?;
        LogicConnectModule::lower(&values, Some(cm.decl), &disciplines, span)
    }
}

/// Resistances in ohms and Schmitt thresholds as fractions of the live rail span.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LogicConnectModule {
    pub rhi: f64,
    pub rlo: f64,
    pub rz: f64,
    pub low_ratio: f64,
    pub high_ratio: f64,
    /// Nominal rails used to normalize absolute thresholds.
    pub vsup: f64,
    pub vss: f64,
    /// Low and high target voltages as fractions of the live rail span.
    pub drive_ratios: [f64; 2],
    /// Seconds. None leaves the caller's pin template unchanged.
    pub tr: Option<f64>,
    pub tf: Option<f64>,
    /// Event controls for the falling and rising edges respectively.
    pub events: [SenseEvent; 2],
    /// A continuous assignment also drives a value before the first crossing.
    pub continuous: Option<VoltageComparator>,
}

/// A rising comparator, normalized to put the pad voltage on the left.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VoltageComparator {
    /// Original trip voltage on the nominal rails, before ratio conversion.
    pub level: f64,
    /// True for `V(pad) >= level`, false for `V(pad) > level`.
    pub inclusive: bool,
}

impl Default for LogicConnectModule {
    fn default() -> Self {
        Self {
            rhi: 50.,
            rlo: 50.,
            rz: 1e9,
            low_ratio: 1. / 3.,
            high_ratio: 2. / 3.,
            vsup: 1.8,
            vss: 0.,
            drive_ratios: [0., 1.],
            tr: None,
            tf: None,
            events: [SenseEvent::Cross; 2],
            continuous: None,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SenseEvent {
    Disabled,
    Cross,
    Above,
}

/// A single-ended event expression reduced to sign * (V(pad) - level).
/// Keep the sign so above(trip - V(pad)) selects a falling edge.
struct VoltageGuard<'a> {
    pad: &'a str,
    sign: i32,
    level: f64,
}

fn voltage_guard<'a>(
    expr: &'a Expr,
    cm: &ConnectModuleDecl,
    values: &ParameterValues,
) -> Result<VoltageGuard<'a>, Diagnostic> {
    match expr {
        Expr::Branch(b) if b.kind == AccessKind::Voltage => {
            sense_port(cm, b)?;
            if b.n.as_deref().is_some_and(|n| n != "0") {
                return Err(unsupported(b.span));
            }
            Ok(VoltageGuard {
                pad: &b.p,
                sign: 1,
                level: 0.,
            })
        }
        Expr::Unary {
            op: UnaryOp::Pos,
            expr,
            ..
        } => voltage_guard(expr, cm, values),
        Expr::Unary {
            op: UnaryOp::Neg,
            expr,
            ..
        } => {
            let mut guard = voltage_guard(expr, cm, values)?;
            guard.sign = -guard.sign;
            Ok(guard)
        }
        Expr::Binary {
            op: op @ (BinaryOp::Add | BinaryOp::Sub),
            lhs,
            rhs,
            ..
        } => {
            let subtract = *op == BinaryOp::Sub;
            let (mut guard, offset) = if let Ok(value) = values.evaluate(lhs) {
                let mut guard = voltage_guard(rhs, cm, values)?;
                if subtract {
                    guard.sign = -guard.sign;
                }
                (guard, value)
            } else {
                let value = values.evaluate(rhs)?;
                (
                    voltage_guard(lhs, cm, values)?,
                    if subtract { -value } else { value },
                )
            };
            guard.level -= f64::from(guard.sign) * offset;
            Ok(guard)
        }
        _ => Err(unsupported(expr.span())),
    }
}

impl LogicConnectModule {
    /// Scale the original comparator to the live rails. Keep its exact source
    /// voltage at nominal supply, even if a ratio round trip would change it.
    pub fn continuous_at(&self, vdd: f64, vss: f64) -> Option<VoltageComparator> {
        let mut cmp = self.continuous?;
        if vdd != self.vsup || vss != self.vss {
            let ratio = (cmp.level - self.vss) / (self.vsup - self.vss);
            cmp.level = vss + ratio * (vdd - vss);
        }
        Some(cmp)
    }

    /// Evaluate a continuous assignment or asserted above guard at initialization.
    /// An explicit cross event requires a change of sign.
    pub fn initial_event(&self, pad: f64, vdd: f64, vss: f64) -> Option<bool> {
        if let Some(cmp) = self.continuous_at(vdd, vss) {
            return Some(if cmp.inclusive {
                pad >= cmp.level
            } else {
                pad > cmp.level
            });
        }
        let span = vdd - vss;
        if self.events[0] == SenseEvent::Above && pad < vss + self.low_ratio * span {
            Some(false)
        } else if self.events[1] == SenseEvent::Above && pad > vss + self.high_ratio * span {
            Some(true)
        } else {
            None
        }
    }

    pub(crate) fn lower(
        values: &ParameterValues,
        decl: Option<&ConnectModuleDecl>,
        disciplines: &Disciplines<'_>,
        span: Span,
    ) -> Result<Self, Diagnostic> {
        let mut invalid = None;
        check_electrical(values, |reason| {
            invalid.get_or_insert(reason);
        });
        if let Some(reason) = invalid {
            return Err(Diagnostic::error("VAMS-L004", span, reason));
        }
        let get = |name: &str| values.0.get(name).map(|v| v.value);
        let mut model = Self::default();
        let rout = get("rout").or(get("r_on")).unwrap_or(model.rhi);
        model.rhi = get("rhi").unwrap_or(rout);
        model.rlo = get("rlo").unwrap_or(rout);
        model.rz = get("rz").or(get("r_off")).unwrap_or(model.rz);
        model.tr = get("tr");
        model.tf = get("tf").or(model.tr);
        model.vss = get("vss").unwrap_or(0.);
        let supply = get("vsup").or(get("vdd"));
        model.vsup = supply.unwrap_or(model.vsup);
        let mut body = Behavior::default();
        if let Some(cm) = decl {
            for block in &cm.analog_blocks {
                body.statement(&block.body, cm, disciplines, values)?;
            }
            for assignment in &cm.assignments {
                let (pad, cmp) = comparison(&assignment.rhs, cm, values)?;
                body.receiver(pad, &assignment.lhs, assignment.lhs_span)?;
                for rising in [false, true] {
                    body.edge(rising, cmp.level, SenseEvent::Cross, assignment.rhs.span())?;
                }
                model.continuous = Some(cmp);
            }
        }
        if let Some((low, high, rise, fall)) = body.drive {
            model.tr = Some(rise);
            model.tf = Some(fall);
            model.vsup = supply.unwrap_or(high);
            if supply.is_none() {
                model.vss = get("vss").unwrap_or(low);
            }
            model.drive_ratios = [low, high].map(|v| (v - model.vss) / (model.vsup - model.vss));
        }
        let range = model.vsup - model.vss;
        let ratio = |v: f64| (v - model.vss) / range;
        model.low_ratio = get("vtlo").or(get("vlo")).map_or(model.low_ratio, ratio);
        model.high_ratio = get("vthi").or(get("vhi")).map_or(model.high_ratio, ratio);
        let [lo, hi] = body.edges;
        if let Some((level, _)) = lo.or(hi) {
            // One comparator has one threshold, even when it publishes
            // only one polarity. Two ordered guards give Schmitt behavior.
            model.low_ratio = ratio(lo.map_or(level, |e| e.0));
            model.high_ratio = ratio(hi.map_or(level, |e| e.0));
            model.events = body.edges.map(|e| e.map_or(SenseEvent::Disabled, |e| e.1));
        }
        if !range.is_finite()
            || range <= 0.
            || !model
                .drive_ratios
                .into_iter()
                .all(|v| (0.0..=1.0).contains(&v))
            || !(0.0..=1.0).contains(&model.low_ratio)
            || !(0.0..=1.0).contains(&model.high_ratio)
            || model.low_ratio > model.high_ratio
            || (lo.is_none() && hi.is_none() && model.low_ratio == model.high_ratio)
        {
            return Err(Diagnostic::error(
                "VAMS-L004",
                span,
                "invalid resolved supply, thresholds or drive levels",
            ));
        }
        Ok(model)
    }
}

#[derive(Default)]
struct Behavior {
    receiver: Option<(String, String)>,
    drive: Option<(f64, f64, f64, f64)>,
    edges: [Option<(f64, SenseEvent)>; 2],
}

impl Behavior {
    // A scalar crossing cannot merge guards for different pads or outputs.
    fn receiver(&mut self, pad: &str, output: &str, span: Span) -> Result<(), Diagnostic> {
        if let Some((a, q)) = &self.receiver {
            if pad != a || output != q {
                return Err(Diagnostic::error(
                    "VAMS-L002",
                    span,
                    "connectmodule guards must use the same input and output",
                ));
            }
        } else {
            self.receiver = Some((pad.into(), output.into()));
        }
        Ok(())
    }

    fn edge(
        &mut self,
        rising: bool,
        level: f64,
        kind: SenseEvent,
        span: Span,
    ) -> Result<(), Diagnostic> {
        let edge = &mut self.edges[usize::from(rising)];
        if edge.replace((level, kind)).is_some() {
            return Err(Diagnostic::error(
                "VAMS-L004",
                span,
                "multiple connectmodule guards for the same direction",
            ));
        }
        Ok(())
    }

    fn statement(
        &mut self,
        stmt: &AnalogStmt,
        cm: &ConnectModuleDecl,
        disciplines: &Disciplines<'_>,
        values: &ParameterValues,
    ) -> Result<(), Diagnostic> {
        match stmt {
            AnalogStmt::Block { stmts, .. } => {
                for s in stmts {
                    self.statement(s, cm, disciplines, values)?;
                }
            }
            AnalogStmt::Contribute {
                lhs,
                rhs: Expr::Call { name, args, span },
                ..
            } if name == "transition" && lhs.kind == AccessKind::Voltage => {
                let (delay, rise, fall) = values.transition_timing(args, *span)?;
                if delay != 0. {
                    return Err(Diagnostic::error(
                        "VAMS-L004",
                        args[1].span(),
                        "connectmodule transition requires zero delay",
                    ));
                }
                if self.drive.is_some()
                    || lhs.n.as_deref().is_some_and(|n| n != "0")
                    || !cm
                        .ports
                        .iter()
                        .any(|p| p.name == lhs.p && p.endpoint_dir() != Some(PortDir::Input))
                {
                    return Err(unsupported(*span));
                }
                // Evaluate the two logic states with the same numeric kinds
                // and overrides as parameter folding, including ternaries.
                // An auxiliary logic input may precede the data port.
                let input = cm
                    .ports
                    .iter()
                    .find(|p| {
                        p.endpoint_dir() != Some(PortDir::Output)
                            && references(&args[0], &p.name)
                            && p.discipline
                                .as_deref()
                                .is_some_and(|d| disciplines.is_logic(d))
                    })
                    .ok_or_else(|| unsupported(*span))?;
                let level = |bit| {
                    values
                        .with_variable(&input.name, bit, NumericKind::Integer, *span)?
                        .evaluate(&args[0])
                };
                let (low, high) = (level(0.)?, level(1.)?);
                if high <= low {
                    return Err(unsupported(args[0].span()));
                }
                self.drive = Some((low, high, rise, fall));
            }
            AnalogStmt::Event { event, body, span } => {
                let arguments = event.resolve_arguments(Some(&values.0))?;
                let (expr, dir, kind) = match event {
                    AnalogEvent::Above { expr, .. } => (expr, 1, SenseEvent::Above),
                    AnalogEvent::Cross { expr, .. } => (expr, arguments.dir, SenseEvent::Cross),
                    _ => return Err(unsupported(*span)),
                };
                let VoltageGuard { pad, level, sign } = voltage_guard(expr, cm, values)?;
                let dir = dir * sign;
                let mut body = body.as_ref();
                while let AnalogStmt::Block { stmts, .. } = body {
                    let [only] = stmts.as_slice() else {
                        return Err(unsupported(*span));
                    };
                    body = only;
                }
                match body {
                    AnalogStmt::Assign { lhs, rhs, span } => {
                        self.receiver(pad, lhs, *span)?;
                        if let Ok(value) = values.evaluate(rhs) {
                            if dir == 0 || value != f64::from(dir > 0) {
                                return Err(unsupported(rhs.span()));
                            }
                        } else {
                            let (input, cmp) = comparison(rhs, cm, values)?;
                            if input != pad || cmp.level != level {
                                return Err(unsupported(rhs.span()));
                            }
                            if cmp.inclusive {
                                return Err(Diagnostic::error(
                                    "VAMS-L004",
                                    rhs.span(),
                                    "inclusive comparison in an event-controlled connectmodule assignment is unsupported",
                                ));
                            }
                        }
                    }
                    AnalogStmt::Empty(_) => {}
                    _ => return Err(unsupported(*span)),
                }
                if dir >= 0 {
                    self.edge(true, level, kind, *span)?;
                }
                if dir <= 0 {
                    self.edge(false, level, kind, *span)?;
                }
            }
            AnalogStmt::Empty(_) => {}
            _ => return Err(unsupported(cm.span)),
        }
        Ok(())
    }
}

fn references(expr: &Expr, port: &str) -> bool {
    match expr {
        Expr::Ident(id, _) => id == port,
        Expr::Unary { expr, .. } => references(expr, port),
        Expr::Binary { lhs, rhs, .. } => references(lhs, port) || references(rhs, port),
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => [cond, then_expr, else_expr]
            .iter()
            .any(|e| references(e, port)),
        Expr::Call { args, .. } => args.iter().any(|e| references(e, port)),
        _ => false,
    }
}

fn sense_port(cm: &ConnectModuleDecl, b: &BranchAccess) -> Result<(), Diagnostic> {
    if cm
        .ports
        .iter()
        .any(|p| p.name == b.p && p.endpoint_dir() != Some(PortDir::Output))
    {
        Ok(())
    } else {
        Err(Diagnostic::error(
            "VAMS-L002",
            b.span,
            "expected a voltage on an electrical input or inout port",
        ))
    }
}

fn comparison<'a>(
    expr: &'a Expr,
    cm: &ConnectModuleDecl,
    values: &ParameterValues,
) -> Result<(&'a str, VoltageComparator), Diagnostic> {
    let Expr::Binary { op, lhs, rhs, .. } = expr else {
        return Err(unsupported(expr.span()));
    };
    let (voltage, threshold, inclusive) = match op {
        BinaryOp::Gt => (lhs, rhs, false),
        BinaryOp::Ge => (lhs, rhs, true),
        BinaryOp::Lt => (rhs, lhs, false),
        BinaryOp::Le => (rhs, lhs, true),
        _ => return Err(unsupported(expr.span())),
    };
    let guard = voltage_guard(voltage, cm, values)?;
    if guard.sign < 0 {
        return Err(unsupported(voltage.span()));
    }
    let level = guard.level + values.evaluate(threshold)?;
    Ok((guard.pad, VoltageComparator { level, inclusive }))
}

fn unsupported(span: Span) -> Diagnostic {
    Diagnostic::error("VAMS-L004", span, "unsupported connectmodule behavior: expected a logic-driven voltage transition or voltage comparator with above/cross guards")
}

/// Drive strengths for the two Norton branches. An undriven pin starts released.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RailDrive {
    Released,
    Driven { up: u8, down: u8 },
}

impl RailDrive {
    /// Decode a resolved bit from the ABI's val/xz planes. Signed strength
    /// intervals preserve both ends of contention. Positive legacy (s0,s1)
    /// pairs and omitted strengths follow the scalar solver convention.
    pub fn from_bit(val: bool, xz: bool, strength: (i8, i8)) -> Self {
        if xz && (val || strength == (0, 0)) {
            return Self::Released;
        }
        let (lo, hi) = strength;
        let down = if lo < 0 || hi < 0 {
            lo.min(0).unsigned_abs()
        } else {
            lo as u8
        };
        Self::Driven {
            up: if val || xz { hi.clamp(0, 7) as u8 } else { 0 },
            down: if !val { down.min(7) } else { 0 },
        }
    }

    /// [Gp, Gn] in siemens. With known rails the pad Norton equivalent is
    /// g = Gp + Gn, j = Gp*VDD + Gn*VSS. Finite rails require both branches.
    pub fn conductances(self, model: &LogicConnectModule) -> [f64; 2] {
        match self {
            Self::Released => [0., model.rz.recip()],
            Self::Driven { up, down } => {
                let [lo, hi] = model.drive_ratios;
                let gp = f64::from(up) / (6. * model.rhi);
                let gn = f64::from(down) / (6. * model.rlo);
                [hi * gp + lo * gn, (1. - hi) * gp + (1. - lo) * gn]
            }
        }
    }

    /// One-port equivalent when the rail voltages are supplied by the caller.
    pub fn norton(self, model: &LogicConnectModule, vdd: f64, vss: f64) -> AmsValue {
        let [gp, gn] = self.conductances(model);
        AmsValue::norton(gp + gn, gp * vdd + gn * vss)
    }
}

#[cfg(test)]
mod tests {
    use crate::compile_vams;

    const SOURCE: &str = "
        discipline analog_wire; potential Voltage; flow Current; enddiscipline
        connectmodule driver(input logic bit_in, output electrical pad);
            parameter real rout=50, rhi=rout, vdd=1.8, vthi=0.7*vdd;
            localparam real rsum=rhi+rout;
        endconnectmodule
        connectrules config_rules;
            connect driver #(.vdd(3), .rout(20)) (logic, electrical);
        endconnectrules
        module digital(output logic b); endmodule
        module top; analog_wire net_a; digital u(net_a); endmodule";

    #[test]
    fn missing_selector_lists_blocks_at_their_declarations() {
        let src = "connectrules z; endconnectrules\n  connectrules a; endconnectrules\nmodule top; endmodule";
        let opts = crate::ElaborateOptions {
            connectrules: Some("missing".into()),
            ..Default::default()
        };
        let errors = compile_vams(src, &opts).unwrap_err();
        assert_eq!(errors[0].code, "VAMS-ELAB010");
        assert_eq!(
            errors[0].span,
            crate::Span::new(1, 1, 0, "connectrules".len())
        );
        assert!(errors[0]
            .message
            .ends_with("available connectrules: 'z' at 1:1, 'a' at 2:3"));
    }

    #[test]
    fn bridge_signatures_and_rule_selection_use_the_same_nature_pair() {
        let src = "discipline pin; potential Level; flow Current; enddiscipline
            discipline pad; domain continuous; flow Current; potential Level; enddiscipline
            discipline other; potential Voltage; flow Current; enddiscipline
            nature Level; access=Read; endnature
            connectmodule driver(input logic d, output pin a);
                parameter real vsup=2;
            endconnectmodule
            connectrules rules;
                connect different (logic, other);
                connect driver (logic, pad);
                connect generic (logic, electrical);
            endconnectrules
            module source(output logic d); endmodule
            module top; pin x; source u(x); endmodule";
        let out = compile_vams(src, &Default::default()).unwrap();
        assert!(out.diagnostics.is_empty());
        assert_eq!(out.inserted_connectmodules[0].connectmodule, "driver");

        let bad = src.replace("driver (logic, pad)", "driver (logic, other)");
        let errors = compile_vams(&bad, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1);
        assert_eq!(errors[0].code, "VAMS-L002");
        assert!(errors[0]
            .message
            .contains("destination discipline mismatch"));
        assert_eq!(errors[0].span.start, bad.rfind("other").unwrap());
    }

    #[test]
    fn nature_bindings_infer_continuous_domain_and_rules_recompute_defaults() {
        for binding in [
            "potential Voltage; flow Current;",
            "potential Voltage;",
            "flow Current;",
        ] {
            let src = SOURCE.replace("potential Voltage; flow Current;", binding);
            let result = compile_vams(&src, &Default::default()).unwrap();
            let [cm] = result.inserted_connectmodules.as_slice() else {
                panic!("expected one crossing for {binding}");
            };
            assert_eq!(cm.connectmodule, "driver");
            assert_eq!(cm.params["rhi"], 20.);
            assert_eq!(cm.params["rsum"], 40.);
            assert!((cm.params["vthi"] - 2.1).abs() < 1e-12);
            let model = cm.logic_model.unwrap();
            assert_eq!(model.rhi, 20.);
            assert!((model.high_ratio - 0.7).abs() < 1e-12);
        }
    }

    #[test]
    fn connectmodule_header_overrides_propagate_inferred_numeric_kinds() {
        let src = "connectmodule drive #(parameter rout=50, rhi=rout,
                      parameter real rlo=rhi/2, vdd=2)(input logic d, output electrical a);
                   endconnectmodule
                   connectrules rules; connect drive #(.rout(5.0)) (logic, electrical); endconnectrules
                   module bit_source(output logic d); endmodule
                   module top; electrical a; bit_source u(a); endmodule";
        for (value, half) in [("5.0", 2.5), ("5", 2.)] {
            let src = src.replace("5.0", value);
            let result = compile_vams(&src, &Default::default()).unwrap();
            let model = result.inserted_connectmodules[0].logic_model.unwrap();
            assert_eq!((model.rhi, model.rlo), (5., half));
        }
    }

    #[test]
    fn connectmodule_integer_defaults_require_exact_i32_values() {
        for (expr, token) in [("3.7", "3.7"), ("1e20", "1e20"), ("1/0", "/")] {
            let src = format!(
                "connectmodule c; parameter integer k={expr}; endconnectmodule
                               module top; endmodule"
            );
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_eq!(errors[0].code, "VAMS-ELAB007");
            assert_eq!(&src[errors[0].span.start..errors[0].span.end], token);
        }
    }

    #[test]
    fn thresholds_must_be_within_declared_and_overridden_rails() {
        for supply in ["vsup", "vdd"] {
            let src = format!(
                "connectmodule c(input logic d, output electrical a);
                parameter real vss=1, {supply}=3, vtlo=1, vthi=3;
                endconnectmodule module top; endmodule"
            );
            compile_vams(&src, &Default::default()).unwrap();
            for bad in [
                src.replace("vtlo=1", "vtlo=0.9"),
                src.replace("vthi=3", "vthi=3.1"),
            ] {
                let errors = compile_vams(&bad, &Default::default()).unwrap_err();
                assert_eq!(errors[0].code, "VAMS-L004");
            }
        }
        for bad in [".vthi(3.1)", ".vtlo(-0.1)"] {
            let src = SOURCE
                .replace("vthi=0.7*vdd", "vtlo=0, vthi=0.7*vdd")
                .replace(".rout(20)", bad);
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_eq!(errors[0].code, "VAMS-L004");
        }
    }

    #[test]
    fn invalid_override_identifies_the_selected_rule_and_preserves_the_net_and_model() {
        let src = "connectmodule drive(input logic d, output electrical a);
  parameter real vsup=1.8, rout=50;
endconnectmodule
connectrules z_first;
  connect drive #(.rout(0)) (logic,electrical);
endconnectrules
connectrules a_last; connect drive (logic,electrical); endconnectrules
module load(input electrical x); endmodule
module tap(input logic x); endmodule
module top(input logic din); load u(din); tap monitor(din); endmodule";
        let start = src.find("connect drive").unwrap();
        for errors in [
            compile_vams(src, &Default::default()).unwrap_err(),
            crate::compile_typed_vams_for_circuit(src, &Default::default()).unwrap_err(),
        ] {
            assert_eq!(errors.len(), 1, "{errors:?}");
            let error = &errors[0];
            assert_eq!(error.code, "VAMS-L004");
            assert_eq!(
                error.span,
                crate::Span::new(5, 3, start, start + "connect".len())
            );
            assert!(
                error
                    .message
                    .contains("top.din (drive) for logic -> electrical"),
                "{error}"
            );
        }
    }

    #[test]
    fn integer_parameter_rejects_fractional_override() {
        let src = SOURCE
            .replace(
                "parameter real rout=50,",
                "parameter integer rout=50; parameter real",
            )
            .replace(".rout(20)", ".rout(5.9)");
        let errors = compile_vams(&src, &Default::default()).unwrap_err();
        let d = &errors[0];
        assert_eq!(d.code, "VAMS-ELAB007");
        assert!(
            d.message.contains("rout") && d.message.contains("integer"),
            "{d}"
        );
        assert_eq!(&src[d.span.start..d.span.end], "5.9");
        let ok = compile_vams(&src.replace("5.9", "5.0"), &Default::default()).unwrap();
        assert_eq!(ok.inserted_connectmodules[0].params["rhi"], 5.);
    }

    #[test]
    fn invalid_rule_overrides_point_to_the_offending_value() {
        for (name, reason) in [
            ("rout_typo", "unknown parameter override"),
            ("vdd", "duplicate parameter override"),
            ("rsum", "cannot override localparam"),
        ] {
            let src = SOURCE.replace(".rout(20)", &format!(".{name}(20)"));
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            let d = &errors[0];
            assert_eq!(d.code, "VAMS-ELAB007");
            assert!(d.message.contains(&format!("{reason} {name}")), "{d}");
            assert_eq!(&src[d.span.start..d.span.end], "20");
        }
    }
}
