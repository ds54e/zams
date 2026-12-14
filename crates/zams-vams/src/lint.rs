//! Static lint & semantic validation for Verilog-AMS sources.
//!
//! Per RFC-0001 §1:
//! - NEVER auto-inject `cross()` for unguarded `if/else` discontinuities inside `analog` blocks;
//!   instead emit a diagnostic (`VAMS-L001`) so the author explicitly guards them.
//! - Reject invalid domains (`VAMS-L002`), invalid nature units / `abstol` (`VAMS-L003`),
//!   and missing/invalid connectmodule supplies or thresholds (`VAMS-L004`).
//! - Warn on `split` connectrules for bidirectional boundaries (`VAMS-L005`, RFC §1).

use crate::ast::*;
use std::collections::{BTreeMap, BTreeSet};

/// Configuration for the static linter.
#[derive(Clone, Copy, Debug)]
pub struct LintConfig {
    /// If true, unguarded `if/else` in `analog` is an `Error`; otherwise a `Warning`.
    pub strict_discontinuity: bool,
}

impl Default for LintConfig {
    fn default() -> Self {
        Self {
            strict_discontinuity: true,
        }
    }
}

pub(crate) const STANDARD_NATURES: [&str; 4] = ["Voltage", "Current", "Flux", "Charge"];

/// Runs all static lints and semantic checks on a parsed [`SourceFile`].
pub fn lint_source(file: &SourceFile, cfg: LintConfig) -> Vec<Diagnostic> {
    let mut diags = Vec::new();
    let mut known_natures = BTreeSet::from(STANDARD_NATURES.map(str::to_owned));
    let mut known_disciplines = BTreeSet::from([
        "electrical".to_string(),
        "logic".to_string(),
        "wreal".to_string(),
        "norton".to_string(),
        "norton_t".to_string(),
        "wire".to_string(),
        "reg".to_string(),
        "real".to_string(),
        "integer".to_string(),
    ]);

    // Discipline bindings can refer to natures declared later in the file.
    for item in &file.items {
        if let TopItem::Nature(n) = item {
            known_natures.insert(n.name.clone());
        }
    }
    for item in &file.items {
        match item {
            TopItem::Nature(n) => {
                lint_nature(n, &mut diags);
            }
            TopItem::Discipline(d) => {
                known_disciplines.insert(d.name.clone());
                lint_discipline(d, &known_natures, &mut diags);
            }
            _ => {}
        }
    }

    let mut connect_modules: BTreeMap<String, &ConnectModuleDecl> = BTreeMap::new();
    for item in &file.items {
        if let TopItem::ConnectModule(cm) = item {
            connect_modules.insert(cm.name.clone(), cm);
            lint_connectmodule(cm, &known_disciplines, cfg, &mut diags);
        }
    }

    for item in &file.items {
        match item {
            TopItem::ConnectRules(cr) => {
                lint_connectrules(cr, &known_disciplines, &connect_modules, &mut diags);
            }
            TopItem::Module(m) => {
                lint_module(m, &known_disciplines, cfg, &mut diags);
            }
            _ => {}
        }
    }

    diags
}

fn lint_nature(n: &NatureDecl, diags: &mut Vec<Diagnostic>) {
    if let Some(units) = &n.units {
        if units.trim().is_empty() {
            diags.push(Diagnostic::error(
                "VAMS-L003",
                n.span,
                format!("nature '{}' has empty units string", n.name),
            ));
        }
    }
    if let Some(abstol) = n.abstol {
        if !abstol.is_finite() || abstol <= 0.0 {
            diags.push(Diagnostic::error(
                "VAMS-L003",
                n.span,
                format!("nature '{}' has non-positive abstol ({abstol})", n.name),
            ));
        }
    }
}

fn lint_discipline(
    d: &DisciplineDecl,
    known_natures: &BTreeSet<String>,
    diags: &mut Vec<Diagnostic>,
) {
    if let Some(raw) = &d.domain_raw {
        diags.push(Diagnostic::error(
            "VAMS-L002",
            d.span,
            format!(
                "discipline '{}' has invalid domain '{}' (expected 'continuous' or 'discrete')",
                d.name, raw
            ),
        ));
    }
    if let Some(p) = &d.potential {
        if !known_natures.contains(p) {
            diags.push(Diagnostic::error(
                "VAMS-L003",
                d.span,
                format!(
                    "discipline '{}' references unknown potential nature '{p}'",
                    d.name
                ),
            ));
        }
    }
    if let Some(f) = &d.flow {
        if !known_natures.contains(f) {
            diags.push(Diagnostic::error(
                "VAMS-L003",
                d.span,
                format!(
                    "discipline '{}' references unknown flow nature '{f}'",
                    d.name
                ),
            ));
        }
    }
}

fn lint_connectmodule(
    cm: &ConnectModuleDecl,
    known_disciplines: &BTreeSet<String>,
    cfg: LintConfig,
    diags: &mut Vec<Diagnostic>,
) {
    check_parameters(&cm.params, diags);
    match crate::connect::parameters(&cm.params, &[]) {
        Ok(values) => lint_connectmodule_parameters(cm, &values, diags),
        Err(error) => diags.push(error),
    }

    for port in &cm.ports {
        if let Some(d) = &port.discipline {
            if !known_disciplines.contains(d) {
                diags.push(Diagnostic::error(
                    "VAMS-L002",
                    port.span,
                    format!(
                        "connectmodule '{}' port '{}' uses unknown discipline '{d}'",
                        cm.name, port.name
                    ),
                ));
            }
        }
    }

    let param_names: BTreeSet<String> = cm.params.iter().map(|p| p.name.clone()).collect();
    for ab in &cm.analog_blocks {
        lint_analog_stmt(&ab.body, false, &param_names, cfg, diags);
    }
}

fn lint_connectmodule_parameters(
    cm: &ConnectModuleDecl,
    param_map: &BTreeMap<String, f64>,
    diags: &mut Vec<Diagnostic>,
) {
    // Passive Norton and real-valued bridges need no logic supply.
    let has_logic = cm.ports.iter().any(|p| {
        p.discipline
            .as_deref()
            .map(crate::connect::canonical_discipline)
            == Some("logic")
    });
    let has_electrical = cm
        .ports
        .iter()
        .any(|p| p.discipline.as_deref() == Some("electrical"));
    let vsup = param_map
        .get("vsup")
        .or_else(|| param_map.get("vdd"))
        .copied();
    let vss = param_map.get("vss").copied().unwrap_or(0.0);
    match vsup {
        None if has_logic && has_electrical => {
            diags.push(Diagnostic::error(
                "VAMS-L004",
                cm.span,
                format!(
                    "connectmodule '{}' is missing required supply parameter ('vsup' or 'vdd')",
                    cm.name
                ),
            ));
        }
        Some(v) if v <= vss => {
            diags.push(Diagnostic::error(
                "VAMS-L004",
                cm.span,
                format!(
                    "connectmodule '{}' has invalid supply: vsup/vdd ({v}) <= vss ({vss})",
                    cm.name
                ),
            ));
        }
        _ => {}
    }

    if let Some(rail) = vsup.filter(|v| *v > vss) {
        for name in ["vtlo", "vthi"] {
            if let Some(&threshold) = param_map.get(name) {
                if !(vss..=rail).contains(&threshold) {
                    diags.push(Diagnostic::error(
                        "VAMS-L004",
                        cm.span,
                        format!("connectmodule '{}' threshold {name} ({threshold}) is outside [{vss}, {rail}]", cm.name),
                    ));
                }
            }
        }
    }
    if let (Some(&vthi), Some(&vtlo)) = (param_map.get("vthi"), param_map.get("vtlo")) {
        if vthi <= vtlo {
            diags.push(Diagnostic::error(
                "VAMS-L004",
                cm.span,
                format!(
                    "connectmodule '{}' has invalid hysteresis thresholds: vthi ({vthi}) <= vtlo ({vtlo})",
                    cm.name
                ),
            ));
        }
    }

    for imp in ["rout", "rlo", "rhi", "rz"] {
        if let Some(&r) = param_map.get(imp) {
            if r <= 0.0 {
                diags.push(Diagnostic::error(
                    "VAMS-L004",
                    cm.span,
                    format!(
                        "connectmodule '{}' has non-positive impedance {imp} = {r}",
                        cm.name
                    ),
                ));
            }
        }
    }
}

fn lint_connectrules(
    cr: &ConnectRulesDecl,
    known_disciplines: &BTreeSet<String>,
    connect_modules: &BTreeMap<String, &ConnectModuleDecl>,
    diags: &mut Vec<Diagnostic>,
) {
    for rule in &cr.rules {
        match rule {
            ConnectRule::Connect {
                module_name,
                mode,
                from_discipline,
                to_discipline,
                span,
                params,
            } => {
                let mut seen = BTreeSet::new();
                for (name, expr) in params {
                    let reason = if !seen.insert(name) {
                        "duplicate parameter override"
                    } else if let Some(cm) = connect_modules.get(module_name) {
                        match cm.params.iter().find(|p| p.name == *name) {
                            Some(p) if p.local => "cannot override localparam",
                            Some(_) => continue,
                            None => "unknown parameter override",
                        }
                    } else {
                        continue;
                    };
                    diags.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        expr.span(),
                        format!("{reason} {name} on {module_name}"),
                    ));
                }
                if !known_disciplines.contains(from_discipline) {
                    diags.push(Diagnostic::error(
                        "VAMS-L002",
                        *span,
                        format!(
                            "connectrules '{}' references unknown discipline '{from_discipline}'",
                            cr.name
                        ),
                    ));
                }
                if !known_disciplines.contains(to_discipline) {
                    diags.push(Diagnostic::error(
                        "VAMS-L002",
                        *span,
                        format!(
                            "connectrules '{}' references unknown discipline '{to_discipline}'",
                            cr.name
                        ),
                    ));
                }
                if *mode == ConnectMode::Split {
                    let is_bidir = connect_modules.get(module_name).map_or_else(
                        || module_name.to_ascii_lowercase().contains("bidir"),
                        |cm| cm.bidirectional(from_discipline, to_discipline),
                    );
                    if is_bidir {
                        diags.push(Diagnostic::warning(
                            "VAMS-L005",
                            *span,
                            format!(
                                "connectrules '{}' uses 'split' on bidirectional connectmodule '{}'; \
                                 use a single SV net with self-exclusion mask ('merged')",
                                cr.name, module_name
                            ),
                        ));
                    }
                }
            }
            ConnectRule::Resolve { discipline, span } => {
                if !known_disciplines.contains(discipline) {
                    diags.push(Diagnostic::error(
                        "VAMS-L002",
                        *span,
                        format!(
                            "connectrules '{}' resolve references unknown discipline '{discipline}'",
                            cr.name
                        ),
                    ));
                }
            }
        }
    }
}

fn check_parameters(params: &[ParamDecl], diags: &mut Vec<Diagnostic>) {
    let mut names = BTreeSet::new();
    for p in params {
        if !names.insert(&p.name) {
            diags.push(Diagnostic::error(
                "VAMS-ELAB007",
                p.span,
                format!("duplicate parameter declaration '{}'", p.name),
            ));
        }
    }
}

fn lint_module(
    m: &ModuleDecl,
    known_disciplines: &BTreeSet<String>,
    cfg: LintConfig,
    diags: &mut Vec<Diagnostic>,
) {
    check_parameters(&m.params, diags);
    let mut instances = BTreeSet::new();
    for inst in &m.instances {
        if !instances.insert(&inst.instance_name) {
            diags.push(Diagnostic::error(
                "VAMS-ELAB007",
                inst.span,
                format!("duplicate instance name '{}'", inst.instance_name),
            ));
        }
    }
    for port in &m.ports {
        if let Some(d) = &port.discipline {
            if !known_disciplines.contains(d) {
                diags.push(Diagnostic::error(
                    "VAMS-L002",
                    port.span,
                    format!(
                        "module '{}' port '{}' uses unknown discipline '{d}'",
                        m.name, port.name
                    ),
                ));
            }
        }
    }
    for net in &m.nets {
        if !known_disciplines.contains(&net.discipline) {
            diags.push(Diagnostic::error(
                "VAMS-L002",
                net.span,
                format!(
                    "module '{}' net declaration uses unknown discipline '{}'",
                    m.name, net.discipline
                ),
            ));
        }
    }
    let param_names: BTreeSet<String> = m.params.iter().map(|p| p.name.clone()).collect();
    for ab in &m.analog_blocks {
        lint_analog_stmt(&ab.body, false, &param_names, cfg, diags);
    }
}

fn lint_analog_stmt(
    stmt: &AnalogStmt,
    in_event_guard: bool,
    param_names: &BTreeSet<String>,
    cfg: LintConfig,
    diags: &mut Vec<Diagnostic>,
) {
    match stmt {
        AnalogStmt::Block { stmts, .. } => {
            // Track whether a sibling `@(cross(...))` or `@(above(...))` guards this block.
            let has_guard = in_event_guard
                || stmts.iter().any(|s| {
                    matches!(
                        s,
                        AnalogStmt::Event {
                            event: AnalogEvent::Cross { .. } | AnalogEvent::Above { .. },
                            ..
                        }
                    )
                });
            for s in stmts {
                lint_analog_stmt(s, has_guard, param_names, cfg, diags);
            }
        }
        AnalogStmt::Event { event, body, .. } => {
            let guarded = in_event_guard
                || matches!(event, AnalogEvent::Cross { .. } | AnalogEvent::Above { .. });
            lint_analog_stmt(body, guarded, param_names, cfg, diags);
        }
        AnalogStmt::If {
            cond,
            then_branch,
            else_branch,
            span,
        } => {
            if !in_event_guard && expr_depends_on_continuous(cond, param_names) {
                let msg = "unguarded if/else discontinuity on continuous signal inside analog block; \
                           add an explicit @(cross(...)) or @(above(...)) event guard (threshold crossings require explicit guards)";
                let diag = if cfg.strict_discontinuity {
                    Diagnostic::error("VAMS-L001", *span, msg)
                } else {
                    Diagnostic::warning("VAMS-L001", *span, msg)
                };
                diags.push(diag);
            }
            lint_analog_stmt(then_branch, in_event_guard, param_names, cfg, diags);
            if let Some(eb) = else_branch {
                lint_analog_stmt(eb, in_event_guard, param_names, cfg, diags);
            }
        }
        AnalogStmt::Contribute { .. } | AnalogStmt::Assign { .. } | AnalogStmt::Empty(_) => {}
    }
}

fn expr_depends_on_continuous(expr: &Expr, param_names: &BTreeSet<String>) -> bool {
    match expr {
        Expr::Number(_, _) | Expr::StringLit(_, _) => false,
        Expr::Ident(name, _) => !param_names.contains(name),
        Expr::Array(values, _) => values
            .iter()
            .any(|e| expr_depends_on_continuous(e, param_names)),
        Expr::Branch(_) => true,
        Expr::Call { name, args, .. } => {
            if crate::typed::is_laplace(name)
                || matches!(name.as_str(), "V" | "I" | "ddt" | "idt" | "transition")
            {
                return true;
            }
            args.iter()
                .any(|a| expr_depends_on_continuous(a, param_names))
        }
        Expr::Unary { expr, .. } => expr_depends_on_continuous(expr, param_names),
        Expr::Binary { lhs, rhs, .. } => {
            expr_depends_on_continuous(lhs, param_names)
                || expr_depends_on_continuous(rhs, param_names)
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => {
            expr_depends_on_continuous(cond, param_names)
                || expr_depends_on_continuous(then_expr, param_names)
                || expr_depends_on_continuous(else_expr, param_names)
        }
    }
}
