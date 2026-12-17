//! Static lint & semantic validation for Verilog-AMS sources.
//!
//! Per RFC-0001 §1:
//! - NEVER auto-inject `cross()` for unguarded `if/else` discontinuities inside `analog` blocks;
//!   instead emit a diagnostic (`VAMS-L001`) so the author explicitly guards them.
//! - Reject invalid domains (`VAMS-L002`), invalid or conflicting natures (`VAMS-L003`),
//!   and missing/invalid connectmodule supplies or thresholds (`VAMS-L004`).
//! - Warn on `split` connectrules for bidirectional boundaries (`VAMS-L005`, RFC §1).

use crate::ast::*;
use crate::elab::Disciplines;
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};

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

// Only these natures have built-in tolerances in the electrical solver.
pub(crate) const ELECTRICAL_NATURES: [&str; 4] = ["Voltage", "Current", "Flux", "Charge"];

// Other conservative disciplines from disciplines.vams (name, potential, flow).
pub(crate) const NON_ELECTRICAL_DISCIPLINES: &[(&str, &str, &str)] = &[
    ("magnetic", "Magneto_Motive_Force", "Flux"),
    ("thermal", "Temperature", "Power"),
    ("kinematic", "Position", "Force"),
    ("kinematic_v", "Velocity", "Force"),
    ("rotational", "Angle", "Angular_Force"),
    ("rotational_omega", "Angular_Velocity", "Angular_Force"),
];

impl DisciplineDecl {
    pub(crate) fn resolved_domain(&self) -> Option<DomainKind> {
        self.domain.or_else(|| {
            (self.potential.is_some() || self.flow.is_some()).then_some(DomainKind::Continuous)
        })
    }
}

/// Runs all static lints and semantic checks on a parsed [`SourceFile`].
/// Check signal declarations and analog references in every module and
/// connectmodule. Bare child ports may inherit their actuals' disciplines.
/// Instance-specific connectivity is checked by elaboration.
pub fn lint_source(file: &SourceFile, cfg: LintConfig) -> Vec<Diagnostic> {
    lint_source_inner(file, cfg, "VAMS-ELAB007", None).diagnostics
}

type PortMap<'a> = BTreeMap<&'a str, &'a PortDecl>;
type ParamMap<'a> = BTreeMap<&'a str, &'a ParamDecl>;

// Share the checked declarations across all instances. The AST vectors still
// determine positional binding, parameter evaluation and emission order.
pub(crate) struct ModuleSymbols<'a> {
    pub decl: &'a ModuleDecl,
    pub ports: PortMap<'a>,
    pub params: ParamMap<'a>,
    pub branches: BranchMap<'a>,
    pub variables: crate::analog::Variables,
}

pub(crate) struct ConnectModuleSymbols<'a> {
    pub decl: &'a ConnectModuleDecl,
    pub params: ParamMap<'a>,
}

pub(crate) type Modules<'a> = BTreeMap<&'a str, ModuleSymbols<'a>>;
pub(crate) type ConnectModules<'a> = BTreeMap<&'a str, ConnectModuleSymbols<'a>>;

pub(crate) struct LintOutput<'a> {
    pub diagnostics: Vec<Diagnostic>,
    pub modules: Modules<'a>,
    pub connect_modules: ConnectModules<'a>,
}

pub(crate) fn lint_source_inner<'a>(
    file: &'a SourceFile,
    cfg: LintConfig,
    terminal_code: &'static str,
    top: Option<&str>,
) -> LintOutput<'a> {
    let mut diags = Vec::new();
    let mut known_natures = BTreeSet::from(ELECTRICAL_NATURES);
    for &(_, potential, flow) in NON_ELECTRICAL_DISCIPLINES {
        known_natures.extend([potential, flow]);
    }
    known_natures.extend(["Acceleration", "Impulse", "Angular_Acceleration"]);
    let known_disciplines = file.disciplines();

    // Check names before other lints or top selection can hide a duplicate.
    // Keep the original location even when a name occurs more than twice.
    let mut definitions = BTreeMap::new();
    let mut instantiated = BTreeSet::new();
    for item in &file.items {
        let (kind, name, span) = match item {
            TopItem::Module(m) => {
                instantiated.extend(m.all_instances().map(|i| i.module_name.as_str()));
                ("module", &m.name, m.span)
            }
            TopItem::ConnectModule(m) => ("connectmodule", &m.name, m.span),
            TopItem::Nature(n) => {
                // Discipline bindings can refer to natures declared later.
                known_natures.insert(n.name.as_str());
                ("nature", &n.name, n.name_span)
            }
            TopItem::Discipline(d) => ("discipline", &d.name, d.span),
            TopItem::ConnectRules(r) => ("connectrules", &r.name, r.span),
        };
        match definitions.entry((kind, name)) {
            Entry::Vacant(entry) => {
                entry.insert(span);
            }
            Entry::Occupied(entry) => {
                let first = entry.get();
                diags.push(Diagnostic::error(
                    "VAMS-ELAB011",
                    span,
                    format!(
                        "duplicate {kind} '{name}' (first defined at line {}, column {})",
                        first.line, first.col
                    ),
                ));
            }
        }
    }
    let mut access_functions = BTreeMap::new();
    for item in &file.items {
        match item {
            TopItem::Nature(n) => {
                lint_nature(n, &mut diags);
                if let Some(access) = &n.access {
                    let first = *access_functions.entry(access).or_insert(&n.name);
                    if first != &n.name {
                        diags.push(Diagnostic::error(
                            "VAMS-L003",
                            n.access_span.unwrap_or(n.name_span),
                            format!("conflicting natures '{first}' and '{}' use the same access function '{access}'", n.name),
                        ));
                    }
                }
            }
            TopItem::Discipline(d) => {
                lint_discipline(d, &known_natures, &mut diags);
            }
            _ => {}
        }
    }

    let mut connect_modules = ConnectModules::new();
    for item in &file.items {
        if let TopItem::ConnectModule(cm) = item {
            let symbols = lint_connectmodule(
                cm,
                &known_disciplines,
                &known_natures,
                cfg,
                terminal_code,
                &mut diags,
            );
            connect_modules.entry(&cm.name).or_insert(symbols);
        }
    }

    let mut modules = Modules::new();
    for item in &file.items {
        match item {
            TopItem::ConnectRules(cr) => {
                lint_connectrules(cr, &known_disciplines, &connect_modules, &mut diags);
            }
            TopItem::Module(m) => {
                // A bare child formal can inherit its declaration from an
                // actual. A root module has no parent to supply one.
                let child = instantiated.contains(m.name.as_str()) && top != Some(&m.name);
                let symbols = lint_module(
                    m,
                    child,
                    &known_disciplines,
                    &known_natures,
                    cfg,
                    terminal_code,
                    &mut diags,
                );
                modules.entry(&m.name).or_insert(symbols);
            }
            _ => {}
        }
    }

    LintOutput {
        diagnostics: diags,
        modules,
        connect_modules,
    }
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
    known_natures: &BTreeSet<&str>,
    diags: &mut Vec<Diagnostic>,
) {
    if let Some(raw) = &d.domain_raw {
        diags.push(Diagnostic::error(
            "VAMS-L002",
            d.domain_span.unwrap_or(d.span),
            format!(
                "discipline '{}' has invalid domain '{}' (expected 'continuous' or 'discrete')",
                d.name, raw
            ),
        ));
    } else if let Some(domain) = d.resolved_domain() {
        if let Some(expected) = Disciplines::builtin_domain(&d.name).filter(|&d| d != domain) {
            diags.push(Diagnostic::error(
                "VAMS-L002",
                d.domain_span
                    .or(d.potential_span)
                    .or(d.flow_span)
                    .unwrap_or(d.span),
                format!(
                    "discipline '{}' conflicts with its built-in domain: \
                     expected '{expected}', actual '{domain}'",
                    d.name
                ),
            ));
        } else if domain == DomainKind::Continuous && d.potential.is_none() && d.flow.is_none() {
            diags.push(Diagnostic::error(
                "VAMS-L002",
                d.domain_span.unwrap_or(d.span),
                format!(
                    "continuous discipline '{}' requires a potential or flow nature",
                    d.name
                ),
            ));
        } else if domain == DomainKind::Discrete && (d.potential.is_some() || d.flow.is_some()) {
            diags.push(Diagnostic::error(
                "VAMS-L002",
                d.potential_span
                    .into_iter()
                    .chain(d.flow_span)
                    .min_by_key(|s| s.start)
                    .unwrap_or(d.span),
                format!(
                    "discrete discipline '{}' cannot bind continuous natures",
                    d.name
                ),
            ));
        }
    } else {
        diags.push(Diagnostic::error(
            "VAMS-L002",
            d.span,
            format!(
                "cannot resolve domain of discipline '{}' without a domain, potential or flow binding",
                d.name
            ),
        ));
    }
    for (role, binding, span) in [
        ("potential", &d.potential, d.potential_span),
        ("flow", &d.flow, d.flow_span),
    ] {
        let Some(nature) = binding else { continue };
        if !known_natures.contains(nature.as_str()) {
            diags.push(Diagnostic::error(
                "VAMS-L003",
                span.unwrap_or(d.span),
                format!(
                    "discipline '{}' references unknown {role} nature '{nature}'",
                    d.name
                ),
            ));
        }
    }
    if let (Some(p), Some(f)) = (&d.potential, &d.flow) {
        if p == f && known_natures.contains(p.as_str()) {
            let later = d
                .potential_span
                .into_iter()
                .chain(d.flow_span)
                .max_by_key(|s| s.start);
            diags.push(Diagnostic::error(
                "VAMS-L003",
                later.unwrap_or(d.span),
                format!("discipline '{}' has conflicting nature bindings ('{p}' is both potential and flow)", d.name),
            ));
        }
    }
}

#[derive(Clone, Copy)]
enum Terminal<'a> {
    Declared(&'a str, Span),
    Untyped,
    // Keep the name in scope, but do not infer an accessor, bridge supply
    // or discontinuity from a malformed declaration.
    Invalid,
}

type Terminals<'a> = BTreeMap<&'a str, Terminal<'a>>;

fn lint_signals<'a>(
    owner: &str,
    ports: &'a [PortDecl],
    nets: &'a [NetDecl],
    child: bool,
    known: &Disciplines<'_>,
    diags: &mut Vec<Diagnostic>,
) -> Terminals<'a> {
    let mut terminals = Terminals::new();
    let mut reported = BTreeSet::new();
    for port in ports {
        let binding = match port.discipline.as_deref() {
            None if child || port.dir.is_some() => Terminal::Untyped,
            None => {
                diags.push(Diagnostic::error(
                    "VAMS-ELAB007",
                    port.span,
                    format!(
                        "{owner} header port '{}' has no matching direction or net declaration",
                        port.name
                    ),
                ));
                Terminal::Invalid
            }
            Some(d) if known.contains(d) => Terminal::Declared(d, port.discipline_location()),
            Some(d) => {
                // Grouped ports and the completing net share one type token.
                let span = port.discipline_location();
                if reported.insert(span.start) {
                    diags.push(Diagnostic::error(
                        "VAMS-L002",
                        span,
                        format!("{owner} port '{}' uses unknown discipline '{d}'", port.name),
                    ));
                }
                Terminal::Invalid
            }
        };
        terminals.insert(port.name.as_str(), binding);
    }

    // One net declaration may complete a port, and one ground declaration
    // may bind an electrical net. Neither counts as a repeated net name.
    let mut first_names = BTreeMap::new();
    for net in nets {
        let disc = net.discipline.as_str();
        let valid = known.contains(disc);
        if !valid && reported.insert(net.span.start) {
            diags.push(Diagnostic::error(
                "VAMS-L002",
                net.span,
                format!("{owner} net declaration uses unknown discipline '{disc}'"),
            ));
        }
        for (name, &span) in net.names.iter().zip(&net.name_spans) {
            let binding = terminals
                .entry(name)
                .or_insert(Terminal::Declared(disc, net.span));
            if !valid {
                *binding = Terminal::Invalid;
                continue;
            }
            let Terminal::Declared(first, first_span) = *binding else {
                continue;
            };
            if !(known.same_discipline(first, disc) || net.ground && known.is_electrical(first)) {
                diags.push(Diagnostic::error(
                    "VAMS-L002",
                    net.span,
                    format!(
                        "{owner} signal '{name}' has conflicting disciplines '{first}' and '{disc}' \
                         (expected at {first_span}, actual at {})", net.span
                    ),
                ));
                *binding = Terminal::Invalid;
                continue;
            }
            match first_names.entry((name, net.ground)) {
                Entry::Vacant(entry) => {
                    entry.insert(span);
                }
                Entry::Occupied(entry) => {
                    let first = entry.get();
                    diags.push(Diagnostic::error(
                        "VAMS-ELAB011",
                        span,
                        format!(
                            "{owner} has a duplicate net declaration '{name}' (first declared at line {}, column {})",
                            first.line, first.col
                        ),
                    ));
                }
            }
        }
    }
    terminals
}

fn lint_connectmodule<'a>(
    cm: &'a ConnectModuleDecl,
    known_disciplines: &Disciplines<'_>,
    known_natures: &BTreeSet<&str>,
    cfg: LintConfig,
    terminal_code: &'static str,
    diags: &mut Vec<Diagnostic>,
) -> ConnectModuleSymbols<'a> {
    let symbols = ConnectModuleSymbols {
        decl: cm,
        params: check_parameters(&cm.params, diags),
    };
    let terminals = lint_signals(
        &format!("connectmodule '{}'", cm.name),
        &cm.ports,
        &cm.nets,
        false,
        known_disciplines,
        diags,
    );
    match crate::connect::parameters(Some(&symbols), &[]) {
        Ok(values) => {
            lint_connectmodule_parameters(cm, &values, &terminals, known_disciplines, diags)
        }
        Err(error) => diags.push(error),
    }
    let mut scope = AnalogScope::new(
        terminals,
        &symbols.params,
        crate::analog::variables(&cm.nets, &cm.ports),
        known_disciplines,
        known_natures,
        terminal_code,
    );
    let ports = index_ports(&cm.ports);
    scope.check_declarations(&cm.branches, &ports, &cm.nets, diags);
    scope.connect_ports = Some(ports);
    for assignment in &cm.assignments {
        scope.check_drive(&assignment.lhs, assignment.lhs_span, diags);
        scope.check_operand(&assignment.rhs, Some("continuous assignment"), diags);
    }
    scope.check_blocks(&cm.analog_blocks, cfg, diags);
    symbols
}

fn lint_connectmodule_parameters(
    cm: &ConnectModuleDecl,
    param_map: &BTreeMap<String, f64>,
    terminals: &Terminals<'_>,
    disciplines: &Disciplines<'_>,
    diags: &mut Vec<Diagnostic>,
) {
    // Passive Norton and real-valued bridges need no logic supply.
    let mut ports = cm
        .ports
        .iter()
        .filter_map(|p| match terminals.get(p.name.as_str()) {
            Some(Terminal::Declared(d, _)) => Some(*d),
            _ => None,
        });
    let has_logic = ports.clone().any(|d| disciplines.is_logic(d));
    let has_electrical = ports.any(|d| disciplines.is_electrical(d));
    let vsup = param_map
        .get("vsup")
        .or_else(|| param_map.get("vdd"))
        .copied();
    let vss = param_map.get("vss").copied().unwrap_or(0.0);
    match vsup {
        None if has_logic
            && has_electrical
            && cm.analog_blocks.is_empty()
            && cm.assignments.is_empty() =>
        {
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
    known_disciplines: &Disciplines<'_>,
    connect_modules: &ConnectModules<'_>,
    diags: &mut Vec<Diagnostic>,
) {
    for rule in &cr.rules {
        match rule {
            ConnectRule::Connect {
                module_name,
                mode,
                from_discipline,
                from_span,
                to_discipline,
                to_span,
                span,
                params,
            } => {
                let cm = connect_modules.get(module_name.as_str());
                let mut seen = BTreeSet::new();
                for (name, expr) in params {
                    let reason = if !seen.insert(name) {
                        "duplicate parameter override"
                    } else if let Some(cm) = cm {
                        match cm.params.get(name.as_str()) {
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
                let mismatch = |span, reason: String| {
                    let expected = match cm {
                        Some(cm) if !cm.decl.ports.is_empty() => cm.decl.port_signature(),
                        _ => "declared or built-in disciplines".into(),
                    };
                    Diagnostic::error(
                        "VAMS-L002",
                        span,
                        format!(
                            "{reason} for connectmodule '{module_name}': expected {expected}, \
                             actual rule '{from_discipline}' -> '{to_discipline}'. {}",
                            cr.candidate_rules()
                        ),
                    )
                };
                let mut valid = true;
                for (side, discipline, location) in [
                    ("source", from_discipline, from_span),
                    ("destination", to_discipline, to_span),
                ] {
                    if !known_disciplines.contains(discipline) {
                        valid = false;
                        diags.push(mismatch(
                            *location,
                            format!("unknown discipline '{discipline}' on the {side}"),
                        ));
                    }
                }
                if !valid {
                    continue;
                }
                if let Some(cm) = cm {
                    if let Some((span, side)) = cm.decl.rule_mismatch(
                        known_disciplines,
                        (from_discipline, *from_span),
                        (to_discipline, *to_span),
                    ) {
                        diags.push(mismatch(span, format!("{side} discipline mismatch")));
                        continue;
                    }
                }
                if *mode == ConnectMode::Split {
                    let is_bidir = cm.map_or_else(
                        || module_name.to_ascii_lowercase().contains("bidir"),
                        |cm| {
                            cm.decl
                                .bidirectional_by(from_discipline, to_discipline, |a, b| {
                                    known_disciplines.compatible(a, b)
                                })
                        },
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
            ConnectRule::Resolve {
                discipline,
                discipline_span,
                ..
            } => {
                if !known_disciplines.contains(discipline) {
                    diags.push(Diagnostic::error(
                        "VAMS-L002",
                        *discipline_span,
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

fn index_ports(ports: &[PortDecl]) -> PortMap<'_> {
    let mut names = PortMap::new();
    for port in ports {
        names.entry(&port.name).or_insert(port);
    }
    names
}

fn check_parameters<'a>(params: &'a [ParamDecl], diags: &mut Vec<Diagnostic>) -> ParamMap<'a> {
    let mut names = ParamMap::new();
    for p in params {
        if let Entry::Vacant(entry) = names.entry(&p.name) {
            entry.insert(p);
        } else {
            diags.push(Diagnostic::error(
                "VAMS-ELAB007",
                p.span,
                format!("duplicate parameter declaration '{}'", p.name),
            ));
        }
    }
    names
}

fn lint_module<'a>(
    m: &'a ModuleDecl,
    child: bool,
    known_disciplines: &Disciplines<'_>,
    known_natures: &BTreeSet<&str>,
    cfg: LintConfig,
    terminal_code: &'static str,
    diags: &mut Vec<Diagnostic>,
) -> ModuleSymbols<'a> {
    let params = check_parameters(&m.params, diags);
    let ports = index_ports(&m.ports);
    check_instances(&m.instances, diags);
    let terminals = lint_signals(
        &format!("module '{}'", m.name),
        &m.ports,
        &m.nets,
        child,
        known_disciplines,
        diags,
    );
    let mut scope = AnalogScope::new(
        terminals,
        &params,
        crate::analog::variables(&m.nets, &m.ports),
        known_disciplines,
        known_natures,
        terminal_code,
    );
    scope.check_declarations(&m.branches, &ports, &m.nets, diags);
    let mut labels = BTreeMap::new();
    for block in &m.generate_loops {
        match labels.entry(&block.label) {
            Entry::Vacant(entry) => {
                entry.insert(block.label_span);
            }
            Entry::Occupied(entry) => {
                let first = entry.get();
                diags.push(Diagnostic::error(
                    "VAMS-ELAB017",
                    block.label_span,
                    format!("duplicate generate block label '{}' in module '{}' (first declared at {}:{})",
                        block.label, m.name, first.line, first.col),
                ));
            }
        }
        check_instances(&block.instances, diags);
        scope.genvar = Some(&block.genvar);
        scope.check_blocks(&block.analog_blocks, cfg, diags);
        scope.genvar = None;
    }
    scope.check_blocks(&m.analog_blocks, cfg, diags);
    ModuleSymbols {
        decl: m,
        ports,
        branches: scope.branches,
        variables: scope.variables,
        params,
    }
}

fn check_instances(declarations: &[InstanceDecl], diags: &mut Vec<Diagnostic>) {
    let mut instances = BTreeSet::new();
    for inst in declarations {
        if !instances.insert(&inst.instance_name) {
            diags.push(Diagnostic::error(
                "VAMS-ELAB007",
                inst.span,
                format!("duplicate instance name '{}'", inst.instance_name),
            ));
        }
    }
}

struct AnalogScope<'a, 'ctx> {
    terminals: Terminals<'a>,
    connect_ports: Option<PortMap<'a>>,
    natures: &'ctx BTreeSet<&'ctx str>,
    branches: BranchMap<'a>,
    params: &'ctx ParamMap<'a>,
    genvar: Option<&'a str>,
    variables: crate::analog::Variables,
    indices: BTreeSet<String>,
    dependencies: BTreeMap<String, Dependency>,
    control: Dependency,
    in_event: bool,
    disciplines: &'ctx Disciplines<'ctx>,
    terminal_code: &'static str,
}

impl<'a, 'ctx> AnalogScope<'a, 'ctx> {
    fn new(
        terminals: Terminals<'a>,
        params: &'ctx ParamMap<'a>,
        variables: crate::analog::Variables,
        disciplines: &'ctx Disciplines<'ctx>,
        natures: &'ctx BTreeSet<&'ctx str>,
        terminal_code: &'static str,
    ) -> Self {
        Self {
            terminals,
            connect_ports: None,
            branches: BranchMap::new(),
            params,
            genvar: None,
            variables,
            indices: BTreeSet::new(),
            dependencies: BTreeMap::new(),
            control: Dependency::Constant,
            in_event: false,
            disciplines,
            natures,
            terminal_code,
        }
    }

    fn check_declarations(
        &mut self,
        declarations: &'a [BranchDecl],
        ports: &PortMap<'_>,
        nets: &[NetDecl],
        diags: &mut Vec<Diagnostic>,
    ) {
        for net in nets {
            for (name, span) in net.names.iter().zip(&net.name_spans) {
                if self.variables.contains_key(name)
                    && (self.params.contains_key(name.as_str()) || net.bit_range.is_some())
                {
                    diags.push(Diagnostic::error(
                        "VAMS-ELAB005",
                        *span,
                        format!(
                            "analog variable '{name}' must be scalar and distinct from parameters"
                        ),
                    ));
                }
            }
        }
        if declarations.is_empty() {
            return;
        }
        let mut grounds = BTreeSet::from(["0"]);
        for net in nets.iter().filter(|net| net.ground) {
            grounds.extend(net.names.iter().map(String::as_str));
        }
        let ground = |name: &str| {
            // A child formal, even one declared ground, follows its actual.
            (grounds.contains(name) || name.eq_ignore_ascii_case("gnd"))
                && !ports.contains_key(name)
        };
        for decl in declarations {
            let p = decl.p.as_str();
            let n = decl.n.as_deref().unwrap_or("0");
            let n_span = decl.spans.n.unwrap_or(decl.spans.p);
            self.check_terminal(p, decl.spans.p, diags);
            if decl.n.is_some() {
                self.check_terminal(n, n_span, diags);
            }
            if p == n || (ground(p) && ground(n)) {
                diags.push(Diagnostic::error(
                    "VAMS-ELAB008",
                    n_span,
                    format!("self-loop branch has identical endpoints ('{p}', '{n}')"),
                ));
            } else if let (
                Some(Terminal::Declared(a, a_span)),
                Some(Terminal::Declared(b, b_span)),
            ) = (self.terminals.get(p), self.terminals.get(n))
            {
                if !ground(p) && !ground(n) {
                    if let Err(d) =
                        self.disciplines
                            .check_branch_pair((p, a, *a_span), (n, b, *b_span), n_span)
                    {
                        diags.push(d);
                    }
                }
            }

            for (name, binding @ (_, span)) in decl.bindings() {
                if self.terminals.contains_key(name) {
                    diags.push(Diagnostic::error(
                        "VAMS-ELAB011",
                        span,
                        format!("branch name '{name}' conflicts with a terminal"),
                    ));
                }
                match self.branches.entry(name) {
                    Entry::Vacant(entry) => {
                        entry.insert(binding);
                    }
                    Entry::Occupied(entry) => {
                        let (_, first) = entry.get();
                        diags.push(Diagnostic::error(
                            "VAMS-ELAB011",
                            span,
                            format!(
                                "duplicate branch name '{name}' (first declared at line {}, column {})",
                                first.line, first.col
                            ),
                        ));
                    }
                }
            }
        }
    }

    fn merge_dependencies(&mut self, other: BTreeMap<String, Dependency>) {
        for (name, dep) in other {
            self.dependencies
                .entry(name)
                .and_modify(|v| *v = (*v).max(dep))
                .or_insert(dep);
        }
    }

    fn check_blocks(
        &mut self,
        blocks: &[AnalogBlock],
        cfg: LintConfig,
        diags: &mut Vec<Diagnostic>,
    ) {
        for block in blocks {
            self.dependencies.clear();
            // The standalone lint can already prove reads in ordinary blocks.
            // Parameter-dependent loops are checked with their instance bindings.
            if !self.variables.is_empty() && !matches!(block.body, AnalogStmt::Assign { .. }) {
                let mut budget = crate::elab::MAX_GENERATED_ITEMS;
                if let Err(d) = crate::analog::prepare(
                    &mut block.body.clone(),
                    &self.variables,
                    None,
                    &mut budget,
                    None,
                ) {
                    if d.code == "VAMS-L006" {
                        diags.push(d);
                    }
                }
            }
            lint_analog_stmt(&block.body, false, self, cfg, diags);
        }
    }
}

fn lint_analog_stmt(
    stmt: &AnalogStmt,
    in_event_guard: bool,
    scope: &mut AnalogScope<'_, '_>,
    cfg: LintConfig,
    diags: &mut Vec<Diagnostic>,
) {
    match stmt {
        AnalogStmt::For(header) => {
            let index = &header.index;
            if !header.local && scope.variables.get(index) != Some(&NumericKind::Integer) {
                diags.push(Diagnostic::error(
                    "VAMS-ELAB005",
                    header.index_span,
                    format!("analog for index '{index}' must be a declared integer or genvar"),
                ));
            }
            for expr in [&header.start, &header.limit, &header.step] {
                scope.check_operand(expr, Some("analog for"), diags);
            }
            if !scope.indices.insert(index.clone()) {
                diags.push(Diagnostic::error(
                    "VAMS-ELAB005",
                    header.index_span,
                    format!("nested analog for reuses active index '{index}'"),
                ));
                return;
            }
            let before = scope.dependencies.clone();
            lint_analog_stmt(&header.body, in_event_guard, scope, cfg, diags);
            // A zero-trip loop leaves the incoming dependency intact.
            scope.merge_dependencies(before);
            scope.indices.remove(index);
            if !header.local {
                scope
                    .dependencies
                    .insert(index.clone(), Dependency::Constant);
            }
        }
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
                lint_analog_stmt(s, has_guard, scope, cfg, diags);
            }
        }
        AnalogStmt::Event { event, body, .. } => {
            let mut check = |role, arg: Option<&Expr>| {
                if let Some(expr) = arg {
                    scope.check_operand(expr, Some(role), diags);
                }
            };
            match event {
                AnalogEvent::Cross {
                    expr,
                    dir,
                    time_tol,
                    expr_tol,
                    ..
                } => {
                    check("cross expression", Some(expr));
                    check("cross direction", dir.as_deref());
                    check("cross time_tol", time_tol.as_ref());
                    check("cross expr_tol", expr_tol.as_ref());
                }
                AnalogEvent::Above {
                    expr,
                    time_tol,
                    expr_tol,
                    ..
                } => {
                    check("above expression", Some(expr));
                    check("above time_tol", time_tol.as_ref());
                    check("above expr_tol", expr_tol.as_ref());
                }
                AnalogEvent::Timer { start, period, .. } => {
                    check("timer start", Some(start));
                    check("timer period", period.as_ref());
                }
                AnalogEvent::InitialStep(_) | AnalogEvent::FinalStep(_) => {}
            }
            let guarded = in_event_guard
                || matches!(event, AnalogEvent::Cross { .. } | AnalogEvent::Above { .. });
            let in_event = std::mem::replace(&mut scope.in_event, true);
            let before = scope.dependencies.clone();
            lint_analog_stmt(body, guarded, scope, cfg, diags);
            scope.in_event = in_event;
            scope.merge_dependencies(before);
        }
        AnalogStmt::If {
            cond,
            then_branch,
            else_branch,
            span,
        } => {
            let test = scope.check_operand(cond, Some("analog condition"), diags);
            if test == Dependency::Continuous && !in_event_guard {
                let msg = "unguarded if/else discontinuity on continuous signal inside analog block; \
                           add an explicit @(cross(...)) or @(above(...)) event guard (threshold crossings require explicit guards)";
                let diag = if cfg.strict_discontinuity {
                    Diagnostic::error("VAMS-L001", *span, msg)
                } else {
                    Diagnostic::warning("VAMS-L001", *span, msg)
                };
                diags.push(diag);
            }
            let parent = scope.control;
            scope.control = parent.max(test);
            let incoming = scope.dependencies.clone();
            lint_analog_stmt(then_branch, in_event_guard, scope, cfg, diags);
            let yes = std::mem::replace(&mut scope.dependencies, incoming);
            if let Some(eb) = else_branch {
                lint_analog_stmt(eb, in_event_guard, scope, cfg, diags);
            }
            scope.merge_dependencies(yes);
            scope.control = parent;
        }
        AnalogStmt::Contribute { lhs, rhs, .. } => {
            scope.check_branch(lhs, diags);
            scope.check_operand(rhs, Some("branch contribution"), diags);
        }
        AnalogStmt::Assign { lhs, rhs, span } => {
            let dep = scope.check_operand(rhs, Some("analog assignment"), diags);
            if dep == Dependency::Invalid {
                return;
            }
            if scope.indices.contains(lhs) {
                diags.push(Diagnostic::error(
                    "VAMS-ELAB005",
                    *span,
                    format!("cannot assign to active analog for index '{lhs}'"),
                ));
            } else if !scope.variables.contains_key(lhs) {
                // Event arguments must be resolved before checking their body.
                if scope.connect_ports.is_some() {
                    scope.check_drive(lhs, *span, diags);
                } else if !scope.in_event {
                    diags.push(Diagnostic::error("VAMS-ELAB005", *span, format!(
                        "invalid analog assignment to '{lhs}': expected a declared real or integer variable")));
                }
            } else {
                scope
                    .dependencies
                    .insert(lhs.clone(), dep.max(scope.control));
            }
        }
        AnalogStmt::SystemTask(rhs) => {
            scope.check_expr(rhs, diags);
        }
        AnalogStmt::Empty(_) => {}
    }
}

// Combining operands with max visits every operand and lets a name error
// suppress the discontinuity lint for the entire condition.
#[derive(Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
enum Dependency {
    Constant,
    Discrete,
    Continuous,
    Invalid,
}

impl AnalogScope<'_, '_> {
    fn discrete_signal(&self, discipline: &str) -> bool {
        self.disciplines.is_logic(discipline)
            || crate::connect::canonical_discipline(discipline) == "wreal"
    }

    fn check_drive(&self, name: &str, span: Span, diags: &mut Vec<Diagnostic>) {
        let writable = self
            .connect_ports
            .as_ref()
            .and_then(|ports| ports.get(name))
            .is_some_and(|port| port.endpoint_dir() != Some(PortDir::Input));
        match self.terminals.get(name) {
            Some(Terminal::Invalid) => return,
            Some(Terminal::Declared(d, _)) if writable && self.discrete_signal(d) => return,
            _ => {}
        }
        diags.push(Diagnostic::error(
            "VAMS-L002",
            span,
            format!("invalid connectmodule drive '{name}': expected a logic or wreal output or inout port"),
        ));
    }

    fn is_terminal(&self, name: &str) -> bool {
        name == "0" || name.eq_ignore_ascii_case("gnd") || self.terminals.contains_key(name)
    }

    fn check_terminal(&self, name: &str, span: Span, diags: &mut Vec<Diagnostic>) {
        if !self.is_terminal(name) {
            diags.push(Diagnostic::error(
                self.terminal_code,
                span,
                format!("undeclared branch terminal '{name}'"),
            ));
        }
    }

    fn check_branch(&self, branch: &BranchAccess, diags: &mut Vec<Diagnostic>) -> Dependency {
        let declared = branch.binding(&self.branches).map(|(decl, _)| decl);
        let (p, n) = if let Some(decl) = declared {
            // Declaration endpoints are checked once, even if never accessed.
            (&decl.p, &decl.n)
        } else {
            if let Some(n) = &branch.n {
                self.check_terminal(&branch.p, branch.spans.p, diags);
                self.check_terminal(n, branch.spans.n.unwrap_or(branch.span), diags);
            } else if !self.is_terminal(&branch.p) {
                diags.push(Diagnostic::error(
                    self.terminal_code,
                    branch.spans.access,
                    format!(
                        "undeclared branch terminal '{}' (no branch with that name in this scope)",
                        branch.p
                    ),
                ));
                return Dependency::Invalid;
            }
            (&branch.p, &branch.n)
        };
        for name in std::iter::once(p).chain(n) {
            let disc = match self.terminals.get(name.as_str()) {
                Some(Terminal::Declared(disc, span)) => (*disc, *span),
                Some(Terminal::Untyped) => continue,
                None if self.is_terminal(name) => continue, // implicit ground
                _ => return Dependency::Invalid,
            };
            if let Err(error) = self
                .disciplines
                .check_accessor(branch, declared, name, disc, false)
            {
                diags.push(error);
                return Dependency::Invalid;
            }
        }
        Dependency::Continuous
    }

    fn check_expr(&self, expr: &Expr, diags: &mut Vec<Diagnostic>) -> Dependency {
        self.check_operand(expr, None, diags)
    }

    fn check_operand(
        &self,
        expr: &Expr,
        numeric_for: Option<&str>,
        diags: &mut Vec<Diagnostic>,
    ) -> Dependency {
        use Dependency::*;
        match expr {
            Expr::Number(_, _) => Constant,
            Expr::StringLit(_, span) => {
                let Some(operator) = numeric_for else {
                    return Constant;
                };
                diags.push(Diagnostic::error(
                    self.terminal_code,
                    *span,
                    format!("{operator} expects a real scalar argument, got string"),
                ));
                Invalid
            }
            Expr::Ident(name, span) => {
                if self.indices.contains(name)
                    || self.genvar == Some(name.as_str())
                    || self.params.contains_key(name.as_str())
                {
                    return Constant;
                }
                if let Some(&dep) = self.dependencies.get(name) {
                    return dep;
                }
                match self.terminals.get(name.as_str()) {
                    Some(Terminal::Invalid) => Invalid,
                    Some(Terminal::Declared(d, _))
                        if self.connect_ports.is_some() && self.discrete_signal(d) =>
                    {
                        Discrete
                    }
                    Some(_) => Continuous,
                    None if name.starts_with('$') || name.eq_ignore_ascii_case("gnd") => Continuous,
                    None => {
                        diags.push(Diagnostic::error(
                            self.terminal_code,
                            *span,
                            format!("undeclared identifier '{name}' in analog expression (unresolved parameter or constant)"),
                        ));
                        Invalid
                    }
                }
            }
            Expr::Branch(branch) => self.check_branch(branch, diags),
            Expr::Call { name, args, span } => {
                if let Err(d) =
                    crate::typed::check_analog_call(name, args, *span, self.terminal_code)
                {
                    diags.push(d);
                    return Invalid;
                }
                let laplace = crate::typed::is_laplace(name);
                let stateful = crate::typed::is_stateful(name);
                let mut dependency = if stateful || matches!(name.as_str(), "V" | "I") {
                    Continuous
                } else {
                    Constant
                };
                // Math preserves the enclosing scalar requirement. Other
                // calls may take strings of their own (e.g. noise labels).
                let numeric_for = if stateful {
                    Some(name.as_str())
                } else if crate::typed::is_unary_math(name) || name == "pow" {
                    numeric_for
                } else {
                    None
                };
                // Only a direct tolerance argument may name a nature.
                let tolerance = matches!((name.as_str(), args.len()), ("ddt", 2) | ("idt", 4))
                    || (laplace && args.len() == 4);
                for (index, arg) in args.iter().enumerate() {
                    if tolerance
                        && index + 1 == args.len()
                        && matches!(arg, Expr::Ident(id, _) if self.natures.contains(id.as_str()))
                    {
                        continue;
                    }
                    dependency = dependency.max(self.check_operand(arg, numeric_for, diags));
                }
                dependency
            }
            Expr::Array(args, _) => args
                .iter()
                .map(|arg| self.check_operand(arg, numeric_for, diags))
                .max()
                .unwrap_or(Constant),
            Expr::Unary { expr, .. } => self.check_operand(expr, numeric_for, diags),
            Expr::Binary { lhs, rhs, .. } => self
                .check_operand(lhs, numeric_for, diags)
                .max(self.check_operand(rhs, numeric_for, diags)),
            Expr::Ternary {
                cond,
                then_expr,
                else_expr,
                span,
            } => {
                if numeric_for.is_some() {
                    if let Err(msg) = crate::typed::constant::check_ternary(then_expr, else_expr) {
                        diags.push(Diagnostic::error(self.terminal_code, *span, msg));
                        return Invalid;
                    }
                }
                self.check_operand(cond, numeric_for, diags)
                    .max(self.check_operand(then_expr, numeric_for, diags))
                    .max(self.check_operand(else_expr, numeric_for, diags))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        compile_typed_vams, compile_typed_vams_for_circuit, compile_vams, lint_source, parse_vams,
        Diagnostic, Severity, Span,
    };

    fn assert_error(src: &str, error: &Diagnostic, code: &str, token: &str, reason: &str) {
        let start = src.rfind(token).unwrap();
        let prefix = &src[..start];
        let line = prefix.matches('\n').count() + 1;
        let col = prefix.rsplit('\n').next().unwrap().len() + 1;
        assert_eq!(error.severity, Severity::Error);
        assert_eq!(error.code, code, "{error}");
        assert_eq!(
            error.span,
            Span::new(line, col, start, start + token.len()),
            "{error}"
        );
        assert!(error.message.contains(reason), "{error}");
    }

    #[test]
    fn thermal_declarations_use_builtin_natures() {
        let src = "discipline thermal; potential Temperature; flow Power; enddiscipline
            discipline sensor; potential Temperature; enddiscipline
            discipline heater; flow Power; enddiscipline
            module m(inout thermal junction, input sensor ambient);
                heater source;
            endmodule";
        let file = parse_vams(src).unwrap();
        let errors = lint_source(&file, Default::default());
        assert!(errors.is_empty(), "{errors:?}");
        let disciplines = file.disciplines();
        for name in ["thermal", "sensor", "heater"] {
            assert!(!disciplines.is_electrical(name), "{name}");
        }
        compile_vams(src, &Default::default()).unwrap();
        compile_typed_vams(src, &Default::default()).unwrap();
    }

    #[test]
    fn standard_include_resolves_physical_disciplines_and_natures() {
        let src = r#"`include "disciplines.vams"
            discipline core; potential Magneto_Motive_Force; flow Flux; enddiscipline
            discipline slide; potential Position; flow Force; enddiscipline
            discipline shaft; potential Angle; flow Angular_Force; enddiscipline
            module m(inout electrical p, inout thermal t, inout magnetic b);
                kinematic x;
                rotational theta;
            endmodule"#;
        let file = parse_vams(src).unwrap();
        let errors = lint_source(&file, Default::default());
        assert!(errors.is_empty(), "{errors:?}");
        let disciplines = file.disciplines();
        assert!(disciplines.is_electrical("electrical"));
        for name in ["thermal", "magnetic", "kinematic", "rotational"] {
            assert!(!disciplines.is_electrical(name), "{name}");
        }
    }

    #[test]
    fn empty_and_incompatible_disciplines_report_the_declaration_or_domain() {
        for (decl, token, reason) in [
            (
                "discipline empty; enddiscipline",
                "discipline empty",
                "resolve domain",
            ),
            (
                "discipline thermal enddiscipline",
                "discipline thermal",
                "resolve domain",
            ),
            (
                "discipline pad; domain continuous; enddiscipline",
                "continuous",
                "potential or flow",
            ),
            (
                "discipline thermal; domain discrete; enddiscipline",
                "discrete",
                "built-in domain",
            ),
        ] {
            let src = format!("\n  {decl}\nmodule top; endmodule");
            let file = parse_vams(&src).unwrap();
            for errors in [
                lint_source(&file, Default::default()),
                compile_vams(&src, &Default::default()).unwrap_err(),
                compile_typed_vams(&src, &Default::default()).unwrap_err(),
            ] {
                assert_eq!(errors.len(), 1, "{errors:?}");
                assert_error(&src, &errors[0], "VAMS-L002", token, reason);
            }
        }
    }

    #[test]
    fn unknown_disciplines_point_to_each_written_type_once() {
        let src = "connectmodule bridge(input /* type */ bad_cm a, b); endconnectmodule
            module m(input bad_header [2:0] a, b, output c, d);
                bad_net c, d;
            endmodule
            module body(x,y); inout
                bad_body x,y; endmodule
            connectrules r;
                connect bridge (bad_from, /* to */ bad_to);
                resolve bad_resolve;
            endconnectrules";
        let errors = lint_source(&parse_vams(src).unwrap(), Default::default());
        assert_eq!(errors.len(), 7, "{errors:?}");
        for (d, token) in errors.iter().zip([
            "bad_cm",
            "bad_header",
            "bad_net",
            "bad_body",
            "bad_from",
            "bad_to",
            "bad_resolve",
        ]) {
            assert_error(src, d, "VAMS-L002", token, "unknown discipline");
            assert!(d.message.contains(token));
        }
    }

    #[test]
    fn nature_errors_identify_the_reference_or_later_conflict() {
        for (decl, token, code, reason) in [
            (
                "discipline pad; potential Missing; enddiscipline",
                "Missing",
                "VAMS-L003",
                "unknown potential nature",
            ),
            (
                "discipline pad; flow Missing; enddiscipline",
                "Missing",
                "VAMS-L003",
                "unknown flow nature",
            ),
            (
                "discipline thermal; potential Temperature; flow Powr; enddiscipline",
                "Powr",
                "VAMS-L003",
                "unknown flow nature",
            ),
            (
                "discipline pad; potential Voltage;\n flow Voltage; enddiscipline",
                "Voltage",
                "VAMS-L003",
                "both potential and flow",
            ),
            (
                "discipline pad; flow Level;\n potential Level; enddiscipline",
                "Level",
                "VAMS-L003",
                "both potential and flow",
            ),
            (
                "discipline pad; potential Voltage; potential Flux; enddiscipline",
                "Flux",
                "VAMS-L002",
                "Voltage",
            ),
            (
                "discipline pad; flow Current; flow Charge; enddiscipline",
                "Charge",
                "VAMS-L002",
                "Current",
            ),
            (
                "nature A; access=Read; endnature\nnature B; access=Read; endnature",
                "Read",
                "VAMS-L003",
                "conflicting natures 'A' and 'B'",
            ),
            (
                "nature A; abstol=1p;\n abstol=2p; endnature",
                "abstol",
                "VAMS-L003",
                "duplicate abstol",
            ),
            (
                "nature A; access=X; endnature\n nature A; access=Y; endnature",
                "A",
                "VAMS-ELAB011",
                "first defined at line 2, column 8",
            ),
        ] {
            let src = format!("nature Level; endnature\n{decl}\nmodule top; endmodule");
            for errors in [
                compile_vams(&src, &Default::default()).unwrap_err(),
                compile_typed_vams(&src, &Default::default()).unwrap_err(),
            ] {
                assert_eq!(errors.len(), 1, "{errors:?}");
                assert_error(&src, &errors[0], code, token, reason);
            }
        }
    }

    fn assert_lint_error(src: &str, code: &str, token: &str, reason: &str) {
        let opts = Default::default();
        for errors in [
            lint_source(&parse_vams(src).unwrap(), Default::default()),
            compile_vams(src, &opts).unwrap_err(),
            compile_typed_vams(src, &opts).unwrap_err(),
        ] {
            assert_eq!(errors.len(), 1, "{errors:?}");
            assert_error(src, &errors[0], code, token, reason);
        }
    }

    #[test]
    fn duplicate_and_unlisted_ports_point_to_the_offending_name_once() {
        for (src, name, reason) in [
            (
                "module m(input electrical pin,\n output logic pin); endmodule",
                "pin",
                "duplicate port declaration pin (first declared at line 1, column 27)",
            ),
            (
                "module m(a,b); input a,b;\n output b; endmodule",
                "b",
                "duplicate port direction",
            ),
            (
                "connectmodule c(input electrical pin);\n output logic pin; endconnectmodule",
                "pin",
                "duplicate port direction",
            ),
            (
                "module m(pin, expected);\n input pin, /* typo */ unexpected; endmodule",
                "unexpected",
                "not listed in the module header",
            ),
            (
                "connectmodule c();\n inout stray; endconnectmodule",
                "stray",
                "not listed in the module header",
            ),
        ] {
            for errors in [
                parse_vams(src).unwrap_err(),
                crate::parser::parse_typed_source(src).unwrap_err(),
            ] {
                assert_eq!(errors.len(), 1, "{errors:?}");
                assert_error(src, &errors[0], "VAMS-PAR002", name, reason);
            }
        }
    }

    #[test]
    fn unmatched_header_ports_require_a_local_or_inherited_declaration() {
        for src in [
            "module m(p,\n /* no direction or net */ spare); inout p; electrical p; endmodule",
            "connectmodule c(\n spare); endconnectmodule",
        ] {
            assert_lint_error(src, "VAMS-ELAB007", "spare", "no matching");
        }

        let src = "module leaf(x); analog I(x) <+ 1; endmodule
            module parent(inout electrical p); leaf u(p); endmodule";
        compile_vams(src, &Default::default()).unwrap();
        let opts = crate::ElaborateOptions {
            top_module: Some("leaf".into()),
            ..Default::default()
        };
        let errors = compile_vams(src, &opts).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        assert_eq!(errors[0].span, Span::new(1, 13, 12, 13));
        assert!(errors[0].message.contains("no matching"));
    }

    #[test]
    fn duplicate_nets_identify_the_later_name_in_each_group() {
        for (src, name) in [
            (
                "module m; electrical node, other,\n /* again */ node; endmodule",
                "node",
            ),
            (
                "module m(pin); inout pin; electrical pin;\n electrical other, pin; endmodule",
                "pin",
            ),
            (
                "connectmodule c; wire flag;\n logic flag; endconnectmodule",
                "flag",
            ),
            (
                "module m; ground refpin;\n ground refpin; endmodule",
                "refpin",
            ),
        ] {
            assert_lint_error(src, "VAMS-ELAB011", name, "duplicate net declaration");
        }
    }

    #[test]
    fn conflicting_nets_do_not_trigger_secondary_access_errors() {
        for src in [
            "module m; electrical refpin, node;
                logic other, node;
                branch (node, refpin) path; analog I(path) <+ V(node); endmodule",
            "module m(input electrical node);
                logic node; analog I(node) <+ 1; endmodule",
            "connectmodule c(node, d); input logic d; inout node; electrical node;
                logic node;
                analog if (V(node)) I(node) <+ 1; endconnectmodule",
        ] {
            assert_lint_error(
                src,
                "VAMS-L002",
                "logic",
                "conflicting disciplines 'electrical' and 'logic'",
            );
        }
    }

    #[test]
    fn undeclared_analog_names_are_local_and_do_not_imply_a_discontinuity() {
        let src = "module other; parameter real cutoff=1; endmodule
            module m(inout electrical p);
                analog if (V(p) > cutoff)
                    I(p) <+ -sqrt(gain) + (V(p) ? yes_value : no_value);
            endmodule";
        let opts = Default::default();
        for (errors, code) in [
            (
                lint_source(&parse_vams(src).unwrap(), Default::default()),
                "VAMS-ELAB007",
            ),
            (compile_vams(src, &opts).unwrap_err(), "VAMS-ELAB007"),
            (compile_typed_vams(src, &opts).unwrap_err(), "VAMS-TYPE001"),
            (
                compile_typed_vams_for_circuit(src, &opts).unwrap_err(),
                "VAMS-TYPE001",
            ),
        ] {
            assert_eq!(errors.len(), 4, "{errors:?}");
            for (d, token) in errors
                .iter()
                .zip(["cutoff", "gain", "yes_value", "no_value"])
            {
                assert_error(
                    src,
                    d,
                    code,
                    token,
                    &format!("undeclared identifier '{token}'"),
                );
            }
        }
    }

    #[test]
    fn malformed_analog_operands_point_to_the_string_in_both_lowerings() {
        for (statement, operator) in [
            (r#"I(p) <+ ddt(sqrt("bad"))"#, "ddt"),
            (r#"I(p) <+ idt(V(p), 0, "bad")"#, "idt"),
            (r#"I(p) <+ absdelay(V(p), 1 + "bad", 2)"#, "absdelay"),
            (r#"I(p) <+ laplace_nd("bad", {1}, {1})"#, "laplace_nd"),
            (r#"I(p) <+ laplace_nd(V(p), {1}, {1, "bad"})"#, "laplace_nd"),
            (r#"@(cross(V(p) - "bad", 1))"#, "cross expression"),
            (r#"@(timer("bad", 1n))"#, "timer start"),
        ] {
            let src = format!("module m(inout electrical p);\n analog {statement}; endmodule");
            let opts = Default::default();
            for (errors, code) in [
                (compile_vams(&src, &opts).unwrap_err(), "VAMS-ELAB007"),
                (compile_typed_vams(&src, &opts).unwrap_err(), "VAMS-TYPE001"),
            ] {
                assert_eq!(errors.len(), 1, "{errors:?}");
                assert_error(&src, &errors[0], code, r#""bad""#, operator);
                assert!(errors[0].message.contains("real scalar"));
            }
        }
    }

    #[test]
    fn malformed_calls_are_diagnosed_before_unsupported_assignments() {
        for (call, detail) in [
            ("ddt()", "got 0"),
            ("idt(1,2,3,4,5)", "got 5"),
            ("absdelay(1)", "got 1"),
            ("laplace_nd(1,{1})", "got 2"),
            ("cross()", "got 0"),
            ("timer(0,1,2)", "got 3"),
            ("cross(V(p))", "event guard"),
            ("timer(0)", "event guard"),
        ] {
            let src = format!(
                "module m(input electrical p); real sample; analog sample = {call}; endmodule"
            );
            let name = call.split_once('(').unwrap().0;
            let errors = lint_source(&parse_vams(&src).unwrap(), Default::default());
            assert_eq!(errors.len(), 1, "{errors:?}");
            let d = &errors[0];
            assert_eq!(&src[d.span.start..d.span.end], name);
            assert!(
                d.message.contains(name) && d.message.contains(detail),
                "{d}"
            );
        }
    }

    #[test]
    fn event_assignment_and_array_operands_are_checked_even_in_connectmodules() {
        let src = "connectmodule c(input electrical p);
            real sample;
            analog @(cross(V(p)-threshold, direction, time_tol, expr_tol))
                sample = laplace_nd(operand, {coeff}, {1}, Voltage);
            endconnectmodule";
        let errors = lint_source(&parse_vams(src).unwrap(), Default::default());
        let tokens = [
            "threshold",
            "direction",
            "time_tol",
            "expr_tol",
            "operand",
            "coeff",
        ];
        assert_eq!(errors.len(), tokens.len(), "{errors:?}");
        for (d, token) in errors.iter().zip(tokens) {
            assert_error(src, d, "VAMS-ELAB007", token, "undeclared identifier");
        }
    }

    #[test]
    fn split_declarations_and_forward_analog_bindings_are_in_scope() {
        let src = "module m(a,b);
            inout a, b;
            electrical a, b, refpin;
            ground refpin;
            for (genvar k=0; k<2; k++) begin : rows
                analog I(path) <+ gain*k + $vt + $temperature;
            end
            analog sample = local_gain + a + count + ddt(V(b), Sense);
            real sample; integer count;
            parameter real gain=2; localparam real local_gain=gain;
            branch (a,refpin) path;
            endmodule
            nature Sense; abstol=1p; endnature";
        let errors = lint_source(&parse_vams(src).unwrap(), Default::default());
        assert!(errors.is_empty(), "{errors:?}");
    }

    #[test]
    fn duplicate_branch_names_point_to_the_redeclaration() {
        let src = "module m(inout electrical p, n);
branch (p, n) path;
branch (n, p) other, path;
endmodule";
        assert_lint_error(
            src,
            "VAMS-ELAB011",
            "path",
            "duplicate branch name 'path' (first declared at line 2, column 15)",
        );
        assert_lint_error(
            "connectmodule c(input electrical p); branch (p) b, b; endconnectmodule",
            "VAMS-ELAB011",
            "b",
            "duplicate branch name 'b'",
        );
        assert_lint_error(
            "module m; electrical pin; branch (pin) pin; endmodule",
            "VAMS-ELAB011",
            "pin",
            "conflicts with a terminal",
        );
    }

    #[test]
    fn undeclared_branch_identifiers_are_local_to_each_module() {
        let src = "module leaf(inout electrical p);
            branch (p) local_path;
            analog I(missing) <+ V(local_path) + ddt(V(foreign)) + I(typo);
            endmodule
            module top(inout electrical x);
            branch (x) foreign;
            leaf u(x);
            endmodule";
        let opts = Default::default();
        for (errors, code) in [
            (compile_vams(src, &opts).unwrap_err(), "VAMS-ELAB007"),
            (compile_typed_vams(src, &opts).unwrap_err(), "VAMS-TYPE001"),
        ] {
            assert_eq!(errors.len(), 3, "{errors:?}");
            for (d, token) in errors.iter().zip(["I(missing)", "V(foreign)", "I(typo)"]) {
                assert_error(src, d, code, token, "undeclared branch");
            }
        }
    }

    #[test]
    fn declaration_and_two_terminal_access_require_real_endpoints() {
        let src = "module m(inout electrical p);
            branch (p, absent) unused, other;
            branch (p) path;
            analog I(p) <+ V(p,path);
            endmodule";
        let errors = lint_source(&parse_vams(src).unwrap(), Default::default());
        assert_eq!(errors.len(), 2, "{errors:?}");
        for (d, token) in errors.iter().zip(["absent", "path"]) {
            assert_error(src, d, "VAMS-ELAB007", token, "undeclared branch terminal");
        }
    }

    #[test]
    fn branch_self_loops_include_explicit_and_implicit_ground() {
        for (terminals, token) in [
            ("p, /* return */ p", "p"),
            ("0, 0", "0"),
            ("0", "0"),
            ("0, GnD", "GnD"),
            ("vss, 0", "0"),
        ] {
            let src = format!(
                "module m(inout electrical p); ground vss;
                branch ({terminals}) shorted; endmodule"
            );
            assert_lint_error(&src, "VAMS-ELAB008", token, "self-loop branch");
        }
    }

    #[test]
    fn matching_natures_allow_forward_aliases_on_ports_and_named_branches() {
        let src = "module m(inout pad p, inout sense n);
            sense p;
            branch (p,n) path;
            analog I(path) <+ V(path);
            endmodule
            discipline pad; domain continuous; potential Voltage; flow Current; enddiscipline
            discipline sense; flow Current; potential Voltage; enddiscipline";
        let file = parse_vams(src).unwrap();
        assert!(lint_source(&file, Default::default()).is_empty());
        let out = compile_vams(src, &Default::default()).unwrap();
        assert!(out.diagnostics.is_empty());
        assert!(out.inserted_connectmodules.is_empty());
        let va = out.analog_ir.emit_openvaf_va();
        assert!(va.contains("branch (p, n) path;"), "{va}");
        let ir = compile_typed_vams(src, &Default::default()).unwrap();
        assert_eq!(ir.evaluate(&[3., 1.]).unwrap().branches[0].f, 2.);
    }

    #[test]
    fn aliases_require_matching_domains_and_both_nature_roles() {
        for binding in [
            "domain discrete;",
            "potential Temperature; flow Power;",
            "potential Current; flow Voltage;",
            "potential Voltage; flow Charge;",
            "potential Voltage;",
        ] {
            let prefix = format!(
                "discipline pad; potential Voltage; flow Current; enddiscipline
                 discipline other; {binding} enddiscipline"
            );
            assert_lint_error(
                &format!(
                    "{prefix} module m(input pad p, input other q); branch (p,q) path; endmodule"
                ),
                "VAMS-L002",
                "q",
                "mismatched disciplines 'pad' and 'other'",
            );
            assert_lint_error(
                &format!("{prefix} module m(input pad p); other p; endmodule"),
                "VAMS-L002",
                "other",
                "conflicting disciplines 'pad' and 'other'",
            );
        }
    }

    #[test]
    fn branch_endpoints_and_accessors_must_match_the_discipline() {
        assert_lint_error(
            "module m(input electrical p, input thermal t); branch (p,t) mixed; endmodule",
            "VAMS-L002",
            "t",
            "mismatched disciplines 'electrical' and 'thermal'",
        );
        for (decl, disc, stmt, token, reason) in [
            ("", "logic", "I(path) <+ 1", "I", "discipline 'logic'"),
            (
                "",
                "thermal",
                "I(out) <+ V(path)",
                "V",
                "discipline 'thermal'",
            ),
            (
                "discipline sense; potential Voltage; enddiscipline",
                "sense",
                "I(path) <+ 1",
                "I",
                "no flow nature",
            ),
            (
                "discipline sink; flow Current; enddiscipline",
                "sink",
                "I(out) <+ V(path)",
                "V",
                "no potential nature",
            ),
            (
                "discipline temp; potential Level; enddiscipline
              nature Level; access=Read; endnature",
                "temp",
                "V(path) <+ 1",
                "V",
                "uses accessor Read",
            ),
            (
                "discipline sensor; potential Reading; enddiscipline
                 nature Reading; access=Measure; endnature",
                "sensor",
                "I(out) <+ V(pin)",
                "V",
                "uses accessor Measure",
            ),
            (
                "discipline swapped; potential Current; flow Voltage; enddiscipline",
                "swapped",
                "I(out) <+ V(pin)",
                "V",
                "uses accessor I",
            ),
        ] {
            let src = format!(
                "{decl}
                module m(inout {disc} pin, inout electrical out);
                branch (pin) path;
                analog {stmt};
                endmodule"
            );
            assert_lint_error(&src, "VAMS-L002", token, reason);
        }
    }

    #[test]
    fn inherited_disciplines_are_checked_after_port_binding() {
        for (branch, access) in [("branch (x) path;", "I(path)"), ("", "I(x)")] {
            let src = format!(
                "discipline sense; potential Voltage; enddiscipline
                module leaf(x); {branch} analog {access} <+ 1; endmodule
                module top(inout sense pin); leaf u(pin); endmodule"
            );
            let opts = Default::default();
            for errors in [
                compile_vams(&src, &opts).unwrap_err(),
                compile_typed_vams(&src, &opts).unwrap_err(),
            ] {
                assert_eq!(errors.len(), 1, "{errors:?}");
                assert_error(&src, &errors[0], "VAMS-L002", "I", "no flow nature");
            }
        }
    }

    #[test]
    fn named_branches_preserve_oriented_contributions_and_ground() {
        let named = "module leaf(inout electrical p, n);
            analog I(load_path) <+ V(sense_path) / 2;
            branch (p,n) load_path, sense_path;
            endmodule
            module top(inout electrical a, b);
            branch (a) load_path;
            branch (0,b) reverse_path;
            leaf u(b,a);
            analog begin
                I(load_path) <+ V(a,0);
                V(reverse_path) <+ 3;
            end
            endmodule";
        let opts = Default::default();
        let analog = compile_vams(named, &opts).unwrap().analog_ir;
        assert_eq!(analog.nodes, ["a", "b"]);
        assert!(analog.internal_nodes.is_empty());
        let va = analog.emit_openvaf_va();
        for line in [
            "branch (a) load_path;",
            "branch (b) reverse_path;",
            "branch (b, a) top_u_load$upath;",
            "branch (b, a) top_u_sense$upath;",
            "I(load_path) <+ V(a);",
            "V(reverse_path) <+ -(3);",
            "I(top_u_load$upath) <+ (V(top_u_sense$upath) / 2);",
        ] {
            assert!(va.contains(line), "{va}");
        }
        let ir = compile_typed_vams(named, &opts).unwrap();
        assert_eq!(ir.nodes(), ["a", "b"]);
        let rows = ir.evaluate(&[2., 5.]).unwrap().branches;
        assert_eq!((rows[0].f, rows[1].f, rows[2].f), (2., 3., 1.5));
        assert_eq!(rows[2].df_dv, [-0.5, 0.5]);
    }

    #[test]
    fn undeclared_single_terminal_access_keeps_the_driver_and_circuit_locations() {
        let driver = "module driver(input logic bit_in, output electrical out);
analog V(bad) <+ transition(1);
endmodule";
        let errors = lint_source(&parse_vams(driver).unwrap(), Default::default());
        assert_eq!(errors.len(), 1, "{errors:?}");
        assert_error(
            driver,
            &errors[0],
            "VAMS-ELAB007",
            "V(bad)",
            "undeclared branch terminal 'bad'",
        );

        let circuit = "module leaf(inout electrical p);
analog begin
  I(p) <+ V(typo);
end endmodule
module load(inout electrical missing); leaf n(missing); endmodule";
        let errors = compile_typed_vams_for_circuit(circuit, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        assert_error(
            circuit,
            &errors[0],
            "VAMS-TYPE001",
            "V(typo)",
            "undeclared branch terminal 'typo'",
        );
    }

    #[test]
    fn undeclared_branch_terminals_are_local_and_checked_on_both_sides() {
        let src = "module top(inout electrical p, bad_p, bad_read); leaf u(p); endmodule
            module leaf(inout electrical p);
            analog I(bad_p, /* return */ bad_n) <+
                V(p,0) + ddt(V(bad_read,
                    bad_return));
            endmodule";
        let opts = Default::default();
        for (errors, code) in [
            (compile_vams(src, &opts).unwrap_err(), "VAMS-ELAB007"),
            (compile_typed_vams(src, &opts).unwrap_err(), "VAMS-TYPE001"),
            (
                compile_typed_vams_for_circuit(src, &opts).unwrap_err(),
                "VAMS-TYPE001",
            ),
        ] {
            assert_eq!(errors.len(), 4, "{errors:?}");
            for (d, token) in errors
                .iter()
                .zip(["bad_p", "bad_n", "bad_read", "bad_return"])
            {
                assert_error(src, d, code, token, "undeclared branch terminal");
                assert!(d.message.contains(token));
            }
        }
    }

    #[test]
    fn connectmodule_events_and_guarded_expressions_check_all_terminals() {
        let src = "connectmodule sense(input electrical p);
            analog begin
                @(cross(V(p, bad_event))) ;
                if (V(p) && V(bad_cond)) sample = V(p) ? V(p,GnD) : V(bad_arm);
            end
            endconnectmodule";
        let errors = lint_source(&parse_vams(src).unwrap(), Default::default());
        assert_eq!(errors.len(), 3, "{errors:?}");
        for (d, token) in errors
            .iter()
            .zip(["bad_event", "V(bad_cond)", "V(bad_arm)"])
        {
            assert_error(src, d, "VAMS-ELAB007", token, "undeclared branch terminal");
        }
    }

    #[test]
    fn forward_bindings_grouped_ports_and_ground_references_are_valid() {
        let src = "module m(input pad a, b);
            analog I(a,refnode) <+ V(b,0) + V(mid,GnD);
            pad mid; ground refnode;
            endmodule
            discipline pad; potential Level; flow Current; enddiscipline
            nature Level; access=Read; endnature";
        compile_vams(src, &Default::default()).unwrap();
        compile_typed_vams(src, &Default::default()).unwrap();
    }

    #[test]
    fn discipline_errors_cannot_be_hidden_by_later_declarations() {
        for (decl, token, reason) in [
            ("discipline pad; enddiscipline", "discipline pad", "resolve domain"),
            ("discipline pad; domain continuous; domain discrete; enddiscipline", "domain discrete", "duplicate domain"),
            ("discipline pad; potential Voltage; enddiscipline\n discipline pad; domain discrete; enddiscipline", "discipline pad", "duplicate discipline"),
            ("nature T; abstol=1p; endnature\n nature T; abstol=2p; endnature", "T", "duplicate nature"),
            ("module m(input electrical p); logic p; endmodule", "logic", "conflicting disciplines"),
            ("module m; electrical n; wire n; endmodule", "wire", "conflicting disciplines"),
            ("connectmodule c; unknown n; endconnectmodule", "unknown", "unknown discipline"),
        ] {
            let src = format!("{decl}\nmodule top; endmodule");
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
    fn forward_custom_disciplines_require_the_same_bridge_supply_as_builtins() {
        let src = "connectmodule driver(input bitstream d, output pad a);
                   endconnectmodule
                   discipline bitstream; domain discrete; enddiscipline
                   discipline pad; flow Current; enddiscipline
                   module top; endmodule";
        let d = &compile_vams(src, &Default::default()).unwrap_err()[0];
        assert_eq!(d.code, "VAMS-L004");
        assert!(d.message.contains("supply"));
        let valid = src.replace("endconnectmodule", "parameter real vdd=2; endconnectmodule");
        compile_vams(&valid, &Default::default()).unwrap();
    }

    #[test]
    fn discipline_errors_distinguish_the_original_binding_from_the_conflict() {
        assert_lint_error(
            "discipline logic; potential Voltage; enddiscipline\nmodule top; endmodule",
            "VAMS-L002",
            "Voltage",
            "expected 'discrete', actual 'continuous'",
        );
        assert_lint_error(
            "module top(input electrical p);\n  logic p; endmodule",
            "VAMS-L002",
            "logic",
            "conflicting disciplines 'electrical' and 'logic' (expected at 1:18, actual at 2:3)",
        );
        let src = "module top(p);\n  electrical p;\n  input logic p; endmodule";
        let errors = parse_vams(src).unwrap_err();
        assert_eq!(errors.len(), 1);
        assert_error(
            src,
            &errors[0],
            "VAMS-L002",
            "logic",
            "expected 'electrical' from 2:3, actual 'logic'",
        );
        let src = "module child(input p); analog I(p) <+ 1; endmodule
module top; thermal junction; child u(junction); endmodule";
        for errors in [
            compile_vams(src, &Default::default()).unwrap_err(),
            compile_typed_vams(src, &Default::default()).unwrap_err(),
        ] {
            assert_eq!(errors.len(), 1);
            assert_error(
                src,
                &errors[0],
                "VAMS-L002",
                "I",
                "expected an electrical discipline, actual discipline 'thermal' declared at 2:13",
            );
        }
    }

    #[test]
    fn behavioral_connectmodule_distinguishes_discrete_and_continuous_guards() {
        let src = "connectmodule drive(input bits d, output electrical a);
            analog if (d) V(a) <+ 1; else V(a) <+ 0;
            endconnectmodule
            discipline bits; domain discrete; enddiscipline";
        let errors = lint_source(&parse_vams(src).unwrap(), Default::default());
        assert!(errors.is_empty(), "{errors:?}");
        let continuous = src.replace("if (d)", "if (V(a))");
        let errors = lint_source(&parse_vams(&continuous).unwrap(), Default::default());
        assert_eq!(errors.len(), 1, "{errors:?}");
        assert_error(&continuous, &errors[0], "VAMS-L001", "if", "unguarded");
    }

    #[test]
    fn behavioral_connectmodule_requires_writable_discrete_targets() {
        for decl in ["input logic", "output electrical", "inout thermal"] {
            let src = format!("connectmodule sense({decl} q); assign q = 0; endconnectmodule");
            assert_lint_error(&src, "VAMS-L002", "q", "invalid connectmodule drive");
        }
        for decl in ["output reg", "inout wire", "output wreal", "output real"] {
            let src = format!("connectmodule sense({decl} q); assign q = 0; endconnectmodule");
            let errors = lint_source(&parse_vams(&src).unwrap(), Default::default());
            assert!(errors.is_empty(), "{src}: {errors:?}");
        }
    }

    #[test]
    fn connectmodule_mismatch_points_to_the_wrong_side_of_the_rule() {
        for (from, to, token, reason) in [
            ("wreal", "electrical", "wreal", "source discipline mismatch"),
            (
                "wire",
                "thermal",
                "thermal",
                "destination discipline mismatch",
            ),
            (
                "electrical",
                "logic",
                "electrical",
                "source discipline mismatch",
            ),
            (
                "logic",
                "electrcal",
                "electrcal",
                "unknown discipline 'electrcal' on the destination",
            ),
        ] {
            let src = format!(
                "connectmodule drive(a,d);
  output a;
  electrical a;
  input logic d;
  parameter real vsup=2;
endconnectmodule
connectrules config;
  connect drive ({from}, /* destination */ {to});
endconnectrules
module top; endmodule"
            );
            let errors = lint_source(&parse_vams(&src).unwrap(), Default::default());
            assert_eq!(errors.len(), 1, "{errors:?}");
            assert_error(
                &src,
                &errors[0],
                "VAMS-L002",
                token,
                &format!("{reason} for connectmodule 'drive'"),
            );
            let message = &errors[0].message;
            assert!(
                message.contains(
                    "expected output 'electrical' on a at 3:3, input 'logic' on d at 4:9"
                ),
                "{message}"
            );
            assert!(
                message.contains(&format!("actual rule '{from}' -> '{to}'")),
                "{message}"
            );
            assert!(message.ends_with(&format!(
                "candidate rules in 'config': drive ({from} -> {to}) at 8:3"
            )));
            assert_eq!(compile_vams(&src, &Default::default()).unwrap_err(), errors);
            assert_eq!(
                compile_typed_vams(&src, &Default::default()).unwrap_err(),
                errors
            );
        }
    }

    #[test]
    fn bridge_conflict_lists_only_active_candidates_in_source_order() {
        let src = "connectrules inactive; connect unused (logic,electrical); endconnectrules
connectrules active;
  connect z (logic,electrical);
  resolve electrical;
  connect a (wreal,electrical);
  connect z (logic,electrical);
endconnectrules
module first(output logic d); endmodule
module second(output wreal q); endmodule
module top; electrical pad; first u(pad); second v(.q(pad)); endmodule";
        let opts = crate::ElaborateOptions {
            connectrules: Some("active".into()),
            ..Default::default()
        };
        let errors = compile_vams(src, &opts).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        assert_error(src, &errors[0], "VAMS-L002", "q", "top.pad");
        let message = &errors[0].message;
        assert!(
            message.contains("expected 'logic' from 8:21, actual 'wreal' from 9:22"),
            "{message}"
        );
        assert!(
            message.ends_with(
                "candidate rules in 'active': z (logic -> electrical) at 3:3, \
                               a (wreal -> electrical) at 5:3, z (logic -> electrical) at 6:3"
            ),
            "{message}"
        );
        assert!(!message.contains("unused"));
        assert_eq!(compile_vams(src, &opts).unwrap_err(), errors);
        assert_eq!(compile_typed_vams(src, &opts).unwrap_err(), errors);
    }

    #[test]
    fn rule_signatures_respect_custom_names_aliases_and_bidirectional_ports() {
        let src = "discipline bitstream; domain discrete; enddiscipline
            discipline other; domain discrete; enddiscipline
            discipline pad; potential Voltage; enddiscipline
            connectmodule bridge(input logic enable, inout bitstream d, inout pad a);
                parameter real vsup=2;
            endconnectmodule
            connectrules config;
                connect bridge (electrical,reg);
                connect bridge (bitstream,pad);
            endconnectrules
            module cell(inout bitstream io); endmodule
            module top; pad x; cell u(x); endmodule";
        let out = compile_vams(src, &Default::default()).unwrap();
        assert_eq!(out.inserted_connectmodules[0].connectmodule, "bridge");
        let bad = src.replace("(bitstream,pad)", "(pad,other)");
        let errors = compile_vams(&bad, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1);
        assert_error(
            &bad,
            &errors[0],
            "VAMS-L002",
            "other",
            "actual rule 'pad' -> 'other'",
        );
    }

    #[test]
    fn incompatible_bridge_models_report_the_connection_in_either_order() {
        for (first, second) in [("logic", "wreal"), ("wreal", "logic")] {
            let src = format!(
                "module a(input {first} x); endmodule
                module b(input {second} x); endmodule
                module top; electrical pad; a u(pad); b v(pad); endmodule"
            );
            let d = &compile_vams(&src, &Default::default()).unwrap_err()[0];
            assert_eq!(d.code, "VAMS-L002");
            assert_eq!(d.span.start, src.rfind("pad").unwrap());
            for part in ["logic", "wreal", "top.pad"] {
                assert!(d.message.contains(part), "{d}");
            }
        }
        let src = "module m(input logic p); wire p; endmodule
                   module top; electrical a; m u(a); endmodule";
        let out = compile_vams(src, &Default::default()).unwrap();
        assert_eq!(out.manifest.boundaries.len(), 1);
    }
}
