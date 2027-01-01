//! Elaborator, Automatic Domain Inference, Connectmodule Insertion Engine, and `ams.toml` emitter.

mod generate;
pub(crate) use generate::MAX_GENERATED_ITEMS;
#[cfg(test)]
mod symbol_tests;

use crate::ast::*;
use crate::connect::{canonical_discipline, LogicConnectModule};
use crate::ir::{
    eval_with_params, lower_stmt, map_node, path_component, qualified, AnalogIr, EmitScope,
    IntegerHelpers, Operand, ResolvedBranch,
};
use crate::lint::{
    lint_source_inner, ConnectModules, LintConfig, LintOutput, ModuleSymbols, Modules,
    NON_ELECTRICAL_DISCIPLINES,
};
use crate::typed::constant::{check_constant, fold_constant, Number, Parameters};
use crate::typed::{NodeIndex, TypedAnalogIr};
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};
use std::fmt::Write as _;
use zams_api::{A2dTick, AmsManifest, Boundary, Coupling, Direction};

/// Options controlling elaboration.
#[derive(Clone, Debug)]
pub struct ElaborateOptions {
    /// With no explicit top, exactly one module must be uninstantiated.
    pub top_module: Option<String>,
    /// Optional explicit `connectrules` name to activate. If `None`, the first declared is used.
    pub connectrules: Option<String>,
    /// Default power domain name for inserted boundaries.
    pub default_domain: Option<String>,
    /// Default PDN coupling mode (RFC-0001 §2: `Lumped` default).
    pub default_coupling: Coupling,
    /// Linter configuration.
    pub lint: LintConfig,
}

impl Default for ElaborateOptions {
    fn default() -> Self {
        Self {
            top_module: None,
            connectrules: None,
            default_domain: Some("vdd_core".to_string()),
            default_coupling: Coupling::Lumped,
            lint: LintConfig::default(),
        }
    }
}

/// Record of an automatically inserted `connectmodule` instance at a mixed-signal boundary.
#[derive(Clone, Debug, PartialEq)]
pub struct InsertedConnectModule {
    pub instance_name: String,
    pub connectmodule: String,
    /// Resolved electrical model for a logic/electrical crossing.
    pub logic_model: Option<LogicConnectModule>,
    pub net_hier_path: String,
    pub direction: Direction,
    pub from_discipline: String,
    pub to_discipline: String,
    pub coupling: Coupling,
    pub params: BTreeMap<String, f64>,
}

/// Output of full Verilog-AMS elaboration.
#[derive(Clone, Debug)]
pub struct ElaborationOutput {
    pub top_module: String,
    pub manifest: AmsManifest,
    pub ams_toml: String,
    pub analog_ir: AnalogIr,
    pub inserted_connectmodules: Vec<InsertedConnectModule>,
    pub diagnostics: Vec<Diagnostic>,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
enum SignalDomain {
    Electrical,
    OtherContinuous,
    Logic,
    Norton,
    Wreal,
    #[default]
    Unknown,
}

impl SignalDomain {
    fn builtin(name: &str) -> Option<Self> {
        match canonical_discipline(name) {
            "electrical" => Some(Self::Electrical),
            "logic" => Some(Self::Logic),
            "norton" => Some(Self::Norton),
            "wreal" => Some(Self::Wreal),
            other => NON_ELECTRICAL_DISCIPLINES
                .iter()
                .any(|&(disc, _, _)| disc == other)
                .then_some(Self::OtherContinuous),
        }
    }

    fn declared(d: &DisciplineDecl) -> Self {
        match d.resolved_domain() {
            Some(DomainKind::Discrete) => Self::Logic,
            Some(DomainKind::Continuous) => {
                // A custom discipline may bind just one of the standard natures.
                if NON_ELECTRICAL_DISCIPLINES
                    .iter()
                    .any(|&(_, potential, flow)| {
                        d.potential.as_deref() == Some(potential) || d.flow.as_deref() == Some(flow)
                    })
                {
                    Self::OtherContinuous
                } else {
                    Self::Electrical
                }
            }
            None => Self::Unknown,
        }
    }

    fn is_discrete(self) -> bool {
        matches!(self, Self::Logic | Self::Norton | Self::Wreal)
    }
}

/// Domains visible throughout one source file, including forward declarations.
pub struct Disciplines<'a> {
    declarations: BTreeMap<&'a str, &'a DisciplineDecl>,
    accessors: BTreeMap<&'a str, &'a str>,
}

impl SourceFile {
    pub fn disciplines(&self) -> Disciplines<'_> {
        let mut declarations = BTreeMap::new();
        let mut accessors = BTreeMap::from([("Voltage", "V"), ("Current", "I")]);
        for item in &self.items {
            match item {
                TopItem::Discipline(d) => {
                    declarations.insert(d.name.as_str(), d);
                }
                TopItem::Nature(n) => {
                    if let Some(access) = &n.access {
                        accessors.insert(n.name.as_str(), access.as_str());
                    }
                }
                _ => {}
            }
        }
        Disciplines {
            declarations,
            accessors,
        }
    }
}

impl Disciplines<'_> {
    pub(crate) fn builtin_domain(name: &str) -> Option<DomainKind> {
        SignalDomain::builtin(name).map(|domain| {
            if domain.is_discrete() {
                DomainKind::Discrete
            } else {
                DomainKind::Continuous
            }
        })
    }

    fn domain(&self, disc: &str) -> SignalDomain {
        SignalDomain::builtin(disc)
            .or_else(|| {
                self.declarations
                    .get(disc)
                    .map(|d| SignalDomain::declared(d))
            })
            .unwrap_or_default()
    }

    pub(crate) fn contains(&self, name: &str) -> bool {
        name == "integer"
            || self.declarations.contains_key(name)
            || self.domain(name) != SignalDomain::Unknown
    }

    pub(crate) fn is_logic(&self, name: &str) -> bool {
        self.domain(name) == SignalDomain::Logic
    }

    fn continuous_natures(&self, name: &str) -> Option<(Option<&str>, Option<&str>)> {
        if let Some(d) = self.declarations.get(name) {
            return (d.resolved_domain() == Some(DomainKind::Continuous))
                .then_some((d.potential.as_deref(), d.flow.as_deref()));
        }
        if name == "electrical" {
            return Some((Some("Voltage"), Some("Current")));
        }
        NON_ELECTRICAL_DISCIPLINES
            .iter()
            .find(|&&(disc, _, _)| disc == name)
            .map(|&(_, potential, flow)| (Some(potential), Some(flow)))
    }

    // Compare both roles, including an absent one. Discrete disciplines
    // have no nature bindings, so their names still distinguish them.
    pub(crate) fn same_discipline(&self, a: &str, b: &str) -> bool {
        let (a, b) = (canonical_discipline(a), canonical_discipline(b));
        a == b
            || self.continuous_natures(a).is_some_and(|roles| {
                self.continuous_natures(b) == Some(roles) && self.domain(a) == self.domain(b)
            })
    }

    pub(crate) fn check_branch_pair(
        &self,
        (p, a, a_span): (&str, &str, Span),
        (n, b, b_span): (&str, &str, Span),
        span: Span,
    ) -> Result<(), Diagnostic> {
        if self.same_discipline(a, b) {
            return Ok(());
        }
        Err(Diagnostic::error(
            "VAMS-L002",
            span,
            format!(
                "branch endpoints '{p}' and '{n}' have mismatched disciplines '{a}' and '{b}' \
                 (expected at {a_span}, actual at {b_span})"
            ),
        ))
    }

    /// Whether a terminal can be used for electrical branch access.
    pub fn is_electrical(&self, name: &str) -> bool {
        self.domain(name) == SignalDomain::Electrical
    }

    pub(crate) fn check_accessor(
        &self,
        branch: &BranchAccess,
        declaration: Option<&BranchDecl>,
        terminal: &str,
        (disc, disc_span): (&str, Span),
        resolved: bool,
    ) -> Result<(), Diagnostic> {
        let accessor = branch.kind.accessor();
        let mismatch = |reason: &str| {
            Diagnostic::error(
                "VAMS-L002",
                branch.span,
                format!(
                    "branch accessor {accessor} is incompatible with terminal '{terminal}' \
                     of discipline '{disc}' declared at {disc_span}: {reason}"
                ),
            )
        };
        if !self.is_electrical(disc) {
            return Err(Diagnostic::error(
                "VAMS-L002",
                branch.span,
                format!(
                    "branch accessor {accessor} on terminal '{terminal}' expected an electrical \
                     discipline, actual discipline '{disc}' declared at {disc_span}"
                ),
            ));
        }
        let (role, default) = match branch.kind {
            AccessKind::Voltage => ("potential", "Voltage"),
            AccessKind::Current => ("flow", "Current"),
        };
        let discipline = self.declarations.get(disc);
        let nature = match discipline {
            Some(d) => match branch.kind {
                AccessKind::Voltage => d.potential.as_deref(),
                AccessKind::Current => d.flow.as_deref(),
            },
            None => Some(default),
        };
        let Some(nature) = nature else {
            // For direct probes, diagnose missing roles after port binding so
            // an open port is still reported at the offending instance.
            if declaration.is_none() && !resolved {
                return Ok(());
            }
            return Err(mismatch(&format!("no {role} nature is declared")));
        };
        let Some(&expected) = self.accessors.get(nature) else {
            return Ok(());
        };
        // Direct probes on electrical aliases (e.g. custom potential paired
        // with Current) also accept generic V/I. A named branch instead binds
        // to the declared access functions of both natures.
        let alias = declaration.is_none()
            && nature != default
            && !matches!(expected, "V" | "I")
            && discipline.is_some_and(|d| match branch.kind {
                AccessKind::Voltage => d.flow.as_deref() == Some("Current"),
                AccessKind::Current => d.potential.as_deref() == Some("Voltage"),
            });
        if expected != accessor && !alias {
            return Err(mismatch(&format!(
                "{role} nature '{nature}' uses accessor {expected}"
            )));
        }
        Ok(())
    }
}

/// Elaborates a parsed [`SourceFile`], automatically inserting connectmodules across mixed-signal
/// boundaries and generating [`AmsManifest`], canonical `ams.toml`, and lowered [`AnalogIr`].
/// In the selected hierarchy, `VAMS-ELAB007` reports mixed connection styles,
/// duplicate or unknown named ports, and excess positional connections.
/// `VAMS-ELAB012` reports incompatible port widths and
/// `VAMS-ELAB013` reports open or omitted child ports with a declared discipline.
/// Named generate-for blocks support instances and analog blocks, with constant
/// 32-bit bounds, `<` or `<=`, and a positive increment. An initially false condition
/// produces no items. Expansion is limited to 65,536 generated items across the
/// hierarchy, counting each empty iteration as one item. The flattened hierarchy
/// is limited to 1,048,576 module instances below the top.
pub fn elaborate(
    file: &SourceFile,
    opts: &ElaborateOptions,
) -> Result<ElaborationOutput, Vec<Diagnostic>> {
    elaborate_inner(file, opts, None, None)
}

pub(crate) fn elaborate_inner(
    file: &SourceFile,
    opts: &ElaborateOptions,
    typed: Option<&mut TypedAnalogIr>,
    osdi: Option<&mut BTreeMap<&'static str, Span>>,
) -> Result<ElaborationOutput, Vec<Diagnostic>> {
    // Typed lowering checks current continuity at the switch after parameter and
    // port resolution. The syntax-only lint cannot distinguish jumps from kinks.
    let mut lint = opts.lint;
    if typed.is_some() {
        lint.strict_discontinuity = false;
    }
    let LintOutput {
        mut diagnostics,
        modules,
        instantiated,
        connect_modules,
    } = lint_source_inner(
        file,
        lint,
        terminal_code(typed.is_some()),
        opts.top_module.as_deref(),
    );
    // The typed pass supplies only declared event slots. All remaining
    // uninitialized reads are errors in either compilation mode.
    for d in &mut diagnostics {
        if d.code == "VAMS-L006" {
            d.severity = Severity::Error;
        }
    }
    if diagnostics.iter().any(|d| d.severity == Severity::Error) {
        return Err(diagnostics);
    }

    let mut nature_tolerances = BTreeMap::new();
    let disciplines = file.disciplines();
    let mut blocks = Vec::new();

    for item in &file.items {
        match item {
            TopItem::Discipline(_) | TopItem::ConnectModule(_) | TopItem::Module(_) => {}
            TopItem::ConnectRules(cr) => blocks.push(cr),
            TopItem::Nature(n) => {
                nature_tolerances.insert(n.name.clone(), n.abstol);
            }
        }
    }

    let active_rules = blocks.iter().copied().find(|cr| {
        opts.connectrules
            .as_ref()
            .is_none_or(|name| &cr.name == name)
    });
    if let (Some(name), None) = (&opts.connectrules, active_rules) {
        // The selector comes from the caller. Anchor the diagnostic at
        // the first available block and list alternatives in source order.
        let span = blocks.first().map(|cr| cr.span).unwrap_or_default();
        let available = blocks
            .iter()
            .map(|cr| format!("'{}' at {}", cr.name, cr.span))
            .collect::<Vec<_>>()
            .join(", ");
        let detail = if available.is_empty() {
            "no connectrules declared".into()
        } else {
            format!("available connectrules: {available}")
        };
        return Err(vec![Diagnostic::error(
            "VAMS-ELAB010",
            span,
            format!("connectrules '{name}' not found, {detail}"),
        )]);
    }

    let top_name = match &opts.top_module {
        Some(name) => name.clone(),
        None => infer_top_module(&modules, &instantiated)?,
    };

    let Some(top_symbols) = modules.get(top_name.as_str()) else {
        return Err(vec![Diagnostic::error(
            "VAMS-ELAB002",
            Span::default(),
            format!("top module '{top_name}' not found"),
        )]);
    };

    let top_mod = top_symbols.decl;
    if let Err(cycle) = check_instance_cycles(top_mod, &modules) {
        diagnostics.push(cycle);
        return Err(diagnostics);
    }

    // Collect net domains & connected port endpoints in the top module (and recursively).
    let mut boundaries: Vec<Boundary> = Vec::new();
    let mut inserted_connectmodules: Vec<InsertedConnectModule> = Vec::new();
    let mut boundary_nodes = BTreeSet::new();
    let mut ir_nodes: BTreeSet<String> = BTreeSet::new();
    let mut analog_ir = AnalogIr {
        module_name: format!("{top_name}_analog"),
        ..Default::default()
    };

    let top_net_map: BTreeMap<String, String> = top_mod
        .ports
        .iter()
        .map(|p| &p.name)
        .chain(top_mod.nets.iter().flat_map(|n| &n.names))
        .map(|name| (name.clone(), name.clone()))
        .collect();
    // Top-level terminals retain their public spelling. Reserve a namespace for
    // generated identifiers even when a port already looks like a flattened path.
    let mut prefix = path_component(&top_name);
    while top_net_map
        .keys()
        .chain(top_mod.params.iter().map(|p| &p.name))
        .chain(
            top_mod
                .branches
                .iter()
                .flat_map(|b| b.names.iter().map(|(name, _)| name)),
        )
        .any(|n| n.strip_prefix(&prefix).is_some_and(|s| s.starts_with('_')))
    {
        prefix.push('$');
    }
    let integers = IntegerHelpers::new(&prefix);
    let mut ctx = ElabContext {
        noise: &crate::ir::NoiseDrives::new(&prefix),
        osdi,
        typed,
        typed_nodes: NodeIndex::default(),
        logic_nets: Vec::new(),
        remaining_generated: MAX_GENERATED_ITEMS,
        remaining_instances: generate::MAX_INSTANCES,
        structure: generate::Structure::default(),
        integers: &integers,
        modules: &modules,
        disciplines: &disciplines,
        nature_tolerances: &nature_tolerances,
        active_rules,
        connect_modules: &connect_modules,
        opts,
        ir_nodes: &mut ir_nodes,
        boundary_nodes: &mut boundary_nodes,
        analog_ir: &mut analog_ir,
        diagnostics: &mut diagnostics,
    };

    if let Some(ir) = &mut ctx.typed {
        ir.top_span = top_mod.span;
        ir.top_ports = top_mod.ports.iter().map(|p| p.name.clone()).collect();
    }
    let mut pending = vec![ElabStep::Visit(Instance {
        module: top_symbols,
        hier_prefix: top_name.clone(),
        flat_prefix: prefix,
        port_map: top_net_map,
        aliases: BTreeMap::new(),
        nets: BTreeMap::new(),
        overrides: BTreeMap::new(),
    })];
    let mut crossings = Vec::new();
    while let Some(step) = pending.pop() {
        match step {
            ElabStep::Visit(instance) => ctx.elaborate_module(instance, &mut pending),
            ElabStep::Connections(nets) => crossings.extend(nets),
        }
    }
    // A later sibling can drive a net through any number of aliases.
    // Select rules only once every active instance has contributed its ports.
    for crossing in crossings {
        match ctx.resolve_crossing(crossing) {
            Ok((mut boundary, cm)) => {
                boundary.partition = boundaries.len() as u32;
                boundaries.push(boundary);
                inserted_connectmodules.push(cm);
            }
            Err(d) => ctx.diagnostics.push(d),
        }
    }

    if ctx
        .diagnostics
        .iter()
        .any(|d| d.severity == Severity::Error)
    {
        return Err(diagnostics);
    }

    if let Some(ir) = ctx.typed {
        ir.finish_nodes(ctx.typed_nodes);
    }

    let parameters = ctx.structure.finish(ctx.osdi.is_some());
    analog_ir.parameter_declarations = integers.declarations();
    analog_ir.parameter_declarations.extend(parameters);

    boundaries.sort_by(|a, b| a.name.cmp(&b.name));

    let manifest = AmsManifest {
        tick_sec: file.timescale.as_ref().map(|t| t.precision_sec),
        loop_limit: 1024,
        a2d_tick: A2dTick::Nearest,
        boundaries,
        indirect_producers: Vec::new(),
    };
    let ams_toml = emit_ams_toml(&manifest);

    let mut ports = Vec::new();
    for port in &top_mod.ports {
        let boundary = boundary_nodes.remove(&port.name);
        let used = ir_nodes.remove(&port.name);
        if boundary
            || used
            || port
                .discipline
                .as_deref()
                .is_some_and(|d| disciplines.is_electrical(d))
        {
            ports.push(port.name.clone());
        }
    }
    // Connectmodule endpoints are also external to the flattened analog partition.
    for node in boundary_nodes {
        ir_nodes.remove(&node);
        ports.push(node);
    }
    analog_ir.nodes = ports;
    analog_ir.internal_nodes = ir_nodes.into_iter().collect();

    Ok(ElaborationOutput {
        top_module: top_name,
        manifest,
        ams_toml,
        analog_ir,
        inserted_connectmodules,
        diagnostics,
    })
}

fn terminal_code(typed: bool) -> &'static str {
    if typed {
        "VAMS-TYPE001"
    } else {
        "VAMS-ELAB007"
    }
}

pub(crate) type BranchResolver<'a> =
    dyn Fn(&BranchAccess) -> Result<(String, String, Option<usize>), Diagnostic> + 'a;

// Once aliases and port connections are resolved, V(a,a) is identically
// zero. Only a provably zero voltage contribution is safe to discard.
pub(crate) fn check_shorted_branch(
    lhs: &BranchAccess,
    rhs: &Expr,
    params: &Parameters,
) -> Result<(), Diagnostic> {
    if lhs.kind == AccessKind::Voltage && eval_with_params(rhs, params) != Some(0.) {
        return Err(Diagnostic::error(
            "VAMS-ELAB008",
            lhs.span,
            "voltage contribution on identical terminals must be zero",
        ));
    }
    Ok(())
}

#[derive(Clone, Copy, Default)]
struct NetType<'a> {
    discipline: Option<(&'a str, Span)>,
    domain: SignalDomain,
    bit_range: Option<BitRange>,
    inherited_range: bool,
    port_dir: Option<PortDir>,
}

fn bit_width(range: Option<BitRange>) -> u64 {
    range.map_or(1, |r| u64::from(r.msb.abs_diff(r.lsb)) + 1)
}

impl PortDecl {
    fn inherits_range(&self, actual: NetType<'_>) -> bool {
        // Untyped wrappers forward the bus range through unranged ports.
        // An explicit range always constrains the connection, even through a wrapper.
        self.bit_range.is_none() && (self.discipline.is_none() || actual.inherited_range)
    }
}

struct PortBinding<'a> {
    formal: &'a PortDecl,
    net: Option<&'a str>,
    span: Span,
}

impl InstanceDecl {
    // Validate the entire list before resolving nets or diagnosing omitted ports.
    // Otherwise a misspelled formal can also look like an unconnected terminal.
    fn bind_ports<'a>(
        &'a self,
        symbols: &ModuleSymbols<'a>,
        hier: &str,
    ) -> Result<Vec<PortBinding<'a>>, Vec<Diagnostic>> {
        let child = symbols.decl;
        let mut bindings = Vec::with_capacity(child.ports.len());
        let mut errors = Vec::new();
        let mut named = None;
        let mut seen = BTreeMap::new();
        for (idx, conn) in self.connections.iter().enumerate() {
            let (port, net, span) = match conn {
                PortConnection::Named { port, net, span } => {
                    (Some(port), Some(net.as_str()), *span)
                }
                PortConnection::Positional { net, span } => (None, Some(net.as_str()), *span),
                PortConnection::Open { port, span } => (port.as_ref(), None, *span),
            };
            let is_named = port.is_some();
            if *named.get_or_insert(is_named) != is_named {
                errors.push(Diagnostic::error(
                    "VAMS-ELAB007",
                    span,
                    format!(
                        "mixed positional and named port connections on {hier} (module '{}')",
                        child.name
                    ),
                ));
                break;
            }
            let formal = if let Some(port) = port {
                let Some(formal) = symbols.ports.get(port.as_str()).copied() else {
                    errors.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        span,
                        format!(
                            "unknown named port {port} on {hier} (module '{}')",
                            child.name
                        ),
                    ));
                    continue;
                };
                formal
            } else {
                let Some(formal) = child.ports.get(idx) else {
                    errors.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        span,
                        format!(
                            "extra positional port {} on {hier} (module '{}': expected at most {}, got {})",
                            idx + 1, child.name, child.ports.len(), self.connections.len()
                        ),
                    ));
                    break;
                };
                formal
            };
            match seen.entry(&formal.name) {
                Entry::Vacant(entry) => {
                    entry.insert(span);
                    bindings.push(PortBinding { formal, net, span });
                }
                Entry::Occupied(entry) => {
                    let first = entry.get();
                    errors.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        span,
                        format!(
                            "duplicate port connection {} on {hier} (first connected at {}:{})",
                            formal.name, first.line, first.col
                        ),
                    ));
                }
            }
        }
        if !errors.is_empty() {
            return Err(errors);
        }
        for formal in &child.ports {
            if !seen.contains_key(&formal.name) {
                bindings.push(PortBinding {
                    formal,
                    net: None,
                    span: self.span,
                });
            }
        }
        Ok(bindings)
    }
}

struct NetEndpoint<'a> {
    span: Span,
    net: NetType<'a>,
    dir: PortDir,
}

impl PortDir {
    fn opposite(self) -> Self {
        match self {
            Self::Input => Self::Output,
            Self::Output => Self::Input,
            Self::Inout => Self::Inout,
        }
    }
}

// Keep independent drivers and taps distinct from a true inout.
#[derive(Clone, Copy, Default)]
struct Directions {
    driver: bool,
    receiver: bool,
    inout: bool,
}

impl Directions {
    fn add(&mut self, dir: PortDir) {
        self.driver |= dir != PortDir::Input;
        self.receiver |= dir != PortDir::Output;
        self.inout |= dir == PortDir::Inout;
    }
}

struct Crossing<'a> {
    net_name: String,
    hier_path: String,
    bnd_name: String,
    span: Span,
    bit_range: Option<(u32, u32)>,
    discrete_dom: SignalDomain,
    electrical: Directions,
    discrete: Directions,
    alias: Option<usize>,
    disciplines: Vec<(SignalDomain, &'a str)>,
}

struct ResolvedConnectModule<'a> {
    decl: Option<&'a ConnectModuleDecl>,
    name: String,
    params: crate::ParameterValues,
    rule_span: Option<Span>,
}

struct Override {
    value: Number,
    expression: Operand,
    span: Span,
    dependencies: Vec<usize>,
}

struct Instance<'a> {
    module: &'a ModuleSymbols<'a>,
    hier_prefix: String,
    flat_prefix: String,
    port_map: BTreeMap<String, String>,
    nets: BTreeMap<String, NetType<'a>>,
    aliases: BTreeMap<&'a str, usize>,
    overrides: BTreeMap<String, Override>,
}

// Parameters and analog contributions follow preorder. Publish the local
// boundaries after all children so their partition numbers retain postorder.
enum ElabStep<'a> {
    Visit(Instance<'a>),
    Connections(Vec<Crossing<'a>>),
}

struct ElabContext<'a> {
    noise: &'a crate::ir::NoiseDrives,
    osdi: Option<&'a mut BTreeMap<&'static str, Span>>,
    typed: Option<&'a mut TypedAnalogIr>,
    typed_nodes: NodeIndex,
    logic_nets: Vec<Directions>,
    remaining_generated: i64,
    remaining_instances: usize,
    structure: generate::Structure,
    integers: &'a IntegerHelpers,
    modules: &'a Modules<'a>,
    disciplines: &'a Disciplines<'a>,
    nature_tolerances: &'a BTreeMap<String, Option<f64>>,
    active_rules: Option<&'a ConnectRulesDecl>,
    connect_modules: &'a ConnectModules<'a>,
    opts: &'a ElaborateOptions,
    ir_nodes: &'a mut BTreeSet<String>,
    boundary_nodes: &'a mut BTreeSet<String>,
    analog_ir: &'a mut AnalogIr,
    diagnostics: &'a mut Vec<Diagnostic>,
}

impl<'a> ElabContext<'a> {
    fn check_open(&mut self, port: &PortDecl, hier: &str, span: Span) {
        let Some(disc) = &port.discipline else {
            return;
        };
        // Keep the typed terminal error code when diagnosing the missing
        // connection at its instance instead of at the first branch access.
        let code = if self.typed.is_some() {
            "VAMS-TYPE001"
        } else {
            "VAMS-ELAB013"
        };
        self.diagnostics.push(Diagnostic::error(
            code,
            span,
            format!(
                "unconnected port '{hier}.{}' with discipline '{disc}'",
                port.name
            ),
        ));
    }

    fn elaborate_module(&mut self, instance: Instance<'a>, pending: &mut Vec<ElabStep<'a>>) {
        let Instance {
            module,
            hier_prefix,
            flat_prefix,
            mut port_map,
            mut nets,
            mut aliases,
            mut overrides,
        } = instance;
        let m = module.decl;
        let flat_prefix = flat_prefix.as_str();
        let top = hier_prefix == m.name;
        let local_prefix = if top { "" } else { flat_prefix };
        // A child formal must follow its actual, even when declared ground.
        // At the top level an explicit ground declaration defines the reference.
        for net in &m.nets {
            for name in &net.names {
                if (net.ground || name.eq_ignore_ascii_case("gnd"))
                    && ((top && net.ground) || !module.ports.contains_key(name.as_str()))
                {
                    port_map.insert(name.clone(), "0".into());
                }
            }
        }
        let parent_port_map = &port_map;
        // Resolve module parameters
        let mut mod_params = Parameters::new();
        let mut wide_params = BTreeSet::new();
        let mut param_bindings = generate::Bindings::new();
        let nature_tolerances = self.nature_tolerances;
        for p in &m.params {
            let override_value = overrides.remove(&p.name);
            let resolved = match &override_value {
                Some(Override { value, span, .. }) => check_constant(&p.default, &mod_params)
                    .map_err(|bad| {
                        bad.diagnostic(
                            "VAMS-ELAB007",
                            format!("cannot resolve default for parameter '{}'", p.name),
                        )
                    })
                    .and_then(|()| value.declared(p.ty.as_deref(), &p.name, *span)),
                None => p.resolve_default(&mod_params, self.typed.is_some()),
            };
            let mut number = match resolved {
                Ok(value) => value,
                Err(d) => {
                    self.diagnostics.push(d);
                    continue;
                }
            };
            number.given = if top && !p.local && self.typed.is_none() {
                None
            } else {
                Some(override_value.is_some())
            };
            let override_span = override_value.as_ref().map(|o| o.span);
            if let Err(d) =
                p.check_constraints(number.value, &mod_params, "VAMS-ELAB007", override_span)
            {
                self.diagnostics.push(d);
            }
            if self.typed.is_none() {
                let name = if top {
                    p.name.clone()
                } else {
                    qualified(flat_prefix, &p.name)
                };
                self.analog_ir.params.insert(name.clone(), number.value);
                // Instance overrides refer to the caller's parameters,
                // while defaults refer to earlier declarations here.
                let scope = EmitScope {
                    noise: None,
                    integers: self.integers,
                    variables: &Default::default(),
                    wide_params: &wide_params,
                    parameter_default: true,
                    exponent_depth: 0,
                    word_depth: 0,
                    conditional: false,
                    active: true,
                    prefix: local_prefix,
                    instance: local_prefix,
                    genvar: None,
                    params: &mod_params,
                    nature_tolerances,
                };
                let (default, dependencies) = match override_value {
                    Some(o) => (Ok(o.expression), o.dependencies),
                    None => (
                        scope.constant_operand(&p.default),
                        generate::dependencies(&p.default, &param_bindings, &[]),
                    ),
                };
                match default.and_then(|expr| {
                    let constraints = p.render_constraints(|e| scope.constant(e))?;
                    Ok((expr, constraints))
                }) {
                    Ok((expr, constraints)) => {
                        // Inferred integers can exceed 32 bits after a model override.
                        // Preserve the expression's representation through the binding.
                        let ty = match number.kind {
                            NumericKind::Integer if expr.wide && p.ty.is_none() => {
                                wide_params.insert(p.name.as_str());
                                "real"
                            }
                            NumericKind::Integer => "integer",
                            NumericKind::Real => "real",
                        };
                        let declaration = format!("{ty} {name} = {}{constraints};", expr.text);
                        let index =
                            self.structure
                                .declare(declaration, dependencies, top && !p.local);
                        param_bindings.insert(&p.name, index);
                    }
                    Err(d) => self.diagnostics.push(d),
                }
            }
            mod_params.insert(p.name.clone(), number);
        }

        // Each instance inherits its actuals' types through untyped formals.
        // Local declarations take precedence, including at a crossing.
        for port in &m.ports {
            let net = nets.entry(port.name.clone()).or_default();
            net.port_dir = port.endpoint_dir().or(net.port_dir);
            if let Some(disc) = &port.discipline {
                net.discipline = Some((disc, port.discipline_location()));
                net.domain = self.disciplines.domain(disc);
            }
            net.inherited_range = port.bit_range.is_none() && net.bit_range.is_some();
            net.bit_range = port.bit_range.or(net.bit_range);
        }
        for n in &m.nets {
            let domain = self.disciplines.domain(&n.discipline);
            for name in &n.names {
                let net = nets.entry(name.clone()).or_default();
                // Ground fixes the node reference, not the nature bindings of
                // an already declared electrical terminal.
                if !n.ground || net.discipline.is_none() {
                    net.discipline = Some((&n.discipline, n.span));
                    net.domain = domain;
                }
                net.bit_range = n.bit_range.or(net.bit_range);
            }
        }

        let iterations = match generate::expand(m, &mod_params, &mut self.remaining_generated) {
            Ok(iterations) => iterations,
            Err(d) => {
                self.diagnostics.push(d);
                return;
            }
        };
        if self.typed.is_none() {
            self.structure.mark_bounds(m, &param_bindings);
        }
        let emit_scope = EmitScope {
            noise: None,
            integers: self.integers,
            variables: &module.variables,
            wide_params: &wide_params,
            parameter_default: false,
            exponent_depth: 0,
            word_depth: 0,
            conditional: false,
            active: true,
            prefix: local_prefix,
            instance: local_prefix,
            genvar: None,
            params: &mod_params,
            nature_tolerances,
        };
        let typed = self.typed.is_some();
        if !typed {
            for (name, kind) in &module.variables {
                self.analog_ir
                    .variables
                    .insert(emit_scope.variable_name(name), *kind);
            }
        }
        let code = terminal_code(typed);
        let resolve = |name: &str, span: Span| {
            // Check formals before ground aliases. An omitted child port
            // called gnd is still unconnected.
            if !parent_port_map.contains_key(name) {
                if module.ports.contains_key(name) {
                    return Err(Diagnostic::error(
                        code,
                        span,
                        format!("unconnected terminal '{name}'"),
                    ));
                }
                if !nets.contains_key(name) && name != "0" && !name.eq_ignore_ascii_case("gnd") {
                    return Err(Diagnostic::error(
                        code,
                        span,
                        format!("undeclared terminal '{name}'"),
                    ));
                }
            }
            let node = map_node(name, parent_port_map, local_prefix);
            Ok(if typed && node.eq_ignore_ascii_case("gnd") {
                "0".into()
            } else {
                node
            })
        };
        let check_pair = |p: &str, n: &str, span: Span| -> Result<(), Diagnostic> {
            let discipline = |name: &str| nets.get(name)?.discipline;
            if let (Some((a, from)), Some((b, to))) = (discipline(p), discipline(n)) {
                self.disciplines
                    .check_branch_pair((p, a, from), (n, b, to), span)
                    .map_err(|mut d| {
                        d.message.push_str(&format!(" in instance '{hier_prefix}'"));
                        d
                    })?;
            }
            Ok(())
        };
        // Bare formals acquire their disciplines per instance. Check each
        // declaration once, even when none of its branch names are probed.
        let check_decl = |decl: &BranchDecl| {
            let positive = resolve(&decl.p, decl.spans.p)?;
            if let Some(n) = &decl.n {
                let span = decl.spans.n.unwrap_or(decl.spans.p);
                let negative = resolve(n, span)?;
                if positive != "0" && negative != "0" {
                    check_pair(&decl.p, n, span)?;
                }
            }
            Ok(())
        };
        let before_branches = self.diagnostics.len();
        for decl in &m.branches {
            if let Err(d) = check_decl(decl) {
                self.diagnostics.push(d);
            }
        }
        if self.diagnostics.len() != before_branches {
            return;
        }
        let analog_branch = |branch: &BranchAccess| {
            let binding = branch.binding(&module.branches);
            let decl = binding.map(|(decl, _)| decl);
            let (p, n, spans) = match decl {
                Some(d) => (&d.p, &d.n, &d.spans),
                None => (&branch.p, &branch.n, branch.spans.as_ref()),
            };
            let node = |name: &str, span: Span| -> Result<String, Diagnostic> {
                let node = resolve(name, span)?;
                if let Some(disc) = nets.get(name).and_then(|net| net.discipline) {
                    self.disciplines
                        .check_accessor(branch, decl, name, disc, true)?;
                }
                Ok(node)
            };
            let positive = node(p, spans.p)?;
            let negative = if let Some(n) = n {
                let span = spans.n.unwrap_or(branch.span);
                let negative = node(n, span)?;
                if decl.is_none() && positive != "0" && negative != "0" {
                    check_pair(p, n, span)?;
                }
                negative
            } else {
                "0".into()
            };
            Ok((positive, negative, binding.map(|(_, span)| span.start)))
        };

        // All blocks of an instance append their contributions contiguously.
        // Their starting offset identifies the instance even for repeated cells.
        let instance = self.typed.as_ref().map_or(0, |ir| ir.contributions().len());
        let instance_path = hier_prefix.split_once('.').map_or("", |(_, path)| path);
        let mut iteration_params = Parameters::new();
        let blocks = || {
            generate::items(
                &m.analog_blocks,
                &iterations,
                |b| &b.analog_blocks,
                |ab| ab.span,
            )
        };
        let persistent = if typed {
            crate::analog::event_variables(blocks().map(|(ab, _)| ab))
        } else {
            Default::default()
        };
        let slots = self
            .typed
            .as_mut()
            .map(|ir| ir.allocate_slots(&persistent))
            .unwrap_or_default();
        // All analog blocks (including generate iterations) in this module
        // share one unnamed branch per unoriented terminal pair.
        let mut unnamed = BTreeMap::new();
        // Preserve distinct formals even if the parent shorts them. Only
        // local ground aliases are interchangeable with the reference here.
        let local_terminal = |name: &str| {
            if module.ports.contains_key(name) {
                name.to_owned()
            } else {
                map_node(name, parent_port_map, "")
            }
        };
        for (ab, iteration) in blocks() {
            let mut scope = emit_scope.for_iteration(iteration, &mut iteration_params);
            let generated_prefix = iteration.map(|it| it.flat(flat_prefix));
            if let Some(prefix) = &generated_prefix {
                scope.instance = prefix;
            }
            let mut body = ab.body.clone();
            if let Err(d) = crate::analog::prepare(
                &persistent,
                &mut body,
                &module.variables,
                Some(scope.params),
                &mut self.remaining_generated,
                self.osdi.as_deref_mut(),
            ) {
                self.diagnostics.push(d);
                continue;
            }
            let result = if let Some(ir) = &mut self.typed {
                ir.lower_stmt(
                    &slots,
                    &body,
                    (instance, instance_path),
                    &analog_branch,
                    &self.typed_nodes,
                    scope,
                )
            } else {
                lower_stmt(
                    EmitScope {
                        noise: self.osdi.as_ref().map(|_| self.noise),
                        ..scope
                    },
                    &body,
                    &mut |access| {
                        let local_pair =
                            (!top && access.binding(&module.branches).is_none()).then(|| {
                                let p = local_terminal(&access.p);
                                let n = local_terminal(access.n.as_deref().unwrap_or("0"));
                                if p <= n {
                                    ((p, n), false)
                                } else {
                                    ((n, p), true)
                                }
                            });
                        let (p, n, name_offset) = analog_branch(access)?;
                        let mut reversed = false;
                        let name = if name_offset.is_some() {
                            Some(if top {
                                access.p.clone()
                            } else {
                                qualified(local_prefix, &access.p)
                            })
                        } else if p == n && access.kind == AccessKind::Voltage {
                            None
                        } else if let Some((pair, direction)) = local_pair {
                            let next = unnamed.len();
                            let (index, first) = unnamed.entry(pair).or_insert((next, direction));
                            reversed = direction != *first;
                            // '$b' cannot occur in an escaped path component.
                            Some(format!("{local_prefix}_$b{index}"))
                        } else {
                            None
                        };
                        Ok(ResolvedBranch::new(
                            &mut self.analog_ir.branches,
                            p,
                            n,
                            name,
                            reversed,
                        ))
                    },
                    self.ir_nodes,
                    &mut self.analog_ir.elements,
                )
            };
            if let Err(diag) = result {
                self.diagnostics.push(diag);
            }
        }

        // Collect all endpoints connected to each net in this module
        let mut net_endpoints: BTreeMap<String, Vec<NetEndpoint>> = BTreeMap::new();
        let mut unresolved_inouts = BTreeMap::new();
        // Viewed from inside this module, an input drives the local net
        // and an output receives it. Child directions already face the net.
        for port in &m.ports {
            if let Some(&id) = aliases.get(port.name.as_str()) {
                if port.dir == Some(PortDir::Inout) {
                    unresolved_inouts.insert(port.name.as_str(), id);
                }
                continue;
            }
            let net = nets[&port.name];
            if let Some(dir) = net.port_dir {
                net_endpoints
                    .entry(port.name.clone())
                    .or_default()
                    .push(NetEndpoint {
                        span: port.span,
                        net,
                        dir: dir.opposite(),
                    });
            }
        }

        let child_start = pending.len();
        for (inst, iteration) in generate::items(
            &m.instances,
            &iterations,
            |b| &b.instances,
            |inst| inst.span,
        ) {
            let Some(child) = self.modules.get(inst.module_name.as_str()) else {
                self.diagnostics.push(Diagnostic::error(
                    "VAMS-ELAB003",
                    inst.span,
                    format!(
                        "instance '{}' references unknown module '{}'",
                        inst.instance_name, inst.module_name
                    ),
                ));
                continue;
            };

            let Some(remaining) = self.remaining_instances.checked_sub(1) else {
                self.diagnostics.push(Diagnostic::error(
                    "VAMS-ELAB018",
                    inst.span,
                    format!(
                        "instance '{}' exceeds the expansion limit of {} module instances",
                        inst.instance_name,
                        generate::MAX_INSTANCES
                    ),
                ));
                // The design is already rejected. Do not visit the rest.
                pending.clear();
                return;
            };
            self.remaining_instances = remaining;

            let generated_hier = iteration.map(|it| it.hier(&hier_prefix));
            let parent_hier = generated_hier.as_deref().unwrap_or(&hier_prefix);
            let child_hier = format!("{parent_hier}.{}", inst.instance_name);
            let bindings = match inst.bind_ports(child, &child_hier) {
                Ok(bindings) => bindings,
                Err(errors) => {
                    self.diagnostics.extend(errors);
                    continue;
                }
            };
            let mut child_port_map = BTreeMap::new();
            let mut inherited = BTreeMap::new();
            let before_ports = self.diagnostics.len();
            let mut child_aliases = BTreeMap::new();
            for PortBinding {
                formal: pd,
                net: net_name,
                span,
            } in bindings
            {
                let Some(net_name) = net_name else {
                    self.check_open(pd, &child_hier, span);
                    continue;
                };
                let mapped_net = match resolve(net_name, span) {
                    Ok(node) => node,
                    Err(d) => {
                        self.diagnostics.push(d);
                        continue;
                    }
                };
                let mut net = nets.get(net_name).copied().unwrap_or_default();
                let expected = bit_width(pd.bit_range);
                let actual = bit_width(net.bit_range);
                if expected != actual && !pd.inherits_range(net) {
                    self.diagnostics.push(Diagnostic::error(
                        "VAMS-ELAB012",
                        span,
                        format!(
                            "port width mismatch on '{child_hier}.{}': expected {expected}, got {actual} from net '{net_name}'",
                            pd.name
                        ),
                    ));
                    continue;
                }
                if let Some(disc) = &pd.discipline {
                    let domain = self.disciplines.domain(disc);
                    if let Some((actual, location)) = net.discipline {
                        // Only electrical/discrete crossings have an automatic
                        // bridge. Do not erase a physical mismatch on binding.
                        let physical = domain == SignalDomain::OtherContinuous
                            || net.domain == SignalDomain::OtherContinuous
                            || (domain == SignalDomain::Electrical
                                && net.domain == SignalDomain::Electrical);
                        if physical && !self.disciplines.compatible(disc, actual) {
                            self.diagnostics.push(Diagnostic::error(
                                "VAMS-L002",
                                span,
                                format!(
                                    "discipline mismatch on '{child_hier}.{}': expected '{disc}' from {}, actual '{actual}' from {location}",
                                    pd.name, pd.discipline_location()
                                ),
                            ));
                            continue;
                        }
                    }
                    net.domain = domain;
                    net.discipline = Some((disc, pd.discipline_location()));
                }
                net.bit_range = pd.bit_range.or(net.bit_range);
                unresolved_inouts.remove(net_name);
                // Untyped aliases share a direction summary across the whole
                // connected subtree. Preserve the explicit return path of an
                // inout connected to a typed input.
                let typed_input = module
                    .ports
                    .get(net_name)
                    .is_some_and(|p| p.discipline.is_some() && p.dir == Some(PortDir::Input));
                if net.domain == SignalDomain::Logic
                    && pd.discipline.is_none()
                    && (pd.dir.is_none() || (pd.dir == Some(PortDir::Inout) && !typed_input))
                {
                    let id = aliases.entry(net_name).or_insert_with(|| {
                        self.logic_nets.push(Directions::default());
                        self.logic_nets.len() - 1
                    });
                    child_aliases.insert(pd.name.as_str(), *id);
                } else if let Some(dir) = pd.endpoint_dir() {
                    net_endpoints
                        .entry(net_name.to_string())
                        .or_default()
                        .push(NetEndpoint { span, net, dir });
                }
                inherited.insert(pd.name.clone(), net);
                child_port_map.insert(pd.name.clone(), mapped_net);
            }
            // Avoid secondary terminal errors from lowering a partially bound child.
            if self.diagnostics.len() != before_ports {
                continue;
            }

            // Actuals become localparam defaults in the flattened module.
            let scope = EmitScope {
                parameter_default: true,
                ..emit_scope.for_iteration(iteration, &mut iteration_params)
            };
            let mut overrides = BTreeMap::new();
            for (name, expr) in &inst.param_overrides {
                let Some(param) = child.params.get(name.as_str()) else {
                    self.diagnostics.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        expr.span(),
                        format!("unknown parameter override {name} on {child_hier}"),
                    ));
                    continue;
                };
                if param.local {
                    self.diagnostics.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        expr.span(),
                        format!("cannot override localparam {name} on {child_hier}"),
                    ));
                    continue;
                }
                let v = match fold_constant(expr, scope.params) {
                    Ok(v) => v,
                    Err(err) => {
                        self.diagnostics.push(err.diagnostic(
                            "VAMS-ELAB007",
                            format!("parameter override {name} must be constant"),
                        ));
                        continue;
                    }
                };
                let rendered = match scope.constant_operand(expr) {
                    Ok(expr) => expr,
                    Err(d) => {
                        self.diagnostics.push(d);
                        continue;
                    }
                };
                let actual = Override {
                    value: v,
                    expression: rendered,
                    span: expr.span(),
                    dependencies: generate::dependencies(
                        expr,
                        &param_bindings,
                        scope.genvar.as_slice(),
                    ),
                };
                if overrides.insert(name.clone(), actual).is_some() {
                    self.diagnostics.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        expr.span(),
                        format!("duplicate parameter override {name} on {child_hier}"),
                    ));
                }
            }
            let generated_prefix = iteration.map(|it| it.flat(flat_prefix));
            pending.push(ElabStep::Visit(Instance {
                module: child,
                hier_prefix: child_hier,
                flat_prefix: qualified(
                    generated_prefix.as_deref().unwrap_or(flat_prefix),
                    &inst.instance_name,
                ),
                port_map: child_port_map,
                nets: inherited,
                aliases: child_aliases,
                overrides,
            }));
        }

        // An untyped inout with no active child binding is itself an
        // endpoint. A receiver on another branch cannot rule out a driver.
        for id in unresolved_inouts.into_values() {
            self.logic_nets[id].add(PortDir::Inout);
        }

        let mut connections = Vec::new();
        for (net_name, endpoints) in net_endpoints {
            let declared = nets.get(&net_name);
            let alias = aliases.get(net_name.as_str()).copied();
            let mut electrical = Directions::default();
            let mut discrete = Directions::default();
            for ep in &endpoints {
                if ep.net.domain == SignalDomain::Electrical {
                    electrical.add(ep.dir);
                } else if ep.net.domain.is_discrete() {
                    discrete.add(ep.dir);
                    if let Some(id) = alias.filter(|_| ep.net.domain == SignalDomain::Logic) {
                        self.logic_nets[id].add(ep.dir);
                    }
                }
            }
            if !electrical.driver
                && !electrical.receiver
                && declared.is_none_or(|n| n.domain != SignalDomain::Electrical)
            {
                continue;
            }

            let discrete_eps: Vec<_> = endpoints
                .iter()
                .filter(|e| e.net.domain.is_discrete())
                .collect();
            // One bridge cannot implement several different discrete models.
            // Include internal declarations, which have no endpoint direction.
            let first = declared
                .filter(|n| n.domain.is_discrete())
                .or_else(|| discrete_eps.first().map(|e| &e.net));
            let Some(first) = first else { continue };
            if let Some(other) = discrete_eps.iter().find(|e| e.net.domain != first.domain) {
                let (a, a_span) = first.discipline.unwrap_or_default();
                let (b, b_span) = other.net.discipline.unwrap_or_default();
                let mut message = format!(
                    "conflicting discrete disciplines on {hier_prefix}.{net_name}: \
                     expected '{a}' from {a_span}, actual '{b}' from {b_span}"
                );
                if let Some(rules) = self.active_rules {
                    message.push_str(". ");
                    message.push_str(&rules.candidate_rules());
                }
                self.diagnostics
                    .push(Diagnostic::error("VAMS-L002", other.span, message));
                continue;
            }

            let bit_range = declared
                .and_then(|net| net.bit_range)
                .or_else(|| discrete_eps.iter().find_map(|e| e.net.bit_range))
                .map(|br| (br.msb, br.lsb));

            // The reference can be sensed at a boundary, but it is implicit
            // in Verilog-A and must never become a numeric module terminal.
            let node = map_node(&net_name, parent_port_map, flat_prefix);
            if node != "0" {
                self.boundary_nodes.insert(node);
            }
            let hier_path = format!("{hier_prefix}.{net_name}");
            let bnd_name = format!("auto_{}", qualified(flat_prefix, &net_name));
            connections.push(Crossing {
                net_name,
                hier_path,
                bnd_name,
                span: m.span,
                bit_range,
                discrete_dom: first.domain,
                electrical,
                discrete,
                alias,
                disciplines: declared
                    .into_iter()
                    .chain(endpoints.iter().map(|e| &e.net))
                    .filter_map(|n| Some((n.domain, n.discipline?.0)))
                    .collect(),
            });
        }
        if !connections.is_empty() {
            pending.push(ElabStep::Connections(connections));
        }
        // The stack pops the first child first, then its siblings, then the
        // current instance's connections. No Rust frame per hierarchy level.
        pending[child_start..].reverse();
    }

    fn resolve_crossing(
        &self,
        crossing: Crossing<'a>,
    ) -> Result<(Boundary, InsertedConnectModule), Diagnostic> {
        let Crossing {
            net_name,
            hier_path,
            bnd_name,
            span,
            bit_range,
            discrete_dom,
            electrical,
            discrete,
            alias,
            disciplines,
        } = crossing;
        let peers = alias.map_or(discrete, |id| self.logic_nets[id]);
        let (has_driver, has_receiver) = if peers.driver || peers.receiver {
            (peers.driver, peers.receiver)
        } else {
            // With no discrete endpoints infer direction from the electrical side.
            (electrical.receiver, electrical.driver)
        };

        let (direction, from_disc, to_disc) = match discrete_dom {
            SignalDomain::Wreal => (Direction::RealSense, "wreal", "electrical"),
            SignalDomain::Norton => {
                if has_driver && has_receiver {
                    (Direction::Bidir, "norton", "electrical")
                } else if has_driver {
                    (Direction::L2e, "norton", "electrical")
                } else {
                    (Direction::E2l, "electrical", "norton")
                }
            }
            SignalDomain::Logic => {
                // A logic input (including an untyped tap) can read the
                // local driver. It needs a return path only if the
                // electrical side can drive. Honor explicit inout ports.
                let can_return = electrical.driver || peers.inout;
                if has_driver && has_receiver && can_return {
                    (Direction::Bidir, "logic", "electrical")
                } else if has_driver {
                    (Direction::L2e, "logic", "electrical")
                } else {
                    (Direction::E2l, "electrical", "logic")
                }
            }
            _ => unreachable!("crossings require a discrete discipline"),
        };

        // A custom discipline qualifies its aliases' crossings too. Generic
        // rules still match the corresponding domain in declaration order.
        let matches_discipline = |rule: &str, domain: &str| {
            if canonical_discipline(rule) == domain {
                return true;
            }
            let expected = if domain == "electrical" {
                SignalDomain::Electrical
            } else {
                discrete_dom
            };
            disciplines.iter().any(|&(domain, name)| {
                domain == expected && self.disciplines.same_discipline(name, rule)
            })
        };
        let cm = self.resolve_connectmodule(direction, from_disc, to_disc, matches_discipline)?;
        let logic_model = if discrete_dom == SignalDomain::Logic {
            Some(
                LogicConnectModule::lower(
                    &cm.params,
                    cm.decl,
                    self.disciplines,
                    cm.rule_span.unwrap_or(span),
                )
                .map_err(|mut error| {
                    error.message.push_str(&format!(
                        " on {hier_path} ({}) for {from_disc} -> {to_disc}",
                        cm.name
                    ));
                    error
                })?,
            )
        } else {
            None
        };

        let coupling = match discrete_dom {
            SignalDomain::Wreal => Coupling::Sense,
            _ => self.opts.default_coupling,
        };

        let boundary = Boundary {
            name: bnd_name,
            hier_path: hier_path.clone(),
            direction,
            partition: 0,
            domain: self.opts.default_domain.clone(),
            coupling,
            bit_range,
            strength: None,
        };

        let inserted = InsertedConnectModule {
            instance_name: format!("__cm_{net_name}"),
            connectmodule: cm.name,
            logic_model,
            net_hier_path: hier_path,
            direction,
            from_discipline: from_disc.to_string(),
            to_discipline: to_disc.to_string(),
            coupling,
            params: cm
                .params
                .0
                .into_iter()
                .map(|(name, n)| (name, n.value))
                .collect(),
        };
        Ok((boundary, inserted))
    }

    fn resolve_connectmodule(
        &self,
        direction: Direction,
        from_disc: &str,
        to_disc: &str,
        matches_discipline: impl Fn(&str, &str) -> bool,
    ) -> Result<ResolvedConnectModule<'a>, Diagnostic> {
        // Check active connectrules first
        if let Some(cr) = self.active_rules {
            for rule in &cr.rules {
                if let ConnectRule::Connect {
                    module_name,
                    params,
                    from_discipline,
                    to_discipline,
                    span,
                    ..
                } = rule
                {
                    let forward = matches_discipline(from_discipline, from_disc)
                        && matches_discipline(to_discipline, to_disc);
                    let reverse = matches_discipline(from_discipline, to_disc)
                        && matches_discipline(to_discipline, from_disc);
                    let cm = self.connect_modules.get(module_name.as_str());
                    // A discipline pair alone cannot distinguish a driver
                    // from an inout bridge. Either order is valid for inout.
                    let bidirectional = cm.is_some_and(|cm| {
                        cm.decl
                            .bidirectional_by(from_disc, to_disc, &matches_discipline)
                    });
                    let matches = match direction {
                        Direction::Bidir => (forward || reverse) && bidirectional,
                        Direction::RealSense => forward,
                        Direction::L2e | Direction::E2l => forward && !bidirectional,
                    };
                    if matches {
                        return Ok(ResolvedConnectModule {
                            decl: cm.map(|c| c.decl),
                            name: module_name.clone(),
                            params: crate::connect::parameters(cm, params)?,
                            rule_span: Some(*span),
                        });
                    }
                }
            }
        }

        // Default built-in connectmodule fallback
        let default_name = match (direction, from_disc) {
            (Direction::L2e, "norton") => "N2E_passive",
            (Direction::E2l, _) if to_disc == "norton" => "E2N_passive",
            (Direction::Bidir, "norton") => "Bidir_norton",
            (Direction::RealSense, _) => "R2E_sense",
            (Direction::L2e, _) => "L2E_default",
            (Direction::E2l, _) => "E2L_default",
            (Direction::Bidir, _) => "Bidir_default",
        };
        let defaults = [
            ("vsup", 1.8),
            ("vthi", 1.2),
            ("vtlo", 0.6),
            ("tr", 100e-12),
            ("tf", 100e-12),
            ("rout", 50.),
            ("rz", 1e9),
        ];
        Ok(ResolvedConnectModule {
            decl: None,
            name: default_name.to_string(),
            params: crate::ParameterValues(
                defaults
                    .into_iter()
                    .map(|(k, v)| (k.into(), Number::from(v)))
                    .collect(),
            ),
            rule_span: None,
        })
    }
}

impl ModuleDecl {
    pub(crate) fn all_instances(&self) -> impl Iterator<Item = &InstanceDecl> {
        self.instances
            .iter()
            .chain(self.generate_loops.iter().flat_map(|b| &b.instances))
    }
}

// Walk only the selected hierarchy, before expanding any instances. Use an
// explicit stack so even a long cycle cannot exhaust the elaborator's stack.
fn check_instance_cycles(top: &ModuleDecl, modules: &Modules<'_>) -> Result<(), Diagnostic> {
    let mut visited = BTreeSet::from([top.name.as_str()]);
    let mut stack = vec![(top.name.as_str(), top.all_instances())];
    while let Some((_, instances)) = stack.last_mut() {
        let Some(inst) = instances.next() else {
            stack.pop();
            continue;
        };
        let Some(child) = modules.get(inst.module_name.as_str()) else {
            // Elaboration diagnoses unknown modules at the instance site.
            continue;
        };
        let name = child.decl.name.as_str();
        if visited.insert(name) {
            stack.push((name, child.decl.all_instances()));
        } else if let Some(start) = stack.iter().position(|&(ancestor, _)| ancestor == name) {
            let mut cycle: Vec<_> = stack[start..].iter().map(|&(name, _)| name).collect();
            cycle.push(name);
            return Err(Diagnostic::error(
                "VAMS-ELAB009",
                inst.span,
                format!(
                    "recursive module instantiation cycle at '{}': {}",
                    inst.instance_name,
                    cycle.join(" -> ")
                ),
            ));
        }
    }
    Ok(())
}

fn infer_top_module(
    modules: &Modules<'_>,
    instantiated: &BTreeSet<&str>,
) -> Result<String, Vec<Diagnostic>> {
    let roots: Vec<_> = modules
        .keys()
        .copied()
        .filter(|name| !instantiated.contains(name))
        .collect();
    match roots.as_slice() {
        [name] => Ok((*name).to_owned()),
        // With no root, retain the last declaration as the starting point
        // for the instance-cycle diagnostic.
        [] => modules
            .values()
            .max_by_key(|m| m.decl.span.start)
            .map(|m| m.decl.name.clone())
            .ok_or_else(|| {
                vec![Diagnostic::error(
                    "VAMS-ELAB001",
                    Span::default(),
                    "no module declarations found in source file",
                )]
            }),
        [first, ..] => Err(vec![Diagnostic::error(
            "VAMS-ELAB019",
            modules[first].decl.span,
            format!(
                "ambiguous top module: choose one of {} with --top MODULE",
                roots.join(", ")
            ),
        )]),
    }
}

/// Emits a canonical `ams.toml` string from an [`AmsManifest`] that round-trips cleanly through
/// [`AmsManifest::parse`] with an identical [`AmsManifest::content_hash`].
pub fn emit_ams_toml(manifest: &AmsManifest) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "[ams]");
    if let Some(ts) = manifest.tick_sec {
        let _ = writeln!(out, "tick_sec = {ts:e}");
    }
    let _ = writeln!(out, "loop_limit = {}", manifest.loop_limit);
    let a2d = match manifest.a2d_tick {
        A2dTick::Nearest => "nearest",
        A2dTick::Floor => "floor",
    };
    let _ = writeln!(out, "a2d_tick = \"{a2d}\"");
    if !manifest.indirect_producers.is_empty() {
        let list: Vec<String> = manifest
            .indirect_producers
            .iter()
            .map(ToString::to_string)
            .collect();
        let _ = writeln!(out, "indirect_producers = [{}]", list.join(", "));
    }

    for b in &manifest.boundaries {
        let _ = writeln!(out);
        let _ = writeln!(out, "[[boundary]]");
        let _ = writeln!(out, "name = \"{}\"", escape_toml(&b.name));
        let _ = writeln!(out, "hier_path = \"{}\"", escape_toml(&b.hier_path));
        let dir = match b.direction {
            Direction::L2e => "l2e",
            Direction::E2l => "e2l",
            Direction::Bidir => "bidir",
            Direction::RealSense => "real_sense",
        };
        let _ = writeln!(out, "direction = \"{dir}\"");
        let _ = writeln!(out, "partition = {}", b.partition);
        if let Some(dom) = &b.domain {
            let _ = writeln!(out, "domain = \"{}\"", escape_toml(dom));
        }
        let cpl = match b.coupling {
            Coupling::Sense => "sense",
            Coupling::Lumped => "lumped",
            Coupling::Pin4 => "pin4",
        };
        let _ = writeln!(out, "coupling = \"{cpl}\"");
        if let Some((msb, lsb)) = b.bit_range {
            let _ = writeln!(out, "bit_range = [{msb}, {lsb}]");
        }
        if let Some((s0, s1)) = b.strength {
            let _ = writeln!(out, "strength = [{s0}, {s1}]");
        }
    }
    out
}

fn escape_toml(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{compile_typed_vams, compile_typed_vams_for_circuit, compile_vams};

    fn port_errors(src: &str, typed_code: &str) -> Vec<Diagnostic> {
        let opts = ElaborateOptions::default();
        let errors = compile_vams(src, &opts).unwrap_err();
        let typed = compile_typed_vams(src, &opts).unwrap_err();
        assert_eq!(errors.len(), typed.len(), "{typed:?}");
        for (d, t) in errors.iter().zip(&typed) {
            assert_eq!(d.severity, Severity::Error);
            assert_eq!((t.severity, t.code), (Severity::Error, typed_code));
            assert_eq!(t.span, d.span);
            assert_eq!(t.message, d.message);
        }
        errors
    }

    fn check_binding_error(connections: &str, token: &str, reason: &str) {
        let src = format!(
            "module leaf(inout electrical p, n); endmodule
             module wrap(a, b); leaf u({connections}); endmodule
             module top(inout electrical x, y); wrap w(x, y); endmodule"
        );
        let errors = port_errors(&src, "VAMS-ELAB007");
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        let call = format!("leaf u({connections})");
        let start = src.find(&call).unwrap() + call.rfind(token).unwrap();
        assert_eq!(d.code, "VAMS-ELAB007");
        assert_eq!(d.span.start, start, "{d}");
        assert_eq!(d.span.end, start + token.len(), "{d}");
        assert!(
            d.message.contains(reason) && d.message.contains("top.w.u"),
            "{d}"
        );
    }

    #[test]
    fn duplicate_named_port_points_to_the_second_occurrence() {
        for connections in [".p(a), .p(b)", ".p(a), .p()", ".p(), .p(a)"] {
            check_binding_error(connections, "p", "duplicate port connection p");
        }
    }

    #[test]
    fn unknown_named_port_does_not_also_report_an_omission() {
        for connections in [".p(a), .typo(b)", ".p(a), .typo()"] {
            check_binding_error(connections, "typo", "unknown named port typo");
        }
    }

    #[test]
    fn mixed_connections_point_to_the_first_change_of_style() {
        for (connections, token) in [
            ("a, .n(b)", "n"),
            (".p(a), b", "b"),
            ("a, .p(b)", "p"),
            (", .n(b)", "n"),
            (".p(), b", "b"),
            (".p(a),,b", ","),
        ] {
            check_binding_error(connections, token, "mixed positional and named");
        }
    }

    #[test]
    fn excess_positional_connections_include_empty_slots() {
        check_binding_error("a, b, 0", "0", "extra positional port 3");
        check_binding_error("a, b, ", ")", "extra positional port 3");
    }

    #[test]
    fn inherited_branch_pairs_compare_actual_natures() {
        for (decl, probe) in [("branch (p,n) path;", "V(path)"), ("", "V(p,n)")] {
            let src = format!(
                "discipline pad; potential Voltage; flow Current; enddiscipline
                 discipline pin; potential Voltage; flow Current; enddiscipline
                 module leaf(p,n); {decl} analog I(p) <+ {probe}; endmodule
                 module top(input pad a, input pin b); leaf u(a,b); endmodule"
            );
            compile_vams(&src, &Default::default()).unwrap();
            compile_typed_vams(&src, &Default::default()).unwrap();
            let bad = src.replace("pin; potential Voltage", "pin; potential Flux");
            let errors = port_errors(&bad, "VAMS-L002");
            assert_eq!(errors.len(), 1);
            assert!(errors[0]
                .message
                .contains("mismatched disciplines 'pad' and 'pin'"));
            assert_eq!(&bad[errors[0].span.start..errors[0].span.end], "n");
        }
    }

    #[test]
    fn invalid_delay_bounds_precede_native_arity_errors() {
        for (bounds, token) in [("2n, 1n", "2n"), ("V(p), -1n", "-"), ("1n, 1/0", "/")] {
            let src = format!(
                "module m(input electrical p); analog I(p) <+ absdelay(V(p), {bounds}); endmodule"
            );
            let errors = port_errors(&src, "VAMS-TYPE001");
            assert_eq!(errors.len(), 1);
            assert!(errors[0].message.contains("maxdelay"));
            assert_eq!(&src[errors[0].span.start..errors[0].span.end], token);
        }
    }

    #[test]
    fn invalid_event_inputs_use_instance_values_before_backend_errors() {
        for (event, value, token, reason) in [
            ("timer(t, 1n)", "-1n", "t", "timer start"),
            ("timer(1/t)", "0", "/", "timer start"),
            ("cross(sqrt(t), 1)", "-1", "sqrt", "cross expression"),
            ("above(sqrt(t))", "-1", "sqrt", "above expression"),
        ] {
            let src = format!(
                "module leaf #(parameter real t=1)(); analog begin @({event}) ; end endmodule
                 module top; leaf #(.t({value})) u(); endmodule"
            );
            let errors = port_errors(&src, "VAMS-ELAB007");
            assert_eq!(errors.len(), 1);
            let d = &errors[0];
            assert_eq!(d.code, "VAMS-ELAB007");
            assert_eq!(
                d.span.start,
                src.find(event).unwrap() + event.rfind(token).unwrap()
            );
            assert!(d.message.contains(reason), "{d}");
        }
    }

    #[test]
    fn port_binding_rejects_incompatible_continuous_domains() {
        for binding in [
            "potential Temperature; flow Power;",
            "potential Voltage; flow Charge;",
        ] {
            let src = format!(
                "discipline pin; potential Voltage; flow Current; enddiscipline
                 discipline other; {binding} enddiscipline
                 module leaf(input pin x); endmodule
                 module top(input other y); leaf u(y); endmodule"
            );
            let errors = port_errors(&src, "VAMS-L002");
            assert_eq!(errors.len(), 1);
            assert_eq!(errors[0].code, "VAMS-L002");
            assert_eq!(errors[0].span.start, src.rfind('y').unwrap());
            for detail in ["top.u.x", "expected 'pin'", "actual 'other'"] {
                assert!(errors[0].message.contains(detail));
            }
        }
    }

    #[test]
    fn hierarchical_bindings_preserve_positional_order_and_named_reordering() {
        let src = "module leaf(inout electrical p, n); analog I(p,n) <+ 1; endmodule
            module wrap(a, b);
                leaf positional(a, b);
                leaf named(.n(a), .p(b));
            endmodule
            module top(inout electrical x, y); wrap w(.b(x), .a(y)); endmodule";
        let opts = ElaborateOptions::default();
        let ir = compile_vams(src, &opts).unwrap().analog_ir;
        let typed = compile_typed_vams(src, &opts).unwrap();
        assert_eq!(ir.elements.len(), 2);
        assert_eq!(typed.contributions().len(), 2);
        for (i, (positive, negative)) in [("y", "x"), ("x", "y")].into_iter().enumerate() {
            assert!(
                matches!(&ir.elements[i], crate::AnalogElement::CurrentSource { p, n, .. }
                if p == positive && n == negative)
            );
            let branch = &typed.contributions()[i];
            assert_eq!(typed.nodes()[branch.positive.unwrap()], positive);
            assert_eq!(typed.nodes()[branch.negative.unwrap()], negative);
        }
    }

    #[test]
    fn width_mismatches_point_to_named_and_positional_connections() {
        let src = "module leaf(input electrical [0:3] data, output logic flag); endmodule
            module top(input logic [7:0] bus, output logic bit_out);
                leaf named(.flag(bit_out), .data(bus));
                leaf positional(bit_out, bus);
            endmodule";
        let errors = port_errors(src, "VAMS-ELAB012");
        assert_eq!(errors.len(), 3, "{errors:?}");
        for (d, (token, port, widths)) in errors.iter().zip([
            (
                "data(bus)",
                "top.named.data",
                "expected 4, got 8 from net 'bus'",
            ),
            (
                "bit_out, bus",
                "top.positional.data",
                "expected 4, got 1 from net 'bit_out'",
            ),
            (
                "bus);",
                "top.positional.flag",
                "expected 1, got 8 from net 'bus'",
            ),
        ]) {
            assert_eq!(d.code, "VAMS-ELAB012");
            assert_eq!(d.span.start, src.find(token).unwrap());
            assert!(
                d.message.contains(port) && d.message.contains(widths),
                "{d}"
            );
        }
    }

    #[test]
    fn explicit_range_checks_inherited_bus_width_per_instance() {
        let src = "module leaf(p); input p; logic [4:7] p; endmodule
            module wrap(x); leaf u(x); endmodule
            module top(input logic [3:0] a, input logic [4294967295:0] b);
                wrap good(a); wrap bad(b);
            endmodule";
        let errors = port_errors(src, "VAMS-ELAB012");
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        assert_eq!(d.code, "VAMS-ELAB012");
        assert!(d.message.contains("top.bad.u.p"), "{d}");
        assert!(d.message.contains("expected 4, got 4294967296"), "{d}");
    }

    #[test]
    fn omitted_discipline_ports_are_reported_once_even_when_unused() {
        let src = "discipline pin; potential Voltage; enddiscipline
            module leaf(p, refpin, spare); inout p, refpin; pin p, refpin;
                analog I(p) <+ 1;
            endmodule
            module top(input pin a);
                leaf named(.refpin(a));
                leaf short(a);
            endmodule";
        let errors = port_errors(src, "VAMS-TYPE001");
        assert_eq!(errors.len(), 2, "{errors:?}");
        for (d, (site, port)) in errors.iter().zip([
            ("leaf named", "top.named.p"),
            ("leaf short", "top.short.refpin"),
        ]) {
            assert_eq!(d.code, "VAMS-ELAB013");
            assert_eq!(d.span.start, src.find(site).unwrap());
            assert!(
                d.message.contains(port) && d.message.contains("discipline 'pin'"),
                "{d}"
            );
        }
    }

    #[test]
    fn explicit_opens_keep_their_positions_and_source_spans() {
        let src = "module leaf(input logic a, inout electrical gnd, output logic b); endmodule
            module top(input logic x, output logic y);
                leaf named(.a(x), .gnd(), .b(y));
                leaf positional(x,,y);
                leaf trailing(x,0,);
            endmodule";
        let errors = port_errors(src, "VAMS-TYPE001");
        assert_eq!(errors.len(), 3, "{errors:?}");
        for (d, (token, port, discipline)) in errors.iter().zip([
            ("gnd()", "top.named.gnd", "electrical"),
            (",y)", "top.positional.gnd", "electrical"),
            (");", "top.trailing.b", "logic"),
        ]) {
            assert_eq!(d.code, "VAMS-ELAB013");
            assert_eq!(d.span.start, src.rfind(token).unwrap());
            assert!(
                d.message.contains(port) && d.message.contains(discipline),
                "{d}"
            );
        }
    }

    #[test]
    fn open_untyped_formal_points_to_the_terminal_in_the_branch() {
        let src = "module leaf(p, gnd);
  analog I(p) <+ V(p, /* return */ gnd);
endmodule
module top(inout electrical a); leaf u(a); endmodule";
        let errors = port_errors(src, "VAMS-TYPE001");
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        let start = src.rfind("gnd").unwrap();
        assert_eq!(d.span, Span::new(2, 36, start, start + 3));
        assert_eq!(d.code, "VAMS-ELAB007");
        assert_eq!(d.message, "unconnected terminal 'gnd'");
    }

    #[test]
    fn omitted_ground_formal_keeps_the_typed_terminal_diagnostic() {
        let src = "module leaf(inout electrical p, gnd);
                ground gnd;
                analog I(p,gnd) <+ V(p,gnd);
            endmodule
            module top(inout electrical rail); leaf u(.p(rail)); endmodule";
        let errors = compile_typed_vams_for_circuit(src, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        assert_eq!(d.code, "VAMS-TYPE001");
        assert_eq!(d.span.start, src.find("leaf u").unwrap());
        assert!(
            d.message.contains("top.u.gnd") && d.message.contains("electrical"),
            "{d}"
        );
    }

    #[test]
    fn equal_widths_ground_and_unused_untyped_ports_are_valid() {
        let src = "module leaf(a, b, gnd, spare);
                input logic [0:3] a; output logic [7:7] b; inout electrical gnd;
            endmodule
            module top(input logic [6:3] data, output logic flag);
                leaf u(data,flag,0);
            endmodule";
        compile_vams(src, &Default::default()).unwrap();
        compile_typed_vams(src, &Default::default()).unwrap();
    }
}
