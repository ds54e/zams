//! Elaborator, Automatic Domain Inference, Connectmodule Insertion Engine, and `ams.toml` emitter.

mod generate;
#[cfg(test)]
mod symbol_tests;

use crate::ast::*;
use crate::connect::{canonical_discipline, LogicConnectModule};
use crate::ir::{
    eval_with_params, lower_stmt, map_node, path_component, qualified, AnalogIr, EmitScope,
    ResolvedBranch,
};
use crate::lint::{
    lint_source_inner, ConnectModules, LintConfig, LintOutput, ModuleSymbols, Modules,
    NON_ELECTRICAL_DISCIPLINES,
};
use crate::typed::constant::{fold_constant, Number, Parameters};
use crate::typed::{NodeIndex, TypedAnalogIr};
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};
use std::fmt::Write as _;
use zams_api::{A2dTick, AmsManifest, Boundary, Coupling, Direction};

/// Options controlling elaboration.
#[derive(Clone, Debug)]
pub struct ElaborateOptions {
    /// Optional explicit top module name. If `None`, the last non-instantiated module is chosen.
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

    /// Whether a terminal can be used for electrical branch access.
    pub fn is_electrical(&self, name: &str) -> bool {
        self.domain(name) == SignalDomain::Electrical
    }

    pub(crate) fn check_accessor(
        &self,
        branch: &BranchAccess,
        declaration: Option<&BranchDecl>,
        terminal: &str,
        disc: &str,
        resolved: bool,
    ) -> Result<(), Diagnostic> {
        let accessor = branch.kind.accessor();
        let mismatch = |reason: &str| {
            Diagnostic::error(
                "VAMS-L002",
                branch.span,
                format!(
                    "branch accessor {accessor} is incompatible with terminal '{terminal}' \
                     of discipline '{disc}': {reason}"
                ),
            )
        };
        if !self.is_electrical(disc) {
            return Err(mismatch("an electrical terminal is required"));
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
/// hierarchy, counting each empty iteration as one item.
pub fn elaborate(
    file: &SourceFile,
    opts: &ElaborateOptions,
) -> Result<ElaborationOutput, Vec<Diagnostic>> {
    elaborate_inner(file, opts, None)
}

pub(crate) fn elaborate_inner(
    file: &SourceFile,
    opts: &ElaborateOptions,
    typed: Option<&mut TypedAnalogIr>,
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
        connect_modules,
    } = lint_source_inner(
        file,
        lint,
        terminal_code(typed.is_some()),
        opts.top_module.as_deref(),
    );
    if diagnostics.iter().any(|d| d.severity == Severity::Error) {
        return Err(diagnostics);
    }

    let mut nature_tolerances = BTreeMap::new();
    let disciplines = file.disciplines();
    let mut active_rules = None;
    let mut module_order: Vec<String> = Vec::new();

    for item in &file.items {
        match item {
            TopItem::Discipline(_) | TopItem::ConnectModule(_) => {}
            TopItem::ConnectRules(cr) => {
                // Visit declarations in source order. An explicit selector
                // takes precedence over the first-declared default.
                if active_rules.is_none()
                    && opts
                        .connectrules
                        .as_ref()
                        .is_none_or(|name| name == &cr.name)
                {
                    active_rules = Some(cr);
                }
            }
            TopItem::Module(m) => {
                module_order.push(m.name.clone());
            }
            TopItem::Nature(n) => {
                nature_tolerances.insert(n.name.clone(), n.abstol);
            }
        }
    }

    if let Some(name) = &opts.connectrules {
        if active_rules.is_none() {
            return Err(vec![Diagnostic::error(
                "VAMS-ELAB010",
                Span::default(),
                format!("connectrules '{name}' not found"),
            )]);
        }
    }

    let top_name = match &opts.top_module {
        Some(name) => name.clone(),
        None => infer_top_module(&modules, &module_order).ok_or_else(|| {
            vec![Diagnostic::error(
                "VAMS-ELAB001",
                Span::default(),
                "no module declarations found in source file",
            )]
        })?,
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

    let mut ctx = ElabContext {
        typed,
        typed_nodes: NodeIndex::default(),
        remaining_generated: generate::MAX_GENERATED_ITEMS,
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
    let mut pending = vec![ElabStep::Visit(Instance {
        module: top_symbols,
        hier_prefix: top_name.clone(),
        flat_prefix: prefix,
        port_map: top_net_map,
        nets: BTreeMap::new(),
        overrides: BTreeMap::new(),
    })];
    while let Some(step) = pending.pop() {
        match step {
            ElabStep::Visit(instance) => ctx.elaborate_module(instance, &mut pending),
            ElabStep::Connections(pairs) => {
                for (mut boundary, cm) in pairs {
                    boundary.partition = boundaries.len() as u32;
                    boundaries.push(boundary);
                    inserted_connectmodules.push(cm);
                }
            }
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
    discipline: Option<&'a str>,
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

struct Instance<'a> {
    module: &'a ModuleSymbols<'a>,
    hier_prefix: String,
    flat_prefix: String,
    port_map: BTreeMap<String, String>,
    nets: BTreeMap<String, NetType<'a>>,
    overrides: BTreeMap<String, (Number, String, Span)>,
}

// Parameters and analog contributions follow preorder. Publish the local
// boundaries after all children so their partition numbers retain postorder.
enum ElabStep<'a> {
    Visit(Instance<'a>),
    Connections(Vec<(Boundary, InsertedConnectModule)>),
}

struct ElabContext<'a> {
    typed: Option<&'a mut TypedAnalogIr>,
    typed_nodes: NodeIndex,
    remaining_generated: i64,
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
            overrides,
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
        let nature_tolerances = self.nature_tolerances;
        for p in &m.params {
            let override_value = overrides.get(&p.name);
            let resolved = match override_value {
                Some((value, _, span)) => {
                    crate::typed::constant::check_constant(&p.default, &mod_params)
                        .map_err(|bad| {
                            bad.diagnostic(
                                "VAMS-ELAB007",
                                format!("cannot resolve default for parameter '{}'", p.name),
                            )
                        })
                        .and_then(|()| value.declared(p.ty.as_deref(), &p.name, *span))
                }
                None => p.resolve_default(&mod_params, self.typed.is_some()),
            };
            let number = match resolved {
                Ok(value) => value,
                Err(d) => {
                    self.diagnostics.push(d);
                    continue;
                }
            };
            let override_span = override_value.map(|(_, _, span)| *span);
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
                let keyword = if top && !p.local {
                    "parameter"
                } else {
                    "localparam"
                };
                let ty = match number.kind {
                    NumericKind::Integer => "integer",
                    NumericKind::Real => "real",
                };
                // Instance overrides refer to the caller's parameters,
                // while defaults refer to earlier declarations here.
                let scope = EmitScope {
                    conditional: false,
                    active: true,
                    prefix: local_prefix,
                    instance: local_prefix,
                    genvar: None,
                    params: &mod_params,
                    nature_tolerances,
                };
                let default = match override_value {
                    Some((_, expr, _)) => Ok(expr.clone()),
                    None => scope.constant(&p.default),
                };
                match default.and_then(|expr| {
                    let constraints = p.render_constraints(|e| scope.constant(e))?;
                    Ok(format!("{keyword} {ty} {name} = {expr}{constraints};"))
                }) {
                    Ok(declaration) => self.analog_ir.parameter_declarations.push(declaration),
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
                net.discipline = Some(disc);
                net.domain = self.disciplines.domain(disc);
            }
            net.inherited_range = port.bit_range.is_none() && net.bit_range.is_some();
            net.bit_range = port.bit_range.or(net.bit_range);
        }
        for n in &m.nets {
            let domain = self.disciplines.domain(&n.discipline);
            for name in &n.names {
                let net = nets.entry(name.clone()).or_default();
                net.discipline = Some(&n.discipline);
                net.domain = domain;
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
        let emit_scope = EmitScope {
            conditional: false,
            active: true,
            prefix: local_prefix,
            instance: local_prefix,
            genvar: None,
            params: &mod_params,
            nature_tolerances,
        };
        let typed = self.typed.is_some();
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
            let p = node(p, spans.p)?;
            let n = match n {
                Some(n) => node(n, spans.n.unwrap_or(branch.span))?,
                None => "0".into(),
            };
            Ok((p, n, binding.map(|(_, span)| span.start)))
        };

        // All blocks of an instance append their contributions contiguously.
        // Their starting offset identifies the instance even for repeated cells.
        let instance = self.typed.as_ref().map_or(0, |ir| ir.contributions().len());
        let mut iteration_params = Parameters::new();
        for (ab, iteration) in generate::items(
            &m.analog_blocks,
            &iterations,
            |b| &b.analog_blocks,
            |ab| ab.span,
        ) {
            let mut scope = emit_scope.for_iteration(iteration, &mut iteration_params);
            let generated_prefix = iteration.map(|it| it.flat(flat_prefix));
            if let Some(prefix) = &generated_prefix {
                scope.instance = prefix;
            }
            let result = if let Some(ir) = &mut self.typed {
                ir.lower_stmt(
                    &ab.body,
                    instance,
                    &analog_branch,
                    &self.typed_nodes,
                    scope.params,
                    self.nature_tolerances,
                )
            } else {
                lower_stmt(
                    scope,
                    &ab.body,
                    &mut |access| {
                        let (p, n, name_offset) = analog_branch(access)?;
                        let name = name_offset.map(|_| {
                            // A module-level branch is shared across generated
                            // statements, but distinct in each flattened instance.
                            let name = if top {
                                access.p.clone()
                            } else {
                                qualified(local_prefix, &access.p)
                            };
                            self.analog_ir
                                .branches
                                .entry(name.clone())
                                .or_insert_with(|| (p.clone(), n.clone()));
                            name
                        });
                        Ok(ResolvedBranch { p, n, name })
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
        // Viewed from inside this module, an input drives the local net
        // and an output receives it. Child directions already face the net.
        for port in &m.ports {
            let net = nets[&port.name];
            let Some(dir) = net.port_dir else {
                continue;
            };
            let dir = match dir {
                PortDir::Input => PortDir::Output,
                PortDir::Output => PortDir::Input,
                PortDir::Inout => PortDir::Inout,
            };
            net_endpoints
                .entry(port.name.clone())
                .or_default()
                .push(NetEndpoint {
                    span: port.span,
                    net,
                    dir,
                });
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
                    net.domain = self.disciplines.domain(disc);
                    net.discipline = Some(disc);
                }
                net.bit_range = pd.bit_range.or(net.bit_range);
                inherited.insert(pd.name.clone(), net);
                // Passing a net through an alias adds no local driver or load.
                if let Some(dir) = pd.endpoint_dir() {
                    net_endpoints
                        .entry(net_name.to_string())
                        .or_default()
                        .push(NetEndpoint { span, net, dir });
                }
                child_port_map.insert(pd.name.clone(), mapped_net);
            }
            // Avoid secondary terminal errors from lowering a partially bound child.
            if self.diagnostics.len() != before_ports {
                continue;
            }

            let scope = emit_scope.for_iteration(iteration, &mut iteration_params);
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
                let rendered = match scope.constant(expr) {
                    Ok(expr) => expr,
                    Err(d) => {
                        self.diagnostics.push(d);
                        continue;
                    }
                };
                if overrides
                    .insert(name.clone(), (v, rendered, expr.span()))
                    .is_some()
                {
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
                overrides,
            }));
        }

        let mut connections = Vec::new();
        // Inspect each net for mixed-signal boundaries and auto-insert connectmodules
        for (net_name, endpoints) in &net_endpoints {
            let declared = nets.get(net_name);
            let declared_dom = declared.map_or(SignalDomain::Unknown, |net| net.domain);
            let mut electrical = endpoints
                .iter()
                .filter(|e| e.net.domain == SignalDomain::Electrical);
            let electrical_driver = electrical.clone().any(|e| e.dir != PortDir::Input);
            let electrical_load = electrical.any(|e| e.dir != PortDir::Output);
            if declared_dom != SignalDomain::Electrical && !electrical_driver && !electrical_load {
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
                let a = first.discipline.unwrap_or_default();
                let b = other.net.discipline.unwrap_or_default();
                self.diagnostics.push(Diagnostic::error(
                    "VAMS-L002",
                    other.span,
                    format!("conflicting discrete disciplines '{a}' and '{b}' on {hier_prefix}.{net_name}"),
                ));
                continue;
            }

            let discrete_dom = first.domain;
            let (has_driver, has_receiver) = if discrete_eps.is_empty() {
                // Infer the bridge direction from the electrical loads and drivers.
                (electrical_load, electrical_driver)
            } else {
                (
                    discrete_eps.iter().any(|e| e.dir != PortDir::Input),
                    discrete_eps.iter().any(|e| e.dir != PortDir::Output),
                )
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
                    let can_return =
                        electrical_driver || discrete_eps.iter().any(|e| e.dir == PortDir::Inout);
                    if has_driver && has_receiver && can_return {
                        (Direction::Bidir, "logic", "electrical")
                    } else if has_driver {
                        (Direction::L2e, "logic", "electrical")
                    } else {
                        (Direction::E2l, "electrical", "logic")
                    }
                }
                _ => continue,
            };

            // A custom discipline qualifies only its own crossings. Generic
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
                declared
                    .into_iter()
                    .chain(endpoints.iter().map(|e| &e.net))
                    .any(|net| net.domain == expected && net.discipline == Some(rule))
            };
            let (cm_name, cm_params) =
                match self.resolve_connectmodule(direction, from_disc, to_disc, matches_discipline)
                {
                    Ok(resolved) => resolved,
                    Err(d) => {
                        self.diagnostics.push(d);
                        continue;
                    }
                };

            let logic_model = if discrete_dom == SignalDomain::Logic {
                let Some(model) = LogicConnectModule::from_params(&cm_params) else {
                    self.diagnostics.push(Diagnostic::error("VAMS-L004", m.span,
                        format!("invalid resolved supply, thresholds or resistance on {hier_prefix}.{net_name} ({cm_name})")));
                    continue;
                };
                Some(model)
            } else {
                None
            };

            let coupling = match discrete_dom {
                SignalDomain::Wreal => Coupling::Sense,
                _ => self.opts.default_coupling,
            };

            let bit_range = declared
                .and_then(|net| net.bit_range)
                .or_else(|| discrete_eps.iter().find_map(|e| e.net.bit_range))
                .map(|br| (br.msb, br.lsb));

            // The reference can be sensed at a boundary, but it is implicit
            // in Verilog-A and must never become a numeric module terminal.
            let node = map_node(net_name, parent_port_map, flat_prefix);
            if node != "0" {
                self.boundary_nodes.insert(node);
            }
            let hier_path = format!("{hier_prefix}.{net_name}");
            let bnd_name = format!("auto_{}", qualified(flat_prefix, net_name));
            let boundary = Boundary {
                name: bnd_name.clone(),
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
                connectmodule: cm_name,
                logic_model,
                net_hier_path: hier_path,
                direction,
                from_discipline: from_disc.to_string(),
                to_discipline: to_disc.to_string(),
                coupling,
                params: cm_params,
            };
            connections.push((boundary, inserted));
        }
        if !connections.is_empty() {
            pending.push(ElabStep::Connections(connections));
        }
        // The stack pops the first child first, then its siblings, then the
        // current instance's connections. No Rust frame per hierarchy level.
        pending[child_start..].reverse();
    }

    fn resolve_connectmodule(
        &self,
        direction: Direction,
        from_disc: &str,
        to_disc: &str,
        matches_discipline: impl Fn(&str, &str) -> bool,
    ) -> Result<(String, BTreeMap<String, f64>), Diagnostic> {
        // Check active connectrules first
        if let Some(cr) = self.active_rules {
            for rule in &cr.rules {
                if let ConnectRule::Connect {
                    module_name,
                    params,
                    from_discipline,
                    to_discipline,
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
                        let merged = crate::connect::parameters(cm, params)?;
                        return Ok((module_name.clone(), merged));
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
        let mut defaults = BTreeMap::new();
        defaults.insert("vsup".into(), 1.8);
        defaults.insert("vthi".into(), 1.2);
        defaults.insert("vtlo".into(), 0.6);
        defaults.insert("tr".into(), 100e-12);
        defaults.insert("tf".into(), 100e-12);
        defaults.insert("rout".into(), 50.0);
        defaults.insert("rz".into(), 1e9);
        Ok((default_name.to_string(), defaults))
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

fn infer_top_module(modules: &Modules<'_>, order: &[String]) -> Option<String> {
    let mut instantiated = BTreeSet::new();
    for m in modules.values() {
        for inst in m.decl.all_instances() {
            instantiated.insert(inst.module_name.as_str());
        }
    }
    for name in order.iter().rev() {
        if !instantiated.contains(name.as_str()) {
            return Some(name.clone());
        }
    }
    order.last().cloned()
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
