//! Elaborator, Automatic Domain Inference, Connectmodule Insertion Engine, and `ams.toml` emitter.

use crate::ast::*;
use crate::connect::{canonical_discipline, LogicConnectModule};
use crate::ir::{
    eval_with_params, lower_stmt, map_node, path_component, qualified, AnalogIr, EmitScope,
};
use crate::lint::{lint_source, LintConfig};
use crate::typed::constant::{fold_constant, Number, Parameters};
use crate::typed::TypedAnalogIr;
use std::collections::{BTreeMap, BTreeSet};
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
    Logic,
    Norton,
    Wreal,
    #[default]
    Unknown,
}

impl SignalDomain {
    fn from_discipline(disc: &str, custom: &BTreeMap<String, DomainKind>) -> Self {
        match canonical_discipline(disc) {
            "electrical" => Self::Electrical,
            "logic" => Self::Logic,
            "norton" => Self::Norton,
            "wreal" => Self::Wreal,
            other => match custom.get(other) {
                Some(DomainKind::Continuous) => Self::Electrical,
                Some(DomainKind::Discrete) => Self::Logic,
                None => Self::Unknown,
            },
        }
    }
}

/// Elaborates a parsed [`SourceFile`], automatically inserting connectmodules across mixed-signal
/// boundaries and generating [`AmsManifest`], canonical `ams.toml`, and lowered [`AnalogIr`].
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
    let mut diagnostics = lint_source(file, lint);
    if diagnostics.iter().any(|d| d.severity == Severity::Error) {
        return Err(diagnostics);
    }

    let mut nature_tolerances = BTreeMap::new();
    let mut custom_domains: BTreeMap<String, DomainKind> = BTreeMap::new();
    let mut active_rules = None;
    let mut connect_modules: BTreeMap<String, &ConnectModuleDecl> = BTreeMap::new();
    let mut modules: BTreeMap<String, &ModuleDecl> = BTreeMap::new();
    let mut module_order: Vec<String> = Vec::new();

    for item in &file.items {
        match item {
            TopItem::Discipline(d) => {
                if let Some(dom) = d.domain {
                    custom_domains.insert(d.name.clone(), dom);
                } else if d.potential.is_some() || d.flow.is_some() {
                    // A nature binding implies a continuous discipline when
                    // the declaration omits its domain.
                    custom_domains.insert(d.name.clone(), DomainKind::Continuous);
                }
            }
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
            TopItem::ConnectModule(cm) => {
                connect_modules.insert(cm.name.clone(), cm);
            }
            TopItem::Module(m) => {
                if let Some(first) = modules.insert(m.name.clone(), m) {
                    return Err(vec![Diagnostic::error(
                        "VAMS-ELAB011",
                        m.span,
                        format!(
                            "duplicate module '{}' (first defined at line {})",
                            m.name, first.span.line
                        ),
                    )]);
                }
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

    let Some(top_mod) = modules.get(&top_name).copied() else {
        return Err(vec![Diagnostic::error(
            "VAMS-ELAB002",
            Span::default(),
            format!("top module '{top_name}' not found"),
        )]);
    };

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
        modules: &modules,
        custom_domains: &custom_domains,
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
        .any(|n| n.strip_prefix(&prefix).is_some_and(|s| s.starts_with('_')))
    {
        prefix.push('$');
    }
    let mut pending = vec![ElabStep::Visit(Instance {
        module: top_mod,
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

    if diagnostics.iter().any(|d| d.severity == Severity::Error) {
        return Err(diagnostics);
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
            || port.discipline.as_deref().is_some_and(|d| {
                SignalDomain::from_discipline(d, &custom_domains) == SignalDomain::Electrical
            })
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

pub(crate) type NodeResolver<'a> = dyn Fn(&str, Span) -> Result<String, Diagnostic> + 'a;

impl BranchAccess {
    pub(crate) fn resolved_nodes(
        &self,
        resolve: &NodeResolver<'_>,
    ) -> Result<(String, String), Diagnostic> {
        let p = resolve(&self.p, self.span)?;
        let n = match &self.n {
            Some(n) => resolve(n, self.span)?,
            None => "0".into(),
        };
        Ok((p, n))
    }
}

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
    port_dir: Option<PortDir>,
}

// A bare wrapper formal forwards its actual's type and direction. A
// discipline declaration without a direction retains the inout default.
fn endpoint_dir(port: &PortDecl) -> Option<PortDir> {
    port.dir
        .or_else(|| port.discipline.as_ref().map(|_| PortDir::Inout))
}

struct NetEndpoint<'a> {
    net: NetType<'a>,
    dir: PortDir,
}

struct Instance<'a> {
    module: &'a ModuleDecl,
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
    modules: &'a BTreeMap<String, &'a ModuleDecl>,
    custom_domains: &'a BTreeMap<String, DomainKind>,
    nature_tolerances: &'a BTreeMap<String, Option<f64>>,
    active_rules: Option<&'a ConnectRulesDecl>,
    connect_modules: &'a BTreeMap<String, &'a ConnectModuleDecl>,
    opts: &'a ElaborateOptions,
    ir_nodes: &'a mut BTreeSet<String>,
    boundary_nodes: &'a mut BTreeSet<String>,
    analog_ir: &'a mut AnalogIr,
    diagnostics: &'a mut Vec<Diagnostic>,
}

impl<'a> ElabContext<'a> {
    fn elaborate_module(&mut self, instance: Instance<'a>, pending: &mut Vec<ElabStep<'a>>) {
        let Instance {
            module: m,
            hier_prefix,
            flat_prefix,
            mut port_map,
            mut nets,
            overrides,
        } = instance;
        let flat_prefix = flat_prefix.as_str();
        let top = hier_prefix == m.name;
        let local_prefix = if top { "" } else { flat_prefix };
        // A child formal must follow its actual, even when declared ground.
        // At the top level an explicit ground declaration defines the reference.
        for net in &m.nets {
            for name in &net.names {
                if (net.ground || name.eq_ignore_ascii_case("gnd"))
                    && ((top && net.ground) || !m.ports.iter().any(|p| p.name == *name))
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
            let (number, span) = match overrides.get(&p.name) {
                Some((value, _, span)) => (*value, *span),
                None => match fold_constant(&p.default, &mod_params) {
                    Ok(value) => (value, p.default.span()),
                    Err(span) if p.ty.as_deref() == Some("integer") => {
                        self.diagnostics.push(Diagnostic::error(
                            "VAMS-ELAB007",
                            span,
                            format!(
                                "integer parameter '{}' requires an exact 32-bit integer",
                                p.name
                            ),
                        ));
                        continue;
                    }
                    Err(span) => {
                        self.diagnostics.push(Diagnostic::error(
                            if self.typed.is_some() {
                                "VAMS-TYPE001"
                            } else {
                                "VAMS-ELAB007"
                            },
                            span,
                            format!("cannot resolve default for parameter '{}'", p.name),
                        ));
                        continue;
                    }
                },
            };
            let number = match number.declared(p.ty.as_deref(), &p.name, span) {
                Ok(value) => value,
                Err(d) => {
                    self.diagnostics.push(d);
                    continue;
                }
            };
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
                let default = match overrides.get(&p.name) {
                    Some((_, expr, _)) => Ok(expr.clone()),
                    None => EmitScope {
                        prefix: local_prefix,
                        params: &mod_params,
                        nature_tolerances,
                    }
                    .constant(&p.default),
                };
                match default {
                    Ok(expr) => self
                        .analog_ir
                        .parameter_declarations
                        .push(format!("{keyword} {ty} {name} = {expr};")),
                    Err(d) => self.diagnostics.push(d),
                }
            }
            mod_params.insert(p.name.clone(), number);
        }

        // Each instance inherits its actuals' types through untyped formals.
        // Local declarations take precedence, including at a crossing.
        for port in &m.ports {
            let net = nets.entry(port.name.clone()).or_default();
            net.port_dir = endpoint_dir(port).or(net.port_dir);
            if let Some(disc) = &port.discipline {
                net.discipline = Some(disc);
                net.domain = SignalDomain::from_discipline(disc, self.custom_domains);
            }
            net.bit_range = port.bit_range.or(net.bit_range);
        }
        for n in &m.nets {
            let domain = SignalDomain::from_discipline(&n.discipline, self.custom_domains);
            for name in &n.names {
                let net = nets.entry(name.clone()).or_default();
                net.discipline = Some(&n.discipline);
                net.domain = domain;
                net.bit_range = n.bit_range.or(net.bit_range);
            }
        }

        let emit_scope = EmitScope {
            prefix: local_prefix,
            params: &mod_params,
            nature_tolerances,
        };
        let typed = self.typed.is_some();
        let code = if typed {
            "VAMS-TYPE001"
        } else {
            "VAMS-ELAB007"
        };
        let resolve = |name: &str, span: Span| {
            // Check formals before ground aliases. An omitted child port
            // called gnd is still unconnected.
            if !parent_port_map.contains_key(name)
                && (m.ports.iter().any(|p| p.name == name)
                    || (!nets.contains_key(name)
                        && name != "0"
                        && !name.eq_ignore_ascii_case("gnd")))
            {
                return Err(Diagnostic::error(
                    code,
                    span,
                    format!("undeclared or unconnected terminal '{name}'"),
                ));
            }
            let node = map_node(name, parent_port_map, local_prefix);
            Ok(if typed && node.eq_ignore_ascii_case("gnd") {
                "0".into()
            } else {
                node
            })
        };
        let analog_node = |name: &str, span: Span| {
            let node = resolve(name, span)?;
            if nets.get(name).is_some_and(|net| {
                net.discipline.is_some() && net.domain != SignalDomain::Electrical
            }) {
                return Err(Diagnostic::error(
                    code,
                    span,
                    format!("analog branch requires an electrical terminal, got '{name}'"),
                ));
            }
            Ok(node)
        };

        // All blocks of an instance append their contributions contiguously.
        // Their starting offset identifies the instance even for repeated cells.
        let instance = self.typed.as_ref().map_or(0, |ir| ir.contributions().len());
        for ab in &m.analog_blocks {
            let result = if let Some(ir) = &mut self.typed {
                ir.lower_stmt(
                    &ab.body,
                    instance,
                    &analog_node,
                    &mod_params,
                    self.nature_tolerances,
                )
            } else {
                lower_stmt(
                    emit_scope,
                    &ab.body,
                    &analog_node,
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
                .push(NetEndpoint { net, dir });
        }

        let child_start = pending.len();
        for inst in &m.instances {
            let Some(child) = self.modules.get(&inst.module_name).copied() else {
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

            let child_hier = format!("{hier_prefix}.{}", inst.instance_name);
            let mut child_port_map = BTreeMap::new();
            let mut inherited = BTreeMap::new();
            for (idx, conn) in inst.connections.iter().enumerate() {
                let (pd, net_name, span) = match conn {
                    PortConnection::Named { port, net, span } => {
                        let Some(pd) = child.ports.iter().find(|p| p.name == *port) else {
                            self.diagnostics.push(Diagnostic::error(
                                "VAMS-ELAB007",
                                *span,
                                format!("unknown named port {port} on {child_hier}"),
                            ));
                            continue;
                        };
                        (pd, net.as_str(), *span)
                    }
                    PortConnection::Positional { net, span } => {
                        let Some(pd) = child.ports.get(idx) else {
                            self.diagnostics.push(Diagnostic::error(
                                "VAMS-ELAB007",
                                *span,
                                format!("extra positional port {} on {child_hier}", idx + 1),
                            ));
                            continue;
                        };
                        (pd, net.as_str(), *span)
                    }
                };
                if child_port_map.contains_key(&pd.name) {
                    self.diagnostics.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        span,
                        format!("duplicate port connection {} on {child_hier}", pd.name),
                    ));
                    continue;
                }
                let mut net = nets.get(net_name).copied().unwrap_or_default();
                if let Some(disc) = &pd.discipline {
                    net.domain = SignalDomain::from_discipline(disc, self.custom_domains);
                    net.discipline = Some(disc);
                }
                net.bit_range = pd.bit_range.or(net.bit_range);
                inherited.insert(pd.name.clone(), net);
                // Passing a net through an alias adds no local driver or load.
                if let Some(dir) = endpoint_dir(pd) {
                    net_endpoints
                        .entry(net_name.to_string())
                        .or_default()
                        .push(NetEndpoint { net, dir });
                }
                let mapped_net = match resolve(net_name, span) {
                    Ok(node) => node,
                    Err(d) => {
                        self.diagnostics.push(d);
                        continue;
                    }
                };
                child_port_map.insert(pd.name.clone(), mapped_net);
            }

            let mut overrides = BTreeMap::new();
            for (name, expr) in &inst.param_overrides {
                let Some(param) = child.params.iter().find(|p| p.name == *name) else {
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
                let v = match fold_constant(expr, &mod_params) {
                    Ok(v) => v,
                    Err(span) => {
                        self.diagnostics.push(Diagnostic::error(
                            "VAMS-ELAB007",
                            span,
                            format!("parameter override {name} must be constant"),
                        ));
                        continue;
                    }
                };
                let rendered = match emit_scope.constant(expr) {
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
            pending.push(ElabStep::Visit(Instance {
                module: child,
                hier_prefix: child_hier,
                flat_prefix: qualified(flat_prefix, &inst.instance_name),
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

            let discrete_eps: Vec<&NetEndpoint> = endpoints
                .iter()
                .filter(|e| {
                    matches!(
                        e.net.domain,
                        SignalDomain::Logic | SignalDomain::Norton | SignalDomain::Wreal
                    )
                })
                .collect();

            let (discrete_dom, has_driver, has_receiver) = if let Some(first) = discrete_eps.first()
            {
                (
                    first.net.domain,
                    discrete_eps.iter().any(|e| e.dir != PortDir::Input),
                    discrete_eps.iter().any(|e| e.dir != PortDir::Output),
                )
            } else if matches!(
                declared_dom,
                SignalDomain::Logic | SignalDomain::Norton | SignalDomain::Wreal
            ) {
                // An internal discrete net has no formal direction. Infer the
                // bridge direction from the electrical loads and drivers.
                (declared_dom, electrical_load, electrical_driver)
            } else {
                continue;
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
                    let cm = self.connect_modules.get(module_name);
                    // A discipline pair alone cannot distinguish a driver
                    // from an inout bridge. Either order is valid for inout.
                    let bidirectional = cm.is_some_and(|cm| {
                        cm.bidirectional_by(from_disc, to_disc, &matches_discipline)
                    });
                    let matches = match direction {
                        Direction::Bidir => (forward || reverse) && bidirectional,
                        Direction::RealSense => forward,
                        Direction::L2e | Direction::E2l => forward && !bidirectional,
                    };
                    if matches {
                        let declarations = cm.map_or(&[][..], |cm| cm.params.as_slice());
                        let merged = crate::connect::parameters(declarations, params)?;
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

// Walk only the selected hierarchy, before expanding any instances. Use an
// explicit stack so even a long cycle cannot exhaust the elaborator's stack.
fn check_instance_cycles(
    top: &ModuleDecl,
    modules: &BTreeMap<String, &ModuleDecl>,
) -> Result<(), Diagnostic> {
    let mut visited = BTreeSet::from([top.name.as_str()]);
    let mut stack = vec![(top.name.as_str(), top.instances.iter())];
    while let Some((_, instances)) = stack.last_mut() {
        let Some(inst) = instances.next() else {
            stack.pop();
            continue;
        };
        let Some(child) = modules.get(&inst.module_name) else {
            // Elaboration diagnoses unknown modules at the instance site.
            continue;
        };
        let name = child.name.as_str();
        if visited.insert(name) {
            stack.push((name, child.instances.iter()));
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

fn infer_top_module(modules: &BTreeMap<String, &ModuleDecl>, order: &[String]) -> Option<String> {
    let mut instantiated = BTreeSet::new();
    for m in modules.values() {
        for inst in &m.instances {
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
