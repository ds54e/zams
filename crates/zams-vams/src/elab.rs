//! Elaborator, Automatic Domain Inference, Connectmodule Insertion Engine, and `ams.toml` emitter.

use crate::ast::*;
use crate::connect::{canonical_discipline, LogicConnectModule};
use crate::ir::{
    eval_with_params, format_expr, lower_analog_block, map_node, path_component, qualified,
    AnalogIr,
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

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum SignalDomain {
    Electrical,
    Logic,
    Norton,
    Wreal,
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
                if opts
                    .connectrules
                    .as_ref()
                    .map_or(active_rules.is_none(), |name| name == &cr.name)
                {
                    active_rules = Some(cr);
                }
            }
            TopItem::ConnectModule(cm) => {
                connect_modules.insert(cm.name.clone(), cm);
            }
            TopItem::Module(m) => {
                module_order.push(m.name.clone());
                modules.insert(m.name.clone(), m);
            }
            TopItem::Nature(n) => {
                nature_tolerances.insert(n.name.clone(), n.abstol);
            }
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

    // Collect net domains & connected port endpoints in the top module (and recursively).
    let mut boundaries: Vec<Boundary> = Vec::new();
    let mut inserted_connectmodules: Vec<InsertedConnectModule> = Vec::new();
    let mut boundary_nodes = BTreeSet::new();
    let mut ir_nodes: BTreeSet<String> = BTreeSet::new();
    let mut analog_ir = AnalogIr {
        module_name: format!("{top_name}_analog"),
        ..Default::default()
    };
    let mut next_partition: u32 = 0;

    let mut ctx = ElabContext {
        typed,
        modules: &modules,
        custom_domains: &custom_domains,
        nature_tolerances: &nature_tolerances,
        active_rules,
        connect_modules: &connect_modules,
        opts,
        boundaries: &mut boundaries,
        inserted: &mut inserted_connectmodules,
        ir_nodes: &mut ir_nodes,
        boundary_nodes: &mut boundary_nodes,
        analog_ir: &mut analog_ir,
        next_partition: &mut next_partition,
        diagnostics: &mut diagnostics,
    };

    if let Some(ir) = &mut ctx.typed {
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
    ctx.elaborate_module(top_mod, &top_name, &prefix, top_net_map, &BTreeMap::new());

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

struct NetEndpoint {
    domain: SignalDomain,
    dir: PortDir,
    bit_range: Option<BitRange>,
}

struct ElabContext<'a> {
    typed: Option<&'a mut TypedAnalogIr>,
    modules: &'a BTreeMap<String, &'a ModuleDecl>,
    custom_domains: &'a BTreeMap<String, DomainKind>,
    nature_tolerances: &'a BTreeMap<String, Option<f64>>,
    active_rules: Option<&'a ConnectRulesDecl>,
    connect_modules: &'a BTreeMap<String, &'a ConnectModuleDecl>,
    opts: &'a ElaborateOptions,
    boundaries: &'a mut Vec<Boundary>,
    inserted: &'a mut Vec<InsertedConnectModule>,
    ir_nodes: &'a mut BTreeSet<String>,
    boundary_nodes: &'a mut BTreeSet<String>,
    analog_ir: &'a mut AnalogIr,
    next_partition: &'a mut u32,
    diagnostics: &'a mut Vec<Diagnostic>,
}

impl<'a> ElabContext<'a> {
    fn elaborate_module(
        &mut self,
        m: &ModuleDecl,
        hier_prefix: &str,
        flat_prefix: &str,
        mut port_map: BTreeMap<String, String>,
        overrides: &BTreeMap<String, (Number, String)>,
    ) {
        let top = hier_prefix == m.name;
        let local_prefix = if top { "" } else { flat_prefix };
        // Preserve explicit port connections, including a formal called gnd.
        // A local gnd and explicitly grounded nets are reference aliases.
        for net in &m.nets {
            for name in &net.names {
                if net.ground
                    || (name.eq_ignore_ascii_case("gnd")
                        && !m.ports.iter().any(|p| p.name == *name))
                {
                    port_map.insert(name.clone(), "0".into());
                }
            }
        }
        let parent_port_map = &port_map;
        // Resolve module parameters
        let mut mod_params = Parameters::new();
        for p in &m.params {
            let resolved = overrides
                .get(&p.name)
                .map(|(number, _)| *number)
                .or_else(|| fold_constant(&p.default, &mod_params).ok());
            if p.ty.as_deref() == Some("integer")
                && resolved.is_none_or(|n| {
                    n.value.fract() != 0.
                        || !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&n.value)
                })
            {
                let detail = resolved.map_or_else(String::new, |n| format!(", got {}", n.value));
                self.diagnostics.push(Diagnostic::error(
                    "VAMS-ELAB007",
                    p.span,
                    format!(
                        "integer parameter '{}' requires an exact 32-bit integer{detail}",
                        p.name
                    ),
                ));
                continue;
            }
            if let Some(mut number) = resolved {
                number.kind = match p.ty.as_deref() {
                    Some("integer") => NumericKind::Integer,
                    Some("real") => NumericKind::Real,
                    _ => number.kind,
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
                        Some((_, expr)) => Ok(expr.clone()),
                        None => {
                            format_expr(&p.default, &mut str::to_owned, local_prefix, &mod_params)
                        }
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
            } else {
                // Dropping the declaration would leave dangling identifiers
                // in the emitted expressions and hide a public model parameter.
                self.diagnostics.push(Diagnostic::error(
                    if self.typed.is_some() {
                        "VAMS-TYPE001"
                    } else {
                        "VAMS-ELAB007"
                    },
                    p.default.span(),
                    format!("cannot resolve default for parameter '{}'", p.name),
                ));
            }
        }

        // A connected formal takes its parent's binding. Otherwise 0 and gnd
        // denote the reference, and only explicitly declared local nets exist.
        let typed_node = |name: &str| {
            if let Some(bound) = parent_port_map.get(name) {
                return Some(if bound.eq_ignore_ascii_case("gnd") {
                    "0".into()
                } else {
                    bound.clone()
                });
            }
            if name == "0" || name.eq_ignore_ascii_case("gnd") {
                return Some("0".into());
            }
            (!m.ports.iter().any(|port| port.name == name)
                && m.nets.iter().any(|net| net.names.iter().any(|n| n == name)))
            .then(|| map_node(name, parent_port_map, flat_prefix))
        };

        // Lower any analog blocks in this module
        for ab in &m.analog_blocks {
            let result = if let Some(ir) = &mut self.typed {
                ir.lower_stmt(&ab.body, &typed_node, &mod_params, self.nature_tolerances)
            } else {
                lower_analog_block(
                    local_prefix,
                    ab,
                    parent_port_map,
                    &mod_params,
                    self.ir_nodes,
                    &mut self.analog_ir.elements,
                )
            };
            if let Err(diag) = result {
                self.diagnostics.push(diag);
            }
        }

        // Track declared net disciplines and bit ranges in this module
        let mut net_domains: BTreeMap<String, SignalDomain> = BTreeMap::new();
        let mut net_ranges: BTreeMap<String, BitRange> = BTreeMap::new();

        for p in &m.ports {
            if let Some(disc) = &p.discipline {
                net_domains.insert(
                    p.name.clone(),
                    SignalDomain::from_discipline(disc, self.custom_domains),
                );
            }
            if let Some(br) = p.bit_range {
                net_ranges.insert(p.name.clone(), br);
            }
        }
        for n in &m.nets {
            let dom = SignalDomain::from_discipline(&n.discipline, self.custom_domains);
            for name in &n.names {
                net_domains.insert(name.clone(), dom);
                if let Some(br) = n.bit_range {
                    net_ranges.insert(name.clone(), br);
                }
            }
        }

        // Collect all endpoints connected to each net in this module
        let mut net_endpoints: BTreeMap<String, Vec<NetEndpoint>> = BTreeMap::new();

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
                let dom = pd
                    .discipline
                    .as_deref()
                    .map(|d| SignalDomain::from_discipline(d, self.custom_domains))
                    .unwrap_or(SignalDomain::Unknown);
                let dir = pd.dir.unwrap_or(PortDir::Inout);
                net_endpoints
                    .entry(net_name.to_string())
                    .or_default()
                    .push(NetEndpoint {
                        domain: dom,
                        dir,
                        bit_range: pd.bit_range,
                    });
                let mapped_net = if self.typed.is_some() {
                    let Some(node) = typed_node(net_name) else {
                        self.diagnostics.push(Diagnostic::error(
                            "VAMS-TYPE001",
                            span,
                            format!("undeclared or unconnected terminal '{net_name}'"),
                        ));
                        continue;
                    };
                    node
                } else {
                    map_node(net_name, parent_port_map, flat_prefix)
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
                } else if let Ok(v) = fold_constant(expr, &mod_params) {
                    let rendered =
                        match format_expr(expr, &mut str::to_owned, local_prefix, &mod_params) {
                            Ok(expr) => expr,
                            Err(d) => {
                                self.diagnostics.push(d);
                                continue;
                            }
                        };
                    if overrides.insert(name.clone(), (v, rendered)).is_some() {
                        self.diagnostics.push(Diagnostic::error(
                            "VAMS-ELAB007",
                            expr.span(),
                            format!("duplicate parameter override {name} on {child_hier}"),
                        ));
                    }
                } else {
                    self.diagnostics.push(Diagnostic::error(
                        "VAMS-ELAB007",
                        expr.span(),
                        format!("parameter override {name} must be constant"),
                    ));
                }
            }
            self.elaborate_module(
                child,
                &child_hier,
                &qualified(flat_prefix, &inst.instance_name),
                child_port_map,
                &overrides,
            );
        }

        // Inspect each net for mixed-signal boundaries and auto-insert connectmodules
        for (net_name, endpoints) in &net_endpoints {
            let declared_dom = net_domains
                .get(net_name)
                .copied()
                .unwrap_or(SignalDomain::Unknown);
            let has_electrical = declared_dom == SignalDomain::Electrical
                || endpoints
                    .iter()
                    .any(|e| e.domain == SignalDomain::Electrical);
            if !has_electrical {
                continue;
            }

            let discrete_eps: Vec<&NetEndpoint> = endpoints
                .iter()
                .filter(|e| {
                    matches!(
                        e.domain,
                        SignalDomain::Logic | SignalDomain::Norton | SignalDomain::Wreal
                    )
                })
                .collect();

            if discrete_eps.is_empty() {
                continue;
            }

            // Determine boundary domain kind (Logic, Norton, or Wreal)
            let discrete_dom = discrete_eps[0].domain;
            let has_driver = discrete_eps
                .iter()
                .any(|e| matches!(e.dir, PortDir::Output | PortDir::Inout));
            let has_receiver = discrete_eps
                .iter()
                .any(|e| matches!(e.dir, PortDir::Input | PortDir::Inout));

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
                    if has_driver && has_receiver {
                        (Direction::Bidir, "logic", "electrical")
                    } else if has_driver {
                        (Direction::L2e, "logic", "electrical")
                    } else {
                        (Direction::E2l, "electrical", "logic")
                    }
                }
                _ => continue,
            };

            let (cm_name, cm_params) =
                match self.resolve_connectmodule(direction, from_disc, to_disc) {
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

            let bit_range = net_ranges
                .get(net_name)
                .copied()
                .or_else(|| discrete_eps.iter().find_map(|e| e.bit_range))
                .map(|br| (br.msb, br.lsb));

            // The reference can be sensed at a boundary, but it is implicit
            // in Verilog-A and must never become a numeric module terminal.
            let node = map_node(net_name, parent_port_map, flat_prefix);
            if node != "0" {
                self.boundary_nodes.insert(node);
            }
            let hier_path = format!("{hier_prefix}.{net_name}");
            let bnd_name = format!("auto_{}", qualified(flat_prefix, net_name));
            let partition = *self.next_partition;
            *self.next_partition += 1;

            self.boundaries.push(Boundary {
                name: bnd_name.clone(),
                hier_path: hier_path.clone(),
                direction,
                partition,
                domain: self.opts.default_domain.clone(),
                coupling,
                bit_range,
                strength: None,
            });

            self.inserted.push(InsertedConnectModule {
                instance_name: format!("__cm_{net_name}"),
                connectmodule: cm_name,
                logic_model,
                net_hier_path: hier_path,
                direction,
                from_discipline: from_disc.to_string(),
                to_discipline: to_disc.to_string(),
                coupling,
                params: cm_params,
            });
        }
    }

    fn resolve_connectmodule(
        &self,
        direction: Direction,
        from_disc: &str,
        to_disc: &str,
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
                    let from_discipline = canonical_discipline(from_discipline);
                    let to_discipline = canonical_discipline(to_discipline);
                    let forward = from_discipline == from_disc && to_discipline == to_disc;
                    let reverse = from_discipline == to_disc && to_discipline == from_disc;
                    let cm = self.connect_modules.get(module_name);
                    // A discipline pair alone cannot distinguish a driver
                    // from an inout bridge. Either order is valid for inout.
                    let bidirectional = cm.is_some_and(|cm| cm.bidirectional(from_disc, to_disc));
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
