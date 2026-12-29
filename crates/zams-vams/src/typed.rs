//! Typed scalar expressions for branch contributions of the form `f(V) + ddt(q(V))`.
//! Node indices and register operands are bound during elaboration. Parameters are
//! resolved in the defining instance. Each contribution retains its branch orientation.
//! The scalar subset includes arithmetic, powers, exp, ln, sqrt, sin, cos,
//! sinh, cosh, tanh, limexp, atan2, hypot, abs, min and max.
//! At a tie, `min` and `max` take the second argument's value and Jacobian
//! (Verilog-AMS 2.4 §4.3.1). For either signed zero, Zams uses +0 for both
//! the value and the subgradient of `abs`.
//! `ddx(e, V(p))` differentiates a smooth scalar expression before voltage
//! seeding, so current and charge Jacobians include its second
//! partials. Time-differentiated quantities may be added, subtracted and
//! scaled by time-independent constants. `$vt` and `$temperature` are constant at a deck point.
//! With an explicit temperature, `$vt(T)` follows the value and derivatives of T.
//! Additive white and flicker noise on current branches have separate small-signal expressions.
//! Each unconditional `idt(u)` reads an auxiliary state with residual `-u` and
//! charge equal to the state. Feedback determines its DC operating point
//! unless an explicit constant initial condition fixes the state instead.
//! Event programs read committed slots. Their register writes run only at
//! solver landings, separately from current and charge evaluation.
//! An unconditional `absdelay(u, td)` with positive constant duration reads a
//! solver-owned delayed output. Its launch contribution supplies -u and the
//! analytic derivatives. Zero duration lowers directly to u.
//! Integer arguments to abs, min and max produce integer results.
//! Integer-only division truncates toward zero. A real operand selects real division.
//! Parameter-only conditions select contributions during elaboration. Runtime
//! conditions must leave a voltage source present on the same branch on every path.
//! Conditional current laws select the active arm's value and Jacobian. A
//! differentiated contribution must be evaluated unconditionally. Strict compilation
//! and solver binding reject a voltage-controlled current switch unless the compiler
//! can establish that the branch currents agree at the threshold (VAMS-TYPE004).

pub(crate) mod constant;
mod continuity;
mod diagnostics;
mod eval;
mod events;
pub use events::{EventProgram, ExprCrossing, TransitionSite, Trigger};
mod feedback;
mod laplace;
pub(crate) use diagnostics::arity;
pub use eval::{BranchValue, Evaluation, DEFAULT_TEMPERATURE_K};
pub(crate) use laplace::{is_laplace, resolve_laplace, resolve_tolerance};
pub use laplace::{LaplaceSite, LaplaceTolerance};

use crate::ast::{
    AccessKind, AnalogStmt, BinaryOp as Binary, BranchAccess, Diagnostic, Expr, NumericKind, Span,
    UnaryOp,
};
use constant::{fold_constant, IntegerOp, Parameters};
use std::cell::RefCell;
use std::collections::BTreeMap;

/// Features of a compiled program. Bits describe the local evaluator's contract.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Capabilities(u32);

impl Capabilities {
    /// The law has no time derivative.
    pub const MEMORYLESS: u32 = 1 << 0;
    /// Evaluation provides charge and its voltage derivatives for time integration.
    pub const DDT: u32 = 1 << 1;
    /// The deterministic law contains limexp sites.
    pub const LIMEXP: u32 = 1 << 2;
    /// Solver integration capabilities.
    pub const TRAL: u32 = 1 << 3;
    /// Smooth current/charge stamps support deterministic adjoint tape replay.
    pub const ADJOINT: u32 = 1 << 4;
    pub const CHECKPOINT: u32 = 1 << 5;
    /// Evaluation uses the selected piece of a conditional law at the current bias.
    pub const PIECEWISE: u32 = 1 << 6;
    /// Evaluation also supplies an auxiliary equation for each idt call.
    pub const IDT: u32 = 1 << 7;
    /// The partition reads solver-owned transport delay outputs.
    pub const ABSDELAY: u32 = 1 << 8;
    /// The partition contains a solver-owned Laplace transfer function.
    pub const LAPLACE: u32 = 1 << 9;
    /// The partition includes accepted-step event programs.
    pub const EVENTS: u32 = 1 << 10;
    /// The partition reads solver-owned piecewise linear ramps.
    pub const TRANSITION: u32 = 1 << 11;

    pub fn bits(self) -> u32 {
        self.0
    }

    pub fn contains(self, bits: u32) -> bool {
        self.0 & bits == bits
    }
}

// Implicit branches are identified by their terminal pair within the instance.
// Each declared name (even in a comma-separated declaration) adds its own identity.
#[derive(Clone, Copy, Debug, Default, Eq, Ord, PartialEq, PartialOrd)]
struct BranchId {
    instance: usize,
    name_offset: Option<usize>,
}

/// One oriented contribution. An absent endpoint denotes the reference potential.
#[derive(Clone, Debug)]
pub struct Contribution {
    branch: BranchId,
    // A conditional term may add to a voltage source guaranteed by a sibling statement.
    always_present: bool,
    pub kind: AccessKind,
    span: Span,
    pub positive: Option<usize>,
    pub negative: Option<usize>,
    f: usize,
    q: Option<usize>,
}

type Terminals = (Option<usize>, Option<usize>);

impl Contribution {
    fn branch_key(&self) -> (BranchId, Terminals) {
        (self.branch, self.canonical_pair())
    }

    // An unconditional write of the other kind resets the accumulated law.
    // Walk backwards so unrelated rows stay in source order. A conditional
    // write alone cannot prove that an earlier contribution was replaced.
    fn surviving(rows: &[Self]) -> Vec<bool> {
        let mut live = vec![true; rows.len()];
        if rows.iter().all(|r| r.kind == AccessKind::Current) {
            return live;
        }
        let mut kinds = BTreeMap::new();
        for (i, row) in rows.iter().enumerate().rev() {
            let key = row.branch_key();
            if let Some(kind) = kinds.get_mut(&key) {
                if *kind != Some(row.kind) {
                    // A conditional change only masks the incoming value
                    // on the taken path, handled at the statement join.
                    if row.always_present {
                        *kind = None;
                    }
                    live[i] = false;
                }
            } else if row.always_present {
                kinds.insert(key, Some(row.kind));
            }
        }
        live
    }

    fn canonical_pair(&self) -> Terminals {
        (
            self.positive.max(self.negative),
            self.positive.min(self.negative),
        )
    }
}

/// One independent, one-sided current noise source (A²/Hz at the operating bias).
#[derive(Clone, Debug)]
pub struct NoiseRow {
    contribution: usize,
    pub positive: Option<usize>,
    pub negative: Option<usize>,
    pub label: Option<String>,
    /// Enclosing module instance relative to the selected top (empty at the top).
    pub instance_path: String,
    pub span: Span,
    ops: Vec<(Op, Span)>,
    power: usize,
    exponent: usize, // Register zero holds the white spectrum's constant exponent.
}

#[derive(Clone, Copy, Debug)]
enum Unary {
    Round { bias_dependent: bool },
    Not,
    BitNot,
    IntegerNeg,
    IntegerAbs,
    Neg,
    Exp,
    Ln,
    Sqrt,
    Sin,
    Cos,
    Tanh,
    TanhSlope,
    Sinh,
    Cosh,
    Abs,
}

impl Unary {
    fn for_kind(self, kind: NumericKind) -> Self {
        match (self, kind) {
            (Self::Abs, NumericKind::Integer) => Self::IntegerAbs,
            _ => self,
        }
    }

    fn math(name: &str) -> Option<Self> {
        Some(match name {
            "exp" => Self::Exp,
            "ln" => Self::Ln,
            "sqrt" => Self::Sqrt,
            "sin" => Self::Sin,
            "cos" => Self::Cos,
            "tanh" => Self::Tanh,
            "sinh" => Self::Sinh,
            "cosh" => Self::Cosh,
            "abs" => Self::Abs,
            _ => return None,
        })
    }
}

#[derive(Clone, Copy, Debug)]
enum BinaryMath {
    Atan2,
    Hypot,
    Min,
    Max,
    // Internal operations for ddx without a piecewise voltage condition.
    Atan2Scale,
    RadialRatio,
    Atan2Slope,
    PowZeroExponent,
    PowTerm,
}

impl BinaryMath {
    fn named(name: &str) -> Option<Self> {
        Some(match name {
            "atan2" => Self::Atan2,
            "hypot" => Self::Hypot,
            "min" => Self::Min,
            "max" => Self::Max,
            _ => return None,
        })
    }
}

pub(crate) fn is_binary_math(name: &str) -> bool {
    name == "pow" || BinaryMath::named(name).is_some()
}

#[derive(Clone, Copy, Debug)]
enum PowPartial {
    Base,
    Exponent,
}

#[derive(Clone, Copy, Debug)]
enum Op {
    Constant(f64),
    ThermalVoltage,
    Temperature,
    /// Skip an inactive arm, including its domain checks and limiter updates.
    Guard {
        cond: usize,
        when: bool,
        end: usize,
    },
    Select {
        cond: usize,
        yes: usize,
        no: usize,
    },
    Voltage(Option<usize>, Option<usize>),
    State(usize),
    Slot(usize),
    Transition(usize),
    Time,
    Delayed(usize),
    Laplace(usize),
    Unary(Unary, usize),
    Binary(Binary, usize, usize),
    Math(BinaryMath, usize, usize),
    Integer(IntegerOp, usize, usize),
    /// Domain-aware scalar partials used by the symbolic power rule.
    PowSlope(PowPartial, usize, usize),
    LimExp {
        arg: usize,
        site: usize,
    },
}

impl Op {
    // Operand registers only. State and filter indices refer to separate tables.
    fn operands(self) -> impl Iterator<Item = usize> {
        let (slots, count) = match self {
            Self::Select { cond, yes, no } => ([cond, yes, no], 3),
            Self::Math(_, a, b)
            | Self::Binary(_, a, b)
            | Self::Integer(_, a, b)
            | Self::PowSlope(_, a, b) => ([a, b, 0], 2),
            Self::Guard { cond: a, .. } | Self::Unary(_, a) | Self::LimExp { arg: a, .. } => {
                ([a, 0, 0], 1)
            }
            Self::Constant(_)
            | Self::ThermalVoltage
            | Self::Temperature
            | Self::Voltage(..)
            | Self::Slot(_)
            | Self::Transition(_)
            | Self::Time
            | Self::State(_)
            | Self::Delayed(_)
            | Self::Laplace(_) => ([0; 3], 0),
        };
        slots.into_iter().take(count)
    }

    fn constant_value(self, value: impl Fn(usize) -> Option<f64>) -> Option<f64> {
        let result = match self {
            Self::Constant(x) => x,
            Self::Unary(f, a) => f.value(value(a)?),
            Self::Binary(f, a, b) => f.value(value(a)?, value(b)?),
            Self::Math(f, a, b) => f.value(value(a)?, value(b)?),
            Self::PowSlope(f, a, b) => f.value(value(a)?, value(b)?),
            Self::Integer(op, a, b) => op.value(value(a)?, value(b)?),
            _ => return None,
        };
        result.is_finite().then_some(result)
    }

    fn is_piecewise(self) -> bool {
        use Binary::*;
        matches!(
            self,
            Self::Guard { .. }
                | Self::Select { .. }
                | Self::Unary(
                    Unary::Not
                        | Unary::Round {
                            bias_dependent: true
                        },
                    _
                )
                | Self::Unary(Unary::Abs, _)
                | Self::Math(BinaryMath::Min | BinaryMath::Max, ..)
                | Self::Binary(Eq | Ne | Lt | Le | Gt | Ge | And | Or, ..)
        )
    }
}

/// Register indices of the instantaneous part and optional differentiated quantity.
/// A constant gain can be moved inside ddt when distributing products.
#[derive(Clone, Copy)]
struct Parts {
    kind: NumericKind,
    f: usize,
    q: Option<usize>,
    constant: bool,
}

impl Parts {
    fn scalar(f: usize, constant: bool) -> Self {
        Self {
            kind: NumericKind::Real,
            f,
            q: None,
            constant,
        }
    }

    fn with_kind(self, kind: NumericKind) -> Self {
        Self { kind, ..self }
    }

    fn scalar_arg(self, span: Span) -> Result<usize, Diagnostic> {
        if self.q.is_some() {
            Err(error(span, "nonlinear or nested use of ddt"))
        } else {
            Ok(self.f)
        }
    }
}

// A single index spans all instances and expression scopes during lowering.
// Keep IDs in first-use order even when the names sort differently.
pub(crate) type NodeIndex = RefCell<BTreeMap<String, usize>>;

#[derive(Clone, Copy)]
struct Scope<'a> {
    instance: usize,
    instance_path: &'a str,
    map: &'a crate::elab::BranchResolver<'a>,
    variables: &'a crate::analog::Variables,
    slots: &'a BTreeMap<String, usize>,
    in_event: bool,
    locals: &'a RefCell<BTreeMap<String, Parts>>,
    nodes: &'a NodeIndex,
    params: &'a Parameters,
    nature_tolerances: &'a BTreeMap<String, Option<f64>>,
    conditional: bool,
    assigned: Option<&'a str>,
    noise_power: bool,
    differentiating: bool,
}

impl Scope<'_> {
    fn terminals(self, branch: &BranchAccess) -> Result<(Terminals, Option<usize>), Diagnostic> {
        let (p, n, name_offset) = (self.map)(branch)?;
        // Shorted voltages must not introduce a private floating node.
        if p == n && branch.kind == AccessKind::Voltage {
            return Ok(((None, None), name_offset));
        }
        let mut nodes = self.nodes.borrow_mut();
        let mut index = |name: String| {
            if name == "0" {
                return None;
            }
            let next = nodes.len();
            Some(*nodes.entry(name).or_insert(next))
        };
        Ok(((index(p), index(n)), name_offset))
    }

    fn conditional(self) -> Self {
        Self {
            conditional: true,
            ..self
        }
    }
}

/// Evaluatable analog partition. Instructions are in dependency order.
#[derive(Clone)]
pub struct TypedAnalogIr {
    pub(crate) top_ports: Vec<String>,
    pub(crate) top_span: Span,
    nodes: Vec<String>,
    ops: Vec<(Op, Span)>,
    contributions: Vec<Contribution>,
    conditional_state_resets: BTreeMap<usize, Span>,
    noise_rows: Vec<NoiseRow>,
    flicker_rows: Vec<NoiseRow>,
    integrators: Vec<Integrator>,
    slots: usize,
    events: Vec<EventProgram>,
    latches: Vec<events::Latch>,
    ramps: Vec<TransitionSite>,
    delay_taps: Vec<DelayTapSite>,
    laplace_sites: Vec<LaplaceSite>,
    laplace_bound: bool,
    limiter_count: usize,
    has_absdelay: bool,
}

/// One auxiliary equation with instantaneous residual -u and charge z.
#[derive(Clone, Copy, Debug)]
struct Integrator {
    residual: usize,
    ic: Option<f64>,
    state: usize,
    span: Span,
}

/// One unconditional positive transport delay, in dependency order.
#[derive(Clone, Copy, Debug)]
pub struct DelayTapSite {
    pub td: f64,
    pub span: Span,
    // Registers for -u(x) and the solver-owned delayed value.
    launch: usize,
    output: usize,
}

impl Default for TypedAnalogIr {
    fn default() -> Self {
        Self {
            top_ports: Vec::new(),
            top_span: Span::default(),
            nodes: Vec::new(),
            ops: vec![(Op::Constant(0.), Span::default())],
            contributions: Vec::new(),
            conditional_state_resets: BTreeMap::new(),
            noise_rows: Vec::new(),
            flicker_rows: Vec::new(),
            integrators: Vec::new(),
            slots: 0,
            events: vec![],
            latches: vec![],
            ramps: vec![],
            delay_taps: Vec::new(),
            laplace_sites: Vec::new(),
            laplace_bound: false,
            limiter_count: 0,
            has_absdelay: false,
        }
    }
}

pub(crate) fn is_stateful(name: &str) -> bool {
    is_laplace(name) || matches!(name, "ddt" | "idt" | "absdelay" | "slew" | "transition")
}

pub(crate) fn is_unary_math(name: &str) -> bool {
    name == "limexp" || Unary::math(name).is_some()
}

// Check the source signature even in assignments, event bodies and
// connectmodules that won't reach a scalar backend. Leave valid optional
// arguments to the backend so they can be resolved with instance parameters.
pub(crate) fn check_analog_call(
    name: &str,
    args: &[Expr],
    span: Span,
    code: &'static str,
) -> Result<(), Diagnostic> {
    let count = args.len();
    if matches!(name, "table_model" | "$table_model") {
        let refusal = zams_api::support::binding_error(zams_api::support::Kind::TableModel, name);
        return Err(Diagnostic::error(refusal.code, span, refusal.to_string()));
    }
    let native = code == "VAMS-TYPE001";
    let (signature, expected) = match (name, count) {
        ("ddt", 1..=2) | ("idt", 1..=4) | ("absdelay", 2..=3) => return Ok(()),
        ("ddt", _) if native => ("ddt", "one argument"),
        ("idt", _) if native => ("idt(u)", "exactly one argument"),
        ("absdelay", _) if native => ("absdelay(u, td)", "two arguments"),
        ("ddt", _) => ("ddt(input [, abstol])", "one or two arguments"),
        ("idt", _) => (
            "idt(input [, initial_condition [, assert [, abstol]]])",
            "one to four arguments",
        ),
        ("absdelay", _) => ("absdelay(input, td [, maxdelay])", "two or three arguments"),
        (_, _) if is_laplace(name) && !(3..=4).contains(&count) => {
            return Err(error(span, format!(
                "expected {name}(input, numerator, denominator [, abstol]) with three or four arguments, got {count}"
            )));
        }
        ("analysis", 0) => (name, "at least one analysis name"),
        ("analysis", _) => {
            if let Some(bad) = args
                .iter()
                .find(|arg| !matches!(arg, Expr::StringLit(s, _) if !s.is_empty()))
            {
                return Err(Diagnostic::error(
                    code,
                    bad.span(),
                    "analysis expects nonempty string names",
                ));
            }
            return Ok(());
        }
        ("transition", _) if !(1..=4).contains(&count) => (name, "one to four arguments"),
        ("slew", _) if !(1..=3).contains(&count) => (name, "one to three arguments"),
        ("cross", 1..=4) | ("above", 1..=3) | ("timer", 1..=2) => {
            return Err(Diagnostic::error(
                code,
                span,
                format!("{name} requires an analog event guard @({name}(...))"),
            ));
        }
        ("cross", _) => (name, "one to four arguments"),
        ("above", _) => (name, "one to three arguments"),
        ("timer", _) => (name, "one or two arguments"),
        _ => return Ok(()),
    };
    Err(Diagnostic::error(
        code,
        span,
        arity(signature, expected, count),
    ))
}

pub(crate) fn noise_arguments<'a>(
    name: &str,
    args: &'a [Expr],
    span: Span,
) -> Result<(&'a Expr, Option<&'a Expr>, Option<&'a str>), Diagnostic> {
    let (power, exponent, label) = match (name, args) {
        ("white_noise", [p]) => (p, None, None),
        ("white_noise", [p, label]) => (p, None, Some(label)),
        ("flicker_noise", [p, e]) => (p, Some(e), None),
        ("flicker_noise", [p, e, label]) => (p, Some(e), Some(label)),
        _ => {
            let (signature, expected) = if name == "white_noise" {
                ("white_noise(power [, label])", "one or two arguments")
            } else {
                (
                    "flicker_noise(power, exp [, label])",
                    "two or three arguments",
                )
            };
            return Err(error(span, arity(signature, expected, args.len())));
        }
    };
    let label = match label {
        Some(Expr::StringLit(text, _)) => Some(text.as_str()),
        Some(expr) => {
            return Err(error(
                expr.span(),
                format!("{name} label must be a string literal"),
            ))
        }
        None => None,
    };
    Ok((power, exponent, label))
}

pub(crate) fn delay_duration(delay: &Expr, params: &Parameters) -> Result<f64, Diagnostic> {
    let td = fold_constant(delay, params)
        .map_err(|err| {
            err.diagnostic(
                "VAMS-TYPE001",
                "absdelay duration (td or maxdelay) must be a finite time-independent parameter expression",
            )
        })?
        .value;
    if td < 0. {
        return Err(error(
            delay.span(),
            "absdelay duration (td or maxdelay) must be nonnegative",
        ));
    }
    Ok(td)
}

fn error(span: Span, message: impl Into<String>) -> Diagnostic {
    Diagnostic::error("VAMS-TYPE001", span, message)
}

// The portable identity describes the executable registers and their wiring.
// Source spans remain available on individual records for diagnostics.
impl std::fmt::Debug for TypedAnalogIr {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let ops = |code: &[(Op, Span)]| code.iter().map(|&(op, _)| op).collect::<Vec<_>>();
        let noise = |rows: &[NoiseRow]| {
            rows.iter()
                .map(|r| {
                    (
                        r.positive,
                        r.negative,
                        r.label.clone(),
                        ops(&r.ops),
                        r.power,
                        r.exponent,
                    )
                })
                .collect::<Vec<_>>()
        };
        let mut law = f.debug_struct("TypedAnalogIr");
        law.field("top_ports", &self.top_ports)
            .field("nodes", &self.nodes)
            .field("ops", &ops(&self.ops))
            .field(
                "contributions",
                &self
                    .contributions
                    .iter()
                    .map(|r| (r.kind, r.positive, r.negative, r.f, r.q))
                    .collect::<Vec<_>>(),
            )
            .field("noise_rows", &noise(&self.noise_rows))
            .field("flicker_rows", &noise(&self.flicker_rows))
            .field(
                "integrators",
                &self
                    .integrators
                    .iter()
                    .map(|r| (r.residual, r.state))
                    .collect::<Vec<_>>(),
            )
            .field(
                "delay_taps",
                &self
                    .delay_taps
                    .iter()
                    .map(|r| (r.td, r.launch, r.output))
                    .collect::<Vec<_>>(),
            )
            .field("limiter_count", &self.limiter_count);
        if !self.laplace_sites.is_empty() {
            let bits = |poly: &[f64]| poly.iter().map(|k| k.to_bits()).collect::<Vec<_>>();
            let sites: Vec<_> = self
                .laplace_sites
                .iter()
                .map(|s| {
                    (
                        s.input,
                        s.output,
                        bits(&s.numerator),
                        bits(&s.denominator),
                        &s.tolerance,
                    )
                })
                .collect();
            law.field("laplace_sites", &sites);
        }
        if self.slots > 0 || !self.events.is_empty() || !self.ramps.is_empty() {
            law.field("slots", &self.slots)
                .field("events", &self.events)
                .field("ramps", &self.ramps);
        }
        if !self.latches.is_empty() {
            law.field("latches", &self.latches);
        }
        if self.integrators.iter().any(|r| r.ic.is_some()) {
            law.field("ic", &self.integrator_ics().collect::<Vec<_>>());
        }
        law.finish()
    }
}

impl TypedAnalogIr {
    /// FNV-1a identity of the elaborated law, independent of source locations.
    pub fn fingerprint(&self) -> u64 {
        Self::hash_law(&format!("{self:?}"))
    }

    /// IR portion of the legacy typed-device checkpoint identity. That
    /// writer hashed the expanded, span-free law before appending temperature.
    pub fn legacy_fingerprint(&self) -> u64 {
        Self::hash_law(&format!("{self:#?}"))
    }

    fn hash_law(law: &str) -> u64 {
        law.bytes().fold(0xcbf29ce484222325, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
        })
    }

    /// External terminals declared by the top module, including unused ports.
    pub fn top_ports(&self) -> &[String] {
        &self.top_ports
    }

    /// Voltage input order, also used for Jacobian columns and branch terminals.
    pub fn nodes(&self) -> &[String] {
        &self.nodes
    }

    /// Surviving contributions in evaluation order, additive within each branch.
    pub fn contributions(&self) -> &[Contribution] {
        &self.contributions
    }

    /// White current noise sources in elaboration order.
    pub fn noise_rows(&self) -> &[NoiseRow] {
        &self.noise_rows
    }

    /// Power-law current noise sources in elaboration order.
    pub fn flicker_rows(&self) -> &[NoiseRow] {
        if zams_api::noise::report_declaration(self.noise_capability()) {
            &[]
        } else {
            &self.flicker_rows
        }
    }

    /// Whether this law declares a flicker process, independent of its power
    /// at any particular operating point.
    pub fn noise_capability(&self) -> zams_api::noise::NoiseCapability {
        if self.flicker_rows.is_empty() {
            zams_api::noise::NoiseCapability::WhiteOnly
        } else {
            zams_api::noise::NoiseCapability::Colored
        }
    }

    /// Source locations of the idt states, in evaluator input order after the voltages.
    pub fn integrator_sites(&self) -> impl ExactSizeIterator<Item = Span> + '_ {
        self.integrators.iter().map(|eq| eq.span)
    }

    /// The last evaluator inputs are the delayed outputs, in this order.
    pub fn delay_taps(&self) -> &[DelayTapSite] {
        &self.delay_taps
    }

    /// Unconditional transfer functions in dependency order.
    pub fn laplace_sites(&self) -> &[LaplaceSite] {
        &self.laplace_sites
    }

    fn require_bound_laplace(&self) -> Result<(), Diagnostic> {
        if let Some(site) = self.laplace_sites.first().filter(|_| !self.laplace_bound) {
            return Err(error(
                site.span,
                "unbound Laplace site requires a solver transfer stamp",
            ));
        }
        Ok(())
    }

    /// Bind each site to its solver-allocated (launch, output) unknowns.
    /// The returned local current law stamps -u(x) on the launch row and
    /// reads the output voltage. The solver supplies both unit diagonals,
    /// the transport equation, and all accepted-step history.
    pub fn bind_delay_taps<N>(
        mut self,
        mut nodes: Vec<N>,
        mut allocate: impl FnMut(DelayTapSite) -> Result<(N, N), Diagnostic>,
    ) -> Result<(Self, Vec<N>), Diagnostic> {
        if nodes.len() != self.nodes.len() {
            return Err(error(
                Span::default(),
                "expected one terminal per typed node",
            ));
        }
        for (i, site) in std::mem::take(&mut self.delay_taps).into_iter().enumerate() {
            let (a, y) = allocate(site)?;
            let launch = nodes.len();
            nodes.extend([a, y]);
            self.nodes
                .extend([format!("@absdelay[{i}].a"), format!("@absdelay[{i}].y")]);
            self.ops[site.output].0 = Op::Voltage(Some(launch + 1), None);
            self.contributions.push(Contribution {
                branch: BranchId::default(),
                always_present: true,
                kind: AccessKind::Current,
                positive: Some(launch),
                negative: None,
                f: site.launch,
                q: None,
                span: site.span,
            });
        }
        Ok((self, nodes))
    }

    /// Node voltages, idt states, delay outputs, event slots and transition outputs.
    pub fn input_count(&self) -> usize {
        self.slot_offset() + self.slots + self.ramps.len()
    }
    fn slot_offset(&self) -> usize {
        self.nodes.len() + self.integrators.len() + self.delay_taps.len()
    }
    pub fn integrator_ics(&self) -> impl Iterator<Item = Option<f64>> + '_ {
        self.integrators.iter().map(|s| s.ic)
    }

    /// Charge contributed directly to branches, excluding private idt rows.
    pub fn has_branch_charge(&self) -> bool {
        self.contributions.iter().any(|row| row.q.is_some())
    }

    pub fn capabilities(&self) -> Capabilities {
        let mut bits = if !self.integrators.is_empty() || self.has_branch_charge() {
            Capabilities::DDT
        } else if self.delay_taps.is_empty() && self.laplace_sites.is_empty() {
            Capabilities::MEMORYLESS
        } else {
            0
        };
        if !self.laplace_sites.is_empty() {
            bits |= Capabilities::LAPLACE;
        }
        if !self.delay_taps.is_empty() {
            bits |= Capabilities::ABSDELAY;
        }
        if !self.integrators.is_empty() {
            bits |= Capabilities::IDT;
        }
        if !self.events.is_empty() {
            bits |= Capabilities::EVENTS;
        }
        if !self.ramps.is_empty() {
            bits |= Capabilities::TRANSITION;
        }
        if bits & (Capabilities::EVENTS | Capabilities::TRANSITION) != 0 {
            bits &= !Capabilities::MEMORYLESS;
        }
        if bits & (Capabilities::EVENTS | Capabilities::TRANSITION | Capabilities::IDT) != 0
            && self.integrator_ics().all(|ic| ic.is_some())
        {
            bits |= Capabilities::CHECKPOINT;
        }
        if self.limiter_count > 0 {
            bits |= Capabilities::LIMEXP;
        }
        if self.ops.iter().any(|(op, _)| op.is_piecewise()) {
            bits |= Capabilities::PIECEWISE;
        }
        // Smooth current/charge stamps replay their analytic Jacobians at any bias.
        if bits
            & (Capabilities::PIECEWISE
                | Capabilities::EVENTS
                | Capabilities::TRANSITION
                | Capabilities::IDT
                | Capabilities::ABSDELAY
                | Capabilities::LAPLACE)
            == 0
            && !self.contributions.is_empty()
            && self
                .contributions
                .iter()
                .all(|r| r.kind == AccessKind::Current)
        {
            bits |= Capabilities::ADJOINT;
        }
        if (self.has_absdelay || !self.laplace_sites.is_empty())
            && bits & (Capabilities::PIECEWISE | Capabilities::IDT) == 0
        {
            bits |= Capabilities::CHECKPOINT;
        }
        Capabilities(bits)
    }

    /// Validate a local stamp for a solver that only binds explicit differential
    /// voltage guards. Implicit comparisons always require expression support.
    pub fn validate_current_law(&self) -> Result<(), Diagnostic> {
        self.require_voltage_guards()?;
        self.validate_current_law_with_expr_crossings()
    }

    /// Validate a local stamp whose solver also schedules the guards from
    /// [`Self::expr_crossings`] using [`Self::eval_expr_crossing`].
    pub fn validate_current_law_with_expr_crossings(&self) -> Result<(), Diagnostic> {
        self.require_bound_laplace()?;
        if let Some(site) = self.delay_taps.first() {
            return Err(error(
                site.span,
                "absdelay requires binding solver delay taps before stamping a local current law",
            ));
        }
        let solver_features = Capabilities::TRAL | Capabilities::ADJOINT | Capabilities::CHECKPOINT;
        let mut local = self.capabilities().bits()
            & !(solver_features
                | Capabilities::EVENTS
                | Capabilities::TRANSITION
                | Capabilities::PIECEWISE
                | Capabilities::IDT
                | Capabilities::LIMEXP);
        let expected = if self.laplace_bound || !self.events.is_empty() || !self.ramps.is_empty() {
            local &= !Capabilities::LAPLACE;
            0
        } else {
            Capabilities::MEMORYLESS
        };
        if local != expected && local != Capabilities::DDT {
            return Err(error(
                Span::default(),
                "unsupported typed device capabilities",
            ));
        }
        self.validate_current_contributions()?;
        self.validate_current_continuity()
    }

    /// Check branch kinds after voltage binding, even when transport taps
    /// still await solver allocation.
    pub fn validate_current_contributions(&self) -> Result<(), Diagnostic> {
        if self.contributions.is_empty() {
            return Err(error(self.top_span, "expected a current contribution"));
        }
        if let Some(row) = self
            .contributions
            .iter()
            .find(|row| row.kind != AccessKind::Current)
        {
            return Err(error(
                row.span,
                "typed device requires an I(p,n) contribution",
            ));
        }
        Ok(())
    }

    /// Whether a deterministic stamp needs an implicit reference terminal.
    pub fn uses_reference(&self) -> bool {
        self.contributions
            .iter()
            .any(|c| c.positive.is_none() || c.negative.is_none())
            || self
                .ops
                .iter()
                .any(|(op, _)| matches!(op, Op::Voltage(None, _) | Op::Voltage(_, None)))
    }

    // Only finite, bias- and temperature-independent arithmetic can establish
    // a constant gain or switching threshold. Preserve integer semantics.
    fn constant_values(&self) -> Vec<Option<f64>> {
        let mut constants = vec![None; self.ops.len()];
        for (i, &(op, _)) in self.ops.iter().enumerate() {
            constants[i] = op.constant_value(|r| constants[r]);
        }
        constants
    }

    // Check only instructions guaranteed to execute. An unknown guard defers
    // domain checks to the VM, which knows the active path at each bias.
    pub(crate) fn validate_constant_domains(&self) -> Result<(), Diagnostic> {
        let noise = self.noise_rows.iter().chain(&self.flicker_rows);
        for ops in std::iter::once(&self.ops).chain(noise.map(|row| &row.ops)) {
            let mut constants = vec![None; ops.len()];
            let mut i = 0;
            while i < ops.len() {
                let (op, span) = ops[i];
                let problem = match op {
                    Op::Guard { cond, when, end }
                        if constants[cond].map(|v| v != 0.) != Some(when) =>
                    {
                        i = end;
                        continue;
                    }
                    Op::Integer(IntegerOp::Div, _, b) => {
                        constants[b].and_then(|v| Binary::Div.domain_error(v))
                    }
                    Op::Binary(op, _, b) => constants[b].and_then(|v| op.domain_error(v)),
                    _ => None,
                };
                if let Some(message) = problem {
                    return Err(error(span, message));
                }
                constants[i] = match op {
                    Op::Select { cond, yes, no } => {
                        constants[cond].and_then(|v| constants[if v != 0. { yes } else { no }])
                    }
                    _ => op.constant_value(|r| constants[r]),
                };
                i += 1;
            }
        }
        Ok(())
    }

    // Recognize k * operand structurally, including parameter arithmetic.
    // A zero slope at a particular bias does not prove a constant gain.
    fn scaled_operands(&self) -> Vec<Option<(f64, usize)>> {
        let constants = self.constant_values();
        let mut scaled = vec![None; self.ops.len()];
        for (i, &(op, _)) in self.ops.iter().enumerate() {
            scaled[i] = match op {
                Op::Unary(Unary::Neg, arg) => Some((-1., arg)),
                Op::Binary(Binary::Mul, a, b) => constants[a]
                    .map(|k| (k, b))
                    .or_else(|| constants[b].map(|k| (k, a))),
                Op::Binary(Binary::Div, a, b) => {
                    constants[b].filter(|&k| k != 0.).map(|k| (k.recip(), a))
                }
                // Register zero is the absent charge in a static + ddt sum.
                Op::Binary(Binary::Add, 0, arg) | Op::Binary(Binary::Add | Binary::Sub, arg, 0) => {
                    Some((1., arg))
                }
                _ => None,
            };
        }
        scaled
    }

    /// Certify constant current slopes for memoryless laws made of fixed
    /// gains and voltage differences. Noise powers have separate registers.
    pub fn has_constant_jacobian(&self) -> bool {
        if !self.capabilities().contains(Capabilities::MEMORYLESS) {
            return false;
        }
        let scaled = self.scaled_operands();
        self.contributions.iter().all(|row| {
            let mut r = row.f;
            while let Some((gain, arg)) = scaled[r] {
                if !gain.is_finite() {
                    return false;
                }
                r = arg;
            }
            matches!(self.ops[r].0, Op::Voltage(..) | Op::Constant(_))
        })
    }

    /// Move ordinary positive two-terminal capacitors into the solver's
    /// linear charge matrix. Leave controlled and nonlinear charges in the VM.
    pub fn extract_capacitors(&mut self, mut stamp: impl FnMut(Option<usize>, Option<usize>, f64)) {
        let scaled = self.scaled_operands();
        for row in &mut self.contributions {
            let Some(mut q) = row.q else { continue };
            if row.kind != AccessKind::Current || row.positive == row.negative {
                continue;
            }
            let mut c = 1.;
            while let Some((factor, arg)) = scaled[q] {
                c *= factor;
                q = arg;
            }
            if let Op::Voltage(p, n) = self.ops[q].0 {
                if (p, n) == (row.positive, row.negative) && c > 0. && c.is_finite() {
                    stamp(p, n, c);
                    row.q = None;
                }
            }
        }
    }

    /// Structural voltage and state dependencies of each branch charge, including the reference
    /// terminal (`None`). A zero slope at one bias does not remove a dependency.
    pub fn charge_inputs(&self) -> Vec<Vec<Option<usize>>> {
        self.register_inputs(self.contributions.iter().map(|row| row.q))
    }

    /// Structural dependencies of branch currents in contribution order,
    /// followed by the residual of each integrator in site order.
    pub fn current_inputs(&self) -> Vec<Vec<Option<usize>>> {
        self.register_inputs(
            self.contributions
                .iter()
                .map(|row| Some(row.f))
                .chain(self.integrators.iter().map(|eq| Some(eq.residual))),
        )
    }

    fn register_inputs(
        &self,
        registers: impl Iterator<Item = Option<usize>> + Clone,
    ) -> Vec<Vec<Option<usize>>> {
        let mut inputs = vec![Vec::new(); registers.clone().count()];
        let mut depends = vec![false; self.ops.len()];
        for col in (0..self.input_count()).map(Some).chain([None]) {
            for (i, &(op, _)) in self.ops.iter().enumerate() {
                depends[i] = match op {
                    Op::Constant(_) | Op::Temperature | Op::ThermalVoltage | Op::Guard { .. } => {
                        false
                    }
                    Op::Select { cond, yes, no } => depends[cond] || depends[yes] || depends[no],
                    Op::Voltage(p, n) => p != n && (p == col || n == col),
                    Op::Time => false,
                    Op::Slot(i) => col == Some(self.slot_offset() + i),
                    Op::Transition(i) => col == Some(self.slot_offset() + self.slots + i),
                    Op::State(site) => col == Some(self.nodes.len() + site),
                    Op::Laplace(site) => depends[self.laplace_sites[site].input],
                    Op::Delayed(site) => {
                        col == Some(self.nodes.len() + self.integrators.len() + site)
                    }
                    Op::Unary(_, arg) | Op::LimExp { arg, .. } => depends[arg],
                    Op::Math(_, a, b)
                    | Op::Binary(_, a, b)
                    | Op::Integer(_, a, b)
                    | Op::PowSlope(_, a, b) => depends[a] || depends[b],
                };
            }
            for (cols, register) in inputs.iter_mut().zip(registers.clone()) {
                if register.is_some_and(|r| depends[r]) {
                    cols.push(col);
                }
            }
        }
        inputs
    }

    fn emit(&mut self, op: Op, span: Span) -> usize {
        let index = self.ops.len();
        self.ops.push((op, span));
        index
    }

    pub(crate) fn finish_nodes(&mut self, index: NodeIndex) {
        let nodes = index.into_inner();
        self.nodes.resize(nodes.len(), String::new());
        for (name, id) in nodes {
            self.nodes[id] = name;
        }
    }

    pub(crate) fn lower_stmt(
        &mut self,
        slots: &BTreeMap<String, usize>,
        stmt: &AnalogStmt,
        (instance, instance_path): (usize, &str),
        map: &crate::elab::BranchResolver<'_>,
        nodes: &NodeIndex,
        bindings: crate::ir::EmitScope<'_>,
    ) -> Result<(), Diagnostic> {
        let locals = self.slot_locals(slots, bindings.variables);
        self.statement(
            stmt,
            Scope {
                instance,
                instance_path,
                variables: bindings.variables,
                slots,
                in_event: false,
                locals: &locals,
                map,
                nodes,
                params: bindings.params,
                nature_tolerances: bindings.nature_tolerances,
                conditional: false,
                assigned: None,
                noise_power: false,
                differentiating: false,
            },
        )
    }

    fn statement(&mut self, stmt: &AnalogStmt, scope: Scope<'_>) -> Result<(), Diagnostic> {
        match stmt {
            AnalogStmt::Block { stmts, .. } => {
                for stmt in stmts {
                    self.statement(stmt, scope)?;
                }
            }
            AnalogStmt::Contribute { lhs, rhs, .. } => {
                if scope.in_event {
                    return Err(error(lhs.span, "event bodies require assignments"));
                }
                let ((positive, negative), name_offset) = scope.terminals(lhs)?;
                if positive == negative {
                    crate::elab::check_shorted_branch(lhs, rhs, scope.params)?;
                    // A redundant V(p,p) = 0 would allocate an unconstrained
                    // branch current and a singular KVL equation.
                    if lhs.kind == AccessKind::Voltage {
                        return Ok(());
                    }
                }
                let branch = (lhs.kind == AccessKind::Current && !scope.conditional)
                    .then_some((positive, negative));
                let parts = self.expression(rhs, scope, branch)?;
                self.contributions.push(Contribution {
                    branch: BranchId {
                        instance: scope.instance,
                        name_offset,
                    },
                    always_present: true,
                    kind: lhs.kind,
                    span: lhs.span,
                    positive,
                    negative,
                    f: parts.f,
                    q: parts.q,
                });
            }
            AnalogStmt::Empty(_) => {}
            AnalogStmt::SystemTask(call) => {
                return Err(error(
                    call.span(),
                    "the native evaluator does not support $bound_step or $discontinuity system tasks",
                ));
            }
            AnalogStmt::Assign { lhs, rhs, span } => {
                if scope.in_event && !scope.slots.contains_key(lhs) {
                    return Err(error(
                        *span,
                        "event assignment requires a persistent variable",
                    ));
                }
                if !scope.in_event && scope.slots.contains_key(lhs) {
                    return Err(error(
                        *span,
                        "event state may only be assigned in event bodies",
                    ));
                }
                let mut value = self.lower_expr(
                    rhs,
                    Scope {
                        assigned: Some(lhs),
                        ..scope
                    },
                )?;
                let kind = scope.variables[lhs];
                if kind == NumericKind::Integer && !rhs.is_i32_literal() {
                    let round = Unary::Round {
                        bias_dependent: !value.constant,
                    };
                    value.f = self.emit(Op::Unary(round, value.scalar_arg(*span)?), *span);
                }
                scope
                    .locals
                    .borrow_mut()
                    .insert(lhs.clone(), value.with_kind(kind));
            }
            AnalogStmt::For(header) => return Err(error(header.span, "unexpanded analog for")),
            AnalogStmt::If {
                cond,
                then_branch,
                else_branch,
                span,
            } => {
                self.conditional_statement(
                    cond,
                    then_branch,
                    else_branch.as_deref(),
                    *span,
                    scope,
                )?;
            }
            AnalogStmt::Event { event, body, span } => self.event(event, body, *span, scope)?,
        }
        Ok(())
    }

    fn conditional_statement(
        &mut self,
        cond: &Expr,
        then_branch: &AnalogStmt,
        else_branch: Option<&AnalogStmt>,
        span: Span,
        scope: Scope<'_>,
    ) -> Result<(), Diagnostic> {
        let scope = scope.conditional();
        if let Ok(predicate) = fold_constant(cond, scope.params) {
            // Validate both arms under conditional restrictions. Discard even
            // the registers and node bindings of the inactive arm.
            let incoming = scope.locals.clone();
            for (when, body) in [(true, Some(then_branch)), (false, else_branch)] {
                if let Some(body) = body {
                    if when == (predicate.value != 0.) {
                        self.statement(body, scope)?;
                    } else {
                        let inactive = Scope {
                            locals: &incoming,
                            nodes: &NodeIndex::default(),
                            ..scope
                        };
                        Self::default().statement(body, inactive)?;
                    }
                }
            }
            return Ok(());
        }

        let test = self.lower_expr(cond, scope)?.scalar_arg(cond.span())?;
        // A missing current or additive term supplies zero. Track source
        // presence independently, since an explicit V <+ 0 is a short.
        struct Join {
            row: Contribution,
            values: [usize; 2],
        }
        let mut presence = BTreeMap::new();
        let mut indices = BTreeMap::new();
        let mut joined = Vec::new();
        // Each arm sees the same incoming register bindings. Registers
        // defined inside a guard can only escape via a matching Select.
        let paths = [scope.locals.clone(), scope.locals.clone()];
        for (arm, body) in [Some(then_branch), else_branch].into_iter().enumerate() {
            if let Some(body) = body {
                // A nested join can mask incoming rows. Let only the
                // selected arm's changes escape its guard.
                let incoming: Vec<_> = self
                    .contributions
                    .iter()
                    .skip(scope.instance)
                    .map(|r| r.f)
                    .collect();
                self.guarded(test, arm == 0, span, |ir| {
                    let start = ir.contributions.len();
                    ir.statement(
                        body,
                        Scope {
                            locals: &paths[arm],
                            ..scope
                        },
                    )?;
                    let rows = ir.contributions.split_off(start);
                    ir.reset_incoming(scope.instance, &rows, span);
                    let live = Contribution::surviving(&rows);
                    for (row, keep) in rows.into_iter().zip(live) {
                        if !keep {
                            continue;
                        }
                        let (positive, mut value) = (row.positive, row.f);
                        let key = (row.kind, row.branch_key());
                        presence.entry(key).or_insert([false; 2])[arm] |= row.always_present;
                        // Keep oriented KCL rows separate, but account for both
                        // directions when deciding whether a kind is guaranteed.
                        let orientation = (row.kind == AccessKind::Current).then_some(positive);
                        let i = *indices.entry((key, orientation)).or_insert_with(|| {
                            joined.push(Join {
                                row,
                                values: [0; 2],
                            });
                            joined.len() - 1
                        });
                        let join = &mut joined[i];
                        if positive != join.row.positive {
                            value = ir.emit(Op::Unary(Unary::Neg, value), span);
                        }
                        let slot = &mut join.values[arm];
                        *slot = if *slot == 0 {
                            value
                        } else {
                            ir.emit(Op::Binary(Binary::Add, *slot, value), span)
                        };
                    }
                    Ok(())
                })?;
                for (i, before) in (scope.instance..).zip(incoming) {
                    let after = self.contributions[i].f;
                    if before != after {
                        let (yes, no) = if arm == 0 {
                            (after, before)
                        } else {
                            (before, after)
                        };
                        self.contributions[i].f = self.emit(
                            Op::Select {
                                cond: test,
                                yes,
                                no,
                            },
                            span,
                        );
                    }
                }
            }
        }
        let [yes, no] = paths.map(RefCell::into_inner);
        for (name, mut a) in yes {
            let Some(b) = no.get(&name) else { continue };
            if a.f != b.f || a.q != b.q {
                if a.q.is_some() || b.q.is_some() {
                    return Err(error(
                        span,
                        "conditional assignment of a ddt term is unsupported",
                    ));
                }
                a.f = self.emit(
                    Op::Select {
                        cond: test,
                        yes: a.f,
                        no: b.f,
                    },
                    span,
                );
                a.constant = false;
            }
            scope.locals.borrow_mut().insert(name, a);
        }
        for Join {
            mut row,
            values: [yes, no],
        } in joined
        {
            row.always_present = presence[&(row.kind, row.branch_key())] == [true, true];
            row.f = self.emit(
                Op::Select {
                    cond: test,
                    yes,
                    no,
                },
                span,
            );
            self.contributions.push(row);
        }
        Ok(())
    }

    // Even a write superseded inside this arm resets the incoming
    // opposite kind (e.g. I; if (c) { V; I; }). Nested conditional
    // writes have already masked their incoming values at their joins.
    fn reset_incoming(&mut self, instance: usize, rows: &[Contribution], span: Span) {
        let resets: std::collections::BTreeSet<_> = rows
            .iter()
            .filter(|r| r.always_present)
            .map(|r| {
                let opposite = match r.kind {
                    AccessKind::Current => AccessKind::Voltage,
                    AccessKind::Voltage => AccessKind::Current,
                };
                (r.branch_key(), opposite)
            })
            .collect();
        for (i, row) in self.contributions.iter_mut().enumerate().skip(instance) {
            if !resets.contains(&(row.branch_key(), row.kind)) {
                continue;
            }
            row.f = 0;
            // Charge and noise rows are unconditional, so their indices
            // remain stable until the final source-kind pass.
            if row.q.is_some()
                || self
                    .noise_rows
                    .iter()
                    .chain(&self.flicker_rows)
                    .any(|n| n.contribution == i)
            {
                self.conditional_state_resets.entry(i).or_insert(span);
            }
        }
    }

    // Run once after flattening, before any validation or solver-owned rows.
    // Analog operators still execute unconditionally. Only the contribution
    // (including its charge and noise) is reset on a change of source kind.
    pub(crate) fn resolve_contribution_kinds(&mut self) -> Result<(), Diagnostic> {
        let live = Contribution::surviving(&self.contributions);
        for (i, span) in std::mem::take(&mut self.conditional_state_resets) {
            if live[i] {
                return Err(error(
                    span,
                    "conditional reset of charge or noise is unsupported",
                ));
            }
        }
        self.noise_rows.retain(|row| live[row.contribution]);
        self.flicker_rows.retain(|row| live[row.contribution]);
        let mut live = live.into_iter();
        self.contributions.retain(|_| live.next().unwrap());
        Ok(())
    }

    // A surviving voltage branch needs a KVL equation on every path.
    pub(crate) fn validate_voltage_branches(&self) -> Result<(), Diagnostic> {
        let voltages = self
            .contributions
            .iter()
            .filter(|r| r.kind == AccessKind::Voltage);
        let fixed: std::collections::BTreeSet<_> = voltages
            .clone()
            .filter(|r| r.always_present)
            .map(Contribution::branch_key)
            .collect();
        if fixed.is_empty() && voltages.clone().next().is_none() {
            return Ok(());
        }
        let mut fixed = fixed;
        for row in &self.contributions {
            if row.kind == AccessKind::Current {
                fixed.remove(&row.branch_key());
            }
        }
        for row in voltages {
            if !fixed.contains(&row.branch_key()) {
                return Err(error(
                    row.span,
                    "path-dependent voltage source activation is unsupported",
                ));
            }
        }
        Ok(())
    }

    fn guarded<T>(
        &mut self,
        cond: usize,
        when: bool,
        span: Span,
        body: impl FnOnce(&mut Self) -> Result<T, Diagnostic>,
    ) -> Result<T, Diagnostic> {
        let start = self.emit(Op::Guard { cond, when, end: 0 }, span);
        let value = body(self)?;
        self.ops[start].0 = Op::Guard {
            cond,
            when,
            end: self.ops.len(),
        };
        Ok(value)
    }

    fn select_expr(
        &mut self,
        predicate: Parts,
        span: Span,
        then_expr: impl FnOnce(&mut Self) -> Result<Parts, Diagnostic>,
        else_expr: impl FnOnce(&mut Self) -> Result<Parts, Diagnostic>,
    ) -> Result<Parts, Diagnostic> {
        let cond = predicate.scalar_arg(span)?;
        let yes = self.guarded(cond, true, span, then_expr)?;
        let no = self.guarded(cond, false, span, else_expr)?;
        Ok(Parts::scalar(
            self.emit(
                Op::Select {
                    cond,
                    yes: yes.f,
                    no: no.f,
                },
                span,
            ),
            predicate.constant && yes.constant && no.constant,
        )
        .with_kind(yes.kind.promote(no.kind)))
    }

    fn lower_expr(&mut self, expr: &Expr, scope: Scope<'_>) -> Result<Parts, Diagnostic> {
        self.expression(expr, scope, None)
    }

    // Only sums, differences, and unary signs preserve an independent additive source.
    fn expression(
        &mut self,
        expr: &Expr,
        scope: Scope<'_>,
        noise_branch: Option<Terminals>,
    ) -> Result<Parts, Diagnostic> {
        let span = expr.span();
        let parts = match expr {
            Expr::Number(value, literal) => self.constant(*value, span)?.with_kind(literal.kind),
            Expr::Ident(name, _) if name.starts_with('$') => self.call(name, &[], scope, span)?,
            Expr::Ident(name, _) => {
                if let Some(&value) = scope.locals.borrow().get(name) {
                    // Conditional expressions and statement joins select only f.
                    // Apply the same restriction as a direct ddt call before
                    // a local can carry a charge into either kind of selection.
                    if scope.conditional && value.q.is_some() {
                        return Err(error(
                            span,
                            format!("conditional use of analog variable '{name}' containing a ddt term is unsupported"),
                        ));
                    }
                    if scope.noise_power || scope.differentiating {
                        return Err(error(
                            span,
                            format!(
                                "analog variable '{name}' is unsupported in noise or ddx operands"
                            ),
                        ));
                    }
                    return Ok(value);
                }
                let number = scope
                    .params
                    .get(name)
                    .ok_or_else(|| error(span, format!("unresolved parameter '{name}'")))?;
                self.constant(number.value, span)?.with_kind(number.kind)
            }
            Expr::Branch(branch) => {
                let ((p, n), _) = scope.terminals(branch)?;
                if branch.kind != AccessKind::Voltage {
                    let probe = match &branch.n {
                        Some(n) => format!("I({},{n})", branch.p),
                        None => format!("I({})", branch.p),
                    };
                    return Err(error(
                        span,
                        format!("cannot evaluate {probe}: branch current reads require a current unknown"),
                    ));
                }
                if p == n {
                    Parts::scalar(0, true)
                } else {
                    Parts::scalar(self.emit(Op::Voltage(p, n), span), false)
                }
            }
            Expr::Unary { op, expr, .. } => {
                let branch = if matches!(op, UnaryOp::Not | UnaryOp::BitNot) {
                    None
                } else {
                    noise_branch
                };
                let arg = self.expression(expr, scope, branch)?;
                match op {
                    UnaryOp::Pos => arg,
                    UnaryOp::Neg if arg.kind == NumericKind::Integer => {
                        let f = self.emit(Op::Unary(Unary::IntegerNeg, arg.f), span);
                        Parts { f, ..arg }
                    }
                    UnaryOp::Neg => {
                        let mut neg = |slot| self.emit(Op::Unary(Unary::Neg, slot), span);
                        Parts {
                            f: neg(arg.f),
                            q: arg.q.map(neg),
                            ..arg
                        }
                    }
                    UnaryOp::Not | UnaryOp::BitNot => {
                        let kind = arg.kind.unary(*op).map_err(|msg| error(span, msg))?;
                        let op = if *op == UnaryOp::Not {
                            Unary::Not
                        } else {
                            Unary::BitNot
                        };
                        Parts::scalar(
                            self.emit(Op::Unary(op, arg.scalar_arg(span)?), span),
                            arg.constant,
                        )
                        .with_kind(kind)
                    }
                }
            }
            Expr::Binary {
                op: op @ (Binary::And | Binary::Or),
                lhs,
                rhs,
                ..
            } => {
                let scope = scope.conditional();
                let test = self.lower_expr(lhs, scope)?;
                let rhs_bool = |ir: &mut Self| {
                    let b = ir.lower_expr(rhs, scope)?;
                    Ok(Parts::scalar(
                        ir.emit(Op::Binary(Binary::Ne, b.f, 0), span),
                        b.constant,
                    ))
                };
                if *op == Binary::And {
                    self.select_expr(test, span, rhs_bool, |_| Ok(Parts::scalar(0, true)))?
                } else {
                    self.select_expr(test, span, |ir| ir.constant(1., span), rhs_bool)?
                }
                .with_kind(NumericKind::Integer)
            }
            Expr::Binary { op, lhs, rhs, .. } => {
                let branch = if matches!(op, Binary::Add | Binary::Sub) {
                    noise_branch
                } else {
                    None
                };
                // Reversing an independent current source leaves its power unchanged.
                let a = self.expression(lhs, scope, branch)?;
                let b = self.expression(rhs, scope, branch)?;
                // A real operand prevents lowering to a modulo instruction.
                // Preserve the more specific zero-divisor error in that case.
                if *op == Binary::Mod
                    && a.kind.promote(b.kind) == NumericKind::Real
                    && fold_constant(rhs, scope.params).is_ok_and(|n| n.value == 0.)
                {
                    return Err(error(
                        span,
                        "modulo by zero (expected nonzero integer divisor)",
                    ));
                }
                self.binary(*op, a, b, span)?
            }
            Expr::Call { name, args, .. }
                if matches!(name.as_str(), "white_noise" | "flicker_noise") =>
            {
                if scope.differentiating {
                    return Err(error(
                        span,
                        format!("{name} inside ddx is not a smooth local expression"),
                    ));
                }
                let branch = noise_branch.ok_or_else(|| {
                    if let Some(variable) = scope.assigned {
                        let refusal = zams_api::support::binding_error(
                            zams_api::support::Kind::SharedNoise,
                            variable,
                        );
                        Diagnostic::error(refusal.code, span, refusal.to_string())
                    } else {
                        error(
                            span,
                            format!(
                                "{name} requires an unconditional additive I(p,n) contribution"
                            ),
                        )
                    }
                })?;
                self.noise_source(name, branch, args, scope, span)?;
                Parts::scalar(0, true)
            }
            Expr::Call { name, .. } if name == "$param_given" => {
                let number = fold_constant(expr, scope.params)
                    .map_err(|err| err.diagnostic("VAMS-TYPE001", "invalid $param_given"))?;
                self.constant(number.value, span)?.with_kind(number.kind)
            }
            Expr::Call { name, args, .. } => self.call(name, args, scope, span)?,
            Expr::Ternary {
                cond,
                then_expr,
                else_expr,
                ..
            } => {
                let scope = scope.conditional();
                constant::check_ternary(then_expr, else_expr).map_err(|msg| error(span, msg))?;
                let predicate = self.lower_expr(cond, scope)?;
                self.select_expr(
                    predicate,
                    span,
                    |ir| ir.lower_expr(then_expr, scope),
                    |ir| ir.lower_expr(else_expr, scope),
                )?
            }
            Expr::Array(..) => return Err(error(span, "array in scalar expression")),
            Expr::StringLit(..) => {
                return Err(error(span, "unsupported string in scalar expression"))
            }
        };
        Ok(parts)
    }

    fn noise_source(
        &mut self,
        name: &str,
        (positive, negative): Terminals,
        args: &[Expr],
        scope: Scope<'_>,
        span: Span,
    ) -> Result<(), Diagnostic> {
        let (power, exponent, label) = noise_arguments(name, args, span)?;
        // Both roots share node bindings with the deterministic law, but run
        // in a separate register file only when the noise model is sampled.
        let mut ops = vec![(Op::Constant(0.), span)];
        std::mem::swap(&mut ops, &mut self.ops);
        let mut lower = |expr: &Expr| {
            self.lower_expr(
                expr,
                Scope {
                    noise_power: true,
                    ..scope
                },
            )?
            .scalar_arg(expr.span())
        };
        let power = lower(power);
        let exp = exponent.map(lower).transpose();
        std::mem::swap(&mut ops, &mut self.ops);
        let rows = if exponent.is_some() {
            &mut self.flicker_rows
        } else {
            &mut self.noise_rows
        };
        rows.push(NoiseRow {
            contribution: self.contributions.len(),
            positive,
            negative,
            label: label.map(str::to_owned),
            instance_path: scope.instance_path.to_owned(),
            span,
            ops,
            power: power?,
            exponent: exp?.unwrap_or(0),
        });
        Ok(())
    }

    fn constant(&mut self, value: f64, span: Span) -> Result<Parts, Diagnostic> {
        if !value.is_finite() {
            return Err(error(span, "expected finite scalar constant"));
        }
        Ok(Parts::scalar(self.emit(Op::Constant(value), span), true))
    }

    fn call(
        &mut self,
        name: &str,
        args: &[Expr],
        scope: Scope<'_>,
        span: Span,
    ) -> Result<Parts, Diagnostic> {
        let stateful = is_stateful(name);
        if scope.differentiating && (stateful || matches!(name, "ddx" | "limexp")) {
            return Err(error(
                span,
                format!("{name} inside ddx requires a smooth local expression"),
            ));
        }
        match (name, args) {
            ("$vt", [temperature]) => {
                let t = self.lower_expr(temperature, scope)?;
                let kelvin = t.scalar_arg(temperature.span())?;
                let scale = self.emit(Op::Constant(eval::K_OVER_Q), span);
                let voltage = self.emit(Op::Binary(Binary::Mul, kelvin, scale), span);
                return Ok(Parts::scalar(voltage, t.constant));
            }
            ("$vt", []) => return Ok(Parts::scalar(self.emit(Op::ThermalVoltage, span), true)),
            ("$temperature", []) => {
                return Ok(Parts::scalar(self.emit(Op::Temperature, span), true))
            }
            ("$abstime", []) if scope.in_event => {
                return Ok(Parts::scalar(self.emit(Op::Time, span), false))
            }
            ("$abstime", []) => {
                return Err(error(
                    span,
                    "$abstime requires simulation time, unavailable in the native evaluator",
                ));
            }
            _ => {}
        }
        if stateful && scope.noise_power {
            return Err(error(
                span,
                format!("{name} is unsupported in a noise power expression or exponent"),
            ));
        }
        if stateful && (scope.conditional || scope.in_event) {
            return Err(error(
                span,
                format!("{name} inside a conditional branch or condition is unsupported"),
            ));
        }
        // Diagnose malformed arguments before reporting native evaluator limitations.
        match (name, args) {
            ("ddt", [_, tol]) | ("idt", [_, _, _, tol]) => {
                resolve_tolerance(name, tol, scope.params, scope.nature_tolerances)?;
            }
            ("absdelay", [_, td, max]) => {
                // A varying td is legal with maxdelay in emitted Verilog-A.
                // Report invalid bounds before the native arity limitation.
                let limit = delay_duration(max, scope.params)?;
                if constant::check_constant(td, scope.params).is_ok()
                    && delay_duration(td, scope.params)? > limit
                {
                    return Err(error(
                        td.span(),
                        "absdelay td must be between zero and maxdelay",
                    ));
                }
            }
            ("slew", _) => crate::ir::validate_slew(args, span, scope.params)
                .map_err(|d| error(d.span, d.message))?,
            ("transition", _) => {
                return self.transition(args, span, scope);
            }
            _ => {}
        }
        if is_laplace(name) {
            return self.laplace(name, args, scope, span);
        }
        if is_binary_math(name) {
            let [a, b] = args else {
                return Err(error(span, arity(name, "two arguments", args.len())));
            };
            let a = self.lower_expr(a, scope)?;
            let b = self.lower_expr(b, scope)?;
            if let Some(op) = BinaryMath::named(name) {
                let slot = self.emit(Op::Math(op, a.scalar_arg(span)?, b.scalar_arg(span)?), span);
                let kind = a.kind.promote(b.kind).math_result(name);
                return Ok(Parts::scalar(slot, a.constant && b.constant).with_kind(kind));
            }
            // The math function pow() always uses real arithmetic.
            return self.binary(Binary::Pow, a.with_kind(NumericKind::Real), b, span);
        }
        let unary_arg = |ir: &mut Self| {
            let [arg] = args else {
                return Err(error(span, arity(name, "one argument", args.len())));
            };
            let arg = ir.lower_expr(arg, scope)?;
            Ok((arg.scalar_arg(span)?, arg))
        };
        let op = match name {
            "slew" if args.len() == 1 => {
                let (slot, arg) = unary_arg(self)?;
                return Ok(Parts::scalar(slot, arg.constant));
            }
            "idt" => {
                let [arg, rest @ ..] = args else {
                    return Err(error(
                        span,
                        "idt requires one argument or an initial condition",
                    ));
                };
                let ic = match rest {
                    [] => None,
                    [ic] => {
                        let value = fold_constant(ic, scope.params)
                            .map_err(|_| error(span, "idt initial condition must be constant"))?;
                        Some(value.value)
                    }
                    _ => return Err(error(
                        span,
                        "idt accepts one argument or an initial condition. Reset is unsupported",
                    )),
                };
                let u = self.lower_expr(arg, scope)?.scalar_arg(span)?;
                let residual = self.emit(Op::Unary(Unary::Neg, u), span);
                let state = self.emit(Op::State(self.integrators.len()), span);
                self.integrators.push(Integrator {
                    residual,
                    ic,
                    state,
                    span,
                });
                return Ok(Parts::scalar(state, false));
            }
            "ddx" => return self.ddx(args, scope, span),
            "absdelay" => {
                let [input, delay] = args else {
                    return Err(error(
                        span,
                        arity("absdelay(u, td)", "two arguments", args.len()),
                    ));
                };
                let td = delay_duration(delay, scope.params)?;
                let u = self.lower_expr(input, scope)?;
                let arg = u.scalar_arg(input.span())?;
                self.has_absdelay = true;
                if td == 0. {
                    return Ok(u.with_kind(NumericKind::Real));
                }
                let launch = self.emit(Op::Unary(Unary::Neg, arg), input.span());
                let output = self.emit(Op::Delayed(self.delay_taps.len()), span);
                self.delay_taps.push(DelayTapSite {
                    td,
                    span,
                    launch,
                    output,
                });
                return Ok(Parts::scalar(output, false));
            }
            "ddt" => {
                let (slot, _) = unary_arg(self)?;
                return Ok(Parts {
                    kind: NumericKind::Real,
                    f: 0,
                    q: Some(slot),
                    constant: false,
                });
            }
            "limexp" => {
                let (slot, arg) = unary_arg(self)?;
                let site = self.limiter_count;
                if !scope.noise_power {
                    self.limiter_count += 1;
                }
                return Ok(Parts::scalar(
                    self.emit(Op::LimExp { arg: slot, site }, span),
                    arg.constant,
                ));
            }
            _ => Unary::math(name)
                .ok_or_else(|| error(span, format!("unsupported function '{name}'")))?,
        };
        let (slot, arg) = unary_arg(self)?;
        let kind = arg.kind.math_result(name);
        let result = self.emit(Op::Unary(op.for_kind(kind), slot), span);
        Ok(Parts::scalar(result, arg.constant).with_kind(kind))
    }

    /// Differentiate the operand's freshly lowered DAG, sharing its primal registers.
    /// The derivative program contains ordinary scalar ops, so the VM's existing
    /// voltage seeds give the Jacobian of the derivative (including mixed partials).
    fn ddx(&mut self, args: &[Expr], scope: Scope<'_>, span: Span) -> Result<Parts, Diagnostic> {
        let [expr, variable] = args else {
            return Err(error(
                span,
                arity("ddx(expr, V(p))", "two arguments", args.len()),
            ));
        };
        let var_error = || {
            error(
                variable.span(),
                "ddx variable must be a single-ended voltage V(p)",
            )
        };
        let Expr::Branch(branch) = variable else {
            return Err(var_error());
        };
        if branch.kind != AccessKind::Voltage || branch.n.is_some() {
            return Err(var_error());
        }
        let ((Some(node), None), _) = scope.terminals(branch)? else {
            return Err(var_error());
        };
        let start = self.ops.len();
        let root = self
            .lower_expr(
                expr,
                Scope {
                    differentiating: true,
                    ..scope
                },
            )?
            .f;
        let end = self.ops.len();
        let mut derivatives = Vec::with_capacity(end - start);
        let one = self.emit(Op::Constant(1.), span);
        for i in start..end {
            let (op, loc) = self.ops[i];
            // A parameter expression can supply an integer (including zero)
            // exponent at a signed or zero base. Fold it before the power rule.
            let literal = |r: usize| match self.ops[r].0 {
                Op::Constant(x) => Some(x),
                _ => None,
            };
            if op.is_piecewise() {
                return Err(error(loc, "piecewise expression inside ddx"));
            }
            if let Some(value) = op.constant_value(literal) {
                self.ops[i].0 = Op::Constant(value);
                derivatives.push(0);
                continue;
            }
            let d = |r| if r == 0 { 0 } else { derivatives[r - start] };
            let derivative = match op {
                Op::Constant(_)
                | Op::Temperature
                | Op::ThermalVoltage
                | Op::Integer(..)
                | Op::Unary(Unary::IntegerNeg | Unary::IntegerAbs, _) => 0,
                Op::Voltage(p, n) if p == n => 0,
                Op::Voltage(p, _) if p == Some(node) => one,
                Op::Voltage(_, n) if n == Some(node) => self.emit(Op::Constant(-1.), loc),
                Op::Voltage(..) => 0,
                Op::Unary(Unary::Not | Unary::BitNot | Unary::Round { .. }, _)
                | Op::Select { .. }
                | Op::Guard { .. } => {
                    return Err(error(loc, "piecewise expression inside ddx"));
                }
                Op::Unary(op, a) => {
                    let da = d(a);
                    if da == 0 {
                        0
                    } else {
                        let slope = match op {
                            Unary::Neg => self.emit(Op::Constant(-1.), loc),
                            Unary::Exp => i,
                            Unary::Ln => self.diff_binary(Binary::Div, one, a, loc),
                            Unary::Sqrt => {
                                let half = self.emit(Op::Constant(0.5), loc);
                                self.diff_binary(Binary::Div, half, i, loc)
                            }
                            Unary::Sin => self.emit(Op::Unary(Unary::Cos, a), loc),
                            Unary::Cos => {
                                let sin = self.emit(Op::Unary(Unary::Sin, a), loc);
                                self.emit(Op::Unary(Unary::Neg, sin), loc)
                            }
                            Unary::Tanh => self.emit(Op::Unary(Unary::TanhSlope, a), loc),
                            Unary::Sinh => self.emit(Op::Unary(Unary::Cosh, a), loc),
                            Unary::Cosh => self.emit(Op::Unary(Unary::Sinh, a), loc),
                            Unary::Abs | Unary::TanhSlope => unreachable!(),
                            Unary::Not
                            | Unary::BitNot
                            | Unary::IntegerNeg
                            | Unary::IntegerAbs
                            | Unary::Round { .. } => unreachable!(),
                        };
                        self.diff_binary(Binary::Mul, da, slope, loc)
                    }
                }
                Op::Math(op, a, b) => {
                    let (da, db) = (d(a), d(b));
                    if da == 0 && db == 0 {
                        0
                    } else if matches!(op, BinaryMath::Hypot) {
                        let x = self.radial_term(a, i, da, loc);
                        let y = self.radial_term(b, i, db, loc);
                        self.sum_partials(x, y, loc)
                    } else {
                        debug_assert!(matches!(op, BinaryMath::Atan2));
                        // Use the VM's half-radius normalization. Scaling both
                        // inputs leaves the angle unchanged, but its partials
                        // require one factor of the scale by the chain rule.
                        let scale = self.emit(Op::Math(BinaryMath::Atan2Scale, a, b), loc);
                        let a = self.diff_binary(Binary::Mul, scale, a, loc);
                        let b = self.diff_binary(Binary::Mul, scale, b, loc);
                        let half = self.emit(Op::Constant(0.5), loc);
                        let x = self.diff_binary(Binary::Mul, half, a, loc);
                        let y = self.diff_binary(Binary::Mul, half, b, loc);
                        let radius = self.emit(Op::Math(BinaryMath::Hypot, x, y), loc);
                        let x = self.radial_term(b, radius, da, loc);
                        // Negate the coordinate before the origin guard. Both
                        // partials at the origin are +0 before applying seeds.
                        let neg_a = self.emit(Op::Unary(Unary::Neg, a), loc);
                        let y = self.radial_term(neg_a, radius, db, loc);
                        let cross = self.sum_partials(x, y, loc);
                        let quarter = self.emit(Op::Constant(0.25), loc);
                        let cross = self.diff_binary(Binary::Mul, quarter, cross, loc);
                        let slope = self.emit(Op::Math(BinaryMath::Atan2Slope, cross, radius), loc);
                        self.diff_binary(Binary::Mul, slope, scale, loc)
                    }
                }
                Op::Binary(op, a, b) => {
                    let (da, db) = (d(a), d(b));
                    match op {
                        Binary::Add | Binary::Sub => self.diff_binary(op, da, db, loc),
                        Binary::Mul => {
                            let left = self.diff_binary(Binary::Mul, da, b, loc);
                            let right = self.diff_binary(Binary::Mul, a, db, loc);
                            self.diff_binary(Binary::Add, left, right, loc)
                        }
                        Binary::Div => {
                            let right = self.diff_binary(Binary::Mul, i, db, loc);
                            let num = self.diff_binary(Binary::Sub, da, right, loc);
                            self.diff_binary(Binary::Div, num, b, loc)
                        }
                        // A fixed zero exponent can return -0 from ddx, but it
                        // cannot seed a domain-sensitive partial of an outer call.
                        Binary::Pow if i != root && matches!(self.ops[b].0, Op::Constant(0.)) => 0,
                        Binary::Pow => self.diff_power(a, b, da, db, one, loc),
                        _ => return Err(error(loc, "piecewise expression inside ddx")),
                    }
                }
                Op::Slot(_)
                | Op::Transition(_)
                | Op::Time
                | Op::LimExp { .. }
                | Op::State(_)
                | Op::Delayed(_)
                | Op::Laplace(_) => {
                    unreachable!("rejected while lowering ddx")
                }
                Op::PowSlope(..) => unreachable!("nested ddx is rejected"),
            };
            derivatives.push(derivative);
        }
        let f = if root == 0 {
            0
        } else {
            derivatives[root - start]
        };
        Ok(Parts::scalar(f, self.is_voltage_independent(f)))
    }

    fn is_voltage_independent(&self, root: usize) -> bool {
        // Shared subexpressions can occur many times in a derivative DAG.
        let mut pending = vec![root];
        let mut seen = std::collections::BTreeSet::new();
        while let Some(i) = pending.pop() {
            if seen.insert(i) {
                match self.ops[i].0 {
                    Op::Constant(_) | Op::ThermalVoltage | Op::Temperature => (),
                    Op::Unary(_, a) => pending.push(a),
                    Op::Math(_, a, b)
                    | Op::Binary(_, a, b)
                    | Op::Integer(_, a, b)
                    | Op::PowSlope(_, a, b) => pending.extend([a, b]),
                    _ => return false,
                }
            }
        }
        true
    }

    fn diff_power(
        &mut self,
        a: usize,
        b: usize,
        da: usize,
        db: usize,
        one: usize,
        loc: Span,
    ) -> usize {
        if da == 0 && db == 0 {
            return 0;
        }
        if let Op::Constant(n) = self.ops[b].0 {
            // A fixed zero exponent has no slope, even at zero base. Keep
            // the exponent's sign without constructing the unused a^-1.
            if n == 0. {
                return if n.is_sign_negative() {
                    self.emit(Op::Math(BinaryMath::PowZeroExponent, da, b), loc)
                } else {
                    0
                };
            }
            let exp = self.diff_binary(Binary::Sub, b, one, loc);
            let pow = self.diff_binary(Binary::Pow, a, exp, loc);
            let gain = self.diff_binary(Binary::Mul, b, da, loc);
            let base = self.diff_binary(Binary::Mul, gain, pow, loc);
            return self.sum_partials(base, 0, loc);
        }

        // Skip inactive partials before forming a^-1 or ln(a). Keep the
        // zero addend for the seed order used by the forward evaluator.
        let mut term = |partial, seed| {
            let slope = self.emit(Op::PowSlope(partial, a, b), loc);
            self.diff_binary(Binary::Mul, seed, slope, loc)
        };
        if da == 0 {
            let exponent = term(PowPartial::Exponent, db);
            return self.sum_partials(0, exponent, loc);
        }
        let base = term(PowPartial::Base, da);
        if db == 0 {
            let zero = self.emit(Op::Math(BinaryMath::PowZeroExponent, da, b), loc);
            return self.sum_partials(base, zero, loc);
        }
        // With two seeds AD still skips the base term at b=0 and the
        // exponent term at a=0, even when their seeds are negative.
        let exponent = term(PowPartial::Exponent, db);
        let x = self.emit(Op::Math(BinaryMath::PowTerm, base, b), loc);
        let y = self.emit(Op::Math(BinaryMath::PowTerm, exponent, a), loc);
        self.sum_partials(x, y, loc)
    }

    // Skip unused partials before differentiation. Their mixed derivatives
    // can overflow even when the requested partial is locally constant.
    fn radial_term(&mut self, arg: usize, radius: usize, seed: usize, span: Span) -> usize {
        if seed == 0 {
            return 0;
        }
        let slope = self.emit(Op::Math(BinaryMath::RadialRatio, arg, radius), span);
        self.diff_binary(Binary::Mul, slope, seed, span)
    }

    // AD adds the seeded terms, including +0 for an unused partial. Dropping
    // that addition would leave -0 when the only active term is negative zero.
    fn sum_partials(&mut self, a: usize, b: usize, span: Span) -> usize {
        if a == 0 && b == 0 {
            0
        } else {
            self.emit(Op::Binary(Binary::Add, a, b), span)
        }
    }

    // Drop structurally zero terms before constructing domain-sensitive slopes
    // (in particular ln(base) in the variable-exponent power rule).
    fn diff_binary(&mut self, op: Binary, a: usize, b: usize, span: Span) -> usize {
        use Binary::*;
        match (op, self.ops[a].0, self.ops[b].0) {
            (Pow, _, Op::Constant(0.)) => self.emit(Op::Constant(1.), span),
            (Mul | Div, Op::Constant(0.), _) | (Mul, _, Op::Constant(0.)) => 0,
            (Add, Op::Constant(0.), _) | (Mul, Op::Constant(1.), _) => b,
            (Add | Sub, _, Op::Constant(0.)) | (Mul | Div | Pow, _, Op::Constant(1.)) => a,
            (_, Op::Constant(x), Op::Constant(y)) => {
                let val = op.value(x, y);
                if val == 0. {
                    0
                } else {
                    self.emit(Op::Constant(val), span)
                }
            }
            _ => self.emit(Op::Binary(op, a, b), span),
        }
    }

    fn binary(&mut self, op: Binary, a: Parts, b: Parts, span: Span) -> Result<Parts, Diagnostic> {
        let kind = a.kind.binary(op, b.kind).map_err(|msg| error(span, msg))?;
        if let Some(integer_op) = IntegerOp::for_binary(op, kind) {
            let f = self.emit(Op::Integer(integer_op, a.f, b.f), span);
            return Ok(Parts::scalar(f, a.constant && b.constant).with_kind(kind));
        }
        // A noise-only term lowers to the implicit zero register. Keep the
        // other term's exact deterministic value, charge and Jacobians.
        if matches!(op, Binary::Add | Binary::Sub) && b.f == 0 && b.q.is_none() {
            return Ok(a.with_kind(kind));
        }
        if op == Binary::Add && a.f == 0 && a.q.is_none() {
            return Ok(b.with_kind(kind));
        }
        let mut emit = |left, right| self.emit(Op::Binary(op, left, right), span);
        let q = match (op, a.q, b.q) {
            (_, None, None) => None,
            (Binary::Add | Binary::Sub, q1, q2) => Some(emit(q1.unwrap_or(0), q2.unwrap_or(0))),
            (Binary::Mul | Binary::Div, Some(q), None) if b.constant => Some(emit(q, b.f)),
            (Binary::Mul, None, Some(q)) if a.constant => Some(emit(a.f, q)),
            _ => {
                return Err(error(
                    span,
                    "ddt terms require an additive contribution with a constant gain",
                ))
            }
        };
        Ok(Parts {
            kind,
            f: emit(a.f, b.f),
            q,
            constant: a.constant && b.constant,
        })
    }
}
