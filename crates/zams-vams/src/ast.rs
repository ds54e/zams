//! Abstract Syntax Tree and source-location diagnostics for the Verilog-AMS subset.

use std::fmt;

/// Source span (1-based line and column, 0-based byte offsets).
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct Span {
    pub line: usize,
    pub col: usize,
    pub start: usize,
    pub end: usize,
}

impl Span {
    pub const fn new(line: usize, col: usize, start: usize, end: usize) -> Self {
        Self {
            line,
            col,
            start,
            end,
        }
    }
}

impl fmt::Display for Span {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.line, self.col)
    }
}

/// Severity of a frontend or elaboration diagnostic.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Severity {
    Error,
    Warning,
}

/// Structured diagnostic emitted by the lexer, parser, linter, or elaborator.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Diagnostic {
    pub code: &'static str,
    pub severity: Severity,
    pub span: Span,
    pub message: String,
}

impl Diagnostic {
    pub fn error(code: &'static str, span: Span, message: impl Into<String>) -> Self {
        Self {
            code,
            severity: Severity::Error,
            span,
            message: message.into(),
        }
    }

    pub fn warning(code: &'static str, span: Span, message: impl Into<String>) -> Self {
        Self {
            code,
            severity: Severity::Warning,
            span,
            message: message.into(),
        }
    }
}

impl fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let level = match self.severity {
            Severity::Error => "error",
            Severity::Warning => "warning",
        };
        write!(
            f,
            "{}[{}] ({}): {}",
            level, self.code, self.span, self.message
        )
    }
}

/// Top-level parsed Verilog-AMS translation unit.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SourceFile {
    pub timescale: Option<Timescale>,
    pub items: Vec<TopItem>,
}

/// Optional `` `timescale <unit> / <precision> `` directive.
#[derive(Clone, Debug, PartialEq)]
pub struct Timescale {
    pub unit_sec: f64,
    pub precision_sec: f64,
    pub span: Span,
}

/// Top-level declaration inside a Verilog-AMS source file.
#[derive(Clone, Debug, PartialEq)]
pub enum TopItem {
    Nature(NatureDecl),
    Discipline(DisciplineDecl),
    ConnectRules(ConnectRulesDecl),
    ConnectModule(ConnectModuleDecl),
    Module(ModuleDecl),
}

/// `nature <name>; ... endnature`
#[derive(Clone, Debug, PartialEq)]
pub struct NatureDecl {
    pub name: String,
    pub name_span: Span,
    pub units: Option<String>,
    pub access: Option<String>,
    pub access_span: Option<Span>,
    pub idt_nature: Option<String>,
    pub ddt_nature: Option<String>,
    pub abstol: Option<f64>,
    pub span: Span,
}

/// Continuous or discrete discipline domain.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum DomainKind {
    Continuous,
    Discrete,
}

impl fmt::Display for DomainKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Continuous => "continuous",
            Self::Discrete => "discrete",
        })
    }
}

/// `discipline <name>; ... enddiscipline`
#[derive(Clone, Debug, PartialEq)]
pub struct DisciplineDecl {
    pub name: String,
    pub potential: Option<String>,
    pub potential_span: Option<Span>,
    pub flow: Option<String>,
    pub flow_span: Option<Span>,
    pub domain: Option<DomainKind>,
    pub domain_raw: Option<String>,
    pub domain_span: Option<Span>,
    pub span: Span,
}

/// `merged` or `split` mode on a `connect` rule.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ConnectMode {
    #[default]
    Merged,
    Split,
}

/// `connectrules <name>; ... endconnectrules`
#[derive(Clone, Debug, PartialEq)]
pub struct ConnectRulesDecl {
    pub name: String,
    pub rules: Vec<ConnectRule>,
    pub span: Span,
}

/// Individual rule inside `connectrules`.
#[derive(Clone, Debug, PartialEq)]
pub enum ConnectRule {
    Connect {
        module_name: String,
        mode: ConnectMode,
        params: Vec<(String, Expr)>,
        from_discipline: String,
        from_span: Span,
        to_discipline: String,
        to_span: Span,
        span: Span,
    },
    Resolve {
        discipline: String,
        discipline_span: Span,
        span: Span,
    },
}

/// Port direction in modules and connectmodules.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PortDir {
    Input,
    Output,
    Inout,
}

impl fmt::Display for PortDir {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Input => "input",
            Self::Output => "output",
            Self::Inout => "inout",
        })
    }
}

/// Bit range `[msb:lsb]` on a port or net.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BitRange {
    pub msb: u32,
    pub lsb: u32,
}

/// Port declaration (ANSI or body-style).
#[derive(Clone, Debug, PartialEq)]
pub struct PortDecl {
    pub name: String,
    pub dir: Option<PortDir>,
    pub discipline: Option<String>,
    /// Shared by grouped ports, including a type supplied by a net declaration.
    pub discipline_span: Option<Span>,
    pub bit_range: Option<BitRange>,
    pub span: Span,
}

impl PortDecl {
    pub(crate) fn discipline_location(&self) -> Span {
        self.discipline_span.unwrap_or(self.span)
    }

    // A bare wrapper formal forwards its actual's direction. A declared
    // discipline defaults to inout in both modules and connectmodules.
    pub(crate) fn endpoint_dir(&self) -> Option<PortDir> {
        self.dir
            .or(self.discipline.as_ref().map(|_| PortDir::Inout))
    }
}

/// Parameter declaration (`parameter real foo = 1.0;`).
#[derive(Clone, Debug, PartialEq)]
pub struct ParamDecl {
    pub local: bool,
    pub name: String,
    pub ty: Option<String>,
    pub default: Expr,
    pub constraints: Vec<ParamConstraint>,
    pub span: Span,
}

/// A `from` or `exclude` clause, located at its keyword.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamConstraint {
    pub exclude: bool,
    pub range: ParamRange,
    pub span: Span,
}

#[derive(Clone, Debug, PartialEq)]
pub enum ParamRange {
    /// A single excluded value.
    Value(Expr),
    /// Unbounded endpoints stand for `-inf` on the left and `inf` on the right.
    Interval {
        lower: std::ops::Bound<Expr>,
        upper: std::ops::Bound<Expr>,
    },
}

/// Net / variable declaration inside a module or connectmodule.
#[derive(Clone, Debug, PartialEq)]
pub struct NetDecl {
    pub discipline: String,
    /// A ground declaration binds these names to the reference node.
    pub ground: bool,
    pub bit_range: Option<BitRange>,
    pub names: Vec<String>,
    /// Identifier tokens in the same order as `names`. The declaration
    /// span below points at the shared discipline or `ground` keyword.
    pub name_spans: Vec<Span>,
    pub span: Span,
}

/// Scalar continuous drive in a connectmodule (`assign out = expr;`).
#[derive(Clone, Debug, PartialEq)]
pub struct ContinuousAssign {
    pub lhs: String,
    pub lhs_span: Span,
    pub rhs: Expr,
}

/// `connectmodule <name>(...); ... endconnectmodule`
#[derive(Clone, Debug, PartialEq)]
pub struct ConnectModuleDecl {
    pub name: String,
    pub ports: Vec<PortDecl>,
    pub params: Vec<ParamDecl>,
    pub nets: Vec<NetDecl>,
    pub branches: Vec<BranchDecl>,
    pub assignments: Vec<ContinuousAssign>,
    pub analog_blocks: Vec<AnalogBlock>,
    pub span: Span,
}

/// `module <name>(...); ... endmodule`
#[derive(Clone, Debug, PartialEq)]
pub struct ModuleDecl {
    pub name: String,
    pub ports: Vec<PortDecl>,
    pub params: Vec<ParamDecl>,
    pub nets: Vec<NetDecl>,
    pub branches: Vec<BranchDecl>,
    pub instances: Vec<InstanceDecl>,
    pub analog_blocks: Vec<AnalogBlock>,
    pub generate_loops: Vec<GenerateFor>,
    pub span: Span,
}

/// Named module-level loop. Bounds and the signed increment are evaluated
/// in the enclosing instance, after parameter overrides have been applied.
#[derive(Clone, Debug, PartialEq)]
pub struct GenerateFor {
    pub genvar: String,
    pub start: Expr,
    pub limit: Expr,
    pub inclusive: bool,
    pub step: Expr,
    pub label: String,
    pub label_span: Span,
    pub instances: Vec<InstanceDecl>,
    pub analog_blocks: Vec<AnalogBlock>,
    pub span: Span,
}

/// Hierarchical module instantiation `mod_type #(.p(v)) inst_name (.port(net), ...);`
#[derive(Clone, Debug, PartialEq)]
pub struct InstanceDecl {
    pub module_name: String,
    pub instance_name: String,
    pub param_overrides: Vec<(String, Expr)>,
    pub connections: Vec<PortConnection>,
    pub span: Span,
}

/// Named or positional port connection in an instantiation.
#[derive(Clone, Debug, PartialEq)]
pub enum PortConnection {
    Named {
        port: String,
        net: String,
        span: Span,
    },
    Positional {
        net: String,
        span: Span,
    },
    /// An explicit `.port()` or an empty positional slot.
    Open {
        port: Option<String>,
        span: Span,
    },
}

/// `analog <stmt>` behavioral block.
#[derive(Clone, Debug, PartialEq)]
pub struct AnalogBlock {
    pub body: AnalogStmt,
    pub span: Span,
}

/// One oriented terminal pair shared by the names in `branch (p, n) a, b;`.
/// Omitting the second terminal selects the reference node.
#[derive(Clone, Debug, PartialEq)]
pub struct BranchDecl {
    pub names: Vec<(String, Span)>,
    pub p: String,
    pub n: Option<String>,
    pub spans: BranchSpans,
}

impl BranchDecl {
    pub(crate) fn bindings(&self) -> impl Iterator<Item = (&str, (&Self, Span))> {
        self.names
            .iter()
            .map(move |(name, span)| (name.as_str(), (self, *span)))
    }
}

/// Branch access kind (`V` potential or `I` flow).
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum AccessKind {
    Voltage,
    Current,
}

impl AccessKind {
    pub(crate) fn accessor(self) -> &'static str {
        match self {
            Self::Voltage => "V",
            Self::Current => "I",
        }
    }
}

/// Branch access expression `V(name)`, `V(p)` or `V(p, n)` / `I(p, n)`.
#[derive(Clone, Debug, PartialEq)]
pub struct BranchAccess {
    pub kind: AccessKind,
    pub p: String,
    pub n: Option<String>,
    /// The access function itself, for diagnostics about the operation.
    pub span: Span,
    /// Keep source details out of the inline representation of every expression.
    pub spans: Box<BranchSpans>,
}

pub(crate) type BranchMap<'a> = std::collections::BTreeMap<&'a str, (&'a BranchDecl, Span)>;

impl BranchAccess {
    // Only a single argument can name a branch. Two arguments always denote nets.
    pub(crate) fn binding<'a>(&self, branches: &BranchMap<'a>) -> Option<(&'a BranchDecl, Span)> {
        if self.n.is_some() {
            return None;
        }
        branches.get(self.p.as_str()).copied()
    }
}

/// Source locations of a branch access or declaration and its individual terminals.
#[derive(Clone, Debug, PartialEq)]
pub struct BranchSpans {
    pub access: Span,
    pub p: Span,
    pub n: Option<Span>,
}

/// Event expression inside `@(...)` in an `analog` block.
#[derive(Clone, Debug, PartialEq)]
pub enum AnalogEvent {
    Cross {
        expr: Expr,
        dir: Option<Box<Expr>>,
        time_tol: Option<Expr>,
        expr_tol: Option<Expr>,
        span: Span,
    },
    Above {
        expr: Expr,
        time_tol: Option<Expr>,
        expr_tol: Option<Expr>,
        span: Span,
    },
    Timer {
        start: Expr,
        period: Option<Expr>,
        span: Span,
    },
    InitialStep {
        analyses: Vec<String>,
        span: Span,
    },
    FinalStep(Span),
}

/// A counted analog loop. Its bounds are resolved per instance.
#[derive(Clone, Debug, PartialEq)]
pub struct AnalogFor {
    pub index: String,
    pub index_span: Span,
    pub local: bool,
    pub start: Expr,
    pub comparison: BinaryOp,
    pub limit: Expr,
    pub step: Expr,
    pub body: AnalogStmt,
    pub span: Span,
}

/// Statement inside an `analog` block.
#[derive(Clone, Debug, PartialEq)]
pub enum AnalogStmt {
    For(Box<AnalogFor>),
    Block {
        stmts: Vec<AnalogStmt>,
        span: Span,
    },
    Contribute {
        lhs: BranchAccess,
        rhs: Expr,
        span: Span,
    },
    Assign {
        lhs: String,
        rhs: Expr,
        span: Span,
    },
    /// A standalone system task, preserving bare and parenthesized forms.
    SystemTask(Expr),
    If {
        cond: Expr,
        then_branch: Box<AnalogStmt>,
        else_branch: Option<Box<AnalogStmt>>,
        span: Span,
    },
    Event {
        event: AnalogEvent,
        body: Box<AnalogStmt>,
        span: Span,
    },
    Empty(Span),
}

/// Unary operator.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum UnaryOp {
    Neg,
    Pos,
    Not,
    BitNot,
}

/// Binary operator.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BinaryOp {
    Add,
    Sub,
    Mul,
    Div,
    Mod,
    Pow,
    Shl,
    Shr,
    Ashl,
    Ashr,
    BitAnd,
    BitOr,
    BitXor,
    BitXnor,
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
    And,
    Or,
}

/// Literal syntax determines the arithmetic kind even when a real value is integral.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NumericKind {
    Integer,
    Real,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NumberLiteral {
    pub kind: NumericKind,
    pub span: Span,
}

/// Expression inside Verilog-AMS parameters, behavioral blocks, and events.
#[derive(Clone, Debug, PartialEq)]
pub enum Expr {
    Number(f64, NumberLiteral),
    Array(Vec<Expr>, Span),
    StringLit(String, Span),
    Ident(String, Span),
    Branch(BranchAccess),
    Call {
        name: String,
        args: Vec<Expr>,
        span: Span,
    },
    Unary {
        op: UnaryOp,
        expr: Box<Expr>,
        span: Span,
    },
    Binary {
        op: BinaryOp,
        lhs: Box<Expr>,
        rhs: Box<Expr>,
        span: Span,
    },
    Ternary {
        cond: Box<Expr>,
        then_expr: Box<Expr>,
        else_expr: Box<Expr>,
        span: Span,
    },
}

impl Expr {
    pub(crate) fn is_i32_literal(&self) -> bool {
        matches!(self, Self::Number(n, _) if n.fract() == 0.
            && (f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(n))
    }

    pub fn span(&self) -> Span {
        match self {
            Expr::Number(_, literal) => literal.span,
            Expr::Array(_, s) | Expr::StringLit(_, s) | Expr::Ident(_, s) => *s,
            Expr::Branch(b) => b.span,
            Expr::Call { span, .. }
            | Expr::Unary { span, .. }
            | Expr::Binary { span, .. }
            | Expr::Ternary { span, .. } => *span,
        }
    }
}
