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
            "{}[{}] ({}:{}): {}",
            level, self.code, self.span.line, self.span.col, self.message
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
    pub units: Option<String>,
    pub access: Option<String>,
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

/// `discipline <name>; ... enddiscipline`
#[derive(Clone, Debug, PartialEq)]
pub struct DisciplineDecl {
    pub name: String,
    pub potential: Option<String>,
    pub flow: Option<String>,
    pub domain: Option<DomainKind>,
    pub domain_raw: Option<String>,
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
        to_discipline: String,
        span: Span,
    },
    Resolve {
        discipline: String,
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
    pub bit_range: Option<BitRange>,
    pub span: Span,
}

/// Parameter declaration (`parameter real foo = 1.0;`).
#[derive(Clone, Debug, PartialEq)]
pub struct ParamDecl {
    pub local: bool,
    pub name: String,
    pub ty: Option<String>,
    pub default: Expr,
    pub span: Span,
}

/// Net / variable declaration inside a module or connectmodule.
#[derive(Clone, Debug, PartialEq)]
pub struct NetDecl {
    pub discipline: String,
    /// A ground declaration binds these names to the reference node.
    pub ground: bool,
    pub bit_range: Option<BitRange>,
    pub names: Vec<String>,
    pub span: Span,
}

/// `connectmodule <name>(...); ... endconnectmodule`
#[derive(Clone, Debug, PartialEq)]
pub struct ConnectModuleDecl {
    pub name: String,
    pub ports: Vec<PortDecl>,
    pub params: Vec<ParamDecl>,
    pub nets: Vec<NetDecl>,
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
}

/// `analog <stmt>` behavioral block.
#[derive(Clone, Debug, PartialEq)]
pub struct AnalogBlock {
    pub body: AnalogStmt,
    pub span: Span,
}

/// Branch access kind (`V` potential or `I` flow).
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum AccessKind {
    Voltage,
    Current,
}

/// Branch access expression `V(p)` or `V(p, n)` / `I(p, n)`.
#[derive(Clone, Debug, PartialEq)]
pub struct BranchAccess {
    pub kind: AccessKind,
    pub p: String,
    pub n: Option<String>,
    pub span: Span,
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
    InitialStep(Span),
    FinalStep(Span),
}

/// Statement inside an `analog` block.
#[derive(Clone, Debug, PartialEq)]
pub enum AnalogStmt {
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
}

/// Binary operator.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BinaryOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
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
