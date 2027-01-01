//! Recursive-descent parser for the Verilog-AMS subset.

mod config;
pub use config::{parse_config, ConfigAction, ConfigDecl, ConfigRule, ConfigSelector, InstanceUse};

use crate::ast::*;
use crate::lexer::{tokenize, Token, TokenKind};
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};
use std::ops::Bound;

/// Parses a Verilog-AMS source string into a [`SourceFile`] AST.
/// Preprocess macros, conditional compilation and user includes externally.
/// Only `` `timescale `` and `` `include "disciplines.vams" `` are supported.
/// For cosimulation, point the connect map at the preprocessed file containing
/// the selected module definition. Validation precedes module selection.
/// Parameter ranges are checked against defaults before module selection.
/// System calls are checked for supported names, context, arity and scalar arguments.
/// Event argument counts and constant values are checked here. Arguments
/// that depend on parameters or genvars are resolved per instance.
pub fn parse_vams(src: &str) -> Result<SourceFile, Vec<Diagnostic>> {
    parse_source(src, false)
}

pub(crate) fn parse_typed_source(src: &str) -> Result<SourceFile, Vec<Diagnostic>> {
    parse_source(src, true)
}

fn parse_source(src: &str, typed: bool) -> Result<SourceFile, Vec<Diagnostic>> {
    parse_tokens(src, typed, tokenize(src)?)
}

pub(crate) fn parse_osdi(src: &str) -> Result<SourceFile, Vec<Diagnostic>> {
    parse_tokens(src, false, crate::lexer::tokenize_osdi(src)?)
}

fn parse_tokens(src: &str, typed: bool, tokens: Vec<Token>) -> Result<SourceFile, Vec<Diagnostic>> {
    // Validate before parsing, including tokens in ranges the emission
    // parser skips. The standard electrical access functions are built in.
    for token in &tokens {
        let message = match &token.kind {
            TokenKind::Directive { name, rest }
                if name != "timescale"
                    && !(name == "include" && rest == "\"disciplines.vams\"") =>
            {
                format!("unsupported preprocessor directive `{name} {rest}")
                    .trim_end()
                    .to_owned()
            }
            _ => continue,
        };
        let code = if typed { "VAMS-TYPE001" } else { "VAMS-PAR016" };
        return Err(vec![Diagnostic::error(code, token.span, message)]);
    }
    let file = Parser::new(src, tokens, typed).parse_file()?;
    let mut errors = Vec::new();
    for item in &file.items {
        let params = match item {
            TopItem::Module(m) => &m.params,
            TopItem::ConnectModule(m) => &m.params,
            _ => continue,
        };
        crate::range::check_defaults(params, typed, &mut errors);
    }
    if errors.is_empty() {
        Ok(file)
    } else {
        Err(errors)
    }
}

// Retain the first header occurrence for both duplicate diagnostics and
// body declarations, whose direction or type may complete an existing port.
#[derive(Default)]
struct HeaderPorts {
    decls: Vec<PortDecl>,
    by_name: BTreeMap<String, (usize, Span)>,
}

impl HeaderPorts {
    fn get_mut(&mut self, name: &str) -> Option<&mut PortDecl> {
        let &(index, _) = self.by_name.get(name)?;
        Some(&mut self.decls[index])
    }
}

struct Parser<'a> {
    src: &'a str,
    tokens: Vec<Token>,
    pos: usize,
    errors: Vec<Diagnostic>,
    system_code: &'static str,
    genvars: BTreeSet<String>,
    nesting: usize,
}

impl<'a> Parser<'a> {
    fn new(src: &'a str, tokens: Vec<Token>, typed: bool) -> Self {
        Self {
            src,
            tokens,
            pos: 0,
            genvars: BTreeSet::new(),
            nesting: 0,
            errors: Vec::new(),
            system_code: if typed {
                "VAMS-TYPE001"
            } else {
                "VAMS-ELAB007"
            },
        }
    }

    fn peek(&self) -> &Token {
        self.tokens
            .get(self.pos)
            .unwrap_or_else(|| self.tokens.last().expect("lexer emits Eof"))
    }

    fn too_deep<T>(&mut self) -> Option<T> {
        self.errors.push(Diagnostic::error(
            "VAMS-PAR019",
            self.peek().span,
            "analog statement or expression nesting limit exceeded",
        ));
        // Do not re-enter the same production during recovery.
        self.pos = self.tokens.len() - 1;
        None
    }

    fn nested<T>(&mut self, parse: impl FnOnce(&mut Self) -> Option<T>) -> Option<T> {
        if self.nesting >= 64 {
            return self.too_deep();
        }
        self.nesting += 1;
        let result = parse(self);
        self.nesting -= 1;
        result
    }

    fn peek_kind(&self) -> &TokenKind {
        &self.peek().kind
    }

    fn peek_n(&self, n: usize) -> Option<&Token> {
        self.tokens.get(self.pos + n)
    }

    fn bump(&mut self) -> Token {
        let tok = self.peek().clone();
        if self.pos + 1 < self.tokens.len() {
            self.pos += 1;
        }
        tok
    }

    fn eat(&mut self, expected: &TokenKind) -> bool {
        if self.peek_kind() == expected {
            self.bump();
            true
        } else {
            false
        }
    }

    fn expect(&mut self, expected: &TokenKind, label: &str) -> Option<Token> {
        if self.peek_kind() == expected {
            Some(self.bump())
        } else {
            let tok = self.peek().clone();
            self.errors.push(Diagnostic::error(
                "VAMS-PAR001",
                tok.span,
                format!("expected {label}, found {:?}", tok.kind),
            ));
            None
        }
    }

    fn expect_ident(&mut self, label: &str) -> Option<(String, Span)> {
        match self.peek_kind().clone() {
            TokenKind::Ident(s) => {
                let tok = self.bump();
                Some((s, tok.span))
            }
            // Allow some keywords that can also appear as names in specific contexts
            TokenKind::Real => {
                let tok = self.bump();
                Some(("real".into(), tok.span))
            }
            _ => {
                let tok = self.peek().clone();
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR002",
                    tok.span,
                    format!("expected {label} identifier, found {:?}", tok.kind),
                ));
                None
            }
        }
    }

    // At item scope, an identifier followed directly by '(' cannot be
    // a net declaration or an instance (which needs an instance name).
    fn looks_like_contribution(&self) -> bool {
        *self.peek_kind() == TokenKind::Contribute
            || matches!(self.peek_kind(), TokenKind::Ident(_))
                && self
                    .peek_n(1)
                    .is_some_and(|t| matches!(t.kind, TokenKind::LParen | TokenKind::Contribute))
    }

    fn reject_outside_contribution(&mut self) {
        if *self.peek_kind() != TokenKind::Contribute && self.parse_expr().is_none() {
            return;
        }
        if let Some(op) = self.expect(&TokenKind::Contribute, "'<+'") {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR018",
                op.span,
                "contribution operator '<+' outside an analog block",
            ));
            self.parse_expr();
            self.eat(&TokenKind::Semi);
        }
    }

    fn parse_file(&mut self) -> Result<SourceFile, Vec<Diagnostic>> {
        let mut file = SourceFile::default();
        while *self.peek_kind() != TokenKind::Eof {
            match self.peek_kind().clone() {
                TokenKind::Directive { name, rest } => {
                    let span = self.bump().span;
                    if name == "timescale" {
                        if let Some(ts) = parse_timescale(&rest, span) {
                            file.timescale = Some(ts);
                        } else {
                            self.errors.push(Diagnostic::error(
                                "VAMS-PAR003",
                                span,
                                format!("invalid `timescale directive: '{rest}'"),
                            ));
                        }
                    }
                }
                TokenKind::Nature => {
                    if let Some(n) = self.parse_nature() {
                        file.items.push(TopItem::Nature(n));
                    }
                }
                TokenKind::Discipline => {
                    if let Some(d) = self.parse_discipline() {
                        file.items.push(TopItem::Discipline(d));
                    }
                }
                TokenKind::ConnectRules => {
                    if let Some(cr) = self.parse_connectrules() {
                        file.items.push(TopItem::ConnectRules(cr));
                    }
                }
                TokenKind::ConnectModule => {
                    if let Some(cm) = self.parse_connectmodule() {
                        file.items.push(TopItem::ConnectModule(cm));
                    }
                }
                TokenKind::Module => {
                    if let Some(m) = self.parse_module() {
                        file.items.push(TopItem::Module(m));
                    }
                }
                _ if self.looks_like_contribution() => self.reject_outside_contribution(),
                _ => {
                    let tok = self.bump();
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR004",
                        tok.span,
                        format!("unexpected top-level token {:?}", tok.kind),
                    ));
                }
            }
        }

        if self.errors.is_empty() {
            Ok(file)
        } else {
            Err(std::mem::take(&mut self.errors))
        }
    }

    fn parse_nature(&mut self) -> Option<NatureDecl> {
        let start = self.bump().span;
        let (name, name_span) = self.expect_ident("nature name")?;
        self.eat(&TokenKind::Semi);

        let mut decl = NatureDecl {
            name,
            name_span,
            units: None,
            access: None,
            access_span: None,
            idt_nature: None,
            ddt_nature: None,
            abstol: None,
            span: start,
        };

        while !matches!(self.peek_kind(), TokenKind::EndNature | TokenKind::Eof) {
            let duplicate = match self.peek_kind() {
                TokenKind::Units if decl.units.is_some() => Some("units"),
                TokenKind::Access if decl.access.is_some() => Some("access"),
                TokenKind::IdtNature if decl.idt_nature.is_some() => Some("idt_nature"),
                TokenKind::DdtNature if decl.ddt_nature.is_some() => Some("ddt_nature"),
                TokenKind::Abstol if decl.abstol.is_some() => Some("abstol"),
                _ => None,
            };
            if let Some(attribute) = duplicate {
                self.errors.push(Diagnostic::error(
                    "VAMS-L003",
                    self.peek().span,
                    format!("duplicate {attribute} in nature '{}'", decl.name),
                ));
            }
            match self.peek_kind().clone() {
                TokenKind::Units => {
                    self.bump();
                    self.expect(&TokenKind::Eq, "'='");
                    if let TokenKind::StringLit(s) = self.peek_kind().clone() {
                        self.bump();
                        decl.units = Some(s);
                    } else {
                        let tok = self.bump();
                        self.errors.push(Diagnostic::error(
                            "VAMS-PAR005",
                            tok.span,
                            "expected string literal for nature units",
                        ));
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Access => {
                    self.bump();
                    self.expect(&TokenKind::Eq, "'='");
                    if let Some((acc, span)) = self.expect_ident("access function") {
                        decl.access = Some(acc);
                        decl.access_span = Some(span);
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::IdtNature => {
                    self.bump();
                    self.expect(&TokenKind::Eq, "'='");
                    if let Some((n, _)) = self.expect_ident("idt_nature") {
                        decl.idt_nature = Some(n);
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::DdtNature => {
                    self.bump();
                    self.expect(&TokenKind::Eq, "'='");
                    if let Some((n, _)) = self.expect_ident("ddt_nature") {
                        decl.ddt_nature = Some(n);
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Abstol => {
                    self.bump();
                    self.expect(&TokenKind::Eq, "'='");
                    if let Some(expr) = self.parse_expr() {
                        match crate::typed::constant::fold_constant::<f64>(&expr, &BTreeMap::new())
                        {
                            Ok(n) => decl.abstol = Some(n.value),
                            Err(err) => self.errors.push(err.diagnostic(
                                "VAMS-PAR006",
                                "abstol must be a constant numeric expression",
                            )),
                        }
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Contribute => self.reject_outside_contribution(),
                _ => {
                    // Skip unknown attribute statement up to ';'
                    self.bump();
                }
            }
        }
        self.expect(&TokenKind::EndNature, "'endnature'");
        Some(decl)
    }

    fn at_discipline_boundary(&self) -> bool {
        matches!(
            self.peek_kind(),
            TokenKind::EndDiscipline
                | TokenKind::Eof
                | TokenKind::Nature
                | TokenKind::Discipline
                | TokenKind::Module
                | TokenKind::ConnectModule
                | TokenKind::ConnectRules
        )
    }

    fn parse_discipline(&mut self) -> Option<DisciplineDecl> {
        let mut start = self.bump().span;
        let Some((name, name_span)) = self.expect_ident("discipline name") else {
            while !self.at_discipline_boundary() {
                self.bump();
            }
            self.eat(&TokenKind::EndDiscipline);
            return None;
        };
        start.end = name_span.end;
        self.eat(&TokenKind::Semi);

        let mut decl = DisciplineDecl {
            name,
            potential: None,
            potential_span: None,
            flow: None,
            flow_span: None,
            domain: None,
            domain_raw: None,
            domain_span: None,
            span: start,
        };

        while !self.at_discipline_boundary() {
            match self.peek_kind().clone() {
                TokenKind::Potential | TokenKind::Flow => {
                    let (role, binding, location) = match self.bump().kind {
                        TokenKind::Potential => {
                            ("potential", &mut decl.potential, &mut decl.potential_span)
                        }
                        _ => ("flow", &mut decl.flow, &mut decl.flow_span),
                    };
                    if let Some((nature, span)) = self.expect_ident(&format!("{role} nature")) {
                        if let Some(first) = binding {
                            self.errors.push(Diagnostic::error(
                                "VAMS-L002",
                                span,
                                format!("duplicate {role} in discipline '{}' (first nature '{first}', repeated with '{nature}')", decl.name),
                            ));
                        } else {
                            *binding = Some(nature);
                            *location = Some(span);
                        }
                        self.expect(&TokenKind::Semi, "';'");
                    }
                }
                TokenKind::Domain => {
                    let keyword = self.bump().span;
                    if decl.domain_span.is_some() {
                        self.errors.push(Diagnostic::error(
                            "VAMS-L002",
                            keyword,
                            format!("duplicate domain in discipline '{}'", decl.name),
                        ));
                    }
                    decl.domain_span = Some(self.peek().span);
                    match self.peek_kind().clone() {
                        TokenKind::Continuous => {
                            self.bump();
                            decl.domain = Some(DomainKind::Continuous);
                        }
                        TokenKind::Discrete => {
                            self.bump();
                            decl.domain = Some(DomainKind::Discrete);
                        }
                        TokenKind::Ident(raw) => {
                            self.bump();
                            decl.domain_raw = Some(raw);
                        }
                        _ => {
                            self.errors.push(Diagnostic::error(
                                "VAMS-PAR007",
                                self.peek().span,
                                "expected 'continuous' or 'discrete' after 'domain'",
                            ));
                            continue;
                        }
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                _ if self.looks_like_contribution() => self.reject_outside_contribution(),
                TokenKind::Semi => {
                    self.bump();
                }
                _ => {
                    let token = self.bump();
                    if !self.errors.last().is_some_and(|d| d.span == token.span) {
                        self.errors.push(Diagnostic::error(
                            "VAMS-L002",
                            token.span,
                            format!(
                                "unexpected '{}' in discipline '{}', expected domain, potential or flow",
                                &self.src[token.span.start..token.span.end], decl.name
                            ),
                        ));
                    }
                    // Recover at the next clause without consuming a new declaration.
                    while !self.at_discipline_boundary()
                        && !matches!(
                            self.peek_kind(),
                            TokenKind::Potential | TokenKind::Flow | TokenKind::Domain
                        )
                        && !self.eat(&TokenKind::Semi)
                    {
                        self.bump();
                    }
                }
            }
        }
        // Avoid reporting a second missing token at the same location.
        if self
            .errors
            .last()
            .is_some_and(|e| e.span == self.peek().span)
        {
            self.eat(&TokenKind::EndDiscipline);
            return None;
        }
        self.expect(&TokenKind::EndDiscipline, "'enddiscipline'")?;
        Some(decl)
    }

    fn parse_connectrules(&mut self) -> Option<ConnectRulesDecl> {
        let start = self.bump().span;
        let (name, _) = self.expect_ident("connectrules name")?;
        self.eat(&TokenKind::Semi);

        let mut rules = Vec::new();
        while !matches!(
            self.peek_kind(),
            TokenKind::EndConnectRules | TokenKind::Eof
        ) {
            match self.peek_kind().clone() {
                TokenKind::Connect => {
                    let rspan = self.bump().span;
                    let (module_name, _) = self.expect_ident("connectmodule name")?;
                    let mode = if self.eat(&TokenKind::Merged) {
                        ConnectMode::Merged
                    } else if self.eat(&TokenKind::Split) {
                        ConnectMode::Split
                    } else {
                        ConnectMode::Merged
                    };
                    let params = if self.eat(&TokenKind::Hash) {
                        self.parse_param_override_list()
                    } else {
                        Vec::new()
                    };
                    self.expect(&TokenKind::LParen, "'('");
                    let (from_discipline, from_span) = self.expect_ident("from discipline")?;
                    self.expect(&TokenKind::Comma, "','");
                    let (to_discipline, to_span) = self.expect_ident("to discipline")?;
                    self.expect(&TokenKind::RParen, "')'");
                    self.expect(&TokenKind::Semi, "';'");
                    rules.push(ConnectRule::Connect {
                        module_name,
                        mode,
                        params,
                        from_discipline,
                        from_span,
                        to_discipline,
                        to_span,
                        span: rspan,
                    });
                }
                TokenKind::Resolve => {
                    let rspan = self.bump().span;
                    let (discipline, discipline_span) = self.expect_ident("resolve discipline")?;
                    self.expect(&TokenKind::Semi, "';'");
                    rules.push(ConnectRule::Resolve {
                        discipline,
                        discipline_span,
                        span: rspan,
                    });
                }
                _ if self.looks_like_contribution() => self.reject_outside_contribution(),
                _ => {
                    let tok = self.bump();
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR008",
                        tok.span,
                        format!("unexpected token {:?} inside connectrules", tok.kind),
                    ));
                }
            }
        }
        self.expect(&TokenKind::EndConnectRules, "'endconnectrules'");
        Some(ConnectRulesDecl {
            name,
            rules,
            span: start,
        })
    }

    fn parse_connectmodule(&mut self) -> Option<ConnectModuleDecl> {
        self.genvars.clear();
        let start = self.bump().span;
        let (name, _) = self.expect_ident("connectmodule name")?;
        let mut params = self.parse_parameter_ports()?;
        let mut ports = self.parse_port_list();
        self.expect(&TokenKind::Semi, "';'");

        let mut nets = Vec::new();
        let mut branches = Vec::new();
        let mut assignments = Vec::new();
        let mut analog_blocks = Vec::new();

        while !matches!(
            self.peek_kind(),
            TokenKind::EndModule | TokenKind::EndConnectModule | TokenKind::Eof
        ) {
            match self.peek_kind().clone() {
                TokenKind::Parameter | TokenKind::Localparam => {
                    self.parse_param_group(&mut params, TokenKind::Semi);
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Input | TokenKind::Output | TokenKind::Inout => {
                    self.parse_body_port_decl(&mut ports);
                }
                TokenKind::Branch => {
                    if let Some(decl) = self.parse_branch_decl() {
                        branches.push(decl);
                    }
                }
                TokenKind::Ident(keyword) if keyword == "assign" => {
                    self.bump();
                    let (lhs, lhs_span) = self.expect_ident("continuous assignment target")?;
                    self.expect(&TokenKind::Eq, "'=' in continuous assignment")?;
                    let rhs = self.parse_expr()?;
                    self.expect(&TokenKind::Semi, "';' after continuous assignment");
                    assignments.push(ContinuousAssign { lhs, lhs_span, rhs });
                }
                TokenKind::Analog => {
                    if let Some(ab) = self.parse_analog_block() {
                        analog_blocks.push(ab);
                    }
                }
                _ if self.looks_like_contribution() => self.reject_outside_contribution(),
                TokenKind::Ident(_) | TokenKind::Real | TokenKind::Integer | TokenKind::Ground => {
                    if let Some(nd) = self.parse_net_decl_and_update_ports(&mut ports) {
                        nets.push(nd);
                    }
                }
                _ => {
                    let tok = self.bump();
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR009",
                        tok.span,
                        format!("unexpected token {:?} inside connectmodule", tok.kind),
                    ));
                }
            }
        }
        // Also accept the legacy spelling alongside the Verilog-AMS terminator.
        if !self.eat(&TokenKind::EndConnectModule) {
            self.expect(&TokenKind::EndModule, "'endmodule' or 'endconnectmodule'");
        }
        Some(ConnectModuleDecl {
            name,
            ports: ports.decls,
            params,
            nets,
            branches,
            assignments,
            analog_blocks,
            span: start,
        })
    }

    fn parse_parameter_ports(&mut self) -> Option<Vec<ParamDecl>> {
        let mut params = Vec::new();
        if !self.eat(&TokenKind::Hash) {
            return Some(params);
        }
        self.expect(&TokenKind::LParen, "'('")?;
        if self.eat(&TokenKind::RParen) {
            return Some(params);
        }
        loop {
            if !matches!(
                self.peek_kind(),
                TokenKind::Parameter | TokenKind::Localparam
            ) {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR001",
                    self.peek().span,
                    "expected parameter or localparam declaration",
                ));
                return None;
            }
            self.parse_param_group(&mut params, TokenKind::RParen)?;
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::RParen, "')'")?;
        Some(params)
    }

    fn parse_module(&mut self) -> Option<ModuleDecl> {
        let start = self.bump().span;
        let (name, _) = self.expect_ident("module name")?;
        let mut params = self.parse_parameter_ports()?;
        let mut ports = self.parse_port_list();
        self.expect(&TokenKind::Semi, "';'");

        let mut nets = Vec::new();
        let mut branches = Vec::new();
        let mut instances = Vec::new();
        let mut analog_blocks = Vec::new();
        let mut generate_loops = Vec::new();
        self.genvars.clear();
        let mut in_generate = false;

        while !matches!(self.peek_kind(), TokenKind::EndModule | TokenKind::Eof) {
            match self.peek_kind().clone() {
                TokenKind::Generate if !in_generate => {
                    self.bump();
                    in_generate = true;
                }
                TokenKind::EndGenerate if in_generate => {
                    self.bump();
                    in_generate = false;
                }
                TokenKind::Genvar => {
                    self.bump();
                    loop {
                        let (var, span) = self.expect_ident("genvar")?;
                        if !self.genvars.insert(var.clone()) {
                            self.errors.push(Diagnostic::error(
                                "VAMS-PAR017",
                                span,
                                format!("duplicate genvar declaration '{var}'"),
                            ));
                        }
                        if !self.eat(&TokenKind::Comma) {
                            break;
                        }
                    }
                    self.expect(&TokenKind::Semi, "';'")?;
                }
                TokenKind::For => {
                    if let Some(block) = self.parse_generate_for() {
                        generate_loops.push(block);
                    } else {
                        // A malformed header leaves the body outside any valid scope.
                        while !matches!(
                            self.peek_kind(),
                            TokenKind::EndGenerate | TokenKind::EndModule | TokenKind::Eof
                        ) {
                            self.bump();
                        }
                    }
                }
                TokenKind::Parameter | TokenKind::Localparam => {
                    self.parse_param_group(&mut params, TokenKind::Semi);
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Input | TokenKind::Output | TokenKind::Inout => {
                    self.parse_body_port_decl(&mut ports);
                }
                TokenKind::Branch => {
                    if let Some(decl) = self.parse_branch_decl() {
                        branches.push(decl);
                    }
                }
                TokenKind::Analog => {
                    if let Some(ab) = self.parse_analog_block() {
                        analog_blocks.push(ab);
                    }
                }
                _ if self.looks_like_contribution() => self.reject_outside_contribution(),
                TokenKind::Ident(_) => {
                    if self.looks_like_instance() {
                        if let Some(inst) = self.parse_instance() {
                            instances.push(inst);
                        }
                    } else if let Some(nd) = self.parse_net_decl_and_update_ports(&mut ports) {
                        nets.push(nd);
                    }
                }
                TokenKind::Real | TokenKind::Integer | TokenKind::Ground => {
                    if let Some(nd) = self.parse_net_decl_and_update_ports(&mut ports) {
                        nets.push(nd);
                    }
                }
                _ => {
                    let tok = self.bump();
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR010",
                        tok.span,
                        format!("unexpected token {:?} inside module '{name}'", tok.kind),
                    ));
                }
            }
        }
        if in_generate {
            self.expect(&TokenKind::EndGenerate, "'endgenerate'")?;
        }
        self.expect(&TokenKind::EndModule, "'endmodule'");
        Some(ModuleDecl {
            name,
            ports: ports.decls,
            params,
            nets,
            branches,
            instances,
            analog_blocks,
            generate_loops,
            span: start,
        })
    }

    fn parse_generate_for(&mut self) -> Option<GenerateFor> {
        let span = self.bump().span;
        self.expect(&TokenKind::LParen, "'('")?;
        let inline = self.eat(&TokenKind::Genvar);
        let (genvar, var_span) = self.expect_ident("generate-for variable")?;
        if !inline && !self.genvars.contains(&genvar) {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR017",
                var_span,
                format!("undeclared generate-for genvar '{genvar}'"),
            ));
        }
        self.expect(&TokenKind::Eq, "'='")?;
        let start = self.parse_expr()?;
        self.expect(&TokenKind::Semi, "';'")?;
        self.expect(
            &TokenKind::Ident(genvar.clone()),
            &format!("genvar '{genvar}'"),
        )?;
        let inclusive = self.eat(&TokenKind::Le);
        if !inclusive {
            self.expect(
                &TokenKind::Lt,
                "'<' or '<=' for an ascending generate-for loop",
            )?;
        }
        let limit = self.parse_expr()?;
        self.expect(&TokenKind::Semi, "';'")?;
        let step = self.parse_loop_step(&genvar, "generate-for")?;
        self.expect(&TokenKind::RParen, "')'")?;
        self.expect(&TokenKind::Begin, "'begin'")?;
        self.expect(&TokenKind::Colon, "':' before generate block label")?;
        let (label, label_span) = self.expect_ident("generate block label")?;
        let mut instances = Vec::new();
        let mut analog_blocks = Vec::new();
        loop {
            match self.peek_kind() {
                TokenKind::Analog => analog_blocks.push(self.parse_analog_block()?),
                _ if self.looks_like_contribution() => self.reject_outside_contribution(),
                TokenKind::Ident(_) if self.looks_like_instance() => {
                    instances.push(self.parse_instance()?)
                }
                TokenKind::End => {
                    self.bump();
                    if self.eat(&TokenKind::Colon) {
                        self.expect(
                            &TokenKind::Ident(label.clone()),
                            &format!("closing label '{label}'"),
                        )?;
                    }
                    break;
                }
                _ => {
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR017",
                        self.peek().span,
                        "expected an instance, analog block or 'end' in generate-for block",
                    ));
                    return None;
                }
            }
        }
        Some(GenerateFor {
            genvar,
            start,
            limit,
            inclusive,
            step,
            label,
            label_span,
            instances,
            analog_blocks,
            span,
        })
    }

    // Normalize the update to a signed increment. Never execute an arbitrary
    // assignment as a loop update during elaboration.
    fn parse_loop_step(&mut self, genvar: &str, context: &str) -> Option<Expr> {
        let var = TokenKind::Ident(genvar.to_string());
        let expected = format!("index '{genvar}' in {context} step");
        let mut update = self.expect(&var, &expected)?.span;
        let integer = |value, span| {
            Expr::Number(
                value,
                NumberLiteral {
                    kind: NumericKind::Integer,
                    span,
                },
            )
        };
        let assignment = self.eat(&TokenKind::Eq);
        if assignment {
            update.end = self.expect(&var, &expected)?.span.end;
            if *self.peek_kind() == TokenKind::RParen {
                return Some(integer(0., update));
            }
        }
        let mut op = self.bump();
        if !matches!(op.kind, TokenKind::Plus | TokenKind::Minus) {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR017",
                op.span,
                format!("expected a constant increment in {context} step"),
            ));
            return None;
        }
        let amount = if assignment {
            self.parse_binary(Self::MULTIPLICATIVE)?
        } else if self.peek_kind() == &op.kind {
            op.span.end = self.bump().span.end;
            integer(1., op.span)
        } else {
            op.span.end = self
                .expect(&TokenKind::Eq, &format!("'=' in {context} step"))?
                .span
                .end;
            self.parse_expr()?
        };
        Some(if op.kind == TokenKind::Minus {
            Expr::Unary {
                op: UnaryOp::Neg,
                expr: Box::new(amount),
                span: op.span,
            }
        } else {
            amount
        })
    }

    fn looks_like_instance(&self) -> bool {
        // Pattern 1: ModName #(...) inst (...)
        // Pattern 2: ModName inst (...)
        let Some(t1) = self.peek_n(1) else {
            return false;
        };
        if t1.kind == TokenKind::Hash {
            return true;
        }
        if matches!(t1.kind, TokenKind::Ident(_)) {
            if let Some(t2) = self.peek_n(2) {
                if t2.kind == TokenKind::LParen {
                    return true;
                }
            }
        }
        false
    }

    fn parse_instance(&mut self) -> Option<InstanceDecl> {
        let (module_name, span) = self.expect_ident("module type")?;
        let param_overrides = if self.eat(&TokenKind::Hash) {
            self.parse_param_override_list()
        } else {
            Vec::new()
        };
        let (instance_name, _) = self.expect_ident("instance name")?;
        self.expect(&TokenKind::LParen, "'('");
        let mut connections = Vec::new();
        while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
            let named = self.eat(&TokenKind::Dot);
            if named {
                let (port, pspan) = self.expect_ident("port name")?;
                self.expect(&TokenKind::LParen, "'('");
                if self.eat(&TokenKind::RParen) {
                    connections.push(PortConnection::Open {
                        port: Some(port),
                        span: pspan,
                    });
                } else {
                    let (net, _) = self.terminal("net name")?;
                    self.expect(&TokenKind::RParen, "')'");
                    connections.push(PortConnection::Named {
                        port,
                        net,
                        span: pspan,
                    });
                }
            } else if *self.peek_kind() == TokenKind::Comma {
                connections.push(PortConnection::Open {
                    port: None,
                    span: self.peek().span,
                });
            } else {
                let (net, nspan) = self.terminal("net name")?;
                connections.push(PortConnection::Positional { net, span: nspan });
            }
            if !self.eat(&TokenKind::Comma) {
                break;
            }
            if !named && *self.peek_kind() == TokenKind::RParen {
                connections.push(PortConnection::Open {
                    port: None,
                    span: self.peek().span,
                });
            }
        }
        self.expect(&TokenKind::RParen, "')'");
        self.expect(&TokenKind::Semi, "';'");
        Some(InstanceDecl {
            module_name,
            instance_name,
            param_overrides,
            connections,
            span,
        })
    }

    fn parse_port_discipline(&mut self) -> Option<(String, Span)> {
        let discipline = match self.peek_kind() {
            TokenKind::Ident(name)
                if self.peek_n(1).is_some_and(|t| {
                    matches!(t.kind, TokenKind::Ident(_) | TokenKind::LBracket)
                }) =>
            {
                name.clone()
            }
            TokenKind::Real => "wreal".into(),
            _ => return None,
        };
        Some((discipline, self.bump().span))
    }

    fn parse_port_list(&mut self) -> HeaderPorts {
        let mut ports = HeaderPorts::default();
        if !self.eat(&TokenKind::LParen) {
            return ports;
        }
        let mut dir = None;
        let mut discipline = None;
        let mut bit_range = None;
        while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
            let start = self.peek().span;
            let new_dir = match self.peek_kind() {
                TokenKind::Input => Some(PortDir::Input),
                TokenKind::Output => Some(PortDir::Output),
                TokenKind::Inout => Some(PortDir::Inout),
                _ => None,
            };
            if new_dir.is_some() {
                self.bump();
                dir = new_dir;
            }
            // A lone identifier continues the current declaration. A type or
            // direction starts a new group with its own discipline and range.
            let new_discipline = self.parse_port_discipline();
            if new_dir.is_some() || new_discipline.is_some() {
                discipline = new_discipline;
                bit_range = if *self.peek_kind() == TokenKind::LBracket {
                    self.parse_bit_range()
                } else {
                    None
                };
            }

            if let Some((name, nspan)) = self.expect_ident("port name") {
                match ports.by_name.entry(name.clone()) {
                    Entry::Vacant(entry) => {
                        entry.insert((ports.decls.len(), nspan));
                    }
                    Entry::Occupied(entry) => {
                        let (_, first) = entry.get();
                        self.errors.push(Diagnostic::error(
                            "VAMS-PAR002",
                            nspan,
                            format!(
                                "duplicate port declaration {name} (first declared at line {}, column {})",
                                first.line, first.col
                            ),
                        ));
                    }
                }
                ports.decls.push(PortDecl {
                    name,
                    dir,
                    discipline: discipline.as_ref().map(|(d, _)| d.clone()),
                    discipline_span: discipline.as_ref().map(|(_, span)| *span),
                    bit_range,
                    span: if new_dir.is_some() { start } else { nspan },
                });
            }
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::RParen, "')'");
        ports
    }

    fn parse_body_port_decl(&mut self, ports: &mut HeaderPorts) {
        let start = self.peek().span;
        let dir = match self.bump().kind {
            TokenKind::Input => PortDir::Input,
            TokenKind::Output => PortDir::Output,
            _ => PortDir::Inout,
        };
        let discipline = self.parse_port_discipline();
        let bit_range = if *self.peek_kind() == TokenKind::LBracket {
            self.parse_bit_range()
        } else {
            None
        };
        while let Some((name, span)) = self.expect_ident("port name") {
            match ports.get_mut(&name) {
                None => self.errors.push(Diagnostic::error(
                    "VAMS-PAR002",
                    span,
                    format!("port '{name}' is not listed in the module header"),
                )),
                Some(PortDecl {
                    dir: Some(previous),
                    ..
                }) => {
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR002",
                        span,
                        format!("duplicate port direction for {name} (already {previous}, redeclared {dir})"),
                    ));
                }
                Some(p) => {
                    p.dir = Some(dir);
                    match (&p.discipline, &discipline) {
                        (Some(old), Some((disc, disc_span)))
                            if crate::connect::canonical_discipline(old)
                                != crate::connect::canonical_discipline(disc) =>
                        {
                            self.errors.push(Diagnostic::error(
                                "VAMS-L002",
                                *disc_span,
                                format!(
                                    "port '{name}' has conflicting disciplines: \
                                     expected '{old}' from {}, actual '{disc}'",
                                    p.discipline_location()
                                ),
                            ));
                        }
                        (None, Some((disc, disc_span))) => {
                            p.discipline = Some(disc.clone());
                            p.discipline_span = Some(*disc_span);
                            p.span = start;
                        }
                        _ => {}
                    }
                    if bit_range.is_some() {
                        p.bit_range = bit_range;
                    }
                }
            }
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::Semi, "';'");
    }

    fn parse_net_decl_and_update_ports(&mut self, ports: &mut HeaderPorts) -> Option<NetDecl> {
        let start = self.peek().span;
        let (discipline, ground) = match self.bump().kind {
            TokenKind::Ident(s) => (s, false),
            TokenKind::Real => ("real".into(), false),
            TokenKind::Integer => ("integer".into(), false),
            TokenKind::Ground => ("electrical".into(), true),
            _ => return None,
        };
        let bit_range = if *self.peek_kind() == TokenKind::LBracket {
            self.parse_bit_range()
        } else {
            None
        };
        let mut names = Vec::new();
        let mut name_spans = Vec::new();
        while let Some((name, span)) = self.expect_ident("net name") {
            if let Some(p) = ports.get_mut(&name) {
                if p.discipline.is_none() {
                    p.discipline = Some(discipline.clone());
                    p.discipline_span = Some(start);
                }
                if p.bit_range.is_none() && bit_range.is_some() {
                    p.bit_range = bit_range;
                }
            }
            names.push(name);
            name_spans.push(span);
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::Semi, "';'");
        Some(NetDecl {
            discipline,
            ground,
            bit_range,
            names,
            name_spans,
            span: start,
        })
    }

    fn parse_bit_range(&mut self) -> Option<BitRange> {
        self.expect(&TokenKind::LBracket, "'['")?;
        let msb = self.parse_uint()?;
        self.expect(&TokenKind::Colon, "':'")?;
        let lsb = self.parse_uint()?;
        self.expect(&TokenKind::RBracket, "']'")?;
        Some(BitRange { msb, lsb })
    }

    fn parse_uint(&mut self) -> Option<u32> {
        if let TokenKind::Number(n, _) = *self.peek_kind() {
            let tok = self.bump();
            if n >= 0.0 && n.fract() == 0.0 && n <= u32::MAX as f64 {
                return Some(n as u32);
            }
            self.errors.push(Diagnostic::error(
                "VAMS-PAR011",
                tok.span,
                "expected non-negative integer",
            ));
            return None;
        }
        let tok = self.bump();
        self.errors.push(Diagnostic::error(
            "VAMS-PAR011",
            tok.span,
            "expected unsigned integer",
        ));
        None
    }

    fn parse_param_group(&mut self, params: &mut Vec<ParamDecl>, end: TokenKind) -> Option<()> {
        let local = *self.peek_kind() == TokenKind::Localparam;
        let mut start = self.bump().span;
        let ty = match self.peek_kind() {
            TokenKind::Real => {
                self.bump();
                Some("real".into())
            }
            TokenKind::Integer => {
                self.bump();
                Some("integer".into())
            }
            _ => None,
        };
        loop {
            let (name, _) = self.expect_ident("parameter name")?;
            self.expect(&TokenKind::Eq, "'='")?;
            let default = self.parse_expr()?;
            let constraints = self.parse_param_constraints(&name, &end);
            params.push(ParamDecl {
                local,
                name,
                ty: ty.clone(),
                default,
                constraints,
                span: start,
            });
            // In a module header a comma can also introduce a new declaration.
            if *self.peek_kind() != TokenKind::Comma
                || !self
                    .peek_n(1)
                    .is_some_and(|t| matches!(t.kind, TokenKind::Ident(_)))
            {
                return Some(());
            }
            self.bump();
            start = self.peek().span;
        }
    }

    fn parse_param_constraints(&mut self, name: &str, end: &TokenKind) -> Vec<ParamConstraint> {
        let mut constraints = Vec::new();
        while matches!(self.peek_kind(), TokenKind::From | TokenKind::Exclude) {
            let keyword = self.bump();
            let exclude = keyword.kind == TokenKind::Exclude;
            let start = self.pos;
            let first_error = self.errors.len();
            if let Some(range) = self.parse_param_range(exclude) {
                constraints.push(ParamConstraint {
                    exclude,
                    range,
                    span: keyword.span,
                });
                continue;
            }
            let clause = if exclude { "exclude" } else { "from" };
            for d in &mut self.errors[first_error..] {
                d.message = format!(
                    "malformed {clause} range for parameter '{name}': {}",
                    d.message
                );
            }
            // An incomplete expression may have consumed the declaration terminator.
            self.pos = start;
            while !matches!(
                self.peek_kind(),
                TokenKind::Semi
                    | TokenKind::EndModule
                    | TokenKind::EndConnectModule
                    | TokenKind::Eof
            ) {
                if self.peek_kind() == end
                    && self
                        .peek_n(1)
                        .is_some_and(|t| matches!(t.kind, TokenKind::LParen | TokenKind::Semi))
                {
                    break;
                }
                self.bump();
            }
            break;
        }
        constraints
    }

    fn parse_param_range(&mut self, exclude: bool) -> Option<ParamRange> {
        let start = self.pos;
        let closed = match self.peek_kind() {
            TokenKind::LBracket => true,
            TokenKind::LParen => false,
            _ if exclude => return self.parse_expr().map(ParamRange::Value),
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR001",
                    self.peek().span,
                    "expected '[' or '(' to start an interval",
                ));
                return None;
            }
        };
        self.bump();
        let lower = self.parse_expr()?;
        if exclude && !closed && *self.peek_kind() == TokenKind::RParen {
            // A parenthesized scalar expression can also start with '('.
            self.pos = start;
            return self.parse_expr().map(ParamRange::Value);
        }
        self.expect(&TokenKind::Colon, "':' between range bounds")?;
        let upper = self.parse_expr()?;
        let upper_closed = match self.peek_kind() {
            TokenKind::RBracket => true,
            TokenKind::RParen => false,
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR001",
                    self.peek().span,
                    "expected ']' or ')' to end the interval",
                ));
                return None;
            }
        };
        self.bump();
        Some(ParamRange::Interval {
            lower: self.range_bound(lower, closed, true)?,
            upper: self.range_bound(upper, upper_closed, false)?,
        })
    }

    fn range_bound(&mut self, expr: Expr, closed: bool, lower: bool) -> Option<Bound<Expr>> {
        let (negative, atom) = match &expr {
            Expr::Unary {
                op: UnaryOp::Neg,
                expr,
                ..
            } => (true, expr.as_ref()),
            Expr::Unary {
                op: UnaryOp::Pos,
                expr,
                ..
            } => (false, expr.as_ref()),
            _ => (false, &expr),
        };
        if matches!(atom, Expr::Ident(name, _) if name == "inf") {
            if negative != lower {
                let message = if lower {
                    "lower bound must be finite or -inf"
                } else {
                    "upper bound must be finite or inf"
                };
                let mut span = expr.span();
                span.end = atom.span().end;
                self.errors
                    .push(Diagnostic::error("VAMS-PAR016", span, message));
                return None;
            }
            return Some(Bound::Unbounded);
        }
        Some(if closed {
            Bound::Included(expr)
        } else {
            Bound::Excluded(expr)
        })
    }

    fn parse_param_override_list(&mut self) -> Vec<(String, Expr)> {
        let mut out = Vec::new();
        self.expect(&TokenKind::LParen, "'('");
        while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
            if self.eat(&TokenKind::Dot) {
                if let Some((name, _)) = self.expect_ident("parameter override name") {
                    self.expect(&TokenKind::LParen, "'('");
                    if let Some(expr) = self.parse_expr() {
                        out.push((name, expr));
                    }
                    self.expect(&TokenKind::RParen, "')'");
                }
            } else if let Some((name, _)) = self.expect_ident("parameter override name") {
                self.expect(&TokenKind::Eq, "'='");
                if let Some(expr) = self.parse_expr() {
                    out.push((name, expr));
                }
            }
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::RParen, "')'");
        out
    }

    fn parse_analog_block(&mut self) -> Option<AnalogBlock> {
        let span = self.bump().span; // `analog`
        let body = self.parse_analog_stmt()?;
        Some(AnalogBlock { body, span })
    }

    fn parse_analog_stmt(&mut self) -> Option<AnalogStmt> {
        self.nested(Self::parse_statement_body)
    }

    fn parse_statement_body(&mut self) -> Option<AnalogStmt> {
        // Keep the body in the current statement context, including any
        // enclosing if/else, even when an extra 'analog' precedes it.
        while *self.peek_kind() == TokenKind::Analog {
            let span = self.bump().span;
            self.errors.push(Diagnostic::error(
                "VAMS-PAR012",
                span,
                "nested analog blocks are not allowed; use 'begin' and 'end' to group statements",
            ));
        }
        match self.peek_kind().clone() {
            TokenKind::Begin => {
                let span = self.bump().span;
                // Optional `: block_name`
                if self.eat(&TokenKind::Colon) {
                    let _ = self.expect_ident("block name");
                }
                let mut stmts = Vec::new();
                while !matches!(self.peek_kind(), TokenKind::End | TokenKind::Eof) {
                    if let Some(s) = self.parse_analog_stmt() {
                        stmts.push(s);
                    }
                }
                self.expect(&TokenKind::End, "'end'");
                Some(AnalogStmt::Block { stmts, span })
            }
            TokenKind::Case => self.parse_analog_case(),
            TokenKind::For => self.parse_analog_for(),
            TokenKind::If => {
                let span = self.bump().span;
                self.expect(&TokenKind::LParen, "'('")?;
                let cond = self.parse_expr()?;
                self.expect(&TokenKind::RParen, "')'")?;
                // Consume the else branch even when the first statement failed.
                let then_branch = self.parse_analog_stmt();
                let else_branch = if self.eat(&TokenKind::Else) {
                    Some(Box::new(self.parse_analog_stmt()?))
                } else {
                    None
                };
                Some(AnalogStmt::If {
                    cond,
                    then_branch: Box::new(then_branch?),
                    else_branch,
                    span,
                })
            }
            TokenKind::At => {
                let span = self.bump().span;
                self.expect(&TokenKind::LParen, "'('")?;
                let event = self.parse_analog_event();
                // Consume the body even after a bad argument list so it cannot
                // produce a cascade of unrelated module-level diagnostics.
                self.expect(&TokenKind::RParen, "')'")?;
                let body = Box::new(self.parse_analog_stmt()?);
                Some(AnalogStmt::Event {
                    event: event?,
                    body,
                    span,
                })
            }
            TokenKind::Semi => {
                let span = self.bump().span;
                Some(AnalogStmt::Empty(span))
            }
            TokenKind::Ident(name) if name.starts_with('$') => {
                let call = self.parse_named_expr(name, true)?;
                self.expect(&TokenKind::Semi, "';' after system task")?;
                Some(AnalogStmt::SystemTask(call))
            }
            TokenKind::Ident(_) if self.peek_n(1).is_some_and(|t| t.kind == TokenKind::Eq) => {
                let (lhs, span) = self.expect_ident("variable")?;
                self.bump();
                if self.at_statement_end() {
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR019",
                        self.peek().span,
                        format!("missing right-hand side of analog assignment to '{lhs}'"),
                    ));
                    self.eat(&TokenKind::Semi);
                    return None;
                }
                let rhs = self.parse_expr()?;
                self.expect(&TokenKind::Semi, "';' after analog assignment");
                Some(AnalogStmt::Assign { lhs, rhs, span })
            }
            _ => self.parse_contribution(),
        }
    }

    fn parse_analog_for(&mut self) -> Option<AnalogStmt> {
        let span = self.bump().span;
        self.expect(&TokenKind::LParen, "'(' after analog for")?;
        let inline = self.eat(&TokenKind::Integer) || self.eat(&TokenKind::Genvar);
        let (index, index_span) = self.expect_ident("analog for index")?;
        let local = inline || self.genvars.contains(&index);
        self.expect(&TokenKind::Eq, "'=' in analog for initializer")?;
        let start = self.parse_expr()?;
        self.expect(&TokenKind::Semi, "';' after analog for initializer")?;
        self.expect(
            &TokenKind::Ident(index.clone()),
            &format!("index '{index}' in analog for condition"),
        )?;
        let op = self.bump();
        let comparison = match op.kind {
            TokenKind::Lt => BinaryOp::Lt,
            TokenKind::Le => BinaryOp::Le,
            TokenKind::Gt => BinaryOp::Gt,
            TokenKind::Ge => BinaryOp::Ge,
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR019",
                    op.span,
                    "expected '<', '<=', '>' or '>=' in analog for condition",
                ));
                return None;
            }
        };
        let limit = self.parse_expr()?;
        self.expect(&TokenKind::Semi, "';' after analog for condition")?;
        let step = self.parse_loop_step(&index, "analog for")?;
        self.expect(&TokenKind::RParen, "')' after analog for step")?;
        let body = self.parse_analog_stmt()?;
        Some(AnalogStmt::For(Box::new(AnalogFor {
            index,
            index_span,
            local,
            start,
            comparison,
            limit,
            step,
            body,
            span,
        })))
    }

    // Numeric case is a first-match chain. The default is the fallback even
    // when written before an explicit item. A missing default falls through.
    fn parse_analog_case(&mut self) -> Option<AnalogStmt> {
        let span = self.bump().span;
        self.expect(&TokenKind::LParen, "'(' after case")?;
        let selector = self.parse_expr()?;
        self.expect(&TokenKind::RParen, "')' after case selector")?;
        let mut items = Vec::new();
        let mut fallback = None;
        while !matches!(
            self.peek_kind(),
            TokenKind::EndCase
                | TokenKind::End
                | TokenKind::EndModule
                | TokenKind::EndConnectModule
                | TokenKind::Eof
        ) {
            let label = self.peek().span;
            if self.eat(&TokenKind::Default) {
                if fallback.is_some() {
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR019",
                        label,
                        "duplicate default in analog case",
                    ));
                }
                self.eat(&TokenKind::Colon);
                fallback = Some(self.parse_analog_stmt().unwrap_or(AnalogStmt::Empty(label)));
                continue;
            }
            // Bound the depth of the resulting recursive statement tree.
            if items.len() >= 64 {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR019",
                    label,
                    "analog case exceeds 64 items",
                ));
                return None;
            }
            let mut cond = None;
            let mut labels = 0;
            loop {
                labels += 1;
                if labels > 64 {
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR019",
                        self.peek().span,
                        "analog case item exceeds 64 labels",
                    ));
                    return None;
                }
                let value = self.parse_expr()?;
                let test = Expr::Binary {
                    op: BinaryOp::Eq,
                    lhs: Box::new(selector.clone()),
                    rhs: Box::new(value),
                    span: label,
                };
                cond = Some(match cond {
                    None => test,
                    Some(prev) => Expr::Binary {
                        op: BinaryOp::Or,
                        lhs: Box::new(prev),
                        rhs: Box::new(test),
                        span: label,
                    },
                });
                if !self.eat(&TokenKind::Comma) {
                    break;
                }
            }
            self.expect(&TokenKind::Colon, "':' after case label")?;
            items.push((
                cond?,
                self.parse_analog_stmt().unwrap_or(AnalogStmt::Empty(label)),
            ));
        }
        self.expect(&TokenKind::EndCase, "'endcase'")?;
        if items.is_empty() {
            if let Some(body) = fallback {
                // Keep the selector visible to expression validation.
                return Some(AnalogStmt::Block {
                    stmts: vec![
                        AnalogStmt::If {
                            cond: selector,
                            then_branch: Box::new(AnalogStmt::Empty(span)),
                            else_branch: None,
                            span,
                        },
                        body,
                    ],
                    span,
                });
            }
            self.errors
                .push(Diagnostic::error("VAMS-PAR019", span, "empty analog case"));
        }
        for (cond, body) in items.into_iter().rev() {
            fallback = Some(AnalogStmt::If {
                cond,
                then_branch: Box::new(body),
                else_branch: fallback.map(Box::new),
                span,
            });
        }
        // Each case expands into a chain of if statements. Bound the
        // combined depth even when a late item is itself another case.
        let mut pending = vec![(fallback.as_ref()?, 1)];
        while let Some((stmt, depth)) = pending.pop() {
            if depth > 128 {
                return self.too_deep();
            }
            match stmt {
                AnalogStmt::If {
                    then_branch,
                    else_branch,
                    ..
                } => {
                    pending.push((then_branch, depth + 1));
                    if let Some(no) = else_branch {
                        pending.push((no, depth + 1));
                    }
                }
                AnalogStmt::Block { stmts, .. } => {
                    pending.extend(stmts.iter().map(|s| (s, depth + 1)))
                }
                AnalogStmt::Event { body, .. } => pending.push((body, depth + 1)),
                AnalogStmt::For(header) => pending.push((&header.body, depth + 1)),
                _ => {}
            }
        }
        fallback
    }

    fn at_statement_end(&self) -> bool {
        matches!(
            self.peek_kind(),
            TokenKind::Semi
                | TokenKind::End
                | TokenKind::Else
                | TokenKind::EndCase
                | TokenKind::EndModule
                | TokenKind::EndConnectModule
                | TokenKind::Eof
        )
    }

    // The rest of a malformed contribution is not a new statement. Keep
    // the enclosing end/else available to the caller during recovery.
    fn recover_contribution(&mut self) {
        while !self.at_statement_end() {
            self.bump();
        }
        self.eat(&TokenKind::Semi);
    }

    fn contribution_operand(&mut self) -> Option<Expr> {
        let expr = self.parse_expr();
        if expr.is_none() && self.tokens[self.pos.saturating_sub(1)].kind != TokenKind::Semi {
            self.recover_contribution();
        }
        expr
    }

    fn parse_contribution(&mut self) -> Option<AnalogStmt> {
        let span = self.peek().span;
        let mut lhs_span = span;
        let lhs = if *self.peek_kind() == TokenKind::Contribute {
            None
        } else {
            let expr = self.contribution_operand()?;
            lhs_span.end = self.tokens[self.pos - 1].span.end;
            Some(expr)
        };
        if !self.eat(&TokenKind::Contribute) {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR014",
                self.peek().span,
                "expected '<+' after branch access for an analog contribution",
            ));
            self.recover_contribution();
            return None;
        }
        let lhs = match lhs {
            // Parentheses are erased by parse_expr, so also require the
            // accessor itself to start the statement.
            Some(Expr::Branch(access)) if access.span == span => Some(access),
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR014",
                    lhs_span,
                    "left-hand side of '<+' must be a V or I branch access",
                ));
                None
            }
        };
        if self.at_statement_end() || *self.peek_kind() == TokenKind::Contribute {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR014",
                self.peek().span,
                "expected a numeric right-hand side after '<+' in branch contribution",
            ));
            self.recover_contribution();
            return None;
        }
        let rhs = self.contribution_operand()?;
        if *self.peek_kind() == TokenKind::Contribute {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR014",
                self.peek().span,
                "chained '<+' operators are invalid; write each branch contribution separately",
            ));
            self.recover_contribution();
            return None;
        }
        self.expect(&TokenKind::Semi, "';' after analog contribution")?;
        Some(AnalogStmt::Contribute {
            lhs: lhs?,
            rhs,
            span,
        })
    }

    fn parse_event_args<const MAX: usize>(
        &mut self,
        name: &str,
        span: Span,
        expected: &str,
    ) -> Option<[Option<Expr>; MAX]> {
        self.expect(&TokenKind::LParen, "'('")?;
        let mut args = [const { None }; MAX];
        let mut count = 0;
        let mut missing = None;
        if *self.peek_kind() != TokenKind::RParen {
            loop {
                count += 1;
                if matches!(self.peek_kind(), TokenKind::Comma | TokenKind::RParen) {
                    missing.get_or_insert((count, self.peek().span));
                } else {
                    let expr = self.parse_expr()?;
                    if let Some(slot) = args.get_mut(count - 1) {
                        *slot = Some(expr);
                    }
                }
                if !self.eat(&TokenKind::Comma) {
                    break;
                }
            }
        }
        self.expect(&TokenKind::RParen, "')'")?;
        if let Some((index, at)) = missing {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR013",
                at,
                format!("{name} expects {expected}, missing argument {index}"),
            ));
            return None;
        }
        if !(1..=MAX).contains(&count) {
            self.errors.push(Diagnostic::error(
                "VAMS-PAR013",
                span,
                crate::typed::arity(name, expected, count),
            ));
            return None;
        }
        Some(args)
    }

    fn parse_analog_event(&mut self) -> Option<AnalogEvent> {
        let (name, span) = self.expect_ident("analog event")?;
        let event = match name.as_str() {
            "cross" => {
                let [expr, dir, time_tol, expr_tol] =
                    self.parse_event_args(&name, span, "one to four arguments")?;
                AnalogEvent::Cross {
                    expr: expr?,
                    dir: dir.map(Box::new),
                    time_tol,
                    expr_tol,
                    span,
                }
            }
            "above" => {
                let [expr, time_tol, expr_tol] =
                    self.parse_event_args(&name, span, "one to three arguments")?;
                AnalogEvent::Above {
                    expr: expr?,
                    time_tol,
                    expr_tol,
                    span,
                }
            }
            "timer" => {
                let [start, period] = self.parse_event_args(&name, span, "one or two arguments")?;
                AnalogEvent::Timer {
                    start: start?,
                    period,
                    span,
                }
            }
            "initial_step" => {
                let mut analyses = Vec::new();
                if self.eat(&TokenKind::LParen) {
                    loop {
                        let TokenKind::StringLit(analysis) = self.peek_kind() else {
                            self.errors.push(Diagnostic::error(
                                "VAMS-PAR013",
                                self.peek().span,
                                "initial_step expects a quoted analysis name",
                            ));
                            return None;
                        };
                        analyses.push(analysis.clone());
                        self.bump();
                        if !self.eat(&TokenKind::Comma) {
                            break;
                        }
                    }
                    self.expect(&TokenKind::RParen, "')'")?;
                }
                AnalogEvent::InitialStep { analyses, span }
            }
            "final_step" => {
                if self.eat(&TokenKind::LParen) {
                    while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
                        self.bump();
                    }
                    self.expect(&TokenKind::RParen, "')'");
                }
                AnalogEvent::FinalStep(span)
            }
            other => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR013",
                    span,
                    format!("unknown analog event '{other}'"),
                ));
                return None;
            }
        };
        if let Err(d) = event.resolve_arguments(None) {
            self.errors.push(d);
        }
        Some(event)
    }

    fn terminal(&mut self, label: &str) -> Option<(String, Span)> {
        if matches!(self.peek_kind(), TokenKind::Number(0., _)) {
            return Some(("0".into(), self.bump().span));
        }
        self.expect_ident(label)
    }

    fn parse_branch_access(&mut self) -> Option<BranchAccess> {
        let (name, span) = self.expect_ident("branch access")?;
        let kind = match name.as_str() {
            "V" => AccessKind::Voltage,
            "I" => AccessKind::Current,
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR014",
                    span,
                    format!("expected V or I branch access, found '{name}'"),
                ));
                return None;
            }
        };
        let (p, n, spans) = self.parse_branch_terminals(span)?;
        Some(BranchAccess {
            kind,
            p,
            n,
            span,
            spans: Box::new(spans),
        })
    }

    fn parse_branch_decl(&mut self) -> Option<BranchDecl> {
        let span = self.bump().span;
        let (p, n, mut spans) = self.parse_branch_terminals(span)?;
        let mut names = Vec::new();
        loop {
            names.push(self.expect_ident("branch name")?);
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        spans.access.end = self.expect(&TokenKind::Semi, "';'")?.span.end;
        Some(BranchDecl { names, p, n, spans })
    }

    fn parse_branch_terminals(
        &mut self,
        span: Span,
    ) -> Option<(String, Option<String>, BranchSpans)> {
        self.expect(&TokenKind::LParen, "'('")?;
        let terminal = |parser: &mut Self, position: &str| {
            if matches!(
                parser.peek_kind(),
                TokenKind::Ident(_) | TokenKind::Number(0., _)
            ) {
                parser.terminal(position)
            } else {
                parser.errors.push(Diagnostic::error(
                    "VAMS-PAR014",
                    parser.peek().span,
                    format!("expected {position} branch terminal (identifier or ground 0)"),
                ));
                None
            }
        };
        let (p, p_span) = terminal(self, "positive")?;
        let (n, n_span) = if self.eat(&TokenKind::Comma) {
            let (name, span) = terminal(self, "negative")?;
            (Some(name), Some(span))
        } else {
            (None, None)
        };
        let end = self
            .expect(&TokenKind::RParen, "')' after one or two branch terminals")?
            .span
            .end;
        Some((
            p,
            n,
            BranchSpans {
                access: Span { end, ..span },
                p: p_span,
                n: n_span,
            },
        ))
    }

    // Expression parser (precedence climbing)
    fn parse_expr(&mut self) -> Option<Expr> {
        self.nested(Self::parse_ternary)
    }

    fn parse_ternary(&mut self) -> Option<Expr> {
        let cond = self.parse_binary(0)?;
        if *self.peek_kind() == TokenKind::Question {
            let span = self.bump().span;
            let then_expr = self.parse_expr()?;
            self.expect(&TokenKind::Colon, "':'")?;
            let else_expr = self.parse_expr()?;
            Some(Expr::Ternary {
                cond: Box::new(cond),
                then_expr: Box::new(then_expr),
                else_expr: Box::new(else_expr),
                span,
            })
        } else {
            Some(cond)
        }
    }

    const MULTIPLICATIVE: u8 = 10;

    fn parse_binary(&mut self, minimum: u8) -> Option<Expr> {
        let mut lhs = self.parse_unary()?;
        let mut operators = 0;
        loop {
            let (op, precedence) = match self.peek_kind() {
                TokenKind::OrOr => (BinaryOp::Or, 1),
                TokenKind::AndAnd => (BinaryOp::And, 2),
                TokenKind::BitOr => (BinaryOp::BitOr, 3),
                TokenKind::BitXor => (BinaryOp::BitXor, 4),
                TokenKind::BitXnor => (BinaryOp::BitXnor, 4),
                TokenKind::BitAnd => (BinaryOp::BitAnd, 5),
                TokenKind::EqEq => (BinaryOp::Eq, 6),
                TokenKind::NotEq => (BinaryOp::Ne, 6),
                TokenKind::Lt => (BinaryOp::Lt, 7),
                TokenKind::Le => (BinaryOp::Le, 7),
                TokenKind::Gt => (BinaryOp::Gt, 7),
                TokenKind::Ge => (BinaryOp::Ge, 7),
                TokenKind::Shl => (BinaryOp::Shl, 8),
                TokenKind::Shr => (BinaryOp::Shr, 8),
                TokenKind::Ashl => (BinaryOp::Ashl, 8),
                TokenKind::Ashr => (BinaryOp::Ashr, 8),
                TokenKind::Plus => (BinaryOp::Add, 9),
                TokenKind::Minus => (BinaryOp::Sub, 9),
                TokenKind::Star => (BinaryOp::Mul, Self::MULTIPLICATIVE),
                TokenKind::Slash => (BinaryOp::Div, Self::MULTIPLICATIVE),
                TokenKind::Percent => (BinaryOp::Mod, Self::MULTIPLICATIVE),
                TokenKind::Pow => (BinaryOp::Pow, 11),
                _ => break,
            };
            if precedence < minimum {
                break;
            }
            operators += 1;
            if operators > 128 {
                return self.too_deep();
            }
            let span = self.bump().span;
            // All binary operators associate to the left.
            let rhs = self.nested(|p| p.parse_binary(precedence + 1))?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        // Left-associative chains grow the AST without growing the parser
        // stack. Parentheses can join several such chains into a deeper tree.
        if operators > 0 && !expression_fits(&lhs, 128) {
            return self.too_deep();
        }
        Some(lhs)
    }

    fn parse_unary(&mut self) -> Option<Expr> {
        let op = match self.peek_kind() {
            TokenKind::Minus => Some(UnaryOp::Neg),
            TokenKind::Plus => Some(UnaryOp::Pos),
            TokenKind::Bang => Some(UnaryOp::Not),
            TokenKind::BitNot => Some(UnaryOp::BitNot),
            _ => None,
        };
        if let Some(op) = op {
            let span = self.bump().span;
            let mut expr = self.nested(Self::parse_unary)?;
            // The sign is a separate token. Recover the exact signed minimum
            // and preserve explicit word complements such as ~4294967295.
            // A decimal point, suffix or exponent still denotes a real.
            if let Expr::Number(n, literal) = &mut expr {
                let word = match op {
                    UnaryOp::Neg => *n == -f64::from(i32::MIN),
                    UnaryOp::BitNot => *n <= f64::from(u32::MAX),
                    _ => false,
                };
                if word
                    && literal.kind == NumericKind::Real
                    && self.src[literal.span.start..literal.span.end]
                        .bytes()
                        .all(|c| c.is_ascii_digit() || c == b'_')
                {
                    literal.kind = NumericKind::Integer;
                }
            }
            return Some(Expr::Unary {
                op,
                expr: Box::new(expr),
                span,
            });
        }
        self.parse_primary()
    }

    fn parse_call_arg(&mut self, name: &str, index: usize) -> Option<Expr> {
        if name.starts_with('$') || (matches!(index, 1 | 2) && crate::typed::is_laplace(name)) {
            if index == 1
                && matches!(name, "laplace_zp" | "laplace_zd")
                && *self.peek_kind() == TokenKind::Comma
            {
                // LRM null zeros argument denotes the empty product.
                return Some(Expr::Array(Vec::new(), self.peek().span));
            }
            if matches!(
                self.peek_kind(),
                TokenKind::ApostropheLBrace | TokenKind::LBrace
            ) {
                let mut span = self.bump().span;
                let mut elements = Vec::new();
                if *self.peek_kind() != TokenKind::RBrace {
                    loop {
                        elements.push(self.parse_expr()?);
                        if !self.eat(&TokenKind::Comma) {
                            break;
                        }
                    }
                }
                span.end = self.expect(&TokenKind::RBrace, "'}'")?.span.end;
                return Some(Expr::Array(elements, span));
            }
        }
        self.parse_expr()
    }

    fn parse_named_expr(&mut self, name: String, task: bool) -> Option<Expr> {
        let span = self.bump().span;
        let parenthesized = self.eat(&TokenKind::LParen);
        let system = name.starts_with('$');
        let mut missing = None;
        let mut args = Vec::new();
        if parenthesized {
            if *self.peek_kind() != TokenKind::RParen {
                loop {
                    if system && matches!(self.peek_kind(), TokenKind::Comma | TokenKind::RParen) {
                        missing.get_or_insert((args.len() + 1, self.peek().span));
                    } else {
                        args.push(self.parse_call_arg(&name, args.len())?);
                    }
                    if !self.eat(&TokenKind::Comma) {
                        break;
                    }
                }
            }
            self.expect(&TokenKind::RParen, "')'")?;
        }
        if let Some((index, at)) = missing {
            self.errors.push(Diagnostic::error(
                self.system_code,
                at,
                format!("{name} missing argument {index}"),
            ));
        } else if system {
            if let Err(err) = self.check_system_call(&name, &args, span, task) {
                self.errors.push(err);
            }
        }
        Some(if parenthesized {
            Expr::Call { name, args, span }
        } else {
            Expr::Ident(name, span)
        })
    }

    // Check signatures before constant folding or backend restrictions can
    // obscure the offending call, including calls in inactive expressions.
    fn check_system_call(
        &self,
        name: &str,
        args: &[Expr],
        span: Span,
        task: bool,
    ) -> Result<(), Diagnostic> {
        let invalid = |message| Diagnostic::error(self.system_code, span, message);
        let (is_task, counts, expected) = match name {
            "$table_model" => {
                return crate::typed::check_analog_call(name, args, span, self.system_code)
            }
            "$vt" => (false, 0..=1, "zero or one argument"),
            "$temperature" | "$abstime" | "$mfactor" => (false, 0..=0, "no arguments"),
            "$simparam" => (false, 1..=2, "one or two arguments"),
            "$param_given" | "$port_connected" => (false, 1..=1, "one argument"),
            "$bound_step" => (true, 1..=1, "one argument"),
            "$discontinuity" => (true, 0..=1, "zero or one argument"),
            _ => {
                let kind = if task { "task" } else { "function" };
                return Err(invalid(format!("unsupported system {kind} '{name}'")));
            }
        };
        if !counts.contains(&args.len()) {
            return Err(invalid(crate::typed::arity(name, expected, args.len())));
        }
        // $simparam takes a string key followed by an optional numeric default.
        // A parameter reference can also supply the key.
        let numeric = if name == "$simparam" {
            if !matches!(args[0], Expr::StringLit(..) | Expr::Ident(..)) {
                return Err(invalid("$simparam expects a string key".into()));
            }
            args.get(1)
        } else {
            args.first()
        };
        if let Some((span, kind)) = numeric.and_then(non_numeric_operand) {
            return Err(Diagnostic::error(
                self.system_code,
                span,
                format!("{name} expects a real scalar argument, got {kind}"),
            ));
        }
        if is_task != task {
            return Err(invalid(if task {
                format!("system function '{name}' requires an expression context")
            } else {
                format!("system task '{name}' cannot be used as an expression")
            }));
        }
        Ok(())
    }

    fn parse_primary(&mut self) -> Option<Expr> {
        match self.peek_kind().clone() {
            TokenKind::Number(n, kind) => {
                let span = self.bump().span;
                Some(Expr::Number(n, NumberLiteral { kind, span }))
            }
            TokenKind::StringLit(s) => {
                let span = self.bump().span;
                Some(Expr::StringLit(s, span))
            }
            TokenKind::LParen => {
                self.bump();
                let e = self.parse_expr()?;
                self.expect(&TokenKind::RParen, "')'")?;
                Some(e)
            }
            TokenKind::Ident(name) => {
                if (name == "V" || name == "I")
                    && self.peek_n(1).is_some_and(|t| t.kind == TokenKind::LParen)
                {
                    return Some(Expr::Branch(self.parse_branch_access()?));
                }
                self.parse_named_expr(name, false)
            }
            _ => {
                let tok = self.bump();
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR015",
                    tok.span,
                    format!("expected expression, found {:?}", tok.kind),
                ));
                None
            }
        }
    }
}

fn expression_fits(expr: &Expr, depth: usize) -> bool {
    let Some(rest) = depth.checked_sub(1) else {
        return false;
    };
    let fits = |e: &Expr| expression_fits(e, rest);
    match expr {
        Expr::Unary { expr, .. } => fits(expr),
        Expr::Binary { lhs, rhs, .. } => fits(lhs) && fits(rhs),
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => fits(cond) && fits(then_expr) && fits(else_expr),
        Expr::Call { args, .. } | Expr::Array(args, _) => args.iter().all(fits),
        _ => true,
    }
}

// Integer scalars promote to real. Nested calls have their own signatures
// (for example a noise label can be a string).
fn non_numeric_operand(expr: &Expr) -> Option<(Span, &'static str)> {
    match expr {
        Expr::StringLit(_, span) => Some((*span, "string")),
        Expr::Array(_, span) => Some((*span, "array")),
        Expr::Call { name, args, .. }
            if crate::typed::is_unary_math(name) || crate::typed::is_binary_math(name) =>
        {
            args.iter().find_map(non_numeric_operand)
        }
        Expr::Unary { expr, .. } => non_numeric_operand(expr),
        Expr::Binary { lhs, rhs, .. } => {
            non_numeric_operand(lhs).or_else(|| non_numeric_operand(rhs))
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => non_numeric_operand(cond)
            .or_else(|| non_numeric_operand(then_expr))
            .or_else(|| non_numeric_operand(else_expr)),
        _ => None,
    }
}

/// Evaluates a constant numeric expression if possible.
pub fn eval_const_expr(expr: &Expr) -> Option<f64> {
    crate::ir::eval_with_params::<f64>(expr, &Default::default())
}

fn parse_timescale(rest: &str, span: Span) -> Option<Timescale> {
    let (u, p) = rest.split_once('/')?;
    let unit_sec = parse_time_literal(u.trim())?;
    let precision_sec = parse_time_literal(p.trim())?;
    Some(Timescale {
        unit_sec,
        precision_sec,
        span,
    })
}

fn parse_time_literal(raw: &str) -> Option<f64> {
    let split = raw.find(|c: char| !c.is_ascii_digit())?;
    let num: f64 = raw[..split].parse().ok()?;
    let unit = raw[split..].trim();
    let mult = match unit {
        "s" => 1.0,
        "ms" => 1e-3,
        "us" => 1e-6,
        "ns" => 1e-9,
        "ps" => 1e-12,
        "fs" => 1e-15,
        _ => return None,
    };
    Some(num * mult)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parameter_defaults_preserve_precedence_and_nested_conditionals() {
        for (expression, expected) in [
            ("16 / 4 / 2 + 3 * 2", 8.),
            ("1 + 2 << 2", 12.),
            ("1 || 0 && 0 ? 7 : 8", 7.),
            ("1 ? 0 : 1 ? 2 : 3", 0.),
            ("0 ? 1 : 1 ? 4 : 5", 4.),
        ] {
            let source = format!("module m(); parameter real p = {expression}; endmodule");
            for parse in [parse_vams, parse_typed_source] {
                let file = parse(&source).unwrap();
                let TopItem::Module(module) = &file.items[0] else {
                    panic!("expected module");
                };
                assert_eq!(
                    eval_const_expr(&module.params[0].default),
                    Some(expected),
                    "{expression}"
                );
            }
        }
    }

    #[test]
    fn compact_model_system_functions_parse_in_expressions() {
        let source = r#"module model(inout electrical p);
            parameter real width = 1;
            analog I(p) <+ $mfactor * $simparam("gmin", 1e-12) * V(p)
                + $mfactor() * $simparam("tnom") + $param_given(width)
                + $port_connected(p) + $abstime + $temperature() + $vt($temperature);
        endmodule"#;
        for parse in [parse_vams, parse_typed_source] {
            parse(source).unwrap();
            for (call, reason) in [
                ("$mfactor(1)", "no arguments"),
                ("$param_given()", "one argument"),
                ("$port_connected(p,p)", "one argument"),
                ("$simparam()", "one or two arguments"),
                (r#"$simparam("gmin", "bad")"#, "real scalar"),
                ("$unknown()", "unsupported system function"),
            ] {
                let errors = parse(&source.replace("$mfactor()", call)).unwrap_err();
                assert_eq!(errors.len(), 1, "{errors:?}");
                assert!(errors[0].message.contains(reason), "{errors:?}");
            }
        }
    }

    // Vertical bars mark the exact source range that should be diagnosed.
    fn assert_contribution_error(marked: &str, reason: &str) {
        let (prefix, rest) = marked.split_once('|').unwrap();
        let (token, suffix) = rest.split_once('|').unwrap();
        let src = format!("{prefix}{token}{suffix}");
        let line = prefix.bytes().filter(|&b| b == b'\n').count() + 1;
        let col = prefix.rsplit('\n').next().unwrap().len() + 1;
        let expected = Span::new(line, col, prefix.len(), prefix.len() + token.len());
        for parse in [parse_vams, parse_typed_source] {
            let errors = parse(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{src}: {errors:?}");
            let d = &errors[0];
            assert_eq!(d.severity, Severity::Error);
            assert!(d.message.contains(reason), "{src}: {d}");
            assert_eq!(d.span, expected, "{src}: {d}");
        }
    }

    #[test]
    fn contribution_requires_a_branch_access_on_the_left() {
        for lhs in [
            "x",
            "42",
            "foo(p)",
            "V(p) + I(n)",
            "(x + 1)",
            "-V(n)",
            "(V(p))",
        ] {
            let src = format!("module m; analog begin\n  |{lhs}| <+ V(p,n);\nend endmodule");
            assert_contribution_error(
                &src,
                "left-hand side of '<+' must be a V or I branch access",
            );
        }
        assert_contribution_error("module m; analog |<+| 1; endmodule", "left-hand side");
        assert_contribution_error(
            "module m; analog if (1) |x| <+ 1; else V(p) <+ 0; endmodule",
            "left-hand side",
        );
    }

    #[test]
    fn contribution_outside_analog_points_to_the_operator() {
        for src in [
            "V(p) |<+| 1;",
            "module m;\n  I(p,n) |<+| V(p); endmodule",
            "connectmodule c;\n  V(p) |<+| 1; endconnectmodule",
            "module m; for (genvar i=0; i<2; i++) begin : g\n  I(p) |<+| i; end endmodule",
            "nature N; V(p) |<+| 1; endnature",
            "discipline d; I(p) |<+| 1; enddiscipline",
            "connectrules r; V(p) |<+| 1; endconnectrules",
        ] {
            assert_contribution_error(src, "outside an analog block");
        }
    }

    #[test]
    fn nested_analog_points_to_the_inner_keyword() {
        for body in [
            "|analog| V(p) <+ 1;",
            "begin\n  |analog| begin I(p) <+ 1; end\nend",
            "if (1) |analog| I(p) <+ 1; else I(p) <+ 0;",
        ] {
            let src = format!("module m; analog {body} endmodule");
            assert_contribution_error(&src, "nested analog");
        }
    }

    #[test]
    fn contribution_requires_a_semicolon_before_the_next_token() {
        for src in [
            "module m; analog V(p) <+ 1\n|endmodule|",
            "module m; analog begin I(p) <+ 1\n|end| endmodule",
            "module m; analog begin I(p) <+ 1\n  |V|(p) <+ 2; end endmodule",
            "module m; analog if (1) V(p) <+ 1 |else| I(p) <+ 2; endmodule",
        ] {
            assert_contribution_error(src, "expected ';' after analog contribution");
        }
    }

    #[test]
    fn malformed_branch_contributions_report_one_located_error() {
        for (statement, reason) in [
            ("I(|)| <+ 0;", "positive branch terminal"),
            ("V(p,|)| <+ 1;", "negative branch terminal"),
            ("I(p,n|,|q) <+ 2;", "one or two branch terminals"),
            ("V(|3|) <+ 4;", "positive branch terminal"),
            ("I(p) <+ V(p,|)|;", "negative branch terminal"),
            ("V(p) |=| 3;", "expected '<+'"),
            ("I(p) <+ 1 ? 2 |;|", "expected ':'"),
            ("I(p) <+ |;|", "right-hand side"),
            ("I(p) <+ V(p) |<+| 2;", "chained"),
        ] {
            assert_contribution_error(
                &format!("module m; analog begin\n  {statement} I(p) <+ 0; end endmodule"),
                reason,
            );
        }
    }

    #[test]
    fn potential_and_flow_contributions_preserve_branch_accesses() {
        let src = "module m(inout electrical p, n);
            analog begin
                V(p,n) <+ 1;
                begin I(n) <+ V(p,n); end
            end
        endmodule";
        let ir = crate::compile_typed_vams(src, &Default::default()).unwrap();
        let [v, i] = ir.contributions() else {
            panic!("expected both contributions")
        };
        assert_eq!(v.kind, AccessKind::Voltage);
        assert_eq!(i.kind, AccessKind::Current);
        assert_eq!((v.positive, v.negative), (Some(0), Some(1)));
        assert_eq!((i.positive, i.negative), (Some(1), None));
    }

    #[test]
    fn analog_events_accept_each_supported_argument_count() {
        for call in [
            "cross(V(p))",
            "cross(V(p), -1)",
            "cross(V(p), 0, 0)",
            "cross(V(p), +1, 2p, 0.5)",
            "above(V(p))",
            "above(V(p), 0)",
            "above(V(p), 1p, 0 && 1/0)",
        ] {
            let src = format!("module m(input electrical p); analog @({call}) ; endmodule");
            crate::compile_vams(&src, &Default::default()).unwrap();
        }

        // Timers are valid in the frontend but unsupported by analog IR.
        for (call, expected) in [("timer(0)", None), ("timer(0, 1n)", Some(1e-9))] {
            let src = format!("module m; analog @({call}) ; endmodule");
            let file = parse_vams(&src).unwrap();
            assert!(
                crate::lint_source(&file, Default::default()).is_empty(),
                "{call}"
            );
            let TopItem::Module(module) = &file.items[0] else {
                panic!("expected a module");
            };
            let AnalogStmt::Event {
                event: AnalogEvent::Timer { start, period, .. },
                ..
            } = &module.analog_blocks[0].body
            else {
                panic!("expected a timer for {call}");
            };
            assert_eq!(eval_const_expr(start), Some(0.));
            assert_eq!(
                period.as_ref().map(|e| eval_const_expr(e).unwrap()),
                expected
            );
        }
    }

    #[test]
    fn analog_events_report_wrong_counts_and_missing_arguments_without_cascading() {
        for (call, token, reason) in [
            ("cross()", "cross", "one to four arguments, got 0"),
            ("cross(V(p), 1, 0, 0, pow(2,3))", "cross", "got 5"),
            ("above()", "above", "one to three arguments, got 0"),
            ("above(V(p), 0, 0, 0)", "above", "got 4"),
            ("timer()", "timer", "one or two arguments, got 0"),
            ("timer(0, 1n, 1p)", "timer", "got 3"),
            ("cross(V(p), , 1p)", ",", "missing argument 2"),
            ("above(V(p), 1p,)", ")", "missing argument 3"),
            ("timer(, 1n)", ",", "missing argument 1"),
        ] {
            let prefix = "module m(input electrical p);\n  analog @(";
            let src = format!("{prefix}{call}) ; endmodule");
            let errors = parse_vams(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{errors:?}");
            let d = &errors[0];
            assert_eq!(d.code, "VAMS-PAR013");
            assert!(d.message.contains(call.split('(').next().unwrap()), "{d}");
            assert!(d.message.contains(reason), "{d}");
            let offset = call.rfind(token).unwrap();
            let start = prefix.len() + offset;
            assert_eq!(
                d.span,
                Span::new(2, 12 + offset, start, start + token.len())
            );
        }
    }

    #[test]
    fn analog_event_values_point_to_the_invalid_constant_or_operation() {
        for (call, token, reason) in [
            ("cross(V(p), 2)", "2", "direction"),
            ("cross(V(p), -2)", "-", "direction"),
            ("cross(V(p), 0.5)", "0.5", "direction"),
            ("cross(V(p), 1, 0/0)", "/", "cross time_tol"),
            ("cross(V(p), 0, 0, sqrt(-1))", "sqrt", "cross expr_tol"),
            ("above(V(p), 1/0)", "/", "above time_tol"),
            ("above(V(p), 0, exp(1000))", "exp", "above expr_tol"),
            ("above(V(p), 0, -1p)", "-", "above expr_tol"),
            ("timer(0, 0)", "0", "timer period"),
            ("timer(0, -1n)", "-", "timer period"),
            ("timer(0, 1/2)", "/", "timer period"),
            ("timer(0, 1.0/0)", "/", "timer period"),
        ] {
            let src = format!("module m(input electrical p);\n  analog @({call}) ; endmodule");
            let errors = parse_vams(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{errors:?}");
            let d = &errors[0];
            assert_eq!(d.severity, Severity::Error);
            assert_eq!(d.code, "VAMS-ELAB007");
            assert!(d.message.contains(reason), "{d}");
            assert_eq!(d.span.start, src.rfind(token).unwrap(), "{d}");
            assert_eq!(&src[d.span.start..d.span.end], token);
        }
    }

    #[test]
    fn incomplete_disciplines_point_to_the_missing_value_without_cascading() {
        for (prefix, token, rest, code, reason) in [
            ("", ";", " enddiscipline", "VAMS-PAR002", "discipline name"),
            (
                " t; domain",
                ";",
                " enddiscipline",
                "VAMS-PAR007",
                "continuous",
            ),
            (" t; domain", "enddiscipline", "", "VAMS-PAR007", "discrete"),
            (
                " t; potential",
                "enddiscipline",
                "",
                "VAMS-PAR002",
                "potential nature",
            ),
            (" t; flow", "", "", "VAMS-PAR002", "flow nature"),
            (
                " t; potential Temperature;",
                "",
                "",
                "VAMS-PAR001",
                "enddiscipline",
            ),
            (
                " t;",
                "module",
                " m; endmodule",
                "VAMS-PAR001",
                "enddiscipline",
            ),
        ] {
            let header = format!("discipline{prefix}\n  ");
            let src = format!("{header}{token}{rest}");
            let errors = parse_vams(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{errors:?}");
            let error = &errors[0];
            assert_eq!(error.code, code, "{error}");
            assert!(error.message.contains(reason), "{error}");
            assert_eq!(
                error.span,
                Span::new(2, 3, header.len(), header.len() + token.len())
            );
        }
    }

    #[test]
    fn split_directions_cannot_be_overwritten_in_the_body() {
        let src = "\u{feff}module pad(dq_o,dq_oe,dq_i);\r\n output logic dq_o, /* enable */ dq_oe;\r\n input logic dq_i;\r\nendmodule";
        let ast = parse_vams(src).unwrap();
        let TopItem::Module(m) = &ast.items[0] else {
            panic!()
        };
        assert_eq!(m.span.start, 3);
        assert_eq!(
            m.ports.iter().map(|p| p.dir).collect::<Vec<_>>(),
            [
                Some(PortDir::Output),
                Some(PortDir::Output),
                Some(PortDir::Input)
            ]
        );
        for invalid in [
            src.replace("endmodule", "inout dq_oe; endmodule"),
            "connectmodule pad(output logic dq_oe); input dq_oe; endconnectmodule".into(),
        ] {
            let errors = parse_vams(&invalid).unwrap_err();
            assert!(errors[0]
                .message
                .contains("duplicate port direction for dq_oe"));
            assert!(parse_typed_source(&invalid).is_err());
        }
    }

    #[test]
    fn connectmodule_accepts_both_terminators_without_consuming_the_next_module() {
        for end in ["endmodule", "endconnectmodule"] {
            let src = format!(
                "connectmodule drive(input logic d, output electrical a);
                 analog V(a) <+ transition(d, 0, 10p, 10p);
                 {end}
                 module dut; endmodule"
            );
            let file = parse_vams(&src).unwrap();
            assert!(matches!(
                file.items.as_slice(),
                [TopItem::ConnectModule(cm), TopItem::Module(m)]
                    if cm.analog_blocks.len() == 1 && m.name == "dut"
            ));
        }
        assert!(parse_vams("connectmodule drive;").is_err());
        assert!(parse_vams("module dut; endconnectmodule").is_err());
    }

    #[test]
    fn parameter_port_lists_require_declarations() {
        for kind in ["module", "connectmodule"] {
            for header in ["#", "#(12)", "#(parameter real a=1,)"] {
                let src = format!("{kind} z {header}; end{kind}");
                let errors = parse_vams(&src).unwrap_err();
                assert_eq!(errors[0].code, "VAMS-PAR001", "{src}");
            }
        }
    }

    #[test]
    fn directives_require_preprocessing_except_timescale_and_builtin_disciplines() {
        let ast = parse_vams(
            "`include \"disciplines.vams\" // built in\n`timescale 1ns/1ps /* ok */\nmodule m; endmodule",
        ).unwrap();
        assert_eq!(ast.timescale.unwrap().precision_sec, 1e-12);
        assert_eq!(ast.items.len(), 1);
        for directive in [
            "`ifdef A",
            "`ifndef A",
            "`else",
            "`elsif B",
            "`endif",
            "`define A 1",
            "`include \"custom.vams\"",
            "`include \"disciplines.vams\" extra",
            "`unknown",
        ] {
            let src = format!("// header\n  {directive}\nmodule m; endmodule");
            let err = &parse_vams(&src).unwrap_err()[0];
            assert_eq!(err.code, "VAMS-PAR016");
            assert_eq!((err.span.line, err.span.col), (2, 3));
            assert!(err.message.contains(directive), "{err}");
        }
    }

    #[test]
    fn windows_include_diagnostics_preserve_paths_and_crlf_locations() {
        for path in [
            r"C:\Model Kit\部品.vams",
            r"\\server\share\custom.vams",
            r"\\?\C:\Model Kit\disciplines.vams",
            r"\\?\UNC\server\共有 モデル\constants.vams",
        ] {
            let directive = format!("`include \"{path}\"");
            let src = format!(
                "\u{feff}`include \"disciplines.vams\"\r\n  {directive} // external\r\nmodule m; endmodule\r\n"
            );
            for (typed, code) in [(false, "VAMS-PAR016"), (true, "VAMS-TYPE001")] {
                let err = &parse_source(&src, typed).unwrap_err()[0];
                assert_eq!(err.code, code);
                assert_eq!((err.span.line, err.span.col), (2, 3));
                assert_eq!(err.span.start, src.find(&directive).unwrap());
                assert!(err.message.ends_with(&directive), "{err}");
            }
        }
    }

    #[test]
    fn parameter_constraints_are_rejected_at_the_keyword_in_both_modes() {
        for template in [
            "module m #(parameter real level=1.5 BOUNDS)(input electrical a); endmodule",
            "module m; parameter real level=1.5 BOUNDS; endmodule",
            "module m; localparam integer level=1 BOUNDS; endmodule",
        ] {
            for bounds in ["from [0:1)", "from (0:1)", "exclude [1:2)", "exclude (0:2)"] {
                let src = template.replace("BOUNDS", bounds);
                let keyword = bounds.split_whitespace().next().unwrap();
                for (typed, code) in [(false, "VAMS-PAR016"), (true, "VAMS-TYPE001")] {
                    let err = &parse_source(&src, typed).unwrap_err()[0];
                    assert_eq!(err.code, code);
                    assert_eq!(&src[err.span.start..err.span.end], keyword);
                    assert!(err.message.contains("parameter range constraint"));
                }
            }
            for bounds in ["", "from (0:2]", "exclude 0", "from [1:2] exclude 0"] {
                let control = template.replace("BOUNDS", bounds);
                parse_vams(&control).unwrap();
                parse_typed_source(&control).unwrap();
            }
        }
    }

    #[test]
    fn conditional_threshold_modules_require_external_preprocessing() {
        let module = "module threshold(input electrical trig, output electrical flag);
            integer seen;
            analog begin
              @(cross(V(trig) - 0.5, +1)) seen = 1;
              V(flag) <+ transition(seen, 12p, 18p);
            end endmodule";
        let early = module.replace("0.5", "0.25");
        let src = format!("`ifdef EARLY_TRIP\n{early}\n`else\n{module}\n`endif");
        let err = &parse_vams(&src).unwrap_err()[0];
        assert_eq!(err.code, "VAMS-PAR016");
        assert_eq!((err.span.line, err.span.col), (1, 1));
        assert!(err.message.contains("EARLY_TRIP"));
        let ast = parse_vams(module).unwrap();
        let [TopItem::Module(detector)] = ast.items.as_slice() else {
            panic!("expected one preprocessed detector")
        };
        let AnalogStmt::Block { stmts, .. } = &detector.analog_blocks[0].body else {
            panic!("expected detector body")
        };
        let AnalogStmt::Event {
            event:
                AnalogEvent::Cross {
                    expr: Expr::Binary { rhs, .. },
                    ..
                },
            ..
        } = &stmts[0]
        else {
            panic!("expected voltage crossing")
        };
        assert_eq!(eval_const_expr(rhs), Some(0.5));
    }

    #[test]
    fn detector_bounds_fail_before_driver_or_emission_lowering() {
        let src = "module threshold(input electrical trig, output electrical flag);
  parameter real level=1.5 from [0:1];
  integer seen;
  analog begin
    @(cross(V(trig) - 0.5, +1)) seen = 1;
    V(flag) <+ transition(seen * level, 12p, 18p);
  end
endmodule";
        let driver = parse_vams(src).unwrap_err();
        let emission = crate::compile_vams(src, &Default::default()).unwrap_err();
        let typed = crate::compile_typed_vams(src, &Default::default()).unwrap_err();
        for (errors, code) in [
            (driver, "VAMS-PAR016"),
            (emission, "VAMS-PAR016"),
            (typed, "VAMS-TYPE001"),
        ] {
            let err = &errors[0];
            assert_eq!(err.code, code);
            assert_eq!((err.span.line, err.span.col), (2, 28));
            assert_eq!(&src[err.span.start..err.span.end], "from");
        }
    }

    #[test]
    fn comma_separated_ports_inherit_their_declaration_group() {
        let ast = parse_vams("module m(inout electrical z, spare, a, input logic [3:0] d, e, output q, r); endmodule").unwrap();
        let TopItem::Module(module) = &ast.items[0] else {
            panic!("expected module")
        };
        let ports: Vec<_> = module
            .ports
            .iter()
            .map(|p| (p.name.as_str(), p.dir, p.discipline.as_deref(), p.bit_range))
            .collect();
        use PortDir::*;
        let bus = Some(BitRange { msb: 3, lsb: 0 });
        assert_eq!(
            ports,
            [
                ("z", Some(Inout), Some("electrical"), None),
                ("spare", Some(Inout), Some("electrical"), None),
                ("a", Some(Inout), Some("electrical"), None),
                ("d", Some(Input), Some("logic"), bus),
                ("e", Some(Input), Some("logic"), bus),
                ("q", Some(Output), None, None),
                ("r", Some(Output), None, None),
            ]
        );
    }
}
