//! Recursive-descent parser for the Verilog-AMS subset.

use crate::ast::*;
use crate::lexer::{tokenize, Token, TokenKind};

/// Parses a Verilog-AMS source string into a [`SourceFile`] AST.
pub fn parse_vams(src: &str) -> Result<SourceFile, Vec<Diagnostic>> {
    parse_source(src, false)
}

pub(crate) fn parse_typed_source(src: &str) -> Result<SourceFile, Vec<Diagnostic>> {
    parse_source(src, true)
}

fn parse_source(src: &str, typed: bool) -> Result<SourceFile, Vec<Diagnostic>> {
    let tokens = tokenize(src)?;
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
            // The emission parser skips these constraints. A typed model cannot
            // claim to enforce them after the parser has discarded their bounds.
            TokenKind::From | TokenKind::Exclude if typed => {
                "unsupported parameter range constraint".into()
            }
            _ => continue,
        };
        let code = if typed { "VAMS-TYPE001" } else { "VAMS-PAR016" };
        return Err(vec![Diagnostic::error(code, token.span, message)]);
    }
    Parser::new(tokens).parse_file()
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
    errors: Vec<Diagnostic>,
}

impl Parser {
    fn new(tokens: Vec<Token>) -> Self {
        Self {
            tokens,
            pos: 0,
            errors: Vec::new(),
        }
    }

    fn peek(&self) -> &Token {
        self.tokens
            .get(self.pos)
            .unwrap_or_else(|| self.tokens.last().expect("lexer emits Eof"))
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
        let (name, _) = self.expect_ident("nature name")?;
        self.eat(&TokenKind::Semi);

        let mut decl = NatureDecl {
            name,
            units: None,
            access: None,
            idt_nature: None,
            ddt_nature: None,
            abstol: None,
            span: start,
        };

        while !matches!(self.peek_kind(), TokenKind::EndNature | TokenKind::Eof) {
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
                    if let Some((acc, _)) = self.expect_ident("access function") {
                        decl.access = Some(acc);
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
                        if let Some(v) = eval_const_expr(&expr) {
                            decl.abstol = Some(v);
                        } else {
                            self.errors.push(Diagnostic::error(
                                "VAMS-PAR006",
                                expr.span(),
                                "abstol must be a constant numeric expression",
                            ));
                        }
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                _ => {
                    // Skip unknown attribute statement up to ';'
                    self.bump();
                }
            }
        }
        self.expect(&TokenKind::EndNature, "'endnature'");
        Some(decl)
    }

    fn parse_discipline(&mut self) -> Option<DisciplineDecl> {
        let start = self.bump().span;
        let (name, _) = self.expect_ident("discipline name")?;
        self.eat(&TokenKind::Semi);

        let mut decl = DisciplineDecl {
            name,
            potential: None,
            flow: None,
            domain: None,
            domain_raw: None,
            span: start,
        };

        while !matches!(self.peek_kind(), TokenKind::EndDiscipline | TokenKind::Eof) {
            match self.peek_kind().clone() {
                TokenKind::Potential => {
                    self.bump();
                    if let Some((n, _)) = self.expect_ident("potential nature") {
                        decl.potential = Some(n);
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Flow => {
                    self.bump();
                    if let Some((n, _)) = self.expect_ident("flow nature") {
                        decl.flow = Some(n);
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                TokenKind::Domain => {
                    self.bump();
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
                            let tok = self.bump();
                            self.errors.push(Diagnostic::error(
                                "VAMS-PAR007",
                                tok.span,
                                "expected 'continuous' or 'discrete' after 'domain'",
                            ));
                        }
                    }
                    self.expect(&TokenKind::Semi, "';'");
                }
                _ => {
                    self.bump();
                }
            }
        }
        self.expect(&TokenKind::EndDiscipline, "'enddiscipline'");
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
                    let (from_discipline, _) = self.expect_ident("from discipline")?;
                    self.expect(&TokenKind::Comma, "','");
                    let (to_discipline, _) = self.expect_ident("to discipline")?;
                    self.expect(&TokenKind::RParen, "')'");
                    self.expect(&TokenKind::Semi, "';'");
                    rules.push(ConnectRule::Connect {
                        module_name,
                        mode,
                        params,
                        from_discipline,
                        to_discipline,
                        span: rspan,
                    });
                }
                TokenKind::Resolve => {
                    let rspan = self.bump().span;
                    let (discipline, _) = self.expect_ident("resolve discipline")?;
                    self.expect(&TokenKind::Semi, "';'");
                    rules.push(ConnectRule::Resolve {
                        discipline,
                        span: rspan,
                    });
                }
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
        let start = self.bump().span;
        let (name, _) = self.expect_ident("connectmodule name")?;
        let mut ports = if self.eat(&TokenKind::LParen) {
            self.parse_port_list()
        } else {
            Vec::new()
        };
        self.expect(&TokenKind::Semi, "';'");

        let mut params = Vec::new();
        let mut nets = Vec::new();
        let mut analog_blocks = Vec::new();

        while !matches!(
            self.peek_kind(),
            TokenKind::EndConnectModule | TokenKind::Eof
        ) {
            match self.peek_kind().clone() {
                TokenKind::Parameter | TokenKind::Localparam => {
                    if let Some(p) = self.parse_param_decl() {
                        params.push(p);
                    }
                }
                TokenKind::Input | TokenKind::Output | TokenKind::Inout => {
                    self.parse_body_port_decl(&mut ports);
                }
                TokenKind::Analog => {
                    if let Some(ab) = self.parse_analog_block() {
                        analog_blocks.push(ab);
                    }
                }
                TokenKind::Ident(_) | TokenKind::Real | TokenKind::Integer => {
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
        self.expect(&TokenKind::EndConnectModule, "'endconnectmodule'");
        Some(ConnectModuleDecl {
            name,
            ports,
            params,
            nets,
            analog_blocks,
            span: start,
        })
    }

    fn parse_module(&mut self) -> Option<ModuleDecl> {
        let start = self.bump().span;
        let (name, _) = self.expect_ident("module name")?;
        let mut params = Vec::new();
        if self.eat(&TokenKind::Hash) && self.eat(&TokenKind::LParen) {
            while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
                if matches!(
                    self.peek_kind(),
                    TokenKind::Parameter | TokenKind::Localparam
                ) {
                    if let Some(p) = self.parse_param_decl_in_header() {
                        params.push(p);
                    }
                } else {
                    self.bump();
                }
                if !self.eat(&TokenKind::Comma) {
                    break;
                }
            }
            self.expect(&TokenKind::RParen, "')'");
        }
        let mut ports = if self.eat(&TokenKind::LParen) {
            self.parse_port_list()
        } else {
            Vec::new()
        };
        self.expect(&TokenKind::Semi, "';'");

        let mut nets = Vec::new();
        let mut instances = Vec::new();
        let mut analog_blocks = Vec::new();

        while !matches!(self.peek_kind(), TokenKind::EndModule | TokenKind::Eof) {
            match self.peek_kind().clone() {
                TokenKind::Parameter | TokenKind::Localparam => {
                    if let Some(p) = self.parse_param_decl() {
                        params.push(p);
                    }
                }
                TokenKind::Input | TokenKind::Output | TokenKind::Inout => {
                    self.parse_body_port_decl(&mut ports);
                }
                TokenKind::Analog => {
                    if let Some(ab) = self.parse_analog_block() {
                        analog_blocks.push(ab);
                    }
                }
                TokenKind::Ident(_) => {
                    if self.looks_like_instance() {
                        if let Some(inst) = self.parse_instance() {
                            instances.push(inst);
                        }
                    } else if let Some(nd) = self.parse_net_decl_and_update_ports(&mut ports) {
                        nets.push(nd);
                    }
                }
                TokenKind::Real | TokenKind::Integer => {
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
        self.expect(&TokenKind::EndModule, "'endmodule'");
        Some(ModuleDecl {
            name,
            ports,
            params,
            nets,
            instances,
            analog_blocks,
            span: start,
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
            if self.eat(&TokenKind::Dot) {
                let (port, pspan) = self.expect_ident("port name")?;
                self.expect(&TokenKind::LParen, "'('");
                let (net, _) = self.terminal("net name")?;
                self.expect(&TokenKind::RParen, "')'");
                connections.push(PortConnection::Named {
                    port,
                    net,
                    span: pspan,
                });
            } else {
                let (net, nspan) = self.terminal("net name")?;
                connections.push(PortConnection::Positional { net, span: nspan });
            }
            if !self.eat(&TokenKind::Comma) {
                break;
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

    fn parse_port_list(&mut self) -> Vec<PortDecl> {
        let mut ports = Vec::new();
        let mut names = std::collections::BTreeSet::new();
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
            let new_discipline = match self.peek_kind() {
                TokenKind::Ident(name)
                    if self.peek_n(1).is_some_and(|t| {
                        matches!(t.kind, TokenKind::Ident(_) | TokenKind::LBracket)
                    }) =>
                {
                    Some(name.clone())
                }
                TokenKind::Real => Some("wreal".into()),
                _ => None,
            };
            if new_discipline.is_some() {
                self.bump();
            }
            if new_dir.is_some() || new_discipline.is_some() {
                discipline = new_discipline;
                bit_range = if *self.peek_kind() == TokenKind::LBracket {
                    self.parse_bit_range()
                } else {
                    None
                };
            }

            if let Some((name, nspan)) = self.expect_ident("port name") {
                if !names.insert(name.clone()) {
                    self.errors.push(Diagnostic::error(
                        "VAMS-PAR002",
                        nspan,
                        format!("duplicate port declaration {name}"),
                    ));
                }
                ports.push(PortDecl {
                    name,
                    dir,
                    discipline: discipline.clone(),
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

    fn parse_body_port_decl(&mut self, ports: &mut Vec<PortDecl>) {
        let start = self.peek().span;
        let dir = match self.bump().kind {
            TokenKind::Input => PortDir::Input,
            TokenKind::Output => PortDir::Output,
            _ => PortDir::Inout,
        };
        let mut discipline = None;
        if let TokenKind::Ident(s) = self.peek_kind().clone() {
            if self
                .peek_n(1)
                .is_some_and(|t| matches!(t.kind, TokenKind::Ident(_) | TokenKind::LBracket))
            {
                self.bump();
                discipline = Some(s);
            }
        }
        let bit_range = if *self.peek_kind() == TokenKind::LBracket {
            self.parse_bit_range()
        } else {
            None
        };
        while let Some((name, _)) = self.expect_ident("port name") {
            if let Some(p) = ports.iter_mut().find(|p| p.name == name) {
                p.dir = Some(dir);
                if discipline.is_some() {
                    p.discipline = discipline.clone();
                }
                if bit_range.is_some() {
                    p.bit_range = bit_range;
                }
            } else {
                ports.push(PortDecl {
                    name,
                    dir: Some(dir),
                    discipline: discipline.clone(),
                    bit_range,
                    span: start,
                });
            }
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::Semi, "';'");
    }

    fn parse_net_decl_and_update_ports(&mut self, ports: &mut [PortDecl]) -> Option<NetDecl> {
        let start = self.peek().span;
        let discipline = match self.bump().kind {
            TokenKind::Ident(s) => s,
            TokenKind::Real => "real".into(),
            TokenKind::Integer => "integer".into(),
            _ => return None,
        };
        let bit_range = if *self.peek_kind() == TokenKind::LBracket {
            self.parse_bit_range()
        } else {
            None
        };
        let mut names = Vec::new();
        while let Some((name, _)) = self.expect_ident("net name") {
            if let Some(p) = ports.iter_mut().find(|p| p.name == name) {
                if p.discipline.is_none() {
                    p.discipline = Some(discipline.clone());
                }
                if p.bit_range.is_none() && bit_range.is_some() {
                    p.bit_range = bit_range;
                }
            }
            names.push(name);
            if !self.eat(&TokenKind::Comma) {
                break;
            }
        }
        self.expect(&TokenKind::Semi, "';'");
        Some(NetDecl {
            discipline,
            bit_range,
            names,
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
        if let TokenKind::Number(n) = *self.peek_kind() {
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

    fn parse_param_decl(&mut self) -> Option<ParamDecl> {
        let p = self.parse_param_decl_in_header()?;
        self.expect(&TokenKind::Semi, "';'");
        Some(p)
    }

    fn parse_param_decl_in_header(&mut self) -> Option<ParamDecl> {
        let local = *self.peek_kind() == TokenKind::Localparam;
        let start = self.bump().span;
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
        let (name, _) = self.expect_ident("parameter name")?;
        self.expect(&TokenKind::Eq, "'='")?;
        let default = self.parse_expr()?;
        // Optional `from [a:b]` or `exclude ...` range constraint
        while matches!(self.peek_kind(), TokenKind::From | TokenKind::Exclude) {
            self.bump();
            self.skip_range_constraint();
        }
        Some(ParamDecl {
            local,
            name,
            ty,
            default,
            span: start,
        })
    }

    fn skip_range_constraint(&mut self) {
        if matches!(self.peek_kind(), TokenKind::LBracket | TokenKind::LParen) {
            self.bump();
            let mut depth = 1usize;
            while depth > 0 && *self.peek_kind() != TokenKind::Eof {
                match self.bump().kind {
                    TokenKind::LBracket | TokenKind::LParen => depth += 1,
                    TokenKind::RBracket | TokenKind::RParen => depth -= 1,
                    _ => {}
                }
            }
        } else {
            let _ = self.parse_expr();
        }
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
            TokenKind::If => {
                let span = self.bump().span;
                self.expect(&TokenKind::LParen, "'('")?;
                let cond = self.parse_expr()?;
                self.expect(&TokenKind::RParen, "')'")?;
                let then_branch = Box::new(self.parse_analog_stmt()?);
                let else_branch = if self.eat(&TokenKind::Else) {
                    Some(Box::new(self.parse_analog_stmt()?))
                } else {
                    None
                };
                Some(AnalogStmt::If {
                    cond,
                    then_branch,
                    else_branch,
                    span,
                })
            }
            TokenKind::At => {
                let span = self.bump().span;
                self.expect(&TokenKind::LParen, "'('")?;
                let event = self.parse_analog_event()?;
                self.expect(&TokenKind::RParen, "')'")?;
                let body = Box::new(self.parse_analog_stmt()?);
                Some(AnalogStmt::Event { event, body, span })
            }
            TokenKind::Semi => {
                let span = self.bump().span;
                Some(AnalogStmt::Empty(span))
            }
            TokenKind::Ident(name)
                if (name == "V" || name == "I")
                    && self.peek_n(1).is_some_and(|t| t.kind == TokenKind::LParen) =>
            {
                let lhs = self.parse_branch_access()?;
                let span = lhs.span;
                self.expect(&TokenKind::Contribute, "'<+'")?;
                let rhs = self.parse_expr()?;
                self.expect(&TokenKind::Semi, "';'");
                Some(AnalogStmt::Contribute { lhs, rhs, span })
            }
            TokenKind::Ident(_) => {
                let (lhs, span) = self.expect_ident("variable")?;
                self.expect(&TokenKind::Eq, "'='")?;
                let rhs = self.parse_expr()?;
                self.expect(&TokenKind::Semi, "';'");
                Some(AnalogStmt::Assign { lhs, rhs, span })
            }
            _ => {
                let tok = self.bump();
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR012",
                    tok.span,
                    format!("unexpected token {:?} in analog statement", tok.kind),
                ));
                None
            }
        }
    }

    fn parse_analog_event(&mut self) -> Option<AnalogEvent> {
        let (name, span) = self.expect_ident("analog event")?;
        match name.as_str() {
            "cross" => {
                self.expect(&TokenKind::LParen, "'('")?;
                let expr = self.parse_expr()?;
                let dir = if self.eat(&TokenKind::Comma) {
                    Some(Box::new(self.parse_expr()?))
                } else {
                    None
                };
                let time_tol = if self.eat(&TokenKind::Comma) {
                    self.parse_expr()
                } else {
                    None
                };
                let expr_tol = if self.eat(&TokenKind::Comma) {
                    self.parse_expr()
                } else {
                    None
                };
                self.expect(&TokenKind::RParen, "')'")?;
                Some(AnalogEvent::Cross {
                    expr,
                    dir,
                    time_tol,
                    expr_tol,
                    span,
                })
            }
            "above" => {
                self.expect(&TokenKind::LParen, "'('")?;
                let expr = self.parse_expr()?;
                let time_tol = if self.eat(&TokenKind::Comma) {
                    self.parse_expr()
                } else {
                    None
                };
                let expr_tol = if self.eat(&TokenKind::Comma) {
                    self.parse_expr()
                } else {
                    None
                };
                self.expect(&TokenKind::RParen, "')'")?;
                Some(AnalogEvent::Above {
                    expr,
                    time_tol,
                    expr_tol,
                    span,
                })
            }
            "timer" => {
                self.expect(&TokenKind::LParen, "'('")?;
                let start = self.parse_expr()?;
                let period = if self.eat(&TokenKind::Comma) {
                    self.parse_expr()
                } else {
                    None
                };
                self.expect(&TokenKind::RParen, "')'")?;
                Some(AnalogEvent::Timer {
                    start,
                    period,
                    span,
                })
            }
            "initial_step" => {
                if self.eat(&TokenKind::LParen) {
                    while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
                        self.bump();
                    }
                    self.expect(&TokenKind::RParen, "')'");
                }
                Some(AnalogEvent::InitialStep(span))
            }
            "final_step" => {
                if self.eat(&TokenKind::LParen) {
                    while !matches!(self.peek_kind(), TokenKind::RParen | TokenKind::Eof) {
                        self.bump();
                    }
                    self.expect(&TokenKind::RParen, "')'");
                }
                Some(AnalogEvent::FinalStep(span))
            }
            other => {
                self.errors.push(Diagnostic::error(
                    "VAMS-PAR013",
                    span,
                    format!("unknown analog event '{other}'"),
                ));
                None
            }
        }
    }

    fn terminal(&mut self, label: &str) -> Option<(String, Span)> {
        if *self.peek_kind() == TokenKind::Number(0.) {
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
        self.expect(&TokenKind::LParen, "'('")?;
        let (p, _) = self.terminal("positive node")?;
        let n = if self.eat(&TokenKind::Comma) {
            Some(self.terminal("negative node")?.0)
        } else {
            None
        };
        self.expect(&TokenKind::RParen, "')'")?;
        Some(BranchAccess { kind, p, n, span })
    }

    // Expression parser (precedence climbing)
    fn parse_expr(&mut self) -> Option<Expr> {
        self.parse_ternary()
    }

    fn parse_ternary(&mut self) -> Option<Expr> {
        let cond = self.parse_or()?;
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

    fn parse_or(&mut self) -> Option<Expr> {
        let mut lhs = self.parse_and()?;
        while *self.peek_kind() == TokenKind::OrOr {
            let span = self.bump().span;
            let rhs = self.parse_and()?;
            lhs = Expr::Binary {
                op: BinaryOp::Or,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        Some(lhs)
    }

    fn parse_and(&mut self) -> Option<Expr> {
        let mut lhs = self.parse_equality()?;
        while *self.peek_kind() == TokenKind::AndAnd {
            let span = self.bump().span;
            let rhs = self.parse_equality()?;
            lhs = Expr::Binary {
                op: BinaryOp::And,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        Some(lhs)
    }

    fn parse_equality(&mut self) -> Option<Expr> {
        let mut lhs = self.parse_comparison()?;
        loop {
            let op = match self.peek_kind() {
                TokenKind::EqEq => BinaryOp::Eq,
                TokenKind::NotEq => BinaryOp::Ne,
                _ => break,
            };
            let span = self.bump().span;
            let rhs = self.parse_comparison()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        Some(lhs)
    }

    fn parse_comparison(&mut self) -> Option<Expr> {
        let mut lhs = self.parse_add()?;
        loop {
            let op = match self.peek_kind() {
                TokenKind::Lt => BinaryOp::Lt,
                TokenKind::Le => BinaryOp::Le,
                TokenKind::Gt => BinaryOp::Gt,
                TokenKind::Ge => BinaryOp::Ge,
                _ => break,
            };
            let span = self.bump().span;
            let rhs = self.parse_add()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        Some(lhs)
    }

    fn parse_add(&mut self) -> Option<Expr> {
        let mut lhs = self.parse_mul()?;
        loop {
            let op = match self.peek_kind() {
                TokenKind::Plus => BinaryOp::Add,
                TokenKind::Minus => BinaryOp::Sub,
                _ => break,
            };
            let span = self.bump().span;
            let rhs = self.parse_mul()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        Some(lhs)
    }

    fn parse_mul(&mut self) -> Option<Expr> {
        let mut lhs = self.parse_pow()?;
        loop {
            let op = match self.peek_kind() {
                TokenKind::Star => BinaryOp::Mul,
                TokenKind::Slash => BinaryOp::Div,
                _ => break,
            };
            let span = self.bump().span;
            let rhs = self.parse_pow()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            };
        }
        Some(lhs)
    }

    fn parse_pow(&mut self) -> Option<Expr> {
        let lhs = self.parse_unary()?;
        if *self.peek_kind() == TokenKind::Pow {
            let span = self.bump().span;
            let rhs = self.parse_pow()?;
            Some(Expr::Binary {
                op: BinaryOp::Pow,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
                span,
            })
        } else {
            Some(lhs)
        }
    }

    fn parse_unary(&mut self) -> Option<Expr> {
        let op = match self.peek_kind() {
            TokenKind::Minus => Some(UnaryOp::Neg),
            TokenKind::Plus => Some(UnaryOp::Pos),
            TokenKind::Bang => Some(UnaryOp::Not),
            _ => None,
        };
        if let Some(op) = op {
            let span = self.bump().span;
            let expr = self.parse_unary()?;
            return Some(Expr::Unary {
                op,
                expr: Box::new(expr),
                span,
            });
        }
        self.parse_primary()
    }

    fn parse_call_arg(&mut self, name: &str, index: usize) -> Option<Expr> {
        if matches!(index, 1 | 2) && crate::typed::is_laplace(name) {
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

    fn parse_primary(&mut self) -> Option<Expr> {
        match self.peek_kind().clone() {
            TokenKind::Number(n) => {
                let span = self.bump().span;
                Some(Expr::Number(n, span))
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
                let span = self.bump().span;
                if self.eat(&TokenKind::LParen) {
                    let mut args = Vec::new();
                    if *self.peek_kind() != TokenKind::RParen {
                        loop {
                            args.push(self.parse_call_arg(&name, args.len())?);
                            if !self.eat(&TokenKind::Comma) {
                                break;
                            }
                        }
                    }
                    self.expect(&TokenKind::RParen, "')'")?;
                    Some(Expr::Call { name, args, span })
                } else {
                    Some(Expr::Ident(name, span))
                }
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

/// Evaluates a constant numeric expression if possible.
pub fn eval_const_expr(expr: &Expr) -> Option<f64> {
    crate::ir::eval_with_params(expr, &Default::default())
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
