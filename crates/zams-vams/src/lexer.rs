//! Lexer for the Verilog-AMS subset (disciplines, connectrules, connectmodules, modules, analog).

use crate::ast::{Diagnostic, NumericKind, Span};

/// Token kind produced by [`Lexer`].
#[derive(Clone, Debug, PartialEq)]
pub enum TokenKind {
    // Keywords
    Nature,
    EndNature,
    Discipline,
    EndDiscipline,
    Potential,
    Flow,
    Domain,
    Continuous,
    Discrete,
    Units,
    Access,
    IdtNature,
    DdtNature,
    Abstol,
    ConnectRules,
    EndConnectRules,
    Connect,
    Resolve,
    Merged,
    Split,
    ConnectModule,
    EndConnectModule,
    Module,
    EndModule,
    Generate,
    EndGenerate,
    Genvar,
    For,
    Input,
    Output,
    Inout,
    Parameter,
    Localparam,
    Ground,
    Branch,
    Real,
    Integer,
    Analog,
    Begin,
    End,
    If,
    Else,
    Case,
    EndCase,
    Default,
    From,
    Exclude,

    // Literals & identifiers
    Ident(String),
    Number(f64, NumericKind),
    StringLit(String),

    // Directives (e.g., `timescale 1ns/1ps)
    Directive {
        name: String,
        rest: String,
    },

    // Operators & punctuation
    Contribute, // <+
    Le,         // <=
    Ge,         // >=
    EqEq,       // ==
    NotEq,      // !=
    AndAnd,     // &&
    OrOr,       // ||
    Shl,        // <<
    Shr,        // >>
    Ashl,       // <<<
    Ashr,       // >>>
    BitAnd,     // &
    BitOr,      // |
    BitXor,     // ^
    BitXnor,    // ^~ or ~^
    BitNot,     // ~
    Percent,    // %
    Pow,        // **
    Lt,         // <
    Gt,         // >
    Eq,         // =
    Plus,       // +
    Minus,      // -
    Star,       // *
    Slash,      // /
    Bang,       // !
    Question,   // ?
    Colon,      // :
    Semi,       // ;
    Comma,      // ,
    Dot,        // .
    At,         // @
    Hash,       // #
    LParen,     // (
    RParen,     // )
    LBracket,   // [
    RBracket,   // ]
    LBrace,     // {
    RBrace,     // }

    /// Array literal opener `'{`.
    ApostropheLBrace,
    Eof,
}

/// Token with its source [`Span`].
#[derive(Clone, Debug, PartialEq)]
pub struct Token {
    pub kind: TokenKind,
    pub span: Span,
}

/// Tokenizes a Verilog-AMS source string into a `Vec<Token>`.
pub fn tokenize(src: &str) -> Result<Vec<Token>, Vec<Diagnostic>> {
    let mut lexer = Lexer::new(src);
    lexer.run()
}

struct Lexer<'a> {
    src: &'a str,
    bytes: &'a [u8],
    pos: usize,
    line: usize,
    col: usize,
    errors: Vec<Diagnostic>,
}

impl<'a> Lexer<'a> {
    fn new(src: &'a str) -> Self {
        Self {
            src,
            bytes: src.as_bytes(),
            // Skip a UTF-8 signature but retain byte offsets into the source.
            pos: if src.starts_with('\u{feff}') { 3 } else { 0 },
            line: 1,
            col: 1,
            errors: Vec::new(),
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn peek2(&self) -> Option<u8> {
        self.bytes.get(self.pos + 1).copied()
    }

    fn bump(&mut self) -> Option<u8> {
        let b = self.bytes.get(self.pos).copied()?;
        self.pos += 1;
        if b == b'\n' {
            self.line += 1;
            self.col = 1;
        } else {
            self.col += 1;
        }
        Some(b)
    }

    fn skip_ws_and_comments(&mut self) {
        loop {
            while let Some(b) = self.peek() {
                if b.is_ascii_whitespace() {
                    self.bump();
                } else {
                    break;
                }
            }
            if self.peek() == Some(b'/') && self.peek2() == Some(b'/') {
                while let Some(b) = self.bump() {
                    if b == b'\n' {
                        break;
                    }
                }
                continue;
            }
            if self.peek() == Some(b'/') && self.peek2() == Some(b'*') {
                self.skip_block_comment();
                continue;
            }
            break;
        }
    }

    fn skip_block_comment(&mut self) {
        let start_line = self.line;
        let start_col = self.col;
        let start_pos = self.pos;
        self.bump();
        self.bump();
        let mut closed = false;
        while let Some(b) = self.bump() {
            if b == b'*' && self.peek() == Some(b'/') {
                self.bump();
                closed = true;
                break;
            }
        }
        if !closed {
            self.errors.push(Diagnostic::error(
                "VAMS-LEX001",
                Span::new(start_line, start_col, start_pos, self.pos),
                "unterminated block comment",
            ));
        }
    }

    fn directive_args(&mut self) -> String {
        let mut rest = String::new();
        let mut start = self.pos;
        let line = self.line;
        let mut quoted = false;
        while let Some(c) = self.peek() {
            match (quoted, c, self.peek2()) {
                (_, b'\n', _) | (false, b'/', Some(b'/')) => break,
                (false, b'/', Some(b'*')) => {
                    rest.push_str(&self.src[start..self.pos]);
                    rest.push(' ');
                    self.skip_block_comment();
                    start = self.pos;
                    if self.line != line {
                        break;
                    }
                    continue;
                }
                (true, b'\\', Some(next)) if next != b'\n' => {
                    self.bump();
                }
                (_, b'"', _) => quoted = !quoted,
                _ => {}
            }
            self.bump();
        }
        rest.push_str(&self.src[start..self.pos]);
        rest.trim().to_owned()
    }

    fn run(&mut self) -> Result<Vec<Token>, Vec<Diagnostic>> {
        let mut tokens = Vec::new();
        loop {
            self.skip_ws_and_comments();
            let start_line = self.line;
            let start_col = self.col;
            let start_pos = self.pos;
            let Some(b) = self.peek() else {
                tokens.push(Token {
                    kind: TokenKind::Eof,
                    span: Span::new(start_line, start_col, start_pos, start_pos),
                });
                break;
            };

            match b {
                b'`' => {
                    self.bump();
                    let name_start = self.pos;
                    while let Some(c) = self.peek() {
                        if c.is_ascii_alphanumeric() || c == b'_' {
                            self.bump();
                        } else {
                            break;
                        }
                    }
                    let name = self.src[name_start..self.pos].to_string();
                    let rest = self.directive_args();
                    tokens.push(Token {
                        kind: TokenKind::Directive { name, rest },
                        span: Span::new(start_line, start_col, start_pos, self.pos),
                    });
                }
                b'"' => {
                    self.bump();
                    let mut val = String::new();
                    let mut closed = false;
                    while let Some(c) = self.bump() {
                        if c == b'"' {
                            closed = true;
                            break;
                        }
                        if c == b'\\' {
                            if let Some(esc) = self.bump() {
                                match esc {
                                    b'n' => val.push('\n'),
                                    b't' => val.push('\t'),
                                    b'r' => val.push('\r'),
                                    b'"' => val.push('"'),
                                    b'\\' => val.push('\\'),
                                    other => val.push(other as char),
                                }
                            }
                        } else {
                            val.push(c as char);
                        }
                    }
                    if !closed {
                        self.errors.push(Diagnostic::error(
                            "VAMS-LEX002",
                            Span::new(start_line, start_col, start_pos, self.pos),
                            "unterminated string literal",
                        ));
                    } else {
                        tokens.push(Token {
                            kind: TokenKind::StringLit(val),
                            span: Span::new(start_line, start_col, start_pos, self.pos),
                        });
                    }
                }
                b'0'..=b'9' => {
                    let tok = self.lex_number(start_line, start_col, start_pos);
                    if let Some(t) = tok {
                        tokens.push(t);
                    }
                }
                b'a'..=b'z' | b'A'..=b'Z' | b'_' | b'$' => {
                    while let Some(c) = self.peek() {
                        if c.is_ascii_alphanumeric() || c == b'_' || c == b'$' {
                            self.bump();
                        } else {
                            break;
                        }
                    }
                    let text = &self.src[start_pos..self.pos];
                    let kind = match text {
                        "nature" => TokenKind::Nature,
                        "endnature" => TokenKind::EndNature,
                        "discipline" => TokenKind::Discipline,
                        "enddiscipline" => TokenKind::EndDiscipline,
                        "potential" => TokenKind::Potential,
                        "flow" => TokenKind::Flow,
                        "domain" => TokenKind::Domain,
                        "continuous" => TokenKind::Continuous,
                        "discrete" => TokenKind::Discrete,
                        "units" => TokenKind::Units,
                        "access" => TokenKind::Access,
                        "idt_nature" => TokenKind::IdtNature,
                        "ddt_nature" => TokenKind::DdtNature,
                        "abstol" => TokenKind::Abstol,
                        "connectrules" => TokenKind::ConnectRules,
                        "endconnectrules" => TokenKind::EndConnectRules,
                        "connect" => TokenKind::Connect,
                        "resolve" => TokenKind::Resolve,
                        "merged" => TokenKind::Merged,
                        "split" => TokenKind::Split,
                        "connectmodule" => TokenKind::ConnectModule,
                        "endconnectmodule" => TokenKind::EndConnectModule,
                        "module" => TokenKind::Module,
                        "endmodule" => TokenKind::EndModule,
                        "generate" => TokenKind::Generate,
                        "endgenerate" => TokenKind::EndGenerate,
                        "genvar" => TokenKind::Genvar,
                        "for" => TokenKind::For,
                        "input" => TokenKind::Input,
                        "output" => TokenKind::Output,
                        "inout" => TokenKind::Inout,
                        "parameter" => TokenKind::Parameter,
                        "localparam" => TokenKind::Localparam,
                        "ground" => TokenKind::Ground,
                        "branch" => TokenKind::Branch,
                        "real" => TokenKind::Real,
                        "integer" => TokenKind::Integer,
                        "analog" => TokenKind::Analog,
                        "begin" => TokenKind::Begin,
                        "end" => TokenKind::End,
                        "if" => TokenKind::If,
                        "else" => TokenKind::Else,
                        "case" => TokenKind::Case,
                        "endcase" => TokenKind::EndCase,
                        "default" => TokenKind::Default,
                        "from" => TokenKind::From,
                        "exclude" => TokenKind::Exclude,
                        _ => TokenKind::Ident(text.to_string()),
                    };
                    tokens.push(Token {
                        kind,
                        span: Span::new(start_line, start_col, start_pos, self.pos),
                    });
                }
                _ => {
                    let kind = self.lex_punct(start_line, start_col, start_pos);
                    if let Some(k) = kind {
                        tokens.push(Token {
                            kind: k,
                            span: Span::new(start_line, start_col, start_pos, self.pos),
                        });
                    }
                }
            }
        }

        if self.errors.is_empty() {
            Ok(tokens)
        } else {
            Err(std::mem::take(&mut self.errors))
        }
    }

    fn lex_number(
        &mut self,
        start_line: usize,
        start_col: usize,
        start_pos: usize,
    ) -> Option<Token> {
        while let Some(c) = self.peek() {
            if c.is_ascii_digit() || c == b'_' {
                self.bump();
            } else {
                break;
            }
        }
        let integer_end = self.pos;
        if self.peek() == Some(b'.') && self.peek2().is_some_and(|c| c.is_ascii_digit()) {
            self.bump();
            while let Some(c) = self.peek() {
                if c.is_ascii_digit() || c == b'_' {
                    self.bump();
                } else {
                    break;
                }
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            self.bump();
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.bump();
            }
            while let Some(c) = self.peek() {
                if c.is_ascii_digit() || c == b'_' {
                    self.bump();
                } else {
                    break;
                }
            }
        }

        let num_end = self.pos;
        let scale = match self.peek() {
            Some(b'T') => Some(1e12),
            Some(b'G') => Some(1e9),
            Some(b'M') => Some(1e6),
            Some(b'K' | b'k') => Some(1e3),
            Some(b'm') => Some(1e-3),
            Some(b'u') => Some(1e-6),
            Some(b'n') => Some(1e-9),
            Some(b'p') => Some(1e-12),
            Some(b'f') => Some(1e-15),
            Some(b'a') => Some(1e-18),
            _ => None,
        };
        let scale_mult = if let Some(s) = scale {
            // Only consume scale suffix if not followed by an identifier character.
            if self
                .peek2()
                .is_none_or(|c| !(c.is_ascii_alphanumeric() || c == b'_'))
            {
                self.bump();
                s
            } else {
                1.0
            }
        } else {
            1.0
        };

        let raw = self.src[start_pos..num_end].replace('_', "");
        // Only unsuffixed decimal words within the signed range take
        // part in wrapping integer arithmetic.
        let kind = if self.pos == integer_end && raw.parse::<i32>().is_ok() {
            NumericKind::Integer
        } else {
            NumericKind::Real
        };
        match raw.parse::<f64>().map(|v| v * scale_mult) {
            Ok(v) if v.is_finite() => Some(Token {
                kind: TokenKind::Number(v, kind),
                span: Span::new(start_line, start_col, start_pos, self.pos),
            }),
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-LEX003",
                    Span::new(start_line, start_col, start_pos, self.pos),
                    format!(
                        "invalid numeric literal '{}'",
                        &self.src[start_pos..self.pos]
                    ),
                ));
                None
            }
        }
    }

    fn lex_punct(
        &mut self,
        start_line: usize,
        start_col: usize,
        start_pos: usize,
    ) -> Option<TokenKind> {
        let b = self.bump()?;
        let next = self.peek();
        let kind = match (b, next) {
            (b'<', Some(b'+')) => {
                self.bump();
                TokenKind::Contribute
            }
            (b'<', Some(b'=')) => {
                self.bump();
                TokenKind::Le
            }
            (b'>', Some(b'=')) => {
                self.bump();
                TokenKind::Ge
            }
            (b'=', Some(b'=')) => {
                self.bump();
                TokenKind::EqEq
            }
            (b'!', Some(b'=')) => {
                self.bump();
                TokenKind::NotEq
            }
            (b'&', Some(b'&')) => {
                self.bump();
                TokenKind::AndAnd
            }
            (b'|', Some(b'|')) => {
                self.bump();
                TokenKind::OrOr
            }
            (b'*', Some(b'*')) => {
                self.bump();
                TokenKind::Pow
            }
            (b'<', Some(b'<')) | (b'>', Some(b'>')) => {
                self.bump();
                let arithmetic = self.peek() == Some(b);
                if arithmetic {
                    self.bump();
                }
                match (b, arithmetic) {
                    (b'<', false) => TokenKind::Shl,
                    (b'<', true) => TokenKind::Ashl,
                    (_, false) => TokenKind::Shr,
                    (_, true) => TokenKind::Ashr,
                }
            }
            (b'^', Some(b'~')) | (b'~', Some(b'^')) => {
                self.bump();
                TokenKind::BitXnor
            }
            (b'&', _) => TokenKind::BitAnd,
            (b'|', _) => TokenKind::BitOr,
            (b'^', _) => TokenKind::BitXor,
            (b'~', _) => TokenKind::BitNot,
            (b'%', _) => TokenKind::Percent,
            (b'<', _) => TokenKind::Lt,
            (b'>', _) => TokenKind::Gt,
            (b'=', _) => TokenKind::Eq,
            (b'+', _) => TokenKind::Plus,
            (b'-', _) => TokenKind::Minus,
            (b'*', _) => TokenKind::Star,
            (b'/', _) => TokenKind::Slash,
            (b'!', _) => TokenKind::Bang,
            (b'?', _) => TokenKind::Question,
            (b':', _) => TokenKind::Colon,
            (b';', _) => TokenKind::Semi,
            (b',', _) => TokenKind::Comma,
            (b'.', _) => TokenKind::Dot,
            (b'@', _) => TokenKind::At,
            (b'#', _) => TokenKind::Hash,
            (b'(', _) => TokenKind::LParen,
            (b')', _) => TokenKind::RParen,
            (b'[', _) => TokenKind::LBracket,
            (b']', _) => TokenKind::RBracket,
            (b'\'', Some(b'{')) => {
                self.bump();
                TokenKind::ApostropheLBrace
            }
            (b'{', _) => TokenKind::LBrace,
            (b'}', _) => TokenKind::RBrace,
            _ => {
                self.errors.push(Diagnostic::error(
                    "VAMS-LEX004",
                    Span::new(start_line, start_col, start_pos, self.pos),
                    format!("unexpected character '{}'", b as char),
                ));
                return None;
            }
        };
        Some(kind)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scale_suffix_cannot_overflow_a_finite_literal() {
        let errors = tokenize("1e300T").unwrap_err();
        assert_eq!(errors[0].code, "VAMS-LEX003");
        assert_eq!(errors[0].span.end, 6);
        assert!(errors[0].message.contains("1e300T"));
        assert!(matches!(
            tokenize("1e296T").unwrap()[0].kind,
            TokenKind::Number(v, NumericKind::Real) if v.is_finite() && v > 1e307
        ));
    }
}
