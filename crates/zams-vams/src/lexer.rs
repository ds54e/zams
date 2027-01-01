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
    lexer.run(false)
}

pub(crate) fn tokenize_osdi(src: &str) -> Result<Vec<Token>, Vec<Diagnostic>> {
    Lexer::new(src).run(true)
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
                (_, b'\r', Some(b'\n')) | (_, b'\n', _) | (false, b'/', Some(b'/')) => break,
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
                (true, b'\\', Some(next)) if !matches!(next, b'\r' | b'\n') => {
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

    fn run(&mut self, osdi: bool) -> Result<Vec<Token>, Vec<Diagnostic>> {
        let mut constants = false;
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
                    // Match the built-in OpenVAF constants header without
                    // opening an include path or consuming the rest of the law.
                    if constants && name == "P_Q" {
                        tokens.push(Token {
                            kind: TokenKind::Number(1.602_176_462e-19, NumericKind::Real),
                            span: Span::new(start_line, start_col, start_pos, self.pos),
                        });
                        continue;
                    }
                    let rest = self.directive_args();
                    if osdi && name == "include" && rest == "\"constants.vams\"" {
                        constants = true;
                        continue;
                    }
                    tokens.push(Token {
                        kind: TokenKind::Directive { name, rest },
                        span: Span::new(start_line, start_col, start_pos, self.pos),
                    });
                }
                b'"' => {
                    self.bump();
                    let mut val = String::new();
                    let mut closed = false;
                    // Copy UTF-8 runs between ASCII delimiters without
                    // interpreting individual bytes as Unicode scalars.
                    let mut start = self.pos;
                    while let Some(c) = self.bump() {
                        if !matches!(c, b'"' | b'\\') {
                            continue;
                        }
                        val.push_str(&self.src[start..self.pos - 1]);
                        if c == b'"' {
                            closed = true;
                            break;
                        }
                        match self.peek() {
                            Some(b'n') => val.push('\n'),
                            Some(b't') => val.push('\t'),
                            Some(b'r') => val.push('\r'),
                            Some(b'"') => val.push('"'),
                            Some(b'\\') => val.push('\\'),
                            _ => {
                                start = self.pos;
                                continue;
                            }
                        }
                        self.bump();
                        start = self.pos;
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
        // Known scalar logic literals can participate in connectmodule
        // comparisons and assignments. Never coerce X or Z to a number.
        if &self.src[start_pos..self.pos] == "1"
            && self.peek() == Some(b'\'')
            && matches!(self.peek2(), Some(b'b' | b'B'))
        {
            self.bump();
            self.bump();
            let start = self.pos;
            while self
                .peek()
                .is_some_and(|c| c.is_ascii_alphanumeric() || c == b'_')
            {
                self.bump();
            }
            let span = Span::new(start_line, start_col, start_pos, self.pos);
            let value = match &self.src[start..self.pos] {
                "0" => 0.,
                "1" => 1.,
                _ => {
                    self.errors.push(Diagnostic::error(
                        "VAMS-LEX003",
                        span,
                        "expected 1'b0 or 1'b1",
                    ));
                    return None;
                }
            };
            return Some(Token {
                kind: TokenKind::Number(value, NumericKind::Integer),
                span,
            });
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
        let power = match self.peek() {
            Some(b'T') => 12,
            Some(b'G') => 9,
            Some(b'M') => 6,
            Some(b'K' | b'k') => 3,
            Some(b'm') => -3,
            Some(b'u') => -6,
            Some(b'n') => -9,
            Some(b'p') => -12,
            Some(b'f') => -15,
            Some(b'a') => -18,
            _ => 0,
        };

        let mut raw = self.src[start_pos..num_end].replace('_', "");
        if power != 0
            && self
                .peek2()
                .is_none_or(|c| !(c.is_ascii_alphanumeric() || c == b'_'))
        {
            self.bump();
            // Round once, after shifting the decimal exponent. Leave malformed
            // or unbounded exponents to the float parser for its usual verdict.
            let (mantissa, exponent) = raw.split_once(['e', 'E']).unwrap_or((&raw, "0"));
            if let Ok(e) = exponent.parse::<i64>() {
                raw = format!("{mantissa}e{}", e.saturating_add(power));
            }
        }
        // Only unsuffixed decimal words within the signed range take
        // part in wrapping integer arithmetic.
        let kind = if self.pos == integer_end && raw.parse::<i32>().is_ok() {
            NumericKind::Integer
        } else {
            NumericKind::Real
        };
        match raw.parse::<f64>() {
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
                // Diagnostics must be sliceable at both ends of a UTF-8 token.
                while !self.src.is_char_boundary(self.pos) {
                    self.bump();
                }
                self.errors.push(Diagnostic::error(
                    "VAMS-LEX004",
                    Span::new(start_line, start_col, start_pos, self.pos),
                    format!("unexpected character '{}'", &self.src[start_pos..self.pos]),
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
    fn windows_include_paths_stay_literal_inside_directive_quotes() {
        for path in [
            r"C:\new kit\tt\ref.va",
            r"\\server\共有\models//tt.va",
            r"\\?\UNC\server\share\部品.vams",
        ] {
            let quoted = format!("\"{path}\"");
            let src = format!("`include /* vendor */ {quoted} // comment\r\nmodule m; endmodule");
            let tokens = tokenize(&src).unwrap();
            assert_eq!(
                tokens[0].kind,
                TokenKind::Directive {
                    name: "include".into(),
                    rest: quoted,
                }
            );
            assert_eq!((tokens[1].span.line, tokens[1].span.col), (2, 1));
        }
    }

    #[test]
    fn directive_spans_exclude_line_endings_but_keep_physical_offsets() {
        for ending in ["\n", "\r\n"] {
            for directive in [r#"`include "C:\kit\温度.va""#, r#"`include "unfinished\"#] {
                let src = format!("{directive}{ending}  module m; endmodule");
                let tokens = tokenize(&src).unwrap();
                assert_eq!(tokens[0].span.end, directive.len());
                let next = tokens[1].span;
                assert_eq!((next.line, next.col), (2, 3));
                assert_eq!(next.start, src.find("module").unwrap());
            }
        }
    }

    #[test]
    fn string_escapes_keep_utf8_boundaries_and_byte_offsets() {
        let src = r#""温度\nµ\tΩ\r\"λ\\π" next"#;
        let tokens = tokenize(src).unwrap();
        assert_eq!(
            tokens[0].kind,
            TokenKind::StringLit("温度\nµ\tΩ\r\"λ\\π".into())
        );
        assert_eq!(tokens[0].span.end, src.find(" next").unwrap());
        let errors = tokenize("\"温度\\").unwrap_err();
        assert_eq!(errors[0].code, "VAMS-LEX002");
        assert_eq!(errors[0].span.end, "\"温度\\".len());
    }

    #[test]
    fn scale_suffix_shifts_decimal_before_binary_rounding() {
        for (literal, expected) in [
            ("1e-324T", 1e-312),
            ("3e-324T", 3e-312),
            ("1E+3_10m", 1e307),
            ("1.5e326a", 1.5e308),
            ("3n", 3e-9),
        ] {
            let token = &tokenize(literal).unwrap()[0];
            assert_eq!(token.kind, TokenKind::Number(expected, NumericKind::Real));
            assert_eq!(token.span.end, literal.len());
        }
        for invalid in ["1e+T", "2e311m", "1e9223372036854775807T"] {
            assert_eq!(tokenize(invalid).unwrap_err()[0].code, "VAMS-LEX003");
        }
    }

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
