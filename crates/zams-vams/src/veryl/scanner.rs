use super::{PortDir, VerylPort};
use std::collections::BTreeSet;

// A small scanner keeps Veryl literals and operators in opaque bodies out of
// the Verilog-AMS lexer. Tokens borrow the source, including punctuation.
pub(super) struct Scanner<'a> {
    pub(super) rest: &'a str,
    pub(super) line: usize,
}

impl<'a> Scanner<'a> {
    pub(super) fn advance(&mut self, n: usize) -> &'a str {
        let (token, rest) = self.rest.split_at(n);
        self.line += token.bytes().filter(|&b| b == b'\n').count();
        self.rest = rest;
        token
    }

    pub(super) fn next(&mut self) -> Result<&'a str, String> {
        loop {
            let s = self.rest;
            let Some(c) = s.chars().next() else {
                return Ok("");
            };
            if c.is_whitespace() {
                self.advance(c.len_utf8());
            } else if s.starts_with("//") {
                self.advance(s.find('\n').unwrap_or(s.len()));
            } else if let Some(comment) = s.strip_prefix("/*") {
                self.advance(comment.find("*/").ok_or("unterminated comment")? + 4);
            } else if c == '"' {
                let mut chars = s.char_indices().skip(1);
                loop {
                    match chars.next() {
                        Some((i, '"')) => return Ok(self.advance(i + 1)),
                        Some((_, '\\')) => {
                            chars.next();
                        }
                        None => return Err("unterminated string".into()),
                        _ => {}
                    }
                }
            } else {
                let n = s
                    .bytes()
                    .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
                    .count();
                return Ok(self.advance(n.max(c.len_utf8())));
            }
        }
    }

    fn expect(&mut self, expected: &str) -> Result<(), String> {
        let token = self.next()?;
        if token != expected {
            return Err(format!("expected {expected:?}, got {token:?}"));
        }
        Ok(())
    }

    pub(super) fn body(&mut self) -> Result<(), String> {
        let mut depth = 1;
        while depth > 0 {
            match self.next()? {
                "{" => depth += 1,
                "}" => depth -= 1,
                "" => return Err("unterminated body".into()),
                _ => {}
            }
        }
        Ok(())
    }

    fn ports(&mut self, native: bool) -> Result<Vec<VerylPort>, String> {
        let mut ports = Vec::new();
        let mut seen = BTreeSet::new();
        loop {
            let name = self.next()?;
            if name == ")" {
                break;
            }
            identifier(name)?;
            if !seen.insert(name.to_ascii_lowercase()) {
                return Err(format!("duplicate port {name}"));
            }
            self.expect(":")?;
            let direction = match self.next()? {
                "input" => PortDir::Input,
                "output" => PortDir::Output,
                "inout" => PortDir::Inout,
                other => return Err(format!("unsupported direction {other:?} for port {name}")),
            };
            if native && direction == PortDir::Inout {
                return Err(format!("unsupported native inout port {name}"));
            }
            let mut ty = self.next()?;
            let tri = ty == "tri";
            if native && tri {
                return Err(format!("unsupported native tri port {name}"));
            }
            if tri {
                ty = self.next()?;
                if !matches!(ty, "logic" | "bit") {
                    return Err(format!("unsupported tri type {ty:?} for {name}"));
                }
            }
            let mut end = self.next()?;
            let width = match ty {
                "bit" | "logic" if end == "<" => {
                    let size = self.next()?;
                    let width = size.parse::<u32>().ok().filter(|&w| w > 0).ok_or_else(|| {
                        format!("expected positive literal width for {name}, got {size:?}")
                    })?;
                    if native && width > 64 {
                        return Err(format!("width {width} for {name} exceeds 64 bits"));
                    }
                    self.expect(">")?;
                    end = self.next()?;
                    width
                }
                "bit" | "logic" | "clock" | "clock_posedge" | "clock_negedge" | "reset"
                | "reset_async_high" | "reset_async_low" | "reset_sync_high" | "reset_sync_low" => {
                    1
                }
                _ => return Err(format!("unsupported port type {ty:?} for {name}")),
            };
            ports.push(VerylPort {
                name: name.into(),
                direction,
                ty: if tri { format!("tri {ty}") } else { ty.into() },
                width,
            });
            match end {
                ")" => break,
                "," => {}
                _ => {
                    return Err(format!(
                        "expected ',' or ')' after port {name}, got {end:?}"
                    ))
                }
            }
        }
        Ok(ports)
    }

    pub(super) fn header(&mut self, name: &str, native: bool) -> Result<Vec<VerylPort>, String> {
        Ok(match self.next()? {
            "(" => {
                let ports = self.ports(native)?;
                self.expect("{")?;
                ports
            }
            "{" => Vec::new(),
            token => {
                return Err(format!(
                    "expected '(' or '{{' after module {name}, got {token:?}"
                ))
            }
        })
    }
}

pub(super) fn identifier(token: &str) -> Result<(), String> {
    if token.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
        Ok(())
    } else {
        Err(format!("expected identifier, got {token:?}"))
    }
}
