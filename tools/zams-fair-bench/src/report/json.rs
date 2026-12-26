//! Strict reader for previous reports. Fields can be reordered, escaped or
//! extended, but ambiguous keys and incomplete documents are errors.
use crate::Result;
use std::collections::BTreeMap;

#[derive(Debug, PartialEq)]
pub(super) enum Json {
    Object(BTreeMap<String, Json>),
    Array(Vec<Json>),
    String(String),
    Number(f64),
    Bool(bool),
    Null,
}

impl Json {
    pub fn parse(text: &str) -> Result<Self> {
        let mut reader = Reader(text);
        let value = reader.value(0)?;
        reader.space();
        if !reader.0.is_empty() {
            return Err("trailing data after JSON".into());
        }
        Ok(value)
    }

    pub fn get(&self, key: &str) -> Result<&Self> {
        match self {
            Self::Object(map) => map.get(key).ok_or_else(|| format!("missing {key}").into()),
            _ => Err(format!("expected object containing {key}").into()),
        }
    }

    pub fn string(&self, key: &str) -> Result<&str> {
        match self.get(key)? {
            Self::String(s) => Ok(s),
            _ => Err(format!("expected string for {key}").into()),
        }
    }

    pub fn number(&self, key: &str) -> Result<f64> {
        match self.get(key)? {
            Self::Number(n) => Ok(*n),
            _ => Err(format!("expected number for {key}").into()),
        }
    }
}

struct Reader<'a>(&'a str);

impl Reader<'_> {
    fn space(&mut self) {
        self.0 = self.0.trim_start_matches([' ', '\n', '\r', '\t']);
    }

    fn eat(&mut self, token: &str) -> bool {
        if let Some(tail) = self.0.strip_prefix(token) {
            self.0 = tail;
            true
        } else {
            false
        }
    }

    fn require(&mut self, token: &str) -> Result<()> {
        if !self.eat(token) {
            return Err(format!("expected {token:?} in JSON").into());
        }
        Ok(())
    }

    fn value(&mut self, depth: usize) -> Result<Json> {
        if depth > 64 {
            return Err("JSON nesting too deep".into());
        }
        self.space();
        if self.eat("{") {
            let mut fields = BTreeMap::new();
            self.space();
            if !self.eat("}") {
                loop {
                    self.space();
                    let key = self.string()?;
                    self.space();
                    self.require(":")?;
                    if fields.insert(key, self.value(depth + 1)?).is_some() {
                        return Err("duplicate JSON key".into());
                    }
                    self.space();
                    if self.eat("}") {
                        break;
                    }
                    self.require(",")?;
                }
            }
            Ok(Json::Object(fields))
        } else if self.eat("[") {
            let mut items = Vec::new();
            self.space();
            if !self.eat("]") {
                loop {
                    items.push(self.value(depth + 1)?);
                    self.space();
                    if self.eat("]") {
                        break;
                    }
                    self.require(",")?;
                }
            }
            Ok(Json::Array(items))
        } else if self.0.starts_with('"') {
            Ok(Json::String(self.string()?))
        } else if self.eat("true") {
            Ok(Json::Bool(true))
        } else if self.eat("false") {
            Ok(Json::Bool(false))
        } else if self.eat("null") {
            Ok(Json::Null)
        } else {
            self.number()
        }
    }

    fn digits(&mut self) -> Result<()> {
        let len = self.0.len();
        self.0 = self.0.trim_start_matches(|c: char| c.is_ascii_digit());
        if len == self.0.len() {
            return Err("expected digits in JSON number".into());
        }
        Ok(())
    }

    fn number(&mut self) -> Result<Json> {
        let start = self.0;
        self.eat("-");
        if !self.eat("0") {
            self.digits()?;
        }
        if self.eat(".") {
            self.digits()?;
        }
        if self.eat("e") || self.eat("E") {
            if !self.eat("-") {
                self.eat("+");
            }
            self.digits()?;
        }
        let number: f64 = start[..start.len() - self.0.len()].parse()?;
        if !number.is_finite() {
            return Err("non-finite JSON number".into());
        }
        Ok(Json::Number(number))
    }

    fn hex(&mut self) -> Result<u16> {
        let hex = self
            .0
            .get(..4)
            .filter(|s| s.bytes().all(|b| b.is_ascii_hexdigit()))
            .ok_or("invalid JSON Unicode escape")?;
        self.0 = &self.0[4..];
        Ok(u16::from_str_radix(hex, 16)?)
    }

    fn unicode(&mut self) -> Result<char> {
        let high = self.hex()?;
        if (0xd800..=0xdbff).contains(&high) {
            self.require("\\u")?;
            let low = self.hex()?;
            if !(0xdc00..=0xdfff).contains(&low) {
                return Err("invalid JSON surrogate pair".into());
            }
            return Ok(char::try_from(
                0x10000 + (u32::from(high - 0xd800) << 10) + u32::from(low - 0xdc00),
            )?);
        }
        Ok(char::try_from(u32::from(high))?)
    }

    fn string(&mut self) -> Result<String> {
        self.require("\"")?;
        let mut s = String::new();
        loop {
            let end = self.0.find(['"', '\\']).ok_or("unterminated JSON string")?;
            let (part, rest) = self.0.split_at(end);
            if part.bytes().any(|b| b < 0x20) {
                return Err("unescaped control in JSON string".into());
            }
            s.push_str(part);
            self.0 = &rest[1..];
            if rest.starts_with('"') {
                return Ok(s);
            }
            let escape = self.0.chars().next().ok_or("missing JSON escape")?;
            self.0 = &self.0[escape.len_utf8()..];
            s.push(match escape {
                '"' | '\\' | '/' => escape,
                't' => '\t',
                'r' => '\r',
                'n' => '\n',
                'b' => '\x08',
                'f' => '\x0c',
                'u' => self.unicode()?,
                _ => return Err("invalid JSON escape".into()),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_escaped_keys_paths_and_exponents() {
        let doc =
            Json::parse(r#" { "f\u0069le": "a\\b\"ß\n\ud83d\ude80", "n" : -2.05E+2 } "#).unwrap();
        assert_eq!(doc.string("file").unwrap(), "a\\b\"ß\n🚀");
        assert_eq!(doc.number("n").unwrap(), -205.);
    }

    #[test]
    fn invalid_or_ambiguous_documents_are_rejected() {
        for bad in [
            "",
            "{",
            "01",
            ".5",
            "1.",
            "- 2",
            "+2",
            "1e",
            "1e999",
            "NaN",
            "[0,]",
            r#"{"k":true,"\u006b":false}"#,
            r#"{"k":null,}"#,
            "[]x",
            r#""\q""#,
            r#""\ud800\u1234""#,
            r#""\u00ß""#,
            r#""\udfff""#,
            "\"a\nb\"",
        ] {
            assert!(Json::parse(bad).is_err(), "{bad}");
        }
        assert!(Json::parse(&"[".repeat(10_000)).is_err());
    }
}
