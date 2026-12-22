//! Reader for JSON test reports, including escaped paths and nullable metrics.
use std::{collections::BTreeMap, ops::Index};

#[derive(Debug)]
pub enum Json {
    Object(BTreeMap<String, Json>),
    Array(Vec<Json>),
    String(String),
    Number(f64),
    True,
    False,
    Null,
}
impl Index<&str> for Json {
    type Output = Json;
    fn index(&self, k: &str) -> &Json {
        match self {
            Self::Object(o) => &o[k],
            _ => panic!("expected object for {k}"),
        }
    }
}
impl Json {
    pub fn array(&self) -> &[Json] {
        match self {
            Self::Array(a) => a,
            _ => panic!("expected array"),
        }
    }
    pub fn number(&self) -> f64 {
        match self {
            Self::Number(n) => *n,
            _ => panic!("expected number"),
        }
    }
    pub fn string(&self) -> &str {
        match self {
            Self::String(s) => s,
            _ => panic!("expected string"),
        }
    }
    pub fn at(&self, i: usize) -> f64 {
        self.array()[i].number()
    }
}

struct Reader<'a>(&'a str);
impl Reader<'_> {
    fn eat(&mut self, s: &str) -> bool {
        self.0 = self.0.trim_start();
        if let Some(rest) = self.0.strip_prefix(s) {
            self.0 = rest;
            true
        } else {
            false
        }
    }
    fn string(&mut self) -> String {
        assert!(self.eat("\""));
        let mut s = String::new();
        loop {
            let i = self.0.find(['"', '\\']).expect("unterminated string");
            let (part, rest) = self.0.split_at(i);
            assert!(!part.chars().any(|c| c < ' '));
            s.push_str(part);
            self.0 = &rest[1..];
            if rest.starts_with('"') {
                return s;
            }
            let escape = self.0.as_bytes()[0] as char;
            self.0 = &self.0[1..];
            s.push(match escape {
                '"' | '\\' | '/' => escape,
                't' => '\t',
                'r' => '\r',
                'n' => '\n',
                'b' => '\x08',
                'f' => '\x0c',
                'u' => {
                    let code = u32::from_str_radix(&self.0[..4], 16).unwrap();
                    self.0 = &self.0[4..];
                    char::from_u32(code).unwrap()
                }
                _ => panic!("invalid JSON escape"),
            });
        }
    }
    fn value(&mut self) -> Json {
        if self.eat("{") {
            let mut obj = BTreeMap::new();
            if !self.eat("}") {
                loop {
                    let k = self.string();
                    assert!(self.eat(":"));
                    assert!(obj.insert(k, self.value()).is_none());
                    if self.eat("}") {
                        break;
                    }
                    assert!(self.eat(","));
                }
            }
            Json::Object(obj)
        } else if self.eat("[") {
            let mut a = vec![];
            if !self.eat("]") {
                loop {
                    a.push(self.value());
                    if self.eat("]") {
                        break;
                    }
                    assert!(self.eat(","));
                }
            }
            Json::Array(a)
        } else if self.0.starts_with('"') {
            Json::String(self.string())
        } else if self.eat("true") {
            Json::True
        } else if self.eat("false") {
            Json::False
        } else if self.eat("null") {
            Json::Null
        } else {
            let end = self
                .0
                .find(|c: char| !matches!(c, '0'..='9' | '+' | '-' | '.' | 'E' | 'e'))
                .unwrap_or(self.0.len());
            let (v, rest) = self.0.split_at(end);
            self.0 = rest;
            Json::Number(v.parse().expect("invalid oracle number"))
        }
    }
}
pub fn parse(src: &str) -> Json {
    let mut reader = Reader(src);
    let value = reader.value();
    assert!(reader.0.trim().is_empty());
    value
}
