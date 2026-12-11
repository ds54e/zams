//! Schema-directed JSON reader for the pin map. The schema has bounded nesting.
use crate::Result;
use std::collections::BTreeSet;
use zams_vams::connect::LogicConnectModule;

pub(super) struct Port {
    pub name: String,
    pub nodes: Vec<String>,
}

pub(super) struct Map {
    pub vdd: String,
    pub vss: String,
    pub model: LogicConnectModule,
    pub sample_ps: u64,
    pub d2a: Vec<Port>,
    pub a2d: Vec<Port>,
}

pub(super) fn identifier(s: &str) -> Result<()> {
    let mut bytes = s.bytes();
    if !bytes
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
        || !bytes.all(|b| b.is_ascii_alphanumeric() || b"_$".contains(&b))
    {
        return Err(format!("expected a simple SV identifier, got {s:?}").into());
    }
    Ok(())
}

impl Map {
    pub fn parse(src: &str) -> Result<Self> {
        let mut map = Self {
            vdd: "vdd".into(),
            vss: "0".into(),
            model: LogicConnectModule::default(),
            sample_ps: 1,
            d2a: vec![],
            a2d: vec![],
        };
        let mut json = Json(src);
        json.object(|key, j| {
            match key {
                "vdd" => map.vdd = j.string()?,
                "vss" => map.vss = j.string()?,
                "rhi" => map.model.rhi = j.number()?.parse()?,
                "rlo" => map.model.rlo = j.number()?.parse()?,
                "rz" => map.model.rz = j.number()?.parse()?,
                "low_ratio" => map.model.low_ratio = j.number()?.parse()?,
                "high_ratio" => map.model.high_ratio = j.number()?.parse()?,
                "sample_ps" => map.sample_ps = j.number()?.parse()?,
                "d2a" => map.d2a = j.array(Port::parse)?,
                "a2d" => map.a2d = j.array(Port::parse)?,
                _ => return Err(format!("unknown connect map field {key:?}").into()),
            }
            Ok(())
        })?;
        if !json.rest().is_empty() {
            return Err("trailing data after connect map".into());
        }
        let m = map.model;
        if ![m.rhi, m.rlo, m.rz]
            .iter()
            .all(|&r| r.is_finite() && r > 0. && r.recip().is_finite())
            || !(0. <= m.low_ratio && m.low_ratio < m.high_ratio && m.high_ratio <= 1.)
        {
            return Err(
                "require positive finite resistances and 0 <= low_ratio < high_ratio <= 1".into(),
            );
        }
        if map.sample_ps == 0 || map.d2a.is_empty() && map.a2d.is_empty() {
            return Err("require positive sample_ps and at least one mapped port".into());
        }
        let mut seen = BTreeSet::new();
        for port in map.d2a.iter().chain(&map.a2d) {
            if !seen.insert(&port.name) {
                return Err(format!("duplicate SV port {:?}", port.name).into());
            }
        }
        Ok(map)
    }
}

impl Port {
    fn parse(j: &mut Json<'_>) -> Result<Self> {
        let mut name = None;
        let mut nodes = None;
        j.object(|key, j| {
            match key {
                "port" => name = Some(j.string()?),
                "node" | "nodes" if nodes.is_some() => {
                    return Err("choose one of node or nodes".into())
                }
                "node" => nodes = Some(vec![j.string()?]),
                "nodes" => nodes = Some(j.array(|j| j.string())?),
                _ => return Err(format!("unknown port field {key:?}").into()),
            }
            Ok(())
        })?;
        let name = name.ok_or("missing port")?;
        identifier(&name)?;
        let nodes = nodes
            .filter(|v| !v.is_empty())
            .ok_or("port requires node or nonempty nodes")?;
        Ok(Self { name, nodes })
    }
}

struct Json<'a>(&'a str);
impl<'a> Json<'a> {
    fn rest(&mut self) -> &'a str {
        self.0 = self.0.trim_start_matches([' ', '\t', '\r', '\n']);
        self.0
    }
    fn eat(&mut self, ch: char) -> bool {
        if let Some(rest) = self.rest().strip_prefix(ch) {
            self.0 = rest;
            true
        } else {
            false
        }
    }
    fn expect(&mut self, ch: char) -> Result<()> {
        if !self.eat(ch) {
            return Err(format!("expected {ch:?} in connect map").into());
        }
        Ok(())
    }
    fn object(&mut self, mut field: impl FnMut(&str, &mut Self) -> Result<()>) -> Result<()> {
        self.expect('{')?;
        let mut keys = BTreeSet::new();
        if !self.eat('}') {
            loop {
                let key = self.string()?;
                self.expect(':')?;
                if keys.contains(&key) {
                    return Err(format!("duplicate connect map field {key:?}").into());
                }
                field(&key, self)?;
                keys.insert(key);
                if self.eat('}') {
                    break;
                }
                self.expect(',')?;
            }
        }
        Ok(())
    }
    fn array<T>(&mut self, mut item: impl FnMut(&mut Self) -> Result<T>) -> Result<Vec<T>> {
        self.expect('[')?;
        let mut values = vec![];
        if !self.eat(']') {
            loop {
                values.push(item(self)?);
                if self.eat(']') {
                    break;
                }
                self.expect(',')?;
            }
        }
        Ok(values)
    }
    fn next(&mut self) -> Result<char> {
        let c = self.0.chars().next().ok_or("unterminated JSON string")?;
        self.0 = &self.0[c.len_utf8()..];
        Ok(c)
    }
    fn hex(&mut self) -> Result<u16> {
        let mut v = 0;
        for _ in 0..4 {
            v = (v << 4) | self.next()?.to_digit(16).ok_or("invalid Unicode escape")? as u16;
        }
        Ok(v)
    }
    fn string(&mut self) -> Result<String> {
        self.expect('"')?;
        let mut s = String::new();
        loop {
            s.push(match self.next()? {
                '"' => return Ok(s),
                '\\' => match self.next()? {
                    c @ ('"' | '/' | '\\') => c,
                    'r' => '\r',
                    'n' => '\n',
                    't' => '\t',
                    'b' => '\x08',
                    'f' => '\x0c',
                    'u' => {
                        let a = self.hex()?;
                        let point = if (0xd800..=0xdbff).contains(&a) {
                            self.0 = self.0.strip_prefix("\\u").ok_or("missing low surrogate")?;
                            let b = self.hex()?;
                            if !(0xdc00..=0xdfff).contains(&b) {
                                return Err("invalid low surrogate".into());
                            }
                            0x10000 + (u32::from(a - 0xd800) << 10) + u32::from(b - 0xdc00)
                        } else {
                            u32::from(a)
                        };
                        char::from_u32(point).ok_or("invalid Unicode escape")?
                    }
                    _ => return Err("invalid JSON string escape".into()),
                },
                c if c >= ' ' => c,
                _ => return Err("control character in JSON string".into()),
            });
        }
    }
    fn number(&mut self) -> Result<&'a str> {
        let start = self.rest();
        let mut rest = start.strip_prefix('-').unwrap_or(start);
        fn digits(s: &str) -> Result<&str> {
            let rest = s.trim_start_matches(|c: char| c.is_ascii_digit());
            if rest.len() == s.len() {
                return Err("expected digits in JSON number".into());
            }
            Ok(rest)
        }
        rest = if let Some(s) = rest.strip_prefix('0') {
            s
        } else {
            digits(rest)?
        };
        if let Some(s) = rest.strip_prefix('.') {
            rest = digits(s)?;
        }
        if let Some(s) = rest.strip_prefix(['e', 'E']) {
            rest = digits(s.strip_prefix(['-', '+']).unwrap_or(s))?;
        }
        self.0 = rest;
        Ok(&start[..start.len() - rest.len()])
    }
}
