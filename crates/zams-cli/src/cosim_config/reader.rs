//! Shared, schema-directed JSON reader for the CLI connect map and native configuration.
use super::{IeParams, Result};
use std::collections::BTreeSet;
use zams_solve::GuardPolicy;

pub fn identifier(s: &str) -> Result<()> {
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

#[derive(Default, Clone)]
pub struct IeOverrides {
    rhi: Option<f64>,
    rlo: Option<f64>,
    rz: Option<f64>,
    r_off: Option<f64>,
    low: Option<f64>,
    high: Option<f64>,
    rise: Option<f64>,
    fall: Option<f64>,
    tr: Option<f64>,
    tx: Option<f64>,
    tx_x: Option<f64>,
    span: Option<f64>,
    policy: Option<GuardPolicy>,
}

impl IeOverrides {
    pub fn threshold_ratios(&self) -> [Option<f64>; 2] {
        [self.low, self.high]
    }

    pub fn sets_rz(&self) -> bool {
        self.rz.is_some()
    }

    // Test presence before inheritance, including overrides equal to a default.
    pub fn driver_setting(&self) -> Option<&'static str> {
        self.rhi
            .map(|_| "rhi")
            .or(self.rlo.map(|_| "rlo"))
            .or(self.rz.map(|_| "rz"))
            .or(self.r_off.map(|_| "r_off"))
            .or(self.tr.map(|_| "tr_ps"))
            .or(self.rise.map(|_| "trise_ps"))
            .or(self.fall.map(|_| "tfall_ps"))
    }

    pub fn receiver_setting(&self) -> Option<&'static str> {
        self.tx
            .map(|_| "tx_ps")
            .or(self.tx_x.map(|_| "tx_x_ps"))
            .or(self.low.map(|_| "low_ratio"))
            .or(self.high.map(|_| "high_ratio"))
            .or(self.span.map(|_| "min_span_v"))
            .or(self.policy.map(|_| "x_policy"))
    }

    pub fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        const PS: f64 = 1e-12;
        match key {
            "rhi" => self.rhi = Some(j.resistance()?),
            "rlo" => self.rlo = Some(j.resistance()?),
            "rz" if j.rest().starts_with('"') => {
                if j.string()? != "inf" {
                    return Err("rz requires a positive finite resistance or \"inf\"".into());
                }
                self.rz = Some(f64::INFINITY);
            }
            "rz" => self.rz = Some(j.resistance()?),
            "r_off" => self.r_off = Some(j.resistance()?),
            "low_ratio" => self.low = Some(j.finite()?),
            "high_ratio" => self.high = Some(j.finite()?),
            "tr_ps" => self.tr = Some(j.nonnegative()? * PS),
            "trise_ps" => self.rise = Some(j.nonnegative()? * PS),
            "tfall_ps" => self.fall = Some(j.nonnegative()? * PS),
            "tx_ps" => self.tx = Some(j.nonnegative()? * PS),
            "tx_x_ps" => self.tx_x = Some(j.nonnegative()? * PS),
            "min_span_v" => self.span = Some(j.nonnegative()?),
            "x_policy" => {
                self.policy = Some(match j.string()?.as_str() {
                    "snap" => GuardPolicy::Snap,
                    "x" => GuardPolicy::X,
                    _ => return Err("x_policy requires snap or x".into()),
                })
            }
            _ => return Err(format!("unknown connect field {key:?}").into()),
        }
        Ok(())
    }

    pub fn apply(&self, mut e: IeParams) -> Result<IeParams> {
        let m = &mut e.model;
        m.rhi = self.rhi.unwrap_or(m.rhi);
        m.rlo = self.rlo.unwrap_or(m.rlo);
        m.rz = self.rz.unwrap_or(m.rz);
        e.r_off = self.r_off.or(e.r_off);
        m.low_ratio = self.low.unwrap_or(m.low_ratio);
        m.high_ratio = self.high.unwrap_or(m.high_ratio);
        if !(0. <= m.low_ratio && m.low_ratio < m.high_ratio && m.high_ratio <= 1.) {
            return Err("require 0 <= low_ratio < high_ratio <= 1".into());
        }
        e.rise = self.rise.or(self.tr).unwrap_or(e.rise);
        e.fall = self.fall.or(self.tr).unwrap_or(e.fall);
        e.tx = self.tx.unwrap_or(e.tx);
        e.tx_x = self.tx_x.unwrap_or(e.tx_x);
        e.min_span = self.span.unwrap_or(e.min_span);
        e.policy = self.policy.unwrap_or(e.policy);
        Ok(e)
    }
}

pub struct Json<'a> {
    input: &'a str,
    context: &'static str,
    path: Vec<String>,
}

impl<'a> Json<'a> {
    pub fn new(src: &'a str, context: &'static str) -> Self {
        Self {
            input: src.strip_prefix('\u{feff}').unwrap_or(src),
            context,
            path: vec![],
        }
    }

    pub fn pointer(&self) -> String {
        format!("/{}", self.path.join("/"))
    }
    pub fn rest(&mut self) -> &'a str {
        self.input = self.input.trim_start_matches([' ', '\t', '\r', '\n']);
        self.input
    }
    fn eat(&mut self, ch: char) -> bool {
        if let Some(rest) = self.rest().strip_prefix(ch) {
            self.input = rest;
            true
        } else {
            false
        }
    }
    fn expect(&mut self, ch: char) -> Result<()> {
        if !self.eat(ch) {
            return Err(format!("expected {ch:?} in {}", self.context).into());
        }
        Ok(())
    }
    pub fn object(&mut self, mut field: impl FnMut(&str, &mut Self) -> Result<()>) -> Result<()> {
        self.expect('{')?;
        let mut keys = BTreeSet::new();
        if !self.eat('}') {
            loop {
                let key = self.string()?;
                self.expect(':')?;
                if keys.contains(&key) {
                    return Err(format!("duplicate {} field {key:?}", self.context).into());
                }
                self.path.push(key.replace('~', "~0").replace('/', "~1"));
                field(&key, self)?;
                self.path.pop();
                keys.insert(key);
                if self.eat('}') {
                    break;
                }
                self.expect(',')?;
            }
        }
        Ok(())
    }
    pub fn array<T>(&mut self, mut item: impl FnMut(&mut Self) -> Result<T>) -> Result<Vec<T>> {
        self.expect('[')?;
        let mut values = vec![];
        if !self.eat(']') {
            loop {
                self.path.push(values.len().to_string());
                values.push(item(self)?);
                self.path.pop();
                if self.eat(']') {
                    break;
                }
                self.expect(',')?;
            }
        }
        Ok(values)
    }
    fn next(&mut self) -> Result<char> {
        let c = self
            .input
            .chars()
            .next()
            .ok_or("unterminated JSON string")?;
        self.input = &self.input[c.len_utf8()..];
        Ok(c)
    }
    fn hex(&mut self) -> Result<u16> {
        let mut v = 0;
        for _ in 0..4 {
            v = (v << 4) | self.next()?.to_digit(16).ok_or("invalid Unicode escape")? as u16;
        }
        Ok(v)
    }
    pub fn string(&mut self) -> Result<String> {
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
                            self.input = self
                                .input
                                .strip_prefix("\\u")
                                .ok_or("missing low surrogate")?;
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
    pub fn pin_name(&mut self, dest: &mut Option<String>) -> Result<()> {
        if dest.replace(self.string()?).is_some() {
            return Err("duplicate real port declaration".into());
        }
        Ok(())
    }
    pub fn rail(&mut self, dest: &mut Option<String>) -> Result<()> {
        if dest.replace(self.string()?).is_some() {
            return Err("duplicate supply rail declaration".into());
        }
        Ok(())
    }
    pub fn finite(&mut self) -> Result<f64> {
        let value: f64 = self.number()?.parse()?;
        if !value.is_finite() {
            return Err("expected finite connect parameter".into());
        }
        Ok(value)
    }
    pub fn boolean(&mut self) -> Result<bool> {
        for (literal, value) in [("true", true), ("false", false)] {
            if let Some(rest) = self.rest().strip_prefix(literal) {
                self.input = rest;
                return Ok(value);
            }
        }
        Err("expected boolean in connect map".into())
    }
    pub fn nonnegative(&mut self) -> Result<f64> {
        let v = self.finite()?;
        if v < 0. {
            return Err("expected nonnegative connect parameter".into());
        }
        Ok(v)
    }
    pub fn resistance(&mut self) -> Result<f64> {
        let v = self.finite()?;
        if v <= 0. || !v.recip().is_finite() {
            return Err("require positive finite resistance".into());
        }
        Ok(v)
    }
    /// Match an exact integer token, without rounding via floating point.
    pub fn schema_version(&mut self, supported: &[u32]) -> Result<u32> {
        let version = self.number().ok().and_then(|v| v.parse::<u32>().ok());
        version.filter(|v| supported.contains(v)).ok_or_else(|| {
            format!(
                "unsupported {} schema_version (expected integer in {supported:?})",
                self.context
            )
            .into()
        })
    }

    /// Consume one JSON value, bounding recursion even for unknown metadata.
    pub fn skip_value(&mut self, depth: usize) -> Result<()> {
        let next = depth.checked_sub(1).ok_or("JSON nesting too deep")?;
        match self.rest().as_bytes().first() {
            Some(b'{') => self.object(|_, j| j.skip_value(next)),
            Some(b'[') => self.array(|j| j.skip_value(next)).map(drop),
            Some(b'"') => self.string().map(drop),
            Some(b't' | b'f') => self.boolean().map(drop),
            Some(b'n') if self.input.starts_with("null") => {
                self.input = &self.input[4..];
                Ok(())
            }
            _ => self.number().map(drop),
        }
    }

    pub fn number(&mut self) -> Result<&'a str> {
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
        self.input = rest;
        Ok(&start[..start.len() - rest.len()])
    }
}
