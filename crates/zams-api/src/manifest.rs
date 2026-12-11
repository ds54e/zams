//! Line-oriented subset of TOML used by the AMS boundary manifest.
//! Values are single-line quoted strings, decimal numbers or integer pairs.
use crate::AmsError;
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum A2dTick {
    #[default]
    Nearest,
    Floor,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Direction {
    L2e,
    E2l,
    Bidir,
    RealSense,
}
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum Coupling {
    Sense,
    #[default]
    Lumped,
    Pin4,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AmsManifest {
    pub tick_sec: Option<f64>,
    pub loop_limit: u32,
    pub a2d_tick: A2dTick,
    pub boundaries: Vec<Boundary>,
    /// Upstream partitions required to certify a slot.
    pub indirect_producers: Vec<u32>,
}

impl Default for AmsManifest {
    fn default() -> Self {
        Self {
            tick_sec: None,
            loop_limit: 1024,
            a2d_tick: A2dTick::Nearest,
            boundaries: Vec::new(),
            indirect_producers: Vec::new(),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Boundary {
    pub name: String,
    pub hier_path: String,
    pub direction: Direction,
    pub partition: u32,
    pub domain: Option<String>,
    pub coupling: Coupling,
    pub bit_range: Option<(u32, u32)>,
    pub strength: Option<(u8, u8)>,
}

fn error(line: usize, message: impl Into<String>) -> AmsError {
    AmsError::Manifest {
        line,
        message: message.into(),
    }
}

fn without_comment(line: &str) -> &str {
    let mut quote = None;
    let mut chars = line.char_indices();
    while let Some((i, ch)) = chars.next() {
        match (quote, ch) {
            (None, '#') => return &line[..i],
            (Some('"'), '\\') => {
                chars.next();
            }
            (Some(q), c) if q == c => quote = None,
            (None, '\'' | '"') => quote = Some(ch),
            _ => {}
        }
    }
    line
}

fn string(raw: &str) -> Result<String, String> {
    let mut chars = raw.chars();
    let quote = chars
        .next()
        .filter(|c| matches!(c, '\'' | '"'))
        .ok_or("expected quoted string")?;
    let mut out = String::new();
    while let Some(c) = chars.next() {
        if c == quote {
            return if chars.next().is_none() {
                Ok(out)
            } else {
                Err("text after string".into())
            };
        }
        if c.is_control() && c != '\t' {
            return Err("control character in string".into());
        }
        out.push(if quote == '"' && c == '\\' {
            match chars.next() {
                Some('"') => '"',
                Some('\\') => '\\',
                Some('n') => '\n',
                Some('t') => '\t',
                Some('r') => '\r',
                Some('b') => '\u{8}',
                Some('f') => '\u{c}',
                _ => return Err("unsupported escape in string".into()),
            }
        } else {
            c
        });
    }
    Err("unterminated string".into())
}

// A decimal digit group may have underscores between digits.
fn digits(raw: &str) -> bool {
    !raw.is_empty()
        && raw
            .split('_')
            .all(|g| !g.is_empty() && g.bytes().all(|c| c.is_ascii_digit()))
}

fn decimal_integer(raw: &str) -> bool {
    digits(raw) && (raw == "0" || !raw.starts_with('0'))
}

fn uint(raw: &str) -> Result<u32, String> {
    let body = raw.strip_prefix('+').unwrap_or(raw);
    if !decimal_integer(body) {
        return Err("expected unsigned decimal integer".into());
    }
    body.replace('_', "")
        .parse()
        .map_err(|_| "integer exceeds u32".into())
}

fn period(raw: &str) -> Result<f64, String> {
    let msg = "expected a finite positive tick period";
    let unsigned = raw.strip_prefix('+').unwrap_or(raw);
    let (mantissa, exponent) = unsigned.split_once(['e', 'E']).unwrap_or((unsigned, "0"));
    let exponent = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, "0"));
    if !decimal_integer(whole) || !digits(fraction) || !digits(exponent) {
        return Err(msg.into());
    }
    raw.replace('_', "")
        .parse::<f64>()
        .ok()
        .filter(|t| t.is_finite() && *t > 0.0)
        .ok_or_else(|| msg.into())
}

fn pair(raw: &str, allow_range: bool) -> Result<(u32, u32), String> {
    let range;
    let (a, b) = if let Some(array) = raw.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
        array.split_once(',').ok_or("expected [first, second]")?
    } else if allow_range {
        range = string(raw)?;
        range.split_once(':').ok_or("expected quoted bit range")?
    } else {
        return Err("expected [first, second]".into());
    };
    Ok((uint(a.trim())?, uint(b.trim())?))
}

#[derive(Default)]
struct BoundaryDraft {
    line: usize,
    name: Option<String>,
    path: Option<String>,
    direction: Option<Direction>,
    partition: u32,
    domain: Option<String>,
    coupling: Coupling,
    bit_range: Option<(u32, u32)>,
    strength: Option<(u8, u8)>,
}

impl BoundaryDraft {
    fn set(&mut self, key: &str, raw: &str) -> Result<(), String> {
        match key {
            "name" => self.name = Some(string(raw)?),
            "hier_path" => self.path = Some(string(raw)?),
            "direction" => {
                self.direction = Some(match string(raw)?.as_str() {
                    "l2e" => Direction::L2e,
                    "e2l" => Direction::E2l,
                    "bidir" => Direction::Bidir,
                    "real_sense" => Direction::RealSense,
                    _ => return Err("unknown boundary direction".into()),
                })
            }
            "partition" => self.partition = uint(raw)?,
            "domain" => self.domain = Some(string(raw)?),
            "coupling" => {
                self.coupling = match string(raw)?.as_str() {
                    "sense" => Coupling::Sense,
                    "lumped" => Coupling::Lumped,
                    "pin4" => Coupling::Pin4,
                    _ => return Err("unknown boundary coupling".into()),
                }
            }
            "bit_range" => self.bit_range = Some(pair(raw, true)?),
            "strength" => {
                let (a, b) = pair(raw, false)?;
                let byte = |n| u8::try_from(n).map_err(|_| "strength exceeds u8");
                self.strength = Some((byte(a)?, byte(b)?));
            }
            _ => return Err(format!("unknown boundary key '{key}'")),
        }
        Ok(())
    }

    fn finish(self, names: &mut BTreeSet<String>) -> Result<Boundary, AmsError> {
        let missing = |key| error(self.line, format!("boundary requires {key}"));
        let name = self
            .name
            .filter(|s| !s.is_empty())
            .ok_or_else(|| missing("name"))?;
        let hier_path = self
            .path
            .filter(|s| !s.is_empty())
            .ok_or_else(|| missing("hier_path"))?;
        let direction = self.direction.ok_or_else(|| missing("direction"))?;
        if !names.insert(name.clone()) {
            return Err(error(
                self.line,
                format!("duplicate boundary name '{name}'"),
            ));
        }
        Ok(Boundary {
            name,
            hier_path,
            direction,
            partition: self.partition,
            domain: self.domain,
            coupling: self.coupling,
            bit_range: self.bit_range,
            strength: self.strength,
        })
    }
}

impl AmsManifest {
    pub fn parse(input: &str) -> Result<Self, AmsError> {
        let mut manifest = Self::default();
        let mut names = BTreeSet::new();
        let mut keys = BTreeSet::new();
        let mut seen_ams = false;
        let mut draft: Option<BoundaryDraft> = None;
        for (i, text) in input.lines().enumerate() {
            let line = i + 1;
            let text = without_comment(text).trim();
            if text.is_empty() {
                continue;
            }
            if text.starts_with('[') {
                if let Some(d) = draft.take() {
                    manifest.boundaries.push(d.finish(&mut names)?);
                }
                keys.clear();
                let table = |left, right| {
                    text.strip_prefix(left)
                        .and_then(|s| s.strip_suffix(right))
                        .map(str::trim)
                };
                if table("[", "]") == Some("ams") {
                    if seen_ams {
                        return Err(error(line, "duplicate [ams] table"));
                    }
                    seen_ams = true;
                } else if table("[[", "]]") == Some("boundary") {
                    draft = Some(BoundaryDraft {
                        line,
                        ..Default::default()
                    });
                } else {
                    return Err(error(line, format!("unknown or malformed table {text}")));
                }
                continue;
            }
            let (key, raw) = text
                .split_once('=')
                .ok_or_else(|| error(line, "expected key = value"))?;
            let (key, raw) = (key.trim(), raw.trim());
            if !keys.insert(key) {
                return Err(error(line, format!("duplicate key '{key}'")));
            }
            let result = if let Some(d) = &mut draft {
                d.set(key, raw)
            } else if seen_ams {
                manifest.set(key, raw)
            } else {
                Err("expected [ams] or [[boundary]] before key".into())
            };
            result.map_err(|msg| error(line, format!("{key}: {msg}")))?;
        }
        if let Some(d) = draft {
            manifest.boundaries.push(d.finish(&mut names)?);
        }
        Ok(manifest)
    }

    fn set(&mut self, key: &str, raw: &str) -> Result<(), String> {
        match key {
            "tick_sec" => self.tick_sec = Some(period(raw)?),
            "loop_limit" => self.loop_limit = uint(raw)?,
            "indirect_producers" => {
                let list = raw
                    .strip_prefix('[')
                    .and_then(|s| s.strip_suffix(']'))
                    .ok_or("expected an array of producer IDs")?
                    .trim();
                if !list.is_empty() {
                    self.indirect_producers = list
                        .split_terminator(',')
                        .map(|id| uint(id.trim()))
                        .collect::<Result<_, _>>()?;
                }
            }
            "a2d_tick" => {
                self.a2d_tick = match string(raw)?.as_str() {
                    "nearest" => A2dTick::Nearest,
                    "floor" => A2dTick::Floor,
                    _ => return Err("unknown a2d_tick policy".into()),
                }
            }
            _ => return Err(format!("unknown ams key '{key}'")),
        }
        Ok(())
    }

    /// FNV-1a over typed fields in schema order, with little-endian numbers,
    /// length-prefixed UTF-8 strings and an explicit tag for each option.
    pub fn content_hash(&self) -> u64 {
        let mut h = Fnv(0xcbf29ce484222325);
        h.optional(self.tick_sec, |h, t| h.bytes(&t.to_bits().to_le_bytes()));
        h.bytes(&self.loop_limit.to_le_bytes());
        h.bytes(&[self.a2d_tick as u8]);
        let mut ordered: Vec<_> = self.boundaries.iter().collect();
        ordered.sort_unstable_by_key(|b| (&b.name, &b.hier_path));
        for b in ordered {
            h.string(&b.name);
            h.string(&b.hier_path);
            h.bytes(&[b.direction as u8]);
            h.bytes(&b.partition.to_le_bytes());
            h.optional(b.domain.as_deref(), Fnv::string);
            h.bytes(&[b.coupling as u8]);
            h.optional(b.bit_range, |h, (a, b)| {
                h.bytes(&a.to_le_bytes());
                h.bytes(&b.to_le_bytes());
            });
            h.optional(b.strength, |h, (a, b)| h.bytes(&[a, b]));
        }
        if !self.indirect_producers.is_empty() {
            h.string("indirect_producers");
            for id in self.indirect_producers.iter().collect::<BTreeSet<_>>() {
                h.bytes(&id.to_le_bytes());
            }
        }
        h.0
    }
}

struct Fnv(u64);
impl Fnv {
    fn bytes(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ b as u64).wrapping_mul(0x100000001b3);
        }
    }
    fn string(&mut self, s: &str) {
        self.bytes(&(s.len() as u64).to_le_bytes());
        self.bytes(s.as_bytes());
    }
    fn optional<T>(&mut self, value: Option<T>, write: impl FnOnce(&mut Self, T)) {
        self.bytes(&[value.is_some() as u8]);
        if let Some(value) = value {
            write(self, value);
        }
    }
}
