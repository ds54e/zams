//! Strict MAP v4 schema parser + backend-capability gating (Red-Team P0-5 / P0-6).
//!
//! `schema_version == 3` rejects the v4 keys `structure.snapshots` and
//! `power_domains` so a v3 backend never silently ignores forward-dated inputs.
//! `schema_version == 4` parses both while rejecting unknown keys. The cosim
//! loader shares the value parsers, checks the selected peer, and owns every other
//! section of a connection map.

use crate::cosim_config::reader::Json;

pub const REASON_MAP_SCHEMA_TOO_NEW: &str = "MAP_SCHEMA_TOO_NEW";
pub const REASON_MAP_UNKNOWN_KEY: &str = "MAP_UNKNOWN_KEY";
pub const REASON_MAP_INVALID: &str = "MAP_INVALID";
pub const REASON_BACKEND_UNSUPPORTED: &str = "BACKEND_UNSUPPORTED";
pub const REASON_BACKEND_LACKS_4STATE_POWER: &str = "BACKEND_LACKS_4STATE_POWER";

#[derive(Debug, Clone, PartialEq)]
pub struct SnapshotPoint {
    pub t: f64,
    pub probes: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Clamp {
    Low,
    High,
    Latch,
}

/// A scalar crossing. Without a cell the crossing is explicitly unisolated.
#[derive(Debug, Clone, PartialEq)]
pub struct Crossing {
    pub port: String,
    pub iso_en: Option<String>,
    pub clamp: Option<Clamp>,
    pub dwell_fs: u64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PowerDomainDecl {
    pub rail: String,
    pub isolation: Option<String>,
    pub crossings: Vec<Crossing>,
    pub hysteresis_v: f64,
    pub hysteresis_i: f64,
    pub four_state: bool,
}

impl PowerDomainDecl {
    /// An isolation cell can produce X even with a constant clamp.
    pub fn requires_four_state(&self) -> bool {
        self.four_state || self.isolation.is_some() || !self.crossings.is_empty()
    }
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct StructureV4 {
    pub snapshots: Vec<SnapshotPoint>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MapV4 {
    pub schema_version: u32,
    pub structure: StructureV4,
    pub power_domains: Vec<PowerDomainDecl>,
}

#[derive(Debug, Clone, Copy)]
pub struct ParseError {
    pub exit_code: i32,
    pub reason_code: &'static str,
}

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.reason_code)
    }
}

impl std::error::Error for ParseError {}

pub type ParseResult<T> = Result<T, ParseError>;

#[derive(Debug, Clone, Copy, Default)]
pub struct Capabilities {
    pub snapshots: bool,
    pub four_state_power: bool,
}

fn too_new() -> ParseError {
    ParseError {
        exit_code: 3,
        reason_code: REASON_MAP_SCHEMA_TOO_NEW,
    }
}

fn unknown_key() -> ParseError {
    ParseError {
        exit_code: 3,
        reason_code: REASON_MAP_UNKNOWN_KEY,
    }
}

fn invalid() -> ParseError {
    ParseError {
        exit_code: 3,
        reason_code: REASON_MAP_INVALID,
    }
}

fn is_identifier(s: &str) -> bool {
    let mut bytes = s.bytes();
    if !bytes
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
    {
        return false;
    }
    bytes.all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'.' || b == b'$')
}

fn peek_schema_version(src: &str) -> ParseResult<u32> {
    let mut j = Json::new(src, "map");
    let mut version = None;
    j.object(|k, j| {
        if k == "schema_version" {
            let n = j.number().map_err(|_| "bad number")?;
            version = n.parse::<u32>().ok();
        } else {
            j.skip_value(16).map_err(|_| "bad value")?;
        }
        Ok(())
    })
    .map_err(|_| invalid())?;
    // Only trailing whitespace may follow the root object. Every schema
    // version passes through this probe before its own parser runs.
    if !j.rest().is_empty() {
        return Err(invalid());
    }
    version.ok_or_else(invalid)
}

pub fn parse_schema(src: &str) -> ParseResult<MapV4> {
    let version = peek_schema_version(src)?;
    match version {
        3 => parse_v3(src),
        4 => parse_v4(src),
        _ => Err(invalid()),
    }
}

fn parse_v3(src: &str) -> ParseResult<MapV4> {
    let mut j = Json::new(src, "map");
    let mut too_new_hit = false;
    let mut result = MapV4 {
        schema_version: 3,
        structure: StructureV4::default(),
        power_domains: Vec::new(),
    };
    j.object(|k, j| {
        match k {
            "schema_version" => {
                j.skip_value(4).map_err(|_| "bad version")?;
            }
            "power_domains" => {
                too_new_hit = true;
                j.skip_value(16).map_err(|_| "bad value")?;
            }
            "structure" | "observe" | "checks" | "report" => {
                j.object(|sk, sj| {
                    too_new_hit |= sk == "power_domains" || (k == "structure" && sk == "snapshots");
                    if k == "structure" && matches!(sk, "settings" | "ports" | "captures") {
                        return sj.object(|field, value| {
                            too_new_hit |= field == "power_domains";
                            value.skip_value(16)
                        });
                    }
                    sj.skip_value(16)
                })?;
            }
            _ => {
                j.skip_value(16).map_err(|_| "bad value")?;
            }
        }
        Ok(())
    })
    .map_err(|_| invalid())?;
    if too_new_hit {
        return Err(too_new());
    }
    result.schema_version = 3;
    Ok(result)
}

fn parse_snapshot_point(j: &mut Json<'_>) -> Result<SnapshotPoint, Box<dyn std::error::Error>> {
    let mut t: Option<f64> = None;
    let mut probes: Option<Vec<String>> = None;
    j.object(|k, j| {
        match k {
            "t" => t = Some(j.finite()?),
            "probes" => {
                let list = j.array(|j| j.string())?;
                probes = Some(list);
            }
            _ => return Err(unknown_key().into()),
        }
        Ok(())
    })?;
    let t = t.ok_or("missing snapshot.t")?;
    let probes = probes.ok_or("missing snapshot.probes")?;
    if !t.is_finite() {
        return Err("snapshot.t not finite".into());
    }
    if probes.is_empty() {
        return Err("snapshot.probes empty".into());
    }
    Ok(SnapshotPoint { t, probes })
}

/// Parse the `structure.snapshots` array, requiring strictly increasing times.
pub fn parse_snapshots(j: &mut Json<'_>) -> Result<Vec<SnapshotPoint>, Box<dyn std::error::Error>> {
    let snapshots = j.array(parse_snapshot_point)?;
    if snapshots.windows(2).any(|pair| pair[1].t <= pair[0].t) {
        return Err("snapshots not strictly increasing".into());
    }
    Ok(snapshots)
}

/// Parse the root `power_domains` array.
pub fn parse_power_domains(
    j: &mut Json<'_>,
) -> Result<Vec<PowerDomainDecl>, Box<dyn std::error::Error>> {
    j.array(parse_power_domain)
}

fn parse_structure_v4(
    j: &mut Json<'_>,
    unknown: &mut bool,
) -> Result<StructureV4, Box<dyn std::error::Error>> {
    let mut snapshots: Vec<SnapshotPoint> = Vec::new();
    j.object(|k, j| {
        match k {
            "snapshots" => snapshots = parse_snapshots(j)?,
            _ => {
                *unknown = true;
                j.skip_value(16)?;
            }
        }
        Ok(())
    })?;
    Ok(StructureV4 { snapshots })
}

fn parse_crossing(j: &mut Json<'_>) -> Result<Crossing, Box<dyn std::error::Error>> {
    let (mut port, mut iso_en, mut clamp, mut dwell) = (None, None, None, None);
    j.object(|key, j| {
        match key {
            "port" => port = Some(j.string()?),
            "iso_en" => iso_en = Some(j.string()?),
            "clamp" => {
                let value = if j.rest().starts_with('"') {
                    j.string()?
                } else {
                    j.number()?.to_owned()
                };
                clamp = Some(match value.as_str() {
                    "0" => Clamp::Low,
                    "1" => Clamp::High,
                    "latch" => Clamp::Latch,
                    _ => return Err("clamp requires 0, 1 or latch".into()),
                });
            }
            "dwell_fs" => dwell = Some(j.number()?.parse::<u64>()?),
            _ => return Err(unknown_key().into()),
        }
        Ok(())
    })?;
    let port = port.ok_or("missing crossing port")?;
    if !is_identifier(&port) || iso_en.as_ref().is_some_and(|s| !is_identifier(s)) {
        return Err("invalid isolation port identifier".into());
    }
    if iso_en.is_some() != clamp.is_some() || (iso_en.is_none() && dwell.is_some()) {
        return Err(
            "isolation needs both iso_en and clamp, or only port for an unisolated crossing".into(),
        );
    }
    let dwell_fs = dwell.unwrap_or(0);
    if dwell_fs >= 1 << 53 {
        return Err("dwell_fs must be below 2^53".into());
    }
    Ok(Crossing {
        port,
        iso_en,
        clamp,
        dwell_fs,
    })
}

fn parse_power_domain(j: &mut Json<'_>) -> Result<PowerDomainDecl, Box<dyn std::error::Error>> {
    let mut rail: Option<String> = None;
    let mut isolation: Option<String> = None;
    let mut crossings = Vec::new();
    let mut hv: Option<f64> = None;
    let mut hi: Option<f64> = None;
    let mut four_state = false;
    j.object(|k, j| {
        match k {
            "rail" => rail = Some(j.string()?),
            "isolation" if j.rest().starts_with('[') => {
                crossings = j.array(parse_crossing)?;
                if crossings.is_empty() {
                    return Err("empty isolation list".into());
                }
            }
            "isolation" => isolation = Some(j.string()?),
            "hysteresis_v" => hv = Some(j.finite()?),
            "hysteresis_i" => hi = Some(j.finite()?),
            "four_state" => four_state = j.boolean()?,
            _ => return Err(unknown_key().into()),
        }
        Ok(())
    })?;
    let rail = rail.ok_or("missing power_domain.rail")?;
    if !is_identifier(&rail) {
        return Err("invalid power_domain.rail identifier".into());
    }
    if let Some(iso) = &isolation {
        if !is_identifier(iso) {
            return Err("invalid power_domain.isolation identifier".into());
        }
    }
    let hv = hv.unwrap_or(0.0);
    let hi = hi.unwrap_or(0.0);
    if !hv.is_finite() || hv < 0.0 {
        return Err("hysteresis_v must be finite non-negative".into());
    }
    if !hi.is_finite() || hi < 0.0 {
        return Err("hysteresis_i must be finite non-negative".into());
    }
    Ok(PowerDomainDecl {
        rail,
        isolation,
        crossings,
        hysteresis_v: hv,
        hysteresis_i: hi,
        four_state,
    })
}

fn parse_v4(src: &str) -> ParseResult<MapV4> {
    let mut j = Json::new(src, "map");
    let mut structure = StructureV4::default();
    let mut power_domains: Vec<PowerDomainDecl> = Vec::new();
    let mut unknown = false;
    let outcome = j.object(|k, j| {
        match k {
            "schema_version" => {
                j.skip_value(4)?;
            }
            "structure" => {
                structure = parse_structure_v4(j, &mut unknown)?;
            }
            "power_domains" => power_domains = parse_power_domains(j)?,
            _ => {
                unknown = true;
                j.skip_value(16)?;
            }
        }
        Ok(())
    });
    if unknown {
        return Err(unknown_key());
    }
    outcome.map_err(|e| {
        e.downcast::<ParseError>()
            .map_or_else(|_| invalid(), |e| *e)
    })?;
    Ok(MapV4 {
        schema_version: 4,
        structure,
        power_domains,
    })
}

pub fn check_backend_capabilities(schema: &MapV4, caps: &Capabilities) -> Option<&'static str> {
    if !schema.structure.snapshots.is_empty() && !caps.snapshots {
        return Some(REASON_BACKEND_UNSUPPORTED);
    }
    if schema
        .power_domains
        .iter()
        .any(PowerDomainDecl::requires_four_state)
        && !caps.four_state_power
    {
        return Some(REASON_BACKEND_LACKS_4STATE_POWER);
    }
    None
}
