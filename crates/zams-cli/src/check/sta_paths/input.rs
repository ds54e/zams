//! Strictly consume the frozen OpenSTA observations. No delay propagation.
use super::*;
use zams_cli::cosim_config::reader::Json;

type Fields<'a> = BTreeMap<String, &'a str>;
fn fields<'a>(j: &mut Json<'a>) -> Result<Fields<'a>> {
    let mut map = Fields::new();
    j.object(|key, j| {
        let start = j.rest();
        j.skip_value(12)?;
        map.insert(key.into(), start[..start.len() - j.rest().len()].trim());
        Ok(())
    })?;
    Ok(map)
}
fn get<'a>(map: &Fields<'a>, key: &str) -> Result<Json<'a>> {
    Ok(Json::new(
        map.get(key)
            .ok_or_else(|| format!("missing OpenSTA field {key}"))?,
        "OpenSTA",
    ))
}
fn strings(j: &mut Json<'_>) -> Result<BTreeMap<String, String>> {
    let mut m = BTreeMap::new();
    j.object(|k, j| {
        m.insert(k.into(), j.string()?);
        Ok(())
    })?;
    Ok(m)
}

// Treat comments as token separators while preserving quoted Liberty values.
fn liberty_without_comments(text: &str) -> Result<String> {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    let mut quoted = false;
    while let Some(c) = chars.next() {
        match c {
            '"' => quoted = !quoted,
            '\\' if quoted => {
                out.push(c);
                out.push(chars.next().ok_or("unfinished Liberty escape")?);
                continue;
            }
            '/' if !quoted && chars.next_if_eq(&'/').is_some() => {
                chars.find(|&c| c == '\n');
                out.push(' ');
                continue;
            }
            '/' if !quoted && chars.next_if_eq(&'*').is_some() => {
                loop {
                    let c = chars.next().ok_or("unterminated Liberty comment")?;
                    if c == '*' && chars.next_if_eq(&'/').is_some() {
                        break;
                    }
                }
                out.push(' ');
                continue;
            }
            _ => {}
        }
        out.push(c);
    }
    Ok(out)
}

pub enum Activity {
    Data,
    Clock(f64),
    Unknown,
}
pub struct Pin {
    pub name: String,
    pub cell: String,
    pub net: String,
    pub driver: bool,
    pub constant: Option<bool>,
    pub cap: f64,
    pub activity: Activity,
    pub related_launch_clocks: Vec<String>,
    pub windows: [Vec<f64>; 2],
}
pub struct Point {
    pub pin: String,
    pub net: String,
    pub cell: String,
    pub rise: bool,
    pub arrival: f64,
    pub slew: f64,
    pub load: f64,
}
impl Point {
    pub fn cell_arc<'a>(&'a self, to: &'a Self) -> Result<(&'a str, &'a str, &'a str)> {
        let (inst, input) = self.pin.rsplit_once('/').ok_or("expected instance input")?;
        let (other, output) = to.pin.rsplit_once('/').ok_or("expected instance output")?;
        if inst != other || self.cell != to.cell {
            return Err("invalid cell arc".into());
        }
        Ok((inst, input, output))
    }
}
pub struct TimingPath {
    pub endpoint: String,
    pub required: f64,
    pub window_origin: f64,
    pub launch_clock: String,
    pub launch_period: f64,
    pub points: Vec<Point>,
}
pub struct Dump {
    pub top: String,
    pub setup: bool,
    pub section: String,
    pub files: BTreeMap<String, PathBuf>,
    pub hashes: BTreeMap<String, String>,
    pub corner: BTreeMap<String, f64>,
    pub launch_data: BTreeMap<String, String>,
    pub pins: BTreeMap<String, Pin>,
    pub paths: Vec<TimingPath>,
    pub unannotated: usize,
}

impl Dump {
    pub fn parse(text: &str, base: &Path) -> Result<Self> {
        let mut j = Json::new(text, "OpenSTA dump");
        let f = fields(&mut j)?;
        if !j.rest().is_empty()
            || get(&f, "schema")?.string()? != "opensta.paths/1"
            || get(&f, "sta_version")?.string()? != "3.1.0"
        {
            return Err("expected opensta.paths/1 from OpenSTA 3.1.0".into());
        }
        // Earlier setup dumps stored the maximum slew in driver windows.
        if f.get("window_version").copied() != Some("2") {
            return Err("expected driver window version 2, rerun dump_paths.tcl".into());
        }
        let setup = match get(&f, "mode")?.string()?.as_str() {
            "max" => true,
            "min" => false,
            _ => return Err("expected min or max".into()),
        };
        let files = strings(&mut get(&f, "files")?)?
            .into_iter()
            .map(|(k, v)| (k, base.join(v)))
            .collect();
        let mut corner = BTreeMap::new();
        get(&f, "corner")?.object(|k, j| {
            corner.insert(k.into(), j.finite()?);
            Ok(())
        })?;
        let mut pins = BTreeMap::new();
        get(&f, "pins")?.array(|j| {
            let p = fields(j)?;
            let name = get(&p, "pin")?.string()?;
            let driver = match get(&p, "driver")?.number()? {
                "0" => false,
                "1" => true,
                _ => return Err("invalid pin direction".into()),
            };
            let window = |edge| {
                if driver {
                    get(&p, edge)?.array(|j| j.finite())
                } else {
                    Ok(vec![])
                }
            };
            let pin = Pin {
                name: name.clone(),
                net: get(&p, "net")?.string()?.to_ascii_lowercase(),
                cell: get(&p, "cell")?.string()?,
                driver,
                constant: match p.get("constant").copied() {
                    None => None,
                    Some("0") if driver => Some(false),
                    Some("1") if driver => Some(true),
                    _ => return Err(format!("invalid logic constant on {name}").into()),
                },
                cap: get(&p, "cap")?.nonnegative()?,
                activity: match p.get("clock_period") {
                    Some(&"null") => Activity::Data,
                    Some(_) => Activity::Clock(get(&p, "clock_period")?.finite()?),
                    None => Activity::Unknown,
                },
                related_launch_clocks: if p.contains_key("related_launch_clocks") {
                    get(&p, "related_launch_clocks")?.array(|j| j.string())?
                } else {
                    Vec::new()
                },
                windows: [window("fall")?, window("rise")?],
            };
            if pins.insert(name, pin).is_some() {
                return Err("duplicate STA pin".into());
            }
            Ok(())
        })?;
        let paths = get(&f, "paths")?.array(|j| {
            let p = fields(j)?;
            let points = get(&p, "points")?.array(|j| {
                let pt = fields(j)?;
                Ok(Point {
                    pin: get(&pt, "pin")?.string()?,
                    net: get(&pt, "net")?.string()?.to_ascii_lowercase(),
                    cell: get(&pt, "cell")?.string()?,
                    rise: match get(&pt, "edge")?.string()?.as_str() {
                        "rise" => true,
                        "fall" => false,
                        _ => return Err("expected rise or fall".into()),
                    },
                    arrival: get(&pt, "arrival")?.finite()?,
                    slew: get(&pt, "slew")?.nonnegative()?,
                    load: get(&pt, "load")?.nonnegative()?,
                })
            })?;
            Ok(TimingPath {
                endpoint: get(&p, "endpoint")?.string()?,
                window_origin: get(&p, "window_origin")?.finite()?,
                launch_clock: if p.contains_key("launch_clock") {
                    get(&p, "launch_clock")?.string()?
                } else {
                    String::new()
                },
                launch_period: if p.contains_key("launch_period") {
                    get(&p, "launch_period")?.finite()?
                } else {
                    0.
                },
                required: get(&p, "required")?.finite()?,
                points,
            })
        })?;
        Ok(Self {
            top: get(&f, "top")?.string()?,
            section: get(&f, "section")?.string()?,
            files,
            hashes: strings(&mut get(&f, "hashes")?)?,
            corner,
            launch_data: strings(&mut get(&f, "launch_data")?)?,
            pins,
            paths,
            setup,
            unannotated: get(&f, "unannotated")?.number()?.parse()?,
        })
    }

    pub fn validate(&self, min: usize) -> Result<power::Power> {
        let distinct: BTreeSet<_> = self.paths.iter().map(|p| &p.endpoint).collect();
        if distinct.len() < min {
            return Err(
                format!("only {} distinct endpoints, minimum {min}", distinct.len()).into(),
            );
        }
        if self.unannotated != 0 {
            return Err(format!("{} unannotated drivers", self.unannotated).into());
        }
        for key in [
            "sta", "dump", "liberty", "cells", "models", "verilog", "sdc", "spef",
        ] {
            if !self.files.contains_key(key) {
                return Err(format!("missing input {key}").into());
            }
        }
        for (key, file) in &self.files {
            if self.hashes.get(key) != Some(&file_digest(file)?) {
                return Err(format!("SHA-256 mismatch for {key}").into());
            }
        }
        if self.hashes.len() != self.files.len()
            || self.hashes["dump"]
                != digest(include_bytes!("../../../../../scripts/dump_paths.tcl"))
        {
            return Err("unexpected dump script or input hashes".into());
        }
        let lib = liberty_without_comments(&read_regular_string(&self.files["liberty"])?)?;
        let attr = |name: &str| -> Result<f64> {
            let value = *self
                .corner
                .get(name)
                .ok_or_else(|| format!("missing Liberty {name}"))?;
            let from_file = lib.match_indices(name).find_map(|(i, _)| {
                if lib[..i].ends_with(|c: char| c.is_alphanumeric() || c == '_') {
                    return None;
                }
                lib[i + name.len()..]
                    .trim_start()
                    .strip_prefix(':')?
                    .trim_start()
                    .split([';', ' ', '\n', '\t'])
                    .next()?
                    .trim_matches('"')
                    .parse::<f64>()
                    .ok()
            });
            if from_file != Some(value) {
                return Err(format!("wrong Liberty corner: {name}").into());
            }
            Ok(value)
        };
        if attr("nom_voltage")? <= 0.
            || attr("nom_temperature")? <= -273.15
            || attr("slew_derate_from_library")? <= 0.
        {
            return Err("invalid corner".into());
        }
        for edge in ["rise", "fall"] {
            let pct = |name| attr(&format!("{name}_threshold_pct_{edge}"));
            let (lo, hi) = (pct("slew_lower")?, pct("slew_upper")?);
            if !(0. <= lo && lo < hi && hi <= 100.)
                || [pct("input")?, pct("output")?]
                    .iter()
                    .any(|&v| v <= 0. || v >= 100.)
            {
                return Err("invalid Liberty thresholds".into());
            }
        }
        if !self
            .section
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_')
            || self.section.is_empty()
        {
            return Err("invalid model section".into());
        }
        power::Power::parse(&lib)
    }
    pub fn vdd(&self) -> f64 {
        self.corner["nom_voltage"]
    }
    pub fn threshold(&self, kind: &str, rise: bool) -> f64 {
        let edge = if rise { "rise" } else { "fall" };
        self.corner[&format!("{kind}_threshold_pct_{edge}")] / 100.
    }
    pub fn ramp(&self, slew: f64, rise: bool) -> f64 {
        // OpenSTA reports an ideal input edge as zero. Give both SPICE
        // solvers distinct PWL knots while keeping the threshold crossing fixed.
        if slew == 0. {
            return 1e-15;
        }
        slew * self.corner["slew_derate_from_library"]
            / (self.threshold("slew_upper", rise) - self.threshold("slew_lower", rise))
    }
}
