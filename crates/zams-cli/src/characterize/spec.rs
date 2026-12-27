use super::{
    cells::{cell, Cell},
    macro_cell::MacroSpec,
    Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};

#[derive(Clone)]
pub(super) struct Corner {
    pub name: String,
    pub vdd: f64,
    pub temp_c: f64,
    pub model: Option<PathBuf>,
    pub section: Option<String>,
}

pub(super) fn identifier(name: &str) -> Result<()> {
    zams_cli::cosim_config::reader::identifier(name)?;
    if name.contains('$') {
        return Err(format!("invalid Liberty identifier {name}").into());
    }
    Ok(())
}

impl Corner {
    fn parse(mut fields: BTreeMap<&str, &str>, dir: &Path) -> Result<Self> {
        let name = string(fields.remove("name").ok_or("missing corner name")?)?;
        identifier(name)?;
        let vdd = number(fields.remove("vdd").ok_or("missing corner vdd")?)?;
        let temp_c = number(fields.remove("temp_c").ok_or("missing corner temp_c")?)?;
        let model = fields
            .remove("model")
            .map(string)
            .transpose()?
            .map(|p| dir.join(p));
        let section = fields.remove("section").map(string).transpose()?;
        if let Some(section) = section {
            identifier(section)?;
            if model.is_none() {
                return Err("corner section requires a model file".into());
            }
        }
        if let Some(k) = fields.keys().next() {
            return Err(format!("unsupported corner field {k}").into());
        }
        if !(0.1..=10.).contains(&vdd) || temp_c <= -273.15 {
            return Err(format!("invalid voltage or temperature for corner {name}").into());
        }
        Ok(Self {
            name: name.into(),
            vdd,
            temp_c,
            model,
            section: section.map(str::to_owned),
        })
    }
}

#[derive(Clone)]
pub struct Spec {
    pub cells: Vec<Cell>,
    pub(super) subckts: Vec<String>,
    pub(super) corners: Vec<Corner>,
    pub(super) corner: Option<Corner>,
    pub(super) mac: Option<MacroSpec>,
    pub max_leakage: Option<f64>,
    pub max_hidden: Option<f64>,
    pub min_slack: Option<f64>,
    pub deck: Option<PathBuf>,
    pub slews: Vec<f64>,
    pub loads: Vec<f64>,
    pub bias: Option<Vec<f64>>,
    pub rails: [f64; 3],
    pub lo: f64,
    pub hi: f64,
    pub derate: f64,
    pub comp: f64,
    pub settle: f64,
    pub step: f64,
    pub threads: usize,
    pub cold: bool,
    pub audit: bool,
}

pub(super) fn string(s: &str) -> Result<&str> {
    s.strip_prefix('"')
        .and_then(|v| v.strip_suffix('"'))
        .filter(|v| !v.is_empty() && !v.contains(['"', '\\']))
        .ok_or_else(|| format!("expected simple quoted string, got {s}").into())
}

pub(super) fn list(s: &str) -> Result<Vec<&str>> {
    let v = s
        .strip_prefix('[')
        .and_then(|v| v.strip_suffix(']'))
        .ok_or("expected array")?;
    Ok(v.trim_end()
        .trim_end_matches(',')
        .split(',')
        .map(str::trim)
        .collect())
}

pub(super) fn number(s: &str) -> Result<f64> {
    let n: f64 = s.parse()?;
    if !n.is_finite() {
        return Err("non-finite characterization parameter".into());
    }
    Ok(n)
}

fn grid(s: &str, unit: f64, min: f64) -> Result<Vec<f64>> {
    let mut v = vec![];
    for token in list(s)? {
        let n = number(token)?;
        if !(min..=1e5).contains(&n) || v.len() >= 128 || v.contains(&(n * unit)) {
            return Err(format!("invalid or duplicate grid point {token}").into());
        }
        v.push(n * unit);
    }
    Ok(v)
}

impl Spec {
    pub(super) fn temperature(&self, deck: Option<&crate::deck::LoadedDeck>) -> Result<f64> {
        if let Some(corner) = &self.corner {
            return Ok(corner.temp_c);
        }
        deck.and_then(|d| d.options.get("temp"))
            .map_or(Ok(27.), |t| crate::expr::scalar(t))
    }

    // Deliberately small TOML subset. Reject unsupported fields so a
    // misspelled parameter cannot silently select a default corner.
    pub fn parse(text: &str, path: &Path, ibis: bool) -> Result<Self> {
        let mut fields = BTreeMap::new();
        let mut section = None;
        let mut points = Vec::new();
        for (_, line) in crate::config_lines(text) {
            if line == "[macro]" && section.is_none() && !ibis && points.is_empty() {
                section = Some(BTreeMap::new());
                continue;
            }
            if line == "[[corners]]" && section.is_none() && !ibis {
                points.push(BTreeMap::new());
                continue;
            }
            let (k, v) = line.split_once('=').ok_or("expected key = value")?;
            if section
                .as_mut()
                .or_else(|| points.last_mut())
                .unwrap_or(&mut fields)
                .insert(k.trim(), v.trim())
                .is_some()
            {
                return Err(format!("duplicate field {k}").into());
            }
        }
        let mac = section.map(MacroSpec::parse).transpose()?;
        let dir = path.parent().unwrap_or(Path::new("."));
        let mut seen = BTreeSet::new();
        let mut corners = Vec::new();
        for point in points {
            let corner = Corner::parse(point, dir)?;
            if !seen.insert(corner.name.to_ascii_lowercase()) {
                return Err(format!("duplicate corner {}", corner.name).into());
            }
            corners.push(corner);
        }
        let deck = fields
            .remove("netlist")
            .map(string)
            .transpose()?
            .map(|p| dir.join(p));
        if deck.is_none() && corners.iter().any(|c| c.model.is_some()) {
            return Err("corner model requires a netlist".into());
        }
        let max_leakage = fields.remove("max_leakage_w").map(number).transpose()?;
        let max_hidden = fields.remove("max_hidden_j").map(number).transpose()?;
        let min_slack = fields.remove("min_slack_ps").map(number).transpose()?;
        if ibis && (max_leakage.is_some() || max_hidden.is_some() || min_slack.is_some()) {
            return Err("power and STA limits require --liberty".into());
        }
        let explicit = fields.contains_key("subckt") || fields.contains_key("subckts");
        if explicit && (ibis || mac.is_some() || deck.is_none()) {
            return Err("subckt selection requires --liberty and a netlist".into());
        }
        let mut names = if mac.is_some() {
            vec![]
        } else if let Some(v) = fields.remove(if explicit { "subckts" } else { "cells" }) {
            list(v)?
        } else {
            vec![fields
                .remove(if explicit { "subckt" } else { "cell" })
                .unwrap_or(if ibis { "\"PAD\"" } else { "\"INV\"" })]
        };
        names.sort();
        let mut cells = vec![];
        let mut subckts = vec![];
        let extract = !ibis && deck.is_some() && (explicit || names.len() > 1);
        seen.clear();
        for name in names {
            let name = string(name)?;
            if !seen.insert(name.to_ascii_lowercase()) {
                return Err("duplicate cell".into());
            }
            if extract || !ibis && deck.is_some() && cell(name).is_none() {
                identifier(name)?;
                subckts.push(name.to_owned());
            } else {
                cells.push(cell(name).ok_or_else(|| format!("unknown cell {name}"))?);
            }
        }
        if mac.is_some() && deck.is_none() || ibis && deck.is_some() && cells.len() != 1 {
            return Err("netlist requires one cell".into());
        }
        let v = if let Some(m) = &mac {
            m.nominal()
        } else if let Some(c) = corners.first() {
            if fields.contains_key("vdd") {
                return Err("specify vdd inside each [[corners]] entry".into());
            }
            c.vdd
        } else {
            number(fields.remove("vdd").unwrap_or("1.0"))?
        };
        let mut rails = [v; 3];
        let mut comp = 0.;
        let mut bias = None;
        let loads = if ibis {
            if cells[0].name != "PAD" || cells.len() != 1 {
                return Err("IBIS requires PAD".into());
            }
            rails[1] = fields
                .remove("vdd_min")
                .map(number)
                .transpose()?
                .unwrap_or(v * 0.9);
            rails[2] = fields
                .remove("vdd_max")
                .map(number)
                .transpose()?
                .unwrap_or(v * 1.1);
            if let Some(axis) = fields.remove("bias_v") {
                let points = grid(axis, 1., -1e5)?;
                if points.len() > 100 {
                    return Err("IBIS permits at most 100 bias rows".into());
                }
                bias = Some(points);
            }
            comp = number(fields.remove("c_comp_pf").unwrap_or("1.0"))? * 1e-12;
            vec![]
        } else {
            grid(fields.remove("loads_ff").unwrap_or("[5,15,30]"), 1e-15, 0.)?
        };
        let slews = grid(
            fields
                .remove("slews_ps")
                .unwrap_or(if ibis { "[40]" } else { "[20,40]" }),
            1e-12,
            0.1,
        )?;
        let lo = number(fields.remove("lo").unwrap_or("0.2"))?;
        let hi = number(fields.remove("hi").unwrap_or("0.8"))?;
        let derate = number(fields.remove("derate").unwrap_or("1"))?;
        let step = number(fields.remove("max_step_ps").unwrap_or("1"))? * 1e-12;
        let settle = number(fields.remove("settle_ps").unwrap_or("600"))? * 1e-12;
        if let Some(k) = fields.keys().next() {
            return Err(format!("unsupported characterization field {k}").into());
        }
        if !(0. < lo
            && lo < 0.5
            && hi > 0.5
            && hi < 1.
            && derate > 0.
            && step > 0.
            && settle > step
            && settle / step < 1e6
            && rails.iter().all(|v| (0.1..=10.).contains(v))
            && rails[1] <= v
            && rails[2] >= v
            && (!ibis || (slews.len() == 1 && comp > 0.)))
        {
            return Err("invalid thresholds, time grid or corner values".into());
        }
        let spec = Self {
            cells,
            subckts,
            corners,
            corner: None,
            mac,
            max_leakage,
            max_hidden,
            min_slack,
            deck,
            loads,
            slews,
            lo,
            hi,
            derate,
            bias,
            rails,
            comp,
            step,
            settle,
            threads: 1,
            cold: false,
            audit: false,
        };
        if spec
            .slews
            .iter()
            .any(|&s| !(1e-15..=1e-7).contains(&spec.ramp(s)))
        {
            return Err("ramp outside 1 fs..100 ns".into());
        }
        Ok(spec)
    }
    pub fn ramp(&self, s: f64) -> f64 {
        s * self.derate / (self.hi - self.lo)
    }
}
