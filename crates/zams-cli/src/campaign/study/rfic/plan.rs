//! Strict schema for nominal RF measurements at named SPICE corners.
use super::*;

pub(super) struct Plan {
    pub tests: Vec<Bench>,
    pub corners: Vec<Bias>,
    pub osdi: Vec<String>,
}

#[derive(Default)]
pub(super) struct Bias {
    pub name: String,
    pub include: Option<String>,
    pub temp: Option<f64>,
    pub set: BTreeMap<String, f64>,
}

pub(super) struct Bench {
    pub name: String,
    pub netlist: String,
    pub rs: Option<f64>,
    pub rl: Option<f64>,
    pub mode: Mode,
    pub limits: BTreeMap<String, f64>,
}

pub(super) enum Mode {
    Lna(Vec<f64>),
    Linearity {
        f1: f64,
        harmonics: Option<usize>,
        samples: usize,
        p1db: bool,
        f2: Option<f64>,
        sweep: [f64; 3],
    },
    Pa {
        f1: f64,
        harmonics: usize,
        pin: f64,
        supply: String,
        loads: Loads,
        harmonic_loads: Option<String>,
    },
}

pub(super) enum Loads {
    Gamma(Vec<Z>),
    Ohms(Vec<Z>),
}

impl Mode {
    pub fn kind(&self) -> &'static str {
        match self {
            Self::Lna(_) => "lna",
            Self::Linearity { .. } => "linearity",
            Self::Pa { .. } => "pa",
        }
    }

    pub fn columns(&self) -> Vec<&'static str> {
        match self {
            Self::Lna(_) => vec![
                "frequency_hz",
                "gain_db",
                "nf_db",
                "nfmin_db",
                "k",
                "b1f",
                "delta_mag",
                "mu",
                "mu_prime",
                "stable",
            ],
            Self::Linearity { p1db, f2, .. } => {
                let mut columns = vec!["f1_hz", "gain_db"];
                if *p1db {
                    columns.extend(["input_p1db_dbm", "output_p1db_dbm"]);
                }
                if f2.is_some() {
                    columns.extend(["f2_hz", "iip3_dbm", "oip3_dbm"]);
                }
                columns
            }
            Self::Pa { .. } => vec![
                "f1_hz",
                "pin_dbm",
                "gamma_re",
                "gamma_im",
                "load_r_ohm",
                "load_x_ohm",
                "p_out_w",
                "p_in_w",
                "p_avail_w",
                "p_dc_w",
                "p_supply_w",
                "pout_dbm",
                "gain_db",
                "pae_pct",
                "pae_available_pct",
                "efficiency_pct",
            ],
        }
    }

    fn points(&self) -> usize {
        match self {
            Self::Lna(grid) => grid.len(),
            Self::Linearity {
                sweep: [lo, hi, step],
                ..
            } => crate::limits::linear(*lo, *hi, *step).saturating_add(1),
            Self::Pa {
                loads: Loads::Gamma(v) | Loads::Ohms(v),
                ..
            } => v.len(),
        }
    }
}

fn label(j: &mut Json) -> Result<String> {
    let name = j.string()?;
    if name.trim().is_empty() || name.chars().any(char::is_control) {
        return Err(format!("invalid RFIC string at {}", j.pointer()).into());
    }
    Ok(name)
}

fn positive(j: &mut Json) -> Result<f64> {
    let x = value(j)?;
    if x <= 0. || !x.is_normal() || !x.recip().is_finite() {
        return Err(format!("expected positive RFIC value at {}", j.pointer()).into());
    }
    Ok(x)
}

fn bias(j: &mut Json) -> Result<Bias> {
    let mut b = Bias::default();
    j.object(|key, j| {
        match key {
            "name" => b.name = label(j)?,
            "include" => b.include = Some(label(j)?),
            "temp_c" => b.temp = Some(j.finite()?),
            "set" => j.object(|k, j| {
                let name = k.to_ascii_lowercase();
                if !crate::front::parameters::ordinary_parameter(&name)
                    || b.set.insert(name, value(j)?).is_some()
                {
                    return Err(format!("invalid or duplicate corner parameter {k}").into());
                }
                Ok(())
            })?,
            _ => return Err(format!("unknown RFIC corner field {key}").into()),
        }
        Ok(())
    })?;
    if b.name.is_empty() || b.temp.is_some_and(|t| t <= -273.15) {
        return Err("RFIC corner requires name and temperature above absolute zero".into());
    }
    Ok(b)
}

fn loads(j: &mut Json, ohms: bool) -> Result<Loads> {
    let points = j.array(|j| {
        let pair = j.array(value)?;
        let &[re, im] = pair.as_slice() else {
            return Err("RFIC loads require [real, imaginary] pairs".into());
        };
        let z = Z::new(re, im);
        if (ohms && re <= 0.) || (!ohms && z.abs() >= 1.) {
            return Err("require positive load resistance or |Gamma| < 1".into());
        }
        Ok(z)
    })?;
    if points.is_empty() {
        return Err("empty RFIC load sweep".into());
    }
    Ok(if ohms {
        Loads::Ohms(points)
    } else {
        Loads::Gamma(points)
    })
}

fn bench(j: &mut Json) -> Result<Bench> {
    let (mut name, mut netlist, mut kind) = (String::new(), String::new(), String::new());
    let (mut rs, mut rl, mut f1, mut harmonics) = (None, None, None, None);
    let (mut grid, mut engine, mut samples) = (None, None, None);
    let (mut p1db, mut f2, mut start, mut stop, mut step) = (None, None, None, None, None);
    let (mut pin, mut supply, mut load, mut harmonic_loads) = (None, None, None, None);
    let mut limits = BTreeMap::new();
    j.object(|key, j| {
        match key {
            "name" => name = label(j)?,
            "netlist" => netlist = label(j)?,
            "kind" => kind = label(j)?,
            "rs_ohm" => rs = Some(positive(j)?),
            "rl_ohm" => rl = Some(positive(j)?),
            "frequencies_hz" => grid = Some(j.array(positive)?),
            "f1_hz" => f1 = Some(positive(j)?),
            "engine" => engine = Some(label(j)?),
            "samples" => samples = Some(j.number()?.parse::<usize>()?),
            "harmonics" => harmonics = Some(j.number()?.parse::<usize>()?),
            "p1db" => p1db = Some(j.boolean()?),
            "f2_hz" => f2 = Some(positive(j)?),
            "start_dbm" => start = Some(j.finite()?),
            "stop_dbm" => stop = Some(j.finite()?),
            "step_db" => step = Some(positive(j)?),
            "pin_dbm" => pin = Some(j.finite()?),
            "supply" => supply = Some(label(j)?),
            "gamma" | "loads_ohm" => {
                if load.is_some() {
                    return Err("choose gamma or loads_ohm".into());
                }
                load = Some(loads(j, key == "loads_ohm")?);
            }
            "harmonic_loads" => harmonic_loads = Some(label(j)?),
            "limits" => j.object(|metric, j| {
                limits.insert(metric.to_owned(), value(j)?);
                Ok(())
            })?,
            _ => return Err(format!("unknown RFIC test field {key}").into()),
        }
        Ok(())
    })?;
    if name.is_empty() || netlist.is_empty() {
        return Err("RFIC test requires name and netlist".into());
    }
    let linear = samples.is_some()
        || engine.is_some()
        || p1db.is_some()
        || [f2, start, stop, step].iter().any(Option::is_some);
    let pa = pin.is_some() || supply.is_some() || load.is_some() || harmonic_loads.is_some();
    let carrier = || f1.ok_or("RFIC power sweep requires f1_hz");
    let hb = |f: f64| -> Result<usize> {
        let k = harmonics.unwrap_or(9);
        if !(1..=31).contains(&k) || !(f * k as f64).is_finite() {
            return Err("require 1..31 harmonics and finite HB frequencies".into());
        }
        Ok(k)
    };
    let mode = match kind.as_str() {
        "lna" if !linear && !pa && f1.is_none() && harmonics.is_none() => Mode::Lna(
            grid.filter(|v| !v.is_empty())
                .ok_or("lna requires frequencies_hz")?,
        ),
        "linearity" if !pa && grid.is_none() => {
            let f1 = carrier()?;
            let (harmonics, samples) = match engine.as_deref().unwrap_or("hb") {
                "hb" if samples.is_none() => (Some(hb(f1)?), 64),
                "shooting" if harmonics.is_none() => (None, samples.unwrap_or(64)),
                _ => {
                    return Err(
                        "linearity requires engine hb with harmonics or shooting with samples"
                            .into(),
                    )
                }
            };
            if !(20..=65536).contains(&samples) {
                return Err("shooting samples must be in 20..65536".into());
            }
            let p1db = p1db.unwrap_or(false);
            if !p1db && f2.is_none() {
                return Err("linearity requires p1db:true or f2_hz".into());
            }
            large_signal::validate_tones(f1, f2, harmonics.is_none())?;
            if f2.is_some() && harmonics == Some(1) {
                return Err("HB IP3 requires at least two harmonics".into());
            }
            let (lo, hi, delta) = (
                start.unwrap_or(-50.),
                stop.unwrap_or(20.),
                step.unwrap_or(3.),
            );
            if hi <= lo || lo + delta <= lo {
                return Err("require increasing dBm sweep".into());
            }
            Mode::Linearity {
                f1,
                harmonics,
                samples,
                p1db,
                f2,
                sweep: [lo, hi, delta],
            }
        }
        "pa" if !linear && grid.is_none() => {
            let f1 = carrier()?;
            let harmonics = hb(f1)?;
            if matches!(load, Some(Loads::Ohms(_))) && harmonic_loads.is_some() {
                return Err("loads_ohm defines its own harmonic loads".into());
            }
            Mode::Pa {
                f1,
                harmonics,
                pin: pin.ok_or("pa requires pin_dbm")?,
                supply: supply.ok_or("pa requires a collector or drain supply")?,
                loads: load.unwrap_or_else(|| Loads::Gamma(vec![Z::default()])),
                harmonic_loads,
            }
        }
        _ => {
            return Err(format!("invalid kind or incompatible RFIC fields for test {name}").into())
        }
    };
    let columns = mode.columns();
    for (key, &bound) in &limits {
        let metric = key
            .strip_prefix("min_")
            .or_else(|| key.strip_prefix("max_"))
            .ok_or("RFIC limits require min_ or max_")?;
        if !columns.contains(&metric)
            || metric.ends_with("_hz")
            || matches!(
                metric,
                "pin_dbm" | "gamma_re" | "gamma_im" | "load_r_ohm" | "load_x_ohm"
            )
        {
            return Err(format!("unknown or unavailable {kind} limit {key}").into());
        }
        if key.starts_with("min_")
            && limits
                .get(&format!("max_{metric}"))
                .is_some_and(|m| *m < bound)
        {
            return Err(format!("inverted limits for {metric}").into());
        }
    }
    Ok(Bench {
        name,
        netlist,
        mode,
        rs,
        rl,
        limits,
    })
}

pub(super) fn parse(text: &str) -> Result<Plan> {
    let mut j = Json::new(text, "RFIC plan");
    let (mut schema, mut tests, mut osdi) = (String::new(), Vec::new(), Vec::new());
    let mut corners = vec![Bias {
        name: "nominal".into(),
        ..Bias::default()
    }];
    j.object(|key, j| {
        match key {
            "schema" => schema = j.string()?,
            "tests" => tests = j.array(bench)?,
            "corners" => corners = j.array(bias)?,
            "osdi" => osdi = j.array(label)?,
            _ => return Err(format!("unknown RFIC field {key}").into()),
        }
        Ok(())
    })?;
    if schema != "zams.rfic/1" || !j.rest().is_empty() || tests.is_empty() || corners.is_empty() {
        return Err("expected zams.rfic/1 with nonempty tests and corners".into());
    }
    let mut names = BTreeSet::new();
    for b in &corners {
        if !names.insert(&b.name) {
            return Err(format!("duplicate RFIC corner {}", b.name).into());
        }
    }
    names.clear();
    let mut count = 0usize;
    for t in &tests {
        if !names.insert(&t.name) {
            return Err(format!("duplicate RFIC test {}", t.name).into());
        }
        count = count.saturating_add(t.mode.points());
    }
    crate::limits::points("RFIC study", count.saturating_mul(corners.len()))?;
    Ok(Plan {
        tests,
        corners,
        osdi,
    })
}
