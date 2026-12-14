//! RF deck data after lexical parameter and terminal binding.
use crate::{front::tokens, Result};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{AcScale, AcSweep, CircuitBuilder};

pub struct Port {
    pub name: String,
    pub pins: [String; 2],
    pub number: Option<usize>,
    pub z0: f64,
    pub dc: f64,
}

pub fn flicker_switch(s: &str) -> Result<bool> {
    match s.to_ascii_lowercase().as_str() {
        "yes" | "1" | "on" => Ok(true),
        "no" | "0" | "off" => Ok(false),
        _ => Err("flicker requires yes or no".into()),
    }
}

pub struct HbReadout {
    pub flicker: Option<bool>,
    pub sweep: AcSweep,
    pub probe: Option<String>,
    pub source: Option<String>,
    pub reference: Option<i32>,
    pub limit: Option<usize>,
    pub limit2: Option<usize>,
    pub reference2: Option<i32>,
}

pub struct EnvelopeCard {
    pub grid: (f64, usize),
    pub stop: f64,
    pub step: Option<f64>,
    pub min_step: Option<f64>,
    pub max_step: Option<f64>,
    pub atol: Option<f64>,
    pub rtol: Option<f64>,
}

pub fn carrier_grid(fund: f64, harmonics: f64) -> Result<(f64, usize)> {
    let k = positive_integer(harmonics)?;
    if !fund.is_finite() || fund <= 0. || k > 31 {
        return Err("HB requires a finite positive fundamental and 1 through 31 harmonics".into());
    }
    Ok((fund, k))
}

#[derive(Default)]
pub struct Deck {
    pub ports: Vec<Port>,
    pub lines: Vec<crate::mtline::Line>,
    /// Replace the second analyzed port with the HB solver's DC-blocked load.
    pub load_pull: bool,
    pub native_line_meters: bool,
    /// Elaborated voltage source names reserved for native line noise measurements.
    pub line_meter_sources: BTreeSet<String>,
    pub mixed_mode: bool,
    pub nports: Vec<crate::touchstone::Instance>,
    pub sweep: Option<AcSweep>,
    pub hb: Option<(f64, usize)>,
    pub envlp: Option<EnvelopeCard>,
    pub match_harmonics: Vec<usize>,
    pub hb_autonomous: bool,
    pub fund2: Option<f64>,
    pub harmonics2: Option<usize>,
    pub osc_probe: Option<String>,
    pub hbac: Option<AcSweep>,
    pub hb_outputs: BTreeMap<String, (Option<String>, Option<String>)>,
    pub hb_readouts: BTreeMap<String, HbReadout>,
    pub max_sideband: Option<usize>,
    pub pac_sources: BTreeMap<String, zams_solve::Complex64>,
    pub pz: Option<crate::analysis::pz::Card>,
    pub xf: Option<([String; 2], AcSweep)>,
    pub noise: Option<bool>,
    pub selection: Vec<String>,
}

impl Deck {
    pub fn analyzed_ports(&self) -> &[Port] {
        let n = if self.selection.is_empty() {
            self.ports.len()
        } else {
            self.selection.len()
        };
        &self.ports[..n]
    }

    pub fn set_hb(&mut self, grid: Option<(f64, f64)>, autonomous: bool) -> Result<()> {
        if self.hb.is_some() || self.hb_autonomous {
            return Err("multiple HB analysis cards".into());
        }
        if let Some((fund, harmonics)) = grid {
            self.hb = Some(carrier_grid(fund, harmonics)?);
        }
        self.hb_autonomous = autonomous;
        Ok(())
    }

    pub fn set_xf(&mut self, output: [String; 2], sweep: AcSweep) -> Result<()> {
        if self.xf.replace((output, sweep)).is_some() {
            return Err("multiple XF analysis cards".into());
        }
        Ok(())
    }

    pub fn set_sweep(&mut self, sweep: AcSweep) -> Result<()> {
        if self.sweep.replace(sweep).is_some() {
            return Err("multiple SP analysis cards".into());
        }
        Ok(())
    }

    pub fn order_ports(&mut self, use_sp_ports: bool) -> Result<()> {
        let mut numbers = BTreeSet::new();
        let mut names = BTreeSet::new();
        for port in &self.ports {
            // Validate the card before an RF sweep replaces either termination.
            if !port.z0.is_finite()
                || port.z0 <= 0.
                || !port.z0.recip().is_finite()
                || !(port.dc / port.z0).is_finite()
            {
                return Err(format!(
                    "{}: invalid RF reference impedance or DC voltage",
                    port.name
                )
                .into());
            }
            if !names.insert(port.name.as_str()) {
                return Err(format!("duplicate RF port {}", port.name).into());
            }
            if let Some(n) = port.number {
                if !numbers.insert(n) || n == 0 || n > self.ports.len() {
                    return Err(format!(
                        "RF port numbers must be unique and in 1..={} ({} has {n})",
                        self.ports.len(),
                        port.name
                    )
                    .into());
                }
            }
        }
        let selected: std::collections::BTreeMap<_, _> = self
            .selection
            .iter()
            .enumerate()
            .map(|(i, name)| (name.as_str(), i))
            .collect();
        if selected.len() != self.selection.len()
            || selected.keys().any(|name| !names.contains(name))
        {
            return Err("SP ports list contains a duplicate or unknown port".into());
        }
        let mut unused = (1..=self.ports.len()).filter(|i| !numbers.contains(i));
        for p in &mut self.ports {
            if p.number.is_none() {
                p.number = unused.next();
            }
        }
        if use_sp_ports && !selected.is_empty() {
            // Unselected ports still terminate the circuit at their reference impedance.
            self.ports
                .sort_by_key(|p| selected.get(p.name.as_str()).copied().unwrap_or(usize::MAX));
        } else {
            // Other analyses drive and observe every port in number order.
            self.selection.clear();
            self.ports.sort_by_key(|p| p.number);
        }
        Ok(())
    }

    pub fn stamp(&self, builder: &mut CircuitBuilder) -> Result<()> {
        for (i, port) in self.ports.iter().enumerate() {
            let [p, n] = port.pins.each_ref().map(|n| builder.node(n));
            if self.load_pull && i == 1 {
                if port.dc != 0. {
                    return Err("load-pull output is DC-blocked; provide bias in the deck".into());
                }
                continue;
            }
            if i < self.analyzed_ports().len() {
                builder
                    .rf_port(p, n, port.z0, port.dc)
                    .map_err(|e| format!("{}: {e}", port.name))?;
            } else {
                let current = port.dc / port.z0;
                if p == n {
                    return Err(
                        format!("{}: RF port requires distinct terminals", port.name).into(),
                    );
                }
                builder.resistor(p, n, port.z0);
                builder.current(n, p, zams_solve::Source::Dc(current));
            }
        }
        Ok(())
    }
}

pub fn positive_integer(n: f64) -> Result<usize> {
    if n < 1. || n.fract() != 0. || n >= usize::MAX as f64 {
        return Err(format!("expected a positive integer, got {n}").into());
    }
    Ok(n as usize)
}

pub fn sweep(scale: &str, count: f64, start: f64, stop: f64) -> Result<AcSweep> {
    let scale = match scale.to_ascii_lowercase().as_str() {
        "lin" => AcScale::Lin,
        "dec" => AcScale::Dec,
        "oct" => AcScale::Oct,
        _ => return Err("frequency sweep requires LIN, DEC or OCT".into()),
    };
    Ok(AcSweep {
        scale,
        points: positive_integer(count)?,
        start,
        stop,
    })
}

pub fn voltage_nodes(probe: &str) -> Result<[String; 2]> {
    let probe = probe.to_ascii_lowercase();
    let nodes = probe
        .strip_prefix("v(")
        .and_then(|s| s.strip_suffix(')'))
        .ok_or("expected V(out[,ref])")?;
    let (p, n) = nodes.split_once(',').unwrap_or((nodes, "0"));
    let pins = [p.trim(), n.trim()];
    if pins
        .iter()
        .any(|s| s.is_empty() || s.contains([',', '(', ')']) || s.contains(char::is_whitespace))
    {
        return Err("expected V(out[,ref])".into());
    }
    Ok(pins.map(str::to_owned))
}

pub struct HbCard<'a> {
    pub grid: Option<(&'a str, &'a str)>,
    pub autonomous: bool,
    pub pins: Option<[String; 2]>,
}

pub fn hb_fields(args: &str) -> Result<HbCard<'_>> {
    let mut fields = tokens(args)?;
    let autonomous = fields
        .first()
        .is_some_and(|v| v.eq_ignore_ascii_case("auto"));
    let mut pins = None;
    if autonomous {
        fields.remove(0);
        if let Some(i) = fields
            .iter()
            .position(|s| s.to_ascii_lowercase().starts_with("v("))
        {
            pins = Some(voltage_nodes(fields[i])?);
            let named =
                i >= 2 && fields[i - 2].eq_ignore_ascii_case("probe") && fields[i - 1] == "=";
            fields.drain(if named { i - 2 } else { i }..=i);
        }
    }
    let grid = match fields.as_slice() {
        [] if autonomous => None,
        [fund, k] => Some((*fund, *k)),
        [a, "=", x, b, "=", y]
            if a.eq_ignore_ascii_case("fund") && b.eq_ignore_ascii_case("harmonics") =>
        {
            Some((*x, *y))
        }
        [a, "=", x, b, "=", y]
            if b.eq_ignore_ascii_case("fund") && a.eq_ignore_ascii_case("harmonics") =>
        {
            Some((*y, *x))
        }
        _ => {
            return Err(
                "expected .hb [auto] FUND HARMONICS or .hb [auto] fund=F harmonics=K".into(),
            )
        }
    };
    Ok(HbCard {
        grid,
        autonomous,
        pins,
    })
}

pub fn voltage_label([p, n]: [String; 2]) -> String {
    if n == "0" {
        format!("v({p})")
    } else {
        format!("v({p},{n})")
    }
}

// Keep SPICE operands unevaluated until their lexical scope is known.
// Mixed-language decks pass these same fields through the metadata template.
pub struct SpiceSweep<'a> {
    pub scale: &'a str,
    pub count: &'a str,
    pub start: &'a str,
    pub stop: &'a str,
    pub noise: Option<&'a str>,
    pub mixed: bool,
}

pub fn noise_selector(value: f64) -> Result<bool> {
    match value {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err("SP noise selector must be 0 or 1".into()),
    }
}

pub fn spice_sweep_fields(args: &str) -> Result<SpiceSweep<'_>> {
    let fields = tokens(args)?;
    let [scale, count, start, stop, rest @ ..] = fields.as_slice() else {
        return Err("expected .sp LIN|DEC|OCT count start stop".into());
    };
    let (rest, mixed) = match rest {
        [flags @ .., mode, "=", value] if mode.eq_ignore_ascii_case("mode") => (
            flags,
            match value.to_ascii_lowercase().as_str() {
                "mm" => true,
                "ss" => false,
                _ => return Err("SP mode requires ss or mm".into()),
            },
        ),
        _ => (rest, false),
    };
    let noise = match rest {
        [] => None,
        [flag] => Some(*flag),
        _ => return Err("expected .sp scale count start stop [0|1]".into()),
    };
    Ok(SpiceSweep {
        scale,
        count,
        start,
        stop,
        noise,
        mixed,
    })
}

pub fn spice_sweep(
    args: &str,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<(AcSweep, Option<bool>, bool)> {
    let fields = spice_sweep_fields(args)?;
    Ok((
        sweep(
            fields.scale,
            eval(fields.count)?,
            eval(fields.start)?,
            eval(fields.stop)?,
        )?,
        fields.noise.map(|s| noise_selector(eval(s)?)).transpose()?,
        fields.mixed,
    ))
}

pub struct SpicePort<'a> {
    pub pins: [&'a str; 2],
    pub number: Option<&'a str>,
    pub z0: &'a str,
    pub dc: &'a str,
}

pub fn spice_port_fields<'a>(name: &'a str, args: &'a str) -> Result<SpicePort<'a>> {
    let t = crate::front::comma_fields(args)?;
    let [p, n, fields @ ..] = &t[..] else {
        return Err(format!("{name} requires two port terminals").into());
    };
    let npos = fields
        .iter()
        .enumerate()
        .position(|(i, s)| s.eq_ignore_ascii_case("dc") || fields.get(i + 1) == Some(&"="))
        .unwrap_or(fields.len());
    let (pos, mut rest) = fields.split_at(npos);
    let mut dc = None;
    let mut number = None;
    let mut z0 = None;
    match pos {
        [] => (),
        // HSPICE permits a bare DC bias before PORT= or Z0=.
        [bias]
            if rest
                .windows(2)
                .any(|w| w[1] == "=" && !w[0].eq_ignore_ascii_case("dc")) =>
        {
            dc = Some(*bias)
        }
        [r] => z0 = Some(*r),
        [num, r] | [num, r, _] => {
            number = Some(*num);
            z0 = Some(*r);
            dc = pos.get(2).copied();
        }
        _ => {
            return Err(
                format!("{name}: expected [number] Z0 [DC bias] or named port parameters").into(),
            )
        }
    }
    while let Some((&key, tail)) = rest.split_first() {
        let tail = if let Some(t) = tail.strip_prefix(&["="]) {
            t
        } else if key.eq_ignore_ascii_case("dc") {
            tail
        } else {
            return Err(format!("{name}: expected {key}=value").into());
        };
        let (&expr, tail) = tail
            .split_first()
            .ok_or("missing RF port parameter value")?;
        let slot = match key.to_ascii_lowercase().as_str() {
            "port" | "num" | "portnum" => &mut number,
            "z0" | "r" => &mut z0,
            "dc" => &mut dc,
            _ => return Err(format!("{name}: unsupported port parameter {key}").into()),
        };
        if slot.replace(expr).is_some() {
            return Err(format!("{name}: duplicate port parameter {key}").into());
        }
        rest = tail;
    }
    Ok(SpicePort {
        pins: [p, n],
        number: number.or_else(|| {
            name.strip_prefix(['p', 'P'])
                .filter(|s| s.parse::<usize>().is_ok())
        }),
        z0: z0.unwrap_or("50"),
        dc: dc.unwrap_or("0"),
    })
}

pub fn spice_port(
    name: &str,
    args: &str,
    eval: impl Fn(&str, &str) -> Result<f64>,
) -> Result<Port> {
    let fields = spice_port_fields(name, args)?;
    Ok(Port {
        name: name.into(),
        pins: fields.pins.map(str::to_owned),
        number: fields
            .number
            .map(|s| positive_integer(eval("num", s)?))
            .transpose()?,
        z0: eval("z0", fields.z0)?,
        dc: eval("dc", fields.dc)?,
    })
}

/// Series zero-volt probes expose the dual port currents of a native O stamp.
/// Keep the solver's own LTRA/MTL parsing, modal coupling and model choices.
pub(crate) fn insert_line_meters<L: Clone>(
    lines: &mut Vec<L>,
    view: impl Fn(&L) -> (&str, bool),
    replace: impl Fn(&mut L, String),
) -> BTreeSet<String> {
    let mut meters = BTreeSet::new();
    let is_line = |card: &L| {
        let (text, spice) = view(card);
        spice && text.trim_start().starts_with(['o', 'O'])
    };
    if !lines.iter().any(is_line) {
        return meters;
    }
    let mut prefix = "vzams_line_meter_".to_owned();
    let text = lines
        .iter()
        .map(|line| view(line).0)
        .collect::<Vec<_>>()
        .join("\n")
        .to_ascii_lowercase();
    while text.contains(&prefix) {
        prefix.push('_');
    }
    let mut metered = Vec::with_capacity(lines.len());
    for (i, mut line) in lines.drain(..).enumerate() {
        if is_line(&line) {
            if let Some((device, sensors)) = line_meters(view(&line).0, &prefix, i, &mut meters) {
                for sensor in sensors {
                    let mut card = line.clone();
                    replace(&mut card, sensor);
                    metered.push(card);
                }
                replace(&mut line, device);
            }
        }
        metered.push(line);
    }
    *lines = metered;
    meters
}

fn line_meters(
    text: &str,
    prefix: &str,
    i: usize,
    meters: &mut BTreeSet<String>,
) -> Option<(String, Vec<String>)> {
    let fields = crate::front::grouped_fields(text, true).ok()?;
    let (name, args) = fields.split_first()?;
    let (model, pins) = args.split_last()?;
    let group;
    let pins = if let [grouped] = pins {
        group = crate::front::comma_fields(grouped.strip_prefix('(')?.strip_suffix(')')?).ok()?;
        &group[..]
    } else {
        pins
    };
    if !matches!(pins.len(), 4 | 8 | 12 | 16) {
        return None; // Native parser supplies the card diagnostic.
    }
    let mut cards = Vec::new();
    let mut line = (*name).to_owned();
    for (j, pair) in pins.as_chunks::<2>().0.iter().enumerate() {
        let meter = format!("{prefix}{i}_{j}");
        cards.push(format!("{meter} {} {meter} 0", pair[0]));
        line.push_str(&format!(" {meter} {}", pair[1]));
        meters.insert(meter);
    }
    Some((format!("{line} {model}"), cards))
}

pub struct NoiseChannel {
    pub name: String,
    pub model: std::sync::Arc<zams_solve::passive::PassiveModel>,
    pub drives: Vec<(String, f64)>,
}

pub fn stamp_channel(
    b: &mut CircuitBuilder,
    mut ports: Vec<(zams_solve::Node, zams_solve::Node, f64)>,
    model: std::sync::Arc<zams_solve::passive::PassiveModel>,
    name: &str,
    channels: Option<&mut Vec<NoiseChannel>>,
) -> Result<()> {
    if let Some(channels) = channels {
        let mut drives = Vec::new();
        // An emitted power wave e adds sqrt(R)*e to the port voltage and
        // subtracts e/sqrt(R) from the current entering the network.
        for (j, (p, n, r)) in ports.iter_mut().enumerate() {
            if *p == *n {
                return Err("scattering port requires distinct terminals".into());
            }
            let internal = b.aux_unknown();
            let test = format!(" wave {} {j}", channels.len());
            b.named_voltage(
                &test,
                *p,
                internal,
                zams_solve::Source::Dc(0.),
                Default::default(),
            )?;
            b.vccs(*n, *p, *p, internal, r.recip());
            *p = internal;
            drives.push((test, r.sqrt()));
        }
        channels.push(NoiseChannel {
            name: name.into(),
            model: model.clone(),
            drives,
        });
    }
    b.passive_nport(&ports, model)?;
    Ok(())
}
