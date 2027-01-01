//! RF deck data after lexical parameter and terminal binding.
use crate::{
    front::{located_at, tokens},
    Result,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{AcScale, AcSweep, CircuitBuilder, SourceLine};

#[derive(PartialEq)]
pub struct Port {
    pub name: String,
    pub origin: Option<SourceLine>,
    pub pins: [String; 2],
    pub number: Option<usize>,
    pub z0: f64,
    pub dc: f64,
    pub noise: Option<bool>,
    pub noisetemp_k: f64,
    pub spectre: bool,
    // A voltage-source port owns a named current branch, even in SP sweeps.
    pub source_ac: Option<PortDrive>,
}

// Retain the declared phase for sensitivity even at zero magnitude.
// A DC-only voltage port has a named drive but no AC parameters.
#[derive(Clone, Copy, PartialEq)]
pub struct PortDrive {
    pub polar: Option<(f64, f64)>,
}

impl Port {
    pub fn noise_temperature(&self, enabled: bool) -> f64 {
        if self.noise.unwrap_or(enabled) {
            self.noisetemp_k
        } else {
            0.
        }
    }

    pub fn ac_phasor(&self) -> zams_solve::Complex64 {
        self.source_ac
            .and_then(|drive| drive.polar)
            .map_or_else(Default::default, |(mag, phase)| {
                zams_solve::Complex64::unit_degrees(phase) * mag
            })
    }

    fn check_reference(&self) -> Result<()> {
        if !self.noisetemp_k.is_finite() || self.noisetemp_k < 0. {
            return Err(located_at(
                self.origin.as_ref(),
                format!("{}: noisetemp_k must be finite and >= 0 Kelvin", self.name),
            )
            .into());
        }
        // The Norton source must retain a nonzero open-circuit bias.
        let current = self.dc / self.z0;
        if !self.z0.is_finite()
            || self.z0 <= 0.
            || !self.z0.recip().is_finite()
            || !current.is_finite()
            || (self.dc != 0. && current == 0.)
        {
            return Err(located_at(
                self.origin.as_ref(),
                format!(
                    "{}: invalid RF reference impedance or DC voltage",
                    self.name
                ),
            )
            .into());
        }
        Ok(())
    }
}

pub fn flicker_switch(s: &str) -> Result<bool> {
    match s.to_ascii_lowercase().as_str() {
        "yes" | "1" | "on" => Ok(true),
        "no" | "0" | "off" => Ok(false),
        _ => Err("flicker requires yes or no".into()),
    }
}

#[derive(PartialEq)]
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

#[derive(PartialEq)]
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
    if !fund.recip().is_finite() {
        return Err("HB fundamental period overflows".into());
    }
    if !(std::f64::consts::TAU * fund * k as f64).is_finite() {
        return Err("HB harmonic angular frequency overflows".into());
    }
    Ok((fund, k))
}

#[derive(Default, PartialEq)]
pub struct Deck {
    // Absolute temperatures keyed by flattened resistor name, including extra stamps.
    pub resistor_kelvin: BTreeMap<String, f64>,
    pub resistor_noise: BTreeMap<String, zams_solve::ResistorNoise>,
    // Product of unclaimed instance multipliers at each extracted scope.
    pub parasitic_multipliers: BTreeMap<String, f64>,
    // Relative d(stamp)/dT at this deck point, before aging stress.
    pub passive_tc: BTreeMap<String, f64>,
    pub resistor_nominals: BTreeMap<String, (f64, f64)>,
    // Flattened C/L and gain name -> (card value, d(stamp)/d(card)).
    // Keep mismatch and design stencils in their effective stamp coordinates.
    pub sensitivity_nominals: BTreeMap<String, (f64, f64)>,
    pub ports: Vec<Port>,
    /// Deck or dialect default. Explicit instance settings take precedence.
    pub port_noise: bool,
    pub lines: Vec<crate::mtline::Line>,
    /// Replace the second analyzed port with the HB solver's DC-blocked load.
    pub load_pull: bool,
    pub oscillator_load: Option<usize>,
    pub native_line_meters: bool,
    /// Elaborated voltage source names reserved for native line noise measurements.
    pub line_meter_sources: BTreeSet<String>,
    pub mixed_mode: bool,
    pub nports: Vec<crate::touchstone::Instance>,
    pub sweep: Option<AcSweep>,
    pub sweep_origin: Option<SourceLine>,
    pub noise_origin: Option<SourceLine>,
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
    // Expose the open-circuit voltage to analyses that vary a named source.
    // Preserve any explicit AC excitation on a voltage-source port.
    pub fn drive_port(&mut self, name: &str) -> Option<&mut Port> {
        let port = self
            .ports
            .iter_mut()
            .find(|p| p.name.eq_ignore_ascii_case(name))?;
        port.source_ac.get_or_insert(PortDrive { polar: None });
        Some(port)
    }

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

    pub fn set_sweep(&mut self, sweep: AcSweep, origin: Option<SourceLine>) -> Result<()> {
        if sweep.points as u64 > 1 << 53 {
            return Err(located_at(
                origin.as_ref(),
                "SP sweep count exceeds the exactly representable range",
            )
            .into());
        }
        if self.sweep.is_some() {
            return Err(located_at(origin.as_ref(), "multiple SP analysis cards").into());
        }
        self.sweep = Some(sweep);
        self.sweep_origin = origin;
        Ok(())
    }

    pub fn order_ports(&mut self, use_sp_ports: bool) -> Result<()> {
        let mut numbers = BTreeSet::new();
        let mut names = BTreeSet::new();
        for port in &self.ports {
            let invalid = |message: String| located_at(port.origin.as_ref(), message);
            if port.pins[0] == port.pins[1] {
                return Err(invalid(format!(
                    "{}: RF port requires distinct terminals",
                    port.name
                ))
                .into());
            }
            // Validate the card before an RF sweep replaces either termination.
            port.check_reference()?;
            if !names.insert(port.name.as_str()) {
                return Err(invalid(format!("duplicate RF port {}", port.name)).into());
            }
            if let Some(n) = port.number {
                if !numbers.insert(n) || n == 0 {
                    return Err(invalid(format!(
                        "RF port numbers must be positive and unique ({} has {n})",
                        port.name
                    ))
                    .into());
                }
                // Only a scattering matrix needs contiguous indices. Scalar
                // analyses can have a lone P2 load driven by an ordinary Vin.
                if use_sp_ports && n > self.ports.len() {
                    return Err(invalid(format!(
                        "RF port numbers must be unique and in 1..={} ({} has {n})",
                        self.ports.len(),
                        port.name
                    ))
                    .into());
                }
            }
        }
        let mut selected = BTreeMap::new();
        for (i, name) in self.selection.iter().enumerate() {
            let reason = if !names.contains(name.as_str()) {
                "unknown"
            } else if selected.insert(name.as_str(), i).is_some() {
                "duplicate"
            } else {
                continue;
            };
            return Err(located_at(
                self.sweep_origin.as_ref(),
                format!("SP ports list contains {reason} port {name}"),
            )
            .into());
        }
        let mut unused = (1..=self.ports.len()).filter(|i| !numbers.contains(i));
        for p in &mut self.ports {
            // Power waves replace the analyzed ports' AC phasors. Keep the
            // series voltage branches for current controls and DC bias.
            if use_sp_ports && (selected.is_empty() || selected.contains_key(p.name.as_str())) {
                if let Some(drive) = &mut p.source_ac {
                    drive.polar = None;
                }
            }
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

    pub fn external_load(&self, index: usize) -> bool {
        self.load_pull && index == 1 || self.oscillator_load == Some(index)
    }

    pub fn noise_kelvin(&self, port: &Port) -> f64 {
        port.noise_temperature(self.port_noise)
    }

    pub fn stamp(
        &self,
        builder: &mut CircuitBuilder,
        mut observer: Option<&mut crate::devices::Observer<'_>>,
    ) -> Result<()> {
        use crate::devices::{NoiseStamp, Observer};
        let sensitivity = matches!(observer, Some(Observer::Sensitivity));
        for (i, port) in self.ports.iter().enumerate() {
            // --rs and --rl may have replaced the card impedance.
            port.check_reference()?;
            let [p, n] = port.pins.each_ref().map(|n| builder.node(n));
            if self.external_load(i) {
                if port.dc != 0. {
                    return Err("load-pull output is DC-blocked; provide bias in the deck".into());
                }
                continue;
            }
            let polar = port.source_ac.and_then(|drive| drive.polar);
            let ac = port.ac_phasor();
            let kelvin = self.noise_kelvin(port);
            if p == n {
                return Err(format!("{}: RF port requires distinct terminals", port.name).into());
            }
            if sensitivity {
                // V(p,n) - Z0 * I = Vs, including the series voltage noise.
                let row =
                    builder.named_voltage(&port.name, p, n, zams_solve::Source::Dc(port.dc), ac)?;
                if let Some(origin) = &port.origin {
                    builder.record_source_line(row, origin.clone());
                }
                builder.record_sens_source(&port.name, polar)?;
                builder.sens_port_impedance(&port.name, row, port.z0, kelvin)?;
                continue;
            }
            // A named drive sits behind the same thermal impedance, including
            // when the port terminates an unmeasured arm of the DUT.
            let (negative, dc) = if port.source_ac.is_some() {
                let internal = builder.private_node();
                let branch = builder.named_voltage(
                    &port.name,
                    internal,
                    n,
                    zams_solve::Source::Dc(port.dc),
                    ac,
                )?;
                if let Some(origin) = &port.origin {
                    builder.record_source_line(branch, origin.clone());
                }
                (internal, 0.)
            } else {
                (n, port.dc)
            };
            let stamp = if i < self.analyzed_ports().len() {
                let index = builder
                    .named_rf_port_at(&port.name, p, negative, port.z0, dc, kelvin)
                    .map_err(|e| format!("{}: {e}", port.name))?;
                NoiseStamp::Port(index)
            } else {
                let index = builder.resistor_count();
                builder.rf_termination(p, negative, port.z0, kelvin)?;
                if port.source_ac.is_none() {
                    builder.current(n, p, zams_solve::Source::Dc(dc / port.z0));
                }
                NoiseStamp::Resistor(index)
            };
            if let Some(Observer::ResistorNoise(owners)) = &mut observer {
                owners.insert(stamp, port.name.clone());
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

fn sweep_scale(scale: &str) -> Result<AcScale> {
    match scale.to_ascii_lowercase().as_str() {
        "lin" => Ok(AcScale::Lin),
        "dec" => Ok(AcScale::Dec),
        "oct" => Ok(AcScale::Oct),
        _ => Err(format!("frequency sweep requires LIN, DEC or OCT, got {scale}").into()),
    }
}

// Validate the effective sweep before building a grid or choosing a noise solver.
pub(crate) fn check_frequencies(start: f64, stop: f64, explicit: &[f64]) -> Result<()> {
    for hz in [start, stop].into_iter().chain(explicit.iter().copied()) {
        if hz <= 0. || !hz.is_finite() {
            return Err(format!("expected positive finite frequencies, got {hz} Hz").into());
        }
        // Overrides and explicit grids bypass AcSweep's normal-frequency check.
        if hz.is_subnormal() {
            return Err(format!("subnormal frequency {hz:e} Hz").into());
        }
        if !(std::f64::consts::TAU * hz).is_finite() {
            return Err(format!("angular frequency overflows at {hz:e} Hz").into());
        }
    }
    if stop < start {
        return Err(format!("stop frequency {stop} Hz is below start frequency {start} Hz").into());
    }
    Ok(())
}

pub fn sweep(scale: &str, count: f64, start: f64, stop: f64) -> Result<AcSweep> {
    Ok(AcSweep {
        scale: sweep_scale(scale)?,
        points: positive_integer(count)?,
        start,
        stop,
    })
}

pub fn voltage_nodes(probe: &str) -> Result<[String; 2]> {
    let probe = probe.trim();
    if !probe.starts_with("v(") && !probe.starts_with("V(") {
        return Err(format!("expected V(out[,ref]), got {probe:?}").into());
    }
    let (p, n) = crate::deck::voltage_terminals(probe)?;
    Ok([p, n.unwrap_or("0")].map(str::to_ascii_lowercase))
}

// Check the original probe before native tokenization discards empty terminals.
// Leave the card intact for scoped parameter evaluation and path qualification.
pub fn check_noise_card(args: &str) -> Result<()> {
    const OUTPUT: &str = "expected .noise output V(out) or V(out,ref)";
    const INPUT: &str =
        ".noise: missing input source (expected an independent voltage or current source)";
    const SWEEP: &str = "expected .noise sweep LIN|DEC|OCT count start stop";
    let args = args.strip_prefix(['v', 'V']).ok_or(OUTPUT)?.trim_start();
    let (nodes, tail) = args
        .strip_prefix('(')
        .and_then(|s| s.split_once(')'))
        .ok_or(OUTPUT)?;
    if !tail.is_empty() && !tail.starts_with(char::is_whitespace) && !tail.starts_with(',') {
        return Err(OUTPUT.into());
    }
    crate::deck::probe::arguments(&nodes.replace('\t', " "), false)
        .map_err(|e| format!("{OUTPUT}: {e}"))?;
    let fields = crate::front::comma_fields(tail).map_err(|e| format!("{SWEEP}: {e}"))?;
    let (input, rest) = fields.split_first().ok_or(INPUT)?;
    if sweep_scale(input).is_ok() && !rest.first().is_some_and(|s| sweep_scale(s).is_ok()) {
        return Err(INPUT.into());
    }
    let [scale, values @ ..] = rest else {
        return Err(SWEEP.into());
    };
    let scale = sweep_scale(scale).map_err(|e| format!(".noise {e}"))?;
    if values.len() < 3 {
        return Err(SWEEP.into());
    }
    // Give literals field-specific diagnostics. The native reader also accepts
    // expressions spanning multiple fields, and evaluates them at each point.
    if let [count, start, stop] = values {
        let literal = |s: &str| s.parse::<f64>().or_else(|_| crate::expr::scalar(s));
        if let Ok(n) = literal(count) {
            let what = match scale {
                AcScale::Dec => "points per decade",
                AcScale::Oct => "points per octave",
                AcScale::Lin => "point count",
            };
            positive_integer(n).map_err(|e| format!(".noise {what}: {e}"))?;
        }
        if let (Ok(start), Ok(stop)) = (literal(start), literal(stop)) {
            check_frequencies(start, stop, &[]).map_err(|e| format!(".noise sweep: {e}"))?;
        }
    }
    Ok(())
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
    let fields = crate::front::comma_fields(args)?;
    let [scale, count, start, stop, rest @ ..] = fields.as_slice() else {
        return Err("expected .sp LIN|DEC|OCT count start stop".into());
    };
    sweep_scale(scale).map_err(|e| format!("SP {e}"))?;
    let mut noise = None;
    let mut mixed = None;
    let mut options = rest;
    while let [field, tail @ ..] = options {
        if let ["=", value, remaining @ ..] = tail {
            if !field.eq_ignore_ascii_case("mode") {
                return Err(format!("unknown SP option {field}").into());
            }
            if mixed.is_some() {
                return Err("duplicate SP mode".into());
            }
            mixed = Some(match value.to_ascii_lowercase().as_str() {
                "mm" => true,
                "ss" => false,
                _ => return Err("SP mode requires ss or mm".into()),
            });
            options = remaining;
        } else {
            if noise.replace(*field).is_some() {
                return Err("duplicate SP noise selector".into());
            }
            options = tail;
        }
    }
    Ok(SpiceSweep {
        scale,
        count,
        start,
        stop,
        noise,
        mixed: mixed.unwrap_or(false),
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
            eval(fields.count).map_err(|e| format!("SP count: {e}"))?,
            eval(fields.start).map_err(|e| format!("SP start: {e}"))?,
            eval(fields.stop).map_err(|e| format!("SP stop: {e}"))?,
        )
        .map_err(|e| format!("SP sweep count: {e}"))?,
        fields
            .noise
            .map(|s| noise_selector(eval(s).map_err(|e| format!("SP noise selector: {e}"))?))
            .transpose()?,
        fields.mixed,
    ))
}

pub struct SpicePort<'a> {
    pub pins: [&'a str; 2],
    pub number: Option<&'a str>,
    pub z0: &'a str,
    pub dc: &'a str,
    pub noise: PortNoiseFields<'a>,
}

pub const BARE_NOISETEMP: &str =
    "bare noisetemp is ambiguous. Use noisetemp_k in Kelvin (0 °C = 273.15 K)";

#[derive(Default)]
pub struct PortNoiseFields<'a> {
    pub enabled: Option<&'a str>,
    pub kelvin: Option<&'a str>,
}

impl<'a> PortNoiseFields<'a> {
    pub fn set(&mut self, name: &str, key: &str, expr: &'a str) -> Result<bool> {
        let slot = match port_parameter(key).as_str() {
            "noise" => &mut self.enabled,
            "noisetemp_k" => &mut self.kelvin,
            "noisetemp" => return Err(format!("{name}: {BARE_NOISETEMP}").into()),
            _ => return Err(format!("{name}: unsupported port parameter {key}").into()),
        };
        Ok(slot.replace(expr).is_some())
    }

    pub fn bind(
        &self,
        name: &str,
        eval: impl Fn(&str, &str) -> Result<f64>,
    ) -> Result<(Option<bool>, f64)> {
        let noise = self
            .enabled
            .map(|s| {
                if let Some(enabled) = crate::front::option_bool(s) {
                    return Ok(enabled);
                }
                eval("noise", s).and_then(crate::front::binary_flag)
            })
            .transpose()
            .map_err(|e| format!("{name}: RF port noise requires on/off or 1/0 ({e})"))?;
        let kelvin = self
            .kelvin
            .map(|s| eval("noisetemp_k", s))
            .transpose()
            .map_err(|e| format!("{name}: RF port noisetemp_k in Kelvin: {e}"))?
            .unwrap_or(zams_solve::RF_T0_K);
        Ok((noise, kelvin))
    }
}

// Fold aliases before duplicate detection in both front ends.
pub fn port_parameter(key: &str) -> String {
    let lower = key.to_ascii_lowercase();
    match lower.as_str() {
        "port" | "portnum" => "num".into(),
        "z0" => "r".into(),
        "noisy" => "noise".into(),
        _ => lower,
    }
}

pub fn spice_port_fields<'a>(name: &'a str, args: &'a str) -> Result<SpicePort<'a>> {
    let t = crate::front::comma_fields(args)?;
    // Both tokenizers discard empty fields. Check the original terminal
    // separators without interpreting commas in parameter expressions.
    let missing = || format!("{name} requires two port terminals");
    let (pins, fields) = match t.as_slice() {
        [group, fields @ ..] if group.starts_with('(') && group.ends_with(')') => {
            if group[1..group.len() - 1]
                .split(',')
                .any(|s| s.trim().is_empty())
            {
                return Err(missing().into());
            }
            let mut pins = crate::front::terminal_fields(group);
            let (Some(p), Some(n), None) = (pins.next(), pins.next(), pins.next()) else {
                return Err(missing().into());
            };
            ([p, n], fields)
        }
        [p, n, fields @ ..] if !p.starts_with('(') && !n.starts_with('(') => {
            let rest = args
                .trim_start()
                .strip_prefix(*p)
                .ok_or_else(missing)?
                .trim_start();
            if !rest
                .strip_prefix(',')
                .unwrap_or(rest)
                .trim_start()
                .starts_with(*n)
            {
                return Err(missing().into());
            }
            ([*p, *n], fields)
        }
        _ => return Err(missing().into()),
    };
    if pins.iter().any(|pin| pin.contains('=')) || fields.first() == Some(&"=") {
        return Err(format!("{name} requires two port terminals before parameters").into());
    }
    let npos = fields
        .iter()
        .enumerate()
        .position(|(i, s)| s.eq_ignore_ascii_case("dc") || fields.get(i + 1) == Some(&"="))
        .unwrap_or(fields.len());
    let (pos, mut rest) = fields.split_at(npos);
    let mut dc = None;
    let mut number = None;
    let mut z0 = None;
    let mut noise = PortNoiseFields::default();
    match pos {
        [] => (),
        // HSPICE permits a bare DC bias before PORT= or Z0=.
        [bias]
            if rest
                .windows(2)
                .any(|w| w[1] == "=" && matches!(port_parameter(w[0]).as_str(), "num" | "r")) =>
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
            .filter(|(value, rest)| **value != "=" && rest.first() != Some(&"="))
            .ok_or_else(|| format!("{name}: missing RF port parameter value for {key}"))?;
        let duplicate = match port_parameter(key).as_str() {
            "num" => number.replace(expr).is_some(),
            "r" => z0.replace(expr).is_some(),
            "dc" => dc.replace(expr).is_some(),
            _ => noise.set(name, key, expr)?,
        };
        if duplicate {
            return Err(format!("{name}: duplicate port parameter {key}").into());
        }
        rest = tail;
    }
    Ok(SpicePort {
        pins,
        number: number.or_else(|| {
            name.strip_prefix(['p', 'P'])
                .filter(|s| !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()))
        }),
        z0: z0.unwrap_or("50"),
        dc: dc.unwrap_or("0"),
        noise,
    })
}

pub fn spice_port(
    name: &str,
    args: &str,
    eval: impl Fn(&str, &str) -> Result<f64>,
) -> Result<Port> {
    let fields = spice_port_fields(name, args)?;
    let (noise, noisetemp_k) = fields.noise.bind(name, &eval)?;
    Ok(Port {
        name: name.into(),
        origin: None,
        pins: fields.pins.map(str::to_owned),
        number: fields
            .number
            .map(|s| positive_integer(eval("num", s)?))
            .transpose()
            .map_err(|e| format!("{name}: RF port number: {e}"))?,
        z0: eval("z0", fields.z0).map_err(|e| format!("{name}: RF port z0: {e}"))?,
        dc: eval("dc", fields.dc).map_err(|e| format!("{name}: RF port dc: {e}"))?,
        noise,
        noisetemp_k,
        spectre: false,
        source_ac: None,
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::devices::{NoiseStamp, Observer};
    use zams_solve::{linear::Backend, GROUND};

    #[test]
    fn unselected_port_keeps_named_drive_and_noise_owner() -> Result<()> {
        let mut deck = Deck {
            selection: vec!["p1".into(), "p2".into()],
            ..Deck::default()
        };
        for name in ["p1", "p2", "p3"] {
            deck.ports
                .push(spice_port(name, "tap 0", |_, v| Ok(v.parse()?))?);
        }
        let port = deck.drive_port("p3").unwrap();
        port.noise = Some(true);
        port.dc = 3.;
        port.source_ac.as_mut().unwrap().polar = Some((6., 0.));
        deck.order_ports(true)?;
        let mut b = CircuitBuilder::new();
        let tap = b.node("tap");
        let mut owners = BTreeMap::new();
        deck.stamp(&mut b, Some(&mut Observer::ResistorNoise(&mut owners)))?;
        let c = b.build()?;
        let backend = &Backend::Auto;
        // Three identical terminations divide the named drive by three.
        assert!((c.dc(0., backend)?[tap.0] - 1.).abs() < 1e-13);
        let ac = c.map_ac_frequencies(&[1e6], None, 1, backend, |pt| pt.x[tap.0])?;
        assert!((ac[0].re - 2.).abs() < 1e-13);
        let noise = c.ranked_noise_sweep(&[1e6], (tap, GROUND), "p3", 1, 1, backend)?;
        let (id, psd) = &noise[0].contributors[0];
        assert!(*psd > 0.);
        assert_eq!(owners[&NoiseStamp::parse(id).unwrap()], "p3");
        Ok(())
    }
}
