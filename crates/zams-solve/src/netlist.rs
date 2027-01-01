//! Line-oriented SPICE subset. S accepts Ron Roff Vt Vh inline or a SW
//! model. W senses a branch current with a CSW model.
//! Linear E/G sources sense a voltage difference. F/H sense a named branch current.
//! D accepts IS and thermal voltage inline or a named junction model
//! with area and sidewall geometry. A named C model supplies a nominal CAP
//! or area and perimeter capacitance, adjusted at the instance temperature.
//! T accepts four differential terminals and Z0 with TD or F and optional NL.
//! IC=v1,i1,v2,i2 supplies the initial port voltages and inward currents for UIC.
//! O accepts four terminals and a named LTRA model. LEN, L and C are
//! required. R and G default to zero. RS and GD specify optional loss slopes.
//! Constant scalar loss uses segmented Branin propagation in transient analysis.
//! With nonzero RS or GD the automatic rational fit covers DC through 2/TD.
//! Transient startup checks known source frequencies and PWL/PULSE edge
//! bandwidth (0.35 divided by ramp duration) against that band.
//! O also accepts an MTL frequency-domain model with 4M terminals (M=1..4).
//! List near-end (+,-) pairs followed by far-end pairs. LEN is required and
//! Z0 defaults to 50 ohms. Supply upper-triangular per-length coefficients,
//! e.g. L11, L12, L22, C11, C12, C22. Omitted entries are zero. R and G
//! follow the same convention. C denotes C_inf. For wideband dielectric
//! loss specify FLO, FHI (Hz) and DCij = Cij(0) - Cij(infinity).
//! M accepts four terminals and an explicit NMOS/PMOS level 1 card or a native model.
//! Q accepts C B E [S] model [area | area=value] [m=value] [temp=value] [dtemp=value]
//! for a level-1 NPN or PNP. An explicit TEMP overrides DTEMP.
//! L accepts an optional IC=current, positive from the first pin to the second.
use crate::detmath;
use crate::{
    error, AcScale, AcSweep, Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, Complex64,
    DiodeModel, Node, Result, Source, SourceLine, Switch, GROUND,
};
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};

pub use crate::expr::scale_decimal;

fn number(s: &str) -> Result<f64> {
    crate::expr::number(&expr::micro_suffixes(s, false)?)
}

fn stamp_number(s: &str) -> Result<f64> {
    crate::expr::stamp_number(&expr::micro_suffixes(s, false)?)
}

const SOURCE_KEYWORDS: &[&str] = &["dc", "pwl", "pat", "pulse", "sin", "exp", "sffm", "am"];

fn is_waveform(s: &str) -> bool {
    SOURCE_KEYWORDS[1..]
        .iter()
        .any(|w| s.eq_ignore_ascii_case(w))
}

fn source(builder: &mut CircuitBuilder, w: &[&str], (step, stop): (f64, f64)) -> Result<Source> {
    let bias = w.strip_prefix(&["dc"]).unwrap_or(w);
    let w = match bias {
        [v, wave, ..] if is_waveform(wave) => {
            builder.set_next_source_bias(number(v)?)?;
            &bias[1..]
        }
        _ => w,
    };
    match w {
        ["pwl", params @ ..] => pwl_source(params).map_err(error),
        [v] | ["dc", v] => Ok(Source::Dc(number(v)?)),
        [name @ ("sin" | "exp" | "sffm" | "am"), args @ ..] => {
            let nums = args.iter().map(|s| number(s)).collect::<Result<Vec<_>>>()?;
            Ok(Source::Analytic(crate::AnalyticWaveform::parse(
                name, &nums, step, stop,
            )?))
        }
        ["pulse", params @ ..] => pulse_source(params, step, stop),
        _ => Err(error("invalid independent source")),
    }
}

// After expression binding, options are name/value pairs following the knots.
// Compare times with the decimal rounding used by parameter binding. Keep
// the original stamp rounding for interpolation and checkpoint replay.
fn pwl_source(fields: &[impl AsRef<str>]) -> std::result::Result<Source, String> {
    let start = fields
        .iter()
        .position(|s| matches!(s.as_ref(), "r" | "td"))
        .unwrap_or(fields.len());
    let (coords, options) = fields.split_at(start);
    let (pairs, remainder) = coords.as_chunks::<2>();
    if pairs.is_empty() || !remainder.is_empty() {
        return Err(format!(
            "expected complete PWL time/value pairs, got {start} coordinates"
        ));
    }
    let mut delay = None;
    let mut repeat = None;
    let mut repeat_key = None;
    for option in options.chunks(2) {
        let name = option[0].as_ref();
        let slot = match name {
            "r" => &mut repeat,
            "td" => &mut delay,
            _ => return Err(format!("unexpected PWL option {name}")),
        };
        if slot.is_some() {
            return Err(format!("duplicate PWL {name}"));
        }
        if name == "r" {
            repeat_key = option.get(1).and_then(|v| number(v.as_ref()).ok());
        }
        let value = option
            .get(1)
            .and_then(|v| stamp_number(v.as_ref()).ok())
            .filter(|v| v.is_finite() && *v >= 0.)
            .ok_or_else(|| format!("PWL {name} must be finite and nonnegative"))?;
        *slot = Some(value);
    }
    let delay = delay.unwrap_or(0.);
    let mut points = Vec::with_capacity(pairs.len());
    let mut previous = None;
    let mut repeat_stamp = None;
    for (i, [time, level]) in pairs.iter().enumerate() {
        let pair = i + 1;
        let key = number(time.as_ref())
            .ok()
            .filter(|v| v.is_finite() && *v >= 0.)
            .ok_or_else(|| format!("PWL time at pair {pair} must be finite and nonnegative"))?;
        // Use the first stamp for a vertical edge and the matched stamp
        // for the period. Distinct adjacent binary64 times stay distinct.
        let time = match previous {
            Some((last, stamp)) if last == key => stamp,
            _ => stamp_number(time.as_ref()).map_err(|e| e.to_string())?,
        };
        previous = Some((key, time));
        if repeat_key == Some(key) {
            repeat_stamp = Some(time);
        }
        let level = stamp_number(level.as_ref())
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| format!("PWL value at pair {pair} must be finite"))?;
        points.push((time, level));
    }
    Source::timed_pwl(points, repeat_stamp.or(repeat), delay)
}

impl SpiceElement {
    /// Resolve knots from the same bound tokens used for the actual stamp.
    pub fn pwl(&self) -> Result<Option<Source>> {
        if matches!(self.kind, 'v' | 'i') {
            if let Some(i) = self.args.iter().position(|s| s == "pwl") {
                return pwl_source(&self.args[i + 1..]).map(Some).map_err(error);
            }
        }
        Ok(None)
    }
}

impl Source {
    /// PWL knots for one binary pattern. The first level holds through
    /// the delay, and only changes of level generate ramp endpoints.
    pub fn pattern_points(
        bits: &[u8],
        levels: [f64; 2],
        delay: f64,
        period: f64,
        rise: f64,
        fall: f64,
    ) -> Result<Vec<(f64, f64)>> {
        Self::binary_points(bits, levels, delay, period, rise, fall, false)
    }

    /// HSPICE PAT centres each ramp on the boundary between unlike bits.
    pub fn pat_points(
        bits: &[u8],
        levels: [f64; 2],
        delay: f64,
        period: f64,
        rise: f64,
        fall: f64,
    ) -> Result<Vec<(f64, f64)>> {
        Self::binary_points(bits, levels, delay, period, rise, fall, true)
    }

    fn binary_points(
        bits: &[u8],
        levels: [f64; 2],
        delay: f64,
        period: f64,
        rise: f64,
        fall: f64,
        centered: bool,
    ) -> Result<Vec<(f64, f64)>> {
        const MAX_POINTS: usize = 1_000_000;
        if bits.len().saturating_mul(2) > MAX_POINTS {
            return Err(error(format!(
                "pattern PWL exceeds point limit of {MAX_POINTS}"
            )));
        }
        if bits.is_empty()
            || !bits.iter().all(|b| matches!(b, b'0' | b'1'))
            || ![delay, period, rise, fall, levels[0], levels[1]]
                .iter()
                .all(|x| x.is_finite())
            || delay < 0.
            || period <= 0.
            || rise < 0.
            || fall < 0.
            || rise.max(fall) > period
        {
            return Err(error("invalid binary pattern or timing"));
        }
        let mut value = levels[(bits[0] - b'0') as usize];
        let mut points = vec![(0., value)];
        for (i, &bit) in bits.iter().enumerate().skip(1) {
            let next = levels[(bit - b'0') as usize];
            if value != next {
                let t = delay + i as f64 * period;
                let width = if bit == b'1' { rise } else { fall };
                let (start, end) = if centered {
                    // Consecutive full-period ramps can round past one another.
                    (
                        (t - width / 2.).max(points.last().unwrap().0),
                        t + width / 2.,
                    )
                } else {
                    (t, t + width)
                };
                points.extend([(start, value), (end, next)]);
                value = next;
            }
        }
        points.push((delay + bits.len() as f64 * period, value));
        Ok(points)
    }

    /// Apply the same timing rules to file-backed and inline PWL samples.
    pub fn timed_pwl(
        mut points: Vec<(f64, f64)>,
        repeat: Option<f64>,
        delay: f64,
    ) -> std::result::Result<Self, String> {
        if points.is_empty() {
            return Err("empty PWL".into());
        }
        if !delay.is_finite() || delay < 0. {
            return Err("PWL td must be finite and nonnegative".into());
        }
        if repeat.is_some_and(|v| !v.is_finite() || v < 0.) {
            return Err("PWL r must be finite and nonnegative".into());
        }
        let mut index = None;
        let mut last = 0.;
        let mut previous = None;
        for (i, point) in points.iter_mut().enumerate() {
            let pair = i + 1;
            let (time, level) = *point;
            if !time.is_finite() || time < 0. || !level.is_finite() {
                return Err(format!("invalid PWL pair {pair}"));
            }
            if repeat == Some(time) {
                index = Some(i);
            }
            // Preserve genuine steps while rejecting distinct knots that
            // round to the same time after applying the delay.
            let repeated = time == last;
            last = time;
            let time = time + delay;
            if !time.is_finite() {
                return Err(format!("PWL time + td at pair {pair} must be finite"));
            }
            if previous.is_some_and(|prev| time <= prev && !repeated) {
                return Err(format!(
                    "PWL times must be nondecreasing at pair {pair} (distinct times must remain strictly increasing after td)"
                ));
            }
            point.0 = time;
            previous = Some(time);
        }
        match repeat {
            None => Ok(Source::Pwl(points)),
            Some(r) => {
                if r >= last {
                    return Err(format!(
                        "PWL r={r} must be strictly before the last point ({last})"
                    ));
                }
                let repeat = index.ok_or_else(|| format!("PWL r={r} must match a time point"))?;
                Ok(Source::RepeatingPwl(crate::RepeatingPwl {
                    points,
                    repeat,
                    period: last - r,
                }))
            }
        }
    }
}

fn ac_polar(values: &[f64]) -> Result<(f64, f64)> {
    let (mag, phase) = match values {
        [] => (1., 0.),
        [mag] => (*mag, 0.),
        [mag, phase] => (*mag, *phase),
        _ => return Err(error("expected AC [magnitude [phase in degrees]]")),
    };
    if !(mag.is_finite() && phase.is_finite()) {
        return Err(error("invalid AC source"));
    }
    Ok((mag, phase))
}
fn ac_phasor((mag, phase): (f64, f64)) -> Complex64 {
    Complex64::unit_degrees(phase) * mag
}

// Remove the AC clause, keeping the DC value or waveform for the time-domain solver.
fn split_ac<'a>(args: &'a [&'a str]) -> (Vec<&'a str>, Option<&'a [&'a str]>) {
    let (mut bias, ac) = if let Some(k) = args.iter().position(|s| s.eq_ignore_ascii_case("ac")) {
        let tail = &args[k + 1..];
        let tail = tail.strip_prefix(&["="]).unwrap_or(tail);
        let end = tail
            .iter()
            .position(|s| SOURCE_KEYWORDS.iter().any(|w| s.eq_ignore_ascii_case(w)))
            .unwrap_or(tail.len());
        let mut bias = args[..k].to_vec();
        bias.extend_from_slice(&tail[end..]);
        (bias, Some(&tail[..end]))
    } else {
        (args.to_vec(), None)
    };

    // Both readers expect the bias before the waveform. Move the entire
    // DC expression, including a possible '=', after separating AC.
    if bias.first().is_some_and(|s| is_waveform(s)) {
        if let Some(i) = bias.iter().position(|s| s.eq_ignore_ascii_case("dc")) {
            bias.rotate_left(i);
        }
    }
    // DC without a value defaults to zero, even before a waveform.
    // An explicit DC= still requires an operand.
    match bias.as_slice() {
        [] => bias.push("0"),
        [dc] if dc.eq_ignore_ascii_case("dc") => bias[0] = "0",
        [dc, next, ..] if dc.eq_ignore_ascii_case("dc") && is_waveform(next) => bias[0] = "0",
        [dc, "=", ..] if dc.eq_ignore_ascii_case("dc") => {
            bias.remove(1);
        }
        _ => {}
    }
    (bias, ac)
}

fn stamp_voltage_gain(
    b: &mut CircuitBuilder,
    name: &str,
    (p, n): (Node, Node),
    (c, d): (Node, Node),
    gain: f64,
    voltage: bool,
) -> Result<()> {
    let rows = if voltage {
        let branch = b.vcvs(p, n, c, d, gain);
        b.branches.insert(name.to_owned(), branch);
        (branch, GROUND)
    } else {
        b.vccs(p, n, c, d, gain);
        (p, n)
    };
    b.record_sens_gain(name, rows, (c, d), gain, voltage)
}

fn stamp_linear_poly(
    b: &mut CircuitBuilder,
    name: &str,
    pins: &[Node],
    coefficients: &[&str],
    voltage: bool,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<()> {
    let offset = eval(coefficients[0])?;
    let (p, n) = (pins[0], pins[1]);
    let (p, n, sign) = if voltage {
        (
            b.dependent_voltage_with_offset(name, p, n, offset)?,
            GROUND,
            -1.,
        )
    } else {
        if offset != 0. {
            b.current(p, n, Source::Dc(offset));
        }
        (p, n, 1.)
    };
    let (controls, _) = pins[2..].as_chunks::<2>();
    for (&[cp, cn], gain) in controls.iter().zip(&coefficients[1..]) {
        b.vccs(p, n, cp, cn, sign * eval(gain)?);
    }
    Ok(())
}

// Allocate output branches in qualified path order, then bind controls in the same
// order once all branch names (including later E and H cards) are known.
pub(crate) enum BranchControl {
    Switch(usize),
    Gain {
        rank: usize,
        name: String,
        rows: (Node, Node),
        gain: f64,
        voltage: bool,
    },
}

impl BranchControl {
    fn gain(
        b: &mut CircuitBuilder,
        name: &str,
        (p, n): (Node, Node),
        gain: f64,
        voltage: bool,
    ) -> Result<Self> {
        let rows = if voltage {
            (b.dependent_voltage(name, p, n)?, GROUND)
        } else {
            (p, n)
        };
        Ok(Self::Gain {
            rank: b.instance_rank(),
            name: name.into(),
            rows,
            gain,
            voltage,
        })
    }

    pub(crate) fn bind(self, b: &mut CircuitBuilder, control: &str) -> Result<()> {
        match self {
            Self::Switch(index) => b.bind_switch_current(index, control),
            Self::Gain {
                rank,
                name,
                rows,
                gain,
                voltage,
            } => {
                b.begin_control(rank);
                let branch = b.lookup_branch(control)?;
                b.record_sens_gain(&name, rows, (branch, GROUND), gain, voltage)?;
                if voltage {
                    b.add_voltage_control(rows.0, branch, GROUND, gain)?;
                } else {
                    b.vccs(rows.0, rows.1, branch, GROUND, gain);
                }
                Ok(())
            }
        }
    }
}

fn branch_switch_option(value: &str) -> Result<bool> {
    if value.eq_ignore_ascii_case("branch") {
        Ok(true)
    } else if value.eq_ignore_ascii_case("conductance") {
        Ok(false)
    } else {
        Err(error(format!("unknown switch formulation {value}")))
    }
}

fn add_switch(b: &mut CircuitBuilder, name: &str, branch: bool, s: Switch) -> usize {
    if branch {
        let (index, row) = b.branch_switch(s);
        b.branches.insert(name.to_owned(), row);
        index
    } else {
        b.switch(s)
    }
}

fn current_switch(
    b: &CircuitBuilder,
    model: Option<&ModelCard>,
    p: crate::Node,
    n: crate::Node,
    state: &[&str],
    multiplier: f64,
) -> Result<Switch> {
    let card = model
        .filter(|c| c.model_type == "csw")
        .ok_or_else(|| error("expected CSW model"))?;
    let on = match state {
        [] => false,
        [s] if s.eq_ignore_ascii_case("off") => false,
        [s] if s.eq_ignore_ascii_case("on") => true,
        _ => return Err(error("expected W switch ON or OFF")),
    };
    Ok(Switch {
        p,
        n,
        // The sensing branch carries the sum of the parallel copies' currents.
        ron: card.get("ron", 1.) / multiplier,
        roff: b.switch_roff(card.value("roff")) / multiplier,
        threshold: card.get("it", 0.) * multiplier,
        hysteresis: card.get("ih", 0.) * multiplier,
        on,
        control: None,
    })
}

/// Select SPICE cards in lexical order. Predicates in disabled branches are lazy.
#[derive(Default)]
pub struct SpiceConditions(Vec<Conditional>);

struct Conditional {
    active: bool,
    remaining: bool,
    seen_else: bool,
}

impl SpiceConditions {
    pub fn select<E: From<crate::api::AmsError>>(
        &mut self,
        cmd: &str,
        predicate: impl FnOnce() -> std::result::Result<f64, E>,
    ) -> std::result::Result<bool, E> {
        let enabled = self.0.last().is_none_or(|branch| branch.active);
        match cmd {
            ".if" => {
                let yes = enabled && predicate()? != 0.;
                self.0.push(Conditional {
                    active: yes,
                    remaining: enabled && !yes,
                    seen_else: false,
                });
            }
            ".elseif" | ".else" => {
                let branch = self
                    .0
                    .last_mut()
                    .ok_or_else(|| error(format!("unexpected {cmd}")))?;
                if branch.seen_else {
                    return Err(error(if cmd == ".else" {
                        "duplicate .else"
                    } else {
                        ".elseif after .else"
                    })
                    .into());
                }
                let is_else = cmd == ".else";
                branch.active = branch.remaining && (is_else || predicate()? != 0.);
                branch.remaining &= !branch.active;
                branch.seen_else = is_else;
            }
            ".endif" => {
                self.0.pop().ok_or_else(|| error("unexpected .endif"))?;
            }
            _ => return Ok(enabled),
        }
        Ok(false)
    }

    pub fn finish(self) -> Result<()> {
        if self.0.is_empty() {
            Ok(())
        } else {
            Err(error("missing .endif"))
        }
    }
}

const BASIC_DIODE_PARAMETERS: &[&str] = &[
    "is", "n", "tnom", "xti", "eg", "rs", "bv", "ibv", "cjo", "vj", "m", "fc", "tt", "kf", "af",
];

fn diode_parameter(name: &str) -> Result<&str> {
    match name {
        "cj0" | "cj" => Ok("cjo"),
        "cjsw" => Ok("cjp"),
        "ikf" => Ok("ik"),
        "pb" => Ok("vj"),
        "mj" => Ok("m"),
        "trs1" => Ok("trs"),
        "tbv1" => Ok("tcv"),
        basic if BASIC_DIODE_PARAMETERS.contains(&basic) => Ok(name),
        "area" | "pj" | "jsw" | "ns" | "cjp" | "php" | "mjsw" | "fcs" | "isr" | "nr" | "ik"
        | "ikp" | "ikr" | "rsw" | "level" | "nbv" | "tlev" | "tlevc" | "tcv" | "cta" | "ctp"
        | "tpb" | "tphp" | "trs" | "trs2" | "jtun" | "jtunsw" | "ntun" | "xtitun" | "keg" => {
            Ok(name)
        }
        _ => Err(error(format!("unknown diode model parameter {name}"))),
    }
}

fn diode_model(isat: f64, vt: f64, get: impl Fn(&str) -> Option<f64>) -> Result<DiodeModel> {
    let ibv = get("ibv").unwrap_or(1e-3);
    if !ibv.is_finite() || ibv < 0. {
        return Err(error("diode IBV must be finite and positive or zero"));
    }
    Ok(DiodeModel {
        isat,
        vt,
        rs: get("rs").unwrap_or(0.),
        kf: get("kf").unwrap_or(0.),
        af: get("af").unwrap_or(1.),
        breakdown: get("bv").map(|bv| (bv, ibv)),
        foundry: None,
        capacitance: crate::DiodeCapacitance::new(
            get("cjo").unwrap_or(0.),
            get("vj").unwrap_or(1.),
            get("m").unwrap_or(0.5),
            get("fc").unwrap_or(0.5),
            get("tt").unwrap_or(0.),
        )?,
    })
}

// Expression evaluation can reject a non-finite value before the device sees it.
fn parameter_error(key: &str, value: &str, e: crate::api::AmsError) -> crate::api::AmsError {
    match e {
        crate::api::AmsError::ProtocolViolation(msg) => error(format!("{key}={value}: {msg}")),
        e => e,
    }
}

// Each built-in device has a short, fixed list of supported instance keys.
struct InstanceValues<const N: usize> {
    keys: &'static [&'static str; N],
    values: [Option<f64>; N],
    // Most MOS cards specify only W and L, the first two keys.
    used: usize,
}

impl<const N: usize> InstanceValues<N> {
    fn get(&self, key: &str) -> Option<&f64> {
        self.values[self.keys[..self.used].iter().position(|&k| k == key)?].as_ref()
    }

    fn contains_key(&self, key: &str) -> bool {
        self.get(key).is_some()
    }
}

fn instance_values<const N: usize>(
    args: &[&str],
    keys: &'static [&'static str; N],
) -> Result<InstanceValues<N>> {
    let mut values = [None; N];
    let mut used = 0;
    for (k, v) in pairs(args)? {
        let Some(i) = keys.iter().position(|&key| key == k) else {
            return Err(error(format!("unsupported instance parameter {k}")));
        };
        let value = number(v)?;
        if !value.is_finite() {
            return Err(error(format!("non-finite instance parameter {k}={value}")));
        }
        used = used.max(i + 1);
        if values[i].replace(value).is_some() {
            return Err(error(format!("duplicate instance parameter {k}")));
        }
    }
    Ok(InstanceValues { keys, values, used })
}

fn passive_factor<const N: usize>(
    v: &InstanceValues<N>,
    model: Option<&ModelCard>,
    temp: f64,
    tnom: f64,
) -> Result<f64> {
    let tc = |key| {
        v.get(key)
            .copied()
            .or_else(|| model?.value(key))
            .unwrap_or(0.)
    };
    let nominal = v
        .get("tnom")
        .copied()
        .or_else(|| model?.value("tnom"))
        .unwrap_or(tnom);
    check_temperature(nominal, "nominal temperature")?;
    let dt = temp - nominal;
    Ok(1. + dt * (tc("tc1") + dt * tc("tc2")))
}

// Preserve the local temperature through lowering, even for a zero TC.
// The same temperature determines both the resistance and its noise.
fn scalar_passive<const N: usize>(
    v: &InstanceValues<N>,
    nominal: f64,
    model: Option<&ModelCard>,
    ambient: f64,
    tnom: f64,
) -> Result<(f64, f64, f64)> {
    let key = v.keys[0];
    let temp = v.get("temp").copied().unwrap_or(ambient) + v.get("dtemp").copied().unwrap_or(0.);
    check_temperature(temp, "instance temperature")?;
    let factor = passive_factor(v, model, temp, tnom)?;
    let m = v.get("m").copied().unwrap_or(1.);
    let scale = v.get("scale").copied().unwrap_or(1.);
    crate::device::positive_parameter(key, "temperature factor", factor)?;
    crate::device::positive_parameter(key, "m", m)?;
    crate::device::positive_parameter(key, "scale", scale)?;
    let (value, derivative) = if key == "c" {
        (nominal * m, scale * m)
    } else {
        (nominal / m, scale / m)
    };
    Ok((value * scale * factor, temp + 273.15, derivative * factor))
}

fn stamp_resistor<'a>(
    builder: &mut CircuitBuilder,
    name: &str,
    nodes: (Node, Node),
    args: &[&str],
    lookup: impl Fn(&str) -> Option<&'a ModelCard>,
    scale: f64,
    instance_tnom: f64,
) -> Result<()> {
    let (pos, fields) = args.split_at(args.len() % 2);
    let model = pos.first().and_then(|name| lookup(name));
    if model.is_some_and(|card| !matches!(card.model_type.as_str(), "r" | "res")) {
        return Err(error("expected resistor model"));
    }
    let v = instance_values(
        fields,
        &[
            "r", "m", "tc1", "tc2", "temp", "dtemp", "scale", "l", "w", "tnom",
        ],
    )?;
    let dimensions = model.zip(v.get("l")).map(|(card, length)| {
        ResistorGeometry::bind(|key| card.value(key)).effective(
            *length,
            v.get("w").copied(),
            scale,
            builder.legacy_resistor_offsets,
        )
    });
    let nominal = match (model, pos, v.get("r")) {
        (None, [r], None) => stamp_number(r)?,
        (None, [_], Some(_)) => return Err(error("duplicate resistance")),
        (_, _, Some(&r)) => r,
        (Some(card), _, None) => {
            if let Some(r) = card
                .value("res")
                .filter(|_| card.get("rsh", 0.) == 0. || !v.contains_key("l"))
            {
                r
            } else {
                let sheet = card
                    .value("rsh")
                    .ok_or_else(|| error("expected RES or RSH"))?;
                let (length, width) =
                    dimensions.ok_or_else(|| error("sheet resistance requires L"))?;
                crate::device::positive_parameter("resistor", "effective length", length)?;
                crate::device::positive_parameter("resistor", "effective width", width)?;
                sheet * (length / width)
            }
        }
        _ => return Err(error("missing resistance")),
    };
    // Local model defaults are already bound to the card at declaration.
    // Only a resistor without a model takes TNOM from the instance scope.
    let tnom = if model.is_some() {
        builder.tnom.unwrap_or(27.)
    } else {
        instance_tnom
    };
    let (r, kelvin, derivative) =
        scalar_passive(&v, nominal, model, builder.temp_c.unwrap_or(27.), tnom)?;
    builder.resistor_at(nodes.0, nodes.1, r, kelvin);
    if let Some(card) = model {
        let (length, width) = dimensions.unwrap_or((1., 1.));
        if let Some(noise) = crate::ResistorNoise::from_model(
            |k| card.value(k),
            length,
            width,
            v.get("m").copied().unwrap_or(1.),
        )? {
            builder.set_last_resistor_noise(noise);
        }
    }
    builder.record_sens_resistor(name, nominal, derivative);
    Ok(())
}

/// One scalar capacitor or inductor at a deck point.
pub struct ScalarStorage {
    /// Value of a single copy at the nominal temperature.
    pub nominal: f64,
    /// Value used by the circuit, including temperature and parallel copies.
    pub effective: f64,
    /// Derivative of the effective value with respect to the nominal value.
    pub scale: f64,
    ic: Option<f64>,
}

fn scalar_storage(
    kind: char,
    pos: &[&str],
    fields: &[&str],
    temp: f64,
    tnom: f64,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<ScalarStorage> {
    let keys = if kind == 'c' {
        &["c", "tc1", "tc2", "dtemp", "m", "tnom", "ic"]
    } else {
        &["l", "tc1", "tc2", "dtemp", "m", "tnom", "ic"]
    };
    let v = instance_values(fields, keys)?;
    let nominal = match (pos, v.get(keys[0])) {
        ([], Some(&c)) => c,
        ([c], None) => stamp_number(c).or_else(|_| eval(c))?,
        ([_, _, ..], None) => eval(&pos.join(" "))?,
        _ => return Err(error(format!("expected one {kind} value"))),
    };
    let (effective, _, scale) = scalar_passive(&v, nominal, None, temp, tnom)?;
    // Parallel copies share the capacitor voltage and add winding currents.
    let mut ic = v.get("ic").copied();
    if kind == 'l' {
        ic = ic.map(|current| current * v.get("m").copied().unwrap_or(1.));
    }
    Ok(ScalarStorage {
        nominal,
        effective,
        scale,
        ic,
    })
}

fn semiconductor_cap(
    card: &ModelCard,
    args: &[&str],
    temp: f64,
    tnom: f64,
    scale: f64,
) -> Result<(f64, Option<f64>)> {
    if card.model_type != "c" {
        return Err(error("expected semiconductor capacitor model"));
    }
    let v = instance_values(
        args,
        &[
            "l", "w", "m", "scale", "tc1", "tc2", "ic", "dtemp", "c", "cap", "tnom",
        ],
    )?;
    let get = |k, d| v.get(k).copied().unwrap_or(d);
    if v.contains_key("c") && v.contains_key("cap") {
        return Err(error("duplicate instance capacitance"));
    }
    let fixed = v
        .get("c")
        .or_else(|| v.get("cap"))
        .copied()
        .or_else(|| card.value("cap"));
    let length = get("l", 0.);
    let l = length * scale - card.get("short", 0.);
    let default_width = card.get("defw", 10e-6);
    let w = v.get("w").map_or(default_width, |w| w * scale) - card.get("narrow", 0.);
    let factor = passive_factor(&v, Some(card), instance_temperature(&v, temp)?, tnom)?;
    let cj = card.get("cj", 0.);
    let cjsw = card.get("cjsw", 0.);
    let m = get("m", 1.);
    let instance_scale = get("scale", 1.);
    for (name, x) in [
        ("l", length),
        ("cap", fixed.unwrap_or(0.)),
        ("cj", cj),
        ("cjsw", cjsw),
        ("m", m),
    ] {
        if !x.is_finite() || x < 0. {
            return Err(error(format!(
                "capacitor {name} must be finite and nonnegative"
            )));
        }
    }
    for (name, x) in [
        ("w", get("w", default_width)),
        ("geometry scale", scale),
        ("scale", instance_scale),
        ("temperature factor", factor),
    ] {
        if !x.is_finite() || x <= 0. {
            return Err(error(format!(
                "capacitor {name} must be finite and positive"
            )));
        }
    }
    let nominal = if let Some(cap) = fixed {
        cap
    } else {
        for (name, x) in [("effective length", l), ("effective width", w)] {
            if !x.is_finite() || x < 0. {
                return Err(error(format!(
                    "capacitor {name} must be finite and nonnegative"
                )));
            }
        }
        cj * l * w + 2. * cjsw * (l + w)
    };
    let c = nominal * factor * instance_scale * m;
    if !c.is_finite() {
        return Err(error(
            "invalid semiconductor capacitor geometry or capacitance",
        ));
    }
    Ok((c, v.get("ic").copied()))
}

fn stamp_inductor(
    builder: &mut CircuitBuilder,
    (p, n): (Node, Node),
    name: &str,
    inductance: f64,
    ic: Option<f64>,
) -> Result<()> {
    if !inductance.is_finite() || inductance <= 0. {
        return Err(error(format!(
            "inductor {name}: inductance must be finite and positive, got {inductance:e} H"
        )));
    }
    let branch = builder.inductor(p, n, inductance);
    builder.branches.insert(name.to_owned(), branch);
    if let Some(current) = ic {
        if !current.is_finite() {
            return Err(error(format!("non-finite initial current on {name}")));
        }
        builder.ic(branch, current);
    }
    Ok(())
}

fn check_temperature(temp: f64, field: &str) -> Result<()> {
    if !temp.is_finite() || temp <= -273.15 {
        return Err(error(format!("{field} must exceed absolute zero")));
    }
    Ok(())
}

// SPICE TEMP overrides both the deck temperature and an instance DTEMP.
fn instance_temperature<const N: usize>(params: &InstanceValues<N>, ambient: f64) -> Result<f64> {
    let temp = params
        .get("temp")
        .copied()
        .unwrap_or_else(|| ambient + params.get("dtemp").copied().unwrap_or(0.));
    check_temperature(temp, "instance temperature")?;
    Ok(temp)
}

enum DiodeLaw {
    Basic,
    Scaled,
    Foundry,
}

// Keep sensitivity checks and stamping on the same junction law. AREA alone
// can scale a Shockley junction, but breakdown with geometry needs the full law.
fn diode_instance(card: &ModelCard, args: &[&str]) -> Result<(InstanceValues<6>, DiodeLaw)> {
    let instance = instance_values(args, &["area", "pj", "m", "off", "temp", "dtemp"])?;
    let basic = |k: &str| BASIC_DIODE_PARAMETERS.contains(&k);
    let unit_area = instance
        .get("area")
        .copied()
        .unwrap_or_else(|| card.get("area", 1.))
        == 1.;
    let law = if card.value("is") != Some(0.)
        && card.value("bv").is_none()
        && unit_area
        && !instance.contains_key("pj")
        && card.numeric.iter().all(|(k, _)| basic(k))
    {
        DiodeLaw::Basic
    } else if card.get("level", 1.) == 1.
        && card.get("is", 1e-14) > 0.
        && (card.value("bv").is_none() || unit_area)
        && !instance.contains_key("pj")
        && card
            .numeric
            .iter()
            .all(|(k, _)| basic(k) || matches!(k.as_str(), "level" | "area"))
    {
        DiodeLaw::Scaled
    } else {
        DiodeLaw::Foundry
    };
    Ok((instance, law))
}

fn stamp_diode<'a>(
    builder: &mut CircuitBuilder,
    (p, n): (crate::Node, crate::Node),
    name: &str,
    params: &[&str],
    mut copies: f64,
    lookup: impl Fn(&str) -> Option<&'a ModelCard>,
    mut temperatures: Option<(f64, f64)>,
) -> Result<()> {
    const K_OVER_Q: f64 = 1.380649e-23 / 1.602176634e-19;
    let card = params.first().and_then(|name| lookup(name));
    if let Some(card) = card {
        if card.model_type != "d" {
            return Err(error("expected diode model"));
        }
        let (instance, law) = diode_instance(card, &params[1..])?;
        if instance.contains_key("temp") || instance.contains_key("dtemp") {
            let (ambient, nominal) = temperatures.unwrap_or((27., 27.));
            temperatures = Some((instance_temperature(&instance, ambient)?, nominal));
        }
        if instance.get("off").is_some_and(|v| !matches!(*v, 0. | 1.)) {
            return Err(error("diode OFF must be zero or one"));
        }
        copies *= instance.get("m").copied().unwrap_or(1.);
        if !matches!(law, DiodeLaw::Basic) {
            let pget = |key, default| instance.get(key).copied().unwrap_or(default);
            let get = |key, default| card.get(key, default);
            let selector = |key, default, allowed: &[u8]| {
                let val = get(key, default);
                allowed
                    .iter()
                    .copied()
                    .find(|&n| f64::from(n) == val)
                    .ok_or_else(|| error(format!("unsupported diode {key}={val}")))
            };
            let tlev = selector("tlev", 0., &[0, 1, 2])?;
            let tnom = get("tnom", temperatures.map_or(27., |t| t.1));
            let vt = get("n", 1.) * K_OVER_Q * (tnom + 273.15);
            let mut model = diode_model(get("is", 1e-14), vt, |k| card.value(k))?;
            let process = crate::FoundryDiodeModel {
                area: pget("area", get("area", 1.)),
                pj: pget("pj", get("pj", 0.)),
                multiplier: copies,
                jsw: get("jsw", 0.),
                ns: card.value("ns"),
                cjp: get("cjp", 0.),
                php: get("php", 1.),
                mjsw: get("mjsw", 0.33),
                fcs: get("fcs", 0.5),
                isr: get("isr", 0.),
                nr: get("nr", 2.),
                jtun: get("jtun", 0.),
                jtunsw: get("jtunsw", 0.),
                ntun: get("ntun", 30.),
                xtitun: get("xtitun", 3.),
                keg: get("keg", 1.),
                ik: get("ik", 0.),
                ikr: get("ikr", 0.),
                ikp: get("ikp", 0.),
                rsw: card.value("rsw"),
                nbv: card.value("nbv"),
                level: selector("level", 1., &[1, 3])?,
                tnom,
                tlev,
                tlevc: selector("tlevc", 0., &[0, 1])?,
                eg: get("eg", if tlev == 2 { 1.16 } else { 1.11 }),
                xti: get("xti", 3.),
                tcv: get("tcv", 0.),
                cta: get("cta", 0.),
                ctp: get("ctp", 0.),
                tpb: get("tpb", 0.),
                tphp: get("tphp", 0.),
                trs: get("trs", 0.),
                trs2: get("trs2", 0.),
            };
            model.foundry = Some(process);
            let kelvin = temperatures.map_or(27., |t| t.0) + 273.15;
            // LEVEL=1 and positive geometry alone still describe one
            // Shockley junction. Retain model-card units for sensitivities.
            if matches!(law, DiodeLaw::Scaled) {
                let nominal = tnom + 273.15;
                if nominal <= 0. || kelvin <= 0. || vt <= 0. {
                    return Err(error("invalid diode temperature scaling"));
                }
                let log_scale =
                    process.log_saturation_scale(kelvin, nominal, vt / (K_OVER_Q * nominal));
                builder.temperature_scaled_diode(
                    p,
                    n,
                    model,
                    (kelvin, nominal),
                    log_scale,
                    copies,
                )?;
                builder.record_sens_diode(name, model.capacitance);
                return Ok(());
            }
            builder.diode_model_at(p, n, model, kelvin)?;
            builder.record_foundry_diode(name, model, kelvin);
            return Ok(());
        }
    } else if !matches!(params, [] | [_, _]) {
        return Err(error("expected diode model or IS VT"));
    }
    let params = if card.is_some() { &params[..1] } else { params };
    let param = |name: &str, default| card.map_or(default, |c| c.get(name, default));
    let (temp, tnom) = temperatures.unwrap_or((27., 27.));
    let nominal = param("tnom", tnom) + 273.15;
    let kelvin = temp + 273.15;
    let (nominal_is, vt_nom) = match params {
        [isat, vt] => (number(isat)?, number(vt)?),
        _ => {
            // Preserve the legacy compact Shockley default. The avalanche
            // slope needs the full thermal voltage even at the default 27 C.
            let thermal_voltage = if temperatures.is_none()
                && card.is_none_or(|c| c.value("tnom").is_none() && c.value("bv").is_none())
            {
                0.02585
            } else {
                K_OVER_Q * nominal
            };
            (param("is", 1e-14), param("n", 1.) * thermal_voltage)
        }
    };
    let ratio = kelvin / nominal;
    let vt = vt_nom * ratio;
    let emission = vt_nom / (K_OVER_Q * nominal);
    let log_is_scale =
        (ratio - 1.) * param("eg", 1.11) / vt + param("xti", 3.) / emission * detmath::log(ratio);
    let isat = nominal_is * detmath::exp(log_is_scale);
    if nominal <= 0. || !isat.is_finite() || !vt.is_finite() {
        return Err(error("invalid diode temperature scaling"));
    }
    let model = diode_model(nominal_is, vt_nom, |k| card.and_then(|c| c.value(k)))?;
    builder.temperature_scaled_diode(p, n, model, (kelvin, nominal), log_is_scale, copies)?;
    builder.record_sens_diode(name, model.capacitance);
    Ok(())
}

fn jfet_args(
    mut fields: &[&str],
    mut m: f64,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<(Vec<String>, f64)> {
    let mut args = vec![];
    let mut seen = std::collections::BTreeSet::new();
    while !fields.is_empty() {
        let key = fields[0].to_ascii_lowercase();
        let (key, value, rest) = match fields {
            [_, "=", value, rest @ ..] => (key.as_str(), *value, rest),
            [_, rest @ ..] if key == "off" => ("off", "1", rest),
            [value, rest @ ..] if seen.is_empty() => ("area", *value, rest),
            _ => return Err(error("invalid JFET instance parameters")),
        };
        if !seen.insert(key.to_string()) {
            return Err(error(format!("duplicate JFET parameter {key}")));
        }
        fields = rest;
        let v = eval(value)?;
        match key {
            "m" => m = hierarchy::combined_multiplier(m, v)?,
            "ic" => {
                let Some((vgs, tail)) = fields.split_first() else {
                    return Err(error("JFET ic requires vds,vgs"));
                };
                args.extend([
                    "vds".into(),
                    v.to_string(),
                    "vgs".into(),
                    eval(vgs)?.to_string(),
                ]);
                fields = tail;
            }
            "area" | "temp" | "dtemp" | "off" => args.extend([key.into(), v.to_string()]),
            _ => return Err(error(format!("unknown JFET instance parameter {key}"))),
        }
    }
    Ok((args, m))
}

// Keep the optional AREA positional in the flattened deck, followed by
// temperature pairs. Resolve DTEMP against the deck temperature at setup.
fn bjt_args(
    mut fields: &[&str],
    mut m: f64,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<(Vec<String>, f64)> {
    let mut args = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    while !fields.is_empty() {
        let (key, value, rest) = match fields {
            [key, "=", value, rest @ ..] => (key.to_ascii_lowercase(), *value, rest),
            [flag, rest @ ..] if flag.eq_ignore_ascii_case("off") => {
                // OFF requests the default zero-voltage Newton start.
                fields = rest;
                continue;
            }
            [value, rest @ ..] if !seen.contains("area") => ("area".into(), *value, rest),
            _ => return Err(error("invalid BJT instance parameters")),
        };
        if !seen.insert(key.clone()) {
            return Err(error(format!("duplicate BJT parameter {key}")));
        }
        let scalar = eval(value).map_err(|e| parameter_error(&format!("BJT {key}"), value, e))?;
        match key.as_str() {
            "m" => m = hierarchy::combined_multiplier(m, scalar)?,
            "area" => args.insert(0, scalar.to_string()),
            "temp" | "dtemp" => args.extend([key, scalar.to_string()]),
            _ => return Err(error(format!("unsupported BJT instance parameter {key}"))),
        }
        fields = rest;
    }
    Ok((args, m))
}

// AREA, junction temperature in kelvin, and whether it follows ambient.
// Both the ordinary stamp and the bipolar adjoint consume the same fields.
pub(crate) fn bjt_instance(args: &[&str], ambient: f64) -> Result<(f64, f64, bool)> {
    let (area, fields) = args.split_at(args.len() % 2);
    let area = area.first().map_or(Ok(1.), |v| number(v))?;
    let params = instance_values(fields, &["temp", "dtemp"])?;
    let temp = instance_temperature(&params, ambient)?;
    Ok((area, temp + 273.15, !params.contains_key("temp")))
}

fn bjt_pin_count(
    fields: &[&str],
    grouped: Option<usize>,
    known_model: impl Fn(&str) -> bool,
    numeric: impl Fn(&str) -> bool,
) -> Result<usize> {
    let end = fields
        .windows(2)
        .position(|w| w[1] == "=")
        .unwrap_or(fields.len());
    let (positional, named) = fields.split_at(end);
    // Exclude the start hint from the model/area count. A fourth terminal
    // can still precede a model actually named OFF.
    let positional = match positional {
        [rest @ .., flag]
            if flag.eq_ignore_ascii_case("off")
                && rest.len() >= 4
                && (rest.len() > 4
                    || grouped == Some(3)
                    || (grouped.is_none() && known_model(rest[3]))) =>
        {
            rest
        }
        _ => positional,
    };
    if named
        .windows(2)
        .any(|w| w[0].eq_ignore_ascii_case("area") && w[1] == "=")
    {
        let pins = positional.len().saturating_sub(1);
        if matches!(pins, 3 | 4) && grouped.is_none_or(|count| count == pins) {
            return Ok(pins);
        }
        return Err(error(
            "expected Q collector base emitter [substrate] model area=value",
        ));
    }
    let fields = positional;
    if let Some(pins) = grouped {
        if matches!(pins, 3 | 4) && matches!(fields.len().checked_sub(pins), Some(1 | 2)) {
            return Ok(pins);
        }
        return Err(error(
            "expected Q (collector base emitter [substrate]) model [area]",
        ));
    }
    match fields {
        [_, _, _, _] => Ok(3),
        // A non-finite literal fails expression evaluation. Keep it in the
        // AREA slot unless the final token actually names a substrate's model.
        [_, _, _, model, area]
            if known_model(model)
                && (numeric(area) || (!known_model(area) && number(area).is_ok())) =>
        {
            Ok(3)
        }
        [_, _, _, _, _] | [_, _, _, _, _, _] => Ok(4),
        _ => Err(error(
            "expected Q collector base emitter [substrate] model [area]",
        )),
    }
}

/// Allocation hints only. Counting a card must never resolve a terminal,
/// evaluate an argument, or change which card reports the first error.
#[derive(Default)]
pub(crate) struct SpiceCounts {
    pub elements: usize,
    pub resistors: usize,
    pub capacitors: usize,
    pub inductors: usize,
    pub voltages: usize,
    pub currents: usize,
    pub vccs: usize,
    pub vcvs: usize,
    pub switches: usize,
    pub branch_controls: usize,
    pub diodes: usize,
    pub jfets: usize,
    pub bjts: usize,
    pub mos: usize,
}

impl SpiceCounts {
    fn record(&mut self, kind: char) {
        match kind {
            'r' => self.resistors += 1,
            'c' => self.capacitors += 1,
            'l' => self.inductors += 1,
            'v' => self.voltages += 1,
            'i' => self.currents += 1,
            'g' => self.vccs += 1,
            'e' => self.vcvs += 1,
            'f' => {
                self.vccs += 1;
                self.branch_controls += 1;
            }
            'h' => {
                self.vcvs += 1;
                self.branch_controls += 1;
            }
            's' => self.switches += 1,
            'w' => {
                self.switches += 1;
                self.branch_controls += 1;
            }
            'd' => self.diodes += 1,
            'j' => self.jfets += 1,
            'q' => self.bjts += 1,
            'm' | 'n' => self.mos += 1,
            _ => return,
        }
        self.elements += 1;
    }
}

/// Physical-line state for one SPICE input. Blank lines and full-line
/// comments do not interrupt a continued card.
#[derive(Clone, Copy, Default)]
pub struct SpiceComments {
    quote: Option<char>,
    pending_path: bool,
    directive_dollar: bool,
    pins_left: usize,
    global: bool,
}

impl SpiceComments {
    /// Recognize a PDK variable at the start of a file operand. Expansion
    /// belongs to the CLI, but all readers must preserve the same token.
    pub fn pdk_variable(text: &str) -> Option<(&str, &str)> {
        let rest = text.strip_prefix('$')?;
        let (key, rest) = if let Some(braced) = rest.strip_prefix('{') {
            braced.split_once('}')?
        } else {
            rest.split_at(
                rest.find(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                    .unwrap_or(rest.len()),
            )
        };
        matches!(key, "PDK_ROOT" | "PDK").then_some((key, rest))
    }

    /// A dollar-prefixed LTspice supply can also be declared explicitly.
    pub fn ltspice_global(text: &str) -> bool {
        text.get(..3).is_some_and(|s| s.eq_ignore_ascii_case("$G_"))
    }

    /// A standalone dollar starts a comment even on a device card.
    pub fn dollar_comment(text: &str) -> bool {
        text.strip_prefix('$')
            .is_some_and(|tail| tail.is_empty() || tail.starts_with(char::is_whitespace))
    }

    /// In mixed-language inputs a trailing backslash can continue the
    /// previous card without a leading plus.
    pub fn card<'a>(&mut self, raw: &'a str, continued: bool) -> &'a str {
        self.line(raw, continued, |_, comment| comment)
    }

    /// The caller can override the standard dollar rule at an index in
    /// the trimmed line.
    pub fn line<'a>(
        &mut self,
        raw: &'a str,
        continued: bool,
        dollar_rule: impl Fn(usize, bool) -> bool,
    ) -> &'a str {
        let raw = raw.trim();
        if raw.is_empty() || raw.starts_with('*') {
            return raw;
        }
        if raw.starts_with(';')
            || raw.starts_with("//")
            || raw.starts_with('$') && dollar_rule(0, Self::dollar_comment(raw))
        {
            return "";
        }
        let args = if continued {
            raw
        } else if let Some(rest) = raw.strip_prefix('+') {
            rest.trim_start()
        } else {
            self.quote = None;
            let (cmd, args) = raw.split_once(char::is_whitespace).unwrap_or((raw, ""));
            self.pins_left = if [".subckt", ".macro", ".global", ".connect"]
                .iter()
                .any(|k| cmd.eq_ignore_ascii_case(k))
            {
                usize::MAX
            } else {
                hierarchy::pin_limit(cmd.as_bytes()[0].to_ascii_lowercase())
            };
            self.pending_path = cmd.eq_ignore_ascii_case("include")
                || cmd.eq_ignore_ascii_case(".include")
                || cmd.eq_ignore_ascii_case(".inc")
                || cmd.eq_ignore_ascii_case(".lib")
                || cmd.eq_ignore_ascii_case("pre_osdi");
            self.global = cmd.eq_ignore_ascii_case(".global");
            self.directive_dollar = cmd.starts_with('.')
                && (self.pending_path
                    || SpiceTemplate::is_control_end(cmd)
                    || [
                        ".endl", ".ends", ".eom", ".global", ".param", ".params", ".func",
                        ".control",
                    ]
                    .iter()
                    .any(|k| cmd.eq_ignore_ascii_case(k)));
            args.trim_start()
        };
        // Preserve device parameters such as $mfactor and dollars inside names.
        let attached = self.directive_dollar;
        let global = self.global;
        let path_start = self.pending_path.then_some(raw.len() - args.len());
        let dollar_comment = |i| {
            let comment = (i == 0 || raw[..i].ends_with(char::is_whitespace))
                && (attached || Self::dollar_comment(&raw[i..]))
                && !(global && Self::ltspice_global(&raw[i..]))
                && !(path_start == Some(i) && Self::pdk_variable(args).is_some());
            dollar_rule(i, comment)
        };
        // A .lib selector can arrive on the next line. Treat its first
        // operand as a path until the entire card is available.
        let mut path_end = 0;
        if let Some(start) = path_start {
            if let Some(first) = args.split_whitespace().next().filter(|s| {
                !s.starts_with(';')
                    && !matches!(*s, "//" | "\\")
                    && !(s.starts_with('$') && dollar_comment(start))
            }) {
                self.pending_path = false;
                if !first.starts_with(['\'', '"']) {
                    path_end = start + first.len();
                }
            }
        }
        let start = raw.len() - args.len();
        let card = self.trim_card(raw, path_end, start, dollar_comment);
        if self.pins_left != 0 {
            let fields = Self::pin_fields(card.get(start..).unwrap_or_default());
            self.pins_left = self
                .pins_left
                .saturating_sub(fields.take(self.pins_left).count());
        }
        card
    }

    // A comma can separate adjacent pins or stand alone between spaces.
    // Count the same nonempty fields on both sides of a continuation.
    fn pin_fields(args: &str) -> impl Iterator<Item = &str> {
        args.split(hierarchy::positional_separator)
            .filter(|field| !field.is_empty())
    }

    /// Keep doubled separators through path_end (the whole line for DSPF).
    pub fn trim_spice_comment<'a>(
        &mut self,
        raw: &'a str,
        path_end: usize,
        dollar_comment: impl Fn(usize) -> bool,
    ) -> &'a str {
        self.trim_card(raw, path_end, 0, dollar_comment)
    }

    fn trim_card<'a>(
        &mut self,
        raw: &'a str,
        path_end: usize,
        args_start: usize,
        dollar_comment: impl Fn(usize) -> bool,
    ) -> &'a str {
        if !raw.contains(['\'', '"', ';', '$']) && !raw.contains("//") {
            return raw;
        }
        // An attached dollar after a SPICE literal starts a comment.
        // Preserve dollars embedded in extracted names and file paths.
        let dollar = |i| {
            if i == 0 || raw[..i].ends_with(char::is_whitespace) {
                return dollar_comment(i);
            }
            // The same literal can be a pin name or a device value.
            // Named parameter values can follow variable-length X pins.
            let prefix = &raw[..i];
            i >= path_end
                && i >= args_start
                && (self.pins_left == 0
                    || prefix[args_start..].contains('=')
                    || Self::pin_fields(&prefix[args_start..])
                        .nth(self.pins_left)
                        .is_some())
                && raw[..i]
                    .rsplit(|c| hierarchy::positional_separator(c) || c == '=')
                    .next()
                    .is_some_and(|word| crate::expr::parse_scale(word).is_ok())
        };
        let mut comment = None;
        for (i, c) in raw.char_indices() {
            if let Some(q) = self.quote {
                if c == q {
                    // An apostrophe in a comment (e.g. "don't") is not
                    // the closing delimiter of the continued expression.
                    if comment.is_some()
                        && c == '\''
                        && raw[..i].ends_with(char::is_alphanumeric)
                        && raw[i + 1..].starts_with(char::is_alphanumeric)
                    {
                        continue;
                    }
                    self.quote = None;
                    comment = None;
                } else if comment.is_none()
                    && (c == ';'
                        || i >= path_end && raw[i..].starts_with("//")
                        || c == '$' && dollar(i))
                {
                    comment = Some(i);
                }
            } else if matches!(c, '\'' | '"') {
                self.quote = Some(c);
            } else if c == ';'
                || (i >= path_end && raw[i..].starts_with("//"))
                || c == '$' && dollar(i)
            {
                return raw[..i].trim_end();
            }
        }
        // Balanced literals protect delimiters. An open expression keeps
        // its quote across lines, but the physical comment ends here.
        comment.map_or(raw, |i| raw[..i].trim_end())
    }

    /// Only a one-operand .lib declares a section. Its unquoted label
    /// can end in an attached comment, unlike a library file name.
    pub fn finish(raw: &str) -> &str {
        if raw.starts_with('.') && raw.contains("//") {
            let mut words = raw.split_whitespace();
            if words.next().is_some_and(|s| s.eq_ignore_ascii_case(".lib"))
                && words.next().is_some_and(|s| {
                    !s.starts_with(['\'', '"'])
                        && (s.ends_with("//") || words.next().is_none_or(|s| s.starts_with('$')))
                })
            {
                return raw.split_once("//").unwrap().0.trim_end();
            }
        }
        raw
    }
}

impl SpiceTemplate {
    /// Strip comments on a standalone SPICE card.
    pub fn spice_line(raw: &str) -> &str {
        SpiceComments::finish(SpiceComments::default().card(raw, false))
    }

    /// Lowercase SPICE settings consumed by the solver or its front end.
    pub fn spice_solver_option(name: &str) -> bool {
        matches!(
            name,
            "temp"
                | "tnom"
                | "scale"
                | "wnflag"
                | "res2dw"
                | "defw"
                | "parhier"
                | "switch"
                | "reltol"
                | "abstol"
                | "vntol"
                | "epsmin"
                | "inilim"
                | "gmin"
                | "rshunt"
                | "cshunt"
                | "itl1"
                | "method"
                | "maxord"
                | "errpreset"
                | "trtol"
                | "chgtol"
                | "v_bypass"
                | "accurate"
                | "post"
                | "probe"
                | "ingold"
                | "plotwinsize"
                | "savecurrents"
                | "portnoise"
                | "trannoise_fmax"
                | "trannoise_seed"
                | "trannoise_scale"
                | "trannoise_flicker"
                | "trannoise_ticer"
        )
    }

    /// Compatibility settings with no effect on a Zams solve. Front ends
    /// can remove these without evaluating the right-hand side.
    pub fn spice_advisory_option(name: &str) -> bool {
        matches!(
            name,
            "klu"
                | "parser"
                | "warn"
                | "acct"
                | "noacct"
                | "list"
                | "node"
                | "opts"
                | "nopage"
                | "sparse"
                | "itl2"
                | "itl3"
                | "itl4"
                | "itl5"
                | "itl6"
                | "numdgt"
                | "pivtol"
                | "pivrel"
                | "gminsteps"
                | "srcsteps"
                | "interp"
                | "nomod"
                | "noinit"
                | "noopiter"
                | "maxwarns"
        )
    }
}

#[derive(Default)]
struct UnknownOptions(BTreeMap<String, Option<SourceLine>>);

impl UnknownOptions {
    fn record(&mut self, name: &str, origin: Option<&SourceLine>) {
        if !SpiceTemplate::spice_solver_option(name)
            && !SpiceTemplate::spice_advisory_option(name)
            && name != "savecurrent"
        {
            self.0.insert(name.into(), origin.cloned());
        }
    }

    fn check(self) -> Result<()> {
        if self.0.is_empty() {
            return Ok(());
        }
        let mut diagnostics = String::from("invalid SPICE options");
        for (name, origin) in self.0 {
            let message = match name.as_str() {
                "rseries" => "unknown .options name rseries. Place an explicit resistor in series with each inductor".into(),
                _ if name.starts_with("trannoise_") => format!("unsupported transient noise option {name}"),
                _ => format!("unknown .options name {name}, remove it or use a supported solver option"),
            };
            diagnostics.push('\n');
            diagnostics.push_str(&located(origin.as_ref(), error(message)).to_string());
        }
        Err(error(diagnostics))
    }
}

fn duplicate_name(
    kind: &str,
    name: &str,
    first: Option<&SourceLine>,
    second: Option<&SourceLine>,
) -> crate::api::AmsError {
    let mut message = format!("duplicate {kind} {name} in the same scope");
    if let Some(first) = first {
        message.push_str(&format!(" (first defined at {first})"));
    }
    located(second, error(message))
}

fn duplicate_element(
    name: &str,
    first: Option<&SourceLine>,
    second: Option<&SourceLine>,
) -> crate::api::AmsError {
    // Expanded names escape literal dots. Keep the full path in the message
    // and the established "duplicate element" wording for top-level resistors.
    let leaf = name.rsplit_once('.').map_or(name, |(_, leaf)| leaf);
    let kind = match leaf.as_bytes().first() {
        Some(b'r') if leaf != name => "resistor",
        Some(b'c') => "capacitor",
        Some(b'w') => "W instance",
        Some(b'x') => "subcircuit instance",
        _ => "element",
    };
    duplicate_name(kind, name, first, second)
}

fn apply_solver_options(
    builder: &mut CircuitBuilder,
    options: &BTreeMap<String, String>,
    parse: impl Fn(&str) -> Result<f64>,
) -> Result<f64> {
    let option = |key: &str, default| options.get(key).map_or(Ok(default), |v| parse(v));
    let [rel, abs, volt] = CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
    builder.set_newton_tolerances(
        option("reltol", rel)?,
        option("abstol", abs)?,
        option("vntol", volt)?,
    )?;
    builder.set_osdi_limits(option("epsmin", 1e-28)?, option("inilim", 0.)?)?;
    let gmin = option("gmin", CircuitBuilder::DEFAULT_GMIN)?;
    builder.set_netlist_gmin(gmin)?;
    if let Some(v) = options.get("rshunt") {
        let r = parse(v)?;
        if !r.is_finite() || r <= 0. || !r.recip().is_finite() {
            return Err(error("rshunt must be finite and positive"));
        }
        builder.rshunt = Some(r);
    }
    if let Some(v) = options.get("cshunt") {
        let c = parse(v)?;
        if !c.is_finite() || c < 0. {
            return Err(error("cshunt must be finite and nonnegative"));
        }
        builder.cshunt = (c > 0.).then_some(c);
    }
    if let Some(v) = options.get("defw") {
        let w = parse(v)?;
        crate::device::positive_parameter(".options", "defw", w)?;
        builder.defw = Some(w);
    }
    builder.legacy_resistor_offsets = match option("res2dw", 1.)? {
        0. => true,
        1. => false,
        value => return Err(error(format!("res2dw must be 0 or 1, got {value}"))),
    };
    if let Some(v) = options.get("itl1") {
        let count = parse(v)?;
        if count.fract() != 0. || !(1.0..=u32::MAX as f64).contains(&count) {
            return Err(error("itl1 must be a positive integer"));
        }
        builder.itl1 = Some(count as usize);
    }
    Ok(gmin)
}

// Adjacent ladder cards commonly reuse the preceding non-ground pin.
// Cards arrive in assembly order, so a cache hit can still be the
// earliest physical use of the terminal.
fn terminal<'a>(
    b: &mut CircuitBuilder,
    name: &'a str,
    loc: &SourceLine,
    last: &mut (&'a str, Node),
) -> Node {
    if matches!(name, "0" | "gnd") {
        return GROUND;
    }
    if last.0 != name {
        *last = (name, b.node_at(name, Some(loc)));
    } else {
        b.record_source_line(last.1, loc.clone());
    }
    last.1
}

fn field_syntax(text: &str) -> bool {
    text.bytes()
        .any(|b| matches!(b, b'(' | b')' | b'{' | b'}' | b'=' | b',' | b'\'' | b'"'))
}

// One literal per passive kind, keyed by the exact spelling. Do not
// memoize parameter expressions or substitute decimal-scale rounding.
#[derive(Default)]
struct Literal<'a>(Option<(&'a str, f64)>);

impl<'a> Literal<'a> {
    fn stamp(&mut self, text: &'a str) -> Result<f64> {
        if let Some((key, value)) = self.0 {
            if key == text {
                return Ok(value);
            }
        }
        let value = stamp_number(text)?;
        self.0 = Some((text, value));
        Ok(value)
    }
}

// A flat array can have millions of literal devices but only a handful
// of declarations. Let the hierarchy reader resolve the latter (including
// forward model references) and stamp the array in qualified name order.
// Anything outside this grammar, including a failed stamp, goes through
// the full reader for model selection, expression handling and diagnostics.
fn flat_mos(input: &str) -> Option<CircuitBuilder> {
    // Packed RC spans and physical lines in the general reader use u32.
    if input.len() > u32::MAX as usize {
        return None;
    }
    let mut loc = SourceLine {
        file: Path::new("<input>").into(),
        line: 0,
    };
    let folded = input.to_ascii_lowercase();
    let mut header = Vec::new();
    let mut body = Vec::with_capacity((input.len() / 32).min(1 << 20));
    let mut counts = SpiceCounts::default();
    for (i, (raw, lower)) in input.lines().zip(folded.lines()).enumerate() {
        let s = SpiceTemplate::spice_line(lower);
        if s.is_empty() || s.starts_with('*') {
            continue;
        }
        let kind = s.as_bytes()[0];
        if matches!(kind, b'r' | b'c' | b'm') {
            counts.record(char::from(kind));
            body.push((i + 1, s));
            continue;
        }
        match s.split_whitespace().next()? {
            ".end" => break,
            ".model" | ".option" | ".options" | ".temp" | ".tran" | ".param" | ".params" => (),
            _ if matches!(kind, b'v' | b'i') => (),
            _ => return None,
        }
        loc.line = i + 1;
        header.push((SpiceTemplate::spice_line(raw), Some(loc.clone())));
    }
    // Count even declarations conservatively against MAX_FLAT_ELEMENTS.
    if counts.mos == 0 || counts.elements + header.len() > 1 << 26 {
        return None;
    }
    let template = SpiceTemplate::from_stream(header.into_iter()).ok()?;
    let mut deck = hierarchy::single_point(template, &[], None).ok()?;
    // Exclude bins, escaped keys and names that could shadow a literal.
    for (name, model) in &deck.models {
        if !model.is_mos1()
            || !name.as_bytes().first()?.is_ascii_alphabetic()
            || !name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
        {
            return None;
        }
    }
    let scale = deck.option("scale", 1.).ok()?;
    // Merge the resolved sources back into the literal stream. In
    // particular, a voltage branch must follow a MOS private unknown.
    let sources = std::mem::take(&mut deck.elements);
    let mut b = deck.builtin_builder().ok()?;
    b.reserve_spice(&counts, false);
    let pins = body.iter().flat_map(|(_, s)| {
        s.split_whitespace()
            .skip(1)
            .take(if s.starts_with('m') { 4 } else { 2 })
    });
    bind_terminals(
        &mut b,
        pins.chain(
            sources
                .iter()
                .flat_map(|e| e.nodes.iter().map(String::as_str)),
        ),
    );
    let mut drives = HashMap::new();
    for (ordinal, e) in sources.iter().enumerate() {
        let line = e.location.as_ref()?.line;
        drives.insert(line, (ordinal, e));
        body.push((line, &e.name));
    }
    body.sort_unstable_by_key(|(_, s)| s.split_whitespace().next());
    let mut last = ("", GROUND);
    let mut args = Vec::with_capacity(8);
    let mut literals = [Literal::default(), Literal::default()];
    let mut names = std::collections::HashSet::with_capacity(body.len());
    for (line, s) in body {
        b.begin_instance(line);
        loc.line = line;
        if let Some(&(ordinal, e)) = drives.get(&line) {
            let [p, n] = e.nodes.as_slice() else {
                return None;
            };
            let p = b.node_at(p, Some(&loc));
            let n = b.node_at(n, Some(&loc));
            args.clear();
            args.extend(e.args.iter().map(String::as_str));
            let drive = source(&mut b, &args, deck.tran.unwrap_or((1e-12, 1.))).ok()?;
            let ac = e.ac.unwrap_or_default();
            match e.kind {
                'v' => {
                    let row = b.named_voltage(&e.name, p, n, drive, ac).ok()?;
                    b.record_source_line(row, loc.clone());
                }
                'i' => b
                    .named_current_scaled(&e.name, p, n, drive, ac, e.multiplier)
                    .ok()?,
                _ => return None,
            }
            b.record_sens_primitive(&e.name, e.kind, deck.ac_polar(ordinal));
            continue;
        }
        let mut words = s.split_whitespace();
        let name = words.next()?;
        let mos = name.starts_with('m');
        let mut pins = [GROUND; 4];
        if name.contains(['.', '%']) || !names.insert(name) {
            return None;
        }
        for pin in &mut pins[..if mos { 4 } else { 2 }] {
            let word = words.next()?;
            if field_syntax(word) || word.contains(['.', '%']) {
                return None;
            }
            *pin = terminal(&mut b, word, &loc, &mut last);
        }
        let value = words.next()?;
        if mos {
            let card = deck.models.get(value)?;
            args.clear();
            for pair in words {
                let (key, v) = pair.split_once('=')?;
                args.extend([key, v]);
            }
            card.stamp_mos1(&mut b, name, &pins, &args, scale, deck.meyer_mos1)
                .ok()?;
        } else {
            if words.next().is_some() || !number(value).ok()?.is_finite() {
                return None;
            }
            let v = literals[usize::from(name.starts_with('c'))]
                .stamp(value)
                .ok()?;
            if !v.is_finite() {
                return None;
            }
            if name.starts_with('r') {
                b.spice_resistor(pins[0], pins[1], v);
            } else if !b.stamp_capacitor(pins[0], pins[1], v) {
                continue;
            }
            b.record_sens_primitive(name, char::from(name.as_bytes()[0]), None);
        }
    }
    b.finish_instances();
    Some(b)
}

// Allocate the voltage domain before any branch, private device or
// generated unknown. NameArena IDs are intern handles, never row numbers.
fn bind_terminals<'a>(b: &mut CircuitBuilder, names: impl Iterator<Item = &'a str>) {
    let mut pins: Vec<_> = names.collect();
    pins.sort_unstable();
    pins.dedup();
    for pin in pins {
        b.node(pin);
    }
}

fn compact_fields<'a>(
    s: &'a str,
    grouped_card: bool,
    words: &mut Vec<&'a str>,
) -> Result<Option<usize>> {
    let mut grouped = None;
    words.clear();
    // Without grouping or field separators the full lexer produces
    // exactly the same fields as split_whitespace, including Unicode.
    if grouped_card && field_syntax(s) {
        let kind = s.as_bytes()[0];
        let fields =
            hierarchy::fields_with_pins(s, 1..hierarchy::pin_limit(kind).saturating_add(1))?;
        let (pins, count) = hierarchy::instance_fields(kind, &fields[1..])?;
        grouped = count;
        words.push(fields[0]);
        words.extend_from_slice(&pins);
    } else {
        words.extend(s.split_whitespace());
    }
    Ok(grouped)
}

pub fn parse_netlist(input: &str) -> Result<Circuit> {
    let template = SpiceTemplate::spectre(
        input,
        Path::new("<input>"),
        Path::new("."),
        &mut Default::default(),
    )?;
    // The compact reader has a single option and model namespace. Resolve
    // subcircuit declarations before collecting any of their local options.
    // MOS cards also need hierarchical model selection even in a flat deck.
    let mut physical_lines = 0;
    let mut fold_continuation = false;
    if template.is_some()
        || input.lines().any(|line| {
            physical_lines += 1;
            let line = line.trim_start();
            if hierarchy::ignored(line) {
                return false;
            }
            if line.starts_with('+') {
                return fold_continuation;
            }
            // Keep continued sources and indexed pins out of the compact
            // reader's waveform punctuation rewrite.
            fold_continuation = line.starts_with(['v', 'V', 'i', 'I']);
            if fold_continuation {
                if line.starts_with(['i', 'I'])
                    && SpiceTemplate::spice_line(line)
                        .split_once(char::is_whitespace)
                        .is_some_and(|(cmd, args)| SpiceTemplate::is_include(cmd, args.trim()))
                {
                    return true;
                }
                // PAT needs its final bit word intact while the six numeric
                // fields are evaluated in the parameter scope.
                if line
                    .split(|c: char| c.is_whitespace() || c == ',' || c == '(')
                    .filter(|field| !field.is_empty())
                    .skip(3)
                    .any(|field| field.eq_ignore_ascii_case("pat"))
                {
                    return true;
                }
                return line.contains('(')
                    && line.split_whitespace().skip(1).take(2).any(|pin| {
                        pin.split_once('(')
                            .is_some_and(|(name, tail)| hierarchy::bit_index(name, tail))
                    });
            }
            if !line.starts_with('.') {
                return false;
            }
            let mut fields = line.split_whitespace();
            let Some(cmd) = fields.next() else {
                return false;
            };
            fold_continuation =
                cmd.eq_ignore_ascii_case(".param") || cmd.eq_ignore_ascii_case(".params");
            cmd.eq_ignore_ascii_case(".subckt")
                || cmd.eq_ignore_ascii_case(".step")
                || SpiceTemplate::is_include(cmd, "")
                || (cmd.eq_ignore_ascii_case(".ic") && line.contains("))"))
                || (cmd.eq_ignore_ascii_case(".model")
                    && fields.nth(1).is_some_and(|ty| {
                        let kind = ty.split('(').next().unwrap_or_default();
                        kind.eq_ignore_ascii_case("nmos") || kind.eq_ignore_ascii_case("pmos")
                    }))
        })
    {
        let deck = match template {
            Some(template) => hierarchy::single_point(template, &[], None)?,
            None => {
                if let Some(builder) = flat_mos(input) {
                    return builder.build();
                }
                hierarchy::parse_untitled(input)?
            }
        };
        return deck.check_output(deck.builtin_builder()?.build()?);
    }
    let mut b = CircuitBuilder::new();
    let file: std::sync::Arc<Path> = std::sync::Arc::from(Path::new("<input>"));
    let mut ic = vec![];
    // Fold once. Card spans (including deferred IC and control names)
    // borrow this buffer through both passes. Preserve physical offsets even
    // inside .control and across continued model declarations.
    let folded = input.to_ascii_lowercase();
    let mut control = false;
    let mut model_line: Option<usize> = None;
    let mut lines: Vec<(Cow<'_, str>, bool)> = Vec::with_capacity(physical_lines);
    let mut comments = SpiceComments::default();
    for raw in folded.lines() {
        let s = comments.line(raw, false, |_, _| true);
        let grouped = s.starts_with(['j', 'q', 't', 'o', 'd', 'c', 'r', 'l', 'e', 'g', 'f', 'h']);
        let cmd = if s.starts_with('.') {
            s.split_whitespace().next()
        } else {
            None
        };
        // Fold only model continuations. Other cards retain the compact
        // reader's unexpected-continuation diagnostic.
        if !control && !s.is_empty() && !s.starts_with('*') {
            if let (Some(line), Some(rest)) = (model_line, s.strip_prefix('+')) {
                let model = lines[line].0.to_mut();
                model.push(' ');
                model.push_str(rest.trim_start());
                lines.push((Cow::Borrowed(""), false));
                continue;
            }
            model_line = (cmd == Some(".model")).then_some(lines.len());
        }
        match cmd {
            Some(".control") => control = true,
            Some(cmd) if SpiceTemplate::is_control_end(cmd) => {
                control = false;
                lines.push((Cow::Borrowed(""), false));
                continue;
            }
            _ => (),
        }
        let text = if control || s.starts_with('*') {
            Cow::Borrowed("")
        } else if grouped
            || matches!(
                cmd,
                Some(
                    ".param" | ".params" | ".model" | ".nodeset" | ".options" | ".option" | ".temp"
                )
            )
            || !s.contains(['(', ')', ',', '='])
        {
            Cow::Borrowed(s)
        } else if s.starts_with(['v', 'i']) && s.ends_with('=') {
            return Err(error("missing independent source value after ="));
        } else {
            Cow::Owned(s.replace(['(', ')', ',', '='], " "))
        };
        lines.push((text, grouped));
        if !control && cmd == Some(".end") {
            break;
        }
    }
    let mut models = BTreeMap::new();
    let mut model_lines = Vec::new();
    let mut params = expr::Definitions::new();
    let mut origins = BTreeMap::new();
    let mut options = BTreeMap::new();
    let mut unknown = UnknownOptions::default();
    let location = |i| SourceLine {
        file: file.clone(),
        line: i + 1,
    };
    let mut temperature = None;
    let mut option_temperature = None;
    let mut counts = SpiceCounts::default();
    for (line, (s, _)) in lines.iter().enumerate() {
        let Some(&kind) = s.as_bytes().first() else {
            continue;
        };
        // Rewriting punctuation can expose a leading space before a directive.
        if !matches!(kind, b'.' | b' ') {
            counts.record(char::from(kind));
            continue;
        }
        let mut words = s.split_whitespace();
        let Some(cmd) = words.next() else { continue };
        if cmd == ".end" {
            break;
        }
        counts.record(char::from(cmd.as_bytes()[0]));
        if matches!(cmd, ".param" | ".params") {
            let location = location(line);
            for (name, rhs) in hierarchy::parameter_card(&s[cmd.len()..])
                .map_err(|e| located(Some(&location), e))?
            {
                origins.insert(name.clone(), location.clone());
                params.insert(name, rhs);
            }
        }
        if cmd == ".temp" {
            let args = s[cmd.len()..].trim();
            let fields = hierarchy::fields(args).map_err(|e| located(Some(&location(line)), e))?;
            if !SweepGrid::scalar_temperature(&fields) {
                let deck = hierarchy::parse_untitled(input)?;
                return deck.check_output(deck.builtin_builder()?.build()?);
            }
            temperature = Some((args.to_owned(), line));
        }
        if matches!(cmd, ".option" | ".options") {
            let location = location(line);
            let at = |e| located(Some(&location), e);
            let fields = hierarchy::fields(s).map_err(at)?;
            let mut rest = &fields[1..];
            while let Some((key, value)) = hierarchy::next_option(&mut rest).map_err(at)? {
                unknown.record(&key, Some(&location));
                if let Some(value) = value {
                    if key == "temp" {
                        option_temperature = Some((value, line));
                    } else {
                        options.insert(key, value);
                    }
                }
            }
        }
        if cmd == ".model" {
            model_lines.push((line, s));
        }
    }
    unknown.check()?;
    let expose_temp = temperature.is_some();
    let temperature = temperature.or(option_temperature);
    if temperature.is_some() || params.contains_key("temper") {
        options.insert("temp".into(), "temper".into());
    }
    if let Some((t, line)) = temperature {
        if SpiceTemplate::bind_spice_temperature(&mut params, t, expose_temp) {
            origins.insert("temper".into(), location(line));
        }
    }
    // Resolve once, including unused declarations, just as the hierarchical
    // reader does. Repeated device values can share the resulting bindings.
    let empty = expr::ScopedValues::default();
    let bindings = expr::resolve(&empty, &params, &expr::Definitions::new(), &origins)?;
    let eval = |s: &str| expr::value(s, &bindings);
    let mut model_origins = HashMap::new();
    for (line, s) in model_lines {
        let fields = hierarchy::fields(s)?;
        let [_, model, kind, rest @ ..] = fields.as_slice() else {
            return Err(error("malformed .model"));
        };
        if let Some(first) = model_origins.insert(*model, line) {
            return Err(duplicate_name(
                ".model",
                model,
                Some(&location(first)),
                Some(&location(line)),
            ));
        }
        let card = hierarchy::compact_model(model, kind, rest, &bindings)
            .map_err(|e| located(Some(&location(line)), e))?;
        models.insert(*model, card);
    }
    let option = |key: &str| options.get(key).map(|v| eval(v)).transpose();
    let geometry_scale = option("scale")?.unwrap_or(1.);
    let branch_switch = options
        .get("switch")
        .map_or(Ok(false), |v| branch_switch_option(v))?;
    let temp = option("temp")?;
    let tnom = option("tnom")?;
    b.tnom = tnom;
    let temperatures = temp
        .or(tnom)
        .map(|_| (temp.unwrap_or(27.), tnom.unwrap_or(27.)));
    let (temp, tnom) = temperatures.unwrap_or((27., 27.));
    check_temperature(temp, "temperature")?;
    b.temp_c = Some(temp);
    apply_solver_options(&mut b, &options, eval)?;
    b.reserve_spice(&counts, branch_switch);
    let mut branch_controls = Vec::with_capacity(counts.branch_controls);
    let mut capacitor_count = 0;
    let mut words = Vec::with_capacity(8);
    let mut resistance = Literal::default();
    let mut capacitance = Literal::default();
    let mut last = ("", GROUND);
    let mut names = HashMap::with_capacity(counts.elements);
    let mut pins = Vec::new();
    let mut order = Vec::with_capacity(counts.elements);
    let mut directives = Vec::new();
    let mut location = location(0);
    for (line, (s, grouped_card)) in lines.iter().enumerate() {
        if s.is_empty() {
            continue;
        }
        let grouped = compact_fields(s, *grouped_card, &mut words)?;
        let w = &words;
        if w.is_empty()
            || w[0].starts_with('*')
            || matches!(
                w[0],
                ".model" | ".param" | ".params" | ".option" | ".options" | ".temp"
            )
        {
            continue;
        }
        if w[0] == ".end" {
            break;
        }
        location.line = line + 1;
        if !w[0].starts_with('.') {
            if let Some(first) = names.insert(w[0], location.line) {
                let first = SourceLine {
                    file: file.clone(),
                    line: first,
                };
                return Err(duplicate_element(
                    &escape_spice_name(w[0]),
                    Some(&first),
                    Some(&location),
                ));
            }
        }
        // Share the hierarchy reader's assignment and gain scaling rules.
        // It also checks ambiguous short diodes against all connections.
        let needs_hierarchy = match w[0].as_bytes()[0] {
            b'd' => {
                w.windows(2).any(|p| matches!(p, ["is" | "vt", "="]))
                    || hierarchy::bare_diode_node(&w[1..])
                        .and_then(|node| models.get(node))
                        .is_some_and(|model| model.model_type == "d")
            }
            b'f' | b'g' | b'h' => matches!(w.as_slice(), [.., "m", "=", _]),
            _ => false,
        };
        if needs_hierarchy {
            let deck = hierarchy::parse_untitled(input)?;
            return deck.check_output(deck.builtin_builder()?.build()?);
        }
        if w[0].starts_with('.') {
            directives.push((w[0], line, 0));
            continue;
        }
        // Use the very same pin grammar as the value pass. In particular
        // neither a BJT model nor a branch control is a voltage terminal.
        let kind = w[0].as_bytes()[0];
        let count = match kind {
            b'q' => bjt_pin_count(
                &w[1..],
                grouped,
                |s| models.contains_key(s),
                |s| eval(s).is_ok(),
            )
            .map_err(|e| error(format!("line {}: {e}", line + 1)))?,
            b'j' => 3,
            b'o' => w.len().saturating_sub(2),
            b'e' | b'g' if w.get(3) == Some(&"poly") => {
                let poly = hierarchy::linear_poly(&w[1..])
                    .map_err(|e| error(format!("line {}: {e}", line + 1)))?;
                pins.extend(poly.pins);
                0
            }
            b'e' | b'g' | b's' | b't' => 4,
            _ => 2,
        };
        pins.extend(w.iter().skip(1).take(count).copied());
        order.push((w[0], line, capacitor_count));
        capacitor_count += usize::from(kind == b'c');
    }
    bind_terminals(&mut b, pins.into_iter());
    order.sort_unstable_by_key(|&(name, ..)| name);
    for (_, line, capacitor_count) in directives.into_iter().chain(order) {
        let (s, grouped_card) = &lines[line];
        let grouped = compact_fields(s, *grouped_card, &mut words)?;
        let w = &words;
        location.line = line + 1;
        let parse = || -> Result<()> {
            if w[0] == ".nodeset" {
                return hierarchy::nodeset(
                    &hierarchy::fields(s)?[1..],
                    &mut b.nodeset,
                    str::to_owned,
                    eval,
                );
            }
            if w[0] == ".ic" {
                for entry in w[1..].chunks(3) {
                    if let [kind, name, value] = entry {
                        let value = number(value)?;
                        if !value.is_finite() {
                            return Err(error(format!("non-finite initial condition for {name}")));
                        }
                        ic.push((*kind, *name, value, line + 1))
                    } else {
                        return Err(error("malformed .ic"));
                    }
                }
                return Ok(());
            }
            if w[0].starts_with('+') {
                return Err(error("unexpected continuation"));
            }
            if w.len() < 3 {
                return Err(error("missing terminals"));
            }
            b.begin_instance(line);
            let p = terminal(&mut b, w[1], &location, &mut last);
            let n = terminal(&mut b, w[2], &location, &mut last);
            let args = &w[3..];
            let passive_model = |name: &str| {
                models.get_key_value(name).filter(|_| {
                    !params.contains_key(name)
                        || SpiceTemplate::spice_passive_value(args) != Some(name)
                })
            };
            let mut polar = None;
            match (w[0].as_bytes()[0], args) {
                (b'o', [rest @ .., model]) => {
                    if grouped.is_some_and(|count| count != rest.len() + 2) {
                        return Err(error("O line terminal group disagrees with pin list"));
                    }
                    let mut nodes = vec![p, n];
                    nodes.extend(rest.iter().map(|s| b.node_at(s, Some(&location))));
                    add_line(
                        &mut b,
                        &nodes,
                        models.get(model),
                        1.,
                        w[0],
                        Some(&location),
                        false,
                    )?;
                }
                (b't', [p2, n2, opts @ ..]) => {
                    let q = b.node_at(p2, Some(&location));
                    let m = b.node_at(n2, Some(&location));
                    let fields = hierarchy::assignments(opts)?;
                    let params = fields.iter().map(|(k, v)| (k.as_str(), v.as_str()));
                    add_tline(
                        &mut b,
                        [p, n, q, m],
                        params,
                        eval,
                        1.,
                        false,
                        (w[0], Some(&location)),
                    )?;
                }
                (b'r', [r]) if passive_model(r).is_none() => {
                    b.spice_resistor(p, n, resistance.stamp(r).or_else(|_| eval(r))?)
                }
                (b'r', args) => {
                    let values = hierarchy::resistor_args(
                        args,
                        |key| passive_model(key).map(|(&name, _)| name),
                        eval,
                    )?;
                    let args: Vec<_> = values.iter().map(String::as_str).collect();
                    return stamp_resistor(
                        &mut b,
                        w[0],
                        (p, n),
                        &args,
                        |key| models.get(key),
                        geometry_scale,
                        tnom,
                    );
                }
                (b'd', [model, rest @ ..])
                    if models.contains_key(model) && rest.first() != Some(&"=") =>
                {
                    let mut values = vec![(*model).to_owned()];
                    hierarchy::model_instance_args(b'd', rest, &mut values, eval)?;
                    let fields: Vec<_> = values.iter().map(String::as_str).collect();
                    stamp_diode(
                        &mut b,
                        (p, n),
                        w[0],
                        &fields,
                        1.,
                        |k| models.get(k),
                        temperatures,
                    )?;
                }
                (b'c', [c]) if passive_model(c).is_none() => {
                    if !b.stamp_capacitor(p, n, capacitance.stamp(c).or_else(|_| eval(c))?) {
                        return Ok(());
                    }
                }
                (b'c', args) => {
                    let end = args
                        .windows(2)
                        .position(|w| w[1] == "=")
                        .unwrap_or(args.len());
                    let (pos, rest) = args.split_at(end);
                    let mut values = Vec::new();
                    hierarchy::model_instance_args(b'c', rest, &mut values, eval)?;
                    let model = match pos {
                        [name] => passive_model(name).map(|(_, card)| card),
                        [a, b] if models.contains_key(a) || models.contains_key(b) => {
                            let (name, cap) = if models.contains_key(a) {
                                (a, b)
                            } else {
                                (b, a)
                            };
                            values.extend(["c".into(), eval(cap)?.to_string()]);
                            Some(
                                models
                                    .get(name)
                                    .ok_or_else(|| error(format!("unknown model {name}")))?,
                            )
                        }
                        _ => None,
                    };
                    let fields: Vec<_> = values.iter().map(String::as_str).collect();
                    let (c, ic) = if let Some(card) = model {
                        semiconductor_cap(card, &fields, temp, tnom, geometry_scale)?
                    } else {
                        let cap = scalar_storage('c', pos, &fields, temp, tnom, eval)?;
                        (cap.effective, cap.ic)
                    };
                    let stamped = if model.is_some() {
                        b.semiconductor_capacitor(p, n, c)
                    } else {
                        b.stamp_capacitor(p, n, c)
                    };
                    if let Some(volts) = ic {
                        b.record_capacitor_ic(p, n, c, (capacitor_count, w[0], volts));
                    }
                    if !stamped {
                        return Ok(());
                    }
                }
                (b'l', args) => {
                    let args = args.strip_prefix(&["l", "="]).unwrap_or(args);
                    let (l, ic) = hierarchy::inductor_args(args);
                    // Preserve the historical rounding of literal inductances.
                    let inductance = stamp_number(&l).or_else(|_| eval(&l))?;
                    stamp_inductor(
                        &mut b,
                        (p, n),
                        w[0],
                        inductance,
                        ic.as_deref().map(eval).transpose()?,
                    )?;
                }
                (b'i', [.., "m", copies]) => {
                    let multiplier = hierarchy::combined_multiplier(1., eval(copies)?)?;
                    let (element, excitation) =
                        hierarchy::multiplied_current(&w[..w.len() - 2], multiplier)?;
                    polar = excitation;
                    let args = element.args.iter().map(String::as_str).collect::<Vec<_>>();
                    let s = source(&mut b, &args, (1e-12, 1.))?;
                    b.named_current_scaled(
                        w[0],
                        p,
                        n,
                        s,
                        element.ac.unwrap_or_default(),
                        multiplier,
                    )?;
                }
                (kind @ (b'v' | b'i'), args) => {
                    let (bias, ac) = split_ac(args);
                    polar = ac
                        .map(|fields| {
                            let values = fields
                                .iter()
                                .map(|v| number(v))
                                .collect::<Result<Vec<_>>>()?;
                            ac_polar(&values)
                        })
                        .transpose()?;
                    let ac = polar.map(ac_phasor).unwrap_or_default();
                    let s = source(&mut b, &bias, (1e-12, 1.))?;
                    if kind == b'v' {
                        b.named_voltage(w[0], p, n, s, ac)?;
                    } else {
                        b.named_current(w[0], p, n, s, ac)?;
                    }
                }
                (k @ (b'g' | b'e'), ["poly", dim, ..]) if dim.starts_with('(') => {
                    let poly = hierarchy::linear_poly(&w[1..])?;
                    let mut pins = vec![p, n];
                    pins.extend(poly.pins[2..].iter().map(|s| b.node_at(s, Some(&location))));
                    stamp_linear_poly(&mut b, w[0], &pins, &poly.coefficients, k == b'e', eval)?;
                }
                (k @ (b'g' | b'e'), [cp, cn, g]) => {
                    let c = b.node_at(cp, Some(&location));
                    let d = b.node_at(cn, Some(&location));
                    let gain = eval(g)?;
                    stamp_voltage_gain(&mut b, w[0], (p, n), (c, d), gain, k == b'e')?;
                }
                (k @ (b'f' | b'h'), [control, g]) => {
                    let gain = eval(g)?;
                    let source = BranchControl::gain(&mut b, w[0], (p, n), gain, k == b'h')?;
                    branch_controls.push((source, *control, location.clone()));
                }
                (b'j', [source, model, rest @ ..]) => {
                    let s = b.node_at(source, Some(&location));
                    let (params, m) = jfet_args(rest, 1., eval)?;
                    let refs = params.iter().map(String::as_str).collect::<Vec<_>>();
                    let card = models
                        .get(model)
                        .ok_or_else(|| error(format!("unknown JFET model {model}")))?;
                    b.netlist_jfet([p, n, s], card, &refs, m, (temp, tnom))?;
                }
                (b'q', _) => {
                    let fields = &w[1..];
                    let pins = bjt_pin_count(
                        fields,
                        grouped,
                        |s| models.contains_key(s),
                        |s| eval(s).is_ok(),
                    )?;
                    let model = fields[pins];
                    let (params, multiplier) = bjt_args(&fields[pins + 1..], 1., eval)?;
                    let args = params.iter().map(String::as_str).collect::<Vec<_>>();
                    let e = b.node_at(fields[2], Some(&location));
                    let sub = if pins == 4 {
                        b.node_at(fields[3], Some(&location))
                    } else {
                        GROUND
                    };
                    let card = models
                        .get(model)
                        .ok_or_else(|| error(format!("unknown BJT model {model}")))?;
                    let device = card.bjt(&mut b, [p, n, e, sub], tnom, &args)?;
                    b.netlist_bjt(device, multiplier)?;
                }
                (b'd', args) => {
                    let (args, copies) = match args {
                        [rest @ .., "m", "=", value] => (rest, eval(value)?),
                        _ => (args, 1.),
                    };
                    stamp_diode(
                        &mut b,
                        (p, n),
                        w[0],
                        args,
                        copies,
                        |k| models.get(k),
                        temperatures,
                    )?;
                }
                (b'w', [control, model, state @ ..]) => {
                    let switch = current_switch(&b, models.get(model), p, n, state, 1.)?;
                    let index = add_switch(&mut b, w[0], branch_switch, switch);
                    branch_controls.push((
                        BranchControl::Switch(index),
                        *control,
                        location.clone(),
                    ));
                }
                (b's', [cp, cn, params @ ..]) => {
                    let (ron, roff, threshold, hysteresis) = match params {
                        [a, b, c, d] => (number(a)?, number(b)?, number(c)?, number(d)?),
                        [name] | [name, "on" | "off"] => {
                            let card = models
                                .get(name)
                                .ok_or_else(|| error("unknown switch model"))?;
                            if card.model_type != "sw" {
                                return Err(error("expected SW model"));
                            }
                            (
                                card.get("ron", 1.),
                                b.switch_roff(card.value("roff")),
                                card.get("vt", 0.),
                                card.get("vh", 0.),
                            )
                        }
                        _ => return Err(error("expected switch parameters")),
                    };
                    let control = Some((
                        b.node_at(cp, Some(&location)),
                        b.node_at(cn, Some(&location)),
                    ));
                    add_switch(
                        &mut b,
                        w[0],
                        branch_switch,
                        Switch {
                            p,
                            n,
                            ron,
                            roff,
                            threshold,
                            hysteresis,
                            control,
                            on: matches!(params, [_, "on"]),
                        },
                    );
                }
                _ => return Err(error(format!("unsupported or malformed element {}", w[0]))),
            }
            b.record_sens_primitive(w[0], char::from(w[0].as_bytes()[0]), polar);
            if let Some(&branch) = b.branches.get(w[0]) {
                b.record_source_line(branch, location.clone());
            }
            Ok(())
        };
        let mut parse = parse;
        parse().map_err(|e| error(format!("line {}: {e}", line + 1)))?;
    }
    b.finish_instances();
    for (device, control, loc) in branch_controls {
        device
            .bind(&mut b, control)
            .map_err(|e| located(Some(&loc), e))?;
    }
    let mut assigned = BTreeMap::new();
    for (kind, name, v, line) in ic {
        let n = match kind {
            "v" => b
                .probe_node(name)
                .ok_or_else(|| error(format!("unknown .ic node {name}")))?,
            "i" => *b
                .branches
                .get(name)
                .ok_or_else(|| error("unknown IC branch"))?,
            _ => return Err(error("expected V or I in .ic")),
        };
        if n == GROUND {
            return Err(error("cannot initialize ground"));
        }
        if let Some(previous) = assigned.insert(n, v) {
            if previous != v {
                return Err(error(format!(
                    "line {line}: conflicting initial conditions for {name}"
                )));
            }
            continue;
        }
        if kind == "v" {
            b.spice_ic(n, v);
            b.record_ic_line(
                n,
                SourceLine {
                    file: file.clone(),
                    line,
                },
            );
        } else {
            b.ic(n, v);
        }
    }
    b.build()
}

pub(crate) fn located(
    source: Option<&SourceLine>,
    e: crate::api::AmsError,
) -> crate::api::AmsError {
    match (source, e) {
        (Some(loc), crate::api::AmsError::ProtocolViolation(msg)) => error(format!("{loc}: {msg}")),
        (Some(loc), e) => error(format!("{loc}: {e}")),
        (None, e) => e,
    }
}

mod expr;
mod hierarchy;
mod model_value;
mod models;
pub use model_value::{passive_parameter, ModelSchema, ModelToken};
mod resistor;
pub use resistor::ResistorGeometry;
mod mos1;
mod spectre;
pub use hierarchy::SpiceTemplate;

/// Return the first instance of a candidate terminal path at any depth.
/// Callers resolve explicit ports first and check the instance in scope.
/// DSPF pin taps containing ':' are literal names.
pub fn spice_terminal_instance(name: &str) -> Option<&str> {
    let (instance, rest) = name.split_once('.')?;
    (!rest.is_empty() && !name.contains(':')).then_some(instance)
}

/// Encode a literal SPICE identifier as one component of a dotted path.
pub fn escape_spice_name(name: &str) -> std::borrow::Cow<'_, str> {
    if name.contains(['.', '%']) {
        name.replace('%', "%25").replace('.', "%2e").into()
    } else {
        name.into()
    }
}
mod grid;
pub use grid::SweepGrid;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, PartialEq)]
pub struct ModelCard {
    pub model_type: String,
    pub numeric: Vec<(String, f64)>,
    pub strings: Vec<(String, String)>,
}

fn mos_geometry_factor(key: &str, scale: f64) -> f64 {
    match key {
        "w" | "l" | "ps" | "pd" | "sa" | "sb" | "sd" | "sc" => scale,
        "as" | "ad" => scale * scale,
        _ => 1.,
    }
}

impl ModelCard {
    // SPICE level cards use the deck scale. Direct native descriptors
    // receive SI geometry, as supplied by front ends that already scaled it.
    fn scaled_mos(&self) -> bool {
        matches!(self.model_type.as_str(), "nmos" | "pmos")
            && crate::circuit::Bsim::from_card(&self.model_type, &self.numeric).is_some()
    }

    /// Whether an M instance uses the built-in MOS1 stamp. This covers
    /// lowered Spectre MOS1 cards and SPICE NMOS/PMOS cards whose last
    /// numeric `level` is 1 or omitted.
    pub fn is_mos1(&self) -> bool {
        matches!(self.model_type.as_str(), "__cli_nmos1" | "__cli_pmos1")
            || (matches!(self.model_type.as_str(), "nmos" | "pmos")
                && self
                    .numeric
                    .iter()
                    .rev()
                    .find(|(k, _)| k == "level")
                    .is_none_or(|(_, level)| *level == 1.))
    }

    fn numeric_parameter<'a>(&self, key: &'a str) -> Result<&'a str> {
        let (kind, key) = match self.model_type.as_str() {
            "d" => ("diode", diode_parameter(key)?),
            kind @ ("r" | "res" | "c") => {
                let name = if kind == "c" { "capacitor" } else { "resistor" };
                let (canonical, _) = passive_parameter(kind, key)
                    .ok_or_else(|| error(format!("unsupported {name} model parameter {key}")))?;
                (name, canonical)
            }
            "csw" => {
                if !matches!(key, "ron" | "roff" | "it" | "ih") {
                    return Err(error(format!("unknown CSW model parameter {key}")));
                }
                ("CSW", key)
            }
            "sw" => {
                if !matches!(key, "ron" | "roff" | "vt" | "vh") {
                    return Err(error(format!(
                        "unknown SW model parameter {key} (expected ron, roff, vt or vh)"
                    )));
                }
                ("SW", key)
            }
            "mtl" => ("MTL", key),
            "ltra" => {
                if !matches!(key, "r" | "l" | "g" | "c" | "len" | "rs" | "gd") {
                    return Err(error(format!("unsupported LTRA parameter {key}")));
                }
                ("LTRA", key)
            }
            "njf" | "pjf" => (
                "JFET",
                match key {
                    "vt0" => "vto",
                    "tref" => "tnom",
                    _ => key,
                },
            ),
            "npn" | "pnp" => ("BJT", if key == "tref" { "tnom" } else { key }),
            _ => return Ok(key),
        };
        // Distinct spellings can still name the same device parameter.
        if self.value(key).is_some() {
            return Err(error(format!("duplicate {kind} model parameter {key}")));
        }
        Ok(key)
    }

    fn validate_jfet(&self) -> Result<()> {
        if matches!(self.model_type.as_str(), "njf" | "pjf") {
            for (k, v) in &self.numeric {
                let valid = match k.as_str() {
                    "level" if *v != 1. => {
                        return Err(error(format!(
                            "unsupported JFET level={v}, expected level 1"
                        )))
                    }
                    "level" | "vto" | "tcv" | "vtotc" | "bex" | "betatce" | "xti" | "af" | "b"
                    | "lambda" => true,
                    "nlev" => matches!(*v, 0. | 1. | 2.),
                    "tnom" => *v > -273.15,
                    "pb" | "n" => *v > 0.,
                    "beta" | "rd" | "rs" | "is" | "cgd" | "cgs" | "kf" | "fc" | "eg" => *v >= 0.,
                    _ => false,
                };
                if !valid || !v.is_finite() {
                    return Err(error(format!(
                        "invalid or unsupported JFET model parameter {k}={v}"
                    )));
                }
            }
        }
        Ok(())
    }

    fn bjt_model(&self) -> Result<BjtModel> {
        let mut model = BjtModel::default();
        for (key, value) in &self.numeric {
            model.set(key, *value)?;
        }
        if let Some((key, _)) = self.strings.first() {
            return Err(error(format!("invalid BJT model parameter {key}")));
        }
        Ok(model)
    }

    fn bjt(
        &self,
        builder: &mut CircuitBuilder,
        nodes: [crate::Node; 4],
        tnom: f64,
        args: &[&str],
    ) -> Result<Bjt> {
        let (area, kelvin, _) = bjt_instance(args, builder.temp_c.unwrap_or(27.))?;
        let kind = BjtType::from_model(&self.model_type)
            .ok_or_else(|| error("expected NPN or PNP model"))?;
        let mut model = self.bjt_model()?;
        model.set("tnom", self.get("tnom", tnom))?;
        Bjt::with_prime_nodes(kind, nodes, model, kelvin, area, || builder.private_node())
    }

    fn value(&self, key: &str) -> Option<f64> {
        self.numeric
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, v)| *v)
    }
    fn get(&self, key: &str, default: f64) -> f64 {
        self.value(key).unwrap_or(default)
    }
}
/// A logical card after continuation folding. Generated declarations may omit their origin.
#[derive(Clone, Debug)]
pub struct SpiceLine {
    pub text: String,
    pub source: Option<SourceLine>,
}

/// A primitive after hierarchy expansion and numeric parameter substitution.
#[derive(Clone, Debug)]
pub struct SpiceElement {
    pub location: Option<SourceLine>,
    pub kind: char,
    pub name: String,
    pub nodes: Vec<String>,
    pub args: Vec<String>,
    /// Parallel copies for J, Q, bare/inline D, S, W, T, O, I, scalar R/C/L
    /// and G/F/H gains. Current, scalar passive and gain arguments already
    /// include this factor (as an M field for temperature-dependent L).
    /// Diode IS and replacement DC biases are per copy.
    pub multiplier: f64,
    /// Small-signal excitation of an independent voltage or current source.
    pub ac: Option<Complex64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct DcSweep {
    pub source: String,
    pub start: f64,
    pub stop: f64,
    pub step: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TfAnalysis {
    /// Differential voltage or current through an independent voltage source.
    pub output: SensOutput,
    pub input: String,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NoiseSweep {
    pub output: (String, String),
    pub input: String,
    pub sweep: AcSweep,
}
impl NoiseSweep {
    /// Resolve both voltage terminals against the assembled circuit. Only an
    /// omitted reference in the original card defaults to ground.
    pub fn resolve_output(&self, c: &Circuit) -> Result<(crate::Node, crate::Node)> {
        let (p, n) = &self.output;
        voltage_output(c, p, n)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct SensAnalysis {
    /// Flattened voltage node pair or current branch readout.
    pub output: SensOutput,
    /// None selects the DC operating point.
    pub sweep: Option<AcSweep>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum SensOutput {
    Voltage(String, String),
    Current(String),
}
fn voltage_output(c: &Circuit, p: &str, n: &str) -> Result<(crate::Node, crate::Node)> {
    let output = c
        .probe_node(p)
        .ok_or_else(|| error(format!("unknown output node {p}")))?;
    let reference = c
        .probe_node(n)
        .ok_or_else(|| error(format!("unknown output reference node {n}")))?;
    Ok((output, reference))
}
impl SensOutput {
    pub fn resolve(&self, c: &Circuit) -> Result<(crate::Node, crate::Node)> {
        match self {
            Self::Voltage(p, n) => voltage_output(c, p, n),
            Self::Current(b) => Ok((
                c.branch(b)
                    .ok_or_else(|| error(format!("unknown output branch {b}")))?,
                GROUND,
            )),
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct StbSweep {
    pub probe: String,
    pub sweep: AcSweep,
}
#[derive(Clone, Debug, Default)]
pub struct SpiceDeck {
    // Only the restart reader may request the pre-SlotMap row layout.
    legacy_checkpoint_order: bool,
    /// A top-level SPICE terminal used the GND spelling of node zero.
    pub named_ground: bool,
    pub instance_cells: BTreeMap<String, String>,
    /// Select before building a circuit. Source phasors and analysis cards
    /// alone do not identify the solve that will use it.
    pub series_branch_mode: crate::SeriesBranchMode,
    pub frequency_lines: bool,
    /// Retain the charge derivative of scalar zero-farad cards when building
    /// a sensitivity circuit. Ordinary simulations omit these open branches.
    pub retain_zero_capacitance: bool,
    /// Open scalar capacitor cards with a negative value of at most this
    /// magnitude in farads and reject larger ones. `None` keeps every sign
    /// and requires a positive semidefinite capacitance matrix.
    pub negative_cap_clamp: Option<f64>,
    /// Select SPICE differential gate capacitances for level-one MOS cards.
    /// Library callers retain conservative charges unless they opt in.
    pub meyer_mos1: bool,
    /// Effective top-level parameters at this sweep point.
    pub parameters: BTreeMap<String, f64>,
    pub options: BTreeMap<String, String>,
    /// Qualified names in lexical key order. Mutable access detaches just that name.
    pub models: models::ModelTable,
    /// Evaluated LMIN, LMAX, WMIN, WMAX by qualified model name. Front ends
    /// can offer these selection bounds to descriptors that declare them.
    pub model_bin_bounds: BTreeMap<String, [f64; 4]>,
    pub model_origins: BTreeMap<String, SourceLine>,
    pub option_origins: BTreeMap<String, SourceLine>,
    // A native descriptor may be loaded after hierarchy and bin selection.
    // Keep only the declaration scopes needed by its untyped operands.
    model_scopes: BTreeMap<String, expr::ScopedValues>,
    /// Unrecognized fields retained when a front end installs a bound OSDI card.
    pub opaque_model_parameters: BTreeMap<String, Vec<(String, String)>>,
    // Local simulator TNOM in Celsius, keyed by qualified OSDI model name.
    osdi_tnom: BTreeMap<String, f64>,
    // Effective lexical defaults for elements, indexed by escaped instance path.
    scope_tnom: BTreeMap<String, f64>,
    // Operating temperatures follow instance calls, independently of TNOM.
    scope_temp: BTreeMap<String, f64>,
    pub libraries: Vec<PathBuf>,
    pub tran: Option<(f64, f64)>,
    /// Earliest requested transient output time, in seconds.
    pub tran_start: f64,
    /// The transient analysis requests a charge-based cold start.
    pub tran_uic: bool,
    tran_max_step: Option<f64>,
    // A direct source step replaces DC only. Its waveform remains intact.
    stepped_waveform: Option<String>,
    // Original print interval and the initial integration step bound into
    // legacy checkpoints. A caller may replace the public tran interval.
    tran_seed: Option<(f64, f64)>,
    pub dc: Option<DcSweep>,
    /// Location of the selected sweep in a front-end supplied deck.
    pub dc_origin: Option<SourceLine>,
    /// Explicit biases that cannot be represented by `dc`, in declaration
    /// order for [`Circuit::dc_sweep_values`].
    pub dc_list: Option<(String, Vec<f64>)>,
    /// Outer axis of a nested .dc. The first axis (`dc`) varies fastest.
    pub dc2: Option<DcSweep>,
    pub tf: Option<TfAnalysis>,
    pub ac: Option<AcSweep>,
    pub noise: Option<NoiseSweep>,
    pub stb: Option<StbSweep>,
    pub sens: Option<SensAnalysis>,
    pub four: Vec<(f64, SensOutput)>,
    pub op: bool,
    /// Initial voltage hints for a cold DC solve, independent of charge ICs.
    pub nodeset: BTreeMap<String, f64>,
    pub ic: BTreeMap<String, f64>,
    /// Branch voltage overrides by flattened capacitor name for non-DC startup.
    pub capacitor_ic: BTreeMap<String, f64>,
    ic_lines: BTreeMap<String, SourceLine>,
    elements: Vec<SpiceElement>,
    expansion: hierarchy::Expansion,
    flat_view: std::sync::OnceLock<Vec<SpiceElement>>,
    // The phasor alone loses the phase at zero magnitude and the sign of magnitude.
    ac_sources: BTreeMap<usize, (f64, f64)>,
}

impl Circuit {
    /// Atomically replace this circuit with an independent parameter point.
    /// Pass all overrides for the point, including any corner parameters.
    /// The parsed hierarchy is reusable. Reassemble in declaration order
    /// since even an R edit can add a branch or change a reduction, and
    /// subtracting an old stamp would change rounding for parallel devices.
    /// Resolve node handles again after edits that change topology.
    ///
    /// Native libraries must already be registered in the supplied cache.
    /// For a Rust-only deck pass a default cache. A failed edit leaves
    /// this circuit and all its clones intact.
    pub fn apply_parameters(
        &mut self,
        template: &SpiceTemplate,
        index: usize,
        values: &[(&str, f64)],
        cache: &crate::DeckModelCache,
    ) -> Result<()> {
        self.apply_parameters_with(template, index, values, cache, |_, _| Ok(()))
    }

    /// Like [Self::apply_parameters], also rebind any custom behavioral
    /// laws or mixed-signal interfaces from the resolved deck parameters.
    pub fn apply_parameters_with(
        &mut self,
        template: &SpiceTemplate,
        index: usize,
        values: &[(&str, f64)],
        cache: &crate::DeckModelCache,
        configure: impl FnOnce(&SpiceDeck, &mut CircuitBuilder) -> Result<()>,
    ) -> Result<()> {
        let deck = template.point_with_parameters(index, values)?;
        let mut builder = deck.builder_with(|b, path| cache.attach_registered(b, path))?;
        configure(&deck, &mut builder)?;
        *self = deck.check_output(builder.build()?)?;
        Ok(())
    }
}

pub fn parse_spice_file(path: impl AsRef<Path>) -> Result<SpiceDeck> {
    let path = path.as_ref();
    let src =
        std::fs::read_to_string(path).map_err(|e| error(format!("{}: {e}", path.display())))?;
    hierarchy::parse(src.into(), path, path.parent().unwrap_or(Path::new(".")))
}
pub fn parse_spice_str(src: &str, base_dir: Option<&Path>) -> Result<SpiceDeck> {
    hierarchy::parse(
        src.into(),
        Path::new("<input>"),
        base_dir.unwrap_or(Path::new(".")),
    )
}

/// Parse title-free, continuation-folded cards from a front end, preserving
/// their physical locations through subcircuit expansion.
pub fn parse_spice_lines(lines: Vec<SpiceLine>) -> Result<SpiceDeck> {
    parse_spice_lines_with_ports(lines, &[])
}

/// Bind extraction ports as literal root terminals even when their spelling
/// coincides with a subcircuit path. Port names are ASCII case folded.
pub fn parse_spice_lines_with_ports(lines: Vec<SpiceLine>, ports: &[String]) -> Result<SpiceDeck> {
    hierarchy::single_point(SpiceTemplate::from_lines(lines)?, ports, None)
}

fn pairs<'a>(tokens: &'a [&'a str]) -> Result<impl Iterator<Item = (&'a str, &'a str)>> {
    if !tokens.len().is_multiple_of(2) {
        return Err(error("expected parameter and value"));
    }
    Ok(tokens.as_chunks::<2>().0.iter().map(|p| (p[0], p[1])))
}

fn add_mtl(
    builder: &mut CircuitBuilder,
    nodes: &[crate::Node],
    card: &ModelCard,
    frequency: bool,
) -> Result<()> {
    use crate::passive::{DjordjevicSarkar, PassiveModel, RlgcLine};
    let m = nodes.len() / 4;
    if !(1..=4).contains(&m) || nodes.len() != 4 * m {
        return Err(error("MTL requires 4, 8, 12 or 16 terminals"));
    }
    let zero = vec![0.; m * m];
    let mut line = RlgcLine {
        length: card.value("len").ok_or_else(|| error("MTL requires len"))?,
        r: zero.clone(),
        l: zero.clone(),
        g: zero.clone(),
        c: zero.clone(),
        rs: None,
        gd: None,
    };
    let mut delta_c = None;
    for (key, value) in &card.numeric {
        if matches!(key.as_str(), "len" | "z0" | "flo" | "fhi") {
            continue;
        }
        let [prefix @ .., i @ b'1'..=b'4', j @ b'1'..=b'4'] = key.as_bytes() else {
            return Err(error(format!("invalid MTL parameter {key}")));
        };
        let (i, j) = (usize::from(i - b'1'), usize::from(j - b'1'));
        if i > j || j >= m {
            return Err(error(format!(
                "MTL requires upper-triangular entries within {m} conductors: {key}"
            )));
        }
        let a = match prefix {
            b"r" => &mut line.r,
            b"l" => &mut line.l,
            b"g" => &mut line.g,
            b"c" => &mut line.c,
            b"rs" => line.rs.get_or_insert_with(|| zero.clone()),
            b"gd" => line.gd.get_or_insert_with(|| zero.clone()),
            b"dc" => delta_c.get_or_insert_with(|| zero.clone()),
            _ => return Err(error(format!("unknown MTL coefficient {key}"))),
        };
        a[i * m + j] = *value;
        a[j * m + i] = *value;
    }
    let ds = match (card.value("flo"), card.value("fhi"), delta_c) {
        (Some(f_low), Some(f_high), Some(delta_c)) => Some(DjordjevicSarkar {
            f_low,
            f_high,
            delta_c,
        }),
        (None, None, None) => None,
        _ => return Err(error("MTL dielectric requires FLO, FHI and DCij")),
    };
    let z0 = card.get("z0", 50.);
    if !z0.is_finite() || z0 <= 0. || !z0.recip().is_finite() {
        return Err(error(format!(
            "MTL-Z0 reference impedance must be finite and positive with a finite reciprocal [Z0={z0:e}]"
        )));
    }
    let ports: Vec<_> = nodes
        .as_chunks::<2>()
        .0
        .iter()
        .map(|&[p, n]| (p, n))
        .collect();
    if frequency {
        let model = PassiveModel::from_rlgc_frequency(&line, z0, ds)?;
        let ports: Vec<_> = ports.into_iter().map(|(p, n)| (p, n, z0)).collect();
        builder.passive_nport(&ports, model.into())?;
        return Ok(());
    }
    match line.transient_model(ds.as_ref()) {
        Ok(model) => {
            model.stamp(builder, &ports)?;
        }
        Err(reason) => {
            // OP and frequency analyses can evaluate a general coupled line,
            // including when the transient modal test or scalar fitting fails.
            let mut frequency = PassiveModel::from_rlgc_frequency(&line, z0, ds)?;
            frequency.transient_unavailable(reason.to_string());
            let ports: Vec<_> = ports.into_iter().map(|(p, n)| (p, n, z0)).collect();
            builder.passive_nport(&ports, frequency.into())?;
        }
    }
    Ok(())
}

fn add_line(
    builder: &mut CircuitBuilder,
    nodes: &[crate::Node],
    card: Option<&ModelCard>,
    copies: f64,
    name: &str,
    loc: Option<&SourceLine>,
    frequency: bool,
) -> Result<()> {
    use crate::passive::RlgcLine;
    if let Some(card) = card.filter(|c| c.model_type == "mtl") {
        if copies != 1. {
            return Err(error("MTL does not support an instance multiplier m != 1"));
        }
        return add_mtl(builder, nodes, card, frequency);
    }
    let &[p, n, q, m] = nodes else {
        return Err(error("LTRA requires four terminals"));
    };
    let card = card
        .filter(|c| c.model_type == "ltra")
        .ok_or_else(|| error("O line requires an LTRA model or an MTL model"))?;
    let required = |k| {
        card.value(k)
            .ok_or_else(|| error(format!("LTRA requires {k}")))
    };
    let mut line = RlgcLine::single(
        required("len")?,
        card.get("r", 0.) / copies,
        required("l")? / copies,
        card.get("g", 0.) * copies,
        required("c")? * copies,
    );
    line.rs = card.value("rs").map(|v| vec![v / copies]);
    line.gd = card.value("gd").map(|v| vec![v * copies]);
    let model = line.ltra_model()?;
    if let Some([i1, i2]) = model.stamp(builder, &[(p, n), (q, m)])? {
        builder.branches.insert(name.to_owned(), i1);
        if let Some(loc) = loc {
            builder.record_source_line(i2, loc.clone());
        }
    }
    Ok(())
}

fn add_tline<'a>(
    b: &mut CircuitBuilder,
    [p1, n1, p2, n2]: [crate::Node; 4],
    opts: impl Iterator<Item = (&'a str, &'a str)>,
    eval: impl Fn(&str) -> Result<f64>,
    copies: f64,
    uic: bool,
    (name, loc): (&str, Option<&SourceLine>),
) -> Result<()> {
    let (mut z0, mut td, mut f, mut nl, mut m) = (None, None, None, None, None);
    let mut ic = None;
    for (key, text) in opts {
        if key == "ic" {
            if ic.is_some() {
                return Err(error("repeated Tline parameter ic"));
            }
            ic = Some(hierarchy::tline_ic(text, &eval)?);
            continue;
        }
        let value = eval(text).map_err(|e| parameter_error(key, text, e))?;
        let field = match key {
            "z0" | "zo" => &mut z0,
            "td" => &mut td,
            "f" => &mut f,
            "nl" => &mut nl,
            "m" => &mut m,
            _ => return Err(error(format!("unknown Tline parameter {key}"))),
        };
        // The builder checks Z0 and TD after multiplier scaling and F/NL conversion.
        if matches!(key, "f" | "nl") && (!value.is_finite() || value <= 0.) {
            return Err(error(format!(
                "Tline {key} must be finite and positive [{key}={value:e}]"
            )));
        }
        if field.replace(value).is_some() {
            return Err(error(format!("repeated Tline parameter {key}")));
        }
    }
    let z0 = z0.ok_or_else(|| error("Tline requires Z0"))?;
    let td = match (td, f, nl) {
        (Some(delay), None, None) => delay,
        (None, Some(freq), length) => length.unwrap_or(0.25) / freq,
        _ => return Err(error("Tline requires TD or F with optional NL")),
    };
    let copies = hierarchy::combined_multiplier(copies, m.unwrap_or(1.))?;
    let [i1, i2] = b.tline_with_copies(
        crate::Tline {
            p1,
            n1,
            p2,
            n2,
            z0,
            td,
        },
        copies,
    )?;
    if let Some([v1, a1, v2, a2]) = ic.filter(|_| uic) {
        // The port rows solve V - Z0 I = (V + Z0 I)_remote(t - TD).
        // Supply the pre-zero wave on each row until the first real launch
        // arrives. Equal-time knots hand off to the delay history at TD.
        // IC currents are per copy, so use the card impedance here.
        for (row, wave) in [(i1, v2 + z0 * a2), (i2, v1 + z0 * a1)] {
            if !wave.is_finite() {
                return Err(error("non-finite Tline IC wave"));
            }
            if wave != 0. {
                b.set_next_source_bias(0.)?;
                b.current(
                    GROUND,
                    row,
                    Source::Pwl(vec![(0., wave), (td, wave), (td, 0.)]),
                );
            }
        }
    }
    b.branches.insert(name.to_owned(), i1);
    if let Some(loc) = loc {
        b.record_source_line(i2, loc.clone());
    }
    Ok(())
}

fn validate_tran_window(step: f64, stop: f64, start: f64, max: Option<f64>) -> Result<()> {
    fn positive(field: &str, value: f64) -> Result<()> {
        if !value.is_finite() || value <= 0. {
            return Err(error(format!(
                "invalid transient window (.tran {field} must be positive and finite) [{field}={value:e}]"
            )));
        }
        Ok(())
    }

    // Spectre can derive the print step from stop, so diagnose stop first.
    positive("tstop", stop)?;
    positive("tstep", step)?;
    if !start.is_finite() || start < 0. {
        return Err(error(format!(
            "invalid transient window (.tran tstart must be nonnegative and finite) [tstart={start:e}]"
        )));
    }
    if start >= stop {
        return Err(error(format!(
            "invalid transient window (.tran tstart must be less than tstop) [tstart={start:e} tstop={stop:e}]"
        )));
    }
    if let Some(max) = max {
        positive("tmax", max)?;
    }
    Ok(())
}

fn source_distance(a: &str, b: &str) -> usize {
    let mut row: Vec<_> = (0..=b.len()).collect();
    for x in a.bytes() {
        let mut diagonal = row[0];
        row[0] += 1;
        for (i, y) in b.bytes().enumerate() {
            let cost = diagonal + usize::from(!x.eq_ignore_ascii_case(&y));
            diagonal = row[i + 1];
            row[i + 1] = cost.min(1 + row[i].min(diagonal));
        }
    }
    row[b.len()]
}

impl crate::Circuit {
    /// Whether this assembled bank uses the Berkeley BSIM4 adapter.
    pub fn has_bsim4_ecl(&self) -> bool {
        (0..)
            .map_while(|i| self.osdi_model_info(i))
            .any(|model| model.name.eq_ignore_ascii_case("bsim4_ecl"))
    }

    /// Match sky130() and planar() in bsim4_ecl_osdi.c after routing and sweep substitution.
    /// The solver applies instance selectors after the card, with the last value winning.
    pub fn uses_mx_bypass(
        &self,
        deck: &SpiceDeck,
        routed: impl Fn(&SpiceElement) -> bool,
    ) -> std::result::Result<bool, String> {
        let mut other_osdi = false;
        let mut planar = false;
        let native = deck.assembly_order().into_iter().filter(|(_, e)| routed(e));
        for (i, (_, device)) in native.enumerate() {
            if !self
                .osdi_model_info(i)
                .is_some_and(|model| model.name.eq_ignore_ascii_case("bsim4_ecl"))
            {
                other_osdi = true;
                continue;
            }
            let card = &deck.models[&device.args[0]];
            let (params, _) = device.args[1..].as_chunks::<2>();
            let selector = |name: &str, default| {
                if let Some([_, value]) = params
                    .iter()
                    .rev()
                    .find(|[k, _]| k.eq_ignore_ascii_case(name))
                {
                    let x = crate::expr::scalar(value)?;
                    return x
                        .is_finite()
                        .then_some(x)
                        .ok_or_else(|| format!("non-finite scalar {value}"));
                }
                Ok(card
                    .numeric
                    .iter()
                    .rev()
                    .find(|(k, _)| k.eq_ignore_ascii_case(name))
                    .map_or(default, |(_, value)| *value))
            };
            // The Berkeley setup rejects nonzero transient and AC NQS selectors.
            if selector("rgatemod", 0.)? != 0.
                || selector("igcmod", 0.)? != 0.
                || selector("igbmod", 0.)? != 0.
            {
                continue;
            }
            let body = selector("rbodymod", 0.)?;
            if body == 0. {
                // A real Berkeley descriptor retains the collapsed body node.
                planar = planar || self.osdi_node(i, "bi").is_some();
            } else if body == 1.
                && selector("rdsmod", 0.)? == 0.
                && selector("capmod", 2.)? == 2.
                && selector("mobmod", 0.)? == 0.
                && selector("diomod", 1.)? == 1.
                && selector("permod", 1.)? == 1.
                && self.osdi_node(i, "bi").is_some()
            {
                return Ok(true);
            }
        }
        // TRAL is bank-wide. Preserve generic C replay in heterogeneous OSDI
        // banks while allowing certified latency on planar BSIM4 chains.
        Ok(other_osdi && planar)
    }
}

impl SpiceDeck {
    /// Flat cards in numerical assembly order, paired with the original
    /// ordinal for clients that keep their reports in declaration order.
    pub fn assembly_order(&self) -> Vec<(usize, &SpiceElement)> {
        let mut cards: Vec<_> = self.elements().iter().enumerate().collect();
        if !self.legacy_checkpoint_order {
            cards.sort_unstable_by_key(|(_, e)| &e.name);
        }
        cards
    }

    /// Recreate the first-use indices of an old checkpoint for a retry
    /// after a layout mismatch. The checkpoint reader must still verify
    /// both fingerprints and the complete payload before accepting it.
    pub fn for_legacy_checkpoint(&self) -> Self {
        let mut deck = self.clone();
        deck.legacy_checkpoint_order = true;
        deck
    }

    /// Compare the elaborated data outside the flat primitive cards. The
    /// parameter environment and hierarchy are inputs to elaboration. Callers
    /// differentiating those inputs must compare `elements()` separately.
    pub fn same_non_element_state(&self, other: &Self) -> bool {
        self.series_branch_mode == other.series_branch_mode
            && self.retain_zero_capacitance == other.retain_zero_capacitance
            && self.negative_cap_clamp == other.negative_cap_clamp
            && self.meyer_mos1 == other.meyer_mos1
            && self.options == other.options
            && self.models == other.models
            && self.model_scopes == other.model_scopes
            && self.opaque_model_parameters == other.opaque_model_parameters
            && self.model_bin_bounds == other.model_bin_bounds
            && self.osdi_tnom == other.osdi_tnom
            && self.scope_tnom == other.scope_tnom
            && self.scope_temp == other.scope_temp
            && self.libraries == other.libraries
            && self.tran == other.tran
            && self.tran_start == other.tran_start
            && self.tran_uic == other.tran_uic
            && self.tran_max_step == other.tran_max_step
            && self.tran_seed == other.tran_seed
            && self.dc == other.dc
            && self.dc_list == other.dc_list
            && self.dc2 == other.dc2
            && self.tf == other.tf
            && self.ac == other.ac
            && self.noise == other.noise
            && self.stb == other.stb
            && self.sens == other.sens
            && self.four == other.four
            && self.op == other.op
            && self.nodeset == other.nodeset
            && self.ic == other.ic
            && self.capacitor_ic == other.capacitor_ic
            && self.ac_sources == other.ac_sources
    }

    /// Build the local stamp of an already expanded primitive at the deck temperature.
    /// Terminal and model names here are canonical and must not be escaped again.
    ///
    /// # Safety
    /// The native-library contract of `build_circuit` applies.
    pub unsafe fn element_circuit(&self, element: &SpiceElement) -> Result<Circuit> {
        let min_nodes = if element.kind == 'j' {
            3
        } else if matches!(element.kind, 's' | 'q' | 't' | 'o' | 'e' | 'g') {
            4
        } else {
            2
        };
        if element.nodes.len() < min_nodes {
            return Err(error(format!("missing terminals for {}", element.name)));
        }
        let mut local = Self {
            options: self.options.clone(),
            series_branch_mode: self.series_branch_mode,
            frequency_lines: self.frequency_lines,
            retain_zero_capacitance: self.retain_zero_capacitance,
            negative_cap_clamp: self.negative_cap_clamp,
            meyer_mos1: self.meyer_mos1,
            tran: self.tran,
            elements: vec![element.clone()],
            ..Self::default()
        };
        if let Some((scope, &tnom)) = Self::scope_temperature(&self.scope_tnom, &element.name) {
            local.scope_tnom.insert(scope.clone(), tnom);
        }
        if let Some((scope, &temp)) = Self::scope_temperature(&self.scope_temp, &element.name) {
            local.scope_temp.insert(scope.clone(), temp);
        }
        if let Some((name, model)) = element
            .args
            .first()
            .and_then(|k| self.models.get_key_value(k))
        {
            local.models.insert(name.clone(), model.clone());
            if let Some(scope) = self.model_scopes.get(name) {
                local.model_scopes.insert(name.clone(), scope.clone());
            }
        }
        if matches!(element.kind, 'm' | 'n') {
            local.libraries.clone_from(&self.libraries);
        }
        unsafe { local.build_circuit() }
    }

    /// Declared AC magnitude and phase in degrees by index in `elements()`.
    pub fn ac_polar(&self, ordinal: usize) -> Option<(f64, f64)> {
        self.ac_sources.get(&ordinal).copied()
    }

    /// Primitive kinds for inventory checks, in unspecified order.
    pub fn element_kinds(&self) -> impl Iterator<Item = char> + '_ {
        self.kinds_and_args().map(|(kind, _, _)| kind)
    }

    fn kinds_and_args(&self) -> impl Iterator<Item = (char, &[String], u32)> {
        self.elements
            .iter()
            .map(|e| (e.kind, e.args.as_slice(), 0))
            .chain(self.expansion.kinds_and_args())
    }

    /// Check for line startup data without flattening repeated subcircuits.
    pub fn has_tline_ic(&self) -> bool {
        self.kinds_and_args()
            .any(|(kind, args, _)| kind == 't' && args.iter().step_by(2).any(|key| key == "ic"))
    }

    /// Materialize and cache the ordered flat view on first access.
    pub fn elements(&self) -> &[SpiceElement] {
        if self.expansion.is_empty() {
            &self.elements
        } else {
            self.flat_view.get_or_init(|| self.flatten())
        }
    }

    fn flatten(&self) -> Vec<SpiceElement> {
        self.expansion.flatten(&self.elements)
    }

    /// Restore source locations after a front end has bound translated names.
    pub fn remap_locations(&mut self, mut remap: impl FnMut(&mut SourceLine)) {
        for origin in self
            .option_origins
            .values_mut()
            .chain(self.model_origins.values_mut())
            .chain(self.ic_lines.values_mut())
            .chain(&mut self.dc_origin)
        {
            remap(origin);
        }
        self.remap_element_locations(remap);
    }

    /// Apply a signed threshold shift to a single flattened MOS instance.
    pub fn age_threshold(&mut self, instance: &str, delta: f64) -> Result<()> {
        let index = self
            .elements()
            .iter()
            .position(|e| e.name.eq_ignore_ascii_case(instance) && matches!(e.kind, 'm' | 'n'))
            .ok_or_else(|| error(format!("aging device {instance} is not a MOS instance")))?;
        let device = &self.elements()[index];
        let (model, params) = device
            .args
            .split_first()
            .ok_or_else(|| error("missing MOS model"))?;
        let card = self
            .models
            .get(model)
            .ok_or_else(|| error(format!("missing model {model}")))?;
        let is_shift =
            |key: &str| key.eq_ignore_ascii_case("delvto") || key.eq_ignore_ascii_case("delvt0");
        // MOS1 adds the card and instance shifts during stamping. Native
        // descriptors inherit the card default only until the first instance
        // assignment, including an explicit zero. Leave the shared card intact.
        let additive = device.kind == 'm' && card.is_mos1();
        let mut total = if additive {
            0.
        } else {
            card.numeric
                .iter()
                .rev()
                .find(|(key, _)| is_shift(key))
                .map_or(0., |(_, value)| *value)
        };
        let mut args = vec![model.clone()];
        let (pairs, rest) = params.as_chunks::<2>();
        if !rest.is_empty() {
            return Err(error("missing MOS instance parameter value"));
        }
        for [key, value] in pairs {
            if is_shift(key) {
                let shift = number(value)?;
                total = if additive { total + shift } else { shift };
            } else {
                args.extend([key.clone(), value.clone()]);
            }
        }
        total += delta;
        if !total.is_finite() {
            return Err(error("nonfinite delvto"));
        }
        args.extend(["delvto".to_string(), total.to_string()]);
        self.elements_mut()[index].args = args;
        Ok(())
    }

    /// Independent, flattened deck with the named primitives removed.
    /// Keep AC metadata indexed by the new declaration order.
    pub fn without_elements(&self, names: &[&str]) -> Self {
        let mut deck = self.clone();
        deck.elements_mut();
        deck.ac_sources.clear();
        let mut kept = 0;
        let mut index = 0;
        deck.elements.retain(|e| {
            let keep = !names.iter().any(|name| name.eq_ignore_ascii_case(&e.name));
            if keep {
                if let Some(polar) = self.ac_polar(index) {
                    deck.ac_sources.insert(kept, polar);
                }
                kept += 1;
            }
            index += 1;
            keep
        });
        deck
    }

    /// Rewire a terminal on a flattened copy for a virtual loop probe.
    pub fn split_loop_pin(&mut self, index: usize, pin: usize, port: &str) -> Result<String> {
        let node = self
            .elements_mut()
            .get_mut(index)
            .and_then(|device| device.nodes.get_mut(pin))
            .ok_or_else(|| error("invalid loop pin"))?;
        Ok(std::mem::replace(node, port.into()))
    }

    fn elements_mut(&mut self) -> &mut [SpiceElement] {
        if !self.expansion.is_empty() {
            self.elements = self.flat_view.take().unwrap_or_else(|| self.flatten());
        }
        // Even a flat deck caches its terminal arena in the expansion.
        // Removing a branch or rewiring a pin can change the set of rows.
        self.expansion = Default::default();
        &mut self.elements
    }

    /// Resolve branch references after front-end source renaming, including
    /// forward references and controls qualified by a subcircuit path.
    pub fn bind_current_controls(&mut self, aliases: &BTreeMap<String, String>) {
        // A lowered W card stores its CSW model before the branch name.
        let control_index = |kind| match kind {
            'f' | 'h' => Some(0),
            'w' => Some(1),
            _ => None,
        };
        if aliases.is_empty()
            || !self
                .elements()
                .iter()
                .any(|e| control_index(e.kind).is_some())
        {
            return;
        }
        for element in self.elements_mut() {
            if let Some(control) = control_index(element.kind).and_then(|i| element.args.get_mut(i))
            {
                if let Some(internal) = aliases.get(control) {
                    control.clone_from(internal);
                }
            }
        }
    }

    /// Update a flattened MOS instance and its four diffusion parasitics together.
    pub fn set_mos_sizing(&mut self, name: &str, sizing: crate::dbeta::MosSizing) -> Result<()> {
        let params = sizing.parameters()?;
        let index = self
            .elements()
            .iter()
            .position(|e| matches!(e.kind, 'n' | 'm') && e.name.eq_ignore_ascii_case(name))
            .ok_or_else(|| error(format!("unknown MOS instance {name}")))?;
        // Level one consumes total width and the four explicit junction
        // dimensions. Its card grammar has no separate NF parameter.
        let mos1 = self.elements()[index]
            .args
            .first()
            .and_then(|key| self.models.get(key))
            .is_some_and(ModelCard::is_mos1);
        let element = &mut self.elements_mut()[index];
        let (model, args) = element
            .args
            .split_first()
            .ok_or_else(|| error("missing MOS model"))?;
        let (pairs, remainder) = args.as_chunks::<2>();
        if !remainder.is_empty() {
            return Err(error("expected MOS parameter and value"));
        }
        let mut resized = vec![model.clone()];
        for pair in pairs {
            if !params
                .iter()
                .any(|(key, ..)| pair[0].eq_ignore_ascii_case(key))
            {
                resized.extend(pair.iter().cloned());
            }
        }
        for (key, value, _, _) in params {
            if key == "nf" && mos1 {
                continue;
            }
            resized.extend([key.into(), value.to_string()]);
        }
        element.args = resized;
        Ok(())
    }

    /// Replace a transient clock by its held reference voltage.
    pub fn hold_voltage(&mut self, name: &str, volts: f64) -> Result<()> {
        let e = self
            .elements_mut()
            .iter_mut()
            .find(|e| e.kind == 'v' && e.name.eq_ignore_ascii_case(name))
            .ok_or_else(|| error("unknown voltage clock"))?;
        e.args = vec![volts.to_string()];
        Ok(())
    }

    pub fn set_dc_source(&mut self, name: &str, val: f64) -> Result<()> {
        self.set_source_bias(name, val, false)
    }

    /// HB takes the zero bin from the SIN offset, independently of the OP bias.
    pub fn set_hb_source(&mut self, name: &str, val: f64) -> Result<()> {
        self.set_source_bias(name, val, true)
    }

    fn set_source_bias(&mut self, name: &str, val: f64, hb: bool) -> Result<()> {
        if name.eq_ignore_ascii_case("temp") {
            check_temperature(val, "DC temperature")
                .map_err(|e| located(self.dc_origin.as_ref(), e))?;
            self.options.insert("temp".into(), val.to_string());
            return Ok(());
        }
        let source = |e: &SpiceElement| matches!(e.kind, 'v' | 'i');
        let Some(index) = self
            .elements()
            .iter()
            .position(|e| source(e) && e.name.eq_ignore_ascii_case(name))
        else {
            let nearest = self
                .elements()
                .iter()
                .filter(|e| source(e))
                .min_by_key(|e| source_distance(name, &e.name));
            let mut msg = format!("unknown independent source '{name}'");
            if let Some(e) = nearest {
                msg.push_str(&format!(", did you mean '{}'?", e.name));
            }
            return Err(located(self.dc_origin.as_ref(), error(msg)));
        };
        let e = &mut self.elements_mut()[index];
        let val = crate::circuit::SourceMultiplier::new(e.multiplier)?.apply(val)?;
        if let Some(i) = e.args.iter().position(|v| is_waveform(v)) {
            if hb {
                let [wave, offset, ..] = &mut e.args[i..] else {
                    return Err(error("missing HB waveform offset"));
                };
                if !wave.eq_ignore_ascii_case("sin") {
                    return Err(error(format!(
                        "cannot sample DC offset of {wave} source {name} in HB"
                    )));
                }
                *offset = val.to_string();
            }
            e.args.splice(..i, ["dc".into(), val.to_string()]);
        } else {
            e.args = vec![val.to_string()];
        }
        Ok(())
    }
    fn option(&self, k: &str, default: f64) -> Result<f64> {
        self.options.get(k).map_or(Ok(default), |v| number(v))
    }

    fn scope_temperature<'a>(
        scopes: &'a BTreeMap<String, f64>,
        name: &str,
    ) -> Option<(&'a String, &'a f64)> {
        if scopes.is_empty() {
            return None;
        }
        scopes.get_key_value(&name[..=name.rfind('.')?])
    }

    fn instance_tnom(&self, name: &str, global: f64) -> f64 {
        Self::scope_temperature(&self.scope_tnom, name).map_or(global, |(_, &v)| v)
    }

    fn ambient(&self, name: &str, global: f64) -> f64 {
        Self::scope_temperature(&self.scope_temp, name).map_or(global, |(_, &v)| v)
    }

    /// Resolve a scalar C/L with instance parameters using the stamping law.
    /// Plain values (including a lone IC) already have their copies folded by
    /// hierarchy expansion. Model and table capacitors use separate laws.
    pub fn parameterized_storage(&self, element: &SpiceElement) -> Result<Option<ScalarStorage>> {
        let args = element.args.as_slice();
        if !matches!(element.kind, 'c' | 'l')
            || args.len() <= 1
            || matches!(args, [_, key, _] if key == "ic")
            || (element.kind == 'c' && (args[0] == "table" || self.models.contains_key(&args[0])))
        {
            return Ok(None);
        }
        let args: Vec<_> = args.iter().map(String::as_str).collect();
        let (pos, fields) = args.split_at(args.len() % 2);
        scalar_storage(
            element.kind,
            pos,
            fields,
            self.ambient(&element.name, self.option("temp", 27.)?),
            self.instance_tnom(&element.name, self.option("tnom", 27.)?),
            number,
        )
        .map(Some)
        .map_err(|e| located(element.location.as_ref(), e))
    }

    /// Evaluate a flattened JFET at its intrinsic D/G/S voltages, using the
    /// same temperature corrections and channel law as the netlist stamp.
    pub fn jfet_point(
        &self,
        element: &SpiceElement,
        pins: [f64; 3],
        caps: crate::TerminalCaps,
    ) -> Result<crate::DevicePoint> {
        let ('j', [model, args @ ..]) = (element.kind, element.args.as_slice()) else {
            return Err(error("expected a JFET instance"));
        };
        let card = self
            .models
            .get(model)
            .ok_or_else(|| error("missing JFET model"))?;
        let args: Vec<_> = args.iter().map(String::as_str).collect();
        let params = instance_values(&args, &["area", "temp", "dtemp", "off", "vds", "vgs"])?;
        let temp = instance_temperature(
            &params,
            self.ambient(&element.name, self.option("temp", 27.)?),
        )?;
        // Only the local channel is sampled here. No circuit rows are stamped.
        let device = crate::device::jfet::Jfet::new(
            [GROUND; 3],
            card,
            (
                params.get("area").copied().unwrap_or(1.),
                element.multiplier,
            ),
            (temp + 273.15, self.option("tnom", 27.)?),
            self.option("gmin", CircuitBuilder::DEFAULT_GMIN)?,
            || GROUND,
        )?;
        Ok(device.point(pins, caps))
    }

    /// Whether a flattened diode uses the foundry junction stamp.
    pub fn uses_foundry_diode(&self, element: &SpiceElement) -> Result<bool> {
        let Some((model, args)) = element.args.split_first().filter(|_| element.kind == 'd') else {
            return Ok(false);
        };
        let Some(card) = self.models.get(model).filter(|c| c.model_type == "d") else {
            return Ok(false);
        };
        let args: Vec<_> = args.iter().map(String::as_str).collect();
        let (_, law) =
            diode_instance(card, &args).map_err(|e| located(element.location.as_ref(), e))?;
        Ok(matches!(law, DiodeLaw::Foundry))
    }

    /// Bind an expanded JFET's DC channel conductance as a function of its
    /// [drain, gate, source] voltages. With RD or RS the external voltages
    /// alone do not describe the intrinsic channel during a transient.
    pub fn jfet_channel(&self, element: &SpiceElement) -> Result<impl Fn([f64; 3]) -> f64> {
        let drive = self.jfet_channel_drive(element)?;
        Ok(move |bias| drive(bias).drain_conductance)
    }

    /// Bind the signed current and both intrinsic channel slopes to a JFET.
    pub fn jfet_channel_drive(
        &self,
        element: &SpiceElement,
    ) -> Result<impl Fn([f64; 3]) -> crate::ChannelDrive> {
        let Some((model, args)) = element.args.split_first().filter(|_| element.kind == 'j') else {
            return Err(error("expected a JFET instance"));
        };
        let card = self
            .models
            .get(model)
            .ok_or_else(|| error("missing JFET model"))?;
        if card.get("rd", 0.) > 0. || card.get("rs", 0.) > 0. {
            return Err(error("JFET channel requires internal RD/RS voltages"));
        }
        let args: Vec<_> = args.iter().map(String::as_str).collect();
        let params = instance_values(&args, &["area", "temp", "dtemp", "off", "vds", "vgs"])?;
        let temp = instance_temperature(
            &params,
            self.ambient(&element.name, self.option("temp", 27.)?),
        )?;
        let jf = crate::device::jfet::Jfet::new(
            [Node(0), Node(1), Node(2)],
            card,
            (
                params.get("area").copied().unwrap_or(1.),
                element.multiplier,
            ),
            (temp + 273.15, self.option("tnom", 27.)?),
            0.,
            || GROUND,
        )?;
        Ok(move |bias| jf.channel_drive(bias))
    }

    fn switch_parameters(
        &self,
        params: &[impl AsRef<str>],
        multiplier: f64,
        gmin: f64,
    ) -> Result<[f64; 4]> {
        let (ron, roff, vt, vh) = match params {
            [a, off, c, d] => (
                number(a.as_ref())?,
                if off.as_ref().is_empty() {
                    Switch::default_roff(gmin)
                } else {
                    number(off.as_ref())?
                },
                number(c.as_ref())?,
                number(d.as_ref())?,
            ),
            [model] | [model, _] => {
                let card = self
                    .models
                    .get(model.as_ref())
                    .filter(|c| c.model_type == "sw")
                    .ok_or_else(|| error("unknown switch model"))?;
                (
                    card.get("ron", 1.),
                    card.get("roff", Switch::default_roff(gmin)),
                    card.get("vt", 0.),
                    card.get("vh", 0.),
                )
            }
            _ => return Err(error("expected switch parameters")),
        };
        Ok([ron / multiplier, roff / multiplier, vt, vh])
    }

    /// Resolve a flattened voltage switch into a standalone SW model with
    /// the same parallel resistances and thresholds as the circuit stamp.
    pub fn switch_model(&self, element: &SpiceElement) -> Result<ModelCard> {
        if element.kind != 's' {
            return Err(error("expected a voltage-controlled switch"));
        }
        crate::device::positive_parameter("instance multiplier", "m", element.multiplier)?;
        let values = self.switch_parameters(
            &element.args,
            element.multiplier,
            self.option("gmin", CircuitBuilder::DEFAULT_GMIN)?,
        )?;
        Ok(ModelCard {
            model_type: "sw".into(),
            numeric: ["ron", "roff", "vt", "vh"]
                .into_iter()
                .map(String::from)
                .zip(values)
                .collect(),
            strings: Vec::new(),
        })
    }

    /// Explicit TMAX from the selected .tran card, before any TSTEP fallback.
    pub fn tran_max_step(&self) -> Option<f64> {
        self.tran_max_step
    }

    pub fn transient_config(&self) -> Result<crate::Config> {
        let (step, stop) = self.tran.ok_or_else(|| error("missing .tran"))?;
        validate_tran_window(step, stop, self.tran_start, self.tran_max_step)?;
        if let Some(name) = &self.stepped_waveform {
            return Err(error(format!(
                "cannot .step waveform source {name} directly, use .step param with a parameterized waveform"
            )));
        }
        Ok(crate::Config {
            uic: self.tran_uic,
            method: match self
                .options
                .get("method")
                .map(|s| s.to_ascii_lowercase())
                .as_deref()
            {
                None | Some("trap") => crate::Method::SpiceTrap,
                Some("gear") => crate::Method::Gear2,
                Some("be") => crate::Method::BackwardEuler,
                Some("trbdf2") => crate::Method::TrBdf2,
                Some(m) => return Err(error(format!("unsupported transient method {m}"))),
            },
            errpreset: self
                .options
                .get("errpreset")
                .map(|s| s.parse())
                .transpose()?
                .unwrap_or_default(),
            chgtol: self
                .options
                .get("chgtol")
                .map(|v| {
                    let value = number(v)?;
                    if value.is_finite() && value > 0. {
                        Ok(value)
                    } else {
                        Err(error("chgtol must be finite and positive"))
                    }
                })
                .transpose()?,
            trtol: self.options.get("trtol").map(|v| number(v)).transpose()?,
            max_step: self.tran_max_step.unwrap_or(step),
            initial_step: self
                .tran_seed
                .filter(|&(h, _)| h == step)
                .map_or(step * 0.01, |(_, seed)| seed),
            rtol: self.option("reltol", CircuitBuilder::DEFAULT_NEWTON_TOLERANCES[0])?,
            atol: self.option("vntol", CircuitBuilder::DEFAULT_NEWTON_TOLERANCES[2])?,
            ..Default::default()
        })
    }
    /// Build a parsed netlist and load any named native libraries.
    ///
    /// # Safety
    /// Each pre_osdi library in the deck and its includes must satisfy the
    /// native callback contract of `OsdiLibrary::load`.
    pub unsafe fn build_circuit(&self) -> Result<Circuit> {
        let circuit = unsafe { self.circuit_builder() }?.build()?;
        self.check_output(circuit)
    }

    #[cfg(test)]
    pub(crate) fn build_bsim4_fixture(&self) -> Result<Circuit> {
        self.builder_with(CircuitBuilder::attach_bsim4_fixture)?
            .build()
    }

    /// Build a deck using only built-in devices. Reject external model libraries.
    pub fn builtin_builder(&self) -> Result<CircuitBuilder> {
        let reject = || error("native libraries require the explicit deck builder");
        if !self.libraries.is_empty() {
            return Err(reject());
        }
        self.builder_with(|_, _| Err(reject()))
    }

    fn check_output(&self, circuit: Circuit) -> Result<Circuit> {
        if let Some(noise) = &self.noise {
            noise.resolve_output(&circuit)?;
        }
        Ok(circuit)
    }
    /// Configure the builder before adding mixed-signal interfaces.
    ///
    /// # Safety
    /// The native-library contract of `build_circuit` applies.
    pub unsafe fn circuit_builder(&self) -> Result<CircuitBuilder> {
        unsafe { self.circuit_builder_cached(&mut crate::DeckModelCache::default()) }
    }
    /// Build an independent circuit with model data shared across sweep points.
    ///
    /// # Safety
    /// Each library must satisfy the native callback contract of `OsdiLibrary::load`.
    pub unsafe fn circuit_builder_cached(
        &self,
        cache: &mut crate::DeckModelCache,
    ) -> Result<CircuitBuilder> {
        // SAFETY: the caller accepts the native contract for every deck library.
        self.builder_with(|b, lib| unsafe { cache.attach(b, lib) })
    }

    fn builder_with(
        &self,
        mut attach: impl FnMut(&mut CircuitBuilder, &Path) -> Result<()>,
    ) -> Result<CircuitBuilder> {
        let mut b = CircuitBuilder::new();
        b.series_branch_mode = self.series_branch_mode;
        b.tran_stop = self.tran.map(|(_, stop)| stop);
        if self
            .negative_cap_clamp
            .is_some_and(|bound| !bound.is_finite() || bound <= 0.)
        {
            return Err(error(
                "negative capacitance clamp bound must be finite and positive",
            ));
        }
        b.negative_cap_clamp = self.negative_cap_clamp;
        let branch_switch = self
            .options
            .get("switch")
            .map_or(Ok(false), |v| branch_switch_option(v))?;
        let temp = self.option("temp", 27.)?;
        // Both dialects use the same drawn dimensions, including when the
        // SPICE option follows the Spectre instances.
        let geometry_scale = self.option("scale", 1.)?;
        check_temperature(temp, "temperature")?;
        let gmin = apply_solver_options(&mut b, &self.options, number)?;
        b.temp_c = Some(temp);
        b.circuit_temp_c = Some(temp);
        // Only an explicit option overrides native model defaults.
        b.tnom = self.options.get("tnom").map(|s| number(s)).transpose()?;
        let tnom = b.tnom.unwrap_or(27.);
        for lib in &self.libraries {
            attach(&mut b, lib)?;
        }
        // Count qualified cards while visiting the template tags. Borrow
        // their arguments without materializing the expanded netlist.
        let mut counts = SpiceCounts::default();
        let mut instances = BTreeMap::new();
        for (kind, args, path) in self.kinds_and_args() {
            counts.record(kind);
            if matches!(kind, 'm' | 'n') {
                if let Some(model) = args.first() {
                    let name = self.expansion.mos_model(path, model);
                    if let Some((key, _)) = self.models.get_key_value(&name) {
                        *instances.entry(key.as_str()).or_insert(0usize) += 1;
                    }
                }
            }
        }
        b.reserve_spice(&counts, branch_switch);
        if !self.elements.is_empty() || !self.expansion.is_empty() {
            let terminals = self.terminal_names()?;
            b.share_names(terminals.clone());
            if !self.legacy_checkpoint_order {
                bind_terminals(&mut b, terminals.iter().map(|(name, _)| name));
            }
        }
        b.initial_conditions.reserve(self.ic.len());
        // Resolve instance.local ICs only for requested paths. A real net
        // with that name still takes precedence once expansion finishes.
        let mut internal_ic: BTreeMap<_, Vec<_>> = BTreeMap::new();
        for name in self.ic.keys() {
            if let Some((path, local)) = name.rsplit_once('.') {
                internal_ic.entry(path).or_default().push(local);
            }
        }
        let mut branch_controls = Vec::with_capacity(counts.branch_controls);
        // Bind each referenced native card once, in first-use order. The
        // qualified key also distinguishes shadowed subcircuit models.
        let mut prepared = BTreeMap::new();
        self.expansion.stamp(
            &self.elements,
            &mut b,
            self.legacy_checkpoint_order,
            |b, element: hierarchy::ElementView| {
                b.begin_instance(element.ordinal);
                let polar = self.ac_polar(element.ordinal);
                let name = element.name;
                // Some device laws read ambient directly from the builder.
                // Always start from the deck value, even after a local stamp.
                let temp = self.ambient(name, temp);
                b.temp_c = Some(temp);
                let loc = element.location;
                // Only two-terminal stamps use this pair. OSDI receives
                // the original terminal slice, including a one-pin N card.
                let (p, n) = match *element.nodes {
                    [p, n, ..] => (p, n),
                    [p] if element.kind == 'n' => (p, GROUND),
                    _ => return Err(located(loc, error("missing terminals"))),
                };
                if matches!(element.kind, 's' | 'w' | 't' | 'o') {
                    crate::device::positive_parameter(
                        "instance multiplier",
                        "m",
                        element.multiplier,
                    )
                    .map_err(|e| located(loc, e))?;
                }
                let cap_index = element.cap_index;
                let cap_ic = if element.kind == 'c' {
                    self.capacitor_ic.get(name).copied()
                } else {
                    None
                };
                match (element.kind, element.args) {
                    (kind @ ('r' | 'c'), ["table", v, t, y]) => {
                        // Hierarchy expansion has evaluated each parenthesized vector.
                        let vector = |s: &str| {
                            s.trim_matches(['(', ')'])
                                .split_whitespace()
                                .map(number)
                                .collect::<Result<Vec<_>>>()
                        };
                        let build = if kind == 'r' {
                            crate::TabulatedPassive::resistor
                        } else {
                            crate::TabulatedPassive::capacitor
                        };
                        let device =
                            build([p, n], temp + 273.15, &vector(v)?, &vector(t)?, &vector(y)?)
                                .map_err(|e| located(loc, e))?;
                        let index =
                            b.tabulated_passive(device, cap_ic.map(|v| (cap_index, name, v)));
                        if kind == 'c' {
                            b.record_charge_device(name, index, 2);
                        }
                        return Ok(());
                    }
                    ('o', [model]) => {
                        add_line(
                            b,
                            element.nodes,
                            self.models.get(model),
                            element.multiplier,
                            name,
                            loc,
                            self.frequency_lines,
                        )
                        .map_err(|e| located(loc, e))?;
                    }
                    ('t', opts) => {
                        let &[_, _, q, m] = element.nodes else {
                            return Err(error("Tline requires four terminals"));
                        };
                        add_tline(
                            b,
                            [p, n, q, m],
                            pairs(opts)?,
                            number,
                            element.multiplier,
                            self.tran_uic,
                            (name, loc),
                        )
                        .map_err(|e| located(loc, e))?;
                    }
                    ('r', [r]) if !self.models.contains_key(r) => {
                        let value = match element.literal {
                            Some(v) => v,
                            None => stamp_number(r)?,
                        };
                        if value.is_finite() {
                            b.spice_resistor(p, n, value)
                        } else {
                            b.resistor_with_source(p, n, value, loc)
                        }
                        if element.multiplier != 1. {
                            let m = element.multiplier;
                            b.record_sens_resistor(name, value * m, m.recip());
                            return Ok(());
                        }
                    }
                    ('r', args) => {
                        return stamp_resistor(
                            b,
                            name,
                            (p, n),
                            args,
                            |key| self.models.get(key),
                            geometry_scale,
                            self.instance_tnom(name, tnom),
                        )
                        .map_err(|e| located(loc, e));
                    }
                    ('c', [model, args @ ..]) if self.models.contains_key(model) => {
                        let (c, inline_ic) = semiconductor_cap(
                            &self.models[*model],
                            args,
                            temp,
                            tnom,
                            geometry_scale,
                        )
                        .map_err(|e| located(loc, e))?;
                        if !b
                            .spice_capacitor(
                                (cap_index, name),
                                (p, n),
                                c,
                                cap_ic.or(inline_ic),
                                true,
                            )
                            .map_err(|e| located(loc, e))?
                        {
                            return Ok(());
                        }
                    }
                    (kind @ ('c' | 'l'), args) => {
                        let (value, inline_ic) = if let [v] = args {
                            (element.literal.map_or_else(|| stamp_number(v), Ok)?, None)
                        } else {
                            let (pos, fields) = args.split_at(args.len() % 2);
                            let card = scalar_storage(
                                kind,
                                pos,
                                fields,
                                temp,
                                self.instance_tnom(name, tnom),
                                number,
                            )
                            .map_err(|e| located(loc, e))?;
                            (card.effective, card.ic)
                        };
                        if kind == 'l' {
                            stamp_inductor(b, (p, n), name, value, inline_ic)
                                .map_err(|e| located(loc, e))?;
                        } else if !b
                            .spice_capacitor(
                                (cap_index, name),
                                (p, n),
                                value,
                                cap_ic.or(inline_ic),
                                self.retain_zero_capacitance,
                            )
                            .map_err(|e| located(loc, e))?
                        {
                            return Ok(());
                        }
                    }
                    (kind @ ('v' | 'i'), args) => {
                        let s = source(b, args, self.tran.unwrap_or((1e-12, 1.)))
                            .map_err(|e| located(loc, e))?;
                        if kind == 'v' {
                            b.named_voltage(name, p, n, s, element.ac.unwrap_or_default())?;
                        } else {
                            b.named_current_scaled(
                                name,
                                p,
                                n,
                                s,
                                element.ac.unwrap_or_default(),
                                element.multiplier,
                            )?;
                        }
                    }
                    (kind @ ('e' | 'g'), ["poly", coefficients @ ..]) => {
                        stamp_linear_poly(
                            b,
                            name,
                            element.nodes,
                            coefficients,
                            kind == 'e',
                            number,
                        )
                        .map_err(|e| located(loc, e))?;
                    }
                    (kind @ ('e' | 'g'), [g]) => {
                        let control = (element.nodes[2], element.nodes[3]);
                        stamp_voltage_gain(b, name, (p, n), control, number(g)?, kind == 'e')
                            .map_err(|e| located(loc, e))?;
                    }
                    (kind @ ('f' | 'h'), [control, g]) => {
                        let source = BranchControl::gain(b, name, (p, n), number(g)?, kind == 'h')
                            .map_err(|e| located(loc, e))?;
                        branch_controls.push((source, control.to_string(), loc.cloned()));
                    }
                    ('j', [model, params @ ..]) => {
                        let card = self
                            .models
                            .get(model)
                            .ok_or_else(|| error(format!("unknown JFET model {model}")))?;
                        b.netlist_jfet(
                            [p, n, element.nodes[2]],
                            card,
                            params,
                            element.multiplier,
                            (temp, tnom),
                        )
                        .map_err(|e| located(loc, e))?;
                    }
                    ('q', [model, args @ ..]) => {
                        let card = self
                            .models
                            .get(model)
                            .ok_or_else(|| error(format!("unknown BJT model {model}")))?;
                        let e = element.nodes[2];
                        let sub = element.nodes[3];
                        let device = card
                            .bjt(b, [p, n, e, sub], tnom, args)
                            .map_err(|e| located(loc, e))?;
                        b.netlist_bjt(device, element.multiplier)
                            .map_err(|e| located(loc, e))?;
                    }
                    ('d', params) => {
                        // Named diodes bind TNOM at the model declaration.
                        // A bare diode takes the local default like a resistor.
                        let nominal = if params.first().is_some_and(|k| self.models.contains_key(k))
                        {
                            tnom
                        } else {
                            self.instance_tnom(name, tnom)
                        };
                        stamp_diode(
                            b,
                            (p, n),
                            name,
                            params,
                            element.multiplier,
                            |k| self.models.get(k),
                            Some((temp, nominal)),
                        )
                        .map_err(|e| located(loc, e))?;
                    }
                    ('w', [model, control, state @ ..]) => {
                        let switch = current_switch(
                            b,
                            self.models.get(model),
                            p,
                            n,
                            state,
                            element.multiplier,
                        )
                        .map_err(|e| located(loc, e))?;
                        let index = add_switch(b, name, branch_switch, switch);
                        branch_controls.push((
                            BranchControl::Switch(index),
                            control.to_string(),
                            loc.cloned(),
                        ));
                    }
                    ('s', params) => {
                        let [ron, roff, threshold, hysteresis] =
                            self.switch_parameters(params, element.multiplier, gmin)?;
                        let control = Some((element.nodes[2], element.nodes[3]));
                        add_switch(
                            b,
                            name,
                            branch_switch,
                            Switch {
                                p,
                                n,
                                ron,
                                roff,
                                threshold,
                                hysteresis,
                                control,
                                on: matches!(params, [_, "on"]),
                            },
                        );
                    }
                    ('n' | 'm', [model, params @ ..]) => {
                        let model = self.expansion.mos_model(element.path, model);
                        let (key, card) = self
                            .models
                            .get_key_value(&model)
                            .ok_or_else(|| error(format!("missing model {model} in {name}")))?;
                        if element.kind == 'm' && card.is_mos1() {
                            return card
                                .stamp_mos1(
                                    b,
                                    name,
                                    element.nodes,
                                    params,
                                    geometry_scale,
                                    self.meyer_mos1,
                                )
                                .map_err(|e| located(loc, e));
                        }
                        let scale = if card.scaled_mos() {
                            geometry_scale
                        } else {
                            1.
                        };
                        let mut ip = Vec::with_capacity(params.len() / 2);
                        let mut strings = Vec::new();
                        for (k, v) in pairs(params)? {
                            if let Some(value) =
                                v.strip_prefix('"').and_then(|s| s.strip_suffix('"'))
                            {
                                strings.push((k.into(), value.into()));
                            } else {
                                ip.push((k.into(), number(v)? * mos_geometry_factor(k, scale)));
                            }
                        }
                        use std::collections::btree_map::Entry;
                        let binding = match prepared.entry(key) {
                            Entry::Occupied(entry) => entry.into_mut(),
                            Entry::Vacant(entry) => {
                                let bound;
                                let card = if card.strings.iter().any(|(key, _)| key != "version") {
                                    if let Some((lib, descriptor)) = b.model_descriptor(card)? {
                                        bound = self.project_descriptor(
                                            key,
                                            lib,
                                            descriptor,
                                            |warning, _| {
                                                eprintln!("warning: {warning}");
                                            },
                                        )?;
                                        &bound
                                    } else {
                                        card
                                    }
                                } else {
                                    card
                                };
                                entry.insert(
                                    b.prepare_osdi_model(
                                        &card.model_type,
                                        &card.numeric,
                                        &card.strings,
                                        self.osdi_tnom.get(key).copied().or(b.tnom),
                                        element.nodes,
                                    )
                                    .map_err(|e| {
                                        if card.model_type.eq_ignore_ascii_case("psp103va")
                                            && e.to_string().contains("unknown OSDI model")
                                        {
                                            located(
                                                loc,
                                                error(format!(
                                                    "{e}, run `zams pdk install sg13g2`"
                                                )),
                                            )
                                        } else {
                                            located(loc, e)
                                        }
                                    })?,
                                )
                            }
                        };
                        if card.model_type.eq_ignore_ascii_case("bsimcmg_va") {
                            zams_osdi::mos::fin_geometry(
                                &mut ip,
                                zams_osdi::mos::asap7_model(key),
                                card.value("nfin"),
                            )
                            .map_err(crate::circuit::native_error)
                            .map_err(|e| located(loc, e))?;
                        }
                        if let Some(count) = instances.remove(key.as_str()) {
                            binding.reserve_instances(count)?;
                        }
                        b.add_osdi_instance_at(
                            binding,
                            ip,
                            strings,
                            element.nodes,
                            temp,
                            Some(name),
                        )
                        .map_err(|e| located(loc, e))?;
                        if let Some(locals) = internal_ic.remove(name) {
                            b.bind_osdi_ics(name, &locals);
                        }
                    }
                    _ => return Err(error(format!("unsupported element {name}"))),
                }
                b.record_sens_primitive(name, element.kind, polar);
                if let (Some(loc), Some(&branch)) = (loc, b.branches.get(name)) {
                    b.record_source_line(branch, loc.clone());
                }
                Ok(())
            },
        )?;
        b.temp_c = Some(temp);
        b.finish_instances();
        // The caller can still add branches, including file-backed voltage
        // sources. Resolve controls once the builder has the entire circuit.
        b.branch_controls = branch_controls;
        b.nodeset.clone_from(&self.nodeset);
        for (n, &v) in &self.ic {
            b.initial_conditions
                .push((n.clone(), v, self.ic_lines.get(n).cloned()));
        }
        Ok(b)
    }
}

fn pulse_source(w: &[&str], step: f64, stop: f64) -> Result<Source> {
    let values = w.iter().map(|s| number(s)).collect::<Result<Vec<_>>>()?;
    crate::PulseWaveform::from_spice(&values, step, stop).map(Source::Pulse)
}

#[cfg(test)]
mod device_tests;

#[cfg(test)]
mod frequency_tests {
    use super::*;
    use crate::api::AmsError;

    #[test]
    fn omitted_source_bias_is_zero_in_both_readers() -> Result<()> {
        for suffix in ["", " DC", " ac", " dC ac 2"] {
            let text = format!(
                "* ammeter\nV1 in 0 2\nR1 in a 1k\nVm a b{suffix}\nR2 b 0 1k\nIm b 0{suffix}"
            );
            let deck = parse_spice_str(&text, None)?;
            for c in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
                let x = c.dc(0., &crate::linear::Backend::Auto)?;
                for name in ["a", "b"] {
                    assert!((x[c.node(name).unwrap().0] - 1.).abs() < 1e-12);
                }
                assert!((x[c.branch("vm").unwrap().0] - 1e-3).abs() < 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn empty_dc_before_ac_preserves_pulse_in_both_readers() -> Result<()> {
        let text = "* pulse\nV1 in 0 DC AC 1 PULSE(0 1 0 1n 1n 5n 10n)";
        let deck = parse_spice_str(text, None)?;
        for c in [parse_netlist(text)?, deck.builtin_builder()?.build()?] {
            assert_eq!(c.source_bias("v1", 3e-9, false), Some(0.));
            assert_eq!(c.source_bias("v1", 3e-9, true), Some(1.));
            let input = c.node("in").unwrap().0;
            let ac = c.map_ac_frequencies(&[1.], None, 1, &crate::linear::Backend::Auto, |p| {
                p.x[input]
            })?;
            assert_eq!(ac, [Complex64::new(1., 0.)]);
        }
        Ok(())
    }

    #[test]
    fn trailing_dc_preserves_waveform_and_ac_in_both_readers() -> Result<()> {
        for clauses in ["DC 0.3 AC 2 45", "ac 2 45 dC=0.3", "DC = 0.3 AC=2 45"] {
            let text = format!(
                "* independent sources\nV1 in 0 PULSE(0 1 1n 1n 1n 2n 8n) {clauses}\n\
                 I1 0 out PWL(0 0 1n 2m) DC 1m\nR1 out 0 1k"
            );
            let deck = parse_spice_str(&text, None)?;
            assert_eq!(deck.ac_polar(0), Some((2., 45.)));
            for c in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
                assert_eq!(c.source_bias("v1", 0., false), Some(0.3));
                assert_eq!(c.source_bias("v1", 3e-9, true), Some(1.));
                assert_eq!(c.source_bias("i1", 0., false), Some(1e-3));
                assert_eq!(c.source_bias("i1", 3e-9, true), Some(2e-3));
            }
        }
        Ok(())
    }

    #[test]
    fn ac_cards_identify_invalid_counts_and_frequency_fields() {
        for scale in ["DEC", "OCT", "LIN"] {
            for (args, field, reason) in [
                ("0 1 10", "points=0", "positive integer"),
                ("-2 1 10", "points=-2", "positive integer"),
                ("1.5 1 10", "points=1.5", "positive integer"),
                ("2 10 1", "stop", "below start"),
                ("2 NaN 1", "start=", "non-finite"),
                ("2 1 1e999", "stop=", "non-finite"),
                ("2 5e-324 1", "start", "subnormal"),
            ] {
                let deck = format!("bad grid\n.ac {scale} {args}");
                assert!(
                    matches!(parse_spice_str(&deck, None),
                        Err(AmsError::ProtocolViolation(msg))
                            if msg.contains(scale) && msg.contains(field) && msg.contains(reason)),
                    "{deck}"
                );
            }
        }
    }

    #[test]
    fn dc_temperature_is_a_deck_setting_and_source_diagnostics_are_located() -> Result<()> {
        let mut deck = parse_spice_str("test\nVbias a 0 1\n.dc temp -40 125 1", None)?;
        deck.set_dc_source("TEMP", -40.)?;
        assert_eq!(deck.options["temp"], "-40");
        assert!(deck.set_dc_source("temp", -273.15).is_err());
        let err = deck.set_dc_source("vbis", 1.).unwrap_err().to_string();
        assert!(
            err.contains("<input>:3:") && err.contains("vbis") && err.contains("vbias"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn ac_and_noise_cards_validate_frequency_domains() {
        for card in [".ac", ".noise v(out) vin"] {
            for grid in [
                "lin 0 1 1",
                "lin 1 0 0",
                "lin 1 -1 2",
                "lin 1 2 1",
                "lin 2 2 1",
                "dec 1 0 1",
                "oct 1 0 0",
            ] {
                let deck = format!("bad grid\n{card} {grid}");
                assert!(
                    matches!(
                        parse_spice_str(&deck, None),
                        Err(AmsError::ProtocolViolation(msg)) if msg.contains("frequency sweep") || msg.contains("point count")
                    ),
                    "{deck}"
                );
            }
        }
        assert!(matches!(
            parse_spice_str("bad noise\n.noise v(out) vin lin 1 0 1", None),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("noise requires positive")
        ));
    }

    #[test]
    fn noise_distinguishes_implicit_ground_from_missing_terminals() -> Result<()> {
        let deck = |probe: &str| {
            parse_spice_str(
                &format!("noise\n.noise v({probe}) vin lin 1 1 1\nVin in 0 1\nR1 in out 1k"),
                None,
            )
        };
        for probe in ["", "out,", ",out", "out, ,in"] {
            assert!(matches!(
                deck(probe),
                Err(AmsError::ProtocolViolation(msg)) if msg.contains("missing output or reference")
            ));
        }
        for (probe, reason) in [
            ("absent", "output node absent"),
            ("out,absent", "reference node absent"),
        ] {
            let d = deck(probe)?;
            assert!(matches!(
                unsafe { d.build_circuit() },
                Err(AmsError::ProtocolViolation(msg)) if msg.contains(reason)
            ));
        }
        for (probe, reference) in [("out", "0"), ("out,gnd", "0"), ("out,IN", "in")] {
            let d = deck(probe)?;
            let c = unsafe { d.build_circuit()? };
            assert_eq!(
                d.noise.unwrap().resolve_output(&c)?,
                (c.node("out").unwrap(), c.node(reference).unwrap())
            );
        }
        Ok(())
    }
}

#[cfg(test)]
mod geometry_tests {
    use super::*;
    use crate::api::AmsError;

    #[test]
    fn inherited_switch_multiplier_scales_only_resistances() -> Result<()> {
        let mut circuit = parse_netlist(
            ".model sw1 sw(ron=8 roff=4k vt=2 vh=0.5)
             .subckt leaf a g
             S1 a 0 g 0 sw1
             S2 a 0 g 0 vt=-0.0
             .ends
             .subckt pair a g
             X1 a g leaf m=2
             .ends
             X2 a g pair m=2
             X3 b g leaf
             .options gmin=1u",
        )?;
        for (index, copies) in [(0, 4.), (2, 1.)] {
            let named = circuit.switch_mut(index);
            assert_eq!((named.ron, named.roff), (8. / copies, 4000. / copies));
            assert_eq!((named.threshold, named.hysteresis), (2., 0.5));
            let inline = circuit.switch_mut(index + 1);
            assert_eq!((inline.ron, inline.roff), (1. / copies, 1e6 / copies));
            assert_eq!(inline.threshold.to_bits(), (-0.0_f64).to_bits());
        }
        Ok(())
    }

    #[test]
    fn exported_switch_models_preserve_multiplicity_and_defaults() -> Result<()> {
        let deck = parse_spice_str(
            "switch export
             .model contact sw(ron=8 vt=-0.0 vh=0.5)
             .subckt cell a g
             S1 a 0 g 0 contact
             S2 a 0 g 0 roff=4k vt=-0.0 vh=0.5
             .ends
             X1 a g cell m=4
             .options gmin=1u",
            None,
        )?;
        assert_eq!(deck.elements().len(), 2);
        for (e, (ron, roff)) in deck.elements().iter().zip([(2., 250_000.), (0.25, 1000.)]) {
            let card = deck.switch_model(e)?;
            assert_eq!(card.value("ron"), Some(ron));
            assert_eq!(card.value("roff"), Some(roff));
            assert_eq!(card.value("vt").unwrap().to_bits(), (-0.0_f64).to_bits());
            assert_eq!(card.value("vh"), Some(0.5));
        }
        Ok(())
    }

    #[test]
    fn inherited_line_multiplier_matches_scaled_ac_response() -> Result<()> {
        let response = |line: &str, copies, workers| {
            let circuit = parse_netlist(&format!(
                ".subckt cable a b\n{line}\n.ends\nX1 a b cable m={copies}
                 V1 src 0 AC 1\nR1 src a 32\nR2 b 0 90"
            ))?;
            let out = circuit.node("b").unwrap();
            circuit.map_ac_frequencies(
                &[1e6, 50e6, 125e6],
                None,
                workers,
                &crate::linear::Backend::Auto,
                |point| {
                    let v = point.x[out.0];
                    [v.re.to_bits(), v.im.to_bits()]
                },
            )
        };
        for (parallel, equivalent) in [
            ("T1 a 0 b 0 z0=200 td=5n", "T1 a 0 b 0 z0=50 td=5n"),
            ("T1 a 0 b 0 z0=200 f=50meg nl=.25", "T1 a 0 b 0 z0=50 td=5n"),
            (
                "O1 a 0 b 0 w\n.model w ltra(len=1 r=40 l=1u g=0.5m c=25p rs=40u gd=2.5e-15)",
                "O1 a 0 b 0 w\n.model w ltra(len=1 r=10 l=250n g=2m c=100p rs=10u gd=1e-14)",
            ),
        ] {
            let expected = response(equivalent, 1, 1)?;
            assert_ne!(expected, response(parallel, 1, 1)?);
            for workers in [1, 20] {
                assert_eq!(response(parallel, 4, workers)?, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn inherited_mtl_multiplier_is_rejected() {
        let result = parse_netlist(
            ".subckt cable a b\nO1 a 0 b 0 w\n.model w mtl(len=1 l11=250n c11=100p)
             .ends\nX1 a b cable m=2",
        );
        let message = result.err().unwrap().to_string();
        assert!(
            message.contains("MTL") && message.contains("multiplier"),
            "{message}"
        );
    }

    #[test]
    fn bare_diode_multiplier_preserves_temperature_scaling() -> Result<()> {
        let instances = "D1 a 0\nD2 b 0 m=4\n.subckt cell p\nD3 p 0 m=2\n.ends\nX1 c cell m=2";
        let deck = parse_spice_str(&format!("bare diodes\n{instances}"), None)?;
        for (diode, copies) in deck.elements().iter().zip([1., 4., 4.]) {
            assert!(diode.args.is_empty());
            assert_eq!(diode.multiplier, copies);
        }
        for temp in [-40, 27, 85] {
            // Exclude the per-instance GMIN shunt from the junction current.
            let options = format!(".temp {temp}\n.options gmin=0");
            let circuit = parse_netlist(&format!("{options}\n{instances}"))?;
            let compact = parse_netlist(&format!("{options}\nD1 a 0 m=4"))?;
            let current = |c: &Circuit, node: &str| -> Result<f64> {
                let mut x = c.initial();
                let i = c.node(node).unwrap().0;
                x[i] = 0.45;
                Ok(c.dc_residual(0., &x)?[i])
            };
            let expected = 4. * current(&circuit, "a")?;
            assert!(expected > 0.);
            for workers in [1, 20] {
                circuit.set_osdi_workers(workers);
                compact.set_osdi_workers(workers);
                for actual in [
                    current(&circuit, "b")?,
                    current(&circuit, "c")?,
                    current(&compact, "a")?,
                ] {
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "temp={temp} workers={workers}"
                    );
                }
            }
        }
        Ok(())
    }

    fn check_error<T>(result: Result<T>, key: &str) {
        let Some(AmsError::ProtocolViolation(msg)) = result.err() else {
            panic!("expected a build error for {key}");
        };
        assert!(msg.to_lowercase().contains(&format!("{key}=")), "{msg}");
        assert!(msg.contains("finite"), "{msg}");
    }

    #[test]
    fn invalid_instance_geometry_and_multipliers() {
        for value in ["0", "-1", "NaN", "Inf"] {
            for (device, model) in [("D1 a 0 dm", "dm d(rs=1)"), ("Q1 a b 0 qm", "qm npn")] {
                for (key, prefix) in [("area", "area="), ("area", ""), ("m", "m=")] {
                    let text = format!("* geometry\n.model {model}\n{device} {prefix}{value}");
                    for result in [
                        parse_netlist(&text),
                        // Built-in models only.
                        parse_spice_str(&text, None).and_then(|d| unsafe { d.build_circuit() }),
                    ] {
                        if device.starts_with('D') && key == "area" && value == "0" {
                            let c = result.unwrap();
                            let a = c.node("a").unwrap().0;
                            let mut x = c.initial();
                            x[a] = 0.45;
                            assert_eq!(c.dc_residual(0., &x).unwrap()[a], 0.);
                            let err = c.check_startup_rows().unwrap_err().to_string();
                            assert!(
                                err.contains("diode area=0 leaves a without an equation"),
                                "{err}"
                            );
                        } else {
                            check_error(result, key);
                        }
                    }
                }
            }
            for key in ["w", "l", "m"] {
                check_error(
                    parse_netlist(&format!(
                        "simulator lang=spectre\nmodel dut mos1\nM1 (d g 0 0) dut {key}={value}"
                    )),
                    key,
                );
            }
        }
    }

    #[test]
    fn edited_bjt_multiplier_is_checked_before_stamping() -> Result<()> {
        let mut deck =
            parse_spice_str("* BJT\n.options gmin=1u\n.model qm npn\nQ1 c b 0 qm", None)?;
        for value in [0., -1., f64::NAN, f64::INFINITY] {
            deck.elements[0].multiplier = value;
            // No native libraries. Exercise the builder independently of parsing.
            check_error(unsafe { deck.circuit_builder() }, "m");
        }
        Ok(())
    }
}

#[cfg(test)]
mod lowering_tests {
    use super::*;
    use crate::{linear::Backend, Config, Node, Simulator};
    use std::fmt::Write;

    #[test]
    fn compact_passives_resolve_parameter_expressions_and_cycles() -> Result<()> {
        let c = parse_netlist(
            ".param r={z ? 1/0 : hypot(3k,4k)} z=0
             R1 p 0 r
             R2 q 0 r * 2
             C1 p 0 max(1p,2p)
             I1 0 p 1m
             I2 0 q 1m",
        )?;
        let dc = c.dc(0., &Backend::Auto)?;
        assert!((dc[c.node("p").unwrap().0] - 5.).abs() < 1e-12);
        assert!((dc[c.node("q").unwrap().0] - 10.).abs() < 1e-12);
        let cycle = parse_netlist(".param a=b\n.params b=a\nR1 p 0 1k")
            .err()
            .unwrap();
        assert!(cycle
            .to_string()
            .contains("<input>:1: <input>:2: circular .param"));
        Ok(())
    }

    #[test]
    fn suffixes_in_expressions_preserve_magnitude_and_tiny_mils() -> Result<()> {
        let deck = parse_spice_str(
            "units\n.param a=1M b=1mEg c=1e-319mil d={1e+3u+2m} e=3E-2K f=1µ g={2.5µm+4.7μF}",
            None,
        )?;
        for (key, expected) in [
            ("a", 1e-3),
            ("b", 1e6),
            ("c", f64::from_bits(1)),
            ("d", 0.003),
            ("e", 30.),
            ("f", 1e-6),
            ("g", 2.5e-6 + 4.7e-6),
        ] {
            assert_eq!(deck.parameters[key], expected);
        }
        for bad in ["1e+", "1e-u", "1A", "1us", "1kk", "1µ2", "1meg2"] {
            assert!(
                parse_spice_str(&format!("bad\n.param x={bad}"), None).is_err(),
                "{bad}"
            );
        }
        Ok(())
    }

    #[test]
    fn engineering_literals_keep_decimal_and_stamp_rounding() -> Result<()> {
        for (literal, suffix, power) in [
            ("1.1", "P", -12),
            ("-0", "m", -3),
            ("4.9406564584124654E-315", "n", -9),
            ("1.7976931348623157e302", "MeG", 6),
            (
                "123456789012345678901234567890123456789012345678901234567890123456789",
                "u",
                -6,
            ),
        ] {
            let (base, exp) = literal.split_once(['e', 'E']).unwrap_or((literal, "0"));
            let scaled = format!("{base}e{}", exp.parse::<i32>().unwrap() + power)
                .parse::<f64>()
                .unwrap();
            let text = format!("{literal}{suffix}");
            assert_eq!(number(&text)?.to_bits(), scaled.to_bits());
            let raw = literal.parse::<f64>().unwrap() * 10_f64.powi(power);
            let stamp = if raw.is_normal() { raw } else { scaled };
            assert_eq!(stamp_number(&text)?.to_bits(), stamp.to_bits());
        }
        assert_eq!(number("3MiL")?.to_bits(), (3e-5_f64 * 2.54).to_bits());
        Ok(())
    }

    #[test]
    fn mos_array_preserves_geometry_and_dc_bits() -> Result<()> {
        let mut spice = String::from(
            "* MOS array\n.model NM nmos level=1 kp=135u vto=.41\nVdd vdd 0 1.8\nVg g 0 .6\n",
        );
        let mut reference = spice.clone();
        for i in 0..24 {
            writeln!(
                spice,
                " R{i} VDD D.{i} 1500\n M{i} D.{i} G GND 0 nm W={i}.7U L=180n\n+ AD=1.1p AS=1.1p  "
            )
            .unwrap();
            writeln!(reference, "R{i} vdd d.{i} 1500\nM{i} d.{i} g 0 0 nm w={i}.7e-6 l=180e-9 ad=1.1e-12 as=1.1e-12").unwrap();
        }
        let deck = parse_spice_str(&spice, None)?;
        let last = &deck.elements()[49];
        assert_eq!(last.nodes, ["d%2e23", "g", "0", "0"]);
        assert_eq!(
            last.args,
            ["nm", "w", "23.7U", "l", "180n", "ad", "1.1p", "as", "1.1p"]
        );
        assert_eq!(last.location.as_ref().unwrap().line, 75);
        let bits = |s: &str| -> Result<Vec<u64>> {
            Ok(parse_netlist(s)?
                .dc(0., &Backend::Auto)?
                .into_iter()
                .map(f64::to_bits)
                .collect())
        };
        assert_eq!(bits(&spice)?, bits(&reference)?);
        Ok(())
    }

    #[test]
    fn controlled_source_upset_adjoint_bitwise_1t_20t() -> Result<()> {
        // Each stage gives V(out) = 2 * (V(stored) - V(ref)). The two
        // current-controlled variants refer forward to the local probe.
        for source in [
            "E1 out 0 stored ref {factor}",
            "G1 0 out stored ref {factor * 1m}",
            "F1 out 0 Vsense {-factor}",
            "H1 out 0 Vsense {factor * 1k}",
        ] {
            let stage = format!("{source}\nVsense stored tap 0\nRs tap ref 1k\nRload out 0 1k");
            let input = ".param factor=2\nVin rail 0 0.4\nVref ref 0 0.1\nRin rail stored 1k\nC1 stored 0 10f";
            let flat = format!("{input}\n{stage}");
            let nested = format!(
                "{input}\n.subckt cell stored ref out\n{stage}\n.ends\nX1 stored ref out cell"
            );
            let mut reference = None;
            for cards in [flat, nested] {
                for osdi_workers in [1, 20] {
                    let circuit = parse_netlist(&cards)?;
                    let stored = circuit.node("stored").unwrap();
                    let out = circuit.node("out").unwrap();
                    // E1/H1 sort before Vin at the root and after it in X1.
                    // Compare every state and adjoint in the same logical order.
                    let mut rows = vec![
                        out,
                        circuit.node("rail").unwrap(),
                        circuit.node("ref").unwrap(),
                        stored,
                        circuit
                            .node("tap")
                            .or_else(|| circuit.node("x1.tap"))
                            .unwrap(),
                    ];
                    for name in ["e1", "h1", "vin", "vref", "vsense"] {
                        rows.extend(
                            circuit
                                .branch(name)
                                .or_else(|| circuit.branch(&format!("x1.{name}"))),
                        );
                    }
                    let config = Config {
                        method: crate::Method::BackwardEuler,
                        initial_step: 1e-12,
                        max_step: 1e-12,
                        adaptive: false,
                        osdi_workers,
                        ..Config::default()
                    };
                    let mut sim = Simulator::new(circuit, config, vec![], true)?;
                    let mut objective = vec![0.; sim.x.len()];
                    objective[out.0] = 1.;
                    let tape = crate::adjoint::AdjointTape::record(&mut sim, 40e-12)?;
                    assert!((sim.voltage(out) - 0.3).abs() < 1e-9, "{source}");
                    let heat = tape.backward(&objective)?;
                    let peaks = heat.top_node_peaks(&[stored], 20e-12, 1)?;
                    assert_eq!(peaks.len(), 1, "{source}");
                    assert!(peaks[0].signed_lambda > 0., "{source}");
                    let bits: Vec<_> = heat
                        .samples
                        .iter()
                        .flat_map(|s| [&s.state[..], &s.lambda[..]])
                        .flat_map(|x| {
                            assert_eq!(x.len(), rows.len());
                            rows.iter().map(move |row| x[row.0].to_bits())
                        })
                        .collect();
                    assert_eq!(
                        &bits,
                        reference.get_or_insert_with(|| bits.clone()),
                        "{source}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn controlled_source_sensitivities_preserve_negative_zero() -> Result<()> {
        let circuit = parse_netlist(
            ".subckt cell input
             E1 a 0 input 0 -0.0
             G1 a 0 input 0 -0.0
             F1 b 0 E1 -0.0
             H1 b 0 E1 -0.0
             .ends
             Vin in 0 1
             X1 in cell m=2",
        )?;
        let output = (circuit.branch("x1.h1").unwrap(), GROUND);
        let table = circuit.dc_sensitivity(output, &Backend::Auto)?;
        for name in ["x1.e1", "x1.g1", "x1.f1", "x1.h1"] {
            let (_, gain) = table.parameters.iter().find(|(n, _)| n == name).unwrap();
            assert_eq!(gain.to_bits(), (-0.0_f64).to_bits(), "{name}");
        }
        Ok(())
    }

    #[derive(Debug, PartialEq)]
    struct Trajectory {
        op: Vec<u64>,
        ac: Vec<[u64; 2]>,
        waveform: Vec<u64>,
        digest: u64,
    }

    fn trajectory(cards: &str, workers: usize) -> Result<Trajectory> {
        let c = parse_netlist(cards)?;
        c.set_osdi_workers(workers);
        let op = c
            .dc(0., &Backend::Auto)?
            .into_iter()
            .map(f64::to_bits)
            .collect();
        let sweep = AcSweep {
            scale: AcScale::Lin,
            points: 3,
            start: 1e6,
            stop: 1e9,
        };
        let ac = c
            .ac_sweep(&sweep, &Backend::Auto)?
            .into_iter()
            .flat_map(|point| point.x)
            .map(|v| [v.re.to_bits(), v.im.to_bits()])
            .collect();
        let config = Config {
            initial_step: 2e-12,
            max_step: 20e-12,
            osdi_workers: workers,
            observe_trajectory_hash: true,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let mut waveform = Vec::new();
        while sim.time < 200e-12 {
            let (step, _) = sim.step(200e-12)?;
            waveform.extend([step.start, step.middle, step.end].map(f64::to_bits));
            for state in [&step.first[..], &step.stage[..], &step.last[..]] {
                waveform.extend(state.iter().map(|v| v.to_bits()));
            }
        }
        let digest = sim.trajectory_digest().expect("complete trajectory");
        Ok(Trajectory {
            op,
            ac,
            waveform,
            digest,
        })
    }

    #[test]
    fn cancellation_follows_paths_across_device_families() -> Result<()> {
        // D1 contributes a small tangent before Ga and Gz cancel. Only
        // R1 survives. In AC and DC, Ib falls between Ia
        // and Iz and rounds away. Gm aliases its two control terminals.
        let cards = "R1 y 0 1
Gz y 0 y 0 -1e20
Ia 0 y 1e20 AC 1e20
Ga y 0 y 0 1e20
Iz y 0 1e20 AC 1e20
D1 y 0 1p 0.026
Ib 0 y 1 AC 1
Gm y 0 y y 2";
        for input in [
            cards.to_owned(),
            cards.lines().rev().collect::<Vec<_>>().join("\n"),
        ] {
            let c = parse_netlist(&input)?;
            let x = c.dc(0., &Backend::Auto)?;
            let y = c.node("y").unwrap().0;
            assert_eq!(x[y].to_bits(), 0);
            let (g, _) = c.jacobians(0., &x)?;
            assert_eq!(g.get(y, y).to_bits(), 1f64.to_bits());
            let sweep = AcSweep {
                scale: AcScale::Lin,
                points: 1,
                start: 1.,
                stop: 1.,
            };
            let v = c.ac_sweep(&sweep, &Backend::Auto)?[0].x[y];
            assert_eq!([v.re.to_bits(), v.im.to_bits()], [0, 0]);
        }
        Ok(())
    }

    #[test]
    fn canonical_slots_100_shuffles_dc_ac_transient() -> Result<()> {
        // Exercise the compact reader, the literal MOS array path and
        // repeated hierarchy with shared ports, junctions and private rows.
        let model = ".model nf nmos level=1 vto=0.35 kp=150u lambda=0.02";
        let cell = format!(
            "{model}
.model dj d(is=1e-14 rs=2 cjo=5f)
.option rshunt=1e12 cshunt=1e-17
.subckt inv g y v
Rload v y 2k
M1 y g 0 0 nf w=4u l=1u
D1 y 0 dj
C1 y 0 20f
.ends"
        );
        let drive = "Vin in 0 PWL(0 0.1 40p 0.1 80p 0.95 200p 0.95) AC 1";
        // Eight full device chunks make worker dispatch observable even
        // on this two-node netlist. Distinct junction areas share one row.
        let mut bank = String::from("Rb in out 1k\nCb out 0 1p\n");
        for i in 0..1024 {
            writeln!(bank, "D{i} 0 out db area={}", i % 7 + 1).unwrap();
        }
        let mut seed = 0x7801_f00d_u64;
        for (header, body) in [
            ("", "Rin in out 100\nRa out 0 1k\nRb out 0 20k\nRc out 0 3k\nC1 out 0 1p\nC2 in out 20f\nIa 0 out 1u AC 1m\nIz out 0 0.3u AC 0.1m"),
            (model, "Vdd rail 0 1\nRz rail out 3k\nCa out 0 50f\nMa out in 0 0 nf w=4u l=1u\nMb out in 0 0 nf w=1u l=1u\nMc out in 0 0 nf w=2u l=1u\nMd out in 0 0 nf w=3u l=1u"),
            (cell.as_str(), "Vdd rail 0 1\nXz in out rail inv\nXa in mid rail inv\nXb mid out rail inv\nC2 mid out 10f\nGtie out 0 mid mid 1u\nF1 out 0 Vdd 0.01"),
            (".model db d(is=1e-18 cjo=1e-18)", bank.as_str()),
        ] {
            let mut cards: Vec<_> = body.lines().chain([drive]).collect();
            let deck = |cards: &[&str]| format!("{header}\n{}", cards.join("\n"));
            let reference = trajectory(&deck(&cards), 1)?;
            assert!(!reference.waveform.is_empty());
            for shuffle in 0..100 {
                for i in (1..cards.len()).rev() {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    cards.swap(i, (seed % (i as u64 + 1)) as usize);
                }
                let input = deck(&cards);
                for workers in [1, 4, 8] {
                    let actual = trajectory(&input, workers)?;
                    assert_eq!(actual.op, reference.op, "DC {shuffle} {workers}T\n{input}");
                    assert_eq!(actual.ac, reference.ac, "AC {shuffle} {workers}T\n{input}");
                    assert_eq!(actual.digest, reference.digest, "hash {shuffle} {workers}T\n{input}");
                    assert_eq!(actual.waveform, reference.waveform, "waveform {shuffle} {workers}T");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn inverter_print_grid_matches_v076_codes_and_edges() -> Result<()> {
        // base/v0.76.0, sim --probe 'v(out)', midpoint crossings linearly
        // interpolated between adjacent 100 ps print samples.
        let deck = parse_spice_str(
            include_str!("../../../tests/pdk_qual/decks/cmos_inverter.sp"),
            None,
        )?;
        let (period, stop) = deck.tran.unwrap();
        let circuit = deck.builtin_builder()?.build()?;
        let out = circuit.node("out").unwrap();
        let mut sim = Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
        let mut samples = Vec::new();
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            loop {
                let t = period * (samples.len() + 1) as f64;
                if t > step.end {
                    break;
                }
                samples.push(step.node_at(out, (t - step.start) / (step.end - step.start)));
            }
        }
        let codes: String = samples
            .iter()
            .map(|&v| if v >= 0.9 { '1' } else { '0' })
            .collect();
        assert_eq!(codes, "1111111111000000000000000111111111111111");
        let edges = samples
            .windows(2)
            .enumerate()
            .filter(|(_, s)| (s[0] >= 0.9) != (s[1] >= 0.9))
            .map(|(i, s)| (i as f64 + 1. + (0.9 - s[0]) / (s[1] - s[0])) * period * 1e12);
        for (ps, reference) in edges.zip([1027.2110411705667, 2527.2077218176673]) {
            assert!((ps - reference).abs() <= 0.05, "{ps} ps vs {reference} ps");
        }
        Ok(())
    }

    const STAGES: usize = 12;

    fn rc_ladders() -> Result<[Circuit; 4]> {
        // Allocate the direct reference by canonical terminal and branch
        // names. The hierarchy spells tap<i> as x<i>.tap.
        let mut b = CircuitBuilder::new();
        let mut nodes: Vec<_> = (0..=STAGES)
            .map(|i| format!("n{i}"))
            .chain((1..=STAGES).map(|i| format!("tap{i}")))
            .collect();
        nodes.sort();
        for name in &nodes {
            b.node(name);
        }
        let mut input = b.node("n0");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.25), (1e-9, 1.)]));
        let mut flat = String::from("Vin n0 0 PWL(0 0.25 1e-9 1)\n");
        let mut hierarchy = format!(
            "ladder\n.subckt stage a b\nR1 a tap 100\nVs tap b 0\nC1 b 0 1e-12\n.ends\n{flat}"
        );
        for i in 1..=STAGES {
            let tap = b.node(&format!("tap{i}"));
            b.resistor(input, tap, 100.);
            input = b.node(&format!("n{i}"));
            b.capacitor(input, GROUND, 1e-12);
            let prev = i - 1;
            writeln!(
                flat,
                "R{i} n{prev} tap{i} 100\nVs{i} tap{i} n{i} 0\nC{i} n{i} 0 1e-12"
            )
            .unwrap();
            writeln!(hierarchy, "X{i} n{prev} n{i} stage").unwrap();
        }
        let mut stages: Vec<_> = (1..=STAGES).collect();
        stages.sort_by_key(|i| i.to_string());
        for &i in &stages {
            let tap = b.node(&format!("tap{i}"));
            let output = b.node(&format!("n{i}"));
            b.voltage(tap, output, Source::Dc(0.));
        }
        b.resistor(input, GROUND, 1200.);
        for deck in [&mut flat, &mut hierarchy] {
            writeln!(deck, "Rload n{STAGES} 0 1200").unwrap();
        }
        let deck = parse_spice_str(&format!("ladder\n{flat}"), None)?;
        let nested = parse_spice_str(&hierarchy, None)?;
        // Neither deck loads native libraries.
        let circuits = [
            b.build()?,
            parse_netlist(&flat)?,
            unsafe { deck.build_circuit()? },
            unsafe { nested.build_circuit()? },
        ];
        assert!(nested.flat_view.get().is_none());
        for (j, circuit) in circuits.iter().enumerate().skip(1) {
            assert_eq!(circuit.branch("vin"), Some(Node(nodes.len())));
            for (rank, i) in stages.iter().enumerate() {
                let probe = if j == 3 {
                    format!("x{i}.vs")
                } else {
                    format!("vs{i}")
                };
                let node = format!("n{i}");
                assert_eq!(
                    circuit.node(&node),
                    Some(Node(nodes.binary_search(&node).unwrap()))
                );
                assert_eq!(circuit.branch(&probe), Some(Node(nodes.len() + rank + 1)));
            }
        }
        Ok(circuits)
    }

    #[test]
    fn rc_ladder_dc_bitwise_1t_20t() -> Result<()> {
        let mut reference = None;
        for workers in [1, 20] {
            for circuit in rc_ladders()? {
                circuit.set_osdi_workers(workers);
                let dc = circuit.dc(0., &Backend::Auto)?;
                assert!((dc[circuit.node(&format!("n{STAGES}")).unwrap().0] - 0.125).abs() < 1e-8);
                let bits: Vec<_> = dc.into_iter().map(f64::to_bits).collect();
                assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
            }
        }
        Ok(())
    }

    #[test]
    fn rc_ladder_transient_bitwise_1t_20t() -> Result<()> {
        let mut reference = None;
        for osdi_workers in [1, 20] {
            for circuit in rc_ladders()? {
                let config = Config {
                    osdi_workers,
                    initial_step: 1e-10,
                    max_step: 1e-10,
                    adaptive: false,
                    ..Config::default()
                };
                let out = circuit.node(&format!("n{STAGES}")).unwrap();
                let mut sim = Simulator::new(circuit, config, vec![], true)?;
                let mut trace = Vec::new();
                while sim.time < 2e-9 {
                    let (step, _) = sim.step(2e-9)?;
                    trace.extend([step.start, step.middle, step.end].map(f64::to_bits));
                    for state in [&step.first[..], &step.stage[..], &step.last[..]] {
                        trace.extend(state.iter().map(|v| v.to_bits()));
                    }
                }
                assert!(sim.voltage(out) > 0.125);
                assert_eq!(&trace, reference.get_or_insert_with(|| trace.clone()));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "netlist_capacitor_tests.rs"]
mod capacitor_tests;
