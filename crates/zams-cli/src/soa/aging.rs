use super::{evaluate, quoted, verdict, LoadedDeck, Monitor, Result};
use std::collections::BTreeMap;
use std::io::Write as _;
use zams_solve::{
    aging::{Damage, StressLaw, ThermalHistory},
    Circuit, DenseStep, ModelCard, Node, Source, GROUND,
};

pub(super) struct Exposure {
    law: StressLaw,
    history: ThermalHistory,
    pub(super) voltage: (Node, Node),
    pub(super) time_resolved: bool,
    pub(super) current: Option<(Node, Node)>,
    damage: Damage,
}
impl Exposure {
    pub fn accept(&mut self, step: &DenseStep) -> zams_solve::Result<()> {
        self.damage
            .accept(step, &self.law, &self.history, self.voltage, self.current)
    }
}

fn finite(key: &str, s: &str) -> Result<f64> {
    s.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| format!("invalid {key}: {s}").into())
}

fn thermal(
    deck: &LoadedDeck,
    device: &str,
    path: &str,
    stop: f64,
    cmin: Option<&String>,
) -> Result<(Circuit, ThermalHistory)> {
    let mut builder = deck.builder()?;
    crate::sim::stamp_cmin(&mut builder, cmin)?;
    let text = crate::source_text::read_bounded_regular_string(
        std::path::Path::new(path),
        crate::source_text::MAX_DATA_BYTES,
    )
    .map_err(|e| format!("--thermal-history {path}: {e}"))?;
    let mut rows = text.lines().filter(|l| !l.trim().is_empty());
    let header = rows.next().ok_or("missing thermal history header")?;
    if header == "device,ambient_K,rth_K/W,cth_J/K,power_W" {
        let fields = rows
            .next()
            .ok_or("missing thermal device")?
            .split(',')
            .collect::<Vec<_>>();
        let [owner, k, r, c, p] = fields.as_slice() else {
            return Err("invalid thermal RC row".into());
        };
        if !owner.eq_ignore_ascii_case(device) || rows.next().is_some() {
            return Err("thermal device mismatch".into());
        }
        let ambient_k = finite("ambient_K", k)?;
        let power = finite("power_W", p)?;
        if ambient_k <= 0. {
            return Err("invalid ambient_K".into());
        }
        if power < 0. {
            return Err("invalid power_W".into());
        }
        let name = format!("__aging_die_{device}");
        if builder.existing_node(&name).is_some() {
            return Err("thermal node collision".into());
        }
        let rise = builder.thermal_node(&name);
        builder
            .rth(rise, GROUND, finite("rth_K/W", r)?)
            .map_err(|e| format!("rth_K/W: {e}"))?;
        builder
            .cth(rise, GROUND, finite("cth_J/K", c)?)
            .map_err(|e| format!("cth_J/K: {e}"))?;
        builder.current(GROUND, rise, Source::Dc(power));
        return Ok((
            deck.finish_circuit(builder)?,
            ThermalHistory::Die { rise, ambient_k },
        ));
    }
    if header != "device,time_s,temperature_K" {
        return Err("expected thermal device,time_s,temperature_K (absolute K)".into());
    }
    let mut data = Vec::new();
    for row in rows {
        let fields = row.split(',').collect::<Vec<_>>();
        let [owner, time, temp] = fields.as_slice() else {
            return Err("invalid thermal history row".into());
        };
        if !owner.eq_ignore_ascii_case(device) {
            return Err("thermal device mismatch".into());
        }
        data.push((finite("time_s", time)?, finite("temperature_K", temp)?));
    }
    let history = ThermalHistory::from_samples(device, device, "K", stop, data)?;
    Ok((deck.finish_circuit(builder)?, history))
}

#[derive(Debug)]
enum AgingModelError {
    UnverifiedDelvto(String),
    UnknownPolarity(String),
    PolarityMismatch,
}

impl std::fmt::Display for AgingModelError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnverifiedDelvto(kind) => write!(
                f,
                "aging unsupported for model {kind}: unverified delvto sign"
            ),
            Self::UnknownPolarity(kind) => write!(f, "unknown aging polarity for model {kind}"),
            Self::PolarityMismatch => f.write_str("aging polarity disagrees with device"),
        }
    }
}

impl std::error::Error for AgingModelError {}

fn delvto_sign(
    card: &ModelCard,
    element: char,
    polarity: f64,
) -> std::result::Result<f64, AgingModelError> {
    // Foundry level cards are lowered to native descriptors with a signed
    // TYPE. Explicit SPICE model kinds take precedence over TYPE.
    let kind = card.model_type.to_ascii_lowercase();
    let declared = match kind.as_str() {
        "pmos" | "__cli_pmos1" => Some(-1.),
        "nmos" | "__cli_nmos1" => Some(1.),
        _ => card
            .numeric
            .iter()
            .rev()
            .find(|(k, _)| k.eq_ignore_ascii_case("type") || k.eq_ignore_ascii_case("devtype"))
            .map(|(_, v)| *v),
    };
    if let Some(value) = declared {
        if !matches!(value, 1. | -1.) {
            return Err(AgingModelError::UnknownPolarity(kind));
        }
        if value != polarity {
            return Err(AgingModelError::PolarityMismatch);
        }
    }
    let sign = match kind.as_str() {
        // MOS1 VTO and Berkeley BSIM4 VTH0 are signed thresholds.
        _ if element == 'm' && card.is_mos1() => polarity,
        "bsim4" | "bsim4_ecl" => polarity,
        // All three share PSP103 TempScaling, which adds DELVTO to
        // the polarity-normalized flat-band voltage VFB_T.
        "psp103va" | "psp103tva" | "pspnqs103va" => 1.,
        _ => return Err(AgingModelError::UnverifiedDelvto(kind)),
    };
    // Supported native models default to NMOS when TYPE is absent.
    if declared.is_none() && polarity != 1. {
        return Err(AgingModelError::PolarityMismatch);
    }
    Ok(sign)
}

pub(super) fn run(
    mut deck: LoadedDeck,
    monitors: &[Monitor],
    path: &str,
    history: &str,
    cmin: Option<&String>,
    workers: Option<usize>,
) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let text = crate::source_text::read_input_text(
        std::path::Path::new(path),
        crate::source_text::MAX_CONFIG_BYTES,
    )?;
    let mut args = BTreeMap::new();
    for line in text
        .lines()
        .map(str::trim)
        .filter(|s| !s.is_empty() && !s.starts_with('#'))
    {
        let (key, value) = line
            .split_once('=')
            .ok_or_else(|| format!("expected aging key=value: {line}"))?;
        if args.insert(key.trim(), value.trim()).is_some() {
            return Err(format!("duplicate aging {key}").into());
        }
    }
    let mut take = |key: &str| {
        args.remove(key)
            .ok_or_else(|| format!("missing aging {key}"))
    };
    let device = take("device")?;
    let mechanism = take("mechanism")?;
    let hci = match mechanism {
        "BTI" => false,
        "HCI" => true,
        _ => return Err("invalid aging mechanism".into()),
    };
    let current = if hci { Some(take("current")?) } else { None };
    let polarity = match take("polarity")? {
        "nmos" => 1.,
        "pmos" => -1.,
        _ => return Err("invalid aging polarity".into()),
    };
    let mut quantity = |key: &str, unit: &str| -> Result<f64> {
        let raw = take(key)?;
        let (x, u) = raw
            .split_once(' ')
            .ok_or_else(|| format!("missing {key} unit {unit}"))?;
        if u.trim() != unit {
            return Err(format!("invalid {key} unit, expected {unit}").into());
        }
        finite(key, x)
    };
    let law = StressLaw {
        a: quantity("A", if hci { "V/A/s^n" } else { "V/s^n" })?,
        ea_ev: quantity("Ea", "eV")?,
        gamma_per_v: quantity("gamma", "1/V")?,
        n: quantity("n", "1")?,
        voltage_v: [quantity("Vmin", "V")?, quantity("Vmax", "V")?],
        temperature_k: [quantity("Tmin", "K")?, quantity("Tmax", "K")?],
        current_a: if hci {
            Some([quantity("Imin", "A")?, quantity("Imax", "A")?])
        } else {
            None
        },
    };
    let lifetime = quantity("lifetime", "s")?;
    if lifetime <= 0. {
        return Err("invalid aging lifetime".into());
    }
    if let Some(key) = args.keys().next() {
        return Err(format!("unknown aging {key}").into());
    }
    law.validate()?;
    let mos = deck
        .elements()
        .iter()
        .find(|e| {
            e.name.eq_ignore_ascii_case(device) && matches!(e.kind, 'm' | 'n') && e.nodes.len() >= 3
        })
        .ok_or_else(|| format!("unknown aging device {device}"))?;
    let card = mos
        .args
        .first()
        .and_then(|name| deck.models.get(name))
        .ok_or("missing aging MOS model")?;
    let sign = delvto_sign(card, mos.kind, polarity)?;
    let (fresh, history) = thermal(&deck, device, history, stop, cmin)?;
    let pin = |i: usize| fresh.node(&mos.nodes[i]).ok_or("missing aging terminal");
    let voltage = (pin(if hci { 0 } else { 1 })?, pin(2)?);
    let current = current
        .map(|probe| -> Result<_> {
            if !probe.to_ascii_lowercase().starts_with("i(") {
                return Err("aging current requires i(branch)".into());
            }
            deck.resolve_pair(probe, &fresh)
        })
        .transpose()?;
    let mut exposure = Exposure {
        law,
        history,
        voltage,
        time_resolved: false,
        current,
        damage: Damage::default(),
    };
    let (before, bad) = evaluate(
        &deck,
        fresh,
        monitors,
        Some(&mut exposure),
        workers,
        super::Scope::Point(0),
    )?;
    let (d, delta) = exposure.damage.lifetime(lifetime, exposure.law.n)?;
    let shift = sign * delta;
    deck.age_threshold(device, shift)?;
    let mut aged = deck.builder()?;
    crate::sim::stamp_cmin(&mut aged, cmin)?;
    let (after, aged_bad) = evaluate(
        &deck,
        deck.finish_circuit(aged)?,
        monitors,
        None,
        workers,
        super::Scope::Point(1),
    )?;
    let resolved = exposure.time_resolved;
    let status = if resolved { "resolved" } else { "UNKNOWN" };
    writeln!(
        crate::outcome::stdout(),
        r#"{{"schema":"zams.aging/1","device":{},"mechanism":"{mechanism}","note":"BTI recovery is unmodeled","time_resolved":{resolved},"status":"{status}","damage":{d},"delvto":{shift},"fresh":{before},"aged":{after}}}"#,
        quoted(device)
    )?;
    if !resolved {
        return Err(
            crate::Exit::Inconclusive.error("aging damage UNKNOWN: unresolved transient drive")
        );
    }
    verdict(
        bad.filter(|(_, e)| *e == crate::Exit::Fail)
            .or(aged_bad)
            .or(bad),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pmos_shift_requires_an_exact_descriptor_even_without_a_pdk() {
        let mut card = ModelCard {
            model_type: String::new(),
            numeric: vec![("type".into(), -1.)],
            strings: vec![],
        };
        for descriptor in ["PSP103VA", "psp103tva", "pspnqs103va"] {
            card.model_type = descriptor.into();
            assert_eq!(delvto_sign(&card, 'n', -1.).unwrap(), 1.);
        }
        card.model_type = "bsim4_ecl".into();
        assert_eq!(delvto_sign(&card, 'n', -1.).unwrap(), -1.);
        card.model_type = "bsim4_custom".into();
        assert!(matches!(
            delvto_sign(&card, 'n', -1.),
            Err(AgingModelError::UnverifiedDelvto(_))
        ));
    }
}
