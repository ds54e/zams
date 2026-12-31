use super::{evaluate, quoted, verdict, LoadedDeck, Monitor, Result};
use std::collections::BTreeMap;
use std::io::Write;
use zams_solve::{
    aging::{BtiRecovery, Damage, HciLuckyElectron, StressLaw, StressVoltage, ThermalHistory},
    Circuit, CircuitBuilder, DenseStep, ModelCard, Node, Source, GROUND,
};

enum Law {
    Standard(StressLaw),
    Recovering(StressLaw, BtiRecovery),
    Lucky(HciLuckyElectron),
}

pub(super) struct Exposure {
    law: Law,
    history: ThermalHistory,
    pub(super) voltage: StressVoltage,
    pub(super) time_resolved: bool,
    pub(super) current: Option<(Node, Node)>,
    damage: Damage,
}
impl Exposure {
    pub fn accept(&mut self, step: &DenseStep) -> zams_solve::Result<()> {
        match &self.law {
            Law::Standard(law) => {
                self.damage
                    .accept(step, law, &self.history, self.voltage, self.current)
            }
            Law::Recovering(law, recovery) => {
                self.damage
                    .accept_bti(step, law, recovery, &self.history, self.voltage)
            }
            Law::Lucky(law) => self.damage.accept_lucky(
                step,
                law,
                &self.history,
                self.voltage,
                self.current.expect("validated HCI current"),
            ),
        }
    }

    fn project(&self, seconds: f64) -> Result<(f64, f64, String)> {
        let ((damage, shift), details) = match &self.law {
            Law::Standard(law) => (
                self.damage.lifetime(seconds, law.n)?,
                r#""note":"BTI recovery is unmodeled""#.to_owned(),
            ),
            Law::Recovering(law, recovery) => {
                let duty = self.damage.stress_duty();
                (
                    self.damage.lifetime_bti(seconds, law.n, recovery)?,
                    format!(
                        r#""note":"BTI duty-cycle recovery","alpha":{duty},"recovery_factor":{}"#,
                        recovery.factor(duty)?
                    ),
                )
            }
            Law::Lucky(law) => (
                self.damage.lifetime(seconds, law.n)?,
                r#""note":"Lucky-electron HCI""#.to_owned(),
            ),
        };
        Ok((damage, shift, details))
    }
}

fn finite(key: &str, s: &str) -> Result<f64> {
    s.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| format!("invalid {key}: {s}").into())
}

const NETWORK_HEADER: &str = "zone,ambient_K,rth_K/W,cth_J/K,power_W,couple_to,rth_couple_K/W";
const MAX_ZONES: usize = 256;
const MAX_COUPLINGS: usize = 2048;

/// Stamp one die tile and return its temperature rise and ambient.
/// Only network zones may omit storage with a zero capacitance.
fn stamp_die(
    builder: &mut CircuitBuilder,
    name: &str,
    [k, r, c, p]: [&str; 4],
    massless: bool,
) -> Result<(Node, f64)> {
    let ambient_k = finite("ambient_K", k)?;
    let power = finite("power_W", p)?;
    if ambient_k <= 0. {
        return Err("invalid ambient_K".into());
    }
    if power < 0. {
        return Err("invalid power_W".into());
    }
    let name = format!("__aging_die_{name}");
    if builder.existing_node(&name).is_some() {
        return Err("thermal node collision".into());
    }
    let rise = builder.thermal_node(&name);
    builder
        .rth(rise, GROUND, finite("rth_K/W", r)?)
        .map_err(|e| format!("rth_K/W: {e}"))?;
    let c = finite("cth_J/K", c)?;
    if !(massless && c == 0.) {
        builder
            .cth(rise, GROUND, c)
            .map_err(|e| format!("cth_J/K: {e}"))?;
    }
    builder.current(GROUND, rise, Source::Dc(power));
    Ok((rise, ambient_k))
}

/// Stamp every zone and coupling, then select the die of the aged device.
/// A row defines a zone and may couple it to another. A row with the four
/// zone fields empty adds a further coupling to a zone defined elsewhere.
fn thermal_network<'a>(
    builder: &mut CircuitBuilder,
    device: &str,
    rows: impl Iterator<Item = &'a str>,
) -> Result<ThermalHistory> {
    let mut zones = BTreeMap::new();
    let mut couplings = Vec::new();
    for row in rows {
        let context = |e: &dyn std::fmt::Display| format!("thermal network row {row:?}: {e}");
        // One field past the limit rejects long rows without splitting them fully.
        let fields = row.splitn(8, ',').collect::<Vec<_>>();
        let [zone, k, r, c, p, target, couple] = fields.as_slice() else {
            return Err(context(&"expected 7 fields").into());
        };
        if zone.is_empty() || zone.contains(char::is_whitespace) {
            return Err(context(&"invalid zone name").into());
        }
        let key = zone.to_ascii_lowercase();
        let defines = [k, r, c, p].iter().any(|s| !s.is_empty());
        if defines {
            if zones.contains_key(&key) {
                return Err(context(&"duplicate zone").into());
            }
            if zones.len() == MAX_ZONES {
                return Err(format!("thermal network exceeds {MAX_ZONES} zones").into());
            }
            let die = stamp_die(builder, zone, [k, r, c, p], true).map_err(|e| context(&e))?;
            zones.insert(key.clone(), die);
        }
        if target.is_empty() && couple.is_empty() {
            if !defines {
                return Err(context(&"missing zone parameters or coupling").into());
            }
            continue;
        }
        let target = target.to_ascii_lowercase();
        if target == key {
            return Err(context(&"zone is coupled to itself").into());
        }
        let r = finite("rth_couple_K/W", couple).map_err(|e| context(&e))?;
        if r <= 0. {
            return Err(context(&"rth_couple_K/W must be positive").into());
        }
        if couplings.len() == MAX_COUPLINGS {
            return Err(format!("thermal network exceeds {MAX_COUPLINGS} couplings").into());
        }
        couplings.push((key, target, r));
    }
    let find = |zone: &str| {
        zones
            .get(zone)
            .copied()
            .ok_or_else(|| format!("unknown thermal zone {zone}"))
    };
    // Targets may be defined on later rows.
    let mut pairs = std::collections::BTreeSet::new();
    for (a, b, r) in &couplings {
        let ((pa, ka), (pb, kb)) = (find(a)?, find(b)?);
        // Listing A,B and B,A would silently halve the resistance.
        if !pairs.insert((a.min(b), a.max(b))) {
            return Err(format!("duplicate thermal coupling {a} to {b}").into());
        }
        builder
            .rth(pa, pb, *r)
            .map_err(|e| format!("rth_couple_K/W: {e}"))?;
        // Nodes hold rises above their own ambient. Heat follows the
        // absolute difference, so drive the ambient part separately.
        if ka != kb {
            let offset = (ka - kb) / r;
            if !offset.is_finite() {
                return Err("rth_couple_K/W: ambient heat flow overflow".into());
            }
            builder.current(pa, pb, Source::Dc(offset));
        }
    }
    let (rise, ambient_k) = find(&device.to_ascii_lowercase())?;
    Ok(ThermalHistory::Die { rise, ambient_k })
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
        let (rise, ambient_k) = stamp_die(&mut builder, device, [k, r, c, p], false)?;
        return Ok((
            deck.finish_circuit(builder)?,
            ThermalHistory::Die { rise, ambient_k },
        ));
    }
    if header == NETWORK_HEADER {
        let history = thermal_network(&mut builder, device, rows)?;
        return Ok((deck.finish_circuit(builder)?, history));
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
    mut out: impl Write,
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
    let recovering = [
        "recovery_fraction",
        "vth_stress_threshold_v",
        "recovery_beta",
    ]
    .iter()
    .any(|key| args.contains_key(key));
    let mut take = |key: &str| {
        args.remove(key)
            .ok_or_else(|| format!("missing aging {key}"))
    };
    let device = take("device")?;
    let mechanism = take("mechanism")?;
    let hci = match mechanism {
        "BTI" => false,
        "HCI" | "hci_lucky" => true,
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
    let a = quantity(
        "A",
        match mechanism {
            "hci_lucky" => "V^(1/n)/A^m/s",
            "HCI" => "V/A/s^n",
            _ => "V/s^n",
        },
    )?;
    let ea_ev = quantity("Ea", "eV")?;
    let n = quantity("n", "1")?;
    let voltage_v = [quantity("Vmin", "V")?, quantity("Vmax", "V")?];
    let temperature_k = [quantity("Tmin", "K")?, quantity("Tmax", "K")?];
    let mut current_range =
        || -> Result<_> { Ok([quantity("Imin", "A")?, quantity("Imax", "A")?]) };
    let law = if mechanism == "hci_lucky" {
        let law = HciLuckyElectron {
            a,
            ea_ev,
            n,
            vds_v: voltage_v,
            temperature_k,
            current_a: current_range()?,
            b_field_v: quantity("b_field_v", "V")?,
            vdsat_v: quantity("vdsat_v", "V")?,
            m_current: quantity("m_current", "1")?,
        };
        law.validate()?;
        Law::Lucky(law)
    } else {
        let law = StressLaw {
            a,
            ea_ev,
            n,
            voltage_v,
            temperature_k,
            current_a: if hci { Some(current_range()?) } else { None },
            gamma_per_v: quantity("gamma", "1/V")?,
        };
        law.validate()?;
        if !hci && recovering {
            let recovery = BtiRecovery {
                recovery_fraction: quantity("recovery_fraction", "1")?,
                recovery_beta: quantity("recovery_beta", "1")?,
                vth_stress_threshold_v: quantity("vth_stress_threshold_v", "V")?,
            };
            recovery.validate()?;
            Law::Recovering(law, recovery)
        } else {
            Law::Standard(law)
        }
    };
    let lifetime = quantity("lifetime", "s")?;
    if lifetime <= 0. {
        return Err("invalid aging lifetime".into());
    }
    if let Some(key) = args.keys().next() {
        return Err(format!("unknown aging {key}").into());
    }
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
    let voltage = if !hci && card.is_mos1() {
        StressVoltage::mos1(pin(1)?, pin(0)?, pin(2)?, polarity < 0.)
    } else {
        (pin(if hci { 0 } else { 1 })?, pin(2)?).into()
    };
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
    // Both aging passes follow the deck verdict: only assertions bind.
    let (before, bad) = evaluate(
        &deck,
        fresh,
        monitors,
        Some(&mut exposure),
        workers,
        super::Scope::Batch(0),
    )?;
    let (d, delta, details) = exposure.project(lifetime)?;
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
        super::Scope::Batch(1),
    )?;
    let resolved = exposure.time_resolved;
    let status = if resolved { "resolved" } else { "UNKNOWN" };
    writeln!(
        out,
        r#"{{"schema":"zams.aging/1","device":{},"mechanism":"{mechanism}",{details},"time_resolved":{resolved},"status":"{status}","damage":{d},"delvto":{shift},"fresh":{before},"aged":{after}}}"#,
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
    use zams_solve::{Config, Simulator};

    fn network(device: &str, rows: &str) -> Result<(Circuit, Node, f64)> {
        let mut builder = CircuitBuilder::new();
        let history = thermal_network(&mut builder, device, rows.lines())?;
        let ThermalHistory::Die { rise, ambient_k } = history else {
            unreachable!("networks resolve to a die")
        };
        Ok((builder.build()?, rise, ambient_k))
    }

    /// Absolute DC temperature of the selected zone.
    fn steady_k(device: &str, rows: &str) -> f64 {
        let (circuit, rise, ambient_k) = network(device, rows).unwrap();
        let sim = Simulator::new(circuit, Config::default(), vec![], true).unwrap();
        ambient_k + sim.voltage(rise)
    }

    #[test]
    fn coupled_zones_match_the_resistive_divider() {
        let rows = "M_hot,300,100,1e-8,0.5,m_VIC,50\nM_vic,300,100,0,0,,";
        // Victim: P Rv Rh / (Rh + Rc + Rv). Aggressor: P Rh (Rc + Rv) / sum.
        for (device, expected) in [("m_vic", 320.), ("M_HOT", 330.)] {
            let k = steady_k(device, rows);
            assert!((k - expected).abs() < 1e-6, "{device} {k}");
        }
        // Further edges reach a third zone in series behind the victim.
        let chain = "a,300,100,0,0.5,b,50\nb,300,100,0,0,,\nc,300,100,0,0,,\nb,,,,,c,50";
        let k = steady_k("c", chain);
        // b sees 100 || 150 = 60, so a drives 0.5 * 100 / 210 through it.
        let expected = 300. + 0.5 * 100. / 210. * 60. * 100. / 150.;
        assert!((k - expected).abs() < 1e-6, "{k} vs {expected}");
    }

    #[test]
    fn coupling_follows_absolute_temperature_across_ambients() {
        let rows = "a,400,100,0,0,b,50\nb,300,100,0,0,,";
        for (device, expected) in [("a", 360.), ("b", 340.)] {
            let k = steady_k(device, rows);
            assert!((k - expected).abs() < 1e-6, "{device} {k}");
        }
    }

    #[test]
    fn network_limits_are_inclusive() {
        let zones =
            |n: usize| -> String { (0..n).map(|i| format!("z{i},300,100,0,0,,\n")).collect() };
        assert!(network("z0", &zones(MAX_ZONES)).is_ok());
        let error = network("z0", &zones(MAX_ZONES + 1)).err().unwrap();
        assert!(error.to_string().contains("256 zones"), "{error}");
        let edges = |n: usize| -> String {
            let pairs = (0..MAX_ZONES).flat_map(|i| (0..i).map(move |j| (i, j)));
            let edges = pairs.take(n).map(|(i, j)| format!("z{i},,,,,z{j},50\n"));
            zones(MAX_ZONES) + &edges.collect::<String>()
        };
        assert!(network("z0", &edges(MAX_COUPLINGS)).is_ok());
        let error = network("z0", &edges(MAX_COUPLINGS + 1)).err().unwrap();
        assert!(error.to_string().contains("2048 couplings"), "{error}");
    }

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
