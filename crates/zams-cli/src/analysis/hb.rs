//! Forced, single-tone harmonic balance on the fully assembled deck.
mod noise;
use super::{Flags, LoadedDeck, Result, Table};
use crate::{expr::scalar, four::Spectrum, measure::Signal};
use zams_solve::{Circuit, Complex64, HarmonicBalance, Node, GROUND};

pub(super) const FLAGS: &[&str] = &[
    "--probe",
    "--fund",
    "--harmonics",
    "--pac",
    "--pxf",
    "--pnoise",
    "--top-k",
    "--spectrum",
    "--frequency",
    "--noise-truncation-tol",
    "--source",
    "--sideband",
    "--start",
    "--stop",
    "--points",
    "--scale",
];

pub(super) const HELP: &str =
    "Solve single-tone harmonic balance for --probe V(p[,n]) or I(branch).
  --fund HZ       Override the fundamental frequency in the HB card.
  --harmonics K   Highest harmonic, 1 through 31 (default 9 without a card).
SPICE .hb FUND K and Spectre hb fund=F harms=K select the analysis grid.
Drive the circuit with a SIN source at FUND. DC is signed, amplitudes are peak,
phases are cosine-referenced to source time zero, and THD is in percent.
  --pac HZ        Tabulate complex conversion at HZ + h*FUND for h=-K..K.
                  Also accepts --pac --frequency HZ or --pac --start HZ
                  [--stop HZ --points N --scale lin|log]. A Spectre hbac card
                  selects PAC and supplies its input frequency grid. With bare
                  --pac, an AC card can also supply the frequency grid.
  --pxf [HZ]      Unit-source gains from HZ + h*FUND to output HZ (Spectre hbxf).
  --pnoise [HZ]   Time-averaged single-sided output PSD (Spectre hbnoise).
                  --source NAME refers noise to a unit input at --sideband H (default 0).
                  --top-k K ranks device and input sideband pairs, with omitted PSD.
                  An unreferenced --sideband filters the ranking. Thermal
                  densities use the deck temperature. half_band_psd retains |h| <= floor(K/2)
                  before maxsideband filtering. Active 1/f is unsupported.
  --noise-truncation-tol X  Maximum relative difference between the full and half-band PSD
                  folds (default 0.01). Increase --harmonics to resolve the noise.
  --spectrum      Report the HB spectrum and THD even when the deck contains hbac.
  --source NAME   Apply a unit probe to this independent voltage or current source.
                  Without it, use Spectre pacmag/pacphase if present, else the AC phasors.
  --sideband H    Report a single signed sideband. Spectre maxsideband limits |h|.
The complex response uses the applied phasor. gain_db is 20 log10 of the
output/input magnitude ratio for a single source. Multiple active sources
leave gain_db empty (null in JSON).
PXF, input references and sideband rankings require non-overlapping positive
and negative probe grids. Total PNoise also supports DC and half harmonics.";

pub(super) fn prepare(deck: &LoadedDeck, flags: &Flags) -> Result<(f64, usize)> {
    let card = deck.rf.hb;
    if flags.contains_key("--fund") && flags.contains_key("--f1") {
        return Err("supply only one of --fund and --f1".into());
    }
    let fund = flags
        .get("--fund")
        .or_else(|| flags.get("--f1"))
        .map(|s| scalar(s))
        .transpose()?
        .or(card.map(|(fund, _)| fund))
        .ok_or("HB requires --fund or an HB analysis card")?;
    let k = flags
        .get("--harmonics")
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or_else(|| card.map_or(crate::four::DEFAULT_HARMONICS, |(_, k)| k));
    if fund <= 0. || !(1..=31).contains(&k) {
        return Err("HB requires a positive --fund and 1 through 31 harmonics".into());
    }
    let stop = fund * k as f64;
    if !stop.is_finite() {
        return Err("harmonic frequency grid overflow".into());
    }
    Ok((fund, k))
}

pub(super) fn differential(block: &[Complex64], p: Node, n: Node) -> Complex64 {
    let at = |node: Node| {
        if node == GROUND {
            Complex64::default()
        } else {
            block[node.0]
        }
    };
    at(p) - at(n)
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let mut modes = ["--spectrum", "--pac", "--pxf", "--pnoise"]
        .into_iter()
        .filter(|m| flags.contains_key(*m));
    let mode = modes.next();
    if modes.next().is_some() {
        return Err("choose either --spectrum or --pac, --pxf, --pnoise exclusively".into());
    }
    let cards = [
        ("--pac", deck.rf.hbac.is_some()),
        ("--pxf", deck.rf.hb_readouts.contains_key("hbxf")),
        ("--pnoise", deck.rf.hb_readouts.contains_key("hbnoise")),
    ];
    let mut cards = cards.into_iter().filter(|v| v.1);
    let mode = if let Some(m) = mode {
        m
    } else {
        let first = cards.next();
        if cards.next().is_some() {
            return Err("multiple HB readouts: select --pac, --pxf or --pnoise".into());
        }
        first.map_or("--spectrum", |v| v.0)
    };
    let card = match mode {
        "--pxf" => deck.rf.hb_readouts.get("hbxf"),
        "--pnoise" => deck.rf.hb_readouts.get("hbnoise"),
        _ => None,
    };
    let label = flags
        .get("--probe")
        .or_else(|| card.and_then(|c| c.probe.as_ref()))
        .ok_or("missing --probe")?
        .to_ascii_lowercase();
    if mode == "--pnoise" {
        return noise::run(deck, flags, table, workers, &label, false);
    }
    if flags.contains_key("--noise-truncation-tol") {
        return Err("--noise-truncation-tol requires HB PNoise".into());
    }
    if flags.contains_key("--top-k") {
        return Err("--top-k requires HB PNoise".into());
    }
    let (fund, k) = prepare(deck, flags)?;
    let circuit = deck.circuit()?;
    let (p, n) = parse_signal(deck, &label)?.nodes(&circuit)?;
    circuit.set_osdi_workers(workers);
    let hb = circuit.harmonic_balance(fund, k)?;
    deck.resistances(&circuit)?.check_hb(&hb)?;
    if mode == "--pxf" {
        return pxf_table(deck, flags, &circuit, &hb, (p, n), &label, table);
    }
    if mode == "--pac" {
        return pac_table(deck, flags, &circuit, &hb, (p, n), table);
    }
    if super::lti::sweep_override(flags)
        || ["--frequency", "--source", "--sideband"]
            .iter()
            .any(|key| flags.contains_key(*key))
    {
        return Err("HB probe frequency, source and sideband options require PAC output".into());
    }
    let bins: Vec<_> = hb
        .harmonics
        .iter()
        .enumerate()
        .map(|(h, block)| differential(block, p, n) * if h == 0 { 1. } else { 2. })
        .collect();
    let ac_peak = bins[1..].iter().map(|z| z.abs()).fold(0., f64::max);
    super::spectrum_table(Spectrum::from_bins(label, fund, bins, ac_peak)?, table)
}

fn pac_table(
    deck: &LoadedDeck,
    flags: &Flags,
    circuit: &Circuit,
    hb: &HarmonicBalance,
    (p, n): (Node, Node),
    table: &mut Table,
) -> Result<()> {
    let k = hb.harmonics.len() - 1;
    let fund = hb.frequency_hz;
    let frequencies = frequencies(deck, flags, "--pac", "hbac")?;
    let drive = crate::periodic::drive(
        deck,
        circuit,
        hb.harmonics[0].len(),
        flags.get("--source").map(String::as_str),
    )?;
    if drive.active_sources == 0 {
        return Err("HB PAC requires a nonzero AC drive or --source NAME".into());
    }
    let bands = if let Some(value) = flags.get("--sideband") {
        let h = value.parse::<i32>()?;
        h..=h
    } else {
        let max = deck.rf.max_sideband.unwrap_or(k) as i32;
        -max..=max
    };
    if *bands.start() < -(k as i32) || *bands.end() > k as i32 {
        return Err(format!("HB PAC sideband must be in -{k}..={k}").into());
    }
    table.columns(
        [
            "input_hz",
            "sideband",
            "output_hz",
            "real",
            "imag",
            "magnitude",
            "gain_db",
            "phase_deg",
        ]
        .map(String::from),
    )?;
    for hz in frequencies {
        let blocks = circuit.hb_pac(hb, hz, &drive.rhs)?;
        for h in bands.clone() {
            let output_hz = f64::from(h).mul_add(fund, hz);
            let v = differential(&blocks[(h + k as i32) as usize], p, n);
            let magnitude = v.abs();
            if !magnitude.is_finite() {
                return Err("non-finite HB PAC response".into());
            }
            let db = if drive.active_sources == 1 && (magnitude > 0. || !table.json) {
                (20. * (magnitude.log10() - drive.reference_magnitude.log10())).to_string()
            } else if table.json {
                "null".to_owned()
            } else {
                String::new()
            };
            let phase = v.im.atan2(v.re).to_degrees();
            table.row(&format!(
                "{hz},{h},{output_hz},{},{},{magnitude},{db},{phase}",
                v.re, v.im
            ));
        }
    }
    Ok(())
}

fn parse_signal(deck: &LoadedDeck, label: &str) -> Result<Signal> {
    Signal::parse(label, "tran", &str::to_owned, &|name| {
        deck.name(name).to_owned()
    })
}

fn frequencies(deck: &LoadedDeck, flags: &Flags, mode: &str, analysis: &str) -> Result<Vec<f64>> {
    let hz = flags.get(mode).filter(|s| !s.is_empty());
    let frequency = flags.get("--frequency");
    let sweep = super::lti::sweep_override(flags);
    if (hz.is_some() && frequency.is_some()) || ((hz.is_some() || frequency.is_some()) && sweep) {
        return Err("supply only one probe frequency or sweep grid".into());
    }
    Ok(if let Some(value) = hz.or(frequency) {
        vec![scalar(value)?]
    } else {
        super::lti::prepare_sweep(deck, analysis, flags)?
    })
}

fn quoted(value: &str, json: bool) -> String {
    if json {
        crate::quoted(value)
    } else {
        format!("\"{}\"", value.replace('"', "\"\""))
    }
}

fn source_name<'a>(
    deck: &'a LoadedDeck,
    source: &'a zams_solve::XfSource,
) -> (&'a str, &'static str) {
    use zams_solve::XfSource::*;
    match source {
        Voltage(s) => (deck.display_name(s), "V"),
        Current(s) => (deck.display_name(s), "A"),
        RfPort(i) => (&deck.rf.ports[*i].name, "V"),
    }
}

fn band(value: i32, k: usize) -> Result<usize> {
    if value.unsigned_abs() as usize > k {
        return Err(format!("reference sideband must be in -{k}..={k}").into());
    }
    Ok((value + k as i32) as usize)
}

fn pxf_table(
    deck: &LoadedDeck,
    flags: &Flags,
    circuit: &Circuit,
    hb: &HarmonicBalance,
    output: (Node, Node),
    probe: &str,
    table: &mut Table,
) -> Result<()> {
    let card = deck.rf.hb_readouts.get("hbxf");
    let source = flags
        .get("--source")
        .or_else(|| card.and_then(|c| c.source.as_ref()));
    let k = hb.harmonics.len() - 1;
    let selected = flags
        .get("--sideband")
        .map(|s| s.parse())
        .transpose()?
        .or(card.and_then(|c| c.reference));
    let max = card.and_then(|c| c.limit).unwrap_or(k);
    if max > k {
        return Err("maxsideband exceeds HB order".into());
    }
    if let Some(h) = selected {
        band(h, k)?;
    }
    table.columns(
        [
            "output_hz",
            "sideband",
            "input_hz",
            "source",
            "units",
            "real",
            "imag",
            "magnitude",
            "phase_deg",
        ]
        .map(str::to_owned),
    )?;
    for hz in frequencies(deck, flags, "--pxf", "hbxf")? {
        let xf = circuit.hb_pxf(hb, hz, output)?;
        let mut labels: Vec<_> = xf
            .sources
            .iter()
            .enumerate()
            .map(|(i, s)| (i, source_name(deck, s)))
            .filter(|(_, (s, _))| source.is_none_or(|v| v.eq_ignore_ascii_case(s)))
            .collect();
        if source.is_some() && labels.is_empty() {
            return Err("unknown HB PXF source".into());
        }
        labels.sort_by_key(|&(_, (name, _))| name);
        for (j, pt) in xf.points.iter().enumerate() {
            let h = j as i32 - k as i32;
            if selected.map_or(h.unsigned_abs() as usize > max, |s| s != h) {
                continue;
            }
            for &(i, (name, input_unit)) in &labels {
                let v = pt.gains[i];
                let out_unit = if probe.starts_with("i(") { "A" } else { "V" };
                let mag = v.abs();
                if !mag.is_finite() {
                    return Err("non-finite HB PXF magnitude".into());
                }
                table.row(&format!(
                    "{hz},{h},{},{},\"{out_unit}/{input_unit}\",{},{},{mag},{}",
                    pt.frequency_hz,
                    quoted(name, table.json),
                    v.re,
                    v.im,
                    v.im.atan2(v.re).to_degrees()
                ));
            }
        }
    }
    Ok(())
}

pub(super) fn rf_noise(
    deck: &mut LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    if flags.get("--engine").map(String::as_str) != Some("hb") {
        return Err("RF noise figure requires --engine hb".into());
    }
    if [
        "--ip3",
        "--p1db",
        "--samples",
        "--start-dbm",
        "--stop-dbm",
        "--step-db",
    ]
    .iter()
    .any(|s| flags.contains_key(*s))
    {
        return Err("RF noise figure is a separate extraction from a power sweep".into());
    }
    if deck.rf.analyzed_ports().len() != 2 {
        return Err("RF noise figure requires two analyzed ports".into());
    }
    for (port, key) in deck.rf.ports.iter_mut().zip(["--rs", "--rl"]) {
        if let Some(value) = flags.get(key) {
            port.z0 = scalar(value)?;
        }
    }
    let [p, n] = &deck.rf.ports[1].pins;
    let label = format!("v({p},{n})");
    noise::run(deck, flags, table, workers, &label, true)
}
