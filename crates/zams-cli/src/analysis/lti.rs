mod diff_stb;
mod fra;
mod recycle;
use super::*;
use crate::deck::{Contributor, TypedNoise};
use crate::devices::NoiseStamp;
use raw::Sample::{Complex, Real};
use std::{collections::BTreeSet, sync::Arc};
use zams_solve::noise_adjoint::{NoiseAdjointOptions, NoiseQuadrature, SourceResistance};
use zams_solve::{ac_recycling::SweepConfig, AcSweep, Complex64, Node, GROUND};

fn noise_error(e: zams_api::AmsError) -> Box<dyn std::error::Error> {
    match e {
        zams_api::AmsError::NoiseUnresolved(_) => e.into(),
        _ => crate::outcome::execution(e),
    }
}

fn write_noise(
    table: &mut Table,
    deck: &LoadedDeck,
    source: &str,
    output: Option<RawOutput<'_>>,
    points: &[[f64; 3]],
) -> Result<()> {
    if !table.requests.is_empty() {
        table.frequency_files = crate::batch_plan::FrequencyData::Noise(source, points).encode(
            deck,
            table.run,
            &table.requests,
        )?;
    }
    let Some(output) = output else { return Ok(()) };
    // The console reports power per Hz. SPICE3 noise vectors are amplitudes.
    let samples: Vec<_> = points
        .iter()
        .map(|&[hz, output, input]| [Real(hz), Real(output.sqrt()), Real(input.sqrt())])
        .collect();
    let rows: Vec<_> = samples.iter().map(|row| row.as_slice()).collect();
    let mut plot = raw::noise_plot("Zams noise", output.encoding, &[], &rows);
    plot.analysis = raw::RawAnalysis::noise(deck, source);
    output.publish(|path| raw::write_raw_plots_atomic(path, &[plot]))
}

fn write_stb(output: RawOutput<'_>, points: &[[raw::Sample; 2]]) -> Result<()> {
    let rows: Vec<_> = points.iter().map(|row| row.as_slice()).collect();
    let plot = raw::stb_plot("Zams stability", output.encoding, &rows);
    output.publish(|path| raw::write_raw_plots_atomic(path, &[plot]))
}

pub(super) fn sweep_override(flags: &Flags) -> bool {
    ["--start", "--stop", "--points", "--scale"]
        .iter()
        .any(|k| flags.contains_key(*k))
}

pub(crate) fn prepare_sweep(deck: &LoadedDeck, command: &str, flags: &Flags) -> Result<Vec<f64>> {
    // Keep SP's fixed DEC/OCT spacing when borrowing its sweep for AC.
    let command = if command == "ac"
        && deck.ac.is_none()
        && deck.rf.sweep.is_some()
        && !sweep_override(flags)
        && deck.rf.ports.iter().any(|p| p.source_ac.is_some())
    {
        "sp"
    } else {
        command
    };
    let (card, grid) = match command {
        "ac" => (deck.ac, "ac"),
        "xf" => deck
            .rf
            .xf
            .as_ref()
            .map_or((deck.ac, "ac"), |xf| (Some(xf.1), "xf")),
        "sp" => (deck.rf.sweep, "sp"),
        "hbxf" | "hbnoise" | "pnoise" | "qpac" | "qpxf" => deck
            .rf
            .hb_readouts
            .get(command)
            .map_or((deck.ac, "ac"), |card| (Some(card.sweep), command)),
        "hbac" if deck.rf.hbac.is_none() => (deck.ac, "ac"),
        "hbac" => (deck.rf.hbac, "hbac"),
        "sens" => (deck.sens.as_ref().and_then(|s| s.sweep), "sens"),
        "noise" => (deck.noise.as_ref().map(|s| s.sweep), "noise"),
        "stb" => (deck.stb.as_ref().map(|s| s.sweep), "stb"),
        _ => unreachable!(),
    };
    let frequencies = frequency_grid(flags, card, deck.grids.get(grid), command).map_err(|e| {
        if command == "noise" && card.is_some() && !sweep_override(flags) {
            crate::front::located_at(deck.rf.noise_origin.as_ref(), format!(".noise sweep: {e}"))
                .into()
        } else {
            e
        }
    })?;
    if frequencies.is_empty() {
        return Err("empty frequency grid".into());
    }
    // Native sweeps check positive frequencies for normality. Apply the same
    // rule to CLI interpolation and Spectre's merged explicit frequencies.
    if matches!(command, "ac" | "stb" | "sens" | "noise" | "sp" | "xf") {
        crate::limits::points("frequency sweep", frequencies.len())?;
        for &hz in &frequencies {
            if hz.is_subnormal() {
                return Err(format!("subnormal frequency {hz:e} Hz in {command} sweep").into());
            }
            if !hz.is_finite() || hz < 0. || (hz == 0. && command == "noise") {
                return Err(format!("invalid {command} frequency {hz} Hz").into());
            }
        }
    }
    Ok(frequencies)
}

fn frequency_grid(
    flags: &Flags,
    card: Option<AcSweep>,
    spectre: Option<&crate::spectre::FrequencyGrid<f64>>,
    command: &str,
) -> Result<Vec<f64>> {
    if !sweep_override(flags) {
        let card = card.ok_or("missing frequency sweep card or --start")?;
        if matches!(command, "sp" | "noise") {
            crate::rf::check_frequencies(
                card.start,
                card.stop,
                spectre.map_or(&[], |s| &s.explicit),
            )?;
        }
        if spectre.is_none() {
            crate::limits::frequency(card)?;
            return Ok(match command {
                "noise" | "sp" | "sens" => card.fixed_frequencies()?,
                _ => card.frequencies()?,
            });
        }
        let mut points = Vec::new();
        super::grid::frequencies(command, card, spectre, |hz| {
            points.try_reserve(1)?;
            points.push(hz);
            Ok(())
        })?;
        return Ok(points);
    }
    let start = scalar(flags, "--start")?;
    let (stop, points) = if flags.contains_key("--stop") || flags.contains_key("--points") {
        (scalar(flags, "--stop")?, count(flags, "--points")?)
    } else {
        (start, 1)
    };
    let log = match flags.get("--scale").map(String::as_str).unwrap_or("log") {
        "lin" => false,
        "log" => true,
        _ => return Err("--scale requires lin or log".into()),
    };

    let allow_dc =
        matches!(command, "xf" | "hbnoise" | "stb") || (matches!(command, "ac" | "sens") && !log);
    if command == "sp" {
        crate::rf::check_frequencies(start, stop, &[])?;
        if (start == stop) != (points == 1) {
            return Err(
                "use one point for equal endpoints and multiple points for distinct endpoints"
                    .into(),
            );
        }
    } else if start < 0.
        || (start == 0. && (!allow_dc || (log && points > 1)))
        || stop < start
        || (start == stop) != (points == 1)
        || !(TAU * stop).is_finite()
    {
        return Err(if allow_dc {
            "invalid frequency sweep endpoints or sample count"
        } else {
            "AC requires positive frequencies and distinct endpoints for a multi-point sweep"
        }
        .into());
    }
    fixed_grid(start, stop, points, log)
}
pub(crate) fn fixed_grid(start: f64, stop: f64, points: u64, log: bool) -> Result<Vec<f64>> {
    let mut frequencies = Vec::new();
    crate::limits::points("frequency sweep", usize::try_from(points)?)?;
    frequencies.try_reserve_exact(usize::try_from(points)?)?;
    for i in 0..points {
        let hz = if i == 0 {
            start
        } else if i == points - 1 {
            stop
        } else {
            let t = i as f64 / (points - 1) as f64;
            if log {
                ((1. - t) * start.ln() + t * stop.ln()).exp()
            } else {
                (stop - start).mul_add(t, start)
            }
        };
        if !hz.is_finite() || frequencies.last().is_some_and(|&prev| hz <= prev) {
            return Err("unrepresentable frequency spacing".into());
        }
        frequencies.push(hz);
    }
    Ok(frequencies)
}

pub(super) fn stb_probe<'a>(deck: &'a LoadedDeck, flags: &'a Flags) -> Result<&'a str> {
    flags
        .get("--probe")
        .map(|s| {
            crate::deck::probe::validate_name(s, "branch")
                .map_err(|e| format!("invalid --probe {s:?}: {e}"))?;
            deck.element_name(s)
        })
        .transpose()?
        .or_else(|| deck.stb.as_ref().map(|s| s.probe.as_str()))
        .ok_or_else(|| "missing STB probe".into())
}

// Native source indices count loaded instances in assembly order. Keep
// descriptor names and indices distinct, even for equal powers on one device.
pub(crate) struct OsdiNoiseNames<'a>(Vec<&'a str>);

impl<'a> OsdiNoiseNames<'a> {
    pub(crate) fn new(deck: &'a LoadedDeck) -> Self {
        Self(
            deck.assembly_order()
                .into_iter()
                .map(|(_, e)| e)
                .filter(|e| crate::deck::osdi_instance(deck, e))
                .map(|e| deck.display_name(&e.name))
                .collect(),
        )
    }

    pub(crate) fn split<'b>(&self, id: &'b str) -> Option<(&'a str, &'b str)> {
        let (index, source) = id.strip_prefix("osdi[")?.split_once("].")?;
        Some((*self.0.get(index.parse::<usize>().ok()?)?, source))
    }

    pub(super) fn label<'b>(&self, id: &'b str) -> std::borrow::Cow<'b, str> {
        match self.split(id) {
            Some((name, source)) => format!("{name}.{source}").into(),
            None => id.into(),
        }
    }
}

// Match frequency-domain assembly in LoadedDeck::base_builder_with_observer.
// Lossless scalar O lines have a branch current instead of a wave channel.
// Each remaining channel already combines all its correlated waves.
fn channel_names(deck: &LoadedDeck, circuit: &Circuit) -> BTreeMap<Arc<str>, Contributor> {
    deck.assembly_order()
        .into_iter()
        .map(|(_, e)| e)
        .filter(|e| e.kind == 'o' && circuit.branch(&e.name).is_none())
        .map(|e| e.name.as_str())
        .chain(deck.rf.lines.iter().map(|line| line.name.as_str()))
        .chain(deck.nports.iter().filter_map(|port| port.channel_name()))
        .enumerate()
        .map(|(i, name)| {
            (
                format!("channel[{i}]").into(),
                Contributor::element(deck.display_name(name).to_owned()),
            )
        })
        .collect()
}

// The ranked sweep exposes only devices with noise sources. Recover their
// assembly order from the numeric IDs, skipping gaps from noiseless stamps
// (e.g. TABLE capacitors and compact diode charge devices).
fn noise_names(
    deck: &LoadedDeck,
    circuit: &Circuit,
    typed: Option<&TypedNoise>,
    owners: &BTreeMap<NoiseStamp, String>,
    sources: &[(Arc<str>, f64)],
) -> Result<BTreeMap<Arc<str>, Contributor>> {
    let mut names = channel_names(deck, circuit);
    let mut devices = BTreeMap::<usize, Vec<&Arc<str>>>::new();
    let mut resistors = BTreeSet::new();
    let mut named = BTreeSet::new();
    for (id, _) in sources {
        let stamp = NoiseStamp::parse(id);
        if let Some(name) = stamp.and_then(|key| owners.get(&key)) {
            names.insert(
                id.clone(),
                Contributor::element(deck.display_name(name).to_owned()),
            );
        } else if let Some(NoiseStamp::Device(index)) = stamp {
            if let Some(owner) = typed.and_then(|t| t.contributors.get(id.as_ref())) {
                names.insert(id.clone(), owner.clone());
            } else {
                devices.entry(index).or_default().push(id);
            }
        } else if let Some(NoiseStamp::Resistor(index)) = stamp {
            resistors.insert(index);
        } else {
            named.insert(id.as_ref());
        }
    }

    // Bind actual assembly indices before consuming the remaining devices
    // in assembly order. Meyer and junction charge stamps leave gaps in the IDs.
    for (name, device) in circuit.smooth_switch_noise_indices() {
        // Rank the fixed contact and the variable conductance together.
        let owner = Contributor::element(deck.display_name(name).to_owned());
        names.insert(name.into(), owner.clone());
        for id in devices.remove(&device).into_iter().flatten() {
            names.insert(id.clone(), owner.clone());
        }
    }
    for (name, channel, series) in circuit.mos1_noise_indices() {
        let owner = || Contributor::element(deck.display_name(name).to_owned());
        for id in devices.remove(&channel).into_iter().flatten() {
            names.insert(id.clone(), owner());
        }
        for i in series {
            if resistors.remove(&i) {
                names.insert(format!("resistor[{i}]").into(), owner());
            }
        }
    }
    let mut devices = devices.into_values();
    let mut resistors = resistors.into_iter();
    let mut diode = 0;
    let mut bias = None;
    for (_, e) in deck.assembly_order() {
        let element = || Contributor::element(deck.display_name(&e.name).to_owned());
        let count = match e.kind {
            'q' | 'j' => 1,
            'r' if e.args.first().is_some_and(|arg| arg == "table") => 1,
            'd' => {
                let index = diode;
                diode += 1;
                if named.contains(e.name.as_str()) {
                    // Compact junction and optional named series resistance.
                    let series = format!("{}.rs", e.name);
                    if named.contains(series.as_str()) {
                        names.insert(series.into(), element());
                        names.insert(e.name.as_str().into(), element());
                    }
                    continue;
                }
                // Foundry diodes expose series resistors first, followed by
                // the bottom junction and optional sidewall. Only the row
                // layout matters here. The sweep supplies the actual powers.
                let sources: Vec<_> = circuit
                    .diode_white_noise(index, bias.get_or_insert_with(|| circuit.initial()))
                    .collect();
                let anode = circuit.diode_anode(index);
                let cathode = sources.last().ok_or("missing diode noise sources")?.1;
                let series = sources
                    .iter()
                    .position(|&(p, n, _)| p == anode && n == cathode)
                    .ok_or("missing diode junction noise")?;
                for _ in 0..series {
                    let i = resistors.next().ok_or("missing diode series noise")?;
                    names.insert(format!("resistor[{i}]").into(), element());
                }
                sources.len() - series
            }
            _ => continue,
        };
        for _ in 0..count {
            for id in devices.next().ok_or("missing netlist device noise")? {
                names.insert(id.clone(), element());
            }
        }
    }
    Ok(names)
}

// Combine transferred powers by owner before truncating. Keep the first
// source ID for each owner so equal powers retain their original order.
fn rank_noise(
    names: &BTreeMap<Arc<str>, Contributor>,
    sources: &mut Vec<(Arc<str>, f64)>,
    k: usize,
) {
    if names.is_empty() {
        sources.truncate(k);
        return;
    }
    let mut totals = BTreeMap::new();
    for (id, power) in sources.iter() {
        if let Some(owner) = names.get(id) {
            *totals.entry(owner).or_insert(0.) += power;
        }
    }
    sources.retain_mut(|(id, power)| {
        let Some(owner) = names.get(id) else {
            return true;
        };
        let Some(total) = totals.remove(owner) else {
            return false;
        };
        *power = total;
        true
    });
    sources.sort_by(|a, b| b.1.total_cmp(&a.1));
    sources.truncate(k);
}

pub(crate) fn noise_nodes(
    c: &Circuit,
    output: &(String, String),
    origin: Option<&zams_solve::SourceLine>,
) -> Result<(Node, Node)> {
    let node = |name: &str| {
        c.probe_node(name).ok_or_else(|| {
            crate::front::located_at(origin, format!("unknown noise output node {name}"))
        })
    };
    Ok((node(&output.0)?, node(&output.1)?))
}

fn noise_reference<'a>(
    deck: &'a LoadedDeck,
    flags: &'a Flags,
    source: &'a str,
) -> Result<SourceResistance<'a>> {
    let Some(value) = flags.get("--rs") else {
        if deck
            .rf
            .ports
            .iter()
            .any(|p| p.name.eq_ignore_ascii_case(source))
        {
            return Ok(SourceResistance::Resistor(source));
        }
        return Ok(SourceResistance::Fixed(50.));
    };
    match number("--rs", value) {
        Ok(r) if r > 0. => Ok(SourceResistance::Fixed(r)),
        Ok(_) => Err("--rs requires a positive source resistance".into()),
        Err(_) => Ok(SourceResistance::Resistor(deck.element_name(value)?)),
    }
}

pub(super) fn run(
    command: &str,
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let freqs = prepare_sweep(deck, command, flags)?;
    table.check_nport_band(deck, freqs.iter().copied().fold(0., f64::max));
    if flags.contains_key("--fra") {
        return fra::run(deck, flags, table, workers, &freqs);
    }
    if flags.contains_key("--periodic") {
        return periodic_stb(deck, flags, table, workers, &freqs);
    }
    let pair = deck
        .stb
        .as_ref()
        .filter(|s| command == "stb" && s.probe.contains(','))
        .map(|s| &s.probe);
    if let Some(pair) = flags.get("--diff-probes").or(pair) {
        if raw_output(deck, flags)?.is_some() {
            return Err("--raw-out requires a single STB probe".into());
        }
        if flags.contains_key("--probe") {
            return Err("select either --probe or --diff-probes".into());
        }
        return diff_stb::run(deck, &freqs, pair, workers, table);
    }
    let source = flags
        .get("--source")
        .map(|s| deck.element_name(s))
        .transpose()?;
    let mut excitation = None;
    let mut owners = BTreeMap::new();
    let (mut c, typed_noise) = if command == "noise" && flags.contains_key("--sens") {
        (deck.sensitivity_circuit()?, None)
    } else if command == "noise"
        && (flags.contains_key("--top-k") || flags.contains_key("--group-by"))
    {
        // R= laws are stamped after the native devices, regardless of deck order.
        let observer = crate::devices::Observer::ResistorNoise(&mut owners);
        let (builder, typed) = deck.assemble(true, None, Some(observer))?;
        (deck.finish_circuit(builder)?, typed)
    } else if command == "ac" && flags.contains_key("--recycle") {
        let (c, drive) = recycle::prepare(deck, source, &freqs)?;
        excitation = Some(drive);
        (c, None)
    } else {
        (circuit(deck)?, None)
    };
    if let Some(name) = source {
        c.xf_source(name)?;
    }
    if command == "ac" {
        deck.plan_floats(
            &mut c,
            crate::cards::Analysis::Ac,
            flags,
            table.requests.iter(),
        )?;
    }
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    match command {
        "ac" => {
            let probes = table.waveform_selection(deck, &c, flags, raw::Analysis::Ac)?;
            let nodes = probes
                .iter()
                .map(|probe| {
                    let label = probe.to_string();
                    op::AcOutput::bind(deck, &c, &label, source)
                        .map_err(|e| deck.saves.error(&label, e))
                })
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let mut measures = crate::measure::start_deck(deck, "ac", &c)?;
            let project = |point: zams_solve::AcPoint| {
                (
                    phasor_row(point.frequency_hz, nodes[0].sample(&point)),
                    nodes[1..]
                        .iter()
                        .map(|signal| signal.sample(&point))
                        .collect::<Vec<_>>(),
                    crate::measure::ac_readings(&point, &measures),
                )
            };
            let points = if let Some(excitation) = excitation {
                let readouts: Vec<_> = nodes
                    .iter()
                    .flat_map(|p| p.pairs())
                    .chain(measures.iter().flat_map(|m| m.probe_pairs()))
                    .flatten()
                    .filter(|&n| n != GROUND)
                    .map(|n| n.0)
                    .collect();
                let config = SweepConfig {
                    workers,
                    tol: 1e-14,
                    readouts: Some(&readouts),
                    ..Default::default()
                };
                recycle::sweep(deck, c, &freqs, excitation, config, table, project)?
            } else {
                c.map_ac_frequencies(&freqs, source, workers, &Backend::Auto, project)
                    .map_err(crate::outcome::execution)?
            };
            if points.len() != freqs.len() {
                return Err("incomplete AC frequency sweep".into());
            }
            table.columns(ac_columns(&probes))?;
            let mut fields = Vec::with_capacity(1 + 4 * probes.len());
            let mut pairs = Vec::new();
            for (row, additional, readings) in points {
                for (m, y) in measures.iter_mut().zip(readings) {
                    m.record_ac(row[0], y);
                }
                fields.clear();
                fields.extend(row);
                for z in additional {
                    fields.extend_from_slice(&phasor_row(row[0], z)[1..]);
                }
                if fields.iter().any(|v| !v.is_finite()) {
                    return Err("non-finite analysis result".into());
                }
                table.numeric_row(fields.iter().copied().map(Some));
                if let Some(plot) = &mut table.raw {
                    pairs.clear();
                    pairs.extend([row[0], 0.]);
                    for phasor in fields[1..].as_chunks::<4>().0 {
                        pairs.extend_from_slice(&phasor[..2]);
                    }
                    plot.row(&pairs)?;
                }
            }
            table.measure(&measures)?;
            Ok(())
        }
        "stb" => {
            let probe = stb_probe(deck, flags)?;
            c.validate_stb_probe(probe)?;
            let output_file = raw_output(deck, flags)?;
            let mut samples = Vec::new();
            table.columns(
                std::iter::once("frequency_hz")
                    .chain(STB_COLUMNS)
                    .map(str::to_owned),
            )?;
            let emit = |hz, row: [Option<f64>; 8]| {
                if output_file.is_some() {
                    // Only margin fields are optional. Skip internal refinement points.
                    samples.push([Real(hz), Complex(row[0].unwrap(), row[1].unwrap())]);
                }
                table.numeric_row(std::iter::once(Some(hz)).chain(row));
            };
            let mut trace = StabilityTrace::default();
            if flags.contains_key("--tian") {
                trace.batch(
                    &freqs,
                    |grid| c.stb_sweep_with_workers(grid, probe, workers, &Backend::Auto),
                    emit,
                )
            } else {
                trace.directed_batch(&c, &freqs, probe, workers, emit)
            }
            .map_err(crate::outcome::execution)?;
            if table.stb_warning.is_none() {
                table.stb_warning = trace.probe_warning(probe);
            }
            if let Some(file) = output_file {
                write_stb(file, &samples)?;
            }
            Ok(())
        }
        "noise" => {
            let output_file = raw_output(deck, flags)?;
            let collect_samples = output_file.is_some() || !table.requests.is_empty();
            let card = deck.noise.as_ref();
            let (p, n) = if let Some(probe) = flags.get("--probe") {
                crate::rf::voltage_nodes(probe)?.into()
            } else {
                card.ok_or("missing noise output probe")?.output.clone()
            };
            let source = source
                .or_else(|| card.map(|s| s.input.as_str()))
                .ok_or("missing noise input source")?;
            let origin = deck
                .rf
                .noise_origin
                .as_ref()
                .filter(|_| !flags.contains_key("--probe"));
            let output = noise_nodes(&c, &(p, n), origin)?;
            if flags.contains_key("--sens") {
                let options = NoiseAdjointOptions {
                    source,
                    resistance: noise_reference(deck, flags, source)?,
                    quadrature: NoiseQuadrature::PowerLaw,
                    workers,
                };
                let sweep = c
                    .noise_adjoint(&freqs, output, options, &Backend::Auto)
                    .map_err(noise_error)?;
                if table.json {
                    let reference = if sweep.reference_added {
                        "added"
                    } else {
                        "in_deck"
                    };
                    table.summaries.push((
                        "noise_reference",
                        format!(r#"{{"point":{},"source_noise":"{reference}"}}"#, table.run),
                    ));
                } else {
                    let action = if sweep.reference_added {
                        "added to the noise factor"
                    } else {
                        "found in the deck"
                    };
                    writeln!(table.diagnostics, "Source reference noise {action}.")?;
                }
                let labels = table.rf_parameter_fields(deck, &sweep.parameters)?;
                table.columns(
                    [
                        "frequency_hz",
                        "output_psd",
                        "nf_db",
                        "rank",
                        "parameter",
                        "nominal",
                        "d_output_psd",
                        "d_nf_db",
                    ]
                    .map(String::from),
                )?;
                for point in sweep.points {
                    let base = table.screening_fields(
                        [point.frequency_hz, point.output_psd, point.nf_db].map(Some),
                    );
                    let rows = labels
                        .iter()
                        .zip(point.d_output_psd)
                        .zip(point.d_nf_db)
                        .map(|(((name, scale), psd), nf)| ((name, psd * scale), nf * scale));
                    let ranked = table.contributors(rows, |(_, d_nf)| *d_nf);
                    for (rank, ((label, d_psd), d_nf)) in ranked.enumerate() {
                        table.screening_row(
                            format_args!("{base},{},{label}", rank + 1),
                            [Some(d_psd), Some(d_nf)],
                        );
                    }
                }
                return Ok(());
            }
            if let Some(mode) = flags.get("--group-by") {
                let ranked = c.grouped_noise_sweep(
                    &freqs,
                    output,
                    source,
                    workers,
                    &Backend::Auto,
                    |ids| {
                        let sources: Vec<_> = ids.iter().map(|id| (id.clone(), 0.)).collect();
                        let names = noise_names(deck, &c, typed_noise.as_ref(), &owners, &sources)
                            .map_err(|e| e.to_string())?;
                        let native = OsdiNoiseNames::new(deck);
                        Ok(ids
                            .iter()
                            .map(|id| {
                                if let Some(owner) = names.get(id) {
                                    return owner.group(deck, mode);
                                }
                                let name = native
                                    .split(id)
                                    .map_or_else(|| deck.display_name(id), |(name, _)| name);
                                groups::key(deck, mode, name)
                            })
                            .collect())
                    },
                )?;
                if ranked.len() != freqs.len() {
                    return Err("incomplete grouped noise sweep".into());
                }
                let mut grouped = groups::Spectrum::default();
                let mut samples = Vec::new();
                for row in ranked {
                    let p = row.point;
                    if collect_samples {
                        samples.push([p.frequency_hz, p.output_psd, p.input_psd]);
                    }
                    grouped.add(
                        p.frequency_hz,
                        format!("{},{},{}", p.frequency_hz, p.output_psd, p.input_psd),
                        p.output_psd,
                        row.contributors
                            .into_iter()
                            .map(|(id, v)| (id.to_string(), v)),
                    );
                }
                grouped.write(table, "frequency_hz,output_psd,input_psd")?;
                return write_noise(table, deck, source, output_file, &samples);
            }
            if flags.contains_key("--top-k") {
                let k = usize::try_from(count(flags, "--top-k")?)?;
                // A group can win even if none of its sources is in the top K.
                let group = k != 0
                    && (typed_noise.is_some()
                        || !owners.is_empty()
                        || c.smooth_switch_noise_indices().next().is_some()
                        || c.mos1_noise_indices().next().is_some()
                        || deck.elements().iter().any(|e| {
                            matches!(e.kind, 'q' | 'j' | 'd')
                                || (e.kind == 'r' && e.args.first().is_some_and(|a| a == "table"))
                        }));
                let limit = if group { usize::MAX } else { k };
                let ranked = c
                    .ranked_noise_sweep(&freqs, output, source, limit, workers, &Backend::Auto)
                    .map_err(noise_error)?;
                if ranked.len() != freqs.len() {
                    return Err("incomplete ranked noise sweep".into());
                }
                table.columns(
                    [
                        "frequency_hz",
                        "output_psd",
                        "input_psd",
                        "rank",
                        "source",
                        "source_psd",
                    ]
                    .map(str::to_owned),
                )?;
                let names = if group {
                    let first = ranked.first().ok_or("empty ranked noise sweep")?;
                    noise_names(deck, &c, typed_noise.as_ref(), &owners, &first.contributors)?
                } else if k != 0 {
                    channel_names(deck, &c)
                } else {
                    BTreeMap::new()
                };
                let native = OsdiNoiseNames::new(deck);
                let mut samples = Vec::new();
                for mut point in ranked {
                    if group {
                        rank_noise(&names, &mut point.contributors, k);
                    }
                    let p = point.point;
                    if collect_samples {
                        samples.push([p.frequency_hz, p.output_psd, p.input_psd]);
                    }
                    let totals = format!("{},{},{}", p.frequency_hz, p.output_psd, p.input_psd);
                    if point.contributors.is_empty() {
                        table.row(&format!(
                            "{totals},{}",
                            if table.json { "null,null,null" } else { ",," }
                        ));
                    }
                    for (i, (id, power)) in point.contributors.iter().enumerate() {
                        if !power.is_finite() {
                            return Err("non-finite ranked noise contribution".into());
                        }
                        let wire = groups::wire_label(deck, id);
                        let label = names
                            .get(id)
                            .map(|c| c.name.as_str())
                            .or(wire.as_deref())
                            .unwrap_or_else(|| deck.display_name(id));
                        let name = hb::quoted(&native.label(label), table.json);
                        table.row(&format!("{totals},{},{name},{power}", i + 1));
                    }
                }
                return write_noise(table, deck, source, output_file, &samples);
            }
            let points = if flags.contains_key("--modal-cert") {
                let sweep = c
                    .modal_noise_sweep(&freqs, output, source, workers, &Backend::Auto)
                    .map_err(noise_error)?;
                let primal = sweep.worst_primal_residual;
                let adjoint = sweep.worst_adjoint_residual;
                if !primal.is_finite() || !adjoint.is_finite() {
                    return Err(crate::outcome::execution("non-finite modal residual"));
                }
                if table.json {
                    // A bypass has no failed trials and no certified points.
                    let certified = if sweep.interior_rows == 0 {
                        0
                    } else {
                        sweep.points.len().saturating_sub(sweep.fallback_count)
                    };
                    table.summaries.push((
                        "modal_cert",
                        format!(
                            r#"{{"point":{},"interior_rows":{},"modes":{},"certified_points":{certified},"fallback_count":{},"worst_primal_residual":{primal},"worst_adjoint_residual":{adjoint}}}"#,
                            table.run, sweep.interior_rows, sweep.modes, sweep.fallback_count,
                        ),
                    ));
                }
                sweep.points
            } else {
                c.noise_sweep_with_workers(&freqs, output, source, workers, &Backend::Auto)
                    .map_err(noise_error)?
            };
            let rows = points
                .into_iter()
                .map(|s| [s.frequency_hz, s.output_psd, s.input_psd])
                .collect::<Vec<_>>();
            if rows.len() != freqs.len() {
                return Err("incomplete noise frequency sweep".into());
            }
            table.numeric(
                ["frequency_hz", "output_psd", "input_psd"].map(String::from),
                &rows,
            )?;
            write_noise(table, deck, source, output_file, &rows)
        }
        _ => unreachable!(),
    }
}

pub(super) fn xf(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let card = deck.rf.xf.as_ref();
    let [p, n] = if let Some(probe) = flags.get("--probe") {
        crate::rf::voltage_nodes(probe)?
    } else {
        card.ok_or("xf requires an output probe or .xf card")?
            .0
            .clone()
    };
    let freqs = prepare_sweep(deck, "xf", flags)?;
    let c = circuit(deck)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let output = zams_solve::SensOutput::Voltage(p, n).resolve(&c)?;
    let xf = c
        .xf_sweep_with_workers(&freqs, output, workers, &Backend::Auto)
        .map_err(crate::outcome::execution)?;
    if let Some([a, b]) = acmatch::ratio(deck, flags)? {
        let key = if flags.contains_key("--cmrr") {
            "cmrr"
        } else {
            "psrr"
        };
        let paths = acmatch::weighted_paths(&xf, [&a, &b])?;
        let (mut dc, mut worst, mut unity, mut previous) = (None, None, None, None::<(f64, f64)>);
        for point in &xf.points {
            let hz = point.frequency_hz;
            let [num, den] = acmatch::gains(&paths, &point.gains).map(|z| z.abs());
            let db = 20. * (den.log10() - num.log10());
            if !db.is_finite() {
                previous = None;
                continue;
            }
            if hz == 0. {
                dc = Some(db)
            }
            if worst.is_none_or(|(v, _)| db < v) {
                worst = Some((db, hz))
            }
            if unity.is_none() {
                if db == 0. {
                    unity = Some(hz)
                } else if let Some((f, v)) = previous {
                    if v * db < 0. {
                        let t = v / (v - db);
                        unity = Some(if f > 0. && hz > 0. {
                            f * (hz / f).powf(t)
                        } else {
                            f + t * (hz - f)
                        });
                    }
                }
            }
            previous = Some((hz, db));
        }
        use crate::json_number as n;
        table.summaries.push((
            key,
            format!(
                r#"{{"point":{},"dc_db":{},"worst_db":{},"worst_hz":{},"unity_hz":{}}}"#,
                table.run,
                n(dc),
                n(worst.map(|p| p.0)),
                n(worst.map(|p| p.1)),
                n(unity)
            ),
        ));
    }
    xf_table(deck, xf, table)
}

fn xf_table(deck: &LoadedDeck, xf: zams_solve::XfTable, table: &mut Table) -> Result<()> {
    use zams_solve::XfSource;
    table.columns(
        [
            "frequency_hz",
            "source",
            "units",
            "real",
            "imag",
            "magnitude",
            "phase_deg",
        ]
        .map(str::to_owned),
    )?;
    let mut labels: Vec<_> = xf
        .sources
        .iter()
        .enumerate()
        .map(|(index, source)| {
            let (name, units) = match source {
                XfSource::Voltage(name) => (deck.display_name(name), "V/V"),
                XfSource::Current(name) => (deck.display_name(name), "V/A"),
                XfSource::RfPort(i) => (deck.rf.ports[*i].name.as_str(), "V/V"),
            };
            (index, name, units)
        })
        .collect();
    // Lowered Spectre source names may sort differently from their deck labels.
    let named = xf
        .sources
        .iter()
        .take_while(|s| !matches!(s, XfSource::RfPort(_)))
        .count();
    labels[..named].sort_by_key(|&(_, name, _)| name);
    let labels: Vec<_> = labels
        .into_iter()
        .map(|(i, name, units)| {
            let name = if table.json {
                crate::quoted(name)
            } else {
                format!("\"{}\"", name.replace('"', "\"\""))
            };
            (i, format!("{name},\"{units}\""))
        })
        .collect();
    for point in xf.points {
        for (i, label) in &labels {
            let [hz, re, im, mag, phase] = phasor_row(point.frequency_hz, point.gains[*i]);
            if !mag.is_finite() {
                return Err("non-finite XF magnitude".into());
            }
            table.row(&format!("{hz},{label},{re},{im},{mag},{phase}"));
        }
    }
    Ok(())
}

fn is_linear_mutual(deck: &LoadedDeck, circuit: &Circuit) -> bool {
    use crate::devices::Extra;
    // K stamps mutual flux through DeviceEval, which classifies even
    // linear charge as nonlinear and disables the exact LTI PAC solve.
    // Keep the shooting mesh for Floquet modes and probe validation.
    let traits = circuit.traits();
    !traits.nl_static
        && !traits.osdi
        && !traits.smooth_src
        && deck.typed.is_empty()
        && deck.extra.iter().any(|(e, _)| matches!(e, Extra::Mutual(..)))
        // W contacts are extracted before the native element scan below.
        && !deck.extra.iter().any(|(e, _)| matches!(e, Extra::CurrentSwitch { .. }))
        && deck.elements().iter().all(|e| {
            matches!(e.kind, 'r' | 'c' | 'l' | 'v' | 'i')
                && e.args.first().is_none_or(|s| s != "table")
        })
}

fn stb_simulator(
    circuit: Circuit,
    config: zams_solve::Config,
    flags: &Flags,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<zams_solve::Simulator> {
    let startup = flags
        .get("--startup")
        .map_or(Ok(0.), |s| number("--startup", s))?;
    if !startup.is_finite() || startup < 0. {
        return Err("--startup must be nonnegative and finite".into());
    }
    let mut sim = resistances
        .start(circuit, config, vec![])
        .map_err(crate::outcome::execution)?;
    if startup > 0. {
        resistances
            .advance(&mut sim, startup)
            .map_err(crate::outcome::execution)?;
    }
    Ok(sim)
}

fn periodic_stb(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    frequencies: &[f64],
) -> Result<()> {
    crate::periodic::require_dc_start(deck, "stb --periodic")?;
    let probe = stb_probe(deck, flags)?;
    let period = crate::periodic::forced_period(required(flags, "--period")?)?;
    let config = crate::periodic::forced_config(deck, period, flags)?;
    if config.method != zams_solve::Method::TrBdf2 {
        return Err("stb --periodic requires --method trbdf2".into());
    }
    let circuit = circuit(deck)?;
    let resistances = deck.resistances(&circuit)?;
    let sim = stb_simulator(circuit, config, flags, &resistances)?;
    // For a fixed G+sC pencil use the same adaptive Tian brackets as
    // ordinary STB. Shooting still validates the probe and supplies modes.
    let linear =
        sim.circuit.is_purely_linear_for_lu_reuse() || is_linear_mutual(deck, &sim.circuit);
    let (points, multipliers) = if sim.circuit.has_discrete_switches() {
        let orbit = crate::periodic::shoot_event(&sim, period, flags, &resistances)?;
        let report = orbit
            .pstb_with_workers(frequencies, probe, workers)
            .map_err(crate::periodic::event_error)?;
        writeln!(
            table.diagnostics,
            "event PSTB max mesh change={:e}, deflated power-norm estimate={:?}",
            report.error_estimates.into_iter().fold(0., f64::max),
            orbit.remainder_estimate
        )?;
        (report.points, orbit.refined_multipliers)
    } else {
        let orbit = crate::periodic::shoot(&sim, period, flags, &resistances)?;
        let report =
            orbit.pstb_with_workers(if linear { &[] } else { frequencies }, probe, workers)?;

        if linear {
            let max_hz = frequencies.iter().copied().fold(0., f64::max);
            let mut previous = None;
            for (time, _) in orbit.samples() {
                if previous.is_some_and(|t| max_hz * (time - t) >= 0.5) {
                    return Err("PAC sideband exceeds the orbit mesh Nyquist limit".into());
                }
                previous = Some(time);
            }
        }

        // A fast growing mode can appear to decay on the TR-BDF2 mesh.
        // Require the independent forced PSS check before publishing decay.
        // Keep growing multipliers visible for unstable-loop analysis.
        if report.multipliers.iter().all(|mu| mu.abs() < 1.) {
            orbit.require_stable()?;
        }
        if !report.complete {
            writeln!(
                table.diagnostics,
                "Floquet complete=false, leading eight only, right/left residuals {:?}",
                report.residuals
            )?;
        }
        (report.points, report.multipliers)
    };
    if !linear && points.len() != frequencies.len() {
        return Err("incomplete periodic STB sweep".into());
    }
    table.columns(
        ["record", "frequency_hz", "real", "imag", "magnitude"]
            .into_iter()
            .chain(STB_COLUMNS[3..].iter().copied())
            .map(str::to_owned),
    )?;
    let mut trace = StabilityTrace::default();
    let output_file = raw_output(deck, flags)?;
    let mut samples = Vec::new();
    let mut emit = |hz, fields: [Option<f64>; 8]| {
        if output_file.is_some() {
            samples.push([Real(hz), Complex(fields[0].unwrap(), fields[1].unwrap())]);
        }
        let missing = table.missing();
        table.row_with(|out| {
            write!(out, "\"tian_sideband_0\",{hz},").unwrap();
            write_numbers(out, fields, missing);
        });
    };
    if linear {
        trace.batch(
            frequencies,
            |grid| {
                sim.circuit
                    .stb_sweep_with_workers(grid, probe, workers, &Backend::Auto)
            },
            emit,
        )?;
    } else {
        for point in points {
            emit(
                point.frequency_hz,
                trace.sample(point.frequency_hz, point.return_ratio)?,
            );
        }
    }
    // Each spectrum belongs to the same deck point and orbit as its trace.
    // Include algebraic (zero) modes, even for a sweep without any crossings.
    let missing = table.missing();
    let margin_fields = [missing; 5].join(",");
    let largest = multipliers.first().ok_or("empty Floquet spectrum")?.abs();
    for mu in &multipliers {
        if !mu.abs().is_finite() {
            return Err("non-finite Floquet multiplier".into());
        }
        table.row(&format!(
            "\"floquet_multiplier\",{missing},{},{},{},{margin_fields}",
            mu.re,
            mu.im,
            mu.abs()
        ));
    }
    writeln!(table.diagnostics,
        "warning: scalar Tian sideband-0 phase margin alone cannot establish LPTV stability. Floquet multipliers are discrete on the shooting mesh. Closed-loop Floquet |mu_max|={}",
        largest)?;
    if let Some(file) = output_file {
        write_stb(file, &samples)?;
    }
    Ok(())
}

pub(super) const STB_COLUMNS: [&str; 8] = [
    "real(T)",
    "imag(T)",
    "magnitude",
    "phase_deg",
    "unity_gain_hz",
    "phase_margin_deg",
    "phase_crossing_hz",
    "gain_margin_db",
];

#[derive(Default)]
pub(super) struct StabilityTrace {
    // Single probes can resolve arbitrarily small nonzero gains.
    phase_floor: f64,
    // Frequency, linear magnitude and unwrapped phase on the refined grid.
    previous: Option<(f64, f64, f64)>,
    // Lowest signed margins and their crossings since the last requested row.
    pending: [Option<f64>; 4],
    phase: Option<f64>,
    // Include hidden samples when locating each passband entry.
    last_magnitude: f64,
    phase_origin: Option<f64>,
    reentered: bool,
    subunity_dc: bool,
    last_point: Option<PhasePoint<1, ()>>,
    negative_start: Option<(f64, Complex64)>,
}

// Subtracting the injection responses of a reciprocal bridge can leave
// a gain of this order with an arbitrary phase.
pub(super) const BRIDGE_ROUNDOFF: f64 = 8. * f64::EPSILON;

fn needs_refinement(
    left: Complex64,
    quarter: Complex64,
    mid: Complex64,
    three_quarters: Complex64,
    right: Complex64,
    nearby: Complex64,
    fraction: f64,
) -> bool {
    let [x, y, z] = [left, mid, right].map(|gain| gain.abs());
    let [a, b, c] = [left, mid, right].map(|gain| gain.im.atan2(gain.re));
    let wrapped = |d: f64| d - TAU * (d / TAU).round();
    let (first, second) = (wrapped(b - a), wrapped(c - b));
    // Phase resets at zero. In reciprocal networks the difference of
    // the two injection responses can also be just roundoff.
    const NOISE: f64 = BRIDGE_ROUNDOFF;
    const MAX_PHASE: f64 = 15_f64.to_radians();
    const SLOPE_TOLERANCE: f64 = 0.1_f64.to_radians();
    let steep = |p: f64, q: f64, step: f64| {
        p > 0. && q > 0. && p.max(q) > NOISE && (p > 2. * q || q > 2. * p || step.abs() > MAX_PHASE)
    };
    if steep(x, y, first) || steep(y, z, second) {
        return true;
    }
    let min_gain = x.min(y).min(z);
    if min_gain <= NOISE {
        return false;
    }
    // Cancellation in the injection ratio can affect either the numerator
    // (small gain) or the denominator (large gain near a pole at DC).
    let resolution = f64::EPSILON
        .sqrt()
        .max(NOISE / min_gain)
        .max(NOISE * x.max(y).max(z));
    // Neighboring resonances can cancel the curvature at the midpoint:
    // both half-steps and even the local derivative then look linear.
    // Check each half's secant at its own midpoint.
    for (probe, start, step) in [(quarter, a, first), (three_quarters, b, second)] {
        if probe.abs() > NOISE
            && (wrapped(probe.im.atan2(probe.re) - start) - step / 2.).abs()
                > SLOPE_TOLERANCE.max(resolution)
        {
            return true;
        }
    }
    // A narrow turn on a sloping background can alias both half-intervals
    // in the same direction. Compare the secant with a local derivative at
    // the midpoint, using arg(H(f+df)/H(f)) over a much shorter baseline.
    // Compare in units of the small phase increment to avoid amplifying noise.
    if fraction > 0. && nearby.abs() > NOISE {
        let local = wrapped(nearby.im.atan2(nearby.re) - b);
        let predicted = (first + second) * fraction;
        // On this short baseline an absolute error in the injection
        // difference becomes a phase error inversely proportional to |T|.
        // Bound the allowance by the quarter-point angular tolerance.
        let local_noise = (f64::EPSILON.sqrt() / min_gain).min(SLOPE_TOLERANCE);
        if (local - predicted).abs() > resolution.max(local_noise).max(SLOPE_TOLERANCE * fraction) {
            return true;
        }
    }
    // A narrow all-pass turn can look like a small step in the opposite
    // direction. Adjacent resonances can also make the midpoint derivative
    // match the full secant. Check the two half-intervals independently
    // with the same angular tolerance, even if their slopes differ by <2x.
    let change = (first - second).abs();
    let curved = change > 0.5 * first.abs().max(second.abs()) || change > SLOPE_TOLERANCE;
    // A smooth background slope can mask both the ratio and the midpoint
    // deviation. Fit a quadratic to the three phases on [0, 1]. Its endpoint
    // slopes are (first + second) +/- 2*(second - first). Limit the phase
    // advance at the steepest slope over the whole interval so the quarter
    // points can expose a narrow turn hidden in either half.
    let peak_slope = (first + second).abs() + 2. * change;
    peak_slope > MAX_PHASE.max(resolution) || (curved && change > resolution)
}

// Refine once for all modes. Extra data (mode conversion) travels with the gain.
#[derive(Clone, Copy)]
struct PhasePoint<const N: usize, T> {
    frequency_hz: f64,
    gains: [Complex64; N],
    extra: T,
}

fn phase_batch<const N: usize, T: Copy>(
    hz: &[f64],
    last_point: Option<PhasePoint<N, T>>,
    mut solve: impl FnMut(&[f64]) -> Result<Vec<PhasePoint<N, T>>>,
    mut visit: impl FnMut(PhasePoint<N, T>, bool) -> Result<()>,
) -> Result<()> {
    // Seed adaptive midpoint probing across sparse intervals and the
    // approach from DC, including resonances below the requested band.
    const PER_DECADE: usize = 16;
    let mut grid = Vec::new();
    let implicit_dc = last_point.is_none() && hz.first().is_some_and(|&f| f > 0.);
    if implicit_dc {
        grid.push(0.);
    }
    let mut lo = last_point.map_or(0., |p| p.frequency_hz);
    for &hi in hz {
        if lo == 0. && hi > 0. {
            grid.extend(
                (1..=12 * PER_DECADE)
                    .rev()
                    .map(|i| hi * 10_f64.powf(-(i as f64) / PER_DECADE as f64))
                    .filter(|&f| f > 0. && f < hi),
            );
        } else if lo > 0. {
            // Space the extra points evenly. Anchoring a fixed ratio
            // at one end can leave a one-ULP sliver at the other.
            let span = hi.log10() - lo.log10();
            let n = (span * PER_DECADE as f64).ceil() as usize;
            for i in 1..n {
                grid.push(10_f64.powf(lo.log10() + span * (i as f64 / n as f64)));
            }
        }
        grid.push(hi);
        lo = hi;
    }
    let mut points = match solve(&grid) {
        // A loop with a pole at the origin can have no finite DC gain.
        Err(_) if implicit_dc => solve(&grid[1..])?,
        result => result?,
    };
    // In a chunked sweep the first interval starts in the previous batch.
    let mut intervals = Vec::with_capacity(points.len());
    if let (Some(left), Some(&right)) = (last_point, points.first()) {
        intervals.push((left, right));
    }
    intervals.extend(points.windows(2).map(|w| (w[0], w[1])));
    // Keep all hidden points together so the reciprocal-bridge
    // roundoff fallback discards the logarithmic samples too.
    let mut requested = hz.iter().copied().peekable();
    let mut history = Vec::new();
    points.retain(|point| {
        if requested.next_if_eq(&point.frequency_hz).is_some() {
            true
        } else {
            history.push(*point);
            false
        }
    });
    if requested.next().is_some() {
        return Err("incomplete STB frequency sweep".into());
    }
    // Probe every midpoint: even similar endpoint gains can hide
    // a full turn. Batch the recursive bisections by depth so each
    // level shares one linearization across all active intervals.
    const MAX_DEPTH: usize = 24;
    // Always allow the initial midpoint on every sweep interval.
    let mut budget = intervals.len() + 8192;
    let negligible = |p: &PhasePoint<N, T>| p.gains.iter().all(|g| g.abs() <= f64::EPSILON.sqrt());
    let mut bridge_noise = last_point
        .iter()
        .chain(&points)
        .chain(&history)
        .all(negligible);
    for depth in 0..=MAX_DEPTH {
        if intervals.is_empty() {
            break;
        }
        // Subtracting the two injections in a reciprocal bridge can
        // amplify roundoff. If refinement fails and even the largest
        // sampled gain is negligible, don't unwrap turns from that noise.
        if (depth == MAX_DEPTH || intervals.len() > budget) && bridge_noise {
            history.clear();
            break;
        }
        let mut probes = Vec::with_capacity(4 * intervals.len());
        for (left, right) in &intervals {
            let (lo, hi) = (left.frequency_hz, right.frequency_hz);
            let mid = lo + (hi - lo) / 2.;
            if depth == MAX_DEPTH || budget == 0 || !(lo < mid && mid < hi) {
                return Err(format!(
                    "unresolved STB phase between {lo} and {hi} Hz: refinement limit"
                )
                .into());
            }
            budget -= 1;
            // Keep the local step below the linewidth even at Q=10,000
            // on the initial logarithmic grid. It may round to zero at depth.
            let quarter = (hi - lo) / 4.;
            probes.extend([lo + quarter, mid, mid + (hi - lo) / 8192., hi - quarter]);
        }
        let mut next = Vec::new();
        let samples = solve(&probes)?;
        bridge_noise &= samples.iter().all(negligible);
        if samples.len() != probes.len() {
            return Err("incomplete STB refinement sweep".into());
        }
        let (groups, _) = samples.as_chunks::<4>();
        // A transmission zero has no phase, and a delayed stopband can
        // wind indefinitely. Keep resolving those turns while both children
        // fit. At the limit reserve the remaining work for intervals where
        // at least one probe comes within 40 dB of unity or exceeds it.
        let limited = depth + 1 == MAX_DEPTH || budget < 2 * intervals.len();
        let stopband = if limited { 0.01 } else { 1e-6 };
        for ((left, right), &[quarter, mid, nearby, three_quarters]) in
            intervals.into_iter().zip(groups)
        {
            let fraction =
                (nearby.frequency_hz - mid.frequency_hz) / (right.frequency_hz - left.frequency_hz);
            history.push(mid);
            // A steep flank can be adjacent to a nearly symmetric
            // interval spanning the peak. Probe both children again.
            if (0..N).any(|i| {
                // A half turn through the origin cannot be resolved by
                // subdivision. Stop only when every probe of this mode
                // is far inside unity. Preserve the separate fallback
                // for reciprocal bridges with no resolved signal at all.
                if !bridge_noise
                    && [left, quarter, mid, nearby, three_quarters, right]
                        .iter()
                        .all(|p| p.gains[i].abs() < stopband)
                {
                    return false;
                }
                needs_refinement(
                    left.gains[i],
                    quarter.gains[i],
                    mid.gains[i],
                    three_quarters.gains[i],
                    right.gains[i],
                    nearby.gains[i],
                    fraction,
                )
            }) {
                if left.gains.iter().any(|gain| gain.abs() > 0.) {
                    next.push((left, mid));
                }
                if right.gains.iter().any(|gain| gain.abs() > 0.) {
                    next.push((mid, right));
                }
            } else {
                // At a leaf these probes won't reappear as child midpoints.
                // Either can expose a crossing missed by both endpoints.
                history.extend([quarter, three_quarters]);
            }
        }
        intervals = next;
    }
    history.sort_by(|a, b| a.frequency_hz.total_cmp(&b.frequency_hz));
    let mut history = history.into_iter().peekable();
    for point in points {
        while let Some(mid) = history.next_if(|p| p.frequency_hz < point.frequency_hz) {
            visit(mid, false)?;
        }
        visit(point, true)?;
    }
    Ok(())
}

impl StabilityTrace {
    pub(super) fn probe_warning(&self, probe: &str) -> Option<String> {
        let (hz, _) = self.negative_start?;
        Some(format!("warning: negative real loop gain at {hz} Hz. Check for reversed probe {probe} (positive terminal on return, negative on drive) before interpreting margins."))
    }

    pub(super) fn likely_reversed(&self) -> bool {
        // A healthy loop can already lag by more than 90° at the sweep
        // start. Withhold only for phase lead or a negative real gain
        // whose imaginary part is zero to within angular roundoff.
        self.negative_start
            .is_some_and(|(_, gain)| gain.im >= -BRIDGE_ROUNDOFF * gain.re.abs())
    }

    /// Keep each minimum signed margin paired with its own crossing.
    /// On ties retain the earlier crossing in the sweep.
    pub(super) fn keep_lowest(best: &mut [Option<f64>; 4], row: [Option<f64>; 8]) {
        let [.., unity, pm, crossing, gm] = row;
        if pm.is_some_and(|m| best[1].is_none_or(|old| m < old)) {
            [best[0], best[1]] = [unity, pm];
        }
        if gm.is_some_and(|m| best[3].is_none_or(|old| m < old)) {
            [best[2], best[3]] = [crossing, gm];
        }
    }

    pub(super) fn lowest_margins(
        hz: &[f64],
        sweep: impl FnMut(&[f64]) -> zams_solve::Result<Vec<zams_solve::StabilityPoint>>,
    ) -> Result<[Option<f64>; 4]> {
        let mut best = [None; 4];
        Self::default().batch(hz, sweep, |_, row| Self::keep_lowest(&mut best, row))?;
        Ok(best)
    }

    pub(super) fn directed_batch(
        &mut self,
        circuit: &Circuit,
        hz: &[f64],
        probe: &str,
        workers: usize,
        emit: impl FnMut(f64, [Option<f64>; 8]),
    ) -> Result<()> {
        self.batch(
            hz,
            |grid| circuit.directed_stb_sweep_with_workers(grid, probe, workers, &Backend::Auto),
            emit,
        )
    }

    pub(super) fn batch(
        &mut self,
        hz: &[f64],
        mut sweep: impl FnMut(&[f64]) -> zams_solve::Result<Vec<zams_solve::StabilityPoint>>,
        mut emit: impl FnMut(f64, [Option<f64>; 8]),
    ) -> Result<()> {
        let solve = |grid: &[f64]| {
            Ok(sweep(grid)?
                .into_iter()
                .map(|p| PhasePoint {
                    frequency_hz: p.frequency_hz,
                    gains: [p.return_ratio],
                    extra: (),
                })
                .collect())
        };
        phase_batch(hz, self.last_point, solve, |point, requested| {
            let gain = point.gains[0];
            if let Some(row) = self.refined_sample(point.frequency_hz, gain, requested)? {
                // Check the first requested point only, across all frequency batches.
                if self.last_point.is_none() && gain.re < 0. {
                    self.negative_start = Some((point.frequency_hz, gain));
                }
                emit(point.frequency_hz, row);
                self.last_point = Some(point);
            }
            Ok(())
        })
    }

    fn track_phase(&mut self, hz: f64, gain: Complex64) -> f64 {
        if hz == 0. {
            self.subunity_dc = gain.re > BRIDGE_ROUNDOFF && gain.abs() < 1.;
        }
        self.unwrap_phase(gain)
    }

    // A resonant loop can enter the passband while still lagging
    // between 0 and -90 degrees on its original positive DC branch.
    // Its distance to -180 is positive. Preserve the outward orientation
    // for AC-coupled entries and crossings near the negative real axis.
    fn rising_lag(&self, margin: f64) -> bool {
        self.subunity_dc && self.phase_origin.unwrap_or(0.) == 0. && margin > 90.
    }

    fn refined_sample(
        &mut self,
        hz: f64,
        gain: Complex64,
        requested: bool,
    ) -> Result<Option<[Option<f64>; 8]>> {
        // Warm-up below the requested band only establishes the phase branch.
        if !requested && self.previous.is_none() {
            // A nominally open AC-coupled bridge can leave a tiny negative
            // residue at DC. Do not anchor the entire sweep one turn below
            // its first resolved sample. Explicit DC requests still count.
            if hz > 0. || gain.abs() > BRIDGE_ROUNDOFF {
                self.track_phase(hz, gain);
            }
            return Ok(None);
        }
        let mut row = self.sample(hz, gain)?;
        Self::keep_lowest(&mut self.pending, row);
        if !requested {
            return Ok(None);
        }
        row[4..].copy_from_slice(&std::mem::take(&mut self.pending));
        Ok(Some(row))
    }

    fn unwrap_phase(&mut self, gain: Complex64) -> f64 {
        let mut phase = gain.im.atan2(gain.re).to_degrees();
        let mut mag = gain.abs();
        if mag <= self.phase_floor {
            self.phase = None;
            self.phase_origin = None;
            self.subunity_dc = false;
            self.last_magnitude = 0.;
            return 0.;
        }
        if let Some(last) = self.phase {
            phase -= 360. * ((phase - last + 180.) / 360.).floor();
        } else if phase == 180. {
            phase = -180.;
        }
        // Below unity the trace can wind around zero without encircling -1.
        // Anchor each passband at entry, retaining all turns within it and
        // leaving the continuous phase trace intact for gain margins.
        // A unit phasor can round just below unity. Do not start a new
        // passband for that dip. The reported magnitude remains untouched.
        if (mag - 1.).abs() <= 2. * f64::EPSILON {
            mag = 1.;
        }
        if self.last_magnitude < 1. && mag >= 1. {
            let entry = match self.phase {
                Some(last) if self.last_magnitude > 0. => {
                    let left = self.last_magnitude.ln();
                    let u = -left / (mag.ln() - left);
                    last + u * (phase - last)
                }
                _ => phase,
            };
            self.reentered = self.phase_origin.is_some();
            self.phase_origin = Some(360. * ((entry + 180.) / 360.).floor());
        }
        self.last_magnitude = mag;
        self.phase = Some(phase);
        phase
    }

    // Return the margin and whether it decreases with increasing phase.
    fn margin(&self, raw: f64, origin: Option<f64>, rising: bool) -> (f64, bool) {
        // A refined entry can land just below unity, before unwrap_phase
        // has recorded its turn. Use the crossing itself in that case.
        let pending = rising && self.last_magnitude < 1.;
        let turn = origin
            .filter(|_| !pending)
            .unwrap_or_else(|| 360. * (raw / 360.).floor());
        let margin = raw - turn;
        let reentered = if pending {
            origin.is_some()
        } else {
            self.reentered
        };
        if reentered {
            // After a gap, either side of the positive real axis can be
            // the start of the next arc. Measure from the nearer critical
            // ray on its entry turn. Successive turns still count on exit.
            return if margin > 180. {
                (360. - margin, true)
            } else {
                (margin, false)
            };
        }
        // Use the same orientation for sampled margins and refined derivatives.
        let margin = if margin > 180. { margin - 360. } else { margin };
        let reversed = rising && !self.rising_lag(margin);
        (if reversed { -margin } else { margin }, reversed)
    }

    pub(super) fn margin_at_unity(&self, rising: bool) -> Result<(f64, bool)> {
        let phase = self.phase.ok_or("undefined phase at unity gain")?;
        Ok(self.margin(180. + phase, self.phase_origin, rising))
    }

    pub(super) fn sample(&mut self, hz: f64, gain: Complex64) -> Result<[Option<f64>; 8]> {
        let (re, im, mag) = (gain.re, gain.im, gain.abs());
        if !mag.is_finite() {
            return Err(format!("non-finite STB magnitude at {hz} Hz").into());
        }
        let previous_origin = self.phase_origin;
        let phase = self.track_phase(hz, gain);
        let mut margins = [None; 4];
        let (last_hz, last_mag, last_phase) = self.previous.unwrap_or((hz, mag, phase));
        // Attribute each crossing to its right-hand row, counting a
        // crossing exactly on a grid point only on arrival.
        let fraction = |left: f64, right: f64, target: f64| {
            if right == target && (self.previous.is_none() || left != target) {
                Some(1.)
            } else if crate::probe_core::arrival(left, right, target).is_some() {
                Some((target - left) / (right - left))
            } else {
                None
            }
        };
        let frequency = |u: f64| {
            if u == 1. {
                hz
            } else if last_hz == 0. {
                u * hz
            } else {
                (last_hz.ln() + u * (hz.ln() - last_hz.ln())).exp()
            }
        };
        if last_mag > self.phase_floor && mag > self.phase_floor {
            let last_db = 20. * last_mag.log10();
            let db = 20. * mag.log10();
            if let Some(u) = fraction(last_db, db, 0.) {
                margins[0] = Some(frequency(u));
                margins[1] = Some(180. + last_phase + u * (phase - last_phase));
            }
            // Select the odd half-turn nearest the arrival from within
            // the interval. The departure can itself be a crossing.
            let turns = (phase - 180.) / 360.;
            let turn = if phase < last_phase {
                turns.ceil()
            } else {
                turns.floor()
            };
            let target = 180. + 360. * turn;
            if let Some(u) = fraction(last_phase, phase, target) {
                margins[2] = Some(frequency(u));
                margins[3] = Some(-(last_db + u * (db - last_db)));
            }
        } else {
            // At a notch neither dB nor phase is defined. Interpolate the
            // magnitude linearly and use the phase of the nonzero phasor.
            if let Some(u) = fraction(last_mag, mag, 1.) {
                margins[0] = Some(frequency(u));
                margins[1] = Some(
                    180. + if mag <= self.phase_floor {
                        last_phase
                    } else {
                        phase
                    },
                );
            }
            // An exact phase crossing on arrival needs no interpolation.
            if mag > self.phase_floor && phase.abs() % 360. == 180. {
                margins[2] = Some(hz);
                margins[3] = Some(-20. * mag.log10());
            }
        }
        self.previous = Some((hz, mag, phase));
        let [unity, pm, crossing, gm] = margins;
        Ok([
            Some(re),
            Some(im),
            Some(mag),
            Some(phase),
            unity,
            pm.map(|raw| {
                self.margin(raw, self.phase_origin.or(previous_origin), mag > last_mag)
                    .0
            }),
            crossing,
            gm,
        ])
    }
}

pub(crate) fn ac_columns(probes: &[impl std::fmt::Display]) -> Vec<String> {
    let mut columns = vec!["frequency_hz".to_owned()];
    for probe in probes {
        let suffix = if probes.len() == 1 {
            String::new()
        } else {
            format!("({probe})")
        };
        columns.extend([
            format!("real({probe})"),
            format!("imag({probe})"),
            format!("magnitude{suffix}"),
            format!("phase_deg{suffix}"),
        ]);
    }
    columns
}

pub(crate) fn phasor_row(hz: f64, z: Complex64) -> [f64; 5] {
    [hz, z.re, z.im, z.abs(), z.im.atan2(z.re).to_degrees()]
}

#[test]
fn pstb_current_switch_disables_linear_mutual_shortcut() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("mutual.sp");
    let flags = Flags::from([
        ("--periodic".into(), String::new()),
        ("--period".into(), "100u".into()),
    ]);
    let gain = |switch: &str| -> Result<Complex64> {
        std::fs::write(
            &path,
            format!(
                "coupled feedback
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
G1 p 0 x 0 8m
R1 n x 1k
L1 x 0 1
L2 y 0 1
R2 y 0 1k
K1 L1 L2 0.5
Vsense ctrl 0 0
Iclk 0 ctrl pulse(0 1m 1u 1u 1u 48u 100u)
{switch}
.tran 1u 100u
.stb Vprobe dec 3 10 10k
.end"
            ),
        )?;
        let deck = crate::deck::load_deck(&path, &Flags::new())?;
        assert_eq!(is_linear_mutual(&deck, &deck.circuit()?), switch.is_empty());
        let deck = crate::deck::load_deck(&path, &flags)?;
        let mut table = Table::default();
        periodic_stb(&deck, &flags, &mut table, 1, &[1000.])?;
        let row = table
            .rows
            .lines()
            .next()
            .unwrap()
            .split(',')
            .collect::<Vec<_>>();
        assert_eq!(row[0], "\"tian_sideband_0\"");
        Ok(Complex64::new(row[2].parse()?, row[3].parse()?))
    };
    let unswitched = gain("")?;
    let reference = gain("B1 n 0 I={v(n)*(i(vsense)>0.5m ? 0.1 : 1u)}")?;
    assert!((unswitched - reference).abs() > 0.01);
    for form in ["conductance", "branch"] {
        let switched = gain(&format!(
            ".options switch={form}\nW1 n 0 Vsense contact\n.model contact csw(it=0.5m ron=10 roff=1meg)"
        ))?;
        assert!(
            (switched - reference).abs() < 1e-9,
            "{form}: {switched:?} vs {reference:?}"
        );
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn mirrored_high_q_turns_are_unwrapped_on_both_halves_of_an_interval() -> Result<()> {
    for center in [1025., 1075.] {
        // A delay masks the tiny wrapped phase steps of this narrow all-pass.
        let phase = |hz: f64| {
            let r = hz / center;
            -0.0005 * hz - 2. * (r / 250_000.).atan2(1. - r * r)
        };
        let point = |frequency_hz| {
            let (im, re) = phase(frequency_hz).sin_cos();
            PhasePoint {
                frequency_hz,
                gains: [Complex64::new(re, im)],
                extra: (),
            }
        };
        let mut trace = StabilityTrace::default();
        let left = point(1000.);
        trace.unwrap_phase(left.gains[0]);
        phase_batch(
            &[1100.],
            Some(left),
            |grid| Ok(grid.iter().copied().map(point).collect()),
            |p, _| {
                trace.unwrap_phase(p.gains[0]);
                Ok(())
            },
        )?;
        assert!(
            (trace.phase.unwrap() - phase(1100.).to_degrees()).abs() < 1e-9,
            "{center}"
        );
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn consecutive_full_turns_report_each_exact_phase_crossing() -> Result<()> {
    let mut trace = StabilityTrace::default();
    for i in 0..4 {
        if i > 0 {
            // Adaptive probes unwrap the phase between requested rows.
            for (re, im) in [(0., 1.), (1., 0.), (0., -1.)] {
                trace.unwrap_phase(Complex64::new(re, im));
            }
        }
        let hz = 1. + 2. * i as f64;
        let row = trace.sample(hz, Complex64::new(-hz, 0.))?;
        assert_eq!(row[3], Some(-180. * hz));
        assert_eq!(row[6], Some(hz));
        assert_eq!(row[7], Some(-20. * hz.log10()));
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn unity_crossings_on_both_sides_of_an_exact_notch() -> Result<()> {
    let mut trace = StabilityTrace::default();
    trace.sample(1., Complex64::new(0., -2.))?;
    let falling = trace.sample(4., Complex64::default())?;
    let rising = trace.sample(16., Complex64::new(0., 2.))?;
    for (row, hz, pm) in [(falling, 2., 90.), (rising, 8., 90.)] {
        assert!((row[4].unwrap() - hz).abs() < 1e-14);
        assert_eq!(row[5..], [Some(pm), None, None]);
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn exact_crossings_after_zero_gain_count_only_on_arrival() -> Result<()> {
    let mut trace = StabilityTrace::default();
    trace.sample(0., Complex64::default())?;
    let gain = Complex64::new(-1., 0.);
    let row = trace.sample(1., gain)?;
    assert_eq!(row[4..], [Some(1.), Some(0.), Some(1.), Some(0.)]);
    assert_eq!(trace.sample(2., gain)?[4..], [None; 4]);
    Ok(())
}

#[cfg(test)]
#[test]
fn phase_history_does_not_create_out_of_band_crossings() -> Result<()> {
    let mut trace = StabilityTrace::default();
    for angle in [0.0_f64, -90., -170., -210.] {
        let (im, re) = angle.to_radians().sin_cos();
        trace.unwrap_phase(Complex64::new(re, im));
    }
    let row = trace.sample(100., Complex64::new(0., 1.))?;
    assert_eq!(row[3..], [Some(-270.), Some(100.), Some(-90.), None, None]);
    trace.sample(101., Complex64::default())?;
    assert_eq!(trace.sample(102., Complex64::new(1., 1.))?[3], Some(45.));
    Ok(())
}

#[test]
fn raw_sweep_handlers_keep_requested_points_in_solver_order() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let input = dir.0.join("circuit.sp");
    let cases = [
        (
            "noise",
            "Noise Spectral Density Curves",
            "RC
Vin in 0 1
R1 in out 1k
C1 out 0 1u
.noise V(out) Vin lin 4 100 400
.end",
        ),
        (
            "stb",
            "Stability Analysis",
            "Buffered feedback
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a b 1k
C1 b 0 1u
Gforward p 0 b 0 8m
Vprobe p n 0
.stb Vprobe lin 4 100 400
.end",
        ),
        (
            "sp",
            "SP Analysis",
            "Nonreciprocal RLC two port
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=50
R1 a x 10
L1 x b 1u
C1 b 0 1n
G1 b 0 a 0 1m
.sp lin 4 1meg 4meg 0
.end",
        ),
    ];
    for (command, name, body) in cases {
        std::fs::write(&input, body)?;
        let export = |workers, flag: &str| -> Result<_> {
            let path = dir.0.join(format!("{command}-{workers}.raw"));
            let flags = Flags::from([(flag.into(), path.display().to_string())]);
            let deck = crate::deck::load_deck(&input, &flags)?;
            let mut table = Table::default();
            super::run_point(command, deck, &flags, &mut table, workers)?;
            Ok((std::fs::read(path)?, table.rows))
        };
        let (bytes, csv) = export(1, "--raw-out")?;
        let (parallel, parallel_csv) = export(4, "-o")?;
        assert_eq!(bytes, parallel);
        assert_eq!(csv, parallel_csv);
        let marker = b"Binary:\n";
        let end = bytes
            .windows(marker.len())
            .position(|v| v == marker)
            .unwrap()
            + marker.len();
        let header = std::str::from_utf8(&bytes[..end])?;
        assert!(header.contains(&format!("Plotname: {name}\n")));
        assert!(header.lines().any(|l| l.trim_end() == "No. Points: 4"));
        let (words, tail) = bytes[end..].as_chunks::<8>();
        assert!(tail.is_empty());
        let mut words = words.iter().copied().map(f64::from_le_bytes);
        assert_eq!(csv.lines().count(), 4);
        for line in csv.lines() {
            let fields = line
                .split(',')
                .take(if command == "sp" { 9 } else { 3 })
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let expected = match command {
                "noise" => vec![fields[0], fields[1].sqrt(), fields[2].sqrt()],
                "stb" => vec![
                    fields[0],
                    0.,
                    fields[1],
                    fields[2],
                    fields[1].hypot(fields[2]),
                    0.,
                    fields[2].atan2(fields[1]).to_degrees(),
                    0.,
                ],
                "sp" => vec![
                    fields[0], 0., fields[1], fields[2], fields[5], fields[6], fields[3],
                    fields[4], fields[7], fields[8],
                ],
                _ => unreachable!(),
            };
            for value in expected {
                assert_eq!(words.next().unwrap().to_bits(), value.to_bits());
            }
        }
        assert!(words.next().is_none());
    }
    Ok(())
}
