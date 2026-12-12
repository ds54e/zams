mod diff_stb;
use super::*;
use zams_solve::{AcSweep, Complex64, Node, GROUND};

pub(super) fn sweep_override(flags: &Flags) -> bool {
    ["--start", "--stop", "--points", "--scale"]
        .iter()
        .any(|k| flags.contains_key(*k))
}

pub(super) fn prepare_sweep(deck: &LoadedDeck, command: &str, flags: &Flags) -> Result<Vec<f64>> {
    let (card, grid) = match command {
        "ac" => (deck.ac, "ac"),
        "xf" => deck
            .rf
            .xf
            .as_ref()
            .map_or((deck.ac, "ac"), |xf| (Some(xf.1), "xf")),
        "sp" => (deck.rf.sweep, "sp"),
        "hbxf" | "hbnoise" | "qpac" | "qpxf" => deck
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
    let frequencies = frequency_grid(
        flags,
        card,
        deck.grids.get(grid),
        matches!(command, "xf" | "hbnoise"),
    )?;
    if frequencies.is_empty() {
        return Err("empty frequency grid".into());
    }
    Ok(frequencies)
}

fn frequency_grid(
    flags: &Flags,
    card: Option<AcSweep>,
    spectre: Option<&crate::spectre::FrequencyGrid<f64>>,
    allow_dc: bool,
) -> Result<Vec<f64>> {
    if !sweep_override(flags) {
        let card = card.ok_or("missing frequency sweep card or --start")?;
        if spectre.is_none() {
            return Ok(card.frequencies()?);
        }
        let mut points = Vec::new();
        super::grid::frequencies(card, spectre, |hz| {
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

    if start < 0.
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
        if frequencies.last().is_some_and(|&prev| hz <= prev) {
            return Err("unrepresentable AC frequency spacing".into());
        }
        frequencies.push(hz);
    }
    Ok(frequencies)
}

pub(super) fn stb_probe<'a>(deck: &'a LoadedDeck, flags: &'a Flags) -> Result<&'a str> {
    flags
        .get("--probe")
        .map(|s| deck.name(s))
        .or_else(|| deck.stb.as_ref().map(|s| s.probe.as_str()))
        .ok_or_else(|| "missing STB probe".into())
}

pub(super) fn run(
    command: &str,
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let freqs = prepare_sweep(deck, command, flags)?;
    if flags.contains_key("--periodic") {
        return periodic_stb(deck, flags, table, workers, &freqs);
    }
    if let Some(pair) = flags.get("--diff-probes") {
        if flags.contains_key("--probe") {
            return Err("select either --probe or --diff-probes".into());
        }
        return diff_stb::run(deck, &freqs, pair, workers, table);
    }
    let (c, typed_noise) = if command == "noise" && flags.contains_key("--top-k") {
        deck.noise_circuit()?
    } else {
        (circuit(deck)?, None)
    };
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    match command {
        "ac" => {
            let probe = Probe::parse(required(flags, "--probe")?)?;
            let node = deck.resolve(&probe, &c)?;
            let mut measures = crate::measure::start(&deck.measures, "ac", &c)?;
            let points = c.map_ac_frequencies(
                &freqs,
                flags.get("--source").map(|s| deck.name(s)),
                workers,
                &Backend::Auto,
                |point| {
                    (
                        phasor_row(point.frequency_hz, ac_value(&point, node)),
                        ac_readings(&point, &measures),
                    )
                },
            )?;
            let mut rows = Vec::with_capacity(points.len());
            for (row, readings) in points {
                for (m, y) in measures.iter_mut().zip(readings) {
                    m.record(row[0], y);
                }
                rows.push(row);
            }
            crate::measure::report(&measures, &mut table.diagnostics)?;
            table.numeric(
                [
                    "frequency_hz".into(),
                    format!("real({probe})"),
                    format!("imag({probe})"),
                    "magnitude".into(),
                    "phase_deg".into(),
                ],
                &rows,
            )
        }
        "stb" => {
            let probe = stb_probe(deck, flags)?;
            let points =
                c.directed_stb_sweep_with_workers(&freqs, probe, workers, &Backend::Auto)?;
            stability_table(&points, table)
        }
        "noise" => {
            let card = deck.noise.as_ref();
            let (p, n) = if let Some(probe) = flags.get("--probe") {
                let text = probe.to_ascii_lowercase();
                let nodes = text
                    .strip_prefix("v(")
                    .and_then(|s| s.strip_suffix(')'))
                    .ok_or("noise requires v(out[,ref])")?;
                let (p, n) = nodes.split_once(',').unwrap_or((nodes, "0"));
                (p.trim().to_owned(), n.trim().to_owned())
            } else {
                card.ok_or("missing noise output probe")?.output.clone()
            };
            let source = flags
                .get("--source")
                .map(|s| deck.name(s))
                .or_else(|| card.map(|s| s.input.as_str()))
                .ok_or("missing noise input source")?;
            let node = |name: &str| {
                c.probe_node(name)
                    .ok_or_else(|| format!("unknown noise output node {name}"))
            };
            let output = (node(&p)?, node(&n)?);
            if flags.contains_key("--top-k") {
                let k = usize::try_from(count(flags, "--top-k")?)?;
                let ranked =
                    c.ranked_noise_sweep(&freqs, output, source, k, workers, &Backend::Auto)?;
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
                for point in ranked {
                    let p = point.point;
                    let totals = format!("{},{},{}", p.frequency_hz, p.output_psd, p.input_psd);
                    if point.contributors.is_empty() {
                        table.row(&format!(
                            "{totals},{}",
                            if table.json { "null,null,null" } else { ",," }
                        ));
                    }
                    for (i, (label, power)) in point.contributors.iter().enumerate() {
                        let label = typed_noise
                            .as_ref()
                            .map_or(label.as_ref(), |typed| typed.label(label));
                        let name = if table.json {
                            crate::quoted(label)
                        } else {
                            format!("\"{}\"", label.replace('"', "\"\""))
                        };
                        table.row(&format!("{totals},{},{name},{power}", i + 1));
                    }
                }
                return Ok(());
            }
            let rows = c
                .noise_sweep_with_workers(&freqs, output, source, workers, &Backend::Auto)?
                .into_iter()
                .map(|s| [s.frequency_hz, s.output_psd, s.input_psd])
                .collect::<Vec<_>>();
            table.numeric(
                ["frequency_hz", "output_psd", "input_psd"].map(String::from),
                &rows,
            )
        }
        _ => unreachable!(),
    }
}

pub(super) fn ac_value(point: &zams_solve::AcPoint, node: Node) -> Complex64 {
    if node == GROUND {
        Complex64::default()
    } else {
        point.x[node.0]
    }
}

pub(super) fn ac_readings(
    point: &zams_solve::AcPoint,
    measures: &[crate::measure::Reading],
) -> Vec<[f64; 2]> {
    measures
        .iter()
        .map(|m| {
            m.values(|n| {
                let z = ac_value(point, n);
                (z.re, z.im)
            })
        })
        .collect()
}

pub(super) fn xf(
    mut deck: LoadedDeck,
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
    let freqs = prepare_sweep(&deck, "xf", flags)?;
    // XF excites every port, even when an SP card selects a subset.
    if !deck.rf.selection.is_empty() {
        deck.rf.selection.clear();
        deck.rf.order_ports()?;
    }
    let c = circuit(&deck)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let output = zams_solve::SensOutput::Voltage(p, n).resolve(&c)?;
    let xf = c.xf_sweep_with_workers(&freqs, output, workers, &Backend::Auto)?;
    xf_table(&deck, xf, table)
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

fn periodic_stb(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    frequencies: &[f64],
) -> Result<()> {
    let probe = stb_probe(deck, flags)?;
    let period = crate::periodic::forced_period(required(flags, "--period")?)?;
    let config = crate::periodic::forced_config(deck, period, flags)?;
    if config.method != zams_solve::Method::TrBdf2 {
        return Err("stb --periodic requires --method trbdf2".into());
    }
    let circuit = circuit(deck)?;
    if circuit.initial().len() > 64 {
        return Err("PSTB supports at most 64 MNA unknowns".into());
    }
    let resistances = deck.resistances(&circuit)?;
    let sim = resistances.start(circuit, config, vec![])?;
    let orbit = crate::periodic::shoot(&sim, period, flags, &resistances)?;
    let report = orbit.pstb_with_workers(frequencies, probe, workers)?;

    table.columns(
        ["record", "frequency_hz", "real", "imag", "magnitude"]
            .into_iter()
            .chain(STB_COLUMNS[3..].iter().copied())
            .map(str::to_owned),
    )?;
    let mut trace = StabilityTrace::default();
    for point in report.points {
        let fields = trace.fields(point.frequency_hz, point.return_ratio, table.json)?;
        table.row(&format!(
            "\"tian_sideband_0\",{},{fields}",
            point.frequency_hz
        ));
    }
    // Each spectrum belongs to the same deck point and orbit as its trace.
    // Include algebraic (zero) modes, even for a sweep without any crossings.
    let missing = table.missing();
    let margin_fields = [missing; 5].join(",");
    for mu in &report.multipliers {
        table.row(&format!(
            "\"floquet_multiplier\",{missing},{},{},{},{margin_fields}",
            mu.re,
            mu.im,
            mu.abs()
        ));
    }
    writeln!(table.diagnostics,
        "warning: scalar Tian sideband-0 phase margin alone cannot establish LPTV stability. Floquet multipliers are discrete on the shooting mesh. Closed-loop Floquet |mu_max|={}",
        report.multipliers[0].abs())?;
    Ok(())
}

fn stability_table(points: &[zams_solve::StabilityPoint], table: &mut Table) -> Result<()> {
    table.columns(
        std::iter::once("frequency_hz")
            .chain(STB_COLUMNS)
            .map(str::to_owned),
    )?;
    let mut trace = StabilityTrace::default();
    for s in points {
        let fields = trace.fields(s.frequency_hz, s.return_ratio, table.json)?;
        table.row(&format!("{},{fields}", s.frequency_hz));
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
    previous: Option<(f64, f64, f64)>,
}

impl StabilityTrace {
    fn fields(&mut self, hz: f64, gain: Complex64, json: bool) -> Result<String> {
        Ok(self
            .sample(hz, gain)?
            .map(|v| match v {
                Some(v) => v.to_string(),
                None if json => "null".into(),
                None => String::new(),
            })
            .join(","))
    }

    pub(super) fn sample(&mut self, hz: f64, gain: Complex64) -> Result<[Option<f64>; 8]> {
        let [_, re, im, mag, mut phase] = phasor_row(hz, gain);
        if !mag.is_finite() {
            return Err(format!("non-finite STB magnitude at {hz} Hz").into());
        }
        let mut margins = [None; 4];
        if mag > 0. {
            let db = 20. * mag.log10();
            if phase == 180. {
                phase = -180.;
            }
            let (last_hz, last_db, last_phase) = self.previous.unwrap_or((hz, db, phase));
            if self.previous.is_some() {
                phase = last_phase + (phase - last_phase + 180.).rem_euclid(360.) - 180.;
            }
            // Interpolate dB and unwrapped phase against log frequency.
            // Attribute each crossing to its right-hand row, counting a
            // crossing exactly on a grid point only on arrival.
            let fraction = |left: f64, right: f64, target: f64| {
                if right == target && (self.previous.is_none() || left != target) {
                    Some(1.)
                } else if left.min(right) < target && target < left.max(right) {
                    Some((target - left) / (right - left))
                } else {
                    None
                }
            };
            let frequency = |u: f64| {
                if u == 1. {
                    hz
                } else {
                    (last_hz.ln() + u * (hz.ln() - last_hz.ln())).exp()
                }
            };
            if let Some(u) = fraction(last_db, db, 0.) {
                margins[0] = Some(frequency(u));
                margins[1] = Some(180. + last_phase + u * (phase - last_phase));
            }
            let target = 180. + 360. * ((phase.max(last_phase) - 180.) / 360.).floor();
            if let Some(u) = fraction(last_phase, phase, target) {
                margins[2] = Some(frequency(u));
                margins[3] = Some(-(last_db + u * (db - last_db)));
            }
            self.previous = Some((hz, db, phase));
        } else {
            self.previous = None;
        }
        let [unity, pm, crossing, gm] = margins;
        Ok([
            Some(re),
            Some(im),
            Some(mag),
            Some(phase),
            unity,
            pm,
            crossing,
            gm,
        ])
    }
}

fn phasor_row(hz: f64, z: Complex64) -> [f64; 5] {
    [hz, z.re, z.im, z.abs(), z.im.atan2(z.re).to_degrees()]
}
