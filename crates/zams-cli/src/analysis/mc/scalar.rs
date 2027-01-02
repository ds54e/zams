//! One scalar per requested probe and measurement, in table-column order.
use super::*;
use crate::measure::Reading;
use std::collections::BTreeSet;
use zams_solve::{AcSweep, AutoHbDiagnostic as Diagnostic, Node, GROUND};

fn oscillator_diagnostic(e: &(dyn std::error::Error + 'static)) -> Option<Diagnostic> {
    e.downcast_ref::<zams_api::AmsError>()
        .and_then(Diagnostic::from_error)
}

// The driving-point admittance of a buffered output can be entirely
// passive. A strong differential mode may also have no single-ended
// susceptance crossing. Seed at the LC junctions, differential first,
// but retain the requested output for swing and overdrive.
fn oscillator_sample(
    deck: &LoadedDeck,
    c: &Circuit,
    flags: &Flags,
    reference: f64,
) -> Result<(f64, f64, f64)> {
    let solve = |options: &Flags| hb::autonomous::solve_mc(deck, c, options, reference);
    let original = match solve(flags) {
        Ok((orbit, probe, df)) => {
            return Ok((
                orbit.frequency_hz,
                hb::autonomous::amplitude(&orbit, probe),
                df,
            ))
        }
        Err(e) if oscillator_diagnostic(&*e) == Some(Diagnostic::NoStart) => e,
        Err(e) => return Err(e),
    };
    let label = flags
        .get("--probe")
        .or(deck.rf.osc_probe.as_ref())
        .ok_or("missing --probe")?;
    let output = hb::parse_signal(deck, label)?.nodes(c)?;
    let inductive: BTreeMap<_, _> = deck
        .elements()
        .iter()
        .filter(|e| e.kind == 'l')
        .flat_map(|e| &e.nodes)
        .filter_map(|name| Some((c.probe_node(name)?, name)))
        .filter(|&(node, _)| node != GROUND)
        .collect();
    // Search actual capacitor spans, then their individual inductive
    // terminals. Do not form arbitrary pairs across unrelated tanks.
    let mut ports = BTreeSet::new();
    for &(p, n, cap) in c.fixed_capacitors() {
        if cap <= 0. || p == n {
            continue;
        }
        for node in [p, n] {
            if inductive.contains_key(&node) {
                ports.insert((true, node, GROUND));
            }
        }
        if inductive.contains_key(&p) && inductive.contains_key(&n) {
            ports.insert((false, p.min(n), p.max(n)));
        }
    }
    let mut search = flags.clone();
    for (_, a, b) in ports {
        if output == (a, b) || output == (b, a) {
            continue;
        }
        let probe = if b == GROUND {
            format!("v({})", inductive[&a])
        } else {
            format!("v({},{})", inductive[&a], inductive[&b])
        };
        search.insert("--probe".into(), probe);
        match solve(&search) {
            Ok((orbit, _, df)) => {
                // The tank can be nearly sinusoidal even when the buffer
                // generates substantial harmonics beyond the reported grid.
                c.check_hb_auto_probe_tail(&orbit, output)?;
                let amplitude = hb::autonomous::amplitude(&orbit, output);
                if !amplitude.is_finite() || amplitude <= 0. {
                    return Err("autonomous MC tank oscillation is unobservable at --probe".into());
                }
                return Ok((orbit.frequency_hz, amplitude, df));
            }
            Err(e) if oscillator_diagnostic(&*e) == Some(Diagnostic::NoStart) => (),
            Err(e) => return Err(e),
        }
    }
    Err(original)
}

// Convert the one-based input once. The exclusive end is the last one-based
// run, so every offset within the validated range fits even at u64::MAX.
pub(super) fn mc_range(flags: &Flags) -> Result<std::ops::Range<u64>> {
    let first = flags
        .get("--firstrun")
        .map_or(Ok(1), |s| crate::integer::<u64>(s))
        .ok()
        .and_then(|n| n.checked_sub(1))
        .ok_or("--firstrun requires a positive unsigned 64-bit integer")?;
    let end = first
        .checked_add(count(flags, "--runs")?)
        .ok_or("--firstrun and --runs exceed the unsigned 64-bit run range")?;
    Ok(first..end)
}

// Borrow the schedule and column bindings in the same order as an uncut
// run. For offsets beyond the trial limit there is no such run: probe a
// chunk's worth of early draws, then jump to the requested range.
pub(crate) fn mc_schema_runs(flags: &Flags) -> Result<impl Iterator<Item = u64>> {
    let runs = mc_range(flags)?;
    let prefix = if crate::limits::trials(1, runs.end).is_ok() {
        runs.end
    } else {
        runs.end - runs.start
    };
    Ok((0..prefix).chain(runs.start.max(prefix)..runs.end))
}

// Most trials are fully specified by their run number. An explicit source
// draw or a study's latent coordinates must also follow every rebuilt point.
pub(in crate::analysis) enum TrialOverride<'a> {
    Source((&'a str, f64)),
    Latent(&'a crate::front::DrawLedger),
}

pub(super) enum RebuiltCurve<'a> {
    Grid(&'a str, std::ops::Range<usize>),
    Parameter(crate::front::ParameterCurve<'a>),
}

pub(in crate::analysis) struct ScalarRequest<'a> {
    analysis: &'a str,
    flags: &'a Flags,
    probes: Vec<Probe>,
    stb_field: usize,
    pub(super) warn_stb: Option<&'a (dyn Fn(u64, String) + Sync)>,
    hb: Option<hbmatch::Grid>,
    oscillator: Option<(f64, f64)>,
    pub(super) dc_row: Option<crate::front::DcRow<'a>>,
    pub(super) rebuilt: Option<(&'a DeckPlan<'a>, RebuiltCurve<'a>)>,
    params: &'a [(String, f64)],
}

impl<'a> ScalarRequest<'a> {
    fn measurement_analysis(analysis: &str) -> &str {
        if analysis == "op" {
            "dc"
        } else {
            analysis
        }
    }

    pub(in crate::analysis) fn probe_count(&self) -> usize {
        self.probes.len()
    }

    pub(super) fn has_measures(&self, deck: &LoadedDeck) -> bool {
        deck.measures
            .iter()
            .any(|m| m.analysis == Self::measurement_analysis(self.analysis))
    }

    pub(in crate::analysis) fn new(
        analysis: &'a str,
        deck: &LoadedDeck,
        flags: &'a Flags,
    ) -> Result<Self> {
        let selected = flags.get("--probe");
        let mut probes = Vec::new();
        let mut stb_field = 5;
        match analysis {
            "tran" if deck.tran.is_none() => return Err("missing .tran".into()),
            "ac" if deck.ac.is_none() => return Err("missing .ac".into()),
            "stb" if deck.stb.is_none() => return Err("missing .stb".into()),
            "dc" if deck.dc2.is_some() => return Err("scalar DC measurements require a single sweep axis; use .step for the outer source".into()),
            _ => {}
        }
        // Reject an oversized nominal grid once, before scheduling trials.
        // Individual draws still check their own grid when evaluated.
        match analysis {
            "dc" => {
                if let Some(axis) = &deck.dc {
                    crate::limits::dc(axis, None)?;
                }
            }
            "ac" if !deck.grids.contains_key("ac") => {
                crate::limits::frequency(deck.ac.ok_or("missing .ac")?)?;
            }
            _ => {}
        }
        let mut hb = None;
        let mut oscillator = None;
        if analysis == "hb" && flags.contains_key("--autonomous") {
            if deck.rf.fund2.is_some()
                || flags.contains_key("--harmonic")
                || flags.contains_key("--sens-harmonics")
            {
                return Err("autonomous MC requires single-tone HB without selected bins".into());
            }
            let (fund, _) = hb::prepare(deck, flags)?;
            let max = flags
                .get("--max-swing")
                .map_or(Ok(f64::INFINITY), |v| crate::expr::scalar(v))?;
            if max <= 0. {
                return Err("--max-swing requires positive volts".into());
            }
            oscillator = Some((fund, max));
        } else if analysis == "hb" {
            required(flags, "--probe")?;
            let grid = hbmatch::Grid::new(deck, flags)?;
            for (i, h) in grid.bins.iter().enumerate() {
                if grid.bins[..i].contains(h) {
                    return Err("MC requires distinct HB harmonics".into());
                }
            }
            hb = Some(grid);
        } else if analysis == "stb" {
            if let Some(name) = selected {
                stb_field = lti::STB_COLUMNS
                    .iter()
                    .position(|s| s.eq_ignore_ascii_case(name))
                    .ok_or("unknown STB scalar (see mc --help)")?;
            }
        } else if let Some(list) = selected {
            probes = Probe::parse_list(list)?;
        } else if !flags.contains_key("--spec")
            && !deck
                .measures
                .iter()
                .any(|m| m.analysis == Self::measurement_analysis(analysis))
        {
            let kind = Self::measurement_analysis(analysis);
            return Err(format!("MC {analysis} requires --probe or .meas {kind}").into());
        }
        Ok(Self {
            analysis,
            flags,
            probes,
            stb_field,
            warn_stb: None,
            hb,
            oscillator,
            dc_row: None,
            rebuilt: None,
            params: &[],
        })
    }

    pub(in crate::analysis) fn labels(&self, deck: &LoadedDeck) -> Vec<String> {
        if self.oscillator.is_some() {
            return ["f0_hz", "f0_ppm", "amplitude_v", "df_unc_hz", "osc_state"]
                .map(String::from)
                .to_vec();
        }
        if let Some(grid) = &self.hb {
            let mut labels = Vec::new();
            for &h in &grid.bins {
                labels.extend(["real", "imag", "mag"].map(|key| format!("h{h}_{key}")));
                if h >= 2 {
                    labels.push(format!("h{h}_hd_dbc"));
                }
            }
            return labels;
        }
        if self.analysis == "stb" {
            return vec![lti::STB_COLUMNS[self.stb_field].into()];
        }
        self.probes
            .iter()
            .map(ToString::to_string)
            .chain(
                deck.measures
                    .iter()
                    .filter(|m| m.analysis == Self::measurement_analysis(self.analysis))
                    .map(|m| m.name.clone()),
            )
            .collect()
    }

    pub(in crate::analysis) fn dc_grid(
        &mut self,
        plan: &'a DeckPlan<'a>,
        index: usize,
        params: &'a [(String, f64)],
    ) -> Result<()> {
        self.params = params;
        self.dc_row = plan.template.dc_row(index)?;
        self.rebuilt = if let Some(curve) = plan
            .template
            .parameter_curve(index, !plan.template.reduce_parameter_curve())?
        {
            Some((plan, RebuiltCurve::Parameter(curve)))
        } else {
            plan.template
                .dc_curve(index)?
                .map(|(axis, range)| (plan, RebuiltCurve::Grid(axis, range)))
        };
        Ok(())
    }

    pub(in crate::analysis) fn bind<'d>(
        &self,
        deck: &'d LoadedDeck,
        c: &Circuit,
    ) -> Result<(Vec<Node>, Vec<Reading<'d>>)> {
        if self.oscillator.is_some() {
            let label = self
                .flags
                .get("--probe")
                .or(deck.rf.osc_probe.as_ref())
                .ok_or("missing --probe")?;
            hb::parse_signal(deck, label)?.nodes(c)?;
            return Ok((vec![], vec![]));
        }
        if self.hb.is_some() {
            let (p, n) = deck.resolve_pair(required(self.flags, "--probe")?, c)?;
            return Ok((vec![p, n], Vec::new()));
        }
        let nodes = deck.resolve_probes(&self.probes, c)?;
        Ok((
            nodes,
            crate::measure::start_deck(deck, Self::measurement_analysis(self.analysis), c)?,
        ))
    }

    pub(in crate::analysis) fn transient_config(
        &self,
        deck: &LoadedDeck,
        c: &Circuit,
    ) -> Result<zams_solve::Config> {
        let (_, stop) = deck.tran.ok_or("missing .tran")?;
        let (mut config, _) = crate::solver_options::Surface::McTran
            .measurement_config(deck, c, self.flags, stop)
            .map_err(TrialInputError)?;
        config.osdi_workers = 1;
        config.observe_trajectory_hash =
            crate::outcome::json() && !self.flags.contains_key("--campaign");
        Ok(config)
    }

    pub(super) fn transient(
        &self,
        deck: &LoadedDeck,
        c: Circuit,
        measures: &mut [Reading],
        run: u64,
        counters: &mut Option<PhaseCounters>,
        fidelity: Fidelity,
    ) -> Result<zams_solve::Simulator> {
        let resistances = deck.resistances(&c)?;
        let (_, stop) = deck.tran.ok_or("missing .tran")?;
        let mut config = self.transient_config(deck, &c)?;
        crate::sim::noise::seed_trial(&mut config, run);
        fidelity.configure_steps(&mut config);
        let mut sim = crate::sim::start_transient(deck, c, config, &resistances)?;
        sim.track_terminal_currents(
            &crate::measure::terminal_probes(measures).collect::<Vec<_>>(),
        )?;
        crate::measure::sample_at(measures, &sim.circuit, sim.time, &sim.x)?;
        let jumps = crate::sim::prepare_transient(&mut sim, deck, &resistances)?;
        let start = counters
            .as_ref()
            .map(|_| crate::sim::TransientStart::capture(&sim));
        let result = crate::sim::advance(
            &mut sim,
            deck,
            stop,
            &jumps,
            &resistances,
            measures,
            |_, _, _, _| Ok(()),
        );
        if let (Some(counts), Some(start)) = (counters, start) {
            counts.merge(start.counts(&sim));
        }
        result?;
        Ok(sim)
    }

    pub(in crate::analysis) fn solve(
        &self,
        deck: &LoadedDeck,
        mut c: Circuit,
        (nodes, mut measures): (Vec<Node>, Vec<Reading>),
        run: u64,
        draw: Option<TrialOverride>,
        counters: &mut Option<PhaseCounters>,
    ) -> Result<Vec<Option<f64>>> {
        if let Some((reference, maximum)) = self.oscillator {
            // Yield grades peak swing on the published spectrum. Require
            // the strict projection limit on each die, including retries
            // from a differential tank with a private higher-order orbit.
            c.set_hb_truncation_rtol(1e-6)?;
            let bad = |state| vec![None, None, None, None, Some(state)];
            let sample = || -> Result<_> {
                let (hz, amplitude, df_unc_hz) =
                    oscillator_sample(deck, &c, self.flags, reference)?;
                if amplitude > maximum {
                    return Ok(bad(3.));
                }
                Ok(vec![
                    Some(hz),
                    Some(1e6 * (hz - reference) / reference),
                    Some(amplitude),
                    Some(df_unc_hz),
                    Some(0.),
                ])
            };
            return sample().or_else(|e| match oscillator_diagnostic(&*e) {
                Some(Diagnostic::NoStart) => Ok(bad(1.)),
                Some(Diagnostic::WrongMode) => Ok(bad(2.)),
                Some(Diagnostic::Squegging) => Ok(bad(4.)),
                _ => Err(e),
            });
        }
        if let Some(grid) = &self.hb {
            if *grid != hbmatch::Grid::new(deck, self.flags)? {
                return Err("MC draw changes HB grid".into());
            }
            c.set_osdi_workers(1);
            return grid.sample(deck, &c, &nodes, counters.as_mut());
        }
        let bias = match draw {
            Some(TrialOverride::Source(bias)) => Some(bias),
            _ => None,
        };
        let mut probes = vec![None; nodes.len()];
        if let Some((plan, curve)) = &self.rebuilt {
            let cache = crate::deck::ModelCache::default();
            let load = |index| -> Result<_> {
                let point = match draw {
                    Some(TrialOverride::Latent(ledger)) => plan.latent_trial(index, ledger)?,
                    _ => plan.study_trial(index, run, self.params, &cache)?,
                };
                if point.inputs != deck.inputs || point.libraries != deck.libraries {
                    return Err("DC sweep changed input dependencies".into());
                }
                Ok(point)
            };
            match curve {
                RebuiltCurve::Parameter(parameter) => parameter.run(
                    (deck, c),
                    1,
                    counters,
                    |index| {
                        let mut point = load(index)?;
                        if let Some((name, value)) = bias {
                            point.set_dc_source(name, value)?;
                        }
                        Ok(point)
                    },
                    |at, x, c, point| {
                        for m in &mut measures {
                            m.sample_rebuilt(point, &c, at, x)?;
                        }
                        let nodes = point.resolve_probes(&self.probes, &c)?;
                        for (v, &node) in probes.iter_mut().zip(&nodes) {
                            *v = Some(voltage(x, node));
                        }
                        Ok(())
                    },
                )?,
                RebuiltCurve::Grid(axis, range) => {
                    let mut history = RebuiltDc::default();
                    // Keep one draw across the curve. Rebind node indices at each
                    // point because temperature guards can change device order.
                    let mut sample =
                        |point: &LoadedDeck, c: &mut Circuit, nodes: &[Node]| -> Result<()> {
                            let bias = bias.map(|(name, value)| point.source_bias(name, value));
                            let x = history.solve(point, c, bias, counters)?;
                            let at = point.coordinates[*axis];
                            for m in &mut measures {
                                m.sample_rebuilt(point, c, at, &x)?;
                            }
                            for (v, &node) in probes.iter_mut().zip(nodes) {
                                *v = Some(voltage(&x, node));
                            }
                            Ok(())
                        };
                    sample(deck, &mut c, &nodes)?;
                    for index in range.clone().skip(1) {
                        let point = load(index)?;
                        let mut circuit = point.circuit()?;
                        circuit.set_osdi_workers(1);
                        let nodes = point.resolve_probes(&self.probes, &circuit)?;
                        sample(&point, &mut circuit, &nodes)?;
                    }
                }
            }
            probes.extend(measures.iter().map(Reading::value));
            return Ok(probes);
        }
        if self.analysis == "tran" {
            let sim = self.transient(deck, c, &mut measures, run, counters, Fidelity::Reference)?;
            if sim.config.observe_trajectory_hash {
                crate::sim::observe_run(&sim, 0)?;
            }
            for (v, &n) in probes.iter_mut().zip(&nodes) {
                *v = Some(sim.voltage(n));
            }
            probes.extend(measures.iter().map(Reading::value));
            return Ok(probes);
        }
        let resistances = deck.resistances(&c)?;
        match self.analysis {
            "dc" | "op" => {
                // Linear networks without switches have no DC history. Avoid
                // replaying a growing prefix for those source lists.
                let dc_row = self.dc_row.as_ref().filter(|_| {
                    c.traits().nl_static
                        || deck.elements().iter().any(|e| e.kind == 's')
                        || deck
                            .extra
                            .iter()
                            .any(|(e, _)| matches!(e, crate::devices::Extra::CurrentSwitch { .. }))
                });
                let mut previous = None;
                let mut prev_bias = None;
                let mut advance = |coordinate, source| -> Result<()> {
                    let x = counted_dc(&mut c, counters, |c| {
                        resistances.operating_point_with_prev_bias(
                            c,
                            0.,
                            previous.as_deref(),
                            source,
                            prev_bias,
                        )
                    })?;
                    deck.check_swept_bias(&c, &x)?;
                    prev_bias = source.map(|(_, bias)| bias);
                    if let Some(value) = coordinate {
                        crate::measure::sample_at(&mut measures, &c, value, &x)?;
                        for (v, &n) in probes.iter_mut().zip(&nodes) {
                            *v = Some(voltage(&x, n));
                        }
                    }
                    previous = Some(x);
                    Ok(())
                };
                if self.analysis == "op" {
                    advance(Some(0.), bias)?;
                } else if let Some(point) = dc_row {
                    let name = deck.element_name(point.source)?;
                    for row in point.preceding {
                        advance(None, Some(deck.source_bias(name, row[0])))?;
                    }
                    // Each outer row still observes a single operating point.
                    advance(Some(0.), Some(deck.source_bias(name, point.value)))?;
                } else if let Some(list) = &deck.dc_list {
                    for &v in &list.values {
                        advance(Some(v), Some(deck.source_bias(&list.source, v)))?;
                    }
                } else if let Some(sweep) = &deck.dc {
                    crate::limits::dc(sweep, None)?;
                    for v in sweep.values()? {
                        advance(Some(v), Some(deck.source_bias(&sweep.source, v)))?;
                    }
                } else {
                    advance(Some(0.), bias)?;
                }
            }
            "ac" => {
                resistances.check_implicit_dc(&c)?;
                let sweep = deck.ac.ok_or("missing .ac")?;
                frequency_batches(deck, "ac", sweep, |hz| {
                    let points = counted_dc(&mut c, counters, |c| {
                        c.map_ac_frequencies(hz, None, 1, &Backend::Auto, |p| {
                            let probes = nodes
                                .iter()
                                .map(|&n| Some(crate::probe_core::ac_value(&p, n).abs()))
                                .collect();
                            (probes, crate::measure::ac_readings(&p, &measures))
                        })
                    })?;
                    for (&f, (values, samples)) in hz.iter().zip(points) {
                        probes = values;
                        for (m, y) in measures.iter_mut().zip(samples) {
                            m.record_ac(f, y);
                        }
                    }
                    Ok(())
                })?;
            }
            "stb" => {
                // The resistance check needs a separate bias on a private workspace.
                if !resistances.is_empty() {
                    counted_dc(&mut c.worker_clone()?, counters, |check| {
                        resistances.operating_point(check, 0., None, None)
                    })?;
                }
                let card = deck.stb.as_ref().ok_or("missing .stb")?;
                let mut trace = lti::StabilityTrace::default();
                let mut selected = None;
                let mut margins = [None; 4];
                // Each grid, including retries and refinements, solves its own bias.
                let mut sweep = |grid: &[f64]| {
                    counted_dc(&mut c, counters, |c| {
                        c.directed_stb_sweep_with_workers(grid, &card.probe, 1, &Backend::Auto)
                    })
                };
                frequency_batches(deck, "stb", card.sweep, |hz| {
                    trace.batch(hz, &mut sweep, |_, fields| {
                        if self.stb_field < 4 {
                            selected = fields[self.stb_field];
                        } else {
                            lti::StabilityTrace::keep_lowest(&mut margins, fields);
                            selected = margins[self.stb_field - 4];
                        }
                    })
                })?;
                // Only crossings and margins used for grading need a trusted probe.
                let withhold = self.stb_field >= 4
                    && self.flags.contains_key("--spec")
                    && trace.likely_reversed();
                if let Some(mut message) = trace.probe_warning(&card.probe) {
                    if withhold {
                        message.push_str(" STB crossings and margins withheld from grading.");
                    }
                    if let Some(warn) = self.warn_stb {
                        warn(run, message);
                    } else if withhold {
                        // A single CLI invocation such as why pex can solve
                        // many variants without the MC warning collector.
                        static WARNED: std::sync::Once = std::sync::Once::new();
                        WARNED.call_once(|| emit_stb_warning(&message));
                    }
                }
                if withhold {
                    selected = None;
                }
                return Ok(vec![selected]);
            }
            _ => unreachable!(),
        }
        probes.extend(measures.iter().map(Reading::value));
        Ok(probes)
    }
}

// The solver factors a bias for a slice of frequencies. Bound that slice so
// neither the grid nor the returned solutions grow with sweep length.
fn frequency_batches(
    deck: &LoadedDeck,
    analysis: &str,
    sweep: AcSweep,
    mut solve: impl FnMut(&[f64]) -> Result<()>,
) -> Result<()> {
    const BATCH: usize = 32;
    let mut chunk = Vec::with_capacity(BATCH);
    grid::frequencies(analysis, sweep, deck.grids.get(analysis), |hz| {
        chunk.push(hz);
        if chunk.len() == BATCH {
            solve(&chunk)?;
            chunk.clear();
        }
        Ok(())
    })?;
    if !chunk.is_empty() {
        solve(&chunk)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn deck(text: &str) -> Result<LoadedDeck> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("trial.sp");
        std::fs::write(&path, format!("MC counters\n{text}\n.end\n"))?;
        crate::deck::load_deck(&path, &Flags::new())
    }

    #[test]
    fn transient_probes_keep_requested_rows_and_repeated_columns() -> Result<()> {
        let deck = deck(
            ".subckt cell ref
V.s out.a ref 1
R1 out.a ref 1k
.ends
X.1 0 cell
X.10 0 cell
.tran 1n 4n",
        )?;
        let flags = Flags::from([(
            "--probe".into(),
            "I(X.10.V.s),V(x%2E1.Out.A),V(GnD),i(X.1.v%2Es),v(X.1.OUT.A)".into(),
        )]);
        let request = ScalarRequest::new("tran", &deck, &flags)?;
        let c = deck.circuit()?;
        let (nodes, _) = request.bind(&deck, &c)?;
        assert_eq!(
            nodes,
            [
                c.branch("x%2e10.v%2es").unwrap(),
                c.node("x%2e1.out%2ea").unwrap(),
                zams_solve::GROUND,
                c.branch("x%2e1.v%2es").unwrap(),
                c.node("x%2e1.out%2ea").unwrap(),
            ]
        );
        assert_eq!(
            request.labels(&deck),
            [
                "i(x.10.v.s)",
                "v(x%2e1.out.a)",
                "v(gnd)",
                "i(x.1.v%2es)",
                "v(x.1.out.a)"
            ]
        );
        Ok(())
    }

    #[test]
    fn dc_probes_keep_nodes_and_branches_distinct_and_report_first_error() -> Result<()> {
        let deck = deck(
            "V.in V.in 0 1
R1 V.in out 1k
R2 out 0 1k
.dc V.in 0 2 1
.meas dc find_out find v(out) at=1",
        )?;
        let c = deck.circuit()?;
        let flags = Flags::from([("--probe".into(), "v(OUT),I(V.IN),V(v.in),i(V%2Ein)".into())]);
        let request = ScalarRequest::new("dc", &deck, &flags)?;
        let (nodes, measures) = request.bind(&deck, &c)?;
        assert_eq!(
            nodes,
            [
                c.node("out").unwrap(),
                c.branch("v%2ein").unwrap(),
                c.node("v%2ein").unwrap(),
                c.branch("v%2ein").unwrap(),
            ]
        );
        assert_eq!(measures.len(), 1);
        assert_eq!(
            request.labels(&deck),
            ["v(out)", "i(v.in)", "v(v.in)", "i(v%2ein)", "find_out"]
        );
        let flags = Flags::from([("--probe".into(), "v(out),I(V.I),v(missing)".into())]);
        let bad = ScalarRequest::new("dc", &deck, &flags)?;
        assert_eq!(
            bad.bind(&deck, &c).err().unwrap().to_string(),
            "unknown probe i(v.i)"
        );
        Ok(())
    }

    fn iterations(deck: &LoadedDeck, analysis: &str, flags: &Flags) -> Result<u64> {
        let request = ScalarRequest::new(analysis, deck, flags)?;
        let solve = |counts: &mut Option<PhaseCounters>| {
            let c = deck.circuit()?;
            let bound = request.bind(deck, &c)?;
            request.solve(deck, c, bound, 0, None, counts)
        };
        let plain = solve(&mut None)?;
        let mut counts = Some(PhaseCounters::default());
        assert_eq!(solve(&mut counts)?, plain);
        let one = counts.as_ref().unwrap().newton_iterations;
        assert_eq!(solve(&mut counts)?, plain);
        assert_eq!(counts.unwrap().newton_iterations, 2 * one);
        Ok(one)
    }

    #[test]
    fn reversed_stb_margins_are_withheld_even_without_a_warning_handler() -> Result<()> {
        let deck =
            deck("Rp p 0 1k\nRn n 0 1k\nG1 p 0 n 0 8m\nVprobe n p 0\n.stb Vprobe lin 2 0 1k")?;
        let solve = |flags: &Flags| {
            let request = ScalarRequest::new("stb", &deck, flags)?;
            let c = deck.circuit()?;
            let bound = request.bind(&deck, &c)?;
            request.solve(&deck, c, bound, 0, None, &mut None)
        };
        let mut flags = Flags::from([("--probe".into(), "gain_margin_db".into())]);
        assert!(solve(&flags)?[0].is_some_and(|db| db > 3.));
        flags.insert("--spec".into(), "gain_margin_db > 3".into());
        assert_eq!(solve(&flags)?, [None]);
        Ok(())
    }

    #[test]
    fn phase_counters_include_stb_refinement_sweeps() -> Result<()> {
        let flags = Flags::from([("--probe".into(), "magnitude".into())]);
        // Constant gain needs the initial sweep and one midpoint sweep.
        // A controlled resistor also needs a separate bias check.
        for (load, solves) in [("1k", 2), ("r='1k*(1+v(n))'", 3)] {
            let deck = deck(&format!(
                "Rp p 0 {load}\nRn n 0 1k\nG1 p 0 n 0 8m\nVprobe p n 0\n.stb Vprobe lin 2 1k 2k"
            ))?;
            let c = deck.circuit()?;
            c.directed_stb_sweep_with_workers(&[1e3, 2e3], "Vprobe", 1, &Backend::Auto)?;
            let single = c.dc_stats().iterations as u64;
            let total = iterations(&deck, "stb", &flags)?;
            assert!(total > single);
            assert_eq!(total, solves * single);
        }
        Ok(())
    }

    #[test]
    fn phase_counters_include_all_hb_corrections() -> Result<()> {
        let deck = deck("Vin x 0 SIN(0 0.2 1meg)\nBamp out 0 V=2*v(x)-4*v(x)^3\n.hb 1meg 3")?;
        let flags = Flags::from([("--probe".into(), "v(out)".into())]);
        let (_, corrections) = deck.circuit()?.harmonic_balance_counted(1e6, 3)?;
        let total = iterations(&deck, "hb", &flags)?;
        assert!(total > 1);
        assert_eq!(total, corrections as u64);
        Ok(())
    }

    #[test]
    fn phase_counters_count_hb_dc_fallback_once() -> Result<()> {
        let deck = deck("Vin x 0 2\nR1 x 0 1k\n.hb 1meg 3")?;
        let flags = Flags::from([
            ("--probe".into(), "v(x)".into()),
            ("--source".into(), "Vin".into()),
        ]);
        // An unforced draw no longer substitutes a counted DC operating point.
        let error = iterations(&deck, "hb", &flags).unwrap_err();
        assert!(error.to_string().contains("EmptyExcitation"));
        Ok(())
    }
}
