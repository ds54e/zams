use super::*;
use crate::{
    analysis::{acmatch, lti},
    deck::LoadedDeck,
    probe_core::{ac_difference, voltage_difference},
};
use zams_solve::linear::Backend;

// Workers also simulate chunk padding. Persist the verdict alongside the
// captures so only the ordered reduction publishes requested trials.
fn cosim_status(checks: &[crate::outcome::Check]) -> TrialStatus {
    use crate::Exit;
    use std::fmt::Write as _;

    let mut exit = Exit::Ok;
    let mut message = String::new();
    for check in checks.iter().filter(|c| c.binding && c.exit != Exit::Ok) {
        exit = exit.merge(check.exit);
        // The ledger uses a u16 byte count. Always merge the remaining
        // verdicts, even when the diagnostic has filled its field.
        if message.len() > u16::MAX as usize {
            continue;
        }
        if !message.is_empty() {
            message.push_str(", ");
        }
        write!(message, "{}: {}", check.name, check.exit.status(true)).unwrap();
        if let Some(reason) = &check.reason {
            write!(message, " ({reason})").unwrap();
        }
    }
    if message.len() > u16::MAX as usize {
        message.truncate(message.floor_char_boundary(u16::MAX as usize - 3));
        message.push_str("...");
    }
    match exit {
        Exit::Ok => TrialStatus::Ok,
        Exit::Fail => TrialStatus::AssertionFailed(message),
        Exit::Inconclusive => TrialStatus::AssertionUnknown(message),
        _ => TrialStatus::SolverFailed {
            code: exit as i32,
            message,
        },
    }
}

fn check_dc_axis(deck: &LoadedDeck) -> Result<()> {
    if deck.dc2.is_some() {
        return Err(
            "study DC captures require a single sweep axis. Use .step for the outer source".into(),
        );
    }
    Ok(())
}

fn dc_grid(deck: &LoadedDeck) -> Result<Vec<f64>> {
    check_dc_axis(deck)?;
    if let Some(list) = &deck.dc_list {
        Ok(list.values.clone())
    } else if let Some(axis) = &deck.dc {
        crate::limits::dc(axis, None)?;
        Ok(axis.values()?)
    } else {
        Err("level capture requires a DC sweep".into())
    }
}

fn device(deck: &LoadedDeck, probe: &str) -> Result<f64> {
    let name = deck.element_name(probe)?;
    let element = deck
        .elements()
        .iter()
        .find(|e| e.name.eq_ignore_ascii_case(name))
        .ok_or_else(|| format!("unknown device {name}"))?;
    crate::expr::scalar(element.args.first().ok_or("missing device value")?)
}

fn island_device(
    decks: &[(String, LoadedDeck)],
    netlist: Option<usize>,
    probe: &str,
) -> Result<f64> {
    let (i, local) = crate::cosim::address(
        decks.iter().map(|(name, _)| name.as_str()),
        probe,
        netlist,
        |i, path| {
            let deck = &decks[i].1;
            let name = deck.element_name(path)?;
            Ok(deck.element_names().any(|e| e.eq_ignore_ascii_case(name)))
        },
    )
    .map_err(|e| format!("device capture {probe}: {e}"))?;
    device(&decks[i].1, local)
}

fn ratio(deck: &LoadedDeck, c: &Capture) -> Result<acmatch::Ratio> {
    acmatch::ratio(
        deck,
        &Flags::from([(format!("--{}", c.kind), c.drives.clone())]),
    )?
    .ok_or_else(|| "missing ratio drives".into())
}
fn strobes(deck: &LoadedDeck, c: &Capture) -> Result<Vec<f64>> {
    let (dt, end) = deck.tran.ok_or("missing .tran")?;
    let step = c.step.unwrap_or(dt);
    let mut g: Vec<_> = (0..c.n).map(|i| step.mul_add(i as f64, c.start)).collect();
    if g[g.len() - 1] > end.next_up() || g.windows(2).any(|p| p[0] >= p[1]) {
        return Err("invalid strobe times".into());
    }
    *g.last_mut().unwrap() = g[g.len() - 1].min(end);
    Ok(g)
}

impl Test {
    /// The sweep each capture takes from the deck, before mask breakpoints.
    /// A rebuilt DC axis is checked during elaboration instead.
    pub fn sweep(&self, deck: &LoadedDeck) -> Result<Sweep> {
        let a = self.analysis.as_str();
        self.capture
            .iter()
            .map(|c| {
                let kind = c.kind.as_str();
                Ok(match a {
                    _ if kind == "device" => (None, vec![]),
                    "dc" => {
                        let source = deck
                            .dc_list
                            .as_ref()
                            .map(|s| &s.source)
                            .or_else(|| deck.dc.as_ref().map(|s| &s.source));
                        match source {
                            Some(name) => (Some(name.to_ascii_lowercase()), dc_grid(deck)?),
                            None => (None, vec![]),
                        }
                    }
                    // A measurement reads the card sweep without storing a grid.
                    "stb" | "ac" | "noise" if kind == "measure" || c.grid.is_empty() => {
                        (None, lti::prepare_sweep(deck, a, &Flags::new())?)
                    }
                    "tran" if matches!(kind, "samples" | "strobe") => (None, strobes(deck, c)?),
                    _ => (None, vec![]),
                })
            })
            .collect()
    }

    pub fn grids(
        &self,
        decks: &[(String, LoadedDeck)],
        netlist: Option<usize>,
    ) -> Result<(Grids, Vec<f64>)> {
        let deck = &decks[0].1;
        let a = self.analysis.as_str();
        if a == "pss" {
            crate::periodic::forced_period(
                self.options.get("--period").ok_or("missing PSS period")?,
            )?;
        }
        if a == "dc" && self.capture.iter().any(|c| c.kind != "device") {
            check_dc_axis(deck)?;
        }
        let circuit = deck.circuit()?;
        let mut grids = Vec::new();
        let mut noise_grid = Vec::new();
        for c in &self.capture {
            let kind = c.kind.as_str();
            let mut g = Vec::new();
            if kind == "device" {
                island_device(decks, netlist, &c.probe)?;
            } else if kind == "measure" {
                if a != "cosim"
                    && !deck
                        .measures
                        .iter()
                        .any(|m| m.analysis == a && m.name.eq_ignore_ascii_case(&c.probe))
                {
                    return Err(format!("unknown measurement {}", c.probe).into());
                }
            } else {
                if matches!(a, "dc" | "ac" | "pss" | "tran") {
                    deck.resolve_pair(&c.probe, &circuit)?;
                }
                match a {
                    "stb" | "ac" | "noise" => {
                        g = if c.grid.is_empty() {
                            lti::prepare_sweep(deck, a, &Flags::new())?
                        } else {
                            c.grid.clone()
                        };
                        if g.is_empty()
                            || g.iter().any(|v| *v <= 0.)
                            || g.windows(2).any(|p| p[0] >= p[1])
                        {
                            return Err("invalid frequency grid".into());
                        }
                        if matches!(kind, "cmrr" | "psrr") {
                            ratio(deck, c)?;
                        }
                        if a == "stb"
                            && (!lti::STB_COLUMNS.contains(&c.probe.as_str()) || deck.stb.is_none())
                        {
                            return Err("expected STB column and .stb".into());
                        }
                        if a == "noise"
                            && (deck.noise.is_none()
                                || !matches!(c.probe.as_str(), "input_psd" | "output_psd"))
                        {
                            return Err("expected input_psd or output_psd and .noise".into());
                        }
                        // All implicit PSD captures share the deck's .noise sweep.
                        // Keep it independent of the masks in this revision.
                        if kind == "psd" && c.grid.is_empty() && noise_grid.is_empty() {
                            noise_grid.clone_from(&g);
                        }
                        for calc in self
                            .calc
                            .iter()
                            .filter(|x| x.input == c.name && x.op == "mask")
                        {
                            let (lo, hi) = (g[0], g[g.len() - 1]);
                            g.extend(
                                calc.mask
                                    .iter()
                                    .map(|p| p[0])
                                    .filter(|&f| lo <= f && f <= hi),
                            );
                            g.sort_by(f64::total_cmp);
                            g.dedup();
                        }
                    }
                    "dc" if kind == "levels" => {
                        g = dc_grid(deck)?;
                    }
                    "tran" => {
                        let (_, end) = deck.tran.ok_or("missing .tran")?;
                        if kind == "settling" && c.start >= end {
                            return Err("empty settling window".into());
                        }
                        if matches!(kind, "samples" | "strobe") {
                            g = strobes(deck, c)?;
                        }
                    }
                    _ => (),
                }
            }
            grids.push(g);
        }
        Ok((grids, noise_grid))
    }

    pub fn validate_grids(&self, snapshot: &Snapshot) -> Result<usize> {
        let grids = &snapshot.grids;
        if self.capture.len() != grids.len() {
            return Err("wrong capture grid count".into());
        }
        let mut total = 0;
        for (c, g) in self.capture.iter().zip(grids) {
            let width = c.width(g);
            total += width;
            if width == 0 || total > u16::MAX as usize {
                return Err("capture must fit 65535 words per trial".into());
            }
            for calc in self.calc.iter().filter(|x| x.input == c.name) {
                let grid = if calc.op == "mask" {
                    g
                } else {
                    snapshot.capture_grid(c, g)
                };
                calc.validate(c, grid)?;
            }
        }
        Ok(total)
    }
}

impl Job<'_> {
    fn analog(&self, mut deck: LoadedDeck, run: u64, params: &[(String, f64)]) -> Result<Vec<f64>> {
        let t = self.test;
        let a = t.analysis.as_str();
        let flags = &self.bench.corner.flags;
        if a == "dc" {
            deck.set_dc_start()?
        }
        if a == "pss" {
            // Stability is a property of the trial, even for device-only
            // captures. All terminal probes must observe the same orbit.
            let period = crate::periodic::forced_period(&flags["--period"])?;
            let config = crate::periodic::forced_config(&deck, period, flags)?;
            let c = deck.circuit()?;
            c.set_osdi_workers(1);
            let r = deck.resistances(&c)?;
            let sim = r.start(c, config, vec![])?;
            let orbit = crate::periodic::shoot(&sim, period, flags, &r)?;
            orbit.require_stable()?;
            let (_, x) = orbit.samples().last().ok_or("empty orbit")?;
            return t
                .capture
                .iter()
                .map(|cap| {
                    if cap.kind == "device" {
                        device(&deck, &cap.probe)
                    } else {
                        let pair = deck.resolve_pair(&cap.probe, &sim.circuit)?;
                        Ok(voltage_difference(x, pair))
                    }
                })
                .collect();
        }
        let mut values = Vec::new();
        for (cap, g) in t.capture.iter().zip(&self.grids) {
            let kind = cap.kind.as_str();
            let probe = &cap.probe;
            if kind == "device" {
                values.push(device(&deck, &cap.probe)?);
                continue;
            }
            let mut c = deck.circuit()?;
            c.set_osdi_workers(1);
            let r = deck.resistances(&c)?;
            if kind == "measure" || a == "dc" && kind == "scalar" {
                let mut options = flags.clone();
                options.remove("--probe");
                if kind == "scalar" {
                    // Keep both terminals in one solve. The scalar DC path
                    // rebinds each probe on every rebuilt sweep point.
                    let (p, reference) = crate::deck::Probe::parse_pair(probe)?;
                    let probes = match reference {
                        Some(n) => format!("{p},v({n})"),
                        None => p.to_string(),
                    };
                    options.insert("--probe".into(), probes);
                }
                let mut request = ScalarRequest::new(a, &deck, &options)?;
                if a == "dc" {
                    request.dc_grid(&self.plans[0], self.indices[0], params)?
                }
                let bound = request.bind(&deck, &c)?;
                let names = request.labels(&deck);
                let result = request.solve(&deck, c, bound, run, None, &mut None)?;
                let value = if kind == "scalar" {
                    if request.probe_count() == 2 {
                        result[0].zip(result[1]).map(|(p, n)| p - n)
                    } else {
                        result[0]
                    }
                } else {
                    let i = names
                        .iter()
                        .position(|n| n.eq_ignore_ascii_case(probe))
                        .ok_or("missing measurement")?;
                    result[i]
                };
                values.push(value.unwrap_or(f64::NAN));
                continue;
            }
            match a {
                "dc" => {
                    if dc_grid(&deck)? != *g {
                        return Err("draw changed level sweep".into());
                    }
                    let pair = deck.resolve_pair(probe, &c)?;
                    let source = deck
                        .dc_list
                        .as_ref()
                        .map(|s| &s.source)
                        .or_else(|| deck.dc.as_ref().map(|s| &s.source))
                        .ok_or("missing DC sweep")?;
                    let (mut prev, mut prev_bias) = (None, None);
                    for &v in g {
                        let bias = Some(deck.source_bias(source, v));
                        let x = r.operating_point_with_prev_bias(
                            &mut c,
                            0.,
                            prev.as_deref(),
                            bias,
                            prev_bias,
                        )?;
                        deck.check_swept_bias(&c, &x)?;
                        values.push(voltage_difference(&x, pair));
                        prev = Some(x);
                        prev_bias = bias.map(|(_, v)| v);
                    }
                }
                "tran" => {
                    let (_, stop) = deck.tran.ok_or("missing .tran")?;
                    let pair = deck.resolve_pair(probe, &c)?;
                    let (mut config, _) = crate::solver_options::Surface::Study
                        .measurement_config(&deck, &c, flags, stop)?;
                    config.osdi_workers = 1;
                    crate::sim::noise::seed_trial(&mut config, run);
                    let mut sim = crate::sim::start_transient(&deck, c, config, &r)?;
                    let jumps = crate::sim::prepare_transient(&mut sim, &deck, &r)?;
                    if kind == "settling" {
                        r.advance(&mut sim, cap.start)?;
                        let mut settling =
                            calc::Settling::new(cap, voltage_difference(&sim.x, pair));
                        let mut left = sim.snapshot()?;
                        crate::sim::advance(
                            &mut sim,
                            &deck,
                            stop,
                            &jumps,
                            &r,
                            &mut [],
                            |sim, step, _, _| {
                                let mut sample = |t, x: &[f64]| {
                                    settling.sample(t, voltage_difference(x, pair));
                                };
                                sample(step.start, &step.first);
                                sim.visit_peak_samples(&left, step, &[pair], &mut sample)?;
                                // At a jump the incoming and outgoing states
                                // share a time. Never interpolate across it.
                                sample(step.end, &step.last);
                                sample(sim.time, &sim.x);
                                left = sim.snapshot()?;
                                Ok(())
                            },
                        )?;
                        values.push(settling.finish());
                    } else {
                        // Advance to each aperture. No interpolation across source edges.
                        for &at in if g.is_empty() {
                            std::slice::from_ref(&stop)
                        } else {
                            g.as_slice()
                        } {
                            r.advance(&mut sim, at)?;
                            values.push(voltage_difference(&sim.x, pair));
                        }
                    }
                }
                "ac" => {
                    r.check_implicit_dc(&c)?;
                    let pair = deck.resolve_pair(probe, &c)?;
                    if matches!(kind, "cmrr" | "psrr") {
                        let xf = c.xf_sweep_with_workers(g, pair, 1, &Backend::Auto)?;
                        acmatch::nominal_ratios(xf, &ratio(&deck, cap)?, |_, q, _, _, _| {
                            values.extend([q.re, q.im]);
                            Ok(())
                        })?;
                    } else {
                        let z = c.map_ac_frequencies(g, None, 1, &Backend::Auto, |p| {
                            ac_difference(&p, pair)
                        })?;
                        if kind == "scalar" {
                            values.push(z.last().ok_or("empty AC sweep")?.abs())
                        } else {
                            values.extend(z.iter().flat_map(|z| [z.re, z.im]))
                        }
                    }
                }
                "stb" => {
                    r.check_implicit_dc(&c)?;
                    let field = lti::STB_COLUMNS
                        .iter()
                        .position(|x| *x == probe)
                        .ok_or("unknown STB column")?;
                    let card = deck.stb.as_ref().ok_or("missing .stb")?;
                    let value = if field < 4 {
                        let mut last = None;
                        lti::StabilityTrace::default().directed_batch(
                            &c,
                            g,
                            &card.probe,
                            1,
                            |_, row| last = row[field],
                        )?;
                        last
                    } else {
                        // Keep the crossing frequency paired with the worst signed margin.
                        lti::StabilityTrace::lowest_margins(g, |hz| {
                            c.directed_stb_sweep_with_workers(hz, &card.probe, 1, &Backend::Auto)
                        })?[field - 4]
                    };
                    values.push(value.unwrap_or(f64::NAN));
                }
                "noise" => {
                    r.check_implicit_dc(&c)?;
                    let card = deck.noise.as_ref().ok_or("missing .noise")?;
                    let pair = lti::noise_nodes(&c, &card.output, deck.rf.noise_origin.as_ref())?;
                    let points =
                        c.noise_sweep_with_workers(g, pair, &card.input, 1, &Backend::Auto)?;
                    let mut psd = points.iter().map(|p| {
                        if probe == "input_psd" {
                            p.input_psd
                        } else {
                            p.output_psd
                        }
                    });
                    if kind == "scalar" {
                        values.push(psd.next_back().ok_or("empty PSD")?)
                    } else {
                        values.extend(psd)
                    }
                }
                _ => return Err("unknown analysis".into()),
            }
        }
        Ok(values)
    }
    fn simulate(&self, run: u64) -> Result<Trial> {
        let mut params = Vec::new();
        for (name, values) in &self.params {
            let value = values[run as usize];
            if !value.is_finite() {
                let b = &self.test.params[name];
                return Err(
                    format!("unresolved from_test {}.{} for {name}", b.from_test, b.calc).into(),
                );
            }
            params.push((name.clone(), value));
        }
        let mut decks = self
            .plans
            .iter()
            .zip(&self.bench.inputs)
            .zip(&self.indices)
            .map(|((plan, (name, (cards, _))), &index)| {
                // read_project already routed each --set to the islands
                // declaring it, including nominal from_test placeholders.
                let local;
                let bindings = if self.plans.len() > 1 {
                    local = params
                        .iter()
                        .filter(|(key, _)| cards.sets.iter().any(|set| set.name == *key))
                        .cloned()
                        .collect::<Vec<_>>();
                    &local
                } else {
                    &params
                };
                let deck = plan.study_trial(index, run, bindings, &Default::default())?;
                if deck
                    .inputs
                    .iter()
                    .chain(&deck.libraries)
                    .any(|p| !self.inputs.contains(p))
                {
                    return Err("draw changed study input dependencies".into());
                }
                Ok((name.clone(), deck))
            })
            .collect::<Result<Vec<_>>>()?;
        let (status, values) = if let Some((settings, runner)) = &self.peer {
            for (_, deck) in &decks {
                crate::soa::reject_cosim_assertions(deck)
                    .map_err(crate::analysis::mc::TrialInputError)?;
            }
            self.cosim(settings, runner, decks, run)?
        } else {
            let deck = decks.remove(0).1;
            if let Some(trial) = assertion_failure(&deck)? {
                return Ok(trial);
            }
            if !params.is_empty() && self.test.sweep(&deck)? != self.sweep {
                return Err(crate::front::STUDY_GRID_CHANGED.into());
            }
            (TrialStatus::Ok, self.analog(deck, run, &params)?)
        };
        Ok(Trial {
            status,
            metric_bits: values.into_iter().map(f64::to_bits).collect(),
        })
    }

    fn cosim(
        &self,
        settings: &Session,
        runner: &crate::digital::PreparedSv,
        mut decks: Vec<(String, LoadedDeck)>,
        run: u64,
    ) -> Result<(TrialStatus, Vec<f64>)> {
        let flags = &self.bench.corner.flags;
        let session = settings.for_decks(&mut decks)?;
        if session.end != settings.end {
            return Err("draw changed cosim stop time".into());
        }
        let trial = session.bind(&decks, flags, false, run)?;
        let result = session.run(runner, trial, None)?;
        let values = self
            .test
            .capture
            .iter()
            .map(|c| {
                if c.kind == "device" {
                    return island_device(&decks, self.bench.netlist_island, &c.probe);
                }
                result
                    .values
                    .iter()
                    .find(|(name, _)| crate::cosim::scalar_matches(name, &c.probe))
                    .map(|(_, v)| v.unwrap_or(f64::NAN))
                    .ok_or_else(|| format!("unknown cosim scalar {}", c.probe).into())
            })
            .collect::<Result<_>>()?;
        Ok((cosim_status(&result.checks), values))
    }
    pub fn trial(&self, run: u64) -> Result<Trial> {
        match self.simulate(run) {
            Ok(trial) => Ok(trial),
            Err(e) if fatal_error(e.as_ref()) || e.is::<crate::digital::PeerStartError>() => Err(e),
            Err(e) => Ok(Trial {
                status: TrialStatus::SolverFailed {
                    code: 1,
                    message: e.to_string(),
                },
                metric_bits: vec![],
            }),
        }
    }
}

impl Work for Job<'_> {
    fn check_resume(&self) -> bool {
        false
    }
    fn chunk(&self, id: u32, _: &[String]) -> Result<Vec<Trial>> {
        let first = u64::from(id) * CHUNK_TRIALS as u64;
        (first..first + CHUNK_TRIALS as u64)
            .map(|run| self.trial(run))
            .collect()
    }
}
