//! One scalar per requested probe and measurement, in table-column order.
use super::*;
use crate::measure::Reading;
use zams_solve::{AcSweep, Node};

pub(super) struct ScalarRequest<'a> {
    analysis: &'a str,
    flags: &'a Flags,
    probes: Vec<Probe>,
    stb_field: usize,
}

impl<'a> ScalarRequest<'a> {
    pub(super) fn new(analysis: &'a str, deck: &LoadedDeck, flags: &'a Flags) -> Result<Self> {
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
        if analysis == "stb" {
            if let Some(name) = selected {
                stb_field = lti::STB_COLUMNS
                    .iter()
                    .position(|s| s.eq_ignore_ascii_case(name))
                    .ok_or("unknown STB scalar (see mc --help)")?;
            }
        } else if let Some(list) = selected {
            probes = list
                .split(',')
                .map(|p| Probe::parse(p.trim()))
                .collect::<Result<_>>()?;
        } else if !deck.measures.iter().any(|m| m.analysis == analysis) {
            return Err(format!("MC {analysis} requires --probe or .meas {analysis}").into());
        }
        Ok(Self {
            analysis,
            flags,
            probes,
            stb_field,
        })
    }

    pub(super) fn labels(&self, deck: &LoadedDeck) -> Vec<String> {
        if self.analysis == "stb" {
            return vec![lti::STB_COLUMNS[self.stb_field].into()];
        }
        self.probes
            .iter()
            .map(ToString::to_string)
            .chain(
                deck.measures
                    .iter()
                    .filter(|m| m.analysis == self.analysis)
                    .map(|m| m.name.clone()),
            )
            .collect()
    }

    pub(super) fn bind<'d>(
        &self,
        deck: &'d LoadedDeck,
        c: &Circuit,
    ) -> Result<(Vec<Node>, Vec<Reading<'d>>)> {
        let nodes = self
            .probes
            .iter()
            .map(|p| deck.resolve(p, c))
            .collect::<Result<_>>()?;
        Ok((
            nodes,
            crate::measure::start(&deck.measures, self.analysis, c)?,
        ))
    }

    pub(super) fn solve(
        &self,
        deck: &LoadedDeck,
        mut c: Circuit,
        nodes: Vec<Node>,
        mut measures: Vec<Reading>,
    ) -> Result<Vec<Option<f64>>> {
        let resistances = deck.resistances(&c)?;
        let mut probes = vec![None; nodes.len()];
        match self.analysis {
            "tran" => {
                let (_, stop) = deck.tran.ok_or("missing .tran")?;
                let (config, _) = crate::sim::measurement_config(deck, &c, self.flags, stop)?;
                let mut sim = resistances.start(c, config, vec![])?;
                for m in &mut measures {
                    m.sample(sim.time, |n| sim.voltage(n));
                }
                crate::sim::advance(
                    &mut sim,
                    stop,
                    &resistances,
                    &mut measures,
                    |_, _, _| Ok(()),
                )?;
                for (v, &n) in probes.iter_mut().zip(&nodes) {
                    *v = Some(sim.voltage(n));
                }
            }
            "dc" => {
                let mut previous = None;
                let mut observe = |value, source| {
                    let x = resistances.operating_point(&mut c, 0., previous.as_deref(), source)?;
                    deck.check_swept_bias(&c, &x)?;
                    for m in &mut measures {
                        m.sample(value, |n| voltage(&x, n));
                    }
                    for (v, &n) in probes.iter_mut().zip(&nodes) {
                        *v = Some(voltage(&x, n));
                    }
                    previous = Some(x);
                    Ok(())
                };
                if let Some(sweep) = &deck.dc {
                    grid::dc(sweep, |v| observe(v, Some((&sweep.source, v))))?;
                } else {
                    observe(0., None)?;
                }
            }
            "ac" => {
                resistances.check_implicit_dc(&c)?;
                let sweep = deck.ac.ok_or("missing .ac")?;
                frequency_batches(deck, "ac", sweep, |hz| {
                    let points = c.map_ac_frequencies(hz, None, 1, &Backend::Auto, |p| {
                        let probes = nodes
                            .iter()
                            .map(|&n| Some(lti::ac_value(&p, n).abs()))
                            .collect();
                        (probes, lti::ac_readings(&p, &measures))
                    })?;
                    for (&f, (values, samples)) in hz.iter().zip(points) {
                        probes = values;
                        for (m, y) in measures.iter_mut().zip(samples) {
                            m.record(f, y);
                        }
                    }
                    Ok(())
                })?;
            }
            "stb" => {
                resistances.check_implicit_dc(&c)?;
                let card = deck.stb.as_ref().ok_or("missing .stb")?;
                let mut trace = lti::StabilityTrace::default();
                let mut selected = None;
                frequency_batches(deck, "stb", card.sweep, |hz| {
                    for point in
                        c.directed_stb_sweep_with_workers(hz, &card.probe, 1, &Backend::Auto)?
                    {
                        let fields = trace.sample(point.frequency_hz, point.return_ratio)?;
                        if self.stb_field < 4 || selected.is_none() {
                            selected = fields[self.stb_field];
                        }
                    }
                    Ok(())
                })?;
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
    grid::frequencies(sweep, deck.grids.get(analysis), |hz| {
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
