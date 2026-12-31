//! Evaluate a scalar on each complete circuit, including intermediate ECOs.
//! Start all readings together so PARAM expressions see their predecessors.
use super::{Flags, LoadedDeck, MetricValue, Result};
use crate::{
    analysis, measure,
    outcome::{self, Check},
    sim, Exit,
};
use zams_solve::{linear::Backend, Circuit};

pub(super) struct Metric {
    pub name: String,
    pub analysis: String,
    limit: Option<(String, f64)>,
}

impl Metric {
    pub fn select(deck: &LoadedDeck, flags: &Flags) -> Result<Self> {
        let spec = match (flags.get("--spec"), deck.measures.as_slice()) {
            (Some(spec), _) => spec.trim(),
            (None, [m]) => &m.name,
            _ => return Err(Exit::Usage.error("select one ECO measurement or voltage with --spec")),
        };
        let (name, limit) = if let Some(i) = spec.find(['<', '>']) {
            let (name, rest) = spec.split_at(i);
            let (op, value) = rest.split_at(if rest[1..].starts_with('=') { 2 } else { 1 });
            let limit =
                crate::expr::measurement_scalar(value.trim()).map_err(crate::usage_error)?;
            (name.trim(), Some((op.to_owned(), limit)))
        } else {
            (spec, None)
        };
        let name = name.to_ascii_lowercase();
        let analysis = match deck
            .measures
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(&name))
        {
            None if !name.starts_with("v(") => {
                return Err(Exit::Usage.error(format!("unknown --spec metric {name:?}")));
            }
            Some(m) if m.analysis == "dc" && deck.dc2.is_some() => {
                return Err(Exit::Input.error("ECO DC measurements require a single sweep axis"));
            }
            Some(m) => m.analysis.clone(),
            None => "op".into(),
        };
        Ok(Self {
            name,
            analysis,
            limit,
        })
    }

    pub fn check(&self, value: f64) {
        let Some((op, limit)) = &self.limit else {
            return;
        };
        let pass = match op.as_str() {
            "<" => value < *limit,
            "<=" => value <= *limit,
            ">" => value > *limit,
            _ => value >= *limit,
        };
        let mut check = Check::new(
            format!("{} {op} {limit}", self.name),
            "spec",
            if pass { Exit::Ok } else { Exit::Fail },
        );
        check.binding = false;
        check.value = Some(value);
        if op.starts_with('<') {
            check.max = Some(*limit);
        } else {
            check.min = Some(*limit);
        }
        outcome::check(check);
    }

    pub fn solve(&self, deck: &LoadedDeck, mut c: Circuit, flags: &Flags) -> Result<MetricValue> {
        let Some(m) = deck
            .measures
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(&self.name))
        else {
            return analysis::pex::op_voltage(deck, c, &self.name);
        };
        let r = deck.resistances(&c)?;
        let mut readings = measure::start_deck(deck, &m.analysis, &c)?;
        let selected = readings
            .iter()
            .position(|reading| reading.name() == m.name)
            .ok_or("missing ECO measurement")?;
        let voltage = readings[selected].track_voltage_scale();
        match m.analysis.as_str() {
            "tran" => {
                let stop = deck.tran.ok_or("missing .tran")?.1;
                let (mut config, _) = sim::measurement_config(deck, &c, flags, stop)?;
                config.osdi_workers = 1;
                let mut sim = sim::start_transient(deck, c, config, &r)?;
                measure::track_terminals(&mut sim, &readings)?;
                measure::sample_at(&mut readings, &sim.circuit, sim.time, &sim.x)?;
                let jumps = sim::prepare_transient(&mut sim, deck, &r)?;
                sim::advance(
                    &mut sim,
                    deck,
                    stop,
                    &jumps,
                    &r,
                    &mut readings,
                    |_, _, _, _| Ok(()),
                )?;
            }
            "ac" => {
                r.check_implicit_dc(&c)?;
                let grid = analysis::prepare_sweep(deck, "ac", flags)?;
                for batch in grid.chunks(32) {
                    let samples =
                        c.map_ac_frequencies_ref(batch, None, 1, &Backend::Auto, |p| {
                            let scale = voltage.then(|| {
                                measure::voltage_scale(&c, |n| {
                                    crate::probe_core::ac_value(p, n).abs()
                                })
                            });
                            (measure::ac_readings(p, &readings), scale)
                        })?;
                    for (&hz, (values, scale)) in batch.iter().zip(samples) {
                        if let Some(scale) = scale {
                            readings[selected].record_voltage_scale(scale);
                        }
                        for (reading, value) in readings.iter_mut().zip(values) {
                            reading.record_ac(hz, value);
                        }
                    }
                }
            }
            "dc" => {
                let mut sweep = |name: &str, values: &[f64]| {
                    analysis::single_dc(deck, &mut c, &r, name, values, &mut None, |at, x, c| {
                        measure::sample_at(&mut readings, c, at, x)
                    })
                };
                if let Some(list) = &deck.dc_list {
                    sweep(&list.source, &list.values)?;
                } else if let Some(axis) = &deck.dc {
                    crate::limits::dc(axis, None)?;
                    sweep(&axis.source, &axis.values()?)?;
                } else {
                    let bias = r.operating_point(&mut c, 0., None, None)?;
                    measure::sample_at(&mut readings, &c, 0., &bias)?;
                }
            }
            other => {
                return Err(
                    Exit::Input.error(format!("unsupported ECO measurement analysis {other}"))
                );
            }
        }
        measure::graded_values(&readings)[selected]
            .1
            .map(|value| MetricValue {
                value,
                scale: readings[selected].result_scale(value),
            })
            .ok_or_else(|| {
                Exit::Inconclusive.error(format!("unresolved ECO measurement {}", self.name))
            })
    }
}
