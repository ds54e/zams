//! Solver-native transient paths. A fork changes only registered, memoryless
//! loads. Stored charge, integration history and the noise clock stay intact.
use crate::{ffi::builtin_builder, invalid, reports::number, solve, Error, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use zams_solve::{
    expr::scalar,
    hash_state,
    snap_fork::{CanonicalSnapshot, ForkCampaign},
    watch_abort::{CompiledWatch, WatchSpec, WatchVerdict},
    AnalogSolverBridge, Circuit, Config, DcDrive, NortonPortId, Simulator, SpiceDeck, SpiceElement,
    SpiceTemplate, FNV_OFFSET, GROUND,
};

#[derive(Clone, Copy)]
pub struct Noise {
    pub fmax: f64,
    pub seed: u64,
    pub scale: f64,
    pub flicker: bool,
}

impl Noise {
    // The print-grid API accepts SPICE options. Keep literal seeds as
    // decimal strings until conversion to u64, including above 2^53.
    pub fn from_options(deck: &SpiceDeck) -> Result<Option<Self>> {
        let mut fmax = None;
        let mut seed = 0;
        let mut scale = 1.;
        let mut flicker = false;
        let mut present = false;
        for (key, value) in &deck.options {
            let Some(name) = key.strip_prefix("trannoise_") else {
                continue;
            };
            present = true;
            match name {
                "fmax" => fmax = Some(scalar(value).map_err(invalid)?),
                "seed" => {
                    seed = value
                        .parse()
                        .map_err(|_| invalid("expected unsigned noise seed"))?
                }
                "scale" => scale = scalar(value).map_err(invalid)?,
                "flicker" => {
                    flicker = match value.to_ascii_lowercase().as_str() {
                        "yes" | "1" | "true" => true,
                        "no" | "0" | "false" => false,
                        _ => return Err(invalid("expected flicker=yes or no")),
                    }
                }
                _ => return Err(invalid("unknown transient noise option")),
            }
        }
        if !present {
            return Ok(None);
        }
        Ok(Some(Self {
            fmax: fmax.ok_or_else(|| invalid("missing noise fmax"))?,
            seed,
            scale,
            flicker,
        }))
    }

    pub fn apply(self, deck: &SpiceDeck, stop: f64, cfg: &mut Config) -> Result<()> {
        if !self.fmax.is_finite()
            || self.fmax <= 0.
            || !(0.5 / self.fmax).is_finite()
            || self.fmax * stop > 5_000_000.
            || !self.scale.is_finite()
            || self.scale < 0.
        {
            return Err(invalid(
                "expected positive noise_fmax, at most 1e7 cells and nonnegative noise_scale",
            ));
        }
        // The solver automatically includes declared clocked KF sources.
        // White-only callers must explicitly opt in before using such a model.
        if !self.flicker
            && deck.elements().iter().any(|e| {
                e.args
                    .first()
                    .and_then(|name| deck.models.get(name))
                    .is_some_and(|model| model.numeric.iter().any(|(k, v)| k == "kf" && *v != 0.))
            })
        {
            return Err(Error::Unsupported(
                "nonzero KF requires noise_flicker".into(),
            ));
        }
        cfg.noise_fmax = Some(self.fmax);
        cfg.white_noise_seed = Some(self.seed);
        cfg.noise_stop = Some(stop);
        cfg.noise_scale = self.scale;
        Ok(())
    }
}

pub enum Clause {
    NoRailCollapse {
        min_voltage: f64,
        after_t: f64,
    },
    MustCrossBy {
        threshold: f64,
        rising: bool,
        deadline: f64,
    },
    SettleWithinBy {
        target: f64,
        band: f64,
        hold_duration: f64,
        deadline: f64,
    },
}

impl Clause {
    fn compile(self, circuit: &Circuit, name: &str, duration: f64) -> Result<CompiledWatch> {
        let probe = circuit
            .node(name)
            .ok_or_else(|| Error::Missing(format!("unknown probe {name}")))?;
        match self {
            Self::NoRailCollapse {
                min_voltage,
                after_t,
            } => WatchSpec::NoRailCollapse {
                probe,
                min_voltage,
                after_t,
            },
            Self::MustCrossBy {
                threshold,
                rising,
                deadline,
            } => WatchSpec::MustCrossBy {
                probe,
                threshold,
                rising,
                deadline,
            },
            Self::SettleWithinBy {
                target,
                band,
                hold_duration,
                deadline,
            } => WatchSpec::SettleWithinBy {
                probe,
                target,
                band,
                hold_duration,
                deadline,
            },
        }
        .compile(duration)
        .map_err(|e| invalid(e.to_string()))
    }
}

pub struct Input {
    template: Arc<SpiceTemplate>,
    overrides: BTreeMap<String, f64>,
    deck: SpiceDeck,
    workers: usize,
    stop: f64,
}

impl Input {
    pub fn new(
        template: Arc<SpiceTemplate>,
        overrides: BTreeMap<String, f64>,
        workers: usize,
    ) -> Result<Self> {
        let deck = crate::session::single_point(
            &template,
            &overrides,
            "expected a single transient point",
        )?;
        if deck.options.keys().any(|k| k.starts_with("trannoise_")) {
            return Err(Error::Unsupported("use typed transient noise".into()));
        }
        let (_, stop) = deck
            .tran
            .ok_or_else(|| Error::Missing("missing .tran".into()))?;
        Ok(Self {
            template,
            overrides,
            deck,
            workers,
            stop,
        })
    }

    fn build(&self, editable: &[&str], noise: Option<Noise>) -> Result<(Circuit, Config, Ports)> {
        let mut config = self
            .deck
            .transient_config()
            .map_err(|e| invalid(e.to_string()))?;
        config.osdi_workers = self.workers;
        if let Some(noise) = noise {
            noise.apply(&self.deck, self.stop, &mut config)?;
        }
        let mut ports = BTreeMap::new();
        if editable.is_empty() {
            return Ok((
                builtin_builder(&self.deck)?.build().map_err(solve)?,
                config,
                ports,
            ));
        }
        let mut requested: BTreeSet<_> = editable.iter().map(|s| s.to_ascii_lowercase()).collect();
        if requested.len() != editable.len() {
            return Err(invalid("duplicate editable element"));
        }
        let mut builder = builtin_builder(&self.deck.without_elements(editable))?;
        let mut initial = Vec::new();
        for (i, element) in self.deck.elements().iter().enumerate() {
            if !requested.remove(&element.name.to_ascii_lowercase()) {
                continue;
            }
            if config.noise_fmax.is_some() && element.kind == 'r' {
                return Err(Error::Unsupported(
                    "an external load cannot supply resistor noise".into(),
                ));
            }
            let (g, mut j) = drive(element)?;
            let mut p = builder.node(&element.nodes[0]);
            let mut n = builder.node(&element.nodes[1]);
            if p == GROUND {
                std::mem::swap(&mut p, &mut n);
                j = -j;
            }
            let id = builder
                .norton_port_between(p, n, None, 0.01, 0.)
                .map_err(solve)?;
            ports.insert(i, id);
            initial.push((id, DcDrive::Norton { dc_g: g, dc_j: j }));
        }
        if let Some(name) = requested.first() {
            return Err(Error::Missing(format!("unknown editable element {name}")));
        }
        let mut circuit = builder.build().map_err(solve)?;
        for (id, drive) in initial {
            AnalogSolverBridge::register_dc_drive(&mut circuit, id, drive).map_err(solve)?;
        }
        Ok((circuit, config, ports))
    }

    pub fn snapshot(self, time: f64, editable: &[&str], noise: Option<Noise>) -> Result<Snapshot> {
        if !time.is_finite() || time < 0. || time > self.stop {
            return Err(invalid("t_fork must be in [0, t_stop]"));
        }
        let (circuit, config, ports) = self.build(editable, noise)?;
        let campaign =
            ForkCampaign::startup(circuit, config, vec![], time, self.stop).map_err(solve)?;
        Ok(Snapshot {
            mark: campaign.snapshot().clone(),
            stop: self.stop,
            edits: (!ports.is_empty()).then_some((self, ports)),
        })
    }

    pub fn run(&self, noise: Option<Noise>, watch: Option<(&str, Clause)>) -> Result<Trace> {
        let (circuit, config, _) = self.build(&[], noise)?;
        trace(
            Simulator::new(circuit, config, vec![], true).map_err(solve)?,
            self.stop,
            watch,
        )
    }
}

type Ports = BTreeMap<usize, NortonPortId>;

fn drive(e: &SpiceElement) -> Result<(f64, f64)> {
    let value = match (e.kind, e.args.as_slice()) {
        ('r' | 'i', [value]) if e.nodes.len() == 2 => value,
        ('i', [dc, value]) if dc == "dc" && e.nodes.len() == 2 => value,
        _ => {
            return Err(Error::Unsupported(format!(
                "{} is not a simple resistor or DC current",
                e.name
            )))
        }
    };
    let value = scalar(value).map_err(invalid)?;
    if !value.is_finite() || (e.kind == 'r' && (value <= 0. || !value.recip().is_finite())) {
        return Err(invalid("expected finite current or positive resistance"));
    }
    Ok(if e.kind == 'r' {
        (value.recip(), 0.)
    } else {
        (0., -value)
    })
}

pub struct Snapshot {
    mark: Arc<CanonicalSnapshot>,
    stop: f64,
    edits: Option<(Input, Ports)>,
}

impl Snapshot {
    pub fn fork(&self, edits: &[(&str, f64)], watch: Option<(&str, Clause)>) -> Result<Trace> {
        let mut sim = self.mark.fork().map_err(solve)?;
        if !edits.is_empty() {
            let (input, ports) = self.edits.as_ref().ok_or_else(|| {
                Error::Unsupported("declare editable loads at snapshot creation".into())
            })?;
            let mut values = input.overrides.clone();
            let mut seen = BTreeSet::new();
            for &(name, v) in edits {
                let key = name.to_ascii_lowercase();
                if !v.is_finite() || !seen.insert(key.clone()) {
                    return Err(invalid("expected unique parameters with finite values"));
                }
                if !input.deck.parameters.contains_key(&key) {
                    return Err(Error::Missing(format!("unknown parameter {name}")));
                }
                values.insert(key, v);
            }
            let new = crate::session::single_point(
                &input.template,
                &values,
                "expected a single transient point",
            )?;
            let old = &input.deck;
            let unsupported = || {
                Error::Unsupported(
                    "edit changes topology or an undeclared load, device or analysis".into(),
                )
            };
            if !old.same_non_element_state(&new) || old.elements().len() != new.elements().len() {
                return Err(unsupported());
            }
            for (i, (a, b)) in old.elements().iter().zip(new.elements()).enumerate() {
                if a.kind != b.kind
                    || a.name != b.name
                    || a.nodes != b.nodes
                    || a.ac != b.ac
                    || a.multiplier != b.multiplier
                {
                    return Err(unsupported());
                }
                if a.args == b.args {
                    continue;
                }
                let port = *ports.get(&i).ok_or_else(unsupported)?;
                let (g, j) = drive(b)?;
                let reverse = sim.circuit.node(&b.nodes[0]) == Some(GROUND);
                sim.set_norton_drive(port, g, if reverse { -j } else { j })
                    .map_err(solve)?;
            }
        }
        trace(sim, self.stop, watch)
    }
}

pub struct Trace {
    pub columns: Vec<(String, Vec<f64>)>,
    pub report: String,
}

fn trace(mut sim: Simulator, stop: f64, spec: Option<(&str, Clause)>) -> Result<Trace> {
    let start = sim.time;
    let prefix = sim.stats.accepted;
    let mut watch = spec
        .map(|(name, c)| c.compile(&sim.circuit, name, stop - start))
        .transpose()?;
    let mut probes: Vec<_> = sim.circuit.named_voltages().collect();
    probes.sort_by_key(|&(name, _)| name);
    let mut columns = vec![("time_s".to_string(), Vec::new())];
    columns.extend(
        probes
            .iter()
            .map(|(name, _)| (format!("v({name})"), Vec::new())),
    );
    let nodes: Vec<_> = probes.into_iter().map(|(_, n)| n).collect();
    let mut hash = FNV_OFFSET;
    let mut failed = false;
    loop {
        if sim.time == stop {
            sim.finish_transient().map_err(solve)?;
        }
        if !sim.time.is_finite() || !sim.x.iter().all(|v| v.is_finite()) {
            return Err(Error::Solve("non-finite accepted state".into()));
        }
        if columns[0].1.len() >= 8_000_000 / columns.len() {
            return Err(Error::Solve(
                "transient trace exceeds 8 million values".into(),
            ));
        }
        hash = hash_state(hash, sim.time, &sim.x);
        columns[0].1.push(sim.time);
        for (&node, col) in nodes.iter().zip(&mut columns[1..]) {
            col.1.push(sim.voltage(node));
        }
        if let Some(w) = &mut watch {
            failed = w.observe(sim.time - start, &sim.x).map_err(solve)?
                == WatchVerdict::IrreversiblyFailed;
        }
        if failed || sim.time == stop {
            break;
        }
        let (step, _) = sim.step(stop).map_err(solve)?;
        sim.recycle_step(step);
    }
    let aborted = sim.time < stop;
    let abort_time = if aborted {
        number(sim.time)?
    } else {
        "null".into()
    };
    let clause = watch
        .as_ref()
        .and_then(CompiledWatch::violated_clause)
        .map_or_else(|| "null".to_string(), |i| i.to_string());
    let report = format!(
        concat!(
            r#"{{"aborted":{},"abort_time":{},"violated_clause":{},"passed":{},"#,
            r#""waveform_hash":"{:016x}","prefix_steps":{},"accepted_steps":{},"final_time":{}}}"#
        ),
        aborted,
        abort_time,
        clause,
        !failed,
        hash,
        prefix,
        sim.stats.accepted - prefix,
        number(sim.time)?
    );
    Ok(Trace { columns, report })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::session::Session;
    use zams_solve::snap_fork::Scenario;

    #[test]
    fn charged_forks_match_native_campaign_bit_for_bit() -> Result<()> {
        let mut session = Session::new(1)?;
        session.source(
            "charged RC\n.param load=1000\nV1 in 0 pulse(0 1 1n 1n 1n 30n 50n)\n\
             R1 in out 1k\nRload out 0 {load}\nC1 out 0 1p\n.tran 0.1n 8n\n.end",
            None,
        )?;
        let t = 2.5e-9;
        let editable = ["Rload"];
        let snapshot = session.transient()?.snapshot(t, &editable, None)?;
        let input = session.transient()?;
        let (circuit, cfg, ports) = input.build(&editable, None)?;
        let node = circuit.node("out").unwrap().0;
        let campaign = ForkCampaign::startup(circuit, cfg, vec![], t, input.stop).map_err(solve)?;
        assert!(campaign.snapshot().x()[node] > 0.3);
        let loads = [200_f64, 500., 2000., 5000.];
        let scenarios = loads.map(|r| Scenario::Norton {
            port: *ports.values().next().unwrap(),
            conductance: r.recip(),
            current: 0.,
            release: None,
        });
        let reference = campaign.fork_and_run(&scenarios, 4).map_err(solve)?;
        assert!(reference.prefix_steps_saved > 0);
        for (r, run) in loads.into_iter().zip(reference.scenarios) {
            let actual = snapshot.fork(&[("load", r)], None)?;
            assert!(actual
                .report
                .contains(&format!(r#""waveform_hash":"{:016x}""#, run.waveform_hash)));
            let times = &actual.columns[0].1;
            let (_, volts) = actual.columns.iter().find(|(k, _)| k == "v(out)").unwrap();
            assert_eq!(times.len(), run.samples.len());
            for (i, (time, state)) in run.samples.iter().enumerate() {
                assert_eq!(times[i].to_bits(), time.to_bits());
                assert_eq!(volts[i].to_bits(), state[node].to_bits());
            }
        }
        Ok(())
    }
}
