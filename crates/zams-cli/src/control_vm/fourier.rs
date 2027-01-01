//! Bind probes while each circuit is live. A known frequency only needs
//! an accumulator. A late frequency needs the probe's committed dense steps.
use super::*;
use crate::four::{control_harmonics, Reading, Request, Spectrum, Trace, DEFAULT_HARMONICS};
use std::collections::btree_map::Entry;

// Use the bound frequency and one probe per entry. A loop can select a
// subset of the probes in any order, including a differential voltage.
type Key = (u64, String);
type Projections = BTreeMap<Key, Result<Reading>>;
type Stored = std::result::Result<Spectrum, (Exit, String)>;

#[derive(Default)]
pub(super) struct Fourier {
    stop: f64,
    min_step: f64,
    spectra: BTreeMap<Key, Stored>,
    traces: BTreeMap<String, Result<Trace>>,
}

fn request(hz: f64, probe: &str) -> Result<Request> {
    Request::new(hz, probe, str::to_ascii_lowercase, str::to_ascii_lowercase)
}

impl State {
    pub(super) fn harmonics(&self) -> Result<usize> {
        self.strings
            .get("nfreqs")
            .map_or(Ok(DEFAULT_HARMONICS), |v| control_harmonics(v))
    }

    pub(in crate::batch_plan) fn projections(
        &mut self,
        deck: &LoadedDeck,
        circuit: &Circuit,
        config: &mut zams_solve::Config,
    ) -> Result<Projections> {
        let (_, stop) = deck.tran.ok_or("missing .tran")?;
        let mut projections = Projections::new();
        let mut traces = BTreeMap::new();
        let harmonics = self.harmonics()?;
        // A later set, unset or loop can select a different count on this
        // same plot. Retain dense steps just as for a late fundamental.
        let late_count = self.probe_choices.get("nfreqs").is_some_and(|choices| {
            choices
                .iter()
                .any(|v| control_harmonics(v).ok() != Some(harmonics))
        });
        for text in &self.four_commands {
            // Skip malformed commands here. Report errors only if the
            // command executes and actually selects this transient.
            let Ok(fields) = crate::front::tokens(text) else {
                continue;
            };
            let Some((freq, probes)) = fields.split_first() else {
                continue;
            };
            let hz = if late_count || freq.contains('$') {
                None
            } else if let Ok(hz) = crate::front::bound_value(freq, &deck.parameters) {
                Some(hz)
            } else {
                continue;
            };
            for probe in probes {
                let probe = probe.to_ascii_lowercase();
                let current = probe
                    .contains('$')
                    .then(|| self.expand(&probe).ok())
                    .flatten();
                let names = probe_choices(&probe, &self.probe_choices)?;
                for name in names.chain(current.map(|s| s.to_ascii_lowercase())) {
                    let Some(hz) = hz else {
                        if let Entry::Vacant(slot) = traces.entry(name) {
                            self.budget.reserve(0, 0, slot.key().len())?;
                            let trace = Trace::bind(slot.key(), deck, circuit);
                            slot.insert(trace);
                        }
                        continue;
                    };
                    let Entry::Vacant(slot) = projections.entry((hz.to_bits(), name)) else {
                        continue;
                    };
                    let probe = &slot.key().1;
                    self.budget.reserve(0, 2 * (harmonics + 1), probe.len())?;
                    let reading = request(hz, probe).and_then(|r| {
                        Reading::start(&r, harmonics, false, deck, stop, circuit, config)
                    });
                    slot.insert(reading);
                }
            }
        }
        if traces.values().any(Result::is_ok) {
            crate::sim::limit_measurement_step(config, circuit);
        }
        self.accepted.fourier = Fourier {
            stop,
            min_step: config.min_step,
            traces,
            ..Default::default()
        };
        Ok(projections)
    }

    pub(in crate::batch_plan) fn observe(
        &mut self,
        observation: control::Observation<'_>,
        projections: &mut Projections,
    ) -> Result<()> {
        match observation {
            control::Observation::Sample(time, read) => self.accepted_sample(time, read),
            control::Observation::Step(step) => {
                for reading in projections.values_mut().flatten() {
                    reading.observe(step);
                }
                if step.end > self.accepted.start {
                    for trace in self.accepted.fourier.traces.values_mut().flatten() {
                        self.budget.reserve(0, Trace::SAMPLES_PER_STEP, 0)?;
                        trace.observe(step);
                    }
                }
                Ok(())
            }
        }
    }

    pub(in crate::batch_plan) fn finish_projections(&mut self, projections: Projections) {
        for (key, reading) in projections {
            let spectrum = reading
                .map_err(|e| (Exit::Input, e.to_string()))
                .and_then(|r| {
                    r.finish_committed()
                        .map_err(|e| (Exit::Exec, e.to_string()))
                });
            self.accepted.fourier.spectra.insert(key, spectrum);
        }
    }
}

impl Data {
    pub(super) fn record_fourier(
        &self,
        args: &str,
        harmonics: usize,
        run: &mut Run,
        plot: &mut Plot,
        failure: &mut Exit,
    ) -> Result<()> {
        let fields = crate::front::tokens(args)?;
        let (freq, probes) = fields
            .split_first()
            .ok_or("expected fourier FREQ PROBE ...")?;
        if probes.is_empty() {
            return Err("missing fourier probe".into());
        }
        let hz = crate::front::bound_value(freq, &self.params)?;
        let fourier = &self.accepted.fourier;
        for probe in probes {
            let key = (hz.to_bits(), probe.to_ascii_lowercase());
            let replayed;
            let spectrum = if let Some(stored) = fourier.spectra.get(&key) {
                stored.as_ref().map_err(|(exit, message)| {
                    *failure = *exit;
                    message.clone()
                })?
            } else {
                let request = request(hz, probe)?;
                let trace = fourier
                    .traces
                    .get(&key.1)
                    .ok_or_else(|| format!("unknown Fourier probe {probe} on selected transient"))?
                    .as_ref()
                    .map_err(|e| e.to_string())?;
                let reading = trace.reading(
                    &request,
                    harmonics,
                    self.accepted.start,
                    fourier.stop,
                    fourier.min_step,
                )?;
                replayed = reading
                    .finish_committed()
                    .inspect_err(|_| *failure = Exit::Exec)?;
                &replayed
            };
            record_spectra(
                std::slice::from_ref(spectrum),
                run,
                std::slice::from_mut(plot),
            )?;
        }
        Ok(())
    }
}
