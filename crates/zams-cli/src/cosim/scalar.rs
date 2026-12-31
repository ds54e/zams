//! Ordered final probes and streaming transient measurements for one trial.
use super::*;

// Keep HDL port spelling through capture, spec binding and per-draw column
// remapping. SPICE probes and measurement names retain case folding.
pub(crate) fn scalar_matches(label: &str, requested: &str) -> bool {
    if label.starts_with("d(") || label.starts_with("r(") {
        label == requested
    } else {
        label.eq_ignore_ascii_case(requested)
    }
}

pub(crate) fn qualified(island: &str, name: &str) -> String {
    if island.is_empty() {
        name.into()
    } else {
        format!("{island}.{name}")
    }
}

pub(crate) fn check_columns<'a>(columns: impl IntoIterator<Item = &'a String>) -> Result<()> {
    let mut seen = BTreeSet::new();
    for name in columns {
        if !seen.insert(name) {
            return Err(format!("duplicate cosim output column {name:?}").into());
        }
    }
    Ok(())
}

// A differential voltage has a comma inside its terminal list. Keep the
// original spelling for both the table schema and the final readings.
fn probe_labels<'a>(
    selected: Option<&'a String>,
    decks: impl Iterator<Item = (&'a str, &'a LoadedDeck)>,
) -> impl Iterator<Item = &'a str> {
    // All transient measurements already have a column in declaration
    // order. Use the same selection for the schema and the actual trial.
    let measures = decks
        .flat_map(|(name, deck)| {
            deck.measures
                .iter()
                .filter(|m| m.analysis == "tran")
                .map(move |m| qualified(name, &m.name).to_ascii_lowercase())
        })
        .collect::<BTreeSet<_>>();
    selected
        .into_iter()
        .flat_map(|list| crate::deck::probe::list(list))
        .filter(move |label| !measures.contains(&label.to_ascii_lowercase()))
}

impl Session {
    pub(crate) fn scalar_labels(
        &self,
        decks: &[(String, LoadedDeck)],
        flags: &Flags,
    ) -> Vec<String> {
        let points = decks.iter().map(|(name, deck)| (name.as_str(), deck));
        probe_labels(flags.get("--probe"), points)
            .map(str::to_owned)
            .chain(decks.iter().flat_map(|(name, deck)| {
                deck.measures
                    .iter()
                    .filter(|m| m.analysis == "tran")
                    .map(|m| qualified(name, &m.name))
            }))
            .chain(
                self.map
                    .adc
                    .iter()
                    .flat_map(|_| adc::LABELS.map(String::from)),
            )
            .chain(
                self.map
                    .adc_fom()
                    .then_some(adc::FOM_LABELS)
                    .into_iter()
                    .flatten()
                    .map(String::from),
            )
            .chain(self.map.timing.iter().flat_map(timing::Request::labels))
            .chain(self.map.jitter.iter().flat_map(|_| jitter::labels()))
            .collect()
    }
}

pub(super) struct ScalarSink<'a> {
    pub numeric_logic: bool,
    pub timing: Vec<timing::Check>,
    pub max_steps: Vec<f64>,
    pub aperture_energy: Option<adc::Energy>,
    pub jitter: Option<jitter::Meter>,
    pub adc: Option<adc::Aperture>,
    pub groups: Vec<Vec<crate::measure::Reading<'a>>>,
    pub projections: Vec<Option<crate::measure::CommittedProjection>>,
    pub modulation_jumps: Vec<Vec<f64>>,
    pub four: Vec<Vec<crate::four::Reading>>,
    pub probes: Vec<(String, Probe)>,
}

pub(super) enum Probe {
    Voltage(usize, [Node; 2]),
    Digital(usize),
    Real(usize),
}

pub(super) fn bind(
    selected: Option<&String>,
    groups: &[islands::Island],
    labels: &[String],
    rnm: &Rnm,
) -> Result<Vec<(String, Probe)>> {
    let mut probes = Vec::new();
    for label in probe_labels(selected, groups.iter().map(|g| (g.name, g.deck))) {
        let (kind, name) = label
            .strip_suffix(')')
            .and_then(|s| s.split_once('('))
            .ok_or_else(|| format!("invalid cosim probe {label:?}"))?;
        let probe = match kind {
            "v" | "V" => {
                let (group, pair) =
                    islands::voltage_pair(groups, label, crate::deck::voltage_terminals(label)?)?;
                Probe::Voltage(group, pair)
            }
            "d" => Probe::Digital(
                labels
                    .iter()
                    .position(|s| s == name)
                    .ok_or_else(|| format!("unknown cosim probe {label}"))?,
            ),
            "r" => Probe::Real(
                rnm.columns()
                    .position(|s| s == label)
                    .ok_or_else(|| format!("unknown cosim probe {label}"))?,
            ),
            _ => {
                return Err(
                    format!("expected v(node[,ref]), d(port) or r(port), got {label:?}").into(),
                )
            }
        };
        probes.push((label.to_string(), probe));
    }
    Ok(probes)
}

impl ScalarSink<'_> {
    pub fn active(&self) -> bool {
        !self.timing.is_empty()
            || self.jitter.is_some()
            || self.groups.iter().any(|g| !g.is_empty())
            || self.four.iter().any(|g| !g.is_empty())
    }

    pub fn sample_segment(
        &mut self,
        group: usize,
        segment: &zams_solve::CommittedSegment<'_>,
        quantum: Tick,
    ) -> Result<()> {
        // Seals clip the public interval, not the underlying accepted step.
        self.max_steps[group] = self.max_steps[group].max(segment.step.end - segment.step.start);
        if let Some(meter) = self.jitter.as_mut().filter(|m| m.group == group) {
            meter.segment(segment);
        }
        for check in &mut self.timing {
            check.segment(group, segment);
        }
        for reading in &mut self.four[group] {
            let bounds = [segment.start, segment.end];
            reading.observe_interval(
                segment.step,
                bounds.map(|t| quantum.measure_seconds(t)),
                bounds.map(|t| segment.fraction(t)),
            );
        }
        let window = self.adc.as_ref().and_then(adc::Aperture::window);
        if let (Some(energy), Some(window)) = (&mut self.aperture_energy, window) {
            for measure in &self.groups[group] {
                if let Some(de) = measure.aperture_energy(segment, quantum, window) {
                    energy.add(de);
                }
            }
        }
        let jumps = &self.modulation_jumps[group];
        if let Some(projection) = &self.projections[group] {
            return projection.sample(&mut self.groups[group], segment, quantum, jumps);
        }
        for measure in &mut self.groups[group] {
            measure.sample_committed(segment, quantum, jumps)?;
        }
        Ok(())
    }

    pub fn sample_seal(
        &mut self,
        solver: &AnalogSolverBridge,
        tick: SvTick,
        quantum: Tick,
    ) -> Result<()> {
        let at = PhysTime::at(tick);
        for check in &mut self.timing {
            check.seal(solver, at)?;
        }
        if let Some(meter) = &mut self.jitter {
            meter.seal(solver, at)?;
        }
        for (i, group) in self.groups.iter_mut().enumerate() {
            for measure in group {
                measure.sample_seal(
                    solver,
                    i,
                    at,
                    quantum.measure_seconds(at),
                    self.projections[i].is_some(),
                )?;
            }
        }
        Ok(())
    }

    pub(super) fn finish(
        circuit: &mut Circuit,
        include_fom: bool,
        decks: &[(String, LoadedDeck)],
    ) -> Result<Vec<(String, Option<f64>)>> {
        let logic_scalar = |value| {
            if circuit.scalars.numeric_logic && matches!(value, Logic::X | Logic::Z) {
                None
            } else {
                Some(logic_number(value))
            }
        };
        let mut values = Vec::new();
        for (label, probe) in std::mem::take(&mut circuit.scalars.probes) {
            let value = match probe {
                Probe::Voltage(i, [p, n]) => {
                    let solver = circuit.bridge.solver();
                    let at = PhysTime::at(circuit.sealed);
                    Some(solver.group_voltage_at(i, at, p)? - solver.group_voltage_at(i, at, n)?)
                }
                Probe::Digital(i) if i < circuit.drives.len() => {
                    logic_scalar(circuit.drives[i].unwrap())
                }
                Probe::Digital(i) => logic_scalar(
                    circuit
                        .inputs()
                        .nth(i - circuit.drives.len())
                        .ok_or("unknown digital probe")?,
                ),
                Probe::Real(i) => Some(circuit.rnm.values().nth(i).ok_or("unknown RNM probe")??),
            };
            values.push((label, value));
        }
        for ((island, _), measures) in decks.iter().zip(&circuit.scalars.groups) {
            for measure in measures {
                let name = qualified(island, measure.name());
                values.push((name, measure.value().filter(|v| v.is_finite())));
            }
        }
        if let Some(adc) = circuit.scalars.adc.take() {
            values.extend(adc.finish_with_fom(
                include_fom,
                circuit.scalars.aperture_energy,
                circuit.sealed.0,
            )?);
        }
        for check in &circuit.scalars.timing {
            values.extend(check.report(circuit.quantum));
        }
        Ok(values)
    }
}
