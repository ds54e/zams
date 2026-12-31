use super::{cells, Result, Spec};
use crate::{
    deck::{load_deck, LoadedDeck},
    measure::{transient_step, Measure, Projection},
};
use zams_solve::{
    linear::Backend, Circuit, CircuitBuilder, Config, Method, Node, Simulator, Source, GROUND,
};

// A borrowed view keeps both the built-in pin contracts and elaborated
// circuits alive for exactly the duration of a scoped sweep.
#[derive(Clone, Copy)]
pub(super) struct Target<'a> {
    pub name: &'a str,
    pub pins: &'a [&'a str],
    pub output: &'a str,
    pub function: &'a str,
    pub truth: u64,
    pub reference: Option<cells::Cell>,
    pub deck: Option<&'a LoadedDeck>,
}

impl From<cells::Cell> for Target<'_> {
    fn from(c: cells::Cell) -> Self {
        let truth = (0..1 << c.pins.len()).fold(0, |t, i| t | (u64::from((c.logic)(i)) << i));
        Self {
            name: c.name,
            pins: c.pins,
            output: c.output(),
            function: c.function,
            truth,
            reference: Some(c),
            deck: None,
        }
    }
}

impl Target<'_> {
    pub fn logic(self, mask: usize) -> bool {
        self.truth & (1 << mask) != 0
    }
    pub fn sequential(self) -> bool {
        self.reference.is_some_and(cells::Cell::sequential)
    }
    // Keep the nominal, LVF and Monte Carlo fixtures identical. An isolated
    // ammeter plate adds a charge constraint to the DFF Gear solve.
    pub(super) fn stamp_load(self, b: &mut CircuitBuilder, y: Node, load: f64) -> Result<()> {
        let plate = if self.template() == "DFF" {
            y
        } else {
            let cap = b.private_node();
            b.named_voltage("vmeter", y, cap, Source::Dc(0.), Default::default())?;
            cap
        };
        b.capacitor(plate, GROUND, load);
        Ok(())
    }

    pub fn template(self) -> &'static str {
        self.reference.map_or("", |c| c.name)
    }
}

#[derive(Clone, Copy)]
pub enum Fixture {
    Load(f64),
    Bias,
    Terminate(f64),
}

pub struct Bench<'a> {
    pub spec: &'a Spec,
    pub(super) cell: Target<'a>,
    deck: Option<LoadedDeck>,
    pristine: Option<Circuit>,
    pub fallbacks: usize,
}

pub type Wave = Vec<(f64, f64)>;
pub struct Trace {
    pub output: Wave,
    pub current: Wave,
    pub energy: f64,
    pub tail_energy: f64,
    pub initial_power: f64,
    pub charge: [f64; 2],
}

impl<'a> Bench<'a> {
    fn new(spec: &'a Spec, cell: Target<'a>) -> Result<Self> {
        let deck = spec
            .deck
            .as_ref()
            .filter(|_| cell.deck.is_none())
            .map(|p| load_deck(p, &Default::default()))
            .transpose()?;
        Ok(Self {
            spec,
            cell,
            deck,
            pristine: None,
            fallbacks: 0,
        })
    }
    pub fn static_inputs(&self, mask: usize, v: f64) -> Vec<Source> {
        (0..self.cell.pins.len())
            .map(|i| Source::Dc(if mask & (1 << i) != 0 { v } else { 0. }))
            .collect()
    }
    pub fn edge(&self, mid: f64, ramp: f64, v: f64, rise: bool) -> Wave {
        edge(self.spec, mid, ramp, v, rise)
    }
    fn builder(&self, v: f64, inputs: &[Source], fixture: Fixture) -> Result<CircuitBuilder> {
        let mut b = if let Some(d) = self.cell.deck.or(self.deck.as_ref()) {
            d.builder()?
        } else {
            let mut b = CircuitBuilder::new();
            let reference = self.cell.reference.ok_or("missing subcircuit deck")?;
            if let Some(corner) = &self.spec.corner {
                cells::stamp_at(&mut b, reference, Some(corner.temp_c));
            } else {
                cells::stamp(&mut b, reference);
            }
            b
        };
        let node = |b: &CircuitBuilder, p: &str| {
            b.existing_node(&p.to_ascii_lowercase())
                .ok_or_else(|| format!("missing cell terminal {p}"))
        };
        let supply = node(&b, "vdd")?;
        let y = node(&b, self.cell.output)?;
        b.named_voltage("vrail", supply, GROUND, Source::Dc(v), Default::default())?;
        for (i, (pin, s)) in self.cell.pins.iter().zip(inputs).enumerate() {
            let n = node(&b, pin)?;
            b.named_voltage(
                &format!("vpin{i}"),
                n,
                GROUND,
                s.clone(),
                Default::default(),
            )?;
        }
        if self.cell.template() == "PAD" {
            b.capacitor(y, GROUND, self.spec.comp);
        }
        match fixture {
            Fixture::Load(load) => self.cell.stamp_load(&mut b, y, load)?,
            Fixture::Bias => {
                b.named_voltage("vpad", y, GROUND, Source::Dc(0.), Default::default())?;
            }
            Fixture::Terminate(level) => {
                let n = b.private_node();
                b.voltage(n, GROUND, Source::Dc(level));
                b.resistor(y, n, 50.);
            }
        }
        Ok(b)
    }
    pub fn circuit(&mut self, v: f64, inputs: &[Source], fixture: Fixture) -> Result<Circuit> {
        let b = self.builder(v, inputs, fixture)?;
        if self.spec.cold {
            return Ok(b.build()?);
        }
        if matches!(fixture, Fixture::Load(0.)) {
            self.fallbacks += 1;
            return Ok(b.build()?);
        }
        if self.pristine.is_none() {
            self.pristine = Some(self.builder(v, inputs, fixture)?.build()?);
        }
        let pristine = self.pristine.as_ref().unwrap();
        match b.restamp(pristine.clone()) {
            Ok(c) => Ok(c),
            Err(_) => {
                self.fallbacks += 1;
                Ok(self.builder(v, inputs, fixture)?.build()?)
            }
        }
    }

    pub fn simulator(&self, c: Circuit, step: f64) -> Result<Simulator> {
        // DFF pass gates and capacitive PAD predrivers can make the outgoing
        // slope projection singular. Gear2 can restart with implicit Euler.
        let mut config = Config {
            backend: Backend::Sparse,
            reduced_newton: true,
            method: if matches!(self.cell.template(), "DFF" | "PAD") {
                Method::Gear2
            } else {
                Method::TrBdf2
            },
            max_step: step,
            initial_step: step / 8.,
            ..Default::default()
        };
        // Depleted body junctions can pass through zero net charge.
        // Set the absolute Gear history budget (rtol * chgtol) to the
        // charge at the voltage tolerance on the leakage fixture.
        if self.cell.template() == "DFF" {
            config.chgtol = Some(super::sequential::LEAKAGE_LOAD * config.atol / config.rtol);
        }
        Ok(Simulator::new(c, config, vec![], true)?)
    }

    pub fn transient(
        &mut self,
        v: f64,
        inputs: &[Source],
        fixture: Fixture,
        window: Window,
    ) -> Result<Trace> {
        let c = self.circuit(v, inputs, fixture)?;
        let Window {
            measure_from,
            mid,
            stop,
            step,
            pin,
            ..
        } = window;
        let y = c.node(&self.cell.output.to_ascii_lowercase()).unwrap();
        let direct_load = match fixture {
            Fixture::Load(load) if self.cell.template() == "DFF" => Some(load),
            _ => None,
        };
        let meter = c.branch("vmeter").filter(|_| direct_load.is_none());
        let energy = |from| {
            let [_, e, _] = Measure::rail_window("rail", "vdd", "0", "vrail", from, stop);
            e
        };
        let charge = |a, b| {
            let [q, _, _] = Measure::rail_window(
                "gate",
                &self.cell.pins[pin].to_ascii_lowercase(),
                "0",
                &format!("vpin{pin}"),
                a,
                b,
            );
            q
        };
        let specs = [
            energy(measure_from),
            charge(measure_from, mid),
            charge(mid, stop),
            energy(stop - 0.1 * self.spec.settle),
        ];
        let mut readings = specs
            .iter()
            .map(|m| m.start(&c))
            .collect::<Result<Vec<_>>>()?;
        let mut sim = self.simulator(c, step)?;
        let mut output = vec![];
        let mut current = vec![];
        if direct_load.is_some() {
            current.push((sim.time, 0.));
        }
        let rail = sim.circuit.branch("vrail").unwrap();
        let mut initial_power = -v * sim.voltage(rail);
        let mut previous = 0.;
        loop {
            if sim.time > previous && previous < measure_from {
                let power = -v * sim.voltage(rail);
                let fraction = ((measure_from - previous) / (sim.time - previous)).min(1.);
                initial_power += fraction * (power - initial_power);
            }
            previous = sim.time;
            output.push((sim.time, sim.voltage(y)));
            if let Some(n) = meter {
                current.push((sim.time, sim.voltage(n)));
            }
            if sim.time >= stop {
                break;
            }
            if output.len() > 2_000_000 {
                return Err("transient step budget exceeded".into());
            }
            let (step, _) = transient_step(
                &mut sim,
                stop,
                &[],
                &Projection::Accepted,
                &mut readings,
                |_, _, _| Ok(()),
            )?;
            if let Some(load) = direct_load {
                // C dV/dt at the accepted endpoint. Differentiate the
                // solver's dense quadratic in normalized time. On an
                // Euler restart this reduces to the interval secant.
                let v0 = step.first[y.0];
                let dv = step.last[y.0] - v0;
                let mid = (step.stage[y.0] - v0) / step.middle;
                let slope = dv + (dv - mid) / (1. - step.middle);
                current.push((step.end, load * slope / (step.end - step.start)));
            }
        }
        sim.finish_transient()?;
        Ok(Trace {
            output,
            current,
            initial_power,
            energy: readings[0].finish()?.1,
            tail_energy: readings[3].finish()?.1,
            charge: [readings[1].finish()?.1, readings[2].finish()?.1],
        })
    }
}

#[derive(Clone, Copy)]
pub struct Window {
    /// Keep the conditioning history needed for capture and CCS checks.
    pub start: f64,
    /// Integrate rail energy and pin charge only for the measured edge.
    pub measure_from: f64,
    pub mid: f64,
    pub stop: f64,
    pub step: f64,
    pub pin: usize,
}

impl Window {
    pub fn ramp(s: &Spec, ramp: f64, pin: usize) -> Self {
        Self {
            start: 0.,
            measure_from: 0.,
            mid: ramp,
            stop: 1.5 * ramp + s.settle,
            step: s.step.min(ramp / 24.),
            pin,
        }
    }
}

// One topology per queue, with each bench confined to its worker for the
// lifetime of the queue. Restore submission order even on a failed solve.
pub(super) fn sweep<'a, T: Sync, U: Send>(
    spec: &Spec,
    cell: impl Into<Target<'a>>,
    jobs: &[T],
    solve: impl Fn(&mut Bench, &T) -> Result<U> + Sync,
) -> Result<(Vec<U>, usize)> {
    let cell = cell.into();
    sweep_with(
        spec,
        cell.name,
        jobs,
        || Bench::new(spec, cell),
        solve,
        |b| b.fallbacks,
    )
}

pub(super) fn sweep_with<T: Sync, U: Send, B>(
    spec: &Spec,
    name: &str,
    jobs: &[T],
    init: impl Fn() -> Result<B> + Sync,
    solve: impl Fn(&mut B, &T) -> Result<U> + Sync,
    fallbacks: impl Fn(&B) -> usize + Sync,
) -> Result<(Vec<U>, usize)> {
    use std::{
        sync::{
            atomic::{AtomicUsize, Ordering},
            mpsc,
        },
        thread,
    };
    let next = AtomicUsize::new(0);
    let count = spec.threads.min(jobs.len());
    thread::scope(|scope| -> Result<_> {
        let (send, recv) = mpsc::sync_channel(count);
        let mut workers = vec![];
        for _ in 0..count {
            let (send, next, solve) = (send.clone(), &next, &solve);
            let (init, fallbacks) = (&init, &fallbacks);
            workers.push(thread::Builder::new().spawn_scoped(
                scope,
                move || -> std::result::Result<usize, String> {
                    let mut bench = init().map_err(|e| e.to_string())?;
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(job) = jobs.get(i) else { break };
                        let value = solve(&mut bench, job).map_err(|e| {
                            (
                                crate::outcome::classify(e.as_ref()),
                                format!("{name} point {i}: {e}"),
                            )
                        });
                        if send.send((i, value)).is_err() {
                            break;
                        }
                    }
                    Ok(fallbacks(&bench))
                },
            )?);
        }
        drop(send);
        let mut results: Vec<_> = recv.into_iter().collect();
        let mut fallbacks = 0;
        for worker in workers {
            fallbacks += worker
                .join()
                .map_err(|_| "characterization worker panicked")??;
        }
        results.sort_by_key(|r| r.0);
        Ok((
            results
                .into_iter()
                .map(|(_, r)| r.map_err(|(code, message)| code.error(message)))
                .collect::<std::result::Result<Vec<_>, _>>()?,
            fallbacks,
        ))
    })
}

pub(super) fn edge(spec: &Spec, mid: f64, ramp: f64, v: f64, rise: bool) -> Wave {
    let mut fractions = vec![0., spec.lo, 0.5, spec.hi, 1.];
    if !rise {
        fractions.reverse()
    }
    fractions
        .into_iter()
        .map(|f| (mid + if rise { f - 0.5 } else { 0.5 - f } * ramp, v * f))
        .collect()
}
