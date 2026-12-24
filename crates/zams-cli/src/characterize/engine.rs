use super::{
    cells::{self, Cell},
    Result, Spec,
};
use crate::{
    deck::{load_deck, LoadedDeck},
    measure::{transient_step, Measure, Projection},
};
use zams_solve::{
    linear::Backend, Circuit, CircuitBuilder, Config, Method, Simulator, Source, GROUND,
};

#[derive(Clone, Copy)]
pub enum Fixture {
    Load(f64),
    Bias,
    Terminate(f64),
}

pub struct Bench<'a> {
    pub spec: &'a Spec,
    pub cell: Cell,
    deck: Option<LoadedDeck>,
    pristine: Option<Circuit>,
    pub fallbacks: usize,
}

pub type Wave = Vec<(f64, f64)>;
pub struct Trace {
    pub output: Wave,
    pub current: Wave,
    pub energy: f64,
    pub initial_power: f64,
    pub charge: [f64; 2],
}

impl<'a> Bench<'a> {
    fn new(spec: &'a Spec, cell: Cell) -> Result<Self> {
        let deck = spec
            .deck
            .as_ref()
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
        let mut b = if let Some(d) = &self.deck {
            d.builder()?
        } else {
            let mut b = CircuitBuilder::new();
            cells::stamp(&mut b, self.cell);
            b
        };
        let node = |b: &CircuitBuilder, p: &str| {
            b.existing_node(p)
                .ok_or_else(|| format!("missing cell terminal {p}"))
        };
        let supply = node(&b, "vdd")?;
        let y = node(&b, self.cell.output())?;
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
        if self.cell.name == "PAD" {
            b.capacitor(y, GROUND, self.spec.comp);
        }
        match fixture {
            Fixture::Load(load) => {
                let cap = b.private_node();
                b.named_voltage("vmeter", y, cap, Source::Dc(0.), Default::default())?;
                b.capacitor(cap, GROUND, load);
            }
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
        let config = Config {
            backend: Backend::Sparse,
            reduced_newton: true,
            method: if matches!(self.cell.name, "DFF" | "PAD") {
                Method::Gear2
            } else {
                Method::TrBdf2
            },
            max_step: step,
            initial_step: step / 8.,
            ..Default::default()
        };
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
            start,
            energy_from,
            mid,
            stop,
            step,
            pin,
        } = window;
        let y = c.node(self.cell.output()).unwrap();
        let meter = c.branch("vmeter");
        let [_, energy, _] = Measure::rail_window("rail", "vdd", "0", "vrail", energy_from, stop);
        let charge = |a, b| {
            let [q, _, _] = Measure::rail_window(
                "gate",
                self.cell.pins[pin],
                "0",
                &format!("vpin{pin}"),
                a,
                b,
            );
            q
        };
        let specs = [energy, charge(start, mid), charge(mid, stop)];
        let mut readings = specs
            .iter()
            .map(|m| m.start(&c))
            .collect::<Result<Vec<_>>>()?;
        let mut sim = self.simulator(c, step)?;
        let mut output = vec![];
        let mut current = vec![];
        let rail = sim.circuit.branch("vrail").unwrap();
        let mut initial_power = -v * sim.voltage(rail);
        let mut previous = 0.;
        loop {
            if sim.time > previous && previous < energy_from {
                let power = -v * sim.voltage(rail);
                let fraction = ((energy_from - previous) / (sim.time - previous)).min(1.);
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
            transient_step(
                &mut sim,
                stop,
                &[],
                &Projection::Accepted,
                &mut readings,
                |_, _, _| Ok(()),
            )?;
        }
        sim.finish_transient()?;
        Ok(Trace {
            output,
            current,
            initial_power,
            energy: readings[0].finish()?.1,
            charge: [readings[1].finish()?.1, readings[2].finish()?.1],
        })
    }
}

#[derive(Clone, Copy)]
pub struct Window {
    pub start: f64,
    pub energy_from: f64,
    pub mid: f64,
    pub stop: f64,
    pub step: f64,
    pub pin: usize,
}

impl Window {
    pub fn ramp(s: &Spec, ramp: f64, pin: usize) -> Self {
        Self {
            start: 0.,
            energy_from: 0.,
            mid: ramp,
            stop: 1.5 * ramp + s.settle,
            step: s.step.min(ramp / 24.),
            pin,
        }
    }
}

// One topology per queue, with each bench confined to its worker for the
// lifetime of the queue. Restore submission order even on a failed solve.
pub fn sweep<T: Sync, U: Send>(
    spec: &Spec,
    cell: Cell,
    jobs: &[T],
    solve: impl Fn(&mut Bench, &T) -> Result<U> + Sync,
) -> Result<(Vec<U>, usize)> {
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
