use crate::{
    deck::load_deck,
    digital::{
        drive_changes, open_sample, BoundaryRun, DigitalBackend, PinProtocol, PreparedSv, SV_FLAGS,
    },
    number, Result, Scratch, PS,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    fs,
    io::{BufRead, Write},
    path::Path,
    time::Instant,
};
use zams_api::*;
use zams_cli::replay::{Endpoint, ReplayBridge};
use zams_solve::{above, Logic, PhysKey, PhysicalPublication, SsL2e, Threshold, GROUND};

const HELP: &str = "Usage: zams rerun --netlist DECK --inputs NODE,... --rail NODE
                       --output NODE --threshold VOLTS [--verify-cold] BASE.sv EDIT.sv ...
Record BASE once, then start each edited SV from time zero in the same process.
Use --typed-vams FILE [--top MODULE] to bind a typed current law.
The deck's .tran specifies the stop time. Inputs use 1 ohm, 50 ps logic drivers.
Instantiate ams_pins in module top. Call pins.exchange(bus, cmp) at each drive
or comparator sample. Bit zero maps to the first input. Exchanges must fall on whole picoseconds.
Ordinary SV output is printed. --verify-cold compares every boundary transaction,
SV output, final voltage bit pattern and trajectory digest with a fresh run.
--initial BITS sets the DC input levels, MSB first (default all zero).
Use BASE.sv - to read one edited source path per line after recording.
Select --digital-backend icarus|xezim|cmd (default icarus) and --digital-bin PATH.
Use --digital-backend xezim to run the Xezim SV kernel (including concurrent SVA).
The default runner uses iverilog and vvp. Native deck libraries must be trusted.";

#[derive(Default, PartialEq, Eq)]
struct Observations {
    pins: PhysKey,
    events: Vec<(PhysicalPublication, u64, u64)>,
    log: Vec<String>,
}

struct CoSim<'a> {
    bridge: &'a mut ReplayBridge,
    previous: Vec<Option<Logic>>,
    cmp: Logic,
    generation: u64,
    phi: PhysTime,
    trace: Observations,
}

impl<'a> CoSim<'a> {
    fn new(bridge: &'a mut ReplayBridge, width: usize) -> Self {
        Self {
            bridge,
            previous: vec![None; width],
            cmp: Logic::Low,
            generation: 0,
            phi: PhysTime(0),
            trace: Observations::default(),
        }
    }

    fn observe(&mut self, events: Vec<AmsBoundaryEvent>) -> Result<()> {
        for e in events {
            self.cmp = Logic::from_value(&e.drive.value)?;
            self.trace.events.push(((&e).into(), e.generation, e.seq));
        }
        Ok(())
    }
    fn advance(&mut self, tick: SvTick) -> Result<()> {
        let events = open_sample(self.bridge, self.phi, tick, self.generation, &[0])?;
        self.observe(events)?;
        self.phi = PhysTime::at(tick);
        Ok(())
    }
    fn exchange(&mut self, k: SvTick, bits: &str) -> Result<u8> {
        self.advance(k)?;
        let changes = drive_changes(&mut self.previous, bits)?;
        if !changes.is_empty() {
            self.generation += 1;
            self.trace.pins.push_batch(self.phi, &changes);
        }
        let events = self.bridge.settle(self.phi, self.generation, &changes)?;
        self.observe(events)?;
        self.bridge.seal(k, self.phi)?;
        Ok(match self.cmp {
            Logic::Low => 0,
            Logic::High => 1,
            Logic::X => 2,
            Logic::Z => 3,
        })
    }
}

type Window = (f64, f64);
type GuardIndices = Vec<(usize, usize)>;

pub(super) struct Experiment {
    deck: crate::deck::LoadedDeck,
    pub(super) inputs: Vec<String>,
    initial: Vec<Logic>,
    rail: String,
    output: String,
    pub(super) threshold: f64,
    pub(super) stop: SvTick,
    backend: DigitalBackend,
}
impl Experiment {
    pub(super) fn parse(flags: &BTreeMap<String, String>) -> Result<Self> {
        let backend = DigitalBackend::from_flags(flags, None)?;
        let required = |k: &str| flags.get(k).ok_or_else(|| format!("missing {k}"));
        let deck = load_deck(Path::new(required("--netlist")?), flags)?;
        let inputs = required("--inputs")?
            .split(',')
            .map(str::trim)
            .map(str::to_owned)
            .collect::<Vec<_>>();
        let initial = if let Some(bits) = flags.get("--initial") {
            if bits.len() != inputs.len() {
                return Err("--initial must contain one binary digit per input".into());
            }
            bits.bytes()
                .rev()
                .map(|bit| match bit {
                    b'0' => Ok(Logic::Low),
                    b'1' => Ok(Logic::High),
                    _ => Err("invalid --initial bit".into()),
                })
                .collect::<Result<Vec<_>>>()?
        } else {
            vec![Logic::Low; inputs.len()]
        };
        let output = required("--output")?.clone();
        let rail = required("--rail")?.clone();
        let end = deck
            .tran
            .ok_or("boundary replay requires a .tran stop time")?
            .1;
        let stop = PhysTime::from_sec(end, PS)?.tick_rn()?;
        if (stop.0 as f64 * PS - end).abs() > 8. * f64::EPSILON * end {
            return Err("stop time must be a whole picosecond".into());
        }
        Ok(Self {
            deck,
            inputs,
            initial,
            rail,
            output,
            threshold: number("--threshold", required("--threshold")?)?,
            stop,
            backend,
        })
    }

    fn bridge(&self) -> Result<ReplayBridge> {
        Ok(self.bridge_with((self.threshold, self.threshold), None)?.0)
    }

    pub(super) fn bridge_with(
        &self,
        output_window: Window,
        por: Option<(&str, Window)>,
    ) -> Result<(ReplayBridge, GuardIndices)> {
        let mut b = self.deck.builder()?;
        // Resolve against all stamped devices, including Spectre primitives.
        // Use node identity so alternate spellings cannot bypass uniqueness.
        let mut used = BTreeSet::new();
        let mut boundary = |builder: &zams_solve::CircuitBuilder, name: &str| -> Result<_> {
            let node = builder
                .probe_node(self.deck.node_name(name)?)
                .filter(|&node| node != GROUND)
                .ok_or_else(|| format!("unknown or ground boundary node {name}"))?;
            if !used.insert(node) {
                return Err("duplicate boundary or rail node".into());
            }
            Ok(node)
        };
        let rail = boundary(&b, &self.rail)?;
        let output = boundary(&b, &self.output)?;
        let mut drivers = Vec::new();
        for (name, &initial) in self.inputs.iter().zip(&self.initial) {
            let pad = boundary(&b, name)?;
            let mut d = SsL2e::new(rail, pad, GROUND, 1., Coupling::Sense);
            d.transition = 50. * PS;
            d.drive(-1., initial, 6, 6);
            drivers.push(b.l2e(d));
        }
        // Resolve each channel once. The two guards of a window share a pad.
        let mut channels = vec![(output, GROUND, output_window)];
        if let Some((name, window)) = por {
            let (p, n) = crate::deck::voltage_terminals(name)?;
            let pad = boundary(&b, p)?;
            let reference = match n {
                Some(node) => b
                    .probe_node(self.deck.node_name(node)?)
                    .ok_or_else(|| format!("unknown POR node {node}"))?,
                None => GROUND,
            };
            if pad == reference {
                return Err("POR requires distinct voltage terminals".into());
            }
            channels.push((pad, reference, window));
        }
        let mut guards = Vec::new();
        let mut indices = Vec::new();
        for (pad, reference, (lo, hi)) in channels {
            let first = guards.len();
            for threshold in std::iter::once(lo).chain((hi != lo).then_some(hi)) {
                let slot = self.inputs.len() + guards.len();
                let (low, high) = (threshold, threshold);
                let level = if reference == GROUND {
                    Threshold::Absolute { low, high }
                } else {
                    Threshold::Differential {
                        reference,
                        low,
                        high,
                    }
                };
                guards.push(above(
                    pad,
                    level,
                    0,
                    slot as u32,
                    AmsDriverHandle {
                        net: AmsSignalId(slot),
                        ordinal: 0,
                    },
                ));
            }
            indices.push((first, guards.len() - 1));
        }
        let bridge = ReplayBridge::from_circuit(
            self.deck.finish_circuit(b)?,
            self.deck.transient_config()?,
            drivers,
            guards,
            PS,
            self.stop,
        )?;
        Ok((bridge, indices))
    }
}

/// The pins modules report $time in integer femtoseconds.
pub(super) fn pin_tick(femtoseconds: &str) -> Result<SvTick> {
    let fs: u64 = femtoseconds.parse()?;
    if !fs.is_multiple_of(1000) {
        return Err(format!("SV boundary time {fs} fs is off the 1 ps grid").into());
    }
    Ok(SvTick(fs / 1000))
}

impl Experiment {
    pub(super) fn prepare(&self, source: &Path, protocol: PinProtocol) -> Result<PreparedSv> {
        let dir = Scratch::new()?;
        let harness = dir.0.join("pins.sv");
        let pins = match protocol {
            PinProtocol::Rerun => concat!(
                include_str!("rerun/pins.sv"),
                include_str!("rerun/deadline.sv")
            ),
            PinProtocol::Forall => include_str!("forall/pins.sv"),
        };
        fs::write(&harness, pins)?;
        self.backend.prepare(
            dir,
            "top",
            &[&harness, source],
            Some(BoundaryRun::DutDriven {
                width: self.inputs.len(),
                stop: self.stop,
                protocol,
            }),
        )
    }
}

fn execute(
    runner: &PreparedSv,
    experiment: &Experiment,
    bridge: &mut ReplayBridge,
    echo: bool,
) -> Result<(Observations, Endpoint)> {
    let mut cosim = CoSim::new(bridge, experiment.inputs.len());
    runner.exchange_lines(|line, reply| {
        if let Some(request) = line.strip_prefix("ZAMS_PINS ") {
            let (time, bits) = request.split_once(' ').ok_or("invalid pin request")?;
            let tick = pin_tick(time)?;
            let pin = cosim.exchange(tick, bits)?;
            let reply = reply.as_mut().ok_or("pin reply pipe closed")?;
            writeln!(reply, "{pin}")?;
            reply.flush()?;
        } else {
            if echo {
                println!("{line}");
            }
            cosim.trace.log.push(line.to_owned());
        }
        Ok(())
    })?;
    if cosim.previous[0].is_none() {
        return Err("SV did not exchange any boundary pins".into());
    }
    cosim.advance(experiment.stop)?;
    Ok((cosim.trace, cosim.bridge.finish()?))
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let mut flags = BTreeMap::new();
    let mut sources = Vec::new();
    let mut verify = false;
    let mut args = args.into_iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--help" | "-h" => {
                println!("{HELP}");
                return Ok(());
            }
            "--verify-cold" if verify => return Err("duplicate --verify-cold".into()),
            "--verify-cold" => verify = true,
            key if SV_FLAGS.contains(&key)
                || matches!(
                    key,
                    "--initial"
                        | "--netlist"
                        | "--rail"
                        | "--inputs"
                        | "--output"
                        | "--threshold"
                        | "--typed-vams"
                        | "--top"
                ) =>
            {
                let value = args
                    .next()
                    .filter(|s| !s.is_empty() && (!s.starts_with('-') || arg == "--threshold"))
                    .ok_or_else(|| format!("missing value for {arg}"))?;
                if flags.insert(arg.clone(), value).is_some() {
                    return Err(format!("duplicate {arg}").into());
                }
            }
            "-" => sources.push(arg),
            s if s.starts_with('-') => return Err(format!("unknown option {s}").into()),
            _ => sources.push(arg),
        }
    }
    if sources.len() < 2 {
        return Err("rerun needs a baseline and at least one edited SV file".into());
    }
    let interactive = sources.last().is_some_and(|s| s == "-");
    if interactive {
        sources.pop();
    }
    if sources.iter().any(|s| s == "-") {
        return Err("use - only as the final edited source".into());
    }
    let experiment = Experiment::parse(&flags)?;
    let mut bridge = experiment.bridge()?;
    let start = Instant::now();
    let (_, endpoint) = {
        let baseline = experiment.prepare(Path::new(&sources[0]), PinProtocol::Rerun)?;
        execute(&baseline, &experiment, &mut bridge, true)?
    };
    eprintln!(
        "record {} analog_steps={} trajectory={:016x} wall_s={:.6}",
        sources[0],
        bridge.analog_steps(),
        endpoint.trajectory_hash,
        start.elapsed().as_secs_f64()
    );
    let stdin = std::io::stdin();
    let edits = interactive
        .then(|| stdin.lock().lines())
        .into_iter()
        .flatten();
    for path in sources.into_iter().skip(1).map(Ok).chain(edits) {
        edited(&experiment, &mut bridge, &path?, verify)?;
    }
    Ok(())
}

fn edited(
    experiment: &Experiment,
    bridge: &mut ReplayBridge,
    source: &str,
    verify: bool,
) -> Result<()> {
    let prepared = experiment.prepare(Path::new(source), PinProtocol::Rerun)?;
    let start = Instant::now();
    bridge.begin_rerun()?;
    let actual = execute(&prepared, experiment, bridge, true)?;
    let elapsed = start.elapsed().as_secs_f64();
    let mut report = format!(
        "rerun {source} analog_steps={} trajectory={:016x} wall_s={elapsed:.6}",
        bridge.analog_steps(),
        actual.1.trajectory_hash
    );
    if let Some(t) = bridge.divergence() {
        write!(report, " divergence_ps={}", t.diff_sec(PhysTime(0), 1.))?;
    }
    if verify {
        let start = Instant::now();
        let mut cold = experiment.bridge()?.cold();
        let expected = execute(&prepared, experiment, &mut cold, false)?;
        let cold_s = start.elapsed().as_secs_f64();
        if actual != expected {
            return Err(format!(
                "cold mismatch in {source} (pins={}, publications={}, SV output={}, endpoint={})",
                actual.0.pins == expected.0.pins,
                actual.0.events == expected.0.events,
                actual.0.log == expected.0.log,
                actual.1 == expected.1
            )
            .into());
        }
        write!(
            report,
            " cold_exact=true cold_steps={} cold_s={cold_s:.6} ratio={:.6}",
            cold.analog_steps(),
            elapsed / cold_s
        )?;
    }
    eprintln!("{report}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn edits_observe_cached_comparator_edges_and_recompute_the_analog_tail() -> Result<()> {
        let dir = Scratch::new()?;
        let deck = dir.0.join("rc.sp");
        fs::write(
            &deck,
            "RC input\nV1 rail 0 1\nR1 pin out 10\nC1 out 0 1p\n.tran 5p 200p\n.end\n",
        )?;
        let experiment = Experiment {
            deck: load_deck(&deck, &BTreeMap::new())?,
            inputs: vec!["pin".into()],
            initial: vec![Logic::Low],
            rail: "rail".into(),
            output: "out".into(),
            threshold: 0.5,
            stop: SvTick(200),
            backend: DigitalBackend::Icarus("iverilog".into()),
        };

        // Exercise the same exchanges as the SV controller on the RC deck.
        let run = |bridge: &mut ReplayBridge, fall, check_cmp| -> Result<_> {
            let mut sim = CoSim::new(bridge, 1);
            sim.exchange(SvTick(0), "0")?;
            sim.exchange(SvTick(10), "1")?;
            let cmp = sim.exchange(SvTick(130), "1")?;
            if check_cmp {
                assert_eq!(cmp, 1);
            }
            sim.exchange(SvTick(fall), "0")?;
            sim.advance(experiment.stop)?;
            Ok((sim.trace, sim.bridge.finish()?))
        };

        let mut bridge = experiment.bridge()?;
        let baseline = run(&mut bridge, 180, false)?;
        bridge.begin_rerun()?;
        assert!(run(&mut bridge, 180, true)? == baseline);
        assert_eq!(bridge.analog_steps(), 0);

        bridge.begin_rerun()?;
        let edited = run(&mut bridge, 185, true)?;
        assert_eq!(bridge.divergence(), Some(PhysTime::at(SvTick(180))));
        assert!(bridge.analog_steps() > 0);
        assert_ne!(edited.1, baseline.1);
        let mut cold = experiment.bridge()?.cold();
        assert!(edited == run(&mut cold, 185, true)?);
        Ok(())
    }
}
