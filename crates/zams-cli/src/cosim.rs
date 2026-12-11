//! Sample-synchronous pipe coupling of ordinary SV ports to the analog solver.
mod map;
use crate::{
    deck::{load_deck, LoadedDeck},
    digital::{drive_changes, open_sample, BoundaryRun, DigitalBackend, SV_FLAGS},
    output_path, parse_flags, Result, Scratch, PS,
};
use map::{Map, Port};
use std::{
    collections::BTreeMap,
    fmt::Write as _,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
use zams_api::*;
use zams_cli::{
    connect::{receiver, ConnectModuleBridge, LogicPin},
    xwf2,
};
use zams_solve::{fnv1a, AnalogSolverBridge, Logic, Node, SsL2e, FNV_OFFSET, GROUND};
use zams_vams::connect::RailDrive;

const HELP: &str =
    "Usage: zams cosim --netlist FILE.cir|FILE.scs --sv FILE.sv --top MODULE --connect MAP.json
  --sv-backend icarus|xezim|cmd   Digital simulator (default icarus)
  --sv-bin PATH                  Simulator executable, required for cmd
  --wave-out FILE, --wave FILE   Unified XWF2 recording (default cosim.xwf2)
  --event-log FILE               Boundary transitions (default cosim.events)
  --osdi FILE                    Load an OSDI model library
  --parasitics FILE              Apply an extracted RC network
  --param-seed N                 Seed for deck parameters
  --variation all|process|mismatch  Select Spectre variation
  --threads N                    Analog solver worker budget, 1..20 (default 20)
The deck supplies the transient stop. The JSON map binds DUT ports, e.g.
  {\"vdd\":\"dd\",\"d2a\":[{\"port\":\"dac\",\"nodes\":[\"b0\",\"b1\"]}],
   \"a2d\":[{\"port\":\"cmp\",\"node\":\"out\"}],\"sample_ps\":1}
Array nodes are LSB first. See examples/cosim.md for timing and electrical parameters.";

fn width(ports: &[Port]) -> usize {
    ports.iter().map(|port| port.nodes.len()).sum()
}

fn harness(map: &Map, top: &str, stop: SvTick) -> String {
    let mut connections = Vec::new();
    let mut checks = String::new();
    for (ports, bus) in [(&map.d2a, "drives"), (&map.a2d, "senses")] {
        let mut offset = 0;
        for port in ports {
            let n = port.nodes.len();
            connections.push(format!(
                ".{}({bus}[{}:{offset}])",
                port.name,
                offset + n - 1
            ));
            writeln!(
                checks,
                "if ($bits(dut.{0}) != {n}) $fatal(1, \"width mismatch on port {0}\");",
                port.name
            )
            .unwrap();
            offset += n;
        }
    }
    let d = width(&map.d2a);
    let a = width(&map.a2d);
    include_str!("cosim/harness.sv.in")
        .replace("@TOP@", top)
        .replace("@CONNECTIONS@", &connections.join(", "))
        .replace("@CHECK_WIDTHS@", &checks)
        .replace("@DRIVE_MSB@", &d.saturating_sub(1).to_string())
        .replace("@SENSE_MSB@", &a.saturating_sub(1).to_string())
        .replace("@DRIVES@", if d == 0 { "1'b0" } else { "drives" })
        .replace("@STOP@", &stop.0.to_string())
        .replace("@PERIOD@", &map.sample_ps.to_string())
}

fn digit(bit: Logic) -> char {
    match bit {
        Logic::Low => '0',
        Logic::High => '1',
        Logic::X => 'x',
        Logic::Z => 'z',
    }
}

struct Circuit {
    bridge: ConnectModuleBridge,
    resistances: crate::devices::resistance::Resistances,
    voltages: Vec<(String, Node)>,
    labels: Vec<String>,
    drives: Vec<Option<Logic>>,
    senses: Vec<Logic>,
    generation: u64,
    at: PhysTime,
}

impl Circuit {
    fn new(deck: &LoadedDeck, map: &Map, stop: SvTick, workers: usize) -> Result<Self> {
        let mut b = deck.builder()?;
        let lookup = |name: &str| {
            b.probe_node(name)
                .ok_or_else(|| format!("unknown analog node {name:?}"))
        };
        let vdd = lookup(&map.vdd)?;
        let vss = lookup(&map.vss)?;
        if vdd == vss {
            return Err("supply rails must be distinct".into());
        }
        let mut voltages = BTreeMap::from([(vdd, map.vdd.clone()), (vss, map.vss.clone())]);
        let mut labels = Vec::new();
        let mut pads = Vec::new();
        for port in map.d2a.iter().chain(&map.a2d) {
            for (bit, name) in port.nodes.iter().enumerate() {
                let pad = lookup(name)?;
                voltages.entry(pad).or_insert_with(|| name.clone());
                pads.push(pad);
                labels.push(if port.nodes.len() == 1 {
                    port.name.clone()
                } else {
                    format!("{}[{bit}]", port.name)
                });
            }
        }
        let n = width(&map.d2a);
        let mut pins = Vec::new();
        for &pad in &pads[..n] {
            if [GROUND, vdd, vss].contains(&pad) {
                return Err("d2a cannot drive ground or a supply rail".into());
            }
            let driver = SsL2e::new(vdd, pad, vss, map.model.rhi, Coupling::Pin4);
            pins.push(LogicPin::insert(
                &mut b,
                map.model,
                driver,
                RailDrive::Released,
            ));
        }
        let mut guards = Vec::new();
        for (i, &pad) in pads[n..].iter().enumerate() {
            let slot = n + i;
            let id = AmsDriverHandle {
                net: AmsSignalId(slot),
                ordinal: 0,
            };
            guards.push(receiver(
                map.model,
                [vdd, pad, vss],
                0,
                slot.try_into()?,
                id,
            ));
        }
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        let circuit = deck.finish_circuit(b)?;
        let resistances = deck.resistances(&circuit)?;
        let sim = resistances.start(circuit, config, guards)?;
        let senses = sim.guards.iter().map(|g| g.state()).collect();
        let mut solver = AnalogSolverBridge::new(sim, PS, 8)?;
        solver.stop_at(PhysTime::at(stop))?;
        let mut bridge = ConnectModuleBridge::new(solver);
        for (i, pin) in pins.into_iter().enumerate() {
            bridge.bind_pin(i.try_into()?, 0, pin)?;
        }
        let mut voltages: Vec<_> = voltages
            .into_iter()
            .map(|(node, name)| (name, node))
            .collect();
        voltages.sort_by(|a, b| a.0.cmp(&b.0));
        Ok(Self {
            bridge,
            resistances,
            voltages,
            labels,
            drives: vec![None; n],
            senses,
            generation: 0,
            at: PhysTime(0),
        })
    }

    fn schema(&self) -> Vec<String> {
        std::iter::once("time_s".into())
            .chain(self.voltages.iter().map(|(name, _)| format!("v({name})")))
            .chain(self.labels.iter().map(|name| format!("d({name})")))
            .collect()
    }

    fn observe(&mut self, events: Vec<AmsBoundaryEvent>, log: &mut EventLog) -> Result<()> {
        for e in events {
            let slot = e.slot as usize;
            let bit = Logic::from_value(&e.drive.value)?;
            self.senses[slot - self.drives.len()] = bit;
            log.event(e.at, "a2d", &self.labels[slot], bit)?;
        }
        Ok(())
    }

    fn sense(&mut self, tick: SvTick, log: &mut EventLog) -> Result<String> {
        let events = open_sample(&mut self.bridge, self.at, tick, self.generation)?;
        // The bridge retains the previous sample interval until seal. Read its
        // source corners before the new digital drives change the boundary.
        if !self.resistances.is_empty() {
            let solver = self.bridge.solver();
            let mut time = self.at.diff_sec(PhysTime(0), PS);
            let end = tick.0 as f64 * PS;
            while let Some(corner) = solver
                .simulator()
                .circuit
                .next_break(time)
                .filter(|&t| t < end)
            {
                let at = PhysTime::from_sec(corner, PS)?;
                if at > self.at && at < PhysTime::at(tick) {
                    self.resistances
                        .check_sample(corner, |node| Ok(solver.voltage_at(at, node)?))?;
                }
                time = corner;
            }
        }
        self.observe(events, log)?;
        Ok(if self.senses.is_empty() {
            "0".into()
        } else {
            self.senses.iter().rev().copied().map(digit).collect()
        })
    }

    fn drive(
        &mut self,
        tick: SvTick,
        bits: &str,
        log: &mut EventLog,
        wave: &mut xwf2::Writer<File>,
    ) -> Result<()> {
        let at = PhysTime::at(tick);
        let bits = if self.drives.is_empty() {
            bits.strip_prefix('0')
                .ok_or("invalid empty drive placeholder")?
        } else {
            bits
        };
        let changes = drive_changes(&mut self.drives, bits)?;
        for change in &changes {
            let slot = change.slot as usize;
            log.event(at, "d2a", &self.labels[slot], self.drives[slot].unwrap())?;
        }
        self.generation += u64::from(!changes.is_empty());
        let events = self.bridge.settle(at, self.generation, &changes)?;
        self.observe(events, log)?;
        self.bridge.seal(tick, at)?;
        self.resistances.check_sample(tick.0 as f64 * PS, |node| {
            Ok(self.bridge.solver().voltage_at(at, node)?)
        })?;
        self.at = at;
        let mut row = vec![tick.0 as f64 * PS];
        for &(_, node) in &self.voltages {
            row.push(self.bridge.solver().voltage_at(at, node)?);
        }
        row.extend(
            self.drives
                .iter()
                .map(|v| v.unwrap())
                .chain(self.senses.iter().copied())
                .map(|v| match v {
                    Logic::Low => 0.,
                    Logic::High => 1.,
                    Logic::X => 2.,
                    Logic::Z => 3.,
                }),
        );
        wave.row(&row)?;
        Ok(())
    }
}

struct EventLog {
    out: BufWriter<File>,
    hash: u64,
}
impl EventLog {
    fn event(&mut self, time: PhysTime, direction: &str, label: &str, bit: Logic) -> Result<()> {
        let line = format!(
            "{}.{:016x}\t{direction}\t{label}\t{}\n",
            time.0 >> 64,
            time.0 as u64,
            digit(bit)
        );
        self.out.write_all(line.as_bytes())?;
        self.hash = fnv1a(self.hash, line.as_bytes());
        Ok(())
    }
}

fn next_tick(tick: u64, period: u64, stop: u64) -> Result<Option<u64>> {
    if tick == stop {
        return Ok(None);
    }
    let next = tick.saturating_add(period).min(stop);
    if next as f64 * PS <= tick as f64 * PS {
        return Err("cosim sample times must be strictly increasing in XWF2".into());
    }
    Ok(Some(next))
}

fn send_reply(pipe: &mut impl Write, value: &str, tick: u64) -> Result<()> {
    match writeln!(pipe, "{value}").and_then(|()| pipe.flush()) {
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => {
            Err(format!("SV stopped before exchange at {tick} ps: {e}").into())
        }
        result => Ok(result?),
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    const DECK_FLAGS: [&str; 4] = ["--osdi", "--parasitics", "--param-seed", "--variation"];
    let mut options = vec![
        "--netlist",
        "--sv",
        "--top",
        "--connect",
        "--wave-out",
        "--wave",
        "--event-log",
        "--threads",
    ];
    options.extend(DECK_FLAGS);
    options.extend(SV_FLAGS);
    let Some(mut flags) = parse_flags(args, &options)? else {
        println!("{HELP}");
        return Ok(());
    };
    if let Some(path) = flags.remove("--wave") {
        if flags.insert("--wave-out".into(), path).is_some() {
            return Err("choose one of --wave and --wave-out".into());
        }
    }
    let required = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
    let backend = DigitalBackend::from_flags(&flags, None)?;
    let top = required("--top")?;
    map::identifier(top)?;
    let source = Path::new(required("--sv")?).canonicalize()?;
    let connect = Path::new(required("--connect")?).canonicalize()?;
    let map = Map::parse(&fs::read_to_string(&connect)?)
        .map_err(|e| format!("{}: {e}", connect.display()))?;
    let deck_flags = DECK_FLAGS
        .into_iter()
        .filter_map(|k| flags.get(k).map(|v| (k.to_owned(), v.clone())))
        .collect();
    let deck = load_deck(Path::new(required("--netlist")?), &deck_flags)?;
    let end = deck.tran.ok_or("cosim requires a transient stop time")?.1;
    let stop = PhysTime::from_sec(end, PS)?.tick_rn()?;
    if stop.0 > u64::MAX / 1000 || (stop.0 as f64 * PS - end).abs() > 8. * f64::EPSILON * end {
        return Err(
            "transient stop must be a whole picosecond representable at 1 fs precision".into(),
        );
    }
    let mut circuit = Circuit::new(&deck, &map, stop, crate::analysis::threads(&flags)?)?;
    let output = |key: &str, default: &str| -> Result<_> {
        let requested = Path::new(flags.get(key).map_or(default, String::as_str));
        match requested.symlink_metadata() {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(output_path(requested)?),
            Err(e) => Err(e.into()),
            Ok(_) => {
                Err(format!("existing or conflicting {key} path {}", requested.display()).into())
            }
        }
    };
    let wave_path = output("--wave-out", "cosim.xwf2")?;
    let event_path = output("--event-log", "cosim.events")?;
    if wave_path == event_path {
        return Err("conflicting wave and event log paths".into());
    }
    let wave_stage = Scratch::in_dir(wave_path.parent().ok_or("missing wave directory")?)?;
    let event_stage = Scratch::in_dir(event_path.parent().ok_or("missing event directory")?)?;
    let dir = Scratch::new()?;
    let wrapper = dir.0.join("cosim.sv");
    fs::write(&wrapper, harness(&map, top, stop))?;
    let runner = backend.prepare(
        dir,
        "zams_cosim_harness",
        &[&source, &wrapper],
        Some(BoundaryRun::Sampled { stop }),
    )?;
    let wave_file = wave_stage.0.join("wave");
    let event_file = event_stage.0.join("events");
    let mut wave = xwf2::Writer::new(File::create(&wave_file)?, &circuit.schema())?;
    let mut log = EventLog {
        out: BufWriter::new(File::create(&event_file)?),
        hash: FNV_OFFSET,
    };
    for (i, &bit) in circuit.senses.iter().enumerate() {
        log.event(
            PhysTime(0),
            "a2d",
            &circuit.labels[circuit.drives.len() + i],
            bit,
        )?;
    }
    let mut expected = Some(0);
    let mut awaiting_drives = false;
    let mut pending_blank = false;
    runner.exchange_lines(|line, reply| {
        let Some(frame) = line.strip_prefix("ZAMS_COSIM ") else {
            // Each generated frame begins with a newline to terminate DUT
            // $write output. Suppress only the blank line before a frame.
            if pending_blank {
                println!();
            }
            pending_blank = line.is_empty();
            if !pending_blank {
                println!("{line}");
            }
            return Ok(());
        };
        pending_blank = false;
        let (time, drives) = frame
            .split_once(' ')
            .map_or((frame, None), |(t, b)| (t, Some(b)));
        let tick: u64 = time.parse()?;
        if expected != Some(tick) || drives.is_some() != awaiting_drives {
            return Err(
                format!("unexpected cosim frame {frame:?} at expected tick {expected:?}").into(),
            );
        }
        let pipe = reply.as_mut().ok_or("cosim pipe closed")?;
        if let Some(bits) = drives {
            if bits == "UNSETTLED" {
                return Err(format!("cosim drives did not settle at {tick} ps").into());
            }
            circuit.drive(SvTick(tick), bits, &mut log, &mut wave)?;
            send_reply(pipe, "0", tick)?;
            expected = next_tick(tick, map.sample_ps, stop.0)?;
            if expected.is_none() {
                reply.take();
            }
        } else {
            let senses = circuit.sense(SvTick(tick), &mut log)?;
            send_reply(pipe, &senses, tick)?;
        }
        awaiting_drives = !awaiting_drives;
        Ok(())
    })?;
    if pending_blank {
        println!();
    }
    if let Some(t) = expected {
        return Err(format!("SV stopped before exchange at {t} ps").into());
    }
    wave.finish()?;
    log.out.flush()?;
    publish_pair(&wave_file, &wave_path, &event_file, &event_path)?;
    println!("event_log_hash={:016x}", log.hash);
    Ok(())
}

// Linking from a staging directory on the same filesystem atomically refuses
// a destination created during simulation.
fn publish_pair(wave: &Path, wave_path: &Path, events: &Path, event_path: &Path) -> Result<()> {
    // Catch an existing conflict before publishing either file. Once linked,
    // a public pathname can be replaced. There is no conditional unlink.
    match event_path.symlink_metadata() {
        Ok(_) => return Err(format!("event log already exists: {}", event_path.display()).into()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(e.into()),
    }
    fs::hard_link(wave, wave_path)?;
    publish_events_after_wave(events, event_path, wave_path)
}

fn publish_events_after_wave(events: &Path, event_path: &Path, wave_path: &Path) -> Result<()> {
    fs::hard_link(events, event_path).map_err(|e| {
        format!(
            "wave published to {}, publishing event log: {e}",
            wave_path.display()
        )
    })?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failed_event_publish_restores_or_removes_wave() -> Result<()> {
        for existing in [true, false] {
            let dir = Scratch::new()?;
            let wave = dir.0.join("recording");
            let events = dir.0.join("transitions");
            if existing {
                fs::write(&wave, b"previous wave")?;
            }
            // An intervening directory at the second destination fails publication.
            fs::create_dir(&events)?;
            let stage = Scratch::in_dir(&dir.0)?;
            let w = stage.0.join("wave");
            let e = stage.0.join("events");
            fs::write(&w, b"new wave")?;
            fs::write(&e, b"new events")?;
            assert!(publish_pair(&w, &wave, &e, &events).is_err());
            if existing {
                assert_eq!(fs::read(wave)?, b"previous wave");
            } else {
                assert!(!wave.exists());
            }
            assert!(events.is_dir());
        }
        Ok(())
    }

    #[test]
    fn event_link_failure_leaves_the_published_wave_path_untouched() -> Result<()> {
        let dir = Scratch::new()?;
        let stage = Scratch::in_dir(&dir.0)?;
        let wave = dir.0.join("wave");
        let events = dir.0.join("events");
        let w = stage.0.join("wave");
        fs::write(&w, b"recording")?;
        fs::hard_link(&w, &wave)?;
        // Interleave a competing writer between the two publication links.
        let replacement = stage.0.join("replacement");
        fs::write(&replacement, b"other writer")?;
        fs::rename(replacement, &wave)?;
        fs::write(&events, b"other events")?;
        let e = stage.0.join("events");
        fs::write(&e, b"our events")?;
        let err = publish_events_after_wave(&e, &events, &wave).unwrap_err();
        assert!(err.to_string().contains("wave published"));
        assert_eq!(fs::read(wave)?, b"other writer");
        assert_eq!(fs::read(events)?, b"other events");
        Ok(())
    }

    #[test]
    fn final_tick_must_remain_distinct_in_the_recording() {
        let t = 1 << 53;
        assert!(next_tick(t, 4, t + 1).is_err());
        assert_eq!(next_tick(t, 4, t + 2).unwrap(), Some(t + 2));
        assert_eq!(next_tick(t, 4, t).unwrap(), None);
    }
}
