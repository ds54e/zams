//! Frozen AC and single-probe Tian stability at public DRIVE/SEAL boundaries.
//! The wire deadline alone is insufficient. A seal can bisect a dense step,
//! leaving the simulator's switches and native histories in the future.

use super::{islands, map, scalar, width, Circuit, Flags, Map, Mode, ScalarSink, Tick};
use crate::outcome::{self, Check, Exit};
use crate::{json_number, quoted, quoted_list, Result};
use std::fmt::Write as _;
use std::io::Write;
use zams_api::{AmsDriverHandle, AmsSignalId, AmsValue, BoundaryChange, PhysTime, SvTick};
use zams_cli::error_bars::check_actimes_settled;
use zams_solve::{
    linear::Backend, AnalogSolverBridge, Node, NortonPortId, NortonPublicationMode, Simulator,
    GROUND,
};

fn requested(flags: &Flags) -> bool {
    flags.contains_key("--actimes") || flags.contains_key("--stbtimes")
}

pub(super) fn validate(flags: &Flags, saving: bool) -> Result<()> {
    if !requested(flags) {
        return Ok(());
    }
    // A replay skips DRIVE/SEAL pairs and has no history for these measurements.
    if saving
        || ["--sweep", "--restore", "--incremental"]
            .iter()
            .any(|k| flags.contains_key(*k))
    {
        return Err(Exit::Usage.error(
            "cosim snapshots require a single run without --sweep, --save-at, --restore or --incremental",
        ));
    }
    // As in MC, report the worker count of each analog solve. The requested
    // budget goes to independent frequencies, keeping the coupled run serial.
    crate::analysis::threads(flags)?;
    if outcome::active() {
        outcome::report().threads = Some(1);
    }
    Ok(())
}

pub(super) fn transient_workers(flags: &Flags) -> Result<usize> {
    if requested(flags) {
        Ok(1)
    } else {
        crate::analysis::threads(flags)
    }
}

struct Sweep {
    times: Vec<SvTick>,
    frequencies: Vec<f64>,
    results: Vec<String>,
    exit: Exit,
    reason: &'static str,
}

impl Sweep {
    fn new(
        flags: &Flags,
        kind: &str,
        deck: &crate::deck::LoadedDeck,
        quantum: Tick,
        stop: SvTick,
        period: Option<u64>,
    ) -> Result<Option<Self>> {
        let option = format!("--{kind}times");
        let Some(list) = flags.get(&option) else {
            return Ok(None);
        };
        let mut times = Vec::new();
        for token in list.split(',') {
            if times.len() == 64 {
                return Err(Exit::Usage.error(format!("{option} accepts at most 64 times")));
            }
            let t = crate::expr::scalar(token.trim()).map_err(|_| {
                Exit::Usage.error(format!("{option} requires SPICE times, got {token:?}"))
            })?;
            let valid = |&k: &SvTick| {
                k <= stop
                    && times.last().is_none_or(|&prev| k > prev)
                    && (k == stop || period.is_none_or(|p| k.0.is_multiple_of(p)))
            };
            let Some(tick) = quantum.decimal_tick(t).map(SvTick).filter(valid) else {
                outcome::field("reason_code", quoted("ACTIMES_INVALID_RANGE"));
                return Err(outcome::input(format!(
                    "{option} requires strictly increasing exchange ticks in [0, {}], got {token:?}",
                    quantum.display(stop.0)
                )));
            };
            times.push(tick);
        }
        let frequencies = crate::analysis::prepare_sweep(deck, kind, flags)
            .map_err(|e| outcome::input(format!("{option} requires a .{kind} sweep ({e})")))?;
        crate::limits::points(&option, frequencies.len().saturating_mul(times.len()))?;
        Ok(Some(Self {
            times,
            frequencies,
            results: Vec::new(),
            exit: Exit::Ok,
            reason: "PASS",
        }))
    }

    fn next(&self) -> Option<SvTick> {
        self.times.get(self.results.len()).copied()
    }
}

pub(super) struct Snapshots {
    group: usize,
    port: NortonPortId,
    ac: Option<Sweep>,
    stb: Option<Sweep>,
    outputs: Vec<(String, [Node; 2])>,
    probe: String,
    workers: usize,
    quantum: Tick,
    window: f64,
    history: crate::sim::actimes::History,
    stop: f64,
    drivers: usize,
    real_senses: usize,
    real_slew: Vec<f64>,
    busy_until: f64,
    checks: Vec<Check>,
}

pub(super) fn bind(
    flags: &Flags,
    groups: &mut [islands::Island],
    scalars: &ScalarSink,
    map: &Map,
    stop: SvTick,
    mode: Mode,
    quantum: Tick,
) -> Result<Option<Box<Snapshots>>> {
    if !requested(flags) {
        return Ok(None);
    }
    let period = (mode == Mode::Sampled).then(|| map.sample_ps * quantum.per_ps());
    let mut outputs = Vec::new();
    let mut owner = None;
    if flags.contains_key("--actimes") {
        for (label, probe) in &scalars.probes {
            if let scalar::Probe::Voltage(i, pair) = probe {
                if owner.replace(*i).is_some_and(|g| g != *i) {
                    return Err(outcome::input(
                        "--actimes requires probes on one analog island",
                    ));
                }
                outputs.push((label.clone(), *pair));
            }
        }
        if outputs.is_empty() {
            return Err(Exit::Usage.error("--actimes requires --probe v(node[,ref])"));
        }
    }
    let mut probe = String::new();
    if flags.contains_key("--stbtimes") {
        let mut candidates = groups
            .iter()
            .enumerate()
            .filter(|(i, _)| owner.is_none_or(|g| g == *i))
            .filter_map(|(i, g)| Some((i, &g.deck.stb.as_ref()?.probe)));
        let (i, name) = candidates.next().ok_or_else(|| {
            outcome::input("--stbtimes requires a .stb card on the selected analog island")
        })?;
        if candidates.next().is_some() || name.contains(',') {
            return Err(outcome::input(
                "--stbtimes requires a single .stb voltage probe",
            ));
        }
        probe.clone_from(name);
        owner = Some(i);
    }
    let group = owner.unwrap();
    let island = &mut groups[group];
    let deck = island.deck;
    let (window, _) = deck.tran.ok_or("cosim snapshots require .tran")?;
    let ac = Sweep::new(flags, "ac", deck, quantum, stop, period)?;
    let stb = Sweep::new(flags, "stb", deck, quantum, stop, period)?;

    // An always-open, drive-only Norton input requests the bridge's exact
    // input checkpoint without changing G, J, charge or the digital wire.
    // Reasserting (0,0) needs no jump projection. It still clips lookahead
    // and lands on the same accepted endpoint as coincident real edits.
    let node = island
        .probes()
        .chain(
            deck.elements()
                .iter()
                .flat_map(|e| &e.nodes)
                .filter_map(|n| island.builder.existing_node(n)),
        )
        .find(|&n| n != GROUND)
        .ok_or("no voltage node for cosim snapshots")?;
    let port = island.builder.norton_port(node, 1., f64::MAX, 0.)?;
    let first = width(&map.d2a) + width(&map.a2d) + map.a2d_real.len();
    let mut real_slew = vec![0.; first];
    for drive in &map.d2a_real {
        let count = if matches!(drive.source, map::Source::Ee { .. }) {
            3
        } else {
            1
        };
        real_slew.extend(std::iter::repeat_n(drive.transition, count));
    }
    Ok(Some(Box::new(Snapshots {
        group,
        port,
        ac,
        stb,
        outputs,
        probe,
        workers: crate::analysis::threads(flags)?.min(20),
        quantum,
        window,
        history: crate::sim::actimes::History::new(4),
        stop: quantum.measure_seconds(PhysTime::at(stop)),
        drivers: 0,
        real_senses: map.a2d_real.len(),
        real_slew,
        busy_until: 0.,
        checks: Vec::new(),
    })))
}

impl Snapshots {
    pub(super) fn connect(
        &mut self,
        solver: &mut AnalogSolverBridge,
        slots: &mut Vec<usize>,
    ) -> Result<()> {
        let circuit = &solver.group(self.group).unwrap().circuit;
        // The assembled island owns both legs of a logic pin. Each has
        // independent breakpoints, including interrupted or inverted ramps.
        self.drivers = circuit.passive_linear_decomposition().active.drivers;
        if self.stb.is_some() {
            circuit.validate_stb_probe(&self.probe).map_err(|e| {
                outcome::input(format!("STBTIMES_INVALID_PROBE {}: {e}", self.probe))
            })?;
        }
        let slot = slots.len();
        solver.bind_norton_port_with_mode(
            self.group,
            slot.try_into()?,
            self.port,
            AmsDriverHandle {
                net: AmsSignalId(slot),
                ordinal: 0,
            },
            NortonPublicationMode::DriveOnly,
        )?;
        slots.push(self.group);
        Ok(())
    }

    pub(super) fn next(&self) -> Option<SvTick> {
        self.ac
            .iter()
            .chain(&self.stb)
            .filter_map(Sweep::next)
            .min()
    }

    pub(super) fn land(
        &mut self,
        tick: SvTick,
        slots: &[usize],
        changes: &mut Vec<BoundaryChange>,
    ) {
        let t = self.quantum.measure_seconds(PhysTime::at(tick));
        for change in changes.iter() {
            let slot = change.slot as usize;
            if slots[slot] == self.group {
                // Include the change instant even for a zero-duration drive.
                // Logic ramp ends are read from the accepted simulator below.
                let end = t + self.real_slew[slot];
                self.busy_until = self.busy_until.max(if tick.0 == 0 {
                    end
                } else {
                    end.max(t.next_up())
                });
            }
        }
        if self.next() == Some(tick) && tick.0 != 0 {
            changes.push(BoundaryChange {
                slot: (slots.len() - 1) as u32,
                value: AmsValue::norton(0., 0.),
                strength: Vec::new(),
                forced_bits: Vec::new(),
            });
        }
    }

    // A clipped polynomial has no accepted endpoint. Only complete steps
    // can certify alternating Trap current across two consecutive intervals.
    pub(super) fn observe(&mut self, group: usize, segment: &zams_solve::CommittedSegment<'_>) {
        if group == self.group {
            if let Some(endpoint) = segment.right_limit {
                self.history.accept(segment.step, endpoint);
            }
        }
    }

    pub(super) fn capture(circuit: &mut Circuit, tick: SvTick) -> Result<()> {
        let Some(s) = circuit.ac_stb.as_mut().filter(|s| s.next() == Some(tick)) else {
            return Ok(());
        };
        let solver = circuit.bridge.solver();
        let at = PhysTime::at(tick);
        // An interpolated seal has a speculative successor. Never copy its
        // device history, even if all of the observed voltages happen to match.
        if circuit.sealed != tick
            || solver.pinned_time() != at
            || solver.lookahead_frontier().nth(s.group) != Some((at, 0))
        {
            return Err("cosim snapshot requires a committed analog endpoint".into());
        }
        let sim = solver.group(s.group).unwrap();
        let t = s.quantum.measure_seconds(at);
        let metrics = s.history.at_seal(sim, s.window)?;
        let gate = check_actimes_settled(&[t], 0., s.stop, &metrics);
        let slew = t < s.busy_until
            || (0..s.drivers).any(|i| {
                let [start, end] = sim.circuit.driver(i).breakpoints();
                start <= sim.time && sim.time < end
            });
        let settled = !slew && gate.exit_code == 0;
        let drives = circuit
            .labels
            .iter()
            .zip(&circuit.drives)
            .map(|(label, bit)| format!(r#"{}:"{}""#, quoted(label), super::digit(bit.unwrap())))
            .collect::<Vec<_>>()
            .join(",");
        let mut real = String::new();
        for (label, value) in circuit
            .rnm
            .columns()
            .zip(circuit.rnm.values())
            .skip(s.real_senses)
        {
            if !real.is_empty() {
                real.push(',');
            }
            write!(real, "{}:{}", quoted(&label), json_number(Some(value?)))?;
        }
        let common = format!(
            r#""tick":{},"time_s":{t:e},"d2a":{{{drives}}},"d2a_real":{{{real}}},"settled":{settled},"settlement":{{"dv":{},"di":{},"equilibrium_distance":{},"g2_growth":{},"bridge_slewing":{slew}}}"#,
            tick.0,
            json_number(Some(metrics.dv)),
            json_number(Some(metrics.di)),
            json_number(Some(metrics.equilibrium_distance)),
            json_number(Some(metrics.g2_growth))
        );
        for (kind, sweep) in [("ac", &mut s.ac), ("stb", &mut s.stb)] {
            let Some(sweep) = sweep.as_mut().filter(|v| v.next() == Some(tick)) else {
                continue;
            };
            let mut diagnostic = None;
            let (exit, reason, data) = if !settled {
                (Exit::Inconclusive, "ACTIMES_UNSETTLED", "null".into())
            } else if kind == "ac" {
                (
                    Exit::Ok,
                    "PASS",
                    ac_table(sim, &sweep.frequencies, s.workers, &s.outputs)?,
                )
            } else {
                match stb_table(sim, &sweep.frequencies, s.workers, &s.probe) {
                    Ok((Some(true), data)) => (Exit::Ok, "PASS", data),
                    Ok((Some(false), data)) => (Exit::Fail, "STBTIMES_UNSTABLE", data),
                    Ok((None, data)) => {
                        diagnostic = Some(
                            "closed-loop poles or in-band unity-gain crossing unresolved".into(),
                        );
                        (Exit::Inconclusive, "STBTIMES_UNRESOLVED", data)
                    }
                    Err(e) => {
                        diagnostic = Some(e.to_string());
                        (Exit::Inconclusive, "STBTIMES_UNRESOLVED", "null".into())
                    }
                }
            };
            let probe = if kind == "stb" {
                format!(r#","probe":{}"#, quoted(&s.probe))
            } else {
                String::new()
            };
            sweep.results.push(format!(
                r#"{{{common}{probe},"status":"{}","reason_code":"{reason}","diagnostic":{},"{kind}":{data}}}"#,
                exit.status(true), diagnostic.as_deref().map_or("null".into(), quoted)
            ));
            if sweep.exit.merge(exit) != sweep.exit {
                sweep.exit = exit;
                sweep.reason = reason;
            }
            let name = if kind == "stb" { "stbtimes" } else { "actimes" };
            let mut check = Check::new(format!("{name}@{t:e}"), name, exit);
            check.t_s = Some(t);
            check.reason = Some(reason.into());
            if kind == "stb" {
                check.object = Some(s.probe.clone());
            }
            s.checks.push(check);
        }
        Ok(())
    }

    pub(super) fn report(self, checks: &mut Vec<Check>, out: &mut dyn Write) -> Result<()> {
        if self.next().is_some() {
            return Err("cosim ended before the requested snapshot boundary".into());
        }
        for (name, sweep) in [("actimes", self.ac), ("stbtimes", self.stb)] {
            let Some(sweep) = sweep else { continue };
            let data = format!(
                r#"{{"status":"{}","reason_code":"{}","t_stop_s":{:e},"snapshots":[{}]}}"#,
                sweep.exit.status(true),
                sweep.reason,
                self.stop,
                sweep.results.join(",")
            );
            if outcome::json() {
                outcome::field(name, data);
            } else {
                writeln!(out, "{name}={data}")?;
            }
        }
        checks.extend(self.checks);
        Ok(())
    }
}

fn ac_table(
    sim: &Simulator,
    frequencies: &[f64],
    workers: usize,
    outputs: &[(String, [Node; 2])],
) -> Result<String> {
    let mut columns = vec!["frequency".to_string()];
    for (name, _) in outputs {
        columns.extend([format!("mag({name})"), format!("phase_deg({name})")]);
    }
    // Project inside the worker, so a wide MNA vector isn't retained for
    // every frequency. This also handles explicit Spectre frequency grids.
    let rows = sim.circuit.map_ac_frequencies_at_state(
        frequencies,
        (sim.time, &sim.x),
        workers,
        &Backend::Auto,
        |point| {
            let mut row = format!("[{:e}", point.frequency_hz);
            for &(_, [p, n]) in outputs {
                let v = crate::probe_core::ac_difference(&point, (p, n));
                let mag = v.abs();
                if !mag.is_finite() {
                    return None;
                }
                write!(row, ",{mag:e},{:e}", v.im.atan2(v.re).to_degrees()).unwrap();
            }
            row.push(']');
            Some(row)
        },
    )?;
    let rows = rows
        .into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or("non-finite frozen AC response")?;
    Ok(format!(
        r#"{{"columns":[{}],"rows":[{}]}}"#,
        quoted_list(columns),
        rows.join(",")
    ))
}

fn stb_table(
    sim: &Simulator,
    frequencies: &[f64],
    workers: usize,
    probe: &str,
) -> Result<(Option<bool>, String)> {
    let r = sim
        .circuit
        .stb_sweep_at_state(frequencies, probe, (sim.time, &sim.x), workers)?;
    let columns = [
        "frequency_hz",
        "real(T)",
        "imag(T)",
        "magnitude",
        "phase_deg",
        "unity_gain_hz",
        "phase_margin_deg",
        "phase_crossing_hz",
        "gain_margin_db",
    ];
    let mut margins = [
        r.unity_gain_hz,
        r.phase_margin_deg,
        r.phase_crossing_hz,
        r.gain_margin_db,
    ];
    let mut data = format!(
        r#"{{"stable":{},"rhp_poles":{},"columns":[{}]"#,
        r.stable.map_or("null".into(), |b| b.to_string()),
        r.rhp_poles.map_or("null".into(), |n| n.to_string()),
        quoted_list(columns),
    );
    for (name, value) in columns[5..].iter().zip(margins) {
        write!(data, r#","{name}":{}"#, json_number(value))?;
    }
    data.push_str(r#","rows":["#);
    for (i, (point, phase)) in r.points.iter().zip(&r.phase_deg).enumerate() {
        if i != 0 {
            data.push(',');
        }
        let z = point.return_ratio;
        write!(
            data,
            "[{:e},{:e},{:e},{:e},{phase:e}",
            point.frequency_hz,
            z.re,
            z.im,
            z.abs()
        )?;
        // Match sim --stbtimes. Put each refined crossing on the first
        // sweep row at or to the right of that frequency.
        for [frequency, margin] in margins.as_chunks_mut::<2>().0 {
            if frequency.is_some_and(|hz| hz <= point.frequency_hz) {
                write!(
                    data,
                    ",{},{}",
                    json_number(frequency.take()),
                    json_number(margin.take())
                )?;
            } else {
                data.push_str(",null,null");
            }
        }
        data.push(']');
    }
    data.push_str("]}");
    Ok((r.stable, data))
}
