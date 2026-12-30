//! The wire words retain their bits separately from the converted solver stamp.
use super::{
    islands::{self, Island},
    map::Source,
    EventLog, Map,
};
use crate::Result;
use std::{collections::BTreeMap, fmt::Write};
use zams_api::{AmsDriverHandle, AmsSignalId, AmsValue, BoundaryChange, PhysTime};
use zams_solve::{AnalogSolverBridge, Node, NortonPortId, NortonPublicationMode};

pub(super) type Receivers<'a> = BTreeMap<(usize, Node), Vec<&'a str>>;

#[derive(Clone)]
enum Stamp {
    Ordinary(Source),
    Rail,
    Absolute { cap: f64 },
}
#[derive(Clone, Default)]
struct Feedback {
    reads_voltage: bool,
    last: Option<(u64, u64, [u64; 4])>,
    older: Option<(u64, u64, [u64; 4])>,
    repeats: u64,
}
#[derive(Clone)]
pub(super) struct Rnm {
    pub meters: Vec<super::drift::Meter>,
    feedback: Vec<(usize, usize, Feedback)>,
    first: usize,
    udn_words: usize,
    senses: Vec<(String, Option<u64>)>,
    explicit_crossings: Vec<bool>,
    drives: Vec<(Stamp, Option<AmsValue>)>,
    words: Vec<(String, Option<u64>)>,
}

impl Rnm {
    pub fn build<'a>(
        map: &'a Map,
        groups: &mut [Island<'_>],
        first: usize,
        mut receivers: Receivers<'a>,
    ) -> Result<(Self, Vec<(usize, NortonPortId)>)> {
        for name in map.rnm_drift.keys() {
            if !map.a2d_real.iter().any(|s| &s.port == name) {
                return Err(format!("unknown rnm_drift receiver {name}").into());
            }
        }
        let mut meters = vec![];
        let mut ports = vec![];
        let mut senses = Vec::new();
        let first_udn_sense = map.a2d_real.len() - map.udn;
        for (index, sense) in map.a2d_real.iter().enumerate() {
            let (i, node) = islands::observe(groups, &sense.node, sense.island.as_deref())?;
            let reference = match &sense.reference {
                Some(name) => islands::local_node(groups, i, name)?,
                None => zams_solve::GROUND,
            };
            // Explicit a2d_real and io_real receivers precede the implicit
            // UDN host publications, which exist even for open-loop drivers.
            if index < first_udn_sense {
                for terminal in [node, reference] {
                    receivers
                        .entry((i, terminal))
                        .or_default()
                        .push(&sense.port);
                }
            }
            // An undriven unit-g_pub port publishes j_pub = V(pad) - V(ref),
            // including when a separate io_real driver supplies terminal current.
            let builder = &mut groups[i].builder;
            let id = builder.norton_port(node, 1., sense.delta_abs, sense.delta_rel)?;
            builder.set_norton_observer(
                id,
                reference,
                sense.levels.clone(),
                sense.direction,
                sense.slope,
            )?;
            ports.push((i, id));
            meters.push(super::drift::Meter::new(
                i,
                first + index,
                [node, reference],
                sense,
                map.rnm_drift.get(&sense.port).copied(),
            ));
            senses.push((sense.port.clone(), None));
        }
        let mut drives = Vec::new();
        let mut words = Vec::new();
        let mut feedback = vec![];
        let first_udn = map.d2a_real.len() - map.udn;
        for (drive_index, drive) in map.d2a_real.iter().enumerate() {
            // Output-only pins have no voltage observer or crossing deadline.
            let (i, node) = islands::observe(groups, &drive.node, drive.island.as_deref())?;
            if let Some(expected) = &drive.ie_owner {
                if groups[i].name != expected {
                    return Err(format!(
                        "analog node {:?} resolved to island {:?}, but its IE card was bound to island {expected:?}",
                        drive.node, groups[i].name
                    )
                    .into());
                }
            }
            if groups[i].rails.contains(&node) {
                return Err("d2a_real cannot drive ground or a supply rail".into());
            }
            let return_node = match &drive.return_node {
                Some(name) => islands::local_node(groups, i, name)?,
                None => zams_solve::GROUND,
            };
            if let Source::Ee {
                vdd,
                reads_pad_voltage,
                passive_receivers,
                cap,
                ..
            } = &drive.source
            {
                if drive.dc.is_some() {
                    return Err("EEnet requires the initial drive from SV".into());
                }
                let dd = match vdd {
                    Some(name) => islands::local_node(groups, i, name)?,
                    None => return_node,
                };
                if dd == node || (vdd.is_some() && dd == return_node) {
                    return Err("invalid EEnet rails".into());
                }
                feedback.push((
                    first_udn_sense + drive_index - first_udn,
                    words.len(),
                    Feedback {
                        // Every receiver on this node closes the loop unless
                        // the SV scan proved its entire fanout passive.
                        reads_voltage: *reads_pad_voltage
                            || receivers.get(&(i, node)).is_some_and(|ports| {
                                ports.iter().any(|&port| !passive_receivers.contains(port))
                            }),
                        ..Feedback::default()
                    },
                ));
                for (rail, down) in [(dd, false), (return_node, true)] {
                    let id = groups[i].builder.norton_port_between_with_ramp(
                        node,
                        rail,
                        1.,
                        f64::MAX,
                        0.,
                        drive.transition,
                    )?;
                    // The permanent pad capacitance remains tied to VSS
                    // even when an absolute source is driving the pad.
                    if down {
                        groups[i].builder.norton_capacitance(id, *cap)?;
                    }
                    ports.push((i, id));
                    drives.push((Stamp::Rail, None));
                }
            }
            let id = groups[i].builder.norton_port_between_with_ramp(
                node,
                // Only the rail stamps above are supply-relative. The
                // resolved EEnet G/J pair is an absolute source.
                if matches!(drive.source, Source::Ee { .. }) {
                    zams_solve::GROUND
                } else {
                    return_node
                },
                1.,
                f64::MAX,
                0.,
                drive.transition,
            )?;
            ports.push((i, id));
            drives.push((
                if let Source::Ee { cap, .. } = drive.source {
                    Stamp::Absolute { cap }
                } else {
                    Stamp::Ordinary(drive.source.clone())
                },
                drive.dc.map(|(g, j)| AmsValue::norton(g, j)),
            ));
            words.extend(drive.source.ports().map(|name| (name.clone(), None)));
        }
        Ok((
            Self {
                first,
                meters,
                feedback,
                udn_words: map.d2a_real[first_udn..]
                    .iter()
                    .flat_map(|d| d.source.ports())
                    .count(),
                senses,
                explicit_crossings: map
                    .a2d_real
                    .iter()
                    .map(|s| !s.levels.is_empty() || s.slope.is_some())
                    .collect(),
                drives,
                words,
            },
            ports,
        ))
    }

    pub fn bind(
        &self,
        solver: &mut AnalogSolverBridge,
        ports: Vec<(usize, NortonPortId)>,
    ) -> Result<()> {
        for (i, (group, port)) in ports.into_iter().enumerate() {
            let index = self.first + i;
            let driver = AmsDriverHandle {
                net: AmsSignalId(index),
                ordinal: 0,
            };
            let mode = if i < self.senses.len() {
                NortonPublicationMode::Bidirectional
            } else {
                NortonPublicationMode::DriveOnly
            };
            solver.bind_norton_port_with_mode(group, index.try_into()?, port, driver, mode)?;
        }
        Ok(())
    }

    pub fn latch_drift(&mut self, seal: Option<bool>) {
        for (m, (_, bits)) in self.meters.iter_mut().zip(&self.senses) {
            if let Some(bits) = bits {
                let v = f64::from_bits(*bits);
                if let Some(first) = seal {
                    m.seal(v, first);
                } else {
                    m.reply(v);
                }
            }
        }
    }

    pub fn columns(&self) -> impl Iterator<Item = String> + '_ {
        self.senses
            .iter()
            .chain(&self.words)
            .map(|(name, _)| format!("r({name})"))
    }

    pub fn values(&self) -> impl Iterator<Item = Result<f64>> + '_ {
        self.senses
            .iter()
            .chain(&self.words)
            .map(|(_, bits)| Ok(f64::from_bits(bits.ok_or("uninitialized RNM word")?)))
    }

    pub fn observe(
        &mut self,
        slot: usize,
        value: f64,
        at: PhysTime,
        log: &mut EventLog,
    ) -> Result<()> {
        let (name, previous) = self
            .senses
            .get_mut(slot - self.first)
            .ok_or("unexpected Norton publication")?;
        let bits = value.to_bits();
        // Two distinct crossings of a single level can have identical wire words.
        if self.explicit_crossings[slot - self.first] {
            *previous = Some(bits);
            log.write(at, "a2d_real", name, format_args!("{bits:016x}"))
        } else {
            record_word(name, previous, bits, at, "a2d_real", log)
        }
    }

    // Only count sealed, adjacent, exact two-cycles. Converging regulators
    // can change their drive on every delivery without repeating a state.
    pub fn check_feedback(&mut self, tick: u64, gap: u64) -> Result<bool> {
        let mut causal = false;
        for (sense, word, watch) in &mut self.feedback {
            // The host publishes V even for an open-loop driver. Keep its
            // checkpoint slot, but never count its data edges as feedback.
            if !watch.reads_voltage {
                continue;
            }
            let Some(bits) = self.senses[*sense].1 else {
                continue;
            };
            let drive = std::array::from_fn(|i| self.words[*word + i].1.unwrap_or_default());
            let changed = watch.last.is_some_and(|(last, v, d)| {
                tick > last && tick - last <= gap && v != bits && d != drive
            });
            causal |= changed;
            let repeat = changed && watch.older.is_some_and(|(_, v, d)| v == bits && d == drive);
            watch.repeats = if repeat { watch.repeats + 1 } else { 0 };
            if watch.repeats >= 32 {
                let name = &self.senses[*sense].0;
                let last = f64::from_bits(watch.last.unwrap().1);
                let value = f64::from_bits(bits);
                return Err(format!(
                    "COSIM-OSC: EEnet {name} repeats a two-cycle at tick {tick}\ntime=tick {tick} delta_iterations=0 oscillating_pins=[{name}] recent=[{name}={last},{value}] x_toggle=false"
                )
                .into());
            }
            watch.older = watch.last;
            watch.last = Some((tick, bits, drive));
        }
        Ok(causal)
    }

    pub fn reply(&self, frame: &mut String) -> Result<()> {
        for (_, bits) in &self.senses {
            write!(frame, " {:016x}", bits.ok_or("uninitialized RNM sense")?)?;
        }
        Ok(())
    }

    pub fn drive<'a>(
        &mut self,
        fields: &mut impl Iterator<Item = &'a str>,
        at: PhysTime,
        log: &mut EventLog,
        changes: &mut Vec<BoundaryChange>,
    ) -> Result<()> {
        let first_frame = self.words.first().is_some_and(|(_, bits)| bits.is_none());
        let mut words = self.words.iter_mut();
        let mut next = || -> Result<f64> {
            let s = fields.next().ok_or("missing d2a_real word")?;
            let bits = hex64(s)?;
            let value = f64::from_bits(bits);
            if !value.is_finite() {
                if words.len() <= self.udn_words {
                    let name = &words.next().unwrap().0;
                    return Err(format!("COSIM-UDN-DRIVER: {name}: invalid enable, resistance, nonfinite contribution or missing/duplicate host").into());
                }
                return Err("nonfinite d2a_real word".into());
            }
            let (name, previous) = words.next().unwrap();
            record_word(name, previous, bits, at, "d2a_real", log)?;
            Ok(value)
        };
        for (i, (source, last)) in self.drives.iter_mut().enumerate() {
            let value = norton(source, &mut next)?;
            if last.as_ref() != Some(&value) {
                // At tick zero a saved stamp came from the map and is already
                // active. Compare electrically, preserving the wire bits above.
                if let Some(dc) = last.as_ref().filter(|_| first_frame && at == PhysTime(0)) {
                    if dc_matches(dc, &value) {
                        // Keep the exact DUT word for subsequent changes and
                        // checkpoint validation. The DC stamp is already active.
                        *last = Some(value);
                        continue;
                    }
                    let ports = match source {
                        Stamp::Ordinary(s) => s.ports().cloned().collect::<Vec<_>>().join(", "),
                        _ => "EEnet".into(),
                    };
                    return Err(format!(
                        "COSIM-DC-MISMATCH: {ports} at 0 ps: declared {dc:?}, DUT {value:?}"
                    )
                    .into());
                }
                *last = Some(value.clone());
                changes.push(BoundaryChange {
                    slot: (self.first + self.senses.len() + i).try_into()?,
                    value,
                    strength: vec![],
                    forced_bits: vec![],
                });
            }
        }
        Ok(())
    }
}

fn dc_matches(declared: &AmsValue, actual: &AmsValue) -> bool {
    let (AmsValue::Norton { g, j }, AmsValue::Norton { g: dg, j: dj }) = (declared, actual) else {
        return false;
    };
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-15 + 1e-12 * a.abs().max(b.abs());
    near(*g, *dg) && near(*j, *dj)
}

fn norton(source: &Stamp, mut next: impl FnMut() -> Result<f64>) -> Result<AmsValue> {
    let (g, j) = match source {
        Stamp::Rail => (next()?, 0.),
        Stamp::Absolute { cap } => {
            let pair = (next()?, next()?);
            if next()?.to_bits() != cap.to_bits() {
                return Err("COSIM-EE-CAP: runtime capacitance changed".into());
            }
            pair
        }
        Stamp::Ordinary(Source::Ee { .. }) => unreachable!(),
        Stamp::Ordinary(Source::Norton { .. }) => (next()?, next()?),
        Stamp::Ordinary(Source::Voltage { resistance, .. }) => thevenin(next()?, *resistance)?,
        Stamp::Ordinary(Source::Thevenin { .. }) => thevenin(next()?, next()?)?,
    };
    if g < 0. || !g.is_finite() || !j.is_finite() {
        return Err("invalid d2a_real Norton conductance or current".into());
    }
    Ok(AmsValue::norton(g, j))
}

fn thevenin(v: f64, r: f64) -> Result<(f64, f64)> {
    if (v, r) == (0., 0.) {
        return Ok((0., 0.));
    }
    if r <= 0. {
        return Err("d2a_real requires positive resistance or (0, 0) release".into());
    }
    Ok((r.recip(), v / r))
}

pub(crate) fn hex64(s: &str) -> Result<u64> {
    if s.len() != 16 || !s.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("expected exactly 16 hexadecimal digits for RNM word".into());
    }
    Ok(u64::from_str_radix(s, 16)?)
}

fn record_word(
    name: &str,
    previous: &mut Option<u64>,
    bits: u64,
    at: PhysTime,
    direction: &str,
    log: &mut EventLog,
) -> Result<()> {
    if previous.replace(bits) != Some(bits) {
        log.write(at, direction, name, format_args!("{bits:016x}"))?;
    }
    Ok(())
}

impl Rnm {
    pub(super) fn save_latches(&self, out: &mut Vec<u8>) -> Result<()> {
        for (_, _, f) in &self.feedback {
            for p in [f.older, f.last] {
                let (t, v, d) = p.unwrap_or((u64::MAX, 0, [0; 4]));
                out.extend(t.to_le_bytes());
                out.extend(v.to_le_bytes());
                for x in d {
                    out.extend(x.to_le_bytes());
                }
            }
            out.extend(f.repeats.to_le_bytes());
        }
        for (_, word) in self.senses.iter().chain(&self.words) {
            out.extend(word.ok_or("uninitialized RNM word")?.to_le_bytes());
        }
        for (_, value) in &self.drives {
            let Some(AmsValue::Norton { g, j }) = value else {
                return Err("uninitialized Norton drive".into());
            };
            out.extend(g.to_le_bytes());
            out.extend(j.to_le_bytes());
        }
        Ok(())
    }

    pub(super) fn restore_latches<'a>(
        &mut self,
        input: &mut impl std::io::Read,
        fields: impl Iterator<Item = &'a str>,
    ) -> Result<()> {
        use super::checkpoint::word;
        for (_, _, f) in &mut self.feedback {
            for p in [&mut f.older, &mut f.last] {
                let (t, v) = (word(input)?, word(input)?);
                let mut d = [0; 4];
                for x in &mut d {
                    *x = word(input)?;
                }
                *p = (t != u64::MAX).then_some((t, v, d));
            }
            f.repeats = word(input)?;
        }
        for (_, bits) in self.senses.iter_mut().chain(&mut self.words) {
            let raw = word(input)?;
            if !f64::from_bits(raw).is_finite() {
                return Err("nonfinite checkpoint RNM word".into());
            }
            *bits = Some(raw);
        }
        let mut fields = fields;
        for (_, bits) in &self.words {
            if Some(hex64(fields.next().ok_or("missing checkpoint RNM word")?)?) != *bits {
                return Err("checkpoint RNM word differs from final DRIVE".into());
            }
        }
        if fields.next().is_some() {
            return Err("extra checkpoint DRIVE fields".into());
        }
        let mut words = self
            .words
            .iter()
            .map(|(_, bits)| f64::from_bits(bits.unwrap()));
        for (source, value) in &mut self.drives {
            let g = f64::from_bits(word(input)?);
            let j = f64::from_bits(word(input)?);
            if !g.is_finite() || g < 0. || !j.is_finite() {
                return Err("invalid checkpoint Norton drive".into());
            }
            let saved = AmsValue::norton(g, j);
            if saved
                != norton(source, || {
                    words.next().ok_or_else(|| "missing RNM word".into())
                })?
            {
                return Err("checkpoint Norton drive differs from final DRIVE".into());
            }
            *value = Some(saved);
        }
        Ok(())
    }
}
