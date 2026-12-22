//! The wire words retain their bits separately from the converted solver stamp.
use super::{
    islands::{self, Island},
    map::Source,
    EventLog, Map,
};
use crate::Result;
use std::fmt::Write;
use zams_api::{AmsDriverHandle, AmsSignalId, AmsValue, BoundaryChange, PhysTime};
use zams_solve::{AnalogSolverBridge, NortonPortId, NortonPublicationMode};

pub(super) struct Rnm {
    first: usize,
    udn_words: usize,
    senses: Vec<(String, Option<u64>)>,
    explicit_crossings: Vec<bool>,
    drives: Vec<(Source, Option<AmsValue>)>,
    words: Vec<(String, Option<u64>)>,
}

impl Rnm {
    pub fn build(
        map: &Map,
        groups: &mut [Island<'_>],
        first: usize,
    ) -> Result<(Self, Vec<(usize, NortonPortId)>)> {
        let mut ports = vec![];
        let mut senses = Vec::new();
        for sense in &map.a2d_real {
            let (i, node) = islands::observe(groups, &sense.node, sense.island.as_deref())?;
            let reference = match &sense.reference {
                Some(name) => islands::local_node(groups, i, name)?,
                None => zams_solve::GROUND,
            };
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
            senses.push((sense.port.clone(), None));
        }
        let mut drives = Vec::new();
        let mut words = Vec::new();
        for drive in &map.d2a_real {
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
            let id = groups[i].builder.norton_port_between_with_ramp(
                node,
                return_node,
                1.,
                f64::MAX,
                0.,
                drive.transition,
            )?;
            ports.push((i, id));
            drives.push((
                drive.source.clone(),
                drive.dc.map(|(g, j)| AmsValue::norton(g, j)),
            ));
            words.extend(drive.source.ports().map(|name| (name.clone(), None)));
        }
        Ok((
            Self {
                first,
                udn_words: 2 * map.udn,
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
                    let ports = source
                        .ports()
                        .map(String::as_str)
                        .collect::<Vec<_>>()
                        .join(", ");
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

fn norton(source: &Source, mut next: impl FnMut() -> Result<f64>) -> Result<AmsValue> {
    let (g, j) = match source {
        Source::Norton { .. } => (next()?, next()?),
        Source::Voltage { resistance, .. } => thevenin(next()?, *resistance)?,
        Source::Thevenin { .. } => thevenin(next()?, next()?)?,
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
