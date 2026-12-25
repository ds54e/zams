//! Per-trial thresholds come from elaborated deck parameters. The map still
//! owns all rail and port identities, including the island of a live supply.
use super::*;
use crate::cosim::{
    islands,
    map::{Snapshot, Transfer},
    width, Map,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::GROUND;

type Fields<'a> = BTreeMap<&'a str, f64>;

struct Settings<'a> {
    rail: &'a str,
    group: usize,
    local: &'a str,
    fields: Fields<'a>,
}

fn settings<'a>(map: &'a Map, groups: &'a [islands::Island]) -> Result<Vec<Settings<'a>>> {
    let mut params = groups
        .iter()
        .enumerate()
        .flat_map(|(i, g)| parameters(g.deck).map(move |(name, v)| (i, name, v)))
        .peekable();
    if params.peek().is_none() {
        return Ok(Vec::new());
    }
    let mut domains = Vec::new();
    let mut names = vec![BTreeMap::new(); groups.len()];
    for rail in &map.power_domains {
        let (group, local) =
            islands::address(groups.iter().map(|g| g.name), rail, None, |i, name| {
                Ok(groups[i].node(name)?.is_some())
            })?;
        if names[group]
            .insert(local.to_ascii_lowercase(), domains.len())
            .is_some()
        {
            return Err(format!("aliased power rail {rail}").into());
        }
        domains.push(Settings {
            rail,
            group,
            local,
            fields: Fields::new(),
        });
    }
    for (group, key, value) in params {
        // MAP rail and HDL port names can themselves contain "__". Match
        // the longest declared local rail, preserving the full reset name.
        let (index, field) = key
            .rmatch_indices('_')
            .find_map(|(i, _)| {
                let field = key[i..].strip_prefix("__")?;
                Some((*names[group].get(&key[..i])?, field))
            })
            .ok_or_else(|| {
                format!(
                    "missing MAP v4 power_domains binding for {PREFIX}{key} in island {:?}",
                    groups[group].name
                )
            })?;
        domains[index].fields.insert(field, value);
    }
    domains.retain(|d| !d.fields.is_empty());
    Ok(domains)
}

fn integer(name: &str, value: f64) -> Result<u64> {
    if value.fract() != 0. || !(0.0..(1_u64 << 53) as f64).contains(&value) {
        return Err(format!("{name} requires a nonnegative exact integer below 2^53").into());
    }
    Ok(value as u64)
}

fn slot(labels: &[String], name: &str) -> Result<usize> {
    let mut hits = labels
        .iter()
        .enumerate()
        .filter(|(_, s)| s.eq_ignore_ascii_case(name));
    match (hits.next(), hits.next()) {
        (Some((i, _)), None) => Ok(i),
        _ => Err(format!("missing or ambiguous scalar power port {name:?}").into()),
    }
}

pub(super) fn resets(fields: Fields, labels: &[String]) -> Result<Vec<Reset>> {
    let mut ordered = BTreeMap::new();
    for (key, value) in fields {
        let name = key
            .strip_prefix("por_")
            .ok_or_else(|| format!("unknown power setting {key}"))?;
        let i = slot(labels, name)?;
        let stage = integer(key, value.abs())?;
        let reset = Reset {
            name: labels[i].clone(),
            slot: i,
            active_high: value > 0.,
            releases: 0,
            last_release: None,
            fault: None,
        };
        if stage == 0 || ordered.insert(stage, reset).is_some() {
            return Err(
                "POR stages must be unique, starting at 1 (negative for active low)".into(),
            );
        }
    }
    if ordered.keys().copied().ne(1..=ordered.len() as u64) {
        return Err("POR stages must be consecutive from 1".into());
    }
    Ok(ordered.into_values().collect())
}

fn sky130(
    map: &Map,
    groups: &[islands::Island],
    labels: &[String],
    pads: &[(usize, Node)],
    group: usize,
    [dd, ss]: [Node; 2],
) -> Result<Canary> {
    let n = width(&map.d2a);
    let mut slots = [0; 5];
    for (i, pin) in PINS.iter().enumerate() {
        let s = slot(labels, pin)?;
        let node = if i % 2 == 0 { dd } else { ss };
        if s < n || s >= pads.len() - map.io.len() || labels[s] != *pin || pads[s] != (group, node)
        {
            return Err(format!(
                "SKY130 {pin} must be a scalar a2d on the {} rail",
                if node == dd { "power" } else { "return" }
            )
            .into());
        }
        let port = map
            .a2d
            .iter()
            .find(|p| p.name == *pin)
            .ok_or("missing SKY130 pin")?;
        if !matches!(port.electrical.transfer, Transfer::Direct) {
            return Err(format!("SKY130 {pin} cannot invert the live rail").into());
        }
        // Matching voltages do not prove a shared return. Check the actual
        // comparator reference, including an explicit differential override.
        let reference = match &port.differential {
            Some((name, ..)) => name,
            None if port.electrical.fixed_return == 0. => &port.electrical.rails_for(0)[1],
            None => return Err(format!("SKY130 {pin} has a fixed return offset").into()),
        };
        if islands::probe(groups, reference, Some(group))? != (group, ss) {
            return Err(format!("SKY130 {pin} must sense against the rail return").into());
        }
        slots[i] = s;
    }
    let probe = slot(labels, CANARY)?;
    if probe >= n - 2 * map.io.len() || labels[probe] != CANARY {
        return Err("SKY130 needs a scalar power_canary d2a output".into());
    }
    slots[4] = probe;
    Ok(Canary {
        slots,
        ..Default::default()
    })
}

impl Monitor {
    pub(in crate::cosim) fn bind(
        map: &Map,
        groups: &[islands::Island],
        labels: &[String],
        pads: &[(usize, Node)],
    ) -> Result<Self> {
        let mut monitor = Self::default();
        let mut bound = BTreeSet::new();
        let mut ports = BTreeSet::new();
        for Settings {
            rail,
            group,
            local,
            mut fields,
        } in settings(map, groups)?
        {
            let g = &groups[group];
            let dd = g
                .node(local)?
                .filter(|n| *n != GROUND && g.rails.contains(n))
                .ok_or_else(|| format!("unproven live supply {rail}"))?;
            if !bound.insert((group, dd)) {
                return Err(format!("aliased power rail {rail}").into());
            }
            let ss = match g.rail_returns.get(&dd) {
                None => GROUND,
                Some(nodes) if nodes.len() == 1 => *nodes.first().unwrap(),
                Some(_) => return Err(format!("ambiguous return for power rail {rail}").into()),
            };
            let pair = [dd, ss];
            let mut required = |key| {
                fields
                    .remove(key)
                    .ok_or_else(|| format!("power rail {rail} requires {key}"))
            };
            let v_off = required("v_off")?;
            let v_on = required("v_on")?;
            let v_rec = required("v_rec")?;
            let ramp_fs = integer("ramp_fs", fields.remove("ramp_fs").unwrap_or(0.))?;
            let t_min_dwell_fs = integer(
                "t_min_dwell_fs",
                fields.remove("t_min_dwell_fs").unwrap_or(0.),
            )?;
            let limit = fields
                .remove("max_brownouts")
                .map(|v| integer("max_brownouts", v))
                .transpose()?;
            let canary = match fields.remove("sky130") {
                None | Some(0.) => None,
                Some(1.) => {
                    let mut probe = sky130(map, groups, labels, pads, group, pair)?;
                    probe.off_x = match fields.remove("sky130_off_x") {
                        None | Some(0.) => false,
                        Some(1.) => true,
                        _ => return Err("sky130_off_x must be 0 or 1".into()),
                    };
                    Some(probe)
                }
                _ => return Err("sky130 must be 0 or 1".into()),
            };
            let resets = resets(fields, labels)?;
            if let Some(probe) = &canary {
                if resets.is_empty() {
                    return Err("SKY130 requires at least one monitored POR/reset port".into());
                }
                for slot in probe.slots {
                    if !ports.insert(slot) {
                        return Err(format!("conflicting power port {}", labels[slot]).into());
                    }
                }
            }
            for reset in &resets {
                if !ports.insert(reset.slot) {
                    return Err(format!("conflicting power port {}", reset.name).into());
                }
            }
            let cfg = PowerDomain {
                v_off,
                v_on,
                v_rec,
                ramp_fs,
                t_min_dwell_fs,
                por_release: resets.iter().map(|p| p.name.clone()).collect(),
                isolation: vec![],
            };
            let domain = Domain::new(rail.into(), group, pair, cfg, resets, canary, limit)?;
            monitor.domains.push(domain);
        }
        map.check_activity(monitor.active())?;
        Ok(monitor)
    }

    pub(in crate::cosim) fn bind_snapshots(
        &mut self,
        snapshots: &[Snapshot],
        readings: &[Vec<Reading>],
    ) -> Result<()> {
        if !self.active() || snapshots.is_empty() {
            return Ok(());
        }
        let mut rails = self
            .domains
            .iter_mut()
            .map(|d| ((d.group, d.pair), d))
            .collect::<BTreeMap<_, _>>();
        for &Snapshot {
            group,
            reading,
            time_s,
        } in snapshots
        {
            let m = readings[group]
                .get(reading)
                .ok_or("missing snapshot measurement")?;
            let pair = m
                .probe_pairs()
                .next()
                .ok_or("missing snapshot voltage binding")?;
            let Some(d) = rails.get_mut(&(group, pair)) else {
                continue;
            };
            let at = Tick::Fs1.decimal_tick(time_s).ok_or_else(|| {
                format!("power snapshot {} requires whole femtoseconds", m.name())
            })?;
            // Aliases such as v(dd) and v(dd,0) are one physical sample.
            if d.snapshots.back().is_none_or(|&(t, _)| t != at) {
                d.snapshots.push_back((at, reading));
            }
        }
        Ok(())
    }
}
