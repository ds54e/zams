//! Shared attribution keys and deterministic integration on the reported grid.
use super::{Flags, LoadedDeck, Result, Table};
use std::collections::BTreeMap;

pub(crate) fn validate(flags: &Flags) -> Result<()> {
    if let Some(mode) = flags.get("--group-by") {
        if !matches!(mode.as_str(), "instance" | "subckt" | "net") {
            return Err("--group-by requires instance, subckt or net".into());
        }
        if flags.contains_key("--top-k") {
            return Err("--group-by emits all groups; omit --top-k".into());
        }
        if flags.contains_key("--flicker") {
            return Err(crate::outcome::input(
                "--group-by unsupported for flicker PNoise",
            ));
        }
    }
    Ok(())
}

fn stitched_net(deck: &LoadedDeck, name: &str) -> Option<String> {
    let (parent, wire) = name.rsplit_once('.')?;
    let i = wire
        .strip_prefix("r__zams_parasitic_")?
        .parse::<usize>()
        .ok()?;
    // Noise contributors can use the printed spelling of a literal dotted
    // instance. Use the same canonical path as the instance-to-cell map.
    let (path, cell) = deck.instance_cells.get_key_value(parent).or_else(|| {
        let (path, _) = deck.element_name(name).ok()?.rsplit_once('.')?;
        deck.instance_cells.get_key_value(path)
    })?;
    let owners = deck.stitched.wires.get(cell)?;
    let (_, net) = owners[..owners.partition_point(|(start, _)| *start <= i)].last()?;
    Some(format!("{path}.{}", zams_solve::escape_spice_name(net)))
}

fn wire_index(deck: &LoadedDeck, name: &str) -> Option<usize> {
    let range = deck.rc_range.get()?;
    let crate::devices::NoiseStamp::Resistor(i) = crate::devices::NoiseStamp::parse(name)? else {
        return None;
    };
    range.contains(&i).then(|| i - range.start)
}

pub(super) fn wire_label(deck: &LoadedDeck, name: &str) -> Option<String> {
    let rc = deck.parasitics.as_ref()?;
    Some(rc.resistor_label(wire_index(deck, name)?))
}

pub(crate) fn key(deck: &LoadedDeck, mode: &str, name: &str) -> String {
    if mode == "instance" {
        if let Some(label) = wire_label(deck, name) {
            return label;
        }
    }
    if mode == "net" {
        if let Some(net) = stitched_net(deck, name) {
            return net;
        }
        let idx = wire_index(deck, name).or_else(|| {
            name.strip_prefix("parasitic.R")?
                .split_once('(')?
                .0
                .parse()
                .ok()
        });
        return idx
            .and_then(|i| deck.parasitics.as_ref()?.owner(i))
            .unwrap_or("(devices)")
            .into();
    }
    // An inline subckt's primary device shares its instance path, including
    // when the inline call is itself nested in a different master.
    let cell = |n: &str| {
        deck.instance_cells.get_key_value(n).or_else(|| {
            let (path, _) = n.rsplit_once('.')?;
            deck.instance_cells.get_key_value(path)
        })
    };
    // Rser and Rpar can be ordinary resistors. Only look through a parameter
    // suffix when the full name has no enclosing instance.
    let parent = cell(name).or_else(|| match name.rsplit_once('.')? {
        (owner, "rser" | "rpar") => cell(owner),
        _ => None,
    });
    if mode == "subckt" {
        parent
            .map(|(_, master)| deck.stitched.masters.get(master).unwrap_or(master).clone())
            .unwrap_or_else(|| "(top)".into())
    } else {
        parent.map_or(name, |(path, _)| path).into()
    }
}

#[derive(Default)]
pub(crate) struct Spectrum {
    points: Vec<Point>,
}
struct Point {
    hz: f64,
    base: String,
    total: f64,
    powers: BTreeMap<String, f64>,
}
impl Spectrum {
    pub(crate) fn add(
        &mut self,
        hz: f64,
        base: String,
        total: f64,
        groups: impl IntoIterator<Item = (String, f64)>,
    ) {
        let mut powers = BTreeMap::new();
        for (key, value) in groups {
            *powers.entry(key).or_insert(0.) += value;
        }

        self.points.push(Point {
            hz,
            base,
            total,
            powers,
        });
    }
    pub(crate) fn write(self, table: &mut Table, header: &str) -> Result<()> {
        table.columns(
            header
                .split(',')
                .chain(["rank", "group", "group_psd", "residual_psd"])
                .map(String::from),
        )?;
        let mut sorted: Vec<_> = self.points.iter().collect();
        sorted.sort_by(|a, b| a.hz.total_cmp(&b.hz));
        let mut integrated = BTreeMap::new();
        for (i, p) in sorted.iter().enumerate() {
            let span = if sorted.len() == 1 {
                1.
            } else {
                (sorted[(i + 1).min(sorted.len() - 1)].hz - sorted[i.saturating_sub(1)].hz) * 0.5
            };
            for (key, v) in &p.powers {
                *integrated.entry(key).or_insert(0.) += v * span;
            }
        }
        let mut order: Vec<_> = integrated.into_iter().collect();
        order.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(b.0)));
        if order.iter().any(|(_, v)| !v.is_finite()) {
            return Err("non-finite integrated group PSD".into());
        }
        let summary = order
            .iter()
            .take(20)
            .map(|(name, v)| {
                format!(
                    r#"{{"group":{},"integrated_psd":{v}}}"#,
                    crate::quoted(name)
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        table.groups = Some(format!("[{summary}]"));
        for p in &self.points {
            // Sum in file order so readers can reproduce the residual directly.
            let residual = p.total
                - order
                    .iter()
                    .map(|(key, _)| p.powers.get(*key).copied().unwrap_or_default())
                    .sum::<f64>();
            if order.is_empty() {
                let blank = table.missing();
                table.row(&format!("{},{blank},{blank},0,{}", p.base, residual));
            }
            for (i, (key, _)) in order.iter().enumerate() {
                let name = super::hb::quoted(key, table.json);
                let power = p.powers.get(*key).copied().unwrap_or_default();
                table.row(&format!("{},{},{name},{power},{}", p.base, i + 1, residual));
            }
        }
        Ok(())
    }
}
