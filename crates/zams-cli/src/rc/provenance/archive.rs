//! Self-contained TICER replay records in DSPF comments. Store the original
//! edge list and pivot inputs once, never a dense output-by-input Jacobian.
//! The source path is display metadata only. Never open a file from a record.
use super::{Network, ParasiticProvenance, WireMap};
use crate::Result;
use std::{collections::HashMap, io::Write, path::Path};
use zams_solve::ticer::{self, Branch, Pullback};

pub(super) struct Stage {
    input: WireMap,
    tape: Pullback,
    // Output DSPF card order -> pair of input graph IDs.
    pub(super) pairs: Vec<(u32, u32)>,
    eliminated: usize,
}

// Keep whitespace, escapes and comment delimiters out of DSPF fields.
fn encode(s: &str) -> String {
    use std::fmt::Write;
    let mut field = String::new();
    for b in s.bytes() {
        write!(field, "{b:02x}").unwrap();
    }
    if field.is_empty() {
        field.push('-');
    }
    field
}
fn decode(s: &str) -> Result<String> {
    if s == "-" {
        return Ok(String::new());
    }
    if !s.is_ascii() || !s.len().is_multiple_of(2) {
        return Err("invalid wire label".into());
    }
    Ok(String::from_utf8(
        (0..s.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&s[i..i + 2], 16))
            .collect::<std::result::Result<_, _>>()?,
    )?)
}

impl WireMap {
    // Re-exporting the same graph must keep the original archive byte
    // identical. Card order may differ from branch order after grouping.
    fn unchanged(&self, net: &Network) -> bool {
        !self.archive.is_empty()
            && self.records.len() == net.branch_count()
            && self.records.iter().all(|p| {
                let (prefix, branches) = if p.kind == "R" {
                    ("R__zams_parasitic_", &net.resistors)
                } else {
                    ("C__zams_parasitic_", &net.capacitors)
                };
                p.segment_id
                    .strip_prefix(prefix)
                    .and_then(|s| s.parse::<usize>().ok())
                    .and_then(|index| branches.get(index))
                    .is_some_and(|&(i, j, v)| {
                        v == p.nominal_value && (p.endpoints == (i, j) || p.endpoints == (j, i))
                    })
            })
    }

    pub(in crate::rc) fn write_archive(
        &self,
        out: &mut impl Write,
        net: &Network,
        fixed: &[u32],
        fmax: f64,
        rtol: f64,
    ) -> Result<()> {
        if !self.unchanged(net) && self.records.iter().any(|r| r.nominal_value > 0.) {
            let nodes = net.names.len();
            let ground = net.names.get("0").copied();
            // A subcircuit consisting entirely of formals can be exported
            // unchanged under different paths and with a relocated GROUND_NET.
            // Cite its own branch cards in that case. Reductions that merge
            // branches or eliminate nodes retain the original source locations.
            let local = self.archive.is_empty()
                && fixed.len() == nodes
                && net.formal_ports.as_ref().is_some_and(|ports| {
                    ports.len() == nodes
                        && net
                            .dspf_ground
                            .as_ref()
                            .is_some_and(|g| net.names.get(g).is_some_and(|id| ports.contains(id)))
                })
                && self.records.len() == net.branch_count();
            // v2 adds a sparse table of measured sites and the pre-alias
            // terminal IDs. Keep coordinate-free v1 exports byte identical.
            let located = !self.coordinates.is_empty();
            let version = if located { "v2" } else { "v1" };
            write!(
                out,
                "*%wire {version} {nodes} {} {fmax:e} {rtol:e} {} {} {}",
                ground.unwrap_or(u32::MAX),
                fixed.len(),
                self.records.len(),
                encode(if local { "" } else { &self.file })
            )?;
            if located {
                write!(out, " {}", self.coordinates.len())?;
            }
            writeln!(out)?;
            for (id, [x, y]) in &self.coordinates {
                let name = encode(net.names.name(*id));
                writeln!(out, "*%wire {id} {name} {x:e} {y:e}")?;
            }
            for id in fixed {
                writeln!(out, "*%wire {id}")?;
            }
            for p in &self.records {
                write!(
                    out,
                    "*%wire {} {} {} {:e} {} {} {} {} {}",
                    p.kind,
                    p.endpoints.0,
                    p.endpoints.1,
                    p.nominal_value,
                    if local { 0 } else { p.line },
                    encode(&p.segment_id),
                    encode(&p.net_name),
                    encode(&p.layer),
                    encode(p.aggressor_net.as_deref().unwrap_or(""))
                )?;
                if located {
                    write!(
                        out,
                        " {} {} {}",
                        p.source_nodes.0, p.source_nodes.1, p.aggressor_first
                    )?;
                }
                writeln!(out)?;
            }
        }
        // Newest stage first so a second reduction composes with the first.
        for line in self.archive.lines() {
            writeln!(out, "*%wire {line}")?;
        }
        Ok(())
    }

    pub(in crate::rc) fn restore(&mut self, net: &Network) -> Result<()> {
        let archive = std::mem::take(&mut self.archive);
        let mut lines = archive.lines();
        while let Some(header) = lines.next() {
            let fields: Vec<_> = header.split_whitespace().collect();
            let [version, n, ground, hz, tol, ports, count, path, ref extra @ ..] = fields[..]
            else {
                return Err("bad wire header".into());
            };
            let points = match (version, extra) {
                ("v1", []) => 0,
                ("v2", [n]) => n.parse::<usize>()?,
                _ => return Err("bad wire header".into()),
            };
            let nodes: usize = n.parse()?;
            if nodes > ticer::MAX_RECORDS {
                return Err("wire graph exceeds TICER budget".into());
            }
            let ground: u32 = ground.parse()?;
            let ground = (ground != u32::MAX).then_some(ground);
            let file = decode(path)?;
            let mut input =
                WireMap::new(Path::new(if file.is_empty() { &self.file } else { &file }));
            for _ in 0..points {
                let mut fields = lines
                    .next()
                    .ok_or("missing wire coordinates")?
                    .split_whitespace();
                let node: u32 = fields.next().ok_or("missing coordinate node")?.parse()?;
                let name = decode(fields.next().ok_or("missing coordinate name")?)?;
                let xy = super::super::spef_xy(fields)?;
                if node as usize >= nodes || input.coordinates.insert(node, xy).is_some() {
                    return Err("invalid wire coordinate node".into());
                }
                // Surviving ports can have different IDs after DSPF grouping.
                if let Some(&id) = net.names.get(&name) {
                    self.coordinates.insert(id, xy);
                }
            }
            let mut fixed = Vec::new();
            for _ in 0..ports.parse::<usize>()? {
                fixed.push(lines.next().ok_or("missing port")?.parse()?);
            }
            let mut edges = Vec::new();
            for _ in 0..count.parse::<usize>()? {
                let fields: Vec<_> = lines
                    .next()
                    .ok_or("missing wire")?
                    .split_whitespace()
                    .collect();
                let [kind, i, j, value, line, segment, net, layer, other, ref extra @ ..] =
                    fields[..]
                else {
                    return Err("bad wire record".into());
                };
                let (i, j) = (i.parse::<u32>()?, j.parse::<u32>()?);
                let (source_nodes, aggressor_first) = match (version, extra) {
                    ("v1", []) => ((i, j), false),
                    ("v2", [a, b, first]) => {
                        ((a.parse::<u32>()?, b.parse::<u32>()?), first.parse()?)
                    }
                    _ => return Err("bad wire record".into()),
                };
                let value = value.parse::<f64>()?;
                if i.max(j).max(source_nodes.0).max(source_nodes.1) as usize >= nodes
                    || !value.is_finite()
                    || value < 0.
                {
                    return Err("invalid wire endpoints or nominal".into());
                }
                let kind = match kind {
                    "R" => "R",
                    "C_gnd" => "C_gnd",
                    "C_cc" => "C_cc",
                    _ => return Err("unknown wire kind".into()),
                };
                input.records.push(ParasiticProvenance {
                    kind,
                    endpoints: (i, j),
                    source_nodes,
                    aggressor_first,
                    nominal_value: value,
                    line: line.parse()?,
                    segment_id: decode(segment)?,
                    net_name: decode(net)?,
                    layer: decode(layer)?,
                    explicit_layer: false,
                    width_m: None,
                    length_m: None,
                    aggressor_net: (other != "-").then(|| decode(other)).transpose()?,
                });
                if value > 0. {
                    let b = if kind == "R" {
                        Branch {
                            g: value.recip(),
                            c: 0.,
                        }
                    } else {
                        Branch { g: 0., c: value }
                    };
                    edges.push((i, j, b));
                }
            }
            super::super::reduction::merge_parallel(&mut edges);
            let (result, tape) = ticer::reduce_with_pullback(
                nodes,
                &edges,
                &fixed,
                ground,
                hz.parse()?,
                tol.parse()?,
                1,
            )?;
            // Grouping by net can permute the output cards. Validate the
            // complete label/value set before accepting a replay.
            let mut slots = HashMap::new();
            let mut counts = [0usize; 2];
            for (i, j, b) in result.edges {
                for (idx, kind, value) in [(0, "R", b.g.recip()), (1, "C", b.c)] {
                    if value > 0. && value.is_finite() {
                        slots.insert(
                            format!("{kind}__zams_parasitic_{}", counts[idx]),
                            ((i, j), value),
                        );
                        counts[idx] += 1;
                    }
                }
            }
            let mut pairs = Vec::new();
            for p in &self.original().records {
                let (pair, value) = slots
                    .remove(&p.segment_id)
                    .ok_or("reduced branch name changed")?;
                if p.nominal_value.to_bits().abs_diff(value.to_bits()) > 1 {
                    return Err("reduced branch nominal changed".into());
                }
                pairs.push(pair);
            }
            if !slots.is_empty() {
                return Err("missing reduced branch".into());
            }
            if file.is_empty() {
                // A portable archive has one output card per original segment.
                // Match by graph IDs, since grouping may reorder or flip cards.
                let key = |kind: &str, (i, j): (u32, u32)| (kind == "R", i.min(j), i.max(j));
                let mut locations: HashMap<_, _> = self
                    .original()
                    .records
                    .iter()
                    .zip(&pairs)
                    .map(|(p, &pair)| (key(p.kind, pair), p.line))
                    .collect();
                for p in &mut input.records {
                    p.line = locations
                        .remove(&key(p.kind, p.endpoints))
                        .ok_or("missing local wire card")?;
                }
            }
            self.history.push(std::sync::Arc::new(Stage {
                input,
                tape,
                pairs,
                eliminated: result.eliminated,
            }));
        }
        Ok(())
    }

    pub(crate) fn original(&self) -> &Self {
        self.history.last().map_or(self, |s| &s.input)
    }

    pub(crate) fn archived_eliminations(&self) -> usize {
        self.history.iter().map(|s| s.eliminated).sum()
    }

    pub(crate) fn pullback(&self, mut values: Vec<Branch>) -> Vec<Branch> {
        let apply = |tape: &Pullback, pairs: &[(u32, u32)], input: &Self, values: &[Branch]| {
            let d = tape.reverse(pairs.iter().zip(values).map(|(&(i, j), &v)| (i, j, v)));
            input
                .records
                .iter()
                .map(|p| d.get(p.endpoints.0, p.endpoints.1))
                .collect()
        };
        if let Some((tape, pairs)) = &self.reduction {
            values = apply(tape, pairs, self, &values);
        }
        for (d, m) in values.iter_mut().zip(&self.multipliers) {
            d.g *= m;
            d.c *= m;
        }
        for stage in &self.history {
            values = apply(&stage.tape, &stage.pairs, &stage.input, &values);
        }
        values
    }
}
