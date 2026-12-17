//! Lower extracted DSPF branches to named primitives for the adjoint solver.
use crate::{
    cards::split,
    rc::{DspfBranch, Network},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
    sync::Arc,
};
use zams_solve::{escape_spice_name, CircuitBuilder, Source, SourceLine, SpiceDeck, SpiceLine};

#[derive(Default)]
pub(crate) struct SensRc {
    // Spectre embeds the cards before the host namespace is available.
    // Give those primitives private names and bind public labels afterwards.
    pub lines: Vec<SpiceLine>,
    names: Vec<String>,
    shorts: Vec<(String, String)>,
    qualified: BTreeMap<String, String>,
}

impl SensRc {
    pub fn from_network(path: &Path, network: &mut Network) -> Option<Self> {
        let branches = network.take_dspf_branches()?;
        let file: Arc<Path> = path.into();
        let mut rc = Self::default();
        for branch in branches {
            match branch {
                // These are already solver paths, including escaped literal ports.
                DspfBranch::Short(p, n) => rc.shorts.push((p.into(), n.into())),
                DspfBranch::Named {
                    name,
                    line,
                    p,
                    n,
                    value,
                } => {
                    for terminal in [&p, &n] {
                        if let Some(path) = terminal.hierarchical_path {
                            rc.qualified
                                .entry(terminal.spice.to_owned())
                                .or_insert_with(|| path.to_owned());
                        }
                    }
                    let (p, n) = (p.spice, n.spice);
                    let kind = &name[..1];
                    rc.lines.push(SpiceLine {
                        text: format!("{kind}__zams_dspf_{line} {p} {n} {value:e}"),
                        source: Some(SourceLine {
                            file: file.clone(),
                            line,
                        }),
                    });
                    rc.names.push(name.to_ascii_lowercase());
                }
            }
        }
        Some(rc)
    }

    fn named_lines(
        &self,
        mut used: BTreeSet<String>,
    ) -> impl Iterator<Item = (&SpiceLine, String)> {
        // Reserve original names before assigning a suffix to a collision.
        let original = std::cell::LazyCell::new(|| self.names.iter().collect::<BTreeSet<_>>());
        self.lines.iter().zip(&self.names).map(move |(line, name)| {
            let mut candidate = name.clone();
            if !used.insert(candidate.clone()) {
                candidate = format!("{name}__dspf");
                let mut index = 2;
                while original.contains(&candidate) || !used.insert(candidate.clone()) {
                    candidate = format!("{name}__dspf_{index}");
                    index += 1;
                }
            }
            (line, candidate)
        })
    }

    pub fn append_to(&self, lines: &mut Vec<SpiceLine>) {
        // A subcircuit's R1 already has an instance prefix after elaboration.
        let mut depth = 0usize;
        let mut used = BTreeSet::new();
        for line in lines.iter() {
            let cmd = split(&line.text).0;
            if cmd.eq_ignore_ascii_case(".subckt") {
                depth += 1;
            } else if cmd.eq_ignore_ascii_case(".ends") {
                depth = depth.saturating_sub(1);
            } else if depth == 0 && cmd.starts_with(['R', 'r', 'C', 'c']) {
                used.insert(cmd.to_ascii_lowercase());
            }
        }
        lines.extend(self.named_lines(used).map(|(line, name)| SpiceLine {
            text: format!("{name} {}", split(&line.text).1),
            source: line.source.clone(),
        }));
    }

    pub fn spectre_aliases(&self, deck: &SpiceDeck, aliases: &mut BTreeMap<String, String>) {
        let used = deck
            .elements()
            .iter()
            .map(|e| &e.name)
            .chain(aliases.keys())
            .cloned()
            .collect();
        for (line, name) in self.named_lines(used) {
            aliases.insert(name, split(&line.text).0.to_ascii_lowercase());
        }
    }

    pub fn stamp_ties(&self, b: &mut CircuitBuilder) {
        for (p, n) in &self.shorts {
            // Prefer an existing hierarchical path, falling back to a
            // literal SPICE terminal when that's the only matching node.
            let p = b.probe_node(p).unwrap_or_else(|| b.node(p));
            let n = b.probe_node(n).unwrap_or_else(|| b.node(n));
            if p != n {
                b.voltage(p, n, Source::Dc(0.));
            }
        }
        // Only hierarchical terminals need a tie from the literal SPICE
        // card token to the corresponding internal voltage.
        for (spice, path) in &self.qualified {
            if let Some(target) = b.existing_node(path) {
                let literal = b.node(&escape_spice_name(spice));
                if target != literal {
                    b.voltage(literal, target, Source::Dc(0.));
                }
            }
        }
    }
}
