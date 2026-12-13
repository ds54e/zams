//! Bind extraction terminals while the deck still has per-instance connections.
//! Rewriting a subcircuit call leaves other calls to the same cell independent.
use super::Network;
use crate::{
    cards::split,
    devices::{laplace, poly, table},
    front::header,
    Result,
};
use std::collections::BTreeMap;
use zams_solve::SpiceLine;

pub(super) struct Pin {
    pub node: u32,
    pub instance: String,
    pub terminal: String,
    pub net: String,
}

pub(crate) struct PinBindings<'a> {
    names: Vec<&'a str>,
    pins: BTreeMap<&'a str, Vec<&'a Pin>>,
}

impl Network {
    // A coupling can reference a lumped pin before its *D_NET has appeared.
    // Rewrite endpoints only after matching mirrored SPEF coupling records.
    pub(super) fn resolve_aliases(&mut self, spef: bool) {
        if self.aliases.is_empty() {
            return;
        }
        let canonical = |id| self.aliases.get(&id).copied().unwrap_or(id);
        for pin in &mut self.pins {
            pin.node = canonical(pin.node);
        }
        self.ports = self.ports.iter().copied().map(canonical).collect();
        for port in self.formal_ports.iter_mut().flatten() {
            *port = canonical(*port);
        }
        self.capacitors.retain_mut(|(p, n, _)| {
            let was_self = p == n;
            *p = canonical(*p);
            *n = canonical(*n);
            !spef || was_self || p != n
        });
        if !spef {
            for (p, n, _) in &mut self.resistors {
                *p = canonical(*p);
                *n = canonical(*n);
            }
        }
    }

    pub(super) fn map_pin_names(&mut self) -> Result<()> {
        if self.pins.is_empty() {
            return Ok(());
        }
        let mut bound = vec![false; self.names.len()];
        for pin in &self.pins {
            bound[pin.node as usize] = true;
        }
        // Escaping is injective among bound pins. A collision can only
        // involve an unrelated, already qualified extraction identifier.
        for (raw, &id) in &self.names {
            if !bound[id as usize] {
                continue;
            }
            if let std::borrow::Cow::Owned(name) = zams_solve::escape_spice_name(raw) {
                if self.names.get(&name).is_some_and(|&i| !bound[i as usize]) {
                    return Err(format!("ambiguous extraction nodes {raw} and {name}").into());
                }
                self.escaped_pins.insert(id, name);
            }
        }
        Ok(())
    }

    pub(crate) fn has_pins(&self) -> bool {
        !self.pins.is_empty()
    }

    pub(crate) fn has_bjt_pins(&self) -> bool {
        self.pins.iter().any(|p| p.instance.starts_with('q'))
    }

    pub(crate) fn pin_bindings(&self) -> PinBindings<'_> {
        let mut pins = BTreeMap::<&str, Vec<&Pin>>::new();
        for pin in &self.pins {
            pins.entry(&pin.instance).or_default().push(pin);
        }
        PinBindings {
            names: self.ordered_names(),
            pins,
        }
    }
}

impl PinBindings<'_> {
    pub(crate) fn bind<'a>(
        &mut self,
        line: &SpiceLine,
        ports: impl FnOnce(&str) -> Option<&'a [String]>,
        model_and_area: impl FnOnce(&str, &str) -> bool,
    ) -> Result<Option<SpiceLine>> {
        let (cmd, args) = split(&line.text);
        let instance = cmd.to_ascii_lowercase();
        let Some(bindings) = self.pins.remove(instance.as_str()) else {
            return Ok(None);
        };
        let kind = instance.as_bytes()[0];
        let formals = if kind == b'x' {
            let (pos, _) = header(args)?;
            let sub = pos.last().ok_or("missing subcircuit name")?;
            let formal = ports(sub).ok_or_else(|| format!("unknown cell {sub} on {instance}"))?;
            if pos.len() != formal.len() + 1 {
                return Err(format!("port count mismatch for {sub}").into());
            }
            Some(formal)
        } else {
            None
        };
        // Keep byte ranges into the original card so parameter expressions,
        // waveform arguments and comments after the terminals survive intact.
        let mut words = args
            .split(|c: char| c.is_whitespace() || matches!(c, '(' | ')' | ','))
            .filter(|s| !s.is_empty());
        let count = match kind {
            b'x' => formals.unwrap().len(),
            b'y' => crate::touchstone::spice_args(args)?.0.len(),
            b'm' | b'n' => header(args)?
                .0
                .len()
                .checked_sub(1)
                .ok_or("missing device model")?,
            b'q' => {
                let mut fields = crate::front::grouped_fields(args, true)?;
                if let Some(group) = fields
                    .first()
                    .and_then(|s| s.strip_prefix('(')?.strip_suffix(')'))
                {
                    fields.splice(..1, crate::front::grouped_fields(group, true)?);
                }
                if let Some(i) = fields
                    .windows(2)
                    .position(|w| w[0].eq_ignore_ascii_case("area") && w[1] == "=")
                {
                    fields.truncate(i);
                }
                match fields.as_slice() {
                    [_, _, _, _] => 3,
                    [_, _, _, model, area] if model_and_area(model, area) => 3,
                    [_, _, _, _, _] | [_, _, _, _, _, _] => 4,
                    _ => return Err(format!("invalid BJT terminals on {instance}").into()),
                }
            }
            b'o' => {
                // O cards end with the model name after four pins per conductor.
                let count = words.clone().count().saturating_sub(1);
                if !matches!(count, 4 | 8 | 12 | 16) {
                    return Err(format!("{instance} requires four terminals per conductor").into());
                }
                count
            }
            b'e' | b'g' | b's' | b't' => 4,
            // A positional W has two pins followed by a controlling source
            // and a CSW model. W lines with RLGCMODEL= use a different grammar.
            b'w' if !args.contains('=') => 2,
            b'r' | b'c' | b'l' | b'd' | b'v' | b'i' | b'b' | b'h' | b'f' | b'p' => 2,
            _ => return Err(format!("unsupported extraction instance {instance}").into()),
        };
        let mut terminals: Vec<_> = words.by_ref().take(count).collect();
        if matches!(kind, b'e' | b'g') {
            let (p, tail) = split(args);
            let (n, tail) = split(tail);
            // Recognition and replacement offsets must both refer to line.text.
            let tail = match crate::cards::scalar_option(tail, "TD")? {
                Some((before, _, after)) if before.trim().is_empty() => {
                    let tail = after.trim_start();
                    let (cp, rest) = split(tail);
                    let (cn, _) = split(rest);
                    terminals = vec![p, n, cp, cn];
                    tail
                }
                _ => tail,
            };
            if let Some(card) = laplace::Card::recognize(tail)? {
                terminals = vec![p, n, card.input[0], card.input[1]];
            } else if let Some(args) = poly::arguments(tail) {
                terminals = vec![p, n];
                terminals.extend(poly::parse(args)?.controls.into_iter().flatten());
            } else if crate::devices::eg_value(tail).is_some() {
                terminals = vec![p, n];
            } else if let Some(card) = table::Card::recognize(tail) {
                terminals = vec![p, n];
                terminals.extend(card.control_pins());
            }
        }
        let mut replacements = BTreeMap::new();
        for pin in bindings {
            let term = pin.terminal.as_str();
            let index = if let Some(formal) = formals {
                formal.iter().position(|n| n == term)
            } else {
                let labels: &[&str] = match kind {
                    b'm' | b'n' => &["d", "g", "s", "b"],
                    b'q' => &["c", "b", "e", "s"],
                    b'd' => &["a", "k"],
                    b'e' | b'g' | b's' => &["p", "n", "cp", "cn"],
                    _ => &["p", "n"],
                };
                labels
                    .iter()
                    .position(|&n| n == term)
                    .or_else(|| match term {
                        "+" => Some(0),
                        "-" => Some(1),
                        _ => term.parse::<usize>().ok()?.checked_sub(1),
                    })
                    .filter(|&i| i < terminals.len())
            }
            .ok_or_else(|| format!("unknown extraction pin {instance}:{term}"))?;
            let actual = terminals.get(index).ok_or("missing deck terminal")?;
            let new = self.names[pin.node as usize];
            let ground = |s: &str| s == "0" || s.eq_ignore_ascii_case("gnd");
            if !(actual.eq_ignore_ascii_case(&pin.net)
                || actual.eq_ignore_ascii_case(new)
                || (ground(actual) && ground(&pin.net)))
            {
                return Err(format!(
                    "extraction pin {instance}:{term} belongs to {}, deck connects {actual}",
                    pin.net
                )
                .into());
            }
            let start = actual.as_ptr() as usize - line.text.as_ptr() as usize;
            if replacements.insert(start, (actual.len(), new)).is_some() {
                return Err(format!("duplicate extraction pin {instance}:{term}").into());
            }
        }
        let mut line = line.clone();
        for (start, (len, new)) in replacements.into_iter().rev() {
            line.text.replace_range(start..start + len, new);
        }
        Ok(Some(line))
    }

    pub(crate) fn finish(self) -> Result<()> {
        if let Some(instance) = self.pins.keys().next() {
            return Err(format!("unresolved extraction instance {instance}").into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stamp_and_noise_share_pin_identity_and_preserve_qualified_nodes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("pins.dspf");
        std::fs::write(&path, "*|GROUND_NET VSS\n*|NET in 0\n*|I (Rload.1 Rload 1 I 0 0 0)\nR1 x1.mid Rload.1 1k\nR2 Rload.1 VSS 2k")?;
        let net = Network::load(&path)?;
        let mut builder = zams_solve::CircuitBuilder::new();
        let terminal = builder.node("rload%2e1");
        net.stamp(&mut builder);
        let c = builder.build()?;
        assert_eq!(c.probe_node("rload.1"), Some(terminal));
        assert_eq!(c.node("rload.1"), None);
        assert!(c.node("x1.mid").is_some());
        assert_eq!(
            net.resistances().collect::<Vec<_>>(),
            [("x1.mid", "rload%2e1", 1000.), ("rload%2e1", "0", 2000.)]
        );
        Ok(())
    }

    #[test]
    fn coupled_line_binds_every_numbered_terminal_and_leaves_the_model() {
        for conductors in 1..=4 {
            let mut network = Network::default();
            let mut nodes = Vec::new();
            let mut taps = Vec::new();
            for i in 1..=4 * conductors {
                let net = format!("n{i}");
                let tap = format!("tap{i}");
                let node = network.id(&tap).unwrap();
                network.add_pin(Pin {
                    node,
                    instance: "o1".into(),
                    terminal: i.to_string(),
                    net: net.clone(),
                });
                nodes.push(net);
                taps.push(tap);
            }
            for (open, sep, close) in [("(", ",", ")"), ("", " ", "")] {
                let card = |pins: &[String]| format!("O1 {open}{}{close} model", pins.join(sep));
                let line = SpiceLine {
                    text: card(&nodes),
                    source: None,
                };
                let mut bindings = network.pin_bindings();
                let bound = bindings
                    .bind(&line, |_| None, |_, _| false)
                    .unwrap()
                    .unwrap();
                assert_eq!(bound.text, card(&taps));
                bindings.finish().unwrap();
            }
        }
    }
}
