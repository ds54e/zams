//! Check top-level four-state transport on the preprocessed design. For a
//! DPI peer, a mask on an unrelated slot is not evidence for a crossing.
use super::{
    hierarchy::{definition, module_items, module_parts, modules, Words},
    inventory::Direction,
    sky130, BTreeSet, Backend, Map, Result,
};
use zams_cli::map_v4::REASON_BACKEND_LACKS_4STATE_POWER;

pub(in crate::cosim) struct PowerPorts {
    scalars: BTreeSet<String>,
    masked: Option<BTreeSet<usize>>,
}

impl PowerPorts {
    pub(super) fn inspect(
        words: Words<'_>,
        top: &str,
        map: &Map,
        backend: &Backend,
    ) -> Result<Self> {
        let decl = definition(&modules(words), top)?;
        let ports = sky130::port_types(decl, top)?;
        let masked = if matches!(backend, Backend::Verilator(_)) {
            let inputs = ports
                .iter()
                .filter(|(_, port)| {
                    port.direction == Direction::Input
                        && port.bounds.is_none()
                        && port.plain_four_state
                })
                .map(|(name, _)| name.as_str())
                .collect();
            Some(masked_slots(module_parts(decl)?.2, map, &inputs)?)
        } else {
            None
        };
        let scalars = ports
            .into_iter()
            .filter(|(_, port)| port.plain_four_state && port.bounds.is_none())
            .map(|(name, _)| name)
            .collect();
        Ok(Self { scalars, masked })
    }

    pub(in crate::cosim) fn check(&self, name: &str, slot: usize, drives: usize) -> Result<()> {
        if !self.scalars.contains(name) {
            return Err(crate::outcome::input(format!(
                "{REASON_BACKEND_LACKS_4STATE_POWER}: {name} requires a four-state scalar top port"
            )));
        }
        if self
            .masked
            .as_ref()
            .is_some_and(|slots| !slots.contains(&slot))
        {
            let adapter = if slot < drives {
                "drive_bval"
            } else {
                "sense_four_state and sense_bval"
            };
            return Err(crate::outcome::input(format!(
                "{REASON_BACKEND_LACKS_4STATE_POWER}: two-state Verilator port {name} needs a DPI mask via {adapter}"
            )));
        }
        Ok(())
    }
}

// The adapter declares bits in wire order, with the first MAP port at bit
// zero. Require a single assignment so two partial masks cannot prove each
// other. A literal or a local constant alias cannot carry a changing X/Z.
fn masked_slots(body: Words<'_>, map: &Map, inputs: &BTreeSet<&str>) -> Result<BTreeSet<usize>> {
    let n = crate::cosim::width(&map.d2a);
    let width = map.input_width();
    let mut reads = BTreeSet::new();
    let mut sense = None;
    let mut drive = None;
    // Blocks such as initial ... end have no trailing semicolon. Locate the
    // continuous assignment at module scope before slicing its expression.
    for i in module_items(body) {
        if let ["assign", "zams_dpi", ":", ":", plane, "=", tail @ ..] = &body[i..] {
            let rhs = &tail[..super::boundary(tail, &[";"])];
            let previous = match *plane {
                "sense_four_state" => sense.replace(rhs),
                "drive_bval" => drive.replace(rhs),
                _ => None,
            };
            if previous.is_some() {
                return Err(format!("multiple {plane} masks").into());
            }
        }
    }
    for item in body.split(|w| *w == ";") {
        let Some(eq) = item.iter().position(|w| *w == "=") else {
            continue;
        };
        let rhs = &item[eq + 1..];
        for (i, w) in rhs.windows(4).enumerate() {
            if w == ["zams_dpi", ":", ":", "sense_bval"] {
                match &rhs[i + 4..] {
                    ["[", bit, "]", ..] => reads.extend(bit.parse::<usize>()),
                    ["[", ..] => (),
                    _ => reads.extend(0..width),
                }
            }
        }
    }
    let mut covered = BTreeSet::new();
    if let Some(rhs) = sense {
        let bits = mask_bits(rhs, width);
        for slot in reads.into_iter().filter(|&i| i < width) {
            if rhs == ["'", "1"]
                || matches!(
                    bits.get(slot).copied(),
                    Some(["1", "'", "b1" | "B1"] | ["'", "1"])
                )
            {
                covered.insert(n + slot);
            }
        }
    }
    if let Some(rhs) = drive {
        for (i, bit) in mask_bits(rhs, n).into_iter().enumerate() {
            let live = match bit {
                [id] | ["~" | "!", id] => inputs.contains(id),
                ["zams_dpi", ":", ":", "sense_bval", "[", index, "]"] => {
                    index.parse::<usize>().is_ok_and(|j| j < width)
                }
                ["zams_dpi", ":", ":", "sense_bval"] => width == 1,
                _ => false,
            };
            if live {
                covered.insert(i);
            }
        }
    }
    Ok(covered)
}

fn mask_bits<'a>(rhs: Words<'a>, width: usize) -> Vec<Words<'a>> {
    let mut bits = match rhs {
        ["{", bits @ .., "}"] => sky130::fields(bits).collect::<Vec<_>>(),
        _ => vec![rhs],
    };
    if bits.len() != width {
        return vec![];
    }
    bits.reverse();
    bits
}
