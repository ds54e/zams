//! Prove the supply connections on the selected, preprocessed flat netlist.
//! The live check alone cannot distinguish an unconnected cell from a second
//! driver that mirrors VPWR onto its output.
use super::{
    after_parameters, boundary,
    hierarchy::{definition, module_parts, modules, Words},
    inventory::{self, Direction, Port},
    sv_name, BTreeMap, BTreeSet, Result, Sky130,
};
use crate::cosim::power::{CANARY, PINS};

type Ports = BTreeMap<String, Port>;

fn protected(word: &str) -> bool {
    let name = sv_name(word);
    PINS.contains(&name) || name == CANARY
}

pub(super) fn fields(mut words: Words<'_>) -> impl Iterator<Item = Words<'_>> {
    std::iter::from_fn(move || {
        if words.is_empty() {
            return None;
        }
        let end = boundary(words, &[","]);
        let field = &words[..end];
        words = words.get(end + 1..).unwrap_or_default();
        Some(field)
    })
}

fn scalar(port: &Port) -> bool {
    port.plain_four_state && port.bounds.is_none()
}

fn constant(expr: Words<'_>) -> bool {
    matches!(expr, ["1", "'", "b0" | "b1" | "B0" | "B1"])
}

pub(super) fn port_types(decl: Words<'_>, name: &str) -> Result<Ports> {
    // An external name in a non-ANSI .port(internal) declaration need not
    // refer to the same net as a matching identifier in the body.
    let (_, header, body) = module_parts(decl)?;
    if header.contains(&".") || header.contains(&"=") {
        return Err(format!("unproven port alias or initializer in {name}").into());
    }
    let mut ports = inventory::extract(decl, Some(name))?.ports;
    // A non-ANSI direction can be followed by a separate type declaration,
    // e.g. `output X; wire bit X;` silently turns an unpowered X into zero.
    for item in body.split(|w| *w == ";") {
        let ["wire" | "tri" | "reg" | "logic", nets @ ..] = item else {
            continue;
        };
        let mut plain = true;
        for field in fields(nets) {
            let Some(i) = super::declared_index(field) else {
                continue;
            };
            if i != 0 {
                plain = inventory::plain_four_state(&field[..i]);
            }
            if let Some(p) = ports.get_mut(sv_name(field[i])) {
                p.plain_four_state &= plain && i + 1 == field.len();
            }
        }
    }
    Ok(ports)
}

fn terminals(decl: Words<'_>, name: &str, top: bool) -> Result<Ports> {
    let ports = port_types(decl, name)?;
    for pin in PINS {
        if !ports.get(pin).is_some_and(|p| {
            scalar(p)
                && (p.direction == Direction::Input || !top && p.direction == Direction::Inout)
        }) {
            return Err(
                format!("{name}.{pin} requires a four-state scalar supply terminal").into(),
            );
        }
    }
    if top
        && !ports
            .get(CANARY)
            .is_some_and(|p| scalar(p) && p.direction == Direction::Output)
    {
        return Err(format!("{name}.{CANARY} requires a four-state scalar output").into());
    }
    Ok(ports)
}

fn instance<'a>(item: Words<'a>) -> Result<(&'a str, Words<'a>)> {
    let [instance, "(", args @ .., ")"] = after_parameters(item) else {
        return Err("expected an individual cell instance".into());
    };
    if boundary(args, &[")"]) != args.len() {
        return Err(format!("unproven instance list at {instance}").into());
    }
    Ok((instance, args))
}

// Return true exactly for the cell driving the dedicated canary. Every cell,
// including logic unrelated to the canary, must prove all four supply ties.
fn cell(ports: &Ports, item: Words<'_>) -> Result<bool> {
    let (instance, args) = instance(item)?;
    let mut seen = BTreeSet::new();
    let mut drives = false;
    let mut constants = 0;
    for argument in fields(args) {
        let [".", pin, "(", expr @ .., ")"] = argument else {
            return Err(format!("{instance} requires explicit named connections").into());
        };
        let pin = sv_name(pin);
        let port = ports
            .get(pin)
            .ok_or_else(|| format!("unknown terminal {instance}.{pin}"))?;
        if !seen.insert(pin) {
            return Err(format!("duplicate terminal {instance}.{pin}").into());
        }
        if PINS.contains(&pin) {
            if !matches!(expr, [actual] if sv_name(actual) == pin) {
                return Err(format!("{instance}.{pin} must connect to {pin}").into());
            }
        } else if port.direction == Direction::Input {
            if constant(expr) {
                constants += 1;
            }
        } else if expr.iter().any(|w| protected(w)) {
            if port.direction != Direction::Output || !scalar(port) {
                return Err(format!("unproven driver on {instance}.{pin}").into());
            }
            match expr {
                [actual] if sv_name(actual) == CANARY && !drives => drives = true,
                _ => return Err(format!("unproven driver on {instance}.{pin}").into()),
            }
        }
    }
    if let Some(pin) = PINS.into_iter().find(|p| !seen.contains(p)) {
        return Err(format!("missing {instance}.{pin}").into());
    }
    // Feeding the data input with the rail would let a power-blind buffer pass.
    if drives
        && constants + PINS.len()
            != ports
                .values()
                .filter(|p| p.direction != Direction::Output)
                .count()
    {
        return Err("tie each canary data input to a one-bit constant".into());
    }
    Ok(drives)
}

// A SKY130 wrapper can end in a user-defined primitive. Its connections are
// positional, with one output followed by inputs. Check any supply formals
// against the actual declaration, including primitives with just one rail.
fn primitive(header: Words<'_>, item: Words<'_>) -> Result<()> {
    let (name, args) = instance(item)?;
    let mut actuals = fields(args);
    for (i, formal) in fields(header).enumerate() {
        let ([pin], Some(expr)) = (formal, actuals.next()) else {
            return Err(format!("unproven primitive terminals on {name}").into());
        };
        let pin = sv_name(pin);
        if i == 0 && expr.iter().any(|w| protected(w))
            || PINS.contains(&pin) && !matches!(expr, [net] if sv_name(net) == pin)
        {
            return Err(format!("unproven primitive connection {name}.{pin}").into());
        }
    }
    if actuals.next().is_some() {
        return Err(format!("extra primitive terminals on {name}").into());
    }
    Ok(())
}

pub(super) fn validate(words: Words<'_>, top: &str) -> Result<Sky130> {
    let modules = modules(words);
    let decl = definition(&modules, top)?;
    let ports = terminals(decl, top, true)?;
    let mut primitives = BTreeMap::new();
    for (i, w) in words.windows(3).enumerate() {
        if let ["primitive", name, "("] = w {
            let tail = &words[i + 3..];
            let header = &tail[..boundary(tail, &[")"])];
            if primitives.insert(sv_name(name), header).is_some() {
                return Err(format!("ambiguous primitive {name}").into());
            }
        }
    }
    let mut types = BTreeMap::new();
    let mut canary = false;
    // Walk each instantiated cell type once. Library size wrappers can
    // connect the right pins on the top and swap them one level down.
    let mut pending = vec![top];
    while let Some(owner) = pending.pop() {
        let (_, _, body) = module_parts(definition(&modules, owner)?)?;
        for item in body.split(|w| *w == ";") {
            match item {
                [] | ["endmodule"] | ["timeunit" | "timeprecision", ..] => (),
                ["assign", assignments @ ..] => {
                    for assignment in fields(assignments) {
                        let lhs = &assignment[..boundary(assignment, &["="])];
                        if let Some(pin) = lhs.iter().find(|w| protected(w)) {
                            return Err(format!("unexpected assignment to {pin}").into());
                        }
                    }
                }
                ["input" | "output" | "inout" | "wire" | "tri" | "logic" | "reg" | "localparam"
                | "parameter", rest @ ..] => {
                    if rest.contains(&"=") && rest.iter().any(|w| protected(w)) {
                        return Err("unproven supply or canary net initializer".into());
                    }
                }
                // Functional leaf models use gates on internal nets. Refuse
                // switches, pulls or gates on the externally driven supplies.
                ["buf" | "not" | "and" | "nand" | "or" | "nor" | "xor" | "xnor" | "bufif0"
                | "bufif1" | "notif0" | "notif1" | "pullup" | "pulldown", args @ ..]
                    if owner != top && !args.iter().any(|w| protected(w)) => {}
                [word, tail @ ..] if sv_name(word).starts_with("sky130_fd_sc_") => {
                    let name = sv_name(word);
                    if owner != top && !modules.contains_key(name) {
                        if let Some(header) = primitives.get(name) {
                            primitive(header, tail)?;
                            continue;
                        }
                    }
                    let ports = match types.entry(name) {
                        std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
                        std::collections::btree_map::Entry::Vacant(e) => {
                            pending.push(name);
                            e.insert(terminals(definition(&modules, name)?, name, false)?)
                        }
                    };
                    if cell(ports, tail)? && (owner != top || std::mem::replace(&mut canary, true))
                    {
                        return Err("power_canary needs a single top-level cell driver".into());
                    }
                }
                [word, ..] => {
                    return Err(format!("cannot prove structural item {word} in {owner}").into())
                }
            }
        }
    }
    if !canary {
        return Err("power_canary needs a direct sky130_fd_sc_ cell output".into());
    }
    Ok(Sky130 {
        scalar_ports: ports
            .into_iter()
            .filter(|(_, p)| scalar(p) && p.direction != Direction::Inout)
            .map(|(name, _)| name)
            .collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::{super::tokens, validate};

    #[test]
    fn require_a_single_unconditional_canary_on_the_selected_top() {
        let check = |body: &str| {
            let sv = format!(
                "module sky130_fd_sc_hd__buf_1(X,A,VPWR,VGND,VPB,VNB);
                    output X; input A; inout VPWR,VGND,VPB,VNB;
                    assign X = VPWR ? A : 1'bx;
                 endmodule
                 module dut(input VPWR,VGND,VPB,VNB, output power_canary);
                    {body}
                 endmodule"
            );
            validate(&tokens(&sv), "dut")
        };
        let cell = "sky130_fd_sc_hd__buf_1 u(.A(1'b1), .X(power_canary),
                     .VPWR(VPWR), .VGND(VGND), .VPB(VPB), .VNB(VNB));";
        let other = cell.replace(" u(", " v(");
        check(cell).unwrap();
        check(&format!("{cell} {}", other.replace("power_canary", "data"))).unwrap();
        for bad in [
            format!("if (0) begin {cell} end"),
            format!("{cell} {other}"),
            format!("{cell} assign spare = 0, power_canary = VPWR;"),
            format!("{cell} {}", other.replace("power_canary", "VPB")),
            cell.replace(".VPWR(VPWR)", ".*"),
            cell.replace(".VPB(VPB)", ".VPB(VPWR)"),
        ] {
            assert!(check(&bad).is_err(), "{bad}");
        }
    }
}
