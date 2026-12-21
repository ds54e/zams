//! Local stamps for devices elaborated outside the primitive SPICE deck.
use crate::{
    devices::{self, Control, Extra, LocatedExtra},
    expr::Expr,
    Result,
};
use zams_solve::{Circuit, CircuitBuilder, Node, GROUND};

pub(super) fn branch(full: &Circuit, name: &str) -> Result<Node> {
    full.branch(name)
        .ok_or_else(|| format!("missing ledger branch {name}").into())
}

// devices::stamp registers voltage branches and file sources before binding
// controls. Private states (e.g. Laplace) follow those rows in device order.
pub(super) fn first_state(full: &Circuit, extra: &[LocatedExtra], mut next: usize) -> usize {
    for (device, _) in extra {
        if let Some(row) = device.branch_name().and_then(|name| full.branch(name)) {
            next = next.max(row.0 + 1);
        }
        if let Extra::FileSource { pins, .. } = device {
            for row in pins.iter().filter_map(|pin| full.node(pin)) {
                if row != GROUND {
                    next = next.max(row.0 + 1);
                }
            }
        }
    }
    next
}

/// Copy the settled contact, including its already resolved control pair.
/// A current control reads the full branch bias without stamping its source
/// again. In branch mode a front-end W also owns a series sense source.
pub(super) fn current_switch(
    full: &mut Circuit,
    index: usize,
    name: &str,
    sense_pin: Option<&str>,
    next: &mut usize,
) -> Result<(Circuit, Vec<Node>)> {
    let mut sw = full.switch_mut(index).clone();
    let mut b = CircuitBuilder::new();
    let mut rows = Vec::new();
    let branch = full.branch(name);
    let mut bind = |row: Node| {
        if row == GROUND {
            return GROUND;
        }
        *next = (*next).max(row.0 + 1);
        rows.push(row);
        b.aux_unknown()
    };
    sw.p = bind(sw.p);
    sw.n = bind(sw.n);
    let sense = branch
        .and(sense_pin)
        .map(|pin| super::node(full, pin))
        .transpose()?
        .map(bind);
    // A forward reference does not allocate its row at this point in the
    // full deck. Keep the allocation cursor at the last actual terminal.
    let (control, _) = sw
        .control
        .ok_or_else(|| format!("missing control for {name}"))?;
    rows.push(control);
    sw.control = Some((b.aux_unknown(), GROUND));
    if let Some(branch) = branch {
        if let Some(p) = sense {
            b.dependent_voltage(name, p, sw.p)?;
            rows.push(branch);
            // Unlike a primitive W the sensed contact has a private current.
            rows.push(Node(*next));
            *next += 1;
        } else {
            rows.push(branch);
            *next = (*next).max(branch.0 + 1);
        }
        b.branch_switch(sw);
    } else {
        b.switch(sw);
    }
    Ok((b.build()?, rows))
}

pub(super) fn instance(
    card: &LocatedExtra,
    full: &Circuit,
    next: &mut usize,
) -> Result<(String, Circuit, Vec<Node>)> {
    let mut b = CircuitBuilder::new();
    let mut rows = Vec::new();
    let mut pin = |name: &str| -> Result<()> {
        let local = b.node(name);
        if local != GROUND && local.0 == rows.len() {
            let row = super::node(full, name)?;
            rows.push(row);
            *next = (*next).max(row.0 + 1);
        }
        Ok(())
    };
    let mut controls = Vec::new();
    let name = match &card.0 {
        Extra::FileSource { name, pins, .. } | Extra::Resistor(name, pins, _) => {
            for p in pins {
                pin(p)?;
            }
            name
        }
        Extra::Mos1(pins, _, name, _) => {
            for p in pins {
                pin(p)?;
            }
            name
        }
        Extra::Linear {
            name,
            p,
            n,
            control,
            ..
        } => {
            pin(p)?;
            pin(n)?;
            match control {
                Control::Voltage { p, n, .. } => {
                    pin(p)?;
                    pin(n)?;
                }
                Control::Current(c) => controls.push(c.clone()),
            }
            name
        }
        Extra::Laplace {
            name, p, n, input, ..
        } => {
            pin(p)?;
            pin(n)?;
            for p in input {
                pin(p)?;
            }
            name
        }
        Extra::Behavior {
            name, p, n, expr, ..
        } => {
            pin(p)?;
            pin(n)?;
            expr.clone().bind(&mut |term| {
                match term {
                    Expr::Voltage(p, n) => {
                        pin(p)?;
                        pin(n)?;
                    }
                    Expr::Current(c) => controls.push(c.clone()),
                    _ => return Err("unresolved ledger expression".into()),
                }
                Ok(term.clone())
            })?;
            name
        }
        Extra::Nodeset(..) | Extra::Mutual(..) | Extra::CurrentSwitch { .. } => unreachable!(),
    };
    for control in controls {
        // A ground-to-ground branch reserves the current column with no
        // terminal stamp. Self references bind to the device's own KVL row.
        if control != *name && b.lookup_branch(&control).is_err() {
            b.dependent_voltage(&control, GROUND, GROUND)?;
            rows.push(branch(full, &control)?);
        }
    }
    devices::stamp(
        &Default::default(),
        std::slice::from_ref(card),
        false,
        false,
        0.,
        &mut b,
        None,
    )?;
    let local = b.build()?;
    if local.branch(name).is_some() {
        let row = branch(full, name)?;
        rows.push(row);
        *next = (*next).max(row.0 + 1);
    }
    // All external columns and any output KVL row are now bound. Remaining
    // rows are consecutive private states of this law in both builders.
    for _ in rows.len()..local.initial().len() {
        rows.push(Node(*next));
        *next += 1;
    }
    Ok((name.clone(), local, rows))
}
