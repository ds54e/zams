//! Physical-leg injections implement the power-preserving cmdmprobe transform
//! directly on the closed MNA system. The unexcited mode sees a short, even
//! when imbalance converts part of the injected signal to that mode.
use super::*;
use std::fmt::Write as _;
use zams_solve::{Complex64 as Z, Source};

pub(super) fn run(
    deck: &LoadedDeck,
    frequencies: &[f64],
    pair: &str,
    workers: usize,
    table: &mut Table,
) -> Result<()> {
    let (plus, minus) = pair.split_once(',').ok_or("--diff-probes requires Vp,Vn")?;
    let probes = [plus, minus].map(|s| deck.name(s.trim()));
    if probes.iter().any(|s| s.is_empty() || s.contains(','))
        || probes[0].eq_ignore_ascii_case(probes[1])
    {
        return Err("--diff-probes requires two distinct voltage sources".into());
    }

    let mut builder = deck.builder()?;
    let mut terminals = [[GROUND; 2]; 2]; // [return/drive][leg]
    let mut branches = [GROUND; 2];
    for (leg, &name) in probes.iter().enumerate() {
        let element = deck
            .elements()
            .iter()
            .find(|e| e.name.eq_ignore_ascii_case(name) && e.kind == 'v')
            .ok_or_else(|| format!("unknown independent voltage probe {name}"))?;
        let dc = match element.args.as_slice() {
            [v] => Some(v),
            [dc, v] if dc.eq_ignore_ascii_case("dc") => Some(v),
            _ => None,
        };
        if dc.and_then(|v| crate::expr::scalar(v).ok()) != Some(0.) {
            return Err(format!("STB probe {name} must be a zero-volt source").into());
        }
        branches[leg] = builder.lookup_branch(name)?;
        for (side, nodes) in terminals.iter_mut().enumerate() {
            nodes[leg] = builder.node(&element.nodes[side]);
        }
    }
    let ports = terminals.concat();
    if ports
        .iter()
        .enumerate()
        .any(|(i, n)| *n == GROUND || ports[..i].contains(n))
    {
        return Err("--diff-probes requires four distinct non-ground terminals".into());
    }

    // Private excitation names cannot collide with a deck element (all SPICE
    // source names start with a device letter). They add no DC load or unknown.
    let currents = [["#cmdm-r+", "#cmdm-r-"], ["#cmdm-d+", "#cmdm-d-"]];
    for (names, nodes) in currents.iter().zip(terminals) {
        for (&name, node) in names.iter().zip(nodes) {
            builder.named_current(name, GROUND, node, Source::Dc(0.), Z::default())?;
        }
    }
    let circuit = deck.finish_circuit(builder)?;
    deck.resistances(&circuit)?.check_implicit_dc(&circuit)?;

    // Only retain return voltage, drive voltage and branch current per leg.
    let sweep = |source: &str| {
        circuit.map_ac_frequencies(frequencies, Some(source), workers, &Backend::Auto, |ac| {
            [terminals[0], terminals[1], branches].map(|nodes| nodes.map(|n| ac.x[n.0]))
        })
    };
    let excite = |[plus, minus]: [&str; 2]| -> Result<_> { Ok([sweep(plus)?, sweep(minus)?]) };
    let voltage = excite(probes)?;
    let return_current = excite(currents[0])?;
    let drive_current = excite(currents[1])?;
    let mut columns = vec!["frequency_hz".to_owned()];
    for mode in ["dm", "cm"] {
        columns.extend(STB_COLUMNS.map(|c| format!("{mode}_{c}")));
    }
    columns.extend(["dm_to_cm_v_per_v".into(), "cm_to_dm_v_per_v".into()]);
    table.columns(columns)?;
    let mut traces = [StabilityTrace::default(), StabilityTrace::default()];
    let mut worst = (0., 0., "");
    for (i, &hz) in frequencies.iter().enumerate() {
        let mut row = hz.to_string();
        let mut conversion = [0.; 2];
        for (mode, sign) in [-1., 1.].into_iter().enumerate() {
            // One 1/sqrt(2) from each orthonormal transform, on the input
            // and the readout. Superposition never opens the opposite probe.
            let project = |[plus, minus]: &[Vec<[[Z; 2]; 3]>; 2], output_sign: f64| -> [Z; 3] {
                let read = |v: [Z; 2]| v[0] + v[1] * output_sign;
                std::array::from_fn(|field| {
                    (read(plus[i][field]) + read(minus[i][field]) * sign) * 0.5
                })
            };
            let [vr, vd, iv] = project(&voltage, sign);
            let [_, _, ir] = project(&return_current, sign);
            let [_, shorted_voltage, id] = project(&drive_current, sign);
            // Tian's three experiments on the effective two-port. The
            // determinant term is det(Y)/sum(Y)^2, with ports shorted for
            // the two current injections. Read both branch responses to
            // avoid recovering a small current by subtracting it from one.
            let twice_det = iv * shorted_voltage * -2.;
            let diagonal = id * vd + ir * vr + twice_det;
            let cross = (vr * id + vd * ir) * -1. - twice_det;
            let fields = traces[mode].fields(hz, cross / diagonal, table.json)?;
            write!(row, ",{fields}")?;
            conversion[mode] = project(&voltage, -sign)[1].abs();
            if !conversion[mode].is_finite() {
                return Err(format!("non-finite mode conversion at {hz} Hz").into());
            }
            if conversion[mode] > worst.0 {
                worst = (conversion[mode], hz, ["DM to CM", "CM to DM"][mode]);
            }
        }
        write!(row, ",{},{}", conversion[0], conversion[1])?;
        table.row(&row);
    }
    if worst.0 > 0.1 {
        writeln!(
            table.diagnostics,
            "warning: mode conversion ({}): {:.4e} V/V at {} Hz exceeds 0.1 V/V",
            worst.2, worst.0, worst.1
        )?;
    }
    Ok(())
}
