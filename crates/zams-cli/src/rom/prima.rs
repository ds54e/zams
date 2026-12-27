use super::Request;
use crate::{deck::LoadedDeck, devices::Extra, outcome, quoted, quoted_list, Result};
use std::{f64::consts::TAU, io::Write};
use zams_solve::{
    linear::Matrix,
    passive::MAX_PORTS,
    prima_mor::{Mna, Response},
    GROUND,
};

const INTERVALS: usize = 120;
const MARGIN_TOL: f64 = 1e-12;

fn pencil(deck: &LoadedDeck, ports: &[&str], request: &Request) -> Result<Mna> {
    if !deck.element_kinds().all(|k| matches!(k, 'r' | 'l' | 'c'))
        || deck
            .extra
            .iter()
            .any(|(e, _)| !matches!(e, Extra::Mutual(..)))
    {
        return Err("PRIMA requires a passive RC or RLC circuit without sources".into());
    }
    deck.check_passive_resistors(|_| true)?;
    let circuit = deck.circuit()?;
    if circuit.fixed_capacitors().iter().any(|&(_, _, c)| c < 0.) {
        return Err("PRIMA requires nonnegative capacitors".into());
    }
    let initial = circuit.initial();
    let n = initial.len();
    request.check_order(n)?;
    if n.saturating_mul(request.order.max(ports.len())) > (256 << 20) / (6 * size_of::<f64>()) {
        return Err("PRIMA basis exceeds memory budget".into());
    }
    let mut voltage = vec![false; n];
    for (_, node) in circuit.named_nodes() {
        voltage[node.0] = true;
    }
    let mut seen = vec![false; n];
    let mut b = Vec::with_capacity(ports.len());
    for name in ports {
        let node = circuit
            .node(deck.node_name(name)?)
            .ok_or_else(|| format!("unknown PRIMA port {name}"))?;
        if node == GROUND || std::mem::replace(&mut seen[node.0], true) {
            return Err(format!("ground or duplicate PRIMA port {name}").into());
        }
        let mut column = vec![0.; n];
        column[node.0] = 1.;
        b.push(column);
    }

    // The SPICE KVL rows are v_p - v_n - L i' = 0 (or -R i for a
    // branch-stamped resistor). Reverse those equations, including mutual
    // flux terms, to put the *same* MNA pencil in PRIMA's energy convention.
    let orient = |a: Matrix| {
        let mut result = Matrix::new(n);
        for (i, &nodal) in voltage.iter().enumerate() {
            for &(j, x) in a.row(i) {
                result.add(i, j, if nodal { x } else { -x });
            }
        }
        result
    };
    let (g, c) = circuit.ac_jacobians(0., &initial)?;
    Ok(Mna::new(orient(g), orient(c), b)?)
}

fn dense(a: &Matrix) -> String {
    let rows: Vec<Vec<_>> = (0..a.dim())
        .map(|i| (0..a.dim()).map(|j| a.get(i, j)).collect())
        .collect();
    format!("{rows:?}")
}

pub(super) fn run(deck: &LoadedDeck, request: &Request, ports: &str, fmax: f64) -> Result<()> {
    let ports: Vec<_> = ports.split(',').map(str::trim).collect();
    if !(1..=MAX_PORTS).contains(&ports.len()) || ports.contains(&"") {
        return Err(format!("--ports requires 1 through {MAX_PORTS} nonempty names").into());
    }
    let fmin = fmax * 1e-6;
    let high = TAU * fmax;
    if !(fmin > 0. && fmin.is_normal() && high.is_finite()) {
        return Err("--fmax requires a positive finite frequency in range".into());
    }
    let full = pencil(deck, &ports, request).map_err(outcome::input)?;
    let workers = request.workers;
    // A positive starting shift also admits networks with a DC-open port.
    let shifts = [
        TAU * fmin,
        0.65 * high,
        0.05 * high,
        0.003 * high,
        0.65 * high,
    ];
    let model = full
        .reduce(request.order, &shifts, workers)
        .map_err(outcome::execution)?;
    let reduced = &model.reduced;
    let omega: Vec<_> = (0..=INTERVALS)
        .map(|i| high * 10_f64.powf((i as f64 - INTERVALS as f64) / 20.))
        .collect();
    let sweep = |system: &Mna| {
        system
            .sweep(&omega, Response::Impedance, MARGIN_TOL, workers)
            .map_err(outcome::execution)
    };
    let reference = sweep(&full)?;
    let mut margin = f64::INFINITY;
    let mut worst = 0;
    let mut peak = 0_f64;
    for (i, (a, b)) in reference.iter().zip(sweep(reduced)?).enumerate() {
        let mut norm = 0_f64;
        let mut diff = 0_f64;
        for (&x, y) in a.matrix.iter().zip(b.matrix) {
            norm = norm.hypot(x.abs());
            diff = diff.hypot((x - y).abs());
        }
        let relative = diff / norm;
        if !norm.is_finite() || !relative.is_finite() {
            return Err(outcome::execution(
                "unresolved PRIMA relative impedance error",
            ));
        }
        if relative > peak {
            peak = relative;
            worst = i;
        }
        margin = margin.min(b.min_eigenvalue);
    }
    // Both Mna constructors (including the one in reduce) certify the
    // symmetric dissipation and storage matrices by a PSD check. The sweep
    // additionally checks the realized response at every sample.
    outcome::limit(
        "min_passivity_margin",
        "passivity",
        Some(margin),
        -MARGIN_TOL,
        true,
    );
    outcome::limit(
        "max_transfer_error",
        "accuracy",
        Some(peak),
        request.rtol,
        false,
    );
    let summary = request.summary("prima", full.states(), reduced.states());
    if outcome::json() {
        outcome::field("ports", format!("[{}]", quoted_list(&ports)));
        outcome::field("passive", "true".into());
        outcome::field("passivity_basis", quoted("PSD((G_r+G_r^T)/2), PSD(C_r)"));
        outcome::field("min_passivity_margin", margin.to_string());
        outcome::field("samples", omega.len().to_string());
        outcome::field("fmin_hz", fmin.to_string());
        outcome::field("fmax_hz", fmax.to_string());
        outcome::field("worst_freq_hz", (omega[worst] / TAU).to_string());
        outcome::field("max_transfer_error", peak.to_string());
        outcome::field("block_widths", format!("{:?}", model.block_widths));
        if peak <= request.rtol {
            let (g, c, columns) = reduced.blocks();
            let b: Vec<Vec<_>> = (0..reduced.states())
                .map(|i| columns.iter().map(|column| column[i]).collect())
                .collect();
            outcome::field("g_r", dense(g));
            outcome::field("c_r", dense(c));
            outcome::field("b_r", format!("{b:?}"));
        }
    } else {
        writeln!(
            outcome::stdout(),
            "{summary} ports={} passive=true min_passivity_margin={margin:e} \
             fmax_hz={fmax:e} max_transfer_error={peak:e}",
            ports.join(",")
        )?;
    }
    Ok(())
}
