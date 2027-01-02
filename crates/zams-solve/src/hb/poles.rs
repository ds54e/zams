//! High-frequency pole checks on constant and frozen HB pencils.
use super::{
    any_step_mode, error, growing_pole, Assessment, Failure, Jacobian, Matrix, StepScratch,
    GROWTH_TOL, MAX_DENSE_WORK, Z,
};

// Expose small storage directions before estimating the fastest pole. Apply
// the same invertible row and column operations to G and C. This preserves
// the poles and makes C diagonal up to permutation, so the nonzero pivot
// magnitudes are its singular values in these coordinates. Complete pivoting
// keeps both elimination factors bounded by one.
fn reduce_charge(
    (g, c): &Jacobian,
    storage: &[usize],
    shunts: &[Option<f64>],
) -> Assessment<Jacobian> {
    let mut flow = g.clone();
    let mut charge = Matrix::new(c.dim());
    let mut sums = shunts.to_vec();
    let mut active = storage.to_vec();
    let mut scale = vec![0_f64; c.dim()];
    let mut derivatives = vec![false; c.dim()];
    let ambiguous = || error("ambiguous Floquet charge rank after elimination");
    for &i in storage {
        charge.replace_row(i, c.row(i).to_vec());
        for &(j, v) in c.row(i) {
            scale[i] = scale[i].max(v.abs());
            derivatives[j] |= v != 0.;
        }
    }
    while !active.is_empty() {
        let mut pivot = (0, 0, 0.);
        for (k, &i) in active.iter().enumerate() {
            for &(j, v) in charge.row(i) {
                if v.abs() > pivot.2 || i == j && v.abs() == pivot.2 {
                    pivot = (k, j, v.abs());
                }
            }
        }
        let (k, col, magnitude) = pivot;
        if magnitude == 0. {
            // Exhausting the original derivative columns proves dependence.
            // Otherwise a rounded zero needs an empty input row or a
            // structural Laplacian return, just like a nonzero tiny pivot.
            if derivatives.contains(&true)
                && active.iter().any(|&i| scale[i] != 0. && sums[i].is_none())
            {
                return Err(ambiguous().into());
            }
            break;
        }
        let p = active.swap_remove(k);
        derivatives[col] = false;
        if sums[p].is_none() && magnitude <= 64. * f64::EPSILON * scale[p] {
            return Err(ambiguous().into());
        }
        let d = charge.get(p, col);
        let q = charge.row(p).to_vec();
        let f = flow.row(p).to_vec();
        for &i in &active {
            let entry = charge.get(i, col);
            if entry == 0. {
                continue;
            }
            let factor = -entry / d;
            scale[i] += factor.abs() * scale[p];
            if !factor.is_normal() || !scale[i].is_finite() {
                return Err(ambiguous().into());
            }
            for &(j, v) in &f {
                flow.add(i, j, factor * v);
            }
            // Equal or opposite input rows prove an exact KCL constraint.
            // Compare the original stamps, never two rounded remainders.
            if factor.abs() == 1.
                && shunts[i].is_none()
                && shunts[p].is_none()
                && c.row(i)
                    .iter()
                    .chain(c.row(p))
                    .all(|&(j, _)| c.get(i, j) == -factor * c.get(p, j))
            {
                charge.replace_row(i, Vec::new());
                scale[i] = 0.;
                continue;
            }
            charge.add(i, col, -entry);
            for &(j, v) in &q {
                if j != col {
                    charge.add(i, j, factor * v);
                }
            }
            // For a capacitor Laplacian the remaining shunt is the
            // original shunt plus the return through the eliminated node.
            // Recover the diagonal without subtracting two large plates.
            if let (true, Some(a), Some(b)) = (col == p && factor > 0., sums[i], sums[p]) {
                let sum = a + factor * b;
                if !sum.is_finite() || sum == 0. && b != 0. {
                    return Err(ambiguous().into());
                }
                sums[i] = Some(sum);
                let off = charge
                    .row(i)
                    .iter()
                    .filter(|&&(j, _)| j != i)
                    .map(|&(_, v)| v)
                    .sum::<f64>();
                charge.add(i, i, -charge.get(i, i));
                charge.add(i, i, sum - off);
            } else {
                sums[i] = None;
            }
        }
        // The pivot column now has only one nonzero entry in C. Clear
        // the pivot row by column operations, including algebraic rows of G.
        charge.replace_row(p, vec![(col, d)]);
        for i in 0..flow.dim() {
            let value = flow.get(i, col);
            if value != 0. {
                for &(j, v) in &q {
                    if j != col {
                        flow.add(i, j, -(v / d) * value);
                    }
                }
            }
        }
    }
    Ok((flow, charge))
}

// A frozen step already tests the modes resolved at its mesh rate. Only
// inspect faster modes here: instantaneous growth of a resolved slow mode
// need not imply growth over the period. Fixed blocks also test the base
// shift with the full pump-frequency decay margin.
pub(super) fn check_poles(
    pencil: &Jacobian,
    storage: &[usize],
    shunts: &[Option<f64>],
    base: f64,
    fixed: bool,
    work: &mut u128,
) -> Assessment<()> {
    check_poles_into(pencil, storage, shunts, base, fixed, work, &mut None)
}

// A frozen shift has its own sparsity pattern after charge elimination.
// Keep its symbolic analysis separate from the propagation pencil. PencilLu
// checks the assembled pattern and searches for numeric pivots on every call.
pub(super) fn check_poles_into(
    pencil: &Jacobian,
    storage: &[usize],
    shunts: &[Option<f64>],
    base: f64,
    fixed: bool,
    work: &mut u128,
    scratch: &mut Option<StepScratch>,
) -> Assessment<()> {
    let (g, c) = pencil;
    if storage.is_empty() || !fixed && storage.len() == 1 {
        return Ok(());
    }
    let peak = |m: &Matrix, i| m.row(i).iter().map(|&(_, v)| v.abs()).fold(0., f64::max);
    let mut fast = base;
    let mut coupled = false;
    for &i in storage {
        let cap = peak(c, i);
        if cap > 0. {
            fast = fast.max(peak(g, i) / cap);
            coupled |= c.row(i).iter().any(|&(j, v)| j != i && v != 0.);
        }
    }
    let reduced;
    let pencil = if coupled {
        reduced = reduce_charge(pencil, storage, shunts)?;
        &reduced
    } else {
        pencil
    };
    let (g, c) = pencil;
    let min_cap = storage
        .iter()
        .map(|&i| peak(c, i))
        .filter(|&v| v > 0.)
        .fold(f64::INFINITY, f64::min);
    let max_g = storage.iter().map(|&i| peak(g, i)).fold(0., f64::max);
    fast = fast.max(max_g / min_cap);
    if !fixed && fast <= base {
        return Ok(());
    }
    let step = scratch.get_or_insert_with(|| StepScratch::new(g.dim(), storage.len(), 0));
    let dense = (g.dim() as u128).pow(3);
    let mut alpha = base;
    let mut first = fixed;
    loop {
        if !first {
            if alpha >= fast {
                return Ok(());
            }
            // Overlap shifts so a mode below the QR zero cutoff cannot
            // jump straight into the excluded neighborhood of one.
            alpha = (alpha / f64::EPSILON.sqrt()).min(fast);
            // Reserve a dense shift before pivoting. Debit the installed
            // sparse factors below, so resistive wiring does not consume
            // a dense eigensolve per algebraic unknown at every phase.
            if !alpha.is_finite() || *work + dense > MAX_DENSE_WORK {
                return Err(error("HB Floquet stability undecidable at fast pencil shift").into());
            }
        }
        // A genuine positive pole may coincide with the initial shift.
        // Retry once off that shift before declaring the pencil unresolved.
        let mut step_result = step.driven(pencil, storage, &[], alpha, alpha);
        if first && step_result.is_err() && (2. * alpha).is_finite() {
            alpha *= 2.;
            step_result = step.driven(pencil, storage, &[], alpha, alpha);
        }
        step_result.map_err(|e| error(format!("HB Floquet test requires a stable orbit: {e}")))?;
        if !first {
            *work += step.shift_work(dense);
        }
        // b = alpha/(alpha-s). Slow poles round to b = 1 at fast shifts.
        if any_step_mode(&step.charge, |b| {
            (first || (b - Z::new(1., 0.)).abs() >= 0.5)
                && (1. + GROWTH_TOL * (base / alpha)) * b.norm2()
                    >= b.re - 64. * f64::EPSILON * b.abs()
        })? {
            // Instantaneous growth on a time-varying orbit alone is
            // inconclusive. A fixed pencil gives a continuous-time pole.
            let reason = error("HB Floquet test requires a stable orbit with no unresolved non-decaying mode in its continuous-time poles");
            if fixed
                && any_step_mode(&step.charge, |b| {
                    (first || (b - Z::new(1., 0.)).abs() >= 0.5)
                        && growing_pole(b, GROWTH_TOL * (base / alpha))
                })?
            {
                return Err(Failure::Growing(reason));
            }
            return Err(reason.into());
        }
        if storage.len() == 1 && step.charge[0][0] != Z::default() {
            return Ok(());
        }
        first = false;
    }
}

// VBIC's only charge transfer between these private junctions is
// Qbex = Cje * qdbex * (1 - wbe). The other cross entries are
// controlling voltages of Qbep. Keep all candidates on collapsed layouts.
pub(super) fn filter_vbic_controls(
    c: &super::Circuit,
    instance: usize,
    plates: &mut Vec<(crate::Node, crate::Node)>,
) {
    let Some((recipe, _)) = c.core.recipes.get(instance) else {
        return;
    };
    if !recipe.model.eq_ignore_ascii_case(zams_osdi::VBIC_4T)
        || recipe.model_axis_value("wbe", 1.).ok() != Some(1.)
    {
        return;
    }
    let layout = &c.core.layouts[instance];
    let intrinsic = ["cx", "ci", "bi", "ei"];
    let parasitic = ["bx", "bp", "si"];
    let private = |name| {
        layout
            .internal_rows()
            .any(|i| layout.node_name(i) == Some(name))
    };
    if intrinsic.into_iter().chain(parasitic).all(private) {
        let crosses = |a, b| {
            layout.node_name(a).is_some_and(|s| intrinsic.contains(&s))
                && layout.node_name(b).is_some_and(|s| parasitic.contains(&s))
        };
        plates.retain(|&(p, n)| !crosses(p.0, n.0) && !crosses(n.0, p.0));
    }
}

// PSPNQS103VA stamps terminal ddt currents between pairs of plates.
// NOI is different: its own grounded capacitance also controls equal and
// opposite GP/SI and GP/DI currents. Its column connects the stencils but
// its row must never be included in the terminal KCL. Keep the integrator
// equations separate as well. Use the complete structural plate graph so
// even a shunt smaller than one ulp of a plate anchors the component.
pub(super) fn nqs_groups(c: &super::Circuit) -> Option<Vec<(Vec<usize>, bool)>> {
    let core = &c.core;
    if core.layouts.is_empty()
        || !core.devices.is_empty()
        || !core
            .recipes
            .iter()
            .all(|(r, _)| r.model.eq_ignore_ascii_case("PSPNQS103VA"))
    {
        return None;
    }
    let mut private = vec![false; core.init.len()];
    for layout in core.layouts.iter() {
        let noise = layout.local_names().iter().position(|name| name == "NOI")?;
        private[layout.rows()[noise]] = true;
        for i in layout.internal_rows() {
            if layout.node_name(i)?.starts_with("INT") {
                private[i] = true;
            }
        }
    }
    Some(
        core.groups
            .iter()
            .filter_map(|group| {
                let rows: Vec<_> = group.iter().copied().filter(|&i| !private[i]).collect();
                (rows.len() >= 2).then_some((rows, true))
            })
            .collect(),
    )
}

// An island connected only through uncoupled inductors obeys sum(sign*i)=0.
// Differentiate that exact KCL once and substitute L*i' = Vp-Vn. Replacing
// one winding law by this voltage constraint preserves every finite mode
// and removes the nilpotent chain before any shifted inverse is formed.
pub(super) fn winding_constraints(c: &super::Circuit, plan: &mut super::FloatingPlan<'_>) {
    use crate::circuit::{circuit_components::Stamp, floating_caps};
    use crate::{Node, GROUND};
    let core = &c.core;
    if plan.eliminations.is_empty()
        || core.inductors.len() < 2
        || core.coupled_windings
        || !core.shorts.is_empty()
        || !plan.flux.is_empty()
        || !core.layouts.is_empty()
    {
        return;
    }
    let mut edges = core.caps.clone();
    let mut winding = vec![false; core.linear_branches.len()];
    for law in &core.kvl {
        if core.is_inductor_row(law.row.0) {
            winding[law.voltage_term - 1] = true;
            winding[law.voltage_term] = true;
        }
    }
    c.visit_connections(|stamp, pins| match stamp {
        Stamp::Linear(i) => {
            let (p, n, _, _, _) = core.linear_branches[i];
            if !winding[i] {
                edges.push((p, n));
            }
        }
        Stamp::Device(i) if core.mos1_group.iter().any(|&(id, _)| id == i) => {
            edges.extend(pins.windows(2).map(|p| (p[0], p[1])));
        }
        Stamp::Capacitor | Stamp::Source(_) => {}
        _ => edges.extend(pins.iter().map(|&p| (p, GROUND))),
    });
    for island in floating_caps(core.init.len(), &edges) {
        let inside = |p: Node| island.contains(&p.0);
        let Some(group) = plan
            .eliminations
            .iter()
            .find(|g| g.rows.iter().all(|i| island.contains(i)))
        else {
            continue;
        };
        let mut kcl = Vec::new();
        let mut voltage = std::collections::BTreeMap::new();
        for &(p, n, b, l) in &core.inductors {
            if inside(p) == inside(n) {
                continue;
            }
            let sign = if inside(p) { 1. } else { -1. };
            kcl.push((b.0, sign));
            for (pin, w) in [(p, sign), (n, -sign)] {
                if pin != GROUND {
                    *voltage.entry(pin.0).or_insert(0.) += w / l;
                }
            }
        }
        if kcl.len() >= 2 && kcl.iter().all(|(i, _)| !plan.flux.contains_key(i)) {
            plan.flux.insert(kcl[0].0, voltage.into_iter().collect());
            plan.flux.insert(group.hub, kcl);
        }
    }
}
