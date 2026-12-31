//! High-frequency pole checks on constant and frozen HB pencils.
use super::{
    any_step_mode, error, growing_pole, Assessment, Failure, Jacobian, Matrix, StepScratch,
    GROWTH_TOL, MAX_DENSE_WORK, Z,
};

// Expose small storage directions before estimating the fastest pole. Apply
// the same invertible row and column operations to G and C. This preserves
// the poles and makes C diagonal up to permutation, so the nonzero pivot
// magnitudes are its singular values in these coordinates. Complete pivoting
// keeps both elimination factors bounded by one. Never threshold a pivot.
fn reduce_charge((g, c): &Jacobian, storage: &[usize], shunts: &[Option<f64>]) -> Jacobian {
    let mut flow = g.clone();
    let mut charge = Matrix::new(c.dim());
    let mut sums = shunts.to_vec();
    let mut active = storage.to_vec();
    for &i in storage {
        charge.replace_row(i, c.row(i).to_vec());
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
            break;
        }
        let p = active.swap_remove(k);
        let d = charge.get(p, col);
        let q = charge.row(p).to_vec();
        let f = flow.row(p).to_vec();
        for &i in &active {
            let entry = charge.get(i, col);
            if entry == 0. {
                continue;
            }
            let factor = -entry / d;
            for &(j, v) in &f {
                flow.add(i, j, factor * v);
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
            if let (Some(a), Some(b)) = (sums[i], sums[p]) {
                let sum = a + factor * b;
                sums[i] = Some(sum);
                if col == p {
                    let off = charge
                        .row(i)
                        .iter()
                        .filter(|&&(j, _)| j != i)
                        .map(|&(_, v)| v)
                        .sum::<f64>();
                    charge.add(i, i, -charge.get(i, i));
                    charge.add(i, i, sum - off);
                }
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
    (flow, charge)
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
        reduced = reduce_charge(pencil, storage, shunts);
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
