use crate::abi::{
    ANALYSIS_DC, ANALYSIS_TRAN, ENABLE_LIM, EVAL_RET_FLAG_FINISH, EVAL_RET_FLAG_LIM,
    EVAL_RET_FLAG_STOP, INIT_LIM,
};
use crate::arena::same_state;
use crate::{InstanceEvalOutput, OsdiArena, OsdiError, OsdiStateSnapshot, Result, ScatterMap};

// A synthetic voltage can be outside the model's domain. A guard may
// terminate evaluation before the stamp is complete. Retry the whole
// probe from its entry image, never consume a stopped stamp or mask a
// fatal flag, finite disagreement or replay fault.
pub(crate) fn outside_probe_domain(error: &OsdiError) -> bool {
    match error {
        OsdiError::NonFiniteStamp { .. } => true,
        OsdiError::EvalFailed { flags } => {
            let stop = EVAL_RET_FLAG_FINISH | EVAL_RET_FLAG_STOP;
            flags & stop != 0 && flags & !(stop | EVAL_RET_FLAG_LIM) == 0
        }
        _ => false,
    }
}

// A guard on either side ends refinement at the last mismatch. Without
// one, propagate the guard for a bias retry. Fatal and replay errors win.
pub(crate) fn refinement_pair<T>(
    mut sample: impl FnMut(f64) -> Result<T>,
    hi: f64,
    lo: f64,
    has_mismatch: bool,
) -> Result<Option<(T, T)>> {
    match sample(hi).and_then(|upper| Ok((upper, sample(lo)?))) {
        Ok(pair) => Ok(Some(pair)),
        Err(err) if has_mismatch && outside_probe_domain(&err) => Ok(None),
        Err(err) => Err(err),
    }
}

pub(crate) fn retry_probe<T>(
    original: Result<T>,
    mut retry: impl FnMut(f64) -> Result<T>,
) -> Result<T> {
    if original.as_ref().is_err_and(outside_probe_domain) {
        // Try the opposite polarity, then both signs at smaller and
        // larger magnitudes. Limit extrapolation to two volts.
        // Preserve the usual probe order, then halve down to 2^-16
        // for narrow domains. Both replay biases remain distinct.
        let smaller = (5..=16).flat_map(|shift| {
            let factor = 1. / f64::from(1 << shift);
            [factor, -factor]
        });
        for factor in [-1., 0.5, -0.5, 0.0625, -0.0625, 16., -16., 32., -32.]
            .into_iter()
            .chain(smaller)
        {
            let result = retry(factor);
            if !result.as_ref().is_err_and(outside_probe_domain) {
                return result;
            }
        }
    }
    original
}

impl OsdiArena {
    pub(crate) fn drive_probe(&self, bias: &mut [f64], scale: f64) {
        // Keep private noise and flow unknowns at rest when there are ports.
        let scale = scale.clamp(-2., 2.);
        let ports = &self.scatter().terminal_columns;
        if ports.is_empty() {
            for (i, v) in bias.iter_mut().enumerate() {
                *v = scale / (1 + i) as f64;
            }
        } else {
            for &col in ports {
                bias[col as usize] = scale / (1. + f64::from(col));
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Purity {
    Pure,
    Stateful { reason: String },
}

impl Purity {
    pub(crate) fn from_checks(
        time_independent: bool,
        repeatable: bool,
        bias_independent: bool,
        snapshot_replays: bool,
        limiter_replays: bool,
    ) -> Self {
        let reason = [
            (time_independent, "transient time dependence"),
            (repeatable, "repeated bias"),
            (bias_independent, "A after B"),
            (snapshot_replays, "snapshot replay"),
            (limiter_replays, "limiter replay"),
        ]
        .iter()
        .filter_map(|&(ok, why)| (!ok).then_some(why))
        .collect::<Vec<_>>()
        .join(", ");
        if reason.is_empty() {
            Purity::Pure
        } else {
            Purity::Stateful { reason }
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct PurityReport {
    pub purity: Purity,
    pub num_states: usize,
    /// Compact potentials explicitly declared to share a global translation symmetry.
    /// Finite purity probes cannot establish this for an arbitrary native model.
    pub gauge_slots: Vec<usize>,
    /// No declared or observed time dependence at the probe points. Cross-time
    /// reuse also requires checking [OsdiArena::stamp_may_depend_on_time].
    pub time_independent: bool,
    /// Repeated evaluations agree at fixed bias and limiter inputs.
    pub repeatable: bool,
    /// Returning to A reproduces its output and B leaves no changed limiter state.
    pub bias_independent: bool,
    /// Unlimited DC and transient outputs passed the repeat, bias-history and time probes.
    /// A model may still need a snapshot to roll back Newton limiter state.
    pub unlimited_pure: bool,
    /// Unlimited stamps agree at the same time after different bias, limiter
    /// and time histories. Explicit time dependence is allowed.
    pub unlimited_memoryless: bool,
    pub snapshot_replays: bool,
    pub limiter_replays: bool,
    pub charge_conserved: bool,
    /// Largest absolute electrical charge sum over any probed port, internal potential or temperature column.
    pub max_col_sum: f64,
}

fn write_bits(out: &InstanceEvalOutput<'_>, words: &mut Vec<u64>) {
    words.clear();
    for v in [
        out.f,
        out.q,
        out.jr,
        out.jq,
        out.lim_rhs_resist,
        out.lim_rhs_react,
    ] {
        words.extend(v.iter().map(|v| v.to_bits()))
    }
    words.push(out.limited as u64);
    words.push(out.bound_step.map_or(u64::MAX, f64::to_bits));
}

#[cfg(test)]
pub(crate) fn conservation(scatter: &ScatterMap, jq: &[f64], rel_tol: f64) -> (bool, f64) {
    let (ok, max, _) = column_sums(scatter, jq, rel_tol, |_, _| None);
    (ok, max)
}

// A symmetric negative pair accounts for a two-terminal capacitance.
// Only its positive diagonal excess can return to implicit ground.
// Retain the independent residual check on the coupled network.
fn shunt_charge(
    arena: &OsdiArena,
    jq: &[f64],
    bias: &[f64],
    q: &[f64],
    col: u32,
    excess: f64,
) -> Option<f64> {
    let scatter = arena.scatter();
    let v = *bias.get(col as usize)?;
    // Tied terminals share one loaded residual. Verify reciprocity and
    // diagonal excess per descriptor before summing their predictions.
    let mut storage = 0.;
    let mut predicted = 0.;
    let mut norm = 0.;
    for s in scatter
        .shunts
        .iter()
        .filter(|s| scatter.jacobian[s.diagonal].0 == col)
    {
        // An isolated plate shares the loaded row after a tie, but is
        // excluded from both the column excess and total charge. Its
        // actual Q can be nonlinear and is differentiated separately.
        if s.coupling.is_empty() {
            let charge = arena.isolated_charge(s.diagonal);
            predicted += charge;
            norm += charge.abs();
            continue;
        }
        let mut c = jq[s.diagonal];
        predicted += c * v;
        norm += (c * v).abs();
        for &(k, reverse) in &s.coupling {
            if jq[k] >= 0. || jq[k] != jq[reverse] {
                return None;
            }
            c += jq[k];
            let term = jq[k]
                * bias
                    .get(scatter.jacobian[k].1 as usize)
                    .copied()
                    .unwrap_or(0.);
            predicted += term;
            norm += term.abs();
        }
        if c < 0. {
            return None;
        }
        storage += c;
    }
    (storage > 0.
        && (storage - excess).abs() <= 1e-18 + 1e-9 * storage
        && (predicted - q[col as usize]).abs() <= 1e-18 + 1e-9 * norm)
        .then_some(storage * v)
}

pub(crate) fn charge_balance(
    arena: &OsdiArena,
    jq: &[f64],
    bias: &[f64],
    q: &[f64],
    rel_tol: f64,
) -> (bool, f64, f64) {
    column_sums(arena.scatter(), jq, rel_tol, |col, sum| {
        shunt_charge(arena, jq, bias, q, col, sum)
    })
}

fn column_sums(
    scatter: &ScatterMap,
    jq: &[f64],
    rel_tol: f64,
    shunt: impl Fn(u32, f64) -> Option<f64>,
) -> (bool, f64, f64) {
    let mut ground = 0.;
    let mut ok = true;
    let mut max: f64 = 0.0;
    let entries = &scatter.jacobian;
    for column in scatter
        .charge_entries
        .chunk_by(|&a, &b| entries[a].1 == entries[b].1)
    {
        let mut sum: f64 = 0.0;
        let mut norm: f64 = 0.0;
        for row in column.chunk_by(|&a, &b| entries[a].0 == entries[b].0) {
            let charge: f64 = row.iter().map(|&i| jq[i]).sum();
            sum += charge;
            norm += charge.abs();
        }
        if sum > 1e-18 + rel_tol * norm
            && sum.is_finite()
            && let Some(storage) = shunt(entries[column[0]].1, sum)
        {
            ground -= storage;
            continue;
        }
        ok &= sum.is_finite() && norm.is_finite() && sum.abs() <= 1e-18 + rel_tol * norm;
        max = max.max(if sum.is_finite() {
            sum.abs()
        } else {
            f64::INFINITY
        });
    }
    (ok, max, ground)
}

// Compare each isolated plate before summing tied pins. The centered
// secant has O(h^2) curvature error. Restore the same history on both
// sides so a limiter or a previous probe cannot supply the difference.
fn diagonal_error(
    arena: &mut OsdiArena,
    start: &OsdiStateSnapshot,
    bias: &[f64],
    time: f64,
    flags: u32,
    rel_tol: f64,
) -> Result<f64> {
    let shunts = arena.scatter().shunts.clone();
    let mut trial = bias.to_vec();
    let mut worst = 0_f64;
    for s in shunts.iter().filter(|s| s.coupling.is_empty()) {
        let col = arena.scatter().jacobian[s.diagonal].0 as usize;
        let Some(&v) = bias.get(col) else { continue };
        arena.restore(start)?;
        let c = arena.eval(bias, time, flags)?.jq[s.diagonal];
        let h = 1e-6 * (1. + v.abs());
        let original_span = (v + h) - (v - h);
        let mut sample = |x| -> Result<f64> {
            trial[col] = x;
            arena.restore(start)?;
            arena.eval(&trial, time, flags)?;
            arena.check_probe_stamp()?;
            Ok(arena.isolated_charge(s.diagonal))
        };
        // Reduce curvature without enlarging the roundoff allowance or
        // shrinking past the last resolvable charge difference.
        let mut min_span = 0.;
        let mut error = 0.;
        for step in [h, h / 2., h / 4., h / 8.] {
            let (hi, lo) = (v + step, v - step);
            let span = hi - lo;
            if span <= min_span {
                break;
            }
            let Some((plus, minus)) = refinement_pair(&mut sample, hi, lo, error > 0.)? else {
                break;
            };
            let fd = (plus - minus) / span;
            let roundoff = 16. * f64::EPSILON * plus.abs().max(minus.abs());
            error = (fd - c).abs();
            if !error.is_finite() {
                return Ok(f64::INFINITY);
            }
            if error <= 1e-18 + rel_tol * fd.abs().max(c.abs()) + roundoff / original_span {
                error = 0.;
                break;
            }
            min_span = roundoff / error;
        }
        trial[col] = v;
        worst = worst.max(error);
    }
    Ok(worst)
}

impl PurityReport {
    /// Unlimited evaluations are history independent and snapshots replay exactly.
    pub fn periodic_memoryless(&self) -> bool {
        self.unlimited_pure && self.snapshot_replays
    }

    pub fn require_charge_conservation(&self) -> Result<()> {
        if self.charge_conserved {
            Ok(())
        } else {
            Err(OsdiError::ChargeNotConserved {
                max_col_sum: self.max_col_sum,
            })
        }
    }
    /// Charge column tolerance is 1e-18 F plus `rel_tol` times the column 1-norm.
    pub fn probe(arena: &mut OsdiArena, rel_tol: f64) -> Result<Self> {
        let n = arena.active_nodes();
        let mut a = vec![0.0; n];
        let mut b = vec![0.0; n];
        // Require two distinct finite biases throughout the replay sequence.
        let mut probe = |factor| {
            arena.drive_probe(&mut a, 0.05 * factor);
            arena.drive_probe(&mut b, factor);
            Self::probe_at(arena, &a, &b, rel_tol)
        };
        retry_probe(probe(1.), probe)
    }
    /// Probe at caller-selected biases and restore the entry image on every exit.
    pub fn probe_at(arena: &mut OsdiArena, a: &[f64], b: &[f64], rel_tol: f64) -> Result<Self> {
        arena.with_probe(|arena| Self::measure(arena, a, b, rel_tol))
    }

    fn measure(arena: &mut OsdiArena, a: &[f64], b: &[f64], rel_tol: f64) -> Result<Self> {
        if !rel_tol.is_finite() || rel_tol < 0.0 || (!a.is_empty() && a == b) {
            return Err(OsdiError::InvalidDescriptor(
                "invalid purity probe points or tolerance".into(),
            ));
        }
        let start = arena.snapshot();
        // Exercise 0.5 timestep dependence even without an ABSTIME flag.
        let origin = arena.transient_origin();
        arena.set_transient_origin(Some(0.))?;
        let result = (|| {
            let num_states = arena.num_states();
            let berkeley_limiters =
                arena.has_mx_bypass_layout() && !arena.stamp_may_depend_on_time();
            let mut repeatable = true;
            let mut bias_independent = true;
            let mut snapshot_replays = true;
            let mut time_independent = true;
            let mut unlimited_pure = false;
            let mut unlimited_memoryless = false;
            let mut charge_conserved = true;
            let mut max_col_sum = 0.0_f64;
            // Full evaluations have four node vectors, two Jacobians and two scalar words.
            let words = 4 * arena.active_nodes() + 2 * arena.scatter().jacobian.len() + 2;
            let digest =
                || Vec::with_capacity(words + if berkeley_limiters { num_states } else { 0 });
            let mut sequence = [digest(), digest(), digest()];
            let mut saved = [digest(), digest(), digest()];
            let mut reference = digest();
            let mut scratch = digest();
            let mut state_a = vec![0.0; num_states];
            let mut sample = |arena: &mut OsdiArena,
                              v: &[f64],
                              time,
                              flags,
                              dst: Option<&mut Vec<u64>>|
             -> Result<bool> {
                let out = arena.eval(v, time, flags)?;
                if let Some(dst) = dst {
                    write_bits(&out, dst);
                }
                let limited = out.limited;
                let (ok, sum, _) = arena.charge_balance(v, None, rel_tol);
                charge_conserved &= ok;
                max_col_sum = max_col_sum.max(sum);
                arena.check_probe_stamp()?;
                Ok(limited)
            };
            for limit in [0, ENABLE_LIM] {
                let mut repeats = true;
                let mut independent_of_bias_history = true;
                // Speculative evaluations never exercise state latched on accept
                // or at an event. Explicit abstime alone can still be periodic.
                let no_accept_or_events = !arena.has_accept() && !arena.has_events();
                let mut independent_of_time = !arena.model_uses_abstime() && no_accept_or_events;
                let mut independent_of_time_history = num_states == 0 || no_accept_or_events;
                let mut first_tran_time = None;
                for (mode, time) in [
                    (ANALYSIS_DC, 0.0),
                    (ANALYSIS_TRAN, 1e-9),
                    (ANALYSIS_TRAN, 2e-9),
                ] {
                    let flags = mode | limit;
                    arena.restore(&start)?;
                    sample(arena, a, time, flags, Some(&mut sequence[0]))?;
                    if limit != 0 {
                        state_a.copy_from_slice(arena.state_values());
                    }
                    sample(arena, b, time, flags, Some(&mut sequence[1]))?;
                    if limit != 0 {
                        // B can change the next Newton iterate's limiter input
                        // even when this particular return bias needs no clamp.
                        independent_of_bias_history &= same_state(&state_a, arena.state_values());
                    }
                    sample(arena, a, time, flags, Some(&mut sequence[2]))?;
                    independent_of_bias_history &= sequence[2] == sequence[0];

                    arena.restore(&start)?;
                    for (bias, expected) in [a, b, a].into_iter().zip(&sequence) {
                        sample(arena, bias, time, flags, Some(&mut scratch))?;
                        snapshot_replays &= scratch == *expected;
                    }
                    if limit == 0 {
                        // Newton visits can write private data even if SAMPLE
                        // never writes it and the limited outputs are repeatable.
                        arena.restore(&start)?;
                        sample(arena, a, time, mode | ENABLE_LIM, None)?;
                        sample(arena, b, time, mode | ENABLE_LIM, None)?;
                        sample(arena, a, time, mode, Some(&mut scratch))?;
                        independent_of_bias_history &= scratch == sequence[0];
                    }
                    // History may only show up while conducting at B.
                    arena.restore(&start)?;
                    sample(arena, b, time, flags, Some(&mut reference))?;
                    if limit == 0 {
                        independent_of_bias_history &= reference == sequence[1];
                    } else {
                        // Hold limiter inputs fixed to isolate private history.
                        arena.restore_state_values(start.state_values());
                    }
                    sample(arena, b, time, flags, Some(&mut scratch))?;
                    repeats &= scratch == reference;
                    if limit == 0 {
                        arena.restore(&start)?;
                        sample(arena, b, time, mode | ENABLE_LIM, None)?;
                        sample(arena, b, time, mode, Some(&mut scratch))?;
                        independent_of_bias_history &= scratch == reference;
                    }
                    arena.restore(&start)?;
                    let clamped = sample(arena, a, time, flags, None)?;
                    sample(arena, a, time, flags, Some(&mut scratch))?;
                    // Even an unclamped Berkeley visit can change the next
                    // gate limiter's inputs (von and the sign of Vds). If A
                    // changes, test it with the same 12 inputs, leaving private
                    // history intact. Keep the unreset pair for the time test.
                    if berkeley_limiters
                        && unlimited_pure
                        && limit != 0
                        && (clamped || scratch != sequence[0])
                        && !same_state(&state_a, start.state_values())
                    {
                        independent_of_bias_history = false;
                        arena.restore_state_values(start.state_values());
                        sample(arena, a, time, flags, Some(&mut reference))?;
                        repeats &=
                            reference == sequence[0] && same_state(&state_a, arena.state_values());
                    } else {
                        repeats &= scratch == sequence[0];
                    }

                    if mode == ANALYSIS_TRAN {
                        if let Some(first_time) = first_tran_time {
                            independent_of_time &= saved == sequence;
                            // Compare two visits to A with and without an advance
                            // in time. A model can update history only on a time step.
                            let mut step =
                                |arena: &mut OsdiArena, dst: &mut Vec<u64>| -> Result<()> {
                                    arena.restore(&start)?;
                                    sample(arena, a, first_time, flags, None)?;
                                    sample(arena, a, time, flags, Some(dst))?;
                                    Ok(())
                                };
                            step(arena, &mut reference)?;
                            independent_of_time_history &= reference == scratch;
                            independent_of_time &= independent_of_time_history;
                            step(arena, &mut scratch)?;
                            snapshot_replays &= scratch == reference;
                        } else {
                            first_tran_time = Some(time);
                            std::mem::swap(&mut saved, &mut sequence);
                        }
                    }
                }
                if limit == 0 {
                    unlimited_memoryless =
                        repeats && independent_of_bias_history && independent_of_time_history;
                    unlimited_pure = unlimited_memoryless && independent_of_time;
                }
                repeatable &= repeats;
                bias_independent &= independent_of_bias_history;
                time_independent &= independent_of_time;
            }
            if arena.scatter().shunts.iter().any(|s| s.coupling.is_empty()) {
                for (mode, time) in [
                    (ANALYSIS_DC, 0.),
                    (ANALYSIS_TRAN, 1e-9),
                    (ANALYSIS_TRAN, 2e-9),
                ] {
                    for bias in [a, b] {
                        let error = diagonal_error(arena, &start, bias, time, mode, rel_tol)?;
                        charge_conserved &= error == 0.;
                        max_col_sum = max_col_sum.max(error);
                    }
                }
            }
            arena.restore(&start)?;
            let seq = |arena: &mut OsdiArena, dst: &mut [Vec<u64>; 3]| -> Result<()> {
                for (i, v) in [a, b, a].into_iter().enumerate() {
                    let flags = ANALYSIS_DC | ENABLE_LIM | if i == 0 { INIT_LIM } else { 0 };
                    write_bits(&arena.eval(v, 0.0, flags)?, &mut dst[i]);
                    if berkeley_limiters {
                        // A clean restart must reproduce the next inputs too.
                        dst[i].extend(arena.state_values().iter().map(|v| v.to_bits()));
                    }
                    arena.check_probe_stamp()?;
                }
                Ok(())
            };
            seq(arena, &mut saved)?;
            seq(arena, &mut sequence)?;
            let limiter_replays = sequence == saved;
            let purity = Purity::from_checks(
                time_independent,
                repeatable,
                bias_independent,
                snapshot_replays,
                limiter_replays,
            );
            Ok(Self {
                purity,
                num_states,
                gauge_slots: Vec::new(),
                time_independent,
                repeatable,
                bias_independent,
                unlimited_pure,
                unlimited_memoryless,
                snapshot_replays,
                limiter_replays,
                charge_conserved,
                max_col_sum,
            })
        })();
        arena.set_transient_origin(origin)?;
        arena.restore(&start)?;
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{InstanceBuilder, OsdiLibrary, ParamScope, mock};

    fn fixture(source: &str, flags: &[&str], model: &str) -> InstanceBuilder {
        let dir = mock::build_dir();
        mock::compile(&dir, source, "purity", flags, true);
        // SAFETY: these audited fixtures use scalar state and descriptor-declared pointers.
        let lib = unsafe { OsdiLibrary::load(dir.join("purity.osdi")) }.unwrap();
        lib.instance(model).unwrap()
    }

    const PURE: PurityReport = PurityReport {
        purity: Purity::Pure,
        num_states: 0,
        gauge_slots: Vec::new(),
        time_independent: true,
        repeatable: true,
        bias_independent: true,
        unlimited_pure: true,
        unlimited_memoryless: true,
        snapshot_replays: true,
        limiter_replays: true,
        charge_conserved: true,
        max_col_sum: 0.0,
    };

    #[test]
    fn pure_resistor_report() {
        let mut arena = fixture("mock_resistor.c", &[], "resistor")
            .setup(300., &[0, 1], 2)
            .unwrap();
        let report = PurityReport::probe_at(&mut arena, &[0., 0.], &[1., 0.], 1e-9).unwrap();
        assert_eq!(report, PURE);
    }

    #[test]
    fn stateful_mos_report() {
        let mut builder = fixture("mock_mos4.c", &[], "mos4");
        builder
            .set_int_param(ParamScope::Instance, "stateful_mode", 1)
            .unwrap();
        let mut arena = builder.setup(300., &[0, 1, 2, 3], 4).unwrap();
        let report =
            PurityReport::probe_at(&mut arena, &[0.; 4], &[0.5, 1., 0., 0.], 1e-9).unwrap();
        assert_eq!(
            report,
            PurityReport {
                purity: Purity::Stateful {
                    reason: "repeated bias, A after B, limiter replay".into(),
                },
                num_states: 1,
                repeatable: false,
                bias_independent: false,
                unlimited_pure: false,
                unlimited_memoryless: false,
                limiter_replays: false,
                ..PURE
            }
        );
    }

    #[test]
    fn delayed_resistive_stamp_needs_revalidation_after_purity_probes() {
        let mut arena = fixture("mock_time_resistor.c", &[], "resistor")
            .setup(300., &[0, 1], 2)
            .unwrap();
        assert!(!arena.reactive_entries().any(|active| active));
        assert!(!arena.reactive_residuals().any(|active| active));
        assert!(arena.purity_report().time_independent);
        assert!(arena.stamp_may_depend_on_time());
        let mut stamp = |time| {
            let out = arena.eval(&[-0., 0.], time, ANALYSIS_TRAN).unwrap();
            (out.f[0].to_bits(), out.jr[0].to_bits())
        };
        let initial = stamp(1.);
        let slope = stamp(2.);
        let current = stamp(3.);
        assert_eq!(initial.0, slope.0);
        assert_ne!(initial.1, slope.1);
        assert_ne!(slope.0, current.0);
        assert_eq!(slope.1, current.1);
        assert_eq!(
            arena.snapshot().prev_solve()[0].to_bits(),
            (-0_f64).to_bits()
        );
    }

    #[test]
    fn declared_abstime_outside_probe_window_report() {
        let mut arena = fixture(
            "mock_compat.c",
            &["-DMINOR=4", "-DSTRIDE=352", "-DFLAGS=1"],
            "resistor_2",
        )
        .setup_with_report(300., &[0, 1], 2, 300.15, Some(&PURE))
        .unwrap();
        assert!(arena.model_uses_abstime());
        assert!(!arena.purity_report().time_independent);
        assert!(arena.stamp_may_depend_on_time());
        let report = PurityReport::probe_at(&mut arena, &[0., 0.], &[1., 0.], 1e-9).unwrap();
        assert_eq!(
            report,
            PurityReport {
                purity: Purity::Stateful {
                    reason: "transient time dependence".into(),
                },
                time_independent: false,
                unlimited_pure: false,
                ..PURE
            }
        );
    }
}
