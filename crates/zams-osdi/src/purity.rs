use crate::abi::{ANALYSIS_DC, ANALYSIS_TRAN, ENABLE_LIM, INIT_LIM};
use crate::{InstanceEvalOutput, OsdiArena, OsdiError, Result, ScatterMap};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Purity {
    Pure,
    Stateful { reason: String },
}

#[derive(Debug, Clone, PartialEq)]
pub struct PurityReport {
    pub purity: Purity,
    pub num_states: usize,
    /// Compact potentials explicitly declared to share a global translation symmetry.
    /// Finite purity probes cannot establish this for an arbitrary native model.
    pub gauge_slots: Vec<usize>,
    pub time_independent: bool,
    pub repeatable: bool,
    /// Returning to A reproduces its output and B leaves no changed limiter state.
    pub bias_independent: bool,
    /// Unlimited DC and transient outputs passed the repeat, bias-history and time probes.
    /// A model may still need a snapshot to roll back Newton limiter state.
    pub unlimited_pure: bool,
    pub snapshot_replays: bool,
    pub limiter_replays: bool,
    pub charge_conserved: bool,
    /// Largest absolute electrical charge sum over any probed port, internal potential or temperature column.
    pub max_col_sum: f64,
}

fn bits(out: &InstanceEvalOutput<'_>) -> Vec<u64> {
    let mut words = Vec::new();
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
    words
}

pub(crate) fn conservation(scatter: &ScatterMap, jq: &[f64], rel_tol: f64) -> (bool, f64) {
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
        ok &= sum.is_finite() && norm.is_finite() && sum.abs() <= 1e-18 + rel_tol * norm;
        max = max.max(if sum.is_finite() {
            sum.abs()
        } else {
            f64::INFINITY
        });
    }
    (ok, max)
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
        // Drive the ports. Internal unknowns can be branch currents or auxiliary
        // noise voltages (e.g. PSP103 NOI), with zero external excitation.
        let mut a = vec![0.0; n];
        let mut b = vec![0.0; n];
        let mut drive = |i: usize| {
            a[i] = 0.05 / (1 + i) as f64;
            b[i] = 1.0 / (1 + i) as f64;
        };
        let ports = &arena.scatter().terminal_columns;
        if ports.is_empty() {
            // With no connected ports, exercise the remaining local unknowns.
            (0..n).for_each(drive);
        } else {
            for &port in ports {
                drive(port as usize);
            }
        }
        Self::probe_at(arena, &a, &b, rel_tol)
    }
    /// Probe at caller-selected biases and restore the entry image on every exit.
    pub fn probe_at(arena: &mut OsdiArena, a: &[f64], b: &[f64], rel_tol: f64) -> Result<Self> {
        if !rel_tol.is_finite() || rel_tol < 0.0 || (!a.is_empty() && a == b) {
            return Err(OsdiError::InvalidDescriptor(
                "invalid purity probe points or tolerance".into(),
            ));
        }
        let start = arena.snapshot();
        let result = (|| {
            let num_states = arena.num_states();
            let mut repeatable = true;
            let mut bias_independent = true;
            let mut snapshot_replays = true;
            let mut time_independent = true;
            let mut unlimited_pure = false;
            let mut charge_conserved = true;
            let mut max_col_sum = 0.0_f64;
            let mut sample = |arena: &mut OsdiArena, v: &[f64], time, flags| -> Result<Vec<u64>> {
                let out = arena.eval(v, time, flags)?;
                let (ok, sum) = conservation(out.scatter, out.jq, rel_tol);
                charge_conserved &= ok;
                max_col_sum = max_col_sum.max(sum);
                Ok(bits(&out))
            };
            for limit in [0, ENABLE_LIM] {
                let mut repeats = true;
                let mut independent_of_bias_history = true;
                let mut independent_of_time = true;
                let mut first_tran = None;
                for (mode, time) in [
                    (ANALYSIS_DC, 0.0),
                    (ANALYSIS_TRAN, 1e-9),
                    (ANALYSIS_TRAN, 2e-9),
                ] {
                    let flags = mode | limit;
                    arena.restore(&start)?;
                    let at_a = sample(arena, a, time, flags)?;
                    let state_a = arena.state_values().to_vec();
                    let at_b = sample(arena, b, time, flags)?;
                    if limit != 0 {
                        // B can change the next Newton iterate's limiter input
                        // even when this particular return bias needs no clamp.
                        independent_of_bias_history &= state_a
                            .iter()
                            .zip(arena.state_values())
                            .all(|(a, b)| a.to_bits() == b.to_bits());
                    }
                    let back_at_a = sample(arena, a, time, flags)?;
                    independent_of_bias_history &= back_at_a == at_a;

                    let sequence = [at_a, at_b, back_at_a];
                    arena.restore(&start)?;
                    for (bias, expected) in [a, b, a].into_iter().zip(&sequence) {
                        snapshot_replays &= sample(arena, bias, time, flags)? == *expected;
                    }
                    if limit == 0 {
                        // Newton visits can write private data even if SAMPLE
                        // never writes it and the limited outputs are repeatable.
                        arena.restore(&start)?;
                        sample(arena, a, time, mode | ENABLE_LIM)?;
                        sample(arena, b, time, mode | ENABLE_LIM)?;
                        independent_of_bias_history &= sample(arena, a, time, mode)? == sequence[0];
                    }
                    // History may only show up while conducting at B.
                    arena.restore(&start)?;
                    let first_b = sample(arena, b, time, flags)?;
                    if limit == 0 {
                        independent_of_bias_history &= first_b == sequence[1];
                    } else {
                        // Hold limiter inputs fixed to isolate private history.
                        arena.restore_state_values(start.state_values());
                    }
                    repeats &= sample(arena, b, time, flags)? == first_b;
                    if limit == 0 {
                        arena.restore(&start)?;
                        sample(arena, b, time, mode | ENABLE_LIM)?;
                        independent_of_bias_history &= sample(arena, b, time, mode)? == first_b;
                    }
                    arena.restore(&start)?;
                    sample(arena, a, time, flags)?;
                    let repeated_a = sample(arena, a, time, flags)?;
                    repeats &= repeated_a == sequence[0];

                    if mode == ANALYSIS_TRAN {
                        if let Some((first_time, first)) = &first_tran {
                            independent_of_time &= *first == sequence;
                            // Compare two visits to A with and without an advance
                            // in time. A model can update history only on a time step.
                            let mut step = |arena: &mut OsdiArena| -> Result<_> {
                                arena.restore(&start)?;
                                sample(arena, a, *first_time, flags)?;
                                sample(arena, a, time, flags)
                            };
                            let advanced_a = step(arena)?;
                            independent_of_time &= advanced_a == repeated_a;
                            snapshot_replays &= step(arena)? == advanced_a;
                        } else {
                            first_tran = Some((time, sequence));
                        }
                    }
                }
                if limit == 0 {
                    unlimited_pure = repeats && independent_of_bias_history && independent_of_time;
                }
                repeatable &= repeats;
                bias_independent &= independent_of_bias_history;
                time_independent &= independent_of_time;
            }
            arena.restore(&start)?;
            let seq = |arena: &mut OsdiArena| -> Result<Vec<Vec<u64>>> {
                [a, b, a]
                    .iter()
                    .enumerate()
                    .map(|(i, v)| {
                        Ok(bits(&arena.eval(
                            v,
                            0.0,
                            ANALYSIS_DC | ENABLE_LIM | if i == 0 { INIT_LIM } else { 0 },
                        )?))
                    })
                    .collect()
            };
            let first = seq(arena)?;
            let limiter_replays = seq(arena)? == first;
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
            let purity = if reason.is_empty() {
                Purity::Pure
            } else {
                Purity::Stateful { reason }
            };
            Ok(Self {
                purity,
                num_states,
                gauge_slots: Vec::new(),
                time_independent,
                repeatable,
                bias_independent,
                unlimited_pure,
                snapshot_replays,
                limiter_replays,
                charge_conserved,
                max_col_sum,
            })
        })();
        arena.restore(&start)?;
        result
    }
}
