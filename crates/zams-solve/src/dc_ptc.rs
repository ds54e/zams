//! Cold backward Euler continuation. Only the accepted state and charge,
//! and a pattern-checked sparse factor, live across time steps.
use super::*;
use crate::sparse_lu::{CscPattern, GpLu, RefactorStatus, SparseLuBackend};

const MAX_ITERATIONS: usize = 1024;
const MAX_FACTORS: u64 = 768;
const PSEUDO: f64 = 1e-12;

#[derive(Default)]
struct Work {
    iterations: usize,
    factors: u64,
    updates: u64,
    cache: Option<Cache>,
}

struct Cache {
    pattern: Matrix,
    slots: Vec<usize>,
    values: Vec<f64>,
    lu: GpLu,
    work: Vec<f64>,
    valid: bool,
}

impl Cache {
    fn new(j: &Matrix) -> Result<Self> {
        let map = CscPattern::from_matrix(j)?;
        Ok(Self {
            pattern: j.clone(),
            slots: map.csr_to_csc,
            values: vec![0.; j.nnz()],
            lu: GpLu::analyze(&map.pattern)?,
            work: vec![0.; j.dim()],
            valid: false,
        })
    }
}

impl Work {
    fn exhausted(&self) -> bool {
        // Reserve both the attempted update and a possible automatic repivot.
        self.iterations >= MAX_ITERATIONS || self.factors + self.updates + 2 > MAX_FACTORS
    }

    fn audit<T>(
        &mut self,
        check: impl FnOnce(&mut dc_root::Budget) -> dc_root::Check<T>,
    ) -> dc_root::Check<T> {
        let remaining = MAX_FACTORS - self.factors - self.updates;
        let mut budget = dc_root::Budget(remaining);
        let result = check(&mut budget);
        self.factors += remaining - budget.0;
        result
    }

    fn solve(&mut self, j: &Matrix, rhs: &[f64]) -> Result<Vec<f64>> {
        if self
            .cache
            .as_ref()
            .is_none_or(|a| !a.pattern.same_pattern(j))
        {
            self.cache = Some(Cache::new(j)?);
        }
        let a = self.cache.as_mut().unwrap();
        let entries = (0..j.dim()).flat_map(|i| j.row(i));
        for (&slot, &(_, v)) in a.slots.iter().zip(entries) {
            a.values[slot] = v;
        }
        if std::mem::take(&mut a.valid) {
            self.updates += 1;
            let status = a.lu.refactor(&a.values);
            if !matches!(status, Ok(RefactorStatus::Reused)) {
                self.factors += 1;
            }
            status?;
        } else {
            self.factors += 1;
            a.lu.factor(&a.values)?;
        }
        if a.lu.ptc_growth() {
            if self.factors + self.updates >= MAX_FACTORS {
                return Err(error("PTC factorization budget exhausted"));
            }
            self.factors += 1;
            a.lu.ptc_repivot()?;
        }
        let mut dx = rhs.to_vec();
        a.lu.solve(&mut dx, &mut a.work);
        // A sparse solve of a PEX network can lose the last bits of
        // a small branch drop. Refine against the original matrix with
        // the same LU. Never accept a trial above the backward-error cap.
        let mut eta = j.backward_error(&dx, rhs);
        if eta.is_finite() && eta > crate::linear::BACKWARD_LIMIT {
            let mut residual = vec![0.; rhs.len()];
            j.compensated_residual(&dx, rhs, &mut residual);
            a.lu.solve(&mut residual, &mut a.work);
            for (x, correction) in dx.iter_mut().zip(residual) {
                *x += correction;
            }
            eta = j.backward_error(&dx, rhs);
        }
        if !eta.is_finite() || eta > crate::linear::BACKWARD_LIMIT {
            return Err(error("PTC linear residual exceeds tolerance"));
        }
        a.valid = true;
        Ok(dx)
    }
}

impl DcSearch<'_> {
    // Both positions in the recovery order must restore the same native
    // image, including on failure. Only the audited endpoint earns stage 7.
    pub(super) fn try_ptc(
        &self,
        guess: &[f64],
        require_rank: bool,
        diagnostic: &mut String,
    ) -> Result<Option<Vec<f64>>> {
        let c = self.circuit;
        self.resume()?;
        let result = self.ptc_stage(guess, require_rank);
        self.resume()?;
        match result {
            Err(e) if is_fatal_osdi_error(&e) => Err(e),
            Ok(root) => Ok(Some(root)),
            Err(e) => {
                // Keep the original error for generic native limiters.
                if c.implicit_ptc
                    || !c.traits().osdi
                    || !c.core.mos1_group.is_empty()
                    || c.core
                        .recipes
                        .iter()
                        .any(|(r, _)| dc_root::native_mos(&r.model))
                {
                    diagnostic.push_str(&format!("; PTC: {e}"));
                }
                Ok(None)
            }
        }
    }

    pub(super) fn ptc_stage(&self, guess: &[f64], require_rank: bool) -> Result<Vec<f64>> {
        let c = self.circuit;
        c.record_stage("implicit_ptc", || self.implicit_ptc(guess, require_rank))
            .inspect(|_| {
                let mut w = c.workspace.lock().unwrap();
                w.dc_stats.stage = 7;
                w.dc_stats.portfolio_index = None;
            })
    }

    pub(super) fn implicit_ptc(&self, _seed: &[f64], require_rank: bool) -> Result<Vec<f64>> {
        check_stop(self.stop)?;
        // A shallow view retains the caller's workspace, model history
        // and switch state. Release only holds appended by charge closure.
        let mut caller = self.circuit.clone();
        let mut terms = DcTerms {
            swept: self.terms.swept,
            swept2: self.terms.swept2,
            waveform_bias: self.terms.waveform_bias,
            clamp_ic: self.terms.clamp_ic,
            ..DcTerms::CLEAN
        };
        if let Some(count) = self.terms.physical_ic_count {
            caller.active_clamps = Some(caller.dc_clamps()[..count].into());
            terms.clamp_ic = count != 0;
        }
        let mut cold = caller.worker_without_probes(&[])?;
        cold.disable_adjoint_bypass()?;
        let path = DcSearch::with_history(
            &cold,
            self.t,
            self.backend,
            terms,
            self.stop,
            cold.sweep_snapshot(),
        );
        let mut work = Work::default();
        let result = path.continue_dc(&mut work, require_rank, &caller);
        let mut w = self.circuit.workspace.lock().unwrap();
        w.lu_calls.0 += work.factors;
        w.lu_calls.1 += work.updates;
        w.dc_stats.iterations += work.iterations;
        result
    }

    #[cfg(test)]
    pub(super) fn implicit_step(
        &self,
        old: &[f64],
        q0: &[f64],
        h: f64,
    ) -> Result<(Vec<f64>, Vec<f64>, usize)> {
        self.step(&mut Work::default(), old, q0, h, &passive(self.circuit))
    }

    fn step(
        &self,
        work: &mut Work,
        old: &[f64],
        q0: &[f64],
        h: f64,
        modes: &[dc_root::Mode],
    ) -> Result<(Vec<f64>, Vec<f64>, usize)> {
        let c = self.circuit;
        assert!(modes
            .windows(2)
            .all(|pair| pair[0].index() < pair[1].index()));
        let mut x = old.to_vec();
        for iter in 0..16 {
            if work.exhausted() {
                break;
            }
            work.iterations += 1;
            let (mut f, mut scale) = self.sample(&x)?;
            let mut j = self.tangent(&x)?;
            self.resume()?;
            let q = c.charges_at(self.t, &x)?;
            self.resume()?;
            let cap = c.capacitance(self.t, &x)?;
            let mut balanced = true;
            for mode in modes {
                balanced &= mode.stamp(&x, &q, &cap, &mut j, &mut f);
            }
            for i in 0..x.len() {
                // Both physical C/h and the artificial diagonal have
                // conductance units. Neither belongs in a Coulomb row.
                if c.is_charge_row(i)
                    || modes.binary_search_by_key(&i, dc_root::Mode::index).is_ok()
                {
                    continue;
                }
                if !(self.terms.clamp_ic && c.dc_clamps().contains(&Node(i))) {
                    let mut dq = q[i] - q0[i];
                    for &(col, v) in cap.row(i) {
                        j.add(i, col, v / h);
                    }
                    if c.core.is_dc_voltage_row(i) && c.core.representative(Node(i)) == Node(i) {
                        dq += PSEUDO * (x[i] - old[i]);
                        j.add(i, i, PSEUDO / h);
                    }
                    f[i] += dq / h;
                    scale[i] += (dq / h).abs();
                }
                balanced &= c.search_row_balanced(i, f[i], scale[i]);
            }
            // The incident plate charge can be much smaller than the
            // gate tangent used by Mode::stamp. Finish that correction
            // here before advancing history or probing the DC endpoint.
            if balanced && c.check_island_charge(&x, &q).is_ok() {
                return Ok((x, q, iter));
            }
            apply(c, &mut x, work.solve(&j, &f)?);
        }
        Err(error("implicit PTC Newton limit"))
    }

    fn continue_dc(
        &self,
        work: &mut Work,
        require_rank: bool,
        caller: &Circuit,
    ) -> Result<Vec<f64>> {
        let c = self.circuit;
        let mut old = vec![0.; c.core.init.len()];
        for &node in &c.core.ic_nodes {
            old[node.0] = c.core.init[node.0];
        }
        let mut modes = passive(c);
        let mut q0 = c.charges_at(self.t, &old)?;
        let mut h = 1e-10_f64;
        for _ in 0..160 {
            if work.exhausted() || h < 1e-22 {
                break;
            }
            let (mut x, q, iter) = match self.step(work, &old, &q0, h, &modes) {
                Ok(step) => step,
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(_) => {
                    // Discard the whole Newton trajectory. The next step
                    // starts from the last accepted (x,Q) and cold image.
                    h *= 0.25;
                    continue;
                }
            };
            old.clone_from(&x);
            q0 = q;
            h = (h * if iter <= 4 {
                2.
            } else if iter <= 9 {
                1.25
            } else {
                0.5
            })
            .min(1e9);

            // Never use a partial polish as the next time step's history.
            // Strongly coupled storage can still be moving below ABSTOL.
            for _ in 0..8 {
                if work.exhausted() {
                    break;
                }
                work.iterations += 1;
                self.resume()?;
                if !c.dc_balanced(self.t, &x, self.terms)? {
                    break;
                }
                self.resume()?;
                let probe = work
                    .audit(|budget| dc_root::probe(c, self.t, &x, self.terms, budget))
                    .map_err(error)?;
                // The audit can describe passive null modes even under
                // strict DC policy. Only a planned island or a certified
                // cutoff diffusion has authority to replace KCL here.
                if probe
                    .modes
                    .iter()
                    .any(|m| !m.cutoff && !c.is_charge_row(m.index()))
                {
                    return Err(error("unplanned floating DC node"));
                }
                modes = probe.modes;
                apply(c, &mut x, probe.dx);
                if probe.verdict.is_err() {
                    continue;
                }
                self.resume()?;
                // The independent endpoint audit belongs to the original
                // circuit, including its physical IC list and native history.
                let Ok(report) = work.audit(|budget| {
                    caller.accept_dc_root_with_budget(self.t, &x, self.terms, budget)
                }) else {
                    continue;
                };
                if require_rank && report.index_two {
                    return Err(error("PTC requires an index-one operating point"));
                }
                if !self.stable_feedback(&self.tangent(&x)?) {
                    return Err(error("unstable differential mode after PTC"));
                }
                return Ok(x);
            }
        }
        Err(error(format!(
            "implicit PTC budget exhausted ({} iterations, {} factorizations)",
            work.iterations,
            work.factors + work.updates
        )))
    }
}

fn passive(c: &Circuit) -> Vec<dc_root::Mode> {
    let mut modes: Vec<_> = c
        .charge_closure
        .iter()
        .flat_map(|plan| plan.components.iter().map(dc_root::Mode::passive))
        .collect();
    modes.sort_unstable_by_key(dc_root::Mode::index);
    modes
}

fn apply(c: &Circuit, x: &mut [f64], dx: Vec<f64>) {
    // A disconnected high-gain driver can move many volts even with
    // arbitrarily small h. Limit the step at the actual device pins
    // in the coupled solve, so linear feed voltages cannot stall it.
    let excursion = match c
        .charge_closure
        .as_ref()
        .and_then(|p| p.coupled_terminals.as_deref())
    {
        Some(pins) => c.excursion_by(|i| if pins[i] { dx[i] } else { 0. }),
        None => c.excursion(&dx),
    };
    let damping = 1. / excursion.max(1.);
    for (v, d) in x.iter_mut().zip(dx) {
        *v = corrected(*v, damping * d);
    }
}
