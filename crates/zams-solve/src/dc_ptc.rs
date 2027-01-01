//! Cold backward Euler continuation. Only the accepted state and charge,
//! and a pattern-checked sparse factor, live across time steps.
use super::*;
use crate::sparse_lu::{CscPattern, GpLu, RefactorStatus, SparseLuBackend};

const MAX_ITERATIONS: usize = 1024;
const MAX_FACTORS: u64 = 768;
const PSEUDO: f64 = 1e-12;
const MAX_STEPS: usize = 160;
const MIN_STEP: f64 = 1e-22;
// Each pass contracts the backward error by the quality of the factor.
// A factor that needs more passes than this is not worth keeping.
const MAX_REFINEMENTS: usize = 5;

#[derive(Default)]
struct Work {
    iterations: usize,
    factors: u64,
    updates: u64,
    cache: Option<Cache>,
    audit: dc_root::Budget,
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
    fn exhausted(&self) -> Option<&'static str> {
        if self.iterations >= MAX_ITERATIONS {
            return Some("iteration budget exhausted");
        }
        // Reserve both the attempted update and a possible automatic repivot.
        (self.factors + self.updates + 2 > MAX_FACTORS).then_some("factorization budget exhausted")
    }

    fn audit<T>(
        &mut self,
        check: impl FnOnce(&mut dc_root::Budget) -> dc_root::Check<T>,
    ) -> dc_root::Check<T> {
        let remaining = MAX_FACTORS - self.factors - self.updates;
        self.audit.restart(remaining);
        let result = check(&mut self.audit);
        self.factors += remaining - self.audit.remaining;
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
        refine(j, rhs, &mut dx, |r| a.lu.solve(r, &mut a.work))?;
        a.valid = true;
        Ok(dx)
    }
}

// A sparse solve of a PEX network can lose the last bits of a small
// branch drop, or most of a femtofarad charge row next to milliohm
// contacts. Refine against the original matrix with the same LU while
// each pass still helps. Never accept a trial above the backward-error
// cap. Return the number of passes.
fn refine(
    j: &Matrix,
    rhs: &[f64],
    dx: &mut [f64],
    mut solve: impl FnMut(&mut [f64]),
) -> Result<usize> {
    let mut eta = j.backward_error(dx, rhs);
    let mut passes = 0;
    let mut residual = vec![0.; rhs.len()];
    while eta.is_finite() && eta > crate::linear::BACKWARD_LIMIT && passes < MAX_REFINEMENTS {
        j.compensated_residual(dx, rhs, &mut residual);
        solve(&mut residual);
        for (x, correction) in dx.iter_mut().zip(&residual) {
            *x += correction;
        }
        passes += 1;
        let previous = std::mem::replace(&mut eta, j.backward_error(dx, rhs));
        if eta > 0.5 * previous {
            break;
        }
    }
    if !eta.is_finite() || eta > crate::linear::BACKWARD_LIMIT {
        return Err(error("PTC linear residual exceeds tolerance"));
    }
    Ok(passes)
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
            if work.exhausted().is_some() {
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
            let balanced = balanced && c.check_island_charge(&x, &q).is_ok();
            let dx = work.solve(&j, &f)?;
            // A node fed only by leakage far below ABSTOL balances at any
            // voltage. Without this test it would be accepted unmoved at
            // every h, and pseudo-time would pass without integrating it.
            if balanced && c.ptc_settled(&x, &dx) {
                return Ok((x, q, iter));
            }
            apply(c, &mut x, dx);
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
        let mut steps = 0;
        let cause = loop {
            if let Some(cause) = work.exhausted() {
                break cause;
            }
            if h < MIN_STEP {
                break "step-size floor reached";
            }
            if steps == MAX_STEPS {
                break "step limit reached";
            }
            steps += 1;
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
                if work.exhausted().is_some() {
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
        };
        Err(error(format!(
            "implicit PTC {cause} ({steps} steps, h={h:e}, {} iterations, {} factorizations)",
            work.iterations,
            work.factors + work.updates
        )))
    }
}

impl Circuit {
    // The Newton correction at a balanced point must also be within the
    // deck's voltage tolerance. The relative term is dc_candidate's
    // allowance for rounding. Branch currents follow from their own KCL.
    fn ptc_settled(&self, x: &[f64], dx: &[f64]) -> bool {
        let vntol = self.core.tolerances[2];
        x.iter().zip(dx).enumerate().all(|(i, (x, dx))| {
            !(self.core.is_dc_voltage_row(i) || self.core.thermal[i])
                || dx.abs() <= self.state_atol(i, vntol) + 1e-10 * x.abs()
        })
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

#[cfg(test)]
mod tests {
    use super::*;

    // Three nodes joined by contacts, with a transconductance that cancels
    // the static load at b, and a floating gate coupled to a and c. The gate
    // row holds femtofarads where the others hold siemens.
    fn gate_system(h: f64, gm: f64) -> Matrix {
        let [a, b, c, gate] = [0, 1, 2, 3];
        let mut j = Matrix::new(4);
        for (i, leak, cap) in [(a, 1e-9, 1e-15), (b, 0., 2e-15), (c, 1e-11, 3e-15)] {
            j.add(i, i, leak + cap / h);
        }
        for (p, n, g) in [(a, b, 1.), (a, c, 10.)] {
            j.add(p, p, g);
            j.add(n, n, g);
            j.add(p, n, -g);
            j.add(n, p, -g);
        }
        j.add(c, b, gm);
        j.add(b, b, -gm);
        j.add(gate, a, -1e-15);
        j.add(gate, c, -1e-15);
        j.add(gate, gate, 3e-15);
        j
    }

    #[test]
    fn floating_gate_charge_row_needs_repeated_refinement() -> Result<()> {
        let rhs = [-3e-7, 1e-9, 1e-9, 1e-16];
        let run = || -> Result<_> {
            // A later pseudo-time step keeps the pivots of an earlier one.
            let mut work = Work::default();
            work.solve(&gate_system(1e-5, 1e-3), &rhs)?;
            let j = gate_system(100., 1.);
            let dx = work.solve(&j, &rhs)?;
            assert!(j.backward_error(&dx, &rhs) <= crate::linear::BACKWARD_LIMIT);

            // Repeat the solve on its final factor to count the passes.
            let a = work.cache.as_mut().unwrap();
            let mut x = rhs.to_vec();
            a.lu.solve(&mut x, &mut a.work);
            assert!(j.backward_error(&x, &rhs) > crate::linear::BACKWARD_LIMIT);
            let mut once = vec![0.; 4];
            j.compensated_residual(&x, &rhs, &mut once);
            a.lu.solve(&mut once, &mut a.work);
            for (v, x) in once.iter_mut().zip(&x) {
                *v += x;
            }
            assert!(j.backward_error(&once, &rhs) > crate::linear::BACKWARD_LIMIT);
            let passes = refine(&j, &rhs, &mut x, |r| a.lu.solve(r, &mut a.work))?;
            assert!((2..=MAX_REFINEMENTS).contains(&passes), "{passes}");
            assert_eq!(x, dx);
            Ok(dx.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run()?, run()?);
        Ok(())
    }

    #[test]
    fn refinement_stops_when_a_pass_no_longer_helps() {
        let diagonal = [1., 1e3, 1e-12, 3e-15];
        let mut j = Matrix::new(4);
        for (i, &g) in diagonal.iter().enumerate() {
            j.add(i, i, g);
        }
        let rhs = [-3e-7, 1e-9, 1e-9, 1e-16];
        for (gain, passes) in [(0., 1), (0.3, 1), (0.9, MAX_REFINEMENTS)] {
            // The error contracts by 1 - gain on each pass.
            let mut dx = vec![0.; 4];
            let mut calls = 0;
            let e = refine(&j, &rhs, &mut dx, |r| {
                calls += 1;
                for (r, g) in r.iter_mut().zip(&diagonal) {
                    *r *= gain / g;
                }
            })
            .unwrap_err();
            assert_eq!(e, error("PTC linear residual exceeds tolerance"));
            assert_eq!(calls, passes, "{gain}");
        }
    }

    #[test]
    fn exhaustion_names_the_budget_that_ran_out() {
        let mut work = Work::default();
        assert_eq!(work.exhausted(), None);
        work.factors = MAX_FACTORS - 1;
        assert_eq!(work.exhausted(), Some("factorization budget exhausted"));
        work.factors = 0;
        work.iterations = MAX_ITERATIONS;
        assert_eq!(work.exhausted(), Some("iteration budget exhausted"));
    }
}
