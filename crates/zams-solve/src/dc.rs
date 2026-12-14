//! Globalization of the static MNA solve. Continuation parameters and pseudo-time
//! affect the search only. Every exit goes through the original DC equations.
use super::*;
use crate::integrate::NativeImage;
use std::sync::atomic::Ordering;

pub(super) type Blocks = Vec<Vec<(usize, usize)>>;

// Sum a linear leaf's KCL into its neighbour before adding device
// tangents. This removes the series conductance from the neighbour's
// diagonal, so even a junction conductance below one ulp survives.
// The leaf equation itself still determines the actual voltage drop.
#[derive(Debug)]
pub(super) struct Leaf {
    row: usize,
    parent: usize,
    diagonal: usize,
    coupling: usize,
    reduced_diagonal: f64,
}

impl Leaf {
    pub(super) fn find(core: &Core, pattern: &Matrix) -> Vec<Self> {
        if core.traits.osdi || core.devices.is_empty() || !core.shorts.is_empty() {
            return Vec::new();
        }
        let mut nonlinear = vec![false; pattern.dim()];
        for node in core
            .devices
            .iter()
            .flat_map(|d| d.0.nodes())
            .copied()
            .chain(core.diodes.iter().flat_map(|d| [d.p, d.n]))
        {
            if node != GROUND {
                nonlinear[node.0] = true;
            }
        }
        // Count physical connections before rounding the matrix. Even a
        // shunt invisible in the assembled diagonal disqualifies a leaf.
        let mut connections = vec![0usize; pattern.dim()];
        for &(p, n, c, d, _) in &core.linear_branches {
            for node in [p, n, c, d] {
                if node != GROUND {
                    connections[node.0] += 1;
                }
            }
        }
        let mut leaves = Vec::new();
        for &(p, n, r) in &core.resistors {
            if p == GROUND || n == GROUND || nonlinear[p.0] == nonlinear[n.0] {
                continue;
            }
            let (row, parent) = if nonlinear[p.0] {
                (n.0, p.0)
            } else {
                (p.0, n.0)
            };
            let g = 1. / r;
            if connections[row] == 2
                && pattern.row(row).len() == 2
                && core.g.get(row, row) == g
                && core.g.get(row, parent) == -g
                && core.g.get(parent, row) == -g
                && core.g.get(parent, parent) != 0.
            {
                connections[row] = 0;
                leaves.push(Self {
                    row,
                    parent,
                    diagonal: pattern.slot(parent, parent),
                    coupling: pattern.slot(parent, row),
                    reduced_diagonal: 0.,
                });
            }
        }
        if !leaves.is_empty() {
            // Reassemble without the eliminated branches. Subtracting g
            // from the rounded diagonal loses sub-ulp drain leakage.
            let mut diagonal = vec![0.; pattern.dim()];
            for &(p, n, c, d, g) in &core.linear_branches {
                if [p, n].iter().any(|i| *i != GROUND && connections[i.0] == 0) {
                    continue;
                }
                for (i, j, gain) in [(p, c, g), (p, d, -g), (n, c, -g), (n, d, g)] {
                    if i != GROUND && i == j {
                        diagonal[i.0] += gain;
                    }
                }
            }
            for leaf in &mut leaves {
                leaf.reduced_diagonal = diagonal[leaf.parent];
            }
        }
        leaves
    }

    pub(super) fn reduce(&self, entries: &mut [(usize, f64)], rhs: &mut [f64]) {
        rhs[self.parent] += rhs[self.row];
        entries[self.diagonal].1 = self.reduced_diagonal;
        entries[self.coupling].1 = 0.;
    }
}

pub(super) const LANES: usize = 20;
const DC_MODE: EvalMode = EvalMode {
    analysis: Analysis::Dc,
    ..EvalMode::SAMPLE
};

fn norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |s, a| a.hypot(s))
}

pub(super) fn check_stop(stop: &AtomicBool) -> Result<()> {
    if stop.load(Ordering::Relaxed) {
        Err(error("DC candidate superseded"))
    } else {
        Ok(())
    }
}

impl Circuit {
    // These intermediate solves only produce Newton seeds. Requiring the
    // final ABSTOL on every continuation step can stall a path before it
    // reaches full bias. Every candidate must still pass dc_converged.
    fn search_row_balanced(&self, i: usize, residual: f64, scale: f64) -> bool {
        residual.is_finite()
            && scale.is_finite()
            && residual.abs() <= self.residual_atol(i, 1e-12) + 1e-10 * scale
    }

    fn search_balanced(&self, r: &[f64], scale: &[f64]) -> bool {
        r.iter()
            .zip(scale)
            .enumerate()
            .all(|(i, (&r, &s))| self.search_row_balanced(i, r, s))
    }

    pub(super) fn dc_balanced(&self, t: f64, x: &[f64], terms: DcTerms) -> Result<bool> {
        // A recovery candidate may come from a different workspace. Rebuild
        // its unlimited tangent before checking the caller's equations.
        let mut w = self.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(self, t, x, Equation::Dc(terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        Ok(self.dc_converged(t, x, terms, &w))
    }

    pub(super) fn dc_converged(&self, t: f64, x: &[f64], terms: DcTerms, w: &Workspace) -> bool {
        let (r, scale, _) = self.physical_flow(t, x, terms, false, w.native.as_ref(), None);
        r.iter().zip(scale).enumerate().all(|(i, (&r, s))| {
            if !r.is_finite() || !s.is_finite() {
                return false;
            }
            // Voltage-source branch equations test KVL in volts.
            let atol = if self.source_branch(i) {
                self.core.tolerances[2].min(1e-12)
            } else {
                self.flow_atol(i)
            };
            let tol = atol + 1e-10 * s;
            if r.abs() <= tol {
                return true;
            }
            // Never let roundoff justify a residual that would fail even
            // the intermediate search criterion.
            if !self.search_row_balanced(i, r, s) {
                return false;
            }
            // A series drop may be only a few ulps of the two potentials.
            // Bound the current uncertainty by |J| |x| on this row alone.
            let magnitude: f64 = w.matrix.row(i).iter().map(|&(k, g)| (g * x[k]).abs()).sum();
            magnitude.is_finite() && r.abs() <= tol + 8. * f64::EPSILON * magnitude
        })
    }

    pub(super) fn excursion(&self, d: &[f64]) -> f64 {
        self.core
            .layouts
            .iter()
            .map(|l| l.voltage_excursion(|i| d[i], &self.core.thermal))
            .chain(self.core.dc_voltage_rows.iter().map(|&i| d[i].abs()))
            .chain(
                self.core
                    .temperature_rows
                    .iter()
                    .map(|&i| d[i].abs() / THERMAL_TRUST_RADIUS),
            )
            .fold(0., f64::max)
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn watchdog(
        &self,
        time: f64,
        x: &[f64],
        y: &[f64],
        terms: DcTerms,
        mut alpha: f64,
        radius: f64,
        w: &mut Workspace,
        mut arenas: Option<&mut osdi::Arenas>,
        sample_history: &[(usize, zams_osdi::OsdiStateSnapshot)],
        stop: &AtomicBool,
    ) -> Result<(Vec<f64>, f64)> {
        check_stop(stop)?;
        let step: Vec<_> = y.iter().zip(x).map(|(b, a)| b - a).collect();
        let size = self.excursion(&step);
        if size > radius {
            alpha = alpha.min(radius / size);
        }
        let history = arenas.as_ref().map(|p| p.snapshots()).unwrap_or_default();
        // Unlimited merit samples are speculative. Preserve the device limiter's
        // post-Newton history, including on errors or a rejected line search.
        let mut sample = |v: &[f64]| -> Result<_> {
            if let (Some(n), Some(p)) = (&mut w.native, arenas.as_deref_mut()) {
                p.restore(sample_history)?;
                n.eval_locked(time, v, DC_MODE, self.core.gmin, false, p)?;
            }
            Ok(self.physical_flow(time, v, terms, false, w.native.as_ref(), None))
        };
        let result = (|| {
            let (r, _, _) = sample(x)?;
            let initial = norm(&r);
            let prediction = w.matrix.product(&step);
            let mut trial = x.to_vec();
            for _ in 0..32 {
                check_stop(stop)?;
                for ((v, &a), &d) in trial.iter_mut().zip(x).zip(&step) {
                    *v = a + alpha * d;
                }
                if trial.iter().all(|v| v.is_finite()) {
                    let (next, scale, _) = match sample(&trial) {
                        Ok(point) => point,
                        Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                        Err(_) => {
                            alpha *= 0.5;
                            continue;
                        }
                    };
                    let actual = norm(&next);
                    if actual < initial
                        || (actual <= initial && self.search_balanced(&next, &scale))
                    {
                        let predicted = r
                            .iter()
                            .zip(&prediction)
                            .fold(0.0_f64, |s, (a, b)| s.hypot(a + alpha * b));
                        let ratio = (initial - actual) / (initial - predicted);
                        let radius = if !self.traits().osdi {
                            radius
                        } else if ratio < 0.25 {
                            (0.5 * radius).max(1e-6)
                        } else if ratio > 0.75 {
                            (2. * radius).min(1.)
                        } else {
                            radius
                        };
                        return Ok((trial, radius));
                    }
                }
                alpha *= 0.5;
            }
            Err(error("DC line search exhausted"))
        })();
        if let Some(pool) = arenas {
            pool.restore(&history)?;
        }
        result
    }

    fn dc_blocks(&self) -> Result<&Blocks> {
        self.core
            .dc_blocks
            .get()
            .ok_or_else(|| error("no nonlinear DC blocks"))?
            .as_deref()
            .map_err(Clone::clone)
    }

    pub(super) fn dc_newton(
        &self,
        t: f64,
        x: &[f64],
        backend: &Backend,
        terms: DcTerms,
        stop: &AtomicBool,
    ) -> Result<Vec<f64>> {
        self.newton(t, x, Equation::Dc(terms), backend, &mut None, stop)
            .map(|v| v.0)
            .map_err(|e| e.cause)
    }

    // The assembled diagonal can round a sum of branch conductances
    // by an ulp. That fictitious shunt can even yield an exact Ax=b.
    // Check the physical DC connections before accepting a passive OP.
    fn check_dc_reference(&self, terms: DcTerms) -> Result<()> {
        let core = &self.core;
        if !core.passive_rlc || terms.g != 0. || core.resistors.is_empty() {
            return Ok(());
        }
        let ground = core.init.len();
        let mut sets = circuit_components::Components::new(ground + 1);
        // Each static law senses a voltage difference. A voltage source
        // or inductor joins its pins through its KVL row. Capacitors and
        // independent current sources impose no voltage constraint.
        for &(_, _, p, n, g) in &core.linear_branches {
            if g != 0. {
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        for &(p, n) in &core.shorts {
            sets.join(p.0.min(ground), n.0.min(ground));
        }
        for s in self.switches.iter() {
            if s.resistance().is_finite() {
                sets.join(s.p.0.min(ground), s.n.0.min(ground));
            }
        }
        if terms.clamp_ic {
            for &node in &core.ic_nodes {
                sets.join(node.0, ground);
            }
        }
        let reference = sets.root(ground);
        for &(p, n, _) in &core.resistors {
            for node in [p, n] {
                if node != GROUND && sets.root(node.0) != reference {
                    return Err(error(format!(
                        "singular matrix: no DC path to ground at {}",
                        self.diagnostic_row_name(node.0)
                    )));
                }
            }
        }
        Ok(())
    }

    pub(super) fn dc_op_with_terms(
        &self,
        t: f64,
        guess: &[f64],
        backend: &Backend,
        terms: DcTerms,
    ) -> Result<Vec<f64>> {
        if guess.len() != self.core.init.len()
            || !t.is_finite()
            || !guess.iter().all(|x| x.is_finite())
        {
            return Err(error("invalid DC time or initial state"));
        }
        self.workspace.lock().unwrap().dc_stats = DcStats::default();
        let stop = AtomicBool::new(false);
        let search = DcSearch::new(self, t, backend, terms, &stop);
        let history = &search.history;
        // On a reducible MNA pattern settle upstream SCCs before downstream loads.
        // A failed local tangent can still be recovered by the full-system paths.
        let mut seed = None;
        if self.traits().nl_static && self.dc_blocks().is_ok_and(|b| b.len() > 1) {
            // Each local SCC iteration samples the entire netlist. On a
            // fragmented extraction, try the sparse full system once before
            // paying for a separate global evaluation per load.
            if guess.len() >= 2048 && self.dc_blocks()?.len() > 64 {
                let direct = self.dc_newton(t, guess, backend, terms, &stop);
                if direct.is_ok() {
                    return direct;
                }
                self.native_restore(history)?;
                if direct.as_ref().is_err_and(is_fatal_osdi_error) {
                    return direct;
                }
            }
            match search.scc(guess) {
                Ok(x) => seed = Some(x),
                Err(e) if is_fatal_osdi_error(&e) => {
                    self.native_restore(history)?;
                    return Err(e);
                }
                Err(_) => (),
            }
            self.native_restore(history)?;
        }
        let direct = self.dc_newton(t, seed.as_deref().unwrap_or(guess), backend, terms, &stop);
        if direct.is_ok() {
            self.check_dc_reference(terms)?;
            return direct;
        }
        self.native_restore(history)?;
        if !self.traits().nonlinear() || direct.as_ref().is_err_and(is_fatal_osdi_error) {
            return direct.map_err(|e| self.diagnose_dc_failure(t, terms, e));
        }
        let cold_sweep = terms.cold_init && terms.swept.is_some() && self.traits().osdi;
        let terms = DcTerms {
            cold_init: false,
            ..terms
        };
        // The first native sweep point has no preceding bias. Try a short
        // shunt ladder in the caller's arenas before cloning models.
        if cold_sweep {
            let warm = search.warm_start(guess, terms);
            if let Ok(root) = warm {
                self.workspace.lock().unwrap().dc_stats.stage = 1;
                return Ok(root);
            }
            self.native_restore(history)?;
            if warm.as_ref().is_err_and(is_fatal_osdi_error) {
                return warm;
            }
        }
        // Each clone owns native arenas and LU storage. On large decks spend the
        // whole budget inside one fresh clone, in portfolio order even at 1T.
        let workers = search.workers;
        let large_native = self.core.recipes.len() >= 256;
        let (outer_lanes, inner_workers) = if large_native {
            (1, workers)
        } else {
            (workers.min(LANES), 1)
        };
        let plan = backend.limited_workers(inner_workers);
        let run = |worker: &Circuit, index: usize, stop: &AtomicBool, start: Instant| {
            let mut search = DcSearch::new(worker, t, &plan, terms, stop);
            let root = search.lane(guess, index);
            let elapsed = start.elapsed();
            let mut w = self.workspace.lock().unwrap();
            let stats = &mut w.dc_stats.candidates[index];
            stats.attempts += 1;
            stats.elapsed += elapsed;
            stats.bordered_pivots += search.bordered_pivots;
            root
        };
        let result = (|| {
            let mut next = 0;
            while next < LANES {
                let count = outer_lanes.min(LANES - next);
                let stops = [const { AtomicBool::new(false) }; LANES];
                let mut candidates = vec![None; count];
                crate::linear::parallel(&mut candidates, count, 1, |offset, slot| {
                    if !stops[offset].load(Ordering::Relaxed) {
                        let start = Instant::now();
                        let result = self.worker_clone().and_then(|worker| {
                            worker.set_osdi_workers(inner_workers);
                            run(&worker, next + offset, &stops[offset], start)
                                .map(|root| (root, worker.dc_stats().iterations))
                        });
                        if result.is_ok() || result.as_ref().is_err_and(is_fatal_osdi_error) {
                            for stop in &stops[offset + 1..count] {
                                stop.store(true, Ordering::Relaxed);
                            }
                        }
                        *slot = Some(result);
                    }
                    Ok(())
                })?;
                // Verification can use the caller's full budget once lanes join.
                // If a provisional root fails verification, resume at the first
                // cancelled lane with the original priority and native history.
                for (offset, candidate) in candidates.into_iter().enumerate() {
                    if stops[offset].load(Ordering::Relaxed) {
                        break;
                    }
                    let index = next;
                    next += 1;
                    let result = candidate.unwrap();
                    // Native images belong to their creating arena. Verify against
                    // the caller's history and replay there if the clone misses a root.
                    self.native_restore(history)?;
                    let candidate = match result {
                        Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                        Ok((root, iters)) if self.dc_balanced(t, &root, terms)? => {
                            Some((root, iters))
                        }
                        _ if self.stateful() => {
                            self.native_restore(history)?;
                            match run(self, index, &stop, Instant::now()) {
                                Ok(root) => {
                                    self.native_restore(history)?;
                                    self.dc_balanced(t, &root, terms)?.then_some((root, 0))
                                }
                                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                                Err(_) => None,
                            }
                        }
                        _ => None,
                    };
                    if let Some((root, iterations)) = candidate {
                        let mut w = self.workspace.lock().unwrap();
                        w.dc_stats.stage = index % 5 + 1;
                        w.dc_stats.portfolio_index = Some(index);
                        w.dc_stats.iterations += iterations;
                        return Ok(root);
                    }
                }
            }
            Err(error(
                "DC portfolio exhausted without a clean operating point",
            ))
        })();
        if result.is_err() {
            self.native_restore(history)?;
        }
        result.map_err(|e| self.diagnose_dc_failure(t, terms, e))
    }
}

struct DcSearch<'a> {
    circuit: &'a Circuit,
    t: f64,
    backend: &'a Backend,
    terms: DcTerms,
    // Continuation evaluations all start from the same native callback history.
    history: Option<NativeImage>,
    stop: &'a AtomicBool,
    workers: usize,
    bordered_pivots: usize,
}

impl<'a> DcSearch<'a> {
    fn new(
        circuit: &'a Circuit,
        t: f64,
        backend: &'a Backend,
        terms: DcTerms,
        stop: &'a AtomicBool,
    ) -> Self {
        let workers = circuit.workspace.lock().unwrap().workers;
        Self {
            circuit,
            t,
            backend,
            terms,
            history: circuit.native_snapshot(),
            stop,
            workers,
            bordered_pivots: 0,
        }
    }

    fn lane(&mut self, guess: &[f64], index: usize) -> Result<Vec<f64>> {
        let variant = index / 5;
        let mut seed = guess.to_vec();
        for (k, &i) in self.circuit.core.dc_voltage_rows.iter().enumerate() {
            seed[i] = match variant {
                0 => seed[i],
                1 => 0.,
                2 => {
                    if k % 2 == 0 {
                        0.25
                    } else {
                        -0.25
                    }
                }
                _ => {
                    if k % 2 == 0 {
                        -0.25
                    } else {
                        0.25
                    }
                }
            };
        }
        let x = match index % 5 {
            0 => return self.gmin(&seed, [1e-3, 1e-2, 1e-4, 1e-1][variant]),
            1 => {
                let step = 0.125 / (variant + 1) as f64;
                match self.sources(&seed, step, 0.) {
                    Ok(x) => x,
                    // With all sources off, cutoff devices can leave floating
                    // nodes. Keep the first portfolio round unchanged. On a
                    // later lane ramp the sources under a temporary shunt, then
                    // remove it at full bias from the last accepted point.
                    Err(e) if variant == 0 || is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => {
                        let g = [0., 1e-3, 1e-4, 1e-5][variant];
                        let x = self.sources(&seed, step, g)?;
                        return self.reduce_gmin(x, g, self.terms);
                    }
                }
            }
            2 => self.pta(&seed, [1e-9, 1e-10, 1e-8, 1e-7][variant])?,
            3 => return self.arclength(&seed, 0.125 / (variant + 1) as f64, |_| ()),
            _ => self.scc(&seed)?,
        };
        self.newton(&x, self.terms)
    }

    fn resume(&self) -> Result<()> {
        check_stop(self.stop)?;
        self.circuit.native_restore(&self.history)
    }

    fn newton(&self, x: &[f64], terms: DcTerms) -> Result<Vec<f64>> {
        self.resume()?;
        self.circuit
            .dc_newton(self.t, x, self.backend, terms, self.stop)
    }

    fn sample(&self, x: &[f64]) -> Result<(Vec<f64>, Vec<f64>)> {
        self.resume()?;
        let (r, s, _) = self
            .circuit
            .terminal_balance(self.t, x, self.terms, false)?;
        Ok((finite_sample(r)?, finite_sample(s)?))
    }

    fn tangent(&self, x: &[f64]) -> Result<Matrix> {
        let c = self.circuit;
        self.resume()?;
        let mut w = c.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(c, self.t, x, Equation::Dc(self.terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        w.dc_stats.iterations += 1;
        Ok(w.matrix.clone())
    }

    fn warm_start(&self, seed: &[f64], terms: DcTerms) -> Result<Vec<f64>> {
        let mut x = seed.to_vec();
        for g in [1e-3, 1e-4, 1e-5, 1e-6] {
            x = self.newton(
                &x,
                DcTerms {
                    g,
                    watchdog: false,
                    ..terms
                },
            )?;
        }
        let root = self.newton(&x, terms)?;
        // Check the unshunted equations from the original limiter history.
        self.resume()?;
        if !self.circuit.dc_balanced(self.t, &root, terms)? {
            return Err(error("DC residual exceeds tolerance after Gmin warm start"));
        }
        Ok(root)
    }

    fn gmin(&self, seed: &[f64], g: f64) -> Result<Vec<f64>> {
        // Continuation already regularizes the tangent and reduces the gmin
        // increment on failure. First allow native voltage limiters to guide
        // Newton; fall back to the merit search from the same entry image.
        if self.circuit.traits().osdi {
            let direct = self.gmin_steps(seed, g, false);
            if direct.is_ok() || direct.as_ref().is_err_and(is_fatal_osdi_error) {
                return direct;
            }
        }
        self.gmin_steps(seed, g, true)
    }

    fn gmin_steps(&self, seed: &[f64], g: f64, watchdog: bool) -> Result<Vec<f64>> {
        let terms = DcTerms {
            watchdog,
            ..self.terms
        };
        let x = self.newton(seed, DcTerms { g, ..terms })?;
        self.reduce_gmin(x, g, terms)
    }

    fn reduce_gmin(&self, mut x: Vec<f64>, mut g: f64, terms: DcTerms) -> Result<Vec<f64>> {
        let mut decades = 1.;
        let mut floor = 1e-12;
        // Near an inverter's switching point a long cascade can amplify a
        // small conductance change enough to overflow its next tangent.
        // The 20k MOS baseline needs one 1/2048-decade limiter-only step
        // through that interval before full-decade progress resumes.
        let min_decades = if terms.watchdog {
            1. / 128.
        } else {
            1. / 2048.
        };
        for _ in 0..2048 {
            if g <= floor {
                // A pS can still dominate a high-impedance node. If removing
                // it in one Newton solve fails, continue from the shunted
                // solution. Only the original equations can finish the lane.
                match self.newton(&x, self.terms) {
                    Err(e) if floor > 1e-18 && !is_fatal_osdi_error(&e) => {
                        check_stop(self.stop)?;
                        floor = 1e-18;
                    }
                    result => return result,
                }
            }
            let next = (g * 10f64.powf(-decades)).max(floor);
            match self.newton(&x, DcTerms { g: next, ..terms }) {
                Ok(y) => {
                    x = y;
                    g = next;
                    decades = (2. * decades).min(1.);
                }
                Err(e)
                    if self.stop.load(Ordering::Relaxed)
                        || decades <= min_decades
                        || is_fatal_osdi_error(&e) =>
                {
                    return Err(e)
                }
                Err(_) => decades *= 0.5,
            }
        }
        Err(error("Gmin continuation step limit"))
    }

    fn sources(&self, seed: &[f64], mut step: f64, g: f64) -> Result<Vec<f64>> {
        let mut alpha = 0.;
        let terms = DcTerms { g, ..self.terms };
        let mut x = self.newton(seed, DcTerms { alpha, ..terms })?;
        for _ in 0..2048 {
            if alpha >= 1. {
                return Ok(x);
            }
            let next = (alpha + step).min(1.);
            match self.newton(
                &x,
                DcTerms {
                    alpha: next,
                    ..terms
                },
            ) {
                Ok(y) => {
                    x = y;
                    alpha = next;
                    step = (2. * step).min(0.25);
                }
                Err(e)
                    if self.stop.load(Ordering::Relaxed)
                        || next - alpha <= 1e-6
                        || is_fatal_osdi_error(&e) =>
                {
                    return Err(e)
                }
                Err(_) => step = (next - alpha) * 0.5,
            }
        }
        Err(error("source continuation step limit"))
    }

    fn rosenbrock_step(&self, x: &[f64], r: &[f64], h: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        let j = self.tangent(x)?;
        // Compact models can suppress storage in ANALYSIS_STATIC. Load the
        // dynamic charge Jacobian at the same bias, time and callback history.
        self.resume()?;
        let q = self.circuit.capacitance(self.t, x)?;
        let mut a = Matrix::new(x.len());
        for i in 0..x.len() {
            for &(col, v) in j.row(i) {
                a.add(i, col, v);
            }
            if self.terms.clamp_ic && self.circuit.core.ic_nodes.contains(&Node(i)) {
                continue;
            }
            let row = q.row(i);
            for &(j, v) in row {
                if v != 0. {
                    a.add(i, j, v / h);
                }
            }
            if row.iter().all(|v| v.1 == 0.)
                && self.circuit.core.dc_voltage_rows.binary_search(&i).is_ok()
                && self.circuit.core.representative(Node(i)) == Node(i)
            {
                a.add(i, i, 1e-12 / h);
            }
        }
        let rhs: Vec<_> = r.iter().map(|v| -v).collect();
        check_stop(self.stop)?;
        Factorization::with_workers(&a, self.backend, self.workers)?
            .solve(&a, &rhs)
            .map(|(d, _)| (j.product(&d), d))
    }

    /// One linear solve per Rosenbrock-Euler attempt, (J_F + J_Q/h) d = -F.
    /// Supply a pseudo-capacitance on voltage rows without physical storage.
    fn pta(&self, seed: &[f64], mut h: f64) -> Result<Vec<f64>> {
        let mut x = seed.to_vec();
        let (mut r, mut scale) = self.sample(&x)?;
        for _ in 0..160 {
            check_stop(self.stop)?;
            if self.circuit.search_balanced(&r, &scale) {
                return Ok(x);
            }
            let step = self.rosenbrock_step(&x, &r, h);
            if let Err(e) = &step {
                if is_fatal_osdi_error(e) {
                    return Err(e.clone());
                }
            }
            if let Ok((jd, d)) = step {
                let alpha = 1. / self.circuit.excursion(&d).max(1.);
                let trial: Vec<_> = x.iter().zip(d).map(|(v, d)| v + alpha * d).collect();
                let sample = self.sample(&trial);
                if let Err(e) = &sample {
                    if is_fatal_osdi_error(e) {
                        return Err(e.clone());
                    }
                }
                if let Ok((next, s)) = sample {
                    let before = norm(&r);
                    let after = norm(&next);
                    // Regeneration initially increases |F| on the way out of
                    // a negative-conductance region. Follow that motion only
                    // while the tangent predicts it accurately. Limit growth
                    // per step and keep h small until the residual turns over.
                    let defect = next
                        .iter()
                        .zip(&r)
                        .zip(jd)
                        .fold(0_f64, |e, ((b, a), j)| e.hypot((b - a) - alpha * j));
                    let rising = after > before && after <= 1.25 * before && defect < 0.1 * before;
                    if after < before || rising {
                        let growth = if rising {
                            (1.1 * before / after).clamp(0.8, 1.1)
                        } else if defect > 0.75 * before {
                            0.5
                        } else {
                            (before / after).clamp(1.25, 8.)
                        };
                        h = (h * growth).min(1e9);
                        (x, r, scale) = (trial, next, s);
                        continue;
                    }
                }
            }
            h *= 0.25;
            if h < 1e-22 {
                break;
            }
        }
        Err(error("pseudo-time continuation stalled"))
    }

    fn scc(&self, seed: &[f64]) -> Result<Vec<f64>> {
        let mut x = seed.to_vec();
        let blocks = self.circuit.dc_blocks()?;
        let (mut r, mut s) = self.sample(&x)?;
        let mut local = vec![usize::MAX; x.len()];
        for block in blocks {
            check_stop(self.stop)?;
            for (k, &(_, j)) in block.iter().enumerate() {
                local[j] = k;
            }
            for iter in 0..100 {
                check_stop(self.stop)?;
                if block
                    .iter()
                    .all(|&(i, _)| self.circuit.search_row_balanced(i, r[i], s[i]))
                {
                    break;
                }
                if iter == 99 {
                    return Err(error("DC block Newton iteration limit"));
                }
                let j = self.tangent(&x)?;
                let mut a = Matrix::new(block.len());
                let mut rhs = Vec::with_capacity(block.len());
                for (k, &(i, _)) in block.iter().enumerate() {
                    rhs.push(-r[i]);
                    for &(col, v) in j.row(i) {
                        if local[col] != usize::MAX {
                            a.add(k, local[col], v);
                        }
                    }
                }
                check_stop(self.stop)?;
                let (d, _) = Factorization::with_workers(&a, &Backend::Auto, self.workers)?
                    .solve(&a, &rhs)?;
                let mut step = vec![0.; x.len()];
                for (&(_, col), v) in block.iter().zip(d) {
                    step[col] = v;
                }
                let mut alpha = 1. / self.circuit.excursion(&step).max(1.);
                let mut trial = x.clone();
                loop {
                    for &(_, j) in block {
                        trial[j] = x[j] + alpha * step[j];
                    }
                    let (next, scale) = self.sample(&trial)?;
                    let residual = block.iter().fold(0.0_f64, |s, &(i, _)| s.hypot(next[i]));
                    if residual < norm(&rhs) {
                        (x, r, s) = (trial, next, scale);
                        break;
                    }
                    alpha *= 0.5;
                    if alpha < 1e-12 {
                        return Err(error("DC block line search exhausted"));
                    }
                }
            }
            for &(_, j) in block {
                local[j] = usize::MAX;
            }
        }
        Ok(x)
    }

    // H(x,lambda) = F(x) - (1-lambda) F(seed). Both the predictor and
    // corrector allow lambda to reverse direction at a turning point.
    fn arclength(
        &mut self,
        seed: &[f64],
        mut ds: f64,
        mut accepted: impl FnMut(f64),
    ) -> Result<Vec<f64>> {
        let (anchor, scale) = self.sample(seed)?;
        if self.circuit.search_balanced(&anchor, &scale) {
            return self.newton(seed, self.terms);
        }
        let mut x = seed.to_vec();
        let mut lambda = 0.;
        let mut tangent = vec![0.; x.len() + 1];
        *tangent.last_mut().unwrap() = 1.;
        for _ in 0..512 {
            let j = self.tangent(&x)?;
            let mut direction = self.bordered(&j, &anchor, &tangent, &vec![0.; x.len()], 1.)?;
            let length = norm(&direction);
            for v in &mut direction {
                *v /= length;
            }
            let dl = direction[x.len()];
            let mut y: Vec<_> = x.iter().zip(&direction).map(|(v, d)| v + ds * d).collect();
            let mut param = lambda + ds * dl;
            let mut converged = false;
            for _ in 0..12 {
                // The predictor can overshoot the model's finite domain.
                // Backtrack from the accepted point just as for a failed
                // corrector, without swallowing cancellation or fatal errors.
                let (mut h, scale) = match self.sample(&y) {
                    Ok(sample) => sample,
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => {
                        check_stop(self.stop)?;
                        break;
                    }
                };
                for (v, a) in h.iter_mut().zip(&anchor) {
                    *v -= (1. - param) * a;
                }
                let plane = y
                    .iter()
                    .zip(&x)
                    .zip(&direction)
                    .map(|((y, x), d)| (y - x) * d)
                    .sum::<f64>()
                    + (param - lambda) * dl
                    - ds;
                if self.circuit.search_balanced(&h, &scale) && plane.abs() < 1e-11 {
                    converged = true;
                    break;
                }
                let j = self.tangent(&y)?;
                for v in &mut h {
                    *v = -*v;
                }
                let Ok(delta) = self.bordered(&j, &anchor, &direction, &h, -plane) else {
                    break;
                };
                if norm(&delta) > 2. * ds {
                    break;
                }
                for (v, d) in y.iter_mut().zip(&delta) {
                    *v += d;
                }
                param += delta[x.len()];
            }
            if converged && param < 1. {
                accepted(param);
                x = y;
                lambda = param;
                tangent = direction;
                ds = (1.4 * ds).min(0.5);
                continue;
            }
            if converged {
                let frac = (1. - lambda) / (param - lambda);
                let endpoint: Vec<_> = x.iter().zip(&y).map(|(v, w)| v + frac * (w - v)).collect();
                match self.newton(&endpoint, self.terms) {
                    Ok(root) => {
                        accepted(param);
                        return Ok(root);
                    }
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => check_stop(self.stop)?,
                }
            }
            ds *= 0.5;
            if ds < 1e-8 {
                break;
            }
        }
        Err(error("pseudo-arclength path did not reach full bias"))
    }

    /// Solve [J b; t' beta] using a rank-one (Sherman-Morrison) correction.
    /// Use the largest tangent component as the border variable. Exchanging its
    /// column with b keeps the base factorization nonsingular at a simple fold
    /// even when J itself is singular. Both RHS share a single factorization.
    fn bordered(
        &mut self,
        j: &Matrix,
        b: &[f64],
        tangent: &[f64],
        rhs: &[f64],
        plane: f64,
    ) -> Result<Vec<f64>> {
        let n = j.dim();
        check_stop(self.stop)?;
        let mut pivots: Vec<_> = (0..=n).filter(|&k| tangent[k] != 0.).collect();
        pivots.sort_unstable_by(|&i, &k| {
            tangent[k]
                .abs()
                .total_cmp(&tangent[i].abs())
                .then(i.cmp(&k))
        });
        for pivot in pivots {
            check_stop(self.stop)?;
            self.bordered_pivots += 1;
            if let Ok(solution) = self.bordered_at(j, b, tangent, rhs, plane, pivot) {
                return Ok(solution);
            }
        }
        check_stop(self.stop)?;
        Err(error("singular pseudo-arclength border"))
    }

    fn bordered_at(
        &self,
        j: &Matrix,
        b: &[f64],
        tangent: &[f64],
        rhs: &[f64],
        plane: f64,
        pivot: usize,
    ) -> Result<Vec<f64>> {
        let n = j.dim();
        let mut border = b.to_vec();
        let mut bottom = tangent.to_vec();
        bottom.swap(pivot, n);
        let swapped;
        let base = if pivot == n {
            j
        } else {
            let mut a = Matrix::new(n);
            for i in 0..n {
                border[i] = j.get(i, pivot);
                for &(k, v) in j.row(i) {
                    if k != pivot {
                        a.add(i, k, v);
                    }
                }
                a.add(i, pivot, b[i]);
            }
            swapped = a;
            &swapped
        };
        let mut lu = Factorization::with_workers(base, self.backend, self.workers)?;
        let (mut u, _) = lu.solve(base, rhs)?;
        check_stop(self.stop)?;
        let (v, _) = lu.solve(base, &border)?;
        // Eliminating the border variable gives (base - border*t'/beta).
        let dot = |x: &[f64]| x.iter().zip(&bottom).map(|(x, t)| x * t).sum::<f64>();
        let denominator = bottom[n] - dot(&v);
        let z = (plane - dot(&u)) / denominator;
        for (x, v) in u.iter_mut().zip(v) {
            *x -= v * z;
        }
        u.push(z);
        u.swap(pivot, n);
        // The two inner solves are backward checked individually. A nearly zero
        // Sherman-Morrison denominator can still lose precision in the update.
        let u = finite_sample(u)?;
        let accurate = |value: f64, scale: f64| {
            value.is_finite()
                && scale.is_finite()
                && value.abs() <= 1e-10 * scale.max(f64::MIN_POSITIVE)
        };
        for i in 0..n {
            let mut r = b[i] * u[n] - rhs[i];
            let mut scale = (b[i] * u[n]).abs() + rhs[i].abs();
            for &(k, a) in j.row(i) {
                r += a * u[k];
                scale += (a * u[k]).abs();
            }
            if !accurate(r, scale) {
                return Err(error("inaccurate pseudo-arclength correction"));
            }
        }
        let (r, scale) = u
            .iter()
            .zip(tangent)
            .fold((-plane, plane.abs()), |(r, s), (x, t)| {
                (r + x * t, s + (x * t).abs())
            });
        if !accurate(r, scale) {
            return Err(error("inaccurate pseudo-arclength constraint"));
        }
        Ok(u)
    }
}

#[cfg(test)]
#[path = "dc_tests.rs"]
mod tests;
