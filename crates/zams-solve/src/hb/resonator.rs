//! Current-driven sustaining network with a series motional arm.
use super::*;
use crate::Node;
use load_pull::Boundary;

#[path = "startup.rs"]
mod startup;

pub struct ResonatorPoint {
    pub orbit: HarmonicBalance,
    pub report: Option<ResonatorReport>,
}

pub struct ResonatorReport {
    pub detuning_ppm: f64,
    pub arm_current_a: f64,
    pub neg_r_start_ohm: f64,
    pub neg_r_ohm: f64,
    pub esr_ohm: f64,
    pub pull_ppm_per_pf: f64,
    pub seed_a: f64,
    pub t_start_s: f64,
    pub t_90_s: f64,
    pub coupled: bool,
    /// Largest transverse Floquet magnitude of the lifted full circuit.
    pub mu2_abs: f64,
    pub one_minus_mu2: f64,
    pub defect_ohm: f64,
}

#[derive(Clone, Copy)]
struct Arm {
    l: f64,
    r: f64,
    zs: f64,
    ws: f64,
}

impl Arm {
    // For u = 1+delta, u - 1/u = delta (2+delta)/(1+delta).
    fn impedance(self, d: f64) -> Z {
        Z::new(self.r, self.zs * d * (2. + d) / (1. + d))
    }

    fn tune(self, z: Z) -> f64 {
        let r = -z.im / (2. * self.zs);
        r + r * r / (1. + (1. + r * r).sqrt())
    }

    fn slope(self, d: f64) -> f64 {
        self.l * (1. + (1. + d).powi(-2))
    }
}

#[derive(Clone)]
struct Point {
    x: Spectrum,
    a: f64,
    delta: f64,
    z: Z,
}

struct Network {
    arm: Arm,
    nodes: [Node; 2],
    driven: DrivenSystem,
    blocks: Blocks,
    scratch: HbGmresScratch,
    shunt: f64,
}

fn voltage(row: &[Z], v: Node) -> Z {
    row.get(v.0).copied().unwrap_or_default()
}

// On a small, single-worker sustaining network the raw transient stamp
// already contains the unlimited device flows. Consume them while the
// workspace is locked and refresh G in place. Linear C never changes.
struct Scan<'a>(&'a DrivenSystem);

impl HbNewton for Scan<'_> {
    type Gain = f64;

    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        a: f64,
        mode: SampleMode,
        grid: &mut PhaseGrid,
    ) -> Result<NewtonSample> {
        use crate::circuit::{finite_sample, Equation, EvalMode, FlowRequest};
        if mode != SampleMode::Newton {
            return self.0.newton_sample(x, a, mode, grid);
        }
        let system = &self.0.system;
        let worker = &system.workers[0];
        let dim = worker.core.init.len();
        let k = x.len() - 1;
        grid.synthesize(x, system.n, dim);
        let mut samples = std::mem::take(&mut grid.spare);
        samples
            .jacobians
            .resize_with(system.n, || self.0.jacobian.clone());
        let scale = &mut samples.scale;
        resize_rows(scale, k + 2, dim + 1);
        for row in &mut *scale {
            row.fill(0.);
        }
        for (s, dc) in scale[0].iter_mut().zip(&system.dc_drive) {
            *s = dc.abs();
        }
        let floors = &mut samples.roundoff;
        floors.clear();
        floors.resize(dim + 1, (0., 0.));
        // The only drive is the clamped branch at h=1. add_scale
        // replaces its drive magnitude with the actual branch current.
        for h in 1..=k {
            system.add_branch_magnitudes(h, &x[h], &mut scale[h]);
            for (floor, &s) in floors.iter_mut().zip(&scale[h]) {
                floor.0 += 16. * f64::EPSILON * s;
            }
        }
        let ac = &mut grid.ac_magnitudes;
        ac.clear();
        ac.extend((0..dim).flat_map(|i| x[1..].iter().map(move |band| band[i].abs())));
        grid.flow.resize_with(system.n, Vec::new);
        grid.charge.resize_with(system.n, Vec::new);
        let mut lock = worker.workspace.lock().unwrap();
        let w = &mut *lock;
        w.mode = EvalMode::SAMPLE;
        for (i, (g, c)) in samples.jacobians.iter_mut().enumerate() {
            let state = &grid.states[i];
            if state.iter().any(|v| !v.is_finite()) {
                return Err(error("non-finite harmonic balance phase state"));
            }
            w.stamp(worker, 0., state, Equation::Dc(DcTerms::CLEAN));
            if let Some(e) = w.native_error.take() {
                return Err(e);
            }
            g.refresh_stamp(&w.matrix);
            let q = &mut grid.charge[i];
            worker.transient_charge().linear_into(state, 1, q)?;
            let flow = &mut w.newton_scratch.flow;
            worker.physical_flow_into(
                0.,
                state,
                DcTerms::CLEAN,
                true,
                None,
                Some(FlowRequest::Prepared(&w.prepared, q, 1)),
                flow,
            );
            std::mem::swap(&mut grid.flow[i], &mut flow.r);
            finite_sample(q)?;
            for (row, (f_floor, q_floor)) in floors[..dim].iter_mut().enumerate() {
                scale[0][row] = scale[0][row].max(flow.scale[row]);
                let magnitude =
                    |r: &[(usize, f64)]| r.iter().map(|&(j, v)| (v * state[j]).abs()).sum::<f64>();
                let (g, c) = (g.row(row), c.row(row));
                *f_floor = f_floor.max(16. * f64::EPSILON * magnitude(g));
                *q_floor = q_floor.max(16. * f64::EPSILON * magnitude(c));
                let (mut f, mut q) = ([0.; MAX_HARMONICS], [0.; MAX_HARMONICS]);
                scratch::row_ac(g, ac, &mut f[..k]);
                scratch::row_ac(c, ac, &mut q[..k]);
                for h in 1..=k {
                    scale[h][row] =
                        scale[h][row].max(f[h - 1] + system.omega * h as f64 * q[h - 1]);
                }
            }
        }
        drop(lock);
        let mut e = system.balance_samples(x, a, k, None, samples, grid)?;
        let converged = self
            .0
            .forced_balance(x, a, &mut e.residual, 1e-11, &mut grid.forcing)?
            && scaled_peak(&e.residual, &e.scale, &e.roundoff, system.omega, 1e-11) <= 1.;
        grid.spare.scale = e.scale;
        grid.spare.roundoff = e.roundoff;
        Ok(NewtonSample {
            residual: e.residual,
            jacobians: e.jacobians,
            converged,
        })
    }

    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        self.0.factor(blocks, jacobians)
    }

    fn product_into(&self, x: &[Vec<Z>], j: &[Jacobian], grid: &mut PhaseGrid, out: &mut Spectrum) {
        self.0.product_into(x, j, grid, out)
    }
}

impl Network {
    fn new(open: &Circuit, nodes: [Node; 2], arm: Arm, k: usize) -> Result<(Self, Point)> {
        let n = collocation_size(k)?;
        let (circuit, dc, mut dc_drive) = open.hb_bias(open.autonomous_bias()?).map_err(|e| {
            if e.to_string().contains("singular") {
                error(format!(
                    "resonator DC bias cannot establish transverse Floquet stability: {e}"
                ))
            } else {
                e
            }
        })?;
        let jacobian = circuit.transient_jacobians(0., &dc)?;
        let devices = HbDevices::new(&circuit);
        let mut load = Boundary::new(&circuit, nodes, arm.zs)?;
        load.clamp = true;
        let blocks = load.blocks(&jacobian.0, k + 1)?;
        let mut drive = vec![Z::default(); dc.len() + 1];
        drive[dc.len()].re = 0.5;
        dc_drive.push(0.);
        // The scan takes hundreds of short Newton solves. Batching at
        // least 256 scalar samples per worker avoids synchronizing a pool
        // for a handful of device rows on the small open circuit.
        let batches = (n * dc.len() / 256).clamp(1, n);
        let system = System {
            drive_bin: 1,
            load: Some(load),
            workers: circuit.into_phase_workers(batches)?,
            n,
            omega: arm.ws,
            dc_drive,
            drive: vec![drive],
            waves: vec![vec![]; k + 1],
        };
        let mut x = vec![vec![Z::default(); dc.len() + 1]; k + 1];
        for (z, v) in x[0].iter_mut().zip(dc) {
            z.re = v;
        }
        let network = Self {
            arm,
            nodes,
            driven: DrivenSystem {
                system,
                jacobian,
                devices,
            },
            blocks,
            scratch: Default::default(),
            shunt: 0.,
        };
        Ok((
            network,
            Point {
                x,
                a: 0.,
                delta: 0.,
                z: Z::default(),
            },
        ))
    }

    fn set_frequency(&mut self, d: f64) -> Result<()> {
        let system = &mut self.driven.system;
        let omega = self.arm.ws * (1. + d);
        if !(omega > 0. && (omega * system.n as f64).is_finite()) {
            return Err(error("invalid resonator tuning frequency"));
        }
        system.omega = omega;
        let load = system.load.unwrap();
        for (h, terms) in system.waves.iter_mut().enumerate() {
            let y = if h > 1 {
                Z::new(1., 0.) / self.arm.impedance((h - 1) as f64 + h as f64 * d)
            } else {
                Z::default()
            };
            load.arm(terms, h, y);
            if h > 0 && self.shunt != 0. {
                for &i in &self.nodes {
                    let row = system.workers[0].residual_row(i);
                    for &j in &self.nodes {
                        if row != GROUND && j != GROUND {
                            let sign = if i == j { 1. } else { -1. };
                            terms.push((
                                row.0,
                                j.0,
                                Z::new(0., sign * system.omega * h as f64 * self.shunt),
                            ));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    // Solve the linearized open circuit with unit peak current. This
    // measures the A -> 0 margin independently of the thermal seed.
    fn small_signal(&mut self, dc: &Point) -> Result<Z> {
        let [p, n] = self.nodes;
        let mut x = dc.x.clone();
        let mut d = 0.;
        for _ in 0..32 {
            self.set_frequency(d)?;
            self.driven.linear_drives(&mut self.blocks, &mut x)?;
            let z = (voltage(&x[1], n) - voltage(&x[1], p)) * 2.;
            if (z.im + self.arm.impedance(d).im).abs() <= 1e-8 * self.arm.r {
                return Ok(z);
            }
            d = self.arm.tune(z);
        }
        Err(error("resonator small-signal tuning did not converge"))
    }

    fn solve(
        &mut self,
        seed: Point,
        a: f64,
        d: f64,
        history: Option<&startup::History>,
    ) -> Result<Point> {
        if !(a > 0. && a.is_finite()) {
            return Err(error("invalid resonator arm current"));
        }
        self.set_frequency(d)?;
        let mut x = seed.x;
        if seed.a > 0. && seed.a != a {
            let ratio = a / seed.a;
            for v in x[1..].iter_mut().flatten() {
                *v = *v * ratio;
            }
        }
        let workers = &self.driven.system.workers;
        let c = &workers[0];
        x = if let Some(step) = history {
            step.solve(self, x, a)?
        } else if workers.len() == 1
            && !c.traits().osdi
            && !c.traits().nl_charge
            && c.core.mos1_group.is_empty()
        {
            Scan(&self.driven).newton_into(x, a, &mut self.blocks, &mut self.scratch)?
        } else {
            self.driven
                .newton_into(x, a, &mut self.blocks, &mut self.scratch)?
        };
        let [p, n] = self.nodes;
        let z = (voltage(&x[1], n) - voltage(&x[1], p)) * (2. / a);
        if !z.is_finite() {
            return Err(error("non-finite resonator impedance"));
        }
        Ok(Point { x, a, delta: d, z })
    }

    fn tuned(&mut self, seed: &Point, a: f64, history: Option<&startup::History>) -> Result<Point> {
        let mut point = seed.clone();
        for _ in 0..32 {
            let d = self.arm.tune(point.z);
            point = self.solve(point, a, d, history)?;
            if (point.z.im + self.arm.impedance(d).im).abs() <= 1e-8 * self.arm.r {
                return Ok(point);
            }
        }
        Err(error("resonator detuning fixed point did not converge"))
    }

    // Rescaling a waveform by the current ratio pushes an output that
    // already clips into its rails through the device's bulk junctions.
    // Approach the target in shorter steps of log current instead.
    fn advance(&mut self, seed: &Point, a: f64) -> Result<Point> {
        let failure = match self.tuned(seed, a, None) {
            Err(e) if !is_fatal_osdi_error(&e) && seed.a > 0. => e,
            result => return result,
        };
        let span = (a / seed.a).ln();
        let mut x = seed.clone();
        let (mut done, mut step) = (0., 0.5_f64);
        while done < 1. {
            let target = (done + step).min(1.);
            let level = if target == 1. {
                a
            } else {
                seed.a * (span * target).exp()
            };
            match self.tuned(&x, level, None) {
                Ok(next) => (x, done) = (next, target),
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(_) if step > 1. / 64. => step *= 0.5,
                Err(_) => return Err(failure),
            }
        }
        Ok(x)
    }

    fn root(&mut self, mut lo: Point, mut hi: Point) -> Result<Point> {
        let r = self.arm.r;
        if !(lo.z.re < -r && hi.z.re >= -r) {
            return Err(error("no stable resonator crossing in bracket"));
        }
        for _ in 0..60 {
            let t = (-(lo.z.re + r) / (hi.z.re - lo.z.re)).clamp(0.1, 0.9);
            let a = lo.a + (hi.a - lo.a) * t;
            if !(lo.a < a && a < hi.a) {
                return Err(error("resonator current bracket stalled"));
            }
            let x = self.advance(&lo, a)?;
            if (x.z + self.arm.impedance(x.delta)).abs() <= 1e-7 * r {
                return Ok(x);
            }
            if x.z.re < -r {
                lo = x;
            } else {
                hi = x;
            }
        }
        Err(error("resonator |Z + Zm| exceeds 1e-6 ESR"))
    }

    // Partial derivative with respect to rad/s at fixed peak arm current.
    fn frequency_slope(&mut self, x: &Point) -> Result<Z> {
        let h = 1e-5 * (1. + x.delta);
        let plus = self.solve(x.clone(), x.a, x.delta + h, None)?;
        let minus = self.solve(x.clone(), x.a, x.delta - h, None)?;
        Ok((plus.z - minus.z) * (0.5 / (h * self.arm.ws)) + Z::new(0., self.arm.slope(x.delta)))
    }

    fn check_crossing(&mut self, x: &Point) -> Result<()> {
        let h = 1e-4 * x.a;
        let upper = self.solve(x.clone(), x.a + h, x.delta, None)?;
        let lower = self.solve(x.clone(), x.a - h, x.delta, None)?;
        let da = (upper.z - lower.z) * (0.5 / h);
        let dw = self.frequency_slope(x)?;
        let det = da.re * dw.im - da.im * dw.re;
        let rate = -x.a * det / dw.norm2();
        if !(det > 0. && rate.is_finite() && rate < 0.) {
            return Err(error("unstable resonator Kurokawa determinant"));
        }
        Ok(())
    }

    // dt/d(log A) on the tuned branch. Every readout checks the same
    // growth law as startup quadrature, including the reactance slope.
    fn inverse_growth(&mut self, x: &Point) -> Result<f64> {
        let excess = -x.z.re - self.arm.r;
        let dt = self.frequency_slope(x)?.im / excess;
        if !(excess > 0. && dt > 0. && dt.is_finite()) {
            return Err(error("non-growing resonator startup"));
        }
        Ok(dt)
    }

    fn ladder(&mut self, start: &Point, sf: f64) -> Result<Point> {
        let r = self.arm.r;
        if start.z.re >= -r {
            return Err(error(format!(
                "resonator SF={sf:e}, no growth at the thermal seed"
            )));
        }
        self.inverse_growth(start)?;
        let mut low = start.clone();
        let mut root = None;
        // Preserve the original seed-to-first-crossing search range.
        let mut end = start.a * 1.35_f64.powi(140);
        // Walk in log current. Sample the midpoint of every interval and
        // halve the width near crossings or a possible unresolved extremum.
        const MAX_STEP: f64 = 0.15;
        const MIN_STEP: f64 = 1e-6;
        let mut step = MAX_STEP;
        for _ in 0..1024 {
            if low.a >= end {
                return root.ok_or_else(|| error(format!("resonator SF={sf:e}, 0 crossings")));
            }
            let a = (low.a * step.exp()).min(end);
            if a <= low.a {
                return Err(error("resonator amplitude step stalled"));
            }
            let pair = self
                .tuned(&low, (low.a * a).sqrt(), None)
                .and_then(|mid| self.tuned(&mid, a, None).map(|high| (mid, high)));
            let (mid, high) = match pair {
                Ok(pair) => pair,
                Err(e) if !is_fatal_osdi_error(&e) && step > MIN_STEP => {
                    step *= 0.5;
                    continue;
                }
                Err(e) => {
                    let crossings = if root.is_some() {
                        "1 crossing"
                    } else {
                        "0 crossings"
                    };
                    return Err(error(format!(
                        "resonator SF={sf:e}, incomplete scan after {crossings} at {a:e} A: {e}"
                    )));
                }
            };
            let [l, m, h] = [&low, &mid, &high].map(|p| p.z.re + r);
            // Never discard a witnessed return to growth during refinement.
            if (m >= 0. && h < 0.) || (l >= 0. && m < 0.) {
                return Err(error(format!("resonator SF={sf:e}, at least 2 crossings")));
            }
            let crosses = l < 0. && h >= 0.;
            let bends = (m - l) * (h - m) < 0.;
            let curvature = (l - 2. * m + h).abs();
            let clearance = l.abs().min(m.abs()).min(h.abs());
            // A turning point can sit just across an interval boundary.
            // Compare the second difference to the distance from zero
            // even if the three samples themselves appear monotone.
            let uncertain = curvature > (0.25 * clearance).max(1e-9 * r) && (!crosses || bends);
            if uncertain || (crosses && step > 1e-3) {
                if step <= MIN_STEP {
                    return Err(error(format!(
                        "resonator SF={sf:e}, unresolved crossings near {a:e} A"
                    )));
                }
                step *= 0.5;
                continue;
            }
            for next in [mid, high] {
                if next.z.re < -r {
                    self.inverse_growth(&next)?;
                } else if root.is_none() {
                    let x = self.root(low, next.clone())?;
                    self.check_crossing(&x)?;
                    end = 64. * x.a;
                    root = Some(x);
                }
                low = next;
            }
            step = (2. * step).min(MAX_STEP);
        }
        Err(error(format!(
            "resonator SF={sf:e}, incomplete amplitude scan at step cap"
        )))
    }

    // MOS cutoff creates a slowly decaying current spectrum. Continue the
    // isolated crossing found by the amplitude scan on a private basis,
    // keeping the clamp, motional admittance and stability tests intact.
    fn refine_mos(&mut self, mut point: Point) -> Result<Point> {
        let k = REFINED_HARMONICS / 2;
        self.driven.system.n = 2 * pac::conversion_grid(k);
        self.driven.system.waves.resize_with(k + 1, Vec::new);
        self.blocks.extend(k)?;
        point.x.resize(k + 1, vec![Z::default(); point.x[0].len()]);
        // Keep the bracket local to the original branch. Losing its sign
        // change or reversing its slope must still refuse the orbit.
        let lo = self.advance(&point, point.a * 0.99)?;
        let hi = self.advance(&point, point.a * 1.01)?;
        let root = self.root(lo, hi)?;
        // Resolve aliasing of the weak harmonics before the independent
        // physical check. Startup and pulling use the adjoint sampling grid.
        self.driven.system.n *= 8;
        self.tuned(&root, root.a, None)
    }

    fn pull(&mut self, x: &Point) -> Result<f64> {
        let mut derivative = |pf: f64| -> Result<f64> {
            let mut shifted = |sign: f64| -> Result<f64> {
                self.shunt = sign * pf * 1e-12;
                let lo = self.advance(x, x.a * 0.5)?;
                let hi = self.advance(x, x.a * 1.5)?;
                Ok(self.root(lo, hi)?.delta)
            };
            Ok((shifted(1.)? - shifted(-1.)?) * 1e6 / (2. * pf))
        };
        let coarse = derivative(0.05)?;
        let fine = derivative(0.025)?;
        self.shunt = 0.;
        if !fine.is_finite() || (coarse - fine).abs() > 1e-3 * fine.abs().max(1e-6) {
            return Err(error(format!(
                "unresolved resonator pull {coarse:e} vs {fine:e} ppm/pF"
            )));
        }
        Ok(coarse)
    }
}

// Keep the arm nodes in traversal order. The deck can name the devices in
// any order and either terminal of the inductor can face the positive probe.
struct Lift {
    path: [(usize, Node, f64); 3],
    branch: Node,
    resistor: Option<Node>,
    rows: Vec<usize>,
    dim: usize,
}

impl Lift {
    fn bind(
        full: &Circuit,
        open: &Circuit,
        probe: [Node; 2],
        pins: [[Node; 2]; 3],
    ) -> Result<(Self, Arm, [Node; 2])> {
        let invalid =
            || error("--resonator requires an isolated series L,R,C chain across the probe");
        let [p, n] = probe;
        if p == GROUND || p == n {
            return Err(invalid());
        }
        let mut path = [(0, GROUND, 0.); 3];
        let mut used = [false; 3];
        let mut at = p;
        for (i, step) in path.iter_mut().enumerate() {
            let mut edges = pins
                .iter()
                .enumerate()
                .filter(|(j, pair)| !used[*j] && pair.contains(&at));
            let (j, &[a, b]) = edges.next().ok_or_else(invalid)?;
            if edges.next().is_some() || a == b {
                return Err(invalid());
            }
            let sign = if at == a { 1. } else { -1. };
            at = if at == a { b } else { a };
            if (i == 2) != (at == n) || (i < 2 && (at == GROUND || at == p)) {
                return Err(invalid());
            }
            used[j] = true;
            *step = (j, at, sign);
        }
        let core = &full.core;
        let &(_, _, branch, l) = core
            .inductors
            .iter()
            .find(|&&(a, b, _, _)| [a, b] == pins[0])
            .ok_or_else(invalid)?;
        let (index, &(_, _, r)) = core
            .resistors
            .iter()
            .enumerate()
            .find(|&(_, &(a, b, _))| [a, b] == pins[1])
            .ok_or_else(invalid)?;
        let &(_, _, c) = core
            .capacitors
            .iter()
            .find(|&&(a, b, _)| [a, b] == pins[2])
            .ok_or_else(invalid)?;
        let resistor = core.resistor_branches.get(&index).copied();
        let arm = Arm {
            l,
            r,
            zs: (l / c).sqrt(),
            ws: 1. / (l * c).sqrt(),
        };
        if !(l > 0.
            && c > 0.
            && r > 0.
            && arm.ws > 0.
            && arm.zs > 0.
            && (r + arm.ws + arm.zs).is_finite())
        {
            return Err(error("--resonator requires positive finite L,R,C"));
        }
        if arm.zs / r <= 0.5 {
            return Err(error("resonator arm is critically damped or overdamped"));
        }
        let dim = core.init.len();
        let mut occupied = vec![false; dim];
        for node in [path[0].1, path[1].1, branch].into_iter().chain(resistor) {
            occupied[node.0] = true;
        }
        let mut rows = vec![usize::MAX; open.core.init.len()];
        let voltages = open
            .core
            .names
            .iter()
            .map(|(name, node)| (node, core.names.get(name)));
        let branches = open
            .core
            .branches
            .iter()
            .map(|(name, node)| (node, core.branches.get(name)));
        for (&node, target) in voltages.chain(branches) {
            let target = target.ok_or_else(invalid)?;
            if node == GROUND || *target == GROUND {
                continue;
            }
            if occupied[target.0] && rows[node.0] != target.0 {
                return Err(invalid());
            }
            occupied[target.0] = true;
            rows[node.0] = target.0;
        }
        // Unnamed private equations retain their relative assembly order.
        let mut other = (0..dim).filter(|&i| !occupied[i]);
        for row in &mut rows {
            if *row == usize::MAX {
                *row = other.next().ok_or_else(invalid)?;
            }
        }
        if other.next().is_some() {
            return Err(invalid());
        }
        let terminal = |v| {
            if v == GROUND {
                Ok(GROUND)
            } else {
                rows.iter()
                    .position(|&r| Node(r) == v)
                    .map(Node)
                    .ok_or_else(invalid)
            }
        };
        let nodes = [terminal(p)?, terminal(n)?];
        Ok((
            Self {
                path,
                branch,
                resistor,
                rows,
                dim,
            },
            arm,
            nodes,
        ))
    }

    fn orbit(&self, net: &Network, x: &Point) -> HarmonicBalance {
        let arm = net.arm;
        let omega = arm.ws * (1. + x.delta);
        let [p, n] = net.nodes;
        let mut harmonics = vec![vec![Z::default(); self.dim]; x.x.len()];
        for (h, (out, row)) in harmonics.iter_mut().zip(&x.x).enumerate() {
            for (&j, &value) in self.rows.iter().zip(row) {
                out[j] = value;
            }
            let current = row[self.rows.len()];
            let mut v = voltage(row, p);
            for &(kind, next, sign) in &self.path {
                match kind {
                    0 => {
                        out[self.branch.0] = current * sign;
                        v -= current * Z::new(0., omega * h as f64 * arm.l);
                    }
                    1 => {
                        if let Some(b) = self.resistor {
                            out[b.0] = current * sign;
                        }
                        v -= current * arm.r;
                    }
                    _ if h == 0 => v = voltage(row, n),
                    _ => v -= current * Z::new(0., -arm.zs / (h as f64 * (1. + x.delta))),
                }
                if next != self.path[2].1 {
                    out[next.0] = v;
                }
            }
        }
        let z = voltage(&x.x[1], p) - voltage(&x.x[1], n);
        let mut harmonics = shifted_harmonics(&harmonics, -z.im.atan2(z.re));
        let reference = self
            .rows
            .get(n.0)
            .map_or(Z::default(), |&j| harmonics[1][j]);
        harmonics[1][self.rows[p.0]] = reference + Z::new(z.abs(), 0.);
        HarmonicBalance {
            frequency_hz: omega / TAU,
            harmonics,
            fft_size: net.driven.system.n,
        }
    }
}

impl Circuit {
    /// Solve a series motional arm by driving the same circuit with the
    /// three named primitives removed. Pins are full-circuit L,R,C pairs.
    pub fn harmonic_balance_resonator(
        &self,
        open: &Circuit,
        options: AutoHb,
        pins: [[Node; 2]; 3],
        report: bool,
    ) -> Result<ResonatorPoint> {
        let (lo, hi) = options.frequency_band_hz;
        if !(lo > 0. && hi > lo && hi.is_finite()) {
            return Err(error("invalid resonator frequency band"));
        }
        let (lift, arm, nodes) = Lift::bind(self, open, [options.probe.0, options.probe.1], pins)?;
        let (mut network, dc) = Network::new(open, nodes, arm, options.harmonics)?;
        let z0 = network.small_signal(&dc)?;
        let sf = -z0.re / arm.r;
        if !(sf > 1. && sf.is_finite()) {
            return Err(error(format!("resonator SF={sf:.9} must exceed one")));
        }
        let seed_a = (2. * 1.380649e-23 * self.core.temperature / arm.l).sqrt();
        let mut start = network.tuned(&dc, seed_a, None)?;
        let mut point = network.ladder(&start, sf)?;
        let (orbit, defect) = loop {
            let orbit = lift.orbit(&network, &point);
            if !(lo..=hi).contains(&orbit.frequency_hz)
                || !(lo..=hi).contains(&(arm.ws * (1. + arm.tune(z0)) / TAU))
            {
                return Err(error(
                    "resonator oscillation frequency outside the search band",
                ));
            }
            let defect = (point.z + arm.impedance(point.delta)).abs();
            if !defect.is_finite() || defect > 1e-6 * arm.r {
                return Err(error("resonator impedance residual exceeds 1e-6 ESR"));
            }
            // Refine a spectrum that misses the strict limit while a higher
            // order is available. The deck's own limit decides acceptance.
            if self.resonator_balanced(&orbit, options.harmonics, true)? {
                break (orbit, defect);
            }
            if !open.core.mos1_group.is_empty() && point.x.len() <= MAX_HARMONICS + 1 {
                // Keep the complete coarse network (including its factors and
                // Newton scratch) intact until the new crossing is certified.
                let (mut trial, _) = Network::new(open, nodes, arm, options.harmonics)?;
                match trial.refine_mos(point.clone()) {
                    Ok(refined) => {
                        // Even a numerical failure while evaluating the
                        // determinant leaves this crossing uncertified.
                        trial.check_crossing(&refined)?;
                        network = trial;
                        point = refined;
                    }
                    Err(e)
                        if refinement_stalled(&e)
                            && self.resonator_balanced(&orbit, options.harmonics, false)? =>
                    {
                        break (orbit, defect);
                    }
                    Err(e) => return Err(e),
                }
                continue;
            }
            // An overtone can resolve the selected arm but leave a large
            // omitted harmonic. Verify the whole circuit at higher order
            // before projecting back to the requested spectrum.
            if open.has_inductors() && point.x.len() <= MAX_HARMONICS {
                let mut refined = self.harmonic_balance_resonator(
                    open,
                    AutoHb {
                        harmonics: MAX_HARMONICS,
                        ..options
                    },
                    pins,
                    report,
                )?;
                refined.orbit = self.project_auto(refined.orbit, options.harmonics);
                return Ok(refined);
            }
            if self.resonator_balanced(&orbit, options.harmonics, false)? {
                break (orbit, defect);
            }
            return Err(error(format!(
                "unresolved lifted resonator HB orbit on coprime grid, {}",
                self.hb_truncation_hint()
            )));
        };
        let report = if report {
            // Same full-circuit check as hb_auto_adjoint, with extra mesh
            // refinement for the numerical value of the reported margin.
            let adjoint = self.compute_adjoint(&orbit, self.autonomous_bias()?, true)?;
            if point.x.len() > MAX_HARMONICS + 1 {
                network.driven.system.n = 2 * pac::conversion_grid(point.x.len() - 1);
                start
                    .x
                    .resize(point.x.len(), vec![Z::default(); start.x[0].len()]);
                start = network.tuned(&start, seed_a, None)?;
            }
            let pull_ppm_per_pf = network.pull(&point)?;
            let (t_start_s, t_90_s, coupled) =
                network.startup(&start, &point, z0.re).map_err(|mut e| {
                    if let crate::api::AmsError::ProtocolViolation(msg) = &mut e {
                        msg.push_str(" (resonator startup)");
                    }
                    e
                })?;
            Some(ResonatorReport {
                detuning_ppm: point.delta * 1e6,
                arm_current_a: point.a,
                neg_r_start_ohm: z0.re,
                neg_r_ohm: point.z.re,
                esr_ohm: arm.r,
                pull_ppm_per_pf,
                seed_a,
                t_start_s,
                t_90_s,
                coupled,
                mu2_abs: adjoint.transverse_radius,
                one_minus_mu2: adjoint.transverse_margin,
                defect_ohm: defect,
            })
        } else {
            None
        };
        Ok(ResonatorPoint {
            orbit: self.project_auto(orbit, options.harmonics),
            report,
        })
    }

    // Validate all reconstructed nodes and branch currents independently
    // of the ESR-scale test. The oversampled solve already has many more
    // bins than the retained order, so its next odd grid suffices.
    fn resonator_balanced(
        &self,
        orbit: &HarmonicBalance,
        requested: usize,
        strict: bool,
    ) -> Result<bool> {
        let k = orbit.harmonics.len() - 1;
        let n = if k > requested {
            orbit.fft_size + 1
        } else {
            2 * orbit.fft_size + 1
        };
        let system =
            self.autonomous_system(self.autonomous_bias()?, TAU * orbit.frequency_hz, k, n)?;
        let mut check =
            system.evaluate_grid(&orbit.harmonics, 0., SampleMode::Verify, n, n / 2, None)?;
        // Keep the local test on every requested bin. Check the entire
        // spectrum, including the private tail, against the same row-wise
        // AC peaks as autonomous HB and the timing adjoint.
        let rtol = if strict {
            VERIFY_RTOL
        } else {
            self.hb_truncation_rtol()
        };
        let local = scaled_peak(
            &check.residual[..=requested],
            &check.scale,
            &check.roundoff,
            system.omega,
            rtol,
        );
        let mut verification = Verification::default();
        let defect = if strict {
            verification.measure(&check, system.omega, rtol)
        } else {
            self.hb_truncation_defect(&mut verification, &mut check, system.omega)
        };
        Ok(local <= 1. && defect <= 1.)
    }
}

#[test]
fn invalid_tuning_and_no_representable_current_step() -> Result<()> {
    let mut b = crate::CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 10.);
    let arm = Arm {
        l: 1.,
        r: 1.,
        zs: 10.,
        ws: 10.,
    };
    let (mut net, mut lo) = Network::new(&b.build()?, [p, GROUND], arm, 1)?;
    for d in [f64::NAN, f64::INFINITY, -1., f64::MAX] {
        assert!(net.set_frequency(d).is_err());
    }
    lo.a = 1.;
    lo.z.re = -2.;
    let mut hi = lo.clone();
    hi.a = lo.a.next_up();
    hi.z.re = 0.;
    let err = net.root(lo, hi).err().expect("adjacent current levels");
    assert!(err.to_string().contains("bracket stalled"));
    assert!(!refinement_stalled(&err));
    Ok(())
}
