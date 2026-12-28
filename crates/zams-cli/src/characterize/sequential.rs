use super::{
    engine::{Bench, Fixture, Trace, Window},
    oracle::{boundary, capture, crossing},
    Result,
};
use zams_solve::{linear::Backend, voltage, Circuit, Source};

pub(super) const LEAKAGE_LOAD: f64 = 1e-15;

fn step(b: &Bench, ramp: f64) -> f64 {
    let divisions = if b.cell.name == "DFF" { 40. } else { 20. };
    b.spec.step.min(ramp / divisions)
}

// Clock in q before applying the final data vector. The latch can only
// hold different data while closed. The DFF can also hold it at clk=1.
pub fn condition(b: &Bench, mask: usize, q: bool, ramp: f64) -> ([Source; 2], Window) {
    let v = b.spec.rails[0];
    let period = (4. * ramp).max(b.spec.settle * 0.5);
    let mut clk = b.edge(period, ramp, v, true);
    if mask & 2 == 0 {
        clk.extend(b.edge(2. * period, ramp, v, false));
    }
    let mid = 3. * period;
    let high = mask & 1 != 0;
    let data = if high == q {
        Source::Dc(if high { v } else { 0. })
    } else {
        Source::Pwl(b.edge(mid, ramp, v, high))
    };
    let w = Window {
        start: 2.25 * period,
        measure_from: 2.25 * period,
        mid,
        stop: mid + ramp / 2. + b.spec.settle,
        step: step(b, ramp),
        pin: 0,
    };
    ([data, Source::Pwl(clk)], w)
}

pub fn settled(b: &mut Bench, mask: usize, q: bool) -> Result<(Circuit, Vec<f64>)> {
    let v = b.spec.rails[0];
    let (inputs, w) = condition(b, mask, q, 40e-12);
    let c = b.circuit(v, &inputs, Fixture::Load(LEAKAGE_LOAD))?;
    let out = c.node("q").unwrap();
    let mut sim = b.simulator(c, w.step)?;
    sim.advance(w.stop)?;
    sim.finish_transient()?;
    // Remove displacement current without losing the selected stable branch.
    sim.circuit.set_implicit_ptc(true);
    let x = sim
        .circuit
        .operating_point_at(sim.time, Some(&sim.x), None, &Backend::Sparse)?;
    let target = if q { v } else { 0. };
    for level in [sim.voltage(out), voltage(&x, out)] {
        if (level - target).abs() > 0.01 * v {
            return Err(crate::Exit::Inconclusive.error(format!(
                "unsettled Q={level} V for mask {mask}, expected {target} V"
            )));
        }
    }
    Ok((sim.circuit, x))
}

#[derive(Clone, Copy)]
pub struct Capture {
    pub data: f64,
    pub clock: f64,
    pub rise: bool,
    pub load: f64,
}

impl Capture {
    // First open the slave with opposite data. Even a perfectly symmetric
    // latch at its metastable DC solution is then initialized electrically.
    fn trial(
        self,
        b: &mut Bench,
        probe: Option<(bool, i64)>,
        settle: f64,
    ) -> Result<(Trace, Window)> {
        let s = b.spec;
        let v = s.rails[0];
        let dr = s.ramp(self.data);
        let cr = s.ramp(self.clock);
        let period = (dr.max(cr) * 4.).max(s.settle * 0.5);
        let latch = b.cell.name == "LATCH";
        let target = period * 4. + settle;
        let mut clk = b.edge(period, cr, v, true);
        clk.extend(b.edge(2. * period, cr, v, false));
        let mut d = b.edge(3. * period, dr, v, self.rise);
        if let Some((hold, tick)) = probe {
            let offset = tick as f64 * 1e-15;
            if hold {
                d.extend(b.edge(target + offset, dr, v, !self.rise));
            } else {
                d = b.edge(target - offset, dr, v, self.rise);
            }
            if latch {
                clk.extend(b.edge(2.5 * period, cr, v, true));
            }
        }
        clk.extend(b.edge(target, cr, v, !latch || probe.is_none()));
        let window = Window {
            start: 2.25 * period,
            // Exclude feedthrough from the data edge at three periods.
            measure_from: 3.5 * period + settle,
            mid: target,
            stop: target + period + s.settle,
            step: step(b, cr.min(dr)),
            pin: 1,
        };
        let trace = b.transient(
            v,
            &[Source::Pwl(d), Source::Pwl(clk)],
            Fixture::Load(self.load),
            window,
        )?;
        Ok((trace, window))
    }

    pub fn clock_arc(self, b: &mut Bench, settle: f64) -> Result<(Trace, Window)> {
        let (mut t, w) = self.trial(b, None, settle)?;
        t.output.retain(|p| p.0 >= w.start);
        t.current.retain(|p| p.0 >= w.start);
        if !capture(&t.output, b.spec.rails[0], self.rise, w.mid, f64::INFINITY) {
            return Err("invalid reference capture".into());
        }
        Ok((t, w))
    }

    // Match the transparent Liberty data arc, including its slew, load and
    // integration window. The opening clock edge has a separate delay.
    fn latch_data_delay(self, b: &mut Bench) -> Result<f64> {
        let v = b.spec.rails[0];
        let ramp = b.spec.ramp(self.data);
        let data = Source::Pwl(b.edge(ramp, ramp, v, self.rise));
        let w = Window::ramp(b.spec, ramp, 0);
        let t = b.transient(v, &[data, Source::Dc(v)], Fixture::Load(self.load), w)?;
        if !capture(&t.output, v, self.rise, w.mid, f64::INFINITY) {
            return Err("invalid transparent latch reference".into());
        }
        Ok(crossing(&t.output, v / 2., self.rise).unwrap() - w.mid)
    }

    pub fn constraints(self, b: &mut Bench) -> Result<[i64; 2]> {
        let (reference, w) = self.clock_arc(b, 0.)?;
        let v = b.spec.rails[0];
        let c2q = crossing(&reference.output, v / 2., self.rise).unwrap() - w.mid;
        let safe = (w.mid / 8. * 1e15).floor() as i64;
        let mut edges = [0; 2];
        for (i, hold) in [false, true].into_iter().enumerate() {
            let latch_setup = b.cell.name == "LATCH" && !hold;
            let delay = if latch_setup {
                self.latch_data_delay(b)?
            } else {
                c2q
            };
            let mut probe = |tick| -> Result<bool> {
                let (t, w) = self.trial(b, Some((hold, tick)), 0.)?;
                let start = t.output.partition_point(|p| p.0 < w.start);
                let launch = if latch_setup {
                    w.mid - tick as f64 * 1e-15
                } else {
                    w.mid
                };
                Ok(capture(&t.output[start..], v, self.rise, launch, delay))
            };
            let edge = boundary(safe, (safe / 8).max(1), &mut probe)?
                .ok_or("no passing/failing pushout bracket")?;
            if !probe(edge)? || probe(edge - 1)? {
                return Err("unstable pushout edge".into());
            }
            edges[i] = edge;
        }
        Ok(edges)
    }
}

// Prepare Q independently of the starting data. With clk high, change
// data after capture, so a falling edge can also see d != iq on a DFF.
pub fn hidden(b: &Bench, pin: usize, before: usize, q: bool, ramp: f64) -> ([Source; 2], Window) {
    let v = b.spec.rails[0];
    let p = (4. * ramp).max(b.spec.settle * 0.5);
    let mut clk = b.edge(p, ramp, v, true);
    if before & 2 == 0 {
        clk.extend(b.edge(2. * p, ramp, v, false));
    }
    let high = before & 1 != 0;
    let mut data = vec![];
    if high != q {
        data.extend(b.edge(3. * p, ramp, v, high));
    }
    if pin == 0 {
        data.extend(b.edge(4. * p, ramp, v, !high));
    } else {
        clk.extend(b.edge(4. * p, ramp, v, before & 2 == 0));
    }
    let d = if data.is_empty() {
        Source::Dc(if high { v } else { 0. })
    } else {
        Source::Pwl(data)
    };
    (
        [d, Source::Pwl(clk)],
        Window {
            start: 3.5 * p,
            measure_from: 3.5 * p,
            mid: 4. * p,
            stop: 4. * p + ramp / 2. + b.spec.settle,
            step: step(b, ramp),
            pin,
        },
    )
}

#[cfg_attr(
    not(test),
    expect(dead_code, reason = "opt-in API alongside the 1D Liberty search")
)]
mod surface {
    use super::Result;
    use std::collections::{BTreeMap, BTreeSet};

    /// Closed integer intervals. Positive setup advances the first D edge,
    /// positive hold delays the return edge. Both increase the data window.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub struct SurfaceConfig {
        pub setup_fs: (i64, i64),
        pub hold_fs: (i64, i64),
        pub resolution_fs: i64,
        /// Global limit on distinct (setup, hold) trials, excluding the reference.
        pub max_probes: usize,
    }

    impl SurfaceConfig {
        pub(super) fn validate(self) -> Result<()> {
            if self.setup_fs.0 >= self.setup_fs.1 || self.hold_fs.0 >= self.hold_fs.1 {
                return Err("setup and hold bounds must be strictly increasing".into());
            }
            if !(1..=2000).contains(&self.resolution_fs) {
                return Err("capture resolution must be in 1..=2000 fs".into());
            }
            Ok(())
        }
    }

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub struct CaptureSample {
        pub pass: bool,
        /// Signed pushout relative to the reference, absent for no crossing.
        pub clk_to_q_delta_fs: Option<i64>,
    }

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub enum CellStatus {
        Pass,
        Fail,
        Unresolved,
    }

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub struct SurfaceCell {
        pub setup_fs: (i64, i64),
        pub hold_fs: (i64, i64),
        pub status: CellStatus,
    }

    #[derive(Debug, Clone, PartialEq, Eq)]
    pub struct CaptureSurface2D {
        config: SurfaceConfig,
        cells: Vec<SurfaceCell>,
        samples: BTreeMap<(i64, i64), CaptureSample>,
    }

    impl CaptureSurface2D {
        pub fn cells(&self) -> &[SurfaceCell] {
            &self.cells
        }

        pub fn samples(&self) -> &BTreeMap<(i64, i64), CaptureSample> {
            &self.samples
        }

        /// Versioned, fixed-width encoding in coordinate order, independent
        /// of host word size, worker count and completion order.
        pub fn canonical_digest(&self) -> String {
            use zams_cli::pdk_install::{hex, sha256_bytes};
            let mut bytes = b"zams.capture2d/1\0".to_vec();
            let c = self.config;
            for x in [
                c.setup_fs.0,
                c.setup_fs.1,
                c.hold_fs.0,
                c.hold_fs.1,
                c.resolution_fs,
            ] {
                bytes.extend(x.to_le_bytes());
            }
            for n in [c.max_probes, self.cells.len(), self.samples.len()] {
                bytes.extend((n as u64).to_le_bytes());
            }
            for cell in &self.cells {
                let (s, h) = (cell.setup_fs, cell.hold_fs);
                for x in [s.0, s.1, h.0, h.1] {
                    bytes.extend(x.to_le_bytes());
                }
                bytes.push(match cell.status {
                    CellStatus::Pass => 0,
                    CellStatus::Fail => 1,
                    CellStatus::Unresolved => 2,
                });
            }
            for (&(s, h), sample) in self.samples() {
                bytes.extend(s.to_le_bytes());
                bytes.extend(h.to_le_bytes());
                bytes.push(sample.pass.into());
                bytes.push(sample.clk_to_q_delta_fs.is_some().into());
                bytes.extend(sample.clk_to_q_delta_fs.unwrap_or_default().to_le_bytes());
            }
            hex(&sha256_bytes(&bytes))
        }
    }

    // Children partition the integer lattice without sharing edges. The
    // parent stencil is a subset of the child stencils, even on odd spans.
    fn halves((lo, hi): (i64, i64), limit: u64) -> impl Iterator<Item = (i64, i64)> {
        let mid = if lo.abs_diff(hi) > limit {
            lo.midpoint(hi)
        } else {
            hi
        };
        std::iter::once((lo, mid)).chain((mid < hi).then(|| (mid + 1, hi)))
    }

    impl SurfaceCell {
        fn span(self) -> u64 {
            self.setup_fs
                .0
                .abs_diff(self.setup_fs.1)
                .max(self.hold_fs.0.abs_diff(self.hold_fs.1))
        }

        fn split(self, limit: u64, children: &mut Vec<Self>) {
            for setup_fs in halves(self.setup_fs, limit) {
                for hold_fs in halves(self.hold_fs, limit) {
                    children.push(Self {
                        setup_fs,
                        hold_fs,
                        status: CellStatus::Unresolved,
                    });
                }
            }
        }

        fn near_failure(self, failed: &BTreeSet<(i64, i64)>, radius: i64) -> bool {
            let expand = |(a, b): (i64, i64)| a.saturating_sub(radius)..=b.saturating_add(radius);
            let x = expand(self.setup_fs);
            let y = expand(self.hold_fs);
            failed
                .range((*x.start(), i64::MIN)..=(*x.end(), i64::MAX))
                .any(|&(_, h)| y.contains(&h))
        }

        fn stencil(self) -> [(i64, i64); 9] {
            let axis = |(a, b): (i64, i64)| [a, a.midpoint(b), b];
            let setup = axis(self.setup_fs);
            let hold = axis(self.hold_fs);
            std::array::from_fn(|i| (setup[i / 3], hold[i % 3]))
        }

        // None requests refinement. Test both directions on every row and
        // column. A local delay change larger than the input timing change
        // is a cliff, even when both endpoint captures still pass.
        fn classify(self, surface: &CaptureSurface2D) -> Option<CellStatus> {
            let points = self.stencil();
            let mut failures = 0;
            let mut reversal = false;
            let mut cliff = false;
            for (i, &point) in points.iter().enumerate() {
                let Some(p) = surface.samples.get(&point) else {
                    return Some(CellStatus::Unresolved);
                };
                failures += usize::from(!p.pass);
                for stride in [1, 3] {
                    if i < stride || (stride == 1 && i % 3 == 0) {
                        continue;
                    }
                    let neighbor = points[i - stride];
                    let prev = surface.samples[&neighbor];
                    reversal |= prev.pass && !p.pass;
                    if let (Some(a), Some(b)) = (p.clk_to_q_delta_fs, prev.clk_to_q_delta_fs) {
                        let step = point
                            .0
                            .abs_diff(neighbor.0)
                            .max(point.1.abs_diff(neighbor.1));
                        cliff |= a.abs_diff(b) > step;
                    }
                }
            }
            let span = self.span();
            let resolution = surface.config.resolution_fs as u64;
            // Do not infer a broad pass from nine agreeing samples. Even on
            // flat plateaus a pocket can sit between all of these probes.
            if failures == 0 && !cliff && span <= 2 * resolution {
                return Some(CellStatus::Pass);
            }
            if failures == points.len() && !cliff {
                return Some(CellStatus::Fail);
            }
            if span > resolution {
                return None;
            }
            // Block the entire last bracket. Reversals and unseparated
            // cliffs carry an explicit uncertainty label.
            Some(if reversal || failures == 0 {
                CellStatus::Unresolved
            } else {
                CellStatus::Fail
            })
        }
    }

    /// Probe each breadth-first batch in submission order. A solver error
    /// invalidates the run. Incomplete stencils remain visible in the result.
    /// Pass certifies samples at the requested spacing. Use 1 fs for
    /// exhaustive coverage of every integer point in passing cells.
    pub fn characterize_2d_capture_surface(
        config: SurfaceConfig,
        mut probe: impl FnMut(&[(i64, i64)]) -> Result<Vec<CaptureSample>>,
    ) -> Result<CaptureSurface2D> {
        config.validate()?;
        let mut surface = CaptureSurface2D {
            config,
            cells: Vec::new(),
            samples: BTreeMap::new(),
        };
        let mut pending = vec![SurfaceCell {
            setup_fs: config.setup_fs,
            hold_fs: config.hold_fs,
            status: CellStatus::Unresolved,
        }];
        let mut failed = BTreeSet::new();
        let limit = config.resolution_fs as u64;
        while !pending.is_empty() {
            let remaining = config.max_probes - surface.samples.len();
            let jobs: Vec<_> = pending
                .iter()
                .flat_map(|cell| cell.stencil())
                .filter(|p| !surface.samples.contains_key(p))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .take(remaining)
                .collect();
            if !jobs.is_empty() {
                let results = probe(&jobs)?;
                if results.len() != jobs.len()
                    || results
                        .iter()
                        .any(|r| r.pass && r.clk_to_q_delta_fs.is_none())
                {
                    return Err("incomplete joint capture measurements".into());
                }
                for (point, sample) in jobs.into_iter().zip(results) {
                    if !sample.pass {
                        failed.insert(point);
                    }
                    surface.samples.insert(point, sample);
                }
            }
            let can_refine = surface.samples.len() < config.max_probes;
            let mut children = Vec::new();
            for mut cell in pending {
                if let Some(status) = cell.classify(&surface) {
                    cell.status = status;
                } else if can_refine {
                    cell.split(limit, &mut children);
                    continue;
                }
                surface.cells.push(cell);
            }
            // A clipped pocket can graze an otherwise passing neighbor.
            // Revisit those leaves after finer probes have landed. Allow
            // one half-step plus the 1 fs between disjoint siblings.
            if children.is_empty() && limit > 1 && !failed.is_empty() {
                let radius = config.resolution_fs / 2 + 1;
                surface.cells.retain_mut(|cell| {
                    if cell.status != CellStatus::Pass || !cell.near_failure(&failed, radius) {
                        return true;
                    }
                    if can_refine && cell.span() > limit {
                        cell.split(limit, &mut children);
                        return false;
                    }
                    cell.status = CellStatus::Unresolved;
                    true
                });
            }
            pending = children;
        }
        surface
            .cells
            .sort_unstable_by_key(|cell| (cell.setup_fs, cell.hold_fs));
        Ok(surface)
    }

    #[derive(Debug, Clone, PartialEq, Eq)]
    pub struct LibertyProjection {
        pub setup_constraint_fs: i64,
        pub hold_constraint_fs: i64,
        pub pareto_frontier: Vec<(i64, i64)>,
    }

    /// Within the characterized rectangle, (S,H) admits all s >= S and h >= H.
    /// Thus every blocked cell requires S > s_max OR H > h_max, even for
    /// disconnected islands. Sweep their upper corners from right to left,
    /// retaining exactly the nondominated starts of passing quadrants.
    pub fn project_conservative_liberty(surface: &CaptureSurface2D) -> Result<LibertyProjection> {
        let c = surface.config;
        let mut blocked = BTreeMap::new();
        for cell in surface
            .cells()
            .iter()
            .filter(|cell| cell.status != CellStatus::Pass)
        {
            let hold = blocked.entry(cell.setup_fs.1).or_insert(cell.hold_fs.1);
            *hold = (*hold).max(cell.hold_fs.1);
        }
        let mut pareto_frontier = Vec::new();
        let mut hold = c.hold_fs.0;
        let mut reaches_left = true;
        for (setup, top) in blocked.into_iter().rev() {
            if top < hold {
                continue;
            }
            if setup < c.setup_fs.1 {
                pareto_frontier.push((setup + 1, hold));
            }
            if top == c.hold_fs.1 {
                reaches_left = false;
                break;
            }
            hold = top + 1;
        }
        if reaches_left {
            pareto_frontier.push((c.setup_fs.0, hold));
        }
        pareto_frontier.reverse();
        // Prefer the smallest total aperture, then smaller setup on a tie.
        let &(setup_constraint_fs, hold_constraint_fs) = pareto_frontier
            .iter()
            .min_by_key(|&&(s, h)| (i128::from(s) + i128::from(h), s))
            .ok_or_else(|| crate::Exit::Inconclusive.error("no passing joint capture quadrant"))?;
        Ok(LibertyProjection {
            setup_constraint_fs,
            hold_constraint_fs,
            pareto_frontier,
        })
    }
}

pub use surface::*;

#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "joint timing is opt-in alongside the 1D Liberty search"
    )
)]
impl Capture {
    /// Solve both D transitions in each transient. The built-in MOS DFF
    /// and a supplied flat DFF deck follow the same bench and pushout rule.
    pub fn dff_surface(
        self,
        spec: &super::Spec,
        config: SurfaceConfig,
    ) -> Result<CaptureSurface2D> {
        use super::engine::sweep;
        config.validate()?;
        let cell = *spec
            .cells
            .iter()
            .find(|c| c.name == "DFF")
            .ok_or("joint capture requires a DFF")?;
        if !(1..=256).contains(&spec.threads)
            || !self.load.is_finite()
            || self.load < 0.
            || [self.data, self.clock]
                .iter()
                .any(|&slew| !(1e-15..=1e-7).contains(&spec.ramp(slew)))
        {
            return Err("invalid DFF capture conditions".into());
        }
        let (reference, _) = sweep(spec, cell, &[()], |b, _| {
            let (trace, w) = self.clock_arc(b, 0.)?;
            let delay = crossing(&trace.output, spec.rails[0] / 2., self.rise)
                .ok_or("missing reference Q crossing")?
                - w.mid;
            Ok((w, delay))
        })?;
        let (w, delay) = reference[0];
        let safe = (w.mid / 8. * 1e15).floor() as i64;
        if [config.setup_fs, config.hold_fs]
            .iter()
            .any(|&(lo, hi)| lo < -safe || hi > safe)
        {
            return Err("DFF capture offsets exceed the conditioned window".into());
        }
        characterize_2d_capture_surface(config, |points| {
            Ok(sweep(spec, cell, points, |b, &point| {
                self.joint_trial(b, w, delay, point)
            })?
            .0)
        })
    }

    fn joint_trial(
        self,
        b: &mut Bench,
        w: Window,
        reference: f64,
        (setup_fs, hold_fs): (i64, i64),
    ) -> Result<CaptureSample> {
        if i128::from(setup_fs) + i128::from(hold_fs) <= 0 {
            return Ok(CaptureSample {
                pass: false,
                clk_to_q_delta_fs: None,
            });
        }
        let v = b.spec.rails[0];
        let dr = b.spec.ramp(self.data);
        let cr = b.spec.ramp(self.clock);
        let period = w.mid / 4.;
        let mut clk = b.edge(period, cr, v, true);
        clk.extend(b.edge(2. * period, cr, v, false));
        clk.extend(b.edge(w.mid, cr, v, true));

        let enter = w.mid - setup_fs as f64 * 1e-15;
        let leave = w.mid + hold_fs as f64 * 1e-15;
        let mut d = b.edge(enter, dr, v, self.rise);
        let tail = b.edge(leave, dr, v, !self.rise);
        // Intersect overlapping ramps at their common voltage. Both
        // 50% crossings stay at the requested offsets even for a runt.
        if d.last().unwrap().0 >= tail[0].0 {
            let peak = (enter + leave) / 2.;
            let level = (0.5 + (leave - enter) / (2. * dr)).min(1.);
            d.retain(|p| p.0 < peak);
            d.push((peak, v * if self.rise { level } else { 1. - level }));
        }
        let last = d.last().unwrap().0;
        d.extend(tail.into_iter().filter(|p| p.0 > last));
        let trace = b.transient(
            v,
            &[Source::Pwl(d), Source::Pwl(clk)],
            Fixture::Load(self.load),
            w,
        )?;
        let start = trace.output.partition_point(|p| p.0 < w.start);
        let q = &trace.output[start..];
        Ok(CaptureSample {
            pass: capture(q, v, self.rise, w.mid, reference),
            clk_to_q_delta_fs: crossing(q, v / 2., self.rise)
                .map(|t| ((t - w.mid - reference) * 1e15).round() as i64),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::Spec;
    use super::*;

    fn check_dff_leakage(issue: &str, library: Option<&std::path::Path>) -> Result<()> {
        use super::super::{
            engine::{sweep, Target},
            extract,
            power::PowerMode,
        };
        use std::{fs, path::Path};

        let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/issues")
            .join(issue);
        let path = dir.join("dff.toml");
        let mut spec = Spec::parse(&fs::read_to_string(&path)?, &path, false)?;
        let scratch = crate::Scratch::new()?;
        if let Some(lib) = library {
            let deck = scratch.0.join("dff.sp");
            let src = fs::read_to_string(dir.join("dff.sp"))?;
            fs::write(&deck, src.replace("bsim4_ecl.osdi", lib.to_str().unwrap()))?;
            spec.deck = Some(deck);
        }
        let (_, wrapper) = extract::prepare(&spec, PowerMode::Legacy)?;
        let cell = Target {
            deck: wrapper.as_ref(),
            ..spec.cells[0].into()
        };
        // At fixed D and CLK both stored bits must give distinct, balanced
        // DC roots. Check the slave too, independent of the output driver.
        let mut solve = |threads| -> Result<_> {
            spec.threads = threads;
            let jobs = [(0, false), (0, true), (1, false), (1, true)];
            let (rows, _) = sweep(&spec, cell, &jobs, |b, &(mask, high)| {
                let (c, x) = settled(b, mask, high)?;
                let t = condition(b, mask, high, 40e-12).1.stop;
                let q = voltage(&x, c.node("q").unwrap());
                let slave = voltage(&x, c.node("s").unwrap());
                let rail = -voltage(&x, c.branch("vrail").unwrap());
                let target = if high { 1.8 } else { 0. };
                // The transmission-gate cell has one inversion from S to Q.
                let storage = if library.is_some() {
                    target
                } else {
                    1.8 - target
                };
                assert!((q - target).abs() < 1e-7, "Q={q}");
                assert!((slave - storage).abs() < 1e-6, "S={slave}");
                assert!(rail > 0. && rail < 1e-7, "I={rail}");
                for r in c.dc_residual(t, &x)? {
                    assert!(r.abs() < 1e-10, "DC residual {r}");
                }
                let mut charge = 0.;
                if mask == 0 {
                    let capture = Capture {
                        rise: high,
                        data: spec.slews[0],
                        clock: spec.slews[0],
                        load: spec.loads[0],
                    };
                    let (trace, _) = capture.clock_arc(b, 0.)?;
                    let dv = trace.output.last().unwrap().1 - trace.output[0].1;
                    assert!(dv.abs() > 1.7 && (dv > 0.) == high);
                    for pair in trace.current.windows(2) {
                        let [(t0, i0), (t1, i1)] = [pair[0], pair[1]];
                        charge += (t1 - t0) * (i0 + i1) / 2.;
                    }
                    let expected = capture.load * dv;
                    assert!((charge - expected).abs() < 0.01 * expected.abs());
                }
                Ok([q, slave, rail, charge].map(f64::to_bits))
            })?;
            Ok(rows)
        };
        assert_eq!(solve(1)?, solve(4)?);
        Ok(())
    }

    #[test]
    fn issue_1308_clock_selected_osdi_state_survives_dc_release() -> Result<()> {
        let lib = zams_cli::env_compat::osdi_dir(None)?.join("osdi/bsim4_ecl.osdi");
        if !lib.is_file() {
            return Ok(());
        }
        check_dff_leakage("1308", Some(&lib))
    }

    #[test]
    fn issue_1328_body_resistance_gear_crosses_both_clock_edges() -> Result<()> {
        check_dff_leakage("1328", None)
    }

    fn measured(pass: bool) -> CaptureSample {
        CaptureSample {
            pass,
            clk_to_q_delta_fs: Some(0),
        }
    }

    fn synthetic(config: SurfaceConfig, f: impl Fn(i64, i64) -> CaptureSample) -> CaptureSurface2D {
        characterize_2d_capture_surface(config, |jobs| {
            Ok(jobs.iter().map(|&(s, h)| f(s, h)).collect())
        })
        .unwrap()
    }

    fn check_projection(surface: &CaptureSurface2D) -> LibertyProjection {
        let p = project_conservative_liberty(surface).unwrap();
        assert!(p
            .pareto_frontier
            .contains(&(p.setup_constraint_fs, p.hold_constraint_fs)));
        assert!(p
            .pareto_frontier
            .windows(2)
            .all(|w| w[0].0 < w[1].0 && w[0].1 > w[1].1));
        for &(s, h) in &p.pareto_frontier {
            for cell in surface.cells() {
                if cell.setup_fs.1 >= s && cell.hold_fs.1 >= h {
                    assert_eq!(cell.status, CellStatus::Pass);
                }
            }
            let mut admitted = 0;
            for (&(x, y), sample) in surface.samples() {
                if x >= s && y >= h {
                    assert!(sample.pass, "admitted ({x},{y}) at ({s},{h})");
                    admitted += 1;
                }
            }
            assert!(admitted > 0);
        }
        p
    }

    #[test]
    fn narrow_diagonal_island_between_independent_scans() {
        let pass = |s: i64, h: i64| {
            s >= 0
                && h >= 0
                && !((4277..=15_721).contains(&s) && (17_211..=20_711).contains(&(s + h)))
        };
        for hold in [false, true] {
            let edge = boundary(28_000, 3500, |tick| {
                Ok::<_, ()>(if hold {
                    pass(28_000, tick)
                } else {
                    pass(tick, 28_000)
                })
            })
            .unwrap();
            assert_eq!(edge, Some(0));
        }
        let config = SurfaceConfig {
            setup_fs: (-4000, 28_000),
            hold_fs: (-4000, 28_000),
            resolution_fs: 1000,
            max_probes: 10_000,
        };
        let surface = synthetic(config, |s, h| measured(pass(s, h)));
        assert!(surface
            .samples()
            .iter()
            .any(|(&(s, h), p)| s > 0 && h > 0 && !p.pass));
        // Exact rectangle/strip intersection, including every unsampled
        // integer point and the two clipped ends of the 3.5 ps island.
        let mut hits = 0;
        for cell in surface.cells() {
            let (s, h) = (cell.setup_fs, cell.hold_fs);
            let (left, right) = (s.0.max(4277), s.1.min(15_721));
            let hit = left <= right && left + h.0 <= 20_711 && right + h.1 >= 17_211;
            if hit {
                hits += 1;
                assert_ne!(cell.status, CellStatus::Pass);
                assert!((s.1 - s.0).max(h.1 - h.0) <= config.resolution_fs);
            }
            if cell.status == CellStatus::Pass {
                assert!(s.0 >= 0 && h.0 >= 0);
            }
        }
        assert!(hits > 0 && surface.cells().iter().any(|c| c.status == CellStatus::Fail));
        let p = check_projection(&surface);
        for (s, h) in p.pareto_frontier {
            assert!(s >= 0 && h >= 0 && (s > 15_721 || s.max(4277) + h > 20_711));
        }
    }

    #[test]
    fn sequential_dff_map() {
        let mut spec = Spec::parse(
            "cell=\"DFF\"\nsettle_ps=110",
            std::path::Path::new("probe.toml"),
            false,
        )
        .unwrap();
        let arc = Capture {
            data: 6e-12,
            clock: 12e-12,
            rise: true,
            load: 5e-15,
        };
        let config = SurfaceConfig {
            setup_fs: (12_000, 16_000),
            hold_fs: (0, 4000),
            resolution_fs: 1000,
            max_probes: 256,
        };
        // The entire box admits two full ramps. A failed trial with a Q
        // crossing here measures pushout, not a collapsed input pulse.
        let one = arc.dff_surface(&spec, config).unwrap();
        let tight = one.samples()[&(12_000, 0)];
        assert!(!tight.pass && tight.clk_to_q_delta_fs.unwrap() > 0);
        assert!(one.samples()[&(12_000, 2000)].pass);
        assert!(one.samples()[&(14_000, 0)].pass);
        let p = check_projection(&one);
        assert!(p.pareto_frontier.len() >= 2);
        assert_eq!(p.pareto_frontier.first().unwrap().0, 12_000);
        assert_eq!(p.pareto_frontier.last().unwrap().1, 0);
        spec.threads = 4;
        let four = arc.dff_surface(&spec, config).unwrap();
        assert_eq!(one, four);
        assert_eq!(one.canonical_digest(), four.canonical_digest());
        eprintln!("DFF {:?} {}", p.pareto_frontier, one.canonical_digest());
    }

    #[test]
    fn exact_signed_lattice_and_complete_frontier() {
        let config = SurfaceConfig {
            setup_fs: (i64::MAX - 17, i64::MAX),
            hold_fs: (i64::MIN, i64::MIN + 14),
            resolution_fs: 1,
            max_probes: 18 * 15,
        };
        let surface = synthetic(config, |s, h| {
            let (x, y) = (s - config.setup_fs.0, h - config.hold_fs.0);
            measured(x + y >= 7 && (x, y) != (11, 9))
        });
        let mut grid = std::collections::BTreeMap::new();
        for cell in surface.cells() {
            for s in cell.setup_fs.0..=cell.setup_fs.1 {
                for h in cell.hold_fs.0..=cell.hold_fs.1 {
                    let pass = cell.status == CellStatus::Pass;
                    assert!(grid.insert((s, h), pass).is_none());
                    if pass {
                        assert!(surface.samples()[&(s, h)].pass);
                    }
                }
            }
        }
        assert_eq!(grid.len(), 18 * 15);
        assert!(!grid[&(config.setup_fs.0 + 11, config.hold_fs.0 + 9)]);
        let projection = check_projection(&surface);
        for &(s, h) in grid.keys() {
            let blocked = grid
                .iter()
                .any(|(&(x, y), &pass)| x >= s && y >= h && !pass);
            let admitted = projection
                .pareto_frontier
                .iter()
                .any(|&(x, y)| x <= s && y <= h);
            assert_eq!(admitted, !blocked);
        }
    }

    #[test]
    fn budget_and_cliff_never_imply_a_pass() {
        let mut config = SurfaceConfig {
            setup_fs: (0, 4000),
            hold_fs: (0, 4000),
            resolution_fs: 1000,
            max_probes: 36,
        };
        let partial = synthetic(config, |s, h| measured(s + h > 0));
        assert_eq!(partial.samples().len(), config.max_probes);
        assert_eq!(partial.cells()[0].status, CellStatus::Unresolved);
        assert_eq!(
            check_projection(&partial).pareto_frontier,
            [(0, 2001), (2001, 0)]
        );
        config.max_probes = 8;
        let incomplete = synthetic(config, |_, _| measured(true));
        assert_eq!(incomplete.cells()[0].status, CellStatus::Unresolved);
        assert!(project_conservative_liberty(&incomplete).is_err());

        config.resolution_fs = 2000;
        config.max_probes = 256;
        let flat = synthetic(config, |_, _| measured(true));
        let spike = synthetic(config, |s, h| CaptureSample {
            pass: true,
            clk_to_q_delta_fs: Some(if (s, h) == (2000, 2000) { 4000 } else { 0 }),
        });
        assert_eq!(flat.samples().len(), 9);
        assert!(spike.samples().len() > flat.samples().len());
        assert_eq!(spike.cells()[0].status, CellStatus::Unresolved);
        check_projection(&spike);
        assert_ne!(flat.canonical_digest(), spike.canonical_digest());
    }

    #[test]
    fn invalid_inputs_fail_before_probing() {
        let config = SurfaceConfig {
            setup_fs: (-1000, 1000),
            hold_fs: (-1000, 1000),
            resolution_fs: 1000,
            max_probes: 100,
        };
        for invalid in [
            SurfaceConfig {
                setup_fs: (1, 1),
                ..config
            },
            SurfaceConfig {
                hold_fs: (0, -1),
                ..config
            },
            SurfaceConfig {
                resolution_fs: 0,
                ..config
            },
            SurfaceConfig {
                resolution_fs: -1,
                ..config
            },
            SurfaceConfig {
                resolution_fs: 2001,
                ..config
            },
        ] {
            assert!(characterize_2d_capture_surface(invalid, |_| panic!(
                "invalid bounds reached solver"
            ))
            .is_err());
        }
        assert!(characterize_2d_capture_surface(config, |_| Err("solver error".into())).is_err());
        assert!(characterize_2d_capture_surface(config, |_| Ok(vec![])).is_err());
        assert!(characterize_2d_capture_surface(config, |jobs| Ok(vec![
            CaptureSample {
                pass: true,
                clk_to_q_delta_fs: None
            };
            jobs.len()
        ]))
        .is_err());
    }
}
