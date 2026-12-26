//! Observations only. No solver cache, limiter image or counter is borrowed
//! across passes. Only native_accept publishes a trial's endpoint.
use super::*;
use std::io::{self, Write};
use std::sync::OnceLock;
use std::time::Instant;

static LOG: OnceLock<PathBuf> = OnceLock::new();

impl CircuitBuilder {
    /// Enable process-wide CCC trace output. Diagnostic destinations have no
    /// effect on numerical policy or checkpoint identity.
    pub fn set_osdi_shadow_log(path: PathBuf) -> Result<()> {
        LOG.set(path)
            .map_err(|_| error("OSDI shadow log already configured"))
    }
}

#[inline]
pub(super) fn enabled() -> bool {
    LOG.get().is_some()
}

// Read WorkspaceNative.inner directly. Dereferencing WorkspaceNative would
// revoke the accepted limiter image and change the next Newton pass.
pub(super) fn origin(circuit: &Circuit, time: f64) {
    let workspace = circuit.workspace.lock().unwrap();
    let Some(native) = workspace.native.as_ref().map(|w| &w.inner) else {
        return;
    };
    let mut pool = native.pool.lock().unwrap();
    if pool.bsim4_preset != abi::EVAL_BYPASS_MX
        && !matches!(circuit.reduced_preset, Some(ReducedPreset::Mx { .. }))
    {
        return;
    }
    if pool.shadow.is_none() {
        pool.shadow = Shadow::new(circuit);
    }
    let generation = pool.generation;
    if let Some(shadow) = &mut pool.shadow {
        shadow.trial.time = None;
        if shadow.anchor.time != Some(time) {
            // A restored timeline cannot inherit the abandoned quiet streak.
            shadow.reset();
            if native.time == time && native.generation == Some(generation) {
                shadow.anchor.capture(time, &native.x, &native.local_charge);
            }
        }
    }
}

pub(super) fn accept(circuit: &Circuit, time: f64) {
    let workspace = circuit.workspace.lock().unwrap();
    if let Some(native) = &workspace.native {
        if let Some(shadow) = &mut native.inner.pool.lock().unwrap().shadow {
            shadow.commit(time);
        }
    }
}

const UV: [u32; 4] = [50, 100, 250, 500];

#[derive(Default)]
struct Endpoint {
    time: Option<f64>,
    x: Vec<f64>,
    q: Vec<f64>,
}

impl Endpoint {
    fn capture(&mut self, time: f64, x: &[f64], q: &[f64]) {
        self.time = time.is_finite().then_some(time);
        self.x.clear();
        self.x.extend_from_slice(x);
        self.q.clear();
        self.q.extend_from_slice(q);
    }
}

#[derive(Default)]
struct Counts {
    visits: u64,
    anchored: u64,
    quiet: u64,
    pins: [u64; 4],
    sleepable: [u64; 4],
    // Maximum accepted local |delta Q| / (dt * flow_atol), per visit.
    rate_bins: [u64; 5],
}

impl Counts {
    fn add(&mut self, other: &Self) {
        self.visits += other.visits;
        self.anchored += other.anchored;
        self.quiet += other.quiet;
        for i in 0..UV.len() {
            self.pins[i] += other.pins[i];
            self.sleepable[i] += other.sleepable[i];
        }
        for (sum, n) in self.rate_bins.iter_mut().zip(other.rate_bins) {
            *sum += n;
        }
    }

    fn visit(&mut self, dv: f64, rate: Option<f64>, quiet: bool) {
        self.visits += 1;
        if !dv.is_finite() {
            return;
        }
        self.anchored += 1;
        if let Some(rate) = rate {
            self.rate_bins[[0.1, 1., 10., 100.].partition_point(|&v| v < rate)] += 1;
        }
        self.quiet += u64::from(quiet);
        for (i, uv) in UV.into_iter().enumerate() {
            if dv <= f64::from(uv) / 1e6 {
                self.pins[i] += 1;
                self.sleepable[i] += u64::from(quiet);
            }
        }
    }

    fn write(&self, dst: &mut impl Write) -> io::Result<()> {
        write!(
            dst,
            " visits={} anchored={} quiet2={}",
            self.visits, self.anchored, self.quiet
        )?;
        for (i, uv) in UV.into_iter().enumerate() {
            write!(
                dst,
                " pins_{uv}uv={} sleep_{uv}uv={} fraction_{uv}uv={:.9}",
                self.pins[i],
                self.sleepable[i],
                self.sleepable[i] as f64 / self.visits.max(1) as f64
            )?;
        }
        for (bin, count) in ["le0.1", "0.1-1", "1-10", "10-100", "gt100"]
            .into_iter()
            .zip(self.rate_bins)
        {
            write!(dst, " dq_rate_{bin}={count}")?;
        }
        writeln!(dst)
    }
}

#[derive(Default)]
struct Device {
    // Compact local slot and corresponding expanded solution row. Ground
    // is constant. Include only real pins in the voltage test, and every
    // local charge (including private rows) in the quietness test.
    pins: Vec<(usize, usize)>,
    charges: std::ops::Range<usize>,
    flow_atol: f64,
    quiet: u8,
    rate: Option<f64>,
    counts: Counts,
    last_k: Option<u64>,
    jac: Vec<[u64; 2]>,
    rc: Vec<u64>,
    assembly: Option<Interval>,
    private: Private,
}

#[derive(Default)]
struct Private {
    calls: u64,
    cold: u64,
    k_only: u64,
    jac_changed: u64,
    both: u64,
    replay: u64,
    other: u64,
}

// Absolute binary64 bits sort by magnitude with NaNs above infinity.
// f64::max would silently discard a bad row and allow a quiet streak.
fn max_delta(deltas: impl Iterator<Item = f64>) -> f64 {
    f64::from_bits(deltas.map(|d| d.abs().to_bits()).max().unwrap_or(0))
}

impl Device {
    fn commit(&mut self, old: &Endpoint, new: &Endpoint, dt: f64) {
        let max = max_delta(
            old.q[self.charges.clone()]
                .iter()
                .zip(&new.q[self.charges.clone()])
                .map(|(a, b)| a - b),
        );
        let scale = dt * self.flow_atol;
        let rate = max / scale;
        self.rate = (scale.is_finite() && scale > 0. && rate.is_finite()).then_some(rate);
        self.quiet = if self.rate.is_some_and(|r| r <= 1.) {
            self.quiet.saturating_add(1)
        } else {
            0
        };
    }

    // Compare the split descriptor entries, never a hash or G+kC. Native
    // unchanged bits are masked on k changes and cannot answer this question.
    fn classify(
        &mut self,
        block: &PrivateStep<'_>,
        k: f64,
        out: &ReducedValues<'_>,
        replay: bool,
        entries: &[usize],
    ) {
        let p = &mut self.private;
        p.calls += 1;
        let finite_rhs = match out {
            ReducedValues::Active(a) => {
                all_finite(a.f)
                    && all_finite(a.q)
                    && all_finite(a.lim_rhs_resist)
                    && all_finite(a.lim_rhs_react)
                    && a.bound_step.is_none_or(f64::is_finite)
            }
            ReducedValues::Affine(_, d, _) => all_finite(d.affine.as_flattened()),
            ReducedValues::Predicted(rhs) => all_finite(rhs),
        };
        if !finite_rhs || !k.is_finite() || !all_finite(block.sources) || !all_finite(block.x) {
            self.last_k = None;
            p.other += 1;
            return;
        }
        if replay {
            p.replay += 1;
            return;
        }
        let previous = self.last_k.replace(k.to_bits());
        // A pool has a fixed descriptor mapping. Reuse its active indices
        // and allocate split bits only for private matrix observations.
        let mut changed = self.jac.len() != entries.len();
        if changed {
            self.jac.resize(entries.len(), [0; 2]);
        }
        let mut finite = true;
        let mut observe = |old: &mut [u64; 2], jr: f64, jq: f64| {
            let pair = [jr.to_bits(), jq.to_bits()];
            finite &= jr.is_finite() & jq.is_finite();
            changed |= *old != pair;
            *old = pair;
        };
        match out {
            ReducedValues::Active(out) => {
                for (old, &i) in self.jac.iter_mut().zip(entries) {
                    observe(old, out.jr[i], out.jq[i]);
                }
            }
            ReducedValues::Affine(anchor, d, _) => {
                // Affine anchors omit zero entries. Restore their positions
                // using the same descriptor order as ReducedValues::jacobian.
                let mut terms = anchor.terms.iter().peekable();
                for (old, &(_, slot)) in self.jac.iter_mut().zip(&d.slots.static_slots) {
                    if let Some(term) = terms.next_if(|t| t.static_slot == slot) {
                        observe(old, term.jr, term.jq);
                    } else {
                        observe(old, 0., 0.);
                    }
                }
            }
            ReducedValues::Predicted(_) => unreachable!("residual always replays"),
        }
        let rc = block.g_ii.iter().chain(block.c_ii).map(|v| v.to_bits());
        let same_rc = self.rc.iter().copied().eq(rc.clone());
        if !finite || (!same_rc && !(all_finite(block.g_ii) && all_finite(block.c_ii))) {
            self.last_k = None;
            p.other += 1;
            return;
        }
        if !same_rc {
            self.rc.clear();
            self.rc.extend(rc);
        }
        if let Some(previous) = previous {
            let k_changed = previous != k.to_bits();
            if changed {
                p.jac_changed += 1;
                p.both += u64::from(k_changed);
            } else if k_changed && same_rc {
                p.k_only += 1;
            } else {
                p.other += 1;
            }
        } else {
            p.cold += 1;
        }
    }
}

type Interval = (Instant, Instant);

// Wall time is the union of job intervals. Summing worker times or taking
// just the longest tile would misattribute overlapping work to the join.
fn wall(intervals: &mut [Interval]) -> u128 {
    intervals.sort_unstable_by_key(|&(start, _)| start);
    let mut end = None;
    let mut ns = 0;
    for &(a, b) in intervals.iter() {
        let start = end.unwrap_or(a).max(a);
        if b > start {
            ns += (b - start).as_nanos();
            end = Some(b);
        }
    }
    ns
}

#[derive(Default)]
pub(super) struct Dispatch {
    intervals: Vec<Interval>,
    serial: Option<u128>,
    total: u128,
    compute: u128,
}

impl Dispatch {
    pub(super) fn scatter<I: Iterator>(
        &mut self,
        jobs: I,
        workers: usize,
        run: impl Fn(I::Item) -> Result<()> + Sync,
    ) -> Result<()>
    where
        I::Item: Send,
    {
        let (count, upper) = jobs.size_hint();
        if workers <= 1 || count <= 1 || upper != Some(count) {
            // Serial spans are disjoint. Keep the per-job clock boundary,
            // but skip the queue, interval storage and subsequent sort.
            let start = Instant::now();
            let mut compute = 0;
            for job in jobs {
                let t = Instant::now();
                run(job)?;
                compute += t.elapsed().as_nanos();
            }
            self.serial = Some(compute);
            self.total += start.elapsed().as_nanos();
            return Ok(());
        }
        let now = Instant::now();
        self.intervals.resize(count, (now, now));
        let start = Instant::now();
        let result = sticky_jobs(jobs.zip(&mut self.intervals), workers, |(job, span)| {
            let t = Instant::now();
            let result = run(job);
            *span = (t, Instant::now());
            result
        });
        self.total += start.elapsed().as_nanos();
        if result.is_err() {
            self.intervals.clear();
        }
        result
    }
}

#[derive(Default)]
pub(super) struct Chunk {
    first: usize,
    layouts: Arc<[BoundLayout]>,
    devices: Vec<Option<Device>>,
    pub(super) span: Option<Interval>,
}

impl Chunk {
    pub(super) fn assembly(
        &mut self,
        j: usize,
        span: Interval,
        block: &PrivateStep<'_>,
        k: f64,
        out: &ReducedValues<'_>,
        replay: bool,
    ) {
        if let Some(Some(d)) = self.devices.get_mut(j) {
            d.assembly = Some(span);
            let entries = &self.layouts[self.first + j].layout.active_entries;
            d.classify(block, k, out, replay, entries);
        }
    }
}

#[derive(Default)]
pub(super) struct Shadow {
    anchor: Endpoint,
    trial: Endpoint,
    pub(super) chunks: Vec<Chunk>,
    accepted: u64,
    previous: Option<(u64, u64)>,
    stages: u64,
    repeats: u64,
    passes: u64,
    jacobian_passes: u64,
    eval: Dispatch,
    private_ns: u128,
    scatter_passes: u64,
    pub(super) scatter: Dispatch,
    scatter_ns: u128,
}

impl Shadow {
    fn new(circuit: &Circuit) -> Option<Box<Self>> {
        // prepare_osdi_model resolves BSIM aliases to lower-case descriptors.
        let bsim4 = |r: &ArenaRecipe| Bsim::from_card(&r.model, &[]) == Some(Bsim::Bsim4);
        let recipes = &circuit.core.recipes;
        // No bank is installed for other model families. Keep repeated
        // origin checks allocation-free even on a large non-BSIM4 deck.
        if !recipes.iter().any(|(r, _)| bsim4(r)) {
            return None;
        }
        let mut bank = Box::<Self>::default();
        bank.chunks
            .reserve_exact(recipes.len().div_ceil(REDUCED_CHUNK));
        let mut offset = 0;
        for (i, ((r, _), layout)) in circuit
            .core
            .recipes
            .iter()
            .zip(circuit.core.layouts.iter())
            .enumerate()
        {
            if i % REDUCED_CHUNK == 0 {
                bank.chunks.push(Chunk {
                    first: i,
                    layouts: Arc::clone(&circuit.core.layouts),
                    devices: Vec::with_capacity((recipes.len() - i).min(REDUCED_CHUNK)),
                    span: None,
                });
            }
            let charges = offset..offset + layout.rows.len();
            offset = charges.end;
            let bsim = bsim4(r);
            bank.chunks.last_mut().unwrap().devices.push(bsim.then(|| {
                Device {
                    pins: layout
                        .layout
                        .node_mapping
                        .iter()
                        .take(r.terminals.len())
                        .filter(|&&p| p != abi::GROUND)
                        .map(|&p| (p as usize, layout.rows[p as usize]))
                        .collect(),
                    charges,
                    flow_atol: circuit.current_tolerance(),
                    ..Default::default()
                }
            }));
        }
        Some(bank)
    }

    fn reset(&mut self) {
        self.anchor.time = None;
        for d in self
            .chunks
            .iter_mut()
            .flat_map(|c| &mut c.devices)
            .flatten()
        {
            d.quiet = 0;
            d.rate = None;
        }
    }

    pub(super) fn capture(&mut self, t: f64, x: &[f64], q: &[f64]) {
        self.trial.capture(t, x, q);
    }

    fn commit(&mut self, time: f64) {
        self.accepted += 1;
        if self.trial.time != Some(time) {
            self.reset();
            return;
        }
        if let Some(old) = self.anchor.time.filter(|&t| t < time) {
            for d in self
                .chunks
                .iter_mut()
                .flat_map(|c| &mut c.devices)
                .flatten()
            {
                d.commit(&self.anchor, &self.trial, time - old);
            }
        } else {
            self.reset();
        }
        std::mem::swap(&mut self.anchor, &mut self.trial);
    }

    pub(super) fn evaluated(
        &mut self,
        plan: &ReducedDevicePlan,
        stage: u64,
        jacobian: bool,
        step: &ReducedStep<'_>,
        packed: &[f64],
        elapsed: Duration,
    ) {
        if self.previous.map(|p| p.0) != Some(stage) {
            self.stages += 1;
            self.repeats += u64::from(self.previous.is_some_and(|p| p.1 == step.k.to_bits()));
            self.previous = Some((stage, step.k.to_bits()));
        }
        self.passes += 1;
        self.jacobian_passes += u64::from(jacobian);
        self.eval.total += elapsed.as_nanos();
        let spans = &mut self.eval.intervals;
        spans.clear();
        spans.extend(self.chunks.iter_mut().filter_map(|c| c.span.take()));
        self.eval.compute += wall(spans);
        spans.clear();
        let mut offset = 0;
        for (batch, chunk) in self.chunks.iter_mut().enumerate() {
            let len = plan.gathers[batch].len;
            let x = if len == 0 {
                step.x
            } else {
                &packed[offset..offset + len]
            };
            offset += len;
            for (j, device) in chunk.devices.iter_mut().enumerate() {
                let Some(d) = device else { continue };
                if let Some(span) = d.assembly.take() {
                    spans.push(span);
                }
                let dv = if self.anchor.time.is_some() {
                    let binding = plan.binding(chunk.first + j);
                    max_delta(
                        d.pins
                            .iter()
                            .map(|&(p, row)| x[binding[p] as usize] - self.anchor.x[row]),
                    )
                } else {
                    f64::INFINITY
                };
                d.counts.visit(dv, d.rate, d.quiet >= 2);
            }
        }
        self.private_ns += wall(spans);
    }

    pub(super) fn scattered(&mut self, elapsed: Duration) {
        self.scatter_passes += 1;
        let ns = elapsed.as_nanos();
        self.scatter_ns += ns;
        if let Some(compute) = self.scatter.serial.take() {
            self.scatter.compute += compute;
        } else if self.scatter.intervals.is_empty() {
            // Scalar fallback has no pool dispatch.
            self.scatter.compute += ns;
            self.scatter.total += ns;
        } else {
            self.scatter.compute += wall(&mut self.scatter.intervals);
            self.scatter.intervals.clear();
        }
    }

    fn report(&self, dst: &mut impl Write) -> io::Result<()> {
        let mut p = Private::default();
        let mut counts = Counts::default();
        let mut devices = 0;
        for d in self.chunks.iter().flat_map(|c| &c.devices).flatten() {
            devices += 1;
            counts.add(&d.counts);
            p.calls += d.private.calls;
            p.cold += d.private.cold;
            p.k_only += d.private.k_only;
            p.jac_changed += d.private.jac_changed;
            p.both += d.private.both;
            p.replay += d.private.replay;
            p.other += d.private.other;
        }
        write!(dst, "ccc_shadow devices={devices} accepted={} stages={} k_repeats={} k_repeat_rate={:.9} eval_passes={} jacobian_passes={} scatter_passes={} ",
            self.accepted, self.stages, self.repeats, self.repeats as f64 / self.stages.saturating_sub(1).max(1) as f64, self.passes, self.jacobian_passes, self.scatter_passes)?;
        write!(dst, "eval_ns={} eval_compute_ns={} eval_dispatch_join_ns={} private_assembly_ns={} scatter_ns={} scatter_compute_ns={} scatter_dispatch_join_ns={} ",
            self.eval.total, self.eval.compute, self.eval.total - self.eval.compute, self.private_ns,
            self.scatter_ns, self.scatter.compute, self.scatter.total - self.scatter.compute)?;
        write!(dst, "private_calls={} private_cold={} private_k_only={} private_jac_changed={} private_both={} private_replay={} private_other={}",
            p.calls, p.cold, p.k_only, p.jac_changed, p.both, p.replay, p.other)?;
        counts.write(dst)?;
        for (id, d) in self.chunks.iter().flat_map(|c| &c.devices).enumerate() {
            if let Some(d) = d {
                write!(dst, "ccc_device id={id}")?;
                d.counts.write(dst)?;
            }
        }
        Ok(())
    }
}

impl Drop for Shadow {
    fn drop(&mut self) {
        if self.passes == 0 {
            return;
        }
        let Some(path) = LOG.get() else { return };
        let mut report = Vec::new();
        if let Err(e) = self.report(&mut report).and_then(|()| {
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(path)?
                .write_all(&report)
        }) {
            let _ = writeln!(io::stderr(), "CCC shadow log {}: {e}", path.display());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn osdi_ccc_shadow_quiet_requires_two_commits_and_inclusive_thresholds() {
        let mut bank = Shadow::default();
        bank.chunks.push(Chunk {
            devices: vec![Some(Device {
                charges: 0..2,
                flow_atol: 1.,
                ..Default::default()
            })],
            ..Default::default()
        });
        bank.anchor.capture(0., &[0.], &[0., 0.]);
        // Discarded sample before the first accepted endpoint.
        bank.capture(1.5, &[1.], &[0., 0.]);
        bank.capture(1., &[0.], &[0., 1.]);
        bank.commit(1.);
        assert_eq!(bank.chunks[0].devices[0].as_ref().unwrap().quiet, 1);
        bank.capture(2., &[0.], &[0., 2.]);
        bank.commit(2.);
        let d = bank.chunks[0].devices[0].as_mut().unwrap();
        assert_eq!(d.quiet, 2);
        for uv in UV {
            let limit = f64::from(uv) / 1e6;
            d.counts.visit(limit, d.rate, d.quiet >= 2);
            d.counts.visit(limit.next_up(), d.rate, d.quiet >= 2);
        }
        assert_eq!(d.counts.sleepable, [1, 3, 5, 7]);
        bank.capture(3., &[0.], &[0., 3.1]);
        bank.commit(3.);
        assert_eq!(bank.chunks[0].devices[0].as_ref().unwrap().quiet, 0);
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            bank.anchor.capture(3., &[0.], &[0., 0.]);
            bank.capture(4., &[0.], &[bad, 0.]);
            bank.commit(4.);
            let d = bank.chunks[0].devices[0].as_ref().unwrap();
            assert_eq!((d.quiet, d.rate), (0, None));
            assert!(!max_delta([0., bad, 0.].into_iter()).is_finite());
        }
    }

    #[test]
    fn osdi_ccc_shadow_attributes_private_rebuilds_by_split_bits() {
        let mut d = Device::default();
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian.push((0, 0));
        let block = PrivateStep {
            x: &[0.],
            g_ii: &[1.],
            c_ii: &[1.],
            sources: &[0.],
        };
        let mut observe = |k, g, c, replay| {
            d.classify(
                &block,
                k,
                &ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                    scatter: &map,
                    f: &[0.],
                    q: &[0.],
                    jr: &[g],
                    jq: &[c],
                    lim_rhs_resist: &[0.],
                    lim_rhs_react: &[0.],
                    limited: false,
                    bound_step: None,
                }),
                replay,
                &[0],
            );
        };
        observe(1., 2., 1., false);
        observe(2., 2., 1., false);
        observe(2., 0., 2., false); // same G+kC, different split
        observe(2., 0., 2., true);
        observe(2_f64.next_up(), -0., 2., false);
        observe(3., f64::NAN, 2., false);
        observe(4., f64::NAN, 2., false);
        observe(5., 1., f64::INFINITY, false);
        d.classify(
            &block,
            6.,
            &ReducedValues::Predicted(&[f64::NAN]),
            true,
            &[0],
        );
        assert_eq!(d.private.calls, 9);
        assert_eq!(d.private.other, 4);
        assert_eq!(d.last_k, None);
        assert_eq!(d.private.cold, 1);
        assert_eq!(d.private.k_only, 1);
        assert_eq!(d.private.jac_changed, 2);
        assert_eq!(d.private.both, 1);
        assert_eq!(d.private.replay, 1);
    }

    #[test]
    fn osdi_ccc_shadow_wall_counts_overlap_once() {
        let t = Instant::now();
        let at = |ns| t + Duration::from_nanos(ns);
        assert_eq!(wall(&mut [(at(8), at(11)), (t, at(4)), (at(3), at(6))]), 9);
    }

    #[test]
    fn empty_bank_and_ordered_dispatch_after_failure() -> Result<()> {
        assert!(Shadow::new(&crate::parse_netlist("R1 n 0 1")?).is_none());
        assert_eq!(wall(&mut []), 0);
        let mut shadow = Shadow::default();
        for workers in [1, 4, 8] {
            let dispatch = &mut shadow.scatter;
            let err = dispatch
                .scatter(0..129, workers, |i| match i {
                    3 | 97 => Err(error(format!("bad job {i}"))),
                    _ => Ok(()),
                })
                .unwrap_err();
            assert!(err.to_string().contains("bad job 3"));
            let mut rows = [0; 129];
            dispatch.scatter(rows.iter_mut().enumerate(), workers, |(i, v)| {
                *v = i + 1;
                Ok(())
            })?;
            assert_eq!(rows, std::array::from_fn(|i| i + 1));
            shadow.scattered(Duration::ZERO);
            shadow.scatter.scatter(
                std::iter::from_fn(|| None::<()>),
                workers,
                |_| unreachable!(),
            )?;
            shadow.scattered(Duration::ZERO);
        }
        let mut log = vec![];
        shadow.report(&mut log).unwrap();
        let log = String::from_utf8(log).unwrap();
        assert!(log.starts_with("ccc_shadow devices=0 "));
        assert!(!log.contains("NaN"));
        Ok(())
    }
}
