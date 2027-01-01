use std::{
    any::{Any, TypeId},
    collections::BTreeMap,
    sync::Arc,
    thread,
};
use zams_pattern::SlotMap;

use super::{
    adjoint::AcStamp,
    stamp::{History, Input},
    Binder, DaeEvalContract, DeviceIr, Entry, EvalMode, ParamId, Stamp, GROUND,
};
use crate::Complex64;

/// Dispatch policy for one worker's bound instances.
pub trait Assembler: Default + Send {
    fn evaluate(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>);
}

/// Bind a device to its worker once, before evaluation.
pub trait Register<D: DeviceIr> {
    fn register(&mut self, device: Bound<D>);
}

/// Disjoint scratch for one partition. Read-only probes have no history.
pub struct Work<'a> {
    terms: &'a mut [f64],
    history: Option<&'a mut [History]>,
}

/// A device and its worker-local stamp handles.
pub struct Bound<D: DeviceIr> {
    device: D,
    slots: D::Slots,
    index: usize,
}

impl<D: DeviceIr> Bound<D> {
    /// Dispatch policies select the noise or DAE pass outside the device loop.
    #[inline]
    pub fn eval<const NOISE: bool>(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        let mut stamp = Stamp {
            values: work.terms,
            history: work.history.as_deref_mut().map(|h| &mut h[self.index]),
        };
        if NOISE {
            self.device.eval_noise(&self.slots, at, &mut stamp);
        } else {
            self.device.eval(&self.slots, at, &mut stamp);
        }
    }
}

trait DeviceBatch: Any + Send {
    fn ac_partials(&self, at: DaeEvalContract<'_>, out: &mut [AcStamp]) -> crate::Result<()>;
    fn run_dp(
        &self,
        at: DaeEvalContract<'_>,
        id: ParamId,
        selected: &[bool],
        out: &mut Stamp<'_>,
    ) -> bool;
    fn run(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>);
}

impl<D: DeviceIr> DeviceBatch for Vec<Bound<D>> {
    fn ac_partials(&self, at: DaeEvalContract<'_>, out: &mut [AcStamp]) -> crate::Result<()> {
        for d in self {
            d.device.ac_partials(at, &mut out[d.index])?;
        }
        Ok(())
    }

    fn run_dp(
        &self,
        at: DaeEvalContract<'_>,
        id: ParamId,
        selected: &[bool],
        out: &mut Stamp<'_>,
    ) -> bool {
        for d in self {
            if selected[d.index] && !d.device.eval_dp(&d.slots, at, id, out) {
                return false;
            }
        }
        true
    }

    fn run(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        if at.mode() == EvalMode::Noise {
            for device in self {
                device.eval::<true>(at, work);
            }
        } else {
            for device in self {
                device.eval::<false>(at, work);
            }
        }
    }
}

/// One dynamic call per homogeneous batch, with no model list in this engine.
#[derive(Default)]
pub struct GenericAssembler(BTreeMap<TypeId, Box<dyn DeviceBatch>>);

impl<D: DeviceIr> Register<D> for GenericAssembler {
    fn register(&mut self, device: Bound<D>) {
        // Type erasure occurs at bind time only. Evaluation order can now
        // change freely because no group writes a shared destination.
        let batch = self
            .0
            .entry(TypeId::of::<D>())
            .or_insert_with(|| Box::new(Vec::<Bound<D>>::new()));
        (batch.as_mut() as &mut dyn Any)
            .downcast_mut::<Vec<Bound<D>>>()
            .expect("one batch per TypeId")
            .push(device);
    }
}

impl Assembler for GenericAssembler {
    fn evaluate(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        for batch in self.0.values() {
            batch.run(at, work);
        }
    }
}

#[derive(Default)]
struct Worker<A> {
    engine: A,
    history: Vec<History>,
    count: usize,
}

// A few hundred devices per partition take less time to evaluate than
// starting and joining scoped threads. Use the same grain for both engines.
const MIN_DEVICES_PER_THREAD: usize = 1024;

/// Add instances in lexical path order, as in LinearStamps. The partition
/// only changes scratch addresses, never a StampKey.
pub struct Builder<A> {
    dim: usize,
    params: usize,
    next: usize,
    affine: bool,
    workers: Vec<(Worker<A>, Vec<Input>)>,
}

impl<A: Assembler> Builder<A> {
    pub fn new(dim: usize, params: usize, threads: usize) -> Self {
        assert!(threads > 0);
        Self {
            dim,
            params,
            next: 0,
            affine: true,
            workers: (0..threads)
                .map(|_| (Worker::default(), Vec::new()))
                .collect(),
        }
    }

    pub fn push<D: DeviceIr>(&mut self, device: D)
    where
        A: Register<D>,
    {
        self.push_with_capacitance_rank(device, self.next);
    }

    /// The shipped total_capacitance pass adds native before prepared
    /// stamps, unlike Q. Supply the separate ordering at bind time only.
    pub fn push_with_capacitance_rank<D: DeviceIr>(&mut self, device: D, rank: usize)
    where
        A: Register<D>,
    {
        self.affine &= device.is_affine();
        let path = self.next;
        self.next += 1;
        let worker = path % self.workers.len();
        let (w, inputs) = &mut self.workers[worker];
        let slots = device.bind(&mut Binder {
            dim: self.dim,
            params: self.params,
            path,
            start: inputs.len(),
            inputs,
        });
        if rank != path {
            for (entry, key) in inputs[w.count..].iter_mut().flatten() {
                if matches!(entry, Entry::C(..)) {
                    key.path = rank;
                }
            }
        }
        w.engine.register(Bound {
            device,
            slots,
            index: w.history.len(),
        });
        w.history.push(History::default());
        w.count = inputs.len();
    }

    /// Project and rank contributions before freezing, retaining scratch
    /// offsets even for pins omitted from the final gather.
    pub(crate) fn project_inputs(
        &mut self,
        mut keep: impl FnMut(Entry, &mut zams_pattern::StampKey) -> bool,
    ) {
        for (_, local) in &mut self.workers {
            for input in local {
                if let Some((entry, key)) = input {
                    if !keep(*entry, key) {
                        *input = None;
                    }
                }
            }
        }
    }

    pub fn build(self) -> Circuit<A> {
        let mut inputs = Vec::new();
        let mut workers = Vec::new();
        for (worker, local) in self.workers {
            inputs.extend(local);
            workers.push(worker);
        }
        let bind = |noise| {
            let active = inputs
                .iter()
                .enumerate()
                .filter_map(|(i, v)| {
                    let (entry, _) = (*v)?;
                    (matches!(entry, Entry::Noise(..)) == noise).then_some(i)
                })
                .collect();
            let map = SlotMap::bind(active, |i| inputs[i].unwrap()).expect("unique stamp keys");
            let output = Assembly {
                dim: self.dim,
                params: self.params,
                mode: if noise {
                    EvalMode::Noise
                } else {
                    EvalMode::CleanAudit
                },
                entries: map.groups().map(|(key, _)| (key, 0.0)).collect(),
                limited: false,
            };
            (map, output)
        };
        // Round-robin binding gives the smallest partition floor(n / workers)
        // devices. Keep every partition and its scratch layout in either case.
        let assembly_threads = if self.next / workers.len() >= MIN_DEVICES_PER_THREAD {
            workers.len()
        } else {
            1
        };
        // Only devices that declared a column participate in its probe.
        // Deduplicate repeated pins and branches of the same instance.
        let mut paths = BTreeMap::<usize, Vec<usize>>::new();
        for &(entry, key) in inputs.iter().flatten() {
            if let Entry::Fp(_, p) | Entry::Qp(_, p) = entry {
                let v = paths.entry(p).or_default();
                if v.last() != Some(&key.path) {
                    v.push(key.path);
                }
            }
        }
        Circuit {
            paths,
            affine: self.affine,
            dim: self.dim,
            params: self.params,
            workers,
            assembly_threads,
            dae: bind(false),
            noise: bind(true),
            terms: vec![0.0; inputs.len()],
            pending: false,
            owner: Arc::new(()),
        }
    }
}

pub struct Assembly {
    pub(super) dim: usize,
    pub(super) params: usize,
    pub(super) mode: EvalMode,
    entries: Vec<(Entry, f64)>,
    pub limited: bool,
}

impl Assembly {
    pub(crate) fn unlimited_ac(&self, n: usize) -> bool {
        self.mode == EvalMode::Ac && !self.limited && self.dim == n
    }

    pub fn entries(&self) -> &[(Entry, f64)] {
        &self.entries
    }

    // Match both sparse supports, ignoring structural zeros. A clamp,
    // row projection or additional live stamp must never reuse this LU.
    pub(crate) fn matches_dc_jacobian(&self, matrix: &crate::linear::Matrix) -> bool {
        let actual = self.entries.iter().filter_map(|&(key, v)| match key {
            Entry::J(i, j) if v != 0. => Some((i, j, v)),
            _ => None,
        });
        let expected = (0..matrix.dim()).flat_map(|i| {
            matrix
                .row(i)
                .iter()
                .filter_map(move |&(j, v)| (v != 0.).then_some((i, j, v)))
        });
        self.dim == matrix.dim() && !self.limited && actual.eq(expected)
    }

    /// Project each independent source through a complex transpose solve.
    /// Both terminals see the same realization with opposite signs.
    pub fn output_psd(&self, adjoint: impl Fn(usize) -> Complex64) -> f64 {
        let gain = |i| {
            if i == GROUND {
                Complex64::default()
            } else {
                adjoint(i)
            }
        };
        self.entries
            .iter()
            .map(|&(entry, psd)| {
                let Entry::Noise(p, n) = entry else {
                    panic!("expected noise assembly")
                };
                (gain(p) - gain(n)).norm2() * psd
            })
            .sum()
    }

    pub fn get(&self, key: Entry) -> f64 {
        self.entries
            .binary_search_by_key(&key, |&(k, _)| k)
            .map_or(0.0, |i| self.entries[i].1)
    }
}

/// Accepted limiter biases only. A trial never becomes part of a checkpoint.
pub struct Snapshot {
    owner: Arc<()>,
    biases: Vec<f64>,
}

impl Snapshot {
    pub fn biases(&self) -> &[f64] {
        &self.biases
    }
}

/// Frozen device bindings and trial state, independent of [`crate::Circuit`].
pub struct Circuit<A> {
    pub(super) affine: bool,
    paths: BTreeMap<usize, Vec<usize>>,
    dim: usize,
    pub(super) params: usize,
    workers: Vec<Worker<A>>,
    assembly_threads: usize,
    dae: (SlotMap<Entry>, Assembly),
    noise: (SlotMap<Entry>, Assembly),
    terms: Vec<f64>,
    pending: bool,
    owner: Arc<()>,
}

impl<A: Assembler> Worker<A> {
    fn run(&mut self, at: DaeEvalContract<'_>, terms: &mut [f64]) {
        let history = if at.enable_lim() {
            Some(self.history.as_mut_slice())
        } else {
            None
        };
        self.engine.evaluate(at, &mut Work { terms, history });
    }
}

impl<A: Assembler> Circuit<A> {
    /// Number of equations, including branch currents.
    pub fn dim(&self) -> usize {
        self.dim
    }

    /// Actual assembly concurrency, including the caller.
    pub fn assembly_threads(&self) -> usize {
        self.assembly_threads
    }

    #[inline]
    fn for_each_partition(&mut self, run: impl Fn(usize, &mut Worker<A>, &mut [f64]) + Sync) {
        if self.assembly_threads == 1 {
            let mut tail = self.terms.as_mut_slice();
            for (i, worker) in self.workers.iter_mut().enumerate() {
                let (part, rest) = tail.split_at_mut(worker.count);
                run(i, worker, part);
                tail = rest;
            }
        } else {
            thread::scope(|scope| {
                let run = &run;
                let (first, rest) = self.workers.split_first_mut().unwrap();
                let (head, mut tail) = self.terms.split_at_mut(first.count);
                for (i, worker) in rest.iter_mut().enumerate() {
                    let (part, rest) = tail.split_at_mut(worker.count);
                    tail = rest;
                    scope.spawn(move || run(i + 1, worker, part));
                }
                run(0, first, head);
            });
        }
    }

    pub fn assemble(&mut self, at: DaeEvalContract<'_>) -> &Assembly {
        self.assemble_with(at, |_, indices, terms| {
            indices.iter().fold(0., |v, &i| v + terms[i])
        })
    }

    #[inline]
    pub(crate) fn assemble_with(
        &mut self,
        at: DaeEvalContract<'_>,
        mut reduce: impl FnMut(Entry, &[usize], &[f64]) -> f64,
    ) -> &Assembly {
        assert_eq!((at.x.len(), at.p.len()), (self.dim, self.params));
        self.for_each_partition(|_, worker, part| worker.run(at, part));
        // No partial sums across workers.
        let (map, output) = if at.mode() == EvalMode::Noise {
            &mut self.noise
        } else {
            &mut self.dae
        };
        for ((_, value), (entry, indices)) in output.entries.iter_mut().zip(map.groups()) {
            *value = reduce(entry, indices, &self.terms);
        }
        output.mode = at.mode();
        output.limited = at.enable_lim()
            && self
                .workers
                .iter()
                .any(|w| w.history.iter().any(|h| h.limited));
        if at.enable_lim() {
            self.pending = true;
        }
        output
    }

    /// Commit the last DC/TRAN candidate. AC, noise and audit are read-only probes.
    pub fn accept(&mut self) {
        assert!(self.pending, "no pending trial");
        for h in self.workers.iter_mut().flat_map(|w| &mut w.history) {
            h.accepted = h.trial;
        }
        self.pending = false;
    }

    pub fn rollback(&mut self) {
        for h in self.workers.iter_mut().flat_map(|w| &mut w.history) {
            h.trial = h.accepted;
            h.limited = false;
        }
        self.pending = false;
    }

    pub fn snapshot(&self) -> Snapshot {
        // Undo the round-robin partition so the image is in path order.
        let mut biases = vec![0.0; self.workers.iter().map(|w| w.history.len()).sum()];
        for (i, w) in self.workers.iter().enumerate() {
            let paths = biases.iter_mut().skip(i).step_by(self.workers.len());
            for (dst, h) in paths.zip(&w.history) {
                *dst = h.accepted;
            }
        }
        Snapshot {
            owner: self.owner.clone(),
            biases,
        }
    }

    pub fn restore(&mut self, snapshot: &Snapshot) {
        assert!(
            Arc::ptr_eq(&self.owner, &snapshot.owner),
            "foreign snapshot"
        );
        let stride = self.workers.len();
        for (i, w) in self.workers.iter_mut().enumerate() {
            let paths = snapshot.biases.iter().skip(i).step_by(stride);
            for (h, &v) in w.history.iter_mut().zip(paths) {
                h.accepted = v;
            }
        }
        self.rollback();
    }
}

impl Circuit<GenericAssembler> {
    // Second-order probes use the same homogeneous batches and worker
    // partitions as the DAE. Gather in path order, never in TypeId order.
    pub(super) fn ac_stamps(&mut self, at: DaeEvalContract<'_>) -> crate::Result<Vec<AcStamp>> {
        let count = self.workers.len();
        let partitions: Vec<_> = (0..count)
            .map(|_| std::sync::Mutex::new(Ok(Vec::new())))
            .collect();
        self.for_each_partition(|i, worker, _| {
            let mut out = Vec::new();
            out.resize_with(worker.history.len(), AcStamp::default);
            let result = worker
                .engine
                .0
                .values()
                .try_for_each(|batch| batch.ac_partials(at, &mut out));
            *partitions[i].lock().unwrap() = result.map(|()| out);
        });
        let size = self.workers.iter().map(|w| w.history.len()).sum();
        let mut paths = Vec::new();
        paths.resize_with(size, AcStamp::default);
        for (i, partition) in partitions.into_iter().enumerate() {
            for (dst, stamp) in paths
                .iter_mut()
                .skip(i)
                .step_by(count)
                .zip(partition.into_inner().unwrap()?)
            {
                *dst = stamp;
            }
        }
        Ok(paths)
    }

    /// Assemble (∂F/∂p, ∂Q/∂p) in node order at fixed x without changing
    /// limiter history or the pending trial. The two gathers use the same
    /// contributor order as the primal. A bad instance or column is an error.
    pub fn assemble_dp(
        &mut self,
        at: DaeEvalContract<'_>,
        id: ParamId,
    ) -> crate::Result<(Vec<f64>, Vec<f64>)> {
        if (at.x.len(), at.p.len()) != (self.dim, self.params) {
            return Err(crate::error("invalid DAE derivative dimensions"));
        }
        let count = self.workers.len();
        let mut selected: Vec<_> = self
            .workers
            .iter()
            .map(|w| vec![false; w.history.len()])
            .collect();
        match id {
            ParamId::Shared(p) if p < self.params => {
                for &path in self.paths.get(&p).into_iter().flatten() {
                    selected[path % count][path / count] = true;
                }
            }
            ParamId::Mos1 { path, .. } if path / count < selected[path % count].len() => {
                selected[path % count][path / count] = true;
            }
            _ => return Err(crate::error(format!("invalid DAE parameter {id:?}"))),
        }
        let at = DaeEvalContract::new(EvalMode::CleanAudit, at.x, at.p);
        let unsupported = std::sync::atomic::AtomicBool::new(false);
        self.terms.fill(0.);
        self.for_each_partition(|partition, worker, terms| {
            let mut out = Stamp {
                values: terms,
                history: None,
            };
            for batch in worker.engine.0.values() {
                if !batch.run_dp(at, id, &selected[partition], &mut out) {
                    unsupported.store(true, std::sync::atomic::Ordering::Relaxed);
                }
            }
        });
        if unsupported.into_inner() {
            return Err(crate::error(format!("unsupported DAE parameter {id:?}")));
        }
        let (mut df, mut dq) = (vec![0.; self.dim], vec![0.; self.dim]);
        for (entry, indices) in self.dae.0.groups() {
            let dst = match (id, entry) {
                (ParamId::Shared(p), Entry::Fp(i, j)) if p == j => &mut df[i],
                (ParamId::Shared(p), Entry::Qp(i, j)) if p == j => &mut dq[i],
                (ParamId::Mos1 { .. }, Entry::F(i)) => &mut df[i],
                (ParamId::Mos1 { .. }, Entry::Q(i)) => &mut dq[i],
                _ => continue,
            };
            *dst = indices.iter().fold(0., |v, &i| v + self.terms[i]);
        }
        Ok((df, dq))
    }
}
