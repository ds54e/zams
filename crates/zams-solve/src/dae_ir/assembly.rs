use std::{
    any::{Any, TypeId},
    collections::BTreeMap,
    sync::Arc,
    thread,
};
use zams_pattern::SlotMap;

use super::{
    stamp::{History, Input},
    Binder, DaeEvalContract, DeviceIr, Entry, EvalMode, Stamp, GROUND,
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
    fn run(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>);
}

impl<D: DeviceIr> DeviceBatch for Vec<Bound<D>> {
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
    workers: Vec<(Worker<A>, Vec<Input>)>,
}

impl<A: Assembler> Builder<A> {
    pub fn new(dim: usize, params: usize, threads: usize) -> Self {
        assert!(threads > 0);
        Self {
            dim,
            params,
            next: 0,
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
        Circuit {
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
    entries: Vec<(Entry, f64)>,
    pub limited: bool,
}

impl Assembly {
    pub fn entries(&self) -> &[(Entry, f64)] {
        &self.entries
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
    dim: usize,
    params: usize,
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
    /// Actual assembly concurrency, including the caller.
    pub fn assembly_threads(&self) -> usize {
        self.assembly_threads
    }

    pub fn assemble(&mut self, at: DaeEvalContract<'_>) -> &Assembly {
        assert_eq!((at.x.len(), at.p.len()), (self.dim, self.params));
        if self.assembly_threads == 1 {
            let mut tail = self.terms.as_mut_slice();
            for worker in &mut self.workers {
                let (part, rest) = tail.split_at_mut(worker.count);
                worker.run(at, part);
                tail = rest;
            }
        } else {
            thread::scope(|scope| {
                let (first, rest) = self.workers.split_first_mut().unwrap();
                let (head, mut tail) = self.terms.split_at_mut(first.count);
                for worker in rest {
                    let (part, rest) = tail.split_at_mut(worker.count);
                    tail = rest;
                    scope.spawn(move || worker.run(at, part));
                }
                first.run(at, head);
            });
        }
        // Fold from +0.0 in key order. No partial sums across workers.
        let (map, output) = if at.mode() == EvalMode::Noise {
            &mut self.noise
        } else {
            &mut self.dae
        };
        let sums = map.reduce(|i| self.terms[i]);
        for ((_, value), (_, sum)) in output.entries.iter_mut().zip(sums) {
            *value = sum;
        }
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
