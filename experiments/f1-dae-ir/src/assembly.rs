use std::{
    any::{Any, TypeId},
    collections::BTreeMap,
    sync::Arc,
    thread,
};

use crate::{
    Binder, DaeDevice, DaeEvalContract, Entry, Stamp,
    slot_map::SlotMap,
    stamp::{History, Input},
};

/// Dispatch is the only difference between the two assembly engines.
pub trait Assembler: Default + Send {
    fn evaluate(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>);
}

pub trait Register<D: DaeDevice> {
    fn register(&mut self, device: Bound<D>);
}

pub struct Work<'a> {
    terms: &'a mut [f64],
    history: Option<&'a mut [History]>,
}

pub struct Bound<D: DaeDevice> {
    device: D,
    slots: D::Slots,
    index: usize,
}

impl<D: DaeDevice> Bound<D> {
    #[inline]
    pub(crate) fn eval(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        let mut stamp = Stamp {
            values: work.terms,
            history: work.history.as_deref_mut().map(|h| &mut h[self.index]),
        };
        self.device.eval(&self.slots, at, &mut stamp);
    }
}

trait Batch: Any + Send {
    fn run(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>);
}

impl<D: DaeDevice> Batch for Vec<Bound<D>> {
    fn run(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        for device in self {
            device.eval(at, work);
        }
    }
}

/// One dynamic call per homogeneous batch, with no model list in this engine.
#[derive(Default)]
pub struct GenericAssembler(BTreeMap<TypeId, Box<dyn Batch>>);

impl<D: DaeDevice> Register<D> for GenericAssembler {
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

    pub fn push<D: DaeDevice>(&mut self, device: D)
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
        let active = inputs
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.map(|_| i))
            .collect();
        let map = SlotMap::bind(active, |i| inputs[i].unwrap()).expect("unique stamp keys");
        let output = Assembly {
            entries: map.groups().map(|(key, _)| (key, 0.0)).collect(),
            limited: false,
        };
        Circuit {
            dim: self.dim,
            params: self.params,
            workers,
            map,
            output,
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

pub struct Circuit<A> {
    dim: usize,
    params: usize,
    workers: Vec<Worker<A>>,
    map: SlotMap<Entry>,
    terms: Vec<f64>,
    output: Assembly,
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
    pub fn assemble(&mut self, at: DaeEvalContract<'_>) -> &Assembly {
        assert_eq!((at.x.len(), at.p.len()), (self.dim, self.params));
        if self.workers.len() == 1 {
            self.workers[0].run(at, &mut self.terms);
        } else {
            thread::scope(|scope| {
                let mut tail = self.terms.as_mut_slice();
                for worker in &mut self.workers {
                    let (part, rest) = tail.split_at_mut(worker.count);
                    tail = rest;
                    scope.spawn(move || worker.run(at, part));
                }
            });
        }
        // Fold from +0.0 in key order. No partial sums across workers.
        let sums = self.map.reduce(|i| self.terms[i]);
        for ((_, value), (_, sum)) in self.output.entries.iter_mut().zip(sums) {
            *value = sum;
        }
        self.output.limited = at.enable_lim()
            && self
                .workers
                .iter()
                .any(|w| w.history.iter().any(|h| h.limited));
        if at.enable_lim() {
            self.pending = true;
        }
        &self.output
    }

    /// Commit the last DC/TRAN candidate. AC and audit are read-only probes.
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
