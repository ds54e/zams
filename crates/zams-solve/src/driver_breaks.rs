//! Driver ramp endpoints form a min tournament heap. Leaves are ordered by
//! time, so a strict successor query follows one root-to-leaf path even when
//! the caller moves backwards. AVL balancing bounds that path by O(log B)
//! for B distinct endpoints. Snapshots share untouched subtrees.
use crate::SsL2e;
use std::{
    mem::swap,
    ops::{Deref, Range},
    sync::Arc,
};

// Multiplicities are bounded by the number of endpoints in the input slice.
type Run = (f64, usize);

#[derive(Clone, Debug)]
pub(crate) struct Drivers {
    values: Arc<[SsL2e]>,
    root: Option<Arc<Node>>,
    // driver_mut returns an ordinary &mut SsL2e. Keep that driver's two
    // endpoints out of the heap until the next driver is borrowed.
    editing: Option<usize>,
}

impl Deref for Drivers {
    type Target = [SsL2e];
    fn deref(&self) -> &Self::Target {
        &self.values
    }
}

impl Drivers {
    pub(crate) fn new(values: Arc<[SsL2e]>) -> Self {
        let mut times = Vec::with_capacity(2 * values.len());
        for driver in values.iter() {
            for time in driver.breakpoints() {
                if !time.is_nan() {
                    times.push((time, 1_usize));
                }
            }
        }
        times.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

        // Keep -0 and +0 separate for total_cmp and later cancellations.
        times.dedup_by(|a, b| {
            if a.0.to_bits() != b.0.to_bits() {
                return false;
            }
            b.1 += a.1;
            true
        });
        let root = match times.as_slice() {
            [] => None,
            &[(time, count)] => Some(Node::leaf(time, count)),
            &[(a, ac), (b, bc)] => Some(Node::branch(Node::leaf(a, ac), Node::leaf(b, bc))),
            _ => {
                let range = 0..times.len();
                let (left, right) = Node::split(&times.into(), range);
                Some(Node::branch(left, right))
            }
        };
        Self {
            values,
            root,
            editing: None,
        }
    }

    pub(crate) fn storage(&self) -> &Arc<[SsL2e]> {
        &self.values
    }

    pub(crate) fn get_mut(&mut self, i: usize) -> &mut SsL2e {
        if self.editing != Some(i) {
            let returning = self.editing.map(|j| self.values[j].breakpoints());
            for (k, outgoing) in self.values[i].breakpoints().into_iter().enumerate() {
                if let Some(times) = returning {
                    let incoming = times[k];
                    // Coincident endpoints cancel without detaching a shared
                    // path. Signed zeros must keep their separate leaves.
                    if incoming.to_bits() == outgoing.to_bits() {
                        continue;
                    }
                    if !incoming.is_nan() {
                        Node::insert(&mut self.root, incoming);
                    }
                }
                if !outgoing.is_nan() {
                    Node::remove(&mut self.root, outgoing);
                }
            }
            self.editing = Some(i);
        }
        &mut Arc::make_mut(&mut self.values)[i]
    }

    // First matching time, using the monotone cut (> t or >= t). The
    // original comparisons treat signed zeros as equal and ignore NaNs.
    fn first(&self, matches: impl Fn(f64) -> bool) -> Option<f64> {
        let indexed = self.root.as_ref().and_then(|root| root.first(&matches));
        let Some(i) = self.editing else {
            return indexed;
        };
        self.values[i]
            .breakpoints()
            .into_iter()
            .filter(|&v| matches(v))
            .chain(indexed)
            .min_by(f64::total_cmp)
    }

    pub(crate) fn next_break(&self, t: f64) -> Option<f64> {
        let next = self.first(|v| v > t);
        #[cfg(feature = "verify-driver-breaks")]
        {
            let scan = self
                .iter()
                .flat_map(SsL2e::breakpoints)
                .filter(|&v| v > t)
                .min_by(f64::total_cmp);
            assert_eq!(next.map(f64::to_bits), scan.map(f64::to_bits));
        }
        next
    }

    pub(crate) fn is_corner(&self, t: f64) -> bool {
        let corner = self.first(|v| v >= t) == Some(t);
        #[cfg(feature = "verify-driver-breaks")]
        assert_eq!(corner, self.iter().any(|d| d.breakpoints().contains(&t)));
        corner
    }
}

#[derive(Clone, Debug)]
struct Node {
    min: f64,
    height: u8,
    kind: Kind,
}

#[derive(Clone, Debug)]
enum Kind {
    Leaf { count: usize },
    Branch { left: Arc<Node>, right: Arc<Node> },
    // An untouched balanced subtree. Store its distinct leaves contiguously
    // until an edit or rotation needs its two children.
    Packed(Arc<[Run]>, Range<usize>),
}

impl Node {
    fn split(runs: &Arc<[Run]>, range: Range<usize>) -> (Arc<Self>, Arc<Self>) {
        let mid = range.start + range.len() / 2;
        let child = |range: Range<usize>| {
            let (min, count) = runs[range.start];
            if range.len() == 1 {
                return Self::leaf(min, count);
            }
            Arc::new(Self {
                min,
                // A median split gives height 1 + ceil(log2(leaves)).
                height: 2 + (range.len() - 1).ilog2() as u8,
                kind: Kind::Packed(runs.clone(), range),
            })
        };
        (child(range.start..mid), child(mid..range.end))
    }

    fn leaf(time: f64, count: usize) -> Arc<Self> {
        Arc::new(Self {
            min: time,
            height: 1,
            kind: Kind::Leaf { count },
        })
    }

    // All times in left precede all times in right in total_cmp order.
    fn branch(left: Arc<Self>, right: Arc<Self>) -> Arc<Self> {
        Arc::new(Self {
            min: left.min,
            height: 1 + left.height.max(right.height),
            kind: Kind::Branch { left, right },
        })
    }

    fn refresh(&mut self) {
        let Kind::Branch { left, right } = &self.kind else {
            unreachable!()
        };
        self.min = left.min;
        self.height = 1 + left.height.max(right.height);
    }

    // Mirror the child order for right-heavy rotations.
    fn children_mut(&mut self, left_first: bool) -> (&mut Arc<Self>, &mut Arc<Self>) {
        if let Kind::Packed(runs, range) = &self.kind {
            let (left, right) = Self::split(runs, range.clone());
            self.kind = Kind::Branch { left, right };
        }
        let Kind::Branch { left, right } = &mut self.kind else {
            unreachable!("only inner heap nodes can rotate")
        };
        if left_first {
            (left, right)
        } else {
            (right, left)
        }
    }

    fn rotate(&mut self, left_heavy: bool) {
        // ((A, B), C) -> (A, (B, C)). Reuse the two branch allocations
        // and move the three subtree handles without cloning their contents.
        let (tall, short) = self.children_mut(left_heavy);
        let pivot = Arc::make_mut(tall);
        let (outer, inner) = pivot.children_mut(left_heavy);
        swap(outer, short);
        swap(outer, inner);
        pivot.refresh();
        swap(tall, short);
        self.refresh();
    }

    fn rebalance(&mut self) {
        let Kind::Branch { left, right } = &mut self.kind else {
            unreachable!()
        };
        if left.height.abs_diff(right.height) <= 1 {
            self.refresh();
            return;
        }
        let left_heavy = left.height > right.height;
        let pivot = Arc::make_mut(if left_heavy { left } else { right });
        let (outer, inner) = pivot.children_mut(left_heavy);
        if inner.height > outer.height {
            pivot.rotate(!left_heavy);
        }
        self.rotate(left_heavy);
    }

    fn insert(root: &mut Option<Arc<Self>>, time: f64) {
        match root {
            Some(node) => Self::insert_into(node, time),
            None => *root = Some(Self::leaf(time, 1)),
        }
    }

    fn insert_into(node: &mut Arc<Self>, time: f64) {
        if matches!(node.kind, Kind::Leaf { .. }) && node.min.to_bits() != time.to_bits() {
            let new = Self::leaf(time, 1);
            *node = if time.total_cmp(&node.min).is_lt() {
                Self::branch(new, node.clone())
            } else {
                Self::branch(node.clone(), new)
            };
            return;
        }
        let node = Arc::make_mut(node);
        if let Kind::Leaf { count } = &mut node.kind {
            *count += 1;
        } else {
            let (left, right) = node.children_mut(true);
            let child = if time.total_cmp(&right.min).is_lt() {
                left
            } else {
                right
            };
            Self::insert_into(child, time);
            node.rebalance();
        }
    }

    fn remove(root: &mut Option<Arc<Self>>, time: f64) {
        if Self::remove_from(root.as_mut().unwrap(), time) {
            *root = None;
        }
    }

    // Return true when the last endpoint in this subtree disappeared.
    fn remove_from(node: &mut Arc<Self>, time: f64) -> bool {
        if let Kind::Leaf { count: 1 } = node.kind {
            debug_assert_eq!(time.to_bits(), node.min.to_bits());
            return true;
        }
        let current = Arc::make_mut(node);
        if let Kind::Leaf { count } = &mut current.kind {
            debug_assert_eq!(time.to_bits(), current.min.to_bits());
            *count -= 1;
        } else {
            let (left, right) = current.children_mut(true);
            let (child, sibling) = if time.total_cmp(&right.min).is_lt() {
                (left, right)
            } else {
                (right, left)
            };
            if Self::remove_from(child, time) {
                *node = sibling.clone();
            } else {
                current.rebalance();
            }
        }
        false
    }

    fn first(&self, matches: &impl Fn(f64) -> bool) -> Option<f64> {
        if matches(self.min) {
            return Some(self.min);
        }
        let mut node = self;
        let mut next = None;
        while let Kind::Branch { left, right } = &node.kind {
            if matches(right.min) {
                next = Some(right.min);
                node = left;
            } else {
                node = right;
            }
        }
        if let Kind::Packed(runs, range) = &node.kind {
            let slice = &runs[range.clone()];
            if !matches(slice[slice.len() - 1].0) {
                return next;
            }
            let i = slice.partition_point(|&(time, _)| !matches(time));
            return Some(slice[i].0);
        }
        next
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{api::Coupling, Logic, GROUND};

    fn ramp(start: f64, duration: f64) -> SsL2e {
        let mut d = SsL2e::new(GROUND, GROUND, GROUND, 1e3, Coupling::Pin4);
        d.transition = duration;
        d.drive(start, Logic::High, 6, 6);
        d
    }

    fn check(node: &Node) -> usize {
        match &node.kind {
            Kind::Packed(runs, range) => {
                let slice = &runs[range.clone()];
                assert_eq!(node.min.to_bits(), slice[0].0.to_bits());
                assert!(slice.iter().all(|&(t, count)| !t.is_nan() && count > 0));
                assert!(slice.windows(2).all(|p| p[0].0.total_cmp(&p[1].0).is_lt()));
                assert_eq!(
                    node.height,
                    1 + slice.len().next_power_of_two().ilog2() as u8
                );
                slice.iter().map(|&(_, count)| count).sum()
            }
            Kind::Leaf { count } => {
                assert_eq!(node.height, 1);
                assert_ne!(*count, 0);
                *count
            }
            Kind::Branch { left, right } => {
                assert_eq!(node.min.to_bits(), left.min.to_bits());
                assert!(left.min.total_cmp(&right.min).is_lt());
                assert!(left.height.abs_diff(right.height) <= 1);
                assert_eq!(node.height, 1 + left.height.max(right.height));
                check(left) + check(right)
            }
        }
    }

    #[test]
    fn heap_stays_balanced_as_sorted_endpoints_are_armed_and_cancelled() {
        let mut root = None;
        for i in 0..10_000 {
            Node::insert(&mut root, f64::from(i));
        }
        assert_eq!(check(root.as_ref().unwrap()), 10_000);
        // Cancelling alternating entries forces rotations below the root.
        for i in (0..10_000).step_by(2) {
            Node::remove(&mut root, f64::from(i));
        }
        assert_eq!(check(root.as_ref().unwrap()), 5_000);
        for i in (1..10_000).step_by(2).rev() {
            Node::remove(&mut root, f64::from(i));
        }
        assert!(root.is_none());
    }

    #[test]
    fn bulk_tree_shares_untouched_branches_and_reuses_private_paths() {
        let mut values = vec![ramp(0., 0.); 128];
        values.extend((1..16).rev().map(|i| ramp(f64::from(i), 0.)));
        let mut drivers = Drivers::new(values.into());
        let saved = drivers.clone();
        let original = saved.root.as_ref().unwrap();
        assert_eq!(original.height, 5);
        assert_eq!(check(original), 286);
        assert!(Arc::ptr_eq(original, drivers.root.as_ref().unwrap()));

        *drivers.get_mut(0) = ramp(-1., 0.);
        let edited = drivers.root.as_ref().unwrap();
        assert!(!Arc::ptr_eq(original, edited));
        assert!(!Arc::ptr_eq(saved.storage(), drivers.storage()));
        let (Kind::Branch { right: a, .. }, Kind::Branch { right: b, .. }) =
            (&original.kind, &edited.kind)
        else {
            panic!("expected two branched trees");
        };
        assert!(Arc::ptr_eq(a, b));
        let private = Arc::as_ptr(edited);
        drivers.get_mut(1).transition = 1.;
        assert_eq!(Arc::as_ptr(drivers.root.as_ref().unwrap()), private);
        assert_eq!(check(drivers.root.as_ref().unwrap()), 284);
        assert_eq!(check(original), 286);
        assert!(!saved.is_corner(-1.));
        assert!(drivers.is_corner(-1.));
    }

    #[test]
    fn coincident_edits_keep_the_root_shared_until_a_sign_bit_changes() {
        let mut live = Drivers::new(vec![ramp(0., 0.); 3].into());
        live.get_mut(0);
        let saved = live.clone();
        *live.get_mut(1) = ramp(-0., 0.);
        let original = saved.root.as_ref().unwrap();
        assert!(Arc::ptr_eq(original, live.root.as_ref().unwrap()));
        live.get_mut(2);
        assert!(!Arc::ptr_eq(original, live.root.as_ref().unwrap()));
        assert_eq!(live.next_break(-1.).unwrap().to_bits(), (-0f64).to_bits());
        assert_eq!(saved.next_break(-1.).unwrap().to_bits(), 0f64.to_bits());
    }

    // The baseline owns plain drivers, independent of both the tree and the
    // pending-edit protocol. Preserve None separately from every f64 bit pattern.
    #[derive(Clone)]
    enum Schedule {
        Scan(Vec<SsL2e>),
        Indexed(Drivers),
    }

    type Trace = Vec<(Option<u64>, bool)>;

    impl Schedule {
        fn new(values: Vec<SsL2e>, baseline: bool) -> Self {
            if baseline {
                Self::Scan(values)
            } else {
                Self::Indexed(Drivers::new(values.into()))
            }
        }

        fn edit(&mut self, i: usize) -> &mut SsL2e {
            match self {
                Self::Scan(values) => &mut values[i],
                Self::Indexed(drivers) => drivers.get_mut(i),
            }
        }

        fn record(&self, trace: &mut Trace, times: impl IntoIterator<Item = f64>) {
            for t in times {
                let (next, corner) = match self {
                    Self::Scan(values) => (
                        values
                            .iter()
                            .flat_map(SsL2e::breakpoints)
                            .filter(|&v| v > t)
                            .min_by(f64::total_cmp),
                        values.iter().any(|d| d.breakpoints().contains(&t)),
                    ),
                    Self::Indexed(drivers) => (drivers.next_break(t), drivers.is_corner(t)),
                };
                trace.push((next.map(f64::to_bits), corner));
            }
        }
    }

    // Each worker runs a whole serial edit/query history in a fixed result slot.
    fn four_way(trace: fn(u32, bool) -> Trace) -> crate::Result<()> {
        let run = |workers, baseline| -> crate::Result<_> {
            let mut traces = vec![Trace::new(); 20];
            crate::linear::parallel(&mut traces, workers, 1, |i, bits| {
                *bits = trace(u32::try_from(i).unwrap(), baseline);
                Ok(())
            })?;
            Ok(traces)
        };
        let reference = run(1, true)?;
        for (name, actual) in [
            ("baseline 20T", run(20, true)?),
            ("candidate 1T", run(1, false)?),
            ("candidate 20T", run(20, false)?),
        ] {
            for (i, (expected, got)) in reference.iter().zip(actual).enumerate() {
                assert!(!expected.is_empty());
                assert_eq!(expected.len(), got.len(), "{name} case {i}");
                for (j, (a, b)) in expected.iter().zip(&got).enumerate() {
                    assert_eq!(a, b, "{name} case {i} query {j}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bulk_breakpoints_four_way_zero_ulp() -> crate::Result<()> {
        four_way(|case, baseline| {
            let values = match case {
                0 => vec![],
                1 => vec![ramp(f64::NAN, 0.)],
                2 => vec![ramp(-0., 0.)],
                3 => vec![ramp(0., 0.); 64],
                _ => {
                    let mut values = vec![
                        ramp(-0., 0.),
                        ramp(f64::NEG_INFINITY, 1.),
                        ramp(2., f64::INFINITY),
                        ramp(1., f64::NAN),
                    ];
                    values.extend(
                        (0..case * 3)
                            .rev()
                            .map(|i| ramp(f64::from(i * 17 % 31) / 2., f64::from(i % 4) / 2.)),
                    );
                    values
                }
            };
            let schedule = Schedule::new(values, baseline);
            let mut trace = Trace::new();
            for t in (0..=34).rev().map(|i| f64::from(i) / 2.) {
                schedule.record(&mut trace, [t.next_up(), t.next_down(), t]);
            }
            schedule.record(
                &mut trace,
                [f64::INFINITY, -0., f64::NEG_INFINITY, f64::NAN],
            );
            trace
        })
    }

    #[test]
    fn edits_and_snapshots_four_way_zero_ulp() -> crate::Result<()> {
        four_way(|case, baseline| {
            let values = (0..31).map(|i| ramp(f64::from(i), 0.5)).collect();
            let mut live = Schedule::new(values, baseline);
            let mut trace = Trace::new();
            for step in 0..64 {
                let i = usize::try_from((case + 13 * step) % 31).unwrap();
                let t = match step % 8 {
                    0 => -0.,
                    1 => f64::NAN,
                    2 => 0.,
                    _ => f64::from((step * 7 + case) % 23),
                };
                live.edit(i).drive(t, Logic::Low, 6, 6);
                let saved = live.clone();
                let queries = [t.next_down(), t, t.next_up(), -1., -0., 0., 12., 30.];
                live.edit(i).transition = [0., 0.5, f64::NAN, f64::INFINITY][i % 4];
                live.record(&mut trace, queries);
                live.edit((i + 1) % 31).drive(t, Logic::High, 6, 6);
                live.record(&mut trace, queries);
                saved.record(&mut trace, queries);
                if step % 5 == 0 {
                    live = saved;
                }
            }
            trace
        })
    }
}
