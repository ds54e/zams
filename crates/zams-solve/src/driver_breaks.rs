//! Driver ramp endpoints form a min tournament heap. Leaves are ordered by
//! time, so a strict successor query follows one root-to-leaf path even when
//! the caller moves backwards. AVL balancing bounds that path by O(log B)
//! for B distinct endpoints. Snapshots share untouched subtrees.
use crate::SsL2e;
use std::{cmp::Ordering, ops::Deref, sync::Arc};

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
        let mut result = Self {
            values,
            root: None,
            editing: None,
        };
        for i in 0..result.len() {
            result.insert_driver(i);
        }
        result
    }

    pub(crate) fn storage(&self) -> &Arc<[SsL2e]> {
        &self.values
    }

    fn insert_driver(&mut self, i: usize) {
        for time in self.values[i].breakpoints() {
            if !time.is_nan() {
                Node::insert(&mut self.root, time);
            }
        }
    }

    pub(crate) fn get_mut(&mut self, i: usize) -> &mut SsL2e {
        let endpoints = self.values[i].breakpoints();
        if self.editing != Some(i) {
            if let Some(previous) = self.editing {
                self.insert_driver(previous);
            }
            for time in endpoints {
                if !time.is_nan() {
                    self.root = Node::remove(self.root.take().unwrap(), time);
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
}

impl Node {
    fn leaf(time: f64) -> Arc<Self> {
        Arc::new(Self {
            min: time,
            height: 1,
            kind: Kind::Leaf { count: 1 },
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

    fn children(&self) -> (&Arc<Self>, &Arc<Self>) {
        match &self.kind {
            Kind::Branch { left, right } => (left, right),
            Kind::Leaf { .. } => unreachable!("only inner heap nodes can rotate"),
        }
    }

    fn balanced(left: Arc<Self>, right: Arc<Self>) -> Arc<Self> {
        if left.height > right.height + 1 {
            let (a, b) = left.children();
            if a.height >= b.height {
                return Self::branch(a.clone(), Self::branch(b.clone(), right));
            }
            let (b1, b2) = b.children();
            return Self::branch(
                Self::branch(a.clone(), b1.clone()),
                Self::branch(b2.clone(), right),
            );
        }
        if right.height > left.height + 1 {
            let (b, c) = right.children();
            if c.height >= b.height {
                return Self::branch(Self::branch(left, b.clone()), c.clone());
            }
            let (b1, b2) = b.children();
            return Self::branch(
                Self::branch(left, b1.clone()),
                Self::branch(b2.clone(), c.clone()),
            );
        }
        Self::branch(left, right)
    }

    fn insert(root: &mut Option<Arc<Self>>, time: f64) {
        *root = Some(match root.take() {
            None => Self::leaf(time),
            Some(node) => Self::insert_into(node, time),
        });
    }

    fn insert_into(mut node: Arc<Self>, time: f64) -> Arc<Self> {
        match &node.kind {
            Kind::Leaf { .. } => match time.total_cmp(&node.min) {
                Ordering::Less => Self::branch(Self::leaf(time), node),
                Ordering::Greater => Self::branch(node, Self::leaf(time)),
                Ordering::Equal => {
                    if let Kind::Leaf { count } = &mut Arc::make_mut(&mut node).kind {
                        *count += 1;
                    }
                    node
                }
            },
            Kind::Branch { left, right } if time.total_cmp(&right.min).is_lt() => {
                Self::balanced(Self::insert_into(left.clone(), time), right.clone())
            }
            Kind::Branch { left, right } => {
                Self::balanced(left.clone(), Self::insert_into(right.clone(), time))
            }
        }
    }

    fn remove(mut node: Arc<Self>, time: f64) -> Option<Arc<Self>> {
        match &node.kind {
            Kind::Leaf { count: 1 } => {
                debug_assert_eq!(time.to_bits(), node.min.to_bits());
                None
            }
            Kind::Leaf { .. } => {
                if let Kind::Leaf { count } = &mut Arc::make_mut(&mut node).kind {
                    *count -= 1;
                }
                Some(node)
            }
            Kind::Branch { left, right } if time.total_cmp(&right.min).is_lt() => {
                Some(match Self::remove(left.clone(), time) {
                    Some(left) => Self::balanced(left, right.clone()),
                    None => right.clone(),
                })
            }
            Kind::Branch { left, right } => Some(match Self::remove(right.clone(), time) {
                Some(right) => Self::balanced(left.clone(), right),
                None => left.clone(),
            }),
        }
    }

    fn first(&self, matches: &impl Fn(f64) -> bool) -> Option<f64> {
        if matches(self.min) {
            return Some(self.min);
        }
        let Kind::Branch { left, right } = &self.kind else {
            return None;
        };
        if matches(right.min) {
            left.first(matches).or(Some(right.min))
        } else {
            right.first(matches)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn heap_stays_balanced_as_sorted_endpoints_are_armed_and_cancelled() {
        fn check(node: &Node) -> usize {
            match &node.kind {
                Kind::Leaf { count } => {
                    assert_eq!(node.height, 1);
                    *count
                }
                Kind::Branch { left, right } => {
                    assert_eq!(node.min.to_bits(), left.min.to_bits());
                    assert!(left.min < right.min);
                    assert!(left.height.abs_diff(right.height) <= 1);
                    assert_eq!(node.height, 1 + left.height.max(right.height));
                    check(left) + check(right)
                }
            }
        }
        let mut root = None;
        for i in 0..10_000 {
            Node::insert(&mut root, f64::from(i));
        }
        assert_eq!(check(root.as_ref().unwrap()), 10_000);
        // Cancelling alternating entries forces rotations below the root.
        for i in (0..10_000).step_by(2) {
            root = Node::remove(root.unwrap(), f64::from(i));
        }
        assert_eq!(check(root.as_ref().unwrap()), 5_000);
        for i in (1..10_000).step_by(2).rev() {
            root = Node::remove(root.unwrap(), f64::from(i));
        }
        assert!(root.is_none());
    }
}
