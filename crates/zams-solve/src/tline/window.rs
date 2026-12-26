//! A snapshot owns a range in an append-only log. Only the leading writer
//! can extend it. A replay or a compaction detaches the live range once.
use std::{
    ops::Range,
    sync::{Arc, Mutex},
};

// One predecessor, an arrival at the committed time, the next arrival,
// and its right neighbour cover a full step on a uniform grid.
const HEAD: usize = 4;

#[derive(Clone, Debug)]
pub(super) struct Window<T> {
    pub(super) log: Arc<Mutex<Vec<T>>>,
    pub(super) range: Range<usize>,
    // Immutable for the lifetime of a snapshot, even if another branch
    // appends to log. No shared cursor to rewind after a rejected step.
    head: [T; HEAD],
}

impl<T: Copy + Default> Default for Window<T> {
    fn default() -> Self {
        Vec::new().into()
    }
}

impl<T: Copy + Default> From<Vec<T>> for Window<T> {
    fn from(live: Vec<T>) -> Self {
        let mut head = [T::default(); HEAD];
        cache_head(&mut head, &live);
        Self {
            head,
            range: 0..live.len(),
            log: Arc::new(Mutex::new(live)),
        }
    }
}

impl<T: Copy> Window<T> {
    pub(super) fn read<R>(&self, f: impl FnOnce(&[T]) -> R) -> R {
        if self.range.is_empty() {
            return f(&[]);
        }
        f(&self.log.lock().unwrap()[self.range.clone()])
    }

    pub(super) fn bracket(&self, before: impl Fn(&T) -> bool) -> (Option<T>, Option<T>) {
        let n = self.range.len().min(HEAD);
        let head = &self.head[..n];
        if let Some(i) = head.iter().position(|v| !before(v)) {
            return (head[..i].last().copied(), Some(head[i]));
        }
        if n == self.range.len() {
            return (head.last().copied(), None);
        }
        self.read(|s| {
            let i = n + s[n..].partition_point(before);
            (Some(s[i - 1]), s.get(i).copied())
        })
    }

    pub(super) fn prune(&mut self, expired: impl Fn(&T) -> bool) {
        if self.range.is_empty() || !expired(&self.head[0]) {
            return;
        }
        let log = self.log.lock().unwrap();
        let s = &log[self.range.clone()];
        let skip = 1 + prefix_len(&s[1..], expired);
        self.range.start += skip;
        cache_head(&mut self.head, &s[skip..]);
    }

    pub(super) fn push(&mut self, value: T) {
        self.append(value, |_| false, |_| ());
    }

    // Observe the previous secants and expire the prefix under the append
    // lock. A detached writer copies just its own snapshot, never a newer
    // branch's tail.
    pub(super) fn append<R>(
        &mut self,
        value: T,
        expired: impl Fn(&T) -> bool,
        previous: impl FnOnce(&[T]) -> R,
    ) -> R {
        let range = self.range.clone();
        let n = range.len();
        let push = |log: &mut Vec<T>, start: usize| {
            let out = previous(&log[start..]);
            if log.len() == log.capacity() {
                log.reserve_exact((log.len() / 4).max(4));
            }
            log.push(value);
            let s = &log[start..];
            // Retain the bracketing predecessor, including the case where
            // the next sample arrives exactly at the accepted endpoint.
            let skip = prefix_len(&s[1..], expired);
            self.range = start + skip..log.len();
            cache_head(&mut self.head, &s[skip..]);
            out
        };
        // At steady state each old record is copied at most four times per
        // flight. Reserve the entire next interval to avoid doubling on push.
        let compact = range.start > n / 4;
        if compact {
            if let Some(log) = Arc::get_mut(&mut self.log) {
                let log = log.get_mut().unwrap();
                log.copy_within(range, 0);
                log.truncate(n);
                if log.capacity() > 2 * (n + 4) {
                    log.shrink_to(n + n / 4 + 2);
                }
                return push(log, 0);
            }
        }
        let mut log = self.log.lock().unwrap();
        if !compact && range.end == log.len() {
            return push(&mut log, range.start);
        }
        let mut live = Vec::with_capacity(n + n / 4 + 2);
        live.extend_from_slice(&log[range]);
        drop(log);
        let out = push(&mut live, 0);
        self.log = Arc::new(Mutex::new(live));
        out
    }
}

fn cache_head<T: Copy>(head: &mut [T; HEAD], s: &[T]) {
    let n = s.len().min(HEAD);
    head[..n].copy_from_slice(&s[..n]);
}

// Most accepts expire zero or one sample. A large step may cross a dense
// burst of launches, so search the remaining sorted tail logarithmically.
fn prefix_len<T>(s: &[T], expired: impl Fn(&T) -> bool) -> usize {
    if !s.first().is_some_and(&expired) {
        0
    } else if !s.get(1).is_some_and(&expired) {
        1
    } else {
        2 + s[2..].partition_point(expired)
    }
}
