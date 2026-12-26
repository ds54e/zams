#[cfg(feature = "embedded")]
use crate::probe_core::edge;
#[cfg(not(feature = "embedded"))]
#[path = "../probe_core/edge.rs"]
mod edge;
use super::{invalid, Bounds, Reader, Result};
use std::io::{Read, Seek};
use std::ops::Range;

impl Bounds {
    fn can_cross(self, level: f64) -> bool {
        self.0 < self.1 && self.0 <= level && level <= self.1
    }
}

impl<R: Read + Seek> Reader<R> {
    /// Visit threshold arrivals in time order. Only pairs of adjacent, finite
    /// samples inside the window count. The callback receives the right-hand
    /// row, linearly interpolated time, and true for a rising edge.
    pub fn crossings(
        &mut self,
        column: usize,
        range: Range<u64>,
        level: f64,
        mut emit: impl FnMut(u64, f64, bool) -> Result<()>,
    ) -> Result<()> {
        self.validate(column, &range)?;
        if !level.is_finite() {
            return Err(invalid());
        }
        let time = self.time_column()?;
        let size = self.group_size;
        let mut group = range.start / size;
        let last = range.end.div_ceil(size);
        let mut previous = Bounds::EMPTY;
        while group < last && !range.is_empty() {
            // Leaves start at 'groups', including in a non-power-of-two tree.
            // Select the largest aligned subtree wholly inside the group range.
            let leaf = self.groups + group;
            let mut span = 1 << leaf.trailing_zeros().min((last - group).ilog2());
            let mut bounds = self.entry(column, leaf / span)?.bounds;
            while span > 1 && bounds.can_cross(level) {
                span /= 2;
                bounds = self.entry(column, leaf / span)?.bounds;
            }
            let start = (group * size).max(range.start);
            group += span;
            let end = group.saturating_mul(size).min(range.end);
            let boundary = start > range.start && previous.merge(bounds).can_cross(level);
            // A pruned subtree can still have a crossing at its incoming edge.
            let scan_end = if bounds.can_cross(level) {
                end
            } else {
                start + 1
            };
            let scan = start - u64::from(boundary)..scan_end;
            if scan.end - scan.start >= 2 {
                let values = self.samples(column, scan.clone())?;
                let mut times = None;
                for (i, pair) in values.windows(2).enumerate() {
                    let (a, b) = (pair[0], pair[1]);
                    if !a.is_finite() || !b.is_finite() {
                        continue;
                    }
                    let Some(direction) = edge::arrival(a, b, level) else {
                        continue;
                    };
                    if times.is_none() {
                        times = Some(self.samples(time, scan.clone())?);
                    }
                    let t = times.as_ref().unwrap();
                    let f = edge::fraction(a, b, level);
                    let at = if b == level {
                        t[i + 1]
                    } else if (t[i + 1] - t[i]).is_finite() {
                        (t[i + 1] - t[i]).mul_add(f, t[i])
                    } else {
                        (1. - f) * t[i] + f * t[i + 1]
                    };
                    emit(
                        scan.start + i as u64 + 1,
                        at,
                        direction == edge::Direction::Rise,
                    )?;
                }
            }
            previous = bounds;
        }
        Ok(())
    }
}
