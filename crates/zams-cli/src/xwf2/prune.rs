//! Chronological traversal of the on-disk (possibly unbalanced) segment tree.
use super::{invalid, Reader, Result};
use std::io::{Read, Seek};
use std::ops::Range;

#[derive(Clone, Copy)]
pub struct TreeSpan {
    node: u64,
    left_leaf: u64,
}

impl<R: Read + Seek> Reader<R> {
    /// Conservative extrema over a candidate subtree. For piecewise-linear
    /// segments ending in it, include the preceding leaf's outgoing endpoint.
    /// Bounds may extend outside the requested run at its first and last leaf.
    pub fn span_bounds(
        &mut self,
        column: usize,
        span: TreeSpan,
        incoming: bool,
    ) -> Result<Option<(f64, f64)>> {
        if column >= self.labels.len()
            || span.left_leaf < self.groups
            || span.left_leaf >= self.groups * 2
            || span.node == 0
            || span.node > span.left_leaf
        {
            return Err(invalid());
        }
        let mut b = self.entry(column, span.node)?.bounds;
        if incoming && span.left_leaf > self.groups {
            b = b.merge(self.entry(column, span.left_leaf - 1)?.bounds);
        }
        Ok((b.0 <= b.1).then_some((b.0, b.1)))
    }

    /// Advance past rejected subtrees, returning at most one storage block.
    /// The caller can update its predicate between blocks (e.g. a running peak).
    pub fn next_matching_block(
        &mut self,
        rows: &mut Range<u64>,
        mut possible: impl FnMut(&mut Self, TreeSpan) -> Result<bool>,
    ) -> Result<Option<Range<u64>>> {
        self.validate(0, rows)?;
        while !rows.is_empty() {
            let group = rows.start / self.group_size;
            let leaf = self.groups + group;
            let available = rows.end.div_ceil(self.group_size) - group;
            let mut span = 1 << leaf.trailing_zeros().min(available.ilog2());
            loop {
                if !possible(
                    self,
                    TreeSpan {
                        node: leaf / span,
                        left_leaf: leaf,
                    },
                )? {
                    rows.start = ((group + span).saturating_mul(self.group_size)).min(rows.end);
                    break;
                }
                if span == 1 {
                    let block = rows.start..self.block_end(rows.start).min(rows.end);
                    rows.start = block.end;
                    return Ok(Some(block));
                }
                span /= 2;
            }
        }
        Ok(None)
    }
}
