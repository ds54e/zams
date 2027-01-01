//! Symbolic contributor binding, independent of the sparse factorization.

/// Lexical rank of a qualified instance, then the synthetic stamp family
/// and the emission index *before* projecting local pins onto global rows.
/// Multiple local pins of one device may coincide, even in the same slot.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct StampKey {
    pub path: usize,
    pub kind: u8,
    pub ordinal: usize,
}

/// One gather per distinct destination. The input index addresses a value
/// only. It never participates in the ordering or resolves duplicate keys.
#[derive(Clone, Debug)]
pub struct SlotMap<D> {
    slots: Vec<(D, usize)>,
    inputs: Vec<usize>,
}

impl<D: Copy + Ord> SlotMap<D> {
    /// Bind the structure once. A destination can be a matrix coordinate,
    /// a packed matrix slot, or a right-hand-side row. Omit grounded pins.
    pub fn bind(
        mut inputs: Vec<usize>,
        key: impl Fn(usize) -> (D, StampKey),
    ) -> Result<Self, &'static str> {
        inputs.sort_unstable_by_key(|&i| key(i));
        let mut slots = Vec::new();
        let mut last = None;
        for (start, &i) in inputs.iter().enumerate() {
            let item = key(i);
            if last == Some(item) {
                return Err("duplicate contributor key at assembly destination");
            }
            if last.is_none_or(|(d, _)| d != item.0) {
                slots.push((item.0, start));
            }
            last = Some(item);
        }
        Ok(Self { slots, inputs })
    }

    /// The nonempty contributor runs, in increasing destination order.
    pub fn groups(&self) -> impl ExactSizeIterator<Item = (D, &[usize])> {
        self.slots.iter().enumerate().map(|(i, &(dst, start))| {
            let end = self.slots.get(i + 1).map_or(self.inputs.len(), |s| s.1);
            (dst, &self.inputs[start..end])
        })
    }

    /// Numeric pass. Each worker may own whole destinations. Keep every
    /// addition separate from the computation of the contributor value.
    pub fn reduce<'a>(
        &'a self,
        value: impl Fn(usize) -> f64 + 'a,
    ) -> impl ExactSizeIterator<Item = (D, f64)> + 'a {
        self.groups()
            .map(move |(dst, inputs)| (dst, inputs.iter().fold(0.0, |sum, &i| sum + value(i))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aliased_pins_and_synthetic_stamps_have_distinct_keys() {
        let terms = [
            ((2, 1), 3, 0, 0, 1.0),
            ((2, 1), 1, 1, 0, -1e20),
            ((2, 1), 1, 0, 2, 2.0),
            ((0, 0), 0, 0, 0, -0.0),
            ((2, 1), 1, 0, 1, 1e20),
        ];
        let key = |i: usize| {
            let (dst, path, kind, ordinal, _) = terms[i];
            (
                dst,
                StampKey {
                    path,
                    kind,
                    ordinal,
                },
            )
        };
        for indices in [vec![0, 1, 2, 3, 4], vec![4, 3, 1, 0, 2]] {
            let map = SlotMap::bind(indices, key).unwrap();
            let sums: Vec<_> = map
                .reduce(|i| terms[i].4)
                .map(|(dst, sum)| (dst, sum.to_bits()))
                .collect();
            assert_eq!(sums, [((0, 0), 0), ((2, 1), 1f64.to_bits())]);
            assert_eq!(map.groups().last().unwrap().1, [4, 2, 1, 0]);
        }
        assert!(SlotMap::bind(vec![1, 1], key).is_err());
        assert_eq!(SlotMap::bind(vec![], key).unwrap().groups().len(), 0);
    }
}
