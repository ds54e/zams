use super::GROUND;
use zams_pattern::StampKey;

/// Coordinates of the DAE and independent noise outputs. The second index
/// in Fp/Qp addresses a global parameter, which devices can share.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum Entry {
    F(usize),
    Q(usize),
    J(usize, usize),
    C(usize, usize),
    Fp(usize, usize),
    Qp(usize, usize),
    /// Independent PSD between two rows, in A²/Hz (KCL) or V²/Hz (KVL).
    Noise(usize, usize),
}

#[derive(Clone, Copy)]
pub enum Law {
    Flow,
    Charge,
}

/// A signed two-row stamp with X state and P parameter columns. The
/// offset belongs to the worker that bound it. No device sees global slots.
#[derive(Clone, Copy)]
pub struct Branch<const X: usize, const P: usize>(usize);

/// A single residual, Jacobian or independent noise contribution.
#[derive(Clone, Copy)]
pub struct Slot(usize);

pub(super) type Input = Option<(Entry, StampKey)>;

pub struct Binder<'a> {
    pub(super) dim: usize,
    pub(super) params: usize,
    pub(super) path: usize,
    pub(super) start: usize,
    pub(super) inputs: &'a mut Vec<Input>,
}

impl Binder<'_> {
    pub fn noise(&mut self, [p, n]: [usize; 2]) -> Slot {
        assert!([p, n].iter().all(|&i| i < self.dim || i == GROUND));
        // Reversing a source has no effect on its squared transfer.
        self.scalar(Entry::Noise(p.min(n), p.max(n)))
    }

    pub(crate) fn scalar(&mut self, entry: Entry) -> Slot {
        let index = self.inputs.len();
        let key = StampKey {
            path: self.path,
            kind: 2,
            ordinal: index - self.start,
        };
        self.inputs.push(Some((entry, key)));
        Slot(index)
    }

    pub fn branch<const X: usize, const P: usize>(
        &mut self,
        law: Law,
        rows: [usize; 2],
        states: [usize; X],
        params: [usize; P],
    ) -> Branch<X, P> {
        for pin in rows.into_iter().chain(states) {
            assert!(pin == GROUND || pin < self.dim, "invalid terminal");
        }
        assert!(params.iter().all(|&p| p < self.params));
        let offset = self.inputs.len();
        // Allocate ordinals before projection. A tie can send both signs
        // to the very same destination. A grounded control has no column.
        for row in rows {
            let mut emit = |entry, active: bool| {
                let key = StampKey {
                    path: self.path,
                    kind: law as u8,
                    ordinal: self.inputs.len() - self.start,
                };
                self.inputs
                    .push((active && row != GROUND).then_some((entry, key)));
            };
            type Column = fn(usize, usize) -> Entry;
            let (f, j, dp): (Entry, Column, Column) = match law {
                Law::Flow => (Entry::F(row), Entry::J, Entry::Fp),
                Law::Charge => (Entry::Q(row), Entry::C, Entry::Qp),
            };
            emit(f, true);
            for col in states {
                emit(j(row, col), col != GROUND);
            }
            for p in params {
                emit(dp(row, p), true);
            }
        }
        Branch(offset)
    }
}

#[derive(Default, Clone, Copy)]
pub(super) struct History {
    pub accepted: f64,
    pub trial: f64,
    pub limited: bool,
}

pub struct Stamp<'a> {
    pub(super) values: &'a mut [f64],
    pub(super) history: Option<&'a mut History>,
}

impl Stamp<'_> {
    pub(crate) fn scalar(&mut self, slot: Slot, value: f64) {
        self.values[slot.0] = value;
    }

    pub fn noise(&mut self, slot: Slot, psd: f64) {
        assert!(psd >= 0.0 && psd.is_finite(), "invalid noise PSD");
        self.scalar(slot, psd);
    }

    /// One junction limiter per instance in F1. Audits, noise and AC have no
    /// access to either the previous bias or the candidate buffer.
    pub fn limit_voltage(&mut self, v: f64, step: f64) -> f64 {
        let Some(h) = &mut self.history else {
            return v;
        };
        h.trial = v.clamp(h.accepted - step, h.accepted + step);
        h.limited = h.trial != v;
        h.trial
    }

    #[inline]
    pub fn put<const X: usize, const P: usize>(
        &mut self,
        branch: Branch<X, P>,
        value: f64,
        dx: [f64; X],
        dp: [f64; P],
    ) {
        let n = 1 + X + P;
        let (pos, neg) = self.values[branch.0..branch.0 + 2 * n].split_at_mut(n);
        pos[0] = value;
        pos[1..1 + X].copy_from_slice(&dx);
        pos[1 + X..].copy_from_slice(&dp);
        for (dst, src) in neg.iter_mut().zip(pos) {
            *dst = -*src;
        }
    }
}
