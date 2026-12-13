use super::{Anchor, Gauge, Term, TralImage};
use crate::{
    disk_io::{invalid, Decoder, Encoder},
    Result,
};
use std::sync::Arc;

// In-process checkpoints keep the same lossless values as disk restart.
// Most bytes of slot indices and of zero Jacobian entries are zero. Store
// one occupancy mask per eight bytes, then just the occupied bytes.
impl TralImage {
    pub(crate) fn pack(&self) -> Arc<[u8]> {
        let mut raw = Encoder(Vec::new());
        self.encode(&mut raw);
        let mut packed = Vec::new();
        for block in raw.0.chunks(8) {
            let mask = packed.len();
            packed.push(0);
            for (bit, &byte) in block.iter().enumerate() {
                if byte != 0 {
                    packed[mask] |= 1 << bit;
                    packed.push(byte);
                }
            }
        }
        packed.into()
    }

    pub(crate) fn unpack(circuit: &crate::Circuit, mut packed: &[u8]) -> Result<Self> {
        let mut raw = Vec::new();
        while let Some(mask) = packed.split_off_first() {
            for bit in 0..8 {
                raw.push(if mask & (1 << bit) == 0 {
                    0
                } else {
                    *packed.split_off_first().ok_or_else(invalid)?
                });
            }
        }
        // The model layout and term counts delimit the final partial block.
        let mut r = Decoder(&raw);
        let image = circuit.decode_tral(&mut r)?;
        if r.0.len() >= 8 || r.0.iter().any(|&v| v != 0) {
            return Err(invalid());
        }
        Ok(image)
    }

    pub(crate) fn encode(&self, w: &mut Encoder) {
        w.word(self.step);
        w.word(self.anchors.len() as u64);
        for a in self.anchors.iter() {
            w.flag(a.is_some());
            let Some(a) = a else { continue };
            w.word(a.step);
            w.float(a.gmin);
            w.flag(a.bound.is_some());
            if let Some(bound) = a.bound {
                w.float(bound);
            }
            // Layout, device gauge and Jacobian slots are independently rebuilt
            // from the fingerprinted model on the receiving simulator.
            w.flag(a.gauge.is_some());
            for (row, intercept) in a.rows.iter().zip(&a.intercept) {
                for &v in row.iter().chain(intercept) {
                    w.float(v);
                }
            }
            w.word(a.terms.len() as u64);
            for t in &a.terms {
                w.word(t.row as u64);
                w.word(t.col as u64);
                w.float(t.jr);
                w.float(t.jq);
                w.word(t.static_slot as u64);
                w.flag(t.charge_slot.is_some());
                if let Some(s) = t.charge_slot {
                    w.word(s as u64);
                }
            }
        }
    }
}

impl Anchor {
    pub(crate) fn decode(
        r: &mut Decoder<'_>,
        step: u64,
        n: usize,
        gauge: &Option<Arc<Gauge>>,
        static_slots: &[(usize, usize)],
        charge_slots: &[(usize, usize)],
    ) -> Result<Self> {
        let age = r.word()?;
        if age > step {
            return Err(invalid());
        }
        let gmin = r.float()?;
        let bound = r.flag()?.then(|| r.float()).transpose()?;
        let gauge = if r.flag()? {
            Some(gauge.clone().ok_or_else(invalid)?)
        } else {
            None
        };
        let mut rows = Vec::with_capacity(n);
        let mut intercept = Vec::with_capacity(n);
        for _ in 0..n {
            rows.push([r.float()?, r.float()?, r.float()?]);
            intercept.push([r.float()?, r.float()?]);
        }
        let count = r.size()?;
        if count > static_slots.len() {
            return Err(invalid());
        }
        let mut terms = Vec::with_capacity(count);
        for _ in 0..count {
            let row = r.size()?;
            let col = r.size()?;
            let jr = r.float()?;
            let jq = r.float()?;
            let static_slot = r.size()?;
            let charge_slot = r.flag()?.then(|| r.size()).transpose()?;
            if row >= n
                || col >= n
                || !static_slots.iter().any(|&(_, s)| s == static_slot)
                || charge_slot.is_some_and(|slot| !charge_slots.iter().any(|&(_, s)| s == slot))
            {
                return Err(invalid());
            }
            terms.push(Term {
                row,
                col,
                jr,
                jq,
                static_slot,
                charge_slot,
            });
        }
        Ok(Self {
            step: age,
            gmin,
            bound,
            gauge,
            rows,
            intercept,
            terms,
        })
    }
}
