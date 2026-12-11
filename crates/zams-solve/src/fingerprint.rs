//! Length-delimited FNV-1a over little-endian input words.
use crate::{fnv1a, Node, FNV_OFFSET, GROUND};
pub(crate) struct Digest(pub(crate) u64);
impl Digest {
    pub(crate) fn new() -> Self {
        Self(FNV_OFFSET)
    }
    pub(crate) fn word(&mut self, v: u64) {
        self.0 = fnv1a(self.0, &v.to_le_bytes());
    }
    pub(crate) fn words(&mut self, v: &[u64]) {
        self.word(v.len() as u64);
        for &n in v {
            self.word(n);
        }
    }
    pub(crate) fn numbers(&mut self, v: &[f64]) {
        self.word(v.len() as u64);
        for &n in v {
            self.word(n.to_bits());
        }
    }
    pub(crate) fn nodes(&mut self, v: &[Node]) {
        self.word(v.len() as u64);
        for &n in v {
            self.word(if n == GROUND { u64::MAX } else { n.0 as u64 });
        }
    }
    pub(crate) fn bytes(&mut self, v: &[u8]) {
        self.word(v.len() as u64);
        self.0 = fnv1a(self.0, v);
    }
}
