//! Little-endian value encoding for analog continuation images.
use crate::{error, Result};
use std::sync::Arc;

pub(crate) struct Encoder(pub Vec<u8>);
impl Encoder {
    pub(crate) fn time(&mut self, t: crate::api::PhysTime) {
        self.0.extend(t.0.to_le_bytes());
    }
    pub(crate) fn blob(&mut self, b: &[u8]) {
        self.word(b.len() as u64);
        self.0.extend_from_slice(b);
    }
    pub(crate) fn word(&mut self, v: u64) {
        self.0.extend(v.to_le_bytes());
    }
    pub(crate) fn float(&mut self, v: f64) {
        self.word(v.to_bits());
    }
    pub(crate) fn flag(&mut self, v: bool) {
        self.0.push(v.into());
    }
    pub(crate) fn floats(&mut self, values: &[f64]) {
        self.word(values.len() as u64);
        // Fixed-size arrays give extend the whole byte count up front.
        self.0.extend(values.iter().flat_map(|v| v.to_le_bytes()));
    }
}
pub(crate) struct Decoder<'a>(pub &'a [u8]);
pub(crate) fn invalid() -> crate::api::AmsError {
    error("invalid analog disk checkpoint")
}
impl<'a> Decoder<'a> {
    pub(crate) fn time(&mut self) -> Result<crate::api::PhysTime> {
        let bytes = self.0.split_off(..16).ok_or_else(invalid)?;
        Ok(crate::api::PhysTime(u128::from_le_bytes(
            bytes.try_into().unwrap(),
        )))
    }
    pub(crate) fn blob(&mut self) -> Result<&'a [u8]> {
        let len = self.size()?;
        self.0.split_off(..len).ok_or_else(invalid)
    }
    pub(crate) fn count(&mut self, min_bytes: usize) -> Result<usize> {
        let len = self.size()?;
        (len <= self.0.len() / min_bytes)
            .then_some(len)
            .ok_or_else(invalid)
    }
    pub(crate) fn id(&mut self) -> Result<u32> {
        self.word()?.try_into().map_err(|_| invalid())
    }
    pub(crate) fn word(&mut self) -> Result<u64> {
        let x = self.0.split_off(..8).ok_or_else(invalid)?;
        Ok(u64::from_le_bytes(x.try_into().unwrap()))
    }
    /// Validate the complete span before allocating or decoding any elements.
    pub(crate) fn words(&mut self, count: usize) -> Result<&'a [[u8; 8]]> {
        let len = count.checked_mul(8).ok_or_else(invalid)?;
        let bytes = self.0.split_off(..len).ok_or_else(invalid)?;
        Ok(bytes.as_chunks().0)
    }
    pub(crate) fn size(&mut self) -> Result<usize> {
        self.word()?.try_into().map_err(|_| invalid())
    }
    pub(crate) fn flag(&mut self) -> Result<bool> {
        match self.0.split_off_first() {
            Some(0) => Ok(false),
            Some(1) => Ok(true),
            _ => Err(invalid()),
        }
    }
    pub(crate) fn float(&mut self) -> Result<f64> {
        Ok(f64::from_bits(self.word()?))
    }
    pub(crate) fn finite(&mut self) -> Result<f64> {
        let value = self.float()?;
        value.is_finite().then_some(value).ok_or_else(invalid)
    }
    pub(crate) fn nonnegative(&mut self) -> Result<f64> {
        let value = self.finite()?;
        (value >= 0.).then_some(value).ok_or_else(invalid)
    }
    pub(crate) fn positive(&mut self) -> Result<f64> {
        let value = self.finite()?;
        (value > 0.).then_some(value).ok_or_else(invalid)
    }
    /// A signed minimum may still have its unobserved +infinity sentinel.
    pub(crate) fn finite_or_pos_inf(&mut self) -> Result<f64> {
        let value = self.float()?;
        (value > f64::NEG_INFINITY)
            .then_some(value)
            .ok_or_else(invalid)
    }
    /// Positive duration or the unbounded +infinity sentinel.
    pub(crate) fn positive_or_inf(&mut self) -> Result<f64> {
        let value = self.float()?;
        (value > 0.).then_some(value).ok_or_else(invalid)
    }
    pub(crate) fn fraction(&mut self) -> Result<f64> {
        let value = self.float()?;
        (0.0..=1.0)
            .contains(&value)
            .then_some(value)
            .ok_or_else(invalid)
    }
    /// Preserve all finite bits, including signed zeros and subnormals.
    pub(crate) fn finite_floats(&mut self, expected: usize) -> Result<Arc<[f64]>> {
        let values = self.floats(expected)?;
        // A reduction over contiguous values can check several lanes at once.
        let finite = values.iter().fold(true, |ok, v| ok & v.is_finite());
        finite.then_some(values).ok_or_else(invalid)
    }
    pub(crate) fn floats(&mut self, expected: usize) -> Result<Arc<[f64]>> {
        if self.size()? != expected {
            return Err(invalid());
        }
        // An infallible, exact-length iterator collects directly into the Arc.
        Ok(self
            .words(expected)?
            .iter()
            .copied()
            .map(f64::from_le_bytes)
            .collect())
    }
}
