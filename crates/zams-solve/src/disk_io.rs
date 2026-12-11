//! Little-endian value encoding for analog continuation images.
use crate::{error, Result};
use std::sync::Arc;

pub(crate) struct Encoder(pub Vec<u8>);
impl Encoder {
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
        for &v in values {
            self.float(v);
        }
    }
}
pub(crate) struct Decoder<'a>(pub &'a [u8]);
pub(crate) fn invalid() -> crate::api::AmsError {
    error("invalid analog disk checkpoint")
}
impl Decoder<'_> {
    pub(crate) fn word(&mut self) -> Result<u64> {
        let x = self.0.split_off(..8).ok_or_else(invalid)?;
        Ok(u64::from_le_bytes(x.try_into().unwrap()))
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
    pub(crate) fn floats(&mut self, expected: usize) -> Result<Arc<[f64]>> {
        if self.size()? != expected || expected > self.0.len() / 8 {
            return Err(invalid());
        }
        (0..expected).map(|_| self.float()).collect()
    }
}
