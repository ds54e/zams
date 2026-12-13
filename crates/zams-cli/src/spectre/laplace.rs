//! Carry scalar operands through native Spectre parameter and hierarchy binding.
use super::front::{expression, Params};
use crate::{
    devices::{
        laplace::{Gain, Transfer},
        Extra,
    },
    expr::scalar,
    Result,
};
use std::fmt::Write;
use zams_solve::SpiceElement;

pub(super) struct Filter {
    voltage: bool,
    dc_gain: bool,
    numer: usize,
    denom: usize,
}

impl Filter {
    pub(super) fn read(voltage: bool, mut params: Params) -> Result<(Self, String)> {
        let mut vector = |key: &str| -> Result<Vec<String>> {
            let raw = params.raw(key)?;
            let list = raw
                .strip_prefix('[')
                .and_then(|s| s.strip_suffix(']'))
                .ok_or_else(|| format!("expected {key}=[coefficients]"))?;
            let mut values = Vec::new();
            for entry in crate::front::comma_list(list)? {
                // Spaces can separate coefficients or surround an operator.
                // A signed literal like -2 starts a new coefficient.
                let words = crate::front::tokens(entry)?;
                for parts in words.chunk_by(|&a, &b| {
                    a.ends_with(['+', '-', '*', '/'])
                        || b.starts_with(['*', '/'])
                        || matches!(b, "+" | "-")
                }) {
                    values.push(format!("{{{}}}", expression(&parts.join(" "))?));
                }
            }
            Ok(values)
        };
        let numer = vector("numer")?;
        let denom = vector("denom")?;
        let dc_gain = !params.contains("gainfactor");
        if !dc_gain && params.contains("gain") {
            return Err("gain and gainfactor are mutually exclusive".into());
        }
        let gain = params.optional(if dc_gain { "gain" } else { "gainfactor" }, "1")?;
        params.finish()?;
        Self::operands(voltage, dc_gain, &gain, &numer, &denom)
    }

    pub(super) fn operands<T: AsRef<str>>(
        voltage: bool,
        dc_gain: bool,
        gain: &str,
        numer: &[T],
        denom: &[T],
    ) -> Result<(Self, String)> {
        let mut args = format!(" gain={gain}");
        for (prefix, fields) in [('b', numer), ('a', denom)] {
            if !(1..=9).contains(&fields.len()) {
                return Err("LAPLACE requires one to nine coefficients per polynomial".into());
            }
            for (i, v) in fields.iter().enumerate() {
                write!(args, " {prefix}{i}={}", v.as_ref())?;
            }
        }
        Ok((
            Self {
                voltage,
                dc_gain,
                numer: numer.len(),
                denom: denom.len(),
            },
            args,
        ))
    }

    pub(super) fn bind(&self, name: String, e: &SpiceElement) -> Result<Extra> {
        let [p, n, cp, cn] = e.nodes.as_slice() else {
            return Err("expected four filter terminals".into());
        };
        let params = e.args[1..].as_chunks::<2>().0;
        let get = |key: &str| {
            let pair = params
                .iter()
                .find(|p| p[0] == key)
                .ok_or_else(|| format!("missing filter operand {key}"))?;
            scalar(&pair[1])
        };
        let vector = |prefix, len| {
            (0..len)
                .map(|i| get(&format!("{prefix}{i}")))
                .collect::<Result<Vec<_>>>()
        };
        let mut gain = get("gain")?;
        // The solver folds inherited copies into a local m or adds $mfactor
        // to the N-device carrying the filter operands.
        if !self.voltage {
            if let Some([_, m]) = params
                .iter()
                .find(|[key, _]| matches!(key.as_str(), "m" | "$mfactor"))
            {
                gain *= scalar(m)?;
            }
        }
        let transfer = Transfer::new(
            &vector('b', self.numer)?,
            &vector('a', self.denom)?,
            if self.dc_gain {
                Gain::Dc(gain)
            } else {
                Gain::Factor(gain)
            },
        )?;
        Ok(Extra::Laplace {
            name,
            p: p.clone(),
            n: n.clone(),
            voltage: self.voltage,
            input: [cp.clone(), cn.clone()],
            transfer,
        })
    }
}
