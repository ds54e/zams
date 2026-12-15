//! Geometry metadata belongs to the lexical model declaration, not the OSDI card.
use super::{error, Result, Scope};
use std::collections::BTreeMap;
use zams_osdi::binning::{select_bin, BinBounds, ModelBin};

pub(in crate::netlist) fn base_name(name: &str) -> Option<&str> {
    let (base, suffix) = name.rsplit_once('.')?;
    (!base.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()))
        .then_some(base)
}

#[derive(Clone)]
pub(super) struct Bin {
    name: String,
    bounds: BinBounds,
}

impl Bin {
    /// An exact dotted name without bin attributes remains an ordinary model.
    pub(super) fn take(
        name: &str,
        qualified: &str,
        params: &mut Vec<(String, String)>,
        scope: &Scope,
    ) -> Result<Option<Self>> {
        if base_name(name).is_none() {
            return Ok(None);
        }

        const KEYS: [&str; 4] = ["lmin", "lmax", "wmin", "wmax"];
        let mut bounds = [None; 4];
        for (key, expr) in params.iter() {
            if let Some(i) = KEYS.iter().position(|&k| k == key) {
                if bounds[i].replace(scope.num(expr)?).is_some() {
                    return Err(error(format!("duplicate {key} on model {name}")));
                }
            }
        }
        if bounds.iter().all(Option::is_none) {
            return Ok(None);
        }
        let [Some(lmin), Some(lmax), Some(wmin), Some(wmax)] = bounds else {
            return Err(error(format!(
                "model {name} requires LMIN, LMAX, WMIN and WMAX"
            )));
        };
        let bounds = BinBounds::new(lmin, lmax, wmin, wmax)
            .map_err(|e| error(format!("{e} on model {name}")))?;
        params.retain(|(key, _)| !KEYS.contains(&key.as_str()));
        Ok(Some(Self {
            name: qualified.into(),
            bounds,
        }))
    }
}

#[derive(Clone, Default)]
pub(super) struct BinFamily {
    bins: BTreeMap<String, (usize, Bin)>,
    pub(super) mos1_scale: Option<f64>,
}

impl BinFamily {
    pub(super) fn replace(&mut self, name: &str, bin: Option<Bin>, depth: usize) {
        if let Some(bin) = bin {
            self.bins.insert(name.to_owned(), (depth, bin));
        } else {
            self.bins.remove(name);
        }
    }

    pub(super) fn select(&self, base: &str, params: &[(String, String)]) -> Result<&str> {
        let dimension = |key: &str| -> Result<f64> {
            let (_, value) = params
                .iter()
                .rev()
                .find(|(k, _)| k == key)
                .ok_or_else(|| error(format!("missing {key} for bin family {base}")))?;
            // Keep the original arguments for stamping. Only the lookup
            // compares the scaled dimensions with the model's SI bounds.
            Ok(super::super::number(value)? * self.mos1_scale.unwrap_or(1.))
        };
        let (l, w) = (dimension("l")?, dimension("w")?);
        let bins = self.bins.values().map(|(depth, bin)| ModelBin {
            name: &bin.name,
            bounds: bin.bounds,
            depth: *depth,
        });
        select_bin(bins, l, w).map_err(|e| error(format!("{e} for {base} at L={l} W={w}")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shorter_slice_owns_outer_length_at_shared_width() -> Result<()> {
        let mut family = BinFamily::default();
        for (name, length, width) in [("m.1", 0.0..4., 0.0..2.), ("m.2", 0.0..3., 2.0..4.)] {
            family.replace(
                name,
                Some(Bin {
                    name: name.into(),
                    bounds: BinBounds::new(length.start, length.end, width.start, width.end)
                        .unwrap(),
                }),
                0,
            );
        }
        let select = |l: f64, w: f64| {
            family.select(
                "m",
                &[("l".into(), l.to_string()), ("w".into(), w.to_string())],
            )
        };
        assert_eq!(select(3., 2.)?, "m.2");
        assert_eq!(select(3_f64.next_up(), 2_f64.next_down())?, "m.2");
        assert_eq!(select(4., 1.)?, "m.1");
        assert!(select(3.1, 2.5).is_err());
        Ok(())
    }
}
