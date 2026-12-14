//! Geometry metadata belongs to the lexical model declaration, not the OSDI card.
use super::{error, Result, Scope};
use std::{collections::BTreeMap, ops::Range};

pub(in crate::netlist) fn base_name(name: &str) -> Option<&str> {
    let (base, suffix) = name.rsplit_once('.')?;
    (!base.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()))
        .then_some(base)
}

#[derive(Clone)]
pub(super) struct Bin {
    name: String,
    length: Range<f64>,
    width: Range<f64>,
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
        if lmin >= lmax || wmin >= wmax {
            return Err(error(format!(
                "invalid bin bounds on model {name}: expected LMIN < LMAX and WMIN < WMAX"
            )));
        }
        params.retain(|(key, _)| !KEYS.contains(&key.as_str()));
        Ok(Some(Self {
            name: qualified.into(),
            length: lmin..lmax,
            width: wmin..wmax,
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
        // Match the CLI's scaled edge tolerance and resolve width first.
        // A bin ending at an internal width boundary must not extend the
        // outer length of the slice that starts there.
        let at = |x: f64, edge: f64| (x - edge).abs() <= 4. * f64::EPSILON * edge.abs();
        let covers = |range: &Range<f64>, v| {
            (v >= range.start || at(v, range.start)) && (v <= range.end || at(v, range.end))
        };
        let contains = |range: &Range<f64>, v, max| {
            covers(range, v) && (!at(v, range.end) || range.end == max)
        };
        let wmax = self
            .bins
            .values()
            .filter(|(_, b)| covers(&b.length, l))
            .map(|(_, b)| b.width.end)
            .fold(f64::NEG_INFINITY, f64::max);
        let slice = || {
            self.bins
                .values()
                .filter(|(_, b)| contains(&b.width, w, wmax))
        };
        let lmax = slice()
            .map(|(_, b)| b.length.end)
            .fold(f64::NEG_INFINITY, f64::max);
        let matches = || slice().filter(|(_, b)| contains(&b.length, l, lmax));
        let depth = matches().map(|(depth, _)| depth).max();
        let mut visible = matches().filter(|(d, _)| Some(d) == depth);
        let Some((_, bin)) = visible.next() else {
            return Err(error(format!("bin gap for {base} at L={l} W={w}")));
        };
        if let Some((_, other)) = visible.next() {
            return Err(error(format!(
                "bin overlap for {base} at L={l} W={w}: {} and {}",
                bin.name, other.name
            )));
        }
        Ok(&bin.name)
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
                    length,
                    width,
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
