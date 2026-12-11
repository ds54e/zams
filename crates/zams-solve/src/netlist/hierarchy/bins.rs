//! Geometry metadata belongs to the lexical model declaration, not the OSDI card.
use super::{error, Result, Scope};
use std::{collections::BTreeMap, ops::Range};

pub(super) fn base_name(name: &str) -> Option<&str> {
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
        let dimension = |key: &str| {
            let (_, value) = params
                .iter()
                .rev()
                .find(|(k, _)| k == key)
                .ok_or_else(|| error(format!("missing {key} for bin family {base}")))?;
            super::super::number(value)
        };
        let (l, w) = (dimension("l")?, dimension("w")?);
        let (lmax, wmax) = self.bins.values().fold(
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
            |(l, w), (_, bin)| (l.max(bin.length.end), w.max(bin.width.end)),
        );
        let contains =
            |range: &Range<f64>, v, max| range.contains(&v) || (v == max && v == range.end);
        let matches = || {
            self.bins
                .values()
                .filter(|(_, bin)| contains(&bin.length, l, lmax) && contains(&bin.width, w, wmax))
        };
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
