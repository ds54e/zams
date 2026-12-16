use std::{cell::RefCell, collections::BTreeMap};

// An expression owns its SplitMix64 counter. Length-prefixed fields keep deck,
// instance, card and parameter identities independent of traversal order.
#[derive(Clone, Copy, Default)]
pub(crate) struct DrawKey<'a>(pub(crate) u64, Option<&'a DrawLedger>);

impl<'a> DrawKey<'a> {
    pub(super) fn field(self, field: &[u8]) -> Self {
        Self(
            (field.len() as u64)
                .to_le_bytes()
                .iter()
                .chain(field)
                .fold(self.0, |h, &b| {
                    (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
                }),
            self.1,
        )
    }

    pub(crate) fn new(seed: u64, run: u64) -> Self {
        Self(0xcbf29ce484222325, None)
            .field(&seed.to_le_bytes())
            .field(&run.to_le_bytes())
    }

    pub(crate) fn uniform(mut self) -> f64 {
        crate::analysis::uniform(&mut self.0)
    }

    pub(crate) fn normal(self, retry: u64) -> f64 {
        crate::analysis::standard_normal(&mut self.field(&retry.to_le_bytes()).0)
    }

    pub(crate) fn named(self, name: &str) -> Self {
        let key = self.field(name.as_bytes());
        if let Some(ledger) = self.1 {
            ledger.child(self.0, key.0, name);
        }
        key
    }

    pub(super) fn indexed(self, index: u64) -> Self {
        let key = self.field(&index.to_le_bytes());
        if let Some(ledger) = self.1 {
            ledger.child(self.0, key.0, &format!("[{index}]"));
        }
        key
    }

    // Direct operands own sites even when several entries spell the same
    // expression. Named parameters keep their ordinary scope keys.
    pub(super) fn grid_operand(self, axis: &str, position: usize) -> Self {
        self.named("sweep")
            .named(&axis.to_ascii_lowercase())
            .indexed(position as u64)
    }

    pub(crate) fn frozen(self, ledger: &'a DrawLedger) -> Self {
        Self(self.0, Some(ledger))
    }

    pub(crate) fn gaussian(self, counter: u64) -> f64 {
        if self.1.is_some() {
            return self.indexed(counter).frozen_value().unwrap();
        }
        crate::analysis::normal_at(self.0, counter)
    }

    pub(crate) fn frozen_value(self) -> Option<f64> {
        let ledger = self.1?;
        ledger
            .sites
            .borrow_mut()
            .labels
            .entry(self.0)
            .or_insert_with(|| ledger.names.borrow()[&self.0].clone());
        Some(
            ledger
                .shift
                .filter(|(key, _)| *key == self.0)
                .map_or(0., |(_, z)| z),
        )
    }

    pub(crate) fn correlate(self, other: Self, cc: f64) {
        if let Some(ledger) = self.1 {
            ledger
                .sites
                .borrow_mut()
                .edges
                .insert((self.0, other.0), cc);
        }
    }
}

/// Owned by one elaboration. All references to a sampled parameter see the
/// same standardized coordinate, including re-evaluation during elaboration.
#[derive(Default)]
pub(crate) struct DrawLedger {
    shift: Option<(u64, f64)>,
    names: RefCell<BTreeMap<u64, String>>,
    sites: RefCell<DrawSites>,
}

impl DrawLedger {
    pub(crate) fn shifted(key: u64, value: f64) -> Self {
        Self {
            shift: Some((key, value)),
            ..Self::default()
        }
    }
    pub(crate) fn sites(self) -> DrawSites {
        self.sites.into_inner()
    }
    pub(crate) fn is_empty(&self) -> bool {
        self.sites.borrow().labels.is_empty()
    }

    fn child(&self, parent: u64, key: u64, field: &str) {
        let mut names = self.names.borrow_mut();
        if !names.contains_key(&key) {
            let parent = names.get(&parent).map_or("", String::as_str);
            let label = if parent.is_empty() {
                field.to_owned()
            } else if field.is_empty() {
                parent.to_owned()
            } else {
                format!("{parent}.{field}")
            };
            names.insert(key, label);
        }
    }
}

#[derive(Default, PartialEq)]
pub(crate) struct DrawSites {
    pub(crate) labels: BTreeMap<u64, String>,
    edges: BTreeMap<(u64, u64), f64>,
}

impl DrawSites {
    pub(crate) fn correlation(&self, keys: &[u64]) -> Option<Vec<Vec<f64>>> {
        (!self.edges.is_empty()).then(|| {
            keys.iter()
                .map(|i| {
                    keys.iter()
                        .map(|j| {
                            if i == j {
                                1.
                            } else {
                                *self.edges.get(&(*i, *j)).unwrap_or(&0.)
                            }
                        })
                        .collect()
                })
                .collect()
        })
    }
}
