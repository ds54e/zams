use std::{
    cell::{OnceCell, RefCell},
    collections::{BTreeMap, BTreeSet},
};

// An expression owns its SplitMix64 counter. Length-prefixed fields keep deck,
// instance, card and parameter identities independent of traversal order.
#[derive(Clone, Copy, Default)]
pub(crate) struct DrawKey<'a>(
    pub(crate) u64,
    Option<&'a DrawLedger>,
    Option<super::Variation>,
);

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
            self.2,
        )
    }

    pub(crate) fn new(seed: u64, run: u64) -> Self {
        Self(0xcbf29ce484222325, None, None)
            .field(&seed.to_le_bytes())
            .field(&run.to_le_bytes())
    }

    pub(crate) fn in_island(self, name: &str) -> Self {
        if name.is_empty() {
            self
        } else {
            self.named("island").named(name)
        }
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
        Self(self.0, Some(ledger), self.2)
    }

    pub(crate) fn with_variation(self, variation: Option<super::Variation>) -> Self {
        Self(self.0, self.1, variation)
    }

    // Grid discovery and ordinary HSPICE analyses use nominal mismatch.
    // An explicit trial variation or frozen campaign ledger owns its draws.
    pub(super) fn for_deck(self, cards: &super::Cards) -> Self {
        if cards.preloaded.hspice() && self.1.is_none() && self.2.is_none() {
            self.with_variation(Some(super::Variation::Process))
        } else {
            self
        }
    }

    pub(crate) fn gaussian(self, counter: u64) -> f64 {
        // SPICE expressions are mismatch draws. Keep them at their means
        // and out of the latent vector in a process-only trial.
        if self.2 == Some(super::Variation::Process) {
            return 0.;
        }
        if let Some(ledger) = self.1 {
            return ledger
                .record(self.indexed(counter).0, DrawKind::Expression)
                .unwrap_or(f64::NAN);
        }
        crate::analysis::normal_at(self.0, counter)
    }

    pub(crate) fn frozen_value(self) -> Option<f64> {
        Some(
            self.1?
                .record(self.0, DrawKind::Statistic)
                .unwrap_or(f64::NAN),
        )
    }

    pub(super) fn audit_scope(self, scope: &super::Scope, defaults: &super::Defs, cell: &str) {
        let Some(audit) = self.1.and_then(|ledger| ledger.audit.as_ref()) else {
            return;
        };
        let mut audit = audit.borrow_mut();
        audit
            .instances
            .entry(scope.path.clone())
            .or_insert_with(|| (cell.into(), scope.multiplier));
        // An override that draws its own variation replaces the default
        // draw rather than shadowing it.
        for name in scope.overrides.keys() {
            if !scope.statistical_args.contains(name)
                && defaults
                    .get(name)
                    .is_some_and(|rhs| super::statistical_expression(rhs))
            {
                audit.shadowed.insert((scope.path.clone(), name.clone()));
            }
        }
    }

    // Passives and controlled sources can fold a local m into their value.
    pub(super) fn audit_copies(self, element: &str, m: f64) {
        if let Some(audit) = self.1.and_then(|ledger| ledger.audit.as_ref()) {
            if m != 1. {
                audit.borrow_mut().copies.insert(element.into(), m);
            }
        }
    }

    pub(crate) fn injected(self) -> bool {
        self.1.is_some_and(DrawLedger::injected)
    }

    pub(crate) fn nominal(self) -> bool {
        self.1.is_none() && self.2.is_none()
    }

    pub(crate) fn strict_widths(self) -> bool {
        self.1.is_some_and(|l| l.strict_widths)
    }

    pub(crate) fn latent_normal(self, x: f64, limit: f64, correlated: bool) -> f64 {
        use crate::spectre::statistics::normal;
        if !self.injected() || limit.is_infinite() {
            return x;
        }
        if correlated {
            self.1.unwrap().sites.borrow_mut().unsupported = true;
        }
        // Invert the small tail on either side to avoid rounding Phi(x) to 1.
        normal::truncated(normal::survival(x.abs()), limit).copysign(x)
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

enum DrawKind {
    Expression,
    Statistic,
}

// Keep the raw key fields separate from the display label. A single field
// may contain an entire hierarchical path, including literal dots.
struct DrawName {
    label: String,
    field: String,
    root: u64,
    parent: u64,
}

/// Extra evidence collected only during the scope check's discovery pass.
#[derive(Default)]
pub(crate) struct ScopeAudit {
    pub instances: BTreeMap<String, (String, f64)>,
    pub shadowed: BTreeSet<(String, String)>,
    pub statistics: BTreeMap<u64, String>,
    /// Local multipliers already folded into passive element values.
    pub copies: BTreeMap<String, f64>,
}

#[derive(Default)]
enum DrawMode {
    /// Discovery and finite differences around the nominal point.
    #[default]
    Nominal,
    /// Scope audits can inject only a subset of the coordinates.
    Latent,
    /// Keep the first error even if elaboration discards the offending value.
    Replay { error: OnceCell<String> },
}

/// Owned by one elaboration. All references to a sampled parameter see the
/// same standardized coordinate, including re-evaluation during elaboration.
#[derive(Default)]
pub(crate) struct DrawLedger {
    audit: Option<RefCell<ScopeAudit>>,
    mode: DrawMode,
    coordinates: BTreeMap<u64, f64>,
    strict_widths: bool,
    names: RefCell<BTreeMap<u64, DrawName>>,
    sites: RefCell<DrawSites>,
}

impl DrawLedger {
    pub(crate) fn auditing() -> Self {
        Self {
            audit: Some(RefCell::default()),
            ..Self::default()
        }
    }

    pub(crate) fn evidence(self) -> (DrawSites, ScopeAudit) {
        (self.sites.into_inner(), self.audit.unwrap().into_inner())
    }

    pub(crate) fn latent(x: BTreeMap<u64, f64>) -> Self {
        Self {
            mode: DrawMode::Latent,
            coordinates: x,
            ..Self::default()
        }
    }

    /// Replay one complete set of standardized coordinates. Call
    /// `verify_replay` after elaboration, before accepting the result.
    pub(crate) fn full_replay(
        mut base: BTreeMap<u64, f64>,
        shifts: BTreeMap<u64, f64>,
        expected: &BTreeSet<u64>,
    ) -> crate::Result<Self> {
        if let Some(key) = expected.iter().find(|key| !base.contains_key(*key)) {
            return Err(format!("missing replay base key {key}").into());
        }
        for (&key, value) in &base {
            if !expected.contains(&key) {
                return Err(format!("unexpected replay base key {key}").into());
            }
            if !value.is_finite() {
                return Err(format!("non-finite replay base for key {key}").into());
            }
        }
        // Add once, only at explicit shift sites. Even adding zero can
        // change the sign bit of an unshifted coordinate.
        for (key, shift) in shifts {
            let Some(value) = base.get_mut(&key) else {
                return Err(format!("unexpected replay shift key {key}").into());
            };
            if !shift.is_finite() {
                return Err(format!("non-finite replay shift for key {key}").into());
            }
            *value += shift;
            if !value.is_finite() {
                return Err(format!("non-finite replay sum for key {key}").into());
            }
        }
        Ok(Self {
            mode: DrawMode::Replay {
                error: OnceCell::new(),
            },
            coordinates: base,
            ..Self::default()
        })
    }

    pub(crate) fn verify_replay(&self) -> crate::Result<()> {
        let DrawMode::Replay { error } = &self.mode else {
            return Err("expected a full draw replay".into());
        };
        if let Some(message) = error.get() {
            return Err(message.as_str().into());
        }
        let sites = self.sites.borrow();
        if let Some(key) = self
            .coordinates
            .keys()
            .find(|key| !sites.labels.contains_key(*key))
        {
            return Err(format!("unvisited replay key {key}").into());
        }
        Ok(())
    }

    /// Reliability searches require a nondegenerate distribution on every probe.
    pub(crate) fn reliability(x: BTreeMap<u64, f64>) -> Self {
        Self {
            strict_widths: true,
            ..Self::latent(x)
        }
    }

    pub(crate) fn matches(&self, sites: &DrawSites) -> bool {
        *self.sites.borrow() == *sites
    }
    fn injected(&self) -> bool {
        !matches!(self.mode, DrawMode::Nominal)
    }
    pub(crate) fn coordinates(&self) -> Option<BTreeMap<u64, f64>> {
        self.injected().then(|| self.coordinates.clone())
    }
    #[cfg(test)]
    pub(crate) fn shifted(key: u64, value: f64) -> Self {
        Self {
            coordinates: BTreeMap::from([(key, value)]),
            ..Self::default()
        }
    }
    pub(crate) fn batch(keys: impl Iterator<Item = u64>, delta: f64) -> Self {
        Self {
            coordinates: keys.map(|k| (k, delta)).collect(),
            ..Self::default()
        }
    }
    pub(crate) fn sites(self) -> DrawSites {
        self.sites.into_inner()
    }
    pub(crate) fn is_empty(&self) -> bool {
        self.sites.borrow().labels.is_empty()
    }

    // The numeric DrawKey accessors propagate a failed lookup as NaN. Never
    // let a missing replay draw fall through to a nominal or random sample.
    fn record(&self, key: u64, kind: DrawKind) -> Result<f64, &str> {
        let value = match self.coordinates.get(&key) {
            Some(&value) => value,
            None => match &self.mode {
                DrawMode::Replay { error } => {
                    return Err(error.get_or_init(|| format!("unexpected replay key {key}")));
                }
                DrawMode::Nominal | DrawMode::Latent => 0.,
            },
        };
        let mut sites = self.sites.borrow_mut();
        if let std::collections::btree_map::Entry::Vacant(entry) = sites.labels.entry(key) {
            let names = self.names.borrow();
            let site = &names[&key];
            let root = &names[&site.root].field;
            // SPICE expressions start with the instance or declaring scope.
            // Spectre keys are (mismatch, path, parameter) or (process, parameter).
            if let Some(audit) = &self.audit {
                if matches!(kind, DrawKind::Statistic) {
                    audit
                        .borrow_mut()
                        .statistics
                        .insert(key, site.field.clone());
                }
            }
            let owner = match kind {
                DrawKind::Expression => Some(root),
                DrawKind::Statistic if root == "mismatch" => Some(&names[&site.parent].field),
                DrawKind::Statistic => None,
            };
            entry.insert(site.label.clone());
            if let Some(path) = owner.filter(|path| !path.is_empty()) {
                sites.device_owner.insert(key, path.clone());
            }
        }
        Ok(value)
    }

    fn child(&self, parent: u64, key: u64, field: &str) {
        let mut names = self.names.borrow_mut();
        if !names.contains_key(&key) {
            let (root, prefix) = names
                .get(&parent)
                .map_or((key, ""), |p| (p.root, p.label.as_str()));
            let label = if prefix.is_empty() {
                field.to_owned()
            } else if field.is_empty() {
                prefix.to_owned()
            } else {
                format!("{prefix}.{field}")
            };
            names.insert(
                key,
                DrawName {
                    label,
                    field: field.to_owned(),
                    root,
                    parent,
                },
            );
        }
    }
}

#[derive(Default, PartialEq)]
pub(crate) struct DrawSites {
    pub(crate) labels: BTreeMap<u64, String>,
    // Sparse by draw key. Global and process draws have no owning device.
    pub(crate) device_owner: BTreeMap<u64, String>,
    unsupported: bool,
    pub(crate) edges: BTreeMap<(u64, u64), f64>,
}

impl DrawSites {
    // An unobserved peer can still condition the joint distribution via
    // rejection of a whole Spectre vector. Require the complete vector.
    pub(crate) fn unsupported(&self) -> bool {
        self.unsupported
            || self
                .edges
                .keys()
                .any(|(_, peer)| !self.labels.contains_key(peer))
    }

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

#[test]
fn identical_dotted_labels_retain_distinct_device_owners() {
    let ledger = DrawLedger::default();
    let seed = DrawKey::new(19, 7).frozen(&ledger);
    let mismatch = seed.named("mismatch");
    let a = mismatch.named("x.m").named("vt");
    let b = mismatch.named("x").named("m.vt");
    let global = mismatch.named("").named("x.m.vt");
    for key in [a, b, global] {
        assert_eq!(key.frozen_value(), Some(0.));
    }
    let sites = ledger.sites.borrow();
    assert_eq!(sites.labels[&a.0], sites.labels[&b.0]);
    assert_eq!(sites.labels[&a.0], sites.labels[&global.0]);
    assert_eq!(sites.device_owner[&a.0], "x.m");
    assert_eq!(sites.device_owner[&b.0], "x");
    assert!(!sites.device_owner.contains_key(&global.0));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replay_preserves_unshifted_bits_and_applies_each_shift_once() -> crate::Result<()> {
        let seed = DrawKey::new(19, 7);
        let id = |i| seed.named("r1").indexed(i).0;
        let x = f64::from_bits(1.0_f64.to_bits() + 1);
        let base = BTreeMap::from([(id(0), x), (id(1), -0.), (id(2), -3.25), (id(3), 0.75)]);
        let shifts = BTreeMap::from([(id(2), 0.5), (id(3), -1.25)]);
        let keys = base.keys().copied().collect();
        let ledger = DrawLedger::full_replay(base, shifts, &keys)?;
        let key = seed.frozen(&ledger).named("r1");
        assert!(key.injected());
        for (i, expected) in [x, -0., -2.75, -0.5].into_iter().enumerate() {
            for _ in 0..2 {
                assert_eq!(key.gaussian(i as u64).to_bits(), expected.to_bits());
            }
        }
        ledger.verify_replay()
    }

    #[test]
    fn replay_requires_exact_base_keys_and_only_known_shifts() {
        let keys = BTreeSet::from([1]);
        for (base, shifts, reason) in [
            (
                BTreeMap::new(),
                BTreeMap::from([(1, 0.5)]),
                "missing replay base key 1",
            ),
            (
                BTreeMap::from([(1, 0.), (2, 1.)]),
                BTreeMap::new(),
                "unexpected replay base key 2",
            ),
            (
                BTreeMap::from([(1, 0.)]),
                BTreeMap::from([(2, 0.)]),
                "unexpected replay shift key 2",
            ),
        ] {
            let err = DrawLedger::full_replay(base, shifts, &keys).err().unwrap();
            assert_eq!(err.to_string(), reason);
        }
    }

    #[test]
    fn replay_checks_visits_and_remembers_unexpected_requests() -> crate::Result<()> {
        let seed = DrawKey::new(9, 3);
        let id = |name| seed.named("process").named(name).0;
        let base = BTreeMap::from([(id("a"), 1.), (id("b"), 2.)]);
        let keys = base.keys().copied().collect();
        let ledger = DrawLedger::full_replay(base, BTreeMap::new(), &keys)?;
        let process = seed.frozen(&ledger).named("process");
        for _ in 0..2 {
            assert_eq!(process.named("a").frozen_value(), Some(1.));
        }
        let b = process.named("b");
        assert_eq!(
            ledger.verify_replay().unwrap_err().to_string(),
            format!("unvisited replay key {}", b.0)
        );
        let extra = process.named("extra");
        let reason = format!("unexpected replay key {}", extra.0);
        assert_eq!(
            ledger.record(extra.0, DrawKind::Statistic).unwrap_err(),
            reason
        );
        assert!(extra.frozen_value().unwrap().is_nan());
        assert!(extra.gaussian(0).is_nan());
        assert_eq!(b.frozen_value(), Some(2.));
        assert_eq!(ledger.verify_replay().unwrap_err().to_string(), reason);
        Ok(())
    }

    #[test]
    fn replay_rejects_nonfinite_inputs_and_overflow_before_elaboration() {
        let reject = |base, shift, what| {
            let err = DrawLedger::full_replay(
                BTreeMap::from([(42, base)]),
                BTreeMap::from([(42, shift)]),
                &BTreeSet::from([42]),
            )
            .err()
            .unwrap();
            assert_eq!(
                err.to_string(),
                format!("non-finite replay {what} for key 42")
            );
        };
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            reject(x, 0., "base");
            reject(0., x, "shift");
        }
        for x in [f64::MAX, f64::MIN] {
            reject(x, x, "sum");
        }
    }

    #[test]
    fn replay_matches_discovery_without_changing_sparse_scope_audits() -> crate::Result<()> {
        let seed = DrawKey::new(11, 0);
        let draw = |ledger: &DrawLedger| {
            let owner = seed.frozen(ledger).named("mismatch").named("x1");
            let a = owner.named("vt");
            let b = owner.named("w");
            a.correlate(b, -0.25);
            b.correlate(a, -0.25);
            [a.frozen_value().unwrap(), b.frozen_value().unwrap()]
        };
        let owner = seed.named("mismatch").named("x1");
        let (a, b) = (owner.named("vt").0, owner.named("w").0);
        let discovery = DrawLedger::default();
        assert_eq!(draw(&discovery), [0., 0.]);
        let sites = discovery.sites();
        assert_eq!(sites.device_owner[&a], "x1");
        assert!(!sites.unsupported());
        assert_eq!(
            sites.correlation(&[a, b]),
            Some(vec![vec![1., -0.25], vec![-0.25, 1.]])
        );

        let audit = DrawLedger::auditing();
        let scope = super::super::Scope {
            path: "x1".into(),
            multiplier: 2.,
            overrides: BTreeMap::from([("vt".into(), 1.), ("w".into(), 2.)]),
            statistical_args: BTreeSet::from(["w".into()]),
            ..Default::default()
        };
        let defaults = ["vt", "w"].map(|name| (name.into(), "agauss(1,0.1,1)".into()));
        seed.frozen(&audit)
            .audit_scope(&scope, &defaults.into(), "cell");
        assert_eq!(draw(&audit), [0., 0.]);
        let (observed, evidence) = audit.evidence();
        assert!(observed == sites);
        assert_eq!(evidence.instances["x1"], ("cell".into(), 2.));
        assert_eq!(
            evidence.shadowed,
            BTreeSet::from([("x1".into(), "vt".into())])
        );
        assert_eq!(evidence.statistics[&b], "w");

        let sparse = DrawLedger::latent(BTreeMap::from([(a, 0.5)]));
        assert_eq!(draw(&sparse), [0.5, 0.]);
        assert!(sparse.matches(&sites));
        let batch = DrawLedger::batch([b].into_iter(), -0.125);
        assert_eq!(draw(&batch), [0., -0.125]);
        assert!(!seed.frozen(&batch).injected());
        let replay = DrawLedger::full_replay(
            BTreeMap::from([(a, 0.5), (b, 1.)]),
            BTreeMap::from([(b, -0.125)]),
            &sites.labels.keys().copied().collect(),
        )?;
        assert_eq!(draw(&replay), [0.5, 0.875]);
        replay.verify_replay()?;
        assert!(replay.matches(&sites));
        Ok(())
    }

    #[test]
    fn replay_is_bit_exact_across_worker_counts() {
        let run = |workers| {
            let mut rows = [[0; 2]; 32];
            let chunk = rows.len() / workers;
            std::thread::scope(|scope| {
                for (i, batch) in rows.chunks_mut(chunk).enumerate() {
                    scope.spawn(move || {
                        for (j, row) in batch.iter_mut().enumerate() {
                            let seed = DrawKey::new(71, (i * chunk + j) as u64);
                            let a = seed.named("r1").indexed(0).0;
                            let b = seed.named("process").named("vt").0;
                            let ledger = DrawLedger::full_replay(
                                BTreeMap::from([(a, seed.normal(0)), (b, seed.normal(1))]),
                                BTreeMap::from([(a, 0.375)]),
                                &BTreeSet::from([a, b]),
                            )
                            .unwrap();
                            let key = seed.frozen(&ledger);
                            *row = [
                                key.named("r1").gaussian(0).to_bits(),
                                key.named("process")
                                    .named("vt")
                                    .frozen_value()
                                    .unwrap()
                                    .to_bits(),
                            ];
                            ledger.verify_replay().unwrap();
                        }
                    });
                }
            });
            rows
        };
        assert_eq!(run(1), run(4));
    }
}
