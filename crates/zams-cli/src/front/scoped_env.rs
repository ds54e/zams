//! Parameter bindings shared by lexical descendants and deferred model cards.
use super::{Arc, BTreeMap, Env, Rc};

// Each invocation fills a fresh layer before descendants borrow it. Cloning
// a handle for a deferred reader shares the entire resolved chain.
#[derive(Clone)]
pub(super) struct ScopedEnv<T = f64>(Rc<Layer<T>>);

#[derive(Clone)]
struct Layer<T> {
    parent: Option<ScopedEnv<T>>,
    // Immutable root coefficients sit behind local overrides and shadows.
    literals: Option<Arc<BTreeMap<String, T>>>,
    // An unresolved declaration or deferred argument must stop lookup, even
    // before the resolver has a value for it.
    local: BTreeMap<String, Option<T>>,
}

impl<T> Default for ScopedEnv<T> {
    fn default() -> Self {
        Self(Rc::new(Layer {
            parent: None,
            literals: None,
            local: BTreeMap::new(),
        }))
    }
}

impl<T: Clone> ScopedEnv<T> {
    pub(super) fn child(&self) -> Self {
        Self(Rc::new(Layer {
            parent: Some(self.clone()),
            literals: None,
            local: BTreeMap::new(),
        }))
    }

    pub(super) fn get(&self, name: &str) -> Option<&T> {
        let mut scope = self;
        loop {
            if let Some(value) = scope.0.local.get(name) {
                return value.as_ref();
            }
            if let Some(values) = &scope.0.literals {
                return values.get(name);
            }
            scope = scope.0.parent.as_ref()?;
        }
    }

    pub(super) fn contains_key(&self, name: &str) -> bool {
        self.get(name).is_some()
    }

    pub(super) fn inherited(&self, name: &str) -> Option<&T> {
        self.0.parent.as_ref()?.get(name)
    }

    pub(super) fn insert(&mut self, name: String, value: T) {
        Rc::make_mut(&mut self.0).local.insert(name, Some(value));
    }

    pub(super) fn hide(&mut self, name: &str) {
        let layer = Rc::make_mut(&mut self.0);
        if layer.parent.is_some() || layer.literals.is_some() {
            layer.local.insert(name.to_owned(), None);
        } else {
            layer.local.remove(name);
        }
    }
}

impl From<Arc<Env>> for ScopedEnv {
    fn from(values: Arc<Env>) -> Self {
        Self(Rc::new(Layer {
            parent: None,
            literals: Some(values),
            local: BTreeMap::new(),
        }))
    }
}

impl From<&Env> for ScopedEnv {
    fn from(values: &Env) -> Self {
        values.iter().map(|(k, &v)| (k.clone(), v)).collect()
    }
}

impl FromIterator<(String, f64)> for ScopedEnv {
    fn from_iter<I: IntoIterator<Item = (String, f64)>>(iter: I) -> Self {
        Self(Rc::new(Layer {
            parent: None,
            literals: None,
            local: iter.into_iter().map(|(k, v)| (k, Some(v))).collect(),
        }))
    }
}

// Measurements and Spectre expressions also run against flat solver decks.
pub(crate) trait ParameterLookup {
    fn parameter(&self, name: &str) -> Option<f64>;
}

impl ParameterLookup for ScopedEnv {
    fn parameter(&self, name: &str) -> Option<f64> {
        self.get(name).copied()
    }
}

impl ParameterLookup for Env {
    fn parameter(&self, name: &str) -> Option<f64> {
        self.get(name).copied()
    }
}
