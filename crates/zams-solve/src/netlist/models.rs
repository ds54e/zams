//! Keep the public view of a deck keyed by qualified name, including when
//! several names own the same evaluated card. Only elaboration shares cards.
use super::{error, BTreeMap, ModelCard, Result, SpiceDeck};
use std::{collections::btree_map, fmt, sync::Arc};

#[derive(Clone, Default, PartialEq)]
pub struct ModelTable(BTreeMap<String, Arc<ModelCard>>);

impl SpiceDeck {
    /// Edit an existing qualified model before building the circuit. All
    /// elements using this exact name see the edit, other aliases stay intact.
    pub fn mutate_model(&mut self, name: &str, edit: impl FnOnce(&mut ModelCard)) -> Result<()> {
        let card = self
            .models
            .get_mut(name)
            .ok_or_else(|| error(format!("unknown model {name}")))?;
        edit(card);
        Ok(())
    }
}

type Values<'a> = std::iter::Map<
    btree_map::Values<'a, String, Arc<ModelCard>>,
    fn(&'a Arc<ModelCard>) -> &'a ModelCard,
>;

impl ModelTable {
    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn keys(&self) -> btree_map::Keys<'_, String, Arc<ModelCard>> {
        self.0.keys()
    }

    pub fn contains_key(&self, name: &str) -> bool {
        self.0.contains_key(name)
    }

    pub fn get(&self, name: &str) -> Option<&ModelCard> {
        self.0.get(name).map(Arc::as_ref)
    }

    pub fn get_key_value(&self, name: &str) -> Option<(&String, &ModelCard)> {
        self.0.get_key_value(name).map(|(k, v)| (k, v.as_ref()))
    }

    pub fn first_key_value(&self) -> Option<(&String, &ModelCard)> {
        self.0.first_key_value().map(|(k, v)| (k, v.as_ref()))
    }

    pub fn iter(
        &self,
    ) -> impl DoubleEndedIterator<Item = (&String, &ModelCard)> + ExactSizeIterator {
        self.into_iter()
    }

    pub fn values(&self) -> Values<'_> {
        self.0.values().map(Arc::as_ref)
    }

    /// Alter one qualified model without changing siblings or cloned decks.
    pub fn get_mut(&mut self, name: &str) -> Option<&mut ModelCard> {
        self.0.get_mut(name).map(Arc::make_mut)
    }

    pub fn values_mut(
        &mut self,
    ) -> impl DoubleEndedIterator<Item = &mut ModelCard> + ExactSizeIterator {
        self.0.values_mut().map(Arc::make_mut)
    }

    pub(super) fn bind(&mut self, name: String, card: Arc<ModelCard>) {
        self.0.insert(name, card);
    }

    pub fn insert(&mut self, name: String, card: ModelCard) -> Option<ModelCard> {
        self.0
            .insert(name, Arc::new(card))
            .map(Arc::unwrap_or_clone)
    }

    pub fn remove(&mut self, name: &str) -> Option<ModelCard> {
        self.0.remove(name).map(Arc::unwrap_or_clone)
    }

    pub fn pop_first(&mut self) -> Option<(String, ModelCard)> {
        self.0
            .pop_first()
            .map(|(k, v)| (k, Arc::unwrap_or_clone(v)))
    }
}

impl std::ops::Index<&str> for ModelTable {
    type Output = ModelCard;

    fn index(&self, name: &str) -> &Self::Output {
        &self.0[name]
    }
}

impl<'a> IntoIterator for &'a ModelTable {
    type Item = (&'a String, &'a ModelCard);
    type IntoIter = std::iter::Map<
        btree_map::Iter<'a, String, Arc<ModelCard>>,
        fn((&'a String, &'a Arc<ModelCard>)) -> Self::Item,
    >;

    fn into_iter(self) -> Self::IntoIter {
        self.0.iter().map(|(k, v)| (k, v.as_ref()))
    }
}

impl Extend<(String, ModelCard)> for ModelTable {
    fn extend<T: IntoIterator<Item = (String, ModelCard)>>(&mut self, iter: T) {
        self.0
            .extend(iter.into_iter().map(|(k, v)| (k, Arc::new(v))));
    }
}

impl fmt::Debug for ModelTable {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}
