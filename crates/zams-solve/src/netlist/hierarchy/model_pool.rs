//! Point-local interning. Syntax belongs to a declaration, evaluated values
//! to a call, and only the validated immutable payload can cross scopes.
use super::{
    bins, dotted_release, error, fields, model_params, model_string, Bin, Card, ModelBinding,
    ModelCard, Result, Scope, SpiceDeck,
};
use crate::netlist::{expr::model_value, located, model_assignments, parameter_error};
use std::{
    collections::{hash_map::Entry, BTreeMap, HashMap},
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};
use zams_osdi::binning::BinBounds;

type Declarations = BTreeMap<String, (ModelBinding, Option<Bin>)>;

#[derive(Default)]
pub(super) struct ModelPool {
    // The source cards are immutable throughout expansion. Neither table
    // determines traversal order or substitutes a new name on an element.
    syntax: HashMap<*const Card, Declaration>,
    buckets: HashMap<u64, Vec<Canonical>>,
    scratch: Scratch,
}

// On a hit, retain the temporary vector and its key buffers. Leave the
// vector empty so duplicate checks see only the current declaration.
#[derive(Default)]
struct Scratch {
    numeric: Vec<(String, f64)>,
    keys: Vec<String>,
}

impl Scratch {
    fn recycle(&mut self, mut card: ModelCard) {
        self.keys.clear();
        self.keys
            .extend(card.numeric.drain(..).rev().map(|(key, _)| key));
        self.numeric = card.numeric;
    }

    fn key(&mut self, name: &str) -> String {
        let mut key = self.keys.pop().unwrap_or_default();
        if key != name {
            key.clear();
            key.push_str(name);
        }
        key
    }
}

// Both pieces of lexical metadata can be absent from the model payload.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct Context {
    tnom: Option<u64>,
    bounds: Option<[u64; 4]>,
}

struct Canonical {
    context: Context,
    card: Arc<ModelCard>,
}

// Keep assignments in their original order, including repeated parameters.
// Level and version are ordinary numeric or string assignments.
fn numeric(card: &ModelCard) -> impl Iterator<Item = (&str, u64)> {
    card.numeric.iter().map(|(k, v)| (k.as_str(), v.to_bits()))
}

impl ModelPool {
    fn declaration(
        &mut self,
        line: &Card,
        declared: &Declarations,
    ) -> Result<Option<(&Declaration, &mut Scratch)>> {
        let declaration = match self.syntax.entry(std::ptr::from_ref(line)) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let Some(parsed) = Declaration::parse(&line.args, declared)? else {
                    return Ok(None);
                };
                entry.insert(parsed)
            }
        };
        Ok(Some((declaration, &mut self.scratch)))
    }

    fn fingerprint(card: &ModelCard, context: Context) -> u64 {
        let mut hash = DefaultHasher::new();
        context.hash(&mut hash);
        card.model_type.hash(&mut hash);
        card.strings.hash(&mut hash);
        for pair in numeric(card) {
            pair.hash(&mut hash);
        }
        hash.finish()
    }

    fn intern(&mut self, card: ModelCard, context: Context) -> Arc<ModelCard> {
        let hash = Self::fingerprint(&card, context);
        let bucket = self.buckets.entry(hash).or_default();
        if let Some(found) = bucket.iter().find(|entry| {
            entry.context == context
                && entry.card.model_type == card.model_type
                && entry.card.strings == card.strings
                && numeric(&entry.card).eq(numeric(&card))
        }) {
            self.scratch.recycle(card);
            return found.card.clone();
        }
        let card = Arc::new(card);
        bucket.push(Canonical {
            context,
            card: card.clone(),
        });
        card
    }
}

struct Declaration {
    name: String,
    kind: String,
    native: bool,
    bounds: Vec<(String, String)>,
    params: Vec<(String, Input)>,
}

enum Input {
    Literal(f64),
    Expression(String),
}

impl Input {
    fn parse(text: String) -> Self {
        // Only fold complete numeric tokens. Use the same evaluator as for
        // expressions, including the handling of signed zero and suffixes.
        let token = text.strip_prefix(['+', '-']).unwrap_or(&text);
        if !token.is_empty() && crate::expr::numeric_token_len(token) == token.len() {
            if let Ok(value) = super::value(&text, &Default::default()) {
                return Self::Literal(value);
            }
        }
        Self::Expression(text)
    }
}

impl Declaration {
    fn parse(args: &str, declared: &Declarations) -> Result<Option<Self>> {
        let w = fields(args)?;
        let [name, ty, rest @ ..] = &w[..] else {
            return Err(error("malformed .model"));
        };
        // A child scope can shadow an inherited model. Within this scope
        // only geometry bins support replacement.
        if matches!(declared.get(&name.to_ascii_lowercase()), Some((_, None))) {
            return Ok(None);
        }
        let kind = ty.to_ascii_lowercase();
        let native = !matches!(
            kind.as_str(),
            "d" | "c" | "r" | "res" | "sw" | "csw" | "npn" | "pnp" | "njf" | "pjf" | "ltra" | "mtl"
        );
        let mut params = model_params(rest)?;
        let bounds = if native && bins::base_name(name).is_some() {
            Bin::take_bounds(&mut params)
        } else {
            vec![]
        };
        Ok(Some(Self {
            name: (*name).into(),
            kind,
            native,
            bounds,
            params: model_assignments(ty, params)
                .map(|(k, v)| (k, Input::parse(v)))
                .collect(),
        }))
    }

    fn evaluate(
        &self,
        scope: &Scope,
        tnom: Option<f64>,
        tainted: &mut bool,
        scratch: &mut Scratch,
    ) -> Result<(ModelCard, Option<BinBounds>)> {
        let mut num = |s: &str| model_value(s, &scope.values, tainted);
        let bounds = Bin::evaluate_bounds(&self.name, &self.bounds, &mut num)?;
        let mut card = ModelCard {
            model_type: self.kind.clone(),
            numeric: std::mem::take(&mut scratch.numeric),
            strings: vec![],
        };
        card.numeric.reserve(self.params.len());
        for (k, input) in &self.params {
            let k = card.numeric_parameter(k)?;
            let n = match input {
                Input::Literal(n) => *n,
                Input::Expression(v) => match num(v) {
                    Ok(n) => n,
                    Err(_)
                        if self.native
                            && (model_string(v) || (k == "version" && dotted_release(v))) =>
                    {
                        card.strings
                            .push((k.into(), v.trim_matches(['"', '\'']).into()));
                        continue;
                    }
                    Err(e) => return Err(parameter_error(k, v, e)),
                },
            };
            card.numeric.push((scratch.key(k), n));
        }
        // Bind the default where the model is declared, even if a descendant
        // uses it under a different nominal temperature.
        if let Some(tnom) = tnom {
            if (card.is_mos1()
                || matches!(
                    self.kind.as_str(),
                    "d" | "npn" | "pnp" | "njf" | "pjf" | "c" | "r" | "res"
                ))
                && card.value("tnom").is_none()
            {
                card.numeric.push((scratch.key("tnom"), tnom));
            }
        }
        // Validate the declaration itself, even without an instance.
        if card.is_mos1() {
            card.mos1_model([crate::GROUND; 4], crate::CircuitBuilder::DEFAULT_GMIN)?;
        }
        card.validate_jfet()?;
        if crate::BjtType::from_model(&card.model_type).is_some() {
            card.bjt_model()?;
        }
        Ok((card, bounds))
    }
}

pub(super) fn declare(
    mut pool: Option<&mut ModelPool>,
    deck: &mut SpiceDeck,
    cards: &[Card],
    scope: &Scope,
    local_tnom: Option<(f64, bool)>,
) -> Result<Declarations> {
    let mut declarations = Declarations::new();
    let tnom = local_tnom.map(|(v, _)| v);
    for line in cards.iter().filter(|c| c.cmd == ".model") {
        let fresh;
        let mut local = Scratch::default();
        let (declaration, scratch) = match pool.as_deref_mut() {
            Some(pool) => match pool.declaration(line, &declarations)? {
                Some(cached) => cached,
                None => continue,
            },
            None => {
                let Some(parsed) = Declaration::parse(&line.args, &declarations)? else {
                    continue;
                };
                fresh = parsed;
                (&fresh, &mut local)
            }
        };
        let mut tainted = local_tnom.is_some_and(|(_, tainted)| tainted);
        let (card, bounds) = declaration
            .evaluate(scope, tnom, &mut tainted, scratch)
            .map_err(|e| located(line.source.as_ref(), e))?;
        let qualified = scope.qualify(&declaration.name, &deck.expansion.paths);
        if let Some(tnom) = tnom.filter(|_| declaration.native && !card.is_mos1()) {
            // A native descriptor need not expose TNOM as a model parameter.
            deck.osdi_tnom.insert(qualified.clone(), tnom);
        }
        let binding = ModelBinding {
            name: qualified.clone(),
            scaled: card.scaled_mos() || card.is_mos1(),
        };
        let bin = bounds.map(|bounds| Bin::new(&binding, bounds, &card));
        if let Some(bounds) = bounds {
            deck.model_bin_bounds
                .insert(qualified.clone(), bounds.as_array());
        } else if bins::base_name(&declaration.name).is_some() {
            // A later ordinary dotted declaration can replace an earlier bin.
            deck.model_bin_bounds.remove(&qualified);
        }
        declarations.insert(declaration.name.to_ascii_lowercase(), (binding, bin));
        if let Some(origin) = &line.source {
            deck.model_origins.insert(qualified.clone(), origin.clone());
        }
        let card = match pool.as_deref_mut() {
            Some(pool) if !tainted => pool.intern(
                card,
                Context {
                    tnom: tnom.map(f64::to_bits),
                    bounds: bounds.map(|b| b.as_array().map(f64::to_bits)),
                },
            ),
            _ => Arc::new(card),
        };
        deck.models.bind(qualified, card);
    }
    Ok(declarations)
}

#[cfg(test)]
mod tests;
