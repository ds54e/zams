//! Point-local interning. Syntax belongs to a declaration, evaluated values
//! to a call, and only the validated immutable payload can cross scopes.
use super::{
    bins, dotted_release, error, fields, model_assignments, model_string, Bin, Card, Instance,
    ModelBinding, ModelCard, Result, SourceLine, SpiceDeck,
};
use crate::netlist::{expr::model_value, located, parameter_error};
use std::{
    collections::{BTreeMap, HashMap},
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};
use zams_osdi::binning::BinBounds;

type Declarations = BTreeMap<String, (ModelBinding, Option<Bin>)>;

#[derive(Default)]
pub(super) struct ModelPool {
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

// Keep assignments in their original order.
// Level and version are ordinary numeric or string assignments.
fn numeric(card: &ModelCard) -> impl Iterator<Item = (&str, u64)> {
    card.numeric.iter().map(|(k, v)| (k.as_str(), v.to_bits()))
}

impl ModelPool {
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

pub(super) struct Declaration {
    source: Option<SourceLine>,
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
    fn parse(key: &str, text: String) -> Self {
        // Only fold complete numeric tokens. Use the same evaluator as for
        // expressions, including the handling of signed zero and suffixes.
        let token = text.strip_prefix(['+', '-']).unwrap_or(&text);
        if !token.is_empty() && crate::expr::numeric_token_len(token) == token.len() {
            if let Ok(value) = super::value(&text, &Default::default()) {
                // Keep noncanonical release tokens until LEVEL is known.
                // Folding 3.20 and 3.200 together would bypass the allowlist.
                if key != "version" || text == value.to_string() {
                    return Self::Literal(value);
                }
            }
        }
        Self::Expression(text)
    }
}

impl Declaration {
    pub(super) fn parse(line: Card) -> Result<Self> {
        let at = |e| located(line.source.as_ref(), e);
        let w = fields(&line.args).map_err(at)?;
        let [name, ty, rest @ ..] = &w[..] else {
            return Err(at(error("malformed .model")));
        };
        let kind = ty.to_ascii_lowercase();
        let native = !matches!(
            kind.as_str(),
            "d" | "c" | "r" | "res" | "sw" | "csw" | "npn" | "pnp" | "njf" | "pjf" | "ltra" | "mtl"
        );
        let mut params = model_assignments(name, &kind, rest).map_err(at)?;
        let bounds = if native && bins::base_name(name).is_some() {
            Bin::take_bounds(&mut params)
        } else {
            vec![]
        };
        Ok(Self {
            source: line.source,
            name: (*name).into(),
            kind,
            native,
            bounds,
            params: params
                .into_iter()
                .map(|(k, v)| {
                    let input = Input::parse(&k, v);
                    (k, input)
                })
                .collect(),
        })
    }

    pub(super) fn instance_dependent(&self) -> bool {
        self.bounds
            .iter()
            .any(|(_, v)| super::instance_dependent(v))
            || self.params.iter().any(
                |(_, input)| matches!(input, Input::Expression(v) if super::instance_dependent(v)),
            )
    }

    pub(super) fn reads_argument(&self, name: &str) -> bool {
        use crate::expr::references_name;
        self.bounds.iter().any(|(_, v)| references_name(v, name))
            || self
                .params
                .iter()
                .any(|(_, input)| matches!(input, Input::Expression(v) if references_name(v, name)))
    }

    fn evaluate(
        &self,
        scope: &Instance,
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
        let mut release = None;
        for (k, input) in &self.params {
            let k = card.numeric_parameter(k)?;
            let n = match input {
                Input::Literal(n) => *n,
                Input::Expression(v) => match num(v) {
                    Ok(n) => {
                        if k == "version" {
                            let text = v.trim_matches('\'');
                            let token = text.strip_prefix(['+', '-']).unwrap_or(text);
                            if !token.is_empty()
                                && crate::expr::numeric_token_len(token) == token.len()
                            {
                                release = Some((text, card.numeric.len(), None));
                            }
                        }
                        n
                    }
                    Err(e)
                        if self.native
                            && k == "version"
                            && !v.starts_with('"')
                            && !dotted_release(v) =>
                    {
                        // An identifier may be an opaque string on another
                        // model, but a BSIM3 release must resolve numerically.
                        if model_string(v) {
                            card.strings.push((k.into(), v.trim_matches('\'').into()));
                        }
                        release = Some((v, card.numeric.len(), Some(e)));
                        continue;
                    }
                    Err(_) if self.native && (model_string(v) || k == "version") => {
                        card.strings
                            .push((k.into(), v.trim_matches(['"', '\'']).into()));
                        continue;
                    }
                    Err(e) => return Err(parameter_error(k, v, e)),
                },
            };
            card.numeric.push((scratch.key(k), n));
        }
        // LEVEL may follow VERSION and can itself be an expression.
        if let Some((text, index, failure)) = release {
            use crate::circuit::Bsim;
            if Bsim::from_card(&self.kind, &card.numeric) == Some(Bsim::Bsim3) {
                if let Some(e) = failure {
                    return Err(error(format!(
                        "MODEL_UNAVAILABLE: invalid BSIM3 version {text:?} for {}: {e}",
                        self.kind
                    )));
                }
                card.numeric.remove(index);
                card.strings.push(("version".into(), text.into()));
            } else if let Some(e) = failure {
                if !model_string(text) {
                    return Err(parameter_error("version", text, e));
                }
            }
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
    models: &[Declaration],
    scope: &Instance,
    local_tnom: Option<(f64, bool)>,
) -> Result<Declarations> {
    let mut declarations = Declarations::new();
    let tnom = local_tnom.map(|(v, _)| v);
    for declaration in models {
        let mut local = Scratch::default();
        let scratch = pool.as_deref_mut().map_or(&mut local, |p| &mut p.scratch);
        let source = declaration.source.as_ref();
        let name = declaration.name.to_ascii_lowercase();
        let qualified = scope.qualify(&name, &deck.expansion.paths);
        if declarations.contains_key(&name) {
            return Err(crate::netlist::duplicate_name(
                ".model",
                &name,
                deck.model_origins.get(&qualified),
                source,
            ));
        }
        let mut tainted = local_tnom.is_some_and(|(_, tainted)| tainted);
        let (card, bounds) = declaration
            .evaluate(scope, tnom, &mut tainted, scratch)
            .map_err(|e| located(source, e))?;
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
        }
        declarations.insert(name, (binding, bin));
        if let Some(origin) = source {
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
