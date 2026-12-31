//! Point-local interning. Syntax belongs to a declaration, evaluated values
//! to a call, and only the validated immutable payload can cross scopes.
use super::{
    bins, error, fields, model_assignments, Bin, Card, Instance, ModelBinding, ModelCard, Result,
    Scope, SourceLine, SpiceDeck,
};
use crate::netlist::{expr::model_value, located, parameter_error, ModelSchema, ModelToken};
use std::{
    collections::{BTreeMap, HashMap},
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};
use zams_osdi::binning::BinBounds;
use zams_osdi::ParamType;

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
        // A release identifier is never a scalar, even if it looks numeric.
        let token = text.strip_prefix(['+', '-']).unwrap_or(&text);
        if key != "version"
            && !token.is_empty()
            && crate::expr::numeric_token_len(token) == token.len()
        {
            if let Ok(value) = super::value(&text, &Default::default()) {
                return Self::Literal(value);
            }
        }
        Self::Expression(text)
    }
}

pub(in crate::netlist) fn compact_model(
    name: &str,
    kind: &str,
    rest: &[&str],
    bindings: &super::ScopedValues,
) -> Result<ModelCard> {
    let declaration = Declaration::from_fields(name, kind, rest, None)?;
    let scope = Scope {
        values: bindings.clone(),
        ..Default::default()
    };
    declaration
        .evaluate(&scope, None, &mut false, &mut Scratch::default())
        .map(|pair| pair.0)
}

impl Declaration {
    pub(super) fn parse(line: Card) -> Result<Self> {
        let at = |e| located(line.source.as_ref(), e);
        let w = fields(&line.args).map_err(at)?;
        let [name, ty, rest @ ..] = &w[..] else {
            return Err(at(error("malformed .model")));
        };
        Self::from_fields(name, ty, rest, line.source.clone()).map_err(at)
    }

    fn from_fields(
        name: &str,
        ty: &str,
        rest: &[&str],
        source: Option<SourceLine>,
    ) -> Result<Self> {
        let kind = ty.to_ascii_lowercase();
        let native = !matches!(
            kind.as_str(),
            "d" | "c" | "r" | "res" | "sw" | "csw" | "npn" | "pnp" | "njf" | "pjf" | "ltra" | "mtl"
        );
        let mut params = model_assignments(name, &kind, rest)?;
        if matches!(kind.as_str(), "r" | "res" | "c") {
            for (key, _) in &params {
                if key != "version" && crate::passive_parameter(&kind, key).is_none() {
                    let warning = error(format!(".model {name}: unknown {kind} model parameter {key}, preserving as opaque text"));
                    eprintln!("warning: {}", located(source.as_ref(), warning));
                }
            }
        }
        let bounds = if native && bins::base_name(name).is_some() {
            Bin::take_bounds(&mut params)
        } else {
            vec![]
        };
        Ok(Self {
            source,
            name: name.into(),
            kind: kind.clone(),
            native,
            bounds,
            params: params
                .into_iter()
                .map(|(k, v)| {
                    let input = if (!matches!(kind.as_str(), "nmos" | "pmos") || k == "level")
                        && ModelSchema::new(&kind, None, None).parameter(&k).is_some()
                    {
                        Input::parse(&k, v)
                    } else {
                        Input::Expression(v)
                    };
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
        scope: &Scope,
        tnom: Option<f64>,
        tainted: &mut bool,
        scratch: &mut Scratch,
    ) -> Result<(ModelCard, Option<BinBounds>)> {
        let mut num = |s: &str| model_value(ModelToken::lex(s).text(), &scope.values, tainted);
        let mut scalar = |k: &str, input: &Input| match input {
            Input::Literal(n) => Ok(*n),
            Input::Expression(v) => num(v).map_err(|e| parameter_error(k, v, e)),
        };
        // Select the schema first. Keep the original order when materializing
        // the card, including a LEVEL that follows dependent fields.
        let level = self
            .params
            .iter()
            .find(|(k, _)| k == "level")
            .map(|(k, input)| scalar(k, input))
            .transpose()?;
        let version = self.params.iter().find_map(|(k, input)| match input {
            Input::Expression(raw) if k == "version" => Some(ModelToken::lex(raw).text()),
            _ => None,
        });
        let schema = ModelSchema::new(&self.kind, level, version);
        let mut card = ModelCard {
            model_type: self.kind.clone(),
            numeric: std::mem::take(&mut scratch.numeric),
            strings: vec![],
        };
        card.numeric.reserve(self.params.len());
        for (k, input) in &self.params {
            let ty = schema.parameter(k);
            match ty {
                Some(ParamType::Version) => {
                    let text = schema.version.unwrap();
                    // Preserve the established diagnostic for unresolved BSIM3
                    // revision references. Literal releases always stay text.
                    if schema.bsim3() && text.starts_with(|c: char| c.is_ascii_alphabetic()) {
                        let name = text
                            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                            .next()
                            .unwrap();
                        if !scope.values.contains_key(&name.to_ascii_lowercase()) {
                            return Err(error(format!(
                                "MODEL_UNAVAILABLE: invalid BSIM3 version {text:?} for {}: undefined parameter {name}",
                                self.kind
                            )));
                        }
                    }
                    if schema.bsim3()
                        && text.matches('.').count() > 1
                        && matches!(input, Input::Expression(raw) if matches!(ModelToken::lex(raw), ModelToken::Bare(_)))
                        && !text.split('.').all(|part| {
                            !part.is_empty() && part.bytes().all(|b| b.is_ascii_digit())
                        })
                    {
                        return Err(error(format!(
                            "MODEL_UNAVAILABLE: invalid BSIM3 version {text:?} for {}",
                            self.kind
                        )));
                    }
                    card.strings.push((scratch.key(k), text.into()));
                }
                Some(ty @ (ParamType::Real | ParamType::Int)) => {
                    let name = card.numeric_parameter(k)?;
                    let x = if k == "level" {
                        level.unwrap()
                    } else {
                        match (scalar(k, input), input) {
                            (Ok(x), _) => x,
                            // Internal grid records report nonnumeric operands
                            // at the original analysis card, with the axis name.
                            (Err(_), Input::Expression(raw))
                                if self.kind == "grid" && raw.starts_with('"') =>
                            {
                                card.strings
                                    .push((scratch.key(k), ModelToken::lex(raw).text().into()));
                                continue;
                            }
                            (Err(e), _) => return Err(e),
                        }
                    };
                    card.push_parameter(scratch.key(name), ty, x)?;
                }
                Some(ParamType::Str) | None => {
                    // Preserve strict device diagnostics without evaluating
                    // the operand of an unsupported native parameter.
                    match self.kind.as_str() {
                        "nmos" | "pmos" if level.is_none_or(|v| v == 1.) => {
                            return Err(error(format!("unsupported MOS1 model parameter {k}")));
                        }
                        "__cli_nmos1" | "__cli_pmos1" => {
                            return Err(error(format!("unsupported MOS1 model parameter {k}")));
                        }
                        "njf" | "pjf" => {
                            return Err(error(format!(
                                "invalid or unsupported JFET model parameter {k}"
                            )))
                        }
                        "npn" | "pnp" => {
                            return Err(error(format!("unsupported BJT model parameter {k}")))
                        }
                        "d" | "sw" | "csw" | "ltra" => {
                            card.numeric_parameter(k)?;
                        }
                        _ => (),
                    }
                    let Input::Expression(raw) = input else {
                        unreachable!()
                    };
                    let text = if self.native {
                        ModelToken::lex(raw).text()
                    } else {
                        raw
                    };
                    card.strings.push((scratch.key(k), text.into()));
                }
            }
        }
        let bounds = Bin::evaluate_bounds(&self.name, &self.bounds, &mut num)?;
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
        if declaration.native && card.strings.iter().any(|(key, _)| key != "version") {
            deck.model_scopes
                .insert(qualified.clone(), scope.values.clone());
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
