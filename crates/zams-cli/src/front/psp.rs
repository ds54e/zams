//! Syntax for direct PSP descriptors in a verified include tree. Keep the
//! original line for reference decks, lexical functions and diagnostics.
//! Only literal values are frozen. Evaluate grouped operands in each caller.
use super::*;
use crate::cards::disk::{Decoder, Encoder};

pub(crate) type Index = BTreeMap<IncludeSite, Arc<Template>>;

pub(crate) struct Template {
    text: String,
    // Store the end offsets into one string. Only a bound ModelCard needs
    // an owned String for every parameter name.
    names: String,
    numeric: Vec<(usize, f64)>,
    dynamic: Vec<(usize, String)>,
    pub(super) reads: Vec<String>,
}

impl Template {
    pub(crate) fn compile(line: &SpiceLine) -> Option<Self> {
        let (cmd, args) = split(&line.text);
        if !cmd.eq_ignore_ascii_case(".model") || bins::base(split(args).0).is_some() {
            return None;
        }
        let (kind, params) = model_parts(args);
        if !(kind.eq_ignore_ascii_case("psp103va") || kind.eq_ignore_ascii_case("pspnqs103va"))
            || statistical_expression(params)
        {
            return None;
        }
        validate_model(line, args).ok()?;
        let reads = ModelCache::dependencies(params)?;
        let mut names = String::new();
        let mut numeric = Vec::new();
        let mut dynamic = Vec::new();
        visit_model_params(params, |name, fields| {
            let [rhs] = fields else {
                return Err("compound operand".into());
            };
            if !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
                return Err("non-identifier".into());
            }
            // Only freeze declared numeric fields. The ordinary binder
            // retains lexical text and scope for descriptor-only inputs.
            let schema = zams_solve::ModelSchema::new(kind, None, None);
            if !matches!(
                schema.parameter(&name.to_ascii_lowercase()),
                Some(zams_osdi::ParamType::Real | zams_osdi::ParamType::Int)
            ) {
                return Err("requires descriptor binding".into());
            }
            let x = if grouped_operand(rhs) {
                dynamic.push((numeric.len(), rhs.to_string()));
                0.
            } else {
                rhs.parse::<f64>()?
            };
            if !x.is_finite() {
                return Err("non-finite operand".into());
            }
            let start = names.len();
            names.push_str(name);
            names[start..].make_ascii_lowercase();
            numeric.push((names.len(), x));
            Ok(())
        })
        .ok()?;
        Some(Self {
            text: line.text.clone(),
            names,
            numeric,
            dynamic,
            reads,
        })
    }

    fn fields(&self) -> impl ExactSizeIterator<Item = (&str, f64)> {
        let mut start = 0;
        self.numeric.iter().map(move |&(end, x)| {
            let name = &self.names[start..end];
            start = end;
            (name, x)
        })
    }

    pub(crate) fn encode(&self, out: &mut Encoder) {
        out.model_fields(
            self.fields(),
            self.dynamic.iter().map(|(i, rhs)| (*i, rhs.as_str())),
            &self.reads,
        );
    }

    pub(crate) fn decode(input: &mut Decoder, line: &SpiceLine) -> Option<Arc<Self>> {
        let (cmd, args) = split(&line.text);
        let (kind, _) = model_parts(args);
        if !cmd.eq_ignore_ascii_case(".model")
            || !(kind.eq_ignore_ascii_case("psp103va") || kind.eq_ignore_ascii_case("pspnqs103va"))
            || bins::base(split(args).0).is_some()
        {
            return None;
        }
        let mut names = String::new();
        let mut numeric = Vec::new();
        let mut dynamic = Vec::new();
        let reads = input.model_fields(
            |name, x| {
                names.push_str(name);
                numeric.push((names.len(), x));
            },
            |i, rhs| {
                dynamic.push((i, rhs.to_owned()));
                Some(())
            },
        )?;
        Some(Arc::new(Self {
            text: line.text.clone(),
            names,
            numeric,
            dynamic,
            reads,
        }))
    }

    pub(super) fn bind(&self, scope: &Scope, key: DrawKey) -> Option<zams_solve::ModelCard> {
        let mut numeric: Vec<_> = self
            .fields()
            .map(|(name, x)| (name.to_owned(), x))
            .collect();
        for (i, expr) in &self.dynamic {
            let (name, value) = &mut numeric[*i];
            *value = scope.value(expr, key.named(name).indexed(0)).ok()?;
        }
        Some(zams_solve::ModelCard {
            model_type: model_parts(split(&self.text).1).0.to_ascii_lowercase(),
            numeric,
            strings: Vec::new(),
        })
    }
}

impl Expansion<'_> {
    pub(super) fn psp(&self, line: &SpiceLine) -> Option<Arc<Template>> {
        let origin = line.source.as_ref()?;
        let cache = self.include_cache.borrow();
        let cards = &cache.syntax.psp;
        if cards.is_empty() {
            return None;
        }
        let template = cards.get(&(origin.file.clone(), origin.line))?;
        // A scoped .func expansion may have rewritten this declaration.
        (template.text == line.text).then(|| template.clone())
    }
}
