//! Select MOS model bodies using final device geometry and lexical visibility.
use super::*;
use std::collections::HashMap;

pub(super) fn base(name: &str) -> Option<&str> {
    let (family, number) = name.rsplit_once('.')?;
    (!family.is_empty() && !number.is_empty() && number.bytes().all(|b| b.is_ascii_digit()))
        .then_some(family)
}

struct Card {
    text: Arc<str>,
    bounds: [String; 4],
}

impl Card {
    fn parse(text: &str) -> Result<Option<Self>> {
        let (_, args) = split(text);
        let name = split(args).0;
        let (kind, params) = model_parts(args);
        if ["npn", "pnp", "sw", "csw", "w", "d"]
            .iter()
            .any(|k| kind.eq_ignore_ascii_case(k))
        {
            return Ok(None);
        }
        let mut bounds = [None, None, None, None];
        visit_model_params(params, |key, expr| {
            if let Some(i) = BIN_BOUNDS.iter().position(|k| key.eq_ignore_ascii_case(k)) {
                if bounds[i].replace(expr.join(" ")).is_some() {
                    return Err(format!("duplicate {key} on model {name}").into());
                }
            }
            Ok(())
        })?;
        if bounds.iter().all(Option::is_none) {
            return Ok(None);
        }
        let [Some(lmin), Some(lmax), Some(wmin), Some(wmax)] = bounds else {
            return Err(format!("model {name} requires LMIN, LMAX, WMIN and WMAX").into());
        };
        Ok(Some(Self {
            text: text.into(),
            bounds: [lmin, lmax, wmin, wmax],
        }))
    }
}

pub(super) struct Bin {
    card: Arc<Card>,
    source: Option<zams_solve::SourceLine>,
    bounds: [f64; 4],
}

#[derive(Default)]
struct Declarations {
    scope: Scope,
    names: BTreeSet<String>,
    bins: BTreeMap<String, Bin>,
}

#[derive(Default)]
pub(super) struct Bins {
    // A subcircuit instantiated many times shares the unevaluated card bodies.
    cards: HashMap<Arc<str>, Arc<Card>>,
    declarations: BTreeMap<String, Declarations>,
}

impl Bins {
    pub fn read(
        &mut self,
        line: &SpiceLine,
        name: &str,
        env: &Env,
        key: DrawKey,
    ) -> Result<Option<Bin>> {
        if base(name).is_none() {
            return Ok(None);
        }
        let card = if let Some(card) = self.cards.get(line.text.as_str()) {
            card.clone()
        } else {
            let Some(card) = Card::parse(&line.text)? else {
                return Ok(None);
            };
            let card = Arc::new(card);
            self.cards.insert(card.text.clone(), card.clone());
            card
        };
        let mut bounds = [0.; 4];
        for ((x, expr), field) in bounds.iter_mut().zip(&card.bounds).zip(BIN_BOUNDS) {
            *x = value(expr, env, key.named(field))?;
        }
        if bounds[0] >= bounds[1] || bounds[2] >= bounds[3] {
            return Err(format!(
                "invalid bin bounds on model {name}: expected LMIN < LMAX and WMIN < WMAX"
            )
            .into());
        }
        Ok(Some(Bin {
            card,
            source: line.source.clone(),
            bounds,
        }))
    }

    pub fn register(
        &mut self,
        mut scope: Scope,
        names: impl Iterator<Item = String>,
        bins: BTreeMap<String, Bin>,
    ) {
        let id = std::mem::take(&mut scope.definition);
        self.declarations.insert(
            id,
            Declarations {
                scope: if bins.is_empty() {
                    Scope::default()
                } else {
                    scope
                },
                names: names.collect(),
                bins,
            },
        );
    }

    // Definitions were emitted under their lexical parent, even for a call from
    // another wrapper. The definition stack therefore matches native lookup.
    fn select<'a>(
        &'a self,
        stack: &[String],
        name: &str,
        params: &[(String, String)],
        scale: f64,
    ) -> Result<Option<(&'a str, &'a str)>> {
        let mut members = BTreeMap::new();
        let mut family = false;
        let mut exact = None;
        for (depth, id) in stack.iter().enumerate() {
            let Some((id, frame)) = self.declarations.get_key_value(id) else {
                continue;
            };
            if frame.names.contains(name) {
                family = false;
                members.clear();
                exact = frame
                    .bins
                    .get_key_value(name)
                    .map(|(k, _)| (id.as_str(), k.as_str()));
                continue;
            }
            let prefix = format!("{name}.");
            for k in frame
                .names
                .range(prefix.clone()..)
                .take_while(|k| k.starts_with(&prefix))
            {
                if base(k) != Some(name) {
                    continue;
                }
                if let Some(bin) = frame.bins.get(k) {
                    family = true;
                    members.insert(k.as_str(), (depth, id.as_str(), bin));
                } else {
                    members.remove(k.as_str());
                }
            }
        }
        if !family {
            return Ok(exact);
        }
        let dimension = |key| -> Result<f64> {
            Ok(params
                .iter()
                .rev()
                .find(|(k, _)| instance::dimension_key(k) == key)
                .map(|(_, v)| v)
                .ok_or_else(|| format!("missing {key} for bin family {name}"))?
                .parse::<f64>()?
                * scale)
        };
        let (l, w) = (dimension("l")?, dimension("w")?);
        let (lmax, wmax) = members.values().fold(
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
            |(l, w), (_, _, b)| (l.max(b.bounds[1]), w.max(b.bounds[3])),
        );
        let mut matches: Vec<_> = members
            .into_iter()
            .filter(|(_, (_, _, bin))| {
                let [lo, hi, narrow, wide] = bin.bounds;
                lo <= l
                    && (l < hi || l == hi && hi == lmax)
                    && narrow <= w
                    && (w < wide || w == wide && wide == wmax)
            })
            .collect();
        let depth = matches.iter().map(|(_, (depth, ..))| *depth).max();
        matches.retain(|(_, (d, ..))| Some(*d) == depth);
        match matches.as_slice() {
            [(k, (_, id, _))] => Ok(Some((id, k))),
            [] => Err(format!("bin gap for {name} at L={l} W={w}").into()),
            [(a, _), (b, _), ..] => {
                Err(format!("bin overlap for {name} at L={l} W={w}: {a} and {b}").into())
            }
        }
    }

    pub fn render(
        self,
        lines: &mut Vec<SpiceLine>,
        scale: f64,
        seed: DrawKey,
        reference: bool,
        router: &mut ModelRouter,
    ) -> Result<()> {
        if self.cards.is_empty() {
            return Ok(());
        }
        let mut stack = vec![String::new()];
        let mut selected = BTreeMap::<&str, BTreeSet<&str>>::new();
        for line in lines.iter_mut() {
            let (cmd, args) = split(&line.text);
            match cmd {
                ".subckt" => stack.push(split(args).0.to_owned()),
                ".ends" => {
                    stack.pop();
                }
                _ if cmd.starts_with(['m', 'n']) => {
                    let (mut pos, params) = instance::device_header(args)?;
                    let model = pos.last_mut().ok_or("missing MOS model")?;
                    if let Some((id, bin)) = self
                        .select(
                            &stack,
                            model,
                            &params,
                            if cmd.starts_with('m') { scale } else { 1. },
                        )
                        .map_err(|e| located(line, e))?
                    {
                        selected.entry(id).or_default().insert(bin);
                        if model != bin {
                            *model = bin.into();
                            let mut text = format!("{cmd} {}", pos.join(" "));
                            for (k, v) in params {
                                write!(text, " {k}={v}")?;
                            }
                            line.text = text;
                        }
                    }
                }
                _ => (),
            }
        }

        let mut emit = |id: &str, out: &mut Vec<SpiceLine>| -> Result<()> {
            let Some(names) = selected.remove(id) else {
                return Ok(());
            };
            let frame = &self.declarations[id];
            for name in names {
                let bin = &frame.bins[name];
                let key = seed.named(&frame.scope.path).named(name);
                let line = SpiceLine {
                    text: bin.card.text.to_string(),
                    source: bin.source.clone(),
                };
                let mut body = || -> Result<String> {
                    if !reference {
                        if let Some(model) =
                            FoundryModel::parse(split(&line.text).1, &frame.scope.env, key)?
                        {
                            return router.model(name, &model, &frame.scope, key, &line);
                        }
                    }
                    native_model(&line, &frame.scope.env, key)
                };
                out.push(SpiceLine {
                    text: body().map_err(|e| located(&line, e))?,
                    source: line.source,
                });
            }
            Ok(())
        };
        let original = std::mem::take(lines);
        emit("", lines)?;
        for line in original {
            let (cmd, args) = split(&line.text);
            let scope = (cmd == ".subckt").then(|| split(args).0.to_owned());
            lines.push(line);
            if let Some(id) = scope {
                emit(&id, lines)?;
            }
        }
        Ok(())
    }
}
