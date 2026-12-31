//! Select MOS model bodies using final device geometry and lexical visibility.
use super::*;
use crate::cards::disk::{BinStore, Decoder, Encoder};
use std::sync::OnceLock;

pub(crate) fn base(name: &str) -> Option<&str> {
    let (family, number) = name.rsplit_once('.')?;
    (!family.is_empty() && !number.is_empty() && number.bytes().all(|b| b.is_ascii_digit()))
        .then_some(family)
}

// A Block borrows immutable lines for its whole lifetime. Index those
// declarations by identity so an unselected megabyte of model text need
// never be hashed or scanned again. Deferred includes own separate Blocks.
type Parsed = std::result::Result<Option<Arc<Card>>, String>;
pub(super) type CardCache = HashMap<usize, Arc<OnceLock<Parsed>>>;

pub(crate) struct Card {
    body: Option<Arc<LazyBody>>,
    family: OnceLock<Arc<Family>>,
    pub(crate) random: bool,
    validated_header: bool,
    line: SpiceLine,
    bounds: [String; 4],
    literals: [Option<f64>; 4],
    level: OnceLock<Option<String>>,
    compiled: OnceLock<Option<Compiled>>,
}

// Compare line numbers first. A file usually contains many bins and
// comparing the components of the same absolute path at every tree node
// dominates both building the index and looking up a declaration.
pub(crate) type Index = BTreeMap<(usize, Arc<Path>), Arc<Card>>;

// A physical range belongs to the immutable, already hashed source snapshot.
// No source file is reopened when the selected body is needed.
struct LazyBody {
    source: Arc<String>,
    range: std::ops::Range<usize>,
    full: OnceLock<SpiceLine>,
    store: OnceLock<Arc<BinStore>>,
}

impl LazyBody {
    fn raw(&self) -> &str {
        &self.source[self.range.clone()]
    }
}

fn fold(raw: &str) -> String {
    let mut lines = raw.lines();
    let mut physical = crate::cards::PhysicalCards::default();
    let mut text =
        crate::cards::physical_card(lines.next().unwrap_or_default(), Some(&mut physical))
            .to_owned();
    for line in lines {
        if let Some(rest) = crate::cards::physical_card(line, Some(&mut physical)).strip_prefix('+')
        {
            crate::cards::append_continuation(&mut text, rest);
        }
    }
    text
}

// A deferred body can redefine a bound after the four-field header. That
// would let an ambiguous declaration exclude itself from selection. Only
// parse a possible fifth key, since comments and operands can also name bounds.
fn duplicate_bound(raw: &str) -> bool {
    let axis = |word: &str| BIN_BOUNDS.iter().position(|k| word.eq_ignore_ascii_case(k));
    if raw
        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
        .filter(|s| s.len() == 4 && axis(s).is_some())
        .nth(BIN_BOUNDS.len())
        .is_none()
    {
        return false;
    }
    let mut seen = 0u8;
    let mut duplicate = false;
    let _ = visit_model_params(model_parts(split(&fold(raw)).1).1, |key, _| {
        if let Some(i) = axis(key) {
            duplicate |= seen & (1 << i) != 0;
            seen |= 1 << i;
        }
        Ok(())
    });
    duplicate
}

// Stop at the first parameter after all four bounds. Let the normal model
// grammar decide whether a candidate is complete (including grouped values).
fn header(raw: &str, origin: &SourceLine) -> Option<Card> {
    let mut text = String::new();
    let mut seen = 0u8;
    let mut physical = crate::cards::PhysicalCards::default();
    for line in raw.lines() {
        let part = crate::cards::physical_card(line, Some(&mut physical));
        let part = if text.is_empty() {
            part
        } else if let Some(rest) = part.strip_prefix('+') {
            text.push(' ');
            rest.trim()
        } else {
            continue;
        };
        let mut start = 0;
        for (i, _) in part.match_indices(|c: char| c.is_ascii_alphabetic() || c == '_') {
            if i < start
                || (i > 0
                    && !part[..i].ends_with(|c: char| c.is_whitespace() || matches!(c, '(' | ',')))
            {
                continue;
            }
            let word = part[i..]
                .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .next()?;
            start = i + word.len();
            if seen == 15 {
                let mut prefix = text.clone();
                prefix.push_str(&part[..i]);
                prefix.truncate(
                    prefix
                        .trim_end_matches(|c: char| c.is_whitespace() || c == ',')
                        .len(),
                );
                if continues_operand(&prefix) || prefix.ends_with(['(', '{', '[']) {
                    continue;
                }
                if model_parts(split(&prefix).1).1.starts_with('(') {
                    prefix.push(')');
                }
                if let Ok(Some(card)) = Card::parse(&SpiceLine {
                    text: prefix,
                    source: Some(origin.clone()),
                }) {
                    return Some(card);
                }
                // A bare operand or a nested group can resemble a new
                // parameter. Retry at the next token unless this was an
                // unambiguous assignment, in which case use the full parser.
                if part[start..].trim_start().starts_with('=') {
                    return None;
                }
            }
            if let Some(axis) = BIN_BOUNDS.iter().position(|k| word.eq_ignore_ascii_case(k)) {
                seen |= 1 << axis;
            }
        }
        text.push_str(part);
    }
    Card::parse(&SpiceLine {
        text,
        source: Some(origin.clone()),
    })
    .ok()?
}

impl Card {
    pub(crate) fn index(
        source: &Arc<String>,
        range: std::ops::Range<usize>,
        origin: SourceLine,
    ) -> (SpiceLine, Option<Arc<Self>>) {
        let raw = &source[range.clone()];
        if let Some(mut card) = header(raw, &origin).filter(|_| !duplicate_bound(raw)) {
            // A continuation can separate the function name from '('. Scan
            // the same logical card that selected() will evaluate, without
            // retaining unselected bodies or folding cards with no calls.
            card.random = raw.contains('(') && statistical_expression(&fold(raw));
            card.body = Some(Arc::new(LazyBody {
                source: source.clone(),
                range,
                full: OnceLock::new(),
                store: OnceLock::new(),
            }));
            return (card.line.clone(), Some(Arc::new(card)));
        }
        (
            SpiceLine {
                text: fold(raw),
                source: Some(origin),
            },
            None,
        )
    }

    pub(crate) fn attach(&self, store: &Arc<BinStore>) {
        if let Some(body) = &self.body {
            if !self.random && body.range.len() >= 4096 {
                let _ = body.store.set(store.clone());
            }
        }
    }

    // Only a validated, unexpanded physical card may populate the store.
    // On a miss, let the ordinary renderer diagnose invalid syntax.
    fn compile(&self) -> Option<Compiled> {
        let store = self.body.as_ref().and_then(|b| b.store.get());
        let origin = self.line.source.as_ref().map_or(0, |s| s.line);
        if let Some(template) = store.and_then(|s| s.read(origin, Compiled::decode)) {
            return Some(template);
        }
        let line = self.selected();
        let args = split(&line.text).1;
        if self.body.is_some() {
            validate_model(line, args).ok()?;
        }
        let mut compiled = Compiled::new(args)?;
        if let Some(store) = store
            .filter(|_| compiled.card.model_type == "bsim4_ecl" && compiled.card.strings.is_empty())
        {
            if let Some(reads) = ModelCache::dependencies(model_parts(args).1) {
                store.write(origin, |out| {
                    out.model_fields(
                        compiled
                            .card
                            .numeric
                            .iter()
                            .map(|(name, x)| (name.as_str(), *x)),
                        compiled
                            .dynamic
                            .iter()
                            .map(|(i, rhs, _)| (*i, rhs.as_str())),
                        &reads,
                    )
                });
                compiled.reads = Some(reads);
            }
        }
        Some(compiled)
    }

    pub(crate) fn selected(&self) -> &SpiceLine {
        match &self.body {
            None => &self.line,
            Some(body) => body.full.get_or_init(|| SpiceLine {
                text: fold(body.raw()),
                source: self.line.source.clone(),
            }),
        }
    }

    // A selected declaration may still be a geometry header. Edit a copy
    // of its full body so the original slot remains available for reset.
    pub(super) fn materialize_for_edit<'a>(
        line: &'a SpiceLine,
        cache: &'a CardCache,
    ) -> &'a SpiceLine {
        match cache
            .get(&std::ptr::from_ref(line).addr())
            .and_then(|slot| slot.get())
        {
            Some(Ok(Some(card))) => card.selected(),
            _ => line,
        }
    }

    pub(super) fn slot(line: &SpiceLine, index: &Index) -> (Arc<OnceLock<Parsed>>, bool) {
        let slot = OnceLock::new();
        let mut random = false;
        if let Some(origin) = &line.source {
            if let Some(card) = index.get(&(origin.line, origin.file.clone())) {
                random = card.random;
                // A lexical .func expansion can change the header. Recompute
                // those bounds, keeping the same unexpanded physical body.
                let indexed = if line.text == card.line.text {
                    Some(card.clone())
                } else {
                    Self::parse(line).ok().flatten().map(|mut updated| {
                        updated.body = card.body.clone();
                        Arc::new(updated)
                    })
                };
                if let Some(card) = indexed {
                    let _ = slot.set(Ok(Some(card)));
                }
            }
        }
        (Arc::new(slot), random)
    }
}

// Compile only unambiguous numeric foundry cards. Leave strings, unusual
// syntax and statistical expressions to the original keyed renderer.
struct Compiled {
    card: Arc<zams_solve::ModelCard>,
    dynamic: Vec<(usize, String, Expr)>,
    reads: Option<Vec<String>>,
}

impl Compiled {
    fn new(args: &str) -> Option<Self> {
        let model = FoundryModel::parse_with(args, |s| Expr::parse(s)?.constant_value()).ok()??;
        if model.direct_vbic_level.is_some() {
            // The keyed renderer retains this field until the provider is known.
            return None;
        }
        let mut card = zams_solve::ModelCard {
            model_type: model.descriptor.to_ascii_lowercase(),
            numeric: Vec::with_capacity(model.params.len()),
            strings: Vec::new(),
        };
        let mut dynamic = Vec::new();
        for (name, rhs) in model.params {
            if BIN_BOUNDS.contains(&name.as_str()) {
                continue;
            }
            if !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
                return None;
            }
            if name == "version" {
                card.strings
                    .push((name, zams_solve::ModelToken::lex(&rhs).text().into()));
                continue;
            }
            let Some(ty) =
                zams_solve::ModelSchema::new(&card.model_type, None, None).parameter(&name)
            else {
                // A literal with no lexical reads can travel with a compiled
                // bin. Preserve its spelling until the descriptor is known.
                if zams_solve::expr::numeric_token_len(&rhs) != rhs.len() {
                    return None;
                }
                card.strings.push((name, rhs));
                continue;
            };
            let value = if grouped_operand(&rhs) {
                if ty == zams_osdi::ParamType::Int {
                    return None;
                }
                let expr = Expr::parse(&rhs).ok()?;
                dynamic.push((card.numeric.len(), rhs, expr));
                0.
            } else {
                rhs.parse::<f64>().ok().filter(|x| x.is_finite())?
            };
            card.numeric.push((name, ty.numeric(value)?));
        }
        Some(Self {
            card: Arc::new(card),
            dynamic,
            reads: None,
        })
    }

    fn decode(input: &mut Decoder) -> Option<Self> {
        let mut numeric = Vec::new();
        let mut dynamic = Vec::new();
        let reads = input.model_fields(
            |name, x| numeric.push((name.to_owned(), x)),
            |i, rhs| {
                dynamic.push((i, rhs.to_owned(), Expr::parse(rhs).ok()?));
                Some(())
            },
        )?;
        Some(Self {
            card: Arc::new(zams_solve::ModelCard {
                model_type: "bsim4_ecl".into(),
                numeric,
                strings: Vec::new(),
            }),
            dynamic,
            reads: Some(reads),
        })
    }

    fn bind(&self, env: &ScopedEnv, bound: &mut Bindings) -> Result<Arc<zams_solve::ModelCard>> {
        if self.dynamic.is_empty() {
            return Ok(self.card.clone());
        }
        // Re-evaluate in the declaring scope. The immutable template fixes
        // all field names, ordering and literal values. Only these slots vary.
        let values = self
            .dynamic
            .iter()
            .map(|(_, rhs, expr)| {
                eval_constant(expr.clone(), rhs, &mut |k| lookup(env, k)).map(f64::to_bits)
            })
            .collect::<Result<Vec<_>>>()?;
        let key = (std::ptr::from_ref(self), values);
        Ok(bound
            .entry(key)
            .or_insert_with_key(|(_, values)| {
                let mut card = self.card.as_ref().clone();
                for ((slot, ..), &bits) in self.dynamic.iter().zip(values) {
                    card.numeric[*slot].1 = f64::from_bits(bits);
                }
                Arc::new(card)
            })
            .clone())
    }
}

// Local to one render. All templates remain live in the declaration tables.
type Bindings = HashMap<(*const Compiled, Vec<u64>), Arc<zams_solve::ModelCard>>;

// Foundry bins often contain hundreds of whitespace-separated name = value
// triples. Read just the four bounds without allocating a token vector for
// every unselected model. Fall back to the full grammar on any ambiguity.
fn simple_bounds(params: &str) -> Option<[Option<String>; 4]> {
    let mut fields = params.split_ascii_whitespace();
    let mut bounds = [None, None, None, None];
    while let Some(key) = fields.next() {
        if !key.as_bytes()[0].is_ascii_alphabetic()
            || !key.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
            || fields.next()? != "="
        {
            return None;
        }
        let value = fields.next()?;
        if value.starts_with('{') && grouped_operand(value) {
            if grouped_fields(value, true).ok()?.len() != 1 {
                return None;
            }
        } else if !value
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'.' | b'+' | b'-'))
            || value.ends_with(['+', '-'])
        {
            return None;
        }
        if let Some(i) = BIN_BOUNDS.iter().position(|k| key.eq_ignore_ascii_case(k)) {
            if bounds[i].replace(value.to_owned()).is_some() {
                return None;
            }
        }
    }
    Some(bounds)
}

impl Card {
    fn parse(line: &SpiceLine) -> Result<Option<Self>> {
        let (_, args) = split(&line.text);
        let name = split(args).0;
        let (kind, params) = model_parts(args);
        if ["npn", "pnp", "njf", "pjf", "sw", "csw", "w", "d"]
            .iter()
            .any(|k| kind.eq_ignore_ascii_case(k))
        {
            return Ok(None);
        }
        let bounds = if let Some(bounds) = simple_bounds(params) {
            bounds
        } else {
            let mut bounds = [None, None, None, None];
            visit_model_params(params, |key, expr| {
                if let Some(i) = BIN_BOUNDS.iter().position(|k| key.eq_ignore_ascii_case(k)) {
                    if bounds[i].replace(expr.join(" ")).is_some() {
                        return Err(format!("duplicate {key} on model {name}").into());
                    }
                }
                Ok(())
            })?;
            bounds
        };
        if bounds.iter().all(Option::is_none) {
            return Ok(None);
        }
        let [Some(lmin), Some(lmax), Some(wmin), Some(wmax)] = bounds else {
            return Err(format!("model {name} requires LMIN, LMAX, WMIN and WMAX").into());
        };
        let bounds = [lmin, lmax, wmin, wmax];
        let literals = bounds
            .each_ref()
            .map(|s| Expr::parse(s).and_then(|e| e.constant_value()).ok());
        Ok(Some(Self {
            body: None,
            family: OnceLock::new(),
            random: false,
            validated_header: false,
            line: line.clone(),
            bounds,
            literals,
            level: OnceLock::new(),
            compiled: OnceLock::new(),
        }))
    }
}

pub(super) struct Bin {
    card: Arc<Card>,
    bounds: Bounds,
}

enum Bounds {
    Fixed([f64; 4]),
    Local(usize),
}

#[derive(Default)]
pub(super) struct Table {
    // For a shared all-bin table every model defers routing until selection.
    pub models: ModelIndex,
    // Non-binned declarations also shadow an exact name in an outer scope.
    pub shadows: HashSet<String>,
    pub bins: BTreeMap<String, Bin>,
    dynamic: Vec<String>,
    geometry: OnceLock<Geometry>,
}

struct Declarations {
    wnflag: Option<bool>,
    emitted: OnceCell<std::ops::Range<usize>>,
    functions: Option<Arc<Functions>>,
    scope: Scope,
    table: Arc<Table>,
    local: Vec<[f64; 4]>,
    geometry: OnceLock<Geometry>,
}

impl Declarations {
    fn bounds<'a>(&'a self, bin: &'a Bin) -> &'a [f64; 4] {
        match &bin.bounds {
            Bounds::Fixed(bounds) => bounds,
            Bounds::Local(i) => &self.local[*i],
        }
    }

    fn family(&self, name: &str) -> Option<&Family> {
        if self.table.bins.is_empty() {
            return None;
        }
        // Literal bounds can share an index across every call of a cell.
        // Parameterized bounds belong to the individual declaring scope.
        let index = if self.local.is_empty() {
            &self.table.geometry
        } else {
            &self.geometry
        };
        index
            .get_or_init(|| Geometry::new(self))
            .0
            .get(name)
            .map(Arc::as_ref)
    }
}

// Repeated calls borrow the same body and lexical lookup maps. Only a
// declaration set independent of guard/alter selection can be shared.
pub(super) struct Plan<'a> {
    pub body: Vec<&'a SpiceLine>,
    pub declarations: BTreeMap<String, &'a SpiceLine>,
    table: OnceLock<Option<Arc<Table>>>,
}

impl<'a> Plan<'a> {
    pub fn new(block: &Block<'a>) -> Option<Arc<Self>> {
        if block.bin_cards.is_empty() || !block.changes.is_empty() {
            return None;
        }
        let mut body = Vec::new();
        let mut declarations = BTreeMap::new();
        for &line in &block.lines {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".model") {
                validate_model_name(&mut declarations, line, args).ok()?;
            } else if [".if", ".elseif", ".else", ".endif", ".spectre_card"]
                .iter()
                .any(|k| cmd.eq_ignore_ascii_case(k))
            {
                return None;
            } else {
                body.push(line);
            }
        }
        Some(Arc::new(Self {
            body,
            declarations,
            table: OnceLock::new(),
        }))
    }

    pub fn table(&self, cache: &CardCache) -> Option<&Arc<Table>> {
        self.table
            .get_or_init(|| Table::new(cache, &self.declarations))
            .as_ref()
    }
}

impl Table {
    fn new(cache: &CardCache, declarations: &BTreeMap<String, &SpiceLine>) -> Option<Arc<Self>> {
        // On any ambiguity or error use the ordinary declaration walk,
        // which preserves the original diagnostic order and source spans.
        let mut table = Table::default();
        for (name, &line) in declarations {
            let card = Card::read(cache, line, name).ok()??;
            if !card.validated_header || line.text != card.line.text {
                validate_model(line, split(&line.text).1).ok()?;
            }
            let bounds = if let [Some(a), Some(b), Some(c), Some(d)] = card.literals {
                let bounds = [a, b, c, d];
                validate_bounds(name, bounds).ok()?;
                Bounds::Fixed(bounds)
            } else {
                table.dynamic.push(name.clone());
                Bounds::Local(table.dynamic.len() - 1)
            };
            table.models.insert(name, Model::Native);
            table.bins.insert(name.clone(), Bin { card, bounds });
        }
        Some(Arc::new(table))
    }

    pub fn bind(&self, env: &ScopedEnv, key: DrawKey) -> Result<Vec<[f64; 4]>> {
        self.dynamic
            .iter()
            .map(|name| {
                let bin = &self.bins[name];
                bin.card
                    .bind_bounds(name, env, key.named(name))
                    .map_err(|e| located_at(bin.card.line.source.as_ref(), e).into())
            })
            .collect()
    }
}

#[derive(Default)]
pub(super) struct Bins {
    pub instance_wnflag: bool,
    declarations: BTreeMap<String, Rc<Declarations>>,
    repeated: HashMap<String, String>,
    selected: BTreeMap<String, Arc<Table>>,
}

// A scaled dimension and the same decimal bound can round differently.
// Treat a few rounding units as equality on both sides of a shared edge.
fn at(x: f64, edge: f64) -> bool {
    (x - edge).abs() <= 4. * f64::EPSILON * edge.abs()
}

fn covers(x: f64, lo: f64, hi: f64) -> bool {
    (x >= lo || at(x, lo)) && (x <= hi || at(x, hi))
}

impl Card {
    pub(crate) fn encode(&self, out: &mut Encoder) -> Option<()> {
        let body = self.body.as_ref()?;
        // Record only headers that pass the same validation as Plan::table.
        // Never validate the unselected tail or expose a cold-cache error.
        validate_model(&self.line, split(&self.line.text).1).ok()?;
        out.number(body.range.start);
        out.number(body.range.end);
        out.number(self.random as usize);
        for (expr, literal) in self.bounds.iter().zip(self.literals) {
            out.string(expr);
            out.literal(literal);
        }
        Some(())
    }

    pub(crate) fn decode(
        input: &mut Decoder,
        source: &Arc<String>,
        line: &SpiceLine,
    ) -> Option<Arc<Self>> {
        let range = input.number()?..input.number()?;
        let raw = source.get(range.clone())?;
        let (cmd, args) = split(raw);
        if !cmd.eq_ignore_ascii_case(".model")
            || base(split(args).0).is_none()
            || split(args).0 != split(split(&line.text).1).0
            || duplicate_bound(raw)
        {
            return None;
        }
        let random = input.boolean()?;
        let mut bounds = [const { String::new() }; 4];
        let mut literals = [None; 4];
        for (expr, literal) in bounds.iter_mut().zip(&mut literals) {
            *expr = input.string()?.into();
            *literal = input.literal()?;
        }
        Some(Arc::new(Self {
            line: line.clone(),
            bounds,
            literals,
            random,
            validated_header: true,
            body: Some(Arc::new(LazyBody {
                source: source.clone(),
                range,
                full: OnceLock::new(),
                store: OnceLock::new(),
            })),
            level: OnceLock::new(),
            compiled: OnceLock::new(),
            family: OnceLock::new(),
        }))
    }
}

// Cache both interval permutations for literal families. A scope may combine
// sections or shadow a subset. Geometry::new checks the actual lexical members
// before reusing the bands, and dynamic bounds always use the local values.
pub(crate) fn encode_geometry(index: &Index, out: &mut Encoder) {
    let mut groups = BTreeMap::<String, Vec<_>>::new();
    for (i, card) in index.values().enumerate() {
        if let [Some(a), Some(b), Some(c), Some(d)] = card.literals {
            let name = split(split(&card.line.text).1).0.to_ascii_lowercase();
            if let Some(family) = base(&name) {
                groups
                    .entry(family.into())
                    .or_default()
                    .push((i, name, [a, b, c, d]));
            }
        }
    }
    out.number(groups.len());
    let cards: Vec<_> = index.values().collect();
    for mut group in groups.into_values() {
        group.sort_by(|a, b| a.1.cmp(&b.1));
        out.number(group.len());
        for (i, ..) in &group {
            out.number(*i);
        }
        let members = group.iter().map(|(_, n, b)| (n.clone(), *b)).collect();
        let family = Arc::new(Family::new(members));
        for bands in [&family.lengths, &family.widths] {
            for &i in bands.iter().flat_map(|band| &band.indices) {
                out.number(i);
            }
        }
        for (i, ..) in group {
            let _ = cards[i].family.set(family.clone());
        }
    }
}

pub(crate) fn decode_geometry(index: &Index, input: &mut Decoder) -> Option<()> {
    let cards: Vec<_> = index.values().collect();
    for _ in 0..input.number()? {
        let n = input.number()?;
        if n == 0 || n > cards.len() {
            return None;
        }
        let mut group = Vec::new();
        let mut members = Vec::new();
        for _ in 0..n {
            let card = *cards.get(input.number()?)?;
            let name = split(split(&card.line.text).1).0.to_ascii_lowercase();
            let [Some(a), Some(b), Some(c), Some(d)] = card.literals else {
                return None;
            };
            members.push((name, [a, b, c, d]));
            group.push(card);
        }
        let mut bands = |axis| {
            let mut seen = vec![false; n];
            let mut order = Vec::new();
            for _ in 0..n {
                let i = input.number()?;
                if std::mem::replace(seen.get_mut(i)?, true) {
                    return None;
                }
                order.push(i);
            }
            Some(Band::from_order(&members, axis, order))
        };
        let family = Arc::new(Family {
            lengths: bands(0)?,
            widths: bands(2)?,
            members,
        });
        for card in group {
            card.family.set(family.clone()).ok()?;
        }
    }
    Some(())
}

struct Geometry(HashMap<String, Arc<Family>>);

struct Family {
    // Positions follow the BTreeMap's lexical order, including .10 before .2.
    members: Vec<(String, [f64; 4])>,
    lengths: Vec<Band>,
    widths: Vec<Band>,
}

impl Family {
    fn new(members: Vec<(String, [f64; 4])>) -> Self {
        Self {
            lengths: Band::index(&members, 0, 3),
            widths: Band::index(&members, 2, 1),
            members,
        }
    }
}

impl Geometry {
    fn new(frame: &Declarations) -> Self {
        let mut families = HashMap::<String, Vec<_>>::new();
        for (name, bin) in &frame.table.bins {
            let family = base(name).expect("numbered bin");
            families
                .entry(family.to_owned())
                .or_default()
                .push((name.clone(), *frame.bounds(bin)));
        }
        Self(
            families
                .into_iter()
                .map(|(name, members)| {
                    let cached = frame.table.bins[&members[0].0].card.family.get();
                    let family = cached
                        .filter(|f| f.members == members)
                        .cloned()
                        .unwrap_or_else(|| Arc::new(Family::new(members)));
                    (name, family)
                })
                .collect(),
        )
    }
}

// Group identical intervals into grid rows/columns. The largest opposite
// edge comes first so finding an outer edge needn't visit the whole row.
struct Band {
    lo: f64,
    hi: f64,
    prefix_max: f64,
    indices: Vec<usize>,
}

impl Band {
    fn index(members: &[(String, [f64; 4])], axis: usize, opposite_hi: usize) -> Vec<Self> {
        let mut order: Vec<_> = (0..members.len()).collect();
        order.sort_unstable_by(|&i, &j| {
            let (a, b) = (&members[i].1, &members[j].1);
            a[axis]
                .total_cmp(&b[axis])
                .then_with(|| a[axis + 1].total_cmp(&b[axis + 1]))
                .then_with(|| b[opposite_hi].total_cmp(&a[opposite_hi]))
        });
        Self::from_order(members, axis, order)
    }

    fn from_order(members: &[(String, [f64; 4])], axis: usize, order: Vec<usize>) -> Vec<Self> {
        let mut bands = Vec::<Self>::new();
        let mut prefix_max = f64::NEG_INFINITY;
        for i in order {
            let bounds = members[i].1;
            let (lo, hi) = (bounds[axis], bounds[axis + 1]);
            // Group exactly as total_cmp sorted, even for signed zero.
            if let Some(last) = bands
                .last_mut()
                .filter(|b| b.lo.to_bits() == lo.to_bits() && b.hi.to_bits() == hi.to_bits())
            {
                last.indices.push(i);
            } else {
                prefix_max = prefix_max.max(hi);
                bands.push(Self {
                    lo,
                    hi,
                    prefix_max,
                    indices: vec![i],
                });
            }
        }
        bands
    }

    fn covering(bands: &[Self], x: f64) -> impl Iterator<Item = &Self> {
        let end = bands.partition_point(|b| x >= b.lo || at(x, b.lo));
        // Overlaps and ragged rows mean high edges need not be sorted.
        bands[..end]
            .iter()
            .rev()
            .take_while(move |b| x <= b.prefix_max || at(x, b.prefix_max))
            .filter(move |b| covers(x, b.lo, b.hi))
    }
}

impl Card {
    fn read(cache: &CardCache, line: &SpiceLine, name: &str) -> Result<Option<Arc<Card>>> {
        if base(name).is_none() {
            return Ok(None);
        }
        let parse = || {
            Card::parse(line)
                .map(|c| c.map(Arc::new))
                .map_err(|e| e.to_string())
        };
        Ok(match cache.get(&std::ptr::from_ref(line).addr()) {
            Some(slot) => slot.get_or_init(parse).clone(),
            None => parse(),
        }?)
    }

    fn bind_bounds(&self, name: &str, env: &ScopedEnv, key: DrawKey) -> Result<[f64; 4]> {
        let mut bounds = [0.; 4];
        for (i, field) in BIN_BOUNDS.iter().enumerate() {
            bounds[i] = match self.literals[i] {
                Some(x) => x,
                None => value(
                    zams_solve::ModelToken::lex(&self.bounds[i]).text(),
                    env,
                    key.named(field),
                )?,
            };
        }
        validate_bounds(name, bounds)?;
        Ok(bounds)
    }
}

fn validate_bounds(name: &str, bounds: [f64; 4]) -> Result<()> {
    if !bounds.iter().all(|x| x.is_finite()) || bounds[0] >= bounds[1] || bounds[2] >= bounds[3] {
        return Err(format!(
            "invalid bin bounds on model {name}: expected LMIN < LMAX and WMIN < WMAX"
        )
        .into());
    }
    Ok(())
}

impl Bin {
    pub fn read(
        cache: &CardCache,
        line: &SpiceLine,
        name: &str,
        env: &ScopedEnv,
        key: DrawKey,
    ) -> Result<Option<Bin>> {
        let Some(card) = Card::read(cache, line, name)? else {
            return Ok(None);
        };
        let bounds = Bounds::Fixed(card.bind_bounds(name, env, key)?);
        Ok(Some(Bin { card, bounds }))
    }
}

type Layer<'a> = Option<(&'a str, &'a Declarations)>;

struct VisibleFamily<'a, 's> {
    id: &'a str,
    frame: &'a Declarations,
    family: &'a Family,
    inner: &'s [Layer<'a>],
}

impl VisibleFamily<'_, '_> {
    // Width is needed before selecting a bin. Use per-finger width only
    // when every candidate across the visible lexical scopes is BSIM4.
    fn is_bsim4(families: &[Self], seed: DrawKey) -> Result<bool> {
        let mut found = false;
        for family in families {
            for (i, (name, _)) in family.family.members.iter().enumerate() {
                if family.visible(i) {
                    if !matches!(family.member_level(name, seed)?, Some(14. | 54.)) {
                        return Ok(false);
                    }
                    found = true;
                }
            }
        }
        Ok(found)
    }

    fn member_level(&self, name: &str, seed: DrawKey) -> Result<Option<f64>> {
        let frame = self.frame;
        let card = &frame.table.bins[name].card;
        let (kind, params) = model_parts(split(&card.line.text).1);
        if !kind.eq_ignore_ascii_case("nmos") && !kind.eq_ignore_ascii_case("pmos") {
            return Ok(
                if kind.eq_ignore_ascii_case("bsim4_ecl") || kind.eq_ignore_ascii_case("bsim4") {
                    Some(54.)
                } else if zams_osdi::mos::is_bsim3(kind) {
                    Some(49.)
                } else {
                    None
                },
            );
        }
        // Cache only the expression. Its value belongs to the declaring
        // scope, and the rest of the body need not be bound or expanded.
        let level = if let Some(level) = card.level.get() {
            level
        } else {
            let full;
            let params = match &card.body {
                Some(body) if !has_model_level(params) => {
                    full = fold(body.raw());
                    model_parts(split(&full).1).1
                }
                _ => params,
            };
            let mut level = None;
            visit_model_params(params, |key, rhs| {
                if key.eq_ignore_ascii_case("level") {
                    level = Some(rhs.join(" "));
                }
                Ok(())
            })?;
            card.level.get_or_init(|| level)
        };
        let Some(expr) = level else {
            return Ok(None);
        };
        let expr = match &frame.functions {
            Some(functions) => functions.expression(expr)?,
            None => Cow::Borrowed(expr.as_str()),
        };
        let scope = &frame.scope;
        let level = model_level(name, &expr, &scope.env, seed.named(&scope.path).named(name))?;
        Ok(Some(level))
    }

    fn visible(&self, i: usize) -> bool {
        let key = &self.family.members[i].0;
        !self.inner.iter().flatten().any(|(_, frame)| {
            frame.table.shadows.contains(key) || frame.table.bins.contains_key(key)
        })
    }

    // Query the more finely divided axis first, including when finding
    // the outer edges of a table with many bins along a single axis.
    fn covering(&self, l: f64, w: f64) -> impl Iterator<Item = usize> + '_ {
        let family = self.family;
        let (bands, x, other, y) = if family.lengths.len() > family.widths.len() {
            (&family.lengths, l, 2, w)
        } else {
            (&family.widths, w, 0, l)
        };
        Band::covering(bands, x)
            .flat_map(move |band| {
                band.indices.iter().copied().take_while(move |&i| {
                    let hi = family.members[i].1[other + 1];
                    y <= hi || at(y, hi)
                })
            })
            .filter(move |&i| {
                let lo = family.members[i].1[other];
                (y >= lo || at(y, lo)) && self.visible(i)
            })
    }
}

impl Bins {
    // A deferred include creates a temporary Block. Reuse its table only
    // after checking the full selected set, including physical origins.
    // The first key is just a lookup hint and never determines equality.
    pub fn selected_table(
        &mut self,
        cache: &CardCache,
        declarations: &BTreeMap<String, &SpiceLine>,
    ) -> Option<Arc<Table>> {
        let (first, _) = declarations.first_key_value()?;
        if let Some(table) = self.selected.get(first) {
            if table.bins.len() == declarations.len()
                && table
                    .bins
                    .iter()
                    .zip(declarations)
                    .all(|((k, bin), (name, line))| {
                        let original = &bin.card.line;
                        k == name && original.source == line.source && original.text == line.text
                    })
            {
                return Some(table.clone());
            }
        }
        let table = Table::new(cache, declarations)?;
        self.selected.insert(first.clone(), table.clone());
        Some(table)
    }

    pub fn register(
        &mut self,
        scope: Scope,
        table: Arc<Table>,
        local: Vec<[f64; 4]>,
        functions: Option<Arc<Functions>>,
        wnflag: Option<bool>,
    ) {
        let id = scope.definition;
        // Late binding needs lexical values and temperature, but never the
        // caller's pin maps, overrides or statistical bookkeeping.
        let scope = if table.bins.is_empty() {
            Scope::default()
        } else {
            Scope {
                definition: id.clone(),
                path: scope.path,
                env: scope.env,
                tnom: scope.tnom,
                local_tnom: scope.local_tnom,
                ..Default::default()
            }
        };
        self.declarations.insert(
            id,
            Rc::new(Declarations {
                wnflag,
                emitted: OnceCell::new(),
                functions,
                scope,
                table,
                local,
                geometry: OnceLock::new(),
            }),
        );
    }

    pub fn repeat(&mut self, first: &str, id: String, path: String) {
        if let Some(frame) = self.declarations.get(first) {
            if !frame.table.bins.is_empty() {
                self.repeated.insert(id.clone(), path);
            }
            self.declarations.insert(id, frame.clone());
        }
    }

    // Definitions were emitted under their lexical parent, even for a call from
    // another wrapper. The definition stack therefore matches native lookup.
    fn select<'a>(
        cells: &mut Vec<BinCell>,
        stack: &[Layer<'a>],
        name: &str,
        params: &[(String, String)],
        scale: f64,
        per_finger: bool,
        seed: DrawKey,
    ) -> Result<Option<(&'a str, &'a str)>> {
        let mut families = Vec::new();
        for (depth, &layer) in stack.iter().enumerate().rev() {
            let Some((id, frame)) = layer else { continue };
            let table = &frame.table;
            let bin = table.bins.get_key_value(name);
            // An exact declaration resets the family, including any other
            // numbered cards at this depth. Only deeper families survive.
            if bin.is_some() || table.shadows.contains(name) {
                if families.is_empty() {
                    return Ok(bin.map(|(key, _)| (id, key.as_str())));
                }
                break;
            }
            if let Some(family) = frame.family(name) {
                families.push(VisibleFamily {
                    id,
                    frame,
                    family,
                    inner: &stack[depth + 1..],
                });
            }
        }
        if families.is_empty() {
            return Ok(None);
        }
        let param = |key| {
            params
                .iter()
                .rev()
                .find(|(k, _)| instance::dimension_key(k) == key)
                .map(|(_, v)| v.parse::<f64>())
                .transpose()
        };
        let drawn_l = param("l")?.ok_or_else(|| format!("missing l for bin family {name}"))?;
        let drawn_w = param("w")?.ok_or_else(|| format!("missing w for bin family {name}"))?;
        // ngspice INPgetModBin divides before scaling. Leave total W, NF
        // and the independent parallel multiplier M intact for stamping.
        let nf = param("nf")?.unwrap_or(1.);
        if !nf.is_finite() || nf <= 0. {
            return Err(format!(
                "invalid nf={nf} for bin family {name}: expected a positive finger count"
            )
            .into());
        }
        let mut w = drawn_w;
        let check_fingers = nf != 1. && (per_finger || nf.fract() != 0.);
        if (check_fingers || drawn_l <= 0. || drawn_w <= 0.)
            && VisibleFamily::is_bsim4(&families, seed)?
        {
            if drawn_l <= 0. || drawn_w <= 0. {
                return Err(
                    format!("expected positive L and W for BSIM4 bin family {name}").into(),
                );
            }
            if nf.fract() != 0. {
                return Err(format!("expected integer nf for {name}, got {nf}").into());
            }
            if per_finger {
                w /= nf;
            }
        }
        let l = drawn_l * scale;
        let w = w * scale;
        // A nonzero dimension must not round into a bin starting at zero.
        for (axis, drawn, scaled) in [("l", drawn_l, l), ("w", drawn_w, w)] {
            if !scaled.is_finite() || (drawn != 0. && scaled == 0.) {
                return Err(format!("invalid scaled {axis}={scaled} for bin family {name}").into());
            }
        }
        // A disjoint interval beyond a hole cannot claim this upper edge.
        // Resolve width first so a longer bin ending at this width cannot
        // mask the final length of the bin that starts here.
        let candidates = || {
            families
                .iter()
                .flat_map(|f| f.covering(l, w).map(|i| f.family.members[i].1))
        };
        let wmax = candidates().map(|b| b[3]).fold(f64::NEG_INFINITY, f64::max);
        let width_matches = |wide| !at(w, wide) || wide == wmax;
        let lmax = candidates()
            .filter(|b| width_matches(b[3]))
            .map(|b| b[1])
            .fold(f64::NEG_INFINITY, f64::max);

        // Edges span all visible depths. The deepest matching depth wins.
        for f in &families {
            let family = f.family;
            let mut matches = f.covering(l, w).filter(|&i| {
                let [_, hi, _, wide] = family.members[i].1;
                width_matches(wide) && (!at(l, hi) || hi == lmax)
            });
            let Some(first) = matches.next() else {
                continue;
            };
            let key = |i: usize| family.members[i].0.as_str();
            if let Some(second) = matches.next() {
                // Geometry traversal order must never change the diagnostic.
                let mut overlap = vec![first, second];
                overlap.extend(matches);
                overlap.sort_unstable();
                return Err(format!(
                    "bin overlap for {name} at L={l} W={w}: {} and {}",
                    key(overlap[0]),
                    key(overlap[1])
                )
                .into());
            }
            cells.push(BinCell {
                model: key(first).to_owned(),
                bounds: family.members[first].1,
                length: l,
                width: w,
            });
            return Ok(Some((f.id, key(first))));
        }
        // The indexed lookup found a gap. Only inspect levels for visible
        // candidates near the edges, without evaluating any model payload.
        let gap = || format!("bin gap for {name} at L={l} W={w}");
        let mut nearby = None;
        for f in families {
            for (i, (key, bounds)) in f.family.members.iter().enumerate() {
                if zams_osdi::binning::bsim3_edge_match(*bounds, l, w)
                    && f.visible(i)
                    && matches!(f.member_level(key, seed)?, Some(8. | 49. | 53.))
                {
                    if nearby.is_some() {
                        return Err(gap().into());
                    }
                    nearby = Some((f.id, key, *bounds));
                }
            }
        }
        let (id, key, bounds) = nearby.ok_or_else(gap)?;
        cells.push(BinCell {
            model: key.clone(),
            bounds,
            length: l,
            width: w,
        });
        Ok(Some((id, key)))
    }

    pub fn render(self, lines: &mut Vec<SpiceLine>, data: &mut Expansion<'_>) -> Result<()> {
        let scale = data.scale.unwrap_or(1.);
        let seed = data.seed;
        let reference = data.reference;
        let router = &mut data.router;
        let mut cache = data.model_cache.as_mut();
        if !self.instance_wnflag && self.declarations.values().all(|d| d.table.bins.is_empty()) {
            return Ok(());
        }
        let layer = |id: &str| {
            self.declarations
                .get_key_value(id)
                .map(|(id, f)| (id.as_str(), f.as_ref()))
        };
        let mut stack = vec![layer("")];
        let mut selected = BTreeMap::<&str, BTreeSet<&str>>::new();
        for line in lines.iter_mut() {
            let (cmd, args) = split(&line.text);
            match cmd {
                ".subckt" => stack.push(layer(split(args).0)),
                ".ends" => {
                    stack.pop();
                }
                _ if cmd.starts_with(['m', 'n']) => {
                    let (mut pos, params) = instance::device_header(args)?;
                    let model = pos.last_mut().ok_or("missing MOS model")?;
                    let mut flag = None;
                    for (_, value) in params.iter().filter(|(k, _)| k == "wnflag") {
                        flag = Some(
                            binary_flag(value.parse()?)
                                .map_err(|e| located(line, format!("wnflag: {e}")))?,
                        );
                    }
                    let mut rewrite = flag.is_some();
                    let flag =
                        flag.or_else(|| stack.iter().rev().flatten().find_map(|(_, f)| f.wnflag));
                    let select = |cells: &mut Vec<BinCell>, per_finger| {
                        Self::select(
                            cells,
                            &stack,
                            model,
                            &params,
                            if cmd.starts_with('m') { scale } else { 1. },
                            per_finger,
                            seed,
                        )
                    };
                    if let Some((id, bin)) =
                        select(&mut router.selected_cells, flag.unwrap_or(true))
                            .map_err(|e| located(line, e))?
                    {
                        // The reference deck contains just the chosen card.
                        // Check ngspice's default before pinning its instance.
                        if data.ngspice
                            && flag.is_none()
                            && model != bin
                            && params.iter().any(|(k, _)| k == "nf")
                        {
                            let total = select(&mut Vec::new(), false).map_err(|e| {
                                located(
                                    line,
                                    format!("{cmd}: ngspice-47 uses total W (wnflag=0): {e}"),
                                )
                            })?;
                            if total != Some((id, bin)) {
                                let other = total.map_or(model.as_str(), |(_, name)| name);
                                return Err(located(line, format!(
                                    "{cmd}: BSIM4 bin mismatch: Zams selects {bin} by W/NF, ngspice-47 selects {other} by W. Set .option wnflag=1 or wnflag=0 explicitly"
                                )).into());
                            }
                        }
                        selected.entry(id).or_default().insert(bin);
                        if model != bin {
                            *model = bin.into();
                            rewrite = true;
                        }
                    }
                    if rewrite {
                        let mut text = format!("{cmd} {}", pos.join(" "));
                        for (k, v) in params {
                            if k != "wnflag" {
                                write!(text, " {k}={v}")?;
                            }
                        }
                        line.text = text;
                    }
                }
                _ => (),
            }
        }

        let mut bound = Bindings::new();
        let mut emit = |id: &str, out: &mut Vec<SpiceLine>| -> Result<()> {
            let Some(names) = selected.remove(id) else {
                return Ok(());
            };
            let frame = &self.declarations[id];
            // Repeated leaf wrappers have identical rendered dimensions,
            // lexical families and scale. The first occurrence precedes all
            // its copies in the declaring frame's output.
            if let Some(range) = frame.emitted.get() {
                router.repeat_models(
                    cache.as_deref_mut(),
                    &frame.scope.definition,
                    &frame.scope.path,
                    id,
                    &self.repeated[id],
                    &out[range.clone()],
                );
                out.extend_from_within(range.clone());
                return Ok(());
            }
            let start = out.len();
            for name in names {
                #[cfg(test)]
                {
                    router.bin_bindings += 1;
                }
                let bin = &frame.table.bins[name];
                if frame.scope.local_tnom {
                    router
                        .probe_tnom
                        .insert(frame.scope.name(name), frame.scope.tnom);
                }
                let bounds = *frame.bounds(bin);
                let functions = frame.functions.as_ref().filter(|_| bin.card.body.is_some());
                let compiled = if reference || functions.is_some() {
                    None
                } else {
                    bin.card
                        .compiled
                        .get_or_init(|| bin.card.compile())
                        .as_ref()
                };
                // Cached dependencies let record() use just the original
                // header for the model type. Rewritten cards need the body.
                let reads = compiled.and_then(|c| c.reads.as_deref());
                let mut line = if reads.is_some() {
                    &bin.card.line
                } else {
                    bin.card.selected()
                };
                let mut expanded;
                if let Some(functions) = functions {
                    expanded = line.clone();
                    functions.lines(std::slice::from_mut(&mut expanded))?;
                    line = &expanded;
                }
                if compiled.is_none() && bin.card.body.is_some() {
                    validate_model(line, split(&line.text).1)?;
                }
                if !id.is_empty() {
                    if let Some(cache) = &mut cache {
                        cache.record(id, &frame.scope, name, &line.text, false, reads);
                    }
                }
                let key = seed.named(&frame.scope.path).named(name);
                if let Some(compiled) = compiled {
                    let card = compiled
                        .bind(&frame.scope.env, &mut bound)
                        .map_err(|e| located_at(line.source.as_ref(), e))?;
                    let mut text = format!(".model {name} {}", card.model_type);
                    let mut fields = Env::new();
                    for (field, x) in BIN_BOUNDS.into_iter().zip(bounds) {
                        write!(text, " {field}={x:e}")?;
                        fields.insert(field.into(), x);
                    }
                    let qualified = frame.scope.name(name);
                    router.compiled.insert(qualified.clone(), card);
                    router.cards.insert(
                        qualified,
                        RoutedCard {
                            source: line.source.clone(),
                            bounds: fields,
                            direct_vbic_level: None,
                            requires_descriptor: true,
                        },
                    );
                    out.push(SpiceLine {
                        text,
                        source: line.source.clone(),
                    });
                    continue;
                }
                let mut body = || -> Result<String> {
                    if !reference {
                        if let Some(model) =
                            FoundryModel::parse(split(&line.text).1, &frame.scope.env, key)?
                        {
                            return router.model(name, &model, &frame.scope, key, line);
                        }
                        // The solver consumes these fields for bin selection even
                        // when the card names its OSDI descriptor directly.
                        let bounds = BIN_BOUNDS
                            .into_iter()
                            .map(String::from)
                            .zip(bounds)
                            .collect();
                        router.cards.insert(
                            frame.scope.name(name),
                            RoutedCard {
                                source: line.source.clone(),
                                bounds,
                                direct_vbic_level: None,
                                requires_descriptor: false,
                            },
                        );
                    }
                    native_model(line, &frame.scope.env, key, None)
                };
                out.push(SpiceLine {
                    text: body().map_err(|e| located(line, e))?,
                    source: line.source.clone(),
                });
            }
            frame.emitted.set(start..out.len()).unwrap();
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

#[cfg(test)]
mod tests {
    use super::*;

    fn binned_hierarchy(count: usize, bins: usize) -> Cards {
        let mut src = String::from(
            ".param shift=99
.subckt bank p bias=1
.param shift={bias+1}
.subckt cell d size=1
.param threshold={shift/10}
",
        );
        for i in 0..bins {
            write!(
                src,
                ".model nch.{i} nmos level=54 version=4.5.0 lmin=0 lmax=2u \
                wmin={i}u wmax={}u vth0={{threshold+{i}}}",
                i + 1
            )
            .unwrap();
            for k in 0..48 {
                write!(src, " a{k}={k}").unwrap();
            }
            src.push('\n');
        }
        src.push_str(
            "M1 d d 0 0 nch l=1u w={size*1u}
M2 d d 0 0 nch l=1u w=.5u
.ends
Xleft p cell size=1
Xright p cell size=2
.ends\n",
        );
        for i in 0..count {
            writeln!(src, "X{i} p{i} bank bias={}", i % 2).unwrap();
        }
        cards(&src)
    }

    fn cards(src: &str) -> Cards {
        Cards {
            lines: src
                .lines()
                .map(|text| SpiceLine {
                    text: text.into(),
                    source: None,
                })
                .collect(),
            ..Default::default()
        }
    }

    #[test]
    fn thousand_mos_instances_share_the_pdk_parameter_table() -> Result<()> {
        let mut src = String::new();
        for i in 0..1024 {
            writeln!(src, ".param pdk{i}={i}")?;
        }
        src.push_str(
            ".subckt cell d trim=0
.param threshold={pdk1023/4096+trim}
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u vth0={threshold}
M1 d d 0 0 nch l=1u w=1u
.ends\n",
        );
        for i in 0..1000 {
            writeln!(src, "X{i} d{i} cell trim={}", i % 3)?;
        }
        let input = cards(&src);
        // Inspect the live scopes before deferred selection releases them.
        // Every instance should point to the very same inherited coefficient.
        {
            let root = Block::read(&mut input.lines.iter(), None)?;
            let mut expansion = Expansion::default();
            expansion.render_point(&root, &Env::new(), None, false, &mut Vec::new())?;
            let frames = &expansion.bins.declarations;
            assert_eq!(frames.len(), 1000);
            let mut coefficients = frames.values().map(|f| f.scope.env.get("pdk1023").unwrap());
            let first = coefficients.next().unwrap();
            assert!(coefficients.all(|value| std::ptr::eq(value, first)));
        }
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        assert_eq!(deck.elements().len(), 1000);
        for (i, device) in deck.elements().iter().enumerate() {
            assert_eq!(device.name, format!("x{i}.m1"));
            let model = &deck.models[&device.args[0]];
            let (_, threshold) = model.numeric.iter().find(|(k, _)| k == "vth0").unwrap();
            let expected = 1023. / 4096. + (i % 3) as f64;
            assert_eq!(threshold.to_bits(), expected.to_bits());
        }
        Ok(())
    }

    #[test]
    fn large_binned_hierarchy() -> Result<()> {
        let src = binned_hierarchy(1024, 192);
        let start = std::time::Instant::now();
        let deck = Template::new(&src, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        eprintln!("elaboration {:?}", start.elapsed());
        assert_eq!(deck.elements().len(), 4096);
        assert_eq!(deck.models.len(), 6);
        for (i, device) in deck.elements().iter().enumerate() {
            let bank = i / 4;
            let cell = ["xleft", "xright"][i / 2 % 2];
            let bin = [1, 0, 2, 0][i % 4];
            assert_eq!(device.name, format!("x{bank}.{cell}.m{}", i % 2 + 1));
            assert_eq!(
                device.nodes,
                [
                    format!("p{bank}"),
                    format!("p{bank}"),
                    "0".into(),
                    "0".into()
                ]
            );
            assert_eq!(
                device.args[0],
                format!("__zams_mcache_{}", 3 * (bank % 2) + bin + 1)
            );
            let card = &deck.models[&device.args[0]];
            let threshold = [0.1, 0.2][bank % 2] + bin as f64;
            assert!(card.numeric.contains(&("vth0".into(), threshold)));
        }
        Ok(())
    }

    #[test]
    fn repeated_cells_share_tables_and_only_bind_selected_payloads() -> Result<()> {
        let input = binned_hierarchy(32, 96);
        let root = Block::read(&mut input.lines.iter(), None)?;
        let cell = &root.children["bank"].children["cell"];
        let plan = cell.bin_plan.as_ref().unwrap();
        assert_eq!(plan.body.len(), 2);
        assert!(plan
            .body
            .iter()
            .zip(&cell.lines[96..])
            .all(|(a, b)| std::ptr::eq(*a, *b)));

        let mut expansion = Expansion::default();
        let mut lines = Vec::new();
        expansion.render_point(&root, &Env::new(), None, false, &mut lines)?;
        let table = plan.table(&cell.bin_cards).unwrap();
        let frames = &expansion.bins.declarations;
        assert_eq!(frames.len(), 64);
        assert!(frames
            .values()
            .all(|f| Arc::ptr_eq(&f.table, table) && f.local.is_empty()));
        assert!(expansion
            .model_cache
            .as_ref()
            .unwrap()
            .definitions
            .is_empty());

        expansion.finish_bins(&mut lines)?;
        assert_eq!(
            table
                .bins
                .values()
                .filter(|b| b.card.compiled.get().is_some())
                .count(),
            3
        );
        let cards = &expansion.router.compiled;
        // Count live allocations before hoisting can hide per-instance copies.
        assert_eq!(cards.len(), 128);
        assert_eq!(
            cards
                .values()
                .map(Arc::as_ptr)
                .collect::<BTreeSet<_>>()
                .len(),
            6
        );
        let definitions = expansion.model_cache.unwrap().definitions;
        assert_eq!(definitions.len(), 64);
        assert!(definitions.values().all(|m| m.len() == 2));
        Ok(())
    }

    fn output(input: &Cards) -> Result<(Vec<String>, String, String)> {
        let template = Template::new(input, 0)?;
        let reference = template.reference_lines(0, input, &mut BTreeSet::new())?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        Ok((
            reference.iter().map(|l| l.text.clone()).collect(),
            format!("{:?}", deck.elements()),
            format!("{:?}", deck.models),
        ))
    }

    #[test]
    fn bsim3_scaled_edge_matches_agree_with_solver() -> Result<()> {
        let second =
            ".model p.1 pmos level=49 version=3.2 lmin=151n lmax=152n wmin=139.5n wmax=140.5n";
        for (level, l, w, extra, expected) in [
            (49, ".1507", ".1391", "", Some("p%2e0")),
            (49, ".1490", ".1410", "", Some("p%2e0")),
            (49, ".1516", ".1400", "", None),
            (49, ".1500", ".1384", "", None),
            (54, ".1507", ".1400", "", None),
            // Ambiguous near matches cannot fill a gap or displace an exact match.
            (49, ".1507", ".1400", second, None),
            (49, ".1511", ".1400", second, Some("p%2e1")),
        ] {
            let src = format!(
                ".option scale=1u
.model p.0 pmos level={level} version=3.2 lmin=149.5n lmax=150.5n wmin=139.5n wmax=140.5n
{extra}
M1 d g s b p l={l} w={w}"
            );
            let solver = zams_solve::parse_spice_str(&format!("edge\n{src}"), None);
            let cli = Template::new(&cards(&src), 0)?
                .elaborate(0, &mut BTreeSet::new())
                .map(|pair| pair.0);
            for result in [
                solver.map_err(|e| e.to_string()),
                cli.map_err(|e| e.to_string()),
            ] {
                match (result, expected) {
                    (Ok(deck), Some(model)) => assert_eq!(deck.elements()[0].args[0], model),
                    (Err(e), None) => assert!(e.contains("bin gap"), "{e}"),
                    (Err(e), Some(_)) => panic!("unexpected bin error for L={l} W={w}: {e}"),
                    (Ok(_), None) => panic!("expected bin gap for level={level} L={l} W={w}"),
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bin_finger_count_must_be_positive_even_for_total_width_lookup() -> Result<()> {
        for (level, nf, flag) in [(1, 0, 1), (72, -1, 1), (54, 0, 0)] {
            let input = cards(&format!(
                ".model nch.1 nmos level={level} lmin=0 lmax=2 wmin=0 wmax=5
M1 d g 0 0 nch w=4 l=1 nf={nf} wnflag={flag}"
            ));
            let err = Template::new(&input, 0)?
                .elaborate(0, &mut BTreeSet::new())
                .err()
                .ok_or("accepted invalid finger count")?;
            assert!(
                err.to_string().contains("expected a positive finger count"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn multifinger_selection_matches_solver_with_lexical_width_flags() -> Result<()> {
        let src = ".model nch.1 nmos level=54 lmin=0 lmax=2 wmin=0 wmax=2
.model nch.2 nmos level=54 lmin=0 lmax=2 wmin=2 wmax=5
.option wnflag=1
.subckt sibling d
M1 d d 0 0 nch w=4 l=1 nf=4
.ends
.subckt parent d fingers=4
.option wnflag=0
.subckt nested d
M2 d d 0 0 nch w=4 l=1 nf={fingers}
M3 d d 0 0 nch w=4 l=1 nf={fingers} m=3 wnflag=1
.ends
Xn d nested
Xs d sibling
.ends
Xp d parent";
        let solver = zams_solve::parse_spice_str(&format!("multifinger\n{src}"), None)?;
        let cli = Template::new(&cards(src), 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let bins = |deck: &zams_solve::SpiceDeck| {
            deck.elements()
                .iter()
                .map(|e| e.args[0].clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(bins(&solver), ["nch%2e2", "nch%2e1", "nch%2e1"]);
        assert_eq!(bins(&cli), bins(&solver));
        Ok(())
    }

    #[test]
    fn finger_width_only_affects_bsim4_family_lookup() -> Result<()> {
        for (kind, bin) in [
            ("pmos level={7*2}", "nch%2e1"),
            ("bsim4_ecl", "nch%2e1"),
            ("__cli_nmos1", "nch%2e2"),
            ("nmos level=1", "nch%2e2"),
            ("nmos level=72", "nch%2e2"),
        ] {
            let input = cards(&format!(
                ".model nch.1 {kind} lmin=0 lmax=2 wmin=0 wmax=2
.model nch.2 {kind} lmin=0 lmax=2 wmin=2 wmax=5
M1 d g 0 0 nch w=4 l=1 nf=4 m=3 wnflag=1
M2 d g 0 0 nch w=4 l=1 nf=4
M3 d g 0 0 nch.2 w=4 l=1 nf=4 wnflag=1
.option wnflag=0"
            ));
            let deck = Template::new(&input, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            let devices = deck.elements();
            assert_eq!(devices[0].args[0], bin, "{kind}");
            assert_eq!(devices[1].args[0], "nch%2e2");
            assert_eq!(devices[2].args[0], "nch%2e2");
            for device in devices {
                let params: Env = device.args[1..]
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .map(|[key, x]| (key.clone(), x.parse().unwrap()))
                    .collect();
                assert_eq!((params["w"], params["nf"]), (4., 4.));
                assert!(!params.contains_key("wnflag"));
            }
        }
        Ok(())
    }

    #[test]
    fn finger_width_requires_all_visible_bins_to_be_bsim4() -> Result<()> {
        let input = cards(
            ".model nch.1 nmos level=54 lmin=0 lmax=2 wmin=0 wmax=2
.model nch.2 nmos level=1 lmin=0 lmax=2 wmin=2 wmax=5
Mtop d g 0 0 nch w=4 l=1 nf=4 wnflag=1
.subckt mixed d
.model nch.1 bsim4_ecl lmin=0 lmax=2 wmin=0 wmax=2
M1 d g 0 0 nch w=4 l=1 nf=4 wnflag=1
.ends
.subckt uniform d
.model nch.2 nmos level=14 lmin=0 lmax=2 wmin=2 wmax=5
M2 d g 0 0 nch w=4 l=1 nf=4 wnflag=1
.ends
X1 d mixed
X2 d uniform",
        );
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let bins: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
        assert_eq!(bins, ["nch%2e2", "nch%2e2", "nch%2e1"]);
        Ok(())
    }

    #[test]
    fn wnflag_follows_the_declaring_scope_even_without_local_models() -> Result<()> {
        let input = cards(
            ".model nch.1 nmos level=54 lmin=0 lmax=2 wmin=0 wmax=2
.model nch.2 nmos level=54 lmin=0 lmax=2 wmin=2 wmax=5
.subckt sibling d
M1 d d 0 0 nch w=4 l=1 nf=4
.ends
.subckt child d
.subckt nested d
M2 d d 0 0 nch w=4 l=1 nf=4
.ends
M3 d d 0 0 nch w=4 l=1 nf=4
M4 d d 0 0 nch w=4 l=1 nf=4 wnflag=1
Xn d nested
Xs d sibling
.options wnflag=0
.ends
Xc d child
Xs d sibling
M5 d d 0 0 nch w=4 l=1 nf=4",
        );
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let bins: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
        let finger = "nch%2e1";
        let total = "nch%2e2";
        assert_eq!(bins, [total, finger, total, finger, finger, finger]);
        Ok(())
    }

    #[test]
    fn indexed_lexical_calls_match_unique_masters_and_diode_geometry() -> Result<()> {
        let src = ".model J.7 d(level=3 js=1p xw=1)
.subckt Leaf p
Droot p 0 j.7 w=1 l=2
.ends
.subckt Bank p
.model J.7 d(level=3 js=2p xw=2)
.subckt Caller p
.model j.7 d(level=3 js=3p xw=3)
Xz p LEAF
Xa p leAf
Dcaller p 0 J.7 w=1 l=2
.ends
.subckt leaf p
Dlocal p 0 J.7 w=1 l=2
.ends
.subckt LEAF p
Rwrong p 0 99
.ends
Xnested p caller
.ends
Xb b BANK
Xtop t lEaf
Xa a bank";
        // The caller's private diode must not leak into its sibling.
        let unique = src
            .replace("p LEAF", "p bank_leaf")
            .replace("p leAf", "p bank_leaf")
            .replace(".subckt leaf p", ".subckt bank_leaf p")
            .replace(".subckt LEAF p\nRwrong p 0 99\n.ends\n", "");
        let expected = output(&cards(&unique))?;
        assert_eq!(output(&cards(src))?, expected);
        let deck = Template::new(&cards(src), 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let areas: Vec<_> = deck.elements().iter().map(|e| e.args[2].as_str()).collect();
        assert_eq!(areas, ["12", "12", "20", "6", "12", "12", "20"]);
        Ok(())
    }

    #[test]
    fn indexed_dense_grid_matches_explicit_cards_in_netlist_order() -> Result<()> {
        let mut src = String::new();
        let mut explicit = String::new();
        for i in (0..256).rev() {
            let (l, w) = (i / 16, i % 16);
            writeln!(
                src,
                ".model Core.FET.{i} mos4 lmin={l} lmax={} wmin={w} wmax={} marker={i}",
                l + 1,
                w + 1
            )?;
        }
        explicit.push_str(&src);
        for n in 0..256 {
            let i = n * 73 % 256;
            let (l, w) = (i / 16, i % 16);
            let l = if l == 15 { 16 } else { l };
            let w = if w == 15 { 16 } else { w };
            writeln!(src, "M{n} a g 0 0 CORE.fet length {l} width={w}")?;
            writeln!(explicit, "M{n} a g 0 0 core.FET.{i} length {l} width={w}")?;
        }
        assert_eq!(output(&cards(&src))?, output(&cards(&explicit))?);
        Ok(())
    }

    #[test]
    fn indexed_upper_edges_before_holes_belong_to_the_ending_bin() -> Result<()> {
        let bins = ".model nx.1 nmos level=54 lmin=0.1u lmax=0.2u wmin=0.5u wmax=1u
.model nx.2 nmos level=54 lmin=1u lmax=10u wmin=0.5u wmax=1u
.model nx.3 nmos level=54 lmin=0.1u lmax=0.2u wmin=5u wmax=10u";
        for dims in ["l=0.2u w=0.8u", "l=0.15u w=1u", "l=0.2u w=1u"] {
            let src = format!("{bins}\nM1 d g 0 0 nx {dims}");
            let explicit = src.replace("0 nx ", "0 nx.1 ");
            assert_eq!(output(&cards(&src))?, output(&cards(&explicit))?);
        }
        for dims in ["l=0.200001u w=1u", "l=0.2u w=1.00001u"] {
            let src = format!("{bins}\nM1 d g 0 0 nx {dims}");
            let err = output(&cards(&src)).unwrap_err();
            assert!(err.to_string().contains("bin gap for nx"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn indexed_outer_edges_exclude_shadowed_members_on_both_axes() -> Result<()> {
        let src = ".model F.0 mos4 lmin=0 lmax=1 wmin=0 wmax=1
.model F.1 mos4 lmin=0 lmax=1 wmin=1 wmax=2
.model F.2 mos4 lmin=1 lmax=2 wmin=0 wmax=1
.subckt cell p
.model f.1 d
.model f.2 mos4 lmin=2 lmax=3 wmin=2 wmax=3
Medge p p 0 0 F l=1 w=1
Mlocal p p 0 0 F l=2 w=2
.ends
X1 a cell
Mwide d g 0 0 F l=.5 w=1
Mlong d g 0 0 F l=1 w=.5";
        let explicit = src
            .replace("F l=1 w=1", "f.0 l=1 w=1")
            .replace("F l=2 w=2", "f.2 l=2 w=2")
            .replace("F l=.5 w=1", "f.1 l=.5 w=1")
            .replace("F l=1 w=.5", "f.2 l=1 w=.5");
        assert_eq!(output(&cards(src))?, output(&cards(&explicit))?);
        Ok(())
    }

    #[test]
    fn indexed_overlap_reports_deepest_pair_in_lexical_key_order() {
        let input = cards(
            ".model f.0 mos4 lmin=0 lmax=3 wmin=0 wmax=3
.subckt cell p
.model f.9 mos4 lmin=0 lmax=2 wmin=0 wmax=2
.model f.2 mos4 lmin=0 lmax=3 wmin=0 wmax=3
.model f.10 mos4 lmin=1 lmax=4 wmin=1 wmax=4
M1 p p 0 0 F l=1 w=1
.ends
X1 a cell",
        );
        let error = output(&input).unwrap_err().to_string();
        assert!(
            error.contains("bin overlap for f at L=1 W=1: f.10 and f.2"),
            "{error}"
        );
    }

    #[test]
    fn scoped_bin_bounds_match_explicit_selection_in_netlist_order() -> Result<()> {
        fn scoped(explicit: bool) -> Result<(Vec<String>, String, String)> {
            // A 1u instance sits on the shared edge in one scope and
            // strictly inside the first bin in the other.
            let device = if explicit {
                ".if edge > 1u
M1 d d 0 0 nch.0 l=1u w=1u
.else
M1 d d 0 0 nch.1 l=1u w=1u
.endif"
            } else {
                "M1 d d 0 0 nch l=1u w=1u"
            };
            let input = cards(&format!(
                ".param edge=42
.subckt bank p width=1
.param edge={{width*1u}}
.subckt cell d
.model nch.0 nmos level=54 lmin=0 lmax=2u wmin=0 wmax={{edge}} vth0={{width/10}}
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin={{edge}} wmax=3u vth0={{width/5}}
{device}
M2 d d 0 0 nch l=1u w=.5u
.ends
Xleft p cell
Xright p cell
.ends
X1 a bank width=1
X2 b bank width=2
X3 c bank width=1"
            ));
            output(&input)
        }
        assert_eq!(scoped(false)?, scoped(true)?);
        Ok(())
    }

    #[test]
    fn bin_cache_rebinds_bounds_and_coefficients_and_reselects_geometry() -> Result<()> {
        let source = ".param z=agauss(0,1,1)
.model dut.1 nmos level=54 version=4.5.0 lmin=0 lmax=2u wmin=0 wmax={2u+z*1n} vth0={0.4+z*0.01}
.model dut.2 nmos level=54 lmin=0 lmax=2u wmin={2u+z*1n} wmax=4u vth0={0.6+z*0.01}
M1 d g 0 0 dut l=1u w=2u";
        let cards = cards(source);
        let template = Template::new(&cards, 42)?;
        let mut seen = BTreeSet::new();
        for run in 0..32 {
            let deck = template.elaborate_run(0, run, &mut BTreeSet::new())?.0;
            let z = deck.parameters["z"];
            let index = if z >= 0. { 1 } else { 2 };
            seen.insert(index);
            let line = &cards.lines[index];
            let args = split(&line.text).1;
            let scope = Scope {
                env: ScopedEnv::from(&deck.parameters),
                ..Default::default()
            };
            let key = template.draw_key(run);
            let model = FoundryModel::parse(args, &scope.env, key)?.unwrap();
            let text = ModelRouter::default().model(split(args).0, &model, &scope, key, line)?;
            let cold = parse_spice_lines(vec![SpiceLine { text, source: None }])?;
            let name = &deck.elements()[0].args[0];
            let got = &deck.models[name];
            let expected = &cold.models[name];
            assert_eq!(got.model_type, expected.model_type);
            assert_eq!(got.strings, expected.strings);
            assert_eq!(got.numeric, expected.numeric);
        }
        assert_eq!(seen.len(), 2);
        let Body::Specialized { root, .. } = &template.body else {
            unreachable!()
        };
        assert_eq!(root.bin_cards.len(), 2);
        for slot in root.bin_cards.values() {
            let card = slot.get().unwrap().as_ref().unwrap().as_ref().unwrap();
            assert!(matches!(card.compiled.get(), Some(Some(_))));
        }
        Ok(())
    }

    #[test]
    fn indexed_statistics_follow_logical_cards() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("bins.sp");
        for name in ["aGaUsS", "gauss", "aunif", "UNIF", "my_agauss"] {
            std::fs::write(
                &path,
                format!(
                    "bins
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u
+ vth0={{{name} ; trailing comment
* agauss(.4,.01,1)
+ (.4,.01,1)}}"
                ),
            )?;
            let cards = Cards::load(&path)?;
            assert_eq!(cards.preloaded.bins.len(), 1);
            assert_eq!(cards.has_spice_draws(), name != "my_agauss", "{name}");
        }
        Ok(())
    }

    #[test]
    fn physical_bin_tails_expand_only_after_selection_in_the_declaring_scope() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("test.sp");
        std::fs::write(
            &deck,
            "bins
.func adjust(x) {x + .125}
.param delta=.25
.model nch.1 nmos(level=54 lmin=0 lmax=2u
* comment
+ WMIN=0 WMAX={1u + 1u}  ; last bound
+ vth0={adjust(delta)})
.model nch.2 nmos level=54 lmin=0 lmax=2u wmin=2u wmax=4u vth0={adjust(1,2)}
M1 d g 0 0 nch l=1u w=1u",
        )?;
        let cards = Cards::load(&deck)?;
        let bodies: Vec<_> = cards
            .preloaded
            .bins
            .values()
            .map(|bin| bin.body.as_ref().unwrap())
            .collect();
        assert_eq!(bodies.len(), 2);
        assert!(bodies.iter().all(|b| b.full.get().is_none()));
        let deck = Template::new(&cards, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let model = &deck.models[&deck.elements()[0].args[0]];
        assert!(model.numeric.contains(&("vth0".into(), 0.375)));
        assert!(bodies[0].full.get().is_some());
        assert!(bodies[1].full.get().is_none());
        Ok(())
    }

    #[test]
    fn compiled_bins_require_a_single_complete_group() {
        let compile = |rhs: &str| Compiled::new(&format!("nch.1 nmos level=54 vth0={rhs}"));
        assert!(compile("{k+1}").is_some());
        for rhs in ["{k}^2", "{k}^{2}", "{k}+{k}", "'k'+'k'"] {
            assert!(compile(rhs).is_none(), "{rhs}");
        }
    }

    #[test]
    fn fast_bin_bounds_agree_with_grouped_parameters() -> Result<()> {
        let simple = "level = 54 LMIN = 1e-7 lmax = 1u wmin = {2*width} wmax = 10u";
        assert!(simple_bounds(simple).is_some());
        let grouped = simple.replace(" = ", "=");
        assert!(simple_bounds(&grouped).is_none());
        let parse = |s: &str| {
            Card::parse(&SpiceLine {
                text: format!(".model dut.1 nmos {s}"),
                source: None,
            })
        };
        assert_eq!(
            parse(simple)?.unwrap().bounds,
            parse(&grouped)?.unwrap().bounds
        );
        assert!(parse(&format!("{simple} lmin = 0")).is_err());
        assert!(parse(&format!("{simple} vth0 = {{(1}}")).is_err());
        Ok(())
    }
}
