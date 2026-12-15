//! Select MOS model bodies using final device geometry and lexical visibility.
use super::*;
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

pub(super) struct Card {
    line: SpiceLine,
    bounds: [String; 4],
    literals: [Option<f64>; 4],
    compiled: OnceLock<Option<Compiled>>,
}

// Compile only unambiguous numeric foundry cards. Leave strings, unusual
// syntax and statistical expressions to the original keyed renderer.
struct Compiled {
    card: Arc<zams_solve::ModelCard>,
    dynamic: Vec<(usize, String, Expr)>,
}

impl Compiled {
    fn new(args: &str) -> Option<Self> {
        let model = FoundryModel::parse_with(args, |s| Expr::parse(s)?.constant_value()).ok()??;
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
            if name == "version"
                && rhs.matches('.').count() > 1
                && rhs.bytes().all(|b| b.is_ascii_digit() || b == b'.')
            {
                card.strings.push((name, rhs));
                continue;
            }
            let value = if rhs.starts_with('{') && rhs.ends_with('}') {
                let expr = Expr::parse(&rhs).ok()?;
                dynamic.push((card.numeric.len(), rhs, expr));
                0.
            } else {
                rhs.parse::<f64>().ok().filter(|x| x.is_finite())?
            };
            card.numeric.push((name, value));
        }
        Some(Self {
            card: Arc::new(card),
            dynamic,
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
        if value.starts_with('{') && value.ends_with('}') {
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
        if ["npn", "pnp", "sw", "csw", "w", "d"]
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
            line: line.clone(),
            bounds,
            literals,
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
        index.get_or_init(|| Geometry::new(self)).0.get(name)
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
                declare_model(&mut declarations, line, args).ok()?;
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
    declarations: BTreeMap<String, Declarations>,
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

struct Geometry(HashMap<String, Family>);

#[derive(Default)]
struct Family {
    // Positions follow the BTreeMap's lexical order, including .10 before .2.
    members: Vec<(String, [f64; 4])>,
    lengths: Vec<Band>,
    widths: Vec<Band>,
}

impl Geometry {
    fn new(frame: &Declarations) -> Self {
        let mut families = HashMap::<String, Family>::new();
        for (name, bin) in &frame.table.bins {
            let family = base(name).expect("numbered bin");
            families
                .entry(family.to_owned())
                .or_default()
                .members
                .push((name.clone(), *frame.bounds(bin)));
        }
        for family in families.values_mut() {
            family.lengths = Band::index(&family.members, 0, 3);
            family.widths = Band::index(&family.members, 2, 1);
        }
        Self(families)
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
                None => value(&self.bounds[i], env, key.named(field))?,
            };
        }
        validate_bounds(name, bounds)?;
        Ok(bounds)
    }
}

fn validate_bounds(name: &str, bounds: [f64; 4]) -> Result<()> {
    if bounds[0] >= bounds[1] || bounds[2] >= bounds[3] {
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
    family: &'a Family,
    inner: &'s [Layer<'a>],
}

impl VisibleFamily<'_, '_> {
    fn visible(&self, i: usize) -> bool {
        let key = &self.family.members[i].0;
        !self.inner.iter().flatten().any(|(_, frame)| {
            frame.table.shadows.contains(key) || frame.table.bins.contains_key(key)
        })
    }

    fn outer_edge(&self, band: &Band, axis: usize) -> Option<f64> {
        let &i = band.indices.iter().find(|&&i| self.visible(i))?;
        Some(self.family.members[i].1[axis])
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

    pub fn register(&mut self, scope: Scope, table: Arc<Table>, local: Vec<[f64; 4]>) {
        let id = scope.definition;
        // Late binding needs lexical values and temperature, but never the
        // caller's pin maps, overrides or statistical bookkeeping.
        let scope = if table.bins.is_empty() {
            Scope::default()
        } else {
            Scope {
                path: scope.path,
                env: scope.env,
                tnom: scope.tnom,
                local_tnom: scope.local_tnom,
                ..Default::default()
            }
        };
        self.declarations.insert(
            id,
            Declarations {
                scope,
                table,
                local,
                geometry: OnceLock::new(),
            },
        );
    }

    // Definitions were emitted under their lexical parent, even for a call from
    // another wrapper. The definition stack therefore matches native lookup.
    fn select<'a>(
        stack: &[Layer<'a>],
        name: &str,
        params: &[(String, String)],
        scale: f64,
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
                    family,
                    inner: &stack[depth + 1..],
                });
            }
        }
        if families.is_empty() {
            return Ok(None);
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
        // The outer edge can depend on the other dimension. Resolve width
        // first so a longer bin ending at this width cannot mask the final
        // length of the bin that starts here.
        let wmax = families
            .iter()
            .flat_map(|f| Band::covering(&f.family.lengths, l).filter_map(|b| f.outer_edge(b, 3)))
            .fold(f64::NEG_INFINITY, f64::max);
        let lmax = families
            .iter()
            .flat_map(|f| {
                Band::covering(&f.family.widths, w)
                    .filter(move |b| !at(w, b.hi) || b.hi == wmax)
                    .filter_map(|b| f.outer_edge(b, 1))
            })
            .fold(f64::NEG_INFINITY, f64::max);

        // Try the more finely divided axis first. Edge decisions above span
        // all visible depths, but only the deepest matching depth wins.
        for f in families {
            let family = f.family;
            let (bands, x) = if family.lengths.len() > family.widths.len() {
                (&family.lengths, l)
            } else {
                (&family.widths, w)
            };
            let mut matches = Band::covering(bands, x)
                .flat_map(|band| band.indices.iter().copied())
                .filter(|&i| {
                    let [lo, hi, narrow, wide] = family.members[i].1;
                    covers(w, narrow, wide)
                        && (!at(w, wide) || wide == wmax)
                        && covers(l, lo, hi)
                        && (!at(l, hi) || hi == lmax)
                        && f.visible(i)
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
            return Ok(Some((f.id, key(first))));
        }
        Err(format!("bin gap for {name} at L={l} W={w}").into())
    }

    pub fn render(
        self,
        lines: &mut Vec<SpiceLine>,
        scale: f64,
        seed: DrawKey,
        reference: bool,
        router: &mut ModelRouter,
        mut cache: Option<&mut ModelCache>,
    ) -> Result<()> {
        if self.declarations.values().all(|d| d.table.bins.is_empty()) {
            return Ok(());
        }
        let layer = |id: &str| {
            self.declarations
                .get_key_value(id)
                .map(|(id, f)| (id.as_str(), f))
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
                    if let Some((id, bin)) = Self::select(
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

        let mut bound = Bindings::new();
        let mut emit = |id: &str, out: &mut Vec<SpiceLine>| -> Result<()> {
            let Some(names) = selected.remove(id) else {
                return Ok(());
            };
            let frame = &self.declarations[id];
            for name in names {
                let bin = &frame.table.bins[name];
                let bounds = *frame.bounds(bin);
                let line = &bin.card.line;
                if !id.is_empty() {
                    if let Some(cache) = &mut cache {
                        cache.record(id, &frame.scope, name, &line.text, false);
                    }
                }
                let key = seed.named(&frame.scope.path).named(name);
                if !reference {
                    if let Some(compiled) = bin
                        .card
                        .compiled
                        .get_or_init(|| Compiled::new(split(&line.text).1))
                    {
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
                                requires_descriptor: true,
                            },
                        );
                        out.push(SpiceLine {
                            text,
                            source: line.source.clone(),
                        });
                        continue;
                    }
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
