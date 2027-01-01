//! Point-local primitive templates. All slots are local to a template until
//! replay. In particular, indexing a terminal here never allocates an MNA row.
use super::{
    error, fields_with_pins, pin_limit, primitive, BTreeMap, BTreeSet, Card, Instance,
    ParsedPrimitive, Result, SourceLine, SpiceDeck, SpiceElement,
};
use crate::detmath;
use crate::{escape_spice_name, CircuitBuilder, Complex64, Node};
use std::{borrow::Cow, collections::HashMap, sync::Arc};

// Retain numeric spelling for explicit flat exports. Stamping uses the
// historical literal parser once, independently of parameter arithmetic.
#[derive(Clone, Debug, Default)]
pub(in crate::netlist) struct RcColumns {
    pub(super) named_ground: bool,
    kind: Vec<u8>,
    pins: Vec<[u32; 2]>,
    value: Vec<f64>,
    line: Vec<u32>,
    file: Option<Arc<std::path::Path>>,
    // The duplicate-report API returns borrowed source locations.
    locations: std::sync::OnceLock<Vec<Option<SourceLine>>>,
    nodes: crate::NameArena,
    bytes: String,
    spans: Vec<[u32; 3]>,
}

// Unsuffixed values have identical stamp and expression semantics. For
// short decimals without exponents, neither scaling can overflow or
// underflow. Use the same multiplication as stamp_number, never a decimal
// exponent shift. Leave unusual spellings and range checks to both parsers.
fn rc_literal(text: &str) -> Option<f64> {
    let last = text.as_bytes().last()?.to_ascii_lowercase();
    if last.is_ascii_digit() || last == b'.' {
        return text.parse::<f64>().ok().filter(|v| v.is_finite());
    }
    if text.len() <= 32 {
        let power = match last {
            b'f' => -15,
            b'p' => -12,
            b'n' => -9,
            b'u' => -6,
            b'm' => -3,
            b'k' => 3,
            _ => 0,
        };
        if power != 0 {
            let mantissa = &text[..text.len() - 1];
            if !mantissa.contains(['e', 'E']) {
                if let Ok(v) = mantissa.parse::<f64>() {
                    if v.is_finite() {
                        return Some(v * detmath::powi(10_f64, power));
                    }
                }
            }
        }
    }
    let value = crate::expr::stamp_number(text).ok()?;
    (value.is_finite() && crate::expr::number(text).is_ok_and(f64::is_finite)).then_some(value)
}

impl RcColumns {
    pub(super) fn consume(
        cards: &mut Vec<Card>,
        cmd: &str,
        args: &str,
        loc: Option<&SourceLine>,
        folded: &mut String,
    ) -> Result<bool> {
        if args
            .bytes()
            .any(|b| matches!(b, b'(' | b')' | b'{' | b'}' | b'=' | b',' | b'\'' | b'"'))
            || cmd.contains(['.', '%'])
        {
            return Ok(false);
        }
        let mut words = args.split_whitespace();
        let (Some(p), Some(n), Some(text), None) =
            (words.next(), words.next(), words.next(), words.next())
        else {
            return Ok(false);
        };
        let Some(value) = rc_literal(text) else {
            return Ok(false);
        };
        let file = loc.map(|l| &l.file);
        if cards
            .last()
            .and_then(|c| c.rc.as_ref())
            .is_none_or(|rc| rc.file.as_ref() != file)
        {
            let rc = Self {
                file: file.cloned(),
                ..Default::default()
            };
            cards.push(Card {
                cmd: cmd.to_ascii_lowercase(),
                args: String::new(),
                kind: None,
                source: loc.cloned(),
                rc: Some(Arc::new(rc)),
            });
        }
        let rc = Arc::get_mut(cards.last_mut().unwrap().rc.as_mut().unwrap()).unwrap();
        rc.named_ground |= p.eq_ignore_ascii_case("gnd") || n.eq_ignore_ascii_case("gnd");
        rc.kind.push(cmd.as_bytes()[0].to_ascii_lowercase());
        let mut pin = |name| {
            let name = super::terminal_name(name, false);
            if name.bytes().any(|b| b.is_ascii_uppercase()) {
                folded.clear();
                folded.push_str(name);
                folded.make_ascii_lowercase();
                rc.nodes.intern(folded)
            } else {
                rc.nodes.intern(name)
            }
        };
        rc.pins.push([pin(p)?, pin(n)?]);
        rc.value.push(value);
        rc.line.push(index(loc.map_or(0, |l| l.line))?);
        let start = index(rc.bytes.len())?;
        rc.bytes.push_str(cmd);
        rc.bytes[start as usize..].make_ascii_lowercase();
        let split = index(rc.bytes.len())?;
        rc.bytes.push_str(text);
        rc.spans.push([start, split, index(rc.bytes.len())?]);
        Ok(true)
    }
    pub(super) fn len(&self) -> usize {
        self.kind.len()
    }
    pub(super) fn contains(&self, name: &str) -> bool {
        name.starts_with(['r', 'c']) && (0..self.len()).any(|i| self.name(i) == name)
    }
    fn name(&self, i: usize) -> &str {
        let [a, b, _] = self.spans[i];
        &self.bytes[a as usize..b as usize]
    }
    fn text(&self, i: usize) -> &str {
        let [_, a, b] = self.spans[i];
        &self.bytes[a as usize..b as usize]
    }
    fn location(&self, i: usize) -> Option<SourceLine> {
        Some(SourceLine {
            file: self.file.clone()?,
            line: self.line[i] as usize,
        })
    }
    pub(super) fn card(&self, i: usize) -> (&str, [&str; 3], Option<SourceLine>) {
        let [p, n] = self.pins[i];
        (
            self.name(i),
            [self.nodes.name(p), self.nodes.name(n), self.text(i)],
            self.location(i),
        )
    }
    pub(super) fn models(&self, scope: &Instance) -> bool {
        scope.lexical.iter().any(|f| f.numeric_models)
            && (0..self.len()).any(|i| scope.lookup_model(self.text(i)).is_some())
    }
}

fn index(n: usize) -> Result<u32> {
    u32::try_from(n).map_err(|_| error("hierarchy index exceeds u32"))
}

// Path 0 is the top level. Each call stores only its final component.
#[derive(Clone, Debug, Default)]
pub(super) struct Paths(Vec<(u32, Arc<str>)>);

impl Paths {
    pub(super) fn child(&mut self, parent: u32, component: &Arc<str>) -> Result<u32> {
        let id = index(self.0.len() + 1)?;
        let name = if component.contains(['.', '%'])
            || component.bytes().any(|c| c.is_ascii_uppercase())
        {
            escape_spice_name(&component.to_ascii_lowercase())
                .into_owned()
                .into()
        } else {
            component.clone()
        };
        self.0.push((parent, name));
        Ok(id)
    }

    fn canonical_paths(&self) -> (Vec<usize>, Vec<bool>) {
        // Parents precede children. Use the first ID for each qualified path
        // so children of repeated calls also share a canonical parent.
        let mut ids = HashMap::with_capacity(self.0.len());
        let mut canon = vec![0; self.0.len() + 1];
        let mut dup_canon = vec![false; canon.len()];
        for (i, (parent, component)) in self.0.iter().enumerate() {
            let id = i + 1;
            let key = (canon[*parent as usize], component.as_ref());
            let canonical = *ids.entry(key).or_insert(id);
            canon[id] = canonical;
            if canonical != id {
                dup_canon[canonical] = true;
            }
        }
        (canon, dup_canon)
    }

    pub(super) fn qualify(&self, id: u32, local: &str) -> String {
        self.terminal(id, &escape_spice_name(local))
    }
    pub(super) fn terminal(&self, id: u32, local: &str) -> String {
        fn append(paths: &Paths, id: u32, out: &mut String) {
            if id != 0 {
                let (parent, component) = &paths.0[id as usize - 1];
                append(paths, *parent, out);
                out.push_str(component);
                out.push('.');
            }
        }
        let mut out = String::new();
        append(self, id, &mut out);
        out.push_str(local);
        out
    }
}

#[derive(Clone, Debug)]
enum Terminal {
    Global(String),
    Local(String),
    Interned(u32),
    Port(u32),
}

#[derive(Clone, Debug, Default)]
struct SubcktTemplate {
    rc: Option<Arc<RcColumns>>,
    ports: Vec<usize>,
    terminals: Vec<Terminal>,
    // Connectivity is a contiguous array of u32 terminal slots in card order.
    offsets: Vec<u32>,
    pins: Vec<u32>,
    // Element and non-port terminal names are escaped once per template.
    names: Vec<String>,
    kinds: Vec<char>,
    locations: Vec<Option<SourceLine>>,
}

// Device arguments are specialized for each set of parameter overrides.
#[derive(Clone, Debug)]
struct Parameters {
    template: u32,
    args: Vec<Vec<String>>,
    ac: Vec<Option<Complex64>>,
    multipliers: Vec<f64>,
    polar: Vec<(usize, (f64, f64))>,
}

impl SubcktTemplate {
    fn new(
        elements: &[ParsedPrimitive],
        scope: &Instance,
        globals: &BTreeSet<String>,
    ) -> Result<Self> {
        let count = elements.len();
        let mut t = Self {
            terminals: Vec::with_capacity(count),
            offsets: Vec::with_capacity(count + 1),
            pins: Vec::with_capacity(2 * count),
            names: Vec::with_capacity(count),
            kinds: Vec::with_capacity(count),
            locations: Vec::with_capacity(count),
            ..Self::default()
        };
        let mut slots = HashMap::with_capacity(count);
        t.offsets.push(0);
        for (e, _) in elements {
            for name in &e.nodes {
                let slot = if let Some(&slot) = slots.get(name.as_str()) {
                    slot
                } else {
                    let slot = index(t.terminals.len())?;
                    slots.insert(name.as_str(), slot);
                    let terminal = if name == "0" {
                        Terminal::Global("0".into())
                    } else if let Some(&formal) = scope.ports.get(name) {
                        let binding = index(t.ports.len())?;
                        t.ports.push(formal);
                        Terminal::Port(binding)
                    } else {
                        let (path, label) = scope.terminal(name, globals);
                        if path == 0 {
                            Terminal::Global(label.into_owned())
                        } else {
                            Terminal::Local(label.into_owned())
                        }
                    };
                    t.terminals.push(terminal);
                    slot
                };
                t.pins.push(slot);
            }
            t.offsets.push(index(t.pins.len())?);
            t.names.push(escape_spice_name(&e.name).into_owned());
            t.kinds.push(e.kind);
            t.locations.push(e.location.clone());
        }
        Ok(t)
    }
}

// Card addresses identify immutable lexical definitions during a single elaboration.
type Specialization = (*const Card, u32);

#[derive(Default)]
pub(super) struct Compiler {
    templates: HashMap<(*const Card, Vec<usize>), u32>,
    specializations: HashMap<Specialization, u32>,
    symbols: HashMap<Arc<str>, u32>,
}

impl Compiler {
    pub(super) fn emit_rc(
        &mut self,
        deck: &mut SpiceDeck,
        scope: &Instance,
        card: &Card,
        rc: &Arc<RcColumns>,
        globals: &BTreeSet<String>,
    ) -> Result<()> {
        let start = std::ptr::from_ref(card);
        let plan = &mut deck.expansion;
        let template = match self.templates.entry((start, Vec::new())) {
            std::collections::hash_map::Entry::Occupied(e) => *e.get(),
            std::collections::hash_map::Entry::Vacant(e) => {
                let mut t = SubcktTemplate {
                    rc: Some(rc.clone()),
                    terminals: Vec::with_capacity(rc.nodes.len()),
                    ..Default::default()
                };
                for (name, id) in rc.nodes.iter() {
                    let term = if name == "0" {
                        Terminal::Global("0".into())
                    } else if let Some(&formal) = scope.ports.get(name) {
                        let slot = index(t.ports.len())?;
                        t.ports.push(formal);
                        Terminal::Port(slot)
                    } else if globals.contains(name) {
                        Terminal::Global(escape_spice_name(name).into_owned())
                    } else {
                        match scope.local_terminal(name) {
                            Cow::Borrowed(_) => Terminal::Interned(id),
                            Cow::Owned(s) => Terminal::Local(s),
                        }
                    };
                    t.terminals.push(term);
                }

                let template = index(plan.templates.len())?;
                plan.templates.push(t);
                *e.insert(template)
            }
        };
        let key = scope.prototype.map(|id| (start, id));
        let params = if let Some(&id) = key.and_then(|k| self.specializations.get(&k)) {
            id
        } else {
            let id = index(plan.parameters.len())?;
            plan.parameters.push(Parameters {
                template,
                args: vec![],
                ac: vec![],
                polar: vec![],
                multipliers: vec![],
            });
            if let Some(key) = key {
                self.specializations.insert(key, id);
            }
            id
        };
        plan.bind(
            params,
            scope,
            deck.elements.len(),
            &mut self.symbols,
            &mut deck.ac_sources,
        )
    }
    pub(super) fn emit(
        &mut self,
        deck: &mut SpiceDeck,
        scope: &Instance,
        cards: &[Card],
        globals: &BTreeSet<String>,
    ) -> Result<()> {
        let start = std::ptr::from_ref(&cards[0]);
        let plan = &mut deck.expansion;
        // A private call must not probe or populate the prototype cache.
        // Its pin layout can still use the immutable card template.
        let key = scope.prototype.map(|id| (start, id));
        let params = if let Some(&id) = key.and_then(|k| self.specializations.get(&k)) {
            id
        } else {
            let mut elements = Vec::with_capacity(cards.len());
            for card in cards {
                let kind = card.kind.unwrap_or(card.cmd.as_bytes()[0]);
                let w = fields_with_pins(&card.args, 0..pin_limit(kind))
                    .map_err(|e| super::super::located(card.source.as_ref(), e))?;
                let at = |e| {
                    let e = if card.kind.is_none() {
                        error(format!("{} {}: {e}", card.cmd, card.args))
                    } else {
                        e
                    };
                    super::super::located(card.source.as_ref(), e)
                };
                let parsed = primitive(
                    scope,
                    (&deck.models, &deck.model_scopes),
                    &card.cmd,
                    card.kind,
                    &w,
                    card.source.as_ref(),
                    None,
                )
                .map_err(at)?;
                let (mut element, polar) = parsed;
                if key.is_some() && !scope.lexical.last().unwrap().models.is_empty() {
                    // Only deterministic MOS wrappers with no enclosing local
                    // model reach here. Root model components are escaped, so
                    // the only raw dot separates this invocation's path.
                    if let Some((_, local)) = element.args[0].rsplit_once('.') {
                        element.args[0] = format!(".{local}");
                    }
                }
                elements.push((element, polar));
            }
            // In a five-field Q card a parameter can select the area form,
            // changing the fourth pin from an explicit substrate to ground.
            let q_with_area = elements
                .iter()
                .enumerate()
                .filter_map(|(i, (e, _))| {
                    (e.kind == 'q' && e.args.len().is_multiple_of(2)).then_some(i)
                })
                .collect();
            let template = match self.templates.entry((start, q_with_area)) {
                std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    let id = index(plan.templates.len())?;
                    plan.templates
                        .push(SubcktTemplate::new(&elements, scope, globals)?);
                    *e.insert(id)
                }
            };
            let id = index(plan.parameters.len())?;
            let polar = elements
                .iter()
                .enumerate()
                .filter_map(|(i, (_, p))| p.map(|v| (i, v)))
                .collect();
            let multipliers = elements.iter().map(|(e, _)| e.multiplier).collect();
            let (args, ac) = elements.into_iter().map(|(e, _)| (e.args, e.ac)).unzip();
            plan.parameters.push(Parameters {
                template,
                args,
                ac,
                polar,
                multipliers,
            });
            if let Some(key) = key {
                self.specializations.insert(key, id);
            }
            id
        };
        plan.bind(
            params,
            scope,
            deck.elements.len(),
            &mut self.symbols,
            &mut deck.ac_sources,
        )
    }
}

#[derive(Clone, Debug)]
struct Run {
    parameters: u32,
    path: u32,
    bindings: u32,
    flat_before: usize,
}

#[derive(Clone, Default, Debug)]
pub(in crate::netlist) struct Expansion {
    node_names: std::sync::OnceLock<Result<Arc<crate::NameArena>>>,
    pub(super) paths: Paths,
    templates: Vec<SubcktTemplate>,
    parameters: Vec<Parameters>,
    runs: Vec<Run>,
    bindings: Vec<(u32, u32)>,
    element_count: usize,
    symbols: Vec<Arc<str>>,
}

pub(in crate::netlist) struct ElementView<'a> {
    pub ordinal: usize,
    pub cap_index: usize,
    pub path: u32,
    pub literal: Option<f64>,
    pub name: &'a str,
    pub kind: char,
    pub nodes: &'a [Node],
    pub args: &'a [&'a str],
    pub location: Option<&'a SourceLine>,
    pub ac: Option<Complex64>,
    pub multiplier: f64,
}

enum Segment<'a> {
    Flat(&'a SpiceElement),
    Bound(&'a Run, &'a SubcktTemplate, &'a Parameters),
}

impl SubcktTemplate {
    fn name(&self, i: usize) -> &str {
        self.rc
            .as_ref()
            .map_or_else(|| self.names[i].as_str(), |rc| rc.name(i))
    }
    fn kind(&self, i: usize) -> char {
        self.rc
            .as_ref()
            .map_or_else(|| self.kinds[i], |rc| char::from(rc.kind[i]))
    }
    fn len(&self) -> usize {
        self.rc.as_ref().map_or(self.kinds.len(), |rc| rc.len())
    }
    fn locations(&self) -> &[Option<SourceLine>] {
        match &self.rc {
            None => &self.locations,
            Some(rc) => rc
                .locations
                .get_or_init(|| (0..rc.len()).map(|i| rc.location(i)).collect()),
        }
    }
    fn location(&self, i: usize) -> Option<SourceLine> {
        match &self.rc {
            Some(rc) => rc.location(i),
            None => self.locations[i].clone(),
        }
    }
    fn devices(&self) -> impl Iterator<Item = (usize, &[u32])> {
        (0..self.len()).map(|i| {
            (
                i,
                match &self.rc {
                    Some(rc) => rc.pins[i].as_slice(),
                    None => &self.pins[self.offsets[i] as usize..self.offsets[i + 1] as usize],
                },
            )
        })
    }
}

impl Expansion {
    pub(in crate::netlist) fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }

    pub(in crate::netlist) fn element_count(&self) -> usize {
        self.element_count
    }

    pub(in crate::netlist) fn kinds_and_args(
        &self,
    ) -> impl Iterator<Item = (char, &[String], u32)> + '_ {
        self.runs.iter().flat_map(|run| {
            let params = &self.parameters[run.parameters as usize];
            let t = &self.templates[params.template as usize];
            (0..t.len()).map(move |i| {
                (
                    t.kind(i),
                    params.args.get(i).map_or(&[][..], Vec::as_slice),
                    run.path,
                )
            })
        })
    }

    // A component beginning with a literal dot was already escaped by the
    // reader. An unescaped leading dot on a MOS model is a relocation.
    pub(in crate::netlist) fn mos_model<'a>(&self, path: u32, model: &'a str) -> Cow<'a, str> {
        match model.strip_prefix('.') {
            Some(local) if path != 0 => self.paths.terminal(path, local).into(),
            _ => model.into(),
        }
    }

    fn bind(
        &mut self,
        parameters: u32,
        scope: &Instance,
        flat_before: usize,
        symbols: &mut HashMap<Arc<str>, u32>,
        ac: &mut BTreeMap<usize, (f64, f64)>,
    ) -> Result<()> {
        let params = &self.parameters[parameters as usize];
        let t = &self.templates[params.template as usize];
        let bindings = index(self.bindings.len())?;
        for &port in &t.ports {
            let (path, label) = &scope.actuals[port];
            let name = label.as_str();
            let symbol = if let Some(&id) = symbols.get(name) {
                id
            } else {
                let id = index(self.symbols.len())?;
                let symbol: Arc<str> = name.into();
                symbols.insert(symbol.clone(), id);
                self.symbols.push(symbol);
                id
            };
            self.bindings.push((*path, symbol));
        }
        for &(slot, polar) in &params.polar {
            ac.insert(flat_before + self.element_count + slot, polar);
        }
        self.element_count += t.len();
        self.runs.push(Run {
            parameters,
            path: scope.prefix,
            bindings,
            flat_before,
        });
        Ok(())
    }

    // Keep eager elements (top-level cards and W) interleaved with runs.
    fn segments<'a>(&'a self, flat: &'a [SpiceElement]) -> impl Iterator<Item = Segment<'a>> {
        let mut next_flat = 0;
        let mut runs = self.runs.iter().peekable();
        std::iter::from_fn(move || {
            if let Some(run) = runs.next_if(|r| r.flat_before == next_flat) {
                let params = &self.parameters[run.parameters as usize];
                let template = &self.templates[params.template as usize];
                return Some(Segment::Bound(run, template, params));
            }
            let e = flat.get(next_flat)?;
            next_flat += 1;
            Some(Segment::Flat(e))
        })
    }

    fn binding(&self, run: &Run, port: u32) -> (u32, u32) {
        self.bindings[run.bindings as usize + port as usize]
    }

    fn port_name(&self, (path, symbol): (u32, u32)) -> Cow<'_, str> {
        let label = &self.symbols[symbol as usize];
        if path == 0 {
            label.as_ref().into()
        } else {
            self.paths.terminal(path, label).into()
        }
    }

    // Only explicit flat access or editing requires owned names and arguments.
    pub(in crate::netlist) fn flatten(&self, flat: &[SpiceElement]) -> Vec<SpiceElement> {
        let mut out = Vec::with_capacity(flat.len() + self.element_count);
        for segment in self.segments(flat) {
            match segment {
                Segment::Flat(e) => out.push(e.clone()),
                Segment::Bound(run, t, params) => {
                    let prefix = self.paths.qualify(run.path, "");
                    let terminals: Vec<_> = t
                        .terminals
                        .iter()
                        .map(|term| match term {
                            Terminal::Port(port) => self.port_name(self.binding(run, *port)),
                            Terminal::Global(label) => Cow::Borrowed(label.as_str()),
                            Terminal::Interned(id) => {
                                format!("{prefix}{}", t.rc.as_ref().unwrap().nodes.name(*id)).into()
                            }
                            Terminal::Local(label) => format!("{prefix}{label}").into(),
                        })
                        .collect();
                    for (i, pins) in t.devices() {
                        let mut args = t
                            .rc
                            .as_ref()
                            .map_or_else(|| params.args[i].clone(), |rc| vec![rc.text(i).into()]);
                        if matches!(t.kind(i), 'm' | 'n') {
                            if let Cow::Owned(model) = self.mos_model(run.path, &args[0]) {
                                args[0] = model;
                            }
                        }
                        out.push(SpiceElement {
                            name: format!("{prefix}{}", t.name(i)),
                            kind: t.kind(i),
                            nodes: pins
                                .iter()
                                .map(|&pin| terminals[pin as usize].to_string())
                                .collect(),
                            args,
                            location: t.location(i),
                            ac: params.ac.get(i).copied().flatten(),
                            multiplier: params.multipliers.get(i).copied().unwrap_or(1.),
                        });
                    }
                }
            }
        }
        out
    }

    pub(in crate::netlist) fn stamp(
        &self,
        flat: &[SpiceElement],
        builder: &mut CircuitBuilder,
        legacy_checkpoint_order: bool,
        mut f: impl FnMut(&mut CircuitBuilder, ElementView) -> Result<()>,
    ) -> Result<()> {
        // Many runs can share one port. Distinct symbols give a lower bound
        // on the number of (defining path, symbol) bindings.
        let mut ports = HashMap::with_capacity(self.symbols.len());
        let mut nodes = Vec::new();
        let mut args = Vec::new();
        // A run can straddle flat cards or another run in lexical order.
        // Sort handles, keeping shared arguments and connectivity in the IR.
        // The original ordinal indexes AC metadata and never breaks a tie.
        // Bind a disjoint slice per run, even for instances of the same
        // template. Interleaved names can switch runs on every card.
        let mut total = 0;
        let segments: Vec<_> = self
            .segments(flat)
            .map(|part| {
                let start = total;
                if let Segment::Bound(_, t, _) = &part {
                    total += t.terminals.len();
                }
                (part, start)
            })
            .collect();
        let mut order = Vec::with_capacity(flat.len() + self.element_count);
        let mut paths = String::new();
        let mut cap_index = 0;
        for (segment, (part, _)) in segments.iter().enumerate() {
            let (prefix, count) = match part {
                Segment::Flat(_) => (String::new(), 1),
                Segment::Bound(run, t, _) => (self.paths.qualify(run.path, ""), t.len()),
            };
            for i in 0..count {
                let (local, kind) = match part {
                    Segment::Flat(e) => (e.name.as_str(), e.kind),
                    Segment::Bound(_, t, _) => (t.name(i), t.kind(i)),
                };
                let start = paths.len();
                paths.push_str(&prefix);
                paths.push_str(local);
                order.push((start..paths.len(), segment, i, order.len(), cap_index));
                cap_index += usize::from(kind == 'c');
            }
        }
        if !legacy_checkpoint_order {
            order.sort_unstable_by(|a, b| paths[a.0.clone()].cmp(&paths[b.0.clone()]));
        }
        drop(paths);
        let mut slots = vec![None; total];
        for (_, segment, i, ordinal, cap_index) in order {
            match segments[segment] {
                (Segment::Flat(e), _) => {
                    nodes.clear();
                    nodes.extend(
                        e.nodes
                            .iter()
                            .map(|n| builder.node_at(n, e.location.as_ref())),
                    );
                    args.clear();
                    args.extend(e.args.iter().map(String::as_str));
                    f(
                        builder,
                        ElementView {
                            ordinal,
                            cap_index,
                            path: 0,
                            literal: None,
                            name: &e.name,
                            kind: e.kind,
                            nodes: &nodes,
                            args: &args,
                            location: e.location.as_ref(),
                            ac: e.ac,
                            multiplier: e.multiplier,
                        },
                    )?;
                }
                (Segment::Bound(run, t, params), base) => {
                    let mut name = self.paths.qualify(run.path, "");
                    let prefix_len = name.len();
                    let pins = match &t.rc {
                        Some(rc) => rc.pins[i].as_slice(),
                        None => &t.pins[t.offsets[i] as usize..t.offsets[i + 1] as usize],
                    };
                    let site = t.location(i);
                    let location = site.as_ref();
                    // Cache by defining path AND symbol. Ports can refer
                    // to any ancestor and can collapse multiple pins.
                    nodes.clear();
                    for &pin in pins {
                        let slot = pin as usize;
                        let node =
                            *slots[base + slot].get_or_insert_with(|| match &t.terminals[slot] {
                                Terminal::Port(port) => {
                                    let binding = self.binding(run, *port);
                                    *ports
                                        .entry(binding)
                                        .or_insert_with(|| builder.node(&self.port_name(binding)))
                                }
                                Terminal::Global(label) => builder.node(label),
                                Terminal::Interned(id) => {
                                    name.truncate(prefix_len);
                                    name.push_str(t.rc.as_ref().unwrap().nodes.name(*id));
                                    builder.node(&name)
                                }
                                Terminal::Local(label) => {
                                    name.truncate(prefix_len);
                                    name.push_str(label);
                                    builder.node(&name)
                                }
                            });
                        // Lexical order need not match physical line order.
                        // Cache the node identity, but visit every location.
                        if let Some(loc) = location {
                            builder.record_source_line(node, loc.clone());
                        }
                        nodes.push(node);
                    }
                    name.truncate(prefix_len);
                    name.push_str(t.name(i));
                    args.clear();
                    if let Some(rc) = &t.rc {
                        args.push(rc.text(i));
                    } else {
                        args.extend(params.args[i].iter().map(String::as_str));
                    }
                    f(
                        builder,
                        ElementView {
                            ordinal,
                            cap_index,
                            path: run.path,
                            literal: t.rc.as_ref().map(|rc| rc.value[i]),
                            name: &name,
                            kind: t.kind(i),
                            nodes: &nodes,
                            args: &args,
                            location,
                            ac: params.ac.get(i).copied().flatten(),
                            multiplier: params.multipliers.get(i).copied().unwrap_or(1.),
                        },
                    )?;
                }
            }
        }
        Ok(())
    }
}

impl SpiceDeck {
    /// Independent source names, arguments and definition sites in stamp
    /// order. Packed R/C runs need no inspection or flat element storage.
    pub fn source_cards(
        &self,
    ) -> impl Iterator<Item = (Cow<'_, str>, &[String], Option<&SourceLine>)> {
        self.expansion
            .segments(&self.elements)
            .flat_map(move |segment| {
                let count = match segment {
                    Segment::Flat(_) => 1,
                    Segment::Bound(_, t, _) => t.kinds.len(),
                };
                (0..count).filter_map(move |i| match segment {
                    Segment::Flat(e) if matches!(e.kind, 'v' | 'i') => Some((
                        Cow::Borrowed(e.name.as_str()),
                        e.args.as_slice(),
                        e.location.as_ref(),
                    )),
                    Segment::Bound(run, t, params) if matches!(t.kinds[i], 'v' | 'i') => Some((
                        Cow::Owned(self.expansion.paths.terminal(run.path, t.name(i))),
                        params.args[i].as_slice(),
                        t.locations[i].as_ref(),
                    )),
                    _ => None,
                })
            })
    }

    /// Enumerate names without constructing a flat array of SpiceElements.
    pub fn visit_paths(&self, mut visit: impl FnMut(bool, &str)) {
        let Ok(()) = self.try_visit_paths(|branch, name| {
            visit(branch, name);
            Ok::<_, std::convert::Infallible>(())
        });
    }

    /// Stop the walk as soon as the consuming index reports an error.
    pub fn try_visit_paths<E>(
        &self,
        mut visit: impl FnMut(bool, &str) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E> {
        for segment in self.expansion.segments(&self.elements) {
            match segment {
                Segment::Flat(e) => {
                    visit(true, &e.name)?;
                    for n in &e.nodes {
                        visit(false, n)?
                    }
                }
                Segment::Bound(run, t, _) => {
                    let mut name = self.expansion.paths.qualify(run.path, "");
                    let prefix = name.len();
                    for i in 0..t.len() {
                        name.truncate(prefix);
                        name.push_str(t.name(i));
                        visit(true, &name)?;
                    }
                    for term in &t.terminals {
                        match term {
                            Terminal::Global(label) => visit(false, label)?,
                            Terminal::Port(i) => visit(
                                false,
                                &self.expansion.port_name(self.expansion.binding(run, *i)),
                            )?,
                            Terminal::Interned(id) => {
                                name.truncate(prefix);
                                name.push_str(t.rc.as_ref().unwrap().nodes.name(*id));
                                visit(false, &name)?;
                            }
                            Terminal::Local(label) => {
                                name.truncate(prefix);
                                name.push_str(label);
                                visit(false, &name)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
    pub fn terminal_names(&self) -> Result<Arc<crate::NameArena>> {
        self.expansion
            .node_names
            .get_or_init(|| {
                let mut arena = crate::NameArena::default();
                self.try_visit_paths(|branch, name| {
                    if !branch {
                        arena.intern(name)?;
                    }
                    Ok::<_, crate::api::AmsError>(())
                })?;
                Ok(Arc::new(arena))
            })
            .clone()
    }

    /// Restore source locations after a front end has bound its generated names.
    /// Keep the shared templates and any cached flat view in sync.
    pub fn remap_element_locations(&mut self, mut remap: impl FnMut(&mut SourceLine)) {
        for element in self
            .elements
            .iter_mut()
            .chain(self.flat_view.get_mut().into_iter().flatten())
        {
            if let Some(origin) = &mut element.location {
                remap(origin);
            }
        }
        for template in &mut self.expansion.templates {
            for origin in template.locations.iter_mut().flatten() {
                remap(origin);
            }
        }
    }

    /// Return the first repeated element in card order and both definition sites.
    /// Expanded names have escaped components, so a literal dot never aliases
    /// a scope separator. No flat view is created by this check.
    pub fn first_duplicate_element(
        &self,
    ) -> Option<(String, Option<&SourceLine>, Option<&SourceLine>)> {
        let (canon, dup_canon) = self.expansion.paths.canonical_paths();
        let mut scopes: HashMap<Cow<'_, str>, HashMap<&str, _>> = HashMap::new();
        let mut checked = vec![false; self.expansion.templates.len()];
        for segment in self.expansion.segments(&self.elements) {
            match segment {
                Segment::Flat(e) => {
                    if e.name == "pre_osdi" || e.name.starts_with('.') {
                        continue;
                    }
                    let (prefix, local) = e.name.split_at(e.name.rfind('.').map_or(0, |i| i + 1));
                    let names = scopes.entry(prefix.into()).or_default();
                    if let Some(first) = names.insert(local, e.location.as_ref()) {
                        return Some((e.name.clone(), first, e.location.as_ref()));
                    }
                }
                Segment::Bound(run, t, params) => {
                    // A template repeats the same local names on each call.
                    // Shared prefixes need every run, including the first
                    // occurrence after a template was checked elsewhere.
                    if std::mem::replace(&mut checked[params.template as usize], true)
                        && !dup_canon[canon[run.path as usize]]
                    {
                        continue;
                    }
                    let prefix = self.expansion.paths.qualify(run.path, "");
                    let names = scopes.entry(prefix.into()).or_default();
                    for (i, loc) in t.locations().iter().enumerate() {
                        let local = t.name(i);
                        if let Some(first) = names.insert(local, loc.as_ref()) {
                            let mut name = self.expansion.paths.qualify(run.path, "");
                            name.push_str(local);
                            return Some((name, first, loc.as_ref()));
                        }
                    }
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, SpiceLine, SpiceTemplate};
    use std::fmt::Write;

    #[test]
    fn packed_literals_preserve_both_parsers_and_stamp_rounding() {
        for prefix in [
            "0",
            "-0",
            "+0.25",
            "1.23",
            ".015",
            "23.",
            "1e10",
            "1e-310",
            "1.7976931348623157e308",
            "1e309",
            "5e-324",
            "1.000000000000000111022302462515654",
            "1e",
            "1..2",
            "NaN",
            "inf",
            "µ",
        ] {
            for suffix in [
                "", "f", "P", "n", "U", "m", "K", "meg", "mil", "G", "t", "ff", "a",
            ] {
                let text = format!("{prefix}{suffix}");
                let expected = crate::expr::stamp_number(&text).ok().filter(|v| {
                    v.is_finite() && crate::expr::number(&text).is_ok_and(f64::is_finite)
                });
                assert_eq!(
                    rc_literal(&text).map(f64::to_bits),
                    expected.map(f64::to_bits),
                    "{text}"
                );
            }
        }
    }

    #[test]
    fn packed_rc_reports_earliest_terminal_line_in_either_name_order() -> Result<()> {
        for (first, last) in [("R9", "R2"), ("R2", "R9")] {
            let mut text = String::new();
            for i in 1..=super::super::PACK_THRESHOLD {
                match i {
                    5 => writeln!(text, "{first} a c 1k"),
                    10 => writeln!(text, "{last} a b 2k"),
                    _ => writeln!(text, "C{i} b 0 1p"),
                }
                .unwrap();
            }
            let deck = located_template(&text)?.point(0)?;
            assert_eq!(deck.expansion.runs.len(), 1);
            assert!(deck.expansion.templates[0].rc.is_some());
            let circuit = deck.builtin_builder()?.build()?;
            let a = circuit.node("a").unwrap().0;
            let witness = crate::StructuralSingularity {
                unmatched: a,
                columns: vec![a],
                rows: vec![],
            };
            let report = circuit.structural_origins(&witness, crate::ConstraintAnalysis::Dc, 0.);
            assert!(report.contains("terminal at array.sp:5)"), "{report}");
        }
        Ok(())
    }

    #[test]
    fn packed_interleaved_pex_runs_keep_distinct_terminal_bindings() -> Result<()> {
        // Each run uses different local indices for the same ladder.
        // Zero-padded names alternate runs at every R and C stamp.
        let mut text = String::new();
        const N: usize = 2048;
        for parity in 0..2 {
            if parity == 1 {
                writeln!(text, "Vdrive n0 0 1").unwrap();
            }
            for i in (parity..N).step_by(2) {
                let j = i + 1;
                writeln!(text, "R{i:06} n{i} n{j} 1\nC{i:06} n{j} 0 1f").unwrap();
            }
        }
        let deck = located_template(&text)?.point(0)?;
        assert_eq!(deck.expansion.runs.len(), 2);
        assert!(deck.expansion.templates.iter().all(|t| t.rc.is_some()));
        let mut builder = deck.builtin_builder()?;
        assert_eq!(builder.resistor_count(), N);
        let end = builder.existing_node(&format!("n{N}")).unwrap();
        builder.resistor(end, crate::GROUND, N as f64);
        let c = builder.build()?;
        let x = c.dc(0., &Backend::Sparse)?;
        assert!((x[end.0] - 0.5).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn packed_numeric_model_still_shadows_a_literal() -> Result<()> {
        let mut text = String::from(".model 1K r r=500\n");
        for i in 0..super::super::PACK_THRESHOLD {
            writeln!(text, "R{i} p n 1k").unwrap();
        }
        let deck = template(&text)?.point(0)?;
        assert_eq!(deck.elements()[0].args[0], "1k");
        assert!(deck.expansion.is_empty());
        Ok(())
    }

    #[test]
    fn tainted_and_literal_specializations_keep_card_order() -> Result<()> {
        let t = template(
            ".param mc_r=1k
            .subckt pair p r=1k
            R1 p mid {r}
            I1 mid 0 1u ac 1 30
            .ends
            Xa a pair r=1k
            Xb b pair r={mc_r}
            Rsep a b 10
            Xc c pair r={mc_r}
            Xd d pair r=1k",
        )?;
        let compiled = t.point(0)?;
        let flat = t.point_flat(0)?;
        // Only the two literals share. Both MC arguments evaluate to the
        // same bits, but each must retain a private specialization.
        assert_eq!(compiled.expansion.parameters.len(), 3);
        assert_eq!(prototype_ids(&compiled), [0, 1, 2, 0]);
        assert_eq!(compiled.expansion.runs.len(), 4);
        assert_eq!(compiled.ac_sources, flat.ac_sources);
        assert_eq!(compiled.elements().len(), flat.elements().len());
        for (a, b) in compiled.elements().iter().zip(flat.elements()) {
            assert_eq!(
                (&a.name, &a.nodes, &a.args, a.ac),
                (&b.name, &b.nodes, &b.args, b.ac)
            );
        }
        Ok(())
    }

    fn prototype_ids(deck: &SpiceDeck) -> Vec<u32> {
        deck.expansion
            .runs
            .iter()
            .map(|run| run.parameters)
            .collect()
    }

    fn assert_same_elements(actual: &SpiceDeck, flat: &SpiceDeck) {
        assert_eq!(actual.elements().len(), flat.elements().len());
        for (a, b) in actual.elements().iter().zip(flat.elements()) {
            assert_eq!(
                (
                    &a.name,
                    &a.nodes,
                    &a.args,
                    &a.location,
                    a.kind,
                    a.multiplier.to_bits()
                ),
                (
                    &b.name,
                    &b.nodes,
                    &b.args,
                    &b.location,
                    b.kind,
                    b.multiplier.to_bits()
                )
            );
            let bits = |z: Complex64| (z.re.to_bits(), z.im.to_bits());
            assert_eq!(a.ac.map(bits), b.ac.map(bits));
        }
    }

    #[test]
    fn mos_prototypes_key_geometry_nested_bindings_and_signed_zero_by_bits() -> Result<()> {
        let t = located_template(
            ".subckt fet d g w=1 l=1
             .model local.n __cli_nmos1 vto=0.4 kp=100u
             M0 d g 0 0 local.n w={w} l={l} ad={offset}
             .ends
             .subckt bit d g width=1 length=1 delta=0
             .param offset={delta}
             Xf d g fet w={width} l={length}
             .ends
             Xa a g bit
             Xb b g bit width=1.0000000000000002
             Xc c g bit length=2
             Xd d g bit m=2
             Xe e g bit delta=-0.0
             Xf f g bit delta=+0.0
             Xg g g bit width={2/2}
             Xh h g bit m=2",
        )?;
        let deck = t.point(0)?;
        assert_eq!(deck.expansion.templates.len(), 1);
        assert_eq!(prototype_ids(&deck), [0, 1, 2, 3, 4, 0, 0, 3]);
        assert_same_elements(&deck, &t.point_flat(0)?);
        assert_eq!(deck.elements()[4].args.last().unwrap(), "-0");
        assert_eq!(deck.elements()[5].args[0], "xf.xf.local%2en");
        Ok(())
    }

    #[test]
    fn shared_mos_geometry_stamps_the_edited_local_model_only() -> Result<()> {
        let t = located_template(
            ".subckt fet d g
             .model n __cli_nmos1 vto=0.4 kp=100u
             M0 d g 0 0 n w=2u l=1u
             .ends
             Xa a g fet
             Xb b g fet
             Vg g 0 1
             Vs supply 0 1.8
             Ra supply a 1k
             Rb supply b 1k",
        )?;
        let mut compact = t.point(0)?;
        let mut flat = t.point_flat(0)?;
        assert_eq!(prototype_ids(&compact), [0, 0]);
        for deck in [&mut compact, &mut flat] {
            deck.mutate_model("xb.n", |card| {
                card.numeric.iter_mut().find(|(k, _)| k == "vto").unwrap().1 = 0.6;
            })?;
        }
        let solve = |deck: &SpiceDeck, workers| -> Result<_> {
            let circuit = deck.builtin_builder()?.build()?;
            circuit.set_osdi_workers(workers);
            let bias = circuit.dc(0., &Backend::Auto)?;
            assert!(bias[circuit.node("a").unwrap().0] < bias[circuit.node("b").unwrap().0]);
            Ok(bias.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let reference = solve(&flat, 1)?;
        for workers in [1, 4, 8] {
            assert_eq!(solve(&compact, workers)?, reference);
        }
        assert!(compact.flat_view.get().is_none());
        assert_same_elements(&compact, &flat);
        Ok(())
    }

    #[test]
    fn gated_mismatch_checks_each_scope_and_preserves_flat_model_bits() -> Result<()> {
        let src = ".param sw_stat_mismatch=0 mc_mm_switch=0 mc_pr_switch=0
             .temp 27
             .subckt fet p w=1
             .model n.0 nmos level=49 version=3.20 lmin=0 lmax=2 wmin=0 wmax=2 vth0={0.45+MC_MM_SWITCH * aGaUsS(0,1.0,1)/sqrt(w)} nch=001.20
             M1 p p 0 0 n l=1 w={w}
             .ends
             .subckt bit p
             X1 p fet
             .ends
             Xa a bit
             Xb b bit";
        let t = located_template(src)?;
        let nominal = t.point(0)?;
        let flat = t.point_flat(0)?;
        let shared = |deck: &SpiceDeck| {
            std::ptr::eq(&deck.models["xa.x1.n%2e0"], &deck.models["xb.x1.n%2e0"])
        };
        assert!(shared(&nominal));
        assert_eq!(prototype_ids(&nominal), [0, 0]);
        let assert_matches_flat = |deck: &SpiceDeck, flat: &SpiceDeck| {
            assert_same_elements(deck, flat);
            assert!(deck.same_non_element_state(flat));
            for (name, card) in &deck.models {
                let bits = |c: &crate::ModelCard| {
                    c.numeric
                        .iter()
                        .map(|(_, v)| v.to_bits())
                        .collect::<Vec<_>>()
                };
                assert_eq!(bits(card), bits(&flat.models[name]), "{name}");
            }
        };
        assert_matches_flat(&nominal, &flat);
        assert_eq!(nominal.model_scopes.len(), 2);
        for card in nominal.models.values() {
            assert_eq!(
                card.strings,
                [
                    ("version".into(), "3.20".into()),
                    ("nch".into(), "001.20".into())
                ]
            );
        }
        for switch in ["mc_mm_switch", "mc_pr_switch"] {
            let active = t.point_with_parameters(0, &[(switch, 1.)])?;
            assert_eq!(prototype_ids(&active), [0, 1]);
            assert!(!shared(&active));
            assert_matches_flat(
                &active,
                &t.checked_point(t.grid(), 0, false, &[(switch, 1.)])?,
            );
        }
        assert!(shared(&t.point(0)?));
        for private in [
            src.replace("X1 p fet", "X1 p fet mc_mm_switch=1"),
            src.replace("fet p w=1", "fet p w=1 mc_mm_switch=0")
                .replace("X1 p fet", "X1 p fet mc_mm_switch=1"),
            src.replace("fet p w=1", "fet p w=1 mc_mm_switch=1"),
            src.replace("mc_mm_switch=0", "mc_mm_switch={agauss(0,1,1)}"),
            src.replace(" mc_pr_switch=0", ""),
            src.replace("MC_MM_SWITCH *", "2^MC_MM_SWITCH *"),
            src.replace("sqrt(w)", "sqrt(w)+agauss(0,1,1)"),
            src.replace("sqrt(w)", "sqrt(w)+temp"),
            src.replace(".temp 27", ".temp {agauss(27,1,1)}"),
            src.replace(".temp 27", ".temp 27\n.param temp={agauss(27,1,1)}"),
        ] {
            let t = located_template(&private)?;
            let deck = t.point(0)?;
            assert_matches_flat(&deck, &t.point_flat(0)?);
            assert!(!shared(&deck), "{private}");
            assert_eq!(prototype_ids(&deck), [0, 1], "{private}");
        }
        // A private child alone would still allow the caller's resistor to share.
        let caller = src
            .replace(
                "fet p w=1",
                "fet p w=1 sw_stat_global=0 sw_stat_mismatch=0 mc_pr_switch=0",
            )
            .replace("X1 p fet", "R0 p 0 1k\nX1 p fet params: OVERRIDES");
        for binding in [
            "mc_mm_switch=1",
            "mc_pr_switch=1",
            "SW_STAT_GLOBAL = 1",
            "sw_stat_global={0}",
            "sw_stat_mismatch={0}",
            "sw_stat_global=1 sw_stat_global=0",
        ] {
            let t = located_template(&caller.replace("OVERRIDES", binding))?;
            let deck = t.point(0)?;
            assert_eq!(prototype_ids(&deck), [0, 1, 2, 3], "{binding}");
            assert!(!shared(&deck), "{binding}");
            assert_matches_flat(&deck, &t.point_flat(0)?);
        }
        let zero = caller.replace(
            "OVERRIDES",
            "mc_mm_switch=0.0 mc_pr_switch=0 sw_stat_global=0",
        );
        let t = located_template(&zero)?;
        let deck = t.point(0)?;
        assert!(shared(&deck));
        assert_eq!(prototype_ids(&deck), [0, 1, 0, 1]);
        assert_matches_flat(&deck, &t.point_flat(0)?);
        for invalid in [
            src.replace("sw_stat_mismatch=0", "sw_stat_mismatch=1"),
            src.replace("0,1.0,1", "0,1/0,1"),
            src.replace("0,1.0,1", "0,1,0"),
            src.replace("0,1.0,1", "0,1,-1"),
            src.replace("0,1.0,1", "0,-1,1"),
        ] {
            let t = located_template(&invalid)?;
            assert_eq!(
                t.point(0).unwrap_err().to_string(),
                t.point_flat(0).unwrap_err().to_string()
            );
        }
        let nested = src
            .replace("fet p w=1", "fet p w=1 mc_mm_switch=1")
            .replace("X1 p fet", "R1 p 0 1k\nX1 p fet");
        assert_eq!(
            prototype_ids(&located_template(&nested)?.point(0)?),
            [0, 1, 2, 3]
        );
        Ok(())
    }

    #[test]
    fn stochastic_calls_never_reuse_even_equal_nominal_values() -> Result<()> {
        // The nominal reader checks agauss arguments with mismatch disabled.
        // The MC front end supplies the actual sample on each invocation.
        let draws = [1, 2].map(|path| crate::vams::VamsRng::new(93, path).gaussian());
        assert_ne!(draws[0].to_bits(), draws[1].to_bits());
        let t = template(&format!(
            ".param sw_stat_mismatch=0
             .subckt sample p draw=0
             .param local={{aGaUsS(draw,1,1)}}
             I1 p 0 {{local}}
             .ends
             Xa a sample draw={0}
             Xb b sample draw={1}
             Xc c sample draw={0}",
            draws[0], draws[1]
        ))?;
        let deck = t.point(0)?;
        assert_eq!(prototype_ids(&deck), [0, 1, 2]);
        for (element, expected) in deck.elements().iter().zip([draws[0], draws[1], draws[0]]) {
            assert_eq!(
                element.args[0].parse::<f64>().unwrap().to_bits(),
                expected.to_bits()
            );
        }
        // Reject unsupported raw draw functions before any prototype can
        // hide the error. The seeded CLI reader handles these expressions.
        for expr in [
            "Gauss(1,2,3)",
            "aunif(1,2)",
            "unif(1,2)",
            "mc(1,2)",
            "rand(1)",
        ] {
            let t = template(&format!(
                ".subckt cell p\nI1 p 0 {{{expr}}}\n.ends\nXa a cell\nXb b cell"
            ))?;
            assert!(!t.root.children["cell"].reusable, "{expr}");
            assert!(t.point(0).is_err());
        }
        Ok(())
    }

    #[test]
    fn private_child_makes_its_caller_and_packed_runs_private() -> Result<()> {
        let t = SpiceTemplate::from_stream(
            ".param sw_stat_mismatch=0
             .subckt pair p
             R1 p 0 1k
             Xd p sample
             .ends
             .subckt sample p
             I1 p 0 {agauss(1,1,1)}
             .ends
             Xa a pair
             Xb b pair"
                .lines()
                .map(|line| (line, None)),
        )?;
        let deck = t.point(0)?;
        assert_eq!(prototype_ids(&deck), [0, 1, 2, 3]);
        assert_eq!(deck.expansion.templates.len(), 2);
        assert!(deck.expansion.templates[0].rc.is_some());
        assert_same_elements(&deck, &t.point_flat(0)?);
        Ok(())
    }

    #[test]
    fn private_state_reaches_direct_primitives_descendants_and_implicit_m() -> Result<()> {
        for (body, arg) in [
            ("I1 p 0 {aGauss(1,1,1)}", ""),
            ("I1 p 0 {limit(1,0,2)}", ""),
            ("I1 p 0 1", "m={agauss(1,1,1)}"),
            (".param draw={agauss(1,1,1)}\nX1 p leaf", ""),
            (".ic v(p)=1\nI1 p 0 1", ""),
        ] {
            let t = template(&format!(
                ".param sw_stat_mismatch=0
                 .subckt leaf p
                 I1 p 0 1
                 .ends
                 .subckt cell p
                 {body}
                 .ends
                 Xa a cell {arg}
                 Xb b cell {arg}"
            ))?;
            let deck = t.point(0)?;
            assert_eq!(prototype_ids(&deck), [0, 1], "{body} {arg}");
            assert_same_elements(&deck, &t.point_flat(0)?);
        }
        Ok(())
    }

    #[test]
    fn sibling_overrides_keep_their_order_and_caller_scope() -> Result<()> {
        let deck = template(
            ".subckt load p a=1 b=1\nR1 p 0 {b}\n.ends
            .subckt bank p a=5
            X1 p load a=2 b={a}
            X2 p load a=2 b={a}
            X3 p load b={a} a=2
            .ends
            Xleft l bank a=3
            Xright r bank a=4",
        )?
        .point(0)?;
        let values: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
        assert_eq!(values, ["2", "2", "3", "2", "2", "4"]);
        Ok(())
    }

    fn template(text: &str) -> Result<SpiceTemplate> {
        SpiceTemplate::from_lines(
            text.lines()
                .map(|s| SpiceLine {
                    text: s.trim().into(),
                    source: None,
                })
                .collect(),
        )
    }

    fn located_array(cards: &str) -> Result<SpiceTemplate> {
        let mut text = format!(
            ".subckt bad p\n{cards}\n.ends
             .subckt good p
             R1 p mid 1k
             C1 mid 0 1p
             .ends
             .model junction d(is=1p)
             .model swt csw(ron=1)
             V1 supply 0 1\n"
        );
        for i in 0..1024 {
            writeln!(text, "X{i} supply good").unwrap();
        }
        text.push_str("X.a% supply bad");
        located_template(&text)
    }

    fn located_template(text: &str) -> Result<SpiceTemplate> {
        SpiceTemplate::from_lines(
            text.lines()
                .enumerate()
                .map(|(i, line)| SpiceLine {
                    text: line.trim().into(),
                    source: Some(SourceLine {
                        file: std::path::Path::new("array.sp").into(),
                        line: i + 1,
                    }),
                })
                .collect(),
        )
    }

    fn check_duplicate_calls(calls: &str, expected: &str) -> Result<()> {
        let mut t = located_template(&format!(
            ".subckt cell p
             R1 p 0 1k
             .ends
             .subckt wrapper p
             Xchild p cell
             .ends
             {calls}"
        ))?;
        // The parser rejects duplicate calls. Rename X2 after parsing so
        // both elaborators see the same repeated instance name.
        t.root.cards.last_mut().unwrap().cmd = "x1".into();
        // Inspect both raw expansions before the public reader rejects them.
        let compact = t.elaborate(t.grid(), 0, true, &[], None)?;
        let flat = t.elaborate(t.grid(), 0, false, &[], None)?;
        assert!(t.point(0).unwrap_err().to_string().contains(expected));
        let duplicate = compact.first_duplicate_element();
        assert_eq!(duplicate, flat.first_duplicate_element());
        let (name, first, second) = duplicate.unwrap();
        assert_eq!(name, expected);
        assert_eq!(first.unwrap().line, 2);
        assert_eq!(second.unwrap().line, 2);
        assert!(compact.flat_view.get().is_none());
        Ok(())
    }

    #[test]
    fn m36_top_level_stream_keeps_runs_and_source_ordinals() -> Result<()> {
        let mut text = String::new();
        for i in 0..300 {
            writeln!(text, "R{i} a b 1k\nC{i} b GND 2.4f").unwrap();
            if i == 149 {
                writeln!(text, "Va a 0 1 ac 2 45").unwrap();
            }
        }
        let deck = SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?.point(0)?;
        assert_eq!(deck.elements.len(), 1);
        assert_eq!(deck.expansion.element_count(), 600);
        assert_eq!(deck.expansion.runs.len(), 2);
        assert_eq!(deck.ac_polar(300), Some((2., 45.)));
        assert_eq!(deck.source_cards().next().unwrap().0, "va");
        assert!(deck.flat_view.get().is_none());
        assert_eq!(deck.elements()[299].nodes, ["b", "0"]);
        assert_eq!(deck.elements()[300].name, "va");
        assert_eq!(deck.elements()[301].name, "r150");
        Ok(())
    }

    #[test]
    fn global_and_formal_collisions_keep_the_actuals_defining_path() -> Result<()> {
        let t = template(
            ".subckt outer p
              .subckt inner rail
              R1 rail V.DD 1
              R2 rail 0 2
              .ends
              Xa mid inner
              Xb p inner
              R3 mid rail 3
             .ends
             Xtop out outer
             .global Rail,V.DD",
        )?;
        for deck in [t.point(0)?, t.point_flat(0)?] {
            let e = deck.elements();
            assert_eq!(e[0].nodes, ["xtop.mid", "v%2edd"]);
            assert_eq!(e[1].nodes, ["xtop.mid", "0"]);
            assert_eq!(e[2].nodes, ["out", "v%2edd"]);
            assert_eq!(e[3].nodes, ["out", "0"]);
            assert_eq!(e[4].nodes, ["xtop.mid", "rail"]);
        }
        Ok(())
    }

    #[test]
    fn implicit_multiplier_obeys_argument_order_without_shadowing_local_m() -> Result<()> {
        // The local m belongs to a descendant. Declaring it on leaf itself
        // would make the two calls override a formal instead of replicating.
        let t = template(
            ".param copies=5
             .subckt outer p
              .subckt leaf p copies=1
              .subckt unit n
              .param m=60
              R1 n 0 m
              .ends
              Xr p unit
              C1 p 0 plate m=0
              C2 p 0 plate m={copies}
              .model plate C(cap=1p)
              .ends
              Xa p leaf copies=2 m=copies
              Xb p leaf m=copies copies=2
             .ends
             Xtop out outer m=3",
        )?;
        for deck in [t.point(0)?, t.point_flat(0)?] {
            let e = deck.elements();
            assert_eq!(e[0].args, ["10"]);
            assert_eq!(e[1].args, ["xtop.xa.plate", "m", "0"]);
            assert_eq!(e[2].args, ["xtop.xa.plate", "m", "12"]);
            assert_eq!(e[3].args, ["4"]);
            assert_eq!(e[4].args, ["xtop.xb.plate", "m", "0"]);
            assert_eq!(e[5].args, ["xtop.xb.plate", "m", "30"]);
        }
        Ok(())
    }

    #[test]
    fn duplicate_subcircuit_calls_match_flat() -> Result<()> {
        check_duplicate_calls("X1 a cell\nX2 b cell", "x1.r1")
    }

    #[test]
    fn duplicate_subcircuit_calls_match_flat_for_nested_children() -> Result<()> {
        check_duplicate_calls("X0 a wrapper\nX1 a wrapper\nX2 b wrapper", "x1.xchild.r1")
    }

    #[test]
    fn duplicate_sites_follow_card_order_across_runs_without_flattening() -> Result<()> {
        for (cards, kind, name) in [
            (
                "R.1 p 0 10\nW1 p 0 V1 swt\nr.1 p 0 20\nw1 p 0 V1 swt",
                "resistor",
                "r%2e1",
            ),
            (
                "W1 p 0 V1 swt\nR.1 p 0 10\nw1 p 0 V1 swt\nr.1 p 0 20",
                "W instance",
                "w1",
            ),
            ("C1 p 0 1p\nR1 p 0 10\nc1 p 0 2p", "capacitor", "c1"),
        ] {
            let t = located_array(cards)?;
            let compact = t.elaborate(t.grid(), 0, true, &[], None)?;
            let flat = t.elaborate(t.grid(), 0, false, &[], None)?;
            let duplicate = compact.first_duplicate_element();
            assert_eq!(duplicate, flat.first_duplicate_element());
            let (actual, first, second) = duplicate.unwrap();
            assert_eq!(actual, format!("x%2ea%25.{name}"));
            assert_eq!(first.unwrap().to_string(), "array.sp:2");
            assert_eq!(second.unwrap().to_string(), "array.sp:4");
            let diagnostic = format!("array.sp:4: duplicate {kind} {actual} in the same scope (first defined at array.sp:2)");
            assert_eq!(t.point(0).unwrap_err().to_string(), diagnostic);
            assert_eq!(t.point_flat(0).unwrap_err().to_string(), diagnostic);
            assert!(compact.flat_view.get().is_none());
        }
        Ok(())
    }

    #[test]
    fn duplicate_model_keys_are_checked_even_in_unused_cells() -> Result<()> {
        let text = ".subckt cell p\n.model cm c(cj=1 cj=2)\n.ends";
        let err = located_template(text).err().expect("duplicate CJ accepted");
        assert_eq!(
            err.to_string(),
            "array.sp:2: .model cm: duplicate model parameter cj"
        );
        let valid = text.replace("cj=1 cj=2", "cj={density}");
        located_template(&valid)?.point(0)?;
        let cells = format!("{valid}\nXa a cell density=1\nXb b cell density=2");
        let deck = located_template(&cells)?.point(0)?;
        assert_eq!(deck.models["xa.cm"].value("cj"), Some(1.));
        assert_eq!(deck.models["xb.cm"].value("cj"), Some(2.));
        Ok(())
    }

    #[test]
    fn late_hierarchy_errors_match_flat_diagnostics_exactly() -> Result<()> {
        for (cards, expected) in [
            (
                "R1 p 0 {1+",
                "array.sp:2: expression syntax: unclosed group",
            ),
            (
                "V.S p 0 1\nv.s p 0 2",
                "array.sp:3: duplicate element x%2ea%25.v%2es in the same scope (first defined at array.sp:2)",
            ),
            (
                "R1 p 0 10\n.ic v(missing)=1",
                "array.sp:3: unknown .ic node x%2ea%25.missing",
            ),
            (
                "R1 p 0 10\n.nodeset v(missing)=1",
                "unknown .nodeset node x%2ea%25.missing",
            ),
            (
                "D1 p 0 missing",
                "array.sp:2: d1 p 0 missing: unknown model missing",
            ),
            (
                ".model rm r(r=1 res=2)",
                "array.sp:2: duplicate resistor model parameter res",
            ),
            (
                "D1 p 0 junction area=1 area=2",
                "array.sp:2: duplicate instance parameter area",
            ),
            (
                "R1 p 0 {missing}",
                "array.sp:2: r1 p 0 {missing}: undefined parameter missing",
            ),
        ] {
            let t = located_array(cards)?;
            let diagnostic = |point: Result<SpiceDeck>| {
                let err = point
                    .and_then(|deck| {
                        let result = unsafe { deck.build_circuit() };
                        assert!(deck.flat_view.get().is_none());
                        result
                    })
                    .expect_err("invalid deck accepted");
                let crate::api::AmsError::ProtocolViolation(msg) = err else {
                    panic!("unexpected error: {err}");
                };
                msg
            };
            assert_eq!(diagnostic(t.point_flat(0)), expected, "{cards}");
            assert_eq!(diagnostic(t.point(0)), expected, "{cards}");
        }
        Ok(())
    }

    #[test]
    fn large_bound_array_matches_flat_dc_and_every_transient_stage_bitwise() -> Result<()> {
        use crate::{mock_fixture::mock_mos, Config, Simulator};

        let mut text = String::from(
            ".global supply
             .model device mos4
             .subckt load g d rd=0
             M1 d g 0 gnd device rd={rd}
             Vsense tap d 0
             C1 tap 0 1p
             R1 tap 0 1k
             .ends
             .subckt pair gate r=100
             Rfeed supply net.a {r}
             Xa gate net.a load rd=10
             Xb gate net.a load
             Rtail net.a 0 2k
             .ends
             Vdd supply 0 1
             Vg gate 0 pwl(0 0.5 1n 0.8)\n",
        );
        for i in 0..256 {
            writeln!(text, "X{i} gate pair r={}", 100 + i % 4).unwrap();
        }
        let t = template(&text)?;
        let mut compact = t.point(0)?;
        let mut flat = t.point_flat(0)?;
        assert_eq!(compact.elements.len(), 2);
        assert_eq!(compact.expansion.element_count(), 2560);
        assert!(compact.first_duplicate_element().is_none());
        for deck in [&mut compact, &mut flat] {
            deck.libraries.push(mock_mos().into());
        }

        let solve = |deck: &SpiceDeck, workers| -> Result<Vec<Vec<u64>>> {
            let circuit = unsafe { deck.build_circuit()? };
            circuit.set_osdi_workers(workers);
            let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            let dc = circuit.dc(0., &Backend::Auto)?;
            let output = circuit.node("x255.net%2ea").unwrap();
            let mut trace = vec![bits(&dc)];
            let cfg = Config {
                osdi_workers: workers,
                initial_step: 1e-10,
                max_step: 1e-10,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit, cfg, vec![], true)?;
            let stop = 5e-10;
            while sim.time < stop {
                let (step, _) = sim.step(stop)?;
                trace.push(bits(&[step.start, step.middle, step.end]));
                trace.push(bits(&step.first));
                trace.push(bits(&step.stage));
                trace.push(bits(&step.last));
            }
            assert_ne!(sim.voltage(output).to_bits(), dc[output.0].to_bits());
            Ok(trace)
        };
        let expected = solve(&flat, 1)?;
        for (deck, workers) in [
            (&compact, 1),
            (&compact, 4),
            (&compact, 8),
            (&compact, 20),
            (&flat, 20),
        ] {
            let actual = solve(deck, workers)?;
            assert_eq!(actual.len(), expected.len());
            for (i, (a, b)) in actual.iter().zip(&expected).enumerate() {
                assert_eq!(a, b, "trace row {i}, workers={workers}");
            }
        }
        assert!(compact.flat_view.get().is_none());
        assert_same_elements(&compact, &flat);
        Ok(())
    }

    fn check_flat_reference(hierarchy: &str, flat: &str) -> Result<()> {
        let t = template(hierarchy)?;
        let reference = template(flat)?.point_flat(0)?;
        let solve = |deck: &SpiceDeck, workers| -> Result<Vec<u64>> {
            let mut circuit = unsafe { deck.build_circuit()? };
            circuit.set_osdi_workers(workers);
            let x = circuit.operating_point(None, None, &Backend::Auto)?;
            Ok(x.into_iter().map(f64::to_bits).collect())
        };
        let expected = solve(&reference, 1)?;
        for deck in [t.point(0)?, t.point_flat(0)?] {
            for workers in [1, 20] {
                assert_eq!(solve(&deck, workers)?, expected);
            }
            // The independent deck has different instance names. Check each
            // device in stamp order so compensating errors cannot cancel.
            assert_eq!(deck.elements().len(), reference.elements().len());
            for (a, b) in deck.elements().iter().zip(reference.elements()) {
                assert_eq!(
                    (a.kind, &a.nodes, &a.args, a.multiplier.to_bits()),
                    (b.kind, &b.nodes, &b.args, b.multiplier.to_bits()),
                    "{}",
                    a.name
                );
            }
        }
        Ok(())
    }

    #[test]
    fn deep_shadowing_matches_flat_at_one_and_twenty_workers() -> Result<()> {
        const DEPTH: usize = 32;
        let mut hierarchy = String::from(".param seed=3 gain=99 z=900\nV1 p 0 1\n");
        for i in 0..DEPTH {
            writeln!(hierarchy, ".subckt level{i} p gain=1000\n.param gain=5").unwrap();
        }
        // Both the override and the free gain in leaf see the relay's
        // gain. The forward z shadows root z.
        hierarchy.push_str(
            ".subckt leaf p offset=0
             .param sum={z+gain+offset} z={seed}
             Rleaf p 0 {sum}
             .ends
             .subckt relay p gain=200
             Xleaf p leaf offset={gain+1}
             .ends
             Xrelay p relay\n",
        );
        for i in (0..DEPTH).rev() {
            writeln!(hierarchy, "Rlocal p 0 {{gain}}\n.ends").unwrap();
            if i > 0 {
                writeln!(hierarchy, "Xnext p level{i} gain={{gain+1}}").unwrap();
            }
        }
        hierarchy.push_str("Xa p level0\nXb p level0 gain={gain+1}");
        let mut flat = String::from("V1 p 0 1\n");
        // Preserve the independent flat oracle's card sequence. Assign
        // names so that Rlocal precedes Xnext at each scope when folded.
        for (cell, start) in [5, 100].into_iter().enumerate() {
            let deepest = start + DEPTH - 1;
            writeln!(flat, "R{cell}leaf p 0 {}", 3 + 200 + 201).unwrap();
            for gain in (start..=deepest).rev() {
                writeln!(flat, "R{cell}{:02} p 0 {gain}", gain - start).unwrap();
            }
        }
        check_flat_reference(&hierarchy, &flat)
    }

    #[test]
    fn thousand_nested_mos_instances_match_flat_at_one_and_twenty_workers() -> Result<()> {
        let common = ".model nch __cli_nmos1 vto=0.45 kp=100u\nVd d 0 1\nVg g 0 1.2\n";
        let mut flat = common.to_owned();
        let mut hierarchy = common.to_owned();
        for i in 0..1000 {
            writeln!(hierarchy, ".param p{i}={i}").unwrap();
        }
        hierarchy.push_str(
            ".subckt cell d g size=1
             .subckt fet d g
             .param width={size+p999}
             M1 d g 0 0 nch w={width/1000000000} l=1u
             .ends
             Xm d g fet
             .ends\n",
        );
        for i in 0..1000 {
            writeln!(hierarchy, "X{i} d g cell size={i}").unwrap();
            let width = (i + 999) as f64 / 1e9;
            writeln!(flat, "M{i} d g 0 0 nch w={width} l=1u").unwrap();
        }
        check_flat_reference(&hierarchy, &flat)
    }

    #[test]
    fn specialization_distinguishes_inherited_signed_zero_and_reuses_equal_scopes() -> Result<()> {
        let deck = template(
            ".subckt outer p a=0
             .subckt inner p b=1
             I1 p 0 {a}
             .ends
             Xinner p inner
             .ends
             Xa p outer
             Xb p outer a=-0
             Xc p outer a=0",
        )?
        .point(0)?;
        assert_eq!(deck.expansion.parameters.len(), 2);
        for (element, expected) in deck.elements().iter().zip(["0", "-0", "0"]) {
            assert_eq!(element.args, [expected]);
        }
        Ok(())
    }

    #[test]
    fn dotted_instance_and_nested_path_have_independent_internal_nodes() -> Result<()> {
        let t = SpiceTemplate::from_lines(
            ".subckt leaf a
            R1 a m 1k
            R2 m 0 1k
            .ends
            .subckt parent a
            X2 a leaf
            .ends
            V1 a 0 2
            V2 b 0 6
            X1 a parent
            X1.X2 b leaf
            V3 x1.x2.m 0 8
            X1%2eX2 x1.x2.m leaf"
                .lines()
                .map(|s| SpiceLine {
                    text: s.trim().into(),
                    source: None,
                })
                .collect(),
        )?;
        for deck in [t.point(0)?, t.point_flat(0)?] {
            let c = unsafe { deck.build_circuit()? };
            let x = c.dc(0., &Backend::Auto)?;
            for (name, expected) in [("x1.x2.m", 8.), ("x1%2ex2.m", 3.), ("x1%252ex2.m", 4.)] {
                assert_eq!(x[c.node(name).unwrap().0], expected);
            }
        }
        Ok(())
    }

    #[test]
    fn nested_templates_preserve_bindings_card_order_and_source_edits() -> Result<()> {
        let text = ".global rail
            .subckt pair p r=1k
            .model junction d(is=1e-14)
            .subckt load a
            Rload a mid {r}
            Dload mid gnd junction
            Iload mid rail 1u ac 0 -45
            .ends
            Rfeed p local 10
            Xload local load
            .ic v(local)=0.2
            Vtap tap local 0.01
            Rtap tap rail 2k
            .ends
            Vrail rail 0 1
            Xa rail pair
            Rsep rail 0 12k
            Xb rail pair r=2k
            Xc rail pair
            Iend rail 0 1u ac 2 30";
        let t = SpiceTemplate::from_lines(
            text.lines()
                .enumerate()
                .map(|(i, line)| SpiceLine {
                    text: line.trim().into(),
                    source: Some(SourceLine {
                        file: std::path::Path::new("array.sp").into(),
                        line: i + 1,
                    }),
                })
                .collect(),
        )?;
        let soa = t.point(0)?;
        let flat = t.point_flat(0)?;
        assert_eq!(soa.expansion.templates.len(), 3);
        assert_eq!(soa.expansion.runs.len(), 9);
        assert_eq!(soa.elements.len(), 3);
        assert_eq!(soa.ic, flat.ic);
        assert_eq!(soa.ac_sources, flat.ac_sources);
        let circuit = unsafe { soa.build_circuit()? };
        assert!(soa.flat_view.get().is_none());
        let reference = unsafe { flat.build_circuit()? };
        let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(
            bits(circuit.dc(0., &Backend::Auto)?),
            bits(reference.dc(0., &Backend::Auto)?)
        );

        assert_eq!(soa.elements().len(), flat.elements().len());
        for (a, b) in soa.elements().iter().zip(flat.elements()) {
            assert_eq!(
                (&a.name, &a.nodes, &a.args, a.kind, a.ac, &a.location),
                (&b.name, &b.nodes, &b.args, b.kind, b.ac, &b.location)
            );
        }
        let d = &soa.elements()[3];
        assert_eq!(d.name, "xa.xload.dload");
        assert_eq!(d.nodes, ["xa.xload.mid", "0"]);
        assert_eq!(d.args, ["xa.junction"]);
        let mut edited = soa.clone();
        edited.set_dc_source("XB.XLOAD.ILOAD", 2e-6)?;
        let find = |deck: &SpiceDeck| {
            deck.elements()
                .iter()
                .find(|e| e.name == "xb.xload.iload")
                .unwrap()
                .args
                .clone()
        };
        assert_eq!(find(&soa), ["1u"]);
        assert_eq!(find(&edited), ["0.000002"]);
        let mut flat_edited = flat;
        flat_edited.set_dc_source("xb.xload.iload", 2e-6)?;
        assert_eq!(
            bits(unsafe { edited.build_circuit()? }.dc(0., &Backend::Auto)?),
            bits(unsafe { flat_edited.build_circuit()? }.dc(0., &Backend::Auto)?)
        );
        Ok(())
    }
}
