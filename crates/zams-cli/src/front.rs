//! Specialize conditional subcircuits before the ordinary solver netlist pass.
//! Each invocation retains its SPICE instance name and local model namespace.
use crate::{
    cards::{
        lowercase, split, CardCache, Cards, Directive, Include, IncludePaths, IncludeSite,
        IncludeTarget,
    },
    deck::{DcList, LibraryRequest},
    devices::Extra,
    expr::Expr,
    measure::Measure,
    Result,
};
use std::io::Write as _;
use std::{
    borrow::Cow,
    cell::{OnceCell, RefCell},
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    fmt::Write as _,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};
use zams_solve::{
    parse_spice_lines, SeriesBranchMode, SourceLine, SpiceConditions, SpiceDeck, SpiceLine,
    SpiceTemplate, SweepGrid,
};

pub(crate) mod analysis_cards;
pub(crate) mod bins;
pub(crate) use bins::base as mos_family;
mod draws;
pub(crate) use draws::{DrawKey, DrawLedger, DrawSites};
mod capacitor;
mod diode;
mod initial;
pub(crate) use initial::{has_inline_ic, passive_fields, startup_directive, Startup};
mod functions;
use functions::Functions;
pub(super) use functions::{
    arguments as function_arguments, mixed_functions, MixedCard, MixedConditions,
};
pub(crate) mod parameters;
pub(crate) use parameters::visit_assignments;
use parameters::{assignment_keys, split_assignments};
mod passive;
pub(crate) mod psp;
mod resistor;
mod scoped_env;
mod storage;
pub(crate) use scoped_env::ParameterLookup;
use scoped_env::ScopedEnv;
mod sources;
mod statistics;
mod subcircuits;
use crate::spectre::{
    sampling::Replay,
    statistics::{Trial, Variation},
};
pub(crate) use sources::Sources;
pub(crate) use statistics::{sample_hierarchy, sampled_overrides};
pub(crate) use subcircuits::{global_node_devices, lexical_scopes, ReferenceHierarchy};
mod instance;
pub(crate) mod views;
mod w;
use instance::{bipolar_instance, instance_text, mos_header, scale_geometry};

type Env = BTreeMap<String, f64>;
type IncludeSites = Vec<(IncludeSite, Rc<ParsedInclude>)>;
type IncludeKey = (Arc<Path>, String, bool);

struct ParsedInclude {
    lines: Arc<[SpiceLine]>,
    control_sites: BTreeSet<IncludeSite>,
    params: Parameters,
    parameters_only: bool,
    used_random_draw: bool,
    inputs: BTreeSet<PathBuf>,
    paths: IncludePaths,
}

// A selected file can contain eager includes before its next guarded card.
// Walk back through the cards that led here, skipping sibling selections.
fn conditional_cycle(
    active: &[(IncludeSite, Rc<ParsedInclude>)],
    site: &IncludeSite,
) -> Option<String> {
    let mut child = site;
    let mut targets = Vec::new();
    for (parent, file) in active.iter().rev() {
        if let Some(path) = file.paths.get(child) {
            targets.extend(path.iter().rev().cloned());
            child = parent;
            if child == site {
                targets.reverse();
                return crate::cards::include_cycle(&targets, targets.first()?);
            }
        }
    }
    None
}

// The directive lookup avoids filesystem work on repeated instances. The
// target lookup also shares syntax across callers and alternate spellings.
#[derive(Default)]
struct IncludeCache {
    directives: BTreeMap<IncludeKey, Rc<ParsedInclude>>,
    files: BTreeMap<(IncludeTarget, bool), Rc<ParsedInclude>>,
    syntax: CardCache,
}

impl IncludeCache {
    fn for_cards(cards: &Cards) -> Rc<RefCell<Self>> {
        Rc::new(RefCell::new(Self {
            syntax: cards.preloaded.clone(),
            ..Default::default()
        }))
    }

    fn parsed(&self, cards: Cards) -> Result<Rc<ParsedInclude>> {
        let block = Block::indexed(&mut cards.lines.iter(), None, &self.syntax.bins)?;
        Ok(Rc::new(ParsedInclude {
            parameters_only: block.lines.is_empty() && block.children.is_empty(),
            used_random_draw: block.used_random_draw,
            params: block.params,
            lines: cards.lines.into(),
            control_sites: cards.control_sites,
            inputs: cards.inputs,
            paths: cards.include_paths.unwrap_or_default(),
        }))
    }

    fn load(&mut self, line: &SpiceLine) -> Result<Rc<ParsedInclude>> {
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let key = (
            origin.file.clone(),
            line.text.clone(),
            self.syntax.sourcepath.confined(origin),
        );
        if let Some(file) = self.directives.get(&key) {
            return Ok(file.clone());
        }
        let include = Include::search(&line.text, origin, &self.syntax.sourcepath)?;
        let target = (include.target.clone(), include.confined);
        let file = if let Some(file) = self.files.get(&target) {
            // A different caller may close a cycle through an eager child.
            if file.inputs.contains(origin.file.as_ref()) {
                Cards::included(&include, &mut self.syntax)?;
            }
            file.clone()
        } else {
            let cards = Cards::included(&include, &mut self.syntax)?;
            let file = self.parsed(cards)?;
            self.files.insert(target, file.clone());
            file
        };
        self.directives.insert(key, file.clone());
        Ok(file)
    }
}

// Older solver builds fold M into the waveform only. Check the public
// replacement-bias contract once, since the two versions share a crate version.
pub(crate) fn solver_scales_current_bias() -> bool {
    static SCALES: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        let mut deck = zams_solve::parse_spice_str("current bias\nItest 0 p 0 m=2", None)
            .expect("valid current source");
        deck.set_dc_source("itest", 1.)
            .expect("known current source");
        crate::deck::dc_source_value(&deck.elements()[0].args) == Some(2.)
    });
    *SCALES
}

type ParsedDeck = (
    SpiceDeck,
    Vec<crate::devices::LocatedExtra>,
    Vec<Measure>,
    Vec<crate::four::Request>,
    Vec<crate::soa::Monitor>,
    ModelRouter,
    crate::rf::Deck,
    Option<DcList>,
    Env,
    Vec<(String, String)>,
    Startup,
);

// Keep the list inside one deck point so the DC solver can continue from
// each bias to the next, including repeated values and direction changes.
pub(super) fn dc_list_args<'a>(cmd: &str, args: &'a str) -> Option<(&'a str, &'a str)> {
    if !cmd.eq_ignore_ascii_case(".dc") {
        return None;
    }
    let (source, rest) = split(args);
    let (kind, values) = split(rest);
    kind.eq_ignore_ascii_case("list")
        .then_some((source, values))
}

// A mixed DC sweep needs a fresh deck at each resistance. SPICE
// lists the fast axis first, with the outer axis in fields 4..8.
pub(super) fn mixed_dc_axes(fields: &[&str]) -> bool {
    let source = |name: &str| name.starts_with(['v', 'V', 'i', 'I']);
    let resistor = |name: &str| name.starts_with(['r', 'R']);
    fields.len() == 8
        && !fields[1].eq_ignore_ascii_case("list")
        && ((source(fields[0]) && resistor(fields[4]))
            || (resistor(fields[0]) && source(fields[4])))
}

// Select active cards before lowering a sweep. Keep the order across
// conditional sections and includes, including repeated analyses.
pub(super) fn selected_dc(cards: &Cards, seed: u64) -> Result<Vec<SpiceLine>> {
    select_dc(cards, DrawKey::new(seed, 0))
}

fn select_dc(cards: &Cards, key: DrawKey) -> Result<Vec<SpiceLine>> {
    if !cards.lines.iter().any(|line| {
        let cmd = split(&line.text).0;
        crate::cards::is_include(cmd) || cmd.eq_ignore_ascii_case(".dc")
    }) {
        return Ok(Vec::new());
    }
    let mut root = Block::indexed(&mut cards.lines.iter(), None, &cards.preloaded.bins)?;
    root.sourcepath = Some(&cards.preloaded.sourcepath);
    let grid = GridPlan::from_lines(&root.params.defs, root.grid_lines.iter().copied(), key)?;
    // A later include can change the temperature seen by an earlier guard.
    // Settle it as for point elaboration before choosing the sweep to lower.
    let mut initial = Env::new();
    if root.needs_temperature_pass() {
        let data = Expansion {
            include_cache: IncludeCache::for_cards(cards),
            seed: key,
            ..Default::default()
        };
        let settled = data.temperature_declarations(&root, &initial, &mut BTreeSet::new())?;
        if let Some(temp) = settled.operating {
            initial.insert("temper".into(), temp);
        }
    }
    let [selected, _] = grid.select_declarations(&root, key, initial)?.sections;
    let active = Block::read(&mut selected.iter(), None)?;
    Ok(active
        .lines
        .into_iter()
        .filter(|line| split(&line.text).0.eq_ignore_ascii_case(".dc"))
        .cloned()
        .collect())
}

pub(super) struct DcRow<'a> {
    pub source: &'a str,
    pub preceding: &'a [Vec<f64>],
    pub value: f64,
}

/// Enabled only by sim, and only for points requesting a topology change.
pub(super) struct TransientOptions {
    fold: bool,
    lump_caps: bool,
    profile_lumping: bool,
    fmax: Option<f64>,
    workers: usize,
    extraction: Option<Arc<crate::rc::Network>>,
    outputs: Observations,
    // DeckPlan borrows the template immutably. The sequential transient
    // driver consumes this point's replacement extraction before stamping.
    result: std::sync::Mutex<OptimizationStats>,
}

#[derive(Default)]
pub(super) struct OptimizationStats {
    pub cap_count: usize,
    pub caps: usize,
    pub parallel_caps: usize,
    coupling_caps: usize,
    lumped_caps: usize,
    pub floating_stubs: usize,
    pub mos: usize,
    pub eliminated: usize,
    pub branches: (usize, usize),
    pub network: Option<crate::rc::Network>,
}

impl TransientOptions {
    pub fn new(
        fold: bool,
        fmax: Option<f64>,
        workers: usize,
        extraction: Option<Arc<crate::rc::Network>>,
    ) -> Self {
        Self {
            fold,
            lump_caps: false,
            profile_lumping: false,
            fmax,
            workers,
            extraction,
            outputs: Observations::default(),
            result: Default::default(),
        }
    }

    pub fn enable_mx_lumping(&mut self, reduced_newton: bool, profile: bool) {
        self.lump_caps = self.fold && self.fmax.is_some() && reduced_newton;
        self.profile_lumping = self.lump_caps && profile;
    }

    pub fn preserve_all(&mut self) {
        self.outputs.all = true;
    }

    pub fn protect_outputs(&mut self, probes: &[crate::deck::Probe], all: bool) {
        self.outputs.all |= all;
        for probe in probes {
            match probe {
                crate::deck::Probe::Device(_) => self.outputs.all = true,
                crate::deck::Probe::Voltage(n) => {
                    self.outputs.nodes.insert(n.clone());
                }
                crate::deck::Probe::Current(n) => {
                    // A terminal or branch selector can be an alias of a
                    // device, including one below a subcircuit boundary.
                    if n.contains([':', '#', '%']) {
                        self.outputs.all = true;
                    } else {
                        self.outputs.currents.insert(n.clone());
                    }
                }
            }
        }
    }
}

#[derive(Default)]
struct Observations {
    all: bool,
    nodes: BTreeSet<String>,
    currents: BTreeSet<String>,
}

impl Observations {
    fn signal(&mut self, label: &str, node: impl Fn(&str) -> String) {
        let Some((kind, body)) = label.strip_suffix(')').and_then(|s| s.split_once('(')) else {
            self.all = true;
            return;
        };
        if kind.eq_ignore_ascii_case("v") {
            self.nodes.extend(body.split(',').map(|n| node(n.trim())));
        } else {
            // A scoped current can use a device alias, a terminal suffix
            // or an ngspice branch name. Keep every potential contributor.
            self.all = true;
        }
    }

    // The card reader validates and discards advisory output cards. Recover
    // them from the root and included files, including continuation lines.
    fn advisory_cards(
        &mut self,
        inputs: &BTreeSet<PathBuf>,
        mismatch_bins: &mut HashMap<Rc<str>, Option<bool>>,
    ) {
        for path in inputs {
            let Ok(src) = std::fs::read(path) else {
                self.all = true;
                return;
            };
            let mut output = false;
            let mut depth = crate::cards::SpiceDepth::default();
            let check_bins = !mismatch_bins.is_empty();
            let mut sky_bin = None;
            for line in String::from_utf8_lossy(&src).lines() {
                if !output && sky_bin.is_none() && line.trim_start().starts_with('+') {
                    continue;
                }
                let text = crate::cards::physical_card(line, None);
                if text.is_empty() || text.starts_with('*') {
                    continue;
                }
                let (cmd, args) = split(text);
                // Only selected nominal bins with a mult dependency need
                // their original expressions checked. Skip all other tails.
                if check_bins && !text.starts_with('+') {
                    sky_bin = if cmd.eq_ignore_ascii_case(".model") {
                        mismatch_bins.get_mut(lowercase(split(args).0).as_ref())
                    } else {
                        None
                    };
                }
                if let Some(valid) = sky_bin.as_deref_mut() {
                    let fields = text
                        .strip_prefix('+')
                        .unwrap_or_else(|| model_parts(args).1);
                    if reads_multiplier(fields) {
                        *valid.get_or_insert(true) &= mismatch_terms_only(fields);
                    }
                }
                let args = if let Some(rest) = text.strip_prefix('+') {
                    if !output {
                        continue;
                    }
                    rest
                } else {
                    let at_root = depth.at_root(cmd);
                    output = matches!(
                        lowercase(cmd).as_ref(),
                        ".save" | ".probe" | ".print" | "save" | "write" | "print" | "plot"
                    );
                    if !output {
                        continue;
                    }
                    if !at_root {
                        // The discarded directive no longer carries its call path.
                        self.all = true;
                        return;
                    }
                    args
                };
                let mut any = false;
                for token in crate::deck::probe::list(args).flat_map(str::split_whitespace) {
                    if matches!(lowercase(token).as_ref(), "tran" | "dc" | "ac" | "op") {
                        continue;
                    }
                    any = true;
                    self.signal(token, str::to_ascii_lowercase);
                }
                self.all |= !any;
            }
        }
    }

    fn observe(
        &mut self,
        deck: &SpiceDeck,
        extra: &[crate::devices::LocatedExtra],
        rf: &crate::rf::Deck,
        measures: &[Measure],
    ) {
        use crate::devices::Control;
        self.all |= deck.noise.is_some()
            || deck.sens.is_some()
            || !rf.hb_readouts.is_empty()
            || deck
                .options
                .keys()
                .any(|k| k.starts_with("trannoise_") || k == "savecurrents");
        self.nodes
            .extend(deck.ic.keys().chain(deck.nodeset.keys()).cloned());
        for signal in measures.iter().flat_map(Measure::signals).flatten() {
            self.signal(&signal.label(), str::to_owned);
        }
        self.nodes
            .extend(rf.ports.iter().flat_map(|p| p.pins.iter().cloned()));
        self.nodes
            .extend(rf.lines.iter().flat_map(|p| p.pins.iter().cloned()));
        self.nodes
            .extend(rf.nports.iter().flat_map(|p| p.pins.iter().cloned()));
        for (device, _) in extra {
            match device {
                Extra::FileSource { pins, .. } | Extra::Resistor(_, pins, _) => {
                    self.nodes.extend(pins.clone())
                }
                Extra::Mos1(pins, ..) => self.nodes.extend(pins.clone()),
                Extra::Nodeset(n, _) => {
                    self.nodes.insert(n.clone());
                }
                Extra::Laplace { p, n, input, .. } => {
                    self.nodes.extend([p.clone(), n.clone()]);
                    self.nodes.extend(input.clone());
                }
                Extra::Linear {
                    p,
                    n,
                    control: Control::Voltage { p: a, n: b, .. },
                    ..
                } => {
                    self.nodes
                        .extend([p.clone(), n.clone(), a.clone(), b.clone()]);
                }
                Extra::Behavior { p, n, expr, .. } => {
                    self.nodes.extend([p.clone(), n.clone()]);
                    expr.clone()
                        .bind(&mut |term| {
                            match term {
                                Expr::Voltage(a, b) => self.nodes.extend([a.clone(), b.clone()]),
                                Expr::Current(_) => self.all = true,
                                _ => (),
                            }
                            Ok(term.clone())
                        })
                        .expect("infallible probe visitor");
                }
                Extra::CurrentSwitch { .. } | Extra::Linear { .. } => self.all = true,
                Extra::Mutual(..) => (),
            }
        }
    }
}

impl Template<'_> {
    pub(super) fn enable_optimizations(&mut self, options: TransientOptions) -> Result<()> {
        self.configure_transient(Arc::new(options))
    }

    fn configure_transient(&mut self, options: Arc<TransientOptions>) -> Result<()> {
        match &mut self.body {
            Body::Alter { cases, .. } => {
                for (_, case) in cases {
                    case.configure_transient(options.clone())?;
                }
            }
            Body::Native { .. } => {
                // One private definition per invocation lets the post-bind
                // pass edit a single call without changing its siblings.
                let root = Block::indexed(
                    &mut self.cards.spice_lines()?.iter(),
                    None,
                    &self.cards.preloaded.bins,
                )?;
                self.body = Self::specialized(root, self.draw_key(0), self.cards, true, 0)?;
            }
            _ => (),
        }
        self.transient = Some(options);
        Ok(())
    }

    pub(super) fn take_optimizations(&self, point: usize) -> Result<OptimizationStats> {
        let (case, _, _) = self.case(point)?;
        Ok(std::mem::take(
            &mut *case.transient.as_ref().unwrap().result.lock().unwrap(),
        ))
    }
}

#[derive(Default)]
struct CouplingNode {
    blocked: bool,
    non_minimum: bool,
    cmos: bool,
    total: f64,
}

// Nominal BSIM4 pin loads for the MX budget only. The PEX capacitors
// exclude the device's gate, overlap and junction capacitances. Use the
// selected bin and SI geometry before parallel folding. No extra device
// capacitance is stamped into the circuit.
fn bsim4_pin_loads(card: &zams_solve::ModelCard, args: &[[String; 2]]) -> [f64; 4] {
    let geometry = |key: &str| {
        args.iter()
            .find(|[k, _]| k == key)
            .and_then(|[_, v]| crate::expr::scalar(v).ok())
            .unwrap_or(0.)
    };
    let model = |key: &str| {
        card.numeric
            .iter()
            .rev()
            .find(|(k, _)| k == key)
            .map(|(_, v)| *v)
    };
    let (w, l) = (geometry("w"), geometry("l"));
    if !(w > 0. && l > 0.) || geometry("nf") > 1. {
        return [0.; 4];
    }
    let oxide = match (model("toxe"), model("epsrox")) {
        (Some(t), Some(k)) if t > 0. && k > 0. => 8.8541878128e-12 * k * w * l / t,
        _ => 0.,
    };
    let overlap = |key| w * (model(key).unwrap_or(0.) + model("cf").unwrap_or(0.));
    let (gd, gs) = (overlap("cgdo"), overlap("cgso"));
    let junction = |area, perimeter, cj, side, gate| {
        let p = geometry(perimeter);
        let field = if model("permod") == Some(1.) {
            (p - w).max(0.)
        } else {
            p
        };
        geometry(area) * model(cj).or_else(|| model("cjs")).unwrap_or(0.)
            + field * model(side).or_else(|| model("cjsws")).unwrap_or(0.)
            + w * model(gate).or_else(|| model("cjswgs")).unwrap_or(0.)
    };
    [
        gd + junction("ad", "pd", "cjd", "cjswd", "cjswgd"),
        oxide + gd + gs,
        gs + junction("as", "ps", "cjs", "cjsws", "cjswgs"),
        0.,
    ]
}

#[derive(Default)]
struct BoundLayout {
    fold: bool,
    paths: HashMap<String, String>,
    blocked: HashSet<String>,
    masters: HashMap<String, String>,
    multipliers: HashMap<String, f64>,
    ports: BTreeSet<String>,
    mim: BTreeMap<String, Vec<String>>,
    sky_mos: HashMap<String, Vec<String>>,
    selected_bins: HashMap<String, Rc<str>>,
    outputs: Observations,
    mismatch: bool,
}

fn reads_multiplier(text: &str) -> bool {
    let separator = |c: char| !c.is_ascii_alphanumeric() && c != '_';
    text.split(separator).any(|word| {
        if !word.eq_ignore_ascii_case("mult") && !word.eq_ignore_ascii_case("m") {
            return false;
        }
        let offset = word.as_ptr() as usize - text.as_ptr() as usize;
        let rest = text[offset + word.len()..].trim_start();
        !rest.starts_with('=') || rest.starts_with("==")
    })
}

// An identity assignment to the primitive's copy count is safe. In
// particular, do not extend this exception to W, NF, or even m={2*mult}.
fn forwards_copies(args: &str) -> bool {
    let Ok((pos, defs)) = instance::device_header(args) else {
        return false;
    };
    pos.len() == 5 && defs.iter().all(|(key, rhs)| {
        !reads_multiplier(rhs)
            || (matches!(key.as_str(), "m" | "mult" | "$mfactor")
                && matches!(Expr::parse(rhs), Ok(Expr::Name(name)) if matches!(name.as_str(), "m" | "mult")))
    })
}

// In the nominal SKY130 cards, each mult read is inside the correction
// in "constant + slope_spectre * correction". Reject incomplete or
// unfamiliar expressions. record_bins also checks the bound slopes.
fn mismatch_terms_only(fields: &str) -> bool {
    fn gated(expr: Expr) -> bool {
        let Expr::Op(add, base, correction) = expr else {
            return false;
        };
        let Expr::Op(mul, gate, _) = *correction else {
            return false;
        };
        add == "+"
            && base.constant_value().is_ok()
            && mul == "*"
            && matches!(*gate, Expr::Name(ref name) if name.ends_with("_slope_spectre"))
    }
    let mut found = false;
    visit_model_params(fields, |_, rhs| {
        let value = rhs.join(" ");
        if !reads_multiplier(&value) {
            return Ok(());
        }
        if !gated(Expr::parse(&value)?) {
            return Err("unprotected multiplier".into());
        }
        found = true;
        Ok(())
    })
    .is_ok()
        && found
}

// Only scalar two-terminal primitives have a known parallel law here.
// In particular a TABLE or a model name must not pass as a linear value.
fn mim_branch(text: &str) -> Option<(&str, &str, &str, f64)> {
    let mut words = terminal_fields(text);
    let (name, p, n) = (words.next()?, words.next()?, words.next()?);
    let value = crate::expr::scalar(words.next()?).ok()?;
    (name.starts_with(['c', 'C', 'r', 'R'])
        && !p.starts_with('(')
        && words.next().is_none()
        && value > 0.)
        .then_some((name, p, n, value))
}

// A SKY130 plate and via form a series pair. After a large parallel
// merge, retaining their intermediate row makes the solver subtract
// large, nearly equal conductances at a node with no storage or load.
// Eliminate only a private degree-two junction in the matched body.
fn combine_mim_series(
    lines: &mut [SpiceLine],
    range: std::ops::Range<usize>,
    globals: &BTreeSet<String>,
) {
    let mut resistors = range
        .clone()
        .filter(|&i| lines[i].text.starts_with(['r', 'R']));
    let (Some(i), Some(j), None) = (resistors.next(), resistors.next(), resistors.next()) else {
        return;
    };
    let (name, a, b, r1) = mim_branch(&lines[i].text).unwrap();
    let (_, c, d, r2) = mim_branch(&lines[j].text).unwrap();
    let r = r1 + r2;
    if !r.is_finite() || a.eq_ignore_ascii_case(b) || c.eq_ignore_ascii_case(d) {
        return;
    }
    let Some((p, mid)) = [(a, b), (b, a)]
        .into_iter()
        .find(|(_, mid)| mid.eq_ignore_ascii_case(c) || mid.eq_ignore_ascii_case(d))
    else {
        return;
    };
    let same = |s: &str| mid.eq_ignore_ascii_case(s);
    let n = if same(c) { d } else { c };
    if p.eq_ignore_ascii_case(n)
        || is_spice_ground(mid)
        || globals.contains(&mid.to_ascii_lowercase())
        || terminal_fields(&lines[range.start - 1].text)
            .skip(2)
            .any(same)
        || lines[range].iter().any(|line| {
            line.text.starts_with(['c', 'C'])
                && terminal_fields(&line.text).skip(1).take(2).any(same)
        })
    {
        return;
    }
    lines[i].text = format!("{name} {p} {n} {r:e}");
    lines[j].text.clear();
}

#[derive(Clone)]
struct FoldChecks {
    sky: bool,
    blocked: bool,
}

impl Block<'_> {
    // An immutable definition can be called thousands of times. Only the
    // selected model and inherited multiplicity need per-call checks.
    fn fold_checks(&self) -> &FoldChecks {
        self.fold_checks.get_or_init(|| {
            let sky = self.name.to_ascii_lowercase().starts_with("sky130_")
                && !self.bin_cards.is_empty()
                && self.ports.len() == 4
                && self.changes.is_empty()
                && self.lines.len() == self.bin_cards.len() + 1
                && self.lines.iter().any(|l| l.text.starts_with(['m', 'M']));
            let blocked = (!self.bin_cards.is_empty() && !sky)
                || self.used_random_draw
                || self.params.defs.values().any(|v| reads_multiplier(v))
                || self.lines.iter().chain(&self.changes).any(|l| {
                    let (cmd, args) = split(&l.text);
                    // Lazy headers cannot establish independence. record_bins
                    // checks the selected declaration's full dependency list.
                    if sky && cmd.eq_ignore_ascii_case(".model") {
                        return false;
                    }
                    crate::cards::is_include(cmd)
                        || (reads_multiplier(args)
                            && !(sky && cmd.starts_with(['m', 'M']) && forwards_copies(args)))
                });
            FoldChecks { sky, blocked }
        })
    }
}

impl BoundLayout {
    fn new(fold: bool) -> Box<Self> {
        Box::new(Self {
            fold,
            ..Self::default()
        })
    }

    fn record_call(
        &mut self,
        child: &Block<'_>,
        path: &str,
        id: &str,
        ports: &BTreeMap<String, ScopedName>,
        inherited: f64,
    ) {
        self.paths.insert(id.into(), path.into());
        let pins: Vec<_> = child.ports.iter().map(|n| ports[n].qualified()).collect();
        self.ports.extend(pins.iter().cloned());
        let master = child.name.to_ascii_lowercase();
        let mim = master.rsplit("__").next().unwrap();
        if mim == "cap_mim" || mim.starts_with("cap_mim_") {
            self.mim.insert(path.into(), pins.clone());
            // Extracted behavioral or other side stamps do not appear in
            // the rendered body and cannot be scaled by rewriting the call.
            if child.lines.iter().chain(&child.changes).any(|l| {
                let (cmd, args) = split(&l.text);
                !cmd.starts_with(['r', 'R', 'c', 'C'])
                    || (cmd.starts_with(['r', 'R']) && behavioral_resistance(args))
            }) {
                self.blocked.insert(path.into());
            }
        }
        if !self.fold {
            return;
        }
        let checks = child.fold_checks();
        if checks.sky {
            self.sky_mos.insert(path.into(), pins);
        }
        self.masters.insert(path.into(), master);
        if inherited != 1. || checks.blocked {
            self.blocked.insert(path.into());
        }
    }

    // Capture the selected lexical bin before hoisting replaces its name
    // with a shared model alias. The alias subsequently proves equality of
    // the bound payload, bounds, dependencies and temperature as well.
    fn record_bins(&mut self, cache: &ModelCache, inputs: &BTreeSet<PathBuf>) {
        let mut mismatch_bins = HashMap::new();
        let mut pending = Vec::new();
        for (id, path) in &self.paths {
            if !self.sky_mos.contains_key(path) {
                continue;
            }
            let Some(models) = cache.definitions.get(id).filter(|m| m.len() == 1) else {
                continue;
            };
            let (bin, inputs) = models.first_key_value().unwrap();
            if bins::base(bin).is_none() {
                continue;
            }
            // SKY130 uses mult in the denominator of its mismatch terms.
            // Only the nominal, zero-slope model may share a stamp. Leave
            // its bound mult unchanged and sum copies on the primitive.
            let mut nominal = false;
            let mut mult = false;
            for (name, bits) in inputs.symbols.iter() {
                if name.ends_with("_slope_spectre") {
                    if f64::from_bits(*bits) != 0. {
                        self.blocked.insert(path.clone());
                    }
                    nominal = true;
                } else if name == "m" {
                    self.blocked.insert(path.clone());
                } else if name == "mult" {
                    mult = true;
                }
            }
            if !mult {
                self.selected_bins.insert(path.clone(), bin.clone());
            } else if nominal && bin.starts_with("sky130_") && !self.blocked.contains(path) {
                mismatch_bins.insert(bin.clone(), None);
                pending.push((path, bin));
            }
        }
        self.outputs.advisory_cards(inputs, &mut mismatch_bins);
        for (path, bin) in pending {
            if mismatch_bins[bin] == Some(true) {
                self.selected_bins.insert(path.clone(), bin.clone());
            }
        }
    }

    fn blocked_path(&self, path: &str) -> bool {
        std::iter::successors(Some(path), |p| p.rsplit_once('.').map(|(parent, _)| parent))
            .any(|p| self.blocked.contains(p))
    }

    fn fold_caps(
        &self,
        lines: &mut [SpiceLine],
        indices: &HashMap<String, usize>,
        bodies: &HashMap<&str, std::ops::Range<usize>>,
        startup: &mut Startup,
        currents: &BTreeSet<String>,
    ) -> usize {
        let mut groups = HashMap::new();
        let mut folded = 0;
        let globals = global_nodes(lines);
        for (path, pins) in &self.mim {
            let master = &self.masters[path];
            let (Some(&index), Some(range)) = (indices.get(path), bodies.get(path.as_str())) else {
                continue;
            };
            let prefix = format!("{path}.");
            let printed = crate::spice_spelling(path);
            let observed = |name: &String| {
                name == path
                    || name == &printed
                    || name.starts_with(&prefix)
                    || name
                        .strip_prefix(&printed)
                        .is_some_and(|rest| rest.starts_with('.'))
            };
            if self.blocked_path(path)
                || currents.iter().any(observed)
                || self.outputs.nodes.iter().any(observed)
            {
                continue;
            }
            // An expanded header carries only its private ID and pins. All
            // bound defaults, overrides and locals are round-trip .param
            // cards in the body. Require the complete passive body to match.
            let body = &lines[range.clone()];
            if pins.len() != 2
                || !body.iter().any(|l| l.text.starts_with(['c', 'C']))
                || body
                    .iter()
                    .any(|l| !l.text.starts_with(".param ") && mim_branch(&l.text).is_none())
            {
                continue;
            }
            let ic: Vec<_> = startup
                .capacitors
                .range(prefix.clone()..)
                .take_while(|(name, _)| name.starts_with(&prefix))
                .map(|(name, v)| (name[prefix.len()..].to_owned(), v.to_bits()))
                .collect();
            let mut discard = |lines: &mut [SpiceLine]| {
                lines[index].text.clear();
                for (name, _) in &ic {
                    startup.capacitors.remove(&format!("{prefix}{name}"));
                }
                folded += 1;
            };
            if pins[0] == pins[1] {
                // A shorted passive dummy draws no net current unless its
                // body reaches a third terminal through ground or a global.
                let external = |node: &str| {
                    if is_spice_ground(node) {
                        pins[0] != "0"
                    } else {
                        let node = node.to_ascii_lowercase();
                        globals.contains(&node) && node != pins[0]
                    }
                };
                if !body
                    .iter()
                    .filter_map(|l| mim_branch(&l.text))
                    .any(|(_, p, n, _)| external(p) || external(n))
                {
                    discard(lines);
                }
                continue;
            }
            let signature: Vec<_> = body.iter().map(|l| l.text.clone()).collect();
            let parent = path.rsplit_once('.').map(|(parent, _)| parent);
            let key = (parent, master, pins, signature, ic.clone());
            let text = &lines[index].text;
            let (base, m) = match text.rsplit_once(" m=") {
                Some((base, raw)) => {
                    let Ok(m) = raw.parse::<f64>() else {
                        continue;
                    };
                    (base, m)
                }
                None => (text.as_str(), 1.),
            };
            let (first, original, sum, pair) = groups
                .entry(key)
                .or_insert_with(|| (index, base.to_owned(), m, Some(range.clone())));
            if index == *first {
                continue;
            }
            let total = *sum + m;
            if !total.is_finite()
                || body
                    .iter()
                    .filter_map(|l| mim_branch(&l.text))
                    .any(|(name, _, _, v)| {
                        if name.starts_with(['r', 'R']) {
                            !(v / total).recip().is_finite()
                        } else {
                            !(v * total).is_finite()
                        }
                    })
            {
                continue;
            }
            *sum = total;
            // The hierarchy reader applies X multiplicity once to every
            // primitive: C * sum and (R_plate + R_via) / sum.
            if let Some(range) = pair.take() {
                combine_mim_series(lines, range, &globals);
            }
            lines[*first].text = format!("{original} m={sum:e}");
            discard(lines);
        }
        folded
    }

    fn fold_mos(
        &self,
        deck: &SpiceDeck,
        lines: &mut [SpiceLine],
        indices: &HashMap<String, usize>,
        parameters: &HashMap<&str, Vec<String>>,
        currents: &BTreeSet<String>,
    ) -> usize {
        let mut groups = HashMap::new();
        let mut folded = 0;
        for e in deck.elements().iter().filter(|e| e.kind == 'm') {
            let Some(&index) = indices.get(&e.name) else {
                continue;
            };
            let scope = e.name.rsplit_once('.').map_or("", |(p, _)| p);
            let bin = self.selected_bins.get(scope);
            let pins = self.sky_mos.get(scope);
            if (pins.is_some() && bin.is_none())
                || self.blocked_path(&e.name)
                || currents.iter().any(|name| {
                    let name = crate::spice_spelling(name);
                    let full = crate::spice_spelling(&e.name);
                    full == name
                        || full
                            .strip_prefix(&name)
                            .is_some_and(|suffix| suffix.starts_with('.'))
                })
            {
                continue;
            }
            let Some((model, args)) = e.args.split_first() else {
                continue;
            };
            // Generic native descriptors can also be instantiated with M.
            // Only known MOS laws have the parallel scaling contract.
            let Some(card) = deck.models.get(model) else {
                continue;
            };
            if !matches!(
                lowercase(&card.model_type).as_ref(),
                "nmos"
                    | "pmos"
                    | "__cli_nmos1"
                    | "__cli_pmos1"
                    | "bsim4_ecl"
                    | "psp103va"
                    | "bsimcmg_va"
                    | "bsimbulk"
                    | "bsimsoi_va"
                    | "bsim3v3"
                    | "bsim3"
            ) {
                continue;
            }
            let mut params = BTreeMap::new();
            let mut multiplier = None;
            let (pairs, tail) = args.as_chunks::<2>();
            if !tail.is_empty()
                || !pairs.iter().all(|[key, value]| {
                    let Ok(x) = crate::expr::scalar(value) else {
                        return false;
                    };
                    match key.as_str() {
                        "m" | "mult" | "$mfactor" => {
                            x > 0. && multiplier.replace((key.as_str(), x)).is_none()
                        }
                        _ => params.insert(key, x.to_bits()).is_none(),
                    }
                })
            {
                continue;
            }
            let (kind, m) = multiplier.unwrap_or(("m", 1.));
            let kind = if kind == "mult" { "m" } else { kind };
            let (cmd, args) = split(&lines[index].text);
            let Ok((pos, defs)) = instance::device_header(args) else {
                continue;
            };
            let mut base = format!("{cmd} {}", pos.join(" "));
            let mut local = 1.;
            for (key, v) in defs {
                if matches!(key.as_str(), "m" | "mult" | "$mfactor") {
                    local = crate::expr::scalar(&v).unwrap_or(0.);
                } else {
                    write!(base, " {key}={v}").unwrap();
                }
            }
            // A surrounding X multiplier is applied again by the hierarchy
            // reader. Sum effective copies, then emit only the local factor.
            if local <= 0. || !m.is_finite() {
                continue;
            }
            let inherited = m / local;
            let key = (
                &e.nodes,
                model,
                params,
                self.masters.get(scope),
                bin,
                pins,
                parameters.get(scope),
            );
            let (first, original, field, scale, sum) = groups
                .entry(key)
                .or_insert((index, base, kind, inherited, 0.));
            let total = *sum + m;
            if !total.is_finite() || !(total / *scale).is_finite() {
                continue;
            }
            *sum = total;
            if index != *first {
                lines[*first].text = format!("{original} {field}={:e}", total / *scale);
                lines[index].text.clear();
                folded += 1;
            }
        }
        folded
    }

    // Work in the solver's qualified node space, but write the sum back
    // using the surviving card's local pins and inherited X multiplicity.
    fn fold_linear_caps(
        &self,
        deck: &SpiceDeck,
        lines: &mut [SpiceLine],
        indices: &HashMap<String, usize>,
        passives: &mut Vec<(&zams_solve::SpiceElement, f64)>,
        prune: bool,
    ) -> (usize, usize) {
        let mut first = HashMap::new();
        let mut merged = 0;
        for i in 0..passives.len() {
            let (e, value) = passives[i];
            if e.kind != 'c' {
                continue;
            }
            let (p, n) = (&e.nodes[0], &e.nodes[1]);
            let pair = if p < n { (p, n) } else { (n, p) };
            let j = *first.entry(pair).or_insert(i);
            if i == j {
                continue;
            }
            let (keep, sum) = &mut passives[j];
            let total = *sum + value;
            let scope = keep.name.rsplit_once('.').map_or("", |(path, _)| path);
            let local = total / self.multipliers.get(scope).copied().unwrap_or(1.);
            if !total.is_finite() || !local.is_finite() || local <= 0. {
                continue;
            }
            let line = &mut lines[indices[&keep.name]];
            // The bound value is scalar even when the source used a
            // parameter. Preserve grouped terminals and local spellings.
            let Ok(fields) = comma_fields(&line.text) else {
                continue;
            };
            line.text = match fields.as_slice() {
                [name, p, n, _] => format!("{name} {p} {n} {local:e}"),
                [name, pins, _] if pins.starts_with('(') => format!("{name} {pins} {local:e}"),
                _ => continue,
            };
            *sum = total;
            lines[indices[&e.name]].text.clear();
            merged += 1;
        }
        if first.is_empty() {
            return (0, 0);
        }
        drop(first);
        let mut pruned = 0;
        if prune {
            // Count every incident terminal after merging. A degree-one
            // endpoint on a C has exactly zero conductance. Even a very
            // high resistance would have made it ineligible.
            let mut degree = HashMap::new();
            for e in deck.elements() {
                if e.kind == 'c'
                    && indices
                        .get(&e.name)
                        .is_some_and(|&i| lines[i].text.is_empty())
                {
                    continue;
                }
                for node in &e.nodes {
                    *degree.entry(node.as_str()).or_insert(0usize) += 1;
                }
            }
            let protected = |node: &str| {
                self.outputs.nodes.contains(node)
                    || (node.contains('%')
                        && self.outputs.nodes.contains(&crate::spice_spelling(node)))
            };
            for &(e, _) in passives.iter().filter(|(e, _)| e.kind == 'c') {
                let line = &mut lines[indices[&e.name]];
                if line.text.is_empty() {
                    continue;
                }
                let (p, n) = (e.nodes[0].as_str(), e.nodes[1].as_str());
                for (leaf, other) in [(p, n), (n, p)] {
                    if degree[leaf] != 1 || is_spice_ground(leaf) || protected(leaf) {
                        continue;
                    }
                    // Never remove the last stamp allocating a requested node.
                    if !is_spice_ground(other) && protected(other) {
                        let remaining = degree.get_mut(other).unwrap();
                        if *remaining == 1 {
                            continue;
                        }
                        *remaining -= 1;
                    }
                    line.text.clear();
                    pruned += 1;
                    break;
                }
            }
        }
        // TICER must see exactly the surviving branches and their new sums.
        if merged + pruned != 0 {
            passives.retain(|(e, _)| !lines[indices[&e.name]].text.is_empty());
        }
        (merged, pruned)
    }

    // Trace DC paths without crossing insulated gates or weak bleeders.
    // On non-minimum-length nets require a complementary pair driven
    // by the same gate before allowing even the smaller CMOS budget.
    fn coupling_nodes<'a>(
        deck: &'a SpiceDeck,
        router: &ModelRouter,
        probes: &BTreeSet<String>,
        passives: &[(&'a zams_solve::SpiceElement, f64)],
    ) -> HashMap<&'a str, CouplingNode> {
        let scale = deck
            .options
            .get("scale")
            .map_or(1., |s| crate::expr::scalar(s).unwrap_or(f64::NAN));
        let mut nodes = HashMap::<&str, CouplingNode>::new();
        let mut channels = HashSet::new();
        let mut adjacent = HashMap::<&str, Vec<&str>>::new();
        for e in deck.elements() {
            if e.kind == 'c' {
                continue;
            }
            let mos = e.args.split_first().and_then(|(model, args)| {
                if e.kind != 'm' || e.nodes.len() != 4 {
                    return None;
                }
                // Cached models have only a type placeholder in the bound deck.
                let card = router
                    .compiled
                    .get(model)
                    .map(AsRef::as_ref)
                    .or_else(|| deck.models.get(model))?;
                let (params, tail) = args.as_chunks::<2>();
                let mut lengths = params.iter().filter(|[key, _]| key == "l");
                let [_, value] = lengths.next()?;
                if !tail.is_empty() || lengths.next().is_some() {
                    return None;
                }
                let mut length = crate::expr::scalar(value).ok()?;
                let mut loads = [0.; 4];
                let pmos = match card.model_type.as_str() {
                    "nmos" | "pmos" | "__cli_nmos1" | "__cli_pmos1" => {
                        length *= scale;
                        Some(card.model_type.contains("pmos"))
                    }
                    "bsim4" | "bsim4va" | "bsim4_ecl" | "bsim3v3" | "bsim3" => {
                        if card.model_type.starts_with("bsim4") {
                            loads = bsim4_pin_loads(card, params);
                        }
                        crate::deck::first_numeric(card, "type").map(|t| t < 0.)
                    }
                    _ => return None,
                };
                (length.is_finite() && length > 0.).then_some((length, pmos, loads))
            });
            for (i, pin) in e.nodes.iter().enumerate() {
                let node = nodes.entry(pin).or_default();
                let Some((length, pmos, loads)) = mos else {
                    node.blocked = true;
                    continue;
                };
                node.non_minimum |= length != 0.15e-6;
                node.total += loads[i];
                if let (0 | 2, Some(p)) = (i, pmos) {
                    let gate = &e.nodes[1];
                    channels.insert((pin, gate, p));
                    node.cmos |= channels.contains(&(pin, gate, !p));
                }
            }
            // The flattened M includes the primitive inside each sky_mos
            // wrapper. Use its actual D/G/S order even for remapped ports.
            let (a, b) = match (e.kind, e.nodes.as_slice()) {
                ('v' | 'l', [a, b]) => (a, b),
                ('m', [d, _, s, ..]) => (d, s),
                _ => continue,
            };
            adjacent.entry(a).or_default().push(b);
            adjacent.entry(b).or_default().push(a);
        }
        for &(e, value) in passives {
            let (a, b) = (e.nodes[0].as_str(), e.nodes[1].as_str());
            if a == b {
                continue;
            }
            if e.kind == 'r' {
                if value <= 1e8 {
                    adjacent.entry(a).or_default().push(b);
                    adjacent.entry(b).or_default().push(a);
                }
            } else {
                for pin in [a, b] {
                    if let Some(node) = nodes.get_mut(pin) {
                        node.total += value;
                    }
                }
            }
        }
        let mut connected = HashSet::new();
        let mut pending = vec!["0", "gnd"];
        while let Some(node) = pending.pop() {
            if connected.insert(node) {
                if let Some(neighbors) = adjacent.get(node) {
                    pending.extend(neighbors);
                }
            }
        }
        nodes.retain(|&pin, node| {
            !node.blocked
                && (!node.non_minimum || node.cmos)
                && node.total.is_finite()
                && node.total > 0.
                && connected.contains(pin)
                && !probes.contains(pin)
                && (!pin.contains('%') || !probes.contains(&crate::spice_spelling(pin)))
                && !["topp", "topn", "comp", "cmp", "analog"]
                    .iter()
                    .any(|s| pin.contains(s))
        });
        nodes
    }

    fn lump_couplings(
        &self,
        nodes: &HashMap<&str, CouplingNode>,
        indices: &HashMap<String, usize>,
        lines: &mut [SpiceLine],
        passives: &mut Vec<(&zams_solve::SpiceElement, f64)>,
        stats: &mut OptimizationStats,
    ) -> Vec<(usize, SpiceLine)> {
        // Each node gets one shunt, using the first removed card's local
        // pin and scope. Keep the original line numbers stable for TICER.
        let mut shunts = BTreeMap::<&str, (f64, usize, String, f64)>::new();
        // Spend the shared budget on the smallest couplings first. Keep
        // the order of all surviving cards (including TICER inputs) intact.
        let mut candidates = Vec::new();
        for &(e, c) in passives.iter() {
            let (a, b) = (e.nodes[0].as_str(), e.nodes[1].as_str());
            if e.kind != 'c' || a == b || is_spice_ground(a) || is_spice_ground(b) {
                continue;
            }
            stats.coupling_caps += 1;
            let (Some(left), Some(right)) = (nodes.get(a), nodes.get(b)) else {
                continue;
            };
            let digital = !left.non_minimum && !right.non_minimum;
            let ratio = c / left.total.min(right.total);
            if c < 20e-15 && !e.name.contains("mim") && (ratio < 0.01 || (digital && ratio <= 0.03))
            {
                candidates.push((e, c, if digital { 0.15 } else { 0.04 }));
            }
        }
        candidates.sort_by(|a, b| a.1.total_cmp(&b.1));
        for (e, c, budget) in candidates {
            let (a, b) = (e.nodes[0].as_str(), e.nodes[1].as_str());
            if [a, b].iter().any(|&node| {
                let sum = shunts.get(node).map_or(0., |s| s.0) + c;
                sum / nodes[node].total > budget
            }) {
                continue;
            }
            let i = indices[&e.name];
            let Ok(fields) = comma_fields(&lines[i].text) else {
                continue;
            };
            let pins = match fields.as_slice() {
                [_, p, n, _] => [*p, *n],
                [_, group, _] if group.starts_with('(') => {
                    let mut pins = terminal_fields(group);
                    let (Some(p), Some(n), None) = (pins.next(), pins.next(), pins.next()) else {
                        continue;
                    };
                    [p, n]
                }
                _ => continue,
            };
            let scope = e.name.rsplit_once('.').map_or("", |(scope, _)| scope);
            let mult = self.multipliers.get(scope).copied().unwrap_or(1.);
            if !(c / mult).is_normal() {
                continue;
            }
            for (node, pin) in [a, b].into_iter().zip(pins) {
                shunts
                    .entry(node)
                    .or_insert_with(|| (0., i, pin.to_owned(), mult))
                    .0 += c;
            }
            lines[i].text.clear();
            stats.lumped_caps += 1;
        }
        if shunts.is_empty() {
            return Vec::new();
        }
        passives.retain(|(e, _)| !lines[indices[&e.name]].text.is_empty());
        // These shunts are on fixed ports, so they do not enter the RC
        // elimination. Append adjacent to their source in a single pass,
        // after the caller has consumed its index into the original cards.
        let mut names: HashSet<_> = indices
            .keys()
            .filter_map(|path| {
                let leaf = path.rsplit('.').next()?;
                leaf.starts_with("cmxlump").then(|| leaf.to_owned())
            })
            .collect();
        let mut serial = 0;
        let mut additions = Vec::with_capacity(shunts.len());
        for (_, (sum, i, pin, mult)) in shunts {
            let name = loop {
                serial += 1;
                let name = format!("cmxlump{serial}");
                if names.insert(name.clone()) {
                    break name;
                }
            };
            additions.push((
                i,
                SpiceLine {
                    text: format!("{name} {pin} 0 {:e}", sum / mult),
                    source: lines[i].source.clone(),
                },
            ));
        }
        additions
    }

    fn insert_shunts(lines: &mut Vec<SpiceLine>, mut additions: Vec<(usize, SpiceLine)>) {
        if additions.is_empty() {
            return;
        }
        additions.sort_by_key(|item| item.0);
        let mut additions = additions.into_iter().peekable();
        let original = std::mem::take(lines);
        lines.reserve(original.len() + additions.len());
        for (i, line) in original.into_iter().enumerate() {
            lines.push(line);
            while let Some((_, shunt)) = additions.next_if(|&(j, _)| j == i) {
                lines.push(shunt);
            }
        }
    }

    fn optimize(
        mut self,
        options: &TransientOptions,
        deck: &SpiceDeck,
        router: &ModelRouter,
        lines: &mut Vec<SpiceLine>,
        startup: &mut Startup,
    ) -> Result<OptimizationStats> {
        let extraction = options.extraction.as_deref();
        let mut stats = OptimizationStats {
            cap_count: self.mim.len(),
            ..Default::default()
        };
        if options.outputs.all || self.outputs.all {
            return Ok(stats);
        }
        self.outputs
            .nodes
            .extend(options.outputs.nodes.iter().cloned());
        let mut probes = options.lump_caps.then(|| {
            let mut protected = self.outputs.nodes.clone();
            protected.extend(self.mim.values().flatten().cloned());
            if !options.outputs.currents.is_empty() {
                for e in deck.elements() {
                    let name = crate::spice_spelling(&e.name);
                    if options.outputs.currents.iter().any(|probe| {
                        name == *probe
                            || name.strip_prefix(probe).is_some_and(|s| s.starts_with('.'))
                    }) {
                        protected.extend(e.nodes.iter().cloned());
                    }
                }
            }
            protected
        });
        self.outputs.nodes.append(&mut self.ports);
        let mut fold = options.fold
            && !self.mismatch
            && deck.ic.is_empty()
            && !deck
                .parameters
                .get("mc_mm_switch")
                .is_some_and(|x| *x != 0.);
        let mut stack = vec![""];
        let mut indices = HashMap::new();
        let mut bodies = HashMap::new();
        let mut parameters = HashMap::<_, Vec<_>>::new();
        let mut starts = Vec::new();
        for (i, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            match lowercase(cmd).as_ref() {
                ".subckt" => {
                    let Some(path) = self.paths.get(split(args).0) else {
                        return Ok(stats);
                    };
                    stack.push(path.as_str());
                    starts.push(i + 1);
                }
                ".ends" => {
                    bodies.insert(stack.pop().unwrap(), starts.pop().unwrap()..i);
                }
                ".param" if stack.len() > 1 => {
                    let scope = *stack.last().unwrap();
                    if self.selected_bins.contains_key(scope)
                        && (args.starts_with("m=") || args.starts_with("mult="))
                    {
                        continue;
                    }
                    parameters.entry(scope).or_default().push(args.to_owned());
                }
                ".ic" | ".sens" | ".noise" | ".pnoise" | ".trannoise" => fold = false,
                name if name.starts_with(['x', 'm', 'c', 'r']) => {
                    let leaf = zams_solve::escape_spice_name(name);
                    let path = *stack.last().unwrap();
                    let name = if path.is_empty() {
                        leaf.into_owned()
                    } else {
                        format!("{path}.{leaf}")
                    };
                    indices.insert(name, i);
                }
                _ => (),
            }
        }
        if fold {
            if extraction.is_none() {
                stats.caps =
                    self.fold_caps(lines, &indices, &bodies, startup, &options.outputs.currents);
            }
            stats.mos = self.fold_mos(
                deck,
                lines,
                &indices,
                &parameters,
                &options.outputs.currents,
            );
        }
        if fold || options.fmax.is_some() {
            let mut passives = Vec::new();
            let mut has_resistors = false;
            if let Some(rc) = extraction.filter(|_| options.fmax.is_some()) {
                let mut resistors = rc.resistances();
                if let Some(protected) = &mut probes {
                    for (p, n, _) in resistors {
                        has_resistors = true;
                        protected.extend([p.to_owned(), n.to_owned()]);
                    }
                } else {
                    has_resistors = resistors.next().is_some();
                }
            }
            for e in deck.elements() {
                let path = e.name.rsplit_once('.').map_or("", |(p, _)| p);
                if matches!(e.kind, 'r' | 'c')
                    && e.nodes.len() == 2
                    && e.args.len() == 1
                    && indices.contains_key(&e.name)
                    && !self.mim.contains_key(path)
                    && !(options.lump_caps && e.kind == 'c' && e.name.contains("mim"))
                    && !deck.models.contains_key(&e.args[0])
                    && !startup.capacitors.contains_key(&e.name)
                    && !(fold && deck.capacitor_ic.contains_key(&e.name))
                    && !(fold && options.outputs.currents.contains(&e.name))
                    && !options
                        .outputs
                        .currents
                        .contains(&crate::spice_spelling(&e.name))
                {
                    if let Ok(value) = crate::expr::scalar(&e.args[0]) {
                        // A zero PEX capacitor contributes no charge and
                        // must not protect both nets as an unknown device.
                        if value == 0. && e.kind == 'c' && probes.is_some() {
                            self.outputs.nodes.extend(e.nodes.iter().cloned());
                            continue;
                        }
                        if value > 0. && value.recip().is_finite() {
                            has_resistors |= e.kind == 'r';
                            passives.push((e, value));
                            continue;
                        }
                    }
                }
                if e.kind == 'c' {
                    if let Some(protected) = &mut probes {
                        protected.extend(e.nodes.iter().cloned());
                    }
                }
                self.outputs.nodes.extend(e.nodes.iter().cloned());
            }
            self.outputs.nodes.extend(global_nodes(lines));
            if fold {
                // A separately stamped extraction can connect an apparent
                // leaf through an alias or port outside the host deck.
                (stats.parallel_caps, stats.floating_stubs) = self.fold_linear_caps(
                    deck,
                    lines,
                    &indices,
                    &mut passives,
                    extraction.is_none(),
                );
            }
            let Some(fmax) = options.fmax else {
                return Ok(stats);
            };
            let shunts = if let Some(probes) = probes.filter(|_| fold) {
                let nodes = Self::coupling_nodes(deck, router, &probes, &passives);
                self.lump_couplings(&nodes, &indices, lines, &mut passives, &mut stats)
            } else {
                Vec::new()
            };
            let before = passives.len() + extraction.map_or(0, crate::rc::Network::branch_count);
            stats.branches = (before, before);
            if !has_resistors {
                // TICER cannot eliminate a node with zero conductance.
                Self::insert_shunts(lines, shunts);
                return Ok(stats);
            }
            if let Some((net, count)) = crate::rc::Network::inline_reduction(
                extraction,
                &passives,
                &self.outputs.nodes,
                fmax,
                options.workers,
            )? {
                for (e, _) in passives {
                    lines[indices[&e.name]].text.clear();
                }
                stats.branches.1 = net.branch_count();
                stats.network = Some(net);
                stats.eliminated = count;
            }
            Self::insert_shunts(lines, shunts);
        }
        Ok(stats)
    }
}

/// One lexical hierarchy and one sweep grid for the entire invocation.
pub struct Template<'a> {
    transient: Option<Arc<TransientOptions>>,
    meter_native_lines: bool,
    preserve_transient_names: bool,
    body: Body<'a>,
    rows: Option<&'a crate::rows::RowAxis>,
    seed: u64,
    cards: &'a Cards,
    pins: Option<Arc<crate::rc::Network>>,
}
enum Body<'a> {
    Alter {
        cases: Vec<(usize, Template<'a>)>,
        ends: Vec<usize>,
    },
    Spectre(&'a crate::spectre::Template),
    Native {
        template: SpiceTemplate,
        prepared: PreparedLines,
        measurements: Vec<&'a SpiceLine>,
        four: Vec<&'a SpiceLine>,
        soa: Vec<&'a SpiceLine>,
    },
    Specialized {
        // Some cards require solver-side processing even when ngspice
        // can independently elaborate the original parameterized hierarchy.
        original_reference: bool,
        root: Box<Block<'a>>,
        plots: ControlPlots,
        hb_spectrum: bool,
        dc_replaced: bool,
        sources: Sources,
        grid: StepGrid,
        trial_axes: Vec<SpiceLine>,
        temperature: TemperaturePlan,
    },
}

fn declare_model<'a>(
    declarations: &mut BTreeMap<String, &'a SpiceLine>,
    line: &'a SpiceLine,
    args: &str,
) -> Result<()> {
    validate_model_name(declarations, line, args)?;
    validate_model(line, args)
}

fn validate_model_name<'a>(
    declarations: &mut BTreeMap<String, &'a SpiceLine>,
    line: &'a SpiceLine,
    args: &str,
) -> Result<()> {
    let name = split(args).0;
    if let Some(first) = declarations.insert(name.to_ascii_lowercase(), line) {
        let mut message = format!("duplicate .model {name} in the same scope");
        if let Some(origin) = &first.source {
            write!(message, " (first defined at {origin})")?;
        }
        return Err(located(line, message).into());
    }
    Ok(())
}

// Commands that use the solver parser directly still need the same CLI
// checks. Their expanded element names already include the instance path.
pub(crate) fn parse_spice_file(path: impl AsRef<Path>) -> Result<SpiceDeck> {
    let path = path.as_ref();
    let cards = Cards::load(path)?;
    // Re-reading the original file would drop control options or restore
    // unexpanded functions in a mixed-language input.
    if cards.control.present || cards.mixed_functions || cards.cosim_config.is_some() {
        let template = Template::new(&cards, 0)?;
        if template.point_count() != 1 {
            return Err("expected a single deck point".into());
        }
        return Ok(template.elaborate(0, &mut BTreeSet::new())?.0);
    }
    if cards.spectre.is_empty() {
        // Keep the same unit normalization and source locations as elaboration.
        return parse_spice_cards(&cards);
    }
    let deck = zams_solve::parse_spice_file(path).map_err(analysis_cards::diagnostic)?;
    checked_deck(deck, true, &cards)
}

fn binary_flag(x: f64) -> Result<bool> {
    match x {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err(format!("expected 0 or 1, got {x}").into()),
    }
}

fn has_front_flag(cmd: &str, args: &str) -> bool {
    let options = cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options");
    (options || cmd.starts_with(['m', 'M', 'n', 'N']))
        && args
            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|s| {
                s.eq_ignore_ascii_case("wnflag") || (options && s.eq_ignore_ascii_case("res2dw"))
            })
}

fn has_quoted_expression(s: &str) -> bool {
    s.contains('"')
        && s.split('{')
            .skip(1)
            .any(|tail| tail.trim_start().starts_with('"'))
}

fn needs_expansion(cards: &Cards) -> bool {
    cards.rows.is_some()
        || cards.has_deferred_cards()
        || !cards.preloaded.bins.is_empty()
        || parameters::needs_expansion(&cards.lines)
        || cards.lines.iter().any(|line| {
            let (cmd, args) = split(&line.text);
            startup_directive(cmd, args)
                || has_front_flag(cmd, args)
                || has_quoted_expression(args)
                || initial::has_inline_ic(cmd, args)
                || (cmd.starts_with(['r', 'R', 'c', 'C'])
                    && args.contains('=')
                    && args.to_ascii_lowercase().contains("dtemp"))
                || (cmd.eq_ignore_ascii_case(".model") && {
                    let (kind, fields) = model_parts(args);
                    passive::model_kind(kind).is_some() || has_model_level(fields)
                })
        })
}

// Use the same section-selected cards for the initial analysis and witness.
pub(crate) fn parse_spice_cards(cards: &Cards) -> Result<SpiceDeck> {
    let mut lines = if needs_expansion(cards) {
        let template = Template::new(cards, 0)?;
        if template.point_count() != 1 {
            return Err("expected a single deck point".into());
        }
        template
            .render_reference(0, cards, &mut BTreeSet::new(), None, false)?
            .into_owned()
    } else {
        subcircuits::check_calls(&cards.lines)?;
        for line in &cards.lines {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".model") {
                validate_model(line, args)?;
            }
        }
        cards.spice_lines()?.to_vec()
    };
    lines.iter_mut().try_for_each(normalize_spice_units)?;
    let dc_origin = compatibility_cards(&mut lines, cards)?;
    let needs_flat = check_direct_lines(&lines)?;
    let mut deck = parse_spice_lines(lines).map_err(analysis_cards::diagnostic)?;
    deck.dc_origin = dc_origin;
    checked_deck(deck, needs_flat, cards)
}

// The direct reader bypasses prepare_lines. Distinct names in each scope
// stay distinct under the solver's escaped instance paths. On a possible
// collision defer to the expanded deck: the definition may be unused, and
// the diagnostic must name the first active instance in expansion order.
fn check_direct_lines(lines: &[SpiceLine]) -> Result<bool> {
    let mut scopes = vec![HashSet::new()];
    let mut needs_flat = false;
    for line in lines {
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".subckt") {
            scopes.push(HashSet::new());
        } else if cmd.eq_ignore_ascii_case(".ends") {
            if scopes.len() > 1 {
                scopes.pop();
            }
        } else {
            if scopes.len() == 1 {
                analysis_cards::check(line, cmd, args)?;
            }
            if !needs_flat {
                needs_flat = cmd.eq_ignore_ascii_case(".control")
                    || sources::may_need_waveform_check(cmd, args)
                    || (!cmd.starts_with('.')
                        && !scopes.last_mut().unwrap().insert(lowercase(cmd)));
            }
        }
    }
    Ok(needs_flat)
}

fn checked_deck(mut deck: SpiceDeck, needs_flat: bool, cards: &Cards) -> Result<SpiceDeck> {
    resolve_options(&mut deck, cards)?;
    if needs_flat {
        let mut names = ElementNames::default();
        for element in deck.elements() {
            names.declare(&element.name, element.location.as_ref())?;
        }
        sources::check_waveforms(&deck)?;
    }
    Ok(deck)
}

use crate::cards::vocabulary::{spice, Disposition, Scope as VocabularyScope};
pub(super) fn solver_option(name: &str) -> bool {
    spice(name, VocabularyScope::Option) == Some(Disposition::Configure)
}

fn warn_unknown_option(cards: &Cards, name: &str, origin: Option<&SourceLine>) {
    let warning = located_at(origin, format!("unknown .options name {name}, ignoring"));
    warn_option_once(cards, warning);
}

pub(crate) fn warn_option_once(cards: &Cards, warning: String) {
    record_warning(&cards.option_warnings, warning);
}

fn record_warning(warnings: &std::sync::Mutex<BTreeSet<String>>, warning: String) {
    if warnings.lock().unwrap().insert(warning.clone()) {
        let _ = writeln!(std::io::stderr(), "warning: {warning}");
    }
}

fn resolve_options(deck: &mut SpiceDeck, cards: &Cards) -> Result<()> {
    // After selection and lowering the solver's BTreeMap holds the last
    // setting for each lowercase name. Report each once, in name order.
    let mut diagnostics = Vec::new();
    let mut first_order = false;
    let mut accurate = false;
    for (name, value) in &mut deck.options {
        let origin = deck
            .option_origins
            .get(name)
            .or_else(|| cards.mixed_option_origins.get(name));
        let message = match name.as_str() {
            "post" if matches!(value.as_str(), "true" | "0" | "1" | "2" | "3") => continue,
            "probe" if value == "true" => continue,
            "ingold" if matches!(value.as_str(), "0" | "1" | "2") => continue,
            "plotwinsize" if value.parse::<f64>() == Ok(0.) => continue,
            "accurate" if value == "true" => {
                accurate = true;
                continue;
            }
            "post" | "probe" | "ingold" | "accurate" | "plotwinsize" => {
                format!("unsupported .option {name}={value}")
            }
            "errpreset" => match value.parse::<zams_solve::ErrPreset>() {
                Ok(_) => continue,
                Err(e) => e.to_string(),
            },
            "savecurrents" => match value.to_ascii_lowercase().as_str() {
                "true" | "on" | "yes" | "1" => {
                    *value = "true".into();
                    continue;
                }
                "false" | "off" | "no" | "0" => {
                    *value = "false".into();
                    continue;
                }
                _ => format!("invalid .options savecurrents={value}: expected a boolean (true/false, on/off, yes/no or 1/0)"),
            },
            "maxord" => match crate::integer::<u8>(value) {
                Ok(order @ 1..=2) => {
                    first_order = order == 1;
                    continue;
                }
                _ => format!("invalid .options maxord={value}: expected an integer (1 or 2)"),
            },
            "method" if !matches!(lowercase(value).as_ref(), "trap" | "gear" | "bdf" | "be" | "trbdf2") => {
                format!("unsupported transient method {value}")
            }
            _ if solver_option(name) => continue,
            "rseries" => "unknown .options name rseries. Place an explicit resistor in series with each inductor".into(),
            _ if name.starts_with("trannoise_") => {
                format!("unsupported transient noise option {name}")
            }
            _ => format!("unknown .options name {name}, remove it or use a supported solver option"),
        };
        diagnostics.push(located_at(origin, message));
    }
    if !diagnostics.is_empty() {
        return Err(format!("invalid SPICE options\n{}", diagnostics.join("\n")).into());
    }
    // Output encoding and plot compression are presentation controls.
    // Zams always emits uncompressed samples in the selected CLI format.
    for key in ["post", "probe", "ingold", "plotwinsize", "accurate"] {
        deck.options.remove(key);
    }
    if accurate {
        for (key, value) in [("reltol", "1e-5"), ("abstol", "1e-13"), ("vntol", "1e-7")] {
            deck.options
                .entry(key.into())
                .or_insert_with(|| value.into());
        }
    }
    // Validate the method before applying the first-order override.
    let method = deck.options.get("method").map_or("trap", String::as_str);
    if first_order {
        deck.options.insert("method".into(), "be".into());
    } else if method.eq_ignore_ascii_case("bdf") {
        deck.options.insert("method".into(), "gear".into());
    }
    Ok(())
}

#[derive(Default)]
struct ElementNames {
    names: zams_solve::NameArena,
    origins: Vec<Option<SourceLine>>,
}

impl ElementNames {
    fn declare(&mut self, cmd: &str, origin: Option<&SourceLine>) -> Result<()> {
        if cmd.starts_with('.') || cmd.eq_ignore_ascii_case("pre_osdi") {
            return Ok(());
        }
        let name = lowercase(cmd);
        let id = self.names.intern(&name)? as usize;
        if let Some(first) = self.origins.get(id) {
            let kind = match name.as_bytes().first() {
                Some(b'c') => "capacitor",
                Some(b'w') => "W instance",
                Some(b'x') => "subcircuit instance",
                _ => "element",
            };
            let mut message = format!("duplicate {kind} {name} in the same scope");
            if let Some(first) = first {
                write!(message, " (first defined at {first})")?;
            }
            return Err(located_at(origin, message).into());
        }
        self.origins.push(origin.cloned());
        Ok(())
    }
}

pub(super) fn validate_bjt_noise(deck: &zams_solve::SpiceDeck) -> Result<()> {
    for e in deck.elements().iter().filter(|e| e.kind == 'q') {
        if let Some(model) = e.args.first().and_then(|name| deck.models.get(name)) {
            if model.numeric.iter().any(|(k, x)| k == "kf" && *x != 0.) {
                return Err(located_at(
                    e.location.as_ref(),
                    format!(
                        "{}: unsupported periodic or transient BJT flicker noise (kf, af)",
                        e.name
                    ),
                )
                .into());
            }
        }
    }
    Ok(())
}

// The native parser accepts both spellings. Treat bare noise as the same
// analysis during selection and duplicate checks, before routing N devices.
pub(super) fn normalize_noise(cmd: &str) -> &str {
    if cmd.eq_ignore_ascii_case("noise") {
        ".noise"
    } else {
        cmd
    }
}

fn unknown_option(line: &SpiceLine, key: &str) -> Box<dyn std::error::Error> {
    located(
        line,
        format!("unknown .options name {key}, remove it or use a supported solver option"),
    )
    .into()
}

// Inspect option names without evaluating expressions in inactive branches.
fn visit_options<'s>(
    line: &SpiceLine,
    fields: &[&'s str],
    mut visit: impl FnMut(String, bool, &[&'s str]) -> Result<()>,
) -> Result<()> {
    let mut rest = fields;

    while let Some((&name, tail)) = rest.split_first() {
        let key = name.to_ascii_lowercase();
        let known = solver_option(&key)
            || matches!(key.as_str(), "rseries" | "=")
            || key.starts_with("trannoise_");
        if key.contains("==")
            || (known && tail.first().is_some_and(|field| field.starts_with("==")))
        {
            return Err(located(line, format!("expression syntax error for {name}")).into());
        }
        let n = if tail.first() == Some(&"=") {
            if tail.len() == 1 && known {
                return Err(
                    located(line, format!("missing expression for {name} option value")).into(),
                );
            }
            2 + option_value_len(&tail[1..]).min(tail.len() - 1)
        } else if matches!(
            key.as_str(),
            "switch"
                | "temp"
                | "tnom"
                | "scale"
                | "gmin"
                | "rshunt"
                | "cshunt"
                | "defw"
                | "itl1"
                | "abstol"
                | "reltol"
                | "vntol"
                | "epsmin"
                | "inilim"
        ) && !tail.is_empty()
        {
            1 + option_value_len(tail)
        } else {
            1
        };
        visit(key, known, &rest[..n])?;
        rest = &rest[n..];
    }
    Ok(())
}

pub(super) fn check_option_names(line: &SpiceLine) -> Result<()> {
    let fields = comma_fields(split(&line.text).1)?;
    let mut unknown = Vec::new();
    visit_options(line, &fields, |key, _, _| {
        if spice(&key, VocabularyScope::Option).is_none() {
            unknown.push(key);
        }
        Ok(())
    })?;
    if !unknown.is_empty() {
        return Err(unknown_option(line, &unknown.join(", ")));
    }
    Ok(())
}

// Inspect selected cards before the solver collapses them into maps. Unknown
// dialect switches have no value semantics here, so never evaluate their RHS.
fn compatibility_cards(lines: &mut Vec<SpiceLine>, cards: &Cards) -> Result<Option<SourceLine>> {
    let mut warnings = BTreeMap::new();
    let mut dc = None;
    for line in &mut *lines {
        let (cmd, args) = split(&line.text);
        match lowercase(cmd).as_ref() {
            ".option" | ".options" => {
                let fields = comma_fields(args).map_err(|e| located(line, e))?;
                let mut keep = Vec::new();
                visit_options(line, &fields, |key, known, fields| {
                    if known {
                        keep.extend_from_slice(fields);
                        if matches!(key.as_str(), "post" | "probe") {
                            let warning = located(
                                line,
                                format!(".option {key} keeps the selected Zams output format"),
                            );
                            warn_option_once(cards, warning);
                        }
                    } else if spice(&key, VocabularyScope::Option) == Some(Disposition::Advisory) {
                        warnings.insert(key, line.source.clone());
                    } else {
                        return Err(unknown_option(line, &key));
                    }
                    Ok(())
                })?;
                if keep.len() != fields.len() {
                    line.text = if keep.is_empty() {
                        String::new()
                    } else {
                        format!("{cmd} {}", keep.join(" "))
                    };
                }
            }
            ".dc" | "dc" => dc = line.source.clone(),
            name if name.strip_prefix('.').is_some_and(|s| {
                spice(s, VocabularyScope::Card) == Some(Disposition::Advisory)
            }) =>
            {
                warn_option_once(cards, located(line, format!("ignoring {cmd}")));
                line.text.clear();
            }
            ".csparam" => return Err(located(line, "unsupported .csparam directive").into()),
            name if name.starts_with('a') => {
                return Err(located(line, format!("{cmd}: XSPICE devices are unsupported")).into())
            }
            _ => {}
        }
    }
    lines.retain(|line| !line.text.is_empty());
    for (name, origin) in warnings {
        warn_unknown_option(cards, &name, origin.as_ref());
    }
    Ok(dc)
}

struct PreparedLines {
    dc_origin: Option<SourceLine>,
    noise_origin: Option<SourceLine>,
    check_waveforms: bool,
}

fn prepare_lines(
    lines: &mut Vec<SpiceLine>,
    sources: &Sources,
    cards: &Cards,
    native: bool,
) -> Result<PreparedLines> {
    let dc_origin = compatibility_cards(lines, cards)?;
    let mut scopes = vec![(ElementNames::default(), BTreeMap::new())];
    let mut check_waveforms = false;
    // The solver stores one noise sweep. Check the selected cards, after
    // conditional selection and .alter replacement, before it can overwrite one.
    let mut noise = None;
    for line in lines {
        let (cmd, args) = split(&line.text);
        if scopes.len() == 1 {
            analysis_cards::check(line, cmd, args)?;
        }
        if cmd.eq_ignore_ascii_case(".subckt") {
            scopes.push(Default::default());
        } else if cmd.eq_ignore_ascii_case(".ends") {
            scopes.pop();
        } else if normalize_noise(cmd).eq_ignore_ascii_case(".noise") {
            if noise.is_some() {
                return Err(located(line, "multiple .noise analysis cards").into());
            }
            crate::rf::check_noise_card(args).map_err(|e| located(line, e))?;
            noise = Some(&*line);
        } else if let Some((elements, models)) = scopes.last_mut() {
            if cmd.eq_ignore_ascii_case(".model") {
                declare_model(models, line, args)?;
            } else {
                elements.declare(cmd, line.source.as_ref())?;
                if native && !cards.rc_runs.is_empty() {
                    for (text, origin) in cards.stream_line(line).skip(1) {
                        elements.declare(split(text).0, origin.as_ref())?;
                    }
                }
                let lowered = sources
                    .lower(&line.text, scopes.len() == 1)
                    .map_err(|e| located(line, e))?;
                if !check_waveforms {
                    let args = lowered.as_deref().map_or(args, |text| split(text).1);
                    check_waveforms = sources::may_need_waveform_check(cmd, args);
                }
                if let Some(text) = lowered {
                    line.text = text;
                }
            }
        }
    }
    Ok(PreparedLines {
        dc_origin,
        noise_origin: noise.and_then(|line| line.source.clone()),
        check_waveforms,
    })
}

fn meter_lines(lines: &mut Vec<SpiceLine>) {
    crate::rf::insert_line_meters(lines, |l| (&l.text, true), |l, text| l.text = text);
}

impl<'a> Template<'a> {
    pub fn new(cards: &'a Cards, seed: u64) -> Result<Self> {
        Self::build(cards, seed, None, DrawKey::new(seed, 0), false)
    }
    pub fn with_pins(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        grid_key: DrawKey,
    ) -> Result<Self> {
        // Margin serializes a standalone transient point as a witness. DeckPlan
        // supplies no analysis selector for standalone loads, so preserve names
        // for that path while allowing ordinary analysis runs to share models.
        let template = Self::build(cards, seed, pins, grid_key, cards.analysis.is_none())?;
        template.validate_step_bindings()?;
        Ok(template)
    }

    // Validate after bounding the entire grid, including all .alter cases.
    fn validate_step_bindings(&self) -> Result<()> {
        // A base sweep may be consumed only in an .alter section. Resolve
        // each physical card across the cases that actually inherit it.
        let mut bindings = BTreeMap::new();
        let cases = match &self.body {
            Body::Alter { cases, .. } => cases.as_slice(),
            _ => &[],
        };
        for case in std::iter::once(self).chain(cases.iter().map(|(_, case)| case)) {
            if let Body::Specialized { root, .. } = &case.body {
                for &line in &root.parameter_steps {
                    let header = step_header(split(&line.text).1).unwrap();
                    let name = header.name.to_ascii_lowercase();
                    let binding = if sources::step_source(split(&line.text).1).is_some()
                        && sources::step_target(root, &name) != sources::StepTarget::Parameter
                    {
                        ParamBinding::Root
                    } else {
                        root.binding(&name)
                    };
                    let (_, _, prior) = bindings
                        .entry((
                            line.source.as_ref().map(|at| (&at.file, at.line)),
                            name.clone(),
                        ))
                        .or_insert((line, name, ParamBinding::Unknown));
                    if matches!(prior, ParamBinding::Unknown)
                        || matches!(binding, ParamBinding::Root)
                    {
                        *prior = binding;
                    }
                }
            }
        }
        for (line, name, binding) in bindings.into_values() {
            match binding {
                ParamBinding::Root => (),
                _ if !step_header(split(&line.text).1).unwrap().explicit_param => {
                    return Err(located(line,format!("unknown .step target {name}, expected a parameter, independent source or R/C/L element")).into())
                }
                ParamBinding::Local(scope) => {
                    return Err(located(
                        line,
                        format!(
                        "unknown .step param {name} at top level, declared only in .subckt {scope}"
                    ),
                    )
                    .into())
                }
                ParamBinding::Unknown => {
                    return Err(located(
                        line,
                        format!(
                            "unknown .step param {name}, declare a top-level .param {name}=VALUE"
                        ),
                    )
                    .into())
                }
            }
        }
        Ok(())
    }

    fn build(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        grid_key: DrawKey,
        preserve_transient_names: bool,
    ) -> Result<Self> {
        if !cards.view_errors.is_empty() {
            return Err(cards.view_errors.join("\n").into());
        }
        if let Some(first) = cards.spectre.first() {
            let case = |template: &'a crate::spectre::Template| {
                Self {
                    transient: None,
                    rows: template.rows.as_ref(),
                    body: Body::Spectre(template),
                    preserve_transient_names: false,
                    seed,
                    cards,
                    meter_native_lines: cards.meter_native_lines,
                    pins: pins.clone(),
                }
                .validate_rows()
            };
            if first.epoch.is_none() {
                return case(first);
            }
            let cases = cards
                .spectre
                .iter()
                .enumerate()
                .map(|(i, t)| Ok((t.epoch.unwrap_or(i), case(t)?)))
                .collect::<Result<_>>()?;
            return Self::alter_cases(cards, seed, pins.clone(), cases);
        }
        // A guard can change the master at any depth, including inside an
        // adapter. Only precompute swaps when the hierarchy is static.
        let deferred_views = cards.cosim_config.as_ref().filter(|config| {
            config.needs_hierarchy()
                && cards.lines.iter().any(|line| {
                    let cmd = split(&line.text).0;
                    cmd.eq_ignore_ascii_case(".if") || crate::cards::is_include(cmd)
                })
        });
        if cards
            .lines
            .iter()
            .any(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
        {
            return Self::alter(cards, seed, pins, grid_key, deferred_views);
        }
        let swaps = if deferred_views.is_some() {
            None
        } else if let Some(config) = &cards.cosim_config {
            let plan = views::check_spice(config, &cards.lines)?;
            plan.require_available()?;
            plan.into_swaps()
        } else {
            None
        };
        let mut specialize = !cards.sets.is_empty()
            || deferred_views.is_some()
            || swaps.is_some()
            || cards.rows.is_some()
            || cards.hb_spectrum
            || cards.statistics.is_some()
            || !cards.waves.is_empty()
            || pins.is_some()
            || cards.has_deferred_cards()
            || cards
                .sampled_source
                .as_ref()
                .is_some_and(|name| name.contains('.'));
        let mut depth = 0;
        let mut solver_only = false;
        let mut seen_step = false;
        let mut nested_current = false;
        let mut uic = false;
        let mut body_m = false;
        let mut multiplied_call = false;
        let mut measurements = Vec::new();
        let mut four = Vec::new();
        let mut soa = Vec::new();
        for l in &cards.lines {
            let (cmd, args) = split(&l.text);
            let c = lowercase(normalize_noise(cmd));
            if c == ".step" {
                // Give single axes the same located checks as nested ones.
                // Keep "why"'s standalone lowered .dc temp on the DC path.
                specialize |= seen_step || !cards.dc_replaced || cards.dc_resistor.is_some();
                seen_step = true;
            }
            // Keep simple literal temperatures on the native path. Expressions
            // and lists need the located checks in the CLI's grid and point passes.
            if c == ".temp" && !specialize && depth == 0 {
                if let Ok(temp) = args.parse::<f64>() {
                    check_temperature(temp).map_err(|e| located(l, format!(".temp: {e}")))?;
                } else {
                    specialize = true;
                }
            }
            solver_only |= depth > 0 && c == ".param" || c == ".subckt" && args.contains('=');
            nested_current |= depth > 0 && c.starts_with('i');
            if !specialize && args.contains('=') {
                let call = c.starts_with('x') && !multiplied_call;
                let local = depth > 0 && c == ".param" && !body_m;
                if (call || local)
                    && assignment_keys(&comma_fields(args).map_err(|e| located(l, e))?)
                        .any(|(_, k)| k.eq_ignore_ascii_case("m"))
                {
                    body_m |= local;
                    multiplied_call |= call;
                }
            }
            // Once routing is required, scanning a large model or parameter
            // table for dialect features cannot change the elaborator.
            // Block::read still sees and validates every declaration.
            if specialize && matches!(c.as_ref(), ".model" | ".param") {
                continue;
            }
            specialize |= c.starts_with('p') && c != "pre_osdi"
                || c.starts_with(['w', 'y'])
                || matches!(
                    c.as_ref(),
                    ".sp" | ".pz" | ".xf" | ".hb" | ".hbnoise" | ".hbxf" | ".pnoise" | ".data" | ".trannoise" | ".control"
                )
                || (c == ".dc"
                    && (split(args).0.starts_with(['r', 'R'])
                        || args.split_whitespace().any(|s| s.eq_ignore_ascii_case("temp"))
                        || tokens(args).is_ok_and(|fields| mixed_dc_axes(&fields))))
                || dc_list_args(&c, args).is_some()
                || crate::rows::data_reference(&c, args)?.is_some()
                || dialect_expression(args)
                || (c.starts_with(['c', 'l']) && behavioral_resistance(args))
                || (c.starts_with('r') && (behavioral_resistance(args) || (args.contains('=') && args.to_ascii_lowercase().contains("temp"))))
                || (c == ".model"
                    && (args.contains(['{', '\''])
                        || model_parts(args).0.eq_ignore_ascii_case("w")
                        || has_model_level(model_parts(args).1)
                        || passive::model_kind(model_parts(args).0).is_some()
                        || cmc_mfactor(args)
                        || bins::base(split(args).0).is_some()))
                || (matches!(c.as_ref(), ".option" | ".options")
                    && args.to_ascii_lowercase().contains("scale")
                    && !take_options(args, &["scale"])?.0.is_empty())
                || crate::cards::commercial::hierarchy_option(&c, args)
                || has_front_flag(&c, args)
                || (c.starts_with('m')
                    && args
                        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                        .any(|s| {
                            s.eq_ignore_ascii_case("length") || s.eq_ignore_ascii_case("width")
                        }))
                // Resolve scoped saves and noise cards once per active instance.
                || (depth > 0 && (matches!(c.as_ref(), ".noise" | ".save") || !temperature_options(&c, args)?.is_empty()))
                || (c.starts_with(['c', 'd', 'j', 'q', 'l', 'i']) && args.contains('='));
            solver_only |= c.starts_with('r') && args.contains('=');
            match c.as_ref() {
                ".subckt" => {
                    // Pin extraction can give a more specific ambiguity error
                    // at the instance. Check those bindings after extraction.
                    if pins.is_none() {
                        validate_subckt(args).map_err(|e| located(l, e))?;
                    }
                    depth += 1;
                }
                ".ends" => depth -= 1,
                ".meas" | ".measure" => {
                    measurements.push(l);
                    specialize |= depth != 0;
                }
                ".four" => {
                    four.push(l);
                    specialize |= depth != 0;
                }
                ".soa" | ".assert" => {
                    soa.push(l);
                    specialize |= depth != 0;
                }
                _ if startup_directive(&c, args) => {
                    if !cards.rc_runs.is_empty() && matches!(c.as_ref(), ".tran" | "tran") {
                        uic = true;
                    } else {
                        specialize = true;
                    }
                }
                // Leave ordinary top-level B laws intact for independent
                // ngspice verification. Scoped parameter binding and dialect
                // extensions still require reference expansion.
                _ if depth == 0 && c.starts_with('b') && !args.contains('{') => solver_only = true,
                // An ordinary voltage-controlled source needs a separate
                // solver stamp, but ngspice accepts the original card.
                _ if c.starts_with(['e', 'g']) && plain_voltage_control(args) => {
                    solver_only = true;
                }
                _ => {
                    specialize |= matches!(
                        c.as_bytes().first(),
                        Some(b'b' | b'e' | b'f' | b'g' | b'h' | b'k')
                    )
                }
            }
        }
        // The native SPICE reader only recognizes m on a subcircuit header.
        specialize |=
            multiplied_call && (body_m || (nested_current && !solver_scales_current_bias()));
        // Native flattening reduces plain resistors to their parallel equivalent.
        // Bind the card values first so .sens can differentiate per copy.
        solver_only |= multiplied_call && cards.analysis.as_deref() == Some("sens");
        // The static walk follows the original masters. For swapped decks
        // the expander checks missing calls, cycles and depth on the selected body.
        if swaps.is_none() && deferred_views.is_none() {
            subcircuits::check_calls(&cards.lines)?;
        }
        let expand_reference = specialize || parameters::needs_expansion(&cards.lines);
        let body = if uic || expand_reference || solver_only {
            // UIC needs the normal per-instance startup checks, but does
            // not rewrite plain R/C literals. Keep their source spans
            // through rendering, including instance-local diagnostics.
            let stream = (!cards.rc_runs.is_empty()
                && !expand_reference
                && !solver_only
                && !multiplied_call)
                .then_some(cards);
            let lines = if stream.is_some() {
                &cards.lines[..]
            } else {
                cards.spice_lines()?
            };
            let mut root = Block::read_block(
                &mut lines.iter(),
                None,
                &cards.preloaded.bins,
                0,
                if cards.sets.is_empty() {
                    parameters::literal_table(cards)
                } else {
                    None
                },
            )?;
            root.stream = stream;
            root.swaps = swaps;
            root.deferred_views = deferred_views;
            Self::specialized(root, grid_key, cards, !uic && !expand_reference, 0)?
        } else {
            let sources = Sources::new(cards.lines.iter().map(|l| l.text.as_str()), cards);
            let mut lines: Vec<SpiceLine> = cards
                .lines
                .iter()
                .filter(|l| {
                    let cmd = split(&l.text).0;
                    ![".meas", ".measure", ".four", ".soa", ".assert"]
                        .iter()
                        .any(|c| cmd.eq_ignore_ascii_case(c))
                })
                .cloned()
                .collect();
            for line in &mut lines {
                if split(&line.text).0.eq_ignore_ascii_case(".global") {
                    line.text
                        .truncate(crate::cards::physical_card(&line.text, None).len());
                }
            }
            if let Some(rc) = &cards.sens_rc {
                rc.append_to(&mut lines);
            }
            let prepared = prepare_lines(&mut lines, &sources, cards, true)?;
            if cards.meter_native_lines {
                meter_lines(&mut lines);
            }
            lines.iter_mut().try_for_each(normalize_spice_units)?;
            Body::Native {
                template: if cards.rc_runs.is_empty() {
                    SpiceTemplate::from_lines(lines)
                } else {
                    SpiceTemplate::from_stream(
                        lines.iter().flat_map(|line| cards.stream_line(line)),
                    )
                }
                .map_err(analysis_cards::diagnostic)?,
                prepared,
                measurements,
                four,
                soa,
            }
        };
        Self {
            transient: None,
            rows: cards.rows.as_ref(),
            body,
            preserve_transient_names,
            seed,
            cards,
            meter_native_lines: cards.meter_native_lines,
            pins,
        }
        .validate_rows()
    }
    pub(super) fn spectre_at(&self, index: usize) -> Result<Option<&'a crate::spectre::Template>> {
        let (case, point, _) = self.case(index)?;
        Ok(match &case.body {
            Body::Spectre(template) => Some(template.at_point(point)),
            _ => None,
        })
    }

    fn specialized_grid(
        root: &mut Block<'a>,
        seed: DrawKey,
        cards: &Cards,
        prior: usize,
    ) -> Result<(StepGrid, TemperaturePlan, Sources, Vec<SpiceLine>)> {
        let rows = cards.rows.as_ref();
        let mut axes = Block::merge(root.grid_lines.clone(), root.grid_changes.clone());
        // A default for a swept parameter cannot select a guard until that
        // coordinate is known. Keep the names after removing the axis cards
        // so deferred LIST evaluation can apply the same rule to each prefix.
        for line in &axes {
            let (cmd, args) = split(&line.text);
            if !cmd.eq_ignore_ascii_case(".step") {
                continue;
            }
            if let Some(step) = step_header(args) {
                let name = step.name.to_ascii_lowercase();
                if sources::step_source(args).is_none()
                    || sources::step_target(root, &name) != sources::StepTarget::Source
                {
                    root.step_parameters.insert(name);
                }
            }
        }
        // A scalar .temp in an alternate section can also replace a list.
        // Keep scalar-only validation in the point pass.
        let inherited_list = temperature_list(&axes, seed)?.is_some();
        root.guarded_temperature_list |= inherited_list
            && root.deferred_temperature
            && root
                .changes
                .iter()
                .any(|line| split(&line.text).0.eq_ignore_ascii_case(".temp"));
        // Select declarations before scheduling the Cartesian grid, using
        // the same parameter and include processing as the point pass.
        let selected;
        let function_axis = axes
            .iter()
            .any(|l| !split(&l.text).0.eq_ignore_ascii_case(".step") && l.text.contains('('))
            && root.lines.iter().chain(&root.changes).any(|l| {
                let cmd = split(&l.text).0;
                cmd.eq_ignore_ascii_case(".func") || crate::cards::is_include(cmd)
            });
        let swept_temp = if root.guarded_temperature_list || function_axis {
            // Preserve an explicit .step temp even if the list disappears.
            let provisional_temp = inherited_list && root.step_parameters.insert("temp".into());
            let initial = GridPlan::from_lines(&root.params.defs, axes.iter().copied(), seed)?;
            selected = initial
                .select_declarations(root, seed, Env::new())?
                .sections;
            let [base, changes] = &selected;
            axes = Block::merge(
                Block::read(&mut base.iter(), None)?.grid_lines,
                Block::read(&mut changes.iter(), None)?.grid_lines,
            );
            if provisional_temp {
                root.step_parameters.remove("temp");
            }
            temperature_list(&axes, seed)?.is_some()
        } else {
            inherited_list
        };
        if swept_temp {
            root.step_parameters.insert("temp".into());
        }
        // Temperature changes parameters as well as native stamps. Rebuild
        // standalone DC points on the existing temperature grid. The batch
        // planner and control interpreter consume their own sweep cards.
        let rebuild_axis;
        let outer_axis;
        let standalone = (cards.invocation.command == Some("dc") || cards.scalar_dc)
            && cards.analysis.as_deref() == Some("dc")
            && !cards.dc_replaced;
        // Never preselect a guard that depends on a pending outer sweep
        // or a different .alter section. An unconditional .dc is already
        // available on this block without replaying those declarations.
        let sweep = if !standalone {
            None
        } else if axes.is_empty()
            && rows.is_none()
            && !cards
                .lines
                .iter()
                .any(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
            && root.lines.iter().any(|l| {
                crate::cards::is_include(split(&l.text).0)
                    || split(&l.text).0.eq_ignore_ascii_case(".if")
            })
        {
            select_dc(cards, seed)?.pop()
        } else {
            let mut depth = 0usize;
            let mut selected = None;
            for line in root.lines.iter().chain(&root.changes) {
                match lowercase(split(&line.text).0).as_ref() {
                    ".if" => depth += 1,
                    ".endif" => depth = depth.saturating_sub(1),
                    ".dc" => selected = (depth == 0).then_some(*line),
                    _ => {}
                }
            }
            selected.cloned()
        };
        if let Some(line) = sweep {
            let args = split(&line.text).1;
            let (source, rest) = split(args);
            let fields = tokens(args).map_err(|e| located(&line, e))?;
            let first_temp = source.eq_ignore_ascii_case("temp");
            let list = split(rest).0.eq_ignore_ascii_case("list");
            let nested = !list && fields.len() == 8;
            let inner_r = source.starts_with(['r', 'R']);
            let mixed = mixed_dc_axes(&fields);
            if cards.scalar_dc && nested {
                return Err(located(&line, "scalar DC measurements require a single sweep axis; use .step for the outer source").into());
            }
            if inner_r || mixed {
                let name = if inner_r { source } else { fields[4] };
                root.dc_resistor = Some(name.to_ascii_lowercase());
                if sources::step_target(root, name) == sources::StepTarget::Parameter {
                    return Err(located(&line, format!("unknown .dc resistor {name}")).into());
                }
            }
            let rebuild = if nested
                && (fields[4].eq_ignore_ascii_case("temp") || (mixed && !inner_r))
            {
                if first_temp {
                    return Err(located(&line, "duplicate .dc temperature axis").into());
                }
                // Rebuild the outer coordinate and leave the independent
                // source sweep on the inner axis to the solver.
                root.dc_source = Some(SpiceLine {
                    text: format!(".dc {}", fields[..4].join(" ")),
                    source: line.source.clone(),
                });
                Some(fields[4..].join(" "))
            } else if first_temp && nested {
                return Err(located(&line, "nested .dc requires temp as the second axis").into());
            } else if mixed {
                outer_axis = SpiceLine {
                    text: format!(".step {}", fields[4..].join(" ")),
                    source: line.source.clone(),
                };
                axes.push(&outer_axis);
                Some(fields[..4].join(" "))
            } else if (first_temp || inner_r) && (list || fields.len() == 4) {
                Some(args.to_owned())
            } else {
                None
            };
            if let Some(axis) = rebuild {
                rebuild_axis = SpiceLine {
                    text: format!(".step {axis}"),
                    source: line.source,
                };
                root.lines
                    .retain(|l| !split(&l.text).0.eq_ignore_ascii_case(".dc"));
                root.changes
                    .retain(|l| !split(&l.text).0.eq_ignore_ascii_case(".dc"));
                root.dc_replaced = true;
                if root.dc_source.is_none() {
                    root.dc_inner = Some(source.to_ascii_lowercase());
                }
                if split(&axis).0.eq_ignore_ascii_case("temp") {
                    root.step_parameters.insert("temp".into());
                }
                axes.push(&rebuild_axis);
            }
        }
        let sources = Sources::new(axes.iter().map(|l| l.text.as_str()), cards);
        root.remove_axes(!root.guarded_temperature_list && swept_temp);
        let plan = GridPlan::from_lines(&root.params.defs, axes.iter().copied(), seed)?;
        let (grid, temperature) =
            plan.build(rows, Some((root, seed)), BTreeSet::new(), false, prior)?;
        // Keep the expressions when coordinates can depend on a draw. The
        // initial grid still determines scheduling and Cartesian point order.
        let resample = !grid.shape.axes().is_empty()
            && (grid.statistical
                || root.params.defs.values().any(|v| statistical_expression(v))
                || axes.iter().any(|l| statistical_expression(&l.text)));
        let trial_axes = if resample {
            axes.into_iter().cloned().collect()
        } else {
            vec![]
        };
        Ok((grid, temperature, sources, trial_axes))
    }

    fn specialized(
        mut root: Block<'a>,
        seed: DrawKey,
        cards: &'a Cards,
        original_reference: bool,
        prior: usize,
    ) -> Result<Body<'a>> {
        root.sourcepath = Some(&cards.preloaded.sourcepath);
        root.dc_resistor.clone_from(&cards.dc_resistor);
        root.parameter_steps = Block::merge(root.grid_lines.clone(), root.grid_changes.clone())
            .into_iter()
            .filter(|l| {
                let (cmd, args) = split(&l.text);
                cmd.eq_ignore_ascii_case(".step") && step_header(args).is_some()
            })
            .collect();
        if !cards.sets.is_empty() {
            root.apply_sets(cards, seed, prior)?;
        }
        let (grid, temperature, sources, trial_axes) =
            Self::specialized_grid(&mut root, seed, cards, prior)?;
        Ok(Body::Specialized {
            original_reference: original_reference && grid.shape.axes().is_empty(),
            plots: ControlPlots::build(cards, &root, &grid, &temperature, &sources, seed, prior)?,
            hb_spectrum: cards.hb_spectrum,
            dc_replaced: cards.dc_replaced || root.dc_replaced,
            trial_axes,
            sources,
            temperature,
            root: Box::new(root),
            grid,
        })
    }

    fn alter(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        grid_key: DrawKey,
        deferred_views: Option<&'a views::Config>,
    ) -> Result<Self> {
        let mut sections = cards
            .lines
            .split(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"));
        let base = Block::indexed(
            &mut sections.next().unwrap().iter(),
            None,
            &cards.preloaded.bins,
        )?;
        let mut cases = Vec::new();
        let mut prior = 0usize;
        // Keep adjacent and trailing empty sections. Their ordinals still
        // identify independent runs of the original base sweep.
        for (epoch, section) in std::iter::once(None).chain(sections.map(Some)).enumerate() {
            // Filter after enumeration to preserve the original .alter
            // coordinate even when only some cases declare this analysis.
            if let Some(kind) = cards.alter_analysis {
                if !section.unwrap_or_default().iter().any(|line| {
                    matches!(Directive::line(&line.text), Directive::Execute(k) if k == kind)
                }) {
                    continue;
                }
            }
            // Every case contributes at least one point, even without axes.
            crate::limits::sweep(".alter sweep", prior, 1)?;
            let mut root = base.clone();
            if let Some(lines) = section {
                let overlay = Block::indexed(&mut lines.iter(), None, &cards.preloaded.bins)?;
                root.overlay(overlay);
                root.swept_analyses = cards.rows.as_ref().map(|r| &r.swept_analyses);
            }
            if let Some(config) = deferred_views {
                root.deferred_views = Some(config);
            } else if let Some(config) = &cards.cosim_config {
                let plan = views::check_paths(config, &root, false)?;
                plan.require_available()?;
                root.swaps = plan.into_swaps();
            }
            let case = Self {
                transient: None,
                rows: cards.rows.as_ref(),
                body: Self::specialized(root, grid_key, cards, false, prior)?,
                preserve_transient_names: false,
                seed,
                cards,
                meter_native_lines: cards.meter_native_lines,
                pins: pins.clone(),
            }
            .validate_rows()?;
            prior = prior.saturating_add(case.point_count());
            cases.push((epoch, case));
        }
        Self::alter_cases(cards, seed, pins, cases)
    }

    fn alter_cases(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        cases: Vec<(usize, Self)>,
    ) -> Result<Self> {
        let mut ends = Vec::with_capacity(cases.len());
        let mut count = 0usize;
        for (_, case) in &cases {
            if let Some(rows) = case.rows.filter(|r| r.labels().any(|k| k == "alter")) {
                return Err(
                    format!("{}: the alter sweep axis is already in use", rows.origin).into(),
                );
            }
            if case.grid().axes().iter().any(|(k, _)| k == "alter") {
                let at = cards
                    .lines
                    .iter()
                    .find(|l| is_alter_step(&l.text))
                    .and_then(|l| l.source.as_ref());
                return Err(located_at(at, "the alter sweep axis is already in use").into());
            }
            count = count
                .checked_add(case.point_count())
                .ok_or(".alter point count overflow")?;
            crate::limits::points(".alter sweep", count)?;
            ends.push(count);
        }
        Ok(Self {
            transient: None,
            rows: None,
            body: Body::Alter { cases, ends },
            preserve_transient_names: false,
            cards,
            meter_native_lines: cards.meter_native_lines,
            pins,
            seed,
        })
    }

    fn case(&self, index: usize) -> Result<(&Self, usize, Option<usize>)> {
        if let Body::Alter { cases, ends } = &self.body {
            let n = ends.partition_point(|&end| end <= index);
            let (ordinal, case) = cases.get(n).ok_or(".alter point index out of range")?;
            return Ok((
                case,
                index - if n == 0 { 0 } else { ends[n - 1] },
                Some(*ordinal),
            ));
        }
        Ok((self, index, None))
    }
    fn validate_rows(self) -> Result<Self> {
        if let Some(rows) = self.rows {
            let grid = self.grid();
            grid.point_count()
                .checked_mul(rows.rows.len())
                .ok_or("row sweep size overflow")?;
            for name in rows.labels() {
                if grid.axes().iter().any(|(k, _)| k == name) {
                    return Err(format!("{}: duplicate sweep axis {name}", rows.origin).into());
                }
            }
        }
        Ok(self)
    }

    // A continued DC sweep is one deck point per independent grid corner.
    // Bind just the first source value here. The solver advances the rest.
    fn binding_rows(&self) -> Option<&crate::rows::RowAxis> {
        match self.body {
            Body::Spectre(template) => self.rows.or(template.dc_values.as_deref()),
            _ => self.rows,
        }
    }

    // Scalar MC schedules one output point per row. Its private circuit must
    // reach that row through the preceding biases, even on a list reversal.
    pub(super) fn dc_row(&self, index: usize) -> Result<Option<DcRow<'_>>> {
        let (case, point, _) = self.case(index)?;
        let Body::Spectre(template) = case.body else {
            return Ok(None);
        };
        let Some(rows) = template.dc_source_rows() else {
            return Ok(None);
        };
        let row = case.plot_point(point).1 / case.grid().point_count();
        Ok(rows.dc_source.as_deref().map(|source| DcRow {
            source,
            preceding: &rows.rows[..row],
            value: rows.rows[row][0],
        }))
    }

    fn plot_point(&self, index: usize) -> (Option<usize>, usize) {
        if let Body::Spectre(template) = self.body {
            return (
                None,
                template.grid_points.get(index).copied().unwrap_or(index),
            );
        }
        if let Body::Specialized { plots, .. } = &self.body {
            if let Some(&(plot, point)) = plots.points.get(index) {
                return (Some(plot), point);
            }
        }
        (None, index)
    }

    pub(crate) fn has_control_output(&self) -> bool {
        self.cards.has_control_output
            || match &self.body {
                Body::Alter { cases, .. } => {
                    cases.iter().any(|(_, case)| case.has_control_output())
                }
                Body::Specialized { plots, .. } => plots.output,
                _ => false,
            }
    }

    fn row_point(&self, index: usize) -> Result<(usize, Env)> {
        if index >= self.point_count() {
            return Err("sweep index out of range".into());
        }
        let (_, index) = self.plot_point(index);
        let n = self.grid().point_count();
        let bindings = self
            .binding_rows()
            .into_iter()
            .flat_map(|r| r.bindings(index / n))
            .map(|(k, v)| (k.clone(), v))
            .collect();
        Ok((index % n, bindings))
    }

    pub(super) fn point_parameters(&self, index: usize) -> Result<Env> {
        if let Body::Alter { .. } = self.body {
            let (case, point, _) = self.case(index)?;
            return case.point_parameters(point);
        }
        let (inner, mut bindings) = self.row_point(index)?;
        match &self.body {
            Body::Specialized {
                grid,
                root,
                sources,
                ..
            } if !grid.lists.is_empty() => {
                grid.coordinates(inner, self.draw_key(0), root, sources, bindings)
            }
            Body::Spectre(template) => template.coordinates(index, inner, bindings),
            _ if bindings.is_empty() => Ok(self.grid().coordinates(inner)?),
            _ => {
                bindings.extend(self.grid().coordinates(inner)?);
                Ok(bindings)
            }
        }
    }

    pub(super) fn spectre_parameters(
        &self,
        index: usize,
        key: DrawKey,
        trial: Option<&Trial>,
    ) -> Result<Env> {
        let (case, point, _) = self.case(index)?;
        if let (Body::Spectre(template), Some(trial)) = (&case.body, trial) {
            if let Some(grid) = &template.at_point(point).dynamic_grid {
                let (inner, bindings) = case.row_point(point)?;
                return trial.guard(|| {
                    grid.evaluate_lists(
                        inner,
                        key.named(""),
                        bindings,
                        Some((key, trial)),
                        |_, _| Ok(None),
                    )
                });
            }
        }
        case.point_parameters(point)
    }

    pub fn point_count(&self) -> usize {
        match &self.body {
            Body::Alter { ends, .. } => *ends.last().unwrap(),
            Body::Spectre(template) if !template.grid_points.is_empty() => {
                template.grid_points.len()
            }
            Body::Specialized { plots, .. } if !plots.points.is_empty() => plots.points.len(),
            _ => self.grid().point_count() * self.rows.map_or(1, |r| r.rows.len()),
        }
    }
    // An inner temperature or resistance grid requires one fresh deck
    // per sample, but remains one curve for measurements and MC trials.
    pub(crate) fn dc_curve(&self, point: usize) -> Result<Option<(&str, std::ops::Range<usize>)>> {
        let (case, local, _) = self.case(point)?;
        if let Body::Specialized { root, .. } = &case.body {
            if let Some(axis) = root.dc_inner.as_deref() {
                let n = case.inner_axis_len(local, axis)?;
                let start = point - local % n;
                return Ok(Some((axis, start..start + n)));
            }
        }
        Ok(None)
    }

    // Schedule one trial per outer point. Each trial owns all bias
    // samples on its inner DC curve, including repeated LIST entries.
    pub(crate) fn scalar_points(&self) -> Result<Vec<usize>> {
        let mut points = Vec::new();
        let mut i = 0;
        while i < self.point_count() {
            points.push(i);
            i = self.dc_curve(i)?.map_or(i + 1, |(_, range)| range.end);
        }
        Ok(points)
    }

    // A rebuilt DC sweep is appended last, so each contiguous run
    // of its coordinates belongs to one outer .step point.
    pub(super) fn inner_axis_len(&self, point: usize, axis: &str) -> Result<usize> {
        let (case, _, _) = self.case(point)?;
        case.grid()
            .axes()
            .last()
            .filter(|(name, values)| name == axis && !values.is_empty())
            .map(|(_, values)| values.len())
            .ok_or_else(|| format!("missing inner dc axis {axis}").into())
    }

    pub fn axes(&self) -> Vec<String> {
        self.output_axes(false)
    }

    pub(crate) fn scalar_axes(&self) -> Vec<String> {
        self.output_axes(true)
    }

    fn output_axes(&self, scalar: bool) -> Vec<String> {
        let inner = match &self.body {
            Body::Specialized { root, .. } if scalar => root.dc_inner.as_ref(),
            _ => None,
        };
        match &self.body {
            Body::Alter { cases, .. } => {
                let mut names = vec![String::from("alter")];
                for k in cases.iter().flat_map(|(_, case)| case.output_axes(scalar)) {
                    if !names.contains(&k) {
                        names.push(k);
                    }
                }
                names
            }
            _ => self
                .plot_point(0)
                .0
                .map(|_| String::from("alter"))
                .into_iter()
                .chain(
                    self.rows
                        .into_iter()
                        .flat_map(|r| r.labels())
                        .chain(
                            self.grid()
                                .axes()
                                .iter()
                                .map(|(k, _)| k)
                                .filter(|name| Some(*name) != inner),
                        )
                        .cloned(),
                )
                .collect(),
        }
    }
    fn grid(&self) -> &SweepGrid {
        match &self.body {
            Body::Alter { .. } => unreachable!("grid belongs to an individual case"),
            Body::Spectre(template) => template.grid(),
            Body::Native { template, .. } => template.grid(),
            Body::Specialized { grid, .. } => &grid.shape,
        }
    }

    pub fn reference_lines<'b>(
        &self,
        index: usize,
        cards: &'b Cards,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<std::borrow::Cow<'b, [SpiceLine]>> {
        let mut lines = self.reference_at(index, cards, inputs, None)?;
        // Specialized references already emit all bound parameters and
        // apply source steps directly. Only raw SPICE needs grid overrides.
        let (case, point, _) = self.case(index)?;
        if let Body::Native { template, .. } = &case.body {
            for (name, value) in template.grid().coordinates(point)? {
                lines.to_mut().push(SpiceLine {
                    text: format!(".param {name}={value:e}"),
                    source: None,
                });
            }
        }
        Ok(lines)
    }

    // A source inserted into a shared .subckt would affect every sibling.
    // Return the private definition belonging to the requested instance path.
    pub fn reference_at<'b>(
        &self,
        index: usize,
        cards: &'b Cards,
        inputs: &mut BTreeSet<PathBuf>,
        instance: Option<(&str, &mut String)>,
    ) -> Result<std::borrow::Cow<'b, [SpiceLine]>> {
        self.render_reference(index, cards, inputs, instance, true)
    }

    fn render_reference<'b>(
        &self,
        index: usize,
        cards: &'b Cards,
        inputs: &mut BTreeSet<PathBuf>,
        instance: Option<(&str, &mut String)>,
        ngspice: bool,
    ) -> Result<std::borrow::Cow<'b, [SpiceLine]>> {
        let (case, point, _) = self.case(index)?;
        let specialized;
        let body = if instance.is_some() && matches!(case.body, Body::Native { .. }) {
            specialized = Template::specialized(
                Block::indexed(
                    &mut cards.spice_lines()?.iter(),
                    None,
                    &cards.preloaded.bins,
                )?,
                DrawKey::new(case.seed, 0),
                cards,
                false,
                0,
            )?;
            &specialized
        } else {
            &case.body
        };
        if let Body::Specialized {
            root,
            grid,
            temperature,
            sources,
            hb_spectrum,
            original_reference,
            ..
        } = body
        {
            if ngspice && *original_reference && instance.is_none() {
                return Ok(cards.spice_lines()?.into());
            }
            let mut data = Expansion {
                reference: true,
                hb_spectrum: *hb_spectrum,
                ngspice,
                reference_instance: instance,
                seed: DrawKey::new(case.seed, 0),
                waves: Some(&self.cards.waves),
                include_cache: IncludeCache::for_cards(self.cards),
                ..Default::default()
            };
            let mut out = Vec::new();
            let (plot, grid_point) = case.plot_point(point);
            data.control = ControlSelection::run(case.cards, plot);
            let coordinates = if case.rows.is_some() {
                case.point_parameters(point)?
            } else {
                grid.coordinates(grid_point, data.seed, root, sources, Env::new())?
            };
            data.sources = sources.at_point(&coordinates)?;
            data.set_point_temperature(
                root,
                &coordinates,
                temperature,
                grid_point / grid.shape.point_count(),
                inputs,
            )?;
            data.render_point(root, &coordinates, case.pins.as_deref(), false, &mut out)?;
            data.finish_bins(&mut out)?;
            // The native run already reports cross-directive warnings.
            data.initial.report(!ngspice)?;
            if data.sources.has_steps() {
                prepare_lines(&mut out, &data.sources, self.cards, false)?;
            }
            inputs.append(&mut data.inputs);
            return Ok(out.into());
        }
        Ok(cards.spice_lines()?.into())
    }

    // check-bin supplies metres, but M-card expressions consume drawn units.
    // Resolve the selected options before attempting to select any model bins.
    pub(super) fn bin_probe_scale(&self) -> Result<f64> {
        let Body::Specialized {
            root,
            sources,
            temperature,
            ..
        } = &self.body
        else {
            return Ok(1.);
        };
        let coordinates = self.point_parameters(0)?;
        let mut data = Expansion {
            sources: sources.at_point(&coordinates)?,
            seed: self.draw_key(0),
            waves: Some(&self.cards.waves),
            include_cache: IncludeCache::for_cards(self.cards),
            ..Default::default()
        };
        data.set_point_temperature(root, &coordinates, temperature, 0, &mut BTreeSet::new())?;
        data.render_point(root, &coordinates, None, false, &mut Vec::new())?;
        Ok(data.scale.unwrap_or(1.))
    }

    pub fn elaborate(&self, index: usize, inputs: &mut BTreeSet<PathBuf>) -> Result<ParsedDeck> {
        self.elaborate_run(index, 0, inputs)
    }

    pub fn elaborate_run(
        &self,
        index: usize,
        run: u64,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<ParsedDeck> {
        self.elaborate_sample(index, self.draw_key(run), inputs, None, None)
            .map(|(deck, _)| deck)
    }

    pub(super) fn draw_key(&self, run: u64) -> DrawKey<'static> {
        DrawKey::new(self.seed, run)
    }

    fn trial_parameters(
        &self,
        index: usize,
        key: DrawKey,
    ) -> Result<(Env, Option<TemperaturePlan>)> {
        if let Body::Specialized {
            root,
            grid,
            sources,
            trial_axes,
            ..
        } = &self.body
        {
            if !trial_axes.is_empty() {
                let plan = GridPlan::from_lines(&root.params.defs, trial_axes, key)?;
                let (trial, temperature) =
                    plan.build(self.rows, Some((root, key)), BTreeSet::new(), false, 0)?;
                // Each scheduled point must retain its ordinal on every axis.
                fn shape(grid: &SweepGrid) -> impl Iterator<Item = (&str, usize)> {
                    grid.axes()
                        .iter()
                        .map(|(name, values)| (name.as_str(), values.len()))
                }
                if !shape(&grid.shape).eq(shape(&trial.shape)) {
                    return Err("statistical draw changed the sweep grid shape".into());
                }
                let (inner, bindings) = self.row_point(index)?;
                let point = trial.coordinates(inner, key, root, sources, bindings)?;
                return Ok((point, Some(temperature)));
            }
            // A later prefix can select a statistical function even when
            // the first prefix used to validate the grid was deterministic.
            if !grid.lists.is_empty() {
                let (inner, bindings) = self.row_point(index)?;
                return Ok((grid.coordinates(inner, key, root, sources, bindings)?, None));
            }
        }
        Ok((self.point_parameters(index)?, None))
    }

    // A device can fail to elaborate after the grid was successfully drawn.
    // Replay only the grid with the same key to recover that trial's labels.
    pub(super) fn trial_coordinates(
        &self,
        index: usize,
        run: u64,
        variation: Variation,
    ) -> Result<Env> {
        let (case, point, alter) = self.case(index)?;
        let key = self.draw_key(run);
        let mut coordinates = if let Some(stats) = case
            .spectre_at(point)?
            .and_then(|t| t.statistics.as_deref())
        {
            let trial = Trial::new(stats, variation);
            trial.replay(|| case.spectre_parameters(point, key, Some(&trial)))?
        } else {
            case.trial_parameters(point, key)?.0
        };
        case.label_row(point, &mut coordinates);
        if let Some(alter) = alter {
            coordinates.insert("alter".into(), alter as f64);
        }
        Ok(coordinates)
    }

    fn label_row(&self, index: usize, coordinates: &mut Env) {
        let (plot, index) = self.plot_point(index);
        if let Some(plot) = plot {
            coordinates.insert("alter".into(), plot as f64);
        }
        if let Some(name) = self.rows.and_then(|r| r.name.as_ref()) {
            coordinates.insert(name.clone(), (index / self.grid().point_count()) as f64);
        }
    }

    pub(super) fn elaborate_sample(
        &self,
        index: usize,
        key: DrawKey,
        inputs: &mut BTreeSet<PathBuf>,
        statistics: Option<&Trial>,
        sampled: Option<(&crate::spectre::Template, Env)>,
    ) -> Result<(ParsedDeck, Env)> {
        if let (case, point, Some(alter)) = self.case(index)? {
            let (deck, mut coordinates) =
                case.elaborate_sample(point, key, inputs, statistics, sampled)?;
            coordinates.insert("alter".into(), alter as f64);
            return Ok((deck, coordinates));
        }
        if let Some(config) = &self.cards.cosim_config {
            inputs.extend(config.module_inputs().cloned());
        }
        let (sampled, mut coordinates, trial_temperature) = match sampled {
            Some((template, coordinates)) => (Some(template), coordinates, None),
            None => {
                let (coordinates, temperature) = self.trial_parameters(index, key)?;
                (None, coordinates, temperature)
            }
        };
        let mut data = Expansion {
            hierarchy_warnings: Some(&self.cards.option_warnings),
            statistics,
            seed: key,
            waves: Some(&self.cards.waves),
            include_cache: IncludeCache::for_cards(self.cards),
            ..Default::default()
        };
        let (mut deck, check_waveforms) = match &self.body {
            Body::Alter { .. } => unreachable!(),
            Body::Spectre(template) => {
                let (i, bindings) = self.row_point(index)?;
                let (template, index) =
                    sampled.map_or_else(|| (template.at_point(index), i), |t| (t, 0));
                let (index, bindings) = if template.dynamic_grid.is_some() {
                    (0, &coordinates)
                } else {
                    (index, &bindings)
                };
                let deck = template.point(index, bindings, &mut data.extra, &mut data.rf)?;
                data.startup = template.startup.clone();
                if let Some(hierarchy) = &template.spice_devices {
                    data.bind_spice_devices(hierarchy, &deck)?;
                }
                if template.dc_list.is_some()
                    || !template.measurements.is_empty()
                    || !template.four.is_empty()
                {
                    let scope = Scope {
                        env: ScopedEnv::from(&deck.parameters),
                        ..Default::default()
                    };
                    if let Some((source, fields, origin)) = &template.dc_list {
                        data.set_dc_list(source, fields, &scope)
                            .map_err(|e| format!("{origin}: {e}"))?;
                    }
                    for (args, origin) in &template.four {
                        data.four(args, &scope, Some(origin))
                            .map_err(|e| format!("{origin}: {e}"))?;
                    }
                    for (args, origin, number) in &template.measurements {
                        data.measure(args, &scope, *number, Some(origin))
                            .map_err(|e| format!("{origin}: {e}"))?;
                    }
                }
                (deck, true)
            }
            Body::Native {
                template,
                prepared,
                measurements,
                four,
                soa,
            } => {
                data.rf.noise_origin = prepared.noise_origin.clone();
                let mut deck = template.point(index).map_err(analysis_cards::diagnostic)?;
                deck.dc_origin = prepared.dc_origin.clone();
                let scope = Scope {
                    env: ScopedEnv::from(&deck.parameters),
                    ..Default::default()
                };
                for line in measurements {
                    data.measure(
                        split(&line.text).1,
                        &scope,
                        crate::expr::measurement_scalar,
                        line.source.as_ref(),
                    )
                    .map_err(|e| located(line, e))?;
                }
                for line in four {
                    data.four(split(&line.text).1, &scope, line.source.as_ref())
                        .map_err(|e| located(line, e))?;
                }
                for line in soa {
                    let (directive, args) = split(&line.text);
                    data.soa(
                        args,
                        &scope,
                        directive.eq_ignore_ascii_case(".assert"),
                        line.source.as_ref(),
                    )
                    .map_err(|e| located(line, e))?;
                }
                (deck, prepared.check_waveforms)
            }
            Body::Specialized {
                root,
                sources,
                temperature,
                grid,
                hb_spectrum,
                dc_replaced,
                ..
            } => {
                data.layout = self
                    .transient
                    .as_ref()
                    .map(|opts| BoundLayout::new(opts.fold));
                data.hb_spectrum = *hb_spectrum;
                data.dc_replaced = *dc_replaced;
                let (plot, grid_point) = self.plot_point(index);
                data.control = ControlSelection::run(self.cards, plot);
                data.sources = sources.at_point(&coordinates)?;
                data.set_point_temperature(
                    root,
                    &coordinates,
                    trial_temperature.as_ref().unwrap_or(temperature),
                    grid_point / grid.shape.point_count(),
                    inputs,
                )?;
                // Large corner tables can contain thousands of coefficients
                // used only by model equations evaluated in this front end.
                if root.literals.is_some() || root.params.defs.len() >= 64 {
                    data.root_params = Some(Env::new());
                }
                let mut out = Vec::new();
                data.render_point(
                    root,
                    &coordinates,
                    self.pins.as_deref(),
                    self.preserve_transient_names && self.point_count() == 1,
                    &mut out,
                )?;
                out.extend(root.dc_source.iter().cloned());
                data.check_statistics()?;
                inputs.append(&mut data.inputs);
                data.finish_bins(&mut out)?;
                if let Some(scale) = data.scale {
                    scale_geometry(&mut out, scale)?;
                }
                if let Some(rc) = &self.cards.sens_rc {
                    rc.append_to(&mut out);
                }
                let prepared = prepare_lines(&mut out, &data.sources, self.cards, false)?;
                data.rf.noise_origin = prepared.noise_origin;
                drop(data.sources);
                if self.meter_native_lines {
                    meter_lines(&mut out);
                }
                out.iter_mut().try_for_each(normalize_spice_units)?;
                if let Some(layout) = &mut data.layout {
                    if let Some(cache) = data.model_cache.as_ref().filter(|_| layout.fold) {
                        layout.record_bins(cache, inputs);
                    } else {
                        layout.outputs.advisory_cards(inputs, &mut HashMap::new());
                    }
                }
                if let Some(cache) = data.model_cache {
                    cache.hoist(&mut out, &mut data.router, data.scale.unwrap_or(1.))?;
                }
                let ports = self
                    .pins
                    .as_ref()
                    .map_or(&[][..], |net| net.flat_ports.as_slice());
                let parse_lines = |lines: Vec<SpiceLine>| {
                    if let Some(cards) = root.stream.filter(|_| self.transient.is_none()) {
                        debug_assert!(ports.is_empty());
                        SpiceTemplate::from_stream(
                            lines.iter().flat_map(|line| cards.stream_line(line)),
                        )
                        .and_then(|template| template.point(0))
                    } else {
                        zams_solve::parse_spice_lines_with_ports(lines, ports)
                    }
                    .map_err(analysis_cards::diagnostic)
                };
                let parse = |lines, params| -> Result<SpiceDeck> {
                    let deck = match params {
                        Some(params) => parse_bound_lines(lines, params, parse_lines),
                        None => parse_lines(lines),
                    }?;
                    if let Some(rc) = &self.pins {
                        rc.check_connections(&deck)?;
                    }
                    Ok(deck)
                };
                let mut deck = if let (Some(options), Some(layout)) = (&self.transient, data.layout)
                {
                    // The solver owns terminal qualification, bin selection and
                    // inherited multiplicity. Inspect that exact flat view before
                    // changing any of the per-call definitions.
                    let bound = parse(out.clone(), data.root_params.clone())?;
                    let mut layout = *layout;
                    layout
                        .outputs
                        .observe(&bound, &data.extra, &data.rf, &data.measures);
                    let stats = layout.optimize(
                        options,
                        &bound,
                        &data.router,
                        &mut out,
                        &mut data.startup,
                    )?;
                    if options.profile_lumping {
                        let _ = writeln!(
                            std::io::stderr(),
                            "profile lumped_caps={}->{}",
                            stats.coupling_caps,
                            stats.coupling_caps - stats.lumped_caps
                        );
                    }
                    let changed = stats.caps
                        + stats.lumped_caps
                        + stats.mos
                        + stats.parallel_caps
                        + stats.floating_stubs
                        + stats.eliminated
                        != 0;
                    *options.result.lock().unwrap() = stats;
                    if changed {
                        out.retain(|line| !line.text.is_empty());
                        parse(out, data.root_params)?
                    } else {
                        bound
                    }
                } else {
                    parse(out, data.root_params)?
                };
                deck.dc_origin = prepared.dc_origin.or(data.dc_origin.take());
                // Bin declarations and lexical lookup went through the native
                // reader. Restore their evaluated fields before model routing.
                for (name, card) in std::mem::take(&mut data.router.compiled) {
                    *deck
                        .models
                        .get_mut(&name)
                        .ok_or_else(|| format!("missing routed model {name}"))? =
                        Arc::unwrap_or_clone(card);
                }
                (deck, prepared.check_waveforms)
            }
        };
        resolve_options(&mut deck, self.cards)?;
        deck.series_branch_mode = match self.cards.analysis.as_deref() {
            Some("ac" | "acmatch" | "tf" | "xf" | "pz" | "noise") => SeriesBranchMode::SmallSignal,
            Some("sens") if deck.sens.as_ref().is_some_and(|s| s.sweep.is_some()) => {
                SeriesBranchMode::SmallSignal
            }
            Some("dc" | "op" | "dcmatch") => SeriesBranchMode::Dc,
            _ => SeriesBranchMode::Standard,
        };
        if matches!(self.cards.analysis.as_deref(), Some("pnoise" | "hbnoise"))
            || (self.cards.analysis.as_deref() == Some("tran")
                && deck.options.contains_key("trannoise_fmax"))
            || (self.cards.analysis.as_deref() == Some("hb")
                && ["hbnoise", "pnoise"].iter().any(|key| {
                    data.rf
                        .hb_readouts
                        .get(*key)
                        .is_some_and(|r| r.flicker != Some(false))
                }))
        {
            validate_bjt_noise(&deck)?;
        }
        if check_waveforms {
            sources::check_waveforms(&deck)?;
        }
        if data.dc_list.is_some() && deck.dc.is_some() {
            return Err("multiple .dc analysis cards".into());
        }
        data.initial.report(true)?;
        // The effective .tran can follow .meas or vary between sweep points.
        if deck.tran_start > 0. {
            for measure in &mut data.measures {
                measure.default_tran_start(deck.tran_start);
            }
        }
        // SPICE uses the single-copy L values in the mutual term. After
        // reducing each self inductance to L/m, normalize K to preserve
        // that term before passivity checks and sensitivity stamping.
        // Wait for all windings so forward references work too.
        if !data.winding_multipliers.is_empty() {
            for (device, _) in &mut data.extra {
                if let Extra::Mutual(_, a, b, k) = device {
                    for winding in [a, b] {
                        if let Some(m) = data.winding_multipliers.get(winding) {
                            *k *= m.sqrt();
                        }
                    }
                }
            }
        }
        data.rf.native_line_meters = self.meter_native_lines;
        self.label_row(index, &mut coordinates);
        Ok((
            (
                deck,
                data.extra,
                data.measures,
                data.four,
                data.soa,
                data.router,
                data.rf,
                data.dc_list,
                data.current_multipliers,
                data.scoped_saves,
                data.startup,
            ),
            coordinates,
        ))
    }
}

// Preserve the complete top-level parameter table for observers. Only pass
// names still visible in the rendered cards through the solver's expression
// parser. Scan every lexical scope, including bare operands and local defaults.
fn parse_bound_lines(
    lines: Vec<SpiceLine>,
    mut params: Env,
    parse: impl FnOnce(Vec<SpiceLine>) -> Result<SpiceDeck>,
) -> Result<SpiceDeck> {
    let mut declarations = Vec::new();
    for line in &lines {
        if params.is_empty() {
            break;
        }
        for word in line
            .text
            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
        {
            if word.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
                if let Some((key, x)) = params.remove_entry(lowercase(word).as_ref()) {
                    declarations.push(SpiceLine {
                        text: format!(".param {key}={x:e}"),
                        source: None,
                    });
                }
            }
        }
    }
    // Consume the source buffer before the parser expands the hierarchy.
    declarations.extend(lines);
    let mut deck = parse(declarations)?;
    deck.parameters.append(&mut params);
    Ok(deck)
}

// The native reader accepts scale factors but not trailing unit labels.
// Restrict rewriting to values so terminals, model names and probes survive.
pub(super) fn normalize_spice_units(line: &mut SpiceLine) -> Result<()> {
    if !line.text.as_bytes().windows(2).any(|w| {
        (w[0].is_ascii_digit() || w[0] == b'.')
            && w[1].is_ascii_alphabetic()
            && !matches!(w[1], b'e' | b'E')
    }) {
        return Ok(());
    }
    let (cmd, args) = split(&line.text);
    let cmd = lowercase(cmd);
    let bindings = matches!(cmd.as_ref(), ".param" | ".params" | ".step" | ".temp");
    let values = match cmd.as_ref() {
        // Measurement operands have their own unit parser.
        ".meas" | ".measure" | "pre_osdi" => return Ok(()),
        ".tran" | ".ac" | ".dc" | ".options" | ".option" => args,
        _ if bindings => args,
        _ if cmd.starts_with(['v', 'i', 'l']) => {
            sources::prefix(args).map_err(|e| located(line, e))?.1
        }
        _ if cmd.starts_with(['r', 'c']) => split(split(args).1).1,
        _ => args.split_once('=').map_or("", |(_, tail)| tail),
    };
    if !values.is_empty() {
        let start = line.text.trim_end().len() - values.len();
        let normalized = if bindings {
            crate::expr::decimal_bindings(values)
        } else {
            crate::expr::normalize_literals(values, true)
        }
        .map_err(|e| located(line, e))?;
        if normalized != values {
            line.text
                .replace_range(start..start + values.len(), &normalized);
        }
    }
    Ok(())
}

pub(super) fn statistical_expression(s: &str) -> bool {
    function_calls(s).any(|name| {
        ["gauss", "agauss", "unif", "aunif"]
            .iter()
            .any(|f| name.eq_ignore_ascii_case(f))
    })
}

fn function_calls(s: &str) -> impl Iterator<Item = &str> {
    function_sites(s).map(|(name, _)| name)
}

pub(super) fn function_sites(s: &str) -> impl Iterator<Item = (&str, &str)> {
    s.match_indices('(').map(|(i, _)| {
        let name = s[..i]
            .trim_end()
            .rsplit(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .next()
            .unwrap_or("");
        (name, &s[i + 1..])
    })
}

pub(super) fn spice_resistance(args: &str) -> bool {
    let value = split(split(args).1).1;
    value
        .split_once('=')
        .is_some_and(|(key, _)| key.trim().eq_ignore_ascii_case("r"))
        || behavioral_resistance(value)
}

fn behavioral_resistance(expr: &str) -> bool {
    function_calls(expr)
        .any(|name| name.eq_ignore_ascii_case("v") || name.eq_ignore_ascii_case("i"))
        || expr
            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|word| word.eq_ignore_ascii_case("time"))
}

// Only a literal +0 (including a bound parameter) disables a coefficient.
// Never infer one from a trial bias, cancellation or an underflowing product.
fn fold_resistance_zeros(expr: &mut Expr) {
    fn zero(e: &Expr) -> bool {
        matches!(e, Expr::Number(x) if x.to_bits() == 0)
    }

    // A signed operand can produce -0. Even a square can overflow, as
    // can subtracting two finite node voltages. Only discard an absolute
    // value whose input is finite for every finite solver state.
    fn nonnegative_probe(e: &Expr) -> bool {
        let Expr::Call(f, args) = e else {
            return false;
        };
        f == "abs"
            && match args.as_slice() {
                [Expr::Voltage(p, n)] => p == "0" || n == "0" || p == n,
                [Expr::Current(_)] => true,
                _ => false,
            }
    }

    match expr {
        Expr::Neg(x) | Expr::Table(_, x) => fold_resistance_zeros(x),
        Expr::Call(_, args) => args.iter_mut().for_each(fold_resistance_zeros),
        Expr::Op(op, x, y) => {
            fold_resistance_zeros(x);
            fold_resistance_zeros(y);
            match op.as_str() {
                "*" if zero(x) || zero(y) => {
                    let other = if zero(x) { y } else { x };
                    if other.independent(false) {
                        // Preserve the sign of a constant product. A resulting
                        // -0 must not disable a probe in an enclosing product.
                        if let Ok(v) = other.constant_value() {
                            *expr = Expr::Number(0. * v);
                        }
                    } else if nonnegative_probe(other) {
                        *expr = Expr::Number(0.);
                    }
                }
                "/" if zero(x) => {
                    if let Ok(v) = expr.constant_value() {
                        *expr = Expr::Number(v);
                    }
                }
                _ => (),
            }
        }
        _ => (),
    }
}

// The linear stamp evaluates V * R.recip(), while the behavioral law
// evaluates V / R. Only powers of two have an exact binary reciprocal.
// Check the effective resistance after temperature and multiplicity scaling.
fn exact_linear_resistance(r: f64) -> bool {
    r.is_normal() && r > 0. && r.to_bits() & ((1 << 52) - 1) == 0
}

// Fold parameter-only subtrees with the CLI's signed power semantics. Keep
// probes local to the emitted subcircuit and leave time-dependent terms live.
fn reference_law(expr: &Expr) -> Result<String> {
    if expr.independent(false) {
        return Ok(format!("({:e})", expr.constant_value()?));
    }
    Ok(match expr {
        Expr::Voltage(p, n) if n == "0" => format!("v({p})"),
        Expr::Voltage(p, n) => format!("v({p},{n})"),
        Expr::Current(branch) => format!("i({branch})"),
        Expr::Time => "time".into(),
        Expr::Neg(x) => format!("(-{})", reference_law(x)?),
        Expr::Op(op, x, y) => format!("({}{op}{})", reference_law(x)?, reference_law(y)?),
        Expr::Call(name, args) if name == "if" && args[0].independent(false) => {
            // Keep the CLI's lazy branch semantics when the selector is
            // known but the selected expression still references a probe.
            let branch = if args[0].constant_value()? != 0. {
                1
            } else {
                2
            };
            reference_law(&args[branch])?
        }
        Expr::Call(name, args) => {
            let args = args.iter().map(reference_law).collect::<Result<Vec<_>>>()?;
            match name.as_str() {
                "if" => format!("({} ? {} : {})", args[0], args[1], args[2]),
                "log" => format!("ln({})", args[0]),
                _ => format!("{name}({})", args.join(",")),
            }
        }
        _ => return Err("unsupported ngspice behavioral expression".into()),
    })
}

fn plain_voltage_control(args: &str) -> bool {
    let mut fields = args.split_whitespace();
    !args.contains([',', '(', ')', '='])
        && fields
            .nth(4)
            .is_some_and(|gain| crate::expr::scalar(gain).is_ok())
        && fields.next().is_none()
}

fn reference_source(cmd: &str, extra: &Extra, original: &str) -> Result<String> {
    use crate::devices::{BehaviorKind, Control};
    if matches!(extra, Extra::Behavior { .. }) {
        let (_, args) = split(original);
        let (_, _, assignment) = crate::cards::positional_pair(args);
        // Keep native power chains intact even when another card forced
        // hierarchy expansion. The reference deck carries the scoped .params.
        // Reprinting the parsed tree would impose our own associativity.
        if (cmd.starts_with('b') || crate::devices::eg_value(assignment).is_some())
            && assignment.matches("**").count() + assignment.matches('^').count() >= 2
            && !dialect_expression(assignment)
            && !statistical_expression(assignment)
        {
            return Ok(original.to_owned());
        }
    }
    Ok(match extra {
        Extra::Linear {
            p,
            n,
            control,
            gain,
            ..
        } => {
            let input = match control {
                Control::Voltage { p, n, .. } => format!("{p} {n}"),
                Control::Current(branch) => branch.clone(),
            };
            format!("{cmd} {p} {n} {input} {gain:e}")
        }
        Extra::Behavior {
            p, n, kind, expr, ..
        } if cmd.starts_with('b') => {
            let mode = if matches!(kind, BehaviorKind::Voltage) {
                "V"
            } else {
                "I"
            };
            format!("{cmd} {p} {n} {mode}={}", reference_law(expr)?)
        }
        // Keep E/G branch names for current probes. Their VALUE expressions
        // need the same scoped parameters and conditional syntax as B sources.
        Extra::Behavior { p, n, expr, .. } => {
            let (_, args) = split(original);
            let (_, _, law) = crate::cards::positional_pair(args);
            if crate::devices::eg_value(law).is_some() {
                format!("{cmd} {p} {n} VALUE={{{}}}", reference_law(expr)?)
            } else {
                original.to_owned()
            }
        }
        _ => original.to_owned(),
    })
}

// Plain arithmetic can otherwise bypass the bounded CLI parser. This only
// selects the reader. The parser checks the depth of each active expression.
fn may_exceed_expression_depth(s: &str) -> bool {
    use crate::expr::MAX_EXPR_DEPTH;
    s.len() >= MAX_EXPR_DEPTH
        && s.bytes()
            .filter(|b| matches!(b, b'(' | b'{' | b'+' | b'-' | b'*' | b'/' | b'^'))
            .nth(MAX_EXPR_DEPTH - 1)
            .is_some()
}

// Keep ordinary decks on the compact native elaborator.
fn dialect_expression(s: &str) -> bool {
    may_exceed_expression_depth(s)
        || has_quoted_expression(s)
        || s.contains(['?', '<', '>'])
        || ["&&", "||", "==", "!="].iter().any(|op| s.contains(op))
        || s.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|word| word.eq_ignore_ascii_case("temper"))
        || function_calls(s).any(|name| {
            [
                "if", "max", "min", "pow", "pwr", "sqrt", "int", "floor", "ceil", "exp", "abs",
                "ln", "log", "sin", "cos", "tanh", "gauss", "agauss",
            ]
            .iter()
            .any(|f| name.eq_ignore_ascii_case(f))
        })
}

fn check_temperature(celsius: f64) -> Result<f64> {
    if !celsius.is_finite() || celsius <= -273.15 {
        return Err(format!(
            "temperature must be finite and above absolute zero (-273.15 C), got {celsius} C"
        )
        .into());
    }
    Ok(celsius)
}

fn grid_operand(
    s: &str,
    temperature: bool,
    seed: DrawKey,
    lookup: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<f64> {
    if !temperature {
        return constant(s, Some(seed), lookup);
    }
    // Recognize NaN and signed infinities before the expression parser
    // interprets them as parameter names.
    let celsius = match s.parse::<f64>() {
        Ok(x) => x,
        Err(_) => constant(s, Some(seed), lookup)?,
    };
    check_temperature(celsius)
}

fn temperature_options(cmd: &str, args: &str) -> Result<Defs> {
    if cmd.eq_ignore_ascii_case(".temp") {
        Ok(Defs::from([("temp".into(), args.into())]))
    } else if cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options") {
        Ok(take_options(args, &["temp", "tnom"])?.0)
    } else {
        Ok(Defs::new())
    }
}

// A list such as "-40 -20" is a temperature axis even though it also parses
// as subtraction. Ungrouped arithmetic uses a separate operator field.
fn scalar_temperature(args: &str, rng: DrawKey) -> Result<bool> {
    let fields = comma_fields(args)?;
    if fields.is_empty() {
        return Err(".temp: empty list, expected at least one temperature".into());
    }
    if let [field] = fields.as_slice() {
        if let Ok(temp) = field.parse::<f64>() {
            check_temperature(temp).map_err(|e| format!(".temp: {e}"))?;
        }
        return Ok(true);
    }
    if fields
        .iter()
        .any(|s| matches!(*s, "+" | "-" | "*" | "/" | "^" | "**"))
    {
        return Ok(true);
    }
    // A valid scalar parse can consume a signed corner as a binary operator.
    // Preserve ungrouped expressions such as "hot ? 80 : 25" and "sqrt (9)".
    if !dialect_expression(args) || Expr::parse_with_seed(args, Some(rng)).is_err() {
        return Ok(false);
    }
    if fields[1..].iter().all(|s| s.starts_with(['+', '-']))
        && fields
            .iter()
            .all(|s| Expr::parse_with_seed(s, Some(rng)).is_ok())
    {
        return Ok(false);
    }
    Ok(true)
}

fn temperature_list<'a>(
    lines: &[&'a SpiceLine],
    seed: DrawKey,
) -> Result<Option<(&'a str, Option<&'a SourceLine>)>> {
    for line in lines {
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".temp")
            && !scalar_temperature(args, seed).map_err(|e| located(line, e))?
        {
            return Ok(Some((args, line.source.as_ref())));
        }
    }
    Ok(None)
}

pub(super) fn operating_temperature(cmd: &str, args: &str) -> Result<Option<String>> {
    if cmd.eq_ignore_ascii_case(".temp") && !scalar_temperature(args, DrawKey::default())? {
        return Ok(None);
    }
    Ok(temperature_options(cmd, args)?.remove("temp"))
}

fn hoist_temperature(
    defaults: &mut Cow<'_, Defs>,
    cmd: &str,
    args: &str,
    top_level: bool,
    explicit: &mut bool,
) -> Result<(bool, Option<String>)> {
    let mut options = temperature_options(cmd, args)?;
    let card = cmd.eq_ignore_ascii_case(".temp");
    let temp = options.remove("temp").filter(|_| card || !*explicit);
    *explicit |= card;
    let has_temp = temp.is_some();
    if let Some(temp) = temp {
        let defs = defaults.to_mut();
        defs.insert("temper".into(), temp);
        if top_level && cmd.eq_ignore_ascii_case(".temp") {
            defs.entry("temp".into()).or_insert_with(|| "temper".into());
        }
    }
    Ok((has_temp, options.remove("tnom")))
}

// Keep expressions intact when separating control output settings from solver options.
pub(super) fn option_value_len(rest: &[&str]) -> usize {
    let mut n = 1;
    while n < rest.len()
        && (rest[n - 1].ends_with(['+', '-', '*', '/', '^', '?', ':', '<', '>', '=', '&', '|'])
            || matches!(
                rest[n],
                "+" | "-"
                    | "*"
                    | "/"
                    | "**"
                    | "^"
                    | "?"
                    | ":"
                    | "<"
                    | ">"
                    | "<="
                    | ">="
                    | "=="
                    | "!="
                    | "&&"
                    | "||"
            )
            || (rest[n].starts_with('(') && rest[n - 1].ends_with(char::is_alphabetic)))
    {
        n += 1;
    }
    n
}

// Extract selected options while retaining the other fields in their original order.
pub(super) fn take_options(args: &str, names: &[&str]) -> Result<(Defs, String)> {
    let fields = comma_fields(args)?;
    let mut values = Defs::new();
    let mut other = Vec::new();
    let mut rest = fields.as_slice();
    while let Some((&key, tail)) = rest.split_first() {
        if !names.iter().any(|name| key.eq_ignore_ascii_case(name)) || tail.first() != Some(&"=") {
            other.push(key);
            rest = tail;
            continue;
        }
        rest = &tail[1..];
        if rest.is_empty() {
            return Err(format!("missing {key} option value").into());
        }
        let n = option_value_len(rest);
        values.insert(key.to_ascii_lowercase(), rest[..n].join(" "));
        rest = &rest[n..];
    }
    Ok((values, other.join(" ")))
}

// Keep grouped expressions and quoted values intact across whitespace.
pub(super) fn tokens(s: &str) -> Result<Vec<&str>> {
    grouped_fields(s, false)
}
pub(super) fn grouped_fields(s: &str, spectre: bool) -> Result<Vec<&str>> {
    scan_fields(
        s,
        if spectre {
            Fields::Spectre
        } else {
            Fields::Spice
        },
    )
}
pub(super) fn laplace_fields(s: &str) -> Result<Vec<&str>> {
    scan_fields(s, Fields::Laplace)
}
pub(super) fn comma_list(s: &str) -> Result<Vec<&str>> {
    scan_fields(s, Fields::CommaOnly)
}
pub(super) fn comma_fields(s: &str) -> Result<Vec<&str>> {
    scan_fields(s, Fields::Comma)
}
// TABLE lists use parentheses to group pairs, including adjacent pairs.
// Keep braces and quoted scalar expressions intact inside those lists.
pub(super) fn table_fields(s: &str) -> Result<Vec<&str>> {
    scan_fields(s, Fields::Table)
}
#[derive(PartialEq)]
enum Fields {
    Spice,
    Spectre,
    Assignments,
    Comma,
    CommaOnly,
    SourcePins,
    Laplace,
    Table,
}
fn scan_fields(s: &str, mode: Fields) -> Result<Vec<&str>> {
    let spectre = matches!(mode, Fields::Spectre | Fields::Assignments);
    let commas = mode != Fields::Spice;
    let mut out = vec![];
    let mut start = None;
    let mut closes = vec![];
    for (i, c) in s.char_indices() {
        if closes.last() == Some(&c) {
            closes.pop();
            continue;
        }
        if matches!(closes.last(), Some('\'' | '"')) {
            continue;
        }
        if closes.is_empty()
            && ((mode == Fields::Table && matches!(c, '(' | ')'))
                || (mode == Fields::Laplace && c == '/'))
        {
            if let Some(a) = start.take() {
                out.push(&s[a..i]);
            }
            out.push(&s[i..i + 1]);
            continue;
        }
        match c {
            c if mode == Fields::CommaOnly && (c.is_whitespace() || c == '=') => {
                start.get_or_insert(i);
            }
            '=' if s[..i].ends_with(['!', '<', '>', '=']) || s[i + 1..].starts_with('=') => {
                start.get_or_insert(i);
            }
            '[' if spectre => {
                start.get_or_insert(i);
                closes.push(']');
            }
            ']' if spectre => return Err("unmatched vector delimiter".into()),
            '(' | '{' | '\'' | '"' => {
                if spectre && c == '(' && closes.is_empty() {
                    if let Some(a) = start {
                        let name: &str = &s[a..i];
                        if name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
                            out.push(name);
                            start = Some(i);
                        }
                    }
                }
                start.get_or_insert(i);
                closes.push(match c {
                    '(' => ')',
                    '{' => '}',
                    c => c,
                });
            }
            ')' | '}' => return Err("unmatched expression delimiter".into()),
            _ if closes.is_empty() && (c.is_whitespace() || c == '=' || (commas && c == ',')) => {
                if let Some(a) = start.take() {
                    out.push(&s[a..i]);
                    if mode == Fields::SourcePins && (out.len() == 2 || out[0].starts_with('(')) {
                        return Ok(out);
                    }
                }
                // Keep separators for callers that validate complete assignments.
                if c == '=' || (mode == Fields::Assignments && c == ',') {
                    out.push(&s[i..i + 1]);
                }
            }
            _ => {
                start.get_or_insert(i);
            }
        }
    }
    if !closes.is_empty() {
        return Err("unclosed expression".into());
    }
    if let Some(i) = start {
        out.push(&s[i..]);
    }
    Ok(out)
}
type Defs = BTreeMap<String, String>;

// Remove only the outer terminal list delimiters. In (a(4), a(5))
// the remaining parentheses are part of the two bit names.
pub(super) fn terminal_fields(s: &str) -> impl Iterator<Item = &str> + Clone {
    s.strip_prefix('(')
        .and_then(|body| body.strip_suffix(')'))
        .unwrap_or(s)
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|s| !s.is_empty())
}

pub(super) fn checked_header(s: &str) -> Result<(Vec<String>, Defs)> {
    parse_header(s, str::to_ascii_lowercase, true)
}

pub(super) fn header(s: &str) -> Result<(Vec<String>, Defs)> {
    parse_header(s, str::to_ascii_lowercase, false)
}

// Formal pins outlive the input card. Instance pins can usually borrow it.
fn parse_header<'a, T>(
    s: &'a str,
    pin: impl FnMut(&'a str) -> T,
    reject_duplicates: bool,
) -> Result<(Vec<T>, Defs)> {
    header_with(s, pin, |fields| assignments(fields, reject_duplicates))
}

fn header_with<'a, T, A>(
    s: &'a str,
    pin: impl FnMut(&'a str) -> T,
    parameters: impl FnOnce(&[&str]) -> Result<A>,
) -> Result<(Vec<T>, A)> {
    // As in the native reader, commas separate assignments even when a
    // continuation puts the comma immediately before the parameter name.
    let t = comma_fields(s)?;
    let (pins, params) = split_assignments(&t);
    let pos = pins
        .iter()
        .filter(|s| !s.eq_ignore_ascii_case("params:"))
        .flat_map(|s| terminal_fields(s))
        .map(pin)
        .collect();
    Ok((pos, parameters(params)?))
}

// Only the master name can be immediately followed by a terminal list.
// Parentheses within a pin name (such as bus(4)) remain significant.
pub(super) fn subckt_name(args: &str) -> &str {
    args.split(|c: char| c.is_whitespace() || matches!(c, '(' | ','))
        .next()
        .unwrap_or_default()
}

fn subckt_header(args: &str) -> Result<(&str, Vec<String>, Defs)> {
    let name = subckt_name(args);
    if name.is_empty() {
        return Err("missing subcircuit name".into());
    }
    let (ports, defaults) = header(&args[name.len()..])?;
    Ok((name, ports, defaults))
}

fn validate_ports(name: &str, ports: &[String]) -> Result<()> {
    let mut seen = BTreeSet::new();
    for port in ports {
        if !seen.insert(port) {
            return Err(format!("duplicate formal pin {port} in .subckt {name}").into());
        }
    }
    Ok(())
}

pub(super) fn validate_subckt(args: &str) -> Result<()> {
    let (name, ports, _) = subckt_header(args)?;
    validate_ports(name, &ports)
}

type OrderedParams = Vec<(String, String)>;

fn take_passive_parameter(fields: &mut Vec<&str>, names: &[&str]) -> Result<Option<String>> {
    let Some(range) = parameters::unique_assignment(fields, names, || {
        format!("duplicate parameter {}", names[0])
    })?
    else {
        return Ok(None);
    };
    let (i, end) = (range.start, range.end);
    if end <= i + 2 {
        return Err(format!("missing parameter value for {}", names[0]).into());
    }
    let expr = fields[i + 2..end].join(" ");
    fields.drain(i..end);
    Ok(Some(expr))
}

fn ordered_assignments(rest: &[&str]) -> Result<OrderedParams> {
    let mut defs = Vec::new();
    visit_assignments(rest, |name, expr| {
        defs.push((name.to_ascii_lowercase(), expr.join(" ")));
        Ok(())
    })?;
    Ok(defs)
}

fn assignments(rest: &[&str], reject_duplicates: bool) -> Result<Defs> {
    indexed_assignments(rest, reject_duplicates, |_, rhs| rhs)
}

fn indexed_assignments<T>(
    rest: &[&str],
    reject_duplicates: bool,
    entry: impl Fn(usize, String) -> T,
) -> Result<BTreeMap<String, T>> {
    let mut defs = BTreeMap::new();
    let mut index = 0;
    visit_assignments(rest, |name, expr| {
        let previous = defs.insert(name.to_ascii_lowercase(), entry(index, expr.join(" ")));
        index += 1;
        if reject_duplicates && previous.is_some() {
            return Err(format!("duplicate parameter {}", name.to_ascii_lowercase()).into());
        }
        Ok(())
    })?;
    Ok(defs)
}

pub(super) fn param_defs(args: &str) -> Result<Defs> {
    let (pos, defs) = header(args)?;
    if !pos.is_empty() {
        return Err("invalid .param".into());
    }
    Ok(defs)
}

// Keep the winning declaration with each expression through hoisting,
// conditional selection and include replay. Overrides belong to the call.
#[derive(Clone, Default)]
struct Parameters {
    defs: Defs,
    origins: BTreeMap<String, Option<SourceLine>>,
}

impl Parameters {
    fn at(defs: Defs, line: &SpiceLine) -> Self {
        let origins = defs
            .keys()
            .map(|k| (k.clone(), line.source.clone()))
            .collect();
        Self { defs, origins }
    }

    fn parse(args: &str, line: &SpiceLine) -> Result<Self> {
        Ok(Self::at(
            param_defs(args).map_err(|e| located(line, e))?,
            line,
        ))
    }

    fn extend(&mut self, other: Self) {
        if self.defs.is_empty() && self.origins.is_empty() {
            *self = other;
            return;
        }
        self.origins.extend(other.origins);
        self.defs.extend(other.defs);
    }

    fn retain(&mut self, keep: impl Fn(&str) -> bool) {
        self.defs.retain(|k, _| keep(k));
        self.origins.retain(|k, _| keep(k));
    }
}

// Keep plot-major ordering even when a guard
// enables an additional transient at only some sweep coordinates.
#[derive(Default)]
struct ControlPlots {
    points: Vec<(usize, usize)>,
    output: bool,
}

impl ControlPlots {
    fn build(
        cards: &Cards,
        root: &Block<'_>,
        grid: &StepGrid,
        temperature: &TemperaturePlan,
        sources: &Sources,
        seed: DrawKey,
        prior: usize,
    ) -> Result<Self> {
        let mut plots = Self::default();
        if cards.analysis.as_deref() != Some("tran") {
            return Ok(plots);
        }
        // Replay control commands after selecting guards and includes.
        let lines = || root.lines.iter().chain(&root.changes);
        if !lines().any(|line| crate::cards::is_include(split(&line.text).0))
            && (cards.control_sites.is_empty()
                || !lines().any(|line| split(&line.text).0 == ".control"))
        {
            return Ok(plots);
        }
        let rows = cards.rows.as_ref();
        let count = grid.shape.point_count();
        let total = count
            .checked_mul(rows.map_or(1, |r| r.rows.len()))
            .ok_or("row sweep size overflow")?;
        crate::limits::sweep("control sweep", prior, total)?;
        let cache = IncludeCache::for_cards(cards);
        for point in 0..total {
            let row = point / count;
            let bindings = rows
                .into_iter()
                .flat_map(|r| r.bindings(row))
                .map(|(k, v)| (k.clone(), v))
                .collect();
            let coords = grid.coordinates(point % count, seed, root, sources, bindings)?;
            let mut data = Expansion {
                seed,
                sources: sources.at_point(&coords)?,
                include_cache: cache.clone(),
                ..Default::default()
            };
            data.set_point_temperature(root, &coords, temperature, row, &mut BTreeSet::new())?;
            data.control = Some(ControlSelection::plan(&cards.control_sites));
            data.render(root, &[], Scope::point(coords), &mut Vec::new())?;
            let active = data.control.unwrap();
            crate::limits::sweep(
                "control sweep",
                prior,
                plots
                    .points
                    .len()
                    .max(point)
                    .saturating_add(active.count.max(1)),
            )?;
            plots.push(point, active);
        }
        plots.points.sort_unstable();
        if !plots.points.is_empty()
            && (grid.shape.axes().iter().any(|(k, _)| k == "alter")
                || rows.is_some_and(|r| r.labels().any(|k| k == "alter")))
        {
            return Err("the alter sweep axis is already in use".into());
        }
        Ok(plots)
    }

    fn push(&mut self, point: usize, active: ControlSelection<'_>) {
        self.output |= active.output;
        if self.points.is_empty() {
            if !active.multiple {
                return;
            }
            self.points.extend((0..point).map(|i| (0, i)));
        }
        self.points
            .extend((0..active.count.max(1)).map(|plot| (plot, point)));
    }
}

struct ControlSelection<'a> {
    sites: &'a BTreeSet<IncludeSite>,
    plot: Option<usize>,
    multiple: bool,
    count: usize,
    output: bool,
}

impl<'a> ControlSelection<'a> {
    fn plan(sites: &'a BTreeSet<IncludeSite>) -> Self {
        Self {
            sites,
            plot: None,
            multiple: false,
            count: 0,
            output: false,
        }
    }

    // A single run needs the same selection but has no synthetic alter axis.
    fn run(cards: &'a Cards, plot: Option<usize>) -> Option<Self> {
        (cards.analysis.as_deref() == Some("tran")).then(|| Self {
            plot: Some(plot.unwrap_or(0)),
            ..Self::plan(&cards.control_sites)
        })
    }

    fn select(&mut self, block: &mut Block<'_>, selected: &IncludeSites) -> Result<()> {
        let mut sites = Cow::Borrowed(self.sites);
        for (_, file) in selected {
            if !file.control_sites.is_empty() {
                sites.to_mut().extend(file.control_sites.iter().cloned());
            }
        }
        // A section with its own control plots replaces the base schedule.
        // Otherwise it inherits the base plots with this section's deck edits.
        let runs = |lines: &[&SpiceLine], offset| {
            crate::cards::take_control_runs(lines.iter().enumerate().filter_map(|(i, l)| {
                if !matches!(
                    split(&l.text).0,
                    ".control" | ".tran" | ".meas" | ".measure" | ".four"
                ) {
                    return None;
                }
                let source = l.source.as_ref()?;
                sites
                    .contains(&(source.file.clone(), source.line))
                    .then_some((offset + i, l.text.as_str()))
            }))
        };
        let base = runs(&block.lines, 0);
        let changes = runs(&block.changes, block.lines.len());
        self.multiple = base.len() + changes.len() > 1;
        let (active, replaced) = if changes.is_empty() {
            (base, changes)
        } else {
            (changes, base)
        };
        self.count = active.len();
        self.output = active.iter().any(crate::cards::ControlRun::has_output);
        let Some(plot) = self.plot else { return Ok(()) };
        if plot >= self.count.max(1) {
            return Err("conditional .control transient schedule changed".into());
        }
        if !active.is_empty() {
            let mut keep = crate::cards::control_mask(
                block
                    .lines
                    .iter()
                    .chain(&block.changes)
                    .map(|l| l.text.as_str()),
                &active,
                plot,
            );
            for index in replaced.into_iter().flat_map(|run| run.indices) {
                keep[index] = false;
            }
            let mut keep = keep.into_iter();
            let mut retain = |_: &&SpiceLine| keep.next().unwrap();
            block.lines.retain(&mut retain);
            block.changes.retain(retain);
        }
        Ok(())
    }
}

// Replay state belongs to one selection, never to a cached include.
#[derive(Default)]
struct Selection<'a> {
    statistics: Option<&'a Trial<'a>>,
    discovering_alter: bool,
    explicit_temperature: bool,
    functions: Functions,
    alter_functions: BTreeSet<String>,
    control: crate::cards::ControlState,
    grid: Option<GridGuards>,
}

impl Selection<'_> {
    fn predicate(
        &mut self,
        args: &str,
        params: &Parameters,
        scope: &mut Scope,
        seed: DrawKey,
    ) -> Result<f64> {
        let scope_key = seed.named(&scope.path);
        if let Some(grid) = &self.grid {
            self.functions.check_grid_calls(args, &grid.functions)?;
        }
        let args = self.functions.expression(args)?;
        let mut bindings = Cow::Borrowed(params);
        let expr = scope.expressions.parse(&args, scope_key.named(&args))?;
        if let Some(trial) = self.statistics {
            if !self.functions.is_empty() {
                self.functions.parameters(bindings.to_mut())?;
            }
            // An ordinary guard may itself select a correlation coefficient
            // or a nominal definition. Bind the trial only on the first varied
            // dependency, and discard aliases computed from this prefix.
            let mut env = scope.env.child();
            let mut samples = None;
            return trial.guard(|| {
                eval_constant(expr, &args, &mut |k| {
                    resolve_with(k, &bindings.defs, &mut env, scope_key, &mut |name| {
                        statistics::TrialBindings::varied(
                            &mut samples,
                            name,
                            scope,
                            &bindings.defs,
                            seed,
                            trial,
                        )
                    })
                })
            });
        }
        eval_constant(expr, &args, &mut |k| {
            if let Some(grid) = &mut self.grid {
                if scope.overrides.contains_key(k) {
                    grid.guard_reads.insert(k.to_owned());
                }
            }
            if !self.functions.is_empty()
                && matches!(bindings, Cow::Borrowed(_))
                && !scope.env.contains_key(k)
                && params.defs.contains_key(k)
            {
                self.functions.parameters(bindings.to_mut())?;
            }
            if let Some(grid) = &self.grid {
                return resolve_with(k, &bindings.defs, &mut scope.env, scope_key, &mut |name| {
                    if !scope.overrides.contains_key(name) {
                        if grid.unbound.contains(name) {
                            return Err(format!("unbound .step axis {name}").into());
                        }
                        grid.check_param(name, false)?;
                        if let Some(rhs) = params.defs.get(name) {
                            self.functions.check_grid_calls(rhs, &grid.functions)?;
                        }
                    }
                    Ok(None)
                });
            }
            resolve_local(
                k,
                &bindings.defs,
                &bindings.origins,
                &mut scope.env,
                scope_key,
                &scope.expressions,
            )
        })
    }
}

// Selected X edits, with the original call's arguments when it exists.
// A SPICE instance may already supply a binding without a formal default.
type AlterCalls<'a> = BTreeMap<String, Option<&'a str>>;

// Leave room on a scoped sweep worker for expression parsing and deferred
// selection. A top-level X call can itself contain 128 nested instances.
const MAX_DEFINITION_DEPTH: usize = 128;
const MAX_INSTANCE_DEPTH: usize = 129;

pub(crate) fn check_definition_depth(depth: usize) -> Result<()> {
    if depth >= MAX_DEFINITION_DEPTH {
        return Err(
            format!("subcircuit definition depth exceeds limit of {MAX_DEFINITION_DEPTH}").into(),
        );
    }
    Ok(())
}

fn instance_depth_error() -> String {
    format!("subcircuit instance depth exceeds limit of {MAX_INSTANCE_DEPTH}")
}

// Resolve unqualified CoSim overrides with the same parameter and source
// rules used by elaboration, before creating any island sweep axes.
pub(crate) fn island_parameters(cards: &Cards, seed: u64) -> Result<BTreeSet<String>> {
    let mut block = Block::indexed(&mut cards.lines.iter(), None, &cards.preloaded.bins)?;
    block.sourcepath = Some(&cards.preloaded.sourcepath);
    let (known, _) = block.set_targets(cards, DrawKey::new(seed, 0), 0)?;
    Ok(known.into_iter().map(str::to_owned).collect())
}

#[derive(Clone, Default)]
struct Block<'a> {
    stream: Option<&'a Cards>,
    sourcepath: Option<&'a crate::cards::SourcePath>,
    dc_source: Option<SpiceLine>,
    dc_resistor: Option<String>,
    dc_inner: Option<String>,
    dc_replaced: bool,
    swaps: Option<views::Swaps>,
    deferred_views: Option<&'a views::Config>,
    functions: Option<Arc<Functions>>,
    name: String,
    opening: Option<&'a SourceLine>,
    ports: Vec<String>,
    self_defaults: Vec<String>,
    params: Parameters,
    literals: Option<Arc<Env>>,
    alter_params: BTreeSet<String>,
    cli_params: BTreeSet<String>,
    fold_checks: std::sync::OnceLock<FoldChecks>,
    bin_cards: bins::CardCache,
    bin_plan: Option<Arc<bins::Plan<'a>>>,
    used_random_draw: bool,
    lines: Vec<&'a SpiceLine>,
    changes: Vec<&'a SpiceLine>,
    swept_analyses: Option<&'a BTreeSet<String>>,
    deferred_temperature: bool,
    guarded_temperature_list: bool,
    step_parameters: BTreeSet<String>,
    parameter_steps: Vec<&'a SpiceLine>,
    grid_lines: Vec<&'a SpiceLine>,
    grid_changes: Vec<&'a SpiceLine>,
    // Definitions are emitted in call order, never in hash iteration order.
    children: HashMap<String, Arc<Block<'a>>>,
}
enum ParamBinding<'a> {
    Root,
    Local(&'a str),
    Unknown,
}

impl<'a> Block<'a> {
    fn local_binding(&self, name: &str) -> Option<&str> {
        self.children
            .values()
            .filter_map(|child| {
                if child.params.defs.contains_key(name) {
                    Some(child.name.as_str())
                } else {
                    child.local_binding(name)
                }
            })
            .min()
    }

    fn binding(&self, name: &str) -> ParamBinding<'_> {
        // SPICE also permits free parameters in expressions without a default.
        if matches!(name, "temp" | "temper")
            || self.params.defs.contains_key(name)
            || self.literals.as_ref().is_some_and(|l| l.contains_key(name))
            || self.references(name)
            || self.parameter_steps.iter().any(|l| {
                step_header(split(&l.text).1)
                    .is_some_and(|h| crate::expr::references_name(h.operands, name))
            })
        {
            ParamBinding::Root
        } else if let Some(scope) = self.local_binding(name) {
            ParamBinding::Local(scope)
        } else {
            ParamBinding::Unknown
        }
    }

    fn check_port_count(&self, instance: &str, sub: &str, actual: usize) -> Result<()> {
        let expected = self.ports.len();
        if actual != expected {
            return Err(format!(
                "{instance}: port count mismatch for {sub}: expected {expected}, got {actual}"
            )
            .into());
        }
        Ok(())
    }

    fn matches_set(line: &SpiceLine, name: &str, source: bool) -> bool {
        let (cmd, args) = split(&line.text);
        cmd.eq_ignore_ascii_case(".step")
            && step_header(args).is_some_and(|step| {
                step.name.eq_ignore_ascii_case(name) && (step.explicit_param || !source)
            })
    }

    fn set_targets(
        &self,
        cards: &'a Cards,
        seed: DrawKey,
        prior: usize,
    ) -> Result<(BTreeSet<&'a str>, BTreeSet<&'a str>)> {
        // CLI values can select a guard, but their generated cards must never
        // count as evidence that the deck declares the parameter.
        let sets = &cards.sets;
        let axes = Self::merge(self.grid_lines.clone(), self.grid_changes.clone());
        let plan = GridPlan::from_lines(&self.params.defs, axes, seed)?;
        let initial: Env = sets.iter().map(|s| (s.name.clone(), s.initial)).collect();
        let mut known = BTreeSet::new();
        let mut sources = BTreeSet::new();
        let mut inspect = |coordinates| -> Result<bool> {
            let selected = plan.select_declarations(self, seed, coordinates)?;
            let [base, changes] = &selected.sections;
            let mut active = Block::read(&mut base.iter(), None)?;
            active.overlay(Block::read(&mut changes.iter(), None)?);
            for set in sets {
                let name = set.name.as_str();
                let source = name.starts_with(['v', 'i'])
                    && sources::step_target(&active, name) == sources::StepTarget::Source;
                if source {
                    sources.insert(name);
                }
                if selected.defs.contains_key(name)
                    || selected.guards.guard_reads.contains(name)
                    || selected
                        .defs
                        .values()
                        .any(|rhs| crate::expr::references_name(rhs, name))
                    || active
                        .grid_lines
                        .iter()
                        .chain(&active.grid_changes)
                        .any(|line| Self::matches_set(line, name, source))
                    || active.references(name)
                    || self.children.values().any(|child| child.references(name))
                {
                    known.insert(name);
                }
            }
            // A known parameter can still share its name with a later source.
            Ok(known.len() == sets.len()
                && sets.iter().all(|set| {
                    !set.name.starts_with(['v', 'i']) || sources.contains(set.name.as_str())
                }))
        };
        if self.has_deferred_parameters()
            || self
                .lines
                .iter()
                .chain(&self.changes)
                .any(|l| split(&l.text).0.eq_ignore_ascii_case(".if"))
        {
            // Schedule parameter overrides on a copy. The normal grid builder
            // bounds the Cartesian product and evaluates dependent LIST axes.
            let mut preview = self.clone();
            preview.install_sets(sets, &BTreeSet::new())?;
            let (grid, _, steps, _) = Template::specialized_grid(&mut preview, seed, cards, prior)?;
            let count = grid.shape.point_count();
            let rows = cards.rows.as_ref();
            let total = count.saturating_mul(rows.map_or(1, |r| r.rows.len()));
            crate::limits::sweep("sweep", prior, total)?;
            for point in 0..total {
                let bindings = rows
                    .into_iter()
                    .flat_map(|r| r.bindings(point / count))
                    .map(|(k, v)| (k.clone(), v))
                    .collect();
                let mut coordinates =
                    grid.coordinates(point % count, seed, &preview, &steps, bindings)?;
                coordinates.retain(|name, _| {
                    !steps.is_stepped(name) || preview.step_parameters.contains(name)
                });
                for (name, value) in &initial {
                    coordinates.entry(name.clone()).or_insert(*value);
                }
                if inspect(coordinates)? {
                    break;
                }
            }
        } else {
            inspect(initial)?;
        }
        Ok((known, sources))
    }

    fn apply_sets(&mut self, cards: &'a Cards, seed: DrawKey, prior: usize) -> Result<()> {
        let sets = &cards.sets;
        let (known, sources) = self.set_targets(cards, seed, prior)?;
        for set in sets {
            let name = &set.name;
            if !known.contains(name.as_str()) {
                return Err(format!("unknown --set parameter {name:?}").into());
            }
        }
        self.install_sets(sets, &sources)
    }

    fn install_sets(
        &mut self,
        sets: &'a [crate::cards::ParameterOverride],
        sources: &BTreeSet<&str>,
    ) -> Result<()> {
        for set in sets {
            let name = &set.name;
            let source = sources.contains(name.as_str());
            // The grid can be rebuilt from the original sections after
            // temperature selection. Replace the axis in both views.
            let keep = |line: &&SpiceLine| !Self::matches_set(line, name, source);
            self.lines.retain(keep);
            self.changes.retain(keep);
            self.grid_lines.retain(keep);
            self.grid_changes.retain(keep);
            let line = &set.card;
            let (cmd, args) = split(&line.text);
            if cmd == ".step" {
                self.grid_lines.push(line);
                self.lines.push(line);
            } else {
                self.params.extend(Parameters::parse(args, line)?);
                // Protect the CLI value during both base and .alter replay,
                // including guards after a deferred declaration of this name.
                self.alter_params.insert(name.clone());
                self.cli_params.insert(name.clone());
            }
        }
        Ok(())
    }

    fn references(&self, name: &str) -> bool {
        use crate::cards::{positional, positional_pair};
        use crate::expr::references_name;
        if self.params.defs.contains_key(name) {
            return false;
        }
        self.params
            .defs
            .values()
            .any(|rhs| references_name(rhs, name))
            || self.children.values().any(|child| child.references(name))
            || self.lines.iter().chain(&self.changes).any(|line| {
                let (cmd, args) = split(&line.text);
                let values = match lowercase(cmd).as_ref() {
                    ".ac" | "ac" => positional(args).1,
                    ".dc" | "dc" => {
                        let rest = positional(args).1;
                        let (kind, tail) = positional(rest);
                        if kind.eq_ignore_ascii_case("list") {
                            tail
                        } else {
                            rest
                        }
                    }
                    ".step" => {
                        let Some(header) = step_header(args) else {
                            return false;
                        };
                        header.operands
                    }
                    ".temp" | ".tran" | "tran" | ".if" | ".elseif" => args,
                    c if c.starts_with(['v', 'i']) => {
                        let Ok((_, rhs)) = sources::prefix(args) else {
                            return false;
                        };
                        return comma_fields(rhs).is_ok_and(|fields| {
                            fields.iter().enumerate().any(|(i, field)| {
                                !field.eq_ignore_ascii_case("dc")
                                    && !field.eq_ignore_ascii_case("ac")
                                    && !field.eq_ignore_ascii_case("tran")
                                    && !sources::is_waveform(field)
                                    && fields.get(i + 1) != Some(&"=")
                                    && references_name(field, name)
                            })
                        });
                    }
                    c if c.starts_with(['r', 'c', 'l']) => positional_pair(args).2,
                    _ => &args[args.find(['=', '{', '\'']).unwrap_or(args.len())..],
                };
                references_name(values, name)
            })
    }

    fn has_deferred_parameters(&self) -> bool {
        self.lines.iter().chain(&self.changes).any(|l| {
            let cmd = split(&l.text).0;
            cmd.eq_ignore_ascii_case(".param")
                || cmd.eq_ignore_ascii_case(".func")
                || cmd.eq_ignore_ascii_case(".control")
                || crate::cards::is_include(cmd)
        })
    }
    fn needs_temperature_pass(&self) -> bool {
        let deferred = !self.name.is_empty() || self.deferred_temperature;
        self.lines.iter().chain(&self.changes).any(|line| {
            let (cmd, args) = split(&line.text);
            if crate::cards::is_include(cmd) {
                return true;
            }
            let temperature = match lowercase(cmd).as_ref() {
                ".temp" => true,
                ".option" | ".options" => args.to_ascii_lowercase().contains("temp"),
                _ => false,
            };
            // Even an unconditional temperature can depend on a parameter or
            // function selected after an earlier temperature-dependent guard.
            temperature
                && (deferred
                    || (operating_temperature(cmd, args)
                        .is_ok_and(|expr| expr.is_some_and(|s| s.parse::<f64>().is_err()))
                        && self.has_deferred_parameters()))
        }) || self
            .children
            .values()
            .any(|child| child.needs_temperature_pass())
    }
    // A call or include can select a temperature from another lexical block.
    fn may_select_temperature(&self) -> bool {
        self.lines.iter().chain(&self.changes).any(|line| {
            let (cmd, args) = split(&line.text);
            cmd.starts_with(['x', 'X'])
                || crate::cards::is_include(cmd)
                || cmd.eq_ignore_ascii_case(".temp")
                || ([".option", ".options"]
                    .iter()
                    .any(|c| cmd.eq_ignore_ascii_case(c))
                    && args.to_ascii_lowercase().contains("temp"))
        })
    }
    fn overlay(&mut self, overlay: Self) {
        self.alter_params = overlay.params.defs.keys().cloned().collect();
        // An unconditional replacement .temp is hoisted with the defaults.
        // Replaying the base card must not reset it before a deferred guard.
        if overlay
            .grid_lines
            .iter()
            .any(|line| split(&line.text).0.eq_ignore_ascii_case(".temp"))
        {
            self.alter_params.insert("temper".into());
        }
        self.params.extend(overlay.params);
        self.children.extend(overlay.children);
        self.bin_cards.extend(overlay.bin_cards);
        self.used_random_draw |= overlay.used_random_draw;
        self.deferred_temperature |= overlay.deferred_temperature;
        self.guarded_temperature_list |= overlay.guarded_temperature_list;
        self.grid_changes = overlay.grid_lines;
        self.changes = overlay.lines;
    }
    fn remove_axes(&mut self, swept_temp: bool) {
        let retain = |l: &&SpiceLine| {
            let cmd = split(&l.text).0;
            !cmd.eq_ignore_ascii_case(".step") && !(swept_temp && cmd.eq_ignore_ascii_case(".temp"))
        };
        self.lines.retain(retain);
        self.changes.retain(retain);
        self.grid_lines.retain(retain);
        self.grid_changes.retain(retain);
    }
    fn key(line: &SpiceLine) -> Option<String> {
        let (cmd, args) = split(&line.text);
        let cmd = normalize_noise(cmd).to_ascii_lowercase();
        match cmd.as_str() {
            ".step" => Some(format!(
                ".step {}",
                step_header(args)?.name.to_ascii_lowercase()
            )),
            ".model" => Some(format!(".model {}", split(args).0.to_ascii_lowercase())),
            ".meas" | ".measure" => Some(format!(
                ".meas {}",
                args.split_whitespace()
                    .take(2)
                    .collect::<Vec<_>>()
                    .join(" ")
                    .to_ascii_lowercase()
            )),
            ".op" | ".dc" | ".tf" | ".ac" | ".noise" | ".stb" | ".tran" | ".temp" | ".sens"
            | ".four" | ".soa" | ".assert" | ".sp" | ".pz" | ".xf" | ".hb" | ".hbnoise"
            | ".hbxf" | ".pnoise" | ".trannoise" => Some(cmd),
            _ if !cmd.starts_with('.') && cmd != "pre_osdi" => Some(cmd),
            _ => None,
        }
    }
    fn selected_lines(
        &self,
        check_replacements: bool,
        mut enabled: impl FnMut(&mut SpiceConditions, &SpiceLine) -> Result<bool>,
    ) -> Result<(Vec<&'a SpiceLine>, AlterCalls<'a>)> {
        let mut select = |lines: &[&'a SpiceLine]| -> Result<Vec<&'a SpiceLine>> {
            let mut selected = Vec::new();
            let mut conditions = SpiceConditions::default();
            for &line in lines {
                if enabled(&mut conditions, line)? {
                    selected.push(line);
                }
            }
            conditions.finish()?;
            Ok(selected)
        };
        let lines = select(&self.lines)?;
        let changes = select(&self.changes)?;
        let mut calls = AlterCalls::new();
        for &line in &changes {
            let (cmd, args) = split(&line.text);
            let is_call = cmd.starts_with(['x', 'X']);
            // The temperature pass visits X calls, but skips other devices.
            if !check_replacements && !is_call {
                continue;
            }
            if self
                .swept_analyses
                .is_some_and(|a| a.contains(&cmd.to_ascii_lowercase()))
            {
                return Err(crate::rows::alter_replacement(line));
            }
            // SPICE replaces a whole device card. A bare parameter assignment
            // has no terminals or master to bind it to.
            if !cmd.starts_with('.') && !cmd.eq_ignore_ascii_case("pre_osdi") {
                let (first, rest) = split(args);
                if cmd.contains('=') || first.contains('=') || rest.starts_with('=') {
                    return Err(located(
                        line,
                        format!(
                            "invalid .alter edit '{}': expected a complete instance card",
                            line.text
                        ),
                    )
                    .into());
                }
            }
            if is_call {
                calls.insert(cmd.to_ascii_lowercase(), None);
            }
        }
        if !calls.is_empty() {
            for &line in &lines {
                let (cmd, args) = split(&line.text);
                if cmd.starts_with(['x', 'X']) {
                    if let Some(original) = calls.get_mut(lowercase(cmd).as_ref()) {
                        *original = Some(args);
                    }
                }
            }
        }
        Ok((Self::merge(lines, changes), calls))
    }
    fn merge(lines: Vec<&'a SpiceLine>, changes: Vec<&'a SpiceLine>) -> Vec<&'a SpiceLine> {
        if changes.is_empty() {
            return lines;
        }
        // Replace a group at its first position. In particular a case can
        // supply several .four cards in place of the base Fourier requests.
        let mut groups = BTreeMap::<String, Vec<&SpiceLine>>::new();
        for &l in &changes {
            if let Some(k) = Self::key(l) {
                groups.entry(k).or_default().push(l);
            }
        }
        let mut replaced = BTreeSet::new();
        let mut merged = Vec::new();
        for l in lines {
            if let Some(k) = Self::key(l).filter(|k| groups.contains_key(k)) {
                if replaced.insert(k.clone()) {
                    merged.extend_from_slice(&groups[&k]);
                }
            } else {
                merged.push(l);
            }
        }
        merged.extend(
            changes
                .into_iter()
                .filter(|l| Self::key(l).is_none_or(|k| !replaced.contains(&k))),
        );
        merged
    }
    // Consume an opaque definition without interpreting its declarations.
    // Nested cells still need balanced delimiters to find the next sibling.
    fn skip_definition(lines: &mut std::slice::Iter<'a, SpiceLine>, name: &str) -> Result<()> {
        let mut depth = 0;
        for line in lines {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".subckt") {
                depth += 1;
            } else if cmd.eq_ignore_ascii_case(".ends") {
                if depth == 0 {
                    if !args.is_empty() && !args.eq_ignore_ascii_case(name) {
                        return Err(located(line, "unexpected .ends").into());
                    }
                    return Ok(());
                }
                depth -= 1;
            }
        }
        Err("missing .ends".into())
    }
    fn read(lines: &mut std::slice::Iter<'a, SpiceLine>, name: Option<&str>) -> Result<Self> {
        Self::indexed(lines, name, &bins::Index::default())
    }

    fn indexed(
        lines: &mut std::slice::Iter<'a, SpiceLine>,
        name: Option<&str>,
        index: &bins::Index,
    ) -> Result<Self> {
        Self::read_block(lines, name, index, 0, None)
    }

    fn read_block(
        lines: &mut std::slice::Iter<'a, SpiceLine>,
        name: Option<&str>,
        index: &bins::Index,
        definition_depth: usize,
        literals: Option<Arc<Env>>,
    ) -> Result<Self> {
        let mut b = Self {
            literals,
            name: name.unwrap_or_default().into(),
            ..Default::default()
        };
        // Keep definitions interleaved with deferred includes until those
        // includes have been selected. The first definition in the expanded
        // stream wins, regardless of which file supplied it.
        let mut depth = 0;
        let mut has_include = false;
        for line in lines.clone() {
            let cmd = split(&line.text).0;
            if cmd.eq_ignore_ascii_case(".subckt") {
                depth += 1;
            } else if cmd.eq_ignore_ascii_case(".ends") {
                if depth == 0 {
                    break;
                }
                depth -= 1;
            } else if depth == 0 && crate::cards::is_include(cmd) {
                has_include = true;
                break;
            }
        }
        // A deferred top-level include can supply or replace a .temp list.
        // Select it before scheduling and check the same list at each point,
        // even if its guard is unresolved until a step coordinate is bound.
        b.guarded_temperature_list = name.is_none() && has_include;
        let mut deferred_declaration = false;
        let mut conditional_depth = 0usize;
        while let Some(l) = lines.next() {
            let (c, a) = split(&l.text);
            // Record this before removing axes or resolving guard expressions.
            // Even a zero-spread draw belongs to a particular instance.
            b.used_random_draw = b.used_random_draw || statistical_expression(a);
            if c.eq_ignore_ascii_case(".if") {
                conditional_depth += 1;
            }
            if c.eq_ignore_ascii_case(".endif") {
                conditional_depth = conditional_depth.saturating_sub(1);
            }
            if (conditional_depth > 0 || name.is_some()) && c.eq_ignore_ascii_case(".step") {
                return Err(located(l, ".step requires the top level of the deck").into());
            }
            if conditional_depth > 0 && c.eq_ignore_ascii_case(".subckt") {
                return Err(format!("unsupported conditional declaration {}", l.text).into());
            }
            if c.eq_ignore_ascii_case(".subckt") {
                let (name, ports, defaults) = subckt_header(a).map_err(|e| located(l, e))?;
                let key = name.to_ascii_lowercase();
                if has_include {
                    let body = lines.as_slice();
                    Self::skip_definition(lines, name)?;
                    b.lines.push(l);
                    b.lines.extend(&body[..body.len() - lines.len()]);
                    continue;
                }
                if let Some(first) = b.children.get(&key) {
                    Self::skip_definition(lines, name)?;
                    let _ = writeln!(
                        std::io::stderr(),
                        "warning: {}",
                        subcircuits::duplicate(l, &key, first.opening)
                    );
                    continue;
                }
                check_definition_depth(definition_depth).map_err(|e| located(l, e))?;
                let mut child =
                    Self::read_block(lines, Some(name), index, definition_depth + 1, None)?;
                child.opening = l.source.as_ref();
                child.ports = ports;
                child.self_defaults = defaults
                    .iter()
                    .filter(|(k, rhs)| {
                        !child.params.defs.contains_key(*k) && crate::expr::references_name(rhs, k)
                    })
                    .map(|(k, _)| k.clone())
                    .collect();
                let mut params = Parameters::at(defaults, l);
                params.extend(child.params);
                child.params = params;
                b.children.insert(key, Arc::new(child));
            } else if c.eq_ignore_ascii_case(".ends") {
                if name.is_none_or(|n| !a.is_empty() && !a.eq_ignore_ascii_case(n)) {
                    return Err("unexpected .ends".into());
                }
                b.bin_plan = bins::Plan::new(&b);
                return Ok(b);
            } else if conditional_depth == 0 && c.eq_ignore_ascii_case(".param") {
                if b.literals.is_some() {
                    continue;
                }
                b.params.extend(Parameters::parse(a, l)?);
                // Hoist defaults for forward references, but replay declarations
                // after a conditional definition or include in source order.
                if deferred_declaration {
                    b.lines.push(l);
                }
            } else {
                deferred_declaration |=
                    c.eq_ignore_ascii_case(".param") || crate::cards::is_include(c);
                if [".step", ".temp", ".option", ".options"]
                    .iter()
                    .any(|cmd| c.eq_ignore_ascii_case(cmd))
                {
                    if conditional_depth == 0 {
                        b.grid_lines.push(l);
                    } else {
                        b.deferred_temperature = true;
                        b.guarded_temperature_list |= c.eq_ignore_ascii_case(".temp")
                            && matches!(scalar_temperature(a, DrawKey::default()), Ok(false));
                    }
                }
                if c.eq_ignore_ascii_case(".model") && bins::base(split(a).0).is_some() {
                    let (slot, random) = bins::Card::slot(l, index);
                    b.used_random_draw |= random;
                    b.bin_cards.insert(std::ptr::from_ref(l).addr(), slot);
                }
                b.lines.push(l);
            }
        }
        if name.is_some() {
            return Err("missing .ends".into());
        }
        Ok(b)
    }
}

fn parse_expression(s: &str, seed: Option<DrawKey>) -> Result<Expr> {
    Expr::parse_with_seed(&functions::powers(s)?, seed)
}

fn constant(
    s: &str,
    seed: Option<DrawKey>,
    lookup: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<f64> {
    let e = parse_expression(s, seed)?;
    eval_constant(e, s, lookup)
}

fn eval_constant(
    mut e: Expr,
    s: &str,
    lookup: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<f64> {
    e.bind(&mut |e| match e {
        Expr::Name(n) => Ok(Expr::Number(lookup(n)?)),
        _ => Err("expected constant expression".into()),
    })?;
    if e.uses_time() {
        return Err("time in constant expression".into());
    }
    let x = e.eval(&[], 0., usize::MAX).0;
    if !x.is_finite() {
        return Err(format!("non-finite value of {s}").into());
    }
    Ok(x)
}
fn lookup(env: &impl ParameterLookup, k: &str) -> Result<f64> {
    env.parameter(k)
        .or(match k {
            "pi" => Some(std::f64::consts::PI),
            "temper" => Some(27.),
            _ => None,
        })
        .ok_or_else(|| format!("undefined parameter {k}").into())
}

pub(super) fn bound_value(s: &str, env: &impl ParameterLookup) -> Result<f64> {
    constant(s, None, &mut |k| lookup(env, k))
}

pub(super) fn measurement_expr(
    s: &str,
    seed: Option<DrawKey>,
    number: crate::expr::NumberParser,
) -> Result<Expr> {
    Expr::parse_with_numbers(&functions::powers(s)?, seed, number)
}

pub(super) fn measurement_value(
    s: &str,
    env: &impl ParameterLookup,
    seed: Option<DrawKey>,
    number: crate::expr::NumberParser,
) -> Result<f64> {
    let expr = measurement_expr(s, seed, number)?;
    eval_constant(expr, s, &mut |k| lookup(env, k))
}

pub(super) fn sweep_value(s: &str, defs: &Defs) -> Result<f64> {
    let mut env = ScopedEnv::default();
    constant(s, None, &mut |k| {
        resolve(k, defs, &mut env, DrawKey::default())
    })
}

fn value(s: &str, env: &impl ParameterLookup, seed: DrawKey) -> Result<f64> {
    constant(s, Some(seed), &mut |k| lookup(env, k))
}
fn resolve(k: &str, defs: &Defs, env: &mut ScopedEnv, seed: DrawKey) -> Result<f64> {
    resolve_with(k, defs, env, seed, &mut |_| Ok(None))
}

// Remember the temperature bindings actually read by grid expressions. Check
// them at elaboration so selecting a point need not enumerate the Cartesian grid.
#[derive(Default)]
struct TemperaturePlan {
    guarded_list: Option<(String, Option<SourceLine>)>,
    deferred: bool,
    bindings: BTreeMap<(usize, &'static str), GridTemperature>,
    list_parameters: BTreeMap<usize, BTreeMap<String, GridTemperature>>,
    // With unconditional declarations, every row shares one nominal binding.
    unconditional_temper: Option<GridTemperature>,
}

struct GridTemperature {
    source: Option<SourceLine>,
    value: Option<f64>,
}

impl GridTemperature {
    fn check(&self, key: &str, value: Option<f64>) -> Result<()> {
        if value != self.value {
            return Err(located_at(
                self.source.as_ref(),
                format!("sweep axis depends on .step-selected temperature ({key})"),
            )
            .into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Default)]
struct SelectedTemperature {
    operating: Option<f64>,
    temper: Option<f64>,
    temp: Option<f64>,
}

// Match SweepGrid's optional scale and PARAM prefix, including its comma
// separators. Replacement keys and source binding must agree with the grid.
#[derive(Clone, Copy)]
struct StepHeader<'a> {
    name: &'a str,
    operands: &'a str,
    explicit_param: bool,
    kind: StepKind,
}

#[derive(Clone, Copy, PartialEq)]
enum StepKind {
    List,
    Linear,
    Logarithmic(&'static str),
}

pub(super) fn step_name(args: &str) -> Option<&str> {
    step_header(args).map(|step| step.name)
}

pub(super) fn is_temperature_step(args: &str) -> bool {
    step_header(args).is_some_and(|step| {
        step.name.eq_ignore_ascii_case("temp") || step.name.eq_ignore_ascii_case("temper")
    })
}

fn step_header(args: &str) -> Option<StepHeader<'_>> {
    use crate::cards::positional;
    let (mut name, mut rest) = positional(args);
    let scale = if name.eq_ignore_ascii_case("dec") {
        Some(StepKind::Logarithmic("decade"))
    } else if name.eq_ignore_ascii_case("oct") {
        Some(StepKind::Logarithmic("octave"))
    } else if name.eq_ignore_ascii_case("lin") {
        Some(StepKind::Linear)
    } else {
        None
    };
    if scale.is_some() {
        (name, rest) = positional(rest);
    }
    let explicit_param = name.eq_ignore_ascii_case("param");
    if explicit_param {
        (name, rest) = positional(rest);
    }
    let (first, tail) = positional(rest);
    let (kind, operands) = if let Some(kind) = scale {
        (kind, rest)
    } else if first.eq_ignore_ascii_case("list") {
        (StepKind::List, tail)
    } else {
        (StepKind::Linear, rest)
    };
    (!name.is_empty()).then_some(StepHeader {
        name,
        operands,
        explicit_param,
        kind,
    })
}

impl StepHeader<'_> {
    // SweepGrid requests the logarithmic count before START and STOP.
    fn check_operand(
        self,
        operand: usize,
        value: f64,
        first: f64,
        previous: f64,
        prefix: usize,
        prior: usize,
    ) -> Result<()> {
        match (self.kind, operand) {
            (StepKind::Logarithmic(unit), 1) if value <= 0. || value.fract() != 0. => {
                Err(format!("points per {unit} must be a positive integer").into())
            }
            (StepKind::Logarithmic(_), 2) if value <= 0. => Err("START must be positive".into()),
            (StepKind::Logarithmic(_), 3) if value <= 0. => Err("STOP must be positive".into()),
            (StepKind::Logarithmic(_), 3) if value < previous => {
                Err("STOP must be greater than or equal to START".into())
            }
            (StepKind::Linear, 3) if value == 0. => Err("expected a nonzero increment".into()),
            // take_card allocates a range as soon as the last operand returns.
            (StepKind::Linear, 3) => crate::limits::sweep(
                "sweep",
                prior,
                prefix.saturating_mul(crate::limits::linear(first, previous, value)),
            ),
            (StepKind::Logarithmic(unit), 3) => {
                let base = if unit == "decade" {
                    std::f64::consts::LN_10
                } else {
                    std::f64::consts::LN_2
                };
                let size = crate::limits::logarithmic(previous, value, first, base);
                crate::limits::sweep("sweep", prior, prefix.saturating_mul(size))
            }
            _ => Ok(()),
        }
    }

    // SweepGrid uses DC and AC generators for ranges. Describe their errors
    // in terms of the directive and the parameter the user actually supplied.
    fn diagnostic(&self, error: zams_api::AmsError) -> String {
        let zams_api::AmsError::ProtocolViolation(message) = error else {
            return error.to_string();
        };
        let reason = match message.as_str() {
            "invalid DC sweep" => "empty range, use a nonzero increment from START toward STOP",
            syntax if syntax.starts_with("expected .step ") => match self.kind {
                StepKind::List => "empty LIST, expected at least one value",
                StepKind::Linear => "expected START STOP INCREMENT",
                StepKind::Logarithmic(_) => "expected START STOP and a positive integer count",
            },
            other => other,
        };
        format!(".step {}: {reason}", self.name)
    }
}

pub(super) fn is_alter_step(text: &str) -> bool {
    let (cmd, args) = split(text);
    cmd.eq_ignore_ascii_case(".step")
        && step_header(args).is_some_and(|header| header.name.eq_ignore_ascii_case("alter"))
}

// LIST has a fixed length even when its values depend on previous axes.
// Retain the solver's Cartesian shape and evaluate just the selected entries
// in declaration order, without expanding the whole product.
pub(super) struct StepGrid {
    pub(super) shape: SweepGrid,
    // Spectre resolves bare source targets before lowering the devices.
    pub(super) source_steps: BTreeSet<String>,
    lists: BTreeMap<usize, StepList>,
    statistical: bool,
}

#[derive(Default)]
struct ListBindings {
    guards: GridGuards,
    defs: Defs,
    params: ScopedEnv,
    functions: Option<Arc<Functions>>,
}

#[derive(Default)]
struct StepList {
    expressions: Vec<String>,
    inputs: BTreeSet<String>,
    deferred: bool,
    defs: Defs,
    source: Option<SourceLine>,
}

pub(super) fn same_coordinates(a: &[f64], b: &[f64]) -> bool {
    a.iter()
        .map(|x| x.to_bits())
        .eq(b.iter().map(|x| x.to_bits()))
}

impl StepGrid {
    fn coordinates(
        &self,
        index: usize,
        key: DrawKey,
        root: &Block<'_>,
        sources: &Sources,
        coordinates: Env,
    ) -> Result<Env> {
        self.evaluate_lists(index, key.named(""), coordinates, None, |prefix, list| {
            list.deferred
                .then(|| sources.list_bindings(root, prefix, key))
                .transpose()
        })
    }

    pub(super) fn has_lists(&self) -> bool {
        !self.lists.is_empty()
    }

    pub(super) fn spectre_coordinates(&self, index: usize, bindings: Env) -> Result<Env> {
        self.evaluate_lists(index, DrawKey::default(), bindings, None, |_, _| Ok(None))
    }

    pub(super) fn structural_coordinates(
        &self,
        index: usize,
        bindings: Env,
        mut select: impl FnMut(&Env) -> Result<Defs>,
    ) -> Result<Env> {
        self.evaluate_lists(index, DrawKey::default(), bindings, None, |prefix, _| {
            // An alias in the selected arm can read a different set of
            // earlier axes. Expose every parameter coordinate in the prefix.
            let mut params = ScopedEnv::default();
            for (key, &value) in prefix {
                if !self.source_steps.contains(key) {
                    params.insert(key.clone(), value);
                    if key == "temp" {
                        params.insert("temper".into(), value);
                    }
                }
            }
            Ok(Some(ListBindings {
                defs: select(prefix)?,
                params,
                ..Default::default()
            }))
        })
    }

    pub(super) fn matches_structural_grid(&self, template: &crate::spectre::Template) -> bool {
        // The first-prefix values of the same LIST expressions can differ
        // by arm. A changed axis or a different list still changes the grid.
        let axes = template.grid().axes();
        self.shape.axes().len() == axes.len()
            && self
                .shape
                .axes()
                .iter()
                .zip(axes)
                .enumerate()
                .all(|(axis, ((a, x), (b, y)))| {
                    let other = template
                        .dynamic_grid
                        .as_ref()
                        .and_then(|g| g.lists.get(&axis));
                    a == b
                        && match (self.lists.get(&axis), other) {
                            (Some(left), Some(right)) => left.expressions == right.expressions,
                            (None, None) => same_coordinates(x, y),
                            _ => false,
                        }
                })
    }

    fn evaluate_lists(
        &self,
        index: usize,
        rng: DrawKey,
        mut coordinates: Env,
        trial: Option<(DrawKey, &Trial)>,
        mut select: impl FnMut(&Env, &StepList) -> Result<Option<ListBindings>>,
    ) -> Result<Env> {
        if self.lists.is_empty() {
            coordinates.extend(self.shape.coordinates(index)?);
            return Ok(coordinates);
        }
        let mut stride = self.shape.point_count();
        if index >= stride {
            return Err("sweep index out of range".into());
        }
        for (axis, (name, values)) in self.shape.axes().iter().enumerate() {
            stride /= values.len();
            let slot = (index / stride) % values.len();
            let value = if let Some(list) = self.lists.get(&axis) {
                let raw = &list.expressions[slot];
                let selected = select(&coordinates, list)?;
                let use_selected = selected.is_some();
                let mut bindings = selected.unwrap_or_else(|| {
                    let params = list
                        .inputs
                        .iter()
                        .map(|k| (k.clone(), coordinates[k]))
                        .collect();
                    ListBindings {
                        params,
                        ..Default::default()
                    }
                });
                let diagnostic = |e: Box<dyn std::error::Error>| {
                    located_at(list.source.as_ref(), format!(".step {name}: {e}"))
                };
                let empty = Functions::default();
                let functions = bindings.functions.as_deref().unwrap_or(&empty);
                functions
                    .check_grid_calls(raw, &bindings.guards.functions)
                    .map_err(diagnostic)?;
                let expr = functions.expression(raw).map_err(diagnostic)?;
                let defs = if use_selected {
                    &bindings.defs
                } else {
                    &list.defs
                };
                // Bind lazily, like a statistical guard. An earlier LIST may
                // supply the nominal value of a parameter needed only later.
                let scope = trial.map(|(key, trial)| {
                    let mut prefix: Env = list
                        .inputs
                        .iter()
                        .map(|k| (k.clone(), coordinates[k]))
                        .collect();
                    if let Some(&temp) = prefix.get("temp") {
                        prefix.insert("temper".into(), temp);
                    }
                    (Scope::point(prefix), key, trial)
                });
                let mut samples = None;
                grid_operand(
                    &expr,
                    name == "temp",
                    rng.grid_operand(name, slot),
                    &mut |k| {
                        resolve_with(k, defs, &mut bindings.params, rng, &mut |k| {
                            bindings.guards.check_param(k, name == "temp")?;
                            if let Some((scope, key, trial)) = &scope {
                                return statistics::TrialBindings::varied(
                                    &mut samples,
                                    k,
                                    scope,
                                    defs,
                                    *key,
                                    trial,
                                );
                            }
                            Ok(None)
                        })
                    },
                )
                .map_err(diagnostic)?
            } else {
                values[slot]
            };
            coordinates.insert(name.clone(), value);
        }
        Ok(coordinates)
    }
}

struct GridDeclarations {
    defs: Defs,
    functions: Functions,
    guards: GridGuards,
    sections: [Vec<SpiceLine>; 2],
}

// A skipped predicate leaves every remaining arm undecided. Remember only
// the bindings those arms could replace, so unrelated axes remain usable.
#[derive(Clone, Default)]
struct GridGuards {
    guard_reads: BTreeSet<String>,
    unbound: BTreeSet<String>,
    params: BTreeSet<String>,
    functions: BTreeSet<String>,
}

impl GridGuards {
    fn for_prefix(root: &Block<'_>, prefix: &Env) -> Self {
        let mut unbound = root.step_parameters.clone();
        unbound.retain(|name| !prefix.contains_key(name));
        if unbound.contains("temp") {
            unbound.insert("temper".into());
        }
        Self {
            unbound,
            ..Default::default()
        }
    }

    fn check_param(&self, name: &str, temperature: bool) -> Result<()> {
        if self.params.contains(name) {
            let axis = if temperature {
                format!("sweep axis depends on .step-selected temperature ({name}): ")
            } else {
                String::new()
            };
            return Err(format!("{axis}unresolved .if guard can change .param {name}").into());
        }
        Ok(())
    }
}

pub(super) struct GridPlan<'a> {
    defs: Cow<'a, Defs>,
    axes: Vec<(&'a str, &'a str, Option<&'a SourceLine>)>,
    rng: DrawKey<'a>,
}

impl<'a> GridPlan<'a> {
    fn from_lines(
        defaults: &'a Defs,
        lines: impl IntoIterator<Item = &'a SpiceLine>,
        key: DrawKey<'a>,
    ) -> Result<Self> {
        Self::read(
            defaults,
            lines
                .into_iter()
                .map(|l| (l.text.as_str(), l.source.as_ref())),
            key.named(""),
        )
    }

    pub(super) fn read(
        defaults: &'a Defs,
        cards: impl Iterator<Item = (&'a str, Option<&'a SourceLine>)>,
        rng: DrawKey<'a>,
    ) -> Result<Self> {
        let mut defs = Cow::Borrowed(defaults);
        let mut axes = Vec::new();
        let mut explicit = false;
        for (text, at) in cards {
            let (cmd, args) = split(text);
            if cmd.eq_ignore_ascii_case(".step")
                || cmd.eq_ignore_ascii_case(".temp")
                    && !scalar_temperature(args, rng).map_err(|e| located_at(at, e))?
            {
                axes.push((cmd, args, at));
            } else {
                hoist_temperature(&mut defs, cmd, args, true, &mut explicit)
                    .map_err(|e| located_at(at, e))?;
            }
        }
        Ok(Self { defs, axes, rng })
    }

    pub(super) fn sweep_grid(
        &self,
        rows: Option<&crate::rows::RowAxis>,
        source_steps: BTreeSet<String>,
        structural: bool,
    ) -> Result<StepGrid> {
        self.build(rows, None, source_steps, structural, 0)
            .map(|(grid, _)| grid)
    }

    // Use the same guard evaluation and source order as device elaboration.
    // Discard values cached by guards so grid resolution checks row dependencies.
    fn select_declarations(
        &self,
        root: &Block<'_>,
        seed: DrawKey,
        coordinates: Env,
    ) -> Result<GridDeclarations> {
        let mut data = Expansion {
            // A guard can need a step coordinate unavailable at grid creation.
            // Recheck the list operands in the fully selected point scope.
            collecting_temperature: true,
            seed,
            ..Default::default()
        };
        let mut scope = Scope::point(coordinates);
        if let Some(&temp) = scope.overrides.get("temp") {
            scope.overrides.insert("temper".into(), temp);
        }
        scope.reset_to_overrides();
        let mut params = Parameters {
            defs: self.defs.as_ref().clone(),
            origins: root.params.origins.clone(),
        };
        let mut includes = IncludeSites::new();
        let mut state = Selection {
            grid: Some(GridGuards::for_prefix(root, &scope.overrides)),
            ..Default::default()
        };
        let sections = data.expand_sections(
            root,
            &mut scope,
            &mut params,
            Some(&mut includes),
            &mut state,
        )?;
        Ok(GridDeclarations {
            defs: params.defs,
            functions: state.functions,
            guards: state.grid.unwrap(),
            sections,
        })
    }

    // Evaluate deferred temperature only when an axis actually reads it.
    // Row bindings select declarations but cannot bind ordinary grid parameters.
    fn build(
        &self,
        rows: Option<&crate::rows::RowAxis>,
        source: Option<(&Block<'_>, DrawKey)>,
        source_steps: BTreeSet<String>,
        structural: bool,
        prior: usize,
    ) -> Result<(StepGrid, TemperaturePlan)> {
        crate::limits::sweep("sweep", prior, rows.map_or(1, |r| r.rows.len()))?;
        let selection = source.filter(|(root, _)| root.needs_temperature_pass());
        let parameters = source.filter(|(root, _)| root.has_deferred_parameters());
        let mut temperature_plan = TemperaturePlan {
            guarded_list: source
                .filter(|(root, _)| root.guarded_temperature_list)
                .and_then(|_| {
                    self.axes.iter().find_map(|(cmd, args, source)| {
                        cmd.eq_ignore_ascii_case(".temp")
                            .then(|| ((*args).to_owned(), source.cloned()))
                    })
                }),
            deferred: selection.is_some(),
            ..Default::default()
        };
        let columns = rows.map_or(&[][..], |r| r.columns.as_slice());
        let mut shared: Option<StepGrid> = None;
        for row in 0..rows.map_or(1, |r| r.rows.len()).max(1) {
            let mut grid = SweepGrid::default();
            let mut lists = BTreeMap::new();
            let mut statistical = false;
            // Use the first outer point to validate the grid and capture
            // parameter dependencies, including those reached through aliases.
            let mut outer = BTreeMap::<String, (f64, bool)>::new();
            let mut selected = None;
            let mut selected_parameters = false;
            let coordinates = || -> Env {
                rows.into_iter()
                    .flat_map(|r| r.bindings(row))
                    .map(|(key, v)| (key.clone(), v))
                    .collect()
            };
            for &(cmd, args, at) in &self.axes {
                let mut parameters = parameters;
                let step = if cmd.eq_ignore_ascii_case(".step") {
                    step_header(args)
                } else {
                    None
                };
                let temperature = cmd.eq_ignore_ascii_case(".temp")
                    || step.is_some_and(|header| header.name.eq_ignore_ascii_case("temp"));
                let mut defs = Cow::Borrowed(self.defs.as_ref());
                let mut guards = GridGuards::default();
                let mut constants = ScopedEnv::default();
                let mut temper_axis = None;
                // Even a single LIST can select an arm that redefines its own aliases.
                let nested = (!outer.is_empty() || structural)
                    && step.is_some_and(|header| header.kind == StepKind::List);
                let mut list = StepList::default();
                let select = |(root, seed)| {
                    let mut prefix = coordinates();
                    if nested {
                        prefix.extend(outer.iter().map(|(k, &(v, _))| (k.clone(), v)));
                    }
                    self.select_declarations(root, seed, prefix)
                };
                // Even a call with literal arguments can depend on a guard.
                // Expand against the first prefix for shape validation only.
                let mut expanded = Cow::Borrowed(args);
                if let Some(header) = step.filter(|_| args.contains('(')) {
                    if let Some(source) = parameters.take() {
                        let active = select(source)?;
                        guards = active.guards;
                        active
                            .functions
                            .check_grid_calls(args, &guards.functions)
                            .map_err(|e| located_at(at, format!(".step {}: {e}", header.name)))?;
                        expanded = active
                            .functions
                            .expression(args)
                            .map_err(|e| located_at(at, e))?;
                        if nested && matches!(expanded, Cow::Owned(_)) {
                            list.expressions = active
                                .functions
                                .list_operands(args, header)
                                .map_err(|e| located_at(at, e))?;
                        }
                        statistical |= statistical_expression(&expanded);
                        selected_parameters = true;
                        defs = Cow::Owned(active.defs);
                    }
                }
                let mut binding = |k: &str,
                                   defs: &Defs,
                                   guards: &GridGuards|
                 -> Result<Option<f64>> {
                    if columns
                        .iter()
                        .any(|c| c == k || (c == "temp" && k == "temper"))
                    {
                        return Err(format!("inner sweep grid depends on row parameter {k}").into());
                    }
                    if nested {
                        if k == "temper" {
                            if let Some(&(temp, _)) = outer.get("temp") {
                                // Point selection binds the temper alias as well.
                                list.deferred = true;
                                return Ok(Some(temp));
                            }
                        }
                        if let Some(&(x, deferred)) = outer.get(k) {
                            list.deferred |= deferred;
                            list.inputs.insert(k.to_owned());
                            return Ok(Some(x));
                        }
                        if let Some(expr) = defs.get(k) {
                            list.defs.insert(k.to_owned(), expr.clone());
                        }
                    }
                    guards.check_param(k, temperature)?;
                    if let Some((root, seed)) = selection
                        .filter(|_| k == "temper" || (k == "temp" && !defs.contains_key(k)))
                    {
                        if selected.is_none() {
                            let data = Expansion {
                                seed,
                                ..Default::default()
                            };
                            selected = Some(data.temperature_declarations(
                                root,
                                &coordinates(),
                                &mut BTreeSet::new(),
                            )?);
                        }
                        let bindings = selected.unwrap();
                        let (key, value) = if k == "temper" {
                            ("temper", bindings.temper)
                        } else {
                            ("temp", bindings.temp)
                        };
                        temperature_plan
                            .bindings
                            .entry((row, key))
                            .or_insert_with(|| GridTemperature {
                                source: at.cloned(),
                                value,
                            });
                        if nested {
                            if let Some(x) = value {
                                list.defs.insert(k.to_owned(), x.to_string());
                            }
                        }
                        return Ok(value);
                    }
                    if k == "temper" {
                        temper_axis.get_or_insert(at.cloned());
                    }
                    Ok(None)
                };
                // Both endpoints are temperatures even if the increment skips
                // STOP. The third linear operand is a difference in degrees.
                let mut operand = 0;
                let mut first = 0.;
                let mut previous = 0.;
                let prefix = grid
                    .point_count()
                    .saturating_mul(rows.map_or(1, |r| r.rows.len()));
                let consumed = grid
                    .take_card(cmd, &expanded, |s| {
                        operand += 1;
                        if step.is_none_or(|h| h.kind == StepKind::List) {
                            crate::limits::sweep("sweep", prior, prefix.saturating_mul(operand))
                                .map_err(|e| {
                                    zams_api::AmsError::ProtocolViolation(e.to_string())
                                })?;
                        }
                        if nested && matches!(expanded, Cow::Borrowed(_)) {
                            list.expressions.push(s.to_owned());
                            // Spectre arms can be inactive at the first
                            // prefix. LIST length alone determines shape.
                            if source.is_none() {
                                return Ok(0.);
                            }
                        }
                        let is_temp = temperature
                            && match step.map(|h| h.kind) {
                                Some(StepKind::Linear) => operand <= 2,
                                // SweepGrid reads the logarithmic count first.
                                Some(StepKind::Logarithmic(_)) => operand > 1,
                                _ => true,
                            };
                        // Logarithmic ranges request COUNT before START and STOP.
                        let position = match step.map(|h| h.kind) {
                            Some(StepKind::Logarithmic(_)) => (operand + 1) % 3,
                            _ => operand - 1,
                        };
                        let key = self
                            .rng
                            .grid_operand(step.map_or("temp", |h| h.name), position);
                        grid_operand(s, is_temp, key, &mut |k| {
                            // Select declarations in this case only when an
                            // operand needs them. A nested LIST can also use
                            // guards selected by earlier step coordinates.
                            if let Some(source) = parameters.take() {
                                let selected = select(source)?;
                                selected_parameters = true;
                                guards = selected.guards;
                                defs = Cow::Owned(selected.defs);
                            }
                            let value =
                                resolve_with(k, &defs, &mut constants, self.rng, &mut |k| {
                                    binding(k, &defs, &guards)
                                })?;
                            if temperature && matches!(defs, Cow::Owned(_)) && defs.contains_key(k)
                            {
                                temperature_plan
                                    .list_parameters
                                    .entry(row)
                                    .or_default()
                                    .entry(k.to_owned())
                                    .or_insert_with(|| GridTemperature {
                                        source: at.cloned(),
                                        value: Some(value),
                                    });
                            }
                            Ok(value)
                        })
                        .and_then(|value| {
                            if let Some(header) = step {
                                header.check_operand(
                                    operand, value, first, previous, prefix, prior,
                                )?;
                            }
                            if operand == 1 {
                                first = value;
                            }
                            previous = value;
                            Ok(value)
                        })
                        .map_err(|e| zams_api::AmsError::ProtocolViolation(e.to_string()))
                    })
                    .map_err(|e| match (step, e) {
                        (Some(header), e) => located_at(at, header.diagnostic(e)),
                        (None, zams_api::AmsError::ProtocolViolation(reason)) if temperature => {
                            located_at(at, format!(".temp: {reason}"))
                        }
                        (None, e) => located_at(at, e),
                    })?;
                if consumed {
                    let (name, values) = grid.axes().last().unwrap();
                    crate::limits::sweep("sweep", prior, prefix.saturating_mul(values.len()))?;
                    let Some(&first) = values.first() else {
                        return Err(located_at(at, format!("empty sweep range for {name}")).into());
                    };
                    if let Some(rows) = rows.filter(|rows| rows.labels().any(|k| k == name)) {
                        return Err(located_at(
                            at,
                            format!("duplicate sweep axis {name} (row axis at {})", rows.origin),
                        )
                        .into());
                    }
                    // A guard can depend on the prefix even when the operand
                    // never names an outer axis. Re-select it at each point.
                    list.deferred |= nested && matches!(defs, Cow::Owned(_));
                    if list.deferred {
                        // The point's selected scope is authoritative. A name
                        // absent there must not fall back to the first point.
                        list.defs.clear();
                    }
                    if nested && source.is_none() {
                        list.inputs
                            .extend(columns.iter().chain(outer.keys()).cloned());
                        list.defs = defs.into_owned();
                        if list.inputs.contains("temp") {
                            list.defs.insert("temper".into(), "temp".into());
                        }
                    }
                    if list.deferred || !list.inputs.is_empty() || (structural && nested) {
                        if list.expressions.len() != values.len() {
                            return Err(located_at(at, format!(".step {name}: inconsistent LIST length after function expansion")).into());
                        }
                        list.source = at.cloned();
                        lists.insert(grid.axes().len() - 1, list);
                    }
                    // A deferred step is a provisional parameter. Lists that
                    // read it must use the point's selected source bindings.
                    if cmd.eq_ignore_ascii_case(".temp") {
                        outer.insert(name.clone(), (first, false));
                    } else if cmd.eq_ignore_ascii_case(".step") {
                        use sources::StepTarget;
                        let target = if sources::step_source(args).is_none() {
                            StepTarget::Parameter
                        } else if let Some((root, _)) = source {
                            sources::step_target(root, name)
                        } else if source_steps.contains(name) {
                            StepTarget::Source
                        } else {
                            StepTarget::Parameter
                        };
                        if target != StepTarget::Source {
                            outer.insert(name.clone(), (first, target == StepTarget::Deferred));
                        }
                    }
                }
                if consumed
                    && shared.as_ref().is_some_and(|first| {
                        first.shape.axes()[grid.axes().len() - 1] != *grid.axes().last().unwrap()
                    })
                {
                    let dependency = if selected.is_some() || temperature {
                        "temperature"
                    } else {
                        "parameters"
                    };
                    return Err(located_at(
                        at,
                        format!(
                            "inner sweep grid depends on row-selected {dependency} (row {})",
                            row + 1
                        ),
                    )
                    .into());
                }
                if let Some(source) = temper_axis {
                    temperature_plan.unconditional_temper = Some(GridTemperature {
                        source,
                        value: Some(lookup(&constants, "temper")?),
                    });
                }
            }
            let grid = StepGrid {
                source_steps: source_steps.clone(),
                shape: grid,
                lists,
                statistical,
            };
            if selected.is_none() && !selected_parameters {
                return Ok((grid, temperature_plan));
            }
            shared.get_or_insert(grid);
        }
        Ok((shared.unwrap(), temperature_plan))
    }
}

fn resolve_with(
    k: &str,
    defs: &Defs,
    env: &mut ScopedEnv,
    seed: DrawKey,
    binding: &mut impl FnMut(&str) -> Result<Option<f64>>,
) -> Result<f64> {
    parameters::resolve_inner(
        k,
        defs,
        env,
        |name, rhs| parse_expression(rhs, Some(seed.named(name))),
        binding,
        &mut None,
    )
}

fn resolve_local(
    k: &str,
    defs: &Defs,
    origins: &BTreeMap<String, Option<SourceLine>>,
    env: &mut ScopedEnv,
    seed: DrawKey,
    expressions: &ExprCache,
) -> Result<f64> {
    let mut failed = None;
    parameters::resolve_inner(
        k,
        defs,
        env,
        |name, rhs| expressions.parse(rhs, seed.named(name)),
        &mut |_| Ok(None),
        &mut failed,
    )
    .map_err(|e| match failed {
        Some(name) => located_at(
            origins.get(name).and_then(Option::as_ref),
            format!("{e} (in parameter {name})"),
        )
        .into(),
        None => e,
    })
}

// A forwarded pin keeps the prefix of its declaring instance, even when
// the next call crosses lexical scopes. Flat names (including extraction
// taps) are already escaped and must not be encoded a second time.
#[derive(Clone, PartialEq, Eq)]
struct ScopedName {
    prefix: Option<Rc<str>>,
    local: Rc<str>,
}

impl ScopedName {
    fn flat(name: &str) -> Self {
        Self {
            prefix: None,
            local: name.into(),
        }
    }

    fn write_to<'a>(&self, buf: &'a mut String) -> &'a str {
        buf.clear();
        if let Some(prefix) = &self.prefix {
            let local = zams_solve::escape_spice_name(&self.local);
            buf.reserve(prefix.len() + 1 + local.len());
            buf.push_str(prefix);
            buf.push('.');
            buf.push_str(&local);
        } else {
            buf.push_str(&self.local);
        }
        buf
    }

    fn qualified(&self) -> String {
        let mut name = String::new();
        self.write_to(&mut name);
        name
    }
}

// A root scope and its descendants share syntax for one render. Binding
// mutates Expr, so only unbound trees live here and each use gets a copy.
#[derive(Default)]
struct ExprCache {
    parsed: RefCell<HashMap<String, Expr>>,
    #[cfg(test)]
    hits: std::cell::Cell<usize>,
}

impl ExprCache {
    fn parse(&self, raw: &str, seed: DrawKey) -> Result<Expr> {
        if let Some(expr) = self.parsed.borrow().get(raw) {
            #[cfg(test)]
            self.hits.set(self.hits.get() + 1);
            return Ok(expr.clone());
        }
        let expr = parse_expression(raw, Some(seed))?;
        // The parser embeds Gaussian samples and records frozen draw sites.
        if !statistical_expression(raw) {
            self.parsed.borrow_mut().insert(raw.into(), expr.clone());
        }
        Ok(expr)
    }
}

#[derive(Default)]
struct Scope {
    // Solver names fold case. View paths retain the source spelling.
    view_path: String,
    expressions: Rc<ExprCache>,
    // Extracted devices bypass the solver's hierarchy expansion.
    multiplier: f64,
    // A selected include can still declare m as a local parameter.
    pending_m: Option<statistics::Binding>,
    process_values: statistics::ProcessValues,
    // Map each forwarded formal to the parameter whose process draw it carries.
    process_args: BTreeMap<String, String>,
    definition: String,
    path: String,
    // Intern the path once, only if nodes or models need to retain it.
    prefix: OnceCell<Rc<str>>,
    instances: BTreeSet<String>,
    ports: BTreeMap<String, ScopedName>,
    // Original connections of formals redirected to extraction taps. A child
    // pin on the same net must still validate against the schematic owner.
    pin_owners: BTreeMap<String, ScopedName>,
    env: ScopedEnv,
    overrides: Env,
    deferred_args: BTreeSet<String>,
    // A selected .param or include in the child can still declare these.
    alter_targets: BTreeSet<String>,
    tnom: f64,
    // The solver materializes an inherited local tnom on the model itself.
    local_tnom: bool,
}
impl Scope {
    fn value(&self, raw: &str, seed: DrawKey) -> Result<f64> {
        let expr = self.expressions.parse(raw, seed)?;
        eval_constant(expr, raw, &mut |k| lookup(&self.env, k))
    }

    fn group_values(&self, text: &str, seed: DrawKey) -> Result<String> {
        group_values_with(text, seed, |raw, key| self.value(raw, key))
    }

    fn point(overrides: Env) -> Self {
        Self {
            overrides,
            multiplier: 1.,
            tnom: 27.,
            ..Self::default()
        }
    }

    fn apply_overrides(&mut self) {
        for (name, &value) in &self.overrides {
            self.env.insert(name.clone(), value);
        }
    }

    fn reset_to_overrides(&mut self) {
        self.env = ScopedEnv::from(&self.overrides);
    }

    fn declare(&mut self, params: &mut Parameters, incoming: Parameters) {
        // A repeated expression still belongs to the latest declaration.
        params.origins.extend(incoming.origins);
        let defs = &mut params.defs;
        let mut declarations = incoming.defs;
        if declarations.contains_key("m") {
            if let Some(arg) = self.pending_m.take() {
                self.overrides.insert("m".into(), arg.value);
                self.env.insert("m".into(), arg.value);
                if let Some(source) = arg.process {
                    self.process_args.insert("m".into(), source);
                }
            }
        }
        declarations.retain(|k, rhs| defs.get(k) != Some(rhs));
        if declarations.is_empty() {
            return;
        }
        // Guards can have cached a forward reference. Invalidate its dependents
        // while retaining unrelated statistical draws and instance overrides.
        let mut changed: BTreeSet<_> = declarations.keys().cloned().collect();
        loop {
            let size = changed.len();
            for (key, rhs) in defs.iter() {
                if self.env.contains_key(key)
                    && !self.overrides.contains_key(key)
                    && rhs
                        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                        .any(|word| changed.contains(&word.to_ascii_lowercase()))
                {
                    changed.insert(key.clone());
                }
            }
            if changed.len() == size {
                break;
            }
        }
        for key in changed {
            if !self.overrides.contains_key(&key) {
                self.env.hide(&key);
            }
        }
        defs.extend(declarations);
    }

    fn name(&self, n: &str) -> String {
        self.path_to(&zams_solve::escape_spice_name(&n.to_ascii_lowercase()))
    }
    fn path_to(&self, name: &str) -> String {
        if self.path.is_empty() {
            name.to_owned()
        } else {
            format!("{}.{name}", self.path)
        }
    }
    fn probe_node(&self, n: &str, globals: &BTreeSet<String>) -> String {
        let n = lowercase(n);
        if n.contains(['.', '%'])
            && !self.ports.contains_key(n.as_ref())
            && !globals.contains(n.as_ref())
        {
            self.path_to(&n)
        } else {
            self.node_binding(&n, globals).qualified()
        }
    }
    // Expression operands use relative probe paths. Physical terminals
    // distinguish calls in this scope from ordinary dotted identifiers.
    fn behavior_probe(&self, expr: &Expr, globals: &BTreeSet<String>) -> Expr {
        match expr {
            Expr::Voltage(p, n) => {
                Expr::Voltage(self.probe_node(p, globals), self.probe_node(n, globals))
            }
            Expr::Current(name) => Expr::Current(self.path_to(&lowercase(name))),
            _ => unreachable!(),
        }
    }
    fn local_name(&self, name: &str) -> ScopedName {
        if self.path.is_empty() {
            return ScopedName::flat(&zams_solve::escape_spice_name(name));
        }
        ScopedName {
            prefix: Some(
                self.prefix
                    .get_or_init(|| Rc::from(self.path.as_str()))
                    .clone(),
            ),
            local: name.into(),
        }
    }

    // Call headers have already folded actual pin names to lower case.
    fn node_binding(&self, n: &str, globals: &BTreeSet<String>) -> ScopedName {
        if is_spice_ground(n) {
            return ScopedName::flat("0");
        }
        // A formal carries its caller's binding, even for a declared global.
        if let Some(port) = self.ports.get(n) {
            return port.clone();
        }
        if globals.contains(n) {
            return ScopedName::flat(&zams_solve::escape_spice_name(n));
        }
        if zams_solve::spice_terminal_instance(n).is_some_and(|head| self.instances.contains(head))
        {
            return ScopedName::flat(&self.path_to(n));
        }
        self.local_name(n)
    }
    fn node(&self, n: &str, globals: &BTreeSet<String>) -> String {
        self.node_binding(&n.to_ascii_lowercase(), globals)
            .qualified()
    }
    fn pin_owner(&self, n: &str, globals: &BTreeSet<String>) -> ScopedName {
        let n = n.to_ascii_lowercase();
        self.pin_owners
            .get(&n)
            .cloned()
            .unwrap_or_else(|| self.node_binding(&n, globals))
    }
}
enum Model {
    Native,
    Diode(diode::Model),
    Foundry(FoundryModel),
}

#[derive(Default)]
struct ModelIndex {
    exact: HashMap<String, Model>,
    // Header parsing recognizes any numbered name, even an unbounded card.
    families: HashSet<String>,
    bipolar: bool,
}

impl ModelIndex {
    fn insert(&mut self, name: &str, model: Model) {
        if let Some(family) = mos_family(name) {
            if !self.families.contains(family) {
                self.families.insert(family.to_owned());
            }
        }
        self.bipolar |= matches!(&model, Model::Foundry(m) if m.is_bipolar());
        self.exact.insert(name.to_owned(), model);
    }
}

// Emit each specialized definition in its lexical parent. A call through
// another subcircuit inherits its parameters but keeps lexical model lookup.
#[derive(Clone, Copy)]
struct Frame<'a, 'b> {
    block: &'b Block<'a>,
    scope: &'b Scope,
    models: &'b ModelIndex,
    bipolar: bool,
    declarations: &'b BTreeMap<String, &'b SpiceLine>,
    definitions: &'b RefCell<subcircuits::Definitions>,
}

impl<'a, 'b> Frame<'a, 'b> {
    // Look up the name before checking its type. A different local model
    // still shadows the outer one. Evaluate parameters in the owner's scope.
    fn model(frames: &[Self], name: &str) -> Option<(&'b Model, &'b Scope)> {
        frames
            .iter()
            .rev()
            .find_map(|f| f.models.exact.get(name).map(|m| (m, f.scope)))
    }

    fn declaration(frames: &[Self], name: &str) -> Option<(usize, &'b SpiceLine)> {
        frames
            .iter()
            .enumerate()
            .rev()
            .find_map(|(i, f)| f.declarations.get(name).map(|&line| (i, line)))
    }
}

pub(super) fn located(line: &SpiceLine, message: impl std::fmt::Display) -> String {
    located_at(line.source.as_ref(), message)
}

pub(super) fn located_at(source: Option<&SourceLine>, message: impl std::fmt::Display) -> String {
    match source {
        Some(source) => format!("{source}: {message}"),
        None => message.to_string(),
    }
}

fn cmc_mfactor(model_args: &str) -> bool {
    let kind = model_parts(model_args).0;
    kind.eq_ignore_ascii_case("r3_cmc") || kind.eq_ignore_ascii_case("mosvar")
}

pub(super) fn model_parts(args: &str) -> (&str, &str) {
    let (_, tail) = split(args);
    let end = tail
        .find(|c: char| c.is_whitespace() || matches!(c, '(' | ')' | '='))
        .unwrap_or(tail.len());
    let (kind, params) = tail.split_at(end);
    (kind, params.trim())
}

// Check the selected logical card before any device-specific lowering can
// discard, reorder or evaluate a repeated assignment.
pub(super) fn validate_model(line: &SpiceLine, args: &str) -> Result<()> {
    let name = split(args).0;
    if name.is_empty() {
        return Err(located(line, ".model: missing model name").into());
    }
    let (kind, params) = model_parts(args);
    if kind.is_empty() || params.starts_with('=') || name.contains(['(', ')', '=']) {
        return Err(located(line, format!(".model {name}: missing model type")).into());
    }
    let mut seen = HashSet::new();
    visit_model_params(params, |key, expr| {
        if !parameter_name_start(key) || expr.contains(&"=") {
            return Err(format!("expected model parameter and value near {key}").into());
        }
        let key = key.to_ascii_lowercase();
        if !seen.insert(key.clone()) {
            return Err(format!("duplicate model parameter {key}").into());
        }
        // Passive model expressions are evaluated lazily at the device.
        // Check the vocabulary before stripping the declaration to its type.
        match passive::model_kind(kind) {
            Some("R") => {
                resistor::model_field(&key)?;
            }
            Some("C") => {
                capacitor::model_field(&key)?;
            }
            _ => {}
        }
        Ok(())
    })
    .map_err(|e| located(line, format!(".model {name}: {e}")).into())
}

fn visit_model_params(
    params: &str,
    mut visit: impl FnMut(&str, &[&str]) -> Result<()>,
) -> Result<()> {
    let params = match params.strip_prefix('(') {
        Some(body) => body
            .strip_suffix(')')
            .ok_or("unclosed model parameter list")?,
        None => params,
    };
    let fields = scan_fields(params, Fields::Assignments)?;
    if fields.is_empty() {
        return Ok(());
    }
    // A top-level comma terminates an assignment. Nested function arguments
    // and quoted strings remain single fields.
    for group in fields.split(|field| *field == ",") {
        if group.is_empty() {
            return Err("expected model parameter and value".into());
        }
        visit_param_fields(group, &mut visit)?;
    }
    Ok(())
}

fn parameter_name_start(token: &str) -> bool {
    token.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '_' | '$'))
}

fn continues_operand(prev: &str) -> bool {
    prev.ends_with([
        '+', '-', '*', '/', '^', '?', ':', '<', '>', '=', '&', '|', '!',
    ])
}

fn visit_param_fields(
    mut rest: &[&str],
    mut visit: impl FnMut(&str, &[&str]) -> Result<()>,
) -> Result<()> {
    while let Some((&key, tail)) = rest.split_first() {
        let tail = tail.strip_prefix(&["="]).unwrap_or(tail);
        if key == "=" || tail.is_empty() || tail[0] == "=" {
            return Err("expected model parameter and value".into());
        }
        // The next name starts a parameter after a complete operand. Keep
        // function argument lists and names following expression operators
        // in the current value, including when '=' is omitted or mixed in.
        let end = tail
            .windows(2)
            .position(|w| {
                let (prev, next) = (w[0], w[1]);
                parameter_name_start(next) && !continues_operand(prev)
            })
            .map_or(tail.len(), |i| i + 1);
        visit(key, &tail[..end])?;
        rest = &tail[end..];
    }
    Ok(())
}

fn has_model_level(params: &str) -> bool {
    params
        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
        .any(|word| word.eq_ignore_ascii_case("level"))
}

fn model_level(name: &str, expr: &str, env: &ScopedEnv, seed: DrawKey) -> Result<f64> {
    value(expr, env, seed.named("level"))
        .map_err(|e| format!(".model {name}: invalid level expression {expr}: {e}").into())
}

fn foundry_kind(args: &str) -> Option<(&str, &str)> {
    let (kind, params) = model_parts(args);
    (["nmos", "pmos", "npn", "pnp"]
        .iter()
        .any(|k| kind.eq_ignore_ascii_case(k))
        && has_model_level(params))
    .then_some((kind, params.trim()))
}

struct FoundryModel {
    descriptor: &'static str,
    params: OrderedParams,
}

impl FoundryModel {
    fn is_bipolar(&self) -> bool {
        matches!(self.descriptor, "vbic13_4t" | "hicumL2va")
    }

    fn parse(args: &str, env: &ScopedEnv, seed: DrawKey) -> Result<Option<Self>> {
        Self::parse_with(args, |level| model_level(split(args).0, level, env, seed))
    }

    fn parse_with(args: &str, eval: impl FnOnce(&str) -> Result<f64>) -> Result<Option<Self>> {
        let Some((kind, raw)) = foundry_kind(args) else {
            return Ok(None);
        };
        let mut params = Vec::new();
        visit_model_params(raw, |key, expr| {
            params.push((key.to_ascii_lowercase(), expr.join(" ")));
            Ok(())
        })?;
        let Some((_, level)) = params.iter().rev().find(|(key, _)| key == "level") else {
            return Ok(None);
        };
        let level = eval(level)?;
        let kind = kind.to_ascii_lowercase();
        let descriptor = match (kind.as_str(), level) {
            ("nmos" | "pmos", 54. | 14.) => "bsim4_ecl",
            ("nmos" | "pmos", 103.6) => "PSP103VA",
            ("nmos" | "pmos", 72.) => "bsimcmg_va",
            ("nmos" | "pmos", 73.) => "hisimhv_va",
            ("nmos" | "pmos", 77.) => "bsimbulk",
            ("nmos" | "pmos", 70.) => "bsimsoi_va",
            ("nmos" | "pmos", level) if !matches!(level, 1. | 8. | 49. | 53.) => {
                return Err(format!("unsupported MOS level={level} on {} (unknown OSDI model {kind}), supported levels: 1, 8, 14, 49, 53, 54, 70, 72, 73, 77, 103.6",split(args).0).into());
            }
            ("npn" | "pnp", 8.) => "hicumL2va",
            ("npn" | "pnp", 9.) => "vbic13_4t",
            _ => return Ok(None),
        };
        let polarity = if kind.starts_with('p') { "-1" } else { "1" };
        if !params.iter().any(|(k, _)| k == "type") {
            params.push(("type".into(), polarity.into()));
        }
        for (key, expr) in &mut params {
            match key.as_str() {
                "selft" if descriptor == "vbic13_4t" => *key = "sw_et".into(),
                "type" => *expr = polarity.into(),
                // PSP's integer LEVEL denotes the major family.
                "level" => {
                    *expr = if descriptor == "PSP103VA" {
                        "103".into()
                    } else {
                        level.to_string()
                    }
                }
                _ => (),
            }
        }
        Ok(Some(Self { descriptor, params }))
    }
}

// Only immutable model data can move out of a definition. Keep the original
// declaration's reads even when evaluation cancels a dependency (e.g. x-x).
#[derive(Default)]
struct ModelCache {
    reads: BTreeMap<String, Option<Vec<String>>>,
    definitions: BTreeMap<String, BTreeMap<Rc<str>, ModelInputs>>,
    bjt_areas: BTreeMap<String, BTreeSet<String>>,
}

#[derive(Clone)]
struct ModelInputs {
    name: ScopedName,
    symbols: Rc<[(String, u64)]>,
    temper: u64,
    tnom: u64,
    local_tnom: bool,
}

// Compare the evaluated payload, including ordered assignments. In particular,
// compiled bins have only the type and bounds on their rendered stub.
#[derive(Eq, PartialEq, Ord, PartialOrd)]
struct ModelSpecializationKey<'a> {
    model_type: &'a str,
    numeric: Vec<(&'a str, u64)>,
    strings: &'a [(String, String)],
    symbols: &'a [(String, u64)],
    temper: u64,
    tnom: u64,
    local_tnom: bool,
    scale: u64,
    bounds: Vec<(&'a str, u64)>,
    requires_descriptor: Option<bool>,
}

fn numeric_bits<'a>(values: impl Iterator<Item = (&'a String, &'a f64)>) -> Vec<(&'a str, u64)> {
    values.map(|(k, x)| (k.as_str(), x.to_bits())).collect()
}

fn materializes_local_tnom(kind: &str) -> bool {
    ["d", "npn", "pnp", "njf", "pjf"]
        .iter()
        .any(|k| kind.eq_ignore_ascii_case(k))
}

// Solver revisions with the same crate version differ on sibling calls.
// Probe native expansion once so moving a model to the root cannot change
// which nominal temperature the unshared declaration would receive.
fn solver_uses_lexical_tnom() -> bool {
    static LEXICAL: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        let deck = zams_solve::parse_spice_str(
            "nominal temperature scope
.subckt leaf p
.model j d
D1 p 0 j
.ends
.subckt caller p
.option tnom=60
X1 p leaf
.ends
Xtop a caller",
            None,
        )
        .expect("valid sibling model");
        !deck
            .models
            .values()
            .next()
            .expect("expanded sibling model")
            .numeric
            .iter()
            .any(|(k, _)| k == "tnom")
    });
    *LEXICAL
}

impl ModelCache {
    fn dependencies(params: &str) -> Option<Vec<String>> {
        let mut names = BTreeSet::new();
        visit_model_params(params, |key, fields| {
            let expr = fields.join(" ");
            if expr.starts_with('"')
                || expr.parse::<f64>().is_ok()
                || (key.eq_ignore_ascii_case("version")
                    && expr.bytes().all(|b| b.is_ascii_digit() || b == b'.'))
            {
                return Ok(());
            }
            // Use the expression binder so function names, suffixes and the
            // parameter names on the left of '=' never become dependencies.
            let mut parsed = Expr::parse(&expr)?;
            if parsed.uses_time() {
                return Err("time-dependent model operand".into());
            }
            parsed.bind(&mut |e| {
                let Expr::Name(name) = e else {
                    return Err("nonconstant model operand".into());
                };
                names.insert(name.clone());
                Ok(Expr::Number(0.))
            })
        })
        .ok()?;
        Some(names.into_iter().collect())
    }

    fn record(
        &mut self,
        id: &str,
        scope: &Scope,
        name: &str,
        text: &str,
        routed: bool,
        cached: Option<&[String]>,
    ) {
        let (kind, params) = model_parts(split(text).1);
        // Moving a card to the root drops its lexical .option tnom.
        // A routed NPN/PNP (VBIC) is no longer a native bipolar card.
        if scope.local_tnom && (!materializes_local_tnom(kind) || routed) {
            return;
        }
        if passive::model_kind(kind).is_some()
            || matches!(kind.to_ascii_lowercase().as_str(), "csw" | "w")
        {
            return;
        }
        let Some(reads) = cached.or_else(|| {
            if !self.reads.contains_key(params) {
                self.reads.insert(params.into(), Self::dependencies(params));
            }
            self.reads[params].as_deref()
        }) else {
            return;
        };
        // A bare temp can be supplied implicitly by the solver's
        // temperature grid rather than a front-end parameter.
        if !scope.env.contains_key("temp") && reads.iter().any(|k| k == "temp") {
            return;
        }
        let symbols = reads
            .iter()
            .filter_map(|k| scope.env.get(k).map(|x| (k.clone(), x.to_bits())))
            .collect();
        let name = scope.local_name(name);
        let models = self.definitions.entry(id.to_owned()).or_default();
        models.insert(
            name.local.clone(),
            ModelInputs {
                name,
                symbols,
                temper: scope.env.get("temper").copied().unwrap_or(27.).to_bits(),
                tnom: scope.tnom.to_bits(),
                local_tnom: scope.local_tnom,
            },
        );
    }

    fn hoist(self, lines: &mut Vec<SpiceLine>, router: &mut ModelRouter, scale: f64) -> Result<()> {
        if self.definitions.is_empty() {
            return Ok(());
        }
        // Router keys are flat. Reuse one buffer across all lookups and
        // keep only the shared prefix and local name between passes.
        let mut qualified = String::new();
        let mut candidates = Vec::new();
        let mut bindings = BTreeMap::new();
        let mut native = Vec::new();
        let mut scopes = BTreeMap::<usize, BTreeMap<Rc<str>, usize>>::new();
        let mut stack = Vec::new();
        let mut reserved = BTreeSet::new();
        for (i, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            // Do not capture an existing model or make an unresolved
            // user reference valid by introducing a synthetic root name.
            if line.text.contains("__") {
                for word in line
                    .text
                    .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                {
                    if word
                        .get(.."__zams_mcache_".len())
                        .is_some_and(|s| s.eq_ignore_ascii_case("__zams_mcache_"))
                    {
                        reserved.insert(word.to_ascii_lowercase());
                    }
                }
            }
            if cmd == ".subckt" {
                stack.push((i, self.definitions.get(split(args).0)));
            } else if cmd == ".ends" {
                stack.pop();
            } else if cmd.eq_ignore_ascii_case(".model") {
                let Some(&(id, models)) = stack.last() else {
                    continue;
                };
                let name = split(args).0.to_ascii_lowercase();
                let inputs = models.and_then(|m| m.get(name.as_str()));
                let local =
                    inputs.map_or_else(|| Rc::from(name.as_str()), |m| m.name.local.clone());
                scopes.entry(id).or_default().insert(local, i);
                let Some(inputs) = inputs else {
                    continue;
                };
                // Bind each distinct native expression in its original scope
                // only once. A numeric suffix changes how the reader treats
                // geometry bounds. Compiled bins have already been evaluated.
                let slot = if !router.compiled.is_empty()
                    && router
                        .compiled
                        .contains_key(inputs.name.write_to(&mut qualified))
                {
                    None
                } else {
                    let key = (
                        model_parts(args),
                        bins::base(&name).is_some(),
                        &inputs.symbols,
                        inputs.local_tnom.then_some(inputs.tnom),
                    );
                    let index = match bindings.entry(key) {
                        std::collections::btree_map::Entry::Occupied(e) => *e.get(),
                        std::collections::btree_map::Entry::Vacant(e) => {
                            let index = *e.insert(native.len());
                            native.push(Arc::new(inputs.bind(line)?));
                            index
                        }
                    };
                    Some(index)
                };
                candidates.push((i, inputs, slot));
            }
        }
        drop(bindings);
        drop(stack);
        let mut groups = BTreeMap::new();
        for (i, inputs, slot) in candidates {
            let name = inputs.name.write_to(&mut qualified);
            let card = match slot {
                Some(j) => &native[j],
                None => &router.compiled[name],
            };
            let routed = router.cards.get(name);
            let key = ModelSpecializationKey {
                model_type: &card.model_type,
                numeric: numeric_bits(card.numeric.iter().map(|(k, v)| (k, v))),
                strings: &card.strings,
                symbols: &inputs.symbols,
                temper: inputs.temper,
                tnom: inputs.tnom,
                local_tnom: inputs.local_tnom,
                scale: scale.to_bits(),
                bounds: routed.map_or_else(Vec::new, |r| numeric_bits(r.bounds.iter())),
                requires_descriptor: routed.map(|r| r.requires_descriptor),
            };
            groups
                .entry(key)
                .or_insert_with(Vec::new)
                .push((i, inputs, slot));
        }
        // Release the borrowed cards before moving the router metadata.
        let mut repeated: Vec<_> = groups.into_values().filter(|g| g.len() > 1).collect();
        if repeated.is_empty() {
            return Ok(());
        }
        repeated.sort_unstable_by_key(|g| g[0].0);
        let mut aliases = BTreeMap::new();
        let mut seq = 0;
        let mut root = Vec::new();
        for group in repeated {
            let (i, inputs, slot) = group[0];
            let original = inputs.name.write_to(&mut qualified);
            let card = match slot {
                Some(j) => native[j].clone(),
                None => router.compiled.remove(original).unwrap(),
            };
            let name = loop {
                seq += 1;
                let name = format!("__zams_mcache_{seq}");
                if !reserved.contains(&name) {
                    break name;
                }
            };
            root.push(SpiceLine {
                text: format!(".model {name} {}", card.model_type),
                source: lines[i].source.clone(),
            });
            router.compiled.insert(name.clone(), card);
            if let Some(route) = router.cards.remove(original) {
                router.cards.insert(name.clone(), route);
            }
            let alias = Rc::<str>::from(name);
            for (index, model, _) in group {
                let original = model.name.write_to(&mut qualified);
                router.cards.remove(original);
                router.compiled.remove(original);
                aliases.insert(index, alias.clone());
            }
        }
        drop(self.definitions);
        drop(native);
        drop(reserved);
        // The definition stack follows lexical lookup, including forward
        // references and local declarations that shadow an outer cached card.
        let mut path = Vec::new();
        for (i, mut line) in std::mem::take(lines).into_iter().enumerate() {
            if aliases.contains_key(&i) {
                continue;
            }
            let (cmd, args) = split(&line.text);
            if cmd == ".subckt" {
                path.push((i, self.bjt_areas.get(split(args).0)));
            } else if cmd == ".ends" {
                path.pop();
            } else if let Some((_, areas)) = path.last() {
                if let Some(token) = model_operand(cmd, args, *areas)? {
                    let key = token.to_ascii_lowercase();
                    let owner = path
                        .iter()
                        .rev()
                        .find_map(|(id, _)| scopes.get(id)?.get(key.as_str()));
                    if let Some(alias) = owner.and_then(|i| aliases.get(i)) {
                        let start = token.as_ptr().addr() - line.text.as_ptr().addr();
                        line.text.replace_range(start..start + token.len(), alias);
                    }
                }
            }
            root.push(line);
        }
        *lines = root;
        Ok(())
    }
}

impl ModelInputs {
    // Let the native reader bind bare expressions, strings, suffixes and bin
    // metadata exactly as before. Bind once, in the declaration's environment.
    fn bind(&self, line: &SpiceLine) -> Result<zams_solve::ModelCard> {
        let mut lines: Vec<_> = self
            .symbols
            .iter()
            .map(|(key, bits)| SpiceLine {
                text: format!(".param {key}={:e}", f64::from_bits(*bits)),
                source: None,
            })
            .collect();
        lines.push(line.clone());
        let mut deck = parse_spice_lines(lines)?;
        let mut card = deck
            .models
            .pop_first()
            .ok_or("missing specialized model")?
            .1;
        if self.local_tnom
            && materializes_local_tnom(&card.model_type)
            && !card.numeric.iter().any(|(k, _)| k == "tnom")
        {
            card.numeric
                .push(("tnom".into(), f64::from_bits(self.tnom)));
        }
        Ok(card)
    }
}

// Operate on the already rendered token spans. In particular never replace
// a pin, instance parameter, or node that happens to have the model's name.
fn model_operand<'a>(
    cmd: &str,
    args: &'a str,
    bjt_areas: Option<&BTreeSet<String>>,
) -> Result<Option<&'a str>> {
    let Some(kind @ (b'm' | b'n' | b'd' | b'j' | b'q' | b's' | b'o')) =
        cmd.as_bytes().first().map(u8::to_ascii_lowercase)
    else {
        return Ok(None);
    };
    let fields = comma_fields(args)?;
    let (pos, params) = split_assignments(&fields);
    if pos.first().is_some_and(|f| f.starts_with('(')) {
        return Ok(pos.get(1).copied());
    }
    Ok(match kind {
        b'd' => pos.get(2),
        b'j' => pos.get(3),
        b's' => pos.get(4),
        b'q' if params.is_empty() || params[0].eq_ignore_ascii_case("m") => match pos {
            [_, _, _, model, _]
                if bjt_areas.is_some_and(|names| names.contains(&cmd.to_ascii_lowercase())) =>
            {
                Some(model)
            }
            [_, _, _, _, model, _] => Some(model),
            _ => pos.last(),
        },
        _ => pos.last(),
    }
    .copied())
}

// Keep the source and bounds of emitted cards for descriptor binding. The
// native parser consumes bin metadata even when the DSO accepts those fields.
#[derive(Clone)]
struct RoutedCard {
    source: Option<SourceLine>,
    bounds: Env,
    requires_descriptor: bool,
}

#[derive(Default)]
pub(super) struct ModelRouter {
    pub selected_cells: Vec<BinCell>,
    pub instance_cells: BTreeMap<String, String>,
    #[cfg(test)]
    wrapper_hits: usize,
    #[cfg(test)]
    bin_bindings: usize,
    cards: BTreeMap<String, RoutedCard>,
    folded_thermal: BTreeSet<String>,
    compiled: BTreeMap<String, Arc<zams_solve::ModelCard>>,
}

/// Selected before model hoisting. Width is the effective bin lookup width.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct BinCell {
    pub model: String,
    pub bounds: [f64; 4],
    pub length: f64,
    pub width: f64,
}

pub(crate) const BIN_BOUNDS: [&str; 4] = ["lmin", "lmax", "wmin", "wmax"];

impl ModelRouter {
    fn model(
        &mut self,
        name: &str,
        model: &FoundryModel,
        scope: &Scope,
        seed: DrawKey,
        line: &SpiceLine,
    ) -> Result<String> {
        let mut text = format!(".model {name} {}", model.descriptor);
        let mut bounds = Env::new();
        for (key, expr) in &model.params {
            let seed = seed.named(key);
            if BIN_BOUNDS.contains(&key.as_str()) {
                let x = scope.value(expr, seed)?;
                bounds.insert(key.clone(), x);
                write!(text, " {key}={x:e}")?;
            } else if key == "version"
                && expr.matches('.').count() > 1
                && expr.bytes().all(|b| b.is_ascii_digit() || b == b'.')
            {
                write!(text, " {key}=\"{expr}\"")?;
            } else {
                write!(text, " {key}={}", model_value(expr, &scope.env, seed)?)?;
            }
        }
        self.cards.insert(
            scope.name(name),
            RoutedCard {
                source: line.source.clone(),
                bounds,
                requires_descriptor: true,
            },
        );
        Ok(text)
    }

    // Load exactly the receipts verified by the standalone inspector.
    pub(super) fn libraries(
        paths: &[PathBuf],
        json: bool,
    ) -> Result<Vec<Arc<zams_osdi::OsdiLibrary>>> {
        let requests = crate::compile::take_inspection_requests(paths)?;
        Self::load_libraries_with_diagnostics(&requests, &Default::default(), |_, _| {}, json)
    }

    pub(super) fn load_libraries(
        requests: &[LibraryRequest],
        cache: &crate::deck::ModelCache,
        on_load: impl Fn(&Path, &zams_osdi::OsdiLibrary),
    ) -> Result<Vec<Arc<zams_osdi::OsdiLibrary>>> {
        Self::load_libraries_with_diagnostics(requests, cache, on_load, true)
    }

    pub(super) fn load_libraries_with_diagnostics(
        requests: &[LibraryRequest],
        cache: &crate::deck::ModelCache,
        on_load: impl Fn(&Path, &zams_osdi::OsdiLibrary),
        structured: bool,
    ) -> Result<Vec<Arc<zams_osdi::OsdiLibrary>>> {
        use zams_osdi::OsdiLibrary;
        if requests.is_empty() {
            return Ok(Vec::new());
        }
        let mut loaded = cache.builder.lock().unwrap();
        let mut libraries = Vec::new();
        for request in requests {
            let path = &request.path;
            let library = if let Some(library) = loaded.library(path) {
                request.check(library)?;
                library.clone()
            } else {
                // Probe constructors and descriptor parsing in isolation. Recheck
                // the same content digest on the subsequent trusted load.
                let digest = match &request.expected {
                    Some(hash) => hash.clone(),
                    None => OsdiLibrary::file_sha256(path)?,
                };
                if !cfg!(test)
                    && !std::env::args_os()
                        .nth(1)
                        .is_some_and(|s| s == "__osdi-probe" || s == "__pdk-probe")
                {
                    zams_cli::pdk_install::probe_library_with_diagnostics(
                        path, &digest, structured,
                    )?;
                }
                // SAFETY: deck and PDK paths designate trusted native models.
                let library =
                    unsafe { OsdiLibrary::load_with_optional_sha256(path, Some(&digest)) }
                        .map_err(|e| {
                            let load = crate::native::load_error(path, e);
                            if structured {
                                Box::new(load) as Box<dyn std::error::Error>
                            } else {
                                load.message.into()
                            }
                        })?;
                on_load(path, &library);
                loaded.register_library(path, &library);
                library
            };
            if library
                .model_names()
                .any(|n| n.eq_ignore_ascii_case("bsim4va"))
            {
                return Err(format!("{}: legacy bsim4va is unsupported. Build bsim4_ecl.osdi with crates/zams-osdi/pdk/prepare_bsim4_ecl.py and load it with --osdi", path.display()).into());
            }
            libraries.push(library);
        }
        Ok(libraries)
    }

    pub(super) fn bind(
        self,
        deck: &mut SpiceDeck,
        libraries: &[Arc<zams_osdi::OsdiLibrary>],
    ) -> Result<()> {
        use zams_osdi::{OsdiError, ParamScope};
        let mut missing = BTreeMap::new();
        let mut cards = self.cards;
        // Spectre can enter through the native template without SPICE expansion.
        for (name, model) in &deck.models {
            if model.model_type == "bsimcmg_va" {
                cards.entry(name.clone()).or_insert_with(|| RoutedCard {
                    source: deck.model_origins.get(name).cloned(),
                    bounds: Env::new(),
                    requires_descriptor: false,
                });
            }
        }
        for (name, routed) in cards {
            let card = deck
                .models
                .get_mut(&name)
                .ok_or_else(|| format!("missing routed model {name}"))?;
            let origin = routed
                .source
                .map(|loc| format!("{loc}: "))
                .unwrap_or_default();
            let Some(lib) = libraries.iter().find(|lib| {
                lib.model_names()
                    .any(|n| n.eq_ignore_ascii_case(&card.model_type))
            }) else {
                // Only translated foundry levels require a descriptor here.
                // Direct cards can be native or await resolution after analyses
                // such as dcmatch have checked the selected bin.
                if !routed.requires_descriptor {
                    continue;
                }
                let error = format!(
                    "{origin}model {name} requires loaded OSDI descriptor {}",
                    card.model_type
                );
                let error = if card.model_type.eq_ignore_ascii_case("psp103va") {
                    format!("{error}, run `zams pdk install sg13g2`")
                } else {
                    error
                };
                missing.insert(name, error);
                continue;
            };
            let mut builder = lib.instance(&card.model_type)?;
            if card.model_type.eq_ignore_ascii_case("bsimcmg_va") {
                if (routed.requires_descriptor
                    || card.numeric.iter().any(|(k, _)| k == "type")
                        && lib.parameter_scope(&card.model_type, "type").is_none())
                    && lib.parameter_scope(&card.model_type, "devtype") == Some(ParamScope::Model)
                {
                    // Spice polarity is authoritative, even with a redundant selector.
                    card.numeric.retain(|(k, _)| k != "devtype");
                    for (key, value) in &mut card.numeric {
                        if key == "type" {
                            *key = "devtype".into();
                            *value = if *value < 0. { 0. } else { 1. };
                        }
                    }
                }
                let asap7 = zams_osdi::mos::asap7_model(&name);
                if asap7 {
                    let _ = writeln!(
                        std::io::stderr(),
                        "warning: {origin}ASAP7 (predictive, not silicon-correlated) {name}"
                    );
                }
                let version = card
                    .numeric
                    .iter()
                    .find(|(k, _)| k == "version")
                    .map(|(_, v)| v.to_string())
                    .or_else(|| {
                        card.strings
                            .iter()
                            .find(|(k, _)| k == "version")
                            .map(|(_, v)| v.clone())
                    });
                if let Some(version) = version {
                    if version == "107" && asap7 {
                        let mut omitted = Vec::new();
                        card.numeric.retain(|(key, value)| {
                            let legacy = matches!(
                                (key.as_str(), *value),
                                ("coremod" | "capmod", 0.) | ("nseg", 5.) | ("etaqm", 0.54)
                            );
                            if legacy && lib.parameter_scope(&card.model_type, key).is_none() {
                                omitted.push(format!("{key}={value}"));
                                return false;
                            }
                            true
                        });
                        if !omitted.is_empty() {
                            let _ = writeln!(std::io::stderr(), "warning: {origin}ASAP7 {name} version=107, descriptor lacks {}, omitted", omitted.join(", "));
                        }
                    }
                    let status = if lib.parameter_scope(&card.model_type, "version").is_none() {
                        "descriptor lacks version"
                    } else {
                        "descriptor accepts version"
                    };
                    let _ = writeln!(std::io::stderr(), "warning: {origin}model {name} BSIM-CMG card version={version}, {status}, equation version unverified");
                }
            }
            for (key, val) in routed.bounds {
                if !card.numeric.iter().any(|(k, _)| k == &key) {
                    card.numeric.push((key, val));
                }
            }
            // Query the same parameter table (including aliases) used by device
            // setup. Only an absent, known SPICE field is eligible for removal.
            let keep = |key: &str, result: std::result::Result<(), OsdiError>| -> Result<bool> {
                match result {
                    Ok(()) => Ok(true),
                    Err(OsdiError::UnknownParam(_))
                        if key == "minr" && card.model_type.eq_ignore_ascii_case("bsim4_ecl") =>
                    {
                        let _ = writeln!(
                            std::io::stderr(),
                            "warning: {origin}ignoring unrecognized BSIM4 minr as in ngspice"
                        );
                        Ok(false)
                    }
                    Err(OsdiError::UnknownParam(_)) if spice_metadata(key) => Ok(false),
                    Err(e) => Err(format!("{origin}model {name}, parameter {key}: {e}").into()),
                }
            };
            for (key, val) in std::mem::take(&mut card.numeric) {
                if keep(
                    &key,
                    builder.set_param_numeric(ParamScope::Model, &key, val),
                )? {
                    card.numeric.push((key, val));
                }
            }
            for (key, val) in std::mem::take(&mut card.strings) {
                if keep(
                    &key,
                    builder.set_string_param(ParamScope::Model, &key, &val),
                )? {
                    card.strings.push((key, val));
                }
            }
        }
        // Foundry libraries may declare several families while the circuit uses
        // only one. Match the native builder's lazy resolution of unused models.
        if !missing.is_empty() {
            for e in deck
                .elements()
                .iter()
                .filter(|e| matches!(e.kind, 'm' | 'n'))
            {
                if let Some(error) = missing.remove(&e.args[0]) {
                    return Err(error.into());
                }
            }
        }
        Ok(())
    }
}

fn spice_metadata(key: &str) -> bool {
    BIN_BOUNDS.contains(&key)
        || matches!(
            key,
            "level"
                | "version"
                | "vgs_max"
                | "vgd_max"
                | "vgb_max"
                | "vds_max"
                | "vbs_max"
                | "vbd_max"
                | "vgsr_max"
                | "vgdr_max"
                | "vgbr_max"
                | "vbsr_max"
                | "vbdr_max"
                | "vbe_max"
                | "vbc_max"
                | "vce_max"
                | "vsub_max"
                | "pd_max"
                | "ic_max"
                | "ib_max"
                | "te_max"
        )
}

fn model_value(expr: &str, env: &ScopedEnv, key: DrawKey) -> Result<String> {
    if statistical_expression(expr) || (!expr.starts_with(['\'', '"']) && dialect_expression(expr))
    {
        Ok(format!("{:e}", value(expr, env, key)?))
    } else {
        group_values(expr, env, key)
    }
}

// Keep statistical fields in reference and native models on the same named
// draw as the corresponding field in a routed model.
fn native_model(
    line: &SpiceLine,
    env: &ScopedEnv,
    key: DrawKey,
    mut local_tnom: Option<f64>,
) -> Result<String> {
    let (_, args) = split(&line.text);
    let (kind, params) = model_parts(args);
    if local_tnom.is_none() && !has_model_level(params) && !dialect_expression(params) {
        return group_values(&line.text, env, key);
    }
    let model = split(args).0;
    let mut text = format!(".model {model} {kind}");
    visit_model_params(params, |name, expr| {
        if name.eq_ignore_ascii_case("tnom") {
            local_tnom = None;
        }
        let expr = expr.join(" ");
        // The native reader permits arbitrary string-valued model fields.
        // LEVEL must resolve numerically even for a non-routed descriptor.
        let value = if name.eq_ignore_ascii_case("level") {
            model_level(model, &expr, env, key)?.to_string()
        } else {
            model_value(&expr, env, key.named(&name.to_ascii_lowercase()))?
        };
        write!(text, " {name}={value}")?;
        Ok(())
    })?;
    if let Some(tnom) = local_tnom {
        write!(text, " tnom={tnom:e}")?;
    }
    Ok(text)
}

// AC fields are independent draws. A scalar DC operand always retains its
// card key, including when a small-signal excitation follows it.
fn ac_values(fields: &[&str], env: &ScopedEnv, key: DrawKey) -> Result<(f64, f64)> {
    if fields.len() > 2 {
        return Err("expected AC magnitude and optional phase".into());
    }
    let field = |index, name, default| {
        fields
            .get(index)
            .map_or(Ok(default), |s: &&str| value(s, env, key.named(name)))
    };
    Ok((field(0, "ac_mag", 1.)?, field(1, "ac_phase", 0.)?))
}

fn scalar_ac_source(rhs: &str, env: &ScopedEnv, key: DrawKey) -> Result<Option<String>> {
    let fields = comma_fields(rhs)?;
    let Some(i) = fields.iter().position(|s| s.eq_ignore_ascii_case("ac")) else {
        return Ok(None);
    };
    let (before, ac) = fields.split_at(i);
    let after = &ac[1..];
    let (dc, ac) = if let Some(j) = after.iter().position(|s| s.eq_ignore_ascii_case("dc")) {
        if !before.is_empty() {
            return Ok(None);
        }
        (&after[j + 1..], &after[..j])
    } else {
        (before, after)
    };
    let bias = if dc.is_empty() {
        0.
    } else if let Ok(x) = value(&dc.join(" "), env, key) {
        x
    } else {
        return Ok(None);
    };
    // Leave extended waveform and grouped AC grammar to the native reader.
    Ok(ac_values(ac, env, key)
        .ok()
        .map(|(mag, phase)| format!("{bias:e} AC {mag:e} {phase:e}")))
}

// Return the byte offset just past the first complete group.
pub(super) fn group_end(s: &str) -> Option<usize> {
    let open = *s.as_bytes().first()?;
    match open {
        b'{' => {
            let mut depth = 1usize;
            for (i, c) in s.bytes().enumerate().skip(1) {
                match c {
                    b'{' => depth += 1,
                    b'}' if depth == 1 => return Some(i + 1),
                    b'}' => depth -= 1,
                    _ => (),
                }
            }
            None
        }
        b'\'' | b'"' => s[1..].bytes().position(|c| c == open).map(|i| i + 2),
        _ => None,
    }
}

// The renderer substitutes one group at a time. Evaluating a suffix like
// ^2 together with the group can change precedence for negative values.
pub(crate) fn grouped_operand(rhs: &str) -> bool {
    rhs.starts_with(['{', '\'']) && group_end(rhs) == Some(rhs.len())
}

// Substitute grouped SPICE values without treating model parentheses as an
// expression. Native models may also contain quoted identifiers or filenames.
fn group_values(s: &str, env: &ScopedEnv, seed: DrawKey) -> Result<String> {
    group_values_with(s, seed, |raw, key| value(raw, env, key))
}

fn group_values_with<'a>(
    mut s: &str,
    seed: DrawKey<'a>,
    eval: impl Fn(&str, DrawKey<'a>) -> Result<f64>,
) -> Result<String> {
    let mut text = String::new();
    let mut group_index = 0u64;
    while let Some(i) = s.find(['{', '\'', '"']) {
        text.push_str(&s[..i]);
        s = &s[i..];
        let open = s.as_bytes()[0];
        let end = group_end(s).ok_or("unclosed expression or string")?;
        let group = &s[..end];
        let seed = seed.indexed(group_index);
        group_index += 1;
        match open {
            b'{' => write!(text, "{:e}", eval(group, seed)?)?,
            b'\'' => match eval(group, seed) {
                Ok(x) => write!(text, "{x:e}")?,
                Err(e) if e.is::<crate::expr::ExpressionTooDeep>() => return Err(e),
                Err(_) => text.push_str(group),
            },
            _ => text.push_str(group),
        }
        s = &s[end..];
        // A closing quote also terminates a field, e.g. PWL ... 'VCC'500n.
        if open == b'\'' && s.starts_with(|c: char| c.is_ascii_digit()) {
            text.push(' ');
        }
    }
    text.push_str(s);
    Ok(text)
}

#[derive(Default)]
struct Expansion<'a> {
    hierarchy_warnings: Option<&'a std::sync::Mutex<BTreeSet<String>>>,
    parhier_global: Option<bool>,
    layout: Option<Box<BoundLayout>>,
    views: Option<Box<views::Resolver>>,
    control: Option<ControlSelection<'a>>,
    hb_spectrum: bool,
    dc_replaced: bool,
    sources: Sources,
    root_params: Option<Env>,
    list_bindings: Option<ListBindings>,
    scoped_saves: Vec<(String, String)>,
    current_multipliers: Env,
    winding_multipliers: Env,
    tran_noise: bool,
    initial: initial::Voltages,
    startup: Startup,
    dc_list: Option<DcList>,
    dc_origin: Option<SourceLine>,
    passives: passive::Models,
    model_resistor_offsets: BTreeMap<String, BTreeMap<String, f64>>,
    rf: crate::rf::Deck,
    statistics: Option<&'a Trial<'a>>,
    bound_statistics: BTreeSet<String>,
    bound_devices: BTreeMap<String, BTreeSet<String>>,
    spectre_hierarchy: Option<Replay<'a>>,
    reference: bool,
    // The native parser also consumes expanded reference decks, but needs
    // scalar passives and does not accept ngspice instance parameters.
    ngspice: bool,
    reference_instance: Option<(&'a str, &'a mut String)>,
    collecting_temperature: bool,
    explicit_temperature: bool,
    temperature: Option<f64>,
    grid_temperature: Option<(&'a TemperaturePlan, usize)>,
    selected_temperature: SelectedTemperature,
    deferred_temperature_error: Option<String>,
    router: ModelRouter,
    bins: bins::Bins,
    scale: Option<f64>,
    waves: Option<&'a crate::spectre::pwl::Files>,
    pending_network: Option<&'a crate::rc::Network>,
    pins: Option<crate::rc::PinBindings<'a>>,
    extra: Vec<crate::devices::LocatedExtra>,
    measures: Vec<Measure>,
    four: Vec<crate::four::Request>,
    soa: Vec<crate::soa::Monitor>,
    globals: BTreeSet<String>,
    serial: u64,
    seed: DrawKey<'a>,
    // Only X calls enter this path. Re-rendering a block after include or
    // function selection is still the same invocation.
    active: Vec<(*const (), String)>,
    inputs: BTreeSet<PathBuf>,
    includes: IncludeSites,
    include_cache: Rc<RefCell<IncludeCache>>,
    model_cache: Option<ModelCache>,
}

// Spectre must check these names in their original case before handing
// terminals to the case-insensitive SPICE hierarchy.
pub(super) fn is_spice_ground(name: &str) -> bool {
    name == "0" || name.eq_ignore_ascii_case("gnd")
}

// Only selected cards contribute. Ground aliases are already bound to node
// zero in every scope and never require a second expansion pass.
pub(super) fn global_nodes(lines: &[SpiceLine]) -> BTreeSet<String> {
    lines
        .iter()
        .filter_map(|line| {
            let (cmd, args) = split(&line.text);
            cmd.eq_ignore_ascii_case(".global").then_some(args)
        })
        .flat_map(str::split_whitespace)
        .filter(|n| !is_spice_ground(n))
        .map(str::to_ascii_lowercase)
        .collect()
}

// When a predicate is still unknown, no arm from here through the matching
// .endif is guaranteed to run. Consume the arm, then disable its body.
fn select_condition(
    conditions: &mut SpiceConditions,
    cmd: &str,
    predicate: impl FnOnce() -> Result<Option<f64>>,
) -> Result<Option<bool>> {
    let mut unresolved = false;
    let selected = conditions.select(cmd, || -> Result<f64> {
        Ok(predicate()?.unwrap_or_else(|| {
            unresolved = true;
            1.
        }))
    })?;
    if unresolved {
        conditions.select(".elseif", || -> Result<f64> { Ok(0.) })?;
        return Ok(None);
    }
    Ok(Some(selected))
}

// The compact and hierarchical SPICE readers have separate grammars.
// A scalar-only reader takes the temperature-corrected resistance, with
// Kelvin retained separately for the shooting noise sampler.
#[derive(Clone, Copy)]
enum ResistorSyntax {
    Scalar,
    Dtemp,
}

impl ResistorSyntax {
    fn hierarchy() -> Self {
        static SYNTAX: std::sync::LazyLock<ResistorSyntax> = std::sync::LazyLock::new(|| {
            let card = SpiceLine {
                text: "r1 x 0 1 dtemp=1".into(),
                source: None,
            };
            match parse_spice_lines(vec![card]) {
                Ok(_) => ResistorSyntax::Dtemp,
                Err(_) => ResistorSyntax::Scalar,
            }
        });
        *SYNTAX
    }

    fn emit(self, text: &mut String, offset: f64) -> std::fmt::Result {
        match self {
            Self::Dtemp => write!(text, " dtemp={offset:e}"),
            Self::Scalar => Ok(()),
        }
    }
}

impl<'a> Expansion<'a> {
    fn resistor_syntax(&self) -> ResistorSyntax {
        if self.reference {
            ResistorSyntax::Dtemp
        } else {
            ResistorSyntax::hierarchy()
        }
    }

    fn bind_spice_devices(
        &mut self,
        hierarchy: &crate::spectre::sampling::Hierarchy,
        deck: &SpiceDeck,
    ) -> Result<()> {
        let root = Block::read(&mut hierarchy.lines.iter(), None)?;
        let mut scope = Scope::point(deck.parameters.clone());
        if let Some(tnom) = deck.options.get("tnom") {
            scope.tnom = crate::expr::scalar(tnom)?;
        }
        // Native elaboration has already selected this point and any statistical
        // draws. Only expand the devices and observers omitted from its deck.
        let mut devices = Expansion {
            spectre_hierarchy: Some(Replay::new(hierarchy)),
            seed: self.seed,
            temperature: deck
                .options
                .get("temp")
                .map(|t| crate::expr::scalar(t))
                .transpose()?,
            globals: global_nodes(&hierarchy.lines),
            ..Default::default()
        };
        devices.render(&root, &[], scope, &mut Vec::new())?;
        self.initial = devices.initial;
        self.startup.capacitors = devices.startup.capacitors;
        self.extra.append(&mut devices.extra);
        self.rf
            .resistor_kelvin
            .append(&mut devices.rf.resistor_kelvin);
        self.measures.append(&mut devices.measures);
        self.soa.append(&mut devices.soa);
        self.current_multipliers
            .append(&mut devices.current_multipliers);
        self.winding_multipliers
            .append(&mut devices.winding_multipliers);
        Ok(())
    }

    fn select_line(
        &mut self,
        conditions: &mut SpiceConditions,
        cmd: &str,
        line: &SpiceLine,
        provisional: bool,
        predicate: impl FnOnce() -> Result<f64>,
    ) -> Result<Option<bool>> {
        select_condition(conditions, cmd, || match predicate() {
            Err(e) if provisional || self.collecting_temperature => {
                if !provisional {
                    self.deferred_temperature_error
                        .get_or_insert_with(|| located(line, e));
                }
                Ok(None)
            }
            result => result.map(Some),
        })
        .map_err(|e| located(line, e).into())
    }

    fn set_point_temperature(
        &mut self,
        root: &Block<'_>,
        coordinates: &Env,
        plan: &'a TemperaturePlan,
        row: usize,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<()> {
        self.grid_temperature = Some((plan, row));
        let selected = if let Some(&temp) = coordinates.get("temp") {
            SelectedTemperature {
                operating: Some(temp),
                temper: Some(temp),
                temp: Some(temp),
            }
        } else if plan.deferred {
            self.temperature_declarations(root, coordinates, inputs)?
        } else {
            self.temperature = None;
            return Ok(());
        };
        for (key, value) in [("temper", selected.temper), ("temp", selected.temp)] {
            if let Some(expected) = plan.bindings.get(&(row, key)) {
                expected.check(key, value)?;
            }
        }
        self.temperature = selected.operating;
        Ok(())
    }

    fn temperature_declarations(
        &self,
        root: &Block<'_>,
        coordinates: &Env,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<SelectedTemperature> {
        self.settled_declarations(root, coordinates, inputs, None)
    }

    fn settled_declarations(
        &self,
        root: &Block<'_>,
        coordinates: &Env,
        inputs: &mut BTreeSet<PathBuf>,
        list_bindings: Option<&mut ListBindings>,
    ) -> Result<SelectedTemperature> {
        // The solver has one operating temperature. Walk selected declarations
        // in instance order before evaluating any temperature-dependent devices.
        let swept = coordinates.get("temp").copied();
        let mut temperature = swept;
        let mut seen = BTreeSet::new();
        loop {
            let mut declarations = Expansion {
                collecting_temperature: true,
                include_cache: self.include_cache.clone(),
                list_bindings: list_bindings.as_ref().map(|_| ListBindings::default()),
                sources: self.sources.clone(),
                statistics: self.statistics,
                temperature,
                seed: self.seed,
                ..Default::default()
            };
            declarations.render(
                root,
                &[],
                Scope::point(coordinates.clone()),
                &mut Vec::new(),
            )?;
            inputs.append(&mut declarations.inputs);
            let selected = declarations.selected_temperature.operating;
            if swept.is_some() || temperature == selected {
                if let Some(bindings) = list_bindings {
                    *bindings = declarations.list_bindings.unwrap();
                } else if let Some(error) = declarations.deferred_temperature_error {
                    return Err(error.into());
                }
                return Ok(declarations.selected_temperature);
            }
            // A temperature-dependent guard can enable a different declaration
            // at the selected temperature. Require the same selection semantics
            // as the device pass, and diagnose circular temperature definitions.
            if !seen.insert(selected.map(f64::to_bits)) || seen.len() > 64 {
                return Err("conditional temperature declarations do not settle".into());
            }
            temperature = selected;
        }
    }

    fn finish_bins(&mut self, out: &mut Vec<SpiceLine>) -> Result<()> {
        // Selection and statistics validation are complete. Avoid retaining
        // their tables through bin selection and native hierarchy expansion.
        if let Some(cache) = Rc::get_mut(&mut self.include_cache) {
            *cache.get_mut() = IncludeCache::default();
        }
        self.globals.clear();
        self.bound_devices.clear();
        self.bound_statistics.clear();
        self.passives
            .finish(out, self.scale.unwrap_or(1.), self.ngspice)?;
        self.rf
            .resistor_nominals
            .append(&mut self.passives.resistor_nominals);
        for (name, noise) in std::mem::take(&mut self.passives.noise) {
            if let Some(model) = noise.resolve(
                self.scale.unwrap_or(1.),
                self.passives.resistor_offsets_per_side,
            )? {
                self.rf.resistor_noise.insert(name, model);
            }
        }
        for (extra, _) in &mut self.extra {
            if let Extra::Behavior {
                name,
                kind: crate::devices::BehaviorKind::Resistance { noise, .. },
                ..
            } = extra
            {
                *noise = self.rf.resistor_noise.remove(name);
            }
        }
        // Geometry binding supplies the resistance only after scale is final.
        if !self.model_resistor_offsets.is_empty() {
            let syntax = self.resistor_syntax();
            let mut scopes = vec![String::new()];
            for line in &mut *out {
                let (cmd, args) = split(&line.text);
                match cmd {
                    ".subckt" => scopes.push(split(args).0.to_owned()),
                    ".ends" => {
                        scopes.pop();
                    }
                    _ if cmd.starts_with('r') => {
                        if let Some(offset) = self
                            .model_resistor_offsets
                            .get(scopes.last().unwrap())
                            .and_then(|offsets| offsets.get(cmd))
                        {
                            syntax.emit(&mut line.text, *offset)?;
                        }
                    }
                    _ => (),
                }
            }
        }
        std::mem::take(&mut self.bins).render(
            out,
            self.scale.unwrap_or(1.),
            self.seed,
            self.reference,
            &mut self.router,
            self.model_cache.as_mut(),
        )?;
        if let Some(cache) = &mut self.model_cache {
            cache.reads.clear();
        }
        Ok(())
    }
    fn passive(
        &mut self,
        line: &SpiceLine,
        frames: &[Frame<'_, '_>],
        seed: DrawKey,
    ) -> Result<Option<String>> {
        let scope = frames.last().unwrap().scope;
        let (cmd, args) = split(&line.text);
        let cmd = lowercase(cmd);
        let env = &scope.env;
        let stepped = scope
            .path
            .is_empty()
            .then(|| self.sources.passive_value(&cmd))
            .flatten();
        let scalar = stepped.is_some()
            || args.contains('=')
            || dialect_expression(args)
            || behavioral_resistance(args)
            || cmd.starts_with('r') && scope.multiplier != 1.;
        let try_model = !cmd.starts_with('l') && frames.iter().any(|f| !f.declarations.is_empty());
        if !scalar && !try_model {
            return Ok(Some(line.text.clone()));
        }
        let (mut fields, rhs) = passive_fields(&cmd, args)?;
        let ic = rhs
            .as_deref()
            .map(|rhs| initial::inline_value(rhs, scope, seed))
            .transpose()
            .map_err(|e| format!("{cmd}: invalid ic value: {e}"))?;
        if let Some(volts) = ic.filter(|_| cmd.starts_with('c') && !self.ngspice) {
            self.startup.capacitors.insert(scope.name(&cmd), volts);
        }
        let pin_count = if fields.first().is_some_and(|s| s.starts_with('(')) {
            1
        } else {
            2
        };
        // DTEMP affects only the device law. Model and instance expressions
        // (including references to temper) keep their original lexical scopes.
        let ambient = lookup(&frames[0].scope.env, "temper")?;
        let dtemp = if cmd.starts_with(['r', 'c']) {
            take_passive_parameter(&mut fields, &["dtemp"])?
                .map(|s| scope.value(&s, seed.named("dtemp")))
                .transpose()?
        } else {
            None
        };
        let dtemp = if cmd.starts_with('r') {
            match (dtemp, take_passive_parameter(&mut fields, &["temp"])?) {
                (Some(_), Some(_)) => {
                    return Err(format!("{cmd}: specify only one of temp and dtemp").into())
                }
                (None, Some(expr)) => Some(scope.value(&expr, seed.named("temp"))? - ambient),
                (other, None) => other,
            }
        } else {
            dtemp
        };
        let temp = match dtemp {
            Some(offset) => check_temperature(ambient + offset)?,
            None => ambient,
        };
        let offset = dtemp.unwrap_or_default();
        if cmd.starts_with('r') && offset != 0. {
            self.rf
                .resistor_kelvin
                .insert(scope.name(&cmd), temp + 273.15);
        }
        let mut modeled_law = None;
        if try_model {
            let mut binding = Cow::Borrowed(frames);
            let mut local;
            if dtemp.is_some() {
                // The passive binder reads ambient from the first frame and
                // looks up declarations from the innermost frame outwards.
                local = Scope::default();
                local.env.insert("temper".into(), temp);
                binding.to_mut().insert(
                    0,
                    Frame {
                        scope: &local,
                        ..frames[0]
                    },
                );
            }
            let declaration;
            let declarations;
            if cmd.starts_with('c') {
                if let Some((index, name, line)) =
                    capacitor::instance_override(&mut fields, pin_count, &binding, seed)?
                {
                    declaration = line;
                    declarations = BTreeMap::from([(name, &declaration)]);
                    binding.to_mut()[index].declarations = &declarations;
                }
            }
            match self
                .passives
                .bind(line, &fields, &binding, self.seed, seed, ic)?
            {
                Some(passive::Binding::Resistance { law, factor }) => {
                    modeled_law = Some((law, factor))
                }
                None => (),
                Some(passive::Binding::Geometry(text)) => {
                    if stepped.is_some() {
                        return Err(format!("cannot .step geometry-derived value of {cmd}").into());
                    }
                    if cmd.starts_with('r') && offset != 0. {
                        self.model_resistor_offsets
                            .entry(scope.definition.clone())
                            .or_default()
                            .insert(cmd.to_string(), offset);
                    }
                    return Ok(Some(text));
                }
            }
        }
        if !scalar {
            return Ok(Some(line.text.clone()));
        }
        let (pins, tail) = fields
            .split_at_checked(pin_count)
            .ok_or("missing passive terminals")?;
        if tail
            .first()
            .is_some_and(|s| s.eq_ignore_ascii_case("table"))
        {
            let mut text = format!("{cmd} {}", scope.group_values(&fields.join(" "), seed)?);
            if let Some(value) = ic.filter(|_| self.ngspice) {
                write!(text, " ic={value:e}")?;
            }
            return Ok(Some(text));
        }
        let kind = &cmd[..1];
        let mut charge = false;
        let from_model = modeled_law.is_some();
        let (nominal, factor, m, tc1, tc2) = if let Some((law, factor)) = modeled_law {
            (law, factor, 1., 0., 0.)
        } else {
            let (pos, fields) = split_assignments(tail);
            let mut params = assignments(fields, cmd.starts_with(['c', 'l']))?;
            charge = kind == "c" && params.contains_key("q");
            let nominal = match (params.remove(if charge { "q" } else { kind }), pos) {
                (Some(expr), []) => expr,
                (None, [_, ..]) => pos.join(" "),
                _ => return Err(format!("expected one {kind} value on {cmd}").into()),
            };
            let number = |expr: &str, key: &str| scope.value(expr, seed.named(key));
            let mut coefficient = |key| params.remove(key).map_or(Ok(0.), |s| number(&s, key));
            let tc1 = coefficient("tc1")?;
            let tc2 = coefficient("tc2")?;
            let m = params.remove("m").map_or(Ok(1.), |s| number(&s, "m"))?;
            if !m.is_finite() || m <= 0. {
                return Err(format!("{cmd}: m must be finite and positive").into());
            }
            if let Some(key) = params.keys().next() {
                return Err(format!(
                    "unsupported {cmd} parameter {key}{}",
                    if key.starts_with('$') {
                        "; use .dspf_include for DSPF"
                    } else {
                        ""
                    }
                )
                .into());
            }
            let delta = temp - scope.tnom;
            let factor = 1. + delta * (tc1 + delta * tc2);
            if !factor.is_finite() || factor <= 0. {
                return Err(format!(
                    "{cmd}: TC1/TC2 temperature factor must be finite and positive"
                )
                .into());
            }
            (nominal, factor, m, tc1, tc2)
        };
        let terminals = || -> Result<[String; 2]> {
            terminal_fields(&pins.join(" "))
                .map(|s| scope.node(s, &self.globals))
                .collect::<Vec<_>>()
                .try_into()
                .map_err(|_| format!("expected two terminals on {cmd}").into())
        };
        let nominal = stepped.unwrap_or(&nominal);
        if charge || (kind != "r" && behavioral_resistance(nominal)) {
            if self.reference {
                return Ok(Some(line.text.clone()));
            }
            if ic.is_some() {
                return Err(format!("unsupported ic on behavioral {cmd}").into());
            }
            let [p, n] = terminals()?;
            let name = scope.name(&cmd);
            let law = functions::live_powers(nominal)?;
            let mut law = scope.expressions.parse(&law, seed.named(kind))?;
            law.bind(&mut |term| match term {
                Expr::Name(key) => Ok(Expr::Number(lookup(env, key)?)),
                _ => Ok(scope.behavior_probe(term, &self.globals)),
            })?;
            // C and L specify differential coefficients. Only Q belongs
            // inside the derivative. The KVL branch also resolves i(Lself).
            let ddt = |arg| Expr::Call("ddt".into(), vec![arg]);
            let product = |a, b| Expr::Op("*".into(), Box::new(a), Box::new(b));
            let voltage = kind == "l";
            let mut expr = if charge {
                ddt(law)
            } else {
                let state = if voltage {
                    Expr::Current(name.clone())
                } else {
                    Expr::Voltage(p.clone(), n.clone())
                };
                product(law, ddt(state))
            };
            let scale = if voltage { factor / m } else { factor * m };
            if scale != 1. {
                expr = product(Expr::Number(scale), expr);
            }
            let mut extra = Extra::Behavior {
                name,
                p,
                n,
                expr,
                td: None,
                kind: if voltage {
                    crate::devices::BehaviorKind::Voltage
                } else {
                    crate::devices::BehaviorKind::Current
                },
            };
            if scope.multiplier != 1. {
                extra.apply_multiplicity(scope.multiplier)?;
            }
            self.extra.push((extra, line.source.clone()));
            return Ok(None);
        }
        if kind == "r" && behavioral_resistance(nominal) {
            let law = functions::live_powers(nominal)?;
            let mut resistance = scope.expressions.parse(&law, seed.named(kind))?;
            if self.reference {
                // ngspice's behavioral R ignores the subcircuit TNOM. Apply
                // the scoped correction once, keeping the live resistance law.
                if !self.ngspice || (!from_model && tc1 == 0. && tc2 == 0.) {
                    return Ok(Some(line.text.clone()));
                }
                resistance.bind(&mut |e| match e {
                    Expr::Name(k) => Ok(Expr::Number(lookup(env, k)?)),
                    _ => Ok(e.clone()),
                })?;
                let law = reference_law(&resistance)?;
                return Ok(Some(format!(
                    "{cmd} {} R={{{law}*{:e}}}",
                    pins.join(" "),
                    factor / m
                )));
            }
            let [p, n] = terminals()?;
            let mut has_current = false;
            resistance.bind(&mut |e| match e {
                Expr::Voltage(..) | Expr::Current(_) => {
                    has_current |= matches!(e, Expr::Current(_));
                    Ok(scope.behavior_probe(e, &self.globals))
                }
                Expr::Name(k) => Ok(Expr::Number(lookup(env, k)?)),
                _ => unreachable!(),
            })?;
            // Only the circuit builder can resolve forward and hierarchical
            // branch references. Keep them intact until lookup_branch runs.
            if !has_current {
                fold_resistance_zeros(&mut resistance);
            }
            let factor = factor / m / scope.multiplier;
            // A linear extra uses ambient temperature for thermal noise.
            if dtemp.is_none()
                && resistance.independent(false)
                && !self.passives.noise.contains_key(&scope.name(&cmd))
            {
                let r = resistance.value(&[], 0.) * factor;
                if exact_linear_resistance(r) {
                    self.extra.push((
                        Extra::Resistor(scope.name(&cmd), [p, n], r),
                        line.source.clone(),
                    ));
                    return Ok(None);
                }
            }
            if factor != 1. {
                resistance = Expr::Op(
                    "*".into(),
                    Box::new(resistance),
                    Box::new(Expr::Number(factor)),
                );
            }
            let mut extra = Extra::Behavior {
                name: scope.name(&cmd),
                p,
                n,
                kind: crate::devices::BehaviorKind::Resistance {
                    noise: None,
                    kelvin: temp + 273.15,
                },
                expr: resistance,
                td: None,
            };
            if scope.multiplier != 1. {
                extra.apply_multiplicity(scope.multiplier)?;
            }
            self.extra.push((extra, line.source.clone()));
            return Ok(None);
        }
        // Reduce local parallel copies to the effective value. A SPICE L
        // card's IC is the initial current of the resulting branch.
        let x = scope.value(nominal, seed.named(kind))?;
        if kind == "r" && (m != 1. || factor != 1. || scope.multiplier != 1.) {
            self.rf
                .resistor_nominals
                .insert(scope.name(&cmd), (x, factor / m / scope.multiplier));
        }
        if kind == "l" && m != 1. {
            if self.ngspice {
                let mut text = format!("{cmd} {} {:e} m={m:e}", pins.join(" "), x * factor);
                if let Some(value) = ic {
                    write!(text, " ic={value:e}")?;
                }
                return Ok(Some(text));
            }
            self.winding_multipliers.insert(scope.name(&cmd), m);
        }
        let x = if kind == "c" { x * m } else { x / m };
        if self.ngspice && kind == "r" && (tc1 != 0. || tc2 != 0.) {
            // Keep the nominal value and let ngspice apply the coefficients.
            // With global TNOM, DTEMP restores the local (TEMP - TNOM).
            let mut text = format!("{cmd} {} {x:e} tc1={tc1:e} tc2={tc2:e}", pins.join(" "));
            let offset = frames[0].scope.tnom - scope.tnom + dtemp.unwrap_or(0.);
            if offset != 0. {
                write!(text, " dtemp={offset:e}")?;
            }
            return Ok(Some(text));
        }
        let x = x * factor;
        if kind == "r" && self.spectre_hierarchy.is_some() {
            // Mixed-language R= cards are absent from the native deck. Keep
            // parameter-only expressions on the solver's linear resistor stamp.
            self.extra.push((
                Extra::Resistor(scope.name(&cmd), terminals()?, x / scope.multiplier),
                line.source.clone(),
            ));
            return Ok(None);
        }
        let mut text = format!("{cmd} {} {x:e}", pins.join(" "));
        if kind == "r" && offset != 0. {
            self.resistor_syntax().emit(&mut text, offset)?;
        }
        if let Some(value) = ic.filter(|_| kind == "l" || self.ngspice) {
            write!(text, " ic={value:e}")?;
        }
        Ok(Some(text))
    }
    fn soa(
        &mut self,
        args: &str,
        scope: &Scope,
        assertion: bool,
        origin: Option<&SourceLine>,
    ) -> Result<()> {
        let fields = tokens(args)?;
        let (probe, limit, kind) = match fields.as_slice() {
            [probe, limit] => (*probe, *limit, "limit"),
            [probe, key, "=", limit]
                if assertion && matches!(key.to_ascii_lowercase().as_str(), "min" | "max") =>
            {
                (*probe, *limit, *key)
            }
            [probe, key, "=", limit] if key.eq_ignore_ascii_case("limit") => {
                (*probe, *limit, "limit")
            }
            _ if assertion => {
                return Err("expected .assert PROBE LIMIT, max=LIMIT or min=LIMIT".into())
            }
            _ => return Err("expected .soa PROBE LIMIT or .soa PROBE limit=LIMIT".into()),
        };
        let mut labels = vec![];
        for term in probe.split('*') {
            let signal = crate::probe_core::Signal::parse(
                &term.to_ascii_lowercase(),
                "tran",
                &|n| scope.probe_node(n, &self.globals),
                &|b| scope.path_to(b),
            )?;
            if let Some(layout) = self.layout.as_mut().filter(|layout| layout.fold) {
                layout.outputs.signal(&signal.label(), str::to_owned);
            }
            labels.push(signal.label());
        }
        let mut monitor = crate::soa::Monitor::card(
            labels.join("*"),
            scope.value(limit, self.seed.named(&scope.path).named(args))?,
            assertion,
            kind,
        )?;
        monitor.origin = origin.cloned();
        self.soa.push(monitor);
        Ok(())
    }
    fn four(&mut self, a: &str, scope: &Scope, origin: Option<&SourceLine>) -> Result<()> {
        let fields = tokens(a)?;
        let (frequency, probes) = fields
            .split_first()
            .ok_or("expected .four FREQ PROBE ...")?;
        if probes.is_empty() {
            return Err("missing .four probe".into());
        }
        let hz = scope.value(frequency, self.seed.named(&scope.path).named(a))?;
        for probe in probes {
            if let Some(layout) = &mut self.layout {
                layout
                    .outputs
                    .signal(probe, |n| scope.probe_node(n, &self.globals));
            }
            let mut request = crate::four::Request::new(
                hz,
                probe,
                |n| scope.probe_node(n, &self.globals),
                |b| scope.path_to(&b.to_ascii_lowercase()),
            )?;
            request.origin = origin.cloned();
            self.four.push(request);
        }
        Ok(())
    }
    fn set_dc_list(&mut self, source: &str, fields: &str, scope: &Scope) -> Result<()> {
        if self.dc_list.is_some() {
            return Err("multiple .dc analysis cards".into());
        }
        let fields = tokens(fields)?;
        crate::limits::points(".dc list", fields.len())?;
        if fields.is_empty() {
            return Err("expected at least one .dc list value".into());
        }
        let key = self.seed.named(&scope.name(".dc"));
        let values = fields
            .iter()
            .enumerate()
            .map(|(i, field)| scope.value(field, key.indexed(i as u64)))
            .collect::<Result<_>>()?;
        self.dc_list = Some(DcList {
            source: scope.path_to(&source.to_ascii_lowercase()),
            values,
        });
        Ok(())
    }
    fn measure(
        &mut self,
        args: &str,
        scope: &Scope,
        number: crate::expr::NumberParser,
        origin: Option<&SourceLine>,
    ) -> Result<()> {
        // Like a behavioral voltage source, PAR samples the expression
        // before reduction, including both operands of a crossing search.
        let expanded;
        let args = if args
            .as_bytes()
            .windows(4)
            .any(|p| p.eq_ignore_ascii_case(b"par("))
        {
            let mut words = tokens(args)?
                .into_iter()
                .map(str::to_owned)
                .collect::<Vec<_>>();
            for (i, word) in words.iter_mut().enumerate().skip(3) {
                let Some((fun, body)) = word.strip_suffix(')').and_then(|s| s.split_once('('))
                else {
                    continue;
                };
                if !fun.eq_ignore_ascii_case("par") {
                    continue;
                }
                let mut expr = Expr::parse_with_numbers(body.trim(), None, number)?;
                expr.bind(&mut |term| match term {
                    Expr::Name(key) => Ok(Expr::Number(lookup(&scope.env, key)?)),
                    _ => Ok(scope.behavior_probe(term, &self.globals)),
                })?;
                let local = format!("__meas_par_{}_{}", self.measures.len(), i);
                self.extra.push((
                    Extra::Behavior {
                        name: scope.name(&format!("b{local}")),
                        p: scope.probe_node(&local, &self.globals),
                        n: "0".into(),
                        kind: crate::devices::BehaviorKind::Measurement,
                        expr,
                        td: None,
                    },
                    None,
                ));
                *word = format!("v({local})");
            }
            expanded = words.join(" ");
            expanded.as_str()
        } else {
            args
        };
        let measures = &self.measures;
        let mut m = Measure::parse_with_roles(
            args,
            |s| scope.probe_node(s, &self.globals),
            |s| scope.path_to(&s.to_ascii_lowercase()),
            |analysis, name| {
                let key = self
                    .seed
                    .named(&scope.path)
                    .named("meas")
                    .named(analysis)
                    .named(name);
                let analysis = analysis.to_owned();
                move |clause, role, s| {
                    let seed = key.named(clause).named(role);
                    // Leave prior readings for the reporting pass, even when
                    // the whole PARAM expression could otherwise be folded.
                    let expr =
                        Expr::parse_with_numbers(&functions::powers(s)?, Some(seed), number)?;
                    eval_constant(expr, s, &mut |k| {
                        if role == "param"
                            && measures
                                .iter()
                                .any(|m| m.analysis == analysis && m.name == scope.name(k))
                        {
                            return Err("measurement requires runtime evaluation".into());
                        }
                        lookup(&scope.env, k)
                    })
                }
            },
        )?;
        m.origin = origin.cloned();
        m.name = scope.name(&m.name);
        if self
            .measures
            .iter()
            .any(|p| p.name == m.name && p.analysis == m.analysis)
        {
            return Err(format!("duplicate measurement {}", m.name).into());
        }
        self.measures.push(m);
        Ok(())
    }
    // A guarded .alter can depend on declarations in the selected base.
    // Discover its winning definitions in a scratch point. Only the definitions
    // and their origins survive, never guard caches, inputs or control state.
    fn discover_alter(
        &self,
        block: &Block<'_>,
        coordinates: &Env,
        defaults: &Parameters,
        files: bool,
        selection: &Selection,
    ) -> Result<Parameters> {
        let mut scratch = Expansion {
            seed: self.seed,
            sources: self.sources.clone(),
            include_cache: self.include_cache.clone(),
            collecting_temperature: true,
            ..Default::default()
        };
        let mut scope = Scope::point(coordinates.clone());
        scope.reset_to_overrides();
        let mut params = defaults.clone();
        let mut selected = files.then(IncludeSites::new);
        let mut state = Selection {
            statistics: selection.statistics,
            grid: selection.grid.clone(),
            discovering_alter: true,
            ..Default::default()
        };
        state
            .functions
            .hoist(block.changes.iter().copied(), &BTreeSet::new())?;
        state.alter_functions = state.functions.names();
        scratch.expand_includes(
            &block.lines,
            &mut scope,
            &mut params,
            selected.as_mut(),
            &block.alter_params,
            &mut state,
        )?;
        state.alter_functions.clear();
        let (_, names) = scratch.expand_includes(
            &block.changes,
            &mut scope,
            &mut params,
            selected.as_mut(),
            &block.cli_params,
            &mut state,
        )?;
        params.retain(|name| {
            names.contains(name)
                && !state
                    .grid
                    .as_ref()
                    .is_some_and(|grid| grid.params.contains(name))
        });
        Ok(params)
    }

    fn expand_sections(
        &mut self,
        block: &Block<'_>,
        scope: &mut Scope,
        params: &mut Parameters,
        mut selected: Option<&mut IncludeSites>,
        state: &mut Selection,
    ) -> Result<[Vec<SpiceLine>; 2]> {
        // Grid and temperature selection can run before a point owns a cache.
        if let Some(paths) = block.sourcepath {
            if !paths.is_empty() && self.include_cache.borrow().syntax.sourcepath.is_empty() {
                self.include_cache.borrow_mut().syntax.sourcepath = paths.clone();
            }
        }
        let mut protected = Cow::Borrowed(&block.alter_params);
        if block.changes.iter().any(|line| {
            let cmd = split(&line.text).0;
            cmd.eq_ignore_ascii_case(".param") || crate::cards::is_include(cmd)
        }) {
            let overrides =
                self.discover_alter(block, &scope.overrides, params, selected.is_some(), state)?;
            protected.to_mut().extend(overrides.defs.keys().cloned());
            scope.declare(params, overrides);
        }
        // Both direct and selected replacements are visible from the first
        // base guard. Replay the alternate cards last for ordinary edits.
        state
            .functions
            .hoist(block.changes.iter().copied(), &BTreeSet::new())?;
        state.alter_functions = state.functions.names();
        let base = self
            .expand_includes(
                &block.lines,
                scope,
                params,
                selected.as_deref_mut(),
                &protected,
                state,
            )?
            .0;
        state.alter_functions.clear();
        let changes = self
            .expand_includes(
                &block.changes,
                scope,
                params,
                selected,
                &block.cli_params,
                state,
            )?
            .0;
        let mut sections = [base, changes];
        if let Some(grid) = state
            .grid
            .as_mut()
            .filter(|grid| !grid.functions.is_empty())
        {
            // Expansion would otherwise erase the dependency on a guarded
            // function before the grid can inspect a parameter or .temp list.
            for (key, rhs) in &params.defs {
                if state
                    .functions
                    .check_grid_calls(rhs, &grid.functions)
                    .is_err()
                {
                    grid.params.insert(key.clone());
                }
            }
            for line in sections.iter().flatten() {
                let (cmd, args) = split(&line.text);
                if cmd.eq_ignore_ascii_case(".temp") && !scalar_temperature(args, self.seed)? {
                    state
                        .functions
                        .check_grid_calls(args, &grid.functions)
                        .map_err(|e| located(line, format!(".temp: {e}")))?;
                }
            }
        }
        if !state.functions.is_empty() {
            state.functions.validate()?;
            state.functions.parameters(params)?;
            for lines in &mut sections {
                state.functions.lines(lines)?;
            }
        }
        Ok(sections)
    }

    fn load_include(&mut self, line: &SpiceLine) -> Result<Rc<ParsedInclude>> {
        let mut cache = self.include_cache.borrow_mut();
        let Some(replay) = &mut self.spectre_hierarchy else {
            return cache.load(line);
        };
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let key = (origin.file.clone(), line.text.clone(), false);
        if let Some(file) = cache.directives.get(&key) {
            return Ok(file.clone());
        }
        let mut cards = Cards::default();
        cards.lines = replay
            .include(split(&line.text).1.parse()?, &mut cards.inputs)
            .map_err(|e| located(line, e))?;
        let file = cache.parsed(cards)?;
        cache.directives.insert(key, file.clone());
        Ok(file)
    }

    // Includes introduce declarations into the caller. Carry their parameter
    // values into subsequent predicates and keep subcircuit bodies lexical.
    // Return the names shadowed during selection for replay in the caller.
    // With no selection set, only discover sources visible without file I/O.
    fn expand_includes(
        &mut self,
        lines: &[&SpiceLine],
        scope: &mut Scope,
        params: &mut Parameters,
        mut selected: Option<&mut IncludeSites>,
        protected: &BTreeSet<String>,
        state: &mut Selection,
    ) -> Result<(Vec<SpiceLine>, BTreeSet<String>)> {
        let parameters = |mut declarations: Parameters| {
            if !protected.is_empty() {
                declarations.retain(|name| !protected.contains(name));
            }
            declarations
        };
        // A later unconditional include has the same forward visibility as
        // an inline .param in Block::read. Keep the file for source-order
        // replay, but never open a guarded include or enter another cell.
        let mut files = BTreeMap::new();
        let mut forward = Parameters::default();
        let mut nested = 0usize;
        let mut saw_guard = false;
        for (index, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".subckt") {
                saw_guard |= nested == 0 && cmd.eq_ignore_ascii_case(".if");
                nested += 1;
            } else if cmd.eq_ignore_ascii_case(".endif") || cmd.eq_ignore_ascii_case(".ends") {
                nested = nested.saturating_sub(1);
            } else if nested == 0 && cmd.eq_ignore_ascii_case(".func") {
                state.functions.declare(line, &state.alter_functions)?;
            } else if selected.is_some() && saw_guard && nested == 0 {
                if crate::cards::is_include(cmd) {
                    let file = self.load_include(line)?;
                    state
                        .functions
                        .hoist(file.lines.iter(), &state.alter_functions)?;
                    forward.extend(file.params.clone());
                    files.insert(index, file);
                } else if !files.is_empty() && cmd.eq_ignore_ascii_case(".param") {
                    forward.extend(Parameters::parse(args, line)?);
                }
            }
        }
        scope.declare(params, parameters(forward));
        let mut out = Vec::new();
        let mut conditions = SpiceConditions::default();
        let seed = self.seed;
        let mut depth = 0usize;
        let mut guard_depth = 0usize;
        let mut unresolved_depth = None;
        let mut shadowed = BTreeSet::new();
        for (index, &line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            let cmd = cmd.to_ascii_lowercase();
            if cmd == ".subckt" {
                depth += 1;
            }
            if depth != 0 {
                out.push(line.clone());
                if cmd == ".ends" {
                    depth -= 1;
                }
                continue;
            }
            match cmd.as_str() {
                ".if" => guard_depth += 1,
                ".endif" => {
                    if unresolved_depth == Some(guard_depth) {
                        unresolved_depth = None;
                    }
                    guard_depth = guard_depth.saturating_sub(1);
                }
                _ => {}
            }
            let active =
                self.select_line(&mut conditions, &cmd, line, selected.is_none(), || {
                    state.predicate(args, params, scope, seed)
                })?;
            if active.is_none() {
                unresolved_depth = Some(guard_depth);
            }
            if active != Some(true) {
                if let (Some(grid), Some(_)) = (&mut state.grid, unresolved_depth) {
                    match cmd.as_str() {
                        ".func" => {
                            if let Some((name, _)) = args.split_once('(') {
                                let name = name.trim().to_ascii_lowercase();
                                if !state.alter_functions.contains(&name) {
                                    grid.functions.insert(name);
                                }
                            }
                        }
                        ".param" => {
                            let declarations = parameters(Parameters::parse(args, line)?);
                            shadowed.extend(declarations.defs.keys().cloned());
                            grid.params.extend(declarations.defs.into_keys());
                        }
                        cmd if crate::cards::is_include(cmd) => {
                            // Don't open an undecided file. Any visible default
                            // could be replaced, including via nested includes.
                            // Later unconditional declarations clear these marks.
                            grid.functions.extend(
                                state
                                    .functions
                                    .names()
                                    .difference(&state.alter_functions)
                                    .cloned(),
                            );
                            for name in params.defs.keys().filter(|k| !protected.contains(*k)) {
                                shadowed.insert(name.clone());
                                grid.params.insert(name.clone());
                            }
                        }
                        _ => continue,
                    }
                    // Invalidate aliases cached by earlier predicates.
                    scope.reset_to_overrides();
                }
                continue;
            }
            if cmd == ".func" {
                if let Some(grid) = &mut state.grid {
                    if let Some((name, _)) = args.split_once('(') {
                        grid.functions.remove(&name.trim().to_ascii_lowercase());
                    }
                }
                state.functions.declare(line, &state.alter_functions)?;
                // A function can change any transitive guard dependency.
                for name in params.defs.keys() {
                    if !scope.overrides.contains_key(name) {
                        scope.env.hide(name);
                    }
                }
                continue;
            }
            if cmd == ".control" {
                state.control.replay(line)?;
                if self.control.is_some() && line.text == crate::cards::RUN && scope.path.is_empty()
                {
                    out.push(line.clone());
                }
                continue;
            }
            if !crate::cards::is_include(&cmd) {
                // Deferred files are replayed for each temperature. Keep
                // their devices and guards, but do not restore the old sweep.
                if self.dc_replaced
                    && cmd == ".dc"
                    && scope.path.is_empty()
                    && !self.includes.is_empty()
                {
                    continue;
                }
                self.sources.bind_selected(&cmd, scope);
                if cmd == ".param" {
                    // Block::read already hoisted the final unconditional values.
                    // Only replay names shadowed by selected declarations.
                    if guard_depth > 0 || !shadowed.is_empty() {
                        let mut declarations = parameters(Parameters::parse(args, line)?);
                        if guard_depth > 0 {
                            shadowed.extend(declarations.defs.keys().cloned());
                        } else {
                            declarations.retain(|name| shadowed.contains(name));
                        }
                        if let Some(grid) = &mut state.grid {
                            grid.params.retain(|k| !declarations.defs.contains_key(k));
                        }
                        scope.declare(params, declarations);
                    }
                } else {
                    if let Some(temp) = operating_temperature(&cmd, args)
                        .map_err(|e| located(line, e))?
                        .filter(|_| cmd == ".temp" || !state.explicit_temperature)
                    {
                        state.explicit_temperature |= cmd == ".temp";
                        let mut temperatures = Defs::from([("temper".into(), temp)]);
                        if cmd == ".temp"
                            && scope.path.is_empty()
                            && !params.defs.contains_key("temp")
                        {
                            temperatures.insert("temp".into(), "temper".into());
                        }
                        scope.declare(params, parameters(Parameters::at(temperatures, line)));
                    }
                    out.push(line.clone());
                }
                continue;
            }
            let Some(selected) = selected.as_deref_mut() else {
                continue;
            };
            let loc = line.source.as_ref().ok_or("missing include origin")?;
            let key = (loc.file.clone(), loc.line);
            if self.includes.iter().any(|(site, _)| site == &key) {
                let message = conditional_cycle(&self.includes, &key)
                    .unwrap_or_else(|| "cyclic conditional include".into());
                return Err(format!("{loc}: {message}").into());
            }
            let file = if let Some(loaded) = files.remove(&index) {
                loaded
            } else {
                match self.load_include(line) {
                    // The effective override may disable this guard. Report
                    // file errors only if the replay really selects the site.
                    Err(_) if state.discovering_alter => continue,
                    result => result?,
                }
            };
            selected.push((key.clone(), file.clone()));
            self.includes.push((key, file.clone()));
            self.inputs.extend(file.inputs.iter().cloned());
            let defaults = parameters(file.params.clone());
            shadowed.extend(defaults.defs.keys().cloned());
            if let Some(grid) = &mut state.grid {
                grid.params.retain(|k| !defaults.defs.contains_key(k));
            }
            scope.declare(params, defaults);
            if file.used_random_draw {
                self.model_cache = None;
            }
            // A pure parameter library has already been replayed by declare.
            if !file.parameters_only {
                let lines: Vec<_> = file.lines.iter().collect();
                let (cards, nested) =
                    self.expand_includes(&lines, scope, params, Some(selected), protected, state)?;
                out.extend(cards);
                shadowed.extend(nested);
            }
            self.includes.pop();
        }
        conditions.finish()?;
        Ok((out, shadowed))
    }

    fn render_point(
        &mut self,
        root: &Block<'_>,
        coordinates: &Env,
        network: Option<&'a crate::rc::Network>,
        preserve_transient_names: bool,
        out: &mut Vec<SpiceLine>,
    ) -> Result<()> {
        self.model_cache =
            (!self.reference && !self.collecting_temperature && self.statistics.is_none())
                .then(ModelCache::default);
        let scope = || Scope::point(coordinates.clone());
        self.pending_network = network;
        self.render(root, &[], scope(), out)?;
        // A conditional or deferred include may supply the transient analysis.
        if preserve_transient_names
            && out.iter().any(|line| {
                let cmd = split(&line.text).0;
                cmd.eq_ignore_ascii_case(".tran") || cmd.eq_ignore_ascii_case("tran")
            })
        {
            self.model_cache = None;
        }
        if self.reference && self.pins.is_none() && self.initial.is_empty() {
            return Ok(());
        }
        // A later sibling or deferred include can declare a global after
        // a private port was allocated.
        let globals = global_nodes(out);
        if let Some(node) = self.router.folded_thermal.intersection(&globals).next() {
            return Err(format!("VBIC thermal node {node} is global").into());
        }
        let rebind_pins = self
            .pins
            .as_ref()
            .is_some_and(|pins| pins.needs_global_replay(&globals));
        let scoped = !self.extra.is_empty()
            || self.rf.xf.is_some()
            || self.rf.pz.is_some()
            || !self.rf.ports.is_empty()
            || !self.rf.nports.is_empty()
            || !self.rf.lines.is_empty()
            || !self.measures.is_empty()
            || !self.soa.is_empty()
            || !self.four.is_empty();
        if !globals.is_empty()
            && (self.layout.is_some()
                || rebind_pins
                || !self.initial.is_empty()
                || (!self.reference && scoped))
        {
            *self = Self {
                globals,
                hierarchy_warnings: self.hierarchy_warnings,
                layout: self.layout.as_ref().map(|l| BoundLayout::new(l.fold)),
                include_cache: self.include_cache.clone(),
                model_cache: self.model_cache.as_ref().map(|_| ModelCache::default()),
                root_params: self.root_params.as_ref().map(|_| Env::new()),
                sources: std::mem::take(&mut self.sources),
                hb_spectrum: self.hb_spectrum,
                dc_replaced: self.dc_replaced,
                temperature: self.temperature,
                grid_temperature: self.grid_temperature,
                control: self.control.take(),
                statistics: self.statistics,
                seed: self.seed,
                waves: self.waves,
                reference: self.reference,
                ngspice: self.ngspice,
                reference_instance: self.reference_instance.take(),
                pending_network: network,
                ..Default::default()
            };
            out.clear();
            self.render(root, &[], scope(), out)?;
        }
        if let Some(pins) = self.pins.take() {
            pins.finish()?;
        }
        Ok(())
    }

    fn render(
        &mut self,
        b: &Block<'_>,
        outer: &[Frame<'_, '_>],
        mut scope: Scope,
        out: &mut Vec<SpiceLine>,
    ) -> Result<subcircuits::Rendered> {
        // Draws can reach a model indirectly through guards, aliases and
        // forwarded arguments, even when the final value looks deterministic.
        if b.used_random_draw {
            self.model_cache = None;
        }
        if let Some((path, definition)) = &mut self.reference_instance {
            if scope.path == *path {
                definition.clone_from(&scope.definition);
            }
        }
        let injected_temper = self.temperature.is_some()
            && !scope.overrides.contains_key("temper")
            && !b.params.defs.contains_key("temper");
        if let Some(temp) = self.temperature {
            scope.overrides.insert("temper".into(), temp);
        }
        if let Some(values) = &b.literals {
            scope.env = ScopedEnv::from(values.clone());
            if !self.collecting_temperature {
                if let Some(params) = &mut self.root_params {
                    params.clone_from(values);
                } else {
                    // Standalone reference decks must carry their own definitions.
                    out.extend(values.iter().map(|(k, x)| SpiceLine {
                        text: format!(".param {k}={x:e}"),
                        source: None,
                    }));
                }
            }
        }
        // Hoist unconditional temperatures for forward references. After include
        // and conditional selection this same pass sees the effective cards.
        let mut defaults = Cow::Borrowed(&b.params.defs);
        let mut origins = Cow::Borrowed(&b.params.origins);
        if !outer.is_empty() && (self.parhier_global.is_some() || self.hierarchy_warnings.is_some())
        {
            for name in defaults
                .keys()
                .chain(scope.overrides.keys())
                .cloned()
                .collect::<BTreeSet<_>>()
            {
                // The caller environment includes intermediate instances, even
                // for a cell whose definition lives at the top level.
                if let Some(value) = scope.env.get(&name) {
                    match self.parhier_global {
                        Some(true) => {
                            scope.overrides.insert(name, *value);
                        }
                        None if name == "temper" && injected_temper => (),
                        None => {
                            let warning = format!(
                                "{}: parameter {name} collides with global binding, using local value (set parhier explicitly)",
                                scope.path
                            );
                            record_warning(
                                self.hierarchy_warnings.unwrap(),
                                located_at(
                                    origins.get(&name).and_then(|origin| origin.as_ref()),
                                    warning,
                                ),
                            );
                        }
                        Some(false) => {}
                    }
                }
            }
        }
        // Only a formal's own RHS can read the hidden parent binding. Other
        // dependencies (including forward references) remain local.
        for name in &b.self_defaults {
            if let Some(value) = scope.env.get(name) {
                let mut rhs = defaults[name].as_str();
                let mut bound = String::new();
                while let Some(i) = crate::expr::name_offset(rhs, name) {
                    write!(bound, "{}({value:e})", &rhs[..i])?;
                    rhs = &rhs[i + name.len()..];
                }
                bound.push_str(rhs);
                defaults.to_mut().insert(name.clone(), bound);
            }
        }
        // An argument unavailable at the provisional temperature still shadows its
        // formal default and any lexical binding. A temperature declaration that
        // reads it must resolve it, while device-only arguments can wait.
        for name in &scope.deferred_args {
            defaults.to_mut().remove(name);
            scope.env.hide(name);
        }
        let mut temperature_card = None;
        let mut explicit = false;
        let mut tnom = None;
        for line in Block::merge(b.grid_lines.clone(), b.grid_changes.clone()) {
            let (cmd, args) = split(&line.text);
            // Guarded replacement keeps the original list for section merging.
            // A list cannot supply a scalar default while evaluating guards.
            if b.guarded_temperature_list
                && cmd.eq_ignore_ascii_case(".temp")
                && !scalar_temperature(args, self.seed).map_err(|e| located(line, e))?
            {
                continue;
            }
            let (has_temp, nominal) =
                hoist_temperature(&mut defaults, cmd, args, outer.is_empty(), &mut explicit)
                    .map_err(|e| located(line, e))?;
            if has_temp {
                temperature_card = Some(line);
                origins
                    .to_mut()
                    .insert("temper".into(), line.source.clone());
            }
            if let Some(expr) = nominal {
                tnom = Some((line, expr));
            }
        }
        for k in defaults.keys() {
            scope.env.hide(k);
        }
        let deferred_source = outer.is_empty() && self.sources.bind(b, &mut scope);
        let inherited = outer
            .last()
            .and_then(|frame| frame.block.functions.as_ref());
        if deferred_source
            || b.deferred_temperature
            || b.has_deferred_parameters()
            || (inherited.is_some() && b.functions.is_none())
        {
            let mut selected = IncludeSites::new();
            let mut defs = Parameters {
                defs: defaults.into_owned(),
                origins: origins.into_owned(),
            };
            scope.apply_overrides();
            // Replay earlier guards when selection changes a bare step's
            // namespace. Rebind from the original coordinates each time:
            // selecting one source can also deselect a different source.
            let initial = deferred_source.then(|| {
                (
                    defs.clone(),
                    scope.overrides.clone(),
                    self.deferred_temperature_error.clone(),
                )
            });
            let mut seen = BTreeSet::new();
            // Settle locally visible sources before opening guarded files.
            // An include can supply additional sources or guard parameters,
            // so repeat the binding check with files enabled afterwards.
            let mut provisional = deferred_source
                && b.lines
                    .iter()
                    .chain(&b.changes)
                    .any(|line| crate::cards::is_include(split(&line.text).0));
            let mut sections;
            let mut block = loop {
                let previous =
                    deferred_source.then(|| scope.overrides.keys().cloned().collect::<Vec<_>>());
                let mut state = Selection {
                    statistics: self.statistics,
                    ..Default::default()
                };
                if outer.is_empty() && self.list_bindings.is_some() {
                    state.grid = Some(GridGuards::for_prefix(b, &scope.overrides));
                }
                state.functions.parent = inherited.cloned();
                sections = self.expand_sections(
                    b,
                    &mut scope,
                    &mut defs,
                    (!provisional).then_some(&mut selected),
                    &mut state,
                )?;
                if let (Some(bindings), Some(grid)) = (&mut self.list_bindings, state.grid) {
                    bindings.guards = grid;
                }
                let mut block = Block::indexed(
                    &mut sections[0].iter(),
                    None,
                    &self.include_cache.borrow().syntax.bins,
                )?;
                if !state.functions.is_empty() {
                    block.functions = Some(Arc::new(state.functions));
                }
                // Direct .alter definitions override the expanded base section.
                block.dc_resistor.clone_from(&b.dc_resistor);
                block.children.extend(b.children.clone());
                block.overlay(Block::indexed(
                    &mut sections[1].iter(),
                    None,
                    &self.include_cache.borrow().syntax.bins,
                )?);
                let (Some((defaults, coordinates, error)), Some(previous)) = (&initial, previous)
                else {
                    break block;
                };
                let mut resolved = Scope::point(coordinates.clone());
                // Selection collects .param declarations separately from
                // device cards. Resolve passive collisions against both.
                std::mem::swap(&mut block.params, &mut defs);
                self.sources.clone().bind(&block, &mut resolved);
                std::mem::swap(&mut block.params, &mut defs);
                let stable = resolved.overrides.keys().eq(&previous);
                if stable && !provisional {
                    break block;
                }
                if stable || !seen.insert(previous) {
                    if !provisional {
                        return Err("conditional .step source bindings do not settle".into());
                    }
                    // Only a cycle in the fully expanded deck is conclusive.
                    provisional = false;
                    seen.clear();
                }
                scope.overrides = resolved.overrides;
                scope.reset_to_overrides();
                defs.clone_from(defaults);
                self.deferred_temperature_error.clone_from(error);
                selected.clear();
            };
            drop(initial);
            drop(seen);
            if outer.is_empty() {
                if let Some(control) = &mut self.control {
                    control.select(&mut block, &selected)?;
                    if control.plot.is_none() {
                        return Ok(subcircuits::Rendered {
                            multiplier: None,
                            reusable: false,
                        });
                    }
                }
            }
            if outer.is_empty() && b.guarded_temperature_list {
                let cards = Block::merge(block.grid_lines.clone(), block.grid_changes.clone());
                let active = temperature_list(&cards, self.seed)?;
                if let Some((plan, _)) = self.grid_temperature {
                    let expected = plan
                        .guarded_list
                        .as_ref()
                        .map(|(args, source)| (args.as_str(), source.as_ref()));
                    if active != expected {
                        return Err("conditional .temp list changes across sweep points".into());
                    }
                }
                block.remove_axes(active.is_some());
            }
            block.params = defs;
            if outer.is_empty() {
                for &line in &b.parameter_steps {
                    let Some(name) = sources::step_source(split(&line.text).1) else {
                        continue;
                    };
                    let name = name.to_ascii_lowercase();
                    if sources::step_target(b, &name) == sources::StepTarget::Deferred
                        && sources::step_target(&block, &name) == sources::StepTarget::Parameter
                        && !matches!(block.binding(&name), ParamBinding::Root)
                        && !matches!(b.binding(&name), ParamBinding::Root)
                    {
                        return Err(located(line, format!("unknown .step target {name}")).into());
                    }
                }
            }
            block.swept_analyses = b.swept_analyses;
            block.swaps.clone_from(&b.swaps);
            block.deferred_views = b.deferred_views;
            block.name.clone_from(&b.name);
            block.ports.clone_from(&b.ports);
            let depth = self.includes.len();
            self.includes.extend(selected);
            let rendered = self.render(&block, outer, scope, out)?;
            self.includes.truncate(depth);
            return Ok(rendered);
        }
        // Keep the implicit default out of the declarations carried through
        // selection so it cannot be mistaken for a user .param temper.
        if outer.is_empty() && !defaults.contains_key("temper") {
            defaults.to_mut().insert("temper".into(), "27".into());
        }
        if let Some(name) = scope
            .alter_targets
            .iter()
            .find(|k| !defaults.contains_key(*k))
        {
            return Err(format!(
                ".alter: unknown parameter {name} on {} (instance {})",
                b.name, scope.path
            )
            .into());
        }
        // After selection, an unclaimed m scales the whole instance. Extracted
        // devices need the product along the instance path, not the lexical path.
        let multiplier = scope.pending_m.take().map(|arg| arg.value);
        scope.multiplier *= multiplier.unwrap_or(1.);
        if !self.collecting_temperature && (!scope.multiplier.is_finite() || scope.multiplier <= 0.)
        {
            return Err("instance multiplier m must be finite and positive".into());
        }
        let scope_key = self.seed.named(&scope.path);
        if let Some(trial) = self.statistics {
            self.bind_statistics(
                &mut scope,
                &defaults,
                trial,
                outer.last().map(|f| f.scope.path.as_str()),
            )?;
        }
        scope.process_args.clear();
        scope.apply_overrides();
        if let Some(line) = temperature_card {
            resolve("temper", &defaults, &mut scope.env, scope_key)
                .and_then(check_temperature)
                .map_err(|e| located(line, format!("{}: {e}", split(&line.text).0)))?;
        }
        let locals = defaults
            .keys()
            .chain(scope.overrides.keys())
            .collect::<BTreeSet<_>>();
        for k in locals {
            let x = resolve_local(
                k,
                &defaults,
                &origins,
                &mut scope.env,
                scope_key,
                &scope.expressions,
            );
            if self.collecting_temperature {
                // A device-only parameter may be undefined at the preliminary
                // temperature. Required temperature dependencies must resolve.
                if k == "temper" {
                    x?;
                }
            } else {
                let x = x?;
                // Temperature is also looked up implicitly. Keep non-identifier
                // spellings on the normal path for native syntax diagnostics.
                if let Some(params) = &mut self.root_params {
                    if outer.is_empty() && parameters::ordinary_parameter(k) {
                        params.insert(k.clone(), x);
                        continue;
                    }
                }
                if self.ngspice && !outer.is_empty() && k != "temper" {
                    // The private wrapper receives overrides on the X card.
                    // Keep dependent locals symbolic too, or their numeric
                    // values would still bypass ngspice's argument lookup.
                    if scope.overrides.contains_key(k) {
                        continue;
                    }
                    if let Some(rhs) = defaults
                        .get(k)
                        .filter(|rhs| !dialect_expression(rhs) && !statistical_expression(rhs))
                    {
                        out.push(SpiceLine {
                            text: format!(".param {k}={rhs}"),
                            source: None,
                        });
                        continue;
                    }
                }
                out.push(SpiceLine {
                    text: format!(".param {k}={x:e}"),
                    source: None,
                });
            }
        }
        if outer.is_empty() && self.collecting_temperature {
            if let Some(bindings) = &mut self.list_bindings {
                if bindings.guards.params.is_empty() {
                    bindings.params.clone_from(&scope.env);
                } else {
                    // Cached values can hide a dependency through an alias.
                    bindings.params = ScopedEnv::from(&scope.overrides);
                    bindings.defs.clone_from(&defaults);
                    bindings
                        .guards
                        .params
                        .retain(|k| !scope.overrides.contains_key(k));
                }
                bindings.functions.clone_from(&b.functions);
            }
            self.selected_temperature.temper = scope.env.get("temper").copied();
            self.selected_temperature.temp = scope.env.get("temp").copied();
        }
        if let Some(layout) = self.layout.as_mut().filter(|layout| layout.fold) {
            layout.mismatch |= scope.env.get("mc_mm_switch").is_some_and(|x| *x != 0.);
            if scope.multiplier != 1. {
                layout
                    .multipliers
                    .insert(scope.path.clone(), scope.multiplier);
            }
            // record_call checked the original defaults. Recheck only
            // bindings introduced by selection or temperature hoisting.
            if !scope.path.is_empty()
                && (b.fold_checks().blocked
                    || (matches!(defaults, Cow::Owned(_))
                        && defaults.values().any(|expr| reads_multiplier(expr))))
            {
                layout.blocked.insert(scope.path.clone());
            }
        }
        // Release the potentially large top-level defaults before descending.
        drop(defaults);
        drop(origins);
        let mut bound_temperature = None;
        if outer.is_empty() && !self.collecting_temperature {
            if let Some((plan, row)) = self.grid_temperature {
                if let Some(expected) = &plan.unconditional_temper {
                    expected.check("temper", scope.env.get("temper").copied())?;
                }
                if let Some(parameters) = plan.list_parameters.get(&row) {
                    for (key, expected) in parameters {
                        expected.check(key, scope.env.get(key).copied())?;
                    }
                }
            }
            if let Some(temp) = self.temperature {
                out.push(SpiceLine {
                    text: format!(".option temp={temp:e}"),
                    source: None,
                });
            } else if b.params.defs.contains_key("temper") || scope.overrides.contains_key("temper")
            {
                // A sampled temperature coordinate supplies its own .temp on replay.
                if self.spectre_hierarchy.is_none() || !scope.overrides.contains_key("temp") {
                    bound_temperature = scope.env.get("temper").copied();
                }
            }
        }
        if let Some((line, expr)) = tnom.filter(|_| !self.collecting_temperature) {
            scope.tnom = scope
                .value(&expr, scope_key.named("tnom"))
                .map_err(|e| located(line, e))?;
            scope.local_tnom = !outer.is_empty();
        }
        let mut frames = outer.to_vec();
        let definitions = RefCell::new(subcircuits::Definitions::default());
        let merged;
        let mut alter_calls = AlterCalls::new();
        let bjt_pins = self.pins.as_ref().is_some_and(|pins| pins.has_bjt);
        let plan = if self.collecting_temperature || outer.is_empty() || self.pins.is_some() {
            None
        } else {
            b.bin_plan
                .as_ref()
                .and_then(|p| Some((p, p.table(&b.bin_cards)?)))
        };
        let routing = plan.is_none()
            && !self.reference
            && b.lines.iter().chain(&b.changes).any(|l| {
                let (cmd, args) = split(&l.text);
                cmd.eq_ignore_ascii_case(".model") && foundry_kind(args).is_some()
            });
        let parent_bipolar = outer.last().is_some_and(|f| f.bipolar);
        let lines = if let Some((plan, _)) = plan {
            &plan.body
        } else if b.changes.is_empty()
            && !bjt_pins
            && !routing
            && !parent_bipolar
            && !b
                .lines
                .iter()
                .any(|l| split(&l.text).0.eq_ignore_ascii_case(".if"))
        {
            &b.lines
        } else {
            (merged, alter_calls) =
                b.selected_lines(!self.collecting_temperature, |conditions, line| {
                    let (cmd, args) = split(&line.text);
                    self.select_line(conditions, &cmd.to_ascii_lowercase(), line, false, || {
                        scope.value(args, scope_key.named(args))
                    })
                    .map(Option::unwrap_or_default)
                })?;
            &merged
        };
        if let Some(config) = b.deferred_views {
            self.views = Some(Box::new(views::Resolver::new(config)?));
        }
        // Hoist the selected setting before descending into any instance,
        // including calls physically preceding an option or its include.
        for line in lines {
            let (cmd, args) = split(&line.text);
            if crate::cards::commercial::hierarchy_option(cmd, args) {
                if !outer.is_empty() {
                    return Err(located(line, "parhier requires top level").into());
                }
                self.parhier_global = Some(
                    crate::cards::commercial::global_precedence(args)
                        .map_err(|e| located(line, e))?,
                );
            }
            if cmd.starts_with(['x', 'X']) {
                scope.instances.insert(
                    if self.spectre_hierarchy.is_some() {
                        &cmd[1..]
                    } else {
                        cmd
                    }
                    .to_ascii_lowercase(),
                );
            }
        }
        // Only the selected root cards can disambiguate a literal X name
        // from a legacy dotted path. Index taps before descending into calls.
        if let Some(network) = self.pending_network.take() {
            for name in &network.flat_ports {
                scope.ports.insert(
                    name.clone(),
                    ScopedName::flat(&zams_solve::escape_spice_name(name)),
                );
            }
            self.pins = Some(network.pin_bindings(lines));
        }
        let mut declarations = BTreeMap::new();
        let mut local_models = ModelIndex::default();
        for &line in lines {
            let (cmd, args) = split(&line.text);
            if !self.collecting_temperature && cmd.eq_ignore_ascii_case(".model") {
                if self.psp(line).is_some() {
                    validate_model_name(&mut declarations, line, args)?;
                } else {
                    declare_model(&mut declarations, line, args)?;
                }
            } else if let (".spectre_card", Some(layout)) = (cmd, &self.spectre_hierarchy) {
                if let Some(name) = layout.model_name(args.parse()?) {
                    local_models.insert(&name.to_ascii_lowercase(), Model::Native);
                }
            } else if cmd.eq_ignore_ascii_case(".global") {
                if let Some(pins) = &mut self.pins {
                    pins.declare_globals(args);
                }
            }
        }
        if let Some(pins) = &mut self.pins {
            // The allocator needs only the occupied formal names. Import
            // its new, already escaped taps without flattening existing pins.
            let mut taps = scope
                .ports
                .keys()
                .cloned()
                .map(|k| (k, String::new()))
                .collect();
            pins.allocate_ports(&scope.path, &mut taps, lines, &self.globals);
            for (port, tap) in taps {
                scope
                    .ports
                    .entry(port)
                    .or_insert_with(|| ScopedName::flat(&tap));
            }
        }
        let declarations = plan.map_or(&declarations, |(p, _)| &p.declarations);
        let shared = plan.map(|(_, table)| table.clone()).or_else(|| {
            if outer.is_empty() || b.bin_cards.is_empty() || !local_models.exact.is_empty() {
                return None;
            }
            self.bins.selected_table(&b.bin_cards, declarations)
        });
        let mut local_table = bins::Table::default();
        let (models, table, local) = if let Some(table) = &shared {
            (
                &table.models,
                table.as_ref(),
                table.bind(&scope.env, scope_key)?,
            )
        } else {
            for (name, &line) in declarations {
                let key = scope_key.named(name);
                let diode = diode::Model::read(line, &scope.env, key, self.ngspice)
                    .map_err(|e| located(line, e))?;
                let bin = bins::Bin::read(&b.bin_cards, line, name, &scope.env, key)
                    .map_err(|e| located(line, e))?;
                if let Some(bin) = bin {
                    local_table.bins.insert(name.clone(), bin);
                    local_models.insert(name, Model::Native);
                    continue;
                }
                let route = if routing {
                    FoundryModel::parse(split(&line.text).1, &scope.env, key)
                        .map_err(|e| located(line, e))?
                } else {
                    None
                };
                if !outer.is_empty() {
                    let psp = self.psp(line);
                    if let Some(cache) = &mut self.model_cache {
                        cache.record(
                            &scope.definition,
                            &scope,
                            name,
                            &line.text,
                            route.is_some(),
                            psp.as_ref().map(|t| t.reads.as_slice()),
                        );
                    }
                }
                let model = match (diode, route) {
                    (Some(d), _) => Model::Diode(d),
                    (_, Some(m)) => Model::Foundry(m),
                    _ => Model::Native,
                };
                local_models.insert(name, model);
            }
            (&local_models, &local_table, Vec::new())
        };
        let bipolar = parent_bipolar || models.bipolar;
        frames.push(Frame {
            block: b,
            scope: &scope,
            models,
            declarations,
            bipolar,
            definitions: &definitions,
        });
        let dummy = if bipolar {
            b.private_thermal_dummy(lines, &frames)
        } else {
            None
        };
        // An .ic card can set several nodes. Only suppress base assignments
        // that are actually restated by a selected alternate card.
        let mut replaced_ic = BTreeSet::new();
        let mut alternate_ic = BTreeSet::new();
        for line in &b.changes {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".ic") && lines.iter().any(|l| std::ptr::eq(*l, *line)) {
                alternate_ic.insert(std::ptr::from_ref(*line));
                initial::targets(".ic", args, |node, _| {
                    replaced_ic.insert(scope.probe_node(node, &self.globals));
                    Ok(())
                })
                .map_err(|e| located(line, e))?;
            }
        }
        let mut conditions = SpiceConditions::default();
        let mut elements = ElementNames::default();
        let mut local_wnflag = None;
        // Cache inherited masters only for this lexical invocation. A sibling
        // called here sees its declaring frames, not this caller's children.
        let mut inherited = HashMap::new();
        let mut find_cell = |name: &str| {
            if let Some(child) = b.children.get(name) {
                return Some((outer.len(), child));
            }
            if let Some(&hit) = inherited.get(name) {
                return Some(hit);
            }
            let (i, (key, child)) =
                outer.iter().enumerate().rev().find_map(|(i, f)| {
                    f.block.children.get_key_value(name).map(|entry| (i, entry))
                })?;
            inherited.insert(key.as_str(), (i, child));
            Some((i, child))
        };
        for &l in lines {
            let (cmd, args) = split(&l.text);
            let c = lowercase(normalize_noise(cmd));
            let instance_name = scope.name(&c);
            let key = self.seed.named(&instance_name);
            if !conditions
                .select(&c, || scope.value(args, scope_key.named(args)))
                .map_err(|e| located(l, e))?
            {
                continue;
            }
            // Top-level data sweeps were consumed when the grid was built.
            // A remaining card belongs to a selected branch, instance or alter.
            if c == ".data" || crate::rows::data_reference(&c, args)?.is_some() {
                return Err(located(
                    l,
                    "a .data sweep requires the unconditional top level of the deck",
                )
                .into());
            }
            if self.collecting_temperature && !c.starts_with('x') {
                if let Some(expr) = temperature_options(&c, args)?
                    .get("temp")
                    .filter(|_| c == ".temp" || !self.explicit_temperature)
                {
                    self.explicit_temperature |= c == ".temp";
                    self.selected_temperature.operating = Some(
                        scope
                            .value(expr, scope_key.named("temper"))
                            .map_err(|e| located(l, e))?,
                    );
                }
                continue;
            }
            // Keep canonical library paths opaque to expression rewriting.
            if c == "pre_osdi" {
                out.push(l.clone());
                continue;
            }
            // Check the selected cards before any device (including K) is
            // extracted from the SPICE deck for separate stamping.
            elements.declare(&c, l.source.as_ref())?;
            if let Some(cards) = frames[0].block.stream {
                // A reference export or a layout rewrite needs every card.
                // For simulation pass the run to the solver by its first line.
                let mut tail = cards.stream_line(l).skip(1).peekable();
                if tail.peek().is_some() {
                    out.push(l.clone());
                    for (text, source) in tail {
                        elements.declare(split(text).0, source.as_ref())?;
                        if self.reference || self.layout.is_some() {
                            out.push(SpiceLine {
                                text: text.into(),
                                source,
                            });
                        }
                    }
                    continue;
                }
            }
            if let Some((shunt, node)) = &dummy {
                if std::ptr::eq(*shunt, l) {
                    self.router.folded_thermal.insert(node.clone());
                    continue;
                }
            }
            let bjt_area = |model: &str, area: &str| {
                let model = model.to_ascii_lowercase();
                Frame::model(&frames, &model).is_some() && scope.value(area, key).is_ok()
            };
            // Deferred FILE cards need the same normalized terminals and
            // options as prebound cards before pin rebinding and M extraction.
            let file_source = self
                .waves
                .map(|w| w.source(l, &mut self.inputs))
                .transpose()?
                .flatten();
            let (l, file_points) = match file_source {
                Some((ref card, points)) => (card, Some(points)),
                None => (l, None),
            };
            let rebound = if let Some(pins) = &mut self.pins {
                pins.bind(
                    l,
                    &instance_name,
                    |name| scope.pin_owner(name, &self.globals).qualified(),
                    |sub| find_cell(sub).map(|(_, child)| child.ports.as_slice()),
                    // Resolve the model before counting pins, including when
                    // it is followed by alternating parameter/value pairs.
                    |args| {
                        mos_header(args, &frames)?
                            .0
                            .len()
                            .checked_sub(1)
                            .ok_or_else(|| "missing device model".into())
                    },
                    bjt_area,
                )
                .or_else(|e| {
                    // Pin binding can reject a call before the normal instance
                    // check. Only reparse failed calls to recover both counts.
                    if !c.starts_with('x') {
                        return Err(e);
                    }
                    let (pos, _) = header(args)?;
                    let Some((sub, nodes)) = pos.split_last() else {
                        return Err(e);
                    };
                    if let Some((_, child)) = find_cell(sub) {
                        child.check_port_count(&c, sub, nodes.len())?;
                    }
                    Err(e)
                })
                .map_err(|e| located(l, e))?
            } else {
                None
            };
            let mut l = rebound.as_ref().unwrap_or(l);
            // Forward only the local M to native elaboration. Extracted file
            // sources need the product along the entire instance path.
            let normalized;
            let mut m = 1.;
            if c.starts_with('i') {
                m = scope.multiplier;
                if let Some((before, expr, after)) = crate::cards::scalar_option(&l.text, "m")? {
                    let local = scope
                        .value(expr, key.named("m"))
                        .map_err(|e| located(l, e))?;
                    m *= local;
                    if !m.is_finite() || m <= 0. {
                        return Err(located(
                            l,
                            "instance multiplier m must be finite and positive",
                        )
                        .into());
                    }
                    normalized = SpiceLine {
                        text: format!("{before}m={local:e}{after}"),
                        source: l.source.clone(),
                    };
                    l = &normalized;
                }
            }
            let (_, a) = split(&l.text);
            // Five positional Q operands can end in either model + area
            // or substrate + model. Resolve that while the scope is live.
            if c.starts_with('q') && !outer.is_empty() {
                if let Some(cache) = &mut self.model_cache {
                    let fields = comma_fields(a)?;
                    let positional = match fields.as_slice() {
                        [pos @ .., k, "=", _] if k.eq_ignore_ascii_case("m") => pos,
                        _ => &fields,
                    };
                    if matches!(positional, [_, _, _, model, area] if bjt_area(model, area))
                        || matches!(positional, [_, _, _, _, k, "=", _] if k.eq_ignore_ascii_case("area"))
                    {
                        cache
                            .bjt_areas
                            .entry(scope.definition.clone())
                            .or_default()
                            .insert(c.to_string());
                    }
                }
            }
            let rendered = |text| SpiceLine {
                text,
                source: l.source.clone(),
            };
            let grouped = || {
                scope.group_values(&l.text, key).map_err(|e| {
                    if c.starts_with(['v', 'i']) && function_calls(a).any(sources::is_waveform) {
                        located(l, format!("{e} (in independent source {})", l.text))
                    } else {
                        located(l, e)
                    }
                })
            };
            if c.starts_with(['c', 'l']) && a.contains('=') {
                if let Some(law) =
                    storage::law(&c, a, &scope, &self.globals, key).map_err(|e| located(l, e))?
                {
                    if self.reference {
                        return Err(located(l, "Q/flux laws require the native solver").into());
                    }
                    self.extra.push((law, l.source.clone()));
                    continue;
                }
            }
            if let Some(points) = file_points {
                let (text, local) = if c.starts_with('i') {
                    crate::cards::take_scalar_option(&l.text, "m")?
                } else {
                    (l.text.as_str().into(), None)
                };
                let mut fields = comma_fields(split(&text).1)?;
                let mut timing = Vec::new();
                sources::take_timing_options(&c, &mut fields, &mut timing)
                    .map_err(|e| located(l, e))?;
                let mut timing = assignments(&timing, true)?;
                let mut option = |name| {
                    timing
                        .remove(name)
                        .map(|v| scope.value(&v, key.named(name)))
                        .transpose()
                };
                let repeat = option("r")?;
                let delay = option("td")?.unwrap_or_default();
                let [p, n, rhs @ ..] = fields.as_slice() else {
                    return Err("missing source terminals".into());
                };
                let (bias, ac) = rhs.split_at(
                    rhs.iter()
                        .position(|v| v.eq_ignore_ascii_case("ac"))
                        .unwrap_or(rhs.len()),
                );
                let dc = self
                    .sources
                    .file_bias(&c, bias, &scope, key)
                    .map_err(|e| located(l, e))?;
                let (mag, phase) = if ac.is_empty() {
                    (0., 0.)
                } else {
                    ac_values(&ac[1..], &scope.env, key)?
                };
                if self.reference {
                    let mut source = format!("{c} {p} {n}");
                    if let Some(dc) = dc {
                        write!(source, " DC {dc:e}")?;
                    }
                    if !ac.is_empty() {
                        write!(source, " AC {mag:e} {phase:e}")?;
                    }
                    let mut text = crate::spectre::pwl::Files::inline(&source, &points)?;
                    if let Some(r) = repeat {
                        write!(text, " r={r:e}")?;
                    }
                    if delay != 0. {
                        write!(text, " td={delay:e}")?;
                    }
                    if let Some(local) = local {
                        write!(text, " m={local}")?;
                    }
                    out.push(SpiceLine { text, source: None });
                }
                self.extra.push((
                    Extra::FileSource {
                        name: scope.name(&c),
                        pins: [scope.node(p, &self.globals), scope.node(n, &self.globals)],
                        voltage: c.starts_with('v'),
                        multiplier: m,
                        repeat,
                        delay,
                        points: crate::spectre::pwl::scaled(points, m)
                            .map_err(|e| located(l, e))?,
                        dc: dc.map(|bias| bias * m),
                        ac: zams_solve::Complex64::unit_degrees(phase) * mag * m,
                        polar: (!ac.is_empty()).then_some((mag * m, phase)),
                    },
                    l.source.clone(),
                ));

                continue;
            }
            if m != 1. {
                self.current_multipliers.insert(scope.name(&c), m);
            }
            if c.starts_with(['v', 'i']) {
                let waveform = sources::scoped_waveform(&l.text, &scope, key)
                    .map_err(|e| located(l, format!("{e} (in independent source {})", l.text)))?;
                if !scope.path.is_empty() && self.sources.samples(&scope.path, &c) {
                    let text = waveform.as_deref().unwrap_or(&l.text);
                    if let Some(text) = self.sources.lower_sampled(text)? {
                        out.push(rendered(text));
                        continue;
                    }
                }
                if let Some(text) = waveform {
                    out.push(rendered(text));
                    continue;
                }
            }
            if let Some((source, fields)) = dc_list_args(&c, a) {
                self.dc_origin = l.source.clone();
                self.set_dc_list(source, fields, &scope)
                    .map_err(|e| located(l, e))?;
                continue;
            }
            match c.as_ref() {
                ".save" if !scope.path.is_empty() => {
                    // Xschem puts current probes inside reusable cells.
                    for label in tokens(a)? {
                        let signal = crate::probe_core::Signal::parse(
                            label,
                            "dc",
                            &|n| scope.probe_node(n, &self.globals),
                            &|name| scope.name(name),
                        )
                        .map_err(|e| located(l, e))?;
                        self.scoped_saves
                            .push((signal.label(), located(l, ".save")));
                    }
                }
                ".spectre_card" if self.spectre_hierarchy.is_some() => {
                    let layout = self.spectre_hierarchy.as_ref().unwrap();
                    let index = a.parse()?;
                    if bound_temperature.is_some() && layout.temperature(index) {
                        bound_temperature = None;
                    }
                    let text = layout
                        .bind_card(index, &scope.env, &scope.path)
                        .map_err(|e| located(l, e))?;
                    out.push(rendered(text));
                }
                ".meas" | ".measure" => {
                    self.measure(
                        a,
                        &scope,
                        crate::expr::measurement_scalar,
                        l.source.as_ref(),
                    )
                    .map_err(|e| located(l, e))?;
                }
                ".global" => out.push(rendered(crate::cards::physical_card(&l.text, None).into())),
                ".four" => self
                    .four(a, &scope, l.source.as_ref())
                    .map_err(|e| located(l, e))?,
                ".soa" | ".assert" => self
                    .soa(a, &scope, c == ".assert", l.source.as_ref())
                    .map_err(|e| located(l, e))?,
                ".hb" => {
                    let card = crate::rf::hb_fields(a).map_err(|e| located(l, e))?;
                    let grid = if let Some((fund, k)) = card.grid {
                        Some((
                            scope.value(fund, key.named("fund"))?,
                            scope.value(k, key.named("harmonics"))?,
                        ))
                    } else {
                        None
                    };
                    self.rf
                        .set_hb(grid, card.autonomous)
                        .map_err(|e| located(l, e))?;
                    self.rf.osc_probe = card.pins.map(|pins| {
                        crate::rf::voltage_label(pins.map(|n| scope.probe_node(&n, &self.globals)))
                    });
                }
                ".hbnoise" | ".hbxf" | ".pnoise" => {
                    let fields = tokens(a)?;
                    let [output, scale, count, start, stop, rest @ ..] = fields.as_slice() else {
                        return Err(located(
                            l,
                            "expected V(out) LIN|DEC|OCT count start stop [flicker=yes]",
                        )
                        .into());
                    };
                    let flicker = match rest {
                        [] => None,
                        [k, "=", v] if k.eq_ignore_ascii_case("flicker") => {
                            Some(crate::rf::flicker_switch(v)?)
                        }
                        _ => return Err(located(l, "expected flicker=yes or flicker=no").into()),
                    };
                    let pins = crate::rf::voltage_nodes(output)?
                        .map(|n| scope.probe_node(&n, &self.globals));
                    let eval = |s| scope.value(s, key);
                    let card = crate::rf::HbReadout {
                        sweep: crate::rf::sweep(scale, eval(count)?, eval(start)?, eval(stop)?)?,
                        probe: Some(crate::rf::voltage_label(pins)),
                        flicker,
                        source: None,
                        reference: None,
                        limit: None,
                        reference2: None,
                        limit2: None,
                    };
                    if self.rf.hb_readouts.insert(c[1..].into(), card).is_some() {
                        return Err(located(l, format!("duplicate {c}")).into());
                    }
                }
                ".pz" => {
                    if self.rf.pz.is_some() {
                        return Err(located(l, "multiple .pz analysis cards").into());
                    }
                    self.rf.pz = Some(
                        crate::analysis::pz::Card::parse(
                            a,
                            |n| scope.probe_node(n, &self.globals),
                            |name| scope.path_to(name),
                        )
                        .map_err(|e| located(l, e))?,
                    );
                }
                ".xf" => {
                    let fields = tokens(a)?;
                    let [output, scale, count, start, stop] = fields.as_slice() else {
                        return Err(located(
                            l,
                            "expected .xf V(out[,ref]) LIN|DEC|OCT count start stop",
                        )
                        .into());
                    };
                    let pins = crate::rf::voltage_nodes(output)?
                        .map(|n| scope.probe_node(&n, &self.globals));
                    let eval = |s| scope.value(s, key);
                    self.rf.set_xf(
                        pins,
                        crate::rf::sweep(scale, eval(count)?, eval(start)?, eval(stop)?)?,
                    )?;
                }
                ".sp" => {
                    let (sweep, noise, mixed) = crate::rf::spice_sweep(a, |s| scope.value(s, key))
                        .map_err(|e| located(l, e))?;
                    self.rf.set_sweep(sweep, l.source.clone())?;
                    self.rf.noise = noise;
                    self.rf.mixed_mode = mixed;
                    if self.reference {
                        out.push(l.clone());
                    }
                }
                _ if c.starts_with('w') => {
                    w::bind(self, a, &c, l, &frames, key).map_err(|e| located(l, e))?;
                    if self.reference {
                        out.push(l.clone());
                    }
                }
                _ if c.starts_with('y') => {
                    let crate::touchstone::SpiceArgs {
                        clip,
                        pins,
                        file,
                        multiplier,
                    } = crate::touchstone::spice_args(a).map_err(|e| located(l, e))?;
                    let origin = l.source.clone().ok_or("missing nport source location")?;
                    let file =
                        crate::cards::nport_path(file, &origin).map_err(|e| located(l, e))?;
                    let local = multiplier
                        .map(|expr| scope.value(expr, key.named("m")))
                        .transpose()
                        .map_err(|e| located(l, e))?;
                    if self.reference {
                        let option = local.map(|m| format!(" m={m:e}")).unwrap_or_default();
                        let option = if clip {
                            format!("{option} passivity=clip")
                        } else {
                            option
                        };
                        out.push(rendered(format!(
                            "{c} {} nport file=\"{}\"{option}",
                            pins.join(" "),
                            file.display()
                        )));
                    }
                    self.rf.nports.push(crate::touchstone::Instance {
                        clip,
                        name: scope.name(&c),
                        multiplier: scope.multiplier * local.unwrap_or(1.),
                        pins: pins.iter().map(|n| scope.node(n, &self.globals)).collect(),
                        file,
                        origin,
                    });
                }
                _ if c.starts_with('p') && c != "pre_osdi" => {
                    let port =
                        crate::rf::spice_port(&c, a, |field, s| scope.value(s, key.named(field)))
                            .map_err(|e| located(l, e))?;
                    self.rf.ports.push(crate::rf::Port {
                        name: scope.name(&c),
                        origin: l.source.clone(),
                        pins: port.pins.map(|n| scope.node(&n, &self.globals)),
                        ..port
                    });
                    if self.reference {
                        out.push(l.clone());
                    }
                }
                ".tran" | "tran" => {
                    let window = self
                        .startup
                        .spice(a, l.source.as_ref())
                        .map_err(|e| located(l, e))?;
                    let window = if dialect_expression(window) && window.contains(['{', '\'']) {
                        scope.group_values(window, key).map_err(|e| located(l, e))?
                    } else {
                        window.to_owned()
                    };
                    out.push(rendered(format!(".tran {window}")));
                }
                ".ic" | ".nodeset" => {
                    let mut text = c.to_string();
                    initial::assignments(&c, a, &scope.env, key, |node, volts| {
                        let name = scope.probe_node(node, &self.globals);
                        if c == ".ic"
                            && replaced_ic.contains(&name)
                            && !alternate_ic.contains(&std::ptr::from_ref(l))
                        {
                            return Ok(());
                        }
                        if !self.initial.record(&name, &c, volts, l.source.clone()) {
                            return Ok(());
                        }
                        // The solver reader only understands .ic. Newton
                        // guesses are separate devices in the native run.
                        if c == ".ic" || self.ngspice {
                            write!(text, " v({node})={volts:e}")?;
                        } else if !self.reference {
                            self.extra
                                .push((Extra::Nodeset(name, volts), l.source.clone()));
                        }
                        Ok(())
                    })
                    .map_err(|e| located(l, e))?;
                    if text.len() > c.len() {
                        out.push(rendered(text));
                    }
                }
                _ if c.starts_with('x') => {
                    // Keep the original pin group on the call itself. Several
                    // mutually exclusive calls can share a name and source line.
                    let native_args = self
                        .spectre_hierarchy
                        .as_ref()
                        .and_then(|_| a.strip_prefix(".spectre_call "));
                    let native_call = native_args.is_some();
                    let (index, a) = native_args.map(split).unwrap_or(("", a));
                    let instance = if self.spectre_hierarchy.is_some() {
                        &c[1..]
                    } else {
                        &c
                    };
                    let edit = alter_calls.get(instance);
                    let call_error = |message: String| {
                        let prefix = if edit.is_some() { ".alter: " } else { "" };
                        located(l, format!("{prefix}{instance}: {message}"))
                    };
                    let (mut pos, defs) = header_with(a, lowercase, |fields| {
                        let reject_duplicates = edit.is_some() && !self.collecting_temperature;
                        indexed_assignments(fields, reject_duplicates, |i, rhs| (i, rhs))
                    })
                    .map_err(|e| call_error(e.to_string()))?;
                    let sub = pos
                        .pop()
                        .ok_or_else(|| call_error("missing subcircuit name".into()))?;
                    let (i, child) = find_cell(&sub).ok_or_else(|| {
                        call_error(subcircuits::unknown(&sub, &pos, |name| {
                            find_cell(name).map(|(_, cell)| cell.ports.len())
                        }))
                    })?;
                    // A forward model declaration in a selected arm can hide
                    // the cell. Replay the original device in that lexical scope.
                    if native_call && Frame::model(&frames[i + 1..], &sub).is_some() {
                        let root = frames[0].block;
                        if root.swaps.is_some() || root.deferred_views.is_some() {
                            let view_path = views::child_path(&scope.view_path, &cmd[1..]);
                            let shadowed = root
                                .swaps
                                .as_ref()
                                .is_some_and(|swaps| swaps.has_path_or_descendant(&view_path))
                                || root.deferred_views.is_some_and(|config| {
                                    config.has_binding_at_or_under(&view_path)
                                });
                            if shadowed {
                                return Err(call_error(format!(
                                    "{view_path}: explicit view binding cannot apply to local model {sub}"
                                ))
                                .into());
                            }
                        }
                        let layout = self.spectre_hierarchy.as_ref().unwrap();
                        let text = layout
                            .bind_card(index.parse()?, &scope.env, &scope.path)
                            .map_err(|e| located(l, e))?;
                        out.push(rendered(text));
                        continue;
                    }
                    let mut view_path = String::new();
                    let root = frames[0].block;
                    let (sub, child) = if root.swaps.is_some() || root.deferred_views.is_some() {
                        let name = if self.spectre_hierarchy.is_some() {
                            &cmd[1..]
                        } else {
                            cmd
                        };
                        view_path = views::child_path(&scope.view_path, name);
                        let selection = match (&mut self.views, root.deferred_views) {
                            (Some(resolver), Some(config)) => resolver.active_adapter(
                                config,
                                &view_path,
                                l,
                                &sub,
                                pos.len(),
                                frames[i].block,
                            )?,
                            _ => root
                                .swaps
                                .as_ref()
                                .map_or(views::Selection::Spice, |swaps| {
                                    swaps.selection(&view_path)
                                }),
                        };
                        match selection {
                            views::Selection::Spice => (sub, child),
                            views::Selection::Unavailable => continue,
                            views::Selection::Adapter(target) => {
                                let adapter =
                                    frames[i].block.children.get(target).ok_or_else(|| {
                                        call_error(format!(
                                            "{view_path}: missing view implementation {target}"
                                        ))
                                    })?;
                                if adapter.ports != child.ports {
                                    return Err(call_error(format!(
                                        "{view_path}: {target} pin mismatch"
                                    ))
                                    .into());
                                }
                                (Cow::Borrowed(target), adapter)
                            }
                        }
                    } else {
                        (sub, child)
                    };
                    let identity = Arc::as_ptr(child).cast();
                    let violation = if let Some(start) =
                        self.active.iter().position(|(id, _)| *id == identity)
                    {
                        let path = self.active[start..].iter().map(|(_, name)| name.as_str());
                        Some(subcircuits::cycle(path, &sub))
                    } else {
                        (self.active.len() >= MAX_INSTANCE_DEPTH).then(instance_depth_error)
                    };
                    if let Some(reason) = violation {
                        let error = call_error(reason);
                        if self.collecting_temperature {
                            self.deferred_temperature_error.get_or_insert(error);
                            continue;
                        }
                        return Err(error.into());
                    }
                    child
                        .check_port_count(instance, &sub, pos.len())
                        .map_err(|e| located(l, e))?;
                    if self.collecting_temperature && !child.may_select_temperature() {
                        continue;
                    }
                    let mut overrides = Env::new();
                    let mut pending_m = None;
                    let mut process_args = BTreeMap::new();
                    let mut deferred_args = BTreeSet::new();
                    let mut arguments = statistics::Arguments::new(&scope, &defs, key);
                    if let Some(original) = edit.filter(|_| !self.collecting_temperature) {
                        arguments.check_alter_targets(*original, &sub, &child.params.defs);
                    }
                    for name in defs.keys() {
                        if native_call && name != "m" && !child.params.defs.contains_key(name) {
                            return Err(located(
                                l,
                                format!("unknown parameter {name} on {sub} (instance {instance})"),
                            )
                            .into());
                        }
                        match arguments.get(name) {
                            Ok(arg) if name == "m" && !child.params.defs.contains_key("m") => {
                                pending_m = Some(arg);
                            }
                            Ok(arg) => {
                                if let Some(source) = arg.process {
                                    process_args.insert(name.clone(), source);
                                }
                                overrides.insert(name.clone(), arg.value);
                            }
                            Err(_) if self.collecting_temperature => {
                                deferred_args.insert(name.clone());
                            }
                            Err(e) => {
                                return Err(located(
                                    l,
                                    format!("{e} (parameter {name} on {sub}, instance {instance})"),
                                )
                                .into())
                            }
                        }
                    }
                    let reference_args = (self.ngspice && !self.collecting_temperature)
                        .then(|| arguments.reference_args());
                    let alter_targets = arguments.into_alter_targets();
                    drop(defs);
                    let path = scope.name(instance);
                    let tap_path = self.pins.as_ref().map(|_| path.clone());
                    let ports: BTreeMap<_, _> = child
                        .ports
                        .iter()
                        .cloned()
                        .zip(pos.iter().map(|n| scope.node_binding(n, &self.globals)))
                        .collect();
                    // Deferred includes can introduce definitions after the
                    // initial scan. Never use a map that lost a formal pin.
                    if ports.len() != child.ports.len() {
                        validate_ports(&sub, &child.ports).map_err(|e| located(l, e))?;
                    }
                    let mut pin_owners = BTreeMap::new();
                    if rebound.is_some() || !scope.pin_owners.is_empty() {
                        let original;
                        let actuals = if rebound.is_some() {
                            original = parse_header(args, lowercase, false)?.0;
                            &original
                        } else {
                            &pos
                        };
                        for (port, actual) in child.ports.iter().zip(actuals) {
                            let owner = scope.pin_owner(actual, &self.globals);
                            if owner != ports[port] {
                                pin_owners.insert(port.clone(), owner);
                            }
                        }
                    }
                    self.router
                        .instance_cells
                        .insert(path.to_string(), sub.to_string());
                    self.serial += 1;
                    let id = format!("__zams_instance_{}", self.serial);
                    let mut definition =
                        vec![rendered(format!(".subckt {id} {}", child.ports.join(" ")))];
                    // In a lexical hierarchy the inherited option belongs to
                    // the frame declaring the child. Parameters follow the caller.
                    let parent = frames[i].scope;
                    let nominal_scope = if scope.local_tnom
                        && (!parent.local_tnom || scope.tnom.to_bits() != parent.tnom.to_bits())
                        && !solver_uses_lexical_tnom()
                    {
                        &scope
                    } else {
                        parent
                    };
                    if let Some(layout) = &mut self.layout {
                        layout.record_call(child, &path, &id, &ports, scope.multiplier);
                    }
                    let child_scope = Scope {
                        view_path,
                        expressions: scope.expressions.clone(),
                        multiplier: scope.multiplier,
                        pending_m,
                        process_values: scope.process_values.clone(),
                        process_args,
                        definition: id.clone(),
                        path,
                        prefix: OnceCell::new(),
                        ports,
                        pin_owners,
                        instances: Default::default(),
                        env: scope.env.child(),
                        overrides,
                        deferred_args,
                        alter_targets,
                        tnom: nominal_scope.tnom,
                        local_tnom: nominal_scope.local_tnom,
                    };
                    // A guard can depend on a later sibling's temperature. Keep
                    // walking from this caller if the provisional child fails,
                    // then require an error-free pass at the settled temperature.
                    let checkpoint = self.collecting_temperature.then(|| self.includes.clone());
                    self.active.push((identity, sub.into_owned()));
                    let result =
                        self.render_instance(child, &frames[..=i], child_scope, &mut definition);
                    self.active.pop();
                    let multiplier = match result {
                        Ok(multiplier) => multiplier,
                        Err(e) => {
                            let error = located(l, e);
                            if let Some(includes) = checkpoint {
                                self.includes = includes;
                                self.deferred_temperature_error.get_or_insert(error);
                                continue;
                            }
                            return Err(error.into());
                        }
                    };
                    if let (Some(pins), Some(path)) = (&self.pins, tap_path) {
                        for tap in pins.tap_ports(&path, &scope.path) {
                            let (port, actual) = tap.map_err(|e| located(l, e))?;
                            write!(definition[0].text, " {port}")?;
                            pos.push(actual.into());
                        }
                    }
                    let mut call = if native_call {
                        format!(".spectre_call {} {} {id}", &cmd[1..], tokens(a)?[0])
                    } else {
                        format!("{c} {} {id}", pos.join(" "))
                    };
                    if let Some(args) = reference_args {
                        for (name, rhs) in args {
                            if name == "temper" || (name == "m" && multiplier.is_some()) {
                                continue;
                            }
                            // This private definition has exactly one call,
                            // so every generated formal is explicitly set.
                            write!(definition[0].text, " {name}=0")?;
                            write!(call, " {name}={rhs}")?;
                        }
                    }
                    if let Some(m) = multiplier {
                        call.push_str(&format!(" m={m:e}"));
                    }
                    out.push(rendered(call));
                    definition.push(rendered(format!(".ends {id}")));
                    frames[i].definitions.borrow_mut().lines.extend(definition);
                }
                _ if matches!(
                    c.as_bytes().first(),
                    Some(b'b' | b'k' | b'e' | b'g' | b'f' | b'h')
                ) =>
                {
                    let args = if c.starts_with('b')
                        || (c.starts_with(['e', 'g'])
                            && crate::devices::eg_value(crate::cards::positional_pair(a).2)
                                .is_some())
                    {
                        functions::live_powers(a).map_err(|e| located(l, e))?
                    } else {
                        Cow::Borrowed(a)
                    };
                    let mut extra = Extra::parse(
                        &instance_name,
                        (&c, &args),
                        |s| {
                            if self.ngspice {
                                s.into()
                            } else {
                                scope.node(s, &self.globals)
                            }
                        },
                        |s| {
                            if self.ngspice {
                                s.into()
                            } else {
                                scope.name(s)
                            }
                        },
                        |probe| {
                            if self.ngspice {
                                probe.clone()
                            } else {
                                scope.behavior_probe(probe, &self.globals)
                            }
                        },
                        |s| scope.value(s, key),
                        |index, s| scope.value(s, key.indexed(index as u64)),
                    )
                    .map_err(|e| located(l, e))?;
                    if self.reference {
                        if matches!(
                            &extra,
                            Extra::Behavior { td: Some(_), .. }
                                | Extra::Linear {
                                    control: crate::devices::Control::Voltage { td: Some(_), .. },
                                    ..
                                }
                        ) {
                            return Err(located(l, "ngspice-47 does not support E/G TD=").into());
                        }
                        if let Extra::Behavior {
                            expr: Expr::Table(table, _),
                            ..
                        } = &extra
                        {
                            let (p, n, law) = crate::cards::positional_pair(a);
                            let text = table
                                .reference(&c, &format!("{p} {n} {law}"))
                                .map_err(|e| located(l, e))?;
                            out.push(rendered(text));
                        } else if let Extra::Laplace { transfer, .. } = &extra {
                            let mut tag = format!("__zams_laplace_{}_", self.extra.len());
                            // Protect generated element and node names in the reference deck.
                            while lines
                                .iter()
                                .any(|l| l.text.to_ascii_lowercase().contains(&tag))
                                || self.globals.iter().any(|s| s.contains(&tag))
                            {
                                tag.push('_');
                            }
                            let (p, n, law) = crate::cards::positional_pair(a);
                            out.extend(
                                transfer
                                    .reference(&c, &format!("{p} {n} {law}"), &tag)?
                                    .into_iter()
                                    .map(rendered),
                            );
                        } else if self.ngspice {
                            let text =
                                reference_source(&c, &extra, &l.text).map_err(|e| located(l, e))?;
                            out.push(rendered(text));
                        } else {
                            out.push(l.clone());
                        }
                    }
                    if !self.reference && scope.multiplier != 1. {
                        extra
                            .apply_multiplicity(scope.multiplier)
                            .map_err(|e| located(l, e))?;
                    }
                    self.extra.push((extra, l.source.clone()));
                }
                ".temp" => {
                    bound_temperature = None;
                    out.push(rendered(format!(
                        ".temp {:e}",
                        lookup(&scope.env, "temper")?
                    )));
                }
                ".trannoise" => {
                    if self.tran_noise {
                        return Err(located(l, "duplicate .trannoise").into());
                    }
                    self.tran_noise = true;
                    let options = crate::sim::noise::spice_options(a, |name, expr| {
                        let x = scope.value(expr, key)?;
                        if name == "seed" {
                            Ok(crate::sim::noise::integer_seed(x)?.to_string())
                        } else {
                            Ok(x.to_string())
                        }
                    })
                    .map_err(|e| located(l, e))?;
                    if !self.reference {
                        out.push(rendered(options));
                    }
                }
                ".option" | ".options" => {
                    let (options, remaining) =
                        take_options(a, &["scale", "temp", "tnom", "wnflag", "res2dw", "parhier"])
                            .map_err(|e| located(l, e))?;
                    let flag = |name: &str, expr: &str| {
                        scope
                            .value(expr, key.named(name))
                            .and_then(binary_flag)
                            .map_err(|e| located(l, format!(".options {name}: {e}")))
                    };
                    if let Some(expr) = options.get("res2dw") {
                        self.passives.resistor_offsets_per_side = flag("res2dw", expr)?;
                    }
                    if let Some(expr) = options.get("wnflag") {
                        local_wnflag = Some(flag("wnflag", expr)?);
                    }
                    if let Some(expr) = options.get("scale") {
                        let scale = scope.value(expr, key).map_err(|e| {
                            located(l, format!("scale must be finite and positive ({e})"))
                        })?;
                        if !scale.is_finite() || scale <= 0. {
                            return Err(located(l, "scale must be finite and positive").into());
                        }
                        self.scale = Some(scale);
                    }
                    let mut options_text = scope
                        .group_values(&remaining, key)
                        .map_err(|e| located(l, e))?;
                    if self.reference {
                        if let Some(scale) = options.get("scale") {
                            write!(options_text, " scale={scale}")?;
                        }
                    }
                    if options.contains_key("temp") {
                        bound_temperature = None;
                        write!(options_text, " temp={:e}", lookup(&scope.env, "temper")?)?;
                    }
                    // Sampling replays the original options card in its own dialect.
                    if options.contains_key("tnom")
                        && self.spectre_hierarchy.is_none()
                        && (!self.reference || outer.is_empty())
                    {
                        write!(options_text, " tnom={:e}", scope.tnom)?;
                    }
                    if !options_text.is_empty() {
                        out.push(rendered(format!("{c} {}", options_text.trim())));
                    }
                }
                ".model" => {
                    let name = split(a).0.to_ascii_lowercase();
                    let kind = model_parts(a).0;
                    if table.bins.contains_key(&name) {
                        continue;
                    }
                    if ["w", "csw"].iter().any(|k| kind.eq_ignore_ascii_case(k)) {
                        if self.reference {
                            out.push(l.clone());
                        }
                        continue;
                    }
                    if let Some(kind) = passive::model_kind(kind) {
                        // Evaluate passive parameters only when an instance binds.
                        // Retain the type for lexical shadowing and zero-valued C.
                        out.push(rendered(format!(".model {name} {kind}")));
                    } else if let Some(Model::Diode(model)) = models.exact.get(&name) {
                        let mut text = model.text.clone();
                        if self.reference && scope.local_tnom && !model.has_tnom {
                            write!(text, " tnom={:e}", scope.tnom)?;
                        }
                        out.push(rendered(text));
                    } else if let Some(Model::Foundry(model)) = models.exact.get(&name) {
                        out.push(rendered(
                            self.router
                                .model(&name, model, &scope, scope_key.named(&name), l)
                                .map_err(|e| located(l, e))?,
                        ));
                    } else {
                        if !self.reference {
                            if let Some(card) = self
                                .psp(l)
                                .and_then(|t| t.bind(&scope, scope_key.named(&name)))
                            {
                                self.router
                                    .compiled
                                    .insert(scope.name(&name), Arc::new(card));
                                out.push(rendered(format!(".model {name} {kind}")));
                                continue;
                            }
                        }
                        // ngspice treats a subcircuit .option as global. For
                        // reference decks put the local default on the model.
                        let local_tnom = (self.reference
                            && outer
                                .first()
                                .is_some_and(|root| scope.tnom != root.scope.tnom)
                            && materializes_local_tnom(kind))
                        .then_some(scope.tnom);
                        out.push(rendered(
                            native_model(l, &scope.env, scope_key.named(&name), local_tnom)
                                .map_err(|e| located(l, e))?,
                        ));
                    }
                }
                _ if c.starts_with('q') && (bipolar || a.contains('=')) => {
                    let instance = if bipolar {
                        bipolar_instance(
                            &c,
                            a,
                            &frames,
                            dummy.as_ref().map(|(_, node)| node.as_str()),
                            key,
                            self.seed,
                        )
                        .map_err(|e| located(l, e))?
                    } else {
                        None
                    };
                    if let Some(text) = instance {
                        let name = split(&text).0;
                        if lines
                            .iter()
                            .any(|line| split(&line.text).0.eq_ignore_ascii_case(name))
                        {
                            return Err(located(
                                l,
                                format!("routed instance name collision: {name}"),
                            )
                            .into());
                        }
                        out.push(rendered(text));
                    } else {
                        let (pos, mut params) = instance::device_header(a)?;
                        if let Some(i) = params.iter().position(|(key, _)| key == "dtemp") {
                            if scope.value(&params[i].1, key.named("dtemp"))? != 0. {
                                return Err(located(l, "unsupported nonzero BJT dtemp").into());
                            }
                            params.remove(i);
                            out.push(rendered(instance_text(&c, &pos, params, &scope.env, key)?));
                            continue;
                        }
                        if let [(field, expr)] = params.as_slice() {
                            if field == "area" {
                                let area = scope
                                    .value(expr, key.named(field))
                                    .map_err(|e| located(l, e))?;
                                out.push(rendered(format!("{c} {} {area:e}", pos.join(" "))));
                                continue;
                            }
                        }
                        out.push(rendered(grouped()?));
                    }
                }
                _ if c.starts_with(['c', 'r'])
                    || c.starts_with('l')
                        && (a.contains('=')
                            || behavioral_resistance(a)
                            || self.sources.is_stepped(&c)) =>
                {
                    let card = self.passive(l, &frames, key).map_err(|e| located(l, e))?;
                    if self.hb_spectrum && !self.reference && c.starts_with('r') {
                        if let Some(branch) = card
                            .as_deref()
                            .and_then(|text| resistor::hb_branch(text, &scope, &self.globals, key))
                        {
                            self.extra.push((branch, l.source.clone()));
                            continue;
                        }
                    }
                    out.extend(card.map(rendered));
                }
                _ if c.starts_with('d')
                    && (a.contains('=')
                        || a.split_whitespace()
                            .nth(2)
                            .and_then(|name| Frame::model(&frames, &lowercase(name)))
                            .is_some_and(
                                |(m, _)| matches!(m, Model::Diode(d) if d.invalid.is_some()),
                            )) =>
                {
                    let text = instance::diode_text(&c, a, &frames, key, &mut self.passives)
                        .map_err(|e| located(l, e))?;
                    out.push(rendered(text));
                }
                _ if c.starts_with(['n', 'm']) => {
                    let (pos, mut defs) = mos_header(a, &frames)?;
                    self.bins.instance_wnflag |= defs.iter().any(|(k, _)| k == "wnflag");
                    if !self.reference && !defs.is_empty() {
                        let model = pos
                            .last()
                            .and_then(|name| Frame::declaration(&frames, name));
                        // These native CMC models expose Verilog-A $mfactor
                        // for SPICE M. Resolve the model in the instance scope.
                        if model.is_some_and(|(_, l)| cmc_mfactor(split(&l.text).1)) {
                            for (k, _) in &mut defs {
                                if k == "m" {
                                    *k = "$mfactor".into();
                                }
                            }
                        }
                    }
                    out.push(rendered(
                        instance_text(&c, &pos, defs, &scope.env, key)
                            .map_err(|e| located(l, e))?,
                    ));
                }
                _ if c.starts_with(['v', 'i', 'l']) && dialect_expression(a) => {
                    let ([p, n], rhs) = sources::prefix(a).map_err(|e| located(l, e))?;
                    let (kind, rest) = crate::cards::positional(rhs);
                    let rhs = if kind.eq_ignore_ascii_case("dc") {
                        rest
                    } else {
                        rhs
                    };
                    if c.starts_with(['v', 'i']) {
                        if let Some(bias) = scalar_ac_source(rhs, &scope.env, key)? {
                            out.push(rendered(format!("{c} {p} {n} {bias}")));
                            continue;
                        }
                    }
                    // A scalar source can contain a bare expression. Waveform
                    // and AC source cards retain their native argument grammar.
                    // The trial takes a copy of the draw key, so fallback replays independently.
                    match scope.value(rhs, key) {
                        Ok(x) => out.push(rendered(format!("{c} {p} {n} {x:e}"))),
                        Err(e) if e.is::<crate::expr::ExpressionTooDeep>() => {
                            return Err(located(l, e).into());
                        }
                        Err(_) => out.push(rendered(grouped()?)),
                    }
                }
                _ if dialect_expression(a) && a.contains(['{', '\'']) => {
                    out.push(rendered(grouped()?));
                }
                _ => out.push(l.clone()),
            }
        }
        conditions.finish()?;
        // Temperature discovery can skip entire subtrees. Only a complete
        // device pass can diagnose unmatched paths and unavailable views.
        if outer.is_empty() && !self.collecting_temperature {
            if let Some(resolver) = self.views.take() {
                let mut plan = resolver.finish()?;
                plan.require_available()?;
                plan.record_inputs(&mut self.inputs);
                plan.warn();
            } else if let Some(plan) = &b.swaps {
                plan.record_inputs(&mut self.inputs);
            }
        }
        // Passives have already used the root binding. Supply the same value
        // to the solver when no temperature directive selected it.
        if let Some(temp) = bound_temperature {
            out.push(SpiceLine {
                text: if self.ngspice {
                    format!(".temp {temp:e}")
                } else {
                    format!(".option temp={temp:e}")
                },
                source: None,
            });
        }
        if !models.exact.is_empty() || local_wnflag.is_some() {
            let table = shared.unwrap_or_else(|| {
                local_table.shadows = local_models
                    .exact
                    .into_keys()
                    .filter(|k| !local_table.bins.contains_key(k))
                    .collect();
                Arc::new(local_table)
            });
            self.bins
                .register(scope, table, local, b.functions.clone(), local_wnflag);
        }
        out.extend(definitions.into_inner().lines);
        Ok(subcircuits::Rendered {
            multiplier,
            reusable: self.model_cache.is_some()
                && b.children.is_empty()
                && subcircuits::mos_wrapper(lines),
        })
    }
}

#[cfg(test)]
mod cosim_project_tests;
#[cfg(test)]
mod router_tests;

#[cfg(test)]
mod transient_optimization_tests {
    use super::*;

    fn point(
        text: &str,
        probes: &[crate::deck::Probe],
        rc: bool,
    ) -> Result<(SpiceDeck, OptimizationStats)> {
        optimized_point(text, probes, true, rc)
    }

    fn optimized_point(
        text: &str,
        probes: &[crate::deck::Probe],
        fold: bool,
        rc: bool,
    ) -> Result<(SpiceDeck, OptimizationStats)> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("fold.sp");
        std::fs::write(&path, format!("fold\n{text}\n.tran 1n 10n\n.end\n"))?;
        let cards = Cards::load(&path)?;
        let mut template = Template::new(&cards, 0)?;
        let mut opts = TransientOptions::new(fold, rc.then_some(1e9), 1, None);
        opts.protect_outputs(probes, false);
        template.enable_optimizations(opts)?;
        let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
        Ok((deck, template.take_optimizations(0)?))
    }

    fn mx_point(
        text: &str,
        probes: &[crate::deck::Probe],
    ) -> Result<(SpiceDeck, OptimizationStats)> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("mx.sp");
        std::fs::write(&path, format!("mx\n{text}\n.tran 1n 10n\n.end\n"))?;
        let cards = Cards::load(&path)?;
        let mut template = Template::new(&cards, 0)?;
        let mut opts = TransientOptions::new(true, Some(1e10), 1, None);
        opts.enable_mx_lumping(true, false);
        opts.protect_outputs(probes, false);
        template.enable_optimizations(opts)?;
        let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
        Ok((deck, template.take_optimizations(0)?))
    }

    #[test]
    fn mx_lumping_requires_explicit_preset_and_reduced_newton() {
        // Folding and an explicit --rc-fmax alone also describe ax.
        let mut options = TransientOptions::new(true, Some(1e10), 1, None);
        assert!(!options.lump_caps);
        options.enable_mx_lumping(false, true);
        assert!(!options.lump_caps && !options.profile_lumping);
        options.enable_mx_lumping(true, true);
        assert!(options.lump_caps && options.profile_lumping);
    }

    #[test]
    fn mx_lumping_preserves_probes_mim_sensitive_and_floating_nodes() -> Result<()> {
        let mut text = String::from(
            ".model nch nmos level=1\nMa a 0 0 0 nch l=150n\nCa a 0 10p\n.save v(saved)\n",
        );
        for n in [
            "out", "saved", "vTopp3", "vTopn3", "mycomp", "big", "plate", "small",
        ] {
            let value = if n == "big" { "20f" } else { "2f" };
            writeln!(
                text,
                "M{n} {n} 0 0 0 nch l=0.15u\nCg{n} {n} 0 10p\nCedge{n} a {n} {value}"
            )
            .unwrap();
        }
        text.push_str(".subckt cap_mim p n\nC1 p n 10p\n.ends\nX1 plate 0 cap_mim\n");
        // Both terminals must stay in the deck so TICER cannot move the
        // passives into a separate stamping network before inspection.
        text.push_str(
            "Ifloat floated 0 0\nIguard island 0 0\nRf floated island 1\nCf floated 0 1p\nCedgex floated a 1f\n",
        );
        let (deck, stats) = mx_point(&text, &[crate::deck::Probe::parse("v(out)")?])?;
        assert_eq!(stats.eliminated, 0);
        assert_eq!(stats.lumped_caps, 1);
        assert!(!deck.elements().iter().any(|e| e.name == "cedgesmall"));
        for n in [
            "out", "saved", "vtopp3", "vtopn3", "mycomp", "big", "plate", "x",
        ] {
            assert!(deck
                .elements()
                .iter()
                .any(|e| e.name == format!("cedge{n}")));
        }
        Ok(())
    }

    #[test]
    fn mx_lumping_cmos_channels_exclude_gates_bulk_and_weak_storage() -> Result<()> {
        let chain = ".model nch nmos level=1
.model pch pmos level=1
Vdd rail 0 1
Vin input 0 0
Mn1 a input 0 0 nch l=150n
Mp1 a input rail rail pch l=150n
Mn2 b a 0 0 nch l=150n
Mp2 b a rail rail pch l=150n
Ca a 0 1p
Cb b 0 1p
Cdust a b 1f";
        // No extracted resistors are needed to reach either inverter output.
        let (deck, stats) = mx_point(chain, &[])?;
        assert_eq!(stats.lumped_caps, 1);
        assert_eq!(stats.eliminated, 0);
        assert!(stats.network.is_none());
        assert_eq!(
            deck.elements()
                .iter()
                .filter(|e| e.name.starts_with("cmxlump"))
                .count(),
            2
        );
        assert!(!deck.elements().iter().any(|e| e.name == "cdust"));

        let sky = SKY.replace("l=1u", "l=0.15u");
        let mut text =
            format!("{chain}\n{sky}\nVs s 0 0\nCd d 0 1p\nCsky d a 1f\nCg g 0 1p\nCgate g a 1f\n");
        text.push_str(
            "Mstore a floating 0 bulk nch l=150n\nRweak stored 0 1e12\nRlimit driven 0 1e8\n",
        );
        for node in ["floating", "bulk", "stored", "driven"] {
            writeln!(
                text,
                "M{node} b {node} 0 0 nch l=150n\nCload{node} {node} 0 1p\nC{node} {node} a 1f"
            )
            .unwrap();
        }
        let (deck, stats) = mx_point(&text, &[])?;
        assert_eq!(stats.lumped_caps, 2);
        let has = |name| deck.elements().iter().any(|e| e.name == name);
        assert!(!has("cdust") && !has("csky"));
        for name in ["cgate", "cfloating", "cbulk", "cstored", "cdriven"] {
            assert!(has(name), "{name}");
        }
        Ok(())
    }

    #[test]
    fn mx_lumping_reduces_sky130_cmos_dust_with_zero_pex_edges() -> Result<()> {
        // Two inverter outputs with 0.4 fF each of gate-drain overlap.
        // PEX rounds some edges to zero and omits the MOS pin loads.
        let text = ".option scale=1u
.subckt sky130_fd_pr__nfet_01v8 d g s b w=1 l=0.15
Mn d g s b nch w={w} l={l}
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u cgdo=2e-10
.ends
.subckt sky130_fd_pr__pfet_01v8 d g s b w=1 l=0.15
Mp d g s b pch w={w} l={l}
.model pch.1 pmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u cgdo=2e-10
.ends
Vdd rail 0 1.8
Xna a 0 0 0 sky130_fd_pr__nfet_01v8
Xpa a 0 rail rail sky130_fd_pr__pfet_01v8
Xnb b 0 0 0 sky130_fd_pr__nfet_01v8
Xpb b 0 rail rail sky130_fd_pr__pfet_01v8
Czero a b 0
Cdust a b 0.01f";
        let (deck, stats) = mx_point(text, &[])?;
        assert_eq!((stats.coupling_caps, stats.lumped_caps), (1, 1));
        assert!(!deck.elements().iter().any(|e| e.name == "cdust"));
        for node in ["a", "b"] {
            assert!(deck.elements().iter().any(|e| {
                e.name.starts_with("cmxlump")
                    && e.nodes == [node, "0"]
                    && crate::expr::scalar(&e.args[0]).is_ok_and(|c| (c - 1e-17).abs() < 1e-30)
            }));
        }
        for guarded in [
            text.replace("0.01f", "0.013f"),
            text.replace("cgdo=2e-10", "cgdo=0"),
            text.replace(" b ", " analog/cmp "),
            text.replace(" b ", " analog/out "),
        ] {
            assert_eq!(mx_point(&guarded, &[])?.1.lumped_caps, 0);
        }
        assert_eq!(
            mx_point(text, &[crate::deck::Probe::parse("v(a)")?])?
                .1
                .lumped_caps,
            0
        );
        Ok(())
    }

    #[test]
    fn mx_lumping_uses_strict_cmos_budget_for_long_inverters() -> Result<()> {
        let text = ".model n nmos level=1
.model p pmos level=1
Vdd rail 0 1
Mn a in 0 0 n l=0.5u
Mp a in rail rail p l=0.5u
Mn2 b a 0 0 n l=150n
Mp2 b a rail rail p l=150n
Ca a 0 991f
Cb b 0 990f
Cedge a b 10f";
        assert_eq!(mx_point(text, &[])?.1.lumped_caps, 0);
        let below = text.replace("990f", "991f");
        assert_eq!(mx_point(&below, &[])?.1.lumped_caps, 1);
        let mixed = below.replace("Mp a in", "Mp a bias");
        assert_eq!(mx_point(&mixed, &[])?.1.lumped_caps, 0);
        Ok(())
    }

    #[test]
    fn mx_lumping_requires_less_than_one_percent_at_both_ends() -> Result<()> {
        let text = "Va a 0 1
Vb b 0 0
Vc c 0 0
Ca a 0 2p
Cb b 0 990f
Cc c 0 991f
Climit a b 10f
Cbelow a c 10f";
        // Voltage source pins are analog even for edges below the old 1% limit.
        let (deck, stats) = mx_point(text, &[])?;
        assert_eq!(stats.lumped_caps, 0);
        for name in ["climit", "cbelow"] {
            assert!(deck.elements().iter().any(|e| e.name == name));
        }
        Ok(())
    }

    #[test]
    fn mx_lumping_requires_only_minimum_length_pins_at_both_ends() -> Result<()> {
        let src = ".model nch nmos level=1
.option scale=1u
Ma a 0 0 0 nch l=0.15
Mb b a 0 0 nch l=0.15
Ca a 0 97f
Cb b 0 97f
Cedge a b 3f";
        assert_eq!(mx_point(src, &[])?.1.lumped_caps, 1);
        for pin in ["a", "b"] {
            let above = src.replace(&format!("{pin} 0 97f"), &format!("{pin} 0 96f"));
            assert_eq!(mx_point(&above, &[])?.1.lumped_caps, 0);
        }
        for extra in [
            "Mlong a 0 0 0 nch l=0.16",
            "Munknown b 0 0 0 nch",
            "Mlong x b 0 0 nch l=0.15001",
            "Vbias a 0 1",
            "Ianalog b 0 1u",
            "Ranalog a 0 1k",
            "Cmim b 0 1p",
            ".subckt cap_mim p n\nC1 p n 10p\n.ends\nX1 b 0 cap_mim",
        ] {
            assert_eq!(
                mx_point(&format!("{src}\n{extra}"), &[])?.1.lumped_caps,
                0,
                "{extra}"
            );
        }
        for probe in ["v(a)", "v(b)", "i(ma)", "i(cedge)"] {
            assert_eq!(
                mx_point(src, &[crate::deck::Probe::parse(probe)?])?
                    .1
                    .lumped_caps,
                0,
                "{probe}"
            );
        }
        Ok(())
    }

    #[test]
    fn mx_lumping_respects_both_budgets_and_scoped_multiplicity() -> Result<()> {
        // With m=2, five edges use 40 of 270 fF at a. A sixth exceeds 15%.
        let mut text = String::from(".model nch nmos level=1\n.subckt dust p n\nCc (p,n) 4f\n.ends\nMa a 0 0 0 nch l=150n\nCa a 0 222f\n");
        for i in 0..6 {
            writeln!(
                text,
                "M{i} b{i} 0 0 0 nch l=150n\nCg{i} b{i} 0 1p\nX{i} a b{i} dust m=2"
            )
            .unwrap();
        }
        text.push_str("Rmid other mid 1\nRend mid 0 1\nCend mid 0 1e-18\n");
        let (deck, stats) = mx_point(&text, &[])?;
        assert_eq!((stats.coupling_caps, stats.lumped_caps), (6, 5));
        let mut shunts = BTreeMap::new();
        for e in deck
            .elements()
            .iter()
            .filter(|e| e.name.contains("cmxlump"))
        {
            assert_eq!(e.nodes[1], "0");
            shunts.insert(e.nodes[0].clone(), crate::expr::scalar(&e.args[0])?);
        }
        assert_eq!(shunts.len(), 6);
        assert!((shunts["a"] - 40e-15).abs() < 1e-28);
        for i in 0..5 {
            assert!((shunts[&format!("b{i}")] - 8e-15).abs() < 1e-28);
        }
        Ok(())
    }

    const CAPS: &str = ".subckt cap_mim p n w=1 dtemp=0 temp=27 init=0
Cunit p a {w*1p} ic={init}
Rvia a n 10
.ends
X1 in 0 cap_mim w={1+1} m=2
X2 in 0 cap_mim w=2 m=3";

    #[test]
    fn static_merge_mim_comma_ground_is_not_a_series_junction() -> Result<()> {
        let src = ".subckt cap_mim p n
R1 0, p 1000
R2 0, n 1000
C1 p n 1p
.ends
V1 in 0 1
X1 in out cap_mim
X2 in out cap_mim";
        let (deck, stats) = point(src, &[], false)?;
        assert_eq!(stats.caps, 1);
        assert!(deck.libraries.is_empty());
        // Only built-in passive elements and one DC source.
        let mut circuit = unsafe { deck.build_circuit()? };
        let op = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        assert_eq!(op[circuit.node("out").unwrap().0], 0.);
        let tapped = src.replace("0,", "mid,").replace("C1 p n", "C1 mid, n");
        assert_eq!(point(&tapped, &[], false)?.0.elements().len(), 4);
        Ok(())
    }

    #[test]
    fn parallel_caps_use_flat_terminals_and_apply_multiplicity_once() -> Result<()> {
        let src = ".subckt load p n unit=1p
C1 (p,n) unit
.ends
V1 in 0 1
X1 in 0 load m=2
C2 in 0 3p
C3 0 in 1p
C4 in 0 5p ic=0
C5 in 0 7p";
        let probe = crate::deck::Probe::parse("i(c5)")?;
        for rc in [false, true] {
            let (deck, stats) = point(src, std::slice::from_ref(&probe), rc)?;
            assert_eq!((stats.parallel_caps, stats.floating_stubs), (2, 0));
            let caps: Vec<_> = deck.elements().iter().filter(|e| e.kind == 'c').collect();
            assert_eq!(caps.len(), 3);
            assert_eq!(caps[0].name, "x1.c1");
            assert!((crate::expr::scalar(&caps[0].args[0])? - 6e-12).abs() < 1e-26);
            assert_eq!(caps[1].name, "c4");
            assert_eq!(caps[2].name, "c5");
        }
        Ok(())
    }

    #[test]
    fn floating_cap_prune_requires_one_branch_and_no_observer() -> Result<()> {
        let src = ".subckt cell p
Cport p 0 1p
.ends
V1 in 0 1
X1 tap cell
Cdead in stub 1p
Cdead2 in stub 2p
Csave in saved 1p
.save v(saved)
Cprobe in seen 1p
Cinit in init 1p ic=1
Cweak in weak 1p
Rweak weak 0 1e15
Cleft in mid 1p
Cright mid 0 1p
Crail in 0 1p";
        let probe = crate::deck::Probe::parse("v(seen)")?;
        for rc in [false, true] {
            let (deck, stats) = point(src, std::slice::from_ref(&probe), rc)?;
            assert_eq!((stats.parallel_caps, stats.floating_stubs), (1, 1));
            assert_eq!(deck.elements().len(), 10);
            assert!(deck.elements().iter().all(|e| !e.name.starts_with("cdead")));
        }
        let (deck, stats) = optimized_point(src, &[probe], false, true)?;
        assert_eq!((stats.parallel_caps, stats.floating_stubs), (0, 0));
        assert_eq!(deck.elements().len(), 12);
        Ok(())
    }

    #[test]
    fn floating_cap_prune_preserves_declared_and_measured_nodes() -> Result<()> {
        for guard in [
            ".ic v(tap)=1",
            ".nodeset v(tap)=1",
            ".global tap",
            ".meas tran sample find v(tap) at=1n",
            ".four 1G v(tap)",
            ".soa v(tap) 1",
            "B1 out 0 v={v(tap)}",
        ] {
            let src = format!("V1 in 0 1\nC1 in tap 1p\n{guard}");
            let (deck, stats) = point(&src, &[], false)?;
            assert_eq!(stats.floating_stubs, 0, "{guard}");
            assert!(deck.elements().iter().any(|e| e.name == "c1"), "{guard}");
        }
        Ok(())
    }

    #[test]
    fn inline_ticer_uses_merged_caps_and_omits_pruned_stubs() -> Result<()> {
        let src = "V1 in 0 1
R1 in a 10
R2 a out 10
C1 out 0 1p
C2 out 0 2p
C3 out dangling 1p";
        let probe = crate::deck::Probe::parse("v(out)")?;
        let (deck, stats) = point(src, &[probe], true)?;
        assert_eq!((stats.parallel_caps, stats.floating_stubs), (1, 1));
        assert_eq!(stats.eliminated, 1);
        assert_eq!(deck.elements().len(), 1);
        let mut net = Vec::new();
        stats.network.unwrap().write_spice(&mut net)?;
        let net = String::from_utf8(net)?;
        assert!(!net.contains("dangling"));
        let cap = net.lines().find(|line| line.starts_with('C')).unwrap();
        assert!((mim_branch(cap).unwrap().3 - 3e-12).abs() < 1e-26);
        Ok(())
    }

    #[test]
    fn static_merge_mim_scales_plate_via_and_storage_together() -> Result<()> {
        let src = ".subckt sky130_fd_pr__cap_mim_m3_1 p n w=2
Cplate p a {w*1p} m=2
Rplate a b 0.125 m=2
Rvia n b 0.0625
.ends
X1 in 0 sky130_fd_pr__cap_mim_m3_1 m=128
X2 in 0 sky130_fd_pr__cap_mim_m3_1 m=384";
        let (deck, stats) = point(src, &[], false)?;
        assert_eq!((stats.cap_count, stats.caps), (2, 1));
        let [cap, series] = deck.elements() else {
            panic!("expected a series RC pair")
        };
        assert_eq!(cap.nodes, ["in", "x1.a"]);
        assert_eq!(series.nodes, ["x1.a", "0"]);
        assert_eq!(crate::expr::scalar(&cap.args[0])?, 4e-12 * 512.);
        assert_eq!(
            crate::expr::scalar(&series.args[0])?,
            (0.125 / 2. + 0.0625) / 512.
        );

        let (deck, stats) = point(&src.replace("Rvia", "Ctap b n 1p\nRvia"), &[], false)?;
        assert_eq!(stats.caps, 1);
        assert_eq!(deck.elements().len(), 4);
        for i in [1, 3] {
            assert_eq!(
                crate::expr::scalar(&deck.elements()[i].args[0])?,
                0.0625 / 512.
            );
        }
        let (_, stats) = point(src, &[crate::deck::Probe::parse("v(x1.b)")?], false)?;
        assert_eq!(stats.caps, 0);
        Ok(())
    }

    #[test]
    fn static_merge_elides_shorted_mim_before_grouping() -> Result<()> {
        let src = ".subckt sky130_fd_pr__cap_mim_m3_1 p n
Cplate p a 2p
Rplate a b 0.031
Rvia n b 0.016
.ends
X1 VSS vss sky130_fd_pr__cap_mim_m3_1 m=644
X2 vss vss sky130_fd_pr__cap_mim_m3_1 m=644
Xload out vss sky130_fd_pr__cap_mim_m3_1";
        for rc in [false, true] {
            let (deck, stats) = point(src, &[], rc)?;
            assert_eq!((stats.cap_count, stats.caps), (3, 2));
            assert_eq!(deck.elements().len(), 3);
            assert!(deck.elements().iter().all(|e| e.name.starts_with("xload.")));
        }
        let probe = crate::deck::Probe::parse("v(x1.a)")?;
        let (deck, stats) = point(src, &[probe], false)?;
        assert_eq!(stats.caps, 1);
        assert_eq!(deck.elements().len(), 6);
        Ok(())
    }

    #[test]
    fn static_merge_preserves_shorted_mim_with_third_terminal() -> Result<()> {
        for rail in ["0", "bias"] {
            let src = format!(
                ".global bias
.subckt cap_mim p n
Cplate p a 2p
Rvia a n 1
Cside a {rail} 1p
.ends
X1 vss vss cap_mim"
            );
            let (deck, stats) = point(&src, &[], false)?;
            assert_eq!(stats.caps, 0);
            assert_eq!(deck.elements().len(), 3);
        }
        Ok(())
    }

    const SKY: &str = ".subckt sky130_fd_pr__nfet_01v8 d g s b w=1u l=1u nf=1 mult=1 ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 sc=0 temp=27
Mcore d g s b nch w={w} l={l} nf={nf} ad={ad} as={as} pd={pd} ps={ps} sa={sa} sb={sb} sd={sd} sc={sc} temp={temp} m={mult}
.model nch.1 nmos lmin=0 lmax=2u wmin=0 wmax=2u
+ level=54 vth0=0.4
.model nch.2 nmos lmin=0 lmax=2u wmin=2u wmax=4u
+ level=54 vth0=0.5
.ends
X1 d g s 0 sky130_fd_pr__nfet_01v8 w={0.5u+0.5u} mult=2
X2 d g s 0 sky130_fd_pr__nfet_01v8 w=1u mult=3";

    #[test]
    fn static_merge_sky130_resolved_bin_and_copies() -> Result<()> {
        let (deck, stats) = point(SKY, &[], false)?;
        assert_eq!(stats.mos, 1);
        assert_eq!(deck.elements().len(), 1);
        let args = &deck.elements()[0].args;
        assert_eq!(&args[args.len() - 2], "m");
        assert_eq!(crate::expr::scalar(args.last().unwrap())?, 5.);
        let inherited = SKY
            .replace(" m={mult}", "")
            .replace(" mult=2", " m=2")
            .replace(" mult=3", " m=3");
        let (deck, stats) = point(&inherited, &[], false)?;
        assert_eq!(stats.mos, 1);
        assert_eq!(
            crate::expr::scalar(deck.elements()[0].args.last().unwrap())?,
            5.
        );
        Ok(())
    }

    #[test]
    fn static_merge_sky130_checks_only_selected_bin_dependencies() -> Result<()> {
        let src = SKY
            .replace("nch", "sky130_fd_pr__nfet_01v8__model")
            .replace("mult=3", "mult=2")
            .replace("vth0=0.5", "vth0={0.5*mult}");
        assert_eq!(point(&src, &[], false)?.1.mos, 1);
        let selected = src
            .replace("wmin=2u", "wmin=0")
            .replace("wmax=2u", "wmax=0.5u");
        assert_eq!(point(&selected, &[], false)?.1.mos, 0);
        Ok(())
    }

    #[test]
    fn static_merge_sky130_nominal_mismatch_terms_only() -> Result<()> {
        // The PDK leaves mult in the bin's mismatch formula even at TT.
        // It is a model input, not a second primitive multiplier.
        let src = SKY
            .replace("nch", "sky130_fd_pr__nfet_01v8__model")
            .replace(" m={mult}", "")
            .replace("mult=3", "mult=2")
            .replace(
                "vth0=0.4",
                "vth0={0.4+vth0_slope_spectre*(0.1/sqrt(l*w*mult))}",
            );
        let nominal = format!(".param vth0_slope_spectre=0\n{src}");
        let (deck, stats) = point(&nominal, &[], false)?;
        assert_eq!(stats.mos, 1);
        assert_eq!(
            crate::expr::scalar(deck.elements()[0].args.last().unwrap())?,
            2.
        );
        for guarded in [
            nominal.replace("spectre=0", "spectre=1"),
            nominal.replace("0.4+", "0.4*mult+"),
            nominal.replace("level=54 vth0=", "level=54 tox={1n*mult} vth0="),
        ] {
            assert_eq!(point(&guarded, &[], false)?.1.mos, 0, "{guarded}");
        }
        Ok(())
    }

    #[test]
    fn static_merge_sky130_rejects_dependencies_and_observations() -> Result<()> {
        for change in [
            "w=3u", "l=0.5u", "nf=2", "ad=1p", "as=1p", "pd=1u", "ps=1u", "sa=1u", "sb=1u",
            "sd=1u", "sc=1u", "temp=28",
        ] {
            let src = SKY.replace("w=1u mult=3", &format!("{change} mult=3"));
            assert_eq!(point(&src, &[], false)?.1.mos, 0, "{change}");
        }
        for src in [
            SKY.replace("X2 d g s", "X2 s g d"),
            SKY.replace("m={mult}", "m={2*mult}"),
            SKY.replace("w={w}", "w={w*mult/mult}"),
            SKY.replace("vth0=0.4", "vth0={0.4+mult}")
                .replace("mult=3", "mult=2"),
            format!("{SKY}\n.param mc_mm_switch=1"),
            format!("{SKY}\nV1 g 0 1\n.noise v(d) v1 dec 2 1 1k"),
            format!("{SKY}\n.save @x2.mcore[id]"),
        ] {
            assert_eq!(point(&src, &[], false)?.1.mos, 0, "{src}");
        }
        for probe in ["i(x1)", "i(x2.mcore)"] {
            assert_eq!(
                point(SKY, &[crate::deck::Probe::parse(probe)?], false)?
                    .1
                    .mos,
                0
            );
        }
        Ok(())
    }

    #[test]
    fn static_merge_preserves_order_all_params_and_series_network() -> Result<()> {
        let src = format!(
            "{CAPS}
X3 0 in cap_mim w=2
X4 in 0 cap_mim w=2 dtemp=1
X5 in 0 cap_mim w=2 temp=28
X6 in 0 cap_mim w=2 init=1
X7 in 0 cap_mim w=3"
        );
        let (deck, stats) = point(&src, &[], false)?;
        assert_eq!((stats.cap_count, stats.caps), (7, 1));
        assert_eq!(deck.elements().len(), 12);
        assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 1e-11);
        assert_eq!(crate::expr::scalar(&deck.elements()[1].args[0])?, 2.);
        Ok(())
    }

    #[test]
    fn static_merge_skips_mismatch_noise_ic_sensitivity_and_probes() -> Result<()> {
        for guard in [
            ".param MC_MM_SWITCH={2-1}",
            ".ic v(in)=1",
            ".sens v(in)",
            ".noise v(in) v1 dec 2 1 1k",
            ".trannoise fmax=1G",
            ".pnoise v(in) dec 2 1 1k",
            ".save @x2.cunit[i]",
            ".probe i(x1.rvia)",
            ".save v(in)\n+ i(x2.rvia)",
            ".option savecurrents",
        ] {
            let src = format!("V1 in 0 1\n{CAPS}\n{guard}");
            assert_eq!(point(&src, &[], false)?.1.caps, 0, "{guard}");
        }
        for probe in ["i(x2.rvia)", "v(x1.a)"] {
            assert_eq!(
                point(CAPS, &[crate::deck::Probe::parse(probe)?], false)?
                    .1
                    .caps,
                0
            );
        }
        let dependent = CAPS
            .replace("w=1 dtemp", "mult=1 w=1 dtemp")
            .replace("w*1p", "w*1p*mult");
        assert_eq!(point(&dependent, &[], false)?.1.caps, 0);
        Ok(())
    }

    #[test]
    fn static_merge_mos_compares_fingers_model_and_bias() -> Result<()> {
        let src = ".model nch nmos level=1
.model other nmos level=1
M1 d g 0 0 nch w=1u l=2u m=2
M2 d g 0 0 nch l={1u+1u} w=1u m=3
M3 d g 0 0 nch w=1u l=2u nf=2
M4 d g 0 0 nch w=1u l=2u dtemp=1
M5 d g 0 0 other w=1u l=2u
M6 0 g d 0 nch w=1u l=2u";
        let (deck, stats) = point(src, &[], false)?;
        assert_eq!(stats.mos, 1);
        let args = &deck.elements()[0].args;
        assert_eq!(crate::expr::scalar(&args[args.len() - 1])?, 5.);
        assert_eq!(
            point(src, &[crate::deck::Probe::parse("i(m1)")?], false)?
                .1
                .mos,
            0
        );
        let (multi, stats) = point(&src.replace(" m=", " mult="), &[], false)?;
        assert_eq!(stats.mos, 1);
        let args = &multi.elements()[0].args;
        assert_eq!(args[args.len() - 2], "m");
        assert_eq!(crate::expr::scalar(args.last().unwrap())?, 5.);
        let wrapper = ".model nch nmos level=1
.subckt fet d g mult=1
M1 d g 0 0 nch w={mult*1u}
.ends
X1 d g fet
X2 d g fet";
        assert_eq!(point(wrapper, &[], false)?.1.mos, 0);
        let arbitrary = ".model custom generic_device
M1 d g 0 0 custom
M2 d g 0 0 custom";
        assert_eq!(point(arbitrary, &[], false)?.1.mos, 0);
        Ok(())
    }

    #[test]
    fn inline_ticer_combines_unannotated_extraction_and_host_passives() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("host.sp");
        let dspf = dir.0.join("net.dspf");
        std::fs::write(
            &path,
            "host\nV1 in 0 1\nR1 in a 10\nR2 a tap 10\nCload out 0 1p\n.tran 1n 10n",
        )?;
        std::fs::write(&dspf, ".subckt rc tap out\nR3 tap b 10\nR4 b out 10\n.ends")?;
        let cards = Cards::load(&path)?;
        let rc = Arc::new(crate::rc::Network::load(&dspf)?);
        assert!(!rc.needs_binding());
        let mut template = Template::new(&cards, 0)?;
        template.enable_optimizations(TransientOptions::new(false, Some(1e9), 1, Some(rc)))?;
        let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
        let stats = template.take_optimizations(0)?;
        assert_eq!(deck.elements().len(), 1);
        assert_eq!((stats.eliminated, stats.branches), (2, (5, 3)));
        assert_eq!(stats.network.unwrap().resistances().count(), 2);
        Ok(())
    }

    #[test]
    fn inline_ticer_preserves_device_ports_and_requested_nodes() -> Result<()> {
        let src = ".model nch nmos level=1
.subckt cap_mim p n
Cunit p n 1p
.ends
V1 in 0 1
R1 in mid 10
R2 mid tap 10
R3 tap gate 10
R4 gate held 10
R5 held mim 10
R6 mim 0 10
M1 in gate 0 0 nch
X1 mim 0 cap_mim
.ic v(held)=1";
        let probe = crate::deck::Probe::parse("v(tap)")?;
        let (_, stats) = point(src, &[probe], true)?;
        assert_eq!(stats.eliminated, 1);
        let rc = stats.network.unwrap();
        let nodes: BTreeSet<_> = rc.resistances().flat_map(|(a, b, _)| [a, b]).collect();
        assert_eq!(
            nodes,
            BTreeSet::from(["in", "tap", "gate", "held", "mim", "0"])
        );
        Ok(())
    }
}

#[cfg(test)]
mod parameter_diagnostics {
    use super::*;

    #[test]
    fn nested_temperature_include_preserves_list_origin_and_signed_zero() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("nested.sp");
        std::fs::write(
            &path,
            "corners
.if 1
.include outer.inc
.else
.include absent.inc
.endif
.step param gain list 0 1
V1 out 0 {temper}
.alter replacement
.if gain
.include other.inc
.endif",
        )?;
        std::fs::write(dir.0.join("outer.inc"), ".if 1\n.include inner.inc\n.endif")?;
        for name in ["inner.inc", "other.inc"] {
            std::fs::write(dir.0.join(name), ".temp -0.0 25")?;
        }
        let cards = Cards::load(&path)?;
        let plan = Template::new(&cards, 0)?;
        assert_eq!(plan.axes(), ["alter", "temp", "gain"]);
        assert_eq!(plan.point_count(), 8);
        for (i, temp) in [-0.0_f64, -0., 25., 25., -0.].into_iter().enumerate() {
            let deck = plan.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(
                deck.options["temp"].parse::<f64>()?.to_bits(),
                temp.to_bits()
            );
        }
        // Matching text in another file may refer to different declarations.
        let error = plan.elaborate(5, &mut BTreeSet::new()).err().unwrap();
        assert!(error.to_string().contains("conditional .temp list changes"));
        Ok(())
    }

    #[test]
    fn temperature_sync_emits_only_the_bound_temperature() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("temperature.sp");
        for (directives, expected) in [
            ("", None),
            (".if 1\n.param gain=2\n.endif", None),
            (".param temper=-0.0", Some(-0.0_f64)),
            (".step param temper list 85", Some(85.)),
            (".param temper=85\n.temp 20", Some(20.)),
            (".param temper=85\n.options tnom=35 TEMP = 45", Some(45.)),
        ] {
            std::fs::write(&path, format!("binding\n{directives}\nR1 a 0 1k tc1=.01"))?;
            let cards = Cards::load(&path)?;
            let template = Template::new(&cards, 0)?;
            for ngspice in [false, true] {
                let lines =
                    template.render_reference(0, &cards, &mut BTreeSet::new(), None, ngspice)?;
                let mut temperatures = Vec::new();
                for line in lines.iter() {
                    let (cmd, args) = split(&line.text);
                    if let Some(temp) = temperature_options(cmd, args)?.get("temp") {
                        if directives == ".param temper=-0.0" {
                            assert_eq!(cmd, if ngspice { ".temp" } else { ".option" });
                        }
                        temperatures.push(temp.parse::<f64>()?.to_bits());
                    }
                }
                assert_eq!(
                    temperatures,
                    expected.map(f64::to_bits).as_slice(),
                    "{directives}"
                );
            }
        }
        Ok(())
    }

    fn elaborate(path: &Path) -> Result<SpiceDeck> {
        let cards = Cards::load(path)?;
        Ok(Template::new(&cards, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0)
    }

    #[test]
    fn spice_units_in_parameters_and_native_cards() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("units.sp");
        for expr in ["rail", "max(rail, 1V)"] {
            std::fs::write(
                &path,
                format!(
                    "units
.param rail=3.3V r=10kOhm c=1.5uF t=20ns
.param x={{1E-3MeGohms+2M}} dist=3Mil
V1 3V 0 {{{expr}}}
R1 3V out 10kohm
C1 out 0 1.5uF
.tran 20ns 1e-3ms"
                ),
            )?;
            let deck = elaborate(&path)?;
            for (key, expected) in [
                ("rail", 3.3_f64),
                ("r", 1e4),
                ("c", 1.5e-6),
                ("t", 2e-8),
                ("x", 1000.002),
                ("dist", 76.2e-6),
            ] {
                assert_eq!(deck.parameters[key].to_bits(), expected.to_bits(), "{key}");
            }
            assert_eq!(deck.tran, Some((20e-9, 1e-6)));
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[0].args),
                Some(3.3)
            );
            assert_eq!(deck.elements()[0].nodes[0], "3v");
            if expr == "rail" {
                let direct = parse_spice_file(&path)?;
                assert_eq!(direct.parameters, deck.parameters);
                assert_eq!(direct.tran, deck.tran);
            }
        }
        Ok(())
    }

    #[test]
    fn standalone_a_diagnostics_name_the_spice_value_and_source() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("deck.sp");
        let include = dir.0.join("values.inc");
        std::fs::write(&path, "units\n.include values.inc\nV1 out 0 1")?;
        for (card, literal) in [
            ("C1 out 0 1000a", "1000a"),
            ("I1 out 0 DC 1A", "1A"),
            (".param x={2+1E-3A}", "1E-3A"),
            ("B1 n 0 V={max(1a,2)}", "1a"),
            (".tran 1a 1n", "1a"),
        ] {
            std::fs::write(&include, format!("* values\n{card}"))?;
            for result in [elaborate(&path), parse_spice_file(&path)] {
                let error = result.expect_err(card).to_string();
                assert!(
                    error.contains(&format!("{}:2:", include.display())),
                    "{error}"
                );
                for hint in [literal, "ambiguous", "1e-18 (atto)", "1amp (ampere)"] {
                    assert!(error.contains(hint), "{error}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn explicit_spice_currents_and_measurement_amperes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("units.sp");
        let text = "units
.param bias=1amp step=1mA
I1 1A 0 1amp
I2 1A 0 1mA";
        std::fs::write(&path, text)?;
        let direct = parse_spice_file(&path)?;
        std::fs::write(
            &path,
            format!("{text}\n.meas dc sample FIND V(1A) AT=1E-3A"),
        )?;
        for deck in [direct, elaborate(&path)?] {
            assert_eq!(deck.parameters["bias"], 1.);
            assert_eq!(deck.parameters["step"], 0.001);
            assert_eq!(deck.elements().len(), 2);
            for (element, expected) in deck.elements().iter().zip([1., 0.001]) {
                assert_eq!(element.nodes[0], "1a");
                assert_eq!(crate::deck::dc_source_value(&element.args), Some(expected));
            }
        }
        Ok(())
    }

    #[test]
    fn standalone_a_follows_the_selected_language() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("units.scs");
        let text = "simulator lang=spectre\nparameters tiny=1000a\nsimulator lang=spice";
        std::fs::write(&path, format!("{text}\nC1 out 0 1e-15"))?;
        assert_eq!(elaborate(&path)?.parameters["tiny"], 1e-15);
        std::fs::write(&path, format!("{text}\nC1 out 0 1000a"))?;
        let error = elaborate(&path).unwrap_err().to_string();
        for hint in ["units.scs:4:", "1000a", "ambiguous", "1e-18", "1amp"] {
            assert!(error.contains(hint), "{error}");
        }
        Ok(())
    }

    #[test]
    fn bad_exponents_name_the_literal_and_its_source() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("deck.sp");
        let include = dir.0.join("values.inc");
        std::fs::write(&path, "bad numbers\n.include values.inc\nV1 out 0 1")?;
        for (card, literal) in [
            (".param bad=1e", "1e"),
            (".param bad={2+1e+}", "1e+"),
            (".param bad={max(1e-k,2)}", "1e-k"),
            ("R1 out 0 1e+", "1e+"),
            (".tran 1e- 1n", "1e-"),
            (".meas tran m find v(out) at=1e", "1e"),
        ] {
            std::fs::write(&include, format!("* values\n{card}"))?;
            let error = elaborate(&path).expect_err(card).to_string();
            assert!(
                error.contains(&format!("{}:2:", include.display())),
                "{error}"
            );
            assert!(
                error.contains(literal) && error.contains("exponent"),
                "{error}"
            );
        }
        Ok(())
    }

    fn check_func_error(body: &str, line: usize, message: &str) -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("functions.sp");
        std::fs::write(&path, format!("functions\n{body}\nV1 out 0 {{result}}"))?;
        let expected = format!("{}:{line}: {message}", path.display());
        for result in [elaborate(&path), parse_spice_file(&path)] {
            assert_eq!(result.expect_err("invalid .func").to_string(), expected);
        }
        Ok(())
    }

    fn check_func_points(src: &str, expected: &[&[f64]]) -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("functions.sp");
        std::fs::write(&path, src)?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 0)?;
        assert_eq!(template.point_count(), expected.len());
        let check = |deck: SpiceDeck, values: &[f64]| {
            let actual: Vec<_> = deck
                .elements()
                .iter()
                .map(|e| crate::deck::dc_source_value(&e.args).unwrap())
                .collect();
            assert_eq!(actual, values);
        };
        for (i, values) in expected.iter().enumerate() {
            check(template.elaborate(i, &mut BTreeSet::new())?.0, values);
        }
        if let [values] = expected {
            check(parse_spice_file(&path)?, values);
        }
        Ok(())
    }

    #[test]
    fn func_dead_branches_cannot_override_active_definitions() -> Result<()> {
        check_func_points(
            "branches
.func f(x) x+1
.if 0
.func f(x) x+10
.endif
.if 1
.func g(x) x+2
.else
.func g(x) x+20
.endif
.param result={f(3)+g(4)}
V1 out 0 {result}",
            &[&[10.]],
        )
    }

    #[test]
    fn func_dead_cycle_is_not_validated() -> Result<()> {
        check_func_points(
            "dead cycle\n.if 0\n.func bad(x) bad(x)\n.endif\nV1 out 0 1",
            &[&[1.]],
        )
    }

    #[test]
    fn func_selection_follows_each_step() -> Result<()> {
        check_func_points(
            "step
.step param mode list 0 1
.if mode
.func f(x) x+2
.else
.func f(x) x+1
.endif
V1 out 0 {f(3)}",
            &[&[4.], &[5.]],
        )
    }

    #[test]
    fn func_nested_step_uses_outer_selection() -> Result<()> {
        let src = "nested steps
.step param mode list 0 1
.if mode
.func f(x) x+10
.else
.func f(x) x+1
.endif
.step param y list {f(1)}
V1 a 0 {y}
V2 b 0 {f(1)}";
        let expected: &[&[f64]] = &[&[2., 2.], &[11., 11.]];
        check_func_points(src, expected)?;
        check_func_points(&src.replace("list {f(1)}", "list f (1)"), expected)?;
        check_func_points(
            &src.replace("nested steps", "nested steps\n.param mode=1"),
            expected,
        )
    }

    #[test]
    fn func_subcircuits_have_distinct_lexical_bindings() -> Result<()> {
        check_func_points(
            "cells
.func f(x) x+1
.func outer(x) f(x)
.subckt a p
.func f(x) x+2
V1 p 0 {f(1)+outer(1)}
.ends
.subckt b p
.func f(x) x+3
V1 p 0 {f(1)}
.ends
V1 out 0 {f(1)}
Xa p a
Xb q b",
            &[&[2., 5., 4.]],
        )
    }

    #[test]
    fn func_cached_include_uses_each_cells_bindings() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("cells.sp");
        std::fs::write(
            dir.0.join("body.inc"),
            ".if enabled(1)\nV1 p 0 {f(2)}\n.endif\n.func enabled(x) x",
        )?;
        std::fs::write(
            &path,
            "cells
.subckt cell p mode=0
.if mode
.func f(x) x+3
.else
.func f(x) x+1
.endif
.include body.inc
.ends
Xa a cell
Xb b cell mode=1",
        )?;
        let deck = elaborate(&path)?;
        let values: Vec<_> = deck
            .elements()
            .iter()
            .map(|e| crate::deck::dc_source_value(&e.args))
            .collect();
        assert_eq!(values, [Some(3.), Some(5.)]);
        Ok(())
    }

    #[test]
    fn guarded_alter_reselects_base_with_fresh_dependencies_per_point() -> Result<()> {
        check_func_points(
            "guarded changes
.step param pick list 0 1
.param mode=0 twice={2*mode} derived={twice+1}
.if derived==1
.param early=10
.else
.param early=20
.endif
.if pick
.param mode=1 enabled=1
.else
.param enabled=0
.endif
.if derived==7
.param late=30
.else
.param late=40
.endif
V1 out 0 {early+late+derived}
.alter selected
.if enabled
.param mode=3
.endif
.alter original
.end",
            &[&[51.], &[53.], &[51.], &[57.], &[51.], &[53.]],
        )
    }

    #[test]
    fn selected_alter_include_protects_parameters_from_base_includes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("cases.sp");
        std::fs::write(dir.0.join("base.inc"), ".param mode=1")?;
        std::fs::write(dir.0.join("edit.inc"), ".if pick\n.param mode=2\n.endif")?;
        std::fs::write(
            &path,
            "includes
.step param pick list 0 1
.param edit=0
.if 1
.include base.inc
.endif
.if mode==2
V1 out 0 2
.elseif edit && pick
.include missing.inc
.else
V1 out 0 1
.endif
.alter selected
.param edit=1
.if pick
.include edit.inc
.endif",
        )?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 0)?;
        for (i, expected) in [1., 1., 1., 2.].into_iter().enumerate() {
            let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[0].args),
                Some(expected)
            );
        }
        Ok(())
    }

    #[test]
    fn func_alter_overrides_only_its_own_case() -> Result<()> {
        check_func_points(
            "cases
.func f(x) x+1
.param a={f(2)}
V1 out 0 {a}
.alter changed
.func f(x) x+2
.alter original
.end",
            &[&[3.], &[4.], &[3.]],
        )
    }

    #[test]
    fn nested_parameter_shadowing_follows_the_declaring_cell_across_steps_and_alters() -> Result<()>
    {
        check_func_points(
            "nested parameters
.param gain=100 offset=1
.step param drive list 2 3
.subckt bank p gain=4
.subckt leaf p delta=0
.param result={bias+delta} bias={gain+offset}
.if delta
.param gain=10
.endif
Vleaf p 0 {result}
.ends
.subckt wrapper p gain=7
Xhot p leaf delta={gain}
Xcold p leaf
.ends
Xwrap p wrapper
Xlast p leaf
.ends
Xbank out bank gain={drive}
Vroot out 0 {gain}
.alter changed
.param offset=5
Xbank out bank gain={drive*2}",
            &[
                // Xcold sees the wrapper's gain, Xlast still sees bank's.
                &[18., 8., 3., 100.],
                &[18., 8., 4., 100.],
                &[22., 12., 9., 100.],
                &[22., 12., 11., 100.],
            ],
        )
    }

    #[test]
    fn spectre_parameters_bind_in_their_own_instance_and_enclosing_scope() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("scopes.scs");
        std::fs::write(
            &path,
            "simulator lang=spectre
parameters gain=9 offset=0.25
subckt bank (p)
  parameters gain=2
  subckt leaf (n)
    parameters shift=1
    src (n 0) vsource dc=pow(gain+shift+offset,2)
  ends
  a (p) leaf shift=gain
  b (p) leaf
ends
first (out1) bank gain=3
second (out2) bank
top (out3 0) vsource dc=pow(gain+offset,2)
op1 dc",
        )?;
        let deck = elaborate(&path)?;
        let values: Vec<_> = deck
            .elements()
            .iter()
            .map(|e| crate::deck::dc_source_value(&e.args).unwrap().to_bits())
            .collect();
        assert_eq!(
            values,
            [6.25_f64, 4.25, 4.25, 3.25, 9.25].map(|x| (x * x).to_bits())
        );
        Ok(())
    }

    #[test]
    fn chained_alters_rebuild_sweeps_and_instance_overrides_from_base() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("corners.sp");
        std::fs::write(
            &path,
            "corners
.param bias=2
.step param drive list {bias} 1
.subckt cell p gain=1
V1 p 0 {gain*drive}
.ends
X1 out cell gain={bias}
.alter first
.param BIAS=3
x1 out CELL params: Gain={bias+extra} extra=1
.ALTER second
.step param drive list 5
.param bias=7
.alter third
X1 out cell gain=9",
        )?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 0)?;
        assert_eq!(template.axes(), ["alter", "drive"]);
        let expected = [
            (0., 2., 4.),
            (0., 1., 2.),
            (1., 3., 12.),
            (1., 1., 4.),
            (2., 5., 35.),
            (3., 2., 18.),
            (3., 1., 9.),
        ];
        assert_eq!(template.point_count(), expected.len());
        for (i, (alter, drive, volts)) in expected.into_iter().enumerate() {
            let (deck, point) = template.elaborate_sample(
                i,
                template.draw_key(0),
                &mut BTreeSet::new(),
                None,
                None,
            )?;
            assert_eq!((point["alter"], point["drive"]), (alter, drive));
            assert_eq!(
                crate::deck::dc_source_value(&deck.0.elements()[0].args),
                Some(volts)
            );
        }
        Ok(())
    }

    #[test]
    fn empty_alters_keep_their_ordinals_and_repeat_the_base() -> Result<()> {
        check_func_points(
            "empty cases
.param v=1
V1 out 0 {v}
.alter changed
.param v=2
.alter
.AlTeR comments only
* no edits
.alter changed again
.param v=3
.alter
.end",
            &[&[1.], &[2.], &[1.], &[1.], &[3.], &[1.]],
        )
    }

    #[test]
    fn alter_keeps_existing_arguments_and_selected_local_parameters() -> Result<()> {
        check_func_points(
            "local bindings
.param enable=0
.subckt cell p
.if enable
.param offset=1
V1 p 0 {bias+offset}
.else
V1 p 0 {bias}
.endif
.ends
X1 out cell bias=2
.alter selected
.param enable=1
x1 out CELL BIAS=3 offset=5 m=1
.alter restored",
            &[&[2.], &[8.], &[2.]],
        )
    }

    #[test]
    fn alter_rejects_invalid_instance_targets_at_the_selected_edit() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("invalid.sp");
        let edit = dir.0.join("corner.inc");
        std::fs::write(
            &path,
            "invalid targets
.param pick=0 gian=7
.subckt cell p gain=1
V1 p 0 {gain}
.ends
X1 out cell
.alter skipped
.if pick
.include corner.inc
.endif
.alter selected
.param pick=1
.if pick
.include corner.inc
.endif",
        )?;
        for (card, message) in [
            (
                "X1 out cell Gian=2",
                "unknown parameter gian on cell (instance x1)",
            ),
            ("X1 out cell gain=2 GAIN=3", "duplicate parameter gain"),
            (
                "X1 missing=2",
                "'X1 missing=2': expected a complete instance card",
            ),
            (
                "Rload missing = 2",
                "'Rload missing = 2': expected a complete instance card",
            ),
        ] {
            std::fs::write(&edit, format!("* alternate\n{card}"))?;
            let cards = Cards::load(&path)?;
            let template = Template::new(&cards, 0)?;
            for i in 0..2 {
                template.elaborate(i, &mut BTreeSet::new())?;
            }
            let error = template
                .elaborate(2, &mut BTreeSet::new())
                .map(|deck| deck.0)
                .expect_err("invalid .alter edit")
                .to_string();
            assert!(
                error.starts_with(&format!("{}:2: ", edit.display())),
                "{error}"
            );
            assert!(
                error.contains(message) && error.contains(".alter"),
                "{error}"
            );
        }
        Ok(())
    }

    #[test]
    fn func_simulator_spice_header() -> Result<()> {
        check_func_points(
            "simulator lang=spice\n.func f(x) {x*2}\nV1 out 0 {f(3)}\n.end",
            &[&[6.]],
        )
    }

    #[test]
    fn func_spice_header_preserves_spectre_include() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("root.sp");
        std::fs::write(
            dir.0.join("native.scs"),
            "simulator lang=spectre\nVnative (out 0) vsource dc=3",
        )?;
        for (root, expected) in [
            ("", vec![3.]),
            (".func f(x) x+1\nV1 a 0 {f(1)}\n", vec![2., 3.]),
        ] {
            std::fs::write(
                &path,
                format!("simulator lang=spice\n{root}.include \"native.scs\"\n.end"),
            )?;
            let deck = elaborate(&path)?;
            let values: Vec<_> = deck
                .elements()
                .iter()
                .map(|e| crate::deck::dc_source_value(&e.args).unwrap())
                .collect();
            assert_eq!(values, expected);
        }
        Ok(())
    }

    #[test]
    fn func_spice_header_expands_included_definition() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("root.sp");
        std::fs::write(dir.0.join("defs.inc"), ".func f(x) x+1")?;
        std::fs::write(dir.0.join("defs.lib"), ".lib tt\n.inc defs.inc\n.endl tt")?;
        for include in [".inc defs.inc", ".lib defs.lib tt"] {
            std::fs::write(
                &path,
                format!("simulator lang=spice\n{include}\nV1 a 0 {{f(3)}}\n.end"),
            )?;
            let deck = elaborate(&path)?;
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[0].args),
                Some(4.)
            );
        }
        Ok(())
    }

    #[test]
    fn func_spice_section_in_mixed_deck() -> Result<()> {
        check_func_points(
            "simulator lang=spectre
parameters gain=2
simulator lang=spice
.func f(x) {x*gain}
.if 0
.func f(x) f(x)
.endif
V1 out 0 {f(3)}
.end",
            &[&[6.]],
        )
    }

    #[test]
    fn func_grid_and_guard_use_forward_declarations() -> Result<()> {
        check_func_points(
            "grid
.step param mode list {f(1)} {f(2)}
.param threshold={f(1)}
.if mode>threshold
V1 out 0 10
.else
V1 out 0 20
.endif
.func f(x) x*2",
            &[&[20.], &[10.]],
        )
    }

    #[test]
    fn func_direct_recursion() -> Result<()> {
        check_func_error(
            ".FUNC Loop(x) {1 + LOOP (x-1)}\n.param result=loop(3)",
            2,
            "recursive .func cycle: loop -> loop",
        )
    }

    #[test]
    fn func_mutual_recursion_reports_only_the_cycle() -> Result<()> {
        check_func_error(
            ".func alias(x) a(x)\n.func a(x) {max(b(x), 0)}\n.func B(y) {A(y)}\n.param result=alias(1)",
            4,
            "recursive .func cycle: a -> b -> a",
        )
    }

    #[test]
    fn func_long_chain_reaching_a_cycle_does_not_recurse() -> Result<()> {
        let mut body = String::new();
        for i in 0..4096 {
            writeln!(body, ".func f{i}(x) f{}(x)", i + 1)?;
        }
        body.push_str(".func f4096(x) f4095(x)\n.param result=f0(1)");
        check_func_error(
            &body,
            4098,
            "recursive .func cycle: f4095 -> f4096 -> f4095",
        )
    }

    #[test]
    fn func_composition_bounds_the_expanded_expression() -> Result<()> {
        let mut body = String::from(".func f0(x) x\n");
        for i in 0..8 {
            writeln!(body, ".func f{}(x) f{i}(f{i}(x))", i + 1)?;
        }
        body.push_str(".param result=f8(1)");
        check_func_error(&body, 11, ".func expansion exceeds 256 nested groups")
    }

    #[test]
    fn func_arity_mismatch() -> Result<()> {
        for (args, count) in [("", 0), ("max(1,2)", 1), ("1,2,3", 3)] {
            check_func_error(
                &format!(".func add(a,b) {{a+b}}\n.param result={{ADD({args})}}"),
                3,
                &format!(".func add expects 2 arguments, got {count}"),
            )?;
        }
        check_func_error(
            ".func outer(x) {add(x)}\n.func add(a,b) {a+b}\n.param result=outer(2)",
            2,
            ".func add expects 2 arguments, got 1",
        )
    }

    #[test]
    fn func_duplicate_parameter() -> Result<()> {
        check_func_error(
            ".func add(x, X) {x+X}\n.param result=add(1,2)",
            2,
            "duplicate parameter x in .func add",
        )
    }

    #[test]
    fn func_nested_calls_preserve_exact_values_and_bindings() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("nested.sp");
        std::fs::write(
            &path,
            "functions
.param x=10 result={twice(twice(1+2)) + offset(max(2,3))}
.func offset(x) {scale(x,2)}
.func scale(y,k) {y*k+x}
.func twice(t) {2*t}
.func tiny() {1.0000000000000002}
V1 out 0 {result}
V2 ref 0 {twice(tiny())}",
        )?;
        for deck in [elaborate(&path)?, parse_spice_file(&path)?] {
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[0].args),
                Some(28.)
            );
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[1].args),
                Some(2.0000000000000004)
            );
        }
        Ok(())
    }

    #[test]
    fn continued_param_preserves_function_commas_and_forward_references() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("continued.sp");
        std::fs::write(
            &path,
            "continued parameters
.param result={max(base + 2 * delta, min(20, limit))}
+ , DELTA='base / 2', limit=9
.param Base=4
V1 out 0 {result}
V2 ref 0 {(base + 2) * delta}",
        )?;
        let deck = elaborate(&path)?;
        assert_eq!(deck.parameters["delta"], 2.);
        assert_eq!(deck.parameters["result"], 9.);
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[1].args),
            Some(12.)
        );
        Ok(())
    }

    #[test]
    fn missing_param_value_does_not_consume_the_next_assignment() {
        for args in ["first= next=2", "next=2 first="] {
            let error = param_defs(args).unwrap_err().to_string();
            assert_eq!(error, "missing parameter value for first", "{args}");
        }
    }

    #[test]
    fn parameter_cycles_report_only_the_loop_at_the_closing_expression() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("loop.sp");
        for (body, line, cycle, closing) in [
            (".param Gain={GAIN+1}", 2, "gain -> gain", "gain"),
            (
                ".param alias=width width={Height*2}\n.param height='Width+1'",
                3,
                "width -> height -> width",
                "height",
            ),
            (
                ".param alias=y z={x+1} x={max(y,1)}\n.param y={z*2}",
                2,
                "y -> z -> x -> y",
                "x",
            ),
        ] {
            std::fs::write(&path, format!("cycle\n{body}\nV1 out 0 1"))?;
            let expected = format!(
                "{}:{line}: .param dependency cycle: {cycle} (in parameter {closing})",
                path.display()
            );
            for result in [elaborate(&path), parse_spice_file(&path)] {
                assert_eq!(result.expect_err("parameter cycle").to_string(), expected);
            }
        }
        Ok(())
    }

    #[test]
    fn unresolved_local_hides_parent_and_reports_the_call_and_declaration() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("shadow.sp");
        std::fs::write(
            &path,
            "shadow
.param gain=5
.subckt cell p
.param gain={gain+1}
.ends
Xok a cell gain=2
Xbad b cell",
        )?;
        let err = elaborate(&path).expect_err("recursive local parameter");
        assert_eq!(
            err.to_string(),
            format!(
                "{0}:7: {0}:4: .param dependency cycle: gain -> gain (in parameter gain)",
                path.display()
            )
        );
        Ok(())
    }

    #[test]
    fn parameter_cycle_respects_instance_overrides_and_shared_dependencies() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("scope.sp");
        let cell = "scope\n.subckt cell p base=left\n.param left={base+1} right={base+2} sum={left+right}\nR1 p 0 {sum}\n.ends";
        std::fs::write(&path, format!("{cell}\nX1 out cell base=3"))?;
        assert_eq!(elaborate(&path)?.elements()[0].args, ["9"]);
        std::fs::write(&path, format!("{cell}\nX1 out cell"))?;
        let error = elaborate(&path).expect_err("cyclic default").to_string();
        assert!(
            error.contains(".param dependency cycle: base -> left -> base"),
            "{error}"
        );
        Ok(())
    }

    #[test]
    fn sweep_and_statistical_bindings_can_break_parameter_cycles() -> Result<()> {
        let defs = param_defs("a={b+1} b={a+2}")?;
        let expected = ".param dependency cycle: a -> b -> a";
        assert_eq!(sweep_value("a", &defs).unwrap_err().to_string(), expected);

        let stats = crate::spectre::statistics::Statistics::default();
        let trial = Trial::new(&stats, Variation::All);
        let sample = |env| sampled_overrides(&defs, &env, DrawKey::default(), &trial);
        assert_eq!(sample(Env::new()).unwrap_err().to_string(), expected);
        sample(Env::from([("a".into(), 3.)]))?;

        let dir = crate::Scratch::new()?;
        let path = dir.0.join("step.sp");
        std::fs::write(
            &path,
            "step\n.param a={b+1} b={a+2}\n.step param a list 3\nV1 out 0 {b}",
        )?;
        assert_eq!(elaborate(&path)?.parameters["b"], 5.);
        Ok(())
    }

    #[test]
    fn long_parameter_chain_reaching_a_cycle_does_not_recurse() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("chain.sp");
        let mut src = String::from("chain\n");
        for i in 0..4096 {
            writeln!(src, ".param p{i}=p{}", i + 1)?;
        }
        src.push_str(".param p4096={p4095+1}\nV1 out 0 {p0}");
        std::fs::write(&path, src)?;
        let error = elaborate(&path)
            .expect_err("cycle at end of chain")
            .to_string();
        assert_eq!(
            error,
            format!(
                "{}:4098: .param dependency cycle: p4095 -> p4096 -> p4095 (in parameter p4096)",
                path.display()
            )
        );
        Ok(())
    }

    #[test]
    fn subcircuit_port_counts_exclude_the_master_and_overrides() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("calls.sp");
        for (nodes, actual) in [("()", 0), ("(out, 0, extra)", 3)] {
            std::fs::write(
                &path,
                format!(
                    "calls\n.subckt cell(p,n) params: gain=1\n.ends\n.if 1\nXbad {nodes} Cell params: gain=2\n.endif"
                ),
            )?;
            let err = elaborate(&path).expect_err("wrong terminal count");
            assert_eq!(
                err.to_string(),
                format!(
                    "{}:5: xbad: port count mismatch for cell: expected 2, got {actual}",
                    path.display()
                )
            );
        }
        Ok(())
    }

    #[test]
    fn extracted_subcircuit_port_counts_point_to_the_included_call() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("deck.sp");
        let calls = dir.0.join("calls.inc");
        let pins = dir.0.join("pins.dspf");
        std::fs::write(
            &path,
            "calls\n.subckt cell p n gain=1\n.ends\n.include calls.inc",
        )?;
        std::fs::write(
            &pins,
            "*|NET out 0\n*|I (tap Xbad p I 0 0 0)\nRw out tap 100\n",
        )?;
        let network = Arc::new(crate::rc::Network::load(&pins)?);
        for (nodes, reason) in [
            (
                "out",
                "xbad: port count mismatch for cell: expected 2, got 1",
            ),
            (
                "out 0 extra",
                "xbad: port count mismatch for cell: expected 2, got 3",
            ),
            (
                "other 0",
                "extraction pin xbad:p belongs to out, deck connects other",
            ),
        ] {
            std::fs::write(&calls, format!("* instance\nXbad {nodes} cell gain=2"))?;
            let cards = Cards::load(&path)?;
            let template =
                Template::with_pins(&cards, 0, Some(network.clone()), DrawKey::default())?;
            let err = template
                .elaborate(0, &mut BTreeSet::new())
                .map(|deck| deck.0)
                .expect_err("invalid extracted instance");
            assert_eq!(err.to_string(), format!("{}:2: {reason}", calls.display()));
        }
        Ok(())
    }

    #[test]
    fn instance_errors_identify_the_call_and_parameter() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("calls.sp");
        for (call, reason) in [
            (
                "Xbad out cell",
                "xbad: port count mismatch for cell: expected 2, got 1",
            ),
            (
                "Xbad out 0 cell gain=",
                "xbad: missing parameter value for gain",
            ),
            (
                "Xbad out 0 cell 2",
                "xbad: extra positional argument after cell, expected name=value",
            ),
            ("Xbad out 0 missing", "xbad: unknown subcircuit missing"),
            (
                "Xbad out 0 cell gain={missing}",
                "undefined parameter missing (parameter gain on cell, instance xbad)",
            ),
        ] {
            std::fs::write(
                &path,
                format!("calls\n.subckt cell p n gain=1\n.ends\n.if 1\n{call}\n.endif"),
            )?;
            let err = elaborate(&path).expect_err("invalid instance");
            assert_eq!(err.to_string(), format!("{}:5: {reason}", path.display()));
        }
        Ok(())
    }

    #[test]
    fn unknown_spectre_override_names_the_instance_at_the_call_site() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("call.scs");
        std::fs::write(
            &path,
            "simulator lang=spectre
subckt cell (p)
 parameters gain=1
 if (gain > 1) { src (p 0) vsource dc=2 }
ends
dut (out) cell gian=2
op1 dc",
        )?;
        let err = elaborate(&path).expect_err("unknown Spectre parameter");
        assert_eq!(
            err.to_string(),
            format!(
                "{}:6: unknown parameter gian on cell (instance dut)",
                path.display()
            )
        );
        Ok(())
    }

    #[test]
    fn repeated_parameters_share_only_unbound_deterministic_syntax() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("cache.sp");
        let mut src = String::from(
            "cache
.param input=1
.subckt cell p gain=0
.param result={gain+1} jitter={aGaUsS (0,1,1)}
.ends
",
        );
        for i in 0..128 {
            writeln!(src, "X{i} p{i} cell gain={{input*2}}")?;
        }
        std::fs::write(&path, src)?;
        let cards = Cards::load(&path)?;
        let root = Block::read(&mut cards.lines.iter(), None)?;
        let scope = Scope::point(Env::new());
        let cache = scope.expressions.clone();
        Expansion::default().render(&root, &[], scope, &mut Vec::new())?;
        assert!(cache.hits.get() >= 2 * 127);
        let parsed = cache.parsed.borrow();
        assert!(parsed.contains_key("{input*2}"));
        assert!(parsed.contains_key("{gain+1}"));
        assert!(!parsed.keys().any(|raw| statistical_expression(raw)));
        assert!(Scope::default().expressions.parsed.borrow().is_empty());
        Ok(())
    }

    #[test]
    fn repeated_parameter_formulas_match_fresh_evaluation_across_threads() -> Result<()> {
        const COUNT: usize = 256;
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("repeated.sp");
        let formula = format!(
            "{{base{}+if(k>1,sqrt(k-1),0)}}",
            "+max(gain*1m,2u)".repeat(24)
        );
        let mut src = format!(
            "repeated
.step param offset list 1 2
.subckt cell p k=0 gain=0
.param answer={formula} base={{gain**2/3}}
V1 p 0 {{answer}}
.ends
"
        );
        for i in 0..COUNT {
            writeln!(src, "X{i} p{i} cell gain={{k+offset}} k={i}")?;
        }
        std::fs::write(&path, src)?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 17)?;
        let run = |point| -> Result<_> {
            let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
            assert_eq!(deck.elements().len(), COUNT);
            let mut output = Vec::new();
            for (i, element) in deck.elements().iter().enumerate() {
                let k = i as f64;
                let gain = k + point as f64 + 1.;
                let env = Env::from([
                    ("k".into(), k),
                    ("gain".into(), gain),
                    ("base".into(), gain.powf(2.) / 3.),
                ]);
                let expected = value(&formula, &env, DrawKey::default())?;
                let actual = crate::deck::dc_source_value(&element.args).unwrap();
                assert_eq!(actual.to_bits(), expected.to_bits(), "point {point}, X{i}");
                output.push((
                    element.name.clone(),
                    element.nodes.clone(),
                    element.args.clone(),
                    element.location.clone(),
                ));
            }
            Ok(output)
        };
        let serial = [run(0)?, run(1)?];
        assert_ne!(serial[0], serial[1]);
        std::thread::scope(|scope| {
            let workers = [1, 0, 1, 0].map(|i| (i, scope.spawn(move || run(i).unwrap())));
            for (i, worker) in workers {
                assert_eq!(worker.join().unwrap(), serial[i]);
            }
        });
        Ok(())
    }

    #[test]
    fn repeated_parameter_error_uses_current_call_and_declaration() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("calls.sp");
        let cells = dir.0.join("cells.inc");
        let formula = format!("{{(1{})/divisor}}", "+sqrt(2)".repeat(24));
        std::fs::write(
            &cells,
            format!(
                ".subckt good p divisor=1
.param result={formula}
.ends
.subckt bad p divisor=0
.param result={formula}
.ends"
            ),
        )?;
        let mut src = String::from("calls\n.include cells.inc\n");
        for i in 0..256 {
            writeln!(src, "X{i} p{i} good")?;
        }
        src.push_str("Xbad p bad");
        std::fs::write(&path, src)?;
        let error = elaborate(&path).expect_err("zero divisor in last instance");
        assert_eq!(
            error.to_string(),
            format!(
                "{}:259: {}:5: non-finite value of {formula} (in parameter result)",
                path.display(),
                cells.display()
            )
        );
        Ok(())
    }

    #[test]
    fn undefined_defaults_point_to_the_expression_that_reads_the_name() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("defaults.sp");
        for (body, line) in [
            (
                ".subckt cell p gain={missing}\n.param alias=gain\n* comment",
                2,
            ),
            (
                ".subckt cell p gain=1\n.param alias=gain\n.param gain={missing}",
                4,
            ),
        ] {
            std::fs::write(
                &path,
                format!("defaults\n{body}\n.ends\n.if 1\nX1 out cell\n.endif"),
            )?;
            let err = elaborate(&path).expect_err("undefined default");
            assert_eq!(
                err.to_string(),
                format!(
                    "{0}:7: {0}:{line}: undefined parameter missing (in parameter gain)",
                    path.display()
                )
            );
        }
        Ok(())
    }

    #[test]
    fn undefined_names_in_selected_cards_report_the_use_site() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("selected.sp");
        for card in [
            ".param gain={missing}",
            ".option tnom={missing}",
            "V1 p 0 {max(missing,1)}",
        ] {
            std::fs::write(
                &path,
                format!("selected\n.subckt cell p\n.if 1\n{card}\n.endif\n.ends\nX1 out cell"),
            )?;
            let err = elaborate(&path).expect_err("undefined in active arm");
            assert!(
                err.to_string().starts_with(&format!(
                    "{0}:7: {0}:4: undefined parameter missing",
                    path.display()
                )),
                "{card}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn selected_include_reports_its_own_parameter_line() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("caller.sp");
        let local = dir.0.join("local.inc");
        std::fs::write(&local, "* selected\n.param gain={missing}")?;
        std::fs::write(
            &path,
            "includes
.subckt cell p gain=1
.if 1
.include local.inc
.endif
.ends
X1 out cell",
        )?;
        let err = elaborate(&path).expect_err("undefined included parameter");
        assert_eq!(
            err.to_string(),
            format!(
                "{}:7: {}:2: undefined parameter missing (in parameter gain)",
                path.display(),
                local.display()
            )
        );
        Ok(())
    }

    #[test]
    fn valid_overrides_still_shadow_defaults_and_forward_sibling_arguments() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("valid.sp");
        std::fs::write(
            &path,
            "valid
.subckt cell p gain={unused}
.if 0
.param gain={inactive}
.endif
R1 p 0 {gain}
.ends
X1 out cell params: gain={base*2} base=3",
        )?;
        let deck = elaborate(&path)?;
        assert_eq!(deck.elements()[0].args, ["6"]);
        Ok(())
    }
}

#[cfg(test)]
mod include_tests {
    use super::*;

    #[test]
    fn selected_include_cycle_preserves_intervening_eager_hops() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("test.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&lib, ".lib tt\n.if 1\n.include a.inc\n.endif\n.endl")?;
        std::fs::write(dir.0.join("a.inc"), ".include b.inc")?;
        std::fs::write(dir.0.join("b.inc"), ".if 1\n.lib models.lib TT\n.endif")?;
        for enabled in [0, 1] {
            std::fs::write(
                &deck,
                format!("title\n.if {enabled}\n.lib models.lib tt\n.endif\nV1 out 0 1"),
            )?;
            let result = parse_spice_file(&deck);
            if enabled == 0 {
                result?;
            } else {
                let err = result.expect_err("active include cycle");
                assert_eq!(
                    err.to_string(),
                    format!(
                        "{}:3: cyclic include or .lib: a.inc -> b.inc -> models.lib[tt] -> a.inc",
                        lib.canonicalize()?.display()
                    )
                );
            }
        }
        Ok(())
    }

    fn output(deck: &str, included: &str) -> Result<f64> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("test.sp");
        std::fs::write(&path, deck)?;
        std::fs::write(dir.0.join("local.inc"), included)?;
        let deck = crate::deck::load_deck(&path, &Default::default())?;
        let mut circuit = deck.circuit()?;
        let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        Ok(point[circuit.node("out").unwrap().0])
    }

    #[test]
    fn bare_quoted_includes_preserve_current_sources_in_both_spice_readers() -> Result<()> {
        for header in ["title", "simulator lang=spice"] {
            let deck = format!(
                "{header}\nInClUdE \"local.inc\"\nIinclude 0 out 1m\ninclude 0 out 2m\n.end"
            );
            let v = output(&deck, "R1 out 0 1k")?;
            assert!((v - 3.).abs() < 1e-12, "{header}: {v}");
        }
        Ok(())
    }

    #[test]
    fn bare_quoted_include_in_a_subcircuit_is_deferred() -> Result<()> {
        let deck = "local include
.subckt cell p
.if 0
include 'missing.inc'
.endif
include 'local.inc' ; load
.ends
X1 out cell
I1 0 out 1m
.end";
        let v = output(deck, "R1 p 0 1k")?;
        assert!((v - 1.).abs() < 1e-12, "{v}");
        Ok(())
    }

    #[test]
    fn windows_pre_osdi_keeps_drive_letter_spaces_and_case() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("driver.sp");
        let model = r"c:\Model Kits\部品\BSIM4_ecl.osdi";
        std::fs::write(&deck, format!("title\r\npre_osdi \"{model}\"\r\n.end\r\n"))?;
        let cards = Cards::load(&deck)?;
        let [line] = cards.lines.as_slice() else {
            panic!("expected one pre_osdi card");
        };
        let path = line.text.strip_prefix("pre_osdi ").unwrap();
        if cfg!(windows) {
            assert_eq!(path, model);
        } else {
            assert_eq!(Path::new(path).file_name().unwrap(), model);
        }
        Ok(())
    }

    #[test]
    fn windows_crlf_deferred_corner_resolves_nested_paths_from_library() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let models = dir.0.join("Model Kits 回路");
        std::fs::create_dir_all(models.join("TT cards"))?;
        let library = models.join("Corners.lib");
        std::fs::write(
            &library,
            ".lib ss\r\n.include missing.inc\r\n.endl\r\n.lib tt\r\n.include 'TT cards\\Load.inc'\r\n.endl\r\n",
        )?;
        std::fs::write(models.join("TT cards/Load.inc"), "R1 p 0\r\n+ 1000\r\n")?;
        let deck = dir.0.join("driver.sp");
        for path in [Path::new(r"Model Kits 回路\Corners.lib"), &library] {
            std::fs::write(
                &deck,
                format!(
                    "title\r\n.subckt cell p\r\n.lib \"{}\" TT\r\n.ends\r\nX1 out cell\r\n.end\r\n",
                    path.display()
                ),
            )?;
            let cards = Cards::load(&deck)?;
            let (parsed, ..) = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
            let [load] = parsed.elements() else {
                panic!("expected one load from {}", path.display());
            };
            assert_eq!(load.nodes, ["out", "0"]);
            assert_eq!(load.args[0].parse::<f64>()?, 1000.);
        }
        Ok(())
    }

    #[test]
    fn include_cache_shares_syntax_and_distinguishes_library_sections() -> Result<()> {
        let dir = crate::Scratch::new()?;
        std::fs::write(
            dir.0.join("models.lib"),
            ".lib slow\n.param n=1\n.endl\n.lib fast\n.param n=2\n.endl",
        )?;
        let include = |section, line| SpiceLine {
            text: format!(".lib models.lib {section}"),
            source: Some(SourceLine {
                file: dir.0.join("root.sp").into(),
                line,
            }),
        };
        let mut cache = IncludeCache::default();
        let first = cache.load(&include("slow", 1))?;
        let mut alias = include("SLOW", 2);
        alias.text = ".LIB './models.lib' SLOW".into();
        alias.source.as_mut().unwrap().file = dir.0.join("other.sp").into();
        let second = cache.load(&alias)?;
        assert!(Rc::ptr_eq(&first, &second));
        assert_eq!(first.params.defs["n"], "1");
        // A second section uses the same source snapshot. A new pass reads
        // the changed file, even when the path and directive are unchanged.
        std::fs::write(dir.0.join("models.lib"), ".lib fast\n.param n=3\n.endl")?;
        assert_eq!(cache.load(&include("fast", 3))?.params.defs["n"], "2");
        let mut fresh = IncludeCache::default();
        assert_eq!(fresh.load(&include("fast", 3))?.params.defs["n"], "3");
        Ok(())
    }

    #[test]
    fn repeated_corner_matches_inline_cards_in_each_subcircuit() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let models = dir.0.join("models");
        let cells = dir.0.join("cells");
        std::fs::create_dir(&models)?;
        std::fs::create_dir(&cells)?;
        std::fs::write(
            models.join("corners.lib"),
            ".lib tt\n.include values.inc\n.endl\n.lib ss\n.include missing.inc\n.endl",
        )?;
        let values = ".param local={scale*2}\nR1 p 0\n+ {local}";
        std::fs::write(models.join("values.inc"), values)?;
        let deck = dir.0.join("root.sp");
        std::fs::write(
            &deck,
            "title\n.include cells/a.inc\n.include b.inc\nXa out1 a\nXb out2 b\nXc out3 a scale=5",
        )?;
        let elaborate = |a: &str, b: &str| -> Result<Vec<_>> {
            std::fs::write(
                cells.join("a.inc"),
                format!(".subckt a p scale=2\n{a}\n.ends"),
            )?;
            std::fs::write(
                dir.0.join("b.inc"),
                format!(".subckt b p scale=3\n{b}\n.ends"),
            )?;
            let cards = Cards::load(&deck)?;
            let (deck, ..) = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
            Ok(deck
                .elements()
                .iter()
                .map(|e| (e.name.clone(), e.nodes.clone(), e.args.clone()))
                .collect())
        };
        let actual = elaborate(
            ".lib ../models/corners.lib TT",
            ".lib 'models/./corners.lib' tt",
        )?;
        assert_eq!(actual, elaborate(values, values)?);
        assert_eq!(
            actual.iter().map(|e| e.2[0].as_str()).collect::<Vec<_>>(),
            ["4", "6", "10"]
        );
        Ok(())
    }

    #[test]
    fn deferred_corner_reuses_eager_syntax_and_keeps_parameter_origins() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("test.sp");
        let lib = dir.0.join("models.lib");
        let values = dir.0.join("values.inc");
        std::fs::write(&lib, ".lib tt\n.include values.inc\n.endl")?;
        std::fs::write(&values, "* model values\n.param gain={base}")?;
        std::fs::write(
            &deck,
            "title
.param base=2
.lib models.lib tt
.subckt cell p
.lib ./models.lib TT
R1 p 0 {gain}
.ends
X1 a cell",
        )?;
        let cards = Cards::load(&deck)?;
        std::fs::write(&values, "* model values\n.param gain={missing}")?;
        let (first, ..) = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
        assert_eq!(first.elements()[0].args, ["2"]);
        let error = parse_spice_file(&deck).expect_err("new deck sees changed parameter");
        assert!(
            error.to_string().contains(&format!(
                "{}:2: undefined parameter missing (in parameter gain)",
                values.canonicalize()?.display()
            )),
            "{error}"
        );
        Ok(())
    }

    #[test]
    fn cached_corner_still_detects_a_cycle_through_a_new_caller() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("root.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&lib, ".lib tt\n.include child.inc\n.endl")?;
        std::fs::write(
            dir.0.join("child.inc"),
            ".if loopback\n.lib ./models.lib TT\n.endif",
        )?;
        std::fs::write(
            &deck,
            "title
.subckt cell p loopback=0
.lib models.lib tt
R1 p 0 1k
.ends
X1 a cell
X2 b cell loopback=1",
        )?;
        let error = parse_spice_file(&deck).expect_err("second call closes the cycle");
        assert_eq!(
            error.to_string(),
            format!(
                "{}:7: {}:2: cyclic include or .lib: child.inc -> models.lib[tt] -> child.inc",
                deck.canonicalize()?.display(),
                lib.canonicalize()?.display()
            )
        );
        Ok(())
    }

    #[test]
    fn included_local_m_takes_precedence_over_multiplicity() -> Result<()> {
        let deck = "local m
.subckt cell p
.include local.inc
R1 p 0 {m*1k}
.ends
X1 out cell m=4
I1 0 out 1m
.end";
        let v = output(deck, ".param m=2")?;
        assert!((v - 4.).abs() < 1e-12, "{v}");
        Ok(())
    }

    #[test]
    fn only_a_selected_local_m_claims_the_instance_argument() -> Result<()> {
        let deck = "conditional local m
.param m=2
.subckt cell p
.include local.inc
.if m==4
R1 p 0 4k
.else
R1 p 0 1k
.endif
.ends
X1 out cell m=4
I1 0 out 1m
.end";
        for (enabled, expected) in [(1, 4.), (0, 0.25)] {
            let v = output(deck, &format!(".if {enabled}\n.param m=2\n.endif"))?;
            assert!((v - expected).abs() < 1e-12, "{enabled}: {v}");
        }
        Ok(())
    }

    #[test]
    fn unrelated_active_include_preserves_forward_guard_binding() -> Result<()> {
        let deck = "forward parameter
.if 1
.include local.inc
.endif
.param bot=1k
.if bot>2k
V1 out 0 1
.else
V1 out 0 0
.endif
.param bot=3k
.end";
        assert_eq!(output(deck, ".param unrelated=1")?, 1.);
        // A selected assignment to bot itself requires source-order replay.
        assert_eq!(output(deck, ".if 1\n.param bot=4k\n.endif")?, 0.);
        Ok(())
    }
}

#[cfg(test)]
mod model_cache_tests {
    use super::*;

    fn cards(src: &str) -> Cards {
        Cards {
            lines: src
                .lines()
                .map(|s| SpiceLine {
                    text: s.into(),
                    source: None,
                })
                .collect(),
            ..Default::default()
        }
    }

    #[test]
    fn ngspice_evaluates_x_arguments_even_in_private_definitions() -> Result<()> {
        let input = cards(
            ".param z=1
.subckt pair a b params: z=2 ref={z/2}
.param local={ref+1}
Va a 0 {z}
Vb b 0 {local}
.ends pair
X1 hi lo pair z=3 ref={z/2}
Ecopy copy 0 hi 0 1",
        );
        let template = Template::new(&input, 0)?;
        let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(lines
            .iter()
            .map(|l| &l.text)
            .eq(input.lines.iter().map(|l| &l.text)));
        let mut id = String::new();
        let reference =
            template.reference_at(0, &input, &mut BTreeSet::new(), Some(("x1", &mut id)))?;
        assert!(!id.is_empty());
        let call = format!("x1 hi lo {id} z=3 ref={{z/2}}");
        assert!(reference.iter().any(|l| l.text == call));
        assert!(reference.iter().any(|l| l.text == ".param local={ref+1}"));
        assert!(reference.iter().any(|l| l.text == "Vb b 0 {local}"));
        assert!(!reference.iter().any(|l| l.text.starts_with(".param ref=")));
        Ok(())
    }

    #[test]
    fn ngspice_resistor_reference_preserves_symbolic_hierarchy() -> Result<()> {
        let input = cards(
            ".param scale=2
.subckt load p params: base=1k ratio=3
.param total={base*ratio}
R1 p 0 R={total}
.ends
X1 a load ratio={scale+2}
X2 b load base=2k",
        );
        let template = Template::new(&input, 0)?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        let resistances = deck
            .elements()
            .iter()
            .map(|r| r.args[0].parse::<f64>())
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(resistances, [4000., 6000.]);
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(reference
            .iter()
            .map(|l| &l.text)
            .eq(input.lines.iter().map(|l| &l.text)));
        // A targeted injection still requires one private definition per call.
        let mut id = String::new();
        template.reference_at(0, &input, &mut BTreeSet::new(), Some(("x1", &mut id)))?;
        assert!(!id.is_empty());
        Ok(())
    }

    #[test]
    fn measurement_draw_sites_follow_clause_and_operand() -> Result<()> {
        let sites = |path: &str, header: &str, body: &str| -> Result<_> {
            let ledger = DrawLedger::default();
            let mut data = Expansion {
                seed: DrawKey::new(19, 7).frozen(&ledger),
                ..Default::default()
            };
            let scope = Scope {
                path: path.into(),
                ..Default::default()
            };
            let args = format!("{header} {body}").replace('@', "{agauss(1,1,3)}");
            data.measure(&args, &scope, crate::expr::measurement_scalar, None)?;
            Ok(ledger.sites().labels)
        };
        let draws = |body| sites("x1", "TrAn M_1", body);
        let at = draws("find v(a) at=@")?;
        assert_eq!(at.len(), 1);
        assert_eq!(at, sites("x1", "tran m_1", "DERIV V(b) AT = @")?);
        for (path, header) in [("x2", "tran m_1"), ("x1", "dc m_1"), ("x1", "tran m_2")] {
            assert_ne!(at, sites(path, header, "find v(a) at=@")?);
        }
        let window = draws("avg v(a) from=@ to=@")?;
        assert_eq!(window.len(), 2);
        assert_eq!(window, draws("avg v(a) to=@ from=@")?);
        let when = draws("when v(a)=@ td=@")?;
        assert_eq!(when.len(), 2);
        assert_eq!(when, draws("find v(b) when v(a)=@ rise=1 td=@")?);
        let delay = draws("trig v(a) val=@ td=@ targ v(a) val=@ td=@")?;
        assert_eq!(delay.len(), 4);
        assert_eq!(delay, draws("trig v(a) td=@ val=@ targ v(a) td=@ val=@")?);
        let timed = draws("trig at=@ targ at=@")?;
        let all: BTreeSet<_> = [at, window, when, delay, timed]
            .into_iter()
            .flat_map(|m| m.into_keys())
            .collect();
        assert_eq!(all.len(), 11);
        Ok(())
    }

    #[test]
    fn extraction_keeps_dotted_and_percent_instance_components_distinct() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("pins.dspf");
        std::fs::write(
            &path,
            "*|DIVIDER |
*|NET in 0
*|I (t1 R.a p I 0 0 0)
*|I (t2 R%2ea p I 0 0 0)
*|I (t3 X.a%|R.load p I 0 0 0)
*|I (t4 E.a cp I 0 0 0)
*|I (t5 X.a% n I 0 0 0)
*|I (t6 Xlegacy.R1 p I 0 0 0)
R5 in t5 1k
R6 in t6 1k
R1 in t1 1k
R2 in t2 2k
R3 in t3 3k
R4 in t4 4k",
        )?;
        let network = Arc::new(crate::rc::Network::load(&path)?);
        let input = cards(
            "R.a in 0 1k
R%2ea in 0 2k
X.a% in cell
Xlegacy in cell
.subckt cell n
R.load n 0 3k
R1 n 0 4k
.ends
E.a out,0,TD=1p,in,0,{max(2, 3)}",
        );
        let plan = Template::with_pins(&input, 0, Some(network), DrawKey::default())?;
        let (deck, extra, ..) = plan.elaborate(0, &mut BTreeSet::new())?;
        for (name, tap) in [
            ("r%2ea", "t1"),
            ("r%252ea", "t2"),
            ("x%2ea%25.r%2eload", "t3"),
            ("x%2ea%25.r1", "t5"),
            ("xlegacy.r1", "t6"),
        ] {
            let element = deck.elements().iter().find(|e| e.name == name).unwrap();
            assert_eq!(element.nodes[0], tap);
        }
        let Extra::Linear {
            control: crate::devices::Control::Voltage { p, n, td },
            gain,
            ..
        } = &extra[0].0
        else {
            panic!("expected extracted E source")
        };
        assert_eq!(
            (p.as_str(), n.as_str(), *td, *gain),
            ("t4", "0", Some(1e-12), 3.)
        );
        Ok(())
    }

    #[test]
    fn independent_source_prefix_keeps_the_law_and_both_pins() -> Result<()> {
        for pins in ["ac 0", "ac,0,", "ac , 0", "(ac, 0),"] {
            let rhs = "max(1,  2) + 3";
            let args = format!("{pins} {rhs}");
            assert_eq!(sources::prefix(&args)?, (["ac", "0"], rhs));
            let input = cards(&format!("V1 {args} AC {{max(3, 4)}} -45"));
            let deck = Template::new(&input, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            assert_eq!(deck.elements()[0].nodes, ["ac", "0"]);
            assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 5.);
            assert_eq!(deck.ac_polar(0), Some((4., -45.)));

            let source = format!("V1 {pins} DC -0 PWL(0 -0 1 2) AC 3");
            let steps = Sources::from_steps([".step V1 list 1 2"].into_iter());
            assert_eq!(steps.lower(&source, true)?.unwrap(), "V1 ac 0 {V1} AC 3");
            assert_eq!(steps.lower_sampled(&source)?.unwrap(), "V1 ac 0 0 AC 3");
            let input = cards(&source);
            let deck = Template::new(&input, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            assert_eq!(deck.elements()[0].args[0], "pwl");
            assert_eq!(
                deck.elements()[0].args[2].parse::<f64>()?.to_bits(),
                (-0.0f64).to_bits()
            );
        }
        assert!(sources::prefix("(a,b,c) 1").is_err());
        Ok(())
    }

    #[test]
    fn controlled_source_commas_match_space_delimited_laws_and_references() -> Result<()> {
        for (spaced, comma) in [
            (
                "E1 a 0 in ref {max(1, 2) + 3}",
                "E1 a,0,in,ref,{max(1, 2) + 3}",
            ),
            ("G1 a 0 in ref 2 M=3", "G1 a, 0, in ,ref,2,M=3"),
            ("F1 a 0 Vs -0", "F1 a,0,Vs,-0"),
            ("H1 a 0 Vs 2", "H1 a,0,Vs,2"),
            ("B1 a 0 V={v(in,ref) + k}", "B1 a,0,V={v(in,ref) + k}"),
            (
                "E1 a 0 VALUE={v(in,ref) + k}",
                "E1 a,0,VALUE={v(in,ref) + k}",
            ),
            (
                "G1 a 0 TABLE {v(in,ref)} = (0,0) (1,2)",
                "G1 a,0,TABLE {v(in,ref)} = (0,0) (1,2)",
            ),
            ("E1 a 0 in ref LAPLACE 1 / 2", "E1 a,0,in,ref,LAPLACE 1 / 2"),
        ] {
            let parse = |line: &str| -> Result<_> {
                let input = cards(&format!(".param k=3\nVs in ref 0\n{line}"));
                let plan = Template::new(&input, 0)?;
                let extra = plan.elaborate(0, &mut BTreeSet::new())?.1;
                let lines = plan
                    .reference_lines(0, &input, &mut BTreeSet::new())?
                    .into_owned();
                Ok((extra, lines))
            };
            let (expected, reference) = parse(spaced)?;
            let (actual, rendered) = parse(comma)?;
            assert!(actual == expected, "{comma}");
            assert!(
                rendered
                    .iter()
                    .map(|l| &l.text)
                    .eq(reference.iter().map(|l| &l.text)),
                "{comma}: {rendered:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_parameter_settles_temperature_before_device_guards() -> Result<()> {
        for directive in [
            ".temp {corner}",
            ".options tnom=25 TEMP={corner}",
            ".option temp=corner",
        ] {
            let input = cards(&format!(
                ".param corner=20
{directive}
.if temper > 60
Vhot out 0 1
.else
Vcold out 0 0
.endif
.if mode
.param corner=85
.endif
.step param mode list 0 1"
            ));
            let plan = Template::new(&input, 0)?;
            for (point, name, temp) in [(0, "vcold", 20.), (1, "vhot", 85.)] {
                let deck = plan.elaborate(point, &mut BTreeSet::new())?.0;
                assert_eq!(deck.elements()[0].name, name, "{directive}");
                assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
            }
        }
        Ok(())
    }

    #[test]
    fn comma_separated_file_sources_bind_both_pins_and_render_reference() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("samples.sp");
        std::fs::write(dir.0.join("Wave, DATA.txt"), "0,-0\n1,2\n")?;
        for guard in ["", ".if 1\n"] {
            let end = if guard.is_empty() { "" } else { ".endif" };
            std::fs::write(
                &path,
                format!(
                    r#"file sources
.subckt cell p n
{guard}Vw p,n,DC,{{max(1, 2)}},PWL(FILE="Wave, DATA.txt"),AC,3,45
Iw (n, p), PWL FILE='Wave, DATA.txt', AC, 2,m=3
{end}
.ends
X1 out ref cell
.end"#
                ),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("dc"), false, None)?;
            let plan = Template::new(&cards, 0)?;
            let extra = plan.elaborate(0, &mut BTreeSet::new())?.1;
            let [(
                Extra::FileSource {
                    pins,
                    dc,
                    polar,
                    points,
                    ..
                },
                _,
            ), (
                Extra::FileSource {
                    pins: reversed,
                    points: scaled,
                    ..
                },
                _,
            )] = extra.as_slice()
            else {
                panic!("expected two file sources")
            };
            assert_eq!(pins, &["out", "ref"]);
            assert_eq!(reversed, &["ref", "out"]);
            assert_eq!((*dc, *polar), (Some(2.), Some((3., 45.))));
            assert_eq!(points[0].1.to_bits(), (-0.0f64).to_bits());
            assert_eq!(scaled[1], (1., 6.));
            let lines = plan.reference_lines(0, &cards, &mut BTreeSet::new())?;
            for prefix in ["vw p n ", "iw n p "] {
                assert!(
                    lines
                        .iter()
                        .any(|l| l.text.to_lowercase().starts_with(prefix)
                            && l.text.contains("PWL(")),
                    "{lines:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn waveform_ac_fields_and_groups_keep_independent_draws() -> Result<()> {
        let draw = "{agauss(20,1,1)}";
        let ac = format!("AC {draw} {draw}");
        let key = DrawKey::new(19, 7).named("v1");
        let expected = |key| value(draw, &Env::new(), key);
        for wave in [
            format!("PWL(0 {draw} 1 {draw})"),
            format!("SIN({draw} {draw} 1k)"),
        ] {
            for rhs in [format!("{wave} {ac}"), format!("{ac} {wave}")] {
                let input = cards(&format!("V1 a 0 {rhs}"));
                let deck = Template::new(&input, 19)?
                    .elaborate_run(0, 7, &mut BTreeSet::new())?
                    .0;
                let args = &deck.elements()[0].args;
                let (mag, phase) = deck.ac_polar(0).unwrap();
                assert_eq!(mag.to_bits(), expected(key.named("ac_mag"))?.to_bits());
                assert_eq!(phase.to_bits(), expected(key.named("ac_phase"))?.to_bits());
                let stride = if args[0] == "pwl" { 2 } else { 1 };
                for i in 0..2 {
                    assert_eq!(
                        args[(i + 1) * stride].parse::<f64>()?.to_bits(),
                        expected(key.indexed(i as u64))?.to_bits()
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn deferred_grid_function_can_first_draw_after_the_initial_prefix() -> Result<()> {
        let input = cards(
            ".step param mode list 0 1
.if mode
.func jitter(v) agauss(v,1,1)
.else
.func jitter(v) v
.endif
.step param x list {jitter(2)}",
        );
        let template = Template::new(&input, 19)?;
        for run in [0, 7] {
            let key = template.draw_key(run).named("").grid_operand("x", 0);
            let expected = value("agauss(2,1,1)", &Env::new(), key)?;
            assert_eq!(template.trial_coordinates(0, run, Variation::All)?["x"], 2.);
            assert_eq!(
                template.trial_coordinates(1, run, Variation::All)?["x"].to_bits(),
                expected.to_bits()
            );
        }
        Ok(())
    }

    #[test]
    fn direct_grid_draws_belong_to_axis_and_slot_across_deferred_functions() -> Result<()> {
        let input = cards(
            ".param shared={agauss(2,1,1)}
.step param X list {agauss(2,1,1)} {agauss(2,1,1)}
.func jitter(v) agauss(v,1,1)
.step param Y list {jitter(2)} {jitter(2)} {shared} {shared}",
        );
        let template = Template::new(&input, 19)?;
        for run in [0, 7] {
            let root = template.draw_key(run).named("");
            let draw = |key| value("agauss(2,1,1)", &Env::new(), key);
            for i in 0..8 {
                let coordinates = template.trial_coordinates(i, run, Variation::All)?;
                let x = draw(root.grid_operand("x", i / 4))?;
                let y = draw(if i % 4 < 2 {
                    root.grid_operand("y", i % 4)
                } else {
                    root.named("shared")
                })?;
                assert_ne!(x.to_bits(), y.to_bits());
                assert_eq!(coordinates["x"].to_bits(), x.to_bits());
                assert_eq!(coordinates["y"].to_bits(), y.to_bits());
                if run == 0 {
                    assert_eq!(template.point_parameters(i)?, coordinates);
                }
            }
        }
        Ok(())
    }

    fn elaborate(src: &str) -> Result<SpiceDeck> {
        Ok(Template::new(&cards(src), 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0)
    }

    #[test]
    fn passive_dtemp_shifts_both_coefficients_and_behavioral_kelvin() -> Result<()> {
        let input = cards(
            ".temp 35
.options tnom=25
.param rise=7
R1 a 0 {temper} tc1=.003 dtemp={rise} tc2=.00004
C1 a 0 2p DTEMP=-7 tc1=.003 tc2=.00004
Rb a 0 R={100+v(a)} tc1=.003 tc2=.00004 dtemp={rise}
R2 a 0 35 tc1=.003 tc2=.00004",
        );
        let template = Template::new(&input, 0)?;
        let (deck, extra, ..) = template.elaborate(0, &mut BTreeSet::new())?;
        let factor = |dt: f64| 1. + dt * (0.003 + dt * 0.00004);
        let expected = [35. * factor(17.), 2e-12 * factor(3.), 35. * factor(10.)];
        assert_eq!(deck.elements().len(), expected.len());
        for (element, value) in deck.elements().iter().zip(expected) {
            assert_eq!(element.args[0].parse::<f64>()?.to_bits(), value.to_bits());
        }
        let [(
            Extra::Behavior {
                kind: crate::devices::BehaviorKind::Resistance { kelvin, .. },
                ..
            },
            _,
        )] = extra.as_slice()
        else {
            panic!("expected a behavioral resistor")
        };
        assert_eq!(kelvin.to_bits(), (42_f64 + 273.15).to_bits());
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(reference
            .iter()
            .any(|line| line.text.starts_with("r1 ") && line.text.contains("dtemp=7e0")));
        for bad in [
            "R1 a 0 1 dtemp=-301",
            "C1 a 0 1p dtemp=-301",
            "L1 a 0 1n dtemp=1",
        ] {
            assert!(elaborate(bad).is_err(), "{bad}");
        }
        Ok(())
    }

    #[test]
    fn reference_resistors_keep_local_temperature_after_geometry_binding() -> Result<()> {
        let input = cards(
            ".temp 27
.model sheet r(rsh=1k)
R1 x 0 1k temp=107
R2 x 0 sheet l=1u w=1u dtemp=80
R3 x 0 1k",
        );
        let template = Template::new(&input, 0)?;
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        for name in ["r1", "r2", "r3"] {
            let line = &reference
                .iter()
                .find(|line| split(&line.text).0.eq_ignore_ascii_case(name))
                .unwrap()
                .text;
            assert_eq!(line.ends_with(" dtemp=8e1"), name != "r3", "{line}");
        }
        Ok(())
    }

    #[test]
    fn capacitor_cap_precedence_and_instance_scope() -> Result<()> {
        let deck = elaborate(
            ".temp 30
.param base=2p
.model plate C (cap={base} cj=1 tc1=.01 tnom=20)
.subckt cell p base=3p
C1 p 0 plate l=2 w=4
C2 p 0 {base} plate
C3 p 0 plate 4p
C4 p 0 plate c={base} m=2 scale=3 dtemp=5
C5 p 0 plate cap=0
.ends
X1 a cell",
        )?;
        let expected = [
            2e-12_f64 * 1.1,
            3e-12 * 1.1,
            4e-12 * 1.1,
            3e-12 * (1.15 * 3. * 2.),
        ];
        assert_eq!(deck.elements().len(), 5);
        for (element, value) in deck.elements().iter().zip(expected) {
            assert_eq!(element.args[0].parse::<f64>()?.to_bits(), value.to_bits());
        }
        assert_eq!(&deck.elements()[4].args[1..], ["m", "0"]);
        Ok(())
    }

    #[test]
    fn gf180_zero_voltage_coefficients_lower_to_linear_resistors() -> Result<()> {
        let input = cards(
            ".temp 35
.options tnom=25
.subckt ppolyf_u_1k 1 2 r_temp=1.25 r0=1200 r_vc1=0 r_vc2=0 tc=.01
R1 1 2 r='r_temp*(r0 + 0*abs(v(1,2)))' m=2 tc1=tc
R2 1 2 r='r_temp*(r0 + r_vc1*abs(v(1,2)) + v(1,2)^2*r_vc2)'
.ends
.subckt npolyf_u 1 2 r0=800 r_vc1=0 r_vc2=0
Rn 1 2 r='r0*(1 + abs(v(1,2))*r_vc1 + r_vc2*v(1,2)**2)'
.ends
Xzero a b ppolyf_u_1k m=3
Xlive c d ppolyf_u_1k r_vc1=.01
Xnzero e f npolyf_u m=2
Xnlive g h npolyf_u r_vc2=.01
Xexact p 0 ppolyf_u_1k r_temp=1 r0=1024 tc=0 m=2",
        );
        let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
        let mut linear = BTreeMap::new();
        let mut laws = BTreeMap::new();
        for (device, _) in extra {
            match device {
                Extra::Resistor(name, pins, r) => {
                    linear.insert(name, (pins, r));
                }
                Extra::Behavior {
                    name,
                    p,
                    n,
                    mut expr,
                    kind: crate::devices::BehaviorKind::Resistance { .. },
                    ..
                } => {
                    assert!(!expr.independent(false));
                    expr.bind(&mut |probe| {
                        assert_eq!(probe, &Expr::Voltage(p.clone(), n.clone()));
                        Ok(Expr::Input(0))
                    })?;
                    laws.insert(name, ([p, n], expr));
                }
                _ => panic!("unexpected device"),
            }
        }
        assert_eq!(linear.len(), 1);
        assert_eq!(linear["xexact.r1"], (["p".into(), "0".into()], 256.));
        assert_eq!(laws.len(), 7);
        assert_eq!(laws["xzero.r1"].0, ["a", "b"]);
        assert_eq!(laws["xnzero.rn"].0, ["e", "f"]);
        for v in [-9_f64, 0., 9.] {
            let r = |name: &str| laws[name].1.value(&[v], 0.);
            assert_eq!(r("xzero.r1"), 1500. * (1.1 / 2. / 3.));
            assert_eq!(r("xzero.r2"), 500.);
            assert_eq!(r("xlive.r1"), 1500. * (1.1 / 2.));
            assert_eq!(r("xnzero.rn"), 400.);
            assert_eq!(r("xlive.r2"), 1.25 * (1200. + 0.01 * v.abs()));
            assert_eq!(r("xnlive.rn"), 800. * (1. + 0.01 * v.powi(2)));
            assert_eq!(r("xexact.r2"), 512.);
        }
        Ok(())
    }

    #[test]
    fn resistance_zero_folding_preserves_signed_products_and_sums() -> Result<()> {
        for (law, voltage, expected) in [
            ("0 * v(a)", -1., -0_f64),
            ("v(a) * 0", -0., -0.),
            ("-0.0 * abs(v(a))", 1., -0.),
            ("0 * -abs(v(a))", 1., -0.),
            ("0 + v(a)", -0., 0.),
            ("0 * abs(v(a))", -1., 0.),
        ] {
            let mut expr = Expr::parse(law)?;
            fold_resistance_zeros(&mut expr);
            expr.bind(&mut |_| Ok(Expr::Input(0)))?;
            assert_eq!(
                expr.value(&[voltage], 0.).to_bits(),
                expected.to_bits(),
                "{law}"
            );
        }
        Ok(())
    }

    #[test]
    fn resistance_zero_folding_keeps_overflow_diagnostics() -> Result<()> {
        for (term, voltage) in [
            ("v(a)^1024", 2.),
            ("abs(v(a)**1024)", 2.),
            ("v(a)^2", 1e200),
            ("abs(v(a)*v(a))", 1e200),
        ] {
            let mut expr = Expr::parse(&format!("64 + 0*{term}"))?;
            fold_resistance_zeros(&mut expr);
            expr.bind(&mut |_| Ok(Expr::Input(0)))?;
            assert_eq!(expr.value(&[1.], 0.), 64.);
            assert!(!expr.value(&[voltage], 0.).is_finite(), "{term}");
        }
        Ok(())
    }

    #[test]
    fn resistance_zero_folding_preserves_unknown_branch_errors() -> Result<()> {
        for term in ["i(Vmissing)", "abs(i(Vmissing))"] {
            let input = cards(&format!("R1 a 0 R={{64 + 0*{term}}}"));
            let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
            let stamp = |builder: &mut zams_solve::CircuitBuilder| {
                crate::devices::stamp(
                    &BTreeMap::new(),
                    &extra,
                    false,
                    false,
                    1e12,
                    builder,
                    (false, None),
                )
            };
            let err = stamp(&mut zams_solve::CircuitBuilder::new()).unwrap_err();
            assert!(
                err.to_string()
                    .contains("unknown controlling branch vmissing"),
                "{err}"
            );
            let mut builder = zams_solve::CircuitBuilder::new();
            let node = builder.node("a");
            builder.dependent_voltage("vmissing", node, zams_solve::GROUND)?;
            stamp(&mut builder)?;
        }
        Ok(())
    }

    #[test]
    fn resistance_zero_folding_keeps_dtemp_noise_temperature() -> Result<()> {
        let input = cards(".temp 35\nR1 a 0 R={64 + 0*abs(v(a))} dtemp=7");
        let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
        let [(
            Extra::Behavior {
                kind: crate::devices::BehaviorKind::Resistance { kelvin, .. },
                expr,
                ..
            },
            _,
        )] = extra.as_slice()
        else {
            panic!("expected device-specific thermal noise")
        };
        assert_eq!(kelvin.to_bits(), (42_f64 + 273.15).to_bits());
        assert_eq!(expr.constant_value()?, 64.);
        Ok(())
    }

    #[test]
    fn resistance_zero_folding_requires_exact_scaled_reciprocal() -> Result<()> {
        let input = cards("R1 a 0 R={20 + 0*abs(v(a))} m=2\nR2 b 0 R={20 + 0*abs(v(b))} m=5");
        let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
        let [(Extra::Behavior { expr, .. }, _), (Extra::Resistor(_, _, exact), _)] =
            extra.as_slice()
        else {
            panic!("expected only the exact reciprocal to lower")
        };
        let r = expr.constant_value()?;
        assert_eq!(r, 10.);
        assert_ne!((3. / r).to_bits(), (3. * r.recip()).to_bits());
        assert_eq!(*exact, 4.);
        assert_eq!((3. / exact).to_bits(), (3. * exact.recip()).to_bits());
        Ok(())
    }

    #[test]
    fn resistance_zero_folding_requires_structural_zeros_and_safe_operands() -> Result<()> {
        let fold = |s: &str| -> Result<Expr> {
            let mut expr = Expr::parse(s)?;
            fold_resistance_zeros(&mut expr);
            Ok(expr)
        };
        assert_eq!(fold("42 - (0 / 2)*abs(i(vs))")?.constant_value()?, 42.);
        assert_eq!(fold("-0 + 0")?.constant_value()?.to_bits(), 0);
        for s in ["0 * -1", "0 / -1", "-0.0 - 0"] {
            assert_eq!(
                fold(s)?.constant_value()?.to_bits(),
                (-0_f64).to_bits(),
                "{s}"
            );
        }
        for s in [
            "42 + (1-1)*v(a)",
            "42 + -0.0*v(a)",
            "42 + (0 * -1)*v(a)",
            "42 + 0/v(a)",
            "42 + 0*(1/v(a))",
            "42 + 0*sqrt(v(a))",
            "42 + 0*v(a) + time",
        ] {
            assert!(!fold(s)?.independent(false), "{s}");
        }
        for s in ["42 + 0/0", "42 + 0*exp(1000)", "42 + 0*(1/0)"] {
            assert!(fold(s)?.constant_value().is_err(), "{s}");
        }
        for v in [-0., f64::NAN, f64::INFINITY] {
            let mut expr = Expr::parse("vc*abs(v(a))")?;
            expr.bind(&mut |e| match e {
                Expr::Name(_) => Ok(Expr::Number(v)),
                _ => Ok(e.clone()),
            })?;
            fold_resistance_zeros(&mut expr);
            assert!(!expr.independent(false));
        }
        Ok(())
    }

    #[test]
    fn gf180_ppolyf_u_1k_and_cap_mim_2f0_m4m5_noshield() -> Result<()> {
        // Reduced terminal sheet and substrate pair, plus the MIM model default.
        let deck = elaborate(
            ".temp 35
.subckt ppolyf_u_1k 1 2 3 r_length=4u r_width=2u dtemp=0
.model ppolyf_u_1k_t r rsh=85.45 tc1=-7.92e-3 tc2=4.25e-5 tnom=25
.model fox_sub c cox=8.85e-5 tc1=.002 tc2=.00003 tnom=25
rt1 1 2 ppolyf_u_1k_t l=1u w=r_width dtemp=dtemp
c1 1 3 fox_sub l='r_length/2' w=r_width dtemp=dtemp
.ends
.subckt cap_mim_2f0_m4m5_noshield p n w=4 l=5 dtemp=0
.model mim c cap='2f*w*l' tc1=1.46e-5 tc2=-5.55e-8 tnom=25
c_cap p n mim dtemp=dtemp
.ends
Xr a b 0 ppolyf_u_1k dtemp=7
Xc b 0 cap_mim_2f0_m4m5_noshield dtemp=-4",
        )?;
        let expected = [
            85.45_f64 * (1. + 17. * (-7.92e-3 + 17. * 4.25e-5)) * 0.5,
            8.85e-5 * 2e-6 * 2e-6 * (1. + 17. * (0.002 + 17. * 0.00003)),
            2e-15 * 4. * 5. * (1. + 6. * (1.46e-5 - 6. * 5.55e-8)),
        ];
        assert_eq!(deck.elements().len(), expected.len());
        for (element, value) in deck.elements().iter().zip(expected) {
            assert_eq!(element.args[0].parse::<f64>()?.to_bits(), value.to_bits());
        }
        Ok(())
    }

    fn op_bits(deck: &SpiceDeck) -> Result<Vec<u64>> {
        assert!(deck.libraries.is_empty());
        // These tests use only built-in devices.
        let mut circuit = unsafe { deck.build_circuit()? };
        let op = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        Ok(op.iter().map(|x| x.to_bits()).collect())
    }

    // One master per call exercises the ordinary expansion path with the same
    // model hoisting, generated definition IDs and native hierarchy reader.
    fn mos_array(count: usize, shared: bool, model: &str) -> Cards {
        let mut src = String::from("Vdd vdd 0 1.8\nVg g 0 1.1\n.param unit=1u\n");
        for i in 0..count {
            let master = if shared { 0 } else { i };
            if master == i {
                writeln!(
                    src,
                    ".subckt Fet{i} d g w=0 l=0
.param vt={{.4+w/l*.01}}
{model}
M.A d g 0 0 nch w={{w}} l={{l}}
.ends"
                )
                .unwrap();
            }
            writeln!(src, "R{i} vdd d{i} 1k").unwrap();
            if i % 2 == 0 {
                writeln!(src, "X.{i} d{i} g FET{master} l=1u w=2u").unwrap();
            } else {
                writeln!(src, "X.{i} d{i} g fet{master} w={{unit*2}} l={{unit}}").unwrap();
            }
        }
        cards(&src)
    }

    #[test]
    fn repeated_mos_wrappers_expand_and_bind_once() -> Result<()> {
        for (model, bins) in [
            (".model nch nmos level=54 version=4.5.0 vth0={vt}", 0),
            (
                ".model nch.1 nmos level=54 version=4.5.0 lmin=0 lmax=2u wmin=0 wmax=3u vth0={vt}
.model nch.2 nmos level=54 lmin=0 lmax=2u wmin=3u wmax=4u vth0={unused}",
                1,
            ),
        ] {
            for count in [1, 2, 8] {
                let run = |shared| -> Result<_> {
                    let input = mos_array(count, shared, model);
                    let (deck, _, _, _, _, router, ..) =
                        Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
                    let expansions = if shared { 1 } else { count };
                    assert_eq!(router.wrapper_hits, count - expansions);
                    assert_eq!(router.bin_bindings, bins * expansions);
                    assert_eq!(router.cards.len(), 1);
                    assert_eq!(deck.models.len(), 1);
                    let (name, card) = deck.models.first_key_value().unwrap();
                    let route = &router.cards[name];
                    assert!(route.requires_descriptor);
                    let devices = deck.elements();
                    assert_eq!(devices.len(), 2 + 2 * count);
                    for i in 0..count {
                        let mos = &devices[3 + 2 * i];
                        assert_eq!(mos.name, format!("x%2e{i}.m%2ea"));
                        assert_eq!(mos.nodes[0], format!("d{i}"));
                        assert_eq!(&mos.args[0], name);
                    }
                    Ok((
                        format!("{deck:?}"),
                        card.numeric
                            .iter()
                            .map(|(_, v)| v.to_bits())
                            .collect::<Vec<_>>(),
                        route
                            .bounds
                            .values()
                            .map(|v| v.to_bits())
                            .collect::<Vec<_>>(),
                    ))
                };
                assert_eq!(run(true)?, run(false)?);
            }
        }
        Ok(())
    }

    #[test]
    fn mos_wrapper_operating_points_match_on_one_and_twenty_threads() -> Result<()> {
        for count in [1, 2, 8] {
            let model = ".model nch __cli_nmos1 vto={vt} kp=100u lambda=.02";
            let input = mos_array(count, true, model);
            let unique = mos_array(count, false, model);
            let template = Template::new(&input, 0)?;
            let run = |t: &Template| -> Result<_> {
                let (deck, _, _, _, _, router, ..) = t.elaborate(0, &mut BTreeSet::new())?;
                Ok((op_bits(&deck)?, router.wrapper_hits))
            };
            let (expected, hits) = run(&Template::new(&unique, 0)?)?;
            assert_eq!(hits, 0);
            assert_eq!(run(&template)?, (expected.clone(), count - 1));
            std::thread::scope(|s| {
                let workers: Vec<_> = (0..20)
                    .map(|_| s.spawn(|| run(&template).unwrap()))
                    .collect();
                for worker in workers {
                    assert_eq!(worker.join().unwrap(), (expected.clone(), count - 1));
                }
            });
        }
        Ok(())
    }

    #[test]
    fn mos_wrapper_replay_keeps_local_routes_and_include_diagnostics() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("devices.sp");
        let models = dir.0.join("models.inc");
        std::fs::write(
            &models,
            ".model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=3u vth0={vt}
.model aux pmos level=54 vth0={-vt}",
        )?;
        std::fs::write(
            &path,
            "local routes
.subckt fet d vt=0
.include models.inc
M1 d g mid.% 0 nch l=1u w=2u
M2 mid.% g 0 0 aux l=1u w=2u
.ends
X.A a fet vt=.4
X%B b fet vt=.4000000000000001
X.C c FET vt={.2+.2}
.tran 1n 10n",
        )?;
        let input = Cards::load(&path)?;
        let mut inputs = BTreeSet::new();
        // Standalone transient witnesses retain every qualified model, even
        // when the expansion pass has already reused an earlier wrapper.
        let (mut deck, _, _, _, _, router, ..) =
            Template::with_pins(&input, 0, None, DrawKey::default())?.elaborate(0, &mut inputs)?;
        assert!(inputs.contains(&models.canonicalize()?));
        assert_eq!(router.wrapper_hits, 1);
        assert_eq!(router.bin_bindings, 2);
        assert_eq!(router.cards.len(), 6);
        for (i, path) in ["x%2ea", "x%25b", "x%2ec"].into_iter().enumerate() {
            let top = &deck.elements()[i * 2];
            let bottom = &deck.elements()[i * 2 + 1];
            assert_eq!(top.nodes[2], format!("{path}.mid%2e%25"));
            assert_eq!(top.nodes[2], bottom.nodes[0]);
            let vt = if i == 1 { 0.4000000000000001_f64 } else { 0.4 };
            for (e, name, threshold, line) in [(top, "nch%2e1", vt, 1), (bottom, "aux", -vt, 2)] {
                let key = format!("{path}.{name}");
                assert_eq!(e.args[0], key);
                assert_eq!(router.cards[&key].source.as_ref().unwrap().line, line);
                let value = deck.models[&key]
                    .numeric
                    .iter()
                    .find(|(k, _)| k == "vth0")
                    .unwrap()
                    .1;
                assert_eq!(value.to_bits(), threshold.to_bits());
            }
        }
        assert_eq!(
            router.bind(&mut deck, &[]).unwrap_err().to_string(),
            format!(
                "{}:1: model x%2ea.nch%2e1 requires loaded OSDI descriptor bsim4_ecl",
                models.display()
            )
        );
        Ok(())
    }

    #[test]
    fn mos_wrapper_draws_are_never_replayed() -> Result<()> {
        let input = mos_array(8, true, ".model nch nmos level=54 vth0={agauss(vt,.01,1)}");
        let (deck, _, _, _, _, router, ..) =
            Template::new(&input, 93)?.elaborate(0, &mut BTreeSet::new())?;
        assert_eq!(router.wrapper_hits, 0);
        assert_eq!(router.cards.len(), 8);
        let values: BTreeSet<_> = deck
            .models
            .values()
            .map(|card| {
                card.numeric
                    .iter()
                    .find(|(k, _)| k == "vth0")
                    .unwrap()
                    .1
                    .to_bits()
            })
            .collect();
        assert_eq!(values.len(), 8);
        Ok(())
    }

    #[test]
    fn child_table_reuses_inherited_keys_and_restores_deferred_bindings() -> Result<()> {
        let input = cards(
            ".subckt cell p hidden=1 gain=2
.if gain
.param offset=3 local={offset+gain}
.endif
Xnested p sibling
.ends
.subckt sibling p
.temp {hidden}
.ends",
        );
        let root = Block::read(&mut input.lines.iter(), None)?;
        let parent = Scope {
            env: [
                ("untouched".into(), 1.),
                ("hidden".into(), 5.),
                ("gain".into(), -0.),
                ("offset".into(), 1.0000000000000002),
            ]
            .into_iter()
            .collect(),
            ..Scope::point(Env::new())
        };
        let frame = Frame {
            block: &root,
            scope: &parent,
            models: &ModelIndex::default(),
            bipolar: false,
            declarations: &BTreeMap::new(),
            definitions: &RefCell::default(),
        };
        let child = Scope {
            path: "x1".into(),
            env: parent.env.child(),
            deferred_args: BTreeSet::from(["hidden".into()]),
            ..Scope::point(Env::from([("gain".into(), 7.)]))
        };
        assert!(std::ptr::eq(
            child.env.get("untouched").unwrap(),
            parent.env.get("untouched").unwrap(),
        ));
        let mut expansion = Expansion {
            collecting_temperature: true,
            ..Default::default()
        };
        expansion.render(&root.children["cell"], &[frame], child, &mut Vec::new())?;
        // The unresolved argument also shadows the global in Xnested.
        assert_eq!(expansion.selected_temperature.operating, None);
        assert!(expansion
            .deferred_temperature_error
            .as_deref()
            .is_some_and(|e| e.contains("hidden")));
        let next = parent.env.child();
        for (name, value) in [
            ("hidden", 5_f64),
            ("gain", -0.),
            ("offset", 1.0000000000000002),
        ] {
            assert_eq!(next.get(name).unwrap().to_bits(), value.to_bits(), "{name}");
        }
        assert!(!next.contains_key("local"));
        Ok(())
    }

    #[test]
    fn nested_siblings_preserve_lexical_values_and_named_draws_across_threads() -> Result<()> {
        let input = cards(
            ".param shared=agauss(1000,2,1)
V1 rail 0 1
R1 rail out 100
.subckt bank p base=2
.subckt leaf p delta=0
.if delta
.param base=30
.endif
.param jitter=agauss(0,1,1)
Rload p 0 {shared+base+delta+jitter}
.ends
.subckt caller p base=7
Xhot p leaf delta={base}
Xcold p leaf
.ends
Xwrap p caller
Xlast p leaf
.ends
Xa out bank base=11
Xb out bank",
        );
        let template = Template::new(&input, 19)?;
        let sample = |run| -> Result<Vec<u64>> {
            let deck = template.elaborate_run(0, run, &mut BTreeSet::new())?.0;
            let seed = DrawKey::new(19, run);
            let shared = value(
                "agauss(1000,2,1)",
                &Env::new(),
                seed.named("").named("shared"),
            )?;
            let mut loads = 0;
            for element in deck.elements() {
                let Some(path) = element.name.strip_suffix(".rload") else {
                    continue;
                };
                // The caller supplies both the explicit argument and the
                // free parameter. A selected local declaration takes priority.
                let (base, delta) = if path.ends_with(".xhot") {
                    (30., 7.)
                } else if path.ends_with(".xcold") {
                    (7., 0.)
                } else if path.starts_with("xa.") {
                    (11., 0.)
                } else {
                    (2., 0.)
                };
                let jitter = value(
                    "agauss(0,1,1)",
                    &Env::new(),
                    seed.named(path).named("jitter"),
                )?;
                let actual = element.args[0].parse::<f64>()?;
                assert_eq!(
                    actual.to_bits(),
                    (shared + base + delta + jitter).to_bits(),
                    "{path}"
                );
                loads += 1;
            }
            assert_eq!(loads, 6);
            op_bits(&deck)
        };
        let serial = (0..20).map(sample).collect::<Result<Vec<_>>>()?;
        assert_ne!(serial[0], serial[1]);
        std::thread::scope(|scope| {
            let threads: Vec<_> = (0..20)
                .map(|run| scope.spawn(move || sample(run).unwrap()))
                .collect();
            for (thread, expected) in threads.into_iter().zip(serial) {
                assert_eq!(thread.join().unwrap(), expected);
            }
        });
        Ok(())
    }

    #[test]
    fn forwarded_nodes_and_local_models_share_the_declaring_prefix() {
        let parent = Scope {
            path: "x1.x%2e2".into(),
            definition: "cell".into(),
            ..Default::default()
        };
        let globals = BTreeSet::from(["v.dd".into()]);
        let pin = parent.node_binding("a.%", &globals);
        let child = Scope {
            path: parent.name("X3"),
            ports: BTreeMap::from([("p".into(), pin.clone())]),
            ..Default::default()
        };
        let forwarded = child.node_binding("p", &globals);
        assert!(Rc::ptr_eq(&pin.local, &forwarded.local));
        assert_eq!(child.node("P", &globals), "x1.x%2e2.a%2e%25");
        assert_eq!(child.node("GND", &globals), "0");
        assert_eq!(child.node("V.DD", &globals), "v%2edd");
        assert!(child.prefix.get().is_none());

        let lines = cards(".model j.a d is=1e-14\n.model j%b d is=2e-14");
        let mut cache = ModelCache::default();
        for (name, line) in ["j.a", "j%b"].into_iter().zip(&lines.lines) {
            cache.record(&parent.definition, &parent, name, &line.text, false, None);
        }
        let prefix = forwarded.prefix.as_ref().unwrap();
        let models = &cache.definitions["cell"];
        assert_eq!(models.len(), 2);
        for (key, model) in models {
            assert!(Rc::ptr_eq(prefix, model.name.prefix.as_ref().unwrap()));
            assert_eq!(model.name.qualified(), parent.name(key));
        }
        let weak = Rc::downgrade(prefix);
        drop((parent, pin, child, forwarded));
        assert!(weak.upgrade().is_some());
        drop(cache);
        assert!(weak.upgrade().is_none());
    }

    #[test]
    fn deferred_bins_release_forwarded_pins_before_selection() -> Result<()> {
        let input = cards(
            ".model m.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u vth0={vt}
M1 p g 0 0 m l=1u w=1u",
        );
        let block = Block::read(&mut input.lines.iter(), None)?;
        let parent = Scope {
            path: "xparent".into(),
            ..Default::default()
        };
        let pin = parent.node_binding("net", &BTreeSet::new());
        let prefix = Rc::downgrade(pin.prefix.as_ref().unwrap());
        let scope = Scope {
            path: parent.name("Xchild"),
            ports: BTreeMap::from([("p".into(), pin)]),
            ..Scope::point(Env::from([("vt".into(), 0.45)]))
        };
        drop(parent);
        let mut expansion = Expansion::default();
        let mut out = Vec::new();
        expansion.render(&block, &[], scope, &mut out)?;
        assert!(prefix.upgrade().is_none());
        expansion.finish_bins(&mut out)?;
        assert!(expansion.router.cards.contains_key("xparent.xchild.m%2e1"));
        Ok(())
    }

    #[test]
    fn deep_forwarding_matches_local_models_and_twenty_threads_bit_for_bit() -> Result<()> {
        let mut src = String::from(
            ".step param bias 0.01 0.20 0.01
V1 in 0 {bias}
.subckt cell0 p k=1
.nodeset v(p)={k}
.model j d is={k*1e-14}
D1 p 0 j
.ends\n",
        );
        for depth in 1..=12 {
            writeln!(src, ".subckt cell{depth} p k=1")?;
            writeln!(src, "Xnext p cell{} k={{k+1}}\n.ends", depth - 1)?;
        }
        src.push_str(
            ".subckt wrapper p
R1 p mid.% 1k
Xcall mid.% cell12 k=2
.ends
X.A in wrapper
X%B in wrapper",
        );
        let cached = cards(&src);
        let local = cards(&format!(".param bypass=agauss(0,0,1)\n{src}"));
        let cached = Template::new(&cached, 17)?;
        let local = Template::new(&local, 17)?;
        assert_eq!(cached.point_count(), 20);
        let run = |template: &Template, i, models| -> Result<Vec<u64>> {
            let (deck, extra, ..) = template.elaborate(i, &mut BTreeSet::new())?;
            assert_eq!(deck.models.len(), models);
            assert_eq!(extra.len(), 2);
            for ((device, _), path) in extra.iter().zip(["x%2ea", "x%25b"]) {
                let Extra::Nodeset(node, value) = device else {
                    panic!("expected a nodeset");
                };
                assert_eq!(node, &format!("{path}.mid%2e%25"));
                assert_eq!(value.to_bits(), 14f64.to_bits());
            }
            op_bits(&deck)
        };
        let mut serial = Vec::new();
        for i in 0..20 {
            let bits = run(&cached, i, 1)?;
            assert_eq!(bits, run(&local, i, 2)?);
            serial.push(bits);
        }
        assert_ne!(serial[0], serial[19]);
        std::thread::scope(|scope| {
            let threads: Vec<_> = (0..20)
                .map(|i| {
                    let cached = &cached;
                    scope.spawn(move || run(cached, i, 1).unwrap())
                })
                .collect();
            for (thread, bits) in threads.into_iter().zip(serial) {
                assert_eq!(thread.join().unwrap(), bits);
            }
        });
        Ok(())
    }

    #[test]
    fn shared_diodes_match_local_cards_across_alter_steps_and_temperature_overrides() -> Result<()>
    {
        let src = ".param factor=1
.step param bias list .1 .15 .2 .25 .3
.step temp list 10 60
.temp 77
.subckt cell p size=1 nominal=25
.option tnom={nominal}
D1 p 0 j area={size}
.model j D(is={factor*1e-14*(temper+273)/300})
.ends
V1 a 0 {bias}
X1 a cell size=1
X2 a cell size=2
X3 a cell size=3 nominal=45
X4 a cell size=4 nominal=45
.alter second
.param factor=2";
        let cached = cards(src);
        // A zero-spread draw deliberately exercises the unshared path.
        let local = cards(&format!(".param bypass=agauss(0,0,1)\n{src}"));
        let cached = Template::new(&cached, 17)?;
        let local = Template::new(&local, 17)?;
        assert_eq!(cached.point_count(), 20);
        let run = |template: &Template, i, count| -> Result<Vec<u64>> {
            let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(deck.models.len(), count);
            assert!(matches!(deck.options["temp"].parse::<f64>()?, 10. | 60.));
            op_bits(&deck)
        };
        let mut serial = Vec::new();
        for i in 0..20 {
            let bits = run(&cached, i, 2)?;
            assert_eq!(bits, run(&local, i, 4)?);
            serial.push(bits);
        }
        assert_ne!(serial[0], serial[10]);
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..20)
                .map(|i| {
                    let cached = &cached;
                    scope.spawn(move || run(cached, i, 2).unwrap())
                })
                .collect();
            for (thread, bits) in handles.into_iter().zip(serial) {
                assert_eq!(thread.join().unwrap(), bits);
            }
        });
        Ok(())
    }

    #[test]
    fn mismatch_draws_stay_local_even_when_values_coincide() -> Result<()> {
        for rhs in [
            "{gauss(1e-14,.1,3)}",
            "{agauss(1e-14,1e-15,3)}",
            "{agauss(1e-14,0,3)}",
        ] {
            let input = cards(&format!(".subckt cell a\n.model j d is={rhs}\nD1 a 0 j\n.ends\nX1 p cell\nX2 p cell\nV1 p 0 .3"));
            let template = Template::new(&input, 93)?;
            for run in 0..4 {
                let deck = template.elaborate_run(0, run, &mut BTreeSet::new())?.0;
                let mut reference = String::from("V1 p 0 .3\n");
                for path in ["x1", "x2"] {
                    let seed = template.draw_key(run).named(path).named("j").named("is");
                    let expected = value(rhs, &Env::new(), seed)?;
                    let model = &deck.models[&format!("{path}.j")];
                    assert_eq!(model.numeric[0].1.to_bits(), expected.to_bits());
                    writeln!(
                        reference,
                        ".model {path} d is={expected:e}\nD{path} p 0 {path}"
                    )?;
                }
                let reference = parse_spice_lines(cards(&reference).lines)?;
                assert_eq!(op_bits(&deck)?, op_bits(&reference)?);
            }
        }
        Ok(())
    }

    #[test]
    fn aliases_preserve_lexical_shadowing_bare_reads_and_user_names() -> Result<()> {
        let input = cards(
            r#".model __ZAMS_MCACHE_1 mos4 vth0=.7
.subckt cell p v=1
.subckt leaf a
N1 a 0 j
.ends
X1 p leaf
.model j mos4 vth0=v label="fast"
.subckt inner a
N2 a 0 j
.model j mos4 vth0={v-v} label="slow"
.ends
X2 p inner
.ends
X1 p cell v=1
X2 p cell v=1
X3 p cell v=1.0000000000000002
X4 p cell v=1.0000000000000002
N3 p 0 __zams_mcache_1"#,
        );
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        // Both v-v results are +0, but the two dependencies differ by one ULP.
        assert_eq!(deck.models.len(), 5);
        let devices = deck.elements();
        assert_eq!(devices.len(), 9);
        assert_eq!(devices[8].args[0], "__zams_mcache_1");
        for (i, e) in devices[..8].iter().enumerate() {
            let model = &deck.models[&e.args[0]];
            let value: f64 = if i < 4 { 1. } else { 1.0000000000000002 };
            let (x, label) = if i % 2 == 0 {
                (value, "fast")
            } else {
                (0., "slow")
            };
            assert_eq!(model.numeric[0].1.to_bits(), x.to_bits());
            assert_eq!(model.strings[0].1, label);
        }
        Ok(())
    }

    #[test]
    fn evaluated_cards_match_across_spellings_but_keep_signed_zero_and_strings() -> Result<()> {
        let input = cards(
            r#".subckt cell p
.model a mos4 vth0={0} label="fast"
.model b MOS4 (VTH0=0.00 label="fast")
.model c mos4 vth0=-0 label="fast"
.model d mos4 vth0=0 label="slow"
N1 p 0 a
N2 p 0 b
N3 p 0 c
N4 p 0 d
.ends
X1 a cell
X2 b cell"#,
        );
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        assert_eq!(deck.models.len(), 3);
        let (groups, remainder) = deck.elements().as_chunks::<4>();
        assert_eq!(groups.len(), 2);
        assert!(remainder.is_empty());
        for devices in groups {
            assert_eq!(devices[0].args[0], devices[1].args[0]);
            for (i, e) in devices.iter().enumerate() {
                let card = &deck.models[&e.args[0]];
                let value: f64 = if i == 2 { -0. } else { 0. };
                assert_eq!(card.numeric[0].1.to_bits(), value.to_bits());
                assert_eq!(card.strings[0].1, if i == 3 { "slow" } else { "fast" });
            }
        }
        Ok(())
    }

    #[test]
    fn bjt_substrate_and_area_are_not_model_references() -> Result<()> {
        let input = cards(
            ".model root npn
.subckt cell c b area=2
Q1 c b 0 sub root
Q2 c b 0 sub area
Q3 c b 0 sub area={area+1}
Q4 c b 0 sub area m=2
.model sub npn is={1e-16}
.ends
X1 a b cell
X2 a b cell",
        );
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let elements = deck.elements();
        assert_eq!(elements[0].nodes[3], "x1.sub");
        assert_eq!(elements[0].args[0], "root");
        // Native solvers may fold M into area or store it separately.
        let native = parse_spice_lines(input.lines.clone())?;
        let multiplied_area = native.elements()[3].args[1].parse::<f64>()?;
        for (element, area) in elements[1..4].iter().zip([2., 3., multiplied_area]) {
            assert_eq!(element.args[0], "__zams_mcache_1");
            assert_eq!(element.args[1].parse::<f64>()?, area);
        }
        Ok(())
    }

    #[test]
    fn standalone_transient_witness_preserves_model_names_per_plan() -> Result<()> {
        let mut input = cards(
            ".subckt cell p
.model j d is={1e-14}
D1 p 0 j
.ends
X1 a cell
X2 b cell
.tran 1n 10n",
        );
        let point = |input: &Cards| {
            crate::deck::DeckPlan::new(input, &BTreeMap::new(), None)?.point(0, &Default::default())
        };
        for analysis in [Some("tran"), None, Some("tran")] {
            input.analysis = analysis.map(str::to_owned);
            let deck = point(&input)?;
            let [first, second] = deck.elements() else {
                panic!("expected two diodes");
            };
            if analysis.is_none() {
                assert_eq!(first.args[0], "x1.j");
                assert_eq!(second.args[0], "x2.j");
            } else {
                assert_eq!(first.args[0], second.args[0]);
            }
        }
        input.analysis = None;
        input.lines.pop();
        assert_eq!(point(&input)?.models.len(), 1);
        Ok(())
    }

    #[test]
    fn local_tnom_keeps_mos1_osdi_and_foundry_cards_in_each_instance() -> Result<()> {
        let src = ".option tnom=27
.subckt cell p
.option tnom=65
.model mos __cli_nmos1 vto={0.4}
.model native mos4 vth0={0.5}
.model foundry nmos level=54 vth0=0.6
.model bipolar NPN level=9
.model j D is=1e-14
M1 p p 0 0 mos
N1 p p 0 0 native
M2 p p 0 0 foundry
Q1 p p 0 0 bipolar
D1 p 0 j
.ends
X1 a cell";
        let single = elaborate(src)?;
        let pair = elaborate(&format!("{src}\nX2 b cell"))?;
        // Only the diode can carry its local default to the root.
        assert_eq!(single.models.len(), 5);
        assert_eq!(pair.models.len(), 9);
        assert_eq!(pair.elements().len(), 10);
        for (i, devices) in pair.elements().as_chunks::<5>().0.iter().enumerate() {
            for (element, name) in devices.iter().zip(["mos", "native", "foundry", "bipolar"]) {
                assert_eq!(element.args[0], format!("x{}.{name}", i + 1));
                let original = &single.models[&format!("x1.{name}")];
                let repeated = &pair.models[&element.args[0]];
                assert_eq!(repeated.model_type, original.model_type);
                assert_eq!(repeated.numeric, original.numeric);
            }
            let diode = &pair.models[&devices[4].args[0]];
            assert_eq!(diode.numeric, single.models["x1.j"].numeric);
            assert!(diode.numeric.contains(&("tnom".into(), 65.)));
        }
        Ok(())
    }

    #[test]
    fn sibling_calls_inherit_the_callers_nominal_temperature() -> Result<()> {
        let src = ".option tnom=35
.subckt leaf p
.model j d is={1e-14}
D1 p 0 j
.ends
.subckt wrapper p
.option tnom=60
X1 p leaf
X2 p leaf
.ends
X1 p wrapper
V1 p 0 .35";
        let shared = elaborate(src)?;
        let local = elaborate(&format!(".param bypass=gauss(0,0,1)\n{src}"))?;
        assert_eq!(shared.models.len(), 1);
        assert_eq!(local.models.len(), 2);
        // Older solvers inherit 60 from the caller. Lexical solvers leave
        // the card at the root default of 35. Follow native expansion exactly.
        let native = parse_spice_lines(cards(src).lines)?;
        assert_eq!(
            shared.models["__zams_mcache_1"].numeric,
            native.models["x1.x1.j"].numeric
        );
        assert_eq!(op_bits(&shared)?, op_bits(&local)?);
        Ok(())
    }

    #[test]
    fn hoisted_junctions_match_native_tnom_across_sibling_scopes() -> Result<()> {
        let src = ".option tnom=35
.subckt library p
.option tnom=45
.model outer d is=3e-15
.subckt leaf p
.model j d is={1e-14}
.model n npn is=1e-15
.model b pnp is=2e-15
.model fixed d tnom=23
D1 p 0 j
Q1 p p 0 n
Q2 0 0 p b
D2 p 0 fixed
D3 p 0 outer
.ends
.subckt caller p nominal=60
.option tnom={nominal}
X1 p leaf
X2 p leaf
.ends
Xa p caller
Xb p caller nominal=75
.ends
Xlib1 p library
Xlib2 p library
V1 p 0 .35";
        let native = parse_spice_lines(cards(src).lines)?;
        let shared = elaborate(src)?;
        assert_eq!(native.models.len(), 34);
        assert_eq!(shared.elements().len(), 41);
        for (cached, original) in shared.elements()[..40].iter().zip(native.elements()) {
            assert!(cached.args[0].starts_with("__zams_mcache_"));
            let model = &shared.models[&cached.args[0]];
            let expected = &native.models[&original.args[0]];
            assert_eq!(model.model_type, expected.model_type);
            assert_eq!(model.numeric, expected.numeric, "{}", original.args[0]);
            if original.args[0].ends_with(".outer") {
                assert!(model.numeric.contains(&("tnom".into(), 45.)));
            }
        }
        assert_eq!(op_bits(&shared)?, op_bits(&native)?);
        Ok(())
    }

    #[test]
    fn a_late_included_draw_keeps_the_whole_point_local() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("test.sp");
        std::fs::write(dir.0.join("draw.inc"), ".param mismatch=AGAUSS(0,0,1)")?;
        std::fs::write(
            &path,
            "included mismatch
.subckt cell p draw=0
.if draw
.include draw.inc
.endif
.model j d is={1e-14}
D1 p 0 j
.ends
X1 p cell
X2 p cell
X3 p cell draw=1
V1 p 0 .3",
        )?;
        let input = Cards::load(&path)?;
        let deck = Template::new(&input, 91)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        for i in 1..=3 {
            assert!(deck.models.contains_key(&format!("x{i}.j")));
        }
        Ok(())
    }

    #[test]
    fn compiled_bin_keys_distinguish_bounds_and_strings() -> Result<()> {
        let input = cards(
            ".subckt cell d
.model a.1 nmos level=54 version=4.5.0 lmin=0 lmax=1 wmin=0 wmax=1
.model b.1 nmos level=54 version=4.6.0 lmin=0 lmax=1 wmin=0 wmax=1
.model c.1 nmos level=54 version=4.5.0 lmin=0 lmax=2 wmin=0 wmax=1
M1 d d 0 0 a w=.5 l=.5
M2 d d 0 0 b w=.5 l=.5
M3 d d 0 0 c w=.5 l=.5
.ends
X1 p cell
X2 p cell",
        );
        let (deck, _, _, _, _, router, ..) =
            Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
        assert_eq!(deck.models.len(), 3);
        for (i, e) in deck.elements().iter().enumerate() {
            let name = &e.args[0];
            assert_eq!(
                deck.models[name].strings[0].1,
                ["4.5.0", "4.6.0", "4.5.0"][i % 3]
            );
            assert_eq!(router.cards[name].bounds["lmax"], [1., 1., 2.][i % 3]);
        }
        Ok(())
    }

    #[test]
    fn repeated_parameter_include_preserves_large_deck_operating_point() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("diodes.sp");
        std::fs::write(
            dir.0.join("params.inc"),
            ".param saturation={base*(1+corner)}\n.param base=1e-14",
        )?;
        let mut src = String::from(
            "parallel diodes
V1 rail 0 .6
R1 rail out 100
.subckt cell p corner=0 size=1
.include params.inc
.model j d is={saturation}
D1 p 0 j area={size}
.ends\n",
        );
        for i in 0..400 {
            writeln!(src, "X{i} out cell corner={} size={}", i % 2, i + 1)?;
        }
        let run = |src: &str, count| -> Result<Vec<u64>> {
            std::fs::write(&path, src)?;
            let input = Cards::load(&path)?;
            let deck = Template::new(&input, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            assert_eq!(deck.models.len(), count);
            assert_eq!(deck.elements().len(), 402);
            op_bits(&deck)
        };
        let shared = run(&src, 2)?;
        // An unused zero-spread draw keeps the same circuit on the local path.
        src.push_str(".param bypass=gauss(0,0,1)\n");
        assert_eq!(shared, run(&src, 400)?);
        Ok(())
    }

    #[test]
    fn hundreds_of_wrappers_share_only_the_selected_cards() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("test.sp");
        let inc = dir.0.join("models.inc");
        std::fs::write(
            &inc,
            ".param threshold={.4+corner*.1}
.model family.1 nmos level=54 version=4.5.0 lmin=0 lmax=1e-5 wmin=0 wmax=1e-5 vth0={threshold}
.model family.2 nmos level=54 lmin=0 lmax=1e-5 wmin=1e-5 wmax=2e-5 vth0={undefined}",
        )?;
        let mut src = String::from(
            "wrappers
.option scale=1u
.subckt cell d g w=1 l=1 mult=1 corner=0
.include models.inc
M1 d g 0 0 family w={w} l={l} m={mult} nf={mult} as={w} ad={l} dtemp={mult}
.ends\n",
        );
        for i in 0..400 {
            writeln!(
                src,
                "X{i} d g cell w={} l={} mult={} corner={}",
                i % 9 + 1,
                i % 7 + 1,
                i + 1,
                i % 2
            )?;
        }
        std::fs::write(&path, src)?;
        let input = Cards::load(&path)?;
        let template = Template::new(&input, 0)?;
        let mut inputs = BTreeSet::new();
        let (deck, _, _, _, _, router, ..) = template.elaborate(0, &mut inputs)?;
        assert!(inputs.contains(&inc.canonicalize()?));
        assert_eq!(deck.models.len(), 2);
        assert_eq!(router.cards.len(), 2);
        assert_eq!(deck.elements().len(), 400);
        for (i, e) in deck.elements().iter().enumerate() {
            assert_eq!(e.name, format!("x{i}.m1"));
            assert_eq!(e.args[0], format!("__zams_mcache_{}", i % 2 + 1));
            let model = &deck.models[&e.args[0]];
            assert_eq!(model.strings, [("version".into(), "4.5.0".into())]);
            assert!(model.numeric.contains(&("vth0".into(), [0.4, 0.5][i % 2])));
            let params: Env = e.args[1..]
                .as_chunks::<2>()
                .0
                .iter()
                .map(|[k, v]| (k.clone(), v.parse().unwrap()))
                .collect();
            let (w, l, m) = ((i % 9 + 1) as f64, (i % 7 + 1) as f64, (i + 1) as f64);
            assert_eq!((params["w"], params["l"]), (w * 1e-6, l * 1e-6));
            assert_eq!((params["as"], params["ad"]), (w * 1e-12, l * 1e-12));
            assert_eq!((params["m"], params["nf"], params["dtemp"]), (m, m, m));
        }
        Ok(())
    }
}
