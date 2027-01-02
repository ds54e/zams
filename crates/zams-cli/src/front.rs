//! Specialize conditional subcircuits before the ordinary solver netlist pass.
//! Each invocation retains its SPICE instance name and local model namespace.
use crate::{
    cards::{
        commercial::GroundPorts, lowercase, split, CardCache, Cards, Directive, Include,
        IncludePaths, IncludeReplay, IncludeSite, IncludeTarget, SourceMode,
    },
    deck::{DcList, LibraryRequest},
    devices::{Extra, Resistance},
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
use zams_osdi::{vbic_module, VBIC_4T};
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
pub(crate) use functions::Functions;
pub(super) use functions::{
    arguments as function_arguments, expand_card_functions, mixed_functions, MixedCard,
    MixedConditions,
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
pub(crate) use sources::{
    has_pattern, is_voltage_port, normalize_sine_source, positional_waveform,
    possible_sine_function, prefix as source_prefix, split_voltage_port, voltage_port_option,
    Sources,
};
pub(crate) use statistics::{sample_hierarchy, sampled_overrides};
pub(crate) use subcircuits::{
    global_node_devices, lexical_scopes, port_scopes, PortScope, ReferenceHierarchy,
};
mod instance;
pub(crate) use instance::parasitics::{Kind as ParasiticKind, Lexer as ParasiticLexer};
pub(crate) mod views;
mod w;
use instance::{bipolar_instance, instance_text, mos_header, scale_geometry};

type Env = BTreeMap<String, f64>;
type IncludeSites = Vec<(IncludeSite, Rc<ParsedInclude>)>;
type IncludeKey = (Arc<Path>, String, bool, GroundPorts);

struct ParsedInclude {
    replay: IncludeReplay,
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

// Each expansion visits a cached tree once at its original cost. Later
// selections replay its flattened lines, including in sibling instances.
#[derive(Default)]
struct ExpansionReplay {
    files: HashSet<*const ParsedInclude>,
    budget: IncludeReplay,
}

impl ExpansionReplay {
    fn cached(&mut self, line: &SpiceLine, file: &Rc<ParsedInclude>) -> Result<Rc<ParsedInclude>> {
        if self.files.insert(Rc::as_ptr(file)) {
            self.budget.merge(&file.replay)
        } else {
            self.budget.charge(file.lines.len())
        }
        .map_err(|e| located(line, e))?;
        Ok(file.clone())
    }
}

// The directive lookup avoids filesystem work on repeated instances. The
// target lookup also shares syntax across callers and alternate spellings.
#[derive(Default)]
struct IncludeCache {
    directives: BTreeMap<IncludeKey, Rc<ParsedInclude>>,
    // Lowered lines depend on the caller's ground ports. The underlying
    // syntax in CardCache stays shareable across all callers.
    files: BTreeMap<(IncludeTarget, bool, GroundPorts), Rc<ParsedInclude>>,
    syntax: CardCache,
    eager: IncludeReplay,
}

impl IncludeCache {
    fn for_cards(cards: &Cards) -> Rc<RefCell<Self>> {
        Rc::new(RefCell::new(Self {
            syntax: cards.preloaded.clone(),
            eager: cards.replay.clone(),
            ..Default::default()
        }))
    }

    fn parsed(&self, cards: Cards) -> Result<Rc<ParsedInclude>> {
        let block = Block::indexed(&mut cards.lines.iter(), None, &self.syntax.bins)?;
        Ok(Rc::new(ParsedInclude {
            replay: cards.replay,
            parameters_only: block.lines.is_empty() && block.children.is_empty(),
            used_random_draw: block.used_random_draw,
            params: block.params,
            lines: cards.lines.into(),
            control_sites: cards.control_sites,
            inputs: cards.inputs,
            paths: cards.include_paths.unwrap_or_default(),
        }))
    }

    #[cfg(test)]
    fn load(&mut self, line: &SpiceLine) -> Result<Rc<ParsedInclude>> {
        self.select(
            line,
            &mut ExpansionReplay::default(),
            GroundPorts::default(),
        )
    }

    fn select(
        &mut self,
        line: &SpiceLine,
        replay: &mut ExpansionReplay,
        ports: GroundPorts,
    ) -> Result<Rc<ParsedInclude>> {
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let key = (
            origin.file.clone(),
            line.text.clone(),
            self.syntax.sourcepath.confined(origin),
            ports,
        );
        if let Some(file) = self.directives.get(&key) {
            return replay.cached(line, file);
        }
        let include = Include::search(&line.text, origin, &self.syntax.sourcepath)?;
        let target = (include.target.clone(), include.confined, ports);
        let file = if let Some(file) = self.files.get(&target) {
            // A different caller may close a cycle through an eager child.
            if file.inputs.contains(origin.file.as_ref()) {
                Cards::included(&include, &mut self.syntax, &mut replay.budget)?;
            }
            replay.cached(line, file)?
        } else {
            let cards =
                Cards::included_with_ports(&include, &mut self.syntax, &mut replay.budget, ports)?;
            let file = self.parsed(cards)?;
            replay.files.insert(Rc::as_ptr(&file));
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
    let (source, kind, values) = crate::cards::positional_pair(args);
    kind.eq_ignore_ascii_case("list")
        .then_some((source, values))
}

// A mixed DC sweep needs a fresh deck at each resistance. SPICE
// lists the fast axis first, with the outer axis in fields 4..8.
pub(super) fn mixed_dc_axes(fields: &[&str]) -> bool {
    let source = SweepGrid::source_candidate;
    let resistor = |name: &str| name.starts_with(['r', 'R']);
    fields.len() == 8
        && !fields[1].eq_ignore_ascii_case("list")
        && ((source(fields[0]) && resistor(fields[4]))
            || (resistor(fields[0]) && source(fields[4])))
}

// Two resistor axes both need point elaboration. Keep them on the same
// grid as a resistor sweep nested inside a temperature sweep.
pub(super) fn dc_resistor_pair(fields: &[&str]) -> bool {
    fields.len() == 8
        && !fields[1].eq_ignore_ascii_case("list")
        && fields[0].starts_with(['r', 'R'])
        && fields[4].starts_with(['r', 'R'])
}

// A temperature or resistance change requires re-elaboration. Keep a
// fast independent source sweep in the solver for DC continuation.
pub(super) struct RebuiltDc {
    pub resistor: Option<String>,
    pub inner: Option<String>,
    pub source: Option<String>,
    pub outer: Option<String>,
    pub outer_name: Option<String>,
    pub axis: String,
}

pub(super) fn rebuild_dc_axes(
    args: &str,
    scalar: bool,
    mismatch: bool,
    spectre_source: impl Fn(&str) -> bool,
) -> Result<Option<RebuiltDc>> {
    let (name, _) = crate::cards::positional(args);
    let fields = comma_fields(args)?;
    let first_temp = name.eq_ignore_ascii_case("temp");
    let list = dc_list_args(".dc", args).is_some();
    let nested = !list && fields.len() == 8;
    // A Spectre source can have an R name on either axis. Keep such a
    // source on the solver's continuation path even beside a real resistor.
    let resistor = |s: &str| s.starts_with(['r', 'R']) && !spectre_source(s);
    let inner_r = resistor(name);
    let outer_r = nested && resistor(fields[4]);
    let nested_r = (inner_r || outer_r) && (mixed_dc_axes(&fields) || dc_resistor_pair(&fields));
    if scalar && nested {
        return Err(
            "scalar DC measurements require a single sweep axis; use .step for the outer source"
                .into(),
        );
    }
    let mut source = None;
    let mut outer = None;
    let outer_temp = nested && fields[4].eq_ignore_ascii_case("temp");
    let axis = if (outer_temp || nested_r) && !inner_r {
        if first_temp {
            return Err("duplicate .dc temperature axis".into());
        }
        source = Some(format!(".dc {}", fields[..4].join(" ")));
        fields[4..].join(" ")
    } else if first_temp && nested && !mismatch {
        return Err("nested .dc requires temp as the second axis".into());
    } else if nested_r || outer_temp || (first_temp && nested) {
        outer = Some(format!(".step {}", fields[4..].join(" ")));
        fields[..4].join(" ")
    } else if (first_temp || inner_r) && (list || fields.len() == 4) {
        args.to_owned()
    } else {
        return Ok(None);
    };
    Ok(Some(RebuiltDc {
        outer_name: nested.then(|| fields[4].to_ascii_lowercase()),
        resistor: (inner_r || outer_r)
            .then(|| if inner_r { name } else { fields[4] }.to_ascii_lowercase()),
        inner: source.is_none().then(|| name.to_ascii_lowercase()),
        source,
        outer,
        axis,
    }))
}

impl Cards {
    // Card sensitivities can use a separate analysis (AC, tran or stb).
    fn requests_sensitivity(&self) -> bool {
        self.analysis.as_deref() == Some("sens") || self.invocation.command == Some("sens")
    }

    // Generated deck-wide directives belong to the base inherited by every
    // case. Keep their order, including outer before inner sweep axes.
    pub(crate) fn insert_base(&mut self, line: SpiceLine) {
        let end = self
            .lines
            .iter()
            .position(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
            .unwrap_or(self.lines.len());
        self.lines.insert(end, line);
    }
}

// Select active cards before lowering a sweep. Keep the order across
// conditional sections and includes, including repeated analyses.
pub(super) fn selected_dc(cards: &Cards, seed: u64) -> Result<Vec<SpiceLine>> {
    select_dc(cards, DrawKey::new(seed, 0).for_deck(cards), Env::new())
}

// Walk the same guards, parameter overrides and includes as point elaboration.
pub(super) fn batch_analyses(
    cards: &Cards,
    inputs: &mut BTreeSet<PathBuf>,
    mut visit: impl FnMut(Vec<SpiceLine>),
) -> Result<()> {
    let plan = Template::new(cards, 0)?;
    let cache = IncludeCache::for_cards(cards);
    for index in 0..plan.point_count() {
        let (case, point, _) = plan.case(index)?;
        case.inspect_point(point, &cache, inputs, |block| {
            let scheduled = |l: &&SpiceLine| Directive::line(&l.text).scheduled();
            let base = block.lines.into_iter().filter(scheduled).collect();
            let changes = block.changes.into_iter().filter(scheduled).collect();
            visit(Block::merge(base, changes).into_iter().cloned().collect());
        })?;
    }
    Ok(())
}

// Keep one include cache and one table of mixed-language card indices for
// the whole grid. Each point still selects its own declarations and guards.
pub(super) fn select_spectre(
    layout: &crate::spectre::sampling::Hierarchy,
    grid: &StepGrid,
    axes: &[SourceLine],
    sets: &BTreeSet<String>,
    parent: impl Fn(usize) -> Result<Option<usize>>,
    inputs: &mut BTreeSet<PathBuf>,
    mut visit: impl FnMut(usize, usize, Vec<SpiceLine>, &Replay) -> Result<()>,
) -> Result<()> {
    let (mut root, explicit_temperature) = Block::spectre_root(&layout.lines)?;
    let spectre_temp_alias = !root.params.defs.contains_key("temp");
    let temperature = SpiceTemperature::new(&root.params.defs, None);
    // Hoist scalar temperatures for forward references. Keep the directives
    // for source-order replay when a selected include changes the defaults.
    let plan = GridPlan::from_lines(
        &root.params.defs,
        root.grid_lines.iter().copied(),
        DrawKey::default(),
    )?;
    root.params.defs = plan.defs.into_owned();
    crate::spectre::expression_temperatures(&mut root.params.defs, None);
    let replay = Replay::new(layout);
    let spice_temp = root.params.spice_temp(Some(&replay));
    root.parameter_temp = spice_temp && grid.explicit_temp;
    let mut expansion = Expansion {
        spectre_hierarchy: Some(replay),
        ..Default::default()
    };
    for index in 0..grid.shape.point_count() {
        let Some(run) = parent(index)? else { continue };
        let mut coordinates = grid.spectre_coordinates(index, Env::new())?;
        coordinates.retain(|name, _| !grid.source_steps.contains(name));
        if let Some(&t) = coordinates.get("temp").filter(|_| !root.parameter_temp) {
            coordinates.insert("temper".into(), t);
            if spice_temp {
                coordinates.remove("temp");
            }
        }
        let mut params = root.params.clone();
        let mut scope = Scope::point(coordinates);
        scope.apply_overrides();
        expansion.include_replay = None;
        let selected = expansion.expand_sections(
            &root,
            &mut scope,
            &mut params,
            Some(&mut Vec::new()),
            &mut Selection {
                explicit_temperature,
                spectre_temp_alias,
                temperature: temperature.clone(),
                batch_axes: Some((axes, sets)),
                ..Default::default()
            },
        );
        inputs.append(&mut expansion.inputs);
        let [base, _] = selected?;
        visit(
            run,
            index,
            base,
            expansion.spectre_hierarchy.as_ref().unwrap(),
        )?;
    }
    Ok(())
}

// A guard without a possible DC sweep belongs to point elaboration.
// Evaluating it on the grid would record topology draws as coordinates.
fn may_define_dc(cards: &Cards) -> bool {
    cards.lines.iter().any(|line| {
        let cmd = split(&line.text).0;
        crate::cards::is_include(cmd) || cmd.eq_ignore_ascii_case(".dc")
    })
}

fn select_dc(cards: &Cards, key: DrawKey, initial: Env) -> Result<Vec<SpiceLine>> {
    if !may_define_dc(cards) {
        return Ok(Vec::new());
    }
    let mut root = Block::indexed(&mut cards.lines.iter(), None, &cards.preloaded.bins)?;
    root.include_context = Some(&cards.preloaded);
    select_block_dc(cards, &root, key, initial)
}

fn select_block_dc(
    cards: &Cards,
    root: &Block<'_>,
    key: DrawKey,
    mut initial: Env,
) -> Result<Vec<SpiceLine>> {
    let grid = GridPlan::from_lines(&root.params.defs, root.grid_lines.iter().copied(), key)?;
    // A later include can change the temperature seen by an earlier guard.
    // Settle it as for point elaboration before choosing the sweep to lower.
    if root.needs_temperature_pass() {
        let data = Expansion {
            include_cache: IncludeCache::for_cards(cards),
            seed: key,
            ..Default::default()
        };
        let settled = data.temperature_declarations(root, &initial, &mut BTreeSet::new())?;
        if let Some(temp) = settled.operating {
            initial.insert("temper".into(), temp);
        }
    }
    let [selected, _] = grid.select_declarations(root, key, initial)?.sections;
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

pub(crate) struct ParameterCurve<'a> {
    pub axis: &'a str,
    // DC binds the first point. Scalar MC binds the last point of a prefix.
    pub bound: usize,
    pub points: std::iter::StepBy<std::ops::Range<usize>>,
    pub next: usize,
}

/// Enabled only by sim, and only for points requesting a topology change.
pub struct TransientOptions {
    fold: bool,
    pub(super) prune_stubs: bool,
    pub(super) has_cmin: bool,
    lump_caps: bool,
    profile_lumping: bool,
    fmax: Option<f64>,
    cli_noise_fmax: Option<String>,
    workers: usize,
    extraction: Option<Arc<crate::rc::Network>>,
    outputs: Observations,
    // DeckPlan borrows the template immutably. The sequential transient
    // driver consumes this point's replacement extraction before stamping.
    result: std::sync::Mutex<OptimizationStats>,
}

pub struct PrunedStub {
    pub leaf: String,
    pub neighbor: String,
    pub capacitor: String,
}

#[derive(Default)]
pub struct OptimizationStats {
    pub cap_count: usize,
    pub caps: usize,
    pub parallel_caps: usize,
    coupling_caps: usize,
    pub(crate) lumped_caps: usize,
    pub floating_stubs: usize,
    pub stub_map: Vec<PrunedStub>,
    pub mos: usize,
    pub eliminated: usize,
    pub branches: (usize, usize),
    pub network: Option<crate::rc::Network>,
    pub(crate) noise: Option<NoiseReductionStats>,
}

#[derive(Default)]
pub(super) struct NoiseReductionStats {
    pub noise_guard: &'static str,
    pub noise_f_cut: f64,
    pub protected_temperature: usize,
    pub protected_noise: usize,
    pub protected_disabled: usize,
    pub protected_flicker: usize,
    pub protected_nominal: usize,
    pub rejected_clamps: usize,
}

impl NoiseReductionStats {
    // Only ambient, ordinary Johnson sources can move into the passive
    // network. Count all applicable reasons, even on an already probed card.
    fn noise_exact(&mut self, rf: &crate::rf::Deck, name: &str) -> bool {
        let temperature = rf.resistor_kelvin.contains_key(name);
        let noise = rf.resistor_noise.get(name);
        let nominal = rf.resistor_nominals.contains_key(name);
        self.protected_temperature += usize::from(temperature);
        self.protected_nominal += usize::from(nominal);
        if let Some(model) = noise {
            self.protected_noise += 1;
            self.protected_disabled += usize::from(!model.enabled);
            self.protected_flicker += usize::from(model.kf != 0.);
        }
        !temperature && noise.is_none() && !nominal
    }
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
            prune_stubs: true,
            has_cmin: false,
            lump_caps: false,
            profile_lumping: false,
            fmax,
            cli_noise_fmax: None,
            workers,
            extraction,
            outputs: Observations::default(),
            result: Default::default(),
        }
    }

    pub fn configure_noise(&mut self, flags: &BTreeMap<String, String>) {
        self.cli_noise_fmax = flags.get("--noise-fmax").cloned();
    }

    fn noise_ticer(&self, deck: &SpiceDeck) -> Option<NoiseReductionStats> {
        let rc_fmax = self.fmax?;
        if !option_bool(deck.options.get("trannoise_ticer")?)? {
            return None;
        }
        // Check the bound point, since a sweep can change the noise band.
        // As in noise_config, two supplied values must agree numerically.
        // Leave invalid or conflicting settings to the usual noise validator.
        let cli = self.cli_noise_fmax.as_deref();
        let card = deck.options.get("trannoise_fmax").map(String::as_str);
        let noise_fmax = crate::expr::scalar(cli.or(card)?).ok()?;
        if !(noise_fmax > 0. && noise_fmax.is_finite()) {
            return None;
        }
        if let (Some(_), Some(value)) = (cli, card) {
            if crate::expr::scalar(value).ok()? != noise_fmax {
                return None;
            }
        }
        let f_cut = rc_fmax.max(10. * noise_fmax);
        if !(std::f64::consts::TAU * f_cut).is_finite() {
            return None;
        }
        Some(NoiseReductionStats {
            noise_guard: if f_cut > rc_fmax {
                "raised_cutoff"
            } else {
                "rc_fmax"
            },
            noise_f_cut: f_cut,
            ..Default::default()
        })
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

fn path_prefixes(path: &str) -> impl Iterator<Item = &str> {
    std::iter::successors(Some(path), |s| s.rsplit_once('.').map(|(p, _)| p))
}

impl Observations {
    // A current probe can name an instance or any of its parents. Aliases
    // containing '%' already force preserve-all in protect_outputs.
    fn observes_current(&self, path: &str) -> bool {
        if self.currents.is_empty() {
            return false;
        }
        let printed = path.contains('%').then(|| crate::spice_spelling(path));
        let mut prefixes = path_prefixes(printed.as_deref().unwrap_or(path));
        prefixes.any(|s| self.currents.contains(s))
    }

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
        mismatch_bins: &mut HashMap<&str, Option<bool>>,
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
                let raw = line.trim_start();
                // A primitive starts a new logical card. It cannot change
                // hierarchy depth or introduce an advisory output.
                if raw.starts_with(['c', 'C', 'r', 'R', 'x', 'X']) {
                    sky_bin = None;
                    output = false;
                    continue;
                }
                if !output && sky_bin.is_none() && raw.starts_with('+') {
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
            || deck.options.contains_key("savecurrents");
        self.nodes
            .extend(deck.ic.keys().chain(deck.nodeset.keys()).cloned());
        for signal in measures.iter().flat_map(Measure::input_signals) {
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
    pub fn enable_optimizations(&mut self, options: TransientOptions) -> Result<()> {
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

    pub fn take_optimizations(&self, point: usize) -> Result<OptimizationStats> {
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

// Resolve the card index once, before folding, pruning and reduction.
// Shunts are inserted only after the last user of these indices.
#[derive(Clone, Copy)]
struct PassiveCard<'a> {
    element: &'a zams_solve::SpiceElement,
    value: f64,
    line: usize,
}

struct PassiveScan<'a> {
    cards: Vec<PassiveCard<'a>>,
    protected: HashSet<&'a str>,
    probes: Option<HashSet<&'a str>>,
    has_resistors: bool,
}

enum PassiveMode<'a> {
    Standard { fold: bool },
    Noise(&'a crate::rf::Deck, &'a mut NoiseReductionStats),
}

// Nominal BSIM4 pin loads for the MX budget only. The PEX capacitors
// exclude the device's gate, overlap and junction capacitances. Use the
// selected bin and SI geometry before parallel folding. No extra device
// capacitance is stamped into the circuit.
fn bsim4_pin_loads(fields: &HashMap<&str, f64>, args: &[[String; 2]]) -> [f64; 4] {
    let geometry = |key: &str| {
        args.iter()
            .find(|[k, _]| k == key)
            .and_then(|[_, v]| crate::expr::scalar(v).ok())
            .unwrap_or(0.)
    };
    let model = |key: &str| fields.get(key).copied();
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

// Keep small decks on the calling thread. Parallel work must offset spawning
// a worker and, for TICER, retaining the cards until reduction finishes.
const PARALLEL_LAYOUT_MIN: usize = 16_384;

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
    selected_bins: HashMap<String, String>,
    mos_parameters: HashMap<String, Vec<String>>,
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
    fn record_bins<'a>(&mut self, cache: &'a ModelCache) -> Vec<(String, &'a str)> {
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
                self.selected_bins.insert(path.clone(), bin.to_string());
            } else if nominal && bin.starts_with("sky130_") && !self.blocked.contains(path) {
                pending.push((path.clone(), bin.as_ref()));
            }
        }
        pending
    }

    // The original files supply advisory outputs and mismatch dependencies.
    // Neither depends on the rendered cards being validated and normalized.
    fn prepare_with_observations(
        &mut self,
        cache: Option<&ModelCache>,
        inputs: &BTreeSet<PathBuf>,
        parallel: bool,
        prepare: impl FnOnce() -> Result<PreparedLines>,
    ) -> Result<PreparedLines> {
        let pending = cache
            .filter(|_| self.fold)
            .map_or_else(Vec::new, |cache| self.record_bins(cache));
        let mut mismatch_bins = pending.iter().map(|&(_, bin)| (bin, None)).collect();
        let mut scan = || self.outputs.advisory_cards(inputs, &mut mismatch_bins);
        let prepared = if parallel {
            std::thread::scope(|scope| {
                scope.spawn(scan);
                prepare()
            })?
        } else {
            let prepared = prepare()?;
            scan();
            prepared
        };
        for (path, bin) in pending {
            if mismatch_bins[bin] == Some(true) {
                self.selected_bins.insert(path, bin.to_owned());
            }
        }
        Ok(prepared)
    }

    fn blocked_path(&self, path: &str) -> bool {
        path_prefixes(path).any(|p| self.blocked.contains(p))
    }

    // After hoisting, a leaf with just one fully numeric MOS instance
    // has no remaining readers of its private parameter declarations.
    // Keep them in the folding key without resolving them again in
    // either native pass. Never discard authored or temperature cards.
    fn take_mos_parameters(&mut self, lines: &mut Vec<SpiceLine>, router: &ModelRouter) {
        if self.selected_bins.is_empty() {
            return;
        }
        let mut start = None;
        for i in 0..lines.len() {
            if lines[i].text.starts_with(".subckt ") {
                start = Some(i);
            }
            if !lines[i].text.starts_with(".ends ") {
                continue;
            }
            let Some(first) = start.take() else { continue };
            let id = split(split(&lines[first].text).1).0;
            let Some(path) = self
                .paths
                .get(id)
                .filter(|p| self.selected_bins.contains_key(*p))
            else {
                continue;
            };
            let Some((device, declarations)) = lines[first + 1..i].split_last_mut() else {
                continue;
            };
            // The rendered header is M followed by D, G, S, B and the
            // selected model. Any non-numeric tail needs native binding.
            let mut fields = device.text.split_ascii_whitespace();
            if declarations.is_empty()
                || !device.text.starts_with('m')
                || !fields
                    .nth(5)
                    .is_some_and(|s| router.compiled.contains_key(s))
                || !fields.all(|s| {
                    s.split_once('=')
                        .is_some_and(|(_, x)| x.parse::<f64>().is_ok_and(f64::is_finite))
                })
                || !declarations.iter().all(|l| {
                    l.source.is_none()
                        && l.text
                            .strip_prefix(".param ")
                            .and_then(|s| s.split_once('='))
                            .is_some_and(|(k, _)| parameters::ordinary_parameter(k))
                })
            {
                continue;
            }
            let mut params = Vec::with_capacity(declarations.len());
            for line in declarations {
                let mut text = std::mem::take(&mut line.text);
                if !text.starts_with(".param m=") && !text.starts_with(".param mult=") {
                    text.drain(..".param ".len());
                    params.push(text);
                }
            }
            if !params.is_empty() {
                self.mos_parameters.insert(path.clone(), params);
            }
        }
        lines.retain(|l| !l.text.is_empty());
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
            // Descendants are contiguous in a sorted set. Search for the
            // dotted prefix separately: x1-aux can sort before x1.pin.
            let observed = |name: &str, prefix: &str| {
                use std::ops::Bound::{Included, Unbounded};
                [currents, &self.outputs.nodes, &self.ports]
                    .iter()
                    .any(|set| {
                        set.contains(name)
                            || set
                                .range::<str, _>((Included(prefix), Unbounded))
                                .next()
                                .is_some_and(|s| s.starts_with(prefix))
                    })
            };
            if self.blocked_path(path)
                || observed(path, &prefix)
                || (path.contains('%') && {
                    let printed = crate::spice_spelling(path);
                    observed(&printed, &format!("{printed}."))
                })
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
        outputs: &Observations,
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
                || outputs.observes_current(&e.name)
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
                self.mos_parameters.get(scope),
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

    fn scan_passives<'a>(
        &'a self,
        options: &'a TransientOptions,
        deck: &'a SpiceDeck,
        indices: &HashMap<String, usize>,
        startup: &Startup,
        mut mode: PassiveMode<'_>,
        globals: &'a BTreeSet<String>,
    ) -> PassiveScan<'a> {
        // Prefix queries are finished. Use borrowed terminal names for
        // membership only, never to choose stamp or accumulation order.
        // Coupling budgets exclude probes and MiM pins. Stub pruning and
        // TICER also protect all ports and surviving non-RC terminals.
        let protect_ic = !matches!(mode, PassiveMode::Standard { fold: false });
        let lump = options.lump_caps && matches!(mode, PassiveMode::Standard { .. });
        let mut probes = lump.then(|| {
            self.outputs
                .nodes
                .iter()
                .chain(self.mim.values().flatten())
                .map(String::as_str)
                .collect::<HashSet<_>>()
        });
        let mut protected = HashSet::with_capacity(deck.elements().len());
        protected.extend(
            self.outputs
                .nodes
                .iter()
                .chain(&self.ports)
                .chain(globals)
                .map(String::as_str),
        );
        let mut passives = Vec::with_capacity(deck.elements().len());
        let mut has_resistors = false;
        if let Some(rc) = options
            .extraction
            .as_deref()
            .filter(|_| options.fmax.is_some())
        {
            let mut resistors = rc.resistances();
            if let Some(probes) = &mut probes {
                for (p, n, _) in resistors {
                    has_resistors = true;
                    probes.extend([p, n]);
                }
            } else {
                has_resistors = resistors.next().is_some();
            }
        }
        for e in deck.elements() {
            if let PassiveMode::Noise(rf, stats) = &mut mode {
                if e.kind == 'r' && !stats.noise_exact(rf, &e.name) {
                    protected.extend(e.nodes.iter().map(String::as_str));
                    continue;
                }
            }
            if let Some(probes) = &mut probes {
                if options.outputs.observes_current(&e.name) {
                    probes.extend(e.nodes.iter().map(String::as_str));
                }
            }
            let path = e.name.rsplit_once('.').map_or("", |(p, _)| p);
            if matches!(e.kind, 'r' | 'c')
                && e.nodes.len() == 2
                && e.args.len() == 1
                && !self.mim.contains_key(path)
                && !(lump && e.kind == 'c' && e.name.contains("mim"))
                && !deck.models.contains_key(&e.args[0])
                && !startup.capacitors.contains_key(&e.name)
                && !(protect_ic && deck.capacitor_ic.contains_key(&e.name))
                && !options.outputs.currents.contains(&e.name)
                && (options.outputs.currents.is_empty()
                    || !e.name.contains('%')
                    || !options
                        .outputs
                        .currents
                        .contains(&crate::spice_spelling(&e.name)))
            {
                if let (Some(&line), Ok(value)) =
                    (indices.get(&e.name), crate::expr::scalar(&e.args[0]))
                {
                    // A zero PEX capacitor contributes no charge and
                    // must not protect both nets as an unknown device.
                    if value == 0. && e.kind == 'c' && probes.is_some() {
                        protected.extend(e.nodes.iter().map(String::as_str));
                        continue;
                    }
                    if value > 0. && value.recip().is_finite() {
                        has_resistors |= e.kind == 'r';
                        passives.push(PassiveCard {
                            element: e,
                            value,
                            line,
                        });
                        continue;
                    }
                }
            }
            if e.kind == 'c' {
                if let Some(probes) = &mut probes {
                    probes.extend(e.nodes.iter().map(String::as_str));
                }
            }
            protected.extend(e.nodes.iter().map(String::as_str));
        }
        PassiveScan {
            cards: passives,
            protected,
            probes,
            has_resistors,
        }
    }

    // Work in the solver's qualified node space, but write the sum back
    // using the surviving card's local pins and inherited X multiplicity.
    fn fold_linear_caps(
        &self,
        deck: &SpiceDeck,
        lines: &mut [SpiceLine],
        indices: &HashMap<String, usize>,
        passives: &mut Vec<PassiveCard<'_>>,
        merge: bool,
        prune: Option<&HashSet<&str>>,
    ) -> (usize, Vec<PrunedStub>) {
        let mut first = HashMap::with_capacity(passives.len() / 2);
        let mut merged = 0;
        for i in 0..passives.len() {
            let PassiveCard {
                element: e,
                value,
                line: removed,
            } = passives[i];
            if e.kind != 'c' {
                continue;
            }
            let (p, n) = (&e.nodes[0], &e.nodes[1]);
            let pair = if p < n { (p, n) } else { (n, p) };
            let j = *first.entry(pair).or_insert(i);
            if i == j || !merge {
                continue;
            }
            let keep = &mut passives[j];
            let total = keep.value + value;
            let scope = keep
                .element
                .name
                .rsplit_once('.')
                .map_or("", |(path, _)| path);
            let local = total / self.multipliers.get(scope).copied().unwrap_or(1.);
            if !total.is_finite() || !local.is_finite() || local <= 0. {
                continue;
            }
            let line = &mut lines[keep.line];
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
            keep.value = total;
            lines[removed].text.clear();
            merged += 1;
        }
        if first.is_empty() {
            return (0, Vec::new());
        }
        drop(first);
        let mut pruned = Vec::new();
        if let Some(protected) = prune {
            // Count every incident terminal after merging. A degree-one
            // endpoint on a C has exactly zero conductance. Even a very
            // high resistance would have made it ineligible.
            let mut degree = HashMap::with_capacity(passives.len());
            for e in deck.elements() {
                if merged != 0
                    && e.kind == 'c'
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
            for card in passives.iter().filter(|card| card.element.kind == 'c') {
                let e = card.element;
                let line = &mut lines[card.line];
                // Current-probed branches were excluded from passives.
                if line.text.is_empty() || deck.capacitor_ic.contains_key(&e.name) {
                    continue;
                }
                let (p, n) = (e.nodes[0].as_str(), e.nodes[1].as_str());
                for (leaf, other) in [(p, n), (n, p)] {
                    if degree[leaf] != 1
                        || is_spice_ground(leaf)
                        || crate::protected_node(protected, leaf)
                    {
                        continue;
                    }
                    // Never remove the last stamp allocating a requested node.
                    if !is_spice_ground(other) && crate::protected_node(protected, other) {
                        let remaining = degree.get_mut(other).unwrap();
                        if *remaining == 1 {
                            continue;
                        }
                        *remaining -= 1;
                    }
                    line.text.clear();
                    pruned.push(PrunedStub {
                        leaf: leaf.into(),
                        neighbor: other.into(),
                        capacitor: e.name.clone(),
                    });
                    break;
                }
            }
        }
        // TICER must see exactly the surviving branches and their new sums.
        if merged != 0 || !pruned.is_empty() {
            passives.retain(|card| !lines[card.line].text.is_empty());
        }
        (merged, pruned)
    }

    // Trace DC paths without crossing insulated gates or weak bleeders.
    // On non-minimum-length nets require a complementary pair driven
    // by the same gate before allowing even the smaller CMOS budget.
    fn coupling_nodes<'a>(
        deck: &'a SpiceDeck,
        router: &ModelRouter,
        probes: &HashSet<&str>,
        passives: &[PassiveCard<'a>],
    ) -> HashMap<&'a str, CouplingNode> {
        let scale = deck
            .options
            .get("scale")
            .map_or(1., |s| crate::expr::scalar(s).unwrap_or(f64::NAN));
        let mut nodes = HashMap::<&str, CouplingNode>::with_capacity(passives.len());
        let mut channels = HashSet::new();
        let mut models = HashMap::new();
        let mut adjacent = HashMap::<&str, Vec<&str>>::with_capacity(passives.len());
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
                            // Index each bin once, preserving the last value
                            // of repeated assignments for the load estimate.
                            let fields = models.entry(model).or_insert_with(|| {
                                let mut fields = HashMap::with_capacity(card.numeric.len());
                                for (key, value) in &card.numeric {
                                    fields.insert(key.as_str(), *value);
                                }
                                fields
                            });
                            loads = bsim4_pin_loads(fields, params);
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
        for &PassiveCard {
            element: e, value, ..
        } in passives
        {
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
        let mut connected = HashSet::with_capacity(adjacent.len());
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
                && !crate::protected_node(probes, pin)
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
        passives: &mut Vec<PassiveCard<'_>>,
        stats: &mut OptimizationStats,
    ) -> Vec<(usize, SpiceLine)> {
        // Each node gets one shunt, using the first removed card's local
        // pin and scope. Keep the original line numbers stable for TICER.
        let mut shunts = BTreeMap::<&str, (f64, usize, String, f64)>::new();
        // Spend the shared budget on the smallest couplings first. Keep
        // the order of all surviving cards (including TICER inputs) intact.
        let mut candidates = Vec::new();
        for &card in passives.iter() {
            let e = card.element;
            let c = card.value;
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
                candidates.push((card, if digital { 0.15 } else { 0.04 }));
            }
        }
        candidates.sort_by(|a, b| a.0.value.total_cmp(&b.0.value));
        for (card, budget) in candidates {
            let e = card.element;
            let c = card.value;
            let (a, b) = (e.nodes[0].as_str(), e.nodes[1].as_str());
            if [a, b].iter().any(|&node| {
                let sum = shunts.get(node).map_or(0., |s| s.0) + c;
                sum / nodes[node].total > budget
            }) {
                continue;
            }
            let i = card.line;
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
        passives.retain(|card| !lines[card.line].text.is_empty());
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
        &mut self,
        options: &TransientOptions,
        deck: &SpiceDeck,
        (router, rf): (&ModelRouter, &crate::rf::Deck),
        lines: &mut Vec<SpiceLine>,
        startup: &mut Startup,
        parse: impl FnOnce(Vec<SpiceLine>) -> Result<SpiceDeck>,
    ) -> Result<(OptimizationStats, Option<SpiceDeck>)> {
        let extraction = options.extraction.as_deref();
        let mut stats = OptimizationStats {
            cap_count: self.mim.len(),
            ..Default::default()
        };
        if options.outputs.all || self.outputs.all {
            return Ok((stats, None));
        }
        // A noise setting vetoes topology changes unless this point opts in.
        // Save-all and other observation constraints always take precedence.
        if options.cli_noise_fmax.is_some()
            || deck
                .options
                .keys()
                .any(|k| k.starts_with("trannoise_") && k != "trannoise_ticer")
        {
            let Some(noise) = options.noise_ticer(deck) else {
                return Ok((stats, None));
            };
            stats.noise = Some(noise);
        }
        let fmax = stats.noise.as_ref().map(|n| n.noise_f_cut).or(options.fmax);
        self.outputs
            .nodes
            .extend(options.outputs.nodes.iter().cloned());
        // Under noise, even mx may only reduce the eligible RC graph.
        let mut prune = stats.noise.is_none()
            && !self.mismatch
            && deck.ic.is_empty()
            && !deck
                .parameters
                .get("mc_mm_switch")
                .is_some_and(|x| *x != 0.);
        let mut fold = options.fold && prune;
        // The builder stamps numerical shunts once per named node after
        // layout. Keep those nodes, including apparent leaves and internal
        // MiM plate nodes, until the shunts have been stamped.
        let shunted = options.has_cmin
            || ["rshunt", "cshunt"].iter().any(|key| {
                deck.options
                    .get(*key)
                    .is_some_and(|value| crate::expr::scalar(value).ok().is_none_or(|x| x > 0.))
            });
        prune &= options.prune_stubs && !shunted;
        // Flattening is a read-only OnceLock operation. On large decks
        // prepare the native view concurrently with the independent card
        // index and the exact MiM body comparisons.
        let parallel = options.workers > 1 && lines.len() >= PARALLEL_LAYOUT_MIN;
        let indices = std::thread::scope(|scope| {
            if parallel && (fold || prune || fmax.is_some()) {
                scope.spawn(|| deck.elements());
            }
            let mut stack = vec![("", 0)];
            let mut indices =
                HashMap::with_capacity(lines.len().saturating_sub(2 * self.paths.len()));
            let mut bodies = HashMap::new();
            for (i, line) in lines.iter().enumerate() {
                let (cmd, args) = split(&line.text);
                match lowercase(cmd).as_ref() {
                    ".subckt" => {
                        let path = self.paths.get(split(args).0)?;
                        stack.push((path.as_str(), i + 1));
                    }
                    ".ends" => {
                        let (path, start) = stack.pop()?;
                        bodies.insert(path, start..i);
                    }
                    ".param" if fold && stack.len() > 1 => {
                        let scope = stack.last()?.0;
                        if self.selected_bins.contains_key(scope)
                            && (args.starts_with("m=") || args.starts_with("mult="))
                        {
                            continue;
                        }
                        self.mos_parameters
                            .entry(scope.to_owned())
                            .or_default()
                            .push(args.to_owned());
                    }
                    ".ic" | ".sens" | ".noise" | ".pnoise" | ".trannoise" => {
                        fold = false;
                        prune = false;
                    }
                    name if name.starts_with(['x', 'm', 'c', 'r']) => {
                        let leaf = zams_solve::escape_spice_name(name);
                        let path = stack.last()?.0;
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
            if fold && !shunted && extraction.is_none() {
                stats.caps =
                    self.fold_caps(lines, &indices, &bodies, startup, &options.outputs.currents);
            }
            Some(indices)
        });
        let Some(indices) = indices else {
            return Ok((stats, None));
        };
        if fold || prune || fmax.is_some() {
            let globals = global_nodes(lines);
            // MOS folding writes only M cards. Classify the original bound
            // terminals concurrently, including those of folded instances.
            let PassiveScan {
                cards: mut passives,
                protected,
                probes,
                has_resistors,
            } = std::thread::scope(|scope| {
                if fold {
                    let mut fold_mos = || {
                        stats.mos = self.fold_mos(deck, lines, &indices, &options.outputs);
                    };
                    if parallel {
                        scope.spawn(fold_mos);
                    } else {
                        fold_mos();
                    }
                }
                let mode = match &mut stats.noise {
                    Some(noise) => PassiveMode::Noise(rf, noise),
                    None => PassiveMode::Standard { fold },
                };
                self.scan_passives(options, deck, &indices, startup, mode, &globals)
            });
            if fold || prune {
                // A separately stamped extraction can connect an apparent
                // leaf through an alias or port outside the host deck.
                (stats.parallel_caps, stats.stub_map) = self.fold_linear_caps(
                    deck,
                    lines,
                    &indices,
                    &mut passives,
                    fold,
                    (prune && extraction.is_none()).then_some(&protected),
                );
                stats.floating_stubs = stats.stub_map.len();
            }
            let Some(fmax) = fmax else {
                return Ok((stats, None));
            };
            let shunts = if let Some(probes) = probes.filter(|_| fold) {
                let nodes = Self::coupling_nodes(deck, router, &probes, &passives);
                self.lump_couplings(&nodes, &indices, lines, &mut passives, &mut stats)
            } else {
                Vec::new()
            };
            let before = passives.len() + extraction.map_or(0, crate::rc::Network::branch_count);
            stats.branches = (before, before);
            // TICER sees only explicit branches. Eliminating a shunted
            // node here would also drop its pending branch to ground.
            if shunted || !has_resistors {
                Self::insert_shunts(lines, shunts);
                return Ok((stats, None));
            }
            let rejected_clamps = stats.noise.as_mut().map(|n| &mut n.rejected_clamps);
            let reduce = |workers| {
                crate::rc::Network::inline_reduction(
                    extraction,
                    &rf.parasitic_multipliers,
                    passives.iter().map(|card| (card.element, card.value)),
                    &protected,
                    fmax,
                    workers,
                    rejected_clamps,
                )
            };
            // On large inline networks the reduced deck is independent of
            // which interior nodes TICER eliminates. Parse the remaining
            // cards while reducing. Commit that parse (including any error)
            // only if the network actually replaces the passive stamps.
            if options.workers > 1 && extraction.is_none() && passives.len() >= PARALLEL_LAYOUT_MIN
            {
                let (reduction, candidate) = std::thread::scope(|scope| {
                    let job =
                        scope.spawn(|| reduce(options.workers - 1).map_err(|e| e.to_string()));
                    // Keep the original indices for shunt insertion without
                    // copying the text of the branches that move into TICER.
                    let mut omitted = vec![false; lines.len()];
                    for card in &passives {
                        omitted[card.line] = true;
                    }
                    let mut candidate = lines
                        .iter()
                        .zip(omitted)
                        .map(|(line, omit)| {
                            if omit {
                                SpiceLine {
                                    text: String::new(),
                                    source: None,
                                }
                            } else {
                                line.clone()
                            }
                        })
                        .collect();
                    Self::insert_shunts(&mut candidate, shunts.clone());
                    candidate.retain(|line| !line.text.is_empty());
                    let parsed = self.parse_layout(candidate, parse);
                    (job.join().unwrap(), parsed)
                });
                if let Some((net, count)) = reduction? {
                    stats.branches.1 = net.branch_count();
                    stats.network = Some(net);
                    stats.eliminated = count;
                    return Ok((stats, Some(candidate?)));
                }
            } else if let Some((net, count)) = reduce(options.workers)? {
                for card in passives {
                    lines[card.line].text.clear();
                }
                stats.branches.1 = net.branch_count();
                stats.network = Some(net);
                stats.eliminated = count;
            }
            Self::insert_shunts(lines, shunts);
        }
        Ok((stats, None))
    }
}

pub(super) type OsdiPorts<'a> = BTreeMap<&'a str, &'a [String]>;

#[derive(Clone, Copy)]
pub(super) struct PointBindings<'a> {
    pub params: &'a [(String, f64)],
    // None selects the unmodified schematic for descriptor discovery.
    pub ports: Option<&'a OsdiPorts<'a>>,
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
        multiplied_call: bool,
        template: SpiceTemplate,
        prepared: Box<PreparedLines>,
        measurements: Box<[&'a SpiceLine]>,
        four: Box<[&'a SpiceLine]>,
        soa: Box<[&'a SpiceLine]>,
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
        trial_axes: TrialAxes,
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

pub(crate) fn binary_flag(x: f64) -> Result<bool> {
    match x {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err(format!("expected 0 or 1, got {x}").into()),
    }
}

fn has_front_flag(cmd: &str, args: &str) -> bool {
    if has_pattern(cmd, args) || instance::has_off(cmd, args) {
        return true;
    }
    if cmd.starts_with(['r', 'R']) {
        return args.contains('=')
            && comma_fields(args).is_ok_and(|fields| {
                assignment_keys(&fields)
                    .any(|(_, k)| matches!(lowercase(k).as_ref(), "noisy" | "temp" | "dtemp"))
            });
    }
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
                    passive::model_kind(kind).is_some()
                        || diode::needs_lowering(kind, fields)
                        || has_model_level(fields)
                        || zams_osdi::mos::is_bsim3(kind)
                })
                || (cmd.starts_with(['x', 'X'])
                    && args.contains('=')
                    && comma_fields(args).is_ok_and(|f| {
                        parameters::assignment_keys(&f).any(|(_, k)| k.eq_ignore_ascii_case("m"))
                    }))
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
    SpiceTemplate::spice_solver_option(name)
}

fn warn_unknown_option(cards: &Cards, name: &str, origin: Option<&SourceLine>) {
    let warning = located_at(origin, format!("unknown .options name {name}, ignoring"));
    warn_option_once(cards, warning);
}

pub(crate) fn warn_option_once(cards: &Cards, warning: String) {
    record_warning(&cards.option_warnings, warning);
}

pub(crate) fn record_warning(warnings: &std::sync::Mutex<BTreeSet<String>>, warning: String) {
    if warnings.lock().unwrap().insert(warning.clone()) {
        let _ = writeln!(std::io::stderr(), "warning: {warning}");
    }
}

pub(crate) fn option_bool(value: &str) -> Option<bool> {
    match lowercase(value).as_ref() {
        "true" | "on" | "yes" | "1" => Some(true),
        "false" | "off" | "no" | "0" => Some(false),
        _ => None,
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
            "savecurrents" | "trannoise_ticer" | "portnoise" => match option_bool(value) {
                Some(enabled) => {
                    *value = enabled.to_string();
                    continue;
                }
                None => format!("invalid .options {name}={value}: expected a boolean (true/false, on/off, yes/no or 1/0)"),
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
            _ if solver_option(name) || SpiceTemplate::spice_advisory_option(name) => continue,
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
    // The topology pass already consumed this setting. By itself it must
    // never request a transient noise analysis.
    deck.options.remove("trannoise_ticer");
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
                        "{}: unsupported periodic BJT flicker noise (kf, af)",
                        e.name
                    ),
                )
                .into());
            }
        }
    }
    Ok(())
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
    origin: Option<&SourceLine>,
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
            return Err(located_at(origin, format!("expression syntax error for {name}")).into());
        }
        let n = if tail.first() == Some(&"=") {
            if tail.len() == 1 && known {
                return Err(located_at(
                    origin,
                    format!("missing expression for {name} option value"),
                )
                .into());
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
    visit_options(line.source.as_ref(), &fields, |key, _, _| {
        if !solver_option(&key)
            && !SpiceTemplate::spice_advisory_option(&key)
            && spice(&key, VocabularyScope::Option) != Some(Disposition::BareFlag)
        {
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
        if !cmd.starts_with(['.', 'a', 'A']) {
            continue;
        }
        match lowercase(cmd).as_ref() {
            ".option" | ".options" => {
                let fields = comma_fields(args).map_err(|e| located(line, e))?;
                let mut keep = Vec::new();
                visit_options(line.source.as_ref(), &fields, |key, known, fields| {
                    if known {
                        keep.extend_from_slice(fields);
                        if matches!(key.as_str(), "post" | "probe") {
                            let warning = located(
                                line,
                                format!(".option {key} keeps the selected Zams output format"),
                            );
                            warn_option_once(cards, warning);
                        }
                    } else if SpiceTemplate::spice_advisory_option(&key) {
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
            ".dc" => dc = line.source.clone(),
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
    duplicate: Option<String>,
    check_waveforms: bool,
}

fn prepare_lines(
    lines: &mut Vec<SpiceLine>,
    sources: &Sources,
    cards: &Cards,
    expanded: Option<&crate::rf::Deck>,
) -> Result<PreparedLines> {
    let native = expanded.is_none();
    let dc_origin = compatibility_cards(lines, cards)?;
    let mut scopes = vec![(ElementNames::default(), BTreeMap::new())];
    let mut check_waveforms = false;
    // Transient windows survive expansion. Let startup and numeric window
    // validation report more specific errors before rejecting a second one.
    let mut duplicate = None;
    // A dedicated XF grid is extracted while expanding the active cards.
    // Only check AC as a fallback after every guard and case has been applied.
    let mut single = if native || matches!(cards.analysis.as_deref(), Some("tran" | "xf")) {
        analysis_cards::Single::requested(cards).with_xf(expanded.is_some_and(|rf| rf.xf.is_some()))
    } else {
        // Expansion checks the active cards before extracting DC lists and axes.
        analysis_cards::Single::default()
    };
    // The solver stores one noise sweep. Check the selected cards, after
    // conditional selection and .alter replacement, before it can overwrite one.
    let mut noise = None;
    for line in lines {
        let (cmd, args) = split(&line.text);
        if scopes.len() == 1 {
            analysis_cards::check(line, cmd, args)?;
            if duplicate.is_none() {
                duplicate = single
                    .check(
                        SpiceTemplate::spice_card_name(cmd, args),
                        line.source.as_ref(),
                    )
                    .err();
            }
        }
        if cmd.eq_ignore_ascii_case(".subckt") {
            scopes.push(Default::default());
        } else if cmd.eq_ignore_ascii_case(".ends") {
            scopes.pop();
        } else if SpiceTemplate::spice_card_name(cmd, args).eq_ignore_ascii_case(".noise") {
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
                if !cmd.starts_with(['v', 'V', 'i', 'I']) && !crate::cards::is_include(cmd) {
                    continue;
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
        duplicate,
        check_waveforms,
    })
}

fn meter_lines(lines: &mut Vec<SpiceLine>) {
    crate::rf::insert_line_meters(lines, |l| (&l.text, true), |l, text| l.text = text);
}

// RcRun already guarantees two plain terminals and a unit-free numeric
// operand (SPICE scale suffixes allowed). Exclude cases where the CLI
// could reinterpret that operand, rebind a pin or record a side stamp.
fn stream_transient_rc(cards: &Cards) -> bool {
    if cards.analysis.as_deref() != Some("tran")
        || !cards.sets.is_empty()
        || cards.rows.is_some()
        || cards.control.present
        || cards.cosim_config.is_some()
        || cards.statistics.is_some()
        || !cards.sampled_sources.is_empty()
        || cards.has_deferred_cards()
    {
        return false;
    }
    for line in &cards.lines {
        let (cmd, args) = split(&line.text);
        match lowercase(cmd).as_ref() {
            ".model" if !args.starts_with(|c: char| c.is_ascii_alphabetic()) => return false,
            ".step" | ".alter" | ".data" | ".dc" => return false,
            // A multiplied resistor also needs a nominal value. A bipolar
            // wrapper can consume a private thermal shunt.
            c if c.starts_with('q') => return false,
            c if c.starts_with('x') && args.contains('=') => {
                let Ok(fields) = comma_fields(args) else {
                    return false;
                };
                if assignment_keys(&fields).any(|(_, k)| k.eq_ignore_ascii_case("m")) {
                    return false;
                }
            }
            _ => (),
        }
    }
    // Even in a terminal name these spellings request expression handling
    // in the ordinary passive reader. Fall back on ambiguous syntax.
    cards.rc_runs.values().all(|(src, range)| {
        let run = &src[range.clone()];
        !run.contains(['?', '<', '>', '&', '|'])
            && !run
                .as_bytes()
                .windows(4)
                .any(|w| w.eq_ignore_ascii_case(b"time") || w.eq_ignore_ascii_case(b"temp"))
    })
}

impl<'a> Template<'a> {
    pub(super) fn needs_osdi_ports(&self) -> bool {
        self.pins.as_ref().is_some_and(|rc| rc.needs_osdi_ports())
    }

    pub fn new(cards: &'a Cards, seed: u64) -> Result<Self> {
        Self::build(cards, seed, None, DrawKey::new(seed, 0), false)
    }
    pub(crate) fn with_pins(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        grid_key: DrawKey,
    ) -> Result<Self> {
        // Margin serializes a standalone transient point as a witness. DeckPlan
        // supplies no analysis selector for standalone loads, so preserve names
        // for that path while allowing ordinary analysis runs to share models.
        let template = Self::build(cards, seed, pins, grid_key, cards.analysis.is_none())?;
        template.validate_sweep_bindings()?;
        Ok(template)
    }

    // Inspect the selected top level without binding device values or
    // evaluating unrelated analyses. Share include parsing across points.
    fn inspect_point(
        &self,
        point: usize,
        cache: &Rc<RefCell<IncludeCache>>,
        inputs: &mut BTreeSet<PathBuf>,
        mut visit: impl FnMut(Block<'_>),
    ) -> Result<()> {
        let Body::Specialized {
            root,
            sources,
            temperature,
            ..
        } = &self.body
        else {
            return Err("conditional selection requires a SPICE deck".into());
        };
        let coords = self.point_parameters(point)?;
        let mut data = Expansion {
            seed: self.draw_key(0).for_deck(self.cards),
            sources: sources.at_point(&coords)?,
            include_cache: cache.clone(),
            temperature_reset: self
                .cards
                .control
                .resets_temperature()
                .then_some(&self.cards.control),
            ..Default::default()
        };
        data.set_point_temperature(
            root,
            &coords,
            temperature,
            point / self.grid().point_count(),
            inputs,
        )?;
        data.inspect = Some(&mut visit);
        let result = data.render(root, &[], Scope::point(coords), &mut Vec::new());
        inputs.append(&mut data.inputs);
        result.map(|_| ())
    }

    // Resolve guards before deciding whether run executes this analysis.
    // Drop expired options before temperature hoisting and device binding.
    fn for_plot<'b>(
        &self,
        root: &'b Block<'a>,
        point: usize,
        plot: Option<usize>,
    ) -> Result<Cow<'b, Block<'a>>> {
        let control = &self.cards.control;
        if !control.resets_options() {
            return Ok(Cow::Borrowed(root));
        }
        let analysis = self.cards.analysis.as_deref();
        let plot = plot.unwrap_or(0);
        let (kind, deck) = if analysis == Some("tran") {
            // Planning already resolved the active deck window for this point.
            let Body::Specialized { plots, .. } = &self.body else {
                return Ok(Cow::Borrowed(root));
            };
            let grid_point = self.plot_point(point).1;
            let deck = plots
                .deck_tran
                .get(grid_point)
                .ok_or("missing selected control schedule")?;
            ("tran", *deck)
        } else if self.cards.has_deferred_cards() {
            let mut active = None;
            self.inspect_point(
                point,
                &IncludeCache::for_cards(self.cards),
                &mut BTreeSet::new(),
                |block| {
                    let lines = Block::merge(block.lines, block.changes);
                    active = Some(control.spice_sweep(analysis, lines.into_iter()));
                },
            )?;
            active.ok_or("missing selected control schedule")?
        } else {
            // Unconditional single analyses were selected at load time.
            return Ok(Cow::Borrowed(root));
        };
        let discarded = control.discarded_options(kind, deck, plot)?;
        if discarded.is_empty() {
            return Ok(Cow::Borrowed(root));
        }
        let keep = |l: &&SpiceLine| {
            l.source
                .as_ref()
                .is_none_or(|s| !discarded.contains(&(s.file.clone(), s.line)))
        };
        let mut selected = root.clone();
        selected.lines.retain(keep);
        selected.grid_lines.retain(keep);
        Ok(Cow::Owned(selected))
    }

    // Validate after bounding the entire grid, including all .alter cases.
    fn validate_sweep_bindings(&self) -> Result<()> {
        // A base sweep may be consumed only in an .alter section. Resolve
        // each physical card across the cases that actually inherit it.
        let mut bindings = BTreeMap::new();
        let mut columns = BTreeMap::new();
        for (_, case) in self.cases() {
            if let Body::Specialized { root, .. } = &case.body {
                // Only the columns of the selected HSPICE table bind parameters.
                // Its row index and bare device names are not parameter bindings.
                if let Some(rows) = case.rows {
                    for name in rows.parameters() {
                        let (_, prior) = columns
                            .entry(name)
                            .or_insert((&rows.origin, ParamBinding::Unknown));
                        prior.merge(root.binding(name));
                    }
                }
                for &line in &root.parameter_steps {
                    let header = step_header(split(&line.text).1).unwrap();
                    let name = header.name.to_ascii_lowercase();
                    let binding = if sources::step_source(split(&line.text).1).is_some()
                        && sources::checked_step_target(root, &name, line)?
                            != sources::StepTarget::Parameter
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
                    prior.merge(binding);
                }
            }
        }
        for (line, name, binding) in bindings.into_values() {
            if !matches!(binding, ParamBinding::Root)
                && !step_header(split(&line.text).1).unwrap().explicit_param
            {
                return Err(located(line, format!("unknown .step target {name}, expected a parameter, independent source or R/C/L element")).into());
            }
            binding.check(line.source.as_ref(), ".step param", &name)?;
        }
        // A selected .param or include may be the only declaration or
        // use. Inspect these only for names the static pass couldn't bind.
        columns.retain(|_, (_, b)| !matches!(b, ParamBinding::Root));
        for (_, case) in self.cases() {
            if columns.is_empty() {
                break;
            }
            if !matches!(&case.body, Body::Specialized { root, .. } if root.has_deferred_parameters())
            {
                continue;
            }
            let cache = IncludeCache::for_cards(case.cards);
            let mut inputs = BTreeSet::new();
            for point in 0..case.point_count() {
                case.inspect_point(point, &cache, &mut inputs, |active| {
                    columns.retain(|name, _| !matches!(active.binding(name), ParamBinding::Root));
                })?;
                if columns.is_empty() {
                    break;
                }
            }
        }
        for (name, (origin, binding)) in columns {
            binding.check(Some(origin), ".data column", name)?;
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
        let grid_key = grid_key.for_deck(cards);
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
        if cards.alter_case.is_some()
            || cards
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
            || !cards.device_edits.is_empty()
            || !cards.model_edits.is_empty()
            || deferred_views.is_some()
            || swaps.is_some()
            || cards.rows.is_some()
            || cards.hb_spectrum
            || cards.statistics.is_some()
            || !cards.waves.is_empty()
            || pins.is_some()
            || cards.has_deferred_cards()
            || cards.sampled_sources.iter().any(|name| name.contains('.'));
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
            let c = lowercase(SpiceTemplate::spice_card_name(cmd, args));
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
                let call = c.starts_with('x');
                let local = depth > 0 && c == ".param" && !body_m;
                if call || local {
                    for (_, k) in assignment_keys(&comma_fields(args).map_err(|e| located(l, e))?) {
                        if k.eq_ignore_ascii_case("m") {
                            body_m |= local;
                            multiplied_call |= call;
                        } else {
                            // Validate free arguments before DC source lowering
                            // can discard the waveform that consumes one.
                            solver_only |= call;
                        }
                    }
                }
            }
            // Once routing is required, scanning a large model or parameter
            // table for dialect features cannot change the elaborator.
            // Block::read still sees and validates every declaration.
            if specialize && matches!(c.as_ref(), ".model" | ".param") {
                continue;
            }
            specialize |= c.starts_with('p') && c != "pre_osdi"
                || (c.starts_with('v') && crate::cards::parasitics::candidate(&l.text))
                || sources::may_be_port(&c, args)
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
                || (c.starts_with(['c', 'l', 'r']) && behavioral_resistance(args))
                || (c == ".model"
                    && (args.contains(['{', '\''])
                        || model_parts(args).0.eq_ignore_ascii_case("w")
                        || diode::needs_lowering(model_parts(args).0, model_parts(args).1)
                        || has_model_level(model_parts(args).1)
                        || zams_osdi::mos::is_bsim3(model_parts(args).0)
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
                    if !cards.rc_runs.is_empty() && c == ".tran" {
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
        // Bind passive card values before native flattening merges parallel
        // copies.
        solver_only |= multiplied_call && cards.requests_sensitivity();
        // The static walk follows the original masters. For swapped decks
        // the expander checks missing calls, cycles and depth on the selected body.
        if swaps.is_none() && deferred_views.is_none() {
            subcircuits::check_calls(&cards.lines)?;
        }
        // Bind schematic DSPF expressions in each selected instance scope.
        specialize |= cards.stitched.has_passive_checks();
        let expand_reference = specialize || parameters::needs_expansion(&cards.lines);
        let body = if uic || expand_reference || solver_only {
            // Keep literal spans through block selection whenever rendering
            // cannot change the branches. A topology pass still receives
            // individual cards and source locations for its edits.
            let stream = (!cards.rc_runs.is_empty()
                && ((!expand_reference && !solver_only && !multiplied_call)
                    || (pins.is_none()
                        && swaps.is_none()
                        && deferred_views.is_none()
                        && stream_transient_rc(cards))))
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
            Self::specialized(
                root,
                grid_key,
                cards,
                !uic && !expand_reference && !multiplied_call,
                0,
            )?
        } else {
            let mut sources = Sources::new(cards.lines.iter().map(|l| l.text.as_str()), cards);
            sources.mode = sources.mode.with_assertions(
                soa.iter()
                    .any(|l| split(&l.text).0.eq_ignore_ascii_case(".assert")),
            );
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
            let prepared = prepare_lines(&mut lines, &sources, cards, None)?;
            if cards.meter_native_lines {
                meter_lines(&mut lines);
            }
            lines.iter_mut().try_for_each(normalize_spice_units)?;
            Body::Native {
                multiplied_call,
                template: if cards.rc_runs.is_empty() {
                    SpiceTemplate::from_lines(lines)
                } else {
                    SpiceTemplate::from_stream(
                        lines.iter().flat_map(|line| cards.stream_line(line)),
                    )
                }
                .map_err(analysis_cards::diagnostic)?,
                prepared: Box::new(prepared),
                measurements: measurements.into_boxed_slice(),
                four: four.into_boxed_slice(),
                soa: soa.into_boxed_slice(),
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
    ) -> Result<(StepGrid, TemperaturePlan, Sources, TrialAxes)> {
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
                if step.selects_temp_parameter() && root.params.defs.contains_key("temp") {
                    root.parameter_temp = true;
                }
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
        // A guarded scalar can conflict with this list in the same section,
        // or replace it when selected by .alter. Keep both until selection.
        root.guarded_temperature_list |= inherited_list && root.deferred_temperature;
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
        let mismatch = cards.invocation.command == Some("dcmatch");
        let standalone = (mismatch
            || ((cards.invocation.command == Some("dc") || cards.scalar_dc)
                && cards.analysis.as_deref() == Some("dc")))
            && !cards.dc_replaced;
        // Never preselect a guard that depends on a pending outer sweep
        // or a different .alter section. Scalar .temp and .options cards
        // supply defaults, so guards can already see those and scalar --set.
        let sweep = if !standalone {
            None
        } else if !swept_temp
            && !axes
                .iter()
                .any(|l| split(&l.text).0.eq_ignore_ascii_case(".step"))
            && rows.is_none()
            && !cards
                .lines
                .iter()
                .any(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
            && root.lines.iter().any(|l| {
                crate::cards::is_include(split(&l.text).0)
                    || split(&l.text).0.eq_ignore_ascii_case(".if")
            })
            && may_define_dc(cards)
        {
            let mut active = select_block_dc(cards, root, seed, Env::new())?;
            if let Some(second) = active.get(1) {
                return Err(located(second, analysis_cards::multiple("dc")).into());
            }
            active.pop()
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
            if let Some(dc) = rebuild_dc_axes(args, cards.scalar_dc, mismatch, |_| false)
                .map_err(|e| located(&line, e))?
            {
                if dc.inner.as_deref() == Some("temp") {
                    if let Some(name) = &dc.outer_name {
                        if !name.starts_with(['v', 'i', 'r'])
                            || sources::step_target(root, name) == sources::StepTarget::Parameter
                        {
                            return Err(located(&line, format!("unknown .dc source {name}")).into());
                        }
                    }
                }
                root.dc_resistors.extend(dc.resistor);
                if let Some(name) = dc.outer_name.as_ref().filter(|n| n.starts_with('r')) {
                    root.dc_resistors.insert(name.clone());
                }
                for name in &root.dc_resistors {
                    if sources::step_target(root, name) == sources::StepTarget::Parameter {
                        return Err(located(&line, format!("unknown .dc resistor {name}")).into());
                    }
                }
                let card = |text| SpiceLine {
                    text,
                    source: line.source.clone(),
                };
                root.dc_source = dc.source.map(card);
                root.dc_inner = dc.inner;
                root.dc_outer = dc.outer_name;
                if let Some(outer) = dc.outer {
                    if root.dc_outer.as_deref() == Some("temp") {
                        root.step_parameters.insert("temp".into());
                    }
                    outer_axis = card(outer);
                    axes.push(&outer_axis);
                }
                let axis = dc.axis;
                rebuild_axis = SpiceLine {
                    text: format!(".step {axis}"),
                    source: line.source,
                };
                // Keep the original cards through guard and .alter selection
                // so a rebuilt axis cannot hide another active .dc.
                root.dc_replaced = true;
                if split(&axis).0.eq_ignore_ascii_case("temp") {
                    root.step_parameters.insert("temp".into());
                }
                axes.push(&rebuild_axis);
            }
        }
        // Batch lowering keeps the .dc card for plot metadata. Its matching
        // .step must vary fastest, even after merging .alter and --set axes.
        if cards.invocation.sequential && cards.analysis.as_deref() == Some("dc") {
            if let Some(inner) = root.lines.iter().chain(&root.changes).find_map(|line| {
                let (cmd, args) = split(&line.text);
                let name = crate::cards::positional(args).0;
                (cmd.eq_ignore_ascii_case(".dc")
                    && (name.eq_ignore_ascii_case("temp") || name.starts_with(['r', 'R'])))
                .then_some(name)
            }) {
                if let Some(i) = axes.iter().position(|line| {
                    let (cmd, args) = split(&line.text);
                    cmd.eq_ignore_ascii_case(".step")
                        && step_name(args).is_some_and(|s| s.eq_ignore_ascii_case(inner))
                }) {
                    axes[i..].rotate_left(1);
                }
            }
        }
        let sources = Sources::new(axes.iter().map(|l| l.text.as_str()), cards);
        root.remove_axes(!root.guarded_temperature_list && swept_temp);
        let plan = GridPlan::from_lines(&root.params.defs, axes.iter().copied(), seed)?;
        let (grid, temperature) = plan.build(
            rows,
            Some((root, seed)),
            BTreeSet::new(),
            cards.statistics.is_some(),
            prior,
        )?;
        // Keep the expressions when coordinates can depend on a draw. The
        // initial grid still determines scheduling and Cartesian point order.
        let resample = !grid.shape.axes().is_empty()
            && (grid.statistical
                || root.params.defs.values().any(|v| statistical_expression(v))
                || axes.iter().any(|l| statistical_expression(&l.text)));
        let trial_axes = TrialAxes {
            lines: if resample || !cards.sets.is_empty() {
                axes.into_iter().cloned().collect()
            } else {
                vec![]
            },
            resample,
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
        root.include_context = Some(&cards.preloaded);
        root.requested = analysis_cards::Single::requested(cards);
        root.dc_resistors.extend(cards.dc_resistor.iter().cloned());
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
            dc_replaced: cards.dc_replaced,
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
            // The batch planner can supply just the base plus one overlay.
            // In that case the base is the template for the selected run.
            if epoch == 0 && cards.alter_case.is_some_and(|case| case != 0) {
                continue;
            }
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
            let ordinal = cards.alter_case.unwrap_or(epoch);
            if cards.op_sweep_cases.contains(&ordinal) {
                // Prune both inherited and local fallback measurements before
                // resolving expressions and binding probes for the OP.
                let keep = |line: &&SpiceLine| {
                    !matches!(Directive::line(&line.text), Directive::Measure)
                        || !split(split(&line.text).1).0.eq_ignore_ascii_case("dc")
                };
                root.lines.retain(keep);
                root.changes.retain(keep);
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
            cases.push((ordinal, case));
        }
        Self::alter_cases(cards, seed, pins, cases)
    }

    fn alter_cases(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        mut cases: Vec<(usize, Self)>,
    ) -> Result<Self> {
        let mut ends = Vec::with_capacity(cases.len());
        let mut count = 0usize;
        for (ordinal, case) in &mut cases {
            if let Some(net) = pins.as_ref().and_then(|rc| rc.alter_returns.get(ordinal)) {
                case.pins = Some(net.clone());
            }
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

    pub(super) fn cases(&self) -> impl Iterator<Item = (usize, &Self)> {
        let cases = match &self.body {
            Body::Alter { cases, .. } => cases.as_slice(),
            _ => &[],
        };
        cases
            .is_empty()
            .then_some((0, self))
            .into_iter()
            .chain(cases.iter().map(|(ordinal, case)| (*ordinal, case)))
    }

    pub(super) fn pins_at(&self, index: usize) -> Result<Option<&Arc<crate::rc::Network>>> {
        Ok(self.case(index)?.0.pins.as_ref())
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

    // Control plots from different analyses share the outer deck point.
    // Rebuilt DC axes are samples of a plot, not additional sweep points.
    pub(super) fn control_point(
        &self,
        index: usize,
        shared_axis: Option<&str>,
    ) -> Result<(usize, usize)> {
        let (case, mut step, ordinal) = self.case(index)?;
        let axes = case.dc_axes();
        for (name, values) in case.grid().axes().iter().rev() {
            if shared_axis != Some(name.as_str()) && !axes.contains(&Some(name)) {
                break;
            }
            step /= values.len();
        }
        Ok((ordinal.unwrap_or_default(), step))
    }

    fn validate_rows(self) -> Result<Self> {
        if let Some(rows) = self.rows {
            let grid = self.grid();
            grid.point_count()
                .checked_mul(rows.len())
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
            Body::Spectre(template) => self.rows.or(template.dc_values.as_ref()),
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
        let Some(rows) = template
            .rows
            .as_ref()
            .filter(|r| r.dc_operating_points || case.grid().point_count() == 1)
            .map(|r| r.innermost())
            .filter(|r| r.dc_operating_points)
        else {
            return Ok(None);
        };
        let row = rows.index(case.plot_point(point).1 / case.grid().point_count());
        Ok(rows.dc_source.as_deref().map(|source| DcRow {
            source,
            preceding: &rows.rows[..row],
            value: rows.rows[row][0],
        }))
    }

    pub(crate) fn has_alter_ordinal(&self) -> bool {
        matches!(self.body, Body::Alter { .. }) || self.plot_point(0).0.is_some()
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

    pub(crate) fn has_deck_transient(&self) -> bool {
        match &self.body {
            Body::Alter { cases, .. } => cases.iter().any(|(_, case)| case.has_deck_transient()),
            Body::Spectre(template) => template.has_deck_transient(),
            Body::Specialized { plots, .. } => plots.deck_tran.contains(&true),
            _ => false,
        }
    }

    // Plot ordinals are local to the active commands at this point. If a
    // guarded deck window is absent, skip bare runs when matching the plot
    // to the output destinations opened for the whole grid.
    pub(crate) fn transient_output_plot(&self, index: usize) -> Result<usize> {
        let (case, point, epoch) = self.case(index)?;
        let (plot, grid_point) = case.plot_point(point);
        let plot = plot
            .or(epoch)
            .ok_or("missing .control transient run index")?;
        let deck = match &case.body {
            Body::Spectre(template) => template.at_point(point).deck_tran,
            Body::Specialized { plots, .. } => *plots
                .deck_tran
                .get(grid_point)
                .ok_or("missing selected control schedule")?,
            _ => return Err("missing selected control schedule".into()),
        };
        self.cards
            .control
            .transient_sites(deck)
            .nth(plot)
            .map(|(i, _)| i)
            .ok_or_else(|| "missing .control transient run".into())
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

    // A selected run on an unchanged SPICE prefix owns a contiguous
    // range of curves. Avoid scanning the grid for each transition.
    pub(super) fn batch_range(
        &self,
        selection: &crate::spectre::BatchSelection,
    ) -> Option<std::ops::Range<usize>> {
        match &self.body {
            Body::Alter { .. } => return None,
            Body::Spectre(t) if !t.grid_points.is_empty() => return None,
            Body::Specialized { plots, .. } if !plots.points.is_empty() => return None,
            _ => {}
        }
        if self.rows.is_some()
            || !self
                .grid()
                .axes()
                .iter()
                .take(selection.axes.len())
                .map(|(k, v)| (k, v.len()))
                .eq(selection.axes.iter().map(|(k, n, _)| (k, *n)))
        {
            return None;
        }
        let width = selection.point_width(self.grid());
        Some(selection.points.first()? * width..(selection.points.last()? + 1) * width)
    }

    pub(super) fn batch_selected(
        &self,
        index: usize,
        selection: &crate::spectre::BatchSelection,
    ) -> Result<bool> {
        let (case, local, _) = self.case(index)?;
        selection.contains(case.plot_point(local).1, case.grid(), case.rows)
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
            _ => self.grid().point_count() * self.rows.map_or(1, |r| r.len()),
        }
    }

    // Inline dc param= scans are solved as one ParameterCurve. Separate
    // operating points share state only on a DC source curve or restart=no.
    fn continued_axis(&self) -> Option<&crate::rows::RowAxis> {
        let axis = self.rows?.innermost();
        let source = axis.dc_operating_points && self.cards.analysis.as_deref() == Some("dc");
        (axis.restart_no || source).then_some(axis)
    }

    pub(crate) fn serial_sweep(&self) -> bool {
        match &self.body {
            Body::Alter { cases, .. } => cases.iter().any(|(_, case)| case.serial_sweep()),
            _ => self.continued_axis().is_some(),
        }
    }

    pub(crate) fn continue_sweep(&self, point: usize) -> Result<bool> {
        Ok(self.sweep_successor(point)? == Some(point + 1))
    }

    // Batch may interleave SPICE corners inside a native row. Carry the
    // bias only to the same corner of the next row of this inner curve.
    pub(super) fn sweep_successor(&self, point: usize) -> Result<Option<usize>> {
        let (case, local, _) = self.case(point)?;
        let Some(inner) = case.continued_axis() else {
            return Ok(None);
        };
        let stride = case.grid().point_count();
        if local + stride >= case.point_count() {
            return Ok(None);
        }
        let current = case.plot_point(local).1;
        Ok((inner.index(current / stride) + 1 < inner.rows.len()
            && case.plot_point(local + stride).1 == current + stride)
            .then_some(point + stride))
    }

    pub(crate) fn parameter_starts(&self) -> Result<Option<Vec<usize>>> {
        if !self
            .cards
            .spectre
            .iter()
            .any(|t| t.rows.as_ref().is_some_and(|r| r.innermost().dc_parameter))
        {
            return Ok(None);
        }
        let mut starts = Vec::new();
        let mut point = 0;
        while point < self.point_count() {
            starts.push(point);
            point = self
                .parameter_curve(point, false)?
                .map_or(point + 1, |c| c.next);
        }
        Ok(Some(starts))
    }

    // Spectre rows surround the SPICE grid. Visit the same grid coordinate
    // in successive rows so every corner and alter gets its own history.
    pub(crate) fn parameter_curve(
        &self,
        point: usize,
        prefix: bool,
    ) -> Result<Option<ParameterCurve<'_>>> {
        let (case, local, _) = self.case(point)?;
        let Some(rows) = case.rows.filter(|r| r.innermost().dc_parameter) else {
            return Ok(None);
        };
        let stride = case.grid().point_count();
        if case.point_count() != stride * rows.len() {
            return Err("incomplete Spectre DC parameter grid".into());
        }
        let inner = rows.innermost();
        let span = stride * inner.rows.len();
        let start = point - local % span;
        let end = start + span;
        let corner = local % stride;
        let range = if prefix {
            start + corner..point + 1
        } else {
            point..end
        };
        Ok(Some(ParameterCurve {
            axis: &inner.columns[0],
            bound: point,
            points: range.step_by(stride),
            next: if corner + 1 == stride { end } else { point + 1 },
        }))
    }

    pub(crate) fn has_dc_curves(&self) -> bool {
        match &self.body {
            Body::Alter { cases, .. } => cases.iter().any(|(_, case)| case.has_dc_curves()),
            _ => self.dc_axes()[1].is_some(),
        }
    }

    // An inner temperature or resistance grid requires one fresh deck
    // per sample, but remains one curve for measurements and MC trials.
    pub(crate) fn dc_curve(&self, point: usize) -> Result<Option<(&str, std::ops::Range<usize>)>> {
        let (case, local, _) = self.case(point)?;
        if let Some(axis) = case.dc_axes()[1] {
            let n = case.inner_axis_len(local, axis)?;
            let start = point - local % n;
            return Ok(Some((axis, start..start + n)));
        }
        Ok(None)
    }

    // A nested .dc may lower one or both axes into the rebuild grid. Keep
    // the boundary of the original plot distinct from enclosing .step axes.
    pub(crate) fn dc_outer(&self, point: usize) -> Result<Option<(&str, usize)>> {
        let (case, local, _) = self.case(point)?;
        let Some(axis) = case.dc_axes()[0] else {
            return Ok(None);
        };
        let mut span = 1;
        for (name, values) in case.grid().axes().iter().rev() {
            span *= values.len();
            if name == axis && span > 0 {
                return Ok(Some((axis, point + (span - local % span))));
            }
        }
        Err(format!("missing outer dc axis {axis}").into())
    }

    // Probe-only MC exposes each bias. A DC measurement needs the entire
    // inline scan, and mismatch reports the coordinate inside its table.
    pub(crate) fn reduce_parameter_curve(&self) -> bool {
        self.cards.invocation.command == Some("dcmatch")
            || self.cards.scalar_dc
                && self.cards.spectre.iter().any(|t| {
                    t.measurements
                        .iter()
                        .any(|(args, ..)| split(args).0.eq_ignore_ascii_case("dc"))
                })
    }

    // Schedule one trial per outer point. Each trial owns all bias
    // samples on its inner DC curve, including repeated LIST entries.
    pub(crate) fn scalar_points(&self) -> Result<Vec<usize>> {
        let mut points = Vec::new();
        let mut i = 0;
        while i < self.point_count() {
            if self.cards.scalar_dc {
                if let Some(curve) = self.parameter_curve(i, false)? {
                    if self.reduce_parameter_curve() {
                        points.push(i);
                    } else {
                        points.extend(curve.points);
                    }
                    i = curve.next;
                    continue;
                }
            }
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

    fn dc_axes(&self) -> [Option<&String>; 2] {
        match &self.body {
            Body::Specialized { root, .. } => [root.dc_outer.as_ref(), root.dc_inner.as_ref()],
            Body::Spectre(template) => [template.dc_outer.as_ref(), template.dc_inner.as_ref()],
            _ => [None, None],
        }
    }

    // A generated .step can replace a top-level device during expansion.
    // Bind dotted source paths on the finished deck, after alias resolution.
    pub(super) fn dc_outer_path(&self, point: usize) -> Result<Option<&str>> {
        let (case, _, _) = self.case(point)?;
        Ok(case.dc_axes()[0]
            .map(String::as_str)
            .filter(|name| name.contains('.') && SweepGrid::source_candidate(name)))
    }

    pub(crate) fn rebuilt_dc_point(
        &self,
        point: usize,
        coordinates: &Env,
    ) -> Result<[Option<f64>; 2]> {
        let (case, _, _) = self.case(point)?;
        let [outer, inner] = case.dc_axes();
        let value = |axis: Option<&String>| {
            axis.map(|name| {
                coordinates
                    .get(name)
                    .copied()
                    .ok_or_else(|| format!("missing DC coordinate {name}"))
            })
            .transpose()
        };
        Ok([value(outer)?, value(inner)?])
    }

    fn output_axes(&self, scalar: bool) -> Vec<String> {
        let hidden = if scalar { self.dc_axes() } else { [None, None] };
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
                        .flat_map(|r| r.axes())
                        .filter(|a| !(scalar && a.dc_parameter && self.reduce_parameter_curve()))
                        .flat_map(|a| a.name.iter().chain(&a.columns))
                        .chain(
                            self.grid()
                                .axes()
                                .iter()
                                .map(|(k, _)| k)
                                .filter(|name| !hidden.contains(&Some(*name))),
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
        if let Body::Native {
            template,
            multiplied_call: false,
            ..
        } = &case.body
        {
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
        let mut lines = self.render_reference(index, cards, inputs, instance, true)?;
        // Native decks can bypass expansion. Normalize Q cards on both paths,
        // including forward BJT declarations when a terminal is ambiguous.
        let mut bjt_models = None;
        for i in 0..lines.len() {
            let (cmd, args) = split(&lines[i].text);
            if !cmd.starts_with(['q', 'Q']) {
                continue;
            }
            let card = instance::ngspice_bjt(cmd, args, |name| {
                let names = bjt_models.get_or_insert_with(|| {
                    lines
                        .iter()
                        .map(|line| split(&line.text))
                        .filter(|(cmd, _)| cmd.eq_ignore_ascii_case(".model"))
                        .filter(|(_, args)| {
                            let kind = model_parts(args).0;
                            kind.eq_ignore_ascii_case("npn") || kind.eq_ignore_ascii_case("pnp")
                        })
                        .map(|(_, args)| split(args).0.to_ascii_lowercase())
                        .collect::<HashSet<_>>()
                });
                names.contains(lowercase(name).as_ref())
            })
            .map_err(|e| located(&lines[i], e))?;
            if let Some(card) = card {
                lines.to_mut()[i].text = card;
            }
        }
        Ok(lines)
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
        // Each multiplied call needs a private reference definition. Keep
        // native solver elaboration independent of this ngspice workaround.
        let body = if matches!(case.body, Body::Native { multiplied_call, .. }
            if instance.is_some() || ngspice && multiplied_call)
        {
            specialized = Template::specialized(
                Block::indexed(
                    &mut cards.spice_lines()?.iter(),
                    None,
                    &cards.preloaded.bins,
                )?,
                DrawKey::new(case.seed, 0).for_deck(cards),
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
                stitches: Some(&case.cards.stitched),
                seed: DrawKey::new(case.seed, 0).for_deck(cards),
                waves: Some(&self.cards.waves),
                include_cache: IncludeCache::for_cards(self.cards),
                ..Default::default()
            };
            let mut out = Vec::new();
            let (plot, grid_point) = case.plot_point(point);
            let selected = case.for_plot(root, point, plot)?;
            let root = &selected;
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
                prepare_lines(&mut out, &data.sources, self.cards, Some(&data.rf))?;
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
            seed: self.draw_key(0).for_deck(self.cards),
            waves: Some(&self.cards.waves),
            include_cache: IncludeCache::for_cards(self.cards),
            ..Default::default()
        };
        data.set_point_temperature(root, &coordinates, temperature, 0, &mut BTreeSet::new())?;
        data.render_point(root, &coordinates, None, false, &mut Vec::new())?;
        Ok(data.scale.unwrap_or(1.))
    }

    pub(crate) fn elaborate(
        &self,
        index: usize,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<ParsedDeck> {
        self.elaborate_sample(index, self.draw_key(0), inputs, None, None)
            .map(|(deck, _)| deck)
    }

    #[cfg(test)]
    pub(crate) fn elaborate_run(
        &self,
        index: usize,
        run: u64,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<ParsedDeck> {
        let key = self.draw_key(run).with_variation(Some(Variation::All));
        self.elaborate_sample(index, key, inputs, None, None)
            .map(|(deck, _)| deck)
    }

    pub(super) fn parameter_seed(&self) -> u64 {
        self.seed
    }

    pub(super) fn draw_key(&self, run: u64) -> DrawKey<'static> {
        DrawKey::new(self.seed, run)
    }

    fn trial_parameters(
        &self,
        index: usize,
        key: DrawKey,
        statistics: Option<&Trial>,
    ) -> Result<(Env, Option<TemperaturePlan>)> {
        if let Body::Specialized {
            root,
            grid,
            sources,
            trial_axes,
            ..
        } = &self.body
        {
            if trial_axes.resample {
                let (point, temperature) = self
                    .replan(
                        index,
                        (key, statistics),
                        root,
                        grid,
                        sources,
                        &trial_axes.lines,
                    )?
                    .ok_or("statistical draw changed the sweep grid shape")?;
                return Ok((point, Some(temperature)));
            }
            // A later prefix can select a statistical function even when
            // the first prefix used to validate the grid was deterministic.
            if !grid.lists.is_empty() {
                let (inner, bindings) = self.row_point(index)?;
                return Ok((
                    grid.trial_point(inner, key, root, sources, bindings, statistics)?,
                    None,
                ));
            }
        }
        Ok((self.point_parameters(index)?, None))
    }

    // Evaluate the axes again for one trial. Each scheduled point must
    // retain its ordinal on every axis, otherwise there is no such point.
    fn replan(
        &self,
        index: usize,
        (key, statistics): (DrawKey, Option<&Trial>),
        root: &Block<'_>,
        grid: &StepGrid,
        sources: &Sources,
        axes: &[SpiceLine],
    ) -> Result<Option<(Env, TemperaturePlan)>> {
        let plan = GridPlan::from_lines(&root.params.defs, axes, key)?;
        let (trial, temperature) = plan.build(
            self.rows,
            Some((root, key)),
            BTreeSet::new(),
            statistics.is_some(),
            0,
        )?;
        fn shape(grid: &SweepGrid) -> impl Iterator<Item = (&str, usize)> {
            grid.axes()
                .iter()
                .map(|(name, values)| (name.as_str(), values.len()))
        }
        if !shape(&grid.shape).eq(shape(&trial.shape)) {
            return Ok(None);
        }
        let (inner, bindings) = self.row_point(index)?;
        let point = trial.trial_point(inner, key, root, sources, bindings, statistics)?;
        Ok(Some((point, temperature)))
    }

    // Points are scheduled from the nominal study parameters. A trial value
    // must select the same sweep and reproduce this point's coordinates.
    fn check_study_grid(
        &self,
        index: usize,
        key: DrawKey,
        coordinates: &Env,
        params: &[(String, f64)],
    ) -> Result<Option<TemperaturePlan>> {
        let Body::Specialized {
            root,
            grid,
            sources,
            trial_axes,
            ..
        } = &self.body
        else {
            return Ok(None);
        };
        let axes = &trial_axes.lines;
        if axes.is_empty() {
            return Ok(None);
        }
        // Only a lone rebuilt axis can come from a guarded .dc card.
        let has = |f: fn(&str) -> bool| self.cards.lines.iter().any(|l| f(split(&l.text).0));
        if root.dc_replaced
            && axes.len() == 1
            && self.rows.is_none()
            && !has(|cmd| cmd.eq_ignore_ascii_case(".alter"))
            && has(|cmd| cmd.eq_ignore_ascii_case(".if") || crate::cards::is_include(cmd))
        {
            let card = |initial| -> Result<_> {
                Ok(select_dc(self.cards, key, initial)?.pop().map(|l| l.text))
            };
            if card(Env::new())? != card(params.iter().cloned().collect())? {
                return Err(STUDY_GRID_CHANGED.into());
            }
        }
        let mut root = root.as_ref().clone();
        for (name, value) in params {
            root.params.defs.insert(name.clone(), value.to_string());
            // A guarded declaration must not replace the trial value.
            root.alter_params.insert(name.clone());
            root.cli_params.insert(name.clone());
        }
        match self.replan(index, (key, None), &root, grid, sources, axes)? {
            Some((point, temperature)) if point == *coordinates => Ok(Some(temperature)),
            _ => Err(STUDY_GRID_CHANGED.into()),
        }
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
        let key = self.draw_key(run).with_variation(Some(variation));
        let mut coordinates = if let Some(stats) = case
            .spectre_at(point)?
            .and_then(|t| t.statistics.as_deref())
        {
            let trial = Trial::new(stats, variation);
            trial.replay(|| case.spectre_parameters(point, key, Some(&trial)))?
        } else if let Some(stats) = case.cards.statistics.as_deref() {
            let trial = Trial::new(stats, variation);
            trial
                .replay(|| case.trial_parameters(point, key, Some(&trial)))?
                .0
        } else {
            case.trial_parameters(point, key, None)?.0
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
        if let Some(rows) = self.rows {
            let point = index / self.grid().point_count();
            coordinates.extend(rows.indices(point).map(|(name, i)| (name.clone(), i)));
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
        let bindings = PointBindings {
            params: &[],
            ports: Some(&BTreeMap::new()),
        };
        self.elaborate_with_params(index, key, inputs, statistics, sampled, bindings)
    }

    pub(super) fn elaborate_with_params(
        &self,
        index: usize,
        key: DrawKey,
        inputs: &mut BTreeSet<PathBuf>,
        statistics: Option<&Trial>,
        sampled: Option<(&crate::spectre::Template, Env)>,
        bindings: PointBindings<'_>,
    ) -> Result<(ParsedDeck, Env)> {
        if let (case, point, Some(alter)) = self.case(index)? {
            let (deck, mut coordinates) =
                case.elaborate_with_params(point, key, inputs, statistics, sampled, bindings)?;
            coordinates.insert("alter".into(), alter as f64);
            return Ok((deck, coordinates));
        }
        if let Some(config) = &self.cards.cosim_config {
            inputs.extend(config.module_inputs().cloned());
        }
        let key = key.for_deck(self.cards);
        let (sampled, mut coordinates, mut trial_temperature) = match sampled {
            Some((template, coordinates)) => (Some(template), coordinates, None),
            None => {
                let (coordinates, temperature) = self.trial_parameters(index, key, statistics)?;
                (None, coordinates, temperature)
            }
        };
        // A study scalar has the same precedence as a swept --set at
        // this point. Only bind targets validated during deck preparation.
        let params = bindings.params;
        if !params.is_empty() {
            let Body::Specialized { root, .. } = &self.body else {
                return Err("study params require a SPICE deck".into());
            };
            if let Some(plan) = self.check_study_grid(index, key, &coordinates, params)? {
                trial_temperature = Some(plan);
            }
            for (name, value) in params {
                if !(root.cli_params.contains(name) || root.fallback_params.contains(name))
                    || coordinates.insert(name.clone(), *value).is_some()
                {
                    return Err(format!("invalid study parameter override {name}").into());
                }
            }
        }
        let mut data = Expansion {
            hierarchy_warnings: Some(&self.cards.option_warnings),
            stitched_probes: (!self.cards.stitched.probe_paths.is_empty())
                .then(|| Rc::new(self.cards.stitched.probe_paths.clone())),
            stitches: Some(&self.cards.stitched),
            osdi_ports: bindings.ports,
            transient_adjoint: self
                .cards
                .invocation
                .command
                .filter(|_| self.cards.analysis.as_deref() == Some("tran")),
            batch_analysis: self
                .cards
                .analysis
                .as_deref()
                .filter(|_| self.cards.invocation.sequential),
            statistics,
            seed: key,
            waves: Some(&self.cards.waves),
            include_cache: IncludeCache::for_cards(self.cards),
            ..Default::default()
        };
        // Driven HB can also request derivatives in the original card units.
        let need_nominals = self.cards.requests_sensitivity()
            || matches!(self.cards.analysis.as_deref(), Some("noise" | "sp"))
            || matches!(
                self.cards.invocation.command,
                Some("noise" | "sp" | "swcap" | "aging")
            )
            || (self.cards.analysis.as_deref() == Some("hb") && !self.cards.hb_spectrum);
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
                let mut deck = template.point(index, bindings, &mut data.extra, &mut data.rf)?;
                if let Some(rc) = &self.pins {
                    rc.check_connections(&deck)?;
                }
                // Native Spectre lists bind in the declaring cell. Keep their
                // order, including repeated biases, in one continued DC solve.
                if let Some((source, values)) = deck.dc_list.take() {
                    data.dc_list = Some(DcList {
                        source,
                        label: "source_value".into(),
                        values,
                        parameter: false,
                    });
                }
                data.startup = template.startup.clone();
                data.winding_multipliers
                    .clone_from(&template.windings.multipliers);
                if need_nominals {
                    data.rf
                        .sensitivity_nominals
                        .clone_from(&template.windings.nominals);
                }
                if let Some(hierarchy) = &template.spice_devices {
                    data.bind_spice_devices(hierarchy, &deck)?;
                }
                if template.dc_list.is_some()
                    || !template.measurements.is_empty()
                    || !template.four.is_empty()
                {
                    // The native Spectre reader exposes temp. Deferred SPICE
                    // expressions also need temper at this particular corner.
                    let mut env = ScopedEnv::from(&deck.parameters);
                    if !env.contains_key("temper") {
                        if let Some(temp) = deck.options.get("temp") {
                            env.insert("temper".into(), crate::expr::scalar(temp)?);
                        }
                    }
                    let scope = Scope {
                        env,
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
                    for (args, ..) in &template.measurements {
                        data.declare_measurement(args, &scope);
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
                ..
            } => {
                data.rf.noise_origin = prepared.noise_origin.clone();
                let mut deck = template.point(index).map_err(analysis_cards::diagnostic)?;
                if let Some(error) = &prepared.duplicate {
                    return Err(error.clone().into());
                }
                deck.dc_origin = prepared.dc_origin.clone();
                let scope = Scope {
                    env: ScopedEnv::from(&deck.parameters),
                    ..Default::default()
                };
                for line in measurements {
                    data.declare_measurement(split(&line.text).1, &scope);
                }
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
                for (name, fields) in std::mem::take(&mut data.router.opaque) {
                    if let Some(card) = deck.models.get_mut(&name) {
                        card.strings.extend(fields);
                    }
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
                let pins = bindings.ports.and(self.pins.as_deref());
                data.layout = bindings
                    .ports
                    .and(self.transient.as_ref())
                    .map(|opts| BoundLayout::new(opts.fold));
                data.hb_spectrum = *hb_spectrum;
                data.dc_replaced = *dc_replaced;
                let (plot, grid_point) = self.plot_point(index);
                let selected = self.for_plot(root, index, plot)?;
                let root = &selected;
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
                if !self.cards.device_edits.is_empty() {
                    data.device_edits = Some(&self.cards.device_edits);
                    data.sources.apply_edits(&self.cards.device_edits);
                }
                if !self.cards.model_edits.is_empty() {
                    data.model_edits = Some(&self.cards.model_edits);
                }
                data.render_point(
                    root,
                    &coordinates,
                    pins,
                    self.preserve_transient_names && self.point_count() == 1,
                    &mut out,
                )?;
                for (name, edits) in &self.cards.device_edits {
                    if !data.edited.contains(name) {
                        return Err(edits.missing(name).into());
                    }
                }
                out.extend(root.dc_source.iter().cloned());
                data.check_statistics()?;
                inputs.append(&mut data.inputs);
                data.finish_bins(&mut out)?;
                if let Some(scale) = data.scale {
                    scale_geometry(&mut out, scale)?;
                    data.router.geometry_scale = Some(scale);
                }
                if let Some(rc) = self
                    .pins
                    .as_ref()
                    .and_then(|net| net.alter_sens_rc.as_ref())
                    .or(self.cards.sens_rc.as_ref())
                {
                    let start = out.len();
                    rc.append_to(&mut out);
                    if let Some(network) = pins {
                        network.scale_sens_lines(&mut out[start..], &mut data.rf)?;
                    }
                }
                let parallel = self.transient.as_ref().is_some_and(|opts| opts.workers > 1)
                    && out.len() >= PARALLEL_LAYOUT_MIN;
                data.sources.mode = data
                    .sources
                    .mode
                    .with_assertions(data.soa.iter().any(|monitor| monitor.assertion));
                let mut prepare = || {
                    let prepared =
                        prepare_lines(&mut out, &data.sources, self.cards, Some(&data.rf))?;
                    if self.meter_native_lines {
                        meter_lines(&mut out);
                    }
                    out.iter_mut().try_for_each(normalize_spice_units)?;
                    Ok(prepared)
                };
                let prepared = if let Some(layout) = &mut data.layout {
                    layout.prepare_with_observations(
                        data.model_cache.as_ref(),
                        inputs,
                        parallel,
                        prepare,
                    )?
                } else {
                    prepare()?
                };
                data.rf.noise_origin = prepared.noise_origin;
                drop(data.sources);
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
                    if let Some(rc) = pins {
                        rc.check_connections(&deck)?;
                    }
                    Ok(deck)
                };
                let mut deck = if let (Some(options), Some(layout)) = (&self.transient, data.layout)
                {
                    // The solver owns terminal qualification, bin selection and
                    // inherited multiplicity. Inspect that exact flat view before
                    // changing any of the per-call definitions.
                    let mut layout = *layout;
                    layout.take_mos_parameters(&mut out, &data.router);
                    let index_terminals = options.workers > 1
                        && out.len() >= PARALLEL_LAYOUT_MIN
                        && !layout.paths.is_empty();
                    let bound = layout.parse_layout(out.clone(), |lines| {
                        parse(lines, data.root_params.clone())
                    })?;
                    layout
                        .outputs
                        .observe(&bound, &data.extra, &data.rf, &data.measures);
                    let (stats, reduced) = layout.optimize(
                        options,
                        &bound,
                        (&data.router, &data.rf),
                        &mut out,
                        &mut data.startup,
                        |lines| parse(lines, data.root_params.clone()),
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
                        let edited = if let Some(reduced) = reduced {
                            reduced
                        } else {
                            out.retain(|line| !line.text.is_empty());
                            layout.parse_layout(out, |lines| parse(lines, data.root_params))?
                        };
                        if index_terminals {
                            // The builder needs the final hierarchy's name arena.
                            // Fill its OnceLock while freeing the previous flat
                            // view. The builder still checks the cached result.
                            std::thread::scope(|scope| {
                                scope.spawn(|| edited.terminal_names());
                                drop(bound);
                            });
                        }
                        edited
                    } else {
                        bound
                    }
                } else {
                    parse(out, data.root_params)?
                };
                // Keep the implicit value available to observers without
                // turning it into an explicit option in the solver.
                deck.parameters.entry("temper".into()).or_insert(27.);
                if let Some(error) = prepared.duplicate {
                    return Err(error.into());
                }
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
                for (name, fields) in std::mem::take(&mut data.router.opaque) {
                    if let Some(card) = deck.models.get_mut(&name) {
                        card.strings.extend(fields);
                    }
                }
                (deck, prepared.check_waveforms)
            }
        };
        data.router.warnings = self.cards.option_warnings.clone();
        resolve_options(&mut deck, self.cards)?;
        if need_nominals {
            // Native hierarchy expansion folds M into the stamp. The SPICE
            // expander may already have saved the original card and its
            // temperature factor, which take precedence over this inversion.
            for element in deck.elements() {
                let Some(axis) = deck.sensitivity_axis(element)? else {
                    continue;
                };
                // The ordinary solver consumes resistor axes at stamp time.
                // The compact BJT adjoint builds its own network.
                let nominals = if element.kind == 'r' {
                    &mut data.rf.resistor_nominals
                } else {
                    &mut data.rf.sensitivity_nominals
                };
                nominals.entry(element.name.clone()).or_insert(axis);
            }
        }
        deck.series_branch_mode = match self.cards.analysis.as_deref() {
            Some("ac" | "acmatch" | "tf" | "xf" | "pz" | "noise") => SeriesBranchMode::SmallSignal,
            Some("sens") if deck.sens.as_ref().is_some_and(|s| s.sweep.is_some()) => {
                SeriesBranchMode::SmallSignal
            }
            Some("dc" | "op" | "dcmatch") => SeriesBranchMode::Dc,
            Some("hb") => SeriesBranchMode::HarmonicBalance,
            _ => SeriesBranchMode::Standard,
        };
        if matches!(self.cards.analysis.as_deref(), Some("pnoise" | "hbnoise"))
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
        // A guard depending on an outer row can reveal .dc temp only now.
        // The scalar override already set the operating point. Retain its
        // coordinate for plots and measurements without driving a source.
        if let (Some("dc"), Some(temp), Some(axis), None) = (
            self.cards.invocation.command,
            self.cards.preloaded.dc_temp_override,
            &deck.dc,
            &deck.dc2,
        ) {
            if axis.source.eq_ignore_ascii_case("temp") && axis.start == temp && axis.stop == temp {
                deck.dc = None;
                data.dc_list = Some(DcList::bound("temp", temp));
            }
        }
        data.initial.report(true)?;
        // The effective .tran can follow .meas or vary between sweep points.
        if deck.tran_start > 0. {
            for measure in &mut data.measures {
                measure.default_tran_start(deck.tran_start);
            }
        }
        // Resolve forward K references only after both windings have been
        // reduced to L/m. Shared copies duplicate the coupled pair. Extra
        // parallel windings on just one side retain their per-copy mutual flux.
        if !data.coupling_multipliers.is_empty() {
            // The SPICE pass folded local m only. The native reader folds
            // inherited X copies and any native Spectre inductor's own m.
            let native: BTreeMap<_, _> = deck
                .elements()
                .iter()
                .filter(|e| e.kind == 'l' && e.multiplier != 1.)
                .map(|e| (e.name.as_str(), e.multiplier))
                .collect();
            for (device, origin) in &mut data.extra {
                let Extra::Mutual(name, a, b, k) = device else {
                    continue;
                };
                // Copies of the K card's enclosing cell already divide both
                // self terms and M. Compare only copies within that cell.
                let shared = data.coupling_multipliers[name];
                let copies = |id: &str| {
                    let local = data.winding_multipliers.get(id).copied().unwrap_or(1.);
                    let inherited = native.get(id).copied().unwrap_or(1.) / shared;
                    local * inherited
                };
                let (x, y) = (copies(a), copies(b));
                let scale = match (x, y) {
                    (1., 1.) => continue,
                    (x, 1.) | (1., x) => x.sqrt(),
                    _ => x.max(y).sqrt() / x.min(y).sqrt(),
                };
                let effective = *k * scale;
                if !effective.is_finite() || (effective == 0. && *k != 0.) {
                    return Err(located_at(
                        origin.as_ref(),
                        format!("{name}: unrepresentable coupling after winding multiplicity"),
                    )
                    .into());
                }
                if x == 1. || y == 1. {
                    warn_option_once(self.cards, located_at(origin.as_ref(), format!(
                        "{name}: m= on one winding divides its self inductance and leaves the mutual inductance unchanged"
                    )));
                }
                // The solver differentiates the effective coefficient. Report
                // the derivative with respect to the original K card instead.
                if scale != 1. {
                    data.rf
                        .sensitivity_nominals
                        .insert(name.clone(), (*k, scale));
                }
                *k = effective;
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
    // Most words in extracted decks are pins and device names. Reject
    // impossible matches by first byte and length before allocating a
    // lowercase spelling or searching a large corner table. Lengths that
    // coincide modulo 64 simply get the ordinary exact lookup.
    let mut lengths = [0u64; 256];
    for key in params.keys() {
        lengths[key.as_bytes()[0] as usize] |= 1 << (key.len() % 64);
    }
    let mut declarations = Vec::new();
    for line in &lines {
        if params.is_empty() {
            break;
        }
        for bytes in line
            .text
            .as_bytes()
            .split(|b| !b.is_ascii_alphanumeric() && *b != b'_')
        {
            if let Some(first) = bytes.first() {
                if lengths[first.to_ascii_lowercase() as usize] & (1 << (bytes.len() % 64)) == 0 {
                    continue;
                }
                let word = std::str::from_utf8(bytes).expect("ASCII identifier");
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
    let mut deck = if declarations.is_empty() {
        parse(lines)?
    } else {
        declarations.extend(lines);
        parse(declarations)?
    };
    deck.parameters.append(&mut params);
    Ok(deck)
}

// Keep symbolic bias, timing and multiplicity on the same side of the
// restored PWL clause as on an ordinary inline source.
pub(crate) fn inline_file_waveform(
    text: &str,
    points: &crate::spectre::pwl::Points,
) -> Result<String> {
    let (text, multiplier) = if text.starts_with(['i', 'I']) {
        crate::cards::take_scalar_option(text, "m")?
    } else {
        (Cow::Borrowed(text), None)
    };
    let (name, args) = split(&text);
    let source = sources::Clauses::file(name, args)?;
    let [p, n] = source.pins;
    let prefix = format!(
        "{name} {p} {n} {} {}",
        source.dc.join(" "),
        source.ac.join(" ")
    );
    let mut line = crate::spectre::pwl::Files::inline(&prefix, points)?;
    if !source.pwl_options.is_empty() {
        write!(line, " {}", source.pwl_options.join(" "))?;
    }
    if let Some(m) = multiplier {
        write!(line, " m={m}")?;
    }
    Ok(line)
}

// The native reader accepts scale factors but not trailing unit labels.
// Restrict rewriting to values so terminals, model names and probes survive.
pub(super) fn normalize_spice_units(line: &mut SpiceLine) -> Result<()> {
    // The leading dot on a directive cannot be a decimal point. In
    // particular, already evaluated .param cards need no token rewrite.
    let text = line.text.strip_prefix('.').unwrap_or(&line.text);
    if !text.as_bytes().windows(2).any(|w| {
        (w[0].is_ascii_digit() || w[0] == b'.')
            && (w[1].is_ascii_alphabetic() || !w[1].is_ascii())
            && !matches!(w[1], b'e' | b'E')
    }) {
        return Ok(());
    }
    let (cmd, args) = split(&line.text);
    let cmd = lowercase(cmd);
    let bindings = matches!(cmd.as_ref(), ".param" | ".params" | ".step" | ".temp");
    if cmd == ".model" {
        // A unit-looking suffix can be part of a revision or a descriptor
        // string. Normalize only the numeric spans, keeping the rest verbatim.
        let (kind, params) = model_parts(args);
        let mut fields = Vec::new();
        let mut level = None;
        visit_typed_model_params(kind, params, |key, rhs| {
            let span = model_value_span(&line.text, rhs);
            if key.eq_ignore_ascii_case("level") {
                level = zams_solve::ModelToken::lex(&line.text[span.clone()])
                    .text()
                    .parse()
                    .ok();
            }
            fields.push((key.to_ascii_lowercase(), span));
            Ok(())
        })
        .map_err(|e| located(line, e))?;
        let kind = kind.to_ascii_lowercase();
        let schema = zams_solve::ModelSchema::new(&kind, level, None);
        for (key, span) in fields.into_iter().rev() {
            if matches!(
                schema.parameter(&key),
                Some(zams_osdi::ParamType::Real | zams_osdi::ParamType::Int)
            ) {
                let raw = &line.text[span.clone()];
                let normalized =
                    SpiceTemplate::normalize_micro_suffixes(raw).map_err(|e| located(line, e))?;
                let text = crate::expr::normalize_literals(&normalized, true)
                    .map_err(|e| located(line, e))?;
                if text != raw {
                    line.text.replace_range(span, &text);
                }
            }
        }
        return Ok(());
    }
    let values = match cmd.as_ref() {
        // Measurement operands have their own unit parser.
        ".meas" | ".measure" | "pre_osdi" => return Ok(()),
        ".tran" | ".ac" | ".options" | ".option" => args,
        ".dc" => crate::cards::positional(args).1,
        _ if bindings => args,
        _ if cmd.starts_with(['v', 'i', 'l', 'r', 'c']) => {
            sources::prefix(args).map_err(|e| located(line, e))?.1
        }
        _ => args.split_once('=').map_or("", |(_, tail)| tail),
    };
    if !values.is_empty() {
        let start = line.text.trim_end().len() - values.len();
        let normalize = |text: &str| -> Result<String> {
            let literals = SpiceTemplate::normalize_micro_suffixes(text)?;
            if bindings {
                crate::expr::decimal_bindings(&literals)
            } else {
                crate::expr::normalize_literals(&literals, true)
            }
        };
        // Both sweep sources are opaque identifiers, even if part of the
        // name looks like a literal with a physical unit (e.g. V:5V).
        let axes = (cmd == ".dc")
            .then(|| SpiceTemplate::split_dc_values(values))
            .flatten();
        let normalized = if let Some((inner, source, outer)) = axes {
            let inner = normalize(inner).map_err(|e| located(line, e))?;
            let outer = normalize(outer).map_err(|e| located(line, e))?;
            format!("{inner}{source}{outer}")
        } else {
            normalize(values).map_err(|e| located(line, e))?
        };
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

pub(super) fn spice_storage(cmd: &str, args: &str) -> bool {
    let law = if cmd.starts_with(['c', 'C']) {
        "q"
    } else {
        "flux"
    };
    // A terminal can itself be called "time" or use bus notation v(1).
    (args.contains('=') || behavioral_resistance(args))
        && source_prefix(args).is_ok_and(|(_, tail)| {
            behavioral_resistance(tail)
                || (tail.contains('=')
                    && comma_fields(tail).is_ok_and(|fields| {
                        assignment_keys(&fields).any(|(_, k)| k.eq_ignore_ascii_case(law))
                    }))
        })
}

pub(super) fn resistor_model(args: &str) -> bool {
    passive::model_kind(model_parts(args).0) == Some("R")
}

pub(super) fn spice_resistance(args: &str) -> bool {
    let value = split(split(args).1).1;
    // Keep ordinary scalar R= assignments on the native stamp for
    // sensitivities. Replay noise and temperature overrides as in SPICE.
    let assigned = value
        .split_once('=')
        .is_some_and(|(key, _)| key.trim().eq_ignore_ascii_case("r"));
    behavioral_resistance(value)
        || (assigned && (dialect_expression(value) || has_front_flag("r", value)))
}

pub(super) fn behavioral_resistance(expr: &str) -> bool {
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

// Keep ngspice's own precedence for ambiguous laws. Scale just the
// current probes, treating a complete V(...) or I(...) as one token.
fn reference_probe_copies(original: &str, mut assignment: &str, copies: f64) -> Result<String> {
    let mut text = original
        .trim_end()
        .strip_suffix(assignment)
        .ok_or("expected the source assignment at the end of the card")?
        .to_owned();
    while let Some(c) = assignment.chars().next() {
        let n = if c.is_ascii_alphabetic() || c == '_' {
            crate::expr::identifier_or_probe_len(assignment)
        } else {
            c.len_utf8()
        };
        let (token, rest) = assignment.split_at(n);
        if matches!(c, 'i' | 'I') && token[1..].trim_start().starts_with('(') {
            text.push_str(&format!("({token}/{copies:e})"));
        } else {
            text.push_str(token);
        }
        assignment = rest;
    }
    Ok(text)
}

fn reference_source(
    cmd: &str,
    extra: &Extra,
    original: &str,
    scope: &Scope,
    key: DrawKey,
) -> Result<String> {
    use crate::devices::{BehaviorKind, Control};
    if let Extra::Behavior { kind, .. } = extra {
        let (_, args) = split(original);
        let (_, _, assignment) = crate::cards::positional_pair(args);
        // Reprinting the parsed tree imposes our own precedence on ngspice.
        // Keep the original grouping even in a private .subckt definition,
        // where the reference deck also carries the scoped .params.
        let power_chain = assignment.matches("**").count() + assignment.matches('^').count() >= 2;
        let comparisons = mixed_comparison_chain(assignment);
        let law = if cmd.starts_with('b') {
            // B syntax has already required a leading V= or I=. A trailing
            // current multiplier is separate from the expression.
            let (_, rhs) = assignment.split_once('=').ok_or("missing B source law")?;
            Some(
                crate::cards::scalar_option(rhs, "M")?.map_or(rhs, |(law, _, _)| {
                    law.trim_end_matches(|c: char| c.is_whitespace() || c == ',')
                }),
            )
        } else {
            crate::devices::eg_value(assignment)
        };
        // ngspice substitutes an embedded {expression} without grouping it.
        // Braces around the entire law are just SPICE delimiters.
        let embedded_braces = law.is_some_and(|rhs| {
            let rhs = rhs.trim();
            let body = if rhs.starts_with('{') && grouped_operand(rhs) {
                &rhs[1..rhs.len() - 1]
            } else {
                rhs
            };
            body.contains('{')
        });
        if law.is_some() && (power_chain || comparisons || embedded_braces) {
            if statistical_expression(assignment) {
                if embedded_braces {
                    return Err("replace embedded braces with parentheses before verifying a statistical source law with ngspice".into());
                }
                if comparisons {
                    return Err("ngspice comparison precedence differs, parenthesize the mixed comparisons before verification".into());
                }
            } else if comparisons || !dialect_expression(assignment) {
                if scope.multiplier == 1. {
                    return Ok(original.to_owned());
                }
                let mut text = reference_probe_copies(original, assignment, scope.multiplier)?;
                if matches!(kind, BehaviorKind::Current) {
                    instance::ngspice_copies(&mut text, scope, key)?;
                }
                return Ok(text);
            }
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

// SPICE comparisons associate left in Zams. In ngspice an ungrouped
// relational operator to the right of == or != binds more tightly.
fn mixed_comparison_chain(law: &str) -> bool {
    if !law.contains(['<', '>']) || !(law.contains("==") || law.contains("!=")) {
        return false;
    }
    let mut groups = Vec::new();
    let mut equality = false;
    for (i, c) in law.bytes().enumerate() {
        match c {
            b'(' | b'{' => groups.push(std::mem::take(&mut equality)),
            b')' | b'}' => equality = groups.pop().unwrap_or(false),
            b',' | b'?' | b':' | b'&' | b'|' => equality = false,
            b'=' | b'!' if law.as_bytes().get(i + 1) == Some(&b'=') => equality = true,
            b'<' | b'>' if equality => return true,
            _ => (),
        }
    }
    false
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
    let mut list = None;
    let mut scalar = false;
    for line in lines {
        let (cmd, args) = split(&line.text);
        if !cmd.eq_ignore_ascii_case(".temp") {
            continue;
        }
        let is_scalar = scalar_temperature(args, seed).map_err(|e| located(line, e))?;
        // Scalars retain their precedence, but a list must be the only
        // active .temp card after guard selection and .alter replacement.
        if list.is_some() || (scalar && !is_scalar) {
            return Err(located(line, "duplicate sweep axis temp").into());
        }
        if is_scalar {
            scalar = true;
        } else {
            list = Some((args, line.source.as_ref()));
        }
    }
    Ok(list)
}

pub(super) fn operating_temperature(cmd: &str, args: &str) -> Result<Option<String>> {
    if cmd.eq_ignore_ascii_case(".temp") && !scalar_temperature(args, DrawKey::default())? {
        return Ok(None);
    }
    Ok(temperature_options(cmd, args)?.remove("temp"))
}

#[derive(Clone)]
pub(super) struct SpiceTemperature {
    declared: Option<String>,
    fallback: f64,
    card_binds_temper: bool,
    explicit: bool,
}

impl Default for SpiceTemperature {
    fn default() -> Self {
        Self {
            declared: None,
            fallback: 27.,
            card_binds_temper: false,
            explicit: false,
        }
    }
}

impl SpiceTemperature {
    fn new(defaults: &Defs, inherited: Option<&f64>) -> Self {
        let mut state = Self {
            declared: defaults.get("temper").cloned(),
            ..Self::default()
        };
        if let Some(&temp) = inherited {
            state.fallback = temp;
        }
        state
    }

    // Keep the declaration for direct references without replacing a
    // temperature card that already supplies the value for guards.
    pub(super) fn declare_temper(&mut self, expr: &str) -> bool {
        self.declared = Some(expr.to_owned());
        !self.card_binds_temper
    }

    pub(super) fn bind(
        &mut self,
        defs: &mut Defs,
        cmd: &str,
        expr: String,
        expose_temp: bool,
    ) -> bool {
        let scalar = cmd.eq_ignore_ascii_case(".temp");
        if self.explicit && !scalar {
            return false;
        }
        self.explicit |= scalar;
        // A direct reference reads the declaration or its enclosing binding.
        // Keep the expression symbolic so it can still vary with the point.
        self.card_binds_temper =
            SpiceTemplate::bind_spice_temperature(defs, expr, expose_temp && scalar);
        if !self.card_binds_temper {
            defs.insert(
                "temper".into(),
                self.declared
                    .clone()
                    .unwrap_or_else(|| format!("{:e}", self.fallback)),
            );
        }
        true
    }

    fn hoist(
        &mut self,
        defaults: &mut Cow<'_, Defs>,
        cmd: &str,
        args: &str,
        top_level: bool,
    ) -> Result<(bool, Option<String>)> {
        let mut options = temperature_options(cmd, args)?;
        let has_temp = options
            .remove("temp")
            .is_some_and(|temp| self.bind(defaults.to_mut(), cmd, temp, top_level));
        Ok((has_temp, options.remove("tnom")))
    }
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
    // Use the same boundaries as option validation. A value named temp on
    // another option must not be interpreted as a temperature declaration.
    visit_options(None, &fields, |key, _, option| {
        if names.contains(&key.as_str()) {
            let tail = &option[1..];
            let rhs = tail.strip_prefix(&["="]).unwrap_or(tail);
            if !rhs.is_empty() {
                values.insert(key, rhs.join(" "));
                return Ok(());
            }
            if matches!(key.as_str(), "temp" | "tnom") {
                return Err(format!("missing {key} option value").into());
            }
        }
        other.extend_from_slice(option);
        Ok(())
    })?;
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

pub(super) fn subckt_header(args: &str) -> Result<(&str, Vec<String>, Defs)> {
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

// Hoist unconditional root defaults for inline conditional selection.
pub(super) fn root_parameters(lines: &[SpiceLine]) -> Result<(Defs, SpiceTemperature)> {
    let root = Block::read(&mut lines.iter(), None)?;
    let plan = GridPlan::from_lines(&root.params.defs, root.grid_lines, DrawKey::default())?;
    Ok((plan.defs.into_owned(), plan.temperature))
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
    // Scalar --set replaces the definition itself. Sweeps and call arguments
    // instead shadow it in the selected scope. Check the original RHS at
    // either boundary, using the same units and origin as a nominal run.
    fn check_replaced<'a>(&self, names: impl IntoIterator<Item = &'a String>) -> Result<()> {
        for name in names {
            let Some(rhs) = self.defs.get(name) else {
                continue;
            };
            let origin = self.origins.get(name).and_then(Option::as_ref);
            crate::expr::decimal_bindings(rhs)
                .and_then(|s| Expr::check_syntax(&s))
                .map_err(|e| located_at(origin, e))?;
        }
        Ok(())
    }

    fn spice_temp(&self, hierarchy: Option<&Replay>) -> bool {
        match hierarchy {
            None => self.defs.contains_key("temp"),
            Some(replay) => self
                .origins
                .get("temp")
                .and_then(Option::as_ref)
                .is_some_and(|origin| replay.spice_parameter(origin)),
        }
    }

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
    deck_tran: Vec<bool>,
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
        if !cards.control.resets_options()
            && !lines().any(|line| crate::cards::is_include(split(&line.text).0))
            && (cards.control_sites.is_empty()
                || !lines().any(|line| split(&line.text).0 == ".control"))
        {
            return Ok(plots);
        }
        let rows = cards.rows.as_ref();
        let count = grid.shape.point_count();
        let total = count
            .checked_mul(rows.map_or(1, |r| r.len()))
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
                temperature_reset: cards.control.resets_temperature().then_some(&cards.control),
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
        self.deck_tran.push(active.deck_tran);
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
    deck_tran: bool,
    multiple: bool,
    count: usize,
    output: bool,
}

impl<'a> ControlSelection<'a> {
    fn plan(sites: &'a BTreeSet<IncludeSite>) -> Self {
        Self {
            sites,
            plot: None,
            deck_tran: false,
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
        // A run of other deck analyses does not consume a transient plot.
        self.deck_tran = block.lines.iter().chain(&block.changes).any(|l| {
            let (cmd, args) = split(&l.text);
            SpiceTemplate::spice_card_name(cmd, args).eq_ignore_ascii_case(".tran")
                && !l
                    .source
                    .as_ref()
                    .is_some_and(|s| sites.contains(&(s.file.clone(), s.line)))
        });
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
        let mut base = runs(&block.lines, 0);
        let mut changes = runs(&block.changes, block.lines.len());
        let mut skipped = Vec::new();
        if !self.deck_tran {
            crate::cards::ControlRun::skip_deck_runs(&mut base, &mut skipped);
            crate::cards::ControlRun::skip_deck_runs(&mut changes, &mut skipped);
        }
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
        if !active.is_empty() || !skipped.is_empty() {
            let mut keep = crate::cards::control_mask(
                block
                    .lines
                    .iter()
                    .chain(&block.changes)
                    .map(|l| l.text.as_str()),
                &active,
                plot,
            );
            for index in replaced
                .into_iter()
                .flat_map(|run| run.indices)
                .chain(skipped)
            {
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

// Guard and declaration state is local to one selection.
#[derive(Default)]
struct Selection<'a> {
    statistics: Option<&'a Trial<'a>>,
    discovering_alter: bool,
    // A .temp alias also has a source location, but cannot be altered as a parameter.
    declares_temp: bool,
    // At a Spectre root an option supplies temp only until a parameter does.
    spectre_temp_alias: bool,
    // On the second pass temp is borrowed from a temper sweep.
    replaying_temper: bool,
    temperature: SpiceTemperature,
    explicit_temperature: bool,
    pending_temperature: bool,
    batch_axes: Option<(&'a [SourceLine], &'a BTreeSet<String>)>,
    functions: Functions,
    alter_functions: BTreeSet<String>,
    control: crate::cards::ControlState,
    grid: Option<GridGuards>,
}

impl Selection<'_> {
    fn declare(&mut self, scope: &mut Scope, params: &mut Parameters, mut incoming: Parameters) {
        if incoming.defs.contains_key("temp") {
            self.declares_temp = true;
            self.spectre_temp_alias = false;
        }
        if let Some(expr) = incoming.defs.get("temper") {
            if !self.temperature.declare_temper(expr) {
                incoming.retain(|name| name != "temper");
            }
        }
        scope.declare(params, incoming);
    }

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
// Depth alone does not bound a hierarchy that calls each cell twice.
pub(crate) const MAX_INSTANCES: usize = 1 << 20;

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

pub(crate) fn instance_limit_error() -> String {
    format!("hierarchy exceeds the expansion limit of {MAX_INSTANCES} subcircuit instances")
}

// Resolve unqualified CoSim overrides with the same parameter and source
// rules used by elaboration, before creating any island sweep axes.
pub(crate) fn island_parameters(cards: &Cards, seed: u64) -> Result<BTreeSet<String>> {
    let mut block = Block::indexed(&mut cards.lines.iter(), None, &cards.preloaded.bins)?;
    block.include_context = Some(&cards.preloaded);
    let (known, _) = block.set_targets(cards, DrawKey::new(seed, 0), 0)?;
    Ok(known.into_iter().map(str::to_owned).collect())
}

#[derive(Clone, Default)]
struct Block<'a> {
    stream: Option<&'a Cards>,
    include_context: Option<&'a CardCache>,
    requested: analysis_cards::Single,
    dc_source: Option<SpiceLine>,
    dc_resistors: BTreeSet<String>,
    dc_outer: Option<String>,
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
    // CLI lists keep their output position but bind before all deck operands.
    cli_steps: Env,
    fallback_params: BTreeSet<String>,
    fold_checks: std::sync::OnceLock<FoldChecks>,
    bin_cards: bins::CardCache,
    bin_plan: Option<Arc<bins::Plan<'a>>>,
    used_random_draw: bool,
    lines: Vec<&'a SpiceLine>,
    changes: Vec<&'a SpiceLine>,
    swept_analyses: Option<&'a BTreeSet<String>>,
    deferred_temperature: bool,
    guarded_temperature_list: bool,
    // Only an explicit PARAM step can target a declared SPICE temp.
    parameter_temp: bool,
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

impl ParamBinding<'_> {
    fn merge(&mut self, other: Self) {
        if matches!(self, Self::Unknown) || matches!(other, Self::Root) {
            *self = other;
        }
    }

    fn check(&self, origin: Option<&SourceLine>, kind: &str, name: &str) -> Result<()> {
        let reason = match self {
            Self::Root => return Ok(()),
            Self::Local(scope) => {
                format!("unknown {kind} {name} at top level, declared only in .subckt {scope}")
            }
            Self::Unknown => {
                format!("unknown {kind} {name}, declare a top-level .param {name}=VALUE")
            }
        };
        Err(located_at(origin, reason).into())
    }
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
                step.name.eq_ignore_ascii_case(name)
                    && (step.explicit_param || (!source && !step.is_temperature()))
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
        let mut plan = GridPlan::from_lines(&self.params.defs, axes, seed)?;
        let mut initial: Env = sets
            .iter()
            .filter(|s| !(s.fallback && self.params.defs.contains_key(&s.name)))
            .map(|s| (s.name.clone(), s.initial))
            .collect();
        // A temp coordinate sets physical temper. Keep the proposed parameter
        // in the guard defaults without giving it a declaration origin.
        if let Some(temp) = initial.remove("temp") {
            plan.defs.to_mut().insert("temp".into(), temp.to_string());
        }
        let mut known = BTreeSet::new();
        let mut sources = BTreeSet::new();
        let mut inspect = |coordinates| -> Result<bool> {
            let selected = plan.select_declarations(self, seed, coordinates)?;
            let [base, changes] = &selected.sections;
            let mut active = Block::read(&mut base.iter(), None)?;
            active.overlay(Block::read(&mut changes.iter(), None)?);
            for set in sets {
                let name = set.name.as_str();
                // Only alterparam can override temp. References may instead
                // read the built-in temperature, so require a selected definition.
                if name == "temp" && !selected.declares_temp {
                    return Err(located(
                        &set.card,
                        "alterparam temp requires a top-level .param temp declaration",
                    )
                    .into());
                }
                let source = name.starts_with(['v', 'i'])
                    && sources::step_target(&active, name) == sources::StepTarget::Source;
                if source {
                    sources.insert(name);
                }
                if selected.defs.contains_key(name)
                    || cards
                        .rows
                        .as_ref()
                        .is_some_and(|r| r.parameters().any(|name| name == &set.name))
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
                    set.name != "temp"
                        && (!set.name.starts_with(['v', 'i'])
                            || sources.contains(set.name.as_str()))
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
            let total = count.saturating_mul(rows.map_or(1, |r| r.len()));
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
            // The control projection omits device expressions. Only the
            // complete deck can reject a name used exclusively by a device.
            if cards.preloaded.control_sources.is_none() && !known.contains(name.as_str()) {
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
                self.cli_steps.insert(name.clone(), set.initial);
                self.grid_lines.push(line);
                self.lines.push(line);
            } else if set.fallback {
                if !self.params.defs.contains_key(name) {
                    self.params.extend(Parameters::parse(args, line)?);
                }
                self.fallback_params.insert(name.clone());
            } else {
                self.params.check_replaced([name])?;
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
        if self.params.defs.contains_key(name) {
            return false;
        }
        self.reads_parameter(name) || self.children.values().any(|child| child.references(name))
    }

    fn reads_parameter(&self, name: &str) -> bool {
        use crate::expr::references_name;
        self.params
            .defs
            .values()
            .any(|rhs| references_name(rhs, name))
            || self
                .lines
                .iter()
                .chain(&self.changes)
                .any(|line| card_references(&line.text, name))
    }

    fn has_deferred_parameters(&self) -> bool {
        let body = self
            .bin_plan
            .as_ref()
            .map_or(&self.lines, |plan| &plan.body);
        body.iter().chain(&self.changes).any(|l| {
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
            if deferred && cmd.eq_ignore_ascii_case(".temp") {
                return true;
            }
            // Even an unconditional temperature can depend on a parameter or
            // function selected after an earlier temperature-dependent guard.
            operating_temperature(cmd, args).is_ok_and(|expr| {
                expr.is_some_and(|s| {
                    deferred || (s.parse::<f64>().is_err() && self.has_deferred_parameters())
                })
            })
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
                || operating_temperature(cmd, args).is_ok_and(|t| t.is_some())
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
        let cmd = SpiceTemplate::spice_card_name(cmd, args).to_ascii_lowercase();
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
            // Limits accumulate, even when a case adds another bound on the same probe.
            ".soa" | ".assert" => None,
            // After guard selection a local script replaces the whole base
            // program, including any options preceding its first analysis.
            ".control_block" => Some(cmd),
            ".op" | ".dc" | ".tf" | ".ac" | ".noise" | ".stb" | ".tran" | ".temp" | ".sens"
            | ".four" | ".sp" | ".pz" | ".xf" | ".hb" | ".hbnoise" | ".hbxf" | ".pnoise"
            | ".trannoise" => Some(cmd),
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
    fn spectre_root(lines: &'a [SpiceLine]) -> Result<(Self, bool)> {
        let mut root = Self::read(&mut lines.iter(), None)?;
        // A selected .param or include must not shadow a scalar --set
        // between its hoisted definition and the actual CLI card.
        for (name, origin) in &root.params.origins {
            if origin
                .as_ref()
                .is_some_and(|at| at.file.as_ref() == Path::new(crate::spectre::CLI_ORIGIN))
            {
                root.alter_params.insert(name.clone());
            }
        }
        // The final unconditional .temp is already hoisted. An earlier
        // guarded scalar must not reset it before a later device predicate.
        let last = root
            .grid_lines
            .iter()
            .copied()
            .rev()
            .find(|l| split(&l.text).0.eq_ignore_ascii_case(".temp"));
        let explicit_temperature = last.is_some();
        if let Some(last) = last {
            let mut before = true;
            root.lines.retain(|line| {
                before &= !std::ptr::eq(*line, last);
                !before || !split(&line.text).0.eq_ignore_ascii_case(".temp")
            });
        }
        Ok((root, explicit_temperature))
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

pub(super) fn live_powers(s: &str) -> Result<Cow<'_, str>> {
    functions::live_powers(s)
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
    Expr::parse_measurement(&functions::powers(s)?, seed, number)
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
    sweep_grid_value(s, defs, None)
}

fn check_row_parameter(rows: Option<&crate::rows::RowAxis>, key: &str) -> Result<()> {
    if rows.is_some_and(|r| {
        r.parameters()
            .any(|c| c == key || (!r.independent_temper && c == "temp" && key == "temper"))
    }) {
        return Err(format!("inner sweep grid depends on row parameter {key}").into());
    }
    Ok(())
}

// A rectangular grid has one set of operands for every enclosing row.
// Check each lookup during resolution, including aliases and built-ins.
pub(super) fn sweep_grid_value(
    s: &str,
    defs: &Defs,
    rows: Option<&crate::rows::RowAxis>,
) -> Result<f64> {
    let mut env = ScopedEnv::default();
    constant(s, None, &mut |k| {
        resolve_with(k, defs, &mut env, DrawKey::default(), &mut |name| {
            check_row_parameter(rows, name)?;
            Ok(None)
        })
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

fn swept_spice_temperature(root: &Block<'_>, coordinates: &Env) -> Option<f64> {
    coordinates
        .get("temp")
        .filter(|_| !root.parameter_temp)
        .or_else(|| coordinates.get("temper"))
        .copied()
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
pub(super) struct StepHeader<'a> {
    pub name: &'a str,
    pub operands: &'a str,
    pub explicit_param: bool,
    kind: StepKind,
}

#[derive(Clone, Copy, PartialEq)]
enum StepKind {
    List,
    Linear,
    Logarithmic(&'static str),
}

pub(super) fn card_references(text: &str, name: &str) -> bool {
    use crate::cards::{positional, positional_pair};
    use crate::expr::references_name;
    let (cmd, args) = split(text);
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
}

pub(super) fn parameterized_axis(text: &str) -> bool {
    let (cmd, args) = split(text);
    let operands = if cmd.eq_ignore_ascii_case(".step") {
        step_header(args).map_or("", |s| s.operands)
    } else if cmd.eq_ignore_ascii_case(".dc") {
        dc_list_args(cmd, args)
            .map_or_else(|| crate::cards::positional(args).1, |(_, values)| values)
    } else {
        args
    };
    operands
        .split([',', ' ', '\t'])
        .any(|s| !s.is_empty() && crate::spectre::number(s).is_err())
}

pub(super) fn step_name(args: &str) -> Option<&str> {
    step_header(args).map(|step| step.name)
}

pub(super) fn is_temperature_step(args: &str) -> bool {
    step_header(args).is_some_and(StepHeader::is_temperature)
}

pub(super) fn step_header(args: &str) -> Option<StepHeader<'_>> {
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
    pub(super) fn selects_temp_parameter(self) -> bool {
        self.explicit_param && self.name.eq_ignore_ascii_case("temp")
    }

    pub(super) fn is_temperature(self) -> bool {
        self.name.eq_ignore_ascii_case("temp") || self.name.eq_ignore_ascii_case("temper")
    }

    // SweepGrid requests the logarithmic count before START and STOP.
    fn position(self, operand: usize) -> usize {
        match self.kind {
            StepKind::Logarithmic(_) => (operand + 1) % 3,
            _ => operand - 1,
        }
    }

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
                let size = crate::limits::logarithmic(
                    previous.min(value),
                    previous.max(value),
                    first,
                    base,
                );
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
    // Keep the original SPICE spelling when regenerating singleton axes.
    pub(super) explicit_temp: bool,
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
    // Ranges must be regenerated from their operands, then checked against
    // the nominal shape before selecting this trial's ordinal.
    range: Option<String>,
    inputs: BTreeSet<String>,
    deferred: bool,
    defs: Defs,
    source: Option<SourceLine>,
    // Ranges have a fixed number of slots only after checking each CLI prefix.
    range_inputs: Vec<String>,
    ranges: BTreeMap<Vec<u64>, Vec<f64>>,
}

impl StepList {
    fn range_key(&self, coordinates: &Env) -> Vec<u64> {
        self.range_inputs
            .iter()
            .map(|name| coordinates[name].to_bits())
            .collect()
    }

    fn value(
        &self,
        slot: usize,
        count: usize,
        temperature: bool,
        mut operand: impl FnMut(&str, usize, bool) -> Result<f64>,
    ) -> Result<f64> {
        let Some(args) = &self.range else {
            return operand(&self.expressions[slot], slot, temperature);
        };
        // Reuse the scheduler's endpoint rounding, log scales and allocation
        // limits. A trial may move the points but cannot change their count.
        let header = step_header(args).ok_or("missing range header")?;
        let mut grid = if !temperature && header.name.eq_ignore_ascii_case("temp") {
            SweepGrid::with_parameter_temp()
        } else {
            SweepGrid::default()
        };
        let mut index = 0;
        let mut first = 0.;
        let mut previous = 0.;
        grid.take_card(".step", args, |raw| {
            index += 1;
            let position = header.position(index);
            operand(raw, position, temperature && position < 2)
                .and_then(|value| {
                    header.check_operand(index, value, first, previous, 1, 0)?;
                    if index == 1 {
                        first = value;
                    }
                    previous = value;
                    Ok(value)
                })
                .map_err(|e| zams_api::AmsError::ProtocolViolation(e.to_string()))
        })?;
        if grid.point_count() != count {
            return Err("statistical draw changed the sweep grid shape".into());
        }
        Ok(grid.axes()[0].1[slot])
    }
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
        self.trial_point(index, key, root, sources, coordinates, None)
    }

    fn trial_point(
        &self,
        index: usize,
        key: DrawKey,
        root: &Block<'_>,
        sources: &Sources,
        mut coordinates: Env,
        trial: Option<&Trial>,
    ) -> Result<Env> {
        if !self.lists.is_empty() && !root.cli_steps.is_empty() {
            let point = self.shape.coordinates(index)?;
            for name in root.cli_steps.keys() {
                coordinates.insert(name.clone(), point[name]);
            }
        }
        let bind = || {
            self.evaluate_lists(
                index,
                key.named(""),
                coordinates,
                trial.map(|t| (key, t)),
                |prefix, list| {
                    list.deferred
                        .then(|| sources.list_bindings(root, prefix, key))
                        .transpose()
                },
            )
        };
        match trial {
            Some(t) => t.guard(bind),
            None => bind(),
        }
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
                    if key == "temp" && self.shape.is_temperature("temper") {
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
                            (Some(left), Some(right)) => {
                                left.expressions == right.expressions
                                    && left.range == right.range
                                    && (left.range.is_none() || same_coordinates(x, y))
                            }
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
                if (trial.is_none() || list.range.is_none()) && !list.ranges.is_empty() {
                    let range = &list.ranges[&list.range_key(&coordinates)];
                    coordinates.insert(name.clone(), range[slot]);
                    continue;
                }
                if trial.is_none() && list.range.is_some() {
                    coordinates.insert(name.clone(), values[slot]);
                    continue;
                }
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
                    if let Some(&temp) = prefix.get("temp").filter(|_| {
                        self.shape.is_temperature("temp") && self.shape.is_temperature("temper")
                    }) {
                        prefix.insert("temper".into(), temp);
                    }
                    (Scope::point(prefix), key, trial)
                });
                let mut samples = None;
                let operand = |raw: &str, position, is_temp| {
                    functions.check_grid_calls(raw, &bindings.guards.functions)?;
                    let expr = functions.expression(raw)?;
                    grid_operand(&expr, is_temp, rng.grid_operand(name, position), &mut |k| {
                        resolve_with(k, defs, &mut bindings.params, rng, &mut |k| {
                            bindings
                                .guards
                                .check_param(k, self.shape.is_temperature(name))?;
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
                    })
                };
                list.value(slot, values.len(), self.shape.is_temperature(name), operand)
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
    declares_temp: bool,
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
        if unbound.contains("temp") && !root.parameter_temp {
            if !prefix.contains_key("temper") {
                unbound.insert("temper".into());
            }
            if root.params.defs.contains_key("temp") {
                unbound.remove("temp");
            }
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

pub(crate) const STUDY_GRID_CHANGED: &str = "from_test changed capture grid";

/// Axis cards retained after scheduling, for draws and study parameters.
struct TrialAxes {
    lines: Vec<SpiceLine>,
    resample: bool,
}

pub(super) struct GridPlan<'a> {
    defs: Cow<'a, Defs>,
    axes: Vec<(&'a str, &'a str, Option<&'a SourceLine>)>,
    rng: DrawKey<'a>,
    independent_temper: bool,
    temperature: SpiceTemperature,
}

pub(super) enum GridDialect {
    Spice,
    Spectre { independent_temper: bool },
}

// Mixed decks have already selected native arms and collected their defaults.
// Replay only the SPICE declarations, using the same unbound-axis checks as
// the plain reader. An undecided guard must not leak its fallback value.
pub(super) fn structural_parameters(
    defaults: &Defs,
    declarations: &crate::spectre::sampling::Hierarchy,
    step_parameters: BTreeSet<String>,
    prefix: Env,
) -> Result<Defs> {
    let root = Block {
        lines: declarations.lines.iter().collect(),
        step_parameters,
        ..Default::default()
    };
    let seed = DrawKey::default();
    let plan = GridPlan::from_lines(defaults, [], seed)?;
    let mut selected =
        plan.select_with_includes(&root, seed, prefix, Some(Replay::new(declarations)))?;
    selected
        .defs
        .retain(|k, _| !selected.guards.params.contains(k));
    Ok(selected.defs)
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
            GridDialect::Spice,
        )
    }

    pub(super) fn read(
        defaults: &'a Defs,
        cards: impl Iterator<Item = (&'a str, Option<&'a SourceLine>)>,
        rng: DrawKey<'a>,
        dialect: GridDialect,
    ) -> Result<Self> {
        let mut defs = Cow::Borrowed(defaults);
        let mut axes = Vec::new();
        // Spectre's top_defaults already selected the last setting across
        // both languages. Replaying only the SPICE cards would lose that order.
        let (mut temperature, independent_temper) = match dialect {
            GridDialect::Spice => (Some(SpiceTemperature::new(defaults, None)), false),
            GridDialect::Spectre { independent_temper } => (None, independent_temper),
        };
        for (text, at) in cards {
            let (cmd, args) = split(text);
            if cmd.eq_ignore_ascii_case(".step")
                || cmd.eq_ignore_ascii_case(".temp")
                    && !scalar_temperature(args, rng).map_err(|e| located_at(at, e))?
            {
                axes.push((cmd, args, at));
            } else if let Some(temperature) = &mut temperature {
                temperature
                    .hoist(&mut defs, cmd, args, true)
                    .map_err(|e| located_at(at, e))?;
            } else if cmd.eq_ignore_ascii_case(".temp") && !defs.contains_key("temp") {
                defs.to_mut().insert("temp".into(), "temper".into());
            }
        }
        Ok(Self {
            defs,
            axes,
            rng,
            independent_temper,
            temperature: temperature.unwrap_or_default(),
        })
    }

    pub(super) fn sweep_grid(
        &self,
        rows: Option<&crate::rows::RowAxis>,
        source_steps: BTreeSet<String>,
        defer_axes: bool,
    ) -> Result<StepGrid> {
        self.build(rows, None, source_steps, defer_axes, 0)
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
        self.select_with_includes(root, seed, coordinates, None)
    }

    fn select_with_includes(
        &self,
        root: &Block<'_>,
        seed: DrawKey,
        coordinates: Env,
        spectre_hierarchy: Option<Replay<'_>>,
    ) -> Result<GridDeclarations> {
        let mut data = Expansion {
            // A guard can need a step coordinate unavailable at grid creation.
            // Recheck the list operands in the fully selected point scope.
            collecting_temperature: true,
            seed,
            spectre_hierarchy,
            ..Default::default()
        };
        let mut scope = Scope::point(coordinates);
        if let Some(&temp) = scope.overrides.get("temp").filter(|_| !root.parameter_temp) {
            scope.overrides.insert("temper".into(), temp);
            if self.defs.contains_key("temp") {
                scope.overrides.remove("temp");
            }
        }
        scope.reset_to_overrides();
        let mut params = Parameters {
            defs: self.defs.as_ref().clone(),
            origins: root.params.origins.clone(),
        };
        let mut includes = IncludeSites::new();
        let mut state = Selection {
            declares_temp: root.params.origins.contains_key("temp"),
            temperature: self.temperature.clone(),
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
            declares_temp: state.declares_temp,
            defs: params.defs,
            functions: state.functions,
            guards: state.grid.unwrap(),
            sections,
        })
    }

    // Reuse the ordinary single-axis generator for linear and logarithmic
    // ranges, including endpoint rounding and allocation limits. Only cross
    // the CLI axes the range reads, never the full deck grid.
    fn set_ranges(
        &self,
        list: &mut StepList,
        args: &str,
        at: Option<&SourceLine>,
        size: usize,
        prior: usize,
    ) -> Result<()> {
        let mut inputs = SweepGrid::default();
        for &(cmd, args, _) in &self.axes {
            if cmd.eq_ignore_ascii_case(".step")
                && step_name(args).is_some_and(|name| list.inputs.contains(name))
            {
                // Generated --set cards contain canonical numeric literals.
                inputs.take_card(cmd, args, |s| {
                    zams_solve::expr::scalar(s).map_err(zams_api::AmsError::ProtocolViolation)
                })?;
            }
        }
        crate::limits::sweep("sweep", prior, size.saturating_mul(inputs.point_count()))?;
        for i in 0..inputs.point_count() {
            let point = inputs.coordinates(i)?;
            let key = list.range_key(&point);
            if list.ranges.contains_key(&key) {
                continue;
            }
            let mut defs = list.defs.clone();
            defs.extend(point.into_iter().map(|(name, x)| (name, x.to_string())));
            let plan = GridPlan {
                defs: Cow::Owned(defs),
                axes: vec![(".step", args, at)],
                rng: self.rng,
                independent_temper: self.independent_temper,
                temperature: self.temperature.clone(),
            };
            let grid = plan.sweep_grid(None, BTreeSet::new(), false)?;
            let (name, values) = &grid.shape.axes()[0];
            if values.len() != size {
                return Err(located_at(
                    at,
                    format!(".step {name}: range length changes across --set values, use LIST"),
                )
                .into());
            }
            list.ranges.insert(key, values.clone());
        }
        Ok(())
    }

    // Evaluate deferred temperature only when an axis actually reads it.
    // Row bindings select declarations but cannot bind ordinary grid parameters.
    fn build(
        &self,
        rows: Option<&crate::rows::RowAxis>,
        source: Option<(&Block<'_>, DrawKey)>,
        source_steps: BTreeSet<String>,
        defer_axes: bool,
        prior: usize,
    ) -> Result<(StepGrid, TemperaturePlan)> {
        let row_count = rows.map_or(1, |r| r.len());
        crate::limits::sweep("sweep", prior, row_count)?;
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
        let parameter_temp = source.is_some_and(|(root, _)| root.parameter_temp);
        let mut shared: Option<StepGrid> = None;
        for row in 0..row_count.max(1) {
            let mut grid = if self.independent_temper {
                SweepGrid::with_independent_temper()
            } else if parameter_temp {
                SweepGrid::with_parameter_temp()
            } else {
                SweepGrid::default()
            };
            let mut lists = BTreeMap::new();
            let mut statistical = false;
            // Use the first outer point to validate the grid and capture
            // parameter dependencies, including those reached through aliases.
            let cli_steps = source
                .map(|(root, _)| &root.cli_steps)
                .filter(|s| !s.is_empty());
            let mut outer: BTreeMap<String, (f64, bool)> = cli_steps
                .into_iter()
                .flatten()
                .map(|(name, &value)| (name.clone(), (value, false)))
                .collect();
            let mut selected = None;
            let mut selected_parameters = false;
            let coordinates = || -> Env {
                rows.into_iter()
                    .flat_map(|r| r.bindings(row))
                    .map(|(key, v)| (key.clone(), v))
                    .collect()
            };
            let mut explicit_temp = false;
            for &(cmd, args, at) in &self.axes {
                let mut parameters = parameters;
                let step = if cmd.eq_ignore_ascii_case(".step") {
                    step_header(args)
                } else {
                    None
                };
                explicit_temp |= step.is_some_and(StepHeader::selects_temp_parameter);
                let temperature = cmd.eq_ignore_ascii_case(".temp")
                    || step.is_some_and(|s| grid.is_temperature(&lowercase(s.name)));
                let mut defs = Cow::Borrowed(self.defs.as_ref());
                let mut guards = GridGuards::default();
                let mut constants = ScopedEnv::default();
                let mut temper_axis = None;
                let mut reads_parameter = false;
                // Even a single LIST can select an arm that redefines its own aliases.
                let nested = ((!outer.is_empty() || defer_axes)
                    && step.map_or(cli_steps.is_some(), |header| header.kind == StepKind::List))
                    || (defer_axes && cmd.eq_ignore_ascii_case(".temp"));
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
                    check_row_parameter(rows, k)?;
                    let axis = if !self.independent_temper
                        && !parameter_temp
                        && k == "temper"
                        && outer.contains_key("temp")
                    {
                        "temp"
                    } else {
                        k
                    };
                    if let Some(&(x, deferred)) = outer
                        .get(axis)
                        .filter(|_| k != "temp" || parameter_temp || !defs.contains_key(k))
                    {
                        // Keep the existing restrictions on deck-selected axes.
                        // A CLI list supplies a known coordinate even when its
                        // generated card follows the temperature list.
                        if (!nested || (step.is_none() && !defer_axes))
                            && !cli_steps.is_some_and(|s| s.contains_key(axis))
                        {
                            let (kind, alternative) = if step.is_some() {
                                ("range", "LIST")
                            } else {
                                ("list", ".step temp LIST")
                            };
                            return Err(format!(
                                "{kind} depends on .step-selected parameter {axis}, use {alternative}"
                            )
                            .into());
                        }
                        if axis == k {
                            list.deferred |= deferred;
                            list.inputs.insert(k.to_owned());
                        } else {
                            // Point selection binds the temper alias as well.
                            list.deferred = true;
                        }
                        return Ok(Some(x));
                    }
                    if nested || cli_steps.is_some() {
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
                        if nested || cli_steps.is_some() {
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
                let prefix = grid.point_count().saturating_mul(row_count);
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
                        let position = step.map_or(operand - 1, |h| h.position(operand));
                        let key = self
                            .rng
                            .grid_operand(step.map_or("temp", |h| h.name), position);
                        grid_operand(s, is_temp, key, &mut |k| {
                            reads_parameter = true;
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
                            if temperature
                                && !nested
                                && cli_steps.is_none()
                                && matches!(defs, Cow::Owned(_))
                                && defs.contains_key(k)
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
                    if defer_axes
                        && reads_parameter
                        && step.is_some_and(|h| h.kind != StepKind::List)
                    {
                        list.range = Some(expanded.to_string());
                    }
                    if !nested && !list.inputs.is_empty() {
                        // Cache only CLI dependencies. A trial can also need
                        // other prefix bindings to resample the range.
                        list.range_inputs.extend(list.inputs.iter().cloned());
                        self.set_ranges(&mut list, &expanded, at, values.len(), prior)?;
                    }
                    let retain = (defer_axes && nested) || list.range.is_some();
                    if !list.deferred && (retain || (nested && source.is_none())) {
                        list.inputs
                            .extend(rows.into_iter().flat_map(|r| r.parameters()).cloned());
                        list.inputs.extend(outer.keys().cloned());
                        list.defs = defs.into_owned();
                        if !self.independent_temper
                            && !parameter_temp
                            && list.inputs.contains("temp")
                        {
                            list.defs.insert("temper".into(), "temp".into());
                        }
                    }
                    if retain || list.deferred || !list.inputs.is_empty() {
                        if nested && list.expressions.len() != values.len() {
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
                explicit_temp,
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
    live: RefCell<HashMap<String, Expr>>,
    parsed: RefCell<HashMap<String, Expr>>,
    #[cfg(test)]
    hits: std::cell::Cell<usize>,
}

impl ExprCache {
    fn parse(&self, raw: &str, seed: DrawKey) -> Result<Expr> {
        self.cached(&self.parsed, raw, || parse_expression(raw, Some(seed)))
    }

    fn passive(&self, raw: &str, seed: DrawKey) -> Result<Expr> {
        self.cached(&self.live, raw, || {
            Expr::parse_live_with(raw, Some(seed), crate::expr::scalar, false)
        })
    }

    fn cached(
        &self,
        cache: &RefCell<HashMap<String, Expr>>,
        raw: &str,
        parse: impl FnOnce() -> Result<Expr>,
    ) -> Result<Expr> {
        if let Some(expr) = cache.borrow().get(raw) {
            #[cfg(test)]
            self.hits.set(self.hits.get() + 1);
            return Ok(expr.clone());
        }
        let expr = parse()?;
        // The parser embeds Gaussian samples and records frozen draw sites.
        if !statistical_expression(raw) {
            cache.borrow_mut().insert(raw.into(), expr.clone());
        }
        Ok(expr)
    }
}

#[derive(Default)]
struct Scope {
    // Solver names fold case. View paths retain the source spelling.
    view_path: String,
    spectre: bool,
    expressions: Rc<ExprCache>,
    stitched_probes: Option<Rc<BTreeSet<String>>>,
    // Extracted devices bypass the solver's hierarchy expansion.
    multiplier: f64,
    // A selected include can still declare m as a local parameter.
    pending_m: Option<statistics::Binding>,
    process_values: statistics::ProcessValues,
    // Keep the process center available through renamed call arguments.
    process_args: BTreeMap<String, statistics::Process>,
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
    // Instance arguments that are themselves statistical expressions.
    statistical_args: BTreeSet<String>,
    deferred_args: BTreeSet<String>,
    // A selected .param or include in the child can still declare these.
    alter_targets: BTreeSet<String>,
    // Undeclared SPICE arguments follow the caller through actual X calls,
    // including calls to a sibling definition in an enclosing scope.
    free_args: BTreeMap<String, Rc<std::cell::Cell<bool>>>,
    // A physical setting follows calls even when a local parameter
    // shadows the expression name temper.
    local_temp: Option<f64>,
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
        // A selected .param can shadow the sweep alias after an include or guard.
        if self.path.is_empty() && declarations.contains_key("temp") {
            self.overrides.remove("temp");
        }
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
    fn control_branch(&self, name: &str) -> String {
        self.path_to(&SpiceTemplate::branch_reference(name, |head| {
            self.instances.contains(head)
        }))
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
    // Behavioral inputs become circuit terminals before public probe names
    // are resolved. Bind literal dots just like pins, preserving encoded paths.
    fn behavior_probe(&self, expr: &Expr, globals: &BTreeSet<String>) -> Expr {
        let terminal = |name: &str| {
            // DSPF names containing ':' normally bind literally. Only
            // treat a tap found in a substituted cell as a relative path
            // when the first component names an instance in this scope.
            let stitched = self.stitched_probes.as_ref().is_some_and(|paths| {
                let name = lowercase(name);
                paths.contains(name.as_ref())
                    && name
                        .split_once('.')
                        .is_some_and(|(head, _)| self.instances.contains(head))
            });
            if name.contains('%') || stitched {
                self.probe_node(name, globals)
            } else {
                self.node(name, globals)
            }
        };
        match expr {
            Expr::Voltage(p, n) => Expr::Voltage(terminal(p), terminal(n)),
            Expr::Current(name) if name.contains('%') => {
                Expr::Current(self.path_to(&lowercase(name)))
            }
            Expr::Current(name) => Expr::Current(self.control_branch(name)),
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
        // SPICE devices replayed from Spectre must share the native reader's
        // literal-dot spelling, including when a child has the same name.
        if self.spectre && n.contains("\\.") {
            let label = n.replace("\\.", "%2e");
            return if globals.contains(n) {
                ScopedName::flat(&label)
            } else {
                ScopedName::flat(&self.path_to(&label))
            };
        }
        if globals.contains(n) {
            return ScopedName::flat(&zams_solve::escape_spice_name(n));
        }
        if n.split_once('.')
            .is_some_and(|(head, tail)| !tail.is_empty() && self.instances.contains(head))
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
    // Raw N cards also use $mfactor on other VBIC revisions.
    kind.eq_ignore_ascii_case("r3_cmc")
        || kind.eq_ignore_ascii_case("mosvar")
        || kind
            .get(..4)
            .is_some_and(|s| s.eq_ignore_ascii_case(zams_osdi::VBIC_GENERIC))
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
    visit_typed_model_params(kind, params, |key, expr| {
        if !parameter_name_start(key) || expr.contains(&"=") {
            return Err(format!("expected model parameter and value near {key}").into());
        }
        let key = key.to_ascii_lowercase();
        if !seen.insert(key.clone())
            && !(passive::model_kind(kind) == Some("R")
                && zams_solve::ResistorGeometry::is_offset(&key))
        {
            return Err(format!("duplicate model parameter {key}").into());
        }
        Ok(())
    })
    .map_err(|e| located(line, format!(".model {name}: {e}")).into())
}

// The model parser returns nonempty operands borrowed from the logical card.
fn model_value_span(card: &str, rhs: &[&str]) -> std::ops::Range<usize> {
    let offset = |s: &str| s.as_ptr().addr() - card.as_ptr().addr();
    let last = rhs.last().unwrap();
    offset(rhs[0])..offset(last) + last.len()
}

pub(super) fn replace_model_value(card: &str, param: &str, value: &str) -> Result<String> {
    let (kind, params) = model_parts(split(card).1);
    // Compare aliases only within their model family. In particular MOS PB
    // is not diode VJ, and PMOS VTH uses a different sign convention.
    let aliases: &[&str] = match (kind.to_ascii_lowercase().as_str(), param) {
        ("nmos" | "pmos" | "njf" | "pjf", "vto" | "vt0") => &["vto", "vt0"],
        ("nmos" | "pmos", "uo" | "u0") => &["uo", "u0"],
        ("d" | "diode", "mj" | "m") => &["mj", "m"],
        ("d" | "diode", "cjsw" | "cjp") => &["cjsw", "cjp"],
        ("d" | "diode", "ikf" | "ik") => &["ikf", "ik"],
        ("d" | "diode", "trs1" | "trs") => &["trs1", "trs"],
        ("d" | "diode", "tbv1" | "tcv") => &["tbv1", "tcv"],
        ("d" | "diode", "cj0" | "cjo" | "cj") => &["cj0", "cjo", "cj"],
        ("d" | "diode", "vj" | "pb") => &["vj", "pb"],
        _ => &[param],
    };
    let mut span = None;
    visit_typed_model_params(kind, params, |key, rhs| {
        // Leave any second occurrence intact for normal duplicate checking.
        if span.is_none() && aliases.iter().any(|name| key.eq_ignore_ascii_case(name)) {
            span = Some(model_value_span(card, rhs));
        }
        Ok(())
    })?;
    let mut text = card.to_owned();
    if let Some(span) = span {
        text.replace_range(span, value);
    } else {
        let end = card.trim_end().len() - usize::from(params.starts_with('('));
        text.insert_str(end, &format!(" {param}={value}"));
    }
    Ok(text)
}

fn visit_model_params(params: &str, visit: impl FnMut(&str, &[&str]) -> Result<()>) -> Result<()> {
    visit_typed_model_params("", params, visit)
}

fn visit_typed_model_params(
    kind: &str,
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
        visit_param_fields(
            group,
            |key| SpiceTemplate::is_ltra_flag(kind, key),
            &mut visit,
        )?;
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
    is_flag: impl Fn(&str) -> bool,
    mut visit: impl FnMut(&str, &[&str]) -> Result<()>,
) -> Result<()> {
    while let Some((&key, tail)) = rest.split_first() {
        // Preserve flag names as values in alternating pairs such as W off L 1u.
        if is_flag(key) && tail.first() != Some(&"=") {
            rest = tail;
            continue;
        }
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
    value(
        zams_solve::ModelToken::lex(expr).text(),
        env,
        seed.named("level"),
    )
    .map_err(|e| format!(".model {name}: invalid level expression {expr}: {e}").into())
}

fn foundry_kind(args: &str) -> Option<(&'static str, &str)> {
    let (kind, params) = model_parts(args);
    if let Some(module) = vbic_module(kind) {
        return Some((module, params));
    }
    let kind = ["nmos", "pmos", "npn", "pnp"]
        .into_iter()
        .find(|name| kind.eq_ignore_ascii_case(name))?;
    has_model_level(params).then_some((kind, params))
}

struct FoundryModel {
    descriptor: &'static str,
    params: OrderedParams,
    direct_vbic_level: Option<f64>,
}

impl FoundryModel {
    fn is_bipolar(&self) -> bool {
        self.is_vbic() || self.descriptor == "hicumL2va"
    }

    fn is_vbic(&self) -> bool {
        vbic_module(self.descriptor).is_some()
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
        // Direct VBIC descriptors may be used on Q as well as N cards.
        // Unlike NPN/PNP, the descriptor name does not specify polarity.
        if vbic_module(kind).is_some() {
            // Only routed NPN/PNP cards carry LEVEL as a fallback marker.
            // Defer a direct card's LEVEL until after descriptor selection.
            let direct_vbic_level = params
                .iter()
                .rev()
                .find(|(key, _)| key == "level")
                .map(|(_, expr)| eval(zams_solve::ModelToken::lex(expr).text()))
                .transpose()?;
            params.retain(|(key, _)| key != "level");
            for (key, _) in &mut params {
                if key == "selft" {
                    *key = "sw_et".into();
                }
            }
            return Ok(Some(Self {
                descriptor: kind,
                params,
                direct_vbic_level,
            }));
        }
        let Some((_, level)) = params.iter().rev().find(|(key, _)| key == "level") else {
            return Ok(None);
        };
        let level = eval(zams_solve::ModelToken::lex(level).text())?;
        let descriptor = match (kind, level) {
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
            ("npn" | "pnp", 9.) => VBIC_4T,
            _ => return Ok(None),
        };
        let polarity = if kind.starts_with('p') { "-1" } else { "1" };
        if !params.iter().any(|(k, _)| k == "type") {
            params.push(("type".into(), polarity.into()));
        }
        for (key, expr) in &mut params {
            match key.as_str() {
                "selft" if descriptor == VBIC_4T => *key = "sw_et".into(),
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
        Ok(Some(Self {
            descriptor,
            params,
            direct_vbic_level: None,
        }))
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

// Replayed model cards commonly share the same allocation. Otherwise
// compare ordered assignments exactly, including the sign of zero.
struct NumericFields<'a>(&'a [(String, f64)]);

impl Ord for NumericFields<'_> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        if std::ptr::eq(self.0, other.0) {
            return std::cmp::Ordering::Equal;
        }
        fn bits((key, value): &(String, f64)) -> (&str, u64) {
            (key, value.to_bits())
        }
        self.0.iter().map(bits).cmp(other.0.iter().map(bits))
    }
}
impl PartialOrd for NumericFields<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for NumericFields<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for NumericFields<'_> {}

// Compare the evaluated payload, including ordered assignments. In particular,
// compiled bins have only the type and bounds on their rendered stub.
#[derive(Eq, PartialEq, Ord, PartialOrd)]
struct ModelSpecializationKey<'a> {
    model_type: &'a str,
    numeric: NumericFields<'a>,
    strings: &'a [(String, String)],
    symbols: &'a [(String, u64)],
    temper: u64,
    tnom: u64,
    local_tnom: bool,
    scale: u64,
    bounds: Vec<(&'a str, u64)>,
    direct_vbic_level: Option<u64>,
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
            let expr = zams_solve::ModelToken::lex(&expr).text();
            if key.eq_ignore_ascii_case("version") || expr.parse::<f64>().is_ok() {
                return Ok(());
            }
            // Use the expression binder so function names, suffixes and the
            // parameter names on the left of '=' never become dependencies.
            let mut parsed = Expr::parse(expr)?;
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
        // The dependency cache keys only on parameter text. Bare LTRA
        // flags need the model kind to distinguish them from operands.
        if passive::model_kind(kind).is_some()
            || matches!(kind.to_ascii_lowercase().as_str(), "csw" | "w" | "ltra")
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
                // Keep untyped operands with their lexical bindings until the
                // selected descriptor has resolved their types.
                if slot.is_some_and(|i| {
                    native[i].strings.iter().any(|(k, text)| {
                        k != "version"
                            && inputs
                                .symbols
                                .iter()
                                .any(|(name, _)| zams_solve::expr::references_name(text, name))
                    })
                }) {
                    continue;
                }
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
                numeric: NumericFields(&card.numeric),
                strings: &card.strings,
                symbols: &inputs.symbols,
                temper: inputs.temper,
                tnom: inputs.tnom,
                local_tnom: inputs.local_tnom,
                scale: scale.to_bits(),
                bounds: routed.map_or_else(Vec::new, |r| numeric_bits(r.bounds.iter())),
                direct_vbic_level: routed.and_then(|r| r.direct_vbic_level).map(f64::to_bits),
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
            if line.text.starts_with('.') && aliases.contains_key(&i) {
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
    direct_vbic_level: Option<f64>,
    requires_descriptor: bool,
}

#[derive(Default)]
pub(super) struct ModelRouter {
    // Applied to M-card arguments during expansion, before model routing.
    pub geometry_scale: Option<f64>,
    pub selected_cells: Vec<BinCell>,
    pub instance_cells: BTreeMap<String, String>,
    pub bipolar_aliases: BTreeMap<String, String>,
    // A standalone MOS probe lacks the declaring subcircuit's simulator options.
    pub probe_tnom: BTreeMap<String, f64>,
    #[cfg(test)]
    wrapper_hits: usize,
    #[cfg(test)]
    bin_bindings: usize,
    cards: BTreeMap<String, RoutedCard>,
    folded_thermal: BTreeSet<String>,
    compiled: BTreeMap<String, Arc<zams_solve::ModelCard>>,
    opaque: BTreeMap<String, Vec<(String, String)>>,
    warnings: Arc<std::sync::Mutex<BTreeSet<String>>>,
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
        let schema = zams_solve::ModelSchema::new(model.descriptor, None, None);
        for (key, expr) in &model.params {
            let seed = seed.named(key);
            if BIN_BOUNDS.contains(&key.as_str()) {
                let x = scope.value(zams_solve::ModelToken::lex(expr).text(), seed)?;
                bounds.insert(key.clone(), x);
                write!(text, " {key}={x:e}")?;
            } else if key == "version" || schema.parameter(key).is_none() {
                write!(text, " {key}={expr}")?;
            } else {
                write!(text, " {key}={}", model_value(expr, &scope.env, seed)?)?;
            }
        }
        self.cards.insert(
            scope.name(name),
            RoutedCard {
                source: line.source.clone(),
                bounds,
                direct_vbic_level: model.direct_vbic_level,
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
        let libraries =
            Self::load_libraries_with_diagnostics(&requests, &Default::default(), |_, _| {}, json)?;
        Self::check_providers(&libraries)?;
        Ok(libraries)
    }

    pub(super) fn check_providers(libraries: &[Arc<zams_osdi::OsdiLibrary>]) -> Result<()> {
        for (i, library) in libraries.iter().enumerate() {
            library.check_registration(libraries[..i].iter().map(Arc::as_ref))?;
        }
        Ok(())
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
        #[cfg(all(test, not(target_os = "linux")))]
        zams_osdi::set_staging_directory(std::env::temp_dir());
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
                if crate::CLI_PROCESS.get().is_some()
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
                return Err(format!("{}: legacy bsim4va is unsupported. Build bsim4_ecl.osdi with crates/zams-osdi/pdk/prepare_bsim4_ecl.py and load it with --osdi", zams_osdi::diagnostic_path(path)).into());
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
            let bounds = deck.model_bin_bounds.get(name);
            // Bind direct N cards before analyses enumerate numeric inputs.
            // LEVEL and VERSION can be the only assignments. The descriptor
            // decides whether they are parameters or just SPICE selectors.
            if model.model_type == "bsimcmg_va"
                || model.model_type.eq_ignore_ascii_case("psp103")
                || bounds.is_some() && !model.is_mos1()
                || (!model.strings.is_empty()
                    || model
                        .numeric
                        .iter()
                        .any(|(key, _)| matches!(key.as_str(), "level" | "version")))
                    && libraries.iter().any(|lib| {
                        lib.model_names()
                            .any(|n| n.eq_ignore_ascii_case(&model.model_type))
                    })
            {
                cards.entry(name.clone()).or_insert_with(|| RoutedCard {
                    source: deck.model_origins.get(name).cloned(),
                    direct_vbic_level: None,
                    bounds: bounds.map_or_else(Env::new, |values| {
                        BIN_BOUNDS
                            .map(String::from)
                            .into_iter()
                            .zip(*values)
                            .collect()
                    }),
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
                .as_ref()
                .map(|loc| format!("{loc}: "))
                .unwrap_or_default();
            if let Some(descriptor) = crate::pdk::descriptor_alias(card, libraries) {
                card.model_type = descriptor.into();
            }
            let Some(lib) = libraries.iter().find(|lib| {
                lib.model_names()
                    .any(|n| n.eq_ignore_ascii_case(&card.model_type))
            }) else {
                // Direct cards can be native or await resolution after bin selection.
                if !routed.requires_descriptor {
                    continue;
                }
                // Leave both scopes intact for the solver's built-in BSIM4
                // qualification. A selected library missing its descriptor
                // is still a broken installation.
                let bsim4 = zams_cli::pdk_install::Engine::Bsim4;
                if bsim4.provides(&card.model_type)
                    && !deck.libraries.iter().any(|path| {
                        path.file_name()
                            .is_some_and(|name| name.eq_ignore_ascii_case(bsim4.filename()))
                    })
                {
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
            let descriptor = card.model_type.clone();
            if card.strings.iter().any(|(key, _)| key != "version") {
                deck.bind_descriptor(&name, lib, &descriptor, |warning| {
                    record_warning(&self.warnings, warning);
                })
                .map_err(|e| format!("{origin}model {name}: {e}"))?;
            }
            let card = deck.models.get_mut(&name).unwrap();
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
            if let Some(level) = routed.direct_vbic_level {
                card.numeric.push(("level".into(), level));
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
                    Err(OsdiError::StructuralParameter) => {
                        let source = routed.source.as_ref();
                        Err(Box::new(crate::outcome::CodedError {
                            exit: crate::outcome::Exit::Input,
                            code: "VAMS_STRUCTURAL_PARAMETER",
                            file: source.map_or_else(String::new, |s| s.file.display().to_string()),
                            line: source.map(|s| s.line),
                            object: format!("{name}.{key}"),
                            message: format!(".model {name} {descriptor} cannot override {key}, which determines a loop bound fixed at compile time"),
                            hint: "Change the parameter default in the Verilog-A source and recompile",
                        }))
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
    let token = zams_solve::ModelToken::lex(expr);
    if matches!(token, zams_solve::ModelToken::DQuoted(_))
        || matches!(token, zams_solve::ModelToken::Braced(s) if s.trim().starts_with('"'))
    {
        return Ok(format!("{:e}", value(token.text(), env, key)?));
    }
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
    // The native reader applies lexical TNOM to MOS1 (including an
    // omitted LEVEL). Leave higher-level models and routed cards alone.
    let mos = kind.eq_ignore_ascii_case("nmos") || kind.eq_ignore_ascii_case("pmos");
    if !mos && !materializes_local_tnom(kind) {
        local_tnom = None;
    }
    let compat_diode = diode::needs_lowering(kind, params);
    let model = split(args).0;
    let mut text = format!(".model {model} {kind}");
    let mut fields = Vec::new();
    visit_typed_model_params(kind, params, |name, rhs| {
        fields.push((name.to_owned(), rhs.join(" ")));
        Ok(())
    })?;
    let level = fields
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case("level"))
        .map(|(_, v)| model_level(model, v, env, key))
        .transpose()?;
    let family = kind.to_ascii_lowercase();
    let schema = zams_solve::ModelSchema::new(&family, level, None);
    for (spelling, expr) in fields {
        let name = spelling.to_ascii_lowercase();
        if name == "tnom" {
            local_tnom = None;
        }
        if compat_diode && diode::current_limit(&name) {
            // ngspice-47 does not apply these HSPICE reliability limits.
            value(
                zams_solve::ModelToken::lex(&expr).text(),
                env,
                key.named(&name),
            )?;
            let _ = writeln!(
                std::io::stderr(),
                "warning: {}",
                located(
                    line,
                    format!(
                        ".model {model}: ignoring unsupported diode limit {name} as in ngspice"
                    )
                )
            );
            continue;
        }
        write!(text, " {spelling}=")?;
        match name.as_str() {
            "version" => text.push_str(&expr),
            _ if schema.parameter(&name).is_none() => text.push_str(&expr),
            "level" => write!(text, "{}", level.unwrap())?,
            _ => text.push_str(&model_value(&expr, env, key.named(&name))?),
        }
    }
    if let Some(tnom) = local_tnom.filter(|_| !mos || level.is_none_or(|v| v == 1.)) {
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

type InspectBlock<'a> = dyn FnMut(Block<'_>) + 'a;

// A mixed deck binds scalar SPICE inductors before it resolves K cards.
// Keep the per-instance data that cannot be recovered from the emitted L/m.
#[derive(Default)]
pub(crate) struct SpiceWindings {
    multipliers: Env,
    nominals: BTreeMap<String, (f64, f64)>,
}

struct MeasurementDeclaration {
    analysis: String,
    is_param: bool,
}

#[derive(Default)]
struct Expansion<'a> {
    stitched_probes: Option<Rc<BTreeSet<String>>>,
    inspect: Option<&'a mut InspectBlock<'a>>,
    temperature_reset: Option<&'a crate::cards::ControlState>,
    hierarchy_warnings: Option<&'a std::sync::Mutex<BTreeSet<String>>>,
    parhier_global: Option<bool>,
    layout: Option<Box<BoundLayout>>,
    views: Option<Box<views::Resolver>>,
    control: Option<ControlSelection<'a>>,
    stitches: Option<&'a crate::rc::stitch::Origins>,
    device_edits: Option<&'a BTreeMap<String, crate::batch_plan::DeviceEdits>>,
    model_edits: Option<&'a BTreeMap<String, crate::batch_plan::DeviceEdits>>,
    edited: BTreeSet<String>,
    hb_spectrum: bool,
    dc_replaced: bool,
    sources: Sources,
    root_params: Option<Env>,
    list_bindings: Option<ListBindings>,
    scoped_saves: Vec<(String, String)>,
    current_multipliers: Env,
    winding_multipliers: Env,
    coupling_multipliers: Env,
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
    subcircuit_temperatures: Vec<f64>,
    temperature: Option<f64>,
    grid_temperature: Option<(&'a TemperaturePlan, usize)>,
    selected_temperature: SelectedTemperature,
    deferred_temperature_error: Option<String>,
    router: ModelRouter,
    bins: bins::Bins,
    scale: Option<f64>,
    waves: Option<&'a crate::spectre::pwl::Files>,
    pending_network: Option<&'a crate::rc::Network>,
    osdi_ports: Option<&'a OsdiPorts<'a>>,
    pins: Option<crate::rc::PinBindings<'a>>,
    extra: Vec<crate::devices::LocatedExtra>,
    batch_analysis: Option<&'a str>,
    transient_adjoint: Option<&'static str>,
    measurement_declarations: BTreeMap<String, Vec<MeasurementDeclaration>>,
    measures: Vec<Measure>,
    four: Vec<crate::four::Request>,
    soa: Vec<crate::soa::Monitor>,
    globals: BTreeSet<String>,
    serial: u64,
    // The instance limit ends every pass, even one that defers other errors.
    exhausted: bool,
    seed: DrawKey<'a>,
    // Only X calls enter this path. Re-rendering a block after include or
    // function selection is still the same invocation.
    active: Vec<(*const (), String)>,
    inputs: BTreeSet<PathBuf>,
    includes: IncludeSites,
    include_replay: Option<ExpansionReplay>,
    include_cache: Rc<RefCell<IncludeCache>>,
    model_cache: Option<ModelCache>,
}

// Spectre must check these names in their original case before handing
// terminals to the case-insensitive SPICE hierarchy.
pub(super) fn is_spice_ground(name: &str) -> bool {
    name == "0" || name.eq_ignore_ascii_case("gnd")
}

pub(crate) fn global_names(args: &str) -> impl Iterator<Item = String> + '_ {
    args.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|n| !n.is_empty() && !is_spice_ground(n))
        .map(str::to_ascii_lowercase)
}

// Only selected cards contribute. Ground aliases are already bound to node
// zero in every scope and never require a second expansion pass.
pub(super) fn global_nodes(lines: &[SpiceLine]) -> BTreeSet<String> {
    lines
        .iter()
        .filter(|line| line.text.trim_start().starts_with('.'))
        .filter_map(|line| {
            let (cmd, args) = split(&line.text);
            cmd.eq_ignore_ascii_case(".global").then_some(args)
        })
        .flat_map(global_names)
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
        scope.spectre = true;
        // The native deck has already evaluated the physical option. Either
        // temperature name in its parameters can be an independent declaration.
        scope.local_temp = Some(match deck.options.get("temp") {
            Some(temp) => crate::expr::scalar(temp)?,
            None => 27.,
        });
        if let Some(tnom) = deck.options.get("tnom") {
            scope.tnom = crate::expr::scalar(tnom)?;
        }
        // Native elaboration has already selected this point and any statistical
        // draws. Only expand the devices and observers omitted from its deck.
        let mut devices = Expansion {
            spectre_hierarchy: Some(Replay::new(hierarchy)),
            seed: self.seed,
            globals: global_nodes(&hierarchy.lines),
            // The native deck owns the resolved options, which are absent
            // from the subset of cards replayed for these devices.
            scale: deck
                .options
                .get("scale")
                .map(|s| crate::expr::scalar(s))
                .transpose()?,
            ..Default::default()
        };
        devices.render(&root, &[], scope, &mut Vec::new())?;
        // Mixed cards bypass finish_bins. Attach behavioral noise before
        // moving the remaining per-card overrides to the linear stamps.
        devices.finish_passive_metadata()?;
        self.rf
            .resistor_noise
            .append(&mut devices.rf.resistor_noise);
        self.rf.passive_tc.append(&mut devices.rf.passive_tc);
        self.rf
            .resistor_nominals
            .append(&mut devices.rf.resistor_nominals);
        self.initial = devices.initial;
        self.startup.capacitors = devices.startup.capacitors;
        self.extra.append(&mut devices.extra);
        self.rf.ports.append(&mut devices.rf.ports);
        self.rf
            .resistor_kelvin
            .append(&mut devices.rf.resistor_kelvin);
        self.rf
            .sensitivity_nominals
            .append(&mut devices.rf.sensitivity_nominals);
        self.measurement_declarations = devices.measurement_declarations;
        self.measures.append(&mut devices.measures);
        self.scoped_saves.append(&mut devices.scoped_saves);
        self.soa.append(&mut devices.soa);
        self.current_multipliers
            .append(&mut devices.current_multipliers);
        self.winding_multipliers
            .append(&mut devices.winding_multipliers);
        self.coupling_multipliers
            .append(&mut devices.coupling_multipliers);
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
        let selected = if let Some(temp) = swept_spice_temperature(root, coordinates) {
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
        // Resolve the circuit setting before evaluating device guards. A
        // single instantiated .temp can supply an otherwise absent setting.
        let swept = swept_spice_temperature(root, coordinates);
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
            if let Some(temp) = swept {
                declarations.selected_temperature.operating = Some(temp);
            } else if let [temp] = declarations.subcircuit_temperatures.as_slice() {
                declarations
                    .selected_temperature
                    .operating
                    .get_or_insert(*temp);
            }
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

    fn finish_passive_metadata(&mut self) -> Result<()> {
        for warning in std::mem::take(&mut self.passives.warnings) {
            if let Some(set) = self.hierarchy_warnings {
                record_warning(set, warning);
            } else {
                let _ = writeln!(std::io::stderr(), "warning: {warning}");
            }
        }
        self.rf.passive_tc.append(&mut self.passives.passive_tc);
        self.rf
            .resistor_nominals
            .append(&mut self.passives.resistor_nominals);
        self.rf
            .sensitivity_nominals
            .append(&mut self.passives.capacitor_nominals);
        for (name, noise) in std::mem::take(&mut self.passives.noise) {
            if let Some(model) = noise.resolve(
                self.scale.unwrap_or(1.),
                self.passives.legacy_resistor_offsets,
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
        Ok(())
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
        self.finish_passive_metadata()?;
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
        std::mem::take(&mut self.bins).render(out, self)?;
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
        let mut stepped = scope
            .path
            .is_empty()
            .then(|| self.sources.passive_value(&cmd))
            .flatten();
        let scalar = stepped.is_some()
            || args.contains('=')
            || dialect_expression(args)
            || behavioral_resistance(args)
            || scope.multiplier != 1.;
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
        // Spectre can declare an independent parameter named temper.
        let root = frames[0].scope;
        let circuit_temp = match root.local_temp {
            Some(temp) => temp,
            None => lookup(&root.env, "temper")?,
        };
        let ambient = scope.local_temp.unwrap_or(circuit_temp);
        let dtemp = if cmd.starts_with(['r', 'c']) || self.spectre_hierarchy.is_some() {
            take_passive_parameter(&mut fields, &["dtemp"])?
                .map(|s| scope.value(&s, seed.named("dtemp")))
                .transpose()?
        } else {
            None
        };
        let mut tracks_ambient = scope.local_temp.is_none();
        let dtemp = if cmd.starts_with('r') {
            match (dtemp, take_passive_parameter(&mut fields, &["temp"])?) {
                (Some(_), Some(_)) => {
                    return Err(format!("{cmd}: specify only one of temp and dtemp").into())
                }
                (None, Some(expr)) => {
                    tracks_ambient = false;
                    Some(scope.value(&expr, seed.named("temp"))? - ambient)
                }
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
        if cmd.starts_with('r') && temp != circuit_temp {
            self.rf
                .resistor_kelvin
                .insert(scope.name(&cmd), temp + 273.15);
        }
        let mut modeled_law = None;
        // A lone value can name a parameter even when a model has the same
        // name. Check before reducing explicit capacitor overrides to a model.
        let bare_parameter = try_model
            && fields
                .get(pin_count..)
                .and_then(SpiceTemplate::spice_passive_value)
                .is_some_and(|name| {
                    let name = lowercase(name);
                    env.contains_key(&name) && Frame::declaration(frames, &name).is_some()
                });
        if try_model && !bare_parameter {
            let mut binding = Cow::Borrowed(frames);
            let mut local;
            if dtemp.is_some() || scope.local_temp.is_some() {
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
                    capacitor::instance_override(&mut fields, pin_count, &binding, seed, stepped)?
                {
                    // The specialized declaration already holds this point's C.
                    stepped = None;
                    declaration = line;
                    declarations = BTreeMap::from([(name, &declaration)]);
                    binding.to_mut()[index].declarations = &declarations;
                }
            }
            match self.passives.bind(
                line,
                &fields,
                &binding,
                (self.seed, seed),
                (ic, stepped),
                self.ngspice,
            )? {
                Some(passive::Binding::Resistance { law, factor }) => {
                    modeled_law = Some((law, factor))
                }
                None => (),
                Some(passive::Binding::Geometry(text)) => {
                    if !tracks_ambient {
                        self.passives.passive_tc.remove(&scope.name(&cmd));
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
        if !scalar && !bare_parameter {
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
        let mut charge_or_flux = false;
        let mut storage_modifiers = false;
        let from_model = modeled_law.is_some();
        let (nominal, factor, m, tc1, tc2) = if let Some((law, factor)) = modeled_law {
            (law, factor, 1., 0., 0.)
        } else {
            let (pos, fields) = split_assignments(tail);
            let mut params = assignments(fields, cmd.starts_with(['c', 'l']))?;
            let key = match kind {
                "c" if params.contains_key("q") => "q",
                "l" if params.contains_key("flux") => "flux",
                _ => kind,
            };
            charge_or_flux = key != kind;
            if charge_or_flux && stepped.is_some() {
                return Err(format!(
                    "cannot .step {cmd} with a {key}= law directly, use .step param on a coefficient"
                )
                .into());
            }
            let nominal = match (params.remove(key), pos) {
                (Some(expr), []) => expr,
                (None, [_, ..]) => pos.join(" "),
                _ => return Err(format!("expected one {kind} value on {cmd}").into()),
            };
            // Even an explicit m=1 breaks a live C law in ngspice.
            storage_modifiers = !params.is_empty() || dtemp.is_some();
            let number = |expr: &str, key: &str| scope.value(expr, seed.named(key));
            let mut coefficient = |key| params.remove(key).map_or(Ok(0.), |s| number(&s, key));
            let tc1 = coefficient("tc1")?;
            let tc2 = coefficient("tc2")?;
            // Embedded L and capacitor IC replay use the same local TNOM
            // as scalar passives handled directly by the Spectre reader.
            let mut tnom = scope.tnom;
            if self.spectre_hierarchy.is_some() {
                if let Some(expr) = params.remove("tnom") {
                    tnom = check_temperature(number(&expr, "tnom")?)?;
                }
            }
            let m = params.remove("m").map_or(Ok(1.), |s| number(&s, "m"))?;
            if !m.is_finite() || m <= 0. {
                return Err(format!("{cmd}: m must be finite and positive").into());
            }
            if kind == "r" {
                if let Some(expr) = params.remove("noisy") {
                    if !binary_flag(number(&expr, "noisy")?)? {
                        self.passives.noise.insert(
                            scope.name(&cmd),
                            resistor::Noise::disabled(m * scope.multiplier, line),
                        );
                    }
                }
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
            let delta = temp - tnom;
            let factor = 1. + delta * (tc1 + delta * tc2);
            if !factor.is_finite() || factor <= 0. {
                return Err(format!(
                    "{cmd}: TC1/TC2 temperature factor must be finite and positive"
                )
                .into());
            }
            if tracks_ambient && (tc1 != 0. || tc2 != 0.) {
                self.rf
                    .passive_tc
                    .insert(scope.name(&cmd), (tc1 + 2. * delta * tc2) / factor);
            }
            (nominal, factor, m, tc1, tc2)
        };
        seed.audit_copies(&scope.name(&cmd), m);
        let terminals = || -> Result<[String; 2]> {
            terminal_fields(&pins.join(" "))
                .map(|s| scope.node(s, &self.globals))
                .collect::<Vec<_>>()
                .try_into()
                .map_err(|_| format!("expected two terminals on {cmd}").into())
        };
        let nominal = passive::stepped_value(&nominal, stepped)?;
        let behavioral = behavioral_resistance(nominal);
        if self.reference && (charge_or_flux || behavioral) {
            if charge_or_flux {
                return Err("Q/flux laws require the native solver".into());
            }
            // ngspice ignores scoped TNOM on behavioral R, drops C with M
            // and inverts its temperature factor. Keep the probes live and
            // apply the local correction once in the reference expression.
            let (label, scale) = match kind {
                "c" if self.ngspice && (storage_modifiers || scope.multiplier != 1.) => {
                    ("C", factor * m * scope.multiplier)
                }
                "l" if self.ngspice && (storage_modifiers || scope.multiplier != 1.) => {
                    ("L", factor / m / scope.multiplier)
                }
                "r" if self.ngspice
                    && (from_model || tc1 != 0. || tc2 != 0. || scope.multiplier != 1.) =>
                {
                    ("R", factor / m / scope.multiplier)
                }
                _ => return Ok(Some(line.text.clone())),
            };
            let mut expr = scope.expressions.passive(nominal, seed.named(kind))?;
            expr.bind(&mut |e| match e {
                Expr::Name(k) => Ok(Expr::Number(lookup(env, k)?)),
                // Only the winding's own current is split by its local m.
                Expr::Current(id) if kind == "l" && id == cmd.as_ref() => {
                    Ok(Expr::per_copy_current(id.clone(), m * scope.multiplier))
                }
                Expr::Current(id) => Ok(Expr::per_copy_current(id.clone(), scope.multiplier)),
                _ => Ok(e.clone()),
            })?;
            let law = reference_law(&expr)?;
            return Ok(Some(format!(
                "{cmd} {} {label}={{{law}*{scale:e}}}",
                pins.join(" ")
            )));
        }
        if charge_or_flux || (kind != "r" && behavioral) {
            if ic.is_some() {
                return Err(format!("unsupported ic on behavioral {cmd}").into());
            }
            let expr = if charge_or_flux {
                let draw = (self.transient_adjoint == Some("mismatch")).then(|| seed.named(kind));
                Expr::parse_live_with_seed(nominal, false, draw)?
            } else {
                scope.expressions.passive(nominal, seed.named(kind))?
            };
            let extra = storage::law(
                &cmd,
                terminals()?,
                expr,
                charge_or_flux,
                scope,
                &self.globals,
                (m, factor),
            )?;
            self.extra.push((extra, line.source.clone()));
            return Ok(None);
        }
        if kind == "r" && behavioral {
            let mut resistance = scope.expressions.passive(nominal, seed.named(kind))?;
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
            // The linear stamp reads any local temperature from resistor_kelvin.
            if resistance.independent(false) && !self.passives.noise.contains_key(&scope.name(&cmd))
            {
                let r = resistance.value(&[], 0.) * factor;
                if exact_linear_resistance(r) {
                    self.extra.push((
                        Extra::Resistor(scope.name(&cmd), [p, n], Resistance::Folded(r)),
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
        // Reduce local parallel copies to the effective value. The native
        // hierarchy reader applies any enclosing X multiplier separately.
        let x = scope.value(nominal, seed.named(kind))?;
        if m != 1. || factor != 1. || scope.multiplier != 1. {
            let scale = if kind == "c" {
                factor * m * scope.multiplier
            } else {
                factor / m / scope.multiplier
            };
            let nominals = if kind == "r" {
                &mut self.rf.resistor_nominals
            } else {
                &mut self.rf.sensitivity_nominals
            };
            nominals.insert(scope.name(&cmd), (x, scale));
        }
        let m = if self.ngspice {
            m * scope.multiplier
        } else {
            m
        };
        if kind == "l" && m != 1. {
            // Mixed-language expansion passes text to the native reader,
            // so let it scale both the inductance and the initial current.
            if self.ngspice || self.spectre_hierarchy.is_some() {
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
            let offset = root.tnom - scope.tnom + offset;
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
                Extra::Resistor(
                    scope.name(&cmd),
                    terminals()?,
                    Resistance::Card(x / scope.multiplier),
                ),
                line.source.clone(),
            ));
            return Ok(None);
        }
        let mut text = format!("{cmd} {} {x:e}", pins.join(" "));
        if kind == "r" && offset != 0. {
            self.resistor_syntax().emit(&mut text, offset)?;
        }
        if let Some(value) = ic.filter(|_| kind == "l" || self.ngspice) {
            // Parallel windings add their currents while capacitors share voltage.
            let value = if kind == "l" { value * m } else { value };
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
            if let Some(layout) = self.layout.as_mut() {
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
        let fields = comma_fields(fields)?;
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
            label: "source_value".into(),
            values,
            parameter: false,
        });
        Ok(())
    }
    // Reserve all selected names in this scope before folding any PARAM
    // expression. The reading pass enforces order and analysis membership.
    fn declare_measurement(&mut self, args: &str, scope: &Scope) {
        // As in Measure::parse_operands, '=' can separate the name and operation.
        let mut words = args
            .split(|c: char| c.is_whitespace() || c == '=')
            .filter(|s| !s.is_empty());
        if let (Some(analysis), Some(name), Some(op)) = (words.next(), words.next(), words.next()) {
            self.measurement_declarations
                .entry(scope.path_to(&name.to_ascii_lowercase()))
                .or_default()
                .push(MeasurementDeclaration {
                    analysis: analysis.to_ascii_lowercase(),
                    is_param: op.eq_ignore_ascii_case("param"),
                });
        }
    }

    fn measure(
        &mut self,
        args: &str,
        scope: &Scope,
        number: crate::expr::NumberParser,
        origin: Option<&SourceLine>,
    ) -> Result<()> {
        if let Some(analysis) = self.batch_analysis.filter(|_| scope.path.is_empty()) {
            let target = lowercase(split(args).0);
            if crate::measure::declaration_only(&target, analysis) {
                return Ok(());
            }
        }
        let ac = split(args).0.eq_ignore_ascii_case("ac");
        let parse_par = |body: &str| -> Result<Expr> {
            let mut expr = Expr::parse_par(body.trim(), number, ac)?;
            expr.bind(&mut |term| match term {
                Expr::Name(key) => Ok(Expr::Number(lookup(&scope.env, key)?)),
                _ => Ok(scope.behavior_probe(term, &self.globals)),
            })?;
            // Signed live pwr is a device transfer law. Observe its incremental
            // response, but leave arithmetic between phasors in the measurement.
            if ac {
                expr.bind_ac_powers(&mut |law| {
                    let local = format!("__meas_par_{}_{}", self.measures.len(), self.extra.len());
                    let node = scope.probe_node(&local, &self.globals);
                    self.extra.push((
                        Extra::Behavior {
                            name: scope.name(&format!("b{local}")),
                            p: node.clone(),
                            n: "0".into(),
                            kind: crate::devices::BehaviorKind::Measurement,
                            expr: law,
                            td: None,
                        },
                        None,
                    ));
                    Expr::Voltage(node, "0".into())
                });
            }
            Ok(expr)
        };
        let declarations = &self.measurement_declarations;
        let measures = &self.measures;
        let mut m = Measure::parse_with_roles(
            args,
            |s| scope.probe_node(s, &self.globals),
            |s| scope.path_to(&s.to_ascii_lowercase()),
            parse_par,
            |analysis, name| {
                let key = self
                    .seed
                    .named(&scope.path)
                    .named("meas")
                    .named(analysis)
                    .named(name);
                let analysis = analysis.to_owned();
                let is_reading = move |k: &str| {
                    let path = scope.path_to(k);
                    // A PARAM in this analysis shadows a deck parameter only
                    // after it runs. Other declarations always reserve the name.
                    measures
                        .iter()
                        .any(|m| m.analysis == analysis && m.name == path)
                        || declarations.get(&path).is_some_and(|cards| {
                            cards.iter().any(|c| c.analysis != analysis || !c.is_param)
                        })
                };
                move |clause, role, s| {
                    let seed = key.named(clause).named(role);
                    // Leave readings for the reporting pass, even when
                    // the whole PARAM expression could otherwise be folded.
                    let expr = measurement_expr(s, Some(seed), number)?;
                    eval_constant(expr, s, &mut |k| {
                        if role == "param" && is_reading(k) {
                            return Err("measurement requires runtime evaluation".into());
                        }
                        lookup(&scope.env, k)
                    })
                }
            },
        )?;
        m.origin = origin.cloned();
        m.qualify(|name| scope.path_to(name));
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
        &mut self,
        block: &Block<'_>,
        coordinates: &Env,
        defaults: &Parameters,
        files: bool,
        selection: &Selection,
    ) -> Result<Parameters> {
        let mut scratch = Expansion {
            include_replay: self.include_replay.take(),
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
            temperature: selection.temperature.clone(),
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
        self.include_replay = scratch.include_replay;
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
        if let Some(context) = block.include_context {
            self.include_cache
                .borrow_mut()
                .syntax
                .inherit_context(context);
        }
        let mut protected = Cow::Borrowed(&block.alter_params);
        // Protect an explicit temp sweep, but let a selected .param temp
        // invalidate the alias created by a temper sweep.
        if self.spectre_hierarchy.is_some()
            && scope.path.is_empty()
            && scope.overrides.contains_key("temp")
            && !state.replaying_temper
        {
            protected.to_mut().insert("temp".into());
        }
        if block.changes.iter().any(|line| {
            let cmd = split(&line.text).0;
            cmd.eq_ignore_ascii_case(".param") || crate::cards::is_include(cmd)
        }) {
            let overrides =
                self.discover_alter(block, &scope.overrides, params, selected.is_some(), state)?;
            protected.to_mut().extend(overrides.defs.keys().cloned());
            state.declare(scope, params, overrides);
        }
        // Both direct and selected replacements are visible from the first
        // base guard. Replay the alternate cards last for ordinary edits.
        state
            .functions
            .hoist(block.changes.iter().copied(), &BTreeSet::new())?;
        state.alter_functions = state.functions.names();
        // spectre_root hoisted the last unconditional scalar and removed
        // earlier root scalars. Ignore included scalars until we reach the
        // same card, including across nested deferred files.
        state.pending_temperature = self.spectre_hierarchy.is_some() && state.explicit_temperature;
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
        if scope.path.is_empty() {
            state.control.select_sweeps(&mut sections);
        }
        for lines in &mut sections {
            state.control.apply_spice_overrides(lines);
        }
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

    fn load_include(&mut self, line: &SpiceLine, scope: &Scope) -> Result<Rc<ParsedInclude>> {
        let mut cache = self.include_cache.borrow_mut();
        let accounting = self.include_replay.get_or_insert_with(|| ExpansionReplay {
            budget: cache.eager.clone(),
            ..Default::default()
        });
        let Some(replay) = &mut self.spectre_hierarchy else {
            let ports =
                GroundPorts::new(|name| cache.syntax.hspice() && scope.ports.contains_key(name));
            return cache.select(line, accounting, ports);
        };
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let key = (
            origin.file.clone(),
            line.text.clone(),
            false,
            GroundPorts::default(),
        );
        if let Some(file) = cache.directives.get(&key) {
            return accounting.cached(line, file);
        }
        let mut cards = Cards::default();
        cards.lines = replay.include(split(&line.text).1.parse()?, &mut cards.inputs)?;
        let file = cache.parsed(cards)?;
        accounting.files.insert(Rc::as_ptr(&file));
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
                    let file = self.load_include(line, scope)?;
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
        state.declare(scope, params, parameters(forward));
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
            // While discovering an axis, defer predicates that read it
            // (including through aliases), not independent declarations
            // that can supply its bounds later in the deck.
            let pending = state.batch_axes.is_some() && state.grid.is_some();
            let reset = self
                .temperature_reset
                .filter(|_| selected.is_some() && scope.path.is_empty());
            let active = self.select_line(
                &mut conditions,
                &cmd,
                line,
                selected.is_none() || pending,
                || {
                    if let Some(control) = reset {
                        let mut bindings = Cow::Borrowed(&*params);
                        if !state.functions.is_empty() {
                            state.functions.parameters(bindings.to_mut())?;
                        }
                        control.check_temperature_expression(
                            &state.functions.expression(args)?,
                            &bindings.defs,
                        )?;
                    }
                    state.predicate(args, params, scope, seed)
                },
            )?;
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
            if cmd == ".spectre_axis" {
                if let (Some((axes, sets)), Some(origin)) = (state.batch_axes, &line.source) {
                    if !axes.contains(origin) {
                        let name = self
                            .spectre_hierarchy
                            .as_ref()
                            .ok_or("missing Spectre axis context")?
                            .axis_name(args.parse()?)?;
                        // The defaults pass has no coordinates yet, even for list --set.
                        if !protected.contains(&name) && !sets.contains(&name) {
                            let grid = state.grid.get_or_insert_with(GridGuards::default);
                            if name == "temp" {
                                grid.unbound.insert("temper".into());
                            }
                            grid.unbound.insert(name);
                            scope.reset_to_overrides();
                        }
                    }
                }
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
                if (self.control.is_some() || self.inspect.is_some())
                    && line.text == crate::cards::RUN
                    && scope.path.is_empty()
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
                        let declarations = Parameters::parse(args, line)?;
                        if !self.collecting_temperature && selected.is_some() {
                            declarations.check_replaced(protected)?;
                        }
                        let mut declarations = parameters(declarations);
                        if guard_depth > 0 {
                            shadowed.extend(declarations.defs.keys().cloned());
                        } else {
                            declarations.retain(|name| shadowed.contains(name));
                        }
                        if let Some(grid) = &mut state.grid {
                            grid.params.retain(|k| !declarations.defs.contains_key(k));
                        }
                        state.declare(scope, params, declarations);
                    }
                } else {
                    if cmd == ".temp" && state.pending_temperature {
                        if !self.includes.is_empty() {
                            continue;
                        }
                        state.pending_temperature = false;
                    }
                    if let Some(temp) = operating_temperature(&cmd, args)
                        .map_err(|e| located(line, e))?
                        .filter(|_| cmd == ".temp" || !state.explicit_temperature)
                    {
                        if state.batch_axes.is_some() && cmd == ".temp" {
                            state.explicit_temperature = true;
                        }
                        let mut temperatures = Defs::new();
                        if self.spectre_hierarchy.is_some() && scope.path.is_empty() {
                            if !scope.overrides.contains_key("temp") {
                                if state.temperature.declared.is_none() {
                                    temperatures.insert("temper".into(), temp.clone());
                                }
                                if state.spectre_temp_alias {
                                    temperatures.insert("temp".into(), temp);
                                }
                            }
                        } else {
                            state.temperature.bind(
                                &mut temperatures,
                                &cmd,
                                temp,
                                scope.path.is_empty() && !params.defs.contains_key("temp"),
                            );
                        }
                        if !temperatures.is_empty() {
                            scope.declare(params, parameters(Parameters::at(temperatures, line)));
                        }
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
                match self.load_include(line, scope) {
                    // The effective override may disable this guard. Report
                    // file errors only if the replay really selects the site.
                    Err(_)
                        if state.discovering_alter
                            && !self
                                .include_replay
                                .as_ref()
                                .is_some_and(|r| r.budget.exceeded) =>
                    {
                        continue
                    }
                    result => result?,
                }
            };
            selected.push((key.clone(), file.clone()));
            self.includes.push((key, file.clone()));
            self.inputs.extend(file.inputs.iter().cloned());
            if !self.collecting_temperature {
                file.params.check_replaced(protected)?;
            }
            let defaults = parameters(file.params.clone());
            shadowed.extend(defaults.defs.keys().cloned());
            if let Some(grid) = &mut state.grid {
                grid.params.retain(|k| !defaults.defs.contains_key(k));
            }
            state.declare(scope, params, defaults);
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
        let stitched_probes = self.stitched_probes.take();
        let scope = || Scope {
            stitched_probes: stitched_probes.clone(),
            ..Scope::point(coordinates.clone())
        };
        self.pending_network = network;
        self.render(root, &[], scope(), out)?;
        // A conditional or deferred include may supply the transient analysis.
        if preserve_transient_names
            && out.iter().any(|line| {
                let (cmd, args) = split(&line.text);
                SpiceTemplate::spice_card_name(cmd, args).eq_ignore_ascii_case(".tran")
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
            || !self.scoped_saves.is_empty()
            || !self.rf.hb_readouts.is_empty()
            || self.rf.osc_probe.is_some()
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
                batch_analysis: self.batch_analysis,
                transient_adjoint: self.transient_adjoint,
                layout: self.layout.as_ref().map(|l| BoundLayout::new(l.fold)),
                include_cache: self.include_cache.clone(),
                include_replay: self.include_replay.take(),
                model_cache: self.model_cache.as_ref().map(|_| ModelCache::default()),
                root_params: self.root_params.as_ref().map(|_| Env::new()),
                sources: std::mem::take(&mut self.sources),
                hb_spectrum: self.hb_spectrum,
                dc_replaced: self.dc_replaced,
                temperature: self.temperature,
                grid_temperature: self.grid_temperature,
                control: self.control.take(),
                stitches: self.stitches,
                device_edits: self.device_edits,
                model_edits: self.model_edits,
                statistics: self.statistics,
                seed: self.seed,
                waves: self.waves,
                reference: self.reference,
                ngspice: self.ngspice,
                reference_instance: self.reference_instance.take(),
                pending_network: network,
                osdi_ports: self.osdi_ports,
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
        scope.free_args.retain(|name, used| {
            if b.params.defs.contains_key(name) {
                // A selected declaration accepts an override on this call,
                // but shadows an argument inherited from an earlier caller.
                if scope.overrides.contains_key(name) || b.self_defaults.contains(name) {
                    used.set(true);
                }
                return false;
            }
            if b.reads_parameter(name) {
                used.set(true);
            }
            !used.get()
        });
        if let Some((path, definition)) = &mut self.reference_instance {
            if scope.path == *path {
                definition.clone_from(&scope.definition);
            }
        }
        // The root injects the settled temperature once. Descendants
        // inherit it through their caller unless they bind a local card.
        let point_temperature = self.temperature.filter(|_| outer.is_empty());
        let injected_temper = point_temperature.is_some()
            && !scope.overrides.contains_key("temper")
            && !b.params.defs.contains_key("temper");
        if let Some(temp) = point_temperature {
            scope.overrides.insert("temper".into(), temp);
        }
        // Keep the physical coordinate when an embedded SPICE parameter
        // shadows the expression name. Native temp remains a sweep target.
        if outer.is_empty()
            && !b.parameter_temp
            && b.params.spice_temp(self.spectre_hierarchy.as_ref())
        {
            if let Some(temp) = scope.overrides.remove("temp") {
                scope.overrides.entry("temper".into()).or_insert(temp);
            }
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
                // Function and include selection can re-enter this scope with
                // its overrides already installed. Only the caller can collide.
                if let Some(value) = scope.env.inherited(&name) {
                    match self.parhier_global {
                        Some(true) => {
                            scope.overrides.insert(name, *value);
                        }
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
        let spectre_root = outer.is_empty() && self.spectre_hierarchy.is_some();
        let mut spectre_ambient = None;
        let mut temperature_card = None;
        let mut temperature = SpiceTemperature::new(&defaults, scope.env.inherited("temper"));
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
            if spectre_root {
                let mut options = temperature_options(cmd, args).map_err(|e| located(line, e))?;
                if let Some(expr) = options.remove("temp") {
                    spectre_ambient = Some((line, expr));
                }
                if let Some(expr) = options.remove("tnom") {
                    tnom = Some((line, expr));
                }
                continue;
            }
            let (has_temp, nominal) = temperature
                .hoist(&mut defaults, cmd, args, outer.is_empty())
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
        if spectre_root {
            // Keep the option outside the parameter namespace. Its expression
            // can itself depend on an authored temp.
            let defs = defaults.to_mut();
            let ambient = spectre_ambient
                .as_ref()
                .map_or("27", |(_, expr)| expr.as_str());
            defs.entry("temp".into()).or_insert_with(|| ambient.into());
            // A swept temp replaces the option. Otherwise an authored temp
            // must not capture temper, even when selected by a later guard.
            defs.entry("temper".into()).or_insert_with(|| {
                if !b.parameter_temp && scope.overrides.contains_key("temp") {
                    "temp".into()
                } else {
                    ambient.into()
                }
            });
            crate::spectre::expression_temperatures(
                defs,
                tnom.as_ref().map(|(_, expr)| expr.as_str()),
            );
        }
        for k in defaults.keys() {
            scope.env.hide(k);
        }
        let deferred_source = outer.is_empty() && self.sources.bind(b, &mut scope);
        let inherited = outer
            .last()
            .and_then(|frame| frame.block.functions.as_ref());
        if self.inspect.is_some()
            || deferred_source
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
            // Replay guards when selection changes a bare step's namespace
            // or establishes that a Spectre temper sweep controls temp.
            let reverse_sweep = spectre_root
                && !b.params.defs.contains_key("temp")
                && !scope.overrides.contains_key("temp")
                && scope.overrides.contains_key("temper")
                && temperature.declared.is_none();
            let initial = (deferred_source || reverse_sweep).then(|| {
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
                let previous = initial
                    .as_ref()
                    .map(|_| scope.overrides.keys().cloned().collect::<Vec<_>>());
                // Keep the hoisted scalar's precedence while guards and
                // deferred includes replay options in source order.
                let mut state = Selection {
                    temperature: temperature.clone(),
                    spectre_temp_alias: spectre_root && !b.params.defs.contains_key("temp"),
                    replaying_temper: reverse_sweep && scope.overrides.contains_key("temp"),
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
                // Replay binds the selected temperature card again. Only an
                // authored parameter should participate in parhier resolution.
                if state.spectre_temp_alias {
                    defs.defs.remove("temp");
                    defs.origins.remove("temp");
                }
                if (!outer.is_empty() || spectre_root) && state.temperature.declared.is_none() {
                    defs.defs.remove("temper");
                    defs.origins.remove("temper");
                }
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
                block.requested = b.requested;
                block.parameter_temp = b.parameter_temp;
                block.dc_replaced = b.dc_replaced;
                block.dc_resistors.clone_from(&b.dc_resistors);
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
                // First select with the original option. When neither name
                // is declared, replay guards with the temper coordinate
                // visible as temp. A declaration on replay breaks the alias.
                if reverse_sweep {
                    if state.spectre_temp_alias && state.temperature.declared.is_none() {
                        resolved
                            .overrides
                            .insert("temp".into(), coordinates["temper"]);
                    } else if state.replaying_temper {
                        let name = if state.spectre_temp_alias {
                            "temper"
                        } else {
                            "temp"
                        };
                        return Err(located_at(
                            defs.origins.get(name).and_then(Option::as_ref),
                            format!(
                                "conditional {name} declaration depends on its own sweep alias"
                            ),
                        )
                        .into());
                    }
                }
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
            if let Some(control) = self.temperature_reset.filter(|_| outer.is_empty()) {
                for line in &b.parameter_steps {
                    if let Some(step) = step_header(split(&line.text).1) {
                        let operands = match &block.functions {
                            Some(functions) => functions.expression(step.operands)?,
                            None => Cow::Borrowed(step.operands),
                        };
                        control.check_temperature_expression(&operands, &defs.defs)?;
                    }
                }
            }
            if let Some(visit) = &mut self.inspect {
                block.params = defs;
                visit(block);
                return Ok(subcircuits::Rendered {
                    multiplier: None,
                    reusable: false,
                });
            }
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
                        && sources::checked_step_target(&block, &name, line)?
                            == sources::StepTarget::Parameter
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
            if injected_temper {
                // Re-enter with the original arguments. The selected scope
                // installs the operating temperature itself.
                scope.overrides.remove("temper");
            }
            let rendered = self.render(&block, outer, scope, out)?;
            self.includes.truncate(depth);
            return Ok(rendered);
        }
        // Keep the implicit default out of the declarations carried through
        // selection so it cannot be mistaken for a user .param temper.
        let implicit_temper =
            outer.is_empty() && !b.params.defs.contains_key("temper") && temperature_card.is_none();
        if let Some(replay) = self.spectre_hierarchy.as_mut().filter(|_| outer.is_empty()) {
            // A block without deferred declarations skips the selection loop.
            // A temper sweep sets the ambient even when temp has its own value.
            replay.swept_temperature = if implicit_temper {
                swept_spice_temperature(b, &scope.overrides)
            } else {
                scope
                    .overrides
                    .get("temp")
                    .filter(|_| !b.parameter_temp)
                    .copied()
            };
            if !b.params.defs.contains_key("temp") {
                if let Some(temp) = replay.swept_temperature {
                    scope.overrides.insert("temp".into(), temp);
                }
            }
        } else if implicit_temper {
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
        if !self.collecting_temperature {
            self.seed.audit_scope(&scope, &defaults, &b.name);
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
        if !self.collecting_temperature {
            b.params.check_replaced(scope.overrides.keys())?;
        }
        scope.apply_overrides();
        if let Some(line) = temperature_card {
            let temp = resolve("temper", &defaults, &mut scope.env, scope_key)
                .and_then(check_temperature)
                .map_err(|e| located(line, format!("{}: {e}", split(&line.text).0)))?;
            if !outer.is_empty() {
                if self.ngspice && !self.collecting_temperature {
                    return Err(located(
                        line,
                        "ngspice applies subcircuit temperature directives globally",
                    )
                    .into());
                }
                scope.local_temp = Some(temp);
                // The selected root includes guarded .param declarations.
                // Only an unset root can inherit a lone subcircuit .temp.
                if self.collecting_temperature
                    && temperature.explicit
                    && !outer[0].block.params.defs.contains_key("temper")
                {
                    self.subcircuit_temperatures.push(temp);
                }
            }
        }
        // The native hierarchy binds a scoped option to both temper and the
        // ambient used to stamp every device. A local .param alone only binds
        // expressions. The circuit fallback has already been selected above.
        let scoped_temperature = temperature_card.filter(|_| !outer.is_empty());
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
                if let Some(line) = scoped_temperature.filter(|_| k == "temper") {
                    out.push(SpiceLine {
                        text: format!(".option temp={x:e}"),
                        source: line.source.clone(),
                    });
                    continue;
                }
                // Replaying the implicit default as a root declaration would
                // turn it into an explicit device temperature on the second pass.
                if k == "temper" && implicit_temper && !scope.overrides.contains_key(k) {
                    continue;
                }
                // The native reader installs these from the replayed options.
                // Emitting them as constants would freeze later overrides.
                if spectre_root
                    && matches!(k.as_str(), "temp" | "tnom")
                    && !b.params.defs.contains_key(k)
                    && !scope.overrides.contains_key(k)
                {
                    continue;
                }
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
        if let Some(replay) = self
            .spectre_hierarchy
            .as_ref()
            .filter(|_| outer.is_empty() && scope.local_temp.is_none())
        {
            scope.local_temp = Some(match (replay.swept_temperature, spectre_ambient) {
                (Some(point), _) => check_temperature(point)?,
                (None, Some((line, expr))) => scope
                    .value(&expr, scope_key.named("temp"))
                    .and_then(check_temperature)
                    .map_err(|e| located(line, e))?,
                (None, None) => 27.,
            });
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
        if let Some(layout) = self.layout.as_mut() {
            layout.mismatch |= scope.env.get("mc_mm_switch").is_some_and(|x| *x != 0.);
        }
        if let Some(layout) = self.layout.as_mut().filter(|layout| layout.fold) {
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
        if !self.collecting_temperature {
            if let Some(stitches) = self.stitches {
                stitches.check_passives(&b.name, |expr| bound_value(expr, &scope.env))?;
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
            } else if !spectre_root
                && (b.params.defs.contains_key("temper") || scope.overrides.contains_key("temper"))
            {
                bound_temperature = scope.env.get("temper").copied();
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
        // Patch the winning root declarations before either model binding
        // or device rendering reads them. Local models keep their own scope.
        let mut replacements = Vec::new();
        let mut selected;
        let lines = if let Some(edits) = self.model_edits.filter(|_| outer.is_empty()) {
            selected = lines.clone();
            for (name, edit) in edits {
                let index = lines
                    .iter()
                    .position(|line| {
                        let (cmd, args) = split(&line.text);
                        cmd.eq_ignore_ascii_case(".model")
                            && split(args).0.eq_ignore_ascii_case(name)
                    })
                    .ok_or_else(|| edit.missing(name))?;
                let line = bins::Card::materialize_for_edit(lines[index], &b.bin_cards);
                replacements.push((index, edit.apply_model(line)?));
            }
            for (index, line) in &replacements {
                selected[*index] = line;
            }
            &selected
        } else {
            lines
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
            if cmd.eq_ignore_ascii_case(".meas") || cmd.eq_ignore_ascii_case(".measure") {
                self.declare_measurement(args, &scope);
            } else if !self.collecting_temperature && cmd.eq_ignore_ascii_case(".model") {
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
            if scope.multiplier != 1. {
                self.rf
                    .parasitic_multipliers
                    .insert(scope.path.clone(), scope.multiplier);
            }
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
        // An alternate .ic or .nodeset overrides only the nodes it names,
        // and only for that directive. Keep conflicts within the alternate.
        let mut replaced = BTreeMap::new();
        let mut alternate = BTreeSet::new();
        for line in &b.changes {
            let (cmd, args) = split(&line.text);
            let cmd = lowercase(cmd);
            if matches!(cmd.as_ref(), ".ic" | ".nodeset")
                && lines.iter().any(|l| std::ptr::eq(*l, *line))
            {
                alternate.insert(std::ptr::from_ref(*line));
                let nodes = replaced.entry(cmd.clone()).or_insert_with(BTreeSet::new);
                initial::targets(&cmd, args, |node, _| {
                    nodes.insert(scope.probe_node(node, &self.globals));
                    Ok(())
                })
                .map_err(|e| located(line, e))?;
            }
        }
        let mut conditions = SpiceConditions::default();
        let mut elements = ElementNames::default();
        let mut single = b.requested;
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
        let cards = crate::cards::parasitics::scoped(
            lines,
            &|tag| {
                scope
                    .ports
                    .keys()
                    .chain(&self.globals)
                    .any(|s| s.contains(tag))
                    || self.spectre_hierarchy.as_ref().is_some_and(|layout| {
                        lines
                            .iter()
                            .filter_map(|line| layout.marker_text(&line.text))
                            .any(|text| text.to_ascii_lowercase().contains(tag))
                    })
            },
            &mut |line| {
                let Some(pins) = &mut self.pins else {
                    return Ok(None);
                };
                let name = scope.name(split(&line.text).0);
                pins.bind_pair(line, &name, |node| {
                    scope.pin_owner(node, &self.globals).qualified()
                })
                .map_err(|e| located(line, e).into())
            },
        )?;
        for mut card in cards {
            // Return generated parts to native Spectre compilation, just like
            // explicit cards. PAT and L with IC or M still need this scope.
            if self.spectre_hierarchy.is_some()
                && matches!(card, Cow::Owned(_))
                && !crate::spectre::sampling::scoped_spice_card(&card.text)
            {
                out.push(card.into_owned());
                continue;
            }
            // Only normalize ambiguous SINE calls after scoped .func expansion.
            if possible_sine_function(&card.text) {
                normalize_sine_source(&mut card.to_mut().text);
            }
            let l = card.as_ref();
            let (cmd, args) = split(&l.text);
            let c = lowercase(SpiceTemplate::spice_card_name(cmd, args));
            // Spectre translation prefixes calls with a synthetic 'x'. Use
            // the same public path for argument draws and child defaults.
            let hierarchy = self.spectre_hierarchy.as_ref();
            let instance = hierarchy.and_then(|_| c.strip_prefix('x')).unwrap_or(&c);
            let public = hierarchy.and_then(|h| h.behavior_name(&c));
            let instance_name = scope.name(public.unwrap_or(instance));
            let key = self.seed.named(&instance_name);
            if !conditions
                .select(&c, || scope.value(args, scope_key.named(args)))
                .map_err(|e| located(l, e))?
            {
                continue;
            }
            if self.collecting_temperature && !c.starts_with('x') {
                if let Some(expr) = temperature_options(&c, args)?
                    .get("temp")
                    .filter(|_| outer.is_empty() && (c == ".temp" || !self.explicit_temperature))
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
            if c != ".tran" {
                single.check(&c, l.source.as_ref())?;
            }
            if b.dc_replaced && c == ".dc" {
                continue;
            }
            // The batch temperature pass can precede row selection. During
            // device binding a remaining table belongs to a non-root scope.
            if c == ".data" || crate::rows::data_reference(&c, args)?.is_some() {
                return Err(located(
                    l,
                    "a .data sweep requires the unconditional top level of the deck",
                )
                .into());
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
            // OFF can precede or follow a positional area. Remove it before
            // both control edits and pin binding count BJT operands.
            let without_off = instance::without_bjt_off(l, &frames).map_err(|e| located(l, e))?;
            let l = without_off.as_ref().unwrap_or(l);
            let bjt_area = |model: &str, area: &str| {
                let model = model.to_ascii_lowercase();
                Frame::model(&frames, &model).is_some() && scope.value(area, key).is_ok()
            };
            // Edit the selected instance after guard and .alter selection,
            // before parsing its device-specific positional and named fields.
            let name = if scope.path.is_empty() {
                c.as_ref()
            } else {
                &instance_name
            };
            let edited;
            let l = if let Some(changes) = self.device_edits.and_then(|edits| edits.get(name)) {
                self.edited.insert(name.to_owned());
                // A bare value can be a parameter. Only a matching model
                // in the selected instance's scope makes it a model name.
                edited = changes.apply_device(
                    l,
                    |kind, name| {
                        Frame::declaration(&frames, &name.to_ascii_lowercase())
                            .and_then(|(_, line)| {
                                passive::model_kind(model_parts(split(&line.text).1).0)
                            })
                            .is_some_and(|model| model.eq_ignore_ascii_case(kind))
                    },
                    bjt_area,
                )?;
                &edited
            } else {
                l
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
            // Generated parts already carry the parent's rebound terminals.
            let rebound = if let (Some(pins), Cow::Borrowed(_)) = (&mut self.pins, &card) {
                pins.bind(
                    l,
                    &instance_name,
                    |name| scope.pin_owner(name, &self.globals).qualified(),
                    |sub| find_cell(sub).map(|(_, child)| child.ports.as_slice()),
                    // Resolve the model before counting pins, including when
                    // it is followed by alternating parameter/value pairs.
                    |args| {
                        let count = mos_header(&c, args, &frames)?
                            .0
                            .len()
                            .checked_sub(1)
                            .ok_or("missing device model")?;
                        let names = self
                            .osdi_ports
                            .and_then(|ports| ports.get(instance_name.as_str()))
                            .copied();
                        Ok((count, names))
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
            // OFF was removed for pin binding and native elaboration. Keep
            // the start hint on the independent ngspice reference card.
            let restore_bjt_off = self.ngspice && without_off.is_some();
            let rendered = |mut text: String| {
                if restore_bjt_off {
                    text.push_str(" off");
                }
                SpiceLine {
                    text,
                    source: l.source.clone(),
                }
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
            if let Some(points) = file_points {
                let (text, local) = if c.starts_with('i') {
                    crate::cards::take_scalar_option(&l.text, "m")?
                } else {
                    (l.text.as_str().into(), None)
                };
                let source =
                    sources::Clauses::file(&c, split(&text).1).map_err(|e| located(l, e))?;
                let mut timing = assignments(&source.pwl_options, true)?;
                let mut option = |name| {
                    timing
                        .remove(name)
                        .map(|v| scope.value(&v, key.named(name)))
                        .transpose()
                };
                let repeat = option("r")?;
                let delay = option("td")?.unwrap_or_default();
                let [p, n] = source.pins;
                let ac = &source.ac;
                let dc = self
                    .sources
                    .file_bias(&c, &source.dc, &scope, key)
                    .map_err(|e| located(l, e))?;
                let (mag, phase) = if ac.is_empty() {
                    (0., 0.)
                } else {
                    ac_values(&ac[1..], &scope.env, key).map_err(|e| located(l, e))?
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
                        keep_waveform: self.sources.mode == SourceMode::Both,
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
            let port = if c.starts_with('p') && c != "pre_osdi" {
                Some(
                    crate::rf::spice_port(&c, a, |field, s| scope.value(s, key.named(field)))
                        .map_err(|e| located(l, e))?,
                )
            } else if sources::may_be_port(&c, a) {
                sources::voltage_port(&c, a, &scope, key).map_err(|e| located(l, e))?
            } else {
                None
            };
            if let Some(mut port) = port {
                // Parallel copies share one open-circuit drive. Use their
                // combined resistance for bias, AC, noise and wave references.
                port.z0 /= scope.multiplier;
                if port.source_ac.is_some() && scope.path.is_empty() {
                    if let Some(bias) = self.sources.passive_value(&c) {
                        port.dc = scope.value(bias, key).map_err(|e| located(l, e))?;
                    }
                }
                self.rf.ports.push(crate::rf::Port {
                    name: scope.name(&c),
                    origin: l.source.clone(),
                    pins: port.pins.map(|n| scope.node(&n, &self.globals)),
                    ..port
                });
                if self.reference {
                    out.push(l.clone());
                }
                continue;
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
            // Match native hierarchy selection before collecting UIC or
            // binding a DC list from a cell's test bench.
            if !outer.is_empty() && matches!(c.as_ref(), ".tran" | ".ac" | ".dc") {
                continue;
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
                    let mut text = layout
                        .bind_card(index, &scope.env, &scope.path, b.functions.as_deref())
                        .map_err(|e| located(l, e))?;
                    if let Some(pins) = &mut self.pins {
                        layout
                            .bind_pair(
                                index,
                                &mut text,
                                pins,
                                |name| scope.name(name),
                                |node| scope.pin_owner(node, &self.globals).qualified(),
                            )
                            .map_err(|e| located(l, e))?;
                    }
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
                ".tran" => {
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
                        if replaced.get(&c).is_some_and(|nodes| nodes.contains(&name))
                            && !alternate.contains(&std::ptr::from_ref(l))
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
                            .bind_card(
                                index.parse()?,
                                &scope.env,
                                &scope.path,
                                b.functions.as_deref(),
                            )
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
                    let mut statistical_args = BTreeSet::new();
                    let mut pending_m = None;
                    let mut process_args = BTreeMap::new();
                    let mut deferred_args = BTreeSet::new();
                    let mut arguments = statistics::Arguments::new(
                        &scope,
                        &defs,
                        key,
                        self.statistics,
                        native_call,
                    );
                    if !self.collecting_temperature && !native_call {
                        arguments.check_targets(edit.copied().flatten(), &sub, &child.params.defs);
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
                                if statistical_expression(&defs[name].1) {
                                    statistical_args.insert(name.clone());
                                }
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
                    let mut alter_targets = arguments.into_unmatched();
                    let mut free_args = scope.free_args.clone();
                    free_args.retain(|k, _| !overrides.contains_key(k));
                    let mut pending = Vec::new();
                    if edit.is_none() {
                        for name in std::mem::take(&mut alter_targets) {
                            let used = Rc::new(std::cell::Cell::new(false));
                            free_args.insert(name.clone(), used.clone());
                            pending.push((name, used));
                        }
                    }
                    drop(defs);
                    let path = instance_name;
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
                    if self.serial >= MAX_INSTANCES as u64 {
                        self.exhausted = true;
                        return Err(call_error(instance_limit_error()).into());
                    }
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
                        spectre: scope.spectre,
                        expressions: scope.expressions.clone(),
                        stitched_probes: scope.stitched_probes.clone(),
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
                        statistical_args,
                        deferred_args,
                        alter_targets,
                        free_args,
                        local_temp: scope.local_temp,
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
                        Err(e) if self.exhausted || e.is::<crate::outcome::CodedError>() => {
                            return Err(e)
                        }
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
                    if let Some((name, _)) = pending.iter().find(|(_, used)| !used.get()) {
                        return Err(located(
                            l,
                            format!(
                                "unknown parameter {name} on {} (instance {instance})",
                                child.name
                            ),
                        )
                        .into());
                    }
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
                    if let Some(m) = multiplier.filter(|_| !self.ngspice) {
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
                    let adjoint = match self.transient_adjoint {
                        Some("sens") => Some(crate::devices::TransientAdjoint::Sens),
                        Some("mismatch") => Some(crate::devices::TransientAdjoint::Mismatch(key)),
                        _ => None,
                    };
                    let mut extra = Extra::parse(
                        (&instance_name, &c, a, adjoint),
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
                                scope.control_branch(s)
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
                        |index, s| {
                            let value = scope.value(s, key.indexed(index as u64))?;
                            // G, F and behavioral current sources fold local M
                            // into the gain or expression before scope checks.
                            if index == crate::devices::SOURCE_M_INDEX
                                && c.starts_with(['g', 'f', 'b'])
                            {
                                key.audit_copies(&instance_name, value);
                            }
                            Ok(value)
                        },
                        |nominal, local| {
                            // F sums outputs as well as probe currents. H
                            // shares a voltage and only divides the probe.
                            let scale = match c.as_bytes()[0] {
                                b'g' => local * scope.multiplier,
                                b'h' => scope.multiplier.recip(),
                                _ => local,
                            };
                            if scale != 1. {
                                self.rf
                                    .sensitivity_nominals
                                    .insert(instance_name.clone(), (nominal, scale));
                            }
                        },
                    )
                    .map_err(|e| {
                        match e.downcast_ref::<crate::outcome::CliError>() {
                            Some(err) => err.0.error(located(l, &e)),
                            None => located(l, e).into(),
                        }
                    })?;
                    if let Extra::Mutual(name, ..) = &extra {
                        // Resolve K only after both winding multiplicities are known.
                        self.coupling_multipliers
                            .insert(name.clone(), scope.multiplier);
                    } else if (!self.reference || self.ngspice) && scope.multiplier != 1. {
                        // Branch currents in the reference are totals too. F
                        // cancels the two factors, H divides the control, and
                        // behavioral laws read each current per copy.
                        extra
                            .apply_multiplicity(scope.multiplier)
                            .map_err(|e| located(l, e))?;
                    }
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
                            let text = reference_source(&c, &extra, &l.text, &scope, key)
                                .map_err(|e| located(l, e))?;
                            out.push(rendered(text));
                        } else {
                            out.push(l.clone());
                        }
                    }
                    self.extra.push((extra, l.source.clone()));
                }
                // The original mixed-language card is replayed by its marker.
                ".temp" if self.spectre_hierarchy.is_some() => (),
                ".temp" => {
                    if scoped_temperature.is_none() {
                        bound_temperature = None;
                        out.push(rendered(format!(
                            ".temp {:e}",
                            lookup(&scope.env, "temper")?
                        )));
                    }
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
                        self.passives.legacy_resistor_offsets = !flag("res2dw", expr)?;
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
                    if options.contains_key("temp") && scoped_temperature.is_none() && !spectre_root
                    {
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
                    if scope.local_tnom
                        && matches!(
                            kind.to_ascii_lowercase().as_str(),
                            "nmos" | "pmos" | "bsim4" | "bsim4_ecl"
                        )
                    {
                        self.router.probe_tnom.insert(scope.name(&name), scope.tnom);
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
                        let text = format!(".model {name} {kind}");
                        let passive = kind.to_ascii_lowercase();
                        visit_model_params(model_parts(a).1, |key, fields| {
                            let key = key.to_ascii_lowercase();
                            if zams_solve::passive_parameter(&passive, &key).is_none()
                                && !resistor::VOLTAGE_COEFFICIENTS.contains(&key.as_str())
                            {
                                self.passives.warnings.insert(located(l, format!(
                                    ".model {name}: unknown {passive} model parameter {key}, preserving as opaque text"
                                )));
                                self.router
                                    .opaque
                                    .entry(scope.name(&name))
                                    .or_default()
                                    .push((key, fields.join(" ")));
                            }
                            Ok(())
                        })?;
                        out.push(rendered(text));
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
                                .is_some_and(|root| scope.tnom != root.scope.tnom))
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
                            self.reference,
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
                        // Only routed Q cards have a synthetic N prefix. An
                        // explicit N card can legitimately start with NQ.
                        self.router
                            .bipolar_aliases
                            .insert(scope.name(&c), scope.name(name));
                        out.push(rendered(text));
                    } else {
                        let (pos, params) = instance::device_header(a)?;
                        if params
                            .iter()
                            .any(|(key, _)| matches!(key.as_str(), "temp" | "dtemp"))
                        {
                            // The native reader applies DTEMP to the instance
                            // ambient and gives an explicit TEMP precedence.
                            out.push(rendered(instance_text(&c, &pos, params, &scope.env, key)?));
                            continue;
                        }
                        if let [(field, expr)] = params.as_slice() {
                            if field == "area" {
                                let area = scope
                                    .value(expr, key.named(field))
                                    .map_err(|e| located(l, e))?;
                                // ngspice can mistake a positional 2e0 for a model name.
                                let prefix = if self.ngspice { "area=" } else { "" };
                                out.push(rendered(format!(
                                    "{c} {} {prefix}{area:e}",
                                    pos.join(" ")
                                )));
                                continue;
                            }
                        }
                        out.push(rendered(grouped()?));
                    }
                }
                _ if c.starts_with(['c', 'r'])
                    || c.starts_with('l')
                        && (scope.multiplier != 1.
                            || a.contains('=')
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
                    let (pos, mut defs) = mos_header(&c, a, &frames).map_err(|e| located(l, e))?;
                    self.bins.instance_wnflag |= defs.iter().any(|(k, _)| k == "wnflag");
                    let model = pos
                        .last()
                        .and_then(|name| Frame::declaration(&frames, name));
                    // R/C cards are lowered to type-only declarations above.
                    // An OSDI instance cannot recover the discarded parameters.
                    if let Some((_, line)) = model {
                        let args = split(&line.text).1;
                        let (kind, fields) = model_parts(args);
                        if passive::model_kind(kind).is_some() && !fields.is_empty() {
                            let name = split(args).0;
                            return Err(located(
                                line,
                                format!("ambiguous .model {name} {kind} for OSDI instance {c}, rename the module to avoid the built-in passive type"),
                            )
                            .into());
                        }
                    }
                    if !self.reference && !defs.is_empty() {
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
                    // A trailing M belongs to the instance. Including it in
                    // the scalar parse can register a draw before the parse
                    // fails and grouped substitution evaluates it again.
                    let (rhs, local) = if c.starts_with('i') {
                        crate::cards::take_scalar_option(rhs, "m")?
                    } else {
                        (Cow::Borrowed(rhs), None)
                    };
                    let suffix = local.map_or_else(String::new, |m| format!(" m={m}"));
                    let (kind, rest) = crate::cards::positional(&rhs);
                    let rhs = if kind.eq_ignore_ascii_case("dc") {
                        rest
                    } else {
                        &rhs
                    };
                    if c.starts_with(['v', 'i']) {
                        if let Some(bias) = scalar_ac_source(rhs, &scope.env, key)? {
                            out.push(rendered(format!("{c} {p} {n} {bias}{suffix}")));
                            continue;
                        }
                    }
                    // A scalar source can contain a bare expression. Waveform
                    // and AC source cards retain their native argument grammar.
                    // The trial takes a copy of the draw key, so fallback replays independently.
                    match scope.value(rhs, key) {
                        Ok(x) => out.push(rendered(format!("{c} {p} {n} {x:e}{suffix}"))),
                        Err(e) if e.is::<crate::expr::ExpressionTooDeep>() => {
                            return Err(located(l, e).into());
                        }
                        Err(_) => out.push(rendered(grouped()?)),
                    }
                }
                _ if dialect_expression(a) && a.contains(['{', '\'']) => {
                    out.push(rendered(grouped()?));
                }
                _ => out.push(rendered(l.text.clone())),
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
        if self.ngspice && scope.multiplier != 1. {
            // Nested definitions are appended below, after their own pass.
            // Only native devices here still need an explicit instance M.
            for line in &mut *out {
                let (cmd, _) = split(&line.text);
                if cmd.starts_with(['m', 'M', 'd', 'D', 'q', 'Q', 'j', 'J', 'i', 'I']) {
                    let key = scope_key.named(cmd);
                    instance::ngspice_copies(&mut line.text, &scope, key)
                        .map_err(|e| located(line, e))?;
                }
            }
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

#[test]
fn issue_1248_only_ambiguous_bjt_operands_need_model_lookup() -> Result<()> {
    let mut cards = Cards::default();
    for text in [
        "Q1 c b e s 1e2mod",
        "Q2 (c b e) 1e2mod 500m",
        "Q3 c b e s 1e2mod 2k",
        "Q4 c b e s tj vbicmod",
        "Q5 (c b e) s qm",
        "Q6 c b e s qm",
        "Q7 c b e s QP a",
        ".model s D",
        ".model qp PNP(bf=100)",
        ".model vbicmod NPN",
        ".MODEL 1E2Mod NPN",
        ".model 500m NPN",
        ".model 2k NPN",
    ] {
        cards.lines.push(SpiceLine {
            text: text.into(),
            source: None,
        });
    }
    let template = Template::new(&cards, 0)?;
    let lines = template.reference_lines(0, &cards, &mut BTreeSet::new())?;
    assert_eq!(lines[0].text, "Q1 c b e s 1e2mod");
    assert_eq!(lines[1].text, "Q2 c b e 1e2mod area=500m");
    assert_eq!(lines[2].text, "Q3 c b e s 1e2mod area=2k");
    assert_eq!(lines[3].text, "Q4 c b e s tj vbicmod");
    assert_eq!(lines[4].text, "Q5 c b e s qm");
    assert_eq!(lines[5].text, "Q6 c b e s qm");
    assert_eq!(lines[6].text, "Q7 c b e s QP area=a");
    Ok(())
}

#[test]
fn issue_1248_reference_restores_bjt_off_after_expansion() -> Result<()> {
    let mut cards = Cards::default();
    for text in [".param a=2", ".model qm npn", "Q1 c b e qm {a} off m=2"] {
        cards.lines.push(SpiceLine {
            text: text.into(),
            source: None,
        });
    }
    let template = Template::new(&cards, 0)?;
    let lines = template.reference_lines(0, &cards, &mut BTreeSet::new())?;
    assert!(
        lines
            .iter()
            .any(|line| line.text == "Q1 c b e qm area=2e0 m = 2 off"),
        "{lines:?}"
    );
    Ok(())
}

#[cfg(test)]
mod cosim_project_tests;
#[cfg(test)]
mod router_tests;

#[cfg(test)]
mod transient_optimization_tests;

#[cfg(test)]
mod trannoise_ticer_tests;

#[cfg(test)]
mod parameter_diagnostics;

#[cfg(test)]
mod include_tests;

#[cfg(test)]
mod model_cache_tests;
