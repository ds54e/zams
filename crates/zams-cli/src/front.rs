//! Specialize conditional subcircuits before the ordinary solver netlist pass.
//! Each invocation retains its SPICE instance name and local model namespace.
use crate::{
    cards::{
        lowercase, split, CardCache, Cards, Include, IncludePaths, IncludeSite, IncludeTarget,
    },
    deck::DcList,
    devices::Extra,
    expr::Expr,
    measure::Measure,
    Result,
};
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
    parse_spice_lines, SourceLine, SpiceConditions, SpiceDeck, SpiceLine, SpiceTemplate, SweepGrid,
};

pub(crate) mod analysis_cards;
mod bins;
pub(crate) use bins::base as mos_family;
mod draws;
pub(crate) use draws::{DrawKey, DrawLedger};
mod capacitor;
mod diode;
mod initial;
pub(crate) use initial::{has_inline_ic, passive_fields, startup_directive, Startup};
mod functions;
pub(super) use functions::mixed_functions;
use functions::Functions;
mod parameters;
mod passive;
mod resistor;
mod scoped_env;
pub(crate) use scoped_env::ParameterLookup;
use scoped_env::ScopedEnv;
mod sources;
mod statistics;
mod subcircuits;
use crate::spectre::statistics::{Trial, Variation};
pub(crate) use sources::Sources;
pub(crate) use statistics::{sample_hierarchy, sampled_overrides};
mod instance;
mod w;
use instance::{instance_text, mos_header, scale_geometry, vbic_instance};

type Env = BTreeMap<String, f64>;
type IncludeSites = Vec<(IncludeSite, Rc<ParsedInclude>)>;
type IncludeKey = (Arc<Path>, String);

struct ParsedInclude {
    lines: Arc<[SpiceLine]>,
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
    files: BTreeMap<IncludeTarget, Rc<ParsedInclude>>,
    syntax: CardCache,
}

impl IncludeCache {
    fn for_cards(cards: &Cards) -> Rc<RefCell<Self>> {
        Rc::new(RefCell::new(Self {
            syntax: cards.preloaded.clone(),
            ..Default::default()
        }))
    }

    fn load(&mut self, line: &SpiceLine) -> Result<Rc<ParsedInclude>> {
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let key = (origin.file.clone(), line.text.clone());
        if let Some(file) = self.directives.get(&key) {
            return Ok(file.clone());
        }
        let include = Include::resolve(&line.text, origin)?;
        let file = if let Some(file) = self.files.get(&include.target) {
            // A different caller may close a cycle through an eager child.
            if file.inputs.contains(origin.file.as_ref()) {
                Cards::included(&include, &mut self.syntax)?;
            }
            file.clone()
        } else {
            let cards = Cards::included(&include, &mut self.syntax)?;
            let block = Block::read(&mut cards.lines.iter(), None)?;
            let file = Rc::new(ParsedInclude {
                parameters_only: block.lines.is_empty() && block.children.is_empty(),
                used_random_draw: block.used_random_draw,
                params: block.params,
                lines: cards.lines.into(),
                inputs: cards.inputs,
                paths: cards.include_paths.unwrap_or_default(),
            });
            self.files.insert(include.target, file.clone());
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

// Select the analysis at the initial operating temperature. Device guards
// must still be evaluated afresh at each scheduled temperature.
pub(super) fn selected_dc_for_temperature(cards: &Cards, seed: u64) -> Result<Option<SpiceLine>> {
    let sweeps_temp = |cmd: &str, args: &str| {
        cmd.eq_ignore_ascii_case(".dc")
            && args
                .split_whitespace()
                .any(|s| s.eq_ignore_ascii_case("temp"))
    };
    if !cards.lines.iter().any(|line| {
        let (cmd, args) = split(&line.text);
        crate::cards::is_include(cmd) || sweeps_temp(cmd, args)
    }) {
        return Ok(None);
    }
    let root = Block::read(&mut cards.lines.iter(), None)?;
    let key = DrawKey::new(seed, 0);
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
    // An include can supply a temperature sweep or a later replacement.
    // Leave decks containing only ordinary source sweeps alone.
    if !active.lines.iter().any(|line| {
        let (cmd, args) = split(&line.text);
        sweeps_temp(cmd, args)
    }) {
        return Ok(None);
    }
    Ok(active
        .lines
        .into_iter()
        .rev()
        .find(|line| split(&line.text).0.eq_ignore_ascii_case(".dc"))
        .cloned())
}

/// One lexical hierarchy and one sweep grid for the entire invocation.
pub struct Template<'a> {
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
        root: Box<Block<'a>>,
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
    let name = split(args).0;
    if let Some(first) = declarations.insert(name.to_ascii_lowercase(), line) {
        let mut message = format!("duplicate .model {name} in the same scope");
        if let Some(origin) = &first.source {
            write!(message, " (first defined at {origin})")?;
        }
        return Err(located(line, message).into());
    }
    validate_model(line, args)
}

// Commands that use the solver parser directly still need the same CLI
// checks. Their expanded element names already include the instance path.
pub(crate) fn parse_spice_file(path: impl AsRef<Path>) -> Result<SpiceDeck> {
    let path = path.as_ref();
    let cards = Cards::load(path)?;
    // Re-reading the original file would drop control options or restore
    // unexpanded functions in a mixed-language input.
    if cards.control.present || cards.mixed_functions {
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
    checked_deck(deck, true)
}

fn needs_expansion(cards: &Cards) -> bool {
    cards.has_deferred_cards()
        || parameters::needs_expansion(&cards.lines)
        || cards.lines.iter().any(|line| {
            let (cmd, args) = split(&line.text);
            startup_directive(cmd, args)
                || initial::has_inline_ic(cmd, args)
                || (cmd.eq_ignore_ascii_case(".model") && has_model_level(model_parts(args).1))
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
    lines.iter_mut().for_each(normalize_spice_units);
    let needs_flat = check_direct_lines(&lines)?;
    let deck = parse_spice_lines(lines).map_err(analysis_cards::diagnostic)?;
    checked_deck(deck, needs_flat)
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

fn checked_deck(mut deck: SpiceDeck, needs_flat: bool) -> Result<SpiceDeck> {
    resolve_options(&mut deck)?;
    if needs_flat {
        let mut names = ElementNames::default();
        for element in deck.elements() {
            names.declare(&element.name, element.location.as_ref())?;
        }
        sources::check_waveforms(&deck)?;
    }
    Ok(deck)
}

fn resolve_options(deck: &mut SpiceDeck) -> Result<()> {
    // After selection and lowering the solver's BTreeMap holds the last
    // setting for each lowercase name. Report each once, in name order.
    let mut diagnostics = Vec::new();
    let mut first_order = false;
    for (name, value) in &mut deck.options {
        diagnostics.push(match name.as_str() {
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
            "temp" | "tnom" | "scale" | "reltol" | "abstol" | "vntol" | "gmin" | "method"
            | "errpreset" | "trtol" | "switch" | "trannoise_fmax" | "trannoise_seed"
            | "trannoise_scale" | "trannoise_flicker" => continue,
            "rseries" => "unknown .options name rseries. Place an explicit resistor in series with each inductor".into(),
            _ if name.starts_with("trannoise_") => {
                format!("unsupported transient noise option {name}")
            }
            _ => format!("warning: unknown .options name {name}"),
        });
    }
    if !diagnostics.is_empty() {
        return Err(format!("invalid SPICE options\n{}", diagnostics.join("\n")).into());
    }
    // The solver selects order through the method. Leave unsupported names
    // intact so a first-order limit cannot hide a misspelled method.
    let method = deck.options.get("method").map_or("trap", String::as_str);
    if first_order
        && ["trap", "gear", "bdf", "trbdf2"]
            .iter()
            .any(|m| method.eq_ignore_ascii_case(m))
    {
        deck.options.insert("method".into(), "be".into());
    } else if method.eq_ignore_ascii_case("bdf") {
        deck.options.insert("method".into(), "gear".into());
    }
    Ok(())
}

#[derive(Default)]
struct ElementNames<'a>(BTreeMap<String, Option<&'a SourceLine>>);

impl<'a> ElementNames<'a> {
    fn declare(&mut self, cmd: &str, origin: Option<&'a SourceLine>) -> Result<()> {
        if cmd.starts_with('.') || cmd.eq_ignore_ascii_case("pre_osdi") {
            return Ok(());
        }
        let entry = self.0.entry(cmd.to_ascii_lowercase());
        if let std::collections::btree_map::Entry::Occupied(first) = entry {
            let name = first.key();
            let kind = match name.as_bytes().first() {
                Some(b'c') => "capacitor",
                Some(b'w') => "W instance",
                Some(b'x') => "subcircuit instance",
                _ => "element",
            };
            let mut message = format!("duplicate {kind} {name} in the same scope");
            if let Some(first) = first.get() {
                write!(message, " (first defined at {first})")?;
            }
            return Err(located_at(origin, message).into());
        }
        entry.or_insert(origin);
        Ok(())
    }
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

struct PreparedLines {
    noise_origin: Option<SourceLine>,
    check_waveforms: bool,
}

fn prepare_lines(lines: &mut [SpiceLine], sources: &Sources) -> Result<PreparedLines> {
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
        Self::build(cards, seed, pins, grid_key, cards.analysis.is_none())
    }

    fn build(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        grid_key: DrawKey,
        preserve_transient_names: bool,
    ) -> Result<Self> {
        if let Some(first) = cards.spectre.first() {
            let case = |template: &'a crate::spectre::Template| {
                Self {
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
        if !cards.control_runs.is_empty()
            || cards
                .lines
                .iter()
                .any(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
        {
            return Self::alter(cards, seed, pins, grid_key);
        }
        let mut specialize = cards.rows.is_some()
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
        let mut seen_step = false;
        let mut nested_current = false;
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
                specialize |= seen_step || !cards.dc_replaced;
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
            nested_current |= depth > 0 && c.starts_with('i');
            if !specialize && args.contains('=') {
                let call = c.starts_with('x') && !multiplied_call;
                let local = depth > 0 && c == ".param" && !body_m;
                if (call || local)
                    && comma_fields(args)
                        .map_err(|e| located(l, e))?
                        .windows(2)
                        .any(|w| w[0].eq_ignore_ascii_case("m") && w[1] == "=")
                {
                    body_m |= local;
                    multiplied_call |= call;
                }
            }
            // Once routing is required, scanning another full model body
            // for dialect features cannot change the choice of elaborator.
            // Block::read still sees and validates every declaration.
            if specialize && c == ".model" {
                continue;
            }
            specialize |= c.starts_with('p') && c != "pre_osdi"
                || c.starts_with(['w', 'y'])
                || matches!(
                    c.as_ref(),
                    ".sp" | ".pz" | ".xf" | ".hb" | ".hbnoise" | ".pnoise" | ".data" | ".trannoise"
                )
                || dc_list_args(&c, args).is_some()
                || crate::rows::data_reference(&c, args)?.is_some()
                || dialect_expression(args)
                || (c.starts_with('r') && behavioral_resistance(args))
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
                || (c.starts_with('m')
                    && args
                        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                        .any(|s| {
                            s.eq_ignore_ascii_case("length") || s.eq_ignore_ascii_case("width")
                        }))
                // Count scoped noise cards once per active instance.
                || (depth > 0 && (c == ".noise" || !temperature_options(&c, args)?.is_empty()))
                || (c.starts_with(['r', 'c', 'd', 'q', 'l', 'i']) && args.contains('='));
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
                ".soa" => {
                    soa.push(l);
                    specialize |= depth != 0;
                }
                _ if startup_directive(&c, args) => specialize = true,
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
        subcircuits::check_calls(&cards.lines)?;
        let body = if specialize || parameters::needs_expansion(&cards.lines) {
            Self::specialized(Block::read(&mut cards.lines.iter(), None)?, grid_key, cards)?
        } else {
            let sources = Sources::new(cards.lines.iter().map(|l| l.text.as_str()), cards);
            let mut lines: Vec<SpiceLine> = cards
                .lines
                .iter()
                .filter(|l| {
                    let cmd = split(&l.text).0;
                    ![".meas", ".measure", ".four", ".soa"]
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
            let prepared = prepare_lines(&mut lines, &sources)?;
            if cards.meter_native_lines {
                meter_lines(&mut lines);
            }
            lines.iter_mut().for_each(normalize_spice_units);
            Body::Native {
                template: SpiceTemplate::from_lines(lines).map_err(analysis_cards::diagnostic)?,
                prepared,
                measurements,
                four,
                soa,
            }
        };
        Self {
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

    fn specialized(mut root: Block<'a>, seed: DrawKey, cards: &Cards) -> Result<Body<'a>> {
        let rows = cards.rows.as_ref();
        let mut axes = Block::merge(root.grid_lines.clone(), root.grid_changes.clone());
        // A default for a swept parameter cannot select a guard until that
        // coordinate is known. Keep the names after removing the axis cards
        // so deferred LIST evaluation can apply the same rule to each prefix.
        let mut swept_temp = temperature_list(&axes, seed)?.is_some();
        if swept_temp {
            root.step_parameters.insert("temp".into());
        }
        for line in &axes {
            let (cmd, args) = split(&line.text);
            if !cmd.eq_ignore_ascii_case(".step") {
                continue;
            }
            if let Some(step) = step_header(args) {
                let name = step.name.to_ascii_lowercase();
                if sources::step_source(args).is_none()
                    || sources::step_target(&root, &name) != sources::StepTarget::Source
                {
                    root.step_parameters.insert(name);
                }
            }
        }
        // A guarded list has to be selected before scheduling the Cartesian
        // grid. Use the same parameter and include processing as the point pass.
        let selected;
        let function_axis = axes
            .iter()
            .any(|l| !split(&l.text).0.eq_ignore_ascii_case(".step") && l.text.contains('('))
            && root.lines.iter().chain(&root.changes).any(|l| {
                let cmd = split(&l.text).0;
                cmd.eq_ignore_ascii_case(".func") || crate::cards::is_include(cmd)
            });
        if root.guarded_temperature_list || function_axis {
            let initial = GridPlan::from_lines(&root.params.defs, axes.iter().copied(), seed)?;
            selected = initial
                .select_declarations(&root, seed, Env::new())?
                .sections;
            let [base, changes] = &selected;
            let active = Block::merge(
                Block::read(&mut base.iter(), None)?.grid_lines,
                Block::read(&mut changes.iter(), None)?.grid_lines,
            );
            // Selection can itself introduce a guarded temperature list.
            if temperature_list(&active, seed)?.is_some() {
                root.step_parameters.insert("temp".into());
                swept_temp = true;
            }
            if function_axis || swept_temp {
                axes = active;
            }
        }
        let sources = Sources::new(axes.iter().map(|l| l.text.as_str()), cards);
        root.remove_axes(!root.guarded_temperature_list && swept_temp);
        let plan = GridPlan::from_lines(&root.params.defs, axes.iter().copied(), seed)?;
        let (grid, temperature) = plan.build(rows, Some((&root, seed)))?;
        // Keep the expressions when coordinates can depend on a draw. The
        // initial grid still determines scheduling and Cartesian point order.
        let resample = !grid.shape.axes().is_empty()
            && (grid.statistical
                || root.params.defs.values().any(|v| statistical_expression(v))
                || axes.iter().any(|l| statistical_expression(&l.text)));
        Ok(Body::Specialized {
            hb_spectrum: cards.hb_spectrum,
            dc_replaced: cards.dc_replaced,
            trial_axes: if resample {
                axes.into_iter().cloned().collect()
            } else {
                vec![]
            },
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
    ) -> Result<Self> {
        let mut sections = cards
            .lines
            .split(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
            .peekable();
        let base = Block::read(&mut sections.next().unwrap().iter(), None)?;
        let mut cases = Vec::new();
        let mut add_case = |epoch, root| -> Result<()> {
            let case = Self {
                rows: cards.rows.as_ref(),
                body: Self::specialized(root, grid_key, cards)?,
                preserve_transient_names: false,
                seed,
                cards,
                meter_native_lines: cards.meter_native_lines,
                pins: pins.clone(),
            }
            .validate_rows()?;
            cases.push((epoch, case));
            Ok(())
        };
        // Without .alter, the control plot itself supplies the run label.
        let has_alters = sections.peek().is_some();
        // Keep adjacent and trailing empty sections. Their ordinals still
        // identify independent runs of the original base sweep.
        for (epoch, section) in std::iter::once(None).chain(sections.map(Some)).enumerate() {
            let mut root = base.clone();
            if let Some(lines) = section {
                let overlay = Block::read(&mut lines.iter(), None)?;
                root.overlay(overlay);
                root.swept_analyses = cards.rows.as_ref().map(|r| &r.swept_analyses);
            }
            if cards.control_runs.is_empty() {
                add_case(epoch, root)?;
            } else {
                for (plot, run) in cards.control_runs.iter().enumerate() {
                    let mut case = root.clone();
                    case.lines.extend(run);
                    add_case(if has_alters { epoch } else { plot }, case)?;
                }
            }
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
            ends.push(count);
        }
        Ok(Self {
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

    fn row_point(&self, index: usize) -> Result<(usize, Env)> {
        if index >= self.point_count() {
            return Err("sweep index out of range".into());
        }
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
            _ if bindings.is_empty() => Ok(self.grid().coordinates(inner)?),
            _ => {
                bindings.extend(self.grid().coordinates(inner)?);
                Ok(bindings)
            }
        }
    }

    pub fn point_count(&self) -> usize {
        match &self.body {
            Body::Alter { ends, .. } => *ends.last().unwrap(),
            _ => self.grid().point_count() * self.rows.map_or(1, |r| r.rows.len()),
        }
    }
    pub fn axes(&self) -> Vec<String> {
        match &self.body {
            Body::Alter { cases, .. } => {
                let mut names = vec![String::from("alter")];
                for k in cases.iter().flat_map(|(_, case)| case.axes()) {
                    if !names.contains(&k) {
                        names.push(k);
                    }
                }
                names
            }
            _ => self
                .rows
                .into_iter()
                .flat_map(|r| r.labels())
                .chain(self.grid().axes().iter().map(|(k, _)| k))
                .cloned()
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
                Block::read(&mut cards.lines.iter(), None)?,
                DrawKey::new(case.seed, 0),
                cards,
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
            ..
        } = body
        {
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
            let coordinates = if case.rows.is_some() {
                case.point_parameters(point)?
            } else {
                grid.coordinates(point, data.seed, root, sources, Env::new())?
            };
            data.sources = sources.at_point(&coordinates)?;
            data.set_point_temperature(
                root,
                &coordinates,
                temperature,
                point / grid.shape.point_count(),
                inputs,
            )?;
            data.render_point(root, &coordinates, case.pins.as_deref(), false, &mut out)?;
            data.finish_bins(&mut out)?;
            // The native run already reports cross-directive warnings.
            data.initial.report(!ngspice)?;
            if data.sources.has_steps() {
                prepare_lines(&mut out, &data.sources)?;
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
                let (trial, temperature) = plan.build(self.rows, Some((root, key)))?;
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
        }
        Ok((self.point_parameters(index)?, None))
    }

    // A device can fail to elaborate after the grid was successfully drawn.
    // Replay only the grid with the same key to recover that trial's labels.
    pub(super) fn trial_coordinates(&self, index: usize, run: u64) -> Result<Env> {
        let (case, point, alter) = self.case(index)?;
        let (mut coordinates, _) = case.trial_parameters(point, self.draw_key(run))?;
        case.label_row(point, &mut coordinates);
        if let Some(alter) = alter {
            coordinates.insert("alter".into(), alter as f64);
        }
        Ok(coordinates)
    }

    fn label_row(&self, index: usize, coordinates: &mut Env) {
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
        sampled: Option<&crate::spectre::Template>,
    ) -> Result<(ParsedDeck, Env)> {
        if let (case, point, Some(alter)) = self.case(index)? {
            let (deck, mut coordinates) =
                case.elaborate_sample(point, key, inputs, statistics, sampled)?;
            coordinates.insert("alter".into(), alter as f64);
            return Ok((deck, coordinates));
        }
        let (mut coordinates, trial_temperature) = self.trial_parameters(index, key)?;
        let mut data = Expansion {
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
                let deck = template.point(index, &bindings, &mut data.extra, &mut data.rf)?;
                data.startup = template.startup.clone();
                if let Some(hierarchy) = &template.spice_devices {
                    data.bind_spice_devices(hierarchy, &deck)?;
                }
                if template.dc_list.is_some() || !template.measurements.is_empty() {
                    let scope = Scope {
                        env: ScopedEnv::from(&deck.parameters),
                        ..Default::default()
                    };
                    if let Some((source, fields, origin)) = &template.dc_list {
                        data.set_dc_list(source, fields, &scope)
                            .map_err(|e| format!("{origin}: {e}"))?;
                    }
                    for (args, origin, number) in &template.measurements {
                        data.measure(args, &scope, *number)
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
                let deck = template.point(index).map_err(analysis_cards::diagnostic)?;
                let scope = Scope {
                    env: ScopedEnv::from(&deck.parameters),
                    ..Default::default()
                };
                for line in measurements {
                    data.measure(split(&line.text).1, &scope, crate::expr::measurement_scalar)
                        .map_err(|e| located(line, e))?;
                }
                for line in four {
                    data.four(split(&line.text).1, &scope)
                        .map_err(|e| located(line, e))?;
                }
                for line in soa {
                    data.soa(split(&line.text).1, &scope)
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
                data.hb_spectrum = *hb_spectrum;
                data.dc_replaced = *dc_replaced;
                data.sources = sources.at_point(&coordinates)?;
                data.set_point_temperature(
                    root,
                    &coordinates,
                    trial_temperature.as_ref().unwrap_or(temperature),
                    index / grid.shape.point_count(),
                    inputs,
                )?;
                // Large corner tables can contain thousands of coefficients
                // used only by model equations evaluated in this front end.
                if root.params.defs.len() >= 64 {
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
                data.check_statistics()?;
                inputs.append(&mut data.inputs);
                data.finish_bins(&mut out)?;
                if let Some(scale) = data.scale {
                    scale_geometry(&mut out, scale)?;
                }
                let prepared = prepare_lines(&mut out, &data.sources)?;
                data.rf.noise_origin = prepared.noise_origin;
                drop(data.sources);
                if self.meter_native_lines {
                    meter_lines(&mut out);
                }
                out.iter_mut().for_each(normalize_spice_units);
                if let Some(cache) = data.model_cache {
                    cache.hoist(&mut out, &mut data.router, data.scale.unwrap_or(1.))?;
                }
                let mut deck = match data.root_params {
                    Some(params) => parse_bound_lines(out, params)?,
                    None => parse_spice_lines(out).map_err(analysis_cards::diagnostic)?,
                };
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
        resolve_options(&mut deck)?;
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
                data.startup,
            ),
            coordinates,
        ))
    }
}

// Preserve the complete top-level parameter table for observers. Only pass
// names still visible in the rendered cards through the solver's expression
// parser. Scan every lexical scope, including bare operands and local defaults.
fn parse_bound_lines(lines: Vec<SpiceLine>, mut params: Env) -> Result<SpiceDeck> {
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
                if let Some((key, x)) = params.remove_entry(&word.to_ascii_lowercase()) {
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
    let mut deck = parse_spice_lines(declarations).map_err(analysis_cards::diagnostic)?;
    deck.parameters.append(&mut params);
    Ok(deck)
}

// The native reader accepts scale factors but not trailing unit labels.
// Restrict rewriting to values so terminals, model names and probes survive.
pub(super) fn normalize_spice_units(line: &mut SpiceLine) {
    if !line.text.as_bytes().windows(2).any(|w| {
        (w[0].is_ascii_digit() || w[0] == b'.')
            && w[1].is_ascii_alphabetic()
            && !matches!(w[1], b'e' | b'E')
    }) {
        return;
    }
    let (cmd, args) = split(&line.text);
    let cmd = lowercase(cmd);
    let bindings = matches!(cmd.as_ref(), ".param" | ".params" | ".step" | ".temp");
    let values = match cmd.as_ref() {
        ".tran" | ".ac" | ".dc" | ".options" | ".option" => args,
        _ if bindings => args,
        _ if cmd.starts_with(['v', 'i', 'r', 'c', 'l']) => split(split(args).1).1,
        _ => args.split_once('=').map_or("", |(_, tail)| tail),
    };
    if !values.is_empty() {
        let start = line.text.trim_end().len() - values.len();
        let normalized = if bindings {
            crate::expr::decimal_bindings(values)
        } else {
            crate::expr::normalize_literals(values, true)
        };
        if normalized != values {
            line.text
                .replace_range(start..start + values.len(), &normalized);
        }
    }
}

pub(super) fn statistical_expression(s: &str) -> bool {
    function_calls(s)
        .any(|name| name.eq_ignore_ascii_case("gauss") || name.eq_ignore_ascii_case("agauss"))
}

fn function_calls(s: &str) -> impl Iterator<Item = &str> {
    function_sites(s).map(|(name, _)| name)
}

fn function_sites(s: &str) -> impl Iterator<Item = (&str, &str)> {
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

fn reference_source(cmd: &str, extra: &Extra, original: &str) -> Result<String> {
    use crate::devices::{BehaviorKind, Control};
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
            let (_, law) = split(split(args).1);
            if crate::devices::eg_value(law).is_some() {
                format!("{cmd} {p} {n} VALUE={{{}}}", reference_law(expr)?)
            } else {
                original.to_owned()
            }
        }
        _ => original.to_owned(),
    })
}

// Keep ordinary decks on the compact native elaborator.
fn dialect_expression(s: &str) -> bool {
    s.contains(['?', '<', '>'])
        || ["&&", "||", "==", "!="].iter().any(|op| s.contains(op))
        || s.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|word| word.eq_ignore_ascii_case("temper"))
        || function_calls(s).any(|name| {
            [
                "if", "max", "min", "pow", "sqrt", "int", "floor", "ceil", "exp", "abs", "ln",
                "log", "sin", "cos", "tanh", "gauss", "agauss",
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

fn temperature_list<'a>(lines: &[&'a SpiceLine], seed: DrawKey) -> Result<Option<&'a str>> {
    for line in lines {
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".temp")
            && !scalar_temperature(args, seed).map_err(|e| located(line, e))?
        {
            return Ok(Some(args));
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
) -> Result<(bool, Option<String>)> {
    let mut options = temperature_options(cmd, args)?;
    let temp = options.remove("temp");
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
    Initial,
    Comma,
    CommaOnly,
    Laplace,
    Table,
}
fn scan_fields(s: &str, mode: Fields) -> Result<Vec<&str>> {
    let spectre = matches!(mode, Fields::Spectre | Fields::Initial);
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
                }
                // Startup cards allow commas only between complete assignments.
                if c == '=' || (mode == Fields::Initial && c == ',') {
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

pub(super) fn header(s: &str) -> Result<(Vec<String>, Defs)> {
    parse_header(s, str::to_ascii_lowercase, false)
}

// Formal pins outlive the input card. Instance pins can usually borrow it.
fn parse_header<'a, T>(
    s: &'a str,
    pin: impl FnMut(&'a str) -> T,
    reject_duplicates: bool,
) -> Result<(Vec<T>, Defs)> {
    // As in the native reader, commas separate assignments even when a
    // continuation puts the comma immediately before the parameter name.
    let t = comma_fields(s)?;
    let i = t.windows(2).position(|w| w[1] == "=").unwrap_or(t.len());
    let pos = t[..i]
        .iter()
        .filter(|s| !s.eq_ignore_ascii_case("params:"))
        .flat_map(|s| terminal_fields(s))
        .map(pin)
        .collect();
    Ok((pos, assignments(&t[i..], reject_duplicates)?))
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

fn ordered_assignments(rest: &[&str]) -> Result<OrderedParams> {
    let mut defs = Vec::new();
    visit_assignments(rest, |name, expr| {
        defs.push((name.to_ascii_lowercase(), expr.join(" ")));
        Ok(())
    })?;
    Ok(defs)
}

fn assignments(rest: &[&str], reject_duplicates: bool) -> Result<Defs> {
    let mut defs = Defs::new();
    visit_assignments(rest, |name, expr| {
        let previous = defs.insert(name.to_ascii_lowercase(), expr.join(" "));
        if reject_duplicates && previous.is_some() {
            return Err(format!("duplicate parameter {}", name.to_ascii_lowercase()).into());
        }
        Ok(())
    })?;
    Ok(defs)
}

pub(super) fn visit_assignments<'s>(
    mut rest: &[&'s str],
    mut visit: impl FnMut(&'s str, &[&'s str]) -> Result<()>,
) -> Result<()> {
    while let [name, "=", tail @ ..] = rest {
        let n = tail
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(tail.len());
        if n == 0 {
            return Err(format!("missing parameter value for {name}").into());
        }
        visit(name, &tail[..n])?;
        rest = &tail[n..];
    }
    if !rest.is_empty() {
        return Err("invalid parameter assignments".into());
    }
    Ok(())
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
        self.origins.extend(other.origins);
        self.defs.extend(other.defs);
    }

    fn retain(&mut self, keep: impl Fn(&str) -> bool) {
        self.defs.retain(|k, _| keep(k));
        self.origins.retain(|k, _| keep(k));
    }
}

// Replay state belongs to one selection, never to a cached include.
#[derive(Default)]
struct Selection {
    functions: Functions,
    alter_functions: BTreeSet<String>,
    control: crate::cards::ControlState,
    grid: Option<GridGuards>,
}

impl Selection {
    fn predicate(
        &self,
        args: &str,
        params: &Parameters,
        scope: &mut Scope,
        scope_key: DrawKey,
    ) -> Result<f64> {
        if let Some(grid) = &self.grid {
            self.functions.check_grid_calls(args, &grid.functions)?;
        }
        let args = self.functions.expression(args)?;
        let mut bindings = Cow::Borrowed(params);
        let expr = scope.expressions.parse(&args, scope_key.named(&args))?;
        eval_constant(expr, &args, &mut |k| {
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

#[derive(Clone, Default)]
struct Block<'a> {
    functions: Option<Arc<Functions>>,
    name: String,
    opening: Option<&'a SourceLine>,
    ports: Vec<String>,
    params: Parameters,
    alter_params: BTreeSet<String>,
    bin_cards: bins::CardCache,
    bin_plan: Option<Arc<bins::Plan<'a>>>,
    used_random_draw: bool,
    lines: Vec<&'a SpiceLine>,
    changes: Vec<&'a SpiceLine>,
    swept_analyses: Option<&'a BTreeSet<String>>,
    deferred_temperature: bool,
    guarded_temperature_list: bool,
    step_parameters: BTreeSet<String>,
    grid_lines: Vec<&'a SpiceLine>,
    grid_changes: Vec<&'a SpiceLine>,
    // Definitions are emitted in call order, never in hash iteration order.
    children: HashMap<String, Arc<Block<'a>>>,
}
impl<'a> Block<'a> {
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
        self.lines.iter().chain(&self.changes).any(|line| {
            let (cmd, args) = split(&line.text);
            match cmd.to_ascii_lowercase().as_str() {
                ".temp" => !self.name.is_empty() || self.deferred_temperature,
                ".option" | ".options" => {
                    (!self.name.is_empty() || self.deferred_temperature)
                        && args.to_ascii_lowercase().contains("temp")
                }
                _ => crate::cards::is_include(cmd),
            }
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
            | ".four" | ".soa" | ".sp" | ".pz" | ".xf" | ".hb" | ".hbnoise" | ".pnoise"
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
    fn read(lines: &mut std::slice::Iter<'a, SpiceLine>, name: Option<&str>) -> Result<Self> {
        let mut b = Self {
            name: name.unwrap_or_default().into(),
            ..Default::default()
        };
        // Keep definitions interleaved with deferred includes until those
        // includes have been selected. The first definition in the expanded
        // stream wins, regardless of which file supplied it.
        let mut depth = 0;
        let mut defer_children = false;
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
                defer_children = true;
                break;
            }
        }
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
                if defer_children {
                    let body = lines.as_slice();
                    Self::skip_definition(lines, name)?;
                    b.lines.push(l);
                    b.lines.extend(&body[..body.len() - lines.len()]);
                    continue;
                }
                if let Some(first) = b.children.get(&key) {
                    Self::skip_definition(lines, name)?;
                    eprintln!(
                        "warning: {}",
                        subcircuits::duplicate(l, &key, first.opening)
                    );
                    continue;
                }
                let mut child = Self::read(lines, Some(name))?;
                child.opening = l.source.as_ref();
                child.ports = ports;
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
                    b.bin_cards
                        .insert(std::ptr::from_ref(l).addr(), Default::default());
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

fn constant(
    s: &str,
    seed: Option<DrawKey>,
    lookup: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<f64> {
    let e = Expr::parse_with_seed(s, seed)?;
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

pub(super) fn measurement_value(
    s: &str,
    env: &impl ParameterLookup,
    seed: Option<DrawKey>,
    number: crate::expr::NumberParser,
) -> Result<f64> {
    let expr = Expr::parse_with_numbers(s, seed, number)?;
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
    guarded_list: Option<String>,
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
    explicit_param: bool,
    kind: StepKind,
}

#[derive(Clone, Copy, PartialEq)]
enum StepKind {
    List,
    Linear,
    Logarithmic(&'static str),
}

fn step_header(args: &str) -> Option<StepHeader<'_>> {
    let mut fields = args
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|s| !s.is_empty());
    let mut name = fields.next()?;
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
        name = fields.next()?;
    }
    let explicit_param = name.eq_ignore_ascii_case("param");
    if explicit_param {
        name = fields.next()?;
    }
    let kind = if let Some(kind) = scale {
        kind
    } else if fields
        .next()
        .is_some_and(|s| s.eq_ignore_ascii_case("list"))
    {
        StepKind::List
    } else {
        StepKind::Linear
    };
    Some(StepHeader {
        name,
        explicit_param,
        kind,
    })
}

impl StepHeader<'_> {
    // SweepGrid requests the logarithmic count before START and STOP.
    fn check_operand(self, operand: usize, value: f64, previous: f64) -> Result<()> {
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
struct StepGrid {
    shape: SweepGrid,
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

impl StepGrid {
    fn coordinates(
        &self,
        index: usize,
        key: DrawKey,
        root: &Block<'_>,
        sources: &Sources,
        mut coordinates: Env,
    ) -> Result<Env> {
        if self.lists.is_empty() {
            coordinates.extend(self.shape.coordinates(index)?);
            return Ok(coordinates);
        }
        let mut stride = self.shape.point_count();
        if index >= stride {
            return Err("sweep index out of range".into());
        }
        let rng = key.named("");
        for (axis, (name, values)) in self.shape.axes().iter().enumerate() {
            stride /= values.len();
            let slot = (index / stride) % values.len();
            let value = if let Some(list) = self.lists.get(&axis) {
                let raw = &list.expressions[slot];
                let mut bindings = if list.deferred {
                    sources.list_bindings(root, &coordinates, key)?
                } else {
                    let params = list
                        .inputs
                        .iter()
                        .map(|k| (k.clone(), coordinates[k]))
                        .collect();
                    ListBindings {
                        params,
                        ..Default::default()
                    }
                };
                let diagnostic = |e: Box<dyn std::error::Error>| {
                    located_at(list.source.as_ref(), format!(".step {name}: {e}"))
                };
                let empty = Functions::default();
                let functions = bindings.functions.as_deref().unwrap_or(&empty);
                functions
                    .check_grid_calls(raw, &bindings.guards.functions)
                    .map_err(diagnostic)?;
                let expr = functions.expression(raw).map_err(diagnostic)?;
                let defs = if list.deferred {
                    &bindings.defs
                } else {
                    &list.defs
                };
                grid_operand(&expr, name == "temp", rng.named(&expr), &mut |k| {
                    resolve_with(k, defs, &mut bindings.params, rng, &mut |k| {
                        bindings.guards.check_param(k, name == "temp")?;
                        Ok(None)
                    })
                })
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
#[derive(Default)]
struct GridGuards {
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
        for (text, at) in cards {
            let (cmd, args) = split(text);
            if cmd.eq_ignore_ascii_case(".step")
                || cmd.eq_ignore_ascii_case(".temp")
                    && !scalar_temperature(args, rng).map_err(|e| located_at(at, e))?
            {
                axes.push((cmd, args, at));
            } else {
                hoist_temperature(&mut defs, cmd, args, true).map_err(|e| located_at(at, e))?;
            }
        }
        Ok(Self { defs, axes, rng })
    }

    pub(super) fn validate_rows(&self, rows: &crate::rows::RowAxis) -> Result<()> {
        self.build(Some(rows), None).map(|_| ())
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
    ) -> Result<(StepGrid, TemperaturePlan)> {
        let selection = source.filter(|(root, _)| root.needs_temperature_pass());
        let parameters = source.filter(|(root, _)| root.has_deferred_parameters());
        let mut temperature_plan = TemperaturePlan {
            guarded_list: source
                .filter(|(root, _)| root.guarded_temperature_list)
                .and_then(|_| {
                    self.axes.iter().find_map(|(cmd, args, _)| {
                        cmd.eq_ignore_ascii_case(".temp")
                            .then(|| (*args).to_owned())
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
                let nested =
                    !outer.is_empty() && step.is_some_and(|header| header.kind == StepKind::List);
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
                let mut previous = 0.;
                let consumed = grid
                    .take_card(cmd, &expanded, |s| {
                        if nested && matches!(expanded, Cow::Borrowed(_)) {
                            list.expressions.push(s.to_owned());
                        }
                        operand += 1;
                        let is_temp = temperature
                            && match step.map(|h| h.kind) {
                                Some(StepKind::Linear) => operand <= 2,
                                // SweepGrid reads the logarithmic count first.
                                Some(StepKind::Logarithmic(_)) => operand > 1,
                                _ => true,
                            };
                        grid_operand(s, is_temp, self.rng.named(s), &mut |k| {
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
                                header.check_operand(operand, value, previous)?;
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
                    if list.deferred || !list.inputs.is_empty() {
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
                        } else {
                            source.map_or(StepTarget::Source, |(root, _)| {
                                sources::step_target(root, name)
                            })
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
        |name, rhs| Expr::parse_with_seed(rhs, Some(seed.named(name))),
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
        let expr = Expr::parse_with_seed(raw, Some(seed))?;
        // The parser embeds Gaussian samples and records frozen draw sites.
        if !statistical_expression(raw) {
            self.parsed.borrow_mut().insert(raw.into(), expr.clone());
        }
        Ok(expr)
    }
}

#[derive(Default)]
struct Scope {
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
        if n == "0" || n == "gnd" {
            return ScopedName::flat("0");
        }
        // A formal carries its caller's binding, even for a declared global.
        if let Some(port) = self.ports.get(n) {
            return port.clone();
        }
        if globals.contains(n) {
            return ScopedName::flat(&zams_solve::escape_spice_name(n));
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
    vbic: bool,
}

impl ModelIndex {
    fn insert(&mut self, name: &str, model: Model) {
        if let Some(family) = mos_family(name) {
            if !self.families.contains(family) {
                self.families.insert(family.to_owned());
            }
        }
        self.vbic |= matches!(&model, Model::Foundry(m) if m.is_vbic());
        self.exact.insert(name.to_owned(), model);
    }
}

// Emit each specialized definition in its lexical parent. A call through
// another subcircuit must not capture that caller's local models or parameters.
#[derive(Clone, Copy)]
struct Frame<'a, 'b> {
    block: &'b Block<'a>,
    scope: &'b Scope,
    models: &'b ModelIndex,
    vbic: bool,
    declarations: &'b BTreeMap<String, &'b SpiceLine>,
    definitions: &'b RefCell<Vec<SpiceLine>>,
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

fn model_parts(args: &str) -> (&str, &str) {
    let (_, tail) = split(args);
    let end = tail
        .find(|c: char| c.is_whitespace() || matches!(c, '(' | ')' | '='))
        .unwrap_or(tail.len());
    let (kind, params) = tail.split_at(end);
    (kind, params.trim())
}

// Check the selected logical card before any device-specific lowering can
// discard, reorder or evaluate a repeated assignment.
fn validate_model(line: &SpiceLine, args: &str) -> Result<()> {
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
        Ok(())
    })
    .map_err(|e| located(line, format!(".model {name}: {e}")).into())
}

fn visit_model_params(params: &str, visit: impl FnMut(&str, &[&str]) -> Result<()>) -> Result<()> {
    let params = match params.strip_prefix('(') {
        Some(body) => body
            .strip_suffix(')')
            .ok_or("unclosed model parameter list")?,
        None => params,
    };
    visit_param_fields(&grouped_fields(params, true)?, visit)
}

fn parameter_name_start(token: &str) -> bool {
    token.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '_' | '$'))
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
                parameter_name_start(next)
                    && !prev.ends_with([
                        '+', '-', '*', '/', '^', '?', ':', '<', '>', '=', '&', '|', '!',
                    ])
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
    fn is_vbic(&self) -> bool {
        self.descriptor == "vbic13_4t"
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
            ("nmos" | "pmos", 77.) => "bsimbulk",
            ("nmos" | "pmos", 70.) => "bsimsoi_va",
            ("npn" | "pnp", 9.) => "vbic13_4t",
            _ => return Ok(None),
        };
        let polarity = if kind.starts_with('p') { "-1" } else { "1" };
        if !params.iter().any(|(k, _)| k == "type") {
            params.push(("type".into(), polarity.into()));
        }
        for (key, expr) in &mut params {
            match key.as_str() {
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

struct ModelInputs {
    name: ScopedName,
    symbols: Vec<(String, u64)>,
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
    ["d", "npn", "pnp"]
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

    fn record(&mut self, id: &str, scope: &Scope, name: &str, text: &str, routed: bool) {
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
        if !self.reads.contains_key(params) {
            self.reads.insert(params.into(), Self::dependencies(params));
        }
        let Some(reads) = &self.reads[params] else {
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
    let Some(kind @ (b'm' | b'n' | b'd' | b'q' | b's' | b'o')) =
        cmd.as_bytes().first().map(u8::to_ascii_lowercase)
    else {
        return Ok(None);
    };
    let fields = comma_fields(args)?;
    let end = fields
        .windows(2)
        .position(|w| w[1] == "=")
        .unwrap_or(fields.len());
    let pos = &fields[..end];
    if pos.first().is_some_and(|f| f.starts_with('(')) {
        return Ok(pos.get(1).copied());
    }
    Ok(match kind {
        b'd' => pos.get(2),
        b's' => pos.get(4),
        b'q' if end == fields.len() || fields[end].eq_ignore_ascii_case("m") => match pos {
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
struct RoutedCard {
    source: Option<SourceLine>,
    bounds: Env,
    requires_descriptor: bool,
}

#[derive(Default)]
pub(super) struct ModelRouter {
    cards: BTreeMap<String, RoutedCard>,
    folded_thermal: BTreeSet<String>,
    compiled: BTreeMap<String, Arc<zams_solve::ModelCard>>,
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

    // DeckPlan verifies paths before loading any native code.
    pub(super) fn libraries(
        paths: &[PathBuf],
        cache: &std::sync::Mutex<BTreeMap<PathBuf, Arc<zams_osdi::OsdiLibrary>>>,
    ) -> Result<Vec<Arc<zams_osdi::OsdiLibrary>>> {
        use zams_osdi::OsdiLibrary;
        if paths.is_empty() {
            return Ok(Vec::new());
        }
        let mut loaded = cache.lock().unwrap();
        let mut libraries = Vec::new();
        for path in paths {
            let library = match loaded.entry(path.clone()) {
                std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
                std::collections::btree_map::Entry::Vacant(e) => e.insert(
                    unsafe { OsdiLibrary::load(path) }
                        .map_err(|e| format!("{}: {e}", path.display()))?,
                ),
            };
            if library
                .model_names()
                .any(|n| n.eq_ignore_ascii_case("bsim4va"))
            {
                return Err(format!("{}: legacy bsim4va is unsupported. Build bsim4_ecl.osdi with crates/zams-osdi/pdk/prepare_bsim4_ecl.py and load it with --osdi", path.display()).into());
            }
            libraries.push(library.clone());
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
        for (name, routed) in self.cards {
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
                missing.insert(name, error);
                continue;
            };
            let mut builder = lib.instance(&card.model_type)?;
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
    let fields = tokens(rhs)?;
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
        let end = if open == b'{' {
            let mut depth = 1usize;
            s[1..].bytes().position(|c| {
                match c {
                    b'{' => depth += 1,
                    b'}' => depth -= 1,
                    _ => (),
                }
                depth == 0
            })
        } else {
            s[1..].bytes().position(|c| c == open)
        }
        .ok_or("unclosed expression or string")?
            + 2;
        let group = &s[..end];
        let seed = seed.indexed(group_index);
        group_index += 1;
        match open {
            b'{' => write!(text, "{:e}", eval(group, seed)?)?,
            b'\'' => match eval(group, seed) {
                Ok(x) => write!(text, "{x:e}")?,
                Err(_) => text.push_str(group),
            },
            _ => text.push_str(group),
        }
        s = &s[end..];
    }
    text.push_str(s);
    Ok(text)
}

#[derive(Default)]
struct Expansion<'a> {
    hb_spectrum: bool,
    dc_replaced: bool,
    sources: Sources,
    root_params: Option<Env>,
    list_bindings: Option<ListBindings>,
    current_multipliers: Env,
    tran_noise: bool,
    initial: initial::Voltages,
    startup: Startup,
    dc_list: Option<DcList>,
    passives: passive::Models,
    rf: crate::rf::Deck,
    statistics: Option<&'a Trial<'a>>,
    bound_statistics: BTreeSet<String>,
    bound_devices: BTreeMap<String, BTreeSet<String>>,
    spectre_hierarchy: Option<&'a crate::spectre::sampling::Hierarchy>,
    reference: bool,
    // The native parser also consumes expanded reference decks, but needs
    // scalar passives and does not accept ngspice instance parameters.
    ngspice: bool,
    reference_instance: Option<(&'a str, &'a mut String)>,
    collecting_temperature: bool,
    temperature: Option<f64>,
    grid_temperature: Option<(&'a TemperaturePlan, usize)>,
    selected_temperature: SelectedTemperature,
    deferred_temperature_error: Option<String>,
    router: ModelRouter,
    bins: bins::Bins,
    scale: Option<f64>,
    waves: Option<&'a crate::spectre::pwl::Files>,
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

// Only selected cards contribute. Ground aliases are already bound to node
// zero in every scope and never require a second expansion pass.
fn global_nodes(lines: &[SpiceLine]) -> BTreeSet<String> {
    lines
        .iter()
        .filter_map(|line| {
            let (cmd, args) = split(&line.text);
            cmd.eq_ignore_ascii_case(".global").then_some(args)
        })
        .flat_map(str::split_whitespace)
        .filter(|n| *n != "0" && !n.eq_ignore_ascii_case("gnd"))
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

impl<'a> Expansion<'a> {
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
            spectre_hierarchy: Some(hierarchy),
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
        self.measures.append(&mut devices.measures);
        self.current_multipliers
            .append(&mut devices.current_multipliers);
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
        std::mem::take(&mut self.passives).finish(out, self.scale.unwrap_or(1.), self.ngspice)?;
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
        let scalar = args.contains('=')
            || dialect_expression(args)
            || cmd.starts_with('r') && behavioral_resistance(args);
        let try_model = !cmd.starts_with('l') && frames.iter().any(|f| !f.declarations.is_empty());
        if !scalar && !try_model {
            return Ok(Some(line.text.clone()));
        }
        let (fields, rhs) = passive_fields(&cmd, args)?;
        let ic = rhs
            .as_deref()
            .map(|rhs| initial::inline_value(rhs, scope, seed))
            .transpose()
            .map_err(|e| format!("{cmd}: invalid ic value: {e}"))?;
        if let Some(volts) = ic.filter(|_| cmd.starts_with('c') && !self.ngspice) {
            self.startup.capacitors.insert(scope.name(&cmd), volts);
        }
        if try_model {
            if let Some(text) = self
                .passives
                .bind(&cmd, &fields, frames, self.seed, seed, ic)?
            {
                return Ok(Some(text));
            }
        }
        if !scalar {
            return Ok(Some(line.text.clone()));
        }
        let pin_count = if fields.first().is_some_and(|s| s.starts_with('(')) {
            1
        } else {
            2
        };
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
        let begin = tail
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(tail.len());
        let mut params = assignments(&tail[begin..], cmd.starts_with(['c', 'l']))?;
        let kind = &cmd[..1];
        let nominal = match (params.remove(kind), &tail[..begin]) {
            (Some(expr), []) => expr,
            (None, [_, ..]) => tail[..begin].join(" "),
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
            return Err(format!("unsupported {cmd} parameter {key}").into());
        }
        // The solver has one operating temperature. Only TNOM is scoped
        // to the instance, even if it declares a parameter named temper.
        let temp = lookup(&frames[0].scope.env, "temper")?;
        let delta = temp - scope.tnom;
        let factor = 1. + delta * (tc1 + delta * tc2);
        if !factor.is_finite() || factor <= 0. {
            return Err(
                format!("{cmd}: TC1/TC2 temperature factor must be finite and positive").into(),
            );
        }
        let terminals = || -> Result<[String; 2]> {
            terminal_fields(&pins.join(" "))
                .map(|s| scope.node(s, &self.globals))
                .collect::<Vec<_>>()
                .try_into()
                .map_err(|_| format!("expected two terminals on {cmd}").into())
        };
        if kind == "r" && behavioral_resistance(&nominal) {
            let mut resistance = scope.expressions.parse(&nominal, seed.named(kind))?;
            if self.reference {
                // ngspice's behavioral R ignores the subcircuit TNOM. Apply
                // the scoped correction once, keeping the live resistance law.
                if !self.ngspice || (tc1 == 0. && tc2 == 0.) {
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
            resistance.bind(&mut |e| match e {
                Expr::Voltage(a, b) => Ok(Expr::Voltage(
                    scope.node(a, &self.globals),
                    scope.node(b, &self.globals),
                )),
                Expr::Current(branch) => Ok(Expr::Current(scope.name(branch))),
                Expr::Name(k) => Ok(Expr::Number(lookup(env, k)?)),
                _ => unreachable!(),
            })?;
            let factor = factor / m / scope.multiplier;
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
        let x = number(&nominal, kind)?;
        let x = if kind == "c" { x * m } else { x / m };
        if self.ngspice && kind == "r" && (tc1 != 0. || tc2 != 0.) {
            // Keep the nominal value and let ngspice apply the coefficients.
            // With global TNOM, DTEMP restores the local (TEMP - TNOM).
            let mut text = format!("{cmd} {} {x:e} tc1={tc1:e} tc2={tc2:e}", pins.join(" "));
            let offset = frames[0].scope.tnom - scope.tnom;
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
                Extra::Resistor(terminals()?, x / scope.multiplier),
                line.source.clone(),
            ));
            return Ok(None);
        }
        let mut text = format!("{cmd} {} {x:e}", pins.join(" "));
        if let Some(value) = ic.filter(|_| kind == "l" || self.ngspice) {
            write!(text, " ic={value:e}")?;
        }
        Ok(Some(text))
    }
    fn soa(&mut self, args: &str, scope: &Scope) -> Result<()> {
        let fields = tokens(args)?;
        let (probe, limit) = match fields.as_slice() {
            [probe, limit] => (*probe, *limit),
            [probe, key, "=", limit] if key.eq_ignore_ascii_case("limit") => (*probe, *limit),
            _ => return Err("expected .soa PROBE LIMIT or .soa PROBE limit=LIMIT".into()),
        };
        let signal = crate::measure::Signal::parse(
            &probe.to_ascii_lowercase(),
            "tran",
            &|n| scope.probe_node(n, &self.globals),
            &|b| scope.path_to(b),
        )?;
        self.soa.push(crate::soa::Monitor::new(
            signal.label(),
            scope.value(limit, self.seed.named(&scope.path).named(args))?,
        )?);
        Ok(())
    }
    fn four(&mut self, a: &str, scope: &Scope) -> Result<()> {
        let fields = tokens(a)?;
        let (frequency, probes) = fields
            .split_first()
            .ok_or("expected .four FREQ PROBE ...")?;
        if probes.is_empty() {
            return Err("missing .four probe".into());
        }
        let hz = scope.value(frequency, self.seed.named(&scope.path).named(a))?;
        for probe in probes {
            self.four.push(crate::four::Request::new(
                hz,
                probe,
                |n| scope.probe_node(n, &self.globals),
                |b| scope.path_to(&b.to_ascii_lowercase()),
            )?);
        }
        Ok(())
    }
    fn set_dc_list(&mut self, source: &str, fields: &str, scope: &Scope) -> Result<()> {
        if self.dc_list.is_some() {
            return Err("multiple .dc analysis cards".into());
        }
        let fields = tokens(fields)?;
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
    ) -> Result<()> {
        let mut m = Measure::parse(
            args,
            |s| scope.probe_node(s, &self.globals),
            |s| scope.path_to(&s.to_ascii_lowercase()),
            |s| {
                let seed = self
                    .seed
                    .named(&scope.path)
                    .named(args)
                    .named(&s.to_ascii_lowercase());
                measurement_value(s, &scope.env, Some(seed), number)
            },
        )?;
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
    fn expand_sections(
        &mut self,
        block: &Block<'_>,
        scope: &mut Scope,
        params: &mut Parameters,
        mut selected: Option<&mut IncludeSites>,
        state: &mut Selection,
    ) -> Result<[Vec<SpiceLine>; 2]> {
        // Direct .alter declarations are visible to base guards, then the
        // selected alter section is replayed over the selected base.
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
                &block.alter_params,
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
                &BTreeSet::new(),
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
                    let file = self.include_cache.borrow_mut().load(line)?;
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
        let scope_key = self.seed.named(&scope.path);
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
                    state.predicate(args, params, scope, scope_key)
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
                    if let Some(temp) =
                        operating_temperature(&cmd, args).map_err(|e| located(line, e))?
                    {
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
                self.include_cache.borrow_mut().load(line)?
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
        self.pins = network.map(crate::rc::Network::pin_bindings);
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
            && (rebind_pins || !self.initial.is_empty() || (!self.reference && scoped))
        {
            *self = Self {
                globals,
                include_cache: self.include_cache.clone(),
                model_cache: self.model_cache.as_ref().map(|_| ModelCache::default()),
                root_params: self.root_params.as_ref().map(|_| Env::new()),
                sources: std::mem::take(&mut self.sources),
                hb_spectrum: self.hb_spectrum,
                temperature: self.temperature,
                grid_temperature: self.grid_temperature,
                statistics: self.statistics,
                seed: self.seed,
                waves: self.waves,
                reference: self.reference,
                ngspice: self.ngspice,
                reference_instance: self.reference_instance.take(),
                pins: network.map(crate::rc::Network::pin_bindings),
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

    // Return the local multiplier to emit on the specialized instance call.
    fn render(
        &mut self,
        b: &Block<'_>,
        outer: &[Frame<'_, '_>],
        mut scope: Scope,
        out: &mut Vec<SpiceLine>,
    ) -> Result<Option<f64>> {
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
        if let Some(temp) = self.temperature {
            scope.overrides.insert("temper".into(), temp);
        }
        // Hoist unconditional temperatures for forward references. After include
        // and conditional selection this same pass sees the effective cards.
        let mut defaults = Cow::Borrowed(&b.params.defs);
        let mut origins = Cow::Borrowed(&b.params.origins);
        // An argument unavailable at the provisional temperature still shadows its
        // formal default and any lexical binding. A temperature declaration that
        // reads it must resolve it, while device-only arguments can wait.
        for name in &scope.deferred_args {
            defaults.to_mut().remove(name);
            scope.env.hide(name);
        }
        let mut temperature_card = None;
        let mut tnom = None;
        for line in Block::merge(b.grid_lines.clone(), b.grid_changes.clone()) {
            let (cmd, args) = split(&line.text);
            let (has_temp, nominal) = hoist_temperature(&mut defaults, cmd, args, outer.is_empty())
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
        if outer.is_empty() && !defaults.contains_key("temper") {
            defaults.to_mut().insert("temper".into(), "27".into());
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
                let mut state = Selection::default();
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
                let mut block = Block::read(&mut sections[0].iter(), None)?;
                if !state.functions.is_empty() {
                    block.functions = Some(Arc::new(state.functions));
                }
                // Direct .alter definitions override the expanded base section.
                block.children.extend(b.children.clone());
                block.overlay(Block::read(&mut sections[1].iter(), None)?);
                let (Some((defaults, coordinates, error)), Some(previous)) = (&initial, previous)
                else {
                    break block;
                };
                let mut resolved = Scope::point(coordinates.clone());
                self.sources.clone().bind(&block, &mut resolved);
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
            if outer.is_empty() && b.guarded_temperature_list {
                let cards = Block::merge(block.grid_lines.clone(), block.grid_changes.clone());
                let active = temperature_list(&cards, self.seed)?;
                if let Some((plan, _)) = self.grid_temperature {
                    if active != plan.guarded_list.as_deref() {
                        return Err("conditional .temp list changes across sweep points".into());
                    }
                }
                block.remove_axes(active.is_some());
            }
            block.params = defs;
            block.swept_analyses = b.swept_analyses;
            block.name.clone_from(&b.name);
            block.ports.clone_from(&b.ports);
            let depth = self.includes.len();
            self.includes.extend(selected);
            let multiplier = self.render(&block, outer, scope, out)?;
            self.includes.truncate(depth);
            return Ok(multiplier);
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
                    if outer.is_empty()
                        && !matches!(k.as_str(), "temp" | "temper")
                        && k.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
                        && k.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
                    {
                        params.insert(k.clone(), x);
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
        // Release the potentially large top-level defaults before descending.
        drop(defaults);
        drop(origins);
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
            }
        }
        if let Some((line, expr)) = tnom.filter(|_| !self.collecting_temperature) {
            scope.tnom = scope
                .value(&expr, scope_key.named("tnom"))
                .map_err(|e| located(line, e))?;
            scope.local_tnom = !outer.is_empty();
        }
        let mut frames = outer.to_vec();
        let definitions = RefCell::new(vec![]);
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
        let parent_vbic = outer.last().is_some_and(|f| f.vbic);
        let lines = if let Some((plan, _)) = plan {
            &plan.body
        } else if b.changes.is_empty()
            && !bjt_pins
            && !routing
            && !parent_vbic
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
        let mut declarations = BTreeMap::new();
        let mut local_models = ModelIndex::default();
        for &line in lines {
            let (cmd, args) = split(&line.text);
            if !self.collecting_temperature && cmd.eq_ignore_ascii_case(".model") {
                declare_model(&mut declarations, line, args)?;
            } else if let (".spectre_card", Some(layout)) = (cmd, self.spectre_hierarchy) {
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
                    if let Some(cache) = &mut self.model_cache {
                        cache.record(&scope.definition, &scope, name, &line.text, route.is_some());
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
        let vbic = parent_vbic || models.vbic;
        frames.push(Frame {
            block: b,
            scope: &scope,
            models,
            declarations,
            vbic,
            definitions: &definitions,
        });
        let dummy = if vbic {
            b.private_thermal_dummy(lines, &frames)
        } else {
            None
        };
        let mut conditions = SpiceConditions::default();
        let mut elements = ElementNames::default();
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
            let key = self.seed.named(&scope.name(&c));
            if !conditions.select(&c, || scope.value(args, scope_key.named(args)))? {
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
                if let Some(expr) = temperature_options(&c, args)?.get("temp") {
                    self.selected_temperature.operating = Some(
                        scope
                            .value(expr, scope_key.named("temper"))
                            .map_err(|e| located(l, e))?,
                    );
                }
                continue;
            }
            // Check the selected cards before any device (including K) is
            // extracted from the SPICE deck for separate stamping.
            elements.declare(&c, l.source.as_ref())?;
            if let Some((shunt, node)) = &dummy {
                if std::ptr::eq(*shunt, l) {
                    self.router.folded_thermal.insert(node.clone());
                    continue;
                }
            }
            let bjt_area = |model: &str, area: &str| {
                let model = model.to_ascii_lowercase();
                frames
                    .iter()
                    .rev()
                    .any(|f| f.models.exact.contains_key(&model))
                    && scope.value(area, key).is_ok()
            };
            let rebound = if let Some(pins) = &mut self.pins {
                pins.bind(
                    l,
                    &scope.path,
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
            if let Some((text, points)) = self
                .waves
                .map(|w| w.source(l, &mut self.inputs))
                .transpose()?
                .flatten()
            {
                let (text, local) = if c.starts_with('i') {
                    crate::cards::take_scalar_option(&text, "m")?
                } else {
                    (text.as_str().into(), None)
                };
                let fields = tokens(split(&text).1)?;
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
                    if let Some(local) = local {
                        write!(text, " m={local}")?;
                    }
                    out.push(SpiceLine { text, source: None });
                }
                let (sin, cos) = (phase % 360.).to_radians().sin_cos();
                self.extra.push((
                    Extra::FileSource {
                        name: scope.name(&c),
                        pins: [scope.node(p, &self.globals), scope.node(n, &self.globals)],
                        voltage: c.starts_with('v'),
                        multiplier: m,
                        points: crate::spectre::pwl::scaled(points, m)
                            .map_err(|e| located(l, e))?,
                        dc: dc.map(|bias| bias * m),
                        ac: zams_solve::Complex64::new(mag * cos, mag * sin) * m,
                        polar: (!ac.is_empty()).then_some((mag * m, phase)),
                    },
                    l.source.clone(),
                ));

                continue;
            }
            if m != 1. {
                self.current_multipliers.insert(scope.name(&c), m);
            }
            if !scope.path.is_empty()
                && c.starts_with(['v', 'i'])
                && self.sources.samples(&scope.path, &c)
            {
                if let Some(text) = self.sources.lower_sampled(&l.text)? {
                    out.push(rendered(text));
                    continue;
                }
            }
            if let Some((source, fields)) = dc_list_args(&c, a) {
                self.set_dc_list(source, fields, &scope)
                    .map_err(|e| located(l, e))?;
                continue;
            }
            match c.as_ref() {
                ".spectre_card" if self.spectre_hierarchy.is_some() => {
                    let layout = self.spectre_hierarchy.unwrap();
                    let text = layout
                        .bind_card(a.parse()?, &scope.env, &scope.path)
                        .map_err(|e| located(l, e))?;
                    out.push(rendered(text));
                }
                ".meas" | ".measure" => {
                    self.measure(a, &scope, crate::expr::measurement_scalar)
                        .map_err(|e| located(l, e))?;
                }
                ".global" => out.push(rendered(crate::cards::physical_card(&l.text, None).into())),
                ".four" => self.four(a, &scope).map_err(|e| located(l, e))?,
                ".soa" => self.soa(a, &scope).map_err(|e| located(l, e))?,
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
                ".hbnoise" | ".pnoise" => {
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
                        pins,
                        file,
                        multiplier,
                    } = crate::touchstone::spice_args(a).map_err(|e| located(l, e))?;
                    let origin = l.source.clone().ok_or("missing nport source location")?;
                    let file =
                        crate::touchstone::filename(file, &origin).map_err(|e| located(l, e))?;
                    let local = multiplier
                        .map(|expr| scope.value(expr, key.named("m")))
                        .transpose()
                        .map_err(|e| located(l, e))?;
                    if self.reference {
                        let option = local.map(|m| format!(" m={m:e}")).unwrap_or_default();
                        out.push(rendered(format!(
                            "{c} {} nport file=\"{}\"{option}",
                            pins.join(" "),
                            file.display()
                        )));
                    }
                    self.rf.nports.push(crate::touchstone::Instance {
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
                    let (mut pos, defs) =
                        parse_header(a, lowercase, edit.is_some() && !self.collecting_temperature)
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
                    if native_call
                        && frames[i + 1..]
                            .iter()
                            .any(|f| f.models.exact.contains_key(sub.as_ref()))
                    {
                        let layout = self.spectre_hierarchy.unwrap();
                        let text = layout
                            .bind_card(index.parse()?, &scope.env, &scope.path)
                            .map_err(|e| located(l, e))?;
                        out.push(rendered(text));
                        continue;
                    }
                    let identity = Arc::as_ptr(child).cast();
                    if let Some(start) = self.active.iter().position(|(id, _)| *id == identity) {
                        let path = self.active[start..].iter().map(|(_, name)| name.as_str());
                        let error = call_error(subcircuits::cycle(path, &sub));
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
                    // The argument resolver memoizes sibling expressions.
                    // Only their evaluated bindings cross the call boundary.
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
                    self.serial += 1;
                    let id = format!("__zams_instance_{}", self.serial);
                    let mut definition =
                        vec![rendered(format!(".subckt {id} {}", child.ports.join(" ")))];
                    // In a lexical hierarchy the inherited option belongs to
                    // the frame declaring the child, just like its parameters.
                    let parent = frames[i].scope;
                    let nominal_scope = if scope.local_tnom
                        && (!parent.local_tnom || scope.tnom.to_bits() != parent.tnom.to_bits())
                        && !solver_uses_lexical_tnom()
                    {
                        &scope
                    } else {
                        parent
                    };
                    let child_scope = Scope {
                        expressions: scope.expressions.clone(),
                        multiplier: scope.multiplier,
                        pending_m,
                        process_values: parent.process_values.clone(),
                        process_args,
                        definition: id.clone(),
                        path,
                        prefix: OnceCell::new(),
                        ports,
                        pin_owners,
                        env: parent.env.child(),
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
                    let result = self.render(child, &frames[..=i], child_scope, &mut definition);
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
                    if let Some(m) = multiplier {
                        call.push_str(&format!(" m={m:e}"));
                    }
                    out.push(rendered(call));
                    definition.push(rendered(format!(".ends {id}")));
                    frames[i].definitions.borrow_mut().extend(definition);
                }
                _ if matches!(
                    c.as_bytes().first(),
                    Some(b'b' | b'k' | b'e' | b'g' | b'f' | b'h')
                ) =>
                {
                    let mut extra = Extra::parse(
                        &scope.name(&c),
                        &c,
                        a,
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
                            let text = table.reference(&c, a).map_err(|e| located(l, e))?;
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
                            out.extend(transfer.reference(&c, a, &tag)?.into_iter().map(rendered));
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
                ".temp" => out.push(rendered(format!(
                    ".temp {:e}",
                    lookup(&scope.env, "temper")?
                ))),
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
                    let (options, remaining) = take_options(a, &["scale", "temp", "tnom"])?;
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
                        write!(options_text, " temp={:e}", lookup(&scope.env, "temper")?)?;
                    }
                    if options.contains_key("tnom") && (!self.reference || outer.is_empty()) {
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
                _ if c.starts_with('q') && (vbic || a.contains('=')) => {
                    let instance = if vbic {
                        vbic_instance(
                            &c,
                            a,
                            &frames,
                            dummy.as_ref().map(|(_, node)| node.as_str()),
                            key,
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
                        let (pos, params) = instance::device_header(a)?;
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
                _ if c.starts_with(['c', 'r']) || c.starts_with('l') && a.contains('=') => {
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
                _ if c.starts_with('d') && a.contains('=') => {
                    let text = instance::diode_text(&c, a, &frames, key, &mut self.passives)
                        .map_err(|e| located(l, e))?;
                    out.push(rendered(text));
                }
                _ if c.starts_with(['n', 'm']) => {
                    let (pos, mut defs) = mos_header(a, &frames)?;
                    if !self.reference && !defs.is_empty() {
                        let model = pos.last().and_then(|name| {
                            frames.iter().rev().find_map(|f| f.declarations.get(name))
                        });
                        // These native CMC models expose Verilog-A $mfactor
                        // for SPICE M. Resolve the model in the instance scope.
                        if model.is_some_and(|l| cmc_mfactor(split(&l.text).1)) {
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
                    let (p, rest) = split(a);
                    let (n, rhs) = split(rest);
                    // An explicit DC operand is a scalar, even if it starts
                    // with a function that also names a waveform.
                    if c.starts_with(['v', 'i'])
                        && sources::positional_waveform(rhs).map_err(|e| located(l, e))?
                    {
                        out.push(rendered(grouped()?));
                        continue;
                    }
                    let (kind, rest) = split(rhs);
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
                    if let Ok(x) = scope.value(rhs, key) {
                        out.push(rendered(format!("{c} {p} {n} {x:e}")));
                    } else {
                        out.push(rendered(grouped()?));
                    }
                }
                _ if dialect_expression(a) && a.contains(['{', '\'']) => {
                    out.push(rendered(grouped()?));
                }
                _ => out.push(l.clone()),
            }
        }
        conditions.finish()?;
        if !models.exact.is_empty() {
            let table = shared.unwrap_or_else(|| {
                local_table.shadows = local_models
                    .exact
                    .into_keys()
                    .filter(|k| !local_table.bins.contains_key(k))
                    .collect();
                Arc::new(local_table)
            });
            self.bins.register(scope, table, local);
        }
        out.extend(definitions.into_inner());
        Ok(multiplier)
    }
}

#[cfg(test)]
mod router_tests;

#[cfg(test)]
mod parameter_diagnostics {
    use super::*;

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
                &[18., 3., 3., 100.],
                &[18., 4., 4., 100.],
                &[22., 9., 9., 100.],
                &[22., 11., 11., 100.],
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

    fn elaborate(src: &str) -> Result<SpiceDeck> {
        Ok(Template::new(&cards(src), 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0)
    }

    fn op_bits(deck: &SpiceDeck) -> Result<Vec<u64>> {
        assert!(deck.libraries.is_empty());
        // These tests use only built-in devices.
        let mut circuit = unsafe { deck.build_circuit()? };
        let op = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        Ok(op.iter().map(|x| x.to_bits()).collect())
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
            vbic: false,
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
        assert_eq!(expansion.selected_temperature.operating, Some(5.));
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
                // Only the explicit argument comes from caller. The default
                // base belongs to bank, even after a sibling shadows it.
                let (base, delta) = if path.ends_with(".xhot") {
                    (30., 7.)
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
            cache.record(&parent.definition, &parent, name, &line.text, false);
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
