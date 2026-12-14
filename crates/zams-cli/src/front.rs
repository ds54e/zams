//! Specialize conditional subcircuits before the ordinary solver netlist pass.
//! Each invocation retains its SPICE instance name and local model namespace.
use crate::{
    cards::{split, Cards},
    deck::DcList,
    devices::Extra,
    expr::Expr,
    measure::Measure,
    Result,
};
use std::{
    borrow::Cow,
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    path::{Path, PathBuf},
    sync::Arc,
};
use zams_solve::{
    parse_spice_lines, SourceLine, SpiceConditions, SpiceDeck, SpiceLine, SpiceTemplate, SweepGrid,
};

mod bins;
pub(crate) use bins::base as mos_family;
mod draws;
pub(crate) use draws::{DrawKey, DrawLedger};
mod capacitor;
mod sources;
mod statistics;
use crate::spectre::statistics::{Trial, Variation};
pub(crate) use sources::Sources;
pub(crate) use statistics::{sample_hierarchy, sampled_overrides};
mod instance;
mod w;
use instance::{instance_text, mos_header, scale_geometry, vbic_instance};

type Env = BTreeMap<String, f64>;
type IncludeSites = BTreeSet<(Arc<Path>, usize)>;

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

/// One lexical hierarchy and one sweep grid for the entire invocation.
pub struct Template<'a> {
    meter_native_lines: bool,
    body: Body<'a>,
    rows: Option<&'a crate::rows::RowAxis>,
    seed: u64,
    files: &'a crate::spectre::pwl::Files,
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
        measurements: Vec<&'a str>,
        four: Vec<&'a str>,
        soa: Vec<&'a str>,
    },
    Specialized {
        root: Block<'a>,
        sources: Sources,
        grid: SweepGrid,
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
    Ok(())
}

// Commands that use the solver parser directly still need the same CLI
// checks. Their expanded element names already include the instance path.
pub(crate) fn parse_spice_file(path: impl AsRef<Path>) -> Result<SpiceDeck> {
    let path = path.as_ref();
    let cards = Cards::load(path)?;
    if cards.spectre.is_empty() && cards.has_deferred_cards() {
        return parse_spice_cards(&cards);
    }
    checked_deck(zams_solve::parse_spice_file(path)?)
}

// Use the same section-selected cards for the initial analysis and witness.
pub(crate) fn parse_spice_cards(cards: &Cards) -> Result<SpiceDeck> {
    let lines = if cards.has_deferred_cards() {
        let template = Template::new(cards, 0)?;
        if template.point_count() != 1 {
            return Err("expected a single deck point".into());
        }
        template
            .render_reference(0, cards, &mut BTreeSet::new(), None, false)?
            .into_owned()
    } else {
        cards.spice_lines()?.to_vec()
    };
    checked_deck(parse_spice_lines(lines)?)
}

fn checked_deck(deck: SpiceDeck) -> Result<SpiceDeck> {
    validate_options(&deck)?;
    let mut names = ElementNames::default();
    for element in deck.elements() {
        names.declare(&element.name, element.location.as_ref())?;
    }
    Ok(deck)
}

fn validate_options(deck: &SpiceDeck) -> Result<()> {
    // Check the effective options after conditional selection and dialect
    // lowering, including flags and options from included files.
    for name in deck.options.keys() {
        match name.as_str() {
            "temp" | "tnom" | "scale" | "reltol" | "abstol" | "vntol" | "gmin" | "method"
            | "errpreset" | "trtol" | "switch" | "trannoise_fmax" | "trannoise_seed"
            | "trannoise_scale" | "trannoise_flicker" => (),
            "rseries" => {
                return Err("unknown .options name rseries. Place an explicit resistor in series with each inductor".into());
            }
            _ if name.starts_with("trannoise_") => {
                return Err(format!("unsupported transient noise option {name}").into());
            }
            _ => return Err(format!("unknown .options name {name}").into()),
        }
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

fn prepare_lines(lines: &mut [SpiceLine], sources: &Sources) -> Result<()> {
    let mut scopes = vec![(ElementNames::default(), BTreeMap::new())];
    for line in lines {
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".subckt") {
            scopes.push(Default::default());
        } else if cmd.eq_ignore_ascii_case(".ends") {
            scopes.pop();
        } else if let Some((elements, models)) = scopes.last_mut() {
            if cmd.eq_ignore_ascii_case(".model") {
                declare_model(models, line, args)?;
            } else {
                elements.declare(cmd, line.source.as_ref())?;
                if let Some(text) = sources
                    .lower(&line.text, scopes.len() == 1)
                    .map_err(|e| located(line, e))?
                {
                    line.text = text;
                }
            }
        }
    }
    Ok(())
}

fn meter_lines(lines: &mut Vec<SpiceLine>) {
    crate::rf::insert_line_meters(lines, |l| (&l.text, true), |l, text| l.text = text);
}

impl<'a> Template<'a> {
    pub fn new(cards: &'a Cards, seed: u64) -> Result<Self> {
        Self::with_pins(cards, seed, None, DrawKey::new(seed, 0))
    }
    pub fn with_pins(
        cards: &'a Cards,
        seed: u64,
        pins: Option<Arc<crate::rc::Network>>,
        grid_key: DrawKey,
    ) -> Result<Self> {
        if let Some(first) = cards.spectre.first() {
            let case = |template: &'a crate::spectre::Template| {
                Self {
                    rows: template.rows.as_ref(),
                    body: Body::Spectre(template),
                    seed,
                    files: &cards.waves,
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
            || cards.statistics.is_some()
            || !cards.waves.is_empty()
            || pins.is_some()
            || cards.has_deferred_cards();
        let mut depth = 0;
        let mut measurements = Vec::new();
        let mut four = Vec::new();
        let mut soa = Vec::new();
        for l in &cards.lines {
            let (cmd, args) = split(&l.text);
            let c = cmd.to_ascii_lowercase();
            // Once routing is required, scanning another full model body
            // for dialect features cannot change the choice of elaborator.
            // Block::read still sees and validates every declaration.
            if specialize && c == ".model" {
                continue;
            }
            specialize |= c.starts_with('p') && c != "pre_osdi"
                // The native grid binds every axis as a parameter. Source
                // biases must be applied separately at each point.
                || (c == ".step" && sources::step_source(args).is_some())
                || c.starts_with(['w', 'y'])
                || matches!(
                    c.as_str(),
                    ".sp" | ".pz" | ".xf" | ".hb" | ".hbnoise" | ".pnoise" | ".data" | ".trannoise"
                )
                || dc_list_args(&c, args).is_some()
                || crate::rows::data_reference(&c, args)?.is_some()
                || dialect_expression(args)
                || (c.starts_with('r') && behavioral_resistance(args))
                || (c == ".model"
                    && (args.contains(['{', '\''])
                        || model_parts(args).0.eq_ignore_ascii_case("w")
                        || foundry_kind(args).is_some()
                        || model_parts(args).0.eq_ignore_ascii_case("c")
                        || cmc_mfactor(args)
                        || bins::base(split(args).0).is_some()))
                || (matches!(c.as_str(), ".option" | ".options")
                    && args.to_ascii_lowercase().contains("scale")
                    && !take_options(args, &["scale"])?.0.is_empty())
                || (c.starts_with('m')
                    && args
                        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                        .any(|s| {
                            s.eq_ignore_ascii_case("length") || s.eq_ignore_ascii_case("width")
                        }))
                || (depth > 0 && !temperature_options(&c, args)?.is_empty())
                || (c.starts_with(['r', 'c', 'd', 'q', 'l', 'i']) && args.contains('='));
            match c.as_str() {
                ".subckt" => depth += 1,
                ".ends" => depth -= 1,
                ".meas" | ".measure" => {
                    measurements.push(args);
                    specialize |= depth != 0;
                }
                ".four" => {
                    four.push(args);
                    specialize |= depth != 0;
                }
                ".soa" => {
                    soa.push(args);
                    specialize |= depth != 0;
                }
                ".nodeset" => specialize = true,
                _ => {
                    specialize |= matches!(
                        c.as_bytes().first(),
                        Some(b'b' | b'e' | b'f' | b'g' | b'h' | b'k')
                    )
                }
            }
        }
        let body = if specialize {
            Self::specialized(Block::read(&mut cards.lines.iter(), None)?, grid_key, cards)?
        } else {
            let sources = Sources::new(
                cards.lines.iter().map(|l| l.text.as_str()),
                cards.use_waveform(),
            );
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
            // The native solver multiplies suffixes in binary. Pass parameter
            // bindings in decimal so they agree with CLI measurement operands.
            for line in &mut lines {
                let (cmd, args) = split(&line.text);
                if cmd.eq_ignore_ascii_case(".global") {
                    line.text
                        .truncate(crate::cards::global_line(&line.text, None).len());
                } else if [".param", ".step", ".temp"]
                    .iter()
                    .any(|c| cmd.eq_ignore_ascii_case(c))
                {
                    line.text = format!("{cmd} {}", crate::expr::decimal_bindings(args));
                }
            }
            prepare_lines(&mut lines, &sources)?;
            if cards.meter_native_lines {
                meter_lines(&mut lines);
            }
            lines.iter_mut().for_each(normalize_mils);
            Body::Native {
                template: SpiceTemplate::from_lines(lines)?,
                measurements,
                four,
                soa,
            }
        };
        Self {
            rows: cards.rows.as_ref(),
            body,
            seed,
            files: &cards.waves,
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
        // A guarded list has to be selected before scheduling the Cartesian
        // grid. Use the same parameter and include processing as the point pass.
        let selected;
        if root.guarded_temperature_list {
            let initial = GridPlan::from_lines(&root.defaults, axes.iter().copied(), seed)?;
            (_, selected) = initial.select_declarations(&root, seed, Env::new())?;
            let [base, changes] = &selected;
            let active = Block::merge(
                Block::read(&mut base.iter(), None)?.grid_lines,
                Block::read(&mut changes.iter(), None)?.grid_lines,
            );
            if temperature_list(&active, seed)?.is_some() {
                axes = active;
            }
        }
        let sources = Sources::new(axes.iter().map(|l| l.text.as_str()), cards.use_waveform());
        root.remove_axes(
            !root.guarded_temperature_list && temperature_list(&axes, seed)?.is_some(),
        );
        let plan = GridPlan::from_lines(&root.defaults, axes.iter().copied(), seed)?;
        let (grid, temperature) = plan.build(rows, Some((&root, seed)))?;
        // Keep the expressions when coordinates can depend on a draw. The
        // initial grid still determines scheduling and Cartesian point order.
        let resample = !grid.axes().is_empty()
            && (root.defaults.values().any(|v| statistical_expression(v))
                || axes.iter().any(|l| statistical_expression(&l.text)));
        Ok(Body::Specialized {
            trial_axes: if resample {
                axes.into_iter().cloned().collect()
            } else {
                vec![]
            },
            sources,
            temperature,
            root,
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
                seed,
                files: &cards.waves,
                meter_native_lines: cards.meter_native_lines,
                pins: pins.clone(),
            }
            .validate_rows()?;
            cases.push((epoch, case));
            Ok(())
        };
        // Without .alter, the control plot itself supplies the run label.
        let has_alters = sections.peek().is_some();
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
            if case.axes().iter().any(|k| k == "alter") {
                return Err("the alter sweep axis is already in use".into());
            }
            count = count
                .checked_add(case.point_count())
                .ok_or(".alter point count overflow")?;
            ends.push(count);
        }
        Ok(Self {
            rows: None,
            body: Body::Alter { cases, ends },
            files: &cards.waves,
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
        if self.binding_rows().is_none() {
            return Ok(self.grid().coordinates(index)?);
        }
        let (inner, mut bindings) = self.row_point(index)?;
        bindings.extend(self.grid().coordinates(inner)?);
        Ok(bindings)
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
            Body::Specialized { grid, .. } => grid,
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
            ..
        } = body
        {
            let mut data = Expansion {
                reference: true,
                ngspice,
                reference_instance: instance,
                seed: DrawKey::new(case.seed, 0),
                waves: Some(self.files),
                ..Default::default()
            };
            let mut out = Vec::new();
            let coordinates = if case.rows.is_some() {
                case.point_parameters(point)?
            } else {
                grid.coordinates(point)?
            };
            data.sources = sources.at_point(&coordinates)?;
            data.set_point_temperature(
                root,
                &coordinates,
                temperature,
                point / grid.point_count(),
                inputs,
            )?;
            data.render_point(root, &coordinates, case.pins.as_deref(), &mut out)?;
            data.finish_bins(&mut out)?;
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
            waves: Some(self.files),
            ..Default::default()
        };
        data.set_point_temperature(root, &coordinates, temperature, 0, &mut BTreeSet::new())?;
        data.render_point(root, &coordinates, None, &mut Vec::new())?;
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
            trial_axes,
            ..
        } = &self.body
        {
            if !trial_axes.is_empty() {
                let plan = GridPlan::from_lines(&root.defaults, trial_axes, key)?;
                let (trial, temperature) = plan.build(self.rows, Some((root, key)))?;
                // Each scheduled point must retain its ordinal on every axis.
                fn shape(grid: &SweepGrid) -> impl Iterator<Item = (&str, usize)> {
                    grid.axes()
                        .iter()
                        .map(|(name, values)| (name.as_str(), values.len()))
                }
                if !shape(grid).eq(shape(&trial)) {
                    return Err("statistical draw changed the sweep grid shape".into());
                }
                let (inner, mut bindings) = self.row_point(index)?;
                bindings.extend(trial.coordinates(inner)?);
                return Ok((bindings, Some(temperature)));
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
            waves: Some(self.files),
            ..Default::default()
        };
        let deck = match &self.body {
            Body::Alter { .. } => unreachable!(),
            Body::Spectre(template) => {
                let (i, bindings) = self.row_point(index)?;
                let (template, index) =
                    sampled.map_or_else(|| (template.at_point(index), i), |t| (t, 0));
                let deck = template.point(index, &bindings, &mut data.extra, &mut data.rf)?;
                if let Some(hierarchy) = &template.spice_devices {
                    data.bind_spice_devices(hierarchy, &deck)?;
                }
                if template.dc_list.is_some() || !template.measurements.is_empty() {
                    let scope = Scope {
                        env: deck.parameters.clone(),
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
                deck
            }
            Body::Native {
                template,
                measurements,
                four,
                soa,
            } => {
                let deck = template.point(index)?;
                let scope = Scope {
                    env: deck.parameters.clone(),
                    ..Default::default()
                };
                for &args in measurements {
                    data.measure(args, &scope, crate::expr::scalar)?;
                }
                for &args in four {
                    data.four(args, &scope)?;
                }
                for &args in soa {
                    data.soa(args, &scope)?;
                }
                deck
            }
            Body::Specialized {
                root,
                sources,
                temperature,
                grid,
                ..
            } => {
                data.sources = sources.at_point(&coordinates)?;
                data.set_point_temperature(
                    root,
                    &coordinates,
                    trial_temperature.as_ref().unwrap_or(temperature),
                    index / grid.point_count(),
                    inputs,
                )?;
                let mut out = Vec::new();
                data.render_point(root, &coordinates, self.pins.as_deref(), &mut out)?;
                data.check_statistics()?;
                inputs.append(&mut data.inputs);
                data.finish_bins(&mut out)?;
                if let Some(scale) = data.scale {
                    scale_geometry(&mut out, scale)?;
                }
                prepare_lines(&mut out, &data.sources)?;
                if self.meter_native_lines {
                    meter_lines(&mut out);
                }
                out.iter_mut().for_each(normalize_mils);
                parse_spice_lines(out)?
            }
        };
        validate_options(&deck)?;
        if data.dc_list.is_some() && deck.dc.is_some() {
            return Err("multiple .dc analysis cards".into());
        }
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
            ),
            coordinates,
        ))
    }
}

// The solver's native SPICE grammar has only power-of-ten suffixes.
// Preserve device and terminal names when forwarding literal card values.
pub(super) fn normalize_mils(line: &mut SpiceLine) {
    if !line
        .text
        .as_bytes()
        .windows(3)
        .any(|w| w.eq_ignore_ascii_case(b"mil"))
    {
        return;
    }
    let (cmd, args) = split(&line.text);
    let values = match cmd.as_bytes().first().map(u8::to_ascii_lowercase) {
        Some(b'v' | b'i' | b'r' | b'c' | b'l') => split(split(args).1).1,
        Some(b'.') if !cmd.eq_ignore_ascii_case(".subckt") => args,
        _ => args.split_once('=').map_or("", |(_, tail)| tail),
    };
    if !values.is_empty() {
        let start = line.text.len() - values.len();
        let normalized = crate::expr::normalize_literals(values, true);
        line.text.replace_range(start.., &normalized);
    }
}

pub(super) fn statistical_expression(s: &str) -> bool {
    function_calls(s)
        .any(|name| name.eq_ignore_ascii_case("gauss") || name.eq_ignore_ascii_case("agauss"))
}

fn function_calls(s: &str) -> impl Iterator<Item = &str> {
    s.match_indices('(').map(|(i, _)| {
        s[..i]
            .trim_end()
            .rsplit(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .next()
            .unwrap_or("")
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
    if fields.len() <= 1
        || fields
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
) -> Result<Option<String>> {
    let mut options = temperature_options(cmd, args)?;
    if let Some(temp) = options.remove("temp") {
        let defs = defaults.to_mut();
        defs.insert("temper".into(), temp);
        if top_level && cmd.eq_ignore_ascii_case(".temp") {
            defs.entry("temp".into()).or_insert_with(|| "temper".into());
        }
    }
    Ok(options.remove("tnom"))
}

// Extract selected options while retaining the other fields in their original order.
pub(super) fn take_options(args: &str, names: &[&str]) -> Result<(Defs, String)> {
    let fields = tokens(args)?;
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
    Comma,
    CommaOnly,
    Laplace,
    Table,
}
fn scan_fields(s: &str, mode: Fields) -> Result<Vec<&str>> {
    let spectre = mode == Fields::Spectre;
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
                if c == '=' {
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
    // As in the native reader, commas separate assignments even when a
    // continuation puts the comma immediately before the parameter name.
    let t = comma_fields(s)?;
    let i = t.windows(2).position(|w| w[1] == "=").unwrap_or(t.len());
    let pos = t[..i]
        .iter()
        .filter(|s| !s.eq_ignore_ascii_case("params:"))
        .flat_map(|s| terminal_fields(s))
        .map(str::to_ascii_lowercase)
        .collect();
    Ok((pos, assignments(&t[i..])?))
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

fn assignments(rest: &[&str]) -> Result<Defs> {
    Ok(ordered_assignments(rest)?.into_iter().collect())
}

pub(super) fn visit_assignments(
    mut rest: &[&str],
    mut visit: impl FnMut(&str, &[&str]) -> Result<()>,
) -> Result<()> {
    while let [name, "=", tail @ ..] = rest {
        let n = tail
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(tail.len());
        if n == 0 {
            return Err("missing parameter value".into());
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

#[derive(Clone, Default)]
struct Block<'a> {
    name: String,
    ports: Vec<String>,
    defaults: Defs,
    alter_params: BTreeSet<String>,
    formal_m: bool,
    lines: Vec<&'a SpiceLine>,
    changes: Vec<&'a SpiceLine>,
    swept_analyses: Option<&'a BTreeSet<String>>,
    deferred_temperature: bool,
    guarded_temperature_list: bool,
    grid_lines: Vec<&'a SpiceLine>,
    grid_changes: Vec<&'a SpiceLine>,
    children: BTreeMap<String, Arc<Block<'a>>>,
}
impl<'a> Block<'a> {
    fn has_deferred_parameters(&self) -> bool {
        self.lines.iter().chain(&self.changes).any(|l| {
            let cmd = split(&l.text).0;
            cmd.eq_ignore_ascii_case(".param") || crate::cards::is_include(cmd)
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
        self.alter_params = overlay.defaults.keys().cloned().collect();
        // An unconditional replacement .temp is hoisted with the defaults.
        // Replaying the base card must not reset it before a deferred guard.
        if overlay
            .grid_lines
            .iter()
            .any(|line| split(&line.text).0.eq_ignore_ascii_case(".temp"))
        {
            self.alter_params.insert("temper".into());
        }
        self.defaults.extend(overlay.defaults);
        self.children.extend(overlay.children);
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
    fn step_name(args: &str) -> Option<&str> {
        let mut words = args.split_whitespace();
        let mut key = words.next()?;
        if matches!(key, "lin" | "oct" | "dec") {
            key = words.next()?;
        }
        if key == "param" {
            key = words.next()?;
        }
        Some(key)
    }
    fn key(line: &SpiceLine) -> Option<String> {
        let (cmd, args) = split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        match cmd.as_str() {
            ".step" => Some(format!(
                ".step {}",
                Self::step_name(&args.to_ascii_lowercase())?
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
    ) -> Result<Vec<&'a SpiceLine>> {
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
        if let Some(analyses) = self.swept_analyses.filter(|_| check_replacements) {
            for &line in &changes {
                if analyses.contains(&split(&line.text).0.to_ascii_lowercase()) {
                    return Err(crate::rows::alter_replacement(line));
                }
            }
        }
        Ok(Self::merge(lines, changes))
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
            if c.eq_ignore_ascii_case(".if") {
                conditional_depth += 1;
            }
            if c.eq_ignore_ascii_case(".endif") {
                conditional_depth = conditional_depth.saturating_sub(1);
            }
            if conditional_depth > 0 && c.eq_ignore_ascii_case(".step") {
                return Err(".step requires the top level of the deck".into());
            }
            if conditional_depth > 0 && c.eq_ignore_ascii_case(".subckt") {
                return Err(format!("unsupported conditional declaration {}", l.text).into());
            }
            if c.eq_ignore_ascii_case(".subckt") {
                let (mut names, defaults) = header(a)?;
                if names.is_empty() {
                    return Err("missing subcircuit name".into());
                }
                let name = names.remove(0);
                if defer_children || b.children.contains_key(&name) {
                    let body = lines.as_slice();
                    Self::skip_definition(lines, &name)?;
                    if defer_children {
                        b.lines.push(l);
                        b.lines.extend(&body[..body.len() - lines.len()]);
                    } else {
                        eprintln!("warning: {}", located(l, format!("duplicate .subckt {name} in the same scope, keeping first definition")));
                    }
                    continue;
                }
                let mut child = Self::read(lines, Some(split(a).0))?;
                child.ports = names;
                child.formal_m = defaults.contains_key("m");
                for (k, v) in defaults {
                    child.defaults.entry(k).or_insert(v);
                }
                b.children.insert(name, Arc::new(child));
            } else if c.eq_ignore_ascii_case(".ends") {
                if name.is_none_or(|n| !a.is_empty() && !a.eq_ignore_ascii_case(n)) {
                    return Err("unexpected .ends".into());
                }
                return Ok(b);
            } else if conditional_depth == 0 && c.eq_ignore_ascii_case(".param") {
                b.defaults.extend(param_defs(a)?);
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
fn lookup(env: &Env, k: &str) -> Result<f64> {
    env.get(k)
        .copied()
        .or(match k {
            "pi" => Some(std::f64::consts::PI),
            "temper" => Some(27.),
            _ => None,
        })
        .ok_or_else(|| format!("undefined parameter {k}").into())
}

pub(super) fn bound_value(s: &str, env: &Env) -> Result<f64> {
    constant(s, None, &mut |k| lookup(env, k))
}

pub(super) fn sweep_value(s: &str, defs: &Defs) -> Result<f64> {
    let mut env = Env::new();
    constant(s, None, &mut |k| {
        resolve(k, defs, &mut env, &mut BTreeSet::new(), DrawKey::default())
    })
}

fn value(s: &str, env: &Env, seed: DrawKey) -> Result<f64> {
    constant(s, Some(seed), &mut |k| lookup(env, k))
}
fn resolve(
    k: &str,
    defs: &Defs,
    env: &mut Env,
    active: &mut BTreeSet<String>,
    seed: DrawKey,
) -> Result<f64> {
    resolve_with(k, defs, env, active, seed, &mut |_| Ok(None))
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
    ) -> Result<(Defs, [Vec<SpiceLine>; 2])> {
        let mut data = Expansion {
            // A guard can need a step coordinate unavailable at grid creation.
            // Recheck the list operands in the fully selected point scope.
            collecting_temperature: true,
            seed,
            ..Default::default()
        };
        let mut scope = Scope::point(coordinates);
        scope.env.clone_from(&scope.overrides);
        let mut defs = self.defs.as_ref().clone();
        let mut includes = BTreeSet::new();
        let sections = data.expand_sections(root, &mut scope, &mut defs, Some(&mut includes))?;
        Ok((defs, sections))
    }

    // Evaluate deferred temperature only when an axis actually reads it.
    // Row bindings select declarations but cannot bind ordinary grid parameters.
    fn build(
        &self,
        rows: Option<&crate::rows::RowAxis>,
        source: Option<(&Block<'_>, DrawKey)>,
    ) -> Result<(SweepGrid, TemperaturePlan)> {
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
        let mut shared: Option<SweepGrid> = None;
        for row in 0..rows.map_or(1, |r| r.rows.len()).max(1) {
            let mut grid = SweepGrid::default();
            let mut selected = None;
            let coordinates = || {
                rows.into_iter()
                    .flat_map(|r| r.bindings(row))
                    .map(|(key, v)| (key.clone(), v))
                    .collect()
            };
            for &(cmd, args, at) in &self.axes {
                let mut parameters = parameters.filter(|_| {
                    cmd.eq_ignore_ascii_case(".temp")
                        || Block::step_name(&args.to_ascii_lowercase()) == Some("temp")
                });
                let mut defs = Cow::Borrowed(self.defs.as_ref());
                let mut constants = Env::new();
                let mut temper_axis = None;
                let mut binding = |k: &str, defs: &Defs| -> Result<Option<f64>> {
                    if columns
                        .iter()
                        .any(|c| c == k || (c == "temp" && k == "temper"))
                    {
                        return Err(format!("inner sweep grid depends on row parameter {k}").into());
                    }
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
                        return Ok(value);
                    }
                    if k == "temper" {
                        temper_axis.get_or_insert(at.cloned());
                    }
                    Ok(None)
                };
                let consumed = grid
                    .take_card(cmd, args, |s| {
                        constant(s, Some(self.rng.named(s)), &mut |k| {
                            // Literal temperature lists need no guards, which
                            // may themselves depend on a sweep coordinate.
                            if let Some((root, seed)) = parameters.take() {
                                let (selected, _) =
                                    self.select_declarations(root, seed, coordinates())?;
                                defs = Cow::Owned(selected);
                            }
                            let value = resolve_with(
                                k,
                                &defs,
                                &mut constants,
                                &mut BTreeSet::new(),
                                self.rng,
                                &mut |k| binding(k, &defs),
                            )?;
                            if matches!(defs, Cow::Owned(_)) && defs.contains_key(k) {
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
                        .map_err(|e| zams_api::AmsError::ProtocolViolation(e.to_string()))
                    })
                    .map_err(|e| located_at(at, e))?;
                if consumed
                    && shared.as_ref().is_some_and(|first| {
                        first.axes()[grid.axes().len() - 1] != *grid.axes().last().unwrap()
                    })
                {
                    return Err(located_at(
                        at,
                        format!(
                            "inner sweep grid depends on row-selected temperature (row {})",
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
            if selected.is_none() && !temperature_plan.list_parameters.contains_key(&row) {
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
    env: &mut Env,
    active: &mut BTreeSet<String>,
    seed: DrawKey,
    binding: &mut impl FnMut(&str) -> Result<Option<f64>>,
) -> Result<f64> {
    if let Some(x) = binding(k)? {
        return Ok(x);
    }
    if let Some(x) = env.get(k) {
        return Ok(*x);
    }
    let Some(s) = defs.get(k) else {
        return lookup(env, k);
    };
    if !active.insert(k.into()) {
        return Err(format!("circular .param dependency at {k}").into());
    }
    let x = constant(s, Some(seed.named(k)), &mut |k| {
        resolve_with(k, defs, env, active, seed, binding)
    })?;
    active.remove(k);
    env.insert(k.into(), x);
    Ok(x)
}
#[derive(Default)]
struct Scope {
    // Extracted devices bypass the solver's hierarchy expansion.
    multiplier: f64,
    process_values: statistics::ProcessValues,
    // Map each forwarded formal to the parameter whose process draw it carries.
    process_args: BTreeMap<String, String>,
    definition: String,
    path: String,
    ports: BTreeMap<String, String>,
    // Original connections of formals redirected to extraction taps. A child
    // pin on the same net must still validate against the schematic owner.
    pin_owners: BTreeMap<String, String>,
    env: Env,
    overrides: Env,
    deferred_args: BTreeSet<String>,
    tnom: f64,
}
impl Scope {
    fn point(overrides: Env) -> Self {
        Self {
            overrides,
            multiplier: 1.,
            tnom: 27.,
            ..Self::default()
        }
    }
    fn declare(&mut self, defs: &mut Defs, mut declarations: Defs) {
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
                self.env.remove(&key);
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
        if n.contains(['.', '%']) && !globals.contains(n) && !self.ports.contains_key(n) {
            self.path_to(&n.to_ascii_lowercase())
        } else {
            self.node(n, globals)
        }
    }
    fn node(&self, n: &str, globals: &BTreeSet<String>) -> String {
        let n = n.to_ascii_lowercase();
        if n == "0" || n == "gnd" {
            return "0".into();
        }
        if globals.contains(&n) {
            return zams_solve::escape_spice_name(&n).into_owned();
        }
        self.ports.get(&n).cloned().unwrap_or_else(|| self.name(&n))
    }
    fn pin_owner(&self, n: &str, globals: &BTreeSet<String>) -> String {
        self.pin_owners
            .get(&n.to_ascii_lowercase())
            .cloned()
            .unwrap_or_else(|| self.node(n, globals))
    }
}
// Emit each specialized definition in its lexical parent. A call through
// another subcircuit must not capture that caller's local models or parameters.
#[derive(Clone, Copy)]
struct Frame<'a, 'b> {
    block: &'b Block<'a>,
    scope: &'b Scope,
    models: &'b BTreeMap<String, Option<FoundryModel>>,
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
        .find(|c: char| c.is_whitespace() || c == '(')
        .unwrap_or(tail.len());
    let (kind, params) = tail.split_at(end);
    (kind, params.trim())
}

fn visit_model_params(params: &str, visit: impl FnMut(&str, &[&str]) -> Result<()>) -> Result<()> {
    let params = params
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or(params);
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

fn foundry_kind(args: &str) -> Option<(&str, &str)> {
    let (kind, params) = model_parts(args);
    (["nmos", "pmos", "npn", "pnp"]
        .iter()
        .any(|k| kind.eq_ignore_ascii_case(k))
        && params.to_ascii_lowercase().contains("level"))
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

    fn parse(args: &str, env: &Env, seed: DrawKey) -> Result<Option<Self>> {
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
        let level = value(level, env, seed.named("level"))?;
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

// Keep the source and bounds of emitted cards for descriptor binding. The
// native parser consumes bin metadata even when the DSO accepts those fields.
#[derive(Default)]
pub(super) struct ModelRouter {
    cards: BTreeMap<String, (Option<zams_solve::SourceLine>, Env)>,
    folded_thermal: BTreeSet<String>,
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
                let x = value(expr, &scope.env, seed)?;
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
        self.cards
            .insert(scope.name(name), (line.source.clone(), bounds));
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
        for (name, (source, bounds)) in self.cards {
            let card = deck
                .models
                .get_mut(&name)
                .ok_or_else(|| format!("missing routed model {name}"))?;
            let origin = source.map(|loc| format!("{loc}: ")).unwrap_or_default();
            let Some(lib) = libraries.iter().find(|lib| {
                lib.model_names()
                    .any(|n| n.eq_ignore_ascii_case(&card.model_type))
            }) else {
                let error = format!(
                    "{origin}model {name} requires loaded OSDI descriptor {}",
                    card.model_type
                );
                missing.insert(name, error);
                continue;
            };
            let mut builder = lib.instance(&card.model_type)?;
            for (key, val) in bounds {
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

fn model_value(expr: &str, env: &Env, key: DrawKey) -> Result<String> {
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
    env: &Env,
    key: DrawKey,
    mut local_tnom: Option<f64>,
) -> Result<String> {
    let (_, args) = split(&line.text);
    let (kind, params) = model_parts(args);
    if local_tnom.is_none() && !dialect_expression(params) {
        return group_values(&line.text, env, key);
    }
    let mut text = format!(".model {} {kind}", split(args).0);
    visit_model_params(params, |name, expr| {
        if name.eq_ignore_ascii_case("tnom") {
            local_tnom = None;
        }
        let value = model_value(&expr.join(" "), env, key.named(&name.to_ascii_lowercase()))?;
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
fn ac_values(fields: &[&str], env: &Env, key: DrawKey) -> Result<(f64, f64)> {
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

fn scalar_ac_source(rhs: &str, env: &Env, key: DrawKey) -> Result<Option<String>> {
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
fn group_values(mut s: &str, env: &Env, seed: DrawKey) -> Result<String> {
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
            b'{' => write!(text, "{:e}", value(group, env, seed)?)?,
            b'\'' => match value(group, env, seed) {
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
    sources: Sources,
    current_multipliers: Env,
    tran_noise: bool,
    dc_list: Option<DcList>,
    capacitors: capacitor::Capacitors,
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
    active: Vec<*const ()>,
    inputs: BTreeSet<PathBuf>,
    includes: IncludeSites,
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
            globals: hierarchy
                .lines
                .iter()
                .map(|l| split(&l.text))
                .filter(|(cmd, _)| *cmd == ".global")
                .flat_map(|(_, args)| args.split_whitespace())
                .map(str::to_ascii_lowercase)
                .collect(),
            ..Default::default()
        };
        devices.render(&root, &[], scope, &mut Vec::new())?;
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
    ) -> Result<bool> {
        let mut unresolved = false;
        let selected = conditions
            .select(cmd, || match predicate() {
                Err(e) if provisional || self.collecting_temperature => {
                    if !provisional {
                        self.deferred_temperature_error
                            .get_or_insert_with(|| located(line, e));
                    }
                    unresolved = true;
                    Ok(1.)
                }
                result => result,
            })
            .map_err(|e| located(line, e))?;
        if unresolved {
            // Consume the unresolved arm, then move past it. This disables the
            // whole remaining chain until its .endif, including a possible .else.
            conditions.select(".elseif", || -> Result<f64> { Ok(0.) })?;
        }
        Ok(selected)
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
        // The solver has one operating temperature. Walk selected declarations
        // in instance order before evaluating any temperature-dependent devices.
        let mut temperature = None;
        let mut seen = BTreeSet::new();
        loop {
            let mut declarations = Expansion {
                collecting_temperature: true,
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
            if temperature == selected {
                if let Some(error) = declarations.deferred_temperature_error {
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
        self.capacitors
            .finish(out, self.scale.unwrap_or(1.), self.reference)?;
        std::mem::take(&mut self.bins).render(
            out,
            self.scale.unwrap_or(1.),
            self.seed,
            self.reference,
            &mut self.router,
        )
    }
    fn passive(
        &mut self,
        line: &SpiceLine,
        frames: &[Frame<'_, '_>],
        seed: DrawKey,
    ) -> Result<Option<String>> {
        let scope = frames.last().unwrap().scope;
        let (cmd, args) = split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        let env = &scope.env;
        let fields = tokens(args)?;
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
            return Ok(Some(format!("{cmd} {}", group_values(args, env, seed)?)));
        }
        let begin = tail
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(tail.len());
        let mut params = assignments(&tail[begin..])?;
        let kind = &cmd[..1];
        let nominal = match (params.remove(kind), &tail[..begin]) {
            (Some(expr), []) => expr,
            (None, [_, ..]) => tail[..begin].join(" "),
            _ => return Err(format!("expected one {kind} value on {cmd}").into()),
        };
        let number = |expr: &str, key: &str| value(expr, env, seed.named(key));
        let mut coefficient = |key| params.remove(key).map_or(Ok(0.), |s| number(&s, key));
        let tc1 = coefficient("tc1")?;
        let tc2 = coefficient("tc2")?;
        let ic = if matches!(kind, "c" | "l") {
            params
                .remove("ic")
                .map(|rhs| number(&rhs, "ic"))
                .transpose()?
        } else {
            None
        };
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
            let mut resistance = Expr::parse_with_seed(&nominal, Some(seed.named(kind)))?;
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
                    "{cmd} {} R={{{law}*{factor:e}}}",
                    pins.join(" ")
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
            let factor = factor / scope.multiplier;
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
        let x = number(&nominal, kind)?;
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
        match (kind, ic) {
            ("l", Some(current)) => write!(text, " ic={current:e}")?,
            ("c", _) => {
                capacitor::initial_voltage(&mut text, ic, self.reference, &scope.name(&cmd))?
            }
            _ => {}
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
            value(limit, &scope.env, self.seed.named(&scope.path).named(args))?,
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
        let hz = value(frequency, &scope.env, self.seed.named(&scope.path).named(a))?;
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
            .map(|(i, field)| value(field, &scope.env, key.indexed(i as u64)))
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
            |s| scope.probe_node(&s.to_ascii_lowercase(), &self.globals),
            |s| scope.path_to(&s.to_ascii_lowercase()),
            |s| {
                let seed = self
                    .seed
                    .named(&scope.path)
                    .named(args)
                    .named(&s.to_ascii_lowercase());
                let expr = Expr::parse_with_numbers(s, Some(seed), number)?;
                eval_constant(expr, s, &mut |k| lookup(&scope.env, k))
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
        defs: &mut Defs,
        mut selected: Option<&mut IncludeSites>,
    ) -> Result<[Vec<SpiceLine>; 2]> {
        // Direct .alter parameters are already hoisted into defs. Keep them
        // visible to base guards, then replay the alter section in source order.
        Ok([
            self.expand_includes(
                &block.lines,
                scope,
                defs,
                selected.as_deref_mut(),
                &block.alter_params,
            )?,
            self.expand_includes(&block.changes, scope, defs, selected, &BTreeSet::new())?,
        ])
    }

    // Includes introduce declarations into the caller. Carry their parameter
    // values into subsequent predicates and keep subcircuit bodies lexical.
    // With no selection set, only discover sources visible without file I/O.
    fn expand_includes(
        &mut self,
        lines: &[&SpiceLine],
        scope: &mut Scope,
        defs: &mut Defs,
        mut selected: Option<&mut IncludeSites>,
        protected: &BTreeSet<String>,
    ) -> Result<Vec<SpiceLine>> {
        let parameters = |mut declarations: Defs| {
            if !protected.is_empty() {
                declarations.retain(|name, _| !protected.contains(name));
            }
            declarations
        };
        let load = |line: &SpiceLine| -> Result<(Cards, Defs)> {
            let file = Cards::included(line)?;
            let defaults = Block::read(&mut file.lines.iter(), None)?.defaults;
            Ok((file, defaults))
        };
        // A later unconditional include has the same forward visibility as
        // an inline .param in Block::read. Keep the file for source-order
        // replay, but never open a guarded include or enter another cell.
        let mut files = BTreeMap::new();
        let mut forward = Defs::new();
        let mut nested = 0usize;
        let mut saw_guard = false;
        for (index, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".subckt") {
                saw_guard |= nested == 0 && cmd.eq_ignore_ascii_case(".if");
                nested += 1;
            } else if cmd.eq_ignore_ascii_case(".endif") || cmd.eq_ignore_ascii_case(".ends") {
                nested = nested.saturating_sub(1);
            } else if selected.is_some() && saw_guard && nested == 0 {
                if crate::cards::is_include(cmd) {
                    let (file, defaults) = load(line)?;
                    forward.extend(defaults.clone());
                    files.insert(index, (file, defaults));
                } else if !files.is_empty() && cmd.eq_ignore_ascii_case(".param") {
                    forward.extend(param_defs(args)?);
                }
            }
        }
        scope.declare(defs, parameters(forward));
        let mut out = Vec::new();
        let mut conditions = SpiceConditions::default();
        let scope_key = self.seed.named(&scope.path);
        let mut depth = 0usize;
        let mut guard_depth = 0usize;
        let mut replay_defaults = false;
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
                ".endif" => guard_depth = guard_depth.saturating_sub(1),
                _ => {}
            }
            if !self.select_line(&mut conditions, &cmd, line, selected.is_none(), || {
                constant(args, Some(scope_key.named(args)), &mut |k| {
                    resolve(k, defs, &mut scope.env, &mut BTreeSet::new(), scope_key)
                })
            })? {
                continue;
            }
            if !crate::cards::is_include(&cmd) {
                self.sources.bind_selected(&cmd, scope);
                if cmd == ".param" {
                    // Block::read already hoisted the final unconditional values.
                    // Replay only after an active declaration can override them.
                    replay_defaults |= guard_depth > 0;
                    if replay_defaults {
                        scope.declare(defs, parameters(param_defs(args)?));
                    }
                } else {
                    if let Some(temp) = operating_temperature(&cmd, args)? {
                        let mut temperatures = Defs::from([("temper".into(), temp)]);
                        if cmd == ".temp" && scope.path.is_empty() && !defs.contains_key("temp") {
                            temperatures.insert("temp".into(), "temper".into());
                        }
                        scope.declare(defs, parameters(temperatures));
                    }
                    out.push(line.clone());
                }
                continue;
            }
            let Some(selected) = selected.as_deref_mut() else {
                continue;
            };
            replay_defaults = true;
            let loc = line.source.as_ref().ok_or("missing include origin")?;
            let key = (loc.file.clone(), loc.line);
            if !self.includes.insert(key.clone()) {
                return Err(format!("{loc}: cyclic conditional include").into());
            }
            let (mut file, defaults) = if let Some(loaded) = files.remove(&index) {
                loaded
            } else {
                load(line)?
            };
            self.inputs.append(&mut file.inputs);
            scope.declare(defs, parameters(defaults));
            let lines: Vec<_> = file.lines.iter().collect();
            out.extend(self.expand_includes(&lines, scope, defs, Some(selected), protected)?);
            self.includes.remove(&key);
            selected.insert(key);
        }
        conditions.finish()?;
        Ok(out)
    }

    fn render_point(
        &mut self,
        root: &Block<'_>,
        coordinates: &Env,
        network: Option<&'a crate::rc::Network>,
        out: &mut Vec<SpiceLine>,
    ) -> Result<()> {
        let scope = || Scope::point(coordinates.clone());
        self.pins = network.map(crate::rc::Network::pin_bindings);
        self.render(root, &[], scope(), out)?;
        if self.reference && self.pins.is_none() {
            return Ok(());
        }
        // Only selected declarations count. A later sibling or deferred
        // include can declare a global after a private port was allocated.
        let globals = out
            .iter()
            .filter_map(|line| {
                let (cmd, args) = split(&line.text);
                cmd.eq_ignore_ascii_case(".global").then_some(args)
            })
            .flat_map(str::split_whitespace)
            .map(str::to_ascii_lowercase)
            .collect::<BTreeSet<_>>();
        if let Some(node) = self.router.folded_thermal.intersection(&globals).next() {
            return Err(format!("VBIC thermal node {node} is global").into());
        }
        let collision = self
            .pins
            .as_ref()
            .is_some_and(|pins| pins.conflicts(&globals));
        let scoped = !self.extra.is_empty()
            || self.rf.xf.is_some()
            || self.rf.pz.is_some()
            || !self.rf.ports.is_empty()
            || !self.rf.nports.is_empty()
            || !self.rf.lines.is_empty()
            || !self.measures.is_empty()
            || !self.soa.is_empty()
            || !self.four.is_empty();
        if !globals.is_empty() && (collision || (!self.reference && scoped)) {
            *self = Self {
                globals,
                sources: std::mem::take(&mut self.sources),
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

    fn render(
        &mut self,
        b: &Block<'_>,
        outer: &[Frame<'_, '_>],
        mut scope: Scope,
        out: &mut Vec<SpiceLine>,
    ) -> Result<()> {
        let identity = std::ptr::from_ref(b).cast();
        if self.active.contains(&identity) {
            return Err("recursive subcircuit cycle".into());
        }
        self.active.push(identity);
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
        let mut defaults = std::borrow::Cow::Borrowed(&b.defaults);
        // An argument unavailable at the provisional temperature still shadows its
        // formal default and any lexical binding. A temperature declaration that
        // reads it must resolve it, while device-only arguments can wait.
        for name in &scope.deferred_args {
            defaults.to_mut().remove(name);
            scope.env.remove(name);
        }
        let mut tnom = None;
        for line in Block::merge(b.grid_lines.clone(), b.grid_changes.clone()) {
            let (cmd, args) = split(&line.text);
            if let Some(expr) = hoist_temperature(&mut defaults, cmd, args, outer.is_empty())? {
                tnom = Some(expr);
            }
        }
        if outer.is_empty() && !defaults.contains_key("temper") {
            defaults.to_mut().insert("temper".into(), "27".into());
        }
        for k in defaults.keys() {
            scope.env.remove(k);
        }
        let deferred_source = outer.is_empty() && self.sources.bind(b, &mut scope);
        if deferred_source || b.deferred_temperature || b.has_deferred_parameters() {
            let mut selected = BTreeSet::new();
            let mut defs = defaults.into_owned();
            scope.env.extend(scope.overrides.clone());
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
                sections = self.expand_sections(
                    b,
                    &mut scope,
                    &mut defs,
                    (!provisional).then_some(&mut selected),
                )?;
                let mut block = Block::read(&mut sections[0].iter(), None)?;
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
                scope.env.clone_from(&scope.overrides);
                defs.clone_from(defaults);
                self.deferred_temperature_error.clone_from(error);
                selected.clear();
            };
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
            block.defaults = defs;
            block.swept_analyses = b.swept_analyses;
            block.name.clone_from(&b.name);
            block.ports.clone_from(&b.ports);
            self.includes.extend(selected.iter().cloned());
            self.render(&block, outer, scope, out)?;
            for key in selected {
                self.includes.remove(&key);
            }
            self.active.pop();
            return Ok(());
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
        let locals = defaults
            .keys()
            .chain(scope.overrides.keys())
            .cloned()
            .collect::<BTreeSet<_>>();
        scope.env.append(&mut scope.overrides);
        for k in locals {
            let x = resolve(
                &k,
                &defaults,
                &mut scope.env,
                &mut BTreeSet::new(),
                scope_key,
            );
            if self.collecting_temperature {
                // A device-only parameter may be undefined at the preliminary
                // temperature. Required temperature dependencies must resolve.
                if k == "temper" {
                    x?;
                }
            } else {
                let x = x?;
                out.push(SpiceLine {
                    text: format!(".param {k}={x:e}"),
                    source: None,
                });
            }
        }
        if outer.is_empty() && self.collecting_temperature {
            self.selected_temperature.temper = scope.env.get("temper").copied();
            self.selected_temperature.temp = scope.env.get("temp").copied();
        }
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
        if let Some(expr) = tnom.filter(|_| !self.collecting_temperature) {
            scope.tnom = value(&expr, &scope.env, scope_key.named("tnom"))?;
        }
        let mut frames = outer.to_vec();
        let definitions = RefCell::new(vec![]);
        let merged;
        let bjt_pins = self.pins.as_ref().is_some_and(|pins| pins.has_bjt);
        let routing = !self.reference
            && b.lines.iter().chain(&b.changes).any(|l| {
                let (cmd, args) = split(&l.text);
                cmd.eq_ignore_ascii_case(".model") && foundry_kind(args).is_some()
            });
        let parent_vbic = outer
            .iter()
            .any(|f| f.models.values().flatten().any(FoundryModel::is_vbic));
        let lines = if b.changes.is_empty()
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
            merged = b.selected_lines(!self.collecting_temperature, |conditions, line| {
                let (cmd, args) = split(&line.text);
                self.select_line(conditions, &cmd.to_ascii_lowercase(), line, false, || {
                    value(args, &scope.env, scope_key.named(args))
                })
            })?;
            &merged
        };
        let mut declarations = BTreeMap::new();
        let mut models = BTreeMap::new();
        for &line in lines {
            let (cmd, args) = split(&line.text);
            if !self.collecting_temperature && cmd.eq_ignore_ascii_case(".model") {
                declare_model(&mut declarations, line, args)?;
            } else if let (".spectre_card", Some(layout)) = (cmd, self.spectre_hierarchy) {
                if let Some(name) = layout.model_name(args.parse()?) {
                    models.insert(name.to_ascii_lowercase(), None);
                }
            } else if cmd.eq_ignore_ascii_case(".global") {
                if let Some(pins) = &mut self.pins {
                    pins.declare_globals(args);
                }
            }
        }
        if let Some(pins) = &mut self.pins {
            pins.allocate_ports(&scope.path, &mut scope.ports, lines, &self.globals);
        }
        let mut local_bins = BTreeMap::new();
        for (name, &line) in &declarations {
            let key = scope_key.named(name);
            let bin = self
                .bins
                .read(line, name, &scope.env, key)
                .map_err(|e| located(line, e))?;
            let route = if let Some(bin) = bin {
                local_bins.insert(name.clone(), bin);
                None
            } else if routing {
                FoundryModel::parse(split(&line.text).1, &scope.env, key)
                    .map_err(|e| located(line, e))?
            } else {
                None
            };
            models.insert(name.clone(), route);
        }
        frames.push(Frame {
            block: b,
            scope: &scope,
            models: &models,
            declarations: &declarations,
            definitions: &definitions,
        });
        let vbic = parent_vbic || models.values().flatten().any(FoundryModel::is_vbic);
        let dummy = if vbic {
            b.private_thermal_dummy(lines, &frames)
        } else {
            None
        };
        let mut conditions = SpiceConditions::default();
        let mut elements = ElementNames::default();
        for &l in lines {
            let (cmd, args) = split(&l.text);
            let c = cmd.to_ascii_lowercase();
            let key = self.seed.named(&scope.name(&c));
            if !conditions.select(&c, || value(args, &scope.env, scope_key.named(args)))? {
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
                    self.selected_temperature.operating =
                        Some(value(expr, &scope.env, scope_key.named("temper"))?);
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
            let rebound = if let Some(pins) = &mut self.pins {
                pins.bind(
                    l,
                    &scope.path,
                    |name| scope.pin_owner(name, &self.globals),
                    |sub| {
                        frames
                            .iter()
                            .rev()
                            .find_map(|f| f.block.children.get(sub))
                            .map(|child| child.ports.as_slice())
                    },
                    // Resolve the model before counting pins, including when
                    // it is followed by alternating parameter/value pairs.
                    |args| {
                        mos_header(args, &frames)?
                            .0
                            .len()
                            .checked_sub(1)
                            .ok_or_else(|| "missing device model".into())
                    },
                    |model, area| {
                        frames
                            .iter()
                            .rev()
                            .any(|f| f.models.contains_key(&model.to_ascii_lowercase()))
                            && value(area, &scope.env, key).is_ok()
                    },
                )
                .map_err(|e| located(l, e))?
            } else {
                None
            };
            let mut l = rebound.as_ref().unwrap_or(l);
            // Forward only the local M to native elaboration. Extracted file
            // sources need the product along the entire instance path.
            let normalized;
            let mut local_m = 1.;
            if c.starts_with('i') {
                if let Some((before, expr, after)) = crate::cards::scalar_option(&l.text, "m")? {
                    local_m = value(expr, &scope.env, key.named("m")).map_err(|e| located(l, e))?;
                    normalized = SpiceLine {
                        text: format!("{before}m={local_m:e}{after}"),
                        source: l.source.clone(),
                    };
                    l = &normalized;
                }
            }
            let (_, a) = split(&l.text);
            let rendered = |text| SpiceLine {
                text,
                source: l.source.clone(),
            };
            if let Some((text, points)) = self
                .waves
                .map(|w| w.source(l, &mut self.inputs))
                .transpose()?
                .flatten()
            {
                let (text, local, multiplier) = if c.starts_with('i') {
                    let (text, local) = crate::cards::take_scalar_option(&text, "m")?;
                    let multiplier = zams_solve::SourceMultiplier::new(scope.multiplier * local_m)
                        .map_err(|e| located(l, e))?;
                    (text, local, multiplier)
                } else {
                    (
                        text.as_str().into(),
                        None,
                        zams_solve::SourceMultiplier::ONE,
                    )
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
                // Match native elaboration by scaling the magnitude before
                // resolving the phasor into real and imaginary components.
                let mag = multiplier.apply(mag).map_err(|e| located(l, e))?;
                let (sin, cos) = (phase % 360.).to_radians().sin_cos();
                self.extra.push((
                    Extra::FileSource {
                        name: scope.name(&c),
                        pins: [scope.node(p, &self.globals), scope.node(n, &self.globals)],
                        voltage: c.starts_with('v'),
                        multiplier,
                        points,
                        dc,
                        ac: zams_solve::Complex64::new(mag * cos, mag * sin),
                        polar: (!ac.is_empty()).then_some((mag, phase)),
                    },
                    l.source.clone(),
                ));

                continue;
            }
            if c.starts_with('i') {
                let m = scope.multiplier * local_m;
                if m != 1. {
                    self.current_multipliers.insert(scope.name(&c), m);
                }
            }
            if let Some((source, fields)) = dc_list_args(&c, a) {
                self.set_dc_list(source, fields, &scope)
                    .map_err(|e| located(l, e))?;
                continue;
            }
            match c.as_str() {
                ".spectre_card" if self.spectre_hierarchy.is_some() => {
                    let layout = self.spectre_hierarchy.unwrap();
                    let text = layout
                        .bind_card(a.parse()?, &scope.env)
                        .map_err(|e| located(l, e))?;
                    out.push(rendered(text));
                }
                ".meas" | ".measure" => {
                    self.measure(a, &scope, crate::expr::scalar)
                        .map_err(|e| located(l, e))?;
                }
                ".global" => out.push(rendered(crate::cards::global_line(&l.text, None).into())),
                ".four" => self.four(a, &scope)?,
                ".soa" => self.soa(a, &scope)?,
                ".hb" => {
                    let card = crate::rf::hb_fields(a).map_err(|e| located(l, e))?;
                    let grid = if let Some((fund, k)) = card.grid {
                        Some((
                            value(fund, &scope.env, key.named("fund"))?,
                            value(k, &scope.env, key.named("harmonics"))?,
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
                    let eval = |s| value(s, &scope.env, key);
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
                    let eval = |s| value(s, &scope.env, key);
                    self.rf.set_xf(
                        pins,
                        crate::rf::sweep(scale, eval(count)?, eval(start)?, eval(stop)?)?,
                    )?;
                }
                ".sp" => {
                    let (sweep, noise, mixed) =
                        crate::rf::spice_sweep(a, |s| value(s, &scope.env, key))
                            .map_err(|e| located(l, e))?;
                    self.rf.set_sweep(sweep).map_err(|e| located(l, e))?;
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
                    let (pins, file) =
                        crate::touchstone::spice_args(a).map_err(|e| located(l, e))?;
                    let origin = l.source.clone().ok_or("missing nport source location")?;
                    let file = crate::touchstone::filename(file, &origin)?;
                    if self.reference {
                        out.push(rendered(format!(
                            "{c} {} nport file=\"{}\"",
                            pins.join(" "),
                            file.display()
                        )));
                    }
                    self.rf.nports.push(crate::touchstone::Instance {
                        name: scope.name(&c),
                        pins: pins.iter().map(|n| scope.node(n, &self.globals)).collect(),
                        file,
                        origin,
                    });
                }
                _ if c.starts_with('p') && c != "pre_osdi" => {
                    let port = crate::rf::spice_port(&c, a, |field, s| {
                        value(s, &scope.env, key.named(field))
                    })
                    .map_err(|e| located(l, e))?;
                    self.rf.ports.push(crate::rf::Port {
                        name: scope.name(&c),
                        pins: port.pins.map(|n| scope.node(&n, &self.globals)),
                        ..port
                    });
                    if self.reference {
                        out.push(l.clone());
                    }
                }
                ".ic" if statistical_expression(a) => {
                    // A voltage assignment owns its draw regardless of which
                    // other initial conditions share the card.
                    let mut text = c.clone();
                    visit_param_fields(&comma_fields(a)?, |target, fields| {
                        let (target, fields) = if target.eq_ignore_ascii_case("v") {
                            let (node, rest) = fields.split_first().ok_or("missing .ic node")?;
                            (
                                format!("v{node}"),
                                rest.strip_prefix(&["="]).unwrap_or(rest),
                            )
                        } else {
                            (target.to_owned(), fields)
                        };
                        let draw = key.named(&target.to_ascii_lowercase());
                        let rhs = group_values(&fields.join(" "), &scope.env, draw)?;
                        write!(text, " {target}={rhs}")?;
                        Ok(())
                    })?;
                    out.push(rendered(text));
                }
                ".nodeset" => {
                    if self.reference {
                        out.push(l.clone());
                    }
                    let (pos, defs) = header(a)?;
                    if !pos.is_empty() || defs.is_empty() {
                        return Err("expected .nodeset V(node)=value".into());
                    }
                    for (k, v) in defs {
                        let n = k
                            .strip_prefix("v(")
                            .and_then(|s| s.strip_suffix(')'))
                            .ok_or("invalid .nodeset")?;
                        self.extra.push((
                            Extra::Nodeset(
                                scope.probe_node(n, &self.globals),
                                value(&v, &scope.env, key.named(&k))?,
                            ),
                            l.source.clone(),
                        ));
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
                    let (mut pos, defs) = header(a)?;
                    let sub = pos.pop().ok_or("missing subcircuit name")?;
                    let (i, child) = frames
                        .iter()
                        .enumerate()
                        .rev()
                        .find_map(|(i, f)| f.block.children.get(&sub).map(|child| (i, child)))
                        .ok_or_else(|| format!("unknown subcircuit {sub}"))?;
                    // A forward model declaration in a selected arm can hide
                    // the cell. Replay the original device in that lexical scope.
                    if native_call && frames[i + 1..].iter().any(|f| f.models.contains_key(&sub)) {
                        let layout = self.spectre_hierarchy.unwrap();
                        let text = layout
                            .bind_card(index.parse()?, &scope.env)
                            .map_err(|e| located(l, e))?;
                        out.push(rendered(text));
                        continue;
                    }
                    if pos.len() != child.ports.len() {
                        return Err(format!("port count mismatch for {sub}").into());
                    }
                    if self.collecting_temperature && !child.may_select_temperature() {
                        continue;
                    }
                    let mut overrides = Env::new();
                    let formal_m =
                        child.formal_m || (native_call && child.defaults.contains_key("m"));
                    let mut multiplier = None;
                    let mut process_args = BTreeMap::new();
                    let mut deferred_args = BTreeSet::new();
                    let mut arguments = statistics::Arguments::new(&scope, &defs, key);
                    for name in defs.keys() {
                        // Spectre permits overrides of local parameters and
                        // treats an undeclared m as the instance multiplier.
                        if native_call && name != "m" && !child.defaults.contains_key(name) {
                            return Err(
                                located(l, format!("unknown parameter {name} on {sub}")).into()
                            );
                        }
                        match arguments.get(name) {
                            Ok(arg) if name == "m" && !formal_m => multiplier = Some(arg.value),
                            Ok(arg) => {
                                if let Some(source) = arg.process {
                                    process_args.insert(name.clone(), source);
                                }
                                overrides.insert(name.clone(), arg.value);
                            }
                            Err(_) if self.collecting_temperature => {
                                deferred_args.insert(name.clone());
                            }
                            Err(e) => return Err(located(l, e).into()),
                        }
                    }
                    let path = scope.name(if self.spectre_hierarchy.is_some() {
                        &c[1..]
                    } else {
                        &c
                    });
                    let ports: BTreeMap<_, _> = child
                        .ports
                        .iter()
                        .cloned()
                        .zip(pos.iter().map(|n| scope.node(n, &self.globals)))
                        .collect();
                    let mut pin_owners = BTreeMap::new();
                    if rebound.is_some() || !scope.pin_owners.is_empty() {
                        let original;
                        let actuals = if rebound.is_some() {
                            original = header(args)?.0;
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
                    // Emit only local m on the call. Extracted devices need
                    // the product along the instance path, not the lexical path.
                    let total = scope.multiplier * multiplier.unwrap_or(1.);
                    if !self.collecting_temperature && (!total.is_finite() || total <= 0.) {
                        return Err(located(
                            l,
                            "instance multiplier m must be finite and positive",
                        )
                        .into());
                    }
                    let child_scope = Scope {
                        multiplier: total,
                        process_values: frames[i].scope.process_values.clone(),
                        process_args,
                        definition: id.clone(),
                        path: path.clone(),
                        ports,
                        pin_owners,
                        env: frames[i].scope.env.clone(),
                        overrides,
                        deferred_args,
                        tnom: scope.tnom,
                    };
                    // A guard can depend on a later sibling's temperature. Keep
                    // walking from this caller if the provisional child fails,
                    // then require an error-free pass at the settled temperature.
                    let checkpoint = self
                        .collecting_temperature
                        .then(|| (self.active.len(), self.includes.clone()));
                    if let Err(e) = self.render(child, &frames[..=i], child_scope, &mut definition)
                    {
                        let error = located(l, e);
                        if let Some((depth, includes)) = checkpoint {
                            self.active.truncate(depth);
                            self.includes = includes;
                            self.deferred_temperature_error.get_or_insert(error);
                            continue;
                        }
                        return Err(error.into());
                    }
                    if let Some(pins) = &self.pins {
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
                        |s| value(s, &scope.env, key),
                        |index, s| value(s, &scope.env, key.indexed(index as u64)),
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
                        let x = value(expr, &scope.env, key)?;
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
                        let scale = value(expr, &scope.env, key).map_err(|e| {
                            located(l, format!("scale must be finite and positive ({e})"))
                        })?;
                        if !scale.is_finite() || scale <= 0. {
                            return Err(located(l, "scale must be finite and positive").into());
                        }
                        self.scale = Some(scale);
                    }
                    let mut options_text = group_values(&remaining, &scope.env, key)?;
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
                    if local_bins.contains_key(&name) {
                        continue;
                    }
                    if ["w", "csw"].iter().any(|k| kind.eq_ignore_ascii_case(k)) {
                        if self.reference {
                            out.push(l.clone());
                        }
                        continue;
                    }
                    if kind.eq_ignore_ascii_case("c") {
                        // Geometry is evaluated when a C instance binds. Keep the
                        // type in lexical lookup for other consumers of this name.
                        out.push(rendered(format!(".model {name} C")));
                    } else if let Some(Some(model)) = models.get(&name) {
                        out.push(rendered(self.router.model(
                            &name,
                            model,
                            &scope,
                            scope_key.named(&name),
                            l,
                        )?));
                    } else {
                        // ngspice treats a subcircuit .option as global. For
                        // reference decks put the local default on the model.
                        let local_tnom = (self.reference
                            && outer
                                .first()
                                .is_some_and(|root| scope.tnom != root.scope.tnom)
                            && ["d", "npn", "pnp"]
                                .iter()
                                .any(|k| kind.eq_ignore_ascii_case(k)))
                        .then_some(scope.tnom);
                        out.push(rendered(native_model(
                            l,
                            &scope.env,
                            scope_key.named(&name),
                            local_tnom,
                        )?));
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
                                let area = value(expr, &scope.env, key.named(field))?;
                                out.push(rendered(format!("{c} {} {area:e}", pos.join(" "))));
                                continue;
                            }
                        }
                        out.push(rendered(group_values(&l.text, &scope.env, key)?));
                    }
                }
                _ if c.starts_with('c') => {
                    let text = self
                        .capacitors
                        .bind(&c, a, &frames, self.seed, key)
                        .map_err(|e| located(l, e))?;
                    let card = match text {
                        Some(text) => Some(text),
                        None if a.contains('=') || dialect_expression(a) => {
                            self.passive(l, &frames, key).map_err(|e| located(l, e))?
                        }
                        None => Some(l.text.clone()),
                    };
                    out.extend(card.map(rendered));
                }
                _ if c.starts_with(['r', 'l']) && a.contains('=')
                    || c.starts_with('r')
                        && (dialect_expression(a) || behavioral_resistance(a)) =>
                {
                    let text = self.passive(l, &frames, key).map_err(|e| located(l, e))?;
                    out.extend(text.map(rendered));
                }
                _ if c.starts_with('d') && a.contains('=') => {
                    // Keep AREA, PJ, M and OFF on the instance. The solver binds the
                    // lexical model and applies geometry to its area and sidewall laws.
                    out.push(rendered(instance::diode_text(&c, a, &scope.env, key)?));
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
                    out.push(rendered(instance_text(&c, &pos, defs, &scope.env, key)?));
                }
                _ if c.starts_with(['v', 'i', 'l']) && dialect_expression(a) => {
                    let (p, rest) = split(a);
                    let (n, rhs) = split(rest);
                    // An explicit DC operand is a scalar, even if it starts
                    // with a function that also names a waveform.
                    if c.starts_with(['v', 'i']) && sources::positional_waveform(rhs)? {
                        out.push(rendered(group_values(&l.text, &scope.env, key)?));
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
                    if let Ok(x) = value(rhs, &scope.env, key) {
                        out.push(rendered(format!("{c} {p} {n} {x:e}")));
                    } else {
                        out.push(rendered(group_values(&l.text, &scope.env, key)?));
                    }
                }
                _ if dialect_expression(a) && a.contains(['{', '\'']) => {
                    out.push(rendered(group_values(&l.text, &scope.env, key)?));
                }
                _ => out.push(l.clone()),
            }
        }
        conditions.finish()?;
        if !models.is_empty() {
            self.bins.register(scope, models.into_keys(), local_bins);
        }
        out.extend(definitions.into_inner());
        self.active.pop();
        Ok(())
    }
}

#[cfg(test)]
mod router_tests;
