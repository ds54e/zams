//! Select structural branches before processing includes and declarations.
use super::{
    alter, front,
    input::{self, Line},
    statistics::Trial,
    sweep, Template,
};
use crate::{
    cards::{Cards, ControlRun, PhaseUnits, SourceMode},
    front::{views, DrawKey},
    Result,
};
use std::{
    collections::{btree_map::Entry, BTreeMap, BTreeSet, VecDeque},
    path::{Path, PathBuf},
    sync::Arc,
};
use zams_solve::{SourceLine, SpiceConditions};

// A deck without a native top-level guard needs just one read. Otherwise
// collect unconditional declarations first, leaving all arm bodies unopened.
#[derive(Default)]
pub(super) enum Declarations {
    #[default]
    Unseen,
    Collecting,
    Selecting(VecDeque<Line>),
}

#[derive(Default)]
pub(super) struct Conditions {
    pub ahdl: super::ahdl::Sources,
    pub bindings: BTreeMap<String, String>,
    pub defaults: Option<BTreeMap<String, String>>,
    pub declarations: Declarations,
    // The evaluated predicates identify a selected path through the source,
    // including conditional includes. Skipped predicates stay unevaluated.
    pub path: Vec<bool>,
    // Only the first compat read needs the statements before branch selection.
    pub inventory: Option<Vec<crate::compat::Card>>,
}

impl Conditions {
    pub(super) fn record(&mut self, text: &str, at: &SourceLine, spice: bool) {
        let Some(cards) = &mut self.inventory else {
            return;
        };
        if let Some(rest) = text.strip_prefix('+') {
            if let Some(card) = cards.last_mut() {
                crate::cards::append_continuation(&mut card.line.text, rest);
            }
        } else {
            cards.push(crate::compat::Card {
                spice,
                line: zams_solve::SpiceLine {
                    text: text.into(),
                    source: Some(at.clone()),
                },
            });
        }
    }
}

// A sweep selects a nominal path per point. A trial can select another
// path, including a different set of declarations and file-relative includes.
pub(super) struct Replay {
    ahdl: super::ahdl::Sources,
    invocation: crate::cards::Invocation,
    campaign: Option<Arc<crate::cards::CampaignSources>>,
    src: Arc<str>,
    file: PathBuf,
    wanted: Option<String>,
    plot: Option<usize>,
    plot_count: usize,
    allow_zero_width: bool,
    meter_native_lines: bool,
    source_override: Option<SourceMode>,
    check_ie_invariance: bool,
    external: Option<Arc<views::Config>>,
    nominal_config: Option<Arc<views::Config>>,
    nominal: Vec<bool>,
    defaults: BTreeMap<String, String>,
}

fn check_branch_ie(nominal: Option<&views::Config>, branch: Option<&views::Config>) -> Result<()> {
    if views::same_ie_settings(nominal, branch) {
        Ok(())
    } else {
        Err(
            "conditional Spectre branch changes embedded amsd IE settings; per-point IE sweeps are not supported"
                .into(),
        )
    }
}

impl Replay {
    pub(super) fn expand_selected(
        &self,
        dir: &Path,
        coordinates: &BTreeMap<String, f64>,
        source_steps: &BTreeSet<String>,
        key: DrawKey,
        trial: &Trial,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Option<super::sampling::Expanded>> {
        let mut parameters = coordinates.clone();
        parameters.retain(|k, _| !source_steps.contains(k));
        let select = |defaults, trial: &Trial, inputs: &mut _| -> Result<_> {
            let values = crate::front::sampled_overrides(defaults, &parameters, key, trial)?;
            let mut conditions = Conditions {
                ahdl: self.ahdl.clone(),
                ..Default::default()
            };
            bind_coordinates(
                &mut conditions.bindings,
                values.iter().map(|(k, &v)| (k, v)),
            );
            let mut flat = input::select(
                &self.src,
                &self.file,
                dir,
                inputs,
                conditions,
                self.campaign.as_deref(),
                self.invocation,
            )?;
            let runs = flat.control_runs(self.wanted.as_deref());
            // A statistical draw must fit the already scheduled sweep point.
            if runs.len().max(1) != self.plot_count {
                return Err("statistical draw changes the control schedule".into());
            }
            flat.select_control(&runs, self.plot.unwrap_or(0))?;
            Ok(flat)
        };
        let mut flat = select(&self.defaults, trial, inputs)?;
        if flat.conditions.path == self.nominal {
            return Ok(None);
        }
        if flat.lines.iter().any(alter::is_alter) {
            return Err("structural condition changes the alter schedule".into());
        }
        // A zero width in the new arm can contradict the predicate that
        // selected it. Preserve that diagnostic before rejecting the width.
        let widths = super::sampling::prepare_widths(&mut flat.lines, self.allow_zero_width);
        let mut branch = Cards {
            analysis: self.wanted.clone(),
            invocation: self.invocation,
            cosim_config: super::merge_config(self.external.as_deref().cloned(), flat.amsd)?,
            meter_native_lines: self.meter_native_lines,
            source_override: self.source_override,
            check_ie_invariance: self.check_ie_invariance,
            ..Default::default()
        };
        branch.preloaded.campaign = self.campaign.clone();
        if self.check_ie_invariance {
            check_branch_ie(self.nominal_config.as_deref(), branch.cosim_config.as_ref())?;
        }
        let wanted = self.wanted.as_deref();
        super::sampling::direct(flat.lines, wanted, &mut branch, |lines, source, cards| {
            Template::read_lines(lines, dir, source, self.plot, wanted, true, cards)
        })?;
        // Replay bypasses front::Template::build, so enforce availability
        // before using the selected layout directly.
        if !branch.view_errors.is_empty() {
            return Err(branch.view_errors.join("\n").into());
        }
        inputs.append(&mut branch.inputs);
        let (layout, stats) = branch
            .spectre
            .pop()
            .and_then(|t| t.sampling.zip(t.statistics))
            .ok_or("structural condition changes the statistical analysis")?;
        // Reuse the draw identities, but bind widths, correlations and
        // truncation to the selected declarations. A changed law can make
        // the branch contradict its own guard.
        let defaults = layout.top_defaults()?;
        let mut selected = Trial::new(&stats, trial.variation);
        selected.process_key = trial.process_key;
        selected.replay(|| {
            if select(&defaults, &selected, inputs)?.conditions.path != flat.conditions.path {
                return Err("selected statistics change the structural condition".into());
            }
            widths.as_ref().map_err(ToString::to_string)?;
            layout
                .expand(coordinates.clone(), key, Some(&selected), inputs)
                .map(Some)
        })
    }
}

fn bind_coordinates<'a>(
    bindings: &mut BTreeMap<String, String>,
    values: impl IntoIterator<Item = (&'a String, f64)>,
) {
    for (key, value) in values {
        bindings.insert(key.clone(), format!("{value:e}"));
    }
}

pub(super) fn compile(
    src: &str,
    path: &Path,
    dir: &Path,
    wanted: Option<&str>,
    mut flat: input::Flat,
    runs: &[ControlRun],
    cards: &mut Cards,
) -> Result<()> {
    // The VM dispatches by command site, but each site still needs its
    // own source bias, sweep rows and alter epoch before branch replay.
    let batch = cards.invocation.sequential;
    let wanted = if batch { None } else { wanted };
    // A selected include or arm can supply its own amsd block. Always
    // merge it with the external config, never with the nominal block.
    let source = Source {
        ahdl: flat.conditions.ahdl.clone(),
        nominal: flat.conditions.path.clone(),
        external: cards.cosim_config.take().map(Arc::new),
        deck: Deck::Native(src, path),
        dir,
        wanted,
        alters: schedule(&flat.lines),
        batch,
    };
    cards.cosim_config =
        super::merge_config(source.external.as_deref().cloned(), flat.amsd.take())?;
    if source.alters.is_empty() || runs.len() > 1 {
        source.compile_epoch(None, flat.lines, runs, &[], false, cards)
    } else if batch {
        alter::batch_epochs(flat, cards, |index, lines, changes, implicit_op, cards| {
            source.compile_epoch(
                Some(index),
                lines.to_vec(),
                &[],
                changes,
                implicit_op,
                cards,
            )
        })
    } else {
        alter::epochs(flat, wanted, None, |index, lines, changes| {
            source.compile_epoch(Some(index), lines, &[], changes, false, cards)
        })
    }
}

fn schedule(lines: &[Line]) -> Vec<(SourceLine, String)> {
    lines
        .iter()
        .filter(|l| alter::is_alter(l))
        .map(|l| (l.origin.clone(), l.text.clone()))
        .collect()
}

// SPICE guards select from the same parsed deck at every coordinate.
// Only native structural branches can change the eager include tree.
enum Deck<'a> {
    Native(&'a str, &'a Path),
    Spice(&'a input::Flat),
}

pub(super) fn compile_spice(
    flat: &input::Flat,
    dir: &Path,
    wanted: Option<&str>,
    epoch: Option<usize>,
    cards: &mut Cards,
) -> Result<()> {
    let source = Source {
        deck: Deck::Spice(flat),
        dir,
        wanted,
        external: cards.cosim_config.clone().map(Arc::new),
        nominal: Vec::new(),
        ahdl: Default::default(),
        alters: Vec::new(),
        batch: false,
    };
    source.compile_epoch(epoch, flat.lines.clone(), &[], &[], false, cards)
}

struct Source<'a> {
    ahdl: super::ahdl::Sources,
    nominal: Vec<bool>,
    external: Option<Arc<views::Config>>,
    deck: Deck<'a>,
    dir: &'a Path,
    wanted: Option<&'a str>,
    alters: Vec<(SourceLine, String)>,
    batch: bool,
}

// Each plot contains only the grid points whose selected arm runs it.
#[derive(Default)]
struct Plot {
    variants: Vec<Template>,
    indices: Vec<usize>,
    grid_points: Vec<usize>,
    coordinates: Vec<f64>,
}

// A structural path can still select several SPICE schedules. Resolve
// their guards once per path, then use the same corner for LIST bounds
// and for the analysis ordinal in that filtered schedule.
struct BranchSchedules<'a> {
    groups: BTreeMap<Vec<bool>, Vec<super::sampling::BatchGroup>>,
    grid: &'a zams_solve::SweepGrid,
    rows: Option<&'a crate::rows::RowAxis>,
    implicit_op: bool,
}

impl BranchSchedules<'_> {
    fn select(
        &mut self,
        path: &[bool],
        lines: &[Line],
        point: usize,
        cards: &mut Cards,
    ) -> Result<Option<(usize, &super::sampling::BatchGroup)>> {
        let groups = match self.groups.entry(path.to_vec()) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                entry.insert(Template::batch_schedule(lines, cards, self.implicit_op)?)
            }
        };
        if groups.is_empty() {
            return Ok(None);
        }
        for (index, group) in groups.iter().enumerate() {
            if group.contains(point, self.grid, self.rows)? {
                return Ok(Some((index, group)));
            }
        }
        Err("structural condition changes the sweep grid".into())
    }
}

fn validate_grid(
    template: &Template,
    grid: &crate::front::StepGrid,
    rows: Option<&crate::rows::RowAxis>,
) -> Result<()> {
    let same_rows = match (&template.rows, rows) {
        (None, None) => true,
        (Some(a), Some(b)) => {
            a.axes().count() == b.axes().count()
                && a.axes().zip(b.axes()).all(|(a, b)| {
                    a.dc_parameter == b.dc_parameter
                        && a.restart_no == b.restart_no
                        && a.columns == b.columns
                        && a.name == b.name
                        && a.rows.len() == b.rows.len()
                        && a.rows
                            .iter()
                            .zip(&b.rows)
                            .all(|(x, y)| crate::front::same_coordinates(x, y))
                })
        }
        _ => false,
    };
    if !same_rows || !grid.matches_structural_grid(template) {
        return Err("structural condition changes the sweep grid".into());
    }
    Ok(())
}

impl Source<'_> {
    fn compile_epoch(
        &self,
        epoch: Option<usize>,
        lines: Vec<Line>,
        runs: &[ControlRun],
        overrides: &[Line],
        implicit_op: bool,
        cards: &mut Cards,
    ) -> Result<()> {
        let bound = Epoch {
            source: self,
            index: epoch,
            defaults: sweep::top_defaults(overrides)?,
            runs,
            implicit_op,
        };
        let mut selection = None;
        let lines = if overrides.is_empty() {
            lines
        } else {
            let selected = selection.insert(bound.select(BTreeMap::new(), false, cards)?);
            let Some(lines) = selected.lines.take() else {
                // The bound epoch has no analysis of the requested kind.
                return Ok(());
            };
            lines
        };
        if self.batch {
            Template::batch_analyses(
                &lines,
                cards,
                epoch.is_none(),
                |analysis, _, selected, batch, point| {
                    bound.compile_grid(selected, selection.as_ref(), Some(analysis), batch, point)
                },
            )?;
            if epoch.is_some() || !cards.spectre_batch.is_empty() {
                return Ok(());
            }
        }
        if matches!(self.deck, Deck::Spice(_)) {
            return bound.compile_grid(lines, selection.as_ref(), None, Default::default(), cards);
        }
        super::sampling::direct(lines, self.wanted, cards, |lines, source, cards| {
            bound.compile_grid(lines, selection.as_ref(), None, source, cards)
        })
    }
}

struct Epoch<'a> {
    source: &'a Source<'a>,
    index: Option<usize>,
    defaults: BTreeMap<String, String>,
    runs: &'a [ControlRun],
    implicit_op: bool,
}

struct Selection {
    path: Vec<bool>,
    lines: Option<Vec<Line>>,
    runs: Vec<ControlRun>,
    phase_units: Option<Arc<PhaseUnits>>,
    deck_tran: bool,
    amsd: Option<(String, SourceLine)>,
}

#[derive(Default)]
pub(super) struct SpiceGuards {
    pub per_point: bool,
    pub analysis: bool,
    pub sweep: bool,
    pub dc: Option<SourceLine>,
}

// Constant predicates were folded on input. A remaining device guard
// needs the point bindings, but cannot change what a bare run executes.
pub(super) fn spice_guards(lines: &[Line], temperature_reset: bool) -> Result<SpiceGuards> {
    let mut plan = SpiceGuards::default();
    let mut scope = sweep::ScopeDepth::default();
    let mut guards = super::parameters::Guards::default();
    let mut guarded = false;
    for line in lines {
        if !scope.top_level(line) {
            continue;
        }
        if guards.guarded(line) {
            guarded = true;
            if line.spice {
                let cmd = crate::cards::lowercase(super::split(&line.text).0);
                plan.sweep |= matches!(
                    cmd.as_ref(),
                    ".ac" | ".tran" | ".stb" | ".lstb" | ".xf" | ".dc"
                );
                if cmd == ".dc" && plan.dc.is_none() {
                    plan.dc = Some(line.origin.clone());
                }
            }
            plan.analysis |= line.is_include()
                || if line.spice || line.text.starts_with('.') {
                    matches!(
                        crate::cards::Directive::line(&line.text),
                        crate::cards::Directive::Execute(_)
                    )
                } else {
                    super::fields(&line.text)
                        .is_ok_and(|words| alter::native_analysis(&words).is_some())
                };
        } else if line.spice {
            let cmd = super::split(&line.text).0;
            plan.per_point |= cmd.eq_ignore_ascii_case(".step")
                || cmd.eq_ignore_ascii_case(".data")
                || (cmd.eq_ignore_ascii_case(".temp")
                    && sweep::operating_temperature(line)?.is_none());
        }
    }
    // Even a single point can reach a temperature predicate through a
    // deferred file. Inspect it before splitting the control plots.
    plan.per_point = guarded && (plan.per_point || temperature_reset);
    Ok(plan)
}

// Ranges bind before any step, while a LIST binds after its outer axes.
// Replay declarations and only the includes selected by the bound prefix.
fn grid_defaults(
    lines: &[Line],
    prefix: &BTreeMap<String, f64>,
    campaign: Option<&Arc<crate::cards::CampaignSources>>,
) -> Result<BTreeMap<String, String>> {
    let mut defaults = sweep::top_defaults(lines)?;
    let top = || {
        let mut scope = sweep::ScopeDepth::default();
        lines.iter().filter(move |l| scope.top_level(l))
    };
    let mut guards = super::parameters::Guards::default();
    if !top().any(|l| {
        guards.guarded(l)
            && (l.is_include()
                || super::split(&l.text).0.eq_ignore_ascii_case(".param")
                || (!l.spice && super::is_parameters(&l.text)))
    }) {
        return Ok(defaults);
    }
    let mut declarations = Vec::new();
    let mut axes = BTreeSet::new();
    for line in top() {
        if line.is_include() || (!line.spice && super::is_parameters(&line.text)) {
            declarations.push(line.clone());
            continue;
        }
        if !line.spice {
            continue;
        }
        let (cmd, args) = super::split(&line.text);
        match crate::cards::lowercase(cmd).as_ref() {
            ".step" => {
                if let Some(name) = crate::front::step_name(args) {
                    axes.insert(name.to_ascii_lowercase());
                }
            }
            ".temp" if sweep::operating_temperature(line)?.is_none() => {
                axes.insert("temp".into());
            }
            ".if" | ".elseif" | ".else" | ".endif" | ".param" => declarations.push(line.clone()),
            _ => {}
        }
    }
    if axes.is_empty() {
        return Ok(defaults);
    }
    let sources = sweep::source_steps(lines)?;
    axes.retain(|name| !sources.contains(name));
    let mut bound = prefix.clone();
    bound.retain(|name, _| !sources.contains(name));
    super::expression_temperatures(&mut defaults, None);
    let mut hierarchy = super::sampling::Hierarchy::new(&declarations, None)?;
    hierarchy.campaign = campaign.cloned();
    crate::front::structural_parameters(&defaults, &hierarchy, axes, bound)
}

// With fixed declarations, compute the path from just the top-level
// predicates. Only a new path needs to copy the devices and model library.
// A selected include, parameter or function can change the next predicate.
fn fixed_predicates(lines: &[Line]) -> Option<Vec<Line>> {
    let mut scope = sweep::ScopeDepth::default();
    let mut guards = super::parameters::Guards::default();
    let mut predicates = Vec::new();
    for line in lines.iter().filter(|l| scope.top_level(l)) {
        let cmd = super::split(&line.text).0;
        let declaration = (line.spice
            && (cmd.eq_ignore_ascii_case(".param") || cmd.eq_ignore_ascii_case(".func")))
            || (!line.spice && super::is_parameters(&line.text));
        if guards.guarded(line) && (line.is_include() || declaration) {
            return None;
        }
        if declaration
            || (line.spice
                && matches!(
                    crate::cards::lowercase(cmd).as_ref(),
                    ".if" | ".elseif" | ".else" | ".endif"
                ))
        {
            predicates.push(line.clone());
        }
    }
    Some(predicates)
}

// Record SPICE choices in the same variant key as native Spectre arms.
// Preserve the control block offsets for each surviving command.
pub(super) fn select_spice_guards(
    flat: &mut input::Flat,
    coordinates: &BTreeMap<String, String>,
    cards: &mut Cards,
) -> Result<Option<SourceLine>> {
    let mut defs = sweep::top_defaults(&flat.lines)?;
    // The guard can be the only reference to a free step parameter. Keep
    // its binding visible to bind_steps after removing the predicate.
    for (name, value) in coordinates {
        if !defs.contains_key(name) && !matches!(name.as_str(), "temp" | "temper") {
            if let Some(guard) = flat.lines.iter().find(|line| {
                line.spice
                    && matches!(
                        crate::cards::lowercase(super::split(&line.text).0).as_ref(),
                        ".if" | ".elseif"
                    )
                    && crate::front::card_references(&line.text, name)
            }) {
                flat.lines.push(Line::directive(
                    format!(".param {name}={value}"),
                    guard.origin.clone(),
                ));
            }
        }
    }
    // CLI overrides already participate in the defaults. Earlier deck
    // declarations must not shadow them while replaying the selected arm.
    let sets: BTreeSet<_> = flat
        .lines
        .iter()
        .filter_map(Line::cli_override)
        .filter(|(flag, _)| *flag == "--set")
        .map(|(_, key)| key.to_owned())
        .collect();
    defs.append(&mut flat.conditions.bindings);
    super::expression_temperatures(&mut defs, None);
    let mut guards = SpiceConditions::default();
    let mut depth = sweep::ScopeDepth::default();
    let mut offsets = Vec::with_capacity(flat.lines.len() + 1);
    let mut selected = Vec::new();
    let mut lines = std::mem::take(&mut flat.lines).into_iter();
    let mut included = Vec::new();
    let mut replayed = 0;
    let mut deferred_predicates = Vec::new();
    let mut functions = crate::front::Functions::default();
    // Only the original cards delimit control blocks. Expand selected files
    // at their include sites before deciding what a bare run executes.
    while let Some(mut line) = included.pop().or_else(|| {
        offsets.push(selected.len());
        lines.next()
    }) {
        let top = depth.top_level(&line);
        let (cmd, args) = super::split(&line.text);
        let directive = if top && line.spice {
            cmd.to_ascii_lowercase()
        } else {
            String::new()
        };
        let keep = guards
            .select(&directive, || -> Result<_> {
                let predicate = functions.expression(args)?;
                flat.control
                    .check_temperature_expression(&predicate, &defs)?;
                let value = crate::front::sweep_value(&predicate, &defs)?;
                // A later unconditional reset can itself be pending replay.
                if !flat.deferred_controls.is_empty() && !cards.invocation.sequential {
                    deferred_predicates.push(predicate.into_owned());
                }
                flat.conditions.path.push(value != 0.);
                Ok(value)
            })
            .map_err(|e| super::located(Some(&line.origin), e))?;
        if keep {
            if top && line.is_include() {
                let file = input::selected_include(
                    &line,
                    &mut cards.inputs,
                    cards.preloaded.campaign.as_deref(),
                )?;
                replayed = crate::cards::replay_budget(replayed, file.len())?;
                included.extend(file.into_iter().rev());
                continue;
            }
            // A selected file can declare a function used by a later
            // predicate or parameter in its caller.
            if directive == ".func" {
                line.declare_function(&mut functions)?;
                continue;
            }
            // Parameters can feed the next predicate. Bind device and
            // subcircuit calls together once the selected scope is complete.
            if directive == ".param" && !functions.is_empty() {
                line.expand_functions(&functions)?;
            }
            if directive == ".param" || (top && !line.spice && super::is_parameters(&line.text)) {
                let values = sweep::top_defaults(std::slice::from_ref(&line))?;
                // Selected declarations affect later predicates, but a
                // step coordinate still overrides its declared default.
                defs.extend(
                    values
                        .into_iter()
                        .filter(|(k, _)| !coordinates.contains_key(k) && !sets.contains(k)),
                );
            }
            selected.push(line);
        }
    }
    guards.finish()?;
    flat.lines = selected;
    flat.remap(&offsets);
    // A guarded control program or function must be bound before the VM
    // starts. Its original branches are no longer available at reset.
    let preselected = flat.guarded_functions || !flat.deferred_controls.is_empty();
    let guarded = flat.select_blocks()?;
    if cards.invocation.sequential && preselected {
        // A loop can execute an earlier reset after a later alterparam.
        let commands = &flat.control.program;
        if commands
            .iter()
            .any(|(_, cmd)| super::split(cmd).0.eq_ignore_ascii_case("alterparam"))
        {
            if let Some((at, _)) = commands
                .iter()
                .find(|(_, cmd)| super::split(cmd).0.eq_ignore_ascii_case("reset"))
            {
                return Err(format!(
                    "{at}: alterparam reset cannot reselect a guarded .control or .func"
                )
                .into());
            }
        }
    }
    if guarded.is_some() {
        flat.control.reject_conditional_reset()?;
    }
    input::included_functions(flat, functions)?;
    if flat.control.resets_temperature() {
        for predicate in deferred_predicates {
            flat.control
                .check_temperature_expression(&predicate, &defs)?;
        }
        check_step_temperatures(&flat.lines, &defs, &flat.control)?;
    }
    Ok(guarded)
}

pub(super) fn check_step_temperatures(
    lines: &[Line],
    defs: &BTreeMap<String, String>,
    control: &crate::cards::ControlState,
) -> Result<()> {
    let mut depth = sweep::ScopeDepth::default();
    for line in lines.iter().filter(|l| depth.top_level(l) && l.spice) {
        let (cmd, args) = super::split(&line.text);
        if cmd.eq_ignore_ascii_case(".step") {
            if let Some(step) = crate::front::step_header(args) {
                control.check_temperature_expression(step.operands, defs)?;
            }
        }
    }
    Ok(())
}

impl Epoch<'_> {
    fn select(
        &self,
        coordinates: BTreeMap<String, String>,
        point: bool,
        cards: &mut Cards,
    ) -> Result<Selection> {
        let source = self.source;
        let mut bindings = self.defaults.clone();
        bindings.extend(coordinates.clone());
        let conditions = Conditions {
            ahdl: source.ahdl.clone(),
            bindings,
            ..Default::default()
        };
        let mut flat = match source.deck {
            Deck::Spice(original) => input::Flat {
                lines: original.lines.clone(),
                control_blocks: original.control_blocks.clone(),
                deferred_controls: original.deferred_controls.clone(),
                control: original.control.clone(),
                conditions,
                ..Default::default()
            },
            Deck::Native(src, path) => {
                let mut flat = input::select(
                    src,
                    path,
                    source.dir,
                    &mut cards.inputs,
                    conditions,
                    cards.preloaded.campaign.as_deref(),
                    cards.invocation,
                )?;
                if cards.invocation.sequential && flat.control.program != cards.control.program {
                    return Err("structural condition changes the control program".into());
                }
                super::sampling::prepare_widths(
                    &mut flat.lines,
                    cards.analysis.as_deref() == Some("dcmatch"),
                )?;
                flat
            }
        };
        let deferred = !flat.deferred_controls.is_empty();
        let select = point && (source.nominal.is_empty() || deferred);
        if select {
            if let Some(opening) = select_spice_guards(&mut flat, &coordinates, cards)? {
                flat.control.check_guarded_outputs(&opening)?;
            }
            if deferred {
                flat.control.check_sweep(source.wanted)?;
                flat.control.finish()?;
                if cards.invocation.sequential || flat.control.present && !cards.control.present {
                    cards.control = flat.control.clone();
                }
            }
        }
        let transient = point
            && flat.control.present
            && source.wanted == Some("tran")
            && !cards.invocation.sequential;
        if select && !cards.invocation.sequential && !transient && flat.control.present {
            let (kind, deck) = Template::active_sweep(&flat.lines, &flat.control, source.wanted)?;
            Template::select_options(&mut flat.lines, &flat.control, kind, deck, 0)?;
        }
        let mut runs = flat.control_runs(source.wanted);
        let deck_tran =
            transient && Template::active_sweep(&flat.lines, &flat.control, source.wanted)?.1;
        if transient && !deck_tran {
            flat.skip_deck_runs(&mut runs);
        }
        if runs.len() <= 1 {
            flat.select_control(&runs, 0)?;
        } else if self.index.is_some() {
            return Err("multiple control runs cannot share an alter epoch".into());
        }
        if schedule(&flat.lines) != source.alters {
            return Err("structural condition changes the alter schedule".into());
        }
        let path = flat.conditions.path.clone();
        let amsd = flat.amsd.take();
        // Even an empty arm must not inherit the first arm's units.
        let phase_units = (point && !cards.invocation.sequential && !transient)
            .then(|| Arc::new(std::mem::take(&mut flat.control.units)));
        let lines = if let Some(index) = self.index {
            // Apply the same overlays to the newly selected declarations.
            let mut selected = None;
            alter::epochs(flat, source.wanted, Some(index), |_, mut lines, changes| {
                if sweep::top_defaults(changes)? != self.defaults {
                    return Err("structural condition changes the alter parameters".into());
                }
                if self.implicit_op {
                    alter::implicit_op(&mut lines)?;
                }
                selected = Some(lines);
                Ok(())
            })?;
            selected
        } else {
            Some(flat.lines)
        };
        Ok(Selection {
            path,
            lines,
            runs,
            phase_units,
            deck_tran,
            amsd,
        })
    }

    fn compile_grid(
        &self,
        lines: Vec<Line>,
        selection: Option<&Selection>,
        analysis: Option<alter::BatchAnalysis>,
        batch: super::Lowering<'_>,
        cards: &mut Cards,
    ) -> Result<()> {
        let source = self.source;
        let dir = source.dir;
        let runs = self.runs;
        let wanted = analysis.map(|a| a.kind).or(source.wanted);
        let campaign = cards.preloaded.campaign.clone();
        let invocation = cards.invocation;
        let allow_zero_width = cards.analysis.as_deref() == Some("dcmatch");
        let mut src: Option<Arc<str>> = None;
        let nominal_path = selection.map_or(&source.nominal, |selected| &selected.path);
        let mut compile = |lines,
                           lowering: super::Lowering<'_>,
                           nominal,
                           plot: Option<usize>,
                           plot_count,
                           cards: &mut Cards|
         -> Result<()> {
            let epoch = plot.or(self.index);
            if analysis.is_none() && (nominal != *nominal_path || plot_count > 1) {
                super::sampling::direct(lines, wanted, cards, |lines, branch, cards| {
                    Template::read_lines(lines, dir, branch, epoch, wanted, true, cards)
                })?;
            } else {
                Template::read_lines(lines, dir, lowering, epoch, wanted, true, cards)?;
            }
            let Some(template) = cards.spectre.last_mut() else {
                return Ok(());
            };
            let (Some(stats), Some(layout)) = (&template.statistics, &mut template.sampling) else {
                return Ok(());
            };
            let defaults = layout.top_defaults()?;
            let Deck::Native(text, path) = source.deck else {
                return Ok(());
            };
            if stats.names().any(|k| defaults.contains_key(k)) {
                layout.replay = Some(Box::new(Replay {
                    ahdl: source.ahdl.clone(),
                    invocation,
                    campaign: campaign.clone(),
                    src: src.get_or_insert_with(|| Arc::from(text)).clone(),
                    file: path.into(),
                    wanted: wanted.map(str::to_owned),
                    plot,
                    plot_count,
                    allow_zero_width,
                    meter_native_lines: cards.meter_native_lines,
                    source_override: cards.source_override,
                    check_ie_invariance: cards.check_ie_invariance,
                    external: source.external.clone(),
                    nominal_config: cards.cosim_config.clone().map(Arc::new),
                    nominal,
                    defaults,
                }));
            }
            Ok(())
        };
        let mut schedule_lines = lines.clone();
        super::statistics::Statistics::take(&mut schedule_lines)?;
        let (rows, _) = sweep::take(
            &mut schedule_lines,
            wanted,
            cards.source_mode(),
            batch.schedule(),
            cards.invocation.sequential,
            crate::front::analysis_cards::Single::requested(cards),
        )?;
        sweep::rebuild_dc(&mut schedule_lines, wanted)?;
        let defs = match source.deck {
            Deck::Spice(_) => grid_defaults(&schedule_lines, &BTreeMap::new(), campaign.as_ref())?,
            Deck::Native(..) => sweep::top_defaults(batch.schedule().unwrap_or(&schedule_lines))?,
        };
        let mut grid = sweep::inner_grid(&schedule_lines, &defs, rows.as_ref(), true)?;
        if let Some(targets) = batch.targets() {
            grid.source_steps.extend(targets.iter().cloned());
        }
        // Plot indices refer to the unmodified cards. Select each plot
        // before moving any guarded axes into its final schedule.
        let lines = if analysis.is_none() && runs.len() > 1 && batch.schedule().is_some() {
            batch.guarded.to_vec()
        } else {
            lines
        };
        let guarded_batch = invocation.sequential
            && matches!(source.deck, Deck::Spice(flat) if !flat.deferred_controls.is_empty());
        if rows.is_none() && grid.shape.axes().is_empty() {
            // A .data table can belong to another analysis. Deferred SPICE
            // guards still need one complete selection, even without axes.
            let point;
            let (lines, runs, deck_tran, phase_units) = if source.nominal.is_empty() {
                point = self.select(BTreeMap::new(), true, cards)?;
                let lines = point
                    .lines
                    .ok_or("structural condition changes the alter analyses")?;
                (
                    lines,
                    point.runs.as_slice(),
                    point.deck_tran,
                    point.phase_units,
                )
            } else {
                (lines, runs, false, None)
            };
            if guarded_batch {
                return Template::compile_batch(&lines, dir, self.index, cards);
            }
            cards.has_control_output |= runs.iter().any(ControlRun::has_output);
            let mut nominal = source.nominal.clone();
            let previous = if let Some(selected) = selection {
                nominal.clone_from(&selected.path);
                let config = super::merge_config(
                    source.external.as_deref().cloned(),
                    selected.amsd.clone(),
                )?;
                if cards.check_ie_invariance {
                    check_branch_ie(cards.cosim_config.as_ref(), config.as_ref())?;
                }
                Some(std::mem::replace(&mut cards.cosim_config, config))
            } else {
                None
            };
            for (plot, mut lines) in input::plots(lines, runs)? {
                if wanted == Some("tran") && cards.control.resets_options() {
                    Template::select_options(
                        &mut lines,
                        &cards.control,
                        "tran",
                        deck_tran,
                        plot.unwrap_or(0),
                    )?;
                }
                compile(
                    lines,
                    batch,
                    nominal.clone(),
                    plot,
                    runs.len().max(1),
                    cards,
                )?;
                if let Some(template) = cards.spectre.last_mut() {
                    template.deck_tran = deck_tran;
                    template.phase_units = phase_units.clone();
                }
            }
            if let Some(config) = previous {
                cards.cosim_config = config;
            }
            return Ok(());
        }
        // A replay of this same structural branch already has a selected
        // SPICE schedule, including any implicit operating point.
        let mut schedules = BranchSchedules {
            groups: BTreeMap::new(),
            grid: &grid.shape,
            rows: rows.as_ref(),
            implicit_op: self.index.is_none(),
        };
        // Filter before comparing analysis ordinals. An excluded point can
        // legitimately have more runs. Native sweeps share a template across
        // groups, so their union is still projected by the batch planner.
        let partial = batch.group.filter(|g| {
            analysis.is_some()
                && g.runs.iter().all(|(_, selection)| selection.is_some())
                && !batch.replay_sweep(&lines)
        });
        let scheduled = (batch.group.is_some() || analysis.is_some()).then_some(lines);
        // Match Template::row_point: the inner SPICE grid varies fastest.
        // Select before declaration lookup, compiling each path just once.
        let inner = grid.shape.point_count();
        let count = inner
            .checked_mul(rows.as_ref().map_or(1, |r| r.len()))
            .ok_or("row sweep size overflow")?;
        crate::limits::points("Spectre sweep", count)?;
        let mut plots = Vec::<Plot>::new();
        let mut paths = BTreeMap::new();
        let mut batch_paths = BTreeMap::new();
        let spice_temp = matches!(source.deck, Deck::Spice(_))
            && sweep::defaults_with_temperature(&schedule_lines)?.1;
        let predicates = match source.deck {
            Deck::Spice(original) if count > 1 => fixed_predicates(&original.lines),
            _ => None,
        };
        for point in 0..count {
            if let Some(group) = partial {
                if !group.contains(point, &grid.shape, rows.as_ref())? {
                    continue;
                }
            }
            let bindings = rows
                .iter()
                .flat_map(|r| r.bindings(point / inner))
                .map(|(name, value)| (name.clone(), value))
                .collect();
            let parameters = |prefix: &BTreeMap<String, f64>| {
                let mut active = BTreeMap::new();
                bind_coordinates(
                    &mut active,
                    prefix
                        .iter()
                        .filter(|(k, _)| !grid.source_steps.contains(*k))
                        .map(|(k, &v)| (k, v)),
                );
                if grid.shape.is_temperature("temper") {
                    if let Some(temp) = active.get("temp").cloned() {
                        active.insert("temper".into(), temp);
                        if spice_temp {
                            active.remove("temp");
                        }
                    }
                }
                active
            };
            let coordinates = grid.structural_coordinates(point % inner, bindings, |prefix| {
                if predicates.is_some() {
                    return Ok(defs.clone());
                }
                if let Deck::Spice(original) = source.deck {
                    return grid_defaults(&original.lines, prefix, campaign.as_ref());
                }
                let selected = self.select(parameters(prefix), false, cards)?;
                let lines = selected
                    .lines
                    .ok_or("structural condition changes the alter analyses")?;
                if selected.path == *nominal_path && scheduled.is_some() {
                    return Ok(defs.clone());
                }
                if analysis.is_some() {
                    let group = schedules.select(&selected.path, &lines, point, cards)?;
                    return sweep::top_defaults(group.map_or(&lines[..], |(_, g)| &g.lines));
                }
                super::sampling::direct(lines, wanted, cards, |lines, branch, _| {
                    sweep::top_defaults(branch.schedule().unwrap_or(&lines))
                })
            })?;
            let active = parameters(&coordinates);
            let mut selected = None;
            let path = if let Some(predicates) = &predicates {
                let mut flat = input::Flat {
                    lines: predicates.clone(),
                    ..Default::default()
                };
                flat.conditions.bindings.clone_from(&defs);
                flat.conditions.bindings.extend(active.clone());
                select_spice_guards(&mut flat, &active, cards)?;
                flat.conditions.path
            } else {
                std::mem::take(
                    &mut selected
                        .insert(self.select(active.clone(), true, cards)?)
                        .path,
                )
            };
            if guarded_batch {
                // A selected program and its implicit deck analyses share
                // the same point mask. Compile each path once, in first-use order.
                let group = match batch_paths.entry(path) {
                    Entry::Occupied(entry) => *entry.get(),
                    Entry::Vacant(entry) => {
                        let point = match selected {
                            Some(point) => point,
                            None => self.select(active, true, cards)?,
                        };
                        let lines = point
                            .lines
                            .ok_or("structural condition changes the alter analyses")?;
                        Template::compile_batch(&lines, dir, self.index, cards)?;
                        let schedule = &mut cards.batch_schedule;
                        schedule.mixed = true;
                        schedule
                            .programs
                            .push(std::mem::take(&mut cards.control.program));
                        schedule.ends.push(cards.spectre_batch.len());
                        *entry.insert(schedule.ends.len() - 1)
                    }
                };
                cards.batch_schedule.points.push(group);
                continue;
            }
            let group = if analysis.is_some() && path != *nominal_path {
                let lines = selected
                    .as_ref()
                    .and_then(|s| s.lines.as_deref())
                    .ok_or("structural condition changes the alter analyses")?;
                schedules.select(&path, lines, point, cards)?
            } else {
                None
            };
            let indices = match paths.entry((path, group.map(|(index, _)| index))) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => {
                    let Selection {
                        lines,
                        runs,
                        phase_units,
                        deck_tran,
                        amsd,
                        path,
                    } = match selected {
                        Some(selection) => selection,
                        None => self.select(active, true, cards)?,
                    };
                    if predicates.is_some() && path != entry.key().0 {
                        return Err("structural condition changes during guard selection".into());
                    }
                    let lines = lines.ok_or("structural condition changes the alter analyses")?;
                    // Reapply the same declaration filter after a branch change.
                    // In particular, two DC cards can have distinct sweep axes.
                    let (mut lines, lowering) = match (&scheduled, analysis) {
                        (Some(selected), _) if entry.key().0 == *nominal_path => {
                            (selected.clone(), batch)
                        }
                        (_, Some(a)) => {
                            let lowering = super::Lowering::selected(&lines, group.map(|(_, g)| g));
                            (a.reselect(lowering, |_| true)?, lowering)
                        }
                        (_, None) => (lines, batch),
                    };
                    cards.has_control_output |= runs.iter().any(ControlRun::has_output);
                    if runs.len() > 1 {
                        super::parameters::validate(&lines)?;
                        sweep::share_tran_table(&mut lines, rows.as_ref())?;
                    }
                    let mut indices = Vec::new();
                    for (plot, mut lines) in input::plots(lines, &runs)? {
                        if wanted == Some("tran") && cards.control.resets_options() {
                            Template::select_options(
                                &mut lines,
                                &cards.control,
                                "tran",
                                deck_tran,
                                plot.unwrap_or(0),
                            )?;
                        }
                        let mut branch = Cards {
                            invocation,
                            sens_rc: cards.sens_rc.clone(),
                            cosim_config: super::merge_config(
                                source.external.as_deref().cloned(),
                                amsd.clone(),
                            )?,
                            meter_native_lines: cards.meter_native_lines,
                            analysis: cards.analysis.clone(),
                            source_override: cards.source_override,
                            check_ie_invariance: cards.check_ie_invariance,
                            ..Default::default()
                        };
                        branch.preloaded.campaign = campaign.clone();
                        if cards.check_ie_invariance {
                            check_branch_ie(
                                cards.cosim_config.as_ref(),
                                branch.cosim_config.as_ref(),
                            )?;
                        }
                        compile(
                            lines,
                            lowering,
                            entry.key().0.clone(),
                            plot,
                            runs.len().max(1),
                            &mut branch,
                        )?;
                        let mut template = branch
                            .spectre
                            .pop()
                            .ok_or("conditional sweep requires a Spectre circuit")?;
                        template.deck_tran = deck_tran;
                        template.phase_units = phase_units.clone();
                        validate_grid(&template, &grid, rows.as_ref())?;
                        // Independent batch points can save nodes local to each arm.
                        // A single DC parameter curve must retain the same outputs.
                        let curve = rows.as_ref().is_some_and(|r| r.innermost().dc_parameter);
                        if let Some(a) = analysis.filter(|_| !curve) {
                            template.batch_saves = branch.saves.remove(a.kind).map(Box::new);
                        } else if plots.is_empty() {
                            if curve {
                                cards.saves.extend(branch.saves);
                            } else {
                                cards.saves = branch.saves;
                            }
                        } else if branch.saves != cards.saves {
                            return Err(
                                "conditional output cards change across sweep points".into()
                            );
                        }
                        cards.inputs.append(&mut branch.inputs);
                        cards.view_errors.append(&mut branch.view_errors);
                        cards.statistics = cards.statistics.take().or(branch.statistics);
                        if plots.len() == indices.len() {
                            plots.push(Plot::default());
                        }
                        let variants = &mut plots[indices.len()].variants;
                        indices.push(variants.len());
                        variants.push(template);
                    }
                    entry.insert(indices)
                }
            };
            for (ordinal, (plot, &index)) in plots.iter_mut().zip(indices.iter()).enumerate() {
                plot.indices.push(index);
                if ordinal > 0 || partial.is_some() {
                    plot.grid_points.push(point);
                }
                // Freeze LIST values from their own prefixes. A later axis can
                // select an arm with different definitions for the same aliases.
                if grid.has_lists() {
                    plot.coordinates
                        .extend(grid.shape.axes().iter().map(|(name, _)| coordinates[name]));
                }
            }
        }
        let multiple = plots.len() > 1;
        for (ordinal, plot) in plots.into_iter().enumerate() {
            let mut variants = plot.variants.into_iter();
            let mut first = variants.next().ok_or("empty sweep")?;
            if multiple {
                first.epoch = Some(ordinal);
            }
            first.variant_by_point = plot.indices;
            first.grid_points = plot.grid_points;
            first.structural_coordinates = plot.coordinates;
            first.variants = variants.collect();
            // Each inner corner can continue its own DC sweep if it keeps
            // the same circuit and coordinates across all source biases.
            if let Some(axis) = first.rows.as_mut().filter(|r| r.dc_operating_points) {
                fn repeats<T: PartialEq>(
                    values: impl Iterator<Item = T> + Clone,
                    stride: usize,
                ) -> bool {
                    values.clone().skip(stride).zip(values).all(|(a, b)| a == b)
                }
                axis.dc_operating_points = !multiple
                    && repeats(first.variant_by_point.iter(), inner)
                    && repeats(
                        first.structural_coordinates.iter().map(|x| x.to_bits()),
                        inner * grid.shape.axes().len(),
                    )
                    && first.variants.iter().all(|variant| {
                        variant
                            .dc_source_rows()
                            .is_some_and(|r| r.dc_source == axis.dc_source)
                    });
            }
            cards.spectre.push(first);
        }
        Ok(())
    }
}

// Specialization drops unused cells and replaces called cells with private
// copies. Check unconditional declarations before either can hide an error.
// Guarded models still belong to the selected body of each instance.
pub(super) fn declarations(lines: &[Line]) -> Result<front::Declarations> {
    let declarations = front::Declarations::unconditional(lines)?;
    let mut guards = super::parameters::Guards::default();
    let mut openings = Vec::new();
    for (i, line) in lines.iter().enumerate() {
        if guards.guarded(line) {
            continue;
        }
        if line.opens_cell() {
            openings.push(i);
        } else if line.closes_cell() {
            let Some(start) = openings.pop() else {
                return Err(format!("{}: unmatched ends", line.origin).into());
            };
            let header = &lines[start];
            if let Some(name) = header.inline.as_ref().filter(|_| i == start + 1) {
                return Err(format!(
                    "{}: inline subckt {name} requires a primary instance named {name}",
                    header.origin
                )
                .into());
            }
        } else if !line.spice
            && front::model_name(line).is_some()
            && super::split(super::split(&line.text).1).1.is_empty()
        {
            return Err(format!("{}: expected model name and type", line.origin).into());
        }
    }
    if let Some(&start) = openings.last() {
        let line = &lines[start];
        let name = crate::front::subckt_name(super::split(&line.text).1);
        return Err(format!("{}: missing ends {name}", line.origin).into());
    }
    Ok(declarations)
}

struct Block {
    origin: SourceLine,
    // Ordinary braces (statistics, sweep, expressions) inside this arm.
    depth: usize,
    local: bool,
}

#[derive(Default)]
pub(super) struct Branches {
    choices: SpiceConditions,
    blocks: Vec<Block>,
    closed: bool,
    expect_open: bool,
}

fn keyword<'a>(text: &'a str, word: &str) -> Option<&'a str> {
    let rest = text.strip_prefix(word)?;
    (rest.is_empty() || rest.starts_with(['(', '{']) || rest.starts_with(char::is_whitespace))
        .then(|| rest.trim_start())
}

pub(super) fn starts_branch(text: &str) -> bool {
    // The previous arm can close on the same line as the next header.
    let text = text.trim_start_matches(|c: char| c == '}' || c.is_whitespace());
    keyword(text, "if").is_some() || keyword(text, "else").is_some()
}

// A condition can itself contain braced expressions. Only the brace after
// the closing parenthesis opens a structural arm.
fn header(s: &str) -> Result<(&str, &str)> {
    let mut depth = 0;
    if s.starts_with('(') {
        for (i, c) in s.char_indices() {
            match c {
                '(' => depth += 1,
                ')' if depth == 1 => {
                    if s[1..i].trim().is_empty() {
                        return Err("empty Spectre if condition".into());
                    }
                    return Ok(s.split_at(i + 1));
                }
                ')' => depth -= 1,
                _ => (),
            }
        }
    }
    Err("expected Spectre if (condition)".into())
}

impl Branches {
    fn end(&mut self, out: &mut Vec<Line>) -> Result<()> {
        let block = self.blocks.pop().ok_or("unexpected Spectre }")?;
        if block.local {
            out.push(Line::directive(".endif".into(), block.origin));
        } else {
            self.choices.select(".endif", || -> Result<_> { Ok(0.) })?;
        }
        self.closed = false;
        Ok(())
    }

    pub(super) fn finish(mut self, out: &mut Vec<Line>) -> Result<()> {
        if self.closed {
            self.end(out)?;
        }
        if let Some(block) = self.blocks.last() {
            return Err(format!("{}: unclosed Spectre if block", block.origin).into());
        }
        Ok(())
    }

    pub(super) fn select<'a>(
        &mut self,
        mut text: &'a str,
        at: &SourceLine,
        conditions: &mut Conditions,
        in_cell: bool,
        out: &mut Vec<Line>,
    ) -> Result<Option<&'a str>> {
        let mut selected = None;
        while !text.is_empty() {
            if self.expect_open {
                text = text
                    .strip_prefix('{')
                    .ok_or("expected { after Spectre condition")?
                    .trim_start();
                self.expect_open = false;
                continue;
            }
            let alternate = keyword(text, "else");
            // Defer the pop because 'else' may start the next logical line.
            if self.closed && alternate.is_none() {
                self.end(out)?;
            }
            if alternate.is_some() && !self.closed {
                return Err("unexpected Spectre else".into());
            }
            let predicate = keyword(alternate.unwrap_or(text), "if");
            if let Some(body) = predicate.or(alternate) {
                let (expr, tail) = if predicate.is_some() {
                    header(body)?
                } else {
                    ("", body)
                };
                self.expect_open = true;
                self.closed = false;
                let directive = if alternate.is_none() {
                    self.blocks.push(Block {
                        origin: at.clone(),
                        depth: 0,
                        local: in_cell,
                    });
                    ".if"
                } else if predicate.is_some() {
                    ".elseif"
                } else {
                    ".else"
                };
                if self.blocks.last().unwrap().local {
                    // The caller can override any local default. Keep the
                    // entire chain until the hierarchy binds this instance.
                    let expr = front::expression(expr)?;
                    out.push(Line::directive(format!("{directive} {expr}"), at.clone()));
                } else {
                    self.choices.select(directive, || -> Result<_> {
                        let Declarations::Selecting(later) = &conditions.declarations else {
                            conditions.declarations = Declarations::Collecting;
                            return Ok(0.);
                        };
                        if conditions.defaults.is_none() {
                            // The prefix includes declarations in already selected
                            // arms. Later unconditional overrides still win.
                            let mut defs =
                                sweep::defaults_with_temperature(out.iter().chain(later))?.0;
                            defs.extend(conditions.bindings.clone());
                            // Resolve the alias only after reading the declarations
                            // in this branch. A Spectre parameter may shadow it.
                            if conditions.bindings.contains_key("temp")
                                && !sweep::declares_temper(out)
                                && !later.iter().any(|line| sweep::declares(line, "temper"))
                            {
                                defs.insert("temper".into(), "temp".into());
                            }
                            super::expression_temperatures(&mut defs, None);
                            conditions.defaults = Some(defs);
                        }
                        let value = crate::front::sweep_value(
                            &front::expression(expr)?,
                            conditions.defaults.as_ref().unwrap(),
                        )
                        .map_err(|e| format!("Spectre if requires a constant condition: {e}"))?;
                        conditions.path.push(value != 0.);
                        Ok(value)
                    })?;
                }
                text = tail.trim_start();
                continue;
            }
            let Some(block) = self.blocks.last_mut() else {
                if selected.is_some() {
                    return Err("unexpected text after Spectre if".into());
                }
                conditions.record(text, at, false);
                return Ok(Some(text));
            };
            let mut end = text.len();
            let mut chars = text.char_indices();
            while let Some((i, c)) = chars.next() {
                match c {
                    '"' | '\'' => input::skip_string(&mut chars, c)?,
                    '{' => block.depth += 1,
                    '}' if block.depth == 0 => {
                        end = i;
                        self.closed = true;
                        break;
                    }
                    '}' => block.depth -= 1,
                    _ => (),
                }
            }
            let card = text[..end].trim_end();
            if !card.is_empty() {
                conditions.record(card, at, false);
            }
            if !card.is_empty()
                && !matches!(conditions.declarations, Declarations::Collecting)
                && self.choices.select("", || -> Result<_> { Ok(0.) })?
            {
                if let Some(rest) = card.strip_prefix('+').filter(|_| block.local) {
                    // Local guards emit their cards directly into the hierarchy,
                    // bypassing the outer reader's continuation handling.
                    let prior = out
                        .last_mut()
                        .filter(|l| !l.spice)
                        .ok_or("unexpected netlist continuation")?;
                    crate::cards::append_continuation(&mut prior.text, rest);
                } else if block.local {
                    out.push(Line {
                        text: card.into(),
                        spice: false,
                        origin: at.clone(),
                        inline: None,
                        primary: false,
                        outer: None,
                        include: None,
                    });
                } else if selected.replace(card).is_some() {
                    return Err("expected one Spectre statement per line".into());
                }
            }
            text = text[end..].strip_prefix('}').unwrap_or("").trim_start();
        }
        Ok(selected)
    }
}

#[cfg(test)]
#[test]
fn nested_skipped_conditions_and_quoted_delimiters() -> Result<()> {
    let path = std::path::Path::new("test.scs");
    let flat = super::input::read(
        r#"parameters enabled=1
if (enabled) { a (p n) user text="} // {" } else if (unknown) { no }
if (0) { if (missing) { bad '}' } } else { b (p n) resistor r={1+{2}} }"#,
        path,
        path,
        &mut Default::default(),
    )?;
    let cards: Vec<_> = flat.lines.iter().map(|line| line.text.as_str()).collect();
    assert_eq!(
        cards,
        [
            "parameters enabled=1",
            r#"a (p n) user text="} // {""#,
            "b (p n) resistor r={1+{2}}"
        ]
    );
    Ok(())
}

#[cfg(test)]
fn sweep_cards(src: &str) -> Result<Cards> {
    let mut cards = Cards::default();
    Template::read(src, Path::new("test.scs"), Path::new("."), &mut cards)?;
    Ok(cards)
}

#[test]
fn structural_source_steps_preserve_same_named_parameters() -> Result<()> {
    for (name, device) in [
        ("Vdd", "Vdd (rail 0) vsource dc=5\nsimulator lang=spice"),
        ("Ib", "simulator lang=spice\nIb rail 0 5"),
    ] {
        let key = name.to_ascii_lowercase();
        for (prefix, expected) in [("", 3.), ("param ", 1.)] {
            let cards = sweep_cards(&format!(
                "simulator lang=spectre
parameters {key}=3
if ({key} > 2) {{ copy (out 0) vsource dc={key} }}
else {{ copy (out 0) vsource dc=1 }}
{device}
.step {prefix}{name} list 0.8 1"
            ))?;
            let template = crate::front::Template::new(&cards, 0)?;
            for (i, bias) in [0.8, 1.].into_iter().enumerate() {
                let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
                let values = deck
                    .elements()
                    .iter()
                    .map(|e| crate::deck::dc_source_value(&e.args))
                    .collect::<Vec<_>>();
                assert_eq!(
                    values,
                    [
                        Some(expected),
                        Some(if prefix.is_empty() { bias } else { 5. })
                    ]
                );
            }
        }
    }
    Ok(())
}

#[test]
fn structural_single_list_preserves_signed_zero_before_arm_selection() -> Result<()> {
    let cards = sweep_cards(
        "simulator lang=spectre
parameters x=1
if (x) { parameters zero=-0.0 }
else { parameters zero=0.0 }
drive (out 0) vsource dc=x
simulator lang=spice
.step param x list {zero} 0",
    )?;
    let template = crate::front::Template::new(&cards, 0)?;
    for (i, expected) in [-0.0_f64, 0.0].into_iter().enumerate() {
        assert_eq!(
            template.point_parameters(i)?["x"].to_bits(),
            expected.to_bits()
        );
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(deck.parameters["x"].to_bits(), expected.to_bits());
    }
    Ok(())
}

#[test]
fn structural_nested_lists_bind_each_prefix_before_selection_and_elaboration() -> Result<()> {
    let cards = sweep_cards(
        "simulator lang=spectre
parameters x=0 y=0
if (y > 1) { drive (out 0) vsource dc=y+10 }
else { drive (out 0) vsource dc=y }
simulator lang=spice
.step param x list 0 1
.step param y list {x} {x+1}",
    )?;
    let template = crate::front::Template::new(&cards, 0)?;
    assert_eq!(template.point_count(), 4);
    for (i, (x, y, dc)) in [(0., 0., 0.), (0., 1., 1.), (1., 1., 1.), (1., 2., 12.)]
        .into_iter()
        .enumerate()
    {
        let point = template.point_parameters(i)?;
        assert_eq!((point["x"], point["y"]), (x, y));
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(dc)
        );
    }
    Ok(())
}

#[test]
fn structural_list_aliases_follow_each_selected_arm() -> Result<()> {
    let cards = sweep_cards(
        "simulator lang=spectre
parameters x=0 y=0 z=0
if (x > 0) { parameters gain=10 }
else { parameters gain=2 }
if (y > 5) { parameters offset=100 }
else { parameters offset=1 }
if (z > 50) { drive (out 0) vsource dc=z+1000 }
else { drive (out 0) vsource dc=z }
simulator lang=spice
.step param x list 0 1
.step param y list {gain} {gain+x}
.step param z list {offset+y}",
    )?;
    let template = crate::front::Template::new(&cards, 0)?;
    for (i, (y, z, dc)) in [
        (2., 3., 3.),
        (2., 3., 3.),
        (10., 110., 1110.),
        (11., 111., 1111.),
    ]
    .into_iter()
    .enumerate()
    {
        let point = template.point_parameters(i)?;
        assert_eq!((point["y"], point["z"]), (y, z));
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(dc)
        );
    }
    Ok(())
}

#[test]
fn structural_list_skips_inactive_zero_prefix() -> Result<()> {
    let cards = sweep_cards(
        "simulator lang=spectre
parameters x=0 y=0
if (x > 0) { parameters gain=10/x }
else { parameters gain=2 }
drive (out 0) vsource dc=y
simulator lang=spice
.step param x list 0 1 2
.step param y list {gain}",
    )?;
    let template = crate::front::Template::new(&cards, 0)?;
    for (i, expected) in [2., 10., 5.].into_iter().enumerate() {
        assert_eq!(template.point_parameters(i)?["y"], expected);
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(expected)
        );
    }
    Ok(())
}

#[test]
fn outer_spectre_rows_bind_nested_lists_and_structural_guards() -> Result<()> {
    for structural in [false, true] {
        let device = if structural {
            "if (y > 10) { drive (out 0) vsource dc=100+y }
else { drive (out 0) vsource dc=y }"
        } else {
            "drive (out 0) vsource dc=y"
        };
        let cards = sweep_cards(&format!(
            "simulator lang=spectre
parameters bias=1 x=0 y=0 gain=bias*2
{device}
s sweep param=bias values=[2 6] {{
 op1 dc
}}
simulator lang=spice
.step param x list 0 1
.step param y list {{gain+x}}"
        ))?;
        let template = crate::front::Template::new(&cards, 0)?;
        assert_eq!(template.point_count(), 4);
        for (i, y) in [4., 5., 12., 13.].into_iter().enumerate() {
            let point = template.point_parameters(i)?;
            assert_eq!(point["y"], y);
            let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
            let dc = if structural && y > 10. { y + 100. } else { y };
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[0].args),
                Some(dc)
            );
        }
    }
    Ok(())
}

#[cfg(test)]
fn control_steps(commands: &str) -> Result<Cards> {
    let src = format!(
        "simulator lang=spectre
parameters x=0
if (x) {{ drive (out 0) vsource dc=7 }}
else {{ drive (out 0) vsource dc=2 }}
simulator lang=spice
.step param x list 0 1
.control
{commands}
.endc
.tran 2n 8n"
    );
    let mut cards = Cards {
        analysis: Some("tran".into()),
        ..Default::default()
    };
    Template::read(&src, Path::new("test.scs"), Path::new("."), &mut cards)?;
    Ok(cards)
}

#[test]
fn structural_extra_control_runs_only_use_their_selected_points() -> Result<()> {
    for nominal in [0, 1] {
        let src = format!(
            "simulator lang=spectre
parameters x={nominal}
drive (out 0) vsource dc=x
if (x) {{
 simulator lang=spice
 .control
 run
 meas tran first max v(out)
 run
 meas tran second max v(out)
 .endc
 simulator lang=spectre
}} else {{
 simulator lang=spice
 .control
 run
 .endc
 simulator lang=spectre
}}
simulator lang=spice
.step param x list 0 1 2
.tran 2n 8n"
        );
        let mut cards = Cards {
            analysis: Some("tran".into()),
            ..Default::default()
        };
        Template::read(&src, Path::new("test.scs"), Path::new("."), &mut cards)?;
        let template = crate::front::Template::new(&cards, 0)?;
        assert_eq!(template.point_count(), 5);
        assert_eq!(template.axes(), ["alter", "x"]);
        assert!(template.has_control_output());
        for (i, (plot, x)) in [(0, 0.), (0, 1.), (0, 2.), (1, 1.), (1, 2.)]
            .into_iter()
            .enumerate()
        {
            let coords =
                template.trial_coordinates(i, 0, crate::spectre::statistics::Variation::All)?;
            assert_eq!((coords["alter"], coords["x"]), (plot as f64, x));
            let (deck, _, measures, ..) = template.elaborate(i, &mut BTreeSet::new())?;
            assert_eq!(
                crate::deck::dc_source_value(&deck.elements()[0].args),
                Some(x)
            );
            assert_eq!(measures.len(), usize::from(x != 0.));
            if x != 0. {
                assert_eq!(measures[0].name, ["first", "second"][plot]);
            }
        }
    }
    Ok(())
}

#[test]
fn structural_steps_reselect_each_control_run() -> Result<()> {
    let cards = control_steps("run\nmeas tran first max v(out)\nrun\nmeas tran second max v(out)")?;
    let template = crate::front::Template::new(&cards, 0)?;
    assert_eq!(template.point_count(), 4);
    assert_eq!(template.axes(), ["alter", "x"]);
    for (i, expected) in [2., 7., 2., 7.].into_iter().enumerate() {
        let (deck, _, measures, ..) = template.elaborate(i, &mut BTreeSet::new())?;
        assert_eq!(deck.tran, Some((2e-9, 8e-9)));
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(expected)
        );
        assert_eq!(measures.len(), 1);
        assert_eq!(measures[0].name, ["first", "second"][i / 2]);
    }
    Ok(())
}

#[test]
fn structural_replay_keeps_single_control_window() -> Result<()> {
    let cards = control_steps("tran 1n 4n")?;
    let template = crate::front::Template::new(&cards, 0)?;
    assert_eq!(template.axes(), ["x"]);
    for i in 0..2 {
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(deck.tran, Some((1e-9, 4e-9)));
    }
    Ok(())
}
