//! SPICE batch commands shared by the plain and mixed-language readers.
use super::{append_continuation, lowercase, split, BTreeMap, BTreeSet, IncludeSite, Invocation};
use crate::Result;
use std::path::Path;
use zams_solve::{SourceLine, SpiceLine};

// These directives describe ngspice's output plan. They never open a file,
// change the process or override explicit CLI output/probe selection.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Output {
    Save(Vec<String>),
    Write { file: String, vectors: Vec<String> },
    Wrdata { file: String, vectors: Vec<String> },
    Set(Vec<(String, Option<String>)>),
    Unset(Vec<String>),
    Quit,
}

pub(crate) struct ControlBlock {
    pub(super) opening: usize,
    pub cards: Vec<(String, SourceLine)>,
    pub(super) first_run: Option<usize>,
    program: Vec<(SourceLine, String)>,
    // Replay vector lifetimes in expanded include order, across blocks.
    vector_commands: Vec<(SourceLine, String)>,
    // Position between solver cards, including consecutive runs.
    outputs: Vec<(usize, SourceLine, Output)>,
    steps: Vec<Step>,
}

// Keep only the commands that affect which solver options a standalone
// analysis sees. The batch VM executes its own complete program instead.
#[derive(Clone)]
enum Step {
    Option {
        site: IncludeSite,
        temperature: bool,
    },
    Reset(SourceLine),
    Run(String, SourceLine),
    NoisePlot(&'static str),
    Write(SourceLine),
    Measure(String, SourceLine),
}

#[derive(Clone, Copy)]
pub(crate) enum WritePlot<'a> {
    Default,
    Analysis(&'a str, &'a SourceLine),
    Noise(&'static str),
}

fn sweep_kind(analysis: Option<&str>) -> &str {
    match analysis {
        Some("acmatch") => "ac",
        Some("dcmatch") => "dc",
        // Generic deck loads can still be used to solve the operating point.
        None => "op",
        Some(kind) => kind,
    }
}

// A control measurement reads the units at its own command. Top-level
// .meas cards execute with the sweep, or use the deck setting if implicit.
#[derive(Clone, Default)]
pub(crate) struct PhaseUnits {
    radians: bool,
    sweep: Option<bool>,
    measures: BTreeMap<IncludeSite, bool>,
}

impl PhaseUnits {
    fn set(&mut self, output: &Output) {
        if let Output::Set(settings) = output {
            for (key, value) in settings {
                if key == "units" {
                    self.radians = value
                        .as_ref()
                        .is_some_and(|s| s.eq_ignore_ascii_case("radians"));
                }
            }
        }
    }

    pub(crate) fn apply(&self, measure: &mut crate::measure::Measure) {
        if measure.analysis != "ac" {
            return;
        }
        let units = measure
            .origin
            .as_ref()
            .and_then(|s| self.measures.get(&(s.file.clone(), s.line)).copied())
            .or(self.sweep)
            .unwrap_or(self.radians);
        if units {
            measure.phase_radians();
        }
    }
}

// Check order when replaying cached includes, in expanded deck order. Options
// become global cards, so applying a later edit would also change earlier runs.
#[derive(Clone, Default)]
pub(crate) struct ControlState {
    pub present: bool,
    pub units: PhaseUnits,
    pub program: Vec<(SourceLine, String)>,
    // Program offsets of .alter boundaries preceding sequential blocks.
    pub alter_starts: Vec<usize>,
    // An explicitly empty local block also suppresses the base script.
    pub local_blocks: BTreeSet<usize>,
    started: bool,
    tainted: BTreeSet<String>,
    standalone: Option<usize>,
    pub bindings: Vec<(SourceLine, String, String)>,
    pub display: bool,
    card_count: usize,
    pub overrides: BTreeSet<IncludeSite>,
    quit: Option<SourceLine>,
    steps: Vec<Step>,
    pub outputs: Vec<(usize, SourceLine, Output)>,
}

// These analyses store the last sweep. Others, including .noise, diagnose
// duplicate cards or have their own plot selection (notably .tran).
fn control_sweep(command: &str) -> Option<&'static str> {
    match command {
        ".dc" => Some("dc"),
        ".ac" => Some("ac"),
        ".stb" | ".lstb" => Some("stb"),
        ".xf" => Some("xf"),
        _ => None,
    }
}

fn multiple_sweeps(kind: &str, origin: &SourceLine) -> String {
    format!("{origin}: multiple .control {kind} sweeps require separate plots. Use zams DECK or zams -b DECK to run them in order")
}

impl ControlState {
    // A single output plan cannot represent a block whose existence
    // depends on the sweep point. Reject it before opening any destination.
    pub(crate) fn check_guarded_outputs(&self, opening: &SourceLine) -> Result<()> {
        if self
            .outputs
            .iter()
            .any(|(_, _, output)| matches!(output, Output::Write { .. } | Output::Wrdata { .. }))
        {
            return Err(format!("{opening}: guarded .control output schedule can change across sweep points. Move this block outside the guard").into());
        }
        Ok(())
    }

    pub fn accept(&mut self, block: &ControlBlock) -> Result<()> {
        if let Some(origin) = &self.quit {
            if !block.cards.is_empty()
                || !block.steps.is_empty()
                || !block.outputs.is_empty()
                || !block.vector_commands.is_empty()
            {
                return Err(format!(
                    "{origin}: .control commands in another block after quit require zams DECK"
                )
                .into());
            }
        }
        self.present = true;
        if !self.alter_starts.is_empty() {
            self.local_blocks.insert(self.alter_starts.len());
        }
        self.program.extend_from_slice(&block.program);
        for (origin, command) in &block.vector_commands {
            self.check_vectors(origin, command)?;
        }
        let mut outputs = block.outputs.iter().peekable();
        self.steps.extend_from_slice(&block.steps);
        for (index, (card, origin)) in block.cards.iter().enumerate() {
            while let Some((_, _, output)) = outputs.next_if(|(at, ..)| *at == index) {
                self.units.set(output);
            }
            self.started |= block.first_run == Some(index);
            self.check_option(card, origin)?;
            if block.overrides_deck(card) {
                self.overrides.insert((origin.file.clone(), origin.line));
            }
            let command = split(card).0;
            match command {
                ".ac" => self.units.sweep = Some(self.units.radians),
                ".control" if card == super::RUN => self.units.sweep = Some(self.units.radians),
                ".meas" | ".measure" => {
                    self.units
                        .measures
                        .insert((origin.file.clone(), origin.line), self.units.radians);
                }
                _ => {}
            }
        }
        // Trailing settings carry forward into subsequent blocks.
        for (_, _, output) in outputs {
            self.units.set(output);
        }
        if block.program.is_empty() {
            if let Some((_, origin, _)) = block
                .outputs
                .iter()
                .find(|(_, _, output)| matches!(output, Output::Quit))
            {
                self.quit = Some(origin.clone());
            }
        }
        self.outputs
            .extend(block.outputs.iter().map(|(index, source, output)| {
                (self.card_count + index, source.clone(), output.clone())
            }));
        self.card_count += block.cards.len();
        Ok(())
    }

    fn option_reset(&self, temperature_only: bool) -> Option<&SourceLine> {
        let mut options = false;
        for step in &self.steps {
            match step {
                Step::Option { temperature, .. } => options |= !temperature_only || *temperature,
                Step::Reset(origin) if options => return Some(origin),
                _ => {}
            }
        }
        None
    }

    pub(crate) fn reject_conditional_reset(&self) -> Result<()> {
        if let Some(origin) = self.option_reset(false) {
            return Err(format!("{origin}: .control reset after option in a conditional or alternate schedule requires zams DECK").into());
        }
        Ok(())
    }

    pub(crate) fn resets_temperature(&self) -> bool {
        self.option_reset(true).is_some()
    }

    // Selected includes and native Spectre declarations are only visible
    // when binding the guard or sweep operand in its own scope.
    pub(crate) fn check_temperature_expression(
        &self,
        expr: &str,
        defs: &BTreeMap<String, String>,
    ) -> Result<()> {
        if self.resets_temperature() {
            self.check_temperature_dependencies(vec![expr], |name| {
                defs.get(name).map(std::slice::from_ref)
            })?;
        }
        Ok(())
    }

    // The grid and its guards are shared by all standalone plots. Neither
    // can depend on a control temperature that expires between plots.
    pub(crate) fn check_temperature_reset<'a>(
        &self,
        lines: impl Iterator<Item = &'a str>,
    ) -> Result<()> {
        let Some(origin) = self.option_reset(true) else {
            return Ok(());
        };
        let mut definitions = BTreeMap::<String, Vec<String>>::new();
        let mut expressions = Vec::new();
        for text in lines {
            let (cmd, args) = split(text);
            match lowercase(cmd).as_ref() {
                ".temp" if crate::front::operating_temperature(cmd, args)?.is_none() => {
                    return Err(format!("{origin}: .control reset after option temp with a .temp list requires zams DECK").into());
                }
                ".if" | ".elseif" => expressions.push(args),
                ".step" => {
                    if let Some(step) = crate::front::step_header(args) {
                        expressions.push(step.operands);
                    }
                }
                ".param" | ".params" => {
                    for (name, value) in crate::front::param_defs(args)? {
                        definitions.entry(name).or_default().push(value);
                    }
                }
                _ => {}
            }
        }
        self.check_temperature_dependencies(expressions, |name| {
            definitions.get(name).map(Vec::as_slice)
        })
    }

    fn check_temperature_dependencies<'a>(
        &self,
        mut expressions: Vec<&'a str>,
        definitions: impl Fn(&str) -> Option<&'a [String]>,
    ) -> Result<()> {
        // An expression may read a forward alias or one of several guarded
        // definitions. Follow only reachable names, once even for cycles.
        let mut visited = BTreeSet::new();
        while let Some(expr) = expressions.pop() {
            for name in expr.split(|c: char| !c.is_ascii_alphanumeric() && c != '_') {
                let name = lowercase(name);
                let name = name.as_ref();
                if matches!(name, "temper" | "temp") && crate::expr::references_name(expr, name) {
                    return self.reject_conditional_reset();
                }
                if let Some(values) = definitions(name) {
                    if crate::expr::references_name(expr, name) && visited.insert(name.to_owned()) {
                        expressions.extend(values.iter().map(String::as_str));
                    }
                }
            }
        }
        Ok(())
    }

    fn runs(&self, kind: &str) -> bool {
        self.steps
            .iter()
            .any(|s| matches!(s, Step::Run(k, _) if k == kind))
    }

    // Follow the expanded program, including blocks which change the
    // active plot without writing a file themselves.
    pub(crate) fn write_plots(&self) -> impl Iterator<Item = WritePlot<'_>> {
        let mut active = WritePlot::Default;
        self.steps.iter().filter_map(move |step| {
            match step {
                Step::Run(kind, site) => active = WritePlot::Analysis(kind, site),
                Step::NoisePlot(name) => active = WritePlot::Noise(name),
                Step::Write(_) => return Some(active),
                _ => {}
            }
            None
        })
    }

    // The mixed reader consumes the run markers while compiling each plot.
    // Retain their original order for routing write and wrdata in both readers.
    pub(crate) fn transient_sites(&self, deck: bool) -> impl Iterator<Item = (usize, &SourceLine)> {
        self.steps
            .iter()
            .enumerate()
            .filter_map(move |(i, step)| match step {
                Step::Run(cmd, origin) if cmd == "tran" || (deck && cmd == "run") => {
                    Some((i, origin))
                }
                _ => None,
            })
    }

    pub(crate) fn resets_options(&self) -> bool {
        self.option_reset(false).is_some()
    }

    fn explicit(&self, at: Option<&SourceLine>) -> bool {
        self.steps
            .iter()
            .any(|step| matches!(step, Step::Run(_, origin) if Some(origin) == at))
    }

    // Without run, an explicit sweep replaces the unused deck sweep. The
    // transient scheduler handles its own per-plot window selection.
    pub(crate) fn overrides(&self, cmd: &str, at: Option<&SourceLine>) -> bool {
        let Some(kind) = cmd.strip_prefix('.') else {
            return false;
        };
        self.overrides_kind(kind, at)
    }

    pub(crate) fn overrides_kind(&self, kind: &str, at: Option<&SourceLine>) -> bool {
        let kind = lowercase(kind);
        let kind = if kind == "lstb" { "stb" } else { &kind };
        matches!(kind, "ac" | "dc" | "stb" | "xf")
            && !self.runs("run")
            && self.runs(kind)
            && !self.explicit(at)
    }

    pub(crate) fn select_sweeps(&self, sections: &mut [Vec<SpiceLine>]) {
        if self.steps.is_empty() || self.runs("run") {
            return;
        }
        for lines in sections {
            let mut top = super::top_level();
            lines.retain(|l| {
                let cmd = split(&l.text).0;
                !top(cmd) || !self.overrides(cmd, l.source.as_ref())
            });
        }
    }

    // Only selected top-level declarations participate. A dotted command
    // emitted by .control can supply a grid, but run never executes it.
    pub(crate) fn active_sweep<'a, 'b>(
        &self,
        analysis: Option<&'a str>,
        cards: impl Iterator<Item = (&'b str, Option<&'b SourceLine>)>,
    ) -> (&'a str, bool) {
        let kind = sweep_kind(analysis);
        let mut present = false;
        let mut deck = false;
        let mut ac = false;
        for (name, at) in cards {
            if name.eq_ignore_ascii_case(kind) {
                present = true;
                deck |= !self.explicit(at);
            } else if kind == "xf" && name.eq_ignore_ascii_case("ac") {
                ac |= !self.explicit(at);
            }
        }
        if kind == "xf" && !present {
            ("ac", ac)
        } else {
            (kind, deck)
        }
    }

    pub(crate) fn spice_sweep<'a, 'b>(
        &self,
        analysis: Option<&'a str>,
        lines: impl Iterator<Item = &'b SpiceLine>,
    ) -> (&'a str, bool) {
        let mut top = super::top_level();
        self.active_sweep(
            analysis,
            lines.filter_map(|l| {
                let (cmd, args) = split(&l.text);
                let name = zams_solve::SpiceTemplate::spice_card_name(cmd, args);
                if !top(name) {
                    return None;
                }
                Some((name.strip_prefix('.')?, l.source.as_ref()))
            }),
        )
    }

    // Options can only be set before the first analysis. A reset can thus
    // switch from the overridden settings to the deck settings just once.
    fn check_runs(&self, kind: &str, deck: bool) -> Result<()> {
        let mut options = false;
        let mut curve = None;
        let mut active = None;
        let mut observed = None;
        let conflict = |cmd: &str, request: &str, origin: &SourceLine| {
            format!("{origin}: .control {cmd} {request} and {kind} use different options across reset and require separate plots. Use zams DECK or zams -b DECK to run them in order")
        };
        for step in &self.steps {
            match step {
                Step::Option { .. } => options = true,
                Step::Reset(_) => options = false,
                Step::NoisePlot(_) => {}
                Step::Run(cmd, origin) => {
                    active = Some((options, cmd.as_str()));
                    if (cmd == kind || (deck && cmd == "run"))
                        && curve.replace(options).is_some_and(|prior| prior != options)
                    {
                        return Err(multiple_sweeps(kind, origin).into());
                    }
                }
                // A bare run may produce just an operating point. Its
                // observations must never bind to a later sweep after reset.
                Step::Write(origin) | Step::Measure(_, origin) => {
                    let Some((settings, cmd)) = active else {
                        continue;
                    };
                    let request = match step {
                        Step::Measure(target, _) if target == kind && cmd != kind => "measurement",
                        Step::Write(_) if cmd == "run" || (kind == "dc" && cmd == "op") => "export",
                        _ => continue,
                    };
                    if observed.is_some_and(|(prior, _, _, _)| prior != settings) {
                        return Err(conflict(cmd, request, origin).into());
                    }
                    observed = Some((settings, cmd, request, origin));
                }
            }
        }
        if let Some((settings, cmd, request, origin)) = observed {
            if settings != curve.unwrap_or(options) {
                return Err(conflict(cmd, request, origin).into());
            }
        }
        Ok(())
    }

    pub(crate) fn discarded_options(
        &self,
        kind: &str,
        deck: bool,
        mut plot: usize,
    ) -> Result<BTreeSet<IncludeSite>> {
        if kind != "tran" {
            self.check_runs(kind, deck)?;
        }
        let mut expired = BTreeSet::new();
        let mut pending = BTreeSet::new();
        for step in &self.steps {
            match step {
                Step::Run(cmd, _) if cmd == kind || (deck && cmd == "run") => {
                    if plot == 0 {
                        break;
                    }
                    plot -= 1;
                }
                Step::Option { site, .. } => {
                    pending.insert(site.clone());
                }
                Step::Reset(_) => expired.append(&mut pending),
                _ => {}
            }
        }
        // A later expansion of an include may set the same option again.
        expired.retain(|site| !pending.contains(site));
        Ok(expired)
    }

    fn check_vectors(&mut self, origin: &SourceLine, command: &str) -> Result<()> {
        let (cmd, args) = split(command);
        let cmd = lowercase(cmd);
        // A final standalone let would otherwise silently discard the sole
        // requested computation. A later plot, export or clear ends that case.
        self.standalone = None;
        match cmd.as_ref() {
            "let" => {
                let (name, _) = args.split_once('=').unwrap();
                let name = name.trim().to_ascii_lowercase();
                self.tainted.insert(name.clone());
                self.standalone = Some(self.bindings.len());
                self.bindings.push((origin.clone(), name, args.to_owned()));
            }
            "unlet" => {
                for name in args.split_whitespace() {
                    self.tainted.remove(&name.to_ascii_lowercase());
                }
            }
            "destroy" | "run" => self.tainted.clear(),
            name if analysis(name) => self.tainted.clear(),
            "plot" | "iplot" | "gnuplot" | "print" | "hardcopy" => self.display = true,
            _ if !self.tainted.is_empty() => {
                let operands = if cmd == "write" && args.is_empty() {
                    ""
                } else if matches!(cmd.as_ref(), "write" | "wrdata") {
                    super::file_arg(args)?.1
                } else {
                    args
                };
                let all = cmd == "write"
                    && (operands.is_empty()
                        || operands
                            .split(|c: char| c.is_whitespace() || c == ',')
                            .any(|word| word.eq_ignore_ascii_case("all")));
                let words = operands.split(|c: char| !c.is_ascii_alphanumeric() && c != '_');
                let used = if all {
                    self.tainted.first().cloned()
                } else {
                    words
                        .map(str::to_ascii_lowercase)
                        .find(|word| self.tainted.contains(word))
                };
                if let Some(name) = used {
                    return Err(format!("{origin}: unsupported .control command: {command} (uncomputed let vector {name}, export the original signals and compute it offline)").into());
                }
            }
            _ => {}
        }
        Ok(())
    }

    // The single-analysis reader stores one curve and one set of measures.
    // Check the selected blocks together, including repeated includes.
    pub(crate) fn check_sweep(&self, analysis: Option<&str>) -> Result<()> {
        let kind = sweep_kind(analysis);
        if matches!(kind, "ac" | "dc" | "stb" | "xf") {
            if let Some(origin) = self
                .steps
                .iter()
                .filter_map(|step| match step {
                    Step::Run(cmd, origin) if cmd == kind => Some(origin),
                    _ => None,
                })
                .nth(1)
            {
                return Err(multiple_sweeps(kind, origin).into());
            }
        }
        Ok(())
    }

    // A standalone assignment with no display is a request to compute a
    // vector. Check only after all includes and blocks have been replayed.
    pub(crate) fn finish(&self) -> Result<()> {
        if let Some(index) = self.standalone {
            let (origin, _, args) = &self.bindings[index];
            return Err(format!("{origin}: unsupported .control command: let {args} (only display expressions are supported, use plot or compute the vector offline)").into());
        }
        Ok(())
    }

    fn check_option(&self, card: &str, origin: &SourceLine) -> Result<()> {
        if self.started && matches!(split(card).0, ".option" | ".options" | ".temp") {
            let command = card.strip_prefix(".temp ").map_or_else(
                || card[1..].to_owned(),
                |temp| format!("option temp={temp}"),
            );
            return Err(format!(
                "{origin}: unsupported .control command: {command} (place options before run or an analysis)"
            ).into());
        }
        Ok(())
    }

    pub(crate) fn replay(&mut self, line: &SpiceLine) -> Result<()> {
        let (_, command) = split(&line.text);
        let (cmd, kind) = split(command);
        if matches!(cmd, "run" | "analysis") {
            self.started = true;
            if let Some(origin) = &line.source {
                let run = if cmd == "run" { cmd } else { kind };
                if !run.is_empty() {
                    self.steps.push(Step::Run(run.into(), origin.clone()));
                }
            }
        } else if let Some(origin) = &line.source {
            self.check_option(command, origin)?;
            self.overrides.insert((origin.file.clone(), origin.line));
        }
        Ok(())
    }

    // The deck is read before the script executes. Keep command markers
    // and measurements in lexical order. Apply selected settings after
    // deck cards, preserving their order and the physical origins of all cards.
    pub(crate) fn apply_overrides<T>(
        &self,
        lines: &mut [T],
        card: impl Fn(&T) -> (&str, Option<&SourceLine>),
    ) {
        if self.overrides.is_empty() {
            return;
        }
        for section in lines.split_mut(|l| split(card(l).0).0.eq_ignore_ascii_case(".alter")) {
            section.sort_by_key(|line| {
                let (text, origin) = card(line);
                let cmd = split(text).0;
                // A guarded include may add settings after deck::apply_overrides
                // inserted the source-less --temp card. Keep that card last.
                let cli_temp = cmd == ".temp" && origin.is_none();
                let control = (matches!(cmd, ".option" | ".options" | ".temp")
                    || control_sweep(cmd).is_some())
                    && origin.is_some_and(|s| self.overrides.contains(&(s.file.clone(), s.line)));
                (cli_temp, control)
            });
        }
    }

    pub(crate) fn apply_spice_overrides(&self, lines: &mut [SpiceLine]) {
        self.apply_overrides(lines, |line| (&line.text, line.source.as_ref()));
    }
}

use super::{vocabulary, Analysis};
#[derive(Clone, Copy)]
pub(crate) enum Directive {
    Execute(Analysis),
    Configure,
    Run,
    Measure,
    Marker,
    Reject,
}
impl Directive {
    pub(crate) fn scheduled(self) -> bool {
        matches!(
            self,
            Self::Execute(_) | Self::Run | Self::Measure | Self::Reject
        )
    }

    pub fn parse(name: &str) -> Self {
        use vocabulary::{Disposition, Scope};
        let name = lowercase(name.trim_start_matches('.'));
        match name.as_ref() {
            "meas" | "measure" => Self::Measure,
            "control" => Self::Marker,
            "run" => Self::Run,
            _ => match vocabulary::spice(&name, Scope::Card) {
                Some(Disposition::Execute(k)) => Self::Execute(k),
                Some(Disposition::Reject(_)) => Self::Reject,
                _ => Self::Configure,
            },
        }
    }

    pub fn line(text: &str) -> Self {
        // ControlBlock::push has already dotted the analysis commands.
        let (cmd, args) = split(text);
        let cmd = zams_solve::SpiceTemplate::spice_card_name(cmd, args);
        if text == super::RUN {
            Self::Run
        } else if cmd.starts_with('.') {
            Self::parse(cmd)
        } else {
            Self::Configure
        }
    }
}

// FOUR consumes the current transient plot. It does not start a run.
fn analysis(name: &str) -> bool {
    match Directive::parse(name) {
        Directive::Execute(Analysis::Four)
        | Directive::Configure
        | Directive::Run
        | Directive::Measure
        | Directive::Marker => false,
        Directive::Execute(_) => true,
        // These commands also have a standalone reader outside batch mode.
        Directive::Reject => name.eq_ignore_ascii_case("pz"),
    }
}

impl ControlBlock {
    pub(crate) fn ignored_output(cmd: &str) -> Option<&'static str> {
        (cmd.eq_ignore_ascii_case("gnuplot") || cmd.eq_ignore_ascii_case("hardcopy"))
            .then_some("file output is unsupported, use wrdata FILE or write FILE")
    }

    // The batch interpreter dispatches explicit sweeps separately and
    // still needs every ordinary analysis in place for a bare run.
    fn overrides_deck(&self, card: &str) -> bool {
        match split(card).0 {
            ".option" | ".options" | ".temp" => true,
            cmd => self.program.is_empty() && control_sweep(cmd).is_some(),
        }
    }

    pub(crate) fn option_settings(
        args: &str,
        invocation: Invocation,
    ) -> Result<(Option<String>, String)> {
        let (settings, _) = solver_settings(args, false, invocation)?;
        let (mut options, rest) = crate::front::take_options(&settings, &["temp"])?;
        Ok((options.remove("temp"), rest))
    }

    pub(crate) fn accepts_functions(command: &str) -> bool {
        let name = lowercase(split(command).0);
        analysis(&name)
            || matches!(
                name.as_ref(),
                "four" | "fourier" | "meas" | "measure" | "option" | "options"
            )
    }

    // Keep option-order markers until guarded includes have been selected.
    pub(super) fn append(&self, lines: &mut Vec<SpiceLine>, sites: &mut BTreeSet<IncludeSite>) {
        for (i, (card, source)) in self.cards.iter().enumerate() {
            // Physical provenance survives row lowering, guard selection and
            // repeated expansion of the same include at different positions.
            if card == super::RUN
                || matches!(split(card).0, ".tran" | ".meas" | ".measure" | ".four")
            {
                sites.insert((source.file.clone(), source.line));
            }
            let cmd = split(card).0;
            let sweep = control_sweep(cmd).filter(|_| self.program.is_empty());
            if sweep.is_some() || (self.first_run == Some(i) && card != super::RUN) {
                lines.push(SpiceLine {
                    text: if let Some(kind) = sweep {
                        format!(".control analysis {kind}")
                    } else {
                        ".control analysis".into()
                    },
                    source: Some(source.clone()),
                });
            }
            if self.overrides_deck(card) {
                lines.push(SpiceLine {
                    text: format!(".control {card}"),
                    source: Some(source.clone()),
                });
            }
            lines.push(SpiceLine {
                text: card.clone(),
                source: Some(source.clone()),
            });
        }
    }

    pub(crate) fn read_with_invocation<'a>(
        invocation: Invocation,
        lines: &mut impl Iterator<Item = (usize, &'a str)>,
        opening: SourceLine,
        args: &str,
        dir: &Path,
    ) -> Result<Self> {
        // Compatibility checks use the direct deck command vocabulary,
        // without running the program or publishing any of its files.
        let invocation = Invocation {
            sequential: invocation.sequential || invocation.command == Some("compat"),
            ..invocation
        };
        let mut block = Self {
            opening: opening.line,
            cards: Vec::new(),
            first_run: None,
            vector_commands: Vec::new(),
            program: Vec::new(),
            outputs: Vec::new(),
            steps: Vec::new(),
        };
        Self::commands(invocation, lines, opening, args, |origin, mut command| {
            if !invocation.sequential && matches!(block.outputs.last(), Some((_, _, Output::Quit)))
            {
                return Ok(());
            }
            if invocation.sequential {
                // Keep a bare write in the executable program. Its destination
                // depends on rawfile at execution time. The static schedule
                // still needs a write marker for guarded output checks.
                block.program.push((origin.clone(), command.clone()));
                if command.eq_ignore_ascii_case("write") {
                    command.push_str(" rawspice.raw");
                }
                let (cmd, args) = split(&command);
                match lowercase(cmd).as_ref() {
                    "let" | "unlet" | "echo" | "print" | "setplot" | "destroy" | "alter"
                    | "alterparam" | "altermod" | "foreach" | "while" | "dowhile" | "if"
                    | "else" | "end" | "meas" | "measure" | "setscale" | "settype" | "deftype"
                    | "setcs" => return Ok(()),
                    "set"
                        if args.to_ascii_lowercase().contains("$curplot")
                            || args.contains("$&") =>
                    {
                        return Ok(())
                    }
                    _ => {}
                }
            }
            block.push(origin, &command, dir, invocation)
        })?;
        Ok(block)
    }

    // The mixed .func prepass must see the same logical commands and source
    // lines as the reader. Return the zero-based closing delimiter index.
    pub(crate) fn commands<'a>(
        invocation: Invocation,
        lines: &mut impl Iterator<Item = (usize, &'a str)>,
        opening: SourceLine,
        args: &str,
        mut emit: impl FnMut(SourceLine, String) -> Result<()>,
    ) -> Result<usize> {
        let mut comments = Comments {
            sequential: invocation.sequential,
            ..Default::default()
        };
        if !comments.strip(args, &opening, None)?.trim().is_empty() {
            return Err(format!("{opening}: invalid .control {args}").into());
        }
        let mut pending = None::<(SourceLine, String)>;
        let mut continued = false;
        for (i, raw) in lines {
            let origin = SourceLine {
                file: opening.file.clone(),
                line: i + 1,
            };
            let previous = pending
                .as_ref()
                .filter(|_| continued || raw.trim_start().starts_with('+'))
                .map(|(_, command)| command.as_str());
            let clean = comments.strip(raw, &origin, previous)?;
            let text = clean.trim();
            if text.is_empty() || text.starts_with('#') {
                continue;
            }
            let (cmd, args) = split(text);
            let end = zams_solve::SpiceTemplate::is_control_end(cmd);
            if cmd.eq_ignore_ascii_case(".control") {
                return Err(format!("{origin}: nested .control (opened at {opening})").into());
            }
            if continued && end {
                return Err(
                    format!("{origin}: dangling .control continuation before .endc").into(),
                );
            }
            let part = text.strip_suffix('\\').unwrap_or(text).trim_end();
            let join = continued || text.starts_with('+');
            continued = text.ends_with('\\');
            if part.is_empty() || part == "+" {
                return Err(format!("{origin}: empty .control continuation").into());
            }
            if join {
                let (_, command) = pending
                    .as_mut()
                    .ok_or_else(|| format!("{origin}: unexpected .control continuation"))?;
                append_continuation(command, part.strip_prefix('+').unwrap_or(part));
                continue;
            }
            if let Some((source, command)) = pending.take() {
                emit(source, command)?;
            }
            if end {
                if comments.opening.is_some() {
                    return Err(format!("{origin}: unclosed comment in .control").into());
                }
                if !args.is_empty() {
                    return Err(format!("{origin}: invalid {text}").into());
                }
                return Ok(i);
            }
            pending = Some((origin, part.into()));
        }
        if let Some(origin) = comments.opening {
            return Err(format!("{origin}: unclosed comment in .control").into());
        }
        if let Some((source, command)) = pending {
            if continued {
                return Err(
                    format!("{source}: dangling .control continuation at end of file").into(),
                );
            }
            emit(source, command)?;
        }
        Err(format!("{opening}: unclosed .control").into())
    }

    fn push(
        &mut self,
        origin: SourceLine,
        command: &str,
        dir: &Path,
        invocation: Invocation,
    ) -> Result<()> {
        let (cmd, args) = split(command);
        let cmd = lowercase(cmd);
        if self.program.is_empty()
            && (analysis(&cmd)
                || matches!(
                    cmd.as_ref(),
                    "run"
                        | "let"
                        | "unlet"
                        | "destroy"
                        | "write"
                        | "wrdata"
                        | "four"
                        | "fourier"
                        | "meas"
                        | "measure"
                        | "plot"
                        | "iplot"
                        | "gnuplot"
                        | "print"
                        | "hardcopy"
                ))
        {
            self.vector_commands
                .push((origin.clone(), command.to_owned()));
        }
        if !invocation.sequential && (cmd == "run" || analysis(&cmd)) {
            let kind = if cmd == "lstb" { "stb" } else { &cmd };
            self.steps.push(Step::Run(kind.to_string(), origin.clone()));
        }
        if cmd == "setplot" {
            if let Some(name) = ["noise1", "noise2"]
                .into_iter()
                .find(|name| args.eq_ignore_ascii_case(name))
            {
                self.steps.push(Step::NoisePlot(name));
                return Ok(());
            }
        }
        let card = match cmd.as_ref() {
            "run" if args.is_empty() => {
                self.first_run.get_or_insert(self.cards.len());
                super::RUN.into()
            }
            name if analysis(name) => {
                self.first_run.get_or_insert(self.cards.len());
                format!(".{cmd} {args}")
            }
            "disto" => {
                return Err(format!("{origin}: {}", crate::front::analysis_cards::DISTO).into())
            }
            "meas" | "measure" => {
                self.steps.push(Step::Measure(
                    split(args).0.to_ascii_lowercase(),
                    origin.clone(),
                ));
                format!(".{cmd} {args}")
            }
            "four" | "fourier" => format!(".four {args}"),
            "pre_osdi" => {
                for card in super::pre_osdi(dir, args).map_err(|e| format!("{origin}: {e}"))? {
                    self.cards.push((card, origin.clone()));
                }
                return Ok(());
            }
            // Named analyses do not run the script's default write.
            "write" | "set" if args.is_empty() => return Ok(()),
            "save" | "write" | "wrdata" | "set" | "unset" | "quit" => {
                let output = output_directive(&cmd, args, invocation).map_err(|e| {
                    format!("{origin}: unsupported .control command: {cmd} {args} ({e})")
                })?;
                if !invocation.sequential
                    && matches!(output, Output::Write { .. } | Output::Wrdata { .. })
                {
                    self.steps.push(Step::Write(origin.clone()));
                }
                // Sequential saves take effect only when the VM reaches them.
                if !invocation.sequential || !matches!(output, Output::Save(_)) {
                    self.outputs.push((self.cards.len(), origin, output));
                }
                return Ok(());
            }
            "let" => {
                let (name, expr) = args.split_once('=').unwrap_or_default();
                let name = name.trim();
                if name.is_empty()
                    || expr.trim().is_empty()
                    || !name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
                    || matches!(lowercase(name).as_ref(), "time" | "frequency" | "all")
                {
                    return Err(format!("{origin}: unsupported .control command: let {args} (use a new identifier, do not shadow simulation vectors)").into());
                }
                return Ok(());
            }
            "unlet" if !args.is_empty() => return Ok(()),
            "destroy" if args.eq_ignore_ascii_case("all") => return Ok(()),
            "reset" if args.is_empty() => {
                if !invocation.sequential {
                    self.steps.push(Step::Reset(origin));
                }
                return Ok(());
            }
            "echo" | "print" if redirects(args) => {
                return Err(format!("{origin}: unsupported .control command: {cmd} {args} (file redirection is unsupported, use wrdata FILE VECTORS)").into());
            }
            // Check grouping and reject redirection without evaluating expressions.
            "print" => {
                crate::front::tokens(args).map_err(|e| {
                    format!("{origin}: unsupported .control command: {cmd} {args} ({e})")
                })?;
                return Ok(());
            }
            // The VM diagnoses skipped file commands only if reached.
            name if Self::ignored_output(name).is_some() => return Ok(()),
            "plot" | "iplot" | "echo" | "display" | "remzerovec" | "acct" | "rusage"
            | "listing" => return Ok(()),
            "option" | "options" => {
                let (temp, settings) = Self::option_settings(args, invocation).map_err(|e| {
                    format!("{origin}: invalid .control command: {cmd} {args} ({e})")
                })?;
                // Validate the entire script here. The VM applies settings
                // only as it reaches each command, including after a run.
                if invocation.sequential {
                    return Ok(());
                }
                if temp.is_some() || !settings.is_empty() {
                    self.steps.push(Step::Option {
                        site: (origin.file.clone(), origin.line),
                        temperature: temp.is_some(),
                    });
                }
                if let Some(temp) = temp {
                    self.cards.push((format!(".temp {temp}"), origin.clone()));
                }
                if settings.is_empty() {
                    return Ok(());
                }
                format!(".{cmd} {settings}")
            }
            _ => {
                let message = format!("{origin}: unsupported .control command: {cmd} {args}");
                let hint = match cmd.as_ref() {
                    "while" | "foreach" | "dowhile" | "repeat" | "if" | "goto" => {
                        "use .step param NAME list VALUES or separate static decks"
                    }
                    "alter" | "alterparam" | "altermod" => {
                        "use .param and .step or a top-level .alter case"
                    }
                    "compose" | "linearize" | "fft" | "setplot" => {
                        "export each analysis with wrdata and post-process the samples offline"
                    }
                    "shell" | "source" | "cd" | "load" => {
                        "run external commands separately and use .include for static netlists"
                    }
                    _ => return Err(message.trim_end().into()),
                };
                return Err(format!("{} ({hint})", message.trim_end()).into());
            }
        };
        self.cards.push((card, origin));
        Ok(())
    }
}

// Quoted text and angle brackets in v(bus<3>) are display operands.
fn redirects(args: &str) -> bool {
    let mut quote = None;
    let mut chars = args.chars();
    let mut depth = 0usize;
    while let Some(ch) = chars.next() {
        if let Some(q) = quote {
            if ch == q {
                quote = None;
            } else if ch == '\\' {
                chars.next();
            }
        } else {
            match ch {
                '\'' | '"' => quote = Some(ch),
                '(' => depth += 1,
                ')' => depth = depth.saturating_sub(1),
                '>' | '<' | '|' if depth == 0 => return true,
                '`' => return true,
                _ => {}
            }
        }
    }
    false
}

fn output_directive(cmd: &str, args: &str, invocation: Invocation) -> Result<Output> {
    match cmd {
        "quit" if matches!(args, "" | "0") => Ok(Output::Quit),
        "quit" => Err("expected quit or quit 0".into()),
        "unset" => Ok(Output::Unset(
            args.split_whitespace()
                .map(str::to_ascii_lowercase)
                .collect(),
        )),
        "set" => {
            let (solver, settings) = solver_settings(args, true, invocation)?;
            if !solver.is_empty() || settings.is_empty() {
                return Err(
                    "expected output settings such as filetype=ascii or wr_vecnames".into(),
                );
            }
            Ok(Output::Set(settings))
        }
        "save" => Ok(Output::Save(save_vectors(args)?)),
        _ => {
            let (file, rest) = super::file_arg(args)?;
            if file.is_empty()
                || file.contains(['|', '>', '<', '`'])
                || (file.contains('$') && !invocation.sequential)
            {
                return Err("expected a literal output file name".into());
            }
            if !(invocation.sequential && Path::new(file).is_absolute() && !file.starts_with("//"))
                && !super::below_root(Path::new(&file.replace('\\', "/")))
            {
                return Err("expected a relative output path without parent traversal".into());
            }
            let file = file.to_owned();
            if cmd == "write" {
                Ok(Output::Write {
                    file,
                    vectors: if rest.is_empty() {
                        vec![]
                    } else {
                        vectors(rest)?
                    },
                })
            } else {
                Ok(Output::Wrdata {
                    file,
                    vectors: if rest.is_empty() && invocation.sequential {
                        vec![]
                    } else {
                        vectors(rest)?
                    },
                })
            }
        }
    }
}

pub(super) fn save_vectors(args: &str) -> Result<Vec<String>> {
    super::parse_output_card("save", args)?;
    vectors(args)
}

fn vectors(args: &str) -> Result<Vec<String>> {
    let mut vectors = Vec::new();
    for group in crate::deck::probe::list(args) {
        if group.is_empty() || group.contains(['|', '>', '<', '`']) {
            return Err("expected a vector list".into());
        }
        vectors.extend(crate::front::tokens(group)?.into_iter().map(String::from));
    }
    Ok(vectors)
}

type Settings = Vec<(String, Option<String>)>;

// A single option command can mix display precision and solver settings.
// Consume complete assignments so an output flag cannot mask a state change.
fn solver_settings(args: &str, set: bool, invocation: Invocation) -> Result<(String, Settings)> {
    use super::vocabulary::{spice, Disposition, Scope};

    let mut settings = Vec::new();
    let fields = crate::front::comma_fields(args)?;
    let mut solver = Vec::new();
    let mut rest = fields.as_slice();
    while let Some((&key, tail)) = rest.split_first() {
        let key = lowercase(key);
        let setting = match tail {
            ["="] | ["=", "=", ..] => return Err(format!("missing {key} option value").into()),
            ["=", values @ ..] => &rest[..2 + crate::front::option_value_len(values)],
            _ => &rest[..1],
        };
        match (key.as_ref(), setting) {
            (name, [_] | [_, "=", _]) if name.starts_with("color") || name.starts_with("hcopy") => {
                settings.push((key.into_owned(), setting.get(2).map(|s| (*s).to_owned())));
            }
            ("units", [_, "=", v])
                if set && matches!(lowercase(v).as_ref(), "degrees" | "radians") =>
            {
                settings.push((key.into_owned(), Some((*v).to_owned())));
            }
            ("nfreqs", [_, "=", value]) if set && invocation.sequential => {
                if !value.contains('$') {
                    crate::four::control_harmonics(value)?;
                }
                settings.push((key.into_owned(), Some((*value).to_owned())));
            }
            ("num_threads", [_, "=", v]) if set => {
                // The batch VM validates this setting when it executes. Single-analysis
                // commands accept a literal hint and keep their CLI worker budget.
                if !invocation.sequential && v.parse::<std::num::NonZeroUsize>().is_err() {
                    return Err("expected positive num_threads".into());
                }
                settings.push((key.into_owned(), Some((*v).to_owned())));
            }
            ("temp" | "curplot", [_, "=", v]) if set && invocation.sequential => {
                settings.push((key.into_owned(), Some((*v).to_owned())));
            }
            (name, [flag]) if spice(name, Scope::Option) == Some(Disposition::BareFlag) => {
                solver.push(*flag)
            }
            ("filetype", [_, "=", kind]) => {
                let (kind, tail) = super::file_arg(kind)?;
                if !tail.is_empty() || !matches!(lowercase(kind).as_ref(), "ascii" | "binary") {
                    return Err("expected filetype=ascii or filetype=binary".into());
                }
                settings.push((key.into_owned(), Some(kind.to_ascii_lowercase())));
            }
            ("numdgt" | "measdgt", [_, "=", n]) if n.parse::<u32>().is_ok() => {
                settings.push((key.into_owned(), Some((*n).to_owned())));
            }
            (
                "wr_singlescale" | "wr_vecnames" | "noaskquit" | "appendwrite" | "nopage"
                | "nomoremode" | "sqrnoise",
                _,
            ) => {
                if setting.len() != 1 || (key == "sqrnoise" && !invocation.sequential) {
                    return Err(format!("unsupported option {key}").into());
                }
                settings.push((key.into_owned(), None));
            }
            // The sequential VM calls this parser again after expanding
            // the current loop variables, just as for numeric options.
            ("method", [_, "=", method])
                if (!invocation.sequential || !method.contains('$'))
                    && !matches!(
                        lowercase(method).as_ref(),
                        "gear" | "trap" | "be" | "bdf" | "trbdf2"
                    ) =>
            {
                return Err(format!("unsupported transient method {method}").into());
            }
            ("maxord", [_, "=", order])
                if order.parse::<f64>().is_ok_and(|n| n != 1. && n != 2.) =>
            {
                return Err(format!("invalid maxord={order}: expected 1 or 2").into());
            }
            (name, _) if crate::front::solver_option(name) => {
                if setting.len() == 1 && !matches!(name, "savecurrents" | "trannoise_flicker") {
                    return Err(format!("missing {key} option value").into());
                }
                solver.extend_from_slice(setting);
            }
            // Only the sequential VM has script variables. Keep malformed
            // settings and unknown bare flags out of its string namespace.
            (name, [_, "=", value])
                if set
                    && invocation.sequential
                    && super::probe_identifier(name)
                    && spice(name, Scope::Option).is_none()
                    && !matches!(name, "units" | "measdgt") =>
            {
                settings.push((key.into_owned(), Some((*value).to_owned())));
            }
            _ => return Err(format!("unsupported option {key}").into()),
        }
        rest = &rest[setting.len()..];
    }
    let rest = if solver.len() == fields.len() {
        args.to_owned()
    } else {
        solver.join(" ")
    };
    Ok((rest, settings))
}

#[derive(Default)]
struct Comments {
    sequential: bool,
    depth: usize,
    opening: Option<SourceLine>,
}

impl Comments {
    // Keep quoted paths intact and ignore command-like text even when a
    // nested block comment spans several physical lines.
    fn strip(&mut self, raw: &str, origin: &SourceLine, previous: Option<&str>) -> Result<String> {
        let mut out = String::new();
        let mut quote = None;
        // Check the uncommented command prefix, including a continued
        // destination. "write //host/share" must not become a bare write.
        let in_destination = |prefix: &str| {
            let prefix = prefix.trim_start();
            let (cmd, args) = if let Some(cmd) = previous {
                (cmd, prefix.strip_prefix('+').unwrap_or(prefix))
            } else if let Some(pair) = prefix.split_once(char::is_whitespace) {
                pair
            } else {
                return false;
            };
            (cmd.eq_ignore_ascii_case("write") || cmd.eq_ignore_ascii_case("wrdata"))
                && !args.trim_start().contains(char::is_whitespace)
        };
        let raw = raw.trim();
        let mut chars = raw.char_indices().peekable();
        while let Some((i, c)) = chars.next() {
            // A standalone "$ comment" is still a comment. Check substitutions
            // inside commands (including quoted operands) before discarding text.
            if self.depth == 0
                && c == '$'
                && !self.sequential
                && (previous.is_some() || !out.trim().is_empty())
                && !zams_solve::SpiceTemplate::is_control_end(split(&out).0)
                && chars
                    .peek()
                    .is_some_and(|&(_, ch)| ch.is_ascii_alphanumeric() || "_&{#?(".contains(ch))
            {
                return Err(format!("{origin}: unsupported .control substitution {} (use literal file and vector names)", split(&raw[i..]).0).into());
            }
            if let Some(q) = quote {
                out.push(c);
                if c == q {
                    quote = None;
                } else if c == '\\' {
                    out.extend(chars.next().map(|(_, c)| c));
                }
            } else if c == '/' && matches!(chars.peek(), Some((_, '*'))) {
                chars.next();
                if self.depth == 0 {
                    self.opening = Some(origin.clone());
                    out.push(' ');
                }
                self.depth += 1;
            } else if self.depth > 0 {
                if c == '*' && matches!(chars.peek(), Some((_, '/'))) {
                    chars.next();
                    self.depth -= 1;
                    if self.depth == 0 {
                        self.opening = None;
                    }
                }
            } else if c == ';' || (c == '*' && out.trim().is_empty()) {
                break;
            } else if (c == '/' && matches!(chars.peek(), Some((_, '/'))))
                || (c == '$'
                    && (out.is_empty() || out.ends_with(char::is_whitespace))
                    && (!self.sequential || chars.peek().is_none_or(|(_, c)| c.is_whitespace())))
            {
                if !in_destination(&out) || matches!(split(&raw[i..]).0, "//" | "$") {
                    break;
                }
                out.push(c);
            } else {
                if matches!(c, '\'' | '"') {
                    quote = Some(c);
                }
                out.push(c);
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use crate::{cards::Cards, Result, Scratch};
    use std::fs;

    #[test]
    fn control_end_aliases_close_only_on_complete_commands() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("control.sp");
        for end in [".EndControl", ".endctl"] {
            for header in ["title", "simulator lang=spice"] {
                fs::write(
                    &path,
                    format!("{header}\nV1 a 0 1\n.control\nop\n{end} $done\nR1 a 0 1k\n.end"),
                )?;
                let mut cards = Cards::default();
                cards.read_root(&path, &path, &mut Default::default())?;
                assert!(cards.control.present);
            }
        }
        for end in [".endcontrol extra", ".endctrlong"] {
            fs::write(&path, format!("title\n.control\nop\n{end}\n.endc\n.end"))?;
            let err = Cards::default()
                .read_root(&path, &path, &mut Default::default())
                .unwrap_err();
            assert!(err.to_string().contains(end), "{err}");
        }
        Ok(())
    }

    #[test]
    fn control_parsing_uses_the_deck_invocation() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("control.sp");
        fs::write(
            &path,
            "title\n.control\nwrdata $file v(out)\nset sqrnoise\n.endc\n.end",
        )?;
        let read = |sequential| -> Result<Cards> {
            let mut cards = Cards::default();
            cards.invocation.sequential = sequential;
            cards.read_root(&path, &path, &mut Default::default())?;
            Ok(cards)
        };
        let batch = read(true)?;
        assert_eq!(batch.control.program[0].1, "wrdata $file v(out)");
        assert_eq!(batch.control.outputs.len(), 2);
        let error = read(false).err().unwrap();
        assert!(error
            .to_string()
            .contains("unsupported .control substitution"));
        Ok(())
    }

    #[test]
    fn typed_output_requests_keep_order_vectors_and_origins_on_cache_hits() -> Result<()> {
        use super::Output;
        let dir = Scratch::new()?;
        let path = dir.0.join("batch.sp");
        let inc = dir.0.join("batch.inc");
        fs::write(&path, "title\n.include batch.inc\n.end")?;
        fs::write(
            &inc,
            r#".control
set filetype=ASCII wr_singlescale
save v(a,b) i(V1)
run
write "Out Put.RAW"
tran 1n 4n
wrdata results.dat time
+ v(a,b) i(V1)
quit
.endc"#,
        )?;
        for _ in 0..2 {
            let cards = Cards::load(&path)?;
            let requests = cards.control.outputs;
            let file = zams_api::clean_canonicalize(&inc)?;
            assert!(requests
                .iter()
                .all(|(_, origin, _)| origin.file.as_ref() == file));
            assert_eq!(
                requests
                    .into_iter()
                    .map(|(pos, origin, output)| (pos, origin.line, output))
                    .collect::<Vec<_>>(),
                vec![
                    (
                        0,
                        2,
                        Output::Set(vec![
                            ("filetype".into(), Some("ascii".into())),
                            ("wr_singlescale".into(), None)
                        ])
                    ),
                    (0, 3, Output::Save(vec!["v(a,b)".into(), "i(V1)".into()])),
                    (
                        1,
                        5,
                        Output::Write {
                            file: "Out Put.RAW".into(),
                            vectors: vec![]
                        }
                    ),
                    (
                        2,
                        7,
                        Output::Wrdata {
                            file: "results.dat".into(),
                            vectors: vec!["time".into(), "v(a,b)".into(), "i(V1)".into()]
                        }
                    ),
                    (2, 9, Output::Quit),
                ]
            );
        }
        Ok(())
    }

    #[test]
    fn batch_options_apply_to_dot_card_runs_in_both_readers() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("batch.sp");
        for header in ["batch", "simulator lang=spice"] {
            fs::write(
                &path,
                format!(
                    r#"{header}
V1 out 0 1
.tran 1n 4n
.CoNtRoL $setup
  SeT filetype = ascii numdgt=17
  set wr_singlescale
  + wr_vecnames
  option measdgt=12
  OpTiOn method=gear, numdgt=16
  + maxord=1
  options savecurrents
  RuN
  wrdata "wave;form.dat" time
  * output continuation
  + v(out)
  print v(out)
  quit
.EnDc // done
R1 out 0 1k
.end"#
                ),
            )?;
            let deck = crate::front::parse_spice_file(&path)?;
            assert_eq!(deck.options["method"], "be");
            assert_eq!(deck.options["savecurrents"], "true");
            assert_eq!(deck.tran, Some((1e-9, 4e-9)));
            assert_eq!(deck.elements().len(), 2);
            assert!(!dir.0.join("wave;form.dat").exists());
        }
        Ok(())
    }

    #[test]
    fn issue_2090_control_tran_options_follow_the_complete_deck() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("options.sp");
        for header in ["options", "simulator lang=spice"] {
            fs::write(
                &path,
                format!(
                    "{header}
V1 out 0 1
.control
option reltol=1e-4 tnom=35 gmin=1e-10
option reltol=1e-5
tran 1n 4n
.endc
.options reltol=1e-3 tnom=27 gmin=1e-12 abstol=1e-9
.end"
                ),
            )?;
            let deck = crate::front::parse_spice_file(&path)?;
            for (key, value) in [
                ("reltol", 1e-5),
                ("tnom", 35.),
                ("gmin", 1e-10),
                ("abstol", 1e-9),
            ] {
                assert_eq!(crate::expr::scalar(&deck.options[key])?, value);
            }
        }
        Ok(())
    }

    #[test]
    fn comments_cannot_close_a_block_or_introduce_commands() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("comments.sp");
        for header in ["comments", "simulator lang=spice"] {
            fs::write(
                &path,
                format!(
                    r#"{header}
V1 out 0 1
.control /* header /* .endc */ */
  * .control /* ignored
  $comment .endc
  // alter V1=2
  ; foreach x 1 2
  /* outer
     /* inner .endc */
     let x=1
  */ TrAn 1n /* step */
  * .endc
  + 4n ; .control
  echo "/*" '//' "$" ";"
  quit
.endc $done
.end"#
                ),
            )?;
            let deck = crate::front::parse_spice_file(&path)?;
            assert_eq!(deck.tran, Some((1e-9, 4e-9)));
        }
        Ok(())
    }

    #[test]
    fn script_diagnostics_name_the_command_and_physical_include_line() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        let include = dir.0.join("commands.inc");
        for header in ["title", "simulator lang=spice"] {
            fs::write(&path, format!("{header}\n.include commands.inc\n.end"))?;
            for (input, command) in [
                ("FoReAcH bias 1 2", "foreach bias 1 2"),
                ("if v(out) > 1", "if v(out) > 1"),
                ("let x = v(out)", "let x = v(out)"),
                ("alter R1=2", "alter R1=2"),
                ("reset extra", "reset extra"),
                ("source edits.sp", "source edits.sp"),
                ("set numdgt=17\n+ temp=50", "set numdgt=17 temp=50"),
                ("unknown_command", "unknown_command"),
            ] {
                fs::write(
                    &include,
                    format!(".control\nprint v(out)\n+ v(in)\n/* .endc */\n {input} ; note\n.endc"),
                )?;
                let err = Cards::load(&path).err().unwrap().to_string();
                assert!(
                    err.contains(&format!(
                        "commands.inc:5: unsupported .control command: {command}"
                    )),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn options_cannot_retroactively_change_an_earlier_run() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        fs::write(dir.0.join("late.inc"), ".control\noption temp=50\n.endc")?;
        for header in ["title", "simulator lang=spice"] {
            fs::write(
                &path,
                format!("{header}\n.tran 1n 4n\n.control\nrun\n.endc\n.include late.inc"),
            )?;
            let err = Cards::load(&path).err().unwrap().to_string();
            assert!(
                err.contains("late.inc:2: unsupported .control command: option temp=50"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_plots_follow_expanded_guards_and_keep_dot_measurements() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("plots.sp");
        fs::write(
            &path,
            "title
V1 x 0 1
.step param enable list 0 1
.meas tran common max v(x)
.control
tran 1n 2n
.endc
.if 1
.include outer.inc
.endif
.if 0
.control
tran 1n 9n
meas tran inactive max v(x)
.endc
.endif",
        )?;
        fs::write(
            dir.0.join("outer.inc"),
            ".control
meas tran early max v(x)
.endc
.if enable
.include inner.inc
.endif",
        )?;
        fs::write(
            dir.0.join("inner.inc"),
            ".control
tran 1n 4n
measure tran late max v(x)
.endc",
        )?;
        let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
        let plan = crate::front::Template::new(&cards, 0)?;
        assert_eq!(plan.point_count(), 3);
        assert_eq!(plan.axes(), ["alter", "enable"]);
        assert!(plan.has_control_output());
        for (point, (stop, name)) in [(2e-9, "early"), (2e-9, "early"), (4e-9, "late")]
            .into_iter()
            .enumerate()
        {
            let mut inputs = Default::default();
            let (deck, _, measures, ..) = plan.elaborate(point, &mut inputs)?;
            assert_eq!(deck.tran, Some((1e-9, stop)));
            assert_eq!(
                measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
                ["common", name]
            );
            assert_eq!(
                inputs.contains(&zams_api::clean_canonicalize(&dir.0.join("inner.inc"))?),
                point != 0
            );
        }
        Ok(())
    }

    #[test]
    fn single_control_window_overrides_later_deck_window_without_an_axis() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("single.sp");
        let commands = ".control
tran 1n 4n uic
measure tran local max v(x)
fourier 1g v(x)
.endc";
        fs::write(dir.0.join("single.inc"), commands)?;
        for (header, body) in [
            ("plain", commands),
            ("simulator lang=spice", commands),
            ("guarded", ".if 1\n.include single.inc\n.endif"),
        ] {
            fs::write(
                &path,
                format!("{header}\nV1 x 0 1\n{body}\n.TRAN 2n 8n\n.meas tran common max v(x)"),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            let plan = crate::front::Template::new(&cards, 0)?;
            assert_eq!(plan.point_count(), 1);
            assert!(plan.axes().is_empty());
            let (deck, _, measures, four, ..) = plan.elaborate(0, &mut Default::default())?;
            assert_eq!(deck.tran, Some((1e-9, 4e-9)), "{header}");
            assert_eq!(
                measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
                ["local", "common"]
            );
            assert_eq!(four.len(), 1);
        }
        Ok(())
    }

    #[test]
    fn bare_run_needs_a_selected_deck_transient() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("runs.sp");
        for header in [
            "plain",
            "simulator lang=spectre\nload (x 0) resistor r=1k\nsimulator lang=spice",
        ] {
            for (window, expected) in [
                (".op", false),
                (".tran 1n 2n", true),
                (
                    ".step param en list 0 0\n.if en\n.tran 1n 2n\n.endif",
                    false,
                ),
                (".step param en list 0 1\n.if en\n.tran 1n 2n\n.endif", true),
            ] {
                fs::write(
                    &path,
                    format!("{header}\nV1 x 0 1\n{window}\n.control\nrun\ntran 1n 4n\n.endc"),
                )?;
                let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
                let plan = crate::front::Template::new(&cards, 0)?;
                assert_eq!(plan.has_deck_transient(), expected, "{header} {window}");
            }
        }
        Ok(())
    }

    #[test]
    fn bare_runs_use_the_deck_window_and_own_their_outputs() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("runs.sp");
        let commands = ".control
run
meas tran first max v(x)
four 1g v(x)
tran 1n 2n
measure tran short max v(x)
.endc
.control
RuN
meas tran last max v(x)
fourier 2g v(x)
.endc";
        fs::write(dir.0.join("runs.inc"), commands)?;
        for (header, body) in [
            ("plain", commands),
            ("simulator lang=spice", commands),
            ("guarded", ".if 1\n.include runs.inc\n.endif"),
        ] {
            fs::write(
                &path,
                format!("{header}\nV1 x 0 1\n.tran 1n 4n\n.meas tran common max v(x)\n{body}"),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            let plan = crate::front::Template::new(&cards, 0)?;
            assert_eq!(plan.point_count(), 3, "{header}");
            for (point, (name, stop, requests)) in
                [("first", 4e-9, 1), ("short", 2e-9, 0), ("last", 4e-9, 1)]
                    .into_iter()
                    .enumerate()
            {
                let (deck, _, measures, four, ..) =
                    plan.elaborate(point, &mut Default::default())?;
                assert_eq!(deck.tran, Some((1e-9, stop)), "{header}");
                assert_eq!(
                    measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
                    ["common", name]
                );
                assert_eq!(four.len(), requests, "plot {point}");
            }
        }
        Ok(())
    }

    #[test]
    fn alternate_control_plots_replace_or_inherit_the_base_schedule() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("epochs.sp");
        for guard in ["", ".if 1\n"] {
            let end = if guard.is_empty() { "" } else { ".endif" };
            fs::write(
                &path,
                format!(
                    "plots
V1 x 0 1
.control
tran 1n 2n
meas tran first max v(x)
four 1g v(x)
tran 1n 3n
meas tran second max v(x)
.endc
.alter own
{guard}.control
tran 1n 4n
meas tran third max v(x)
tran 1n 5n
meas tran fourth max v(x)
fourier 1g v(x)
.endc
{end}
.alter single
.control
tran 1n 6n
meas tran fifth max v(x)
.endc
.meas tran after max v(x)
.alter inherit
V1 x 0 2"
                ),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            let plan = crate::front::Template::new(&cards, 0)?;
            assert_eq!(plan.point_count(), 7);
            for (point, (epoch, stop, names, requests)) in [
                (0., 2e-9, "first", 1),
                (0., 3e-9, "second", 0),
                (1., 4e-9, "third", 0),
                (1., 5e-9, "fourth", 1),
                (2., 6e-9, "fifth after", 0),
                (3., 2e-9, "first", 1),
                (3., 3e-9, "second", 0),
            ]
            .into_iter()
            .enumerate()
            {
                let (deck, _, measures, four, ..) =
                    plan.elaborate(point, &mut Default::default())?;
                assert_eq!(
                    plan.trial_coordinates(point, 0, crate::spectre::statistics::Variation::All)?
                        ["alter"],
                    epoch
                );
                assert_eq!(deck.tran, Some((1e-9, stop)));
                assert_eq!(
                    measures
                        .iter()
                        .map(|m| m.name.as_str())
                        .collect::<Vec<_>>()
                        .join(" "),
                    names
                );
                assert_eq!(four.len(), requests, "plot {point}");
            }
        }
        Ok(())
    }

    #[test]
    fn deferred_include_rejects_post_run_options() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        fs::write(dir.0.join("late.inc"), ".control\noption temp=50\n.endc")?;
        fs::write(dir.0.join("run.inc"), ".control\nrun\n.endc")?;
        for run in [".control\nrun\n.endc", ".if 1\n.include run.inc\n.endif"] {
            fs::write(
                &path,
                format!("title\nV1 out 0 1\n.tran 1n 4n\n{run}\n.if 1\n.include late.inc\n.endif"),
            )?;
            let err = crate::front::parse_spice_file(&path)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("late.inc:2: unsupported .control command: option temp=50"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn trailing_reset_preserves_op_options_without_an_analysis_selector() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("op.sp");
        for header in ["plain", "simulator lang=spice"] {
            for (card, command) in [("", "op"), (".op", "run")] {
                fs::write(
                    &path,
                    format!("{header}\nV1 out 0 1\n.temp 27\n{card}\n.control\noption temp=77\n{command}\nreset\n.endc"),
                )?;
                let cards = Cards::load(&path)?;
                assert!(cards.analysis.is_none());
                let plan = crate::front::Template::new(&cards, 0)?;
                let deck = plan.elaborate(0, &mut Default::default())?.0;
                assert_eq!(deck.options["temp"].parse::<f64>()?, 77.);
            }
        }
        Ok(())
    }

    #[test]
    fn deferred_options_before_the_first_active_run_are_allowed() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        fs::write(dir.0.join("early.inc"), ".control\noption temp=50\n.endc")?;
        fs::write(
            &path,
            "title
V1 out 0 1
.tran 1n 4n
.if 0
.control
run
.endc
.else
.include early.inc
.endif
.control
run
.endc",
        )?;
        let deck = crate::front::parse_spice_file(&path)?;
        assert_eq!(deck.options["temp"].parse::<f64>()?, 50.);
        Ok(())
    }

    #[test]
    fn malformed_blocks_point_to_the_delimiter_or_comment() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        for header in ["title", "simulator lang=spice"] {
            for (body, reason) in [
                (".control\nrun", "2: unclosed .control"),
                (".control\n.control\n.endc", "3: nested .control"),
                (
                    ".control\n/* outer /* inner */\n.endc",
                    "3: unclosed comment in .control",
                ),
                (".control\n.endc extra", "3: invalid .endc extra"),
                (".endc", "2: invalid .endc"),
            ] {
                fs::write(&path, format!("{header}\n{body}"))?;
                let err = Cards::load(&path).err().unwrap().to_string();
                assert!(err.contains(&format!("test.sp:{reason}")), "{err}");
            }
        }
        Ok(())
    }
}
