//! Static checks for cards that may never reach instance elaboration.
use super::{front, split, Card};
use crate::{
    cards::{self, Analysis, Cards, Directive},
    deck::{LoadedDeck, Probe},
    expr::Expr,
    probe_core::Signal,
    Result,
};
use std::collections::BTreeSet;
use zams_solve::{Circuit, SourceLine};

#[derive(Default)]
struct Scope {
    parent: usize,
    models: BTreeSet<String>,
    parameters: BTreeSet<String>,
    cells: BTreeSet<String>,
    terminals: BTreeSet<String>,
    devices: BTreeSet<String>,
}

impl Scope {
    fn collect_model(&mut self, args: &str) {
        let name = split(args).0.to_ascii_lowercase();
        if let Some(base) = front::mos_family(&name) {
            self.models.insert(base.into());
        }
        self.models.insert(name);
    }

    fn collect_parameters(&mut self, args: &str) {
        if let Ok(fields) = front::comma_fields(args) {
            self.parameters.extend(
                front::parameters::assignment_keys(&fields)
                    .map(|(_, key)| key.to_ascii_lowercase()),
            );
        }
    }
}

pub(super) struct Declarations {
    scopes: Vec<Scope>,
    pub scope_at: Vec<usize>,
    guarded: Vec<bool>,
}

impl Declarations {
    // Collect forward references without exposing declarations in sibling cells.
    pub fn new<'a>(
        cards: impl Iterator<Item = (bool, &'a str, Option<SourceLine>)>,
        preloaded: &cards::CardCache,
    ) -> Self {
        let mut scopes = vec![Scope::default()];
        let mut cache = None;
        let mut replay = cards::IncludeReplay::default();
        let mut scope_at = Vec::with_capacity(cards.size_hint().0);
        let mut scope = 0;
        let mut depth = 0usize;
        let mut guarded = Vec::with_capacity(cards.size_hint().0);
        for (spice, text, origin) in cards {
            scope_at.push(scope);
            guarded.push(depth > 0);
            let (mut cmd, mut args) = split(text);
            if !spice && cmd == "inline" {
                (cmd, args) = split(args);
            }
            match (spice, cmd.to_ascii_lowercase().as_str()) {
                (true, ".if") => depth += 1,
                (true, ".endif") => depth = depth.saturating_sub(1),
                (true, ".param" | ".params") => scopes[scope].collect_parameters(args),
                (true, ".step") => {
                    if let Some(name) = front::step_name(args) {
                        scopes[scope].parameters.insert(name.to_ascii_lowercase());
                    }
                }
                (true, ".global") | (false, "global") => scopes[0]
                    .terminals
                    .extend(args.split_whitespace().map(str::to_ascii_lowercase)),
                (true, ".subckt") | (false, "subckt") => {
                    let name = front::subckt_name(args);
                    scopes[scope].cells.insert(name.to_ascii_lowercase());
                    scopes.push(Scope {
                        parent: scope,
                        ..Default::default()
                    });
                    scope = scopes.len() - 1;
                    scopes[scope].collect_parameters(args);
                    let fields =
                        front::grouped_fields(&args[name.len()..], !spice).unwrap_or_default();
                    let (pins, _) = front::parameters::split_assignments(&fields);
                    scopes[scope].terminals.extend(
                        pins.iter()
                            .flat_map(|pin| front::terminal_fields(pin))
                            .map(str::to_ascii_lowercase),
                    );
                }
                (true, ".ends") | (false, "ends") => scope = scopes[scope].parent,
                (true, ".model") | (false, "model") => scopes[scope].collect_model(args),
                (true, cmd) if (scope != 0 || depth != 0) && cards::is_include(cmd) => {
                    // Both guards and subcircuits defer includes. As for inline
                    // models, collect possible declarations here. Elaboration
                    // checks visibility and file errors in the selected arm.
                    let Some(origin) = origin else { continue };
                    let cache = cache.get_or_insert_with(|| preloaded.clone());
                    let Ok(included) = cards::Include::search(text, &origin, &cache.sourcepath)
                        .and_then(|file| Cards::included(&file, cache, &mut replay))
                    else {
                        continue;
                    };
                    let mut nesting = cards::SpiceDepth::default();
                    for line in &included.lines {
                        let (cmd, args) = split(&line.text);
                        if nesting.at_root(cmd) && cmd.eq_ignore_ascii_case(".model") {
                            scopes[scope].collect_model(args);
                        }
                    }
                }
                (true, cmd) if !cmd.starts_with('.') => {
                    scopes[scope].devices.insert(cmd.into());
                    // Before specialization, a positional field may denote a
                    // terminal or a model. Only reject provably absent names.
                    let fields = front::tokens(args).unwrap_or_default();
                    let (pos, _) = front::parameters::split_assignments(&fields);
                    scopes[scope].terminals.extend(
                        pos.iter()
                            .flat_map(|s| front::terminal_fields(s))
                            .map(str::to_ascii_lowercase),
                    );
                }
                _ => {}
            }
        }
        Self {
            scopes,
            scope_at,
            guarded,
        }
    }

    // Alter can select an expanded instance. Let can refer to a prior binding or
    // measurement. Do not execute the program or open its output files.
    pub fn check_control(
        &self,
        program: &[(zams_solve::SourceLine, String)],
        scheduled: &[Analysis],
        deck: &LoadedDeck,
        circuit: &Circuit,
    ) -> Result<()> {
        let mut bindings = BTreeSet::new();
        let mut strings = BTreeSet::new();
        let signals = std::cell::OnceCell::new();
        let check = |key: &str, bindings: &BTreeSet<String>| {
            let selected = signals.get_or_init(|| {
                deck.saves
                    .selected(deck, circuit)
                    .into_iter()
                    .map(|s| s.to_ascii_lowercase())
                    .collect()
            });
            check_vector(key, bindings, selected, deck, circuit, scheduled)
        };
        for (origin, text) in program {
            let (cmd, args) = split(text);
            let args = args.to_ascii_lowercase();
            let located = |e: Box<dyn std::error::Error>| format!("{origin}: .control {text}: {e}");
            let expression = |s: &str| {
                // String substitutions depend on loop and plot state.
                if s.contains('$') {
                    return Ok(());
                }
                crate::batch_plan::check_expression(s, |key| check(unqualify(key), &bindings))
            };
            match cmd.to_ascii_lowercase().as_str() {
                "foreach" => {
                    strings.insert(split(&args).0.to_owned());
                }
                "set" => {
                    let fields = front::comma_fields(&args).map_err(located)?;
                    strings.extend(
                        front::parameters::assignment_keys(&fields).map(|(_, key)| key.to_owned()),
                    );
                }
                "unset" => {
                    for key in args.split_whitespace() {
                        strings.remove(key);
                    }
                }
                "alter" => {
                    let (target, _, rhs) = crate::batch_plan::alter_args(&args).map_err(located)?;
                    expression(rhs).map_err(located)?;
                    if let Some(key) = rhs.trim().strip_prefix('$') {
                        if !key.is_empty()
                            && key.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
                            && !strings.contains(key)
                            && key != "curplot"
                        {
                            check(key, &bindings).map_err(located)?;
                        }
                    }
                    if !target.contains('$')
                        && !self.scopes[0].devices.contains(target)
                        && !deck.element_names().any(|name| {
                            name.eq_ignore_ascii_case(crate::batch_plan::alter_path(target))
                        })
                    {
                        return Err(located(format!("unknown alter target {target}").into()).into());
                    }
                }
                "let" => {
                    let (name, rhs) = args
                        .split_once('=')
                        .ok_or_else(|| located("expected let NAME = expression".into()))?;
                    expression(rhs).map_err(located)?;
                    let name = name.split_once('[').map_or(name, |(base, _)| base);
                    bindings.insert(unqualify(name.trim()).to_owned());
                }
                "wrdata" => {
                    let (_, vectors) = crate::cards::file_arg(&args).map_err(located)?;
                    if vectors != "all" && !vectors.contains('$') {
                        crate::batch_plan::check_vector_list(vectors, |key| {
                            check(unqualify(key), &bindings)
                        })
                        .map_err(located)?;
                    }
                }
                "unlet" => {
                    for name in args.split_whitespace() {
                        bindings.remove(name);
                    }
                }
                "meas" | "measure" => {
                    let (analysis, body) = split(&args);
                    if !args.contains('$') {
                        // Use the VM grammar, including vector expressions and
                        // results from earlier commands. Scalar limits have no
                        // value yet, so use the same placeholder for all of them.
                        let spec = crate::measure::Measure::control(analysis, body, |s| {
                            expression(s)?;
                            Ok(0.)
                        })
                        .map_err(located)?;
                        for signal in spec.signals().into_iter().flatten() {
                            if let Probe::Voltage(key) = &signal.probe {
                                expression(key).map_err(located)?;
                            }
                        }
                    }
                    bindings.insert(split(body).0.to_owned());
                }
                _ => (),
            }
        }
        Ok(())
    }

    // Dormant scopes have no bound circuit. Check direct local names here
    // and leave hierarchical paths to the normal per-instance resolver.
    pub fn check_references(&self, index: usize, cmd: &str, args: &str) -> Result<()> {
        let scope = self.scope_at[index];
        if scope == 0 && !self.guarded[index] {
            return Ok(());
        }
        let local = &self.scopes[scope];
        let node = |name: &str| -> Result<()> {
            if !matches!(name, "0" | "gnd")
                && !name.contains('.')
                && !local.terminals.contains(name)
                && !self.scopes[0].terminals.contains(name)
            {
                return Err(format!("unknown {cmd} node {name}").into());
            }
            Ok(())
        };
        let analysis = split(args).0.to_ascii_lowercase();
        for label in front::tokens(args)? {
            if !Signal::supports(label, &analysis) {
                continue;
            }
            let signal = Signal::parse(
                label,
                &analysis,
                &str::to_ascii_lowercase,
                &str::to_ascii_lowercase,
            )?;
            match &signal.probe {
                Probe::Voltage(name) => node(name)?,
                Probe::Current(name) if !name.contains('.') && !local.devices.contains(name) => {
                    return Err(format!("unknown {cmd} branch {name}").into())
                }
                _ => (),
            }
            if let Some(name) = signal.negative {
                node(&name)?;
            }
        }
        Ok(())
    }

    pub(super) fn check_statement(
        &self,
        index: usize,
        text: &str,
        origin: &SourceLine,
    ) -> Result<()> {
        use cards::vocabulary::{lookup, Dialect, Scope as Context};
        let scope = self.scope_at[index];
        let check = |statement: &str| {
            crate::spectre::check_statement(statement, origin, |master| {
                self.known(scope, master, true)
            })
        };
        if scope == 0 {
            return check(text);
        }
        let fields = front::grouped_fields(text, true).unwrap_or_default();
        let (pos, args) = front::parameters::split_assignments(&fields);
        let statement = match pos {
            [name, "info", rest @ ..]
                if lookup(name, Dialect::Spectre, Context::Statement).is_none()
                    && (rest.is_empty() || matches!(rest, [group] if group.starts_with('('))) =>
            {
                return Err(format!("{origin}: info requires top level").into());
            }
            _ if self.scopes[scope].terminals.contains("gnd") => {
                Self::alias_ground(text, pos, args)
            }
            _ => None,
        };
        check(statement.as_deref().unwrap_or(text))
    }

    // Isolated lowering would mistake a local gnd formal for a top-level
    // net. Use the same private name for pins and expression references.
    fn alias_ground(text: &str, pos: &[&str], args: &[&str]) -> Option<String> {
        let group;
        let (pos, args) = match (pos, args) {
            ([head @ .., tail], []) if tail.starts_with('(') && tail.contains('=') => {
                group = super::spectre_group(tail)?;
                (head, &group[..])
            }
            _ => (pos, args),
        };
        let mut ground = Vec::new();
        let mut terminal = |pin: &str| {
            if pin.eq_ignore_ascii_case("gnd") {
                ground.extend(text.substr_range(pin));
            }
        };
        if let [_, pins @ .., _] = pos {
            pins.iter()
                .flat_map(|pin| front::terminal_fields(pin))
                .for_each(&mut terminal);
        }
        // Visit keys and values in source order so the ranges can be replaced
        // backwards. Only ic and nodeset use node names as assignment keys.
        for (i, field) in args.iter().enumerate() {
            if args.get(i + 1) != Some(&"=") {
                field
                    .split(|c: char| !c.is_ascii_alphanumeric() && !"_.$!:#[]".contains(c))
                    .for_each(&mut terminal);
            } else if matches!(pos, ["ic" | "nodeset"]) {
                terminal(field);
            }
        }
        if ground.is_empty() {
            return None;
        }
        let mut alias = String::from("gnd_");
        let folded = cards::lowercase(text);
        while folded.contains(&alias) {
            alias.push('_');
        }
        let mut statement = text.to_owned();
        for range in ground.into_iter().rev() {
            statement.replace_range(range, &alias);
        }
        Some(statement)
    }

    fn known(&self, scope: usize, name: &str, cell: bool) -> bool {
        let name = name.to_ascii_lowercase();
        self.visible(scope, |s| {
            s.models.contains(&name) || (cell && s.cells.contains(&name))
        })
    }

    fn visible(&self, mut scope: usize, matches: impl Fn(&Scope) -> bool) -> bool {
        loop {
            let here = &self.scopes[scope];
            if matches(here) {
                return true;
            }
            if scope == 0 {
                return false;
            }
            scope = here.parent;
        }
    }

    fn bipolar_model<'a>(&self, scope: usize, pos: &[&'a str]) -> Option<&'a str> {
        // The leading group can leave the substrate and thermal node outside.
        let (first, rest) = pos.split_first()?;
        let leading = front::terminal_fields(first).count();
        let mut candidate = None;
        for (pins, &name) in (leading..=5).zip(rest) {
            if pins < 3 {
                continue;
            }
            if self.known(scope, name, false) {
                return Some(name);
            }
            // Keep a trailing numeric area or OFF out of the diagnostic.
            if candidate.is_none()
                || (!name.eq_ignore_ascii_case("off") && crate::expr::scalar(name).is_err())
            {
                candidate = Some(name);
            }
        }
        candidate
    }

    fn passive_model<'a>(
        &self,
        scope: usize,
        kind: u8,
        values: &[&'a str],
        assignments: &[&str],
    ) -> Option<&'a str> {
        // With a single positional value, geometry or a named nominal
        // selects the model form even if a parameter shares its name.
        let model_only = front::parameters::assignment_keys(assignments).any(|(_, key)| {
            matches!(
                key.to_ascii_lowercase().as_str(),
                "l" | "w" | "scale" | "r" | "c" | "cap"
            )
        });
        let candidate = |value: &str| {
            let name = value.to_ascii_lowercase();
            name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
                && name
                    .chars()
                    .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '.'))
                && !matches!(name.as_str(), "pi" | "temper" | "time" | "table")
                && !self.visible(scope, |s| s.parameters.contains(&name))
        };
        match values {
            [name] if model_only || candidate(name) => Some(name),
            // Both allow a nominal before the model. C also accepts it after.
            [first, second]
                if kind == b'c'
                    && (self.known(scope, first, false)
                        || (!self.known(scope, second, false) && candidate(first))) =>
            {
                Some(first)
            }
            [_, name] if candidate(name) => Some(name),
            _ => None,
        }
    }

    pub fn check(&self, index: usize, card: &Card, ltspice: bool) -> Result<()> {
        let (cmd, args) = split(&card.line.text);
        let scope = self.scope_at[index];
        if !card.spice {
            return crate::spectre::check_master(&card.line.text, |name| {
                self.known(scope, name, true)
            });
        }
        let cmd = cmd.to_ascii_lowercase();
        let Some(&kind) = cmd.as_bytes().first() else {
            return Ok(());
        };
        let scoped = scope != 0 || self.guarded[index];
        match kind {
            b'r' | b'c' if ltspice || scoped => {}
            b'l' if ltspice => {}
            b'd' | b'm' | b'n' | b'j' | b'q' | b's' | b'w' | b'o' | b'x' => {}
            b'b' | b'c' | b'e' | b'f' | b'g' | b'h' | b'i' | b'k' | b'l' | b'p' | b'r' | b't'
            | b'v' | b'y' => return Ok(()),
            _ if !kind.is_ascii_alphabetic() => return Ok(()),
            _ => return Err(format!("unsupported element {cmd}").into()),
        }
        let fields = front::tokens(args)?;
        let (pos, assignments) = front::parameters::split_assignments(&fields);
        let pos = match pos {
            [rest @ .., last] if last.eq_ignore_ascii_case("params:") => rest,
            _ => pos,
        };
        let pins = if pos.first().is_some_and(|s| s.starts_with('(')) {
            1
        } else {
            2
        };
        if ltspice && matches!(kind, b'r' | b'c' | b'l') {
            let key = match kind {
                b'r' => "R",
                b'c' => "Q",
                _ => "flux",
            };
            front::visit_assignments(assignments, |name, rhs| {
                if name.eq_ignore_ascii_case(key) {
                    ltspice_law(key, &rhs.join(" "))?;
                }
                Ok(())
            })?;
        }
        let model = match kind {
            b'r' | b'c' if scoped => pos
                .get(pins..)
                .and_then(|values| self.passive_model(scope, kind, values, assignments)),
            b'r' | b'c' | b'l' => None,
            b'd' if pos.len() == pins + 2
                && pos[pins..].iter().all(|v| crate::expr::scalar(v).is_ok()) =>
            {
                None
            }
            b'd' => pos.get(pins).copied(),
            b'j' => pos.get(if pins == 1 { 1 } else { 3 }).copied(),
            b's' => pos.get(if pins == 1 { 1 } else { 4 }).copied(),
            b'w' => fields
                .windows(3)
                .find_map(|w| {
                    (w[0].eq_ignore_ascii_case("rlgcmodel") && w[1] == "=")
                        .then_some(w[2].trim_matches(['\'', '"']))
                })
                .or_else(|| pos.get(pins + 1).copied()),
            b'q' => self.bipolar_model(scope, pos),
            _ => pos.last().copied(),
        };
        if let Some(name) = model {
            if !self.known(scope, name, kind == b'x') {
                let what = if kind == b'x' {
                    "subcircuit or model"
                } else {
                    "model"
                };
                return Err(format!("unknown {what} {name} in {cmd}").into());
            }
        }
        Ok(())
    }
}

#[test]
fn ground_alias_matches_whole_names_in_pins_and_values() -> Result<()> {
    for (card, expected) in [
        (
            "b1 (p gnd) bsource i=v(p,gnd)/1k",
            "b1 (p gnd_) bsource i=v(p,gnd_)/1k",
        ),
        (
            "b1 (p gnd) bsource i=v(p,gnd)>=0.5?1m:0",
            "b1 (p gnd_) bsource i=v(p,gnd_)>=0.5?1m:0",
        ),
        (
            "gnd (a b) cell (gnd=v(GND,gnd_)+v(agnd,x.gnd))",
            "gnd (a b) cell (gnd=v(gnd__,gnd_)+v(agnd,x.gnd))",
        ),
        ("nodeset p=gnd gnd=1", "nodeset p=gnd_ gnd_=1"),
    ] {
        let fields = front::grouped_fields(card, true)?;
        let (pos, args) = front::parameters::split_assignments(&fields);
        assert_eq!(
            Declarations::alias_ground(card, pos, args).as_deref(),
            Some(expected)
        );
    }
    Ok(())
}

// Run before binding: the ordinary SPICE parser loses unary plus signs
// and accepts a second time interval as a start time and a maximum step.
pub(crate) fn check_dialect(dialect: &str, text: &str) -> Result<Option<&'static str>> {
    let mut warning = None;
    let (cmd, args) = split(text);
    let cmd = cards::lowercase(cmd);
    match (dialect, cmd.as_ref()) {
        ("ltspice", _) if cmd.starts_with(['v', 'i']) && args.contains('+') => {
            let (_, rhs) = front::source_prefix(args)?;
            let fields = front::table_fields(rhs)?;
            if let Some(i) = fields.iter().position(|s| s.eq_ignore_ascii_case("pwl")) {
                let points = fields[i + 1..].iter().filter(|s| !matches!(**s, "(" | ")"));
                for time in points.step_by(2) {
                    if ["ac", "dc", "td", "r", "file"]
                        .iter()
                        .any(|k| time.eq_ignore_ascii_case(k))
                    {
                        break;
                    }
                    if time.starts_with('+') {
                        return Err(crate::spectre::pwl::RELATIVE_TIME.into());
                    }
                }
            }
        }
        ("ltspice", _)
            if args.contains(['!', '('])
                && (cmd.starts_with(['b', 'e', 'g', 'r', 'c', 'l']) || cmd == ".func") =>
        {
            let law = if cmd == ".func" {
                args.split_once(')').map_or("", |(_, body)| body)
            } else {
                front::source_prefix(args)?.1
            };
            if front::function_sites(law).any(|(name, _)| name.eq_ignore_ascii_case("pwr")) {
                return Err(
                    "LTspice pwr(x,y) uses an absolute base. Write abs(x)**y in a device law"
                        .into(),
                );
            }
            for (i, _) in law.match_indices('!') {
                let after = law[i + 1..].trim_start();
                // Exclude inequality and names such as V(vdd!).
                if after.starts_with('=')
                    || law[..i]
                        .trim_end()
                        .ends_with(|c: char| c.is_alphanumeric() || c == '_')
                {
                    continue;
                }
                if let Some(group) = after.strip_prefix('(') {
                    let (args, _) = front::function_arguments("!", group)?;
                    if let [arg] = args.as_slice() {
                        if unambiguous_condition(arg)? {
                            continue;
                        }
                    }
                }
                return Err(
                    "LTspice ! tests a threshold of 0.5. Write !(x > 0.5) explicitly".into(),
                );
            }
        }
        ("hspice", ".param" | ".params" | ".func") => {
            const POW: &str = "HSPICE pow(x,y) truncates the exponent. Write x**int(y) explicitly";
            const PWR: &str =
                "HSPICE pwr(x,y) preserves the sign. Zams uses abs(x)**y in parameters";
            let mut errors = BTreeSet::new();
            for (name, rest) in front::function_sites(args) {
                let power = name.eq_ignore_ascii_case("pow");
                if !power && !name.eq_ignore_ascii_case("pwr") {
                    continue;
                }
                let (operands, _) = front::function_arguments(name, rest)?;
                if let [x, y] = operands.as_slice() {
                    let (operand, message) = if power { (y, POW) } else { (x, PWR) };
                    match crate::expr::scalar(operand) {
                        Ok(v) if (power && v.fract() != 0.) || (!power && v < 0.) => {
                            errors.insert(message);
                        }
                        // PDK cells can be unused or bind a safe value only
                        // at instantiation. Keep the strict check in compat.
                        Err(_) => warning = Some(message),
                        _ => {}
                    }
                }
            }
            if !errors.is_empty() {
                return Err(errors.into_iter().collect::<Vec<_>>().join(". ").into());
            }
        }
        ("hspice", ".tran") => {
            if let [_, first, step, last, ..] = front::comma_fields(args)?.as_slice() {
                let option = |s: &str| {
                    ["sweep", "uic", "startup", "="]
                        .iter()
                        .any(|k| s.eq_ignore_ascii_case(k))
                };
                match (
                    crate::expr::scalar(first),
                    crate::expr::scalar(step),
                    crate::expr::scalar(last),
                ) {
                    (Ok(t1), Ok(dt), Ok(t2)) if dt > 0. && t2 > t1 => {
                        return Err("HSPICE .tran with multiple step/stop intervals is unsupported. Use one interval".into());
                    }
                    (Ok(_), Ok(_), Ok(_)) | (_, Ok(0.), _) => {}
                    _ if !option(step) && !option(last) => {
                        warning = Some("HSPICE .tran may specify multiple intervals. Zams reads the third and fourth values as TSTART and TMAX");
                    }
                    _ => {}
                }
            }
        }
        _ => {}
    }
    Ok(warning)
}

pub(super) fn ltspice_expressions(cmd: &str, mut args: &str) -> Result<()> {
    match cmd {
        ".func" => {
            let (_, body) = args.split_once(')').ok_or("missing ')' in .func")?;
            return ltspice_law(cmd, body);
        }
        ".param" | ".params" => return ltspice_law(cmd, args),
        _ if cmd.starts_with('b') => {
            return ltspice_law("B-source", crate::cards::positional_pair(args).2)
        }
        _ if cmd.starts_with(['e', 'g']) => {
            if let Some(rhs) = crate::devices::eg_value(crate::cards::positional_pair(args).2) {
                return ltspice_law(cmd, rhs);
            }
        }
        _ => {}
    }
    // Check each braced value independently, leaving names and filenames alone.
    while let Some(start) = args.find(['{', '"']) {
        args = &args[start..];
        let Some(end) = front::group_end(args) else {
            break;
        };
        if args.starts_with('{') {
            ltspice_law(cmd, &args[..end])?;
        }
        args = &args[end..];
    }
    Ok(())
}

fn ltspice_law(context: &str, law: &str) -> Result<()> {
    if law.contains('^') {
        return Err(
            format!("LTspice {context} ^ means Boolean XOR, Zams interprets it as power").into(),
        );
    }
    // Inspect each predicate before expansion. The branches may themselves
    // call user-defined functions that the scalar parser cannot bind yet.
    for (name, rest) in front::function_sites(law) {
        if !name.eq_ignore_ascii_case("if") {
            continue;
        }
        let (args, _) = front::function_arguments(name, rest)?;
        let [condition, _, _] = args.as_slice() else {
            return Err("expected if(condition,yes,no)".into());
        };
        if !unambiguous_condition(condition)? {
            return Err(format!("LTspice {context} if(x,a,b) tests x > 0.5, Zams tests x != 0. Use an explicit comparison").into());
        }
    }
    Ok(())
}

// A call is an opaque operand until .func expansion. Keep its name and
// skip its arguments so the parser can still recognize e.g. f(x) > 0.5.
// The outer scan checks nested if calls independently.
fn unambiguous_condition(mut condition: &str) -> Result<bool> {
    let mut expression = String::new();
    while let Some((name, args)) =
        front::function_sites(condition).find(|(name, _)| !name.is_empty())
    {
        let open = condition.len() - args.len() - 1;
        expression.push_str(&condition[..open]);
        condition = front::function_arguments(name, args)?.1;
    }
    expression.push_str(condition);
    Ok(match Expr::parse(&expression)? {
        Expr::Op(op, ..) => crate::expr::is_comparison(&op),
        Expr::Number(x) => x == 0. || x > 0.5,
        _ => false,
    })
}

// A plot prefix qualifies the vector, while dots within v(...) name hierarchy.
fn unqualify(key: &str) -> &str {
    if let Some((plot, vector)) = key.split_once('.') {
        let kind = plot.trim_end_matches(|c: char| c.is_ascii_digit());
        if plot == "const"
            || (kind != plot && matches!(Directive::parse(kind), Directive::Execute(_)))
        {
            return vector;
        }
    }
    key
}

fn scattering_vector(key: &str, ports: usize) -> bool {
    let Some((row, column)) = key.strip_prefix("s_").and_then(|s| s.split_once('_')) else {
        return false;
    };
    [row, column].iter().all(|index| {
        !index.starts_with(['0', '+']) && index.parse::<usize>().is_ok_and(|n| n <= ports)
    })
}

// Scalar component values use the device label itself in a sensitivity
// plot. A source contributes a named parameter such as v1.dc instead.
fn sensitivity_vector(deck: &LoadedDeck, key: &str) -> bool {
    use crate::devices::Extra;
    if let Some(source) = key.strip_suffix(".dc") {
        return deck
            .independent_sources()
            .any(|(name, _, _)| deck.display_name(name).eq_ignore_ascii_case(source));
    }
    deck.elements()
        .iter()
        .filter(|e| matches!(e.kind, 'r' | 'c' | 'l' | 'e' | 'g' | 'f' | 'h'))
        .map(|e| &e.name)
        .chain(deck.extra.iter().filter_map(|(e, _)| match e {
            Extra::Linear { name, .. } | Extra::Mutual(name, ..) => Some(name),
            _ => None,
        }))
        .any(|name| crate::analysis::sens::parameter_label(deck, name).eq_ignore_ascii_case(key))
}

fn check_vector(
    key: &str,
    bindings: &BTreeSet<String>,
    signals: &BTreeSet<String>,
    deck: &LoadedDeck,
    circuit: &Circuit,
    batch: &[Analysis],
) -> Result<()> {
    if key.contains('@') {
        crate::analysis::op::Signals::bind(deck, circuit, &[], &[key])?;
        return Ok(());
    }
    // Mixed batches bind one circuit per analysis. A program can refer to
    // plots from any of them, including a later transient after an op.
    let scheduled = |kind| batch.contains(&kind);
    let builtin = match key {
        "pi" | "j" | "v(0)" | "v(gnd)" => true,
        "time" => deck.tran.is_some() || scheduled(Analysis::Tran),
        "frequency" => {
            deck.ac.is_some()
                || deck.noise.is_some()
                || deck.rf.sweep.is_some()
                || scheduled(Analysis::Ac)
                || scheduled(Analysis::Noise)
                || scheduled(Analysis::Sp)
        }
        "v-sweep" | "i-sweep" | "temp-sweep" | "temp" => {
            deck.dc.is_some() || deck.dc_list.is_some() || scheduled(Analysis::Dc)
        }
        "res-sweep" => {
            use crate::wave::raw;
            deck.dc_list
                .as_ref()
                .map(|dc| &dc.source)
                .or_else(|| deck.dc.as_ref().map(|dc| &dc.source))
                .map_or_else(
                    || scheduled(Analysis::Dc),
                    |source| matches!(raw::dc_axis(deck, source), Ok(raw::Sweep::Resistance)),
                )
        }
        "outer_value" => deck.dc2.is_some(),
        "gain" | "rin" | "rout" => deck.tf.is_some() || scheduled(Analysis::Tf),
        "onoise_spectrum" | "inoise_spectrum" | "onoise_total" | "inoise_total" => {
            deck.noise.is_some() || scheduled(Analysis::Noise)
        }
        _ => {
            ((deck.rf.sweep.is_some() || scheduled(Analysis::Sp))
                && scattering_vector(key, deck.rf.analyzed_ports().len()))
                || ((deck.sens.is_some() || scheduled(Analysis::Sens))
                    && sensitivity_vector(deck, key))
        }
    };
    if builtin
        || bindings.contains(key)
        || deck.parameters.contains_key(key)
        || deck.measures.iter().any(|m| m.name == key)
        || crate::batch_plan::saved_vector(key, |name| signals.get(name)).is_some()
    {
        return Ok(());
    }
    Err(format!("unknown vector {key}").into())
}
