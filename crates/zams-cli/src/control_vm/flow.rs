//! Pair delimiters once, before running any analysis. Loop frames track
//! iteration, while foreach assigns global script variables.
use super::*;

pub(super) struct Flow {
    // Implicit deck analyses run after circuit edits, before plot consumers.
    pub setup_end: usize,
    target: Vec<usize>,
    stack: Vec<Frame>,
}
struct Frame {
    start: usize,
    name: String,
    values: std::vec::IntoIter<String>,
}

impl Frame {
    fn new(start: usize, args: &str, vm: &mut State) -> Result<Self> {
        let (name, list) = cards::split(args);
        let (list, _) = vm.shared_value("foreach list", |vm| vm.expand_fields(list, true))?;
        let values = crate::front::comma_fields(&list)?
            .into_iter()
            .map(|word| unquote_word(word).to_owned())
            .collect::<Vec<_>>()
            .into_iter();
        if values.len() == 0 {
            return Err("foreach requires values".into());
        }
        Ok(Self {
            start,
            name: name.to_ascii_lowercase(),
            values,
        })
    }
}

impl Flow {
    pub fn compile(program: &[(SourceLine, String)]) -> Result<Self> {
        let mut target = vec![0; program.len()];
        let mut open = Vec::new();
        let mut setup_end = 0;
        let mut edited = false;
        let mut plot_used = false;
        for (i, (site, text)) in program.iter().enumerate() {
            let (cmd, args) = cards::split(text);
            let invalid = || format!("{site}: unexpected .control {text}");
            match cmd.to_ascii_lowercase().as_str() {
                "if" | "while" | "dowhile" | "foreach" => {
                    open.push((i, cmd.eq_ignore_ascii_case("if")))
                }
                "else" => {
                    let (start, true) = open.pop().ok_or_else(invalid)? else {
                        return Err(invalid().into());
                    };
                    if !args.is_empty() {
                        return Err(invalid().into());
                    }
                    target[start] = i;
                    open.push((i, false))
                }
                "end" => {
                    let (start, _) = open.pop().ok_or_else(invalid)?;
                    if !args.is_empty() {
                        return Err(invalid().into());
                    }
                    target[start] = i;
                    target[i] = start;
                }
                // A leading save configures an implicit solve, but a later
                // save must not move that solve past its first consumer.
                "print" | "write" | "wrdata" | "meas" | "measure" | "setplot" => plot_used = true,
                "save" if !plot_used => edited = true,
                "alter" | "alterparam" | "altermod" | "reset" | "option" | "options" => {
                    edited = true
                }
                "set" | "unset"
                    if args
                        .split([' ', '\t', '=', ','])
                        .any(|s| s.eq_ignore_ascii_case("temp")) =>
                {
                    edited = true
                }
                _ => {}
            }
            // Never insert the implicit solve inside a branch or loop.
            if edited && open.is_empty() {
                setup_end = i + 1;
                edited = false;
            }
        }
        if let Some((i, _)) = open.pop() {
            return Err(format!("{}: missing end for {}", program[i].0, program[i].1).into());
        }
        Ok(Self {
            setup_end,
            target,
            stack: vec![],
        })
    }

    // Device reads need a live bias solution. Use the paired loop bounds
    // even when the solve precedes the foreach that consumes its plot.
    pub fn bind_devices(&self, program: &[(SourceLine, String)], vm: &mut State) -> Result<()> {
        let mut loops = Vec::new();
        let mut budget = Budget::default();
        for (pc, (origin, text)) in program.iter().enumerate() {
            let (cmd, args) = cards::split(text);
            let reads = match cards::lowercase(cmd).as_ref() {
                "foreach" => {
                    let (name, list) = cards::split(args);
                    loops.push((self.target[pc], name, list));
                    continue;
                }
                "end" if loops.last().is_some_and(|&(end, ..)| end == pc) => {
                    loops.pop();
                    continue;
                }
                "print" | "let" | "wrdata" | "write" | "meas" | "measure" | "if" | "while"
                | "dowhile" => args,
                // An edit target such as @{$n}[w] is not a device read.
                "alter" | "altermod" | "alterparam" => split_alter(args).1,
                _ => continue,
            };
            for part in reads.split('@').skip(1) {
                if let Some((device, _)) = part.split_once(']') {
                    if device.contains('[') && !device.contains(char::is_whitespace) {
                        let label = format!("@{}]", device.to_ascii_lowercase());
                        vm.bind_device(label, &loops, &mut budget)
                            .map_err(|e| format!("{origin}: .control {text}: {e}"))?;
                    }
                }
            }
        }
        Ok(())
    }

    // Check both arms of data-dependent branches. Literal predicates
    // are known before solving, so do not bind analyses in the other arm.
    pub fn select(control: &mut cards::ControlState) -> Result<BTreeSet<cards::IncludeSite>> {
        let program = &mut control.program;
        let flow = Self::compile(program)?;
        let mut skipped = vec![false; program.len()];
        let mut pc = 0;
        while let Some((_, text)) = program.get(pc) {
            let (cmd, args) = cards::split(text);
            if cmd.eq_ignore_ascii_case("if") || cmd.eq_ignore_ascii_case("while") {
                if let Ok(value) = crate::expr::scalar(args) {
                    let target = flow.target[pc];
                    if value == 0. {
                        skipped[pc + 1..target].fill(true);
                        pc = target;
                    } else if cards::split(&program[target].1)
                        .0
                        .eq_ignore_ascii_case("else")
                    {
                        skipped[target + 1..flow.target[target]].fill(true);
                    }
                }
            }
            pc += 1;
        }
        let mut index = 0;
        let mut kept = 0;
        let mut starts = control.alter_starts.iter_mut().peekable();
        let mut sites = BTreeSet::new();
        program.retain(|(origin, _)| {
            while let Some(at) = starts.next_if(|at| **at == index) {
                *at = kept;
            }
            let skip = skipped[index];
            index += 1;
            kept += usize::from(!skip);
            if skip {
                sites.insert((origin.file.clone(), origin.line));
            }
            !skip
        });
        for at in starts {
            *at = kept;
        }
        Ok(sites)
    }

    // Compat binds the flat analysis cards before walking the dispatch
    // table. Expand only those cards, using one representative binding per
    // foreach. Never run a loop, solve a plot or process an output command.
    pub fn bind_analyses(cards: &mut Cards) -> Result<()> {
        let mut analyses = BTreeMap::new();
        for line in &mut cards.lines {
            if line.text.contains('$')
                && matches!(Directive::line(&line.text), Directive::Execute(_))
            {
                if let Some(key) = site(line) {
                    analyses.insert(key, line);
                }
            }
        }
        if analyses.is_empty() {
            return Ok(());
        }
        let program = &cards.control.program;
        Self::compile(program)?;
        let mut vm = State::new(false, program);
        for (pc, (origin, text)) in program.iter().enumerate() {
            let (cmd, args) = cards::split(text);
            let located = |e: Box<dyn std::error::Error>| format!("{origin}: .control {text}: {e}");
            match cards::lowercase(cmd).as_ref() {
                "foreach" => {
                    // Visit the final iteration so assignments in its body
                    // (including nested loops) survive the end of the loop.
                    let mut frame = Frame::new(pc, args, &mut vm).map_err(located)?;
                    vm.strings
                        .insert(frame.name, frame.values.next_back().unwrap());
                }
                // Plot-dependent expressions can be unknown in the dry run.
                // Require a value only when expanding an analysis that uses it.
                "let" => {
                    let _ = vm.let_binding(args);
                }
                "set" => {
                    let _ = vm.expand(args).and_then(|s| vm.set(origin, &s));
                }
                "unset" | "unlet" => {
                    for key in args.split_whitespace().map(str::to_ascii_lowercase) {
                        if cmd.eq_ignore_ascii_case("unset") {
                            vm.strings.remove(&key);
                        } else {
                            vm.plots.get_mut(&vm.current).unwrap().vars.remove(&key);
                        }
                    }
                }
                _ => {
                    if let Some(line) = analyses.remove(&(origin.file.clone(), origin.line)) {
                        line.text = vm.expand(&line.text).map_err(located)?;
                        if analyses.is_empty() {
                            break;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    pub fn next(
        &mut self,
        pc: usize,
        program: &[(SourceLine, String)],
        vm: &mut State,
    ) -> Result<Option<usize>> {
        let (cmd, args) = cards::split(&program[pc].1);
        let target = self.target[pc];
        Ok(Some(match cmd.to_ascii_lowercase().as_str() {
            "if" | "while" => {
                if vm.condition(args)? {
                    pc + 1
                } else {
                    target + 1
                }
            }
            "else" => target + 1,
            "dowhile" => pc + 1,
            "foreach" => {
                let mut frame = Frame::new(pc, args, vm)?;
                vm.strings
                    .insert(frame.name.clone(), frame.values.next().unwrap());
                self.stack.push(frame);
                pc + 1
            }
            "end" => {
                let (start, expr) = cards::split(&program[target].1);
                match start.to_ascii_lowercase().as_str() {
                    "while" => target,
                    "dowhile" if vm.condition(expr)? => target + 1,
                    "foreach" => {
                        let frame = self.stack.last_mut().ok_or("missing foreach frame")?;
                        if let Some(value) = frame.values.next() {
                            vm.strings.insert(frame.name.clone(), value);
                            frame.start + 1
                        } else {
                            self.stack.pop();
                            pc + 1
                        }
                    }
                    _ => pc + 1,
                }
            }
            _ => return Ok(None),
        }))
    }
}

#[derive(Clone)]
struct Edit {
    param: String,
    value: f64,
    command: String,
}

#[derive(Clone, Default)]
pub(crate) struct DeviceEdits(Vec<Edit>);

// L is an inductance on an inductor but a length on a resistor or capacitor.
fn value_field(name: &str, param: &str) -> bool {
    matches!(param, "" | "dc")
        || matches!(
            (name.as_bytes().first(), param),
            (Some(b'r'), "resistance" | "r")
                | (Some(b'c'), "capacitance" | "c")
                | (Some(b'l'), "inductance" | "l")
        )
}

impl DeviceEdits {
    pub(crate) fn value_override(&self, name: &str) -> Option<f64> {
        self.0
            .iter()
            .rev()
            .find(|edit| value_field(name, &edit.param))
            .map(|edit| edit.value)
    }

    fn push(&mut self, edit: Edit) {
        // A loop may update one field thousands of times. Keep the latest
        // occurrence of each spelling, in execution order across aliases.
        self.0.retain(|prior| prior.param != edit.param);
        self.0.push(edit);
    }

    pub(crate) fn spectre_value(&self, field: &str) -> Result<f64> {
        for edit in &self.0 {
            if !edit.param.is_empty()
                && edit.param != field
                && !matches!(
                    (field, edit.param.as_str()),
                    ("r", "resistance") | ("c", "capacitance") | ("l", "inductance")
                )
            {
                return Err(format!("{}: expected Spectre parameter {field}", edit.command).into());
            }
        }
        Ok(self.0.last().unwrap().value)
    }

    pub(crate) fn missing(&self, name: &str) -> String {
        format!("{}: unknown alter target {name}", self.0[0].command)
    }

    pub(crate) fn apply_model(&self, line: &SpiceLine) -> Result<SpiceLine> {
        self.apply(line, |card, param, value| {
            if param.is_empty() {
                return Err("missing alter parameter".into());
            }
            crate::front::replace_model_value(card, param, &value.to_string())
        })
    }

    pub(crate) fn apply_device(
        &self,
        line: &SpiceLine,
        passive_model: impl Fn(&str, &str) -> bool,
        bjt_area: impl Fn(&str, &str) -> bool,
    ) -> Result<SpiceLine> {
        self.apply(line, |card, param, value| {
            replace(card, param, value, &passive_model, &bjt_area)
        })
    }

    fn apply(
        &self,
        line: &SpiceLine,
        replace: impl Fn(&str, &str, f64) -> Result<String>,
    ) -> Result<SpiceLine> {
        let mut line = line.clone();
        for edit in &self.0 {
            line.text = replace(&line.text, &edit.param, edit.value)
                .map_err(|e| format!("{}: {e}", edit.command))?;
        }
        Ok(line)
    }
}

// ngspice adds the leaf device letter to a flattened instance path.
// Require it to agree with the leaf before accepting the alias.
pub(crate) fn alter_path(name: &str) -> &str {
    if let Some((kind, path)) = name.split_once('.') {
        if kind.len() == 1
            && path.starts_with('x')
            && path
                .rsplit_once('.')
                .is_some_and(|(_, leaf)| leaf.starts_with(kind))
        {
            return path;
        }
    }
    name
}

#[derive(Default)]
pub(super) struct Edits {
    params: BTreeMap<String, cards::ParameterOverride>,
    pending: BTreeMap<String, cards::ParameterOverride>,
    devices: BTreeMap<String, DeviceEdits>,
    models: BTreeMap<String, DeviceEdits>,
}
impl Edits {
    pub fn reset(&mut self) {
        self.params.append(&mut self.pending);
        self.devices.clear();
        self.models.clear();
    }
    // A named field can be rejected later by the device parser. Retain the
    // physical card diagnostic and identify the commands that changed it.
    pub fn input_error(&self, error: impl std::fmt::Display) -> String {
        let mut message = error.to_string();
        if !message.contains(".control alter") {
            for edits in self.devices.values().chain(self.models.values()) {
                for edit in &edits.0 {
                    message.push_str("\n  active edit: ");
                    message.push_str(&edit.command);
                }
            }
        }
        message
    }

    pub fn apply(&self, cards: &mut Cards) -> Result<()> {
        if !self.params.is_empty() {
            if let Some(edit) = self.params.get("temp") {
                if !cards.declares_temp_parameter() {
                    return Err(crate::front::located(
                        &edit.card,
                        "alterparam temp requires a top-level .param temp declaration",
                    )
                    .into());
                }
            }
            cards.sets.retain(|p| !self.params.contains_key(&p.name));
            cards.pending_overrides = Some(Box::new(crate::deck::Overrides {
                sets: self.params.values().cloned().collect(),
                temp: None,
            }));
            cards.finish_overrides()?;
        }
        cards.device_edits.clone_from(&self.devices);
        if !cards.spectre.is_empty() && !self.models.is_empty() {
            return Err("altermod cannot change a preselected Spectre model".into());
        }
        cards.model_edits.clone_from(&self.models);
        Ok(())
    }
}

#[test]
fn issue_1462_alter_edits_only_top_level_source_clauses() -> Result<()> {
    for (source, target, expected) in [
        ("PWL file=ac AC=1 45", "ac", "PWL file = ac AC 3 45"),
        ("PWL file=w.txt AC", "ac", "PWL file = w.txt AC 3"),
        ("PWL file=w.txt", "ac", "PWL file = w.txt ac 3"),
        ("SIN(0 1 1k) Rser=1 DC 0.2", "", "SIN(0 1 1k) Rser = 1 DC 3"),
        ("AC SIN(0 1 1k) Rser=1", "ac", "AC 3 SIN(0 1 1k) Rser = 1"),
        ("AC portnum 1 z0 50", "ac", "AC 3 portnum 1 z0 50"),
        ("AC distof1 2", "ac", "AC 3 distof1 2"),
    ] {
        let card = format!("V1 x 0 {source}");
        assert_eq!(
            replace(&card, target, 3., |_, _| false, |_, _| false)?,
            format!("V1 x 0 {expected}")
        );
    }
    Ok(())
}

fn positional_area(
    kind: &str,
    fields: &[&str],
    bjt_area: impl Fn(&str, &str) -> bool,
) -> Option<usize> {
    let (pos, _) = crate::front::parameters::split_assignments(fields);
    let pos = match pos {
        [rest @ .., flag] if flag.eq_ignore_ascii_case("off") => rest,
        _ => pos,
    };
    match (kind.as_bytes().first()?, pos) {
        (b'd' | b'j' | b'q', [pins, _, _]) if pins.starts_with('(') => Some(2),
        (b'd', [_, _, _, _]) => Some(3),
        (b'j', [_, _, _, _, _]) => Some(4),
        // Five Q operands can end in either substrate + model or model +
        // area. Use the same scoped lookup as terminal binding.
        (b'q', [_, _, _, model, area]) if bjt_area(model, area) => Some(4),
        (b'q', [_, _, _, _, _, _]) => Some(5),
        _ => None,
    }
}

fn replace(
    card: &str,
    param: &str,
    value: f64,
    passive_model: impl Fn(&str, &str) -> bool,
    bjt_area: impl Fn(&str, &str) -> bool,
) -> Result<String> {
    let number = value.to_string();
    let (name, tail) = cards::split(card);
    let kind = name.to_ascii_lowercase();
    if kind.starts_with('e') && matches!(param, "" | "gain") {
        return crate::devices::replace_e_gain(name, tail, &number);
    }
    if kind.starts_with('v') && param == "z0" {
        let (source, mut options) = crate::front::split_voltage_port(name, tail)?;
        // Walk key [=] value pairs so an operand named z0 stays an operand.
        let mut i = 0;
        while i < options.len() {
            let key = options[i];
            i += 1 + usize::from(options.get(i + 1) == Some(&"="));
            if key.eq_ignore_ascii_case(param) {
                *options.get_mut(i).ok_or("missing port impedance")? = &number;
                return Ok(format!("{name} {source} {}", options.join(" ")));
            }
            i += 1;
        }
        return Ok(format!("{card} z0={number}"));
    }
    if kind.starts_with(['v', 'i']) && matches!(param, "" | "dc" | "ac") {
        let (source, port) = crate::front::split_voltage_port(name, tail)?;
        let ([p, n], rhs) = crate::front::source_prefix(source)?;
        let mut tokens = crate::front::comma_fields(rhs)?;
        // AC and DC may be in either order. Preserve AC phase, waveform
        // arguments (including "PULSE (...)") and trailing source modifiers.
        let clause = if param == "ac" { "ac" } else { "dc" };
        // Options can precede either clause. An assignment value such as
        // the filename in FILE=ac is not a clause keyword.
        let position = |tokens: &[&str], key: &str| {
            (0..tokens.len())
                .find(|&i| tokens[i].eq_ignore_ascii_case(key) && (i == 0 || tokens[i - 1] != "="))
        };
        for key in ["ac", "dc"] {
            if let Some(i) = position(&tokens, key) {
                if tokens.get(i + 1) == Some(&"=") {
                    tokens.remove(i + 1);
                }
            }
        }
        let starts_clause = |i: usize| {
            let Some(word) = tokens.get(i) else {
                return true;
            };
            let name = word.split('(').next().unwrap();
            tokens.get(i + 1) == Some(&"=")
                || crate::front::positional_waveform(&tokens, i)
                || crate::front::voltage_port_option(word)
                || ["ac", "dc", "trnoise", "trrandom", "distof1", "distof2"]
                    .iter()
                    .any(|key| name.eq_ignore_ascii_case(key))
        };
        if let Some(i) = position(&tokens, clause) {
            // A bare AC implies unity. The next field can already belong
            // to the bias, transient waveform or instance options.
            if clause == "ac" && starts_clause(i + 1) {
                tokens.insert(i + 1, &number);
            } else {
                *tokens.get_mut(i + 1).ok_or("missing source value")? = &number;
            }
        } else if clause == "ac" {
            // FILE= belongs to PWL. Insert only before a separate option.
            let end = crate::front::parameters::assignment_keys(&tokens)
                .find(|(_, key)| !key.eq_ignore_ascii_case("file"))
                .map_or(tokens.len(), |(i, _)| i);
            tokens.splice(end..end, ["ac", &number]);
        } else if starts_clause(0) {
            tokens.splice(0..0, ["dc", &number]);
        } else {
            tokens[0] = &number;
        }
        tokens.extend(port);
        return Ok(format!("{name} {p} {n} {}", tokens.join(" ")));
    }
    if value_field(&kind, param) {
        use crate::front::parameters::{split_assignments, unique_assignment};
        let keys: &[&str] = match kind.as_bytes().first() {
            Some(b'r') => &["r"],
            Some(b'c') => &["c", "cap", "q"],
            Some(b'l') => &["l", "flux"],
            _ => return Err(format!("unsupported alter target {name}").into()),
        };
        let mut fields = crate::front::comma_fields(tail)?;
        let pins = if tail.starts_with('(') { 1 } else { 2 };
        let args = fields.get(pins..).ok_or("missing passive terminals")?;
        // A named value can follow modifiers such as m= or ic=. Replace
        // its entire expression without touching the adjacent assignments.
        let value = match unique_assignment(args, keys, || format!("duplicate value on {name}"))? {
            Some(range) => {
                let key = args[range.start];
                if key.eq_ignore_ascii_case("q") || key.eq_ignore_ascii_case("flux") {
                    return Err(format!(
                        "cannot alter {name} with a {key}= law directly, use alterparam and reset"
                    )
                    .into());
                }
                if range.start + 2 == range.end {
                    return Err(format!("missing element value on {name}").into());
                }
                range.start + 2..range.end
            }
            None => {
                let (pos, _) = split_assignments(args);
                let first = pos
                    .first()
                    .ok_or_else(|| format!("missing element value on {name}"))?;
                if !kind.starts_with('l') && passive_model(&kind[..1], first) {
                    // Insert after a lone model or replace its positional value.
                    1..pos.len()
                } else {
                    // A positional value can precede a model or a positional IC.
                    0..1
                }
            }
        };
        fields.splice(pins + value.start..pins + value.end, [number.as_str()]);
        return Ok(format!("{name} {}", fields.join(" ")));
    }
    if param.is_empty() {
        return Err("missing alter parameter".into());
    }
    let mut fields = crate::front::comma_fields(tail)?;
    let value = crate::front::parameters::assignment_keys(&fields)
        .find(|(_, key)| key.eq_ignore_ascii_case(param))
        .map(|(i, _)| i + 2)
        .or_else(|| match param {
            "area" => positional_area(&kind, &fields, bjt_area),
            _ => None,
        });
    if let Some(i) = value {
        *fields.get_mut(i).ok_or("missing parameter value")? = &number;
    } else {
        fields.extend([param, "=", &number]);
    }
    Ok(format!("{name} {}", fields.join(" ")))
}

pub(super) fn split_alter(args: &str) -> (&str, &str) {
    args.split_once('=').unwrap_or_else(|| cards::split(args))
}

pub(crate) fn alter_args(args: &str) -> Result<(&str, &str, &str)> {
    let (lhs, rhs) = split_alter(args);
    let (target, param) = cards::split(lhs.trim());
    // Only @device[param] reserves the last bracket pair. Earlier pairs
    // can index either the leaf device or a parent instance.
    let (target, param) = if let Some(device) = target.strip_prefix('@') {
        device
            .strip_suffix(']')
            .and_then(|s| s.rsplit_once('['))
            .filter(|(_, key)| !key.is_empty() && param.is_empty())
            .ok_or("invalid alter target")?
    } else {
        (target, param)
    };
    if target.is_empty()
        || target.starts_with('.')
        || !param
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || c == b'_')
    {
        return Err("invalid alter target".into());
    }
    Ok((target, param, rhs))
}

impl State {
    fn bind_device(
        &mut self,
        label: String,
        loops: &[(usize, &str, &str)],
        budget: &mut Budget,
    ) -> Result<()> {
        if !label.contains('$') {
            self.devices.insert(label);
            return Ok(());
        }
        // Only vary names used by this probe. Repeated references share
        // one value and an inner loop shadows the outer binding.
        let mut bindings = BTreeMap::new();
        let mut count = 1usize;
        for tail in label.split('$').skip(1) {
            let name = substitution_name(tail, false);
            if bindings.contains_key(name) {
                continue;
            }
            let Some((_, _, list)) = loops
                .iter()
                .rev()
                .find(|(_, key, _)| key.eq_ignore_ascii_case(name))
            else {
                // Leave runtime-only substitutions to the consumer. A
                // template is never a valid RAW observable.
                return Ok(());
            };
            let values = crate::front::tokens(list)?;
            count = count.saturating_mul(values.len());
            crate::limits::points("control device probes", count)?;
            bindings.insert(name, values);
        }
        // Reuse command expansion for both $name and {$name}. These
        // temporary bindings are discarded before the program runs.
        for mut i in 0..count {
            for (&name, values) in &bindings {
                self.strings
                    .insert(name.into(), values[i % values.len()].into());
                i /= values.len();
            }
            let probe = self.expand(&label)?;
            budget.reserve(0, 1, probe.len())?;
            if !probe.contains('$') {
                self.devices.insert(probe.to_ascii_lowercase());
            }
        }
        self.strings.clear();
        Ok(())
    }

    // A sweep shares its program counter and circuit edits. Compare the
    // actual decision (including substitutions) before committing either.
    // Keep the current plot's provenance without requiring identical
    // spellings for expressions that evaluate to the same decision.
    pub(super) fn shared_value<T: PartialEq, P>(
        &mut self,
        what: &str,
        evaluate: impl Fn(&Self) -> Result<(T, P)>,
    ) -> Result<(T, P)> {
        let (value, provenance) = evaluate(self)?;
        for mut plot in self.sweep_plots(&self.current) {
            if plot == self.current {
                continue;
            }
            std::mem::swap(&mut self.current, &mut plot);
            let other = evaluate(self);
            std::mem::swap(&mut self.current, &mut plot);
            if other?.0 != value {
                return Err(format!(
                    "{what} differs across .step or .alter plots {plot} and {}. Use setplot to select one run",
                    self.current
                ).into());
            }
        }
        Ok((value, provenance))
    }

    pub(super) fn shared_expansion(&mut self, what: &str, text: &str) -> Result<String> {
        if !text.contains('$') {
            return self.expand(text);
        }
        let (expanded, ()) = self.shared_value(what, |vm| Ok((vm.expand(text)?, ())))?;
        Ok(expanded)
    }

    fn condition(&mut self, expr: &str) -> Result<bool> {
        let (decision, _) = self.shared_value("condition", |vm| {
            let expanded = vm.expand(expr)?;
            Ok((vm.scalar(&expanded)? != 0., expanded))
        })?;
        Ok(decision)
    }

    pub fn alter(&mut self, origin: &SourceLine, cmd: &str, args: &str) -> Result<()> {
        let ((name, param, value), expanded) = self.shared_value(cmd, |vm| {
            let expanded = vm.expand(args)?;
            let (target, param, rhs) = alter_args(&expanded)?;
            let edit = (
                target.to_ascii_lowercase(),
                param.to_ascii_lowercase(),
                vm.scalar(rhs)?,
            );
            Ok((edit, expanded))
        })?;
        if cmd == "alterparam" {
            if !param.is_empty() {
                return Err("expected alterparam NAME=VALUE".into());
            }
            if name != "temp" && !crate::front::parameters::ordinary_parameter(&name) {
                return Err(format!("invalid alterparam parameter {name:?}").into());
            }
            // The VM already evaluated the scalar. Keep its origin and bind
            // it as a parameter on reset, independently of set temp.
            self.edits.pending.insert(
                name.clone(),
                cards::ParameterOverride {
                    card: SpiceLine {
                        text: format!(".param {name}={value}"),
                        source: Some(origin.clone()),
                    },
                    name,
                    initial: value,
                    fallback: false,
                },
            );
        } else {
            let edits = if cmd == "altermod" {
                self.edits.models.entry(name).or_default()
            } else {
                self.edits
                    .devices
                    .entry(alter_path(&name).to_owned())
                    .or_default()
            };
            edits.push(Edit {
                param,
                value,
                command: format!("{origin}: .control {cmd} {expanded}"),
            });
        }
        Ok(())
    }
}
