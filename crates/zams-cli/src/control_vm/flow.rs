//! Pair delimiters once, before running any analysis. Loop frames are local
//! to the program, including nested foreach bindings.
use super::*;

pub(super) struct Flow {
    target: Vec<usize>,
    stack: Vec<Frame>,
}
struct Frame {
    start: usize,
    name: String,
    values: std::vec::IntoIter<String>,
    previous: Option<String>,
}
impl Flow {
    pub fn compile(program: &[(SourceLine, String)]) -> Result<Self> {
        let mut target = vec![0; program.len()];
        let mut open = Vec::new();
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
                _ => {}
            }
        }
        if let Some((i, _)) = open.pop() {
            return Err(format!("{}: missing end for {}", program[i].0, program[i].1).into());
        }
        Ok(Self {
            target,
            stack: vec![],
        })
    }
    // Check both arms of data-dependent branches. Literal predicates
    // are known before solving, so do not bind analyses in the other arm.
    pub fn select(program: &mut Vec<(SourceLine, String)>) -> Result<BTreeSet<cards::IncludeSite>> {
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
        let mut sites = BTreeSet::new();
        program.retain(|(origin, _)| {
            let skip = skipped[index];
            index += 1;
            if skip {
                sites.insert((origin.file.clone(), origin.line));
            }
            !skip
        });
        Ok(sites)
    }

    pub fn next(
        &mut self,
        pc: usize,
        program: &[(SourceLine, String)],
        vm: &mut State,
    ) -> Result<Option<usize>> {
        let (cmd, args) = cards::split(&program[pc].1);
        let target = self.target[pc];
        let condition = |s: &str| -> Result<bool> { Ok(vm.scalar(&vm.expand(s)?)? != 0.) };
        Ok(Some(match cmd.to_ascii_lowercase().as_str() {
            "if" | "while" => {
                if condition(args)? {
                    pc + 1
                } else {
                    target + 1
                }
            }
            "else" => target + 1,
            "dowhile" => pc + 1,
            "foreach" => {
                let (name, list) = cards::split(args);
                let name = name.to_ascii_lowercase();
                let mut values = crate::front::tokens(&vm.expand(list)?)?
                    .into_iter()
                    .map(str::to_owned)
                    .collect::<Vec<_>>()
                    .into_iter();
                let value = values.next().ok_or("foreach requires values")?;
                let previous = vm.strings.insert(name.clone(), value);
                self.stack.push(Frame {
                    start: pc,
                    name,
                    values,
                    previous,
                });
                pc + 1
            }
            "end" => {
                let (start, expr) = cards::split(&program[target].1);
                match start.to_ascii_lowercase().as_str() {
                    "while" => target,
                    "dowhile" if condition(expr)? => target + 1,
                    "foreach" => {
                        let frame = self.stack.last_mut().ok_or("missing foreach frame")?;
                        if let Some(value) = frame.values.next() {
                            vm.strings.insert(frame.name.clone(), value);
                            frame.start + 1
                        } else {
                            let frame = self.stack.pop().unwrap();
                            vm.strings.remove(&frame.name);
                            if let Some(value) = frame.previous {
                                vm.strings.insert(frame.name, value);
                            }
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

#[derive(Default)]
pub(super) struct Edits {
    params: BTreeMap<String, f64>,
    pending: BTreeMap<String, f64>,
    devices: BTreeMap<(String, String, bool), f64>,
}
impl Edits {
    pub fn reset(&mut self) {
        self.params.append(&mut self.pending);
        self.devices.clear();
    }
    pub fn apply(&self, cards: &mut Cards) -> Result<()> {
        for (key, value) in &self.params {
            cards.sets.retain(|p| p.name != *key);
            crate::deck::apply_overrides(
                cards,
                &BTreeMap::from([("--set".into(), format!("{key}={value}"))]),
            )?;
        }
        for ((key, param, model), value) in &self.devices {
            let mut depth = 0usize;
            let line = cards
                .lines
                .iter_mut()
                .find(|line| {
                    let (cmd, args) = cards::split(&line.text);
                    if cmd.eq_ignore_ascii_case(".subckt") {
                        depth += 1;
                    }
                    if cmd.eq_ignore_ascii_case(".ends") {
                        depth = depth.saturating_sub(1);
                    }
                    if depth != 0 {
                        return false;
                    }
                    if *model {
                        cmd.eq_ignore_ascii_case(".model")
                            && cards::split(args).0.eq_ignore_ascii_case(key)
                    } else {
                        cmd.eq_ignore_ascii_case(key)
                    }
                })
                .ok_or_else(|| format!("unknown alter target {key}"))?;
            line.text = replace(&line.text, param, *value, *model)?;
        }
        Ok(())
    }
}

fn replace(card: &str, param: &str, value: f64, model: bool) -> Result<String> {
    let number = value.to_string();
    let (name, tail) = cards::split(card);
    let kind = name.to_ascii_lowercase();
    if !model && kind.starts_with(['v', 'i']) && matches!(param, "" | "dc" | "ac") {
        let mut tokens = crate::front::tokens(card)?;
        if tokens.len() < 3 {
            return Err(format!("malformed source {name}").into());
        }
        // AC and DC may be in either order. Preserve AC phase, waveform
        // arguments (including "PULSE (...)") and trailing source modifiers.
        let clause = if param == "ac" { "ac" } else { "dc" };
        let position = |tokens: &[&str], key: &str| {
            tokens[3..]
                .iter()
                .position(|v| v.eq_ignore_ascii_case(key))
                .map(|i| i + 3)
        };
        for key in ["ac", "dc"] {
            if let Some(i) = position(&tokens, key) {
                if tokens.get(i + 1) == Some(&"=") {
                    tokens.remove(i + 1);
                }
            }
        }
        if let Some(i) = position(&tokens, clause) {
            *tokens.get_mut(i + 1).ok_or("missing source value")? = &number;
        } else if clause == "ac" {
            let at = tokens
                .windows(2)
                .skip(3)
                .position(|w| w[1] == "=")
                .map_or(tokens.len(), |i| i + 3);
            tokens.splice(at..at, ["ac", &number]);
        } else if tokens.get(3).is_none_or(|v| {
            v.eq_ignore_ascii_case("ac")
                || matches!(
                    v.split('(').next().unwrap().to_ascii_lowercase().as_str(),
                    "pulse" | "pwl" | "sin" | "exp" | "sffm" | "am" | "trnoise" | "trrandom"
                )
        }) {
            tokens.splice(3..3, ["dc", &number]);
        } else {
            tokens[3] = &number;
        }
        return Ok(tokens.join(" "));
    }
    if !model
        && matches!(
            param,
            "" | "dc" | "resistance" | "capacitance" | "inductance" | "r" | "c" | "l"
        )
    {
        let mut tokens = crate::front::tokens(card)?;
        if !kind.starts_with(['r', 'c', 'l']) || tokens.len() < 3 {
            return Err(format!("unsupported alter target {name}").into());
        }
        let i = if tokens.get(4) == Some(&"=") { 5 } else { 3 };
        *tokens.get_mut(i).ok_or("missing element value")? = &number;
        return Ok(tokens.join(" "));
    }
    if param.is_empty() {
        return Err("missing alter parameter".into());
    }
    let (prefix, args) = if model {
        let (model, body) = cards::split(tail);
        let split = body.find(['(', ' ', '\t']).unwrap_or(body.len());
        (
            format!("{name} {model} {}", &body[..split]),
            body[split..]
                .trim()
                .trim_start_matches('(')
                .trim_end_matches(')'),
        )
    } else {
        (name.to_string(), tail)
    };
    let mut fields = crate::front::comma_fields(args)?;
    if let Some(i) = fields
        .windows(2)
        .position(|w| w[0].eq_ignore_ascii_case(param) && w[1] == "=")
    {
        *fields.get_mut(i + 2).ok_or("missing parameter value")? = &number;
    } else {
        fields.extend([param, "=", &number]);
    }
    Ok(format!("{prefix} {}", fields.join(" ")))
}

pub(crate) fn alter_args(args: &str) -> Result<(&str, &str, &str)> {
    let (lhs, rhs) = args.split_once('=').unwrap_or_else(|| cards::split(args));
    let (target, param) = cards::split(lhs.trim());
    let (target, param) = target
        .trim_start_matches('@')
        .trim_end_matches(']')
        .split_once('[')
        .unwrap_or((target, param));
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
    pub fn alter(&mut self, cmd: &str, args: &str) -> Result<()> {
        let (target, param, rhs) = alter_args(args)?;
        let value = self.scalar(rhs)?;
        let name = target.to_ascii_lowercase();
        if cmd == "alterparam" {
            if !param.is_empty() {
                return Err("expected alterparam NAME=VALUE".into());
            }
            self.edits.pending.insert(name, value);
        } else {
            self.edits
                .devices
                .insert((name, param.to_ascii_lowercase(), cmd == "altermod"), value);
        }
        Ok(())
    }
}
