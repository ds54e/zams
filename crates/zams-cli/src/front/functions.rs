//! Expand SPICE .func declarations before parameter and sweep resolution.
use super::*;

struct Function {
    params: Vec<String>,
    body: String,
    source: Option<SourceLine>,
}

// A function body resolves helpers in its declaring scope. Its actual
// arguments, on the other hand, are expressions in the caller's scope.
#[derive(Default)]
pub(crate) struct Functions {
    local: BTreeMap<String, Function>,
    pub parent: Option<Arc<Functions>>,
}

fn identifier(s: &str) -> Result<String> {
    let s = s.trim();
    if !parameters::identifier(s) {
        return Err(format!("invalid .func identifier {s:?}").into());
    }
    Ok(s.to_ascii_lowercase())
}

// Split only at the call's own commas. Keep empty fields visible so a
// missing operand cannot shift all subsequent arguments by one position.
pub(crate) fn arguments<'a>(name: &str, s: &'a str) -> Result<(Vec<&'a str>, &'a str)> {
    let mut args = Vec::new();
    let mut depth = 0;
    let mut start = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' if depth > 0 => depth -= 1,
            ',' | ')' if depth == 0 => {
                let arg = s[start..i].trim();
                if arg.is_empty() {
                    if c == ',' || !args.is_empty() {
                        return Err(format!("empty argument to .func {name}").into());
                    }
                } else {
                    args.push(arg);
                }
                if c == ')' {
                    return Ok((args, &s[i + 1..]));
                }
                start = i + 1;
            }
            _ => {}
        }
    }
    Err(format!("missing ')' in .func {name}").into())
}

impl Function {
    fn actuals<'a>(&self, name: &str, rest: &'a str) -> Result<(Vec<&'a str>, &'a str)> {
        let (args, tail) = arguments(name, rest)?;
        let expected = self.params.len();
        if args.len() != expected {
            let unit = if expected == 1 {
                "argument"
            } else {
                "arguments"
            };
            return Err(
                format!(".func {name} expects {expected} {unit}, got {}", args.len()).into(),
            );
        }
        Ok((args, tail))
    }
}

fn declaration(args: &str, line: &SpiceLine) -> Result<(String, Function)> {
    let (name, rest) = args
        .split_once('(')
        .ok_or("expected .func name(args) body")?;
    let name = identifier(name)?;
    let (fields, body) = arguments(&name, rest)?;
    let mut params = Vec::new();
    for field in fields {
        let param = identifier(field)?;
        if params.contains(&param) {
            return Err(format!("duplicate parameter {param} in .func {name}").into());
        }
        params.push(param);
    }
    let body = body.trim();
    let body = body.strip_prefix('=').unwrap_or(body).trim();
    let body = body
        .strip_prefix('\'')
        .and_then(|s| s.strip_suffix('\''))
        .unwrap_or(body);
    if body.is_empty() {
        return Err(format!("missing body for .func {name}").into());
    }
    Ok((
        name,
        Function {
            params,
            body: body.into(),
            source: line.source.clone(),
        },
    ))
}

// Follow definition edges, never the nesting of calls in an actual argument.
// The explicit stack also handles a long chain ending in a short cycle.
fn validate(defs: &Functions) -> Result<()> {
    let mut done = BTreeSet::new();
    let mut active = BTreeMap::new();
    let mut path: Vec<&str> = Vec::new();
    for root in defs.local.keys() {
        let mut work = vec![(root.as_str(), false)];
        while let Some((name, finish)) = work.pop() {
            if finish {
                path.pop();
                active.remove(name);
                done.insert(name);
                continue;
            }
            if done.contains(name) {
                continue;
            }
            if let Some(&start) = active.get(name) {
                let source = path
                    .last()
                    .and_then(|&caller| defs.local[caller].source.as_ref());
                path.push(name);
                let cycle = path[start..].join(" -> ");
                return Err(located_at(source, format!("recursive .func cycle: {cycle}")).into());
            }
            active.insert(name, path.len());
            path.push(name);
            work.push((name, true));
            let def = &defs.local[name];
            for (call, rest) in function_sites(&def.body) {
                if let Some((callee, target, _)) = defs.lookup(call) {
                    target
                        .actuals(callee, rest)
                        .map_err(|e| located_at(def.source.as_ref(), e))?;
                    // Enclosing scopes have already been validated and cannot
                    // reference declarations in a child scope.
                    if defs.local.contains_key(callee) {
                        work.push((callee, false));
                    }
                }
            }
        }
    }
    Ok(())
}

fn charge(budget: &mut usize, bytes: usize) -> Result<()> {
    *budget = budget
        .checked_sub(bytes)
        .ok_or(".func expansion too large")?;
    Ok(())
}

// SPICE parameter evaluation takes the magnitude, whereas a live device
// law restores the sign. The lazy zero branch also covers negative powers.
pub(super) fn powers(text: &str) -> Result<Cow<'_, str>> {
    expand_pwr(text, "pow(abs(x),y)")
}

pub(super) fn live_powers(text: &str) -> Result<Cow<'_, str>> {
    expand_pwr(text, "if(x==0,0,if(x<0,-1,1)*pow(abs(x),y))")
}

fn expand_pwr<'a>(text: &'a str, body: &str) -> Result<Cow<'a, str>> {
    let text = SpiceTemplate::normalize_micro_suffixes(text)?;
    if !function_calls(&text).any(|name| name.eq_ignore_ascii_case("pwr")) {
        return Ok(text);
    }
    let mut defs = Functions::default();
    defs.local.insert(
        "pwr".into(),
        Function {
            params: vec!["x".into(), "y".into()],
            body: body.into(),
            source: None,
        },
    );
    Ok(Cow::Owned(defs.expression(&text)?.into_owned()))
}

fn expand(
    mut text: &str,
    defs: &Functions,
    bindings: &[(&str, String)],
    depth: usize,
    budget: &mut usize,
) -> Result<String> {
    // Even an acyclic definition can double its argument at every level.
    if depth > 64 {
        return Err(".func expansion exceeds 64 nested calls".into());
    }
    charge(budget, text.len())?;
    let mut out = String::new();
    while !text.is_empty() {
        let mut n = zams_solve::expr::identifier_len(text);
        if n == 0 {
            let end = text
                .find(|c: char| c.is_ascii_alphanumeric() || c == '_')
                .unwrap_or(text.len());
            out.push_str(&text[..end]);
            text = &text[end..];
            continue;
        }
        let (word, tail) = text.split_at(n);
        if let Some(rest) = tail.trim_start().strip_prefix('(') {
            if let Some((name, def, owner)) = defs.lookup(word) {
                let (args, rest) = def.actuals(name, rest)?;
                // Resolve actuals in the caller, then substitute only the callee's
                // own formals. Group both sides to preserve operator precedence.
                let args = def
                    .params
                    .iter()
                    .zip(args)
                    .map(|(key, arg)| {
                        Ok((
                            key.as_str(),
                            expand(arg, defs, bindings, depth + 1, budget)?,
                        ))
                    })
                    .collect::<Result<Vec<_>>>()?;
                let body = expand(&def.body, owner, &args, depth + 1, budget)?;
                write!(out, "({body})")?;
                text = rest;
                continue;
            }
            // Probe arguments name nodes or branches, even when they match
            // a formal. Ordinary function arguments still need expansion.
            n = crate::expr::identifier_or_probe_len(text);
        } else if let Some((_, value)) = bindings.iter().find(|(k, _)| word.eq_ignore_ascii_case(k))
        {
            charge(budget, value.len() + 2)?;
            write!(out, "({value})")?;
            text = tail;
            continue;
        }
        out.push_str(&text[..n]);
        text = &text[n..];
    }
    Ok(out)
}

impl Functions {
    // Grid selection runs before expansion erases calls, including calls
    // reached through a helper function. Ignore unrelated device functions.
    pub fn check_grid_calls(&self, text: &str, guarded: &BTreeSet<String>) -> Result<()> {
        if guarded.is_empty() {
            return Ok(());
        }
        let mut seen = BTreeSet::new();
        let mut pending = vec![text];
        while let Some(body) = pending.pop() {
            for call in function_calls(body) {
                let name = lowercase(call);
                if guarded.contains(name.as_ref()) {
                    return Err(format!("unresolved .if guard can change .func {name}").into());
                }
                if let Some((key, def, _)) = self.lookup(call) {
                    if seen.insert(key) {
                        pending.push(&def.body);
                    }
                }
            }
        }
        Ok(())
    }

    fn lookup(&self, word: &str) -> Option<(&str, &Function, &Self)> {
        let name = lowercase(word);
        let mut scope = self;
        loop {
            if let Some((key, function)) = scope.local.get_key_value(name.as_ref()) {
                return Some((key, function, scope));
            }
            scope = scope.parent.as_deref()?;
        }
    }

    pub fn is_empty(&self) -> bool {
        self.local.is_empty() && self.parent.is_none()
    }

    pub fn declare(&mut self, line: &SpiceLine, protected: &BTreeSet<String>) -> Result<()> {
        let (_, args) = split(&line.text);
        let (name, def) = declaration(args, line).map_err(|e| located(line, e))?;
        if !protected.contains(&name) {
            self.local.insert(name, def);
        }
        Ok(())
    }

    // Only unconditional declarations have forward visibility in predicates.
    // The selected stream is replayed in order for the final bindings.
    pub fn hoist<'a>(
        &mut self,
        lines: impl IntoIterator<Item = &'a SpiceLine>,
        protected: &BTreeSet<String>,
    ) -> Result<()> {
        let mut depth = 0usize;
        for line in lines {
            let cmd = split(&line.text).0;
            if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".subckt") {
                depth += 1;
            } else if cmd.eq_ignore_ascii_case(".endif") || cmd.eq_ignore_ascii_case(".ends") {
                depth = depth.saturating_sub(1);
            } else if depth == 0 && cmd.eq_ignore_ascii_case(".func") {
                self.declare(line, protected)?;
            }
        }
        Ok(())
    }

    pub fn names(&self) -> BTreeSet<String> {
        self.local.keys().cloned().collect()
    }

    pub fn validate(&self) -> Result<()> {
        validate(self)
    }

    // Both the root source and flattened includes have forward-visible
    // declarations. Bind parents before validating calls in child scopes.
    pub(crate) fn bind_scopes(scopes: Vec<(usize, Self)>) -> Result<Vec<Arc<Self>>> {
        let mut bound = Vec::with_capacity(scopes.len());
        for (parent, mut defs) in scopes {
            if let Some(enclosing) = bound.get(parent) {
                defs.parent = Some(Arc::clone(enclosing));
            }
            defs.validate()?;
            bound.push(Arc::new(defs));
        }
        Ok(bound)
    }

    pub fn expression<'a>(&self, args: &'a str) -> Result<Cow<'a, str>> {
        if self.is_empty() || !function_calls(args).any(|k| self.lookup(k).is_some()) {
            return Ok(Cow::Borrowed(args));
        }
        let mut budget = 1 << 20;
        let expanded = expand(args, self, &[], 0, &mut budget).or_else(|error| {
            // Guards can call a recursive function before selection finishes.
            // Report the cycle at its declaration instead of a depth error.
            self.validate()?;
            Err(error)
        })?;
        // Composition such as g(g(x)) can double the nesting passed to the
        // expression parser at each level of a shallow definition graph.
        let mut nesting = 0usize;
        for c in expanded.bytes() {
            match c {
                b'(' | b'{' => nesting += 1,
                b')' | b'}' => nesting = nesting.saturating_sub(1),
                _ => continue,
            }
            if nesting > 256 {
                return Err(".func expansion exceeds 256 nested groups".into());
            }
        }
        Ok(Cow::Owned(expanded))
    }

    pub(super) fn parameters(&self, params: &mut Parameters) -> Result<()> {
        for (key, rhs) in &mut params.defs {
            if let Cow::Owned(value) = self
                .expression(rhs)
                .map_err(|e| located_at(params.origins.get(key).and_then(Option::as_ref), e))?
            {
                *rhs = value;
            }
        }
        Ok(())
    }

    // Preserve a bare call such as "f (1)" as one LIST operand. The grid
    // parser normally sees it only after expansion has removed the space.
    pub fn list_operands(&self, args: &str, header: StepHeader<'_>) -> Result<Vec<String>> {
        let fields = comma_fields(args)?;
        let prefix = if header.explicit_param { 3 } else { 2 };
        let mut fields = fields.into_iter().skip(prefix).peekable();
        let mut operands = Vec::new();
        while let Some(word) = fields.next() {
            let mut expr = word.to_ascii_lowercase();
            if self.lookup(word).is_some() {
                if let Some(group) = fields.next_if(|s| s.starts_with('(')) {
                    expr.push_str(&group.to_ascii_lowercase());
                }
            }
            operands.push(expr);
        }
        Ok(operands)
    }

    pub fn lines(&self, lines: &mut [SpiceLine]) -> Result<()> {
        // A deferred include may still contain entire subcircuit definitions.
        // Their header defaults and bodies belong to the child invocation.
        let mut depth = crate::cards::SpiceDepth::default();
        for line in lines {
            let cmd = split(&line.text).0;
            // GridPlan expands step calls once earlier coordinates are bound.
            if depth.at_root(cmd) && !cmd.eq_ignore_ascii_case(".step") {
                self.line(line)?;
            }
        }
        Ok(())
    }

    pub(crate) fn line(&self, line: &mut SpiceLine) -> Result<()> {
        let (cmd, args) = split(&line.text);
        if crate::cards::is_include(cmd) || cmd.eq_ignore_ascii_case("pre_osdi") {
            return Ok(());
        }
        // Parenthesized model parameters and subcircuit pins are not calls.
        let args = if cmd.eq_ignore_ascii_case(".model") {
            model_parts(args).1
        } else if cmd.eq_ignore_ascii_case(".subckt") {
            args.split_once('=').map_or("", |(_, values)| values)
        } else {
            args
        };
        if let Cow::Owned(expanded) = self.expression(args).map_err(|e| located(line, e))? {
            let end = line.text.trim_end().len();
            line.text.replace_range(end - args.len()..end, &expanded);
        }
        Ok(())
    }
}

// Prune constant arms before opening includes. Once a reachable predicate
// depends on parameters, pass the rest of that chain (including nested
// guards) to point and instance expansion. Still check directive nesting here.
#[derive(Default)]
pub(crate) struct MixedConditions {
    conditions: SpiceConditions,
    deferred: usize,
}

pub(crate) enum MixedCard {
    Skip,
    Keep,
    StartGuard,
}

impl MixedConditions {
    pub(crate) fn deferred(&self) -> bool {
        self.deferred != 0
    }

    pub(crate) fn select(&mut self, cmd: &str, args: &str) -> Result<MixedCard> {
        let mut defer = false;
        let selected = self.conditions.select(cmd, || -> Result<f64> {
            if self.deferred != 0 {
                return Ok(0.);
            }
            // A forward .func call may not even parse until the function
            // pass has expanded it. Only fold known constant predicates.
            let expr = Expr::parse(args);
            if !expr.as_ref().is_ok_and(|e| e.independent(false)) {
                defer = true;
                return Ok(1.);
            }
            expr?.constant_value()
        })?;
        if defer {
            self.deferred = 1;
            Ok(MixedCard::StartGuard)
        } else if self.deferred != 0 {
            match cmd {
                ".if" => self.deferred += 1,
                ".endif" => self.deferred -= 1,
                _ => {}
            }
            Ok(MixedCard::Keep)
        } else if selected {
            Ok(MixedCard::Keep)
        } else {
            Ok(MixedCard::Skip)
        }
    }

    pub(crate) fn finish(self) -> Result<()> {
        Ok(self.conditions.finish()?)
    }
}

// The mixed reader compiles its source immediately. Expand only its SPICE
// cards, retaining physical line numbers and leaving native text untouched.
pub(crate) fn mixed_functions(src: &str, path: &Path) -> Result<Option<String>> {
    if !src.contains("simulator")
        || !src
            .lines()
            .any(|s| split(s).0.eq_ignore_ascii_case(".func"))
    {
        return Ok(None);
    }
    let invocation = crate::cards::Invocation::default();
    let mut spice = false;
    let mut includes = false;
    let mut controls = BTreeSet::new();
    let mut cards = Vec::<SpiceLine>::new();
    let file: Arc<Path> = path.into();
    let mut output: Vec<_> = src.lines().map(Cow::Borrowed).collect();
    let mut lines = src.lines().enumerate();
    let mut physical = crate::cards::PhysicalCards::default();
    while let Some((i, raw)) = lines.next() {
        let text = crate::cards::physical_card(raw, Some(&mut physical));
        let (cmd, args) = split(text);
        includes |= if spice {
            crate::cards::is_include(cmd) || crate::cards::is_bare_include(cmd, args)
        } else {
            cmd == "include"
        };
        if cmd == "simulator" {
            spice = grouped_fields(args, true)?.as_slice() == ["lang", "=", "spice"];
        } else if spice && cmd.eq_ignore_ascii_case(".control") {
            // Fold both continuation styles before expanding functions. A
            // quoted output filename can itself look like a function call.
            let opening = SourceLine {
                file: file.clone(),
                line: i + 1,
            };
            let mut next = i + 1;
            let end = crate::cards::ControlBlock::commands(
                invocation,
                &mut lines,
                opening,
                args,
                |source, text| {
                    let index = source.line - 1;
                    output[next..index].fill(Cow::Borrowed(""));
                    next = index + 1;
                    if crate::cards::ControlBlock::accepts_functions(&text) {
                        controls.insert(source.line);
                        cards.push(SpiceLine {
                            text,
                            source: Some(source),
                        });
                    } else {
                        output[index] = Cow::Owned(text);
                    }
                    Ok(())
                },
            )?;
            output[i] = Cow::Borrowed(".control");
            output[next..end].fill(Cow::Borrowed(""));
            output[end] = Cow::Borrowed(".endc");
        } else if spice && !text.is_empty() && !text.starts_with('*') {
            if cmd.eq_ignore_ascii_case(".end") {
                break;
            }
            if let Some(rest) = text.strip_prefix('+') {
                let last = cards.last_mut().ok_or("unexpected netlist continuation")?;
                crate::cards::append_continuation(&mut last.text, rest);
                output[i] = Cow::Borrowed("");
            } else {
                cards.push(SpiceLine {
                    text: text.into(),
                    source: Some(SourceLine {
                        file: file.clone(),
                        line: i + 1,
                    }),
                });
            }
        }
    }
    if !cards
        .iter()
        .any(|l| split(&l.text).0.eq_ignore_ascii_case(".func"))
    {
        return Ok(None);
    }
    // A selected file can supply or shadow a function in any scope. Bind
    // calls once the include and library sections have been flattened by
    // included_functions. Only control commands are consumed before then.
    if includes && controls.is_empty() {
        return Ok(None);
    }
    expand_card_functions(&mut cards, includes.then_some(&controls))?;
    for line in cards {
        output[line.source.unwrap().line - 1] = Cow::Owned(line.text);
    }
    Ok(Some(output.join("\n")))
}

// Bind forward declarations in each lexical scope without evaluating the
// arguments. Mixed decks with pending includes expand only control commands.
pub(crate) fn expand_card_functions(
    cards: &mut [SpiceLine],
    controls: Option<&BTreeSet<usize>>,
) -> Result<()> {
    let mut conditions = MixedConditions::default();
    let mut scopes = vec![(0, Functions::default())];
    let mut scope = 0;
    let mut active = Vec::new();
    for line in cards {
        let (cmd, args) = split(&line.text);
        let cmd = lowercase(cmd);
        if let MixedCard::Skip = conditions
            .select(&cmd, args)
            .map_err(|e| located(line, e))?
        {
            continue;
        }
        match cmd.as_ref() {
            ".func" => {
                if conditions.deferred() {
                    return Err(
                        located(line, "unsupported instance-dependent .func declaration").into(),
                    );
                }
                scopes[scope].1.declare(line, &BTreeSet::new())?;
                if controls.is_none() {
                    line.text.clear();
                }
            }
            ".subckt" => {
                scopes.push((scope, Functions::default()));
                scope = scopes.len() - 1;
                active.push((scope, line));
            }
            ".ends" => scope = scopes[scope].0,
            _ => active.push((scope, line)),
        }
    }
    conditions.finish()?;
    let bound = Functions::bind_scopes(scopes)?;
    for (scope, line) in active {
        if controls.is_none_or(|sites| {
            line.source
                .as_ref()
                .is_some_and(|s| sites.contains(&s.line))
        }) {
            bound[scope].line(line)?;
        }
    }
    Ok(())
}
