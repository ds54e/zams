use super::*;

pub(super) fn duplicate(line: &SpiceLine, name: &str, first: Option<&SourceLine>) -> String {
    let mut message = format!("duplicate .subckt {name} in the same scope");
    if let Some(origin) = first {
        message.push_str(&format!(" (first defined at {origin})"));
    }
    message.push_str(", keeping first definition");
    located(line, message)
}

pub(super) fn unknown(
    sub: &str,
    pins: &[Cow<'_, str>],
    mut port_count: impl FnMut(&str) -> Option<usize>,
) -> String {
    // A bare argument after a known master would otherwise be reported
    // as the name of an unknown subcircuit.
    for (n, name) in pins.iter().enumerate().rev() {
        if port_count(name) == Some(n) {
            return format!("extra positional argument after {name}, expected name=value");
        }
    }
    format!("unknown subcircuit {sub}")
}

pub(super) fn cycle<'a>(path: impl Iterator<Item = &'a str>, target: &'a str) -> String {
    let chain = path.chain([target]).collect::<Vec<_>>().join(" -> ");
    format!("recursive subcircuit cycle: {chain}")
}

#[derive(Default)]
struct Cell<'a> {
    opening: Option<&'a SpiceLine>,
    ports: OnceCell<Option<usize>>,
    parent: Option<usize>,
    children: HashMap<Cow<'a, str>, usize>,
    calls: Vec<&'a SpiceLine>,
    active: Option<usize>,
    done: bool,
    // Longest chain of calls below this cell, including shared descendants.
    depth: usize,
    // Instances below this cell, counting shared descendants per call.
    instances: usize,
}

impl Cell<'_> {
    // Parse a reachable header once, even for an array of identical calls.
    // Leave malformed declarations to the reader that owns the header.
    fn port_count(&self) -> Option<usize> {
        *self.ports.get_or_init(|| {
            let (_, ports, _) = subckt_header(split(&self.opening?.text).1).ok()?;
            Some(ports.len())
        })
    }

    // Add one call to a finished cell, reporting the call that passes the limit.
    fn count_call(&mut self, call: usize, depth: usize, below: usize) -> Option<String> {
        self.depth = self.depth.max(depth + 1);
        self.instances = self.instances.saturating_add(below).saturating_add(1);
        (self.instances > MAX_INSTANCES).then(|| {
            let line = self.calls[call];
            let cmd = lowercase(split(&line.text).0);
            located(line, format!("{cmd}: {}", instance_limit_error()))
        })
    }
}

// Follow declaration parents, innermost first, independent of call order.
pub(crate) fn lexical_scopes<'a, T>(
    scopes: &'a [T],
    start: Option<usize>,
    parent: impl Fn(&T) -> Option<usize> + 'a,
) -> impl Iterator<Item = &'a T> {
    std::iter::successors(start, move |&i| parent(&scopes[i])).map(|i| &scopes[i])
}

fn resolve_master(cells: &[Cell<'_>], scope: usize, name: &str) -> Option<usize> {
    lexical_scopes(cells, Some(scope), |cell| cell.parent)
        .find_map(|cell| cell.children.get(name).copied())
}

// Collect definitions before looking up calls, including forward references.
fn index_calls<'a>(
    lines: &'a [SpiceLine],
    mut devices: Option<&mut Vec<(usize, &'a SpiceLine)>>,
    port_check: bool,
) -> Result<Option<Vec<Cell<'a>>>> {
    if !port_check
        && !lines
            .iter()
            .any(|l| split(&l.text).0.starts_with(['x', 'X']))
    {
        return Ok(None);
    }
    let mut cells = vec![Cell::default()];
    let mut scope = 0;
    let mut conditions = SpiceConditions::default();
    let mut lines = lines.iter();
    while let Some(line) = lines.next() {
        let (cmd, args) = split(&line.text);
        if crate::cards::is_include(cmd) || cmd.eq_ignore_ascii_case(".alter") {
            // Selection can introduce a closer definition or replace a call.
            return Ok(None);
        }
        if cmd.eq_ignore_ascii_case(".subckt") {
            let name = lowercase(subckt_name(args));
            if cells[scope].children.contains_key(&name) {
                // Block::read issues the warning. Ignore the entire duplicate
                // here, including its nested definitions and outgoing calls.
                Block::skip_definition(&mut lines, &name)?;
                continue;
            }
            let child = cells.len();
            cells[scope].children.insert(name, child);
            cells.push(Cell {
                opening: Some(line),
                parent: Some(scope),
                ..Default::default()
            });
            scope = child;
        } else if cmd.eq_ignore_ascii_case(".ends") {
            scope = cells[scope].parent.unwrap_or(0);
        } else if (devices.is_some() && (scope != 0 || port_check))
            || cmd.starts_with(['.', 'x', 'X'])
        {
            let selected = select_condition(&mut conditions, &lowercase(cmd), || {
                // A .func declaration can shadow even a built-in function.
                if (scope != 0 && !port_check) || function_calls(args).any(|name| !name.is_empty())
                {
                    return Ok(None);
                }
                Ok(Expr::parse(args)
                    .and_then(|expr| expr.constant_value())
                    .ok())
            })
            .map_err(|e| located(line, e))?;
            if selected == Some(true) {
                if cmd.starts_with(['x', 'X']) {
                    cells[scope].calls.push(line);
                } else if let Some(output) = &mut devices {
                    if port_check && cmd.eq_ignore_ascii_case("pre_osdi") {
                        continue;
                    }
                    if !cmd.starts_with('.') || cmd.eq_ignore_ascii_case(".global") {
                        output.push((scope, line));
                    }
                }
            }
        }
    }

    Ok(Some(cells))
}

// Keep local spellings for port ERC. Child summaries can be applied bottom
// up without flattening the testbench or expanding repeated instance arrays.
#[derive(Default)]
pub(crate) struct PortScope<'a> {
    pub name: String,
    pub source: Option<&'a SourceLine>,
    pub ports: Vec<String>,
    pub devices: Vec<&'a SpiceLine>,
    pub calls: Vec<(Option<usize>, Vec<String>)>,
}

pub(crate) fn port_scopes(lines: &[SpiceLine]) -> Result<Vec<(usize, PortScope<'_>)>> {
    let mut devices = Vec::new();
    let cells = index_calls(lines, Some(&mut devices), true)?
        .ok_or("port ERC requires resolved includes and a single deck variant")?;
    let mut scopes: Vec<_> = (0..cells.len()).map(|_| PortScope::default()).collect();
    for (scope, line) in devices {
        scopes[scope].devices.push(line);
    }
    let mut pending = vec![(0, false)];
    let mut ordered = Vec::new();
    let mut active = BTreeSet::new();
    let mut done = BTreeSet::new();
    while let Some((id, finish)) = pending.pop() {
        if finish {
            active.remove(&id);
            done.insert(id);
            if id != 0 {
                ordered.push((id, std::mem::take(&mut scopes[id])));
            }
            continue;
        }
        if done.contains(&id) {
            continue;
        }
        if !active.insert(id) {
            return Err("recursive subcircuit cycle in port ERC".into());
        }
        pending.push((id, true));
        let scope = &mut scopes[id];
        if let Some(header) = cells[id].opening {
            let (_, ports, _) = subckt_header(split(&header.text).1)?;
            let mut path: Vec<_> = lexical_scopes(&cells, Some(id), |c| c.parent)
                .filter_map(|cell| cell.opening)
                .map(|line| subckt_name(split(&line.text).1).to_ascii_lowercase())
                .collect();
            path.reverse();
            scope.name = path.join(".");
            scope.source = header.source.as_ref();
            scope.ports = ports;
        }
        for line in &cells[id].calls {
            let (mut pins, _) = header(split(&line.text).1)?;
            let master = pins.pop().ok_or("missing subcircuit name")?;
            let target = resolve_master(&cells, id, &master);
            if let Some(child) = target {
                pending.push((child, false));
            }
            scope.calls.push((target, pins));
        }
        // A standalone extraction can contain definitions only.
        if id == 0
            && scope.calls.is_empty()
            && scope
                .devices
                .iter()
                .all(|l| split(&l.text).0.eq_ignore_ascii_case(".global"))
        {
            pending.extend(cells[0].children.values().map(|&child| (child, false)));
            pending.sort_unstable();
        }
    }
    Ok(ordered)
}

#[derive(Default)]
pub(crate) struct GlobalDevices<'a> {
    pub devices: Vec<(usize, &'a SpiceLine)>,
    pub hierarchy: ReferenceHierarchy,
}

// A global is visible in reachable definitions unless shadowed by a
// formal. Visit each master once and keep its private nodes in its own
// scope, even when it is instantiated many times.
pub(crate) fn global_node_devices<'a>(
    lines: &'a [SpiceLine],
    node: &str,
) -> Result<GlobalDevices<'a>> {
    let declares = |line: &SpiceLine| {
        let (cmd, args) = split(&line.text);
        cmd.eq_ignore_ascii_case(".global")
            && global_names(args).any(|name| name.eq_ignore_ascii_case(node))
    };
    if !lines.iter().any(declares) {
        return Ok(GlobalDevices::default());
    }
    let mut devices = Vec::new();
    let Some(cells) = index_calls(lines, Some(&mut devices), false)? else {
        return Ok(GlobalDevices::default());
    };
    let mut hierarchy = ReferenceHierarchy {
        calls: vec![HashMap::new(); cells.len()],
    };
    let mut pending = vec![0];
    let mut visited = vec![false; cells.len()];
    let mut visible = vec![false; cells.len()];
    while let Some(scope) = pending.pop() {
        if std::mem::replace(&mut visited[scope], true) {
            continue;
        }
        if let Some(header) = cells[scope].opening {
            let (_, ports, _) = subckt_header(split(&header.text).1)?;
            if !ports.iter().any(|port| port == node) {
                visible[scope] = true;
            }
        }
        let calls = resolved_calls(&cells, scope)?;
        pending.extend(calls.values().map(|&(target, _)| target));
        hierarchy.calls[scope] = calls;
    }
    if !devices
        .iter()
        .any(|(scope, line)| visited[*scope] && declares(line))
    {
        return Ok(GlobalDevices::default());
    }
    devices.retain(|(scope, _)| visible[*scope]);
    Ok(GlobalDevices { devices, hierarchy })
}

fn resolved_calls(cells: &[Cell<'_>], scope: usize) -> Result<HashMap<String, (usize, usize)>> {
    let mut instances = HashMap::new();
    for line in &cells[scope].calls {
        let (cmd, args) = split(&line.text);
        let (mut pos, _) = parse_header(args, lowercase, false)?;
        if let Some(target) = pos
            .pop()
            .and_then(|name| resolve_master(cells, scope, &name))
        {
            let name = zams_solve::escape_spice_name(&lowercase(cmd)).into_owned();
            instances.insert(name, (target, cells[target].parent.unwrap()));
        }
    }
    Ok(instances)
}

// Each resolved call records both its target and the scope that owns the
// definition. Generated reference wrappers can have different owners from
// the original source, so index the actual lines passed to ngspice.
#[derive(Default)]
pub(crate) struct ReferenceHierarchy {
    calls: Vec<HashMap<String, (usize, usize)>>,
}

impl ReferenceHierarchy {
    pub(crate) fn new(lines: &[SpiceLine]) -> Result<Self> {
        let Some(cells) = index_calls(lines, None, false)? else {
            return Ok(Self::default());
        };
        let calls = (0..cells.len())
            .map(|scope| resolved_calls(&cells, scope))
            .collect::<Result<_>>()?;
        Ok(Self { calls })
    }

    // Identify a qualified source without expanding every instance.
    pub(crate) fn scope(&self, path: &str) -> Option<usize> {
        path.split('.').try_fold(0, |scope, instance| {
            Some(self.calls.get(scope)?.get(instance)?.0)
        })
    }

    pub(crate) fn current(&self, name: &str) -> String {
        let Some((path, leaf)) = name.rsplit_once('.') else {
            return crate::spice_spelling(name);
        };
        let Some(letter) = leaf.chars().next() else {
            return crate::spice_spelling(name);
        };
        // ngspice expands locally defined masters before their owners.
        // Keep one prefix per enclosing definition. Calling a sibling or a
        // global master collapses the intervening calls into a single path.
        let mut scopes = vec![(0, 0)];
        let mut offset = 0;
        for instance in path.split('.') {
            let scope = scopes.last().unwrap().0;
            let Some(&(target, owner)) = self.calls.get(scope).and_then(|c| c.get(instance)) else {
                // Retain the conventional single prefix for unknown paths.
                scopes.truncate(1);
                break;
            };
            while scopes.last().unwrap().0 != owner {
                scopes.pop();
            }
            offset += instance.len() + 1;
            scopes.push((target, offset));
        }
        let mut branch = String::new();
        let mut start = 0;
        for &(_, end) in scopes.iter().skip(1) {
            branch.push(letter);
            branch.push('.');
            branch.push_str(&name[start..end]);
            start = end;
        }
        if start == 0 {
            branch.push(letter);
            branch.push('.');
        }
        branch.push_str(&name[start..]);
        crate::spice_spelling(&branch)
    }
}

// Check reachable calls, their depth and their total count before either recursive elaborator starts expanding
// instances. Leave instance-dependent guards and late binding to Expansion::render.
pub(super) fn check_calls(lines: &[SpiceLine]) -> Result<()> {
    let Some(mut cells) = index_calls(lines, None, false)? else {
        return Ok(());
    };
    // Finish a definition once, even if many siblings share it. Only an
    // edge to a definition on the current path closes a cycle.
    // The native reader also expands recursively. Remember the first depth
    // violation, but finish the iterative walk so a cycle takes precedence.
    let mut too_deep = None;
    let mut too_many = None;
    let mut path = vec![(0usize, Cow::Borrowed(""), 0usize)];
    while let Some((scope, _, next)) = path.last_mut() {
        let cell = &mut cells[*scope];
        let Some(&line) = cell.calls.get(*next) else {
            cell.active = None;
            cell.done = true;
            let (depth, below) = (cell.depth, cell.instances);
            path.pop();
            if let Some(&(parent, _, next)) = path.last() {
                let error = cells[parent].count_call(next - 1, depth, below);
                too_many = too_many.or(error);
            }
            continue;
        };
        let call = *next;
        *next += 1;
        let (cmd, args) = split(&line.text);
        let error = |message: String| located(line, format!("{}: {message}", lowercase(cmd)));
        let (mut pos, _) =
            parse_header(args, lowercase, false).map_err(|e| error(e.to_string()))?;
        let sub = pos
            .pop()
            .ok_or_else(|| error("missing subcircuit name".into()))?;
        let find = |name: &str| resolve_master(&cells, *scope, name);
        let child = find(&sub)
            .ok_or_else(|| error(unknown(&sub, &pos, |name| cells[find(name)?].port_count())))?;
        if let Some(start) = cells[child].active {
            let names = path[start..].iter().map(|(_, name, _)| name.as_ref());
            return Err(error(cycle(names, &sub)).into());
        }
        // A bad binding cannot establish a scope for descendant calls.
        // Leave the mismatch itself to instance binding, which also owns
        // the source location for extracted pins and included calls.
        if cells[child].port_count().is_some_and(|n| n != pos.len()) {
            continue;
        }
        let parent = *scope;
        if path.len() + cells[child].depth > MAX_INSTANCE_DEPTH && too_deep.is_none() {
            too_deep = Some(error(instance_depth_error()));
        }
        if cells[child].done {
            let (depth, below) = (cells[child].depth, cells[child].instances);
            let error = cells[parent].count_call(call, depth, below);
            too_many = too_many.or(error);
        } else {
            cells[child].active = Some(path.len());
            path.push((child, sub, 0));
        }
    }
    if let Some(error) = too_deep.or(too_many) {
        return Err(error.into());
    }
    Ok(())
}

// Reuse a wrapper only within one calling scope. Calls through a sibling
// share a declaring frame but can inherit different parameter values.
#[derive(Hash, PartialEq, Eq)]
struct WrapperKey {
    caller: String,
    master: String,
    arguments: Vec<(String, u64)>,
    pending_m: Option<u64>,
    multiplier: u64,
    tnom: u64,
    local_tnom: bool,
    includes: Vec<IncludeSite>,
}

struct Wrapper {
    id: String,
    path: String,
    body: std::ops::Range<usize>,
    multiplier: Option<f64>,
}

#[derive(Default)]
pub(super) struct Definitions {
    pub lines: Vec<SpiceLine>,
    wrappers: HashMap<WrapperKey, Wrapper>,
}

pub(super) struct Rendered {
    pub multiplier: Option<f64>,
    pub reusable: bool,
}

impl BoundLayout {
    // The native reader compiles a primitive run once per definition and
    // binding. Give identical leaf bodies the same definition in its input
    // only. Keep the per-call lines for layout edits, and compare again
    // after those edits (a fold can change just one copy of a wrapper).
    pub(super) fn parse_layout(
        &self,
        mut lines: Vec<SpiceLine>,
        parse: impl FnOnce(Vec<SpiceLine>) -> Result<SpiceDeck>,
    ) -> Result<SpiceDeck> {
        // Leave at least this many call cards in the input, keeping the
        // native reader's large-deck RC packing decision unchanged.
        const MIN_CALLS: usize = 256;
        if self.paths.len() < MIN_CALLS {
            return parse(lines);
        }
        let mut stack = Vec::new();
        let mut calls = HashMap::new();
        let mut leaves = HashMap::new();
        let mut repeats = Vec::new();
        for (i, line) in lines.iter().enumerate() {
            if line.text.starts_with('x') {
                // Only plain generated calls end with the private ID.
                if let Some((_, id)) = line
                    .text
                    .rsplit_once(' ')
                    .filter(|(_, id)| id.starts_with("__zams_instance_"))
                {
                    calls.insert(id, i);
                }
            } else if line.text.starts_with(".subckt ") {
                stack.push(i);
            } else if line.text.starts_with(".ends ") {
                let Some(open) = stack.pop() else { continue };
                let body = &lines[open + 1..i];
                if body.is_empty()
                    || !body
                        .iter()
                        .all(|l| l.text.starts_with(['m', 'c', 'r', 'C', 'R']))
                {
                    continue;
                }
                let (id, ports) = split(split(&lines[open].text).1);
                let Some((id, path)) = self.paths.get_key_value(id) else {
                    continue;
                };
                // Require the same lexical parent, formal pins, device text
                // and source locations. Every call retains its actual pins.
                let key = (stack.last().copied(), ports, &body[0].text, body.len());
                let (first, other) = *leaves.entry(key).or_insert((id, body));
                if first != id
                    && other
                        .iter()
                        .zip(body)
                        .all(|(a, b)| a.text == b.text && a.source == b.source)
                {
                    repeats.push((id, path, first, open..=i));
                }
            }
        }
        if calls.len() < MIN_CALLS || repeats.is_empty() {
            return parse(lines);
        }
        let edits: Vec<_> = repeats
            .into_iter()
            .filter_map(|(id, path, first, range)| {
                let &call = calls.get(id.as_str())?;
                Some((id, path, first, range, call))
            })
            .collect();
        for (id, _, first, range, call) in &edits {
            let text = &mut lines[*call].text;
            text.truncate(text.len() - id.len());
            text.push_str(first);
            for line in &mut lines[range.clone()] {
                line.text.clear();
            }
        }
        if !edits.is_empty() {
            lines.retain(|l| !l.text.is_empty());
        }
        let mut deck = parse(lines)?;
        for (id, path, ..) in edits {
            if let Some(name) = deck.instance_cells.get_mut(path) {
                name.clone_from(id);
            }
        }
        Ok(deck)
    }
}

// Test the selected body, including any deferred includes. Only MOS cards
// and model declarations have no other instance-specific effects to replay.
pub(super) fn mos_wrapper(lines: &[&SpiceLine]) -> bool {
    let mut mos = false;
    for line in lines {
        let (cmd, args) = split(&line.text);
        let cmd = SpiceTemplate::spice_card_name(cmd, args);
        if cmd.starts_with(['m', 'M', 'n', 'N']) {
            mos = true;
        } else if !cmd.eq_ignore_ascii_case(".model") {
            return false;
        }
    }
    mos
}

impl Expansion<'_> {
    pub(super) fn render_instance(
        &mut self,
        child: &Block<'_>,
        outer: &[Frame<'_, '_>],
        scope: Scope,
        definition: &mut Vec<SpiceLine>,
    ) -> Result<Option<f64>> {
        let caller = scope.path.rsplit_once('.').map_or("", |(parent, _)| parent);
        // Instance edits are path-specific and cannot share a rendered body.
        if self.model_cache.is_none()
            || self.device_edits.is_some()
            || !scope.view_path.is_empty()
            || self.pins.is_some()
            || !scope.alter_targets.is_empty()
            || !scope.free_args.is_empty()
            || !child.children.is_empty()
            || child.used_random_draw
        {
            return Ok(self.render(child, outer, scope, definition)?.multiplier);
        }
        // A pre-bound array cell can have a plain, literal RC body. Its
        // primitive names are still checked on the first rendering and the
        // native reader still binds each call to the actual terminals.
        let literal_rc = self.layout.is_some()
            && scope.multiplier == 1.
            && scope.pending_m.is_none()
            && scope.overrides.is_empty()
            && child.params.defs.is_empty()
            && child.changes.is_empty()
            && !child.lines.is_empty()
            && child.lines.iter().all(|line| {
                let (cmd, args) = split(&line.text);
                if !cmd.starts_with(['c', 'C', 'r', 'R']) || args.contains(['=', ',', '(', ')']) {
                    return false;
                }
                let mut fields = args.split_whitespace();
                let Some(value) = fields.nth(2) else {
                    return false;
                };
                fields.next().is_none()
                    && value.parse::<f64>().is_ok_and(f64::is_finite)
                    && Frame::declaration(outer, &lowercase(value)).is_none()
                    && !dialect_expression(args)
                    && !behavioral_resistance(args)
            });
        // A PEX cell commonly calls a MOS wrapper declared alongside it.
        // These calls share a lexical definition but only those from the
        // same caller share inherited values. Replay pure leaf bodies only,
        // leaving multiplier bookkeeping and per-call shadow diagnostics
        // to the full renderer.
        if !literal_rc
            && caller != outer.last().unwrap().scope.path
            && (self.layout.is_none()
                || child.bin_plan.is_none()
                || !child.fold_checks().sky
                || scope.multiplier != 1.
                || scope.pending_m.is_some()
                || child
                    .params
                    .defs
                    .keys()
                    .chain(scope.overrides.keys())
                    .any(|name| scope.env.contains_key(name)))
        {
            return Ok(self.render(child, outer, scope, definition)?.multiplier);
        }
        let parent = outer.last().unwrap().definitions;
        let key = WrapperKey {
            caller: caller.to_owned(),
            master: child.name.to_ascii_lowercase(),
            arguments: scope
                .overrides
                .iter()
                .map(|(k, v)| (k.clone(), v.to_bits()))
                .collect(),
            pending_m: scope.pending_m.as_ref().map(|m| m.value.to_bits()),
            multiplier: scope.multiplier.to_bits(),
            tnom: scope.tnom.to_bits(),
            local_tnom: scope.local_tnom,
            includes: self.includes.iter().map(|(site, _)| site.clone()).collect(),
        };
        {
            let defs = parent.borrow();
            if let Some(first) = defs.wrappers.get(&key) {
                #[cfg(test)]
                {
                    self.router.wrapper_hits += 1;
                }
                let body = &defs.lines[first.body.clone()];
                self.router.repeat_models(
                    self.model_cache.as_mut(),
                    &first.id,
                    &first.path,
                    &scope.definition,
                    &scope.path,
                    body,
                );
                self.bins.repeat(&first.id, scope.definition, scope.path);
                definition.extend_from_slice(body);
                return Ok(first.multiplier);
            }
        }

        let id = scope.definition.clone();
        let path = scope.path.clone();
        let rendered = self.render(child, outer, scope, definition)?;
        if rendered.reusable || literal_rc {
            // The caller appends this definition next. Borrow just its body
            // on hits so the header and .ends always retain the new call site.
            let mut defs = parent.borrow_mut();
            let start = defs.lines.len();
            defs.wrappers.insert(
                key,
                Wrapper {
                    id,
                    path,
                    body: start + 1..start + definition.len(),
                    multiplier: rendered.multiplier,
                },
            );
        }
        Ok(rendered.multiplier)
    }
}

impl ModelRouter {
    // Both inline and late-selected models keep their original source.
    // Qualify only model keys, never substitute names in the rendered text.
    pub(super) fn repeat_models(
        &mut self,
        mut cache: Option<&mut ModelCache>,
        first: &str,
        prefix: &str,
        id: &str,
        path: &str,
        lines: &[SpiceLine],
    ) {
        let new_prefix = OnceCell::new();
        for line in lines {
            let (cmd, args) = split(&line.text);
            if !cmd.eq_ignore_ascii_case(".model") {
                continue;
            }
            let name = lowercase(split(args).0);
            let local = zams_solve::escape_spice_name(&name);
            let original = format!("{prefix}.{local}");
            if let Some(compiled) = self.compiled.get(&original) {
                self.compiled
                    .insert(format!("{path}.{local}"), compiled.clone());
            }
            if let Some(card) = self.cards.get(&original) {
                self.cards.insert(format!("{path}.{local}"), card.clone());
            }
            if let Some(&tnom) = self.probe_tnom.get(&original) {
                self.probe_tnom.insert(format!("{path}.{local}"), tnom);
            }
            if let Some(cache) = &mut cache {
                if let Some(mut inputs) = cache
                    .definitions
                    .get(first)
                    .and_then(|m| m.get(name.as_ref()))
                    .cloned()
                {
                    inputs.name.prefix =
                        Some(new_prefix.get_or_init(|| Rc::<str>::from(path)).clone());
                    cache
                        .definitions
                        .entry(id.into())
                        .or_default()
                        .insert(inputs.name.local.clone(), inputs);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn elaborate(path: &Path) -> Result<SpiceDeck> {
        let cards = Cards::load(path)?;
        Ok(Template::new(&cards, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0)
    }

    #[test]
    fn comma_separated_globals_match_reachable_subcircuit_devices() -> Result<()> {
        for (card, names) in [
            (".global Rail,V.DD", ["rail", "v.dd"]),
            (".global a, b", ["a", "b"]),
            (".global a ,b", ["a", "b"]),
            (".GLOBAL ,0,,a, Gnd, b,", ["a", "b"]),
        ] {
            let resistor = format!("R1 {} {} 1k", names[0], names[1]);
            let lines =
                [card, ".subckt cell p", &resistor, ".ends", "X1 in cell"].map(|text| SpiceLine {
                    text: text.into(),
                    source: None,
                });
            assert_eq!(
                global_nodes(&lines),
                BTreeSet::from(names.map(String::from))
            );
            for name in names {
                let found = global_node_devices(&lines, name)?;
                assert_eq!(found.devices.len(), 1, "{card}: {name}");
                assert_eq!(found.devices[0].1.text, resistor);
            }
        }
        Ok(())
    }

    #[test]
    fn vbic_uses_mfactor_for_device_and_inherited_copies() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("vbic.sp");
        std::fs::write(
            &path,
            "parallel VBIC devices
.model dut VBiC13_4T
N1 c b 0 0 dut m=2
.subckt cell c b
N2 c b 0 0 dut m=1
.ends
X1 c b cell m=3",
        )?;
        let deck = elaborate(&path)?;
        let [direct, nested] = deck.elements() else {
            panic!("expected two VBIC devices")
        };
        for (device, copies) in [(direct, 2.), (nested, 3.)] {
            assert_eq!(device.args[..2], ["dut", "$mfactor"]);
            assert_eq!(device.args[2].parse::<f64>()?, copies);
        }
        Ok(())
    }

    #[test]
    fn routed_vbic_keeps_area_separate_from_explicit_copies() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("bipolar.sp");
        std::fs::write(
            &path,
            "routed VBIC
.model dut npn level=8
.subckt cell c b
Q1 c b 0 0 dut dtemp=0 m=1
Q2 (c b 0 0) dut 2 M=2
.model dut npn level=9
.ends
X1 c b cell m=3
Q3 c b 0 0 dut m=2",
        )?;
        let deck = elaborate(&path)?;
        let params = |name| -> Result<Env> {
            let device = deck.elements().iter().find(|e| e.name == name).unwrap();
            device.args[1..]
                .as_chunks::<2>()
                .0
                .iter()
                .map(|[k, v]| Ok((k.clone(), v.parse()?)))
                .collect()
        };
        let q1 = params("x1.nq1")?;
        assert_eq!(q1["$mfactor"], 3.);
        assert!(!q1.contains_key("m"));
        let q2 = params("x1.nq2")?;
        // Local area, explicit copies and inherited copies each enter once.
        assert_eq!(q2["$mfactor"], 2. * 2. * 3.);
        assert!(!q2.contains_key("m"));
        let q3 = params("nq3")?;
        assert_eq!(q3["m"], 2.);
        assert!(!q3.contains_key("$mfactor"));
        // An invalid area must not be hidden by a second negative factor.
        std::fs::write(
            &path,
            "VBIC\n.model dut npn level=9\nQ1 c b 0 0 dut area=-2 m=-2",
        )?;
        let error = elaborate(&path).expect_err("negative area").to_string();
        assert!(
            error.contains("VBIC area must be finite and positive"),
            "{error}"
        );
        Ok(())
    }

    fn check_error(body: &str, line: usize, reason: &str) -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("calls.sp");
        std::fs::write(&path, format!("calls\n{body}"))?;
        let expected = format!("{}:{line}: {reason}", path.display());
        for result in [elaborate(&path), parse_spice_file(&path)] {
            let error = result.expect_err("invalid subcircuit").to_string();
            assert!(error.ends_with(&expected), "{error}");
        }
        Ok(())
    }

    #[test]
    fn direct_duplicate_check_uses_only_expanded_instances() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("duplicate.sp");
        let body = "duplicate\n.subckt cell p\nRload p 0 1k\nrLOAD p 0 2k\n.ends";
        std::fs::write(&path, format!("{body}\nRok n 0 1k"))?;
        assert_eq!(parse_spice_file(&path)?.elements().len(), 1);

        std::fs::write(&path, format!("{body}\nXfirst n cell\nXsecond n cell"))?;
        let err = parse_spice_file(&path).unwrap_err().to_string();
        let file = path.display();
        assert_eq!(err, format!("{file}:4: duplicate resistor xfirst.rload in the same scope (first defined at {file}:3)"));
        Ok(())
    }

    #[test]
    fn bound_waveform_error_keeps_instance_and_definition_line() -> Result<()> {
        for prefix in ["", ".if 1\n"] {
            let end = if prefix.is_empty() { "" } else { "\n.endif" };
            check_error(
                &format!(".subckt cell p width=1\nIp p 0 PuLsE(0 1 0 1 1 {{width}} 4)\n.ends\n{prefix}Xok n cell\nXbad n cell width=-1{end}"),
                3,
                "invalid independent source xbad.ip (PULSE): pulse width (PW) must be nonnegative",
            )?;
        }
        Ok(())
    }

    #[test]
    fn direct_recursion_reports_the_closing_call() -> Result<()> {
        for call in ["Xtop n Cell", ".if 1\nXtop n Cell\n.endif"] {
            check_error(
                &format!(".subckt CELL p\nXSelf p cell\n.ends\n{call}"),
                3,
                "xself: recursive subcircuit cycle: cell -> cell",
            )?;
        }
        Ok(())
    }

    #[test]
    fn mutual_recursion_reports_only_the_cycle() -> Result<()> {
        for call in ["Xtop n wrapper", ".if 1\nXtop n wrapper\n.endif"] {
            check_error(
                &format!(
                    "{call}\n.subckt wrapper p\nXfirst p A\n.ends\n.subckt a p\nXnext p B\n.ends\n.subckt B p\nXback p a\n.ends"
                ),
                call.lines().count() + 9,
                "xback: recursive subcircuit cycle: a -> b -> a",
            )?;
        }
        Ok(())
    }

    #[test]
    fn undefined_subcircuit_points_to_the_instance() -> Result<()> {
        for call in ["Xtop n wrapper", ".if 1\nXtop n wrapper\n.endif"] {
            check_error(
                &format!(".subckt wrapper p\nXbad (p,0) Missing params: gain=2\n.ends\n{call}"),
                3,
                "xbad: unknown subcircuit missing",
            )?;
        }
        check_error(
            ".subckt cell p\n.ends\nXbad n cell 2",
            4,
            "xbad: extra positional argument after cell, expected name=value",
        )
    }

    #[test]
    fn precheck_defers_top_level_guards_that_need_bindings() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("guard.sp");
        std::fs::write(
            &path,
            "guard
.func abs(x) 0
.param enabled=1
.if abs(1)
Xbad n missing
.elseif enabled
Rload n 0 42
.else
Xunused n missing
.endif",
        )?;
        assert_eq!(elaborate(&path)?.elements()[0].name, "rload");
        Ok(())
    }

    #[test]
    fn provisional_recursion_does_not_hide_a_later_temperature() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("guard.sp");
        std::fs::write(
            &path,
            "guard
.subckt cell p
.if temper < 30
Xloop p cell
.endif
Xset setter
Rload p 0 42
.ends
.subckt setter
.temp 50
.ends
Xtop n cell",
        )?;
        let deck = elaborate(&path)?;
        assert_eq!(deck.parameters["temper"], 50.);
        assert_eq!(deck.elements()[0].name, "xtop.rload");
        Ok(())
    }

    #[test]
    fn duplicate_in_one_lexical_scope_reports_both_headers() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("duplicate.sp");
        std::fs::write(
            &path,
            "duplicate
.subckt parent p
.subckt Leaf(p)
Rfirst p 0 42
.ends
.SUBCKT leaf p
Xloop p leaf
.subckt nested p
Xbad p missing
.ends
Xinner p nested
.ends
Xload p leaf
.ends
Xtop n parent",
        )?;
        let cards = Cards::load(&path)?;
        assert_eq!(
            duplicate(&cards.lines[4], "leaf", cards.lines[1].source.as_ref()),
            format!(
                "{0}:6: duplicate .subckt leaf in the same scope (first defined at {0}:3), keeping first definition",
                path.display()
            )
        );
        for deck in [elaborate(&path)?, parse_spice_file(&path)?] {
            assert_eq!(deck.elements().len(), 1);
            assert_eq!(deck.elements()[0].name, "xtop.xload.rfirst");
        }
        Ok(())
    }

    #[test]
    fn nested_shadowing_and_repeated_siblings_are_legal() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("shadow.sp");
        for guard in ["", ".if 0\nXunused p missing\nXloop p cell\n.endif"] {
            std::fs::write(
                &path,
                format!(
                    "shadow
.subckt Cell p
Xone p CELL
Xtwo p cell
.subckt cell p
{guard}
Rload p 0 42
.ends
.ends
Xtop n cell"
                ),
            )?;
            for deck in [elaborate(&path)?, parse_spice_file(&path)?] {
                let elements = deck.elements();
                assert_eq!(elements.len(), 2);
                assert_eq!(elements[0].name, "xtop.xone.rload");
                assert_eq!(elements[1].name, "xtop.xtwo.rload");
            }
        }
        Ok(())
    }

    #[test]
    fn nested_master_shadowing_ends_at_the_enclosing_ends() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("local.sp");
        std::fs::write(
            &path,
            "local and global masters
.subckt wrapper p scale=2
Xinner p leaf
.subckt Leaf a
Rlocal a 0 {scale*3}
.ends
.ends
.subckt leaf a
Rglobal a 0 11
.ends
Xfirst n wrapper scale=5
Xoutside m LEAF
Xlast k wrapper",
        )?;
        for deck in [elaborate(&path)?, parse_spice_file(&path)?] {
            let elements = deck.elements();
            assert_eq!(elements.len(), 3);
            for (element, (name, value)) in elements.iter().zip([
                ("xfirst.xinner.rlocal", "15"),
                ("xoutside.rglobal", "11"),
                ("xlast.xinner.rlocal", "6"),
            ]) {
                assert_eq!(element.name, name);
                assert_eq!(element.args, [value], "{name}");
            }
        }
        Ok(())
    }

    #[test]
    fn deep_forward_calls_and_long_path_to_a_cycle() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("chain.sp");
        let mut body = String::from("Xtop n c0\n");
        for i in 0..4096 {
            if i == 128 {
                std::fs::write(
                    &path,
                    format!("chain\n{body}.subckt c128 p\nR1 p 0 1\n.ends"),
                )?;
                assert_eq!(elaborate(&path)?.elements().len(), 1);
            }
            writeln!(body, ".subckt c{i} p\nXnext p c{}\n.ends", i + 1)?;
        }
        body.push_str(".subckt c4096 p\nXend p c4095\n.ends");
        let reason = "xend: recursive subcircuit cycle: c4095 -> c4096 -> c4095";
        check_error(&body, 4096 * 3 + 4, reason)?;
        let guarded = body.replacen(
            "Xtop n c0",
            ".if 0\nXunused n missing\n.else\nXtop n c0\n.endif",
            1,
        );
        check_error(&guarded, 4096 * 3 + 8, reason)
    }
}

#[cfg(test)]
mod fanout_tests {
    use super::*;

    // Each level calls the previous one twice, 2^(levels+1)-1 instances in all.
    fn tree(levels: usize, guard: bool) -> String {
        let mut src = String::from("title\nV1 a 0 1\n.subckt c0 a b q0=1\nR1 a b 1k\n.ends\n");
        for i in 1..=levels {
            let c = i - 1;
            // Distinct names avoid a collision warning per instance.
            let (open, close) = if guard {
                (format!(".if (q{i}>0)\n"), ".endif\n")
            } else {
                Default::default()
            };
            src += &format!(
                ".subckt c{i} a b q{i}=1\n{open}x1 a b c{c} q{c}={{q{i}+1}}\nX2 a b C{c} q{c}={{q{i}+2}}\n{close}.ends\n"
            );
        }
        src + &format!("x0 a 0 c{levels}\n")
    }

    fn load(src: &str) -> Result<SpiceDeck> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("deck.sp");
        std::fs::write(&path, src)?;
        parse_spice_file(&path)
    }

    fn check(src: &str) -> Result<()> {
        let lines: Vec<_> = src
            .lines()
            .skip(1)
            .map(|text| SpiceLine {
                text: text.into(),
                source: None,
            })
            .collect();
        check_calls(&lines)
    }

    #[test]
    fn exponential_subckt_trees_are_rejected() {
        // Guards depend on each instance, so only expansion can count them.
        for guard in [false, true] {
            let error = load(&tree(30, guard)).unwrap_err().to_string();
            assert!(
                error.ends_with(
                    "x2: hierarchy exceeds the expansion limit of 1048576 subcircuit instances"
                ),
                "{error}"
            );
            assert_eq!(error.matches("deck.sp:").count(), 1, "{error}");
        }
    }

    #[test]
    fn instance_limit_is_exact_and_ignores_uncalled_cells() -> Result<()> {
        // A tree of 2^20-1 instances leaves room for exactly one more.
        let src = tree(19, false);
        check(&src)?;
        check(&format!("{src}x1 a 0 c0\n"))?;
        assert!(check(&format!("{src}x1 a 0 c0\nx2 a 0 c0\n")).is_err());
        check(&tree(30, false).replace("x0 a 0 c30\n", "x0 a 0 c3\n"))?;
        load(&tree(8, true))?;
        Ok(())
    }

    #[test]
    fn cycles_take_precedence_over_the_instance_limit() {
        let src = tree(30, false).replace("R1 a b 1k\n", "R1 a b 1k\nx1 a b c30\n");
        let error = check(&src).unwrap_err().to_string();
        assert!(error.contains("recursive subcircuit cycle"), "{error}");
    }
}
