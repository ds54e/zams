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
    parent: Option<usize>,
    children: HashMap<Cow<'a, str>, usize>,
    calls: Vec<&'a SpiceLine>,
    active: Option<usize>,
    done: bool,
    // Longest chain of calls below this cell, including shared descendants.
    depth: usize,
}

fn resolve_master(cells: &[Cell<'_>], scope: usize, name: &str) -> Option<usize> {
    std::iter::successors(Some(scope), |&i| cells[i].parent)
        .find_map(|i| cells[i].children.get(name).copied())
}

// Collect definitions before looking up calls, including forward references.
fn index_calls(lines: &[SpiceLine]) -> Result<Option<Vec<Cell<'_>>>> {
    if !lines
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
        } else if cmd.starts_with(['.', 'x', 'X']) {
            let selected = select_condition(&mut conditions, &lowercase(cmd), || {
                // A .func declaration can shadow even a built-in function.
                if scope != 0 || function_calls(args).any(|name| !name.is_empty()) {
                    return Ok(None);
                }
                Ok(Expr::parse(args)
                    .and_then(|expr| expr.constant_value())
                    .ok())
            })
            .map_err(|e| located(line, e))?;
            if selected == Some(true) && cmd.starts_with(['x', 'X']) {
                cells[scope].calls.push(line);
            }
        }
    }

    Ok(Some(cells))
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
        let Some(cells) = index_calls(lines)? else {
            return Ok(Self::default());
        };
        let mut calls = Vec::with_capacity(cells.len());
        for (scope, cell) in cells.iter().enumerate() {
            let mut instances = HashMap::new();
            for line in &cell.calls {
                let (cmd, args) = split(&line.text);
                let (mut pos, _) = parse_header(args, lowercase, false)?;
                if let Some(target) = pos
                    .pop()
                    .and_then(|name| resolve_master(&cells, scope, &name))
                {
                    let name = zams_solve::escape_spice_name(&lowercase(cmd)).into_owned();
                    instances.insert(name, (target, cells[target].parent.unwrap()));
                }
            }
            calls.push(instances);
        }
        Ok(Self { calls })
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

// Check reachable calls before either recursive elaborator starts expanding
// instances. Leave instance-dependent guards and late binding to Expansion::render.
pub(super) fn check_calls(lines: &[SpiceLine]) -> Result<()> {
    let Some(mut cells) = index_calls(lines)? else {
        return Ok(());
    };
    // Finish a definition once, even if many siblings share it. Only an
    // edge to a definition on the current path closes a cycle.
    // The native reader also expands recursively. Remember the first depth
    // violation, but finish the iterative walk so a cycle takes precedence.
    let mut too_deep = None;
    let mut path = vec![(0usize, Cow::Borrowed(""), 0usize)];
    while let Some((scope, _, next)) = path.last_mut() {
        let cell = &mut cells[*scope];
        let Some(&line) = cell.calls.get(*next) else {
            cell.active = None;
            cell.done = true;
            let depth = cell.depth;
            path.pop();
            if let Some(&(parent, _, _)) = path.last() {
                cells[parent].depth = cells[parent].depth.max(depth + 1);
            }
            continue;
        };
        *next += 1;
        let (cmd, args) = split(&line.text);
        let error = |message: String| located(line, format!("{}: {message}", lowercase(cmd)));
        let (mut pos, _) =
            parse_header(args, lowercase, false).map_err(|e| error(e.to_string()))?;
        let sub = pos
            .pop()
            .ok_or_else(|| error("missing subcircuit name".into()))?;
        let find = |name: &str| resolve_master(&cells, *scope, name);
        let child = find(&sub).ok_or_else(|| {
            error(unknown(&sub, &pos, |name| {
                let header = cells[find(name)?].opening?;
                Some(subckt_header(split(&header.text).1).ok()?.1.len())
            }))
        })?;
        if let Some(start) = cells[child].active {
            let names = path[start..].iter().map(|(_, name, _)| name.as_ref());
            return Err(error(cycle(names, &sub)).into());
        }
        let parent = *scope;
        if path.len() + cells[child].depth > MAX_INSTANCE_DEPTH && too_deep.is_none() {
            too_deep = Some(error(instance_depth_error()));
        }
        if cells[child].done {
            cells[parent].depth = cells[parent].depth.max(cells[child].depth + 1);
        } else {
            cells[child].active = Some(path.len());
            path.push((child, sub, 0));
        }
    }
    if let Some(error) = too_deep {
        return Err(error.into());
    }
    Ok(())
}

// A frame owns exactly one set of lexical parameters, functions and child
// definitions. Its canonical master name therefore identifies the definition
// even when a sibling caller shadows that name. Keep call-specific options
// and the active include chain (cycle diagnostics) in the key.
#[derive(Hash, PartialEq, Eq)]
struct WrapperKey {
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

// Test the selected body, including any deferred includes. Only MOS cards
// and model declarations have no other instance-specific effects to replay.
pub(super) fn mos_wrapper(lines: &[&SpiceLine]) -> bool {
    let mut mos = false;
    for line in lines {
        let cmd = normalize_noise(split(&line.text).0);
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
        if self.model_cache.is_none()
            || !scope.view_path.is_empty()
            || self.pins.is_some()
            || !scope.alter_targets.is_empty()
            || !child.children.is_empty()
            || child.used_random_draw
        {
            return Ok(self.render(child, outer, scope, definition)?.multiplier);
        }
        let parent = outer.last().unwrap().definitions;
        let key = WrapperKey {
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
        if rendered.reusable {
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
            if let Some(card) = self.cards.get(&original) {
                let qualified = format!("{path}.{local}");
                if let Some(compiled) = self.compiled.get(&original) {
                    self.compiled.insert(qualified.clone(), compiled.clone());
                }
                self.cards.insert(qualified, card.clone());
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
        assert_eq!(err, format!("{file}:4: duplicate subcircuit instance xfirst.rload in the same scope (first defined at {file}:3)"));
        Ok(())
    }

    #[test]
    fn bound_waveform_error_keeps_instance_and_definition_line() -> Result<()> {
        for prefix in ["", ".if 1\n"] {
            let end = if prefix.is_empty() { "" } else { "\n.endif" };
            check_error(
                &format!(".subckt cell p width=1\nIp p 0 PuLsE(0 1 0 1 1 {{width}} 4)\n.ends\n{prefix}Xok n cell\nXbad n cell width=-1{end}"),
                3,
                "invalid independent source xbad.ip (PULSE): pulse width (PW) must be nonnegative and must not exceed the period (PER)",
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
