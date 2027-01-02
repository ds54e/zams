//! Resolve only the instance paths requested by the map. Keep the actual
//! expressions in SV, including concatenations, selects and parameter overrides.
use super::{
    after_header_imports_and_parameters, after_parameters, boundary, check_module, sv_name,
    BTreeMap, BTreeSet, Checked, Mappings, Result,
};
use std::rc::Rc;

pub(super) type Words<'a> = &'a [&'a str];

pub(super) struct Leaf<'a> {
    module: &'a str,
    actuals: Words<'a>,
    pub overridden: bool,
}

impl Leaf<'_> {
    // Directions in the map are from the digital side. Reverse the
    // declaration for inference and the expectation for explicit pins.
    pub fn directions<'a>(
        &self,
        name: &str,
        actual: &'a str,
        expected: &'a str,
    ) -> Result<(&'a str, &'a str)> {
        let reverse = |direction| match direction {
            "input" => Ok("output"),
            "output" => Ok("input"),
            _ => Err(format!(
                "expected input or output on analog port {}.{name}",
                self.module
            )),
        };
        if expected.is_empty() {
            Ok((reverse(actual)?, expected))
        } else {
            Ok((actual, reverse(expected)?))
        }
    }

    pub fn check_connection(&self, name: &str, position: usize) -> Result<()> {
        let mut args = self.actuals;
        let mut index = 0;
        let mut connected = None;
        let mut wildcard = false;
        let named = args.starts_with(&["."]);
        while !args.is_empty() {
            let comma = boundary(args, &[","]);
            let arg = &args[..comma];
            if arg.starts_with(&["."]) != named {
                return Err(format!("mixed named and positional connections for {name}").into());
            }
            match arg {
                [".", "*"] if wildcard => return Err("duplicate wildcard connection".into()),
                [".", "*"] => wildcard = true,
                [".", pin, tail @ ..] if sv_name(pin) == name => {
                    let present = match tail {
                        [] => true, // implicit .pin
                        ["(", expr @ .., ")"] => !expr.is_empty(),
                        _ => return Err(format!("invalid connection for {name}").into()),
                    };
                    if connected.replace(present).is_some() {
                        return Err(format!("duplicate connection for {name}").into());
                    }
                }
                [".", ..] => (),
                _ if index == position => connected = Some(!arg.is_empty()),
                _ => (),
            }
            index += 1;
            args = args.get(comma + 1..).unwrap_or_default();
        }
        if !connected.unwrap_or(wildcard) {
            return Err(format!("unconnected analog port {name}").into());
        }
        Ok(())
    }
}

// A duplicate definition is ambiguous even if its first header happens to fit.
pub(super) fn modules(mut words: Words<'_>) -> BTreeMap<&str, Option<Words<'_>>> {
    let mut modules = BTreeMap::new();
    while let Some(start) = words
        .iter()
        .position(|w| matches!(*w, "module" | "macromodule"))
    {
        words = &words[start..];
        let Some(end) = words.iter().position(|w| *w == "endmodule") else {
            break;
        };
        let decl = &words[..=end];
        let name = match decl {
            [_, "static" | "automatic", name, ..] | [_, name, ..] => *name,
            _ => break,
        };
        modules
            .entry(sv_name(name))
            .and_modify(|m| *m = None)
            .or_insert(Some(decl));
        words = &words[end + 1..];
    }
    modules
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Scope {
    // Port lowering needs unconditional items outside generate regions.
    Items,
    // A generate region does not introduce a scope of its own.
    Observe,
    Elaboration,
}

pub(super) fn elaboration_tasks(words: Words<'_>) -> impl Iterator<Item = usize> + '_ {
    scope_tokens(words, Scope::Elaboration).filter(|&i| matches!(words[i], "$error" | "$fatal"))
}

// A null assertion action ends at the semicolon. An immediate "else"
// after the condition already starts the failure action.
fn has_pass_action(tail: Words<'_>) -> bool {
    let Some(condition) = tail.get(boundary(tail, &["("]) + 1..) else {
        return false;
    };
    matches!(condition.get(boundary(condition, &[")"]) + 1), Some(&word) if !matches!(word, ";" | "else"))
}

pub(super) fn scope_tokens(body: Words<'_>, scope: Scope) -> impl Iterator<Item = usize> + '_ {
    let observe = scope == Scope::Observe;
    let mut depth = 0usize;
    let mut skip_until = None;
    let mut classes = 0usize;
    let mut procedure = false;
    let mut pending_else = 0usize;
    (0..body.len()).filter(move |&i| {
        let prefix = &body[..i];
        // A task can contain e.g. "wait fork" or "disable fork". Its
        // procedural keywords must not change the enclosing scope's depth.
        if let Some(end) = skip_until {
            if body[i] == end {
                skip_until = None;
            }
            return false;
        }
        // Classes can nest and contain method prototypes without bodies.
        if body[i] == "class" && !prefix.ends_with(&["typedef"]) {
            classes += 1;
        }
        if classes != 0 {
            if body[i] == "endclass" {
                classes -= 1;
            }
            return false;
        }
        let outer = depth == 0;
        match body[i] {
            "function" | "task"
                if !matches!(
                    prefix,
                    [.., "extern"]
                        | [.., "import" | "export", _]
                        | [.., "import", _, "pure" | "context"]
                ) =>
            {
                skip_until = Some(if body[i] == "function" {
                    "endfunction"
                } else {
                    "endtask"
                });
                return false;
            }
            "property" | "sequence" | "specify" | "covergroup" if item_start(prefix) => {
                skip_until = Some(match body[i] {
                    "property" => "endproperty",
                    "sequence" => "endsequence",
                    "specify" => "endspecify",
                    _ => "endgroup",
                });
                return false;
            }
            "fork" if matches!(prefix.last(), Some(&("wait" | "disable"))) => (),
            "generate" if scope == Scope::Items => depth += 1,
            "endgenerate" if scope == Scope::Items => depth = depth.saturating_sub(1),
            "module" | "macromodule" | "package" if observe => depth += 1,
            "endmodule" | "endpackage" if observe => depth = depth.saturating_sub(1),
            // Descend into generate blocks, leaving procedural statements
            // (including assertion actions and single-line bodies) alone.
            "initial" | "final" | "always" | "always_comb" | "always_ff" | "always_latch"
            | "assert" | "assume" | "cover" | "expect"
                if scope == Scope::Elaboration =>
            {
                procedure = true;
                if outer
                    && matches!(body[i], "assert" | "assume" | "expect")
                    && has_pass_action(&body[i + 1..])
                {
                    pending_else += 1;
                }
            }
            "if" if procedure && outer => pending_else += 1,
            "begin" | "case" if scope == Scope::Elaboration && !procedure => (),
            "(" if procedure => depth += 1,
            ")" if procedure => depth = depth.saturating_sub(1),
            // A case-generate selects a block without adding a path segment.
            "case" if observe && outer && item_start(prefix) => (),
            "begin" | "case" | "casez" | "casex" | "fork" | "{" => depth += 1,
            "end" | "endcase" | "join" | "join_any" | "join_none" | "}" => {
                depth = depth.saturating_sub(1)
            }
            _ => (),
        }
        if procedure
            && depth == 0
            && matches!(
                body[i],
                ";" | "end" | "endcase" | "join" | "join_any" | "join_none"
            )
        {
            let tail = &body[i + 1..];
            // Only an unmatched conditional in the unbraced procedure
            // can claim this else. Otherwise it belongs to a generate-if.
            procedure = pending_else > 0 && matches!(tail, ["else", ..] | [":", _, "else", ..]);
            if procedure {
                pending_else -= 1;
            } else {
                pending_else = 0;
            }
        }
        outer && !procedure
    })
}

fn item_start(prefix: Words<'_>) -> bool {
    let prefix = match prefix {
        [unlabelled @ .., ":", _] => unlabelled,
        _ => prefix,
    };
    matches!(
        prefix,
        [] | [
            ..,
            ";" | "end"
                | "endcase"
                | "generate"
                | "endgenerate"
                | "endfunction"
                | "endtask"
                | "endclass"
                | "endproperty"
                | "endsequence"
                | "endspecify"
                | "endgroup"
                | "join"
                | "join_none"
                | "join_any"
        ]
    )
}

pub(super) fn module_items(body: Words<'_>) -> impl Iterator<Item = usize> + '_ {
    item_indices(body, false)
}

fn item_indices(body: Words<'_>, observe: bool) -> impl Iterator<Item = usize> + '_ {
    let scope = if observe {
        Scope::Observe
    } else {
        Scope::Items
    };
    scope_tokens(body, scope).filter(|&i| item_start(&body[..i]))
}

pub(super) fn module_parts<'a>(decl: Words<'a>) -> Result<(Words<'a>, Words<'a>, Words<'a>)> {
    let header = match decl {
        [_, "static" | "automatic", _, tail @ ..] | [_, _, tail @ ..] => tail,
        _ => return Err("invalid module declaration".into()),
    };
    let remaining = after_header_imports_and_parameters(header);
    let (imports, header) = header.split_at(header.len() - remaining.len());
    let (ports, body) = header.split_at(boundary(header, &[";"]));
    let ports = match ports {
        ["(", ports @ .., ")"] => ports,
        _ => &[],
    };
    Ok((imports, ports, body))
}

// Only unconditional module-scope instances have a simple, stable path.
// Do not mistake a procedure, an inactive generate arm or an array for one.
fn child<'a>(
    decl: Words<'a>,
    name: &str,
    modules: &BTreeMap<&str, Option<Words<'a>>>,
) -> Result<Leaf<'a>> {
    let (_, _, body) = module_parts(decl)?;
    child_in_body(body, name, modules, false)
}

fn child_in_body<'a>(
    body: Words<'a>,
    name: &str,
    modules: &BTreeMap<&str, Option<Words<'a>>>,
    observe: bool,
) -> Result<Leaf<'a>> {
    let mut found = None;
    for i in item_indices(body, observe) {
        let word = body[i];
        if !modules.contains_key(sv_name(word)) {
            continue;
        }
        let rest = &body[i + 1..];
        let mut instances = after_parameters(rest);
        while let [instance, "(", args @ ..] = instances {
            let end = boundary(args, &[")"]);
            let Some([delimiter @ ("," | ";"), tail @ ..]) = args.get(end + 1..) else {
                break;
            };
            if sv_name(instance) == name {
                let leaf = Leaf {
                    module: sv_name(word),
                    actuals: &args[..end],
                    overridden: rest.starts_with(&["#"]),
                };
                if found.replace(leaf).is_some() {
                    return Err(format!("ambiguous instance {name}").into());
                }
            }
            if *delimiter == ";" {
                break;
            }
            instances = tail;
        }
    }
    found.ok_or_else(|| format!("missing or unsupported module instance {name}").into())
}

#[derive(Clone)]
pub(super) enum SignalType<'a> {
    Implicit,
    Logic,
    Packed(Words<'a>, Option<&'a str>),
    Real,
    Array,
    Aggregate(Rc<BTreeMap<&'a str, SignalType<'a>>>, bool),
}

// The empty qualifier denotes a name visible without a package prefix.
pub(super) type Types<'a> = BTreeMap<(&'a str, &'a str), SignalType<'a>>;

fn data_type<'a>(prefix: Words<'a>, types: &Types<'a>) -> Option<SignalType<'a>> {
    if matches!(prefix, ["input" | "output" | "inout"]) {
        return Some(SignalType::Implicit);
    }
    let mut kind = None;
    for (i, &word) in prefix.iter().enumerate() {
        match word {
            "[" if super::logic_kind(&prefix[..i]) => {
                return Some(SignalType::Packed(&prefix[i..], None));
            }
            "[" | "=" => break,
            "enum" => {
                let base = &prefix[i + 1..];
                return data_type(&base[..boundary(base, &["{"])], types)
                    .or(Some(SignalType::Logic));
            }
            "struct" | "union" => {
                let tail = &prefix[i..];
                let fields = tail.get(boundary(tail, &["{"]) + 1..)?;
                // A module using this struct can shadow a field's typedef.
                // Resolve the fields while their declaring scope is visible.
                let members = declarations(&fields[..boundary(fields, &["}"])])
                    .flat_map(|item| signals(item, types))
                    .collect();
                return Some(SignalType::Aggregate(
                    Rc::new(members),
                    tail.get(1) == Some(&"packed"),
                ));
            }
            "real" | "realtime" => return Some(SignalType::Real),
            "input" | "output" | "inout" | "integer" | "int" | "byte" | "shortint" | "longint"
            | "time" | "parameter" | "localparam" => kind = Some(SignalType::Logic),
            w if super::logic_kind(&[w]) => kind = Some(SignalType::Logic),
            "const" | "static" | "automatic" | "packed" => (),
            w => {
                let key = match &prefix[i + 1..] {
                    [":", ":", name, ..] => (w, *name),
                    _ => ("", w),
                };
                return types.get(&key).cloned().or(kind);
            }
        }
    }
    kind
}

// ANSI ports and comma-separated declarators inherit the preceding type.
fn signals<'a, 't>(
    mut list: Words<'a>,
    types: &'t Types<'a>,
) -> impl Iterator<Item = (&'a str, SignalType<'a>)> + 't {
    let mut kind = None;
    std::iter::from_fn(move || {
        while !list.is_empty() {
            let end = boundary(list, &[","]);
            let entry = &list[..end];
            list = list.get(end + 1..).unwrap_or_default();
            let Some(idx) = super::declared_index(entry) else {
                continue;
            };
            if idx != 0 {
                kind = data_type(&entry[..idx], types);
            }
            if let Some(ty) = &kind {
                let ty = if entry.get(idx + 1) == Some(&"[") {
                    SignalType::Array
                } else {
                    ty.clone()
                };
                return Some((sv_name(entry[idx]), ty));
            }
        }
        None
    })
}

fn declarations<'a>(body: Words<'a>) -> impl Iterator<Item = Words<'a>> {
    item_indices(body, true).map(|start| {
        let item = &body[start..];
        &item[..boundary(item, &[";"])]
    })
}

// A wildcard can hide an outer name, but cannot replace a typedef or
// explicit import in this scope. Return the declared name for package exports.
fn add_type<'a>(
    item: Words<'a>,
    types: &mut Types<'a>,
    local: &mut BTreeSet<&'a str>,
) -> Option<&'a str> {
    match item {
        ["typedef", ty @ ..] => {
            let alias = signals(ty, types).next();
            if let Some((name, kind)) = alias {
                local.insert(name);
                types.insert(("", name), kind);
                return Some(name);
            }
        }
        ["import", list @ ..] => {
            for entry in list.split(|word| *word == ",") {
                match entry {
                    [package, ":", ":", "*"] => {
                        let imports: Vec<_> = types
                            .iter()
                            .filter(|&(&(p, _), _)| p == *package)
                            .map(|(&(_, name), ty)| (name, ty.clone()))
                            .collect();
                        for (name, ty) in imports {
                            if !local.contains(name) {
                                types.insert(("", name), ty);
                            }
                        }
                    }
                    [package, ":", ":", symbol] => {
                        if let Some(ty) = types.get(&(package, symbol)).cloned() {
                            local.insert(*symbol);
                            types.insert(("", symbol), ty);
                        }
                    }
                    _ => (),
                }
            }
        }
        _ => (),
    }
    None
}

fn add_types<'a>(items: impl Iterator<Item = Words<'a>>, types: &mut Types<'a>) {
    let mut local = BTreeSet::new();
    for item in items {
        add_type(item, types, &mut local);
    }
}

// Read compilation-unit declarations in source order. A package sees earlier
// typedefs, but only names it declares are available through its qualifier.
fn unit_types(words: Words<'_>) -> Types<'_> {
    let mut types = Types::new();
    let mut local = BTreeSet::new();
    for i in scope_tokens(words, Scope::Observe) {
        let tail = &words[i..];
        match tail {
            ["typedef" | "import", ..] => {
                add_type(&tail[..boundary(tail, &[";"])], &mut types, &mut local);
            }
            ["package", name, body @ ..] => {
                let mut package = types.clone();
                let mut package_local = BTreeSet::new();
                for item in declarations(&body[..boundary(body, &["endpackage"])]) {
                    if let Some(symbol) = add_type(item, &mut package, &mut package_local) {
                        let ty = package.get_mut(&("", symbol)).unwrap();
                        if let SignalType::Packed(_, scope) = ty {
                            scope.get_or_insert(name);
                        }
                        types.insert((name, symbol), ty.clone());
                    }
                }
            }
            _ => (),
        }
    }
    types
}

// Host inputs may name any typedef visible in the selected header.
pub(super) fn host_types<'a>(words: Words<'a>, top: &str) -> Result<Types<'a>> {
    let (imports, _, _) = module_parts(definition(&modules(words), top)?)?;
    let mut types = unit_types(words);
    add_types(declarations(imports), &mut types);
    Ok(types)
}

pub(super) fn block_ends(body: &[&str]) -> BTreeMap<usize, usize> {
    // Match once so each child sees the declarations of its own scope
    // and its ancestors, without leaking aliases across siblings.
    let mut ends = BTreeMap::new();
    let mut blocks = Vec::new();
    for (i, &word) in body.iter().enumerate() {
        if word == "begin" {
            blocks.push(i);
        } else if word == "end" {
            if let Some(start) = blocks.pop() {
                ends.insert(start, i);
            }
        }
    }
    ends
}

// A generate region has no scope of its own. Each begin/end block can
// hide a port in the entire block, including nested blocks. Keep the
// delimiters so an adjacent instance still has its original context.
pub(super) fn visible_to_port<'a>(body: &[&'a str], name: &str) -> Vec<&'a str> {
    let ends = block_ends(body);
    let mut types = Types::new();
    add_types(declarations(body), &mut types);
    let mut parents = Vec::new();
    let mut visible = Vec::with_capacity(body.len());
    let mut i = 0;
    while i < body.len() {
        visible.push(body[i]);
        if let Some(&end) = ends.get(&i) {
            let block = match &body[i + 1..end] {
                [":", _, rest @ ..] => rest,
                rest => rest,
            };
            let mut child = types.clone();
            add_types(declarations(block), &mut child);
            if declares_signal(block, name, &child) {
                visible.push(body[end]);
                i = end;
            } else {
                parents.push(types);
                types = child;
            }
        } else if body[i] == "end" {
            if let Some(parent) = parents.pop() {
                types = parent;
            }
        }
        i += 1;
    }
    visible
}

fn declares_signal(block: Words<'_>, name: &str, types: &Types<'_>) -> bool {
    declarations(block).any(|item| {
        if let [kind, rest @ ..] = item {
            // A net may have an arbitrary user-defined element type.
            if super::net_delay_prefix(&[kind]) {
                return super::sky130::fields(rest)
                    .any(|decl| super::declared_name(decl) == Some(name));
            }
        }
        signals(item, types).any(|(signal, _)| signal == name)
    })
}

fn named_block<'a>(body: Words<'a>, name: &str) -> Result<Option<Words<'a>>> {
    let mut matches = scope_tokens(body, Scope::Observe)
        .filter(|&i| body[i..].starts_with(&["begin", ":", name]));
    let Some(i) = matches.next() else {
        return Ok(None);
    };
    // Only the simulator knows which same-named generate arm is active.
    // Guessing the first could silently coerce logic to real or vice versa.
    if matches.next().is_some() {
        return Err(format!("ambiguous block {name}").into());
    }
    let block = &body[i + 3..];
    let mut depth = 0usize;
    for (i, &word) in block.iter().enumerate() {
        match word {
            "begin" => depth += 1,
            "end" if depth == 0 => return Ok(Some(&block[..i])),
            "end" => depth -= 1,
            _ => (),
        }
    }
    Err(format!("unterminated block {name}").into())
}

// Xezim can accept an instance or a nonexistent member as a one-bit X.
// Keep module, block and aggregate scopes distinct when resolving paths.
pub(super) fn observe(
    words: &[&str],
    top: &str,
    paths: &[(String, String)],
    real: &mut BTreeSet<String>,
) -> Result<()> {
    if paths.is_empty() {
        return Ok(());
    }
    let modules = modules(words);
    let global = unit_types(words);
    for (i, (_, path)) in paths.iter().enumerate() {
        let (mut imports, mut ports, mut body) = module_parts(definition(&modules, top)?)?;
        let mut types = global.clone();
        let missing = || format!("observe.rtl[{i}]: missing or unsupported signal {path}");
        let mut parts = path.split('.').peekable();
        while let Some(part) = parts.next() {
            add_types(declarations(imports).chain(declarations(body)), &mut types);
            // A non-ANSI direction alone (output y;) is a fallback. The
            // type may be declared separately (real y;) in either order.
            let signal = {
                let mut matches = std::iter::once(ports)
                    .chain(declarations(body))
                    .flat_map(|item| signals(item, &types))
                    .filter_map(|(name, kind)| (name == part).then_some(kind));
                match matches.next() {
                    Some(SignalType::Implicit) => Some(matches.next().unwrap_or(SignalType::Logic)),
                    other => other,
                }
            };
            if let Some(mut kind) = signal {
                // Once we find a signal, only its own fields may follow.
                for member in parts {
                    let SignalType::Aggregate(fields, _) = kind else {
                        return Err(missing().into());
                    };
                    kind = fields.get(member).cloned().ok_or_else(missing)?;
                }
                match kind {
                    SignalType::Array => {
                        return Err(format!("observe.rtl[{i}]: array {path}").into())
                    }
                    SignalType::Real => {
                        real.insert(path.clone());
                    }
                    _ => (),
                }
                break;
            }
            if parts.peek().is_none() {
                return Err(missing().into());
            }
            if let Some(block) =
                named_block(body, part).map_err(|e| format!("observe.rtl[{i}]: {e}"))?
            {
                imports = &[];
                ports = &[];
                body = block;
            } else {
                let instance = child_in_body(body, part, &modules, true)
                    .map_err(|e| format!("observe.rtl[{i}]: {e}"))?;
                (imports, ports, body) = module_parts(definition(&modules, instance.module)?)?;
                types.clone_from(&global);
            }
        }
    }
    Ok(())
}

pub(super) fn definition<'a>(
    modules: &BTreeMap<&str, Option<Words<'a>>>,
    name: &str,
) -> Result<Words<'a>> {
    modules
        .get(name)
        .copied()
        .flatten()
        .ok_or_else(|| format!("missing or ambiguous module {name}").into())
}

pub(super) fn check_ports<'a>(
    words: &[&'a str],
    top: &str,
    mapped: &Mappings<'_>,
    udn: &BTreeMap<String, usize>,
    portable: bool,
) -> Result<Checked<'a>> {
    if !mapped.keys().any(|name| name.contains('.')) {
        return check_module(words, top, mapped, udn, portable, None);
    }
    let mut root = Mappings::new();
    let mut paths = BTreeMap::<_, Mappings>::new();
    for (&name, &entry) in mapped {
        if let Some((path, pin)) = name.rsplit_once('.') {
            paths.entry(path).or_default().insert(pin, entry);
        } else {
            root.insert(name, entry);
        }
    }
    let mut checked = check_module(words, top, &root, udn, portable, None)?;
    let modules = modules(words);
    for (path, pins) in paths {
        let resolve = || -> Result<_> {
            let mut segments = path.split('.');
            let mut leaf = child(
                definition(&modules, top)?,
                segments.next().unwrap(),
                &modules,
            )?;
            for instance in segments {
                leaf = child(definition(&modules, leaf.module)?, instance, &modules)?;
            }
            let checked = check_module(
                definition(&modules, leaf.module)?,
                leaf.module,
                &pins,
                &BTreeMap::new(),
                false,
                Some(&leaf),
            )?;
            Ok((checked.inferred, checked.real, checked.ranges))
        };
        let (inferred, real, ranges) =
            resolve().map_err(|e| format!("COSIM-SV-TOP: {top}.{path}: {e}"))?;
        for (pin, bounds) in ranges {
            checked.ranges.insert(format!("{path}.{pin}"), bounds);
        }
        for (pin, kind) in inferred {
            checked.inferred.insert(format!("{path}.{pin}"), kind);
        }
        checked
            .real
            .extend(real.into_iter().map(|pin| format!("{path}.{pin}")));
    }
    Ok(checked)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cosim::ports::{tokens, Crossing};

    #[test]
    fn observation_resolves_split_types_per_port_in_the_declaring_scope() -> Result<()> {
        let words = tokens(
            "module dut(a, b, q);
             output a, b, q;
             task t; real q; endtask
             realtime unused, b;
             real a;
             endmodule",
        );
        let paths = ["a", "b", "q"].map(|s| (s.to_owned(), s.to_owned()));
        let mut real = BTreeSet::new();
        observe(&words, "dut", &paths, &mut real)?;
        assert_eq!(real, BTreeSet::from(["a".into(), "b".into()]));
        Ok(())
    }

    #[test]
    fn elaboration_else_after_a_bare_procedural_item() {
        let words = tokens(
            r#"module dut;
                if (MODE == 0) always_comb y = a; else $error("bad MODE");
                if (A) initial begin if (a) y = a; end else $fatal(1, "bad A");
                if (B) assert property (@(posedge clk) ok); else $error("bad B");
                initial if (a) y = a; else $error("runtime");
                always_comb if (a) if (b) y = b; else y = a; else $fatal(1);
                assert property (ok) begin : p y = a; end : p else $error("failed");
                assert (a) else $fatal(1);
                if (C) initial if (a) y = a; else y = b; else $fatal(1, "bad C");
            endmodule"#,
        );
        let messages: Vec<_> = elaboration_tasks(&words)
            .map(|i| words[i + if words[i] == "$fatal" { 4 } else { 2 }])
            .collect();
        assert_eq!(
            messages,
            [r#""bad MODE""#, r#""bad A""#, r#""bad B""#, r#""bad C""#]
        );
    }

    #[test]
    fn observation_skips_subroutines_as_complete_items() -> Result<()> {
        let words = tokens(
            r#"module dut;
                import "DPI-C" pure function int dpi(input int x);
                function automatic logic f;
                    logic state;
                    real flags;
                    f = state;
                endfunction : f
                task automatic t;
                    real flags;
                    fork flags = 0; join_none
                    wait fork;
                    disable fork;
                endtask : t
                real state = 1.25;
                logic [3:0] flags = 4'bxxx1;
            endmodule"#,
        );
        let mut real = BTreeSet::new();
        let paths = ["state", "flags"].map(|s| (s.to_owned(), s.to_owned()));
        observe(&words, "dut", &paths, &mut real)?;
        assert_eq!(real.into_iter().collect::<Vec<_>>(), ["state"]);
        Ok(())
    }

    #[test]
    fn observation_prefers_local_names_then_imports_then_outer_names() -> Result<()> {
        let words = tokens(
            "typedef logic level_t;
             package pk; typedef real level_t; typedef real flags_t; endpackage
             module dut import pk::*; ();
                class C; logic level; endclass : C
                level_t level;
                initial begin fork #1; join_none wait fork; disable fork; end
                typedef logic [3:0] flags_t;
                property p; 1; endproperty
                specify specparam t=1; endspecify
                flags_t flags;
                if (1) begin : g
                    import pk::level_t, pk::flags_t;
                    flags_t nested;
                end
             endmodule",
        );
        let mut real = BTreeSet::new();
        let paths = ["level", "flags", "g.nested"].map(|s| (s.to_owned(), s.to_owned()));
        observe(&words, "dut", &paths, &mut real)?;
        assert_eq!(real.into_iter().collect::<Vec<_>>(), ["g.nested", "level"]);
        Ok(())
    }

    #[test]
    fn generated_instance_uses_struct_field_types_from_their_definition() -> Result<()> {
        let words = tokens(
            "typedef logic bit_t;
             package common; typedef bit_t valid_t; endpackage
             package pk;
                typedef logic [3:0] bits_t;
                typedef struct packed {bits_t flags; common::valid_t valid;} status_t;
             endpackage
             module Leaf;
                typedef real bits_t;
                pk::status_t s;
             endmodule
             module dut; generate Leaf u(); endgenerate endmodule",
        );
        let mut real = BTreeSet::new();
        let paths = [
            ("flags".into(), "u.s.flags".into()),
            ("valid".into(), "u.s.valid".into()),
        ];
        observe(&words, "dut", &paths, &mut real)?;
        assert!(real.is_empty());
        for path in ["u", "u.s.foo", "u.s.flags.foo"] {
            assert!(observe(&words, "dut", &[("bad".into(), path.into())], &mut real).is_err());
        }
        Ok(())
    }

    #[test]
    fn sv_top_resolves_repeated_cells_and_preserves_top_directions() -> Result<()> {
        let words = tokens(
            r#"
            module model #(parameter N=4)(input [N-1:0] d, output real y); endmodule
            module other; model u(); endmodule
            module top(input clk, output q);
                // model a();
                initial $display("model b();");
                model #(.N(2)) a(.y(va), .d({clk, q})), b({q, clk}, vb);
            endmodule"#,
        );
        let mapped = Mappings::from([
            ("a.d", ("acmi", "", 2)),
            ("b.d", ("acmi", "", 2)),
            ("a.y", ("acmi", "", 1)),
            ("b.y", ("a2d_real", "input", 64)),
            ("clk", ("acmi", "", 1)),
            ("q", ("acmi", "", 1)),
        ]);
        let plan = check_ports(&words, "top", &mapped, &BTreeMap::new(), false)?;
        assert_eq!(plan.inferred["clk"], Crossing::E2L);
        assert_eq!(plan.inferred["q"], Crossing::L2E);
        assert_eq!(plan.inferred["a.d"], Crossing::L2E);
        assert_eq!(plan.inferred["b.d"], Crossing::L2E);
        assert_eq!(plan.inferred["a.y"], Crossing::E2R);
        assert!(plan.real.contains("b.y"));
        Ok(())
    }

    #[test]
    fn sv_top_rejects_unresolved_or_unsafe_leaf_bindings() {
        let mapped = Mappings::from([("u.p", ("a2d", "input", 1))]);
        for (decl, body, expected) in [
            ("output p", "m U(x);", "instance u"),
            ("output p", "if (0) m u(x);", "instance u"),
            (
                "output p",
                "generate if (1) begin : g m u(x); end endgenerate",
                "instance u",
            ),
            ("output p", "m u(x), u(y);", "ambiguous"),
            ("output p", "m u(.p());", "unconnected"),
            ("output p", "m u(.p(x),.p(y));", "duplicate"),
            ("output other", "m u(x);", "missing mapped port"),
            ("input p", "m u(x);", "COSIM-DIRECTION"),
            ("output [1:0] p", "m u(x);", "COSIM-WIDTH"),
            ("output real p", "m u(x);", "COSIM-WIDTH"),
            ("inout wire p", "m u(x);", "COSIM-INOUT"),
            ("output p = 1", "m u(x);", "empty ANSI"),
        ] {
            let src = format!("module top; {body} endmodule module m({decl}); endmodule");
            let error = check_ports(&tokens(&src), "top", &mapped, &BTreeMap::new(), false)
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("top.u") && error.contains(expected),
                "{src}: {error}"
            );
        }
    }

    #[test]
    fn escaped_hierarchy_resolves_only_complete_connections() -> Result<()> {
        let mapped = Mappings::from([("u.p", ("a2d", "input", 1))]);
        let check = |args: &str| -> Result<()> {
            let src =
                format!(r"module \top ; \m \u ({args}); endmodule module m(output \p ); endmodule");
            check_ports(&tokens(&src), "top", &mapped, &BTreeMap::new(), false)?;
            Ok(())
        };
        check(r".\p (x)")?;
        check(".p")?;
        for bad in [
            ".p(), .*",
            ".p x",
            ".q(y), x",
            "x, .q(y)",
            ".*, .*",
            r".p(x), .\p (y)",
        ] {
            assert!(check(bad).is_err(), "{bad}");
        }
        Ok(())
    }
}
