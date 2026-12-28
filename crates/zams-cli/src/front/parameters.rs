use super::*;
use crate::cards::disk::{Decoder, Encoder};

pub(crate) type Index = BTreeMap<IncludeSite, Arc<Literals>>;

// Offsets refer to the retained logical line. Sorting within one directive
// saves sorting thousands of long names on each load. Stable order preserves
// last-wins semantics for duplicate assignments, including case variants.
pub(crate) struct Literals {
    text: String,
    fields: Vec<(u32, u32, f64)>,
}

pub(super) fn identifier(name: &str) -> bool {
    name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        && name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
}

pub(crate) fn ordinary_parameter(name: &str) -> bool {
    identifier(name) && !name.eq_ignore_ascii_case("temp") && !name.eq_ignore_ascii_case("temper")
}

// Both readers group expressions before looking for top-level name=value
// pairs. Keep the original indices and spelling for ordered overrides.
pub(crate) fn assignment_keys<'a, 's>(
    fields: &'a [&'s str],
) -> impl Iterator<Item = (usize, &'s str)> + 'a {
    fields
        .windows(2)
        .enumerate()
        .filter(|(_, w)| w[1] == "=")
        .map(|(i, w)| (i, w[0]))
}

pub(crate) fn split_assignments<'a, 's>(fields: &'a [&'s str]) -> (&'a [&'s str], &'a [&'s str]) {
    let end = assignment_keys(fields)
        .next()
        .map_or(fields.len(), |(i, _)| i);
    fields.split_at(end)
}

pub(crate) fn visit_assignments<'s>(
    mut rest: &[&'s str],
    mut visit: impl FnMut(&'s str, &[&'s str]) -> Result<()>,
) -> Result<()> {
    while let [name, "=", tail @ ..] = rest {
        let (expr, next) = split_assignments(tail);
        if expr.is_empty() {
            return Err(format!("missing parameter value for {name}").into());
        }
        visit(name, expr)?;
        rest = next;
    }
    if !rest.is_empty() {
        return Err("invalid parameter assignments".into());
    }
    Ok(())
}

// Only the key and the next assignment boundary are shared. Some cards
// take one scalar, others consume the entire expression between keys.
pub(crate) fn unique_assignment(
    fields: &[&str],
    names: &[&str],
    duplicate: impl FnOnce() -> String,
) -> Result<Option<std::ops::Range<usize>>> {
    let mut keys = assignment_keys(fields);
    let matches =
        |(_, key): &(usize, &str)| names.iter().any(|name| key.eq_ignore_ascii_case(name));
    let Some((start, _)) = keys.find(matches) else {
        return Ok(None);
    };
    let mut rest = keys.peekable();
    let end = rest.peek().map_or(fields.len(), |&(i, _)| i);
    if rest.any(|key| matches(&key)) {
        return Err(duplicate().into());
    }
    Ok(Some(start..end))
}

fn visit_literals(args: &str, mut visit: impl FnMut(&str, f64)) -> Option<()> {
    let mut rest = args;
    while !rest.is_empty() {
        let (name, tail) = rest.split_once('=')?;
        let name = name.trim_end();
        if !ordinary_parameter(name) {
            return None;
        }
        let (rhs, tail) = split(tail);
        let x = rhs.parse::<f64>().ok().filter(|v| v.is_finite())?;
        visit(name, x);
        rest = tail;
    }
    Some(())
}

impl Literals {
    pub(crate) fn compile(line: &SpiceLine) -> Option<Self> {
        if line.text.len() < 4096 || line.text.len() > u32::MAX as usize {
            return None;
        }
        let (cmd, args) = split(&line.text);
        if !cmd.eq_ignore_ascii_case(".param") {
            return None;
        }
        let mut fields = Vec::new();
        visit_literals(args, |name, x| {
            let start = name.as_ptr() as usize - line.text.as_ptr() as usize;
            fields.push((start as u32, (start + name.len()) as u32, x));
        })?;
        fields.sort_by_cached_key(|&(a, b, _)| {
            line.text[a as usize..b as usize].to_ascii_lowercase()
        });
        Some(Self {
            text: line.text.clone(),
            fields,
        })
    }

    pub(crate) fn encode(&self, out: &mut Encoder) {
        out.number(self.fields.len());
        for &(start, end, x) in &self.fields {
            out.number(start as usize);
            out.number(end as usize);
            out.literal(Some(x));
        }
    }

    pub(crate) fn decode(input: &mut Decoder, line: &SpiceLine) -> Option<Arc<Self>> {
        if !split(&line.text).0.eq_ignore_ascii_case(".param") {
            return None;
        }
        let mut fields = Vec::new();
        for _ in 0..input.number()? {
            let start = input.number()?;
            let end = input.number()?;
            if !parameter_name_start(line.text.get(start..end)?) {
                return None;
            }
            fields.push((
                start.try_into().ok()?,
                end.try_into().ok()?,
                input.literal()??,
            ));
        }
        Some(Arc::new(Self {
            text: line.text.clone(),
            fields,
        }))
    }
}

// Option expressions can need the declarations before the literal environment
// is installed. Keep bare flags, numeric literals and keyword settings fast.
fn literal_options(line: &SpiceLine, args: &str) -> Option<()> {
    let mut literal = true;
    let origin = line.source.as_ref();
    visit_options(origin, &comma_fields(args).ok()?, |key, _, fields| {
        literal &= match fields {
            [_] => true,
            [_, "=", value] | [_, value] => {
                let keyword = matches!(
                    key.as_str(),
                    "method"
                        | "errpreset"
                        | "switch"
                        | "parhier"
                        | "savecurrents"
                        | "portnoise"
                        | "trannoise_flicker"
                        | "trannoise_ticer"
                );
                (keyword && identifier(value)) || crate::expr::scalar(value).is_ok()
            }
            _ => false,
        };
        Ok(())
    })
    .ok()?;
    literal.then_some(())
}

// DC axes can become grid steps before the literal environment is installed.
// Only the source names and LIST keyword are exempt from the numeric check.
fn literal_dc(args: &str) -> Option<()> {
    let fields = comma_fields(args).ok()?;
    let literals = |values: &[&str]| values.iter().all(|v| crate::expr::scalar(v).is_ok());
    let literal = match fields.as_slice() {
        [_, kind, values @ ..] if kind.eq_ignore_ascii_case("list") => {
            !values.is_empty() && literals(values)
        }
        _ => {
            let (axes, rest) = fields.as_chunks::<4>();
            rest.is_empty()
                && matches!(axes.len(), 1 | 2)
                && axes.iter().all(|axis| literals(&axis[1..]))
        }
    };
    literal.then_some(())
}

// Large corner tables commonly consist entirely of independent decimal
// literals. Bind these once, without constructing an expression, origin and
// dependency graph for every coefficient. Keep overlays, guards and sweep
// namespaces on the ordinary declaration path.
pub(super) fn literal_table(cards: &Cards) -> Option<Arc<Env>> {
    if cards.rows.is_some()
        || cards.statistics.is_some()
        || cards.cosim_config.is_some()
        || !cards.sampled_sources.is_empty()
        || !cards
            .lines
            .iter()
            .any(|l| l.text.len() >= 4096 && split(&l.text).0.eq_ignore_ascii_case(".param"))
    {
        return None;
    }
    let mut depth = 0usize;
    let mut values = Vec::new();
    for line in &cards.lines {
        let (cmd, args) = split(&line.text);
        if crate::cards::is_include(cmd) {
            return None;
        }
        match lowercase(cmd).as_ref() {
            ".temp" if depth == 0 && args.parse::<f64>().is_ok_and(f64::is_finite) => (),
            ".step" | ".alter" | ".temp" | ".if" | ".func" | ".control" => return None,
            ".option" | ".options" => literal_options(line, args)?,
            ".dc" => literal_dc(args)?,
            ".subckt" => depth += 1,
            ".ends" => depth = depth.checked_sub(1)?,
            ".param" if depth == 0 => {
                let cached = line.source.as_ref().and_then(|origin| {
                    cards
                        .preloaded
                        .literals
                        .get(&(origin.file.clone(), origin.line))
                });
                if let Some(table) = cached.filter(|table| table.text == line.text) {
                    values.extend(table.fields.iter().map(|&(start, end, x)| {
                        (
                            table.text[start as usize..end as usize].to_ascii_lowercase(),
                            x,
                        )
                    }));
                } else if line.text.len() < 4096 {
                    // Short cards alongside a table may use suffixes and
                    // constant arithmetic. Keep their usual parser and
                    // reject dependencies, including random draws.
                    for (name, rhs) in param_defs(args).ok()? {
                        if !ordinary_parameter(&name) || statistical_expression(&rhs) {
                            return None;
                        }
                        let x = parse_expression(&rhs, None).ok()?.constant_value().ok()?;
                        values.push((name, x));
                    }
                } else {
                    visit_literals(args, |name, x| values.push((name.to_ascii_lowercase(), x)))?;
                }
            }
            _ => {}
        }
    }
    (values.len() >= 64).then(|| Arc::new(values.into_iter().collect()))
}

// Only the selected scope can establish a cycle. A sweep coordinate or a
// subcircuit argument may still override one of the definitions. Route such
// decks through the CLI resolver instead of the recursive native evaluator.
pub(super) fn needs_expansion(lines: &[SpiceLine]) -> bool {
    let mut scopes = vec![Defs::new()];
    for line in lines {
        let (cmd, args) = split(&line.text);
        if may_exceed_expression_depth(args) {
            return true;
        }
        if cmd.eq_ignore_ascii_case(".subckt") {
            if scopes.len() > MAX_DEFINITION_DEPTH {
                return true;
            }
            scopes.push(
                subckt_header(args)
                    .map(|(_, _, defs)| defs)
                    .unwrap_or_default(),
            );
        } else if cmd.eq_ignore_ascii_case(".ends") && scopes.len() > 1 {
            if check_cycles(&scopes.pop().unwrap(), &Env::new()).is_err() {
                return true;
            }
        } else if cmd.eq_ignore_ascii_case(".param") {
            if let Ok(defs) = param_defs(args) {
                let scope = scopes.last_mut().unwrap();
                if scope.is_empty() {
                    *scope = defs;
                } else {
                    scope.extend(defs);
                }
            }
        }
    }
    check_cycles(&scopes[0], &Env::new()).is_err()
}

// Inspect dependencies without evaluating values or drawing samples from the
// trial. Leave syntax errors to the reader that owns the selected expression.
pub(super) fn check_cycles(defs: &Defs, overrides: &Env) -> Result<()> {
    dependency_order(
        defs,
        defs.iter().filter(|(k, _)| !overrides.contains_key(*k)),
        |_, rhs| Ok(Expr::parse_with_seed(rhs, Some(DrawKey::default())).ok()),
        |key| Ok(overrides.get(key).copied()),
        &mut None,
    )?;
    Ok(())
}

// Keep the dependency walk off the call stack, including for long chains of
// forward aliases. Finish siblings in expression order and reuse completed
// definitions, so a shared dependency never looks like a back edge.
fn dependency_order<'a>(
    defs: &'a Defs,
    roots: impl IntoIterator<Item = (&'a String, &'a String)>,
    mut parse: impl FnMut(&str, &str) -> Result<Option<Expr>>,
    mut binding: impl FnMut(&str) -> Result<Option<f64>>,
    failed: &mut Option<&'a str>,
) -> Result<Vec<(&'a str, Expr)>> {
    enum Work<'a> {
        Visit(&'a str, &'a str),
        Finish(&'a str, Expr),
    }

    let mut work = Vec::new();
    let mut path = Vec::new();
    // Only the path and work stack determine order. Membership checks
    // must stay cheap on long chains of aliases.
    let mut active = HashMap::new();
    let mut done = BTreeSet::new();
    let mut order = Vec::new();
    for (root, rhs) in roots {
        work.push(Work::Visit(root, rhs));
        while let Some(item) = work.pop() {
            let (name, rhs) = match item {
                Work::Visit(name, rhs) => (name, rhs),
                Work::Finish(name, expr) => {
                    path.pop();
                    active.remove(name);
                    done.insert(name);
                    order.push((name, expr));
                    continue;
                }
            };
            if done.contains(name) {
                continue;
            }
            if let Some(&start) = active.get(name) {
                *failed = path.last().copied();
                path.push(name);
                return Err(
                    format!(".param dependency cycle: {}", path[start..].join(" -> ")).into(),
                );
            }
            *failed = Some(name);
            // An unquoted alias is already a single name. Avoid parsing,
            // caching and cloning an expression for each link. The parser
            // treats time specially, even in a constant expression.
            if identifier(rhs) && !rhs.eq_ignore_ascii_case("time") {
                active.insert(name, path.len());
                path.push(name);
                let key = rhs.to_ascii_lowercase();
                if let Some(value) = binding(&key)? {
                    work.push(Work::Finish(name, Expr::Number(value)));
                } else {
                    let child = defs.get_key_value(&key);
                    work.push(Work::Finish(name, Expr::Name(key)));
                    if let Some((key, rhs)) = child {
                        work.push(Work::Visit(key, rhs));
                    }
                }
                continue;
            }
            let Some(mut expr) = parse(name, rhs)? else {
                done.insert(name);
                continue;
            };
            active.insert(name, path.len());
            path.push(name);
            let mut children = Vec::new();
            expr.bind(&mut |node| {
                if let Expr::Name(key) = node {
                    if let Some(x) = binding(key)? {
                        return Ok(Expr::Number(x));
                    }
                    if let Some((key, rhs)) = defs.get_key_value(key) {
                        children.push(Work::Visit(key, rhs));
                    }
                }
                Ok(node.clone())
            })?;
            work.push(Work::Finish(name, expr));
            work.extend(children.into_iter().rev());
        }
    }
    Ok(order)
}

pub(super) fn resolve_inner<'a>(
    k: &str,
    defs: &'a Defs,
    env: &mut ScopedEnv,
    mut parse: impl FnMut(&str, &str) -> Result<Expr>,
    binding: &mut impl FnMut(&str) -> Result<Option<f64>>,
    failed: &mut Option<&'a str>,
) -> Result<f64> {
    if let Some(x) = binding(k)?.or_else(|| env.get(k).copied()) {
        return Ok(x);
    }
    let Some(root) = defs.get_key_value(k) else {
        return lookup(env, k);
    };
    let order = dependency_order(
        defs,
        [root],
        |name, rhs| parse(name, rhs).map(Some),
        |name| Ok(binding(name)?.or_else(|| env.get(name).copied())),
        failed,
    )?;
    for (name, expr) in order {
        *failed = Some(name);
        let x = eval_constant(expr, &defs[name], &mut |key| lookup(env, key))?;
        env.insert(name.into(), x);
    }
    Ok(*env.get(k).expect("resolved root"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bound_word_filter_requires_exact_matches_across_length_collisions() -> Result<()> {
        let long = format!("_a{}", "b".repeat(64));
        let unused = format!("_a{}", "c".repeat(64));
        let params = Env::from([
            ("_a".into(), -0.),
            (long.clone(), 42.),
            (unused.clone(), 7.),
        ]);
        let lines = vec![SpiceLine {
            text: format!("R1 n 0 {{_A+{}}}", long.to_ascii_uppercase()),
            source: None,
        }];
        let deck = parse_bound_lines(lines, params, |lines| {
            assert_eq!(lines.len(), 3);
            assert_eq!(lines[0].text, ".param _a=-0e0");
            assert_eq!(lines[1].text, format!(".param {long}=4.2e1"));
            Ok(parse_spice_lines(lines)?)
        })?;
        assert_eq!(deck.parameters[&unused], 7.);
        assert_eq!(deck.parameters[&long], 42.);
        Ok(())
    }

    #[test]
    fn large_literal_table_matches_normal_binding_and_local_shadowing() -> Result<()> {
        let mut table = String::from(".param");
        for n in 0..256 {
            write!(table, " coefficient_{n} = {n}.125")?;
        }
        table.push_str(" signed=-0 coefficient_1=1.0000000000000002 t0=42");
        let deck = |table: &str, options: &str| Cards {
            lines: [
                table,
                ".options scale=1",
                options,
                ".subckt cell p coefficient_2=9",
                "R1 p 0 {coefficient_1+coefficient_2}",
                ".ends",
                "X1 out cell",
                "V1 out 0 {coefficient_255}",
            ]
            .into_iter()
            .map(|text| SpiceLine {
                text: text.into(),
                source: None,
            })
            .collect(),
            ..Default::default()
        };
        let fast = deck(&table, ".options temp=27");
        let ordinary = deck(&table.replace("255.125", "{255.125}"), ".options temp=27");
        assert!(literal_table(&fast).is_some());
        assert!(literal_table(&ordinary).is_none());
        let bind = |input: &Cards| -> Result<_> {
            let parsed = Template::new(input, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            let params: Vec<_> = parsed
                .parameters
                .iter()
                .map(|(k, x)| (k.clone(), x.to_bits()))
                .collect();
            let args: Vec<_> = parsed.elements().iter().map(|e| e.args.clone()).collect();
            Ok((params, args))
        };
        assert_eq!(bind(&fast)?, bind(&ordinary)?);
        for directive in [".temp 37", ".param dw=-0.025u dcval='1.0*1e-6'"] {
            let input = deck(&table, directive);
            assert!(literal_table(&input).is_some());
            assert_eq!(
                bind(&input)?,
                bind(&deck(&table.replace("255.125", "{255.125}"), directive))?
            );
        }
        for directive in [
            ".options abstol=1e-12",
            ".option method=gear, gmin=1p savecurrents",
            ".dc R1 1k 2k 500",
            ".dc V1 LIST 0 1 0",
            ".dc V1 -1 1 0.1 R1 1k 2k 500",
        ] {
            assert!(
                literal_table(&deck(&table, directive)).is_some(),
                "{directive}"
            );
        }
        for directive in [
            ".temp t0",
            ".temp 25 75",
            ".param dcval='1.0*t0'",
            ".param varied='gauss(1,0.2,2)'",
            ".option tnom={t0}",
            ".dc R1 1k coefficient_1 500",
            ".dc V1 list 0 {t0 + 1} 0",
            ".DC V1 -1 1 0.1 R1 1k 2k 't0*2'",
        ] {
            assert!(
                literal_table(&deck(&table, directive)).is_none(),
                "{directive}"
            );
        }
        for (options, expected) in [
            (".options temp={t0}", 42.),
            (".OpTiOn abstol=1e-12, TEMP = t0", 42.),
            (".option temp=1 + t0", 43.),
        ] {
            let input = deck(&table, options);
            let parsed = Template::new(&input, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            assert_eq!(
                parsed.options["temp"].parse::<f64>()?,
                expected,
                "{options}"
            );
            assert!(literal_table(&input).is_none(), "{options}");
        }
        Ok(())
    }
}
