use super::*;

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
                scopes.last_mut().unwrap().extend(defs);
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
        defs.keys().filter(|k| !overrides.contains_key(*k)),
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
    roots: impl IntoIterator<Item = &'a String>,
    mut parse: impl FnMut(&str, &str) -> Result<Option<Expr>>,
    mut binding: impl FnMut(&str) -> Result<Option<f64>>,
    failed: &mut Option<&'a str>,
) -> Result<Vec<(&'a str, Expr)>> {
    enum Work<'a> {
        Visit(&'a str),
        Finish(&'a str, Expr),
    }

    let mut work = Vec::new();
    let mut path = Vec::new();
    let mut active = BTreeMap::new();
    let mut done = BTreeSet::new();
    let mut order = Vec::new();
    for root in roots {
        work.push(Work::Visit(root));
        while let Some(item) = work.pop() {
            let name = match item {
                Work::Visit(name) => name,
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
            let Some(mut expr) = parse(name, &defs[name])? else {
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
                    if let Some((key, _)) = defs.get_key_value(key) {
                        children.push(Work::Visit(key));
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
    let Some((root, _)) = defs.get_key_value(k) else {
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
