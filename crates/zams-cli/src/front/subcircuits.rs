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
}

// Check reachable calls before either recursive elaborator starts expanding
// instances. Leave instance-dependent guards and late binding to Expansion::render.
pub(super) fn check_calls(lines: &[SpiceLine]) -> Result<()> {
    if !lines
        .iter()
        .any(|l| split(&l.text).0.starts_with(['x', 'X']))
    {
        return Ok(());
    }
    let mut cells = vec![Cell::default()];
    let mut scope = 0;
    let mut conditions = SpiceConditions::default();
    let mut lines = lines.iter();
    while let Some(line) = lines.next() {
        let (cmd, args) = split(&line.text);
        if crate::cards::is_include(cmd) || cmd.eq_ignore_ascii_case(".alter") {
            // Selection can introduce a closer definition or replace a call.
            return Ok(());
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

    // Finish a definition once, even if many siblings share it. Only an
    // edge to a definition on the current path closes a cycle.
    let mut path = vec![(0usize, Cow::Borrowed(""), 0usize)];
    while let Some((scope, _, next)) = path.last_mut() {
        let cell = &mut cells[*scope];
        let Some(&line) = cell.calls.get(*next) else {
            cell.active = None;
            cell.done = true;
            path.pop();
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
        let find = |name: &str| {
            std::iter::successors(Some(*scope), |&i| cells[i].parent)
                .find_map(|i| cells[i].children.get(name).copied())
        };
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
        if !cells[child].done {
            cells[child].active = Some(path.len());
            path.push((child, sub, 0));
        }
    }
    Ok(())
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
