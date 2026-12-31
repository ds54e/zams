//! Bound the flattened hierarchy before anything expands it per instance.
use super::{
    front::{instance_parts, model_name},
    input::Line,
    parameters::Guards,
};
use crate::{cards::split, front::MAX_INSTANCES, Result};
use std::collections::BTreeMap;

#[derive(Default)]
struct Cell<'a> {
    parent: Option<usize>,
    // None is a model, which hides a cell of the same name further out.
    masters: BTreeMap<String, Option<usize>>,
    calls: Vec<(&'a Line, String)>,
}

fn master(line: &Line) -> Result<Option<String>> {
    let cmd = split(&line.text).0;
    if line.spice && !cmd.starts_with(['x', 'X']) {
        return Ok(None);
    }
    let words = super::fields(&line.text)?;
    let Some((_, tail)) = words.split_first() else {
        return Ok(None);
    };
    let name = if line.spice {
        let (pins, _) = crate::front::parameters::split_assignments(tail);
        pins.iter()
            .rfind(|s| !s.eq_ignore_ascii_case("params:"))
            .copied()
    } else {
        instance_parts(tail).map(|(_, name, _)| name)
    };
    Ok(name.map(str::to_ascii_lowercase))
}

/// Count each definition once, however many calls share it. Guarded calls
/// depend on instance parameters, so count them only after specialization.
/// Leave cycles and unknown masters to the elaborator's own diagnostics.
pub(super) fn check(lines: &[Line]) -> Result<()> {
    if !lines.iter().any(Line::opens_cell) {
        return Ok(());
    }
    let mut cells = vec![Cell::default()];
    let mut current = 0;
    let mut guards = Guards::default();
    for line in lines {
        if guards.guarded(line) {
            continue;
        }
        if line.opens_cell() {
            let child = cells.len();
            let name = split(split(&line.text).1).0.split('(').next().unwrap_or("");
            cells[current]
                .masters
                .insert(name.to_ascii_lowercase(), Some(child));
            cells.push(Cell {
                parent: Some(current),
                ..Default::default()
            });
            current = child;
        } else if line.closes_cell() {
            current = cells[current].parent.unwrap_or(0);
        } else if let Some(name) = model_name(line) {
            // A SPICE wrapper and its model can share a name. Keep the
            // wrapper visible to the expansion count in either order.
            cells[current]
                .masters
                .entry(name.to_ascii_lowercase())
                .or_insert(None);
        } else if let Ok(Some(name)) = master(line) {
            cells[current].calls.push((line, name));
        }
    }
    let find = |from: usize, name: &str| {
        let mut scope = Some(from);
        while let Some(i) = scope {
            if let Some(&found) = cells[i].masters.get(name) {
                return found;
            }
            scope = cells[i].parent;
        }
        None
    };
    let mut counts = vec![None::<usize>; cells.len()];
    let mut active = vec![false; cells.len()];
    let mut path = vec![(0, 0, 0usize)];
    active[0] = true;
    while let Some((cell, next, count)) = path.last_mut() {
        let Some((line, name)) = cells[*cell].calls.get(*next) else {
            counts[*cell] = Some(*count);
            active[*cell] = false;
            path.pop();
            continue;
        };
        let Some(child) = find(*cell, name) else {
            *next += 1;
            continue;
        };
        if let Some(below) = counts[child] {
            // Both terms are within the limit, so the sum cannot overflow.
            *count += below + 1;
            if *count > MAX_INSTANCES {
                return Err(format!(
                    "{}: {}: hierarchy exceeds the expansion limit of {MAX_INSTANCES} subcircuit instances",
                    line.origin,
                    split(&line.text).0
                )
                .into());
            }
            *next += 1;
        } else if active[child] {
            return Ok(());
        } else {
            active[child] = true;
            path.push((child, 0, 0));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{collections::BTreeSet, path::Path};

    fn load(src: &str) -> Result<()> {
        let mut cards = crate::cards::Cards::default();
        super::super::Template::read(src, Path::new("deck.scs"), Path::new("."), &mut cards)?;
        Ok(())
    }

    fn lines(src: &str) -> Result<Vec<Line>> {
        let flat = super::super::input::read(
            src,
            Path::new("deck.scs"),
            Path::new("."),
            &mut BTreeSet::new(),
        )?;
        Ok(flat.lines)
    }

    // Each level calls the previous one twice, 2^(levels+1)-1 instances in all.
    fn tree(levels: usize, leaf: &str, args: [&str; 2]) -> String {
        let [a, b] = args;
        let mut src =
            format!("simulator lang=spectre\nsubckt c0 (a b)\nparameters q=1\n{leaf}\nends c0\n");
        for i in 1..=levels {
            let c = i - 1;
            src += &format!(
                "subckt c{i} (a b)\nparameters q=1\nx1 (a b) c{c} {a}\nx2 (a b) c{c} {b}\nends c{i}\n"
            );
        }
        src + &format!("x0 (a 0) c{levels}\nv1 (a 0) vsource dc=1\no1 dc\n")
    }

    #[test]
    fn exponential_instance_trees_are_rejected_before_expansion() {
        let leaf = "r1 (a b) resistor r=1k";
        let guarded = "if (q>0) {\nr1 (a b) resistor r=1k\n}";
        for (leaf, args) in [
            (leaf, ["", ""]),
            (guarded, ["", ""]),
            (guarded, ["q=q+1", "q=q+2"]),
        ] {
            let error = load(&tree(30, leaf, args)).unwrap_err().to_string();
            assert!(
                error.contains("expansion limit of 1048576 subcircuit instances"),
                "{error}"
            );
            assert!(error.starts_with("deck.scs:"), "{error}");
        }
    }

    // The static count skips guarded calls, so the expansion itself must stop.
    #[test]
    fn guarded_calls_with_varying_parameters_are_rejected() {
        let mut src = String::from(
            "simulator lang=spectre\nsubckt c0 (a b)\nparameters q0=1\nr1 (a b) resistor r=1k\nends c0\n",
        );
        // Distinct names avoid a collision warning per instance.
        for i in 1..=30 {
            let c = i - 1;
            src += &format!(
                "subckt c{i} (a b)\nparameters q{i}=1\nif (q{i}>0) {{\nx1 (a b) c{c} q{c}=q{i}+1\nx2 (a b) c{c} q{c}=q{i}+2\n}}\nends c{i}\n"
            );
        }
        src += "x0 (a 0) c30\nv1 (a 0) vsource dc=1\no1 dc\n";
        let error = load(&src).unwrap_err().to_string();
        assert!(
            error.ends_with("expansion limit of 1048576 subcircuit instances"),
            "{error}"
        );
        assert!(error.starts_with("deck.scs:"), "{error}");
    }

    #[test]
    fn exponential_spice_trees_are_rejected_before_expansion() {
        let mut src = String::from(
            "simulator lang=spectre\nv1 (a 0) vsource dc=1\no1 dc\nsimulator lang=spice\n.subckt c0 a b\nr1 a b 1k\n.ends\n",
        );
        for i in 1..=30 {
            let c = i - 1;
            src += &format!(".subckt c{i} a b\nx1 a b c{c}\nX2 a b C{c}\n.ends\n");
        }
        let wrapped = format!("{src}.model C30 r rsh=100\nx0 a 0 c30\n");
        let error = check(&lines(&wrapped).unwrap()).unwrap_err().to_string();
        assert!(error.contains("expansion limit"), "{error}");
        let error = load(&(src + "x0 a 0 c30\n")).unwrap_err().to_string();
        assert!(error.contains("expansion limit"), "{error}");
    }

    #[test]
    fn instance_limit_is_exact_and_ignores_uncalled_cells() -> Result<()> {
        // A tree of 2^20-1 instances leaves room for exactly one more.
        let src = tree(19, "r1 (a b) resistor r=1k", ["", ""]);
        check(&lines(&src)?)?;
        check(&lines(&format!("{src}y0 (a 0) c0\n"))?)?;
        assert!(check(&lines(&format!("{src}y0 (a 0) c0\ny1 (a 0) c0\n"))?).is_err());
        let uncalled = tree(30, "r1 (a b) resistor r=1k", ["", ""]).replace("x0 (a 0) c30\n", "");
        check(&lines(&uncalled)?)
    }

    #[test]
    fn local_models_and_cycles_are_left_to_the_elaborator() -> Result<()> {
        // c0 names a model inside c1, so its two calls are devices.
        let src = tree(30, "r1 (a b) resistor r=1k", ["", ""]).replace(
            "subckt c20 (a b)\n",
            "subckt c20 (a b)\nmodel c19 resistor r=1\n",
        );
        check(&lines(&src)?)?;
        let error = load(
            "simulator lang=spectre\nsubckt a (p n)\nx (p n) b\nends a\nsubckt b (p n)\nx (p n) a\ny (p n) a\nends b\nx0 (p 0) a\nv1 (p 0) vsource dc=1\no1 dc\n",
        );
        if let Err(e) = error {
            assert!(!e.to_string().contains("expansion limit"), "{e}");
        }
        Ok(())
    }
}
