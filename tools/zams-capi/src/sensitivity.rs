//! One solver adjoint supplies all selected derivatives at the current bias.
#![forbid(unsafe_code)]

use crate::{ffi::builtin_builder, invalid, session::Columns, solve, Error, Result};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{expr, linear::Backend, Circuit, Node, SpiceDeck, GROUND};

fn voltage_pair(circuit: &Circuit, probe: &str) -> Result<(Node, Node)> {
    let probe = probe.to_ascii_lowercase();
    let (a, b) = if let Some(pair) = probe.strip_prefix("v(").and_then(|s| s.strip_suffix(')')) {
        pair.split_once(',').unwrap_or((pair, "0"))
    } else {
        (probe.as_str(), "0")
    };
    let node = |name: &str| {
        if name.is_empty() || name.contains(['(', ')', ',']) || name.contains(char::is_whitespace) {
            return Err(invalid(format!(
                "expected a node voltage probe, got {probe:?}"
            )));
        }
        circuit
            .probe_node(name)
            .ok_or_else(|| Error::Missing(format!("unknown probe {name}")))
    };
    let pair = (node(a)?, node(b)?);
    if pair.0 == pair.1 || pair.0 == GROUND {
        return Err(invalid(
            "expected distinct voltage nodes and a non-ground probe",
        ));
    }
    Ok(pair)
}

fn column(name: &str, value: f64, slope: f64, output: f64) -> Result<(String, Vec<f64>)> {
    let mut values = vec![value, slope];
    if output != 0. {
        values.push(value * slope / output);
    }
    if !values.iter().all(|v| v.is_finite()) {
        return Err(Error::Solve(format!(
            "non-finite OP sensitivity for {name}"
        )));
    }
    Ok((name.into(), values))
}

pub fn op(
    deck: &SpiceDeck,
    source: &str,
    workers: usize,
    probe: &str,
    names: &[&str],
) -> Result<Columns> {
    let mut seen = BTreeSet::new();
    let mut roots = BTreeMap::new();
    for &name in names {
        if name.is_empty() || name.contains(char::is_whitespace) {
            return Err(invalid("expected a nonempty parameter name without spaces"));
        }
        let key = name.to_ascii_lowercase();
        if let Some(&value) = deck.parameters.get(&key) {
            roots.insert(key.clone(), (value, None));
        }
        if !seen.insert(key) {
            return Err(invalid(format!("duplicate parameter {name}")));
        }
    }
    let circuit = builtin_builder(deck)?.build().map_err(solve)?;
    circuit.set_osdi_workers(workers);
    let pair = voltage_pair(&circuit, probe)?;
    let table = circuit
        .dc_sensitivity(pair, &Backend::Auto)
        .map_err(solve)?;
    let [point] = table.points.as_slice() else {
        return Err(Error::Solve("expected one DC sensitivity point".into()));
    };
    if point.derivatives.len() != table.parameters.len() || !point.output.re.is_finite() {
        return Err(Error::Solve("invalid DC sensitivity table".into()));
    }
    let mut axes = BTreeMap::new();
    for ((name, value), slope) in table.parameters.iter().zip(&point.derivatives) {
        if axes
            .insert(name.to_ascii_lowercase(), (*value, slope.re))
            .is_some()
        {
            return Err(Error::Unsupported(format!(
                "ambiguous solver parameter {name}"
            )));
        }
    }
    if names.is_empty() {
        return table
            .parameters
            .iter()
            .zip(&point.derivatives)
            .map(|((name, value), slope)| column(name, *value, slope.re, point.output.re))
            .collect();
    }
    if !roots.is_empty() {
        project_roots(source, &deck.parameters, &axes, &mut roots)?;
    }
    names
        .iter()
        .map(|&name| {
            let key = name.to_ascii_lowercase();
            let (value, slope) = if let Some(&(value, slope)) = roots.get(&key) {
                (value, slope.ok_or_else(|| unsupported(&key))?)
            } else {
                *axes
                    .get(&key)
                    .ok_or_else(|| Error::Missing(format!("unknown parameter {name}")))?
            };
            column(name, value, slope, point.output.re)
        })
        .collect()
}

fn unsupported(key: &str) -> Error {
    Error::Unsupported(format!("unsupported OP sensitivity binding for {key}"))
}

// The solver's adjoint columns are flattened device values. Project them
// through ordinary scalar card expressions in one pass over the closed input.
// Never infer a binding from equal nominal values or perturb a circuit.
fn project_roots(
    source: &str,
    params: &BTreeMap<String, f64>,
    axes: &BTreeMap<String, (f64, f64)>,
    roots: &mut BTreeMap<String, (f64, Option<f64>)>,
) -> Result<()> {
    for name in ["temp", "temper"] {
        if roots.contains_key(name) {
            return Err(unsupported(name));
        }
    }
    let mut bind = |axis: Option<&str>, field: &str| -> Result<()> {
        // Count a repeated operand only once. The scalar derivative includes
        // every occurrence. A use on any unsupported card rejects the column.
        let keys: BTreeSet<_> = field
            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .filter(|key| roots.contains_key(*key))
            .collect();
        for key in keys {
            let &(nominal, slope) = axis
                .and_then(|a| axes.get(a))
                .ok_or_else(|| unsupported(key))?;
            let mut rest = field;
            let (value, scale) =
                derivative(&mut rest, params, key, 0, 0).ok_or_else(|| unsupported(key))?;
            if !rest.is_empty() || nominal.to_bits() != value.to_bits() {
                return Err(unsupported(key));
            }
            let (_, total) = roots.get_mut(key).unwrap();
            let contribution = slope * scale;
            *total = Some(total.map_or(contribution, |s| s + contribution));
        }
        Ok(())
    };
    for line in source.lines().skip(1) {
        let line = line.to_ascii_lowercase();
        let Some((device, args)) = line.split_once(char::is_whitespace) else {
            continue;
        };
        let fields = card_fields(args);
        match (device, fields.as_slice()) {
            (".subckt", _) => {
                return Err(Error::Unsupported(
                    "root OP sensitivities require a flat deck".into(),
                ))
            }
            (".save" | ".probe" | ".print" | ".op", _) => (),
            (".param", args) => {
                // A reference in another definition needs a dependency graph.
                // Do not publish just the direct part of such a derivative.
                for (_, value) in assignments(args)? {
                    bind(None, value)?;
                }
            }
            (_, [_, _, value]) if device.starts_with(['r', 'c', 'l']) => {
                bind(Some(device), value)?;
            }
            (_, [_, _, _, _, gain]) if device.starts_with(['e', 'g']) => {
                bind(Some(device), gain)?;
            }
            (_, [_, _, rest @ ..]) if device.starts_with(['v', 'i']) => {
                let args = rest.strip_prefix(&["dc"]).unwrap_or(rest);
                if let Some((value, tail)) = args.split_first() {
                    bind(Some(&format!("{device}.dc")), value)?;
                    for field in tail {
                        bind(None, field)?;
                    }
                }
            }
            (_, [_, _, _, _, _, args @ ..]) if device.starts_with('m') => {
                for (field, value) in assignments(args)? {
                    let axis = matches!(field, "w" | "l").then(|| format!("{device}.{field}"));
                    bind(axis.as_deref(), value)?;
                }
            }
            _ => bind(None, args)?,
        }
    }
    Ok(())
}

// The template has already checked grouping. Keep spaces inside grouped
// expressions and retain assignment markers to avoid guessing field positions.
fn card_fields(args: &str) -> Vec<&str> {
    let mut fields = vec![];
    let mut start = 0;
    let mut depth = 0usize;
    let mut quoted = false;
    for (i, c) in args.char_indices() {
        match c {
            '\'' => quoted = !quoted,
            '(' | '{' => depth += 1,
            ')' | '}' => depth = depth.saturating_sub(1),
            _ if !quoted && depth == 0 && (c.is_whitespace() || matches!(c, ',' | '=')) => {
                if start < i {
                    fields.push(&args[start..i]);
                }
                if c == '=' {
                    fields.push("=");
                }
                start = i + c.len_utf8();
            }
            _ => (),
        }
    }
    if start < args.len() {
        fields.push(&args[start..]);
    }
    fields
}

fn assignments<'a>(fields: &'a [&'a str]) -> Result<impl Iterator<Item = (&'a str, &'a str)> + 'a> {
    let (pairs, rest) = fields.as_chunks::<3>();
    if !rest.is_empty() || pairs.iter().any(|p| p[1] != "=") {
        return Err(Error::Unsupported(
            "expected grouped parameter assignments for OP sensitivity".into(),
        ));
    }
    Ok(pairs.iter().map(|&[name, _, value]| (name, value)))
}

// First-order chain rule using the solver's literal and operator grammar.
// Unrecognized syntax, excessive nesting and nonsmooth operations fail closed.
fn derivative(
    rest: &mut &str,
    params: &BTreeMap<String, f64>,
    key: &str,
    min: u8,
    depth: usize,
) -> Option<(f64, f64)> {
    if depth >= 128 {
        return None;
    }
    let next = |s: &mut &str, prec| derivative(s, params, key, prec, depth + 1);
    let (mut v, mut d) = if let Some((op, prec)) = expr::prefix(rest, min) {
        let (x, dx) = next(rest, prec)?;
        match op {
            "+" => (x, dx),
            "-" => (-x, -dx),
            _ => return None,
        }
    } else if let Some((_, end)) = [("(", ")"), ("{", "}"), ("'", "'")]
        .into_iter()
        .find(|&(start, _)| expr::take(rest, start))
    {
        let x = next(rest, 0)?;
        expr::take(rest, end).then_some(x)?
    } else if rest.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
        let (name, tail) = rest.split_at(expr::identifier_len(rest));
        *rest = tail;
        (*params.get(name)?, f64::from(name == key))
    } else {
        let (token, tail) = rest.split_at(expr::numeric_token_len(rest));
        *rest = tail;
        (expr::scalar(token).ok()?, 0.)
    };
    while let Some((op, prec)) = expr::infix(rest, min, false) {
        let (x, dx) = next(rest, prec)?;
        (v, d) = match op {
            "+" => (v + x, d + dx),
            "-" => (v - x, d - dx),
            "*" => (v * x, d * x + v * dx),
            "/" if x != 0. => (v / x, (d - (v / x) * dx) / x),
            _ => return None,
        };
    }
    (v.is_finite() && d.is_finite()).then_some((v, d))
}
