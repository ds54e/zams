//! Resolve named tables after include/section selection and before card lowering.
use super::{fields, front::Params, input::Line, located, split};
use crate::{rows::RowAxis, Result};
use std::collections::BTreeMap;
use zams_solve::{DcSweep, SourceLine};

#[derive(Default)]
pub(super) struct ScopeDepth {
    subckts: usize,
    braces: usize,
}

impl ScopeDepth {
    pub(super) fn in_block(&self) -> bool {
        self.braces != 0
    }

    pub(super) fn is_top(&self) -> bool {
        self.subckts == 0 && self.braces == 0
    }

    // True for a card beginning in the top-level scope.
    pub(super) fn top_level(&mut self, line: &Line) -> bool {
        let top = self.is_top();
        if self.braces == 0 {
            if line.opens_cell() {
                self.subckts += 1;
            } else if line.closes_cell() {
                self.subckts = self.subckts.saturating_sub(1);
            }
        }
        if !line.spice {
            if line.text.starts_with('}') {
                self.braces = self.braces.saturating_sub(1);
            }
            if line.text.ends_with('{') {
                self.braces += 1;
            }
        }
        top
    }
}

fn design_parameter(key: &str, defs: &BTreeMap<String, String>) -> Result<()> {
    if key != "temp" && !defs.contains_key(key) {
        return Err(format!("unknown top-level sweep parameter {key}").into());
    }
    Ok(())
}

pub(super) fn operating_temperature(line: &Line) -> Result<Option<String>> {
    let (cmd, args) = split(&line.text);
    if line.spice {
        return crate::front::operating_temperature(cmd, args)
            .map_err(|e| located(Some(&line.origin), e));
    }
    super::temperature_option(args, "temp")
}

pub(super) fn top_defaults(lines: &[Line]) -> Result<BTreeMap<String, String>> {
    let mut defs = BTreeMap::new();
    let mut names = super::parameters::Spellings::default();
    let mut scope = ScopeDepth::default();
    for line in lines {
        if !scope.top_level(line) {
            continue;
        }
        let (cmd, args) = split(&line.text);
        match cmd.to_ascii_lowercase().as_str() {
            _ if !line.spice && super::is_parameters(&line.text) => {
                let at = |e| located(Some(&line.origin), e);
                for (name, value) in super::parameters::declaration(&line.text).map_err(at)? {
                    names.declare(name, &line.origin)?;
                    defs.insert(
                        name.to_ascii_lowercase(),
                        super::front::expression(&value).map_err(at)?,
                    );
                }
            }
            ".param" if line.spice => defs.extend(
                crate::front::param_defs(args).map_err(|e| located(Some(&line.origin), e))?,
            ),
            _ => {
                if let Some(temp) = operating_temperature(line)? {
                    defs.insert("temper".into(), temp);
                }
            }
        }
    }
    Ok(defs)
}

fn analysis(text: &str) -> Result<Option<&str>> {
    let words = fields(text)?;
    if let Some(i) = super::front::frequency_analysis(&words) {
        if matches!(words[i], "pz" | "xf") {
            return Ok(Some(words[i]));
        }
    }
    if let Some(i) = super::dcmatch::keyword(&words) {
        return Ok(Some(words[i]));
    }
    Ok(match words.as_slice() {
        [_, k @ ("dc" | "tran" | "ac" | "stb" | "noise" | "sp"), ..] => Some(*k),
        [_, _, "noise", ..] | [_, _, _, "noise", ..] => Some("noise"),
        _ => None,
    })
}

pub(super) fn header(line: &Line) -> Option<&str> {
    let (kind, args) = split(split(&line.text).1);
    args.strip_suffix('{')
        .filter(|_| !line.spice && kind == "sweep")
}

pub(super) fn child_analysis(child: &Line) -> Result<&str> {
    if header(child).is_some() {
        return Err(format!("{}: nested sweep blocks are unsupported", child.origin).into());
    }
    analysis(&child.text)
        .map_err(|e| located(Some(&child.origin), e))?
        .filter(|_| !child.spice)
        .ok_or_else(|| {
            format!(
                "{}: expected dc, dcmatch, acmatch, hbmatch, tran, ac, stb, noise, xf, pz or sp in sweep",
                child.origin
            ).into()
        })
}

fn density_grid(scale: &str, density: f64, start: f64, stop: f64) -> Result<Vec<f64>> {
    // AcSweep uses the absolute log span for the interval count and snaps
    // aligned stops. Reuse its ascending grid for sizing and validation.
    let sweep = crate::rf::sweep(scale, density, start.min(stop), start.max(stop))?;
    crate::limits::frequency(sweep)?;
    let mut values = sweep.parameter_values()?;
    if start <= stop {
        return Ok(values);
    }
    // Reversing a partial decade/octave would anchor it to the wrong end.
    let last = values.len() - 1;
    let aligned = values[last] == start;
    let base: f64 = if scale == "dec" { 10. } else { 2. };
    values[0] = start;
    for i in 1..=last {
        let exponent = -(i as f64 / density);
        let ratio = base.powf(exponent);
        values[i] = if i == last && aligned {
            stop
        } else if ratio.is_normal() {
            start * ratio
        } else {
            // The ratio alone may underflow even when the product is normal.
            (start.ln() + base.ln() * exponent).exp()
        };
        if values[i] <= 0. || values[i] >= values[i - 1] {
            return Err("unrepresentable sweep increment".into());
        }
    }
    Ok(values)
}

fn scalar_axis(
    p: &mut Params,
    key: &str,
    defs: &BTreeMap<String, String>,
    at: &SourceLine,
) -> Result<RowAxis> {
    let value = |s: &str| crate::front::sweep_value(&super::front::expression(s)?, defs);
    let mut axis = RowAxis::new(None, &[key], at)?;
    if p.contains("values") {
        let raw = p.raw("values")?;
        let list = raw
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .ok_or("expected values=[...]")?;
        for field in super::front::vector_fields(list)? {
            axis.push(&[&field], value, at)?;
        }
    } else {
        let (start, stop) = p.limits()?;
        let start = crate::front::sweep_value(&start, defs)?;
        let stop = crate::front::sweep_value(&stop, defs)?;
        let values = if let Some(scale) = ["dec", "oct", "log"].into_iter().find(|k| p.contains(k))
        {
            let n = value(&p.raw(scale)?)?;
            let (lo, hi) = (start.min(stop), start.max(stop));
            if lo <= 0. {
                return Err("logarithmic sweep requires positive endpoints".into());
            }
            if scale == "log" {
                let steps = crate::rf::positive_integer(n)?;
                let count = if lo == hi { 1 } else { steps as u64 + 1 };
                let mut values = crate::analysis::fixed_grid(lo, hi, count, true)?;
                if start > stop {
                    values.reverse();
                }
                values
            } else {
                density_grid(scale, n, start, stop)?
            }
        } else {
            let step = if p.contains("step") {
                value(&p.raw("step")?)?
            } else {
                let steps = if p.contains("lin") {
                    crate::rf::positive_integer(value(&p.raw("lin")?)?)?
                } else {
                    50
                };
                if start == stop {
                    1.
                } else {
                    (stop - start) / steps as f64
                }
            };
            crate::limits::points("Spectre sweep", crate::limits::linear(start, stop, step))?;
            DcSweep {
                source: String::new(),
                start,
                stop,
                step,
            }
            .values()?
        };
        for v in values {
            if key.eq_ignore_ascii_case("temp") && v <= -273.15 {
                return Err("invalid temperature sweep value".into());
            }
            axis.rows.push(vec![v]);
        }
    }
    if axis.rows.is_empty() {
        return Err("empty sweep".into());
    }
    Ok(axis)
}

fn take_tables(
    lines: &mut Vec<Line>,
    defs: &BTreeMap<String, String>,
) -> Result<BTreeMap<String, RowAxis>> {
    let mut tables = BTreeMap::new();
    let mut ordinary = Vec::new();
    let mut scope = ScopeDepth::default();
    let mut iter = std::mem::take(lines).into_iter();
    while let Some(line) = iter.next() {
        let (name, tail) = split(&line.text);
        if line.spice || tail.trim_end_matches('{').trim() != "paramset" || !tail.ends_with('{') {
            scope.top_level(&line);
            ordinary.push(line);
            continue;
        }
        if scope.subckts != 0 {
            // A local declaration cannot be referenced by a top-level sweep.
            if !iter
                .by_ref()
                .take_while(|row| {
                    let cmd = split(&row.text).0.to_ascii_lowercase();
                    !matches!(cmd.as_str(), "ends" | ".ends" | ".endif")
                        && (row.spice || !row.text.ends_with('{'))
                })
                .any(|row| !row.spice && row.text == "}")
            {
                return Err(format!("{}: unclosed paramset {name}", line.origin).into());
            }
            continue;
        }
        if scope.braces != 0 {
            return Err(format!(
                "{}: paramset {name} requires the top level of the deck",
                line.origin
            )
            .into());
        }
        let header = iter
            .next()
            .ok_or_else(|| format!("{}: missing paramset header", line.origin))?;
        let columns = fields(&header.text).map_err(|e| located(Some(&header.origin), e))?;
        let mut axis = RowAxis::new(Some(name), &columns, &header.origin)?;
        for key in &axis.columns {
            design_parameter(key, defs).map_err(|e| located(Some(&header.origin), e))?;
        }
        loop {
            let row = iter
                .next()
                .ok_or_else(|| format!("{}: unclosed paramset {name}", line.origin))?;
            if !row.spice && row.text == "}" {
                break;
            }
            let values = fields(&row.text).map_err(|e| located(Some(&row.origin), e))?;
            axis.push(
                &values,
                |s| crate::front::sweep_value(&super::front::expression(s)?, defs),
                &row.origin,
            )?;
        }
        if axis.rows.is_empty() || tables.insert(name.to_owned(), axis).is_some() {
            return Err(format!("{}: empty or duplicate paramset {name}", line.origin).into());
        }
    }

    *lines = ordinary;
    Ok(tables)
}

pub(super) fn take(
    lines: &mut Vec<Line>,
    wanted: Option<&str>,
    use_waveform: bool,
) -> Result<(Option<RowAxis>, bool)> {
    // None means inventory all analyses. Keep OP distinct until inline DC
    // scans have been separated from explicit sweep blocks.
    let wanted = match wanted {
        Some("sens") => Some("dc"),
        other => other,
    };
    let mut changed = false;
    // A standalone design-parameter DC scan is a sweep of operating
    // points. Reuse the row binder so dependent expressions and temperature
    // are reevaluated for each bias, with the original location throughout.
    let mut depth = ScopeDepth::default();
    for index in (0..lines.len())
        .filter(|&i| {
            depth.top_level(&lines[i]) && !lines[i].spice && lines[i].text.contains("param")
        })
        .collect::<Vec<_>>()
        .into_iter()
        .rev()
    {
        let line = &lines[index];
        let (name, tail) = split(&line.text);
        let (analysis, args) = split(tail);
        if analysis != "dc" {
            continue;
        }
        let p = fields(args)
            .and_then(|w| Params::read(&w))
            .map_err(|e| located(Some(&line.origin), e))?;
        if p.contains("param") && !p.contains("dev") {
            if wanted.is_some_and(|k| k != "dc") {
                lines.remove(index);
                changed = true;
                continue;
            }
            let cards = [
                format!("{name} sweep {args} {{"),
                format!("{name} dc"),
                "}".into(),
            ]
            .map(|text| Line {
                text,
                ..line.clone()
            });
            lines.splice(index..=index, cards);
        }
    }
    let has_blocks = lines.iter().any(|l| {
        !l.spice
            && l.text.ends_with('{')
            && matches!(
                split(split(&l.text).1).0.trim_end_matches('{'),
                "sweep" | "paramset"
            )
    });
    if !has_blocks {
        return Ok((None, changed));
    }
    // An explicit sweep around a DC operating point also applies to OP.
    let wanted = match wanted {
        Some("op") => Some("dc"),
        other => other,
    };
    let defs = top_defaults(lines)?;
    let original_len = lines.len();
    let mut tables = take_tables(lines, &defs)?;
    let sources = super::front::SweepSources::collect(lines)?;
    changed |= original_len != lines.len();
    let mut selected = None;
    let mut device = None;
    let mut scope = ScopeDepth::default();
    let mut iter = std::mem::take(lines).into_iter().enumerate();
    while let Some((index, line)) = iter.next() {
        let Some(header) = header(&line) else {
            scope.top_level(&line);
            lines.push(line);
            continue;
        };
        let at = &line.origin;
        changed = true;
        let mut p = fields(header)
            .and_then(|w| Params::read(&w))
            .map_err(|e| located(Some(at), e))?;
        let source =
            p.0.get("dev")
                .is_some_and(|name| sources.contains(index, name));
        let legacy_dc = source
            && ["values", "dec", "oct", "log"]
                .iter()
                .all(|k| !p.contains(k))
            && !p.contains("paramset")
            && p.0.get("param").is_none_or(|v| v == "dc");
        let mut saw_card = false;
        let mut active = false;
        let mut dc_operating_points = false;
        loop {
            let (_, mut child) = iter
                .next()
                .ok_or_else(|| format!("{at}: missing closing brace for sweep"))?;
            if !child.spice && child.text == "}" {
                break;
            }
            let name = child_analysis(&child)?;
            saw_card = true;
            if wanted.is_some_and(|k| k != name) {
                continue;
            }
            if name == "dc" && legacy_dc {
                child.outer = Some(Box::new((header.trim().into(), at.clone())));
            } else {
                active = true;
                if name == "dc" && source && p.contains("values") {
                    // A nested DC scan needs its own history for every outer row.
                    dc_operating_points = fields(&child.text)
                        .and_then(|words| Params::dc_params(&words[2..]))
                        .map_err(|e| located(Some(&child.origin), e))?
                        .0
                        .is_empty();
                }
            }
            lines.push(child);
        }
        if !saw_card {
            return Err(format!("{at}: empty Spectre sweep block").into());
        }
        if !active {
            continue;
        }
        if scope.subckts != 0 || scope.braces != 0 {
            return Err(format!("{at}: a corner row axis requires a top-level sweep").into());
        }
        if selected.is_some() {
            return Err(format!("{at}: multiple sweep axes for the selected analysis").into());
        }
        let bind = || -> Result<RowAxis> {
            p.annotate()?;
            let axis = if p.contains("paramset") {
                let name = p.raw("paramset")?;
                tables
                    .remove(&name)
                    .ok_or_else(|| format!("unknown paramset {name}"))?
            } else {
                let key = if p.contains("dev") {
                    let name = p.raw("dev")?;
                    let param = if p.contains("param") {
                        p.raw("param")?
                    } else {
                        "dc".into()
                    };
                    let key = format!("{name}_{param}").to_ascii_lowercase();
                    if defs.contains_key(&key) {
                        return Err(format!("duplicate sweep parameter {key}").into());
                    }
                    device = Some((name, param, key.clone(), at.clone()));
                    key
                } else {
                    let key = p.raw("param")?.to_ascii_lowercase();
                    design_parameter(&key, &defs)?;
                    key
                };
                let mut axis = scalar_axis(&mut p, &key, &defs, at)?;
                if let Some((name, param, ..)) = &device {
                    if source && param.eq_ignore_ascii_case("dc") {
                        axis.dc_source = Some(name.clone());
                        axis.dc_operating_points = dc_operating_points;
                    }
                }
                axis
            };
            p.finish()?;
            Ok(axis)
        };
        selected = Some(bind().map_err(|e| located(Some(at), e))?);
    }

    if let Some(rows) = &selected {
        // The native elaborator resolves every parameter again, including
        // aliases used only in the sweep. Give it the same temper binding.
        if defs.values().any(|expr| {
            expr.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .any(|name| name.eq_ignore_ascii_case("temper"))
        }) {
            let temp = defs.get("temper").map_or("27", String::as_str);
            lines.push(Line::directive(
                format!(".param temper={temp}"),
                rows.origin.clone(),
            ));
        }
        // Mixed-language decks can also carry an inner SPICE grid.
        inner_grid(lines, &defs, Some(rows), false)?;
    }
    if let (Some((name, param, key, at)), Some(rows)) = (device, &selected) {
        bind_device(lines, &name, &param, &key, &at, use_waveform)?;
        // Unlike a design parameter, the generated coordinate has no
        // declaration. Initial hierarchy specialization can read it before
        // per-row overrides are applied (e.g. in a cell-local guard).
        lines.push(Line::directive(
            format!(".param {key}={:e}", rows.rows[0][0]),
            at,
        ));
    }
    Ok((selected, changed))
}

pub(super) fn inner_grid(
    lines: &[Line],
    defs: &BTreeMap<String, String>,
    rows: Option<&RowAxis>,
    structural: bool,
) -> Result<crate::front::StepGrid> {
    let sources = crate::front::Sources::from_steps(
        lines.iter().filter(|l| l.spice).map(|l| l.text.as_str()),
    );
    let targets = super::sampling::source_steps(lines, &sources)?;
    let mut scope = ScopeDepth::default();
    let spice = lines
        .iter()
        .filter(|l| scope.top_level(l) && l.spice)
        .map(|l| (l.text.as_str(), Some(&l.origin)));
    crate::front::GridPlan::read(defs, spice, Default::default())?
        .sweep_grid(rows, targets, structural)
}

fn bind_device(
    lines: &mut [Line],
    name: &str,
    param: &str,
    key: &str,
    at: &SourceLine,
    use_waveform: bool,
) -> Result<()> {
    let cells = super::front::top_masters(lines)?;
    let mut scope = ScopeDepth::default();
    let mut found = false;
    for line in lines {
        if !scope.top_level(line) {
            continue;
        }
        if line.spice {
            // List sweeps bind the bias before elaboration, like a SPICE .step.
            if param.eq_ignore_ascii_case("dc") && split(&line.text).0.eq_ignore_ascii_case(name) {
                if let Some(text) =
                    crate::front::Sources::lower_swept_dc(&line.text, key, use_waveform)
                        .map_err(|e| located(Some(&line.origin), e))?
                {
                    line.text = text;
                    found = true;
                }
            }
            continue;
        }
        if !line.text.starts_with(name) {
            continue;
        }
        let words = fields(&line.text).map_err(|e| located(Some(&line.origin), e))?;
        if words.first() != Some(&name) {
            continue;
        }
        let Some(header) = super::front::device_header(&words, &cells) else {
            continue;
        };
        let mut params = Params::read(header.args).map_err(|e| located(Some(&line.origin), e))?;
        params.0.insert(param.to_ascii_lowercase(), key.into());
        found = true;
        line.text = format!(
            "{} {}",
            header.grouped(name),
            params.ordered_assignments(header.args)?
        );
    }
    found
        .then_some(())
        .ok_or_else(|| format!("{at}: unknown sweep device {name}").into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn descending_density_preserves_endpoints_across_extreme_ratios() -> Result<()> {
        let grid = density_grid("dec", 1., 1e300, 1e-300)?;
        assert_eq!(grid.len(), 601);
        assert_eq!(grid[0], 1e300);
        assert!((grid[400] / 1e-100 - 1.).abs() < 1e-12);
        assert_eq!(grid[600], 1e-300);
        Ok(())
    }

    #[test]
    fn sweep_source_case_follows_the_declaration_language() -> Result<()> {
        let deck = "simulator lang=spectre
Drive (in 0) vsource dc=1
simulator lang=spice
V1 out 0 1
iBias 0 out 2
simulator lang=spectre
s sweep dev=v1 start=0 stop=2 step=1 {
op1 dc
}";
        let mut lines = super::super::input::read(
            deck,
            Path::new("mixed.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .lines;
        let sources = super::super::front::SweepSources::collect(&lines)?;
        assert!(sources.contains(0, "IBIAS"));
        assert!(sources.contains(0, "Drive"));
        assert!(!sources.contains(0, "drive"));
        let (axis, _) = take(&mut lines, Some("dc"), false)?;
        assert!(axis.is_none());
        assert!(lines.last().unwrap().outer.is_some());
        Ok(())
    }

    #[test]
    fn sweep_after_an_else_block_uses_top_level_parameters() -> Result<()> {
        let deck = "simulator lang=spectre
if (1) {
} else {
}
parameters bias=2
s sweep param=bias values=[bias 3] {
op1 dc
}";
        let mut lines = super::super::input::read(
            deck,
            Path::new("cond.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .lines;
        let (axis, _) = take(&mut lines, Some("dc"), false)?;
        let axis = axis.unwrap();
        assert_eq!(axis.columns, ["bias"]);
        assert_eq!(axis.rows, [[2.], [3.]]);
        Ok(())
    }
}
