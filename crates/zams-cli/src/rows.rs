//! A table contributes one outer index, regardless of its number of columns.
use crate::{cards::split, Result};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{SourceLine, SpiceLine};

#[derive(PartialEq)]
pub(crate) struct RowAxis {
    pub name: Option<String>,
    pub columns: Vec<String>,
    pub rows: Vec<Vec<f64>>,
    pub origin: SourceLine,
    // Spectre sweep blocks are stored outermost first. The stride counts
    // combinations of all faster axes, including repeated table rows.
    inner: Vec<RowAxis>,
    stride: usize,
    pub restart_no: bool,
    // Spectre device rows replace this source's DC value during lowering.
    pub dc_source: Option<String>,
    pub dc_operating_points: bool,
    // An inline Spectre dc param= scan is one curve per independent corner.
    pub dc_parameter: bool,
    // A Spectre temp row leaves a user-declared temper available to inner axes.
    pub independent_temper: bool,
    // HSPICE .dc data=NAME supplies the entire sweep, one .op per row.
    pub standalone_dc_table: bool,
    pub swept_analyses: BTreeSet<String>,
}

impl RowAxis {
    pub fn new(name: Option<&str>, columns: &[&str], origin: &SourceLine) -> Result<Self> {
        let valid = |s: &str| {
            s.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
                && s.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
        };
        if columns.is_empty() || name.is_some_and(|n| !valid(n)) {
            return Err(
                format!("{origin}: invalid table name or missing parameter columns").into(),
            );
        }
        let name = name.map(str::to_ascii_lowercase);
        let mut seen: BTreeSet<_> = name.iter().cloned().collect();
        let mut keys = Vec::new();
        for col in columns {
            let key = col.to_ascii_lowercase();
            if !valid(col) || !seen.insert(key.clone()) {
                return Err(format!("{origin}: invalid or duplicate row axis {col}").into());
            }
            keys.push(key);
        }
        Ok(Self {
            name,
            columns: keys,
            rows: vec![],
            origin: origin.clone(),
            inner: Vec::new(),
            stride: 1,
            restart_no: false,
            dc_source: None,
            dc_operating_points: false,
            dc_parameter: false,
            independent_temper: false,
            standalone_dc_table: false,
            swept_analyses: BTreeSet::new(),
        })
    }

    pub fn push(
        &mut self,
        fields: &[&str],
        parse: impl Fn(&str) -> Result<f64>,
        at: &SourceLine,
    ) -> Result<()> {
        if fields.len() != self.columns.len() {
            return Err(format!(
                "{at}: expected {} table values, got {}",
                self.columns.len(),
                fields.len()
            )
            .into());
        }
        let row = fields
            .iter()
            .zip(&self.columns)
            .map(|(field, key)| {
                let v =
                    parse(field).map_err(|e| format!("{at}: invalid {key} value {field}: {e}"))?;
                if !v.is_finite() || (key == "temp" && v <= -273.15) {
                    return Err(format!("{at}: invalid {key} value {field}").into());
                }
                Ok(v)
            })
            .collect::<Result<_>>()?;
        self.rows.push(row);
        Ok(())
    }

    pub fn nest(&mut self, axis: Self) -> Result<()> {
        let count = axis.rows.len();
        crate::limits::points("nested Spectre sweep", self.len().saturating_mul(count))?;
        let mut labels: BTreeSet<_> = self.labels().collect();
        for label in axis.labels() {
            if !labels.insert(label) {
                return Err(format!("duplicate nested sweep axis {label}").into());
            }
        }
        // The entire product fits the point limit and all axes are nonempty.
        self.stride *= count;
        for inner in &mut self.inner {
            inner.stride *= count;
        }
        self.inner.push(axis);
        Ok(())
    }

    pub fn len(&self) -> usize {
        self.rows.len() * self.stride
    }

    pub fn axes(&self) -> impl Iterator<Item = &Self> {
        std::iter::once(self).chain(&self.inner)
    }

    pub fn innermost(&self) -> &Self {
        self.inner.last().unwrap_or(self)
    }

    pub fn labels(&self) -> impl Iterator<Item = &String> {
        self.axes()
            .flat_map(|axis| axis.name.iter().chain(&axis.columns))
    }

    pub fn parameters(&self) -> impl Iterator<Item = &String> {
        self.axes().flat_map(|axis| &axis.columns)
    }

    pub fn index(&self, point: usize) -> usize {
        point / self.stride % self.rows.len()
    }

    pub fn indices(&self, point: usize) -> impl Iterator<Item = (&String, f64)> {
        self.axes()
            .filter_map(move |axis| Some((axis.name.as_ref()?, axis.index(point) as f64)))
    }

    pub fn bindings(&self, row: usize) -> impl Iterator<Item = (&String, f64)> {
        self.axes().flat_map(move |axis| {
            axis.columns
                .iter()
                .zip(axis.rows[axis.index(row)].iter().copied())
        })
    }
}

fn is_analysis(cmd: &str) -> bool {
    [".dc", ".tran", ".ac", ".noise", ".stb", ".sp"]
        .iter()
        .any(|k| cmd.eq_ignore_ascii_case(k))
}

pub(crate) fn data_reference<'a>(
    cmd: &str,
    args: &'a str,
) -> Result<Option<(&'a str, &'a str, &'a str)>> {
    if is_analysis(cmd) && args.contains('=') && args.to_ascii_lowercase().contains("data") {
        crate::cards::scalar_option(args, "data")
    } else {
        Ok(None)
    }
}

// Resolve references after collecting declarations so a table can follow its analysis.
pub fn hspice(lines: &mut Vec<SpiceLine>, analysis: Option<&str>) -> Result<Option<RowAxis>> {
    if !lines.iter().any(|l| {
        let (cmd, args) = split(&l.text);
        cmd.eq_ignore_ascii_case(".data")
            || is_analysis(cmd) && args.to_ascii_lowercase().contains("data")
    }) {
        return Ok(None);
    }
    // XF inherits the AC grid, including its row axis, unless the deck
    // supplies an XF grid of its own. A CLI frequency override keeps rows.
    let mut top = crate::cards::top_level();
    let analysis = if analysis == Some("xf")
        && !lines.iter().any(|line| {
            let cmd = split(&line.text).0;
            top(cmd) && cmd.eq_ignore_ascii_case(".xf")
        }) {
        Some("ac")
    } else {
        analysis
    };
    let mut tables = BTreeMap::new();
    let mut selected = None;
    let mut standalone_dc_table = false;
    let mut swept_analyses = BTreeSet::new();
    let mut ordinary = Vec::with_capacity(lines.len());
    let mut cards = std::mem::take(lines).into_iter();
    let mut subckts = 0usize;
    let mut conditions = 0usize;
    let mut alter = false;
    while let Some(mut line) = cards.next() {
        let (cmd, args) = split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        match cmd.as_str() {
            ".subckt" => subckts += 1,
            ".ends" => subckts = subckts.saturating_sub(1),
            ".if" => conditions += 1,
            ".endif" => conditions = conditions.saturating_sub(1),
            ".alter" => alter = true,
            _ => (),
        }
        let top_level = subckts == 0 && conditions == 0 && !alter;
        if cmd == ".data" {
            let at = line
                .source
                .as_ref()
                .ok_or("missing .data source location")?;
            if !top_level {
                // This declaration cannot supply the invocation-wide grid. Keep
                // its header for a diagnostic if elaboration selects this scope.
                if !cards
                    .by_ref()
                    .take_while(|row| {
                        let cmd = split(&row.text).0.to_ascii_lowercase();
                        !matches!(
                            cmd.as_str(),
                            "ends"
                                | ".ends"
                                | ".endif"
                                | ".else"
                                | ".elseif"
                                | ".alter"
                                | ".end"
                                | ".data"
                        )
                    })
                    .any(|row| row.text.eq_ignore_ascii_case(".enddata"))
                {
                    return Err(format!("{at}: missing .enddata").into());
                }
                ordinary.push(line);
                continue;
            }
            let (name, header) = split(args);
            let continuation;
            let (header, header_at) = if header.is_empty() {
                continuation = cards
                    .next()
                    .ok_or_else(|| format!("{at}: missing .data columns"))?;
                (
                    continuation.text.as_str(),
                    continuation.source.as_ref().unwrap_or(at),
                )
            } else {
                (header, at)
            };
            let mut axis = RowAxis::new(
                Some(name),
                &header.split_whitespace().collect::<Vec<_>>(),
                header_at,
            )?;
            loop {
                let row = cards
                    .next()
                    .ok_or_else(|| format!("{at}: missing .enddata for {name}"))?;
                if row.text.eq_ignore_ascii_case(".enddata") {
                    break;
                }
                axis.push(
                    &row.text.split_whitespace().collect::<Vec<_>>(),
                    crate::expr::scalar,
                    row.source.as_ref().unwrap_or(at),
                )?;
            }
            if axis.rows.is_empty() || tables.insert(name.to_ascii_lowercase(), axis).is_some() {
                return Err(format!("{at}: empty or duplicate .data table {name}").into());
            }
            continue;
        }
        if alter && subckts == 0 && swept_analyses.contains(&cmd) {
            if conditions == 0 {
                return Err(alter_replacement(&line));
            }
            // Elaboration checks replacements in a conditional after selecting its arm.
            ordinary.push(line);
            continue;
        }
        if let Some((before, name, after)) = data_reference(&cmd, args)? {
            let at = line
                .source
                .as_ref()
                .ok_or("missing analysis source location")?;
            if !after.trim().is_empty() {
                return Err(format!("{at}: expected data=NAME at end of analysis").into());
            }
            if analysis.is_some_and(|k| k != &cmd[1..]) {
                continue;
            }
            if !top_level {
                ordinary.push(line);
                continue;
            }
            let key = name.to_ascii_lowercase();
            if selected.as_ref().is_some_and(|(prev, _)| prev != &key) {
                return Err(format!("{at}: conflicting data sweeps").into());
            }
            swept_analyses.insert(cmd.clone());
            selected = Some((key, at.clone()));
            let args = before.trim_end();
            let args = match args.split_whitespace().next_back() {
                Some(last) if last.eq_ignore_ascii_case("sweep") => {
                    args[..args.len() - last.len()].trim_end()
                }
                _ => args,
            };
            line.text = if cmd == ".dc" && args.is_empty() {
                standalone_dc_table = true;
                swept_analyses.insert(".op".into());
                ".op".into()
            } else {
                format!("{cmd} {args}")
            };
        }
        ordinary.push(line);
    }
    *lines = ordinary;
    selected
        .map(|(name, at)| {
            let mut axis = tables
                .remove(&name)
                .ok_or_else(|| format!("{at}: unknown .data table {name}"))?;
            axis.standalone_dc_table = standalone_dc_table;
            axis.swept_analyses = swept_analyses;
            Ok(axis)
        })
        .transpose()
}

pub(super) fn alter_replacement(line: &SpiceLine) -> Box<dyn std::error::Error> {
    crate::front::located(
        line,
        "replacing a .data analysis in an .alter case is unsupported",
    )
    .into()
}
