//! A table contributes one outer index, regardless of its number of columns.
use crate::{cards::split, Result};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{SourceLine, SpiceLine};

#[derive(Clone, PartialEq)]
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

fn valid_name(s: &str) -> bool {
    s.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        && s.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
}

// HSPICE also permits '+' on every complete row. Only names extend
// the header, and only an incomplete row can take more values.
pub(crate) struct DataLines {
    columns: usize,
    row_width: Option<usize>,
}

impl DataLines {
    pub fn new(args: &str) -> Self {
        Self {
            columns: split(args).1.split_whitespace().count(),
            row_width: None,
        }
    }

    pub fn continues(&mut self, text: &str, plus: bool) -> bool {
        let width = text.split_whitespace().count();
        match &mut self.row_width {
            None if self.columns == 0 || plus && text.split_whitespace().all(valid_name) => {
                self.columns += width;
                plus
            }
            Some(n) if plus && *n < self.columns => {
                *n += width;
                true
            }
            _ => {
                self.row_width = Some(width);
                false
            }
        }
    }
}

impl RowAxis {
    pub fn new(name: Option<&str>, columns: &[&str], origin: &SourceLine) -> Result<Self> {
        if columns.is_empty() || name.is_some_and(|n| !valid_name(n)) {
            return Err(
                format!("{origin}: invalid table name or missing parameter columns").into(),
            );
        }
        let name = name.map(str::to_ascii_lowercase);
        let mut seen: BTreeSet<_> = name.iter().cloned().collect();
        let mut keys = Vec::new();
        for col in columns {
            let key = col.to_ascii_lowercase();
            if !valid_name(col) || !seen.insert(key.clone()) {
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

// A wire objective can depend on the elaborated .sens or .meas card.
// Keep grids visible for discovery without binding unrelated parameters.
#[derive(Default)]
pub(crate) struct Tables {
    axes: BTreeMap<String, RowAxis>,
    references: Vec<(String, String, SourceLine)>,
    standalone_dc: bool,
    measures: BTreeMap<String, String>,
    pub tran: bool,
    pub deferred_tran: bool,
    pub hb_autonomous: bool,
    ac_grid: bool,
    sens_ac: Option<bool>,
}

impl Tables {
    pub fn is_empty(&self) -> bool {
        self.references.is_empty()
    }

    pub fn metric_name(spec: &str) -> String {
        let name = spec.split_once(['<', '>']).map_or(spec, |(name, _)| name);
        name.trim().to_ascii_lowercase()
    }

    pub fn measure_analysis(&self, name: Option<&str>) -> Option<&str> {
        if let Some(name) = name {
            return self.measures.get(name).map(String::as_str);
        }
        // ECO accepts an implicit measurement when there is exactly one.
        if self.measures.len() == 1 {
            return self.measures.values().next().map(String::as_str);
        }
        None
    }

    // Match wire::objective before binding parameters. A named FIND
    // selects AC, otherwise .sens takes precedence over the .ac grid.
    pub fn wire_analysis(&self, probe: Option<&str>) -> Option<&'static str> {
        let name = probe.map(Self::metric_name);
        let measure = (name.is_some() || self.sens_ac.is_none())
            && self.measure_analysis(name.as_deref()).is_some();
        // A bare name can refer to an instance's FIND. Only elaboration
        // can distinguish that from an unknown objective.
        if !measure && name.is_some_and(|s| !s.contains('(')) {
            None
        } else if measure || self.sens_ac.unwrap_or(self.ac_grid) {
            Some("ac")
        } else {
            Some("dc")
        }
    }

    // A conditional analysis can only be resolved on an elaborated
    // point. If that point needs a table-only parameter, accept a candidate
    // row only if the resulting objective actually selects its analysis.
    pub fn discover<T: AsRef<str>>(
        cards: &mut crate::cards::Cards,
        analyses: &[&str],
        discover: impl Fn(&crate::cards::Cards) -> Result<T>,
    ) -> Result<T> {
        // Even a trial elaboration must not require table-only parameters
        // from grids that cannot supply this objective.
        let tables = cards.pending_tables.as_mut().unwrap();
        tables.retain_grids(&mut cards.lines, |cmd| analyses.contains(&cmd));
        cards.full_lines.take();
        let error = match discover(cards) {
            Ok(kind) => return Ok(kind),
            Err(error) => error,
        };
        let mut tables = cards.pending_tables.take().unwrap();
        let mut result = Err(error);
        for (cmd, name, _) in &tables.references {
            let Some(axis) = tables.axes.remove(name) else {
                continue;
            };
            cards.rows = Some(axis);
            let candidate = discover(cards);
            tables.axes.insert(name.clone(), cards.rows.take().unwrap());
            if candidate
                .as_ref()
                .is_ok_and(|kind| kind.as_ref() == &cmd[1..])
            {
                result = candidate;
                break;
            }
        }
        cards.pending_tables = Some(tables);
        result
    }

    fn retain_grids(&mut self, lines: &mut Vec<SpiceLine>, keep: impl Fn(&str) -> bool) {
        let mut inactive = BTreeSet::new();
        self.references.retain(|(cmd, _, at)| {
            let active = keep(cmd);
            if !active {
                inactive.insert((at.file.clone(), at.line));
            }
            active
        });
        if !inactive.is_empty() {
            lines.retain(|line| {
                line.source
                    .as_ref()
                    .is_none_or(|at| !inactive.contains(&(at.file.clone(), at.line)))
            });
        }
    }

    pub fn select(
        mut self,
        lines: &mut Vec<SpiceLine>,
        analysis: Option<&str>,
    ) -> Result<Option<RowAxis>> {
        let mut selected = None;
        let mut swept = BTreeSet::new();
        if let Some(kind) = analysis {
            self.retain_grids(lines, |cmd| kind == &cmd[1..]);
        }
        for (cmd, name, at) in self.references {
            if selected.as_ref().is_some_and(|(prev, _)| prev != &name) {
                return Err(format!("{at}: conflicting data sweeps").into());
            }
            selected = Some((name, at));
            swept.insert(cmd);
        }
        let Some((name, at)) = selected else {
            return Ok(None);
        };
        let mut axis = self
            .axes
            .remove(&name)
            .ok_or_else(|| format!("{at}: unknown .data table {name}"))?;
        axis.standalone_dc_table = self.standalone_dc && swept.contains(".dc");
        if axis.standalone_dc_table {
            swept.insert(".op".into());
        }
        axis.swept_analyses = swept;
        Ok(Some(axis))
    }
}

pub fn hspice(
    lines: &mut Vec<SpiceLine>,
    analysis: Option<&str>,
    single: crate::front::analysis_cards::Single,
) -> Result<Option<RowAxis>> {
    // Unrelated analysis cards are discarded during the read.
    read_hspice(lines, analysis, single)?.select(lines, None)
}

// Resolve references after collecting declarations so a table can follow its analysis.
pub(crate) fn read_hspice(
    lines: &mut Vec<SpiceLine>,
    analysis: Option<&str>,
    mut single: crate::front::analysis_cards::Single,
) -> Result<Tables> {
    let mut tables = Tables::default();
    if !lines.iter().any(|l| {
        let (cmd, args) = split(&l.text);
        cmd.eq_ignore_ascii_case(".data")
            || is_analysis(cmd) && args.to_ascii_lowercase().contains("data")
    }) {
        return Ok(tables);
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
    // Fourier analysis consumes the transient window. Standalone analyses
    // also replay that window for assertions, including each table row.
    let needs_tran = analysis == Some("four")
        || lines
            .iter()
            .any(|line| split(&line.text).0.eq_ignore_ascii_case(".assert"));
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
        if subckts == 0 && (crate::cards::is_include(&cmd) || !top_level && cmd == ".tran") {
            tables.deferred_tran = true;
        }
        if top_level && analysis.is_none() {
            match cmd.as_str() {
                ".tran" => tables.tran = true,
                ".hb" => tables.hb_autonomous = split(args).0.eq_ignore_ascii_case("auto"),
                ".ac" => tables.ac_grid = true,
                ".sens" => {
                    // .sens V(p[,n]) or I(branch), optionally followed by
                    // DC or AC and its grid. Leave validation to the parser.
                    tables.sens_ac = args.split_once(')').map(|(_, tail)| {
                        split(tail.trim_start_matches([',', ' ', '\t']))
                            .0
                            .eq_ignore_ascii_case("ac")
                    });
                }
                ".meas" | ".measure" => {
                    let (kind, fields) = split(args);
                    tables.measures.insert(
                        split(fields).0.to_ascii_lowercase(),
                        kind.to_ascii_lowercase(),
                    );
                }
                _ => (),
            }
        }
        // A standalone table below becomes .op. Catch a second unconditional
        // .dc at its original site before losing that distinction.
        if top_level && cmd == ".dc" {
            single.check(&cmd, line.source.as_ref())?;
        }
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
            if axis.rows.is_empty()
                || tables
                    .axes
                    .insert(name.to_ascii_lowercase(), axis)
                    .is_some()
            {
                return Err(format!("{at}: empty or duplicate .data table {name}").into());
            }
            continue;
        }
        if alter
            && subckts == 0
            && (tables.standalone_dc && cmd == ".op"
                || tables.references.iter().any(|(swept, _, _)| swept == &cmd))
        {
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
            if analysis.is_some_and(|k| k != &cmd[1..]) && !(needs_tran && cmd == ".tran") {
                continue;
            }
            if !top_level {
                ordinary.push(line);
                continue;
            }
            tables
                .references
                .push((cmd.clone(), name.to_ascii_lowercase(), at.clone()));
            let args = before.trim_end();
            let args = match args.split_whitespace().next_back() {
                Some(last) if last.eq_ignore_ascii_case("sweep") => {
                    args[..args.len() - last.len()].trim_end()
                }
                _ => args,
            };
            line.text = if cmd == ".dc" && args.is_empty() {
                tables.standalone_dc = true;
                ".op".into()
            } else {
                format!("{cmd} {args}")
            };
        }
        ordinary.push(line);
    }
    *lines = ordinary;
    Ok(tables)
}

pub(super) fn alter_replacement(line: &SpiceLine) -> Box<dyn std::error::Error> {
    crate::front::located(
        line,
        "replacing a .data analysis in an .alter case is unsupported",
    )
    .into()
}
