//! Select structural branches before processing includes and declarations.
use super::{
    alter, front,
    input::{self, Line},
    sweep, Template,
};
use crate::Result;
use std::{collections::BTreeMap, path::Path};
use zams_solve::{SourceLine, SpiceConditions};

#[derive(Default)]
pub(super) struct Conditions {
    pub bindings: BTreeMap<String, String>,
    pub defaults: Option<BTreeMap<String, String>>,
    // The evaluated predicates identify a selected path through the source,
    // including conditional includes. Skipped predicates stay unevaluated.
    pub path: Vec<bool>,
}

pub(super) fn compile(
    src: &str,
    path: &Path,
    dir: &Path,
    wanted: Option<&str>,
    flat: input::Flat,
    cards: &mut crate::cards::Cards,
) -> Result<()> {
    let source = Source {
        src,
        path,
        dir,
        wanted,
        alters: schedule(&flat.lines),
    };
    if source.alters.is_empty() {
        source.compile_epoch(None, flat.lines, &[], cards)
    } else {
        alter::epochs(flat, wanted, None, |index, lines, changes| {
            source.compile_epoch(Some(index), lines, changes, cards)
        })
    }
}

fn schedule(lines: &[Line]) -> Vec<(SourceLine, String)> {
    lines
        .iter()
        .filter(|l| alter::is_alter(l))
        .map(|l| (l.origin.clone(), l.text.clone()))
        .collect()
}

struct Source<'a> {
    src: &'a str,
    path: &'a Path,
    dir: &'a Path,
    wanted: Option<&'a str>,
    alters: Vec<(SourceLine, String)>,
}

impl Source<'_> {
    fn compile_epoch(
        &self,
        epoch: Option<usize>,
        lines: Vec<Line>,
        overrides: &[Line],
        cards: &mut crate::cards::Cards,
    ) -> Result<()> {
        let (dir, wanted) = (self.dir, self.wanted);
        let defaults = sweep::top_defaults(overrides)?;
        let select = |bindings, inputs: &mut _| -> Result<_> {
            let flat = input::read_bound(self.src, self.path, dir, inputs, bindings)?;
            if schedule(&flat.lines) != self.alters {
                return Err("structural condition changes the alter schedule".into());
            }
            let path = flat.conditions.path.clone();
            let Some(index) = epoch else {
                return Ok((path, flat.lines));
            };
            // Apply the same overlays to the newly selected declarations.
            let mut selected = None;
            alter::epochs(flat, wanted, Some(index), |_, lines, changes| {
                if sweep::top_defaults(changes)? != defaults {
                    return Err("structural condition changes the alter parameters".into());
                }
                selected = Some(lines);
                Ok(())
            })?;
            Ok((
                path,
                selected.ok_or("structural condition changes the alter analyses")?,
            ))
        };
        let lines = if defaults.is_empty() {
            lines
        } else {
            select(defaults.clone(), &mut cards.inputs)?.1
        };
        let analysis = if epoch.is_some() || wanted == Some("pz") {
            wanted
        } else {
            crate::cards::Cards::row_analysis(wanted)
        };
        let Some(rows) = sweep::take(&mut lines.clone(), analysis)?.0 else {
            return Template::read_lines(lines, dir, None, epoch, wanted, cards);
        };
        // Re-select before declaration lookup so each row sees only
        // its active models, includes and instances. Share compiled
        // templates between rows that took the same branches.
        let mut paths = BTreeMap::new();
        let mut variants = Vec::<Template>::new();
        let mut indices = Vec::new();
        for i in 0..rows.rows.len() {
            let mut bindings = defaults.clone();
            bindings.extend(rows.bindings(i).map(|(k, v)| (k.clone(), format!("{v:e}"))));
            let (path, lines) = select(bindings, &mut cards.inputs)?;
            let index = *paths.entry(path).or_insert(variants.len());
            if index == variants.len() {
                let mut branch = crate::cards::Cards {
                    meter_native_lines: cards.meter_native_lines,
                    ..Default::default()
                };
                Template::read_lines(lines, dir, None, epoch, wanted, &mut branch)?;
                let template = branch
                    .spectre
                    .pop()
                    .ok_or("conditional sweep requires a Spectre circuit")?;
                if template.rows.as_ref().is_none_or(|r| {
                    r.columns != rows.columns || r.rows != rows.rows || r.name != rows.name
                }) || variants
                    .first()
                    .is_some_and(|t| t.grid().axes() != template.grid().axes())
                {
                    return Err("structural condition changes the sweep grid".into());
                }
                cards.inputs.append(&mut branch.inputs);
                cards.statistics = cards.statistics.take().or(branch.statistics);
                variants.push(template);
            }
            indices.push(index);
        }
        let mut variants = variants.into_iter();
        let mut first = variants.next().ok_or("empty sweep")?;
        first.variant_by_row = indices;
        first.variants = variants.collect();
        cards.spectre.push(first);
        Ok(())
    }
}

struct Block {
    origin: SourceLine,
    // Ordinary braces (statistics, sweep, expressions) inside this arm.
    depth: usize,
    local: bool,
}

#[derive(Default)]
pub(super) struct Branches {
    choices: SpiceConditions,
    blocks: Vec<Block>,
    closed: bool,
    expect_open: bool,
}

fn keyword<'a>(text: &'a str, word: &str) -> Option<&'a str> {
    let rest = text.strip_prefix(word)?;
    (rest.is_empty() || rest.starts_with(['(', '{']) || rest.starts_with(char::is_whitespace))
        .then(|| rest.trim_start())
}

// A condition can itself contain braced expressions. Only the brace after
// the closing parenthesis opens a structural arm.
fn header(s: &str) -> Result<(&str, &str)> {
    let mut depth = 0;
    if s.starts_with('(') {
        for (i, c) in s.char_indices() {
            match c {
                '(' => depth += 1,
                ')' if depth == 1 => return Ok(s.split_at(i + 1)),
                ')' => depth -= 1,
                _ => (),
            }
        }
    }
    Err("expected Spectre if (condition)".into())
}

impl Branches {
    fn end(&mut self, out: &mut Vec<Line>) -> Result<()> {
        let block = self.blocks.pop().ok_or("unexpected Spectre }")?;
        if block.local {
            out.push(Line::directive(".endif".into(), block.origin));
        } else {
            self.choices.select(".endif", || -> Result<_> { Ok(0.) })?;
        }
        self.closed = false;
        Ok(())
    }

    pub(super) fn finish(mut self, out: &mut Vec<Line>) -> Result<()> {
        if self.closed {
            self.end(out)?;
        }
        if let Some(block) = self.blocks.last() {
            return Err(format!("{}: unclosed Spectre if block", block.origin).into());
        }
        Ok(())
    }

    pub(super) fn select<'a>(
        &mut self,
        mut text: &'a str,
        at: &SourceLine,
        conditions: &mut Conditions,
        in_cell: bool,
        out: &mut Vec<Line>,
    ) -> Result<Option<&'a str>> {
        let mut selected = None;
        while !text.is_empty() {
            if self.expect_open {
                text = text
                    .strip_prefix('{')
                    .ok_or("expected { after Spectre condition")?
                    .trim_start();
                self.expect_open = false;
                continue;
            }
            let alternate = keyword(text, "else");
            // Defer the pop because 'else' may start the next logical line.
            if self.closed && alternate.is_none() {
                self.end(out)?;
            }
            if alternate.is_some() && !self.closed {
                return Err("unexpected Spectre else".into());
            }
            let predicate = keyword(alternate.unwrap_or(text), "if");
            if let Some(body) = predicate.or(alternate) {
                let (expr, tail) = if predicate.is_some() {
                    header(body)?
                } else {
                    ("", body)
                };
                self.expect_open = true;
                self.closed = false;
                let directive = if alternate.is_none() {
                    self.blocks.push(Block {
                        origin: at.clone(),
                        depth: 0,
                        local: in_cell,
                    });
                    ".if"
                } else if predicate.is_some() {
                    ".elseif"
                } else {
                    ".else"
                };
                if self.blocks.last().unwrap().local {
                    // The caller can override any local default. Keep the
                    // entire chain until the hierarchy binds this instance.
                    let expr = front::condition(expr)?;
                    out.push(Line::directive(format!("{directive} {expr}"), at.clone()));
                } else {
                    self.choices.select(directive, || -> Result<_> {
                        if conditions.defaults.is_none() {
                            let mut defs = super::sweep::top_defaults(out)?;
                            defs.extend(conditions.bindings.clone());
                            conditions.defaults = Some(defs);
                        }
                        let value = crate::front::sweep_value(
                            &front::condition(expr)?,
                            conditions.defaults.as_ref().unwrap(),
                        )
                        .map_err(|e| format!("Spectre if requires a constant condition: {e}"))?;
                        conditions.path.push(value != 0.);
                        Ok(value)
                    })?;
                }
                text = tail.trim_start();
                continue;
            }
            let Some(block) = self.blocks.last_mut() else {
                if selected.is_some() {
                    return Err("unexpected text after Spectre if".into());
                }
                return Ok(Some(text));
            };
            let mut quote = None;
            let mut end = text.len();
            let mut chars = text.char_indices();
            while let Some((i, c)) = chars.next() {
                if quote.is_some() && c == '\\' {
                    chars.next();
                } else if quote == Some(c) {
                    quote = None;
                } else if quote.is_none() {
                    match c {
                        '"' | '\'' => quote = Some(c),
                        '{' => block.depth += 1,
                        '}' if block.depth == 0 => {
                            end = i;
                            self.closed = true;
                            break;
                        }
                        '}' => block.depth -= 1,
                        _ => (),
                    }
                }
            }
            let card = text[..end].trim_end();
            if !card.is_empty() && self.choices.select("", || -> Result<_> { Ok(0.) })? {
                if block.local {
                    out.push(Line {
                        text: card.into(),
                        spice: false,
                        origin: at.clone(),
                        inline: None,
                        primary: false,
                        outer: None,
                    });
                } else if selected.replace(card).is_some() {
                    return Err("expected one Spectre statement per line".into());
                }
            }
            text = text[end..].strip_prefix('}').unwrap_or("").trim_start();
        }
        Ok(selected)
    }
}

#[cfg(test)]
#[test]
fn nested_skipped_conditions_and_quoted_delimiters() -> Result<()> {
    let path = std::path::Path::new("test.scs");
    let flat = super::input::read(
        r#"parameters enabled=1
if (enabled) { a (p n) user text="} // {" } else if (unknown) { no }
if (0) { if (missing) { bad '}' } } else { b (p n) resistor r={1+{2}} }"#,
        path,
        path,
        &mut Default::default(),
    )?;
    let cards: Vec<_> = flat.lines.iter().map(|line| line.text.as_str()).collect();
    assert_eq!(
        cards,
        [
            "parameters enabled=1",
            r#"a (p n) user text="} // {""#,
            "b (p n) resistor r={1+{2}}"
        ]
    );
    Ok(())
}
