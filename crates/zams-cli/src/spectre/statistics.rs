//! Spectre statistical declarations. Draws are functions of identities, never
//! of the order in which a worker visits a declaration or an instance.
use super::{error, front::expression, input::Line, located};
use crate::{front::DrawKey, Result};
use std::collections::BTreeMap;
use zams_solve::SourceLine;

mod correlation;
pub(crate) mod normal;
pub(crate) use correlation::{cholesky, Trial};
use correlation::{Correlation, Correlations};

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Variation {
    All,
    Process,
    Mismatch,
}

impl Variation {
    pub(crate) fn parse(s: &str) -> Result<Self> {
        match s {
            "all" => Ok(Self::All),
            "process" => Ok(Self::Process),
            "mismatch" => Ok(Self::Mismatch),
            _ => Err("--variation requires all, process or mismatch".into()),
        }
    }
}

#[derive(Clone, Copy)]
enum Dist {
    Gauss,
    Lnorm,
    Unif,
}

pub(crate) struct Vary {
    dist: Dist,
    width: String,
    percent: bool,
    truncate: String,
    origin: SourceLine,
}

#[derive(Default)]
pub(crate) struct Laws {
    pub(crate) process: Option<Vary>,
    pub(crate) mismatch: Option<Vary>,
}
#[derive(Default)]
pub(crate) struct Statistics {
    laws: BTreeMap<String, Laws>,
    correlations: Correlations,
}

impl Statistics {
    pub(crate) fn names(&self) -> impl Iterator<Item = &String> {
        self.laws.keys()
    }
    pub(crate) fn laws(&self, name: &str) -> Option<&Laws> {
        self.laws.get(name)
    }

    // Consume only active Spectre statements (after include/section selection).
    // Braces delimit statements even when a small block fits on one line.
    pub(super) fn take(lines: &mut Vec<Line>) -> Result<Option<Self>> {
        let starts_block = |line: &Line| {
            !line.spice
                && line
                    .text
                    .split(|c: char| c.is_whitespace() || c == '{')
                    .next()
                    == Some("statistics")
        };
        if !lines.iter().any(starts_block) {
            return Ok(None);
        }
        let mut result = Self::default();
        let mut ordinary = Vec::new();
        let mut correlations = Vec::new();
        let mut tokens = Vec::new();
        let mut depth = 0usize;
        for line in lines.drain(..) {
            if tokens.is_empty() && !starts_block(&line) {
                ordinary.push(line);
                continue;
            }
            if line.spice {
                return Err(error(format!(
                    "{}: language switch inside statistics",
                    line.origin
                )));
            }
            for word in line
                .text
                .split_inclusive(['{', '}', '=', '[', ']'])
                .flat_map(|part| {
                    let end = part.trim_end_matches(['{', '}', '=', '[', ']']);
                    end.split_whitespace()
                        .chain((end.len() != part.len()).then(|| &part[end.len()..]))
                })
            {
                match word {
                    "{" => depth += 1,
                    "}" => {
                        depth = depth.checked_sub(1).ok_or_else(|| {
                            error(format!("{}: unexpected closing brace", line.origin))
                        })?
                    }
                    _ => (),
                }
                tokens.push((word.to_owned(), line.origin.clone()));
                if depth == 0 && tokens.len() > 1 {
                    result.block(&tokens, &mut correlations)?;
                    tokens.clear();
                }
            }
        }
        if let Some((_, loc)) = tokens.first() {
            return Err(error(format!("{loc}: unclosed statistics block")));
        }
        result.correlations = Correlations::compile(&result.laws, correlations)?;
        *lines = ordinary;
        Ok(Some(result))
    }

    fn block(
        &mut self,
        tokens: &[(String, SourceLine)],
        correlations: &mut Vec<Correlation>,
    ) -> Result<()> {
        let mut p = Parser { tokens, i: 0 };
        let mut global = None;
        let mut laws = Vec::new();
        p.expect("statistics")?;
        p.expect("{")?;
        while p.peek() != Some("}") {
            match p.word()? {
                "truncate" => p.truncate(&mut global)?,
                "correlate" => correlations.push(p.correlate(None)?),
                group @ ("process" | "mismatch") => {
                    p.expect("{")?;
                    let mut limit = None;
                    let start = laws.len();
                    while p.peek() != Some("}") {
                        let origin = p.origin().clone();
                        match p.word()? {
                            "truncate" => p.truncate(&mut limit)?,
                            "correlate" => correlations.push(p.correlate(Some(group))?),
                            "vary" => {
                                if matches!(p.peek(), None | Some("{" | "}" | "[" | "]" | "="))
                                    || p.tokens.get(p.i + 1).is_some_and(|t| t.0 == "=")
                                {
                                    return Err(error(format!(
                                        "{origin}: expected vary parameter name"
                                    )));
                                }
                                let name = p.word()?.to_ascii_lowercase();
                                let law = p.vary(origin)?;
                                laws.push((group, name, law, None));
                            }
                            w => return Err(p.unexpected(w)),
                        }
                    }
                    p.expect("}")?;
                    for (_, _, _, value) in &mut laws[start..] {
                        value.clone_from(&limit);
                    }
                }
                w => return Err(p.unexpected(w)),
            }
        }
        p.expect("}")?;
        if let Some(w) = p.peek() {
            return Err(p.unexpected(w));
        }
        for (group, name, mut law, limit) in laws {
            if let Some(limit) = limit.or_else(|| global.clone()) {
                law.truncate = limit;
            }
            let laws = self.laws.entry(name.clone()).or_default();
            let slot = if group == "process" {
                &mut laws.process
            } else {
                &mut laws.mismatch
            };
            if slot.is_some() {
                return Err(error(format!(
                    "{}: duplicate {group} vary {name}",
                    law.origin
                )));
            }
            *slot = Some(law);
        }
        Ok(())
    }
}

struct Parser<'a> {
    tokens: &'a [(String, SourceLine)],
    i: usize,
}
impl<'a> Parser<'a> {
    fn origin(&self) -> &SourceLine {
        &self.tokens[self.i.min(self.tokens.len() - 1)].1
    }
    fn peek(&self) -> Option<&'a str> {
        self.tokens.get(self.i).map(|t| t.0.as_str())
    }
    fn word(&mut self) -> Result<&'a str> {
        let s = self
            .peek()
            .ok_or_else(|| error(format!("{}: incomplete statistics block", self.origin())))?;
        self.i += 1;
        Ok(s)
    }
    fn unexpected(&self, w: &str) -> Box<dyn std::error::Error> {
        error(format!(
            "{}: unsupported statistics statement {w}",
            self.tokens[self.i.saturating_sub(1)].1
        ))
    }
    fn expect(&mut self, s: &str) -> Result<()> {
        if self.peek() != Some(s) {
            return Err(error(format!(
                "{}: expected {s} in statistics",
                self.origin()
            )));
        }
        self.i += 1;
        Ok(())
    }
    // A value ends at the next assignment, statement keyword or block boundary.
    fn value(&mut self) -> Result<String> {
        let start = self.i;
        while self.peek().is_some_and(|w| {
            !matches!(
                w,
                "{" | "}" | "vary" | "truncate" | "process" | "mismatch" | "correlate"
            ) && self.tokens.get(self.i + 1).is_none_or(|t| t.0 != "=")
        }) {
            self.i += 1;
        }
        if start == self.i {
            return Err(error(format!(
                "{}: expected statistics option value",
                self.tokens[start.saturating_sub(1)].1
            )));
        }
        Ok(self.tokens[start..self.i]
            .iter()
            .map(|t| t.0.as_str())
            .collect::<Vec<_>>()
            .join(" "))
    }
    fn truncate(&mut self, limit: &mut Option<String>) -> Result<()> {
        let loc = &self.tokens[self.i - 1].1;
        if self.peek() == Some("tr") {
            self.expect("tr")?;
            self.expect("=")?;
        } else if self.peek() == Some("=") {
            self.expect("=")?;
        }
        let expr = expression(&self.value()?).map_err(|e| located(Some(loc), e))?;
        let parsed = crate::expr::Expr::parse(&expr)
            .map_err(|e| error(format!("{loc}: invalid truncation limit: {e}")))?;
        // Joint rejection needs constant limits even for coordinates that
        // aren't bound in this instance. Leave scoped expressions for binding.
        let expr = if parsed.independent(false) {
            let value = parsed
                .constant_value()
                .map_err(|_| error(format!("{loc}: non-finite truncation limit")))?;
            if value == 0. {
                return Err(error(format!("{loc}: zero truncation limit")));
            }
            format!("{value:e}")
        } else {
            expr
        };
        if limit.replace(expr).is_some() {
            return Err(error(format!("{loc}: duplicate truncation limit")));
        }
        Ok(())
    }
    fn vary(&mut self, origin: SourceLine) -> Result<Vary> {
        let mut args = BTreeMap::new();
        while let Some(k) = self.peek() {
            if matches!(k, "}" | "vary" | "truncate" | "correlate") {
                break;
            }
            self.word()?;
            self.expect("=")?;
            let value = self.value()?;
            if args.insert(k.to_ascii_lowercase(), value).is_some() {
                return Err(error(format!(
                    "{origin}: invalid or duplicate vary option {k}"
                )));
            }
        }
        let dist = match args.remove("dist").as_deref() {
            Some("gauss") => Dist::Gauss,
            Some("lnorm") => Dist::Lnorm,
            Some("unif") => Dist::Unif,
            _ => {
                return Err(error(format!(
                    "{origin}: vary requires dist=gauss, lnorm or unif"
                )))
            }
        };
        let key = if matches!(dist, Dist::Unif) {
            "n"
        } else {
            "std"
        };
        let width = args
            .remove(key)
            .ok_or_else(|| error(format!("{origin}: vary requires {key}")))?;
        let width = expression(&width).map_err(|e| located(Some(&origin), e))?;
        crate::expr::Expr::parse(&width)
            .map_err(|e| error(format!("{origin}: invalid vary {key}: {e}")))?;
        let percent = match args.remove("percent").as_deref() {
            Some("yes") => true,
            None | Some("no") => false,
            _ => return Err(error(format!("{origin}: percent requires yes or no"))),
        };
        if let Some(k) = args.keys().next() {
            return Err(error(format!("{origin}: unsupported vary option {k}")));
        }
        Ok(Vary {
            dist,
            width,
            percent,
            // Negative limits select the unbounded normal in both draw paths.
            truncate: if matches!(dist, Dist::Gauss) {
                "-1"
            } else {
                "4"
            }
            .into(),
            origin,
        })
    }
}

impl Vary {
    fn draw(
        &self,
        nominal: f64,
        multiplier: f64,
        key: DrawKey,
        eval: &mut impl FnMut(&str) -> Result<f64>,
        defer_cutoff: bool,
        normal: impl FnOnce(f64) -> Result<f64>,
    ) -> Result<f64> {
        self.sample(nominal, multiplier, key, eval, defer_cutoff, normal)
            .map_err(|e| located(Some(&self.origin), e))
    }

    fn sample(
        &self,
        nominal: f64,
        multiplier: f64,
        key: DrawKey,
        eval: &mut impl FnMut(&str) -> Result<f64>,
        defer_cutoff: bool,
        normal: impl FnOnce(f64) -> Result<f64>,
    ) -> Result<f64> {
        let width = eval(&self.width)?;
        if width < 0. {
            return Err("negative statistical width".into());
        }
        // Parallel copies average independent mismatch. Keep standardized
        // draws, correlations and truncation unchanged.
        let width = width / multiplier.sqrt();
        let width = match (self.percent, self.dist) {
            (true, Dist::Lnorm) => width / 100.,
            (true, Dist::Gauss | Dist::Unif) => nominal.abs() * (width / 100.),
            (false, _) => width,
        };
        if key.strict_widths() && !(width.is_finite() && width > 0.) {
            return Err("high-sigma statistics require finite positive width".into());
        }

        let x = match self.dist {
            Dist::Unif => {
                let u = key.frozen_value().map_or_else(
                    || 2. * key.uniform() - 1.,
                    |z| {
                        if key.injected() {
                            (1. - 2. * normal::survival(z.abs())).copysign(z)
                        } else {
                            z / 3_f64.sqrt()
                        }
                    },
                );
                width.mul_add(u, nominal)
            }
            Dist::Gauss | Dist::Lnorm => {
                let limit = if defer_cutoff {
                    f64::INFINITY
                } else {
                    eval(&self.truncate)?
                };
                if limit == 0. {
                    return Err("zero truncation limit".into());
                }
                let limit = if limit < 0. { f64::INFINITY } else { limit };
                let z = normal(limit)?;
                if matches!(self.dist, Dist::Gauss) {
                    width.mul_add(z, nominal)
                } else {
                    if nominal <= 0. {
                        return Err("lnorm requires a positive nominal value".into());
                    }
                    nominal * (width * z).exp()
                }
            }
        };
        if !x.is_finite() {
            return Err("non-finite statistical sample".into());
        }
        Ok(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_tails_require_explicit_truncation() -> Result<()> {
        for (cut, bounded) in [("", false), ("truncate=4", true)] {
            let mut lines = vec![Line {
                text: format!("statistics {{ process {{ vary x dist=gauss std=1 {cut} }} }}"),
                spice: false,
                origin: SourceLine {
                    file: std::path::Path::new("tail.scs").into(),
                    line: 1,
                },
                inline: None,
                primary: false,
                outer: None,
                include: None,
            }];
            let stats = Statistics::take(&mut lines)?.unwrap();
            let law = stats.laws("x").unwrap().process.as_ref().unwrap();
            let mut max = 0_f64;
            for run in 0..50_000 {
                let z = Trial::new(&stats, Variation::Process).draw(
                    "x",
                    None,
                    law,
                    0.,
                    DrawKey::new(42, run),
                    &mut |rhs| Ok(rhs.parse()?),
                )?;
                max = max.max(z.abs());
            }
            assert_eq!(max <= 4., bounded, "{cut} max={max}");
        }
        Ok(())
    }

    #[test]
    fn lognormal_percent_has_the_same_log_width_at_device_and_resistor_scales() -> Result<()> {
        let origin = SourceLine {
            file: std::path::Path::new("test.scs").into(),
            line: 1,
        };
        let mut lines = vec![Line {
            text: "statistics { process { vary w dist=lnorm std=5 percent=yes vary r dist=lnorm std=5 percent=yes } }".into(),
            spice: false,
            origin,
            inline: None,
            primary: false,
            outer: None,
            include: None,
        }];
        let stats = Statistics::take(&mut lines)?.unwrap();
        for (name, nominal) in [("w", 1e-6), ("r", 20e3)] {
            let seed = DrawKey::new(42, 0);
            let z = normal::truncated(seed.named("process").named(name).uniform(), 4.);
            let x = Trial::new(&stats, Variation::Process).draw(
                name,
                None,
                stats.laws(name).unwrap().process.as_ref().unwrap(),
                nominal,
                seed,
                &mut |rhs| Ok(rhs.parse()?),
            )?;
            assert!(((x / nominal).ln() - 0.05 * z).abs() < 1e-14);
        }
        Ok(())
    }
}
