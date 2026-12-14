//! Bind a named top-level mismatch readout before choosing the SPICE foundry
//! or Spectre circuit elaborator. Both paths use the same CLI projection.
use super::{
    fields, front::Declarations, front::Params, input::Line, located, split, sweep::ScopeDepth,
};
use crate::{deck::Probe, Result};

#[derive(Default)]
pub(crate) struct MatchCard {
    pub probe: Option<String>,
    hb: Option<(String, String)>,
    harmonics: Vec<String>,
    sweep: Option<(String, super::FrequencyGrid<String>)>,
}

impl MatchCard {
    pub fn bind(
        &self,
        deck: &mut zams_solve::SpiceDeck,
        rf: &mut crate::rf::Deck,
    ) -> Result<Option<super::FrequencyGrid<f64>>> {
        let eval = |s: &str| crate::front::bound_value(s, &deck.parameters);
        if let Some((fund, k)) = &self.hb {
            rf.set_hb(Some((eval(fund)?, eval(k)?)), false)?;
        }
        for field in &self.harmonics {
            let h = eval(field)?;
            if h.fract() != 0. || !(0.0..=31.0).contains(&h) {
                return Err("hbmatch harmonic must be an integer from 0 to 31".into());
            }
            rf.match_harmonics.push(h as usize);
        }
        let Some((sweep, grid)) = &self.sweep else {
            return Ok(None);
        };
        let fields = crate::front::tokens(sweep)?;
        let [scale, count, start, stop] = fields[..] else {
            return Err("invalid acmatch frequency grid".into());
        };
        let card = crate::rf::sweep(scale, eval(count)?, eval(start)?, eval(stop)?)?;
        let mut explicit = grid
            .explicit
            .iter()
            .map(|s| eval(s))
            .collect::<Result<Vec<_>>>()?;
        explicit.sort_by(f64::total_cmp);
        explicit.dedup();
        let spacing = match &grid.spacing {
            super::Spacing::Step(step) => super::Spacing::Step(eval(step)?),
            super::Spacing::Native => super::Spacing::Native,
            super::Spacing::Auto => super::Spacing::Auto,
            super::Spacing::Log => super::Spacing::Log,
        };
        deck.ac = Some(card);
        Ok(Some(super::FrequencyGrid {
            range: grid.range,
            explicit,
            spacing,
        }))
    }
}

pub(super) fn keyword(words: &[&str]) -> Option<usize> {
    if matches!(
        words.first(),
        Some(&("parameters" | "model" | "subckt" | "ends" | "global"))
    ) {
        return None;
    }
    (1..words.len().min(4)).find(|&i| {
        matches!(words[i], "acmatch" | "dcmatch" | "hbmatch")
            && !words[1..i].contains(&"=")
            && (i + 1 == words.len() || words.get(i + 2) == Some(&"="))
    })
}

pub(super) fn candidate(line: &Line) -> Option<&str> {
    if line.spice || !line.text.contains("match") {
        return None;
    }
    let words = fields(&line.text).ok()?;
    keyword(&words).map(|i| words[i])
}

fn output(words: &[&str], i: usize) -> Result<MatchCard> {
    let mut params = Params::analysis(&words[i + 1..])?;
    let probe = if i > 1 {
        Some(crate::rf::voltage_label(
            params.voltage_output(Some(&words[1..i].join(" ")))?,
        ))
    } else if params.contains("oprobe") {
        let branch = params.raw("oprobe")?;
        if params.contains("porti") && params.raw("porti")? != "1" {
            return Err("mismatch supports porti=1 on a branch-current probe".into());
        }
        Some(Probe::parse(&format!("i({branch})"))?.to_string())
    } else if params.contains("output") {
        let raw = params.raw("output")?;
        let parts = fields(&raw)?;
        match parts.as_slice() {
            [ty, pins] if ty.eq_ignore_ascii_case("i") => {
                Some(Probe::parse(&format!("i{pins}"))?.to_string())
            }
            _ => Some(crate::rf::voltage_label(params.voltage_output(Some(&raw))?)),
        }
    } else {
        None
    };
    params.annotate()?;
    let sweep = (words[i] == "acmatch" && !params.0.is_empty())
        .then(|| params.sweep())
        .transpose()?;
    let mut card = MatchCard {
        probe,
        sweep,
        ..Default::default()
    };
    if words[i] == "hbmatch" {
        if params.contains("fund") || params.contains("fundfreqs") {
            let (fund, second) = params.hb_operand(&["fund", "fundfreqs"])?;
            let (k, k2) = params.hb_operand(&["maxharms", "harms", "harmonics"])?;
            if second.is_some() || k2.is_some() {
                return Err("hbmatch requires driven single-tone HB".into());
            }
            card.hb = Some((fund, k));
        }
        // A separate HB card can supply the order, leaving a vector of output bins.
        let plural = params
            .0
            .get("harmonics")
            .is_some_and(|s| s.starts_with('['));
        if params.contains("harmonic") || plural {
            let raw = params.raw(if plural { "harmonics" } else { "harmonic" })?;
            let list = raw
                .strip_prefix('[')
                .and_then(|v| v.strip_suffix(']'))
                .unwrap_or(&raw);
            card.harmonics = fields(list)?
                .into_iter()
                .map(super::front::expression)
                .collect::<Result<_>>()?;
            if card.harmonics.is_empty() {
                return Err("empty hbmatch harmonic list".into());
            }
        }
    }
    params.finish()?;
    Ok(card)
}

pub(super) fn take(lines: &mut Vec<Line>, selected: Option<&str>) -> Result<(MatchCard, bool)> {
    if !lines.iter().any(|l| candidate(l).is_some()) {
        return Ok((MatchCard::default(), false));
    }
    // A subcircuit or model named dcmatch can be instantiated with the same
    // syntax. Consult lexical declaration lookup only for that ambiguity.
    let shadow = lines
        .iter()
        .any(|line| {
            let (cmd, args) = split(&line.text);
            matches!(
                cmd.to_ascii_lowercase().as_str(),
                "subckt" | ".subckt" | "model" | ".model"
            ) && matches!(
                split(args).0.to_ascii_lowercase().as_str(),
                "acmatch" | "dcmatch" | "hbmatch"
            )
        })
        .then(|| Declarations::new(lines))
        .transpose()?;
    let mut card = MatchCard::default();
    let mut bound = false;
    let mut found = false;
    let mut scope = ScopeDepth::default();
    let mut circuit = Vec::with_capacity(lines.len());
    for (index, line) in std::mem::take(lines).into_iter().enumerate() {
        let top = scope.top_level(&line);
        if let Some(kind) =
            candidate(&line).filter(|k| shadow.as_ref().is_none_or(|d| !d.declared(index, k)))
        {
            if selected == Some(kind) {
                let words = fields(&line.text)?;
                if !top || bound {
                    return Err(format!(
                        "{}: expected a single top-level {kind} analysis",
                        line.origin
                    )
                    .into());
                }
                bound = true;
                card = output(&words, keyword(&words).unwrap())
                    .map_err(|e| located(Some(&line.origin), e))?;
            }
            found = true;
        } else {
            circuit.push(line);
        }
    }
    *lines = circuit;
    Ok((card, found))
}
