//! Check design declarations before lowering can fold their names into SPICE keys.
use super::{fields, input::Line, located, parameter_fields, split, sweep::ScopeDepth};
use crate::Result;
use std::collections::BTreeMap;
use zams_solve::SourceLine;

pub(super) fn valid_name(name: &str) -> bool {
    !name.is_empty()
        && name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.$!:#[]".contains(&b))
}

pub(super) fn check_name(name: &str) -> Result<()> {
    if !valid_name(name) {
        return Err(format!("invalid parameter assignment at {name:?}").into());
    }
    Ok(())
}

pub(super) fn visit<'s>(
    args: &[&'s str],
    mut visit: impl FnMut(&'s str, &[&'s str]) -> Result<()>,
) -> Result<()> {
    let words = parameter_fields(args)?;
    crate::front::visit_assignments(&words, |name, value| {
        if name == "=" || value.contains(&"=") {
            return Err(format!("invalid parameter assignment at {name}").into());
        }
        visit(name, value)
    })
}

// Keep the original spelling and order, including for altergroup overlays.
// A repeated declaration on a later card is a legal override.
pub(super) fn assignments<'s>(args: &[&'s str]) -> Result<Vec<(&'s str, String)>> {
    let mut seen = BTreeMap::new();
    let mut out = Vec::new();
    visit(args, |name, value| {
        check_name(name)?;
        if let Some(prior) = seen.insert(name.to_ascii_lowercase(), name) {
            if prior != name {
                return Err(format!("case-distinct Spectre parameters {prior} and {name}").into());
            }
            return Err(format!("duplicate parameter {name}").into());
        }
        out.push((name, value.join(" ")));
        Ok(())
    })?;
    if out.is_empty() {
        return Err("empty parameters declaration".into());
    }
    Ok(out)
}

pub(super) fn declaration(text: &str) -> Result<Vec<(&str, String)>> {
    let words = fields(text)?;
    let ["parameters", args @ ..] = words.as_slice() else {
        return Err("expected Spectre parameters".into());
    };
    assignments(args)
}

#[derive(Default)]
pub(super) struct Spellings<'a>(BTreeMap<String, (&'a str, &'a SourceLine)>);

impl<'a> Spellings<'a> {
    pub(super) fn declare(&mut self, name: &'a str, origin: &'a SourceLine) -> Result<()> {
        let (prior, first) = self
            .0
            .entry(name.to_ascii_lowercase())
            .or_insert((name, origin));
        if *prior != name {
            return Err(format!(
                "{origin}: case-distinct Spectre parameters {prior} and {name} (first at {first})"
            )
            .into());
        }
        Ok(())
    }
}

// The reader translates cell-local conditions to SPICE guards. Their arms
// are selected independently for each call during hierarchy specialization.
#[derive(Default)]
pub(super) struct Guards(usize);

impl Guards {
    pub(super) fn guarded(&mut self, line: &Line) -> bool {
        if line.spice {
            let cmd = split(&line.text).0;
            if cmd.eq_ignore_ascii_case(".if") {
                self.0 += 1;
            } else if cmd.eq_ignore_ascii_case(".endif") {
                self.0 = self.0.saturating_sub(1);
            }
        }
        self.0 != 0
    }
}

pub(super) fn validate<'a>(lines: impl IntoIterator<Item = &'a Line>) -> Result<()> {
    let mut scopes = vec![(None, Spellings::default())];
    let mut current = 0;
    let mut depth = ScopeDepth::default();
    let mut guards = Guards::default();
    for line in lines {
        // Table headers, sweep bodies and statistics are not declarations.
        let in_block = depth.in_block();
        depth.top_level(line);
        if in_block {
            continue;
        }
        let guarded = guards.guarded(line);
        let at = |e| located(Some(&line.origin), e);
        let values = if line.opens_cell() {
            scopes.push((Some(current), Spellings::default()));
            current = scopes.len() - 1;
            if line.spice {
                continue;
            }
            let words = fields(split(&line.text).1).map_err(at)?;
            let Some((_, tail)) = words.split_first() else {
                return Err(format!("{}: missing subckt name", line.origin).into());
            };
            let (_, params) = crate::front::parameters::split_assignments(tail);
            if params.is_empty() {
                continue;
            }
            assignments(params).map_err(at)?
        } else if line.closes_cell() {
            current = scopes[current].0.unwrap_or(0);
            continue;
        } else if !line.spice && super::is_parameters(&line.text) {
            declaration(&line.text).map_err(at)?
        } else {
            continue;
        };
        if guarded {
            continue;
        }
        for (name, _) in values {
            scopes[current].1.declare(name, &line.origin)?;
        }
    }
    // Parents may declare defaults after their nested cells. Siblings never
    // inherit from each other, even when they use the same folded key.
    for (parent, locals) in &scopes {
        for (_, outer) in crate::front::lexical_scopes(&scopes, *parent, |s| s.0) {
            for (key, (local, origin)) in &locals.0 {
                if let Some((name, first)) = outer.0.get(key).filter(|(name, _)| name != local) {
                    return Err(format!("{origin}: case-distinct Spectre parameters {name} and {local} (outer declaration at {first})").into());
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        cards::Cards,
        spectre::{input, sweep, Template},
    };
    use std::path::Path;

    fn parse(src: &str) -> Result<()> {
        Template::read(
            src,
            Path::new("scope.scs"),
            Path::new("."),
            &mut Cards::default(),
        )?;
        Ok(())
    }

    #[test]
    fn fold_only_after_checking_native_spellings() {
        for body in [
            "drive (out 0) vsource dc=Gain",
            "drive (out 0) vsource dc=max(Gain,0)",
            "s sweep param=Gain values=[1] {\nrun dc\n}",
            "simulator lang=spice\nB1 out 0 v={gain}",
            "if (Gain) { drive (out 0) vsource dc=1 }",
        ] {
            let src = format!("parameters(Gain=1)\nparameters (gain=2)\n{body}");
            let err = parse(&src).unwrap_err().to_string();
            assert!(
                err.contains("scope.scs:2: case-distinct Spectre parameters Gain and gain"),
                "{err}"
            );
            assert!(err.contains("scope.scs:1"), "{err}");
        }
    }

    #[test]
    fn nested_defaults_check_late_ancestors_but_not_siblings() -> Result<()> {
        let src = "subckt parent (p)
subckt child (x) gain=1
ends child
ends parent
parameters Gain=2";
        let err = parse(src).unwrap_err().to_string();
        assert!(
            err.contains("scope.scs:2: case-distinct Spectre parameters Gain and gain"),
            "{err}"
        );
        assert!(err.contains("scope.scs:5"), "{err}");
        parse(
            "parameters Gain=2
subckt a (x) Gain=3
parameters (Size=1)
ends a
subckt b (x) size=1
ends b
drive (out 0) vsource dc=Gain",
        )
    }

    #[test]
    fn top_defaults_exclude_cells_and_blocks_and_keep_spice_folding() -> Result<()> {
        let src = "parameters(Gain=1)
subckt a (p) Gain=3
parameters(local=2)
ends
sw sweep param=Gain values=[1] {
parameters gain=4
}
simulator lang=spice
.SUBCKT b p
ends x 0 a 0 1
.PARAM Hidden=5
.ENDS
.PARAM R=6
.params r=7";
        let flat = input::read(
            src,
            Path::new("scope.scs"),
            Path::new("."),
            &mut Default::default(),
        )?;
        validate(&flat.lines)?;
        let defs = sweep::top_defaults(&flat.lines)?;
        assert_eq!(defs.len(), 2);
        assert_eq!(defs["gain"].parse::<f64>()?, 1.);
        assert_eq!(defs["r"], "7");
        Ok(())
    }

    #[test]
    fn validate_only_the_selected_local_parameters_per_instance() -> Result<()> {
        let cell = "subckt unit (p) flag=0
if (flag) { parameters(Gain=1) }
else { parameters gain=2 }
src (p 0) vsource dc=gain
ends
a (out) unit";
        parse(&format!("{cell}\nb (other) unit flag=1"))?;
        parse(&format!("{cell}\nparameters gain=3"))?;
        let err = parse(&format!("{cell} flag=1\nparameters gain=3"))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("scope.scs:2: case-distinct Spectre parameters gain and Gain"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn instance_overrides_rebind_local_expressions_without_leaking() -> Result<()> {
        let mut cards = Cards::default();
        Template::read(
            "simulator lang=spectre
parameters gain=7 bias=2
subckt stage (out) gain=3
parameters level=gain+bias
drive (out 0) vsource dc=level
ends stage
first (a) stage gain=gain+1
second (b) stage
third (c) stage gain=5
top (d 0) vsource dc=gain",
            Path::new("scope.scs"),
            Path::new("."),
            &mut cards,
        )?;
        let template = crate::front::Template::new(&cards, 0)?;
        let deck = template.elaborate(0, &mut Default::default())?.0;
        let values = deck
            .elements()
            .iter()
            .map(|e| crate::deck::dc_source_value(&e.args))
            .collect::<Vec<_>>();
        assert_eq!(values, [Some(10.), Some(5.), Some(7.), Some(7.)]);
        Ok(())
    }

    #[test]
    fn grouped_parameters_keep_nested_calls_and_guards_per_instance() -> Result<()> {
        let mut cards = Cards::default();
        Template::read(
            "simulator lang=spectre
parameters (base = 4 ceiling = 10)
subckt stage (out) select=0
if (select) { parameters (level = max(base, min(12, ceiling)) offset = 2) }
else { parameters (level = base + 2 * 3 - 1 offset = 2) }
drive (out 0) vsource dc=level+offset
ends stage
first (a) stage select=1
second (b) stage",
            Path::new("scope.scs"),
            Path::new("."),
            &mut cards,
        )?;
        let template = crate::front::Template::new(&cards, 0)?;
        let deck = template.elaborate(0, &mut Default::default())?.0;
        let values = deck
            .elements()
            .iter()
            .map(|e| crate::deck::dc_source_value(&e.args))
            .collect::<Vec<_>>();
        assert_eq!(values, [Some(12.), Some(11.)]);
        Ok(())
    }

    #[test]
    fn grouped_parameter_overrides_preserve_scale_case_and_units() -> Result<()> {
        let mut cards = Cards::default();
        Template::read(
            "simulator lang=spectre
parameters (large=1mV small=2mV)
parameters large=3MV
drive (out 0) vsource dc=large*small",
            Path::new("scope.scs"),
            Path::new("."),
            &mut cards,
        )?;
        let template = crate::front::Template::new(&cards, 0)?;
        let deck = template.elaborate(0, &mut Default::default())?.0;
        assert_eq!(deck.parameters["large"], 3e6);
        assert_eq!(deck.parameters["small"], 2e-3);
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(6000.)
        );
        Ok(())
    }

    #[test]
    fn scale_factors_combine_with_exponents_before_rounding() -> Result<()> {
        use crate::spectre::number;
        for (literal, expected) in [
            ("1m", 1e-3),
            ("2mm", 2e-3),
            ("3um", 3e-6),
            ("4MHz", 4e6),
            ("5mHz", 5e-3),
            ("6E-3kOhm", 6.),
            ("1e310mV", 1e307),
            ("1e-325TV", 1e-313),
        ] {
            assert_eq!(number(literal)?, expected, "{literal}");
        }
        for suffix in ["meg", "MHzV", "mv", "kkOhm"] {
            let err = number(&format!("1{suffix}")).unwrap_err().to_string();
            assert_eq!(err, format!("unsupported Spectre scale factor {suffix}"));
        }
        assert_eq!(
            number("1e303MV").unwrap_err().to_string(),
            "non-finite Spectre number"
        );
        Ok(())
    }

    #[test]
    fn malformed_declarations_are_located_before_lowering() {
        for body in [
            "parameters",
            "parameters()",
            "parameters = 1",
            "parameters (x=)",
            "parameters x = = 1",
            "parameters x=1 y=",
            "parameters (x=1 x=2)",
            "parameters(α=1)",
            "subckt cell (a) x = = 2",
            "subckt",
        ] {
            let err = parse(&format!("simulator lang=spectre\n{body}"))
                .unwrap_err()
                .to_string();
            assert!(err.contains("scope.scs:2:"), "{body}: {err}");
        }
        let err = parse("parameters(A=1 a=2)").unwrap_err().to_string();
        assert!(
            err.contains("case-distinct Spectre parameters A and a"),
            "{err}"
        );
    }
}
