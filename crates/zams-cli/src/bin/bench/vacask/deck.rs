//! Compiled into zams so the benchmark uses the same private SPICE front end,
//! including PDK bin selection, geometry scaling and OSDI parameter binding.
use crate::{
    devices::{Control, Extra},
    expr::scalar,
    Result,
};
use std::io::Write as _;
use std::{collections::BTreeMap, fmt::Write, path::Path};

pub(crate) fn emit(path: &str, model: Option<String>) -> Result<()> {
    let mut flags = BTreeMap::new();
    if let Some(lib) = &model {
        flags.insert("--osdi".into(), lib.clone());
    }
    let deck = crate::deck::load_deck(Path::new(path), &flags)?;
    write!(std::io::stdout(), "{}", render(&deck, model.as_deref())?)?;
    Ok(())
}

fn render(deck: &crate::deck::LoadedDeck, model: Option<&str>) -> Result<String> {
    let mut sim = String::from("zams benchmark\nmodel vs vsource\nmodel cs isource\n");
    if let Some(lib) = model {
        writeln!(sim, "load \"./{lib}\"")?;
    }
    let elements = deck.elements();
    for (kind, device) in [('r', "resistor"), ('c', "capacitor")] {
        if elements.iter().any(|e| e.kind == kind) {
            writeln!(sim, "load \"{device}.osdi\"\nmodel {kind} {device}")?;
        }
    }
    // Assign local identifiers to hierarchical instance and model names.
    let mut models = BTreeMap::new();
    let mut swept = None;
    for (i, e) in elements.iter().enumerate() {
        if deck.dc.as_ref().is_some_and(|s| s.source == e.name) {
            swept = Some(i);
        }
        let pins = e.nodes.join(" ");
        let instance = format!("x{i} ({pins})");
        match (e.kind, e.args.as_slice()) {
            ('v' | 'i', args) => {
                let kind = if e.kind == 'v' { "vs" } else { "cs" };
                write!(sim, "{instance} {kind}")?;
                match args {
                    [value] => writeln!(sim, " dc={:e}", scalar(value)?)?,
                    [dc, value] if dc == "dc" => writeln!(sim, " dc={:e}", scalar(value)?)?,
                    [pwl, values @ ..] if pwl == "pwl" => {
                        writeln!(
                            sim,
                            " type=\"pwl\" wave=[{}] break=\"all\"",
                            values.join(", ")
                        )?;
                    }
                    _ => return Err("unsupported benchmark source".into()),
                }
            }
            (k @ ('r' | 'c'), [v]) => writeln!(sim, "{instance} {k} {k}={:e}", scalar(v)?)?,
            ('n' | 'm', [model, params @ ..]) => {
                let next = models.len();
                let id = models.entry(model).or_insert(next);
                if *id == next {
                    let card = &deck.models[model];
                    write!(sim, "model mod{id} {}", card.model_type)?;
                    for (key, value) in &card.numeric {
                        write!(sim, " {key}={value:e}")?;
                    }
                    for (key, value) in &card.strings {
                        write!(sim, " {key}=\"{value}\"")?;
                    }
                    sim.push('\n');
                }
                write!(sim, "{instance} mod{id}")?;
                let (pairs, tail) = params.as_chunks::<2>();
                if !tail.is_empty() {
                    return Err("unpaired OSDI parameter".into());
                }
                for [key, value] in pairs {
                    write!(sim, " {key}={:e}", scalar(value)?)?;
                }
                sim.push('\n');
            }
            _ => return Err(format!("unsupported benchmark device {}", e.name).into()),
        }
    }
    if !deck.extra.is_empty() {
        writeln!(sim, "model controlled vcvs")?;
    }
    for (i, (device, _)) in deck.extra.iter().enumerate() {
        let Extra::Linear {
            p,
            n,
            voltage: true,
            control:
                Control::Voltage {
                    p: cp,
                    n: cn,
                    td: None,
                },
            gain,
            ..
        } = device
        else {
            return Err("unsupported benchmark controlled source".into());
        };
        writeln!(sim, "e{i} ({p} {n} {cp} {cn}) controlled gain={gain:e}")?;
    }
    // SKY130's 1 mΩ access resistances turn one voltage ULP near 1.8 V
    // into 0.22 pA. Use VACASK's default current tolerance for ECL so
    // roundoff alone cannot stall Newton's residual check.
    // VACASK also uses reltol for adaptive stepping. At 1 ppm its
    // timestep collapses during fast ECL switching edges.
    let ecl = deck.models.values().any(|m| m.model_type == "bsim4_ecl");
    let (abstol, reltol) = match (ecl, deck.dc.is_some()) {
        (true, false) => ("1e-12", "5e-5"),
        (true, true) => ("1e-12", "1e-6"),
        (false, _) => ("1e-14", "1e-6"),
    };
    write!(
        sim,
        r#"control
  abort always
  options rawfile="binary" reltol={reltol} vntol=1e-9 abstol={abstol} tran_method="trap" temp=27 tnom=27
  save v(out)
"#,
    )?;
    if let Some(dc) = &deck.dc {
        let i = swept.ok_or("missing sweep source")?;
        // VACASK 0.3.4 counts intervals in a linear sweep.
        let values = dc.values()?;
        let intervals = values.len() - 1;
        writeln!(sim, "  sweep bias instance=\"x{i}\" parameter=\"dc\" from={:e} to={:e} mode=\"lin\" points={intervals}\n    analysis trace op", dc.start, values[intervals])?;
    } else {
        let (step, stop) = deck.tran.ok_or("expected benchmark tran or dc")?;
        let max = deck.transient_config()?.max_step;
        writeln!(
            sim,
            "  analysis trace tran step={step:e} stop={stop:e} maxstep={max:e}"
        )?;
    }
    sim.push_str("endc\n");
    Ok(sim)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn elaborate(cards: &str) -> Result<crate::deck::LoadedDeck> {
        let cards = crate::cards::Cards {
            lines: cards
                .lines()
                .map(|text| zams_solve::SpiceLine {
                    text: text.into(),
                    source: None,
                })
                .collect(),
            ..Default::default()
        };
        let flags = BTreeMap::new();
        crate::deck::DeckPlan::new(&cards, &flags, None)?.point(0, &Default::default())
    }

    #[test]
    fn divider_has_exactly_one_thousand_intervals() -> Result<()> {
        let (_, body) = include_str!("../divider.sp").split_once('\n').unwrap();
        let deck = elaborate(&format!("{body}.dc Vin 0 1 0.001"))?;
        assert_eq!(render(&deck, None)?, include_str!("../divider.sim"));
        Ok(())
    }

    #[test]
    fn ecl_tolerances_preserve_dc_precision_and_transient_step_limit() -> Result<()> {
        let body = "Vin out 0 0\n.model m bsim4_ecl type=1\nN1 out out 0 0 m l=0.15u w=1u";
        let dc = elaborate(&format!("{body}\n.dc Vin 0 1 0.1"))?;
        let tran = elaborate(&format!("{body}\n.tran 5p 1n 0 0.25p"))?;
        let model = Some("bsim4_ecl.osdi");
        assert!(render(&dc, model)?.contains("reltol=1e-6 vntol=1e-9 abstol=1e-12"));
        let sim = render(&tran, model)?;
        assert!(sim.contains("reltol=5e-5 vntol=1e-9 abstol=1e-12"));
        assert!(sim.contains("maxstep=2.5e-13"));
        Ok(())
    }

    #[test]
    fn transient_deck_preserves_pwl_controlled_source_and_max_step() -> Result<()> {
        let deck = elaborate(
            "Vin in 0 PWL(0 0 100p 1)\nE1 out 0 in 0 10\nC1 out 0 10f\n.tran 5p 1n 0 0.25p",
        )?;
        let sim = render(&deck, None)?;
        assert!(sim.contains("reltol=1e-6 vntol=1e-9 abstol=1e-14"));
        assert!(sim.contains("type=\"pwl\" wave=[0, 0, 100p, 1] break=\"all\""));
        assert!(sim.contains("e0 (out 0 in 0) controlled gain=1e1"));
        assert!(sim.contains("tran step=5e-12 stop=1e-9 maxstep=2.5e-13"));
        Ok(())
    }
}
