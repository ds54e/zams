//! Fork only stamps that the solver can reproduce from an immutable circuit.
//! Always compare to the same deck point, never to a worker's preceding draw.
use super::*;
use std::sync::OnceLock;

pub(crate) struct TrialCircuit<'a> {
    base: &'a LoadedDeck,
    circuit: OnceLock<Option<Circuit>>,
    slots: OnceLock<OsdiSlots>,
}

type Bias<'a> = (&'a str, f64);

#[derive(Default)]
struct Edits<'a> {
    instance: Vec<(usize, &'a str, f64)>,
    bias: Option<Bias<'a>>,
}

impl<'a> TrialCircuit<'a> {
    pub fn new(base: &'a LoadedDeck) -> Self {
        Self {
            base,
            circuit: OnceLock::new(),
            slots: OnceLock::new(),
        }
    }

    pub fn build(&self, die: &LoadedDeck, allow_bias: bool) -> Result<(Circuit, Option<Bias<'a>>)> {
        if let Some(edits) = self.edits(die, allow_bias) {
            // A nominal model can be invalid, or setup_instance can change
            // node collapse / Jacobian layout. The full build owns diagnostics.
            if let Some(template) = self.circuit.get_or_init(|| self.base.circuit().ok()) {
                if let Ok(worker) = template.worker_clone_with_recipe(&edits.instance) {
                    return Ok((worker, edits.bias));
                }
            }
        }
        Ok((die.circuit()?, None))
    }

    fn edits(&self, die: &LoadedDeck, allow_bias: bool) -> Option<Edits<'a>> {
        let mut edits = Edits::default();
        let base = self.base;
        if std::ptr::eq(base, die) {
            return Some(edits);
        }
        // A fresh elaboration remains authoritative for structural selection,
        // device order, model bins, analysis metadata and measurement binding.
        for d in [base, die] {
            if !d.extra.is_empty()
                || !d.typed.is_empty()
                || !d.rf.ports.is_empty()
                || !d.rf.lines.is_empty()
                || !d.nports.is_empty()
                || d.parasitics.is_some()
            {
                return None;
            }
        }
        // A subcircuit's sampled TEMP or TNOM can change native setup
        // without changing the global options or any explicit model field.
        if !base.same_non_element_state(die)
            || !base.ic.is_empty()
            || base.elements().len() != die.elements().len()
        {
            return None;
        }
        // Model equality above checks names and order but equates signed zeros.
        for (a, b) in base.models.values().zip(die.models.values()) {
            if a.numeric
                .iter()
                .zip(&b.numeric)
                .any(|((_, x), (_, y))| x.to_bits() != y.to_bits())
            {
                return None;
            }
        }
        let slots = self.slots.get_or_init(|| base.osdi_slots());
        let polar = |deck: &LoadedDeck, card: CardIdx| {
            deck.ac_polar(card.0)
                .map(|(m, p)| (m.to_bits(), p.to_bits()))
        };
        for ((i, a), b) in base.cards().zip(die.elements()) {
            // Parallel copies can change a stamp without changing any arguments.
            if a.kind != b.kind
                || a.name != b.name
                || a.multiplier.to_bits() != b.multiplier.to_bits()
                || a.location != b.location
                || a.nodes != b.nodes
                || a.ac != b.ac
                || polar(base, i) != polar(die, i)
            {
                return None;
            }
            if a.args != b.args {
                if let Some(instance) = slots.get(i) {
                    // Replay the whole assignment sequence so aliases retain
                    // last-wins order. BSIM selectors and temperature are
                    // translated by the builder, outside the instance recipe.
                    if a.args.len() != b.args.len()
                        || a.args[0] != b.args[0]
                        || a.args.len().is_multiple_of(2)
                    {
                        return None;
                    }
                    let mut seen = BTreeSet::new();
                    let (before, _) = a.args[1..].as_chunks::<2>();
                    let (after, _) = b.args[1..].as_chunks::<2>();
                    for (left, right) in before.iter().zip(after) {
                        let key = left[0].as_str();
                        let lower = key.to_ascii_lowercase();
                        if right[0] != key
                            || matches!(
                                lower.as_str(),
                                "temp"
                                    | "dtemp"
                                    | "rgatemod"
                                    | "rbodymod"
                                    | "geomod"
                                    | "trnqsmod"
                                    | "acnqsmod"
                            )
                            || !seen.insert(lower)
                        {
                            return None;
                        }
                        let value = right[1].parse::<f64>().ok().filter(|x| x.is_finite())?;
                        edits.instance.push((instance.index(), key, value));
                    }
                } else if allow_bias
                    // Current arguments already include M, unlike replacement biases.
                    && a.multiplier == 1.0
                    && edits.bias.is_none()
                    && matches!(a.kind, 'v' | 'i')
                {
                    dc_source_value(&a.args)?;
                    let value = dc_source_value(&b.args)?;
                    edits.bias = Some((&a.name, value));
                } else {
                    return None;
                }
            }
        }
        // The solver uses a different DC recovery sequence on a native
        // source sweep. Preserve the cold card path in that case.
        if !slots.is_empty() && edits.bias.is_some() {
            return None;
        }
        Some(edits)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spice_level_one_mosfets_take_no_osdi_op_or_trial_slots() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("mixed.sp");
        let load = |rd| -> Result<_> {
            std::fs::write(
                &file,
                format!(
                    "mixed MOS devices
.param lv=1
.model nch NMOS(kp=100u LEVEL={{lv}})
.model pch pmos(level=1)
.model native mos4
M1 d g 0 0 nch
M2 d g 0 0 native rd=10
M3 d g s s pch
N4 d g 0 0 native rd={rd}
.end"
                ),
            )?;
            load_deck(&file, &BTreeMap::new())
        };
        let base = load(20)?;
        let instances: Vec<_> = base
            .elements()
            .iter()
            .filter(|e| osdi_instance(&base, e))
            .map(|e| e.name.as_str())
            .collect();
        assert_eq!(instances, ["m2", "n4"]);
        let edits = TrialCircuit::new(&base).edits(&load(30)?, false).unwrap();
        assert_eq!(edits.instance, [(1, "rd", 30.)]);
        Ok(())
    }

    #[test]
    fn trial_edits_follow_legacy_and_current_assembly_with_one_random_card() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("legacy.sp");
        let load = |width, legacy| -> Result<_> {
            std::fs::write(
                &file,
                format!(
                    "one changed instance
.model dut mos4
M9 a g 0 0 dut w=40e-6
Vg g 0 ac 1 45
M10 b g 0 0 dut w={width}e-6
.end"
                ),
            )?;
            let mut deck = load_deck(&file, &BTreeMap::new())?;
            if legacy {
                deck.base = deck.for_legacy_checkpoint();
            }
            Ok(deck)
        };
        for (legacy, expected) in [(false, 0), (true, 1)] {
            let base = load(10, legacy)?;
            let trial = TrialCircuit::new(&base);
            let edits = trial.edits(&load(16, legacy)?, false).unwrap();
            assert_eq!(edits.instance, [(expected, "w", 16e-6)]);
        }
        Ok(())
    }

    #[test]
    fn current_multiplier_changes_and_scaled_biases_require_rebuild() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("current.sp");
        let load = |bias, m| -> Result<_> {
            std::fs::write(&file, format!("trial\nI1 0 a {bias} m={m}\nR1 a 0 1\n.end"))?;
            load_deck(&file, &BTreeMap::new())
        };
        let base = load(2, 2)?;
        let template = TrialCircuit::new(&base);
        let changed = load(1, 4)?;
        // Both cards elaborate to the same current despite different M.
        assert_eq!(base.elements()[0].args, changed.elements()[0].args);
        assert!(template.edits(&changed, true).is_none());
        assert!(template.edits(&load(3, 2)?, true).is_none());

        let single = load(2, 1)?;
        let edits = TrialCircuit::new(&single)
            .edits(&load(3, 1)?, true)
            .unwrap();
        assert_eq!(edits.bias, Some(("i1", 3.)));
        Ok(())
    }

    #[test]
    fn statistical_subcircuit_multiplier_rebuilds_switch_resistances() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("switch.sp");
        std::fs::write(
            &file,
            "trial
.param z=agauss(0,1,1)
.model contact sw(ron=8 roff=4k)
.subckt cell out gate
S1 out 0 gate 0 contact
.ends
V1 gate 0 1
X1 out gate cell m={if(z>0,4,1)}
.end",
        )?;
        let flags = BTreeMap::new();
        let (cards, _) = load_inputs(&file, &flags, false, Some("dc"))?;
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let base = plan.nominal_point(0, &plan.models)?;
        let template = TrialCircuit::new(&base);
        let switch = &base.elements()[1];
        assert_eq!(switch.multiplier, 1.);
        let mut saw_four = false;
        for run in 0..16 {
            let die = plan.point_for_run(0, run, &plan.models)?;
            let copies = die.elements()[1].multiplier;
            assert_eq!(switch.args, die.elements()[1].args);
            assert_eq!(template.edits(&die, true).is_some(), copies == 1.);
            let (mut circuit, _) = template.build(&die, true)?;
            let sw = circuit.switch_mut(0);
            assert_eq!((sw.ron, sw.roff), (8. / copies, 4000. / copies));
            saw_four |= copies == 4.;
        }
        assert!(saw_four);
        Ok(())
    }

    #[test]
    fn only_replay_supported_numeric_changes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("trial.sp");
        let load = |cards: &str| -> Result<_> {
            std::fs::write(&file, format!("trial\n{cards}\n.end"))?;
            load_deck(&file, &BTreeMap::new())
        };
        let source = load("V1 a 0 1\nR1 a 0 1k")?;
        let template = TrialCircuit::new(&source);
        let shifted = load("V1 a 0 2\nR1 a 0 1k")?;
        assert_eq!(template.build(&shifted, true)?.1, Some(("v1", 2.)));
        assert!(template.circuit.get().unwrap().is_some());
        assert!(template.edits(&shifted, false).is_none());
        for cards in ["V1 b 0 1\nR1 b 0 1k", "V1 a 0 1\nR1 a 0 2k"] {
            assert!(template.edits(&load(cards)?, true).is_none());
        }

        let model = |bias, value, field: &str| {
            load(&format!(
                ".model m mos4 delvto={value}\nV1 g 0 {bias}\nN1 a g 0 0 m {field}"
            ))
        };
        let base = model(1, 0, "rd=10")?;
        let template = TrialCircuit::new(&base);
        let shifted = model(1, 0, "rd=20")?;
        let edits = template.edits(&shifted, true).unwrap();
        assert_eq!(edits.instance, [(0, "rd", 20.)]);
        for changed in [
            model(2, 0, "rd=20")?,
            model(1, 1, "rd=10")?,
            model(1, 0, "l=10")?,
        ] {
            assert!(template.edits(&changed, true).is_none());
        }
        Ok(())
    }
}
