//! Choose the reference law after the analysis and its *explicit* outputs
//! are known. Wildcard RAW expansion and default display columns are observers.
use super::LoadedDeck;
use crate::{cards::Analysis, measure, outcome, wave::raw, Result};
use std::collections::BTreeMap;
use zams_solve::{Circuit, FloatPolicy};

impl LoadedDeck {
    pub(crate) fn plan_floats<'a>(
        &self,
        c: &mut Circuit,
        kind: Analysis,
        flags: &BTreeMap<String, String>,
        writes: impl Iterator<Item = &'a raw::Request>,
    ) -> Result<()> {
        self.bind_float_policy(c, kind, flags, writes)?;
        if !self.uic && !flags.contains_key("--recycle") {
            c.enable_star_mesh();
        }
        if let Some(note) = c.charge_closure_note() {
            eprintln!("{note}");
        }
        Ok(())
    }

    pub(crate) fn bind_float_policy<'a>(
        &self,
        c: &mut Circuit,
        kind: Analysis,
        flags: &BTreeMap<String, String>,
        writes: impl Iterator<Item = &'a raw::Request>,
    ) -> Result<()> {
        use Analysis::*;
        use FloatPolicy::*;
        let policy = if flags.contains_key("--strict-dc-float") {
            StrictConductive
        } else {
            match kind {
                Tran if !self.uic => PassiveChargeClosure,
                Ac => FloatPolicy::ac(&crate::analysis::prepare_sweep(self, "ac", flags)?),
                Tran | Op | Dc | Noise | Sp | Tf | Sens | Four | Stb | Xf | Hb | Pss | Pnoise
                | Hbxf => StrictConductive,
            }
        };
        let mut probes = Vec::new();
        if policy == PassiveChargeClosure {
            let cli = flags
                .get("--probe")
                .into_iter()
                .flat_map(|s| super::probe::list(s));
            for label in self
                .saves
                .labels
                .iter()
                .map(String::as_str)
                .chain(cli)
                .chain(writes.flat_map(|r| r.vectors.iter().map(String::as_str)))
            {
                // Bias-only device outputs are bound separately by the waveform
                // writer. Collect their physical pins as well as branch rows.
                if let Ok(raw::BoundSignal(p, n, _)) = raw::bind_static(self, c, label) {
                    probes.extend([p, n]);
                }
                if let Ok(raw::Observable::Device { device, .. } | raw::Observable::Branch(device)) =
                    raw::Observable::parse(label)
                {
                    if let Ok(name) = self.element_name(&device) {
                        if let Some(e) = self.elements().iter().find(|e| e.name == name) {
                            probes.extend(e.nodes.iter().filter_map(|s| c.probe_node(s)));
                        }
                    }
                }
            }
            for m in measure::start_deck(self, kind.measurement_analysis(), c)? {
                probes.extend(m.probe_pairs().flatten());
            }
            if kind == Tran {
                for request in &self.four {
                    let (_, (p, n)) = request.resolve(self, c)?;
                    probes.extend([p, n]);
                }
            }
        }
        c.plan_floats(policy, &probes).map_err(outcome::execution)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{cards::Cards, deck::DeckPlan};
    use zams_solve::SpiceLine;

    #[test]
    fn only_implicit_observations_can_use_charge_closure() -> Result<()> {
        let flags = BTreeMap::new();
        let mut cards = Cards::default();
        for line in [
            "V1 in 0 1 AC 1",
            "C1 in mid 2p",
            "C2 mid 0 1p",
            ".tran 1n 2n",
            ".ac lin 2 1k 2k",
        ] {
            cards.lines.push(SpiceLine {
                text: line.into(),
                source: None,
            });
        }
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let mut deck = plan.point(0, &plan.models)?;
        let mut c = deck.circuit()?;
        for kind in [Analysis::Tran, Analysis::Ac] {
            for (key, value, allowed) in [
                ("--probe", "v(in)", true),
                ("--probe", "v(in,mid)", false),
                ("--strict-dc-float", "on", false),
            ] {
                let cli = BTreeMap::from([(key.into(), value.into())]);
                deck.bind_float_policy(&mut c, kind, &cli, std::iter::empty())?;
                assert_eq!(c.charge_closure_note().is_some(), allowed);
            }
            deck.bind_float_policy(&mut c, kind, &flags, std::iter::empty())?;
            assert!(c.charge_closure_note().unwrap().contains("Q_0 = 0"));
            deck.saves.labels.push("v(mid)".into());
            deck.bind_float_policy(&mut c, kind, &flags, std::iter::empty())?;
            assert!(c.charge_closure_note().is_none());
            deck.saves.labels.clear();
        }
        for kind in [Analysis::Dc, Analysis::Op, Analysis::Hb, Analysis::Pss] {
            deck.bind_float_policy(&mut c, kind, &flags, std::iter::empty())?;
            assert!(c.charge_closure_note().is_none());
        }
        Ok(())
    }
}
