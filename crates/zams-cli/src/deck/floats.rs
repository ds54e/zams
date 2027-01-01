//! Choose the reference law after the analysis and its *explicit* outputs
//! are known. Wildcard RAW expansion and default display columns are observers.
use super::LoadedDeck;
use crate::{cards::Analysis, measure, outcome, probe_core::Signal, wave::raw, Result};
use std::collections::BTreeMap;
use zams_solve::{Circuit, FloatPolicy, Node};

impl LoadedDeck {
    // Every explicit observation must bind completely before permitting
    // closure. Leave diagnostics for unsupported labels to the output writer.
    fn float_probe(
        &self,
        c: &Circuit,
        kind: Analysis,
        label: &str,
        probes: &mut Vec<Node>,
    ) -> Option<()> {
        // AC components such as vdb and vp observe the underlying voltage.
        let normalized;
        let label = if kind == Analysis::Ac && !label.contains('@') && Signal::supports(label, "ac")
        {
            normalized = Signal::parse(label, "ac", &str::to_owned, &str::to_owned)
                .ok()?
                .label();
            &normalized
        } else {
            label
        };
        let raw::BoundSignal(p, n, _) = raw::bind_static(self, c, label).ok()?;
        probes.extend([p, n]);
        match raw::Observable::parse(label).ok()? {
            raw::Observable::Voltage(_) => (),
            raw::Observable::Device { device, .. } | raw::Observable::Branch(device) => {
                // A branch row alone does not identify its physical terminals.
                let name = self.element_name(&device).ok()?;
                let element = self.elements().iter().find(|e| e.name == name)?;
                if element.nodes.is_empty() {
                    return None;
                }
                for pin in &element.nodes {
                    probes.push(c.probe_node(pin)?);
                }
            }
        }
        Some(())
    }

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
        // Fourier analysis may replay the transient on its own circuit.
        let transient = matches!(kind, Tran | Four);
        let policy = if flags.contains_key("--strict-dc-float") {
            StrictConductive
        } else {
            match kind {
                Tran | Four if !self.uic => PassiveChargeClosure,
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
            // RAW expands "all" and supplies the sweep axis without observing
            // any individual circuit node. Other vectors remain explicit.
            let axis = if transient { "time" } else { "frequency" };
            let vectors = writes
                .flat_map(|r| r.vectors.iter().map(String::as_str))
                .filter(|s| !s.eq_ignore_ascii_case("all") && !s.eq_ignore_ascii_case(axis));
            for label in self
                .saves
                .labels
                .iter()
                .map(String::as_str)
                .chain(cli)
                // Transient .save and --probe select outputs only. Neither
                // may change the initial charge law for a capacitor leaf.
                .filter(|_| !transient)
                .chain(vectors)
            {
                if self.float_probe(c, kind, label, &mut probes).is_none() {
                    return c
                        .plan_floats(StrictConductive, &[])
                        .map_err(outcome::execution);
                }
            }
            // Measurements and harmonics read the transient trajectory.
            // Only AC measurements require a conductive reference here.
            if !transient {
                for m in measure::start_deck(self, kind.measurement_analysis(), c)? {
                    probes.extend(m.probe_pairs().flatten());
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

    fn floating_deck(lines: &[&str]) -> Result<LoadedDeck> {
        let flags = BTreeMap::new();
        let mut cards = Cards::default();
        cards.lines.extend(lines.iter().map(|&line| SpiceLine {
            text: line.into(),
            source: None,
        }));
        let plan = DeckPlan::new(&cards, &flags, None)?;
        plan.point(0, &plan.models)
    }

    #[test]
    fn ac_components_devices_and_unresolved_probes_protect_islands() -> Result<()> {
        let deck = floating_deck(&[
            "V1 in 0 1 AC 1",
            "R1 in 0 1k",
            "C1 in mid 2p",
            "R2 mid tail 1k",
            "C2 tail 0 1p",
            ".ac lin 2 1k 2k",
        ])?;
        let mut c = deck.circuit()?;
        for (label, allowed) in [
            ("vdb(in)", true),
            ("vdb(mid)", false),
            ("vp(mid)", false),
            ("vp(in,tail)", false),
            ("i(v1)", true),
            ("i(missing)", false),
            ("@r1[i]", true),
            ("@r2[i]", false),
            ("@r1[unknown]", false),
            ("@missing[i]", false),
            ("v(in),v(unknown)", false),
            ("invalid(", false),
        ] {
            let flags = BTreeMap::from([("--probe".into(), label.into())]);
            deck.bind_float_policy(&mut c, Analysis::Ac, &flags, std::iter::empty())?;
            assert_eq!(c.charge_closure_note().is_some(), allowed, "{label}");
        }
        let mut write = raw::Request {
            file: "out.raw".into(),
            append: false,
            format: raw::Format::Raw(false),
            vectors: vec!["all".into(), "frequency".into(), "v1#branch".into()],
            target: raw::Target::Analysis,
        };
        let flags = BTreeMap::new();
        deck.bind_float_policy(&mut c, Analysis::Ac, &flags, std::iter::once(&write))?;
        assert!(c.charge_closure_note().is_some());
        write.vectors.push("unknown#branch".into());
        deck.bind_float_policy(&mut c, Analysis::Ac, &flags, std::iter::once(&write))?;
        assert!(c.charge_closure_note().is_none());

        // The current row still binds if an assembly omits a named terminal.
        // Do not accept the remaining pins as a complete observation.
        let mut other = zams_solve::parse_netlist("V1 ext 0 1\nC1 ext mid 2p\nC2 mid 0 1p")?;
        assert!(raw::bind_static(&deck, &other, "i(v1)").is_ok());
        let cli = BTreeMap::from([("--probe".into(), "i(v1)".into())]);
        deck.bind_float_policy(&mut other, Analysis::Ac, &cli, std::iter::empty())?;
        assert!(other.charge_closure_note().is_none());
        Ok(())
    }

    #[test]
    fn cmin_is_included_in_island_charge_across_a_source_jump() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            let deck = floating_deck(&[
                // A current step changes dV/dt without imposing an impulse on CMIN.
                "I1 0 in SFFM(0 1m 1 0 1 1n 0 90)",
                "R1 in 0 1k",
                "C1 in mid 2p",
                "C2 mid 0 1p",
                ".tran 100p 2n",
            ])?;
            let flags = BTreeMap::from([("--cmin".into(), "1p".into())]);
            let mut builder = deck.builder()?;
            crate::sim::stamp_cmin(&mut builder, flags.get("--cmin"))?;
            let mut c = deck.finish_circuit(builder)?;
            deck.plan_floats(&mut c, Analysis::Tran, &flags, std::iter::empty())?;
            assert!(c.charge_closure_note().is_some());
            let [input, mid] = ["in", "mid"].map(|s| c.node(s).unwrap());
            let config = zams_solve::Config {
                max_step: 2e-11,
                ..Default::default()
            };
            let mut sim = zams_solve::Simulator::new(c, config, vec![], true)?;
            let mut saw_jump = false;
            while sim.time < 2e-9 {
                let (step, _) = sim.step(2e-9)?;
                if sim.time == 1e-9 {
                    assert_eq!(step.last[input.0], 0.);
                    assert_eq!(sim.voltage(input), 0.);
                    saw_jump = true;
                }
                // 2 pF to the drive, 1 pF + 1 pF CMIN to ground.
                assert!((sim.voltage(mid) - 0.5 * sim.voltage(input)).abs() < 1e-12);
            }
            assert!(saw_jump);
            // The input sees 2 pF including its own CMIN. After 1 ns the
            // effectively constant 1 mA drive has charged it for half a time constant.
            let expected = 0.5 * (1. - (-0.5_f64).exp());
            assert!((sim.voltage(mid) - expected).abs() < 1e-4);
            Ok(())
        })
    }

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
                ("--probe", "v(in,mid)", kind == Analysis::Tran),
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
            assert_eq!(c.charge_closure_note().is_some(), kind == Analysis::Tran);
            deck.saves.labels.clear();
        }
        for kind in [Analysis::Dc, Analysis::Op, Analysis::Hb, Analysis::Pss] {
            deck.bind_float_policy(&mut c, kind, &flags, std::iter::empty())?;
            assert!(c.charge_closure_note().is_none());
        }
        Ok(())
    }
}
