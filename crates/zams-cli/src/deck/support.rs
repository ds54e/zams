//! Select analyses from the bound point, after include, hierarchy and sweep
//! expansion. Compat enumerates declared analyses or one explicit CLI mode.
use crate::{
    devices::{Control, Extra, LocatedExtra},
    expr::scalar,
    rf, Result,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_api::support::{support, Element, Kind, Refusal};
use zams_solve::{Source, SourceLine, SpiceDeck, SpiceElement};

fn check_element(
    analysis: &str,
    kind: Kind,
    name: &str,
    origin: Option<&SourceLine>,
) -> std::result::Result<(), Refusal> {
    // The full noise sensitivity table needs small-signal derivatives
    // even for a fixed BJT with PTF=0. Keep the specific nonzero-PTF
    // diagnostic and ordinary noise support in the shared device table.
    if matches!((kind, analysis), (Kind::Bjt, "noise-sens")) {
        return Err(Refusal {
            code: "BJT_UNSUPPORTED",
            element: name.into(),
            origin: origin.map(ToString::to_string),
            analysis: analysis.into(),
            hint: "BJT small-signal parameter sensitivity is unsupported even with PTF=0",
        });
    }
    support(
        Element {
            kind,
            name,
            origin: origin.map(|s| s as &dyn std::fmt::Display),
        },
        analysis,
    )
}

fn excess_phase(card: &zams_solve::ModelCard) -> bool {
    card.numeric.iter().any(|(key, v)| key == "ptf" && *v != 0.)
}

fn ltra_lossy(deck: &SpiceDeck, line: &SpiceElement) -> Option<bool> {
    let card = deck.models.get(line.args.first()?)?;
    (card.model_type == "ltra").then(|| {
        card.numeric
            .iter()
            .any(|(key, value)| matches!(key.as_str(), "r" | "g" | "rs" | "gd") && *value != 0.)
    })
}

impl super::DeckPlan<'_> {
    pub(super) fn check_support(
        &self,
        deck: &SpiceDeck,
        rf: &rf::Deck,
        extra: &[LocatedExtra],
        uic: bool,
        hb_sample: Option<&str>,
    ) -> Result<()> {
        let flags = self.flags;
        let mut analyses = Vec::new();
        let requested = self.requested.as_str();
        if requested == "compat" {
            let tran = deck.tran.is_some() || deck.options.contains_key("trannoise_fmax");
            for (name, declared) in [
                ("pz", rf.pz.is_some()),
                ("hb", rf.hb.is_some()),
                ("tran", tran),
                ("noise", deck.noise.is_some()),
                ("sens", deck.sens.is_some()),
                ("ac", deck.ac.is_some()),
                ("stb", deck.stb.is_some()),
                ("tf", deck.tf.is_some()),
                ("dc", deck.dc.is_some()),
            ] {
                if declared {
                    analyses.push(name);
                }
            }
            if analyses.is_empty() || deck.op {
                analyses.push("op");
            }
        } else {
            analyses.push(requested);
        }
        let mut winding = BTreeMap::new();
        let mut voltages = BTreeSet::new();
        fn pair(nodes: &[String]) -> (&str, &str) {
            let (p, n) = (nodes[0].as_str(), nodes[1].as_str());
            (p.min(n), p.max(n))
        }
        // Preserve the compact hierarchy unless we need terminal names
        // for a winding or actual source arguments for a periodic analysis.
        if deck.element_kinds().any(|kind| kind == 'l') {
            for e in deck.elements() {
                if e.kind == 'v' {
                    voltages.insert(pair(&e.nodes));
                }
                if e.kind == 'l' {
                    winding.insert(&e.name, pair(&e.nodes));
                }
            }
        }
        for mut analysis in analyses {
            if analysis == "tran"
                && (flags.contains_key("--noise-fmax")
                    || deck.options.contains_key("trannoise_fmax"))
            {
                analysis = "trannoise";
            }
            if analysis == "stb" && flags.contains_key("--periodic") {
                analysis = "pstb";
            }
            if analysis == "noise" && flags.contains_key("--sens") {
                analysis = "noise-sens";
            }
            let check = |kind, name: &str, site: Option<&SourceLine>| {
                check_element(analysis, kind, name, site)
            };
            let forced = matches!(analysis, "pss" | "pac" | "pnoise" | "pstb")
                && !flags.contains_key("--autonomous");
            // Event shooting with UIC never solves the singular DC loop.
            // Integrate the winding flux and let the Floquet gate reject
            // any conserved (unit multiplier) current mode.
            let event_uic = analysis == "pss"
                && uic
                && (flags.contains_key("--poincare") || flags.contains_key("--power-breakdown"));
            for port in &rf.nports {
                check(Kind::Nport, &port.name, Some(&port.origin))?;
                if forced
                    && (flags.contains_key("--method")
                        || deck.options.contains_key("method")
                        || flags.contains_key("--max-newton")
                        || flags.get("--engine").is_some_and(|s| s == "shooting"))
                {
                    support(
                        Element {
                            kind: Kind::Nport,
                            name: &port.name,
                            origin: Some(&port.origin),
                        },
                        "shooting",
                    )?;
                }
            }
            // Forced periodic analyses normally use shooting. Nports and
            // native-line PNoise dispatch to HB even without an engine flag.
            let hb_pnoise = analysis == "pnoise"
                && (flags.get("--engine").is_some_and(|s| s == "hb")
                    || !rf.lines.is_empty()
                    || deck.element_kinds().any(|kind| matches!(kind, 'o' | 't')));
            let hb = !rf.hb_autonomous
                && !flags.contains_key("--autonomous")
                && (matches!(analysis, "hb" | "hbmatch")
                    || forced && (!rf.nports.is_empty() || hb_pnoise));
            // A companion .tran owns these controls, even when batch is
            // currently elaborating only the driven HB step.
            if hb && analysis == "hb" && deck.tran.is_none() && !self.batch_has_tran {
                for key in ["method", "trannoise_fmax"] {
                    if deck.options.contains_key(key) {
                        return Err(crate::outcome::input(format!(
                            "unsupported option {key} for driven HB without .tran"
                        )));
                    }
                }
            }
            let period = if forced || hb {
                flags.get("--period").map(|s| scalar(s)).transpose()?
            } else {
                None
            };
            let shooting = if forced && !hb {
                // PSTB uses --start for the frequency sweep and shoots at zero.
                let start = if analysis == "pstb" {
                    0.
                } else {
                    flags.get("--start").map_or(Ok(0.), |s| scalar(s))?
                };
                period.map(|p| (start, p))
            } else {
                None
            };
            let f0 = if hb {
                flags
                    .get("--fund")
                    .map(|s| scalar(s))
                    .transpose()?
                    .or(period.map(f64::recip))
                    .or(rf.hb.map(|x| x.0))
            } else {
                None
            };
            let check_wave = |s: Source, name: &str, origin: Option<&SourceLine>| -> Result<()> {
                // Check the sampled offset before periodicity. File-backed
                // PWL sources also bypass the native HB source setter.
                if let Some(target) = hb_sample.filter(|t| name.eq_ignore_ascii_case(t)) {
                    return Err(
                        format!("cannot sample DC offset of pwl source {target} in HB").into(),
                    );
                }
                if let Some((start, period)) = shooting {
                    if !s.repeats(start, period) {
                        check(Kind::ShootingPwl, name, origin)?;
                    }
                } else if !f0.is_some_and(|f| s.pwl_cycles(f).is_some())
                    && !rf.fund2.is_some_and(|f| s.pwl_cycles(f).is_some())
                {
                    check(Kind::Pwl, name, origin)?;
                }
                Ok(())
            };
            let check_line = |kind| {
                matches!(
                    (analysis, kind),
                    ("pz" | "noise-sens", 't' | 'o')
                        | ("sens" | "pss" | "pac", 't')
                        | ("trannoise", 'o')
                ) || (kind == 'o' && forced && !hb && matches!(analysis, "pss" | "pac"))
            };
            let ac_sens = analysis == "noise-sens"
                || analysis == "sens"
                    && (deck.sens.as_ref().is_some_and(|s| s.sweep.is_some())
                        || flags.contains_key("--start"));
            // Batch periodic cards use HB, which supports delayed sources.
            let check_delay = matches!(analysis, "pz" | "sens" | "noise-sens")
                || (self.transient && forced && !hb);
            // PAC switches to event shooting only if a discrete contact is
            // present. A smooth switch alone does not trigger that path.
            let auto_events = analysis == "pac" && forced && !hb && deck.tran.is_some();
            let events = matches!(analysis, "pss" | "pac" | "pnoise")
                && (flags.contains_key("--poincare") || flags.contains_key("--power-breakdown"));
            let check_switches =
                matches!(analysis, "hb" | "hbmatch" | "pss" | "pac" | "pnoise") && !events;
            let mut first_switch = None;
            let mut discrete = false;
            for line in &rf.lines {
                if matches!(analysis, "pz" | "noise-sens")
                    || (analysis == "trannoise" && line.lossy())
                {
                    check(Kind::TransmissionLine, &line.name, line.origin.as_ref())?;
                }
            }
            if !winding.is_empty()
                || hb
                || shooting.is_some()
                || check_switches
                || deck.element_kinds().any(|k| {
                    (k == 'q' && analysis != "acmatch")
                        || (k == 'm' && analysis == "pnoise")
                        || (k == 'j' && ac_sens)
                        || (k == 'd' && analysis == "sens")
                        || check_line(k)
                })
            {
                for e in deck.elements() {
                    if e.kind == 'm' || (e.kind == 'q' && analysis != "acmatch") {
                        if let Some(card) = e.args.first().and_then(|model| deck.models.get(model))
                        {
                            if e.kind == 'q' {
                                check(
                                    if excess_phase(card) {
                                        Kind::BjtExcessPhase
                                    } else {
                                        Kind::Bjt
                                    },
                                    &e.name,
                                    e.location.as_ref(),
                                )?;
                            } else if card.is_mos1() {
                                check(Kind::Mos1, &e.name, e.location.as_ref())?;
                            }
                        }
                    }
                    if e.kind == 'j' && ac_sens {
                        check(Kind::Jfet, &e.name, e.location.as_ref())?;
                    }
                    if e.kind == 'd' && analysis == "sens" && deck.uses_foundry_diode(e)? {
                        check(Kind::FoundryDiode, &e.name, e.location.as_ref())?;
                    }
                    // A lossless LTRA stamps the same delayed line as a T card.
                    // Lossy lines use the scattering model instead.
                    if check_line(e.kind)
                        && match (analysis, e.kind) {
                            ("trannoise", 'o') => ltra_lossy(deck, e) == Some(true),
                            ("pss" | "pac", 'o') => ltra_lossy(deck, e) == Some(false),
                            _ => true,
                        }
                    {
                        check(Kind::TransmissionLine, &e.name, e.location.as_ref())?;
                    }
                    if check_switches && e.kind == 's' {
                        let smooth = deck
                            .switch_model(e)?
                            .numeric
                            .iter()
                            .any(|(k, v)| k == "vh" && *v < 0.);
                        discrete |= !smooth;
                        first_switch.get_or_insert((smooth, &e.name, e.location.as_ref()));
                    }
                    if !event_uic && e.kind == 'l' && voltages.contains(&winding[&e.name]) {
                        check(Kind::VoltageLoop, &e.name, e.location.as_ref())?;
                    }
                    if hb || shooting.is_some() {
                        if let Some(s) = e.pwl()? {
                            check_wave(s, &e.name, e.location.as_ref())?;
                        }
                    }
                }
            }
            for (device, site) in extra {
                if check_delay {
                    if let Some(name) = transport_delay(device) {
                        check(Kind::TransportDelay, name, site.as_ref())?;
                    }
                }
                match device {
                    Extra::Behavior { name, expr, .. } if hb && expr.uses_time() => {
                        return Err(crate::front::located_at(
                            site.as_ref(),
                            format!("{name}: harmonic balance requires time-invariant device laws"),
                        )
                        .into());
                    }
                    Extra::CurrentSwitch {
                        name, hysteresis, ..
                    } if check_switches => {
                        discrete |= *hysteresis >= 0.;
                        first_switch.get_or_insert((*hysteresis < 0., name, site.as_ref()));
                    }
                    Extra::Laplace { name, .. } => check(Kind::Laplace, name, site.as_ref())?,
                    Extra::Mutual(name, a, b, k)
                        if k.abs() == 1.
                            && winding.contains_key(a)
                            && winding.get(a) == winding.get(b) =>
                    {
                        check(Kind::SingularFlux, name, site.as_ref())?
                    }
                    Extra::FileSource {
                        name,
                        points,
                        repeat,
                        delay,
                        ..
                    } if hb || shooting.is_some() => check_wave(
                        Source::timed_pwl(points.to_vec(), *repeat, *delay)?,
                        name,
                        site.as_ref(),
                    )?,
                    _ => (),
                }
            }
            if let Some((smooth, name, site)) = first_switch.filter(|_| !(auto_events && discrete))
            {
                let kind = if smooth {
                    Kind::SmoothSwitch
                } else {
                    Kind::DiscreteSwitch
                };
                check(kind, name, site).map_err(|mut refusal| {
                    if forced && analysis == "pnoise" {
                        refusal.hint = "driven PNoise does not support S/W switches. Use a clock-controlled behavioral resistor and resolve the shortest RC time constant in .tran";
                    }
                    refusal
                })?;
            }
        }
        Ok(())
    }
}

fn transport_delay(device: &Extra) -> Option<&str> {
    match device {
        Extra::Linear {
            name,
            control: Control::Voltage { td: Some(td), .. },
            ..
        }
        | Extra::Behavior {
            name, td: Some(td), ..
        } if *td > 0. => Some(name),
        _ => None,
    }
}

impl super::LoadedDeck {
    fn adjoint_delay(&self) -> Option<(Kind, &str, Option<&SourceLine>)> {
        if let Some(line) = self.rf.lines.first() {
            return Some((Kind::TransmissionLine, &line.name, line.origin.as_ref()));
        }
        if self.element_kinds().any(|k| matches!(k, 't' | 'o')) {
            if let Some(e) = self.elements().iter().find(|e| matches!(e.kind, 't' | 'o')) {
                return Some((Kind::TransmissionLine, &e.name, e.location.as_ref()));
            }
        }
        self.extra.iter().find_map(|(e, site)| {
            transport_delay(e).map(|name| (Kind::TransportDelay, name, site.as_ref()))
        })
    }

    // Only adjoint recordings require memoryless devices. Forward runs
    // (including paired mismatch draws) can still use delayed elements.
    pub(crate) fn check_transient_adjoint(&self, analysis: &str) -> Result<()> {
        let Some((kind, name, site)) = self.adjoint_delay() else {
            return Ok(());
        };
        let element = Element {
            kind,
            name,
            origin: None,
        };
        if let Err(reason) = support(element, analysis) {
            let Some(site) = site else {
                return Err(crate::outcome::input(reason));
            };
            return Err(Box::new(crate::outcome::CodedError {
                exit: crate::Exit::Input,
                file: site.file.display().to_string(),
                line: Some(site.line),
                object: name.into(),
                code: reason.code,
                message: format!("element={name} analysis={analysis}"),
                hint: if analysis == "tranmatch" && !self.rf.lines.is_empty() {
                    "mismatch analysis does not support RF ports or transmission lines"
                } else {
                    reason.hint
                },
            }));
        }
        Ok(())
    }
}

impl super::DeckPlan<'_> {
    // These decisions depend on the bound provider or on how the active
    // draws reach the circuit. Only compat needs to predict the solver path.
    pub(crate) fn check_projection(
        &self,
        deck: &super::LoadedDeck,
        index: usize,
        analysis: &str,
    ) -> Result<()> {
        if analysis == "noise-sens" {
            if let Some(e) = deck
                .elements()
                .iter()
                .find(|e| deck.builtin_bsim4_instance(e))
            {
                check_element(analysis, Kind::BuiltinBsim4, &e.name, e.location.as_ref())?;
            }
        }
        if !matches!(analysis, "acmatch" | "dcmatch" | "tranmatch") {
            return Ok(());
        }
        // changes() rejects RF lines before pairing, even with coupled
        // inductors. Native T and O cards can use the paired path below.
        if analysis == "tranmatch" {
            if let Some((kind, name, site)) = deck.adjoint_delay() {
                if !deck.rf.lines.is_empty()
                    || self.mismatch_uses_adjoint(index, analysis, false)?
                {
                    check_element(analysis, kind, name, site)?;
                }
            }
            return Ok(());
        }
        let candidate = match analysis {
            "dcmatch" => None,
            _ => deck.elements().iter().find_map(|e| {
                let kind = match (analysis, e.kind) {
                    ("acmatch", 'j') => Kind::Jfet,
                    ("acmatch", 'q') if excess_phase(deck.models.get(e.args.first()?)?) => {
                        Kind::BjtExcessPhase
                    }
                    _ => return None,
                };
                Some((kind, e.name.as_str(), e.location.as_ref()))
            }),
        };
        let delay = || {
            deck.extra.iter().find_map(|(e, site)| {
                transport_delay(e).map(|name| (Kind::TransportDelay, name, site.as_ref()))
            })
        };
        if let Some((kind, name, site)) = candidate.or_else(delay) {
            let require_pair = matches!(kind, Kind::Jfet | Kind::BjtExcessPhase);
            if self.mismatch_uses_adjoint(index, analysis, require_pair)? {
                check_element(analysis, kind, name, site)?;
            }
        }
        Ok(())
    }
}
