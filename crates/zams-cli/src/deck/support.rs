//! Select analyses from the bound point, after include, hierarchy and sweep
//! expansion. Compat enumerates declared analyses or one explicit CLI mode.
use crate::{
    devices::{Extra, LocatedExtra},
    expr::scalar,
    rf, Result,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_api::support::{support, Element, Kind};
use zams_solve::{Source, SourceLine, SpiceDeck};

impl super::DeckPlan<'_> {
    pub(super) fn check_support(
        &self,
        deck: &SpiceDeck,
        rf: &rf::Deck,
        extra: &[LocatedExtra],
        uic: bool,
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
            let check = |kind, name: &str, origin: Option<&SourceLine>| {
                support(
                    Element {
                        kind,
                        name,
                        origin: origin.map(|s| s as &dyn std::fmt::Display),
                    },
                    analysis,
                )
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
            let check_wave = |s: Source, name: &str, origin: Option<&SourceLine>| {
                if let Some((start, period)) = shooting {
                    if !s.repeats(start, period) {
                        return check(Kind::ShootingPwl, name, origin);
                    }
                    return Ok(());
                }
                if f0.is_some_and(|f| s.pwl_cycles(f).is_some())
                    || rf.fund2.is_some_and(|f| s.pwl_cycles(f).is_some())
                {
                    Ok(())
                } else {
                    check(Kind::Pwl, name, origin)
                }
            };
            let unsupported_line = |kind| {
                matches!(
                    (analysis, kind),
                    ("pz", 't' | 'o') | ("sens" | "pss" | "pac", 't')
                )
            };
            // Forced PAC automatically selects event shooting on a transient
            // mesh. Keep refusing switches for HB and decks without a mesh.
            let events = (analysis == "pac" && forced && !hb && deck.tran.is_some())
                || (analysis == "pss"
                    && (flags.contains_key("--poincare")
                        || flags.contains_key("--power-breakdown")));
            let check_switches =
                matches!(analysis, "hb" | "hbmatch" | "pss" | "pac" | "pnoise") && !events;
            if analysis == "pz" {
                for line in &rf.lines {
                    check(Kind::TransmissionLine, &line.name, line.origin.as_ref())?;
                }
            }
            if !winding.is_empty()
                || hb
                || shooting.is_some()
                || check_switches
                || deck
                    .element_kinds()
                    .any(|k| k == 'q' || (k == 'm' && analysis == "pnoise") || unsupported_line(k))
            {
                for e in deck.elements() {
                    if matches!(e.kind, 'q' | 'm') {
                        if let Some(card) = e.args.first().and_then(|model| deck.models.get(model))
                        {
                            if e.kind == 'q' {
                                let ptf =
                                    card.numeric.iter().any(|(key, v)| key == "ptf" && *v != 0.);
                                check(
                                    if ptf { Kind::BjtExcessPhase } else { Kind::Bjt },
                                    &e.name,
                                    e.location.as_ref(),
                                )?;
                            } else if card.is_mos1() {
                                check(Kind::Mos1, &e.name, e.location.as_ref())?;
                            }
                        }
                    }
                    if unsupported_line(e.kind) {
                        check(Kind::TransmissionLine, &e.name, e.location.as_ref())?;
                    }
                    // Negative hysteresis lowers to a smooth conductance.
                    if check_switches
                        && e.kind == 's'
                        && deck
                            .switch_model(e)?
                            .numeric
                            .iter()
                            .any(|(k, v)| k == "vh" && *v >= 0.)
                    {
                        check(Kind::DiscreteSwitch, &e.name, e.location.as_ref())?;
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
                match device {
                    Extra::CurrentSwitch {
                        name, hysteresis, ..
                    } if matches!(analysis, "hb" | "hbmatch") && *hysteresis >= 0. => {
                        check(Kind::DiscreteSwitch, name, site.as_ref())?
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
        }
        Ok(())
    }
}
