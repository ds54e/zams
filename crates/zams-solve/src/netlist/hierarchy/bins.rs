//! Geometry metadata belongs to the lexical model declaration, not the OSDI card.
use super::{error, Instance, ModelBinding, ModelCard, Result};
use crate::circuit::Bsim;
use std::collections::BTreeMap;
use zams_osdi::binning::{bsim3_edge_match, select_bin, BinBounds, BinError, ModelBin};

pub(in crate::netlist) fn base_name(name: &str) -> Option<&str> {
    let (base, suffix) = name.rsplit_once('.')?;
    (!base.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()))
        .then_some(base)
}

#[derive(Clone)]
pub(super) struct Bin {
    name: String,
    bounds: BinBounds,
    bsim: Option<Bsim>,
    cmg: bool,
    scaled: bool,
}

impl Bin {
    pub(super) fn new(binding: &ModelBinding, bounds: BinBounds, card: &ModelCard) -> Self {
        Self {
            name: binding.name.clone(),
            bounds,
            cmg: card.model_type.eq_ignore_ascii_case("bsimcmg_va"),
            bsim: Bsim::from_card(&card.model_type, &card.numeric),
            scaled: binding.scaled,
        }
    }

    const KEYS: [&str; 4] = ["lmin", "lmax", "wmin", "wmax"];

    pub(super) fn take_bounds(params: &mut Vec<(String, String)>) -> Vec<(String, String)> {
        let mut bounds = Vec::new();
        params.retain_mut(|param| {
            if Self::KEYS.contains(&param.0.as_str()) {
                bounds.push(std::mem::take(param));
                false
            } else {
                true
            }
        });
        bounds
    }

    /// An exact dotted name without bin attributes remains an ordinary model.
    pub(super) fn evaluate_bounds(
        name: &str,
        params: &[(String, String)],
        mut number: impl FnMut(&str) -> Result<f64>,
    ) -> Result<Option<BinBounds>> {
        if params.is_empty() {
            return Ok(None);
        }

        let mut bounds = [None; 4];
        for (key, expr) in params {
            let i = Self::KEYS
                .iter()
                .position(|&k| k == key)
                .ok_or_else(|| error(format!("unknown bin bound {key} on model {name}")))?;
            if bounds[i].replace(number(expr)?).is_some() {
                return Err(error(format!("duplicate {key} on model {name}")));
            }
        }
        let [Some(lmin), Some(lmax), Some(wmin), Some(wmax)] = bounds else {
            return Err(error(format!(
                "model {name} requires LMIN, LMAX, WMIN and WMAX"
            )));
        };
        let bounds = BinBounds::new(lmin, lmax, wmin, wmax)
            .map_err(|e| error(format!("{e} on model {name}")))?;
        Ok(Some(bounds))
    }
}

#[derive(Clone, Default)]
pub(super) struct BinFamily {
    bins: BTreeMap<String, (usize, Bin)>,
}

impl BinFamily {
    pub(super) fn replace(&mut self, name: &str, bin: Option<Bin>, depth: usize) {
        if let Some(bin) = bin {
            self.bins.insert(name.to_owned(), (depth, bin));
        } else {
            self.bins.remove(name);
        }
    }

    /// Return the qualified model and the geometry factor left to apply before setup.
    pub(super) fn select(
        &self,
        base: &str,
        params: &[(String, String)],
        wnflag: bool,
        scope: &Instance,
    ) -> Result<(&str, f64)> {
        let value = |key: &str| params.iter().rev().find(|(k, _)| k == key).map(|(_, v)| v);
        let dimension = |key: &str| -> Result<f64> {
            let value =
                value(key).ok_or_else(|| error(format!("missing {key} for bin family {base}")))?;
            super::super::number(value)
        };
        // All visible members share one input unit, even in a mixed family.
        let (mut l, mut w) = (
            dimension("l")?,
            if value("w").is_none() && self.bins.values().all(|(_, bin)| bin.cmg) {
                dimension("nfin")? * zams_osdi::mos::ASAP7_FIN_WIDTH
            } else {
                dimension("w")?
            },
        );
        let scaled = self.bins.values().any(|(_, bin)| bin.scaled);
        let scale = if scaled { scope.geometry_scale() } else { 1. };
        l *= scale;
        w *= scale;
        if let Some(nf) = value("nf") {
            let nf = super::super::number(nf)?;
            crate::device::positive_parameter(base, "nf", nf)?;
            // Use only visible members, including replacements in child scopes.
            if self
                .bins
                .values()
                .all(|(_, bin)| bin.bsim == Some(Bsim::Bsim4))
            {
                if nf.fract() != 0. {
                    return Err(error(format!("expected integer nf for {base}, got {nf}")));
                }
                if wnflag {
                    w /= nf;
                }
            }
        }
        // A zero lower bound is common. Underflow at scale or per-finger
        // conversion must not turn an invalid MOS into a first-bin match.
        crate::device::positive_parameter(base, "l", l)?;
        crate::device::positive_parameter(base, "w", w)?;
        let bins = self.bins.values().map(|(depth, bin)| ModelBin {
            name: &bin.name,
            bounds: bin.bounds,
            depth: *depth,
        });
        let selected = select_bin(bins, l, w)
            .or_else(|e| {
                if e == BinError::Gap {
                    let mut nearby = self.bins.values().filter(|(_, bin)| {
                        bin.bsim == Some(Bsim::Bsim3)
                            && bsim3_edge_match(bin.bounds.as_array(), l, w)
                    });
                    if let (Some((_, bin)), None) = (nearby.next(), nearby.next()) {
                        return Ok(bin.name.as_str());
                    }
                }
                Err(e)
            })
            .map_err(|e| error(format!("{e} for {base} at L={l} W={w}")))?;
        // Level cards apply the deck scale at setup. A native member of
        // a mixed family expects SI geometry, with total W independent of NF.
        let factor = if scaled
            && self
                .bins
                .values()
                .any(|(_, b)| b.scaled && b.name == selected)
        {
            scope.local_geometry_factor()
        } else {
            scale
        };
        Ok((selected, factor))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unknown_bound_returns_a_model_error() {
        let params = [("length".into(), "1".into())];
        let err = Bin::evaluate_bounds("n.1", &params, |_| unreachable!()).unwrap_err();
        assert!(err
            .to_string()
            .contains("unknown bin bound length on model n.1"));
    }

    #[test]
    fn evaluated_bounds_select_shared_corner_and_outer_edges() -> Result<()> {
        let deck = crate::parse_spice_str(
            "shared corner
             .param edge=1u
             .model n.1 bsim4 lmin=0 lmax=edge wmin=0 wmax=edge
             .model n.2 bsim4 lmin=0 lmax=edge wmin=edge wmax=2u
             .model n.3 bsim4 lmin=edge lmax=2u wmin=0 wmax=edge
             .model n.4 bsim4 lmin=min(1u,2u) lmax=2u wmin=edge wmax=2u
             M1 d g 0 0 n l=1u w=2u nf=2
             M2 d g 0 0 n l=2u w=4u nf=2
             M3 d g 0 0 n l=999n w=2u nf=2
             M4 d g 0 0 n l=1u w=1.998u nf=2",
            None,
        )?;
        let selected: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
        assert_eq!(selected, ["n%2e4", "n%2e4", "n%2e2", "n%2e3"]);
        Ok(())
    }

    #[test]
    fn bsim3_bins_keep_drawn_width_and_native_size_coefficients() -> Result<()> {
        for level in [8, 49, 53] {
            let deck = crate::parse_spice_str(
                &format!(
                    "BSIM3 geometry
                 .model p.1 pmos level={level} lmin=.2u lmax=1u wmin=.5u wmax=2u
                 .model p.2 pmos (level={level} version=3.3.0 binunit=1
                 + lmin=.2u lmax=1u wmin=2u wmax=4u vth0=-.5 lvth0=.1 wvth0=.2 pvth0=.3)
                 M1 d g s b p l=.5 w=2 nf=2 m=3
                 .option scale=1u"
                ),
                None,
            )?;
            assert_eq!(deck.elements()[0].args[0], "p%2e2");
            let card = &deck.models["p%2e2"];
            assert_eq!(
                Bsim::from_card(&card.model_type, &card.numeric),
                Some(Bsim::Bsim3)
            );
            assert_eq!(card.strings, [("version".into(), "3.3.0".into())]);
            assert_eq!(card.value("lmin"), None);
            for (key, value) in [
                ("binunit", 1.),
                ("vth0", -0.5),
                ("lvth0", 0.1),
                ("wvth0", 0.2),
                ("pvth0", 0.3),
            ] {
                assert_eq!(card.value(key), Some(value));
            }
        }
        Ok(())
    }

    #[test]
    fn bsim4_bins_use_finger_width_without_changing_instance_geometry() -> Result<()> {
        let deck = crate::parse_spice_str(
            "multifinger
             .model nch.1 bsim4 lmin=0 lmax=1u wmin=0.5u wmax=1u
             .model nch.2 bsim4 lmin=0 lmax=1u wmin=1u wmax=2u
             .model nch.3 bsim4 lmin=0 lmax=1u wmin=2u wmax=5u
             .subckt cell d fingers=4
             M1 d g 0 0 nch l=150n w=4u nf={fingers} m=3
             N2 d g 0 0 nch l=150n w=5u nf=10 wnflag=1 dtemp=-0.0
             M3 d g 0 0 nch l=150n w=4u nf=4 wnflag=0
             M4 d g 0 0 nch l=150n w=5u nf=10 wnflag=0
             .ends
             X1 d cell",
            None,
        )?;
        let elements = deck.elements();
        assert_eq!(
            elements[0].args,
            ["nch%2e2", "l", "150n", "w", "4u", "nf", "4", "m", "3"]
        );
        assert_eq!(
            elements[1].args,
            ["nch%2e1", "l", "150n", "w", "5u", "nf", "10", "dtemp", "-0.0"]
        );
        assert_eq!(elements[2].args[0], "nch%2e3");
        assert_eq!(elements[3].args[0], "nch%2e3");
        Ok(())
    }

    #[test]
    fn only_bsim4_families_bin_by_finger_width() -> Result<()> {
        for (model, expected) in [
            ("nmos level=72", "fet%2e2"),
            ("pmos level=72", "fet%2e2"),
            ("bsimcmg_va", "fet%2e2"),
            ("psp103va", "fet%2e2"),
            ("bsim4", "fet%2e1"),
            ("bsim4_ecl", "fet%2e1"),
            ("nmos level={lvl}", "fet%2e1"),
            ("pmos level=54", "fet%2e1"),
        ] {
            let deck = crate::parse_spice_str(
                &format!(
                    "multifinger
                     .param lvl=14
                     .model fet.1 {model} lmin=0 lmax=1u wmin=0 wmax=2u
                     .model fet.2 {model} lmin=0 lmax=1u wmin=2u wmax=5u
                     M1 d g 0 0 fet l=150n w=4u nf=4 wnflag=1 dtemp=-0.0"
                ),
                None,
            )?;
            assert_eq!(
                deck.elements()[0].args,
                [expected, "l", "150n", "w", "4u", "nf", "4", "dtemp", "-0.0"],
                "{model}"
            );
        }
        Ok(())
    }

    #[test]
    fn bsim4_rejects_invalid_finger_geometry_and_width_flags() {
        for (params, key) in [
            ("nf=0", "nf"),
            ("nf=-1", "nf"),
            ("nf=4 wnflag=0.5", "wnflag"),
            ("nf=4 wnflag=2", "wnflag"),
        ] {
            let text = format!(
                "invalid geometry\n.model nch.1 bsim4 lmin=0 lmax=1u wmin=0 wmax=5u\nM1 d g 0 0 nch l=150n w=4u {params}"
            );
            let err = crate::parse_spice_str(&text, None).unwrap_err().to_string();
            assert!(err.contains("<input>:3") && err.contains(key), "{err}");
        }
    }

    #[test]
    fn instance_wnflag_overrides_deck_option_and_mos1_keeps_scaled_width() -> Result<()> {
        let deck = crate::parse_spice_str(
            "width options
             .model nch.1 bsim4 lmin=0 lmax=1u wmin=0 wmax=2u
             .model nch.2 bsim4 lmin=0 lmax=1u wmin=2u wmax=5u
             .model old.1 __cli_nmos1 lmin=0 lmax=1u wmin=2u wmax=5u
             M1 d g 0 0 nch l=150n w=4u nf=4
             M2 d g 0 0 nch l=150n w=4u nf=4 wnflag=1
             M3 d g 0 0 old l=.15 w=4 nf=4 wnflag=1
             .option scale=1u wnflag=0",
            None,
        )?;
        let elements = deck.elements();
        assert_eq!(elements[0].args[0], "nch%2e2");
        assert_eq!(elements[1].args[0], "nch%2e1");
        assert_eq!(elements[2].args[0], "old%2e1");
        Ok(())
    }

    #[test]
    fn shorter_slice_owns_outer_length_at_shared_width() -> Result<()> {
        let mut family = BinFamily::default();
        for (name, length, width) in [("m.1", 0.0..4., 0.0..2.), ("m.2", 0.0..3., 2.0..4.)] {
            family.replace(
                name,
                Some(Bin {
                    name: name.into(),
                    bsim: None,
                    cmg: false,
                    scaled: false,
                    bounds: BinBounds::new(length.start, length.end, width.start, width.end)
                        .unwrap(),
                }),
                0,
            );
        }
        let select = |l: f64, w: f64| {
            family
                .select(
                    "m",
                    &[("l".into(), l.to_string()), ("w".into(), w.to_string())],
                    true,
                    &Instance::default(),
                )
                .map(|(name, _)| name)
        };
        assert_eq!(select(3., 2.)?, "m.2");
        assert_eq!(select(3_f64.next_up(), 2_f64.next_down())?, "m.2");
        assert_eq!(select(4., 1.)?, "m.1");
        assert!(select(3.1, 2.5).is_err());
        Ok(())
    }
}
