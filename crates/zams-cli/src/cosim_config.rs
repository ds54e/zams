//! Native per-instance view bindings and scoped interface element (IE) cards.
//! This standalone schema is separate from the `zams cosim --connect` pin map.
//!
//! ```json
//! {
//!   "views": {"top.Xadc": "svrnm", "top.Xctrl": "rtl"},
//!   "ie_cards": {
//!     "*": {"vsup": "auto", "rhi": 80, "tr_ps": 12},
//!     "top.Xctrl": {"vsup": 1.2, "trise_ps": 4}
//!   }
//! }
//! ```

#[doc(hidden)]
pub mod reader;

use reader::{identifier, IeOverrides, Json};
use std::collections::BTreeMap;
use zams_solve::GuardPolicy;
use zams_vams::connect::LogicConnectModule;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// Shared crossing parameters. Times are in seconds and min_span is in volts.
/// A logic release uses 1 GΩ by default. JSON `"rz": "inf"` opens it completely.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IeParams {
    pub model: LogicConnectModule,
    /// Optional real/Norton shunt resistance in ohms, independent of logic `rz`.
    pub r_off: Option<f64>,
    pub rise: f64,
    pub fall: f64,
    pub tx: f64,
    pub tx_x: f64,
    pub min_span: f64,
    pub policy: GuardPolicy,
}

impl Default for IeParams {
    fn default() -> Self {
        Self {
            model: LogicConnectModule::default(),
            r_off: None,
            rise: 0.,
            fall: 0.,
            tx: 0.,
            tx_x: 0.,
            min_span: 0.,
            policy: GuardPolicy::Snap,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum View {
    #[default]
    Spice,
    Osdi,
    SvRnm,
    Rtl,
}

/// Auto leaves supply discovery to elaboration.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Supply {
    #[default]
    Auto,
    Volts(f64),
}

impl Supply {
    fn parse(j: &mut Json<'_>) -> Result<Self> {
        if j.rest().starts_with('"') {
            if j.string()? == "auto" {
                return Ok(Self::Auto);
            }
        } else {
            let volts = j.finite()?;
            if volts > 0. {
                return Ok(Self::Volts(volts));
            }
        }
        Err("vsup requires \"auto\" or a positive voltage".into())
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct IeCard {
    pub vsup: Supply,
    pub params: IeParams,
}

#[derive(Default)]
struct CardOverrides {
    vsup: Option<Supply>,
    params: IeOverrides,
}

impl CardOverrides {
    fn parse(j: &mut Json<'_>) -> Result<Self> {
        let mut card = Self::default();
        j.object(|key, j| {
            if key == "vsup" {
                card.vsup = Some(Supply::parse(j)?);
                Ok(())
            } else {
                card.params.field(key, j)
            }
        })?;
        Ok(card)
    }

    fn apply(self, base: IeCard) -> Result<IeCard> {
        Ok(IeCard {
            vsup: self.vsup.unwrap_or(base.vsup),
            params: self.params.apply(base.params)?,
        })
    }
}

fn instance_path(path: &str) -> Result<()> {
    for segment in path.split('.') {
        identifier(segment).map_err(|e| format!("invalid instance path {path:?}: {e}"))?;
    }
    Ok(())
}

/// Case-sensitive, exact instance paths made of dot-separated simple identifiers.
/// Views default to SPICE. IE fields cascade from `*` through enclosing scopes,
/// regardless of declaration order. A card can target an unbound instance.
#[derive(Debug, Default)]
pub struct Config {
    pub views: BTreeMap<String, View>,
    pub default_ie: IeCard,
    pub ie_cards: BTreeMap<String, IeCard>,
}

impl Config {
    /// Parse and validate a standalone JSON document without loading a netlist.
    pub fn parse(src: &str) -> Result<Self> {
        let mut config = Self::default();
        let mut cards = BTreeMap::new();
        let mut json = Json::new(src, "co-simulation config");
        json.object(|key, j| match key {
            "views" => j.object(|path, j| {
                instance_path(path)?;
                let view = match j.string()?.as_str() {
                    "spice" => View::Spice,
                    "osdi" => View::Osdi,
                    "svrnm" => View::SvRnm,
                    "rtl" => View::Rtl,
                    name => return Err(format!("unknown view {name:?} for {path:?}").into()),
                };
                config.views.insert(path.into(), view);
                Ok(())
            }),
            "ie_cards" => j.object(|scope, j| {
                if scope != "*" {
                    instance_path(scope)?;
                }
                let card =
                    CardOverrides::parse(j).map_err(|e| format!("IE card {scope:?}: {e}"))?;
                cards.insert(scope.to_owned(), card);
                Ok(())
            }),
            _ => Err(format!("unknown co-simulation config field {key:?}").into()),
        })?;
        if !json.rest().is_empty() {
            return Err("trailing data after co-simulation config".into());
        }

        if let Some(global) = cards.remove("*") {
            config.default_ie = global
                .apply(config.default_ie)
                .map_err(|e| format!("global IE card: {e}"))?;
        }
        // BTreeMap visits each parent before its descendants, even when the
        // child was declared first. Validate only after inheriting its fields.
        for (scope, card) in cards {
            let resolved = card
                .apply(config.ie_for(&scope))
                .map_err(|e| format!("IE card {scope:?}: {e}"))?;
            config.ie_cards.insert(scope, resolved);
        }
        Ok(config)
    }

    pub fn view_for(&self, instance: &str) -> View {
        self.views.get(instance).copied().unwrap_or_default()
    }

    pub fn ie_for(&self, instance: &str) -> IeCard {
        std::iter::successors(Some(instance), |s| s.rsplit_once('.').map(|(p, _)| p))
            .find_map(|scope| self.ie_cards.get(scope).copied())
            .unwrap_or(self.default_ie)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn view_bindings_are_exact_and_case_sensitive() -> Result<()> {
        let config = Config::parse(
            r#"{"views":{
            "top.Xa":"spice", "top.Xb":"osdi", "top.Xb.adc":"svrnm", "top.xa":"rtl"
        }}"#,
        )?;
        assert_eq!(config.views.len(), 4);
        assert_eq!(config.view_for("top.Xa"), View::Spice);
        assert_eq!(config.view_for("top.Xb"), View::Osdi);
        assert_eq!(config.view_for("top.Xb.adc"), View::SvRnm);
        assert_eq!(config.view_for("top.xa"), View::Rtl);
        assert_eq!(config.view_for("top.Xb.other"), View::Spice);
        Ok(())
    }

    #[test]
    fn omitted_cards_use_the_legacy_logic_defaults() -> Result<()> {
        let card = Config::parse("{}")?.ie_for("top.Xa");
        assert_eq!(card.vsup, Supply::Auto);
        let p = card.params;
        assert_eq!(p.model, LogicConnectModule::default());
        assert_eq!(p.policy, GuardPolicy::Snap);
        assert_eq!([p.rise, p.fall, p.tx, p.tx_x, p.min_span], [0.; 5]);
        Ok(())
    }

    #[test]
    fn scoped_cards_inherit_before_validation_in_either_order() -> Result<()> {
        let global = r#""*":{"vsup":1.8,"rhi":80,"tr_ps":12,"high_ratio":0.9}"#;
        let local = r#""top.Xa":{"vsup":"auto","trise_ps":4,"low_ratio":0.7,"x_policy":"x"}"#;
        for fields in [format!("{global},{local}"), format!("{local},{global}")] {
            let config = Config::parse(&format!(r#"{{"ie_cards":{{{fields}}}}}"#))?;
            let card = config.ie_for("top.Xa");
            assert_eq!(card.vsup, Supply::Auto);
            let p = card.params;
            assert_eq!((p.model.low_ratio, p.model.high_ratio), (0.7, 0.9));
            assert_eq!(p.model.rhi, 80.);
            assert_eq!((p.rise, p.fall), (4e-12, 12e-12));
            assert_eq!(p.policy, GuardPolicy::X);
            let other = config.ie_for("top.Xab");
            assert_eq!(other.vsup, Supply::Volts(1.8));
            assert_eq!(other.params.rise, 12e-12);
            assert_eq!(other.params.policy, GuardPolicy::Snap);
        }
        Ok(())
    }

    #[test]
    fn descendants_inherit_nearest_whole_scope_and_explicit_resets() -> Result<()> {
        let config = Config::parse(
            r#"{"ie_cards":{
            "chip.A.pad":{"low_ratio":0.8,"vsup":"auto","trise_ps":0},
            "*":{"vsup":1.2,"tr_ps":4},
            "chip.A":{"high_ratio":0.9,"rhi":77}
        }}"#,
        )?;
        let pad = config.ie_for("chip.A.pad.rx");
        assert_eq!(pad.vsup, Supply::Auto);
        assert_eq!((pad.params.rise, pad.params.fall), (0., 4e-12));
        assert_eq!(pad.params.model.rhi, 77.);
        assert_eq!(config.ie_for("chip.A.pad2").vsup, Supply::Volts(1.2));
        assert_eq!(config.ie_for("chip.AA.pad"), config.default_ie);
        Ok(())
    }

    #[test]
    fn reject_ambiguous_or_malformed_configuration() {
        for src in [
            r#"{"views":{"top.X":"rtl","top.\u0058":"spice"}}"#,
            r#"{"views":{"top.X":"analog"}}"#,
            r#"{"views":{"*":"rtl"}}"#,
            r#"{"views":{"top..X":"rtl"}}"#,
            r#"{"views":{"":"rtl"}}"#,
            r#"{"views":[]}"#,
            r#"{"ie_cards":{"top. X":{}}}"#,
            r#"{"ie_cards":{"*":{},"*":{}}}"#,
            r#"{"ie_cards":{"*":{"rhi":10,"rhi":20}}}"#,
            r#"{"ie_cards":{"*":{"typo":1}}}"#,
            r#"{"view":{}}"#,
            "{} {}",
        ] {
            assert!(Config::parse(src).is_err(), "{src}");
        }
    }

    #[test]
    fn reject_invalid_ie_values_with_scope() {
        for field in [
            r#""vsup":"1.8""#,
            r#""vsup":0"#,
            r#""vsup":1e999"#,
            r#""rhi":-10"#,
            r#""rlo":0"#,
            r#""rz":1e-310"#,
            r#""low_ratio":-0.1"#,
            r#""high_ratio":1.1"#,
            r#""low_ratio":0.5"#, // Equal to the inherited high threshold.
            r#""tr_ps":-1"#,
            r#""tx_x_ps":1e400"#,
            r#""min_span_v":-0.1"#,
            r#""x_policy":"invalid""#,
        ] {
            let src = format!(r#"{{"ie_cards":{{"*":{{"high_ratio":0.5}},"top.X":{{{field}}}}}}}"#);
            let error = Config::parse(&src).unwrap_err();
            assert!(error.to_string().contains("top.X"), "{field}: {error}");
        }
    }
}
