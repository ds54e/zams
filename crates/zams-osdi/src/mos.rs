//! Translate SPICE MOS inputs before building the descriptor scatter map.
use crate::{
    OsdiError, OsdiLibrary, Result,
    library::{Model, Parameter, invalid},
};

pub const BSIM3V32: &str = "bsim3v32";

/// BSIM3 family names in preference order. BSIM3v3.2 requires an explicit request.
pub const BSIM3_DESCRIPTORS: &[&str] = &[
    "bsim3v3",
    "bsim3",
    "bsim3va",
    "bsim3v3va",
    "sp_bsim3v3",
    BSIM3V32,
];

pub(crate) const PIN_CURRENTS: [&str; 4] = ["id", "ig", "is", "ib"];

pub fn is_bsim3(name: &str) -> bool {
    BSIM3_DESCRIPTORS
        .iter()
        .any(|s| name.eq_ignore_ascii_case(s))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bsim3Revision {
    V32,
    V33,
}

/// Resolve an instantiated BSIM3 card before looking for a provider. As in
/// model setup, string assignments follow numeric ones. Leave the actual
/// version on the card so the descriptor receives the requested patch.
pub fn bsim3_revision(
    kind: &str,
    params: &[(String, f64)],
    strings: &[(String, String)],
) -> std::result::Result<Bsim3Revision, String> {
    fn version<T>(fields: &[(String, T)]) -> Option<&T> {
        fields
            .iter()
            .rev()
            .find(|(k, _)| k.eq_ignore_ascii_case("version"))
            .map(|(_, v)| v)
    }

    let explicit_v32 = kind.eq_ignore_ascii_case(BSIM3V32);
    let numeric;
    let release = if let Some(text) = version(strings) {
        text.as_str()
    } else if let Some(value) = version(params) {
        // Real-valued descriptors encode 3.2.4 as 3.24.
        numeric = value.to_string();
        &numeric
    } else if explicit_v32 {
        // A named 3.2 descriptor already specifies its revision.
        return Ok(Bsim3Revision::V32);
    } else {
        use std::{io::Write, sync::Once};
        static WARNING: Once = Once::new();
        WARNING.call_once(|| {
            let _ = writeln!(
                std::io::stderr(),
                "warning: missing BSIM3 version, assuming 3.3 (bsim3v3)"
            );
        });
        return Ok(Bsim3Revision::V33);
    };
    match release {
        "3.2" | "3.2.0" | "3.20" | "3.2.2" | "3.22" | "3.2.3" | "3.23" | "3.2.4" | "3.24" => {
            Ok(Bsim3Revision::V32)
        }
        "3.3" | "3.3.0" | "3.30" if !explicit_v32 => Ok(Bsim3Revision::V33),
        _ => Err(format!(
            "MODEL_UNAVAILABLE: invalid BSIM3 version {release:?} for {kind}"
        )),
    }
}

pub fn is_bsim4(name: &str) -> bool {
    ["bsim4", "bsim4va", "bsim4_ecl"]
        .iter()
        .any(|s| name.eq_ignore_ascii_case(s))
}

pub fn is_psp103(name: &str) -> bool {
    ["PSP103VA", "PSP103TVA", "PSPNQS103VA"]
        .iter()
        .any(|s| name.eq_ignore_ascii_case(s))
}

/// Known descriptors whose native quantities exclude simulator copies.
pub fn per_copy_opvars(name: &str) -> bool {
    is_psp103(name)
        || ["bsimbulk", "bsimcmg_va", "bsimsoi_va"]
            .iter()
            .any(|s| name.eq_ignore_ascii_case(s))
}

/// Remove both temperature inputs before setup, keeping the last value of each.
pub fn take_bsim_temperature_inputs(params: &mut Vec<(String, f64)>) -> (Option<f64>, f64) {
    let mut temp = None;
    let mut delta = 0.;
    params.retain(|(key, value)| {
        if key.eq_ignore_ascii_case("temp") {
            temp = Some(*value);
        } else if key.eq_ignore_ascii_case("dtemp") {
            delta = *value;
        } else {
            return true;
        }
        false
    });
    (temp, delta)
}

/// Match native BSIM4. An explicit TEMP overrides ambient plus DTEMP.
pub fn take_bsim_temperature(params: &mut Vec<(String, f64)>, ambient_c: f64) -> f64 {
    let (temp, delta) = take_bsim_temperature_inputs(params);
    temp.unwrap_or(ambient_c + delta)
}

fn bsim3_alias(key: &str) -> &str {
    match key {
        "$mfactor" => "m",
        "delvt0" => "delvto",
        "vtho" => "vth0",
        "lvtho" => "lvth0",
        "wvtho" => "wvth0",
        "pvtho" => "pvth0",
        "npeak" => "nch",
        "lnpeak" => "lnch",
        "wnpeak" => "wnch",
        "pnpeak" => "pnch",
        _ => key,
    }
}

impl Model {
    // Use the same alias precedence when routing a setting and writing it.
    // An exact descriptor entry always wins, including native aliases.
    pub(crate) fn input_parameter(&self, name: &str) -> Option<&Parameter> {
        lookup_input(&self.params, &self.name, name)
    }
}

fn lookup_input<'a>(
    params: &'a std::collections::HashMap<String, Parameter>,
    descriptor: &str,
    name: &str,
) -> Option<&'a Parameter> {
    if let Some(param) = params.get(name) {
        return Some(param);
    }
    let key = name.to_ascii_lowercase();
    params.get(&key).or_else(|| {
        if key == "m" {
            params.get("$mfactor")
        } else if is_bsim3(descriptor) {
            params.get(bsim3_alias(&key))
        } else {
            None
        }
    })
}

/// Kit model names, including lexical subcircuit prefixes.
pub fn asap7_model(name: &str) -> bool {
    let base = name.rsplit('.').next().unwrap_or(name);
    base.starts_with("asap7")
        || matches!(
            base,
            "nmos_rvt"
                | "pmos_rvt"
                | "nmos_lvt"
                | "pmos_lvt"
                | "nmos_slvt"
                | "pmos_slvt"
                | "nmos_sram"
                | "pmos_sram"
        )
}

pub const ASAP7_FIN_WIDTH: f64 = 27e-9;

/// Validate CDL geometry before removing redundant width. NF remains a
/// distinct input to the descriptor. Generic CMG permits real fin counts.
pub fn fin_geometry(
    params: &mut Vec<(String, f64)>,
    asap7: bool,
    default: Option<f64>,
) -> Result<()> {
    let get = |key: &str| {
        params
            .iter()
            .rev()
            .find(|(k, _)| k.eq_ignore_ascii_case(key))
            .map(|(_, v)| *v)
    };
    let width = get("w");
    let Some(fins) = get("nfin").or(default) else {
        return if asap7 || width.is_some() {
            Err(invalid("missing nfin for ASAP7 geometry"))
        } else {
            Ok(())
        };
    };
    if !fins.is_finite() || fins <= 0. || ((asap7 || width.is_some()) && fins.fract() != 0.) {
        return Err(invalid("expected finite positive nfin (integer for ASAP7)"));
    }
    if let Some(w) = width {
        let expected = fins * ASAP7_FIN_WIDTH;
        if !w.is_finite() || (w - expected).abs() > 4. * f64::EPSILON * expected {
            return Err(invalid("ASAP7 w must equal nfin * 27n"));
        }
        params.retain(|(k, _)| !k.eq_ignore_ascii_case("w"));
    }
    Ok(())
}

/// Native positions before terminal collapse or external ties.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosRoles {
    pub dgsb: [usize; 4],
    pub thermal: Option<usize>,
    pub substrate: Option<usize>,
}

fn roles(names: &[String]) -> Result<MosRoles> {
    let mut positions = [None; 6];
    for (index, name) in names.iter().enumerate() {
        let role = match name.to_ascii_lowercase().as_str() {
            "d" | "drain" => 0,
            "g" | "gate" | "fg" => 1,
            "s" | "source" => 2,
            "b" | "bulk" | "body" | "substrate" | "e" | "bg" => 3,
            "t" | "dt" | "temp" => 4,
            "sub" => 5,
            _ => return Err(invalid(format!("unknown MOS terminal {name}"))),
        };
        if positions[role].replace(index).is_some() {
            return Err(invalid(format!("duplicate MOS terminal {name}")));
        }
    }
    let [Some(d), Some(g), Some(s), Some(b), thermal, substrate] = positions else {
        return Err(invalid(
            "expected MOS terminals D, G, S, B and optional sub and T",
        ));
    };
    Ok(MosRoles {
        dgsb: [d, g, s, b],
        thermal,
        substrate,
    })
}

fn terminal_order(names: &[String]) -> Result<[usize; 4]> {
    let roles = roles(names)?;
    if names.len() != 4 {
        return Err(invalid("expected four MOS terminals D, G, S, B"));
    }
    let mut order = [0; 4];
    for (pin, index) in roles.dgsb.into_iter().enumerate() {
        order[index] = pin;
    }
    Ok(order)
}

impl OsdiLibrary {
    /// External terminals in descriptor order, excluding internal nodes.
    pub fn terminal_names(&self, descriptor: &str) -> Option<&[String]> {
        let model = self
            .models
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(descriptor))?;
        Some(&model.nodes[..model.terminals])
    }

    pub fn mos_roles(&self, descriptor: &str) -> Result<MosRoles> {
        let pins = self
            .terminal_names(descriptor)
            .ok_or_else(|| OsdiError::UnknownModel(descriptor.into()))?;
        roles(pins)
    }

    /// Native input ID, shared by every alias in this descriptor.
    pub fn parameter_id(&self, descriptor: &str, name: &str) -> Option<u32> {
        self.models
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(descriptor))?
            .input_parameter(name)
            .map(|param| param.id)
    }

    /// Scalar input type, using the descriptor's canonical and alias lookup.
    pub fn parameter_type(&self, descriptor: &str, name: &str) -> Option<crate::ParamType> {
        use crate::ParamType;
        use crate::abi::{PARA_TY_INT, PARA_TY_MASK, PARA_TY_REAL, PARA_TY_STR};
        let model = self
            .models
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(descriptor))?;
        let param = model.input_parameter(name)?;
        match param.flags & PARA_TY_MASK {
            PARA_TY_REAL => Some(ParamType::Real),
            PARA_TY_INT => Some(ParamType::Int),
            PARA_TY_STR => Some(ParamType::Str),
            _ => None,
        }
    }

    /// Scope declared by the descriptor, excluding operating-point outputs.
    pub fn parameter_scope(&self, descriptor: &str, name: &str) -> Option<crate::ParamScope> {
        use crate::abi::{PARA_KIND_INST, PARA_KIND_MASK, PARA_KIND_MODEL};
        let model = self
            .models
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(descriptor))?;
        let param = model.input_parameter(name)?;
        match param.flags & PARA_KIND_MASK {
            PARA_KIND_MODEL => Some(crate::ParamScope::Model),
            PARA_KIND_INST => Some(crate::ParamScope::Instance),
            _ => None,
        }
    }

    /// Indices into a SPICE [drain, gate, source, bulk] array in native port
    /// order. Only external pins participate, before ties and ground collapse.
    pub fn mos_terminal_order(&self, descriptor: &str) -> Result<[usize; 4]> {
        let pins = self
            .terminal_names(descriptor)
            .ok_or_else(|| OsdiError::UnknownModel(descriptor.into()))?;
        terminal_order(pins)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bsim4_explicit_temperature_overrides_dtemp() {
        let setup = |inputs: &[(&str, f64)]| {
            let mut params = vec![("w".to_string(), 2e-6)];
            params.extend(inputs.iter().map(|&(key, value)| (key.to_string(), value)));
            let temp = take_bsim_temperature(&mut params, 27.);
            assert_eq!(params, [("w".to_string(), 2e-6)]);
            temp.to_bits()
        };
        assert_eq!(setup(&[]), 27_f64.to_bits());
        let reference = setup(&[("temp", 77.)]);
        assert_eq!(reference, 77_f64.to_bits());
        assert_eq!(setup(&[("dtemp", 50.)]), reference);
        assert_eq!(setup(&[("temp", 77.), ("dtemp", 50.)]), reference);
        assert_eq!(setup(&[("DTEMP", 50.), ("TEMP", 77.)]), reference);
        assert_eq!(
            setup(&[("temp", 17.), ("dtemp", 5.), ("TEMP", 77.)]),
            reference
        );
    }

    #[test]
    fn multiplier_fallback_requires_mfactor_and_respects_explicit_m() {
        let mut params = std::collections::HashMap::new();
        assert!(lookup_input(&params, "hicumL2va", "m").is_none());
        let par = Parameter {
            structural: false,
            id: 1,
            flags: 0,
            len: 0,
        };
        params.insert("$mfactor".into(), par);
        assert_eq!(lookup_input(&params, "hicumL2va", "M").unwrap().id, 1);
        params.insert("m".into(), Parameter { id: 2, ..par });
        assert_eq!(lookup_input(&params, "vbic13_4t", "m").unwrap().id, 2);
        assert_eq!(
            lookup_input(&params, "vbic13_4t", "$mfactor").unwrap().id,
            1
        );
    }

    #[test]
    fn bsim3_descriptor_order_and_revision_aliases() {
        assert_eq!(
            BSIM3_DESCRIPTORS,
            [
                "bsim3v3",
                "bsim3",
                "bsim3va",
                "bsim3v3va",
                "sp_bsim3v3",
                "bsim3v32"
            ]
        );
        assert!(is_bsim3("BSIM3V32"));
        assert!(!is_bsim4("bsim3v32"));
    }

    #[test]
    fn bsim3_aliases_preserve_size_prefixes() {
        for prefix in ["", "l", "w", "p"] {
            for (old, new) in [("vtho", "vth0"), ("npeak", "nch"), ("u0", "u0")] {
                assert_eq!(
                    bsim3_alias(&format!("{prefix}{old}")),
                    format!("{prefix}{new}")
                );
            }
        }
    }

    #[test]
    fn mos_thermal_roles() {
        let pins = roles(&["dt", "fg", "s", "bg", "d"].map(String::from)).unwrap();
        assert_eq!(pins.dgsb, [4, 1, 2, 3]);
        assert_eq!(pins.thermal, Some(0));
        assert!(roles(&["d", "g", "s", "e", "bg"].map(String::from)).is_err());
    }

    #[test]
    fn mos_permutation_preserves_ties_and_ground() {
        let order = terminal_order(&["Gate", "D", "body", "Source"].map(String::from)).unwrap();
        let pins = [17, 19, crate::abi::GROUND, 17];
        assert_eq!(order.map(|i| pins[i]), [19, 17, 17, crate::abi::GROUND]);
        for bad in [["d", "g", "s", "source"], ["d", "g", "s", "di"]] {
            assert!(terminal_order(&bad.map(String::from)).is_err());
        }
        assert!(terminal_order(&["d", "g", "s"].map(String::from)).is_err());
    }
}
