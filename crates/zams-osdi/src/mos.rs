//! Translate SPICE MOS inputs before building the descriptor scatter map.
use crate::{
    OsdiError, OsdiLibrary, Result,
    library::{Model, Parameter, invalid},
};

/// Preference order for generic level 8, 49 and 53 cards.
pub const BSIM3_DESCRIPTORS: &[&str] = &["bsim3v3", "bsim3", "bsim3va", "bsim3v3va", "sp_bsim3v3"];

pub fn is_bsim3(name: &str) -> bool {
    BSIM3_DESCRIPTORS
        .iter()
        .any(|s| name.eq_ignore_ascii_case(s))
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

fn terminal_order(names: &[String]) -> Result<[usize; 4]> {
    let mut order = [0; 4];
    let mut seen = [false; 4];
    if names.len() != 4 {
        return Err(invalid("expected four MOS terminals D, G, S, B"));
    }
    for (index, name) in names.iter().enumerate() {
        let pin = match name.to_ascii_lowercase().as_str() {
            "d" | "drain" => 0,
            "g" | "gate" => 1,
            "s" | "source" => 2,
            "b" | "bulk" | "body" | "substrate" => 3,
            _ => return Err(invalid(format!("unknown MOS terminal {name}"))),
        };
        if std::mem::replace(&mut seen[pin], true) {
            return Err(invalid(format!("duplicate MOS terminal {name}")));
        }
        order[index] = pin;
    }
    Ok(order)
}

impl OsdiLibrary {
    /// Native input ID, shared by every alias in this descriptor.
    pub fn parameter_id(&self, descriptor: &str, name: &str) -> Option<u32> {
        self.models
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(descriptor))?
            .input_parameter(name)
            .map(|param| param.id)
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
        let model = self
            .models
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(descriptor))
            .ok_or_else(|| OsdiError::UnknownModel(descriptor.into()))?;
        terminal_order(&model.nodes[..model.terminals])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multiplier_fallback_requires_mfactor_and_respects_explicit_m() {
        let mut params = std::collections::HashMap::new();
        assert!(lookup_input(&params, "hicumL2va", "m").is_none());
        let par = Parameter {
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
