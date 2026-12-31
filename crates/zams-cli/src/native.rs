//! Rebuild a private OSDI instance with the deck's configured values and native defaults.
use crate::{deck::LoadedDeck, expr::scalar, Result};
use std::sync::Arc;
use zams_osdi::{abi, InstanceBuilder, ModelInfo, OsdiArena, OsdiError, OsdiLibrary, ParamScope};
use zams_solve::SpiceElement;

#[derive(Debug)]
pub(super) struct LoadError {
    pub message: String,
    diagnostic: Option<String>,
}

impl std::fmt::Display for LoadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)?;
        if let Some(diagnostic) = &self.diagnostic {
            write!(f, "\n{diagnostic}")?;
        }
        Ok(())
    }
}

impl std::error::Error for LoadError {}

// A rejected descriptor has no library handle. In particular, absdelay and
// module flags can also come from 0.4, so don't infer an ABI from the error.
pub(super) fn load_error(path: &std::path::Path, error: OsdiError) -> LoadError {
    if let OsdiError::UnsupportedFeature(feature) = &error {
        if matches!(
            feature.as_str(),
            "hidden_state"
                | "initial_step"
                | "final_step"
                | "absdelay"
                | "transition"
                | "discontinuity"
        ) || feature.starts_with("module flags ")
        {
            let library = crate::quoted(&path.to_string_lossy());
            let warning = format!(
                r#"{{{}"severity":"warning","code":"osdi_unsupported_extension","library":{library},"extension":{},"action":"rejected"}}"#,
                crate::JSON_V1_PREFIX,
                crate::quoted(feature)
            );
            return LoadError {
                message: format!("{library}: unsupported OSDI extension {feature}"),
                diagnostic: Some(warning),
            };
        }
    }
    let (code, reason) = match error {
        OsdiError::LoadFailed(detail) => (
            "osdi_load_failed",
            format!("cannot load OSDI library: {detail}"),
        ),
        OsdiError::UnsupportedVersion { major, minor } => (
            "osdi_unsupported_version",
            format!("unsupported OSDI version {major}.{minor}, expected 0.3, 0.4 or 0.5"),
        ),
        OsdiError::MissingSymbol(name) => {
            ("osdi_missing_symbol", format!("missing OSDI symbol {name}"))
        }
        OsdiError::LayoutMismatch(detail) => (
            "osdi_layout_mismatch",
            format!("OSDI layout mismatch: {detail}"),
        ),
        OsdiError::NullDescriptor => (
            "osdi_invalid_descriptor",
            "empty OSDI descriptor table".into(),
        ),
        OsdiError::InvalidDescriptor(detail) => (
            "osdi_invalid_descriptor",
            format!("invalid OSDI descriptor: {detail}"),
        ),
        _ => {
            return LoadError {
                message: format!("{}: {error}", zams_osdi::diagnostic_path(path)),
                diagnostic: None,
            }
        }
    };
    let library = crate::quoted(&path.to_string_lossy());
    let diagnostic = format!(
        r#"{{{}"severity":"error","code":"{code}","library":{library},"message":{},"action":"rejected"}}"#,
        crate::JSON_V1_PREFIX,
        crate::quoted(&reason)
    );
    LoadError {
        message: format!("{library}: {reason}"),
        diagnostic: Some(diagnostic),
    }
}

pub(super) fn extension_warnings(
    info: ModelInfo<'_>,
    transient: bool,
) -> impl Iterator<Item = String> + '_ {
    // Simulator::step invokes accept on successful transient steps.
    let ignored = info
        .unsupported_extensions
        .iter()
        .copied()
        .filter(move |&extension| !transient || extension != "accept");
    ignored.map(move |extension| {
        format!(
            r#"{{{}"severity":"warning","code":"osdi_unsupported_extension","osdi_version":"{}","descriptor":{},"extension":{},"action":"ignored"}}"#,
            crate::JSON_V1_PREFIX,
            info.version,
            crate::quoted(info.name),
            crate::quoted(extension)
        )
    })
}

pub(super) fn instance(libs: &[Arc<OsdiLibrary>], descriptor: &str) -> Result<InstanceBuilder> {
    let lib = libs
        .iter()
        .find(|lib| {
            lib.model_names()
                .any(|name| name.eq_ignore_ascii_case(descriptor))
        })
        .ok_or_else(|| format!("missing OSDI descriptor {descriptor}"))?;
    Ok(lib.instance(descriptor)?)
}

fn bsim(descriptor: &str) -> bool {
    zams_osdi::mos::is_bsim4(descriptor) || zams_osdi::mos::is_bsim3(descriptor)
}

pub(super) fn instance_temperature(descriptor: &str, key: &str) -> bool {
    (key.eq_ignore_ascii_case("temp") || key.eq_ignore_ascii_case("dtemp")) && bsim(descriptor)
}

pub(super) fn configured_arena(
    deck: &LoadedDeck,
    e: &SpiceElement,
    pins: &[u32],
) -> Result<OsdiArena> {
    let option = |key: &str, default| deck.options.get(key).map_or(Ok(default), |s| scalar(s));
    let (model, params) = e.args.split_first().ok_or("missing OSDI model")?;
    let card = deck
        .models
        .get(model)
        .ok_or_else(|| format!("missing model {model}"))?;
    let descriptor = deck.osdi_descriptor(card);
    let mut builder = instance(&deck.osdi_libraries, descriptor)?;
    let tnom = option("tnom", 27.)?;
    if !card
        .numeric
        .iter()
        .any(|(k, _)| k.eq_ignore_ascii_case("tnom"))
    {
        match builder.set_param_numeric(ParamScope::Model, "tnom", tnom) {
            Ok(()) | Err(OsdiError::UnknownParam(_)) => (),
            Err(e) => return Err(e.into()),
        }
    }
    for (k, v) in &card.numeric {
        builder.set_param_numeric(ParamScope::Model, k, *v)?;
    }
    // The SPICE level card fixes polarity even when TYPE is absent or overridden.
    if bsim(descriptor) && matches!(card.model_type.as_str(), "nmos" | "pmos") {
        let polarity = if card.model_type == "pmos" { -1. } else { 1. };
        builder.set_param_numeric(ParamScope::Model, "type", polarity)?;
    }
    for (k, v) in &card.strings {
        builder.set_string_param(ParamScope::Model, k, v)?;
    }
    let mut inputs = Vec::new();
    for [k, v] in params.as_chunks::<2>().0 {
        if let Some(value) = v.strip_prefix('"').and_then(|s| s.strip_suffix('"')) {
            builder.set_string_param(ParamScope::Instance, k, value)?;
        } else {
            inputs.push((k.clone(), scalar(v)?));
        }
    }
    let mut temp = option("temp", 27.)?;
    if bsim(descriptor) {
        temp = zams_osdi::mos::take_bsim_temperature(&mut inputs, temp);
    }
    if descriptor == "bsimcmg_va" {
        let default = card
            .numeric
            .iter()
            .find(|(k, _)| k == "nfin")
            .map(|(_, v)| *v);
        zams_osdi::mos::fin_geometry(&mut inputs, zams_osdi::mos::asap7_model(model), default)?;
    }
    for (k, v) in inputs {
        builder.set_param_numeric(ParamScope::Instance, &k, v)?;
    }
    let first = pins
        .iter()
        .copied()
        .filter(|&n| n != abi::GROUND)
        .max()
        .map_or(0, |n| n + 1);
    builder.set_newton_tolerances(
        option("reltol", 1e-4)?,
        option("abstol", 1e-12)?,
        option("vntol", 1e-6)?,
    )?;
    Ok(builder.setup_with_gmin(
        temp + 273.15,
        pins,
        first,
        tnom + 273.15,
        option("gmin", 1e-12)?,
        None,
    )?)
}
