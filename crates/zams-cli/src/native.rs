//! Rebuild a private OSDI instance with the deck's configured values and native defaults.
use crate::{expr::scalar, Result};
use std::sync::Arc;
use zams_osdi::{abi, InstanceBuilder, OsdiArena, OsdiError, OsdiLibrary, ParamScope};
use zams_solve::{SpiceDeck, SpiceElement};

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

pub(super) fn configured_arena(
    deck: &SpiceDeck,
    e: &SpiceElement,
    libs: &[Arc<OsdiLibrary>],
    pins: &[u32],
) -> Result<OsdiArena> {
    let option = |key: &str, default| deck.options.get(key).map_or(Ok(default), |s| scalar(s));
    let (model, params) = e.args.split_first().ok_or("missing OSDI model")?;
    let card = deck
        .models
        .get(model)
        .ok_or_else(|| format!("missing model {model}"))?;
    let mut builder = instance(libs, &card.model_type)?;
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
    for (k, v) in &card.strings {
        builder.set_string_param(ParamScope::Model, k, v)?;
    }
    for [k, v] in params.as_chunks::<2>().0 {
        builder.set_param_numeric(ParamScope::Instance, k, scalar(v)?)?;
    }
    let first = pins
        .iter()
        .copied()
        .filter(|&n| n != abi::GROUND)
        .max()
        .map_or(0, |n| n + 1);
    Ok(builder.setup_with_gmin(
        option("temp", 27.)? + 273.15,
        pins,
        first,
        tnom + 273.15,
        option("gmin", 1e-12)?,
        None,
    )?)
}
