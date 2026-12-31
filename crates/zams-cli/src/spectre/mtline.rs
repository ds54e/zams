//! Lower vector components into scalar metadata so the native Spectre hierarchy
//! evaluates each coefficient in its declaring scope at each sweep point.
use super::{fields, front::expression, input::Line, split, sweep::ScopeDepth, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};
use zams_solve::{ModelCard, SourceLine, SpiceElement};

const LOSSES: [(&str, &str); 2] = [("rskin", "rs"), ("gdloss", "gd")];

pub(super) fn loss_key(name: &str) -> Option<&'static str> {
    LOSSES
        .into_iter()
        .find_map(|(alias, key)| (name == alias || name == key).then_some(key))
}

// Alter and sweep can target an instance of a forward-declared line model.
// Other devices and cells can have independent parameters named rs and rskin.
pub(super) fn models<'a>(lines: impl Iterator<Item = &'a Line>) -> Result<BTreeSet<String>> {
    let mut names = BTreeSet::new();
    let mut scope = ScopeDepth::default();
    for line in lines {
        let (cmd, args) = split(&line.text);
        if scope.top_level(line) && !line.spice && cmd == "model" {
            if let [name, "mtline", ..] = fields(args)?.as_slice() {
                names.insert(name.to_ascii_lowercase());
            }
        }
    }
    Ok(names)
}

// Merge whole matrices by their physical name before numbering components.
pub(super) fn normalize_losses(params: &mut BTreeMap<String, String>) -> Result<()> {
    for (alias, key) in LOSSES {
        if let Some(value) = params.remove(alias) {
            if params.insert(key.into(), value).is_some() {
                return Err(format!("duplicate mtline parameter {key} ({alias})").into());
            }
        }
    }
    Ok(())
}

pub(super) fn instance(mut params: super::front::Params) -> Result<String> {
    let m = params.multiplier()?;
    Ok(format!("{}{m}", operands(params.0)?))
}

pub(super) fn operands(mut params: BTreeMap<String, String>) -> Result<String> {
    normalize_losses(&mut params)?;
    let mut text = String::new();
    for (key, raw) in params {
        match key.as_str() {
            "len" | "n" => write!(text, " {key}={{{}}}", expression(&raw)?)?,
            "r" | "l" | "g" | "c" | "rs" | "gd" => {
                let values = super::front::vector_fields(crate::mtline::matrix_body(&raw))?;
                if values.is_empty() || values.len() > 16 {
                    return Err("invalid mtline matrix size".into());
                }
                for (i, v) in values.iter().enumerate() {
                    write!(text, " {key}_{i}={{{}}}", expression(v)?)?;
                }
            }
            _ => return Err(format!("unsupported mtline parameter {key}").into()),
        }
    }
    Ok(text)
}

pub(super) fn bind(
    name: String,
    e: &SpiceElement,
    model: &ModelCard,
    origin: Option<SourceLine>,
) -> Result<crate::mtline::Line> {
    if !model.strings.is_empty() {
        return Err("mtline requires numeric model parameters".into());
    }
    let mut instance = BTreeMap::new();
    for pair in e.args[1..].as_chunks::<2>().0 {
        instance.insert(pair[0].clone(), crate::expr::scalar(&pair[1])?);
    }
    let model: BTreeMap<_, _> = model.numeric.iter().cloned().collect();
    let get = |k: &str| instance.get(k).or_else(|| model.get(k)).copied();
    // Hierarchy expansion attaches the accumulated X multiplier to the
    // metadata instance, independently of the model's conductor count.
    let multiplier = instance
        .get("$mfactor")
        .or_else(|| instance.get("m"))
        .copied()
        .unwrap_or(1.);
    if !multiplier.is_finite() || multiplier <= 0. {
        return Err("instance multiplier m must be finite and positive".into());
    }
    let length = get("len").ok_or("mtline requires len")?;
    let m = crate::mtline::dimension(get("n").unwrap_or(e.nodes.len() as f64 / 2. - 1.))?;
    if e.nodes.len() != 2 * (m + 1) {
        return Err("mtline terminal count disagrees with n".into());
    }
    let mut matrices = BTreeMap::new();
    for k in ["r", "l", "g", "c", "rs", "gd"] {
        let source = if instance.contains_key(&format!("{k}_0")) {
            &instance
        } else {
            &model
        };
        let values: Vec<_> = (0..16)
            .map_while(|i| source.get(&format!("{k}_{i}")).copied())
            .collect();
        if !values.is_empty() {
            matrices.insert(k.to_owned(), values);
        }
    }
    let pins = [0, 1]
        .into_iter()
        .flat_map(|end| e.nodes.iter().skip(end).step_by(2).cloned())
        .collect();
    Ok(crate::mtline::Line {
        name,
        pins,
        data: crate::mtline::physical(m, length, matrices, multiplier)?,
        origin,
    })
}
