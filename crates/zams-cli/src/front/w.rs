//! W has two unrelated grammars. Only a named RLGCMODEL assignment
//! selects a distributed line. The positional fourth field selects a CSW.
use super::*;
use crate::mtline;

pub(super) fn bind(
    data: &mut Expansion<'_>,
    args: &str,
    name: &str,
    line: &SpiceLine,
    frames: &[Frame<'_, '_>],
    key: DrawKey,
) -> Result<()> {
    let scope = frames.last().unwrap().scope;
    let fields = grouped_fields(args, true)?;
    let mut pins = Vec::new();
    let mut params = BTreeMap::new();
    let mut rest = fields.as_slice();
    while let Some((&field, tail)) = rest.split_first() {
        if let ["=", val, next @ ..] = tail {
            if params.insert(field.to_ascii_lowercase(), *val).is_some() {
                return Err(format!("duplicate W parameter {field}").into());
            }
            rest = next;
        } else {
            if let Some(group) = field.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                pins.extend(comma_fields(group)?);
            } else {
                pins.push(field);
            }
            rest = tail;
        }
    }
    let rlgc = params.remove("rlgcmodel");
    let model = match rlgc {
        Some(s) => s.trim_matches(['\'', '"']),
        None if (4..=5).contains(&pins.len()) && params.is_empty() => pins[3],
        None => {
            return Err(
                "expected W switch p n Vcontrol CSW [ON|OFF] or W line with RLGCMODEL=".into(),
            )
        }
    }
    .to_ascii_lowercase();
    let (index, decl) =
        Frame::declaration(frames, &model).ok_or_else(|| format!("unknown W model {model}"))?;
    let owner = &frames[index];
    let (kind, raw) = model_parts(split(&decl.text).1);
    let raw = raw
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or(raw);
    let model_key = data.seed.named(&owner.scope.name(&model));
    let model_value = |s: &str, k: &str| owner.scope.value(s, model_key.named(k));
    if rlgc.is_none() {
        if !kind.eq_ignore_ascii_case("csw") {
            return Err("positional W requires a current-controlled switch (.model CSW)".into());
        }
        let (mut ron, mut roff) = (1., None);
        let (mut threshold, mut hysteresis) = (0., 0.);
        let on = match pins.get(4) {
            Some(state) if state.eq_ignore_ascii_case("on") => true,
            Some(state) if !state.eq_ignore_ascii_case("off") => {
                return Err("expected W switch ON or OFF".into())
            }
            _ => false,
        };
        visit_model_params(raw, |k, expr| {
            let x = model_value(zams_solve::ModelToken::lex(&expr.join(" ")).text(), k)?;
            match k.to_ascii_lowercase().as_str() {
                "it" => threshold = x,
                "ih" => hysteresis = x,
                "ron" => ron = x,
                "roff" => roff = Some(x),
                _ => return Err(format!("unsupported CSW parameter {k}").into()),
            }
            Ok(())
        })?;
        data.extra.push((
            Extra::CurrentSwitch {
                name: scope.name(name),
                pins: [pins[0], pins[1]].map(|n| scope.node(n, &data.globals)),
                control: scope.control_branch(pins[2]),
                multiplier: scope.multiplier,
                ron,
                roff,
                threshold,
                hysteresis,
                on,
            },
            line.source.clone(),
        ));
        return Ok(());
    }
    if !kind.eq_ignore_ascii_case("w") {
        return Err("RLGCMODEL requires a .MODEL of type W MODELTYPE=RLGC".into());
    }
    let mut instance_value = |k: &str| -> Result<f64> {
        scope.value(
            params.remove(k).ok_or_else(|| format!("missing W {k}"))?,
            key.named(k),
        )
    };
    let m = mtline::dimension(instance_value("n")?)?;
    let length = instance_value("l")?;
    if !params.is_empty() || pins.len() != 2 * (m + 1) {
        return Err(format!(
            "expected {} W terminals and N, L, RLGCMODEL assignments",
            2 * (m + 1)
        )
        .into());
    }
    let mut fields = Defs::new();
    for (k, v) in ordered_assignments(&grouped_fields(raw, true)?)? {
        if fields.insert(k.clone(), v).is_some() {
            return Err(format!("duplicate W model parameter {k}").into());
        }
    }
    if !fields
        .remove("modeltype")
        .is_some_and(|s| s.eq_ignore_ascii_case("rlgc"))
    {
        return Err("W model requires MODELTYPE=RLGC".into());
    }
    let n = fields.remove("n").ok_or("missing W model N")?;
    if mtline::dimension(model_value(&n, "n")?)? != m {
        return Err("W instance and model N disagree".into());
    }
    let mut matrices = BTreeMap::new();
    for (k, v) in fields {
        let name = match k.as_str() {
            "lo" | "l0" => "l",
            "co" | "c0" => "c",
            "ro" | "r0" => "r",
            "go" | "g0" => "g",
            "rs" | "gd" => &k,
            _ => return Err(format!("unsupported W RLGC parameter {k}").into()),
        };
        let values = comma_fields(mtline::matrix_body(&v))?
            .iter()
            .enumerate()
            .map(|(i, s)| model_value(s, &format!("{name}{i}")))
            .collect::<Result<_>>()?;
        if matrices.insert(name.to_owned(), values).is_some() {
            return Err(format!("duplicate W matrix {name}").into());
        }
    }
    data.rf.lines.push(mtline::Line {
        name: scope.name(name),
        pins: pins.iter().map(|n| scope.node(n, &data.globals)).collect(),
        data: mtline::physical(m, length, matrices, scope.multiplier)?,
        origin: line.source.clone(),
    });
    Ok(())
}
