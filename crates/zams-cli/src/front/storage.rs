//! LTspice constitutive laws. X is the voltage across a capacitor or
//! the current through an inductor, in the element's terminal order.
use super::*;
use crate::devices::BehaviorKind;

pub(super) fn law(
    cmd: &str,
    args: &str,
    scope: &Scope,
    globals: &BTreeSet<String>,
    seed: DrawKey,
) -> Result<Option<Extra>> {
    let charge = cmd.starts_with('c');
    let key = if charge { "q" } else { "flux" };
    let (p, n, tail) = crate::cards::positional_pair(args);
    if !tail
        .split_once('=')
        .is_some_and(|(lhs, _)| lhs.trim().eq_ignore_ascii_case(key))
    {
        return Ok(None);
    }
    let (law, m) = crate::cards::take_scalar_option(tail, "m")?;
    let (_, rhs) = law.split_once('=').ok_or("missing storage law")?;
    let mut expr = Expr::parse(&functions::live_powers(rhs)?)?;
    let name = scope.name(cmd);
    let (p, n) = (scope.node(p, globals), scope.node(n, globals));
    expr.bind(&mut |input| {
        Ok(match input {
            Expr::Name(k) if k.eq_ignore_ascii_case("x") => {
                if charge {
                    Expr::Voltage(p.clone(), n.clone())
                } else {
                    Expr::Current(name.clone())
                }
            }
            Expr::Name(k) => Expr::Number(scope.value(k, seed)?),
            _ => scope.behavior_probe(input, globals),
        })
    })?;
    let mut extra = Extra::Behavior {
        name,
        p,
        n,
        expr,
        kind: if charge {
            BehaviorKind::Charge
        } else {
            BehaviorKind::Flux
        },
        td: None,
    };
    let copies = m
        .map(|v| scope.value(v, seed.named("m")))
        .transpose()?
        .unwrap_or(1.)
        * scope.multiplier;
    if !copies.is_finite() || copies <= 0. {
        return Err("storage multiplier must be finite and positive".into());
    }
    if copies != 1. {
        extra.apply_multiplicity(copies)?;
    }
    Ok(Some(extra))
}
