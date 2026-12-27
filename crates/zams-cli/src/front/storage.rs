//! Behavioral C/L coefficients and LTspice charge and flux laws.
use super::*;
use crate::devices::BehaviorKind;

pub(super) fn law(
    cmd: &str,
    [p, n]: [String; 2],
    mut expr: Expr,
    charge_or_flux: bool,
    scope: &Scope,
    globals: &BTreeSet<String>,
    (m, factor): (f64, f64),
) -> Result<Extra> {
    let copies = m * scope.multiplier;
    if !copies.is_finite() || copies <= 0. {
        return Err("storage multiplier must be finite and positive".into());
    }
    let name = scope.name(cmd);
    let winding = cmd.starts_with('l');
    let state = |copies| {
        if winding {
            Expr::per_copy_current(name.clone(), copies)
        } else {
            Expr::Voltage(p.clone(), n.clone())
        }
    };
    // Element copies share the voltage and split only their own current.
    // Other branches carry the full current in this scope.
    expr.bind(&mut |input| {
        Ok(match input {
            Expr::Name(k) if charge_or_flux && k == "x" => state(m),
            Expr::Current(id) if winding && id == cmd => state(m),
            Expr::Name(k) => Expr::Number(lookup(&scope.env, k)?),
            _ => scope.behavior_probe(input, globals),
        })
    })?;

    // Q and flux are differentiated by the storage stamp. C and L multiply
    // the derivative of the terminal voltage or total branch current.
    let product = |a, b| Expr::Op("*".into(), Box::new(a), Box::new(b));
    if !charge_or_flux {
        expr = product(expr, Expr::Call("ddt".into(), vec![state(1.)]));
    }
    let (kind, scale) = match (winding, charge_or_flux) {
        (false, false) => (BehaviorKind::Current, factor * m),
        (false, true) => (BehaviorKind::Charge, factor * m),
        (true, false) => (BehaviorKind::Inductance, factor / m),
        (true, true) => (BehaviorKind::Flux, factor),
    };
    if scale != 1. {
        expr = product(Expr::Number(scale), expr);
    }
    let mut extra = Extra::Behavior {
        name,
        p,
        n,
        expr,
        kind,
        td: None,
    };
    if scope.multiplier != 1. {
        extra.apply_multiplicity(scope.multiplier)?;
    }
    Ok(extra)
}
