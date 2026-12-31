//! Behavioral C/L coefficients and LTspice charge and flux laws.
use super::*;
use crate::devices::BehaviorKind;
use crate::expr::Integral;

fn product(a: Expr, b: Expr) -> Expr {
    Expr::Op("*".into(), Box::new(a), Box::new(b))
}

// Recognize a single state structurally, including reversed probes and
// v(p)-v(n). A third control or time anywhere, even in a conditional arm,
// would introduce an unwanted derivative if we integrated the coefficient.
fn substitute(expr: &mut Expr, state: &Expr, x: &Expr) -> bool {
    if expr == state {
        *expr = x.clone();
        return true;
    }
    match expr {
        Expr::Number(_) => true,
        Expr::Voltage(a, b) if matches!(state, Expr::Voltage(p, n) if a == n && b == p) => {
            *expr = Expr::Neg(Box::new(x.clone()));
            true
        }
        Expr::Neg(a) | Expr::Table(_, a) | Expr::Pwl(_, a) => substitute(a, state, x),
        Expr::Op(op, a, b) => {
            if let ("-", Expr::Voltage(p, r), Expr::Voltage(n, s)) = (op.as_str(), &**a, &**b) {
                if r == s {
                    *expr = Expr::Voltage(p.clone(), n.clone());
                    return substitute(expr, state, x);
                }
            }
            substitute(a, state, x) && substitute(b, state, x)
        }
        Expr::Call(_, args) => args.iter_mut().all(|arg| substitute(arg, state, x)),
        _ => false,
    }
}

fn primitive(expr: &Expr, state: &Expr, name: &str) -> Result<Option<Expr>> {
    let mut coefficient = expr.clone();
    coefficient.compile_pwl();
    if !substitute(&mut coefficient, state, &Expr::Input(0)) {
        return Ok(None);
    }
    if !coefficient.value(&[0.], 0.).is_finite() {
        return Err(format!("{name}: non-finite storage coefficient at zero").into());
    }
    // The midpoint rule is exact for an affine coefficient. Keep this
    // common case as an ordinary expression, including its AC derivatives.
    if crate::devices::affine_law(&coefficient) {
        let midpoint = product(Expr::Number(0.5), state.clone());
        substitute(&mut coefficient, &Expr::Input(0), &midpoint);
        return Ok(Some(product(coefficient, state.clone())));
    }
    Ok(Some(Expr::Integral(
        Integral::new(coefficient).into(),
        Box::new(state.clone()),
    )))
}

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

    let mut stored = charge_or_flux;
    if !stored {
        let terminal = state(1.);
        if let Some(integral) = primitive(&expr, &terminal, &name)? {
            expr = integral;
            stored = true;
        } else {
            expr = product(expr, Expr::Call("ddt".into(), vec![terminal]));
        }
    }
    let kind = match (winding, stored) {
        (false, false) => BehaviorKind::Current,
        (false, true) => BehaviorKind::Charge,
        (true, false) => BehaviorKind::Inductance,
        (true, true) => BehaviorKind::Flux,
    };
    // A differential L is integrated over total current. The coefficient
    // reads per-copy current and dI per winding is dI_total / m.
    let scale = match (winding, charge_or_flux) {
        (false, _) => factor * m,
        (true, false) => factor / m,
        (true, true) => factor,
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

#[test]
fn issue_1406_sloped_baseline_keeps_a_narrow_peak() -> Result<()> {
    let state = Expr::parse_live("v(a)", false)?;
    // Both peaks fall between quadrature nodes, on opposite sides of the
    // panel midpoint. Beyond 4.25 V the Gaussian tails are negligible.
    for center in [4.152, 4.098] {
        for height in [0.9, 0.05] {
            let law = format!("1p*(1+v(a)+{height}*exp(-((v(a)-{center})/0.0045)^2))");
            let mut q = primitive(&Expr::parse_live(&law, false)?, &state, "c1")?.unwrap();
            q.bind(&mut |_| Ok(Expr::Input(0)))?;
            let area = height * 0.0045 * std::f64::consts::PI.sqrt();
            for v in [4.25, 4.5, 5.] {
                let charge_pc = 1e12 * q.value(&[v], 0.);
                assert!(
                    (charge_pc - v - 0.5 * v * v - area).abs() < 1e-12,
                    "{law} at {v}: {charge_pc}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn issue_1406_nonlinear_pwl_knots_have_a_separate_budget() -> Result<()> {
    // Forty triangles of half-width 1 and height 1 on a unit baseline.
    let knots = (0..=80)
        .map(|k| format!(",{k},{}", 1 + k % 2))
        .collect::<String>();
    let c = Expr::parse_live(&format!("pwl(abs(v(a,b)){knots})"), false)?;
    let mut q = primitive(&c, &Expr::parse_live("v(a,b)", false)?, "c1")?.unwrap();
    q.bind(&mut |_| Ok(Expr::Input(0)))?;
    for v in [-80., 80.] {
        let charge = q.value(&[v], 0.);
        assert!((charge - 1.5 * v).abs() < 1e-12, "{v}: {charge}");
    }
    Ok(())
}

#[test]
fn integral_splits_table_corners_and_reversed_differential_probes() -> Result<()> {
    // Both interpolants are symmetric about the peak. With equal spacing,
    // the corner corrections cancel and the area above baseline is 0.01.
    for shape in ["linear", "pchip"] {
        let card = format!("out 0 TABLE {{v(b)-v(a)}} = (0.28,1) (0.29,2) (0.30,1) interp={shape}");
        let Extra::Behavior { expr, .. } = Extra::parse(
            ("e1", "e1", &card, None),
            str::to_owned,
            str::to_owned,
            Expr::clone,
            crate::expr::scalar,
            |_, value| crate::expr::scalar(value),
            |_, _| (),
        )?
        else {
            unreachable!()
        };
        let state = Expr::Voltage("a".into(), "b".into());
        let mut law = primitive(&expr, &state, "c1")?.unwrap();
        law.bind(&mut |_| Ok(Expr::Input(0)))?;
        let (q, c) = law.eval(&[-2.5], 0., 0);
        assert!((q + 2.51).abs() < 1e-14, "{shape}: {q}");
        assert_eq!(c, 1.);
    }
    Ok(())
}
