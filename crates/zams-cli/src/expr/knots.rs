use super::Expr;

pub(crate) fn difference(a: Expr, b: Expr) -> Expr {
    Expr::Op("-".into(), Box::new(a), Box::new(b))
}

// Compare the winning operands of each half, avoiding a quadratic list of pairs.
fn extrema(name: &str, args: &[Expr], out: &mut Vec<Expr>) -> Expr {
    if let [arg] = args {
        return arg.clone();
    }
    let (a, b) = args.split_at(args.len() / 2);
    let left = extrema(name, a, out);
    let right = extrema(name, b, out);
    out.push(difference(left.clone(), right.clone()));
    Expr::Call(name.into(), vec![left, right])
}

pub(crate) fn thresholds(expr: &Expr, out: &mut Vec<Expr>, rounding: &mut Vec<Expr>) {
    match expr {
        Expr::Neg(a) => thresholds(a, out, rounding),
        Expr::Table(table, a) => {
            out.extend(
                table
                    .knots()
                    .map(|v| difference(*a.clone(), Expr::Number(v))),
            );
            thresholds(a, out, rounding);
        }
        Expr::Op(op, a, b) => {
            if super::is_comparison(op) {
                out.push(difference(*a.clone(), *b.clone()));
            } else if op == "%" {
                let quotient = Expr::Op("/".into(), a.clone(), b.clone());
                rounding.push(Expr::Call("int".into(), vec![quotient]));
            }
            thresholds(a, out, rounding);
            thresholds(b, out, rounding);
        }
        Expr::Call(name, args) => {
            if matches!(name.as_str(), "min" | "max") {
                extrema(name, args, out);
            } else if name == "pwl" {
                for knot in args[1..].as_chunks::<2>().0 {
                    out.push(difference(args[0].clone(), knot[0].clone()));
                }
            } else if name == "limit" {
                for bound in &args[1..] {
                    out.push(difference(args[0].clone(), bound.clone()));
                }
            } else if super::core::is_rounding(name) {
                rounding.push(expr.clone());
            } else if matches!(
                name.as_str(),
                "abs" | "if" | "not" | "!" | "sgn" | "sign" | "u" | "uramp" | "atan2" | "pwrs"
            ) {
                out.push(args[0].clone());
            }
            for arg in args {
                thresholds(arg, out, rounding);
            }
        }
        _ => (),
    }
}

// Only a change of discrete level can impose an impulse on the load.
// Leave continuous branches, including steep ramps, under ordinary LTE.
pub(crate) fn discrete_levels(expr: &Expr) -> bool {
    match expr {
        Expr::Number(_) => true,
        Expr::Neg(x) | Expr::Table(_, x) => discrete_levels(x),
        Expr::Op(op, a, b) => {
            super::is_comparison(op)
                || matches!(op.as_str(), "&&" | "||")
                || (discrete_levels(a) && discrete_levels(b))
        }
        Expr::Call(name, args) if name == "if" => args[1..].iter().all(discrete_levels),
        Expr::Call(name, _) => matches!(name.as_str(), "u" | "sign" | "sgn" | "not" | "!"),
        _ => false,
    }
}

// A law whose only use of time is a set of threshold tests is exactly
// piecewise constant. Repeated PWL knots carry its two limits through the
// ordinary source jump machinery, even for pulses narrower than a step.
pub(crate) fn stepped_current(expr: &Expr) -> Option<Vec<(f64, f64)>> {
    fn collect(e: &Expr, times: &mut Vec<f64>) -> Option<()> {
        match e {
            Expr::Number(_) => (),
            Expr::Neg(x) | Expr::Table(_, x) => collect(x, times)?,
            Expr::Op(op, a, b)
                if matches!(op.as_str(), "<" | "<=" | ">" | ">=")
                    && (matches!(**a, Expr::Time) || matches!(**b, Expr::Time)) =>
            {
                let bound = if matches!(**a, Expr::Time) { b } else { a };
                let t = bound.constant_value().ok()?;
                if t <= 0. {
                    return None;
                }
                // Respect strict comparisons and either operand order.
                times.push(if e.value(&[], t) == e.value(&[], t.next_down()) {
                    t.next_up()
                } else {
                    t
                });
            }
            Expr::Op(_, a, b) => {
                collect(a, times)?;
                collect(b, times)?;
            }
            Expr::Call(name, args) if name != "ddt" => {
                for arg in args {
                    collect(arg, times)?;
                }
            }
            _ => return None,
        }
        Some(())
    }
    let mut times = Vec::new();
    collect(expr, &mut times)?;
    sort_unique(&mut times);
    let mut level = expr.value(&[], 0.);
    let mut points = vec![(0., level)];
    for t in times {
        let next = expr.value(&[], t);
        if !t.is_finite() || !next.is_finite() || !level.is_finite() {
            return None;
        }
        if next != level {
            points.extend([(t, level), (t, next)]);
            level = next;
        }
    }
    (points.len() > 1).then_some(points)
}

pub(crate) fn sort_unique(phases: &mut Vec<f64>) {
    phases.sort_by(f64::total_cmp);
    phases.dedup();
}

pub(crate) fn crossings(grid: &[f64], mut value: impl FnMut(f64) -> f64, phases: &mut Vec<f64>) {
    let mut left = value(grid[0]);
    for pair in grid.windows(2) {
        let (mut a, mut b) = (pair[0], pair[1]);
        let right = value(b);
        if left != 0. && right != 0. && left.is_sign_negative() != right.is_sign_negative() {
            for _ in 0..64 {
                let mid = 0.5 * (a + b);
                if mid == a || mid == b {
                    break;
                }
                let v = value(mid);
                if v == 0. {
                    a = mid;
                    b = mid;
                    break;
                }
                if v.is_sign_negative() == left.is_sign_negative() {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            phases.extend([a, 0.5 * (a + b), b]);
        }
        left = right;
    }
}

#[test]
fn piecewise_thresholds() -> crate::Result<()> {
    let expr = Expr::parse("limit(time,1,2)+min(3,8,time)+max(0,4,time)+time%5")?;
    let (mut guards, mut rounding) = (vec![], vec![]);
    thresholds(&expr, &mut guards, &mut rounding);
    for t in [1., 2., 3., 4.] {
        assert!(guards.iter().any(|g| g.value(&[], t) == 0.), "{t}");
    }
    assert_eq!(rounding[0].value(&[], 5.), 1.);
    Ok(())
}
