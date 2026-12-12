use super::Expr;

pub(crate) fn difference(a: Expr, b: Expr) -> Expr {
    Expr::Op("-".into(), Box::new(a), Box::new(b))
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
            if matches!(op.as_str(), "<" | ">" | "<=" | ">=" | "==" | "!=") {
                out.push(difference(*a.clone(), *b.clone()));
            }
            thresholds(a, out, rounding);
            thresholds(b, out, rounding);
        }
        Expr::Call(name, args) => {
            if matches!(name.as_str(), "min" | "max") {
                out.push(difference(args[0].clone(), args[1].clone()));
            } else if matches!(name.as_str(), "floor" | "ceil" | "int") {
                rounding.push(expr.clone());
            } else if name == "abs" || name == "if" {
                out.push(args[0].clone());
            }
            for arg in args {
                thresholds(arg, out, rounding);
            }
        }
        _ => (),
    }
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
