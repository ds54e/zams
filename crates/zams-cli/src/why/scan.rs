//! Enclose candidate guard zeros, then compare the two one-sided limits of
//! the complete law. A guard alone cannot establish a discontinuity.
use crate::{
    expr::{is_comparison, Bounds, Expr},
    inventory::Law,
};
pub struct Break {
    pub control: String,
    pub threshold: f64,
    pub at_bias: bool,
    pub left: f64,
    pub right: f64,
    pub kind: &'static str,
}

fn boundaries(e: &Expr, out: &mut Vec<Expr>) {
    match e {
        Expr::Op(op, a, b) => {
            if is_comparison(op) && !e.is_continuous_expr() {
                out.push(Expr::Op("-".into(), a.clone(), b.clone()));
            }
            if op == "/" || op == "%" {
                out.push(*b.clone());
            }
            if matches!(op.as_str(), "^" | "**") {
                out.push(*a.clone());
            }
            boundaries(a, out);
            boundaries(b, out)
        }
        Expr::Call(name, args) => {
            if let Some(a) = args.first() {
                match name.as_str() {
                    "log" | "ln" | "log10" | "sqrt" | "abs" | "sgn" | "sign" | "u" => {
                        out.push(a.clone())
                    }
                    "if" if !matches!(a,Expr::Op(op,..) if is_comparison(op)) => {
                        out.push(a.clone())
                    }
                    "min" | "max" if args.len() == 2 => out.push(Expr::Op(
                        "-".into(),
                        Box::new(a.clone()),
                        Box::new(args[1].clone()),
                    )),
                    _ => (),
                }
            }
            for a in args {
                boundaries(a, out);
            }
        }
        Expr::Neg(a) | Expr::Table(_, a) => boundaries(a, out),
        _ => (),
    }
}
pub fn scan(law: &Law, t: f64, stop: f64) -> Vec<Break> {
    let mut guards = vec![];
    boundaries(&law.expr, &mut guards);
    let mut result = vec![];
    for (i, name) in law
        .controls
        .iter()
        .chain(std::iter::once(&"time".to_string()))
        .enumerate()
    {
        let time = i == law.bias.len();
        let center = if time { t } else { law.bias[i] };
        let radius = if time {
            stop.max(t).max(1e-15)
        } else {
            (center.abs() + 1.) * 16.
        };
        let eval = |e: &Expr, v: f64| {
            let mut bias = law.bias.clone();
            if !time {
                bias[i] = v;
            }
            e.eval_path(&bias, if time { v } else { t }, f64::from(time), &|j| {
                f64::from(i == j)
            })
        };
        for g in &guards {
            let mut ranges = vec![(center - radius, center + radius, 0)];
            let mut budget = 512;
            while let Some((lo, hi, depth)) = ranges.pop() {
                if budget == 0 {
                    break;
                }
                budget -= 1;
                let span = Bounds::new(lo, hi);
                let enclosure = g.bounds(
                    &|j| {
                        if j == i {
                            span
                        } else {
                            Bounds::point(law.bias[j])
                        }
                    },
                    if time { span } else { Bounds::point(t) },
                );
                if enclosure.is_some_and(|b| b.lo > 0. || b.hi < 0. || b.lo == b.hi) {
                    continue;
                }
                let mid = lo + (hi - lo) * 0.5;
                let (y, d) = eval(g, mid);
                let threshold = if y == 0. && d != 0. { mid } else { mid - y / d };
                let tolerance = radius * 1e-13;
                if depth < 50
                    && (depth < 5
                        || !(lo..=hi).contains(&threshold)
                        || eval(g, threshold).0.abs() > tolerance * d.abs())
                {
                    ranges.push((mid, hi, depth + 1));
                    ranges.push((lo, mid, depth + 1));
                    continue;
                }
                let v = if (lo..=hi).contains(&threshold) {
                    threshold
                } else {
                    mid
                };
                if (time && (v < 0. || v > radius))
                    || result
                        .iter()
                        .any(|b: &Break| b.control == *name && (b.threshold - v).abs() <= tolerance)
                {
                    continue;
                }
                let h = radius * 1e-9;
                let (a, da) = eval(&law.expr, v - h);
                let (b, db) = eval(&law.expr, v + h);
                let left = a + h * da;
                let right = b - h * db;
                let jump = (left - right).abs();
                let scale = a.abs().max(b.abs()).max(1e-15);
                // Extrapolation cancels linear slope, but curved arms can
                // still leave a gap. At h/4 even sqrt(h) halves that gap.
                // Allow for rounding when v +/- h is close to the guard.
                let fine = h * 0.25;
                let (a1, da1) = eval(&law.expr, v - fine);
                let (b1, db1) = eval(&law.expr, v + fine);
                let fine_jump = ((a1 + fine * da1) - (b1 - fine * db1)).abs();
                // For a fractional power below 1/2 the gap shrinks slowly.
                // A pure power scales both the raw and extrapolated gaps
                // by the same factor. An additive offset persists instead.
                let persists = || {
                    if fine_jump <= 0.51 * jump {
                        return false;
                    }
                    let ratio = fine_jump / jump;
                    ratio >= 1. - 1e-6 || ((b1 - a1) - ratio * (b - a)).abs() > scale * 1e-6
                };
                let diverges = |val: f64, near: f64| val.abs() > 0. && near.abs() > 2. * val.abs();
                let kind = if ![a, b, a1, b1].iter().all(|v| v.is_finite()) {
                    "domain_error"
                } else if diverges(a, a1) || diverges(b, b1) {
                    "pole"
                } else if jump > scale * 1e-6 + 1e-15 && persists() {
                    "jump"
                } else if (da - db).abs() > 1e-6 * da.abs().max(db.abs()) {
                    "slope_break"
                } else {
                    continue;
                };
                let (left, right) = if matches!(kind, "pole" | "domain_error") {
                    (a, b)
                } else {
                    (left, right)
                };
                result.push(Break {
                    control: name.clone(),
                    threshold: v,
                    at_bias: (center - v).abs() <= h,
                    left,
                    right,
                    kind,
                });
            }
        }
    }
    result
}
