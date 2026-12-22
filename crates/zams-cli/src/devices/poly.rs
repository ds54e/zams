use crate::{expr::Expr, front::comma_fields, Result};

/// Leave ordinary E/G cards (including a control node named "poly") alone.
pub(crate) fn arguments(tail: &str) -> Option<&str> {
    tail.get(..4)
        .filter(|prefix| prefix.eq_ignore_ascii_case("poly"))?;
    tail[4..].trim_start().strip_prefix('(')
}

pub(crate) struct Card<'a, T> {
    pub controls: Vec<T>,
    coefficients: Vec<&'a str>,
}

pub(crate) fn parse(args: &str) -> Result<Card<'_, [&str; 2]>> {
    parse_controls(args, |fields| {
        let first = fields.next().ok_or("missing control node pair")?;
        let (p, m) = if let Some(pair) = first.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
            let mut pair = pair
                .split(|c: char| c == ',' || c.is_whitespace())
                .filter(|s| !s.is_empty());
            match (pair.next(), pair.next(), pair.next()) {
                (Some(p), Some(m), None) => (p, m),
                _ => return Err("expected two nodes in control pair".into()),
            }
        } else {
            (first, fields.next().ok_or("missing negative control node")?)
        };
        Ok([p, m])
    })
}

fn parse_controls<'a, T>(
    args: &'a str,
    read: impl Fn(&mut std::vec::IntoIter<&'a str>) -> Result<T>,
) -> Result<Card<'a, T>> {
    let (dimension, tail) = args.split_once(')').ok_or("missing ) after dimension")?;
    let n = dimension
        .trim()
        .parse::<usize>()
        .ok()
        .filter(|&n| n > 0)
        .ok_or("expected a positive integer dimension")?;
    let mut fields = comma_fields(tail)?.into_iter();
    let mut controls = Vec::new();
    for _ in 0..n {
        controls.push(read(&mut fields)?);
    }
    let coefficients = match fields.as_slice() {
        [list] if list.starts_with('(') && list.ends_with(')') => {
            comma_fields(&list[1..list.len() - 1])?
        }
        _ => fields.collect(),
    };
    // ngspice-47's spice2poly model requires at least P0 and P1.
    if coefficients.len() < 2 {
        return Err("expected at least two polynomial coefficients (P0 and P1)".into());
    }
    Ok(Card {
        controls,
        coefficients,
    })
}

pub(super) fn expression(
    args: &str,
    node: impl Fn(&str) -> String,
    value: impl Fn(usize, &str) -> Result<f64>,
) -> Result<Expr> {
    build(
        parse(args)?,
        |[p, n]| Expr::Voltage(node(p), node(n)),
        value,
    )
}
pub(super) fn current_expression(
    args: &str,
    branch: impl Fn(&str) -> String,
    value: impl Fn(usize, &str) -> Result<f64>,
) -> Result<Expr> {
    build(
        parse_controls(args, |fields| {
            fields
                .next()
                .ok_or_else(|| "missing controlling branch".into())
        })?,
        |name| Expr::Current(branch(name)),
        value,
    )
}
fn build<T>(
    card: Card<'_, T>,
    control: impl Fn(T) -> Expr,
    value: impl Fn(usize, &str) -> Result<f64>,
) -> Result<Expr> {
    let controls: Vec<_> = card.controls.into_iter().map(control).collect();
    let mut powers = vec![0; controls.len()];
    let mut terms = Vec::new();
    for (index, field) in card.coefficients.into_iter().enumerate() {
        let coefficient = value(index, field)?;
        if coefficient != 0. {
            let mut term = Expr::Number(coefficient);
            for (x, &power) in controls.iter().zip(&powers) {
                let factor = match power {
                    0 => continue,
                    1 => x.clone(),
                    _ => op("^", x.clone(), Expr::Number(power as f64)),
                };
                term = op("*", term, factor);
            }
            terms.push(term);
        }
        next_powers(&mut powers);
    }
    let count = terms.len();
    Ok(sum(&mut terms.into_iter(), count))
}

fn op(symbol: &str, a: Expr, b: Expr) -> Expr {
    Expr::Op(symbol.into(), Box::new(a), Box::new(b))
}

// Within a total degree, order products by control index: xx, xy, xz, yy, yz, zz.
fn next_powers(powers: &mut [usize]) {
    let (last, prefix) = powers.split_last_mut().unwrap();
    let trailing = std::mem::take(last);
    if let Some(i) = prefix.iter().rposition(|&p| p != 0) {
        powers[i] -= 1;
        powers[i + 1] = trailing + 1;
    } else {
        powers[0] = trailing + 1;
    }
}

// Keep binding and evaluating long coefficient lists logarithmic in stack depth.
fn sum(terms: &mut impl Iterator<Item = Expr>, n: usize) -> Expr {
    match n {
        0 => Expr::Number(0.),
        1 => terms.next().unwrap(),
        _ => op("+", sum(terms, n / 2), sum(terms, n - n / 2)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn graded_order_in_three_controls_and_exact_jacobian() {
        // 2xy + 3yz + 4x²z, with the final degree intentionally incomplete.
        let mut expr = expression(
            "3) x 0 y 0 z 0 0 0 0 0 0 2 0 0 3 0 0 0 4",
            str::to_owned,
            |_, field| crate::expr::scalar(field),
        )
        .unwrap();
        expr.bind(&mut |e| match e {
            Expr::Voltage(p, n) if n == "0" => Ok(Expr::Input(
                ["x", "y", "z"].iter().position(|&s| s == p).unwrap(),
            )),
            _ => panic!("unexpected control {e:?}"),
        })
        .unwrap();
        for (i, d) in [-34., -2., 13.].into_iter().enumerate() {
            assert_eq!(expr.eval(&[2., -1., -2.], 0., i), (-30., d));
        }
    }

    #[test]
    fn malformed_dimensions_pairs_and_coefficients_fail() {
        for args in [
            "0) x 0 2",
            "2.5) x 0 2",
            "1",
            "1) x",
            "2) (a b c) (c d) 1",
            "1) x 0",
            "1) x 0 7",
            "1) x 0 0 bad",
        ] {
            assert!(
                expression(args, str::to_owned, |_, field| crate::expr::scalar(field)).is_err(),
                "{args}"
            );
        }
    }
}
