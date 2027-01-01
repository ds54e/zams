//! E/G TABLE transfer functions and their small-signal gains.
//! `Eamp out 0 TABLE {v(in,ref)} = (0,0) (1,2) (3,3) interp=pchip`
use crate::scaled::{scale, Scaled};
use crate::{cards::split, expr::Expr, front::table_fields, Result};
use std::fmt::Write;
use zams_solve::detmath;

#[derive(Clone, Copy)]
enum Input<'a> {
    Expression(&'a str),
    Nodes(&'a str, &'a str),
}

pub(crate) struct Card<'a> {
    input: Input<'a>,
    tail: &'a str,
}

fn after_table(text: &str) -> Option<&str> {
    let rest = text.get(5..)?;
    (text[..5].eq_ignore_ascii_case("table")
        && (rest.is_empty()
            || rest
                .starts_with(|c: char| c.is_whitespace() || matches!(c, '{' | '\'' | '=' | '('))))
    .then(|| rest.trim_start())
}

fn after_equals(s: &str) -> &str {
    s.strip_prefix('=').unwrap_or(s).trim_start()
}

impl<'a> Card<'a> {
    pub(crate) fn recognize(tail: &'a str) -> Option<Self> {
        if let Some(args) = after_table(tail).map(after_equals) {
            // Keep the original slices for pin rewriting and the reference deck.
            let end = if let Some(quoted) = args.strip_prefix('\'') {
                Some(quoted.find('\'').map_or(args.len(), |i| i + 2))
            } else if args.starts_with('{') {
                let mut depth = 0;
                Some(
                    args.char_indices()
                        .find_map(|(i, c)| {
                            match c {
                                '{' => depth += 1,
                                '}' => depth -= 1,
                                _ => (),
                            }
                            (depth == 0).then_some(i + 1)
                        })
                        .unwrap_or(args.len()),
                )
            } else {
                None
            };
            if let Some(end) = end {
                return Some(Self {
                    input: Input::Expression(&args[..end]),
                    tail: after_equals(args[end..].trim_start()),
                });
            }
        }
        let (p, rest) = split(tail);
        let (n, rest) = split(rest);
        let list = after_table(rest)?;
        // A scalar gain can itself be a parameter named "table".
        (!list.is_empty()).then(|| Self {
            input: Input::Nodes(p, n),
            tail: after_equals(list),
        })
    }

    pub(super) fn has_explicit_pins(&self) -> bool {
        matches!(self.input, Input::Nodes(..))
    }

    pub(crate) fn control_pins(&self) -> Vec<&'a str> {
        match self.input {
            Input::Nodes(p, n) => vec![p, n],
            Input::Expression(expr) => {
                // A single V probe has unambiguous sense pins. An arbitrary
                // behavioral expression only has the two output terminals.
                let expr = expr.trim_matches(['{', '}', '\'']).trim();
                let Some((v, nodes)) = expr.split_once('(') else {
                    return vec![];
                };
                let Some(nodes) = nodes.strip_suffix(')') else {
                    return vec![];
                };
                if !v.trim().eq_ignore_ascii_case("v") || nodes.contains(['(', ')']) {
                    return vec![];
                }
                nodes.split(',').map(str::trim).collect()
            }
        }
    }

    pub(super) fn expression(
        &self,
        current: bool,
        seed: Option<crate::front::DrawKey<'_>>,
        value: impl Fn(usize, &str) -> Result<f64>,
    ) -> Result<Expr> {
        let fields = table_fields(self.tail)?;
        let mut list = fields.as_slice();
        let mut mode = None;
        let mut multiplier = None;
        while let [rest @ .., name, "=", arg] = list {
            if name.eq_ignore_ascii_case("interp") && mode.is_none() {
                mode = Some(if arg.eq_ignore_ascii_case("pchip") {
                    true
                } else if arg.eq_ignore_ascii_case("linear") {
                    false
                } else {
                    return Err(format!("unknown interpolation {arg}").into());
                });
            } else if current && name.eq_ignore_ascii_case("m") && multiplier.is_none() {
                multiplier = Some(value(super::SOURCE_M_INDEX, arg)?);
            } else {
                return Err(format!("unexpected or duplicate option {name}").into());
            }
            list = rest;
        }
        // Some macromodels enclose the entire coordinate list in braces.
        let inner;
        if let [group] = list {
            if let Some(text) = group.strip_prefix('{').and_then(|s| s.strip_suffix('}')) {
                inner = table_fields(text)?;
                list = &inner;
            }
        }
        let mut points = Vec::new();
        let mut x = None;
        let mut groups = Vec::new();
        for &field in list {
            match field {
                "(" if x.is_none() => groups.push(points.len()),
                ")" if x.is_none() && groups.pop().is_some_and(|n| n < points.len()) => (),
                "(" | ")" => return Err("incomplete or unbalanced TABLE pair".into()),
                _ => {
                    let v = value(2 * points.len() + usize::from(x.is_some()), field)?;
                    if let Some(x) = x.take() {
                        points.push((x, v * multiplier.unwrap_or(1.)));
                    } else {
                        x = Some(v);
                    }
                }
            }
        }
        if points.is_empty() || x.is_some() || !groups.is_empty() {
            return Err("expected complete TABLE (x,y) pairs".into());
        }
        let (input, fraction) = match self.input {
            Input::Expression(s) => (Expr::parse_live_with_seed(s, false, seed)?, 0.1),
            // ngspice-47 uses a narrower smoothing band for the explicit
            // four-node E syntax. Its G parser only accepts TABLE {expr}.
            Input::Nodes(p, n) => (
                Expr::Voltage(p.into(), n.into()),
                if current { 0.1 } else { 0.001 },
            ),
        };
        let input = if points.len() == 1 {
            Expr::Number(0.)
        } else {
            input
        };
        let table = Table::new(points, mode.unwrap_or(false), fraction)?;
        Ok(Expr::Table(table.into(), Box::new(input)))
    }
}

#[derive(Debug, PartialEq)]
enum Shape {
    Linear { fraction: f64 },
    Pchip(Vec<Scaled>),
}

#[derive(Debug, PartialEq)]
pub struct Table {
    points: Vec<(f64, f64)>,
    secants: Vec<Scaled>,
    shape: Shape,
}

impl Table {
    pub(super) fn ordinates(&self) -> impl Iterator<Item = f64> + '_ {
        self.points.iter().map(|p| p.1)
    }

    fn corner_radius(&self, i: usize, fraction: f64) -> f64 {
        let center = self.points[i].0;
        let left = i
            .checked_sub(1)
            .map_or(f64::INFINITY, |j| center - self.points[j].0);
        let right = self
            .points
            .get(i + 1)
            .map_or(f64::INFINITY, |p| p.0 - center);
        fraction * left.min(right)
    }

    pub(crate) fn knots(&self) -> impl Iterator<Item = f64> + '_ {
        self.points.iter().enumerate().flat_map(|(i, &(x, _))| {
            let radius = match self.shape {
                Shape::Linear { fraction } => self.corner_radius(i, fraction),
                Shape::Pchip(_) => 0.,
            };
            let edges = (radius > 0. && radius.is_finite()).then_some([x - radius, x + radius]);
            std::iter::once(x).chain(edges.into_iter().flatten().filter(|v| v.is_finite()))
        })
    }

    // Both shapes stay within the neighboring ordinates. The linear shape
    // rounds each corner using the adjoining secants, including at the clamps.
    pub(crate) fn bounds(&self, lo: f64, hi: f64) -> (f64, f64) {
        if lo == hi {
            let y = self.eval(lo).0;
            return (y, y);
        }
        let start = self.points.partition_point(|p| p.0 < lo).saturating_sub(2);
        let end = (self.points.partition_point(|p| p.0 <= hi) + 2).min(self.points.len());
        self.points[start..end]
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                (a.min(p.1), b.max(p.1))
            })
    }

    pub(crate) fn reference(&self, name: &str, args: &str) -> Result<String> {
        if matches!(self.shape, Shape::Pchip(_)) {
            return Err("ngspice TABLE verification requires linear interpolation".into());
        }
        let (p, rest) = split(args);
        let (n, tail) = split(rest);
        let card = Card::recognize(tail).ok_or("missing TABLE control")?;
        let mut text = match card.input {
            Input::Expression(s) => format!("{name} {p} {n} TABLE {s} ="),
            Input::Nodes(a, b) if name.starts_with('g') => {
                format!("{name} {p} {n} TABLE {{v({a},{b})}} =")
            }
            Input::Nodes(a, b) => format!("{name} {p} {n} {a} {b} TABLE ="),
        };
        for (x, y) in &self.points {
            write!(text, " ({x:e},{y:e})")?;
        }
        Ok(text)
    }

    fn new(points: Vec<(f64, f64)>, pchip: bool, fraction: f64) -> Result<Self> {
        let mut secants = Vec::new();
        for (i, w) in points.windows(2).enumerate() {
            // An interior repeated abscissa in ngspice is a right-continuous
            // jump. No interpolation or smoothing crosses that interval.
            if !pchip && w[1].0 == w[0].0 && i > 0 && i + 2 < points.len() {
                secants.push(Scaled::default());
                continue;
            }
            let h = w[1].0 - w[0].0;
            if h <= 0. {
                return Err("TABLE x coordinates must be strictly increasing".into());
            }
            let slope = Scaled::new(w[1].1 - w[0].1).div(Scaled::new(h));
            if !h.is_finite() || !slope.value().is_finite() {
                return Err("non-finite TABLE interval or slope".into());
            }
            secants.push(slope);
        }
        if !points.iter().all(|(x, y)| x.is_finite() && y.is_finite()) {
            return Err("non-finite TABLE point".into());
        }
        let shape = if pchip {
            Shape::Pchip(tangents(&secants))
        } else {
            Shape::Linear { fraction }
        };
        Ok(Self {
            points,
            secants,
            shape,
        })
    }

    pub(crate) fn eval(&self, x: f64) -> (f64, f64) {
        let last = self.points.len() - 1;
        if last == 0 {
            return (self.points[0].1, 0.);
        }
        if x.is_nan() {
            return (f64::NAN, f64::NAN);
        }
        let upper = self.points.partition_point(|p| p.0 <= x);
        let lo = upper.saturating_sub(1);
        let hi = upper.min(last);
        match &self.shape {
            Shape::Linear { fraction } => {
                // ngspice-47 uses the XSPICE PWL model with limit=true. Its
                // quadratic corners extend into the constant endpoint regions.
                let i = if x - self.points[lo].0 < self.points[hi].0 - x {
                    lo
                } else {
                    hi
                };
                let (center, y) = self.points[i];
                let left = i.checked_sub(1);
                let right = (i < last).then_some(i);
                let radius = self.corner_radius(i, *fraction);
                let dx = x - center;
                let a = left.map_or(0., |j| self.secants[j].value());
                let b = right.map_or(0., |j| self.secants[j].value());
                if dx.abs() < radius {
                    let t = (1. + dx / radius) * 0.5;
                    let gain = (1. - t) * a + t * b;
                    (
                        y + (radius * t * t) * b - (radius * (1. - t) * (1. - t)) * a,
                        gain,
                    )
                } else {
                    let slope = if dx < 0. { a } else { b };
                    (if slope == 0. { y } else { y + dx * slope }, slope)
                }
            }
            Shape::Pchip(m) => {
                let (x0, y0) = self.points[lo];
                let (x1, y1) = self.points[hi];
                if lo == hi {
                    return (y0, 0.);
                }
                let sec = self.secants[lo];
                if sec.mantissa == 0. {
                    return (y0, 0.);
                }
                // Evaluate relative to the nearer endpoint to retain accuracy
                // in both the ordinate and the derivative near a knot.
                let h = x1 - x0;
                let (dx, y, a, b, width) = if x - x0 <= x1 - x {
                    (x - x0, y0, m[lo], m[hi], h)
                } else {
                    (x - x1, y1, m[hi], m[lo], -h)
                };
                let t = dx / width;
                let u = 1. - t;
                // Work in the secant's binary units. Even a slope too small
                // to report as a gain can span a representable ordinate.
                let exponent = sec.exponent;
                let sec = sec.mantissa;
                let a = a.relative_to(exponent);
                let b = b.relative_to(exponent);
                let gain = u * (1. - 3. * t) * a + 6. * t * u * sec + t * (3. * t - 2.) * b;
                let slope =
                    Scaled::from_parts(u * u * a + t * (3. - 2. * t) * sec - t * u * b, exponent);
                let value = y + Scaled::new(dx).mul(slope).value();
                (value.clamp(y0.min(y1), y0.max(y1)), scale(gain, exponent))
            }
        }
    }
}

// Fritsch-Carlson: average adjacent secants, then project each pair of
// normalized tangents into the radius-three disk. Subsequent reductions
// preserve monotonicity on earlier intervals. Zero endpoint tangents give
// a C1 join to the constant extensions.
fn tangents(secants: &[Scaled]) -> Vec<Scaled> {
    let mut m = vec![Scaled::default(); secants.len() + 1];
    for (i, pair) in secants.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        if a.mantissa * b.mantissa > 0. {
            let exponent = Scaled::common_exponent(pair);
            m[i + 1] = Scaled::from_parts(
                0.5 * (a.relative_to(exponent) + b.relative_to(exponent)),
                exponent,
            );
        }
    }
    for (i, sec) in secants.iter().enumerate() {
        let pair = &mut m[i..=i + 1];
        let exponent = Scaled::common_exponent(pair);
        let a = pair[0].relative_to(exponent);
        let b = pair[1].relative_to(exponent);
        let norm = detmath::hypot(a, b);
        if norm > 3. * sec.relative_to(exponent).abs() {
            let factor =
                Scaled::from_parts(3. * sec.mantissa.abs() / norm, sec.exponent - exponent);
            for tangent in pair {
                *tangent = tangent.mul(factor);
            }
        }
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_guards_share_the_input_and_keep_every_corner() {
        use crate::expr::knots::SlopeGuards;

        let points = (0..4000)
            .map(|i| (f64::from(i), f64::from(i % 2)))
            .collect();
        let table = Table::new(points, false, 0.1).unwrap();
        let expr = Expr::Table(table.into(), Box::new(Expr::Input(0)));
        let mut guards = SlopeGuards::new(&expr);
        assert_eq!(guards.inputs().count(), 1);
        let bits: Vec<_> = guards.predicates().collect();
        assert_eq!(bits.len(), 14); // 12,000 distinct centers and edges
        let code = |x, rate| {
            bits.iter()
                .fold(0, |n, test| 2 * n + usize::from(test(0., &[x], &[rate])))
        };
        for i in 0..4000 {
            let x = f64::from(i);
            for edge in [x - 0.1, x, x + 0.1] {
                assert_ne!(code(edge, -1.), code(edge, 1.));
                assert_eq!(code(edge, -1.), code(edge.next_down(), 1.));
                assert_eq!(code(edge, 1.), code(edge.next_up(), -1.));
            }
        }
    }

    #[test]
    fn issue_1445_ddt_table_divisor_uses_the_smallest_nonzero_magnitude() {
        let table = Table::new(vec![(0., 0.), (1., -1e-9), (2., 2.)], false, 0.).unwrap();
        let law = Expr::Table(table.into(), Box::new(Expr::Input(0)));
        assert_eq!(crate::devices::constant_scale(&law, false), 2.);
        assert_eq!(crate::devices::constant_scale(&law, true), 1e-9);
    }

    #[test]
    fn pchip_exact_cubic_and_chain_rule() {
        // Secants 1 and 2 give shared tangent 1.5. On [0,1] the
        // interpolant is (3x² - x³)/2, including at the flat left clamp.
        let mut expr = Card::recognize("TABLE {2*v(in)} = ((0,0)(1,1)(2,3)) interp=PCHIP")
            .unwrap()
            .expression(false, None, |_, s| crate::expr::scalar(s))
            .unwrap();
        expr.bind(&mut |_| Ok(Expr::Input(0))).unwrap();
        for i in 0..=128 {
            let x = i as f64 / 128.;
            assert_eq!(
                expr.eval(&[x / 2.], 0., 0),
                (x * x * (3. - x) / 2., 3. * x * (2. - x))
            );
        }
    }

    #[test]
    fn pchip_is_monotone_on_every_interval_and_c1_through_clamps() {
        // Exercise the radius-three limiter, sign changes, a plateau, and
        // unequal spacings. Binary spacings allow exact probes at every knot.
        let points = vec![
            (-4., -30.),
            (-3., 0.),
            (-1., 1.),
            (1., 33.),
            (2., 33.),
            (4., 5.),
            (5., 6.),
        ];
        let table = Table::new(points.clone(), true, 0.1).unwrap();
        let Shape::Pchip(m) = &table.shape else {
            unreachable!()
        };
        for (i, &(x, y)) in points.iter().enumerate() {
            let (v, d) = table.eval(x);
            assert_eq!((v, d), (y, m[i].value()));
            for other in [x.next_down(), x.next_up()] {
                assert!((table.eval(other).1 - d).abs() < 1e-10);
            }
        }
        assert_eq!(table.eval(-100.), (-30., 0.));
        assert_eq!(table.eval(100.), (6., 0.));
        for (i, pair) in points.windows(2).enumerate() {
            let [(x0, y0), (x1, y1)] = [pair[0], pair[1]];
            let sec = table.secants[i].value();
            if sec != 0. {
                // Fritsch-Carlson sufficient condition on the whole cubic.
                let (a, b) = (m[i].value() / sec, m[i + 1].value() / sec);
                assert!(a >= 0. && b >= 0. && detmath::hypot(a, b) <= 3. + 2. * f64::EPSILON);
            } else {
                assert_eq!((m[i].value(), m[i + 1].value()), (0., 0.));
            }
            let mut previous = y0;
            for j in 0..=1024 {
                let (v, d) = table.eval(x0 + (x1 - x0) * (j as f64 / 1024.));
                assert!((y0.min(y1)..=y0.max(y1)).contains(&v));
                assert!((v - previous) * sec >= 0. && d * sec >= 0.);
                previous = v;
            }
        }
    }

    #[test]
    fn pchip_retains_ordinate_and_shared_tangent_with_underflowing_secants() {
        let (width, height) = (2_f64.powi(800), 2_f64.powi(-300));
        for sign in [-1., 1.] {
            for points in [
                vec![(0., 0.), (1., sign)],
                vec![(0., 0.), (1., sign), (2., 3. * sign)],
            ] {
                let ordinary = Table::new(points.clone(), true, 0.).unwrap();
                let scaled = Table::new(
                    points
                        .iter()
                        .map(|(x, y)| (x * width, y * height))
                        .collect(),
                    true,
                    0.,
                )
                .unwrap();
                for x in [0.25, 0.5, 0.75, 1., 1.5, 2.] {
                    let (value, gain) = scaled.eval(x * width);
                    assert_eq!((value / height, gain), (ordinary.eval(x).0, 0.));
                }
            }
        }
    }

    #[test]
    fn invalid_tables_fail_before_stamping() {
        for list in [
            "",
            "(1,2) 3",
            "(1,2,3) (4)",
            "(1,2",
            "(0,0))",
            "()",
            "(2,2) (1,3)",
            "(1,2) (1,3) interp=pchip",
            "(1,2) interp=spline",
            "(1,2) interp=pchip interp=linear",
            "(0,1) (1,bad)",
        ] {
            assert!(
                Card::recognize(&format!("TABLE {{v(x)}} {list}"))
                    .unwrap()
                    .expression(false, None, |_, s| crate::expr::scalar(s))
                    .is_err(),
                "{list}"
            );
        }
    }
}
