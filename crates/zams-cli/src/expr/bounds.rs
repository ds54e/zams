//! Value enclosures for bound behavioral laws. An unknown range forces the
//! caller to subdivide or report an unresolved interval.
use super::{core, detmath, Expr};

#[derive(Clone, Copy)]
pub(crate) struct Bounds {
    pub lo: f64,
    pub hi: f64,
}

impl Bounds {
    pub fn new(lo: f64, hi: f64) -> Self {
        if lo.is_nan() || hi.is_nan() {
            Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            }
        } else {
            Self { lo, hi }
        }
    }

    pub fn point(v: f64) -> Self {
        Self::new(v, v)
    }

    pub fn hull(a: f64, b: f64) -> Self {
        Self::point(a).union(Self::point(b))
    }

    pub fn union(self, b: Self) -> Self {
        Self::new(self.lo.min(b.lo), self.hi.max(b.hi))
    }

    pub fn add(self, b: Self) -> Self {
        Self::new(self.lo + b.lo, self.hi + b.hi)
    }

    pub fn mul(self, b: Self) -> Self {
        Self::hull(self.lo * b.lo, self.lo * b.hi).union(Self::hull(self.hi * b.lo, self.hi * b.hi))
    }

    fn abs(self) -> Self {
        Self::new(
            if self.zero() {
                0.
            } else {
                self.lo.abs().min(self.hi.abs())
            },
            self.lo.abs().max(self.hi.abs()),
        )
    }

    fn zero(self) -> bool {
        self.lo <= 0. && self.hi >= 0.
    }

    fn pow(self, power: f64) -> Option<Self> {
        if (self.lo < 0. && power.fract() != 0.) || (self.zero() && power < 0.) {
            return None;
        }
        let ends = Self::hull(detmath::pow(self.lo, power), detmath::pow(self.hi, power));
        Some(if self.zero() && power > 0. {
            ends.union(Self::point(0.))
        } else {
            ends
        })
    }

    fn bool(always: bool, possible: bool) -> Self {
        Self::new(f64::from(always), f64::from(possible))
    }

    pub fn trig(self, cosine: bool) -> Self {
        let f = if cosine { detmath::cos } else { detmath::sin };
        let endpoints = Self::hull(f(self.lo), f(self.hi));
        if self.lo == self.hi {
            return endpoints;
        }
        // Include each stationary value whose phase can occur in the interval.
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        let shift = if cosine { 0. } else { FRAC_PI_2 };
        let contains = |angle| {
            let a: f64 = (self.lo - angle) / TAU;
            let b: f64 = (self.hi - angle) / TAU;
            a.next_down().next_down().ceil() <= b.next_up().next_up().floor()
        };
        Self::new(
            if contains(shift + PI) {
                -1.
            } else {
                endpoints.lo
            },
            if contains(shift) { 1. } else { endpoints.hi },
        )
    }
}

impl Expr {
    // Bound df/ds along x(s) = from + s (to - from). Propagate the
    // direction through the expression so repeated inputs can cancel.
    // Guards and other discontinuities cannot be certified by their slopes.
    pub(crate) fn path_slope_bounds(
        &self,
        from: &[f64],
        to: &[f64],
        time: Bounds,
    ) -> Option<Bounds> {
        let value = |e: &Self| e.bounds(&|i| Bounds::hull(from[i], to[i]), time);
        let slope = |e: &Self| e.path_slope_bounds(from, to, time);
        let neg = |v: Bounds| Bounds::new(-v.hi, -v.lo);
        let d = match self {
            Self::Number(_) | Self::Time => Bounds::point(0.),
            Self::Input(i) => Bounds::point(to[*i] - from[*i]),
            Self::Neg(a) => neg(slope(a)?),
            Self::Op(op, a, b) => match op.as_str() {
                "+" => slope(a)?.add(slope(b)?),
                "-" => slope(a)?.add(neg(slope(b)?)),
                "*" => slope(a)?.mul(value(b)?).add(value(a)?.mul(slope(b)?)),
                "/" => slope(a)?
                    .add(neg(value(self)?.mul(slope(b)?)))
                    .mul(value(b)?.pow(-1.)?),
                "^" | "**" => {
                    let Self::Number(p) = **b else { return None };
                    Bounds::point(p).mul(value(a)?.pow(p - 1.)?).mul(slope(a)?)
                }
                _ => return None,
            },
            Self::Call(name, args) => {
                let a = &args[0];
                let factor = match name.as_str() {
                    "exp" => value(self)?,
                    "sin" => value(a)?.trig(true),
                    "cos" => neg(value(a)?.trig(false)),
                    _ => return None,
                };
                factor.mul(slope(a)?)
            }
            _ => return None,
        };
        (d.lo.is_finite() && d.hi.is_finite()).then_some(d)
    }

    pub(crate) fn bounds(&self, input: &impl Fn(usize) -> Bounds, time: Bounds) -> Option<Bounds> {
        self.bounds_with_guard::<false>(input, time, &|guard| guard.bounds(input, time))
    }

    pub(crate) fn envelope_bounds(
        &self,
        input: &impl Fn(usize) -> Bounds,
        time: Bounds,
    ) -> Option<Bounds> {
        self.bounds_with_guard::<true>(input, time, &|guard| guard.envelope_bounds(input, time))
    }

    // A derivative can fix the truth of nested guards on one side of a tie
    // while all arithmetic still uses point bounds at the unperturbed bias.
    pub(super) fn bounds_with_guard<const SPLIT_PWL: bool>(
        &self,
        input: &impl Fn(usize) -> Bounds,
        time: Bounds,
        guard: &impl Fn(&Expr) -> Option<Bounds>,
    ) -> Option<Bounds> {
        let eval = |e: &Expr| e.bounds_with_guard::<SPLIT_PWL>(input, time, guard);
        let b = match self {
            Self::Input(i) => input(*i),
            Self::Number(v) => Bounds::point(*v),
            Self::Time => time,
            Self::Neg(e) => {
                let a = eval(e)?;
                Bounds::new(-a.hi, -a.lo)
            }
            Self::Pwl(points, e) => {
                let a = eval(e)?;
                // Clock skips must stop at a knot even when both endpoint
                // values are flat. Other analyses need the full enclosure.
                if SPLIT_PWL && super::pwl_segment(points, a.lo) != super::pwl_segment(points, a.hi)
                {
                    return None;
                }
                let at = |u| super::pwl(points, (u, 0.)).0;
                let start = points.partition_point(|p| p.0 <= a.lo);
                let end = points.partition_point(|p| p.0 < a.hi);
                points[start..end.max(start)]
                    .iter()
                    .fold(Bounds::hull(at(a.lo), at(a.hi)), |range, &(_, y)| {
                        range.union(Bounds::point(y))
                    })
            }
            Self::Table(t, e) => {
                let a = eval(e)?;
                let (lo, hi) = t.bounds(a.lo, a.hi);
                Bounds::new(lo, hi)
            }
            Self::Op(op, x, y) => {
                let a = eval(x)?;
                if op == "&&" && a.lo == 0. && a.hi == 0. {
                    return Some(Bounds::point(0.));
                }
                if op == "||" && !a.zero() {
                    return Some(Bounds::point(1.));
                }
                let b = eval(y)?;
                match op.as_str() {
                    "%" if a.lo == a.hi && b.lo == b.hi => {
                        Bounds::point(core::binary(op)?(a.lo, b.lo))
                    }
                    "+" => a.add(b),
                    "-" => Bounds::new(a.lo - b.hi, a.hi - b.lo),
                    "*" => a.mul(b),
                    "/" if !b.zero() => Bounds::hull(a.lo / b.lo, a.hi / b.lo)
                        .union(Bounds::hull(a.lo / b.hi, a.hi / b.hi)),
                    "^" | "**" if b.lo == b.hi => a.pow(b.lo)?,
                    "^" | "**" if a.lo > 0. => {
                        Bounds::hull(detmath::pow(a.lo, b.lo), detmath::pow(a.lo, b.hi)).union(
                            Bounds::hull(detmath::pow(a.hi, b.lo), detmath::pow(a.hi, b.hi)),
                        )
                    }
                    "<" => Bounds::bool(a.hi < b.lo, a.lo < b.hi),
                    "<=" => Bounds::bool(a.hi <= b.lo, a.lo <= b.hi),
                    ">" => Bounds::bool(a.lo > b.hi, a.hi > b.lo),
                    ">=" => Bounds::bool(a.lo >= b.hi, a.hi >= b.lo),
                    "==" | "!=" => {
                        let equal = a.lo == a.hi && a.lo == b.lo && a.hi == b.hi;
                        let apart = a.hi < b.lo || b.hi < a.lo;
                        if op == "==" {
                            Bounds::bool(equal, !apart)
                        } else {
                            Bounds::bool(apart, !equal)
                        }
                    }
                    "&&" => Bounds::bool(
                        !a.zero() && !b.zero(),
                        (a.lo != 0. || a.hi != 0.) && (b.lo != 0. || b.hi != 0.),
                    ),
                    "||" => Bounds::bool(
                        !a.zero() || !b.zero(),
                        a.lo != 0. || a.hi != 0. || b.lo != 0. || b.hi != 0.,
                    ),
                    _ => return None,
                }
            }
            Self::Call(name, args) if name == "if" => {
                let test = guard(&args[0])?;
                if !test.zero() {
                    eval(&args[1])?
                } else if test.lo == test.hi {
                    eval(&args[2])?
                } else {
                    eval(&args[1])?.union(eval(&args[2])?)
                }
            }
            Self::Call(name, args) => {
                let a = eval(&args[0])?;
                match name.as_str() {
                    "min" | "max" => {
                        let f = core::binary(name)?;
                        args[1..].iter().try_fold(a, |a, arg| {
                            let b = eval(arg)?;
                            Some(Bounds::new(f(a.lo, b.lo), f(a.hi, b.hi)))
                        })?
                    }
                    "limit" => {
                        let (lo, hi) = (eval(&args[1])?, eval(&args[2])?);
                        if lo.hi > hi.lo {
                            return None;
                        }
                        Bounds::new(
                            core::limit(a.lo, lo.lo, hi.lo)?,
                            core::limit(a.hi, lo.hi, hi.hi)?,
                        )
                    }
                    "!" | "not" => Bounds::bool(a.lo == 0. && a.hi == 0., a.zero()),
                    "abs" => a.abs(),
                    "hypot" => {
                        let a = a.abs();
                        let b = eval(&args[1])?.abs();
                        Bounds::new(detmath::hypot(a.lo, b.lo), detmath::hypot(a.hi, b.hi))
                    }
                    "atan2" => {
                        let b = eval(&args[1])?;
                        if a.zero() && b.lo <= 0. && (a.lo != a.hi || b.lo != b.hi) {
                            Bounds::new(-std::f64::consts::PI, std::f64::consts::PI)
                        } else {
                            Bounds::hull(detmath::atan2(a.lo, b.lo), detmath::atan2(a.lo, b.hi))
                                .union(Bounds::hull(
                                    detmath::atan2(a.hi, b.lo),
                                    detmath::atan2(a.hi, b.hi),
                                ))
                        }
                    }
                    "pwrs" => {
                        let b = eval(&args[1])?;
                        if a.zero() && b.lo <= 0. {
                            return None;
                        }
                        let pwrs = core::binary(name)?;
                        let powers = |x| Bounds::hull(pwrs(x, b.lo), pwrs(x, b.hi));
                        powers(a.lo).union(powers(a.hi))
                    }
                    "cosh" => {
                        let b = Bounds::hull(detmath::cosh(a.lo), detmath::cosh(a.hi));
                        if a.zero() {
                            b.union(Bounds::point(1.))
                        } else {
                            b
                        }
                    }
                    "sin" | "cos" => a.trig(name == "cos"),
                    // Away from poles, use the same unary kernel as point evaluation.
                    "tan" if a.lo != a.hi && a.trig(true).zero() => return None,
                    "ln" | "log" | "log10" if a.lo <= 0. => return None,
                    _ if args.len() == 1 => {
                        let f = core::unary(name)?;
                        let (lo, hi) = (f(a.lo), f(a.hi));
                        if lo.is_nan() || hi.is_nan() {
                            return None;
                        }
                        Bounds::hull(lo, hi)
                    }
                    _ => {
                        let b = eval(&args[1])?;
                        if a.lo != a.hi || b.lo != b.hi {
                            return None;
                        }
                        Bounds::point(core::binary(name)?(a.lo, b.lo))
                    }
                }
            }
            _ => return None,
        };
        (b.lo.is_finite() && b.hi.is_finite() && b.lo <= b.hi).then_some(b)
    }
}

#[test]
fn trigonometric_bounds_and_slopes_share_sample_bits() -> crate::Result<()> {
    // At these inputs some host libraries differ from the solver by one ulp.
    for (name, time, expected) in [
        ("sin", 0.117, 0.11673324714446585),
        ("cos", 0.509, 0.8732322484390538),
        ("tan", 0.082, 0.0821842850021502),
        ("tan", 0.75, 0.9315964599440725),
    ] {
        let expr = Expr::parse(&format!("{name}(time)"))?;
        let bounds = expr
            .bounds(&|_| unreachable!(), Bounds::new(0., time))
            .unwrap();
        let endpoint = if name == "cos" { bounds.lo } else { bounds.hi };
        assert_eq!(endpoint, expected, "{name}({time})");
        assert_eq!(expr.value(&[], time), expected, "{name}({time})");
        let derivative = |law| {
            Expr::parse(law)
                .unwrap()
                .eval_path(&[], time, 1., &|_| 0.)
                .1
        };
        match name {
            "sin" => assert_eq!(-derivative("cos(time)"), expected),
            "cos" => assert_eq!(derivative("sin(time)"), expected),
            _ => (),
        }
    }
    assert!(Expr::parse("tan(time)")?
        .bounds(&|_| unreachable!(), Bounds::new(1., 2.))
        .is_none());
    Ok(())
}

#[test]
fn envelope_slope_includes_every_moving_terminal() -> crate::Result<()> {
    let mut law = Expr::parse("v(x)-v(y)^3")?;
    law.bind(&mut |e| {
        Ok(Expr::Input(usize::from(
            matches!(e, Expr::Voltage(p, _) if p == "y"),
        )))
    })?;
    let slope = |a: &[f64], b: &[f64]| law.path_slope_bounds(a, b, Bounds::point(0.)).unwrap();
    // Both partials have fixed signs, but the chord can still turn.
    let origin = [0., 0.];
    let turn = slope(&origin, &[1., 1.]);
    assert_eq!((turn.lo, turn.hi), (-2., 1.));
    let end = [1., 0.5];
    assert!(slope(&origin, &end).lo > 0.);
    assert!(slope(&end, &origin).hi < 0.);
    Ok(())
}
