//! Value enclosures for bound behavioral laws. An unknown range forces the
//! caller to subdivide or report an unresolved interval.
use super::{core, Expr};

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

    fn bool(always: bool, possible: bool) -> Self {
        Self::new(f64::from(always), f64::from(possible))
    }

    pub fn trig(self, cosine: bool) -> Self {
        let f = if cosine { f64::cos } else { f64::sin };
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
    pub(crate) fn bounds(&self, input: &impl Fn(usize) -> Bounds, time: Bounds) -> Option<Bounds> {
        self.bounds_with_guard(input, time, &|guard| guard.bounds(input, time))
    }

    // A derivative can fix the truth of nested guards on one side of a tie
    // while all arithmetic still uses point bounds at the unperturbed bias.
    pub(super) fn bounds_with_guard(
        &self,
        input: &impl Fn(usize) -> Bounds,
        time: Bounds,
        guard: &impl Fn(&Expr) -> Option<Bounds>,
    ) -> Option<Bounds> {
        let eval = |e: &Expr| e.bounds_with_guard(input, time, guard);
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
                    "^" | "**"
                        if b.lo == b.hi
                            && (a.lo >= 0. || b.lo.fract() == 0.)
                            && !(a.zero() && b.lo < 0.) =>
                    {
                        let ends = Bounds::hull(a.lo.powf(b.lo), a.hi.powf(b.lo));
                        if a.zero() && b.lo > 0. {
                            ends.union(Bounds::point(0.))
                        } else {
                            ends
                        }
                    }
                    "^" | "**" if a.lo > 0. => Bounds::hull(a.lo.powf(b.lo), a.lo.powf(b.hi))
                        .union(Bounds::hull(a.hi.powf(b.lo), a.hi.powf(b.hi))),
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
                        Bounds::new(a.lo.hypot(b.lo), a.hi.hypot(b.hi))
                    }
                    "atan2" => {
                        let b = eval(&args[1])?;
                        if a.zero() && b.lo <= 0. && (a.lo != a.hi || b.lo != b.hi) {
                            Bounds::new(-std::f64::consts::PI, std::f64::consts::PI)
                        } else {
                            Bounds::hull(a.lo.atan2(b.lo), a.lo.atan2(b.hi))
                                .union(Bounds::hull(a.hi.atan2(b.lo), a.hi.atan2(b.hi)))
                        }
                    }
                    "pwrs" => {
                        let b = eval(&args[1])?;
                        if a.zero() && b.lo <= 0. {
                            return None;
                        }
                        let powers = |x: f64| {
                            Bounds::hull(
                                x.abs().powf(b.lo).copysign(x),
                                x.abs().powf(b.hi).copysign(x),
                            )
                        };
                        powers(a.lo).union(powers(a.hi))
                    }
                    "acos" if a.lo >= -1. && a.hi <= 1. => Bounds::new(a.hi.acos(), a.lo.acos()),
                    "cosh" => {
                        let b = Bounds::hull(a.lo.cosh(), a.hi.cosh());
                        if a.zero() {
                            b.union(Bounds::point(1.))
                        } else {
                            b
                        }
                    }
                    "tan" if !a.trig(true).zero() => Bounds::new(a.lo.tan(), a.hi.tan()),
                    "sin" | "cos" => a.trig(name == "cos"),
                    "tan" if a.lo != a.hi => return None,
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
