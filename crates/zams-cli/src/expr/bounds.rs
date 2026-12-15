//! Value enclosures for bound behavioral laws. An unknown range forces the
//! caller to subdivide or report an unresolved interval.
use super::Expr;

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
                        let b = eval(&args[1])?;
                        let f = if name == "min" { f64::min } else { f64::max };
                        Bounds::new(f(a.lo, b.lo), f(a.hi, b.hi))
                    }
                    "abs" => Bounds::new(
                        if a.zero() {
                            0.
                        } else {
                            a.lo.abs().min(a.hi.abs())
                        },
                        a.lo.abs().max(a.hi.abs()),
                    ),
                    "sin" | "cos" => a.trig(name == "cos"),
                    name => {
                        let f = match name {
                            "floor" => f64::floor,
                            "int" => f64::trunc,
                            "ceil" => f64::ceil,
                            "sqrt" if a.lo >= 0. => f64::sqrt,
                            "exp" => f64::exp,
                            "ln" | "log" if a.lo > 0. => f64::ln,
                            "tanh" => f64::tanh,
                            _ => return None,
                        };
                        Bounds::new(f(a.lo), f(a.hi))
                    }
                }
            }
            _ => return None,
        };
        (b.lo.is_finite() && b.hi.is_finite() && b.lo <= b.hi).then_some(b)
    }
}
