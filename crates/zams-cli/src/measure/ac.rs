//! Evaluate PAR on rectangular AC samples, projecting only at an explicit
//! component or at the final real-valued measurement boundary.
use super::{Component, Expr, Signal};
use zams_solve::{expr as core, Complex64 as Z};

pub(super) fn component(c: Component, z: Z) -> Option<f64> {
    Some(match c {
        Component::Phase if !z.is_finite() => f64::NAN,
        Component::Real => z.re,
        Component::Imaginary => z.im,
        Component::Magnitude => z.abs(),
        Component::Decibels => 20. * z.abs().log10(),
        Component::Phase if z == Z::default() => return None,
        Component::Phase => z.im.atan2(z.re).to_degrees(),
    })
}

impl Expr {
    // Affine combinations of live probes have a bias and a small-signal
    // response. Products and ratios of phasors and explicit projections
    // belong to the measurement, where no DC division is required.
    fn live_ac_base(&self) -> bool {
        match self {
            Self::Voltage(..) | Self::Current(_) => true,
            Self::Neg(a) => a.live_ac_base(),
            Self::Op(op, a, b) => match (op.as_str(), a.independent(false), b.independent(false)) {
                ("+" | "-" | "*" | "/", false, true) => a.live_ac_base(),
                ("+" | "-" | "*", true, false) => b.live_ac_base(),
                ("+" | "-", false, false) => a.live_ac_base() && b.live_ac_base(),
                _ => false,
            },
            _ => false,
        }
    }

    pub(crate) fn bind_ac_powers(&mut self, bind: &mut impl FnMut(Self) -> Self) {
        match self {
            Self::Op(op, base, exponent)
                if op == "pwrs" && base.live_ac_base() && exponent.independent(false) =>
            {
                *self = bind(std::mem::replace(self, Self::Number(0.)));
            }
            Self::Op(_, a, b) => {
                a.bind_ac_powers(bind);
                b.bind_ac_powers(bind);
            }
            Self::Neg(a) => a.bind_ac_powers(bind),
            Self::Call(_, args) => {
                for arg in args {
                    arg.bind_ac_powers(bind);
                }
            }
            _ => {}
        }
    }
}

pub(super) fn evaluate(expr: &Expr, input: &impl Fn(usize) -> Z) -> Option<Z> {
    let eval = |e| evaluate(e, input);
    let real = |x| Z::new(x, 0.);
    let value = match expr {
        Expr::Number(x) => real(*x),
        Expr::Input(i) => input(*i),
        Expr::Neg(a) => eval(a)? * -1.,
        Expr::Op(op, a, b) => {
            let a = eval(a)?;
            if (op == "&&" && a == Z::default()) || (op == "||" && a != Z::default()) {
                return Some(real(f64::from(op == "||")));
            }
            let b = eval(b)?;
            match op.as_str() {
                "+" => a + b,
                "-" => a - b,
                "*" => a * b,
                "/" => a / b,
                "==" => real(f64::from(a == b)),
                "!=" => real(f64::from(a != b)),
                _ if a.im == 0. && b.im == 0. => real(core::binary(op)?(a.re, b.re)),
                "^" | "**" => {
                    let z = Z::new(a.abs().ln(), a.im.atan2(a.re)) * b;
                    Z::new(z.im.cos(), z.im.sin()) * z.re.exp()
                }
                _ => return None,
            }
        }
        Expr::Call(name, args) => {
            let a = eval(&args[0])?;
            if let Some(c) = Signal::component(name, "ac") {
                real(component(c, a)?)
            } else if name == "abs" {
                real(a.abs())
            } else if name == "if" {
                eval(&args[if a == Z::default() { 2 } else { 1 }])?
            } else if a.im != 0. {
                return None;
            } else if args.len() == 1 {
                real(core::unary(name)?(a.re))
            } else {
                // Use the ordinary scalar implementation for functions such
                // as limit and pwl after their inputs have been projected.
                let mut values = vec![Expr::Number(a.re)];
                for arg in &args[1..] {
                    let b = eval(arg)?;
                    if b.im != 0. {
                        return None;
                    }
                    values.push(Expr::Number(b.re));
                }
                real(Expr::Call(name.clone(), values).value(&[], 0.))
            }
        }
        _ => return None,
    };
    value.is_finite().then_some(value)
}
