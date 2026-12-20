//! Unsigned, two-state expressions. Width is the self-determined width;
//! assignment and arithmetic contexts can widen operands before evaluation.
use super::{mask, Choice, Result};
use std::collections::BTreeSet;

pub(super) struct Expr {
    pub line: usize,
    pub width: u32,
    pub kind: Kind,
}

pub(super) enum Kind {
    Literal(u64),
    Ones,
    Signal(usize),
    Unary(&'static str, Box<Expr>),
    Binary(&'static str, Box<Expr>, Box<Expr>),
    Slice(Box<Expr>, Box<Expr>),
    Concat(Vec<Expr>),
    Choice(Box<Choice<Expr>>),
}

pub(super) fn binary(token: &str) -> Option<(&'static str, u8)> {
    let token = match token {
        "<:" => "<",
        ">:" => ">",
        "<<<" => "<<",
        ">>>" => ">>",
        other => other,
    };
    let groups: &[&[&str]] = &[
        &["||"],
        &["&&"],
        &["|"],
        &["^", "^~", "~^"],
        &["&"],
        &["==", "!="],
        &["<", "<=", ">", ">="],
        &["<<", ">>"],
        &["+", "-"],
        &["*", "/", "%"],
    ];
    groups.iter().enumerate().find_map(|(i, ops)| {
        ops.iter()
            .find(|&&op| op == token)
            .map(|&op| (op, i as u8 + 1))
    })
}

impl Expr {
    pub fn literal(line: usize, token: &str) -> Result<Self> {
        let number = token.replace('_', "");
        let bad = || format!("{line}: unsupported or invalid literal {token:?}");
        let (width, kind) = match number.as_str() {
            "'1" => (1, Kind::Ones),
            "'0" | "false" => (1, Kind::Literal(0)),
            "true" => (1, Kind::Literal(1)),
            other => {
                let (size, radix, digits) = if let Some((size, based)) = other.split_once('\'') {
                    if matches!(based, "0" | "1") {
                        let width = size.parse().map_err(|_| bad())?;
                        if !(1..=64).contains(&width) {
                            return Err(format!("{line}: literal width {width} outside 1..=64"));
                        }
                        let value = if based == "1" { mask(width) } else { 0 };
                        return Ok(Self {
                            line,
                            width,
                            kind: Kind::Literal(value),
                        });
                    }
                    let radix = match based.as_bytes().first() {
                        Some(b'b' | b'B') => 2,
                        Some(b'o' | b'O') => 8,
                        Some(b'd' | b'D') => 10,
                        Some(b'h' | b'H') => 16,
                        _ => return Err(bad()),
                    };
                    (size, radix, &based[1..])
                } else {
                    ("", 10, other)
                };
                let value = u64::from_str_radix(digits, radix).map_err(|_| bad())?;
                let width = if size.is_empty() {
                    (64 - value.leading_zeros()).max(32)
                } else {
                    size.parse().map_err(|_| bad())?
                };
                if !(1..=64).contains(&width) || value > mask(width) {
                    return Err(format!(
                        "{line}: literal {token} exceeds its width or 64 bits"
                    ));
                }
                (width, Kind::Literal(value))
            }
        };
        Ok(Self { line, width, kind })
    }

    pub fn combine(self, op: &'static str, rhs: Expr) -> Self {
        let width = match op {
            "&&" | "||" | "==" | "!=" | "<" | ">" | "<=" | ">=" => 1,
            "<<" | ">>" => self.width,
            _ => self.width.max(rhs.width),
        };
        Self {
            line: self.line,
            width,
            kind: Kind::Binary(op, Box::new(self), Box::new(rhs)),
        }
    }

    pub fn reads(&self, out: &mut BTreeSet<usize>) {
        match &self.kind {
            Kind::Literal(_) | Kind::Ones => (),
            Kind::Signal(id) => {
                out.insert(*id);
            }
            Kind::Unary(_, x) => x.reads(out),
            Kind::Binary(_, a, b) | Kind::Slice(a, b) => {
                a.reads(out);
                b.reads(out);
            }
            Kind::Concat(parts) => parts.iter().for_each(|x| x.reads(out)),
            Kind::Choice(choice) => {
                if let Some(key) = &choice.selector {
                    key.reads(out);
                }
                for (tests, arm) in &choice.arms {
                    for test in tests {
                        test.reads(out);
                    }
                    arm.reads(out);
                }
                choice.otherwise.reads(out);
            }
        }
    }

    pub fn constant(&self, width: u32) -> Result<u64> {
        let mut reads = BTreeSet::new();
        self.reads(&mut reads);
        if !reads.is_empty() {
            return Err(format!("{}: expected constant expression", self.line));
        }
        self.eval(&[], width)
    }

    pub fn index(&self, values: &[u64], width: u32) -> Result<u32> {
        let index = self.eval(values, 0)?;
        if index >= u64::from(width) {
            return Err(format!(
                "{}: bit index {index} outside {width}-bit vector",
                self.line
            ));
        }
        Ok(index as u32)
    }

    pub fn eval(&self, values: &[u64], context: u32) -> Result<u64> {
        let width = context.max(self.width);
        let result = match &self.kind {
            Kind::Literal(value) => *value,
            Kind::Ones => u64::MAX,
            Kind::Signal(id) => values[*id],
            Kind::Unary(op, x) => match *op {
                "!" => u64::from(x.eval(values, 0)? == 0),
                "~" => !x.eval(values, width)?,
                "-" => x.eval(values, width)?.wrapping_neg(),
                "+" => x.eval(values, width)?,
                "&" | "~&" => u64::from((x.eval(values, 0)? == mask(x.width)) ^ (*op == "~&")),
                "|" | "~|" => u64::from((x.eval(values, 0)? != 0) ^ (*op == "~|")),
                "^" | "~^" => {
                    u64::from(x.eval(values, 0)?.count_ones() & 1) ^ u64::from(*op == "~^")
                }
                _ => unreachable!(),
            },
            Kind::Binary(op, a, b) => {
                let (left, right) = match *op {
                    "&&" => {
                        return Ok(u64::from(
                            a.eval(values, 0)? != 0 && b.eval(values, 0)? != 0,
                        ))
                    }
                    "||" => {
                        return Ok(u64::from(
                            a.eval(values, 0)? != 0 || b.eval(values, 0)? != 0,
                        ))
                    }
                    "==" | "!=" | "<" | ">" | "<=" | ">=" => (b.width, a.width),
                    "<<" | ">>" => (width, 0),
                    _ => (width, width),
                };
                let a = a.eval(values, left)?;
                let b = b.eval(values, right)?;
                match *op {
                    "+" => a.wrapping_add(b),
                    "-" => a.wrapping_sub(b),
                    "*" => a.wrapping_mul(b),
                    "/" | "%" if b == 0 => return Err(format!("{}: division by zero", self.line)),
                    "/" => a / b,
                    "%" => a % b,
                    "&" => a & b,
                    "|" => a | b,
                    "^" => a ^ b,
                    "^~" | "~^" => !(a ^ b),
                    "<<" | ">>" if b >= 64 => 0,
                    "<<" => a << b,
                    ">>" => a >> b,
                    "==" => u64::from(a == b),
                    "!=" => u64::from(a != b),
                    "<" => u64::from(a < b),
                    ">" => u64::from(a > b),
                    "<=" => u64::from(a <= b),
                    ">=" => u64::from(a >= b),
                    _ => unreachable!(),
                }
            }
            Kind::Slice(x, index) => {
                (x.eval(values, 0)? >> index.index(values, x.width)?) & mask(self.width)
            }
            Kind::Concat(parts) => {
                let mut word = 0u64;
                for part in parts {
                    word = word.wrapping_shl(part.width) | part.eval(values, 0)?;
                }
                word
            }
            Kind::Choice(choice) => choice.select(values)?.eval(values, width)?,
        };
        Ok(result & mask(width))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn literal_bounds_and_fill_context() {
        for (text, expected) in [
            ("'1", 0xff),
            ("4'1", 15),
            ("4'0", 0),
            ("8'b1010_0110", 166),
            ("8'o377", 255),
            ("8'd125", 125),
            ("64'hffff_ffff_ffff_ffff", u64::MAX),
        ] {
            let value = Expr::literal(3, text).unwrap();
            assert_eq!(value.constant(8).unwrap(), expected);
        }
        for text in ["1'b2", "0'd0", "65'h0", "1'bz", "'x", "4'd16"] {
            assert!(Expr::literal(3, text).is_err());
        }
    }

    #[test]
    fn assignment_size_propagates_to_arithmetic_but_comparison_is_self_sized() {
        let x = || Expr::literal(1, "4'hf").unwrap();
        let one = || Expr::literal(1, "1'b1").unwrap();
        assert_eq!(x().combine("+", one()).constant(4).unwrap(), 0);
        assert_eq!(x().combine("+", one()).constant(5).unwrap(), 16);
        let ones = Expr::literal(1, "'1").unwrap();
        assert_eq!(x().combine("==", ones).constant(64).unwrap(), 1);
    }
}
