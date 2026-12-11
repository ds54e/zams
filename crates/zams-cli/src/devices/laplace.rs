//! Proper real transfer functions in ascending powers of s.
//! Scale s = omega*z before building the integrator chain so state voltages
//! represent consecutive derivatives in normalized time.
use crate::{cards::split, front::comma_fields, scaled::Scaled, Result};
use std::fmt::Write;
use zams_solve::{CircuitBuilder, Node, GROUND};

const MAX_ORDER: usize = 8;

pub(crate) struct Card<'a> {
    pub input: [&'a str; 2],
    pub polynomials: [Vec<&'a str>; 2],
}

impl<'a> Card<'a> {
    pub fn recognize(tail: &'a str) -> Result<Option<Self>> {
        let field = |s: &'a str| {
            let separator = |c: char| c.is_whitespace() || c == ',';
            let s = s.trim_start_matches(separator);
            s.split_at(s.find(separator).unwrap_or(s.len()))
        };
        let (first, rest) = field(tail);
        let (second, rest) = field(rest);
        let (third, rest) = field(rest);
        let input = if first.eq_ignore_ascii_case("laplace") {
            [second, third]
        } else if third.eq_ignore_ascii_case("laplace") {
            [first, second]
        } else {
            return Ok(None);
        };
        // Slashes in terminal names are literal. Only the coefficient tail
        // has a polynomial separator, outside grouped scalar expressions.
        let coefficients = crate::front::laplace_fields(rest)?;
        if !coefficients.contains(&"/")
            || (third.eq_ignore_ascii_case("laplace") && coefficients.first() == Some(&"/"))
        {
            return Ok(None);
        }
        let mut parts = coefficients.split(|&s| s == "/");
        let vector = |fields: &[&'a str]| {
            if let [group] = fields {
                if let Some(list) = group.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                    return comma_fields(list);
                }
            }
            Ok(fields.to_vec())
        };
        let num = vector(parts.next().unwrap())?;
        let den = vector(
            parts
                .next()
                .ok_or("LAPLACE expects numerator / denominator")?,
        )?;
        if parts.next().is_some() {
            return Err("LAPLACE expects one numerator / denominator separator".into());
        }
        Ok(Some(Self {
            input,
            polynomials: [num, den],
        }))
    }

    pub fn transfer(&self, value: impl Fn(usize, &str) -> Result<f64>) -> Result<Transfer> {
        let evaluate = |fields: &[&str], offset| {
            fields
                .iter()
                .enumerate()
                .map(|(i, s)| value(offset + i, s))
                .collect::<Result<Vec<_>>>()
        };
        let [num, den] = &self.polynomials;
        Transfer::new(
            &evaluate(num, 0)?,
            &evaluate(den, MAX_ORDER + 1)?,
            Gain::Factor(1.),
        )
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Gain {
    Dc(f64),
    Factor(f64),
}

pub(crate) struct Transfer {
    numer: Vec<f64>,
    denom: Vec<f64>,
    tau: f64,
}

fn representable(x: Scaled) -> Result<f64> {
    let v = x.value();
    if !v.is_finite() || (v == 0. && x.mantissa != 0.) {
        return Err("unrepresentable normalized LAPLACE coefficient or time scale".into());
    }
    Ok(v)
}

impl Transfer {
    pub fn new(numer: &[f64], denom: &[f64], gain: Gain) -> Result<Self> {
        if numer.is_empty() || denom.is_empty() {
            return Err("empty LAPLACE coefficient vector".into());
        }
        let order = denom.len() - 1;
        if order > MAX_ORDER || numer.len() > order + 1 {
            return Err("LAPLACE requires a proper transfer with degree 0 <= m <= n <= 8".into());
        }
        if !numer.iter().chain(denom).all(|x| x.is_finite()) || denom[order] == 0. {
            return Err(
                "invalid LAPLACE coefficients or zero highest denominator coefficient".into(),
            );
        }
        if denom[0] == 0. {
            return Err("LAPLACE denominator has a pole at the origin".into());
        }
        let ratio = Scaled::new(denom[0].abs()).div(Scaled::new(denom[order].abs()));
        let omega = if order == 0 {
            Scaled::new(1.)
        } else {
            // Extract the binary exponent before taking the root. d0/dn and
            // omega^n need never fit into a single floating-point number.
            let n = order as i32;
            let radicand = ratio.mantissa * 2f64.powi(ratio.exponent.rem_euclid(n));
            Scaled::from_parts(
                radicand.powf(1. / f64::from(n)),
                ratio.exponent.div_euclid(n),
            )
        };
        let tau = representable(Scaled::new(1.).div(omega))?;
        certify(denom, omega.exponent)?;
        let normalize = |poly: &[f64], divisor, gain| -> Result<Vec<f64>> {
            let mut frequency = Scaled::new(1.);
            poly.iter()
                .map(|&x| {
                    let scaled = Scaled::new(x)
                        .div(Scaled::new(divisor))
                        .mul(frequency)
                        .mul(Scaled::new(gain));
                    frequency = frequency.mul(omega);
                    representable(scaled)
                })
                .collect()
        };
        // Spectre specifies gain as the DC value (default 1). At a zero at
        // the origin the documented convention uses it as a constant factor.
        let (divisor, factor) = match gain {
            Gain::Dc(g) if numer[0] != 0. => (numer[0], g),
            Gain::Dc(g) | Gain::Factor(g) => (denom[0], g),
        };
        let numer = normalize(numer, divisor, factor)?;
        let denom = normalize(denom, denom[0], 1.)?;
        certify(&denom, 0)?;
        Ok(Self { numer, denom, tau })
    }

    /// ngspice-47's s_xfer takes fixed integrator ICs even in an operating
    /// point. Use native charge equations for a reference deck whose DC input
    /// can depend on the filter output (including inside a feedback loop).
    pub fn reference(&self, name: &str, args: &str, tag: &str) -> Result<Vec<String>> {
        let (p, rest) = split(args);
        let (n, tail) = split(rest);
        let [cp, cn] = Card::recognize(tail)?
            .ok_or("missing LAPLACE controls")?
            .input;
        let order = self.denom.len() - 1;
        if order == 0 {
            return Ok(vec![format!(
                "{name} {p} {n} {cp} {cn} {:e}",
                self.numer[0]
            )]);
        }
        let mut cards = Vec::new();
        for i in 0..order {
            cards.push(format!("c{tag}{i} {tag}{i} 0 {:e}", self.tau));
            cards.push(format!("g{tag}{i} 0 {tag}{i} {tag}{} 0 1", i + 1));
        }
        let sum = |coeff: &[f64]| {
            let mut s = String::from("0");
            for (i, k) in coeff.iter().enumerate() {
                write!(s, "+({k:e})*v({tag}{i})").unwrap();
            }
            s
        };
        cards.push(format!(
            "e{tag} {tag}{order} 0 VALUE={{(v({cp},{cn})-({}))/({:e})}}",
            sum(&self.denom[..order]),
            self.denom[order]
        ));
        cards.push(format!("{name} {p} {n} VALUE={{{}}}", sum(&self.numer)));
        Ok(cards)
    }

    pub fn stamp(&self, b: &mut CircuitBuilder, output: [Node; 2], input: [Node; 2]) {
        let [p, n] = output;
        let [cp, cn] = input;
        if self.denom.len() == 1 {
            b.vccs(p, n, cp, cn, self.numer[0]);
            return;
        }
        // tau*x_i' = x_(i+1). The final unknown is algebraic, allowing
        // direct feedthrough without subtracting nearly equal output gains.
        let x: Vec<_> = self.denom.iter().map(|_| b.aux_unknown()).collect();
        for pair in x.windows(2) {
            b.capacitor(pair[0], GROUND, self.tau);
            b.charge_atol(pair[0], (1e-12 * self.tau).max(f64::from_bits(1)));
            b.vccs(pair[0], GROUND, pair[1], GROUND, -1.);
        }
        let row = x[x.len() - 1];
        b.vccs(row, GROUND, cp, cn, -1.);
        for (&state, &a) in x.iter().zip(&self.denom) {
            b.vccs(row, GROUND, state, GROUND, a);
        }
        for (&state, &k) in x.iter().zip(&self.numer) {
            if k != 0. {
                b.vccs(p, n, state, GROUND, k);
            }
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    // Only positive divisors and nonnegative factors enter the Routh table.
    fn div(self, b: Self) -> Self {
        Self {
            lo: (self.lo / b.hi).next_down(),
            hi: (self.hi / b.lo).next_up(),
        }
    }
    fn sub_product(self, a: Self, b: Self) -> Self {
        // Fused multiply-add incurs a single rounding at each endpoint.
        Self {
            lo: (-a.hi).mul_add(b.hi, self.lo).next_down(),
            hi: (-a.lo).mul_add(b.lo, self.hi).next_up(),
        }
    }
    fn positive(self) -> bool {
        self.lo > 0. && self.hi.is_finite()
    }
}

fn certify(denom: &[f64], frequency_exponent: i32) -> Result<()> {
    let unstable = "LAPLACE denominator cannot be certified strictly stable (Routh-Hurwitz)";
    // Exact positive power-of-two changes of variable and common scale keep
    // GHz filters in range. Enclose rounding even at the subnormal boundary.
    let coefficients: Vec<_> = denom
        .iter()
        .enumerate()
        .map(|(i, &d)| Scaled::from_parts(d * denom[0].signum(), frequency_exponent * i as i32))
        .collect();
    let exponent = Scaled::common_exponent(&coefficients);
    let mut rows = [[Interval::default(); MAX_ORDER / 2 + 1]; 2];
    for (i, c) in coefficients.iter().rev().enumerate() {
        let v = c.relative_to(exponent);
        let interval = Interval {
            lo: v.next_down(),
            hi: v.next_up(),
        };
        if !interval.positive() {
            return Err(unstable.into());
        }
        rows[i % 2][i / 2] = interval;
    }
    // Eliminate the leading term of the upper parity polynomial. For a
    // Hurwitz polynomial the reduced polynomial is again Hurwitz, hence all
    // its non-padding coefficients are strictly positive at every stage.
    for degree in (2..denom.len()).rev() {
        let [upper, lower] = rows;
        let factor = upper[0].div(lower[0]);
        if !factor.positive() {
            return Err(unstable.into());
        }
        let mut next = [Interval::default(); MAX_ORDER / 2 + 1];
        for j in 0..degree / 2 {
            next[j] = upper[j + 1].sub_product(factor, lower[j + 1]);
            if !next[j].positive() {
                return Err(unstable.into());
            }
        }
        rows = [lower, next];
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_solve::{Config, Simulator, Source};

    #[test]
    fn strict_stability_includes_roundoff_and_original_denominator() {
        let stable = |d: &[f64]| Transfer::new(&[1.], d, Gain::Factor(1.)).is_ok();
        for d in [
            &[0., 1.][..],
            &[1., -1.],
            &[1., 0., 1.],
            &[1., 1., 1., 1.],
            &[2., 1., 1., 1.],
            &[1., 3., 4., 4., 3., 1.],
        ] {
            assert!(!stable(d), "{d:?}");
        }
        // (s+1)(s^2+1) and its two closest binary64 perturbations. Even a
        // nominally positive last pivot must be proved strictly positive.
        for d0 in [1f64.next_down(), 1., 1f64.next_up()] {
            assert!(!stable(&[d0, 1., 1., 1.]));
        }
        assert!(stable(&[0.999999999, 1., 1., 1.]));
        assert!(stable(&[-1., -2., -1.]));
        // d0/dn overflows, but every normalized stamp is representable.
        assert!(stable(&[1e200, 2., 1e-200]));
    }

    #[test]
    fn initial_charge_preserves_external_capacitor_and_zero_filter_history() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let output = b.node("output");
        let memory = b.node("hold");
        b.voltage(input, GROUND, Source::Dc(2.));
        b.resistor(memory, GROUND, 1000.);
        b.capacitor(memory, GROUND, 1e-6);
        b.ic(memory, 3.);
        let branch = b.dependent_voltage("ef", output, GROUND)?;
        let filter = Transfer::new(&[1., 0.5e-6], &[1., 1e-6], Gain::Factor(1.))?;
        filter.stamp(&mut b, [GROUND, branch], [input, GROUND]);
        let c = b.build()?;
        let dc = Simulator::new(c.clone(), Config::default(), vec![], true)?;
        let initial_charge = Simulator::new(c, Config::default(), vec![], false)?;
        assert_eq!(dc.voltage(output), 2.);
        assert_eq!(initial_charge.voltage(output), 1.);
        assert_eq!(initial_charge.voltage(memory), 3.);
        Ok(())
    }
}
