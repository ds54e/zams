//! Proper real transfer functions in ascending powers of s.
//! Scale s = omega*z before building the integrator chain so state voltages
//! represent consecutive derivatives in normalized time.
use crate::{
    cards::{positional, positional_pair, split},
    front::comma_fields,
    scaled::Scaled,
    Result,
};
use std::fmt::Write;
use zams_api::support::{binding_error, Kind};
use zams_solve::{CircuitBuilder, Node, GROUND};

pub(crate) fn at_element(name: &str, mut err: Box<dyn std::error::Error>) -> String {
    if let Some(refusal) = err.downcast_mut::<zams_api::support::Refusal>() {
        refusal.element = name.into();
    }
    format!("{name} LAPLACE: {err}")
}

const MAX_ORDER: usize = 8;
const DEFAULT_OUTPUT_ATOL: f64 = 1e-12;

pub(crate) struct Card<'a> {
    pub input: [&'a str; 2],
    pub polynomials: [Vec<&'a str>; 2],
}

impl<'a> Card<'a> {
    pub fn recognize(tail: &'a str) -> Result<Option<Self>> {
        if !tail.contains('/') {
            return Ok(None);
        }
        let (first, rest) = positional(tail);
        let keyword_first = first.eq_ignore_ascii_case("laplace");
        let controls = if keyword_first { rest } else { tail };
        let (p, n, rest) = if controls.starts_with('(') {
            super::source_pair("LAPLACE", controls, "control")?
        } else {
            positional_pair(controls)
        };
        let rest = if keyword_first {
            rest
        } else {
            let (keyword, rest) = positional(rest);
            if !keyword.eq_ignore_ascii_case("laplace") {
                return Ok(None);
            }
            rest
        };
        // Slashes in terminal names are literal. Only the coefficient tail
        // has a polynomial separator, outside grouped scalar expressions.
        let coefficients = crate::front::laplace_fields(rest)?;
        if !coefficients.contains(&"/") || (!keyword_first && coefficients.first() == Some(&"/")) {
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
            input: [p, n],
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

#[derive(PartialEq)]
pub(crate) struct Transfer {
    numer: Vec<f64>,
    denom: Vec<f64>,
    tau: f64,
    charge_atol: f64,
}

fn representable(x: Scaled) -> Result<f64> {
    let v = x.value();
    if !v.is_finite() || (v == 0. && x.mantissa != 0.) {
        return Err("unrepresentable normalized LAPLACE coefficient or time scale".into());
    }
    Ok(v)
}

impl Transfer {
    pub(crate) fn order(&self) -> usize {
        self.denom.len() - 1
    }

    pub fn new(numer: &[f64], denom: &[f64], gain: Gain) -> Result<Self> {
        Self::with_tolerance(numer, denom, gain, DEFAULT_OUTPUT_ATOL)
    }

    pub fn from_site(site: &zams_vams::LaplaceSite) -> Result<Self> {
        use zams_vams::LaplaceTolerance;
        let atol = match &site.tolerance {
            None => DEFAULT_OUTPUT_ATOL,
            Some(LaplaceTolerance::Absolute(v)) => *v,
            Some(LaplaceTolerance::Nature(name)) => match name.as_str() {
                "Voltage" => 1e-6,
                "Current" => 1e-12,
                "Charge" => 1e-14,
                "Flux" => 1e-9,
                _ => return Err(format!("unknown Laplace tolerance nature {name}").into()),
            },
        };
        Self::with_tolerance(&site.numerator, &site.denominator, Gain::Factor(1.), atol)
    }

    fn with_tolerance(numer: &[f64], denom: &[f64], gain: Gain, atol: f64) -> Result<Self> {
        if numer.is_empty() || denom.is_empty() {
            return Err("empty LAPLACE coefficient vector".into());
        }
        let order = denom.len() - 1;
        if order > MAX_ORDER || numer.len() > order + 1 {
            return Err(binding_error(Kind::Improper, "LAPLACE").into());
        }
        if !numer.iter().chain(denom).all(|x| x.is_finite()) || denom[order] == 0. {
            return Err(
                "invalid LAPLACE coefficients or zero highest denominator coefficient".into(),
            );
        }
        let k0 = denom.iter().take_while(|&&d| d == 0.).count();
        if k0 > 1 {
            return Err(binding_error(Kind::MultipleOrigin, "LAPLACE").into());
        }
        if k0 == 1 {
            if numer[0] == 0. {
                return Err("LAPLACE numerator and denominator share a zero at the origin".into());
            }
            if matches!(gain, Gain::Dc(_)) {
                return Err("LAPLACE pole at the origin requires gainfactor for Spectre".into());
            }
        }
        let cofactor = &denom[k0..];
        let omega = if cofactor.len() == 1 {
            Scaled::new(1.)
        } else {
            // Balance the constant and leading terms of D_tilde. Their
            // ratio need never fit into a single floating-point number.
            let ratio = Scaled::new(cofactor[0].abs()).div(Scaled::new(denom[order].abs()));
            let n = (order - k0) as i32;
            let radicand = ratio.mantissa * 2f64.powi(ratio.exponent.rem_euclid(n));
            Scaled::from_parts(
                radicand.powf(1. / f64::from(n)),
                ratio.exponent.div_euclid(n),
            )
        };
        let tau = representable(Scaled::new(1.).div(omega))?;
        certify(cofactor, omega.exponent)?;
        let normalize = |poly: &[f64], divisor, gain| -> Result<Vec<f64>> {
            let mut frequency = Scaled::new(1.);
            poly.iter()
                .enumerate()
                .map(|(i, &x)| {
                    // The frequency multiplier is omega^(i-k0) in both
                    // polynomials. Only the constant can have a negative power.
                    let coefficient = Scaled::new(x).div(Scaled::new(divisor));
                    let scaled = if i < k0 {
                        coefficient.div(omega)
                    } else {
                        let scaled = coefficient.mul(frequency);
                        frequency = frequency.mul(omega);
                        scaled
                    };
                    representable(scaled.mul(Scaled::new(gain)))
                })
                .collect()
        };
        // Spectre specifies gain as the DC value (default 1). At a zero at
        // the origin the documented convention uses it as a constant factor.
        let (divisor, factor) = match gain {
            Gain::Dc(g) if numer[0] != 0. => (numer[0], g),
            Gain::Dc(g) | Gain::Factor(g) => (cofactor[0], g),
        };
        let numer = normalize(numer, divisor, factor)?;
        let denom = normalize(denom, cofactor[0], 1.)?;
        certify(&denom[k0..], 0)?;
        let charge_atol = Self::state_charge_atol(&numer, tau, atol);
        Ok(Self {
            numer,
            denom,
            tau,
            charge_atol,
        })
    }

    pub(super) fn multiply_gain(&mut self, m: f64) -> Result<()> {
        for k in &mut self.numer {
            *k = representable(Scaled::new(*k).mul(Scaled::new(m)))?;
        }
        self.charge_atol = Self::state_charge_atol(&self.numer, self.tau, DEFAULT_OUTPUT_ATOL);
        Ok(())
    }

    fn state_charge_atol(numer: &[f64], tau: f64, atol: f64) -> f64 {
        // y = sum(k_i*x_i), Q_i = tau*x_i. The gain sum can exceed f64.
        let gain = numer
            .iter()
            .fold(Scaled::default(), |sum, k| sum.add(Scaled::new(k.abs())));
        if gain.mantissa == 0. {
            // No state contributes to the output. Keep the default state tolerance.
            return (DEFAULT_OUTPUT_ATOL * tau).max(f64::from_bits(1));
        }
        Scaled::new(atol)
            .mul(Scaled::new(tau))
            .div(gain)
            .value()
            .clamp(f64::from_bits(1), f64::MAX)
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

    /// Put large typed gains ahead of the integrators. Otherwise a tiny
    /// input followed by a large gain can hide a full-scale transient below
    /// the solver's absolute state tolerance. Preserve the full coefficient
    /// range when scaling down would underflow a nonzero output term.
    pub fn stamp_typed(&self, b: &mut CircuitBuilder, launch: Node, output: Node) {
        let gain = self.numer.iter().map(|k| k.abs()).fold(1., f64::max);
        let scale = if self.numer.iter().any(|&k| k != 0. && k / gain == 0.) {
            1.
        } else {
            gain
        };
        self.stamp_scaled(b, [GROUND, output], [launch, GROUND], scale);
    }

    pub fn stamp(&self, b: &mut CircuitBuilder, output: [Node; 2], input: [Node; 2]) {
        self.stamp_scaled(b, output, input, 1.);
    }

    fn stamp_scaled(
        &self,
        b: &mut CircuitBuilder,
        output: [Node; 2],
        input: [Node; 2],
        scale: f64,
    ) {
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
            b.charge_atol(pair[0], (self.charge_atol * scale).min(f64::MAX));
            b.vccs(pair[0], GROUND, pair[1], GROUND, -1.);
        }
        let row = x[x.len() - 1];
        b.vccs(row, GROUND, cp, cn, -scale);
        for (&state, &a) in x.iter().zip(&self.denom) {
            b.vccs(row, GROUND, state, GROUND, a);
        }
        for (&state, &k) in x.iter().zip(&self.numer) {
            if k != 0. {
                b.vccs(p, n, state, GROUND, k / scale);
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
    let unstable = binding_error(Kind::Unstable, "LAPLACE");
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
            &[0., 0., 1.][..],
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
            assert!(!stable(&[0., d0, 1., 1., 1.]));
        }
        assert!(stable(&[0.999999999, 1., 1., 1.]));
        assert!(stable(&[0., 0.999999999, 1., 1., 1.]));
        assert!(stable(&[-1., -2., -1.]));
        // d0/dn overflows, but every normalized stamp is representable.
        assert!(stable(&[1e200, 2., 1e-200]));
    }

    #[test]
    fn no_origin_pole_preserves_binary64_normalization() -> Result<()> {
        // This denominator rounds just above unity with the original
        // divide-then-multiply order of operations.
        for (gain, expected) in [
            (Gain::Factor(1.7), [6.2333333333333325, 1.2999999999999998]),
            (Gain::Dc(1.7), [1.7, 0.3545454545454546]),
        ] {
            let t = Transfer::new(&[11., 13.], &[3., 17.], gain)?;
            assert_eq!(t.tau, 5.666666666666666);
            assert_eq!(t.denom, [1., 1.0000000000000002]);
            assert_eq!(t.numer, expected);
        }
        Ok(())
    }

    #[test]
    fn typed_output_tolerance_scales_to_normalized_state_charge() -> Result<()> {
        use zams_vams::{LaplaceSite, LaplaceTolerance};
        // omega = 4, tau = 1/4, and the normalized output is 2*x0 - x1.
        let mut site = LaplaceSite {
            numerator: vec![2., -0.25],
            denominator: vec![1., 0.25],
            input: 0,
            output: 1,
            span: Default::default(),
            tolerance: None,
        };
        assert_eq!(Transfer::from_site(&site)?.charge_atol, 1e-12 / 12.);
        for (tol, expected) in [
            (LaplaceTolerance::Absolute(0.75), 0.75),
            (LaplaceTolerance::Nature("Voltage".into()), 1e-6),
            (LaplaceTolerance::Nature("Current".into()), 1e-12),
            (LaplaceTolerance::Nature("Flux".into()), 1e-9),
            (LaplaceTolerance::Nature("Charge".into()), 1e-14),
        ] {
            site.tolerance = Some(tol);
            assert_eq!(Transfer::from_site(&site)?.charge_atol, expected / 12.);
        }
        Ok(())
    }

    #[test]
    fn origin_pole_normalizes_both_polynomials() -> Result<()> {
        let pure = Transfer::new(&[3.], &[0., -2.], Gain::Factor(2.))?;
        assert_eq!(pure.tau, 1.);
        assert_eq!(pure.numer, [-3.]);
        assert_eq!(pure.charge_atol, 1e-12 / 3.);
        assert_eq!(pure.denom, [0., 1.]);

        // omega = 4. The common divisor is d1 * omega = -32.
        let t = Transfer::new(&[16., -4., 2.], &[-0., -8., -2.], Gain::Factor(3.))?;
        assert_eq!(t.tau, 0.25);
        assert_eq!(t.numer, [-1.5, 1.5, -3.]);
        assert_eq!(t.denom, [0., 1., 1.]);

        // d1 * omega overflows f64, but every normalized value fits.
        let d1 = 2f64.powi(800);
        let large = Transfer::new(&[d1], &[0., d1, 1.], Gain::Factor(1.))?;
        assert_eq!(large.tau, 1. / d1);
        assert_eq!(large.numer, [1. / d1]);
        assert_eq!(large.denom, [0., 1., 1.]);
        Ok(())
    }

    #[test]
    fn origin_pole_requires_factor_gain_and_nonzero_constant_numerator() {
        assert!(Transfer::new(&[1.], &[0., 1.], Gain::Dc(1.)).is_err());
        assert!(Transfer::new(&[-0., 1.], &[0., 1.], Gain::Factor(1.)).is_err());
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
