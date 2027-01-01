//! Single-state charge and flux. Only the upper limit is a circuit input.
use super::{detmath, is_comparison, knots, Bounds, Expr};
use crate::devices::affine_law;
use std::collections::BTreeMap;
use std::sync::{Mutex, OnceLock};

const BUDGET: &str = "storage integral exhausted its panel budget";
const NONFINITE: &str = "non-finite storage coefficient or integral";
type Checked<T> = Result<T, &'static str>;

// A retry often traverses the same costly dyadic cells before reaching
// a new endpoint. Cache their exact running sum and remaining panel count.
type Cells = BTreeMap<[u64; 4], (Checked<f64>, usize)>;

// Full cells form a fixed prefix, independent of the requested endpoint.
// Key by signed segment origin (including +/-0), incoming budget and
// unsigned distance from zero. Positive float bits sort numerically.
type PrefixKey = (u64, usize, u64);
#[derive(Default)]
struct Prefixes {
    borders: BTreeMap<PrefixKey, (f64, usize)>,
    // Residual and Jacobian assembly often revisit exactly the same bias.
    recent: Vec<(PrefixKey, f64, usize)>,
}

pub struct Integral {
    pub(crate) coefficient: Expr,
    knots: Vec<f64>,
    guards: Vec<Expr>,
    rounding: Vec<Expr>,
    cubic: bool,
    cells: OnceLock<Mutex<Cells>>,
    prefixes: OnceLock<Mutex<Prefixes>>,
    #[cfg(test)]
    panels: std::sync::atomic::AtomicUsize,
}

// Only the coefficient defines the law. Keep numerical scratch out of
// expression comparisons and the Debug representation used by checkpoints.
impl PartialEq for Integral {
    fn eq(&self, other: &Self) -> bool {
        self.coefficient == other.coefficient
    }
}

impl std::fmt::Debug for Integral {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Integral")
            .field("coefficient", &self.coefficient)
            .field("knots", &self.knots)
            .field("guards", &self.guards)
            .field("rounding", &self.rounding)
            .field("cubic", &self.cubic)
            .finish()
    }
}

// A two-point Gauss rule integrates these segments exactly, including
// the rounded linear corners and cubic Hermite segments of TABLE.
fn piecewise_cubic(expr: &Expr) -> bool {
    match expr {
        Expr::Number(_) | Expr::Input(_) => true,
        Expr::Neg(a) => piecewise_cubic(a),
        Expr::Pwl(_, a) | Expr::Table(_, a) => affine_law(a),
        Expr::Op(op, a, b) => match op.as_str() {
            "+" | "-" => piecewise_cubic(a) && piecewise_cubic(b),
            "*" if a.independent(false) => piecewise_cubic(b),
            "*" | "/" if b.independent(false) => piecewise_cubic(a),
            _ => is_comparison(op),
        },
        Expr::Call(f, _)
            if super::core::is_rounding(f) || matches!(f.as_str(), "sign" | "sgn" | "u") =>
        {
            true
        }
        Expr::Call(f, args) if f == "if" => args[1..].iter().all(piecewise_cubic),
        Expr::Call(f, args) if matches!(f.as_str(), "min" | "max" | "limit" | "abs" | "uramp") => {
            args.iter().all(piecewise_cubic)
        }
        _ => false,
    }
}

// Bound the variation of an analytic extension on |z - x| <= radius.
// Return (f(x), upper bound on |f(z) - f(x)|). A pole, branch cut or
// unsupported operation leaves the tail on the fixed dyadic grid.
fn analytic_disk(expr: &Expr, x: f64, radius: f64) -> Option<(f64, f64)> {
    let disk = |e| analytic_disk(e, x, radius);
    let (value, variation) = match expr {
        Expr::Number(v) => (*v, 0.),
        Expr::Input(_) => (x, radius),
        Expr::Neg(e) => {
            let (v, r) = disk(e)?;
            (-v, r)
        }
        Expr::Op(op, left, right) => {
            let (a, r) = disk(left)?;
            let (b, s) = disk(right)?;
            match op.as_str() {
                "+" => (a + b, r + s),
                "-" => (a - b, r + s),
                "*" => (a * b, r * (b.abs() + s) + a.abs() * s),
                "/" if b.abs() > s => (a / b, (r + (a / b).abs() * s) / (b.abs() - s)),
                _ => return None,
            }
        }
        Expr::Call(f, args) => {
            let (a, r) = disk(args.first()?)?;
            match f.as_str() {
                "abs" if a.abs() > r => (a.abs(), r),
                "sqrt" if a > r => (a.sqrt(), r / a.sqrt()),
                "exp" => (detmath::exp(a), r * detmath::exp(a + r)),
                // |cosh(z)| >= cos(0.5) throughout this strip.
                "tanh" if r <= 0.5 => (detmath::tanh(a), 2. * r),
                _ => return None,
            }
        }
        _ => return None,
    };
    (value.is_finite() && variation.is_finite()).then_some((value, variation))
}

impl Integral {
    pub(crate) fn new(coefficient: Expr) -> Self {
        let (mut guards, mut rounding) = (Vec::new(), Vec::new());
        knots::thresholds(&coefficient, &mut guards, &mut rounding);
        let mut knots = Vec::new();
        guards.retain(|g| {
            // The comparison operands already supply the actual threshold.
            if matches!(g, Expr::Op(op, ..) if is_comparison(op) || op == "&&" || op == "||") {
                return false;
            }
            if !affine_law(g) {
                return true;
            }
            let (offset, gain) = g.eval(&[0.], 0., 0);
            let root = -offset / gain;
            if root.is_finite() {
                knots.push(root);
            }
            false
        });
        knots::sort_unique(&mut knots);
        let cubic = piecewise_cubic(&coefficient);
        Self {
            coefficient,
            knots,
            guards,
            rounding,
            cubic,
            cells: OnceLock::new(),
            prefixes: OnceLock::new(),
            #[cfg(test)]
            panels: Default::default(),
        }
    }

    pub(crate) fn at(&self, x: f64) -> f64 {
        self.coefficient.value(&[x], 0.)
    }

    pub(crate) fn integrate(&self, x: f64) -> Checked<f64> {
        if !x.is_finite() || !self.at(x).is_finite() {
            return Err(NONFINITE);
        }
        if x == 0. {
            return Ok(0.);
        }
        // Isolating one nonlinear knot can take two visits per mantissa
        // bit. Do not spend the quadrature allowance on root finding.
        let mut crossing_budget = 65_536;
        let (lo, hi) = (x.min(0.), x.max(0.));
        let start = self.knots.partition_point(|&k| k <= lo);
        let end = self.knots.partition_point(|&k| k < hi);
        let mut cuts = self.knots[start..end].to_vec();
        for g in &self.guards {
            crossings(g, false, lo, hi, &mut cuts, &mut crossing_budget)?;
        }
        for g in &self.rounding {
            crossings(g, true, lo, hi, &mut cuts, &mut crossing_budget)?;
        }
        if !self.guards.is_empty() || !self.rounding.is_empty() {
            knots::sort_unique(&mut cuts);
        }
        // Tile from zero in either direction, always in the same order.
        // Completed panels never move when the upper limit changes.
        if x < 0. {
            cuts.reverse();
        }
        let mut a = 0.;
        let mut sum = 0.;
        let mut budget = 4096;
        for b in cuts.into_iter().chain([x]) {
            if a != b {
                sum += if self.cubic {
                    let mid = a.midpoint(b);
                    let h = (b - a) * 0.5;
                    let d = h / 3_f64.sqrt();
                    h * (self.at(mid - d) + self.at(mid + d))
                } else {
                    self.smooth(a, b, &mut budget)?
                };
                a = b;
            }
        }
        sum.is_finite().then_some(sum).ok_or(NONFINITE)
    }

    fn smooth(&self, start: f64, end: f64, budget: &mut usize) -> Checked<f64> {
        // Four mandatory levels on [0,1] and each subsequent octave.
        // Only full cells can be shared across different endpoints.
        let mut sum: f64 = 0.;
        let mut width = 1. / 16.;
        let mut a = start.abs();
        let sign = end.signum();
        let end = end.abs();
        let prefixes = self.prefixes.get_or_init(Default::default);
        let origin = start.copysign(sign).to_bits();
        let initial = *budget;
        let key = |x: f64| (origin, initial, x.to_bits());
        {
            let cache = prefixes.lock().unwrap();
            if let Some(&(_, result, left)) = cache.recent.iter().find(|e| e.0 == key(end)) {
                *budget = left;
                return Ok(result);
            }
            if let Some((&(_, _, bits), &(area, left))) =
                cache.borders.range(key(a)..=key(end)).next_back()
            {
                a = f64::from_bits(bits);
                sum = area;
                *budget = left;
            }
        }
        while a < end {
            while a >= 32. * width {
                width *= 2.;
            }
            let b = (a + width).min(f64::MAX);
            if b > end {
                break;
            }
            sum = self.cell(sign * a, sign * b, sum, budget)?;
            let mut cache = prefixes.lock().unwrap();
            if cache.borders.len() < 512 {
                cache.borders.insert(key(b), (sum, *budget));
            }
            a = b;
        }
        if a < end {
            // The 7-point rule is exact through degree 11. On a disk
            // 32 times the panel radius, Cauchy's estimate bounds the
            // Taylor remainder by variation * 32^-12 / (1 - 1/32).
            // Both the integral and the positive-weight rule applied to
            // that remainder must fit well below the prefix tolerance.
            let length = end - a;
            if sum != 0.
                && analytic_disk(&self.coefficient, sign * a.midpoint(end), 16. * length)
                    .is_some_and(|(_, variation)| length * variation <= sum.abs())
            {
                sum = self.cell(sign * a, sign * end, sum, budget)?;
            } else {
                // Monotonicity alone cannot exclude a steep transition
                // between samples. Keep every remaining panel dyadic.
                while a < end {
                    let mut b = (a + width).min(f64::MAX);
                    while b > end {
                        b = a.midpoint(b);
                    }
                    sum = self.cell(sign * a, sign * b, sum, budget)?;
                    a = b;
                }
            }
        }
        let mut cache = prefixes.lock().unwrap();
        if cache.recent.len() == 8 {
            cache.recent.remove(0);
        }
        cache.recent.push((key(end), sum, *budget));
        Ok(sum)
    }

    fn cell(&self, mut a: f64, b: f64, mut sum: f64, budget: &mut usize) -> Checked<f64> {
        let before = *budget;
        let key = [a.to_bits(), b.to_bits(), sum.to_bits(), before as u64];
        if let Some(cells) = self.cells.get() {
            if let Some(&(result, left)) = cells.lock().unwrap().get(&key) {
                *budget = left;
                return result;
            }
        }
        // A saturated law such as 1 - tanh(x) loses relative accuracy
        // in the tail. Bound its absolute contribution using only
        // completed panels, so the tolerance is independent of end.
        let tolerance = 16. * f64::EPSILON * sum.abs();
        let result = (|| {
            // Even a small power-of-two limit gets a minimum depth.
            if a == 0. {
                for i in 1..16 {
                    let right = b * (i as f64 / 16.);
                    sum += self.panel(a, right, tolerance, budget)?;
                    a = right;
                }
            }
            Ok(sum + self.panel(a, b, tolerance, budget)?)
        })();
        // Avoid allocating for simple laws. Bound storage per law, even
        // across long sweeps. Cache hits consume the same budget as misses.
        if before - *budget >= 32 {
            let mut cells = self.cells.get_or_init(Default::default).lock().unwrap();
            if cells.len() < 512 {
                cells.insert(key, (result, *budget));
            }
        }
        result
    }

    fn panel(&self, a: f64, b: f64, tolerance: f64, budget: &mut usize) -> Checked<f64> {
        *budget = budget.checked_sub(1).ok_or(BUDGET)?;
        #[cfg(test)]
        self.panels
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        // Nested 3/7 Gauss-Kronrod rules use only interior nodes. A value
        // exactly on a jump belongs to the Jacobian, never to either area.
        let mid = a.midpoint(b);
        let h = (b - a) * 0.5;
        let center = self.at(mid);
        let mut left = Bounds::point(center);
        let mut right = left;
        let mut pair = |u: f64| {
            let (l, r) = (self.at(mid - h * u), self.at(mid + h * u));
            left = left.union(Bounds::point(l));
            right = right.union(Bounds::point(r));
            l + r
        };
        let shared = pair((3_f64 / 5.).sqrt());
        let coarse = h * (8. * center + 5. * shared) / 9.;
        let fine = h
            * (0.45091653865847414 * center
                + 0.4013974147759622 * pair(0.43424374934680254)
                + 0.26848808986833344 * shared
                + 0.10465622602646727 * pair(0.9604912687080203));
        if !fine.is_finite() || !coarse.is_finite() {
            return Err(NONFINITE);
        }
        let tolerance = tolerance.max(1e-13 * fine.abs());
        if mid == a || mid == b {
            return Ok(fine);
        }
        // Agreement of both rules on a smooth baseline cannot rule out a
        // narrow peak between nodes. Check the expression's enclosure too.
        if (fine - coarse).abs() <= tolerance {
            let excess = |l: f64, r: f64, samples: Bounds| {
                let span = Bounds::new(l.min(r).next_up(), l.max(r).next_down());
                self.coefficient
                    .bounds(&|_| span, Bounds::point(0.))
                    .map(|r| (r.hi - samples.hi).max(samples.lo - r.lo))
            };
            // Dependency overestimates (e.g. sin² + cos²) shrink with
            // both halves. Compare each half to its own nodes and the
            // center so a slope on the other half cannot hide a peak.
            let range = left.union(right);
            if let Some(extra) = excess(a, b, range) {
                if extra <= 0.03 * (range.hi - range.lo)
                    || h.abs() * extra <= tolerance
                    || excess(a, mid, left)
                        .zip(excess(mid, b, right))
                        .is_some_and(|(l, r)| l.max(r) < 0.875 * extra)
                {
                    return Ok(fine);
                }
            }
        }
        Ok(self.panel(a, mid, tolerance, budget)? + self.panel(mid, b, tolerance, budget)?)
    }
}

// For nonlinear control coordinates, isolate *all* crossings using value
// enclosures. An endpoint sign test can miss an entire narrow conditional.
fn crossings(
    g: &Expr,
    rounding: bool,
    lo: f64,
    hi: f64,
    cuts: &mut Vec<f64>,
    budget: &mut usize,
) -> Checked<()> {
    let mut pending = vec![(lo, hi)];
    while let Some((a, b)) = pending.pop() {
        *budget = budget
            .checked_sub(1)
            .ok_or("storage integral exhausted its crossing budget")?;
        if g.bounds(&|_| Bounds::new(a, b), Bounds::point(0.))
            .is_some_and(|r| r.lo == r.hi || (!rounding && (r.lo > 0. || r.hi < 0.)))
        {
            continue;
        }
        let mid = a.midpoint(b);
        if mid == a || mid == b {
            if mid > lo && mid < hi {
                cuts.push(mid);
            }
        } else {
            pending.extend([(a, mid), (mid, b)]);
        }
    }
    Ok(())
}

#[test]
fn issue_1406_smooth_laws_have_bounds_and_integrate_within_budget() -> crate::Result<()> {
    let v = 0.75_f64;
    let log_area = (1. + v) * detmath::log1p(v) - v;
    let asin_area = v * detmath::asin(v) + (1. - v * v).sqrt() - 1.;
    let atan_area = v * detmath::atan(v) - 0.5 * detmath::log1p(v * v);
    // Choose monotone intervals so the endpoint values give exact bounds.
    for (law, expected) in [
        (
            "2p/(1-x/0.9)^0.4",
            3e-12 * (1. - detmath::pow(1. - v / 0.9, 0.6)),
        ),
        ("sqrt(1+x)", (detmath::pow(1. + v, 1.5) - 1.) * 2. / 3.),
        ("pow(x,2)", v.powi(3) / 3.),
        ("pwr(-x,2)", v.powi(3) / 3.),
        ("pwrs(-x,2)", -v.powi(3) / 3.),
        (
            "hypot(x,1)",
            0.5 * (v * detmath::hypot(v, 1.) + detmath::asinh(v)),
        ),
        ("exp(x)", detmath::expm1(v)),
        ("ln(1+x)", log_area),
        ("log(1+x)", log_area),
        ("log10(1+x)", log_area / std::f64::consts::LN_10),
        ("sin(x)", 1. - detmath::cos(v)),
        ("cos(x)", detmath::sin(v)),
        ("tan(x)", -detmath::log(detmath::cos(v))),
        ("asin(x)", asin_area),
        ("acos(x)", v * std::f64::consts::FRAC_PI_2 - asin_area),
        ("atan(x)", atan_area),
        ("atan2(x,1)", atan_area),
        ("sinh(x)", detmath::cosh(v) - 1.),
        ("cosh(x)", detmath::sinh(v)),
        ("tanh(x)", detmath::log(detmath::cosh(v))),
        ("abs(-x)", 0.5 * v * v),
        ("uramp(x)", 0.5 * v * v),
        ("min(x,1)", 0.5 * v * v),
        ("max(x,0)", 0.5 * v * v),
        ("limit(x,-1,1)", 0.5 * v * v),
    ] {
        let mut coefficient = Expr::parse(law)?;
        coefficient.bind(&mut |_| Ok(Expr::Input(0)))?;
        let bounds = coefficient
            .bounds(&|_| Bounds::new(0., v), Bounds::point(0.))
            .unwrap_or_else(|| panic!("missing bounds for {law}"));
        let integral = Integral::new(coefficient);
        let endpoints = Bounds::hull(integral.at(0.), integral.at(v));
        assert_eq!(bounds.lo, endpoints.lo, "{law}");
        assert_eq!(bounds.hi, endpoints.hi, "{law}");
        let area = integral
            .integrate(v)
            .unwrap_or_else(|e| panic!("{law}: {e}"));
        assert!(
            (area - expected).abs() <= 1e-12 * expected.abs(),
            "{law}: {area}"
        );
    }
    Ok(())
}

#[test]
fn issue_1406_retried_panels_preserve_the_quadrature_budget() -> crate::Result<()> {
    let mut coefficient = Expr::parse("2+sin(1meg*x)")?;
    coefficient.bind(&mut |_| Ok(Expr::Input(0)))?;
    let law = Integral::new(coefficient.clone());
    let fingerprint = format!("{law:?}");
    for x in [1., 1e-6, -1e-6, 0.5, 1e-6] {
        let cold = Integral::new(coefficient.clone()).integrate(x);
        assert_eq!(cold.is_ok(), x.abs() < 0.5);
        assert_eq!(law.integrate(x), cold);
    }
    assert_eq!(format!("{law:?}"), fingerprint);
    Ok(())
}

#[test]
fn fixed_panels_preserve_narrow_peaks_and_endpoint_slopes() -> crate::Result<()> {
    for (law, area) in [
        ("pwl(x,0,1,0.28,1,0.38,2,0.49,1,5,1)", 0.105),
        ("if(abs(x-0.1234)<1u,2,1)", 2e-6),
        (
            "exp(-((x-0.34722)/0.0001)^2)+1",
            1e-4 * std::f64::consts::PI.sqrt(),
        ),
    ] {
        let mut f = Expr::parse(law)?;
        f.bind(&mut |_| Ok(Expr::Input(0)))?;
        f.compile_pwl();
        let q = Expr::Integral(Integral::new(f).into(), Box::new(Expr::Input(0)));
        for x in [0.5, 1.5, 1.77, 2., 2.5, 5.] {
            let (charge, slope) = q.eval(&[x], 0., 0);
            assert!((charge - x - area).abs() < 1e-13, "{law} at {x}: {charge}");
            let dq = q.value(&[x + 1e-5], 0.) - q.value(&[x - 1e-5], 0.);
            assert!((dq / 2e-5 - slope).abs() < 1e-9, "{law} at {x}");
        }
    }
    Ok(())
}

#[test]
fn issue_2389_steep_capacitance_preserves_charge_across_the_tail() -> crate::Result<()> {
    let mut coefficient = Expr::parse("1n*sqrt(1/(1+3*exp(8000*(x-0.0859375))))")?;
    coefficient.bind(&mut |_| Ok(Expr::Input(0)))?;
    let law = Integral::new(coefficient);
    // The transition falls on the midpoint of the partial cell. Both
    // quadrature rules can agree on the wrong area by symmetry.
    let v = 0.109375;
    let primitive = |x: f64| {
        -1e-9 / 4000. * detmath::asinh(detmath::exp(4000. * (0.0859375 - x)) / 3_f64.sqrt())
    };
    let charge = law.integrate(v)?;
    for x in [v, v - 1e-10, v + 1e-10] {
        let expected = primitive(x) - primitive(0.);
        let q = law.integrate(x)?;
        assert!((q - expected).abs() < 1e-23, "Q({x}) = {q} vs {expected}");
        assert!((q - charge).abs() < 1e-23, "Q({x}) = {q} vs {charge}");
    }
    Ok(())
}

#[test]
fn issue_2389_sweeps_reuse_borders_with_the_cold_sum_and_budget() -> crate::Result<()> {
    use std::sync::atomic::Ordering::Relaxed;

    for expr in [
        "40p+2n/sqrt(1+abs(x)/5)",
        "100p+1n*exp(-x/50)",
        "2n+1n*tanh(x/50)",
    ] {
        let mut coefficient = Expr::parse(expr)?;
        coefficient.bind(&mut |_| Ok(Expr::Input(0)))?;
        let law = Integral::new(coefficient.clone());
        // Visit one new full cell per evaluation. Work over the entire
        // sweep must equal one cold integration, including adaptive splits.
        let mut x = 0.;
        let mut width = 1. / 16.;
        for i in 1..=160 {
            if x >= 32. * width {
                width *= 2.;
            }
            x += width;
            let area = law.integrate(x)?;
            if i == 80 || i == 160 {
                let cold = Integral::new(coefficient.clone());
                assert_eq!(area.to_bits(), cold.integrate(x)?.to_bits());
                assert_eq!(
                    law.panels.load(Relaxed),
                    cold.panels.load(Relaxed),
                    "{expr}"
                );
            }
        }
        let count = law.panels.load(Relaxed);
        for x in [400., 320., 128., 96., 4., 1.] {
            law.integrate(x)?;
        }
        assert_eq!(law.panels.load(Relaxed), count);
        // A short, well-resolved tail just beyond a cached border needs
        // one adaptive panel, regardless of the endpoint's bit pattern.
        law.integrate(400.21)?;
        assert_eq!(law.panels.load(Relaxed), count + 1, "{expr}");
        // Neither partial tails nor the opposite polarity can seed an
        // unrelated sum. A hit must debit the original number of panels.
        for x in [400.21, -400.21, 400.19, 400.22, -0.003, 400.21] {
            let cold = Integral::new(coefficient.clone());
            let mut left = 4096;
            let mut expected = left;
            assert_eq!(
                law.smooth(0., x, &mut left)?.to_bits(),
                cold.smooth(0., x, &mut expected)?.to_bits()
            );
            assert_eq!(left, expected);
            assert_eq!(law.smooth(0., x, &mut 1), Err(BUDGET));
        }
    }
    Ok(())
}
