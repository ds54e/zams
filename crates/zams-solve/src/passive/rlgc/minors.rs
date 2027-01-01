//! Exact signs of small binary64 minors. Common length and impedance factors
//! are applied exactly to each degree. Separate positive and negative sums
//! preserve cancellation at a semidefinite boundary.
use super::{Matrix, C};
use crate::detmath;

#[derive(Clone, Copy)]
struct Product {
    limbs: [u64; 8],
    exponent: i32,
    negative: bool,
}

impl Product {
    const ONE: Self = Self {
        limbs: [1, 0, 0, 0, 0, 0, 0, 0],
        exponent: 0,
        negative: false,
    };

    fn times(mut self, x: f64) -> Self {
        let bits = x.to_bits();
        let exp = ((bits >> 52) & 0x7ff) as i32;
        let fraction = bits & ((1 << 52) - 1);
        let significand = fraction | (u64::from(exp != 0) << 52);
        self.exponent += exp.max(1) - 1075;
        self.negative ^= x.is_sign_negative();
        let mut carry = 0;
        for limb in &mut self.limbs {
            let value = u128::from(*limb) * u128::from(significand) + carry;
            *limb = value as u64;
            carry = value >> 64;
        }
        self
    }
}

// Four matrix entries and four scale factors can reach bit -8592.
// The upper end includes carries from summing all determinant terms.
const BASE: i32 = -8592;
type Magnitude = [u64; 264];

fn accumulate(total: &mut Magnitude, product: Product) {
    let shift = (product.exponent - BASE) as usize;
    let mut i = shift / 64;
    let mut carry = 0;
    for limb in product.limbs {
        let sum = (u128::from(limb) << (shift % 64)) + u128::from(total[i]) + carry;
        total[i] = sum as u64;
        carry = sum >> 64;
        i += 1;
    }
    while carry != 0 {
        let sum = u128::from(total[i]) + carry;
        total[i] = sum as u64;
        carry = sum >> 64;
        i += 1;
    }
}

// Return a signed significand and a binary exponent. The sign is exact,
// and rounding to floating point takes place only after all cancellation.
fn minor(
    a: &[f64],
    n: usize,
    rows: usize,
    cols: usize,
    identity: usize,
    scale: Option<(f64, f64)>,
) -> (f64, i32) {
    struct Sum<'a> {
        a: &'a [f64],
        n: usize,
        identity: usize,
        scale: Option<(f64, f64)>,
        pos: Magnitude,
        neg: Magnitude,
    }
    impl Sum<'_> {
        fn expand(&mut self, rows: usize, cols: usize, degree: usize, mut term: Product) {
            if rows == 0 {
                // Put determinant and cofactors over the same denominator.
                // A degree-d term in R gets length^d (2 Zref)^(n-d).
                if let Some((length, zref)) = self.scale {
                    for _ in 0..degree {
                        term = term.times(length);
                    }
                    for _ in degree..self.n {
                        term = term.times(zref);
                        term.exponent += 1;
                    }
                }
                accumulate(
                    if term.negative {
                        &mut self.neg
                    } else {
                        &mut self.pos
                    },
                    term,
                );
                return;
            }
            let i = rows.trailing_zeros() as usize;
            let rows = rows & (rows - 1);
            let mut remaining = cols;
            while remaining != 0 {
                let j = remaining.trailing_zeros() as usize;
                let next = cols ^ (1 << j);
                let x = self.a[i * self.n + j];
                if x != 0. {
                    self.expand(rows, next, degree + 1, term.times(x));
                }
                // Expand the identity term separately, even when 1 + a_ii
                // would round back to a_ii.
                if i == j && self.identity & (1 << i) != 0 {
                    self.expand(rows, next, degree, term);
                }
                term.negative = !term.negative;
                remaining &= remaining - 1;
            }
        }
    }
    let mut sum = Sum {
        a,
        n,
        identity,
        scale,
        pos: [0; 264],
        neg: [0; 264],
    };
    sum.expand(rows, cols, 0, Product::ONE);
    difference(sum.pos, sum.neg)
}

fn difference(mut pos: Magnitude, mut neg: Magnitude) -> (f64, i32) {
    let negative = pos.iter().rev().cmp(neg.iter().rev()).is_lt();
    if negative {
        std::mem::swap(&mut pos, &mut neg);
    }
    let mut borrow = false;
    for (p, q) in pos.iter_mut().zip(neg) {
        let (diff, b1) = p.overflowing_sub(q);
        let (diff, b2) = diff.overflowing_sub(u64::from(borrow));
        *p = diff;
        borrow = b1 || b2;
    }
    let Some(i) = pos.iter().rposition(|v| *v != 0) else {
        return (0., 0);
    };
    let lower = if i > 0 {
        pos[i - 1] as f64 * detmath::powi(2_f64, -64)
    } else {
        0.
    };
    let value = pos[i] as f64 + lower;
    (if negative { -value } else { value }, BASE + 64 * i as i32)
}

// For a PSD matrix its rank is the largest positive principal minor order.
pub(super) fn rank(a: &[f64], n: usize) -> usize {
    (1usize..1 << n)
        .filter(|&mask| minor(a, n, mask, mask, 0, None).0 > 0.)
        .map(|mask| mask.count_ones() as usize)
        .max()
        .unwrap_or(0)
}

// Accumulate the quadratic form of the actual binary64 transformer column
// before rounding. A rounded intermediate A*b can destroy all weak-mode bits.
pub(super) fn quadratic(a: &[f64], b: &[f64]) -> (f64, i32) {
    let mut pos = [0; 264];
    let mut neg = [0; 264];
    for (row, &x) in a.chunks_exact(b.len()).zip(b) {
        for (&v, &y) in row.iter().zip(b) {
            if x != 0. && v != 0. && y != 0. {
                let term = Product::ONE.times(x).times(v).times(y);
                accumulate(if term.negative { &mut neg } else { &mut pos }, term);
            }
        }
    }
    difference(pos, neg)
}

pub(super) fn definite(a: &[f64], n: usize, strict: bool) -> bool {
    // Sylvester's criterion uses leading minors for positive definiteness,
    // and all principal minors for positive semidefiniteness.
    (1usize..1 << n).all(|mask| {
        if mask.is_power_of_two() || (strict && mask & (mask + 1) != 0) {
            return true; // Caller has already checked the diagonal.
        }
        let sign = minor(a, n, mask, mask, 0, None).0;
        if strict {
            sign > 0.
        } else {
            sign >= 0.
        }
    })
}

// For a pure series resistance A = length * R / (2 Zref), T = (I+A)^-1
// and Rscatter = I-T. Cofactors retain the identity on the nullspace of A.
pub(super) fn series_dc(a: &[f64], n: usize, length: f64, zref: f64) -> (Matrix, Matrix) {
    let all = (1 << n) - 1;
    let scaled_minor =
        |rows, cols, identity| minor(a, n, rows, cols, identity, Some((length, zref)));
    let (det, exp) = scaled_minor(all, all, all);
    let ratio = |(v, e): (f64, i32)| {
        // Split very small powers to preserve a representable subnormal.
        if v == 0. {
            return 0.;
        }
        let shift = e - exp;
        ((v / det) * detmath::powi(2_f64, shift.max(-1022)))
            * detmath::powi(2_f64, (shift + 1022).min(0))
    };
    let (mut r, mut t) = (Matrix::default(), Matrix::default());
    for i in 0..n {
        for j in i..n {
            let cofactor = scaled_minor(all ^ (1 << i), all ^ (1 << j), all);
            let transmission = ratio(cofactor) * if (i + j) % 2 == 0 { 1. } else { -1. };
            let reflection = if i == j {
                ratio(scaled_minor(all, all, all ^ (1 << i)))
            } else {
                -transmission
            };
            t[i][j] = C::new(transmission, 0.);
            t[j][i] = t[i][j];
            r[i][j] = C::new(reflection, 0.);
            r[j][i] = r[i][j];
        }
    }
    (r, t)
}
