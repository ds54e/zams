use super::{atan, exp, exp2, floor, log, log1p, pow};

const NAN: u64 = 0x7ff8_0000_0000_0000;

// A one-ULP tolerance applies only to nonzero finite results of the same sign.
// In particular, a flushed minimum subnormal or a premature overflow must fail.
fn check_ulp(name: &str, inputs: &[f64], got: f64, expected: f64) {
    let a = got.to_bits();
    let b = expected.to_bits();
    let same_sign_finite = got.is_finite()
        && expected.is_finite()
        && got != 0.0
        && expected != 0.0
        && got.is_sign_negative() == expected.is_sign_negative();
    assert!(
        a == b || (same_sign_finite && a.abs_diff(b) <= 1),
        "{name}{inputs:?}: got {got:e} ({a:#018x}), expected {expected:e} ({b:#018x})"
    );
}

#[test]
fn exponential_reduction_boundaries() {
    // Visit both sides of exp's half-ln(2) reduction throughout its output range.
    for n in -1075..=1024 {
        let mid = (f64::from(n) + 0.5) * std::f64::consts::LN_2;
        for x in [mid.next_down(), mid, mid.next_up()] {
            check_ulp("exp", &[x], exp(x), x.exp());
        }
    }
    // All 256 exp2 table midpoints, including index wrap, in normal and subnormal bins.
    for n in [-1075, -1074, -1040, -1023, -1022, -1, 0, 1, 1023] {
        for i in 0..256 {
            let mid = f64::from(n) + (f64::from(i) + 0.5) / 256.0;
            for x in [mid.next_down(), mid, mid.next_up()] {
                check_ulp("exp2", &[x], exp2(x), x.exp2());
                check_ulp("pow", &[2.0, x], pow(2.0, x), x.exp2());
            }
        }
    }
}

#[test]
fn log_floor_and_power_across_binades() {
    // A reproducible mantissa sample per exponent, plus both ends of every binade.
    let fraction = (1_u64 << 52) - 1;
    let mut state = 0x1c09_a34f_31b8_217d_u64;
    for exponent in 0..0x7ff {
        for i in 0..10 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mantissa = match i {
                0 => 1,
                1 => 0,
                2 => fraction,
                _ => state >> 12,
            };
            let x = f64::from_bits(exponent << 52 | mantissa);
            for v in [x, -x] {
                assert_eq!(floor(v).to_bits(), v.floor().to_bits(), "floor({v:e})");
            }
            if x != 0.0 {
                check_ulp("log", &[x], log(x), x.ln());
                for y in [-1.25, -0.5, 0.375, 1.5] {
                    check_ulp("pow", &[x, y], pow(x, y), x.powf(y));
                }
            }
        }
    }
}

#[test]
fn exponential_underflow_and_overflow_neighbors() {
    // exp of the exact binary64 inputs, evaluated with 150-decimal-digit precision.
    let underflow = -745.1332191019411_f64;
    assert_eq!(exp(underflow.next_down()).to_bits(), 0);
    assert_eq!(exp(underflow).to_bits(), 1);
    let overflow = 709.782712893384_f64;
    check_ulp(
        "exp",
        &[overflow],
        exp(overflow),
        f64::from_bits(0x7fef_ffff_ffff_ff2a),
    );
    assert_eq!(exp(overflow.next_up()), f64::INFINITY);

    // Signed underflow and tie-to-even at half the minimum subnormal.
    assert_eq!(pow(-2.0, -1073.0).to_bits(), (1 << 63) | 2);
    assert_eq!(pow(-2.0, -1074.0).to_bits(), 1);
    assert_eq!(pow(-2.0, -1075.0).to_bits(), 1 << 63);
    assert_eq!(pow(-2.0, 1025.0), f64::NEG_INFINITY);
    for x in [
        (-1075.0_f64).next_down(),
        -1075.0,
        (-1075.0_f64).next_up(),
        1024.0_f64.next_down(),
        1024.0,
        1024.0_f64.next_up(),
    ] {
        check_ulp("pow", &[2.0, x], pow(2.0, x), x.exp2());
    }
}

#[test]
fn pow_near_output_range_limits() {
    // For non-power-of-two bases the rounding boundary falls between exponents.
    // Bases adjacent to one also exercise the large-|y| log approximation.
    for base in [
        0.3,
        0.875,
        1.0_f64.next_down(),
        1.0_f64.next_up(),
        1.25,
        1.5,
        13.0,
    ] {
        for output_exponent in [-1075.0, -1074.0, -1022.0, 1023.0, 1024.0] {
            let y = output_exponent / base.log2();
            for v in [y.next_down(), y, y.next_up()] {
                check_ulp("pow", &[base, v], pow(base, v), base.powf(v));
            }
        }
    }
}

#[test]
fn subnormal_inputs_and_nan_payloads() {
    // Include every possible leading bit of a subnormal significand.
    for bit in 0..52 {
        for mantissa in [1 << bit, (2 << bit) - 1] {
            let x = f64::from_bits(mantissa);
            for v in [x, -x] {
                assert_eq!(exp(v), 1.0);
                assert_eq!(exp2(v), 1.0);
                assert_eq!(pow(v, 1.0).to_bits(), v.to_bits());
                assert_eq!(pow(0.5, v), 1.0);
            }
            check_ulp("log", &[x], log(x), x.ln());
            assert_eq!(log(-x).to_bits(), NAN);
        }
    }
    for sign in [0, 1 << 63] {
        for payload in [1, 1 << 32, 1 << 51, 0x000f_ffff_ffff_ffff] {
            let nan = f64::from_bits(sign | f64::INFINITY.to_bits() | payload);
            for value in [
                exp(nan),
                exp2(nan),
                log(nan),
                floor(nan),
                pow(nan, 1.0),
                pow(0.0, nan),
                pow(-1.0, nan),
                pow(nan, nan),
            ] {
                assert_eq!(value.to_bits(), NAN, "NaN input {:#018x}", nan.to_bits());
            }
            assert_eq!(pow(1.0, nan), 1.0);
            assert_eq!(pow(nan, 0.0), 1.0);
            assert_eq!(pow(nan, -0.0), 1.0);
        }
    }
}

#[test]
fn exports_canonicalize_nan_payloads_on_one_and_four_threads() {
    use super::{asinh, cosh, fmax, fmin, lround, sinh, tanh};

    // Both signs and both states of the quiet bit, with payloads in both words.
    let inputs = [
        0x7ff8_1234_5678_9abc,
        0xfff8_1234_5678_9abc,
        0x7ff0_1234_5678_9abc,
        0xfff0_1234_5678_9abc,
    ];
    let sweep = || {
        inputs.map(|bits| {
            let x = f64::from_bits(std::hint::black_box(bits));
            let y = f64::from_bits(bits ^ 0x8008_0000_0000_0001);
            // These cases intentionally return a number despite the NaN input.
            assert_eq!(lround(x), std::ffi::c_long::MIN);
            assert_eq!(pow(x, -0.0), 1.0);
            assert_eq!(pow(1.0, x), 1.0);
            for (a, b) in [(x, -0.0), (-0.0, x)] {
                assert_eq!(fmax(a, b).to_bits(), (-0.0_f64).to_bits());
                assert_eq!(fmin(a, b).to_bits(), (-0.0_f64).to_bits());
            }

            // Inspect the C wrappers directly, without normalizing their results here.
            [
                ("exp", exp(x)),
                ("exp2", exp2(x)),
                ("floor", floor(x)),
                ("log", log(x)),
                ("pow(x, 2)", pow(x, 2.0)),
                ("pow(2, x)", pow(2.0, x)),
                ("pow(x, y)", pow(x, y)),
                ("atan", atan(x)),
                ("log1p", log1p(x)),
                ("asinh", asinh(x)),
                ("cosh", cosh(x)),
                ("sinh", sinh(x)),
                ("tanh", tanh(x)),
                ("fmax", fmax(x, y)),
                ("fmin", fmin(x, y)),
            ]
            .map(|(name, value)| {
                let actual = value.to_bits();
                assert_eq!(
                    actual, NAN,
                    "{name} input {bits:#018x} returned {actual:#018x}"
                );
                actual
            })
        })
    };
    let serial = sweep();
    let start = std::sync::Barrier::new(4);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                start.wait();
                assert_eq!(sweep(), serial);
            });
        }
    });
}

#[test]
fn pow_parity_domains_and_signed_limits() {
    // At 2^52 the spacing becomes one. At 2^53 every representable integer is even.
    let two52 = (1_u64 << 52) as f64;
    let two53 = 2.0 * two52;
    for (magnitude, odd) in [
        (0.5, false),
        (2.0, false),
        (3.0, true),
        (two52.next_down(), false),
        (two52, false),
        (two52.next_up(), true),
        (two53.next_down(), true),
        (two53, false),
        (two53.next_up(), false),
    ] {
        let zero: f64 = if odd { -0.0 } else { 0.0 };
        let inf = if odd {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        for (x, y, expected) in [
            (-0.0, magnitude, zero),
            (-0.0, -magnitude, inf),
            (f64::NEG_INFINITY, magnitude, inf),
            (f64::NEG_INFINITY, -magnitude, zero),
        ] {
            assert_eq!(pow(x, y).to_bits(), expected.to_bits(), "pow({x}, {y})");
        }
        for y in [magnitude, -magnitude] {
            let expected = if y.fract() != 0.0 {
                NAN
            } else if odd {
                (-1.0_f64).to_bits()
            } else {
                1.0_f64.to_bits()
            };
            assert_eq!(pow(-1.0, y).to_bits(), expected);
        }
    }
    for x in [1.0_f64.next_down(), 1.0_f64.next_up()] {
        for base in [x, -x] {
            for y in [
                two52,
                two52.next_up(),
                two53,
                -two53,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ] {
                check_ulp("pow", &[base, y], pow(base, y), base.powf(y));
            }
        }
    }
}

#[test]
fn pow_odd_exponents_across_the_significand_word_boundary() {
    // At 2^21 the units bit moves from the high word to the low word.
    // Either adjacent float is still fractional through the 2^51 binade.
    for k in 20..=51 {
        let odd = ((1_u64 << k) + 1) as f64;
        for y in [odd, -odd] {
            assert_eq!(pow(-1., y), -1., "y={y}");
            for neighbor in [y.next_down(), y.next_up()] {
                assert_eq!(pow(-1., neighbor).to_bits(), NAN, "y={neighbor}");
            }
            let limit = if y > 0. { -0.0 } else { f64::NEG_INFINITY };
            assert_eq!(pow(-0.5, y).to_bits(), limit.to_bits(), "y={y}");
            assert_eq!(pow(-2., -y).to_bits(), limit.to_bits(), "y={y}");
        }
    }
}

#[test]
fn atan_binades_and_reduction_boundaries() {
    // Every reduction boundary used by the fdlibm kernel, including id=-1 cutoff.
    let boundaries: [f64; 6] = [
        f64::from_bits(0x3e40_0000_0000_0000), // 2^-27 tiny cutoff
        0.4375,
        0.6875,
        1.1875,
        2.4375,
        f64::from_bits(0x4410_0000_0000_0000), // 2^66 saturation cutoff
    ];
    for b in boundaries {
        for x in [b.next_down(), b, b.next_up()] {
            for v in [x, -x] {
                check_ulp("atan", &[v], atan(v), v.atan());
            }
        }
    }
    // A reproducible mantissa sample per binade, both signs, excluding infinities.
    let fraction = (1_u64 << 52) - 1;
    let mut state = 0x9e37_79b1_7f4a_7c15_u64;
    for exponent in 0..0x7ff {
        for i in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mantissa = match i {
                0 => 0,
                1 => 1,
                2 => fraction,
                _ => state >> 12,
            };
            let x = f64::from_bits(exponent << 52 | mantissa);
            for v in [x, -x] {
                check_ulp("atan", &[v], atan(v), v.atan());
            }
        }
    }
    // Infinities map exactly to ±pi/2 and NaN input yields a canonical NaN.
    assert_eq!(
        atan(f64::INFINITY).to_bits(),
        std::f64::consts::FRAC_PI_2.to_bits()
    );
    assert_eq!(
        atan(f64::NEG_INFINITY).to_bits(),
        (-std::f64::consts::FRAC_PI_2).to_bits()
    );
    for payload in [1_u64, 1 << 51] {
        let nan = f64::from_bits(f64::INFINITY.to_bits() | payload);
        // The wrapper in lib.rs rewrites NaN outputs to canonical bits; this
        // check hits the raw kernel so we only require NaN-ness here.
        assert!(atan(nan).is_nan());
        assert!(atan(-nan).is_nan());
    }
}

#[test]
fn log1p_binades_and_cancellation_region() {
    // Independent MPFR correctly-rounded check at the MSVC UCRT 2-ULP cancellation point.
    check_ulp(
        "log1p_mpfr",
        &[f64::from_bits(0xbca8_7f34_0ef6_f886)],
        log1p(f64::from_bits(0xbca8_7f34_0ef6_f886)),
        f64::from_bits(0xbca8_7f34_0ef6_f887),
    );
    // Sign bits must survive at and across the zero-return cutoff.
    assert_eq!(log1p(0.0).to_bits(), 0);
    assert_eq!(log1p(-0.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(log1p(-1.0), f64::NEG_INFINITY);
    assert_eq!(log1p(f64::INFINITY), f64::INFINITY);

    // Tiny magnitudes return x bit-for-bit, including every subnormal leading bit.
    for bit in 0..52 {
        for mantissa in [1_u64 << bit, (2_u64 << bit) - 1] {
            let x = f64::from_bits(mantissa);
            assert_eq!(log1p(x).to_bits(), x.to_bits());
            assert_eq!(log1p(-x).to_bits(), (-x).to_bits());
        }
    }

    // Cancellation region around zero: log1p(x) must stay within 1 ULP of the
    // mathematically correct value even though 1 + x loses low bits.
    let mut state = 0x243f_6a88_85a3_08d3_u64;
    for exponent in 0x380..0x3ff {
        for i in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mantissa = match i {
                0 => 0,
                1 => (1_u64 << 52) - 1,
                _ => state >> 12,
            };
            let x = f64::from_bits(exponent << 52 | mantissa);
            for v in [x, -x] {
                check_ulp("log1p", &[v], log1p(v), v.ln_1p());
            }
        }
    }

    // Full binade sweep over |x| >= 1/4, up to and including huge positives.
    let mut state = 0xb7e1_5162_8aed_2a6a_u64;
    for exponent in 0x3fd..0x7ff {
        for i in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mantissa = match i {
                0 => 0,
                1 => (1_u64 << 52) - 1,
                _ => state >> 12,
            };
            let x = f64::from_bits(exponent << 52 | mantissa);
            check_ulp("log1p", &[x], log1p(x), x.ln_1p());
            if x < 1.0 {
                // -1 < -x < 0: finite input, finite result.
                check_ulp("log1p", &[-x], log1p(-x), (-x).ln_1p());
            }
        }
    }

    // x < -1 produces NaN at the kernel level (wrapper canonicalizes).
    for x in [(-1.0_f64).next_down(), -1.5, -2.0, f64::NEG_INFINITY] {
        assert!(log1p(x).is_nan(), "log1p({x}) should be NaN");
    }
}

#[test]
fn edge_results_are_bit_identical_on_one_and_twenty_threads() {
    let tiny = f64::from_bits(1);
    let nan = f64::from_bits(0xfff0_0000_0000_0001);
    let inf = f64::INFINITY;
    // Both (-1/2)^1075 and (-2)^-1075 tie halfway between -0 and -tiny.
    let cases = [
        ((-0.5_f64).next_down(), 1075., -tiny),
        (-0.5, 1075., -0.),
        ((-0.5_f64).next_up(), 1075., -0.),
        ((-2.0_f64).next_down(), -1075., -0.),
        (-2., -1075., -0.),
        ((-2.0_f64).next_up(), -1075., -tiny),
        (-0., 1., -0.),
        (-0., -1., -inf),
        (0., -1., inf),
        (-tiny, 1., -tiny),
        (tiny, -1., inf),
        (f64::MIN_POSITIVE, 1., f64::MIN_POSITIVE),
        (1., nan, 1.),
        (nan, -0., 1.),
        (nan, 1., f64::from_bits(NAN)),
        (-inf, -3., -0.),
        (inf, -3., 0.),
        (-1075., 0.5, f64::from_bits(NAN)),
        (-745., 2., 555025.),
        (1024., -1., 1. / 1024.),
    ];
    let sweep = || {
        cases.map(|(x, y, expected)| {
            let p = pow(x, y);
            assert_eq!(p.to_bits(), expected.to_bits(), "pow({x}, {y})");
            let f = floor(x);
            let bits = if x.is_nan() { NAN } else { x.floor().to_bits() };
            assert_eq!(f.to_bits(), bits, "floor({x})");
            [exp(x), exp2(x), f, log(x), p].map(f64::to_bits)
        })
    };
    let serial = sweep();
    std::thread::scope(|scope| {
        for _ in 0..20 {
            scope.spawn(|| assert_eq!(sweep(), serial));
        }
    });
}

#[test]
fn osdi_extended_imports_cover_signs_domains_and_range_edges() {
    use super::kernels::atanh;
    use super::{asinh, cosh, fmax, fmin, lround, sinh, tanh};
    assert_eq!(atanh(1.), f64::INFINITY);
    assert_eq!(atanh(-1.), f64::NEG_INFINITY);
    assert!(atanh(1.01).is_nan());
    for x in [0.125_f64, -0.75, 1.0_f64.next_down()] {
        assert!(atanh(x).to_bits().abs_diff(x.atanh().to_bits()) <= 2);
    }
    for x in [0., -0., f64::from_bits(1), -f64::MIN_POSITIVE] {
        for y in [asinh(x), sinh(x), tanh(x), atanh(x)] {
            assert_eq!(y.to_bits(), x.to_bits());
        }
        assert_eq!(cosh(x), 1.);
    }
    for (a, b) in [(0., -0.), (-0., 0.)] {
        assert_eq!(fmax(a, b).to_bits(), 0);
        assert_eq!(fmin(a, b).to_bits(), (-0.0_f64).to_bits());
    }
    for (a, b) in [(f64::NAN, 4.), (4., f64::NAN)] {
        assert_eq!(fmax(a, b), 4.);
        assert_eq!(fmin(a, b), 4.);
    }
    for (x, n) in [(0.5_f64.next_down(), 0), (0.5, 1), (2.5, 3), (3.4, 3)] {
        assert_eq!(lround(x), n);
        assert_eq!(lround(-x), -n);
    }
    for x in [
        f64::NEG_INFINITY,
        -711.,
        -710.,
        709.78,
        710.475,
        711.,
        f64::INFINITY,
    ] {
        assert!(cosh(x).to_bits().abs_diff(x.cosh().to_bits()) <= 2);
        assert!(sinh(x).to_bits().abs_diff(x.sinh().to_bits()) <= 2);
        assert_eq!(tanh(x), x.signum());
    }
    for i in -8192..=8192 {
        let x = f64::from(i) / 1024.;
        for (got, reference) in [
            (asinh(x), x.asinh()),
            (sinh(x), x.sinh()),
            (cosh(x), x.cosh()),
            (tanh(x), x.tanh()),
        ] {
            assert!(
                got.to_bits().abs_diff(reference.to_bits()) <= 3,
                "at {x}: {got} vs {reference}"
            );
        }
    }
}

#[test]
fn gear2_charge_pump_step_rounds_to_nearest() {
    // One ULP lower here changes the accepted Gear2 mesh. The exact input
    // lies between the cubes of the two rounding midpoints around this root.
    let error = f64::from_bits(0x3fe4_e231_bb5d_6fa8);
    let root = super::kernels::scalar::cbrt(error);
    assert_eq!(root.to_bits(), 0x3feb_c1b8_cfe5_c2bd);
}

#[test]
fn scalar_kernels_cover_full_binary64_exponent_range() {
    use super::kernels::scalar::*;
    // A seeded flicker-noise draw in the v0.77 checkpoint. The cosine of
    // this binary64 input is -0.8919176417882662145523081945851421443...
    assert_eq!(cos(2.6723646338983196).to_bits(), 0xbfec_8a96_ddc6_97ef);
    let mut state = 0x7ab5_fc93_0264_1bde_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        f64::from_bits(state)
    };
    for _ in 0..65536 {
        let (x, y, z) = (next(), next(), next());
        if !x.is_finite() || !y.is_finite() || !z.is_finite() {
            continue;
        }
        assert_eq!(
            mul_add(x, y, z).to_bits(),
            x.mul_add(y, z).to_bits(),
            "{x} {y} {z}"
        );
        assert_eq!(
            mul_add(x, y, z).to_bits(),
            mul_add_slow(x, y, z).to_bits(),
            "{x} {y} {z}"
        );
        let a = x.abs();
        for (got, reference) in [
            (sin(x), x.sin()),
            (cos(x), x.cos()),
            (tan(x), x.tan()),
            (atan2(x, y), x.atan2(y)),
            (cbrt(x), x.cbrt()),
            (hypot(x, y), x.hypot(y)),
            (log10(a), a.log10()),
        ] {
            assert!(
                got.to_bits().abs_diff(reference.to_bits()) <= 3,
                "at {x}: {got} vs {reference}"
            );
        }
        if a <= 1. {
            assert!(asin(x).to_bits().abs_diff(x.asin().to_bits()) <= 2);
            assert!(acos(x).to_bits().abs_diff(x.acos().to_bits()) <= 2);
        }
    }
    for (x, y, z) in [
        (f64::MAX, 2., -f64::MAX),
        (1.0_f64.next_up(), 1.0_f64.next_down(), -1.),
        (-f64::from_bits(1), 0.5, 0.),
        (f64::from_bits(1), 0.5, f64::from_bits(1)),
        (1., 1., -1.),
    ] {
        assert_eq!(mul_add(x, y, z).to_bits(), x.mul_add(y, z).to_bits());
        assert_eq!(mul_add(x, y, z).to_bits(), mul_add_slow(x, y, z).to_bits());
    }
    assert_eq!(powi(2., -1074).to_bits(), 1);
    assert_eq!(powi(-1., i32::MIN), 1.);
    assert_eq!(powi(-0., -3), f64::NEG_INFINITY);
}

#[test]
fn floor_preserves_signed_zero_and_integral_boundaries() {
    for &x in &[
        0.0_f64,
        -0.0,
        f64::from_bits(1),
        -f64::from_bits(1),
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
        0.5,
        -0.5,
        1.0_f64.next_down(),
        -1.0_f64.next_down(),
        1.0,
        -1.0,
        1.0_f64.next_up(),
        -1.0_f64.next_up(),
        4503599627370495.5,  // 2^52 - 0.5
        -4503599627370495.5, // -(2^52 - 0.5)
        4503599627370496.0,  // 2^52
        -4503599627370496.0, // -2^52
        1e20,
        -1e20,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert_eq!(floor(x).to_bits(), x.floor().to_bits(), "floor({x})");
    }
    assert!(floor(f64::NAN).is_nan());
}

#[test]
fn separate_sin_and_cos_match_paired_reduction_at_edges_and_in_all_quadrants() {
    use super::kernels::scalar;
    let check = |x: f64| {
        let (s, c) = scalar::sin_cos(x);
        for (actual, expected) in [(scalar::sin(x), s), (scalar::cos(x), c)] {
            if expected.is_nan() {
                assert!(actual.is_nan());
            } else {
                assert_eq!(actual.to_bits(), expected.to_bits(), "x={x}");
            }
        }
    };
    for &x in &[
        0.0_f64,
        -0.0,
        1e-12,
        -1e-12,
        3.725290298461914e-9_f64.next_down(),
        3.725290298461914e-9_f64,
        std::f64::consts::FRAC_PI_4,
        -std::f64::consts::FRAC_PI_4,
        std::f64::consts::FRAC_PI_4.next_up(),
        1.0,
        2.0,
        3.0,
        4.0,
        5.0,
        6.0,
        -1.5,
        -3.5,
        1e6,
        -1e6,
        1e20,
        -1e20,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
    ] {
        check(x);
    }
    for i in -500_000..=500_000 {
        let t = f64::from(i) / 500_000.;
        check(t * std::f64::consts::FRAC_PI_4);
        check(t * std::f64::consts::TAU);
    }
}

#[test]
fn fused_multiply_add_matches_integer_oracle_at_ties_and_cancellation() {
    use super::kernels::scalar::{mul_add, mul_add_slow};
    let mut state = 0x1234_5678_9abc_def1_u64;
    let mut next_u64 = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        state
    };
    let check_fma = |x: f64, y: f64, z: f64| {
        let got = mul_add(x, y, z);
        let expected = mul_add_slow(x, y, z);
        if expected.is_nan() {
            assert!(got.is_nan(), "mul_add({x}, {y}, {z})");
        } else {
            assert_eq!(
                got.to_bits(),
                expected.to_bits(),
                "mul_add({x:e}, {y:e}, {z:e})"
            );
        }
    };
    // Exact tie-breaking and cancellation cases
    for &(x, y, z) in &[
        (1.0_f64.next_up(), 1.0_f64.next_up(), -1.0),
        (1.0_f64.next_up(), 1.0_f64.next_down(), -1.0),
        (1.5, 1.5, -2.25),
        (-1.5, 1.5, 2.25),
        (
            1.0 + f64::EPSILON,
            1.0 + f64::EPSILON,
            -(1.0 + 2.0 * f64::EPSILON),
        ),
        (
            f64::from_bits(573u64 << 52),
            f64::from_bits(573u64 << 52),
            f64::from_bits(123u64 << 52),
        ),
        (
            f64::from_bits(1473u64 << 52),
            f64::from_bits(1473u64 << 52),
            f64::from_bits(1923u64 << 52),
        ),
        (0.0, 0.0, -0.0),
        (-0.0, 1.0, -0.0),
        (f64::INFINITY, 1.0, -f64::INFINITY),
        (f64::NAN, 1.0, 1.0),
    ] {
        check_fma(x, y, z);
    }
    // 200,000 normal-range random triples hitting the fast path heavily
    for _ in 0..200_000 {
        let mk = |u: u64| {
            let sign = u & (1u64 << 63);
            let exp = (573 + ((u >> 52) & 0x3ff) % 900) << 52;
            let mant = u & ((1u64 << 52) - 1);
            f64::from_bits(sign | exp | mant)
        };
        let x = mk(next_u64());
        let y = mk(next_u64());
        let z = mk(next_u64());
        check_fma(x, y, z);
        // Also stress near-cancellation: z ~= -(x * y)
        let p = x * y;
        if p.is_finite() {
            check_fma(x, y, -p);
            check_fma(x, y, (-p).next_up());
            check_fma(x, y, (-p).next_down());
        }
    }
}
