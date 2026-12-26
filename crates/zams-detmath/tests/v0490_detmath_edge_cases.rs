//! The library only builds a cdylib. Compile the same wrappers under cfg(test)
//! so their C names cannot interpose on the independent f64 references.
#[path = "../src/lib.rs"]
mod detmath;

use detmath::{atan, exp, exp2, floor, log, log1p, pow};
use std::f64::consts::{FRAC_PI_2, LN_2};

const INF: f64 = f64::INFINITY;
const TINY: f64 = f64::from_bits(1);
const NAN: u64 = 0x7ff8_0000_0000_0000;

// Bit distance counts representable steps (also across a binade boundary).
// Never spend a ULP on a sign change, a flushed subnormal or an overflow.
fn distance(got: f64, expected: f64) -> u64 {
    if got.is_finite()
        && expected.is_finite()
        && got.is_sign_negative() == expected.is_sign_negative()
        && (got == 0.0) == (expected == 0.0)
    {
        got.to_bits().abs_diff(expected.to_bits())
    } else {
        u64::MAX
    }
}

// The accuracy vectors use the exact binary64 inputs evaluated with MPFR
// at 256 bits, then rounded to nearest, ties to even.
fn reference(got: f64, bits: u64) {
    let expected = f64::from_bits(bits);
    assert!(distance(got, expected) <= 1, "{got:e} vs {expected:e}");
}

// Visit in increasing *output* order. Either implementation can be one ULP
// off the correctly rounded value. Use fixed references for disputed limits.
fn sweep(
    name: &str,
    inputs: impl IntoIterator<Item = f64>,
    evaluate: impl Fn(f64) -> f64,
    host: impl Fn(f64) -> f64,
) {
    let mut previous = -INF;
    let mut max_ulp = 0;
    for x in inputs {
        let got = evaluate(x);
        let expected = host(x);
        let ulp = distance(got, expected);
        assert!(
            ulp <= 2,
            "{name}({x:?}) = {got:e} vs {expected:e}, {ulp} ULP"
        );
        assert!(
            previous <= got,
            "{name} at {x:?} fell from {previous:e} to {got:e}"
        );
        previous = got;
        max_ulp = max_ulp.max(ulp);
    }
    eprintln!("{name} max distance from host = {max_ulp} ULP");
}

fn neighbors(x: f64) -> [f64; 3] {
    [x.next_down(), x, x.next_up()]
}

#[test]
fn ordinary_inputs_preserve_preload_rounding() {
    // Recorded from the 106c1645 cdylib. Several differ from the host
    // by one ULP, so these also guard against accidental symbol interposition.
    for (got, bits) in [
        (exp(1.0), 0x4005_bf0a_8b14_576a),
        (exp2(0.125), 0x3ff1_72b8_3c7d_517b),
        (floor(-0.25), 0xbff0_0000_0000_0000),
        (log(3.0), 0x3ff1_93ea_7aad_030a),
        (atan(0.118), 0x3fbe_11a6_ff06_5aec),
        (log1p(0.2), 0x3fc7_5650_11e4_9677),
        (pow(0.5, 0.5), 0x3fe6_a09e_667f_3bcc),
        (pow(0.014, 0.125), 0x3fe2_c495_f325_2160),
        (
            pow(1.0_f64.next_up(), (1_u64 << 52) as f64),
            0x4005_bf0a_8b14_5768,
        ),
    ] {
        assert_eq!(got.to_bits(), bits, "got {got:e}");
    }
}

#[test]
fn signed_zero_infinity_and_domain_transitions() {
    for x in [0.0, -0.0] {
        assert_eq!(exp(x), 1.0);
        assert_eq!(exp2(x), 1.0);
        assert_eq!(log(x), -INF);
        for value in [floor(x), atan(x), log1p(x), pow(x, 3.0)] {
            assert_eq!(value.to_bits(), x.to_bits());
        }
        assert_eq!(pow(x, -3.0), INF.copysign(x));
    }
    for x in [-INF, -f64::MAX] {
        assert_eq!(exp(x).to_bits(), 0);
        assert_eq!(exp2(x).to_bits(), 0);
        assert_eq!(exp(-x), INF);
        assert_eq!(exp2(-x), INF);
        assert_eq!(atan(x), -FRAC_PI_2);
        assert_eq!(atan(-x), FRAC_PI_2);
        assert_eq!(floor(x), x);
        assert_eq!(floor(-x), -x);
        assert_eq!(log(x).to_bits(), NAN);
        assert_eq!(log1p(x).to_bits(), NAN);
    }
    assert_eq!(log(INF), INF);
    assert_eq!(log1p(INF), INF);
    assert_eq!(log(1.0).to_bits(), 0);
    assert_eq!(log1p((-1.0_f64).next_down()).to_bits(), NAN);
    assert_eq!(log1p(-1.0), -INF);
    reference(log1p((-1.0_f64).next_up()), 0xc042_5e4f_7b27_37fa);
    reference(log(f64::MAX), 0x4086_2e42_fefa_39ef);
    reference(log1p(f64::MAX), 0x4086_2e42_fefa_39ef);
}

#[test]
fn signaling_and_quiet_nans_in_either_argument() {
    for sign in [0, 1 << 63] {
        for payload in [1, 1 << 32, (1 << 51) - 1, 1 << 51, (1 << 52) - 1] {
            let x = f64::from_bits(sign | INF.to_bits() | payload);
            for value in [
                exp(x),
                exp2(x),
                floor(x),
                log(x),
                atan(x),
                log1p(x),
                pow(x, x),
            ] {
                assert_eq!(value.to_bits(), NAN, "input {:#018x}", x.to_bits());
            }
            for y in [-INF, -1.0, -0.0, 0.0, TINY, 1.0, INF] {
                let one = 1.0_f64.to_bits();
                assert_eq!(pow(x, y).to_bits(), if y == 0.0 { one } else { NAN });
                assert_eq!(pow(y, x).to_bits(), if y == 1.0 { one } else { NAN });
            }
        }
    }
}

#[test]
fn subnormals_and_the_first_normal_binade() {
    let mut previous = -INF;
    for bit in 0..=52 {
        let lead = 1_u64 << bit;
        for bits in [lead, lead + lead / 3, 2 * lead - 1] {
            let x = f64::from_bits(bits);
            assert!(previous <= log(x));
            previous = log(x);
            assert!(distance(log(x), x.ln()) <= 2);
            assert!(distance(pow(x, 0.5), x.sqrt()) <= 1);
            assert_eq!(log(-x).to_bits(), NAN);
            assert_eq!(floor(x).to_bits(), 0);
            assert_eq!(floor(-x), -1.0);
            for v in [x, -x] {
                assert_eq!(atan(v).to_bits(), v.to_bits());
                assert_eq!(log1p(v).to_bits(), v.to_bits());
                assert_eq!(pow(v, 1.0).to_bits(), v.to_bits());
                assert_eq!(pow(v, 3.0).to_bits(), 0.0_f64.copysign(v).to_bits());
                assert_eq!(pow(v, -3.0), INF.copysign(v));
                assert_eq!(pow(f64::MAX, v), 1.0);
                assert_eq!(pow(-1.0, v).to_bits(), NAN);
                assert_eq!(exp(v), 1.0);
                assert_eq!(exp2(v), 1.0);
            }
        }
    }
    reference(log(f64::MIN_POSITIVE.next_down()), 0xc086_232b_dd7a_bcd2);
}

#[test]
fn floor_is_exact_across_fraction_masks_and_integer_steps() {
    for i in -65_536_i32..=65_536 {
        let x = f64::from(i) / 256.0;
        let integer = f64::from(i.div_euclid(256));
        assert_eq!(floor(x).to_bits(), integer.to_bits(), "floor({x})");
    }
    for exponent in 0..=1023 {
        let n = f64::from_bits((exponent + 1023) << 52);
        if exponent < 52 {
            assert_eq!(floor(n.next_down()), n - 1.0);
            assert_eq!(floor(n.next_up()), n);
            assert_eq!(floor(-n.next_down()), -n);
            assert_eq!(floor(-n.next_up()), -n - 1.0);
        } else {
            for x in [n, n.next_up(), -n, -n.next_up()] {
                assert_eq!(floor(x), x);
            }
        }
    }
}

#[test]
fn exp_and_exp2_gradual_underflow_and_last_finite_input() {
    let low = -745.1332191019411_f64;
    let normal = -708.3964185322641_f64;
    let high = 709.782712893384_f64;
    assert_eq!(exp(low.next_down()).to_bits(), 0);
    assert_eq!(exp(low), TINY);
    reference(exp(normal.next_down()), 0x000f_ffff_ffff_fe7c);
    reference(exp(normal), 0x0010_0000_0000_007c);
    reference(exp(high), 0x7fef_ffff_ffff_ff2a);
    assert_eq!(exp(high.next_up()), INF);
    assert_eq!(exp2(-1075.0).to_bits(), 0);
    assert_eq!(exp2((-1075.0_f64).next_up()), TINY);
    reference(exp2((-1022.0_f64).next_down()), 0x000f_ffff_ffff_fe9d);
    assert_eq!(exp2(-1022.0), f64::MIN_POSITIVE);
    reference(exp2(1024.0_f64.next_down()), 0x7fef_ffff_ffff_fd3a);
    assert_eq!(exp2(1024.0), INF);
}

#[test]
fn exponential_grids_and_reduction_knots() {
    sweep(
        "exp",
        (-745 * 64..=709 * 64).map(|i| f64::from(i) / 64.0),
        |x| exp(x),
        f64::exp,
    );
    sweep(
        "exp2",
        (-1074 * 64..=1023 * 64).map(|i| f64::from(i) / 64.0),
        |x| exp2(x),
        f64::exp2,
    );
    sweep(
        "exp half steps",
        (-1075..=1023).flat_map(|i| neighbors((f64::from(i) + 0.5) * LN_2)),
        |x| exp(x),
        f64::exp,
    );
    // Include all table-index wraps and both sides of each half step.
    sweep(
        "exp2 table",
        (-1075 * 256..1024 * 256).flat_map(|i| neighbors((f64::from(i) + 0.5) / 256.0)),
        |x| exp2(x),
        f64::exp2,
    );
    for high in [0x3e30_0001, 0x3fd6_2e43, 0x3ff0_a2b2, 0x4086_232b] {
        let b = f64::from_bits(high << 32);
        for knot in [b, -b] {
            sweep("exp cutoff", neighbors(knot), |x| exp(x), f64::exp);
        }
    }
}

#[test]
fn atan_reductions_and_odd_symmetry() {
    let knots = [
        f64::from_bits(0x3e40_0000_0000_0000),
        0.4375,
        0.6875,
        1.1875,
        2.4375,
        f64::from_bits(0x4410_0000_0000_0000),
    ];
    let check = |x: f64| {
        assert_eq!(atan(-x).to_bits(), (-atan(x)).to_bits(), "atan({x})");
        atan(x)
    };
    sweep(
        "atan",
        (0..=131_072).map(|i| f64::from(i) / 16384.0),
        check,
        f64::atan,
    );
    sweep(
        "atan knots",
        knots.into_iter().flat_map(neighbors),
        check,
        f64::atan,
    );
    reference(atan(0.4375), 0x3fda_64ee_c3cc_23fd);
    reference(atan(0.6875), 0x3fe3_45f0_1cce_37bb);
    reference(atan(1.1875), 0x3feb_de70_ed43_9fe7);
    reference(atan(2.4375), 0x3ff2_e757_2883_3a54);
}

#[test]
fn logarithm_reduction_and_cancellation_grids() {
    sweep(
        "log",
        (1..=131_072).map(|i| f64::from(i) / 32768.0),
        |x| log(x),
        f64::ln,
    );
    sweep(
        "log1p",
        (-65_535..=65_536).map(|i| f64::from(i) / 65536.0),
        |x| log1p(x),
        f64::ln_1p,
    );
    // The high-word cutoff is a truncated sqrt(2), shared by log and log1p.
    let cut = f64::from_bits(0x3ff6_a09e_0000_0000);
    let tiny = f64::from_bits(0x3e40_0000_0000_0000);
    sweep(
        "log knots",
        [cut / 2.0, 1.0, cut].into_iter().flat_map(neighbors),
        |x| log(x),
        f64::ln,
    );
    sweep(
        "log1p knots",
        [cut / 2.0 - 1.0, -tiny, tiny, cut - 1.0, 1.0]
            .into_iter()
            .flat_map(neighbors),
        |x| log1p(x),
        f64::ln_1p,
    );
    // At the negative cutoff some hosts are two ULP from the rounded value.
    reference(log1p((cut / 2.0 - 1.0).next_down()), 0xbfd6_2e44_20e1_ff12);
    reference(log1p(cut - 1.0), 0x3fd6_2e41_dd12_74ce);
    reference(log1p(-tiny), 0xbe40_0000_0100_0000);
    reference(log1p(tiny), 0x3e3f_ffff_fe00_0000);
    reference(log1p(6.199160526776026e-9), 0x3e3a_a00c_8f3a_d456);
}

#[test]
fn pow_zero_and_infinite_limits() {
    for sign in [1.0, -1.0] {
        for x in [
            0.0,
            TINY,
            1.0_f64.next_down(),
            1.0,
            1.0_f64.next_up(),
            f64::MAX,
            INF,
        ] {
            let base = sign * x;
            assert_eq!(pow(base, 0.0), 1.0);
            assert_eq!(pow(base, -0.0), 1.0);
            let (up, down) = if x < 1.0 {
                (0.0, INF)
            } else if x > 1.0 {
                (INF, 0.0)
            } else {
                (1.0, 1.0)
            };
            assert_eq!(pow(base, INF).to_bits(), up.to_bits());
            assert_eq!(pow(base, -INF).to_bits(), down.to_bits());
        }
        for y in [TINY, 0.5, 1.5, 2.0, (1_u64 << 53) as f64, f64::MAX] {
            assert_eq!(pow(sign * 0.0, y).to_bits(), 0);
            assert_eq!(pow(sign * 0.0, -y), INF);
            assert_eq!(pow(sign * INF, y), INF);
            assert_eq!(pow(sign * INF, -y).to_bits(), 0);
        }
    }
}

#[test]
fn pow_parity_and_neighbors_of_integer_exponents() {
    for x in [
        TINY,
        f64::MIN_POSITIVE,
        0.5,
        1.0_f64.next_up(),
        1.5,
        2.0,
        f64::MAX,
    ] {
        for i in -64..=64 {
            let y = f64::from(i);
            let magnitude = pow(x, y);
            let signed = if i % 2 == 0 { magnitude } else { -magnitude };
            assert_eq!(pow(-x, y).to_bits(), signed.to_bits(), "pow(-{x}, {y})");
            for fractional in [y.next_down(), y.next_up()] {
                assert_eq!(
                    pow(-x, fractional).to_bits(),
                    NAN,
                    "pow(-{x}, {fractional})"
                );
            }
        }
    }
    let last_odd = ((1_u64 << 53) - 1) as f64;
    for y in [last_odd, -last_odd] {
        assert_eq!(pow(-1.0, y), -1.0);
        assert_eq!(pow(-1.0, y.next_down()), 1.0);
        assert_eq!(pow(-1.0, y.next_up()), 1.0);
    }
}

#[test]
fn pow_grids_in_both_arguments() {
    for y in [-3.125, -0.5, 0.0625, 0.375, 1.25, 4.5] {
        let bases = (1..=32768).map(|i| f64::from(if y < 0.0 { 32769 - i } else { i }) / 4096.0);
        sweep(&format!("pow(x, {y})"), bases, |x| pow(x, y), |x| x.powf(y));
    }
    for x in [
        0.125,
        0.875,
        1.0_f64.next_down(),
        1.0_f64.next_up(),
        1.25,
        3.0,
    ] {
        let powers = (-16384..=16384).map(|i| f64::from(if x < 1.0 { -i } else { i }) / 256.0);
        sweep(
            &format!("pow({x}, y)"),
            powers,
            |y| pow(x, y),
            |y| x.powf(y),
        );
    }
}

#[test]
fn pow_near_one_at_the_large_exponent_cutover() {
    // The branch compares only the high word of |y| with 0x41e00000.
    // Vary the low bits of x so the first product need not fit in 53 bits.
    let cutoff = f64::from_bits(0x41e0_0001_0000_0000);
    for y in neighbors(cutoff).into_iter().chain([3.2e9, -3.2e9]) {
        let bases = (-8192..=8192).map(|i| {
            let delta = i64::from(i) * 99_991 * if y > 0.0 { 1 } else { -1 };
            f64::from_bits(1.0_f64.to_bits().wrapping_add_signed(delta))
        });
        sweep(
            &format!("pow(near one, {y})"),
            bases,
            |x| pow(x, y),
            |x| x.powf(y),
        );
    }
    // The uncorrected product missed the first of these by 688 ULP.
    for (x, y, expected) in [
        (
            0.9999998328107427,
            -4170746425.4710064,
            0x7ecf_ef91_3121_39f5,
        ),
        (0.9999997281963158, 2446905679.347609, 0x03f6_8d40_1627_2bb9),
        (1.0000001955321307, 3031788419.0, 0x7562_fc9a_f51c_ec6f),
        (-0.9999998328107427, 2147485697.0, 0x9f90_3861_36c0_92cd),
        (-1.0000001742030549, -2147485697.0, 0x9e33_8f93_d7b9_be77),
        (
            1.0000001742030549,
            4074456531.4633403,
            0x7fef_ffff_ffff_ff61,
        ),
    ] {
        reference(pow(x, y), expected);
    }
}

#[test]
fn pow_rounding_at_half_a_subnormal_and_overflow() {
    // Some hosts double round here as well. Check the MPFR encodings directly.
    for (x, y, expected) in [
        (1.1878129158360582, -4329.307242714096, TINY),
        (1.2196502770004958, -3752.60682063094, TINY),
        (6.580641479681658e87, -3.6849650062439068, TINY),
        (5.416735762351874e-179, 1.8153028008422958, TINY),
        (f64::from_bits(1370), 1.0107372832793642, TINY),
        (0.9999998457828513, 4831714033.365293, 0.0),
        (0.99999991397158, 8661477062.811983, TINY),
        (1.6935047303434703, 1347.3471176993207, f64::MAX),
        (1.002090205859969, 339930.274020385, f64::MAX),
        (0.9937622240356114, -113432.52394630195, INF),
        (0.9999998012903607, -3571958788.1015735, INF),
        (-0.5, 1075.0, -0.0),
        (-2.0, -1075.0, -0.0),
        (-2.0, 1025.0, -INF),
        (0.25, 537.5, 0.0),
        (0.25, -512.0, INF),
    ] {
        assert_eq!(pow(x, y).to_bits(), expected.to_bits(), "pow({x}, {y})");
        if x > 0.0 {
            let [left, mid, right] = neighbors(x).map(|v| pow(v, y));
            if y > 0.0 {
                assert!(left <= mid && mid <= right);
            } else {
                assert!(left >= mid && mid >= right);
            }
        }
    }
    reference(pow(TINY, -0.9534450651769087), 0x7fef_ffff_ffff_ffd5);
}

#[test]
fn pow_adjacent_bases_do_not_reverse_at_reduction_ties() {
    // All these pairs used to step backwards by one ULP. Include the
    // surrounding plateau so shifting a reversal by one input also fails.
    for (x, y) in [
        (0.008649808406925549_f64, 0.0625),
        (1.5050162265555141e153, 0.125),
        (7.545558610625818e-143, -0.10077925823172063),
        (2.7256699201457773e42, 0.0036389142809545305),
        (8.933109538488298e64, 0.016896173719518792),
        (6.490771788991855e-196, -0.0065808031934935065),
        (4.685787118383882e20, -0.021844600818261523),
        (2.0104346304642097e-284, -0.0005305489718542273),
    ] {
        let bases = (-128..=128).map(|i| {
            f64::from_bits(
                x.to_bits()
                    .wrapping_add_signed(if y > 0.0 { i } else { -i }),
            )
        });
        sweep(
            &format!("pow(near {x:e}, {y})"),
            bases,
            |v| pow(v, y),
            |v| v.powf(y),
        );
    }
}
