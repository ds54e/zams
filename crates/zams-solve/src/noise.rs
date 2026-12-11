//! Counter-addressed scalar Wiener paths on nonnegative binary64 time.
//! Root intervals are [0, 2^-30] seconds and successive dyadic octaves.
//! Their partition is independent of the integrator, workers and retry order.
const FIRST_BLOCK: f64 = 1. / (1_u64 << 30) as f64;

pub(crate) fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

pub(crate) fn normal(key: u64) -> f64 {
    let uniform = |salt| ((mix(key ^ salt) >> 12) as f64 + 0.5) / (1_u64 << 52) as f64;
    (-2. * uniform(0).ln()).sqrt() * (std::f64::consts::TAU * uniform(0x49a7_7bd3_4910_c863)).cos()
}

// Given the parent increment, its left half is N(parent/2, width/4).
// Descend to the exact binary endpoint. Right halves reuse the parent's remainder.
fn prefix(mut key: u64, mut width: f64, mut increment: f64, mut offset: f64) -> f64 {
    let mut sum = 0.;
    while offset > 0. && offset < width {
        let left = 0.5 * (increment + width.sqrt() * normal(key));
        width *= 0.5;
        if offset <= width {
            increment = left;
            key = mix(key.wrapping_add(1));
        } else {
            sum += left;
            increment -= left;
            offset -= width;
            key = mix(key.wrapping_add(2));
        }
    }
    if offset == 0. {
        sum
    } else {
        sum + increment
    }
}

pub(crate) fn wiener(seed: u64, source: u64, mut start: f64, end: f64) -> f64 {
    let stream = mix(seed ^ mix(source.wrapping_add(0x9e37_79b9_7f4a_7c15)));
    let mut sum = 0.;
    while start < end {
        let (base, width) = if start < FIRST_BLOCK {
            (0., FIRST_BLOCK)
        } else {
            let base = f64::from_bits(start.to_bits() & (0x7ff << 52));
            (base, base)
        };
        let stop = end.min(base + width);
        let key = mix(stream ^ mix(base.to_bits()));
        let whole = width.sqrt() * normal(key);
        let bridge = mix(key ^ 0x44cb_d12e_f462_b913);
        sum +=
            prefix(bridge, width, whole, stop - base) - prefix(bridge, width, whole, start - base);
        start = stop;
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn retries_partition_the_original_draw() {
        for seed in 0..20 {
            let dw = |a, b| wiener(seed, 19, a, b);
            for (lo, hi) in [(0., FIRST_BLOCK), (3.25e-10, 24.1e-9), (0., 1.1e-15)] {
                for frac in [0.25, 0.5, 0.77] {
                    let cut = lo + frac * (hi - lo);
                    let (a, b, parent) = (dw(lo, cut), dw(cut, hi), dw(lo, hi));
                    assert!((a + b - parent).abs() <= 1e-13 * (hi - lo).sqrt());
                    assert_eq!(a.to_bits(), dw(lo, cut).to_bits());
                }
            }
        }
    }
}
