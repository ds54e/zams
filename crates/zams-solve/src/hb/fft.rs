use super::{phase, Z};
use std::{f64::consts::TAU, sync::OnceLock};

const MAX_CACHED_SIZE: usize = 8192;
// Cover the independent verification grids through K=31. Larger grids
// keep the linear-size periodic table and never allocate a square plan.
const DIRECT_MAX: usize = 2 * super::MAX_COLLOCATION + 1;
const LEVELS: usize = MAX_CACHED_SIZE.ilog2() as usize + 1;

struct FftTwiddles {
    swaps: Vec<(usize, usize)>,
    roots: Vec<Z>,
    // Increasing non-DC output frequency within each input sample.
    direct: Vec<Z>,
}

impl FftTwiddles {
    // HB uses powers of two and independent grids of size 2^k + 1.
    // Give each size and direction one immutable slot. Other callers (in
    // particular large noise transforms) cannot grow the table.
    fn cached(n: usize, synthesis: bool) -> Option<&'static Self> {
        static CACHE: [[[OnceLock<FftTwiddles>; 2]; 2]; LEVELS] =
            [const { [const { [const { OnceLock::new() }; 2] }; 2] }; LEVELS];
        if !(2..=MAX_CACHED_SIZE).contains(&n) {
            return None;
        }
        let odd = n % 2;
        let base = n - odd;
        if !base.is_power_of_two() {
            return None;
        }
        let slot = &CACHE[base.ilog2() as usize][odd][synthesis as usize];
        Some(slot.get_or_init(|| {
            if odd != 0 {
                let roots = periodic_roots(n, synthesis);
                let mut direct = Vec::new();
                if n <= DIRECT_MAX {
                    direct.reserve_exact(n * (n - 1));
                    for j in 0..n {
                        direct.extend((1..n).map(|k| roots[k * j % n]));
                    }
                }
                return Self {
                    swaps: Vec::new(),
                    roots,
                    direct,
                };
            }
            // Stage width 2h occupies h-1..2h-1 in the flat table.
            let mut roots = Vec::with_capacity(n - 1);
            let mut width = 2;
            while width <= n {
                roots.extend((0..width / 2).map(|j| twiddle(j, width, synthesis)));
                width *= 2;
            }
            Self {
                swaps: swaps(n).collect(),
                direct: Vec::new(),
                roots,
            }
        }))
    }
}

fn swaps(n: usize) -> impl Iterator<Item = (usize, usize)> {
    (1..n).filter_map(move |i| {
        let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
        (i < j).then_some((i, j))
    })
}

fn twiddle(j: usize, width: usize, synthesis: bool) -> Z {
    let angle = TAU * j as f64 / width as f64;
    phase(if synthesis { angle } else { -angle })
}

fn periodic_roots(n: usize, synthesis: bool) -> Vec<Z> {
    let sign = if synthesis { 1. } else { -1. };
    (0..n)
        .map(|i| phase(sign * TAU * i as f64 / n as f64))
        .collect()
}

// Accumulate across independent output bins, visiting the input in exactly
// the scalar DFT order. The DC bin alone retains the constant on analysis.
// Only the bounded verification transform needs this stack array.
fn direct(x: &mut [Z], table: &FftTwiddles, synthesis: bool) {
    let n = x.len();
    let mut dc = Z::default();
    let bias = if synthesis { Z::default() } else { x[0] };
    let mut bins = [Z::default(); DIRECT_MAX - 1];
    let bins = &mut bins[..n - 1];
    for (&z, row) in x.iter().zip(table.direct.chunks_exact(n - 1)) {
        dc += (z - Z::default()) * table.roots[0];
        let signal = z - bias;
        for (sum, &w) in bins.iter_mut().zip(row) {
            *sum += signal * w;
        }
    }
    if synthesis {
        x[0] = dc;
        x[1..].copy_from_slice(bins);
    } else {
        let scale = 1. / n as f64;
        x[0] = dc * scale;
        for (out, &sum) in x[1..].iter_mut().zip(bins.iter()) {
            *out = sum * scale;
        }
    }
}

fn stage(x: &mut [Z], roots: &[Z]) {
    let half = roots.len();
    for block in x.chunks_exact_mut(2 * half) {
        let (lo, hi) = block.split_at_mut(half);
        for ((a, b), &w) in lo.iter_mut().zip(hi).zip(roots) {
            let t = w * *b;
            (*a, *b) = (*a + t, *a - t);
        }
    }
}

// A column pass on a rectangular torus. All entries across each pair of
// rows have the same twiddle. Apply exactly the 1-D swaps and butterflies
// to whole rows, so there is no gather, scatter or temporary column.
pub(super) fn columns(x: &mut [Z], stride: usize, synthesis: bool) -> bool {
    let n = x.len() / stride;
    debug_assert!(n.is_power_of_two());
    let Some(table) = FftTwiddles::cached(n, synthesis) else {
        return false;
    };
    for &(i, j) in &table.swaps {
        let (a, b) = x.split_at_mut(j * stride);
        a[i * stride..][..stride].swap_with_slice(&mut b[..stride]);
    }
    let mut half = 1;
    while half < n {
        let roots = &table.roots[half - 1..2 * half - 1];
        for block in x.chunks_exact_mut(2 * half * stride) {
            let (lo, hi) = block.split_at_mut(half * stride);
            let rows = lo.chunks_exact_mut(stride).zip(hi.chunks_exact_mut(stride));
            for ((a, b), &w) in rows.zip(roots) {
                for (u, v) in a.iter_mut().zip(b) {
                    let t = w * *v;
                    (*u, *v) = (*u + t, *u - t);
                }
            }
        }
        half *= 2;
    }
    if !synthesis {
        for v in x {
            *v = *v * (1. / n as f64);
        }
    }
    true
}

// Fixed butterfly and reduction order. Forward coefficients include 1/N, so
// synthesis is the unscaled positive-exponent transform.
pub(crate) fn fft(x: &mut [Z], synthesis: bool) {
    let n = x.len();
    let cached = FftTwiddles::cached(n, synthesis);
    if !n.is_power_of_two() {
        // The independent convergence grid is odd. Use the periodic roots
        // directly, so the radix-two grid keeps its original butterflies.
        let uncached;
        let roots = match cached {
            Some(table) if !table.direct.is_empty() => return direct(x, table, synthesis),
            Some(table) => &table.roots,
            None => {
                uncached = periodic_roots(n, synthesis);
                &uncached
            }
        };
        let input = x.to_vec();
        for (k, output) in x.iter_mut().enumerate() {
            let mut sum = Z::default();
            // Remove the constant before extracting non-DC coefficients.
            let dc = if !synthesis && k != 0 {
                input[0]
            } else {
                Z::default()
            };
            for (j, &v) in input.iter().enumerate() {
                sum += (v - dc) * roots[k * j % n];
            }
            *output = if synthesis {
                sum
            } else {
                sum * (1. / n as f64)
            };
        }
        return;
    }
    if let Some(table) = cached {
        for &(i, j) in &table.swaps {
            x.swap(i, j);
        }
        // Keep the shortest inner loops at known lengths.
        stage(x, &table.roots[..1]);
        if n >= 4 {
            stage(x, &table.roots[1..3]);
        }
        let mut half = 4;
        while half < n {
            stage(x, &table.roots[half - 1..2 * half - 1]);
            half *= 2;
        }
    } else {
        for (i, j) in swaps(n) {
            x.swap(i, j);
        }
        let mut width = 2;
        while width <= n {
            let half = width / 2;
            for j in 0..half {
                let w = twiddle(j, width, synthesis);
                for block in x.chunks_exact_mut(width) {
                    let (a, b) = (block[j], w * block[j + half]);
                    block[j] = a + b;
                    block[j + half] = a - b;
                }
            }
            width *= 2;
        }
    }
    if !synthesis {
        for v in x {
            *v = *v * (1. / n as f64);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rectangular_columns_match_separate_fft_bits() {
        for (height, stride) in [(2, 1), (8, 17), (32, 32), (128, 8)] {
            let input: Vec<_> = (0..height * stride)
                .map(|j| Z::new((j as f64).sin(), -((j % 7) as f64)))
                .collect();
            for synthesis in [false, true] {
                let mut actual = input.clone();
                assert!(columns(&mut actual, stride, synthesis));
                for k in 0..stride {
                    let mut expected = input[k..]
                        .iter()
                        .step_by(stride)
                        .copied()
                        .collect::<Vec<_>>();
                    fft(&mut expected, synthesis);
                    for (a, b) in actual[k..].iter().step_by(stride).zip(expected) {
                        assert_eq!(a.re.to_bits(), b.re.to_bits());
                        assert_eq!(a.im.to_bits(), b.im.to_bits());
                    }
                }
            }
        }
    }

    #[test]
    fn high_q_twiddles_match_rounded_binary64_angles() {
        // These sines differ by one ulp between glibc and the Windows CRT.
        for (j, sine) in [(4, 0.7071067811865475_f64), (11, 0.8314696123025455)] {
            for synthesis in [false, true] {
                let expected = if synthesis { sine } else { -sine };
                let table = FftTwiddles::cached(32, synthesis).unwrap();
                assert_eq!(table.roots[15 + j].im, expected);
                assert_eq!(twiddle(j, 32, synthesis).im, expected);
            }
        }
    }

    #[test]
    fn twiddle_cache_is_bounded_and_direction_specific() {
        for n in [16, 17, 2048, 8192] {
            let forward = FftTwiddles::cached(n, false).unwrap();
            let inverse = FftTwiddles::cached(n, true).unwrap();
            assert!(std::ptr::eq(
                forward,
                FftTwiddles::cached(n, false).unwrap()
            ));
            assert_eq!(forward.roots[0].im.to_bits(), (-0.0_f64).to_bits());
            assert_eq!(inverse.roots[0].im.to_bits(), 0.0_f64.to_bits());
        }
        assert!(FftTwiddles::cached(8193, true).is_none());
        assert!(FftTwiddles::cached(16384, false).is_none());
    }
}
