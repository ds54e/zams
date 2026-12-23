use super::{phase, Z};
use std::{f64::consts::TAU, sync::OnceLock};

const MAX_CACHED_SIZE: usize = 8192;
const LEVELS: usize = MAX_CACHED_SIZE.ilog2() as usize + 1;

struct FftTwiddles {
    swaps: Vec<(usize, usize)>,
    roots: Vec<Z>,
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
                return Self {
                    swaps: Vec::new(),
                    roots: periodic_roots(n, synthesis),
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
    } else {
        for (i, j) in swaps(n) {
            x.swap(i, j);
        }
    }
    let mut width = 2;
    while width <= n {
        let half = width / 2;
        for j in 0..half {
            let w = match cached {
                Some(table) => table.roots[half - 1 + j],
                None => twiddle(j, width, synthesis),
            };
            for block in x.chunks_exact_mut(width) {
                let (a, b) = (block[j], w * block[j + half]);
                block[j] = a + b;
                block[j + half] = a - b;
            }
        }
        width *= 2;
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
