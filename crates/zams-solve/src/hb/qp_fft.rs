//! Odd verification grid for refined solves only. Decimate the input by
//! radix 3 or 5, then combine the subtransforms with one table of roots.
use super::{phase, TAU, Z};

pub(super) fn smooth_size(size: [usize; 2]) -> [usize; 2] {
    size.map(|n| {
        (2 * n + 1..)
            .step_by(2)
            .find(|&v| {
                let mut v = v;
                for r in [3, 5] {
                    while v.is_multiple_of(r) {
                        v /= r;
                    }
                }
                v == 1
            })
            .unwrap()
    })
}

pub(super) struct OddFft {
    roots: Vec<Z>,
    scratch: Vec<Z>,
    synthesis: bool,
}

impl OddFft {
    pub(super) fn new(n: usize, synthesis: bool) -> Self {
        let angle = if synthesis { TAU } else { -TAU };
        Self {
            roots: (0..n).map(|k| phase(angle * k as f64 / n as f64)).collect(),
            scratch: vec![Z::default(); n],
            synthesis,
        }
    }
    pub(super) fn apply(&mut self, values: &mut [Z]) {
        let bias = if self.synthesis {
            Z::default()
        } else {
            values[0]
        };
        if !self.synthesis {
            for z in values.iter_mut() {
                *z -= bias;
            }
        }
        transform(values, &mut self.scratch, &self.roots, 1);
        if !self.synthesis {
            let scale = 1. / values.len() as f64;
            for z in values.iter_mut() {
                *z = *z * scale;
            }
            values[0] += bias;
        }
    }
}

fn transform(x: &mut [Z], work: &mut [Z], roots: &[Z], step: usize) {
    let n = x.len();
    if n == 1 {
        return;
    }
    let radix = if n.is_multiple_of(3) { 3 } else { 5 };
    let m = n / radix;
    for (r, part) in work.chunks_exact_mut(m).enumerate() {
        for (z, &v) in part.iter_mut().zip(x[r..].iter().step_by(radix)) {
            *z = v;
        }
    }
    for (part, temp) in work.chunks_exact_mut(m).zip(x.chunks_exact_mut(m)) {
        transform(part, temp, roots, step * radix);
    }
    for (k, z) in x.iter_mut().enumerate() {
        *z = work[k % m];
        for r in 1..radix {
            *z += work[r * m + k % m] * roots[(step * k * r) % roots.len()];
        }
    }
}
