//! Reverse the graph operations in the accepted TICER candidate. Each
//! pivot stores at most MAX_STAR arms, independent of its ancestry.
use super::{star_totals, Branch, Edge, BLOCK, MAX_STAR};
use std::collections::HashMap;

pub(super) struct Pivot {
    pub k: u32,
    pub star: Box<[(u32, Branch)]>,
    pub clamped: u32,
}

#[derive(Default)]
pub struct Pullback {
    pub(super) pivots: Vec<Pivot>,
    pub(super) local: usize,
    pub(super) fixed: Vec<bool>,
}

type Pair = (u32, u32);
fn key(i: u32, j: u32) -> Pair {
    (i.min(j), i.max(j))
}

/// Partial derivatives per siemens and per farad. Parallel input branches
/// share a derivative because their coefficients were added.
#[derive(Default)]
pub struct WireGradients {
    global: HashMap<Pair, Branch>,
    local: HashMap<(usize, Pair), Branch>,
    fixed: Vec<bool>,
}

impl WireGradients {
    pub fn get(&self, i: u32, j: u32) -> Branch {
        let pair = key(i, j);
        if !self.fixed.is_empty() {
            // Same partition as the forward pass. Fixed-fixed fill can be
            // present in several blocks before the global addition.
            let owner = (self.fixed[i as usize], i)
                .min((self.fixed[j as usize], j))
                .1;
            if let Some(&v) = self.local.get(&(owner as usize / BLOCK, pair)) {
                return v;
            }
        }
        self.global.get(&pair).copied().unwrap_or_default()
    }
}

impl Pullback {
    /// Seed with one (dF/dG, dF/dC) pair per reduced edge. The active
    /// pivot and clamp choices are held fixed, as in the forward model.
    pub fn reverse(&self, seeds: impl IntoIterator<Item = Edge>) -> WireGradients {
        let mut result = WireGradients {
            fixed: self.fixed.clone(),
            global: seeds.into_iter().map(|(i, j, b)| (key(i, j), b)).collect(),
            ..Default::default()
        };
        for (index, pivot) in self.pivots.iter().enumerate().rev() {
            let block = pivot.k as usize / BLOCK;
            let local = index < self.local;
            let star = &pivot.star;
            let (g, c) = star_totals(star);
            let mut arms = [Branch::default(); MAX_STAR];
            let mut mask = pivot.clamped;
            for (a, &(i, left)) in star.iter().enumerate() {
                for (b, &(j, right)) in star.iter().enumerate().skip(a + 1) {
                    let pair = key(i, j);
                    let global = result.global.get(&pair).copied().unwrap_or_default();
                    let mut d = if local {
                        result.local.get(&(block, pair)).copied().unwrap_or(global)
                    } else {
                        global
                    };
                    if mask & 1 != 0 {
                        // The through-wire clamp also overwrites any old C.
                        d.c = 0.;
                        if local {
                            result.local.insert((block, pair), d);
                        } else {
                            result.global.insert(pair, d);
                        }
                    }
                    mask >>= 1;
                    // Gij = gi gj/G, Cij = wi cj + wj ci - wi wj C.
                    // At common C/G these are also the exact Schur tangents.
                    let (wi, wj) = (left.g / g, right.g / g);
                    for (l, arm) in arms[..star.len()].iter_mut().enumerate() {
                        let di = f64::from(l == a);
                        let dj = f64::from(l == b);
                        let weight = di * wj + dj * wi - wi * wj;
                        let cross =
                            ((di - wi) * (right.c - wj * c) + (dj - wj) * (left.c - wi * c)) / g;
                        arm.g += d.g * weight + d.c * cross;
                        arm.c += d.c * weight;
                    }
                }
            }
            for (&(i, _), d) in star.iter().zip(arms) {
                let pair = key(i, pivot.k);
                if local {
                    result.local.insert((block, pair), d);
                } else {
                    result.global.insert(pair, d);
                }
            }
        }
        result
    }
}
