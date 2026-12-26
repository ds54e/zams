//! Reproducible, PDK-free RC grids with seeded diagonal coupling.
use std::fmt::Write;

pub const DEFAULT_SEED: u64 = 44;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tier {
    Smoke,
    Schematic,
    Medium,
    Large,
}

impl Tier {
    pub fn side(self) -> usize {
        match self {
            Self::Smoke => 4,
            Self::Schematic => 12,
            Self::Medium => 32,
            Self::Large => 128,
        }
    }

    pub fn id(self) -> &'static str {
        match self {
            Self::Smoke => "pex_mesh_smoke",
            Self::Schematic => "pex_mesh_schematic",
            Self::Medium => "pex_mesh_medium",
            Self::Large => "pex_mesh_large",
        }
    }
}

/// Generate exactly the deck used by the suite at its default tolerances.
pub fn generate(tier: Tier, seed: u64) -> String {
    Mesh {
        tier,
        seed,
        ..Mesh::default()
    }
    .deck()
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Mesh {
    pub tier: Tier,
    pub seed: u64,
    pub reltol: f64,
    pub abstol: f64,
    pub reference: bool,
}

impl Default for Mesh {
    fn default() -> Self {
        Self {
            tier: Tier::Schematic,
            seed: DEFAULT_SEED,
            reltol: 1e-5,
            abstol: 1e-13,
            reference: false,
        }
    }
}

impl Mesh {
    pub fn tight(self) -> Self {
        Self {
            reltol: self.reltol.min(1e-7),
            abstol: self.abstol.min(1e-15),
            reference: true,
            ..self
        }
    }

    pub fn deck(self) -> String {
        let side = self.tier.side();
        let mut state = self.seed;
        // SplitMix64. Draw in row-major order using fixed-width integer arithmetic.
        let mut next = || {
            state = state.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        };
        let mut s = format!("{}\n* seed={} side={side}\n", self.tier.id(), self.seed);
        writeln!(
            s,
            ".options reltol={:e} abstol={:e} vntol=1e-9",
            self.reltol, self.abstol
        )
        .unwrap();
        s += "Vin in 0 pulse(0 1 200p 400p 400p 4n 8n)\nRdrv in n0 5\nCload out 0 5p\n";
        for i in 0..side * side {
            let (x, y) = (i % side, i / side);
            let id = format!("n{i}");
            let node = if i + 1 == side * side { "out" } else { &id };
            writeln!(s, "Cg{i} {node} 0 {}f", 1 + next() % 3).unwrap();
            // Always stitch both axes. Only interconnect values and the
            // orientation of the coupling capacitor vary with the seed.
            for (pos, stride) in [(x, 1), (y, side)] {
                if pos > 0 {
                    writeln!(
                        s,
                        "R{i}_{stride} {node} n{} {}m",
                        i - stride,
                        300 + next() % 501
                    )
                    .unwrap();
                }
            }
            if x > 0 && y > 0 {
                if next() & 1 == 0 {
                    writeln!(s, "Cx{i} {node} n{} 0.5f", i - side - 1).unwrap();
                } else {
                    writeln!(s, "Cx{i} n{} n{} 0.5f", i - 1, i - side).unwrap();
                }
            }
        }
        let step = if self.reference { "0.5p" } else { "1p" };
        writeln!(s, ".tran {step} 2e-9 0 {step}\n.end").unwrap();
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sha256;

    #[test]
    fn default_mesh_bytes_are_pinned_and_seed_changes_coupling_topology() {
        for (tier, digest) in [
            (
                Tier::Smoke,
                "81e00fbe935517e2fb8605bbb184984d2085b593a54aa5a8f0864f2728494209",
            ),
            (
                Tier::Schematic,
                "de1e659f69ff15a2300e4364b9c0c97fe2c0e2bdd9e5e034ab68d0df0602be74",
            ),
            (
                Tier::Medium,
                "a68f3a84b6eb93b0f1b75a04edc5f74c7e2d842bea8724a816ee35f712671ee5",
            ),
            (
                Tier::Large,
                "329de466f1868f13c4a7a49d7af23854abcc7fcaa47f74e2c452705ec202f682",
            ),
        ] {
            let deck = generate(tier, DEFAULT_SEED);
            assert_eq!(deck.as_bytes(), generate(tier, DEFAULT_SEED).as_bytes());
            assert_eq!(sha256::digest(deck.as_bytes()), digest);
            let side = tier.side();
            assert_eq!(deck.matches("\nCg").count(), side * side);
            assert_eq!(deck.matches("\nR").count(), 1 + 2 * side * (side - 1));
            assert_eq!(deck.matches("\nCx").count(), (side - 1).pow(2));
            let other = generate(tier, u64::MAX);
            let coupling = |s: &&str| s.starts_with("Cx");
            assert!(deck
                .lines()
                .filter(coupling)
                .ne(other.lines().filter(coupling)));
            let tight = Mesh {
                tier,
                ..Mesh::default()
            }
            .tight()
            .deck();
            let component = |s: &&str| !s.starts_with('.');
            assert!(deck
                .lines()
                .filter(component)
                .eq(tight.lines().filter(component)));
        }
    }
}
