//! Differential, frequency-selective termination for driven one-tone HB.
use super::*;
use crate::Node;

const ONE: Z = Z::new(1., 0.);

/// A loaded periodic solution. Voltage and current use normalized positive-frequency
/// Fourier coefficients, so the watts delivered at `h > 0` are `2 Re(V[h] conj(I[h]))`.
#[derive(Clone, Debug)]
pub struct LoadPullPoint {
    pub orbit: HarmonicBalance,
    /// Load current in amperes, positive from p to n, indexed by harmonic (DC first).
    pub load_current: Vec<Z>,
}

#[derive(Clone, Copy)]
pub(super) struct Boundary {
    nodes: [Node; 2],
    kcl: [Node; 2],
    branch: usize,
    z0: f64,
}

impl Boundary {
    fn new(circuit: &Circuit, nodes: [Node; 2], z0: f64) -> Result<Self> {
        let branch = circuit.core.init.len();
        if nodes[0] == nodes[1] || nodes.iter().any(|&n| n != GROUND && n.0 >= branch) {
            return Err(error("load pull requires two distinct allocated terminals"));
        }
        if !z0.is_finite() || z0 <= 0. {
            return Err(error(
                "load pull requires a finite positive reference impedance",
            ));
        }
        Ok(Self {
            nodes,
            kcl: nodes.map(|n| circuit.residual_row(n)),
            branch,
            z0,
        })
    }

    // The voltage and current coefficients never vanish together on the disk.
    // Scale the whole row by a positive real constant before stamping.
    fn stamp(self, terms: &mut Vec<WaveTerm>, gamma: Option<Z>) {
        let b = self.branch;
        let Some(gamma) = gamma else {
            terms.push((b, b, ONE)); // DC block: I_L(0) = 0
            return;
        };
        let norm = self.z0.max(1.);
        terms.push((b, b, (ONE + gamma) * (self.z0 / norm)));
        let gv = (gamma - ONE) * norm.recip();
        for ((node, row), sign) in self.nodes.into_iter().zip(self.kcl).zip([1., -1.]) {
            if node != GROUND {
                terms.push((b, node.0, gv * sign));
            }
            if row != GROUND {
                terms.push((row.0, b, Z::new(sign, 0.)));
            }
        }
    }

    // Use the uncancelled wave amplitudes for the row scale even at an exact
    // short/open. At either endpoint one of the two coefficients is zero.
    pub(super) fn add_scale(self, block: &[Z], scale: &mut [f64]) {
        let norm = self.z0.max(1.);
        let [p, n] = self
            .nodes
            .map(|node| block.get(node.0).copied().unwrap_or_default());
        scale[self.branch] +=
            (block[self.branch].abs() * (self.z0 / norm)).max((p - n).abs() / norm);
    }

    fn blocks(self, g: &Matrix, count: usize) -> Result<Blocks> {
        let mut pattern = Matrix::new(g.dim() + 1);
        for i in 0..g.dim() {
            for &(j, _) in g.row(i) {
                pattern.add(i, j, 1.);
            }
        }
        let mut border = Vec::new();
        self.stamp(&mut border, Some(Z::default()));
        for (i, j, _) in border {
            pattern.add(i, j, 1.);
        }
        Blocks::new(&pattern, count)
    }
}

impl Circuit {
    /// Apply a DC-blocked load across (p,n), in addition to the circuit elements.
    /// `gamma[h-1]` is the reflection coefficient at `h*f0` for `h=1..=K` (up to 31).
    /// At DC the external bias network determines the port voltage. Rectification
    /// can still change the solved DC voltage when the RF load changes.
    ///
    /// At full drive, nonlinear solves continue radially from a matched load to
    /// the requested point on the closed Smith disk, warm-starting each step.
    pub fn harmonic_balance_load_pull(
        &self,
        f0: f64,
        terminals: (Node, Node),
        z0: f64,
        gamma: &[Z],
    ) -> Result<LoadPullPoint> {
        let load = Boundary::new(self, [terminals.0, terminals.1], z0)?;
        if gamma.iter().any(|g| !g.on_closed_unit_disk()) {
            return Err(error(
                "load pull requires finite reflection coefficients on the closed unit disk",
            ));
        }
        let k = gamma.len();
        let (mut driven, mut x) = self.driven_hb(f0, k, self.hb_transient_control)?;
        let system = &mut driven.system;
        system.load = Some(load);
        system.drive.push(Z::default());
        system.dc_drive.push(0.);
        for block in &mut x {
            block.push(Z::default());
        }

        // Preserve delay/passive-channel terms when replacing the load stamp.
        let lengths: Vec<_> = system.waves.iter().map(Vec::len).collect();
        let set_radius = |system: &mut System, radius: f64| {
            for (h, terms) in system.waves.iter_mut().enumerate().skip(1) {
                terms.truncate(lengths[h]);
                load.stamp(terms, Some(gamma[h - 1] * radius));
            }
        };
        load.stamp(&mut system.waves[0], None);
        let mut blocks = load.blocks(&driven.jacobian.0, k + 1)?;
        if system.workers[0].traits().nonlinear() {
            set_radius(&mut driven.system, 0.);
            x = driven.continue_drive(x, &mut blocks, |a| a)?;
            if gamma.iter().any(|&g| g != Z::default()) {
                x = continue_from(x, "load reflection radial fraction", |seed, radius| {
                    set_radius(&mut driven.system, radius);
                    driven.newton(seed, 1., &mut blocks)
                })?;
            }
        } else {
            set_radius(&mut driven.system, 1.);
            x[1] = driven.linear_fundamental(&mut blocks)?;
        }
        driven.verify(&x)?;
        let load_current = x.iter_mut().map(|block| block.pop().unwrap()).collect();
        Ok(LoadPullPoint {
            orbit: HarmonicBalance {
                frequency_hz: f0,
                harmonics: x,
                fft_size: driven.system.n,
            },
            load_current,
        })
    }
}
