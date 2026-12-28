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
    pub(super) kcl: [Node; 2],
    branch: usize,
    z0: f64,
    pub(super) clamp: bool,
}

impl Boundary {
    pub(super) fn new(circuit: &Circuit, nodes: [Node; 2], z0: f64) -> Result<Self> {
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
            clamp: false,
        })
    }

    // With only one nonzero charge row C=e_i q^T the open-circuit
    // impedance is exactly R+sL/(1+s*tau) by the rank-one inverse formula.
    // det(G+sC)=det(G)(1+s*tau), so there are no hidden growing modes.
    // R,L>0 and tau>=0 imply strictly positive real part throughout the
    // closed right half-plane, including for a series RL Thevenin source.
    // A passive termination cannot destabilize such a one-port.
    pub(super) fn passive_one_port(self, (g, c): &Jacobian, i: usize) -> Result<bool> {
        let mut pencil = crate::adjoint::PencilLu::new();
        let lu = pencil.factor(g, c, 0.)?;
        let mut work = vec![0.; g.dim()];
        let mut x = vec![0.; g.dim()];
        for (row, sign) in self.kcl.into_iter().zip([1., -1.]) {
            if row != GROUND {
                x[row.0] += sign;
            }
        }
        let voltage = |v: &[f64]| {
            let [p, n] = self.nodes.map(|node| crate::voltage(v, node));
            p - n
        };
        let charge = |v: &[f64]| c.row(i).iter().map(|&(j, a)| a * v[j]).sum::<f64>();
        lu.solve(&mut x, &mut work);
        let r = voltage(&x);
        let q = charge(&x);
        x.fill(0.);
        x[i] = 1.;
        lu.solve(&mut x, &mut work);
        let tau = charge(&x);
        let l = -q * voltage(&x);
        Ok([r, l, tau].into_iter().all(f64::is_finite) && r > 0. && l > 0. && tau >= 0.)
    }

    // A flat real RF termination acts as a differential conductance on
    // perturbations. The open DC bias was already enforced by the HB solve.
    // Individual harmonic reflections do not specify a broadband tangent.
    pub(super) fn stamp_incremental(self, g: &mut Matrix, gamma: &[Z]) -> Result<()> {
        let r = gamma[0];
        if r.im != 0. || r.re == -1. || gamma.iter().any(|&v| v != r) {
            return Err(error("load-pull tuner has no broadband conductance model"));
        }
        let y = (1. - r.re) / (1. + r.re) / self.z0;
        if !y.is_finite() {
            return Err(error("unrepresentable incremental load conductance"));
        }
        for (row, sign) in self.kcl.into_iter().zip([1., -1.]) {
            for (col, polarity) in self.nodes.into_iter().zip([1., -1.]) {
                if row != GROUND && col != GROUND {
                    g.add(row.0, col.0, y * sign * polarity);
                }
            }
        }
        Ok(())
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

    // The resonator carries no DC, a prescribed fundamental, and V/Zm
    // at higher harmonics. Normalize all three equations in amperes.
    pub(super) fn arm(self, terms: &mut Vec<WaveTerm>, h: usize, admittance: Z) {
        terms.clear();
        terms.push((self.branch, self.branch, ONE));
        if h == 0 {
            return;
        }
        for ((node, row), sign) in self.nodes.into_iter().zip(self.kcl).zip([1., -1.]) {
            if row != GROUND {
                terms.push((row.0, self.branch, Z::new(sign, 0.)));
            }
            if h > 1 && node != GROUND {
                terms.push((self.branch, node.0, admittance * -sign));
            }
        }
    }

    // Use the uncancelled wave amplitudes for the row scale even at an exact
    // short/open. At either endpoint one of the two coefficients is zero.
    pub(super) fn add_scale(self, h: usize, block: &[Z], scale: &mut [f64]) {
        if self.clamp {
            // The exact wave stamps already scale the terminated harmonics.
            // In particular no port voltage belongs in the current constraint.
            if h == 1 {
                scale[self.branch] = block[self.branch].abs();
            }
            return;
        }
        let norm = self.z0.max(1.);
        let [p, n] = self
            .nodes
            .map(|node| block.get(node.0).copied().unwrap_or_default());
        scale[self.branch] +=
            (block[self.branch].abs() * (self.z0 / norm)).max((p - n).abs() / norm);
    }

    pub(super) fn blocks(self, g: &Matrix, count: usize) -> Result<Blocks> {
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
        if self.clamp {
            for row in self.kcl {
                for col in self.nodes {
                    if row != GROUND && col != GROUND {
                        pattern.add(row.0, col.0, 1.);
                    }
                }
            }
        }
        Blocks::new(&pattern, count)
    }
}

impl DrivenSystem {
    // Summing KCL over an island connected by only one bias branch gives
    // exactly zero DC current through that branch. Capacitors carry no mean
    // current. Keep the original port voltage instead of reconstructing it
    // from separately rounded Norton current and conductance stamps.
    fn restore_open_bias(&self, dc: &mut [Z]) {
        let core = &self.system.workers[0].core;
        if !core.rf_ports.iter().any(|p| p.dc != 0.)
            && !core.kvl.iter().any(|law| law.source.is_some())
        {
            return;
        }
        let ground = core.init.len();
        let mut sets = super::super::circuit_components::Components::new(ground + 1);
        let mut bias = vec![false; core.linear_branches.len()];
        for port in &core.rf_ports {
            bias[port.conductance_index] = port.dc != 0.;
        }
        for law in &core.kvl {
            bias[law.voltage_term - 1] = law.source.is_some();
        }
        for (i, &(p, n, _, _, _)) in core.linear_branches.iter().enumerate() {
            if !bias[i] {
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        // Exclude device, constrained and distributed rows from the
        // open-circuit inference. Even a linear DeviceEval can draw DC
        // current without appearing in linear_branches.
        for node in core.devices.iter().flat_map(|d| d.0.nodes()) {
            sets.join(node.0.min(ground), ground);
        }
        for (i, &linear) in self.devices.linear_rows.iter().enumerate() {
            if !linear {
                sets.join(i, ground);
            }
        }
        for &(row, _, _) in &self.system.waves[0] {
            if row < ground {
                sets.join(row, ground);
            }
        }
        for &(p, n) in &core.shorts {
            sets.join(p.0.min(ground), ground);
            sets.join(n.0.min(ground), ground);
        }
        let mut count = vec![0; ground + 1];
        let mut drive = self.system.dc_drive.clone();
        for port in &core.rf_ports {
            for (node, sign) in [(port.p, 1.), (port.n, -1.)] {
                if node != GROUND {
                    drive[node.0] -= sign * (port.dc / port.z0);
                }
            }
        }
        for (i, &rhs) in drive[..ground].iter().enumerate() {
            if rhs != 0. {
                sets.join(i, ground);
            }
        }
        for (i, &(p, n, _, _, _)) in core.linear_branches.iter().enumerate() {
            if bias[i] {
                for node in [p, n] {
                    count[sets.root(node.0.min(ground))] += 1;
                }
            }
        }
        count[sets.root(ground)] = 0;
        let mut open = |node: Node| count[sets.root(node.0.min(ground))] == 1;
        for law in core.kvl.iter().filter(|law| law.source.is_some()) {
            let (p, n, ..) = core.linear_branches[law.voltage_term - 1];
            if open(p) || open(n) {
                dc[law.row.0] = Z::default();
            }
        }
        for port in core.rf_ports.iter().filter(|port| port.dc != 0.) {
            for (p, n, v) in [(port.p, port.n, port.dc), (port.n, port.p, -port.dc)] {
                if open(p) {
                    dc[p.0] = dc.get(n.0).copied().unwrap_or_default() + ONE * v;
                }
            }
        }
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
    /// For stability, a flat real RF load is treated as a conductance. Complex
    /// or harmonic-dependent loads have no unique time-domain realization and
    /// require an independent passivity certificate for circuits with storage.
    /// A strictly dissipative series RL output qualifies for any passive tuner.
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
        system.drive[0].push(Z::default());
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
            driven.linear_drives(&mut blocks, &mut x)?;
        }
        driven.restore_open_bias(&mut x[0]);
        driven.verify(&x)?;
        let load_current = x.iter_mut().map(|block| block.pop().unwrap()).collect();
        let orbit = HarmonicBalance {
            frequency_hz: f0,
            harmonics: x,
            fft_size: driven.system.n,
        };
        stability::loaded(self, &orbit, &driven.system.workers[0], load, gamma)?;
        Ok(LoadPullPoint {
            orbit,
            load_current,
        })
    }
}

#[test]
fn current_clamp_scale_is_independent_of_port_voltage() {
    let nodes = [Node(0), GROUND];
    let load = Boundary {
        nodes,
        kcl: nodes,
        branch: 1,
        z0: 50.,
        clamp: true,
    };
    let block = [Z::new(1e9, 0.), Z::new(3e-12, 4e-12)];
    let mut scale = [0., 1e-11];
    load.add_scale(1, &block, &mut scale);
    assert_eq!(scale[1], block[1].abs());
}
