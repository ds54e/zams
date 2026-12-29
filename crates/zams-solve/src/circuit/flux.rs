//! Integrated KVL for parallel behavioral windings.
use super::*;

impl CircuitBuilder {
    // The front end binds a behavioral L card to a zero-volt KVL row.
    // Only a law of its own current has a single-variable flux primitive.
    // In particular a B voltage source containing ddt is not an inductor.
    pub(super) fn winding_laws(&self) -> BTreeMap<Node, (Node, Node, usize)> {
        let mut candidates = BTreeMap::new();
        for &index in &self.external_devices {
            let d = &self.devices[index].0;
            if d.behavioral_source().is_none()
                || !d.is_time_invariant()
                || !d.has_nonlinear_charge()
            {
                continue;
            }
            let row = match *d.nodes() {
                [GROUND, row] if !d.has_nonlinear_resist() && d.charge_entry(1, 1) => row,
                [GROUND, row, z, rate]
                    if d.has_nonlinear_resist()
                        && d.charge_entry(3, 2)
                        && [z, rate]
                            .iter()
                            .all(|n| self.auxiliary_rows.binary_search(n).is_ok()) =>
                {
                    row
                }
                _ => continue,
            };
            candidates.insert(row, index);
        }
        let mut laws = BTreeMap::new();
        if candidates.is_empty() {
            return laws;
        }
        for (name, &row) in &self.branches {
            let Some(&index) = candidates.get(&row) else {
                continue;
            };
            if !name.rsplit('.').next().is_some_and(|s| s.starts_with('l')) {
                continue;
            }
            let Ok(k) = self.kvl.binary_search_by_key(&row, |law| law.row) else {
                continue;
            };
            let kvl = &self.kvl[k];
            if kvl.control_term.is_none()
                && kvl
                    .source
                    .is_some_and(|s| matches!(self.sources[s].2, Source::Dc(0.)))
            {
                let (_, _, p, n, _) = self.linear_branches[kvl.voltage_term];
                laws.insert(row, (p, n, index));
            }
        }
        laws
    }

    pub(super) fn bind_flux_constraint(
        &mut self,
        index: usize,
        gauge: &mut FluxLoop,
        tree: Option<Device>,
    ) {
        let chord = self.devices[index].clone();
        let nodes = chord.0.nodes();
        // The integrated law no longer needs the two private ddt coordinates.
        // Retire them without renumbering public branches or other devices.
        for &aux in &nodes[2..] {
            self.stamp_vccs(aux, GROUND, aux, GROUND, 1.);
        }
        // Only changes in flux enter KVL. Reference each flux= law to
        // Phi(0), as for L=, so a constant offset cannot drive a DC loop.
        let (chord_zero, chord_l) = ParallelFlux::flux(&chord, 0.);
        let (tree_zero, tree_l) = tree
            .as_ref()
            .map_or((0., 0.), |d| ParallelFlux::flux(d, 0.));
        if tree.is_some() {
            // Match scalar pairs by scaling the residual to amperes.
            // Keep unit scale if neither zero-bias tangent is usable.
            let l = [chord_l, tree_l]
                .into_iter()
                .map(f64::abs)
                .filter(|l| l.is_finite())
                .fold(0., f64::max);
            if l > 0. && l.recip().is_finite() {
                gauge.scale = l.recip();
            }
        }
        let law = Arc::new(ParallelFlux {
            nodes: [nodes[1], gauge.tree],
            chord,
            tree,
            zero_flux: [chord_zero, tree_zero],
            sign: gauge.sign,
            scale: gauge.scale,
        });
        self.devices[index] = Device(law.clone());
        gauge.nonlinear = Some(law);
    }
}

// The scalar tree's contribution (including mutual flux) stays in G.
#[derive(Debug)]
pub(super) struct ParallelFlux {
    nodes: [Node; 2],
    chord: Device,
    tree: Option<Device>,
    zero_flux: [f64; 2],
    sign: f64,
    scale: f64,
}

impl ParallelFlux {
    fn flux(d: &Device, current: f64) -> (f64, f64) {
        let n = d.0.nodes().len();
        let mut stamp = LocalStamp::with_capacity(n);
        let mut sample = |i| {
            let x = [0., i, 0., 0.];
            stamp.clear(n);
            d.0.evaluate(
                &EvalPoint {
                    x: &x[..n],
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: false,
                },
                &mut stamp,
            );
            if n == 2 {
                // V - dPhi/dt has -Phi on the branch charge row.
                (-stamp.q[1], -stamp.jq[3])
            } else {
                // V - L(i)*rate, z - i/m, rate - dz/dt. Include the
                // per-copy current scaling in the differential inductance.
                (0., stamp.jf[n + 3] * stamp.jf[2 * n + 1])
            }
        };
        let (phi, slope) = sample(current);
        if n == 2 || current == 0. {
            return (phi, slope);
        }
        // L= specifies dPhi/di. Integrate from zero, retaining the exact
        // endpoint tangent for Newton and AC. Bisect locally at knees.
        let left = sample(0.).1;
        let middle = sample(0.5 * current).1;
        let scale = current.abs() * left.abs().max(middle.abs()).max(slope.abs());
        let mut panels = vec![(0., current, left, middle, slope)];
        let mut integral = 0.;
        // A smooth saturation knee can need over 1,000 visits. Each
        // bisection visits both children, so allow 8,192 accepted panels
        // without relaxing the error bound at a discontinuity.
        for _ in 0..16_384 {
            let Some((a, b, fa, fm, fb)) = panels.pop() else {
                return (integral, slope);
            };
            let m = a + 0.5 * (b - a);
            let fl = sample(a + 0.5 * (m - a)).1;
            let fr = sample(m + 0.5 * (b - m)).1;
            let coarse = (b - a) * (fa + 4. * fm + fb) / 6.;
            let fine = (b - a) * (fa + 4. * (fl + fr) + 2. * fm + fb) / 12.;
            let correction = (fine - coarse) / 15.;
            if !correction.is_finite() {
                break;
            }
            if correction.abs() <= 16. * f64::EPSILON * scale {
                integral += fine + correction;
            } else {
                panels.push((m, b, fm, fr, fb));
                panels.push((a, m, fa, fl, fm));
            }
        }
        // An unresolved primitive must not certify a current split.
        (f64::NAN, slope)
    }

    fn terms(&self, x: &[f64]) -> (f64, f64, f64) {
        let (a, da) = Self::flux(&self.chord, x[0]);
        let (b, db) = self.tree.as_ref().map_or((0., 0.), |d| Self::flux(d, x[1]));
        (
            self.scale * ((a - self.zero_flux[0]) - self.sign * (b - self.zero_flux[1])),
            self.scale * da,
            -self.scale * self.sign * db,
        )
    }

    pub(super) fn value(&self, state: &[f64]) -> f64 {
        self.terms(&self.nodes.map(|node| state[node.0])).0
    }
}

impl DeviceEval for ParallelFlux {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn resist_entry(&self, row: usize, _: usize) -> bool {
        row == 0
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
        (s.f[0], s.jf[0], s.jf[1]) = self.terms(p.x);
        crate::EvalFlags::default()
    }
    fn storage_error(&self, bias: &[f64]) -> Option<String> {
        // The parallel constraint moves the winding flux from Q into F.
        // Recover the original winding label and its local current.
        let check = |dev: &Device, i| dev.0.storage_error(&[0., i, 0., 0.][..dev.0.nodes().len()]);
        check(&self.chord, bias[0]).or_else(|| check(self.tree.as_ref()?, bias[1]))
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"parallel flux");
        h.numbers(&[self.sign, self.scale]);
        if self.zero_flux != [0., 0.] {
            h.numbers(&self.zero_flux);
        }
        h.words(&[self.chord.0.checkpoint_fingerprint()?]);
        if let Some(tree) = &self.tree {
            h.words(&[tree.0.checkpoint_fingerprint()?]);
        }
        Some(h.0)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }
}
