//! Double injection and wire sensitivities at a fixed small-signal bias.
//! A single sparse factorization serves all drives and adjoints at one ω.
//! The charge Jacobian may be nonsymmetric and have its own sparsity pattern.

#[cfg(test)]
mod tests;
mod transpose;
mod wires;

pub use self::transpose::TransposeSolve;
pub use self::wires::{WireEdge, WireEdges};
use crate::{
    complex::ComplexSum,
    error,
    linear::Matrix,
    pex_adjoint::RcValue,
    sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend},
    stb_adjoint::LoopGain,
    Circuit, Complex64 as Z, Node, Result, StabilityPoint, GROUND,
};

const ONE: Z = Z::new(1., 0.);
const ZERO: Z = Z::new(0., 0.);

/// Ideal series probe oriented from the return terminal p to the drive terminal n.
#[derive(Clone, Copy, Debug)]
pub struct Probe {
    pub branch: Node,
    pub p: Node,
    pub n: Node,
}

impl Probe {
    /// Resolve a named zero-volt probe in the same coordinates as the AC Jacobians.
    pub fn from_circuit(circuit: &Circuit, name: &str) -> Result<Self> {
        let (branch, p, n, source) = circuit.stability_probe(name)?;
        if source.value(0.) != 0. {
            return Err(error("expected a zero-volt loop probe"));
        }
        Ok(Self { branch, p, n })
    }

    fn check(self, g: &Matrix, c: &Matrix) -> Result<()> {
        let Self {
            branch: Node(b),
            p: Node(p),
            n: Node(n),
        } = self;
        if g.dim() != c.dim()
            || [b, p, n].into_iter().any(|i| i >= g.dim())
            || p == n
            || p == b
            || n == b
        {
            return Err(error("invalid AC matrix dimensions or loop probe"));
        }
        // The unit identities used below require exactly this KVL row and
        // KCL column. No other device may sense the probe current.
        for i in 0..g.dim() {
            let sign = if i == p {
                1.
            } else if i == n {
                -1.
            } else {
                0.
            };
            if g.get(b, i) != sign || g.get(i, b) != sign || c.get(b, i) != 0. || c.get(i, b) != 0.
            {
                return Err(error("expected an ideal series probe in G and C"));
            }
        }
        Ok(())
    }
}

/// Complex partials for frequency-independent G and C at fixed bias.
#[derive(Clone, Debug)]
pub struct TianPoint {
    pub return_ratio: Z,
    /// Per radian/second, including all intrinsic and parasitic charge stamps.
    pub d_t_d_omega: Z,
    /// Per ohm or per farad, in [WireEdges::iter] order.
    pub derivatives: Vec<Z>,
}

fn factor_ac(g: &Matrix, c: &Matrix, omega: f64) -> Result<ComplexGpLu> {
    // Use the union only for its coordinates. A cancellation in G+C must
    // never remove an entry from G+jωC, even at DC.
    let mut union = g.clone();
    union.add_scaled(c, 1.);
    let pattern = CscPattern::from_matrix(&union)?.pattern;
    drop(union);
    let mut values = Vec::with_capacity(pattern.row_idx.len());
    for (j, col) in pattern.col_ptr.windows(2).enumerate() {
        for &i in &pattern.row_idx[col[0]..col[1]] {
            let z = Z::new(g.get(i, j), omega * c.get(i, j));
            if !z.is_finite() {
                return Err(error("non-finite AC matrix"));
            }
            values.push(z);
        }
    }
    let mut lu = ComplexGpLu::analyze(&pattern)?;
    lu.factor_frequency(&values)?;
    Ok(lu)
}

fn difference(x: &[Z], (p, n): (Node, Node)) -> Z {
    x[p.0] - if n == GROUND { ZERO } else { x[n.0] }
}

/// Evaluate the loop at `omega` in rad/s for A = G + jωC. Supply fully
/// assembled matrices (e.g. [Circuit::ac_jacobians]). The wires identify
/// existing stamps to differentiate. They are never added a second time.
///
/// [LoopGain::Middlebrook] gives the directed double injection
/// `T = (Tv Ti - 1)/(Tv + Ti + 2)`. [LoopGain::Tian] gives the bidirectional
/// `(Y12 + Y21)/(Y11 + Y22)`. The two can differ with reverse transmission.
/// The probe is the only drive. Derivatives hold all other stamps fixed.
pub fn tian_solve(
    g: &Matrix,
    c: &Matrix,
    omega: f64,
    probe: Probe,
    mode: LoopGain,
    wires: &WireEdges,
) -> Result<TianPoint> {
    if !omega.is_finite() || omega < 0. {
        return Err(error("invalid angular frequency"));
    }
    probe.check(g, c)?;
    wires.check_nodes(g.dim(), Some(probe.branch))?;
    let lu = factor_ac(g, c, omega)?;
    let (b, p, n) = (probe.branch.0, probe.p.0, probe.n.0);
    let mut work = vec![ZERO; g.dim()];
    let mut inject = |x: &mut [Z], row: usize| -> Result<()> {
        x.fill(ZERO);
        x[row] = ONE;
        lu.solve(x, &mut work);
        if x.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite loop injection"));
        }
        Ok(())
    };
    let mut v = vec![ZERO; g.dim()];
    let mut i = vec![ZERO; g.dim()];
    inject(&mut v, b)?;
    inject(&mut i, p)?;
    let (vp, vn, iv, ip) = (v[p], v[n], v[b], i[b]);
    let singular = || error("singular loop probe or return ratio");
    if (vp - vn - ONE).abs() > f64::EPSILON.sqrt() {
        return Err(singular());
    }

    // The unit constraints imply dVp = dVn and dIp = dIn. In either
    // convention T + 1 = 1/D. Seed the adjoints with the derivatives of D
    // in the coordinates (Vn, Iv) and (Ib, Vshort), respectively.
    let (t, d, scale, dv, di) = match mode {
        LoopGain::Middlebrook => {
            // Tv = -Vp/Vn, Ti = (1-Ip)/Ip. Cancel the common denominators
            // analytically so zero Vn or Ip does not spoil a finite ratio.
            let d = ip - vn;
            (
                (vp - ip) / d,
                d,
                ip.abs() + vn.abs(),
                [ONE * -1., ZERO],
                [ONE, ZERO],
            )
        }
        LoopGain::Tian => {
            // Measure the complementary branch current directly to retain
            // small responses when Ip is near one.
            inject(&mut i, n)?;
            let (ineg, vs) = (i[b], i[n]);
            if (ip - ineg - ONE).abs() > f64::EPSILON.sqrt() {
                return Err(singular());
            }
            let t = StabilityPoint::tian_ratio([vp, vn, iv], [ip, ineg, vs]);
            let d = ip * vp + ineg * vn - iv * vs * 2.;
            let scale = (ip * vp).abs() + (ineg * vn).abs() + 2. * (iv * vs).abs();
            (t, d, scale, [ip + ineg, vs * -2.], [vp + vn, iv * -2.])
        }
    };
    if !t.is_finite()
        || !d.is_finite()
        || !scale.is_finite()
        || d.abs() <= 64. * f64::EPSILON * scale
    {
        return Err(singular());
    }

    // dx = -A⁻¹(dA)x and dT = -dD/D². Thus each drive contributes
    // hᵀ(dA)x with Aᵀh = (∂D/∂x)/D². Both products are bilinear.
    let mut transpose = TransposeSolve::new(&lu);
    let mut charge = ComplexSum::default();
    let mut derivatives = vec![ZERO; wires.iter().len()];
    let mut h = work;
    for (x, a, b, seed) in [(&v, n, b, dv), (&i, b, n, di)] {
        h.fill(ZERO);
        h[a] = seed[0] / d / d;
        h[b] = seed[1] / d / d;
        transpose.solve(&mut h);
        if h.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite loop adjoint"));
        }
        for (row, &weight) in h.iter().enumerate() {
            for &(col, cap) in c.row(row) {
                if cap != 0. {
                    charge.add_product(weight, x[col] * cap);
                }
            }
        }
        for (dt, edge) in derivatives.iter_mut().zip(wires.iter()) {
            let pair = edge.element.terminals;
            *dt += difference(&h, pair) * difference(x, pair);
        }
    }
    for (dt, edge) in derivatives.iter_mut().zip(wires.iter()) {
        *dt = match edge.element.value {
            RcValue::Ohms(r) => *dt * -r.recip() * r.recip(),
            RcValue::Farads(_) => Z::new(-dt.im, dt.re) * omega,
        };
    }
    let q = charge.value();
    if !q.is_finite() || derivatives.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite loop sensitivity"));
    }
    Ok(TianPoint {
        return_ratio: t,
        d_t_d_omega: Z::new(-q.im, q.re),
        derivatives,
    })
}
