//! Six-transistor SRAM DC margins. Each half uses the built-in MOS1 channel
//! (no junction leakage, shunts or body effect). Thresholds are signed SPICE
//! VTOs. Voltages, currents, lengths and Pelgrom coefficients are in V, A, m
//! and V m, respectively.
//!
//! The sweep brackets stationary points. Neither the square sizes nor the
//! trip voltage are interpolated from the grid. Each active SNM lobe, the
//! write fold and the read current take one two-row DC adjoint apiece.
//! Only contraction with device partials scales with the parameter count.

use crate::adjoint::{RareEventScreen, YieldLimit};
use crate::linear::{solve_transpose, Backend, Matrix};
use crate::{brent, error, BranchPool, Mos1, MosType, Node, Result, GROUND};
use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

#[allow(
    clippy::duplicate_mod,
    reason = "power_fsm's portable digest is private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// Device order for both the bitcell and its independent threshold mismatch.
pub const DEVICES: [&str; 6] = ["PU_L", "PD_L", "PG_L", "PU_R", "PD_R", "PG_R"];
/// Repeat these fields per device in [DEVICES] order, then append VDD.
pub const FIELDS: [&str; 5] = ["W", "L", "vto", "kp", "lambda"];
const SUPPLY: usize = DEVICES.len() * FIELDS.len();
pub type Gradient = [f64; SUPPLY + 1];

#[derive(Clone, Copy, Debug)]
pub struct Transistor {
    pub kind: MosType,
    pub w: f64,
    pub l: f64,
    /// Negative for the two PMOS pull-ups.
    pub vto: f64,
    pub kp: f64,
    pub lambda: f64,
}

#[derive(Clone, Debug)]
pub struct SramSpec {
    pub vdd: f64,
    pub devices: [Transistor; 6],
    /// Single-device standard deviation is A_VT / sqrt(W L).
    pub a_vt: [f64; 6],
    /// Samples across the common physical domain, including the endpoints.
    pub sweep_points: usize,
    pub workers: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Culprit {
    /// Index in [DEVICES]. The perturbed parameter is its signed VTO.
    pub device: usize,
    pub sigma_vto: f64,
    /// Signed metric change per independent standard normal draw.
    pub loading: f64,
    pub variance_fraction: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pelgrom {
    pub variance: f64,
    pub sigma: f64,
    /// Nominal metric divided by its linearized mismatch sigma.
    pub margin_sigma: f64,
    pub six_sigma_margin: f64,
    /// One-sided, first-order Gaussian estimate for this mode reaching zero.
    pub failure_probability: f64,
    /// Decreasing variance contribution, then increasing device index.
    pub culprits: Vec<Culprit>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Metric {
    pub value: f64,
    pub gradient: Gradient,
    pub mismatch: Pelgrom,
}

/// Seevinck coordinates with u = (Q - QB) / sqrt(2). The L and R curves
/// have separate v = (Q + QB) / sqrt(2) at the same u. The two oriented
/// VCVS outputs are Q_L = (u + v_l) / sqrt(2) and -QB_R = (u - v_r) / sqrt(2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ButterflyPoint {
    pub u: f64,
    pub v_l: f64,
    pub v_r: f64,
    /// Signed square side (v_l - v_r) / sqrt(2).
    pub side: f64,
    /// Derivative of the signed side with respect to u.
    pub slope: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    pub q: f64,
    pub qb: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lobe {
    Left,
    Right,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Snm {
    pub curve: Vec<ButterflyPoint>,
    /// Stable Q-low, metastable and stable Q-high intersections, in u order.
    pub states: [State; 3],
    /// Stationary points in left, right order. Sizes are absolute sides.
    pub peaks: [ButterflyPoint; 2],
    pub value: f64,
    /// Clarke generators in lobe order. Keep the two failure modes separate
    /// at a tie, since averaging gradients can cancel mismatch sensitivity.
    pub active: Vec<(Lobe, Metric)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SramReport {
    pub snm_hold: Snm,
    pub snm_read: Snm,
    /// Falling BL voltage at loss of the high-Q branch, WL = BLB = VDD.
    pub wm: Metric,
    pub write_trip: State,
    /// Current from BL through PG_L at the stable Q-low read point.
    pub i_read: Metric,
    pub reverse_solves: usize,
}

#[derive(Clone, Copy)]
enum Bias {
    Hold,
    Read,
    Write(f64),
}

struct Cell {
    mos: [Mos1; 6],
    vdd: f64,
    sigma: [f64; 6],
    solves: usize,
}

fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.
}

const COLLAPSED: &str = "collapsed SRAM eye or lost bistability";

impl Cell {
    fn new(spec: &SramSpec) -> Result<Self> {
        let vdd = spec.vdd;
        if !positive(vdd) || spec.workers == 0 || spec.sweep_points < 5 {
            return Err(error("invalid SRAM supply or sweep configuration"));
        }
        let mut sigma = [0.; 6];
        for (i, m) in spec.devices.iter().enumerate() {
            let pull_up = i % 3 == 0;
            sigma[i] = spec.a_vt[i] / (m.w * m.l).sqrt();
            if (m.kind == MosType::Pmos) != pull_up
                || (m.vto < 0.) != pull_up
                || ![m.w, m.l, m.vto.abs(), m.kp, m.kp * m.w / m.l, sigma[i]]
                    .into_iter()
                    .all(positive)
                || !m.lambda.is_finite()
                || m.lambda < 0.
            {
                return Err(error(format!(
                    "unsupported SRAM device or mismatch at {}",
                    DEVICES[i]
                )));
            }
        }
        // A floating interval in either unloaded VTC invalidates hold SNM.
        for [pu, pd, _] in spec.devices.as_chunks::<3>().0 {
            if vdd <= pd.vto - pu.vto {
                return Err(error(COLLAPSED));
            }
        }
        let dd = Node(2);
        let wl = Node(3);
        let mos = std::array::from_fn(|i| {
            let side = i / 3;
            let (out, gate, bl) = (Node(side), Node(1 - side), Node(4 + side));
            let pins = match i % 3 {
                0 => [out, gate, dd, dd],
                1 => [out, gate, GROUND, GROUND],
                _ => [out, wl, bl, GROUND],
            };
            let m = spec.devices[i];
            Mos1 {
                w: m.w,
                l: m.l,
                vth: m.vto.abs(),
                kp: m.kp,
                lambda: m.lambda,
                isat: 0.,
                gmin: 0.,
                ..Mos1::level1(m.kind, pins)
            }
        });
        Ok(Self {
            mos,
            vdd,
            sigma,
            solves: 0,
        })
    }

    fn row(&self, side: usize, out: f64, input: f64, bias: Bias) -> Row {
        let dd = self.vdd;
        let wl = if matches!(bias, Bias::Hold) { 0. } else { dd };
        let bl = if let Bias::Write(v) = bias { v } else { dd };
        let mut nodes = [out, input, dd, wl, bl, dd];
        nodes.swap(0, side);
        let channels = std::array::from_fn(|k| {
            let m = &self.mos[3 * side + k];
            let x = m.terminals.map(|node| crate::voltage(&nodes, node));
            let (f, j) = m.resist_only(&x);
            // The input convention always puts the storage node on the drain.
            // MOS1 handles the source reversal of a precharged access device.
            Channel {
                i: f[0],
                d: j[0],
                g: j[1],
                s: j[2],
                vds: (x[0] - x[2]).abs(),
            }
        });
        Row { channels }
    }

    fn rows(&self, state: State, bias: Bias) -> [Row; 2] {
        [
            self.row(0, state.q, state.qb, bias),
            self.row(1, state.qb, state.q, bias),
        ]
    }
}

#[derive(Clone, Copy)]
struct Channel {
    i: f64,
    d: f64,
    g: f64,
    s: f64,
    vds: f64,
}

#[derive(Clone, Copy)]
struct Row {
    channels: [Channel; 3],
}

impl Row {
    fn residual(self) -> f64 {
        self.channels.iter().map(|m| m.i).sum()
    }
    fn output(self) -> f64 {
        self.channels.iter().map(|m| m.d).sum()
    }
    fn input(self) -> f64 {
        self.channels[0].g + self.channels[1].g
    }
    fn total(self) -> f64 {
        self.output() + self.input()
    }
    fn pass(self) -> Channel {
        self.channels[2]
    }
}

// Normalized determinant of the physical two-node KCL Jacobian. At an
// intersection its sign distinguishes stable states from the saddle.
fn stability([l, r]: [Row; 2]) -> f64 {
    1. - (l.input() / l.total() + r.input() / r.total())
}

// Eliminate the linear VCVSs before Newton. With d = sqrt(2) u, the two
// inputs are Q_L - d and QB_R + d. Each output thus has a monotone scalar
// residual whose diagonal is F_out + F_in even at a vertical VTC tangent.
#[derive(Clone, Copy)]
struct Section {
    d: f64,
    outputs: State,
    rows: [Row; 2],
}

impl Section {
    fn side(self) -> f64 {
        (self.outputs.q - self.outputs.qb) - self.d
    }

    fn point(self) -> ButterflyPoint {
        ButterflyPoint {
            u: self.d * FRAC_1_SQRT_2,
            v_l: (2. * self.outputs.q - self.d) * FRAC_1_SQRT_2,
            v_r: (2. * self.outputs.qb + self.d) * FRAC_1_SQRT_2,
            side: self.side(),
            slope: -SQRT_2 * stability(self.rows),
        }
    }
}

impl Cell {
    // Safeguarded Newton for monotone increasing DC residuals. Converge
    // in volts, independently of the size of the device currents.
    fn newton(&self, eval: impl Fn(f64) -> (f64, f64)) -> Result<f64> {
        let (mut lo, mut hi) = (0_f64, self.vdd);
        let (fl, fh) = (eval(lo).0, eval(hi).0);
        if !fl.is_finite() || !fh.is_finite() || fl > 0. || fh < 0. {
            return Err(error("SRAM DC root outside supply rails"));
        }
        if fl == 0. {
            return Ok(lo);
        }
        if fh == 0. {
            return Ok(hi);
        }
        let mut x = lo.midpoint(hi);
        for _ in 0..96 {
            let (f, g) = eval(x);
            if !f.is_finite() || !g.is_finite() || g < 0. {
                break;
            }
            if f == 0. {
                return Ok(x);
            }
            if f < 0. {
                lo = x;
            } else {
                hi = x;
            }
            let next = if g > 0. { x - f / g } else { lo.midpoint(hi) };
            if next == x || hi - lo <= f64::EPSILON * self.vdd {
                return Ok(x);
            }
            x = if next > lo && next < hi {
                next
            } else {
                lo.midpoint(hi)
            };
        }
        Err(error("SRAM DC Newton failed"))
    }

    fn root(&self, a: f64, b: f64, f: impl Fn(f64) -> Result<f64>) -> Result<f64> {
        // Brent rejects a non-finite trial, including failed inner DC solves.
        brent(a, b, f64::EPSILON * self.vdd, |x| f(x).unwrap_or(f64::NAN))
    }

    fn rotated_half(&self, side: usize, delta: f64, bias: Bias) -> Result<(f64, Row)> {
        let eval = |out| self.row(side, out, out - delta, bias);
        let out = self.newton(|v| {
            let r = eval(v);
            (r.residual(), r.total())
        })?;
        let row = eval(out);
        if !positive(row.total()) {
            return Err(error(COLLAPSED));
        }
        Ok((out, row))
    }

    fn section(&self, d: f64, bias: Bias) -> Result<Section> {
        let (q, left) = self.rotated_half(0, d, bias)?;
        let (qb, right) = self.rotated_half(1, -d, bias)?;
        Ok(Section {
            d,
            outputs: State { q, qb },
            rows: [left, right],
        })
    }

    fn butterfly(&mut self, bias: Bias, spec: &SramSpec) -> Result<Snm> {
        // The common physical domain ends when either input reaches VDD.
        let low = |side| {
            self.newton(|out| {
                let r = self.row(side, out, self.vdd, bias);
                (r.residual(), r.output())
            })
        };
        let (a, b) = (low(0)? - self.vdd, self.vdd - low(1)?);
        let n = spec.sweep_points - 1;
        let grid = |i: usize| (a * (n - i) as f64 + b * i as f64) / n as f64;
        let sample = |d| self.section(d, bias);
        let curve = BranchPool::map_sweep(
            n + 1,
            spec.workers,
            || Ok(()),
            |_, i| Ok(sample(grid(i))?.point()),
        )?;

        // Locate extrema by slope sign, not by splitting at u=0. Mismatch
        // moves the saddle. Traverse both brackets from the inside out so
        // that reflected cells perform the very same Brent operations.
        let peak = |sign: f64| -> Result<Section> {
            let mut best: Option<Section> = None;
            for (i, pair) in curve.windows(2).enumerate() {
                if sign * pair[0].slope < 0. || sign * pair[1].slope > 0. {
                    continue;
                }
                let x = sign * grid(i);
                let y = sign * grid(i + 1);
                let d = sign
                    * self.root(x.min(y), x.max(y), |t| {
                        Ok(stability(sample(sign * t)?.rows))
                    })?;
                let s = sample(d)?;
                if best.is_none_or(|old| sign * s.side() > sign * old.side()) {
                    best = Some(s);
                }
            }
            let s = best.ok_or_else(|| error(COLLAPSED))?;
            if sign * s.side() <= 64. * f64::EPSILON * self.vdd || s.point().slope.abs() > 1e-10 {
                return Err(error(COLLAPSED));
            }
            Ok(s)
        };
        let (left, right) = (peak(-1.)?, peak(1.)?);
        if left.d >= right.d {
            return Err(error(COLLAPSED));
        }
        let crossing = |lo, hi, stable: bool| -> Result<State> {
            let gap = |d| Ok(sample(d)?.side());
            let tol = 16. * f64::EPSILON * self.vdd;
            let d = if gap(lo)?.abs() <= tol {
                lo
            } else if gap(hi)?.abs() <= tol {
                hi
            } else {
                self.root(lo, hi, gap)?
            };
            let s = sample(d)?;
            let det = stability(s.rows);
            if s.side().abs() > tol || !(if stable { det > 0. } else { det < 0. }) {
                return Err(error(COLLAPSED));
            }
            Ok(s.outputs)
        };
        let states = [
            crossing(a, left.d, true)?,
            crossing(left.d, right.d, false)?,
            crossing(right.d, b, true)?,
        ];
        if states[0].q >= states[0].qb || states[2].q <= states[2].qb {
            return Err(error(COLLAPSED));
        }

        let value = (-left.side()).min(right.side());
        let mut active = Vec::new();
        for (lobe, s, sign) in [(Lobe::Left, left, -1.), (Lobe::Right, right, 1.)] {
            if sign * s.side() - value <= 32. * f64::EPSILON * self.vdd {
                // Stationarity eliminates d*'s motion. The two independent
                // rotated KCL rows have objective sign * (Q_L - QB_R - d).
                let [l, r] = s.rows;
                let jac = [[l.total(), 0.], [0., r.total()]];
                let metric = self.reverse(bias, s.rows, jac, [sign, -sign], sign * s.side(), 0.)?;
                active.push((lobe, metric));
            }
        }
        Ok(Snm {
            curve,
            states,
            peaks: [left.point(), right.point()],
            value,
            active,
        })
    }
}

impl Cell {
    fn read_current(&mut self, state: State) -> Result<Metric> {
        let rows @ [l, r] = self.rows(state, Bias::Read);
        let jac = [[l.output(), l.input()], [r.input(), r.output()]];
        // BL current is the negative of PG_L drain current, including
        // both its explicit parameter dependence and the motion of Q.
        let pg = l.pass();
        self.reverse(Bias::Read, rows, jac, [-pg.d, 0.], -pg.i, -1.)
    }

    fn write_margin(&mut self, read: &Snm) -> Result<(State, Metric)> {
        let [_, saddle, high] = read.states;
        let start = high.q - high.qb;
        let end = saddle.q - saddle.qb;
        // Continue in d = Q - QB. The right inverter fixes QB at each d.
        // Invert the left KCL for BL. This follows the high-Q equilibrium
        // through a vertical tangent in the usual Q versus BL sweep.
        let branch = |d: f64| -> Result<(State, f64, [Row; 2])> {
            if d == start || d == end {
                let state = if d == start { high } else { saddle };
                return Ok((state, self.vdd, self.rows(state, Bias::Read)));
            }
            let (qb, r) = self.rotated_half(1, -d, Bias::Read)?;
            let q = qb + d;
            let left = |bl| self.row(0, q, qb, Bias::Write(bl));
            let bl = self.newton(|v| {
                let l = left(v);
                (-l.residual(), -l.pass().s)
            })?;
            Ok((State { q, qb }, bl, [left(bl), r]))
        };
        // dBL/dd = -det(J) / ((F_R,out + F_R,in) F_L,BL).
        // Take the first loss of stability as BL falls from VDD.
        let n = read.curve.len() - 1;
        let mut upper = start;
        for i in 1..=n {
            let lower = end + (start - end) * ((n - i) as f64 / n as f64);
            let det = |d| Ok(stability(branch(d)?.2));
            if det(lower)? <= 0. {
                let d = self.root(lower, upper, det)?;
                let (state, bl, rows @ [l, r]) = branch(d)?;
                if !(bl > 0. && bl < self.vdd && l.pass().s < 0.) || stability(rows).abs() > 1e-10 {
                    return Err(error("unresolved SRAM write fold"));
                }
                // At the fold, dBL/dd = 0. Holding d fixed leaves a regular
                // IFT in (QB, BL), even though J in (Q, QB) is singular.
                let jac = [[l.total(), l.pass().s], [r.total(), 0.]];
                let wm = self.reverse(Bias::Write(bl), rows, jac, [0., 1.], bl, 0.)?;
                return Ok((state, wm));
            }
            upper = lower;
        }
        Err(error("missing SRAM write trip"))
    }

    // One transpose solve J^T z = objective_x. Contract objective_p - z^T F_p
    // locally. No parameter-dependent forward or reverse solves are needed.
    fn reverse(
        &mut self,
        bias: Bias,
        rows: [Row; 2],
        jac: [[f64; 2]; 2],
        rhs: [f64; 2],
        value: f64,
        direct_pg: f64,
    ) -> Result<Metric> {
        let mut matrix = Matrix::new(2);
        for (i, row) in jac.into_iter().enumerate() {
            for (j, g) in row.into_iter().enumerate() {
                matrix.add(i, j, g);
            }
        }
        let z = solve_transpose(&matrix, &rhs, &Backend::Auto)?;
        self.solves += 1;
        let mut gradient = [0.; SUPPLY + 1];
        for (i, m) in self.mos.iter().enumerate() {
            let c = rows[i / 3].channels[i % 3];
            let weight = if i == 2 { direct_pg } else { 0. } - z[i / 3];
            // Channel-only MOS1 scales as kp W/L (1 + lambda |Vds|).
            // A signed VTO shift is a negative gate shift in either orientation.
            let partials = [
                c.i / m.w,
                -c.i / m.l,
                -c.g,
                c.i / m.kp,
                c.i * c.vds / (1. + m.lambda * c.vds),
            ];
            for (j, part) in partials.into_iter().enumerate() {
                gradient[i * FIELDS.len() + j] = weight * part;
            }
            let supply = match i % 3 {
                0 => c.s,
                1 => 0.,
                _ => {
                    let wl = if matches!(bias, Bias::Hold) { 0. } else { c.g };
                    let bit = if i == 2 && matches!(bias, Bias::Write(_)) {
                        0.
                    } else {
                        c.s
                    };
                    wl + bit
                }
            };
            gradient[SUPPLY] += weight * supply;
        }
        if !positive(value) || !gradient.iter().all(|v| v.is_finite()) {
            return Err(error("invalid SRAM metric or adjoint"));
        }
        let loadings = self
            .sigma
            .iter()
            .enumerate()
            .map(|(i, sigma)| sigma * gradient[i * FIELDS.len() + 2])
            .collect();
        let screen = RareEventScreen::new(value, loadings)?;
        let estimate = screen.estimate_yield(YieldLimit::Lower(0.))?;
        let sigma = screen.sigma();
        let variance = sigma * sigma;
        let six_sigma_margin = value - 6. * sigma;
        if !positive(variance) || !positive(estimate.margin_sigma) || !six_sigma_margin.is_finite()
        {
            return Err(error("invalid SRAM mismatch budget"));
        }
        let culprits = screen
            .ranked_draws(6)
            .into_iter()
            .map(|(device, loading)| Culprit {
                device,
                sigma_vto: self.sigma[device],
                loading,
                variance_fraction: (loading / sigma).powi(2),
            })
            .collect();
        let mismatch = Pelgrom {
            variance,
            sigma,
            margin_sigma: estimate.margin_sigma,
            six_sigma_margin,
            failure_probability: estimate.failure_probability,
            culprits,
        };
        Ok(Metric {
            value,
            gradient,
            mismatch,
        })
    }
}

/// Compute both butterfly curves, their active-lobe adjoints and the write
/// and read budgets. Reject missing stable states or a missing write fold.
pub fn analyze(spec: &SramSpec) -> Result<SramReport> {
    let mut cell = Cell::new(spec)?;
    let snm_hold = cell.butterfly(Bias::Hold, spec)?;
    let snm_read = cell.butterfly(Bias::Read, spec)?;
    let (write_trip, wm) = cell.write_margin(&snm_read)?;
    let i_read = cell.read_current(snm_read.states[0])?;
    Ok(SramReport {
        snm_hold,
        snm_read,
        wm,
        write_trip,
        i_read,
        reverse_solves: cell.solves,
    })
}

impl Culprit {
    pub fn parameter(&self) -> String {
        format!("{}.vto", DEVICES[self.device])
    }
}

impl SramReport {
    // All floats are written by bits, including signed zeros. Frame each
    // variable-length section and exclude the execution thread count.
    fn canonical_bytes(&self) -> Vec<u8> {
        fn metric(bytes: &mut Vec<u8>, m: &Metric) {
            let p = &m.mismatch;
            bytes.extend(m.value.to_le_bytes());
            bytes.extend(m.gradient.into_iter().flat_map(f64::to_le_bytes));
            bytes.extend(
                [
                    p.variance,
                    p.sigma,
                    p.margin_sigma,
                    p.six_sigma_margin,
                    p.failure_probability,
                ]
                .into_iter()
                .flat_map(f64::to_le_bytes),
            );
            bytes.extend((p.culprits.len() as u64).to_le_bytes());
            for c in &p.culprits {
                bytes.extend((c.device as u64).to_le_bytes());
                bytes.extend(c.sigma_vto.to_le_bytes());
                bytes.extend(c.loading.to_le_bytes());
                bytes.extend(c.variance_fraction.to_le_bytes());
            }
        }
        let mut bytes = b"SRAM6T-DC-v1".to_vec();
        for snm in [&self.snm_hold, &self.snm_read] {
            bytes.extend(snm.value.to_le_bytes());
            bytes.extend((snm.curve.len() as u64).to_le_bytes());
            for p in snm.curve.iter().chain(&snm.peaks) {
                bytes.extend(
                    [p.u, p.v_l, p.v_r, p.side, p.slope]
                        .into_iter()
                        .flat_map(f64::to_le_bytes),
                );
            }
            for s in snm.states {
                bytes.extend(s.q.to_le_bytes());
                bytes.extend(s.qb.to_le_bytes());
            }
            bytes.extend((snm.active.len() as u64).to_le_bytes());
            for (lobe, m) in &snm.active {
                bytes.push(*lobe as u8);
                metric(&mut bytes, m);
            }
        }
        metric(&mut bytes, &self.wm);
        bytes.extend(self.write_trip.q.to_le_bytes());
        bytes.extend(self.write_trip.qb.to_le_bytes());
        metric(&mut bytes, &self.i_read);
        bytes.extend((self.reverse_solves as u64).to_le_bytes());
        bytes
    }

    /// Lowercase SHA-256 of the entire result in canonical sweep and lobe order.
    pub fn sha256(&self) -> String {
        portable_sha::hex(&portable_sha::sha256_bytes(&self.canonical_bytes()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use MosType::{Nmos, Pmos};

    fn fixture(symmetric: bool) -> SramSpec {
        let fet = |kind, w: f64, l: f64, vto, kp: f64, lambda| Transistor {
            kind,
            w: w * 1e-9,
            l: l * 1e-9,
            vto,
            kp: kp * 1e-6,
            lambda,
        };
        let mut devices = [
            fet(Pmos, 110., 50., -0.29, 100., 0.14),
            fet(Nmos, 210., 50., 0.26, 205., 0.12),
            fet(Nmos, 150., 50., 0.25, 190., 0.16),
            fet(Pmos, 115., 51., -0.27, 105., 0.11),
            fet(Nmos, 200., 49., 0.28, 198., 0.10),
            fet(Nmos, 143., 51., 0.27, 200., 0.13),
        ];
        if symmetric {
            devices.copy_within(0..3, 3);
        }
        SramSpec {
            vdd: 1.,
            devices,
            a_vt: [3e-9; 6],
            sweep_points: 129,
            workers: 1,
        }
    }

    // Independent value-only oracle. It uses no solver stamps, Jacobians,
    // rotated Newton solves, adjoints, or production search brackets.
    fn current(m: Transistor, drain: f64, gate: f64, source: f64) -> f64 {
        let polarity = if m.kind == Pmos { -1. } else { 1. };
        let vds = (drain - source).abs();
        let overdrive = polarity * (gate - m.vto) - (polarity * drain).min(polarity * source);
        let drop = vds.min(overdrive.max(0.));
        (drain - source).signum()
            * (m.w / m.l)
            * m.kp
            * (overdrive * drop - 0.5 * drop * drop)
            * (1. + m.lambda * vds)
    }

    fn zero(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
        let (fa, fb) = (f(a), f(b));
        if fa == 0. {
            return a;
        }
        if fb == 0. {
            return b;
        }
        assert!(fa < 0. && fb > 0., "unbracketed oracle root {fa} {fb}");
        for _ in 0..64 {
            let x = a.midpoint(b);
            let fx = f(x);
            if fx == 0. || x == a || x == b {
                return x;
            }
            if fx < 0. {
                a = x;
            } else {
                b = x;
            }
        }
        a.midpoint(b)
    }

    fn maximum(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
        for _ in 0..96 {
            let step = (b - a) / 3.;
            let (x, y) = (a + step, b - step);
            if x == a || y == b {
                break;
            }
            if f(x) < f(y) {
                a = x;
            } else {
                b = y;
            }
        }
        f(a.midpoint(b))
    }

    fn oracle(spec: &SramSpec) -> [f64; 4] {
        let v = spec.vdd;
        let m = spec.devices;
        let kcl = |i: usize, out, input, wl, bl| {
            current(m[i], out, input, v)
                + current(m[i + 1], out, input, 0.)
                + current(m[i + 2], out, wl, bl)
        };
        let right = |q, wl| zero(0., v, |qb| kcl(3, qb, q, wl, v));
        let equilibrium = |q, wl| kcl(0, q, right(q, wl), wl, v);
        let saddle = |wl| zero(0.3 * v, 0.7 * v, |q| -equilibrium(q, wl));
        let snm = |wl| {
            // Trace the ordinary left VTC by gate voltage x. Intersect
            // the opposite VTC with the square diagonal through (q, x).
            let side = |x| {
                let q = zero(0., v, |out| kcl(0, out, x, wl, v));
                x - zero(0., v, |qb| kcl(3, qb, q + (qb - x), wl, v))
            };
            // For this fixture the two peaks straddle half supply.
            let mid = 0.5 * v;
            maximum(0., mid, side).min(maximum(mid, v, |x| -side(x)))
        };
        // At fixed Q, first solve the ordinary right VTC, then the
        // bitline voltage. Directly minimize BL along the high-Q branch.
        let high = zero(0.7 * v, v, |q| equilibrium(q, v));
        let wm = -maximum(saddle(v), high, |q| {
            let qb = right(q, v);
            -zero(0., v, |bl| -kcl(0, q, qb, v, bl))
        });
        let low = zero(0., 0.3 * v, |q| equilibrium(q, v));
        [snm(0.), snm(v), wm, -current(m[2], low, v, v)]
    }

    fn parameter(spec: &mut SramSpec, axis: usize) -> &mut f64 {
        if axis == SUPPLY {
            return &mut spec.vdd;
        }
        let m = &mut spec.devices[axis / 5];
        match axis % 5 {
            0 => &mut m.w,
            1 => &mut m.l,
            2 => &mut m.vto,
            3 => &mut m.kp,
            _ => &mut m.lambda,
        }
    }

    fn relative(a: f64, reference: f64) -> f64 {
        if a == reference {
            0.
        } else {
            ((a - reference) / reference).abs()
        }
    }

    #[test]
    fn asymmetric_all_parameters() -> Result<()> {
        let mut spec = fixture(false);
        let report = analyze(&spec)?;
        assert_eq!(report.snm_hold.active.len(), 1);
        assert_eq!(report.snm_read.active.len(), 1);
        assert_eq!(report.reverse_solves, 4);
        let cell = Cell::new(&spec)?;
        for (eye, bias) in [
            (&report.snm_hold, Bias::Hold),
            (&report.snm_read, Bias::Read),
        ] {
            assert!(eye.curve.windows(2).all(|p| p[0].u < p[1].u));
            for p in eye.curve.iter().chain(&eye.peaks) {
                let v1 = (p.u + p.v_l) / SQRT_2;
                let v2 = (p.u - p.v_r) / SQRT_2;
                let l = cell.row(0, v1, (p.v_l - p.u) / SQRT_2, bias);
                let r = cell.row(1, -v2, (p.v_r + p.u) / SQRT_2, bias);
                assert!(l.residual().abs().max(r.residual().abs()) < 1e-17);
                assert!((p.side - (p.v_l - p.v_r) / SQRT_2).abs() < 1e-15);
            }
            for (p, sign) in eye.peaks.iter().zip([-1., 1.]) {
                assert!(p.slope.abs() < 1e-12);
                assert!(eye.curve.iter().all(|s| sign * (p.side - s.side) > 0.));
            }
            assert_eq!(eye.value, (-eye.peaks[0].side).min(eye.peaks[1].side));
        }
        let fold = cell.rows(report.write_trip, Bias::Write(report.wm.value));
        assert!(fold.iter().all(|row| row.residual().abs() < 1e-17));
        assert!(stability(fold).abs() < 1e-12);
        assert!(report.wm.gradient.iter().all(|g| *g != 0.));
        let metrics = [
            &report.snm_hold.active[0].1,
            &report.snm_read.active[0].1,
            &report.wm,
            &report.i_read,
        ];
        for (m, nominal) in metrics.iter().zip(oracle(&spec)) {
            assert!(
                relative(m.value, nominal) <= 1e-12,
                "{} vs {nominal}",
                m.value
            );
        }
        let sparse = analyze(&SramSpec {
            sweep_points: 18,
            ..spec.clone()
        })?;
        assert_eq!(sparse.reverse_solves, report.reverse_solves);
        for (m, other) in metrics.iter().zip([
            &sparse.snm_hold.active[0].1,
            &sparse.snm_read.active[0].1,
            &sparse.wm,
            &sparse.i_read,
        ]) {
            assert!(relative(m.value, other.value) < 1e-12);
            for (g, reference) in m.gradient.into_iter().zip(other.gradient) {
                assert!(relative(g, reference) < 1e-10);
            }
        }
        let mut worst = [0_f64; 4];
        let mut checked = 0;
        for axis in 0..31 {
            let h = parameter(&mut spec, axis).abs() * 5e-5;
            let central = |step: f64| {
                let sample = |delta| {
                    let mut trial = spec.clone();
                    *parameter(&mut trial, axis) += delta;
                    oracle(&trial)
                };
                let (plus, minus) = (sample(step), sample(-step));
                std::array::from_fn::<_, 4, _>(|i| (plus[i] - minus[i]) / (2. * step))
            };
            let (coarse, fine) = (central(h), central(h / 2.));
            for (i, m) in metrics.iter().enumerate() {
                let adj = m.gradient[axis];
                let richardson = (4. * fine[i] - coarse[i]) / 3.;
                for fd in [coarse[i], fine[i], richardson] {
                    let e = relative(adj, fd);
                    assert!(
                        e <= 1e-6,
                        "metric {i} axis {axis} adj {adj} FD {fd} rel {e}"
                    );
                    worst[i] = worst[i].max(e);
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 124);
        println!(
            "124 derivatives, {} reverse solves, worst relative errors {worst:?}",
            report.reverse_solves
        );
        Ok(())
    }

    #[test]
    fn symmetric_clarke_pelgrom_determinism_and_guards() -> Result<()> {
        let spec = fixture(true);
        let one = analyze(&spec)?;
        for eye in [&one.snm_hold, &one.snm_read] {
            assert_eq!(eye.active.len(), 2);
            assert_eq!(-eye.peaks[0].side, eye.peaks[1].side);
            assert_eq!(eye.active[0].0, Lobe::Left);
            assert_eq!(eye.active[1].0, Lobe::Right);
            let left = &eye.active[0].1;
            let right = &eye.active[1].1;
            assert_ne!(left.gradient, right.gradient);
            assert_eq!(left.mismatch.culprits[0].parameter(), "PD_R.vto");
            assert_eq!(right.mismatch.culprits[0].parameter(), "PD_L.vto");
            assert_eq!(left.gradient[..15], right.gradient[15..30]);
            assert_eq!(left.gradient[15..30], right.gradient[..15]);
            for (_, m) in &eye.active {
                let p = &m.mismatch;
                let variance = spec
                    .devices
                    .iter()
                    .enumerate()
                    .map(|(i, t)| (m.gradient[i * 5 + 2] * spec.a_vt[i]).powi(2) / (t.w * t.l))
                    .sum::<f64>();
                let sigma = variance.sqrt();
                assert!(relative(p.variance, variance) < 1e-14);
                assert!(relative(p.sigma, sigma) < 1e-14);
                assert!(relative(p.margin_sigma, eye.value / sigma) < 1e-14);
                assert!((p.six_sigma_margin - (eye.value - 6. * sigma)).abs() < 1e-15);
                assert_eq!(p.culprits.len(), 6);
                assert!(p
                    .culprits
                    .windows(2)
                    .all(|c| c[0].variance_fraction >= c[1].variance_fraction));
                for c in &p.culprits {
                    let i = c.device;
                    let t = spec.devices[i];
                    let sv = spec.a_vt[i] / (t.w * t.l).sqrt();
                    assert_eq!(c.sigma_vto, sv);
                    assert_eq!(c.loading, sv * m.gradient[5 * i + 2]);
                    assert!(relative(c.variance_fraction, c.loading.powi(2) / variance) < 1e-14);
                }
            }
        }
        assert_eq!(
            one.snm_read.active[0].1.mismatch.culprits[1].parameter(),
            "PG_L.vto"
        );
        assert_eq!(
            one.snm_hold.active[0].1.mismatch.culprits[1].parameter(),
            "PU_L.vto"
        );
        assert_eq!(one.reverse_solves, 6);
        // A signed PD_L threshold perturbation selects opposite generators.
        // Compare both one-sided derivatives to the independent VTC oracle.
        let nominal = oracle(&spec);
        for direction in [-1., 1.] {
            let shifted = |h| {
                let mut trial = spec.clone();
                trial.devices[1].vto += direction * h;
                oracle(&trial)
            };
            let h = 1e-5;
            let (full, half) = (shifted(h), shifted(h / 2.));
            for (i, eye) in [&one.snm_hold, &one.snm_read].into_iter().enumerate() {
                let slope = eye
                    .active
                    .iter()
                    .map(|(_, m)| direction * m.gradient[7])
                    .fold(f64::INFINITY, f64::min);
                let fd = (4. * (half[i] - nominal[i]) - (full[i] - nominal[i])) / h;
                assert!(relative(slope, fd) < 1e-6);
            }
        }
        assert!(one.snm_hold.active[0].1.mismatch.six_sigma_margin > 0.);
        assert!(one.snm_read.active[0].1.mismatch.six_sigma_margin < 0.);
        let four = analyze(&SramSpec {
            workers: 4,
            ..spec.clone()
        })?;
        assert_eq!(one, four);
        assert_eq!(one.canonical_bytes(), four.canonical_bytes());
        assert_eq!(one.sha256(), four.sha256());
        assert_eq!(one.sha256().len(), 64);
        println!(
            "symmetric hold {} read {} WM {} I_read {} SHA-256 {}",
            one.snm_hold.value,
            one.snm_read.value,
            one.wm.value,
            one.i_read.value,
            one.sha256()
        );

        let invalid = |edit: fn(&mut SramSpec)| {
            let mut bad = spec.clone();
            edit(&mut bad);
            analyze(&bad).unwrap_err().to_string()
        };
        assert!(invalid(|s| s.vdd = 0.3).contains(COLLAPSED));
        // The hold curve remains valid, but overwhelming access devices
        // remove read bistability at nominal supply.
        assert!(invalid(|s| {
            s.devices[2].w *= 1000.;
            s.devices[5].w *= 1000.;
        })
        .contains(COLLAPSED));
        invalid(|s| s.vdd = 0.);
        invalid(|s| s.vdd = f64::NAN);
        invalid(|s| s.workers = 0);
        invalid(|s| s.sweep_points = 1);
        invalid(|s| s.a_vt[1] = 0.);
        invalid(|s| s.a_vt[3] = -1.);
        invalid(|s| s.a_vt[0] = f64::INFINITY);
        invalid(|s| s.devices[0].kind = Nmos);
        invalid(|s| s.devices[2].w = 0.);
        invalid(|s| s.devices[3].l = -1.);
        invalid(|s| s.devices[4].vto = -0.3);
        invalid(|s| s.devices[5].kp = f64::NAN);
        invalid(|s| s.devices[5].lambda = -0.1);
        invalid(|s| s.devices[2].w *= 0.001);
        Ok(())
    }
}
