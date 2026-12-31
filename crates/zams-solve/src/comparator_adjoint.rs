//! Strobe sensitivities of an eleven-transistor StrongARM comparator.
//!
//! The input pair discharges two internal nodes through a clocked tail. Each
//! node feeds the source of a cross-coupled NMOS. Cross-coupled PMOS pull up
//! the outputs. Four clocked PMOS reset both pairs of nodes. MOS1 channels
//! use explicit lumped parasitics, including gate-drain and pad-output coupling.
//! All quantities use SI units. VTO is polarity-normalized as in [Mos1].
//!
//! Fixed-step backward Euler and linear interpolation define the discrete
//! waveform. The reverse pass differentiates its converged KCL equations.
//! One sweep each suffices for delay, final differential and offset, plus
//! one per active kickback sample, independent of the number of parameters.
//! Projecting and returning the derivatives still costs O(parameters).

use crate::adjoint::PencilLu;
use crate::linear::{all_finite, parallel_indexed_jobs, Matrix};
use crate::sparse_lu::SparseLuBackend;
use crate::{error, Mos1, MosType, Node, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Index, IndexMut};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Device {
    InputP,
    InputN,
    LatchNP,
    LatchNN,
    LatchPP,
    LatchPN,
    PrechargeP,
    PrechargeN,
    ResetP,
    ResetN,
    Tail,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Parameter {
    W(Device),
    L(Device),
    Vto(Device),
    Kp(Device),
    Lambda(Device),
    CLoadP,
    CLoadN,
    CGdP,
    CGdN,
    CCoupP,
    CCoupN,
    CInP,
    CInN,
    CDrainP,
    CDrainN,
    CTail,
    RSrcP,
    RSrcN,
    Vdd,
    Vcm,
}

use Device::*;
use Parameter::*;

/// Start with the asymmetric example in [Comparator::default] and index by
/// [Parameter] to read or change individual device or parasitic values.
#[derive(Clone, Debug)]
pub struct Comparator(BTreeMap<Parameter, f64>);

impl Index<Parameter> for Comparator {
    type Output = f64;

    fn index(&self, p: Parameter) -> &f64 {
        &self.0[&p]
    }
}

impl IndexMut<Parameter> for Comparator {
    fn index_mut(&mut self, p: Parameter) -> &mut f64 {
        self.0.get_mut(&p).expect("complete comparator netlist")
    }
}

/// CLK ramps from zero at t=0 to VDD at clock_rise. Evaluation ends at
/// steps * dt. The two Thevenin sources are Vcm +/- v_in/2.
#[derive(Clone, Copy, Debug)]
pub struct Strobe {
    pub dt: f64,
    pub steps: usize,
    pub clock_rise: f64,
    pub v_in: f64,
    pub v_th_dec: f64,
    pub offset_bracket: [f64; 2],
}

impl Default for Strobe {
    fn default() -> Self {
        Self {
            dt: 1e-12,
            steps: 115,
            clock_rise: 70e-12,
            v_in: 0.0045,
            v_th_dec: 0.26,
            offset_bracket: [-0.12, 0.12],
        }
    }
}

/// An independent one-standard-deviation mismatch on a requested parameter.
#[derive(Clone, Copy, Debug)]
pub enum Variation {
    /// Additive MOS parameter coefficient in native units times metres.
    /// The standard deviation is A / sqrt(W L).
    Pelgrom(f64),
    /// Fraction of nominal value, e.g. for load capacitance.
    Relative(f64),
    Absolute(f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Culprit {
    pub parameter: Parameter,
    pub sigma: f64,
    /// Signed offset change in V per standard normal draw.
    pub sensitivity: f64,
    pub variance: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct KickbackSample {
    pub step: usize,
    pub sign: f64,
    /// Generator of the Clarke subdifferential, in request order.
    pub gradient: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    pub parameters: Vec<Parameter>,
    /// First |outp - outn| crossing relative to the 50% CLK edge.
    pub t_decision: f64,
    pub v_os_dyn: f64,
    pub v_kick_peak: f64,
    /// End-of-evaluation outp - outn at the specified input.
    pub delta_v_out: f64,
    /// All gradients are in request order.
    pub d_t_decision: Vec<f64>,
    pub d_v_os_dyn: Vec<f64>,
    pub d_delta_v_out: Vec<f64>,
    /// One member for a smooth peak. At a tie take the convex hull.
    pub kickback_bundle: Vec<KickbackSample>,
    /// Partial derivative of the final differential w.r.t. input at the root.
    pub offset_gain: f64,
    /// Standard deviation of the linearized offset under independent draws.
    pub sigma_vos_dyn: f64,
    /// Descending variance, then parameter order.
    pub culprits: Vec<Culprit>,
    pub reverse_sweeps: usize,
    pub transpose_solves: usize,
}

const IP: usize = 0;
const IN: usize = 1;
const OP: usize = 2;
const ON: usize = 3;
const DP: usize = 4;
const DN: usize = 5;
const TAIL: usize = 6;
const N: usize = 7;
const VDD: usize = N;
const CLK: usize = N + 1;
const GND: usize = N + 2;
type State = [f64; N];

// D, G, S. All PMOS sources are on VDD. The positive input discharges OP.
const MOS: [(Device, [usize; 3]); 11] = [
    (InputP, [DP, IP, TAIL]),
    (InputN, [DN, IN, TAIL]),
    (LatchNP, [OP, ON, DP]),
    (LatchNN, [ON, OP, DN]),
    (LatchPP, [OP, ON, VDD]),
    (LatchPN, [ON, OP, VDD]),
    (PrechargeP, [OP, CLK, VDD]),
    (PrechargeN, [ON, CLK, VDD]),
    (ResetP, [DP, CLK, VDD]),
    (ResetN, [DN, CLK, VDD]),
    (Tail, [TAIL, CLK, GND]),
];

const CAPS: [(Parameter, usize, usize); 11] = [
    (CLoadP, OP, GND),
    (CLoadN, ON, GND),
    (CGdP, IP, DP),
    (CGdN, IN, DN),
    (CCoupP, IP, OP),
    (CCoupN, IN, ON),
    (CInP, IP, GND),
    (CInN, IN, GND),
    (CDrainP, DP, GND),
    (CDrainN, DN, GND),
    (CTail, TAIL, GND),
];

impl Default for Comparator {
    fn default() -> Self {
        let mut p = BTreeMap::from([
            (CLoadP, 12.0e-15),
            (CLoadN, 12.6e-15),
            (CGdP, 0.7e-15),
            (CGdN, 0.74e-15),
            (CCoupP, 0.85e-15),
            (CCoupN, 0.80e-15),
            (CInP, 4.0e-15),
            (CInN, 4.2e-15),
            (CDrainP, 4.0e-15),
            (CDrainN, 3.9e-15),
            (CTail, 2.0e-15),
            (RSrcP, 12e3),
            (RSrcN, 13e3),
            (Vdd, 1.2),
            (Vcm, 0.87),
        ]);
        for (device, [_, _, source]) in MOS {
            let width = match device {
                InputP => 3.6,
                InputN => 3.5,
                LatchNP | LatchNN => 4.,
                LatchPP | LatchPN => 5.,
                PrechargeP | PrechargeN => 2.5,
                ResetP | ResetN => 1.8,
                Tail => 7.,
            };
            let pm = source == VDD;
            p.extend([
                (W(device), width * 1e-6),
                (L(device), 0.18e-6),
                (Vto(device), if pm { 0.31 } else { 0.30 }),
                (Kp(device), if pm { 115e-6 } else { 220e-6 }),
                (Lambda(device), 0.12),
            ]);
        }
        Self(p)
    }
}

struct Latch {
    mos: [Mos1; MOS.len()],
    c: Matrix,
    r: [f64; 2],
    vdd: f64,
    vcm: f64,
    spec: Strobe,
}

struct Trace {
    input: f64,
    samples: Vec<State>,
}

fn differential(x: &State) -> f64 {
    x[OP] - x[ON]
}

impl Trace {
    fn output(&self) -> f64 {
        differential(self.samples.last().unwrap())
    }
}

impl Latch {
    fn new(p: &Comparator, spec: Strobe) -> Result<Self> {
        let Strobe {
            dt,
            steps,
            clock_rise,
            v_in,
            v_th_dec,
            offset_bracket: [lo, hi],
        } = spec;
        let (vdd, vcm) = (p[Vdd], p[Vcm]);
        for (&key, &value) in &p.0 {
            if !value.is_finite() || value < 0. || (value == 0. && !matches!(key, Lambda(_))) {
                return Err(error(format!("invalid comparator parameter {key:?}")));
            }
        }
        if !all_finite(&[
            dt,
            dt.recip(),
            dt * steps as f64,
            clock_rise,
            v_in,
            v_th_dec,
            lo,
            hi,
        ]) || dt <= 0.
            || steps == 0
            || clock_rise <= 0.
            || v_th_dec <= 0.
            || v_th_dec >= vdd
            || lo >= hi
            || [lo, hi, v_in]
                .iter()
                .any(|v| 0.5 * v.abs() > vcm.min(vdd - vcm))
        {
            return Err(error("invalid comparator strobe, input rails or bracket"));
        }

        let mos = MOS.map(|(device, [d, g, s])| {
            let (kind, body) = if s == VDD {
                (MosType::Pmos, VDD)
            } else {
                (MosType::Nmos, GND)
            };
            let mut m = Mos1::level1(kind, [d, g, s, body].map(Node));
            // Only channel current enters the parameter pullback below.
            m.isat = 0.;
            m.gmin = 0.;
            m.w = p[W(device)];
            m.l = p[L(device)];
            m.vth = p[Vto(device)];
            m.kp = p[Kp(device)];
            m.lambda = p[Lambda(device)];
            m
        });
        let mut c = Matrix::new(N);
        for (key, a, b) in CAPS {
            c.add(a, a, p[key]);
            if b != GND {
                c.add(b, b, p[key]);
                c.add(a, b, -p[key]);
                c.add(b, a, -p[key]);
            }
        }
        Ok(Self {
            mos,
            c,
            r: [p[RSrcP], p[RSrcN]],
            vdd,
            vcm,
            spec,
        })
    }

    fn clock(&self, step: usize) -> f64 {
        (step as f64 * self.spec.dt / self.spec.clock_rise).min(1.)
    }

    // With CLK low the drains are precharged to VDD. Starting discharged,
    // the tail rises until both channel-only input devices are cut off.
    fn tail_cutoffs(&self, vp: f64, vn: f64) -> [f64; 2] {
        let [p, n, ..] = &self.mos;
        [vp - p.vth, vn - n.vth]
    }

    fn initial(&self, input: f64) -> State {
        let vp = self.vcm + 0.5 * input;
        let vn = self.vcm - 0.5 * input;
        let [p, n] = self.tail_cutoffs(vp, vn);
        [
            vp,
            vn,
            self.vdd,
            self.vdd,
            self.vdd,
            self.vdd,
            p.max(n).max(0.),
        ]
    }

    // C is symmetric, so the same product propagates the adjoint history.
    fn history(&self, dx: &State) -> State {
        std::array::from_fn(|i| {
            self.c.row(i).iter().map(|&(j, c)| c * dx[j]).sum::<f64>() / self.spec.dt
        })
    }

    fn stamp(
        &self,
        x: &State,
        input: f64,
        step: usize,
        g: &mut Matrix,
    ) -> (State, [Channel; MOS.len()]) {
        g.reset_rows(N);
        let mut f = [0.; N];
        let source = self.initial(input);
        for i in [IP, IN] {
            f[i] = (x[i] - source[i]) / self.r[i];
            g.add(i, i, 1. / self.r[i]);
        }
        let clock = self.clock(step);
        let channels = std::array::from_fn(|k| {
            let m = &self.mos[k];
            let bias = m.terminals.map(|Node(i)| match i {
                VDD => self.vdd,
                CLK => clock * self.vdd,
                GND => 0.,
                _ => x[i],
            });
            let (current, jac) = m.resist_only(&bias);
            let mut rail = 0.;
            let [Node(d), _, Node(s), _] = m.terminals;
            f[d] += current[0];
            if s < N {
                f[s] -= current[0];
            }
            for (Node(j), df) in m.terminals.into_iter().zip(jac) {
                match j {
                    VDD => rail += df,
                    CLK => rail += clock * df,
                    GND => (),
                    _ => {
                        g.add(d, j, df);
                        if s < N {
                            g.add(s, j, -df);
                        }
                    }
                }
            }
            Channel {
                current: current[0],
                gm: jac[1],
                rail,
                vds: (bias[0] - bias[2]).abs(),
            }
        });
        (f, channels)
    }

    fn simulate(&self, input: f64) -> Result<Trace> {
        let mut samples = Vec::new();
        samples
            .try_reserve_exact(self.spec.steps.saturating_add(1))
            .map_err(|_| error("comparator trajectory too large"))?;
        let mut x = self.initial(input);
        samples.push(x);
        let mut lu = PencilLu::new();
        let mut g = Matrix::new(N);
        for step in 1..=self.spec.steps {
            let prev = x;
            let mut converged = false;
            for _ in 0..32 {
                let (flow, _) = self.stamp(&x, input, step, &mut g);
                let history = self.history(&std::array::from_fn(|i| x[i] - prev[i]));
                let mut dx: State = std::array::from_fn(|i| -(flow[i] + history[i]));
                lu.factor(&g, &self.c, self.spec.dt.recip())?
                    .solve(&mut dx, &mut [0.; N]);
                if !all_finite(&dx) {
                    return Err(error("non-finite comparator Newton correction"));
                }
                for i in 0..N {
                    x[i] += dx[i];
                }
                if dx.iter().all(|v| v.abs() <= 4. * f64::EPSILON * self.vdd) {
                    converged = true;
                    break;
                }
            }
            if !converged || !all_finite(&x) {
                return Err(error(format!("comparator Newton failure at step {step}")));
            }
            samples.push(x);
        }
        Ok(Trace { input, samples })
    }
}

struct Channel {
    current: f64,
    gm: f64,
    rail: f64,
    vds: f64,
}

impl Latch {
    // Brent-Dekker on forward transients only. Keep the two endpoint
    // trajectories so that the winning one needs no replay or differentiation
    // of the root-finder iterations. b is the endpoint with smaller residual.
    fn offset(&self) -> Result<Trace> {
        let [lo, hi] = self.spec.offset_bracket;
        let mut a = self.simulate(lo)?;
        let mut b = self.simulate(hi)?;
        if a.output() != 0. && b.output() != 0. && a.output().signum() == b.output().signum() {
            return Err(error("unbracketed dynamic offset"));
        }
        if a.output().abs() < b.output().abs() {
            std::mem::swap(&mut a, &mut b);
        }
        let (mut c, mut fc) = (a.input, a.output());
        let mut d = c;
        let mut bisected = true;
        let tol = f64::EPSILON * self.vdd;
        for _ in 0..100 {
            let (x, y) = (a.input, b.input);
            let (fx, fy) = (a.output(), b.output());
            if fy == 0. || (x - y).abs() <= tol {
                return Ok(b);
            }
            let mut s = if fx != fc && fy != fc {
                x * fy * fc / ((fx - fy) * (fx - fc))
                    + y * fx * fc / ((fy - fx) * (fy - fc))
                    + c * fx * fy / ((fc - fx) * (fc - fy))
            } else {
                y - fy * (y - x) / (fy - fx)
            };
            let bound = 0.75 * x + 0.25 * y;
            let prior = if bisected { y - c } else { c - d };
            bisected = !s.is_finite()
                || s <= bound.min(y)
                || s >= bound.max(y)
                || (s - y).abs() >= 0.5 * prior.abs()
                || prior.abs() < tol;
            if bisected {
                s = 0.5 * (x + y);
            }
            let trial = self.simulate(s)?;
            (d, c, fc) = (c, y, fy);
            if trial.output().signum() == fx.signum() {
                a = trial;
            } else {
                b = trial;
            }
            if a.output().abs() < b.output().abs() {
                std::mem::swap(&mut a, &mut b);
            }
        }
        Err(error(
            "dynamic offset failed to converge to a zero differential",
        ))
    }

    fn crossing(&self, trace: &Trace) -> Result<(f64, Objective)> {
        let spec = self.spec;
        for (i, pair) in trace.samples.windows(2).enumerate() {
            let (a, b) = (differential(&pair[0]), differential(&pair[1]));
            if b.abs() < spec.v_th_dec {
                continue;
            }
            // Interpolate the signed differential, including a possible
            // polarity reversal within the step. The sign cancels from
            // -g_x/g_t. A crossing at a knot has no unique time derivative.
            let fraction = (spec.v_th_dec.copysign(b) - a) / (b - a);
            let scale = -spec.dt / (b - a);
            let delay = (i as f64 + fraction) * spec.dt - 0.5 * spec.clock_rise;
            if !(fraction > 0. && fraction < 1. && delay > 0. && scale.is_finite()) {
                return Err(error("ambiguous or premature decision crossing"));
            }
            return Ok((
                delay,
                Objective::Crossing {
                    right: i + 1,
                    fraction,
                    scale,
                },
            ));
        }
        Err(error("unlatched comparator at evaluation timeout"))
    }
}

#[derive(Clone, Copy)]
enum Objective {
    Final,
    Crossing {
        right: usize,
        fraction: f64,
        scale: f64,
    },
    Kick {
        step: usize,
        sign: f64,
    },
}

impl Objective {
    fn end(self, steps: usize) -> usize {
        match self {
            Self::Final => steps,
            Self::Crossing { right, .. } => right,
            Self::Kick { step, .. } => step,
        }
    }

    fn seed(self, k: usize, steps: usize, rhs: &mut State) {
        let weight = match self {
            Self::Final if k == steps => 1.,
            Self::Crossing {
                right,
                fraction,
                scale,
            } if k == right => scale * fraction,
            Self::Crossing {
                right,
                fraction,
                scale,
            } if k + 1 == right => scale * (1. - fraction),
            Self::Kick { step, sign } => {
                if k == step {
                    rhs[IP] += sign;
                }
                if k == 0 {
                    rhs[IP] -= sign;
                }
                return;
            }
            _ => return,
        };
        rhs[OP] += weight;
        rhs[ON] -= weight;
    }
}

fn kickback(trace: &Trace) -> (f64, Vec<Objective>) {
    let displacement = |x: &State| x[IP] - trace.samples[0][IP];
    let peak = trace
        .samples
        .iter()
        .map(|x| displacement(x).abs())
        .fold(0., f64::max);
    let mut active = Vec::new();
    for (step, x) in trace.samples.iter().enumerate() {
        let v = displacement(x);
        for sign in [-1., 1.] {
            if sign * v == peak {
                active.push(Objective::Kick { step, sign });
            }
        }
    }
    (peak, active)
}

#[derive(Default)]
struct Gradient {
    p: BTreeMap<Parameter, f64>,
    input: f64,
    sweeps: usize,
    solves: usize,
}

impl Gradient {
    fn add(&mut self, p: Parameter, value: f64) {
        if let Some(v) = self.p.get_mut(&p) {
            *v += value;
        }
    }

    fn ordered(&self, parameters: &[Parameter]) -> Vec<f64> {
        parameters.iter().map(|p| self.p[p]).collect()
    }
}

fn voltage(x: &State, node: usize) -> f64 {
    x.get(node).copied().unwrap_or(0.)
}

impl Latch {
    // R_k = f(x_k,p) + C(p) (x_k - x_{k-1})/dt.
    // J_k^T z_k = seed_k + C^T z_{k+1}/dt. Contract -z_k^T R_{k,p}
    // directly into the requested entries without tangent solves.
    fn reverse(&self, trace: &Trace, objective: Objective, grad: &mut Gradient) -> Result<()> {
        grad.sweeps += 1;
        let mut rhs = [0.; N];
        let mut g = Matrix::new(N);
        let mut lu = PencilLu::new();
        let spec = self.spec;
        let source = trace.samples[0];
        for k in (1..=objective.end(spec.steps)).rev() {
            objective.seed(k, spec.steps, &mut rhs);
            let x = &trace.samples[k];
            let (_, channels) = self.stamp(x, trace.input, k, &mut g);
            let mut z = rhs;
            lu.factor(&g, &self.c, spec.dt.recip())?
                .solve_transpose(&mut z, &mut [0.; N]);
            grad.solves += 1;
            if !all_finite(&z) {
                return Err(error("non-finite comparator adjoint"));
            }
            for (((device, [d, _, s]), m), ch) in MOS.into_iter().zip(&self.mos).zip(channels) {
                // With zero junction currents and explicit capacitors,
                // Id scales as kp W/L. VTO shifts gate bias by -polarity.
                let weight = voltage(&z, s) - z[d];
                let scaled = weight * ch.current;
                let polarity = if m.kind == MosType::Nmos { 1. } else { -1. };
                grad.add(W(device), scaled / m.w);
                grad.add(L(device), -scaled / m.l);
                grad.add(Vto(device), -polarity * weight * ch.gm);
                grad.add(Kp(device), scaled / m.kp);
                grad.add(Lambda(device), scaled * ch.vds / (1. + m.lambda * ch.vds));
                grad.add(Vdd, weight * ch.rail);
                // For the differential input use coordinates IP - VsrcP,
                // IN - VsrcN. The constant shift cancels out of all charge
                // differences, source resistors, initial deviations and
                // kickback. Only the two input gate biases move.
                // This gives exact zero even when both input channels are off.
                match device {
                    InputP => grad.input += 0.5 * weight * ch.gm,
                    InputN => grad.input -= 0.5 * weight * ch.gm,
                    _ => (),
                }
            }
            let dx: State = std::array::from_fn(|i| x[i] - trace.samples[k - 1][i]);
            for (p, a, b) in CAPS {
                let drop = dx[a] - voltage(&dx, b);
                grad.add(p, (voltage(&z, b) - z[a]) * drop / spec.dt);
            }
            for (i, p) in [(IP, RSrcP), (IN, RSrcN)] {
                let drive = z[i] / self.r[i];
                grad.add(p, drive * (x[i] - source[i]) / self.r[i]);
                grad.add(Vcm, drive);
            }
            rhs = self.history(&z);
        }
        // Pull the adjoint of the precharged state back through initial().
        objective.seed(0, spec.steps, &mut rhs);
        grad.add(Vdd, rhs[OP] + rhs[ON] + rhs[DP] + rhs[DN]);
        grad.add(Vcm, rhs[IP] + rhs[IN]);
        if source[TAIL] > 0. {
            // Share the derivative symmetrically at equal cutoffs.
            let [p, n] = self.tail_cutoffs(source[IP], source[IN]);
            let (dp, dn) = if p == n {
                (0.5, 0.5)
            } else if p > n {
                (1., 0.)
            } else {
                (0., 1.)
            };
            grad.add(Vcm, rhs[TAIL]);
            grad.add(Vto(InputP), -dp * rhs[TAIL]);
            grad.add(Vto(InputN), -dn * rhs[TAIL]);
            grad.input += 0.5 * (dp - dn) * rhs[TAIL];
        }
        if !grad.input.is_finite() || grad.p.values().any(|v| !v.is_finite()) {
            return Err(error("non-finite comparator derivative"));
        }
        Ok(())
    }
}

impl Comparator {
    /// Every independent transistor, passive and source axis, in canonical order.
    pub fn parameters(&self) -> Vec<Parameter> {
        self.0.keys().copied().collect()
    }

    fn sigmas(
        &self,
        axes: &BTreeSet<Parameter>,
        mismatch: &[(Parameter, Variation)],
    ) -> Result<BTreeMap<Parameter, f64>> {
        let mut sigmas = BTreeMap::new();
        for &(key, variation) in mismatch {
            let sigma = match variation {
                Variation::Absolute(s) => s,
                Variation::Relative(s) if s >= 0. => s * self[key],
                Variation::Relative(_) => {
                    return Err(error("invalid relative comparator mismatch"))
                }
                Variation::Pelgrom(a) => {
                    let (W(d) | L(d) | Vto(d) | Kp(d) | Lambda(d)) = key else {
                        return Err(error("Pelgrom coefficient requires MOS geometry"));
                    };
                    a / (self[W(d)].sqrt() * self[L(d)].sqrt())
                }
            };
            if !axes.contains(&key)
                || !sigma.is_finite()
                || sigma < 0.
                || sigmas.insert(key, sigma).is_some()
            {
                return Err(error("invalid comparator mismatch axis or sigma"));
            }
        }
        Ok(sigmas)
    }

    /// Analyze one input and its input-referred dynamic offset. Each requested
    /// axis may appear once. Mismatch is a subset of those axes. Workers run
    /// independent scalar adjoints and never share floating-point reductions.
    pub fn analyze(
        &self,
        spec: Strobe,
        parameters: &[Parameter],
        mismatch: &[(Parameter, Variation)],
        workers: usize,
    ) -> Result<Report> {
        let axes: BTreeSet<_> = parameters.iter().copied().collect();
        if workers == 0 || axes.is_empty() || axes.len() != parameters.len() {
            return Err(error("invalid comparator parameter list or worker count"));
        }
        let latch = Latch::new(self, spec)?;
        let sigmas = self.sigmas(&axes, mismatch)?;
        let nominal = latch.simulate(spec.v_in)?;
        let (t_decision, decision) = latch.crossing(&nominal)?;
        let (v_kick_peak, active) = kickback(&nominal);
        let root = latch.offset()?;

        let mut jobs = vec![
            (&nominal, decision),
            (&nominal, Objective::Final),
            (&root, Objective::Final),
        ];
        jobs.extend(active.iter().map(|&o| (&nominal, o)));
        let mut gradients: Vec<_> = jobs
            .iter()
            .map(|_| Gradient {
                p: parameters.iter().map(|&p| (p, 0.)).collect(),
                ..Gradient::default()
            })
            .collect();
        parallel_indexed_jobs(gradients.iter_mut(), workers, |i, grad| {
            let (trace, objective) = jobs[i];
            latch.reverse(trace, objective, grad)
        })?;

        // The same terminal adjoint at the offset solution supplies both
        // terms of the implicit function theorem, including input history.
        let offset = &gradients[2];
        let offset_gain = offset.input;
        if offset_gain == 0. {
            return Err(error("zero input sensitivity at dynamic offset"));
        }
        // Regeneration can magnify a single input rounding step beyond
        // the output tolerance. Check the equivalent input error at the
        // bracketed root, using the same gain as the implicit derivative.
        let residual = root.output().abs();
        if residual > 1e-10 * latch.vdd
            && (residual >= spec.v_th_dec
                || residual / offset_gain.abs() > 16. * f64::EPSILON * latch.vdd)
        {
            return Err(error("unresolved dynamic offset at input precision"));
        }
        let derivative = |key: &Parameter| -offset.p[key] / offset_gain;
        let d_v_os_dyn: Vec<_> = parameters.iter().map(derivative).collect();
        if !all_finite(&d_v_os_dyn) {
            return Err(error("non-finite dynamic offset gradient"));
        }

        let mut culprits = Vec::with_capacity(sigmas.len());
        let mut variance = 0.;
        for (parameter, sigma) in sigmas {
            let sensitivity = derivative(&parameter) * sigma;
            let contribution = sensitivity * sensitivity;
            variance += contribution;
            culprits.push(Culprit {
                parameter,
                sigma,
                sensitivity,
                variance: contribution,
            });
        }
        if !variance.is_finite() {
            return Err(error("non-finite dynamic offset variance"));
        }
        culprits.sort_by(|a, b| {
            b.variance
                .total_cmp(&a.variance)
                .then(a.parameter.cmp(&b.parameter))
        });

        let mut kickback_bundle = Vec::with_capacity(active.len());
        for (objective, grad) in active.into_iter().zip(&gradients[3..]) {
            if let Objective::Kick { step, sign } = objective {
                kickback_bundle.push(KickbackSample {
                    step,
                    sign,
                    gradient: grad.ordered(parameters),
                });
            }
        }
        Ok(Report {
            parameters: parameters.to_vec(),
            t_decision,
            v_os_dyn: root.input,
            v_kick_peak,
            delta_v_out: nominal.output(),
            d_t_decision: gradients[0].ordered(parameters),
            d_delta_v_out: gradients[1].ordered(parameters),
            d_v_os_dyn,
            kickback_bundle,
            offset_gain,
            sigma_vos_dyn: variance.sqrt(),
            culprits,
            reverse_sweeps: gradients.iter().map(|g| g.sweeps).sum(),
            transpose_solves: gradients.iter().map(|g| g.solves).sum(),
        })
    }
}

impl Report {
    // Include signed zero, axis identities, generator membership and rank.
    fn encoded(&self) -> Vec<u8> {
        fn axis(bytes: &mut Vec<u8>, p: Parameter) {
            bytes.extend(format!("{p:?}\0").as_bytes());
        }
        fn numbers(bytes: &mut Vec<u8>, values: &[f64]) {
            bytes.extend((values.len() as u64).to_le_bytes());
            for v in values {
                bytes.extend(v.to_le_bytes());
            }
        }
        let mut bytes = b"comparator-adjoint/1\0".to_vec();
        for count in [
            self.parameters.len(),
            self.kickback_bundle.len(),
            self.culprits.len(),
            self.reverse_sweeps,
            self.transpose_solves,
        ] {
            bytes.extend((count as u64).to_le_bytes());
        }
        numbers(
            &mut bytes,
            &[
                self.t_decision,
                self.v_os_dyn,
                self.v_kick_peak,
                self.delta_v_out,
                self.offset_gain,
                self.sigma_vos_dyn,
            ],
        );
        for &p in &self.parameters {
            axis(&mut bytes, p);
        }
        for g in [&self.d_t_decision, &self.d_v_os_dyn, &self.d_delta_v_out] {
            numbers(&mut bytes, g);
        }
        for sample in &self.kickback_bundle {
            bytes.extend((sample.step as u64).to_le_bytes());
            bytes.extend(sample.sign.to_le_bytes());
            numbers(&mut bytes, &sample.gradient);
        }
        for c in &self.culprits {
            axis(&mut bytes, c.parameter);
            numbers(&mut bytes, &[c.sigma, c.sensitivity, c.variance]);
        }
        bytes
    }

    /// Lowercase SHA-256 over all report fields in fixed order.
    pub fn sha256(&self) -> String {
        portable_sha::hex(&portable_sha::sha256_bytes(&self.encoded()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Forward-only oracle. Rebracket the offset by plain bisection at every
    // perturbed design. Independently measure the nominal samples, including
    // the interpolated distance back from the first crossing endpoint.
    fn oracle(p: &Comparator, spec: Strobe) -> Result<[f64; 4]> {
        let latch = Latch::new(p, spec)?;
        let t = latch.simulate(spec.v_in)?;
        let v = |i| differential(&t.samples[i]);
        let j = (1..=spec.steps)
            .find(|&i| v(i).abs() >= spec.v_th_dec)
            .unwrap();
        let back = (v(j) - v(j).signum() * spec.v_th_dec) / (v(j) - v(j - 1));
        let delay = spec.dt * (j as f64 - back) - 0.5 * spec.clock_rise;
        let kick = t
            .samples
            .iter()
            .map(|x| (x[IP] - t.samples[0][IP]).abs())
            .fold(0., f64::max);
        let [mut lo, mut hi] = spec.offset_bracket;
        assert!(latch.simulate(lo)?.output() > 0. && latch.simulate(hi)?.output() < 0.);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            if latch.simulate(mid)?.output() > 0. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok([delay, (lo + hi) / 2., kick, v(spec.steps)])
    }

    fn central(c: &Comparator, spec: Strobe, p: Parameter, h: f64) -> Result<[f64; 4]> {
        let mut shifted = c.clone();
        shifted[p] = c[p] + h;
        let plus = oracle(&shifted, spec)?;
        shifted[p] = c[p] - h;
        let minus = oracle(&shifted, spec)?;
        Ok(std::array::from_fn(|i| (plus[i] - minus[i]) / (2. * h)))
    }

    #[test]
    fn precharged_tail_follows_input_cutoff() -> Result<()> {
        let mut c = Comparator::default();
        c[CTail] = 100e-15;
        let spec = Strobe {
            dt: 0.05e-12,
            steps: 4000,
            ..Strobe::default()
        };
        let latch = Latch::new(&c, spec)?;
        // A DC-started transient reaches 260 mV at 108 ps, 73 ps after mid-clock.
        let report = c.analyze(spec, &[Vdd], &[], 1)?;
        let delay = report.t_decision;
        assert!((delay - 73e-12).abs() < 0.2e-12, "{delay:e}");
        let residual = latch.simulate(report.v_os_dyn)?.output();
        assert!((residual / report.offset_gain).abs() < 1e-14);
        assert!((latch.initial(spec.v_in)[TAIL] - 0.57225).abs() < 1e-14);
        c[Vto(InputP)] += 0.02;
        let latch = Latch::new(&c, spec)?;
        assert!((latch.initial(spec.v_in)[TAIL] - 0.56775).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn issue_1570_regeneration_limits_offset_resolution_at_the_input() -> Result<()> {
        for fast in [false, true] {
            let mut cell = Comparator::default();
            let mut spec = Strobe::default();
            if fast {
                cell[Vdd] = 1.5;
                cell[Vcm] = 1.;
                spec.clock_rise = 20e-12;
                spec.v_in = 0.011;
            } else {
                spec.steps = 200;
            }
            let result = cell.analyze(spec, &[Vcm], &[], 1)?;
            let [delay, offset, ..] = oracle(&cell, spec)?;
            assert!((result.v_os_dyn - offset).abs() < 2e-15);
            assert!((result.t_decision - delay).abs() < 1e-22);
            let fd = central(&cell, spec, Vcm, 1e-5)?[1];
            assert!((result.d_v_os_dyn[0] / fd - 1.).abs() < 1e-5);
        }
        Ok(())
    }

    #[test]
    fn asymmetric_cmos_two_step_central_fd() -> Result<()> {
        let c = Comparator::default();
        let spec = Strobe::default();
        let axes = c.parameters();
        let report = c.analyze(spec, &axes, &[], 1)?;
        let one = c.analyze(spec, &[CLoadP], &[], 1)?;
        let metrics = [
            report.t_decision,
            report.v_os_dyn,
            report.v_kick_peak,
            report.delta_v_out,
        ];
        for (value, reference) in metrics.into_iter().zip(oracle(&c, spec)?) {
            assert!((value / reference - 1.).abs() < 1e-11);
        }
        let latch = Latch::new(&c, spec)?;
        let root = report.v_os_dyn;
        assert!(latch.simulate(root)?.output().abs() < 1e-10);
        let gain =
            (latch.simulate(root + 1e-8)?.output() - latch.simulate(root - 1e-8)?.output()) / 2e-8;
        assert!((report.offset_gain / gain - 1.).abs() < 1e-6);
        let load = |p| report.d_v_os_dyn[axes.iter().position(|&q| q == p).unwrap()];
        assert!(load(CLoadP) > 0. && load(CLoadN) < 0.);
        assert_eq!(one.d_v_os_dyn, [load(CLoadP)]);
        assert_eq!(report.kickback_bundle.len(), 1);
        assert_eq!(one.reverse_sweeps, report.reverse_sweeps);
        assert_eq!(report.reverse_sweeps, 4);
        assert_eq!(one.transpose_solves, report.transpose_solves);
        assert_eq!(axes.len(), 70);
        let mut errors = vec![[[0.; 4]; 3]; axes.len()];
        parallel_indexed_jobs(errors.iter_mut(), 4, |i, row| {
            let p = axes[i];
            // Channel-length modulation has small leverage, particularly
            // during precharge when Vds is small. Use larger relative
            // perturbations there to keep the differences above roundoff.
            let h = c[p]
                * match p {
                    Lambda(PrechargeP | PrechargeN) => 1e-2,
                    Lambda(_) => 1e-3,
                    Vto(InputP | InputN) | Vdd | Vcm => 2e-5,
                    _ => 4e-5,
                };
            let coarse = central(&c, spec, p, h)?;
            let fine = central(&c, spec, p, h * 0.5)?;
            let adj = [
                report.d_t_decision[i],
                report.d_v_os_dyn[i],
                report.kickback_bundle[0].gradient[i],
                report.d_delta_v_out[i],
            ];
            let extrapolated = std::array::from_fn(|m| (4. * fine[m] - coarse[m]) / 3.);
            *row = [coarse, fine, extrapolated]
                .map(|fd| std::array::from_fn(|m| ((adj[m] - fd[m]) / fd[m]).abs()));
            Ok(())
        })?;
        let mut worst = [0_f64; 3];
        for (p, row) in axes.iter().zip(errors) {
            for (i, relative) in row.into_iter().enumerate() {
                for (e, metric) in relative
                    .into_iter()
                    .zip(["delay", "offset", "kick", "final"])
                {
                    assert!(e <= 1e-6, "{p:?} {metric} FD {i} relative error {e:e}");
                    worst[i] = worst[i].max(e);
                }
            }
        }
        eprintln!(
            "70 axes, 4 gradients, max relative errors h={:e}, h/2={:e}, extrapolated={:e}",
            worst[0], worst[1], worst[2]
        );
        eprintln!("delay={:e} s, offset={:e} V, kick={:e} V, final={:e} V, root gain={:e}, {} sweeps / {} transposes for 1 and 70 axes",
                  report.t_decision, root, report.v_kick_peak, report.delta_v_out, report.offset_gain, report.reverse_sweeps, report.transpose_solves);
        Ok(())
    }

    fn deterministic_budget(c: &Comparator, spec: Strobe) -> Result<Report> {
        let axes = c.parameters();
        let mismatch = [
            (Vto(InputP), Variation::Pelgrom(3.0e-9)),
            (Vto(InputN), Variation::Pelgrom(3.0e-9)),
            (Kp(InputP), Variation::Pelgrom(2e-12)),
            (Kp(InputN), Variation::Pelgrom(2e-12)),
            (CLoadP, Variation::Relative(0.01)),
            (CLoadN, Variation::Relative(0.01)),
        ];
        let a = c.analyze(spec, &axes, &mismatch, 1)?;
        let b = c.analyze(spec, &axes, &mismatch, 4)?;
        assert_eq!(a.encoded(), b.encoded());
        assert_eq!(a.sha256(), b.sha256());
        assert_eq!(a.culprits.len(), mismatch.len());
        assert!(a
            .culprits
            .windows(2)
            .all(|w| w[0].variance >= w[1].variance));
        let mut sum = 0.;
        for (key, _) in mismatch {
            let sigma = match key {
                Vto(d) => 3e-9 / (c[W(d)] * c[L(d)]).sqrt(),
                Kp(d) => 2e-12 / (c[W(d)] * c[L(d)]).sqrt(),
                _ => 0.01 * c[key],
            };
            let g = a.d_v_os_dyn[axes.iter().position(|&p| p == key).unwrap()];
            let culprit = a.culprits.iter().find(|x| x.parameter == key).unwrap();
            assert!(culprit.variance > 0.);
            assert!((culprit.sigma / sigma - 1.).abs() < 1e-14);
            assert!((culprit.sensitivity / (sigma * g) - 1.).abs() < 1e-14);
            assert!((culprit.variance / (sigma * g).powi(2) - 1.).abs() < 1e-14);
            sum += (sigma * g).powi(2);
        }
        assert!((a.sigma_vos_dyn / sum.sqrt() - 1.).abs() < 1e-14);
        eprintln!(
            "sigma_Vos_dyn={:e} V, 1T == 4T SHA-256 {}",
            a.sigma_vos_dyn,
            a.sha256()
        );
        Ok(a)
    }

    // Move the physical kickback extremum between adjacent sample times.
    // Require an exact tie in the solved waveform, with no tolerance band.
    fn tied_kick(mut c: Comparator, spec: Strobe, k: usize) -> Result<()> {
        let r = c[RSrcP];
        let (mut lo, mut hi) = (0.7 * r, 1.4 * r);
        for _ in 0..60 {
            c[RSrcP] = (lo + hi) / 2.;
            let t = Latch::new(&c, spec)?.simulate(spec.v_in)?;
            let diff = t.samples[k + 1][IP] - t.samples[k][IP];
            if diff == 0. {
                break;
            }
            if diff > 0. {
                lo = c[RSrcP];
            } else {
                hi = c[RSrcP];
            }
        }
        let report = deterministic_budget(&c, spec)?;
        assert_eq!(report.kickback_bundle.len(), 2);
        assert_eq!(report.reverse_sweeps, 5);
        let i = report.parameters.iter().position(|&p| p == RSrcP).unwrap();
        let h = c[RSrcP] * 1e-5;
        let sample = |delta: f64| -> Result<_> {
            let mut perturbed = c.clone();
            perturbed[RSrcP] += delta;
            let t = Latch::new(&perturbed, spec)?.simulate(spec.v_in)?;
            Ok([k, k + 1].map(|step| (t.samples[step][IP] - t.samples[0][IP]).abs()))
        };
        let (minus, plus) = (sample(-h)?, sample(h)?);
        assert!(minus[0] > minus[1] && plus[0] < plus[1]);
        for (j, active) in report.kickback_bundle.iter().enumerate() {
            assert_eq!(active.step, k + j);
            assert_eq!(active.sign, -1.);
            let slope = (plus[j] - minus[j]) / (2. * h);
            assert!((active.gradient[i] / slope - 1.).abs() <= 1e-6);
        }
        Ok(())
    }

    #[test]
    fn pelgrom_clarke_determinism_and_guards() -> Result<()> {
        let c = Comparator::default();
        let spec = Strobe::default();
        let report = deterministic_budget(&c, spec)?;
        tied_kick(c.clone(), spec, report.kickback_bundle[0].step)?;

        let fail = |c: &Comparator, s, why: &str| {
            let e = c.analyze(s, &[Vdd], &[], 1).unwrap_err();
            assert!(e.to_string().contains(why), "{e}");
        };
        fail(&c, Strobe { steps: 50, ..spec }, "unlatched");
        fail(
            &c,
            Strobe {
                v_in: report.v_os_dyn,
                ..spec
            },
            "unlatched",
        );
        fail(
            &c,
            Strobe {
                offset_bracket: [0.05, 0.10],
                ..spec
            },
            "unbracketed",
        );
        // A sufficiently large nominal input still latches, but both inputs
        // are below cutoff throughout the offset bracket.
        let mut off = c.clone();
        off[Vto(InputP)] = 0.9;
        off[Vto(InputN)] = 0.9;
        fail(
            &off,
            Strobe {
                v_in: 0.6,
                offset_bracket: [-0.01, 0.01],
                ..spec
            },
            "zero input sensitivity",
        );
        for bad in [
            Strobe { dt: 0., ..spec },
            Strobe {
                v_in: f64::NAN,
                ..spec
            },
            Strobe {
                clock_rise: -1.,
                ..spec
            },
            Strobe {
                v_th_dec: 0.,
                ..spec
            },
            Strobe {
                offset_bracket: [0., 0.],
                ..spec
            },
        ] {
            fail(&c, bad, "invalid");
        }
        for key in [CLoadP, CGdN, W(Tail), RSrcP] {
            let mut bad = c.clone();
            bad[key] = 0.;
            fail(&bad, spec, "invalid");
        }
        assert!(c.analyze(spec, &[Vdd], &[], 0).is_err());
        assert!(c.analyze(spec, &[Vdd, Vdd], &[], 1).is_err());
        assert!(c
            .analyze(spec, &[CLoadP], &[(CLoadP, Variation::Pelgrom(1.))], 1)
            .is_err());
        assert!(c
            .analyze(spec, &[CLoadP], &[(CLoadP, Variation::Absolute(-1.))], 1)
            .is_err());
        Ok(())
    }
}
