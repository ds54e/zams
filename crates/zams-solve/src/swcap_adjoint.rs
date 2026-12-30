//! One cycle of a non-overlapping CMOS track-and-hold with inverting charge transfer.
//!
//! ```text
//! Vin -- Rin -- input -- TG1 -- cap -- TG2 -- sum -- Cf -- out -- Rout -- driver
//!                               |                           |
//!                               Cs                          Cload
//!                               |                           |
//!                               0                           0
//! ```
//!
//! The driver is Vcm - A (sum - Vcm), with Vcm = VDD/2. Initially input
//! is at Vin and the other three nodes are precharged to Vcm. Each TG is
//! a parallel NMOS/PMOS pair. The optional dummy pair has both ends on
//! cap and uses the complementary track clocks. Built-in MOS1 transient
//! stamps include overlap and Ward–Dutton mobile charge at **both** ends
//! of every step. There is no separate voltage kick.
//!
//! Φ1 rises at zero and starts falling at `t_sample`. Φ2 starts rising
//! at `t_hold`, after a strictly positive dead time. Read the output at
//! `t_transfer` just before Φ2 falls. The three modeled edges have duration
//! `clock_swing / edge_slope` (V divided by V/s). Both plateaus must have
//! positive length. Fractional gain requires `v_in != vdd / 2`.
//!
//! [analyze] differentiates the converged backward Euler equations on a
//! phase-aligned mesh, including motion of the mesh with slew and timing.
//! Three voltage observations share a reverse sweep. The number of linear
//! solves is constant in the number of requested parameters. Contractions
//! cost O(steps × parameters), with O(steps + parameters) storage.

use crate::adjoint::LuTemplatePool;
use crate::checkpoint_sens::MosPartial;
use crate::device::BOLTZMANN;
use crate::linear::{all_finite, parallel};
use crate::sparse_lu::SparseLuBackend;
use crate::{error, Circuit, CircuitBuilder, LocalStamp, Mos1, MosType, Node, Result, GROUND};
use std::array::from_fn;
use zams_osdi::abi::ANALYSIS_TRAN;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

// Keep the public knobs, their defaults, and the complete ordered set of
// differentiation axes in one place. The ordinal is also the digest tag.
macro_rules! parameters {
    ($($axis:ident => $field:ident = $value:expr),+ $(,)?) => {
        /// SI units. VTO is signed. Cgd and Cgs are overlap per unit width
        /// (F/m), Cox is F/m². MOS coefficients are specified at the operating
        /// point. Temperature in kelvin sets the sampled kT/C noise.
        #[derive(Clone, Copy, Debug)]
        pub struct Stage {
            /// Only level 1 supports this charge and derivative contract.
            pub mos_level: u8,
            /// Equal subdivisions of each edge, plateau and dead time (1 to 65536).
            pub steps_per_span: usize,
            $(pub $field: f64,)+
        }

        impl Default for Stage {
            fn default() -> Self {
                Self { mos_level: 1, steps_per_span: 16, $($field: $value,)+ }
            }
        }

        /// One independent design variable. Widths refer to TG1. Transfer
        /// and dummy widths scale both polarities by their respective ratios.
        #[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
        #[repr(u8)]
        pub enum Parameter { $($axis,)+ }

        impl Parameter {
            pub const ALL: &'static [Self] = &[$(Self::$axis,)+];
        }

        impl std::ops::Index<Parameter> for Stage {
            type Output = f64;
            fn index(&self, axis: Parameter) -> &f64 {
                match axis { $(Parameter::$axis => &self.$field,)+ }
            }
        }

        impl std::ops::IndexMut<Parameter> for Stage {
            fn index_mut(&mut self, axis: Parameter) -> &mut f64 {
                match axis { $(Parameter::$axis => &mut self.$field,)+ }
            }
        }
    };
}

parameters! {
    Wn => w_n = 12e-6,
    Wp => w_p = 6e-6,
    Ln => l_n = 0.52e-6,
    Lp => l_p = 0.55e-6,
    VtoN => vto_n = 0.36,
    VtoP => vto_p = -0.41,
    KpN => kp_n = 150e-6,
    KpP => kp_p = 80e-6,
    LambdaN => lambda_n = 0.08,
    LambdaP => lambda_p = 0.11,
    Cox => c_ox = 5e-3,
    Cgd => c_gd = 3.2e-10,
    Cgs => c_gs = 2.4e-10,
    Cs => c_s = 0.50e-12,
    Cf => c_f = 0.78e-12,
    Cload => c_load = 0.90e-12,
    Rin => r_in = 350.,
    Rout => r_out = 2000.,
    Gain => gain = 30.,
    TransferRatio => transfer_ratio = 0.85,
    DummyRatio => dummy_ratio = 0.,
    Vdd => vdd = 1.8,
    Vin => v_in = 0.61,
    ClockSwing => clock_swing = 1.70,
    EdgeSlope => edge_slope = 17e9,
    SampleTime => t_sample = 1.55e-9,
    HoldTime => t_hold = 1.85e-9,
    TransferTime => t_transfer = 2.70e-9,
    Temperature => temperature = 300.,
}

/// Both clocks in volts. PMOS gates see VDD minus the corresponding clock.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sample {
    pub time: f64,
    pub phi1: f64,
    pub phi2: f64,
    pub v_input: f64,
    pub v_cap: f64,
    pub v_sum: f64,
    pub v_out: f64,
}

/// Voltages except for fractional gain error. Also used for derivatives
/// per SI unit of a design variable.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Metrics {
    /// Cap at the start of the falling track edge, less Vin.
    pub v_track_err: f64,
    /// Cap at the end of dead time, less cap at the sample instant.
    pub v_pedestal: f64,
    pub v_out_transfer: f64,
    /// (Vcm - Vout) / ((Cs/Cf) (Vin - Vcm)) - 1.
    pub gain_error: f64,
    /// Equilibrium sampling noise on Cs, sqrt(kT/Cs).
    pub v_n_rms: f64,
    /// Root sum of squares of tracking error, pedestal and sampling noise.
    pub total_error_rss: f64,
}

impl Metrics {
    fn values(self) -> [f64; 6] {
        [
            self.v_track_err,
            self.v_pedestal,
            self.v_out_transfer,
            self.gain_error,
            self.v_n_rms,
            self.total_error_rss,
        ]
    }

    fn checked(self) -> Result<Self> {
        if !all_finite(&self.values()) {
            return Err(error("non-finite switched-capacitor result"));
        }
        Ok(self)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sensitivity {
    pub parameter: Parameter,
    pub derivative: Metrics,
    /// Magnitude of the RSS change per unit fractional parameter change.
    pub score: f64,
}

#[derive(Clone, Debug)]
pub struct Report {
    pub waveform: Vec<Sample>,
    pub metrics: Metrics,
    /// In request order.
    pub gradients: Vec<Sensitivity>,
    /// Indices into gradients in descending score order, ties by parameter.
    pub ranking: Vec<usize>,
    /// Number of individual transposed RHS solves, sharing one LU per step.
    pub reverse_solves: usize,
    /// Little-endian waveform, measurements, sensitivities and ranking.
    pub sha256: String,
}

// The four unknown node voltages precede the seven prescribed drives.
const INPUT: usize = 0;
const CAP: usize = 1;
const SUM: usize = 2;
const OUT: usize = 3;
const VIN: usize = 4;
const CM: usize = 5;
const VDD: usize = 6;
const PHI1: usize = 7;
const BAR1: usize = 8;
const PHI2: usize = 9;
const BAR2: usize = 10;
const DRIVES: [Node; 7] = [
    Node(VIN),
    Node(CM),
    Node(VDD),
    Node(PHI1),
    Node(BAR1),
    Node(PHI2),
    Node(BAR2),
];
const N: usize = 4 + DRIVES.len();
type Bias = [f64; N];
type Free = [f64; 4];

/// Time zero, track rise, track plateau, track fall, dead time, transfer
/// rise, transfer plateau. Sample and transfer are just before turn-off.
/// Hold is just before TG2 starts to turn on.
fn boundaries(edge: f64, sample: f64, hold: f64, transfer: f64) -> [f64; 7] {
    [0., edge, sample, sample + edge, hold, hold + edge, transfer]
}

impl Stage {
    fn times(&self) -> [f64; 7] {
        boundaries(
            self.clock_swing / self.edge_slope,
            self.t_sample,
            self.t_hold,
            self.t_transfer,
        )
    }

    pub fn validate(&self) -> Result<()> {
        use Parameter::*;
        if self.mos_level != 1 {
            return Err(error("unsupported switch device, expected MOS1"));
        }
        if !(1..=65536).contains(&self.steps_per_span) {
            return Err(error("expected 1 to 65536 steps per clock span"));
        }
        for &axis in Parameter::ALL {
            let v = self[axis];
            let valid = match axis {
                VtoP => v < 0.,
                LambdaN | LambdaP | DummyRatio => v >= 0.,
                Vin => v != 0.5 * self.vdd,
                _ => v > 0.,
            };
            if !v.is_finite() || !valid {
                return Err(error(format!(
                    "invalid switched-capacitor parameter {axis:?}"
                )));
            }
        }
        for [start, end] in self.times().array_windows() {
            let dt = (end - start) / self.steps_per_span as f64;
            if !end.is_finite() || dt <= 0. || !dt.recip().is_finite() {
                return Err(error("overlapping clocks or invalid phase window"));
            }
        }
        Ok(())
    }

    // On each span the normalized gate ramp is fixed. Timing derivatives
    // enter through the step length, including the two adjacent plateaus.
    fn step_partials(&self, axis: Parameter) -> [f64; 6] {
        use Parameter::*;
        let edge = match axis {
            ClockSwing => self.edge_slope.recip(),
            EdgeSlope => -(self.clock_swing / self.edge_slope) / self.edge_slope,
            _ => 0.,
        };
        let times = boundaries(
            edge,
            f64::from(axis == SampleTime),
            f64::from(axis == HoldTime),
            f64::from(axis == TransferTime),
        );
        from_fn(|i| (times[i + 1] - times[i]) / self.steps_per_span as f64)
    }
}

struct Switch {
    model: Mos1,
    size: Option<Parameter>,
}

impl Stage {
    fn build(&self) -> Result<(Circuit, Vec<Switch>)> {
        use Parameter::*;
        let mut b = CircuitBuilder::new();
        let [input, cap, sum, out, vin, cm, vdd, phi1, bar1, phi2, bar2] = [
            "input", "cap", "sum", "out", "vin", "cm", "vdd", "phi1", "bar1", "phi2", "bar2",
        ]
        .map(|name| b.node(name));
        b.resistor(input, vin, self.r_in);
        b.capacitor(cap, GROUND, self.c_s);
        b.capacitor(sum, out, self.c_f);
        b.capacitor(out, GROUND, self.c_load);
        // Norton equivalent of the finite-gain driver and its series Rout.
        b.resistor(out, cm, self.r_out);
        b.vccs(out, cm, sum, cm, self.gain / self.r_out);

        let mut switches = Vec::new();
        for (src, ng, pg, size) in [
            (input, phi1, bar1, None),
            (sum, phi2, bar2, Some(TransferRatio)),
            (cap, bar1, phi1, Some(DummyRatio)),
        ] {
            let ratio = size.map_or(1., |p| self[p]);
            for (kind, gate, bulk, w, l, vth, kp, lambda) in [
                (
                    MosType::Nmos,
                    ng,
                    GROUND,
                    self.w_n,
                    self.l_n,
                    self.vto_n,
                    self.kp_n,
                    self.lambda_n,
                ),
                (
                    MosType::Pmos,
                    pg,
                    vdd,
                    self.w_p,
                    self.l_p,
                    -self.vto_p,
                    self.kp_p,
                    self.lambda_p,
                ),
            ] {
                let mut m = Mos1::level1(kind, [cap, gate, src, bulk]);
                // No parasitic DC path across the floating hold interval.
                m.isat = 0.;
                m.gmin = 0.;
                m.w = if ratio == 0. { w } else { w * ratio };
                m.l = l;
                m.vth = vth;
                m.kp = kp;
                m.lambda = lambda;
                m.cox = self.c_ox;
                m.cgdo = self.c_gd;
                m.cgso = self.c_gs;
                if ratio != 0. {
                    b.mos1(m.clone());
                }
                // At zero size retain only the unit-width law for the
                // right derivative of introducing a tied dummy.
                switches.push(Switch { model: m, size });
            }
        }
        let circuit = b.build()?;
        if circuit.initial().len() != N {
            return Err(error("unsupported switched-capacitor branch layout"));
        }
        Ok((circuit, switches))
    }
}

struct Frame {
    time: f64,
    dt: f64,
    x: Bias,
}

impl Frame {
    fn sample(&self) -> Sample {
        Sample {
            time: self.time,
            phi1: self.x[PHI1],
            phi2: self.x[PHI2],
            v_input: self.x[INPUT],
            v_cap: self.x[CAP],
            v_sum: self.x[SUM],
            v_out: self.x[OUT],
        }
    }

    /// Newton on the four free KCL rows. Drivers are prescribed exactly.
    fn advance(
        &mut self,
        circuit: &Circuit,
        pool: &mut LuTemplatePool,
        old: &[f64],
    ) -> Result<Vec<f64>> {
        let alpha = self.dt.recip();
        let x = &mut self.x;
        for _ in 0..32 {
            let f = circuit.flow(self.time, x)?;
            let q = circuit.charges_at(self.time, x)?;
            let (g, c) = circuit.transient_jacobians(self.time, x)?;
            let lu = pool.linearize(&g, &c, alpha, &DRIVES)?;
            let mut dx = [0.; N];
            for i in 0..4 {
                dx[i] = alpha * (old[i] - q[i]) - f[i];
            }
            lu.solve(&mut dx, &mut [0.; N]);
            if !all_finite(&dx) {
                return Err(error("non-finite switched-capacitor Newton update"));
            }
            let mut converged = true;
            for i in 0..4 {
                x[i] += dx[i];
                converged &= dx[i].abs() <= 8. * f64::EPSILON * (1. + x[i].abs());
            }
            if !all_finite(x) {
                return Err(error("non-finite switched-capacitor state"));
            }
            if converged {
                return circuit.charges_at(self.time, x);
            }
        }
        Err(error(format!(
            "switched-capacitor Newton iteration failed at {} s",
            self.time
        )))
    }
}

impl Stage {
    /// Evaluate one mesh without building adjoint weights or contracting
    /// parameter columns. Used to select the mesh before differentiation.
    pub fn measure(&self) -> Result<Metrics> {
        self.validate()?;
        let (circuit, _) = self.build()?;
        self.metrics(&self.forward(&circuit)?)
    }

    fn forward(&self, circuit: &Circuit) -> Result<Vec<Frame>> {
        let cm = 0.5 * self.vdd;
        let mut x = [
            self.v_in, cm, cm, cm, self.v_in, cm, self.vdd, 0., self.vdd, 0., self.vdd,
        ];
        let mut q = circuit.charges(&x)?;
        let mut pool = LuTemplatePool::new();
        let mut tape = Vec::with_capacity(1 + 6 * self.steps_per_span);
        tape.push(Frame {
            time: 0.,
            dt: 0.,
            x,
        });
        for (span, &[start, end]) in self.times().array_windows().enumerate() {
            let dt = (end - start) / self.steps_per_span as f64;
            for step in 1..=self.steps_per_span {
                let fraction = step as f64 / self.steps_per_span as f64;
                let time = if step == self.steps_per_span {
                    end
                } else {
                    start + fraction * (end - start)
                };
                if time <= tape.last().unwrap().time {
                    return Err(error("unrepresentable switched-capacitor time step"));
                }
                let (track, transfer) = match span {
                    0 => (fraction, 0.),
                    1 => (1., 0.),
                    2 => (1. - fraction, 0.),
                    3 => (0., 0.),
                    4 => (0., fraction),
                    _ => (0., 1.),
                };
                x[PHI1] = self.clock_swing * track;
                x[BAR1] = self.vdd - x[PHI1];
                x[PHI2] = self.clock_swing * transfer;
                x[BAR2] = self.vdd - x[PHI2];
                let mut frame = Frame { time, dt, x };
                q = frame.advance(circuit, &mut pool, &q)?;
                x = frame.x;
                tape.push(frame);
            }
        }
        Ok(tape)
    }

    fn observations(&self) -> [(usize, usize); 3] {
        let n = self.steps_per_span;
        [(2 * n, CAP), (4 * n, CAP), (6 * n, OUT)]
    }

    fn metrics(&self, tape: &[Frame]) -> Result<Metrics> {
        let [sample, hold, out] = self.observations().map(|(i, row)| tape[i].x[row]);
        let cm = 0.5 * self.vdd;
        let ideal = self.c_s / self.c_f * (self.v_in - cm);
        let track = sample - self.v_in;
        let pedestal = hold - sample;
        let noise = (BOLTZMANN * self.temperature / self.c_s).sqrt();
        if noise <= 0. || !ideal.is_finite() || ideal == 0. {
            return Err(error("invalid sampled noise or ideal transfer swing"));
        }
        Metrics {
            v_track_err: track,
            v_pedestal: pedestal,
            v_out_transfer: out,
            gain_error: (cm - out) / ideal - 1.,
            v_n_rms: noise,
            total_error_rss: track.hypot(pedestal).hypot(noise),
        }
        .checked()
    }
}

// For R_i = F_i + (Q_i - Q_{i-1})/h_i, the charge at an accepted
// endpoint has two owners. Its parameter weight is λ_{i+1}/h_{i+1}
// minus λ_i/h_i. At time zero only the first term survives.
#[derive(Clone, Copy, Default)]
struct Weight {
    flow: Free,
    charge: Free,
    vin: f64,
    vdd: f64,
    swing: f64,
    dt: f64,
}

fn dot(a: Free, b: Free) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn reverse(stage: &Stage, circuit: &Circuit, tape: &[Frame]) -> Result<(Vec<[Weight; 3]>, usize)> {
    let mut weights = vec![[Weight::default(); 3]; tape.len()];
    let mut next = [[0.; 4]; 3];
    let mut pool = LuTemplatePool::new();
    let mut solves = 0;
    for (i, frame) in tape.iter().enumerate().rev() {
        let (g, c) = circuit.transient_jacobians(frame.time, &frame.x)?;
        let lu = if i == 0 {
            None
        } else {
            Some(pool.linearize(&g, &c, frame.dt.recip(), &DRIVES)?)
        };
        let f = circuit.flow(frame.time, &frame.x)?;
        for (j, (end, row)) in stage.observations().into_iter().enumerate() {
            if i > end {
                continue;
            }
            // (G_i + C_i/h_i)^T λ_i = seed_i + C_i^T λ_{i+1}/h_{i+1}.
            // Clamped adjoint rows already include the gate-charge paths.
            let mut rhs = [0.; N];
            rhs[row] = f64::from(i == end);
            for (r, &a) in next[j].iter().enumerate() {
                for &(col, cap) in c.row(r) {
                    rhs[col] += cap * a;
                }
            }
            let w = &mut weights[i][j];
            w.charge = next[j];
            if let Some(lu) = &lu {
                lu.solve_transpose(&mut rhs, &mut [0.; N]);
                solves += 1;
                for r in 0..4 {
                    w.flow[r] = -rhs[r];
                    next[j][r] = rhs[r] / frame.dt;
                    w.charge[r] -= next[j][r];
                    // R_i = 0 gives ∂R_i/∂h_i = F_i/h_i.
                    w.dt -= next[j][r] * f[r];
                }
            } else {
                // Initial charge moves with the precharge voltages too.
                w.vin = rhs[INPUT];
                w.vdd = 0.5 * (rhs[CAP] + rhs[SUM] + rhs[OUT]);
            }
            if !all_finite(&rhs) || !all_finite(&w.charge) || !w.dt.is_finite() {
                return Err(error("non-finite switched-capacitor adjoint"));
            }
            w.vin += rhs[VIN];
            w.vdd += 0.5 * rhs[CM] + rhs[VDD] + rhs[BAR1] + rhs[BAR2];
            w.swing = ((rhs[PHI1] - rhs[BAR1]) * frame.x[PHI1]
                + (rhs[PHI2] - rhs[BAR2]) * frame.x[PHI2])
                / stage.clock_swing;
        }
    }
    Ok((weights, solves))
}

struct DevicePartial {
    law: MosPartial,
    scale: f64,
    source: usize,
}

impl Switch {
    fn partial(&self, stage: &Stage, axis: Parameter) -> Result<Option<DevicePartial>> {
        use Parameter::*;
        let nmos = self.model.kind == MosType::Nmos;
        let ratio = self.size.map_or(1., |p| stage[p]);
        if ratio == 0. && self.size != Some(axis) {
            return Ok(None);
        }
        let (name, scale) = match axis {
            Wn if nmos => ("w", ratio),
            Wp if !nmos => ("w", ratio),
            Ln if nmos => ("l", 1.),
            Lp if !nmos => ("l", 1.),
            KpN if nmos => ("kp", 1.),
            KpP if !nmos => ("kp", 1.),
            VtoN if nmos => ("vto", 1.),
            VtoP if !nmos => ("vto", 1.),
            LambdaN if nmos => ("lambda", 1.),
            LambdaP if !nmos => ("lambda", 1.),
            Cgd => ("cgdo", 1.),
            Cgs => ("cgso", 1.),
            Cox => ("cox", 1.),
            _ if self.size == Some(axis) => ("w", if nmos { stage.w_n } else { stage.w_p }),
            _ => return Ok(None),
        };
        let law = MosPartial::new(&self.model, None, name, 1.)
            .ok_or_else(|| error("unsupported MOS1 transient derivative"))?;
        Ok(Some(DevicePartial {
            law,
            scale,
            source: self.model.terminals[2].0,
        }))
    }
}

impl Stage {
    // All derivatives below hold the accepted node voltages fixed. There
    // are no parameter-specific state solves or Newton iterations.
    fn contract(
        &self,
        axis: Parameter,
        switches: &[Switch],
        tape: &[Frame],
        weights: &[[Weight; 3]],
    ) -> Result<[f64; 3]> {
        use Parameter::*;
        let mut devices = Vec::new();
        for switch in switches {
            if let Some(partial) = switch.partial(self, axis)? {
                devices.push(partial);
            }
        }
        let mut stamp = LocalStamp::with_capacity(4);
        let dh = self.step_partials(axis);
        let mut gradient = [0.; 3];
        for (i, (frame, adj)) in tape.iter().zip(weights).enumerate() {
            let x = &frame.x;
            let mut df = [0.; 4];
            let mut dq = [0.; 4];
            match axis {
                Cs => dq[CAP] = x[CAP],
                Cf => {
                    dq[SUM] = x[SUM] - x[OUT];
                    dq[OUT] = -dq[SUM];
                }
                Cload => dq[OUT] = x[OUT],
                Rin => df[INPUT] = (x[VIN] - x[INPUT]) / self.r_in.powi(2),
                Rout => {
                    df[OUT] = (x[CM] - x[OUT] + self.gain * (x[CM] - x[SUM])) / self.r_out.powi(2)
                }
                Gain => df[OUT] = (x[SUM] - x[CM]) / self.r_out,
                _ => {}
            }
            for device in &devices {
                device
                    .law
                    .evaluate(frame.time, x, ANALYSIS_TRAN, &mut stamp);
                // Fold both dummy terminals onto cap. Gate and bulk are
                // driven, so their KCL equations are absent.
                for (pin, r) in [(0, CAP), (2, device.source)] {
                    df[r] += device.scale * stamp.f[pin];
                    dq[r] += device.scale * stamp.q[pin];
                }
            }
            let dt = if i == 0 {
                0.
            } else {
                dh[(i - 1) / self.steps_per_span]
            };
            for (g, w) in gradient.iter_mut().zip(adj) {
                let drive = match axis {
                    Vin => w.vin,
                    Vdd => w.vdd,
                    ClockSwing => w.swing,
                    _ => 0.,
                };
                *g += dot(w.flow, df) + dot(w.charge, dq) + drive + w.dt * dt;
            }
        }
        Ok(gradient)
    }

    fn differentiate(
        &self,
        m: Metrics,
        axis: Parameter,
        [sample, hold, out]: [f64; 3],
    ) -> Result<Metrics> {
        use Parameter::*;
        let d = |p| f64::from(axis == p);
        let cm = 0.5 * self.vdd;
        let dcm = 0.5 * d(Vdd);
        let ratio = self.c_s / self.c_f;
        let ideal = ratio * (self.v_in - cm);
        let d_ideal = ratio * (d(Vin) - dcm) + ideal * (d(Cs) / self.c_s - d(Cf) / self.c_f);
        let track = sample - d(Vin);
        let pedestal = hold - sample;
        let noise = 0.5 * m.v_n_rms * (d(Temperature) / self.temperature - d(Cs) / self.c_s);
        Metrics {
            v_track_err: track,
            v_pedestal: pedestal,
            v_out_transfer: out,
            gain_error: (dcm - out - (cm - m.v_out_transfer) / ideal * d_ideal) / ideal,
            v_n_rms: noise,
            total_error_rss: (m.v_track_err * track + m.v_pedestal * pedestal + m.v_n_rms * noise)
                / m.total_error_rss,
        }
        .checked()
    }
}

impl Report {
    fn bytes(&self) -> Vec<u8> {
        let mut bytes = b"zams.swcap/1".to_vec();
        let mut word = |v: u64| bytes.extend_from_slice(&v.to_le_bytes());
        word(self.waveform.len() as u64);
        for s in &self.waveform {
            for v in [s.time, s.phi1, s.phi2, s.v_input, s.v_cap, s.v_sum, s.v_out] {
                word(v.to_bits());
            }
        }
        for v in self.metrics.values() {
            word(v.to_bits());
        }
        word(self.gradients.len() as u64);
        for g in &self.gradients {
            word(g.parameter as u64);
            for v in g.derivative.values() {
                word(v.to_bits());
            }
            word(g.score.to_bits());
        }
        for &i in &self.ranking {
            word(i as u64);
        }
        word(self.reverse_solves as u64);
        bytes
    }
}

/// Solve one cycle and differentiate all measurements. Pass [Parameter::ALL]
/// or a nonempty subset without duplicates. Workers own independent gradient
/// columns and never split one sum. A zero dummy ratio admits a right derivative.
pub fn analyze(stage: &Stage, parameters: &[Parameter], workers: usize) -> Result<Report> {
    stage.validate()?;
    if workers == 0
        || parameters.is_empty()
        || parameters.len() > Parameter::ALL.len()
        || parameters
            .iter()
            .enumerate()
            .any(|(i, p)| parameters[..i].contains(p))
    {
        return Err(error(
            "expected workers and a nonempty set of unique switched-capacitor axes",
        ));
    }
    let (circuit, switches) = stage.build()?;
    let tape = stage.forward(&circuit)?;
    let metrics = stage.metrics(&tape)?;
    let (weights, reverse_solves) = reverse(stage, &circuit, &tape)?;
    let mut gradients: Vec<_> = parameters
        .iter()
        .map(|&parameter| Sensitivity {
            parameter,
            derivative: Metrics::default(),
            score: 0.,
        })
        .collect();
    parallel(&mut gradients, workers, 1, |_, g| {
        let p = g.parameter;
        let observations = stage.contract(p, &switches, &tape, &weights)?;
        g.derivative = stage.differentiate(metrics, p, observations)?;
        g.score = (stage[p] * g.derivative.total_error_rss).abs();
        if !g.score.is_finite() {
            return Err(error("non-finite switched-capacitor ranking"));
        }
        Ok(())
    })?;
    let mut ranking: Vec<_> = (0..gradients.len()).collect();
    ranking.sort_by(|&a, &b| {
        gradients[b]
            .score
            .total_cmp(&gradients[a].score)
            .then_with(|| gradients[a].parameter.cmp(&gradients[b].parameter))
    });
    let mut report = Report {
        waveform: tape.iter().map(Frame::sample).collect(),
        metrics,
        gradients,
        ranking,
        reverse_solves,
        sha256: String::new(),
    };
    report.sha256 = portable_sha::hex(&portable_sha::sha256_bytes(&report.bytes()));
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use Parameter::*;

    // Fresh physical circuit and nonlinear trajectory at each perturbation.
    // Read the three voltages by time and form the measurements independently
    // of the adjoint, its observation indices, and its metric chain rule.
    fn oracle(s: Stage) -> Result<[f64; 6]> {
        s.validate()?;
        let (circuit, _) = s.build()?;
        let tape = s.forward(&circuit)?;
        let at = |t| tape.iter().find(|f| f.time == t).unwrap().sample();
        let sample = at(s.t_sample).v_cap;
        let settling = sample - s.v_in;
        let pedestal = at(s.t_hold).v_cap - sample;
        let out = at(s.t_transfer).v_out;
        let gain = (s.vdd / 2. - out) / (s.v_in - s.vdd / 2.);
        let variance = BOLTZMANN * s.temperature / s.c_s;
        Ok([
            settling,
            pedestal,
            out,
            gain * s.c_f / s.c_s - 1.,
            variance.sqrt(),
            (settling * settling + pedestal * pedestal + variance).sqrt(),
        ])
    }

    fn central(s: Stage, axis: Parameter, step: f64) -> Result<[f64; 6]> {
        let mut hi = s;
        let mut lo = s;
        hi[axis] += step;
        lo[axis] -= step;
        let plus = oracle(hi)?;
        let minus = oracle(lo)?;
        Ok(from_fn(|i| (plus[i] - minus[i]) / (hi[axis] - lo[axis])))
    }

    fn relative(got: f64, expected: f64) -> f64 {
        if got == expected {
            0.
        } else {
            (got - expected).abs() / expected.abs()
        }
    }

    #[test]
    fn two_phase_mos1_all_gradients_two_step_central_fd_and_constant_solves() -> Result<()> {
        // Interior sizing exercises both directions of the dummy derivative.
        let s = Stage {
            dummy_ratio: 0.25,
            ..Stage::default()
        };
        let all = analyze(&s, Parameter::ALL, 1)?;
        let one = analyze(&s, &[Wn], 1)?;
        assert!(all.gradients.len() >= 20);
        assert_eq!(all.gradients.len(), Parameter::ALL.len());
        assert_eq!(one.reverse_solves, all.reverse_solves);
        assert_eq!(all.reverse_solves, (2 + 4 + 6) * s.steps_per_span);
        assert_eq!(one.gradients[0], all.gradients[0]);
        assert_eq!(one.waveform, all.waveform);
        assert!(all.waveform.iter().all(|v| v.phi1 == 0. || v.phi2 == 0.));
        assert!(all.metrics.v_track_err.abs() > 1e-4);
        assert!(all.metrics.v_pedestal.abs() > 1e-4);
        assert!(all.metrics.v_out_transfer > s.vdd * 0.5);
        for (value, reference) in all.metrics.values().into_iter().zip(oracle(s)?) {
            assert!(relative(value, reference) < 1e-13);
        }
        let mut max_error = 0_f64;
        for g in &all.gradients {
            let p = g.parameter;
            // Both overlap feedthrough and intrinsic channel charge must
            // actually participate in the sampled pedestal.
            if matches!(p, Cox | Cgd | Cgs | ClockSwing | EdgeSlope) {
                assert!((s[p] * g.derivative.v_pedestal).abs() > 1e-6);
            }
            // Channel modulation and thermal noise contribute very small
            // voltage changes. Use wider steps there to resolve subtraction,
            // and narrower steps on clock swing near the MOS knees.
            let h = s[p].abs()
                * match p {
                    LambdaN | LambdaP => 2e-2,
                    Temperature => 1e-3,
                    ClockSwing => 2e-5,
                    _ => 1e-4,
                };
            let coarse = central(s, p, h)?;
            let fine = central(s, p, h / 2.)?;
            for (i, adj) in g.derivative.values().into_iter().enumerate() {
                // Require both central differences and their Richardson
                // extrapolation. A zero reference must match exactly.
                for fd in [coarse[i], fine[i], (4. * fine[i] - coarse[i]) / 3.] {
                    let err = relative(adj, fd);
                    assert!(err <= 1e-6, "{p:?}[{i}] adj={adj:e} FD={fd:e} rel={err:e}");
                    max_error = max_error.max(err);
                }
            }
        }
        println!(
            "{} axes × 6 metrics, worst relative error {max_error:e}, 1 vs all solves {} == {}",
            all.gradients.len(),
            one.reverse_solves,
            all.reverse_solves
        );
        Ok(())
    }

    #[test]
    fn d1_dummy_cancellation_and_fail_closed_guards() -> Result<()> {
        let s = Stage::default();
        let half = Stage {
            dummy_ratio: 0.5,
            ..s
        };
        let off = analyze(&s, Parameter::ALL, 1)?;
        let serial = analyze(&half, Parameter::ALL, 1)?;
        let parallel = analyze(&half, Parameter::ALL, 4)?;
        // Compare the entire binary payload, including signed zeros.
        assert_eq!(serial.bytes(), parallel.bytes());
        assert_eq!(serial.sha256, parallel.sha256);
        assert_eq!(serial.sha256.len(), 64);
        assert_ne!(serial.sha256, off.sha256);
        assert!(serial.ranking.windows(2).all(|pair| {
            let a = serial.gradients[pair[0]];
            let b = serial.gradients[pair[1]];
            a.score > b.score || (a.score == b.score && a.parameter < b.parameter)
        }));
        let before = off.metrics.v_pedestal;
        let after = serial.metrics.v_pedestal;
        println!(
            "dummy off {before:e} V, half {after:e} V, 1T == 4T SHA-256 {}",
            serial.sha256
        );
        assert!(after.abs() < before.abs());
        // Integrate the exact local sensitivity over the finite sizing
        // change. A single tangent is only a first-order prediction.
        let slope = |r: &Report| {
            r.gradients
                .iter()
                .find(|g| g.parameter == DummyRatio)
                .unwrap()
                .derivative
                .v_pedestal
        };
        assert!(before * slope(&off) < 0.);
        for step in [1e-4, 5e-5] {
            let fd = central(half, DummyRatio, step)?;
            assert!(relative(slope(&serial), fd[1]) <= 1e-6);
        }
        let n = 32;
        let h = half.dummy_ratio / f64::from(n);
        let mut sum = slope(&off) + slope(&serial);
        for i in 1..n {
            let trial = Stage {
                dummy_ratio: f64::from(i) * h,
                ..s
            };
            let r = analyze(&trial, &[DummyRatio], 1)?;
            sum += if i % 2 == 0 { 2. } else { 4. } * slope(&r);
        }
        let predicted = h * sum / 3.;
        println!(
            "adjoint Δpedestal {predicted:e}, measured {:e}",
            after - before
        );
        assert!(relative(predicted, after - before) <= 1e-6);
        let invalid = |stage| assert!(analyze(&stage, &[Wn], 1).is_err());
        let edge = s.clock_swing / s.edge_slope;
        invalid(Stage {
            t_hold: s.t_sample + 0.5 * edge,
            ..s
        });
        invalid(Stage {
            t_hold: s.t_sample + edge,
            ..s
        });
        invalid(Stage {
            t_sample: edge,
            ..s
        });
        invalid(Stage {
            t_transfer: s.t_hold,
            ..s
        });
        invalid(Stage {
            t_transfer: s.t_hold + 0.5 * edge,
            ..s
        });
        invalid(Stage {
            v_in: 0.5 * s.vdd,
            ..s
        });
        invalid(Stage {
            dummy_ratio: -0.5,
            ..s
        });
        invalid(Stage { mos_level: 3, ..s });
        invalid(Stage {
            steps_per_span: 0,
            ..s
        });
        for &p in Parameter::ALL {
            let mut bad = s;
            bad[p] = f64::NAN;
            invalid(bad);
            bad[p] = f64::INFINITY;
            invalid(bad);
        }
        for p in [
            Cs,
            Cf,
            Cload,
            Cgs,
            Cgd,
            Cox,
            Temperature,
            Rin,
            Rout,
            EdgeSlope,
            ClockSwing,
        ] {
            for value in [0., -1.] {
                let mut bad = s;
                bad[p] = value;
                invalid(bad);
            }
        }
        assert!(analyze(&s, &[], 1).is_err());
        assert!(analyze(&s, &[Cs, Cs], 1).is_err());
        assert!(analyze(&s, &[Cs], 0).is_err());
        Ok(())
    }
}
