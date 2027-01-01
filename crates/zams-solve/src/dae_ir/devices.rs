use super::adjoint::{
    AcStamp,
    Axis::{Bias, Shared},
};
use super::{Binder, Branch, DaeEvalContract, DeviceIr, Law, Slot, Stamp};
use crate::detmath::{exp, expm1, pow};

const BOLTZMANN: f64 = 1.380649e-23;
const Q_E: f64 = 1.602176634e-19;
const TC: f64 = 0.0039;

#[derive(Clone, Copy)]
pub struct Resistor {
    pub pins: [usize; 2],
    pub resistance: usize,
    pub kelvin: usize,
}

impl Resistor {
    pub fn ohms(&self, p: &[f64]) -> f64 {
        p[self.resistance] * (1.0 + TC * (p[self.kelvin] - 300.0))
    }
}

impl DeviceIr for Resistor {
    type Slots = (Branch<2, 2>, Slot);

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let flow = b.branch(
            Law::Flow,
            self.pins,
            self.pins,
            [self.resistance, self.kelvin],
        );
        (flow, b.noise(self.pins))
    }

    fn ac_partials(&self, at: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        let g = self.ohms(at.p).recip();
        let factor = 1. + TC * (at.p[self.kelvin] - 300.);
        out.link(
            Shared(self.resistance),
            self.pins,
            self.pins,
            -g / at.p[self.resistance],
            0.,
        );
        out.link(
            Shared(self.kelvin),
            self.pins,
            self.pins,
            -g * TC / factor,
            0.,
        );
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let [a, b] = self.pins.map(|i| at.voltage(i));
        let r = at.p[self.resistance];
        let factor = 1.0 + TC * (at.p[self.kelvin] - 300.0);
        let g = self.ohms(at.p).recip();
        let i = (a - b) * g;
        out.put(slots.0, i, [g, -g], [-i / r, -i * TC / factor]);
    }

    fn eval_noise(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        // Norton equivalent of the series 4 k T R voltage spectrum.
        out.noise(
            slots.1,
            4.0 * BOLTZMANN * at.p[self.kelvin] / self.ohms(at.p),
        );
    }
}

#[derive(Clone, Copy)]
pub struct Capacitor {
    pub pins: [usize; 2],
    pub capacitance: usize,
    /// Fixed coefficient in Q/C = v + cubic * v^3.
    pub cubic: f64,
}

fn plate(out: &mut Stamp<'_>, slot: Branch<2, 1>, v: f64, c: f64, scale: f64, cubic: f64) {
    let a = cubic * v * v;
    let dq_dc = scale * v * (1.0 + a);
    let slope = c * scale * (1.0 + 3.0 * a);
    out.put(slot, c * dq_dc, [slope, -slope], [dq_dc]);
}

fn plate_partials(
    out: &mut AcStamp,
    at: DaeEvalContract<'_>,
    pins: [usize; 2],
    p: usize,
    scale: f64,
    cubic: f64,
) {
    let v = drop(at, pins);
    let curvature = 6. * at.p[p] * scale * cubic * v;
    out.link(Shared(p), pins, pins, 0., scale * (1. + 3. * cubic * v * v));
    out.link(Bias(pins[0]), pins, pins, 0., curvature);
    out.link(Bias(pins[1]), pins, pins, 0., -curvature);
}

impl DeviceIr for Capacitor {
    type Slots = Branch<2, 1>;

    fn is_affine(&self) -> bool {
        self.cubic == 0.
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(Law::Charge, self.pins, self.pins, [self.capacitance])
    }

    fn ac_partials(&self, at: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        plate_partials(out, at, self.pins, self.capacitance, 1., self.cubic);
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let [a, b] = self.pins.map(|i| at.voltage(i));
        plate(out, *slots, a - b, at.p[self.capacitance], 1.0, self.cubic);
    }
}

#[derive(Clone, Copy)]
pub struct Diode {
    pub pins: [usize; 2],
    pub saturation: usize,
    pub ideality: usize,
    pub kf: f64,
    pub af: f64,
}

impl DeviceIr for Diode {
    type Slots = (Branch<2, 2>, Slot);

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let flow = b.branch(
            Law::Flow,
            self.pins,
            self.pins,
            [self.saturation, self.ideality],
        );
        (flow, b.noise(self.pins))
    }

    fn ac_partials(&self, at: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        let n = at.p[self.ideality];
        let vt = n * 0.02585;
        let z = drop(at, self.pins) / vt;
        let e = exp(z);
        let g = (at.p[self.saturation] / vt) * e;
        for (axis, dg) in [
            (Bias(self.pins[0]), g / vt),
            (Bias(self.pins[1]), -g / vt),
            (Shared(self.saturation), e / vt),
            (Shared(self.ideality), -g * (1. + z) / n),
        ] {
            out.link(axis, self.pins, self.pins, dg, 0.);
        }
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let [a, b] = self.pins.map(|i| at.voltage(i));
        let v = out.limit_voltage(a - b, 0.1);
        let is = at.p[self.saturation];
        let n = at.p[self.ideality];
        let vt = n * 0.02585;
        let z = v / vt;
        let e = exp(z);
        let di_dis = expm1(z);
        let g = (is / vt) * e;
        out.put(slots.0, is * di_dis, [g, -g], [di_dis, -is * e * z / n]);
    }

    fn eval_noise(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let [a, b] = self.pins.map(|i| at.voltage(i));
        let z = (a - b) / (at.p[self.ideality] * 0.02585);
        let current = (at.p[self.saturation] * expm1(z)).abs();
        let shot = 2.0 * Q_E * current;
        let flicker = self.kf * pow(current, self.af) / at.frequency_hz();
        out.noise(slots.1, shot + flicker);
    }
}

/// Compact n-channel square law, linear body effect and channel length
/// modulation. Gate charge lives on three conservative two-plate branches.
#[derive(Clone, Copy)]
pub struct Mosfet {
    /// Drain, gate, source, bulk.
    pub pins: [usize; 4],
    pub beta: usize,
    pub threshold: usize,
    pub cox: usize,
}

impl DeviceIr for Mosfet {
    type Slots = (Branch<4, 2>, [Branch<2, 1>; 3], Slot);

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let [d, g, s, bulk] = self.pins;
        let channel = b.branch(Law::Flow, [d, s], self.pins, [self.beta, self.threshold]);
        let plates = [s, d, bulk].map(|i| b.branch(Law::Charge, [g, i], [g, i], [self.cox]));
        (channel, plates, b.noise([d, s]))
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        const BODY: f64 = 0.2;
        const LAMBDA: f64 = 0.08;
        let [d, g, s, b] = self.pins.map(|i| at.voltage(i));
        // Use the lower potential as the effective source.
        let (hi, lo, sign) = if d >= s { (d, s, 1.0) } else { (s, d, -1.0) };
        let v = hi - lo;
        let u = g - lo - at.p[self.threshold] + BODY * (b - lo);
        let (shape, du, dv) = if u <= 0.0 {
            (0.0, 0.0, 0.0)
        } else if v < u {
            (v * (u - 0.5 * v), v, u - v)
        } else {
            (0.5 * u * u, u, 0.0)
        };
        let beta = at.p[self.beta];
        let m = 1.0 + LAMBDA * v;
        let dbeta = sign * shape * m;
        let gm = sign * beta * du * m;
        let ghi = sign * beta * (dv * m + shape * LAMBDA);
        let glo = -ghi - gm * (1.0 + BODY);
        let (gd, gs) = if d >= s { (ghi, glo) } else { (glo, ghi) };
        out.put(slots.0, beta * dbeta, [gd, gm, gs, BODY * gm], [dbeta, -gm]);

        let c = at.p[self.cox];
        plate(out, slots.1[0], g - s, c, 1.0, 0.2);
        plate(out, slots.1[1], g - d, c, 0.2, 0.0);
        plate(out, slots.1[2], g - b, c, 0.1, 0.0);
    }

    fn eval_noise(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        // Long-channel thermal noise at the fixture's nominal 300 K.
        let [d, g, s, b] = self.pins.map(|i| at.voltage(i));
        let lo = d.min(s);
        let v = (d - s).abs();
        let u = g - lo - at.p[self.threshold] + 0.2 * (b - lo);
        let gm = at.p[self.beta] * u.clamp(0.0, v) * (1.0 + 0.08 * v);
        out.noise(slots.2, 4.0 * BOLTZMANN * 300.0 * (2.0 / 3.0) * gm);
    }
}

/// KCL incidence of a branch current, positive from pins[0] to pins[1].
fn incidence(b: &mut Binder<'_>, pins: [usize; 2], row: usize) -> Branch<1, 0> {
    assert_ne!(row, super::GROUND);
    b.branch(Law::Flow, pins, [row], [])
}

fn drop(at: DaeEvalContract<'_>, [p, n]: [usize; 2]) -> f64 {
    at.voltage(p) - at.voltage(n)
}

/// Independent voltage source. The branch row enforces Vp - Vn = V.
#[derive(Clone, Copy)]
pub struct VoltageSource {
    pub pins: [usize; 2],
    pub branch: usize,
    pub voltage: usize,
}

impl DeviceIr for VoltageSource {
    type Slots = (Branch<1, 0>, Branch<2, 1>);

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let row = [self.branch, super::GROUND];
        (
            incidence(b, self.pins, self.branch),
            b.branch(Law::Flow, row, self.pins, [self.voltage]),
        )
    }

    fn ac_partials(&self, _: DaeEvalContract<'_>, _: &mut AcStamp) -> crate::Result<()> {
        // The DC source offset changes Fp only. Its AC drive is fixed.
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        out.put(slots.0, at.x[self.branch], [1.], []);
        out.put(
            slots.1,
            drop(at, self.pins) - at.p[self.voltage],
            [1., -1.],
            [-1.],
        );
    }
}

/// Vp - Vn - d(L I)/dt = 0. The stored quantity on the KVL row is -flux.
#[derive(Clone, Copy)]
pub struct Inductor {
    pub pins: [usize; 2],
    pub branch: usize,
    pub inductance: usize,
}

impl DeviceIr for Inductor {
    type Slots = (Branch<1, 0>, Branch<2, 0>, Branch<1, 1>);

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let row = [self.branch, super::GROUND];
        (
            incidence(b, self.pins, self.branch),
            b.branch(Law::Flow, row, self.pins, []),
            b.branch(Law::Charge, row, [self.branch], [self.inductance]),
        )
    }

    fn ac_partials(&self, _: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        out.add(Shared(self.inductance), self.branch, self.branch, 0., -1.);
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let i = at.x[self.branch];
        let l = at.p[self.inductance];
        out.put(slots.0, i, [1.], []);
        out.put(slots.1, drop(at, self.pins), [1., -1.], []);
        out.put(slots.2, -l * i, [-l], [-i]);
    }
}

/// Voltage-controlled current source (G). Gain is in siemens.
#[derive(Clone, Copy)]
pub struct Vccs {
    pub pins: [usize; 2],
    pub control: [usize; 2],
    pub gain: usize,
}

impl DeviceIr for Vccs {
    type Slots = Branch<2, 1>;

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(Law::Flow, self.pins, self.control, [self.gain])
    }

    fn ac_partials(&self, _: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        out.link(Shared(self.gain), self.pins, self.control, 1., 0.);
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let g = at.p[self.gain];
        let v = drop(at, self.control);
        out.put(*slots, g * v, [g, -g], [v]);
    }
}

/// Voltage-controlled voltage source (E), with an explicit output current.
#[derive(Clone, Copy)]
pub struct Vcvs {
    pub pins: [usize; 2],
    pub branch: usize,
    pub control: [usize; 2],
    pub gain: usize,
}

impl DeviceIr for Vcvs {
    type Slots = (Branch<1, 0>, Branch<4, 1>);

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let row = [self.branch, super::GROUND];
        let [p, n] = self.pins;
        let [a, z] = self.control;
        (
            incidence(b, self.pins, self.branch),
            b.branch(Law::Flow, row, [p, n, a, z], [self.gain]),
        )
    }

    fn ac_partials(&self, _: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        out.link(
            Shared(self.gain),
            [self.branch, super::GROUND],
            self.control,
            -1.,
            0.,
        );
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let g = at.p[self.gain];
        let v = drop(at, self.control);
        out.put(slots.0, at.x[self.branch], [1.], []);
        out.put(slots.1, drop(at, self.pins) - g * v, [1., -1., -g, g], [-v]);
    }
}

/// K card between two KVL rows. Each inductor still owns its self flux.
/// The coupling coefficient is signed according to the winding orientations.
#[derive(Clone, Copy)]
pub struct MutualInductance {
    pub branches: [usize; 2],
    pub inductances: [usize; 2],
    pub coupling: usize,
}

impl DeviceIr for MutualInductance {
    type Slots = [Branch<1, 3>; 2];

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let [a, z] = self.branches;
        assert!(a != z && a != super::GROUND && z != super::GROUND);
        let [l1, l2] = self.inductances;
        [(a, z), (z, a)].map(|(row, col)| {
            b.branch(
                Law::Charge,
                [row, super::GROUND],
                [col],
                [l1, l2, self.coupling],
            )
        })
    }

    fn ac_partials(&self, at: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        let [p, q] = self.inductances;
        let [l1, l2] = self.inductances.map(|k| at.p[k]);
        let [a, b] = [l1, l2].map(crate::detmath::sqrt);
        let m = at.p[self.coupling] * a * b;
        let [i, j] = self.branches;
        for (row, col) in [(i, j), (j, i)] {
            out.add(Shared(p), row, col, 0., -0.5 * m / l1);
            out.add(Shared(q), row, col, 0., -0.5 * m / l2);
            out.add(Shared(self.coupling), row, col, 0., -(a * b));
        }
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let [l1, l2] = self.inductances.map(|p| at.p[p]);
        let [a, b] = [l1, l2].map(crate::detmath::sqrt);
        let m = at.p[self.coupling] * a * b;
        for (&slot, &other) in slots.iter().zip(self.branches.iter().rev()) {
            let i = at.x[other];
            let flux = -m * i;
            out.put(
                slot,
                flux,
                [-m],
                [0.5 * flux / l1, 0.5 * flux / l2, -(a * b) * i],
            );
        }
    }
}

/// Current-controlled current source (F). Control is an MNA current row.
#[derive(Clone, Copy)]
pub struct Cccs {
    pub pins: [usize; 2],
    pub control: usize,
    pub gain: usize,
}

impl DeviceIr for Cccs {
    type Slots = Branch<1, 1>;

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        assert_ne!(self.control, super::GROUND);
        b.branch(Law::Flow, self.pins, [self.control], [self.gain])
    }

    fn ac_partials(&self, _: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        out.link(
            Shared(self.gain),
            self.pins,
            [self.control, super::GROUND],
            1.,
            0.,
        );
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let i = at.x[self.control];
        let g = at.p[self.gain];
        out.put(*slots, g * i, [g], [i]);
    }
}

/// Current-controlled voltage source (H). Gain is a transresistance.
#[derive(Clone, Copy)]
pub struct Ccvs {
    pub pins: [usize; 2],
    pub branch: usize,
    pub control: usize,
    pub gain: usize,
}

impl DeviceIr for Ccvs {
    type Slots = (Branch<1, 0>, Branch<3, 1>);

    fn is_affine(&self) -> bool {
        true
    }

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        assert_ne!(self.control, super::GROUND);
        let [p, n] = self.pins;
        (
            incidence(b, self.pins, self.branch),
            b.branch(
                Law::Flow,
                [self.branch, super::GROUND],
                [p, n, self.control],
                [self.gain],
            ),
        )
    }

    fn ac_partials(&self, _: DaeEvalContract<'_>, out: &mut AcStamp) -> crate::Result<()> {
        out.add(Shared(self.gain), self.branch, self.control, -1., 0.);
        Ok(())
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let i = at.x[self.control];
        let g = at.p[self.gain];
        out.put(slots.0, at.x[self.branch], [1.], []);
        out.put(slots.1, drop(at, self.pins) - g * i, [1., -1., -g], [-i]);
    }
}
