use crate::kernels::compensated_exp as exp;
use crate::{Binder, Branch, DaeDevice, DaeEvalContract, Law, Stamp};

#[derive(Clone, Copy)]
pub struct Resistor {
    pub pins: [usize; 2],
    pub resistance: usize,
    pub kelvin: usize,
}

impl DaeDevice for Resistor {
    type Slots = Branch<2, 2>;

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(
            Law::Flow,
            self.pins,
            self.pins,
            [self.resistance, self.kelvin],
        )
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        const TC: f64 = 0.0039;
        let [a, b] = self.pins.map(|i| at.voltage(i));
        let r = at.p[self.resistance];
        let factor = 1.0 + TC * (at.p[self.kelvin] - 300.0);
        let g = (r * factor).recip();
        let i = (a - b) * g;
        out.put(*slots, i, [g, -g], [-i / r, -i * TC / factor]);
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

impl DaeDevice for Capacitor {
    type Slots = Branch<2, 1>;

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(Law::Charge, self.pins, self.pins, [self.capacitance])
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
}

impl DaeDevice for Diode {
    type Slots = Branch<2, 2>;

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(
            Law::Flow,
            self.pins,
            self.pins,
            [self.saturation, self.ideality],
        )
    }

    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let [a, b] = self.pins.map(|i| at.voltage(i));
        let v = out.limit_voltage(a - b, 0.1);
        let is = at.p[self.saturation];
        let n = at.p[self.ideality];
        let vt = n * 0.02585;
        let z = v / vt;
        let e = exp(z);
        let di_dis = if z.abs() < 0.5 {
            crate::kernels::expm1(z)
        } else {
            e - 1.0
        };
        let g = is * e / vt;
        out.put(*slots, is * di_dis, [g, -g], [di_dis, -is * e * z / n]);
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

impl DaeDevice for Mosfet {
    type Slots = (Branch<4, 2>, [Branch<2, 1>; 3]);

    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let [d, g, s, bulk] = self.pins;
        let channel = b.branch(Law::Flow, [d, s], self.pins, [self.beta, self.threshold]);
        let plates = [s, d, bulk].map(|i| b.branch(Law::Charge, [g, i], [g, i], [self.cox]));
        (channel, plates)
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
}
