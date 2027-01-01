//! Coupled operating-point and small-signal adjoints for level-one bipolar stages.
//!
//! The voltage source named by [Config::input] is driven at one volt AC. A
//! second experiment shorts all voltage drives and injects one ampere into the
//! loaded output. DC biases are unchanged in both experiments. The output
//! voltage is differential and can also be the reference voltage of a bias cell.
//!
//! For `F(v,p) = 0` and `Y(v,p) x = b`, solve `Yᵀ h = selector`. Form
//! `u[j] = -hᵀ Y_v[j] x` locally, then solve `Gᵀ w = u` with `G = F_v`.
//! Each derivative is `-hᵀ Y_p x - wᵀ F_p`. Both transposes are ordinary
//! transposes. Differentiate the complex ratios before projecting to real units.
//!
//! Uses the built-in DC solver, prime-node BJT stamps and sparse LU. Only
//! local device differentiation, contraction and reporting scale with the
//! parameter count for a fixed circuit.
//! Model parameters are shared by all instances of the same model. AREA is
//! instance-specific. R/C/L and independent DC biases are flattened values.
//! [reference] computes the DC voltage and its temperature coefficient
//! without requiring a drive source or a nonzero AC transfer.
//!
//! The transport axes are IS, BF, BR, NF and NR. CJE, CJC, TF and AREA are
//! reported even when defaulted. Other continuous fields (including VAF,
//! VAR, RB, RC and RE) are reported when present and enabled. Discrete
//! choices, TNOM and parallel-copy counts are fixed. Independent sources
//! must have unit multiplier after flattening. Unsupported laws such as
//! excess phase and current-dependent base resistance return errors.

use crate::detmath;
use crate::expr::{number, stamp_number};
use crate::linear::{parallel, Backend, Csc, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{
    error, voltage, Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, Complex64 as Z, DeviceEval,
    Node, Result, Source, SpiceDeck, SpiceElement, GROUND,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{LN_10, TAU};
use std::ops::{Add, Div, Mul, Sub};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

const ONE: Z = Z::new(1., 0.);
const ZERO: Z = Z::new(0., 0.);

#[derive(Clone, Copy, Debug)]
pub struct Config<'a> {
    /// Name of the independent input voltage source, e.g. "vin".
    pub input: &'a str,
    /// Positive and negative output node names, e.g. ("out", "0").
    pub output: (&'a str, &'a str),
    /// Instance whose external collector current is measured, positive into C.
    pub collector: &'a str,
    pub frequency_hz: f64,
    pub workers: usize,
}

/// Nominal quantities or their absolute derivatives per unit of a real parameter.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Response {
    pub gain: Z,
    pub gain_db: f64,
    pub phase_deg: f64,
    pub zin: Z,
    pub zin_mag: f64,
    pub zout: Z,
    pub zout_mag: f64,
    /// DC output voltage, including Vbg for a reference output.
    pub vout_dc: f64,
    pub ic_dc: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Gradient {
    pub parameter: String,
    pub nominal: f64,
    pub derivative: Response,
    /// Explicit AC term alone, useful for diagnosing bias dependence.
    pub fixed_bias_gain: Z,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolveCounts {
    pub operating_points: usize,
    /// Iterations inside the primal operating-point solve.
    pub newton_iterations: usize,
    /// Temperature tangents after the operating point has converged.
    pub dc_forward: usize,
    pub ac_forward: usize,
    pub ac_transpose: usize,
    /// Real right-hand sides, including both quadratures of each AC pullback.
    pub dc_transpose: usize,
}

#[derive(Debug)]
pub struct Report {
    pub value: Response,
    pub gradients: Vec<Gradient>,
    /// Indices ordered by decreasing |p d(gain_db)/dp|, ties by parameter name.
    pub ranking: Vec<usize>,
    pub solves: SolveCounts,
}

impl Response {
    fn fields(self) -> [f64; 12] {
        [
            self.gain.re,
            self.gain.im,
            self.gain_db,
            self.phase_deg,
            self.zin.re,
            self.zin.im,
            self.zin_mag,
            self.zout.re,
            self.zout.im,
            self.zout_mag,
            self.vout_dc,
            self.ic_dc,
        ]
    }

    fn checked(self) -> Result<Self> {
        if self.fields().into_iter().all(f64::is_finite) {
            Ok(self)
        } else {
            Err(error("non-finite bipolar response or derivative"))
        }
    }

    fn derivative(self, [gain, branch, zout]: [Z; 3], [vout_dc, ic_dc]: [f64; 2]) -> Result<Self> {
        // Zin = -1 / I(Vin) for the unit voltage drive.
        let zin = self.zin * branch * self.zin;
        let relative = gain / self.gain;
        Self {
            gain,
            gain_db: (20. / LN_10) * relative.re,
            phase_deg: relative.im.to_degrees(),
            zin,
            zin_mag: (zin / self.zin).re * self.zin_mag,
            zout,
            zout_mag: (zout / self.zout).re * self.zout_mag,
            vout_dc,
            ic_dc,
        }
        .checked()
    }
}

impl Report {
    /// Hash raw little-endian binary64 values (including signed zeros), names,
    /// rankings and solve counts. The worker budget is deliberately excluded.
    pub fn sha256(&self) -> String {
        let mut bytes = Vec::new();
        for v in self.value.fields() {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        bytes.extend_from_slice(&(self.gradients.len() as u64).to_le_bytes());
        for g in &self.gradients {
            bytes.extend_from_slice(&(g.parameter.len() as u64).to_le_bytes());
            bytes.extend_from_slice(g.parameter.as_bytes());
            for v in [g.nominal, g.fixed_bias_gain.re, g.fixed_bias_gain.im]
                .into_iter()
                .chain(g.derivative.fields())
            {
                bytes.extend_from_slice(&v.to_le_bytes());
            }
        }
        let s = self.solves;
        for i in [
            s.operating_points,
            s.newton_iterations,
            s.dc_forward,
            s.ac_forward,
            s.ac_transpose,
            s.dc_transpose,
        ]
        .into_iter()
        .chain(self.ranking.iter().copied())
        {
            bytes.extend_from_slice(&(i as u64).to_le_bytes());
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

// One real seed (a local DC coordinate or a model field), and two complex
// terminal-voltage directions (drive and output test). The mixed components
// of I + jωQ give (∂Y/∂seed) x directly, without materializing a Hessian.
// At DC the first direction instead carries the full temperature tangent.
#[derive(Clone, Copy, Default)]
struct Jet {
    v: f64,
    d: f64,
    ac: [Z; 2],
    mixed: [Z; 2],
}

impl Jet {
    fn constant(v: f64) -> Self {
        Self {
            v,
            ..Self::default()
        }
    }

    fn unary(self, v: f64, slope: f64, curvature: f64) -> Self {
        Self {
            v,
            d: self.d * slope,
            ac: self.ac.map(|x| x * slope),
            mixed: std::array::from_fn(|i| {
                self.mixed[i] * slope + self.ac[i] * (self.d * curvature)
            }),
        }
    }

    fn jet_exp(self) -> Self {
        let e = detmath::exp(self.v);
        self.unary(e, e, e)
    }

    fn jet_ln(self) -> Self {
        let r = self.v.recip();
        self.unary(detmath::log(self.v), r, -r * r)
    }

    fn reciprocal(self) -> Self {
        let r = self.v.recip();
        self.unary(r, -r * r, 2. * r * r * r)
    }

    fn product(self, b: Self) -> Self {
        Self {
            v: self.v * b.v,
            d: self.d * b.v + self.v * b.d,
            ac: std::array::from_fn(|i| self.ac[i] * b.v + b.ac[i] * self.v),
            mixed: std::array::from_fn(|i| {
                self.mixed[i] * b.v + b.mixed[i] * self.v + self.ac[i] * b.d + b.ac[i] * self.d
            }),
        }
    }
}

impl Add for Jet {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            v: self.v + b.v,
            d: self.d + b.d,
            ac: std::array::from_fn(|i| self.ac[i] + b.ac[i]),
            mixed: std::array::from_fn(|i| self.mixed[i] + b.mixed[i]),
        }
    }
}
impl Sub for Jet {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            v: self.v - b.v,
            d: self.d - b.d,
            ac: std::array::from_fn(|i| self.ac[i] - b.ac[i]),
            mixed: std::array::from_fn(|i| self.mixed[i] - b.mixed[i]),
        }
    }
}
impl Mul for Jet {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        self.product(b)
    }
}
impl Mul<f64> for Jet {
    type Output = Self;
    fn mul(self, b: f64) -> Self {
        Self {
            v: self.v * b,
            d: self.d * b,
            ac: self.ac.map(|x| x * b),
            mixed: self.mixed.map(|x| x * b),
        }
    }
}
impl Div for Jet {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        self.product(b.reciprocal())
    }
}

type Pair = [Node; 2];

fn difference(x: &[Z], [p, n]: Pair) -> Z {
    let get = |a: Node| if a == GROUND { ZERO } else { x[a.0] };
    get(p) - get(n)
}

// Entries of -F_p and the three explicit -hᵀ Y_p x contractions in order
// Vout(input), Iin(input), Vout(output test). For a DC reference only the
// first contraction is used, with G v_T + F_T in place of Y x.
#[derive(Default)]
struct Partial {
    rhs: Vec<(Node, f64)>,
    explicit: [Z; 3],
}

struct Fields<'a> {
    bias: &'a [f64],
    direction: Direction<'a>,
}

enum Direction<'a> {
    Static,
    Thermal {
        tangent: &'a [f64],
        adjoint: &'a [f64],
    },
    Ac {
        x: [Vec<Z>; 2],
        h: [Vec<Z>; 2],
        omega: f64,
    },
}

impl Fields<'_> {
    fn directions(&self, nodes: Pair) -> [Z; 2] {
        match &self.direction {
            Direction::Static => [ZERO; 2],
            Direction::Thermal { tangent, .. } => [
                Z::new(voltage(tangent, nodes[0]) - voltage(tangent, nodes[1]), 0.),
                ZERO,
            ],
            Direction::Ac { x, .. } => x.each_ref().map(|x| difference(x, nodes)),
        }
    }

    fn jw(&self) -> Z {
        match self.direction {
            Direction::Ac { omega, .. } => Z::new(0., omega),
            _ => ZERO,
        }
    }
}

impl Partial {
    fn project(&self, w: &[f64]) -> f64 {
        self.rhs.iter().map(|&(node, v)| w[node.0] * v).sum()
    }

    fn branch(&mut self, fields: &Fields, nodes: Pair, df: f64, [drive, test]: [Z; 2]) {
        if df != 0. {
            for (node, v) in [(nodes[0], -df), (nodes[1], df)] {
                if node != GROUND {
                    self.rhs.push((node, v));
                }
            }
        }
        match &fields.direction {
            Direction::Static => (),
            Direction::Thermal { adjoint, .. } => {
                self.explicit[0] -=
                    drive * (voltage(adjoint, nodes[0]) - voltage(adjoint, nodes[1]));
            }
            Direction::Ac { h, .. } => {
                let out = difference(&h[0], nodes);
                self.explicit[0] -= out * drive;
                self.explicit[1] -= difference(&h[1], nodes) * drive;
                self.explicit[2] -= out * test;
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Seed<'a> {
    Node(Node),
    Parameter(&'a str),
    Temperature,
}

struct Bipolar<'a> {
    name: &'a str,
    model: &'a str,
    params: BTreeMap<&'a str, f64>,
    pins: [Node; 4],
    external: [Node; 3],
    sign: f64,
    multiplier: f64,
    kelvin: f64,
    tracks_ambient: bool,
    nominal: f64,
}

const K_OVER_Q: f64 = 1.380649e-23 / 1.602176634e-19;
const REFERENCE: f64 = 300.15;

fn junction(v: Jet, isat: Jet, thermal: Jet) -> Jet {
    if isat.v == 0. && isat.d == 0. {
        return Jet::default();
    }
    let z = v / thermal;
    if z.v > detmath::log(f64::MAX) && isat.v > 0. {
        return (isat.jet_ln() + z).jet_exp() - isat;
    }
    let e = detmath::exp(z.v);
    isat * z.unary(detmath::expm1(z.v), e, e)
}

// The depletion branch contributes only jω dC·x. Differentiate C directly
// on each side of the continuous-slope FC knee, including m = 1.
fn depletion(v: Jet, mut c: Jet, mut potential: Jet, m: Jet, fc: Jet, t: f64, tn: f64) -> Jet {
    if c.v == 0. && c.d == 0. {
        return Jet::default();
    }
    let one = Jet::constant(1.);
    if t != tn {
        // Default SPICE junction temperature law in device/bjt.rs.
        let shift = |k: f64| {
            let ratio = k / REFERENCE;
            let eg = 1.16 - 7.02e-4 * k * k / (k + 1108.);
            Jet::constant(eg - ratio * 1.1150877 - 3. * K_OVER_Q * k * detmath::log(ratio))
        };
        let p0 = (potential - shift(tn)) * REFERENCE * tn.recip();
        let scaled = p0 * (t / REFERENCE) + shift(t);
        let factor = |k, p| one + m * (Jet::constant(4e-4 * (k - REFERENCE)) - (p - p0) / p0);
        c = c * factor(t, scaled) / factor(tn, potential);
        potential = scaled;
    }
    let cap = if v.v <= fc.v * potential.v {
        c * (m * (one - v / potential).jet_ln() * -1.).jet_exp()
    } else {
        let knee = c * (m * (one - fc).jet_ln() * -1.).jet_exp();
        knee * (one + m * ((v - fc * potential) / potential) / (one - fc))
    };
    Jet {
        mixed: v.ac.map(|x| x * cap.d),
        ..Jet::default()
    }
}

impl Bipolar<'_> {
    fn accumulate(&self, seed: Seed, f: &Fields, out: &mut Partial) -> Result<()> {
        let zero = Jet::default();
        let one = Jet::constant(1.);
        let param = |name, default| Jet {
            v: self.params.get(name).copied().unwrap_or(default),
            d: f64::from(seed == Seed::Parameter(name)),
            ..zero
        };
        let v = |node: Node| Jet {
            v: voltage(f.bias, node),
            d: f64::from(seed == Seed::Node(node)),
            ac: f.directions([node, GROUND]),
            ..zero
        };
        let mut branch = |nodes, current: Jet, charge: Jet| {
            let mixed = std::array::from_fn(|i| {
                (current.mixed[i] + f.jw() * charge.mixed[i]) * self.multiplier
            });
            out.branch(f, nodes, current.d * self.multiplier, mixed);
        };
        let [c, b, e, s] = self.pins;
        let sign = self.sign;
        let be = (v(b) - v(e)) * sign;
        let bc = (v(b) - v(c)) * sign;
        let area = param("area", 1.);
        let temperature = Jet {
            v: self.kelvin,
            d: f64::from(self.tracks_ambient && seed == Seed::Temperature),
            ac: if self.tracks_ambient && matches!(f.direction, Direction::Thermal { .. }) {
                [ONE, ZERO]
            } else {
                [ZERO; 2]
            },
            ..zero
        };
        let vt = temperature * K_OVER_Q;
        let ratio = temperature / Jet::constant(self.nominal);
        let scale = param("eg", 1.11) * (ratio - one) / vt + param("xti", 3.) * ratio.jet_ln();
        let beta = (param("xtb", 0.) * ratio.jet_ln()).jet_exp();
        let isat = param("is", 1e-16) * (scale.jet_exp() * area);
        let forward = junction(be, isat, param("nf", 1.) * vt);
        // Zams applies the default AREAB/AREAC factor a second time to ISbc.
        let reverse = junction(bc, isat * area, param("nr", 1.) * vt);
        let leakage = |v, i: Jet, n| junction(v, i * (scale / n).jet_exp() * (area / beta), n * vt);
        let ibe =
            forward / (param("bf", 100.) * beta) + leakage(be, param("ise", 0.), param("ne", 1.5));
        let ibc =
            reverse / (param("br", 1.) * beta) + leakage(bc, param("isc", 0.), param("nc", 2.));

        // Zero card values disable Early and high-injection terms.
        let inv = |name| {
            let value = param(name, 0.);
            if value.v == 0. {
                zero
            } else {
                value.reciprocal()
            }
        };
        let mut early = one - bc * inv("vaf") - be * inv("var");
        if early.v < 1e-6 {
            let slope = if early.v > 0. { early * 1e6 } else { zero };
            early = (one + slope * slope) * 0.5e-6;
        }
        let q2 = (forward * inv("ikf") + reverse * inv("ikr")) / area;
        let arg = one + q2 * 4.;
        if arg.v == 0. {
            return Err(error("singular BJT roll-off derivative"));
        }
        let root = if arg.v < 0. {
            zero
        } else {
            (param("nkf", 0.5) * arg.jet_ln()).jet_exp()
        };
        let inv_qb = early / ((one + root) * 0.5);
        let transport = (forward - reverse) * inv_qb;
        branch([c, e], transport * sign, zero);

        let lateral = param("subs", sign).v == -1.;
        let (terminal, polarity) = if lateral { (b, -sign) } else { (c, sign) };
        let vs = (v(s) - v(terminal)) * polarity;
        let substrate = junction(
            vs,
            param("iss", 0.) * scale.jet_exp() * area,
            param("ns", 1.) * vt,
        );
        for (i, key) in ["rc", "rb", "re"].into_iter().enumerate() {
            let (external, prime) = (self.external[i], self.pins[i]);
            if external != prime {
                let r = param(key, 0.) / area;
                branch([external, prime], (v(external) - v(prime)) / r, zero);
            }
        }
        if !matches!(f.direction, Direction::Ac { .. }) {
            branch([b, e], ibe * sign, zero);
            branch([b, c], ibc * sign, zero);
            branch([s, terminal], substrate * polarity, zero);
            return Ok(());
        }

        let cap =
            |voltage, c, vj, m, fc| depletion(voltage, c, vj, m, fc, self.kelvin, self.nominal);
        let fc = param("fc", 0.5);
        let cbe = cap(
            be,
            param("cje", 0.) * area,
            param("vje", 0.75),
            param("mje", 0.33),
            fc,
        );
        let mut tf = param("tf", 0.);
        if be.v > 0. {
            let itf = param("itf", 0.) * area;
            let fraction = if itf.v == 0. {
                one
            } else {
                forward / (forward + itf)
            };
            let extra = tf * param("xtf", 0.) * (bc * inv("vtf") * (1. / 1.44)).jet_exp();
            tf = tf + extra * fraction * fraction;
        }
        // The Vbc mixed term in Qbe reaches the collector column as well.
        branch([b, e], ibe * sign, (cbe + tf * forward * inv_qb) * sign);
        let cb = |v, c| cap(v, c, param("vjc", 0.75), param("mjc", 0.33), fc);
        let cjc = param("cjc", 0.) * area;
        let base = self.external[1];
        let intrinsic = if b == base {
            cjc
        } else {
            cjc * param("xcjc", 1.)
        };
        branch(
            [b, c],
            ibc * sign,
            (cb(bc, intrinsic) + param("tr", 0.) * reverse) * sign,
        );
        if base != b {
            let bx = (v(base) - v(c)) * sign;
            branch([base, c], zero, cb(bx, cjc - intrinsic) * sign);
        }

        let cs = cap(
            vs,
            param("cjs", 0.) * area,
            param("vjs", 0.75),
            param("mjs", 0.),
            zero,
        );
        branch([s, terminal], substrate * polarity, cs * polarity);

        Ok(())
    }
}

// Each continuous field must have a two-step finite-difference case below.
const MODEL_FIELDS: &[&str] = &[
    "is", "bf", "br", "nf", "nr", "vaf", "var", "ikf", "ikr", "nkf", "ise", "isc", "ne", "nc",
    "rb", "rc", "re", "cje", "cjc", "vje", "vjc", "mje", "mjc", "fc", "xcjc", "tf", "tr", "xtf",
    "itf", "vtf", "iss", "ns", "cjs", "vjs", "mjs", "eg", "xti", "xtb",
];

fn transistor<'a>(
    deck: &'a SpiceDeck,
    element: &'a SpiceElement,
    pins: [Node; 4],
    builder: &mut CircuitBuilder,
    dc_only: bool,
) -> Result<Bipolar<'a>> {
    let (name, args) = element
        .args
        .split_first()
        .ok_or_else(|| error("expected Q model"))?;
    let args: Vec<_> = args.iter().map(String::as_str).collect();
    let (area, kelvin, tracks_ambient) =
        crate::netlist::bjt_instance(&args, builder.temp_c.unwrap_or(27.))?;
    let card = deck
        .models
        .get(name)
        .ok_or_else(|| error(format!("unknown BJT model {name}")))?;
    let kind = BjtType::from_model(&card.model_type).ok_or_else(|| error("expected NPN or PNP"))?;
    if !card.strings.is_empty() {
        return Err(error("unsupported string-valued BJT field"));
    }
    let mut model = BjtModel::default();
    let mut nominal = builder.tnom.unwrap_or(27.);
    let mut params = BTreeMap::new();
    for (key, &value) in card.numeric.iter().map(|(k, v)| (k.as_str(), v)) {
        // Pin the laws implemented by the Jet even if the primal gains new ones.
        match (key, value) {
            ("level", 1.) | ("dcap", 2.) => (),
            ("tnom", _) => nominal = value,
            // Validate noise and excess phase through model.set below, but
            // keep them out of the DC axes. AC still needs a phase law.
            ("kf" | "af" | "ptf", _) if dc_only => (),
            _ if key == "subs" || MODEL_FIELDS.contains(&key) => {
                if params.insert(key, value).is_some() {
                    return Err(error(format!("repeated BJT field {name}.{key}")));
                }
            }
            _ => return Err(error(format!("unsupported BJT adjoint field {name}.{key}"))),
        }
        model.set(key, value)?;
    }
    for (key, value) in [
        ("is", 1e-16),
        ("bf", 100.),
        ("br", 1.),
        ("nf", 1.),
        ("nr", 1.),
        ("cje", 0.),
        ("cjc", 0.),
        ("tf", 0.),
    ] {
        params.entry(key).or_insert(value);
    }
    params.insert("area", area);
    model.set("tnom", nominal)?;
    let q = Bjt::with_prime_nodes(kind, pins, model, kelvin, area, || builder.private_node())?;
    let result = Bipolar {
        name: &element.name,
        model: name,
        params,
        pins: [0, 1, 2, 3].map(|i| q.nodes()[i]),
        external: [pins[0], pins[1], pins[2]],
        sign: q.polarity(),
        multiplier: element.multiplier,
        kelvin,
        tracks_ambient,
        nominal: nominal + 273.15,
    };
    builder.netlist_bjt(q, element.multiplier)?;
    Ok(result)
}

struct Linear {
    name: String,
    nominal: f64,
    rows: Pair,
    law: LinearLaw,
}

enum LinearLaw {
    Resistor,
    SeriesResistor,
    Capacitor,
    Inductor(Node),
    DcSource(f64),
}

impl Linear {
    fn partial(&self, f: &Fields) -> Partial {
        let [p, n] = self.rows;
        let drop = || f.directions(self.rows);
        let (df, ac) = match self.law {
            LinearLaw::Resistor => {
                let dg = -1. / self.nominal / self.nominal;
                let dv = voltage(f.bias, p) - voltage(f.bias, n);
                (dv * dg, drop().map(|x| x * dg))
            }
            // A sub-microohm SPICE link has its own Vp - Vn - R I = 0 row.
            LinearLaw::SeriesResistor => (-voltage(f.bias, p), drop().map(|x| x * -1.)),
            LinearLaw::Capacitor => (0., drop().map(|x| f.jw() * x)),
            // Work in terminal KCL. At fixed AC voltage, dI/dL = -I/L.
            // This also covers parallel windings whose internal KVL row is
            // replaced by a flux constraint. Their DC split is unobserved.
            LinearLaw::Inductor(row) => match &f.direction {
                Direction::Ac { x, .. } => {
                    (0., x.each_ref().map(|x| x[row.0] * -self.nominal.recip()))
                }
                _ => (0., [ZERO; 2]),
            },
            LinearLaw::DcSource(sign) => (sign, [ZERO; 2]),
        };
        let mut partial = Partial::default();
        partial.branch(f, self.rows, df, ac);
        partial
    }
}

struct Network<'a> {
    circuit: Circuit,
    bjts: Vec<Bipolar<'a>>,
    linear: Vec<Linear>,
    output: Pair,
}

struct Meters {
    input: Node,
    collector: Node,
}

fn assemble<'a>(
    deck: &'a SpiceDeck,
    output: (&str, &str),
    amplifier: Option<&Config>,
) -> Result<(Network<'a>, Option<Meters>)> {
    if !deck.libraries.is_empty() {
        return Err(error("native libraries are unsupported by the BJT adjoint"));
    }
    let option = |key: &str, default| deck.options.get(key).map_or(Ok(default), |s| number(s));
    let mut b = CircuitBuilder::new();
    b.set_netlist_gmin(option("gmin", CircuitBuilder::DEFAULT_GMIN)?)?;
    b.set_newton_tolerances(1e-10, 1e-16, 1e-12)?;
    b.temp_c = Some(option("temp", 27.)?);
    b.tnom = Some(option("tnom", 27.)?);
    if deck.options.contains_key("rshunt") || deck.options.contains_key("cshunt") {
        return Err(error("global shunts unsupported by the BJT adjoint"));
    }
    for (name, &value) in &deck.nodeset {
        b.nodeset(name, value);
    }
    let mut bjts = Vec::new();
    let mut linear = Vec::new();
    let mut input = None;
    let mut collector = None;
    let mut names = BTreeSet::new();
    for e in deck.elements() {
        if !names.insert(e.name.to_ascii_lowercase()) {
            return Err(error(format!("duplicate element {}", e.name)));
        }
        if e.kind == 'q' {
            let [c, base, emitter, sub] = e.nodes.as_slice() else {
                return Err(error("expected four flattened BJT pins"));
            };
            let mut pins = [c, base, emitter, sub].map(|s| b.node(s));
            if amplifier.is_some_and(|cfg| e.name.eq_ignore_ascii_case(cfg.collector)) {
                // Sense the true terminal current, including RC and junction
                // shunts, using a zero-volt meter in the collector lead.
                let internal = b.private_node();
                collector = Some(b.voltage(pins[0], internal, Source::Dc(0.)));
                pins[0] = internal;
            }
            bjts.push(transistor(deck, e, pins, &mut b, amplifier.is_none())?);
            continue;
        }
        if !matches!(e.kind, 'r' | 'c' | 'l' | 'v' | 'i') {
            return Err(error(format!("unsupported BJT adjoint device {}", e.name)));
        }
        // Scalar passive arguments already hold R/M, C*M and L/M. Use those
        // values for both the stamp and its derivative in flattened units.
        // Current sources retain M for per-copy bias replacement.
        if !matches!(e.kind, 'r' | 'c' | 'l') && e.multiplier != 1. {
            return Err(error(format!(
                "unsupported linear multiplier on {}",
                e.name
            )));
        }
        let [p, n] = e.nodes.as_slice() else {
            return Err(error("expected two terminals"));
        };
        let [p, n] = [p, n].map(|s| b.node(s));
        let nominal = match (e.kind, e.args.as_slice()) {
            ('r' | 'c', [value]) if !deck.models.contains_key(value) => stamp_number(value)?,
            ('l' | 'v' | 'i', [value]) => number(value)?,
            ('v' | 'i', [key, value]) if key == "dc" => number(value)?,
            _ => return Err(error(format!("unsupported BJT adjoint card {}", e.name))),
        };
        if !nominal.is_finite() || p == n {
            return Err(error(format!("invalid value or terminals on {}", e.name)));
        }
        let mut rows = [p, n];
        let mut name = e.name.clone();
        let law = match e.kind {
            'r' if nominal > 0. => {
                b.spice_resistor(p, n, nominal);
                LinearLaw::Resistor
            }
            'c' if nominal >= 0. => {
                b.capacitor(p, n, nominal);
                LinearLaw::Capacitor
            }
            'l' if nominal > 0. => LinearLaw::Inductor(b.named_inductor(&e.name, p, n, nominal)?),
            'v' => {
                let row = b.named_voltage(&e.name, p, n, Source::Dc(nominal), ZERO)?;
                if amplifier.is_some_and(|cfg| e.name.eq_ignore_ascii_case(cfg.input)) {
                    input = Some(row);
                }
                rows = [row, GROUND];
                name.push_str(".dc");
                LinearLaw::DcSource(-1.)
            }
            'i' => {
                b.current(p, n, Source::Dc(nominal));
                name.push_str(".dc");
                LinearLaw::DcSource(1.)
            }
            _ => {
                return Err(error(format!(
                    "expected R > 0, C >= 0 or L > 0 on {}",
                    e.name
                )))
            }
        };
        linear.push(Linear {
            name,
            nominal,
            rows,
            law,
        });
    }
    if bjts.is_empty() {
        return Err(error("expected a bipolar circuit"));
    }
    let resolve = |name| {
        b.existing_node(name)
            .ok_or_else(|| error(format!("unknown output node {name}")))
    };
    let output = [resolve(output.0)?, resolve(output.1)?];
    if output[0] == output[1] {
        return Err(error("output port terminals must differ"));
    }
    let circuit = b.build()?;
    for term in &mut linear {
        if matches!(term.law, LinearLaw::Resistor) && term.nominal <= 1e-6 {
            let [p, n] = term.rows;
            let (_, row) = circuit.spice_resistor_probe(p, n, term.nominal);
            let branch = row.ok_or_else(|| error("missing series resistance current row"))?;
            term.rows = [branch, GROUND];
            term.law = LinearLaw::SeriesResistor;
        }
    }
    let meters = input
        .zip(collector)
        .map(|(input, collector)| Meters { input, collector });
    Ok((
        Network {
            circuit,
            bjts,
            linear,
            output,
        },
        meters,
    ))
}

fn factor_ac(g: &Matrix, c: &Matrix, hz: f64) -> Result<ComplexGpLu> {
    // The circuit's frozen G pattern includes all charge slots. Look up
    // each C entry explicitly so a new structural term cannot go missing.
    let g_csc = Csc::from(g);
    let pattern = CscPattern {
        n: g.dim(),
        col_ptr: g_csc.offsets,
        row_idx: g_csc.row_indices,
    };
    let mut values: Vec<_> = g_csc.values.iter().map(|&v| Z::new(v, 0.)).collect();
    for row in 0..c.dim() {
        for &(col, cap) in c.row(row) {
            if cap == 0. {
                continue;
            }
            let start = pattern.col_ptr[col];
            let j = pattern.row_idx[start..pattern.col_ptr[col + 1]]
                .binary_search(&row)
                .map_err(|_| error("missing BJT AC charge slot"))?;
            values[start + j].im += (cap * hz) * TAU;
        }
    }
    let mut lu = ComplexGpLu::analyze(&pattern)?;
    lu.factor(&values)?;
    Ok(lu)
}

fn experiments<'a>(
    net: &Network,
    meters: &Meters,
    bias: &'a [f64],
    lu: &ComplexGpLu,
    hz: f64,
    solves: &mut SolveCounts,
) -> Result<(Fields<'a>, Response)> {
    let n = bias.len();
    let mut drive = vec![ZERO; n];
    drive[meters.input.0] = ONE;
    let mut probe = vec![ZERO; n];
    for (&node, sign) in net.output.iter().zip([1., -1.]) {
        if node != GROUND {
            probe[node.0] = ONE * sign;
        }
    }
    let mut x = [drive.clone(), probe.clone()];
    let mut h = [probe, drive];
    let mut work = vec![ZERO; n];
    for rhs in &mut x {
        lu.solve(rhs, &mut work);
        solves.ac_forward += 1;
    }
    for rhs in &mut h {
        lu.solve_transpose(rhs, &mut work);
        solves.ac_transpose += 1;
    }
    if !x.iter().chain(&h).flatten().all(|z| z.is_finite()) {
        return Err(error("non-finite BJT AC solution"));
    }
    let gain = difference(&x[0], net.output);
    if gain == ZERO {
        return Err(error("zero transfer has no dB or phase derivative"));
    }
    let branch = x[0][meters.input.0];
    let zout = difference(&x[1], net.output);
    if branch == ZERO || zout == ZERO {
        return Err(error("undefined input or output impedance derivative"));
    }
    let zin = ONE * -1. / branch;
    let value = Response {
        gain,
        gain_db: 20. * detmath::log10(gain.abs()),
        phase_deg: detmath::atan2(gain.im, gain.re).to_degrees(),
        zin,
        zin_mag: zin.abs(),
        zout,
        zout_mag: zout.abs(),
        vout_dc: voltage(bias, net.output[0]) - voltage(bias, net.output[1]),
        ic_dc: bias[meters.collector.0],
    }
    .checked()?;
    Ok((
        Fields {
            bias,
            direction: Direction::Ac {
                x,
                h,
                omega: TAU * hz,
            },
        },
        value,
    ))
}

fn bias_terms(net: &Network, f: &Fields, mut add: impl FnMut(usize, [Z; 3])) -> Result<()> {
    for q in &net.bjts {
        // Seed tied pins together exactly once, including a split external base.
        let nodes = [q.pins[0], q.pins[1], q.pins[2], q.pins[3], q.external[1]];
        for (i, &node) in nodes.iter().enumerate() {
            if node == GROUND || nodes[..i].contains(&node) {
                continue;
            }
            let mut partial = Partial::default();
            q.accumulate(Seed::Node(node), f, &mut partial)?;
            add(node.0, partial.explicit);
        }
    }
    Ok(())
}

fn select(output: Pair, n: usize) -> Vec<f64> {
    let mut row = vec![0.; n];
    for (node, sign) in output.into_iter().zip([1., -1.]) {
        if node != GROUND {
            row[node.0] = sign;
        }
    }
    row
}

// The first two right-hand sides select the DC outputs. Each subsequent
// pair holds the real and imaginary bias derivative of one AC observation.
fn bias_adjoints(
    net: &Network,
    collector: Node,
    f: &Fields,
    g: &Matrix,
    workers: usize,
    solves: &mut SolveCounts,
) -> Result<[Vec<f64>; 8]> {
    let mut rows = std::array::from_fn(|_| vec![0.; g.dim()]);
    rows[0] = select(net.output, g.dim());
    rows[1][collector.0] = 1.;
    bias_terms(net, f, |i, partial| {
        for (j, z) in partial.into_iter().enumerate() {
            rows[2 + 2 * j][i] += z.re;
            rows[3 + 2 * j][i] += z.im;
        }
    })?;
    let dc = crate::adjoint::factor(g)?;
    parallel(&mut rows, workers, 1, |_, row| {
        dc.solve_transpose(row, &mut vec![0.; g.dim()]);
        if !row.iter().all(|v| v.is_finite()) {
            return Err(error("non-finite bipolar DC adjoint"));
        }
        Ok(())
    })?;
    solves.dc_transpose += rows.len();
    Ok(rows)
}

fn partials(net: &Network, f: &Fields) -> Result<BTreeMap<String, (f64, Partial)>> {
    let mut partials = BTreeMap::<String, (f64, Partial)>::new();
    for q in &net.bjts {
        for (&key, &nominal) in &q.params {
            if key == "subs"
                || (nominal == 0.
                    && matches!(
                        key,
                        "rc" | "rb" | "re" | "vaf" | "var" | "ikf" | "ikr" | "itf" | "vtf"
                    ))
            {
                continue;
            }
            let prefix = if key == "area" { q.name } else { q.model };
            let name = format!("{prefix}.{key}");
            let entry = partials
                .entry(name)
                .or_insert_with(|| (nominal, Partial::default()));
            q.accumulate(Seed::Parameter(key), f, &mut entry.1)?;
        }
    }
    for term in &net.linear {
        if partials
            .insert(term.name.clone(), (term.nominal, term.partial(f)))
            .is_some()
        {
            return Err(error(format!("ambiguous parameter {}", term.name)));
        }
    }
    Ok(partials)
}

fn gradients(
    net: &Network,
    f: &Fields,
    w: &[Vec<f64>; 8],
    value: Response,
) -> Result<Vec<Gradient>> {
    partials(net, f)?
        .into_iter()
        .map(|(parameter, (nominal, partial))| {
            let project = |i: usize| partial.project(&w[i]);
            let ac = std::array::from_fn(|i| {
                partial.explicit[i] + Z::new(project(2 + 2 * i), project(3 + 2 * i))
            });
            let derivative = value.derivative(ac, [project(0), project(1)])?;
            if !(derivative.gain_db * nominal).is_finite() {
                return Err(error(format!(
                    "non-finite gain contribution from {parameter}"
                )));
            }
            Ok(Gradient {
                parameter,
                nominal,
                derivative,
                fixed_bias_gain: partial.explicit[0],
            })
        })
        .collect()
}

fn operating_point(net: &mut Network, solves: &mut SolveCounts) -> Result<Vec<f64>> {
    let bias = net.circuit.operating_point(None, None, &Backend::Sparse)?;
    solves.operating_points += 1;
    solves.newton_iterations = net.circuit.dc_stats().iterations;
    Ok(bias)
}

/// Analyze an expanded SPICE deck with Q, linear R, C, L and DC V/I
/// sources. AC cards are overridden by the two unit port experiments. Model
/// fields use "model.field", device areas use "instance.area", and source
/// biases use "source.dc". Phase is locally unwrapped and measured in degrees.
///
/// ```
/// # fn main() -> zams_solve::Result<()> {
/// use zams_solve::{bjt_adjoint::{analyze, Config}, parse_spice_str};
/// let deck = parse_spice_str("Common emitter
/// Vcc vcc 0 5
/// Vin base 0 0.85
/// Rc vcc out 2k
/// Re e 0 200
/// Q1 out base e 0 np
/// .model np npn(is=1e-16 bf=100 vaf=60 cjc=1p tf=50p)", None)?;
/// let report = analyze(&deck, &Config {
///     input: "vin", output: ("out", "0"), collector: "q1",
///     frequency_hz: 1e6, workers: 1,
/// })?;
/// assert!(report.gradients.iter().any(|g| g.parameter == "np.bf"));
/// # Ok(()) }
/// ```
pub fn analyze(deck: &SpiceDeck, cfg: &Config) -> Result<Report> {
    if !(1..=256).contains(&cfg.workers)
        || !(cfg.frequency_hz > 0. && (cfg.frequency_hz * TAU).is_finite())
    {
        return Err(error(
            "expected positive finite frequency and 1..=256 workers",
        ));
    }
    let (mut net, meters) = assemble(deck, cfg.output, Some(cfg))?;
    let meters = meters.ok_or_else(|| error("unknown voltage source or BJT collector instance"))?;
    net.circuit.set_osdi_workers(cfg.workers);
    let mut solves = SolveCounts::default();
    let bias = operating_point(&mut net, &mut solves)?;
    // The supported devices have identical unlimited DC and AC flow laws.
    let (g, c) = net.circuit.ac_jacobians(0., &bias)?;
    let ac = factor_ac(&g, &c, cfg.frequency_hz)?;
    let (fields, value) = experiments(&net, &meters, &bias, &ac, cfg.frequency_hz, &mut solves)?;
    let w = bias_adjoints(
        &net,
        meters.collector,
        &fields,
        &g,
        cfg.workers,
        &mut solves,
    )?;
    let gradients = gradients(&net, &fields, &w, value)?;
    let score = |i: usize| (gradients[i].nominal * gradients[i].derivative.gain_db).abs();
    let mut ranking: Vec<_> = (0..gradients.len()).collect();
    ranking.sort_by(|&a, &b| score(b).total_cmp(&score(a)));
    Ok(Report {
        value,
        gradients,
        ranking,
        solves,
    })
}

/// Bandgap output in volts and its local temperature coefficient in V/K.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reference {
    pub v_bg_dc: f64,
    pub dv_bg_dt: f64,
}

#[derive(Debug)]
pub struct ReferenceReport {
    pub value: Reference,
    /// Parameter name, nominal, then dVbg/dp and d²Vbg/(dT dp).
    pub gradients: BTreeMap<String, (f64, Reference)>,
    pub solves: SolveCounts,
}

/// Differentiate a DC reference at the deck temperature. Vary the operating
/// temperature at fixed nominal model temperature and fixed flattened sources
/// and passives. No AC port or excitation is needed.
///
/// The temperature tangent t solves G t = -F_T. With t held fixed the
/// mixed device derivatives contract -hᵀ ∂(G t + F_T), where Gᵀ h selects
/// Vbg. A final DC adjoint accounts for the shift of the operating point.
pub fn reference(deck: &SpiceDeck, output: (&str, &str)) -> Result<ReferenceReport> {
    let (mut net, _) = assemble(deck, output, None)?;
    let mut solves = SolveCounts::default();
    let bias = operating_point(&mut net, &mut solves)?;
    let n = bias.len();
    let dc = crate::adjoint::factor(&net.circuit.jacobians(0., &bias)?.0)?;
    let mut work = vec![0.; n];
    let mut tangent = vec![0.; n];
    let mut thermal = Partial::default();
    let point = Fields {
        bias: &bias,
        direction: Direction::Static,
    };
    for q in &net.bjts {
        q.accumulate(Seed::Temperature, &point, &mut thermal)?;
    }
    for (node, v) in thermal.rhs {
        tangent[node.0] += v;
    }
    dc.solve(&mut tangent, &mut work);
    solves.dc_forward += 1;
    let mut adjoint = select(net.output, n);
    dc.solve_transpose(&mut adjoint, &mut work);
    solves.dc_transpose += 1;
    let fields = Fields {
        bias: &bias,
        direction: Direction::Thermal {
            tangent: &tangent,
            adjoint: &adjoint,
        },
    };
    let mut mixed = vec![0.; n];
    bias_terms(&net, &fields, |i, partial| mixed[i] += partial[0].re)?;
    dc.solve_transpose(&mut mixed, &mut work);
    solves.dc_transpose += 1;
    if !tangent
        .iter()
        .chain(&adjoint)
        .chain(&mixed)
        .all(|v| v.is_finite())
    {
        return Err(error("non-finite BJT temperature solution"));
    }
    let differential = |x: &[f64]| voltage(x, net.output[0]) - voltage(x, net.output[1]);
    let checked = |v_bg_dc: f64, dv_bg_dt: f64| {
        if v_bg_dc.is_finite() && dv_bg_dt.is_finite() {
            Ok(Reference { v_bg_dc, dv_bg_dt })
        } else {
            Err(error(
                "non-finite reference voltage or temperature coefficient",
            ))
        }
    };
    let value = checked(differential(&bias), differential(&tangent))?;
    let mut gradients = BTreeMap::new();
    for (name, (nominal, p)) in partials(&net, &fields)? {
        let derivative = checked(p.project(&adjoint), p.explicit[0].re + p.project(&mixed))?;
        gradients.insert(name, (nominal, derivative));
    }
    Ok(ReferenceReport {
        value,
        gradients,
        solves,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, parse_spice_str, AcScale, AcSweep};
    use std::fmt::Write;

    // Direct-coupled common emitter and PNP follower. Two reverse-connected
    // bias diodes use the same cards to exercise BR and NR at measurable
    // currents while both amplifying transistors remain forward active.
    fn stage(key: &str, change: f64) -> String {
        let p = |name: &str, v: f64| if name == key { v + change } else { v };
        let mut deck = format!(
            ".options reltol=1e-10 abstol=1e-16 vntol=1e-12
Vcc vcc 0 {}
Vin in 0 {} ac 1
Rbias in bn {}
Rdn dn 0 {}
Qdn dn bn bn 0 n {}
Re en 0 {}
Rc vcc mid {}
Qn mid bn en 0 n {}
Rdp vcc dp {}
Qdp dp mid mid vcc p {}
Qp 0 mid out vcc p {}
Rl vcc load {}
Ll load out {}
Cl out 0 {}
Rf out bn {}
",
            p("vcc.dc", 3.3),
            p("vin.dc", 0.79),
            p("rbias", 960.),
            p("rdn", 1450.),
            p("qdn.area", 1.08),
            p("re", 190.),
            p("rc", 1550.),
            p("qn.area", 1.24),
            p("rdp", 1620.),
            p("qdp.area", 1.45),
            p("qp.area", 1.15),
            p("rl", 540.),
            p("ll", 1.5e-6),
            p("cl", 5.2e-12),
            p("rf", 15000.),
        );
        for (model, kind, i) in [("n", "npn", 0), ("p", "pnp", 1)] {
            write!(deck, ".model {model} {kind}(").unwrap();
            for (field, values) in [
                ("is", [1.6e-15, 2.3e-15]),
                ("bf", [62., 45.]),
                ("br", [1.5, 1.3]),
                ("vaf", [25., 22.]),
                ("var", [31., 21.]),
                ("nf", [1.014, 1.024]),
                ("nr", [1.03, 1.015]),
                ("cje", [2.5e-12, 3.2e-12]),
                ("cjc", [1.4e-12, 2.2e-12]),
                ("tf", [1.8e-10, 2.9e-10]),
                ("rb", [60., 80.]),
                ("rc", [20., 23.]),
                ("re", [14., 18.]),
            ] {
                let v = p(&format!("{model}.{field}"), values[i]);
                write!(deck, " {field}={v}").unwrap();
            }
            deck.push_str(")\n");
        }
        deck
    }

    fn config(workers: usize) -> Config<'static> {
        Config {
            input: "vin",
            output: ("out", "0"),
            collector: "qn",
            frequency_hz: 13.5e6,
            workers,
        }
    }

    fn run(deck: &str, cfg: &Config) -> Result<Report> {
        analyze(
            &parse_spice_str(&format!("Bipolar stage\n{deck}"), None)?,
            cfg,
        )
    }

    // Rebuild every perturbed circuit with the independent compact parser,
    // a physical current probe, a fresh Newton solve and the standard AC sweep.
    fn oracle(deck: &str, hz: f64) -> Result<[f64; 12]> {
        let deck = deck.replace("Qn mid", "Vmeter mid cn 0\nQn cn");
        let sweep = AcSweep {
            scale: AcScale::Lin,
            points: 1,
            start: hz,
            stop: hz,
        };
        let backend = &Backend::Sparse;
        let mut c = parse_netlist(&deck)?;
        let dc = c.operating_point(None, None, backend)?;
        let ac = c.ac_sweep_at_state(&sweep, 0., &dc, backend)?;
        let out = c.node("out").unwrap().0;
        let gain = ac[0].x[out];
        let zin = Z::new(-1., 0.) / ac[0].x[c.branch("vin").unwrap().0];
        let test = deck.replace("ac 1", "ac 0") + "Itest 0 out 0 ac 1\n";
        let t = parse_netlist(&test)?;
        let z = t.ac_sweep_at_state(&sweep, 0., &dc, backend)?;
        let zout = z[0].x[t.node("out").unwrap().0];
        Ok([
            gain.re,
            gain.im,
            20. * gain.abs().log10(),
            gain.im.atan2(gain.re).to_degrees(),
            zin.re,
            zin.im,
            zin.abs(),
            zout.re,
            zout.im,
            zout.abs(),
            dc[out],
            dc[c.branch("vmeter").unwrap().0],
        ])
    }

    const METRICS: [&str; 12] = [
        "Re Av",
        "Im Av",
        "gain dB",
        "phase deg",
        "Re Zin",
        "Im Zin",
        "|Zin|",
        "Re Zout",
        "Im Zout",
        "|Zout|",
        "Vout DC",
        "Ic DC",
    ];

    fn relative(actual: f64, expected: f64) -> f64 {
        if actual == expected {
            0.
        } else {
            (actual - expected).abs() / expected.abs()
        }
    }

    // Check every response component at h and h/2. Keep the finer difference
    // for the fixed-bias comparison, and require a measurable AC perturbation.
    fn check_two_steps(
        g: &Gradient,
        hz: f64,
        fraction: f64,
        deck: impl Fn(f64) -> String,
        worst: &mut [[f64; 12]; 2],
    ) -> Result<[f64; 12]> {
        let name = &g.parameter;
        let mut fd = [0.; 12];
        for (step, errors) in worst.iter_mut().enumerate() {
            let h = g.nominal * fraction / (step + 1) as f64;
            let lo = oracle(&deck(-h), hz)?;
            let hi = oracle(&deck(h), hz)?;
            for (i, actual) in g.derivative.fields().into_iter().enumerate() {
                fd[i] = (hi[i] - lo[i]) / (2. * h);
                let err = relative(actual, fd[i]);
                assert!(
                    err <= 1e-6,
                    "{name}, {}, h={h:e}, adj={actual:e}, FD={:e}, error={err:e}",
                    METRICS[i],
                    fd[i]
                );
                errors[i] = errors[i].max(err);
            }
            assert!(fd[0] != 0. || fd[1] != 0., "{name} has no gain signal");
        }
        Ok(fd)
    }

    #[test]
    fn complementary_stage_two_step_rebiased_oracle() -> Result<()> {
        let cfg = config(1);
        let deck = stage("", 0.);
        let r = run(&deck, &cfg)?;
        assert_eq!(r.gradients.len(), 41);
        assert!(r.value.gain.abs() > 1. && r.value.ic_dc > 0.);
        let reference = oracle(&deck, cfg.frequency_hz)?;
        for (i, v) in r.value.fields().into_iter().enumerate() {
            assert!(relative(v, reference[i]) < 1e-11, "nominal {}", METRICS[i]);
        }

        let mut worst = [[0_f64; 12]; 2];
        let mut ablations = 0;
        for g in &r.gradients {
            let name = g.parameter.as_str();
            // The emission factors and sources are inside exponential laws.
            // Use wider relative steps on weak inverse-gain and series terms.
            let fraction = match name.rsplit_once('.') {
                Some((_, "nf" | "nr" | "dc")) => 1e-5,
                Some((_, "bf" | "br" | "vaf" | "var" | "rb" | "rc" | "re")) => 4e-4,
                _ => 5e-5,
            };
            let fd = check_two_steps(
                g,
                cfg.frequency_hz,
                fraction,
                |h| stage(name, h),
                &mut worst,
            )?;
            if matches!(
                name,
                "n.is" | "p.is" | "n.bf" | "p.bf" | "n.vaf" | "p.vaf" | "rbias" | "rf"
            ) {
                let fixed = (g.fixed_bias_gain / r.value.gain).re * (20. / LN_10);
                let omitted = relative(fixed, fd[2]);
                let err = relative(g.derivative.gain_db, fd[2]);
                assert!(omitted > 0.35);
                println!(
                    "{name} gain dB relative error fixed bias {omitted:.4e}, coupled {err:.4e}"
                );
                ablations += 1;
            }
        }
        assert_eq!(ablations, 8);
        for (i, metric) in METRICS.iter().enumerate() {
            println!(
                "41 parameters {metric} worst relative errors h {:.4e}, h/2 {:.4e}",
                worst[0][i], worst[1][i]
            );
        }
        assert_eq!(
            (
                r.solves.operating_points,
                r.solves.ac_forward,
                r.solves.ac_transpose,
                r.solves.dc_transpose
            ),
            (1, 2, 2, 8)
        );
        // Increase P at fixed MNA dimension. Extra parallel loads do not
        // change the DC equations or their Newton trajectory.
        let mut larger = deck;
        for i in 0..128 {
            writeln!(larger, "Cload{i} out 0 1f").unwrap();
        }
        let more = run(&larger, &cfg)?;
        assert_eq!(more.gradients.len(), 169);
        assert_eq!(r.solves, more.solves);
        println!("41 and 169 parameters {:?}", r.solves);
        Ok(())
    }

    // Bias BE, BC and the selected substrate junction forward together.
    // The non-unit area scales both roll-off currents and ITF, while the
    // temperature offset activates the leakage and depletion scaling laws.
    fn saturated_stage(subs: i32, key: &str, change: f64) -> String {
        let p = |name, v| if key == name { v + change } else { v };
        let vs = if subs == 1 { 0.43 } else { 0.285 };
        let mut deck = format!(
            ".options reltol=1e-10 abstol=1e-16 vntol=1e-12
.temp 47
Vin in 0 0.685 ac 1
Vcc vcc 0 0.075
Vsub sub 0 {vs}
Rin in b 700
Rc vcc out 560
Rlead out mid 50
Re e 0 280
Qn mid b e sub n {} m=1.3
.model n npn(level=1 dcap=2 tnom=32 subs={subs}",
            p("area", 1.6)
        );
        for (field, value) in [
            ("is", 1.5e-15),
            ("bf", 62.),
            ("br", 2.),
            ("nf", 1.02),
            ("nr", 1.075),
            ("vaf", 5.),
            ("var", 3.5),
            ("ikf", 1e-4),
            ("ikr", 4e-5),
            ("nkf", 0.65),
            ("ise", 1e-13),
            ("isc", 1.5e-13),
            ("ne", 1.4),
            ("nc", 1.35),
            ("rb", 125.),
            ("rc", 40.),
            ("re", 30.),
            ("cje", 3e-12),
            ("cjc", 2e-12),
            ("vje", 0.78),
            ("vjc", 0.71),
            ("mje", 0.36),
            ("mjc", 0.43),
            ("fc", 0.48),
            ("xcjc", 0.55),
            ("tf", 6.5e-10),
            ("tr", 1.6e-9),
            ("xtf", 1.1),
            ("itf", 7.5e-5),
            ("vtf", 0.75),
            ("iss", 3e-11),
            ("ns", 1.28),
            ("cjs", 3e-12),
            ("vjs", 0.69),
            ("mjs", 0.42),
            ("eg", 1.11),
            ("xti", 3.2),
            ("xtb", 1.4),
        ] {
            write!(deck, " {field}={}", p(field, value)).unwrap();
        }
        deck.push_str(")\n");
        deck
    }

    #[test]
    fn every_model_field_and_area_two_step_oracle() -> Result<()> {
        let cfg = config(1);
        for subs in [1, -1] {
            let deck = saturated_stage(subs, "", 0.);
            let r = run(&deck, &cfg)?;
            let nominal = oracle(&deck, cfg.frequency_hz)?;
            for (i, v) in r.value.fields().into_iter().enumerate() {
                assert!(
                    relative(v, nominal[i]) < 1e-11,
                    "subs={subs} {}",
                    METRICS[i]
                );
            }
            // LEVEL, DCAP, TNOM and SUBS select the operating law and stay fixed.
            let model = r.gradients.iter().filter(|g| g.parameter.starts_with("n."));
            assert_eq!(model.count(), MODEL_FIELDS.len());
            let mut worst = [[0_f64; 12]; 2];
            for field in MODEL_FIELDS.iter().copied().chain(["area"]) {
                let prefix = if field == "area" { "qn" } else { "n" };
                let name = format!("{prefix}.{field}");
                let g = r
                    .gradients
                    .iter()
                    .find(|g| g.parameter == name)
                    .unwrap_or_else(|| panic!("missing gradient for {name}"));
                let fraction = match field {
                    "nf" | "nr" | "ne" | "nc" | "ns" => 1e-5,
                    _ => 1e-4,
                };
                check_two_steps(
                    g,
                    cfg.frequency_hz,
                    fraction,
                    |h| saturated_stage(subs, field, h),
                    &mut worst,
                )?;
            }
            let [full, half] = worst.map(|errors| errors.into_iter().fold(0., f64::max));
            println!(
                "SUBS={subs}, {} model fields and AREA, worst relative errors h {full:.4e}, h/2 {half:.4e}",
                MODEL_FIELDS.len()
            );
        }
        Ok(())
    }

    #[test]
    fn current_source_and_stiff_series_resistor_two_step_oracle() -> Result<()> {
        // A low-impedance emitter makes the sub-microohm drop measurable.
        // Both perturbations stay on the Vp - Vn - R I branch.
        let variant = |key: &str, change: f64| {
            let p = |name, v| if key == name { v + change } else { v };
            format!(
                ".options reltol=1e-10 abstol=1e-16 vntol=1e-12
Vin in 0 0.71 ac 1
Vcc vcc 0 2.5
Rin in b 1
Rc vcc out 2
Rlead out mid 0.1
Ibias b out dc {}
Qn mid b e 0 n
Rlink e x {}
Re x 0 0.035
.model n npn(is=1e-12 bf=40 vaf=8 ikf=1 tf=1.3n cje=1n cjc=1n)
",
                p("ibias.dc", 0.005),
                p("rlink", 6e-7),
            )
        };
        let cfg = config(1);
        let deck = parse_spice_str(&format!("Stiff link\n{}", variant("", 0.)), None)?;
        let (net, _) = assemble(&deck, cfg.output, Some(&cfg))?;
        assert!(net
            .linear
            .iter()
            .any(|e| e.name == "rlink" && matches!(e.law, LinearLaw::SeriesResistor)));
        let r = analyze(&deck, &cfg)?;
        let mut worst = [[0_f64; 12]; 2];
        // Drawing from the base into the output and increasing emitter
        // resistance both reduce collector current and raise Vout.
        for (name, fraction) in [("ibias.dc", 1e-4), ("rlink", 0.25)] {
            let g = r.gradients.iter().find(|g| g.parameter == name).unwrap();
            assert!(
                g.derivative.ic_dc < 0. && g.derivative.vout_dc > 0.,
                "{name}"
            );
            check_two_steps(
                g,
                cfg.frequency_hz,
                fraction,
                |h| variant(name, h),
                &mut worst,
            )?;
        }
        let [full, half] = worst.map(|errors| errors.into_iter().fold(0., f64::max));
        println!("Ibias and Rlink worst relative errors h {full:.4e}, h/2 {half:.4e}");
        Ok(())
    }

    #[test]
    fn unsupported_level_and_depletion_law_fail_closed() -> Result<()> {
        // Mutate after parsing to exercise the adjoint's own model gate.
        for (key, value) in [
            ("level", 2.),
            ("level", 1_f64.next_up()),
            ("dcap", 1.),
            ("dcap", 2_f64.next_down()),
        ] {
            let mut deck = parse_spice_str(&format!("Stage\n{}", stage("", 0.)), None)?;
            deck.mutate_model("n", |card| card.numeric.push((key.into(), value)))?;
            let err = analyze(&deck, &config(1)).unwrap_err();
            assert!(
                err.to_string().contains(&format!("adjoint field n.{key}")),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn multiplied_passives_match_flattened_ac_and_dc_gradients() -> Result<()> {
        let load = |copies: &str, values: [&str; 3]| {
            let [r, c, l] = values;
            stage("", 0.)
                + &format!(
                    "X1 out cell {copies}\n.subckt cell a\nR1 k 0 {r}\nC1 a 0 {c}\nL1 a k {l}\n.ends\n"
                )
        };
        let multiplied = load("m=2", ["2k", "1p", "1u"]);
        let flat = load("", ["1k", "2p", "0.5u"]);
        let one = run(&multiplied, &config(1))?;
        assert_eq!(one.sha256(), run(&multiplied, &config(4))?.sha256());
        assert_eq!(one.sha256(), run(&flat, &config(1))?.sha256());
        for name in ["x1.c1", "x1.l1"] {
            let g = one.gradients.iter().find(|g| g.parameter == name).unwrap();
            assert_ne!(g.derivative.gain, ZERO);
        }
        Ok(())
    }

    #[test]
    fn nonunit_linear_multiplier_fails_closed() {
        let deck = stage("", 0.) + "Ibias bn out 1u m=2\n";
        let err = run(&deck, &config(1)).unwrap_err();
        assert!(
            err.to_string().contains("linear multiplier on ibias"),
            "{err}"
        );
    }

    #[test]
    fn duplicate_charge_entries_sum_in_one_ac_slot() -> Result<()> {
        // Bypass Matrix::add, which normally coalesces repeated stamps.
        let g = Matrix::frozen_pattern(1, |_| &[(0, 1.)]);
        let c = Matrix::frozen_pattern(1, |_| &[(0, 1.), (0, 1.)]);
        let lu = factor_ac(&g, &c, 1. / TAU)?;
        let mut x = [ONE];
        lu.solve(&mut x, &mut [ZERO]);
        assert!((x[0] * Z::new(1., 2.) - ONE).abs() < 1e-14);
        Ok(())
    }

    // Self-biased bandgap. The PNP mirror balances the unequal-area
    // NPN pair. Rd sees ΔVbe, and Rt adds the PTAT drop to Vbe.
    fn bandgap(temp: f64, key: &str, delta: f64) -> String {
        let p = |name, v| if key == name { v + delta } else { v };
        format!(
            ".options reltol=1e-10 abstol=1e-16 vntol=1e-12
.temp {temp}
Vcc vcc 0 {}
Rstart vcc bg 500k
Q1 bg bg tail 0 n 1
Q2 ctrl bg e2 0 n {}
Rd e2 tail {}
Rt tail 0 {}
Q3 ctrl ctrl vcc vcc p
Q4 bg ctrl vcc vcc p
.model n npn(is={} bf={} vaf={} eg={} xtb={})
.model p pnp(is=5e-16 bf={} vaf=80)
.nodeset v(bg)=1.2 v(ctrl)=2.6 v(tail)=0.55 v(e2)=0.61
",
            p("vcc.dc", 3.3),
            p("q2.area", 8.),
            p("rd", 540.),
            p("rt", 2400.),
            p("n.is", 1e-16),
            p("n.bf", 150.),
            p("n.vaf", 100.),
            p("n.eg", 1.11),
            p("n.xtb", 1.4),
            p("p.bf", 90.),
        )
    }

    fn bandgap_point(t: f64, key: &str, delta: f64) -> Result<f64> {
        let mut c = parse_netlist(&bandgap(t, key, delta))?;
        let dc = c.operating_point(None, None, &Backend::Sparse)?;
        Ok(dc[c.node("bg").unwrap().0])
    }

    #[test]
    fn bjt_dtemp_tracks_ambient_but_absolute_temp_holds_the_junction_fixed() -> Result<()> {
        let run = |ambient, local| {
            let deck = parse_spice_str(
                &format!(
                    "Tied BJT
.temp {ambient}
I1 0 b 1m
Q1 b b 0 qm 2 {local}
.model qm npn(is=1f bf=90)"
                ),
                None,
            )?;
            reference(&deck, ("b", "0"))
        };
        let hot = run(52, "")?;
        let offset = run(27, "dtemp=25")?;
        let fixed = run(27, "temp=52 dtemp=10")?;
        assert_ne!(hot.value.dv_bg_dt, 0.);
        assert_eq!(offset.value.v_bg_dc.to_bits(), hot.value.v_bg_dc.to_bits());
        assert_eq!(fixed.value.v_bg_dc.to_bits(), hot.value.v_bg_dc.to_bits());
        assert_eq!(
            offset.value.dv_bg_dt.to_bits(),
            hot.value.dv_bg_dt.to_bits()
        );
        assert_eq!(fixed.value.dv_bg_dt, 0.);
        for (key, (_, expected)) in hot.gradients {
            assert_eq!(
                offset.gradients[&key].1.dv_bg_dt.to_bits(),
                expected.dv_bg_dt.to_bits()
            );
            assert_eq!(fixed.gradients[&key].1.dv_bg_dt, 0.);
        }
        Ok(())
    }

    #[test]
    fn bandgap_temperature_coefficient_and_mixed_partials() -> Result<()> {
        let t = 52.;
        let deck = parse_spice_str(&format!("Bandgap\n{}", bandgap(t, "", 0.)), None)?;
        let r = reference(&deck, ("bg", "0"))?;
        assert_eq!(
            (
                r.solves.operating_points,
                r.solves.dc_forward,
                r.solves.dc_transpose
            ),
            (1, 1, 2)
        );
        assert_eq!(r.solves.ac_forward + r.solves.ac_transpose, 0);
        assert!(relative(r.value.v_bg_dc, bandgap_point(t, "", 0.)?) < 1e-11);
        assert!((1.1..1.3).contains(&r.value.v_bg_dc));
        for fraction in [1., 0.5] {
            let dt = 0.25 * fraction;
            let slope = |key: &str, h| -> Result<f64> {
                Ok((bandgap_point(t + dt, key, h)? - bandgap_point(t - dt, key, h)?) / (2. * dt))
            };
            assert!(relative(r.value.dv_bg_dt, slope("", 0.)?) <= 1e-6);
            let mut worst = 0_f64;
            for key in [
                "q2.area", "rt", "rd", "n.is", "n.bf", "p.bf", "vcc.dc", "n.eg", "n.vaf", "n.xtb",
            ] {
                let (p, g) = r.gradients[key];
                let h = p * 4e-4 * fraction;
                let fd = (bandgap_point(t, key, h)? - bandgap_point(t, key, -h)?) / (2. * h);
                // Differencing two nearly equal slopes amplifies the last
                // bit of four independent OP solves. A wider, fourth-order
                // temperature stencil keeps both parameter steps resolved.
                let thermal = |offset| -> Result<f64> {
                    let diff = |step| -> Result<f64> {
                        Ok(bandgap_point(t + step, key, offset)?
                            - bandgap_point(t - step, key, offset)?)
                    };
                    let step = 4. * dt;
                    Ok((8. * diff(step)? - diff(2. * step)?) / (12. * step))
                };
                let mixed = (thermal(h)? - thermal(-h)?) / (2. * h);
                assert!(relative(g.v_bg_dc, fd) <= 1e-6, "{key} Vbg");
                let err = relative(g.dv_bg_dt, mixed);
                assert!(err <= 1e-6, "{key} dVbg/dT relative error {err:e}");
                worst = worst.max(err);
            }
            println!(
                "Bandgap {:?}, ΔT {dt}, worst mixed relative error {worst:.4e}",
                r.value
            );
        }
        Ok(())
    }

    #[test]
    fn parallel_inductors_and_split_collector_capacitance() -> Result<()> {
        let cfg = config(1);
        let variant = |key: &str, change: f64| {
            let p = |name, v| if name == key { v + change } else { v };
            stage(key, change)
                .replace(
                    "npn(",
                    &format!(
                        "npn(ikf={} ikr=0.003 nkf=0.65 xtf={} itf=0.0005 vtf=1.5 xcjc={} tr=3e-11 ",
                        p("n.ikf", 0.006),
                        p("n.xtf", 0.45),
                        p("n.xcjc", 0.62)
                    ),
                )
                .replace("en 0 n 1.24", "en 0 n 1.24 m=1.3")
                + &format!(".temp 43\nLpar out load {}\n", p("lpar", 3e-6))
        };
        let r = run(&variant("", 0.), &cfg)?;
        for key in [
            "ll", "lpar", "n.ikf", "n.xtf", "n.xcjc", "n.tf", "qp.area", "vin.dc",
        ] {
            let g = r.gradients.iter().find(|g| g.parameter == key).unwrap();
            let step = if key == "vin.dc" { 1e-5 } else { 1e-4 };
            let h = g.nominal * step;
            let lo = oracle(&variant(key, -h), cfg.frequency_hz)?;
            let hi = oracle(&variant(key, h), cfg.frequency_hz)?;
            for i in [0, 1, 2, 3, 6, 9] {
                let fd = (hi[i] - lo[i]) / (2. * h);
                let error = relative(g.derivative.fields()[i], fd);
                assert!(error <= 1e-6, "{key} {} {error:e}", METRICS[i]);
            }
        }
        Ok(())
    }

    #[test]
    fn pnp_collector_and_reversed_output_port() -> Result<()> {
        let deck = stage("", 0.);
        let cfg = Config {
            collector: "qp",
            output: ("0", "out"),
            ..config(1)
        };
        let r = run(&deck, &cfg)?;
        assert!(r.value.ic_dc < 0.);
        let probe = |delta| -> Result<_> {
            let text = stage("p.bf", delta).replace("Qp 0", "Vsense 0 cp 0\nQp cp");
            let mut c = parse_netlist(&text)?;
            let dc = c.operating_point(None, None, &Backend::Sparse)?;
            Ok(dc[c.branch("vsense").unwrap().0])
        };
        assert!(relative(r.value.ic_dc, probe(0.)?) < 1e-10);
        let bf = r.gradients.iter().find(|g| g.parameter == "p.bf").unwrap();
        let h = bf.nominal * 1e-4;
        let fd = (probe(h)? - probe(-h)?) / (2. * h);
        assert!(relative(bf.derivative.ic_dc, fd) < 1e-6);
        let forward = run(
            &deck,
            &Config {
                output: ("out", "0"),
                ..cfg
            },
        )?;
        assert_eq!(r.value.gain, forward.value.gain * -1.);
        assert_eq!(r.value.zout, forward.value.zout);
        assert_eq!(r.value.vout_dc, -forward.value.vout_dc);
        Ok(())
    }

    #[test]
    fn deterministic_workers_and_fail_closed_ports() -> Result<()> {
        let deck = stage("", 0.);
        let cfg = config(1);
        let one = run(&deck, &cfg)?;
        let four = run(&deck, &config(4))?;
        let bits = |v: Response| v.fields().map(f64::to_bits);
        assert_eq!(bits(one.value), bits(four.value));
        assert_eq!(one.solves, four.solves);
        assert_eq!(one.ranking, four.ranking);
        let score = |i: usize| {
            let g = &one.gradients[i];
            (g.nominal * g.derivative.gain_db).abs()
        };
        assert_eq!(one.ranking.len(), one.gradients.len());
        assert!(one.ranking.windows(2).all(|p| score(p[0]) >= score(p[1])));
        assert_eq!(one.gradients.len(), four.gradients.len());
        for (a, b) in one.gradients.iter().zip(&four.gradients) {
            assert_eq!(a.parameter, b.parameter);
            assert_eq!(a.nominal.to_bits(), b.nominal.to_bits());
            assert_eq!(bits(a.derivative), bits(b.derivative));
            assert_eq!(
                a.fixed_bias_gain.re.to_bits(),
                b.fixed_bias_gain.re.to_bits()
            );
            assert_eq!(
                a.fixed_bias_gain.im.to_bits(),
                b.fixed_bias_gain.im.to_bits()
            );
        }
        assert_eq!(one.sha256(), four.sha256());
        println!("1T == 4T SHA-256 {} {:?}", one.sha256(), one.value);

        for bad in [
            Config { workers: 0, ..cfg },
            Config {
                workers: 257,
                ..cfg
            },
            Config {
                frequency_hz: f64::NAN,
                ..cfg
            },
            Config {
                frequency_hz: 0.,
                ..cfg
            },
            Config {
                input: "rbias",
                ..cfg
            },
            Config {
                collector: "missing",
                ..cfg
            },
            Config {
                output: ("out", "out"),
                ..cfg
            },
            Config {
                output: ("unknown", "0"),
                ..cfg
            },
        ] {
            assert!(run(&deck, &bad).is_err(), "{bad:?}");
        }
        let zero = run(
            &(deck.clone() + "Rquiet quiet 0 1000\n"),
            &Config {
                output: ("quiet", "0"),
                ..cfg
            },
        )
        .unwrap_err();
        assert!(zero.to_string().contains("zero transfer"), "{zero}");
        let other = run(&(deck.clone() + "Gx out 0 in 0 1m\n"), &cfg).unwrap_err();
        assert!(
            other.to_string().contains("unsupported BJT adjoint device"),
            "{other}"
        );
        let delay = run(&deck.replace("npn(", "npn(ptf=30 "), &cfg).unwrap_err();
        assert!(delay.to_string().contains("ptf"), "{delay}");
        Ok(())
    }
}
