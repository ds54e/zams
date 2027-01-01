//! Coupled DC and small-signal adjoints for a single-ended MOS1 amplifier.
//!
//! Let F(x,p) = 0, G = F_x and Y = G + jωC. For each unit drive b, solve
//! Yz = b. All four drives share Yᵀh = e_out (ordinary complex transpose).
//! Write r_q = -hᵀY_q z for each terminal voltage or parameter q. The total
//! derivative is r_p - F_pᵀ G⁻ᵀ r_x. This last term moves the bias point.
//!
//! After one operating point, two sparse factorizations serve five complex
//! solves and eleven real solves. A nonempty mismatch budget uses four more
//! real solves for one Hessian-vector product. These counts are independent
//! of the number of parameters. Local stamp work and result storage scale
//! linearly with the device count.

use crate::adjoint::AdjointLu;
use crate::linear::{Backend, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{
    error, parse_spice_str, voltage, BranchPool, Circuit, Complex64 as Z, DeviceEval, EvalPoint,
    LocalStamp, Mos1, MosType, Node, Result, SpiceElement, XfSource, GROUND,
};
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::{LN_10, TAU};

/// Four distinct independent voltage source names and a voltage node.
/// The AC drives replace all deck phasors. Differential uses (+½, -½),
/// common mode uses (+1, +1), and each rail uses +1 in its card polarity.
#[derive(Clone, Copy, Debug)]
pub struct Ports<'a> {
    pub input_pos: &'a str,
    pub input_neg: &'a str,
    pub vdd: &'a str,
    pub vss: &'a str,
    pub output: &'a str,
}

/// Independent one-sigma variations in absolute parameter units.
#[derive(Clone, Copy, Debug)]
pub enum Spread {
    /// Constant standard deviation, including for passive elements.
    Fixed(f64),
    /// A / sqrt(M W L) for one MOS parameter, with A in parameter units
    /// times metres. M is the number of parallel copies.
    Pelgrom(f64),
}

/// Values or absolute derivatives per unit of a real parameter.
/// The four complex gains and dB figures use the requested frequency.
/// The signed offset denominator always uses the zero-frequency gain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Figures {
    pub a_dm: Z,
    pub a_cm: Z,
    pub a_vdd: Z,
    pub a_vss: Z,
    pub av0_db: f64,
    pub cmrr_db: f64,
    pub psrr_pos_db: f64,
    pub psrr_neg_db: f64,
    pub a_dm_dc: f64,
    /// V(out) - Vref, in volts.
    pub output_offset: f64,
    /// Input-referred systematic offset, in volts.
    pub v_os: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Gradient {
    pub name: String,
    pub nominal: f64,
    pub derivative: Figures,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Contribution {
    /// Index into [Report::gradients].
    pub parameter: usize,
    pub sigma_p: f64,
    pub variance: f64,
    /// Fraction of the total variance, in [0, 1].
    pub share: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PelgromBudget {
    /// Input-referred variance in V².
    pub variance: f64,
    /// Input-referred standard deviation in V.
    pub sigma: f64,
    /// Largest variance first, breaking ties in parameter order.
    pub ranking: Vec<Contribution>,
    /// Total dσ/dp, including both sensitivity and area changes, in
    /// [Report::gradients] order.
    pub derivatives: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    pub values: Figures,
    pub gradients: Vec<Gradient>,
    pub budget: Option<PelgromBudget>,
}

struct Drives {
    branches: [usize; 4],
    out: usize,
}

impl Drives {
    fn bind(circuit: &Circuit, ports: Ports<'_>) -> Result<Self> {
        let mut branches = [0; 4];
        let names = [ports.input_pos, ports.input_neg, ports.vdd, ports.vss];
        for (i, name) in names.into_iter().enumerate() {
            if !matches!(circuit.xf_source(name)?, XfSource::Voltage(_)) {
                return Err(error(format!("expected independent voltage source {name}")));
            }
            let row = circuit
                .branch(name)
                .ok_or_else(|| error("missing voltage branch"))?
                .0;
            if branches[..i].contains(&row) {
                return Err(error("amplifier ports must be distinct"));
            }
            branches[i] = row;
        }
        let out = circuit
            .probe_node(ports.output)
            .filter(|&node| node != GROUND)
            .ok_or_else(|| error("unknown or grounded amplifier output"))?
            .0;
        Ok(Self { branches, out })
    }

    fn rhs(&self, n: usize, path: usize) -> Vec<f64> {
        let mut b = vec![0.; n];
        for (i, v) in self.branches.into_iter().zip(
            [
                [0.5, -0.5, 0., 0.],
                [1., 1., 0., 0.],
                [0., 0., 1., 0.],
                [0., 0., 0., 1.],
            ][path],
        ) {
            b[i] = v;
        }
        b
    }
}

// One sparse tape. Coordinates 0..n are DC unknowns, n..n+P parameters.
// A terminal alias accumulates into the same coordinate, even within a MOS.
struct Entry {
    q: usize,
    row: usize,
    col: usize,
    g: f64,
    c: f64,
}

struct Flow {
    p: usize,
    row: usize,
    df: f64,
}

struct Resistor {
    pins: [Node; 2],
    p: usize,
    r: f64,
    scale: f64,
    series: bool,
}

#[derive(Default)]
struct Tape {
    parameters: Vec<(String, f64)>,
    entries: Vec<Entry>,
    flow: Vec<Flow>,
    resistors: Vec<Resistor>,
    // Index of the W parameter for each consecutive W, L, VTO, KP, lambda group.
    transistors: Vec<(usize, Mos1)>,
}

fn polarity(m: &Mos1) -> f64 {
    match m.kind {
        MosType::Nmos => 1.,
        MosType::Pmos => -1.,
    }
}

impl Tape {
    fn mos(&mut self, name: &str, m: &Mos1, x: &[f64]) -> Result<()> {
        let local = m.terminals.map(|node| voltage(x, node));
        m.check_ac_bias(&local)?;
        let n = x.len();
        let base = self.parameters.len();
        self.transistors.push((base, m.clone()));
        let mut stamp = LocalStamp::default();
        for (i, node) in m.terminals.into_iter().enumerate() {
            if node != GROUND {
                if !m.ac_jacobian_partial(&local, i, &mut stamp) {
                    return Err(error("missing MOS1 bias derivative"));
                }
                self.record(node.0, n, m.terminals, &stamp)?;
            }
        }
        for (axis, nominal, model) in m.geometry_partials() {
            let at = EvalPoint {
                x: &local,
                time: 0.,
                init_lim: false,
                enable_lim: false,
                tran: false,
            };
            model.evaluate(&at, &mut stamp);
            self.record(n + self.parameters.len(), n, m.terminals, &stamp)?;
            self.parameters.push((format!("{name}.{axis}"), nominal));
        }
        for (axis, nominal) in [
            ("vto", polarity(m) * m.vth),
            ("kp", m.kp),
            ("lambda", m.lambda),
        ] {
            m.process_stamp(
                &local,
                if axis == "vto" { "vth0" } else { axis },
                &mut stamp,
            );
            self.record(n + self.parameters.len(), n, m.terminals, &stamp)?;
            self.parameters.push((format!("{name}.{axis}"), nominal));
        }
        Ok(())
    }

    fn record(&mut self, q: usize, n: usize, pins: [Node; 4], s: &LocalStamp) -> Result<()> {
        s.validate(4, false)?;
        for (i, row) in pins.into_iter().enumerate() {
            if row == GROUND {
                continue;
            }
            if q >= n && s.f[i] != 0. {
                self.flow.push(Flow {
                    p: q - n,
                    row: row.0,
                    df: s.f[i],
                });
            }
            for (j, col) in pins.into_iter().enumerate() {
                let k = 4 * i + j;
                let (g, c) = (s.jf[k], s.jq[k]);
                if col != GROUND && (g != 0. || c != 0.) {
                    self.entries.push(Entry {
                        q,
                        row: row.0,
                        col: col.0,
                        g,
                        c,
                    });
                }
            }
        }
        Ok(())
    }

    fn passive(
        &mut self,
        circuit: &Circuit,
        e: &SpiceElement,
        x: &[f64],
        axis: Option<(f64, f64)>,
    ) -> Result<()> {
        let name = &e.name;
        let ([a, b], [literal]) = (e.nodes.as_slice(), e.args.as_slice()) else {
            return Err(error(format!("expected scalar passive {name}")));
        };
        let node = |name| {
            circuit
                .node(name)
                .ok_or_else(|| error("unknown passive terminal"))
        };
        let mut pins = [node(a)?, node(b)?];
        let value = crate::expr::stamp_number(literal)?;
        if pins[0] == pins[1] || !value.is_finite() || value <= 0. {
            return Err(error(format!("invalid amplifier passive {name}")));
        }
        let p = self.parameters.len();
        let (nominal, scale) = axis.unwrap_or((value, 1.));
        self.parameters.push((name.clone(), nominal));
        let resistor = e.kind == 'r';
        let (g, c) = if resistor {
            // A stiff link has its own KVL row Vp - Vn - R I = 0.
            // Differentiate the branch coefficient in that formulation.
            let (_, branch) = circuit.spice_resistor_probe(pins[0], pins[1], value);
            if let Some(row) = branch {
                pins = [row, GROUND];
            }
            let series = branch.is_some();
            self.resistors.push(Resistor {
                pins,
                p,
                r: value,
                scale,
                series,
            });
            (
                if series {
                    -scale
                } else {
                    -scale / value / value
                },
                0.,
            )
        } else {
            (0., scale)
        };
        let dv = voltage(x, pins[0]) - voltage(x, pins[1]);
        for (i, row) in pins.into_iter().enumerate() {
            if row == GROUND {
                continue;
            }
            if resistor {
                self.flow.push(Flow {
                    p,
                    row: row.0,
                    df: if i == 0 { g * dv } else { -g * dv },
                });
            }
            for (j, col) in pins.into_iter().enumerate() {
                if col != GROUND {
                    let sign = if i == j { 1. } else { -1. };
                    self.entries.push(Entry {
                        q: x.len() + p,
                        row: row.0,
                        col: col.0,
                        g: sign * g,
                        c: sign * c,
                    });
                }
            }
        }
        Ok(())
    }
}

/// Build the same four-terminal small-signal model used by [analyze]
/// for an independent frequency sweep of the amplifier.
pub fn ac_circuit(netlist: &str) -> Result<Circuit> {
    Ok(amplifier(netlist)?.1)
}

fn amplifier(netlist: &str) -> Result<(crate::SpiceDeck, Circuit)> {
    // The safe built-in reader assembles the actual circuit. Retain the
    // flattened card names and scalar values for passive parameter labels.
    let mut deck = parse_spice_str(&format!("* amplifier\n{netlist}"), None)?;
    if let Some((name, ..)) = deck.first_duplicate_element() {
        return Err(error(format!("duplicate amplifier element {name}")));
    }
    if let Some(e) = deck
        .elements()
        .iter()
        .find(|e| !matches!(e.kind, 'm' | 'r' | 'c' | 'v' | 'i'))
    {
        return Err(error(format!("unsupported amplifier device {}", e.name)));
    }
    // The amplifier tape differentiates four terminal rows. For AC the
    // intrinsic XQC Meyer partition is the elimination of the transient
    // gate's three rate equations, with the same bias and geometry partials.
    for model in deck.models.values_mut() {
        if matches!(model.model_type.as_str(), "nmos" | "pmos")
            && model.is_mos1()
            && model.numeric.iter().any(|(key, _)| key == "tox")
        {
            // Preserve validation of any explicit out-of-range XQC.
            match model.numeric.iter_mut().rev().find(|(k, _)| k == "xqc") {
                Some((_, value)) if *value == 0.4 => *value = 1.,
                Some(_) => (),
                None => model.numeric.push(("xqc".into(), 1.)),
            }
        }
    }
    let circuit = deck.builtin_builder()?.build()?;
    Ok((deck, circuit))
}

fn prepare(netlist: &str, ports: Ports<'_>) -> Result<(Circuit, Drives, Vec<f64>, Tape)> {
    let (deck, mut circuit) = amplifier(netlist)?;
    let drives = Drives::bind(&circuit, ports)?;
    let active = circuit.passive_linear_decomposition().active;
    let count = deck.elements().iter().filter(|e| e.kind == 'm').count();
    if active.devices != count || active.shorts != 0 || active.osdi_instances != 0 {
        return Err(error("unsupported amplifier device or auxiliary MOS stamp"));
    }
    let x = circuit.operating_point(None, None, &Backend::Sparse)?;
    let mut tape = Tape::default();
    let mut models = circuit.mos_models();
    // Keep parameter columns in declaration order. The circuit exposes
    // device names and their models together in qualified path order.
    let mut intrinsic = BTreeMap::new();
    for (name, gate) in circuit.transient_mos1_instances() {
        let Some(m) = models.next().filter(|_| !gate) else {
            return Err(error("missing intrinsic MOS1 instance or model"));
        };
        intrinsic.insert(name, m);
    }
    for e in deck.elements() {
        match e.kind {
            'm' => {
                let m = intrinsic
                    .remove(e.name.as_str())
                    .ok_or_else(|| error("missing intrinsic MOS1 instance or model"))?;
                tape.mos(&e.name, m, &x)?;
            }
            'r' | 'c' => tape.passive(&circuit, e, &x, deck.sensitivity_axis(e)?)?,
            _ => (),
        }
    }

    if !intrinsic.is_empty() || models.count() != 0 {
        return Err(error("unbound MOS1 instance or model"));
    }
    Ok((circuit, drives, x, tape))
}

/// Compute all figures and parameter columns for an untitled built-in SPICE
/// netlist (the same convention as [crate::parse_netlist]). Supported elements are
/// independent V/I sources, scalar R/C cards and intrinsic level-one MOSFETs.
/// Reported MOS parameters are per instance at operating temperature, with
/// physical W and effective L in metres and signed SPICE VTO. Junction areas
/// are fixed. Shared model sensitivities can be summed across instances.
///
/// Mismatch keys are case-insensitive flattened names such as `m1.vto`,
/// `m2.kp` or `rload`. An empty list skips the budget. A nonempty budget
/// requires positive total variance for a differentiable standard deviation.
/// Workers share the same factors and own independent drive solutions.
pub fn analyze(
    netlist: &str,
    ports: Ports<'_>,
    frequency_hz: f64,
    reference_v: f64,
    mismatch: &[(&str, Spread)],
    workers: usize,
) -> Result<Report> {
    let omega = TAU * frequency_hz;
    if !omega.is_finite() || frequency_hz < 0. || !reference_v.is_finite() || workers == 0 {
        return Err(error(
            "invalid amplifier frequency, reference or worker count",
        ));
    }
    let (circuit, drives, x, tape) = prepare(netlist, ports)?;
    // For the accepted devices AC and DC have identical unlimited G.
    let (g, c) = circuit.ac_jacobians(0., &x)?;
    let dc = AdjointLu::factor(&g)?;
    let offset = Offset::solve(&tape, &dc, &drives, &x, reference_v)?;
    let ac = transfers(&tape, &dc, &drives, &g, &c, omega, workers)?;
    let budget = if mismatch.is_empty() {
        None
    } else {
        Some(offset.budget(&tape, &dc, &x, mismatch)?)
    };
    let gains = std::array::from_fn(|i| ac[i].value);
    let db = gains.map(|z| 20. * z.abs().log10());
    let values = Figures::new(gains, db, offset.gain, offset.output, offset.input)?;
    let mut gradients = Vec::with_capacity(tape.parameters.len());
    for (p, (name, nominal)) in tape.parameters.into_iter().enumerate() {
        let dz = std::array::from_fn(|i| ac[i].derivatives[p]);
        let db = std::array::from_fn(|i| (20. / LN_10) * (dz[i] / gains[i]).re);
        gradients.push(Gradient {
            name,
            nominal,
            derivative: Figures::new(dz, db, offset.da[p], offset.dy[p], offset.dv[p])?,
        });
    }
    Ok(Report {
        values,
        gradients,
        budget,
    })
}

impl Figures {
    fn new(
        gains: [Z; 4],
        db: [f64; 4],
        a_dm_dc: f64,
        output_offset: f64,
        v_os: f64,
    ) -> Result<Self> {
        let [a_dm, a_cm, a_vdd, a_vss] = gains;
        let av0_db = db[0];
        let cmrr_db = av0_db - db[1];
        let psrr_pos_db = av0_db - db[2];
        let psrr_neg_db = av0_db - db[3];
        if !gains.iter().all(|z| z.is_finite())
            || ![
                av0_db,
                cmrr_db,
                psrr_pos_db,
                psrr_neg_db,
                a_dm_dc,
                output_offset,
                v_os,
            ]
            .iter()
            .all(|v| v.is_finite())
        {
            return Err(error("non-finite amplifier figure or gradient"));
        }
        Ok(Self {
            a_dm,
            a_cm,
            a_vdd,
            a_vss,
            av0_db,
            cmrr_db,
            psrr_pos_db,
            psrr_neg_db,
            a_dm_dc,
            output_offset,
            v_os,
        })
    }
}

struct Transfer {
    value: Z,
    derivatives: Vec<Z>,
}

fn transfers(
    tape: &Tape,
    dc: &AdjointLu,
    drives: &Drives,
    g: &Matrix,
    c: &Matrix,
    omega: f64,
    workers: usize,
) -> Result<Vec<Transfer>> {
    // Merge the sorted rows, requiring every charge slot to be reserved
    // in the flow pattern, even where the conductance itself is zero.
    let map = CscPattern::from_matrix(g)?;
    let n = g.dim();
    if c.dim() != n {
        return Err(error("amplifier Jacobian dimension mismatch"));
    }
    let mut y = vec![Z::default(); g.nnz()];
    let mut slots = map.csr_to_csc.into_iter();
    for i in 0..n {
        let mut charge = c.row(i).iter().peekable();
        for (&(j, conductance), slot) in g.row(i).iter().zip(&mut slots) {
            let cap = charge.next_if(|e| e.0 == j).map_or(0., |e| e.1);
            y[slot] = Z::new(conductance, omega * cap);
        }
        if let Some(&(j, _)) = charge.next() {
            return Err(error(format!(
                "amplifier charge slot ({i}, {j}) outside flow pattern"
            )));
        }
    }
    let mut lu = ComplexGpLu::analyze(&map.pattern)?;
    lu.factor_frequency(&y)?;
    let mut h = vec![Z::default(); n];
    h[drives.out] = Z::new(1., 0.);
    lu.solve_transpose(&mut h, &mut vec![Z::default(); n]);
    if !h.iter().all(|z| z.is_finite()) {
        return Err(error("non-finite amplifier AC adjoint"));
    }
    BranchPool::map_sweep(
        4,
        workers,
        || Ok((vec![Z::default(); n], Vec::new(), vec![0.; n], vec![0.; n])),
        |(work, dc_work, re, im), path| {
            let mut z: Vec<_> = drives
                .rhs(n, path)
                .into_iter()
                .map(|b| Z::new(b, 0.))
                .collect();
            lu.solve(&mut z, work);
            let value = z[drives.out];
            // The adjoint gives the two single-input gains directly.
            // Reject unresolved cancellation at the rounding scale of
            // those gains, even if the combined solve left a small residue.
            let [p, n_input, _, _] = drives.branches;
            let cancellation =
                path < 2 && value.abs() <= 8. * f64::EPSILON * h[p].abs().max(h[n_input].abs());
            if !z.iter().all(|v| v.is_finite()) || value == Z::default() || cancellation {
                let name = ["differential", "common-mode", "VDD", "VSS"][path];
                return Err(error(format!("zero or non-finite {name} transfer")));
            }
            let mut r = vec![Z::default(); n + tape.parameters.len()];
            for e in &tape.entries {
                r[e.q] -= h[e.row] * Z::new(e.g, omega * e.c) * z[e.col];
            }
            let mut derivatives = r.split_off(n);
            for (i, v) in r.iter().enumerate() {
                re[i] = v.re;
                im[i] = v.im;
            }
            dc.solve_transpose(re, dc_work)?;
            dc.solve_transpose(im, dc_work)?;
            for f in &tape.flow {
                derivatives[f.p] -= Z::new(re[f.row], im[f.row]) * f.df;
            }
            Ok(Transfer { value, derivatives })
        },
    )
}

// At DC u = G⁻¹ b_dm, k = G⁻ᵀ e_out, a = u_out. The second DC dual
// m = G⁻ᵀ a_x accounts for the dependence of G itself on the DC solution.
struct Offset {
    out: usize,
    u: Vec<f64>,
    k: Vec<f64>,
    m: Vec<f64>,
    gain: f64,
    output: f64,
    input: f64,
    da: Vec<f64>,
    dy: Vec<f64>,
    dv: Vec<f64>,
}

impl Offset {
    fn solve(
        tape: &Tape,
        dc: &AdjointLu,
        drives: &Drives,
        x: &[f64],
        reference_v: f64,
    ) -> Result<Self> {
        let n = x.len();
        let out = drives.out;
        let mut work = Vec::new();
        let mut k = vec![0.; n];
        k[out] = 1.;
        let mut u = drives.rhs(n, 0);
        dc.solve(&mut u, &mut work)?;
        dc.solve_transpose(&mut k, &mut work)?;
        let gain = u[out];
        let [pos, neg, ..] = drives.branches;
        if gain.abs() <= 8. * f64::EPSILON * k[pos].abs().max(k[neg].abs()) {
            return Err(error("zero DC differential gain for input-referred offset"));
        }
        let output = x[out] - reference_v;
        let input = output / gain;
        let mut partial = vec![0.; n + tape.parameters.len()];
        for e in &tape.entries {
            partial[e.q] -= k[e.row] * e.g * u[e.col];
        }
        let mut da = partial.split_off(n);
        let mut m = partial;
        dc.solve_transpose(&mut m, &mut work)?;
        let mut dy = vec![0.; da.len()];
        for f in &tape.flow {
            dy[f.p] -= k[f.row] * f.df;
            da[f.p] -= m[f.row] * f.df;
        }
        let dv = dy
            .iter()
            .zip(&da)
            .map(|(dy, da)| (dy - input * da) / gain)
            .collect();
        Ok(Self {
            out,
            u,
            k,
            m,
            gain,
            output,
            input,
            da,
            dy,
            dv,
        })
    }
}

// Differentiate the DC adjoints in one direction t. We need the change
// of each F_q and of G_q u. For the latter, hold u fixed and take the
// mixed t,s derivative of F_q(x + t x' + s u, p + t p'). In particular,
// this includes third derivatives of the channel current, without ever
// assembling a global Hessian or third-order tensor.
#[derive(Clone, Copy, Default)]
struct Mixed {
    v: f64,
    t: f64,
    s: f64,
    ts: f64,
}

impl Mixed {
    fn constant(v: f64) -> Self {
        Self {
            v,
            ..Self::default()
        }
    }

    fn map(self, v: f64, first: f64, second: f64) -> Self {
        Self {
            v,
            t: first * self.t,
            s: first * self.s,
            ts: first * self.ts + second * self.t * self.s,
        }
    }

    fn scale(self, a: f64) -> Self {
        self.map(self.v * a, a, 0.)
    }

    fn inv(self) -> Self {
        let v = 1. / self.v;
        self.map(v, -v * v, 2. * v * v * v)
    }

    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        self.map(v, 0.5 / v, -0.25 / (v * self.v))
    }
}

impl std::ops::Add for Mixed {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            v: self.v + b.v,
            t: self.t + b.t,
            s: self.s + b.s,
            ts: self.ts + b.ts,
        }
    }
}

impl std::ops::Sub for Mixed {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + b.scale(-1.)
    }
}

#[allow(clippy::suspicious_arithmetic_impl)] // Mixed product rule.
impl std::ops::Mul for Mixed {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            v: self.v * b.v,
            t: self.t * b.v + self.v * b.t,
            s: self.s * b.v + self.v * b.s,
            ts: self.ts * b.v + self.t * b.s + self.s * b.t + self.v * b.ts,
        }
    }
}

struct Change {
    row: usize,
    q: usize,
    df: f64,
    dgu: f64,
}

struct Direction<'a> {
    x: &'a [f64],
    u: &'a [f64],
    tangent: &'a [f64],
    flow: HashMap<(usize, usize), f64>,
    changes: Vec<Change>,
}

impl Direction<'_> {
    fn node(&self, n: Node) -> Mixed {
        Mixed {
            v: voltage(self.x, n),
            t: voltage(self.tangent, n),
            s: voltage(self.u, n),
            ts: 0.,
        }
    }

    fn param(&self, p: usize, v: f64) -> Mixed {
        Mixed {
            v,
            t: self.tangent[self.x.len() + p],
            ..Mixed::default()
        }
    }

    fn pair(&mut self, pins: [Node; 2], q: usize, d: Mixed) {
        if q == GROUND.0 {
            return;
        }
        for (row, sign) in pins.into_iter().zip([1., -1.]) {
            if row != GROUND {
                if q >= self.x.len() && d.v != 0. {
                    *self.flow.entry((q - self.x.len(), row.0)).or_default() += sign * d.v;
                }
                self.changes.push(Change {
                    row: row.0,
                    q,
                    df: sign * d.t,
                    dgu: sign * d.ts,
                });
            }
        }
    }

    fn resistor(&mut self, r: &Resistor) {
        let [a, b] = r.pins;
        let mut resistance = self.param(r.p, r.r);
        resistance.t *= r.scale;
        if r.series {
            self.pair(r.pins, a.0, resistance.scale(-1.));
            self.pair(r.pins, self.x.len() + r.p, self.node(a).scale(-r.scale));
            return;
        }
        let g = resistance.inv();
        self.pair(r.pins, a.0, g);
        self.pair(r.pins, b.0, g.scale(-1.));
        self.pair(
            r.pins,
            self.x.len() + r.p,
            ((self.node(b) - self.node(a)) * g * g).scale(r.scale),
        );
    }

    fn mos(&mut self, base: usize, m: &Mos1) {
        let local = m.terminals.map(|node| voltage(self.x, node));
        let (d, _, bias, vds) = m.op_bias(&local);
        let sign = polarity(m);
        if bias > 0. {
            let [drain, gate, source, bulk] = [d, 1, 2 - d, 3].map(|i| m.terminals[i]);
            let [vd, vg, vs, vb] = [drain, gate, source, bulk].map(|n| self.node(n));
            let ds = (vd - vs).scale(sign);
            let bs = (vb - vs).scale(sign);
            let root = Mixed::constant(m.phi.sqrt());
            // Match MOS1's threshold rounding before subtracting near cutoff.
            // Forward bias continues sqrt(phi - Vbs) along its tangent.
            let (body, slope) = if bs.v <= 0. {
                let body = (Mixed::constant(m.phi) - bs).sqrt();
                (body, body.inv().scale(0.5 * m.gamma))
            } else {
                let body = (root.v - 0.5 * bs.v / root.v).max(0.);
                let slope = if body > 0. { 0.5 / root.v } else { 0. };
                (bs.map(body, -slope, 0.), Mixed::constant(m.gamma * slope))
            };
            let w = self.param(base, m.w);
            let il = self.param(base + 1, m.l).inv();
            let vto = self.param(base + 2, sign * m.vth);
            let kp = self.param(base + 3, m.kp);
            let lambda = self.param(base + 4, m.lambda);
            let threshold = vto.scale(sign) + (body - root).scale(m.gamma);
            let over = (vg - vs).scale(sign) - threshold;
            let drop = if bias < vds { over } else { ds };
            let shape = drop * (over - drop.scale(0.5));
            let modulation = Mixed::constant(1.) + lambda * ds;
            let unit = (w * il).scale(m.multiplier);
            let beta = unit * kp;
            let gm = beta * drop * modulation;
            let gds = beta * ((over - drop) * modulation + shape * lambda);
            let gmb = gm * slope;
            let pins = [drain, source];
            self.pair(pins, drain.0, gds);
            self.pair(pins, gate.0, gm);
            self.pair(pins, source.0, (gds + gm + gmb).scale(-1.));
            self.pair(pins, bulk.0, gmb);
            let current = (beta * shape * modulation).scale(sign);
            for (i, partial) in [
                current * w.inv(),
                (current * il).scale(-1.),
                gm.scale(-1.),
                (unit * shape * modulation).scale(sign),
                (beta * shape * ds).scale(sign),
            ]
            .into_iter()
            .enumerate()
            {
                self.pair(pins, self.x.len() + base + i, partial);
            }
        }
        // Physical drain and source junctions retain their original
        // orientations in inverse operation. Gmin has no curvature.
        m.dc_junctions(&mut |a, b, isat, vt| {
            if isat == 0. || a == b {
                return;
            }
            let v = self.node(a) - self.node(b);
            let [_, g, dg, ddg] = Mos1::junction(v.v, isat, vt);
            let gradient = v.map(g, dg, ddg).scale(m.multiplier);
            self.pair([a, b], a.0, gradient);
            self.pair([a, b], b.0, gradient.scale(-1.));
        });
    }

    // Mixed.v must reproduce the device evaluator's F_p before its
    // higher derivatives can be trusted. Allow only product roundoff.
    // Match by row since inverse operation swaps drain and source.
    fn checked_changes(mut self, tape: &Tape) -> Result<Vec<Change>> {
        for f in &tape.flow {
            let value = self.flow.remove(&(f.p, f.row)).unwrap_or_default();
            if !value.is_finite()
                || !f.df.is_finite()
                || (value - f.df).abs() > 64. * f64::EPSILON * f.df.abs()
            {
                return Err(error(format!(
                    "inconsistent first-order stamp for {} at row {}",
                    tape.parameters[f.p].0, f.row
                )));
            }
        }
        if !self.flow.is_empty() {
            return Err(error("unexpected first-order stamp in offset Hessian"));
        }
        Ok(self.changes)
    }
}

impl Offset {
    // Hessian of V_os times v. Differentiate G u = b, Gᵀ k = e,
    // Gᵀ m = a_x and both total parameter gradients in that order.
    fn hessian_product(
        &self,
        tape: &Tape,
        lu: &AdjointLu,
        x: &[f64],
        v: &[f64],
    ) -> Result<Vec<f64>> {
        let n = x.len();
        let mut work = Vec::new();
        let mut tangent = vec![0.; n];
        for f in &tape.flow {
            tangent[f.row] -= f.df * v[f.p];
        }
        lu.solve(&mut tangent, &mut work)?;
        tangent.extend_from_slice(v);
        let mut direction = Direction {
            x,
            u: &self.u,
            tangent: &tangent,
            flow: HashMap::with_capacity(tape.flow.len()),
            changes: Vec::new(),
        };
        for r in &tape.resistors {
            direction.resistor(r);
        }
        for (p, model) in &tape.transistors {
            direction.mos(*p, model);
        }

        let changes = direction.checked_changes(tape)?;
        let mut du = vec![0.; n];
        let mut dk = vec![0.; n];
        // Last P entries will already include -mᵀ D(F_p).
        let mut dpartial = vec![0.; n + v.len()];
        let mut ddy = vec![0.; v.len()];
        for d in changes {
            dpartial[d.q] -= self.k[d.row] * d.dgu + self.m[d.row] * d.df;
            if d.q < n {
                du[d.row] -= d.df * self.u[d.q];
                dk[d.q] -= d.df * self.k[d.row];
            } else {
                ddy[d.q - n] -= self.k[d.row] * d.df;
            }
        }
        lu.solve(&mut du, &mut work)?;
        lu.solve_transpose(&mut dk, &mut work)?;
        for e in &tape.entries {
            dpartial[e.q] -= e.g * (dk[e.row] * self.u[e.col] + self.k[e.row] * du[e.col]);
        }
        let mut dda = dpartial.split_off(n);
        let mut dm = dpartial;
        lu.solve_transpose(&mut dm, &mut work)?;
        for f in &tape.flow {
            ddy[f.p] -= dk[f.row] * f.df;
            dda[f.p] -= dm[f.row] * f.df;
        }
        let da = du[self.out];
        let dv = (tangent[self.out] - self.input * da) / self.gain;
        Ok((0..v.len())
            .map(|p| (ddy[p] - dv * self.da[p] - self.input * dda[p] - self.dv[p] * da) / self.gain)
            .collect())
    }

    fn budget(
        &self,
        tape: &Tape,
        lu: &AdjointLu,
        x: &[f64],
        mismatch: &[(&str, Spread)],
    ) -> Result<PelgromBudget> {
        let mut indices = BTreeMap::new();
        for (i, (name, _)) in tape.parameters.iter().enumerate() {
            if indices.insert(name.to_ascii_lowercase(), i).is_some() {
                return Err(error(format!("ambiguous parameter {name}")));
            }
        }
        let mut area = vec![None; self.dv.len()];
        for (i, m) in &tape.transistors {
            area[*i..*i + 5].fill(Some((*i, m.w * m.l * m.multiplier)));
        }
        // Accumulate in the fixed tape order even for unordered user inputs.
        let mut spreads = vec![None; self.dv.len()];
        for &(name, spread) in mismatch {
            let &p = indices
                .get(&name.to_ascii_lowercase())
                .ok_or_else(|| error(format!("unknown mismatch parameter {name}")))?;
            if spreads[p].replace(spread).is_some() {
                return Err(error(format!("duplicate mismatch parameter {name}")));
            }
        }
        let mut ranking = Vec::new();
        let mut variance = 0.;
        let mut direction = vec![0.; self.dv.len()];
        let mut sizing = vec![0.; self.dv.len()];
        for (p, spread) in spreads.into_iter().enumerate() {
            let Some(spread) = spread else { continue };
            let (sigma_p, owner) = match spread {
                Spread::Fixed(sigma) => (sigma, None),
                Spread::Pelgrom(a) => {
                    let (i, wl) =
                        area[p].ok_or_else(|| error("Pelgrom area requires MOS parameter"))?;
                    if !wl.is_finite() || wl <= 0. {
                        return Err(error("invalid Pelgrom area"));
                    }
                    (a / wl.sqrt(), Some(i))
                }
            };
            if !sigma_p.is_finite() || sigma_p < 0. {
                return Err(error("invalid mismatch standard deviation"));
            }
            let sensitivity = self.dv[p] * sigma_p;
            let term = sensitivity * sensitivity;
            variance += term;
            direction[p] = sensitivity;
            if let Some(i) = owner {
                for j in [i, i + 1] {
                    sizing[j] -= 0.5 * term / tape.parameters[j].1;
                }
            }
            ranking.push(Contribution {
                parameter: p,
                sigma_p,
                variance: term,
                share: 0.,
            });
        }
        if !variance.is_finite() || variance <= 0. {
            return Err(error("non-finite or zero input offset variance"));
        }
        let sigma = variance.sqrt();
        for item in &mut ranking {
            item.share = item.variance / variance;
            let v = &mut direction[item.parameter];
            *v = (*v / sigma) * item.sigma_p;
        }
        ranking.sort_by(|a, b| {
            b.variance
                .total_cmp(&a.variance)
                .then(a.parameter.cmp(&b.parameter))
        });

        // ∇σ = H(V_os) (diag(σ_p²) ∇V_os / σ) + explicit area term.
        let mut derivatives = self.hessian_product(tape, lu, x, &direction)?;
        for (d, explicit) in derivatives.iter_mut().zip(sizing) {
            *d += explicit / sigma;
            if !d.is_finite() {
                return Err(error("non-finite offset sigma sensitivity"));
            }
        }
        Ok(PelgromBudget {
            variance,
            sigma,
            ranking,
            derivatives,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write;

    const PORTS: Ports<'static> = Ports {
        input_pos: "Vp",
        input_neg: "Vn",
        vdd: "Vdd",
        vss: "Vss",
        output: "out",
    };
    const REFERENCE: f64 = 0.1;
    const HZ: f64 = 8e6;
    const MISMATCH: &[(&str, Spread)] = &[
        ("m1.vto", Spread::Pelgrom(3.2e-9)),
        ("m2.vto", Spread::Pelgrom(3.2e-9)),
        ("m3.vto", Spread::Pelgrom(4.1e-9)),
        ("m4.kp", Spread::Pelgrom(1.3e-12)),
        ("m5.w", Spread::Fixed(0.06e-6)),
        ("m6.lambda", Spread::Fixed(0.004)),
        ("m7.l", Spread::Fixed(3e-9)),
        ("rb", Spread::Fixed(1200.)),
    ];

    // Separate process cards make every flattened parameter perturbable
    // without disturbing a sibling that nominally shares the process.
    const MOS: [(&str, [f64; 5]); 7] = [
        (
            "mirror ip tail ss",
            [14.2e-6, 1.02e-6, 0.431, 125e-6, 0.087],
        ),
        ("mid in tail ss", [13.7e-6, 1.01e-6, 0.428, 123e-6, 0.091]),
        ("mirror mirror dd dd", [30.5e-6, 1e-6, -0.452, 60e-6, 0.115]),
        ("mid mirror dd dd", [32e-6, 1.01e-6, -0.447, 62e-6, 0.105]),
        ("tail bias ss ss", [16e-6, 1e-6, 0.437, 122e-6, 0.083]),
        ("out mid dd dd", [130e-6, 1e-6, -0.45, 61e-6, 0.095]),
        ("out bias ss ss", [19e-6, 1e-6, 0.44, 119e-6, 0.089]),
    ];
    const PASSIVES: [(&str, &str, f64); 6] = [
        ("rb", "miller 0", 187.3e3),
        ("rl", "out ss", 28e3),
        ("rc", "mid miller", 2.7e3),
        ("cc", "miller out", 1.6e-12),
        ("cf", "tail out", 150e-15),
        ("cl", "out ss", 2.3e-12),
    ];

    fn deck(change: &str, delta: f64) -> String {
        let mut text = String::from(
            "Vdd dd 0 1.5\nVss ss 0 -1.2\nVp ip 0 0 ac 2 37\nVn in 0 0\nVbias bias 0 -0.49\n",
        );
        for (i, (pins, mut values)) in MOS.into_iter().enumerate() {
            let id = i + 1;
            for (p, key) in values.iter_mut().zip(["w", "l", "vto", "kp", "lambda"]) {
                if change == format!("m{id}.{key}") {
                    *p += delta;
                }
            }
            let [w, l, vto, kp, lambda] = values;
            let kind = if vto < 0. { "pmos" } else { "nmos" };
            writeln!(text, "M{id} {pins} dev{id} w={w:e} l={l:e}").unwrap();
            writeln!(text, ".model dev{id} {kind}(level=1 vto={vto:e} kp={kp:e} lambda={lambda:e} gamma=0.16 cox=0.002 cgdo=0.3n cgso=0.3n cgbo=0.1n)").unwrap();
        }
        for (name, pins, mut v) in PASSIVES {
            if change == name {
                v += delta;
            }
            writeln!(text, "{name} {pins} {v:e}").unwrap();
        }
        text
    }

    fn metrics(v: &Figures) -> [f64; 15] {
        [
            v.av0_db,
            v.cmrr_db,
            v.psrr_pos_db,
            v.psrr_neg_db,
            v.v_os,
            v.a_dm_dc,
            v.output_offset,
            v.a_dm.re,
            v.a_dm.im,
            v.a_cm.re,
            v.a_cm.im,
            v.a_vdd.re,
            v.a_vdd.im,
            v.a_vss.re,
            v.a_vss.im,
        ]
    }

    // Independent ordinary AC solves, with a fresh OP for each perturbed
    // deck. Drive the two inputs together to resolve small common-mode
    // gains without subtracting two large single-ended measurements.
    fn oracle(text: &str, hz: f64) -> Result<Figures> {
        let inputs = |vp: &str, vn: &str| {
            crate::parse_netlist(&text.replace("ac 2 37", vp).replace("Vn in 0 0", vn))
        };
        let mut c = inputs("ac 0.5", "Vn in 0 0 ac 0.5 180")?;
        let cm = inputs("ac 1", "Vn in 0 0 ac 1")?;
        let out = c.node("out").unwrap().0;
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        let measure = |c: &Circuit, source| {
            c.map_ac_frequencies_ref(&[0., hz], source, 1, &Backend::Sparse, |point| point.x[out])
        };
        let dm = measure(&c, None)?;
        let a_dm = dm[1];
        let a_cm = measure(&cm, None)?[1];
        let a_vdd = measure(&c, Some("vdd"))?[1];
        let a_vss = measure(&c, Some("vss"))?[1];
        let a = a_dm.abs();
        Ok(Figures {
            a_dm,
            a_cm,
            a_vdd,
            a_vss,
            av0_db: 20. * a.log10(),
            cmrr_db: 20. * (a / a_cm.abs()).log10(),
            psrr_pos_db: 20. * (a / a_vdd.abs()).log10(),
            psrr_neg_db: 20. * (a / a_vss.abs()).log10(),
            a_dm_dc: dm[0].re,
            output_offset: x[out] - REFERENCE,
            v_os: (x[out] - REFERENCE) / dm[0].re,
        })
    }

    fn relative(adjoint: f64, fd: f64) -> f64 {
        assert!(adjoint.is_finite() && fd.is_finite());
        if adjoint == fd {
            0.
        } else {
            ((adjoint - fd) / fd).abs()
        }
    }

    fn check_column(
        column: &Gradient,
        hz: f64,
        plus: &str,
        minus: &str,
        h: f64,
        worst: &mut [f64; 15],
    ) -> Result<f64> {
        let hi = metrics(&oracle(plus, hz)?);
        let lo = metrics(&oracle(minus, hz)?);
        let fd: [f64; 15] = std::array::from_fn(|i| (hi[i] - lo[i]) / (2. * h));
        for (i, d) in metrics(&column.derivative).into_iter().enumerate() {
            let name = &column.name;
            // A pure output shunt cancels identically from both ratios
            // when the other end is on the unexcited negative rail.
            if name == "cl" && matches!(i, 1 | 2) {
                assert!((d * column.nominal).abs() < 1e-12);
                assert!((hi[i] - lo[i]).abs() < 1e-10);
                continue;
            }
            let err = relative(d, fd[i]);
            assert!(
                err <= 1e-6,
                "{name} at {hz} Hz, metric {i}, h={h:e}, adjoint={d:e}, FD={:e}, relative error={err:e}",
                fd[i]
            );
            worst[i] = worst[i].max(err);
        }
        Ok(fd[0])
    }

    #[test]
    fn miller_two_step_oracle() -> Result<()> {
        let text = deck("", 0.);
        let report = analyze(&text, PORTS, HZ, REFERENCE, MISMATCH, 1)?;
        let (c, drives, x, mut tape) = prepare(&text, PORTS)?;
        for (_, m) in &tape.transistors {
            let (_, _, over, ds) = m.op_bias(&m.terminals.map(|node| voltage(&x, node)));
            assert!(over > 0. && ds > over);
        }
        let (g, cap) = c.ac_jacobians(0., &x)?;
        let dc = AdjointLu::factor(&g)?;
        // Ablation removes only -F_pᵀ G⁻ᵀ r_x. All direct terms remain.
        tape.flow.clear();
        let frozen = transfers(&tape, &dc, &drives, &g, &cap, TAU * HZ, 1)?;
        let mut ablation = 0_f64;
        let mut worst = [0_f64; 15];
        let mut low_worst = [0_f64; 15];
        let mut low_count = 0;
        let low = [
            (100., analyze(&text, PORTS, 100., REFERENCE, &[], 1)?),
            (40e3, analyze(&text, PORTS, 40e3, REFERENCE, &[], 1)?),
        ];
        // Re-evaluate the entire budget, including new areas and V_os
        // gradients, on both sides of every published parameter.
        let sigma = |s: &str| -> Result<_> {
            Ok(analyze(s, PORTS, HZ, REFERENCE, MISMATCH, 1)?
                .budget
                .unwrap()
                .sigma)
        };
        let budget = report.budget.as_ref().unwrap();
        assert_eq!(budget.derivatives.len(), report.gradients.len());
        let mut sigma_error = 0_f64;
        let mut count = 0;
        let mut capacitors = 0;
        for (p, column) in report.gradients.iter().enumerate() {
            let name = &column.name;
            let nominal = column.nominal;
            // Independently certify the pair, mirror and tail sizing
            // and the two bias-path resistances in the passband and at
            // the first pole. Reactive sensitivities are resolved at 8 MHz.
            let size = name.ends_with(".w") || name.ends_with(".l");
            let check_low =
                (p < 25 && (size || name.ends_with(".kp"))) || matches!(name.as_str(), "rb" | "rc");
            low_count += usize::from(check_low);
            // Smaller fractional shifts on the input pair and mirror
            // keep their much larger output swing in the linear regime.
            let step = if p >= 20 {
                5e-5
            } else if name.ends_with(".vto") {
                2e-6
            } else {
                4e-6
            };
            for ratio in [step, step / 2.] {
                let h = nominal.abs() * ratio;
                let plus = deck(name, h);
                let minus = deck(name, -h);
                let fd_gain = check_column(column, HZ, &plus, &minus, h, &mut worst)?;
                if check_low {
                    for (hz, point) in &low {
                        check_column(&point.gradients[p], *hz, &plus, &minus, h, &mut low_worst)?;
                    }
                }
                if name == "m1.vto" {
                    let direct = (20. / LN_10) * (frozen[0].derivatives[p] / frozen[0].value).re;
                    ablation = relative(direct, fd_gain);
                }
                let fd = (sigma(&plus)? - sigma(&minus)?) / (2. * h);
                let d = budget.derivatives[p];
                if name.starts_with('c') {
                    assert_eq!((d, fd), (0., 0.), "{name} sigma at h={h:e}");
                } else {
                    assert_ne!(fd, 0., "unresolved {name} sigma at h={h:e}");
                }
                let err = relative(d, fd);
                assert!(
                    err <= 1e-6,
                    "{name} sigma h={h:e} adjoint={d:e}, FD={fd:e}, rel={err:e}"
                );
                sigma_error = sigma_error.max(err);
            }
            count += usize::from(name != "cl");
            capacitors += usize::from(name.starts_with('c'));
        }
        for hz in [0., 100., 40e3, HZ] {
            let f = analyze(&text, PORTS, hz, REFERENCE, &[], 1)?.values;
            if hz == 0. {
                assert!(relative(f.a_dm.re, f.a_dm_dc) < 1e-12);
            }
            let expected = metrics(&oracle(&text, hz)?);
            for (i, value) in metrics(&f).into_iter().enumerate() {
                let reference = expected[i];
                assert!(
                    relative(value, reference) < 1e-9,
                    "{hz} Hz, metric {i}, {value:e} vs {reference:e}"
                );
            }
            assert_eq!(f.v_os, report.values.v_os);
            println!("{hz:e} Hz, gain={:.5} dB, CMRR={:.5} dB, PSRR+={:.5} dB, PSRR-={:.5} dB, V_os={:.6e} V",f.av0_db,f.cmrr_db,f.psrr_pos_db,f.psrr_neg_db,f.v_os);
        }
        println!("Two central steps, maximum relative errors [gain, CMRR, PSRR+, PSRR-, V_os, DC gain, output offset, (re, im) for DM, CM, VDD, VSS]");
        println!("100 Hz and 40 kHz ({low_count} axes): {low_worst:?}");
        println!("8 MHz ({count} complete axes plus CL with two exact nulls): {worst:?}");
        println!("sigma gradient ({} axes including {capacitors} exact zeros) max relative error {sigma_error:e}, frozen-bias gain error {ablation:e}", budget.derivatives.len());
        assert_eq!(count, 40);
        assert_eq!(low_count, 17);
        assert_eq!(budget.derivatives.len(), 41);
        assert_eq!(capacitors, 3);
        assert!(ablation > 0.5);
        assert!(worst.iter().chain(&low_worst).all(|&e| e <= 1e-6) && sigma_error <= 1e-6);
        Ok(())
    }

    #[test]
    fn triode_junction_two_step_hessian_product() -> Result<()> {
        // Move all channel parameters and the three bias resistors together.
        // The source and bulk are both free to move under either excitation.
        let nominal = [10e-6, 1e-6, 0.42, 125e-6, 0.12, 1200., 500., 1500.];
        let direction = [2e-6, -0.3e-6, 0.07, 45e-6, -0.05, 300., -120., 400.];
        let fixture = |t: f64| {
            let [w, l, vto, kp, lambda, rd, rs, rb] =
                std::array::from_fn(|i| nominal[i] + t * direction[i]);
            format!(
                "Vdd dd 0 0.52\nVss ss 0 0\nVp ip 0 1\nVn in 0 0.32\n\
                 M1 out ip src bulk dev m=2 w={w:e} l={l:e}\n\
                 .model dev nmos(level=1 vto={vto:e} kp={kp:e} lambda={lambda:e} gamma=0.25 is=2n)\n\
                 Rd out dd {rd:e}\nRs src ss {rs:e}\nRb bulk in {rb:e}\n"
            )
        };
        let (c, drives, x, mut tape) = prepare(&fixture(0.), PORTS)?;
        assert_eq!(tape.parameters.len(), nominal.len());
        let m = &tape.transistors[0].1;
        let local = m.terminals.map(|node| voltage(&x, node));
        let (_, _, over, ds) = m.op_bias(&local);
        assert!(ds > 0. && ds < over, "Vds={ds}, overdrive={over}");
        assert_eq!(m.multiplier, 2.);
        let (g, _) = c.ac_jacobians(0., &x)?;
        let dc = AdjointLu::factor(&g)?;
        let offset = Offset::solve(&tape, &dc, &drives, &x, REFERENCE)?;
        let mut active = false;
        m.dc_junctions(&mut |a, b, isat, _| {
            let bias = voltage(&x, a) - voltage(&x, b);
            if a != b && isat > 0. && bias > 0. {
                assert_ne!(voltage(&offset.u, a), voltage(&offset.u, b));
                active = true;
            }
        });
        assert!(active);
        let product = offset.hessian_product(&tape, &dc, &x, &direction)?;
        assert_eq!(product.len(), nominal.len());
        let shifted = |t| analyze(&fixture(t), PORTS, HZ, REFERENCE, &[], 1);
        let mut worst = 0_f64;
        for h in [1e-4, 5e-5] {
            let hi = shifted(h)?;
            let lo = shifted(-h)?;
            for (p, &d) in product.iter().enumerate() {
                let name = &tape.parameters[p].0;
                let fd =
                    (hi.gradients[p].derivative.v_os - lo.gradients[p].derivative.v_os) / (2. * h);
                let err = relative(d, fd);
                assert!(
                    err <= 1e-6,
                    "{name} HVP h={h:e}, adjoint={d:e}, FD={fd:e}, rel={err:e}"
                );
                worst = worst.max(err);
            }
        }
        println!("Triode m=2 junction HVP, two steps, max relative error {worst:e}");

        // Check both physical rows of each parameter, one fault at a time.
        let reject = |tape: &Tape| {
            offset
                .hessian_product(tape, &dc, &x, &direction)
                .unwrap_err()
                .to_string()
        };
        assert_eq!(tape.flow.len(), 2 * nominal.len());
        for i in 0..tape.flow.len() {
            tape.flow[i].df *= -1.;
            let err = reject(&tape);
            assert!(err.contains("inconsistent first-order stamp"), "{err}");
            tape.flow[i].df *= -1.;
        }
        tape.flow.remove(0);
        let err = reject(&tape);
        assert!(err.contains("unexpected first-order stamp"), "{err}");
        Ok(())
    }

    fn bits(v: &Figures) -> [u64; 15] {
        metrics(v).map(f64::to_bits)
    }

    #[test]
    fn dollar_comments_do_not_change_amplifier_bias_or_load() -> Result<()> {
        let text = format!("{}Rextra out 0 load\n", deck("", 0.));
        let reference = format!("{text}.options temp=27\n.param load=100k");
        let commented = format!("{text}.options temp=27 $ temp=125\n.param load=100k $ load=50k");
        let expected = analyze(&reference, PORTS, HZ, REFERENCE, &[], 1)?;
        let actual = analyze(&commented, PORTS, HZ, REFERENCE, &[], 1)?;
        assert_eq!(bits(&actual.values), bits(&expected.values));
        Ok(())
    }

    #[test]
    fn dc_figures_match_gp_tangents_and_five_point_differences() -> Result<()> {
        let deck = |[rp, rn, rdd, rss]: [f64; 4]| {
            format!(
                "Vp ip 0 0 ac 2 37\nVn in 0 0\nVdd dd 0 1.5\nVss ss 0 -0.5\n\
                 Rp out ip {rp}\nRn out in {rn}\nRdd out dd {rdd}\nRss out ss {rss}"
            )
        };
        let resistances = [2., 4., 8., 16.];
        let text = deck(resistances);
        let report = analyze(&text, PORTS, 0., REFERENCE, &[], 1)?;
        let (c, drives, x, tape) = prepare(&text, PORTS)?;
        let (g, _) = c.ac_jacobians(0., &x)?;
        let gp = crate::adjoint::factor(&g)?;
        let mut work = vec![0.; x.len()];
        let mut u = drives.rhs(x.len(), 0);
        gp.solve(&mut u, &mut work);
        let dc = |v: &Figures| [v.a_dm_dc, v.output_offset, v.v_os];
        for (p, column) in report.gradients.iter().enumerate() {
            // Differentiate the two forward equations independently, one
            // RHS per parameter. The resistive Jacobian is bias independent.
            let mut dx = vec![0.; x.len()];
            let mut du = dx.clone();
            for f in tape.flow.iter().filter(|f| f.p == p) {
                dx[f.row] -= f.df;
            }
            for e in tape.entries.iter().filter(|e| e.q == x.len() + p) {
                du[e.row] -= e.g * u[e.col];
            }
            gp.solve(&mut dx, &mut work);
            gp.solve(&mut du, &mut work);
            let j = drives.out;
            let dv = (dx[j] - (x[j] - REFERENCE) * du[j] / u[j]) / u[j];
            let h = resistances[p] / 2048.;
            let sample = |delta: f64| -> Result<_> {
                let mut r = resistances;
                r[p] += delta * h;
                Ok(dc(&oracle(&deck(r), 0.)?))
            };
            let (lo2, lo, hi, hi2) = (sample(-2.)?, sample(-1.)?, sample(1.)?, sample(2.)?);
            for (i, value) in dc(&column.derivative).into_iter().enumerate() {
                let fd = (8. * (hi[i] - lo[i]) - (hi2[i] - lo2[i])) / (12. * h);
                assert!(
                    relative(value, fd) < 1e-10,
                    "{}: {value:e} vs {fd:e}",
                    column.name
                );
                assert!(relative(value, [du[j], dx[j], dv][i]) < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn deterministic_budget_and_guards() -> Result<()> {
        let text = deck("", 0.);
        let one = analyze(&text, PORTS, HZ, REFERENCE, MISMATCH, 1)?;
        let budget = one.budget.as_ref().unwrap();
        for workers in [4, 8] {
            let parallel = analyze(&text, PORTS, HZ, REFERENCE, MISMATCH, workers)?;
            assert_eq!(bits(&one.values), bits(&parallel.values));
            assert_eq!(one.gradients.len(), MOS.len() * 5 + PASSIVES.len());
            assert_eq!(one.gradients.len(), parallel.gradients.len());
            for (a, b) in one.gradients.iter().zip(&parallel.gradients) {
                assert_eq!(a.name, b.name);
                assert_eq!(a.nominal.to_bits(), b.nominal.to_bits());
                assert_eq!(bits(&a.derivative), bits(&b.derivative));
            }
            let other = parallel.budget.unwrap();
            assert_eq!(budget.sigma.to_bits(), other.sigma.to_bits());
            assert_eq!(budget.variance.to_bits(), other.variance.to_bits());
            assert_eq!(budget.derivatives.len(), one.gradients.len());
            assert_eq!(
                budget
                    .derivatives
                    .iter()
                    .map(|d| d.to_bits())
                    .collect::<Vec<_>>(),
                other
                    .derivatives
                    .iter()
                    .map(|d| d.to_bits())
                    .collect::<Vec<_>>()
            );
            assert_eq!(budget.ranking.len(), MISMATCH.len());
            assert_eq!(budget.ranking.len(), other.ranking.len());
            for (a, b) in budget.ranking.iter().zip(&other.ranking) {
                assert_eq!(a.parameter, b.parameter);
                assert_eq!(
                    [a.sigma_p, a.variance, a.share].map(f64::to_bits),
                    [b.sigma_p, b.variance, b.share].map(f64::to_bits)
                );
            }
        }
        let mut variance = 0.;
        let mut sum = 0.;
        let mut previous = f64::INFINITY;
        for a in &budget.ranking {
            let column = &one.gradients[a.parameter];
            let spread = MISMATCH
                .iter()
                .find(|(name, _)| *name == column.name)
                .unwrap()
                .1;
            let sigma = match spread {
                Spread::Fixed(sigma) => sigma,
                Spread::Pelgrom(av) => {
                    let [w, l, ..] = MOS[a.parameter / 5].1;
                    av / (w * l).sqrt()
                }
            };
            let term = (column.derivative.v_os * sigma).powi(2);
            assert!((term - a.variance).abs() <= 1e-14 * term);
            assert!(a.variance <= previous);
            assert_eq!(a.share, a.variance / budget.variance);
            previous = a.variance;
            variance += term;
            sum += a.share;
        }
        assert!((sum - 1.).abs() < 1e-14);
        assert!((variance - budget.variance).abs() < 1e-14 * variance);
        assert!((variance.sqrt() - budget.sigma).abs() < 1e-14 * budget.sigma);
        println!(
            "1T/4T/8T bitwise equal, sigma={} V, variance={} V², leading contributor {} ({:.2}%)",
            budget.sigma,
            budget.variance,
            one.gradients[budget.ranking[0].parameter].name,
            100. * budget.ranking[0].share
        );

        let passive = "Vp ip 0 0\nVn in 0 0\nVdd dd 0 1\nVss ss 0 -1\nIp ip 0 0\nRp out ip 1024\nRn out in 2048\nRdd out dd 1024\nRss out ss 1024\n";
        let run = |s: &str, ports| analyze(s, ports, HZ, 0., &[], 1);
        assert!(run(passive, PORTS)?.budget.is_none());
        // At omega = 1 the parallel and series arms both have Y = 1+j.
        // DC still has a finite differential gain.
        let notch = passive
            .replace("Rp out ip 1024", "Rp out ip 1\nCp out ip 1")
            .replace("Rn out in 2048", "Rn out tap 0.5\nCn tap in 2");
        let err = analyze(&notch, PORTS, 1. / TAU, 0., &[], 1).unwrap_err();
        assert!(err.to_string().contains("differential transfer"), "{err}");
        // Independent closed form for a stiff-branch parameter and its
        // curvature. Equal supply resistances give zero output at DC.
        let stiff = passive.replace("Rp out ip 1024", "Rp out ip 1e-7");
        let sd = 1e-9;
        let link = analyze(
            &stiff,
            PORTS,
            0.,
            REFERENCE,
            &[("Rp", Spread::Fixed(sd))],
            1,
        )?;
        let denom = 2048. - 1e-7;
        let slope = -12. * REFERENCE * 2048. / (denom * denom);
        assert!(relative(link.gradients[0].derivative.v_os, slope) < 1e-10);
        let budget = link.budget.unwrap();
        assert!(relative(budget.derivatives[0], 2. * sd * slope.abs() / denom) < 1e-10);

        for (s, reason) in [
            (passive.replace("2048", "1024"), "DC differential"),
            (
                passive
                    .replace("2048", "1024")
                    .replace("Vn in 0", "Vn 0 in"),
                "common-mode",
            ),
            (passive.replace("Rdd out dd", "Rdd out 0"), "VDD"),
            (passive.replace("Rss out ss", "Rss out 0"), "VSS"),
            (format!("{passive}L1 out 0 1u\n"), "unsupported"),
            (
                format!("{passive}rP out dd 10k\n"),
                "duplicate amplifier element",
            ),
        ] {
            let e = run(&s, PORTS).unwrap_err();
            assert!(e.to_string().contains(reason), "{e}");
        }
        for name in ["missing", "Ip", "Vss", "Vp", "Rp"] {
            assert!(run(
                passive,
                Ports {
                    input_neg: name,
                    ..PORTS
                }
            )
            .is_err());
        }
        assert!(run(
            passive,
            Ports {
                output: "absent",
                ..PORTS
            }
        )
        .is_err());
        assert!(analyze(passive, PORTS, -1., 0., &[], 1).is_err());
        assert!(analyze(passive, PORTS, 0., 0., &[], 0).is_err());
        for entry in [
            ("bad", Spread::Fixed(1.)),
            ("rp", Spread::Fixed(f64::NAN)),
            ("rp", Spread::Pelgrom(1.)),
            ("rp", Spread::Fixed(-1.)),
        ] {
            assert!(analyze(passive, PORTS, HZ, 0., &[entry], 1).is_err());
        }
        let duplicate = [("Rp", Spread::Fixed(1.)), ("rp", Spread::Fixed(2.))];
        let err = analyze(passive, PORTS, HZ, REFERENCE, &duplicate, 1).unwrap_err();
        assert!(
            err.to_string().contains("duplicate mismatch parameter"),
            "{err}"
        );
        let err = analyze(
            &text,
            PORTS,
            HZ,
            REFERENCE,
            &[("cl", Spread::Fixed(1e-13))],
            1,
        )
        .unwrap_err();
        assert!(
            err.to_string().contains("zero input offset variance"),
            "{err}"
        );

        let (c, drives, x, tape) = prepare(passive, PORTS)?;
        let (g, mut cap) = c.ac_jacobians(0., &x)?;
        let dc = AdjointLu::factor(&g)?;
        cap.add(drives.out, drives.branches[0], 1e-12);
        let err = transfers(&tape, &dc, &drives, &g, &cap, TAU * HZ, 1)
            .err()
            .unwrap();
        assert!(err.to_string().contains("outside flow pattern"), "{err}");
        Ok(())
    }
}
