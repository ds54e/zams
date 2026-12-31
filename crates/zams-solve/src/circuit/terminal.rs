//! First order coefficient of the isothermal terminal admittance G + sC.
use super::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CapLaw {
    Charge,
    Meyer,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reduction {
    None,
    Schur1,
}

#[derive(Debug)]
pub struct TerminalCaps {
    pub pins: Vec<String>,
    pub nodes: Vec<Node>,
    /// Row-major +dQi/dVj in farads. Meyer is a rate law instead.
    pub c: Vec<f64>,
    pub law: CapLaw,
    pub reduction: Reduction,
}

impl TerminalCaps {
    const SINGULAR: &str = "singular internal conductance in Schur1 reduction";

    /// Distinguish an undefined terminal reduction from a failed model evaluation.
    pub fn is_singular_reduction(err: &crate::api::AmsError) -> bool {
        matches!(err, crate::api::AmsError::ProtocolViolation(msg) if msg == Self::SINGULAR)
    }

    /// Total gate capacitance at fixed external drain, source and bulk voltages.
    pub fn cgg(&self) -> Result<f64> {
        let gate = self
            .pins
            .iter()
            .position(|pin| pin == "g")
            .ok_or_else(|| error("missing gate terminal"))?;
        self.c
            .get(gate * self.pins.len() + gate)
            .copied()
            .ok_or_else(|| error("missing gate capacitance"))
    }

    fn pair(nodes: [Node; 2], value: f64) -> Result<Self> {
        Self::new(
            ["p", "n"].map(String::from).into(),
            nodes.into(),
            CapLaw::Charge,
            &[0.; 4],
            vec![value, -value, -value, value],
            &[0, 1],
        )
    }

    /// Largest absolute row/column sum and its relative error budget in F.
    pub fn conservation(&self) -> (f64, f64) {
        let n = self.pins.len();
        if n.checked_mul(n) != Some(self.c.len()) || self.c.iter().any(|v| !v.is_finite()) {
            return (f64::INFINITY, 0.);
        }
        let mut worst = 0_f64;
        for i in 0..n {
            for sum in [
                self.c[i * n..(i + 1) * n].iter().sum::<f64>(),
                self.c.iter().skip(i).step_by(n).sum(),
            ] {
                worst = worst.max(sum.abs());
            }
        }
        let rel = if self.reduction == Reduction::None {
            64. * f64::EPSILON
        } else {
            1e-12
        };
        (worst, rel * self.c.iter().map(|c| c.abs()).sum::<f64>())
    }

    fn new(
        pins: Vec<String>,
        nodes: Vec<Node>,
        law: CapLaw,
        g: &[f64],
        c: Vec<f64>,
        ext: &[usize],
    ) -> Result<Self> {
        let n = g.len().isqrt();
        let reduction = if n == ext.len() {
            Reduction::None
        } else {
            Reduction::Schur1
        };
        let c = reduce(g, c, ext)?;
        if c.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite terminal capacitance"));
        }
        Ok(Self {
            pins,
            nodes,
            c,
            law,
            reduction,
        })
    }
}

// Built-in devices need at most five private rows and four external pins.
// Larger behavioral or native stamps can spill to a contiguous heap buffer.
fn workspace<'a, T: Default + Copy>(
    len: usize,
    stack: &'a mut [T],
    heap: &'a mut Vec<T>,
) -> &'a mut [T] {
    stack.get_mut(..len).unwrap_or_else(|| {
        heap.resize(len, T::default());
        heap
    })
}

// Factor Gii once. Apply the same pivots in reverse for the left response,
// so both solves use the original infinity norm and the same rank decision.
fn responses(a: &mut [f64], r: &mut [f64], lt: &mut [f64], p: usize) -> Result<()> {
    let n = a.len().isqrt();
    if n == 0 {
        return Ok(());
    }
    let norm = a
        .chunks_exact(n)
        .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
        .fold(0., f64::max);
    let tol = n as f64 * f64::EPSILON * norm;
    let (mut stack, mut heap) = ([0; 8], Vec::new());
    let pivots = workspace(n, &mut stack, &mut heap);
    for (k, slot) in pivots.iter_mut().enumerate() {
        let pivot = (k..n)
            .max_by(|&i, &j| a[i * n + k].abs().total_cmp(&a[j * n + k].abs()))
            .unwrap();
        let d = a[pivot * n + k];
        if !d.is_finite() || d.abs() <= tol {
            return Err(error(TerminalCaps::SINGULAR));
        }
        *slot = pivot;
        if pivot != k {
            for j in 0..n {
                a.swap(k * n + j, pivot * n + j);
            }
            for j in 0..p {
                r.swap(k * p + j, pivot * p + j);
            }
        }
        for i in k + 1..n {
            a[i * n + k] /= d;
            for j in k + 1..n {
                a[i * n + j] -= a[i * n + k] * a[k * n + j];
            }
        }
    }
    // Work across RHS columns, retaining the k order of each dot product.
    for i in 0..n {
        for k in 0..i {
            for j in 0..p {
                r[i * p + j] -= a[i * n + k] * r[k * p + j];
                lt[i * p + j] -= a[k * n + i] * lt[k * p + j];
            }
        }
        for j in 0..p {
            lt[i * p + j] /= a[i * n + i];
        }
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            for j in 0..p {
                r[i * p + j] -= a[i * n + k] * r[k * p + j];
                lt[i * p + j] -= a[k * n + i] * lt[k * p + j];
            }
        }
        for j in 0..p {
            r[i * p + j] /= a[i * n + i];
        }
    }
    for (i, &pivot) in pivots.iter().enumerate().rev() {
        if i != pivot {
            for j in 0..p {
                lt.swap(i * p + j, pivot * p + j);
            }
        }
    }
    Ok(())
}

fn reduce(g: &[f64], mut c: Vec<f64>, ext: &[usize]) -> Result<Vec<f64>> {
    let n = g.len().isqrt();
    let p = ext.len();
    if n * n != g.len() || g.len() != c.len() || p > n {
        return Err(error("invalid terminal stamp dimensions"));
    }
    if g.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite terminal conductance"));
    }
    if n == p && ext.iter().copied().eq(0..n) {
        return Ok(c);
    }
    // Distinct local positions can still refer to the same circuit node.
    if ext
        .iter()
        .enumerate()
        .any(|(i, &v)| v >= n || ext[..i].contains(&v))
    {
        return Err(error("invalid terminal indices"));
    }
    let m = n - p;
    let (mut indices, mut extra) = ([0; 8], Vec::new());
    let internal = workspace(m, &mut indices, &mut extra);
    for (dst, i) in internal.iter_mut().zip((0..n).filter(|i| !ext.contains(i))) {
        *dst = i;
    }
    // R = -Gii^-1 Gie, L^T = -Gii^-T Gei^T. G need not be symmetric.
    let (mut stack, mut heap) = ([0.; 128], Vec::new());
    let work = workspace(m * m + 2 * m * p + n * p, &mut stack, &mut heap);
    let (a, work) = work.split_at_mut(m * m);
    let (r, work) = work.split_at_mut(m * p);
    let (lt, cr) = work.split_at_mut(m * p);
    let assemble = |a: &mut [f64], r: &mut [f64], lt: &mut [f64]| {
        for (row, &i) in internal.iter().enumerate() {
            for (col, &j) in internal.iter().enumerate() {
                a[row * m + col] = g[i * n + j];
            }
            for (col, &j) in ext.iter().enumerate() {
                r[row * p + col] = -g[i * n + j];
                lt[row * p + col] = -g[j * n + i];
            }
        }
    };
    assemble(a, r, lt);
    if let Err(singular) = responses(a, r, lt, p) {
        // A noise equation can dwarf the other internal equations in
        // cutoff. Retry the same rank test in row-equilibrated units.
        // For A' = D^-1 A, scale the right RHS and the left *solution*
        // by D^-1. The transpose solve applies the inverse pivots first.
        assemble(a, r, lt);
        let (mut stack, mut heap) = ([0.; 8], Vec::new());
        let scales = workspace(m, &mut stack, &mut heap);
        for (i, row) in a.chunks_exact_mut(m).enumerate() {
            let d = row.iter().map(|x| x.abs()).fold(0., f64::max);
            if d == 0. {
                // Unused PSP103 NQS integrators have only s*Cii*xi = 0.
                // At every nonzero frequency xi is exactly zero. Require
                // an undriven row in both matrices before holding it fixed.
                let k = internal[i];
                let charge = &c[k * n..(k + 1) * n];
                if row.iter().all(|&v| v == 0.)
                    && r[i * p..(i + 1) * p].iter().all(|&v| v == 0.)
                    && charge[k].is_finite()
                    && charge[k] != 0.
                    && charge.iter().enumerate().all(|(j, &v)| j == k || v == 0.)
                {
                    row[i] = 1.;
                    scales[i] = 1.;
                    continue;
                }
                return Err(singular);
            }
            scales[i] = d;
            for v in row.iter_mut().chain(&mut r[i * p..(i + 1) * p]) {
                *v /= d;
            }
        }
        responses(a, r, lt, p)?;
        for (i, &d) in scales.iter().enumerate() {
            for v in &mut lt[i * p..(i + 1) * p] {
                *v /= d;
            }
        }
    }
    // Contract [I L] C [I; R], including the private/private storage.
    for i in 0..n {
        for (j, &col) in ext.iter().enumerate() {
            cr[i * p + j] = c[i * n + col];
            for (k, &v) in internal.iter().enumerate() {
                cr[i * p + j] += c[i * n + v] * r[k * p + j];
            }
        }
    }
    c.truncate(p * p);
    if g.len() > 128 && c.capacity() / 4 > c.len() {
        c.shrink_to_fit();
    }
    for (i, &row) in ext.iter().enumerate() {
        for j in 0..p {
            c[i * p + j] = cr[row * p + j];
            for (k, &v) in internal.iter().enumerate() {
                c[i * p + j] += lt[k * p + i] * cr[v * p + j];
            }
        }
    }
    Ok(c)
}

#[derive(Debug)]
pub struct DevicePoint {
    pub caps: TerminalCaps,
    pub gm: f64,
    pub gds: f64,
    /// First-order unity current gain estimate before series resistance.
    pub ft: Option<f64>,
    pub reversed: bool,
    pub drive: f64,
    pub vov: Option<f64>,
    pub headroom: f64,
}

impl DevicePoint {
    /// Use a transconductance and input capacitance at the same port.
    pub fn transition_frequency(gm: f64, input: f64) -> Option<f64> {
        let ft = gm / (std::f64::consts::TAU * input);
        (gm > 0. && input > 0. && input.is_finite() && ft.is_finite()).then_some(ft)
    }
}

/// A named MOS1 bound to the same channel, gate and junctions as the AC solve.
pub struct Mos1Probe {
    core: Arc<Core>,
    model: Arc<Mos1>,
    gate: Option<Arc<MeyerGate>>,
    parts: sens::Mos1Stamps,
}

/// Keep the intrinsic channel derivatives used by SPICE saves separate
/// from the external admittance used for terminal gain and capacitance.
pub struct Mos1Sample {
    pub point: DevicePoint,
    /// DC currents into the physical D/G/S/B pins, including bulk diodes.
    pub currents: [f64; 4],
    pub channel_gm: f64,
    pub channel_gds: f64,
    pub vth: f64,
}

impl Mos1Probe {
    pub fn model(&self) -> &Mos1 {
        &self.model
    }

    /// Return the small-signal point and DC pin currents in physical D/G/S/B
    /// order, before tied pins or other devices contribute to the node sums.
    pub fn sample(&self, x: &[f64]) -> Result<Mos1Sample> {
        let mut scratch = AcScratch::default();
        self.core.mos1_point(
            &self.model,
            self.gate.as_deref(),
            &self.parts,
            x,
            &mut scratch,
        )
    }
}

pub(super) fn stamp(dev: &dyn DeviceEval, x: &[f64]) -> LocalStamp {
    let mut scratch = AcScratch::default();
    scratch.sample(dev, x, 0.);
    scratch.out
}

// Iterator-local storage. Only the returned capacitance matrix escapes.
#[derive(Default)]
struct AcScratch {
    local: Vec<f64>,
    out: LocalStamp,
}

impl AcScratch {
    fn sample(&mut self, dev: &dyn DeviceEval, x: &[f64], time: f64) {
        evaluate(
            dev,
            time,
            x,
            EvalMode {
                analysis: Analysis::Ac,
                ..EvalMode::SAMPLE
            },
            &mut self.local,
            &mut self.out,
        );
    }
}

fn check_bias(x: &[f64], nodes: &[Node]) -> Result<()> {
    if nodes.iter().any(|&node| !voltage(x, node).is_finite()) {
        return Err(error("non-finite terminal bias"));
    }
    Ok(())
}

impl CircuitBuilder {
    /// Identify a charge law for terminal inspection. The first `ports`
    /// local entries are plates and controls, followed by private equations.
    pub fn record_charge_device(&mut self, name: &str, index: usize, ports: usize) {
        self.charge_devices
            .push((name.to_owned(), index, (0..ports).collect()));
    }
}

impl Circuit {
    pub fn named_nodes(&self) -> impl Iterator<Item = (&str, Node)> {
        self.core.names.iter().map(|(key, &node)| (key, node))
    }
    pub fn fixed_capacitors(&self) -> &[(Node, Node, f64)] {
        &self.core.capacitors
    }

    /// Linearize standalone storage laws, including auxiliary ddt equations.
    pub fn charge_caps<'a>(
        &'a self,
        x: &'a [f64],
        time: f64,
    ) -> impl Iterator<Item = (&'a str, Result<TerminalCaps>)> + 'a {
        let mut scratch = AcScratch::default();
        let mut caps = move |index: usize, ext: &[usize]| {
            let dev = self
                .core
                .devices
                .get(index)
                .ok_or_else(|| error("missing charge device"))?;
            let dev = dev.0.as_ref();
            if x.len() != self.core.init.len()
                || ext.len() < 2
                || ext.iter().any(|&i| i >= dev.nodes().len())
            {
                return Err(error("invalid charge device dimensions"));
            }
            if !dev.has_nonlinear_charge() {
                return Err(error("prescribed derivative has no charge stamp"));
            }
            if !time.is_finite() {
                return Err(error("non-finite charge sample time"));
            }
            check_bias(x, dev.nodes())?;
            scratch.sample(dev, x, time);
            let s = &mut scratch.out;
            TerminalCaps::new(
                ext.iter().map(|i| i.to_string()).collect(),
                ext.iter().map(|&i| dev.nodes()[i]).collect(),
                CapLaw::Charge,
                &s.jf,
                std::mem::take(&mut s.jq),
                ext,
            )
        };
        self.core
            .charge_devices
            .iter()
            .map(move |(name, index, ports)| (name.as_str(), caps(*index, ports)))
    }

    /// Intrinsic gate storage missing from the nodal charge Jacobian.
    /// Eliminate just the three Meyer rate rows. The channel already
    /// stamps the overlap capacitances directly on these same nodes.
    pub fn meyer_caps<'a>(
        &'a self,
        x: &'a [f64],
    ) -> impl Iterator<Item = Result<TerminalCaps>> + 'a {
        self.meyer_gates().map(move |gate| {
            if x.len() != self.core.init.len() {
                return Err(error("MOS1 bias dimension"));
            }
            check_bias(x, &gate.nodes)?;
            let s = stamp(gate, x);
            TerminalCaps::new(
                ["d", "g", "s", "b"].map(String::from).into(),
                gate.nodes[..4].to_vec(),
                CapLaw::Meyer,
                &s.jf,
                s.jq,
                &[0, 1, 2, 3],
            )
        })
    }

    /// Junction charge referred to the external pins, including diffusion
    /// charge and any bottom/sidewall paths sharing a series resistance.
    pub fn diode_caps(&self, index: usize, x: &[f64]) -> Result<TerminalCaps> {
        if x.len() != self.core.init.len() {
            return Err(error("diode bias dimension"));
        }
        // The s coefficient of (G+sC)/(1+R(G+sC)) is C/(1+RG)^2.
        let external = |p, n, series: Option<usize>, g: f64, c: f64| {
            let (outer, r) = series.map_or((p, 0.), |i| {
                let (outer, _, r) = self.core.resistors[i];
                (outer, r)
            });
            ([outer, n], c / (1. + r * (g + self.core.gmin)).powi(2))
        };
        let diode = self
            .core
            .diode_instances
            .get(index)
            .ok_or_else(|| error("missing diode"))?;
        let (nodes, cap) = match diode {
            DiodeInstance::Standard(i) => {
                let d = &self.core.diodes[*i];
                check_bias(x, &[d.p, d.n])?;
                let c = d
                    .charge_device
                    .map_or(0., |j| stamp(self.core.devices[j].0.as_ref(), x).jq[0]);
                let g = d.operating_point(x).2;
                external(d.p, d.n, d.series_resistor, g, c + d.gmin_cap)
            }
            DiodeInstance::Foundry {
                pins,
                junctions,
                resistors,
                gmin_caps,
                ..
            } => {
                // Sum intrinsic stamps before eliminating a shared junction.
                let mut paths = BTreeMap::new();
                let mut scratch = AcScratch::default();
                for (j, &gmin_cap) in junctions.clone().zip(gmin_caps) {
                    let dev = self.core.devices[j].0.as_ref();
                    check_bias(x, dev.nodes())?;
                    scratch.sample(dev, x, 0.);
                    let s = &scratch.out;
                    let key = (dev.nodes()[0], dev.nodes()[1]);
                    let (g, c) = paths.entry(key).or_insert((0., 0.));
                    *g += s.jf[0];
                    *c += s.jq[0] + gmin_cap;
                }
                let mut nodes = *pins;
                let mut total = 0.;
                for ((p, n), (g, c)) in paths {
                    let rs = resistors.clone().find(|&i| self.core.resistors[i].1 == p);
                    let (pins, value) = external(p, n, rs, g, c);
                    nodes = pins;
                    total += value;
                }
                (nodes, total)
            }
        };
        check_bias(x, &nodes)?;
        TerminalCaps::pair(nodes, cap)
    }

    /// Physical D/G/S charge matrix after eliminating private RD/RS nodes.
    pub fn jfet_caps(&self, index: usize, x: &[f64]) -> Result<TerminalCaps> {
        if x.len() != self.core.init.len() {
            return Err(error("JFET bias dimension"));
        }
        let jf = self
            .core
            .jfets
            .get(index)
            .ok_or_else(|| error("missing JFET"))?;
        let ext = jf.external_pins();
        check_bias(x, jf.nodes())?;
        let s = stamp(jf.as_ref(), x);
        TerminalCaps::new(
            ["d", "g", "s"].map(String::from).into(),
            ext.map(|i| jf.nodes()[i]).into(),
            CapLaw::Charge,
            &s.jf,
            s.jq,
            &ext,
        )
    }

    pub fn mos1_probe(&self, name: &str) -> Option<Mos1Probe> {
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .find_map(|(key, device)| {
                let sens::Device::Mos1(model, gate, parts) = device else {
                    return None;
                };
                key.eq_ignore_ascii_case(name).then(|| Mos1Probe {
                    core: self.core.clone(),
                    model: model.clone(),
                    gate: gate.clone(),
                    parts: parts.clone(),
                })
            })
    }

    /// Includes anonymous front-end instances in assembly order. Their
    /// sensitivity labels need not match the public hierarchy paths.
    pub fn mos1_points<'a>(
        &'a self,
        x: &'a [f64],
    ) -> impl Iterator<Item = Result<DevicePoint>> + 'a {
        let mut scratch = AcScratch::default();
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .filter_map(move |(_, device)| {
                let sens::Device::Mos1(m, gate, parts) = device else {
                    return None;
                };
                Some(
                    self.core
                        .mos1_point(m, gate.as_deref(), parts, x, &mut scratch)
                        .map(|sample| sample.point),
                )
            })
    }
}

impl Core {
    fn mos1_point(
        &self,
        m: &Mos1,
        gate: Option<&MeyerGate>,
        parts: &sens::Mos1Stamps,
        x: &[f64],
        scratch: &mut AcScratch,
    ) -> Result<Mos1Sample> {
        if x.len() != self.init.len() {
            return Err(error("MOS1 bias dimension"));
        }
        check_bias(x, &m.terminals)?;
        scratch.sample(m, x, 0.);
        let bias = m.bias(&scratch.local);
        let d = bias.d;
        let (_, gm, gds) = m.channel(bias.u, bias.vds);
        let channel = &mut scratch.out;
        // Mos1::resist already stamps both bulk diode currents and GMIN.
        // The separate bottom and sidewall junctions carry depletion charge.
        let mut currents: [f64; 4] = std::array::from_fn(|i| channel.f[i]);
        let n = 4 + parts.series.len() + if gate.is_some() { 3 } else { 0 };
        let mut g = Vec::new();
        if n != 4 {
            g.resize(n * n, 0.);
        }
        let mut ext = [0, 1, 2, 3];
        let mut nodes = m.terminals;
        for (offset, index) in parts.series.clone().enumerate() {
            let (outer, inner, res) = self.resistors[index];
            check_bias(x, &[outer])?;
            let i = if inner == nodes[0] { 0 } else { 2 };
            let j = n - 1 - offset;
            ext[i] = j;
            nodes[i] = outer;
            for (r, k, s) in [(i, i, 1.), (j, j, 1.), (i, j, -1.), (j, i, -1.)] {
                g[r * n + k] += s / res;
            }
        }
        // Without private nodes the raw Jq is already in physical pin order.
        // Preserve signed zeros, and keep Jf for the next channel.
        let (g, mut c) = if n == 4 {
            (&mut channel.jf, std::mem::take(&mut channel.jq))
        } else {
            let mut c = vec![0.; n * n];
            for i in 0..4 {
                c[i * n..i * n + 4].copy_from_slice(&channel.jq[i * 4..i * 4 + 4]);
                for j in 0..4 {
                    g[i * n + j] += channel.jf[i * 4 + j];
                }
            }
            (&mut g, c)
        };
        let mut add = |stamp: LocalStamp, indices: &[usize]| {
            for (i, &row) in indices.iter().enumerate() {
                for (j, &col) in indices.iter().enumerate() {
                    g[row * n + col] += stamp.jf[i * indices.len() + j];
                    c[row * n + col] += stamp.jq[i * indices.len() + j];
                }
            }
        };

        if let Some(gate) = gate {
            // The three unit-G rate rows carry the gate fractions in Gei.
            check_bias(x, gate.nodes())?;
            add(stamp(gate, x), &[0, 1, 2, 3, 4, 5, 6]);
        }
        for i in 0..parts.junctions {
            let dev = &self.devices[parts.channel - parts.junctions + i].0;
            let pin = if i < parts.drain_junctions { 0 } else { 2 };
            let order = if m.kind == crate::MosType::Pmos {
                [pin, 3]
            } else {
                [3, pin]
            };
            let junction = stamp(dev.as_ref(), x);
            for (&pin, &current) in order.iter().zip(&junction.f) {
                currents[pin] += current;
            }
            add(junction, &order);
        }
        let law = if gate.is_some() || m.xqc > 0.5 {
            CapLaw::Meyer
        } else {
            CapLaw::Charge
        };
        // Hold D' and S' fixed for fT. Eliminate only the three unit-G
        // Meyer rate equations, leaving the gate overlaps in the diagonal.
        let mut intrinsic_cgg = c[n + 1];
        if gate.is_some() {
            for k in 4..7 {
                intrinsic_cgg -= g[n + k] * c[k * n + 1];
            }
        }
        let ft = DevicePoint::transition_frequency(g[d * n + 1], intrinsic_cgg);
        // Use the active drain row of the same external G + sC as AC.
        // Meyer rate equations alone do not change the DC conductance.
        let (terminal_gm, terminal_gds) = if parts.series.is_empty() {
            (g[d * n + 1], g[d * n + d])
        } else {
            let reduced = reduce(g, g.clone(), &ext)?;
            (reduced[d * 4 + 1], reduced[d * 4 + d])
        };
        let caps = TerminalCaps::new(
            ["d", "g", "s", "b"].map(String::from).into(),
            nodes.into(),
            law,
            g,
            c,
            &ext,
        )?;
        let point = DevicePoint {
            caps,
            ft,
            gm: terminal_gm,
            gds: terminal_gds,
            reversed: d == 2,
            drive: bias.von + bias.u,
            vov: Some(bias.u),
            headroom: bias.vds - bias.u.max(0.),
        };
        Ok(Mos1Sample {
            point,
            currents,
            channel_gm: m.multiplier * gm,
            channel_gds: m.multiplier * gds,
            vth: bias.von,
        })
    }
}

impl Circuit {
    pub fn bjt_point(&self, index: usize, x: &[f64]) -> Result<DevicePoint> {
        if x.len() != self.core.init.len() {
            return Err(error("BJT bias dimension"));
        }
        let b = self
            .core
            .bjts
            .get(index)
            .ok_or_else(|| error("missing BJT"))?;
        check_bias(x, b.nodes())?;
        let mut scratch = AcScratch::default();
        scratch.sample(b.as_ref(), x, 0.);
        let AcScratch { local, out: mut s } = scratch;
        // Rows 0..3 belong to C', B', E' and substrate. Bypass RB for
        // the small signal: drive B and B' together and sum both charges.
        // XCJC can put part of the depletion charge on the external base.
        let gm = s.jf[1];
        let ext = b.external_pins();
        let n = local.len();
        let base = ext[1];
        let mut cbb = s.jq[n + 1];
        if base != 1 {
            cbb += s.jq[n + base] + s.jq[base * n + 1] + s.jq[base * n + base];
        }
        let ft = DevicePoint::transition_frequency(gm, cbb);
        // An external collector resistor contributes to the diagonal.
        // Recover the intrinsic derivative by voltage translation invariance.
        let gds = if ext[0] == 0 {
            s.jf[0]
        } else {
            -s.jf[1..4].iter().sum::<f64>()
        };
        b.add_netlist_leakage(&mut s.jf);
        let nodes = ext.map(|i| b.nodes()[i]);
        let caps = TerminalCaps::new(
            ["c", "b", "e", "s"].map(String::from).into(),
            nodes.into(),
            CapLaw::Charge,
            &s.jf,
            s.jq,
            &ext,
        )?;
        let sign = b.polarity();
        Ok(DevicePoint {
            caps,
            ft,
            gm,
            gds,
            reversed: sign * (local[0] - local[2]) < 0.,
            drive: sign * (local[1] - local[2]),
            vov: None,
            headroom: -sign * (local[1] - local[0]),
        })
    }

    fn bjt_dc_stamp(&self, index: usize, x: &[f64]) -> Option<(&Bjt, Vec<f64>)> {
        let b = self.core.bjts.get(index)?;
        if x.len() != self.core.init.len() {
            return None;
        }
        check_bias(x, b.nodes()).ok()?;
        Some((b, stamp(b.as_ref(), x).jf))
    }

    /// Passive B-C, B-E and C-E conductances at the external pins, in
    /// siemens. Exclude netlist GMIN and any separately controlled channel.
    pub fn bjt_passive_branches(
        &self,
        index: usize,
        x: &[f64],
        controlled: bool,
    ) -> Option<[f64; 3]> {
        let (b, g) = self.bjt_dc_stamp(index, x)?;
        let n = b.nodes().len();
        let ext = b.external_pins();
        // Sum the base rows to cancel the internal Rb stamp and its bias
        // derivatives. Each off-diagonal then isolates one junction.
        let junction = |pin: usize| {
            let mut slope = -g[n + pin];
            if ext[1] != 1 {
                slope -= g[ext[1] * n + pin];
            }
            slope
        };
        let (bc, be) = (junction(0), junction(2));
        // The weaker intrinsic C-E transfer excludes gain in either
        // direction. The collector diagonal would also include B-C.
        let (ce, ec) = (-g[2], -g[2 * n]);
        if ![bc, be, ce, ec].into_iter().all(f64::is_finite) {
            return None;
        }
        let ce = if controlled { 0. } else { ce.min(ec).max(0.) };

        // Each star-delta step replaces one intrinsic vertex of the
        // triangle with its external pin. Both incident branches share
        // that contact, and their mutual path adds to the opposite edge.
        let eliminate = |pin: usize, a: f64, b: f64, opposite: f64| {
            let i = ext[pin];
            if i == pin {
                return Some((a, b, opposite));
            }
            let contact = g[i * n + i];
            let sum = contact + a + b;
            if !(contact > 0. && sum.is_finite()) {
                return None;
            }
            let pair = |x: f64, y: f64| x.min(y) * (x.max(y) / sum);
            Some((pair(contact, a), pair(contact, b), opposite + pair(a, b)))
        };
        let (bc, be, ce) = eliminate(1, bc.max(0.), be.max(0.), ce)?;
        let (bc, ce, be) = eliminate(0, bc, ce, be)?;
        let (be, ce, bc) = eliminate(2, be, ce, bc)?;
        let branches = [bc, be, ce];
        branches.into_iter().all(f64::is_finite).then_some(branches)
    }

    /// Small-signal base input with independent collector and emitter loads
    /// in siemens. Infinity denotes a clamped terminal. Exclude netlist GMIN.
    pub fn bjt_base_conductance(&self, index: usize, x: &[f64], loads: [f64; 2]) -> Option<f64> {
        let (b, mut g) = self.bjt_dc_stamp(index, x)?;
        let n = b.nodes().len();
        let [c, base, e, sub] = b.external_pins();
        let mut fixed = vec![base, sub];
        for (pin, load) in [c, e].into_iter().zip(loads) {
            if load.is_nan() || load < 0. {
                return None;
            }
            if load == f64::INFINITY || b.nodes()[pin] == b.nodes()[base] {
                fixed.push(pin);
            } else {
                g[pin * n + pin] += load;
            }
        }
        // Eliminate the loaded C/E rows together with the private access
        // nodes. Applying the terminal projection to G itself gives its
        // Schur complement, preserving gm in both directions of operation.
        let y = reduce(&g, g.clone(), &fixed).ok()?;
        // Pins sharing the base lead move together and their currents add.
        let mut input = 0.;
        for (&pin, row) in fixed.iter().zip(y.chunks_exact(fixed.len())) {
            if b.nodes()[pin] == b.nodes()[base] {
                for (&other, slope) in fixed.iter().zip(row) {
                    if b.nodes()[other] == b.nodes()[base] {
                        input += slope;
                    }
                }
            }
        }
        input.is_finite().then_some(input.max(0.))
    }

    pub(super) fn with_osdi_bias<T>(
        &self,
        index: usize,
        x: &[f64],
        sample: impl FnOnce(&mut zams_osdi::OsdiArena, &[f64]) -> zams_osdi::Result<T>,
    ) -> Result<T> {
        if x.len() != self.core.init.len() {
            return Err(error("OSDI bias dimension"));
        }
        let w = self.workspace.lock().unwrap();
        let mut pool = w
            .native
            .as_ref()
            .ok_or_else(|| error("no OSDI instances"))?
            .pool
            .lock()
            .unwrap();
        let a = pool
            .devices
            .get_mut(index)
            .ok_or_else(|| error("missing OSDI instance"))?;
        let local: Vec<_> = a
            .scatter()
            .local_to_external
            .iter()
            .map(|&i| x[i as usize])
            .collect();
        if local.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite OSDI bias"));
        }
        sample(a, &local).map_err(native_error)
    }

    /// Individual AC stamp with external pins separated, followed by private rows.
    pub fn osdi_pin_stamp(&self, index: usize, x: &[f64]) -> Result<zams_osdi::PinStamp> {
        self.with_osdi_bias(index, x, zams_osdi::OsdiArena::pin_stamp)
    }

    /// External D-S conductance at a frozen bias, including parallel copies.
    /// Prefer the reduced pin stamp because native gds can exclude RD/RS.
    pub fn osdi_channel_conductance(&self, index: usize, x: &[f64], time: f64) -> Result<f64> {
        let transfers = self
            .with_osdi_bias(index, x, |a, v| a.pin_stamp_at(v, time, 0.))
            .and_then(|s| {
                let g = Self::osdi_mos_g(&s)?;
                Ok((-g[2 * s.pins.len()], -g[2]))
            });
        if let Ok((sd, ds)) = transfers {
            // Only the weaker transfer excludes gm + gmb in both
            // orientations. Check both before min can hide a NaN.
            if sd.is_finite() && ds.is_finite() {
                return Ok(sd.min(ds));
            }
        }
        let gds = self
            .with_osdi_bias(index, x, |a, v| a.channel_gds(v, time))?
            .ok_or_else(|| error("missing OSDI channel conductance"))?
            * self.osdi_opvar_scale(index)?;
        gds.is_finite()
            .then_some(gds)
            .ok_or_else(|| error("non-finite OSDI channel conductance"))
    }

    /// The external drain row in physical pin order includes all parallel
    /// copies, even when the descriptor exports per-copy operating variables.
    pub fn osdi_mos_admittance(&self, index: usize, x: &[f64]) -> Result<(TerminalCaps, f64, f64)> {
        let s = self.osdi_pin_stamp(index, x)?;
        let g = Self::osdi_mos_g(&s)?;
        Ok((Self::osdi_pin_caps(s)?, g[1], g[0]))
    }

    fn osdi_mos_g(s: &zams_osdi::PinStamp) -> Result<Vec<f64>> {
        if !s
            .pins
            .iter()
            .take(4)
            .map(String::as_str)
            .eq(["d", "g", "s", "b"])
        {
            return Err(error("expected OSDI MOS terminals"));
        }
        // The same left and right responses used for C give the Schur
        // complement when applied to G. Tied terminals remain distinct.
        let ext: Vec<_> = (0..s.pins.len()).collect();
        reduce(&s.g, s.g.clone(), &ext)
    }

    pub fn osdi_caps(&self, index: usize, x: &[f64]) -> Result<TerminalCaps> {
        Self::osdi_pin_caps(self.osdi_pin_stamp(index, x)?)
    }

    fn osdi_pin_caps(s: zams_osdi::PinStamp) -> Result<TerminalCaps> {
        let nodes = s
            .nodes
            .into_iter()
            .map(|i| {
                if i == zams_osdi::abi::GROUND {
                    GROUND
                } else {
                    Node(i as usize)
                }
            })
            .collect();
        let ext: Vec<_> = (0..s.pins.len()).collect();
        TerminalCaps::new(s.pins, nodes, CapLaw::Charge, &s.g, s.c, &ext)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn only_undriven_integrals_have_zero_ac_response() -> Result<()> {
        let g = [0., 1., 0., 0.];
        let c = vec![2., 3., 0., 1.];
        assert_eq!(reduce(&g, c.clone(), &[0])?, [2.]);
        assert!(reduce(&[0., 1., 1., 0.], c, &[0]).is_err());
        assert!(reduce(&g, vec![2., 3., 1., 1.], &[0]).is_err());
        assert!(reduce(&[0., 1., 0., f64::NAN], vec![2., 3., 0., 1.], &[0]).is_err());
        Ok(())
    }

    #[test]
    fn terminal_indices_and_large_private_block() -> Result<()> {
        assert!(reduce(&[], vec![], &[])?.is_empty());
        assert!(reduce(&[0.; 4], vec![0.; 4], &[0]).is_err());
        assert!(reduce(&[0.; 4], vec![0.; 4], &[0, 0]).is_err());
        assert!(reduce(&[0.; 4], vec![0.; 4], &[2]).is_err());
        assert!(reduce(&[f64::NAN], vec![0.], &[0]).is_err());
        let mut g = [0.; 144];
        for i in 2..12 {
            g[i * 12 + i] = 1.;
        }
        g[2] = -1.;
        g[25] = -2.;
        let mut c = vec![0.; 144];
        c[26] = 3.;
        assert_eq!(reduce(&g, c, &[0, 1])?, [0., 6., 0., 0.]);
        Ok(())
    }

    #[test]
    fn pivot_and_first_order_cross_terms() -> Result<()> {
        // Gii=[[0,1],[2,3]], R=[1,2], L=[4,5].
        let g = [0., -10., -19., -2., 0., 1., -8., 2., 3.];
        let c = vec![1., 2., 3., 4., 5., 6., 7., 8., 9.];
        assert_eq!(
            reduce(&g, c, &[0])?,
            [1. + 2. + 6. + 4. * (4. + 5. + 12.) + 5. * (7. + 8. + 18.)]
        );
        assert!(responses(
            &mut [1., 0., 0., 2. * f64::EPSILON],
            &mut [0.; 2],
            &mut [0.; 2],
            1
        )
        .is_err());
        assert_eq!(
            reduce(&[0.], vec![-0.], &[0])?[0].to_bits(),
            (-0_f64).to_bits()
        );
        Ok(())
    }

    #[test]
    fn schur_equilibration_preserves_both_responses_and_rejects_rank_loss() -> Result<()> {
        // Changing the units of the first internal equation by 2^80
        // leaves both external admittance coefficients unchanged. Its
        // zero diagonal also forces a row interchange after scaling.
        let h = 2_f64.powi(80);
        let g = [0., -10., -19., -2. * h, 0., h, -8., 2., 3.];
        let c = vec![1., 2., 3., 4. * h, 5. * h, 6. * h, 7., 8., 9.];
        // [1,4/h,5] C [1,1,2]^T.
        let result = reduce(&g, c.clone(), &[0])?[0];
        assert!((result - (9. + 4. * 21. + 5. * 33.)).abs() < 1e-12);
        for delta in [0., f64::EPSILON] {
            let g = [0., 1., 2., 1., h, h, 2., 1., 1. + delta];
            assert!(reduce(&g, c.clone(), &[0]).is_err());
        }
        Ok(())
    }

    #[test]
    fn physical_charge_derivatives() -> Result<()> {
        for sign in [1., -1.] {
            for reverse in [true, false] {
                let mut m = Mos1::new(
                    if sign > 0. {
                        crate::MosType::Nmos
                    } else {
                        crate::MosType::Pmos
                    },
                    Node(0),
                    Node(1),
                    Node(2),
                    Node(3),
                );
                m.multiplier = 3.;
                m.l = 1e-6;
                m.w = 5e-6;
                m.cox = 0.003;
                let mut x = [1.2 * sign, 1.1 * sign, 0., 0.];
                if reverse {
                    x.swap(0, 2);
                }
                compare(&m, x, 2e-21, 0.);
            }
            let mut model = crate::BjtModel::default();
            for (key, value) in [("tf", 1e-9), ("cje", 1e-12), ("cjc", 1e-12), ("xcjc", 0.3)] {
                model.set(key, value)?;
            }
            let b = Bjt::new(
                if sign > 0. {
                    crate::BjtType::Npn
                } else {
                    crate::BjtType::Pnp
                },
                [Node(0), Node(1), Node(2), Node(3)],
                model,
                300.15,
            )?
            .parallel(2.)?;
            compare(&b, [sign, 0.65 * sign, 0., 0.], 1e-21, 1e-7);
        }
        Ok(())
    }
    fn compare(dev: &dyn DeviceEval, x: [f64; 4], abs: f64, rel: f64) {
        let s = stamp(dev, &x);
        let h = 1e-6;
        for j in 0..4 {
            let at = |dv| {
                let mut v = x;
                v[j] += dv;
                stamp(dev, &v).q
            };
            for (i, (a, b)) in at(h).into_iter().zip(at(-h)).enumerate() {
                let fd = (a - b) / (2. * h);
                let actual = s.jq[i * 4 + j];
                assert!(
                    (actual - fd).abs() <= abs + rel * actual.abs(),
                    "{i} {j} {actual:e} {fd:e}"
                );
            }
        }
    }
}
