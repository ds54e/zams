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

// Factor Gii once. Apply the same pivots in reverse for the left response,
// so both solves use the original infinity norm and the same rank decision.
fn responses(mut a: Vec<f64>, r: &mut [f64], lt: &mut [f64], p: usize) -> Result<()> {
    let n = a.len().isqrt();
    let norm = a
        .chunks_exact(n)
        .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
        .fold(0., f64::max);
    let tol = n as f64 * f64::EPSILON * norm;
    let mut pivots = Vec::with_capacity(n);
    for k in 0..n {
        let pivot = (k..n)
            .max_by(|&i, &j| a[i * n + k].abs().total_cmp(&a[j * n + k].abs()))
            .unwrap();
        let d = a[pivot * n + k];
        if !d.is_finite() || d.abs() <= tol {
            return Err(error("singular internal conductance in Schur1 reduction"));
        }
        pivots.push(pivot);
        for j in 0..n {
            a.swap(k * n + j, pivot * n + j);
        }
        for j in 0..p {
            r.swap(k * p + j, pivot * p + j);
        }
        for i in k + 1..n {
            a[i * n + k] /= d;
            for j in k + 1..n {
                a[i * n + j] -= a[i * n + k] * a[k * n + j];
            }
        }
    }
    for i in 0..n {
        for j in 0..p {
            for k in 0..i {
                r[i * p + j] -= a[i * n + k] * r[k * p + j];
                lt[i * p + j] -= a[k * n + i] * lt[k * p + j];
            }
            lt[i * p + j] /= a[i * n + i];
        }
    }
    for i in (0..n).rev() {
        for j in 0..p {
            for k in i + 1..n {
                r[i * p + j] -= a[i * n + k] * r[k * p + j];
                lt[i * p + j] -= a[k * n + i] * lt[k * p + j];
            }
            r[i * p + j] /= a[i * n + i];
        }
    }
    for (i, pivot) in pivots.into_iter().enumerate().rev() {
        for j in 0..p {
            lt.swap(i * p + j, pivot * p + j);
        }
    }
    Ok(())
}

fn reduce(g: &[f64], c: Vec<f64>, ext: &[usize]) -> Result<Vec<f64>> {
    let n = g.len().isqrt();
    let p = ext.len();
    if n == p {
        return Ok(c);
    }
    let internal: Vec<_> = (0..n).filter(|i| !ext.contains(i)).collect();
    // R = -Gii^-1 Gie, L^T = -Gii^-T Gei^T. G need not be symmetric.
    let (mut a, mut r, mut lt) = (vec![], vec![], vec![]);
    for &i in &internal {
        a.extend(internal.iter().map(|&j| g[i * n + j]));
        r.extend(ext.iter().map(|&j| -g[i * n + j]));
        lt.extend(ext.iter().map(|&j| -g[j * n + i]));
    }
    responses(a, &mut r, &mut lt, p)?;
    // Contract [I L] C [I; R], including the private/private storage.
    let mut cr = vec![0.; n * p];
    for i in 0..n {
        for (j, &col) in ext.iter().enumerate() {
            cr[i * p + j] = c[i * n + col];
            for (k, &v) in internal.iter().enumerate() {
                cr[i * p + j] += c[i * n + v] * r[k * p + j];
            }
        }
    }
    let mut out = vec![0.; p * p];
    for (i, &row) in ext.iter().enumerate() {
        for j in 0..p {
            out[i * p + j] = cr[row * p + j];
            for (k, &v) in internal.iter().enumerate() {
                out[i * p + j] += lt[k * p + i] * cr[v * p + j];
            }
        }
    }
    Ok(out)
}

#[derive(Debug)]
pub struct DevicePoint {
    pub caps: TerminalCaps,
    pub gm: f64,
    pub gds: f64,
    pub reversed: bool,
    pub drive: f64,
    pub vov: Option<f64>,
    pub headroom: f64,
}

pub(super) fn stamp(dev: &dyn DeviceEval, x: &[f64]) -> LocalStamp {
    stamp_at(dev, x, 0.)
}

fn stamp_at(dev: &dyn DeviceEval, x: &[f64], time: f64) -> LocalStamp {
    let mut out = LocalStamp::default();
    evaluate(
        dev,
        time,
        x,
        EvalMode {
            analysis: Analysis::Ac,
            ..EvalMode::SAMPLE
        },
        &mut vec![],
        &mut out,
    );
    out
}

impl CircuitBuilder {
    /// Identify a charge law for terminal inspection. The first `ports`
    /// local entries are plates and controls, followed by private equations.
    pub fn record_charge_device(&mut self, name: &str, index: usize, ports: usize) {
        self.charge_devices.push((name.to_owned(), index, ports));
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
        let caps = move |index: usize, ports: usize| {
            let dev = self
                .core
                .devices
                .get(index)
                .ok_or_else(|| error("missing charge device"))?;
            let dev = dev.0.as_ref();
            if x.len() != self.core.init.len() || ports < 2 || ports > dev.nodes().len() {
                return Err(error("invalid charge device dimensions"));
            }
            if !dev.has_nonlinear_charge() {
                return Err(error("prescribed derivative has no charge stamp"));
            }
            let s = stamp_at(dev, x, time);
            let ext: Vec<_> = (0..ports).collect();
            TerminalCaps::new(
                ext.iter().map(|i| i.to_string()).collect(),
                dev.nodes()[..ports].to_vec(),
                CapLaw::Charge,
                &s.jf,
                s.jq,
                &ext,
            )
        };
        self.core
            .charge_devices
            .iter()
            .map(move |(name, index, ports)| (name.as_str(), caps(*index, *ports)))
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
                let c = d
                    .charge_device
                    .map_or(0., |j| stamp(self.core.devices[j].0.as_ref(), x).jq[0]);
                let g = d.operating_point(x).2;
                external(d.p, d.n, d.series_resistor, g, c + d.gmin_cap)
            }
            DiodeInstance::Foundry {
                junctions,
                resistors,
                gmin_caps,
                ..
            } => {
                // Sum intrinsic stamps before eliminating a shared junction.
                let mut paths = BTreeMap::new();
                for (j, &gmin_cap) in junctions.clone().zip(gmin_caps) {
                    let dev = self.core.devices[j].0.as_ref();
                    let s = stamp(dev, x);
                    let key = (dev.nodes()[0], dev.nodes()[1]);
                    let (g, c) = paths.entry(key).or_insert((0., 0.));
                    *g += s.jf[0];
                    *c += s.jq[0] + gmin_cap;
                }
                let mut nodes = [GROUND; 2];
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

    /// Includes anonymous front-end instances in assembly order. Their
    /// sensitivity labels need not match the public hierarchy paths.
    pub fn mos1_points<'a>(
        &'a self,
        x: &'a [f64],
    ) -> impl Iterator<Item = Result<DevicePoint>> + 'a {
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .filter_map(move |(_, device)| {
                let sens::Device::Mos1(m, gate, parts) = device else {
                    return None;
                };
                Some(self.mos1_point(m, gate.as_deref(), parts, x))
            })
    }

    fn mos1_point(
        &self,
        m: &Mos1,
        gate: Option<&MeyerGate>,
        parts: &sens::Mos1Stamps,
        x: &[f64],
    ) -> Result<DevicePoint> {
        if x.len() != self.core.init.len() {
            return Err(error("MOS1 bias dimension"));
        }
        let bias = m.terminals.map(|node| voltage(x, node));
        let (d, drive, u, vds) = m.op_bias(&bias);
        let channel = stamp(m, x);
        let gm = channel.jf[4 * d + 1];
        let gds = channel.jf[4 * d + d];
        let n = 4 + parts.series.len() + if gate.is_some() { 3 } else { 0 };
        let mut g = vec![0.; n * n];
        let mut c = vec![0.; n * n];
        let mut ext = [0, 1, 2, 3];
        let mut nodes = m.terminals;
        for (offset, index) in parts.series.clone().enumerate() {
            let (outer, inner, res) = self.core.resistors[index];
            let i = if inner == nodes[0] { 0 } else { 2 };
            let j = n - 1 - offset;
            ext[i] = j;
            nodes[i] = outer;
            for (r, k, s) in [(i, i, 1.), (j, j, 1.), (i, j, -1.), (j, i, -1.)] {
                g[r * n + k] += s / res;
            }
        }
        // Copy the raw stamp, preserving even signed zero in the no-reduction path.
        for i in 0..4 {
            c[i * n..i * n + 4].copy_from_slice(&channel.jq[i * 4..i * 4 + 4]);
            for j in 0..4 {
                g[i * n + j] += channel.jf[i * 4 + j];
            }
        }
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
            add(stamp(gate, x), &[0, 1, 2, 3, 4, 5, 6]);
        }
        for i in 0..parts.junctions {
            let dev = &self.core.devices[parts.channel - parts.junctions + i].0;
            let pin = if i < parts.drain_junctions { 0 } else { 2 };
            let order = if m.kind == crate::MosType::Pmos {
                [pin, 3]
            } else {
                [3, pin]
            };
            add(stamp(dev.as_ref(), x), &order);
        }
        let law = if gate.is_some() || m.xqc > 0.5 {
            CapLaw::Meyer
        } else {
            CapLaw::Charge
        };
        let caps = TerminalCaps::new(
            ["d", "g", "s", "b"].map(String::from).into(),
            nodes.into(),
            law,
            &g,
            c,
            &ext,
        )?;
        Ok(DevicePoint {
            caps,
            gm,
            gds,
            reversed: d == 2,
            drive,
            vov: Some(u),
            headroom: vds - u.max(0.),
        })
    }

    pub fn bjt_point(&self, index: usize, x: &[f64]) -> Result<DevicePoint> {
        if x.len() != self.core.init.len() {
            return Err(error("BJT bias dimension"));
        }
        let b = self
            .core
            .bjts
            .get(index)
            .ok_or_else(|| error("missing BJT"))?;
        let local = terminal_bias(b.as_ref(), x);
        let mut s = stamp(b.as_ref(), x);
        let gm = s.jf[1];
        let ext = b.external_pins();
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
            gm,
            gds,
            reversed: sign * (local[0] - local[2]) < 0.,
            drive: sign * (local[1] - local[2]),
            vov: None,
            headroom: -sign * (local[1] - local[0]),
        })
    }

    pub fn osdi_caps(&self, index: usize, x: &[f64]) -> Result<TerminalCaps> {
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
        let s = a.pin_stamp(&local).map_err(native_error)?;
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
    fn pivot_and_first_order_cross_terms() -> Result<()> {
        // Gii=[[0,1],[2,3]], R=[1,2], L=[4,5].
        let g = [0., -10., -19., -2., 0., 1., -8., 2., 3.];
        let c = vec![1., 2., 3., 4., 5., 6., 7., 8., 9.];
        assert_eq!(
            reduce(&g, c, &[0])?,
            [1. + 2. + 6. + 4. * (4. + 5. + 12.) + 5. * (7. + 8. + 18.)]
        );
        assert!(responses(
            vec![1., 0., 0., 2. * f64::EPSILON],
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
