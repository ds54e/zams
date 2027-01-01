//! Endpoint-fit static linearity of voltage-output DACs.
//!
//! Each code starts from the same cold circuit. One solve of Jᵀλ = e_out
//! gives dV/dp = -λᵀ F_p for every physical parameter at that code. All
//! endpoint, adjacent-code and independent mismatch calculations use those
//! same rows. The number of adjoint solves is independent of parameter count.
//!
//! Supply one column per independent digital drive, in ascending code order.
//! Binary, complementary and thermometer patterns need no changes to the
//! circuit topology. Keep analog references, loads and bias sources in the
//! template. A differential output uses the same single adjoint as a grounded one.

use crate::{
    adjoint::factor, checkpoint_sens::MosPartial, error, linear::Backend, voltage,
    ActiveStampSummary, BranchPool, Circuit, DcMismatchParameter, LocalStamp, Node, Result, GROUND,
};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicUsize, Ordering};

mod portable_sha {
    include!("../../zams-cli/src/portable_sha.rs");
}

/// One named independent DC source, in per-copy V or A.
#[derive(Clone, Copy, Debug)]
pub struct CodeDrive<'a> {
    pub source: &'a str,
    pub levels: &'a [f64],
}

/// A flattened physical coordinate with independent, absolute one-sigma
/// mismatch in its native units. For Pelgrom VTO use A_vt / sqrt(W L).
/// Names are case insensitive. Use the resistor or DC source name, or a
/// MOS1 instance with .w, .l, .vto (signed), .kp or .lambda. MOS parameters
/// refer to the operating-temperature model. Drive columns are held fixed.
#[derive(Clone, Debug, PartialEq)]
pub struct Parameter {
    pub name: String,
    pub sigma: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct ConverterSweep<'a> {
    pub bits: u32,
    pub output: (Node, Node),
    pub drives: &'a [CodeDrive<'a>],
    pub parameters: &'a [Parameter],
    /// Absolute tolerance in endpoint-fitted LSBs.
    pub tie_tol: f64,
}

/// All gradient columns follow the requested physical parameter order.
#[derive(Clone, Debug, PartialEq)]
pub struct Metric {
    pub value: f64,
    pub gradient: Vec<f64>,
}

#[derive(Debug, PartialEq)]
pub struct CodeMetrics {
    pub voltage: Metric,
    pub inl: Metric,
    /// Step from the previous code. Absent only at code zero.
    pub dnl: Option<Metric>,
    /// First-order standard deviation in LSBs.
    pub sigma_inl: f64,
}

/// A signed branch of the absolute maximum. At zero both signs are active.
#[derive(Debug, PartialEq)]
pub struct ActiveCode {
    pub code: usize,
    pub sign: i8,
    pub gradient: Vec<f64>,
}

#[derive(Debug, PartialEq)]
pub struct WorstError {
    pub magnitude: f64,
    /// First exact maximizer, independent of the tie tolerance.
    pub code: usize,
    /// In code order. The exact ties generate the Clarke subdifferential
    /// by convex hull. A positive tolerance also includes nearby branches.
    pub active: Vec<ActiveCode>,
}

#[derive(Debug, PartialEq)]
pub struct Contribution {
    pub parameter: usize,
    /// Signed change in LSBs for a one-sigma increase.
    pub sensitivity: f64,
    pub variance: f64,
}

#[derive(Debug, PartialEq)]
pub struct ConverterReport {
    pub parameters: Vec<Parameter>,
    pub offset: Metric,
    /// Endpoint span in volts, V(M) - V(0).
    pub full_scale: Metric,
    /// Endpoint gain in volts per code.
    pub lsb: Metric,
    pub codes: Vec<CodeMetrics>,
    pub worst_inl: WorstError,
    pub worst_dnl: WorstError,
    pub min_dnl: f64,
    pub non_monotonic: bool,
    /// First code with the largest sigma, which may differ from worst_inl.code.
    pub worst_sigma_code: usize,
    /// Variance contributions at worst_sigma_code, largest first.
    pub sigma_ranking: Vec<Contribution>,
    /// Variance contributions at worst_inl.code, largest first.
    pub inl_ranking: Vec<Contribution>,
    pub transpose_solves: usize,
}

// Compile the local MOS partials once. Linear cards use the solver's
// original residual stamps, including stiff KVL resistors and source signs.
enum Partial {
    Mos([Node; 4], Box<MosPartial>),
    Linear(DcMismatchParameter),
}

impl ConverterSweep<'_> {
    fn validate(&self, circuit: &Circuit) -> Result<(usize, Vec<Partial>)> {
        let count = 1usize
            .checked_shl(self.bits)
            .filter(|&n| n > 1)
            .ok_or_else(|| error("invalid converter bit count"))?;
        if self.drives.is_empty()
            || self.parameters.is_empty()
            || !self.tie_tol.is_finite()
            || self.tie_tol < 0.
        {
            return Err(error(
                "invalid converter drives, parameters or tie tolerance",
            ));
        }
        let (p, n) = self.output;
        if p == n
            || [p, n]
                .iter()
                .any(|&v| v != GROUND && !circuit.named_voltages().any(|(_, node)| node == v))
        {
            return Err(error("invalid converter voltage output"));
        }
        circuit.check_wire_adjoint()?;
        let mut transistors = BTreeMap::new();
        for (name, model) in circuit.transient_mos1_names().zip(circuit.mos_models()) {
            if transistors
                .insert(name.to_ascii_lowercase(), model)
                .is_some()
            {
                return Err(error(format!("ambiguous converter MOS1 instance {name}")));
            }
        }
        let active = circuit.passive_linear_decomposition().active;
        let supported = ActiveStampSummary {
            // The private Meyer rates vanish at DC. Count their stamps
            // while keeping the channel as the sole DC derivative.
            devices: transistors.len() + circuit.meyer_gates().count(),
            voltage_sources: active.voltage_sources,
            current_sources: active.current_sources,
            controlled_sources: active.controlled_sources,
            ..Default::default()
        };
        if active != supported || circuit.traits().smooth_src {
            return Err(error(
                "unsupported converter device, expected MOS1, RC and linear sources",
            ));
        }
        let sources: BTreeSet<_> = circuit
            .xf_drives()
            .0
            .into_iter()
            .map(|source| match source {
                crate::XfSource::Current(name) | crate::XfSource::Voltage(name) => Ok(name),
                crate::XfSource::RfPort(_) => Err(error("unsupported converter RF port")),
            })
            .collect::<Result<_>>()?;
        let mut names = BTreeSet::new();
        for drive in self.drives {
            if drive.levels.len() != count {
                return Err(error(format!(
                    "missing or extra codes for {}",
                    drive.source
                )));
            }
            let key = drive.source.to_ascii_lowercase();
            if !sources.contains(&key)
                || !names.insert(key)
                || drive.levels.iter().any(|x| !x.is_finite())
            {
                return Err(error(format!(
                    "invalid or duplicate converter drive {}",
                    drive.source
                )));
            }
        }
        let resistors: BTreeSet<_> = circuit
            .named_resistor_noise()
            .map(|(name, _)| name.to_ascii_lowercase())
            .collect();
        let mut partials = Vec::with_capacity(self.parameters.len());
        for param in self.parameters {
            let mut key = param.name.to_ascii_lowercase();
            let unsupported = || {
                error(format!(
                    "unknown or unsupported converter parameter {}",
                    param.name
                ))
            };
            if !param.sigma.is_finite() || param.sigma <= 0. {
                return Err(error(format!("invalid converter sigma for {key}")));
            }
            if let Some(base) = key.strip_suffix(".dc") {
                if sources.contains(base) {
                    if sources.contains(&key) || resistors.contains(&key) {
                        return Err(error(format!("ambiguous converter parameter {key}")));
                    }
                    key.truncate(base.len());
                }
            }
            let partial = if resistors.contains(&key) || sources.contains(&key) {
                Partial::Linear(DcMismatchParameter::Primitive(key.clone()))
            } else {
                let (name, axis) = key.rsplit_once('.').ok_or_else(unsupported)?;
                let mos = transistors.get(name).ok_or_else(unsupported)?;
                let axis = match axis {
                    "w" | "l" | "kp" | "lambda" => axis,
                    "vto" | "vth0" => "vto",
                    _ => return Err(unsupported()),
                };
                let partial = MosPartial::new(mos, None, axis, 1.).ok_or_else(unsupported)?;
                key = format!("{name}.{axis}");
                Partial::Mos(mos.terminals, Box::new(partial))
            };
            if !names.insert(key) {
                return Err(error("duplicate converter parameter or digital drive"));
            }
            partials.push(partial);
        }
        Ok((count, partials))
    }

    /// Run independent cold DC points in parallel and reduce in code order.
    /// No operating point, pivot history or branch state is shared across codes.
    pub fn analyze(&self, circuit: &Circuit, workers: usize) -> Result<ConverterReport> {
        let (count, partials) = self.validate(circuit)?;
        let solves = AtomicUsize::new(0);
        let rows = BranchPool::map_sweep(
            count,
            workers,
            || Ok(Vec::with_capacity(self.drives.len())),
            |edits, k| {
                edits.clear();
                edits.extend(self.drives.iter().map(|d| (d.source, d.levels[k])));
                let mut point = circuit.sweep_worker(edits, &[])?;
                point.set_osdi_workers(1);
                code_adjoint(&mut point, self.output, &partials, &solves)
                    .map_err(|e| error(format!("converter code {k}: {e}")))
            },
        )?;
        self.fit(rows, solves.into_inner())
    }
}

fn code_adjoint(
    point: &mut Circuit,
    (p, n): (Node, Node),
    partials: &[Partial],
    solves: &AtomicUsize,
) -> Result<Metric> {
    let x = point.operating_point(None, None, &Backend::Auto)?;
    let (jacobian, _) = point.jacobians(0., &x)?;
    let mut selector = vec![0.; x.len()];
    for (node, sign) in [(p, 1.), (n, -1.)] {
        if node != GROUND {
            selector[node.0] = sign;
        }
    }
    let mut lambda = selector.clone();
    let lu = factor(&jacobian)?;
    lu.solve_transpose(&mut lambda, &mut vec![0.; x.len()]);
    solves.fetch_add(1, Ordering::Relaxed);
    if jacobian.transpose()?.backward_error(&lambda, &selector) > 1e-12 {
        return Err(error("converter transpose residual too large"));
    }

    // Contract -λ with the DC residual only. Zero charge weight removes
    // storage terms even for a MOS with intrinsic and overlap charge.
    let weights: Vec<_> = lambda.iter().map(|&l| (-l, 0.)).collect();
    let mut stamp = LocalStamp::default();
    let mut gradient = Vec::with_capacity(partials.len());
    for partial in partials {
        gradient.push(match partial {
            Partial::Linear(param) => {
                point
                    .transient_derivative(
                        param,
                        std::iter::once((0., x.as_slice(), 0, weights.as_slice())),
                    )?
                    .derivative
            }
            Partial::Mos(nodes, axis) => {
                axis.evaluate(0., &x, 0, &mut stamp);
                nodes
                    .iter()
                    .zip(&stamp.f)
                    .map(|(&node, &df)| -voltage(&lambda, point.residual_row(node)) * df)
                    .sum()
            }
        });
    }
    Metric::checked(voltage(&x, p) - voltage(&x, n), gradient)
}

impl Metric {
    fn checked(value: f64, gradient: Vec<f64>) -> Result<Self> {
        if !value.is_finite() || gradient.iter().any(|g| !g.is_finite()) {
            return Err(error("non-finite converter metric or derivative"));
        }
        Ok(Self { value, gradient })
    }

    fn difference(&self, base: &Self) -> Result<Self> {
        Self::checked(
            self.value - base.value,
            self.gradient
                .iter()
                .zip(&base.gradient)
                .map(|(x, b)| x - b)
                .collect(),
        )
    }

    // For r = (Vb - Va) / LSB, dr = (dVb - dVa - r dLSB) / LSB.
    // The integer ideal step is subtracted only after using the full ratio.
    fn error_lsb(&self, base: &Self, lsb: &Self, ideal: f64) -> Result<Self> {
        let ratio = (self.value - base.value) / lsb.value;
        let gradient = self
            .gradient
            .iter()
            .zip(&base.gradient)
            .zip(&lsb.gradient)
            .map(|((&b, &a), &dl)| (-ratio).mul_add(dl, b - a) / lsb.value)
            .collect();
        Self::checked(ratio - ideal, gradient)
    }
}

fn worst<'a>(metrics: impl Iterator<Item = (usize, &'a Metric)> + Clone, tol: f64) -> WorstError {
    let (mut code, mut magnitude) = (0, -1.);
    for (k, m) in metrics.clone() {
        if m.value.abs() > magnitude {
            (code, magnitude) = (k, m.value.abs());
        }
    }
    let mut active = Vec::new();
    for (code, m) in metrics {
        if magnitude - m.value.abs() <= tol {
            for sign in [-1, 1] {
                if m.value * f64::from(sign) >= 0. {
                    active.push(ActiveCode {
                        code,
                        sign,
                        gradient: m.gradient.iter().map(|g| g * f64::from(sign)).collect(),
                    });
                }
            }
        }
    }
    WorstError {
        code,
        magnitude,
        active,
    }
}

impl ConverterSweep<'_> {
    fn fit(&self, rows: Vec<Metric>, transpose_solves: usize) -> Result<ConverterReport> {
        let end = rows.len() - 1;
        let offset = rows[0].clone();
        let full_scale = rows[end].difference(&offset)?;
        let lsb = Metric::checked(
            full_scale.value / end as f64,
            full_scale.gradient.iter().map(|g| g / end as f64).collect(),
        )?;
        if lsb.value <= 0. {
            return Err(error("converter endpoint LSB must be positive"));
        }
        let mut codes: Vec<CodeMetrics> = Vec::with_capacity(rows.len());
        let mut min_dnl = f64::INFINITY;
        let mut worst_sigma_code = 0;
        for (k, voltage) in rows.into_iter().enumerate() {
            // Endpoint INL is identically zero, including its derivative.
            let inl = if k == 0 || k == end {
                Metric {
                    value: 0.,
                    gradient: vec![0.; self.parameters.len()],
                }
            } else {
                voltage.error_lsb(&offset, &lsb, k as f64)?
            };
            let dnl = if let Some(previous) = codes.last() {
                let step = voltage.error_lsb(&previous.voltage, &lsb, 1.)?;
                min_dnl = min_dnl.min(step.value);
                Some(step)
            } else {
                None
            };
            let sigma_inl = inl
                .gradient
                .iter()
                .zip(self.parameters)
                .fold(0_f64, |norm, (g, p)| norm.hypot(g * p.sigma));
            if !sigma_inl.is_finite() {
                return Err(error("non-finite converter mismatch sigma"));
            }
            if k > 0 && sigma_inl > codes[worst_sigma_code].sigma_inl {
                worst_sigma_code = k;
            }
            codes.push(CodeMetrics {
                voltage,
                inl,
                dnl,
                sigma_inl,
            });
        }
        let worst_inl = worst(
            codes.iter().enumerate().map(|(k, c)| (k, &c.inl)),
            self.tie_tol,
        );
        let worst_dnl = worst(
            codes
                .iter()
                .enumerate()
                .filter_map(|(k, c)| c.dnl.as_ref().map(|step| (k, step))),
            self.tie_tol,
        );
        let ranking = |code: usize| -> Result<Vec<Contribution>> {
            let mut list = Vec::with_capacity(self.parameters.len());
            for (parameter, (g, p)) in codes[code]
                .inl
                .gradient
                .iter()
                .zip(self.parameters)
                .enumerate()
            {
                let sensitivity = g * p.sigma;
                let variance = sensitivity * sensitivity;
                if !variance.is_finite() {
                    return Err(error("non-finite converter variance contribution"));
                }
                list.push(Contribution {
                    parameter,
                    sensitivity,
                    variance,
                });
            }
            // Stable ties retain request order.
            list.sort_by(|a, b| b.variance.total_cmp(&a.variance));
            Ok(list)
        };
        Ok(ConverterReport {
            parameters: self.parameters.to_vec(),
            offset,
            full_scale,
            lsb,
            sigma_ranking: ranking(worst_sigma_code)?,
            inl_ranking: ranking(worst_inl.code)?,
            codes,
            worst_inl,
            worst_dnl,
            min_dnl,
            non_monotonic: min_dnl < -1.,
            worst_sigma_code,
            transpose_solves,
        })
    }
}

impl ConverterReport {
    /// Fractional endpoint gain error relative to a fixed ideal V/code.
    pub fn gain_error(&self, ideal_lsb: f64) -> Result<Metric> {
        if !ideal_lsb.is_finite() || ideal_lsb <= 0. {
            return Err(error("invalid ideal converter LSB"));
        }
        Metric::checked(
            self.lsb.value / ideal_lsb - 1.,
            self.lsb.gradient.iter().map(|g| g / ideal_lsb).collect(),
        )
    }

    /// Canonical SHA-256 over the report, preserving signed zero and excluding
    /// worker count. Indices and lengths are little-endian u64 on every host.
    pub fn sha256(&self) -> String {
        portable_sha::hex(&portable_sha::sha256_bytes(&self.canonical_bytes()))
    }

    fn canonical_bytes(&self) -> Vec<u8> {
        fn index(buf: &mut Vec<u8>, i: usize) {
            buf.extend((i as u64).to_le_bytes());
        }
        fn numbers(buf: &mut Vec<u8>, xs: &[f64]) {
            index(buf, xs.len());
            buf.extend(xs.iter().flat_map(|x| x.to_le_bytes()));
        }
        fn metric(buf: &mut Vec<u8>, m: &Metric) {
            buf.extend(m.value.to_le_bytes());
            numbers(buf, &m.gradient);
        }
        let mut bytes = b"zams.converter_adjoint/1".to_vec();
        let b = &mut bytes;
        index(b, self.parameters.len());
        for p in &self.parameters {
            index(b, p.name.len());
            b.extend(p.name.as_bytes());
            b.extend(p.sigma.to_le_bytes());
        }
        for m in [&self.offset, &self.full_scale, &self.lsb] {
            metric(b, m);
        }
        index(b, self.codes.len());
        for c in &self.codes {
            metric(b, &c.voltage);
            metric(b, &c.inl);
            b.push(u8::from(c.dnl.is_some()));
            if let Some(step) = &c.dnl {
                metric(b, step);
            }
            b.extend(c.sigma_inl.to_le_bytes());
        }
        for w in [&self.worst_inl, &self.worst_dnl] {
            index(b, w.code);
            b.extend(w.magnitude.to_le_bytes());
            index(b, w.active.len());
            for a in &w.active {
                index(b, a.code);
                b.push(a.sign as u8);
                numbers(b, &a.gradient);
            }
        }
        b.extend(self.min_dnl.to_le_bytes());
        b.push(u8::from(self.non_monotonic));
        index(b, self.worst_sigma_code);
        for ranking in [&self.sigma_ranking, &self.inl_ranking] {
            index(b, ranking.len());
            for c in ranking {
                index(b, c.parameter);
                b.extend(c.sensitivity.to_le_bytes());
                b.extend(c.variance.to_le_bytes());
            }
        }
        index(b, self.transpose_solves);
        bytes
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Mos1, MosType, Source};

    const BITS: usize = 5;
    const COUNT: usize = 1 << BITS;
    const GATES: [&str; BITS] = ["v0", "v1", "v2", "v3", "v4"];
    const IDEAL: f64 = 1.6 / COUNT as f64;

    fn gate(bit: usize, code: usize) -> f64 {
        if code & (1 << bit) == 0 {
            1.8
        } else {
            0.
        }
    }

    struct Ladder {
        circuit: Circuit,
        output: Node,
        values: Vec<(String, f64)>,
    }

    // LSB at tap 0, MSB at tap 4. Each 2R leg goes to the common drains
    // of an actual complementary pair. The two load resistors terminate
    // the output at a finite Thevenin voltage even at code zero.
    fn ladder(code: usize, change: Option<(&str, f64)>) -> Result<Ladder> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-17, 1e-13)?;
        let mut values = Vec::new();
        let mut value = |name: &str, nominal: f64| {
            values.push((name.to_owned(), nominal));
            change.filter(|c| c.0 == name).map_or(nominal, |c| c.1)
        };
        let supply = b.node("ref");
        b.named_voltage(
            "vref",
            supply,
            GROUND,
            Source::Dc(value("vref", 1.6)),
            Default::default(),
        )?;
        let tap: [Node; BITS] = std::array::from_fn(|i| b.node(&format!("tap{i}")));
        let drain: [Node; BITS] = std::array::from_fn(|i| b.node(&format!("d{i}")));
        let output = tap[BITS - 1];
        let mut resistor = |name: &str, p, n, r| {
            b.resistor(p, n, value(name, r));
            b.record_sens_primitive(name, 'r', None);
        };
        resistor("rterm", tap[0], GROUND, 2000.);
        resistor("rload", output, GROUND, 3100.);
        resistor("rbias", supply, output, 4700.);
        for (i, &r) in [1991., 2025., 2004., 1980., 2016.].iter().enumerate() {
            resistor(&format!("rleg{i}"), tap[i], drain[i], r);
            if i > 0 {
                resistor(&format!("rlink{i}"), tap[i - 1], tap[i], 1000.);
            }
        }
        for (i, drive) in GATES.iter().enumerate() {
            let g = b.node(&format!("g{i}"));
            b.named_voltage(
                drive,
                g,
                GROUND,
                Source::Dc(gate(i, code)),
                Default::default(),
            )?;
            for (kind, prefix, rail, w, vto, kp) in [
                (MosType::Nmos, "mn", GROUND, 8e-6, 0.43, 143e-6),
                (MosType::Pmos, "mp", supply, 14e-6, -0.46, 89e-6),
            ] {
                let name = format!("{prefix}{i}");
                let mut m = Mos1::new(kind, drain[i], g, rail, rail);
                m.w = value(&format!("{name}.w"), w * (1. + 0.018 * i as f64));
                m.l = value(&format!("{name}.l"), 1e-6);
                m.vth = value(&format!("{name}.vto"), vto).abs();
                m.kp = value(&format!("{name}.kp"), kp);
                m.lambda = value(&format!("{name}.lambda"), 0.18);
                b.named_mos1(&name, m);
            }
        }
        Ok(Ladder {
            circuit: b.build()?,
            output,
            values,
        })
    }

    fn sweep(ladder: &Ladder, n: usize, workers: usize) -> Result<ConverterReport> {
        let levels: [[f64; COUNT]; BITS] =
            std::array::from_fn(|bit| std::array::from_fn(|k| gate(bit, k)));
        let drives: [CodeDrive; BITS] = std::array::from_fn(|i| CodeDrive {
            source: GATES[i],
            levels: &levels[i],
        });
        let parameters: Vec<_> = ladder
            .values
            .iter()
            .take(n)
            .map(|(name, nominal)| {
                let sigma = if let Some(device) = name.strip_suffix(".vto") {
                    let mos = ladder.circuit.mos1_instance(device).unwrap();
                    // 3 mV um threshold mismatch coefficient.
                    3e-9 / (mos.w * mos.l).sqrt()
                } else {
                    nominal.abs() * 0.01
                };
                Parameter {
                    name: name.clone(),
                    sigma,
                }
            })
            .collect();
        ConverterSweep {
            bits: BITS as u32,
            output: (ladder.output, GROUND),
            drives: &drives,
            parameters: &parameters,
            tie_tol: 1e-11,
        }
        .analyze(&ladder.circuit, workers)
    }

    // Independent primal-only oracle. Rebuild every point, including its
    // digital sources, and compute the metrics directly from the endpoints.
    fn forward(change: Option<(&str, f64)>) -> Result<Vec<f64>> {
        let mut v = Vec::with_capacity(COUNT);
        for k in 0..COUNT {
            let mut deck = ladder(k, change)?;
            v.push(deck.circuit.operating_point(None, None, &Backend::Auto)?[deck.output.0]);
        }
        let m = (COUNT - 1) as f64;
        let span = v[COUNT - 1] - v[0];
        let step = span / m;
        let mut metrics = vec![v[0], span, step, step / IDEAL - 1.];
        let (mut worst_inl, mut worst_dnl) = (0_f64, 0_f64);
        for (k, &volts) in v.iter().enumerate() {
            let inl = (volts - v[0]) / span * m - k as f64;
            worst_inl = worst_inl.max(inl.abs());
            metrics.extend([volts, inl]);
            if k > 0 {
                let dnl = (volts - v[k - 1]) / step - 1.;
                metrics.push(dnl);
                worst_dnl = worst_dnl.max(dnl.abs());
            }
        }
        metrics.extend([worst_inl, worst_dnl]);
        Ok(metrics)
    }

    #[test]
    fn five_bit_cmos_r2r_two_step_central_fd() -> Result<()> {
        let deck = ladder(0, None)?;
        let p = deck.values.len();
        let report = sweep(&deck, p, 4)?;
        assert!(p >= 20);
        for count in [1, 12, p] {
            let r = sweep(&deck, count, 1)?;
            assert_eq!(r.parameters.len(), count);
            assert_eq!(r.transpose_solves, COUNT);
        }
        assert_eq!(report.transpose_solves, COUNT);
        let gain = report.gain_error(IDEAL)?;
        let mut metrics = vec![&report.offset, &report.full_scale, &report.lsb, &gain];
        for row in &report.codes {
            metrics.extend([&row.voltage, &row.inl]);
            metrics.extend(&row.dnl);
        }
        let mut values: Vec<_> = metrics.iter().map(|m| m.value).collect();
        let mut gradients: Vec<_> = metrics.iter().map(|m| &m.gradient).collect();
        for worst in [&report.worst_inl, &report.worst_dnl] {
            assert_eq!(worst.active.len(), 1);
            values.push(worst.magnitude);
            gradients.push(&worst.active[0].gradient);
        }
        let reference = forward(None)?;
        assert_eq!(values.len(), reference.len());
        for (&v, &r) in values.iter().zip(&reference) {
            assert!((v - r).abs() < 1e-12, "value {v:e} vs {r:e}");
        }
        let mut max_error = [0_f64; 2];
        for (j, (name, nominal)) in deck.values.iter().enumerate() {
            // Lambda multiplies the small on-state Vds. Use an absolute
            // step in 1/V to resolve the low bits above DC roundoff.
            let coarse = if name.ends_with(".lambda") {
                1e-3
            } else {
                nominal.abs() * 2e-4
            };
            for (peak, h) in max_error.iter_mut().zip([coarse, coarse / 2.]) {
                let (lo, hi) = (nominal - h, nominal + h);
                let minus = forward(Some((name, lo)))?;
                let plus = forward(Some((name, hi)))?;
                for (i, g) in gradients.iter().enumerate() {
                    let fd = (plus[i] - minus[i]) / (hi - lo);
                    let relative = if g[j] == fd {
                        0.
                    } else {
                        (g[j] - fd).abs() / fd.abs()
                    };
                    assert!(
                        relative <= 1e-6,
                        "{name} metric {i}, h={h:e}: adjoint={}, FD={fd}, relative={relative:e}",
                        g[j]
                    );
                    *peak = peak.max(relative);
                }
            }
        }
        eprintln!("{COUNT} codes, {p} parameters, {} metrics, {} transpose solves, max relative errors {max_error:?}", values.len(), report.transpose_solves);
        Ok(())
    }

    #[test]
    fn pelgrom_budget_rankings_and_parallel_digest() -> Result<()> {
        let deck = ladder(0, None)?;
        let p = deck.values.len();
        let serial = sweep(&deck, p, 1)?;
        let parallel = sweep(&deck, p, 4)?;
        assert_eq!(serial, parallel);
        // Compare the full representation too, including the signs of zeros.
        assert_eq!(serial.canonical_bytes(), parallel.canonical_bytes());
        assert_eq!(serial.sha256(), parallel.sha256());
        assert_eq!(serial.sha256().len(), 64);
        eprintln!("1T == 4T converter SHA-256 {}", serial.sha256());
        for (k, row) in serial.codes.iter().enumerate() {
            let variance: f64 = row
                .inl
                .gradient
                .iter()
                .zip(&serial.parameters)
                .map(|(g, p)| (g * p.sigma).powi(2))
                .sum();
            assert!((row.sigma_inl - variance.sqrt()).abs() <= 2e-15 * row.sigma_inl);
            assert!(row.sigma_inl <= serial.codes[serial.worst_sigma_code].sigma_inl);
            assert_eq!(row.dnl.is_none(), k == 0);
            if k == 0 || k == COUNT - 1 {
                assert_eq!(row.sigma_inl, 0.);
                assert_eq!(row.inl.value, 0.);
                assert!(row.inl.gradient.iter().all(|&x| x == 0.));
            } else {
                assert!(row.sigma_inl > 0.);
            }
        }
        for (code, ranking) in [
            (serial.worst_sigma_code, &serial.sigma_ranking),
            (serial.worst_inl.code, &serial.inl_ranking),
        ] {
            let row = &serial.codes[code];
            assert_eq!(ranking.len(), p);
            assert!(ranking
                .windows(2)
                .all(|pair| pair[0].variance > pair[1].variance
                    || (pair[0].variance == pair[1].variance
                        && pair[0].parameter < pair[1].parameter)));
            let mut variance = 0.;
            for entry in ranking {
                let j = entry.parameter;
                let sensitivity = row.inl.gradient[j] * serial.parameters[j].sigma;
                assert_eq!(entry.sensitivity, sensitivity);
                assert_eq!(entry.variance, sensitivity * sensitivity);
                variance += entry.variance;
            }
            assert!((variance.sqrt() - row.sigma_inl).abs() <= 2e-15 * row.sigma_inl);
        }
        Ok(())
    }

    #[test]
    fn symmetric_codes_clarke_hull_and_monotonicity() -> Result<()> {
        // Vout = (X + Y)/4. Dyadic levels yield exact, opposite-sign ties.
        let circuit = parse_netlist("Vx x 0 0\nVy y 0 0\nRx x out 1\nRy y out 1\nRl out 0 0.5")?;
        let parameters = ["rx", "ry"].map(|name| Parameter {
            name: name.into(),
            sigma: 0.01,
        });
        let run = |levels: &[f64], tie_tol| {
            let drives = [
                CodeDrive {
                    source: "vx",
                    levels: &[0., 0., 0., 0., 1., 1., 1., 1.],
                },
                CodeDrive {
                    source: "vy",
                    levels,
                },
            ];
            ConverterSweep {
                bits: 3,
                output: (circuit.node("out").unwrap(), GROUND),
                drives: &drives,
                parameters: &parameters,
                tie_tol,
            }
            .analyze(&circuit, 4)
        };
        let mut y = [0., 0.625, 1., 1.375, 1., 1.5, 2.125, 2.5];
        let r = run(&y, 0.)?;
        let branches = |worst: &WorstError| {
            worst
                .active
                .iter()
                .map(|a| (a.code, a.sign))
                .collect::<Vec<_>>()
        };
        assert_eq!(r.worst_inl.magnitude, 0.25);
        assert_eq!(r.worst_dnl.magnitude, 0.25);
        assert_eq!(branches(&r.worst_inl), [(1, 1), (3, -1), (6, 1)]);
        assert_eq!(
            branches(&r.worst_dnl),
            [(1, 1), (2, -1), (3, -1), (4, 1), (6, 1), (7, -1)]
        );
        for (branch, dx) in r
            .worst_inl
            .active
            .iter()
            .zip([2.5 / 7., -5.5 / 7., -1.5 / 7.])
        {
            assert!((branch.gradient[0] - dx).abs() < 1e-14);
            assert!((branch.gradient[1] + dx).abs() < 1e-14);
        }
        for branch in &r.worst_dnl.active {
            let step = r.codes[branch.code].dnl.as_ref().unwrap();
            assert_eq!(
                branch.gradient[0],
                f64::from(branch.sign) * step.gradient[0]
            );
        }
        assert_eq!(r.worst_inl.code, 1);
        assert_eq!(r.worst_sigma_code, 4);
        assert_eq!(r.sigma_ranking[0].parameter, 0);
        assert!(!r.non_monotonic);
        y[1] -= 1. / 1024.;
        assert_eq!(run(&y, 0.)?.worst_inl.active.len(), 2);
        let near = run(&y, 1. / 512.)?;
        assert_eq!(near.worst_inl.code, 3);
        assert_eq!(branches(&near.worst_inl), branches(&r.worst_inl));

        let mut ideal = [0., 0.5, 1., 1.5, 1., 1.5, 2., 2.5];
        let flat = run(&ideal, 0.)?;
        assert_eq!(flat.worst_inl.active.len(), 16);
        assert_eq!(flat.worst_dnl.active.len(), 14);
        let pair = &flat.worst_inl.active[2..4];
        assert_ne!(pair[0].gradient[0], 0.);
        assert_eq!(pair[0].gradient[0], -pair[1].gradient[0]);
        ideal[2] = 0.5;
        let plateau = run(&ideal, 0.)?;
        assert_eq!(plateau.min_dnl, -1.);
        assert!(!plateau.non_monotonic);
        ideal[2] = 0.25;
        let reversed = run(&ideal, 0.)?;
        assert!(reversed.non_monotonic);
        assert_eq!(reversed.min_dnl, -1.5);
        Ok(())
    }

    #[test]
    fn rejects_incomplete_and_unsupported_sweeps() -> Result<()> {
        let deck = "Vin in 0 0\nR1 in out 1k\nR2 out 0 2k";
        let circuit = parse_netlist(deck)?;
        let check = |c: &Circuit, bits, levels: &[f64], name: &str, sigma, tie_tol| {
            ConverterSweep {
                bits,
                output: (c.node("out").unwrap(), GROUND),
                drives: &[CodeDrive {
                    source: "vin",
                    levels,
                }],
                parameters: &[Parameter {
                    name: name.into(),
                    sigma,
                }],
                tie_tol,
            }
            .analyze(c, 1)
        };
        let ok = [0., 1.];
        assert!(check(&circuit, 1, &ok, "r1", 1., 0.)?
            .gain_error(0.)
            .is_err());
        for (bits, levels) in [
            (0, &[0.][..]),
            (usize::BITS, &ok),
            (2, &ok),
            (1, &[1., 1.]),
            (1, &[1., 0.]),
            (1, &[0., f64::NAN]),
        ] {
            assert!(check(&circuit, bits, levels, "r1", 1., 0.).is_err());
        }
        for sigma in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(check(&circuit, 1, &ok, "r1", sigma, 0.).is_err());
        }
        for tol in [-1., f64::NAN, f64::INFINITY] {
            assert!(check(&circuit, 1, &ok, "r1", 1., tol).is_err());
        }
        for name in ["unknown", "vin", "vin.dc", "r1.w"] {
            assert!(check(&circuit, 1, &ok, name, 1., 0.).is_err());
        }
        let switch = parse_netlist(&format!("{deck}\nS1 out 0 in 0 10 1e9 0.5 0.1"))?;
        let failure = check(&switch, 1, &ok, "r1", 1., 0.).unwrap_err();
        assert!(failure.to_string().contains("unsupported converter device"));
        Ok(())
    }

    #[test]
    fn segmented_steering_pairs_differential_output() -> Result<()> {
        // Binary fine current plus three thermometer-selected coarse cells.
        // Each NMOS pair steers one tail current between two 1k loads.
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-11, 1e-16, 1e-12)?;
        let supply = b.node("vdd");
        b.voltage(supply, GROUND, Source::Dc(2.));
        let out = [b.node("p"), b.node("n")];
        for node in out {
            b.resistor(supply, node, 1000.);
        }
        let selected = |cell: usize, k: usize| if cell == 0 { k % 2 == 1 } else { k >= 2 * cell };
        let currents = [50e-6, 98e-6, 105e-6, 101e-6];
        let mut columns = Vec::new();
        let mut parameters = Vec::new();
        for (i, &current) in currents.iter().enumerate() {
            let tail = b.node(&format!("t{i}"));
            let name = format!("i{i}");
            b.named_current(&name, tail, GROUND, Source::Dc(current), Default::default())?;
            parameters.push(Parameter {
                name,
                sigma: current * 0.01,
            });
            for (j, &drain) in out.iter().enumerate() {
                let name = format!("vg{i}{j}");
                let g = b.node(&format!("g{i}{j}"));
                b.named_voltage(&name, g, GROUND, Source::Dc(0.), Default::default())?;
                let levels: [f64; 8] =
                    std::array::from_fn(|k| if selected(i, k) == (j == 1) { 1.8 } else { 0. });
                columns.push((name, levels));
                b.mos1(Mos1::new(MosType::Nmos, drain, g, tail, GROUND));
            }
        }
        let drives: Vec<_> = columns
            .iter()
            .map(|(name, levels)| CodeDrive {
                source: name,
                levels,
            })
            .collect();
        let circuit = b.build()?;
        let report = ConverterSweep {
            bits: 3,
            output: (out[0], out[1]),
            drives: &drives,
            parameters: &parameters,
            tie_tol: 0.,
        }
        .analyze(&circuit, 4)?;
        assert_eq!(report.transpose_solves, 8);
        for (k, row) in report.codes.iter().enumerate() {
            let mut expected = 0.;
            for (i, current) in currents.iter().enumerate() {
                let gain = if selected(i, k) { 1000. } else { -1000. };
                // The only deviation from ideal steering is reverse junction leakage.
                assert!((row.voltage.gradient[i] - gain).abs() < 1e-4);
                expected += gain * current;
            }
            assert!((row.voltage.value - expected).abs() < 1e-7);
        }
        Ok(())
    }
}
