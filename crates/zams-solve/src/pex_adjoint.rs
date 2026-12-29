//! Post-layout sensitivities for an extracted RC network on a nonlinear driver.
//!
//! Allocate the mesh nodes on the driver's [CircuitBuilder]. [PexCircuit::new]
//! joins physical stamps to extraction metadata and registers one independent
//! primitive per edge, including parallel edges. A coupling capacitor belongs
//! once to the victim net and once to its directed coupling-pair budget.
//!
//! The number of linear systems is constant in the number of tagged elements
//! for a fixed accepted trajectory or frequency grid. Newton iterations, time
//! steps, matrix dimensions and the cost of a factorization can of course
//! change with the circuit. Contracting P columns costs O(P) per stage and
//! sorting the report costs O(P log P).

use crate::{
    adjoint::{AdjointTape, CrossingSpec, TransientObjective, TransientParameter},
    checkpoint_sens::checkpointed_objective_sensitivity,
    error,
    linear::{parallel, two_sum, Backend, Csc},
    sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend},
    CheckpointSchedule, Circuit, CircuitBuilder, Complex64, Config, DcMismatchDerivative, Node,
    Result, Simulator, GROUND,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::TAU,
};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PexKind {
    WireR,
    GroundC,
    CouplingC,
}

/// Electrical value from the extractor, independent of the annotation.
#[derive(Clone, Copy, Debug)]
pub enum RcValue {
    Ohms(f64),
    Farads(f64),
}

#[derive(Clone, Debug)]
pub struct PexElement {
    pub name: String,
    pub terminals: (Node, Node),
    pub value: RcValue,
}

/// Names identify flattened elements case-insensitively. Hierarchical net
/// paths and metal layers are opaque, case-sensitive extraction labels.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PexTag {
    pub element_name: String,
    pub net_name: String,
    pub metal_layer: String,
    pub kind: PexKind,
    pub aggressor_net: Option<String>,
}

/// The immutable assembly and its parameter order stay together.
#[derive(Debug)]
pub struct PexCircuit {
    circuit: Circuit,
    tags: Vec<PexTag>,
}

/// Work per scalar transient objective or shared by all three polar outputs
/// at one frequency. Transient stages come from the reverse sweep or tape.
/// AC counts follow the systems in [Circuit::ac_sensitivity] per returned
/// point. Each complex transpose counts once. Nonlinear AC uses two real
/// transpose right-hand sides with one shared DC factorization. Newton
/// iterations are outside these counts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolveWork {
    pub forward_steps: usize,
    pub replayed_steps: usize,
    pub reverse_stages: usize,
    /// Includes the forward-only bracket probes and slope solve for bandwidth.
    pub ac_forward_solves: usize,
    pub dc_transposes: usize,
    pub complex_transposes: usize,
}

impl SolveWork {
    pub fn reverse_solves(self) -> usize {
        self.reverse_stages + self.dc_transposes + self.complex_transposes
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ElementImpact {
    pub tag: PexTag,
    /// Ohms or farads.
    pub nominal: f64,
    /// Signed derivative per ohm or per farad.
    pub sensitivity: f64,
    /// p dJ/dp. A 50% reduction predicts a change of -0.5 times this value.
    pub impact: f64,
    /// Share of the sum of absolute impacts, zero for an insensitive circuit.
    pub fraction: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Budget {
    pub count: usize,
    /// Sum of native partials. Use the per-kind budgets for like units.
    pub sensitivity: f64,
    /// Signed change per common fractional increase of the group.
    pub impact: f64,
    /// Sum of element shares, before cancellation.
    pub fraction: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Rollup<K> {
    pub key: K,
    pub total: Budget,
    pub wire_r: Budget,
    pub ground_c: Budget,
    pub coupling_c: Budget,
}

/// All four rankings use descending absolute signed impact, then name.
/// A large negative impact predicts an increase in J when the RC is reduced.
#[derive(Clone, Debug, PartialEq)]
pub struct Attribution {
    pub value: f64,
    pub work: SolveWork,
    pub total: Budget,
    pub elements: Vec<ElementImpact>,
    pub nets: Vec<Rollup<String>>,
    pub layers: Vec<Rollup<String>>,
    /// (victim, aggressor), restricted to coupling capacitors.
    pub coupling_pairs: Vec<Rollup<(String, String)>>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AcAttribution {
    pub frequency_hz: f64,
    pub transfer: Complex64,
    pub magnitude: Attribution,
    pub db: Attribution,
    pub phase_deg: Attribution,
}

struct PolarPoint {
    hz: f64,
    h: Complex64,
    // (nominal parameter, dH / H) in canonical element order.
    columns: Vec<(f64, Complex64)>,
}

impl PexCircuit {
    /// Append the mesh to a driver with independent sources, linear RC,
    /// built-in MOS1 transistors and junction diodes. Supply each physical
    /// parasitic and its tag exactly once. The driver excludes these stamps.
    pub fn new(
        mut driver: CircuitBuilder,
        elements: &[PexElement],
        tags: &[PexTag],
    ) -> Result<Self> {
        if elements.is_empty() {
            return Err(error("empty PEX network"));
        }
        let mut edges = BTreeMap::new();
        for edge in elements {
            let key = edge.name.to_ascii_lowercase();
            if key.trim().is_empty() || edges.insert(key, (edge, None)).is_some() {
                return Err(error(format!(
                    "empty or duplicate PEX element {}",
                    edge.name
                )));
            }
        }
        for tag in tags {
            let key = tag.element_name.to_ascii_lowercase();
            let (_, entry) = edges
                .get_mut(&key)
                .ok_or_else(|| error(format!("unknown PEX element {}", tag.element_name)))?;
            if entry.replace(tag).is_some() {
                return Err(error(format!("duplicate PEX tag {}", tag.element_name)));
            }
        }

        let mut tags = Vec::with_capacity(elements.len());
        // Canonical stamp order also fixes floating-point assembly order.
        for (edge, entry) in edges.into_values() {
            let name = &edge.name;
            let tag = entry.ok_or_else(|| error(format!("missing PEX tag {name}")))?;
            let (p, n) = edge.terminals;
            let grounded = p == GROUND || n == GROUND;
            let partner = match &tag.aggressor_net {
                None => tag.kind != PexKind::CouplingC,
                Some(a) => {
                    tag.kind == PexKind::CouplingC && !a.trim().is_empty() && *a != tag.net_name
                }
            };
            if !driver.valid_port_pair(p, n)
                || !partner
                || tag.net_name.trim().is_empty()
                || tag.metal_layer.trim().is_empty()
            {
                return Err(error(format!(
                    "invalid PEX terminals or metadata for {name}"
                )));
            }
            match (edge.value, tag.kind) {
                (RcValue::Ohms(r), PexKind::WireR) if r.is_finite() && r > 0. => {
                    driver.resistor(p, n, r);
                    driver.record_sens_resistor(name, r, 1.);
                }
                (RcValue::Farads(c), PexKind::GroundC | PexKind::CouplingC)
                    if c.is_finite() && c > 0. && grounded == (tag.kind == PexKind::GroundC) =>
                {
                    driver.capacitor(p, n, c);
                    driver.record_sens_primitive(name, 'c', None);
                }
                _ => {
                    return Err(error(format!(
                        "invalid PEX kind or non-positive RC for {name}"
                    )))
                }
            }
            tags.push(PexTag {
                element_name: name.clone(),
                ..tag.clone()
            });
        }
        let circuit = driver.build()?;
        circuit.check_checkpointed_adjoint()?;
        circuit.check_ac_sensitivity_devices()?;
        let active = circuit.passive_linear_decomposition().active;
        // Limit the nonlinear laws to those with analytic AC curvature. An
        // arbitrary DeviceEval can otherwise fall back to a local stencil.
        let analytic_devices = circuit
            .mos1_and_diode_stamp_count()
            .ok_or_else(|| error("unsupported diode model in PEX driver"))?;
        if active.devices != analytic_devices
            || active.osdi_instances != 0
            || active.inductors != 0
            || active.drivers != 0
            || active.norton_ports != 0
            || active.channels != 0
            || active.controlled_sources != 0
            || circuit.has_opaque_time_law()
        {
            return Err(error("unsupported device in PEX driver"));
        }
        // For supported drivers the audit lists exactly the MOS1 and Diode
        // owners in sens_devices. Only run its DC solve when a dotted name
        // could collide with a diode, and share the lookup across all edges.
        let mut nonlinear_owners = BTreeSet::new();
        if active.diodes != 0 && elements.iter().any(|e| e.name.contains('.')) {
            for device in circuit.thermal_audit(&Backend::Auto)? {
                nonlinear_owners.insert(device.instance.to_ascii_lowercase());
            }
        }
        for edge in elements {
            let (p, n) = edge.terminals;
            if [p, n]
                .iter()
                .any(|&v| v != GROUND && circuit.source_branch(v.0))
            {
                return Err(error(format!("non-voltage PEX terminal for {}", edge.name)));
            }
            // The transient catalog resolves source, MOS1, diode and
            // thermal axes before RC primitives.
            let key = edge.name.to_ascii_lowercase();
            if key.starts_with("rth[")
                || key.starts_with("p_inj[")
                || circuit.source_bias(&key, 0., false).is_some()
                || key.rsplit_once('.').is_some_and(|(owner, _)| {
                    circuit.source_bias(owner, 0., false).is_some()
                        || nonlinear_owners.contains(owner)
                        || (active.diodes == 0 && circuit.mos1_instance(owner).is_some())
                })
            {
                return Err(error(format!("ambiguous PEX element {}", edge.name)));
            }
        }
        Ok(Self { circuit, tags })
    }

    pub fn circuit(&self) -> &Circuit {
        &self.circuit
    }

    fn parameters(&self) -> Vec<TransientParameter> {
        self.tags
            .iter()
            .map(|t| TransientParameter::Primitive(t.element_name.clone()))
            .collect()
    }

    fn start(&self, config: Config) -> Result<Simulator> {
        if config.osdi_workers == 0
            || config.uic
            || config.white_noise_seed.is_some()
            || config.tral.is_some()
        {
            return Err(error(
                "PEX transient requires deterministic DC startup and a positive worker count",
            ));
        }
        let sim = Simulator::new(self.circuit.worker_clone()?, config, vec![], true)?;
        if !sim.at_initial_dc() || !sim.circuit.dc_clamps().is_empty() {
            return Err(error(
                "PEX transient requires an unclamped initial DC solution",
            ));
        }
        Ok(sim)
    }

    /// Terminal voltage or a dense-output threshold time, in volts or
    /// seconds. The discrete adjoint includes the initial DC solve and
    /// freezes the accepted time grid. Extra checkpoints reduce replay.
    pub fn transient(
        &self,
        config: Config,
        stop: f64,
        objective: TransientObjective,
        checkpoints: usize,
    ) -> Result<Attribution> {
        let schedule = CheckpointSchedule::single_sweep(checkpoints)?;
        let mut sim = self.start(config)?;
        let result = checkpointed_objective_sensitivity(
            &mut sim,
            stop,
            objective,
            &self.parameters(),
            schedule,
        )?;
        let work = SolveWork {
            forward_steps: result.forward_steps,
            replayed_steps: result.replayed_steps,
            reverse_stages: result.reverse_stages,
            dc_transposes: 1,
            ..Default::default()
        };
        self.report(result.value(), work, &result.gradients)
    }

    /// Propagation delay for two possibly moving crossings. TR-BDF2 records
    /// both seeds on one full tape and subtracts them before the reverse pass.
    pub fn delay(
        &self,
        config: Config,
        stop: f64,
        trigger: &CrossingSpec,
        target: &CrossingSpec,
    ) -> Result<Attribution> {
        let mut sim = self.start(config)?;
        sim.prepare_adjoint_replay()?;
        let tape = AdjointTape::record(&mut sim, stop)?;
        let result =
            tape.delay_gradient(trigger, target, &self.parameters(), sim.config.osdi_workers)?;
        let work = SolveWork {
            forward_steps: sim.stats.accepted as usize,
            reverse_stages: tape.samples().len() - 1,
            dc_transposes: 1,
            ..Default::default()
        };
        self.report(result.time, work, &result.parameters)
    }

    /// Solve a sweep at a common DC operating point. Set the input to AC 1
    /// with all other AC drives zero for H = V(out) / V(in). A differential
    /// output is allowed. Phase derivatives follow a locally unwrapped phase.
    pub fn ac(
        &self,
        output: (Node, Node),
        frequencies_hz: &[f64],
        workers: usize,
    ) -> Result<Vec<AcAttribution>> {
        let work = self.ac_work(1, 0);
        self.polar_points(output, frequencies_hz, workers)?
            .into_iter()
            .map(|point| {
                let h = point.h;
                let magnitude = h.abs();
                let project = |value, derivative: fn(Complex64, f64) -> f64| {
                    let gradients = point
                        .columns
                        .iter()
                        .map(|&(nominal, z)| DcMismatchDerivative {
                            nominal,
                            derivative: derivative(z, magnitude),
                        })
                        .collect::<Vec<_>>();
                    self.report(value, work, &gradients)
                };
                Ok(AcAttribution {
                    frequency_hz: point.hz,
                    transfer: h,
                    magnitude: project(magnitude, |z, m| z.re * m)?,
                    db: project(20. * magnitude.log10(), |z, _| {
                        z.re * (20. / std::f64::consts::LN_10)
                    })?,
                    phase_deg: project(h.im.atan2(h.re).to_degrees(), |z, _| z.im.to_degrees())?,
                })
            })
            .collect()
    }

    /// Upper half-power frequency in Hz, relative to the gain at reference_hz.
    /// Supply an interval containing a single simple falling crossing. Only
    /// the reference and the converged crossing need parameter adjoints.
    pub fn bandwidth(
        &self,
        output: (Node, Node),
        reference_hz: f64,
        upper_hz: f64,
        workers: usize,
    ) -> Result<Attribution> {
        self.check_ac(output, &[reference_hz, upper_hz], workers)?;
        if upper_hz <= reference_hz {
            return Err(error("expected an increasing PEX bandwidth bracket"));
        }
        let mut c = self.circuit.worker_clone()?;
        c.set_osdi_workers(workers);
        let bias = c.operating_point(None, None, &Backend::Auto)?;
        let mut probes = 0;
        let mut sample = |hz| -> Result<_> {
            let point = c
                .map_ac_frequencies_at_state(&[hz], (0., &bias), 1, &Backend::Auto, |p| p.x)?
                .pop()
                .ok_or_else(|| error("missing PEX frequency probe"))?;
            probes += 1;
            let gain = difference(&point, output).abs();
            if !gain.is_finite() {
                return Err(error("non-finite PEX bandwidth probe"));
            }
            Ok((gain, point))
        };
        let target = sample(reference_hz)?.0 * std::f64::consts::FRAC_1_SQRT_2;
        let (mut lo, mut hi) = (reference_hz, upper_hz);
        let (gain, mut x) = sample(hi)?;
        if target == 0. || gain > target {
            return Err(error(
                "missing half-power crossing in PEX bandwidth bracket",
            ));
        }
        // Positive binary64 bit patterns are ordered. Bisection reaches
        // adjacent representable frequencies in at most 63 primal probes.
        while hi.to_bits() - lo.to_bits() > 1 {
            let mid = f64::from_bits(lo.to_bits().midpoint(hi.to_bits()));
            let (gain, state) = sample(mid)?;
            if gain > target {
                lo = mid;
            } else {
                hi = mid;
                x = state;
            }
        }
        let slope = log_slope(&c, &bias, hi, &x, output)?;
        let points = self.polar_points(output, &[reference_hz, hi], workers)?;
        let [reference, crossing] = points.as_slice() else {
            return Err(error("missing PEX bandwidth adjoint"));
        };
        if (crossing.h.abs() / target - 1.).abs() > 1e-9
            || (reference.h.abs() / (target * std::f64::consts::SQRT_2) - 1.).abs() > 1e-9
        {
            return Err(error("unresolved PEX half-power crossing"));
        }
        // d ln|H(fc)| = d ln|H(ref)|, including movement of the reference.
        let gradients = reference
            .columns
            .iter()
            .zip(&crossing.columns)
            .map(|(&(nominal, r), &(_, f))| DcMismatchDerivative {
                nominal,
                derivative: hi * ((r.re - f.re) / slope),
            })
            .collect::<Vec<_>>();
        self.report(hi, self.ac_work(points.len(), probes + 1), &gradients)
    }

    fn ac_work(&self, points: usize, extra_forward: usize) -> SolveWork {
        SolveWork {
            ac_forward_solves: points + extra_forward,
            complex_transposes: points,
            dc_transposes: 2 * points * usize::from(self.circuit.traits().nonlinear()),
            ..Default::default()
        }
    }

    fn check_ac(&self, output: (Node, Node), frequencies_hz: &[f64], workers: usize) -> Result<()> {
        if workers == 0
            || output.0 == output.1
            || [output.0, output.1].iter().any(|&v| {
                v != GROUND
                    && (v.0 >= self.circuit.physical_unknowns() || self.circuit.source_branch(v.0))
            })
            || frequencies_hz.is_empty()
            || frequencies_hz.iter().any(|&f| !f.is_normal() || f <= 0.)
        {
            return Err(error("invalid PEX AC frequency, output or worker count"));
        }
        Ok(())
    }

    fn polar_points(
        &self,
        output: (Node, Node),
        frequencies_hz: &[f64],
        workers: usize,
    ) -> Result<Vec<PolarPoint>> {
        self.check_ac(output, frequencies_hz, workers)?;
        let c = self.circuit.worker_clone()?;
        c.set_osdi_workers(workers);
        // One complex LU per frequency for the primal and plain transpose.
        // ac_sensitivity also contracts the two DC bias adjoints with the
        // resistor stamps, including stiff links represented by KVL rows.
        let table = c.ac_sensitivity(frequencies_hz, output, &Backend::Auto)?;
        let mut columns = BTreeMap::new();
        for (i, (name, _)) in table.parameters.iter().enumerate() {
            if columns.insert(name.to_ascii_lowercase(), i).is_some() {
                return Err(error(format!("ambiguous AC parameter {name}")));
            }
        }
        let indices = self
            .tags
            .iter()
            .map(|t| {
                columns
                    .get(&t.element_name.to_ascii_lowercase())
                    .copied()
                    .ok_or_else(|| error(format!("missing AC parameter {}", t.element_name)))
            })
            .collect::<Result<Vec<_>>>()?;
        table
            .points
            .into_iter()
            .map(|point| {
                let h = point.output;
                let magnitude = h.abs();
                if magnitude == 0. || !magnitude.is_finite() {
                    return Err(error(
                        "undefined polar PEX gain at a null or non-finite output",
                    ));
                }
                // d(log H) = dH/H. The real part is d(ln |H|), the imaginary
                // part is d(arg H) in radians. All three share the same solves.
                let mut columns = vec![(0., Complex64::default()); indices.len()];
                parallel(&mut columns, workers, 64, |j, column| {
                    let i = indices[j];
                    *column = (table.parameters[i].1, point.derivatives[i] / h);
                    if !column.1.is_finite() {
                        return Err(error("non-finite PEX polar derivative"));
                    }
                    Ok(())
                })?;
                Ok(PolarPoint {
                    hz: point
                        .frequency_hz
                        .ok_or_else(|| error("missing PEX AC frequency"))?,
                    h,
                    columns,
                })
            })
            .collect()
    }

    fn report(
        &self,
        value: f64,
        work: SolveWork,
        gradients: &[DcMismatchDerivative],
    ) -> Result<Attribution> {
        if gradients.len() != self.tags.len() || !value.is_finite() {
            return Err(error("invalid PEX sensitivity result"));
        }
        let norm = sum(gradients.iter().map(|g| (g.nominal * g.derivative).abs()))?;
        let mut elements = Vec::with_capacity(self.tags.len());
        let mut nets = BTreeMap::new();
        let mut layers = BTreeMap::new();
        let mut pairs = BTreeMap::new();
        for (tag, g) in self.tags.iter().zip(gradients) {
            let impact = g.nominal * g.derivative;
            let fraction = if norm == 0. { 0. } else { impact.abs() / norm };
            let row = ElementImpact {
                tag: tag.clone(),
                nominal: g.nominal,
                sensitivity: g.derivative,
                impact,
                fraction,
            };
            let net = tag.net_name.as_str();
            nets.entry(net).or_insert_with(Group::default).add(&row);
            layers
                .entry(tag.metal_layer.as_str())
                .or_insert_with(Group::default)
                .add(&row);
            if let Some(other) = &tag.aggressor_net {
                pairs
                    .entry((net, other.as_str()))
                    .or_insert_with(Group::default)
                    .add(&row);
            }
            elements.push(row);
        }
        let total = Budget {
            count: elements.len(),
            sensitivity: sum(elements.iter().map(|r| r.sensitivity))?,
            impact: sum(elements.iter().map(|r| r.impact))?,
            fraction: sum(elements.iter().map(|r| r.fraction))?,
        };
        let nets = rank(nets, str::to_owned)?;
        let layers = rank(layers, str::to_owned)?;
        let coupling_pairs = rank(pairs, |(a, b)| (a.to_owned(), b.to_owned()))?;
        let coupled = sum(elements
            .iter()
            .filter(|e| e.tag.kind == PexKind::CouplingC)
            .map(|e| e.impact))?;
        // Compare independent partitions at the scale of the *absolute*
        // budget. The signed total can vanish through cancellation.
        for (expected, actual) in [
            (total.impact, sum(nets.iter().map(|g| g.total.impact))?),
            (total.impact, sum(layers.iter().map(|g| g.total.impact))?),
            (coupled, sum(coupling_pairs.iter().map(|g| g.total.impact))?),
        ] {
            if (actual - expected).abs() > 8. * f64::EPSILON * norm {
                return Err(error("PEX impact rollup failed conservation"));
            }
        }
        elements.sort_by(|a, b| {
            b.impact
                .abs()
                .total_cmp(&a.impact.abs())
                .then_with(|| a.tag.element_name.cmp(&b.tag.element_name))
        });
        Ok(Attribution {
            value,
            work,
            total,
            elements,
            nets,
            layers,
            coupling_pairs,
        })
    }
}

fn difference(x: &[Complex64], (p, n): (Node, Node)) -> Complex64 {
    let v = |node: Node| {
        if node == GROUND {
            Complex64::default()
        } else {
            x[node.0]
        }
    };
    v(p) - v(n)
}

// Differentiate (G + jωC)x = b in ln(f) at fixed bias. This single tangent
// uses the entire small-signal C, including intrinsic MOS charges. As in the
// AC sweep, the assembled G pattern reserves the reactive entries as well.
fn log_slope(
    c: &Circuit,
    bias: &[f64],
    hz: f64,
    x: &[Complex64],
    output: (Node, Node),
) -> Result<f64> {
    let (g, cap) = c.ac_jacobians(0., bias)?;
    let matrix = Csc::from(&g);
    let mut values = Vec::with_capacity(matrix.values.len());
    let mut rhs = vec![Complex64::default(); g.dim()];
    for (j, col) in matrix.offsets.windows(2).enumerate() {
        for k in col[0]..col[1] {
            let i = matrix.row_indices[k];
            let b = cap.get(i, j) * hz * TAU;
            values.push(Complex64::new(matrix.values[k], b));
            rhs[i] += Complex64::new(x[j].im, -x[j].re) * b;
        }
    }
    let mut lu = ComplexGpLu::analyze(&CscPattern {
        n: g.dim(),
        col_ptr: matrix.offsets,
        row_idx: matrix.row_indices,
    })?;
    lu.factor(&values)?;
    lu.solve(&mut rhs, &mut vec![Complex64::default(); g.dim()]);
    let slope = (difference(&rhs, output) / difference(x, output)).re;
    if !slope.is_finite() || slope >= -64. * f64::EPSILON || rhs.iter().any(|v| !v.is_finite()) {
        return Err(error("non-falling or singular half-power crossing"));
    }
    Ok(slope)
}

// Sum in canonical element order, retaining the low word for cancellation
// between helpful and harmful parasitics on the same net.
#[derive(Default)]
struct Sum {
    high: f64,
    low: f64,
}

impl Sum {
    fn add(&mut self, v: f64) {
        let (high, low) = two_sum(self.high, v);
        self.high = high;
        self.low += low;
    }

    fn finish(self) -> Result<f64> {
        let value = self.high + self.low;
        if !value.is_finite() {
            return Err(error("non-finite PEX sensitivity or budget"));
        }
        Ok(value)
    }
}

fn sum(values: impl Iterator<Item = f64>) -> Result<f64> {
    let mut total = Sum::default();
    for x in values {
        total.add(x);
    }
    total.finish()
}

#[derive(Default)]
struct Subtotal {
    count: usize,
    sensitivity: Sum,
    impact: Sum,
    fraction: Sum,
}

impl Subtotal {
    fn add(&mut self, row: &ElementImpact) {
        self.count += 1;
        self.sensitivity.add(row.sensitivity);
        self.impact.add(row.impact);
        self.fraction.add(row.fraction);
    }

    fn finish(self) -> Result<Budget> {
        Ok(Budget {
            count: self.count,
            sensitivity: self.sensitivity.finish()?,
            impact: self.impact.finish()?,
            fraction: self.fraction.finish()?,
        })
    }
}

#[derive(Default)]
struct Group {
    total: Subtotal,
    wire_r: Subtotal,
    ground_c: Subtotal,
    coupling_c: Subtotal,
}

impl Group {
    fn add(&mut self, row: &ElementImpact) {
        self.total.add(row);
        match row.tag.kind {
            PexKind::WireR => &mut self.wire_r,
            PexKind::GroundC => &mut self.ground_c,
            PexKind::CouplingC => &mut self.coupling_c,
        }
        .add(row);
    }
}

fn rank<T, K: Ord>(groups: BTreeMap<T, Group>, own: impl Fn(T) -> K) -> Result<Vec<Rollup<K>>> {
    let mut rows = Vec::with_capacity(groups.len());
    for (key, g) in groups {
        rows.push(Rollup {
            key: own(key),
            total: g.total.finish()?,
            wire_r: g.wire_r.finish()?,
            ground_c: g.ground_c.finish()?,
            coupling_c: g.coupling_c.finish()?,
        });
    }
    rows.sort_by(|a, b| {
        b.total
            .impact
            .abs()
            .total_cmp(&a.total.impact.abs())
            .then_with(|| a.key.cmp(&b.key))
    });
    Ok(rows)
}

impl Attribution {
    pub fn top_k(&self, k: usize) -> &[ElementImpact] {
        &self.elements[..k.min(self.elements.len())]
    }

    /// SHA-256 over the scalar, work, and all ranked data. The encoding uses
    /// binary64 bits, little-endian u64 counts and length-prefixed UTF-8.
    pub fn sha256(&self) -> String {
        let bytes = self.canonical_bytes();
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }

    fn canonical_bytes(&self) -> Vec<u8> {
        fn name(bytes: &mut Vec<u8>, s: &str) {
            bytes.extend((s.len() as u64).to_le_bytes());
            bytes.extend(s.as_bytes());
        }
        fn budget(bytes: &mut Vec<u8>, value: Budget) {
            bytes.extend((value.count as u64).to_le_bytes());
            for v in [value.sensitivity, value.impact, value.fraction] {
                bytes.extend(v.to_le_bytes());
            }
        }
        fn groups<K>(bytes: &mut Vec<u8>, rows: &[Rollup<K>], key: impl Fn(&mut Vec<u8>, &K)) {
            bytes.extend((rows.len() as u64).to_le_bytes());
            for row in rows {
                key(bytes, &row.key);
                for part in [row.total, row.wire_r, row.ground_c, row.coupling_c] {
                    budget(bytes, part);
                }
            }
        }
        let mut bytes = b"zams.pex-adjoint/1".to_vec();
        bytes.extend(self.value.to_le_bytes());
        for v in [
            self.work.forward_steps,
            self.work.replayed_steps,
            self.work.reverse_stages,
            self.work.ac_forward_solves,
            self.work.dc_transposes,
            self.work.complex_transposes,
        ] {
            bytes.extend((v as u64).to_le_bytes());
        }
        budget(&mut bytes, self.total);
        bytes.extend((self.elements.len() as u64).to_le_bytes());
        for row in &self.elements {
            let t = &row.tag;
            name(&mut bytes, &t.element_name);
            name(&mut bytes, &t.net_name);
            name(&mut bytes, &t.metal_layer);
            bytes.push(t.kind as u8);
            name(&mut bytes, t.aggressor_net.as_deref().unwrap_or(""));
            for v in [row.nominal, row.sensitivity, row.impact, row.fraction] {
                bytes.extend(v.to_le_bytes());
            }
        }
        groups(&mut bytes, &self.nets, |b, k| name(b, k));
        groups(&mut bytes, &self.layers, |b, k| name(b, k));
        groups(&mut bytes, &self.coupling_pairs, |b, (a, c)| {
            name(b, a);
            name(b, c);
        });
        bytes
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{adjoint::CrossingDirection::Falling, Method, Mos1, MosType, Source};
    use PexKind::*;
    use RcValue::*;

    const STEP: f64 = 1. / (1_u64 << 35) as f64;
    const STOP: f64 = STEP * 20.;
    const HZ: f64 = 8.5e8;
    const METRICS: [&str; 7] = [
        "crossing",
        "terminal",
        "delay",
        "magnitude",
        "dB",
        "phase",
        "bandwidth",
    ];
    type Measurements = [f64; METRICS.len()];
    const LEVEL: f64 = 0.62;
    const VICTIM: &str = "top/core/data";
    const NEIGHBORS: [&str; 2] = ["top/clk", "top/core/reset"];

    #[test]
    fn issue_1994_meyer_and_junction_curvature_use_analytic_hooks() -> Result<()> {
        use crate::{device::DiodeCharge, DeviceEval, LocalStamp};

        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        let mut mos = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
        mos.vth = 0.45;
        let gate = mos.stamp_meyer(&mut b, 27., Default::default())?;
        // At DC the rate rows vanish. The mixed drain voltage / drain
        // rate partial is the slope of (2/3) * (1 - (u/(2u-Vds))^2).
        let bias = [0.4, 0.9, 0., 0., 0., 0., 0.];
        let mut partial = LocalStamp::default();
        assert!(gate.ac_jacobian_partial(&bias, 0, &mut partial));
        let slope = -4. / 3. * 0.45_f64.powi(2) / 0.5_f64.powi(3);
        assert!((partial.jf[7 + 4] - slope).abs() < 1e-14);
        assert!(gate.ac_jacobian_partial(&bias, 4, &mut partial));
        assert!((partial.jf[7] - slope).abs() < 1e-14);

        // For PB = 1 V and MJ = 1/2, dC/dV = C0 / (2 * (1-V)^(3/2)).
        let junction =
            DiodeCharge::mos_junction([GROUND, d], 1., 5e-15, 1., 0.5, 0.5, (300.15, 300.15))?;
        let dc = junction.ac_charge_curvature(-bias[0]).unwrap();
        assert!((dc - 2.5e-15 / 1.4_f64.powf(1.5)).abs() < 1e-29);
        Ok(())
    }

    fn config(workers: usize) -> Config {
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            max_step: STEP,
            initial_step: STEP,
            rtol: 1e-10,
            atol: 1e-13,
            osdi_workers: workers,
            ..Default::default()
        }
    }

    fn crossing(node: Node) -> TransientObjective {
        TransientObjective::Crossing {
            node,
            threshold: LEVEL,
            direction: Falling,
        }
    }

    struct Mesh {
        driver: CircuitBuilder,
        drive: Node,
        out: Node,
        edges: Vec<PexElement>,
        tags: Vec<PexTag>,
    }

    impl Mesh {
        // A DC-loaded CMOS inverter with two switching neighbors. Each
        // route has its own internal tap on both sides of the coupling.
        // Scale the parallel paths to keep comparable time constants.
        fn new(lanes: usize) -> Result<Self> {
            let mut b = CircuitBuilder::new();
            b.set_newton_tolerances(1e-11, 1e-16, 1e-13)?;
            let vdd = b.node("vdd");
            let input = b.node("in");
            let drive = b.node("drive");
            let out = b.node("out");
            b.voltage(vdd, GROUND, Source::Dc(1.2));
            let ramp = |lo, hi, steps| Source::Pwl(vec![(0., lo), (steps * STEP, hi)]);
            b.named_voltage(
                "vin",
                input,
                GROUND,
                ramp(0.53, 1.12, 6.),
                Complex64::new(1., 0.),
            )?;
            for (kind, rail) in [(MosType::Nmos, GROUND), (MosType::Pmos, vdd)] {
                let mut m = Mos1::new(kind, drive, input, rail, rail);
                m.vth = 0.35;
                m.w = 20e-6;
                m.lambda = 0.08;
                b.mos1(m);
            }
            // DC current through the extracted wires moves both MOS biases.
            b.resistor(out, GROUND, 18e3);
            b.capacitor(out, GROUND, 65e-15);
            let mut neighbors = Vec::new();
            for (i, name) in NEIGHBORS.iter().enumerate() {
                let a = b.node(&format!("{name}/in"));
                let z = b.node(name);
                b.voltage(
                    a,
                    GROUND,
                    ramp(0.12, 1.05 - 0.14 * i as f64, 12. + i as f64),
                );
                b.resistor(z, GROUND, 8e3);
                b.capacitor(z, GROUND, 45e-15);
                neighbors.push((a, z));
            }
            let mut tags = Vec::new();
            let mut edges = Vec::new();
            for i in 0..lanes {
                let v = b.node(&format!("v{i}"));
                let a = b.node(&format!("a{i}"));
                let net = NEIGHBORS[i % 2];
                let (src, dst) = neighbors[i % 2];
                let scale = lanes as f64;
                let skew = 1. + 0.002 * (i % 19) as f64;
                let mut edge = |label: &str, terminals, value, net_name: &str, layer: &str| {
                    let name = format!("{label}{i:04}");
                    let kind = match value {
                        Ohms(_) => WireR,
                        Farads(_) if matches!(terminals, (_, GROUND)) => GroundC,
                        Farads(_) => CouplingC,
                    };
                    tags.push(PexTag {
                        element_name: name.clone(),
                        kind,
                        net_name: net_name.into(),
                        metal_layer: layer.into(),
                        aggressor_net: (kind == CouplingC).then(|| net.into()),
                    });
                    edges.push(PexElement {
                        name,
                        terminals,
                        value,
                    });
                };
                edge("Rv", (drive, v), Ohms(620. * scale * skew), VICTIM, "M1");
                edge("Rt", (v, out), Ohms(940. * scale / skew), VICTIM, "VIA1");
                if i == 0 {
                    edge("Cv", (out, GROUND), Farads(12e-15), VICTIM, "M2");
                } else {
                    edge(
                        "Cv",
                        (v, GROUND),
                        Farads(120e-15 * skew / scale),
                        VICTIM,
                        "M2",
                    );
                }
                edge("Ra", (src, a), Ohms(850. * scale * skew), net, "M2");
                edge("Rb", (a, dst), Ohms(425. * scale / skew), net, "M3");
                edge("Ca", (a, GROUND), Farads(175e-15 * skew / scale), net, "M3");
                edge("Cx", (v, a), Farads(38e-15 / scale), VICTIM, "M2");
                edge("Cy", (out, a), Farads(25e-15 * skew / scale), VICTIM, "M3");
            }
            Ok(Self {
                driver: b,
                drive,
                out,
                edges,
                tags,
            })
        }

        fn build(self) -> Result<PexCircuit> {
            PexCircuit::new(self.driver, &self.edges, &self.tags)
        }
    }

    // Independent forward-only reference. Stamp the raw electrical records
    // without annotations or sensitivity registration. Bracket the crossing
    // by bisection on the integrator's dense waveform, without adjoint seeds.
    fn forward(lanes: usize, edit: usize, scale: f64, ac: bool) -> Result<Measurements> {
        forward_mesh(Mesh::new(lanes)?, edit, scale, ac)
    }

    fn forward_mesh(mesh: Mesh, edit: usize, scale: f64, ac: bool) -> Result<Measurements> {
        let Mesh {
            mut driver,
            drive,
            out,
            edges,
            ..
        } = mesh;
        for (i, edge) in edges.iter().enumerate() {
            let (p, n) = edge.terminals;
            let factor = if i == edit { scale } else { 1. };
            match edge.value {
                Ohms(r) => driver.resistor(p, n, r * factor),
                Farads(c) => driver.capacitor(p, n, c * factor),
            }
        }
        let c = driver.build()?;
        let mut y = Measurements::default();
        if ac {
            let bias = c.dc(0., &Backend::Sparse)?;
            let phasor = |hz| -> Result<_> {
                Ok(
                    c.map_ac_frequencies_at_state(&[hz], (0., &bias), 1, &Backend::Sparse, |p| {
                        p.x[out.0]
                    })?[0],
                )
            };
            let h = phasor(HZ)?;
            y[3] = h.abs();
            y[4] = 20. * y[3].log10();
            y[5] = h.im.atan2(h.re).to_degrees();
            // Secant iteration on the perturbed transfer, including a
            // fresh reference measurement. No slope or adjoint is used.
            let target = phasor(1e7)?.abs() / std::f64::consts::SQRT_2;
            let (mut prev, mut f) = (1e8, 2e8);
            let mut last = phasor(prev)?.abs() - target;
            let mut best = f64::INFINITY;
            for _ in 0..16 {
                let delta = phasor(f)?.abs() - target;
                if delta.abs() < best {
                    best = delta.abs();
                    y[6] = f;
                }
                if best <= f64::EPSILON * target || delta == last {
                    break;
                }
                let next = f - delta * (f - prev) / (delta - last);
                (prev, last, f) = (f, delta, next);
            }
            assert!(best < 1e-14 * target);
        }
        let mut sim = Simulator::new(c, config(1), vec![], true)?;
        let mut times = [0.; 2];
        while sim.time < STOP {
            let (step, _) = sim.step(STOP)?;
            for (time, (node, level)) in times.iter_mut().zip([(out, LEVEL), (drive, 0.83)]) {
                if *time == 0. && step.first[node.0] > level && step.last[node.0] < level {
                    let (mut lo, mut hi) = (0., 1.);
                    for _ in 0..55 {
                        let mid = 0.5 * (lo + hi);
                        if step.node_at(node, mid) > level {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    *time = step.time_at(hi);
                }
            }
        }
        assert_eq!(sim.stats.accepted, 20);
        assert!(
            times.iter().all(|&t| t > 0.),
            "times {times:?} final Vout = {}",
            sim.x[out.0]
        );
        y[0] = times[0];
        y[1] = sim.x[out.0];
        y[2] = times[0] - times[1];
        Ok(y)
    }

    fn reports(pex: &PexCircuit, workers: usize) -> Result<[Attribution; METRICS.len()]> {
        let drive = pex.circuit().node("drive").unwrap();
        let out = pex.circuit().node("out").unwrap();
        let timing = pex.transient(config(workers), STOP, crossing(out), 32)?;
        let terminal =
            pex.transient(config(workers), STOP, TransientObjective::Terminal(out), 32)?;
        let delay = pex.delay(
            config(workers),
            STOP,
            &CrossingSpec::new(drive, 0.83, Falling),
            &CrossingSpec::new(out, LEVEL, Falling),
        )?;
        let ac = pex.ac((out, GROUND), &[HZ], workers)?.remove(0);
        let bandwidth = pex.bandwidth((out, GROUND), 1e7, 1e10, workers)?;
        Ok([
            timing,
            terminal,
            delay,
            ac.magnitude,
            ac.db,
            ac.phase_deg,
            bandwidth,
        ])
    }

    fn conservation(r: &Attribution) {
        let impact: f64 = r.elements.iter().map(|row| row.impact).sum();
        let norm: f64 = r.elements.iter().map(|row| row.impact.abs()).sum();
        assert!(norm > 0.);
        for total in [
            r.total.impact,
            r.nets.iter().map(|g| g.total.impact).sum(),
            r.layers.iter().map(|g| g.total.impact).sum(),
        ] {
            assert!((total - impact).abs() <= 1e-13 * norm);
        }
        let pairs = &r.coupling_pairs;
        assert_eq!(pairs.len(), 2);
        for pair in pairs {
            assert_eq!(pair.key.0, VICTIM);
            let rows = r
                .elements
                .iter()
                .filter(|e| e.tag.aggressor_net.as_ref() == Some(&pair.key.1));
            assert_eq!(rows.clone().count(), pair.total.count);
            let expected: f64 = rows.map(|e| e.impact).sum();
            assert!((pair.total.impact - expected).abs() <= 1e-13 * norm);
            assert_eq!(pair.total, pair.coupling_c);
        }
        assert!((r.total.fraction - 1.).abs() < 1e-13);
        assert_eq!(r.nets.len(), 3);
        assert_eq!(r.layers.len(), 4);
        for (is_net, groups) in [(true, &r.nets), (false, &r.layers)] {
            for group in groups {
                let subtotal =
                    group.wire_r.impact + group.ground_c.impact + group.coupling_c.impact;
                assert!((group.total.impact - subtotal).abs() <= 1e-13 * norm);
                for (kind, budget) in [
                    (WireR, group.wire_r),
                    (GroundC, group.ground_c),
                    (CouplingC, group.coupling_c),
                ] {
                    let rows = r.elements.iter().filter(|e| {
                        let label = if is_net {
                            &e.tag.net_name
                        } else {
                            &e.tag.metal_layer
                        };
                        *label == group.key && e.tag.kind == kind
                    });
                    assert_eq!(rows.clone().count(), budget.count);
                    let expected: f64 = rows.clone().map(|e| e.sensitivity).sum();
                    let scale: f64 = rows.clone().map(|e| e.sensitivity.abs()).sum();
                    assert!((expected - budget.sensitivity).abs() <= 1e-13 * scale);
                    let expected: f64 = rows.map(|e| e.impact).sum();
                    assert!((expected - budget.impact).abs() <= 1e-13 * norm);
                }
            }
        }
    }

    #[test]
    fn issue_1994_meyer_and_junction_timing_matches_cold_transients() -> Result<()> {
        // Add a second pull-down with both gate and drain storage. Perturb
        // the first wire resistance and load capacitor in fresh forward solves.
        let loaded = || -> Result<Mesh> {
            let mut mesh = Mesh::new(2)?;
            let b = &mut mesh.driver;
            let mut m = Mos1::new(MosType::Nmos, mesh.drive, b.node("in"), GROUND, GROUND);
            let gate = m.stamp_meyer(b, 27., Default::default())?;
            b.register_diode_charge(crate::device::DiodeCharge::mos_junction(
                [GROUND, mesh.drive],
                1.,
                5e-15,
                1.,
                0.5,
                0.5,
                (300.15, 300.15),
            )?);
            b.named_mos1_at("Mload", m, 27., Some(gate), 0, [1, 0]);
            Ok(mesh)
        };
        let mesh = loaded()?;
        let (drive, out) = (mesh.drive, mesh.out);
        let edges = mesh.edges.clone();
        let pex = mesh.build()?;
        let run = |cfg: Config| -> Result<_> {
            let timing = pex.transient(cfg.clone(), STOP, crossing(out), 32)?;
            let delay = pex.delay(
                cfg,
                STOP,
                &CrossingSpec::new(drive, 0.83, Falling),
                &CrossingSpec::new(out, LEVEL, Falling),
            )?;
            Ok([timing, delay])
        };
        let serial = run(config(1))?;
        let parallel = run(config(4))?;
        for (one, four) in serial.iter().zip(&parallel) {
            assert!(one.canonical_bytes() == four.canonical_bytes());
        }
        let [timing, delay] = serial;
        let h = 1e-4;
        for i in [0, 2] {
            let lo = forward_mesh(loaded()?, i, 1. - h, false)?;
            let hi = forward_mesh(loaded()?, i, 1. + h, false)?;
            for (j, report) in [(0, &timing), (2, &delay)] {
                let row = report
                    .elements
                    .iter()
                    .find(|r| r.tag.element_name == edges[i].name)
                    .unwrap();
                // The perturbation is relative, so compare to p * dT/dp.
                let fd = (hi[j] - lo[j]) / (2. * h);
                assert!(
                    (row.impact / fd - 1.).abs() < 1e-6,
                    "{} {}: {} vs {fd}",
                    METRICS[j],
                    edges[i].name,
                    row.impact
                );
            }
        }
        Ok(())
    }

    #[test]
    fn nonlinear_cmos_mesh_all_elements_vs_two_step_central_fd_and_half_eco() -> Result<()> {
        const LANES: usize = 128;
        let mesh = Mesh::new(LANES)?;
        let edges = mesh.edges.clone();
        let pex = mesh.build()?;
        let results = reports(&pex, 1)?;
        let reference = forward(LANES, usize::MAX, 1., true)?;
        for (r, expected) in results.iter().zip(reference) {
            assert!(
                (r.value - expected).abs() < 1e-10 * expected.abs(),
                "{} vs {expected}",
                r.value
            );
            conservation(r);
        }
        // Independent paired solves at h and h/2. Richardson removes the
        // O(h²) truncation term. No absolute tolerance or small-axis skips.
        let mut refs = vec![(Measurements::default(), 0.); edges.len()];
        parallel(&mut refs, 8, 1, |i, (gradient, eco)| {
            let nominal = match edges[i].value {
                Ohms(p) | Farads(p) => p,
            };
            let central = |h| -> Result<Measurements> {
                let plus = forward(LANES, i, 1. + h, true)?;
                let minus = forward(LANES, i, 1. - h, true)?;
                Ok(std::array::from_fn(|j| {
                    (plus[j] - minus[j]) / (2. * h * nominal)
                }))
            };
            // A small change on a remote aggressor moves the bandwidth
            // by only a few Hz at 164 MHz. Resolve that difference before
            // extrapolating the two central estimates.
            let coarse = central(0.04)?;
            let fine = central(0.02)?;
            *gradient = std::array::from_fn(|j| fine[j] + (fine[j] - coarse[j]) / 3.);
            *eco = reference[0] - forward(LANES, i, 0.5, false)?[0];
            Ok(())
        })?;
        let mut worst = Measurements::default();
        for (j, r) in results.iter().enumerate() {
            let index: BTreeMap<_, _> = r
                .elements
                .iter()
                .map(|e| (&e.tag.element_name, e))
                .collect();
            assert_eq!(index.len(), edges.len());
            let mut culprit = "";
            for (edge, (derivatives, _)) in edges.iter().zip(&refs) {
                let row = index[&edge.name];
                let fd = derivatives[j];
                assert!(fd.is_finite() && fd != 0.);
                let rel = ((row.sensitivity - fd) / fd).abs();
                if rel > worst[j] {
                    worst[j] = rel;
                    culprit = &edge.name;
                }
                assert_eq!(row.impact, row.nominal * row.sensitivity);
            }
            println!(
                "P={} {} worst relative FD error {:.3e} on {culprit}",
                edges.len(),
                METRICS[j],
                worst[j]
            );
        }
        let (best, (_, improvement)) = refs
            .iter()
            .enumerate()
            .max_by(|(_, (_, a)), (_, (_, b))| a.total_cmp(b))
            .unwrap();
        let top = &results[0].top_k(1)[0];
        println!(
            "best half ECO {}: {:.6e} s, predicted {}: {:.6e} s",
            edges[best].name,
            improvement,
            top.tag.element_name,
            0.5 * top.impact
        );
        assert!(worst.iter().all(|&rel| rel <= 1e-6));
        assert_eq!(edges[best].name, top.tag.element_name);
        assert!(*improvement > 0. && (0.5 * top.impact / improvement - 1.).abs() < 0.05);
        Ok(())
    }

    #[test]
    fn fixed_grid_solve_counts_and_bitwise_rankings() -> Result<()> {
        for lanes in [8, 32, 128, 256] {
            let pex = Mesh::new(lanes)?.build()?;
            let serial = reports(&pex, 1)?;
            let mut reversed = Mesh::new(lanes)?;
            reversed.edges.reverse();
            reversed.tags.rotate_right(3);
            let reordered = reversed.build()?;
            let parallel = reports(&reordered, 4)?;
            for (j, (one, four)) in serial.iter().zip(&parallel).enumerate() {
                assert_eq!(one.elements.len(), 8 * lanes);
                assert_eq!(one.work.reverse_solves(), [41, 41, 41, 3, 3, 3, 6][j]);
                assert_eq!(one.work.forward_steps, if j < 3 { 20 } else { 0 });
                if j == 6 {
                    assert!(one.work.ac_forward_solves <= 68);
                } else {
                    assert_eq!(one.work.ac_forward_solves, usize::from(j >= 3));
                }
                assert_eq!(one.work.replayed_steps, 0);
                assert!(one.canonical_bytes() == four.canonical_bytes());
                assert_eq!(one.sha256(), four.sha256());
                assert_eq!(one.top_k(10), four.top_k(10));
                conservation(one);
            }
            println!(
                "P={} reverse systems {:?}, bandwidth {:.5e} Hz, crossing SHA-256 {}",
                lanes * 8,
                serial.each_ref().map(|r| r.work.reverse_solves()),
                serial[6].value,
                serial[0].sha256()
            );
        }
        Ok(())
    }

    #[test]
    fn bandwidth_includes_moving_reference_gain() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        let out = b.node("out");
        b.named_voltage(
            "vin",
            input,
            GROUND,
            Source::Dc(0.7),
            Complex64::new(1., 0.),
        )?;
        let r = 1200.;
        let c = 1.4e-12;
        let edges = [
            PexElement {
                name: "R1".into(),
                terminals: (input, out),
                value: Ohms(r),
            },
            PexElement {
                name: "C1".into(),
                terminals: (out, GROUND),
                value: Farads(c),
            },
        ];
        let tags = [("R1", WireR), ("C1", GroundC)].map(|(name, kind)| PexTag {
            element_name: name.into(),
            net_name: VICTIM.into(),
            metal_layer: "M1".into(),
            kind,
            aggressor_net: None,
        });
        let pex = PexCircuit::new(b, &edges, &tags)?;
        // |H(f)|² = 1/(1+(f/fp)²). The half-power point relative to
        // |H(fr)| satisfies fc² = fp² + 2fr², with fr held fixed.
        let pole = 1. / (TAU * r * c);
        let reference = 0.6 * pole;
        let fc = (pole * pole + 2. * reference * reference).sqrt();
        let output = (out, GROUND);
        let band = pex.bandwidth(output, reference, 10. * pole, 1)?;
        assert_eq!(band.work.reverse_solves(), 2);
        assert!((band.value / fc - 1.).abs() < 1e-13);
        for e in band.elements {
            assert!((e.impact * fc / (pole * pole) + 1.).abs() < 1e-13);
        }
        assert!(pex.bandwidth(output, reference, pole, 1).is_err());
        assert!(pex.bandwidth(output, pole, reference, 1).is_err());
        Ok(())
    }

    #[test]
    fn named_diode_owners_cannot_shadow_pex_timing_parameters() -> Result<()> {
        let measure = |diode: &str, name: &str, delay: bool| {
            let mut mesh = Mesh::new(2)?;
            let (drive, out) = (mesh.drive, mesh.out);
            mesh.driver.diode(GROUND, out, 1e-14, 0.026);
            mesh.driver.record_sens_diode(diode, Default::default());
            mesh.edges[0].name = name.into();
            mesh.tags[0].element_name = name.into();
            let pex = mesh.build()?;
            if delay {
                pex.delay(
                    config(1),
                    STOP,
                    &CrossingSpec::new(drive, 0.83, Falling),
                    &CrossingSpec::new(out, LEVEL, Falling),
                )
            } else {
                pex.transient(config(1), STOP, crossing(out), 32)
            }
        };
        for delay in [false, true] {
            measure("D1", "D10.is", delay)?;
            for (diode, name) in [
                ("D1", "D1.is"),
                ("D1", "D1.vt"),
                ("d1", "D1.VT"),
                ("D1", "d1.rs"),
                ("D1", "mos1[0].w"),
            ] {
                assert_eq!(
                    measure(diode, name, delay).unwrap_err(),
                    error(format!("ambiguous PEX element {name}"))
                );
            }
        }
        Ok(())
    }

    #[test]
    fn invalid_extractions_and_measurements_fail_closed() -> Result<()> {
        let invalid = |edit: fn(&mut Mesh)| -> Result<()> {
            let mut mesh = Mesh::new(2)?;
            edit(&mut mesh);
            assert!(mesh.build().is_err());
            Ok(())
        };
        invalid(|m| m.tags[0].element_name = "Rmissing".into())?;
        invalid(|m| {
            m.edges[0].name = "Vin.dc".into();
            m.tags[0].element_name = "Vin.dc".into();
        })?;
        invalid(|m| m.tags[0].element_name = m.tags[1].element_name.to_ascii_uppercase())?;
        invalid(|m| m.edges[1].name = m.edges[0].name.clone())?;
        invalid(|m| {
            m.tags.pop();
        })?;
        invalid(|m| m.tags[0].metal_layer.clear())?;
        invalid(|m| m.tags[0].kind = GroundC)?;
        invalid(|m| m.tags[6].aggressor_net = None)?;
        invalid(|m| m.tags[6].aggressor_net = Some(VICTIM.into()))?;
        invalid(|m| m.edges[6].terminals.1 = GROUND)?;
        invalid(|m| m.edges[2].terminals.0 = Node(usize::MAX - 1))?;
        invalid(|m| m.edges[0].value = Ohms(0.))?;
        invalid(|m| m.edges[0].value = Ohms(-2.))?;
        invalid(|m| m.edges[0].value = Ohms(f64::INFINITY))?;
        invalid(|m| m.edges[2].value = Farads(0.))?;
        invalid(|m| m.edges[6].value = Farads(-1e-15))?;
        invalid(|m| m.edges[2].value = Farads(f64::NAN))?;
        invalid(|m| {
            m.driver.inductor(m.out, GROUND, 1e-9);
        })?;
        let mesh = Mesh::new(2)?;
        let node = mesh.out;
        let pex = mesh.build()?;
        let output = (node, GROUND);
        for hz in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(pex.ac(output, &[HZ, hz], 1).is_err());
        }
        assert!(pex.ac(output, &[], 1).is_err());
        assert!(pex.ac(output, &[HZ], 0).is_err());
        assert!(pex.ac((node, node), &[HZ], 1).is_err());
        let supply = pex.circuit().node("vdd").unwrap();
        assert!(pex.ac((supply, GROUND), &[HZ], 1).is_err());
        for threshold in [f64::NAN, f64::INFINITY, 2.] {
            let objective = TransientObjective::Crossing {
                node,
                threshold,
                direction: Falling,
            };
            assert!(pex.transient(config(1), STOP, objective, 2).is_err());
        }
        assert!(pex.transient(config(1), STOP, crossing(GROUND), 2).is_err());
        assert!(pex.transient(config(1), 0., crossing(node), 2).is_err());
        assert!(pex.transient(config(1), STOP, crossing(node), 0).is_err());
        assert!(pex.transient(config(0), STOP, crossing(node), 2).is_err());
        Ok(())
    }

    #[test]
    fn parallel_edges_keep_their_own_names_and_shares() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        b.named_voltage(
            "vin",
            input,
            GROUND,
            Source::Dc(0.7),
            Complex64::new(1., 0.),
        )?;
        b.resistor(input, out, 1200.);
        b.diode_with_capacitance(
            out,
            GROUND,
            1e-14,
            0.026,
            crate::DiodeCapacitance::new(1e-14, 0.95, 0.4, 0.5, 1e-12)?,
        );
        let edges = ["Cb", "Ca"].map(|name| PexElement {
            name: name.into(),
            terminals: (GROUND, out),
            value: Farads(2e-13),
        });
        let tags = ["cb", "ca"].map(|name| PexTag {
            element_name: name.into(),
            net_name: VICTIM.into(),
            metal_layer: name.into(),
            kind: GroundC,
            aggressor_net: None,
        });
        let pex = PexCircuit::new(b, &edges, &tags)?;
        for point in pex.ac((out, GROUND), &[HZ, 2. * HZ], 4)? {
            let r = point.magnitude;
            assert_eq!(r.top_k(1)[0].tag.element_name, "Ca");
            assert_eq!(r.layers[0].key, "ca");
            assert_eq!(r.top_k(3).len(), 2);
            assert!(r.top_k(0).is_empty());
            assert_eq!(r.elements[0].fraction, 0.5);
            assert!(r.elements[0].impact < 0.);
            assert_eq!(r.nets[0].total, r.total);
            assert!(r.coupling_pairs.is_empty());
        }
        let r = pex.transient(config(1), STOP, TransientObjective::Terminal(input), 3)?;
        assert!(r.work.replayed_steps > 0);
        assert_eq!(r.total.impact, 0.);
        assert_eq!(r.total.fraction, 0.);
        Ok(())
    }
}
