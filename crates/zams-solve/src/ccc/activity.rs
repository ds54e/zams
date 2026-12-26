//! Read-only replay of accepted states. No solver decisions or wall clocks
//! enter the profile. All reductions follow plan, node and sample order.
use super::{CccPlan, Circuit, Components, Pins, GROUND};
use crate::{error, linear::all_finite, Result};
use std::collections::BTreeMap;

/// Fractions of baseline work by stage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stages {
    pub eval: f64,
    pub assembly: f64,
    pub solve: f64,
    pub lte: f64,
    pub other: f64,
}

impl Stages {
    fn from_values([eval, assembly, solve, lte, other]: [f64; 5]) -> Self {
        Self {
            eval,
            assembly,
            solve,
            lte,
            other,
        }
    }

    fn weighted(self, seconds: [f64; 5]) -> f64 {
        [self.eval, self.assembly, self.solve, self.lte, self.other]
            .into_iter()
            .zip(seconds)
            .map(|(a, t)| a * t)
            .sum()
    }
}

#[derive(Default)]
struct Pair {
    ends: (usize, usize),
    last_step: usize,
    violations: usize,
}

impl Pair {
    fn mark(&mut self, step: usize) {
        if step != self.last_step {
            self.last_step = step;
            self.violations += 1;
        }
    }
}

struct Plate {
    other: usize,
    farads: f64,
    pair: usize,
}

struct Receiver {
    total: f64,
    plates: Vec<Plate>,
}

struct Partition {
    nodes: std::ops::Range<usize>,
    weights: [f64; 5],
}

impl Circuit {
    /// Per-row capacitances from the diagonal of the linear charge model.
    pub fn linear_capacitances(&self) -> Vec<f64> {
        let c = &self.core.q.lin;
        (0..c.dim()).map(|i| c.get(i, i).abs()).collect()
    }
}

/// Retains the last state, two divided differences per tracked node and
/// one dyadic exponent per CCC per interval.
pub struct ActivityProfile {
    partitions: Vec<Partition>,
    receivers: Vec<Receiver>,
    wakes: Vec<(usize, usize)>,
    pairs: Vec<Pair>,
    tolerance_v: f64,
    times: Option<[f64; 3]>,
    previous: Vec<f64>,
    tracked: Vec<(usize, [f64; 2])>,
    exponents: Vec<u8>,
}

impl CccPlan {
    /// Nominal fraction of accepted intervals allowed to violate the voltage budget.
    pub const TAU_VIOL: f64 = 0.01;

    /// Create a streaming profiler for this plan. Feed the initial state and
    /// accepted endpoints with `observe`, then call `evaluate_multirate_gate`.
    /// Use [Circuit::linear_capacitances] or provide bias-dependent totals.
    /// The voltage budget applies to both boundary disturbance and local LTE.
    /// Capacitances are indexed by assembled row. Only crossing plates need
    /// strictly positive totals.
    pub fn activity_profile(
        &self,
        circuit: &Circuit,
        totals: &[f64],
        tolerance_v: f64,
    ) -> Result<ActivityProfile> {
        let n = circuit.core.init.len();
        if self.partitions().is_empty() || &circuit.ccc_plan()? != self {
            return Err(error("expected a nonempty CCC plan for this circuit"));
        }
        if totals.len() != n || !tolerance_v.is_finite() || tolerance_v <= 0. {
            return Err(error(
                "invalid CCC capacitance dimensions or voltage budget",
            ));
        }
        let mut cut = vec![false; n];
        for supply in circuit.dc_boundaries(&[], |_| {})? {
            cut[supply.rail.0] = true;
        }
        let mut owners = vec![None; n];
        let mut controls = Vec::new();
        let mut partitions = Vec::with_capacity(self.partitions().len());
        let mut tracked = Vec::new();
        let mut nodes = Vec::new();
        for p in self.partitions() {
            nodes.clear();
            let mut stamps = 0;
            let mut solve = 0;
            for &arena in self.devices(p.id()) {
                let i = arena as usize;
                let layout = &circuit.core.layouts[i];
                stamps += layout.entries().len();
                solve += layout.rows().len().pow(2);
                nodes.extend(layout.internal_rows().filter(|&r| !layout.has_flow_row(r)));
                if let Pins::Mos([d, g, s, b, thermal, sub]) = circuit.core.recipes[i].0.ccc_pins() {
                    for row in [d, s] {
                        if row != GROUND && !cut[row.0] {
                            owners[row.0] = Some(p.id());
                            nodes.push(row.0);
                        }
                    }
                    controls.push((p.id(), g, b, sub));
                    if thermal!=GROUND {nodes.push(thermal.0);}
                }
            }
            nodes.sort_unstable();
            nodes.dedup();
            // Work proxies: device calls, stamp entries, local dense row
            // updates, voltage checks and one control visit per original CCC.
            let weights = [
                p.device_range().len() as f64,
                stamps.max(1) as f64,
                solve.max(1) as f64,
                nodes.len().max(1) as f64,
                1.,
            ];
            let start = tracked.len();
            if p.eligible() {
                tracked.extend(nodes.iter().map(|&row| (row, [0.; 2])));
            }
            partitions.push(Partition {
                nodes: start..tracked.len(),
                weights,
            });
        }

        let mut pairs = Vec::new();
        let mut indices = BTreeMap::new();
        let mut index = |a: usize, b: usize| {
            let ends = (a.min(b), a.max(b));
            *indices.entry(ends).or_insert_with(|| {
                pairs.push(Pair {
                    ends,
                    ..Default::default()
                });
                pairs.len() - 1
            })
        };
        let mut receivers = BTreeMap::new();
        for edge in self.cap_edges() {
            let (a, b, c) = circuit.core.capacitors[edge.capacitor];
            let pair = index(edge.a.index(), edge.b.index());
            for (node, other) in [(a.0, b.0), (b.0, a.0)] {
                let total = totals[node];
                if !total.is_finite() || total <= 0. || !c.is_finite() {
                    return Err(error("invalid crossing capacitance or nodal total"));
                }
                receivers
                    .entry(node)
                    .or_insert_with(|| Receiver {
                        total,
                        plates: Vec::new(),
                    })
                    .plates
                    .push(Plate {
                        other,
                        farads: c.abs(),
                        pair,
                    });
            }
        }
        // Recover the actual directed control pins. A different switching
        // drain in the same source CCC must not wake this consumer.
        let mut wakes = Vec::new();
        for (consumer, gate, bulk, sub) in controls {
            for (node, edges) in [
                (gate, self.gate_edges()),
                (bulk, self.bulk_edges()),
                (sub, self.bulk_edges()),
            ] {
                if let Some(&Some(driver)) = owners.get(node.0) {
                    if edges.binary_search(&(driver, consumer)).is_ok() {
                        wakes.push((node.0, index(driver.index(), consumer.index())));
                    }
                }
            }
        }
        wakes.sort_unstable();
        wakes.dedup();
        Ok(ActivityProfile {
            partitions,
            pairs,
            receivers: receivers.into_values().collect(),
            wakes,
            tolerance_v,
            times: None,
            previous: vec![0.; n],
            tracked,
            exponents: Vec::new(),
        })
    }
}

impl ActivityProfile {
    /// Feed the initial point, then each accepted endpoint exactly once.
    pub fn observe(&mut self, time_s: f64, volts: &[f64]) -> Result<()> {
        if volts.len() != self.previous.len() || !time_s.is_finite() || !all_finite(volts) {
            return Err(error("invalid CCC snapshot"));
        }
        if let Some([a, b, c]) = self.times {
            let h = time_s - c;
            if h <= 0. || !h.is_finite() {
                return Err(error("CCC times must increase strictly"));
            }
            let delta = |i: usize| (volts[i] - self.previous[i]).abs();
            let step = self.exponents.len() / self.partitions.len() + 1;
            for r in &self.receivers {
                let charge: f64 = r.plates.iter().map(|p| p.farads * delta(p.other)).sum();
                if charge / r.total > self.tolerance_v {
                    // Attribute one violation to each contributing pair,
                    // even with parallel stamps or both plates disturbed.
                    for p in &r.plates {
                        if delta(p.other) > 0. && p.farads > 0. {
                            self.pairs[p.pair].mark(step);
                        }
                    }
                }
            }
            for &(node, pair) in &self.wakes {
                if delta(node) > self.tolerance_v {
                    self.pairs[pair].mark(step);
                }
            }
            // Each new d23 and d123 becomes exactly the d12 and d012 of
            // the next stencil. Update every node, even after an LTE veto.
            let (span2, span3) = (time_s - b, time_s - a);
            self.exponents.extend(self.partitions.iter().map(|p| {
                let mut defect = 0_f64;
                for (row, history) in &mut self.tracked[p.nodes.clone()] {
                    let dv = volts[*row] - self.previous[*row];
                    if dv == 0. && *history == [0.; 2] {
                        continue;
                    }
                    let first = dv / h;
                    let second = (first - history[0]) / span2;
                    let third = (second - history[1]) / span3;
                    *history = [first, second];
                    let lte = third.abs() * h * h * h;
                    if !lte.is_finite() {
                        defect = f64::INFINITY;
                    } else if lte > defect {
                        defect = lte;
                    }
                }
                if step <= 2 || p.nodes.is_empty() {
                    0 // startup or mandatory fallback
                } else {
                    dyadic(defect, self.tolerance_v)
                }
            }));
            self.times = Some([b, c, time_s]);
        } else {
            self.times = Some([time_s; 3]);
        }
        self.previous.copy_from_slice(volts);
        Ok(())
    }

    /// Return dense domain IDs in plan order, numbered by first CCC.
    pub fn cluster_domains(&self, tau_viol: f64) -> Result<Vec<usize>> {
        if !(0.0..=1.).contains(&tau_viol) || self.exponents.is_empty() {
            return Err(error("expected a violation rate and at least one interval"));
        }
        let n = self.partitions.len();
        let steps = self.exponents.len() / n;
        let mut sets = Components::new(n);
        for pair in &self.pairs {
            if pair.violations as f64 / steps as f64 > tau_viol {
                sets.join(pair.ends.0, pair.ends.1);
            }
        }
        let mut ids = vec![None; n];
        let mut count = 0;
        Ok((0..n)
            .map(|i| {
                *ids[sets.root(i)].get_or_insert_with(|| {
                    count += 1;
                    count - 1
                })
            })
            .collect())
    }

    /// A merged domain takes the most restrictive member step on every
    /// interval. Average work per accepted interval, with separate stage costs.
    /// Supply fixed seconds and stage seconds in eval, assembly, solve, LTE,
    /// other order. The baseline runtime is their sum.
    pub fn analyze_activity(
        &self,
        tau_viol: f64,
        fixed_s: f64,
        stages_s: [f64; 5],
    ) -> Result<Activity> {
        let t0 = fixed_s + stages_s.iter().sum::<f64>();
        if fixed_s < 0. || stages_s.iter().any(|&v| v < 0.) || t0 <= 0. || !(1.15 * t0).is_finite()
        {
            return Err(error("invalid CCC baseline seconds"));
        }
        let ids = self.cluster_domains(tau_viol)?;
        let count = ids.iter().max().unwrap() + 1;
        let mut weights = vec![[0.; 5]; count];
        let mut totals = [0.; 5];
        for (p, &id) in self.partitions.iter().zip(&ids) {
            for (k, w) in p.weights.iter().enumerate() {
                weights[id][k] += w;
                totals[k] += w;
            }
        }
        let mut limits = vec![10; count];
        let mut work = vec![0.; count];
        for step in self.exponents.chunks_exact(ids.len()) {
            let rates = if count == ids.len() {
                step // unmerged domains already follow plan order
            } else if count == 1 {
                limits[0] = *step.iter().min().unwrap();
                &limits
            } else {
                limits.fill(10);
                for (&id, &j) in ids.iter().zip(step) {
                    limits[id] = limits[id].min(j);
                }
                &limits
            };
            for (sum, &j) in work.iter_mut().zip(rates) {
                *sum += f64::from(1024 >> j) / 1024.;
            }
        }
        let steps = self.exponents.len() / ids.len();
        let mut active = [0.; 5];
        let mut largest: f64 = 0.;
        for (w, sum) in weights.iter().zip(work) {
            let shares = std::array::from_fn(|k| w[k] / totals[k]);
            largest = largest.max(Stages::from_values(shares).weighted(stages_s) / t0);
            for k in 0..5 {
                active[k] += w[k] * sum;
            }
        }
        let fractions = Stages::from_values(std::array::from_fn(|k| {
            active[k] / totals[k] / steps as f64
        }));
        let t_mr = fixed_s + 1.15 * fractions.weighted(stages_s);
        Ok(Activity {
            domain_count: count,
            largest_domain_share: largest,
            fractions,
            t_mr,
        })
    }
}

// Error grows cubically. Multiplying by eight avoids log rounding at
// dyadic boundaries and keeps the maximum ratio at 1024.
fn dyadic(mut defect: f64, tolerance: f64) -> u8 {
    if defect * f64::from(1 << 30) <= tolerance {
        return 10;
    }
    // For positive normals the bit difference counts binary shifts.
    // A smaller tolerance mantissa borrows one exponent. Keep the exact
    // multiply loop for subnormals, whose leading bit can move.
    if defect >= f64::MIN_POSITIVE {
        let shifts = tolerance.to_bits().saturating_sub(defect.to_bits()) >> 52;
        return (shifts / 3) as u8;
    }
    let mut j = 0;
    while j < 10 && defect * 8. <= tolerance {
        j += 1;
        defect *= 8.;
    }
    j
}

#[derive(Clone, Copy, Debug)]
pub struct Activity {
    pub domain_count: usize,
    /// Domain's uncompressed stage seconds divided by total baseline
    /// seconds. Fixed work belongs to no domain.
    pub largest_domain_share: f64,
    pub fractions: Stages,
    pub t_mr: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Go,
    Hold,
    NoGo,
}

#[derive(Debug)]
pub struct Report {
    pub raw_ccc_count: usize,
    pub nominal: Activity,
    pub half: Activity,
    pub verdict: Verdict,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Go => "Go",
            Self::Hold => "Hold",
            Self::NoGo => "NoGo",
        }
    }
}

impl ActivityProfile {
    /// Evaluate both thresholds using the same frozen timings as
    /// [Self::analyze_activity]. A missed speedup or sensitivity check
    /// alone leaves the decision on Hold.
    pub fn evaluate_multirate_gate(&self, fixed_s: f64, stages_s: [f64; 5]) -> Result<Report> {
        let nominal = self.analyze_activity(CccPlan::TAU_VIOL, fixed_s, stages_s)?;
        let tau = CccPlan::TAU_VIOL;
        let steps = self.exponents.len() / self.partitions.len();
        let half = if self.pairs.iter().any(|pair| {
            let rate = pair.violations as f64 / steps as f64;
            rate > tau / 2. && rate <= tau
        }) {
            self.analyze_activity(tau / 2., fixed_s, stages_s)?
        } else {
            nominal // identical joins, weights and work
        };
        let t0 = fixed_s + stages_s.iter().sum::<f64>();
        let verdict = if nominal.t_mr > 29.57 || nominal.largest_domain_share > 0.60 {
            Verdict::NoGo
        } else if nominal.t_mr <= 24.6_f64.min(t0 / 1.5)
            && half.t_mr <= 29.57
            && nominal.largest_domain_share <= 0.40
        {
            Verdict::Go
        } else {
            Verdict::Hold
        };
        Ok(Report {
            raw_ccc_count: self.partitions.len(),
            nominal,
            half,
            verdict,
        })
    }
}

impl Report {
    /// Fixed keys, ordering and shortest round-trip decimal floats.
    pub fn canonical_json(&self) -> String {
        fn scenario(a: Activity, tau: f64) -> String {
            let f = a.fractions;
            format!(
                concat!(
                    r#"{{"tau_viol":{},"clustered_domain_count":{},"largest_domain_share":{},"#,
                    r#""A_eval":{},"A_assembly":{},"A_solve":{},"A_lte":{},"A_other":{},"T_MR":{}}}"#
                ),
                tau,
                a.domain_count,
                a.largest_domain_share,
                f.eval,
                f.assembly,
                f.solve,
                f.lte,
                f.other,
                a.t_mr
            )
        }
        format!(
            r#"{{"raw_ccc_count":{},"nominal":{},"half":{},"verdict":"{}"}}"#,
            self.raw_ccc_count,
            scenario(self.nominal, CccPlan::TAU_VIOL),
            scenario(self.half, CccPlan::TAU_VIOL / 2.),
            self.verdict.as_str()
        )
    }
}
