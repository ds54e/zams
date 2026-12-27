//! Adjoint-guided screening of a finite grid of cold DC operating points.
//!
//! Corner IDs are input indices. All outputs share a bias solve. Only the
//! nominal point and additional anchors need transpose solves, one per distinct
//! readout, independent of the number of process axes.
//!
//! Certification needs a supplied [CurvatureBound] or independent per-point
//! enclosures (see [AdjointCornerPruner::screen_enclosed]). A maximum
//! residual observed at a finite set of anchors cannot prove a bound elsewhere.
//! Without one the same search ranks candidates but must verify every point
//! before claiming completion. The certificate covers the requested worst
//! K values on this grid. Extrema between points are outside its scope.

use crate::{error, linear::Backend, voltage, BranchPool, Circuit, MosType, Result, SensOutput};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    Maximize,
    Minimize,
}

impl Direction {
    // All internal comparisons put the most adverse result first.
    fn risk(self, value: f64) -> f64 {
        match self {
            Self::Maximize => value,
            Self::Minimize => -value,
        }
    }
}

/// One independent physical coordinate in the circuit factory.
#[derive(Clone, Copy, Debug)]
pub enum Axis<'a> {
    /// Unit loading on a named [Circuit::dc_design] parameter, e.g. "vdd.dc",
    /// "rload", "d1.vt" or "mn.vto" (alias for signed "mn.vth0").
    Primitive(&'a str),
    /// Common temperature in Celsius of all MOS1 channels. All other elements
    /// must be temperature independent. Requires zero body effect and junction
    /// saturation currents, since DC has no adjoint columns for their shifts.
    Mos1Temperature,
}

/// A priori, per readout. Coordinates are divided by their grid half-ranges
/// so a volt, an ohm and a degree need not have comparable numerical scales.
///
/// For normalized x, y and every adjoint anchor a, the caller guarantees
///
/// `|J(x) - J(y) - g(a)·(x-y)| <= absolute + m2 (||x-a|| + ||y-a||) ||x-y||`.
///
/// This follows by integrating from y to x when twice `m2` bounds the spectral
/// norm of the normalized Hessian throughout the hull. For y=a this is the
/// ordinary quadratic Taylor remainder. Include solve, gradient and arithmetic
/// errors in `absolute`. Every available observation is checked against the
/// envelope. An observed contradiction aborts the run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurvatureBound {
    pub m2: f64,
    pub absolute: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CornerSpec {
    pub output: SensOutput,
    pub direction: Direction,
    /// Inclusive upper limit for Maximize, lower limit for Minimize.
    pub threshold: Option<f64>,
    pub bound: Option<CurvatureBound>,
}

#[derive(Clone, Debug)]
pub struct AdjointCornerPruner {
    pub nominal: usize,
    /// Take adjoints as well as exact values on the first ranked batch.
    /// Zero uses just the nominal adjoint.
    pub extra_anchors: usize,
    pub top_k: usize,
    pub batch_size: usize,
    /// Includes the nominal point and all additional anchors.
    pub max_evals: usize,
    /// Multiplicative padding on the remainder, at least one.
    pub safety: f64,
    pub workers: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScreenStatus {
    CertifiedComplete,
    BudgetLimited,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VerifiedCorner {
    pub corner_id: usize,
    pub value: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AdjointProbe<const D: usize> {
    pub corner_id: usize,
    pub value: f64,
    /// Physical units, in grid column order.
    pub gradient: [f64; D],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CornerScore {
    pub prediction: f64,
    /// Radius before safety padding. Empirical only when interval is absent.
    pub delta: f64,
    /// Intersection of the padded envelopes, in physical output units.
    pub interval: Option<[f64; 2]>,
    pub exact: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpecReport<const D: usize> {
    pub worst_corner_id: usize,
    pub worst_value: f64,
    /// Worst first, ascending ID for exact ties. Provisional if budget limited.
    pub top_k_verified: Vec<VerifiedCorner>,
    /// None for an absent limit or a pass still awaiting verification.
    pub passed: Option<bool>,
    pub observed_m2: f64,
    pub anchors: Vec<AdjointProbe<D>>,
    /// Indexed by absolute corner ID.
    pub scores: Vec<CornerScore>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PruningReport<const D: usize> {
    pub status: ScreenStatus,
    pub total_corners: usize,
    pub exact_spice_evals: usize,
    pub pruned_corners: usize,
    /// Fraction of the grid strictly dominated for every specification.
    /// Unresolved corners never count towards this fraction.
    pub pruning_ratio: f64,
    pub adjoint_solves: usize,
    /// Nominal first, then ascending ID within each risk-selected batch.
    pub verified_sequence: Vec<usize>,
    pub pruned_ids: Vec<usize>,
    /// In requested specification order.
    pub specs: Vec<SpecReport<D>>,
    pub sha256: String,
}

fn finite(x: f64) -> Result<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(error("non-finite corner score or sensitivity"))
    }
}

// Sparse chain rule from DC columns to the requested physical axes.
fn loadings(
    axis: Axis<'_>,
    coordinate: f64,
    circuit: &Circuit,
    parameters: &[(String, f64)],
) -> Result<Vec<(usize, f64)>> {
    let column = |name: &str| {
        let mut matches = parameters
            .iter()
            .enumerate()
            .filter_map(|(i, (key, _))| key.eq_ignore_ascii_case(name).then_some(i));
        let first = matches.next();
        match (first, matches.next()) {
            (Some(i), None) => Ok(i),
            _ => Err(error(format!("unknown or ambiguous DC corner axis {name}"))),
        }
    };
    match axis {
        Axis::Primitive(name) => {
            let name = name.to_ascii_lowercase();
            let label = name.strip_suffix(".vto").map(|m| format!("{m}.vth0"));
            Ok(vec![(column(label.as_deref().unwrap_or(&name))?, 1.)])
        }
        Axis::Mos1Temperature => {
            let t = coordinate + 273.15;
            let mut terms = Vec::new();
            for (i, (label, _)) in parameters.iter().enumerate() {
                let Some(name) = label.strip_suffix(".kp") else {
                    continue;
                };
                let Some(m) = circuit.mos1_instance(name) else {
                    continue;
                };
                if m.tnom != Some(coordinate)
                    || t <= 0.
                    || m.phi <= 0.1
                    || m.gamma != 0.
                    || m.isat != 0.
                    || m.js != 0.
                {
                    return Err(error(format!(
                        "unsupported MOS1 temperature law for {name}"
                    )));
                }
                // Differentiate Mos1::apply_temperature at the adjusted bias.
                // Eliminating nominal phi also handles different model TNOMs.
                let sign = if m.kind == MosType::Nmos { 1. } else { -1. };
                let eg = 1.16 - 7.02e-4 * t * t / (t + 1108.);
                let deg = -7.02e-4 * (1. - (1108. / (t + 1108.)).powi(2));
                let dphi = (m.phi - eg) / t + deg - 3. * (1.38064852e-23 / 1.6021766208e-19);
                terms.push((i, -1.5 * m.kp / t));
                terms.push((column(&format!("{name}.vth0"))?, 0.5 * (sign * dphi - deg)));
            }
            if terms.is_empty() {
                return Err(error("MOS1 temperature requires named MOS1 channels"));
            }
            Ok(terms)
        }
    }
}

struct Sample<const D: usize> {
    value: f64,
    gradient: Option<[f64; D]>,
}

fn evaluate<const D: usize>(
    mut circuit: Circuit,
    point: &[f64; D],
    axes: &[Axis<'_>; D],
    outputs: &[&SensOutput],
    probe: bool,
) -> Result<Vec<Sample<D>>> {
    if circuit.has_discrete_switches() || circuit.traits().osdi {
        return Err(error("corner screening requires smooth built-in devices"));
    }
    circuit.set_osdi_workers(1);
    let pairs = outputs
        .iter()
        .map(|o| o.resolve(&circuit))
        .collect::<Result<Vec<_>>>()?;
    let backend = &Backend::Sparse;
    if !probe {
        let bias = circuit.operating_point(None, None, backend)?;
        return pairs
            .into_iter()
            .map(|(p, n)| {
                Ok(Sample {
                    value: finite(voltage(&bias, p) - voltage(&bias, n))?,
                    gradient: None,
                })
            })
            .collect();
    }
    let table = circuit.dc_design(&pairs, backend)?;
    let columns = axes
        .iter()
        .zip(point)
        .map(|(&axis, &p)| loadings(axis, p, &circuit, &table.parameters))
        .collect::<Result<Vec<_>>>()?;
    table
        .points
        .into_iter()
        .map(|row| {
            let mut gradient = [0.; D];
            for (dp, terms) in gradient.iter_mut().zip(&columns) {
                *dp = finite(
                    terms
                        .iter()
                        .map(|&(i, weight)| row.derivatives[i].re * weight)
                        .sum(),
                )?;
            }
            Ok(Sample {
                value: finite(row.output.re)?,
                gradient: Some(gradient),
            })
        })
        .collect()
}

struct Grid<'a, const D: usize> {
    points: &'a [[f64; D]],
    scale: [f64; D],
}

impl<'a, const D: usize> Grid<'a, D> {
    fn new(points: &'a [[f64; D]]) -> Result<Self> {
        if D == 0 || points.is_empty() || points.iter().flatten().any(|v| !v.is_finite()) {
            return Err(error("expected a nonempty finite corner grid"));
        }
        let mut scale = [1.; D];
        for (i, unit) in scale.iter_mut().enumerate() {
            let (lo, hi) = points
                .iter()
                .fold((points[0][i], points[0][i]), |(lo, hi), p| {
                    (lo.min(p[i]), hi.max(p[i]))
                });
            if hi > lo {
                *unit = finite(hi - lo)? * 0.5;
                if *unit == 0. {
                    return Err(error("unrepresentable corner axis range"));
                }
            }
        }
        Ok(Self { points, scale })
    }

    fn distance2(&self, x: usize, y: usize) -> f64 {
        (0..D)
            .map(|i| ((self.points[x][i] - self.points[y][i]) / self.scale[i]).powi(2))
            .sum()
    }

    fn predict(&self, x: usize, y: usize, value: f64, gradient: &[f64; D]) -> Result<f64> {
        finite(
            value
                + (0..D)
                    .map(|i| gradient[i] * (self.points[x][i] - self.points[y][i]))
                    .sum::<f64>(),
        )
    }
}

struct Search<'a, const D: usize> {
    spec: &'a CornerSpec,
    output: usize,
    enclosed: bool,
    anchors: Vec<AdjointProbe<D>>,
    scores: Vec<CornerScore>,
    top: Vec<VerifiedCorner>,
    observed_m2: f64,
}

impl<'a, const D: usize> Search<'a, D> {
    fn new(spec: &'a CornerSpec, output: usize, n: usize) -> Result<Self> {
        if spec.threshold.is_some_and(|t| !t.is_finite())
            || spec.bound.is_some_and(|b| {
                !b.m2.is_finite() || b.m2 < 0. || !b.absolute.is_finite() || b.absolute < 0.
            })
        {
            return Err(error("invalid corner threshold or curvature bound"));
        }
        Ok(Self {
            spec,
            output,
            enclosed: false,
            anchors: Vec::new(),
            scores: vec![
                CornerScore {
                    prediction: 0.,
                    delta: 0.,
                    interval: None,
                    exact: None
                };
                n
            ],
            top: Vec::new(),
            observed_m2: 0.,
        })
    }

    fn nearest(&self, grid: &Grid<D>, id: usize) -> &AdjointProbe<D> {
        self.anchors
            .iter()
            .min_by(|a, b| {
                grid.distance2(id, a.corner_id)
                    .total_cmp(&grid.distance2(id, b.corner_id))
            })
            .expect("nominal probe precedes scoring")
    }

    fn observe(
        &mut self,
        grid: &Grid<D>,
        id: usize,
        sample: &Sample<D>,
        config: &AdjointCornerPruner,
    ) -> Result<()> {
        let value = sample.value;
        self.scores[id].exact = Some(value);
        let direction = self.spec.direction;
        self.top.push(VerifiedCorner {
            corner_id: id,
            value,
        });
        self.top.sort_by(|a, b| {
            direction
                .risk(b.value)
                .partial_cmp(&direction.risk(a.value))
                .unwrap()
                .then_with(|| a.corner_id.cmp(&b.corner_id))
        });
        self.top.truncate(config.top_k);

        // Record both directions of each available anchor/observation pair.
        let mut calibrate = |a: &AdjointProbe<D>, x, v: f64| -> Result<()> {
            let d2 = grid.distance2(x, a.corner_id);
            let residual = (v - grid.predict(x, a.corner_id, a.value, &a.gradient)?).abs();
            if let Some(b) = self.spec.bound {
                if residual > (b.absolute + b.m2 * d2).next_up() {
                    return Err(error(format!(
                        "Taylor bound contradicted at corner {x} from anchor {}",
                        a.corner_id
                    )));
                }
            }
            if d2 > 0. {
                self.observed_m2 = self.observed_m2.max(finite(residual / d2)?);
            }
            Ok(())
        };
        for a in &self.anchors {
            calibrate(a, id, value)?;
        }
        if let Some(gradient) = sample.gradient {
            let a = AdjointProbe {
                corner_id: id,
                value,
                gradient,
            };
            for (x, score) in self.scores.iter().enumerate() {
                if let Some(v) = score.exact {
                    calibrate(&a, x, v)?;
                }
            }
            self.anchors.push(a);
        }

        if let Some(b) = self.spec.bound {
            self.tighten(grid, id, value, b, config.safety)?;
        }
        Ok(())
    }

    // Translate the nearest tangent by the measured residual at y. The
    // gradient can drift by at most 2*m2 per normalized unit. Integrating
    // this drift gives a fresh interval even on value-only batches.
    fn tighten(
        &mut self,
        grid: &Grid<D>,
        y: usize,
        value: f64,
        bound: CurvatureBound,
        safety: f64,
    ) -> Result<()> {
        let a = self.nearest(grid, y);
        let (anchor, gradient) = (a.corner_id, a.gradient);
        let dy = grid.distance2(y, anchor).sqrt();
        for (x, score) in self.scores.iter_mut().enumerate() {
            let prediction = grid.predict(x, y, value, &gradient)?;
            let distance = if y == anchor {
                grid.distance2(x, y)
            } else {
                (grid.distance2(x, anchor).sqrt() + dy) * grid.distance2(x, y).sqrt()
            };
            let delta = finite(bound.absolute + bound.m2 * distance)?;
            let radius = safety * delta;
            let lo = finite((prediction - radius).next_down())?;
            let hi = finite((prediction + radius).next_up())?;
            let [old_lo, old_hi] = score.interval.unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            let interval = [old_lo.max(lo), old_hi.min(hi)];
            if interval[0] > interval[1]
                || score
                    .exact
                    .is_some_and(|v| v < interval[0] || v > interval[1])
            {
                return Err(error(format!(
                    "inconsistent corner envelope at {x} after verifying {y}"
                )));
            }
            // Keep the tangent responsible for the adverse endpoint.
            if match self.spec.direction {
                Direction::Maximize => hi < old_hi,
                Direction::Minimize => lo > old_lo,
            } {
                score.prediction = prediction;
                score.delta = delta;
            }
            score.interval = Some(interval);
        }
        Ok(())
    }

    // Bound the adjoint remainder on the finite grid, without inferring
    // curvature from observations. Even an arbitrarily poor tangent can only
    // widen the independently supplied enclosure. Round away from the center.
    fn enclose(&mut self, grid: &Grid<D>, bounds: &[Option<[f64; 2]>], safety: f64) -> Result<()> {
        let a = &self.anchors[0];
        for (id, (score, bound)) in self.scores.iter_mut().zip(bounds).enumerate() {
            let prediction = grid.predict(id, a.corner_id, a.value, &a.gradient)?;
            score.prediction = prediction;
            if let Some([lo, hi]) = *bound {
                score.delta = finite((prediction - lo).max(hi - prediction).next_up())?;
                let radius = (safety * score.delta).next_up();
                score.interval = Some([
                    finite((prediction - radius).next_down())?,
                    finite((prediction + radius).next_up())?,
                ]);
            }
        }
        self.enclosed = true;
        Ok(())
    }

    fn refresh_empirical(&mut self, grid: &Grid<D>, safety: f64) -> Result<()> {
        if self.spec.bound.is_none() {
            for id in 0..self.scores.len() {
                let a = self.nearest(grid, id);
                let prediction = grid.predict(id, a.corner_id, a.value, &a.gradient)?;
                let delta = finite(self.observed_m2 * grid.distance2(id, a.corner_id))?;
                finite(self.spec.direction.risk(prediction) + safety * delta)?;
                self.scores[id].prediction = prediction;
                self.scores[id].delta = delta;
            }
        }
        Ok(())
    }

    // Empirical scores can rank a batch, but only a curvature bound or
    // independent enclosures can prove dominance or a passing threshold.
    fn certified_risk(&self, id: usize) -> Option<f64> {
        if self.spec.bound.is_none() && !self.enclosed {
            return None;
        }
        let [lo, hi] = self.scores[id].interval?;
        Some(match self.spec.direction {
            Direction::Maximize => hi,
            Direction::Minimize => -lo,
        })
    }

    fn risk(&self, id: usize, safety: f64) -> f64 {
        self.certified_risk(id).unwrap_or_else(|| {
            let score = self.scores[id];
            self.spec.direction.risk(score.prediction) + safety * score.delta
        })
    }

    fn dominated(&self, id: usize, config: &AdjointCornerPruner) -> bool {
        self.top.len() == config.top_k
            && self.certified_risk(id).is_some_and(|risk| {
                risk < self.spec.direction.risk(self.top[config.top_k - 1].value)
            })
    }

    fn finish(self) -> SpecReport<D> {
        let worst = self.top[0];
        let passed = self.spec.threshold.and_then(|threshold| {
            let direction = self.spec.direction;
            let limit = direction.risk(threshold);
            if direction.risk(worst.value) > limit {
                return Some(false);
            }
            // A threshold may already be settled before the exact Top K.
            self.scores
                .iter()
                .enumerate()
                .all(|(i, s)| {
                    s.exact.is_some() || self.certified_risk(i).is_some_and(|risk| risk <= limit)
                })
                .then_some(true)
        });
        SpecReport {
            worst_corner_id: worst.corner_id,
            worst_value: worst.value,
            top_k_verified: self.top,
            passed,
            observed_m2: self.observed_m2,
            anchors: self.anchors,
            scores: self.scores,
        }
    }
}

impl AdjointCornerPruner {
    /// Build a fresh circuit only for a selected point. The factory must be
    /// deterministic and keep topology, device support and unlisted parameters
    /// fixed. For example, use `parse_netlist` on a deck with the given DC
    /// source, signed model VTOs, temperature and load substituted. A load
    /// capacitance has zero DC sensitivity.
    pub fn screen<const D: usize>(
        &self,
        points: &[[f64; D]],
        axes: [Axis<'_>; D],
        specs: &[CornerSpec],
        build: impl Fn(&[f64; D]) -> Result<Circuit> + Sync,
    ) -> Result<PruningReport<D>> {
        self.search(points, axes, specs, None, |id, outputs, probe| {
            let p = &points[id];
            evaluate(build(p)?, p, &axes, outputs, probe)
        })
    }

    /// Screen an indexed grid with independently certified voltage or current
    /// enclosures. The coordinates here are the DC voltage of one independent
    /// source. Other parameters may change arbitrarily provided the caller
    /// bounds the *whole* response at each index, including numerical error.
    /// None mandates a cold solve, e.g. on every face of a PVT box.
    ///
    /// Keep one anchor. A source voltage enters its KVL row with unit loading,
    /// so the corresponding entry of the DC adjoint is the source derivative.
    /// Use the same cold OP for its value as for every other point, including
    /// linear decks where dc_design can use a differently scaled primal LU.
    pub fn screen_enclosed(
        &self,
        points: &[[f64; 1]],
        source: &str,
        spec: &CornerSpec,
        enclosures: &[Option<[f64; 2]>],
        build: impl Fn(usize) -> Result<Circuit> + Sync,
    ) -> Result<PruningReport<1>> {
        if !self.safety.is_finite() || self.safety < 1. {
            return Err(error("corner safety must be finite and at least one"));
        }
        if self.extra_anchors != 0
            || spec.bound.is_some()
            || enclosures.len() != points.len()
            || enclosures
                .iter()
                .flatten()
                .any(|&[lo, hi]| !lo.is_finite() || !hi.is_finite() || lo > hi)
        {
            return Err(error("invalid corner enclosures or anchor configuration"));
        }
        let axis = format!("{source}.dc");
        self.search(
            points,
            [Axis::Primitive(&axis)],
            std::slice::from_ref(spec),
            Some(enclosures),
            |id, _, probe| {
                let mut circuit = build(id)?;
                if circuit.has_discrete_switches() || circuit.traits().osdi {
                    return Err(error("corner screening requires smooth built-in devices"));
                }
                circuit.set_osdi_workers(1);
                let (p, n) = spec.output.resolve(&circuit)?;
                let bias = circuit.operating_point(None, None, &Backend::Auto)?;
                let value = finite(voltage(&bias, p) - voltage(&bias, n))?;
                if !probe {
                    return Ok(vec![Sample {
                        value,
                        gradient: None,
                    }]);
                }
                let branch = circuit
                    .branch(source)
                    .ok_or_else(|| error("unknown DC voltage source"))?;
                let (matrix, _) = circuit.jacobians(0., &bias)?;
                let mut selector = vec![0.; bias.len()];
                for (node, sign) in [(p, 1.), (n, -1.)] {
                    if node != crate::GROUND {
                        selector[node.0] += sign;
                    }
                }
                let adjoint = crate::linear::solve_transpose(&matrix, &selector, &Backend::Sparse)?;
                Ok(vec![Sample {
                    value,
                    gradient: Some([finite(adjoint[branch.0])?]),
                }])
            },
        )
    }

    fn search<const D: usize>(
        &self,
        points: &[[f64; D]],
        axes: [Axis<'_>; D],
        specs: &[CornerSpec],
        enclosures: Option<&[Option<[f64; 2]>]>,
        sample: impl Fn(usize, &[&SensOutput], bool) -> Result<Vec<Sample<D>>> + Sync,
    ) -> Result<PruningReport<D>> {
        let grid = Grid::new(points)?;
        let n = points.len();
        if self.nominal >= n
            || self.top_k == 0
            || self.top_k > n
            || self.batch_size == 0
            || self.max_evals == 0
            || self.workers == 0
            || specs.is_empty()
            || !self.safety.is_finite()
            || self.safety < 1.
        {
            return Err(error("invalid corner screening configuration"));
        }
        let mut outputs = Vec::new();
        let mut searches = Vec::new();
        for spec in specs {
            let output = outputs
                .iter()
                .position(|&o| o == &spec.output)
                .unwrap_or_else(|| {
                    outputs.push(&spec.output);
                    outputs.len() - 1
                });
            searches.push(Search::new(spec, output, n)?);
        }
        let mut pending = (0..n).collect::<Vec<_>>();
        let mut verified_sequence = Vec::new();
        let mut pruned_ids = Vec::new();
        let mut batch = vec![self.nominal];
        let mut probe = true;
        let mut turn = 0;
        let mut adjoint_solves = 0;
        loop {
            let samples = BranchPool::map_sweep(
                batch.len(),
                self.workers,
                || Ok(()),
                |_, i| sample(batch[i], &outputs, probe),
            )?;
            if probe {
                adjoint_solves += batch.len() * outputs.len();
            }
            for (&id, rows) in batch.iter().zip(samples) {
                if let Some([lo, hi]) = enclosures.and_then(|bounds| bounds[id]) {
                    if !(lo..=hi).contains(&rows[0].value) {
                        return Err(error(format!("corner enclosure contradicted at {id}")));
                    }
                }
                for search in &mut searches {
                    search.observe(&grid, id, &rows[search.output], self)?;
                }
                verified_sequence.push(id);
            }
            if let Some(bounds) = enclosures {
                if probe {
                    searches[0].enclose(&grid, bounds, self.safety)?;
                }
            } else {
                for search in &mut searches {
                    search.refresh_empirical(&grid, self.safety)?;
                }
            }
            // Intersections only shrink and the verified Kth incumbent only
            // improves. A strict loss for every spec is therefore permanent.
            pending.retain(|&id| {
                if searches[0].scores[id].exact.is_some() {
                    return false;
                }
                if searches.iter().all(|s| s.dominated(id, self)) {
                    pruned_ids.push(id);
                    return false;
                }
                true
            });
            let budget = self.max_evals - verified_sequence.len();
            if pending.is_empty() || budget == 0 {
                break;
            }
            // Verify mandatory points first. This also establishes the
            // boundary incumbent before admitting any interior batch.
            if let Some(bounds) = enclosures {
                if probe {
                    probe = false;
                    batch = pending
                        .iter()
                        .copied()
                        .filter(|&i| bounds[i].is_none())
                        .take(budget)
                        .collect();
                    if !batch.is_empty() {
                        continue;
                    }
                }
            }
            probe = verified_sequence.len() == 1 && self.extra_anchors > 0;
            let size = if probe {
                self.extra_anchors
            } else {
                self.batch_size
            };
            let count = size.min(budget).min(pending.len());
            batch = self.select(&searches, &pending, count, turn);
            turn = (turn + count) % searches.len();
        }

        pruned_ids.sort_unstable();
        let status = if pending.is_empty() {
            ScreenStatus::CertifiedComplete
        } else {
            ScreenStatus::BudgetLimited
        };
        let mut report = PruningReport {
            status,
            total_corners: n,
            exact_spice_evals: verified_sequence.len(),
            pruned_corners: pruned_ids.len(),
            pruning_ratio: pruned_ids.len() as f64 / n as f64,
            adjoint_solves,
            verified_sequence,
            pruned_ids,
            specs: searches.into_iter().map(Search::finish).collect(),
            sha256: String::new(),
        };
        report.sha256 = report.digest(points, &axes, specs, self);
        Ok(report)
    }

    // Merge per-spec risk ranks round robin. Never compare amperes to volts.
    // The total order also makes selection at a tied batch boundary canonical.
    fn select<const D: usize>(
        &self,
        searches: &[Search<D>],
        pending: &[usize],
        count: usize,
        turn: usize,
    ) -> Vec<usize> {
        let mut candidates = Vec::new();
        for i in 0..searches.len() {
            let s = &searches[(turn + i) % searches.len()];
            let mut ids = pending
                .iter()
                .copied()
                .filter(|&id| !s.dominated(id, self))
                .collect::<Vec<_>>();
            let order = |&a: &usize, &b: &usize| {
                s.risk(b, self.safety)
                    .total_cmp(&s.risk(a, self.safety))
                    .then(a.cmp(&b))
            };
            if ids.len() > count {
                ids.select_nth_unstable_by(count, order);
                ids.truncate(count);
            }
            ids.sort_unstable_by(order);
            candidates.extend(ids.into_iter().enumerate().map(|(rank, id)| (rank, i, id)));
        }
        candidates.sort_unstable();
        let mut batch = std::collections::BTreeSet::new();
        for (_, _, id) in candidates {
            batch.insert(id);
            if batch.len() == count {
                break;
            }
        }
        batch.into_iter().collect()
    }
}

impl<const D: usize> PruningReport<D> {
    // Versioned little-endian words, length-prefixed variable records and raw
    // IEEE bits. Exclude worker count, timing and completion order.
    fn digest(
        &self,
        points: &[[f64; D]],
        axes: &[Axis<'_>; D],
        specs: &[CornerSpec],
        config: &AdjointCornerPruner,
    ) -> String {
        let mut bytes = b"zams.corner-pruning/1\0".to_vec();
        let mut word = |v: u64| bytes.extend(v.to_le_bytes());
        word(D as u64);
        word(self.total_corners as u64);
        word(config.top_k as u64);
        word(config.safety.to_bits());
        for axis in axes {
            match axis {
                Axis::Primitive(name) => {
                    word(1);
                    word(name.len() as u64);
                    for b in name.bytes() {
                        word(b as u64);
                    }
                }
                Axis::Mos1Temperature => word(2),
            }
        }
        for v in points.iter().flatten() {
            word(v.to_bits());
        }
        word((self.status == ScreenStatus::CertifiedComplete) as u64);
        word(self.adjoint_solves as u64);
        for ids in [&self.verified_sequence, &self.pruned_ids] {
            word(ids.len() as u64);
            for &id in ids {
                word(id as u64);
            }
        }
        word(specs.len() as u64);
        for (spec, result) in specs.iter().zip(&self.specs) {
            let names = match &spec.output {
                SensOutput::Voltage(p, n) => vec![p, n],
                SensOutput::Current(b) => vec![b],
            };
            word(names.len() as u64);
            for name in names {
                word(name.len() as u64);
                for b in name.bytes() {
                    word(b as u64);
                }
            }
            word((spec.direction == Direction::Maximize) as u64);
            word(spec.threshold.unwrap_or(f64::NAN).to_bits());
            word(spec.bound.is_some() as u64);
            if let Some(b) = spec.bound {
                word(b.m2.to_bits());
                word(b.absolute.to_bits());
            }
            word(result.passed.map_or(2, u64::from));
            word(result.observed_m2.to_bits());
            word(result.anchors.len() as u64);
            for a in &result.anchors {
                word(a.corner_id as u64);
                for x in a.gradient {
                    word(x.to_bits());
                }
            }
            word(result.top_k_verified.len() as u64);
            for v in &result.top_k_verified {
                word(v.corner_id as u64);
            }
            for s in &result.scores {
                word(s.prediction.to_bits());
                word(s.delta.to_bits());
                if let Some([lo, hi]) = s.interval {
                    word(lo.to_bits());
                    word(hi.to_bits());
                }
                word(s.exact.unwrap_or(f64::NAN).to_bits());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_netlist;
    use std::sync::atomic::{AtomicUsize, Ordering};

    // Reference path deliberately bypasses screening, sensitivity tables and
    // all data from previous operating points.
    fn exact(mut c: Circuit, output: &SensOutput) -> Result<f64> {
        let (p, n) = output.resolve(&c)?;
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        Ok(voltage(&x, p) - voltage(&x, n))
    }

    fn exhaustive<const D: usize>(
        points: &[[f64; D]],
        output: &SensOutput,
        build: impl Fn(&[f64; D]) -> Result<Circuit> + Sync,
    ) -> Result<Vec<f64>> {
        BranchPool::map_sweep(
            points.len(),
            4,
            || Ok(()),
            |_, id| exact(build(&points[id])?, output),
        )
    }

    fn check_certificate<const D: usize>(
        report: &PruningReport<D>,
        spec: usize,
        direction: Direction,
        truth: &[f64],
        k: usize,
    ) {
        assert_eq!(report.status, ScreenStatus::CertifiedComplete);
        assert_eq!(
            report.exact_spice_evals + report.pruned_corners,
            truth.len()
        );
        let result = &report.specs[spec];
        let mut order = (0..truth.len()).collect::<Vec<_>>();
        order.sort_by(|&a, &b| match direction {
            Direction::Minimize => truth[a].total_cmp(&truth[b]),
            Direction::Maximize => truth[b].total_cmp(&truth[a]),
        });
        assert_eq!(result.worst_corner_id, order[0]);
        assert_eq!(result.worst_value.to_bits(), truth[order[0]].to_bits());
        assert_eq!(result.top_k_verified.len(), k);
        for (row, &id) in result.top_k_verified.iter().zip(&order) {
            assert_eq!(row.corner_id, id);
            assert_eq!(row.value.to_bits(), truth[id].to_bits());
        }
        let cutoff = truth[order[k - 1]];
        for (id, (&value, score)) in truth.iter().zip(&result.scores).enumerate() {
            let [lo, hi] = score.interval.unwrap();
            assert!(
                lo <= value && value <= hi,
                "corner {id}: {value} outside [{lo}, {hi}]"
            );
            if let Some(v) = score.exact {
                assert_eq!(v.to_bits(), value.to_bits());
                assert!(report.verified_sequence.contains(&id));
            } else {
                assert!(report.pruned_ids.contains(&id));
                match direction {
                    Direction::Maximize => assert!(hi < cutoff),
                    Direction::Minimize => assert!(lo > cutoff),
                }
            }
        }
    }

    const AXES: [Axis; 5] = [
        Axis::Primitive("vdd.dc"),
        Axis::Mos1Temperature,
        Axis::Primitive("mn.vto"),
        Axis::Primitive("mp.vto"),
        Axis::Primitive("rload"),
    ];

    fn cmos(&[vdd, temp, vn, vp, load]: &[f64; 5]) -> Result<Circuit> {
        parse_netlist(&format!(
            ".temp {temp}
.options gmin=0 reltol=1e-10 abstol=1e-17 vntol=1e-13
Vdd dd 0 {vdd}
Vin in 0 0.56
.model nch nmos(level=1 kp=100u vto={vn} is=0)
.model pch pmos(level=1 kp=50u vto={vp} is=0)
Mn out in 0 0 nch w=10u l=1u
Mp out in dd dd pch w=20u l=1u
Rload out 0 {load}
Cload out 0 20f"
        ))
    }

    #[test]
    fn cmos_243_exhaustive_both_directions_top_three() -> Result<()> {
        let points = (0..243)
            .map(|id| {
                let z = |stride| f64::from((id / stride) % 3) - 1.;
                [
                    1.2 + 0.004 * z(1),
                    27. + 10. * z(3),
                    0.36 + 0.006 * z(9),
                    -0.34 - 0.004 * z(27),
                    24000. + 960. * z(81),
                ]
            })
            .collect::<Vec<_>>();
        // A priori bound, independent of the exhaustive results. Both devices
        // saturate over this box. Let p,n be their positive overdrives, d=p-n,
        // s=p+n and W=12 (R/24000) (300.15/T)^1.5 s, T in kelvin. KCL gives
        // Vout=W*d in [0.39,0.83], inside [n,Vdd-p]. From apply_temperature,
        // d'=-Eg', s'=-phi', with |Eg'|<0.00028, 0.0022<s'<0.0023,
        // |Eg''|<6.8e-7 and 1.35e-6<s''<1.7e-6 for 290.15..310.15 K.
        // In half-range coordinates d<0.117, W<7.06, ||grad d||<0.0088,
        // ||grad W||<0.31, ||H_d||<0.000069 and ||H_W||<0.013 (Frobenius).
        // Thus ||H_out|| <= W||H_d|| + d||H_W|| + 2||grad W|| ||grad d|| < 0.008.
        let specs = [Direction::Maximize, Direction::Minimize].map(|direction| CornerSpec {
            output: SensOutput::Voltage("out".into(), "0".into()),
            direction,
            threshold: Some(if direction == Direction::Maximize {
                0.8
            } else {
                0.55
            }),
            bound: Some(CurvatureBound {
                m2: 0.004,
                absolute: 1e-9,
            }),
        });
        let config = AdjointCornerPruner {
            nominal: 121,
            extra_anchors: 2,
            top_k: 3,
            batch_size: 4,
            max_evals: 36,
            safety: 1.25,
            workers: 4,
        };
        let builds = AtomicUsize::new(0);
        let report = config.screen(&points, AXES, &specs, |p| {
            builds.fetch_add(1, Ordering::Relaxed);
            cmos(p)
        })?;
        let truth = exhaustive(&points, &specs[0].output, cmos)?;
        println!(
            "CMOS: {} solves, {} pruned ({:.2}%), {} adjoints, order {:?}, sha256 {}",
            report.exact_spice_evals,
            report.pruned_corners,
            100. * report.pruning_ratio,
            report.adjoint_solves,
            report.verified_sequence,
            report.sha256
        );
        assert_eq!(builds.into_inner(), report.exact_spice_evals);
        assert_eq!(report.total_corners, 243);
        assert_eq!(report.adjoint_solves, 3);
        assert!(report.exact_spice_evals <= 36 && report.pruning_ratio >= 0.85);
        let serial = AdjointCornerPruner {
            workers: 1,
            ..config.clone()
        };
        assert_eq!(report, serial.screen(&points, AXES, &specs, cmos)?);
        for (i, s) in specs.iter().enumerate() {
            check_certificate(&report, i, s.direction, &truth, 3);
            let result = &report.specs[i];
            assert_eq!(result.passed, Some(i == 0));
            assert!(result.observed_m2 > 0.);
            // Equal-cost unranked sweep in declared grid order misses both
            // extremes. Both are in the first two adjoint-selected solves.
            assert!(report.verified_sequence[1..3].contains(&result.worst_corner_id));
            let baseline = truth[..report.exact_spice_evals]
                .iter()
                .map(|&v| s.direction.risk(v))
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(baseline < s.direction.risk(result.worst_value));
            println!(
                "{:?}: {:?}, unranked needs {} solves",
                s.direction,
                result.top_k_verified,
                result.worst_corner_id + 1
            );
        }

        // Independently check the physical chain rule, including temperature
        // and signed PMOS VTO. These extra probes belong to the test only.
        let nominal = &report.specs[0].anchors[0];
        for (axis, h) in [1e-6, 1e-3, 1e-6, 1e-6, 0.1].into_iter().enumerate() {
            let at = |step| {
                let mut p = points[config.nominal];
                p[axis] += step;
                exact(cmos(&p)?, &specs[0].output)
            };
            let fd = (at(h)? - at(-h)?) / (2. * h);
            assert!(
                (nominal.gradient[axis] / fd - 1.).abs() < 1e-6,
                "axis {axis}: {fd} vs {:?}",
                nominal.gradient
            );
        }
        Ok(())
    }

    fn limiter(&[v]: &[f64; 1]) -> Result<Circuit> {
        parse_netlist(&format!(
            ".options gmin=0 reltol=1e-10 abstol=1e-17 vntol=1e-13
Vin in 0 {v}
R1 in x 1k
D1 x 0 1e-12 0.026
R2 in mid 10k
R3 mid 0 10k"
        ))
    }

    fn limiter_spec() -> CornerSpec {
        // J=V(x)-Vin/2 peaks at q=1, q=R Is exp(V(x)/Vt)/Vt.
        // J''=-q/(Vt*(1+q)^3); q/(1+q)^3 <= 4/27 for q>=0.
        CornerSpec {
            output: SensOutput::Voltage("x".into(), "mid".into()),
            direction: Direction::Maximize,
            threshold: Some(0.23),
            bound: Some(CurvatureBound {
                m2: 0.3 * 0.3 * 2. / (27. * 0.026),
                absolute: 1e-9,
            }),
        }
    }

    fn limiter_config() -> AdjointCornerPruner {
        AdjointCornerPruner {
            nominal: 60,
            extra_anchors: 2,
            top_k: 1,
            batch_size: 4,
            max_evals: 121,
            safety: 1.1,
            workers: 1,
        }
    }

    #[test]
    fn enclosed_screen_rejects_shrinking_or_nonfinite_safety_before_solving() {
        let spec = CornerSpec {
            bound: None,
            ..limiter_spec()
        };
        for safety in [1_f64.next_down(), 0., -1., f64::NAN, f64::INFINITY] {
            let config = AdjointCornerPruner {
                nominal: 0,
                extra_anchors: 0,
                safety,
                ..limiter_config()
            };
            let result = config.screen_enclosed(
                &[[0.1], [0.2]],
                "vin",
                &spec,
                &[None, Some([0., 0.2])],
                |_| panic!("unexpected solve"),
            );
            assert!(result.unwrap_err().to_string().contains("safety"));
        }
    }

    #[test]
    fn empirical_intervals_cannot_prune_or_certify_a_pass() -> Result<()> {
        let spec = CornerSpec {
            bound: None,
            ..limiter_spec()
        };
        let config = AdjointCornerPruner {
            nominal: 1,
            extra_anchors: 0,
            max_evals: 1,
            ..limiter_config()
        };
        let points = [[0.1], [0.2]];
        let report = config.screen(
            &points,
            [Axis::Primitive("vin.dc")],
            std::slice::from_ref(&spec),
            limiter,
        )?;
        assert_eq!(report.status, ScreenStatus::BudgetLimited);
        assert_eq!(report.pruned_corners, 0);
        assert_eq!(report.specs[0].passed, None);

        // Even if empirical ranking starts storing intervals, a strict
        // predicted loss alone must never authorize a skip.
        let grid = Grid::new(&points)?;
        let mut search = Search::new(&spec, 0, points.len())?;
        let anchor = Sample {
            value: 0.1,
            gradient: Some([0.5]),
        };
        search.observe(&grid, 1, &anchor, &config)?;
        search.refresh_empirical(&grid, config.safety)?;
        search.scores[0].interval = Some([0.04, 0.06]);
        assert!(!search.dominated(0, &config));
        assert_eq!(search.finish().passed, None);
        Ok(())
    }

    #[test]
    fn indexed_enclosures_force_boundaries_and_touching_intervals() -> Result<()> {
        let points = [[1.], [1.1], [1.2], [1.3], [1.4]];
        let config = AdjointCornerPruner {
            nominal: 0,
            extra_anchors: 0,
            safety: 1.,
            workers: 4,
            ..limiter_config()
        };
        let spec = CornerSpec {
            output: SensOutput::Voltage("out".into(), "0".into()),
            direction: Direction::Maximize,
            threshold: None,
            bound: None,
        };
        let builds = AtomicUsize::new(0);
        let run = |bounds: &[Option<[f64; 2]>]| {
            config.screen_enclosed(&points, "vin", &spec, bounds, |id| {
                builds.fetch_add(1, Ordering::Relaxed);
                parse_netlist(&format!(
                    "Vin in 0 {}\nR1 in out 1k\nR2 out 0 1k",
                    points[id][0]
                ))
            })
        };
        let mut bounds = [
            None,
            Some([0.54, 0.56]),
            Some([0.59, 0.7]),
            Some([0.64, 0.66]),
            None,
        ];
        let report = run(&bounds)?;
        assert_eq!(report.status, ScreenStatus::CertifiedComplete);
        assert_eq!(report.verified_sequence, [0, 4, 2]);
        assert_eq!(report.pruned_ids, [1, 3]);
        assert_eq!(builds.load(Ordering::Relaxed), report.exact_spice_evals);
        assert_eq!(report.specs[0].worst_corner_id, 4);
        assert!(run(&bounds[..4]).is_err());
        bounds[2] = Some([0.6, f64::NAN]);
        assert!(run(&bounds).is_err());
        assert_eq!(builds.load(Ordering::Relaxed), 3);
        bounds[2] = Some([0.61, 0.71]);
        assert!(run(&bounds)
            .unwrap_err()
            .to_string()
            .contains("contradicted"));
        Ok(())
    }

    #[test]
    fn nonmonotone_diode_peak_and_cross_thread_bits() -> Result<()> {
        let points = (0..=120)
            .map(|i| [0.1 + 0.005 * f64::from(i)])
            .collect::<Vec<_>>();
        let mut config = limiter_config();
        let spec = limiter_spec();
        let axes = [Axis::Primitive("vin.dc")];
        let run =
            |c: &AdjointCornerPruner| c.screen(&points, axes, std::slice::from_ref(&spec), limiter);
        let one = run(&config)?;
        config.workers = 4;
        let four = run(&config)?;
        let pilot = run(&AdjointCornerPruner {
            max_evals: 3,
            ..config.clone()
        })?;
        assert_eq!(pilot.status, ScreenStatus::BudgetLimited);
        assert_eq!(pilot.exact_spice_evals, 3);
        assert_eq!(pilot.specs[0].passed, None);
        assert_eq!(pilot.specs[0].anchors, one.specs[0].anchors);
        // Value-only batches shrink a genuine upper bound even at corners
        // which were never simulated.
        assert!(one.pruned_ids.iter().any(|&i| {
            let old = pilot.specs[0].scores[i].interval.unwrap();
            let new = one.specs[0].scores[i].interval.unwrap();
            new[1] < old[1]
        }));
        let truth = exhaustive(&points, &spec.output, limiter)?;
        check_certificate(&one, 0, spec.direction, &truth, 1);
        let result = &one.specs[0];
        // Positive nominal slope sends the linear screen to the right rail.
        assert!(result.anchors[0].gradient[0] > 0.);
        assert!(result.worst_corner_id > config.nominal && result.worst_corner_id < 120);
        assert!(!one.verified_sequence[..3].contains(&result.worst_corner_id));
        assert!(one.pruned_corners > 0 && one.exact_spice_evals > 7);
        assert_eq!(one.sha256.len(), 64);
        assert_eq!(one.sha256, four.sha256);
        assert_eq!(one, four);
        assert_eq!(result.passed, Some(true));
        println!(
            "Diode peak {} at {:?}, {} solves, {} pruned, 1T=4T sha256 {}",
            result.worst_value,
            points[result.worst_corner_id],
            one.exact_spice_evals,
            one.pruned_corners,
            one.sha256
        );
        Ok(())
    }

    #[test]
    fn unverified_points_and_ties_are_never_counted_as_pruned() -> Result<()> {
        let mut config = limiter_config();
        config.nominal = 1;
        config.top_k = 2;
        let points = [[0.1], [0.4], [0.45], [0.5], [0.6], [0.7]];
        let axes = [Axis::Primitive("vin.dc")];
        let mut spec = limiter_spec();
        spec.bound = None;
        for budget in 1..=points.len() {
            config.max_evals = budget;
            let report = config.screen(&points, axes, std::slice::from_ref(&spec), limiter)?;
            assert_eq!(report.exact_spice_evals, budget);
            assert_eq!(report.adjoint_solves, budget.min(3));
            assert_eq!(report.pruned_corners, 0);
            let result = &report.specs[0];
            assert!(result.scores.iter().all(|s| s.interval.is_none()));
            if budget < points.len() {
                assert_eq!(report.status, ScreenStatus::BudgetLimited);
                assert_eq!(result.passed, None);
            } else {
                assert_eq!(report.status, ScreenStatus::CertifiedComplete);
                assert_eq!(result.passed, Some(true));
                assert!(result.observed_m2 > 0.);
            }
        }

        // All IDs tied with the Kth incumbent must survive. Canonical order
        // then breaks the tie independently of which one was nominal.
        config.nominal = 4;
        config.extra_anchors = 0;
        spec.bound = Some(CurvatureBound {
            m2: 0.,
            absolute: 0.,
        });
        let tied = config.screen(&[[0.4]; 6], axes, &[spec], limiter)?;
        assert_eq!(tied.adjoint_solves, 1);
        assert_eq!(tied.verified_sequence, [4, 0, 1, 2, 3, 5]);
        assert_eq!(tied.pruned_corners, 0);
        let top = &tied.specs[0].top_k_verified;
        assert_eq!((top[0].corner_id, top[1].corner_id), (0, 1));
        Ok(())
    }

    #[test]
    fn voltage_and_current_share_bias_and_partial_budget_cannot_imply_a_pass() -> Result<()> {
        let points = [[0.1], [0.4], [0.7]];
        let mut voltage_spec = limiter_spec();
        voltage_spec.threshold = Some(0.1);
        let current_spec = CornerSpec {
            output: SensOutput::Current("vin".into()),
            direction: Direction::Minimize,
            threshold: Some(-1.),
            bound: None,
        };
        let specs = [voltage_spec, current_spec];
        let mut config = AdjointCornerPruner {
            nominal: 1,
            extra_anchors: 0,
            max_evals: 1,
            ..limiter_config()
        };
        let run = |c: &AdjointCornerPruner| {
            c.screen(&points, [Axis::Primitive("vin.dc")], &specs, limiter)
        };
        let limited = run(&config)?;
        assert_eq!(limited.exact_spice_evals, 1);
        assert_eq!(limited.adjoint_solves, 2);
        assert_eq!(limited.specs[0].passed, Some(false));
        assert_eq!(limited.specs[1].passed, None);
        assert_eq!(limited.status, ScreenStatus::BudgetLimited);
        config.max_evals = points.len();
        let full = run(&config)?;
        assert_eq!(full.adjoint_solves, 2);
        assert_eq!(full.specs[1].passed, Some(true));
        let current = exhaustive(&points, &specs[1].output, limiter)?;
        for (score, value) in full.specs[1].scores.iter().zip(current) {
            assert_eq!(score.exact.unwrap().to_bits(), value.to_bits());
        }
        Ok(())
    }

    #[test]
    fn bad_inputs_unsupported_devices_and_contradictions_fail_closed() {
        let mut config = limiter_config();
        config.nominal = 1;
        let points = [[0.1], [0.4], [0.7]];
        let axes = [Axis::Primitive("vin.dc")];
        let invalid = |c: &AdjointCornerPruner, grid: &[[f64; 1]]| {
            assert!(c
                .screen(grid, axes, &[limiter_spec()], |_| panic!(
                    "unexpected solve"
                ))
                .is_err());
        };
        invalid(&config, &[]);
        invalid(&config, &[[0.1], [f64::NAN]]);
        invalid(
            &AdjointCornerPruner {
                max_evals: 0,
                ..config.clone()
            },
            &points,
        );
        for safety in [f64::NAN, f64::INFINITY, -1., 0., 0.99] {
            invalid(
                &AdjointCornerPruner {
                    safety,
                    ..config.clone()
                },
                &points,
            );
        }
        let unsupported = config.screen(&points, axes, &[limiter_spec()], |_| {
            parse_netlist("Vin in 0 0.4\nS1 in x in 0 10 1e9 0.3 0.1\nR1 x 0 1k\nR2 mid 0 1k")
        });
        assert!(unsupported
            .unwrap_err()
            .to_string()
            .contains("smooth built-in devices"));
        assert!(config
            .screen(
                &points,
                [Axis::Primitive("absent")],
                &[limiter_spec()],
                limiter
            )
            .is_err());
        let mut spec = limiter_spec();
        spec.bound = Some(CurvatureBound {
            m2: 0.,
            absolute: 0.,
        });
        let err = config.screen(&points, axes, &[spec], limiter).unwrap_err();
        assert!(err.to_string().contains("Taylor bound contradicted"));
    }
}
