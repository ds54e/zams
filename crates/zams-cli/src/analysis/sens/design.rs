//! Differentiate SPICE top-level parameters. Card differences require elaboration
//! only. A missing column invalidates the entire pullback for that variable.
#[path = "netlist.rs"]
pub(crate) mod netlist;

use super::*;
use crate::{deck::load_single_deck, expr::scalar, quoted};
use std::io::Write as _;
use std::{collections::BTreeSet, path::Path, time::Instant};
use zams_cli::json_envelope::Status;
use zams_solve::{
    adjoint::{CrossingDirection, TransientObjective as Objective},
    dbeta::MosSizing,
    voltage, AcMismatchParameter, SensitivityTable,
};

type Column = BTreeMap<String, f64>;
type Metrics = Vec<Metric>;

struct Metric {
    value: f64,
    gradient: Column,
    // Forward crossings carry the local voltage tolerance in seconds.
    // An instantaneous jump has no slew-dependent timing uncertainty.
    crossing_atol: Option<f64>,
}

impl Metric {
    fn new(value: f64, gradient: Column) -> Self {
        Self {
            value,
            gradient,
            crossing_atol: None,
        }
    }
}

fn single_point<T>(points: Vec<T>) -> Result<T> {
    let [point]: [T; 1] = points.try_into().map_err(|_| "expected one design point")?;
    Ok(point)
}

#[derive(Default)]
struct Work {
    plain: usize,
    taped: usize,
    reverse: usize,
    stencil: usize,
    fd: usize,
    refined: bool,
    accepted: u64,
    rejected: u64,
    // Timing is opt-in calibration telemetry, never used for search decisions.
    nanos: [u128; 5],
}

struct Request<'a> {
    path: &'a Path,
    flags: &'a Flags,
    workers: usize,
    analysis: &'a str,
    probes: Vec<&'a str>,
}

impl Request<'_> {
    fn load(&self, change: Option<(&str, f64)>) -> Result<LoadedDeck> {
        let mut flags = self.flags.clone();
        if let Some((key, value)) = change {
            let mut sets: Vec<_> = flags
                .get("--set")
                .into_iter()
                .flat_map(|s| s.split('\0'))
                .filter(|s| {
                    !s.split_once('=')
                        .is_some_and(|(k, _)| k.eq_ignore_ascii_case(key))
                })
                .map(str::to_owned)
                .collect();
            sets.push(format!("{key}={value:e}"));
            flags.insert("--set".into(), sets.join("\0"));
        }
        // Select the same source clauses as the corresponding standalone
        // analysis on every load, including overrides and stencil points.
        let mut deck = if flags.contains_key("--emit-ngspice") {
            let (cards, parasitics) =
                crate::deck::load_inputs(self.path, &flags, false, Some("tran"))?;
            let plan = crate::deck::DeckPlan::new(&cards, &flags, parasitics)?;
            validate_export(&cards, plan.template.point_count())?;
            plan.point(0, &plan.models)?
        } else {
            load_single_deck(self.path, &flags, false, Some(self.analysis))?
        };
        // The stencil sees R after local scaling. Keep only the solver's
        // per-copy coordinate for multipliers inherited from X calls.
        deck.rf.resistor_nominals.clear();
        deck.retain_zero_capacitance = matches!(self.analysis, "ac" | "tran");
        if let Some(depth) = flags.get("--diffusion-depth") {
            let depth = scalar(depth)?;
            let sizes = deck
                .elements()
                .iter()
                .filter(|e| matches!(e.kind, 'm' | 'n'))
                .map(|e| {
                    let get = |key: &str| {
                        e.args[1..]
                            .as_chunks::<2>()
                            .0
                            .iter()
                            .find(|[k, _]| k == key)
                            .map(|[_, s]| scalar(s))
                            .transpose()
                    };
                    let nf = get("nf")?.unwrap_or(1.);
                    if nf.fract() != 0. || nf > u32::MAX as f64 {
                        return Err("diffusion sizing requires integer nf".into());
                    }
                    let sizing = MosSizing {
                        width: get("w")?.ok_or("missing w")?,
                        length: get("l")?.ok_or("missing l")?,
                        fingers: nf as u32,
                        diffusion_depth: depth,
                    };
                    Ok((e.name.clone(), sizing))
                })
                .collect::<Result<Vec<_>>>()?;
            for (name, size) in sizes {
                deck.set_mos_sizing(&name, size)?;
            }
        }
        Ok(deck)
    }

    fn frequency(&self) -> Result<f64> {
        let hz = scalar(self.flags.get("--start").ok_or("expected --start HZ")?)?;
        if hz <= 0. || !hz.is_normal() {
            return Err("positive normal frequency required".into());
        }
        Ok(hz)
    }

    fn objective(&self, deck: &LoadedDeck, c: &Circuit, probe: &str) -> Result<Objective> {
        for (prefix, direction) in [
            ("rise(", CrossingDirection::Rising),
            ("fall(", CrossingDirection::Falling),
        ] {
            if let Some(pair) = probe
                .split_at_checked(prefix.len())
                .filter(|(head, _)| head.eq_ignore_ascii_case(prefix))
                .and_then(|(_, s)| s.strip_suffix(')'))
            {
                let (name, level) = pair.split_once(',').ok_or("expected NODE,LEVEL")?;
                let (node, _) = deck.resolve_pair(&format!("v({name})"), c)?;
                return Ok(Objective::Crossing {
                    node,
                    threshold: scalar(level)?,
                    direction,
                });
            }
        }
        let (p, n) = deck.resolve_pair(probe, c)?;
        Ok(if n == GROUND {
            Objective::Terminal(p)
        } else {
            Objective::Differential { p, n }
        })
    }

    fn tran(
        &self,
        deck: &LoadedDeck,
        c: Circuit,
        keys: Option<&BTreeSet<String>>,
        work: &mut Work,
    ) -> Result<Metrics> {
        let stop = deck.tran.ok_or("expected .tran")?.1;
        if keys.is_some() {
            deck.check_transient_adjoint("tran-sens")?;
        }
        let objectives = self
            .probes
            .iter()
            .map(|p| self.objective(deck, &c, p))
            .collect::<Result<Vec<_>>>()?;
        let mut config = deck.transient_config()?;
        let vntol = config.atol;
        config.uic = deck.uic;
        config.osdi_workers = self.workers;
        config.policy_inputs = crate::sim::deck_policy_inputs(deck)?;
        config.observe_trajectory_hash = crate::outcome::json();
        let axes = keys.map(|_| transient_parameters(deck, &c)).transpose()?;
        let resistances = deck.resistances(&c)?;
        let mut sim = if deck.uic {
            if keys.is_some() {
                return Err("UIC requires paired forward solves".into());
            }
            zams_solve::Simulator::new(c, config, vec![], false)
                .map_err(crate::outcome::execution)?
        } else {
            resistances
                .start(c, config, vec![])
                .map_err(crate::outcome::execution)?
        };
        if let Some(axes) = axes {
            let recording = resistances.record(&mut sim, stop);
            work.accepted += sim.stats.accepted;
            work.rejected += sim.stats.rejected;
            let tape = recording?;
            crate::sim::observe_run(&sim, 0)?;
            let mut names = Vec::new();
            let mut params = Vec::new();
            for (name, param) in axes.labels.into_iter().zip(axes.params) {
                let key = name.to_ascii_lowercase();
                if keys.unwrap().contains(&key) {
                    names.push(key);
                    params.push(param);
                }
            }
            return objectives
                .into_iter()
                .map(|obj| {
                    work.reverse += 1;
                    let start = Instant::now();
                    let result = tape.objective_gradient(obj, &params, self.workers);
                    work.nanos[2] += start.elapsed().as_nanos();
                    let (v, g) = result?;
                    Ok(Metric::new(
                        v,
                        names
                            .iter()
                            .cloned()
                            .zip(g.into_iter().map(|d| d.derivative))
                            .collect(),
                    ))
                })
                .collect();
        }
        let mut hits = vec![None; objectives.len()];
        resistances
            .check(sim.time, &sim.x)
            .map_err(crate::outcome::execution)?;
        while sim.time < stop {
            let incoming = sim.x.clone();
            let (step, _) = sim.step(stop)?;
            resistances
                .check_endpoint(&sim, &step)
                .map_err(crate::outcome::execution)?;
            for (&obj, hit) in objectives.iter().zip(&mut hits) {
                if hit.is_some() {
                    continue;
                }
                if let Objective::Crossing {
                    node,
                    threshold,
                    direction,
                } = obj
                {
                    let sign = if direction == CrossingDirection::Rising {
                        1.
                    } else {
                        -1.
                    };
                    let f = |u| sign * (step.node_at(node, u) - threshold);
                    // At a source slope change the outgoing projection can
                    // jump at fixed charge before this polynomial begins.
                    if sign * (voltage(&incoming, node) - threshold) < 0. && f(0.) >= 0. {
                        *hit = Some((step.start, 0.));
                        continue;
                    }
                    // Split a quadratic at its vertex to catch two roots in one step.
                    let a = 2. * (f(1.) + f(0.) - 2. * f(0.5));
                    let mid = if a == 0. {
                        0.5
                    } else {
                        ((a + f(0.) - f(1.)) / (2. * a)).clamp(0., 1.)
                    };
                    for (mut l, mut r) in [(0., mid), (mid, 1.)] {
                        if f(l) < 0. && f(r) >= 0. {
                            for _ in 0..55 {
                                let u = (l + r) * 0.5;
                                if f(u) < 0. {
                                    l = u
                                } else {
                                    r = u
                                }
                            }
                            // Differentiate the same dense quadratic at the root.
                            // Its coordinate runs from 0 to 1 over this step.
                            let dt = step.end - step.start;
                            let slew = (f(1.) - f(0.) + a * (2. * r - 1.)).abs() / dt;
                            let atol = vntol / slew;
                            // A grazing root must not give an infinite error budget.
                            *hit = Some((
                                step.start + r * dt,
                                if atol.is_finite() { atol } else { 0. },
                            ));
                            break;
                        }
                    }
                    // The dense polynomial ends on the incoming side of a
                    // jump. The settled state at the same time owns its edge.
                    if hit.is_none() && f(1.) < 0. && sign * (sim.voltage(node) - threshold) >= 0. {
                        *hit = Some((step.end, 0.));
                    }
                }
            }
        }
        work.accepted += sim.stats.accepted;
        work.rejected += sim.stats.rejected;
        crate::sim::observe_run(&sim, 0)?;
        objectives
            .into_iter()
            .zip(hits)
            .map(|(obj, hit)| {
                let (value, crossing_atol) = match obj {
                    Objective::Terminal(n) => (voltage(&sim.x, n), None),
                    Objective::Differential { p, n } => {
                        (voltage(&sim.x, p) - voltage(&sim.x, n), None)
                    }
                    _ => {
                        let (time, atol) = hit.ok_or_else(|| {
                            crate::Exit::Inconclusive.error("no threshold crossing")
                        })?;
                        (time, Some(atol))
                    }
                };
                Ok(Metric {
                    value,
                    gradient: Column::new(),
                    crossing_atol,
                })
            })
            .collect()
    }

    fn measure(
        &self,
        deck: &LoadedDeck,
        keys: Option<&BTreeSet<String>>,
        work: &mut Work,
    ) -> Result<Metrics> {
        let grad = keys.is_some();
        let mut c = circuit(deck)?;
        c.set_osdi_workers(self.workers);
        let backend = &Backend::Auto;
        if self.analysis == "tran" {
            return self.tran(deck, c, keys, work);
        }
        deck.resistances(&c)?.check_implicit_dc(&c)?;
        if grad {
            work.reverse += self.probes.len();
        }
        if self.analysis == "stb" {
            let grid = lti::prepare_sweep(deck, "stb", self.flags)?;
            let probe = &deck.stb.as_ref().ok_or("missing .stb")?.probe;
            let params: Vec<_> = keys
                .into_iter()
                .flatten()
                .cloned()
                .map(AcMismatchParameter::Primitive)
                .collect();
            let columns = [vec![(0, 1.)]];
            let report = super::super::acmatch::lowest_refined_margins(
                &c,
                (probe, &grid),
                &params,
                if grad { &columns } else { &[] },
                None,
                self.workers,
                backend,
            )?;
            return self
                .probes
                .iter()
                .map(|&name| {
                    let m = match name {
                        "pm" => &report.phase_margin_deg,
                        "ugbw" => &report.unity_gain_hz,
                        "gm" => &report.gain_margin_db,
                        _ => return Err("STB expects pm, ugbw or gm".into()),
                    }
                    .as_ref()
                    .ok_or_else(|| {
                        crate::Exit::Inconclusive.error(format!("unresolved STB metric {name}"))
                    })?;
                    if m.derivatives.len() != report.parameters.len() {
                        return Err(format!("incomplete STB derivatives for {name}").into());
                    }
                    Ok(Metric::new(
                        m.value,
                        report
                            .parameters
                            .iter()
                            .map(|p| p.0.clone())
                            .zip(m.derivatives.iter().copied())
                            .collect(),
                    ))
                })
                .collect();
        }
        let pairs = self
            .probes
            .iter()
            .map(|s| deck.resolve_pair(s, &c))
            .collect::<Result<Vec<_>>>()?;
        let plain = |v| Metric::new(v, Column::new());
        let start = Instant::now();
        let values = match self.analysis {
            "dc" if grad => table(
                c.dc_design(&pairs, backend)
                    .map_err(crate::outcome::execution)?,
                false,
            ),
            "dc" => {
                let x = deck
                    .resistances(&c)?
                    .operating_point(&mut c, 0., None, None)
                    .map_err(crate::outcome::execution)?;
                Ok(pairs
                    .iter()
                    .map(|&(p, n)| plain(voltage(&x, p) - voltage(&x, n)))
                    .collect())
            }
            "ac" if grad => table(
                c.ac_design(self.frequency()?, &pairs, backend)
                    .map_err(crate::outcome::execution)?,
                true,
            ),
            "ac" => single_point(
                c.map_ac_frequencies(&[self.frequency()?], None, self.workers, backend, |pt| {
                    let v = |n: Node| {
                        if n == GROUND {
                            Default::default()
                        } else {
                            pt.x[n.0]
                        }
                    };
                    pairs
                        .iter()
                        .map(|&(p, n)| plain((v(p) - v(n)).abs()))
                        .collect()
                })
                .map_err(crate::outcome::execution)?,
            ),
            "noise" if pairs.len() == 1 => {
                let source = self
                    .flags
                    .get("--source")
                    .ok_or("expected --source for noise")?;
                // The adjoint computes output PSD without using the input
                // drive. Bind it just as the forward noise solve does.
                let source = deck.element_name(source)?;
                c.xf_source(source).map_err(crate::outcome::input)?;
                if grad {
                    table(
                        c.noise_sensitivity(&[self.frequency()?], pairs[0], None, backend)
                            .map_err(crate::outcome::execution)?,
                        false,
                    )
                } else {
                    let points = c
                        .noise_sweep_with_workers(
                            &[self.frequency()?],
                            pairs[0],
                            source,
                            self.workers,
                            backend,
                        )
                        .map_err(crate::outcome::execution)?;
                    Ok(vec![plain(single_point(points)?.output_psd)])
                }
            }
            _ => Err("expected dc, ac, tran, stb or single-probe noise".into()),
        };
        work.nanos[4] += start.elapsed().as_nanos();
        values
    }

    fn solve(
        &self,
        deck: &LoadedDeck,
        keys: Option<&BTreeSet<String>>,
        work: &mut Work,
    ) -> Result<Metrics> {
        let start = Instant::now();
        let reverse = work.nanos[2];
        let tape = keys.is_some() && self.analysis == "tran";
        if tape {
            work.taped += 1
        } else {
            work.plain += 1
        }
        let result = self.measure(deck, keys, work);
        work.nanos[usize::from(tape)] += start.elapsed().as_nanos() - (work.nanos[2] - reverse);
        let values = result?;
        if values.len() != self.probes.len() || values.iter().any(|m| !m.value.is_finite()) {
            return Err("missing or nonfinite metric".into());
        }
        Ok(values)
    }
}

fn table(t: SensitivityTable, magnitude: bool) -> Result<Metrics> {
    t.points
        .into_iter()
        .map(|p| {
            let v = p.output;
            if p.derivatives.len() != t.parameters.len() {
                return Err("incomplete design derivatives".into());
            }
            if magnitude && v.abs() == 0. {
                return Err("magnitude kink".into());
            }
            let mut d = Column::new();
            for ((key, _), z) in t.parameters.iter().zip(p.derivatives) {
                let value = if magnitude {
                    (v.re * z.re + v.im * z.im) / v.abs()
                } else {
                    z.re
                };
                if d.insert(key.to_ascii_lowercase(), value).is_some() {
                    return Err("ambiguous derivative".into());
                }
            }
            Ok(Metric::new(if magnitude { v.abs() } else { v.re }, d))
        })
        .collect()
}

fn same_cell(a: &LoadedDeck, b: &LoadedDeck) -> bool {
    a.selected_cells.len() == b.selected_cells.len()
        && a.selected_cells
            .iter()
            .zip(&b.selected_cells)
            .all(|(a, b)| a.model == b.model && a.bounds == b.bounds)
}

fn difference(a: &LoadedDeck, b: &LoadedDeck, span: f64) -> Option<Column> {
    if !a.same_non_element_state(b) || a.elements().len() != b.elements().len() {
        return None;
    }
    let mut d = Column::new();
    for (x, y) in a.elements().iter().zip(b.elements()) {
        if (x.kind, &x.name, &x.nodes, x.ac, x.multiplier)
            != (y.kind, &y.name, &y.nodes, y.ac, y.multiplier)
            || x.args.len() != y.args.len()
        {
            return None;
        }
        for (i, (lo, hi)) in x.args.iter().zip(&y.args).enumerate() {
            if lo == hi {
                continue;
            }
            let name = match x.kind {
                'm' | 'n' if i > 0 && i % 2 == 0 => format!("{}.{}", x.name, x.args[i - 1]),
                'r' | 'c' | 'l' if i == 0 => x.name.clone(),
                'i' | 'v'
                    if crate::deck::dc_source_value(&x.args).is_some()
                        && crate::deck::dc_source_value(&y.args).is_some() =>
                {
                    format!("{}.dc", x.name)
                }
                _ => return None,
            };
            let mut delta = scalar(hi).ok()? - scalar(lo).ok()?;
            // Hierarchy expansion divides scalar R by the inherited M, but
            // the solver differentiates the resistance of one copy. Both
            // sides must match the nominal M above or the column uses FD.
            if x.kind == 'r' && x.args.len() == 1 {
                delta *= x.multiplier;
            }
            if delta != 0. && d.insert(name.to_ascii_lowercase(), delta / span).is_some() {
                return None;
            }
        }
    }
    (!d.is_empty()).then_some(d)
}

// A zero-valued offset has no intrinsic unit scale. Estimate it from the
// largest fractional change it induces on a nonzero device or model field.
// Include model cards even though their derivatives require forward solves.
fn relative_change(base: &LoadedDeck, side: &LoadedDeck) -> f64 {
    let mut largest = 0_f64;
    let mut observe = |a: f64, b: f64| {
        if a != 0. {
            largest = largest.max(((b - a) / a).abs());
        }
    };
    for (a, b) in base.elements().iter().zip(side.elements()) {
        if a.name != b.name || a.kind != b.kind {
            continue;
        }
        observe(a.multiplier, b.multiplier);
        if let (Some(x), Some(y)) = (a.ac, b.ac) {
            observe(x.abs(), y.abs());
        }
        for (x, y) in a.args.iter().zip(&b.args) {
            if x != y {
                if let (Ok(x), Ok(y)) = (scalar(x), scalar(y)) {
                    observe(x, y);
                }
            }
        }
    }
    for (name, a) in &base.models {
        if let Some(b) = side.models.get(name) {
            for ((k, x), (l, y)) in a.numeric.iter().zip(&b.numeric) {
                if k == l {
                    observe(*x, *y);
                }
            }
        }
    }
    largest
}

// The two off-nominal evaluations are either opposite sides of x or
// successive points on the same side. In the latter case h is signed.
#[derive(Clone, Copy)]
struct FdStencil {
    x: f64,
    h: f64,
    interior: bool,
}

impl FdStencil {
    fn points(self) -> [f64; 2] {
        if self.interior {
            [self.x + self.h, self.x + 2. * self.h]
        } else {
            [self.x - self.h, self.x + self.h]
        }
    }

    fn slopes(self, nominal: &Metrics, a: &Metrics, b: &Metrics) -> Vec<f64> {
        let [lo, hi] = self.points();
        nominal
            .iter()
            .zip(a)
            .zip(b)
            .map(|((v, a), b)| {
                if self.interior {
                    (4. * (a.value - v.value) - (b.value - v.value)) / (2. * self.h)
                } else {
                    (b.value - a.value) / (hi - lo)
                }
            })
            .collect()
    }
}

const COARSE_RTOL: f64 = 1e-7;
const FINE_RTOL: f64 = 1e-8;

impl Request<'_> {
    fn step(&self, deck: &LoadedDeck, name: &str, x: f64, work: &mut Work) -> f64 {
        const RELATIVE: f64 = 1e-5;
        if x != 0. {
            return x.abs() * RELATIVE;
        }
        // Probe by elaboration only. Either sign can be outside the model
        // domain, and a small first probe can round away on a large card.
        let start = Instant::now();
        let mut h = RELATIVE;
        for _ in 0..6 {
            let change = [h, -h].into_iter().find_map(|y| {
                work.stencil += 1;
                let side = self.load(Some((name, y))).ok()?;
                same_cell(deck, &side).then(|| relative_change(deck, &side))
            });
            let Some(change) = change else {
                h *= 1e-3;
                continue;
            };
            if change == 0. {
                if (RELATIVE..RELATIVE.recip()).contains(&h) {
                    h /= RELATIVE;
                    continue;
                }
                // A zero card or unused variable supplies no relative scale.
                h = h.min(RELATIVE);
                break;
            }
            // Grow just enough to separate the cards from roundoff. For
            // example, aiming for a full 1e-5 change in 100k + sin(x)
            // would step by a radian and measure the wrong local slope.
            let floor = f64::EPSILON.sqrt();
            let target = if change < floor / 2. {
                floor
            } else if change > 10. * RELATIVE {
                RELATIVE
            } else {
                break;
            };
            let next = h * (target / change);
            if !next.is_normal() {
                break;
            }
            h = next;
        }
        work.nanos[3] += start.elapsed().as_nanos();
        h
    }

    // A caller that binds scalar measurements separately can check them
    // per readout before comparing the circuit cards on each eligible side.
    fn stencil_with(
        &self,
        deck: &LoadedDeck,
        name: &str,
        x: f64,
        h: f64,
        work: &mut Work,
        mut prepare_side: impl FnMut(&mut LoadedDeck),
    ) -> Result<Option<Column>> {
        let start = Instant::now();
        let mut sides = Vec::new();
        for y in [x - h, x + h] {
            work.stencil += 1;
            if let Ok(other) = self.load(Some((name, y))) {
                if same_cell(deck, &other) {
                    let mut other = other;
                    prepare_side(&mut other);
                    sides.push((y, other))
                }
            }
        }
        // At an inclusive model boundary use the interior one-sided card map.
        let result = match &sides[..] {
            [(l, a), (r, b)] => {
                let left = difference(a, deck, x - l);
                let right = difference(deck, b, r - x);
                match (left, right) {
                    (Some(lhs), Some(rhs))
                        if lhs.len() == rhs.len()
                            && lhs.iter().all(|(k, d)| {
                                rhs.get(k)
                                    .is_some_and(|e| (d - e).abs() <= 1e-3 * d.abs().max(e.abs()))
                            }) =>
                    {
                        difference(a, b, r - l)
                    }
                    _ => None,
                }
            }
            [(y, a)] => difference(deck, a, y - x),
            _ => None,
        };
        work.nanos[3] += start.elapsed().as_nanos();
        Ok(result)
    }

    // Compare errors in the units of the readout, before division by
    // the parameter span. A second difference has absolute weights 1,2,1.
    fn transient_floors(
        &self,
        base: &LoadedDeck,
        nominal: &Metrics,
        a: &Metrics,
        b: &Metrics,
    ) -> Result<Vec<f64>> {
        let config = base.transient_config()?;
        let rtol = config.rtol.min(COARSE_RTOL);
        let current = base
            .options
            .get("abstol")
            .map_or(Ok(1e-12), |s| scalar(s))?;
        Ok(self
            .probes
            .iter()
            .zip(nominal)
            .enumerate()
            .map(|(i, (probe, v))| {
                // Both stencil points are forward solves even when the nominal
                // uses a tape. Use the better resolved edge so a single shallow
                // crossing cannot mask a timing discontinuity.
                let atol = match (a[i].crossing_atol, b[i].crossing_atol) {
                    (Some(left), Some(right)) => config.min_step.max(left.min(right)),
                    _ if probe.starts_with(['i', 'I']) => current,
                    _ => config.atol,
                };
                4. * (rtol * v.value.abs() + atol)
            })
            .collect())
    }

    // Independent adaptive grids can move the response more than a small
    // parameter perturbation. Compare two spacings and integration tolerances,
    // preserving tighter user settings and the nominal model bin.
    fn refine_transient(
        &self,
        name: &str,
        stencil: FdStencil,
        base: &LoadedDeck,
        nominal: &Metrics,
        floors: &[f64],
        work: &mut Work,
    ) -> Result<Vec<f64>> {
        let unresolved = || {
            crate::Exit::Inconclusive
                .error(format!("unresolved transient finite difference for {name}"))
        };
        let mut slopes = |s: FdStencil, rtol: f64| -> Result<Vec<f64>> {
            let mut side = |y| -> Result<Metrics> {
                let mut deck = self.load(Some((name, y)))?;
                if !same_cell(base, &deck) {
                    work.stencil += 1;
                    return Err(unresolved());
                }
                if deck.transient_config()?.rtol > rtol {
                    deck.base.options.insert("reltol".into(), rtol.to_string());
                }
                work.fd += 1;
                self.solve(&deck, None, work)
            };
            let [lo, hi] = s.points();
            let a = side(lo)?;
            let b = side(hi)?;
            // A one-sided derivative also needs the center at this tolerance.
            let center;
            let v = if s.interior {
                center = side(s.x)?;
                &center
            } else {
                nominal
            };
            Ok(s.slopes(v, &a, &b))
        };
        // A wider perturbation improves signal to noise, but can leave a
        // bin or domain (e.g. |k| <= 1). Retry down to the original spacing.
        let mut s = stencil;
        if s.x != 0. {
            s.h = (s.x.abs() * 1e-3).copysign(stencil.h);
        }
        let (coarse, fine) = loop {
            let result = slopes(s, COARSE_RTOL).and_then(|a| {
                let half = FdStencil { h: s.h * 0.5, ..s };
                Ok((a, slopes(half, FINE_RTOL)?))
            });
            match result {
                Err(_) if s.h.abs() > stencil.h.abs() => {
                    s.h = (s.h.abs() * 0.1).max(stencil.h.abs()).copysign(stencil.h);
                }
                other => break other?,
            }
        };
        for ((a, &b), &floor) in coarse.into_iter().zip(&fine).zip(floors) {
            let error = (a - b).abs();
            if !a.is_finite()
                || !b.is_finite()
                || (error > 0.05 * a.abs().max(b.abs()) && error * (2. * s.h.abs()) > floor)
            {
                return Err(unresolved());
            }
        }
        work.refined = true;
        Ok(fine)
    }

    fn fallback(
        &self,
        name: &str,
        x: f64,
        h: f64,
        base: &LoadedDeck,
        nominal: &Metrics,
        work: &mut Work,
    ) -> Result<(&'static str, Vec<f64>)> {
        let mut sides = Vec::new();
        let sample = |deck: &LoadedDeck, work: &mut Work| -> Result<_> {
            work.fd += 1;
            let before = (work.accepted, work.rejected);
            let values = self.solve(deck, None, work)?;
            let grid = (work.accepted - before.0, work.rejected - before.1);
            Ok((values, grid))
        };
        for y in [x - h, x + h] {
            match self.load(Some((name, y))) {
                Ok(deck) if same_cell(base, &deck) => sides.push((y, sample(&deck, work)?)),
                Ok(_) => work.stencil += 1,
                Err(e) if e.to_string().contains("bin gap") => work.stencil += 1,
                Err(e) => return Err(e),
            }
        }
        let mut sides = sides.into_iter();
        let (y, (a, left)) = sides
            .next()
            .ok_or("no local FD stencil in selected model bin")?;
        let (stencil, mode, (b, right)) = if let Some((_, side)) = sides.next() {
            (
                FdStencil {
                    x,
                    h,
                    interior: false,
                },
                "central_fd",
                side,
            )
        } else {
            // Never difference across a model cliff.
            let s = FdStencil {
                x,
                h: y - x,
                interior: true,
            };
            let far = self.load(Some((name, s.points()[1])))?;
            if !same_cell(base, &far) {
                return Err("no interior FD stencil in selected model bin".into());
            }
            (s, "interior_fd", sample(&far, work)?)
        };
        if self.analysis == "tran" {
            let floors = self.transient_floors(base, nominal, &a, &b)?;
            // Even equal counts can hide different adaptive grids. Allow a
            // single shared cutback at startup or a corner.
            let suspect = left != right
                || left.1 > 1
                || a.iter()
                    .zip(nominal)
                    .zip(&b)
                    .zip(&floors)
                    .any(|(((a, v), b), &floor)| {
                        let (lo, hi) = if stencil.interior {
                            (a.value - v.value, b.value - a.value)
                        } else {
                            (v.value - a.value, b.value - v.value)
                        };
                        (hi - lo).abs() > floor.max(0.05 * (hi.abs() + lo.abs()))
                    });
            if suspect {
                return Ok((
                    mode,
                    self.refine_transient(name, stencil, base, nominal, &floors, work)?,
                ));
            }
        }
        Ok((mode, stencil.slopes(nominal, &a, &b)))
    }
}
fn numbers(values: impl IntoIterator<Item = f64>) -> String {
    values
        .into_iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

pub(crate) fn run(mut args: Vec<String>) -> Result<()> {
    if let Some(i) = args.iter().position(|a| a == "--design") {
        if args.get(i + 1).is_none_or(|a| a.starts_with("--")) {
            args.insert(i + 1, "*".into());
        }
    }
    let Some(flags) = crate::parse_flags_with_inputs(
        args,
        &[
            "--design",
            "--top-k",
            "--emit-ngspice",
            "--netlist",
            "--analysis",
            "--start",
            "--probe",
            "--source",
            "--set",
            "--temp",
            "--threads",
            "--osdi",
            "--diffusion-depth",
            "--parasitics",
            "--values",
            "--json",
            "--format",
            "--profile",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    let mut work = Work::default();
    let result = report(&flags, &mut work);
    if flags.contains_key("--profile") && result.is_err() {
        let _ = writeln!(
            std::io::stderr(),
            "design_failed_work {} {} {} {} {} {} {}",
            work.plain,
            work.taped,
            work.reverse,
            work.stencil,
            work.fd,
            work.accepted,
            work.rejected
        );
    }
    result
}

fn report(flags: &Flags, work: &mut Work) -> Result<()> {
    let filename = flags.get("--netlist").ok_or("expected SPICE netlist")?;
    let path = Path::new(filename);
    let bytes = std::fs::read(path)?;
    if flags.get("--format").is_some_and(|s| s != "json") {
        return Err("design output requires json".into());
    }
    let mut req = Request {
        path,
        flags,
        workers: super::super::threads(flags)?,
        analysis: flags.get("--analysis").map_or("dc", String::as_str),
        probes: Vec::new(),
    };
    if crate::outcome::json() {
        crate::outcome::report().threads = Some(req.workers);
    }
    let values_only = flags.contains_key("--values");
    let emit_dir = flags.get("--emit-ngspice");
    let screening = emit_dir.is_some() || flags.contains_key("--top-k");
    if screening && (req.analysis != "tran" || values_only) {
        return Err("design screening requires --analysis tran without --values".into());
    }
    let limit = if flags.contains_key("--top-k") {
        usize::try_from(super::super::count(flags, "--top-k")?)?
    } else {
        usize::MAX
    };
    if emit_dir.is_some() {
        emit::validate_flags(flags)?;
    }
    if flags.contains_key("--source") && !matches!(req.analysis, "ac" | "noise") {
        return Err("--source requires --analysis ac or noise for design sensitivity".into());
    }
    if flags.contains_key("--start") && matches!(req.analysis, "dc" | "tran") {
        return Err(
            "--start cannot select a frequency for DC or transient design sensitivity".into(),
        );
    }

    let start = Instant::now();
    let deck = req.load(None)?;
    let inherited;
    let probe = if let Some(probe) = flags.get("--probe") {
        probe
    } else if req.analysis == "noise" {
        let (p, n) = &deck
            .noise
            .as_ref()
            .ok_or("expected .noise or --probe")?
            .output;
        inherited = crate::rf::voltage_label([p.clone(), n.clone()]);
        &inherited
    } else {
        return Err("expected --probe".into());
    };
    req.probes = probe.split(';').map(str::trim).collect();
    super::super::distinct_probes(flags, &req.probes)?;
    if screening && (req.probes.len() != 1 || deck.uic || !deck.ic.is_empty()) {
        return Err(
            "design screening requires a single transient probe and DC initialization".into(),
        );
    }
    let export = emit_dir
        .map(|dir| emit::voltage_node(probe).map(|node| (dir, node)))
        .transpose()?;
    work.nanos[0] = start.elapsed().as_nanos();
    // Only the requested design point is subject to deck limits. Perturbed
    // points are internal to the derivative calculation.
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    let mut variables = Vec::new();
    let mut keys = BTreeSet::new();
    let mut seen = BTreeSet::new();
    let names: Vec<_> = if flags["--design"] == "*" {
        deck.parameters
            .keys()
            .map(String::as_str)
            .filter(|&s| !matches!(s, "nf" | "m" | "nfin" | "temp" | "temper"))
            .collect()
    } else {
        flags["--design"].split(',').map(str::trim).collect()
    };
    if flags.contains_key("--parasitics")
        && (flags.contains_key("--diffusion-depth") || flags.contains_key("--set"))
    {
        let _ = writeln!(
            std::io::stderr(),
            "pre-layout: parasitics extracted from old geometry"
        );
    }
    for key in names {
        let name = key.to_ascii_lowercase();
        if !seen.insert(name.clone()) {
            return Err(format!("duplicate variable {name}").into());
        }
        let x = *deck
            .parameters
            .get(&name)
            .ok_or_else(|| format!("unknown .param {name}"))?;
        let h = if values_only {
            0.
        } else {
            req.step(&deck, &name, x, work)
        };
        let map = if values_only || deck.uic {
            None
        } else {
            req.stencil_with(&deck, &name, x, h, work, |_| {})?
        };
        if let Some(d) = &map {
            keys.extend(d.keys().cloned())
        } else if screening {
            return Err(format!("design screening requires an adjoint axis for {name}").into());
        }
        variables.push((name, x, h, map));
    }
    let mut reason = String::new();
    let metrics = if screening {
        // A screen must never silently use the design path's per-variable FD fallback.
        if keys.is_empty() {
            return Err("no supported transient design parameters".into());
        }
        req.solve(&deck, Some(&keys), work)?
    } else if keys.is_empty() {
        req.solve(&deck, None, work)?
    } else {
        req.solve(&deck, Some(&keys), work).or_else(|e| {
            reason = e.to_string();
            req.solve(&deck, None, work)
        })?
    };
    let mut columns = Vec::new();
    let mut ranked = Vec::new();
    let column = |key: &str, x: f64, mode: &str, g: &[f64]| {
        format!(
            r#"{{"name":{},"value":{x},"method":"{mode}","derivatives":[{}]}}"#,
            quoted(key),
            numbers(g.iter().copied())
        )
    };
    for (key, x, h, map) in variables {
        let gradient = map.and_then(|m| {
            metrics
                .iter()
                .map(|metric| {
                    m.iter()
                        .map(|(axis, scale)| Some(metric.gradient.get(axis)? * scale))
                        .sum::<Option<f64>>()
                        .filter(|v| v.is_finite())
                })
                .collect::<Option<Vec<_>>>()
        });
        let (mode, g) = match gradient {
            _ if values_only => ("values", vec![]),
            Some(g) => ("adjoint", g),
            None if screening => return Err(format!("missing adjoint for {key}").into()),
            None => req.fallback(&key, x, h, &deck, &metrics, work)?,
        };
        if !g.iter().all(|d| d.is_finite()) {
            return Err(format!("nonfinite derivative {key}").into());
        }
        if screening {
            let &[derivative] = g.as_slice() else {
                return Err(format!("expected one transient derivative for {key}").into());
            };
            ranked.push(Contribution {
                name: key,
                nominal: x,
                derivative,
            });
        } else {
            columns.push(column(&key, x, mode, &g));
        }
    }
    if screening {
        rank(&mut ranked)?;
        columns.extend(
            ranked
                .iter()
                .take(limit)
                .map(|p| column(&p.name, p.nominal, "adjoint", &[p.derivative])),
        );
    }
    if work.refined {
        if !reason.is_empty() {
            reason.push_str(". ");
        }
        reason.push_str("refined adaptive transient finite differences");
    }
    let bins = deck
        .selected_cells
        .iter()
        .map(|b| {
            format!(
                r#"{{"model":{},"bounds":[{}],"length":{},"width":{}}}"#,
                quoted(&b.model),
                numbers(b.bounds),
                b.length,
                b.width
            )
        })
        .collect::<Vec<_>>();
    let inputs = deck
        .inputs
        .iter()
        .chain(&deck.libraries)
        .map(|p| {
            Ok(format!(
                "[{},{}]",
                quoted(&p.to_string_lossy()),
                quoted(&zams_cli::pdk_install::sha256_file(p)?)
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    let profile = if flags.contains_key("--profile") {
        format!(r#","nanos":{:?}"#, work.nanos)
    } else {
        String::new()
    };
    if bytes != std::fs::read(path)? {
        return Err("deck changed during sensitivity".into());
    }
    let payload = format!(
        r#"{{"analysis":{},"probes":[{}],"values":[{}],"parameters":[{}],"bins":[{}],"inputs":[{}],"fallback":{},"work":{{"plain":{},"taped":{},"adjoints":{},"stencils":{},"fd":{},"accepted":{},"rejected":{},"replays":0}}{profile}}}"#,
        quoted(req.analysis),
        crate::quoted_list(&req.probes),
        numbers(metrics.iter().map(|p| p.value)),
        columns.join(","),
        bins.join(","),
        inputs.join(","),
        quoted(&reason),
        work.plain,
        work.taped,
        work.reverse,
        work.stencil,
        work.fd,
        work.accepted,
        work.rejected
    );
    let report = crate::deterministic_report(
        "zams.sens.design/1",
        "sens --design",
        Some((filename, &bytes)),
        req.workers,
        Status::Unknown,
        &payload,
    )?;
    if let Some((dir, node)) = export {
        // Re-elaborate the changed cards only. A shared parameter can change
        // several stamps and must move all of them together in each deck.
        let axes = emit::Axes::Design {
            adjoints: work.reverse,
            rebind: &|key, x| {
                let other = req.load(Some((key, x)))?;
                if !same_cell(&deck, &other) || difference(&deck, &other, 1.).is_none() {
                    return Err(format!(
                        "--emit-ngspice cannot isolate the design change for {key}"
                    )
                    .into());
                }
                Ok(other)
            },
        };
        emit::write(dir, &deck, &node, &ranked, axes)?;
    }
    writeln!(crate::outcome::stdout(), "{report}")?;
    Ok(())
}
