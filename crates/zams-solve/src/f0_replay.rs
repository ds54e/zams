//! F0. Replay solved MNA states without re-solving at the displaced biases.
//! Each direction has independent flow and charge verdicts. In particular,
//! a volt-scale KVL row must never normalize away a small junction charge.
use super::{voltage, Backend, Circuit, EvalMode, Matrix, Result};
use crate::dae_ir::{
    adjoint, lower::try_lower_circuit, DaeEvalContract as At, Entry, EvalMode as IrMode,
};
use crate::{integrate::NativeImage, parse_spice_str, Config, Simulator};
use std::sync::Arc;

mod conservation;
mod s0;
mod sky130;

const STEPS: [f64; 6] = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8];
const FLOOR: f64 = 1e-10;
const DEFECT_LIMIT: f64 = 1e-5;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Verdict {
    Pass,
    Fail,
    Unknown,
    Multistable,
    Vacuous,
    Incomplete,
}

#[derive(Default)]
struct Evidence {
    boundary: bool,
    active: bool,
    lost_resolution: bool,
    multiple_roots: bool,
}

fn quadratic(errors: &[f64]) -> bool {
    errors.windows(3).any(|w| {
        w[2] <= 1e-6
            && w.windows(2)
                .all(|p| (1.8..=2.2).contains(&(p[0] / p[1]).log10()))
    })
}

fn classify(errors: &[f64], evidence: &Evidence) -> Verdict {
    if errors.len() != STEPS.len() || errors.iter().any(|e| !e.is_finite() || *e < 0.) {
        return Verdict::Incomplete;
    }
    if evidence.multiple_roots {
        return Verdict::Multistable;
    }
    if evidence.boundary {
        return Verdict::Unknown;
    }
    if !evidence.active {
        return Verdict::Vacuous;
    }
    // A plateau needs three samples spanning two decades. Check it before
    // accepting a fortuitous crossing of the analytic value at a coarser h.
    if errors.windows(3).any(|w| {
        let min = w.iter().copied().fold(f64::INFINITY, f64::min);
        min > DEFECT_LIMIT && w.iter().all(|&e| e <= 1.1 * min)
    }) {
        Verdict::Fail
    } else if evidence.lost_resolution {
        Verdict::Unknown
    } else if errors.windows(2).any(|w| w.iter().all(|&e| e <= FLOOR)) || quadratic(errors) {
        Verdict::Pass
    } else {
        Verdict::Unknown
    }
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
enum Origin {
    Dc { multiple_roots: bool },
    Accepted,
    Rejected,
}

#[derive(Debug)]
pub(crate) struct State {
    origin: Origin,
    t: f64,
    x: Arc<[f64]>,
    // The logical circuit freezes switches, sources and delay histories.
    // Arena images are owner-bound, so keep their original workspace alive.
    circuit: Circuit,
    image: Option<NativeImage>,
}

struct Sample {
    values: [Vec<f64>; 2],
    clamped: bool,
    regions: Vec<Option<f64>>,
}

impl State {
    fn dc(circuit: Circuit) -> Result<Self> {
        Self::dc_from(circuit, &[])
    }

    // Only compare roots at identical drives. Each start gets fresh arenas.
    fn dc_from(mut circuit: Circuit, guesses: &[Vec<f64>]) -> Result<Self> {
        let x =
            circuit.operating_point(guesses.first().map(Vec::as_slice), None, &Backend::Auto)?;
        let mut multiple_roots = false;
        for guess in guesses.iter().skip(1) {
            let y = circuit
                .worker_clone()?
                .operating_point(Some(guess), None, &Backend::Auto)?;
            multiple_roots |= !circuit.small_update(&x, &y);
        }
        Ok(Self {
            origin: Origin::Dc { multiple_roots },
            t: 0.,
            x: x.into(),
            image: circuit.native_snapshot(),
            circuit,
        })
    }

    pub(crate) fn rejected(c: &Circuit, t: f64, x: &[f64], image: &Option<NativeImage>) -> Self {
        Self {
            origin: Origin::Rejected,
            t,
            x: x.into(),
            circuit: c.clone(),
            image: image.clone(),
        }
    }

    fn accepted(sim: &Simulator) -> Self {
        Self {
            origin: Origin::Accepted,
            t: sim.time,
            x: sim.x.clone(),
            circuit: sim.circuit.clone(),
            image: sim.circuit.native_snapshot(),
        }
    }

    fn direction(&self, entries: &[(&str, f64)]) -> Vec<f64> {
        let mut v = vec![0.; self.x.len()];
        for &(name, value) in entries {
            let node = self
                .circuit
                .node(name)
                .or_else(|| self.circuit.branch(name))
                .unwrap();
            v[node.0] = value;
        }
        v
    }

    // SAMPLE clears ENABLE_LIM. Even an unlimited evaluation can write
    // private history. Roll back on errors too, including between F and Q.
    fn sample<T>(&self, f: impl FnOnce(&Circuit) -> Result<T>) -> Result<T> {
        self.circuit.with_preserved_state(|c| {
            c.native_restore(&self.image)?;
            f(c)
        })
    }

    fn jacobians(&self) -> Result<(Matrix, Matrix)> {
        self.sample(|c| match self.origin {
            Origin::Dc { .. } => c.jacobians(self.t, &self.x),
            _ => c.transient_jacobians(self.t, &self.x),
        })
    }

    fn values(&self, x: &[f64]) -> Result<Sample> {
        let limited = |c: &Circuit| {
            c.workspace
                .lock()
                .unwrap()
                .native
                .as_ref()
                .is_some_and(|n| n.limited)
        };
        let (f, f_limit) = self.sample(|c| {
            let flow = match self.origin {
                Origin::Dc { .. } => c.dc_residual(self.t, x),
                _ => c.flow(self.t, x),
            }?;
            Ok((flow, limited(c)))
        })?;
        // Circuit::jacobians also samples the dynamic charge law at DC.
        let (q, q_limit) = self.sample(|c| Ok((c.charges_at(self.t, x)?, limited(c))))?;
        let clamped = f_limit
            || q_limit
            || (!self.circuit.implicit_rows().is_empty()
                && !self.sample(|c| c.clamped_integrals(self.t, x))?.is_empty());
        // Inspect advertised compact-model regions, restoring state even
        // for the diagnostic reads. Absent outputs stay None.
        let regions = self.sample(|c| {
            (0..c.core.layouts.len())
                .map(|i| c.opvars_at(i, x, self.t, ["region"]).map(|[region]| region))
                .collect()
        })?;
        Ok(Sample {
            values: [f, q],
            clamped,
            regions,
        })
    }

    fn crosses_boundary(&self, a: &[f64], b: &[f64]) -> bool {
        let c = &self.circuit;
        let crosses = |x: f64, y: f64| x != y && x.min(y) <= 0. && x.max(y) >= 0.;
        let mut knots = Vec::new();
        c.charge_crossings(a, b).next().is_some()
            || c.switches
                .iter()
                .any(|s| s.needs_change(a) || s.needs_change(b))
            || c.mos1_devices().any(|m| {
                let bias = |x| m.op_bias(&m.terminals.map(|n| voltage(x, n)));
                let (d, _, u, v) = bias(a);
                let (other, _, w, z) = bias(b);
                d != other || crosses(u, w) || crosses(u - v, w - z)
            })
            || c.core.devices.iter().any(|dev| {
                knots.clear();
                dev.0.hb_voltage_regions(&mut knots).is_some_and(|[p, n]| {
                    let drop = |x| voltage(x, p) - voltage(x, n);
                    knots.iter().any(|k| crosses(drop(a) - k, drop(b) - k))
                })
            })
    }

    // Replay the IR tangent against the independent, history-preserving
    // residual samples used by F0. Never re-solve at a displaced state.
    fn dae_ir_probe(&self, v: &[f64], objective: &[f64]) -> Result<([Report; 2], Vec<f64>)> {
        assert!(matches!(self.origin, Origin::Dc { .. }));
        let mut ir = try_lower_circuit(&self.circuit, 1)?;
        let at = At::new(IrMode::CleanAudit, &self.x, &[]);
        let a = ir.assemble(at);
        let mut j = Matrix::new(self.x.len());
        let mut c = Matrix::new(self.x.len());
        for &(entry, value) in a.entries() {
            match entry {
                Entry::J(i, k) => j.add(i, k, value),
                Entry::C(i, k) => c.add(i, k, value),
                _ => {}
            }
        }
        let reports = self.compare(v, [&j, &c])?;
        let mut lu = crate::linear::SparseFactor::analyze(&j)?;
        lu.factor(&j)?;
        let adj = adjoint::dc(&lu, a, objective)?;
        let jv = j.product(v);
        let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        let expected = dot(objective, v);
        assert!(
            expected != 0. && (dot(&adj.lambda, &jv) - expected).abs() <= 1e-10 * expected.abs()
        );
        Ok((reports, adj.gradient))
    }

    fn probe(&self, v: &[f64]) -> [Report; 2] {
        let run = || {
            if v.len() != self.x.len() || !v.iter().all(|d| d.is_finite()) {
                return Err(crate::error("invalid replay direction"));
            }
            let (j, c) = self.jacobians()?;
            self.compare(v, [&j, &c])
        };
        run().unwrap_or_else(|cause| {
            eprintln!("F0 {:?} t={} INCOMPLETE, {cause}", self.origin, self.t);
            std::array::from_fn(|_| Report {
                verdict: Verdict::Incomplete,
                errors: [f64::NAN; 6],
            })
        })
    }

    fn compare(&self, v: &[f64], matrices: [&Matrix; 2]) -> Result<[Report; 2]> {
        assert_eq!(v.len(), self.x.len());
        let center = self.values(&self.x)?;
        let mut probes = matrices.map(|m| Probe::new(m, v));
        for probe in &mut probes {
            probe.evidence.multiple_roots = matches!(
                self.origin,
                Origin::Dc {
                    multiple_roots: true
                }
            );
        }
        for (i, h) in STEPS.into_iter().enumerate() {
            let at = |s: f64| {
                self.x
                    .iter()
                    .zip(v)
                    .map(|(x, d)| x + s * d)
                    .collect::<Vec<_>>()
            };
            let (lo, hi) = (at(-h), at(h));
            if v.iter()
                .enumerate()
                .any(|(j, &d)| d != 0. && lo[j] == hi[j])
            {
                return Err(crate::error("unrepresentable replay displacement"));
            }
            let minus = self.values(&lo)?;
            let plus = self.values(&hi)?;
            let boundary = self.crosses_boundary(&lo, &hi)
                || center.clamped
                || minus.clamped
                || plus.clamped
                || minus.regions != center.regions
                || center.regions != plus.regions;
            for (k, probe) in probes.iter_mut().enumerate() {
                probe.evidence.boundary |= boundary;
                probe.record(
                    &self.circuit,
                    i,
                    &minus.values[k],
                    &center.values[k],
                    &plus.values[k],
                );
            }
        }
        Ok(probes.map(Probe::finish))
    }
}

#[derive(Debug)]
struct Report {
    verdict: Verdict,
    errors: [f64; 6],
}

struct Probe {
    product: Vec<f64>,
    previous_gap: Vec<f64>,
    had_defect: Vec<bool>,
    errors: [f64; 6],
    evidence: Evidence,
}

impl Probe {
    fn new(matrix: &Matrix, v: &[f64]) -> Self {
        Self {
            product: matrix.product(v),
            previous_gap: vec![f64::INFINITY; v.len()],
            had_defect: vec![false; v.len()],
            errors: [0.; 6],
            evidence: Evidence::default(),
        }
    }

    fn record(&mut self, circuit: &Circuit, i: usize, minus: &[f64], center: &[f64], plus: &[f64]) {
        let h = STEPS[i];
        // Relative infinity norm per physical unit (KCL vs KVL, charge
        // vs flux). A zero leakage derivative is not a usable divisor.
        let unit =
            |row| usize::from(circuit.source_branch(row) || circuit.is_osdi_flow_unknown(row));
        let mut norm = [0_f64; 2];
        let difference = |row: usize| (plus[row] - minus[row]) / (2. * h);
        for (row, &analytic) in self.product.iter().enumerate() {
            let fd = difference(row);
            if !fd.is_finite() || !analytic.is_finite() {
                self.errors[i] = f64::INFINITY;
                return;
            }
            let group = unit(row);
            norm[group] = norm[group].max(analytic.abs()).max(fd.abs());
        }
        for (row, gap_before) in self.previous_gap.iter_mut().enumerate() {
            let (a, b, c) = (minus[row], center[row], plus[row]);
            // A kink can have an exact centered derivative (e.g. |x| at 0).
            // On a smooth law the one-sided gap decays at least linearly.
            let gap = ((c - b) - (b - a)).abs() / h;
            let noise = 64. * f64::EPSILON * a.abs().max(b.abs()).max(c.abs()) / h;
            let scale = norm[unit(row)];
            if gap > noise.max(1e-6 * scale) && gap >= 0.5 * *gap_before {
                self.evidence.boundary = true;
            }
            *gap_before = gap;
            // Steps decrease. A resolved neighbour in the same unit group
            // cannot rule out roundoff hiding this row's earlier defect.
            let fd = difference(row);
            self.evidence.lost_resolution |= self.had_defect[row] && fd == 0.;
            if scale > 0. {
                self.evidence.active = true;
                let error = (self.product[row] - fd).abs() / scale;
                self.had_defect[row] |= error > DEFECT_LIMIT;
                self.errors[i] = self.errors[i].max(error);
            }
        }
    }

    fn finish(self) -> Report {
        Report {
            verdict: classify(&self.errors, &self.evidence),
            errors: self.errors,
        }
    }
}

fn trajectory(circuit: Circuit, config: Config, until: f64) -> Result<Vec<State>> {
    let dc = State::dc(circuit.worker_clone()?)?;
    let mut trace = vec![dc];
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    sim.replay_rejections();
    while sim.time < until {
        sim.step(until)?;
        trace.append(sim.replay_rejections());
        trace.push(State::accepted(&sim));
    }
    let count = trace
        .iter()
        .filter(|s| s.origin == Origin::Rejected)
        .count();
    assert_eq!(count as u64, sim.stats.lte_rejected);
    eprintln!(
        "F0 t={until:e} dc=1 accepted={} lte_rejected={count}",
        trace.len() - count - 1
    );
    Ok(trace)
}

fn fixture(text: &str) -> Result<Circuit> {
    // The solver reader has no .meas parser. Keep all circuit cards verbatim.
    let cards: Vec<_> = text
        .lines()
        .filter(|line| !line.trim_start().starts_with(".meas "))
        .collect();
    parse_spice_str(&cards.join("\n"), None)?
        .builtin_builder()?
        .build()
}

const RLC: &str = include_str!("../../zams-cli/tests/analysis/k4_rlc.sp");
const OTA: &str = include_str!("../../../tests/pdk_qual/decks/mirror_ota.sp");
const BJT: &str = include_str!("../../zams-cli/tests/analysis/pnoise_bjt.sp");
const DIODE: &str = include_str!("../../../bench/opt/bandgap.sp");

#[test]
fn six_verdict_gates() {
    const { assert!(!EvalMode::SAMPLE.limit) };
    let mut evidence = Evidence {
        active: true,
        ..Default::default()
    };
    let floor = [FLOOR; 6];
    assert_eq!(classify(&floor, &evidence), Verdict::Pass);
    for (errors, expected) in [
        ([1e-6, 0., 1e-6, 1e-6, 1e-6, 1e-6], Verdict::Unknown),
        ([1e-6, 0., 1e-6, FLOOR, 1e-6, 1e-6], Verdict::Unknown),
        ([1e-6, 0., FLOOR, 1e-6, 1e-6, 1e-6], Verdict::Pass),
    ] {
        assert_eq!(classify(&errors, &evidence), expected);
    }
    assert_eq!(
        classify(&[1e-2, 1e-4, 1e-6, 2e-6, 3e-6, 7e-6], &evidence),
        Verdict::Pass
    );
    assert_eq!(
        classify(&[1e-2, 1e-4, 1e-5, 1e-6, 2e-6, 3e-6], &evidence),
        Verdict::Unknown
    );
    assert_eq!(classify(&[1.01e-5; 6], &evidence), Verdict::Fail);
    assert_eq!(classify(&[1e-5; 6], &evidence), Verdict::Unknown);
    assert_eq!(classify(&floor[..5], &evidence), Verdict::Incomplete);
    assert_eq!(classify(&[f64::NAN; 6], &evidence), Verdict::Incomplete);
    evidence.active = false;
    assert_eq!(classify(&floor, &evidence), Verdict::Vacuous);
    evidence.active = true;
    evidence.boundary = true;
    assert_eq!(classify(&floor, &evidence), Verdict::Unknown);
    evidence.multiple_roots = true;
    assert_eq!(classify(&floor, &evidence), Verdict::Multistable);
}

#[test]
fn omitted_stamp_rounding_to_zero_with_and_without_exact_kvl() -> Result<()> {
    let state = State::dc(fixture("Omitted stamp\nV1 a 0 0\n.end")?)?;
    let (mut j, _) = state.jacobians()?;
    let node = state.circuit.node("a").unwrap().0;
    let branch = state.circuit.branch("v1").unwrap().0;
    j.add(node, branch, -j.get(node, branch));
    for kvl in [0., 1.] {
        for (slope, third, expected) in [(1e-12, 0., Verdict::Unknown), (1e-11, 1., Verdict::Fail)]
        {
            let v = state.direction(&[("a", kvl), ("v1", slope)]);
            let mut probe = Probe::new(&j, &v);
            // The analytic KCL stamp is missing. Rounding against a unit
            // offset leaves two or three measurable differences.
            let sample = |s: f64| {
                let mut values = vec![0.; v.len()];
                values[node] = 1. + slope * s;
                values[branch] = kvl * s;
                values
            };
            for (i, h) in STEPS.into_iter().enumerate() {
                probe.record(&state.circuit, i, &sample(-h), &sample(0.), &sample(h));
            }
            let report = probe.finish();
            assert_eq!(report.errors, [1., 1., third, 0., 0., 0.]);
            assert_eq!(report.verdict, expected, "KVL={kvl} {report:?}");
        }
    }
    Ok(())
}

#[test]
fn resolved_kcl_row_cannot_mask_an_omitted_stamp() -> Result<()> {
    let state = State::dc(fixture("Two KCL rows\nV1 a 0 0\nV2 b 0 0\n.end")?)?;
    let (mut j, _) = state.jacobians()?;
    let a = state.circuit.node("a").unwrap().0;
    let b = state.circuit.node("b").unwrap().0;
    let v1 = state.circuit.branch("v1").unwrap().0;
    j.add(a, v1, -j.get(a, v1));
    for slope in [1e-12, 1e-11] {
        let v = state.direction(&[("v1", slope), ("v2", 1e-9)]);
        let mut probe = Probe::new(&j, &v);
        let sample = |s: f64| {
            let mut values = vec![0.; v.len()];
            values[a] = 1. + slope * s;
            values[b] = 1e-9 * s;
            values
        };
        for (i, h) in STEPS.into_iter().enumerate() {
            probe.record(&state.circuit, i, &sample(-h), &sample(0.), &sample(h));
        }
        let report = probe.finish();
        assert_eq!(report.verdict, Verdict::Unknown, "slope={slope} {report:?}");
    }
    Ok(())
}

#[test]
fn dae_ir_dc_replay_checks_both_tangents_and_transpose() -> Result<()> {
    let state = State::dc(fixture(RLC)?)?;
    let v = state.direction(&[("r", -0.5), ("out", 1.), ("l1", 0.25)]);
    let selector = state.direction(&[("out", 1.)]);
    let (reports, gradient) = state.dae_ir_probe(&v, &selector)?;
    for report in reports {
        assert_eq!(report.verdict, Verdict::Pass, "{report:?}");
    }
    assert_eq!(gradient, [0.]); // the winding changes Q only
    Ok(())
}

#[test]
fn linear_rlc_dc_accepted_and_lte_rejected_hit_roundoff() -> Result<()> {
    let config = Config {
        initial_step: 0.5,
        max_step: 0.5,
        rtol: 1e-6,
        ..Default::default()
    };
    let trace = trajectory(fixture(RLC)?, config, 0.5)?;
    assert!(trace.iter().any(|s| s.origin == Origin::Rejected));
    assert!(trace
        .iter()
        .any(|s| s.origin == Origin::Accepted && s.t > 0. && s.x.iter().any(|&x| x != 0.)));
    for state in trace {
        let v = state.direction(&[("r", -0.5), ("out", 1.), ("l1", 0.25)]);
        for report in state.probe(&v) {
            assert_eq!(
                report.verdict,
                Verdict::Pass,
                "{:?} {} {report:?}",
                state.origin,
                state.t
            );
            assert!(report.errors.iter().any(|e| *e <= FLOOR));
        }
    }
    Ok(())
}

#[test]
fn diode_and_bjt_bias_currents_are_quadratic() -> Result<()> {
    for (deck, node) in [(DIODE, "a"), (BJT, "base")] {
        let state = State::dc(fixture(deck)?)?;
        let v = state.direction(&[(node, 1.)]);
        let [f, q] = state.probe(&v);
        assert_eq!(f.verdict, Verdict::Pass, "{node}: {f:?}");
        assert!(quadratic(&f.errors), "{node}: {f:?}");
        eprintln!("F0 {node} J {f:?}");
        assert_eq!(q.verdict, Verdict::Vacuous);
    }
    Ok(())
}

#[test]
fn one_percent_bad_jacobian_fails() -> Result<()> {
    let state = State::dc(fixture(DIODE)?)?;
    let v = state.direction(&[("a", 1.)]);
    let row = state.circuit.node("a").unwrap().0;
    let (mut j, q) = state.jacobians()?;
    assert_eq!(state.compare(&v, [&j, &q])?[0].verdict, Verdict::Pass);
    let entry = j.get(row, row);
    assert_ne!(entry, 0.);
    j.add(row, row, 0.01 * entry);
    let [bad, _] = state.compare(&v, [&j, &q])?;
    assert_eq!(bad.verdict, Verdict::Fail, "{bad:?}");
    eprintln!("F0 J +1% {bad:?}");
    assert!(bad.errors.iter().all(|e| *e > 1e-5));
    Ok(())
}

#[test]
fn diode_depletion_charge_is_quadratic_and_detects_a_bad_capacitance() -> Result<()> {
    let c = fixture(include_str!("../../../tests/fixtures/issues/0962/cjo.sp"))?;
    let state = State::dc(c)?;
    let v = state.direction(&[("c", 1.)]);
    let row = state.circuit.node("c").unwrap().0;
    let (j, mut q) = state.jacobians()?;
    let [_, clean] = state.compare(&v, [&j, &q])?;
    assert_eq!(clean.verdict, Verdict::Pass, "{clean:?}");
    assert!(quadratic(&clean.errors), "{clean:?}");
    eprintln!("F0 depletion dQ/dx {clean:?}");
    q.add(row, row, 0.01 * q.get(row, row));
    let [_, bad] = state.compare(&v, [&j, &q])?;
    assert_eq!(bad.verdict, Verdict::Fail, "{bad:?}");
    Ok(())
}

#[test]
fn inverter_cutoff_overrides_even_an_exact_load_slope() -> Result<()> {
    let c = fixture(include_str!(
        "../../../tests/pdk_qual/decks/cmos_inverter.sp"
    ))?;
    let mut sim = Simulator::new(
        c,
        Config {
            max_step: 10e-12,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    // The 500 ps ramp reaches the NMOS threshold at one quarter slew.
    sim.advance(625e-12)?;
    let state = State::accepted(&sim);
    let mos = state.circuit.mos1_instance("mn").unwrap();
    assert!(mos.overdrive(&state.x).abs() < 1e-10);
    let v = state.direction(&[("in", 1.), ("out", -0.5)]);
    let [f, q] = state.probe(&v);
    assert_eq!(f.verdict, Verdict::Unknown);
    assert_eq!(q.verdict, Verdict::Unknown);
    assert!(q.errors.iter().any(|e| *e <= FLOOR));
    Ok(())
}

#[test]
fn mirror_ota_transient_replay() -> Result<()> {
    let config = Config {
        initial_step: 1e-9,
        max_step: 1e-9,
        rtol: 1e-6,
        ..Default::default()
    };
    let trace = trajectory(fixture(OTA)?, config, 2e-9)?;
    assert!(trace.iter().any(|s| s.origin == Origin::Rejected));
    for state in trace {
        // Keep the first three truncation errors above cancellation noise
        // in the mirror currents. The coarsest displacement is 8 mV.
        let v = state.direction(&[("out", 8.), ("mirror", -4.)]);
        for report in state.probe(&v) {
            assert_eq!(
                report.verdict,
                Verdict::Pass,
                "{:?} {} {report:?}",
                state.origin,
                state.t
            );
        }
    }
    Ok(())
}

#[test]
fn latch_opposite_rails_select_distinct_dc_roots() -> Result<()> {
    let c = fixture(include_str!("../../../tests/fixtures/issues/1100/latch.sp"))?;
    let [dd, q, qb] = ["d", "q", "qb"].map(|name| c.node(name).unwrap().0);
    let guesses = [0., 1.8].map(|rail| {
        let mut x = c.initial();
        x[dd] = 1.8;
        x[q] = rail;
        x[qb] = 1.8 - rail;
        x
    });
    let state = State::dc_from(c, &guesses)?;
    let v = state.direction(&[("q", 1.), ("qb", -1.)]);
    assert_eq!(state.probe(&v)[0].verdict, Verdict::Multistable);
    Ok(())
}

#[test]
fn missing_or_inactive_direction_cannot_pass() -> Result<()> {
    let state = State::dc(fixture(OTA)?)?;
    assert_eq!(state.probe(&[])[0].verdict, Verdict::Incomplete);
    assert_eq!(
        state.probe(&vec![0.; state.x.len()])[0].verdict,
        Verdict::Vacuous
    );
    Ok(())
}
