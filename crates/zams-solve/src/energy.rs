//! Signed electrical work on a recorded cycle. The assembled linear matrices
//! also contain unnamed shunts. Remove only the explicitly itemized linear
//! stamps from those matrices, independently of the conservation check.
use super::*;
use crate::{
    adjoint::{CellError, CellTape, Event, TiePolicy},
    floquet::{gmres, Boundary, EventOrbit, PeriodicOrbit},
    Config, DenseStep, Simulator,
};
use sens::Device as D;

const OTHER: &str = "<unattributed>";
const LIMIT: f64 = 1e-3;

#[derive(Debug, Clone)]
pub struct EnergyRow {
    pub instance: String,
    pub flow_j: f64,
    pub charge_j: f64,
    pub total_j: f64,
    pub avg_w: f64,
    pub source: bool,
}

#[derive(Debug)]
pub struct CycleEnergy {
    pub rows: Vec<EnergyRow>,
    pub delivered_j: f64,
    pub residual: f64,
}

#[derive(Default)]
struct Work {
    flow: f64,
    charge: f64,
    source: bool,
}
// Repeated labels share a slot. Emit only contributing slots, in name order.
#[derive(Default)]
struct Ledger {
    names: BTreeMap<String, usize>,
    work: Vec<Option<Work>>,
}
impl Ledger {
    fn slot(&mut self, label: &str) -> usize {
        if let Some(&id) = self.names.get(label) {
            return id;
        }
        let id = self.work.len();
        self.names.insert(label.to_owned(), id);
        self.work.push(None);
        id
    }
}

// Every segment shares the immutable device layout. Resolve instance
// identities once, retaining the segment-specific switch and driver states.
struct Names<'a> {
    devices: Vec<usize>,
    sources: Vec<Option<String>>,
    switches: Vec<Option<&'a str>>,
    native: Vec<String>,
    builtin: Vec<Option<&'a str>>,
    diodes: Vec<Option<&'a str>>,
}
impl<'a> Names<'a> {
    fn new(c: &'a Circuit, ledger: &mut Ledger) -> Self {
        let core = &c.core;
        let mut sources = vec![None; core.sources.len()];
        let mut switches = vec![None; c.switches.len()];
        let mut native: Vec<_> = (0..core.recipes.len())
            .map(|i| format!("osdi[{i}]"))
            .collect();
        let mut builtin = vec![None; core.devices.len()];
        let mut diodes = vec![None; core.diodes.len()];
        let mut devices = Vec::with_capacity(core.sens_devices.len());
        for (name, d) in &core.sens_devices {
            devices.push(ledger.slot(name));
            match *d {
                D::Source { index, .. } => sources[index] = Some(name.as_str()),
                D::Osdi(i) => native[i].clone_from(name),
                D::Switch(i) => switches[i] = Some(name.as_str()),
                D::Diode { index, .. } => {
                    diodes[index] = Some(name.as_str());
                    if let Some(i) = core.diodes[index].charge_device {
                        builtin[i] = Some(name.as_str());
                    }
                }
                D::Mos1(ref m, ref gate, _) => {
                    for (i, d) in core.devices.iter().enumerate() {
                        if std::ptr::addr_eq(d.0.as_ref(), m.as_ref())
                            || gate
                                .as_ref()
                                .is_some_and(|g| std::ptr::addr_eq(d.0.as_ref(), g.as_ref()))
                        {
                            builtin[i] = Some(name.as_str());
                        }
                    }
                }
                _ => (),
            }
        }
        for &(switch, device) in &core.smooth_switch_devices {
            builtin[device] = switches[switch];
        }
        let mut labels = vec![None; sources.len()];
        for (i, (p, _, _)) in core.sources.iter().enumerate() {
            // CCVS front ends reserve a zero RHS before binding the gain.
            if *p != GROUND
                && core.current_rows[p.0]
                && core
                    .sens_devices
                    .iter()
                    .any(|(_, d)| matches!(d,D::Gain{rows:(b,_),voltage:true,..} if b==p))
            {
                continue;
            }
            let label = sources[i]
                .map(str::to_owned)
                .or_else(|| {
                    core.named_sources
                        .iter()
                        .find(|(_, s)| s.index == i)
                        .map(|(k, _)| k.clone())
                })
                .or_else(|| {
                    core.branches
                        .iter()
                        .find(|(_, b)| *b == p && core.current_rows[p.0])
                        .map(|(name, _)| name.clone())
                })
                .unwrap_or_else(|| format!("source[{i}]"));

            labels[i] = Some(label);
        }
        Self {
            devices,
            sources: labels,
            switches,
            native,
            builtin,
            diodes,
        }
    }
}

// A current falling linearly to zero would transfer h |F(0+)| / 2.
// Less charge than that means the step can span an entire fast transient.
// Test the actual charge rows, including junctions behind series resistance.
fn unresolved_charge(c: &Circuit, s: &DenseStep) -> Result<bool> {
    // Keep diagnostic samples out of the recorded native device arenas.
    let private = c.traits().osdi.then(|| c.worker_clone()).transpose()?;
    let c = private.as_ref().unwrap_or(c);
    let h = s.end - s.start;
    let flow = c.flow(s.start, &s.first)?;
    let q0 = c.charges_at(s.start, &s.first)?;
    let q1 = c.charges_at(s.end, &s.last)?;
    Ok((0..q0.len()).any(|i| {
        !c.source_branch(i)
            && c.has_charge_storage(i)
            && 0.5 * h * flow[i].abs()
                > (q1[i] - q0[i]).abs()
                    + c.absolute_charge_tolerance(i)
                    + h * c.flow_atol(i)
                    + LIMIT * q0[i].abs().max(q1[i].abs())
    }))
}

impl PeriodicOrbit {
    // At an unresolved switch edge even the internal stage can overshoot.
    // Extra quadrature points on that polynomial cannot recover the pulse.
    // Refine each forced mesh independently, keeping its method, step ceiling,
    // strobe and switch path. Changing the pulse also changes the volt-seconds
    // seen by the filter, so the refined cycle must satisfy periodic closure.
    fn energy_mesh(&self, config: Option<&Config>, rtol_scale: f64) -> Result<Option<CellTape>> {
        let mut steps = self.tape.dense_steps();
        let Some((c, first)) = steps.next() else {
            return Ok(None);
        };
        // MOS commutation can occur anywhere along a gate ramp. There is
        // no discrete edge to delimit the fast charge transfer.
        let mos_storage = c.core.mos1_group.iter().any(|(_, m)| {
            m.terminals
                .iter()
                .any(|&p| p != GROUND && c.has_charge_storage(p.0))
        });
        // A fixed-period replay cannot move an autonomous section or
        // reconstruct external clock decisions from the circuit alone.
        if !(mos_storage || c.has_discrete_switches())
            || c.switches.iter().any(|sw| sw.ron == 0.)
            || c.autonomous_after(first.start)
            || self
                .path()
                .events
                .iter()
                .any(|e| matches!(e, Event::Clock { .. }))
        {
            return Ok(None);
        }
        // A switch can return to its initial state in a different allocation.
        let switched = |a: &Circuit, b: &Circuit| {
            !Arc::ptr_eq(&a.switches, &b.switches)
                && a.switches
                    .iter()
                    .zip(b.switches.iter())
                    .any(|(x, y)| x.on != y.on)
        };
        // Find the ceiling before testing short steps cut by gate corners.
        let mut h = first.end - first.start;
        let mut last = c;
        let mut last_edge = None;
        for (segment, step) in steps {
            h = h.max(step.end - step.start);
            if switched(last, segment) {
                last_edge = Some(step.start);
            }
            last = segment;
        }
        // Continue the final edge's window into the next period. Comparing
        // the final and initial states also catches a switch at the strobe.
        let mut edge = last_edge.map(|t| t - self.period);
        let mut previous = last;
        let mut refine = false;
        for (segment, step) in self.tape.dense_steps() {
            if switched(previous, segment) {
                edge = Some(step.start);
            }
            if (mos_storage || edge.is_some_and(|t| step.start - t <= h))
                && unresolved_charge(segment, &step)?
            {
                refine = true;
                break;
            }
            previous = segment;
        }
        if !refine {
            return Ok(None);
        }

        // The tape retains the solver settings applied to the circuit after
        // stepping. Gmin and Newton limits live in the cloned circuit core.
        let base = config.cloned().unwrap_or_else(|| Config {
            osdi_workers: last.workspace.lock().unwrap().workers,
            spd_ldlt: last.spd_ldlt,
            sparse_lu_mode: last.sparse_lu_mode,
            ordering_policy: last.ordering_policy,
            chord_depth: last.chord_depth,
            condense: last.condense,
            reduced_newton: last.reduced_newton,
            ..Default::default()
        });
        let config = Config {
            method: first.method,
            initial_step: h,
            max_step: h,
            adaptive: true,
            flight_record_path: None,
            // First-order pulse area error scales with the square root
            // of the local error budget for backward Euler.
            rtol: base.rtol.min(LIMIT * LIMIT) * rtol_scale,
            ..base
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], false)?;
        // A cold start resets switch states. Restore the strobe configuration
        // in a private workspace before taking the replay snapshot.
        sim.circuit = c.worker_clone()?;
        sim.circuit.set_osdi_workers(sim.config.osdi_workers);
        sim.time = first.start;
        sim.x = first.first;
        sim.event_shooting = true;
        let mark = sim.snapshot()?;
        let mut x = sim.x.clone();
        let err = |e: CellError| error(format!("cycle energy replay failed ({e})"));
        for _ in 0..6 {
            sim.restore(&mark)?;
            sim.x = x.clone();
            let tape = CellTape::record_with(
                &mut sim,
                first.start + self.period,
                &[],
                |_, _| vec![],
                TiePolicy::Commuting,
            )
            .map_err(err)?;
            tape.check_path(self.path()).map_err(err)?;
            let defect: Vec<_> = sim.x.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
            if defect
                .iter()
                .zip(x.iter())
                .all(|(d, v)| d.abs() <= 1e-10 + 1e-9 * v.abs())
            {
                return Ok(Some(tape));
            }
            // (I - M) dx = x(T) - x(0) on the recorded event path.
            let map = tape.monodromy(Boundary::Periodic).map_err(err)?;
            let dx = gmres(
                &defect,
                8. * f64::EPSILON * tape.step_count() as f64,
                1e-9,
                |v, out| match map.apply(v) {
                    Ok(m) => {
                        for ((y, v), p) in out.iter_mut().zip(v).zip(m) {
                            *y = v - p;
                        }
                    }
                    Err(_) => out.fill(f64::NAN),
                },
            )?;
            for (v, d) in Arc::make_mut(&mut x).iter_mut().zip(dx) {
                *v += d;
            }
        }
        Err(error("cycle energy replay did not close"))
    }

    /// Integrate one orbit, including independent sources, without rescaling.
    /// Refine unresolved switch charge on a private copy of a forced orbit.
    /// Use [Self::cycle_energy_with_config] for settings absent from the tape.
    pub fn cycle_energy(&self) -> Result<CycleEnergy> {
        self.integrate_energy(None, 1.)
    }

    /// Retain the simulator's backend, minimum step and other controls during
    /// adaptive replay. Use the recorded method and ceiling, cap the relative
    /// tolerance and suppress flight recording.
    pub fn cycle_energy_with_config(&self, config: &Config) -> Result<CycleEnergy> {
        self.integrate_energy(Some(config), 1.)
    }

    fn integrate_energy(&self, config: Option<&Config>, rtol_scale: f64) -> Result<CycleEnergy> {
        if !self.period.is_finite() || self.period <= 0. {
            return Err(error("cycle energy requires a finite positive period"));
        }
        let mut ledger = Ledger::default();
        let mut index = None;
        let mut scratch = (Vec::new(), LocalStamp::default());
        let mut previous = None;
        let mut polys = Vec::new();
        let mut interpolated = Vec::new();
        let mesh = self.energy_mesh(config, rtol_scale)?;
        for (c, s) in mesh.as_ref().unwrap_or(&self.tape).dense_steps() {
            if !s.start.is_finite()
                || !s.end.is_finite()
                || s.start >= s.end
                || previous.is_some_and(|t| s.start < t)
            {
                return Err(error("invalid cycle energy time grid"));
            }
            previous = Some(s.end);
            let names = index.get_or_insert_with(|| Names::new(c, &mut ledger));
            polys.clear();
            polys.extend((0..s.first.len()).map(|i| s.polynomial(Node(i))));
            if c.switches.iter().any(|s| s.ron == 0.) {
                return Err(error(
                    "power breakdown refuses ron=0 (impulsive charge sharing)",
                ));
            }
            // Integration by parts: ∫ v dq = [v q] - ∫ q dv. In normalized
            // time the Jacobian h cancels from the second integral. This is
            // exact for quadratic v and q and avoids differencing small q.
            let r = 0.5 * 0.6_f64.sqrt();
            for (u, w, edge) in [
                (0., 0., -1.),
                (0.5 - r, 5. / 18., 0.),
                (0.5, 4. / 9., 0.),
                (0.5 + r, 5. / 18., 0.),
                (1., 0., 1.),
            ] {
                let x = s.sample_at(u).unwrap_or_else(|| {
                    interpolated.clear();
                    interpolated.extend(polys.iter().map(|p| p.at(u)));
                    &interpolated
                });
                Point {
                    s: &s,
                    polys: &polys,
                    x,
                    u,
                    w,
                    edge,
                }
                .accumulate(c, names, &mut ledger, &mut scratch)?;
            }
        }
        if previous.is_none() {
            return Err(error("empty cycle energy time grid"));
        }
        let mut rows = Vec::with_capacity(ledger.names.len());
        let mut delivered_j = 0.;
        let mut sum = 0.;
        for (instance, id) in ledger.names {
            let Some(work) = ledger.work[id].take() else {
                continue;
            };
            let total_j = work.flow + work.charge;
            let avg_w = total_j / self.period;
            if !avg_w.is_finite() {
                return Err(error(format!("nonfinite energy for {instance}")));
            }
            if work.source {
                delivered_j += (-total_j).max(0.);
            }
            sum += total_j;
            rows.push(EnergyRow {
                instance,
                flow_j: work.flow,
                charge_j: work.charge,
                total_j,
                avg_w,
                source: work.source,
            });
        }
        let residual = sum.abs() / delivered_j;
        if !delivered_j.is_finite() || !residual.is_finite() || residual > LIMIT {
            return Err(error(format!("cycle conservation residual={residual:e} absorbed_j={sum:e} delivered_j={delivered_j:e}")));
        }
        Ok(CycleEnergy {
            rows,
            residual,
            delivered_j,
        })
    }
}

impl EventOrbit {
    /// Require both balances and every flow, charge and total to agree
    /// within 0.1% of the row scale, with a near-zero absolute floor.
    /// Use [Self::power_breakdown_with_config] for settings absent from the tape.
    pub fn power_breakdown(&self) -> Result<(CycleEnergy, CycleEnergy)> {
        self.compare_energy(None)
    }

    /// Use the originating simulator's controls for both adaptive replays.
    pub fn power_breakdown_with_config(
        &self,
        config: &Config,
    ) -> Result<(CycleEnergy, CycleEnergy)> {
        self.compare_energy(Some(config))
    }

    fn compare_energy(&self, config: Option<&Config>) -> Result<(CycleEnergy, CycleEnergy)> {
        let a = self.coarse.integrate_energy(config, 1.)?;
        // Halve the first-order error budget even on tolerance-limited steps.
        let b = self.refined.integrate_energy(config, 0.25)?;
        if a.rows.len() != b.rows.len() {
            return Err(error("power row count changed"));
        }
        for (x, y) in a.rows.iter().zip(&b.rows) {
            let floor = 1e-6 * a.delivered_j;
            let scale = x.flow_j.abs().max(x.charge_j.abs()).max(x.total_j.abs());
            let drift = (x.flow_j - y.flow_j)
                .abs()
                .max((x.charge_j - y.charge_j).abs())
                .max((x.total_j - y.total_j).abs())
                .max((x.avg_w - y.avg_w).abs() * self.coarse.period);
            if x.instance != y.instance || drift > floor + LIMIT * scale {
                return Err(error(format!(
                    "{} grid drift_j={drift:e} residual={:e} refined_residual={:e}",
                    x.instance, a.residual, b.residual
                )));
            }
        }
        Ok((a, b))
    }
}

struct Point<'a> {
    s: &'a DenseStep,
    polys: &'a [crate::Quadratic],
    x: &'a [f64],
    u: f64,
    w: f64,
    edge: f64,
}
impl Point<'_> {
    fn accumulate(
        &self,
        c: &Circuit,
        names: &Names<'_>,
        ledger: &mut Ledger,
        (local, stamp): &mut (Vec<f64>, LocalStamp),
    ) -> Result<()> {
        let core = &c.core;
        let t = self.s.time_at(self.u);
        let x = self.x;
        let v = |p| voltage(x, p);
        let dv = |p: Node| {
            if p == GROUND {
                0.
            } else {
                let poly = self.polys[p.0];
                self.edge * v(p) - self.w * (2. * poly.a * self.u + poly.b)
            }
        };
        let dt = (self.s.end - self.s.start) * self.w;
        // A behavioral derivative has private argument and rate equations.
        // Only the terminal KCL stamps of C(v) * dV/dt do electrical work.
        let electrical = |p: Node| {
            p != GROUND
                && !core.current_rows[p.0]
                && !core.is_auxiliary_row(p.0)
                && !core.die.nodes.contains(&p)
        };
        let mut linear = Work::default();
        let mut winding_terminals = 0.;
        let products = core.g.product_rows(x).zip(core.q.lin.product_rows(x));
        for (i, (f, q)) in products.enumerate() {
            let p = Node(i);
            if electrical(p) {
                linear.flow += dt * v(p) * f;
                linear.charge += dv(p) * q;
            }
        }
        let mut add = |work: &mut Option<Work>, flow: f64, charge: f64, source, assembled| {
            let row = work.get_or_insert_default();
            row.flow += dt * flow;
            row.charge += charge;
            row.source |= source;
            if assembled {
                linear.flow -= dt * flow;
                linear.charge -= charge;
            }
        };
        let branch = |row| -> Result<f64> {
            let k = core
                .kvl
                .iter()
                .find(|k| k.row == row)
                .ok_or_else(|| error("missing voltage branch"))?;
            let (_, _, p, n, _) = core.linear_branches[k.voltage_term];
            Ok((v(p) - v(n)) * v(row))
        };
        let resistor_power = |i: usize| {
            let (p, n, r) = core.resistors[i];
            let drop = v(p) - v(n);
            let current = core
                .resistor_branches
                .get(&i)
                .map_or_else(|| drop / r, |&b| v(b));
            drop * current
        };
        let Names {
            sources,
            switches,
            native,
            builtin,
            diodes,
            devices,
        } = names;
        for (&id, (_, d)) in devices.iter().zip(&core.sens_devices) {
            let row = &mut ledger.work[id];
            match *d {
                D::Source { .. } | D::Osdi(_) | D::Switch(_) | D::Diode { .. } | D::FoundryDiode(_) => (),
                D::Mos1(_, _, ref stamps) => {
                    // The channel stamp uses the internal D/S voltages.
                    // Its private RD and RS are in the linear KCL matrix.
                    for i in stamps.series.clone() {
                        add(row, resistor_power(i), 0., false, true);
                    }
                }
                D::Resistor(i, ..) | D::DiodeSeries(i, _) => {
                    let (p, n, _) = core.resistors[i];
                    if core.die.nodes.contains(&p) || core.die.nodes.contains(&n) {
                        continue;
                    }
                    add(row, resistor_power(i), 0., false, true)
                }
                D::Capacitor(i) => {
                    let (p, n, cap) = core.capacitors[i];
                    if !core.die.nodes.contains(&p) && !core.die.nodes.contains(&n) {
                        add(row, 0., (dv(p) - dv(n)) * cap * (v(p) - v(n)), false, true)
                    }
                }
                D::Inductor(i) => {
                    let (p, n, b, l) = core.inductors[i];
                    // Remove the terminal KCL stamp exactly once. For an
                    // uncoupled winding use v = L di/dt on the dense current
                    // polynomial. Interpolating v independently breaks the
                    // constitutive law between stages and creates false loss.
                    let terminal = (v(p) - v(n)) * v(b);
                    if !core.coupled_windings {
                        let current = self.polys[b.0];
                        winding_terminals += dt * terminal;
                        let rate =
                            (2. * current.a * self.u + current.b) / (self.s.end - self.s.start);
                        add(row, l * v(b) * rate, 0., false, false)
                    } else {
                        add(row, terminal, 0., false, true)
                    }
                }
                D::Gain {
                    rows: (p, n),
                    control: (a, b),
                    gain,
                    voltage,
                } => {
                    let power = if voltage {
                        branch(p)?
                    } else {
                        (v(p) - v(n)) * gain * (v(a) - v(b))
                    };
                    add(row, power, 0., true, true)
                }
                D::Mutual { .. } => (), // included in winding terminal voltages
            }
        }
        let mut add = |name: &str, flow, charge, source: bool, assembled| {
            let id = ledger.slot(name);
            add(&mut ledger.work[id], flow, charge, source, assembled)
        };
        for (i, (p, n, src)) in core.sources.iter().enumerate() {
            if core.die.nodes.contains(p) || core.die.nodes.contains(n) {
                continue;
            }
            let Some(label) = &sources[i] else { continue };
            if *p != GROUND && core.current_rows[p.0] {
                add(label, branch(*p)?, 0., true, true)
            } else {
                // Independent sources are stored in RHS injection order.
                add(label, (v(*n) - v(*p)) * src.value(t), 0., true, false)
            }
        }
        for (i, tr) in c.transitions.iter().enumerate() {
            add(
                &format!("transition[{i}]"),
                branch(tr.branch)?,
                0.,
                true,
                true,
            )
        }
        for (i, SmoothCurrent(p, n, law)) in core.smooth.iter().enumerate() {
            // A prescribed derivative can also drive a private rate row.
            if !electrical(*p) && !electrical(*n) {
                continue;
            }
            add(
                &format!("drive[{i}]"),
                (v(*p) - v(*n)) * law(t, c.source_limit).0,
                0.,
                true,
                false,
            )
        }
        for (i, (port, drive)) in c
            .norton_ports()
            .iter()
            .zip(c.norton_drives.iter())
            .enumerate()
        {
            let (g, j) = drive.at(t);
            let drop = port.terminal_voltage(x);
            add(
                &format!("norton[{i}]"),
                drop * (g * drop - j),
                0.,
                true,
                false,
            )
        }
        for d in c.drivers.iter() {
            let [gp, gn] = d.conductances(t);
            add(
                OTHER,
                gp * (v(d.vdd) - v(d.pad)).powi(2) + gn * (v(d.vss) - v(d.pad)).powi(2),
                0.,
                false,
                false,
            );
        }
        for (i, sw) in c.switches.iter().enumerate() {
            let drop = v(sw.p) - v(sw.n);
            let current = core
                .switch_branches
                .get(&i)
                .map_or_else(|| drop / sw.resistance(), |&b| v(b));
            add(
                switches[i].unwrap_or(OTHER),
                drop * current,
                0.,
                false,
                false,
            )
        }
        for (i, d) in core.diodes.iter().enumerate() {
            add(
                diodes[i].unwrap_or(OTHER),
                (v(d.p) - v(d.n)) * d.current(x),
                0.,
                false,
                false,
            )
        }
        for (i, d) in core.devices.iter().enumerate() {
            evaluate(d.0.as_ref(), t, x, EvalMode::SAMPLE, local, stamp);
            let source =
                d.0.behavioral_source()
                    .map(|label| label.rsplit(": ").next().unwrap_or(label));
            for (j, &p) in d.0.nodes().iter().enumerate() {
                if electrical(p) {
                    add(
                        builtin[i].or(source).unwrap_or(OTHER),
                        v(p) * stamp.f[j],
                        dv(p) * stamp.q[j],
                        source.is_some(),
                        false,
                    )
                }
            }
        }
        let w = c.workspace.lock().unwrap();
        if let Some(pool) = &w.native {
            for (i, a) in pool.pool.lock().unwrap().devices.iter_mut().enumerate() {
                let name = &native[i];
                local.clear();
                local.extend(a.scatter().local_to_external.iter().map(|&j| x[j as usize]));
                let saved = a.snapshot();
                let result = a
                    .eval(local, t, zams_osdi::abi::ANALYSIS_TRAN)
                    .map(|stamp| {
                        for (j, &kind) in stamp.scatter.slot_class.iter().enumerate() {
                            if kind == SlotClass::Terminal {
                                let p = Node(stamp.scatter.local_to_external[j] as usize);
                                add(name, v(p) * stamp.f[j], dv(p) * stamp.q[j], false, false)
                            }
                        }
                    });
                a.restore(&saved).map_err(native_error)?;
                result.map_err(native_error)?;
            }
        }
        let id = ledger.slot(OTHER);
        let row = ledger.work[id].get_or_insert_default();
        row.flow += linear.flow - winding_terminals;
        row.charge += linear.charge;
        Ok(())
    }
}
