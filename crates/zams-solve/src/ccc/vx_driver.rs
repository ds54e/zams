//! Opt-in transient execution for static CMOS. All rows retain their assembled
//! indices, including voltage-source currents. The ordinary simulator owns
//! startup, unsupported circuits and protected decisions.
//!
//! MOS1 can hold isolated rows. BSIM4 instead schedules the native F/Q
//! tangents. Its private rows, limiters, coupled plates and every terminal
//! current stay in the same implicit system as the analog core.
use super::multirate::MultiRate;
use super::vx_islands::{Islands, Topology};
use super::{ArenaRecipe, Circuit, Node, PartitionId, Pins, GROUND};
use crate::circuit::osdi::native_error;
use crate::detmath;
use crate::linear::{self, Matrix};
use crate::{
    error, voltage, Config, DenseStep, DeviceEval, EvalPoint, LocalStamp, Method, MosType,
    ReducedPreset, Result, Simulator, Source,
};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::Arc;

/// Counts are for the assembled circuit. A qualified island may still spend
/// every step awake. Only committed work contributes to the charge totals.
#[derive(Clone, Debug, Default)]
pub struct VxStats {
    pub devices: usize,
    pub partitions: usize,
    pub digital_devices: usize,
    pub digital_partitions: usize,
    /// Parallel fragments count as one signal pair for SCC admission.
    pub weak_pairs: usize,
    /// BSIM4 gates scheduled in place. Coupled gates are disjoint from
    /// digital_partitions and never contribute to the electrical cut count.
    pub coupled_partitions: usize,
    pub coupled_devices: usize,
    pub native_partitions: usize,
    pub native_devices: usize,
    /// Distinct calibrated transistor geometries, including fanout.
    pub native_templates: usize,
    /// Same unlimited F/Q reference at successive quiet accepted endpoints.
    /// This does not imply a whole device step was skipped.
    pub native_held_references: usize,
    /// Quiet endpoint pairs with both the same unlimited reference and
    /// an uninterrupted resident Jacobian in the BSIM4 adapter.
    pub native_held_jacobians: usize,
    /// Jacobian loads avoided on those uninterrupted quiet intervals.
    /// Excludes hits within intervals that also saw a refresh.
    pub native_skipped_jacobian_loads: u64,
    /// Solver-wide requests and Taylor bypasses, including retries. The
    /// adapter reports full batches on their first lane. Bypass and pass
    /// counters stay with the profiler when stage profiling is active.
    pub native_requests: u64,
    pub native_taylor_hits: u64,
    pub native_jacobian_passes: u64,
    /// Subset of proven partitions eligible for RC scheduling.
    pub slow_partitions: usize,
    pub slow_devices: usize,
    /// Lanes used by the parallel MOS calibration, zero on fallback.
    pub calibration_workers: usize,
    pub steps: usize,
    pub macro_steps: usize,
    /// Omitted channel steps less the once-per-window recalibration.
    pub skipped_device_steps: usize,
    pub wakes: usize,
    /// Committed multi-rate receiver solves and their charge ledger.
    pub reflux_steps: usize,
    pub transferred: f64,
    pub imbalance: f64,
    /// Absolute net terminal charge movement on clamped outputs, C.
    pub clamp_charge: f64,
    pub fallback: Option<&'static str>,
}

/// Create with [Circuit::vx_transient]. All observations and strobe times
/// must be registered before running. Times are seconds, charge is coulombs.
pub struct VxTransientDriver {
    sim: Simulator,
    islands: Option<Islands>,
    cells: Vec<Cell>,
    native: Option<NativeGates>,
    ports: Option<Ports>,
    vdd: Node,
    rail: f64,
    stats: VxStats,
    strobes: Vec<(f64, f64)>,
}

struct Cell {
    inputs: Vec<Node>,
    output: Node,
    parallel_up: bool,
    direct: Vec<usize>,
}

impl Circuit {
    /// Start a VX run with a nominal DC rail and all resolved observation
    /// rows. Use the same Config and preset as for the monolithic reference.
    pub fn vx_transient(
        self,
        config: Config,
        vdd: Node,
        observed: &[Node],
    ) -> Result<VxTransientDriver> {
        let n = self.core.init.len();
        if vdd.0 >= n || observed.iter().any(|r| *r != GROUND && r.0 >= n) {
            return Err(error("unknown VX row"));
        }
        let supply = self
            .dc_boundaries(&[], |_| {})?
            .into_iter()
            .find(|b| b.rail == vdd && b.voltage.is_finite() && b.voltage > 0.);
        let rail = supply.map_or(0., |b| b.voltage);
        let mut stats = VxStats::default();
        let mut cells = vec![];
        let mut native = None;
        let mut circuit = self;
        let mut ports = None;
        let mut islands = None;
        if supply.is_none() || matches!(circuit.reduced_preset, Some(ReducedPreset::Ax)) {
            let t = Topology::new(&circuit)?;
            stats.devices = t.plan.order().len();
            stats.partitions = t.plan.partitions().len();
            stats.fallback = Some(if supply.is_none() {
                "unfixed supply"
            } else {
                "ax preset"
            });
        } else {
            let proof = circuit.vx_islands("vx", vdd, observed)?;
            let plan = proof.plan();
            stats.devices = plan.order().len();
            stats.partitions = plan.partitions().len();
            stats.weak_pairs = proof.weak_pairs();
            stats.digital_partitions = proof.digital().len();
            stats.digital_devices = proof
                .digital()
                .iter()
                .map(|&id| plan.devices(id).len())
                .sum();
            for &id in proof.native() {
                if proof.digital().binary_search(&id).is_err() {
                    stats.coupled_partitions += 1;
                    stats.coupled_devices += plan.devices(id).len();
                }
            }
            if proof.digital().is_empty() && proof.native().is_empty() {
                stats.fallback = Some("no proven islands");
            } else if !circuit.core.recipes.is_empty() {
                match NativeGates::prepare(&circuit, &proof, &config, rail) {
                    Ok((prepared, gates)) => {
                        stats.native_partitions = gates.cells.len();
                        stats.native_devices = gates.cells.iter().map(|c| c.devices.len()).sum();
                        stats.native_templates = gates.templates;
                        stats.calibration_workers = gates.workers;
                        circuit = prepared;
                        native = Some(gates);
                    }
                    Err(_) => stats.fallback = Some("unqualified native gate law"),
                }
            } else if !supported(&circuit, &config) {
                stats.fallback = Some("unsupported transient laws");
            } else {
                let t = proof.topology();
                if !t.floating_passive {
                    let refs = reference_rows(&circuit);
                    for &id in proof.digital() {
                        if let Some(cell) = cell(&circuit, &proof, id, vdd, rail) {
                            if t.can_cut[cell.output.0] && !refs[cell.output.0] {
                                cells.push(cell);
                            }
                        }
                    }
                    if !cells.is_empty() {
                        ports = Ports::find(&circuit, t, observed, &config, &refs)?;
                    }
                }
                stats.slow_partitions = cells.len();
                stats.slow_devices = cells.iter().map(|cell| cell.direct.len()).sum();
                if cells.is_empty() {
                    stats.fallback = Some("no supported cut");
                }
            }
            islands = Some(proof);
        }
        let sim = Simulator::new(circuit, config, vec![], true)?;
        Ok(VxTransientDriver {
            sim,
            islands,
            cells,
            native,
            ports,
            vdd,
            rail,
            stats,
            strobes: vec![],
        })
    }
}

// Native scheduling uses the adapter's own bounded current AND charge
// prediction, which checks every compact voltage (including the five
// private SKY130 rows) at every Newton iterate. No gate voltage is forced,
// no load is removed, and the original solver owns limiter rollback.
struct NativeGates {
    original: Circuit,
    cells: Vec<NativeCell>,
    templates: usize,
    workers: usize,
}

struct NativeCell {
    inputs: Vec<Node>,
    output: Node,
    parallel_up: bool,
    devices: Vec<usize>,
    generations: Vec<(u64, u64)>,
    settle: f64,
    wake_until: f64,
    quiet: bool,
}

#[derive(Default, Clone, Copy)]
struct Pull {
    resistance: f64,
    cap: [f64; 3], // Physical D/G/S order, including internal-node response.
}

// For Y = G + sC, the diagonal of its port Schur complement at s=0
// is Gpp + Gpi*x, with x = -Gii^-1 Gip. Its first derivative is
// [1 y'] C [1 x']', y = -Gii^-T Gpi'. Do not add a shunt to a singular
// body network to make the calibration pass.
fn port_rc(g: &[f64], c: &[f64], n: usize, port: usize) -> Result<(f64, f64)> {
    let diag = n * port + port;
    if n == 4 {
        return Ok((g[diag], c[diag]));
    }
    let solve = |transpose| -> Result<_> {
        let entry = |r: usize, col: usize| {
            if transpose {
                g[n * col + r]
            } else {
                g[n * r + col]
            }
        };
        let mut a = Matrix::new(n - 4);
        let mut rhs = vec![];
        for i in 4..n {
            rhs.push(-entry(i, port));
            for j in 4..n {
                a.add(i - 4, j - 4, entry(i, j));
            }
        }
        Ok(linear::solve(&a, &rhs, &linear::Backend::Auto)?.0)
    };
    let x = solve(false)?;
    let y = solve(true)?;
    let mut drive = g[diag];
    let mut load = c[diag];
    for i in 4..n {
        drive += g[n * port + i] * x[i - 4];
        load += c[n * port + i] * x[i - 4] + y[i - 4] * c[n * i + port];
        for j in 4..n {
            load += y[i - 4] * c[n * i + j] * x[j - 4];
        }
    }
    Ok((drive, load))
}

impl Pull {
    fn characterize(r: &ArenaRecipe, rail: f64) -> Result<Self> {
        let Pins::Mos([_, gate, _, bulk, ..]) = r.ccc_pins() else {
            return Err(error("missing BSIM4 roles"));
        };
        // At the on-state rail VDS=0. Both access nodes and every bulk
        // contact have their equilibrium voltage, even for rbodyMod=1.
        let mut arena = r.build()?;
        if !arena.has_mx_bypass_layout()
            || arena.stamp_may_depend_on_time()
            || !arena.purity_report().charge_conserved
            || gate == GROUND
            || gate == bulk
        {
            return Err(error("uncertified BSIM4 tangent"));
        }
        let high = bulk != GROUND;
        let bias: Vec<_> = arena
            .scatter()
            .local_to_external
            .iter()
            .map(|&row| {
                if high != (row as usize == gate.0) {
                    rail
                } else {
                    0.
                }
            })
            .collect();
        let pin = arena.pin_stamp(&bias).map_err(native_error)?;
        let n = pin.g.len().isqrt();
        if pin.pins != ["d", "g", "s", "b"]
            || !(4..=16).contains(&n)
            || pin.g.len() != n * n
            || pin.c.len() != n * n
        {
            return Err(error("invalid BSIM4 port stamp"));
        }
        let mut pull = Self::default();
        for p in 0..3 {
            let (g, c) = port_rc(&pin.g, &pin.c, n, p)?;
            if !g.is_finite() || !c.is_finite() || (p != 1 && g <= 0.) {
                return Err(error("invalid BSIM4 rail calibration"));
            }
            if p != 1 {
                pull.resistance = pull.resistance.max(1. / g);
            }
            pull.cap[p] = c.abs();
        }
        if !(pull.cap[1] > 0. && pull.resistance.is_finite()) {
            return Err(error("invalid BSIM4 gate capacitance"));
        }
        Ok(pull)
    }
}

// Conservative series resistance at the conducting rail. Only the
// crossing exception needs this bound. A slow gate can still be evaluated
// in the coupled system with its own measured settling time.
pub(super) fn strong_pulls(c: &Circuit, devices: &[u32], rail: f64) -> bool {
    let mut resistance = [0.; 2];
    for &i in devices {
        let i = i as usize;
        let (bulk, r) = if let Some((recipe, _)) = c.core.recipes.get(i) {
            let Pins::Mos([_, _, _, bulk, ..]) = recipe.ccc_pins() else {
                return false;
            };
            if !recipe.model.eq_ignore_ascii_case("bsim4_ecl") {
                return false;
            }
            let Ok(pull) = Pull::characterize(recipe, rail) else {
                return false;
            };
            (bulk, pull.resistance)
        } else {
            let m = &c.core.mos1_group[i - c.core.recipes.len()].1;
            // Linear-region conductance at VDS=0, including the input
            // quiet band. The two complementary pulls must both switch.
            if m.vth <= 1e-3 * rail || m.lambda < 0. {
                return false;
            }
            let g = m.kp * m.multiplier * m.w / m.l * (0.999 * rail - m.vth);
            (m.terminals[3], 1. / g)
        };
        if !(r.is_finite() && r > 0.) {
            return false;
        }
        resistance[usize::from(bulk != GROUND)] += r;
    }
    resistance.iter().all(|&r| r > 0. && r <= 100e3)
}

impl NativeGates {
    fn prepare(c: &Circuit, proof: &Islands, cfg: &Config, rail: f64) -> Result<(Circuit, Self)> {
        let core = &c.core;
        if c.adapter_mode != zams_api::AdapterMode::Mx
            || !c.has_adapter_bypass()
            || proof.topology().floating_passive
            || !cfg.reduced_newton
            || !matches!(c.reduced_preset, Some(ReducedPreset::Mx { .. }))
            || cfg.uic
            || cfg.tral.is_some()
            || cfg.white_noise_seed.is_some()
            || cfg.keep_noise_clock
            || cfg.flight_record_path.is_some()
            || !core.devices.is_empty()
            || core.has_negative_capacitance
            || !core.ic_nodes.is_empty()
            || !core.capacitor_ic.is_empty()
            || !core.temperature_rows.is_empty()
            || !c.switches.is_empty()
            || !c.drivers.is_empty()
            || c.has_delay_history()
            || !c.event_bindings.is_empty()
            || !c.transitions.is_empty()
            || !c.norton_drives.is_empty()
            || !matches!(
                cfg.method,
                Method::SpiceTrap | Method::BackwardEuler | Method::TrBdf2
            )
        {
            return Err(error("unsupported native VX configuration"));
        }
        let mut cells = Vec::new();
        let mut target = vec![None; core.init.len()];
        let refs = reference_rows(c);
        for &id in proof.native() {
            let Some((inputs, output)) = proof.ports(id) else {
                continue;
            };
            if refs[output.0] || inputs.contains(&GROUND) {
                continue;
            }
            let devices: Vec<_> = proof
                .plan()
                .devices(id)
                .iter()
                .map(|&i| i as usize)
                .collect();
            let parallel_up = devices.iter().any(|&i| {
                matches!(core.recipes[i].0.ccc_pins(), Pins::Mos([d,_,s,b,..])
                    if b!=GROUND && ((d,s)==(output,b) || (s,d)==(output,b)))
            });
            target[output.0] = Some(cells.len());
            cells.push(NativeCell {
                inputs: inputs.to_vec(),
                output,
                parallel_up,
                generations: vec![(0, 0); devices.len()],
                devices,
                settle: 0.,
                wake_until: 0.,
                quiet: false,
            });
        }
        if cells.is_empty() {
            return Err(error("no native gates"));
        }

        // A configured model identity includes the library, model card,
        // temperature defaults and Newton settings. Keep all instance
        // geometry, diffusion and multiplicity bits, not just W and L.
        let mut templates = BTreeMap::new();
        let mut representatives = Vec::new();
        let mut index = vec![None; core.recipes.len()];
        let mut terminals = Vec::new();
        let mut needed = vec![false; core.recipes.len()];
        for cell in &cells {
            for &i in &cell.devices {
                needed[i] = true;
            }
        }
        let owner = |node: Node| target.get(node.0).copied().flatten();
        {
            let w = c.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().inner.pool.lock().unwrap();
            for (i, (r, _)) in core.recipes.iter().enumerate() {
                let Pins::Mos([d, g, s, b, GROUND, GROUND]) = r.ccc_pins() else {
                    return Err(error("unrecognized native terminals"));
                };
                terminals.push([d, g, s, b]);
                if !needed[i] && owner(g).is_none() {
                    continue;
                }
                let device = &pool.devices[i];
                if !r.model.eq_ignore_ascii_case("bsim4_ecl")
                    || r.terminals.len() != 4
                    || !device.has_mx_bypass_layout()
                    || device.entity_seed() != 0
                {
                    return Err(error("unsupported native template"));
                }
                let key = (
                    Arc::as_ptr(&r.library),
                    &r.model,
                    &r.inputs,
                    r.tnom_c.map(f64::to_bits),
                    r.temp_c.to_bits(),
                    r.gmin.to_bits(),
                    r.sim_tolerances.map(f64::to_bits),
                    r.instance
                        .iter()
                        .map(|(k, v)| (k, v.to_bits()))
                        .collect::<Vec<_>>(),
                );
                let slot = *templates.entry(key).or_insert_with(|| {
                    representatives.push(i);
                    representatives.len() - 1
                });
                index[i] = Some(slot);
            }
        }
        let mut table = vec![Pull::default(); representatives.len()];
        let workers = linear::workers_for(cfg.osdi_workers, table.len(), 1);
        linear::parallel(&mut table, workers, 1, |j, entry| {
            *entry = Pull::characterize(&core.recipes[representatives[j]].0, rail)?;
            Ok(())
        })?;
        let mut load = vec![0.; cells.len()];
        for (i, &[d, g, s, _]) in terminals.iter().enumerate() {
            if let Some(slot) = index[i] {
                for (p, r) in [d, g, s].into_iter().enumerate() {
                    if let Some(j) = owner(r) {
                        load[j] += table[slot].cap[p];
                    }
                }
            }
        }
        let mut prepared = c.clone();
        let prepared_core = Arc::make_mut(&mut prepared.core);
        let recipes = Arc::make_mut(&mut prepared_core.recipes);
        let mut configured = BTreeMap::<_, zams_osdi::InstanceTemplate>::new();
        for (cell, mut cap) in cells.iter_mut().zip(load) {
            let row = cell.output.0;
            // Worst opposite switching on a crossing contributes a second C.
            // This estimate is used only for scheduling. The actual solver
            // still stamps every off-diagonal term.
            cap += core
                .q
                .lin
                .row(row)
                .iter()
                .map(|&(_, v)| v.abs())
                .sum::<f64>();
            let mut r = [0.; 2];
            for &i in &cell.devices {
                let side = usize::from(terminals[i][3] != GROUND);
                r[side] += table[index[i].unwrap()].resistance;
            }
            // Summing even parallel resistances bounds any conducting path.
            cell.settle = cap * r[0].max(r[1]) * detmath::log(1. / cfg.rtol);
            if !cell.settle.is_finite() || cell.settle <= 0. || !r.iter().all(|&v| v > 0.) {
                return Err(error("invalid BSIM4 settling bound"));
            }
            // Spend at most half the relative rail budget and honor any
            // explicit charge tolerance at the measured Miller load.
            // The adapter enforces the MX trust region, curvature,
            // direction, body-cell and limiter checks on every iterate.
            let radius = crate::tral::MX_RADIUS
                .min(0.5 * rail * cfg.rtol)
                .min(cfg.chgtol.unwrap_or(f64::INFINITY) / cap);
            if !radius.is_finite() || radius <= 0. {
                return Err(error("invalid native radius"));
            }
            for &i in &cell.devices {
                let (recipe, report) = &mut recipes[i];
                let key = (index[i].unwrap(), radius.to_bits());
                let builder = if let Some(template) = configured.get(&key) {
                    template.instance().map_err(native_error)?
                } else {
                    let mut b = recipe.configure_model()?;
                    b.set_bypass_options(radius * 1e6, core.env.history_free)
                        .map_err(native_error)?;
                    b
                };
                let model = recipe.setup(builder)?;
                if !core.layouts[i].matches(&model) || model.purity_report() != report {
                    return Err(error("VX calibration changed BSIM4 layout"));
                }
                configured
                    .entry(key)
                    .or_insert_with(|| model.instance_template());
                recipe.configured = Some(model.instance_template());
            }
        }
        prepared_core.retire_plans();
        Ok((
            prepared,
            Self {
                original: c.clone(),
                cells,
                templates: table.len(),
                workers,
            },
        ))
    }

    fn accept(&mut self, c: &Circuit, step: &DenseStep, rail: f64, stats: &mut VxStats) -> bool {
        let passes = if crate::profiling::Stage::Eval.enter().is_none() {
            let total = c.newton_timing().osdi_newton_evals;
            let delta = total - stats.native_jacobian_passes;
            stats.native_jacobian_passes = total;
            delta
        } else {
            0
        };
        let mut settled_cells = 0;
        let w = c.workspace.lock().unwrap();
        let mut pool = w.native.as_ref().unwrap().inner.pool.lock().unwrap();
        for cell in &mut self.cells {
            // An input event retires *both* complementary references, even
            // when only one device saw the event. A midrail dwell extends
            // the awake interval. Never age this clock on a rejected trial.
            let stable = quiet_target(&cell.inputs, cell.parallel_up, &step.first, rail)
                .is_some_and(|target| {
                    let settled = |r: Node, v: f64| {
                        [step.first[r.0], step.stage[r.0], step.last[r.0]]
                            .iter()
                            .all(|&x| (x - v).abs() <= 1e-3 * rail)
                    };
                    settled(cell.output, target)
                        && cell.inputs.iter().all(|&g| {
                            settled(
                                g,
                                if step.first[g.0] < 0.5 * rail {
                                    0.
                                } else {
                                    rail
                                },
                            )
                        })
                });
            if !stable {
                cell.wake_until = step.end + cell.settle;
            }
            let quiet = stable && step.end >= cell.wake_until;
            settled_cells += usize::from(quiet);
            for (&i, last) in cell.devices.iter().zip(&mut cell.generations) {
                let arena = &mut pool.devices[i];
                if quiet {
                    let generation = arena.mx_hot_affine_anchor().map_or(0, |a| a.generation);
                    let stamp = arena.stamp_gen();
                    let held = generation != 0 && generation == last.0;
                    stats.native_held_references += usize::from(held);
                    // This clock also advances on an eviction, restore or
                    // coefficient change. An anchor match alone cannot
                    // establish that JR/JQ remained resident.
                    if held && stamp == last.1 && passes != 0 {
                        stats.native_held_jacobians += 1;
                        stats.native_skipped_jacobian_loads += passes;
                    }
                    *last = (generation, stamp);
                } else {
                    if cell.quiet {
                        arena.reset_bypass();
                    }
                    *last = (0, 0);
                }
            }
            stats.wakes += usize::from(cell.quiet && !quiet);
            cell.quiet = quiet;
        }
        settled_cells * 2 >= self.cells.len()
    }
}

// A direct PMOS bank implements NAND, a direct NMOS bank NOR.
// Either polarity gives the same answer for a single input.
fn quiet_target(inputs: &[Node], parallel_up: bool, x: &[f64], rail: f64) -> Option<f64> {
    let mut conducting = false;
    for &g in inputs {
        let vin = voltage(x, g);
        if vin.abs() <= 1e-3 * rail {
            conducting |= parallel_up;
        } else if (vin - rail).abs() <= 1e-3 * rail {
            conducting |= !parallel_up;
        } else {
            return None;
        }
    }
    Some(if conducting == parallel_up { rail } else { 0. })
}

fn reference_rows(c: &Circuit) -> Vec<bool> {
    let mut refs = vec![false; c.core.init.len()];
    for (name, &row) in c.core.names.iter() {
        let leaf = name.rsplit('.').next().unwrap_or(name);
        if row.0 < refs.len()
            && (leaf.starts_with("vref")
                || leaf.starts_with("ref_")
                || matches!(leaf, "ref" | "refp" | "refn" | "reference"))
        {
            refs[row.0] = true;
        }
    }
    refs
}

fn supported(c: &Circuit, config: &Config) -> bool {
    let core = &c.core;
    !matches!(config.backend, linear::Backend::Schur { .. })
        && !config.uic
        && config.white_noise_seed.is_none()
        && !config.keep_noise_clock
        && config.tral.is_none()
        && c.modal_rc.is_none()
        && c.norton_drives.is_empty()
        && config.flight_record_path.is_none()
        && core.mos1_group.len() == core.devices.len()
        && core.recipes.is_empty()
        && core.diodes.is_empty()
        && core.smooth.is_empty()
        && core.inductors.is_empty()
        && core.norton_ports.is_empty()
        && core.tlines.is_empty()
        && core.lumped_channels.is_empty()
        && core.ports.is_empty()
        && core.rf_ports.is_empty()
        && !core.has_behavioral_sources
        && core.temperature_rows.is_empty()
        && core.rate_guards.is_empty()
        && core.shorts.is_empty()
        && c.channels.is_empty()
        && core.delay_taps.is_empty()
        && c.transitions.is_empty()
        && c.event_bindings.is_empty()
        && c.switches.is_empty()
        && c.drivers.is_empty()
        && core.ic_nodes.is_empty()
        && core.capacitor_ic.is_empty()
        && core.nodeset.is_empty()
        && core.source_jumps.is_empty()
        && core.pulse_resets.is_empty()
        && !core.has_negative_capacitance
        && core.source_bias.iter().all(Option::is_none)
        && core
            .sources
            .iter()
            .all(|(_, _, s)| matches!(s, Source::Dc(_) | Source::Pulse(_) | Source::Pwl(_)))
        && matches!(
            config.method,
            Method::SpiceTrap | Method::Trapezoidal | Method::BackwardEuler | Method::TrBdf2
        )
}

fn cell(c: &Circuit, proof: &Islands, id: PartitionId, vdd: Node, rail: f64) -> Option<Cell> {
    let (inputs, output) = proof.ports(id)?;
    let mut direct = Vec::new();
    let mut parallel_up = false;
    for &i in proof.plan().devices(id) {
        let m = &c.core.mos1_group[i as usize].1;
        let r = if m.kind == MosType::Pmos { vdd } else { GROUND };
        // Even at the edge of the quiet-input band one network must
        // be off, with the complementary network above threshold.
        if !(m.vth > 1e-3 * rail && m.vth < 0.999 * rail) || m.lambda < 0. {
            return None;
        }
        let [d, _, s, _] = m.terminals;
        if (d, s) == (output, r) || (s, d) == (output, r) {
            parallel_up |= m.kind == MosType::Pmos;
            direct.push(i as usize);
        }
    }
    // Keep the entire series path live. Only a direct pull has all
    // terminals prescribed when inputs and output are held.
    (!direct.is_empty()).then(|| Cell {
        inputs: inputs.to_vec(),
        output,
        parallel_up,
        direct,
    })
}

impl VxTransientDriver {
    pub fn stats(&self) -> &VxStats {
        &self.stats
    }

    pub fn initial(&self) -> &[f64] {
        &self.sim.x
    }

    /// The inclusive guard also protects all preceding state on which the
    /// decision depends. A protected run uses the original adaptive mesh.
    pub fn add_strobe(&mut self, decision: Node, time: f64, guard: f64, hold: f64) -> Result<()> {
        if let Some(proof) = &self.islands {
            proof
                .monitor([0.3 * self.rail, 0.7 * self.rail], 0., 0., 1)?
                .add_strobe(decision, time, guard, hold)?;
        } else if decision.0 >= self.sim.x.len()
            || !(time - guard).is_finite()
            || !(time + hold).is_finite()
            || guard < 0.
            || hold < 0.
        {
            return Err(error("invalid VX decision window"));
        }
        self.strobes.push((time - guard, time + hold));
        Ok(())
    }

    /// Deliver only accepted steps. The initial DC sample is available via
    /// `initial`. The callback can sample any row of the dense output.
    pub fn run(mut self, end: f64, mut observe: impl FnMut(&DenseStep)) -> Result<VxStats> {
        if !end.is_finite() || end < 0. {
            return Err(error("invalid VX horizon"));
        }
        if self.strobes.iter().any(|&(a, b)| a <= end && b >= 0.) {
            self.stats.fallback = Some("strobe");
            self.stats.wakes += 1;
            if let Some(gates) = self.native.take() {
                self.sim = Simulator::new(gates.original, self.sim.config.clone(), vec![], true)?;
            }
        }
        if self.stats.fallback.is_none() && self.native.is_none() {
            let mut engine = Engine::new(&self.sim, &self.cells, self.vdd, self.rail)?;
            engine.run(end, &mut self.stats, &mut self.ports, &mut observe)?;
        } else {
            self.sim.with_mx_defect_governor(|sim| {
                let depth = sim.config.chord_depth;
                while sim.time < end {
                    let (step, _) = sim.step(end)?;
                    if let Some(native) = &mut self.native {
                        let quiet = native.accept(&sim.circuit, &step, self.rail, &mut self.stats);
                        // With most gates settled, a Newton pass can keep
                        // their resident tangents. Avoid speculative chord
                        // probes of the entire circuit on the next step.
                        // Retain the preset at breakpoints and on wakeup.
                        sim.config.chord_depth = if depth == 2
                            && quiet
                            && step.method == Method::SpiceTrap
                            && !sim.circuit.is_corner(step.end)
                        {
                            1
                        } else {
                            depth
                        };
                    }
                    observe(&step);
                    self.stats.steps += 1;
                    sim.recycle_step(step);
                }
                sim.finish_transient()
            })?;
        }
        if self.native.is_some() {
            let c = &self.sim.circuit;
            self.stats.native_requests = c.disk_tral_stats().total_device_evals;
            if crate::profiling::Stage::Eval.enter().is_none() {
                let w = c.workspace.lock().unwrap();
                let mut pool = w.native.as_ref().unwrap().inner.pool.lock().unwrap();
                self.stats.native_taylor_hits = pool
                    .devices
                    .iter_mut()
                    .map(|a| a.take_bsim4_hits()[0])
                    .sum();
            }
        }
        Ok(self.stats)
    }
}

// MOS1 has no limiter or private history. Keep one stamp per channel for
// calibration and scatter in the original order, independent of lane count.
// Only independent per-channel evaluations run in parallel. Keep enough
// tiles for small decoder arrays to exercise the full worker budget.
const STAMP_GRAIN: usize = 4;

struct Engine<'a> {
    c: &'a Circuit,
    cfg: &'a Config,
    cells: &'a [Cell],
    vdd: Node,
    rail: f64,
    drives: Vec<Drive>,
    fixed: Vec<bool>,
    fanout: Vec<Vec<usize>>,
    inputs: Vec<Vec<Node>>,
    cooldown: Vec<u8>,
    factor: RefCell<Option<linear::Factorization>>,
    stamps: Vec<LocalStamp>,
    rows: Vec<usize>,
    index: Vec<usize>,
    awake: Vec<usize>,
    held: Vec<bool>,
    prior: Vec<bool>,
    idle: Vec<bool>,
    queue: Vec<usize>,
    live_linear: Vec<usize>,
    reusable: bool,
    base: Laws,
    state: Point,
    step: f64,
}

// The grounded KVL equation eliminates the voltage and its branch. The
// branch KCL is back-substituted with the complete terminal charge history.
struct Drive {
    row: usize,
    branch: usize,
    sign: f64,
    source: usize,
}

#[derive(Clone)]
struct Laws {
    f: Vec<f64>,
    q: Vec<f64>,
    g: Vec<f64>,
    cap: Vec<f64>,
}

impl Laws {
    fn new(n: usize) -> Self {
        Self {
            f: vec![0.; n],
            q: vec![0.; n],
            g: vec![0.; n],
            cap: vec![0.; n],
        }
    }

    fn clear(&mut self) {
        self.f.fill(0.);
        self.q.fill(0.);
        self.g.fill(0.);
        self.cap.fill(0.);
    }

    fn copy_from(&mut self, other: &Self) {
        self.f.copy_from_slice(&other.f);
        self.q.copy_from_slice(&other.q);
        self.g.copy_from_slice(&other.g);
        self.cap.copy_from_slice(&other.cap);
    }

    fn add(&mut self, pins: [Node; 4], s: &LocalStamp) {
        for (i, r) in pins.into_iter().enumerate() {
            if r == GROUND {
                continue;
            }
            self.f[r.0] += s.f[i];
            self.q[r.0] += s.q[i];
            for (j, p) in pins.into_iter().enumerate() {
                if r == p {
                    self.g[r.0] += s.jf[4 * i + j];
                    self.cap[r.0] += s.jq[4 * i + j];
                }
            }
        }
    }
}

struct Point {
    t: f64,
    x: Arc<[f64]>,
    laws: Laws,
}

struct Trial {
    last: Point,
    steps: Vec<DenseStep>,
    next_step: f64,
}

impl<'a> Engine<'a> {
    fn new(sim: &'a Simulator, cells: &'a [Cell], vdd: Node, rail: f64) -> Result<Self> {
        let c = &sim.circuit;
        let cfg = &sim.config;
        let n = sim.x.len();
        let mut drives = vec![];
        let mut fixed = vec![false; n];
        let mut ideal = vec![false; n];
        let boundaries = c.dc_boundaries(&[], |veto| {
            if veto.reasons == [super::super::BoundaryVetoReason::TimeDependentSource] {
                ideal[veto.branch.0] = true;
            }
        })?;
        for b in boundaries {
            ideal[b.branch.0] = true;
        }
        for k in &c.core.kvl {
            if !ideal[k.row.0] {
                continue;
            }
            let [p, q] = c
                .voltage_source_pins(k.row.0)
                .ok_or_else(|| error("VX voltage source missing pins"))?;
            let (row, sign) = super::super::grounded_rail(p, q)
                .ok_or_else(|| error("invalid VX ground reference"))?;
            fixed[row.0] = true;
            fixed[k.row.0] = true;
            drives.push(Drive {
                row: row.0,
                branch: k.row.0,
                sign,
                source: k.source.unwrap(),
            });
        }
        let mut fanout = vec![vec![]; n];
        let mut inputs = vec![vec![]; n];
        for cell in cells {
            for &g in cell.inputs.iter().filter(|&&g| g != GROUND) {
                inputs[cell.output.0].push(g);
                fanout[g.0].push(cell.output.0);
            }
        }
        // Even a weak plate transmits an event in both directions. Its
        // original signed charge is still in linear() and certify().
        for &(a, b, _) in &c.core.capacitors {
            if a != GROUND && b != GROUND {
                fanout[a.0].push(b.0);
                fanout[b.0].push(a.0);
            }
        }
        let mut engine = Self {
            drives,
            fixed,
            fanout,
            inputs,
            cooldown: vec![0; n],
            factor: RefCell::new(None),
            c,
            cfg,
            cells,
            vdd,
            rail,
            stamps: vec![LocalStamp::default(); c.core.mos1_group.len()],
            rows: vec![],
            index: vec![usize::MAX; n],
            awake: vec![],
            held: vec![false; n],
            prior: vec![false; n],
            idle: vec![false; c.core.mos1_group.len()],
            queue: Vec::new(),
            live_linear: Vec::new(),
            reusable: false,
            base: Laws::new(n),
            state: Point {
                t: 0.,
                x: sim.x.clone(),
                laws: Laws::new(n),
            },
            step: cfg.initial_step.clamp(cfg.min_step, cfg.max_step),
        };
        engine.calibrate(None)?;
        Ok(engine)
    }

    fn calibrate(&mut self, previous: Option<&[f64]>) -> Result<()> {
        let mos = &self.c.core.mos1_group;
        let x = &self.state.x;
        let time = self.state.t;
        linear::parallel(
            &mut self.stamps,
            self.cfg.osdi_workers,
            STAMP_GRAIN,
            |i, s| {
                let m = &mos[i].1;
                let bias = m.terminals.map(|r| voltage(x, r));
                // MOS1 is time invariant. Only committed points update
                // these stamps. Compare every pin, including signed zero.
                if previous.is_some_and(|old| {
                    m.terminals
                        .into_iter()
                        .zip(bias)
                        .all(|(r, v)| voltage(old, r).to_bits() == v.to_bits())
                }) {
                    return Ok(());
                }
                s.clear(4);
                m.evaluate(
                    &EvalPoint {
                        x: &bias,
                        time,
                        tran: true,
                        init_lim: false,
                        enable_lim: false,
                    },
                    s,
                );
                Ok(())
            },
        )?;
        let laws = &mut self.state.laws;
        laws.clear();
        Self::linear(self.c, x, laws, 0..x.len());
        Self::sources(self.c, time, laws);
        for ((_, m), s) in mos.iter().zip(&self.stamps) {
            laws.add(m.terminals, s);
        }
        if !linear::all_finite(&laws.f)
            || !linear::all_finite(&laws.q)
            || !linear::all_finite(&laws.g)
            || !linear::all_finite(&laws.cap)
        {
            return Err(error("nonfinite VX calibration"));
        }
        Ok(())
    }

    fn linear(c: &Circuit, x: &[f64], laws: &mut Laws, rows: impl Iterator<Item = usize>) {
        let core = &c.core;
        for i in rows {
            for &(j, v) in core.g.row(i) {
                laws.f[i] += v * x[j];
                if i == j {
                    laws.g[i] += v;
                }
            }
            for &(j, v) in core.q.lin.row(i) {
                laws.q[i] += v * x[j];
                if i == j {
                    laws.cap[i] += v;
                }
            }
        }
    }

    fn sources(c: &Circuit, t: f64, laws: &mut Laws) {
        for (p, n, source) in &c.core.sources {
            let v = source.value(t);
            if *p != GROUND {
                laws.f[p.0] -= v;
            }
            if *n != GROUND {
                laws.f[n.0] += v;
            }
        }
    }

    // At a stable input use the actual small-signal pull conductance and
    // total differential load (including fanout) to predict exponential
    // settling. Only hold when even the asymptote is below the voltage
    // budget. The transition itself always gets the full channel law.
    fn quiet(&self, cell: &Cell, h: f64) -> bool {
        let i = cell.output.0;
        let x = &self.state.x;
        let y = x[i];
        let supply = self.rail;
        let Some(target) = quiet_target(&cell.inputs, cell.parallel_up, x, supply) else {
            return false;
        };
        let l = &self.state.laws;
        let g = l.g[i];
        // For the time constant only, add the second C of a possible
        // opposite transition. Keep the physical matrix and the charge
        // certificate at their original values.
        let cap = l.cap[i]
            + self
                .c
                .core
                .q
                .lin
                .row(i)
                .iter()
                .filter(|&&(j, _)| i != j && !self.fixed[j])
                .map(|&(_, v)| v.abs())
                .sum::<f64>();
        if !(g > 0. && cap >= 0.) || (y - target).abs() > 1e-4 * supply {
            return false;
        }
        let equilibrium = (y - l.f[i] / g).clamp(0., supply);
        let decay = if cap == 0. {
            0.
        } else {
            detmath::exp(-h * g / cap)
        };
        let predicted = equilibrium + (y - equilibrium) * decay;
        let limit = self.limit(y);
        (predicted - y).abs() <= limit && (l.f[i] / g).abs() <= limit
    }

    fn limit(&self, y: f64) -> f64 {
        let [rel, _, abs] = self.c.newton_tolerances();
        0.1 * (abs.min(self.cfg.atol) + rel.min(self.cfg.rtol) * y.abs()).min(1e-4)
    }

    fn schedule(&mut self, h: f64, force: bool, ports: Option<&Ports>) -> usize {
        std::mem::swap(&mut self.held, &mut self.prior);
        self.held.fill(false);
        self.idle.fill(false);
        if !force {
            // Propagate an event through the entire downstream logic cone
            // before starting Newton. An unknown input gets a live MOS
            // stamp and a voltage + charge check at every implicit stage.
            let mut queue = std::mem::take(&mut self.queue);
            for d in &self.drives {
                let v = d.sign * self.c.core.sources[d.source].2.value(self.state.t + h);
                if v != self.state.x[d.row] {
                    queue.push(d.row);
                }
            }
            for cell in self.cells {
                let i = cell.output.0;
                self.held[i] = self.cooldown[i] == 0 && self.quiet(cell, h);
                if !self.held[i] {
                    queue.push(i);
                }
            }
            while let Some(i) = queue.pop() {
                for &j in &self.fanout[i] {
                    if std::mem::take(&mut self.held[j]) {
                        queue.push(j);
                    }
                }
            }
            self.queue = queue;
            // Held rows never move. The only other idle terminals are
            // ground and driven voltages (dc_boundaries excludes tapped
            // branch currents). Recheck the drives at each commit.
            if self.reusable && self.prior == self.held && ports.is_none() {
                return 0;
            }
            // Never omit a stamp touching a changing terminal. A single
            // awake neighbour restores its entire four-terminal charge law.
            for cell in self.cells {
                if self.held[cell.output.0]
                    && cell
                        .inputs
                        .iter()
                        .all(|&g| g == GROUND || self.fixed[g.0] || self.held[g.0])
                {
                    for &i in &cell.direct {
                        self.idle[i] = true;
                    }
                }
            }
        }
        self.reusable = !force && ports.is_none();
        if self.prior != self.held || ports.is_some() || force {
            self.factor.get_mut().take();
        }
        self.rows.clear();
        self.index.fill(usize::MAX);
        for (i, &held) in self.held.iter().enumerate() {
            if !held && !self.fixed[i] && ports.is_none_or(|p| p.output.0 != i) {
                self.index[i] = self.rows.len();
                self.rows.push(i);
            }
        }
        self.awake.clear();
        self.base.clear();
        for (i, &skip) in self.idle.iter().enumerate() {
            if skip {
                self.base
                    .add(self.c.core.mos1_group[i].1.terminals, &self.stamps[i]);
            } else {
                self.awake.push(i);
            }
        }
        // Fold a complete linear row only if all its columns stay clamped.
        // Keep crossings live and preserve idle / linear / source / awake order.
        self.live_linear.clear();
        let core = &self.c.core;
        let clamped = (0..self.index.len()).filter(|&i| {
            let constant = core
                .g
                .row(i)
                .iter()
                .chain(core.q.lin.row(i))
                .all(|&(j, _)| self.held[j] && !self.fixed[j]);
            if !constant {
                self.live_linear.push(i);
            }
            constant
        });
        Self::linear(self.c, &self.state.x, &mut self.base, clamped);
        self.cells
            .iter()
            .filter(|cell| {
                let i = cell.output.0;
                self.prior[i] && !self.held[i]
            })
            .count()
    }

    // Build the exact principal Newton system for the remaining rows.
    // Residuals are still accumulated on the held side of every crossing.
    fn stage(&self, t: f64, seed: &[f64], k: f64, history: &[f64]) -> Result<Point> {
        let mut x = seed.to_vec();
        let core = &self.c.core;
        for d in &self.drives {
            x[d.row] = d.sign * core.sources[d.source].2.value(t);
            if !x[d.row].is_finite() {
                return Err(error("nonfinite VX boundary voltage"));
            }
            x[d.branch] = 0.;
        }
        let mut local = LocalStamp::default();
        let mut lin = Matrix::new(self.rows.len());
        for (j, &i) in self.rows.iter().enumerate() {
            for (matrix, scale) in [(&*core.g, 1.), (&core.q.lin, k)] {
                for &(col, v) in matrix.row(i) {
                    let p = self.index[col];
                    if p != usize::MAX {
                        lin.add(j, p, v * scale);
                    }
                }
            }
        }
        lin.freeze();
        let mut l = self.base.clone();
        let mut rhs = Vec::with_capacity(self.rows.len());
        let mut dx = Vec::new();
        for iter in 0..24 {
            if iter != 0 {
                l.copy_from(&self.base);
            }
            Self::linear(self.c, &x, &mut l, self.live_linear.iter().copied());
            Self::sources(self.c, t, &mut l);
            let mut a = lin.clone();
            for &id in &self.awake {
                let m = &core.mos1_group[id].1;
                let bias = m.terminals.map(|r| voltage(&x, r));
                local.clear(4);
                m.evaluate(
                    &EvalPoint {
                        x: &bias,
                        time: t,
                        tran: true,
                        init_lim: false,
                        enable_lim: false,
                    },
                    &mut local,
                );
                l.add(m.terminals, &local);
                let idx = m
                    .terminals
                    .map(|r| self.index.get(r.0).copied().unwrap_or(usize::MAX));
                for (i, r) in idx.into_iter().enumerate() {
                    if r == usize::MAX {
                        continue;
                    }
                    for (j, col) in idx.into_iter().enumerate() {
                        if col != usize::MAX {
                            let s = 4 * i + j;
                            a.add(r, col, local.jf[s] + k * local.jq[s]);
                        }
                    }
                }
            }
            rhs.clear();
            rhs.extend(
                self.rows
                    .iter()
                    .map(|&i| (history[i] - k * l.q[i]) - l.f[i]),
            );
            if !rhs.is_empty() {
                let mut cache = self.factor.borrow_mut();
                if let Some(f) = cache.as_mut() {
                    if !f.update_block(&a)? {
                        cache.take();
                    }
                }
                if cache.is_none() {
                    *cache = Some(linear::Factorization::new(&a, &self.cfg.backend)?);
                }
                dx = cache.as_mut().unwrap().solve_into(&a, &rhs, dx)?.0;
            }
            let mut largest = 0.0_f64;
            let mut converged = true;
            for (&i, &d) in self.rows.iter().zip(&dx) {
                if !d.is_finite() {
                    return Err(error("nonfinite VX update"));
                }
                let current = core.current_rows[i];
                let absolute = if current {
                    core.tolerances[1]
                } else {
                    core.tolerances[2].min(self.cfg.atol)
                };
                converged &= d.abs()
                    <= 0.01 * (absolute + core.tolerances[0].min(self.cfg.rtol) * x[i].abs());
                if !current {
                    largest = largest.max(d.abs());
                }
            }
            if converged && linear::all_finite(&l.f) && linear::all_finite(&l.q) {
                // A quiet output is a voltage clamp to its conducting rail.
                // Return the entire stage residual (including fanout Q) as
                // one two-terminal current stamp before solving rail KCL.
                // The low-side return is implicit ground. This also carries
                // the correct derivative history through the second TR stage.
                for cell in self.cells {
                    let i = cell.output.0;
                    if self.held[i] {
                        let current = history[i] - k * l.q[i];
                        let through = current - l.f[i];
                        l.f[i] = current;
                        if x[i] > 0.5 * self.rail {
                            l.f[self.vdd.0] -= through;
                        }
                    }
                }
                for d in &self.drives {
                    let i = d.row;
                    x[d.branch] = d.sign * ((history[i] - k * l.q[i]) - l.f[i]);
                    l.f[i] += d.sign * x[d.branch];
                }
                if !linear::all_finite(&x) {
                    return Err(error("VX source current overflow"));
                }
                return Ok(Point {
                    t,
                    x: x.into(),
                    laws: l,
                });
            }
            let damping = (0.25 / largest).min(1.);
            for (&i, &d) in self.rows.iter().zip(&dx) {
                x[i] += damping * d;
            }
        }
        Err(error(format!(
            "VX Newton convergence failure at {t:e}, k={k:e}"
        )))
    }

    fn micro(&self, first: &Point, end: f64, veto: &mut [bool]) -> Result<(Point, DenseStep, f64)> {
        let start = first.t;
        let h = end - start;
        let method = match self.cfg.method {
            Method::SpiceTrap if start == 0. || self.c.is_corner(start) => Method::BackwardEuler,
            m => m,
        };
        let tr = method == Method::TrBdf2;
        let be = method == Method::BackwardEuler;
        let middle = if tr { crate::GAMMA } else { 0.5 };
        let k = if tr {
            2. / (middle * h)
        } else if be {
            1. / h
        } else {
            2. / h
        };
        let old = &first.laws;
        let mut history: Vec<_> = old
            .q
            .iter()
            .enumerate()
            .map(|(i, &q)| {
                k * q
                    - if !be && self.c.trap_storage(i) {
                        old.f[i]
                    } else {
                        0.
                    }
            })
            .collect();
        let mid = if tr {
            let m = self.stage(start + middle * h, &first.x, k, &history)?;
            self.certify(&m, veto)?;
            let w = 1. / (middle * (2. - middle));
            for (i, d) in history.iter_mut().enumerate() {
                *d = k * (old.q[i] + w * (m.laws.q[i] - old.q[i]));
            }
            Some(m)
        } else {
            None
        };
        let last = self.stage(end, mid.as_ref().map_or(&first.x, |m| &m.x), k, &history)?;
        self.certify(&last, veto)?;
        let mut lte = 0.0_f64;
        if self.cfg.adaptive {
            // Difference between the integrated current and the endpoint
            // trapezoid for TR-BDF2. Use the change of current for BE.
            for &i in &self.rows {
                if !self.c.trap_storage(i) {
                    continue;
                }
                let new = &last.laws;
                let defect = if tr {
                    (new.q[i] - old.q[i]) + 0.5 * h * (old.f[i] + new.f[i])
                } else {
                    0.5 * h * (new.f[i] - old.f[i])
                };
                let scale = old.q[i]
                    .abs()
                    .max(new.q[i].abs())
                    .max(new.cap[i] * self.rail);
                let tol = self.cfg.trtol.unwrap_or(1.)
                    * (self.cfg.rtol * scale
                        + self.cfg.atol * new.cap[i].abs()
                        + self.cfg.chgtol.unwrap_or(1e-18));
                if !defect.is_finite() || !tol.is_finite() || tol <= 0. {
                    return Err(error("invalid VX charge error estimate"));
                }
                lte = lte.max(defect.abs() / tol);
            }
        }
        let stage = mid.map_or_else(
            || {
                first
                    .x
                    .iter()
                    .zip(last.x.iter())
                    .map(|(a, b)| 0.5 * (a + b))
                    .collect()
            },
            |m| m.x.to_vec(),
        );
        let step = DenseStep {
            start,
            end,
            middle,
            first: first.x.clone(),
            stage,
            last: last.x.clone(),
            method,
        };
        Ok((last, step, lte))
    }

    fn trial(&self, limit: f64, count: usize, veto: &mut [bool]) -> Result<Trial> {
        let mut endpoint = None;
        let mut steps = Vec::with_capacity(count);
        let dt = self.step;
        let mut grow = self.cfg.adaptive;
        for _ in 0..count {
            let start = endpoint.as_ref().unwrap_or(&self.state);
            let t = start.t;
            if t == limit {
                break;
            }
            let mut end = (t + dt).min(limit);
            if limit - end < 128. * f64::EPSILON * limit {
                end = limit;
            }
            if end <= t {
                return Err(error("VX time resolution exhausted"));
            }
            let (last, step, lte) = self.micro(start, end, veto)?;
            if self.cfg.adaptive {
                if !lte.is_finite() || lte > 1. {
                    return Err(error("VX charge truncation error"));
                }
                grow &= lte < 0.125;
            }
            steps.push(step);
            endpoint = Some(last);
            if veto.iter().any(|&v| v) {
                break;
            }
        }
        Ok(Trial {
            last: endpoint.ok_or_else(|| error("empty VX trial"))?,
            steps,
            next_step: if grow {
                (2. * dt).min(self.cfg.max_step)
            } else {
                dt
            },
        })
    }

    fn run(
        &mut self,
        end: f64,
        stats: &mut VxStats,
        ports: &mut Option<Ports>,
        observe: &mut impl FnMut(&DenseStep),
    ) -> Result<()> {
        stats.calibration_workers =
            linear::workers_for(self.cfg.osdi_workers, self.stamps.len(), STAMP_GRAIN);
        let mut veto = vec![false; self.held.len()];
        while self.state.t < end {
            let start = self.state.t;
            let limit = self
                .c
                .next_step_break(start, end)
                .map_or(end, |v| v.min(end));
            let count = if self.step * 4. <= limit - start {
                4
            } else {
                2
            };
            let h = (self.step * count as f64).min(limit - start);
            veto.fill(false);
            for n in &mut self.cooldown {
                *n = n.saturating_sub(1);
            }
            stats.wakes += self.schedule(h, false, ports.as_ref());
            let mut tried_full = false;
            loop {
                let mut trial = match self.trial(limit, count, &mut veto) {
                    Ok(trial) => trial,
                    Err(e) if tried_full => {
                        if self.step <= self.cfg.min_step || !self.cfg.adaptive {
                            return Err(e);
                        }
                        self.step = (0.5 * self.step).max(self.cfg.min_step);
                        continue;
                    }
                    Err(_) => {
                        self.schedule(h, true, None);
                        stats.wakes += 1;
                        tried_full = true;
                        continue;
                    }
                };
                if !tried_full && veto.iter().any(|&v| v) {
                    // Miller coupling can run upstream. Grow the active
                    // region in chunks on each retry and retain it across
                    // windows to avoid repeated failed speculation.
                    for (i, flag) in veto.iter_mut().enumerate() {
                        if std::mem::take(flag) {
                            let mut cone = vec![Node(i)];
                            for _ in 0..4 {
                                let mut next = Vec::new();
                                for node in cone {
                                    self.cooldown[node.0] = 8;
                                    next.extend_from_slice(&self.inputs[node.0]);
                                }
                                cone = next;
                            }
                        }
                    }
                    self.schedule(h, false, ports.as_ref());
                    stats.wakes += 1;
                    continue;
                }
                if !tried_full {
                    if let Some(p) = ports.as_mut() {
                        if p.solve(self, &mut trial, stats).is_err() {
                            self.schedule(h, true, None);
                            stats.wakes += 1;
                            tried_full = true;
                            continue;
                        }
                    }
                }
                let Trial {
                    last: next,
                    steps,
                    next_step,
                } = trial;
                let skipped = self.stamps.len() - self.awake.len();
                // Each omitted channel is recalibrated once per window.
                stats.skipped_device_steps += skipped * (steps.len() - 1);
                stats.macro_steps += usize::from(skipped != 0 && steps.len() > 1);
                stats.steps += steps.len();
                for (i, &held) in self.held.iter().enumerate() {
                    if held {
                        stats.clamp_charge += (next.laws.q[i] - self.state.laws.q[i]).abs();
                    }
                }
                self.reusable &= self
                    .drives
                    .iter()
                    .all(|d| next.x[d.row].to_bits() == self.state.x[d.row].to_bits());
                let previous = std::mem::replace(&mut self.state, next);
                self.step = next_step;
                self.calibrate(Some(&previous.x))?;
                for step in &steps {
                    observe(step);
                }
                break;
            }
        }
        Ok(())
    }

    // Check *each* implicit stage before releasing any history. A pulse
    // inside one macro-step cannot cancel its own boundary veto. Bound
    // both instantaneous Miller injection (Q/C) and resistive displacement
    // (I/G) using the most recent full calibration. An input event or a
    // failed bound replays the affected cone on the fast mesh.
    fn certify(&self, point: &Point, veto: &mut [bool]) -> Result<()> {
        if (point.x[self.vdd.0] - self.rail).abs() > self.limit(self.rail) {
            return Err(error("VX supply left its fixed rail"));
        }
        let start = &self.state;
        for cell in self.cells {
            let i = cell.output.0;
            if self.held[i] {
                let dq = (point.laws.q[i] - start.laws.q[i]).abs();
                let current = (point.laws.f[i] - start.laws.f[i]).abs();
                let limit = self.limit(start.x[i]);
                veto[i] |= cell
                    .inputs
                    .iter()
                    .any(|&g| voltage(&point.x, g) != voltage(&start.x, g))
                    || !current.is_finite()
                    || dq > limit * start.laws.cap[i].min(point.laws.cap[i])
                    || current > limit * start.laws.g[i];
            }
        }
        Ok(())
    }
}

// A passive receiver with no return path gives a triangular Schur system.
// The driving CCC remains on the fast mesh. The integrated fast current is
// the only forcing on the slow plate. Unknown or bidirectional loads stay
// in Newton, including every crossing capacitor.
struct Ports {
    control: MultiRate,
    input: Node,
    output: Node,
    gain: f64,
    g: f64,
    cap: f64,
}

impl Ports {
    fn find(
        c: &Circuit,
        t: &Topology,
        protected: &[Node],
        cfg: &Config,
        refs: &[bool],
    ) -> Result<Option<Self>> {
        let core = &c.core;
        for &(a, b, input, neg, gain) in &core.linear_branches {
            if neg != GROUND || input == GROUND || t.owner[input.0].is_none() || !t.can_cut[input.0]
            {
                continue;
            }
            let (output, gain) = match (a, b) {
                (GROUND, n) => (n, gain),
                (n, GROUND) => (n, -gain),
                _ => continue,
            };
            let j = output.0;
            if output == GROUND
                || !t.can_cut[j]
                || t.owner[j].is_some()
                || protected.contains(&output)
                || protected.contains(&input)
                || refs[output.0]
                || refs[input.0]
                || core
                    .sources
                    .iter()
                    .any(|(p, n, _)| *p == output || *n == output)
                || core
                    .mos1_group
                    .iter()
                    .any(|(_, m)| m.terminals.contains(&output))
                || core.g.row(j).len() != 2
                || core.g.get(j, input.0) != -gain
                || core.q.lin.row(j).len() != 1
                || (0..core.init.len())
                    .any(|i| i != j && (core.g.get(i, j) != 0. || core.q.lin.get(i, j) != 0.))
            {
                continue;
            }
            let g = core.g.get(j, j);
            let cap = core.q.lin.get(j, j);
            if g > 0. && cap > 0. {
                let mut control = c.ccc_multirate("vx", &[input], &[output], 1, protected)?;
                control.configure(1, cfg.osdi_workers.max(1), cfg.rtol, cfg.atol)?;
                return Ok(Some(Self {
                    control,
                    input,
                    output,
                    gain,
                    g,
                    cap,
                }));
            }
        }
        Ok(None)
    }

    fn solve(
        &mut self,
        engine: &mut Engine<'_>,
        trial: &mut Trial,
        stats: &mut VxStats,
    ) -> Result<()> {
        let start = engine.state.t;
        let initial = engine.state.x.clone();
        let steps = &mut trial.steps;
        let h = trial.last.t - start;
        let mut fallback = None;
        let mut replay = |retry: f64| {
            // The RC port has no reverse coupling. Even so, a veto
            // discards *all* trial samples, restores every omitted row,
            // and advances the full Newton system to the controller's stop.
            engine.schedule(h, true, None);
            let stop = (start + retry).min(trial.last.t);
            if stop <= start {
                return Err(error("VX retry underflow"));
            }
            let mut veto = vec![false; engine.held.len()];
            let exact = engine.trial(stop, steps.len(), &mut veto)?;
            if exact.last.t != stop {
                return Err(error("incomplete VX retry"));
            }
            let value = exact.last.x[self.output.0];
            fallback = Some(exact);
            Ok(value)
        };
        if steps.len() < 2 {
            replay(h)?;
            *trial = fallback.unwrap();
            return Ok(());
        }
        let y = initial[self.output.0];
        let (g, c, gain) = (self.g, self.cap, self.gain);
        let mut a = Matrix::new(2);
        // After the fast solve the port potential is prescribed (unit row).
        a.add(0, 0, 1.);
        a.add(1, 0, -h * gain);
        a.add(1, 1, c + h * g);
        let mut end = y;
        let report = self.control.step(
            &mut end,
            h,
            &a,
            |_, fast| {
                fast.delta_q[0] = 0.;
                fast.slow_mean[0] = gain * initial[self.input.0];
                for step in steps.iter() {
                    let current = step
                        .weights()
                        .iter()
                        .map(|&(u, w)| w * gain * step.node_at(self.input, u))
                        .sum();
                    fast.push(step.end - step.start, 1., &[current], &[y])?;
                }
                Ok(())
            },
            |v, rhs, slow| {
                slow.c.add(0, 0, c);
                slow.g.add(0, 0, g);
                // Solve in increments. Extract KCL separately before a
                // tiny capacitor swing can disappear in the DC offset.
                let dv = (rhs[0] - h * g * y) / (c + h * g);
                *v = y + dv;
                slow.received[0] = c * dv + h * g * *v;
                let mut fine = y;
                for (step, point) in steps.iter().zip(&mut slow.boundary) {
                    let dt = step.end - step.start;
                    fine += (dt * (gain * step.last[self.input.0] - g * fine)) / (c + dt * g);
                    point[0] = y + (*v - y) * ((step.end - start) / h);
                }
                slow.lte = (fine - *v).abs() / (1e-12 + 1e-6 * v.abs());
                Ok(())
            },
            |v, retry| {
                *v = replay(retry)?;
                Ok(())
            },
        )?;
        // Require an exactly balanced ledger even if the controller's
        // relative tolerance would permit a last-bit residual.
        if report.compound && report.imbalance != 0. {
            replay(h)?;
        }
        if let Some(full) = fallback {
            stats.wakes += usize::from(report.rejected.is_some() || report.compound);
            *trial = full;
            return Ok(());
        }
        let mut previous = initial;
        for step in steps.iter_mut() {
            step.first = previous;
            let dense = |t| y + (end - y) * ((t - start) / h);
            step.stage[self.output.0] = dense(step.time_at(step.middle));
            Arc::make_mut(&mut step.last)[self.output.0] = dense(step.end);
            previous = step.last.clone();
        }
        trial.last.x = previous;
        stats.transferred += report.transferred;
        stats.imbalance += report.imbalance;
        stats.reflux_steps += 1;
        Ok(())
    }
}
