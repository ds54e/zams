//! Mutable solver and model storage for independent branch workers.
use super::*;
use crate::fingerprint::Digest;
use crate::integrate::BypassSnapshot;
use std::path::{Path, PathBuf};
use zams_osdi::OsdiLibrary;

#[path = "../../zams-cli/src/compile/sha256.rs"]
mod sha256;

impl Workspace {
    // Same assembly, possibly different source values or validated native
    // settings. Copy the frozen coordinates and slot maps, never a live
    // stamp, rank certificate, device evaluation, factor or solver history.
    fn fork_bindings(&self, newton_scratch: NewtonScratch) -> Self {
        let pattern = |src: &Matrix| {
            let mut m = src.clone();
            for entry in m.entries_mut() {
                entry.1 = 0.;
            }
            m
        };
        let projection = |p: &Projection| Projection {
            matrix: pattern(&p.matrix),
            base: p.base.clone(),
            moves: p.moves.clone(),
            turns: p.turns.clone(),
            differential: p.differential.clone(),
            summed: p.summed.clone(),
            terminals: p.terminals.clone(),
            clamped_winding: p.clamped_winding,
            perfect_couplings: p.perfect_couplings.clone(),
        };
        // reload_dynamic may have replaced G with a previous step's drive.
        let rc = &self.rc;
        let mut gc = rc.gc.clone();
        for &i in &rc.dynamic {
            gc[i].0 = rc.base[rc.slots[i]];
        }
        Self {
            matrix: pattern(&self.matrix),
            projection: projection(&self.projection),
            floating: self.floating.as_ref().map(projection),
            rc: RcStamp {
                base: rc.base.clone(),
                slots: rc.slots.clone(),
                gc,
                static_count: rc.static_count,
                dynamic: rc.dynamic.clone(),
                restore: rc.restore.clone(),
            },
            empty_transient_row: self.empty_transient_row,
            tap_upstream: self.tap_upstream.clone(),
            wave_slots: self.wave_slots.clone(),
            line_local: self.line_local.clone(),
            line_dc: self.line_dc.clone(),
            linear_rows: self.linear_rows.clone(),
            linear_terms: self.linear_terms.clone(),
            voltage_slots: self.voltage_slots.clone(),
            diodes: self
                .diodes
                .iter()
                .map(|d| Slots {
                    index: d.index,
                    sign: d.sign,
                })
                .collect(),
            prepared: self
                .prepared
                .iter()
                .map(|d| PreparedDevice {
                    flags: Default::default(),
                    local: Vec::with_capacity(d.rows.len()),
                    out: LocalStamp::with_capacity(d.rows.len()),
                    jf: d.jf.clone(),
                    rows: d.rows.clone(),
                    floating_rows: d.floating_rows.clone(),
                    jq: d.jq.clone(),
                    jump_jq: d.jump_jq.clone(),
                    jump_rows: d.jump_rows.clone(),
                })
                .collect(),
            workers: self.workers,
            fast_solve: self.fast_solve,
            persist_probes: self.fast_solve,
            other_nonlinear: self.other_nonlinear,
            frozen_linear: vec![(0, 0.); self.frozen_linear.len()],
            rhs: vec![0.; self.matrix.dim()],
            injection_tails: InjectionTails(vec![0.; self.injection_tails.0.len()]),
            switches: Vec::new(),
            drivers: Vec::new(),
            shorts: Vec::new(),
            norton_stamps: Vec::new(),
            native: None,
            dc_leaves: Vec::new(),
            dc_contacts: Vec::new(),
            newton_scratch,
            hb_stability: None,
            hb_adjoint: None,
            direct_csc: false,
            condensed_probes: false,
            restored_probes: false,
            interior_newton: false,
            interior_full_newton: false,
            #[cfg(test)]
            certificates: Default::default(),
            compare_entry_columns: false,
            stage_tangent: None,
            tral_active: false,
            chord_anchors: None,
            condense: None,
            reduced: None,
            lanczos_setup: LanczosSetup::Fresh,
            reduced_ineligible: None,
            reduced_failures: 0,
            mx_lanczos_disabled: false,
            reduced_shape: None,
            reduced_profile: None,
            reduced_recovery: Default::default(),
            reduced_native_passes: 0,
            reduced_trial: None,
            reduced_entry_image: None,
            limiter_rollback: Default::default(),
            chord_base: None,
            probe_cache: None,
            jacobian_cache: None,
            jacobian_corrected: false,
            used_probe_jacobian: false,
            used_probe_residual: false,
            jacobian_displaced: false,
            delta_plan: None,
            fused: None,
            timing: Default::default(),
            native_error: None,
            dc_reduced: false,
            stamped_coefficient: None,
            mode: EvalMode::SAMPLE,
            limited: false,
            dc_stats: Default::default(),
            dc_scratch: None,
            floating_groups: Vec::new(),
            sparse: Default::default(),
            lu_calls: (0, 0),
            other_factorizations: 0,
            #[cfg(test)]
            full_newton: false,
            #[cfg(test)]
            chords: Default::default(),
            constant_devices: None,
        }
    }
}

impl Circuit {
    /// Share immutable topology and allocate private Newton, LU and OSDI storage.
    /// The resulting circuit can initialize a simulator or resume a portable checkpoint.
    pub fn worker_clone(&self) -> Result<Self> {
        self.worker_clone_with_recipe(&[])
    }

    /// Build private native arenas with numeric instance parameter overrides.
    /// Each tuple contains an OSDI assembly index, parameter name and absolute
    /// value. Overrides are applied in order, as the final settings on the card.
    /// Subsequent clones, including DC recovery lanes, replay the edited cards.
    pub fn worker_clone_with_recipe(&self, overrides: &[(usize, &str, f64)]) -> Result<Self> {
        let mut worker = self.worker_without_probes(overrides)?;
        // Reading a convergence trace drains it. Each independent worker
        // must collect its own attempts, including on an unedited fork.
        worker.doctor = self.doctor.as_ref().map(|_| Default::default());
        if overrides.is_empty() && self.affine_probe_limits(self.condense).is_some() {
            let replay = worker.replay_probe_biases(0., self.condense, &self.probe_biases())?;
            worker.install_probe_replay(self.condense, replay);
        }
        Ok(worker)
    }

    // Disk capture may target an earlier mark than the live worker.
    pub(crate) fn worker_without_probes(&self, overrides: &[(usize, &str, f64)]) -> Result<Self> {
        self.fork_workspace(overrides, !overrides.is_empty())
    }

    // A cold analysis on a simulator snapshot needs its declared inputs,
    // never the last accepted native bytes, delay histories or driven ramps.
    pub(super) fn analysis_start(&self) -> Result<Self> {
        let mut start = self.clone();
        start.restore_inputs()?;
        let arenas = Self::worker_arenas(&mut start.core, false)?;
        start.bind_worker(arenas, Some(&self.core));
        Ok(start)
    }

    pub(super) fn restore_inputs(&mut self) -> Result<()> {
        self.finish_input_edit();
        if let Some(inputs) = self.run_inputs.take() {
            if !Arc::ptr_eq(&inputs.switches, &self.switches) {
                for (switch, initial) in Arc::make_mut(&mut self.switches)
                    .iter_mut()
                    .zip(inputs.switches.iter())
                {
                    switch.on = initial.on;
                }
            }
            self.drivers.clone_from(&inputs.drivers);
            self.transitions.clone_from(&inputs.transitions);
            self.norton_drives.clone_from(&inputs.norton_drives);
        }
        self.rail_rows = None;
        self.active_clamps = None;
        self.source_limit = SourceLimit::Normal;
        self.trapped_flux.clear();
        self.floating_jump = None;
        self.meyer_seed = None;
        self.tral = None;
        self.hb_transient_control = None;
        if !self.line_history.is_empty() {
            if let Some(history) = Arc::get_mut(&mut self.line_history) {
                history.fill_with(Default::default);
            } else {
                self.line_history = (0..self.line_history.len())
                    .map(|_| LineHistory::default())
                    .collect();
            }
        }
        self.reset_channels(false, false)
    }

    pub(crate) fn start_transient(&self, uic: bool) -> Result<Self> {
        let mut start = self.analysis_start()?;
        if uic {
            // Evaluate each integrated KVL row on the declared currents. The
            // assembled row includes orientation, scaling and mutual terms.
            for (&row, gauge) in &start.core.flux_loops {
                let mut flux: f64 = start
                    .core
                    .g
                    .row(row.0)
                    .iter()
                    .map(|&(col, g)| g * start.core.init[col])
                    .sum();
                if let Some(law) = &gauge.nonlinear {
                    flux += law.value(&start.core.init);
                }
                if flux != 0. {
                    start.trapped_flux.push((row, flux));
                }
            }
        }
        start.run_inputs = Some(Arc::new(RunInputs {
            editing: None,
            switches: start.switches.clone(),
            drivers: start.drivers.clone(),
            transitions: start.transitions.clone(),
            norton_drives: start.norton_drives.clone(),
        }));
        Ok(start)
    }

    /// Retire the entire numerical generation, including native instance
    /// storage and solver history. Other clones and their snapshots stay live.
    /// Use [Self::apply_parameters] for changes to elaborated device laws.
    pub fn invalidate_caches(&mut self) -> Result<()> {
        *self = self.fork_workspace(&[], true)?;
        Ok(())
    }

    fn fork_workspace(&self, overrides: &[(usize, &str, f64)], cold: bool) -> Result<Self> {
        for &(index, _, value) in overrides {
            if index >= self.core.recipes.len() {
                return Err(error(format!("unknown OSDI instance {index}")));
            }
            if !value.is_finite() {
                return Err(error(format!(
                    "non-finite OSDI parameter at instance {index}"
                )));
            }
        }
        let mut worker = self.clone();
        if cold {
            worker.restore_inputs()?;
            // A simulator already supplied its time-zero controls. Only
            // standalone DC settling can otherwise leave hysteresis behind.
            if self.run_inputs.is_none() && worker.switches.iter().any(|s| s.control.is_some()) {
                for (s, &on) in Arc::make_mut(&mut worker.switches)
                    .iter_mut()
                    .zip(&self.core.switch_initial_on)
                {
                    if s.control.is_some() {
                        s.on = on;
                    }
                }
            }
            worker.dcop_cache = None;
            Arc::make_mut(&mut worker.core).retire_plans();
        }
        let core = &mut worker.core;
        if !overrides.is_empty() {
            let recipes = Arc::make_mut(&mut Arc::make_mut(core).recipes);
            for &(index, name, value) in overrides {
                let (recipe, _) = &mut recipes[index];
                recipe
                    .instance
                    .retain(|(key, _)| !key.eq_ignore_ascii_case(name));
                recipe.instance.push((name.into(), value));
                recipe.common_mode = None;
            }
        }

        let arenas = Self::worker_arenas(core, !overrides.is_empty())?;
        worker.bind_worker(
            arenas,
            (!cold || !overrides.is_empty()).then_some(&self.core),
        );
        Ok(worker)
    }

    pub(super) fn bind_workspace(&mut self, arenas: Vec<zams_osdi::OsdiArena>) {
        // A restamp can change every G and C even with identical coordinates.
        self.bind_worker(arenas, None);
    }

    fn bind_worker(&mut self, arenas: Vec<zams_osdi::OsdiArena>, source: Option<&Core>) {
        let pool = (!arenas.is_empty()).then(|| {
            Arc::new(std::sync::Mutex::new(osdi::Arenas::configured(
                arenas,
                self.adapter_mode,
            )))
        });
        // Switch and driver terminals can be edited through mutable accessors.
        // Keep contact binding and merged rows on the full assembly path.
        let mut workspace = if let Some(source) = source.filter(|c| {
            self.drivers.is_empty()
                && self.switches.is_empty()
                && c.shorts.is_empty()
                && c.norton_ports.is_empty()
                && (!c.traits.nonlinear() || c.plans.dc_blocks.get().is_some())
        }) {
            // Native layouts have passed matches(). DC blocks depend only on
            // the flow pattern, including when a recipe retired numeric plans.
            if let Some(blocks) = source.plans.dc_blocks.get() {
                self.core.plans.dc_blocks.get_or_init(|| blocks.clone());
            }
            let scratch = NewtonScratch::new(&self.core);
            let mut w = self.workspace.lock().unwrap().fork_bindings(scratch);
            (w.dc_leaves, w.dc_contacts) = dc::Leaf::find(&self.core, &w.matrix);
            w.native = pool.map(|pool| WorkspaceNative {
                inner: Native::new(&self.core, &w.matrix, &w.projection, pool),
                residency: None,
                resident: Default::default(),
                restored: Default::default(),
            });
            w
        } else {
            let (workers, fast_solve) = {
                let parent = self.workspace.lock().unwrap();
                (parent.workers, parent.fast_solve)
            };
            let mut w = Workspace::new(&self.core, &self.switches, &self.drivers, pool, fast_solve);
            w.workers = workers;
            w
        };
        if let Some(native) = &mut workspace.native {
            native.set_workers(workspace.workers);
        }
        self.workspace = Arc::new(std::sync::Mutex::new(workspace));
        self.transaction = Default::default();
        self.topology = Arc::new(());
    }

    fn worker_arenas(core: &mut Arc<Core>, edited: bool) -> Result<Vec<zams_osdi::OsdiArena>> {
        if core.recipes.is_empty() {
            return Ok(Vec::new());
        }
        let mut arenas = Vec::with_capacity(core.recipes.len());
        let mut changed = false;
        let templates = core
            .recipes
            .iter()
            .map(|(r, _)| r.configured.as_ref().expect("configured circuit recipe"));
        let builders =
            zams_osdi::InstanceTemplate::builders(templates).map_err(osdi::native_error)?;
        for (index, builder) in builders.enumerate() {
            let (recipe, report) = &core.recipes[index];
            let layout = &core.layouts[index];
            let arena = recipe.setup(builder)?;
            changed |= arena.purity_report() != report;
            if !layout.matches(&arena) {
                return Err(error(format!(
                    "worker OSDI setup changed node or Jacobian layout at instance {index}"
                )));
            }
            arenas.push(arena);
        }
        if changed {
            let core = Arc::make_mut(core);
            for ((_, report), arena) in Arc::make_mut(&mut core.recipes)
                .iter_mut()
                .zip(arenas.iter())
            {
                report.clone_from(arena.purity_report());
            }
            core.stateful = arenas.iter().any(osdi::needs_snapshot);
            core.disk_limiters = Core::disk_limiters(&arenas);
            core.pure_osdi_transient = osdi::pure_osdi_transient(&arenas, core.stateful);
            core.replayable_limiters = circuit_probe::replayable_limiters(&arenas);
            core.dc_prediction =
                core.prediction_topology && osdi::predictable_models(&core.recipes);
            core.retire_plans();
        }
        if edited && !core.heat_capacity.is_empty() {
            Arc::make_mut(core).heat_capacity =
                osdi::heat_capacities(&mut arenas, &core.init, &core.die)?;
        }
        Ok(arenas)
    }

    pub(super) fn fresh_workspace(&self) -> Arc<std::sync::Mutex<Workspace>> {
        let (pool, fast_solve) = {
            let parent = self.workspace.lock().unwrap();
            (
                parent.native.as_ref().map(|n| n.pool.clone()),
                parent.fast_solve,
            )
        };
        Arc::new(std::sync::Mutex::new(Workspace::new(
            &self.core,
            &self.switches,
            &self.drivers,
            pool,
            fast_solve,
        )))
    }

    pub(crate) fn snapshot_replay(
        &self,
        promoted: [bool; 2],
        reduced_fallbacks: ReducedFallbacks,
        reduced_newton: bool,
        condense: bool,
    ) -> Self {
        // A speculative solve can promote a small nonlinear system even if
        // both paths currently use dense LU. Keep that decision local while
        // retaining the original topology and native arena for rollback.
        if (self.core.g.dim() <= DENSE_MAX && self.traits().nonlinear())
            || promoted != self.workspace.lock().unwrap().sparse.dense_promoted
            // Every reduced stage updates the fallback streak. Equal streaks at
            // the branch point do not stay equal, so sharing would let a replay
            // latch or unlatch the live trajectory.
            || reduced_newton
            || reduced_fallbacks != self.reduced_fallbacks()
            // Installing an earlier mark must leave live probe anchors intact.
            || self.affine_probe_limits(condense).is_some()
        {
            let replay = Self {
                workspace: self.fresh_workspace(),
                ..self.clone()
            };
            replay.set_osdi_workers(self.workspace.lock().unwrap().workers);
            replay
        } else {
            self.clone()
        }
    }

    pub(crate) fn replay_circuit(&self) -> Result<Self> {
        if self.stateful() {
            // Stateful OSDI snapshots are bound to their originating arena.
            Ok(Self {
                workspace: self.fresh_workspace(),
                ..self.clone()
            })
        } else {
            self.worker_clone()
        }
    }

    pub(crate) fn snapshot_bypass(&self) -> Option<Arc<BypassSnapshot>> {
        let w = self.workspace.lock().unwrap();
        // Dereferencing WorkspaceNative would revoke live endpoint residency.
        w.native.as_ref()?.inner.snapshot_bypass()
    }

    pub(crate) fn restore_bypass(&self, saved: Option<&BypassSnapshot>) {
        if let Some(native) = &mut self.workspace.lock().unwrap().native {
            native.restore_bypass(saved);
        }
    }

    pub(crate) fn reset_replay_caches(&self) {
        self.reset_trial_caches(false);
    }

    pub(crate) fn reset_trial_caches(&self, preserve_untouched: bool) {
        // A different probe's pivot history must not choose the arithmetic
        // for this replay. Keep the workspace's assembly buffers allocated.
        let mut w = self.workspace.lock().unwrap();
        // A failed trial or a restored snapshot can change G, kC and the
        // matching. Keep the compact schedule for the frozen normal matrix,
        // but force a complete numeric load before it can solve again.
        w.stage_tangent = None;
        let failures = w.reduced_failures;
        w.reset_reduced();
        if preserve_untouched {
            // A rejected step continues the same trajectory. Restored
            // snapshots install their own streak instead.
            w.set_reduced_failures(failures);
        }
        w.reduced_trial = None;
        w.invalidate_probes();
        w.sparse.invalidate_direct_solve();
        if let Some(state) = &mut w.condense {
            state.reset();
        }
        w.constant_devices = None;
        if preserve_untouched && self.is_purely_linear_for_lu_reuse() {
            w.sparse.reset_failed_linear_trial();
        } else {
            w.sparse.reset_replay_caches();
            w.sparse.drop_linear_factors();
        }
        if let Some(native) = &mut w.native {
            native.discard_trial();
            native.pool.lock().unwrap().reset_bypass();
        }
    }

    pub(crate) fn fast_solve(&self) -> bool {
        self.workspace.lock().unwrap().fast_solve
    }

    pub(crate) fn checkpoint_osdi_bypass(&self) -> bool {
        // The recipe setting is independent of TRAL and delay history.
        self.osdi_bypass_config().is_some()
    }

    /// Capture only promotion flags. Another workspace may be using the
    /// shared arena's Taylor references between Newton evaluations.
    pub(crate) fn dense_promoted(&self) -> [bool; 2] {
        self.workspace.lock().unwrap().sparse.dense_promoted
    }

    pub(crate) fn set_dense_promoted(&self, flags: [bool; 2]) {
        let mut w = self.workspace.lock().unwrap();
        w.sparse.set_dense_promoted(flags);
        if flags[0] {
            w.drop_condense();
        }
        w.sparse.drop_promoted_patterns();
    }

    pub(crate) fn reduced_fallbacks(&self) -> ReducedFallbacks {
        let w = self.workspace.lock().unwrap();
        ReducedFallbacks {
            failures: w.reduced_failures,
            mx_lanczos_disabled: w.mx_lanczos_disabled,
        }
    }

    pub(crate) fn set_reduced_fallbacks(&self, saved: ReducedFallbacks) {
        let mut w = self.workspace.lock().unwrap();
        if w.mx_lanczos_disabled != saved.mx_lanczos_disabled {
            w.drop_reduced();
            w.mx_lanczos_disabled = saved.mx_lanczos_disabled;
        }
        w.set_reduced_failures(saved.failures);
    }

    /// Only the consecutive failure count rolls back on a step cutback.
    pub(crate) fn reduced_failures(&self) -> u8 {
        self.workspace.lock().unwrap().reduced_failures
    }

    pub(crate) fn set_reduced_failures(&self, failures: u8) {
        self.workspace
            .lock()
            .unwrap()
            .set_reduced_failures(failures);
    }

    pub(crate) fn prepare_branch(&self, osdi_workers: usize) {
        let mut w = self.workspace.lock().unwrap();
        w.stage_tangent = None;
        w.reset_reduced();
        w.reduced_trial = None;
        w.reduced_native_passes = 0;
        w.reduced_profile = None;
        w.reduced_recovery = Default::default();
        w.workers = osdi_workers.max(1);
        if let Some(native) = &mut w.native {
            native.discard_trial();
            native.set_workers(osdi_workers);
        }
    }

    pub(crate) fn check_disk_native(&self) -> Result<()> {
        self.core.check_disk_native()
    }

    // Replay the last unlimited stamp locally to recover the Newton limiter
    // inputs, since snapshot ownership cannot cross arenas.
    pub(crate) fn replay_limiters(
        &self,
        time: f64,
        x: &[f64],
        tral: Option<&TralImage>,
        expected: impl Iterator<Item = f64>,
        adapter: Option<&mut BypassSnapshot>,
    ) -> Result<crate::integrate::NativeImage> {
        self.check_disk_native()?;
        if x.len() != self.core.init.len() || !time.is_finite() || x.iter().any(|v| !v.is_finite())
        {
            return Err(crate::disk_io::invalid());
        }
        let _guard = self.transaction.lock().unwrap();
        let workspace = self.workspace.lock().unwrap();
        let native = workspace
            .native
            .as_ref()
            .ok_or_else(|| error("missing native limiter model"))?;
        let mut arenas = native.pool.lock().unwrap();
        let before = arenas.native_snapshot();
        // Avoid touching the live solver's trial buffers and evaluation counters.
        let result = (|| {
            // A displaced SAMPLE can advance a dormant limiter without
            // replacing its affine anchor. A Taylor lane keeps its native
            // Newton input. Both overrides belong to the accepted image.
            let affine = tral.filter(|_| self.tral.is_some_and(|cfg| !cfg.certify));
            let mut biases = affine
                .map_or(&[][..], |s| &s.limiter_biases[..])
                .iter()
                .peekable();
            let flags = zams_osdi::abi::ANALYSIS_TRAN;
            let gmin = self.core.gmin;
            let mut local = Vec::new();
            let mut banks = adapter
                .into_iter()
                .flat_map(|bank| bank.devices.iter_mut())
                .peekable();
            let mut expected = expected;
            let mut states = Vec::new();
            'replay: for &(i, _) in before.iter() {
                let latent = affine
                    .and_then(|image| image.anchors[i].as_ref().filter(|a| a.step < image.step));
                let strict = tral.is_none() && arenas.strict_lane(i);
                let arena = &mut arenas.devices[i];
                states.clear();
                states.extend(expected.by_ref().take(arena.num_states()));
                if states.len() != arena.num_states() || states.iter().any(|v| !v.is_finite()) {
                    return Err(crate::disk_io::invalid());
                }
                let bias = biases.next_if(|(lane, _)| *lane == i);
                // A Taylor hit retains the reference threshold. Re-evaluation
                // at the accepted bias would replace that limiter history.
                if let Some((_, bank)) = banks.next_if(|(lane, _)| *lane == i) {
                    arena
                        .import_mx_limiters(bank, &states)
                        .map_err(osdi::native_error)?;
                    continue;
                }
                if let Some((_, bias)) = bias {
                    arena.eval_dae_with_gmin(bias, time, flags, gmin, false)
                } else if let Some(anchor) = latent {
                    local.clear();
                    local.extend(anchor.rows.iter().map(|row| row[0]));
                    if local.iter().any(|v| !v.is_finite()) {
                        return Err(crate::disk_io::invalid());
                    }
                    arena.eval_dae_with_gmin(&local, time, flags, gmin, false)
                } else {
                    let rows = self.core.layouts[i].rows();
                    arena.eval_dae_mapped(x, rows, time, flags, gmin, false)
                }
                .map_err(osdi::native_error)?;
                let matches = |a: &zams_osdi::OsdiArena| {
                    a.state_slice()
                        .iter()
                        .zip(&states)
                        .all(|(a, b)| a.to_bits() == b.to_bits())
                };
                if matches(arena) {
                    continue;
                }
                if strict {
                    // Without TRAL the adapter's saved source-referenced
                    // voltages are the only record of the native Taylor bias.
                    let rows = self.core.layouts[i].rows();
                    local.clear();
                    local.extend(rows.iter().map(|&r| x[r]));
                    for sign in [1., -1.] {
                        if let Some(mut bias) = taylor_limiter_bias(arena, &local, &states, sign) {
                            arena
                                .eval_dae_with_gmin(&bias[..local.len()], time, flags, gmin, false)
                                .map_err(osdi::native_error)?;
                            if matches(arena) {
                                continue 'replay;
                            }
                            // A Taylor hit can retain a Newton stamp. On a
                            // collapsed pin its intrinsic Vds or Vgs can
                            // round differently from the external voltage.
                            // Replay limiting with the saved raw inputs and
                            // still require every state bit to match.
                            let nodes = &arena.scatter().node_mapping;
                            if nodes[0] != nodes[4] && nodes[1] != nodes[6] {
                                continue;
                            }
                            let source = bias.get(nodes[5] as usize).copied().unwrap_or(0.);
                            for (pin, state) in [(0, 10), (1, 7)] {
                                if let Some(dst) = bias.get_mut(nodes[pin] as usize) {
                                    *dst = source + sign * states[state];
                                }
                            }
                            arena
                                .eval_dae_with_gmin(
                                    &bias[..local.len()],
                                    time,
                                    flags | zams_osdi::abi::ENABLE_LIM,
                                    gmin,
                                    false,
                                )
                                .map_err(osdi::native_error)?;
                            if matches(arena) {
                                continue 'replay;
                            }
                        }
                    }
                }
                return Err(error("native limiter checkpoint did not replay exactly"));
            }
            if banks.next().is_some() || biases.next().is_some() || expected.next().is_some() {
                return Err(crate::disk_io::invalid());
            }
            Ok(arenas.native_snapshot())
        })();
        // Invalidate cached stamps on either outcome and undo a failed replay.
        arenas.restore(result.as_deref().unwrap_or(&before))?;
        result
    }

    pub(crate) fn checkpoint_key(&self, launch_events: bool) -> Result<(Digest, Digest)> {
        let core = self
            .core
            .plans
            .checkpoint_key
            .get_or_init(|| self.core.fingerprint(OsdiLibrary::file_hash))
            .clone()?;
        Ok(self.checkpoint_key_from(core, launch_events))
    }

    // The cached core always uses the current library identity, even after
    // restoring a v0.5.2 disk image. Hash each distinct binary at most once.
    pub(crate) fn legacy_osdi_fingerprint(&self) -> Option<(u64, u64)> {
        if self.core.recipes.is_empty() {
            return None;
        }
        let mut hashes = BTreeMap::new();
        for (recipe, _) in self.core.recipes.iter() {
            hashes.insert(recipe.library.sha256()?, None);
        }
        let mut missing = hashes.len();
        let mut paths = loaded_library_paths();
        // OSDI libraries can also be ordinary .so or .dll files.
        let priority = |p: &Path| {
            p.extension()
                .is_none_or(|ext| !ext.eq_ignore_ascii_case("osdi"))
        };
        paths.sort_unstable_by(|a, b| priority(a).cmp(&priority(b)).then_with(|| a.cmp(b)));
        paths.dedup();
        for (digest, fnv) in paths.iter().filter_map(|path| library_hashes(path)) {
            if let Some(slot @ None) = hashes.get_mut(digest.as_str()) {
                *slot = Some(fnv);
                missing -= 1;
                if missing == 0 {
                    return self.osdi_fingerprint(|lib| hashes[lib.sha256()?]);
                }
            }
        }
        None
    }

    pub(crate) fn osdi_fingerprint(
        &self,
        file_hash: impl Fn(&OsdiLibrary) -> Option<u64>,
    ) -> Option<(u64, u64)> {
        self.core.fingerprint(file_hash).ok()
    }

    pub(crate) fn checkpoint_key_from(
        &self,
        (layout, params): (u64, u64),
        launch_events: bool,
    ) -> (Digest, Digest) {
        let mut layout = Digest(layout);
        let mut params = Digest(params);
        if !self.trapped_flux.is_empty() {
            params.bytes(b"UIC trapped flux");
            for &(row, flux) in &self.trapped_flux {
                params.words(&[row.0 as u64, flux.to_bits()]);
            }
        }
        if !self.channels.is_empty() {
            layout.bytes(b"passive channels");
            layout.word(self.channels.len() as u64);
            for channel in self.channels.iter() {
                channel.fingerprint(&mut layout, &mut params, launch_events);
            }
        }
        for (index, s) in self.switches.iter().enumerate() {
            layout.nodes(&[s.p, s.n]);
            layout.word(s.control.is_some() as u64);
            if let Some((a, b)) = s.control {
                layout.nodes(&[a, b]);
                // Hash the declaration, since settling can overwrite s.on before
                // the first checkpoint. Preserve the original current-control
                // encoding and the default non-hysteretic voltage switch key.
                let initial = self.core.switch_initial_on[index];
                let current = [a, b]
                    .iter()
                    .any(|&node| node != GROUND && self.source_branch(node.0));
                if current || s.hysteresis > 0. || initial {
                    params.bytes(if current {
                        b"current switch initial state"
                    } else {
                        b"voltage switch initial state"
                    });
                    params.words(&[index as u64, initial as u64]);
                }
            }
            params.numbers(&[s.ron, s.roff, s.threshold, s.hysteresis]);
        }
        layout.word(self.switches.len() as u64);
        for d in self.drivers.iter() {
            layout.nodes(&[d.vdd, d.pad, d.vss]);
            layout.words(&[d.coupling as u64, d.partition.into(), d.domain.into()]);
            params.numbers(&[d.resistance, d.rz, d.transition, d.supply_tol]);
            if d.trise.is_some() || d.tfall.is_some() {
                params.bytes(b"driver edge times");
                params.words(&[
                    d.trise.map_or(u64::MAX, f64::to_bits),
                    d.tfall.map_or(u64::MAX, f64::to_bits),
                ]);
            }
        }
        layout.word(self.drivers.len() as u64);
        for t in self.transitions.iter() {
            layout.nodes(&[t.branch]);
            t.hash_params(&mut params);
        }
        layout.word(self.transitions.len() as u64);
        (layout, params)
    }
}

// Only the verified 12-state Berkeley adapter has this limiter layout.
// Match limiter_delta's descending assignment order for collapsed pins.
// A grounded pin fixes the intrinsic source voltage. Otherwise the origin
// is arbitrary, so use zero to preserve the saved differences exactly.
fn taylor_limiter_bias(
    arena: &zams_osdi::OsdiArena,
    endpoint: &[f64],
    states: &[f64],
    sign: f64,
) -> Option<[f64; 11]> {
    const PINS: [(usize, usize); 9] = [
        (10, 0),
        (9, 2),
        (8, 7),
        (7, 1),
        (6, 9),
        (4, 10),
        (3, 4),
        (2, 6),
        (1, 8),
    ];
    let nodes = &arena.scatter().node_mapping;
    let source = nodes[5] as usize;
    let pin = |p: usize| endpoint.get(nodes[p] as usize).copied().unwrap_or(0.);
    let origin = if source < endpoint.len() {
        PINS.iter()
            .rev()
            .find(|&&(_, p)| nodes[p] == zams_osdi::abi::GROUND)
            .map_or(0., |&(j, _)| -sign * states[j])
    } else {
        0.
    };
    let mut bias = [0.; 11];
    bias[..endpoint.len()].copy_from_slice(endpoint);
    for (j, p) in PINS {
        let v = sign * states[j];
        if (v - (pin(p) - pin(5))).abs() > 2. * osdi::AX_SAMPLE_RADIUS {
            return None;
        }
        if let Some(dst) = bias.get_mut(nodes[p] as usize) {
            *dst = origin + v;
        }
    }
    if let Some(dst) = bias.get_mut(source) {
        *dst = origin;
    }
    bias.iter().all(|v| v.is_finite()).then_some(bias)
}

impl Core {
    // Rollback still needs snapshots even when only Newton limiters
    // carry state. Every arena in the bank must opt into value replay.
    pub(super) fn disk_limiters(arenas: &[zams_osdi::OsdiArena]) -> bool {
        arenas.iter().all(|arena| {
            let report = arena.purity_report();
            arena.stateless_instance() && report.periodic_memoryless() && report.limiter_replays
        })
    }

    fn check_disk_native(&self) -> Result<()> {
        if self.stateful && !self.disk_limiters {
            return Err(error("native model requires an arena-local state snapshot"));
        }
        Ok(())
    }

    fn fingerprint(&self, file_hash: impl Fn(&OsdiLibrary) -> Option<u64>) -> Result<(u64, u64)> {
        self.check_disk_native()?;
        if self.smooth.len() != self.prescribed_rates.len() {
            return Err(error("smooth current callback has no portable identity"));
        }
        let mut layout = Digest::new();
        let mut params = Digest::new();
        layout.words(&[self.init.len() as u64, self.physical_unknowns as u64]);
        if !self.prescribed_rates.is_empty() {
            layout.bytes(b"prescribed derivatives");
            layout.word(self.prescribed_rates.len() as u64);
            for (current, rate) in self.smooth.iter().zip(&self.prescribed_rates) {
                layout.nodes(&[current.0, current.1]);
                match rate {
                    PrescribedRate::Voltage { p, n, order } => {
                        layout.word(*order as u64);
                        layout.nodes(&[*p, *n]);
                    }
                    PrescribedRate::Expression { device, ports } => {
                        // Only the owning device can identify the expression.
                        // Its full law fingerprint is required below.
                        if !self.devices.get(*device).is_some_and(|d| {
                            d.0.behavioral_source().is_some()
                                && d.0.nodes().iter().skip(2).any(|&n| n == current.1)
                        }) {
                            return Err(error("prescribed expression has no portable identity"));
                        }
                        layout.word(0);
                        layout.word(*device as u64);
                        layout.word(ports.len() as u64);
                        for &(p, n) in ports {
                            layout.nodes(&[p, n]);
                        }
                    }
                }
            }
        }
        {
            layout.word(self.names.iter().len() as u64);
            for (name, node) in self.names.iter() {
                layout.bytes(name.as_bytes());
                layout.nodes(&[*node]);
            }
        }
        {
            layout.word(self.branches.len() as u64);
            for (name, node) in &self.branches {
                layout.bytes(name.as_bytes());
                layout.nodes(&[*node]);
            }
        }
        if !self.switch_branches.is_empty() {
            layout.bytes(b"branch switches");
            layout.word(self.switch_branches.len() as u64);
            for (&index, &row) in &self.switch_branches {
                layout.word(index as u64);
                layout.nodes(&[row]);
            }
        }
        layout.nodes(&self.ic_nodes);
        layout.word(self.current_rows.len() as u64);
        for &current in &self.current_rows {
            layout.word(current as u64);
        }
        for pairs in [&self.caps, &self.shorts] {
            layout.word(pairs.len() as u64);
            for &(a, b) in pairs {
                layout.nodes(&[a, b]);
            }
        }
        for m in [&self.g, &self.q.lin, &self.q.pat] {
            for i in 0..m.dim() {
                layout.word(m.row(i).len() as u64);
                for &(j, v) in m.row(i) {
                    layout.word(j as u64);
                    params.word(v.to_bits());
                }
            }
        }
        // The ringing discriminator also depends on the individual passive
        // elements (two different decompositions can give the same MNA stamps).
        params.word(self.passive_rlc as u64);
        if !self.tlines.is_empty() {
            layout.bytes(b"Branin lines");
            layout.word(self.tlines.len() as u64);
            for line in &self.tlines {
                let s = line.spec;
                layout.nodes(&[s.p1, s.n1, s.p2, s.n2]);
                layout.nodes(&line.currents);
                params.numbers(&[s.z0, s.td]);
            }
        }
        if !self.delay_taps.is_empty() {
            layout.bytes(b"Delay taps");
            layout.word(self.delay_taps.len() as u64);
            for tap in &self.delay_taps {
                layout.nodes(&[tap.a, tap.y]);
                params.numbers(&[tap.td]);
            }
        }
        if !self.rf_ports.is_empty() {
            layout.bytes(b"RF ports");
            layout.word(self.rf_ports.len() as u64);
            for port in &self.rf_ports {
                layout.nodes(&[port.p, port.n]);
                params.word(port.z0.to_bits());
                params.word(port.noise_kelvin.to_bits());
            }
        }
        if !self.sens_devices.ports.is_empty() {
            layout.bytes(b"Series RF ports");
            layout.word(self.sens_devices.ports.len() as u64);
            for port in &self.sens_devices.ports {
                layout.nodes(&[port.row]);
                params.numbers(&[port.z0, port.kelvin]);
            }
        }
        if self.passive_rlc {
            for elements in [&self.resistors, &self.capacitors] {
                layout.word(elements.len() as u64);
                for &(p, n, value) in elements {
                    layout.nodes(&[p, n]);
                    params.word(value.to_bits());
                }
            }
            layout.word(self.inductors.len() as u64);
            for &(p, n, branch, value) in &self.inductors {
                layout.nodes(&[p, n, branch]);
                params.word(value.to_bits());
            }
        }
        params.numbers(&self.init);
        if !self.nodeset.is_empty() {
            params.bytes(b"DC nodeset");
            params.word(self.nodeset.len() as u64);
            for &(node, value) in &self.nodeset {
                params.words(&[node.0 as u64, value.to_bits()]);
            }
        }
        params.numbers(&self.q.atol);
        params.numbers(&self.tolerances);
        params.word(self.gmin.to_bits());
        layout.word(self.linear_branches.len() as u64);
        for &(a, b, c, d, v) in &self.linear_branches {
            layout.nodes(&[a, b, c, d]);
            params.word(v.to_bits());
        }
        layout.word(self.diodes.len() as u64);
        for d in &self.diodes {
            layout.nodes(&[d.p, d.n]);
            if d.level_one {
                params.bytes(b"level one reverse leakage");
            }
            if d.kf != 0. {
                params.numbers(&[d.kf, d.af]);
            }
            if let Some(b) = d.breakdown {
                params.numbers(&[d.isat, d.vt, b.bv, b.ibv]);
                if d.copies != 1. {
                    params.numbers(&[d.copies]);
                }
            } else {
                params.numbers(&[d.isat, d.vt]);
            }
        }
        layout.word(self.norton_ports.len() as u64);
        for port in &self.norton_ports {
            if let Some(cap) = port.fixed_cap {
                layout.bytes(b"EEnet capacitor");
                params.numbers(&[cap]);
            }
            if port.return_node != GROUND {
                layout.bytes(b"Norton return");
                layout.nodes(&[port.return_node]);
            }
            if port.ref_node == GROUND {
                layout.nodes(&[port.node]);
            } else {
                layout.nodes(&[port.node, port.ref_node]);
            }
            if !port.levels.is_empty() {
                params.bytes(b"Norton levels");
                params.numbers(&port.levels);
                params.word(port.direction as u64);
            }
            if let Some(slope) = port.slope {
                params.bytes(b"Norton slope");
                params.word(slope.to_bits());
            }
            params.numbers(&[port.g_pub, port.delta_abs, port.delta_rel]);
            if port.transition != 0. {
                params.bytes(b"Norton ramp");
                params.numbers(&[port.transition]);
            }
        }
        layout.word(self.sources.len() as u64);
        for (a, b, src) in &self.sources {
            layout.nodes(&[*a, *b]);
            match src {
                Source::Analytic(w) => w.fingerprint(&mut params),
                Source::Dc(v) => {
                    params.word(0);
                    params.word(v.to_bits());
                }
                Source::Pulse(p) => {
                    params.word(2);
                    params.numbers(&[p.lo, p.hi, p.delay, p.rise, p.fall, p.width, p.period]);
                }
                Source::Pwl(points) | Source::RepeatingPwl(crate::RepeatingPwl { points, .. }) => {
                    if let Source::RepeatingPwl(p) = src {
                        params.bytes(b"repeating PWL");
                        params.words(&[p.repeat as u64, p.period.to_bits()]);
                    }
                    params.words(&[1, points.len() as u64]);
                    for &(t, v) in points {
                        params.numbers(&[t, v]);
                    }
                }
            }
        }
        for (i, bias) in self.source_bias.iter().enumerate() {
            if let Some(v) = bias {
                params.bytes(b"source DC bias");
                params.words(&[i as u64, v.to_bits()]);
            }
        }
        layout.word(self.named_sources.len() as u64);
        for (name, src) in &self.named_sources {
            layout.bytes(name.as_bytes());
            layout.word(src.index as u64);
            params.numbers(&[src.ac.re, src.ac.im]);
            if src.multiplier != super::SourceMultiplier::ONE {
                params.bytes(b"source multiplier");
                params.numbers(&[src.multiplier.0]);
            }
        }
        layout.word(self.devices.len() as u64);
        for d in &self.devices {
            layout.nodes(d.0.nodes());
            params.word(
                d.0.checkpoint_fingerprint()
                    .ok_or_else(|| error("device law has no portable fingerprint"))?,
            );
        }
        layout.word(self.recipes.len() as u64);
        for ((recipe, report), native_layout) in self.recipes.iter().zip(self.layouts.iter()) {
            layout.bytes(recipe.model.as_bytes());
            layout.word(recipe.first.into());
            layout.word(recipe.terminals.len() as u64);
            for &t in recipe.terminals.iter() {
                layout.word(t.into());
            }
            native_layout.hash_layout(&mut layout);
            params.word(report.gauge_slots.len() as u64);
            for &i in &report.gauge_slots {
                params.word(i as u64);
            }
            params.word(
                file_hash(&recipe.library)
                    .ok_or_else(|| error("cannot fingerprint native library contents"))?,
            );
            params.numbers(&[recipe.temp_c, recipe.gmin]);
            hash_osdi_simparams(&mut params, recipe.sim_tolerances, recipe.entity_seed);
            params.word(recipe.tnom_c.map_or(u64::MAX, f64::to_bits));
            params.word(recipe.inputs.numeric.len() as u64);
            for (name, bits) in &recipe.inputs.numeric {
                params.bytes(name.as_bytes());
                params.word(*bits);
            }
            params.word(recipe.instance.len() as u64);
            for (name, v) in &recipe.instance {
                params.bytes(name.as_bytes());
                params.word(v.to_bits());
            }
            params.word(recipe.inputs.strings.len() as u64);
            for (k, v) in &recipe.inputs.strings {
                params.bytes(k.as_bytes());
                params.bytes(v.as_bytes());
            }
            if !recipe.instance_strings.is_empty() {
                params.bytes(b"OSDI instance strings");
                params.word(recipe.instance_strings.len() as u64);
                for (k, v) in &recipe.instance_strings {
                    params.bytes(k.as_bytes());
                    params.bytes(v.as_bytes());
                }
            }
        }
        Ok((layout.0, params.0))
    }
}

fn hash_osdi_simparams(params: &mut Digest, tolerances: [f64; 5], seed: u32) {
    // Preserve the v0.15.2 stream, including its optional Newton block.
    if tolerances[..3] != CircuitBuilder::DEFAULT_NEWTON_TOLERANCES {
        params.bytes(b"OSDI Newton tolerances");
        params.numbers(&tolerances[..3]);
    }
    if seed != 0 || tolerances[3..] != CircuitBuilder::DEFAULT_SIM_LIMITS {
        params.bytes(b"OSDI simparams");
        params.word(seed.into());
        params.numbers(&tolerances[3..]);
        params.numbers(&[zams_osdi::SIMULATOR_VERSION, 1.]);
    }
}

#[test]
fn default_osdi_simparams_preserve_checkpoint_stream() {
    let hash = |limits: [f64; 2], seed| {
        let mut params = Digest::new();
        hash_osdi_simparams(&mut params, [1e-4, 1e-12, 1e-6, limits[0], limits[1]], seed);
        params.0
    };
    let legacy = Digest::new().0;
    assert_eq!(hash([1e-28, 0.], 0), legacy);
    assert_ne!(hash([1e-28, 0.], 1), legacy);
    assert_ne!(hash([1e-28_f64.next_up(), 0.], 0), legacy);
    assert_ne!(hash([1e-28, 1.], 0), legacy);
}

// Bind the exact bytes folded into FNV to the resident image's full SHA-256.
// A path may have been replaced since load. Stream both in a single pass.
fn library_hashes(path: &Path) -> Option<(String, u64)> {
    use std::io::{BufReader, Read};
    struct Image {
        file: std::fs::File,
        fnv: u64,
    }
    impl Read for Image {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            let n = self.file.read(buf)?;
            self.fnv = crate::fnv1a(self.fnv, &buf[..n]);
            Ok(n)
        }
    }
    if !path.is_file() {
        return None;
    }
    let mut image = Image {
        file: std::fs::File::open(path).ok()?,
        fnv: crate::FNV_OFFSET,
    };
    let digest = sha256::digest(BufReader::new(&mut image)).ok()?;
    Some((digest, image.fnv))
}

// The recipe holds an OsdiLibrary with the full digest but no public path.
// Use the loader's recorded paths as candidates only, never as identities.
#[cfg(target_os = "linux")]
fn loaded_library_paths() -> Vec<PathBuf> {
    use std::os::unix::ffi::OsStrExt;
    let maps = std::fs::read("/proc/self/maps").unwrap_or_default();
    maps.split(|&b| b == b'\n')
        .filter_map(|line| {
            let perms = line.split(|&b| b == b' ').nth(1)?;
            if perms.get(2) != Some(&b'x') {
                return None;
            }
            let start = line.iter().position(|&b| b == b'/')?;
            Some(std::ffi::OsStr::from_bytes(&line[start..]).into())
        })
        .collect()
}

#[cfg(windows)]
fn loaded_library_paths() -> Vec<PathBuf> {
    use std::os::windows::ffi::OsStringExt;
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetCurrentProcess() -> isize;
        fn K32EnumProcessModules(
            process: isize,
            modules: *mut isize,
            size: u32,
            needed: *mut u32,
        ) -> i32;
        fn GetModuleFileNameW(module: isize, name: *mut u16, size: u32) -> u32;
    }
    let mut modules = vec![0isize; 128];
    loop {
        let mut needed = 0;
        let size = std::mem::size_of_val(&modules[..]) as u32;
        // SAFETY: The buffer holds size bytes and needed is a writable DWORD.
        if unsafe {
            K32EnumProcessModules(GetCurrentProcess(), modules.as_mut_ptr(), size, &mut needed)
        } == 0
        {
            return Vec::new();
        }
        modules.resize(needed as usize / size_of::<isize>(), 0);
        if needed <= size {
            break;
        }
    }
    let mut name = vec![0u16; 32768];
    modules
        .into_iter()
        .filter_map(|module| {
            // SAFETY: The module handle is passed back to Windows, and the
            // writable buffer size is measured in UTF-16 code units.
            let n = unsafe { GetModuleFileNameW(module, name.as_mut_ptr(), name.len() as u32) }
                as usize;
            (n > 0 && n < name.len()).then(|| std::ffi::OsString::from_wide(&name[..n]).into())
        })
        .collect()
}

#[cfg(not(any(target_os = "linux", windows)))]
fn loaded_library_paths() -> Vec<PathBuf> {
    Vec::new()
}

#[test]
fn guard_native_corner_inputs_and_private_arenas() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("domains")?;
    let pins = [b.node("p"), GROUND, b.node("theta")];
    b.ic(pins[2], 2.);
    b.add_osdi_instance("domains", &[("cth0".into(), 1e-9)], &[], &[], &pins, 27.)?;
    let mut base = b.build()?;
    base.enable_convergence_trace();
    let pool = |c: &Circuit| {
        let w = c.workspace.lock().unwrap();
        w.native.as_ref().unwrap().inner.pool.clone()
    };
    let original = base.core.heat_capacity.clone();
    let hot = base.worker_clone_with_recipe(&[(0, "FAULT", 0.), (0, "fault", 8.)])?;
    let cold = hot.worker_clone_with_recipe(&[(0, "fault", 0.)])?;
    let replay = hot.worker_clone()?;
    let trace = |c: &Circuit| c.doctor.clone().unwrap();
    assert!(!Arc::ptr_eq(&trace(&base), &trace(&hot)));
    assert!(!Arc::ptr_eq(&trace(&hot), &trace(&replay)));
    assert!(!Arc::ptr_eq(&pool(&base), &pool(&hot)));
    assert!(!Arc::ptr_eq(&pool(&hot), &pool(&cold)));
    assert!(!Arc::ptr_eq(&pool(&hot), &pool(&replay)));
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(hot.worker_clone_with_recipe(&[(0, "fault", bad)]).is_err());
    }
    assert_eq!(base.core.heat_capacity, original);
    assert_eq!(cold.core.heat_capacity, original);
    assert_ne!(hot.core.heat_capacity, original);
    assert_eq!(replay.core.heat_capacity, hot.core.heat_capacity);
    Ok(())
}

#[test]
fn fast_solve_follows_the_parent_workspace() -> Result<()> {
    let circuit = crate::parse_netlist("R1 x 0 1\nC1 x 0 1u")?;
    let mut sim = crate::Simulator::new(circuit, Default::default(), vec![], true)?;
    let original = sim.checkpoint(&[])?;
    // Force a policy different from the environment without changing it for other tests.
    let fast = !sim.circuit.fast_solve();
    sim.circuit.workspace.lock().unwrap().fast_solve = fast;
    let cp = sim.checkpoint(&[])?;
    assert_eq!(cp.layout_hash(), original.layout_hash());
    assert_ne!(cp.static_params_hash(), original.static_params_hash());
    assert!(sim.resume(&original).is_err());
    let worker = sim.worker_clone(&cp)?;
    assert_eq!(worker.circuit.fast_solve(), fast);
    assert_eq!(
        sim.circuit.fresh_workspace().lock().unwrap().fast_solve,
        fast
    );
    sim.circuit.workspace.lock().unwrap().fast_solve = !fast;
    assert!(sim.resume(&cp).is_err());
    sim.resume(&original)
}

#[test]
fn reset_releases_previous_generation_and_keeps_sibling_plans() -> Result<()> {
    let mut circuit = crate::parse_netlist("V1 v 0 1\nR1 v x 2k\nC1 x 0 2p")?;
    let sibling = circuit.clone();
    let expected = circuit.dc(0., &Backend::Sparse)?;
    let _ = circuit.history_lte();
    circuit.checkpoint_key(true)?;
    let old_core = Arc::downgrade(&circuit.core);
    let old_workspace = Arc::downgrade(&circuit.workspace);
    circuit.invalidate_caches()?;
    assert!(!Arc::ptr_eq(&circuit.topology, &sibling.topology));
    assert!(sibling.core.plans.history_lte.get().is_some());
    assert!(sibling.core.plans.checkpoint_key.get().is_some());
    assert!(circuit.core.plans.history_lte.get().is_none());
    assert!(circuit.core.plans.checkpoint_key.get().is_none());
    assert!(circuit.core.plans.newton_plan.get().is_none());
    assert_eq!(circuit.sparse_calls(), (0, 0));
    drop(sibling);
    assert!(old_core.upgrade().is_none());
    assert!(old_workspace.upgrade().is_none());
    assert_eq!(
        circuit
            .dc(0., &Backend::Sparse)?
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>(),
        expected.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    Ok(())
}

#[test]
fn restamp_keeps_live_matrix_storage_and_retires_numeric_history() -> Result<()> {
    let ladder = |cap| {
        let mut b = CircuitBuilder::new();
        let [a, mid, z] = ["in", "mid", "out"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(1e-4));
        b.resistor(a, mid, 100.);
        b.resistor(mid, z, 100.);
        b.capacitor(mid, GROUND, cap);
        b.resistor(z, GROUND, 100.);
        b.diode(z, GROUND, 1e-12, 0.026);
        b
    };
    let mut c = ladder(1e-12).build()?;
    c.reduced_newton = true;
    c.condense = true;
    let solve = |c: &Circuit| -> Result<_> {
        let (x, _) = c.stage(0., &[0.; 3], 1e10, &[0.; 3], &Backend::Sparse)?;
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let before = solve(&c)?;
    solve(&c)?;
    {
        let w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        assert_eq!(plan.interior, [1]);
        assert_eq!(plan.phases().cache_misses, 1);
        assert!(w.lu_calls.0 > 0);
    }
    let storage = |c: &Circuit| {
        (
            Arc::as_ptr(&c.core),
            c.core.g.row(1).as_ptr(),
            c.core.q.lin.row(1).as_ptr(),
        )
    };
    let original = storage(&c);
    assert_eq!(&*c.history_lte().rows, &[(1, Some(1e-12))]);
    let old = Arc::downgrade(&c.workspace);
    let c = ladder(4e-12).restamp(c)?;
    assert_eq!(storage(&c), original);
    assert!(old.upgrade().is_none());
    assert_eq!(c.sparse_calls(), (0, 0));
    assert_eq!(&*c.history_lte().rows, &[(1, Some(4e-12))]);
    let mut cold = ladder(4e-12).build()?;
    cold.reduced_newton = true;
    cold.condense = true;
    let after = solve(&c)?;
    assert_ne!(before, after);
    assert_eq!(after, solve(&cold)?);
    assert!(CircuitBuilder::new().restamp(c).is_err());
    Ok(())
}
