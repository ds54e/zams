//! Reuse cold operating points, never continuation seeds or solver workspaces.
use super::{Arc, Backend, Circuit, DcTerms, Matrix, ReducedPreset};
use crate::{disk_io::Encoder, error, Result, SparseLuMode};

#[derive(Debug, PartialEq, Eq)]
struct Key {
    context: Arc<[u8]>,
    topology: u64,
    parameters: u64,
    temperature: u64,
    gmin: u64,
    source_scale: u64,
    tolerances: [u64; 3],
    time: u64,
    native_sweep: bool,
    implicit_ptc: bool,
    latch_scc: bool,
    sources: Vec<u64>,
    switches: Vec<bool>,
    drives: Vec<u8>,
    backend: Backend,
    workers: usize,
    sparse_lu: SparseLuMode,
    preset: Option<Option<u64>>,
}

impl Key {
    fn new(
        c: &Circuit,
        t: f64,
        terms: DcTerms,
        backend: &Backend,
        context: &Arc<[u8]>,
    ) -> Option<Self> {
        // A voltage vector cannot reproduce a native callback's history.
        // The checkpoint fingerprint also rejects opaque device laws and
        // smooth-current closures without a stable parameter identity.
        if !t.is_finite()
            || c.stateful()
            || c.core.osdi05
            || terms.clamp_ic
            || c.reduced_newton
            || c.condense
        {
            return None;
        }
        let (layout, params) = c.checkpoint_key(true).ok()?;
        // Checkpoints fingerprint declarations. DC also needs the current
        // switch positions, transition values and digital/Norton drives.
        let mut drives = Encoder(Vec::new());
        for driver in c.drivers.iter() {
            driver.encode_ramp(&mut drives);
        }
        for ramp in c.norton_drives.iter() {
            let (g, j) = ramp.at(t);
            drives.float(g);
            drives.float(j);
        }
        for tr in c.transitions.iter() {
            drives.float(tr.value(t));
        }
        Some(Self {
            topology: layout.0,
            parameters: params.0,
            temperature: c.core.temperature.to_bits(),
            gmin: c.core.gmin.to_bits(),
            source_scale: terms.alpha.to_bits(),
            tolerances: c.core.tolerances.map(f64::to_bits),
            time: t.to_bits(),
            context: context.clone(),
            implicit_ptc: c.implicit_ptc,
            latch_scc: c.latch_scc,
            // Native sweeps have a separate cold shunt ladder. Otherwise
            // the effective source vector covers both sweep axes.
            native_sweep: terms.swept.is_some() && c.traits().osdi,
            sources: (0..c.core.sources.len())
                .map(|i| c.source_value(terms, i, t, false).to_bits())
                .collect(),
            switches: c.switch_state_snapshot(),
            drives: drives.0,
            backend: backend.clone(),
            workers: c.workspace.lock().unwrap().workers,
            sparse_lu: c.sparse_lu_mode,
            preset: c.reduced_preset.map(|p| match p {
                ReducedPreset::Ax => None,
                ReducedPreset::Mx { reference_max_step } => Some(reference_max_step.to_bits()),
            }),
        })
    }
}

/// One shared cold operating point for a sequence of analyses. The cache
/// owns its copy so changing a returned vector cannot affect another call.
/// Supply any external alter/corner identity with [Self::set_context].
#[derive(Clone, Debug, Default)]
pub struct DcopCache {
    state: Arc<std::sync::Mutex<CacheState>>,
    context: Arc<[u8]>,
}

#[derive(Debug, Default)]
struct CacheState {
    entry: Option<(Key, Vec<f64>)>,
    hits: usize,
    misses: usize,
}

impl DcopCache {
    pub fn new() -> Self {
        Self::default()
    }

    /// Change the run identity for inputs outside the assembled circuit.
    pub fn set_context(&mut self, identity: &[u8]) {
        if self.context.as_ref() != identity {
            self.clear();
            self.context = identity.into();
        }
    }

    /// Share this cache and the current context with cold solves on a
    /// circuit, including the private copies used by AC and noise sweeps.
    /// Warm starts and switch continuation always run the ordinary solver.
    pub fn attach(&self, circuit: &mut Circuit) {
        circuit.dcop_cache = Some(self.clone());
    }

    /// Discard the bias without resetting the counters.
    pub fn clear(&mut self) {
        self.state.lock().unwrap().entry = None;
    }

    pub fn hits(&self) -> usize {
        self.state.lock().unwrap().hits
    }

    /// Includes cold attempts for uncacheable circuits and failed solves.
    pub fn misses(&self) -> usize {
        self.state.lock().unwrap().misses
    }

    /// As [Circuit::dc], with the current switch positions held fixed.
    pub fn dc(&mut self, c: &Circuit, t: f64, backend: &Backend) -> Result<Vec<f64>> {
        self.cold(c, t, backend, DcTerms::CLEAN)
    }

    /// Cold OP or a cold point of a named DC sweep, including switch settling.
    pub fn operating_point(
        &mut self,
        c: &mut Circuit,
        bias: Option<(&str, f64)>,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        let swept = bias
            .map(|(name, v)| c.sweep_source(name)?.swept(v))
            .transpose()?;
        let terms = DcTerms {
            swept,
            ..DcTerms::CLEAN
        };
        let mut x = self.cold(c, 0., backend, terms)?;
        let mut switches = super::SwitchSettlement::new(true);
        for _ in 0..32 {
            if !switches.update(c, &x) {
                return Ok(x);
            }
            // This bias is a continuation seed, not the settled OP.
            self.clear();
            x = c.dc_op_with_terms(0., &x, backend, terms)?;
        }
        Err(error("DC operating point switch state did not settle"))
    }

    /// Settle a private copy as for AC, noise, stability and port sweeps.
    /// Use bias-taking methods such as [Circuit::diode_white_noise] inside
    /// the closure. Standalone sweep methods do their own initialization.
    /// Consume the bias while the corresponding switches are still settled.
    pub fn with_bias<T>(
        &mut self,
        c: &Circuit,
        backend: &Backend,
        run: impl FnOnce(&Circuit, &[f64]) -> Result<T>,
    ) -> Result<T> {
        c.with_sweep_state(|copy| {
            let bias = self.operating_point(copy, None, backend)?;
            run(copy, &bias)
        })
    }

    /// Small-signal flow and charge matrices at the shared operating point.
    pub fn ac_jacobians(&mut self, c: &Circuit, backend: &Backend) -> Result<(Matrix, Matrix)> {
        self.with_bias(c, backend, |copy, bias| copy.ac_jacobians(0., bias))
    }

    /// First DC solve for a transient, before switch or guard events. An
    /// explicit DC source value can differ from the waveform at time zero.
    pub fn initial_dc(&mut self, c: &mut Circuit, backend: &Backend) -> Result<Vec<f64>> {
        c.active_clamps = c.initial_dc_clamps()?;
        let terms = DcTerms {
            waveform_bias: true,
            clamp_ic: !c.dc_clamps().is_empty(),
            ..DcTerms::CLEAN
        };
        let tolerances = c.initial_dc_tolerances();
        let x = if tolerances != c.core.tolerances {
            let mut tightened = c.clone();
            Arc::make_mut(&mut tightened.core).tolerances = tolerances;
            self.cold(&tightened, 0., backend, terms)?
        } else {
            self.cold(c, 0., backend, terms)?
        };
        // This API returns the first bias only. Simulator validates the
        // final bias after input drives, switches and initial VAMS assignments.
        if c.drivers.is_empty() && c.switches.is_empty() && c.transitions.is_empty() {
            c.check_initial_voltages(&x)?;
        }
        Ok(x)
    }

    fn cold(
        &mut self,
        c: &Circuit,
        t: f64,
        backend: &Backend,
        mut terms: DcTerms,
    ) -> Result<Vec<f64>> {
        terms.cold_init = true;
        // Use the same lookup as implicit solves, even if the caller
        // already attached a cache. The shallow copy shares the workspace.
        let mut copy = if c.run_inputs.is_some() {
            c.analysis_start()?
        } else {
            c.clone()
        };
        self.attach(&mut copy);
        copy.dc_op_with_terms(t, &c.core.init, backend, terms)
    }

    pub(super) fn get_or_solve(
        &self,
        c: &Circuit,
        t: f64,
        terms: DcTerms,
        backend: &Backend,
        solve: impl FnOnce() -> Result<Vec<f64>>,
    ) -> Result<Vec<f64>> {
        debug_assert!(terms.cold_init);
        let key = Key::new(c, t, terms, backend, &self.context);
        {
            let mut state = self.state.lock().unwrap();
            if let (Some(key), Some((saved, x))) = (&key, &state.entry) {
                if key == saved {
                    let x = x.clone();
                    state.hits += 1;
                    return Ok(x);
                }
            }
            state.entry = None;
            state.misses += 1;
        }
        // Never hold the cache lock across a factorization or device callback.
        let x = solve()?;
        if let Some(key) = key {
            self.state.lock().unwrap().entry = Some((key, x.clone()));
        }
        Ok(x)
    }
}

/// Small batch-local cache. Distinct layouts (including the private noise
/// readout) must never share coefficients, even for the same drive.
#[derive(Default)]
pub struct OrbitCache {
    entries: Vec<(Key, u64, usize, crate::HarmonicBalance)>,
    solves: usize,
    context: Arc<[u8]>,
}
impl OrbitCache {
    pub fn set_context(&mut self, context: &[u8]) {
        self.context = context.into();
    }
    pub fn solves(&self) -> usize {
        self.solves
    }
    pub fn solve(&mut self, c: &Circuit, fund: f64, k: usize) -> Result<crate::HarmonicBalance> {
        let key = Key::new(c, 0., DcTerms::CLEAN, &Backend::Sparse, &self.context);
        if let Some(key) = &key {
            if let Some((_, _, _, hb)) = self
                .entries
                .iter()
                .find(|(other, f, n, _)| key == other && *f == fund.to_bits() && *n == k)
            {
                return Ok(hb.clone());
            }
        }
        self.solves += 1;
        let hb = c.harmonic_balance(fund, k)?;
        if let Some(key) = key {
            if self.entries.len() == 8 {
                self.entries.remove(0);
            }
            self.entries.push((key, fund.to_bits(), k, hb.clone()));
        }
        Ok(hb)
    }
}
