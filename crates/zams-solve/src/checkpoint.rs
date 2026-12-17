//! Value-only continuation of an accepted transient on a compatible worker.
#[path = "boundary_checkpoint.rs"]
mod boundary;
#[path = "disk_checkpoint.rs"]
mod disk;
use super::*;
use crate::{guard::GuardMemory, vams::Transition, PortReport, SsL2e, Switch};

/// Immutable in-process checkpoint. Clones share accepted numerical arrays.
/// The path word is opaque digital branch history supplied by the caller.
/// Native models requiring arena-private history cannot export this format.
#[derive(Clone, Debug)]
pub struct PortableCheckpoint {
    layout_hash: u64,
    static_params_hash: u64,
    time: f64,
    x: Arc<[f64]>,
    path_word: Arc<[u8]>,
    trajectory_hash: u64,
    q: Arc<[f64]>,
    qdot: Arc<[f64]>,
    initial_dc: bool,
    dense_promoted: [bool; 2],
    bound_step: f64,
    truncation: Option<Arc<[f64]>>,
    tral: Option<Arc<[u8]>>,
    controller: Controller,
    transitions: Arc<[Transition]>,
    drivers: Arc<[SsL2e]>,
    switches: Arc<[Switch]>,
    guards: Arc<[GuardMemory]>,
    norton: Arc<[NortonObservation]>,
    norton_drives: Arc<[crate::NortonRamp]>,
    reports: Arc<[((u32, u32), PortReport)]>,
    probes: Arc<[CurrentProbe]>,
    stats: Stats,
    conservation: crate::Conservation,
}

impl PortableCheckpoint {
    pub fn layout_hash(&self) -> u64 {
        self.layout_hash
    }
    pub fn static_params_hash(&self) -> u64 {
        self.static_params_hash
    }
    pub fn time(&self) -> f64 {
        self.time
    }
    pub fn x(&self) -> &Arc<[f64]> {
        &self.x
    }
    pub fn path_word(&self) -> &[u8] {
        &self.path_word
    }
    pub fn trajectory_hash(&self) -> u64 {
        self.trajectory_hash
    }

    /// Conservative retained bytes including backing allocations, Arc headers and
    /// vector capacity. Shared arrays referenced twice are counted twice.
    pub fn size_bytes(&self) -> usize {
        fn slice<T>(s: &[T]) -> usize {
            2 * size_of::<usize>() + size_of_val(s)
        }
        let c = &self.controller;
        size_of::<Self>()
            + self.stats.failures.retained_bytes()
            + slice(&self.x)
            + slice(&self.path_word)
            + slice(&self.q)
            + slice(&self.qdot)
            + self.truncation.as_deref().map_or(0, slice)
            + self.tral.as_deref().map_or(0, slice)
            + c.noise_cell
                .as_ref()
                .map_or(0, |cell| slice(&cell.current) + slice(&cell.banks))
            + slice(&c.delta)
            + slice(&c.alternating)
            + c.previous.as_ref().map_or(0, |p| slice(&p.x) + slice(&p.q))
            + 2 * size_of::<usize>()
            + size_of::<ChargeHistory>()
            + c.charge_history
                .iter()
                .map(|h| slice(&h.x) + slice(&h.q))
                .sum::<usize>()
            + slice(&self.transitions)
            + self
                .transitions
                .iter()
                .map(Transition::point_bytes)
                .sum::<usize>()
            + slice(&self.drivers)
            + slice(&self.switches)
            + slice(&self.guards)
            + slice(&self.norton)
            + slice(&self.norton_drives)
            + slice(&self.reports)
            + slice(&self.probes)
    }

    pub(crate) fn validate(
        &self,
        circuit: &Circuit,
        config: &Config,
        guards: &[SsE2l],
    ) -> Result<Option<crate::TralImage>> {
        portable_history(circuit)?;
        let (layout, params) = key(circuit, config, guards, true)?;
        if layout != self.layout_hash {
            return Err(error("portable checkpoint layout mismatch"));
        }
        if params != self.static_params_hash {
            return Err(error("portable checkpoint static parameter mismatch"));
        }
        self.tral
            .as_deref()
            .map(|bytes| crate::TralImage::unpack(circuit, bytes))
            .transpose()
    }

    fn attach(
        &self,
        mut circuit: Circuit,
        config: Config,
        mut guards: SnapshotData<Vec<SsE2l>>,
        lineage: Arc<()>,
        tral: Option<crate::TralImage>,
    ) -> Simulator {
        circuit.set_dense_promoted(self.dense_promoted);
        circuit.transitions = self.transitions.clone();
        // The portable image stores driver values. Rebuild their derived index on attach.
        circuit.drivers = crate::driver_breaks::Drivers::new(self.drivers.clone());
        circuit.switches = self.switches.clone();
        circuit.norton_drives = self.norton_drives.clone();
        let accepted = Accepted {
            initial_dc: self.initial_dc,
            startup_dc: None,
            bound_step: self.bound_step,
            native: None,
            tral,
            truncation: self.truncation.clone(),
            time: self.time,
            x: self.x.clone(),
            circuit: circuit.clone(),
            q: self.q.clone(),
            qdot: self.qdot.clone(),
        };
        for (guard, &memory) in guards.iter_mut().zip(self.guards.iter()) {
            guard.restore(memory);
        }
        Simulator {
            scratch: TrialScratch::default(),
            lineage,
            accepted,
            circuit,
            config,
            guards,
            time: self.time,
            x: self.x.clone(),
            controller: self.controller.clone(),
            trajectory_hash: self.trajectory_hash,
            stats: self.stats.clone(),
            norton: self.norton.to_vec().into(),
            reports: self.reports.iter().copied().collect::<PortReports>().into(),
            current_probes: self.probes.to_vec().into(),
            conservation_stats: self.conservation,
        }
    }
}

fn portable_history(circuit: &Circuit) -> Result<()> {
    if circuit.has_delay_history() {
        return Err(error(
            "portable checkpoint cannot store delay histories; use a simulator snapshot",
        ));
    }
    Ok(())
}

fn key(
    circuit: &Circuit,
    config: &Config,
    guards: &[SsE2l],
    launch_events: bool,
) -> Result<(u64, u64)> {
    config.check_noise_declarations(circuit)?;
    let (mut layout, mut params) = circuit.checkpoint_key(launch_events)?;
    layout.word(guards.len() as u64);
    for g in guards {
        g.hash_definition(&mut layout, &mut params)?;
    }
    params.words(&[
        config.method as u64,
        config.sparse_lu_mode as u64,
        config.adaptive as u64,
    ]);
    // Preserve the existing parameter fingerprint for the default budget.
    if config.errpreset != ErrPreset::Moderate {
        params.word(config.errpreset as u64);
    }
    params.numbers(&[
        config.min_step,
        config.max_step,
        config.initial_step,
        config.rtol,
        config.atol,
    ]);
    params.word(config.trtol.map_or(u64::MAX, f64::to_bits));
    if let Some(seed) = config.white_noise_seed {
        params.word(seed);
        if config.noise_scale != 1. {
            params.words(&[
                u64::from_le_bytes(*b"NOISEAMP"),
                config.noise_scale.to_bits(),
            ]);
        }
        circuit.hash_noise_sources(&mut params);
    }
    if let Some(fmax) = config.noise_fmax {
        params.words(&[u64::from_le_bytes(*b"NOISECLK"), fmax.to_bits()]);
        if config.noise_scale == 0. && config.noise_seed().is_some() {
            params.word(u64::from_le_bytes(*b"QUIETCLK"));
        }
    }
    match &config.backend {
        Backend::Auto => params.word(0),
        Backend::Sparse => params.word(1),
        Backend::Schur {
            border,
            num_workers,
        } => {
            params.words(&[2, *num_workers as u64, border.len() as u64]);
            for &i in border {
                params.word(i as u64);
            }
        }
    }
    // The circuit latches TRAL settings when its simulator is initialized.
    // Config is public and can subsequently be edited independently.
    params.word(circuit.tral.is_some() as u64);
    if let Some(t) = circuit.tral {
        params.words(&[
            t.rho_v.to_bits(),
            t.max_latent_steps.into(),
            t.enable_incremental_scatter as u64,
        ]);
    }
    if config.step_ladder {
        params.words(&[u64::from_le_bytes(*b"STEPGRID"), 8]);
    }
    // These settings may be checkpointed before the step copies them to the circuit.
    if config.chord_depth != 1 {
        params.words(&[u64::from_le_bytes(*b"CHORDDEP"), config.chord_depth.into()]);
    }
    if circuit.tral.is_some_and(|t| t.certify) {
        params.words(&[u64::from_le_bytes(*b"TRALCERT"), 1]);
    }
    if config.condense {
        params.words(&[u64::from_le_bytes(*b"CONDENSE"), 1]);
    }
    Ok((layout.0, params.0))
}

impl Simulator {
    /// Capture an accepted branch point, including the adaptive step history.
    pub fn checkpoint(&self, path_word: &[u8]) -> Result<PortableCheckpoint> {
        portable_history(&self.circuit)?;
        if path_word.len() >= 100 * 1024 {
            return Err(error("path word exceeds portable checkpoint limit"));
        }
        let (mut cp, tral) = self.capture_checkpoint(path_word)?;
        cp.tral = tral.as_ref().map(crate::TralImage::pack);
        if cp.size_bytes() >= 100 * 1024 {
            return Err(error(
                "portable checkpoint exceeds the sub-100 KiB size limit",
            ));
        }
        Ok(cp)
    }

    // Disk restart consumes the live image directly, without the portable
    // size budget or an intermediate pack/unpack cycle.
    fn capture_checkpoint(
        &self,
        path_word: &[u8],
    ) -> Result<(PortableCheckpoint, Option<crate::TralImage>)> {
        let (layout_hash, static_params_hash) =
            key(&self.circuit, &self.config, &self.guards, true)?;
        let a = self.current_sample()?;
        let cp = PortableCheckpoint {
            layout_hash,
            static_params_hash,
            time: self.time,
            x: self.x.clone(),
            path_word: path_word.into(),
            trajectory_hash: self.trajectory_hash,
            initial_dc: a.initial_dc,
            dense_promoted: self.circuit.dense_promoted(),
            bound_step: a.bound_step,
            q: a.q.clone(),
            qdot: a.qdot.clone(),
            truncation: a.truncation.clone(),
            tral: None,
            controller: self.saved_controller(),
            transitions: self.circuit.transitions.clone(),
            drivers: self.circuit.drivers.storage().clone(),
            switches: self.circuit.switches.clone(),
            guards: self.guards.iter().map(SsE2l::memory).collect(),
            norton: self.norton.as_slice().into(),
            norton_drives: self.circuit.norton_drives.clone(),
            reports: self.reports.iter().map(|(id, r)| (*id, *r)).collect(),
            probes: self.current_probes.as_slice().into(),
            stats: self.stats.clone(),
            conservation: self.conservation_stats,
        };
        Ok((cp, a.tral.clone()))
    }

    /// Restore validated values into the destination's own solver and native arenas.
    /// A compatibility error leaves the destination unchanged.
    pub fn resume(&mut self, cp: &PortableCheckpoint) -> Result<()> {
        let tral = cp.validate(&self.circuit, &self.config, &self.guards)?;
        self.install_checkpoint(cp, self.circuit.clone(), tral);
        Ok(())
    }

    fn install_checkpoint(
        &mut self,
        cp: &PortableCheckpoint,
        circuit: Circuit,
        tral: Option<crate::TralImage>,
    ) {
        circuit.prepare_branch(self.config.osdi_workers);
        *self = cp.attach(
            circuit,
            self.config.clone(),
            self.guards.clone(),
            self.lineage.clone(),
            tral,
        );
    }

    /// The pool validates the root once per worker before dispatch.
    pub(crate) fn start_branch(
        &self,
        cp: &PortableCheckpoint,
        tral: Option<crate::TralImage>,
    ) -> Self {
        self.circuit.prepare_branch(self.config.osdi_workers);
        cp.attach(
            self.circuit.clone(),
            self.config.clone(),
            self.guards.clone(),
            Arc::new(()),
            tral,
        )
    }

    /// Start an independent worker directly at a branch point without replaying DC.
    pub fn worker_clone(&self, cp: &PortableCheckpoint) -> Result<Self> {
        let tral = cp.validate(&self.circuit, &self.config, &self.guards)?;
        let circuit = self.circuit.worker_clone()?;
        circuit.set_osdi_workers(self.config.osdi_workers);
        Ok(cp.attach(
            circuit,
            self.config.clone(),
            self.guards.clone(),
            Arc::new(()),
            tral,
        ))
    }
}

#[test]
fn portable_size_limit_includes_history_and_owned_path_bytes() -> Result<()> {
    const LIMIT: usize = 100 * 1024;
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1\nC1 x 0 1u")?,
        Config::default(),
        vec![],
        true,
    )?;
    sim.step(1e-3)?;
    let base = sim.checkpoint(&[])?;
    let mut path = vec![0xff; LIMIT - base.size_bytes() - 1];
    path[0] = 0;
    let saved = sim.checkpoint(&path)?;
    assert_eq!(saved.size_bytes(), LIMIT - 1);
    path.push(0);
    assert!(sim.checkpoint(&path).is_err());
    path.pop();
    assert_eq!(saved.path_word(), path);
    sim.step(1e-3)?;
    sim.resume(&saved)?;
    assert_eq!(sim.time.to_bits(), base.time().to_bits());
    assert_eq!(sim.trajectory_hash, base.trajectory_hash());
    Ok(())
}
