//! CKP5 identifies the settled project boundary independently of how the
//! peer transports exchanges. Never bind scratch paths, VPI libraries or argv.
use super::*;
use crate::compile::{digest, file_digest};

#[derive(Clone)]
pub(super) struct Peer {
    backend: BackendId,
    project: String,
    bindings: String,
}

impl Peer {
    pub fn new(session: &Session, flags: &Flags, includes: &[PathBuf]) -> Result<Self> {
        let (project, backend) = session.project(flags, includes)?;
        let manifest = session
            .map
            .controller
            .as_ref()
            .and_then(|c| c.veryl_manifest());
        let mut inputs = output::source_inputs(flags, includes, manifest.as_deref(), false)?;
        // Unit order and active preprocessing matter even if the same set of
        // files appears in two projects. Paths can move between save and replay.
        let mut key = format!("hdl-project-1\n{:?}\n{:?}\n", project.top, project.defines);
        for unit in &project.units {
            writeln!(key, "{:?}", unit.language)?;
            if unit.path.is_file() {
                key.push_str(&file_digest(&unit.path)?);
            }
        }
        for option in ["--runner-a2d", "--runner-d2a", "--digital-engine"] {
            writeln!(key, "{option}={:?}", flags.get(option))?;
        }
        let mut scan = |words: &[&str]| -> Result<()> {
            for (i, w) in words.iter().enumerate() {
                if matches!(*w, "$readmemh" | "$readmemb") {
                    stim::include_rom(&mut inputs, &words[i..])?;
                }
                key.push_str(w);
                key.push('\0');
            }
            Ok(())
        };
        if session.map.controller.is_some() {
            for path in project.paths(Language::Sv) {
                scan(&ports::tokens(&read_sv(&path)?))?;
            }
        } else {
            let backend = session.map.sv_backend(flags)?;
            let (active, args) = compile_project(flags, includes, &backend)?;
            ports::inspect_sources(&active, &backend, args, |_, words, _| scan(words))?;
        }
        let mut hashes = inputs
            .iter()
            .filter(|file| file.is_file())
            .map(|file| file_digest(file))
            .collect::<std::io::Result<Vec<_>>>()?;
        hashes.sort();
        key.push_str(&hashes.concat());
        Ok(Self {
            backend,
            project: digest(key.as_bytes())?,
            bindings: project.bindings.json(),
        })
    }

    pub fn digest(&self) -> Result<String> {
        Ok(digest(
            format!(
                "CKP5\n{}\n{}\n{}\nsample_region=settled\n",
                self.backend.name(),
                self.project,
                self.bindings
            )
            .as_bytes(),
        )?)
    }

    pub fn verify(&self, cut: &Cut) -> Result<()> {
        cut.check_backend(self.backend)?;
        let mismatch = if cut.project != self.project {
            Some("project_sha256")
        } else if cut.bindings != self.bindings {
            Some("input_bindings")
        } else if cut.peer != self.digest()? {
            Some("settled sample identity")
        } else {
            None
        };
        if let Some(reason) = mismatch {
            return Err(checkpoint::RestoreError::Diverged(format!(
                "checkpoint peer_sha256 mismatch ({reason})"
            ))
            .into());
        }
        Ok(())
    }

    pub fn cut(&self, target: u64, circuit: &Circuit) -> Result<Cut> {
        let solver = circuit.bridge.solver();
        let mut drift = vec![];
        for m in &circuit.rnm.meters {
            m.save(&mut drift);
        }
        Ok(Cut {
            drift,
            requested: target,
            actual: circuit.sealed.0,
            tick_fs: circuit.quantum.fs(),
            rollbacks: solver.metrics().rollback_count,
            workers: solver.group(0).unwrap().config.osdi_workers as u64,
            peer: self.digest()?,
            backend: self.backend.name().into(),
            project: self.project.clone(),
            bindings: self.bindings.clone(),
        })
    }
}

#[derive(Clone)]
pub(super) struct Cut {
    pub drift: Vec<u8>,
    requested: u64,
    pub actual: u64,
    tick_fs: u64,
    rollbacks: u64,
    pub workers: u64,
    pub peer: String,
    backend: String,
    project: String,
    bindings: String,
}
impl Cut {
    pub fn check_backend(&self, backend: BackendId) -> Result<()> {
        if self.backend != backend.name() {
            return Err(checkpoint::RestoreError::Diverged(format!(
                "checkpoint peer_sha256 mismatch (backend): saved {}, selected {}",
                self.backend,
                backend.name()
            ))
            .into());
        }
        Ok(())
    }

    pub fn encode(&self) -> Vec<u8> {
        let mut bytes = format!(
            "branch\nt_requested={}\nt_actual={}\ntick_fs={}\nrollbacks_at_cut={}\n\
             peer_sha256={}\nbackend={}\nproject_sha256={}\ninput_bindings={}\n\
             sample_region=settled\nosdi_workers={}\n",
            self.requested,
            self.actual,
            self.tick_fs,
            self.rollbacks,
            self.peer,
            self.backend,
            self.project,
            self.bindings,
            self.workers
        )
        .into_bytes();
        bytes.extend(&self.drift);
        bytes
    }
    pub fn decode(bytes: &[u8]) -> Result<Self> {
        let end = bytes
            .iter()
            .enumerate()
            .filter(|(_, b)| **b == b'\n')
            .nth(10)
            .ok_or("truncated branch metadata")?
            .0
            + 1;
        let mut lines = std::str::from_utf8(&bytes[..end])?.lines();
        if lines.next() != Some("branch") {
            return Err("missing branch section".into());
        }
        let mut value = |key: &str| {
            lines
                .next()
                .and_then(|s| s.strip_prefix(key))
                .ok_or("invalid branch field")
        };
        let cut = Self {
            drift: bytes[end..].to_vec(),
            requested: value("t_requested=")?.parse()?,
            actual: value("t_actual=")?.parse()?,
            tick_fs: value("tick_fs=")?.parse()?,
            rollbacks: value("rollbacks_at_cut=")?.parse()?,
            peer: value("peer_sha256=")?.into(),
            backend: value("backend=")?.into(),
            project: value("project_sha256=")?.into(),
            bindings: value("input_bindings=")?.into(),
            workers: {
                if value("sample_region=")? != "settled" {
                    return Err("invalid checkpoint sample_region, expected settled".into());
                }
                value("osdi_workers=")?.parse()?
            },
        };
        if cut.requested > cut.actual
            || cut.peer.len() != 64
            || !cut.peer.bytes().all(|b| b.is_ascii_hexdigit())
            || cut.project.len() != 64
            || !cut.project.bytes().all(|b| b.is_ascii_hexdigit())
            || cut.backend.is_empty()
            || cut.encode() != bytes
        {
            return Err("invalid branch metadata".into());
        }
        Ok(cut)
    }
    pub fn validate(&self, c: &Circuit, tick: u64) -> Result<()> {
        let solver = c.bridge.solver();
        if self.actual != tick
            || self.tick_fs != c.quantum.fs()
            || self.rollbacks != solver.metrics().rollback_count
            || self.workers != solver.group(0).unwrap().config.osdi_workers as u64
        {
            return Err(crate::outcome::input("checkpoint branch mismatch"));
        }
        Ok(())
    }
    pub fn report(&self, total: u64, out: &mut dyn Write) -> Result<()> {
        let delta = total
            .checked_sub(self.rollbacks)
            .ok_or("rollback counter regressed")?;
        if crate::outcome::json() {
            crate::outcome::field(
                "branch",
                format!(
                    r#"{{"t_requested":{},"t_actual":{},"tick_fs":{},"rollbacks_at_cut":{},"rollback_count":{},"peer_sha256":"{}","backend":{},"osdi_workers":{}}}"#,
                    self.requested,
                    self.actual,
                    self.tick_fs,
                    self.rollbacks,
                    delta,
                    self.peer,
                    crate::quoted(&self.backend),
                    self.workers
                ),
            );
        } else {
            writeln!(out,"branch.t_requested={}\nbranch.t_actual={}\nbranch.tick_fs={}\nbranch.rollback_count={}\nbranch.peer_sha256={}",self.requested,self.actual,self.tick_fs,delta,self.peer)?;
        }
        Ok(())
    }
}
