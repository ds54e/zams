//! CKP4 metadata. Plain replay deliberately verifies the wire, not peer identity.
use super::*;
use crate::compile::digest;
use std::io::BufReader;

#[derive(Clone)]
pub(super) struct Peer {
    backend: String,
    inputs: String,
}

pub(super) fn file_hash(path: &Path) -> Result<String> {
    Ok(digest(BufReader::new(File::open(path)?))?)
}

impl Peer {
    pub fn new(session: &Session, flags: &Flags, includes: &[PathBuf]) -> Result<Self> {
        let mut key = session.map.peer_offer(session.quantum);
        let manifest = session
            .map
            .controller
            .as_ref()
            .and_then(|c| c.veryl_manifest());
        let mut inputs = output::source_inputs(flags, includes, manifest.as_deref(), false)?;
        let kind = if let Some(controller) = &session.map.controller {
            for path in sv_files(flags, includes)?.sources {
                let source = fs::read_to_string(path)?;
                let words = ports::tokens(&source);
                for (i, w) in words.iter().enumerate() {
                    if matches!(*w, "$readmemh" | "$readmemb") {
                        stim::include_rom(&mut inputs, &words[i..])?;
                    }
                }
            }
            controller.backend.as_str()
        } else {
            let backend = Backend::select(flags)?;
            let (kind, exe) = match &backend {
                Backend::Sv(DigitalBackend::Icarus(p)) => ("icarus", p),
                Backend::Sv(DigitalBackend::Cmd(p)) => ("cmd", p),
                Backend::Sv(DigitalBackend::Xezim(p)) => ("xezim", p),
                Backend::Verilator(p) => ("verilator", p),
            };
            let bin = if exe.components().count() == 1 {
                crate::digital::on_path(&exe.to_string_lossy()).unwrap_or_else(|| exe.clone())
            } else {
                exe.clone()
            };
            key.push_str(&file_hash(&bin)?);
            let (project, args) = sv_project(flags, includes, &backend)?;
            key.push_str(&format!("{args:?}"));
            ports::inspect_sources(&project.sources, &backend, &args, |_, words, _| {
                for (i, w) in words.iter().enumerate() {
                    if matches!(*w, "$readmemh" | "$readmemb") {
                        stim::include_rom(&mut inputs, &words[i..])?;
                    }
                    key.push_str(w);
                    key.push('\0');
                }
                Ok(())
            })?;
            kind
        };
        for flag in [
            "--netlist",
            "--connect",
            "--config",
            "--restore",
            "--parasitics",
        ] {
            if let Some(path) = flags
                .get(flag)
                .and_then(|s| Path::new(s).canonicalize().ok())
            {
                inputs.remove(&path);
            }
        }
        for file in inputs {
            if file.is_file() {
                key.push_str(&file_hash(&file)?);
            }
        }
        Ok(Self {
            backend: kind.into(),
            inputs: digest(key.as_bytes())?,
        })
    }
    pub fn digest(&self, runner: &PreparedSv) -> Result<String> {
        Ok(digest(
            format!(
                "{}:{}:{}",
                self.backend,
                self.inputs,
                runner.checkpoint_command()?
            )
            .as_bytes(),
        )?)
    }
    pub fn cut(&self, runner: &PreparedSv, target: u64, circuit: &Circuit) -> Result<Cut> {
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
            peer: self.digest(runner)?,
            backend: self.backend.clone(),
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
}
impl Cut {
    pub fn encode(&self) -> Vec<u8> {
        let mut bytes=format!("branch\nt_requested={}\nt_actual={}\ntick_fs={}\nrollbacks_at_cut={}\npeer_sha256={}\nbackend={}\nosdi_workers={}\n",self.requested,self.actual,self.tick_fs,self.rollbacks,self.peer,self.backend,self.workers).into_bytes();
        bytes.extend(&self.drift);
        bytes
    }
    pub fn decode(bytes: &[u8]) -> Result<Self> {
        let end = bytes
            .iter()
            .enumerate()
            .filter(|(_, b)| **b == b'\n')
            .nth(7)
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
            workers: value("osdi_workers=")?.parse()?,
        };
        if cut.requested > cut.actual
            || cut.peer.len() != 64
            || !cut.peer.bytes().all(|b| b.is_ascii_hexdigit())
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
