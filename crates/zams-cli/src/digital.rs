//! Prepare a digital design once and start a fresh simulation for each execution.
use crate::{env_compat, Result, Scratch};
use std::{
    collections::BTreeMap,
    ffi::OsString,
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
    process::{Child, ChildStdin, Command, Stdio},
};
use zams_api::{AmsBoundaryEvent, AmsBridge, BoundaryChange, Certification, PhysTime, SvTick};
use zams_solve::Logic;

/// Deliver analog publications through a pipe sample, including crossings
/// strictly between samples and any remaining publications at the sample.
pub(super) fn open_sample(
    bridge: &mut impl AmsBridge,
    mut from: PhysTime,
    tick: SvTick,
    generation: u64,
) -> Result<Vec<AmsBoundaryEvent>> {
    let at = PhysTime::at(tick);
    if at < from {
        return Err("SV time moved backwards".into());
    }
    let mut events = Vec::new();
    while from < at {
        match bridge.certify(from, at, generation, &[0])? {
            Certification::Pending => continue,
            Certification::Clear(_) => break,
            Certification::Earliest(batch) => {
                from = batch.first().ok_or("empty crossing batch")?.at;
                events.extend(batch);
            }
        }
    }
    events.extend(bridge.open(tick)?);
    Ok(events)
}

/// Decode an MSB-first %b word into one simultaneous batch of scalar edits.
pub(super) fn drive_changes(
    previous: &mut [Option<Logic>],
    bits: &str,
) -> Result<Vec<BoundaryChange>> {
    if bits.len() != previous.len() {
        return Err("incorrect SV pin width".into());
    }
    let mut changes = Vec::new();
    for (i, (saved, c)) in previous.iter_mut().zip(bits.bytes().rev()).enumerate() {
        let bit = match c {
            b'0' => Logic::Low,
            b'1' => Logic::High,
            b'x' => Logic::X,
            b'z' => Logic::Z,
            _ => return Err("invalid SV pin value".into()),
        };
        if *saved != Some(bit) {
            changes.push(BoundaryChange {
                slot: i.try_into()?,
                value: bit.value(),
                strength: vec![(-6, 6)],
                forced_bits: vec![],
            });
            *saved = Some(bit);
        }
    }
    Ok(changes)
}

pub(super) enum DigitalBackend {
    Icarus(PathBuf),
    Xezim(PathBuf),
    Cmd(PathBuf),
}

pub(super) enum BoundaryRun {
    /// The DUT initiates exchanges. An independent root limits its runtime.
    DutDriven { width: usize, stop: SvTick },
    /// The generated harness samples the DUT and calls $finish after its last reply.
    Sampled { stop: SvTick },
}

pub(super) const SV_FLAGS: &[&str] = &["--sv-backend", "--sv-bin", "--xezim-bin"];

impl DigitalBackend {
    pub(super) fn from_flags(
        flags: &BTreeMap<String, String>,
        icarus_only: Option<&str>,
    ) -> Result<Self> {
        let legacy = flags.get("--xezim-bin");
        let explicit = flags.get("--sv-backend").map(String::as_str);
        if legacy.is_some()
            && (flags.contains_key("--sv-bin") || explicit.is_some_and(|s| s != "xezim"))
        {
            return Err(
                "--xezim-bin selects xezim and conflicts with the supplied SV options".into(),
            );
        }
        let env_backend = env_compat::SV_BACKEND.get();
        let env_bin = env_compat::SV_BIN.selected().filter(|(name, _)| {
            icarus_only.is_none()
                || (*name != "XEZIM_BIN" && env_backend.as_deref().is_none_or(|v| v == "icarus"))
        });
        let backend = match (explicit, legacy, env_backend.as_deref()) {
            (Some(name), _, _) => name,
            (_, Some(_), _) => "xezim",
            _ if icarus_only.is_some() => "icarus",
            (_, _, Some(name)) => name
                .to_str()
                .ok_or("SV backend must be icarus, xezim or cmd")?,
            _ if matches!(env_bin, Some(("XEZIM_BIN", _))) && !flags.contains_key("--sv-bin") => {
                "xezim"
            }
            _ => "icarus",
        };
        if !matches!(backend, "icarus" | "xezim" | "cmd") {
            return Err(format!(
                "unsupported SV backend {backend:?} (expected icarus, xezim or cmd)"
            )
            .into());
        }
        if let Some(command) = icarus_only {
            if backend != "icarus" {
                return Err(format!(
                    "{command} supports only the icarus SV backend (requested {backend})"
                )
                .into());
            }
        }
        let bin = flags
            .get("--sv-bin")
            .or(legacy)
            .map(PathBuf::from)
            .or_else(|| {
                env_bin
                    .filter(|(name, _)| *name != "XEZIM_BIN" || backend == "xezim")
                    .map(|(_, value)| value.into())
            });
        Ok(match backend {
            "icarus" => Self::Icarus(bin.unwrap_or_else(|| "iverilog".into())),
            "xezim" => Self::Xezim(bin.unwrap_or_else(|| "xezim".into())),
            _ => Self::Cmd(bin.ok_or("cmd backend requires --sv-bin or ZAMS_SV_BIN")?),
        })
    }

    pub(super) fn prepare(
        &self,
        dir: Scratch,
        top: &str,
        sources: &[&Path],
        boundary: Option<BoundaryRun>,
    ) -> Result<PreparedSv> {
        let mut args: Vec<OsString> = vec!["-s".into(), top.into()];
        let mut coverage = None;
        match (self, boundary) {
            (Self::Xezim(_), Some(run)) => {
                let max_ns = match run {
                    BoundaryRun::DutDriven { stop, .. } => stop.0.div_ceil(1000),
                    // Include the final NBA updates and the harness's 1 fs exit delay.
                    BoundaryRun::Sampled { stop } => stop.0 / 1000 + 1,
                };
                args.splice(
                    0..0,
                    [
                        "--error-exit".into(),
                        "--max-time".into(),
                        format!("{max_ns}ns").into(),
                    ],
                );
                args.extend(["-D", "AMS_XEZIM=1", "-D", "AMS_STDIN_FOPEN=1"].map(Into::into));
                if let BoundaryRun::DutDriven { width, .. } = run {
                    args.extend(["-D".into(), format!("AMS_WIDTH={width}").into()]);
                }
                coverage = Some(dir.0.join("coverage.json"));
            }
            (_, Some(BoundaryRun::DutDriven { width, stop })) => {
                args.extend([
                    "-s".into(),
                    "ams_deadline".into(),
                    format!("-DAMS_WIDTH={width}").into(),
                    format!("-DAMS_STOP_PS={}", stop.0).into(),
                ]);
            }
            _ => {}
        }
        args.extend(sources.iter().map(|path| path.as_os_str().to_owned()));
        let program = match self {
            Self::Icarus(compiler) => {
                let image = dir.0.join("sim.vvp");
                let build = Command::new(compiler)
                    .args(["-g2012", "-o"])
                    .arg(&image)
                    .args(&args)
                    .output()
                    .map_err(|e| format!("starting {}: {e}", compiler.display()))?;
                if !build.status.success() {
                    return Err(format!(
                        "Icarus compilation failed: {}",
                        String::from_utf8_lossy(&build.stderr)
                    )
                    .into());
                }
                args = vec!["-n".into(), image.into_os_string()];
                compiler
                    .parent()
                    .filter(|dir| !dir.as_os_str().is_empty())
                    .map(|dir| dir.join("vvp"))
                    .filter(|vvp| vvp.is_file())
                    .unwrap_or_else(|| "vvp".into())
            }
            Self::Xezim(bin) | Self::Cmd(bin) => bin.clone(),
        };
        Ok(PreparedSv {
            _dir: dir,
            program,
            args,
            coverage,
        })
    }
}

pub(super) struct PreparedSv {
    _dir: Scratch,
    program: PathBuf,
    args: Vec<OsString>,
    coverage: Option<PathBuf>,
}

impl PreparedSv {
    pub(super) fn command(&self) -> Command {
        let mut command = Command::new(&self.program);
        command.args(&self.args);
        if let Some(path) = &self.coverage {
            command.env("XEZIM_COV_DB", path);
        }
        command
    }

    /// Process stdout in order, with a live reply pipe for boundary requests.
    /// Reap the simulator even when the peer sends an invalid frame.
    pub(super) fn exchange_lines(
        &self,
        mut handle: impl FnMut(&str, &mut Option<ChildStdin>) -> Result<()>,
    ) -> Result<()> {
        let mut child = self.spawn()?;
        let mut reply = child.stdin.take();
        let result = BufReader::new(child.stdout.take().unwrap())
            .lines()
            .try_for_each(|line| handle(&line?, &mut reply));
        drop(reply);
        if result.is_err() {
            let _ = child.kill();
        }
        let status = child.wait()?;
        result?;
        if !status.success() {
            return Err(format!("SV simulation exited with {status}").into());
        }
        Ok(())
    }

    pub(super) fn spawn(&self) -> Result<Child> {
        Ok(self
            .command()
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| format!("starting {}: {e}", self.program.display()))?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn icarus_image_can_spawn_again_after_the_source_is_removed() -> Result<()> {
        let dir = Scratch::new()?;
        let source = dir.0.join("bench.sv");
        std::fs::write(
            &source,
            "module bench; initial $display(\"fresh\"); endmodule",
        )?;
        let prepared =
            DigitalBackend::Icarus("iverilog".into()).prepare(dir, "bench", &[&source], None)?;
        std::fs::remove_file(source)?;
        for _ in 0..2 {
            let run = prepared.spawn()?.wait_with_output()?;
            assert!(run.status.success());
            assert_eq!(run.stdout, b"fresh\n");
        }
        Ok(())
    }
}
