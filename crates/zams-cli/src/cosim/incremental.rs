//! Cache one sealed boundary per input identity. The existing checkpoint
//! reader verifies the image and the live peer must reproduce its journal.
use super::{
    checkpoint::{self, Replay, Save},
    output, CliRecording, Flags, HdlProject, Profile, RecordingMode, Result, Scratch, Session,
    Trial, TrialResult,
};
use crate::compile::{digest, file_digest};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};
use zams_solve::incremental_cache::{PrefixCacheKey, PrefixInputs};

pub(super) fn validate(flags: &Flags, saving: bool) -> Result<()> {
    if flags.contains_key("--incremental") {
        if saving || flags.contains_key("--restart") || flags.contains_key("--sweep") {
            return Err("--incremental conflicts with --save-at, --restart and --sweep".into());
        }
    } else if ["--incremental-dir", "--prefix-time", "--verify-cold"]
        .iter()
        .any(|key| flags.contains_key(*key))
    {
        return Err(
            "--incremental-dir, --prefix-time and --verify-cold require --incremental".into(),
        );
    }
    Ok(())
}

fn identity(
    session: &Session,
    trial: &Trial,
    flags: &Flags,
    includes: &[PathBuf],
    time: f64,
) -> Result<String> {
    // The portable checkpoint already binds all deck files, the map, VAMS
    // models and the wire clock. Add the build and effective solver policy
    // for each island, and the ordered digital compilation inputs.
    let mut key = format!("cosim-prefix-5\n{}", trial.key);
    if !flags.contains_key("--no-wave") {
        key.push_str(&session.map.observe_sha256);
    }
    for i in 0..trial.decks.len() {
        let sim = trial.circuit.bridge.solver().group(i).unwrap();
        let inputs = PrefixInputs::default().with_solver_mode("cosim");
        key.push_str(PrefixCacheKey::compute(sim, time, &inputs)?.as_hex());
    }
    let manifest = session
        .map
        .controller
        .as_ref()
        .and_then(|c| c.veryl_manifest());
    digital_identity(key, flags, includes, manifest.as_deref())
}

fn digital_identity(
    mut key: String,
    flags: &Flags,
    includes: &[PathBuf],
    manifest: Option<&Path>,
) -> Result<String> {
    let project = HdlProject::read(flags, includes)?;
    key.push_str(&format!("{project:?}"));
    for (name, value) in flags {
        if !matches!(
            name.as_str(),
            "--json"
                | "--sync"
                | "--wire-format"
                | "-o"
                | "--out"
                | "--incremental-dir"
                | "--verify-cold"
                | "--prefix-time"
                | "--wave-out"
                | "--event-log"
                | "--observe-out"
                | "--fst-out"
                | "--vcd-out"
                | "--profile"
                | "--no-clobber"
                | "--no-wave"
                | "--min-pulse-ps"
        ) {
            key.push_str(&format!("{name:?}={value:?}\n"));
        }
    }
    for path in output::digital_inputs(flags, includes, manifest)? {
        if path.is_file() {
            key.push_str(&format!("{path:?}={}\n", file_digest(&path)?));
        }
    }
    Ok(digest(key.as_bytes())?)
}

fn matches_cold(
    a: &TrialResult,
    b: &TrialResult,
    files: &output::Recordings,
    cold: &output::Recordings,
) -> Result<bool> {
    fn bits((label, value): &(String, Option<f64>)) -> (&str, Option<u64>) {
        (label.as_str(), value.map(f64::to_bits))
    }
    Ok(a.checks == b.checks
        && a.trajectory_hash == b.trajectory_hash
        && a.event_hash == b.event_hash
        && a.values.iter().map(bits).eq(b.values.iter().map(bits))
        && file_digest(&files.wave())? == file_digest(&cold.wave())?
        && file_digest(&files.events())? == file_digest(&cold.events())?)
}

pub(super) fn run(
    session: &Session,
    mut trial: Trial,
    flags: &Flags,
    includes: &[PathBuf],
    mut recording: CliRecording,
) -> Result<TrialResult> {
    let target = match flags.get("--prefix-time") {
        Some(value) => session
            .quantum
            .decimal_tick(crate::number("--prefix-time", value)?)
            .filter(|&t| t > 0 && t < session.stop.0)
            .ok_or("--prefix-time must be a whole tick strictly inside the transient")?,
        None => session.stop.0.div_ceil(2),
    };
    let decks = trial.decks;
    let key = identity(
        session,
        &trial,
        flags,
        includes,
        target as f64 * session.quantum.seconds(),
    )?;
    let root = Path::new(
        flags
            .get("--incremental-dir")
            .map_or(".zams/cosim", String::as_str),
    );
    fs::create_dir_all(root)?;
    let path = root.join(format!("{key}.ckpt"));
    let stage = Scratch::in_dir(root)?;
    let pending = stage.0.join("prefix");
    let save = || Save {
        target,
        seconds: None,
        path: pending.clone(),
        wire: Default::default(),
    };
    // A private XWF2 and journal are needed even for scalar-only output.
    let private = || -> Result<output::Recordings> {
        let mut local = Flags::new();
        for (flag, file) in [("--wave-out", "wave"), ("--event-log", "events")] {
            local.insert(
                flag.to_owned(),
                stage
                    .0
                    .join(file)
                    .to_str()
                    .ok_or("invalid cache path")?
                    .to_owned(),
            );
        }
        let files = output::Recordings::new(&local, None, session.quantum, includes)?;
        files.check_decks(decks)?;
        Ok(files)
    };
    if recording.files.is_none() {
        session.check_wave_grid(decks)?;
        recording.files = Some(private()?);
    }
    let runner = session.prepare_sv(flags, includes)?;
    trial.key.clone_from(&key);
    if path.is_file() {
        match Replay::load(&path).and_then(|image| {
            image.check_identity(
                &key,
                trial
                    .circuit
                    .recording
                    .then_some(session.map.observe_sha256.as_str()),
            )?;
            recording
                .peer
                .as_ref()
                .unwrap()
                .verify(&image.cut)
                .map_err(|e| checkpoint::RestoreError::Diverged(e.to_string()))?;
            Ok(image)
        }) {
            Ok(image) => trial.replay = Some(image),
            Err(e) => {
                let _ = writeln!(std::io::stderr(), "incremental checkpoint rejected: {e}");
            }
        }
    }
    let mut hit = trial.replay.is_some();
    if !hit {
        recording.save = Some(save());
    }
    let result = match session.run(&runner, trial, Some(&mut recording)) {
        Err(e)
            if hit
                && matches!(
                    e.downcast_ref::<checkpoint::RestoreError>(),
                    Some(checkpoint::RestoreError::Diverged(_))
                ) =>
        {
            // Discard all partially installed latches, solver state and
            // staged output. The new exchange also starts a fresh peer.
            let _ = writeln!(
                std::io::stderr(),
                "incremental prefix diverged, running cold: {e}"
            );
            hit = false;
            let mut fresh = session.bind(decks, flags, true, 0)?;
            fresh.key = key;
            recording.save = Some(save());
            recording.profile = Some(Profile::new(flags.contains_key("--profile")));
            session.run(&runner, fresh, Some(&mut recording))?
        }
        result => result?,
    };
    let files = recording.files.unwrap();
    let verified = if flags.contains_key("--verify-cold") {
        let mut cold = CliRecording {
            peer: None,
            held_drive: false,
            requested: false,
            files: Some(private()?),
            save: None,
            profile: None,
            mode: RecordingMode::Verify,
        };
        let fresh = session.bind(decks, flags, false, 0)?;
        let reference = session.run(&runner, fresh, Some(&mut cold))?;
        if !matches_cold(&result, &reference, &files, cold.files.as_ref().unwrap())? {
            let message = "--verify-cold mismatch: verify_cold_0_ulp=false";
            if let Err(e) = fs::remove_file(&path) {
                if e.kind() != std::io::ErrorKind::NotFound {
                    return Err(format!("{message}, cannot remove {}: {e}", path.display()).into());
                }
            }
            return Err(message.into());
        }
        "true"
    } else {
        "null"
    };
    if !flags.contains_key("--no-wave") {
        files.publish()?;
    }
    crate::outcome::field("cache_hit", hit.to_string());
    crate::outcome::field("verify_cold_0_ulp", verified.to_owned());
    if !hit {
        fs::rename(pending, path).map_err(crate::outcome::output)?;
    }
    if let RecordingMode::Stage(Some(buffer)) = recording.mode {
        if crate::outcome::json() {
            std::io::stderr().write_all(&buffer)?;
        } else {
            crate::outcome::stdout().write_all(&buffer)?;
        }
    }
    let _ = writeln!(
        std::io::stderr(),
        "incremental cache_hit={hit} checkpoints_saved={} verify_cold_0_ulp={verified}",
        u8::from(!hit)
    );
    Ok(result)
}

#[test]
fn veryl_project_edits_invalidate_incremental_identity() -> Result<()> {
    let dir = Scratch::new()?;
    let manifest = dir.0.join("Veryl.toml");
    fs::write(&manifest, "[project]\nname = \"demo\"\n")?;
    let src = dir.0.join("src/nested");
    fs::create_dir_all(&src)?;
    let file = src.join("counter.veryl");
    for input in [&dir.0, &manifest] {
        let flags = Flags::from([
            ("--veryl".into(), input.display().to_string()),
            (
                "--digital-bin".into(),
                std::env::current_exe()?.display().to_string(),
            ),
            ("--top".into(), "counter".into()),
        ]);
        let controller = super::controller::resolve(&flags, &[], std::iter::empty())?.unwrap();
        assert_eq!(controller.backend, super::BackendId::Celox);
        let key = || {
            digital_identity(
                String::new(),
                &flags,
                &[],
                controller.veryl_manifest().as_deref(),
            )
        };
        fs::write(&file, "module counter {}")?;
        let before = key()?;
        fs::write(&file, "module counter { /* edit */ }")?;
        assert_ne!(before, key()?);
        fs::write(&file, "module counter {}")?;
        assert_eq!(before, key()?);
    }
    Ok(())
}
