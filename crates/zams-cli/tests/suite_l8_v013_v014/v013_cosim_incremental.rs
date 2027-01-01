#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    io::{BufRead, BufReader, Write},
    path::{Path, PathBuf},
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
};
use zams_api::SvTick;
use zams_solve::{
    incremental_cache::{
        verify_cold_equivalence, ControllerPrefix, DigitalCheckpointEnvelope, PrefixCacheStore,
        PrefixInputs, RunnerIdentity,
    },
    CircuitBuilder, Config, Simulator, Source, GROUND,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const PS: f64 = 1e-12;
const CUT: SvTick = SvTick(16);
const RTL: RunnerIdentity = RunnerIdentity {
    protocol_version: 3,
    design_id: b"builtin-dff-v1",
};

struct Dir(PathBuf);
impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// Exercise the exact shared Veryl/Celox standalone implementation using
// its source-free rising-edge Dff. No installed HDL compiler is required.
fn build_runner(dir: &Path) -> Result<PathBuf> {
    let manifest =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools/zams-cosim-runner-core/Cargo.toml");
    let output = Command::new(env!("CARGO"))
        .args(["build", "--offline", "--locked", "--manifest-path"])
        .arg(manifest)
        .arg("--target-dir")
        .arg(dir)
        .output()?;
    assert!(output.status.success(), "{output:?}");
    Ok(dir
        .join("debug")
        .join(zams_cli::env_compat::executable_path(
            "zams-cosim-runner-core",
        )))
}

/// Standalone Veryl/Celox wire framing. Only the transport sees hex, the
/// envelope and the controller adapter operate on opaque bytes.
mod runner_v1 {
    use std::io::{self, BufRead, Read, Write};

    const COMMAND: &[u8] = b"restore_state ";
    const MAX_HEX: usize = 64 * 1024 * 1024 - COMMAND.len();

    fn invalid() -> io::Error {
        io::Error::new(io::ErrorKind::InvalidData, "invalid RUNNER_V1 checkpoint")
    }

    pub fn save_state(input: &mut impl Write, output: &mut impl BufRead) -> io::Result<Vec<u8>> {
        input.write_all(b"save_state\n")?;
        input.flush()?;
        let mut line = Vec::new();
        output
            .take((MAX_HEX + 7) as u64)
            .read_until(b'\n', &mut line)?;
        let hex = line
            .strip_prefix(b"state ")
            .and_then(|s| s.strip_suffix(b"\n"))
            .filter(|s| {
                !s.is_empty() && s.len().is_multiple_of(2) && s.iter().all(u8::is_ascii_hexdigit)
            })
            .ok_or_else(invalid)?;
        hex.as_chunks::<2>()
            .0
            .iter()
            .map(|pair| {
                let digits = std::str::from_utf8(pair).map_err(|_| invalid())?;
                u8::from_str_radix(digits, 16).map_err(|_| invalid())
            })
            .collect()
    }

    /// Require the fresh peer to reproduce the settled `outputs` line at
    /// the cut. A successful pipe write alone cannot confirm acceptance.
    pub fn load_state(
        input: &mut impl Write,
        output: &mut impl BufRead,
        state: &[u8],
        expected_outputs: &str,
    ) -> io::Result<()> {
        if state.is_empty()
            || state.len() > MAX_HEX / 2
            || expected_outputs.split(' ').next() != Some("outputs")
            || expected_outputs.contains(['\r', '\n'])
        {
            return Err(invalid());
        }
        let mut command = Vec::with_capacity(COMMAND.len() + state.len() * 2 + 1);
        command.extend(COMMAND);
        for byte in state {
            write!(command, "{byte:02x}")?;
        }
        command.push(b'\n');
        input.write_all(&command)?;
        input.flush()?;
        let mut reply = Vec::new();
        output
            .take(expected_outputs.len() as u64 + 1)
            .read_until(b'\n', &mut reply)?;
        if reply.strip_suffix(b"\n") != Some(expected_outputs.as_bytes()) {
            return Err(invalid());
        }
        Ok(())
    }
}

struct Peer {
    child: Child,
    input: ChildStdin,
    output: BufReader<ChildStdout>,
}

impl Peer {
    fn new(bin: &Path) -> Result<Self> {
        let mut child = Command::new(bin)
            .args(["-s", "Dff", "--standalone"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()?;
        Ok(Self {
            input: child.stdin.take().unwrap(),
            output: BufReader::new(child.stdout.take().unwrap()),
            child,
        })
    }

    fn output(&mut self) -> Result<u8> {
        let mut line = String::new();
        self.output.read_line(&mut line)?;
        Ok(line
            .trim_end()
            .strip_prefix("outputs q=")
            .ok_or("missing Dff output")?
            .parse()?)
    }

    fn step(&mut self, clk: u8, d: u8) -> Result<u8> {
        writeln!(self.input, "step rst_n=1 clk={clk} d={d}")?;
        self.output()
    }

    fn save(&mut self) -> Result<Vec<u8>> {
        Ok(runner_v1::save_state(&mut self.input, &mut self.output)?)
    }

    fn restore(bin: &Path, state: &[u8], q: u8) -> Option<Self> {
        let mut peer = Self::new(bin).ok()?;
        runner_v1::load_state(
            &mut peer.input,
            &mut peer.output,
            state,
            &format!("outputs q={q}"),
        )
        .ok()?;
        (peer.save().ok()? == state).then_some(peer)
    }
}

impl Drop for Peer {
    fn drop(&mut self) {
        let _ = writeln!(self.input, "quit");
        let _ = self.child.wait();
    }
}

fn analog(q: u8, next: u8) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let (input, out) = (b.node("q"), b.node("out"));
    let volts = |code| f64::from(code) / 255.;
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (4. * PS, 0.),
            (5. * PS, volts(q)),
            (24. * PS, volts(q)),
            (25. * PS, volts(next)),
        ]),
    );
    b.resistor(input, out, 1e3);
    b.capacitor(out, GROUND, 4e-15);
    Ok(Simulator::new(
        b.build()?,
        Config {
            max_step: PS,
            initial_step: PS,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?)
}

fn prefix(peer: &mut Peer) -> Result<(u8, String)> {
    let start = peer.step(0, 42)?;
    let q = peer.step(1, 42)?;
    let held = peer.step(1, 17)?;
    assert_eq!((start, q, held), (0, 42, 42));
    Ok((q, format!("0.0000000000000000\td2a\tq\t{start}\n4.0000000000000000\td2a\tq\t{q}\n16.0000000000000000\ta2d\td\t17\n")))
}

fn tail(peer: &mut Peer, d: u8) -> Result<(u8, String)> {
    // Restoring q alone would lose the held high clock and create a false edge.
    assert_eq!(peer.step(1, d)?, 42);
    assert_eq!(peer.step(0, d)?, 42);
    let next = peer.step(1, d)?;
    assert_eq!(next, d);
    Ok((
        next,
        format!("20.0000000000000000\ta2d\td\t{d}\n24.0000000000000000\td2a\tq\t{next}\n"),
    ))
}

#[test]
fn runner_v1_round_trip_and_edited_tail_match_cold_at_zero_ulp() -> Result<()> {
    let dir = Dir(test_dir::create("zams-coupled"));
    let bin = build_runner(&dir.0)?;
    let store = PrefixCacheStore::new(dir.0.join("cache"), 2)?;
    let base = PrefixInputs::default();
    let mut original = Peer::new(&bin)?;
    let (q, journal) = prefix(&mut original)?;
    let state = original.save()?;
    assert_eq!(original.save()?, state);
    let (old_next, old_tail) = tail(&mut original, 7)?;
    let original_log = format!("{journal}{old_tail}");
    let mut sim = analog(q, old_next)?;
    sim.advance(CUT.0 as f64 * PS)?;
    let saved = ControllerPrefix::new(RTL, CUT, original_log.as_bytes())?;
    let key = saved.save_state(&store, &sim, &base, state.clone())?;
    let image = fs::read(store.entry_path(&key))?;
    assert_eq!(saved.save_state(&store, &sim, &base, state.clone())?, key);
    assert_eq!(fs::read(store.entry_path(&key))?, image);
    let envelope = store.get(&key).unwrap().digital.unwrap();
    assert_eq!(envelope.runner_state(), state);
    assert_eq!(envelope.events_sha256().len(), 64);

    let mut reference = Peer::new(&bin)?;
    let (cold_q, cold_log) = prefix(&mut reference)?;
    let (next, cold_tail) = tail(&mut reference, 190)?;
    let expected = format!("{cold_log}{cold_tail}");
    assert_ne!(expected, original_log);
    let mut cold = analog(cold_q, next)?;
    cold.advance(sim.time)?;
    let mut warm = analog(q, next)?;
    let edited = ControllerPrefix::new(RTL, CUT, expected.as_bytes())?;
    assert!(edited
        .load_state(&store, &mut warm, &base, |bytes| {
            Peer::restore(&bin, bytes, q ^ 1)
        })?
        .is_none());
    assert_eq!(warm.time, 0.);
    let (mut restored, log) = edited
        .load_state(&store, &mut warm, &base, |bytes| {
            Peer::restore(&bin, bytes, q)
        })?
        .expect("post-cut edit must hit");
    assert_eq!(restored.save()?, state);
    assert_eq!(log, journal.as_bytes());
    let (warm_next, warm_tail) = tail(&mut restored, 190)?;
    assert_eq!(warm_next, next);
    assert_eq!([log, warm_tail.as_bytes()].concat(), expected.as_bytes());
    assert_eq!(restored.save()?, reference.save()?);
    verify_cold_equivalence(&cold, &warm)?;
    while cold.time < 48. * PS {
        cold.step(48. * PS)?;
        warm.step(48. * PS)?;
        verify_cold_equivalence(&cold, &warm)?;
    }
    sim.advance(48. * PS)?;
    assert_ne!(
        sim.voltage(sim.circuit.node("out").unwrap()),
        warm.voltage(warm.circuit.node("out").unwrap())
    );
    Ok(())
}

#[test]
fn changed_rtl_or_prefix_misses_before_touching_either_peer() -> Result<()> {
    let dir = Dir(test_dir::create("zams-journal"));
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let base = PrefixInputs::default();
    let log = "4.0000000000000000\td2a\tq\t1\n16.0000000000000000\ta2d\td\t0\n";
    let mut sim = analog(1, 2)?;
    let prefix = ControllerPrefix::new(RTL, CUT, log.as_bytes())?;
    assert!(prefix.save_state(&store, &sim, &base, vec![1]).is_err());
    sim.advance(CUT.0 as f64 * PS)?;
    prefix.save_state(&store, &sim, &base, vec![0, 255])?;
    let mut warm = analog(1, 2)?;
    for (runner, events) in [
        (
            RunnerIdentity {
                design_id: b"changed-rtl",
                ..RTL
            },
            log.to_owned(),
        ),
        (RTL, log.replace("q\t1", "q\t0")),
        (RTL, log.replace("d\t0", "d\t1")),
        (RTL, log.replace("4.0000000000000000", "4.0000000000000001")),
    ] {
        let change = ControllerPrefix::new(runner, CUT, events.as_bytes())?;
        let result = change.load_state(&store, &mut warm, &base, |_| -> Option<()> {
            panic!("stale runner load")
        })?;
        assert!(result.is_none());
        assert_eq!(warm.time, 0.);
    }
    assert!(prefix
        .load_state(&store, &mut warm, &base, |_| None::<()>)?
        .is_none());
    assert_eq!(warm.time, 0.);
    let later = format!("{log}16.0000000000000001\ta2d\td\t1\n");
    let hit = ControllerPrefix::new(RTL, CUT, later.as_bytes())?;
    let (blob, journal) = hit
        .load_state(&store, &mut warm, &base, |bytes| Some(bytes.to_vec()))?
        .unwrap();
    assert_eq!(blob, [0, 255]);
    assert_eq!(journal, log.as_bytes());
    verify_cold_equivalence(&sim, &warm)?;
    for bad in [
        log.trim_end(),
        &log.repeat(2),
        "#tick_fs=0\n",
        "1.bad\td2a\tq\t1\n",
    ] {
        assert!(ControllerPrefix::new(RTL, CUT, bad.as_bytes()).is_err());
    }
    for bad in [
        "state \n",
        "state ff",
        "state 0\n",
        "state xy\n",
        "output 00\n",
    ] {
        assert!(runner_v1::save_state(&mut vec![], &mut bad.as_bytes()).is_err());
    }
    Ok(())
}

#[test]
fn v2_opaque_state_and_live_replay_bind_the_same_sub_ps_journal() -> Result<()> {
    let dir = Dir(test_dir::create("zams-v3"));
    let store = PrefixCacheStore::new(&dir.0, 1)?;
    let base = PrefixInputs::default();
    let runner = RunnerIdentity {
        protocol_version: 3,
        ..RTL
    };
    let cut = SvTick(160);
    let log = b"#tick_fs=100\n159.ffffffffffffffff\td2a\tq\t1\n160.0000000000000000\ta2d\td\t0\n";
    let edited = [log.as_slice(), b"160.0000000000000001\td2a\tq\t0\n"].concat();
    let state = vec![0xff, 0x00, 0x80, 0x0a];
    let mut sim = analog(1, 2)?;
    sim.advance(cut.0 as f64 * 1e-13)?;
    let key =
        ControllerPrefix::new(runner, cut, log)?.save_state(&store, &sim, &base, state.clone())?;
    let envelope = store.get(&key).unwrap().digital.unwrap();
    assert_eq!(envelope.protocol_version(), 3);
    let header = DigitalCheckpointEnvelope::replay_header(3, log.as_slice(), b"wire")?;
    assert_eq!(&header[16..80], envelope.events_sha256().as_bytes());
    let mut target = analog(1, 2)?;
    let hit = ControllerPrefix::new(runner, cut, &edited)?.load_state(
        &store,
        &mut target,
        &base,
        |bytes| Some(bytes.to_vec()),
    )?;
    assert_eq!(hit, Some((state, log.as_slice())));
    verify_cold_equivalence(&sim, &target)?;
    Ok(())
}

#[test]
fn live_controller_checkpoint_binds_the_sealed_journal() -> Result<()> {
    let dir = Dir(test_dir::create("zams-replay"));
    let run = |name: &str, flags: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir.0)
            .args([
                "cosim",
                "--netlist",
                "sar.cir",
                "--sv",
                "sar.sv",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "--digital-backend",
                "icarus",
                "--digital-bin",
                "iverilog",
                "--wave-out",
                &format!("{name}.zwf"),
                "--event-log",
                &format!("{name}.events"),
            ])
            .args(flags)
            .output()
    };
    let rtl = include_str!("../cosim/sar.sv");
    fs::write(dir.0.join("sar.sv"), rtl)?;
    fs::write(dir.0.join("sar.cir"), include_str!("../cosim/sar.cir"))?;
    fs::write(dir.0.join("map.json"), include_str!("../cosim/map.json"))?;
    let saved = run("saved", &["--save-at", "20ps", "--save-state", "cut"])?;
    assert!(saved.status.success(), "{saved:?}");
    let image = fs::read(dir.0.join("cut"))?;
    let tag = image.windows(4).position(|w| w == b"WIRE").unwrap();
    let event = image.windows(5).position(|w| w == b"\ta2d\t").unwrap();
    // Exercise the inner checks after recomputing the outer file digest.
    // The length prefix right before WIRE spans the digital envelope and state.
    let state_len = u64::from_le_bytes(image[tag - 8..tag].try_into().unwrap()) as usize;
    let last_state_byte = tag + state_len - 1;
    for offset in [event + 1, tag + 4, tag + 8, last_state_byte] {
        let mut damaged = image[..image.len() - 64].to_vec();
        damaged[offset] ^= 1;
        let path = dir.0.join("damaged");
        fs::write(&path, &damaged)?;
        damaged.extend(zams_osdi::OsdiLibrary::file_sha256(&path)?.as_bytes());
        fs::write(path, damaged)?;
        let bad = run("bad", &["--restart", "damaged"])?;
        assert!(!bad.status.success());
        assert!(
            String::from_utf8_lossy(&bad.stderr).contains("digital checkpoint"),
            "{bad:?}"
        );
    }
    fs::write(dir.0.join("sar.sv"), rtl.replace("2'b10", "2'b11"))?;
    let stale = run("stale", &["--restart", "cut"])?;
    assert!(!stale.status.success());
    assert!(String::from_utf8_lossy(&stale.stderr).contains("COSIM-RESTORE-DIVERGED"));

    fs::write(
        dir.0.join("sar.sv"),
        rtl.replace("trial[0] = cmp", "trial[0] = !cmp"),
    )?;
    let cold = run("cold", &[])?;
    let stale = run("stale-suffix", &["--restart", "cut"])?;
    assert_eq!(stale.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&stale.stderr).contains("project_sha256"));
    let saved = run("changed", &["--save-at", "20ps", "--save-state", "new-cut"])?;
    assert!(saved.status.success(), "{saved:?}");
    let warm = run("warm", &["--restart", "new-cut"])?;
    assert!(cold.status.success(), "{cold:?}");
    assert!(warm.status.success(), "{warm:?}");
    for ext in ["events", "zwf"] {
        let bytes = |name| fs::read(dir.0.join(format!("{name}.{ext}")));
        assert_ne!(bytes("saved")?, bytes("cold")?);
        assert_eq!(bytes("warm")?, bytes("cold")?);
    }
    Ok(())
}
