use super::*;
use crate::deck::load_deck;
use crate::PS;
use std::process::Command;

#[path = "../../tests/support/executable.rs"]
mod executable;
#[path = "../../tests/support/xezim.rs"]
pub(super) mod xezim;

fn scripted_host(backend: DigitalBackend) -> Result<()> {
    let dir = Scratch::new()?;
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim");
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","nodes":["p","q"]}],"a2d":[{"port":"sense","node":"n"}]}}}"#,
    )?;
    let stop = SvTick(16);
    let wrapper = dir.0.join("harness.sv");
    let sv = harness(
        &map,
        "dut",
        &BTreeSet::new(),
        stop,
        Mode::Event.template(),
        Tick::Ps,
        map.sample_ps,
    );
    assert!(!sv.contains("wait (drives !== strobed_drives)"));
    assert!(sv.contains("while (drives === strobed_drives) @(drives);"));
    fs::write(&wrapper, sv)?;
    let runner = backend.prepare(
        dir,
        "zams_cosim_harness",
        &[&fixtures.join("event_dut.sv"), &wrapper],
        Some(BoundaryRun {
            vhdl: false,
            stop_fs: stop.0 * 1000,
            check_timescales: Vec::new(),
            include_args: Vec::new(),
            vpi: None,
        }),
    )?;
    let dir = Scratch::new()?;
    let peer = runner.command(&dir, false)?;
    let result = Command::new("python3")
        .arg(fixtures.join("reference_host.py"))
        .arg(peer.get_program())
        .args(peer.get_args())
        .envs(peer.get_envs().filter_map(|(k, v)| v.map(|v| (k, v))))
        .status()?;
    assert!(result.success(), "scripted host failed for {peer:?}");
    Ok(())
}

#[test]
fn scripted_host_icarus_and_cmd() -> Result<()> {
    scripted_host(DigitalBackend::Icarus("iverilog".into()))?;
    let dir = Scratch::new()?;
    let wrapper = dir.0.join("cmd");
    executable::write(
        &wrapper,
        "#!/bin/sh\nset -eu\niverilog -g2012 -o \"$0.vvp\" \"$@\"\nexec vvp -n \"$0.vvp\"\n",
    )?;
    scripted_host(DigitalBackend::Cmd(wrapper))
}

#[test]
fn scripted_host_xezim() -> Result<()> {
    if let Some(exe) = xezim::binary() {
        scripted_host(DigitalBackend::xezim(exe)?)?;
    }
    Ok(())
}

#[test]
fn xezim_udn_harness_defaults_to_portable_and_keeps_native_probe_separate() -> Result<()> {
    for (setting, sync, portable) in [
        ("", "sv", true),
        (r#""portable_udn":true,"#, "sv", true),
        (r#""portable_udn":false,"#, "sv", false),
        (r#""portable_udn":false,"#, "auto", false),
        (r#""portable_udn":false,"#, "vpi", true),
    ] {
        let map = Map::parse(&format!(
            r#"{{"schema_version":3,"structure":{{{setting}"ports":{{"io_udn":[{{"port":"pad","node":"pad"}}]}}}}}}"#
        ))?;
        map.backend
            .get_or_init(|| Backend::Sv(DigitalBackend::Xezim("xezim".into())));
        let flags = Flags::from([
            ("--digital-backend".into(), "xezim".into()),
            ("--sync".into(), sync.into()),
        ]);
        let session = Session::new(&flags, map, 4. * PS, Clock::from_flags(&flags)?)?;
        let sv = harness(
            &session.map,
            "dut",
            &BTreeSet::new(),
            session.stop,
            Mode::Event.template(),
            session.quantum,
            session.period,
        );
        assert_eq!(sv.contains(".__zams_norton_pad_0_v("), portable);
        assert_eq!(sv.contains("norton_net ee_pad_0;"), !portable);
        assert!(!sv.contains("norton_net canary"));
        assert!(!sv.contains("assign canary ="));
        assert!(sv.contains("while (watched === strobed_drives) @(watched);"));
        assert!(!sv.contains("wait (watched !== strobed_drives)"));
    }
    Ok(())
}

#[test]
fn early_real_open_does_not_authorize_drive_before_the_canary() -> Result<()> {
    let dir = Scratch::new()?;
    let source = dir.0.join("dut.sv");
    let netlist = dir.0.join("analog.sp");
    fs::write(
        &source,
        "import zams_norton_pkg::*; module dut(inout norton_net pad, input real xi);
         assign pad = norton_thv(1, xi, 1000.0); endmodule",
    )?;
    fs::write(
        &netlist,
        "pad\nVdd vdd 0 1\nVx x 0 0.6\nRp pad vdd 1k\n.tran 1p 4p\n.end\n",
    )?;
    let decks = [(String::new(), load_deck(&netlist, &Flags::new())?)];
    // Xezim resolves real inputs early. Neither backend may send a frame first.
    let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
    peers.extend(xezim::binary().map(|exe| ("xezim", exe)));
    for (backend, exe) in peers {
        let flags = Flags::from([
            ("--sync".into(), "sv".into()),
            ("--top".into(), "dut".into()),
            ("--sv".into(), source.display().to_string()),
            ("--digital-backend".into(), backend.into()),
            ("--digital-bin".into(), exe.display().to_string()),
        ]);
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
                "io_udn":[{"port":"pad","node":"pad"}],
                "a2d_real":[{"port":"xi","node":"x"}]}}}"#,
        )?;
        let session = Session::new(&flags, map, 4. * PS, Clock::from_flags(&flags)?)?;
        let design = session.inspect_sv(&flags, &[])?;
        assert_eq!(design.early_real, backend == "xezim");

        let peer = dir.0.join(backend);
        let sensed = dir.0.join(format!("{backend}.sense"));
        let offer = session.map.peer_offer(session.quantum);
        let tag = offer.split_once(' ').unwrap().0;
        executable::write(
            &peer,
            &format!(
                r#"#!/bin/sh
echo '{offer}'
read -r digest || exit 1
echo "{tag} $digest"
echo '{SV_TAG} 0'
read -r sense || exit 1
echo "$sense" > '{}'
echo '{SV_TAG} 0 0 0000000000000000 0000000000000000'
"#,
                sensed.display()
            ),
        )?;
        let runner = backend::peer(Scratch::new()?, peer, "dut", vec![], session.stop_fs())?;
        let trial = session.bind(&decks, &flags, false, 0)?;
        let err = session.run(&runner, trial, None).unwrap_err().to_string();
        assert!(
            err.contains("missing norton_net runtime canary")
                && err.contains("unexpected cosim frame"),
            "{err}"
        );
        assert!(!sensed.exists());
    }
    Ok(())
}

#[test]
fn vpi_quiet_renewals_and_nba_preemption() -> Result<()> {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim/event_dut.sv");
    let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
    peers.extend(xezim::binary().map(|exe| ("xezim", exe)));
    for (backend, exe) in peers {
        let flags = Flags::from([
            ("--sync".into(), "vpi".into()),
            ("--top".into(), "dut".into()),
            ("--sv".into(), source.to_str().unwrap().into()),
            ("--digital-backend".into(), backend.into()),
            ("--digital-bin".into(), exe.to_str().unwrap().into()),
        ]);
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","nodes":["p","q"]}],"a2d":[{"port":"sense","node":"n"}]}}}"#,
        )?;
        let runner = Session::new(&flags, map, 16. * PS, Clock::from_flags(&flags)?)?
            .prepare_sv(&flags, &[])?;
        // At 3 and 5 ps the private deadline and a DUT NBA coincide.
        // Only the quiet slots may produce RENEW, with no public OPEN.
        let mut script = [
            ("0", 0),
            ("0 xz", -5),
            ("1", 0),
            ("1 zz", -2),
            ("2 RENEW", -3),
            ("3", 0),
            ("3 zx", -5),
            ("5", 0),
            ("5 10", 10),
            ("10", 1),
            ("10 11", 16),
            ("12", 1),
            ("12 01", -14),
            ("14 RENEW", 16),
            ("16", 0),
            ("16 z1", 16),
        ]
        .into_iter();
        let mut banner = false;
        // Keep simulator stdout out of libtest's result line. VPI frames
        // arrive separately over the private socket.
        runner.exchange_wire_lines(true, false, 1024 * 1024, |output, reply| {
            let PeerOutput::Line(raw) = output else {
                return Err("SV output line exceeds 1 MiB".into());
            };
            let line = crate::digital::line_body(raw);
            if answer_layout(line, reply)? {
                return Ok(());
            }
            if !banner {
                assert_eq!(line, "ZAMS_COSIM_RENEW_V4");
                banner = true;
            } else {
                let (frame, answer) = script.next().ok_or("extra frame")?;
                if line != format!("ZAMS_COSIM {frame}") {
                    return Err(format!("{backend}: expected {frame}, got {line}").into());
                }
                writeln!(reply.as_mut().unwrap(), "{answer}")?;
                if script.len() == 0 {
                    reply.take();
                }
            }
            Ok(())
        })?;
        assert!(script.next().is_none());
    }
    Ok(())
}

#[test]
fn stateful_negotiation_retries_to_the_crossing_without_publishing_it() -> Result<()> {
    let dir = Scratch::new()?;
    let model = dir.0.join("mos4.osdi");
    let fixture =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2"])
        .arg(fixture)
        .arg("-o")
        .arg(&model)
        .arg("-lm")
        .status()?
        .success());
    let netlist = dir.0.join("ramp.sp");
    fs::write(&netlist, "Stateful ramp\nVdd vdd 0 1\nVr n 0 PWL(0 0 30p 1)\n.model m mos4\nM1 vdd 0 0 0 m stateful_mode=1\n.tran 0.1p 32p\n.end\n")?;
    let flags = BTreeMap::from([("--osdi".into(), model.to_str().unwrap().to_owned())]);
    let deck = load_deck(&netlist, &flags)?;
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"settings":{"high_ratio":0.51},"ports":{"a2d":[{"port":"sense","node":"n"}]}}}"#,
    )?;
    let stop = SvTick(32);
    let mut c = Circuit::new(
        vec![("", &deck, deck.transient_config()?)],
        &map,
        stop,
        Mode::Event,
        Tick::Ps,
        false,
        &flags,
    )?;
    assert_eq!(c.bridge.solver().speculation_depth(), 1);
    c.bridge.open(SvTick(0))?;
    c.bridge.seal(SvTick(0), PhysTime(0))?;
    assert!(matches!(
        c.bridge.negotiate(Some(stop), 0)?,
        Certification::Pending
    ));
    assert_eq!(c.reserve(stop, Cause::Stop, None)?.tick, 16);
    // An early digital arrival is still legal, and the preview is delivered once.
    assert!(open_sample(&mut c.bridge, PhysTime(0), SvTick(2), 0, &[0])?.is_empty());
    let got = open_sample(&mut c.bridge, PhysTime::at(SvTick(2)), SvTick(16), 0, &[0])?;
    assert_eq!(got.len(), 1);
    assert!((got[0].at.diff_sec(PhysTime(0), PS) / PS - 15.3).abs() < 1e-6);
    Ok(())
}

#[test]
fn failed_private_renewal_advances_past_the_peer_tick() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("future_failure.sp");
    fs::write(&path, "future domain error\nVdd vdd 0 1\nVgate gate 0 PWL(0 0 8p 0 9p 1)\nBout out 0 V=sqrt(0.5-v(gate))\nR1 out 0 1k\n.tran 0.5p 16p")?;
    let deck = load_deck(&path, &BTreeMap::new())?;
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"sense","node":"vdd"}]}}}"#,
    )?;
    let stop = SvTick(16);
    let mut c = Circuit::new(
        vec![("", &deck, deck.transient_config()?)],
        &map,
        stop,
        Mode::Event,
        Tick::Ps,
        false,
        &Flags::new(),
    )?;
    c.open(SvTick(0))?;
    c.seal(SvTick(0))?;
    let retry = c.reserve(stop, Cause::Stop, None)?;
    assert_eq!(retry.cause, Cause::Retry);
    assert!(retry.tick > 0 && retry.tick < stop.0);
    // Model a peer that already reached the rounded failure frontier.
    // Its public seal is still zero and the same lookahead still fails.
    let renewed = c.reserve(stop, Cause::Stop, Some((retry.tick, STEP_BUDGET)))?;
    assert_eq!(renewed.cause, Cause::Retry);
    assert_eq!(renewed.tick, retry.tick + 1);
    Ok(())
}

#[test]
fn quiet_islands_seal_in_dimension_budgeted_intervals() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("quiet.sp");
    fs::write(&path, "quiet island\nVdd vdd 0 1\n.tran 1p 256p")?;
    let deck = load_deck(&path, &BTreeMap::new())?;
    let mut config = deck.transient_config()?;
    config.adaptive = false;
    config.initial_step = PS;
    config.max_step = PS;
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"sense","node":"a.vdd"}]}}}"#,
    )?;
    let stop = SvTick(256);
    let mut circuit = Circuit::new(
        vec![("a", &deck, config.clone()), ("b", &deck, config)],
        &map,
        stop,
        Mode::Event,
        Tick::Ps,
        true,
        &Flags::new(),
    )?;
    // Exercise the wide-island reservation limit with inexpensive linear solves.
    circuit.step_budget = dense_step_budget([16_384, 32_768].into_iter())?;
    circuit.open(SvTick(0))?;
    circuit.seal(SvTick(0))?;
    while circuit.sealed < stop {
        let grant = circuit.reserve(stop, Cause::Stop, None)?;
        let tick = SvTick(grant.tick);
        assert!(tick > circuit.sealed);
        circuit.open(tick)?;
        let mut spans = 0;
        circuit
            .bridge
            .solver_mut()
            .seal_with_dense_groups(PhysTime::at(tick), |_, _| spans += 1)?;
        assert!(spans <= circuit.step_budget + 2, "{spans} dense spans");
        circuit.seal(tick)?;
    }
    Ok(())
}

#[test]
fn driver_reports_group_by_resolved_supply_pair() -> Result<()> {
    let dir = Scratch::new()?;
    let netlist = dir.0.join("rails.sp");
    fs::write(
        &netlist,
        "reports\nVdd dd 0 1.5\nVss ss 0 0.5\nRa a 0 1k\nRb b 0 1k\nRc c 0 1k\n.tran 1p 5p\n.end",
    )?;
    let deck = load_deck(&netlist, &BTreeMap::new())?;
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{
        "domains":{"full":{"vdd":"dd","vss":"0"},"shifted":{"vdd":"dd","vss":"ss"}},"ports":{
        "d2a":[{"port":"a","node":"a","domain":"full"},
               {"port":"b","node":"b","domain":"shifted"},
               {"port":"c","node":"c","vdd":"DD","vss":"GND"}]}}}"#,
    )?;
    let stop = SvTick(5);
    let mut circuit = Circuit::new(
        vec![("", &deck, deck.transient_config()?)],
        &map,
        stop,
        Mode::Event,
        Tick::Ps,
        false,
        &Flags::new(),
    )?;
    circuit.open(SvTick(0))?;
    circuit.seal(SvTick(0))?;
    circuit.open(stop)?;
    circuit.seal(stop)?;
    let reports = &circuit.bridge.solver().simulator().reports;
    assert_eq!(reports.len(), 2);
    assert_eq!(reports[&(0, 0)].rail_reference, 1.5);
    assert_eq!(reports[&(0, 1)].rail_reference, 1.);
    Ok(())
}

#[test]
fn scalar_trials_share_the_compiled_harness_and_start_with_fresh_latches() -> Result<()> {
    let dir = Scratch::new()?;
    let source = dir.0.join("dut.sv");
    let netlist = dir.0.join("analog.sp");
    fs::write(
        &netlist,
        "worker\nVdd vdd 0 1\nRpad pad 0 1000\n.tran 1p 4p\n.meas tran high max v(pad)",
    )?;
    let flags = BTreeMap::from([
        ("--sv".into(), source.to_str().unwrap().into()),
        ("--top".into(), "dut".into()),
        ("--digital-backend".into(), "icarus".into()),
        ("--probe".into(), "d(q),v(pad)".into()),
    ]);
    let mut backends = vec![flags];
    if let Some(bin) = xezim::binary() {
        let mut xe = backends[0].clone();
        xe.insert("--digital-backend".into(), "xezim".into());
        xe.insert("--digital-bin".into(), bin.to_str().unwrap().into());
        backends.push(xe);
    }
    for flags in backends {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"pad"}]}}}"#,
        )?;
        let session = Session::new(&flags, map, 4e-12, Clock::from_flags(&flags)?)?;
        fs::write(
            &source,
            "`timescale 1ps/1fs
module dut(output reg q);
initial begin
    $display(\"worker output\");
    q=0; #2 q=1; #2 q=0;
end endmodule",
        )?;
        let runner = session.prepare_sv(&flags, &[])?;
        fs::remove_file(&source)?;
        let run = || -> std::result::Result<_, String> {
            let deck = load_deck(&netlist, &BTreeMap::new()).map_err(|e| e.to_string())?;
            let decks = vec![(String::new(), deck)];
            let trial = session
                .bind(&decks, &flags, false, 0)
                .map_err(|e| e.to_string())?;
            session.run(&runner, trial, None).map_err(|e| e.to_string())
        };
        std::thread::scope(|scope| -> Result<()> {
            let worker = scope.spawn(run);
            let values = run()?;
            assert_eq!(values, worker.join().unwrap()?);
            assert_eq!(values.values[0].1, Some(0.));
            assert!(values.values[1].1.unwrap().abs() < 1e-9);
            assert!(values.values[2].1.unwrap() > 0.9);
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn split_real_edits_keep_the_eight_round_limit_at_one_physical_time() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("pad.sp");
    fs::write(&path, "Split port\nRpad pad 0 1\n.tran 0.1p 20p\n.end")?;
    let deck = load_deck(&path, &BTreeMap::new())?;
    for tr in [0, 4] {
        let map = Map::parse(&format!(
            r#"{{"schema_version":3,"structure":{{"ports":{{"io_real":[{{"node":"pad","v_out":"v","r_ohm":1,
            "v_in":"rx","delta_abs":0.1,"tr_ps":{tr}}}]}}}}}}"#
        ))?;
        let mut c = Circuit::new(
            vec![("", &deck, deck.transient_config()?)],
            &map,
            SvTick(20),
            Mode::Event,
            Tick::Ps,
            false,
            &Flags::new(),
        )?;
        let mut log = EventLog {
            pending: None,
            out: None,
            hash: zams_solve::FNV_OFFSET,
        };
        assert_eq!(
            c.sense_bits(&mut String::new()).unwrap_err().to_string(),
            "uninitialized RNM sense"
        );
        for value in c.rnm.values() {
            assert_eq!(value.unwrap_err().to_string(), "uninitialized RNM word");
        }
        let frame = |high| {
            if high {
                "0 3ff0000000000000"
            } else {
                "0 0000000000000000"
            }
        };
        // Reversing a four-ps ramp at every tick is physical progress.
        let limit_tick = if tr > 0 { 12 } else { 0 };
        for tick in 0..limit_tick {
            let at = SvTick(tick);
            let events = c.open(at)?;
            c.observe(&events, &mut log)?;
            c.drive(at, frame(tick % 2 == 1), &mut log)?;
            c.seal(at)?;
        }
        let tick = SvTick(limit_tick);
        let events = c.open(tick)?;
        c.observe(&events, &mut log)?;
        for round in 0..8 {
            let drive = frame(round % 2 == 1);
            let result = c.drive(tick, drive, &mut log)?;
            if tr > 0 {
                assert!(!result.deliver_next, "ramp start echoed a voltage");
            }
            // Resampling an identical electrical target spends no extra round.
            c.drive(tick, drive, &mut log)?;
        }
        let before = (
            c.generation,
            log.hash,
            c.rnm.values().collect::<Result<Vec<_>>>()?,
        );
        let err = c
            .drive(tick, frame(false), &mut log)
            .err()
            .expect("ninth changed stamp");
        assert!(err.to_string().contains("RNM-LOOP"), "{err}");
        assert_eq!(
            before,
            (
                c.generation,
                log.hash,
                c.rnm.values().collect::<Result<Vec<_>>>()?
            )
        );
        // The last accepted target can be repeated without spending a round.
        c.drive(tick, frame(true), &mut log)?;
        assert_eq!(before.1, log.hash);
    }
    Ok(())
}

#[test]
fn delayed_sffm_a2d_crosses_at_the_carrier_start() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("burst.sp");
    fs::write(
        &path,
        "burst\nVdd vdd 0 1\nVfm n 0 SFFM(0 1 1G 0 1M 100p 0 90)\nR1 n 0 1k\n.tran 20p 150p",
    )?;
    let deck = load_deck(&path, &Flags::new())?;
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"sense","node":"n"}]}}}"#,
    )?;
    let stop = SvTick(150);
    let mut c = Circuit::new(
        vec![("", &deck, deck.transient_config()?)],
        &map,
        stop,
        Mode::Event,
        Tick::Ps,
        false,
        &Flags::new(),
    )?;
    c.open(SvTick(0))?;
    c.seal(SvTick(0))?;
    let grant = c.reserve(stop, Cause::Stop, None)?;
    assert_eq!(grant.tick, 100);
    let events = c.open(SvTick(100))?;
    assert_eq!(events.len(), 1);
    assert_eq!(events[0].at, PhysTime::at(SvTick(100)));
    Ok(())
}

// Drive the real VPI socket and session without compiling a simulator shim.
fn vpi_peer(script: &str) -> Result<TrialResult> {
    run_socket_peer(
        script,
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","nodes":["p"]}]}}}"#,
        "event",
    )
}

fn run_socket_peer(script: &str, map: &str, mode: &str) -> Result<TrialResult> {
    socket_trials(script, map, mode)?()
}

fn socket_trials(script: &str, map: &str, mode: &str) -> Result<impl Fn() -> Result<TrialResult>> {
    let dir = Scratch::new()?;
    let path = dir.0.join("pad.sp");
    fs::write(&path, "pad\nVdd vdd 0 1\nR1 p 0 1k\n.tran 1p 128p\n.end\n")?;
    // The test supplies its own socket peer. Only discovery of the native
    // UDN backend needs a simulator executable.
    let probe = dir.0.join("version");
    executable::write(
        &probe,
        include_str!("../../tests/support/xezim_discovery.sh"),
    )?;
    let flags = Flags::from([
        ("--sync".into(), "vpi".into()),
        ("--mode".into(), mode.into()),
        ("--digital-backend".into(), "xezim".into()),
        ("--digital-bin".into(), probe.to_str().unwrap().into()),
        ("--max-step".into(), "1p".into()),
    ]);
    let decks = [(String::new(), load_deck(&path, &flags)?)];
    let map = Map::parse(map)?;
    let session = Session::new(&flags, map, 128. * PS, Clock::from_flags(&flags)?)?;
    let peer = dir.0.join("peer");
    let offer = session.map.peer_offer(session.quantum);
    executable::write(
        &peer,
        &format!(
            r#"#!/usr/bin/env python3
import os, socket
path = os.environ["ZAMS_VPI_SOCK"]
if path == "inherited":
    fd = 0
else:
    s = socket.socket(socket.AF_UNIX)
    s.connect(path)
    fd = s.fileno()
reader = os.fdopen(fd, "rb", closefd=False)
def check(ok):
    if not ok:
        raise AssertionError("unexpected VPI exchange")
banner = b"ZAMS_COSIM_RUNNER_V4\n"
sent=0
def send(data):
    global sent
    if sent<len(banner):
        chunk=data[:len(banner)-sent]
        check(os.write(fd,chunk)==len(chunk))
        data=data[len(chunk):]
        sent+=len(chunk)
        if sent==len(banner):
            import hashlib
            offer=b"{offer}"
            os.write(fd,offer+b"\n")
            digest=reader.readline()
            check(digest.strip()==hashlib.sha256(offer).hexdigest().encode())
            os.write(fd,b"ZAMS_COSIM_RUNNER_V4 "+digest)
    if data:
        check(os.write(fd, data) == len(data))
def request(body):
    send(b"ZAMS_COSIM " + body.encode() + b"\n")
    return int(reader.readline())
{script}
"#
        ),
    )?;
    let schema = session.vpi_schema();
    let runner = DigitalBackend::Cmd(peer).prepare(
        dir,
        "dut",
        &[],
        Some(BoundaryRun {
            vhdl: false,
            stop_fs: session.stop_fs(),
            check_timescales: vec![],
            include_args: vec![],
            vpi: Some((PathBuf::new(), schema)),
        }),
    )?;
    Ok(move || session.run(&runner, session.bind(&decks, &flags, false, 0)?, None))
}

#[test]
fn vpi_v1_slow_banner_leaves_a_full_first_frame_budget() -> Result<()> {
    // Each startup read makes progress, but the handshake as a whole
    // takes longer than the budget for a single post-banner frame.
    run_socket_peer(
        r#"
import time
send(b"ZAMS_")
time.sleep(2.6)
send(b"COSIM_RUNNER_")
time.sleep(2.6)
send(b"V4\nZAMS_COSIM 0\n")
check(reader.readline() == b"0\n")
check(request("0 1") == 0)
check(request("128") == 0)
check(request("128 0") == 0)
"#,
        r#"{"schema_version":3,"structure":{"sample_ps":128,"ports":{"d2a":[{"port":"d","node":"p"}]}}}"#,
        "sampled",
    )?;
    Ok(())
}

#[test]
fn vpi_v1_stalled_banner_is_a_peer_start_error() {
    let err = vpi_peer(
        r#"
send(b"ZAMS_COSIM_RUNNER_")
reader.read()
"#,
    )
    .unwrap_err();
    assert!(err.is::<PeerStartError>(), "{err}");
    assert!(
        err.to_string().contains("timed out waiting for VPI shim"),
        "{err}"
    );
}

#[test]
fn vpi_v1_trickling_open_times_out_before_newline() {
    let err = vpi_peer(
        r#"
import time
send(b"ZAMS_COSIM_RUNNER_V4\n")
for part in [b"ZAMS_", b"COSIM ", b"0"]:
    send(part)
    time.sleep(2)
# A reader that renews on partial progress will reach this malformed line.
send(b" invalid\n")
reader.read()
"#,
    )
    .unwrap_err();
    assert_eq!(
        err.downcast_ref::<std::io::Error>().unwrap().kind(),
        std::io::ErrorKind::TimedOut
    );
    assert_eq!(
        err.to_string(),
        "timed out waiting for complete VPI frame awaiting OPEN"
    );
}

const PRIVATE_GRANT: &str = r#"
send(b"ZAMS_COSIM_RUNNER_")
send(b"V4\nZAMS_COSIM_RENEW_V4\nZAMS_COSIM 0\n")
check(reader.readline() == b"0\n")
# Preempt the initial lookahead to trigger shorter private grants.
check(request("0 0") > 2)
check(request("2") == 0)
grant = request("2 1")
check(grant < -2)
tick = -grant
"#;

#[test]
fn vpi_v1_rejects_renew_before_private_deadline() {
    let err = vpi_peer(&format!("{PRIVATE_GRANT}request(f'{{tick - 1}} RENEW')")).unwrap_err();
    assert!(
        err.to_string().contains("unexpected private renewal"),
        "{err}"
    );
}

#[test]
fn vpi_v1_renew_then_open_in_same_slot() -> Result<()> {
    let renew = r#"
check(abs(request(f"{tick} RENEW")) > tick)
# A later delta can still make this a public slot.
while True:
    check(request(str(tick)) == 0)
    grant = request(f"{tick} 1")
    if tick == 128:
        check(grant == 128)
        break
    while grant < 0:
        grant = request(f"{-grant} RENEW")
    check(tick < grant <= 128)
    tick = grant
"#;
    vpi_peer(&format!("{PRIVATE_GRANT}{renew}"))?;
    Ok(())
}

#[test]
fn vpi_v1_rejects_bad_framing_and_out_of_phase_renewals() {
    // Wait for the OPEN reply so EOF cannot race the banner handshake.
    let err = vpi_peer(
        r#"
send(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM_RENEW_V4\n")
check(request("0") == 0)
send(b"ZAMS_COSIM 0 1")
"#,
    )
    .unwrap_err();
    assert!(err.to_string().contains("missing LF"), "{err}");

    for (bytes, why) in [
        (
            r"ZAMS_COSIM_RUNNER_V2\n",
            "invalid ZAMS_COSIM_RUNNER_V4 banner",
        ),
        (
            r"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM 0 RENEW\r\n",
            "invalid VPI frame",
        ),
        (
            r"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM_RENEW_V4\nZAMS_COSIM_RENEW_V4\n",
            "unexpected cosim renewal advertisement",
        ),
        (
            r"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM 0 RENEW\n",
            "unexpected private renewal",
        ),
        (
            r"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM_RENEW_V4\nZAMS_COSIM 0\nZAMS_COSIM 0 RENEW\n",
            "unexpected private renewal",
        ),
    ] {
        let err = vpi_peer(&format!("send(b'{bytes}')\nreader.read()")).unwrap_err();
        assert!(err.to_string().contains(why), "{bytes}: {err}");
    }
}

const PAD_MAP: &str = r#"{"schema_version":3,"structure":{"sample_ps":64,"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#;

#[test]
fn vpi_v1_sampled_pad_round_trips_fragmented_norton_words() -> Result<()> {
    use zams_solve::{NortonDriver, NortonNet};
    let pad = NortonNet::resolve(&[
        NortonDriver::Host(0.),
        NortonDriver::thv(Logic::High, 2., 1000.)?,
    ])?;
    let script = format!(
        r#"
import struct
def voltage():
    line = reader.readline()
    check(len(line) == 19 and line.startswith(b"0 ") and line.endswith(b"\n"))
    return struct.unpack(">d", bytes.fromhex(line[2:-1].decode()))[0]
send(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM 0\n")
check(voltage() == 0.)
drive = b"ZAMS_COSIM 0 0 {:016x} {:016x}\n"
for byte in drive:
    send(bytes([byte]))
check(reader.readline() == b"0\n")
send(b"ZAMS_COSIM 64\n")
check(abs(voltage() - 1.) < 1e-8)
# Release the DUT and pipeline the next OPEN behind the DRIVE.
send(b"ZAMS_COSIM 64 0 0000000000000000 0000000000000000\nZAMS_COSIM 128\n")
check(reader.readline() == b"0\n")
check(abs(voltage()) < 1e-8)
send(b"ZAMS_COSIM 128 0 0000000000000000 0000000000000000\n")
check(reader.readline() == b"0\n")
"#,
        pad.g.to_bits(),
        pad.j.to_bits()
    );
    run_socket_peer(&script, PAD_MAP, "sampled")?;
    Ok(())
}

#[test]
fn vpi_v1_sampled_socket_rejects_malformed_pad_frames() {
    for (payload, why) in [
        ("RENEW", "expected empty drive placeholder"),
        (
            "1 0000000000000000 0000000000000000",
            "expected empty drive placeholder",
        ),
        ("0 0000000000000000", "missing real word"),
        (
            "0 0000000000000000 000000000000000g",
            "expected 16 hexadecimal digits",
        ),
        ("0 0000000000000000 0000000000000000 0", "unexpected field"),
    ] {
        let script = format!(
            r#"
send(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM 0\n")
check(reader.readline().startswith(b"0 "))
send(b"ZAMS_COSIM 0 {payload}\n")
reader.read()
"#
        );
        let err = run_socket_peer(&script, PAD_MAP, "sampled").unwrap_err();
        assert!(err.to_string().contains(why), "{payload}: {err}");
    }
}

#[test]
fn vpi_v1_loopback_preserves_sampled_feedback_across_write_boundaries() -> Result<()> {
    let map = r#"{"schema_version":3,"structure":{"sample_ps":32,"ports":{"d2a":[{"port":"drive","node":"p"}],"a2d":[{"port":"sense","node":"p"}]}}}"#;
    let run = |fragmented: bool| {
        let script = format!(
            r#"
def transmit(data):
    if {fragmented}:
        for byte in data:
            send(bytes([byte]))
    else:
        send(data)

transmit(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM 0\n")
for tick in range(0, 129, 32):
    # The loaded pad reflects the preceding DRIVE. Invert its sense each slot.
    sense = reader.readline()
    check(sense == (b"1\n" if tick % 64 else b"0\n"))
    drive = 1 - int(sense)
    frames = f"ZAMS_COSIM {{tick}} {{drive}}\n"
    if tick < 128:
        frames += f"ZAMS_COSIM {{tick + 32}}\n"
    transmit(frames.encode())
    check(reader.readline() == b"0\n")
"#,
            fragmented = u8::from(fragmented)
        );
        run_socket_peer(&script, map, "sampled")
    };
    let combined = run(false)?;
    let fragmented = run(true)?;
    assert_eq!(combined.event_hash, fragmented.event_hash);
    assert_eq!(combined.trajectory_hash, fragmented.trajectory_hash);
    Ok(())
}

#[test]
fn vpi_v1_eof_before_final_ack_aborts_even_if_peer_stays_alive() {
    for (prefix, why) in [
        (
            r#"send(b"ZAMS_COSIM_RUNNER_")"#,
            "missing ZAMS_COSIM_RUNNER_V4 banner",
        ),
        (
            r#"send(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM_RENEW_V4\n")"#,
            "EOF awaiting OPEN",
        ),
        (
            r#"send(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM_RENEW_V4\n")
check(request("0") == 0)"#,
            "EOF awaiting DRIVE",
        ),
    ] {
        let script = format!("{prefix}\nos.close(fd)\nimport time\ntime.sleep(30)");
        let err = vpi_peer(&script).unwrap_err();
        assert!(err.to_string().contains(why), "{prefix}: {err}");
    }
}

#[test]
fn vpi_v1_rejects_out_of_order_and_trailing_frames() {
    let map = r#"{"schema_version":3,"structure":{"sample_ps":128,"ports":{"d2a":[{"port":"d","node":"p"}]}}}"#;
    for (frames, tail, why) in [
        ("0 1", "", "expected OPEN"),
        ("0|0", "", "expected DRIVE"),
        ("0|1 1", "", "expected DRIVE"),
        ("0|0 1|0", "", "expected OPEN"),
        ("0|0 1|128|128 0|128", "", "after final ACK"),
        ("0|0 1|128|128 0", "Z", "after final ACK"),
    ] {
        let script = format!(
            r#"
frames = b"".join(b"ZAMS_COSIM " + frame + b"\n" for frame in b"{frames}".split(b"|"))
send(b"ZAMS_COSIM_RUNNER_V4\n" + frames + b"{tail}")
# Close after the final four replies even if a trailing partial
# frame would otherwise leave both peers waiting for another byte.
reader.read(8)
"#
        );
        let err = run_socket_peer(&script, map, "sampled").unwrap_err();
        assert!(err.to_string().contains(why), "{frames}: {err}");
    }
}

#[test]
fn vpi_v1_event_preemption_is_independent_of_packet_boundaries() -> Result<()> {
    let map = r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"p"}],"a2d":[{"port":"a","node":"p"},{"port":"b","node":"p"}]}}}"#;
    let run = |chunk| {
        let script = format!(
            r#"
def transmit(data):
    for start in range(0, len(data), {chunk}):
        send(data[start:start+{chunk}])
transmit(b"ZAMS_COSIM_RUNNER_V4\nZAMS_COSIM_RENEW_V4\n")
tick = 0
previous = 0
while True:
    drive = 1 - previous if tick < 4 else 0
    transmit(f"ZAMS_COSIM {{tick}}\nZAMS_COSIM {{tick}} {{drive}}\n".encode())
    check(reader.readline() == (b"11\n" if previous else b"00\n"))
    previous = drive
    grant = int(reader.readline())
    if tick == 128:
        check(grant == tick)
        break
    while grant < 0:
        grant = request(f"{{-grant}} RENEW")
    check(tick < grant <= 128)
    tick = tick + 1 if tick < 4 else grant
"#
        );
        run_socket_peer(&script, map, "event")
    };
    let combined = run(1024)?;
    for chunk in [1, 7] {
        let split = run(chunk)?;
        assert_eq!(combined.event_hash, split.event_hash);
        assert_eq!(combined.trajectory_hash, split.trajectory_hash);
    }
    Ok(())
}

#[test]
fn vpi_v1_shim_rejects_short_or_whitespace_padded_real_replies() -> Result<()> {
    let dir = Scratch::new()?;
    let source = dir.0.join("dut.sv");
    fs::write(
        &source,
        "`timescale 1ps/1fs\nmodule dut(input [63:0] sense, output q); assign q = sense[0]; endmodule",
    )?;
    let flags = Flags::from([
        ("--sync".into(), "vpi".into()),
        ("--mode".into(), "sampled".into()),
        ("--top".into(), "dut".into()),
        ("--sv".into(), source.to_str().unwrap().into()),
        ("--digital-backend".into(), "icarus".into()),
        ("--digital-bin".into(), "iverilog".into()),
    ]);
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"a2d_real":[{"port":"sense","node":"p"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    )?;
    let session = Session::new(&flags, map, PS, Clock::from_flags(&flags)?)?;
    let runner = session.prepare_sv(&flags, &[])?;
    for word in [
        "0",
        "+000000000000000",
        " 0000000000000000",
        "\n0000000000000000",
    ] {
        let mut frames = Vec::new();
        let err = runner
            .exchange_wire_lines(true, false, 128, |output, reply| {
                let PeerOutput::Line(raw) = output else {
                    return Err("unexpected text".into());
                };
                if answer_layout(raw.trim_end(), reply)? {
                    return Ok(());
                }
                frames.push(raw.to_owned());
                if frames.len() > 1 {
                    return Err("shim accepted malformed reply".into());
                }
                // The host must reject malformed journal contents before
                // the shim can consume even a prefix of the bad sense vector.
                let answer = format!("0 {word}");
                session.send_replay_reply(reply.as_mut().unwrap(), &answer, 0, false)
            })
            .unwrap_err();
        assert_eq!(frames, ["ZAMS_COSIM 0\n"], "{word:?}");
        assert!(
            err.to_string().contains("16 hexadecimal digits"),
            "{word:?}: {err}"
        );
    }
    // Reuse the prepared image after all the failed sessions. The new child
    // must read fresh replies and deliver each updated bit in the same tick.
    let mut expected = [
        ("ZAMS_COSIM 0", "0 3FF0000000000001"),
        ("ZAMS_COSIM 0 1", "0"),
        ("ZAMS_COSIM 1", "0 8000000000000000"),
        ("ZAMS_COSIM 1 0", "0"),
    ]
    .into_iter();
    runner.exchange_lines(|line, reply| {
        if answer_layout(line, reply)? {
            return Ok(());
        }
        let (frame, answer) = expected.next().ok_or("extra frame")?;
        assert_eq!(line, frame);
        session.send_replay_reply(reply.as_mut().unwrap(), answer, 0, answer == "0")?;
        if expected.len() == 0 {
            reply.take();
        }
        Ok(())
    })?;
    assert!(expected.next().is_none());
    Ok(())
}

#[test]
fn vpi_merges_simultaneous_publications_by_slot_then_sequence() {
    use zams_api::{AmsDrive, AmsDriverHandle, AmsSignalId};
    let event = |time, part, slot, seq| AmsBoundaryEvent {
        at: PhysTime(time),
        part,
        slot,
        seq,
        generation: 0,
        driver: AmsDriverHandle {
            net: AmsSignalId(slot as usize),
            ordinal: 0,
        },
        drive: AmsDrive {
            value: Logic::High.value(),
            s0: 6,
            s1: 6,
        },
    };
    let a = vec![event(2, 0, 3, 1), event(2, 1, 1, 1)];
    let b = vec![event(1, 1, 2, 2), event(2, 0, 1, 3), event(2, 0, 1, 2)];
    for (mut events, batch) in [(a.clone(), b.clone()), (b, a)] {
        events.extend(batch);
        order_publications(&mut events);
        assert_eq!(
            events,
            [
                event(1, 1, 2, 2),
                event(2, 0, 1, 2),
                event(2, 0, 1, 3),
                event(2, 0, 3, 1),
                event(2, 1, 1, 1)
            ]
        );
    }
}

#[test]
fn frame_limit_includes_lf_and_distinguishes_partial_eof() -> Result<()> {
    // One drive bit makes UNSETTLED the longest legal payload.
    let prefix = r#"send(b"ZAMS_COSIM_RUNNER_V4\n")
check(request("0") == 0)
"#;
    for (suffix, why) in [
        (
            r#"send(b"ZAMS_COSIM " + b"0"*20 + b" UNSETTLED\n")
reader.read()"#,
            "COSIM-OSC",
        ),
        (
            r#"send(b"ZAMS_COSIM " + b"0"*21 + b" UNSETTLED\n")
reader.read()"#,
            "frame size limit",
        ),
        (r#"send(b"ZAMS_COSIM 0 1")"#, "missing LF"),
        ("", "EOF awaiting DRIVE"),
    ] {
        let err = vpi_peer(&format!("{prefix}{suffix}")).unwrap_err();
        assert!(err.to_string().contains(why), "{suffix}: {err}");
    }
    Ok(())
}

#[test]
fn vpi_v1_reuses_prepared_peer_after_timeout_and_truncation() -> Result<()> {
    let script = r#"
import time
with open(__file__ + ".runs", "ab") as runs:
    run = runs.tell()
    runs.write(b"x")
send(b"ZAMS_COSIM_RUNNER_V4\n")
check(request("0") == 0)
if run == 1:
    # Each fragment arrives inside the idle timeout. The full DRIVE
    # misses its budget and must never be applied or acknowledged.
    send(b"ZAMS_COSIM ")
    time.sleep(2.6)
    send(b"0 ")
    time.sleep(2.6)
    send(b"1\n")
    check(reader.readline() == b"")
elif run == 2:
    send(b"ZAMS_COSIM 0 ")
else:
    check(request("0 1") == 0)
    check(request("128") == 0)
    check(request("128 0") == 0)
"#;
    let run = socket_trials(
        script,
        r#"{"schema_version":3,"structure":{"sample_ps":128,"ports":{"d2a":[{"port":"d","node":"p"}]}}}"#,
        "sampled",
    )?;
    let cold = run()?;
    let timeout = run().unwrap_err();
    assert!(
        timeout.to_string().contains("timed out") && timeout.to_string().contains("DRIVE"),
        "{timeout}"
    );
    let eof = run().unwrap_err();
    assert!(eof.to_string().contains("missing LF"), "{eof}");
    let recovered = run()?;
    assert_eq!(cold.event_hash, recovered.event_hash);
    assert_eq!(cold.trajectory_hash, recovered.trajectory_hash);
    Ok(())
}

#[test]
fn vpi_v1_replay_rejects_bad_grants_before_writing_any_bytes() -> Result<()> {
    let flags = Flags::from([
        ("--sync".into(), "vpi".into()),
        ("--digital-backend".into(), "icarus".into()),
    ]);
    let map = Map::parse(
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"p"}]}}}"#,
    )?;
    let session = Session::new(&flags, map, 128. * PS, Clock::from_flags(&flags)?)?;
    let mut pipe = Vec::new();
    for bad in [
        "",
        "-",
        "+12",
        " 12",
        "12\r",
        "12\n0",
        "!12",
        "9",
        "-10",
        "-128",
        "129",
        "18446744073709551616",
    ] {
        assert!(
            session.send_replay_reply(&mut pipe, bad, 10, true).is_err(),
            "{bad:?}"
        );
        assert!(pipe.is_empty(), "{bad:?}");
    }
    session.send_replay_reply(&mut pipe, "-12", 10, true)?;
    session.send_replay_reply(&mut pipe, "128", 12, true)?;
    assert_eq!(pipe, b"-12\n128\n");
    Ok(())
}

fn answer_layout(line: &str, reply: &mut Option<Box<dyn std::io::Write>>) -> Result<bool> {
    if line.starts_with("ZAMS_COSIM_RUNNER_V4 07 ") {
        writeln!(reply.as_mut().unwrap(), "{}", layout_digest(line))?;
        return Ok(true);
    }
    Ok(line.starts_with("ZAMS_COSIM_RUNNER_V4 "))
}
