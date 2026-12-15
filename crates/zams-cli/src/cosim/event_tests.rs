use super::*;
use crate::deck::load_deck;
use crate::PS;
use std::process::Command;

#[path = "../../tests/support/executable.rs"]
mod executable;
#[path = "../../tests/support/xezim.rs"]
mod xezim;

fn scripted_host(backend: DigitalBackend) -> Result<()> {
    let dir = Scratch::new()?;
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim");
    let map = Map::parse(
        r#"{"d2a":[{"port":"d","nodes":["p","q"]}],"a2d":[{"port":"sense","node":"n"}]}"#,
    )?;
    let stop = SvTick(16);
    let wrapper = dir.0.join("harness.sv");
    fs::write(
        &wrapper,
        harness(&map, "dut", stop, Mode::Event, Tick::Ps, map.sample_ps),
    )?;
    let runner = backend.prepare(
        dir,
        "zams_cosim_harness",
        &[&fixtures.join("event_dut.sv"), &wrapper],
        Some(BoundaryRun::Harness {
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
        scripted_host(DigitalBackend::Xezim(exe))?;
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
            ("--sv-backend".into(), backend.into()),
            ("--sv-bin".into(), exe.to_str().unwrap().into()),
        ]);
        let map = Map::parse(
            r#"{"d2a":[{"port":"d","nodes":["p","q"]}],"a2d":[{"port":"sense","node":"n"}]}"#,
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
            if !banner {
                assert_eq!(line, "ZAMS_COSIM_RENEW_V1");
                banner = true;
            } else {
                let (frame, answer) = script.next().ok_or("extra frame")?;
                if line != format!("ZAMS_COSIM {frame}") {
                    return Err(format!("{backend}: expected {frame}, got {line}").into());
                }
                writeln!(reply.as_mut().unwrap(), "{answer}")?;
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
    let map = Map::parse(r#"{"high_ratio":0.51,"a2d":[{"port":"sense","node":"n"}]}"#)?;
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
    let map = Map::parse(r#"{"a2d":[{"port":"sense","node":"vdd"}]}"#)?;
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
    let map = Map::parse(r#"{"a2d":[{"port":"sense","node":"a.vdd"}]}"#)?;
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
        r#"{
        "domains":{"full":{"vdd":"dd","vss":"0"},"shifted":{"vdd":"dd","vss":"ss"}},
        "d2a":[{"port":"a","node":"a","domain":"full"},
               {"port":"b","node":"b","domain":"shifted"},
               {"port":"c","node":"c","vdd":"DD","vss":"GND"}]}"#,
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
        ("--sv-backend".into(), "icarus".into()),
        ("--probe".into(), "d(q),v(pad)".into()),
    ]);
    let map = Map::parse(r#"{"d2a":[{"port":"q","node":"pad"}]}"#)?;
    let session = Session::new(&flags, map, 4e-12, Clock::from_flags(&flags)?)?;
    let mut backends = vec![flags];
    if let Some(bin) = xezim::binary() {
        let mut xe = backends[0].clone();
        xe.insert("--sv-backend".into(), "xezim".into());
        xe.insert("--sv-bin".into(), bin.to_str().unwrap().into());
        backends.push(xe);
    }
    for flags in backends {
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
            r#"{{"io_real":[{{"node":"pad","v_out":"v","r_ohm":1,
            "v_in":"rx","delta_abs":0.1,"tr_ps":{tr}}}]}}"#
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
            out: None,
            hash: zams_solve::FNV_OFFSET,
        };
        assert_eq!(
            c.sense_bits().unwrap_err().to_string(),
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
        let err = c
            .drive(tick, frame(false), &mut log)
            .err()
            .expect("ninth changed stamp");
        assert!(err.to_string().contains("RNM-LOOP"), "{err}");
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
    let map = Map::parse(r#"{"a2d":[{"port":"sense","node":"n"}]}"#)?;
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
