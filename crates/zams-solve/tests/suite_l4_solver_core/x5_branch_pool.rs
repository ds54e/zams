#[cfg(target_os = "linux")]
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

#[cfg(target_os = "linux")]
use std::time::Instant;
use zams_solve::*;

fn rc(r: f64, name: &str) -> Result<(Simulator, NortonPortId)> {
    let mut b = CircuitBuilder::new();
    let n = b.node(name);
    b.resistor(n, GROUND, r);
    b.capacitor(n, GROUND, 1e-12);
    let port = b.norton_port(n, None, 1e-4, 0.)?;
    let guard = SsE2l::new(
        n,
        Threshold::Absolute {
            low: 0.2,
            high: 0.3,
        },
        0,
        1,
        api::AmsDriverHandle {
            net: api::AmsSignalId(0),
            ordinal: 0,
        },
    );
    let mut s = Simulator::new(b.build()?, Config::default(), vec![guard], true)?;
    s.current_probes.push(CurrentProbe::new(n, GROUND, 1. / r));
    Ok((s, port))
}

#[test]
fn checkpoint_crosses_independent_builds_and_rejects_mismatches_atomically() -> Result<()> {
    let (mut original, port) = rc(1000., "out")?;
    original.set_norton_drive(port, 1e-3, 1e-3)?;
    original.advance(0.3e-9)?;
    let cp = original.checkpoint(&[1, 0])?;
    assert_eq!(cp.path_word(), &[1, 0]);
    assert!(cp.size_bytes() < 100 * 1024);
    let (mut other, _) = rc(1000., "out")?;
    other.resume(&cp)?;
    let (mut foreign, _) = rc(1001., "out")?;
    let bad = foreign.checkpoint(&[])?;
    assert_eq!(bad.layout_hash(), cp.layout_hash());
    assert_ne!(bad.static_params_hash(), cp.static_params_hash());
    assert!(foreign.resume(&cp).is_err());
    assert_eq!(foreign.time, 0.);
    let (mut different, _) = rc(1000., "other")?;
    assert_ne!(different.checkpoint(&[])?.layout_hash(), cp.layout_hash());
    assert!(different.resume(&cp).is_err());
    let events = original.advance(3e-9)?;
    let replay = other.advance(3e-9)?;
    assert!(!events.is_empty());
    assert_eq!(events.len(), replay.len());
    assert_eq!(events[0].time, replay[0].time);
    assert_eq!(original.trajectory_hash, other.trajectory_hash);
    assert_eq!(
        original.norton_port_charge(port),
        other.norton_port_charge(port)
    );
    assert_eq!(
        original.current_probes[0].charge,
        other.current_probes[0].charge
    );
    assert!(other.checkpoint(&vec![0; 100 * 1024]).is_err());
    Ok(())
}

#[test]
fn streamed_branches_match_cold_and_pool_survives_consumer_error() -> Result<()> {
    let (s, port) = rc(1000., "out")?;
    let cp = s.checkpoint(&[])?;
    let mut pool = BranchPool::new(&s, &cp, 4)?;
    let action = |s: &mut Simulator, j: usize| {
        s.set_norton_drive(port, 1e-3, j as f64 * 1e-4)?;
        s.advance(1e-9)?;
        Ok(s.trajectory_hash)
    };
    let draws = std::sync::atomic::AtomicUsize::new(0);
    let jobs = (0..1000).inspect(|_| {
        draws.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    });
    assert!(pool
        .run(&cp, jobs, action, |_, _| Err(
            api::AmsError::ProtocolViolation("stop".into())
        ))
        .is_err());
    assert!(draws.load(std::sync::atomic::Ordering::Relaxed) < 20);
    // An individual branch may change static integration settings. The next
    // job on this worker must still resume the original configuration.
    pool.run(
        &cp,
        0..16,
        |s, _| {
            assert_eq!(s.config.method, Method::TrBdf2);
            s.config.method = Method::BackwardEuler;
            s.guards.clear();
            Ok(())
        },
        |_, ()| Ok(()),
    )?;
    let mut results = vec![None; 32];
    pool.run(&cp, 0..32, action, |i, h| {
        assert!(results[i].replace(h).is_none());
        Ok(())
    })?;
    for (i, h) in results.into_iter().enumerate() {
        let (mut cold, _) = rc(1000., "out")?;
        assert_eq!(h, Some(action(&mut cold, i)?));
    }
    Ok(())
}

/// Run in release mode on an idle Linux host with the archived KT5 native model.
#[cfg(target_os = "linux")]
#[test]
#[ignore = "61-MOS 512-branch release performance gate"]
fn kt5_512_branch_gate() -> Result<()> {
    let deck = parse_spice_file(osdi_dir::osdi_dir().join("oracle/kt5/kt5_psp103_comp_dac.sp"))?;
    assert_eq!(
        deck.elements()
            .iter()
            .filter(|e| matches!(e.kind, 'n' | 'm'))
            .count(),
        61
    );
    let mut b = unsafe { deck.circuit_builder()? };
    let node = b.node("v_sh");
    // Apply a weak, ramped driver at one of 512 distinct onset times.
    let vdd = b.node("vdd");
    let mut stimulus = SsL2e::new(vdd, node, GROUND, 1e6, api::Coupling::Pin4);
    stimulus.transition = 40e-12;
    let driver = b.l2e(stimulus);
    let circuit = b.build()?;
    let cfg = deck.transient_config()?;
    let prefix = 0.2e-9;
    let mut template = Simulator::new(circuit.clone(), cfg.clone(), vec![], true)?;
    template.advance(prefix)?;
    let root = template.checkpoint(&[])?;
    let branch = |s: &mut Simulator, i: usize| {
        s.circuit
            .driver_mut(driver)
            .drive(prefix + i as f64 * 0.1e-12, Logic::High, 6, 6);
        s.advance(0.8e-9)?;
        Ok(s.trajectory_hash)
    };
    let run = |threads| -> Result<_> {
        let start = Instant::now();
        let mut pool = BranchPool::new(&template, &root, threads)?;
        let setup = start.elapsed().as_secs_f64();
        let mut hashes = vec![None; 512];
        pool.run(&root, 0..512, branch, |i, h| {
            assert!(hashes[i].replace(h).is_none());
            Ok(())
        })?;
        let elapsed = start.elapsed().as_secs_f64();
        eprintln!("{threads} worker(s), 512 branches: {elapsed:.3} s including {setup:.3} s setup");
        Ok((hashes, elapsed))
    };
    // Reinitialize the same circuit, including its source history, for every
    // reference branch. Check all 512 outputs independently of worker reuse.
    let start = Instant::now();
    let mut expected = Vec::with_capacity(512);
    for i in 0..512 {
        let mut cold = Simulator::new(circuit.worker_clone()?, cfg.clone(), vec![], true)?;
        cold.advance(prefix)?;
        expected.push(Some(branch(&mut cold, i)?));
    }
    let cold = start.elapsed().as_secs_f64();
    let mut serial = [0.; 5];
    let mut parallel = [0.; 5];
    for i in 0..5 {
        let order = if i % 2 == 0 { [1, 20] } else { [20, 1] };
        for threads in order {
            let (hashes, elapsed) = run(threads)?;
            assert_eq!(hashes, expected);
            if threads == 1 {
                serial[i] = elapsed;
            } else {
                parallel[i] = elapsed;
            }
        }
    }
    serial.sort_by(f64::total_cmp);
    parallel.sort_by(f64::total_cmp);
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let hwm: usize = status
        .lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    let speedup = serial[2] / parallel[2];
    eprintln!(
        "cold {cold:.3} s, median 1T {:.3} s, median 20T {:.3} s, cold-to-20T {:.2}x",
        serial[2],
        parallel[2],
        cold / parallel[2]
    );
    eprintln!(
        "61-MOS checkpoint {} bytes, VmHWM {hwm} KiB, 20T/1T speedup {speedup:.2}x",
        root.size_bytes()
    );
    assert!(hwm <= 4 * 1024 * 1024);
    assert!(speedup >= 12.);
    Ok(())
}
