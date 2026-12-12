use super::*;
use std::{path::Path, process::Command};

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

// An exactly representable tick keeps the accepted crossing and its sampled
// voltage directly observable at tick 4 in both worker configurations.
const TICK: f64 = 1. / (1u64 << 33) as f64;
const PORT: u32 = 6;
const LOGIC: u32 = 7;

fn build(filter: &Path, workers: usize) -> Result<(AnalogSolverBridge, [Node; 4], NortonPortId)> {
    let root = osdi_dir::osdi_dir();
    let deck = parse_spice_str(
        &format!(
            "SG13G2 common source and VAMS low-pass
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
pre_osdi osdi/psp103.osdi
pre_osdi {}
Vdd dd 0 1.2
Vbias gate 0 0.65
Rd dd drain 1k
M1 drain gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
Vref ret 0 -0.25
.model filter bridge_lowpass
Nlow drain ret filtered filter
.end",
            filter.display()
        ),
        Some(&root),
    )?;
    // The two native libraries are the pinned PSP103 and our local test model.
    let mut c = unsafe { deck.circuit_builder()? };
    let [drain, ret, filtered, out, clock] =
        ["drain", "ret", "filtered", "out", "clock"].map(|s| c.node(s));
    // Distributed drain loads supply four independent Schur blocks per worker.
    for i in 0..80 {
        let load = c.node(&format!("load{i}"));
        c.resistor(drain, load, 1000. + f64::from(i));
        c.capacitor(load, GROUND, 1e-16);
    }
    c.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (8. * TICK, 1.)]));
    let port = c.norton_port_between_with_ramp(drain, ret, None, 0.1, 0., 4. * TICK)?;
    let id = c.transition_voltage(out, GROUND, 0., TICK, 2. * TICK, TICK)?;
    let receiver = |node, level| {
        cross(
            node,
            Threshold::Absolute {
                low: level,
                high: level,
            },
            1,
            LOGIC,
            driver(LOGIC),
        )
    };
    // @(cross(V(clock)-0.5,+1)) held = V(filtered,ret)
    // Both guards have exactly the same SV address, including driver identity.
    let mut sampler = receiver(clock, 0.5).vams_event(vams::EventKind::Rising, 0.)?;
    sampler.drive_transition_sampled_at(id, filtered, ret, None)?;
    assert!(!sampler.is_boundary_guard());
    let sim = Simulator::new(
        c.build()?,
        Config {
            adaptive: false,
            initial_step: TICK / 2.,
            max_step: TICK / 2.,
            backend: linear::Backend::Schur {
                border: vec![drain.0],
                num_workers: workers,
            },
            osdi_workers: workers,
            ..Default::default()
        },
        vec![sampler, receiver(out, 0.125)],
        true,
    )?;
    assert!(sim.boundary_guards().map(|g| g.pad).eq([out]));
    let mut b = AnalogSolverBridge::new(sim, TICK, 3)?;
    b.bind_norton_port(0, PORT, port, driver(PORT))?;
    b.set_speculation_depth(64);
    Ok((b, [drain, ret, filtered, out], port))
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn psp103_laplace_sampled_cross_floating_norton_replay() -> Result<()> {
    let filter = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("bridge-lowpass-{}.osdi", std::process::id()));
    let status = Command::new(osdi_dir::osdi_dir().join("bin/openvaf-r"))
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/bridge_lowpass.va"))
        .arg("-o")
        .arg(&filter)
        .status()
        .expect("compile VAMS low-pass");
    assert!(status.success());
    let at = |k| PhysTime::at(SvTick(k));
    let run = |workers, speculate, restore| -> Result<_> {
        let (mut b, nodes, port) = build(&filter, workers)?;
        let [drain, ret, filtered, out] = nodes;
        let mut events = b.open(SvTick(0))?;
        let mut mesh = Vec::new();
        let mut seals = Vec::new();
        let mut sample = 0.;
        let mut preview = None;
        for k in 1..=9 {
            if k == 2 {
                if speculate {
                    let PrefixSearch::Earliest(edge) = b.search_prefix_slice(at(9), &[1], 64)?
                    else {
                        panic!("expected a speculative output edge")
                    };
                    assert!(edge > at(5));
                    preview = Some(edge);
                }
                b.invalidate(1, &[PORT])?;
                events.extend(b.settle(
                    at(k),
                    1,
                    &[change(PORT, AmsValue::norton(0.0002, 0.0007))],
                )?);
                if speculate {
                    assert!(b.metrics().rollback_count > 0);
                }
            } else {
                let mut lower = b.pinned_time();
                loop {
                    match b.certify(lower, at(k), u64::from(k > 2), &[0, 1])? {
                        Certification::Earliest(batch) => {
                            lower = batch[0].at;
                            events.extend(batch);
                        }
                        Certification::Pending => continue,
                        Certification::Clear(_) => break,
                    }
                }
                events.extend(b.open(SvTick(k))?);
            }
            b.seal_with_mesh(at(k), 0, &nodes, |stamp, row| {
                mesh.push((stamp, row.iter().map(|v| v.to_bits()).collect::<Vec<_>>()));
            })?;
            let difference = |node| -> Result<f64> {
                Ok(b.voltage_at(at(k), node)? - b.voltage_at(at(k), ret)?)
            };
            if k == 4 {
                sample = difference(filtered)?;
                assert!(
                    (sample - difference(drain)?).abs() > 1e-3,
                    "filter must be in flight"
                );
            }
            let output = b.voltage_at(at(k), out)?;
            if k == 5 {
                assert_eq!(output, 0.);
            } else if k == 8 {
                assert_eq!(output.to_bits(), sample.to_bits());
                assert!((sample - difference(filtered)?).abs() > 1e-3);
            }
            let (v, i) = b.norton_port_readback(0, PORT)?.unwrap();
            let charge = b.norton_port_charge(0, port)?;
            seals.push((
                b.committed_trajectory_hash(),
                b.event_hash(),
                v.to_bits(),
                i.to_bits(),
                charge.to_bits(),
            ));
            if k == 9 {
                assert!(charge.abs() > 1e-15);
            }
            if restore && [3, 4, 6].contains(&k) {
                let image = b.checkpoint()?;
                assert!(image.as_bytes().starts_with(b"ZAMSBRCKP1"));
                b = build(&filter, workers)?.0;
                b.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
            }
        }
        let logic: Vec<_> = events.iter().filter(|e| e.slot == LOGIC).collect();
        assert_eq!(logic.len(), 1);
        assert_eq!(
            (
                logic[0].part,
                logic[0].driver,
                logic[0].seq,
                &logic[0].drive.value
            ),
            (1, driver(LOGIC), 1, &AmsValue::scalar_1())
        );
        assert!(logic[0].at > at(5) && logic[0].at < at(7));
        assert_ne!(preview, Some(logic[0].at));
        assert!(events.iter().any(|e| e.slot == PORT && e.at > at(2)));
        assert_eq!(events.len() as u64, b.metrics().a2d_events);
        assert_eq!(event_log_hash(&events), b.event_hash());
        Ok((mesh, seals, events))
    };
    let reference = run(1, false, false)?;
    for workers in [1, 20] {
        assert_eq!(run(workers, true, false)?, reference);
        assert_eq!(run(workers, true, true)?, reference);
    }
    Ok(())
}
