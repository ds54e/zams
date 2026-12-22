//! Compare accepted AX and MX endpoints with independent uninterrupted runs.
use std::{fs::File, process::Command};
use zams_solve::{
    incremental_cache::verify_cold_equivalence, Circuit, CircuitBuilder, Config, ErrPreset, Method,
    Mos1, MosType, ReducedPreset, Simulator, Source, GROUND,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const NS: f64 = 1e-9;
const END: f64 = 10. * NS;

fn circuit() -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [vdd, gate, out] = ["vdd", "gate", "out"].map(|name| b.node(name));
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    b.voltage(
        gate,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (3. * NS, 1.2),
            (6. * NS, 0.),
            (9. * NS, 1.2),
        ]),
    );
    b.resistor(vdd, out, 4e3);
    b.capacitor(out, GROUND, 80e-15);
    b.diode(out, GROUND, 1e-14, 0.026);
    let mut mos = Mos1::new(MosType::Nmos, out, gate, GROUND, GROUND);
    mos.kp = 2e-3;
    b.mos1(mos);
    let mut c = b.build()?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 0.125 * NS,
    }));
    c.tighten_initial_dc();
    Ok(c)
}

fn parity() -> Result<()> {
    let config = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        step_ladder: true,
        chord_depth: 2,
        errpreset: ErrPreset::Liberal,
        rtol: 2.5e-4,
        max_step: 0.25 * NS,
        initial_step: 0.01 * NS,
        ..Config::default()
    };
    let start = || -> Result<_> { Ok(Simulator::new(circuit()?, config.clone(), vec![], true)?) };
    let mut cold = start()?;
    let mut writer = start()?;
    let out = cold.circuit.node("out").unwrap();
    let mut low = cold.voltage(out);
    let mut high = low;
    while cold.time < 4.5 * NS {
        cold.step(END)?;
        writer.step(END)?;
        low = low.min(cold.voltage(out));
        high = high.max(cold.voltage(out));
    }
    assert!(high - low > 0.1);
    verify_cold_equivalence(&cold, &writer)?;
    let path = std::env::temp_dir().join(format!(
        "zams-mx-{}-{}.ckpt",
        std::process::id(),
        std::thread::current().name().unwrap()
    ));
    writer.save_analog(File::create_new(&path)?)?;
    drop(writer);
    let image = std::fs::read(&path)?;
    let tag = image.windows(8).position(|s| s == b"MXCTRL01").unwrap();
    let fix = |bytes: &mut Vec<u8>| {
        bytes.truncate(bytes.len() - 8);
        bytes.extend(zams_solve::fnv1a(zams_solve::FNV_OFFSET, bytes).to_le_bytes());
    };
    // A checksummed but nonfinite ladder word must not be installed.
    let mut bad = image.clone();
    let last_h = tag + 8 + 8 + 2;
    bad[last_h..last_h + 8].copy_from_slice(&f64::NAN.to_le_bytes());
    fix(&mut bad);
    let mut destination = start()?;
    assert!(destination.restart_analog(&bad[..]).is_err());
    assert_eq!(destination.time, 0.);
    // Untagged historical images end with the empty context and checksum.
    let mut legacy = image.clone();
    legacy.drain(tag..legacy.len() - 16);
    fix(&mut legacy);
    destination.restart_analog(&legacy[..])?;
    verify_cold_equivalence(&cold, &destination)?;
    let result = Simulator::from_analog_checkpoint(circuit()?, config, true, File::open(&path)?);
    std::fs::remove_file(path)?;
    let (mut restored, _) = result?;
    let mut round_trip = Vec::new();
    restored.save_analog(&mut round_trip)?;
    assert_eq!(round_trip, image);
    verify_cold_equivalence(&cold, &restored)?;
    let cut = cold.stats.accepted;
    while cold.time < END {
        let a = cold.step(END)?.0;
        let b = restored.step(END)?.0;
        assert_eq!(a.method, b.method);
        assert_eq!(a.end.to_bits(), b.end.to_bits());
        assert_eq!(cold.stats.rejected, restored.stats.rejected);
        assert_eq!(
            cold.stats.last_lte.to_bits(),
            restored.stats.last_lte.to_bits()
        );
        verify_cold_equivalence(&cold, &restored)?;
    }
    assert!(cold.stats.accepted > cut + 10);
    Ok(())
}

#[test]
fn mx_mos_diode_disk_restore_zero_ulp() -> Result<()> {
    parity()
}

#[test]
fn mx_ladder_limiter_disk_restore_zero_ulp() -> Result<()> {
    parity()?;
    pending_damping()
}

// Direct ringing detection retries the first crossing. Both branches
// must retain the second Gear interval across the disk boundary.
fn pending_damping() -> Result<()> {
    // For a source-free unit RC, the trapezoidal amplification factor
    // (2 RC - h)/(2 RC + h) is negative at h = 3. This forces a retry.
    let mut c = zams_solve::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 3.,
    }));
    let cfg = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        initial_step: 3.,
        min_step: 3.,
        max_step: 3.,
        rtol: 2.5e-4,
        trtol: Some(1e6),
        ..Config::default()
    };
    let mut cold = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
    cold.step(3.)?;
    cold.config.min_step = 1e-12;
    assert_eq!(cold.step(6.)?.0.method, Method::Gear2);
    assert_eq!(cold.stats.rejection_reasons.ringing, 1);
    let mut bytes = Vec::new();
    cold.save_analog(&mut bytes)?;
    let (mut restored, _) =
        Simulator::from_analog_checkpoint(c, cold.config.clone(), false, &bytes[..])?;
    for sim in [&mut cold, &mut restored] {
        assert_eq!(sim.step(9.)?.0.method, Method::Gear2);
        assert_eq!(sim.stats.damping_steps, 2);
    }
    verify_cold_equivalence(&cold, &restored)?;
    Ok(())
}

#[path = "../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod berkeley;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[test]
fn ax_rbodymod_disk_restore_zero_ulp() -> Result<()> {
    // Exercise the same native selection as "sim --preset ax". Libtest
    // accepts these arguments as positional filters after its terminator.
    if std::env::args().nth(1).as_deref() != Some("sim") {
        assert!(Command::new(std::env::current_exe()?)
            .args([
                "sim",
                "--exact",
                "--nocapture",
                "--",
                "--preset",
                "ax",
                "ax_rbodymod_disk_restore_zero_ulp"
            ])
            .status()?
            .success());
        return Ok(());
    }
    let Some(library) = berkeley::library() else {
        return Ok(());
    };
    const LANES: usize = 128;
    const H: f64 = 1. / (1u64 << 32) as f64;
    let bits = |sim: &Simulator| {
        let mut bits = vec![sim.time.to_bits(), sim.trajectory_hash];
        for values in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()]
            .into_iter()
            .chain((0..LANES).map(|i| sim.accepted_osdi_states(i).unwrap()))
        {
            bits.extend(values.iter().map(|v| v.to_bits()));
        }
        bits
    };
    let config = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        // Match the CLI AX preset, including its three Newton chords.
        chord_depth: 3,
        initial_step: H,
        max_step: H,
        ..Config::default()
    };
    // Six ramps straddle AX's 1 µV reuse radius. Exercise nine cuts per
    // ramp against a separate run that never exports or restores state.
    for excursion in [-2e-6, -0.9e-6, -0.1e-6, 0.1e-6, 0.9e-6, 2e-6] {
        let mut b = CircuitBuilder::new();
        // SAFETY: rebuilt from the digest-checked Berkeley BSIM4 4.8.3 sources.
        unsafe { b.load_osdi_library(&library)? };
        b.set_osdi_bypass(false);
        let [d, g] = ["d", "g"].map(|name| b.node(name));
        b.voltage(d, GROUND, Source::Dc(0.5));
        b.voltage(
            g,
            GROUND,
            Source::Pwl(vec![
                (0., 0.75),
                (5. * H, 0.75 + excursion),
                (6. * H, 0.8),
                (12. * H, 0.8 - excursion),
            ]),
        );
        for _ in 0..LANES {
            b.add_osdi_instance(
                "bsim4_ecl",
                &[("rbodymod".into(), 1.)],
                &[],
                &[("l".into(), 1e-6), ("w".into(), 1e-5)],
                &[d, g, GROUND, GROUND],
                27.,
            )?;
        }
        let mut circuit = b.build()?;
        circuit.set_reduced_preset(Some(ReducedPreset::Ax));
        let mut uninterrupted =
            Simulator::new(circuit.worker_clone()?, config.clone(), vec![], true)?;
        // Disk v2 binds the writer's worker count. Compare both the writer and
        // restarted workers to an independent single-thread trajectory.
        let parallel = Config {
            osdi_workers: 4,
            ..config.clone()
        };
        let mut writer = Simulator::new(circuit.worker_clone()?, parallel.clone(), vec![], true)?;
        let mut trace = Vec::new();
        let mut images = Vec::new();
        let stop = 16. * H;
        for step in 0..12 {
            uninterrupted.step(stop)?;
            trace.push(bits(&uninterrupted));
            if step < 9 {
                writer.step(stop)?;
                assert_eq!(bits(&writer), trace[step]);
                let mut bytes = Vec::new();
                writer.save_analog(&mut bytes)?;
                assert!(bytes.windows(8).any(|tag| tag == b"MXBYPAS1"));
                images.push(bytes);
            }
        }
        for (cut, image) in images.iter().enumerate() {
            let (mut restored, _) = Simulator::from_analog_checkpoint(
                circuit.worker_clone()?,
                parallel.clone(),
                true,
                &image[..],
            )?;
            let mut roundtrip = Vec::new();
            restored.save_analog(&mut roundtrip)?;
            assert!(roundtrip == *image, "ramp {excursion}, cut {cut}");
            for (index, expected) in trace.iter().enumerate().skip(cut) {
                if index > cut {
                    restored.step(stop)?;
                }
                assert!(
                    &bits(&restored) == expected,
                    "ramp {excursion}, cut {cut}, step {index}"
                );
            }
        }
    }
    Ok(())
}
