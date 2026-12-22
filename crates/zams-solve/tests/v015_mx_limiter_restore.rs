//! Compare each accepted endpoint with an independent, uninterrupted MX run.
use std::{fs::File, process::Command};
use zams_solve::{
    incremental_cache::verify_cold_equivalence, AnalyticWaveform, Circuit, CircuitBuilder, Config,
    ErrPreset, Method, Mos1, MosType, ReducedPreset, Simulator, Source, GROUND,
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
    // The policy switches are latched once per process.
    if std::env::var("ZAMS_MX_LADDER_HYST").as_deref() == Ok("1")
        && std::env::var("ZAMS_MX_PROACTIVE_DAMP").as_deref() == Ok("1")
    {
        parity()?;
        return pending_damping();
    }
    assert!(Command::new(std::env::current_exe()?)
        .args(["--exact", "mx_ladder_limiter_disk_restore_zero_ulp"])
        .env("ZAMS_MX_LADDER_HYST", "1")
        .env("ZAMS_MX_PROACTIVE_DAMP", "1")
        .status()?
        .success());
    Ok(())
}

// The third Trap endpoint predicts a reversal. Losing the crossing on disk
// would try Trap once more and increment the ringing rejection count.
fn pending_damping() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 1.);
    b.capacitor(p, GROUND, 1.);
    b.ic(p, -1.9006);
    // Keep the RC node free of directly imposed sources so the solver
    // can apply its scalar decay predictor.
    let drive = b.node("drive");
    b.resistor(drive, GROUND, 1.);
    b.vccs(GROUND, p, drive, GROUND, 1.);
    // Center the sine and cosine at t=2 to sample 0.1, 1.1 and -0.9 A.
    let (sin, cos) = (std::f64::consts::TAU / 24.).sin_cos();
    let a = 1.5 / (1. - cos);
    for (offset, amplitude, phase) in [(1.1 - a, a, 60.), (0., -0.5 / sin, -30.)] {
        let wave =
            AnalyticWaveform::parse("sin", &[offset, amplitude, 1. / 24., 0., 0., phase], 1., 4.)?;
        b.current(GROUND, drive, Source::Analytic(wave));
    }
    let mut c = b.build()?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 1.,
    }));
    let cfg = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        initial_step: 1.,
        min_step: 1.,
        max_step: 1.,
        rtol: 2.5e-4,
        trtol: Some(1e6),
        ..Config::default()
    };
    let mut cold = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
    cold.step(1.)?;
    cold.config.min_step = 1e-12;
    for end in [2., 3.] {
        assert_eq!(cold.step(end)?.0.method, Method::SpiceTrap);
        assert_eq!(cold.time, end);
    }
    let mut bytes = Vec::new();
    cold.save_analog(&mut bytes)?;
    let (mut restored, _) =
        Simulator::from_analog_checkpoint(c, cold.config.clone(), false, &bytes[..])?;
    for sim in [&mut cold, &mut restored] {
        assert_eq!(sim.step(4.)?.0.method, Method::Gear2);
        assert_eq!(sim.stats.rejection_reasons.ringing, 0);
    }
    verify_cold_equivalence(&cold, &restored)?;
    Ok(())
}
