//! Free-running PSP103 oscillators with independent ngspice long-transient references.
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::{fmt::Write, fs, path::Path, process::Command};
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, Shooting},
    parse_spice_str, Config, Simulator,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn oscillator(root: &Path, lc: bool) -> String {
    let mut deck = format!(
        "PSP103 autonomous oscillator\n.include \"{}\"\n.option temp=27 reltol=1e-7 vntol=1e-9 abstol=1e-14\nVdd rail 0 1.2\nIk 0 x PWL(0 0 2p 0 3p 100u 15p 100u 16p 0)\n",
        root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod").display()
    );
    let gates: &[(&str, &str)] = if lc {
        // Differential tank with a cross-coupled CMOS pair and reverse-biased
        // junction varactors. Their common tuning rail sets the tank capacitance.
        deck.push_str("L1 x y 2n\nC1 x y 200f\nR1 x y 12k\nVtune tune 0 1.8\nDx x tune var\nDy y tune var\n.model var D(IS=1e-15 CJO=80f VJ=0.7 M=0.5)\n");
        &[("x", "y"), ("y", "x")]
    } else {
        &[("x", "z"), ("y", "x"), ("z", "y")]
    };
    let (wp, wn) = if lc { (8., 4.) } else { (1., 0.5) };
    for &(out, gate) in gates {
        writeln!(deck, "Np{out} {out} {gate} rail rail sg13g2_lv_pmos_psp w={wp}u l=0.13u nf=1 mult=1 as=3.4e-13 ad=3.4e-13 ps=2.68u pd=2.68u ngcon=2").unwrap();
        writeln!(deck, "Nn{out} {out} {gate} 0 0 sg13g2_lv_nmos_psp w={wn}u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2\nC{out} {out} 0 10f").unwrap();
    }
    writeln!(
        deck,
        ".control\npre_osdi {}",
        root.join("osdi/psp103.osdi").display()
    )
    .unwrap();
    deck
}

fn seeded(spice: &zams_solve::SpiceDeck, lc: bool) -> Result<(Simulator, AutonomousShooting)> {
    let circuit = unsafe { spice.build_circuit()? };
    let probe = circuit.node("x").unwrap();
    let mut sim = Simulator::new(
        circuit,
        Config {
            initial_step: 2e-12,
            max_step: 2e-12,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let cross = 0.6;
    let mut hits = Vec::new();

    while hits.len() < 6 {
        assert!(sim.time < 8e-9, "oscillator startup failed: {hits:?}");
        let (s, _) = sim.step(8e-9)?;
        if (!lc || s.start > 3e-9) && s.first[probe.0] < cross && s.last[probe.0] >= cross {
            hits.push(s.end);
        }
    }
    let cfg = AutonomousShooting {
        shooting: Shooting {
            period: 1.02 * (hits[5] - hits[4]),
            max_newton: 12,
            atol: 1e-9,
            rtol: 2e-7,
        },
        probe,
        v_cross: cross,
        min_swing: 0.25,
        intervals: 128,
        mesh_rtol: 1e-3,
    };
    Ok((sim, cfg))
}

fn gate(lc: bool) -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("OSDI oscillator gate skipped because the model bundle is unavailable");
        return Ok(());
    }
    let root = root.canonicalize()?;
    let deck = oscillator(&root, lc);
    let spice = parse_spice_str(&format!("{deck}.endc\n.end\n"), None)?;
    let (sim, cfg) = seeded(&spice, lc)?;
    let probe = cfg.probe;
    let cross = cfg.v_cross;
    let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
    assert!(orbit.newton_iterations > 0 && orbit.closure_error <= 1.);
    assert_eq!(orbit.samples().count(), 2 * cfg.intervals + 1);
    assert_eq!(orbit.samples().next().unwrap().1[probe.0], cross);

    if lc {
        let err = orbit.phase_diffusion().unwrap_err();
        assert!(err.to_string().contains("1/f"), "{err}");
    }

    // Measure 16 periods after at least 32 cycles of autonomous settling,
    // with a separate integrator, sparse solver and much finer time mesh.
    let estimate = cfg.shooting.period / 1.02;
    let h = estimate / 1024.;
    let stop = 60. * estimate;
    let reference_deck = format!("{deck}set numdgt=16\nset measdgt=16\ntran {h:e} {stop:e} 0 {h:e}\nmeas tran span trig v(x) val=0.6 rise=33 targ v(x) val=0.6 rise=49\nprint span\nquit\n.endc\n.end\n");
    let name = if lc { "lc_vco" } else { "ring" };
    let path = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("autonomous-{name}-{}.sp", std::process::id()));
    fs::write(&path, reference_deck)?;
    let ng = Command::new(root.join("bin/ngspice"))
        .current_dir(env!("CARGO_TARGET_TMPDIR"))
        .arg("-b")
        .arg(&path)
        .env("TMPDIR", env!("CARGO_TARGET_TMPDIR"))
        .output()?;
    fs::remove_file(path)?;
    let log = String::from_utf8_lossy(&ng.stdout);
    let span = log
        .lines()
        .rev()
        .find_map(|line| line.strip_prefix("span = ")?.trim().parse::<f64>().ok())
        .ok_or_else(|| {
            format!(
                "missing ngspice measurement: {log}\n{}",
                String::from_utf8_lossy(&ng.stderr)
            )
        })?;
    assert!(ng.status.success());
    let reference = 16. / span;
    let relative_error = (1. / (orbit.period * reference) - 1.).abs();
    eprintln!("{name}: shooting {:.9e} Hz, long transient {reference:.9e} Hz, relative frequency error {relative_error:.3e}",1./orbit.period);
    assert!(relative_error < 0.001);
    Ok(())
}

#[test]
fn psp103_ring() -> Result<()> {
    gate(false)
}

#[test]
fn psp103_lc_vco() -> Result<()> {
    gate(true)
}

#[test]
fn psp103_white_phase_diffusion_mesh_convergence() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("OSDI diffusion gate skipped because the model bundle is unavailable");
        return Ok(());
    }
    let deck = oscillator(&root.canonicalize()?, true);
    let mut spice = parse_spice_str(&format!("{deck}.endc\n.end\n"), None)?;
    // The flattened IHP geometry cards use the LW coefficients of the PSP
    // number/mobility fluctuation model. Leave all thermal noise active.
    for model in spice
        .models
        .values_mut()
        .filter(|m| m.model_type == "psp103va")
    {
        for (key, value) in &mut model.numeric {
            if matches!(
                key.as_str(),
                "nfalw" | "nfblw" | "nfclw" | "nfaedgelw" | "nfbedgelw" | "nfcedgelw"
            ) {
                *value = 0.;
            }
        }
    }
    let (sim, cfg) = seeded(&spice, true)?;
    let level = |intervals| -> Result<f64> {
        let orbit = AutonomousOrbit::shoot(&sim, AutonomousShooting { intervals, ..cfg })?;
        let noise = orbit.phase_diffusion()?;
        assert!(noise.c.is_finite() && noise.c > 0.);
        Ok(noise.l_dbc_per_hz(1e6)?)
    };
    let coarse = level(cfg.intervals)?;
    let fine = level(2 * cfg.intervals)?;
    eprintln!("PSP103 LC phase noise at 1 MHz, N {coarse:.6} dBc/Hz, 2N {fine:.6} dBc/Hz");
    assert!((coarse - fine).abs() <= 0.2, "{coarse} vs {fine}");
    Ok(())
}
