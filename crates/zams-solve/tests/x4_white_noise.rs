use zams_solve::*;

#[path = "support/osdi_dir.rs"]
mod osdi_dir;

const H: f64 = 1. / (1_u64 << 30) as f64;
const R: f64 = 1024.;
const C: f64 = H / (2. * R);

// A zero-current device announces a tighter bound at selected prospective
// endpoints. The integrator must discard those completed SpiceTrap trials.
struct StepBound(Node);
impl DeviceEval for StepBound {
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(vec![])
    }
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.0)
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.clear(1);
        EvalFlags {
            bound_step: ((p.time / H) as u64 % 8 == 3).then_some(H / 2.),
            limited: false,
        }
    }
}

#[test]
fn resistor_equilibrium_through_rejected_trials() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.resistor(v, GROUND, R);
    b.capacitor(v, GROUND, C);
    b.device(Box::new(StepBound(v)));
    let cfg = Config {
        method: Method::SpiceTrap,
        white_noise_seed: Some(12345),
        initial_step: H,
        max_step: H,
        adaptive: true,
        // Isolate the deterministic device-bound rejections.
        trtol: Some(1e12),
        ..Config::default()
    };
    let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
    const N: usize = 131072;
    let mut sum = 0.;
    let mut squares = 0.;
    for i in 1..=N + 32 {
        sim.advance(i as f64 * H)?;
        if i > 32 {
            let v = sim.voltage(v);
            sum += v;
            squares += v * v;
        }
    }
    let variance = squares / N as f64 - (sum / N as f64).powi(2);
    let ratio = variance / (1.380649e-23 * 300.15 / C);
    println!(
        "RC variance / (kT/C) = {ratio:.7}, {} rejected steps",
        sim.stats.rejected
    );
    assert!(sim.stats.rejected >= N as u64 / 8);
    assert!((ratio - 1.).abs() <= 0.01);
    Ok(())
}

#[test]
#[ignore = "requires the PSP103 OSDI and ngspice toolchain"]
fn psp103_source_spectra_against_ngspice() {
    use zams_osdi::{abi, OsdiLibrary, ParamScope::*};
    let root = osdi_dir::osdi_dir();
    let library = root.join("osdi/psp103.osdi").canonicalize().unwrap();
    let lib = unsafe { OsdiLibrary::load(&library) }.unwrap();
    let mut b = lib.instance("PSP103VA").unwrap();
    b.set_param_numeric(Model, "swign", 1.).unwrap();
    b.set_param_numeric(Instance, "w", 1e-6).unwrap();
    b.set_param_numeric(Instance, "l", 0.13e-6).unwrap();
    let mut arena = b
        .setup(300.15, &[0, 1, abi::GROUND, abi::GROUND], 2)
        .unwrap();

    // At DC there is no current in the gate and substrate series resistors
    // for this card. Set the intrinsic biases explicitly.
    let mut v = vec![0.; arena.active_nodes()];
    for node in ["D", "G", "DI", "GP"] {
        let idx = arena.node_names().iter().position(|n| n == node).unwrap();
        v[arena.scatter().node_mapping[idx] as usize] = 1.;
    }
    let sample = arena.white_noise(&v, 0.).unwrap();
    assert_eq!(sample.sources.len(), 14);
    let source = |name| sample.sources.iter().find(|s| s.name == name).unwrap();
    let idid = source("idid").density;
    let igig = source("igig");
    let di = source("idid").rows[0].0;
    let gain = igig.rows.iter().find(|r| r.0 == di).unwrap().1;
    let projected = gain.powi(2) * igig.density;
    let c2 = sample.c_igid_squared.unwrap();
    assert!(c2 > 0. && c2 < 1.);

    let [oracle_idid, oracle_igig] = ngspice_psd(&root, &library, true);
    for (name, psd, oracle) in [
        ("idid", idid, oracle_idid),
        ("igig", projected, oracle_igig),
    ] {
        let error = (psd / oracle - 1.).abs();
        println!(
            "{name} PSD {psd:e}, ngspice {oracle:e}, relative error {error:.8}, c_igid² {c2:.6}"
        );
        assert!(error <= 0.02);
    }
    // SWIGN=0 isolates idid. With SWIGN=1 the same short-circuit drain
    // also measures the NOII transfer. These defaults disable gate leakage
    // and junction noise and collapse source and drain series resistances.
    let [idid_only, _] = ngspice_psd(&root, &library, false);
    for (swign, oracle, expected_c2) in [(0., idid_only, 0.), (1., oracle_idid + oracle_igig, c2)] {
        let (estimated, measured_c2) = transient_drain_psd(&library, swign);
        println!("SWIGN={swign} transient PSD {estimated:e}, ngspice {oracle:e}, max c_igid² {measured_c2:.6}");
        assert!((estimated / oracle - 1.).abs() <= 0.02);
        assert!((measured_c2 - expected_c2).abs() < 1e-8);
    }
}

fn transient_drain_psd(library: &std::path::Path, swign: f64) -> (f64, f64) {
    let mut b = CircuitBuilder::new();
    unsafe {
        b.load_osdi_library(library).unwrap();
    }
    let d = b.node("d");
    let g = b.node("g");
    let sense = b.voltage(d, GROUND, Source::Dc(1.));
    b.voltage(g, GROUND, Source::Dc(1.));
    b.add_osdi_instance(
        "PSP103VA",
        // This comparison isolates the white channel and induced gate spectra.
        // The default geometry model also has nonzero 1/f coefficients.
        &[
            ("swign".into(), swign),
            ("nfalw".into(), 0.),
            ("nfblw".into(), 0.),
            ("nfaedgelw".into(), 0.),
            ("nfbedgelw".into(), 0.),
        ],
        &[],
        &[("w".into(), 1e-6), ("l".into(), 0.13e-6)],
        &[d, g, GROUND, GROUND],
        27.,
    )
    .unwrap();
    let mut sim = Simulator::new(
        b.build().unwrap(),
        Config {
            method: Method::SpiceTrap,
            white_noise_seed: Some(42),
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )
    .unwrap();
    let dc = sim.voltage(sense);
    sim.step(H).unwrap();
    let mut squares = 0.;
    const SAMPLES: usize = 65536;
    for i in 1..=SAMPLES {
        let before = sim.voltage(sense);
        sim.step((i + 1) as f64 * H).unwrap();
        let mean_current = 0.5 * (before + sim.voltage(sense)) - dc;
        squares += mean_current.powi(2);
    }
    (
        2. * H * squares / SAMPLES as f64,
        sim.stats.max_c_igid_squared,
    )
}

// A 1-ohm transresistance senses the clamped drain current. ngspice
// reports source-resolved output amplitudes in V/sqrt(Hz).
fn ngspice_psd(root: &std::path::Path, library: &std::path::Path, induced_gate: bool) -> [f64; 2] {
    let path = std::env::temp_dir().join(format!("x4-psp-noise-{}.sp", std::process::id()));
    let flag = u8::from(induced_gate);
    let library = library.display();
    let deck = format!(
        "PSP103 white drain current
Vg g 0 dc 1 ac 1
Vdd vdd 0 dc 1
Vsense vdd d 0
Hout out 0 Vsense 1
Nmn d g 0 0 nch w=1u l=0.13u
.model nch PSP103VA swign={flag}
.control
pre_osdi {library}
noise v(out) Vg lin 2 1k 2k 1
setplot noise1
print onoise_nmn_idid[0] onoise_nmn_igig[0]
quit
.endc
.end
"
    );
    std::fs::write(&path, deck).unwrap();
    let out = std::process::Command::new(root.join("bin/ngspice"))
        .arg("-b")
        .arg(&path)
        .output()
        .unwrap();
    std::fs::remove_file(&path).unwrap();
    let log = String::from_utf8(out.stdout).unwrap();
    assert!(out.status.success(), "{log}");
    ["idid", "igig"].map(|name| {
        let label = format!("onoise_nmn_{name}[0] = ");
        let amplitude: f64 = log
            .lines()
            .find_map(|l| l.strip_prefix(&label))
            .unwrap()
            .parse()
            .unwrap();
        amplitude.powi(2)
    })
}

fn colored_resistor() -> Result<CircuitBuilder> {
    native_fixture(
        "../zams-osdi/tests/osdi_mock/mock_resistor.c",
        &["-DBAND_COLORED_PSD"],
    )
}

fn native_fixture(source: &str, flags: &[&str]) -> Result<CircuitBuilder> {
    use std::{path::Path, process::Command};
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let library = std::env::temp_dir().join(format!(
        "x4-native-{}-{}.osdi",
        std::process::id(),
        std::thread::current().name().unwrap()
    ));
    let mut cc = Command::new("cc");
    assert!(cc
        .args(flags)
        .args(["-O2", "-fPIC", "-shared", "-DVERSION_04", "-I"])
        .arg(root.join("../zams-osdi/tests/osdi_mock"))
        .arg(root.join(source))
        .arg("-o")
        .arg(&library)
        .status()
        .unwrap()
        .success());
    let mut b = CircuitBuilder::new();
    unsafe {
        b.load_osdi_library(&library)?;
    }
    std::fs::remove_file(library).unwrap();
    Ok(b)
}

// 512 bias-dependent native sources fill 64 noise evaluation chunks. Each
// worker count must reproduce every accepted state and the post-restore path.
#[test]
fn native_noise_replays_bit_exactly_across_workers() -> Result<()> {
    let mut b = native_fixture("tests/support/clock_noise.c", &["-DBIAS_WHITE"])?;
    let v = b.node("v");
    b.capacitor(v, GROUND, 1e-9);
    for _ in 0..512 {
        b.add_osdi_instance("clock_resistor", &[], &[], &[], &[v, GROUND], 27.)?;
    }
    let template = b.build()?;
    let mut reference = Vec::new();
    for workers in [1, 8, 64] {
        let mut sim = Simulator::new(
            template.worker_clone()?,
            Config {
                method: Method::SpiceTrap,
                white_noise_seed: Some(173),
                osdi_workers: workers,
                initial_step: H,
                max_step: H,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.step(H)?;
        let mark = sim.snapshot()?;
        let mut trace = Vec::new();
        for pass in 0..2 {
            let mut states = Vec::new();
            for i in 2..=12 {
                sim.step(i as f64 * H)?;
                states.push((sim.trajectory_hash, sim.voltage(v).to_bits()));
            }
            if pass == 0 {
                trace = states;
                sim.restore(&mark)?;
            } else {
                assert_eq!(trace, states);
            }
        }
        assert!(trace.iter().any(|s| s.1 != 0));
        if workers == 1 {
            reference = trace;
        } else {
            assert_eq!(reference, trace);
        }
    }
    Ok(())
}

#[test]
fn transient_white_noise_rejects_nonzero_osdi_flicker_without_retry() -> Result<()> {
    let mut b = colored_resistor()?;
    let v = b.node("v");
    // The mock's colored source is active only at 2 Hz, between the old probes.
    b.add_osdi_instance(
        "resistor",
        &[("resistance".into(), 2.)],
        &[],
        &[],
        &[v, GROUND],
        27.,
    )?;
    let config = Config {
        method: Method::SpiceTrap,
        white_noise_seed: None,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    sim.config.white_noise_seed = Some(42);
    let err = sim.advance(H).unwrap_err().to_string();
    assert!(
        err.contains("colored OSDI noise") && err.contains("1/f"),
        "{err}"
    );
    assert_eq!(sim.time, 0.);
    assert_eq!(sim.stats.rejected, 0);
    sim.config.white_noise_seed = None;
    sim.advance(H)?;
    Ok(())
}

#[test]
fn ito_variance_uses_the_left_bias_at_startup_and_on_later_steps() -> Result<()> {
    // The mock contributes conductance 1/1024 S and white PSD proportional
    // to 1+V². Equal seeds must give equal standardized charge increments
    // even while two different initial voltages decay through the resistor.
    let mut reference = Vec::new();
    for bias in [0., 2.] {
        let mut b = native_fixture("tests/support/clock_noise.c", &["-DBIAS_WHITE"])?;
        let v = b.node("v");
        let cap = H / 1024.;
        b.capacitor(v, GROUND, cap);
        b.ic(v, bias);
        b.add_osdi_instance("clock_resistor", &[], &[], &[], &[v, GROUND], 27.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::SpiceTrap,
                white_noise_seed: Some(7),
                initial_step: H,
                max_step: H,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        for step in 1..=8 {
            let left = sim.voltage(v);
            sim.step(step as f64 * H)?;
            let right = sim.voltage(v);
            let drift = if step == 1 {
                right
            } else {
                (left + right) * 0.5
            };
            let impulse = cap * (right - left) + H * drift / 1024.;
            let normalized = impulse / (0.5e-18 * H * (1. + left * left)).sqrt();
            if bias == 0. {
                reference.push(normalized);
            } else {
                assert!((reference[step - 1] - normalized).abs() < 1e-9);
            }
        }
    }
    Ok(())
}

#[test]
fn switch_transient_noise_matches_resistor_at_active_resistance() -> Result<()> {
    let first_sample = |on: bool, branch: bool, resistor: bool| -> Result<f64> {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        let switch = Switch {
            p: v,
            n: GROUND,
            control: None,
            on,
            ron: R,
            roff: 4. * R,
            threshold: 0.,
            hysteresis: 0.,
        };
        if resistor {
            b.resistor(v, GROUND, if on { R } else { 4. * R });
        } else if branch {
            b.branch_switch(switch);
        } else {
            b.switch(switch);
        }
        b.capacitor(v, GROUND, C);
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::SpiceTrap,
                white_noise_seed: Some(42),
                initial_step: H,
                max_step: H,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        sim.advance(H)?;
        Ok(sim.voltage(v))
    };
    for on in [true, false] {
        let reference = first_sample(on, false, true)?;
        assert_ne!(reference, 0.);
        for branch in [true, false] {
            assert!((first_sample(on, branch, false)? / reference - 1.).abs() < 1e-12);
        }
    }
    Ok(())
}

fn clock_noise_builder(initial_voltage: f64) -> Result<(CircuitBuilder, Node)> {
    let mut b = native_fixture("tests/support/clock_noise.c", &[])?;
    let v = b.node("v");
    b.capacitor(v, GROUND, H / 100.);
    b.ic(v, initial_voltage);
    // Twenty independent noise evaluation chunks, reduced in descriptor order.
    for _ in 0..160 {
        b.add_osdi_instance("clock_resistor", &[], &[], &[], &[v, GROUND], 27.)?;
    }
    Ok((b, v))
}

fn clock_noise_load(initial_voltage: f64) -> Result<(Circuit, Node)> {
    let (b, v) = clock_noise_builder(initial_voltage)?;
    Ok((b.build()?, v))
}

#[path = "x4_white_noise/clock.rs"]
mod clock;

#[path = "x4_white_noise/bridge.rs"]
mod bridge;
