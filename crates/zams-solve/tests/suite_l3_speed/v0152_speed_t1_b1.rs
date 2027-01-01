#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
use std::time::Instant;
use zams_solve::{parse_spice_str, Result, Simulator};

struct Run {
    steps: u64,
    passes: u64,
    samples: Vec<f64>,
    digest: u64,
}

fn simulate(cards: &str, workers: usize) -> Result<Run> {
    let deck = parse_spice_str(cards, None)?;
    let stop = deck.tran.unwrap().1;
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    // SAFETY: fixtures use built-ins or the trusted test model bundle.
    let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)?;
    let out = sim.circuit.node("out").unwrap();
    let passes = |sim: &Simulator| {
        let t = sim.circuit.newton_timing();
        t.osdi_newton_evals + t.osdi_residual_evals
    };
    let initial = passes(&sim);
    let mut samples = vec![];
    let start = Instant::now();
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        while samples.len() <= 4000 {
            let time = stop * (samples.len() as f64 / 4000.);
            if time > step.end {
                break;
            }
            let v = step.node_at(out, (time - step.start) / (step.end - step.start));
            assert!(v.is_finite());
            samples.push(v);
        }
    }
    let run = Run {
        steps: sim.stats.accepted,
        passes: passes(&sim) - initial,
        samples,
        digest: sim.trajectory_digest().unwrap(),
    };
    eprintln!(
        "{workers}T {:?} {} steps {} passes {} hash {:x} range {:?} {:?}",
        start.elapsed(),
        run.steps,
        run.passes,
        sim.stats.rejection_reasons,
        run.digest,
        run.samples.iter().copied().reduce(f64::min),
        run.samples.iter().copied().reduce(f64::max)
    );
    Ok(run)
}

fn error(a: &Run, b: &Run) -> f64 {
    assert_eq!(a.samples.len(), 4001);
    assert_eq!(b.samples.len(), 4001);
    let max = a
        .samples
        .iter()
        .zip(&b.samples)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max);
    eprintln!("max error {:.9} mV", max * 1000.);
    max
}

fn model_path(name: &str) -> Option<String> {
    let path = osdi_dir::osdi_dir()
        .join("osdi")
        .join(format!("{name}.osdi"));
    if !path.is_file() {
        eprintln!("skipping optional model, missing {}", path.display());
        return None;
    }
    Some(path.to_string_lossy().replace('\\', "/"))
}

#[test]
fn periodic_internal_kcl() -> Result<()> {
    for (lib, model, pins) in [
        ("vbic_1p3", "vbic13_4t", "out b 0 0"),
        ("hicumL2", "hicumL2va", "out b 0 0 0"),
    ] {
        let Some(path) = model_path(lib) else {
            continue;
        };
        let deck = |opts: &str, h: &str| {
            format!(
                "* {lib} 5 GHz
.model dut {model}
N1 {pins} dut
Vcc vcc 0 1.5
Rload vcc out 1k
Cload out 0 1p
Vbase b 0 SIN(0.743 0.055 5G)
{opts}
.tran 10p 400p 0 {h}
.control
pre_osdi \"{path}\"
.endc
.end\n"
            )
        };
        eprintln!("{lib}");
        let a = simulate(&deck("", "10p"), 1)?;
        let cap = if lib == "vbic_1p3" { 400 } else { 300 };
        assert!((100..=cap).contains(&a.steps));
        for workers in [4, 20] {
            assert_eq!(a.digest, simulate(&deck("", "10p"), workers)?.digest);
        }
        let reference = simulate(&deck(".options reltol=1e-6", "0.1p"), 1)?;
        let limit = if lib == "vbic_1p3" { 0.0002 } else { 0.0005 };
        assert!(error(&a, &reference) < limit);
        // Track the trough in each cycle on the common 0.1 ps grid.
        let troughs = |run: &Run| {
            [0, 2000].map(|start| {
                (start..start + 2000)
                    .min_by(|&i, &j| run.samples[i].total_cmp(&run.samples[j]))
                    .unwrap() as i32
            })
        };
        let [x, y] = troughs(&a);
        let [u, v] = troughs(&reference);
        eprintln!("troughs {x} {y} vs {u} {v}");
        assert!((x - u).abs() <= 5 && (y - v).abs() <= 5 && ((y - x) - (v - u)).abs() <= 5);
    }
    Ok(())
}

struct ClassC {
    charges: [f64; 2],
    digest: u64,
    trace: Vec<[u64; 2]>,
    waveform: Vec<f64>,
}

fn class_c(cards: &str, workers: usize, options: &str, max_step: &str) -> Result<ClassC> {
    let cards = format!("{cards}\n{options}\n.tran 10n 4u 0 {max_step}\n.end");
    let deck = parse_spice_str(&cards, None)?;
    let (dt, stop) = deck.tran.unwrap();
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    // SAFETY: the model comes from the trusted OSDI test bundle.
    let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)?;
    let supply = sim.circuit.branch("vcc").unwrap();
    let out = sim.circuit.node("out").unwrap();
    let mut trace = Vec::new();
    let mut waveform = Vec::new();
    let mut charge = 0.;
    let mut printed = 0.;
    let mut sample = 1;
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        trace.push([step.end, step.last[out.0]].map(f64::to_bits));
        let h = step.end - step.start;
        charge -= 0.5 * (step.first[supply.0] + step.last[supply.0]) * h;
        // Also integrate on the 10 ns print grid.
        while sample <= 400 {
            let t = (dt * f64::from(sample)).min(stop);
            if t > step.end {
                break;
            }
            let u = (t - step.start) / h;
            printed += step.node_at(supply, u).abs() * dt;
            waveform.push(step.node_at(out, u));
            sample += 1;
        }
    }
    assert_eq!(sample, 401);
    Ok(ClassC {
        charges: [charge, printed],
        digest: sim.trajectory_digest().unwrap(),
        trace,
        waveform,
    })
}

fn check_class_c(cards: &str) -> Result<ClassC> {
    let run = class_c(cards, 1, "", "50n")?;
    for workers in [4, 20] {
        let parallel = class_c(cards, workers, "", "50n")?;
        assert_eq!(
            parallel.charges.map(f64::to_bits),
            run.charges.map(f64::to_bits)
        );
        assert_eq!(parallel.digest, run.digest);
    }
    let reference = class_c(cards, 1, ".options reltol=1e-6", "0.4n")?;
    let mut peak_error = 0_f64;
    for (v, target) in run.waveform.iter().zip(reference.waveform) {
        let error = (v / target - 1.).abs();
        assert!(error <= 0.001, "Class-C output {v} V vs {target} V");
        peak_error = peak_error.max(error);
    }
    eprintln!(
        "Class-C {} steps, 1T/4T/20T hash {:x}, peak relative voltage error {peak_error:e}",
        run.trace.len(),
        run.digest
    );
    for (charge, target) in run.charges.into_iter().zip(reference.charges) {
        let error = (charge / target - 1.).abs();
        eprintln!("Class-C supply charge {charge:e} C vs {target:e} C, relative error {error:e}");
        assert!(target > 0. && error <= 0.001);
    }
    Ok(run)
}

#[test]
fn class_c_vbic_supply_charge() -> Result<()> {
    let Some(path) = model_path("vbic_1p3") else {
        return Ok(());
    };
    // Linear access resistors leave the nonlinear current defect on
    // charge-free private rows during the narrow conduction pulses.
    let cards = format!(
        "* Class-C VBIC
.model dut vbic13_4t rcx=20 rci=20 rbx=20 rbi=20 re=5
N1 out b 0 0 dut
Vcc vcc 0 1.5
Rload vcc out 1k
Cl out 0 1n
Vbase b 0 SIN(-3 3.8 1meg)
.control
pre_osdi \"{path}\"
.endc"
    );
    check_class_c(&cards)?;
    Ok(())
}

#[test]
fn class_c_vbic_shared_rail() -> Result<()> {
    let (Some(vbic), Some(resistor)) = (model_path("vbic_1p3"), model_path("resistor")) else {
        return Ok(());
    };
    // Level shift the stage so the emitter shares a stiff 1.5 V rail.
    // An OSDI resistor contributes to native KCL even after passive load removal.
    let cards = format!(
        "* Class-C VBIC with shared emitter rail
.model dut vbic13_4t rcx=20 rci=20 rbx=20 rbi=20 re=5
N1 out b vdd vdd dut
Vdd vdd 0 1.5
Vcc vcc 0 3
Rload vcc out 1k
Cl out 0 1n
Vbase b 0 SIN(-1.5 3.8 1meg)
.control
pre_osdi \"{vbic}\"
pre_osdi \"{resistor}\"
.endc"
    );
    let alone = check_class_c(&cards)?;
    let loaded = check_class_c(&format!(
        "{cards}\n.model load va_res\nNload vdd 0 load r=15"
    ))?;
    assert_eq!(alone.trace.len(), loaded.trace.len());
    for (a, b) in alone.waveform.iter().zip(loaded.waveform) {
        assert!((a / b - 1.).abs() <= 0.001);
    }
    // Hold the 100 mA bias and matrix conditioning fixed. Moving the
    // load out of native KCL must preserve every step time and voltage.
    let passive = class_c(&format!("{cards}\nRpower vdd 0 15"), 1, "", "50n")?;
    assert_eq!(passive.trace.len(), loaded.trace.len());
    for (a, b) in passive.trace.iter().zip(loaded.trace) {
        assert_eq!(*a, b);
    }
    Ok(())
}

fn extracted_inverters(scale: f64) -> Option<String> {
    use std::fmt::Write;
    let path = model_path("bsim4_ecl")?;
    let mut deck = format!(
        "* BSIM4 chain, two distributed 512-section supply rails
.model ndev bsim4_ecl type=1 vth0=0.45 k1=0.53 k2=-0.0186
.model pdev bsim4_ecl type=-1 vth0=-0.45 k1=0.53 k2=-0.0186
Vdd dd 0 1.2
Vin in 0 PULSE(0 1.2 50p 100p 100p 400p 1n)
.tran 20p 3000p
.control
pre_osdi \"{path}\"
.endc
"
    );
    // Scale currents and capacitances together to preserve the rail
    // time constant while varying the absolute charge on each section.
    let load = 200. * scale;
    let cap = 10. * scale;
    let resistance = 1. / scale;
    for (i, (input, output)) in [("in", "d0"), ("d0", "out")].into_iter().enumerate() {
        writeln!(
            deck,
            "Mn{i} {output} {input} 0 0 ndev w=4u l=0.18u m={scale}
Mp{i} {output} {input} v{i} dd pdev w=8u l=0.18u m={scale}
Cload{i} {output} 0 {load}f"
        )
        .unwrap();
        let mut previous = "dd".to_string();
        for j in 0..512 {
            let node = if j == 511 {
                format!("v{i}")
            } else {
                format!("n{i}_{j}")
            };
            writeln!(
                deck,
                "R{i}_{j} {previous} {node} {resistance}\nC{i}_{j} {node} 0 {cap}f"
            )
            .unwrap();
            previous = node;
        }
    }
    Some(deck)
}

fn tight_inverters(deck: &str) -> Result<Run> {
    let tight = deck.replace(
        ".tran 20p 3000p",
        ".options reltol=1e-6\n.tran 20p 3000p 0 0.5p",
    );
    simulate(&tight, 1)
}

// Total Newton + residual assembly passes before charge control changes, excluding DC.
const SMALL_CHARGE_PASSES: u64 = 6440;

#[test]
fn cx_extracted_inverter_chain() -> Result<()> {
    for (scale, baseline) in [(1., 7320), (0.1, SMALL_CHARGE_PASSES)] {
        let Some(deck) = extracted_inverters(scale) else {
            return Ok(());
        };
        let a = simulate(&deck, 1)?;
        for workers in [4, 20] {
            assert_eq!(a.digest, simulate(&deck, workers)?.digest);
        }
        assert!(a.passes > 0 && a.passes * 7 <= baseline * 2);
        let reference = tight_inverters(&deck)?;
        assert!(a.samples.iter().any(|&v| v > 1.1));
        assert!(error(&a, &reference) <= 0.0015);
    }
    Ok(())
}

#[test]
fn tank_and_switch_kick_preserve_trajectory() -> Result<()> {
    // Canonical MNA trajectory digests cover every accepted state and time.
    for (deck, digest, limit) in [
        (
            "* lc
L1 out 0 1n
C1 out 0 1p
.ic v(out)=1
.tran 1p 2n uic
.end",
            0x09ddbdd5080aee4e,
            0.0051,
        ),
        (
            "* inductive kick
V1 dd 0 1
L1 dd out 1n
C1 out 0 1p
R1 out 0 100
Vg g 0 PULSE(1 0 100p 1p 1p 900p 2n)
S1 out 0 g 0 sw
.model sw sw(ron=10 roff=1e9 vt=0.5 vh=0.1)
.tran 1p 1n
.end",
            0xd353afe6dcfd3b6a,
            0.00062,
        ),
    ] {
        let a = simulate(deck, 1)?;
        if cfg!(all(
            target_os = "linux",
            target_arch = "x86_64",
            target_env = "gnu"
        )) {
            assert_eq!(a.digest, digest);
        }
        for workers in [4, 20] {
            assert_eq!(simulate(deck, workers)?.digest, a.digest);
        }
        let reference = simulate(
            &deck.replace(".tran 1p", ".options reltol=1e-6\n.tran 0.1p"),
            1,
        )?;
        assert!(error(&a, &reference) < limit);
    }
    Ok(())
}

#[test]
fn explicit_charge_floor_on_one_femtofarad_rail_sections() -> Result<()> {
    let Some(deck) = extracted_inverters(0.1) else {
        return Ok(());
    };
    let custom = simulate(&format!("{deck}.options chgtol=1e-14\n"), 1)?;
    let fast = format!("{deck}.options chgtol=1e-14 trtol=7\n");
    let a = simulate(&fast, 1)?;
    for workers in [4, 20] {
        assert_eq!(a.digest, simulate(&fast, workers)?.digest);
    }
    let reference = tight_inverters(&deck)?;
    for run in [&custom, &a] {
        assert!(run.passes > 0 && run.passes * 8 <= SMALL_CHARGE_PASSES);
        assert!(error(run, &reference) < 0.0025);
    }
    Ok(())
}

#[test]
fn chgtol_is_opt_in_and_mx_ignores_it() -> Result<()> {
    use zams_solve::ReducedPreset;
    let cards = "* tiny RC\nV1 in 0 pulse(0 1 1p 5p 5p 50p 120p)\nR1 in out 1k\nC1 out 0 1f\n.tran 1p 120p\n";
    let run = |option: &str, preset: Option<ReducedPreset>| -> Result<_> {
        let deck = parse_spice_str(&format!("{cards}{option}"), None)?;
        let mut cfg = deck.transient_config()?;
        cfg.reduced_newton = preset.is_some();
        cfg.reduced_step_control = preset.is_some();
        // SAFETY: this fixture contains only built-in devices.
        let mut circuit = unsafe { deck.build_circuit()? };
        circuit.set_reduced_preset(preset);
        let mut sim = Simulator::new(circuit, cfg, vec![], true)?;
        sim.advance(deck.tran.unwrap().1)?;
        Ok((sim.config.chgtol, sim.trajectory_digest().unwrap()))
    };
    for preset in [
        None,
        Some(ReducedPreset::Ax),
        Some(ReducedPreset::Mx {
            reference_max_step: 1e-12,
        }),
    ] {
        let normal = run("", preset)?;
        assert_eq!(normal.0, None);
        let explicit = run(".options chgtol=10f", preset)?;
        // Rev 3.1 retains an explicit charge tolerance for every preset,
        // including MX. Keep the historical test name for migration tracking.
        assert_eq!(explicit.0, Some(1e-14));
        assert_ne!(normal.1, explicit.1);
    }
    assert!(run(".options chgtol=-1", None).is_err());
    Ok(())
}
