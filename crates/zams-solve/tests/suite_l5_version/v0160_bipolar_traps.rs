//! DC and small-signal references from ngspice 47 with the same OSDI cards.
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
use std::path::{Path, PathBuf};
use zams_solve::{linear::Backend, parse_spice_str, Circuit, Result, Simulator};

fn library(name: &str) -> Option<PathBuf> {
    let path = osdi_dir::osdi_dir()
        .join("osdi")
        .join(format!("{name}.osdi"));
    if !path.is_file() {
        eprintln!("skipping optional model {}", path.display());
        return None;
    }
    Some(path)
}

fn circuit(lib: &Path, model: &str, thermal: &str, params: &str, extra: &str) -> Result<Circuit> {
    let mut deck = parse_spice_str(
        &format!(
            "bipolar
.model dut {model}
N1 c b 0 0 {thermal} dut {params}
Vc c 0 1.2
Vb b 0 0.8 AC 1
{extra}
.end"
        ),
        None,
    )?;
    deck.libraries.push(lib.into());
    // SAFETY: only the trusted OSDI test bundle is loaded.
    unsafe { deck.build_circuit() }
}

fn current(c: &Circuit) -> Result<f64> {
    Ok(-c.dc(0., &Backend::Auto)?[c.branch("vc").unwrap().0])
}

fn near(x: f64, expected: f64) {
    assert!(
        (x - expected).abs() <= 1e-9 * expected.abs(),
        "{x:e} vs {expected:e}"
    );
}

#[test]
fn hicum_grounds_only_idle_thermal_pins() -> Result<()> {
    let Some(lib) = library("hicumL2") else {
        return Ok(());
    };
    for params in ["", "flsh=0 rth=200", "flsh=1 rth=0"] {
        let model = format!("hicumL2va {params}");
        for extra in ["", "Ct t 0 1p", "Rt t floating 1k", "N2 c b 0 0 t dut"] {
            let c = circuit(&lib, &model, "t", "", extra)?;
            let x = c.dc(0., &Backend::Auto)?;
            assert_eq!(x[c.node("t").unwrap().0], 0.);
            let count = if extra.starts_with("N2") { 2. } else { 1. };
            near(current(&c)?, count * 2.70724746505482e-3);
        }
        for extra in ["Vt t 0 3", "Vt hot 0 3\nRt hot t 1k"] {
            let c = circuit(&lib, &model, "t", "", extra)?;
            let x = c.dc(0., &Backend::Auto)?;
            near(x[c.node("t").unwrap().0], 3.);
        }
    }
    let c = circuit(&lib, "hicumL2va flsh=1 rth=200", "t", "", "")?;
    assert!(c.dc(0., &Backend::Auto)?[c.node("t").unwrap().0] > 0.);
    Ok(())
}

#[test]
fn excess_phase_and_nqs_match_ngspice_and_replay_bitwise() -> Result<()> {
    for (name, model, thermal, dc, re, im) in [
        (
            "vbic_1p3",
            "vbic13_4t td=2.8e-13",
            "",
            2.707837424168247e-3,
            -1.0467981720275933e-1,
            1.8414329552360608e-4,
        ),
        (
            "hicumL2",
            "hicumL2va flnqs=1",
            "0",
            2.70724746505482e-3,
            -1.0467166091869688e-1,
            1.049283765079325e-10,
        ),
    ] {
        let Some(lib) = library(name) else { continue };
        let c = circuit(&lib, model, thermal, "", "")?;
        near(current(&c)?, dc);
        let row = c.branch("vc").unwrap().0;
        let frequencies: Vec<_> = (1..=20).map(|i| f64::from(i) * 1e9).collect();
        let run = |workers| {
            c.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |p| p.x[row])
        };
        let serial = run(1)?;
        near(serial[0].re, re);
        assert!(
            (serial[0].im - im).abs() < 1e-9 * re.abs(),
            "{:?}",
            serial[0]
        );
        for workers in [4, 20] {
            for (a, b) in serial.iter().zip(run(workers)?) {
                assert_eq!(
                    [a.re, a.im].map(f64::to_bits),
                    [b.re, b.im].map(f64::to_bits)
                );
            }
        }
        // Cross the parallel OSDI evaluation threshold and share a
        // collector row so a change in reduction order is observable.
        let bank: String = (0..320)
            .map(|i| format!("N{i} out b 0 0 {thermal} dut\n"))
            .collect();
        let transient = |workers| -> Result<_> {
            let mut deck = parse_spice_str(
                &format!(
                    "bipolar transient
.model dut {model}
{bank}Vcc dd 0 1.5
R1 dd out 3.125
C1 out 0 320p
Vb b 0 PULSE(0.7 0.75 5p 10p 10p 30p 80p)
.tran 1p 30p
.end"
                ),
                None,
            )?;
            deck.libraries.push(lib.clone());
            let mut cfg = deck.transient_config()?;
            cfg.osdi_workers = workers;
            // SAFETY: the same trusted test model as the AC fixture.
            let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], true)?;
            let out = sim.circuit.node("out").unwrap();
            let mut trace = Vec::new();
            while sim.time < 30e-12 {
                sim.step(30e-12)?;
                trace.push([sim.time.to_bits(), sim.voltage(out).to_bits()]);
            }
            Ok((trace, sim.trajectory_digest().unwrap()))
        };
        let baseline = transient(1)?;
        for workers in [4, 20] {
            assert_eq!(baseline, transient(workers)?);
        }
    }
    Ok(())
}

#[test]
fn hicum_multiplier_scales_collector_current() -> Result<()> {
    let Some(lib) = library("hicumL2") else {
        return Ok(());
    };
    let single = circuit(&lib, "hicumL2va", "0", "", "")?;
    let four = circuit(&lib, "hicumL2va", "0", "m=4", "")?;
    near(current(&four)?, 4. * current(&single)?);
    Ok(())
}

#[test]
fn vbic_model_and_temperature_binding_without_a_pdk() -> Result<()> {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    let lib = native::build_dir().join("thermal.osdi");
    native::compile(&source, &lib, &["-DVBIC_TERMINAL_PROBE"]);
    // The fixture rejects a fifth native terminal. The solver can still
    // wire descriptor node 4 (dt) and replay the resulting setup.
    let c = circuit(&lib, "VBIC", "heat", "temp=310.15", "Vt heat 0 3")?;
    assert_eq!(c.osdi_model_info(0).unwrap().name, "vbic13_4t");
    let dt = c.node("heat").unwrap().0;
    let arena = c.osdi_probe_arena(0)?;
    assert_eq!(arena.scatter().external_node(4).unwrap() as usize, dt);
    near(c.dc(0., &Backend::Auto)?[dt], 3.);
    assert!(circuit(&lib, "vbic", "heat extra", "", "").is_err());
    circuit(&lib, "vbic", "", "temp=310.15", "")?;
    assert!(circuit(&lib, "vbic", "", "temp=0", "").is_err());
    Ok(())
}

#[test]
fn vbic_thermal_terminal_keeps_the_same_jacobian_and_opvars() -> Result<()> {
    let names = [
        "gm", "gpi", "go", "ft", "gmu", "gx", "vbe", "vbc", "ib", "ic", "cbe", "cbc", "cbep",
        "cbcp", "ie", "is", "vce", "beta", "cje", "cjc",
    ];
    let mut reference = None;
    // Optional builds of vbic_1p3.va use -DfiveTerminal or the module name vbic.
    for (name, descriptor) in [
        ("vbic_1p3", "vbic13_4t"),
        ("vbic13_5t", "vbic13_5t"),
        ("vbic_1p3_generic", "vbic"),
    ] {
        let Some(lib) = library(name) else { continue };
        let model = format!("{descriptor} rth=200 cth=3p td=2.8e-13 rcx=20 rci=20 rbx=20 rbi=20 re=5 vef=100 cje=5f cjc=3f tf=1p");
        let c = circuit(&lib, &model, "heat", "sw_et=1", "")?;
        assert_eq!(c.osdi_model_info(0).unwrap().name, descriptor);
        let x = c.dc(0., &Backend::Auto)?;
        let dt = c.node("heat").unwrap().0;
        near(x[dt], 0.4528098500441424);
        let (_, charge) = c.ac_jacobians(0., &x)?;
        near(charge.get(dt, dt), 3e-12);
        let fields = c
            .dc_opvars(0, &x, names)?
            .map(|v| v.expect("missing VBIC operating point"));
        for (field, expected) in fields.into_iter().zip(*reference.get_or_insert(fields)) {
            near(field, expected);
        }
        eprintln!(
            "{descriptor}: checked {} operating-point fields",
            fields.len()
        );
        // Intrinsic values reconstructed from the four-terminal stamps.
        // go differentiates transport current with respect to Vbci at fixed Vbei.
        for (field, expected) in fields.into_iter().zip([
            0.07235375505957417,
            0.0007213233515325981,
            -0.000016688656706566632,
            126342561789.81056,
        ]) {
            near(field, expected);
        }
    }
    Ok(())
}

#[test]
fn vbic_thermal_limiter_matches_ngspice() -> Result<()> {
    // Exercise both the standard build and the IHP -D__NGSPICE__
    // build (limitlog/1) when installed alongside it.
    for name in ["vbic_1p3", "vbic_1p3_ngspice"] {
        let Some(lib) = library(name) else { continue };
        let c = circuit(&lib, "vbic13_4t rth=200", "", "sw_et=1", "")?;
        near(current(&c)?, 2.803198532319584e-3);
    }
    Ok(())
}

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

#[test]
fn limitlog_registration_and_real_terminal_charge_are_checked_without_a_pdk(
) -> zams_osdi::Result<()> {
    use zams_osdi::{OsdiError, OsdiLibrary, ParamScope};
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_bipolar.c");
    for name in ["vbic", "vbic13_4t", "vbic13_5t", "hicumL2va"] {
        let path = native::build_dir().join("bipolar.osdi");
        native::compile(&source, &path, &[&format!("-DMODEL_NAME=\"{name}\"")]);
        // SAFETY: this test compiles only the in-tree analytic fixture.
        let lib = unsafe { OsdiLibrary::load(path)? };
        for fault in [0, 1] {
            let mut builder = lib.instance(name)?;
            builder.set_int_param(ParamScope::Instance, "fault", fault)?;
            let setup = builder.setup(300.15, &[0, 1, 2, 3], 4);
            if fault == 0 {
                setup?.purity_report().require_charge_conservation()?;
            } else {
                assert!(
                    matches!(setup, Err(OsdiError::QualificationFailed { reason, .. })
                    if reason.contains("nonconserving charge Jacobian column"))
                );
            }
        }
    }
    Ok(())
}
