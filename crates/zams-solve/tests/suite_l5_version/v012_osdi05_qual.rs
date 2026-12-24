//! Solver qualification with locally compiled OSDI 0.5 devices. Only the
//! foundry matrix at the end needs an external model bundle.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::f64::consts::TAU;
use std::fmt::Write;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use zams_osdi::AbiVersion;
use zams_solve::{
    linear::Backend, parse_spice_str, Circuit, CircuitBuilder, Complex64, Config, Method,
    ReducedPreset, Result, Simulator, Source, SpiceDeck, GROUND,
};

const TEMPERATURES: [i32; 3] = [-40, 27, 125];
const GRID: [f64; 6] = [10., 1e3, 1e6, 1e8, 1e10, 1e12];

fn compat(flags: &[&str]) -> PathBuf {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c");
    let output = native::build_dir().join("compat.osdi");
    native::compile(&source, &output, flags);
    output
}

fn charged_resistor() -> &'static Path {
    static LIB: OnceLock<PathBuf> = OnceLock::new();
    LIB.get_or_init(|| compat(&["-DSTRIDE=400", "-DDIRECT_VALUES", "-DDIRECT_CHARGE"]))
}

fn circuit(deck: &SpiceDeck, workers: usize) -> Result<Circuit> {
    // SAFETY: decks below load only our C fixtures or the trusted OSDI bundle.
    let c = unsafe { deck.build_circuit()? };
    c.set_osdi_workers(workers);
    Ok(c)
}

fn close(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() <= 1e-9 * expected.abs(),
        "{got:e} vs {expected:e}"
    );
}

fn bits(values: &[f64]) -> Vec<u64> {
    assert!(values.iter().all(|x| x.is_finite()));
    values.iter().map(|x| x.to_bits()).collect()
}

// Report the first divergent word instead of dumping thousands of samples.
fn same_trace(expected: &[u64], actual: &[u64], case: &str) {
    assert_eq!(expected.len(), actual.len(), "{case} trace length");
    for (i, (a, b)) in expected.iter().zip(actual).enumerate() {
        assert_eq!(a, b, "{case} at word {i}: {a:#018x} vs {b:#018x}");
    }
}

#[test]
fn dc_ac_and_noise_match_analytic_temperature_corner_matrix_1t_4t_zero_ulp() -> Result<()> {
    let thermal = compat(&["-DTHERMAL_NOII"]);
    for temp in TEMPERATURES {
        for (corner, r) in [("ss", 2.), ("tt", 1.), ("ff", 0.5)] {
            let mut deck = parse_spice_str(
                &format!(
                    "parallel thermal flow and charged resistor
.options temp={temp}
.model hot PSP103_mock
.model load resistor_2 r={r}
Idrive 0 out DC 1 AC 1
Nthermal out 0 hot
Nload out 0 load"
                ),
                None,
            )?;
            assert!(deck.libraries.is_empty());
            deck.libraries
                .extend([thermal.clone(), charged_resistor().to_owned()]);
            let run = |workers| -> Result<_> {
                let c = circuit(&deck, workers)?;
                for i in 0..2 {
                    assert_eq!(c.osdi_model_info(i).unwrap().version, AbiVersion::V0_5);
                }
                let out = c.node("out").unwrap();
                let g = 2. + 1. / r;
                let v = 1. / g;
                let dc = c.dc(0., &Backend::Sparse)?;
                close(dc[out.0], v);
                let charge = c.charges_at(0., &dc)?;
                close(charge[out.0], v * 1e-12);
                let mut trace = bits(&dc);
                trace.extend(bits(&charge));
                let ac = c.map_ac_frequencies(&GRID, None, workers, &Backend::Sparse, |p| p)?;
                let noise = c.noise_sweep_with_workers(
                    &GRID,
                    (out, GROUND),
                    "idrive",
                    workers,
                    &Backend::Sparse,
                )?;
                assert_eq!(ac.len(), GRID.len());
                assert_eq!(noise.len(), GRID.len());
                for ((p, n), hz) in ac.iter().zip(noise).zip(GRID) {
                    assert_eq!(p.frequency_hz, hz);
                    assert_eq!(n.frequency_hz, hz);
                    let b = TAU * hz * 1e-12;
                    let denom = g * g + b * b;
                    close(p.x[out.0].re, g / denom);
                    close(p.x[out.0].im, -b / denom);
                    // The internal half-unit flow diagonal doubles the noise
                    // current. Its power adds to a direct source of twice 4kT.
                    let thermal = 6. * 4. * 1.380649e-23 * (f64::from(temp) + 273.15);
                    let input = thermal + 1e-18 * (1. + v * v) + 1e-15 / hz;
                    close(n.input_psd, input);
                    close(n.output_psd, input / denom);
                    trace.extend(bits(&[p.frequency_hz, n.input_psd, n.output_psd]));
                    for z in &p.x {
                        trace.extend(bits(&[z.re, z.im]));
                    }
                }
                Ok(trace)
            };
            let expected = run(1)?;
            for workers in [4, 8] {
                assert_eq!(expected, run(workers)?, "{corner} at {temp} C, {workers}T");
            }
        }
    }
    Ok(())
}

fn record(sim: &Simulator, trace: &mut Vec<u64>) {
    trace.extend([sim.time.to_bits(), sim.trajectory_hash]);
    for values in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()] {
        trace.extend(bits(values));
    }
}

#[test]
fn cx_ax_mx_adaptive_charge_trajectories_and_snapshot_replay_1t_4t_zero_ulp() -> Result<()> {
    // Mirror the solver options in zams-cli's private Preset implementation.
    // Four 64-device groups contribute to the same residual and charge.
    for (name, options, depth, preset) in [
        ("cx", "", 1, None),
        ("ax", "v_bypass=1e-6", 3, Some(ReducedPreset::Ax)),
        (
            "mx",
            "v_bypass=1e-4 errpreset=liberal reltol=2.5e-4",
            2,
            Some(ReducedPreset::Mx {
                reference_max_step: 1e-9,
            }),
        ),
    ] {
        let mut src = format!(
            "OSDI 0.5 {name}
.options method=trap {options}
.model load resistor_2 r=1024
Iin 0 out PWL(0 0 1n 0.25 8n 0.25)
.tran 0.25n 8n
"
        );
        for i in 0..256 {
            writeln!(src, "N{i} out 0 load").unwrap();
        }
        let mut deck = parse_spice_str(&src, None)?;
        deck.libraries.push(charged_resistor().to_owned());
        let run = |workers| -> Result<_> {
            let mut c = circuit(&deck, workers)?;
            c.set_reduced_preset(preset);
            let out = c.node("out").unwrap();
            let mut cfg = deck.transient_config()?;
            cfg.osdi_workers = workers;
            cfg.chord_depth = depth;
            cfg.reduced_newton = preset.is_some();
            cfg.reduced_step_control = preset.is_some();
            cfg.step_ladder = preset.is_some();
            if matches!(preset, Some(ReducedPreset::Mx { .. })) {
                cfg.max_step *= 6.;
            }
            let mut sim = Simulator::new(c, cfg, vec![], true)?;
            let advance = |sim: &mut Simulator, stop| -> Result<_> {
                let mut trace = Vec::new();
                while sim.time < stop {
                    let (step, _) = sim.step(stop)?;
                    assert!(step.end > step.start);
                    close(sim.accepted_charge()[out.0], 256e-12 * sim.voltage(out));
                    record(sim, &mut trace);
                    trace.extend(bits(&step.stage));
                }
                assert_eq!(sim.time, stop);
                Ok(trace)
            };
            let mut trace = advance(&mut sim, 1e-9)?;
            // RC = 1.024 ns. A one-nanosecond linear ramp reaches ~0.36 V.
            assert!(
                (0.34..0.38).contains(&sim.voltage(out)),
                "{name}: {:?}",
                sim.x
            );
            let mark = sim.snapshot()?;
            let tail = advance(&mut sim, 8e-9)?;
            assert!((0.99..1.001).contains(&sim.voltage(out)));
            sim.restore(&mark)?;
            same_trace(&tail, &advance(&mut sim, 8e-9)?, name);
            trace.extend(tail);
            Ok(trace)
        };
        let expected = run(1)?;
        for workers in [4, 8] {
            same_trace(&expected, &run(workers)?, name);
        }
    }
    Ok(())
}

#[test]
fn failed_native_trial_and_accepted_state_replay_1t_4t_zero_ulp() -> Result<()> {
    let path = compat(&[
        "-DSTRIDE=400",
        "-DSTEP_PROBE",
        "-DACCEPT_PROBE",
        "-DACCEPT_STATE",
        "-DDIRECT_VALUES",
    ]);
    let mut builder = CircuitBuilder::new();
    // SAFETY: the checked-in step probe owns only instance-local scalar state.
    unsafe { builder.load_osdi_library(path)? };
    let out = builder.node("out");
    for _ in 0..256 {
        builder.add_osdi_instance("resistor_2", &[], &[], &[], &[out, GROUND], 27.)?;
    }
    let c = builder.build()?;
    assert!(!c.periodic_memoryless());
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            osdi_workers,
            adaptive: false,
            method: Method::BackwardEuler,
            initial_step: 0.5,
            max_step: 0.5,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
        sim.step(0.125)?;
        close(sim.voltage(out), 0.125);
        let saved_state = sim.accepted_osdi_states(0).unwrap()[0];
        assert!(saved_state >= 1.125);
        let saved = sim.snapshot()?;
        let advance = |sim: &mut Simulator| -> Result<_> {
            let mut trace = Vec::new();
            for (end, voltage) in [(0.1875, 1.0625), (0.3125, 2.125)] {
                let previous = sim.accepted_osdi_states(0).unwrap()[0];
                let dt = end - sim.time;
                sim.step(end)?;
                assert_eq!(sim.time, end);
                close(sim.voltage(out), voltage);
                record(sim, &mut trace);
                // Each native evaluation adds dt to the exposed state, and
                // accept adds one. The private counter affects only voltage.
                let state = sim.accepted_osdi_states(0).unwrap()[0];
                let evaluations = (state - previous - 1.) / dt;
                assert!(evaluations >= 1. && evaluations.fract() == 0.);
                for i in 0..256 {
                    let values = sim.accepted_osdi_states(i).unwrap();
                    assert_eq!(values, [state]);
                    trace.extend(bits(values));
                }
            }
            Ok(trace)
        };
        let clean = advance(&mut sim)?;
        sim.restore(&saved)?;
        // dt > 0.25 poisons the C instance and raises EVAL_RET_FLAG_FATAL.
        let err = sim.step(0.625).unwrap_err();
        assert!(err.to_string().contains("EvalFailed"), "{err}");
        assert_eq!(sim.time, 0.125);
        assert_eq!(sim.accepted_osdi_states(0).unwrap(), [saved_state]);
        same_trace(&clean, &advance(&mut sim)?, "failed trial replay");
        Ok(clean)
    };
    let expected = run(1)?;
    for workers in [4, 8] {
        same_trace(&expected, &run(workers)?, "accepted state");
    }
    Ok(())
}

#[test]
fn parallel_instances_and_folded_conductance_are_bit_exact() -> Result<()> {
    // The fixture's integer scale multiplies conductance only. Keep storage
    // external and shared so the two circuits have identical dynamics.
    let path = compat(&["-DSTRIDE=368", "-DDIRECT_VALUES", "-DNO_NOISE"]);
    let run = |copies: usize, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        // SAFETY: audited resistor fixture with direct Jacobian offsets.
        unsafe { b.load_osdi_library(&path)? };
        let out = b.node("out");
        let params = [("r".into(), 1024.), ("scale".into(), 1024. / copies as f64)];
        for _ in 0..copies {
            b.add_osdi_instance("resistor_2", &params, &[], &[], &[out, GROUND], 27.)?;
        }
        // With C/h = G = 1, every backward Euler voltage is dyadic.
        // Even the unfolded sums are exactly representable in binary64.
        b.capacitor(out, GROUND, 0.125);
        b.named_current(
            "drive",
            GROUND,
            out,
            Source::Pwl(vec![(0., 0.25), (0.5, 1.), (1., 0.5)]),
            Complex64::new(1., 0.),
        )?;
        let c = b.build()?;
        c.set_osdi_workers(workers);
        assert!(c.osdi_model_info(copies - 1).is_some() && c.osdi_model_info(copies).is_none());
        let dc = c.dc(0., &Backend::Sparse)?;
        close(dc[out.0], 0.25);
        let mut trace = bits(&dc);
        for p in c.map_ac_frequencies(
            &[0.01, 0.1, 1., 10.],
            None,
            workers,
            &Backend::Sparse,
            |p| p,
        )? {
            trace.extend(bits(&[p.x[out.0].re, p.x[out.0].im]));
        }
        let cfg = Config {
            osdi_workers: workers,
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 0.125,
            max_step: 0.125,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        let mut expected = 0.25;
        for current in [0.4375, 0.625, 0.8125, 1., 0.875, 0.75, 0.625, 0.5] {
            sim.step(1.)?;
            expected = (expected + current) / 2.;
            assert_eq!(sim.voltage(out), expected);
            record(&sim, &mut trace);
        }
        assert_eq!(sim.time, 1.);
        Ok(trace)
    };
    let folded = run(1, 1)?;
    for copies in [2, 256, 1024] {
        for workers in [1, 4, 8] {
            assert_eq!(
                run(copies, workers)?,
                folded,
                "{copies} devices, {workers}T"
            );
        }
    }
    Ok(())
}

fn bundle_with(inputs: &[&str]) -> Option<PathBuf> {
    let root = osdi_dir::osdi_dir();
    for input in inputs {
        let path = root.join(input);
        if !path.try_exists().unwrap() {
            eprintln!(
                "SKIP optional PDK matrix, missing ZAMS_OSDI_DIR input {}",
                path.display()
            );
            return None;
        }
    }
    Some(root)
}

// Force the same terminal voltages at every temperature. Compare the whole
// DC solution and every small-signal unknown, then check corner ordering on Id.
fn nmos_matrix(root: &Path, library: &str, corners: &[String], bias: f64) -> Result<()> {
    let mut temperatures = Vec::new();
    for temp in TEMPERATURES {
        let mut currents = Vec::new();
        for cards in corners {
            let src = format!(
                "nMOS {temp} C
.options temp={temp} tnom=27
{cards}
Vd d 0 {bias}
Vg g 0 DC {bias} AC 1"
            );
            let mut deck = parse_spice_str(&src, Some(root))?;
            assert!(deck.libraries.is_empty());
            deck.libraries.push(root.join(library));
            let run = |workers| -> Result<_> {
                let c = circuit(&deck, workers)?;
                let drain = c.branch("vd").unwrap().0;
                let dc = c.dc(0., &Backend::Sparse)?;
                let id = -dc[drain];
                assert!((1e-8..0.1).contains(&id), "{src}: Id={id}");
                let mut trace = bits(&dc);
                let sweep =
                    c.map_ac_frequencies(&GRID[..4], None, workers, &Backend::Sparse, |p| p)?;
                assert_eq!(sweep.len(), 4);
                assert!(sweep[0].x[drain].re < 0.);
                for p in sweep {
                    for z in p.x {
                        trace.extend(bits(&[z.re, z.im]));
                    }
                }
                Ok((id, trace))
            };
            let (id, serial) = run(1)?;
            assert_eq!(serial, run(4)?.1, "{src}");
            currents.push(id);
        }
        assert!(
            currents.windows(2).all(|w| w[0] < w[1]),
            "{library} {temp} C: {currents:?}"
        );
        temperatures.push(currents);
    }
    for pair in temperatures.windows(2) {
        assert!(pair[0].iter().zip(&pair[1]).all(|(a, b)| a != b));
    }
    Ok(())
}

#[test]
fn ihp_sg13g2_ss_tt_ff_by_temperature() -> Result<()> {
    const LIB: &str = "osdi/psp103.osdi";
    let Some(root) = bundle_with(&[
        LIB,
        "oracle/models/ihp_sg13g2_lv_flat_ss.mod",
        "oracle/models/ihp_sg13g2_lv_flat_tt.mod",
        "oracle/models/ihp_sg13g2_lv_flat_ff.mod",
    ]) else {
        return Ok(());
    };
    let corners = ["ss", "tt", "ff"].map(|corner| format!(
        ".include oracle/models/ihp_sg13g2_lv_flat_{corner}.mod
N1 d g 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2"));
    nmos_matrix(&root, LIB, &corners, 0.9)
}

const BSIM4: &str = "osdi/bsim4_ecl.osdi";

#[test]
fn sky130_ss_tt_ff_by_temperature() -> Result<()> {
    const LOD: &str = "pdk_models/sky130-models/models/parameters/lod.spice";
    let base = "pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8";
    let Some(root) = bundle_with(&[
        BSIM4,
        LOD,
        &format!("{base}__mismatch.corner.spice"),
        &format!("{base}__ss.corner.spice"),
        &format!("{base}__tt.corner.spice"),
        &format!("{base}__ff.corner.spice"),
    ]) else {
        return Ok(());
    };
    let corners = ["ss", "tt", "ff"].map(|corner| {
        format!(
            ".include {LOD}
.include {base}__mismatch.corner.spice
.include {base}__{corner}.corner.spice
X1 d g 0 0 sky130_fd_pr__nfet_01v8 l=0.15u w=1u as=0.3p ad=0.3p ps=2.6u pd=2.6u"
        )
    });
    nmos_matrix(&root, BSIM4, &corners, 1.2)
}

#[test]
fn gf180mcu_synthetic_threshold_bins_by_temperature() -> Result<()> {
    let Some(root) = bundle_with(&[BSIM4]) else {
        return Ok(());
    };
    // gf180_bins.lib binds fnoicor=1/0 to Vth0=0.7/0.6 V respectively.
    let model = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/gf180_bins.lib");
    let corners = [1, 0].map(|index| {
        format!(
            ".param fnoicor={index} sw_stat_global=0 sw_stat_mismatch=0
.lib '{}' typical
X1 d g 0 0 gf180mcu_fd_pr__nfet_03v3 w=2u l=.28u nf=2",
            model.display()
        )
    });
    nmos_matrix(&root, BSIM4, &corners, 1.5)
}

#[test]
fn bsim4_multiplier_matches_two_unfolded_mos_instances() -> Result<()> {
    let Some(root) = bundle_with(&[BSIM4]) else {
        return Ok(());
    };
    // Exercise the MOS m parameter used by the front end for parallel copies.
    // Compare terminal observables only, since private rows belong to each copy.
    for temp in TEMPERATURES {
        let run = |copies: usize, workers| -> Result<_> {
            let mut src = format!(
                "parallel BSIM4
.options temp={temp} tnom=27
.model dut nmos level=54 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 DC 1 AC 1
"
            );
            for i in 0..copies {
                writeln!(src, "M{i} d g 0 0 dut w=2u l=0.5u m={}", 2 / copies).unwrap();
            }
            let mut deck = parse_spice_str(&src, None)?;
            deck.libraries.push(root.join(BSIM4));
            let c = circuit(&deck, workers)?;
            assert!(c.osdi_model_info(copies - 1).is_some() && c.osdi_model_info(copies).is_none());
            let d = c.branch("vd").unwrap().0;
            let g = c.branch("vg").unwrap().0;
            let dc = c.dc(0., &Backend::Sparse)?;
            assert!(dc[d] < -1e-6);
            let q = c.charges_at(0., &dc)?;
            let qg = q[c.node("g").unwrap().0];
            assert!(qg > 0.);
            let mut trace = bits(&[dc[d], dc[g], qg, q[c.node("d").unwrap().0]]);
            let ac = c.map_ac_frequencies(&GRID, None, workers, &Backend::Sparse, |p| p)?;
            assert_eq!(ac.len(), GRID.len());
            for p in ac {
                trace.extend(bits(&[p.x[d].re, p.x[d].im, p.x[g].re, p.x[g].im]));
            }
            Ok(trace)
        };
        let folded = run(1, 1)?;
        for workers in [1, 4, 8] {
            assert_eq!(run(2, workers)?, folded, "{temp} C at {workers}T");
        }
    }
    Ok(())
}

#[test]
fn instance_path_seed_survives_shared_templates_and_worker_replay() -> Result<()> {
    let lib = compat(&["-DSEED_PROBE"]);
    let mut deck = parse_spice_str(
        "seeds\n.model rm resistor\nV1 p 0 1\nN1 p 0 rm\nN2 p 0 rm\n.end",
        None,
    )?;
    deck.libraries.push(lib);
    let mut expected = Vec::new();
    for workers in [1, 4, 8] {
        let c = circuit(&deck, workers)?;
        for instance in [c.worker_clone()?, c] {
            let x = instance.dc(0., &Backend::Auto)?;
            let mut observed = bits(&x);
            for i in 0..2 {
                let [seed] = instance.dc_opvars(i, &x, ["current"])?;
                let seed = seed.unwrap();
                assert_ne!(seed, 0.);
                observed.push(seed.to_bits());
            }
            assert_ne!(observed[x.len()], observed[x.len() + 1]);
            if expected.is_empty() {
                expected.clone_from(&observed);
            }
            assert_eq!(observed, expected);
        }
    }
    Ok(())
}
