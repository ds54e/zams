//! Cold bias, rejected-step replay and RF cross-checks at both worker budgets.
#[allow(unused_imports)]
use crate::osdi_dir;

use std::f64::consts::TAU;
use zams_solve::{
    floquet::{ForcedOrbit, NoiseReadout, Shooting},
    linear::Backend,
    *,
};

fn bits(values: impl IntoIterator<Item = f64>) -> Vec<u64> {
    values
        .into_iter()
        .map(|x| {
            assert!(x.is_finite(), "non-finite solver output {x}");
            x.to_bits()
        })
        .collect()
}

fn clean_dc(c: &Circuit, workers: usize) -> Result<Vec<f64>> {
    c.set_osdi_workers(workers);
    let x = c.dc(0., &Backend::Auto)?;
    let r = c.dc_residual(0., &x)?;
    assert!(r.iter().all(|v| v.abs() < 1e-9), "{r:?}");
    Ok(x)
}

// Diode-connected square-law transistor with exact cutoff. At zero bias
// there is no tangent. A downward extrapolation can also land in cutoff.
struct Load(Node);
impl DeviceEval for Load {
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.0)
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = (p.x[0] - 0.45).max(0.);
        s.f[0] = 1e-3 * v * v;
        s.jf[0] = 2e-3 * v;
        EvalFlags::default()
    }
}

#[test]
fn gear_recovers_from_cutoff_without_changing_the_mesh() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("bias");
    b.device(Box::new(Load(n)));
    // The bias drops from 1.2 to 0.65 V, then holds. The Gear predictor
    // gives 0.1 V on the second step, whose Jacobian is singular.
    b.smooth_current(GROUND, n, |t| {
        let u = (1. - t / 1e-9).max(0.);
        (40e-6 + 522.5e-6 * u * u, -1.045e6 * u)
    });
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::Gear2,
                min_step: 1e-9,
                max_step: 1e-9,
                initial_step: 1e-9,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        assert_eq!(sim.circuit.dc_stats().portfolio_index, Some(0));
        assert!((sim.voltage(n) - 1.2).abs() < 1e-12);
        sim.step(1e-9)?;
        let mark = sim.snapshot()?;
        let replay = |s: &mut Simulator| -> Result<_> {
            let step = s.step(2e-9)?.0;
            assert_eq!(step.method, Method::Gear2);
            assert_eq!(step.end, 2e-9);
            assert_eq!(s.stats.rejection_reasons.newton, 1);
            assert!(s.stats.failures.is_empty());
            assert!((s.voltage(n) - 0.65).abs() < 1e-12);
            Ok((s.trajectory_hash, bits(step.last.iter().copied())))
        };
        let first = replay(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(first, replay(&mut sim)?);
        Ok(first)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn restoring_at_a_source_corner_replays_exactly_one_euler_restart() -> Result<()> {
    for method in [Method::Gear2, Method::SpiceTrap] {
        let run = |osdi_workers| -> Result<_> {
            let c = parse_netlist("V1 in 0 PWL(0 0 1 1 2 0)\nR1 in out 1\nC1 out 0 1")?;
            let config = Config {
                method,
                adaptive: false,
                initial_step: 0.125,
                max_step: 0.125,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            // Establish the multistep history before the slope reversal.
            sim.advance(0.875)?;
            assert_eq!(sim.step(1.)?.0.method, method);
            assert_eq!(sim.time, 1.);
            let corner = sim.snapshot()?;
            let checkpoint = sim.checkpoint(&[])?;
            let outgoing = |sim: &mut Simulator| -> Result<_> {
                let mut trace = Vec::new();
                for expected in [Method::BackwardEuler, method, method] {
                    let step = sim.step(2.)?.0;
                    assert_eq!(step.method, expected);
                    trace.extend(bits([step.start, step.end]));
                    trace.extend(bits(step.last.iter().chain(sim.accepted_qdot()).copied()));
                }
                Ok((sim.trajectory_hash, trace))
            };
            let trace = outgoing(&mut sim)?;
            sim.restore(&corner)?;
            assert_eq!(outgoing(&mut sim)?, trace);
            let mut worker = sim.worker_clone(&checkpoint)?;
            assert_eq!(outgoing(&mut worker)?, trace);
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?, "{method:?}");
    }
    Ok(())
}

#[test]
fn trbdf2_retries_from_the_stage_when_the_endpoint_guess_crosses_cutoff() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("bias");
    b.device(Box::new(Load(n)));
    // A falling bias reaches a plateau just above cutoff at the second
    // TR stage. Extrapolation to the endpoint gives a singular Jacobian.
    b.smooth_current(GROUND, n, |t| {
        let v = (0.05 - 0.026 * t).max(0.009);
        (1e-3 * v * v, if v > 0.009 { -5.2e-5 * v } else { 0. })
    });
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let mut s = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::TrBdf2,
                initial_step: 1.,
                min_step: 1.,
                max_step: 1.,
                atol: 0.01,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        s.advance(2.)?;
        assert_eq!(s.stats.accepted, 2);
        assert_eq!(s.stats.rejection_reasons.newton, 1);
        assert!((s.voltage(n) - 0.459).abs() < 1e-10);
        Ok(s.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

type PdkResult<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn ihp(deck: &str) -> PdkResult<Option<Circuit>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("IHP PSP103 model bundle unavailable");
        return Ok(None);
    }
    let text = format!("SG13G2 stress\n.include oracle/models/ihp_sg13g2_lv_flat_tt.mod\n.option temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-11\n{deck}\n.end");
    let mut spice = parse_spice_str(&text, Some(&root))?;
    spice.libraries.push(root.join("osdi/psp103.osdi"));
    Ok(Some(unsafe { spice.build_circuit()? }))
}

#[test]
fn ihp_dc_transfer_secants_reduce_newton_work() -> PdkResult<()> {
    let deck = "Vdd rail 0 1.2
Vin gate 0 0
Np out gate rail rail sg13g2_lv_pmos_psp w=1u l=0.13u
Nn out gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u";
    let Some(mut reference) = ihp(deck)? else {
        return Ok(());
    };
    let sweep = DcSweep {
        source: "vin".into(),
        start: 0.,
        stop: 1.2,
        step: 0.012,
    };
    let mut warm = Vec::<Vec<f64>>::new();
    for v in sweep.values()? {
        warm.push(reference.operating_point(
            warm.last().map(Vec::as_slice),
            Some(("vin", v)),
            &Backend::Auto,
        )?);
    }
    // Include block solves as well as the final full-system Newton polish.
    let baseline = reference.newton_timing().osdi_newton_evals;
    let run = |workers| -> PdkResult<_> {
        let c = ihp(deck)?.unwrap();
        c.set_osdi_workers(workers);
        assert!(c.can_predict_dc());
        let points = c.dc_sweep(&sweep, &Backend::Auto)?;
        let timing = c.newton_timing();
        let work = timing.osdi_newton_evals;
        assert!(work < baseline, "{work} assemblies vs {baseline} warm");
        assert_eq!(points.len(), warm.len());
        // A failed speculative solve would add a stage to the histogram.
        assert_eq!(
            timing.newton_iters_avg(),
            timing.newton_iters_total() as f64 / points.len() as f64
        );
        for (p, expected) in points.iter().zip(&warm) {
            for (&a, &b) in p.x.iter().zip(expected) {
                assert!(
                    (a - b).abs() <= 1e-10 * (1. + b.abs()),
                    "vin={} {a} vs {b}",
                    p.value
                );
            }
        }
        Ok((work, bits(points.into_iter().flat_map(|p| p.x))))
    };
    assert_eq!(run(1)?, run(20)?);
    for feedback in [
        deck.replace("Vin gate 0 0", "Rgate gate out 1k"),
        deck.replace("Vin gate 0 0", "Vgate gate out 0.2"),
        deck.replace("gate 0 0 sg", "gate tail 0 sg"),
        deck.replace("gate 0 0 sg", "gate 0 body sg"),
    ] {
        let c = ihp(&feedback)?.unwrap();
        assert!(!c.can_predict_dc());
    }
    Ok(())
}

#[test]
fn ihp_lna_harmonics_and_noise_match_shooting() -> PdkResult<()> {
    const F: f64 = 1_073_741_824.;
    const N: usize = 256;
    // A power-of-two frequency makes each DFT sample time exact.
    let deck = format!("Vdd rail 0 1.2
Vin src 0 SIN(0.6 0.05 {F})
Rg src gate 50
Rd rail out 1k
Lo rail out 11n
Co out 0 2p
N1 out gate 0 0 sg13g2_lv_nmos_psp w=4u l=0.13u nf=1 mult=2 as=1.36e-12 ad=1.36e-12 ps=8.68u pd=8.68u ngcon=2");
    let Some(c) = ihp(&deck)? else { return Ok(()) };
    let out = c.node("out").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let c = c.worker_clone()?;
        let dc = clean_dc(&c, osdi_workers)?;
        let mut trace = bits(dc);
        let (hb, count) = c.harmonic_balance_counted(F, 15)?;
        trace.extend(bits(
            hb.harmonics.iter().flatten().flat_map(|z| [z.re, z.im]),
        ));
        assert!(hb.harmonics[1][out.0].abs() > 0.025);
        let h = 1. / (F * N as f64);
        let sim = Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                osdi_workers,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let shot = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1. / F,
                max_newton: 10,
                atol: 1e-11,
                rtol: 1e-9,
            },
        )?;
        assert!(shot.closure_error() <= 1.);
        assert_eq!(shot.samples().count(), N + 1);
        for (t, x) in shot.samples() {
            trace.extend(bits(std::iter::once(t).chain(x.iter().copied())));
        }
        for (k, block) in hb.harmonics.iter().take(4).enumerate() {
            let mut z = Complex64::default();
            for (t, x) in shot.samples().take(N) {
                let (sin, cos) = (-TAU * F * t * k as f64).sin_cos();
                z += Complex64::new(cos, sin) * (x[out.0] / N as f64);
            }
            let err = (z - block[out.0]).abs() / block[out.0].abs();
            assert!(err < 0.001, "harmonic {k}: {err:e}");
        }
        for hz in [F / 4., 1.25 * F] {
            let p = sim.circuit.hb_pnoise_devices(&hb, hz, [(out, GROUND); 2])?;
            let psd = p.output_psd[0][0].re;
            let reference = shot.pnoise_devices(hz, out, NoiseReadout::TimeAverage)?;
            assert!(
                psd > 0. && (psd / reference - 1.).abs() < 0.002,
                "{psd:e} vs {reference:e}"
            );
            trace.extend(bits([psd, p.half_band_psd[0][0].re, reference]));
        }
        Ok((
            count,
            shot.newton_iterations(),
            shot.closure_error().to_bits(),
            trace,
        ))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

// Saturating transconductor discharging a capacitor from a large initial
// swing. As the bias falls, the relative tolerance shrinks faster than the
// absolute mismatch. The only periodic solution is zero.
struct Limiter(Node);
impl DeviceEval for Limiter {
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let y = p.x[0].tanh();
        s.f[0] = 1e-3 * y;
        s.jf[0] = 1e-3 * (1. - y * y);
        EvalFlags::default()
    }
}

#[test]
fn shooting_leaves_saturation_as_the_relative_scale_collapses() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("out");
    b.capacitor(v, GROUND, 1e-12);
    b.device(Box::new(Limiter(v)));
    b.ic(v, 3.);
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::BackwardEuler,
                initial_step: 1e-9,
                max_step: 1e-9,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1e-9,
                max_newton: 10,
                atol: 1e-12,
                rtol: 1e-7,
            },
        )?;
        assert_eq!(sim.voltage(v), 3.);
        assert!(orbit.closure_error() <= 1.);
        let trace = bits(orbit.samples().map(|(_, x)| {
            assert!(x[v.0].abs() <= 2e-12);
            x[v.0]
        }));
        Ok((orbit.newton_iterations(), trace))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bipolar_bandgap_cold_start_tracks_area_ratio() -> Result<()> {
    for temp in [260., 300.15, 360.] {
        let mut b = CircuitBuilder::new();
        let [a, p, e, out] = ["unit", "ptat", "area8", "vref"].map(|n| b.node(n));
        for (node, area) in [(a, 1.), (e, 8.)] {
            let mut model = BjtModel::default();
            model.set("is", 1e-15 * area)?;
            b.bjt(Bjt::new(
                BjtType::Npn,
                [node, node, GROUND, GROUND],
                model,
                temp,
            )?);
        }
        b.resistor(out, a, 10e3);
        b.resistor(out, p, 10e3);
        b.resistor(p, e, 1e3);
        b.current(GROUND, a, Source::Dc(1e-6));
        b.vcvs(out, GROUND, a, p, 1e5);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            let x = clean_dc(&c, workers)?;
            let ptat = (x[p.0] - x[e.0]) / 1e3;
            let ratio = ((x[out.0] - x[a.0]) / 10e3 + 1e-6) / ptat;
            let vt = temp * (1.380649e-23 / 1.602176634e-19);
            assert!(ptat > 40e-6 && (x[a.0] - x[e.0] - vt * (8. * ratio).ln()).abs() < 1e-8);
            Ok(bits(x))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn ihp_ldo_load_step_replays_rejected_steps() -> PdkResult<()> {
    let Some(c) = ihp("Vdd rail 0 1.2
Vref ref 0 0.75
Itail tail 0 20u
Ntap mirror tap tail 0 sg13g2_lv_nmos_psp w=4u l=1u
Nref gate ref tail 0 sg13g2_lv_nmos_psp w=4u l=1u
Np1 mirror mirror rail rail sg13g2_lv_pmos_psp w=8u l=1u
Np2 gate mirror rail rail sg13g2_lv_pmos_psp w=8u l=1u
Npass out gate rail rail sg13g2_lv_pmos_psp w=10u l=0.13u nf=1 mult=8
R1 out tap 2k
R2 tap 0 10k
Resr out cap 10
Cout cap 0 50p
Ccomp out gate 500f
Iload out 0 PWL(0 50u 1n 50u 1.05n 800u 3n 800u 3.05n 50u)")?
    else {
        return Ok(());
    };
    let out = c.node("out").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let c = c.worker_clone()?;
        let x = clean_dc(&c, osdi_workers)?;
        assert!((x[out.0] - 0.9).abs() < 0.005);
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                osdi_workers,
                initial_step: 0.5e-9,
                max_step: 0.5e-9,
                rtol: 1e-6,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1e-9)?;
        let mark = sim.snapshot()?;
        let prior_rejections = sim.stats.lte_rejected;
        let replay = |s: &mut Simulator| -> Result<_> {
            let mut trace = bits(x.iter().copied());
            let mut low = s.voltage(out);
            while s.time < 300e-9 {
                let step = s.step(300e-9)?.0;
                assert!(step.end > step.start && s.stats.accepted < 5000);
                trace.extend(bits([step.start, step.middle, step.end]));
                trace.extend(bits(step.stage.iter().chain(step.last.iter()).copied()));
                low = low.min(s.voltage(out));
            }
            assert!(s.stats.lte_rejected > prior_rejections && s.stats.failures.is_empty());
            assert!(low > 0.85 && low < x[out.0] - 1e-4);
            assert!((s.voltage(out) - x[out.0]).abs() < 1e-4);
            Ok((s.stats.rejection_reasons, s.trajectory_hash, trace))
        };
        let result = replay(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(result, replay(&mut sim)?);
        Ok(result)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bicmos_mirror_ota_resolves_microvolt_inputs() -> PdkResult<()> {
    // Bipolar differential pair and long-channel IHP PMOS current mirror.
    let mut output = Vec::new();
    for delta in [-10e-6, 0., 10e-6] {
        let Some(c) = ihp(&format!(
            "Vdd rail 0 1.2
Vp p 0 {}
Vm m 0 0.75
Itail tail 0 20u
.model np NPN(IS=1f BF=120 VAF=100)
Qp mirror p tail np
Qm out m tail np
Np1 mirror mirror rail rail sg13g2_lv_pmos_psp w=16u l=2u
Np2 out mirror rail rail sg13g2_lv_pmos_psp w=16u l=2u",
            0.75 + delta
        ))?
        else {
            return Ok(());
        };
        let x = clean_dc(&c.worker_clone()?, 1)?;
        output.push(x[c.node("out").unwrap().0]);
        assert_eq!(bits(x), bits(clean_dc(&c.worker_clone()?, 20)?));
    }
    assert!(output
        .windows(2)
        .all(|pair| (pair[1] - pair[0]) / 10e-6 > 100.));
    Ok(())
}

#[test]
fn shooting_resolves_resonance_on_a_dc_inductor_current() -> Result<()> {
    // Parallel tank at resonance. The initial disturbance is almost
    // entirely in the inductor at the sine's zero crossing.
    let period = 1. / 1048576.;
    let omega = TAU / period;
    let mut b = CircuitBuilder::new();
    let v = b.node("tank");
    b.inductor(v, GROUND, 1000. / omega);
    b.capacitor(v, GROUND, 1. / (1000. * omega));
    b.resistor(v, GROUND, 200e3);
    let tone = AnalyticWaveform::parse("sin", &[0.5, 0.25e-9, 1. / period], 1e-9, 1.)?;
    b.current(GROUND, v, Source::Analytic(tone));
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let h = period / 8192.;
        let sim = Simulator::new(
            c.worker_clone()?,
            Config {
                adaptive: false,
                initial_step: h,
                max_step: h,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period,
                max_newton: 10,
                atol: 1e-9,
                rtol: 1e-7,
            },
        )?;
        let trace: Vec<_> = orbit.samples().map(|(_, x)| x[v.0]).collect();
        let pp = trace.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - trace.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(
            (pp - 100e-6).abs() < 1e-6,
            "{pp:e} in {} corrections",
            orbit.newton_iterations()
        );
        assert!(orbit.newton_iterations() > 0);
        Ok((orbit.newton_iterations(), bits(trace)))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn issue_399_bare_diode_multiplier_matches_parallel_pair_at_tnom() -> Result<()> {
    for temp in [27, 125] {
        let vt = (1.380649e-23 / 1.602176634e-19) * (f64::from(temp) + 273.15);
        let expected = 2e-14 * (0.5 / vt).exp_m1();
        let run = |workers| -> Result<_> {
            let current = |instances: &str| -> Result<f64> {
                let c = parse_netlist(&format!(
                    ".options tnom={temp} gmin=1e-18\n.temp {temp}\nV1 p 0 0.5\n{instances}"
                ))?;
                Ok(-clean_dc(&c, workers)?[c.branch("v1").unwrap().0])
            };
            let pair = current("D1 p 0\nD2 p 0")?;
            let flat = current("D1 p 0 m=2")?;
            let nested = current(".subckt cell a\nD1 a 0 m=2\n.ends\nX1 p cell")?;
            // Each extra GMIN shunt contributes 0.5 aA at this bias.
            assert!((pair - expected).abs() < 2e-18, "T={temp} I={pair}");
            for single in [flat, nested] {
                assert!(
                    (single - pair).abs() < 2e-18,
                    "T={temp} I={single} pair={pair}"
                );
            }
            Ok(bits([pair, flat, nested]))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

// Behavioral current into a 50 ohm load, controlled by the DUT voltage.
struct CubicStage([Node; 3]);

impl DeviceEval for CubicStage {
    fn behavioral_source(&self) -> Option<&str> {
        Some("b1")
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[2];
        s.f[0] = -0.02 * v + 0.002 * v.powi(3);
        s.f[1] = -s.f[0];
        s.jf[2] = -0.02 + 0.006 * v.powi(2);
        s.jf[5] = -s.jf[2];
        EvalFlags::default()
    }
}

fn microohm_stage(wire: f64) -> Result<(Circuit, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let src = b.node("n1");
    let drive = AnalyticWaveform::parse("sin", &[0., 0.5, 1e9], 10e-12, 2e-9)?;
    b.voltage(src, GROUND, Source::Analytic(drive));
    let [input, dut, out] = ["in", "dut", "out"].map(|name| b.node(name));
    b.resistor(src, input, 50.);
    b.resistor(input, dut, wire);
    b.resistor(dut, GROUND, 50.);
    b.device(Box::new(CubicStage([out, GROUND, dut])));
    b.resistor(out, GROUND, 50.);
    Ok((b.build()?, dut, out))
}

#[test]
fn behavioral_input_tracks_microohm_series_drop() -> Result<()> {
    let config = parse_spice_str("* stage\n.tran 10p 2n", None)?.transient_config()?;
    for wire in [1.01e-6, 2e-6, 10e-6, 20e-6, 50e-6, 100e-6] {
        let (c, dut, out) = microohm_stage(wire)?;
        let input = c.node("in").unwrap();
        let current = c.spice_resistor_probe(input, dut, wire).1.unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                osdi_workers,
                ..config.clone()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            while sim.time < 2e-9 {
                sim.step(2e-9)?;
                let v = 25. * (TAU * 1e9 * sim.time).sin() / (100. + wire);
                let drop = sim.voltage(input) - sim.voltage(dut);
                assert!((drop - v * wire / 50.).abs() < 1e-13, "{wire} {drop}");
                assert!((sim.voltage(current) - v / 50.).abs() < 1e-12);
                assert!((sim.voltage(out) - (v - 0.1 * v.powi(3))).abs() < 1e-9);
            }
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn issue_450_microohm_stage_transient_and_shooting_follow_cubic_law() -> Result<()> {
    let (c, dut, out) = microohm_stage(1e-6)?;
    let input = c.node("in").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            ..parse_spice_str("* stage\n.tran 10p 2n", None)?.transient_config()?
        };
        let mut trace = vec![];
        let mut check = |t: f64, x: &[f64]| {
            let v = x[dut.0];
            let drive = 0.5 * (TAU * 1e9 * t).sin();
            assert!(
                (v - drive * 50. / (100. + 1e-6)).abs() < 1e-8,
                "t={t} dut={v}"
            );
            let drop = x[input.0] - v;
            assert!((drop - v * 1e-6 / 50.).abs() < 1e-13, "t={t} drop={drop}");
            let expected = v - 0.1 * v.powi(3);
            assert!((x[out.0] - expected).abs() < 1e-9, "t={t} out={}", x[out.0]);
            trace.push(t.to_bits());
            trace.extend(x.iter().map(|value| value.to_bits()));
        };
        let mut sim = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
        while sim.time < 2e-9 {
            let (step, _) = sim.step(2e-9)?;
            check(step.end, &step.last);
        }
        assert_eq!(sim.time, 2e-9);

        let fixed = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: config.max_step,
            ..config
        };
        let start = Simulator::new(c.worker_clone()?, fixed, vec![], true)?;
        let orbit = ForcedOrbit::shoot(
            &start,
            Shooting {
                period: 1e-9,
                max_newton: 10,
                atol: 1e-9,
                rtol: 1e-7,
            },
        )?;
        assert!(orbit.closure_error() <= 1.);
        for (t, x) in orbit.samples() {
            check(t, x);
        }
        assert_eq!(orbit.samples().last().unwrap().0, 1e-9);
        Ok((trace, sim.trajectory_hash, orbit.closure_error().to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn issue_451_microohm_stage_third_harmonic_in_hb_qp_and_envelope() -> Result<()> {
    let (c, _, out) = microohm_stage(1e-6)?;
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(1e9, 3)?;
        // Only the first tone drives the stage on the two-frequency lattice.
        let qp = c.harmonic_balance_qp(1e9, 1.1e9, QpLattice::Diamond { order: 3 })?;
        // Both IQ samples have zero quadrature, so the gains are real.
        let frames = c.hb_envelope(1e9, 3, 10e-9, &[1., 0.5])?;
        assert_eq!(frames.len(), 2);
        // sin^3(x) = (3 sin(x) - sin(3x))/4. HB stores half the peak
        // in the positive-frequency coefficient, with sine phase -90 degrees.
        for (h3, gain) in [
            (hb.harmonics[3][out.0], 1_f64),
            (qp.coefficient(3, 0, out).unwrap(), 1.),
            (frames[0].harmonics[3][out.0], 1.),
            (frames[1].harmonics[3][out.0], 0.5),
        ] {
            let peak = 390.625e-6 * gain.powi(3);
            assert!((h3 * 2. - Complex64::new(0., -peak)).abs() < 1e-9, "{h3:?}");
        }
        let spectrum = hb
            .harmonics
            .iter()
            .chain(&qp.harmonics)
            .chain(frames.iter().flat_map(|frame| &frame.harmonics))
            .flatten();
        Ok(bits(spectrum.flat_map(|z| [z.re, z.im])))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
