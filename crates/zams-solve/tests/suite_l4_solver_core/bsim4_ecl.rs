//! Berkeley BSIM4 (ECL-2.0) four-terminal devices and a differential current switch.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/tier2.rs"]
mod tier2;

use std::{f64::consts::TAU, fmt::Write, path::PathBuf};
use zams_solve::{linear::Backend, parse_spice_str, Config, Method, Result, Simulator, SpiceDeck};

#[path = "../../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod berkeley;
use berkeley::library;

fn close(actual: f64, reference: f64) {
    assert!(
        (actual - reference).abs() < 2e-5 * reference.abs() + 1e-21,
        "{actual:e} vs {reference:e}"
    );
}

#[test]
fn osdi_rgatemod_off_pmos_pass_switch_converges_with_direct_newton() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    for mode in 0..=3 {
        let mut deck = parse_spice_str(
            &format!(
                "off PMOS pass switch
.model p pmos level=54 version=4.8 rgatemod={mode}
Vdd v 0 1.2
Vin a 0 0.2
M1 o v a v p W=1u L=0.13u
Rl o 0 1meg
.op"
            ),
            None,
        )?;
        deck.libraries.push(path.clone());
        let c = build_fixture(&deck)?;
        let x = c.dc(0., &Backend::Sparse)?;
        let out = c.node("o").unwrap().0;
        close(x[out], 1.1999988e-6);
        assert_eq!(c.dc_stats().stage, 0, "rgatemod={mode}");
        assert!(c.dc_residual(0., &x)?.iter().all(|v| v.abs() < 1e-12));
        // A sweep lacks the cold operating point's implicit PTC fallback.
        for point in c.dc_sweep_values("vin", &[0.2, 0.4, 0.6], &Backend::Sparse)? {
            close(point.x[out], x[out]);
        }
    }
    Ok(())
}

#[test]
fn terminal_op_matches_bias_derivatives_and_ac() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    terminals(path)
}

fn terminals(path: PathBuf) -> Result<()> {
    for (kind, sign, gate_resistance) in [("nmos", 1., 0), ("pmos", -1., 1)] {
        let mut deck = parse_spice_str(
            &format!(
                "four-terminal test
.model dut {kind} level=54 vtho={} binunit=2 k1=0.53 k2=-0.0186 rshg=1
Vd d 0 {}
Vg g 0 {} AC 1
M1 d g 0 0 dut w=4u l=0.5u nf=2 m=2 rgatemod={gate_resistance} dtemp=5
.ac lin 1 1k 1k",
                sign * 0.6,
                sign * 0.8,
                sign
            ),
            None,
        )?;
        deck.libraries.push(path.clone());
        let mut circuit = unsafe { deck.build_circuit()? };
        let drain = circuit.branch("vd").unwrap().0;
        let gate = circuit.branch("vg").unwrap().0;
        let x = circuit.dc(0., &Backend::Sparse)?;
        let before = circuit.charges_at(0., &x)?;
        let op = circuit.mos_operating_point(0, &x)?;
        let id = op.id.unwrap();
        let gm = op.gm.unwrap();
        let gds = op.gds.unwrap();
        let cgg = op.cgg.unwrap();
        assert!(sign * id > 1e-6 && gm > 0. && gds > 0. && cgg > 1e-16);
        close(id, -x[drain]);
        close(op.gm_over_id.unwrap(), gm / id.abs());
        let [vgs, vds, unknown] = circuit.dc_opvars(0, &x, ["Vgs", "vds", "unknown"])?;
        close(vgs.unwrap(), sign);
        close(vds.unwrap(), sign * 0.8);
        assert!(unknown.is_none());
        let q = circuit
            .dc_opvars(0, &x, ["qd", "qg", "qs", "qb"])?
            .map(Option::unwrap);
        assert!(q.iter().sum::<f64>().abs() < 1e-25);
        assert_eq!(before, circuit.charges_at(0., &x)?);
        let ac = circuit.ac_sweep(deck.ac.as_ref().unwrap(), &Backend::Sparse)?;
        close(gm, -ac[0].x[drain].re);
        close(cgg, -ac[0].x[gate].im / (TAU * 1e3));
        for (name, bias, slope) in [("vg", sign, gm), ("vd", sign * 0.8, gds)] {
            let mut current = |dv: f64| -> Result<f64> {
                let x =
                    circuit.operating_point(Some(&x), Some((name, bias + dv)), &Backend::Sparse)?;
                Ok(-x[drain])
            };
            close(slope, (current(1e-5)? - current(-1e-5)?) / 2e-5);
        }
    }
    Ok(())
}

fn build_fixture(deck: &SpiceDeck) -> Result<zams_solve::Circuit> {
    let c = unsafe { deck.build_circuit()? };
    Ok(c)
}

fn evaluate(deck: &SpiceDeck, workers: usize) -> Result<Vec<u64>> {
    let c = build_fixture(deck)?;
    c.set_osdi_workers(workers);
    let left = c.node("left").unwrap().0;
    let right = c.node("right").unwrap().0;
    let x = c.dc(0., &Backend::Sparse)?;
    assert!(x[left] > x[right] + 0.05, "{x:?}");
    let mut values = x.clone();
    for i in [0, 1, 1278, 1279] {
        let op = c.mos_operating_point(i, &x)?;
        values.extend([op.id, op.gm, op.gds, op.cgg, op.gm_over_id].map(Option::unwrap));
    }
    let grid = deck.ac.as_ref().unwrap().frequencies()?;
    let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Sparse, |p| p)?;
    assert!(ac[0].x[left].re < 0. && ac[0].x[right].re > 0.);
    assert!(ac.last().unwrap().x[left].im.abs() > 1e-4);
    for point in ac {
        values.extend(point.x.iter().flat_map(|z| [z.re, z.im]));
    }
    let cfg = Config {
        osdi_workers: workers,
        adaptive: false,
        method: Method::BackwardEuler,
        initial_step: 20e-12,
        max_step: 20e-12,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    while sim.time < 400e-12 {
        sim.step(400e-12)?;
        values.push(sim.time);
        values.extend_from_slice(&sim.x);
        values.extend(sim.circuit.charges_at(sim.time, &sim.x)?);
    }
    assert!(sim.x[right] > sim.x[left] + 0.05, "{:?}", sim.x);
    assert!(values.iter().all(|v| v.is_finite()));
    Ok(values.into_iter().map(f64::to_bits).collect())
}

#[test]
fn bsim4_nested_dc_secants_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let mut src = String::from(
        "gate transfer curves
.model dut nmos level=54 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg 0 g -1
.dc Vg -1 -0.8 0.05 Vd 0.8 1 0.2
",
    );
    // All twenty batches contribute to the same drain and gate currents.
    for i in 0..1280 {
        writeln!(src, "M{i} d g 0 0 dut w={}u l=0.5u", 1 + i % 3).unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |workers| -> Result<_> {
        let c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        assert!(c.can_predict_dc());
        let points = c.dc_sweep_nested(
            deck.dc.as_ref().unwrap(),
            deck.dc2.as_ref().unwrap(),
            &Backend::Auto,
        )?;
        assert_eq!(points.len(), 10);
        let drain = c.branch("vd").unwrap().0;
        let gate = c.node("g").unwrap().0;
        for row in points.as_chunks::<5>().0 {
            assert!(row.windows(2).all(|w| w[0].x[drain] < w[1].x[drain]));
            assert!(row.iter().all(|p| (p.x[gate] + p.inner).abs() < 1e-12));
        }
        Ok(points
            .into_iter()
            .flat_map(|p| p.x)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bsim4_ecl_dc_ac_tran_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    differential(path)
}

#[test]
fn limiter_chord_saves_jacobians_and_replays_at_one_and_twenty_workers() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let mut src = String::from(
        "shared gate with a small ramp followed by a switching edge
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 PWL(0 0.2 20p 0.2005 40p 1.8 60p 1.798)
",
    );
    // Each batch has a private drain and shares the gate and supply.
    for bank in 0..20 {
        writeln!(src, "R{bank} d d{bank} 10").unwrap();
        for i in 0..64 {
            writeln!(src, "M{bank}_{i} d{bank} g 0 0 dut w=1u l=0.5u").unwrap();
        }
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            osdi_workers,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = Simulator::new(build_fixture(&deck)?, config, vec![], true)?;
        let mark = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = vec![];
            let before = sim.circuit.newton_timing();
            sim.step(20e-12)?;
            let after = sim.circuit.newton_timing();
            let iterations = after.newton_iters_total() - before.newton_iters_total();
            let jacobians = after.osdi_newton_evals - before.osdi_newton_evals;
            // The second correction uses a residual-only pass and the
            // original factor. A fresh unlimited endpoint is still required.
            assert_eq!((iterations, jacobians), (2, 1));
            assert!(sim.stats.last_linear.reused_factor);
            assert!(after.osdi_residual_evals - before.osdi_residual_evals >= 2);
            for t in [20e-12, 40e-12, 60e-12] {
                sim.advance(t)?;
                bits.push(sim.trajectory_hash);
                for row in [
                    &sim.x[..],
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                    sim.accepted_osdi_states(0).unwrap(),
                    sim.accepted_osdi_states(1279).unwrap(),
                ] {
                    bits.extend(row.iter().map(|v| v.to_bits()));
                }
            }
            Ok(bits)
        };
        let reference = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(trace(&mut sim)?, reference);
        Ok(reference)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn stationary_bypass_preserves_limiter_chords_and_disk_replay_1t_20t() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let mut src = String::from(
        "switching batch, stationary bank and reverse-biased tail
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vbias bias 0 0.2
Vrev rev 0 -0.2
Vref ref 0 0.31
Rout d out 10
Vg g 0 PWL(0 1.58",
    );
    // Each 12 mV edge needs a fresh tangent before the chord check.
    for step in 1..=8 {
        let gate = if step % 2 == 1 { "1.592" } else { "1.58" };
        write!(src, " {}p {gate}", step * 20).unwrap();
    }
    // Finish inside the chord seed radius to exercise a residual-only
    // iteration with the previous factor as well as the defect solves.
    src.push_str(" 180p 1.5805 200p 1.58)\n");
    for i in 0..1280 {
        let pins = match i {
            0..64 => "out g 0",
            1279 => "rev ref d",
            _ => "d bias 0",
        };
        writeln!(src, "M{i} {pins} 0 dut w=1u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let bank = build_fixture(&deck)?;
    let run = |osdi_workers, condense| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            osdi_workers,
            condense,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = Simulator::new(bank.worker_clone()?, config, vec![], true)?;
        let before = sim.circuit.newton_timing();
        let initial = sim.circuit.tral_arena_stats();
        let mut bits = Vec::new();
        for step in 1..=10 {
            sim.advance(step as f64 * 20e-12)?;
            // Reverse limiting reconstructs Vgs as Vgd + Vds, one ULP
            // away from the unlimited sample at this bias.
            assert_eq!(
                sim.accepted_osdi_states(1279).unwrap()[2].to_bits(),
                (0.31_f64 - 0.8).to_bits()
            );
            bits.push(sim.trajectory_hash);
            for row in [
                &sim.x[..],
                sim.accepted_charge(),
                sim.accepted_qdot(),
                sim.accepted_osdi_states(0).unwrap(),
                sim.accepted_osdi_states(64).unwrap(),
                sim.accepted_osdi_states(1279).unwrap(),
            ] {
                bits.extend(row.iter().map(|v| v.to_bits()));
            }
        }
        let after = sim.circuit.newton_timing();
        let chords = after.chord_solves - before.chord_solves;
        let jacobians = after.osdi_newton_evals - before.osdi_newton_evals;
        assert!(after.newton_iters_total() - before.newton_iters_total() > jacobians);
        let stats = sim.circuit.tral_arena_stats();
        let calls = |i: usize| stats[i].active_evals - initial[i].active_evals;
        assert!(calls(64) < calls(0));
        if condense {
            // Count *all* idle callbacks, including SAMPLE. Even this
            // upper bound must be below the number of Newton passes.
            assert!(calls(64) < jacobians);
            let mut disk = Vec::new();
            sim.save_analog(&mut disk)?;
            sim.restart_analog(&disk[..])?;
        }
        Ok((chords, calls(64), bits))
    };
    let (baseline, _, _) = run(1, false)?;
    assert!(baseline >= 8, "{baseline} chord checks");
    let serial = run(1, true)?;
    assert_eq!(serial.0, baseline);
    assert_eq!(serial, run(20, true)?);
    Ok(())
}

// The policy is latched at build time. Keep other tests in the process
// independent of the probe radius and the fast linear solve setting.
fn run_with_probe_radius() -> bool {
    use std::{env, process::Command};
    if env::var("ZAMS_PROBE_RADIUS").as_deref() == Ok("5e-5")
        && env::var_os("ZAMS_FAST_SOLVE").is_none()
        && env::var_os("ZAMS_PROBE_THETA").is_none()
        && env::var_os("ZAMS_OSDI_BYPASS").is_none()
    {
        return true;
    }
    let output = Command::new(env::current_exe().unwrap())
        .args([
            "--exact",
            std::thread::current().name().unwrap(),
            "--nocapture",
        ])
        .env("ZAMS_PROBE_RADIUS", "5e-5")
        .env_remove("ZAMS_PROBE_THETA")
        .env_remove("ZAMS_FAST_SOLVE")
        .env_remove("ZAMS_OSDI_BYPASS")
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    false
}

#[test]
fn rdsmod1_stationary_anchors_survive_cold_restart_1t_20t() -> Result<()> {
    if !run_with_probe_radius() {
        return Ok(());
    }
    let Some(path) = library() else { return Ok(()) };
    let mut src = String::from(
        "moving gate with a reverse biased tail
.model dut bsim4_ecl type=1 rdsmod=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 PWL(0 0.75 200p 0.7500001)
Vref ref 0 0.31
Vrev rev 0 -0.2
Rout d out 1
",
    );
    for i in 0..1280 {
        let pins = if i == 1279 { "rev ref d" } else { "out g 0" };
        writeln!(src, "M{i} {pins} 0 dut w=1u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let bank = build_fixture(&deck)?;
    let run = |osdi_workers| -> Result<_> {
        let start = || {
            Simulator::new(
                bank.worker_clone()?,
                Config {
                    backend: Backend::Sparse,
                    method: Method::BackwardEuler,
                    osdi_workers,
                    condense: true,
                    adaptive: false,
                    initial_step: 20e-12,
                    max_step: 20e-12,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let mut warm = start()?;
        warm.advance(80e-12)?;
        assert!(warm.accepted_osdi_states(1279).unwrap()[3] < 0.);
        let mut disk = Vec::new();
        warm.save_analog(&mut disk)?;
        let mut cold = start()?;
        cold.restart_analog(&disk[..])?;
        let mut round_trip = Vec::new();
        cold.save_analog(&mut round_trip)?;
        assert!(disk == round_trip, "restart changed the continuation image");
        let trace = |sim: &mut Simulator| -> Result<_> {
            let before = sim.circuit.newton_timing();
            let calls = sim.tral_stats().active_evals;
            let mut bits = Vec::new();
            for step in 5..=9 {
                sim.advance(step as f64 * 20e-12)?;
                bits.push(sim.trajectory_hash);
                for row in [
                    &sim.x[..],
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                    sim.accepted_osdi_states(0).unwrap(),
                    sim.accepted_osdi_states(1279).unwrap(),
                ] {
                    bits.extend(row.iter().map(|v| v.to_bits()));
                }
            }
            let after = sim.circuit.newton_timing();
            let passes = after.osdi_newton_evals - before.osdi_newton_evals
                + after.osdi_residual_evals
                - before.osdi_residual_evals;
            let active = sim.tral_stats().active_evals - calls;
            assert!(
                active * 4 < passes * 1280 * 3,
                "{active} callbacks across {passes} passes"
            );
            Ok((active, bits))
        };
        let live = trace(&mut warm)?;
        assert_eq!(live, trace(&mut cold)?);
        Ok(live)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn stationary_bsim4_bypass_hits_and_matches_uncached_voltages_1t_20t() -> Result<()> {
    if !run_with_probe_radius() {
        return Ok(());
    }
    let Some(path) = library() else { return Ok(()) };
    // Schur bypasses the direct CSC path. Verify the reference executes
    // every native callback, including on a stationary pass.
    let mut src = String::from(
        "stationary bank and one moving batch
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vs s 0 0.9
Vg g 0 PWL(0 0.75 200p 0.75001 240p 0.77)
Ridle s idle 1
Rout s out 10
",
    );
    const DEVICES: u64 = 1280;
    for i in 0..DEVICES {
        let pins = if i < 64 { "out g" } else { "idle s" };
        writeln!(src, "M{i} {pins} 0 0 dut w=1u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |osdi_workers, condense| -> Result<_> {
        let circuit = build_fixture(&deck)?;
        let nodes = ["out", "idle", "g", "s"].map(|name| circuit.node(name).unwrap().0);
        let config = Config {
            backend: if condense {
                Backend::Sparse
            } else {
                Backend::Schur {
                    border: vec![nodes[3]],
                    num_workers: 1,
                }
            },
            method: Method::BackwardEuler,
            adaptive: false,
            condense,
            osdi_workers,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit, config, vec![], true)?;
        let timing = sim.circuit.newton_timing();
        let calls = sim.circuit.tral_stats().active_evals;
        let mut volts = Vec::new();
        let mut bits = Vec::new();
        for i in 1..=12 {
            sim.advance(i as f64 * 20e-12)?;
            volts.extend(nodes.map(|j| sim.x[j]));
            for row in [
                &sim.x[..],
                sim.accepted_charge(),
                sim.accepted_qdot(),
                sim.accepted_osdi_states(0).unwrap(),
                sim.accepted_osdi_states(1279).unwrap(),
            ] {
                bits.extend(row.iter().map(|v| v.to_bits()));
            }
            bits.push(sim.trajectory_hash);
        }
        let after = sim.circuit.newton_timing();
        let passes = after.osdi_newton_evals - timing.osdi_newton_evals + after.osdi_residual_evals
            - timing.osdi_residual_evals;
        let active = sim.circuit.tral_stats().active_evals - calls;
        assert!(passes > 0 && active > 0);
        if condense {
            assert!(
                active * 10 <= passes * DEVICES * 3,
                "{active} active callbacks in {passes} passes"
            );
        } else {
            assert_eq!(active, passes * DEVICES);
        }
        assert!((volts[0] - volts[volts.len() - 4]).abs() > 1e-6);
        Ok((volts, bits, active))
    };
    let (reference, _, _) = run(1, false)?;
    let (volts, bits, calls) = run(1, true)?;
    let (_, parallel, parallel_calls) = run(20, true)?;
    assert_eq!(calls, parallel_calls);
    assert_eq!(bits, parallel);
    assert_eq!(volts.len(), reference.len());
    for (v, r) in volts.iter().zip(reference) {
        assert!((v - r).abs() <= 1e-6, "{v:e} vs {r:e}");
    }
    Ok(())
}

fn differential(path: PathBuf) -> Result<()> {
    let mut src = String::from(
        "differential pair
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vcc cc 0 1.8
Vin input 0 PWL(0 0.92 200p 1.08) AC 1
Vref ref 0 1
Rl cc left 5
Rr cc right 5
It tail 0 64m
.ac dec 10 1Meg 10G
",
    );
    // Twenty 64-device batches share rails and both outputs. This exercises
    // concurrent evaluation and deterministic reduction of overlapping stamps.
    for i in 0..640 {
        writeln!(src, "Ma{i} left input tail 0 dut w=2u l=0.5u").unwrap();
        writeln!(src, "Mb{i} right ref tail 0 dut w=2u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    assert_eq!(evaluate(&deck, 1)?, evaluate(&deck, 20)?);
    Ok(())
}

#[test]
fn instance_overrides_do_not_leak_across_the_card_cache() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let mut deck = parse_spice_str(
        "parallel devices
.model dut nmos level=14 vth0=0.6 k1=0.53 k2=-0.0186 rshg=1
Vd d 0 0.8
Vg g 0 1
M1 d g 0 0 dut l=500n w=2u
M2 d g 0 0 dut l=500n w=2u m=3 rgatemod=1
M3 d g 0 0 dut l=500n w=2u temp=57
M4 d g 0 0 dut l=500n w=2u dtemp=30
M5 d g 0 0 dut l=500n w=2u",
        None,
    )?;
    deck.libraries.push(path.clone());
    let c = unsafe { deck.build_circuit()? };
    let x = c.dc(0., &Backend::Sparse)?;
    // Only M2 has an internal gate voltage.
    assert_eq!(x.len(), 5);
    let sample = |i| -> Result<_> {
        Ok(c.dc_opvars(i, &x, ["id", "gm", "gds", "cgg"])?
            .map(Option::unwrap))
    };
    let one = sample(0)?;
    for (single, triple) in one.into_iter().zip(sample(1)?) {
        close(triple, 3. * single);
    }
    assert_eq!(one, sample(4)?);
    assert_ne!(one, sample(2)?);
    assert_eq!(sample(2)?, sample(3)?);
    for instance in [
        "d g 0 dut",
        "d g 0 0 dut nf=1.2",
        "d g 0 0 dut u0=0.05",
        "d g 0 0 dut temp=-300",
    ] {
        let mut bad = parse_spice_str(&format!("invalid\n.model dut bsim4\nM1 {instance}"), None)?;
        bad.libraries.push(path.clone());
        assert!(unsafe { bad.circuit_builder() }.is_err(), "{instance}");
    }
    Ok(())
}

#[path = "../bsim4_ecl/noise.rs"]
mod noise;

fn mos_currents(src: &str, library: PathBuf, drains: &[&str]) -> Result<Vec<f64>> {
    let mut deck = parse_spice_str(src, None)?;
    assert!(deck.libraries.is_empty());
    deck.libraries.push(library);
    let run = |workers| -> Result<_> {
        let c = build_fixture(&deck)?;
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Sparse)?;
        assert!(x.iter().all(|v| v.is_finite()));
        let currents = drains.iter().map(|d| -x[c.branch(d).unwrap().0]).collect();
        Ok((
            currents,
            x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
        ))
    };
    let (currents, serial) = run(1)?;
    assert_eq!(serial, run(20)?.1);
    Ok(currents)
}

#[test]
fn bsim4_process_corners_at_shared_bin_edges_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    // Synthetic threshold corners keep the bin and polarity checks independent
    // of foundry cards. L and W/NF land exactly on the two shared edges.
    let corner = |name: &str, vn: f64, vp: f64| -> Result<_> {
        let mut src = format!(
            "BSIM4 {name}
.options scale=1u wnflag=1
.model nch.0 nmos level=54 lmin=.25u lmax=.5u wmin=.5u wmax=2u vth0=.9
.model nch.1 nmos level=54 lmin=.5u lmax=1u wmin=.5u wmax=2u vth0={vn}
.model pch.0 pmos level=54 lmin=.25u lmax=1u wmin=.5u wmax=1u vth0=-.9
.model pch.1 pmos level=54 lmin=.25u lmax=1u wmin=1u wmax=1.5u vth0=-{vp}
Vn n 0 1.2
Vp p 0 -1.2
Vnr nr 0 1.2
Vpr pr 0 -1.2
.subckt row n p nr pr
Mn n n 0 0 nch l=.5 w=2 nf=2
Mp p p 0 0 pch l=.5 w=2 nf=2
Mnr nr nr 0 0 nch.1 l=.5 w=2 nf=2
Mpr pr pr 0 0 pch.1 l=.5 w=2 nf=2
.ends
"
        );
        // Twenty full batches stamp the same four drain currents.
        for i in 0..320 {
            writeln!(src, "X{i} n p nr pr row").unwrap();
        }
        let ids = mos_currents(&src, path.clone(), &["vn", "vp", "vnr", "vpr"])?;
        assert!(ids[0] > 0. && ids[1] < 0., "{name}: {ids:?}");
        close(ids[0], ids[2]);
        close(ids[1], ids[3]);
        Ok([ids[0], -ids[1]])
    };
    let tt = corner("tt", 0.6, 0.6)?;
    let ff = corner("ff", 0.5, 0.5)?;
    let ss = corner("ss", 0.7, 0.7)?;
    for i in 0..2 {
        assert!(ff[i] > tt[i] && tt[i] > ss[i], "{ff:?} {tt:?} {ss:?}");
    }
    for (name, vn, vp, expected) in [
        ("fs", 0.5, 0.7, [ff[0], ss[1]]),
        ("sf", 0.7, 0.5, [ss[0], ff[1]]),
    ] {
        assert_eq!(
            corner(name, vn, vp)?.map(f64::to_bits),
            expected.map(f64::to_bits),
            "{name}"
        );
    }
    Ok(())
}

// Set ZAMS_GF180_MODEL_FILE to sm141064.ngspice to exercise the foundry
// wrappers as well as the standalone fixture. Only the pinned DSO is loaded.
#[test]
fn gf180_primitive_dc_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let fixture = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/support/gf180_bins.lib");
    let foundry = std::env::var_os("ZAMS_GF180_MODEL_FILE").map(PathBuf::from);
    for model in std::iter::once(fixture).chain(foundry) {
        let cards = format!(".lib '{}' typical", model.display());
        let mut src = format!(
            "GF180 nominal
.param fnoicor=0 sw_stat_global=0 sw_stat_mismatch=0
{cards}
Vn3 n3 0 3.3
Vp3 p3 0 -3.3
Vn6 n6 0 6
Vp6 p6 0 -6
Vnat nat 0 6
Rn3 n3 dn3 2
Rp3 p3 dp3 2
Rn6 n6 dn6 2
Rp6 p6 dp6 2
Rnat nat dnat 2
.subckt row dn3 dp3 dn6 dp6 dnat n3 p3 n6 p6 nat
Xn3 dn3 n3 0 0 gf180mcu_fd_pr__nfet_03v3 w=2u l=.28u nf=2
Xp3 dp3 p3 0 0 gf180mcu_fd_pr__pfet_03v3 w=2u l=.28u nf=2
Xn6 dn6 n6 0 0 gf180mcu_fd_pr__nfet_06v0 w=2u l=.6u
Xp6 dp6 p6 0 0 gf180mcu_fd_pr__pfet_06v0 w=2u l=.5u
Xnat dnat nat 0 0 gf180mcu_fd_pr__nfet_06v0_nvt w=2u l=1.8u
.ends
"
        );
        // 20 batches of 64 devices share the five free drain voltages.
        for i in 0..256 {
            writeln!(src, "X{i} dn3 dp3 dn6 dp6 dnat n3 p3 n6 p6 nat row").unwrap();
        }
        let ids = mos_currents(&src, path.clone(), &["vn3", "vp3", "vn6", "vp6", "vnat"])?;
        for (id, rail) in ids.iter().zip([3.3, -3.3, 6., -6., 6.]) {
            assert!((1e-6..1.).contains(&(2. * id / rail)), "{ids:?}");
        }
    }
    Ok(())
}

#[test]
fn gf180mcu_6v_bins_match_ngspice47_across_temperature() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    // Signed drain currents in A from ngspice-47, using unbinned BSIM4
    // 4.8.3 cards with the fixture's TOXE and VTH0, SI dimensions and NF=2.
    // The .7 um device sits on the shared length edge. The native device
    // needs W/NF >= .8 um, so dividing the width twice would miss its bin.
    for (temp, expected) in [
        (
            -40,
            [9.13179210e-6, 2.00836081e-5, -7.19629956e-6, 8.48112820e-5],
        ),
        (
            27,
            [7.59875306e-6, 1.57714083e-5, -5.66949248e-6, 6.18762950e-5],
        ),
        (
            125,
            [6.09395572e-6, 1.19482388e-5, -4.32445284e-6, 4.32267816e-5],
        ),
    ] {
        let mut src = format!(
            "GF180MCU 6 V devices
            .options scale=1u tnom=27
            .temp {temp}
            .param fnoicor=0 sw_stat_mismatch=0
            .lib 'tests/support/gf180_bins.lib' typical
            Vshort a 0 1.5
            Vedge b 0 1.5
            Vp c 0 -1.5
            Vnat d 0 1.5
            .subckt row a b c d
            Xshort a a 0 0 gf180mcu_fd_pr__nfet_06v0 l=.6 w=2 nf=2
            Medge b b 0 0 nfet_06v0 l=.7 w=2 nf=2
            Xp c c 0 0 gf180mcu_fd_pr__pfet_06v0 l=.5 w=2 nf=2
            Xnat d d 0 0 gf180mcu_fd_pr__nfet_06v0_nvt l=1.8 w=2 nf=2
            .ends
"
        );
        // Give each of the 20 workers a full 64-device batch.
        const ROWS: u32 = 320;
        for i in 0..ROWS {
            writeln!(src, "X{i} a b c d row").unwrap();
        }
        let ids = mos_currents(&src, path.clone(), &["vshort", "vedge", "vp", "vnat"])?;
        for (id, reference) in ids.into_iter().zip(expected) {
            close(id / f64::from(ROWS), reference);
        }
    }
    Ok(())
}

#[test]
fn bsim3v3_terminal_charge_and_capacitance_columns_balance() -> Result<()> {
    let lib = native::build_dir().join("bsim_charge.osdi");
    let mock =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c");
    native::compile(&mock, &lib, &["-DBSIM3_CHARGE"]);
    // Exercise a full batch per worker locally and the same probes on the
    // native BSIM3 card when available. Keep all four return paths visible.
    let native = std::env::var_os("ZAMS_BSIM3_OSDI").map(|p| (PathBuf::from(p), false));
    for (library, is_mock) in std::iter::once((lib, true)).chain(native) {
        let count = if is_mock { 20 * 64 } else { 1 };
        let mut src = String::from("BSIM3 charge\n.model nb nmos level=49 version=3.3.0\n");
        for i in 0..count {
            writeln!(src, "M{i} d g s b nb l=1u w=4u").unwrap();
        }
        let mut deck = parse_spice_str(&src, None)?;
        deck.libraries.push(library);
        let run = |workers| -> Result<_> {
            let c = build_fixture(&deck)?;
            c.set_osdi_workers(workers);
            let pins = ["d", "g", "s", "b"].map(|name| c.node(name).unwrap().0);
            let mut bits = Vec::new();
            for bulk in [-0.2, -0., 0., 0.05] {
                let mut x = c.initial();
                for (pin, v) in pins.into_iter().zip([0.8, 1.2, 0., bulk]) {
                    x[pin] = v;
                }
                let q = c.charges(&x)?;
                let (_, cap) = c.transient_jacobians(0., &x)?;
                assert!(q[pins[1]].abs() > 0. && cap.get(pins[1], pins[1]) > 0.);
                if is_mock {
                    // Missing a whole device would still leave a balanced stamp.
                    // Each gate stores 1 pF * 0.4 V + 3 pF * 1.2 V.
                    close(q[pins[1]], f64::from(count) * 4e-12);
                    close(cap.get(pins[1], pins[1]), f64::from(count) * 4e-12);
                }
                let mut check = |values: [f64; 4]| {
                    let norm: f64 = values.iter().map(|v| v.abs()).sum();
                    assert!(
                        norm.is_finite() && values.iter().sum::<f64>().abs() <= 1e-9 * norm,
                        "Vbs={bulk:?}, terminals={values:?}"
                    );
                    bits.extend(values.map(f64::to_bits));
                };
                check(pins.map(|i| q[i]));
                for j in pins {
                    check(pins.map(|i| cap.get(i, j)));
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn bsim3v3_native_geometry_bins() -> Result<()> {
    const ROWS: usize = 256;
    let mut src = String::from("BSIM3 native binning
.model nb.1 nmos level=8 version=3.3.0 binunit=1 tox=8n vtho=.5 lvtho=.1 wvtho=.08 pvtho=.04 lmin=.2u lmax=1u wmin=.2u wmax=5u
.model nb.2 nmos level=49 version=3.3 binunit=1 tox=8n vth0=.5 lmin=1u lmax=2u wmin=.2u wmax=5u
.model reference nmos level=49 tox=8n vth0=.78
.model pb pmos level=53 tox=8n vth0=-.5
.model pt.1 pmos level=53 version=3.3.0 tox=8n vth0=-.8 lmin=.5u lmax=2u wmin=1u wmax=2u
.model pt.2 pmos level=53 version=3.3.0 tox=8n vth0=-.5 tnom=35 lmin=.5u lmax=2u wmin=2u wmax=4u
.temp 27
Vd d 0 1.5
Vr r 0 1.5
Vg g 0 2
Vp p 0 -1.5
Vb b 0 1.5
Vsi si 0 1.5
Vcold cold 0 -1.5
Vcoldref coldref 0 -1.5
Vhot hot 0 -1.5
Vhotref hotref 0 -1.5
.model metric nmos level=49 binunit=2 tox=8n vth0=.5 lvth0=1e-7 wvth0=8e-8 pvth0=4e-14
.subckt devices d g r p b si cold coldref hot hotref
M1 d g 0 0 nb l=.5u w=2u
M2 r g 0 0 reference l=.5u w=2u
M3 p p 0 0 pb l=1u w=2u
M4 b g 0 0 nb l=1u w=2u
M5 si g 0 0 metric l=.5u w=2u
M6 cold p 0 0 pt l=1u w=2u dtemp=-67
M7 coldref p 0 0 pt.2 l=1u w=2u temp=-40
M8 hot p 0 0 pt l=1u w=2u dtemp=98
M9 hotref p 0 0 pt.2 l=1u w=2u temp=125
.ends
");
    for i in 0..ROWS {
        writeln!(src, "X{i} d g r p b si cold coldref hot hotref devices").unwrap();
    }
    let deck = parse_spice_str(&src, None)?;
    let elements = deck.elements();
    let elements: Vec<_> = elements.iter().filter(|e| e.kind == 'm').collect();
    assert_eq!(elements.len(), ROWS * 9);
    for row in elements.as_chunks::<9>().0 {
        assert_eq!(row[0].args[0], "nb%2e1");
        assert_eq!(row[3].args[0], "nb%2e2");
        assert!(row[5..].iter().all(|m| m.args[0] == "pt%2e2"));
    }
    let Some(path) = std::env::var_os("ZAMS_BSIM3_OSDI") else {
        return Ok(());
    };
    let ids = mos_currents(
        &src,
        path.into(),
        &[
            "vd", "vr", "vp", "vb", "vsi", "vcold", "vcoldref", "vhot", "vhotref",
        ],
    )?;
    assert!(ids[0] > 1e-6 && ids[2] < -1e-6 && ids[3] > 1e-6, "{ids:?}");
    close(ids[0], ids[1]);
    close(ids[4], ids[1]);
    // Matching explicit and automatic bins must agree at each local
    // temperature, without sharing a cached current across temperatures.
    close(ids[5], ids[6]);
    close(ids[7], ids[8]);
    // ngspice-47, unbinned level 49 with the pt.2 parameters and TNOM=35.
    // Use separate .temp runs at -40 and 125 to check local temperature.
    close(ids[5] / ROWS as f64, -4.59920874e-5);
    close(ids[7] / ROWS as f64, -2.07878812e-5);
    Ok(())
}

#[test]
fn gf180_scaled_bin_charge_and_correlated_noise_match_explicit_member() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let run = |model: &str, local: &str, workers| -> Result<_> {
        let mut deck = parse_spice_str(
            &format!(
                "GF180 shared edge
            .options scale=1u temp=27 tnom=25
            .model nmos_3p3.0 nmos level=54 lmin=.28u lmax=1u wmin=.5u wmax=1u vth0=.8
            .model nmos_3p3.1 nmos level=54 lmin=.28u lmax=1u wmin=1u wmax=4u
            + version=4.83 vth0=.55 k1=.53 k2=-.0186 tnoimod=2 fnoimod=0 kf=0
            Vdd dd 0 1.8
            Vin src 0 1 AC 1
            Rd dd d 50
            Rg src g 50
            M1 d g 0 0 {model} w=2 l=.5 nf=2 {local}
            M2 d g 0 0 {model} w=4 l=.5 nf=4 {local}"
            ),
            None,
        )?;
        deck.libraries.push(path.clone());
        let c = build_fixture(&deck)?;
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Sparse)?;
        let q = c.charges(&x)?;
        assert!(q.iter().all(|v| v.is_finite()) && q.iter().any(|v| *v != 0.));
        let output = (c.node("d").unwrap(), zams_solve::GROUND);
        let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e9).collect();
        let ranked =
            c.ranked_noise_sweep(&grid, output, "vin", usize::MAX, workers, &Backend::Sparse)?;
        let mut bits: Vec<_> = x.into_iter().chain(q).map(f64::to_bits).collect();
        for p in ranked {
            assert_eq!(
                p.contributors
                    .iter()
                    .filter(|(name, v)| name.ends_with(".corl") && *v > 0.)
                    .count(),
                2
            );
            let hz = p.point.frequency_hz;
            let scalar =
                c.noise_sweep_with_workers(&[hz], output, "vin", workers, &Backend::Sparse)?[0];
            let psd = |p: zams_solve::NoisePoint| [p.output_psd, p.input_psd].map(f64::to_bits);
            assert_eq!(psd(p.point), psd(scalar), "at {hz} Hz");
            bits.extend(psd(scalar));
        }
        Ok(bits)
    };
    let reference = run("nmos_3p3.1", "temp=57", 1)?;
    for workers in [1, 20] {
        assert_eq!(
            run("gf180mcu_fd_pr__nfet_03v3", "dtemp=30", workers)?,
            reference
        );
    }
    Ok(())
}

// Cross the 256-point native tape boundary with unsorted, repeated frequencies.
// Compare each returned row with a fresh scalar solve at the requested frequency.
fn check_binned_noise(
    deck: &SpiceDeck,
    source: &str,
    check: impl Fn(f64, &[(std::sync::Arc<str>, f64)]),
) -> Result<()> {
    let frequencies = [1e6, 1., 1., 1e6, 1.];
    let grid: Vec<_> = frequencies.into_iter().cycle().take(259).collect();
    let bits =
        |p: zams_solve::NoisePoint| [p.frequency_hz, p.output_psd, p.input_psd].map(f64::to_bits);
    let run = |workers| -> Result<_> {
        let c = build_fixture(deck)?;
        c.set_osdi_workers(workers);
        let output = (c.node("d").unwrap(), zams_solve::GROUND);
        let scalar = |hz| -> Result<_> {
            let p =
                c.noise_sweep_with_workers(&[hz], output, source, workers, &Backend::Sparse)?[0];
            assert!(p.output_psd > 0. && p.input_psd > 0.);
            Ok(bits(p))
        };
        let low = scalar(1.)?;
        let high = scalar(1e6)?;
        // Reject DC even for a card with zero flicker power. The offending
        // index refers to the original grid, before sorting for the tape.
        let err = c
            .ranked_noise_sweep(
                &[1e6, 1., -0.0],
                output,
                source,
                1,
                workers,
                &Backend::Sparse,
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("frequency[2]=-0 Hz"), "{err}");
        let rows =
            c.ranked_noise_sweep(&grid, output, source, usize::MAX, workers, &Backend::Sparse)?;
        assert_eq!(rows.len(), grid.len());
        for (row, &hz) in rows.iter().zip(&grid) {
            assert_eq!(bits(row.point), if hz == 1. { low } else { high });
            check(hz, &row.contributors);
        }
        Ok(rows)
    };
    for (a, b) in run(1)?.iter().zip(run(20)?) {
        assert_eq!(bits(a.point), bits(b.point));
        assert_eq!(a.contributors.len(), b.contributors.len());
        for ((name, x), (other, y)) in a.contributors.iter().zip(&b.contributors) {
            assert_eq!((name, x.to_bits()), (other, y.to_bits()));
        }
    }
    Ok(())
}

#[test]
fn gf180mcu_pfet_noise_bins_match_ngspice47() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    // ngspice-47, unbinned level 54 PMOS, W in um and NF=2. The last
    // two columns are onoise.m1.id and onoise.m1.1overf in V/sqrt(Hz)
    // at 1 Hz. Transfer magnitude changes by < 1e-9 through 1 MHz.
    for (temp, w, thermal, flicker) in [
        (-40, 1, 1.0972198270e-9, 0.),
        (125, 1, 1.0156363530e-9, 0.),
        (-40, 2, 1.5752648670e-9, 4.0367416266e-5),
        (125, 2, 1.4573408748e-9, 3.1378481797e-5),
    ] {
        let mut deck = parse_spice_str(
            &format!(
                "GF180MCU per-finger width
            .options scale=1u wnflag=1 tnom=25 temp={temp}
            .model pmos_3p3.1 pmos level=54 lmin=.28u lmax=1u wmin=.5u wmax=1u
            + version=4.83 vth0=-.55 k1=.53 k2=-.0186 tnoimod=0 fnoimod=0 kf=-0.0 ef=1
            .model pmos_3p3.2 pmos level=54 lmin=.28u lmax=1u wmin=1u wmax=2u
            + version=4.83 vth0=-.55 k1=.53 k2=-.0186 tnoimod=0 fnoimod=0 kf=1e-25 ef=1
            Vdd dd 0 -1.8
            Vin g 0 -1 AC 1
            Rd dd d 1k
            M1 d g 0 0 gf180mcu_fd_pr__pfet_03v3 w={w} l=.5 nf=2"
            ),
            None,
        )?;
        let kf = deck.models["pmos_3p3%2e1"]
            .numeric
            .iter()
            .find(|(k, _)| k == "kf")
            .unwrap()
            .1;
        assert_eq!(kf.to_bits(), (-0.0_f64).to_bits());
        deck.libraries.push(path.clone());
        check_binned_noise(&deck, "vin", |hz, sources| {
            let power = |name: &str| sources.iter().find(|(k, _)| k.starts_with(name)).unwrap().1;
            close(power("osdi[0].thermal[").sqrt(), thermal);
            let actual = power("osdi[0].flicker[");
            if flicker == 0. {
                assert_eq!(actual.to_bits(), (-0.0_f64).to_bits());
            } else {
                close((actual * hz).sqrt(), flicker);
            }
        })?;
    }
    Ok(())
}

#[test]
fn bsim3v3_noise_uses_selected_tnom_scaled_area_and_local_temperature() -> Result<()> {
    let lib = bsim3_noise_fixture();
    let mut src = String::from(
        "BSIM3v3 noise adapter
        .options scale=1u temp=27 tnom=10
        .model n.1 nmos level=8 version=3.3.0 lmin=.5u lmax=1u wmin=1u wmax=4u
        .model n.2 nmos level=49 version=3.3.0 lmin=1u lmax=2u wmin=1u wmax=2u tnom=25
        .model n.3 nmos level=53 version=3.3.0 lmin=1u lmax=2u wmin=2u wmax=4u tnom=50
        Iin 0 d 1 AC 1
        .subckt row d
        Ma d 0 0 0 n l=.5 w=2 dtemp=-0.0
        Mb d 0 0 0 n l=1 w=1 dtemp=-67
        Mc d 0 0 0 n l=1 w=2 dtemp=98
        Md d 0 0 0 n l=2 w=4 temp=-40
        .ends
",
    );
    // Twenty parallel 1 S branches. The two devices on n.3 share a
    // nominal temperature, but have distinct operating temperatures.
    for i in 0..5 {
        writeln!(src, "X{i} d row").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(lib);
    check_binned_noise(&deck, "iin", |hz, sources| {
        assert_eq!(sources.len(), 40);
        for i in 0..20 {
            let (temp, nominal, area) = [
                (27., 10., 1e-12),
                (-40., 25., 1e-12),
                (125., 50., 2e-12),
                (-40., 50., 8e-12),
            ][i % 4];
            let kelvin = temp + 273.15;
            let white = 4. * 1.380649e-23 * kelvin;
            let flicker = 1e-30 * kelvin / (nominal + 273.15) / (area * hz);
            for (label, expected) in [("thermal[0]", white), ("flicker[1]", flicker)] {
                let name = format!("osdi[{i}].{label}");
                let actual = sources.iter().find(|(k, _)| **k == name).unwrap().1;
                let ratio = actual * 20. * 20. / expected;
                assert!((ratio - 1.).abs() < 1e-12, "{name} at {hz} Hz: {ratio}");
            }
        }
    })
}

fn temperature_points(body: &str) -> Result<zams_solve::SpiceTemplate> {
    let template = zams_solve::SpiceTemplate::from_lines(
        std::iter::once(".temp -40 27 125")
            .chain(body.trim().lines())
            .map(|line| zams_solve::SpiceLine {
                text: line.trim().into(),
                source: None,
            })
            .collect(),
    )?;
    assert_eq!(template.grid().point_count(), 3);
    Ok(template)
}

#[test]
fn gf180mcu_nfet_temperature_sweep_matches_explicit_noise_bin() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let cards = temperature_points(
        "
        .options scale=1u wnflag=1 tnom=25
        .model nmos_3p3.1 nmos level=54 lmin=.28u lmax=1u wmin=.5u wmax=1u vth0=.8
        .model nmos_3p3.2 nmos level=54 lmin=.28u lmax=1u wmin=1u wmax=2u \
          version=4.83 vth0=.55 k1=.53 k2=-.0186 tnoimod=0 fnoimod=0 kf=-0.0
        Vdd dd 0 1.8
        Vin g 0 1 AC 1
        Rd dd d 1k
        M1 d g 0 0 gf180mcu_fd_pr__nfet_03v3 w=2 l=.5 nf=2 dtemp=5
        Rref dd ref 1k
        M2 ref g 0 0 nmos_3p3.2 w=2 l=.5 nf=2 temp={temp+5}",
    )?;
    let mut drain_voltages = Vec::new();
    for index in [0, 1, 2, 0] {
        let mut deck = cards.point(index)?;
        deck.libraries.push(path.clone());
        let run = |workers| -> Result<_> {
            let c = build_fixture(&deck)?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Sparse)?;
            let d = c.node("d").unwrap();
            let reference = c.node("ref").unwrap();
            assert!(x[d.0] > 0. && x[d.0] < 1.8);
            close(x[d.0], x[reference.0]);
            let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e3).collect();
            let noise = |node| {
                c.ranked_noise_sweep(
                    &grid,
                    (node, zams_solve::GROUND),
                    "vin",
                    usize::MAX,
                    workers,
                    &Backend::Sparse,
                )
            };
            let rows = noise(d)?;
            let refs = noise(reference)?;
            assert_eq!(rows.len(), grid.len());
            assert_eq!(refs.len(), grid.len());
            let mut bits: Vec<_> = x.into_iter().map(f64::to_bits).collect();
            for (row, other) in rows.iter().zip(refs) {
                assert!(row.point.output_psd > 0. && row.point.input_psd > 0.);
                close(row.point.output_psd, other.point.output_psd);
                close(row.point.input_psd, other.point.input_psd);
                let power = |prefix: &str| {
                    row.contributors
                        .iter()
                        .find(|(name, _)| name.starts_with(prefix))
                        .unwrap()
                        .1
                };
                assert!(power("osdi[0].thermal[") > 0.);
                assert_eq!(power("osdi[0].flicker[").to_bits(), (-0.0_f64).to_bits());
                bits.extend(
                    [
                        row.point.frequency_hz,
                        row.point.output_psd,
                        row.point.input_psd,
                    ]
                    .map(f64::to_bits),
                );
                bits.extend(row.contributors.iter().map(|(_, v)| v.to_bits()));
            }
            Ok((bits[d.0], bits))
        };
        let serial = run(1)?;
        assert_eq!(serial, run(20)?);
        drain_voltages.push(serial.0);
    }
    assert_ne!(drain_voltages[0], drain_voltages[1]);
    assert_ne!(drain_voltages[1], drain_voltages[2]);
    assert_eq!(drain_voltages[0], drain_voltages[3]);
    Ok(())
}

#[test]
fn bsim3v3_temperature_sweep_separates_ambient_offset_and_fixed_noise() -> Result<()> {
    let lib = bsim3_noise_fixture();
    let cards = temperature_points(
        "
        .options scale=1u tnom=10
        .model p.1 pmos level=53 version=3.3.0 lmin=.5u lmax=2u wmin=1u wmax=4u tnom=35
        Iin 0 d 1 AC 1
        Ma d 0 0 0 p l=.5 w=2 dtemp=-0.0
        Mb d 0 0 0 p l=1 w=2 dtemp=15
        Mc d 0 0 0 p l=2 w=4 temp=27",
    )?;
    for index in [0, 1, 2, 0] {
        let mut deck = cards.point(index)?;
        deck.libraries.push(lib.clone());
        let ambient = [-40., 27., 125.][index];
        // Three parallel 1 S mock channels give a transimpedance of 1/3 ohm.
        check_binned_noise(&deck, "iin", |hz, sources| {
            assert_eq!(sources.len(), 6);
            for (i, (temp, area)) in [(ambient, 1e-12), (ambient + 15., 2e-12), (27., 8e-12)]
                .into_iter()
                .enumerate()
            {
                let kelvin = temp + 273.15;
                for (label, expected) in [
                    ("thermal[0]", 4. * 1.380649e-23 * kelvin),
                    ("flicker[1]", 1e-30 * kelvin / (35. + 273.15) / (area * hz)),
                ] {
                    let name = format!("osdi[{i}].{label}");
                    let actual = sources.iter().find(|(k, _)| **k == name).unwrap().1;
                    assert!(
                        (actual * 9. / expected - 1.).abs() < 1e-12,
                        "{name} at {hz} Hz, {ambient} C"
                    );
                }
            }
        })?;
    }
    Ok(())
}

#[test]
fn tr1um_temperature_sweep_rejects_partial_noise_after_dc() -> Result<()> {
    let cards = temperature_points(
        "
        .options scale=1u tnom=50 gmin=1e-30
        .model tr.1 nmos level=1 lmin=1u lmax=2u wmin=1u wmax=4u \
          tnom=27 vto=.45 kp=100u lambda=.02 tox=10n ld=.1u
        Vd d 0 1
        Vin g 0 1.2 AC 1
        M1 d g 0 0 tr l=1.2 w=4 dtemp=-0.0
        Rd d out 1k",
    )?;
    // Same ngspice-47 bias and effective L as the TR-1um geometry regression.
    for index in [0, 1, 2, 0] {
        let deck = cards.point(index)?;
        let run = |workers| -> Result<_> {
            let c = build_fixture(&deck)?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Sparse)?;
            let id = -x[c.branch("vd").unwrap().0];
            let expected = [1.397772092850943e-4, 1.1475000001e-4, 9.616317754194521e-5][index];
            assert!((id / expected - 1.).abs() < 2e-12, "{id} vs {expected}");
            let err = c
                .noise_sweep_with_workers(
                    &[1., 1e6],
                    (c.node("out").unwrap(), zams_solve::GROUND),
                    "vin",
                    workers,
                    &Backend::Sparse,
                )
                .unwrap_err()
                .to_string();
            // Vd clamps the drain, so Vin has zero gain to the load.
            // Even with channel noise available, input referral is undefined.
            assert!(
                err.contains("undefined noise input referral")
                    && err.contains("zero or non-finite gain from vin"),
                "{err}"
            );
            Ok((x.into_iter().map(f64::to_bits).collect::<Vec<_>>(), err))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

fn bsim3_noise_fixture() -> PathBuf {
    let lib = native::build_dir().join("bsim3v3.osdi");
    let mock =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c");
    native::compile(&mock, &lib, &["-DVERSION_04"]);
    lib
}
