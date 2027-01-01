use super::*;
use crate::{Config, Method, Simulator};

#[test]
fn tral_default_trace_and_disk() -> Result<()> {
    // Recorded with the pre-certification four-counter disk format. The
    // static_params_hash slot (bytes 16..24) embeds the host-compiled mock
    // .osdi file hash, so check it separately and hash all compiler-independent
    // header and payload bytes.
    for (count, hash, len, portable_checksum) in [
        (
            1,
            3880648133903247015,
            416,
            [74, 42, 222, 228, 226, 71, 234, 127],
        ),
        (
            32,
            11661718534949750861,
            5004,
            [219, 165, 92, 74, 168, 230, 57, 231],
        ),
    ] {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let h = 2f64.powi(-20);
        for i in 0..count {
            let p = b.node(&format!("p{i}"));
            b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 25.)?;
            b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (16. * h, 1e-6)]));
            b.capacitor(p, GROUND, 1e-9);
        }
        let cfg = Config {
            method: Method::BackwardEuler,
            tral: Some(Default::default()),
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        for _ in 0..8 {
            sim.step(16. * h)?;
        }
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        assert_eq!(sim.trajectory_hash, hash);
        // Check the entire new policy field separately. Both its artifact
        // digest and static_params_hash bind the compiler-specific .osdi.
        let record = zams_api::encode_solvpol2(&sim.circuit.resolved_policy(&sim.config)?)
            .map_err(crate::error)?;
        assert_eq!(disk.len(), len + 8 + record.len());
        let start = len - 16;
        assert_eq!(
            &disk[start..start + 8],
            &(record.len() as u64).to_le_bytes()
        );
        assert_eq!(&disk[start + 8..disk.len() - 16], record);
        let (body, tail) = disk.split_last_chunk::<8>().unwrap();
        assert_eq!(*tail, crate::fnv1a(crate::FNV_OFFSET, body).to_le_bytes());
        assert_eq!(
            &body[16..24],
            &sim.checkpoint(&[])?.static_params_hash().to_le_bytes()
        );
        let prefix = crate::fnv1a(crate::FNV_OFFSET, &body[..16]);
        let payload = crate::fnv1a(prefix, &body[24..start]);
        let portable = crate::fnv1a(payload, &body[body.len() - 8..]);
        assert_eq!(portable.to_le_bytes(), portable_checksum);
        let stats = sim.tral_stats();
        assert!(stats.latent_hits > 0);
        assert_eq!((stats.certify_evals, stats.defect_wakes), (0, 0));
    }
    Ok(())
}

fn certified() -> TralConfig {
    TralConfig {
        certify: true,
        ..Default::default()
    }
}

fn quadratic(count: usize) -> Result<(CircuitBuilder, Vec<Node>)> {
    let mut b = tests::delayed_resistor("quadratic")?;
    let mut nodes = Vec::new();
    for i in 0..count {
        let p = b.node(&format!("p{i}"));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        nodes.push(p);
    }
    Ok((b, nodes))
}

#[test]
fn clocked_noise_preserves_nonlinear_charge_on_a_clamped_pin() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    let [gate, out, rail] = ["gate", "out", "rail"].map(|name| b.node(name));
    b.voltage(gate, GROUND, Source::Dc(0.85));
    b.voltage(rail, GROUND, Source::Dc(0.45));
    b.resistor(rail, out, 20e3);
    b.capacitor(out, GROUND, 4e-15);
    let coef = 1e-15;
    b.add_osdi_instance(
        "quadratic",
        &[("qcoef".into(), coef)],
        &[],
        &[],
        &[gate, out],
        27.,
    )?;
    let c = b.build()?;
    let run = |method, osdi_workers, restart| -> Result<_> {
        let cfg = Config {
            method,
            osdi_workers,
            white_noise_seed: Some(1),
            noise_fmax: Some(1e9),
            tral: Some(Default::default()),
            initial_step: 1e-10,
            max_step: 1e-10,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
        let mut trace = Vec::new();
        // Keep the stop past intermediate edges. A caller stop already
        // synchronizes TRAL and would conceal an affine jump target.
        while sim.time < 4e-9 {
            let cells = sim.stats.cell_limited_steps;
            sim.step(4e-9)?;
            if restart && sim.stats.accepted == 2 {
                sim = sim.worker_clone(&sim.checkpoint(&[])?)?;
            }
            if cells != sim.stats.cell_limited_steps {
                let v = sim.voltage(gate) - sim.voltage(out);
                assert_eq!(
                    sim.accepted_charge()[gate.0].to_bits(),
                    (coef * v * v).to_bits(),
                    "{method:?} at cell {cells}, threads={osdi_workers}, restart={restart}"
                );
                trace.push((sim.trajectory_hash, sim.voltage(out).to_bits()));
            }
        }
        assert_eq!(trace.len(), 8);
        assert!(trace.windows(2).any(|s| s[0].1 != s[1].1));
        assert!(sim.tral_stats().latent_hits > 0);
        Ok(trace)
    };
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let expected = run(method, 1, false)?;
        assert_eq!(expected, run(method, 4, false)?);
        assert_eq!(expected, run(method, 4, true)?);
    }
    Ok(())
}

#[test]
fn static_newton_wakes_the_incremental_baseline_without_scattering_charge() -> Result<()> {
    let c = quadratic(32)?.0.build()?;
    let x = vec![0.125; 32];
    let mut w = c.workspace.lock().unwrap();
    let n = w.native.as_mut().unwrap();
    let cfg = TralConfig {
        enable_incremental_scatter: true,
        ..Default::default()
    };
    n.begin_trial(cfg, None, 0., false);
    n.eval(0., &x, EvalMode::SAMPLE, 0., false)?;
    let image = n.finish_trial().unwrap();
    n.begin_trial(cfg, Some(&image), 1., false);
    n.eval(1., &x, EvalMode::SAMPLE, 0., true)?;
    assert!(n.has_latent() && n.baseline.valid);
    assert!(n.baseline.jq.iter().any(|&v| v != 0.));
    // Static selection wakes all anchors today. Exercise the empty charge
    // slice directly as well, while the latent writers are still present.
    let mut jr = vec![0.; n.jr.len()];
    let plan = n.plan.latent.get().unwrap();
    plan.add_terms(&n.devices, &image, 1, None, &mut jr, &mut [])?;
    assert_eq!(jr, n.baseline.jr);

    n.poison_jq();
    let dc = EvalMode {
        analysis: Analysis::Dc,
        ..EvalMode::SAMPLE
    };
    n.eval(1., &x, dc, 0., true)?;
    assert!(!n.has_latent() && !n.baseline.valid);
    assert!(n.jq_dirty && n.jq_csc.iter().all(|v| v.is_nan()));
    assert!(n.jr.iter().all(|v| v.is_finite()));
    Ok(())
}

#[test]
fn certified_samples_replace_affine_jacobians_in_both_scatter_paths() -> Result<()> {
    let bits = |n: &Native| {
        n.f.iter()
            .chain(&n.q)
            .chain(&n.local_charge)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    for count in [1, 128] {
        let c = quadratic(count)?.0.build()?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        assert_eq!(n.colors.is_some(), count > 1);
        let zero = vec![0.; count];
        let x = vec![0.0005; count];
        n.eval(1., &x, EvalMode::SAMPLE, 0., false)?;
        let reference = bits(n);
        n.begin_trial(certified(), None, 0., false);
        n.eval(0., &zero, EvalMode::SAMPLE, 0., false)?;
        let anchor = n.finish_trial().unwrap();
        for colored in [true, false] {
            if !colored {
                n.colors = None;
            }
            for certify in [false, true] {
                let cfg = TralConfig {
                    certify,
                    ..Default::default()
                };
                n.begin_trial(cfg, Some(&anchor), 1., false);
                n.eval(1., &x, EvalMode::SAMPLE, 0., true)?;
                assert!(n.sample_affine);
                let affine = bits(n);
                assert_ne!(affine, reference);
                let before = n.residual_evals;
                n.eval(1., &x, EvalMode::SAMPLE, 0., false)?;
                n.eval(1., &x, EvalMode::SAMPLE, 0., false)?;
                assert_eq!(n.residual_evals, before + u64::from(certify));
                assert_eq!(&bits(n), if certify { &reference } else { &affine });
                assert!(n.has_latent() && n.active_columns.is_empty());
                assert!(n.devices.iter().all(|d| d.candidate.is_none()));
            }
            n.begin_trial(certified(), Some(&anchor), 1., false);
            n.eval(1., &x, EvalMode::SAMPLE, 0., true)?;
            let (current, _) = n.sample_endpoint(1., &x, 0., n.generation, false)?;
            assert!(!current);
            assert_eq!(bits(n), reference);
            assert!(!n.sample_affine);
        }
        assert_eq!(n.tral_stats.certify_evals, 4 * count as u64);
        assert_eq!(n.tral_stats.latent_hits, 6 * count as u64);
        assert_eq!(n.tral_stats.active_evals, 6 * count as u64);
    }
    Ok(())
}

#[test]
fn certified_gate_latches_before_region_exit_and_rejects_bad_roots() -> Result<()> {
    let c = quadratic(1)?.0.build()?;
    let run = |tral: Option<TralConfig>, target: f64| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.configure_tral(tral);
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[0.])?;
        let image = c.finish_tral();
        c.begin_tral(image.as_ref(), 1., false);
        let (x, report) = c
            .factored_stage(
                1.,
                &[0.],
                2f64.powi(20),
                &[target * 2f64.powi(-26)],
                &Backend::Sparse,
                &mut None,
            )
            .map_err(|e| e.cause)?;
        assert!(report.iterations < 30);
        assert_eq!(c.newton_timing().chord_solves, 0);
        Ok((x[0], report.iterations, c.tral_stats()))
    };

    // The first update and native imbalance (v^2) are below their floors.
    // The tiny tangent amplifies that imbalance beyond the voltage tolerance.
    let target = 5e-7;
    for rho_v in [target / 2., target * 2.] {
        let cfg = TralConfig {
            rho_v,
            ..certified()
        };
        let (v, iterations, stats) = run(Some(cfg), target)?;
        assert!(iterations > 1 && v < 0.75 * target);
        assert_eq!(stats.latent_hits, 1);
        assert_eq!(stats.wake_events, 1);
        assert_eq!(stats.defect_wakes, u64::from(rho_v > target));
        assert_eq!(stats.certify_evals, stats.defect_wakes);
    }

    // Now the affine root is far inside a wide radius but fails physical KCL.
    let cfg = TralConfig {
        rho_v: 0.1,
        ..Default::default()
    };
    let target = 0.01;
    let (reference, _, _) = run(None, target)?;
    let (affine, _, _) = run(Some(cfg), target)?;
    let (v, _, stats) = run(
        Some(TralConfig {
            certify: true,
            ..cfg
        }),
        target,
    )?;
    assert!((affine - reference).abs() > 0.009);
    assert!((v - reference).abs() <= 1e-6 + 1e-4 * reference.abs());
    assert_eq!(stats.defect_wakes, 1);
    assert_eq!(stats.wake_events, 1);
    Ok(())
}

fn ramp(count: usize) -> Result<Circuit> {
    let (mut b, nodes) = quadratic(count)?;
    for p in nodes {
        b.resistor(p, GROUND, 1024.);
        b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (16. * H, 16e-6)]));
    }
    b.build()
}

const H: f64 = 1. / 1048576.;

fn fixed(tral: Option<TralConfig>) -> Config {
    Config {
        method: Method::BackwardEuler,
        backend: Backend::Sparse,
        adaptive: false,
        initial_step: H,
        max_step: H,
        tral,
        ..Default::default()
    }
}

fn trace(sim: &mut Simulator, steps: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    for _ in 0..steps {
        sim.step(16. * H)?;
        bits.push(sim.trajectory_hash);
        bits.extend(
            sim.x
                .iter()
                .chain(sim.accepted_charge())
                .map(|v| v.to_bits()),
        );
    }
    Ok(bits)
}

#[test]
fn certified_trajectory_and_work_are_independent_of_scatter_and_workers() -> Result<()> {
    let count = 128;
    let circuit = ramp(count)?;
    let run = |tral, osdi_workers, colored: bool| -> Result<_> {
        let config = Config {
            osdi_workers,
            ..fixed(tral)
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        if !colored {
            assert!(sim
                .circuit
                .workspace
                .lock()
                .unwrap()
                .native
                .as_mut()
                .unwrap()
                .colors
                .take()
                .is_some());
        }
        let bits = trace(&mut sim, 12)?;
        let stats = sim.tral_stats();
        let refs = sim.circuit.sparse_calls().1;
        assert_eq!(
            stats.total_device_evals,
            stats.active_evals + stats.latent_hits
        );
        Ok((bits, stats, refs))
    };
    let cfg = TralConfig {
        rho_v: 0.1,
        ..Default::default()
    };
    let modes = [
        None,
        Some(cfg),
        Some(TralConfig {
            certify: true,
            ..cfg
        }),
    ];
    let mut traces = Vec::new();
    for mode in modes {
        let expected = run(mode, 1, true)?;
        eprintln!("TRAL {mode:?} {:?}, {} refactors", expected.1, expected.2);
        for workers in [1, 2, 7, 20] {
            for colored in [true, false] {
                if workers != 1 || !colored {
                    assert_eq!(run(mode, workers, colored)?, expected);
                }
            }
        }
        if mode.is_some_and(|cfg| cfg.certify) {
            let stats = expected.1;
            assert!(stats.latent_hits > 0 && stats.certify_evals > 0 && stats.defect_wakes > 0);
        }
        traces.push(expected.0);
    }
    let error = |mode: usize| {
        traces[0]
            .chunks_exact(1 + count * 2)
            .zip(traces[mode].chunks_exact(1 + count * 2))
            .flat_map(|(a, b)| a[1..=count].iter().zip(&b[1..=count]))
            .map(|(&a, &b)| {
                let v = f64::from_bits(a);
                (v - f64::from_bits(b)).abs() / (1e-6 + 1e-4 * v.abs())
            })
            .fold(0., f64::max)
    };
    eprintln!(
        "max voltage error in Newton tolerances: affine {}, certified {}",
        error(1),
        error(2)
    );
    assert!(error(2) < 3. && error(2) < error(1));
    Ok(())
}

#[test]
fn certified_partial_batch_restart_matches_serial_trace_zero_ulp() -> Result<()> {
    let circuit = ramp(606)?;
    let mut reference = None;
    for osdi_workers in [1, 4, 8, 12, 20] {
        let config = Config {
            osdi_workers,
            ..fixed(Some(certified()))
        };
        let mut warm = Simulator::new(circuit.worker_clone()?, config.clone(), vec![], true)?;
        let mut bits = trace(&mut warm, 5)?;
        let mut disk = Vec::new();
        warm.save_analog(&mut disk)?;
        // Each checkpoint belongs to its configured budget. Compare the
        // trajectory hashes, voltages and accepted charges across budgets.
        let (mut cold, _) =
            Simulator::from_analog_checkpoint(circuit.worker_clone()?, config, true, &disk[..])?;
        let rest = trace(&mut warm, 6)?;
        assert_eq!(trace(&mut cold, 6)?, rest, "{osdi_workers}T restart");
        bits.extend(rest);
        assert_eq!(
            reference.get_or_insert_with(|| bits.clone()),
            &bits,
            "{osdi_workers}T"
        );
    }
    Ok(())
}

#[test]
fn certified_checkpoint_tags_counters_and_replay() -> Result<()> {
    let c = ramp(8)?;
    let make = |cfg| Simulator::new(c.worker_clone()?, fixed(Some(cfg)), vec![], true);
    let mut plain = make(TralConfig::default())?;
    let mut sim = make(certified())?;
    let old = plain.checkpoint(&[])?;
    let cp = sim.checkpoint(&[])?;
    let base = plain.test_params_with_policy(Some(&sim))?;
    assert_ne!(base, old.static_params_hash());
    assert_ne!(cp.static_params_hash(), old.static_params_hash());
    let mut combined = make(certified())?;
    combined.config.step_ladder = true;
    combined.config.chord_depth = 2;
    combined.config.condense = true;
    let mut all = crate::fingerprint::Digest(plain.test_params_with_policy(Some(&combined))?);
    for (tag, value) in [
        (*b"STEPGRID", 8),
        (*b"CHORDDEP", 2),
        (*b"TRALCERT", 1),
        (*b"CONDENSE", 1),
    ] {
        let pair = [u64::from_le_bytes(tag), value];
        let mut single = crate::fingerprint::Digest(base);
        single.words(&pair);
        assert_eq!(cp.static_params_hash() == single.0, tag == *b"TRALCERT");
        all.words(&pair);
    }
    assert_eq!(combined.checkpoint(&[])?.static_params_hash(), all.0);
    assert!(plain.resume(&cp).is_err());
    assert!(sim.resume(&old).is_err());
    let mut legacy = Vec::new();
    plain.save_analog(&mut legacy)?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;
    assert_eq!(disk.len(), legacy.len() + 16);
    assert!(plain.restart_analog(&disk[..]).is_err());
    assert!(sim.restart_analog(&legacy[..]).is_err());

    trace(&mut sim, 5)?;
    let stats = sim.tral_stats();
    assert!(stats.certify_evals > 0 && stats.defect_wakes > 0);
    let mark = sim.snapshot()?;
    disk.clear();
    sim.save_analog(&mut disk)?;
    let expected = trace(&mut sim, 6)?;
    sim.restore(&mark)?;
    assert_eq!(trace(&mut sim, 6)?, expected);
    let mut restart = make(certified())?;
    restart.restart_analog(&disk[..])?;
    assert_eq!(restart.tral_stats(), stats);
    let mut again = Vec::new();
    restart.save_analog(&mut again)?;
    assert_eq!(again, disk);
    assert_eq!(trace(&mut restart, 6)?, expected);
    Ok(())
}

#[test]
fn certified_history_stays_native_through_a_wake() -> Result<()> {
    use crate::integrate::{ChargeHistory, ChargeSample};
    let (mut b, nodes) = quadratic(1)?;
    let p = nodes[0];
    let h = 1. / 64.;
    let dv = 2f64.powi(-21);
    b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (64. * h, 64. * dv)]));
    let c = b.build()?;
    // Reference hashes with repair enabled and every lag verified bitwise.
    // Trap retries the final sync for ringing. Work counts include retries.
    for (method, hash, wakes, retries, active) in [
        (Method::Gear2, 989547698685604341, 1, 0, 49),
        (Method::SpiceTrap, 10255094381867343610, 3, 3, 68),
    ] {
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method,
                backend: Backend::Sparse,
                min_step: h,
                initial_step: h,
                max_step: h,
                tral: Some(certified()),
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let q = |v: f64| H * v * v;
        for i in 1..=40 {
            sim.step(40. * h)?;
            assert_eq!(sim.time, i as f64 * h);
            assert_eq!(
                sim.accepted_charge()[p.0].to_bits(),
                q(sim.voltage(p)).to_bits()
            );
            let stats = sim.tral_stats();
            assert_eq!(stats.defect_wakes, 0);
            assert_eq!(stats.wake_events, if i == 40 { wakes } else { 0 });
        }
        assert!(sim.tral_stats().certify_evals >= 38);
        assert_eq!(sim.tral_stats().active_evals, active);
        assert_eq!(sim.stats.rejection_reasons.ringing, retries);
        assert_eq!(sim.stats.rejected, retries);
        assert_eq!(sim.trajectory_hash, hash);

        // Check the device-local stencil separately. On a sync step the old
        // sample differs from the anchor, yet no callback or repair is needed.
        let c = &sim.circuit;
        c.begin_tral(None, 0., false);
        c.truncation_charges(0., &c.initial())?;
        let first = c.finish_tral().unwrap();
        c.begin_tral(Some(&first), sim.time, false);
        let mut local = c.truncation_charges(sim.time, &sim.x)?;
        assert_eq!(local[sim.x.len()].to_bits(), q(sim.voltage(p)).to_bits());
        let image = c.finish_tral().unwrap();
        assert!(Arc::ptr_eq(&image.anchors, &first.anchors));
        let history = ChargeHistory::One(ChargeSample {
            time: sim.time,
            x: sim.x.clone(),
            q: local.clone(),
        });
        c.begin_tral(Some(&image), sim.time + h, true);
        let before = c.tral_stats();
        assert!(c
            .repair_tral_history(&history, sim.time, &sim.x, &mut local)?
            .is_none());
        assert_eq!(before, c.tral_stats());
        c.finish_tral();
    }
    Ok(())
}

#[test]
fn osdi_bypass_restores_signed_zero_before_the_fresh_stamp() -> Result<()> {
    let mut b = tests::delayed_resistor("limiter")?;
    b.set_osdi_bypass(true);
    let p = b.node("p");
    b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
    let c = b.build()?;
    let mut workspace = c.workspace.lock().unwrap();
    let n = workspace.native.as_mut().unwrap();
    let pool = n.pool.clone();
    let mut arenas = pool.lock().unwrap();
    assert!(c.tral.is_none());
    let newton = |n: &mut Native, arenas: &mut Arenas, v| {
        n.eval_stamp(
            1.,
            &[v],
            EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            },
            0.,
            true,
            arenas,
            StampForm::TransientDelta(1.),
        )
    };
    newton(n, &mut arenas, 0.)?;
    newton(n, &mut arenas, -0.)?;
    assert_eq!(n.tral_stats.latent_hits, 0);
    newton(n, &mut arenas, -0.)?;
    assert_eq!(n.tral_stats.latent_hits, 1);
    let saved = arenas.devices[0].snapshot_states();
    assert_eq!(saved.state_values()[0].to_bits(), (-0.0_f64).to_bits());

    // The endpoint callback advances the limiter. The mock rejects a
    // fresh stamp at its kink unless the pre-check state is exactly -0.
    let h = 2f64.powi(-18);
    n.eval_locked(1., &[h], EvalMode::SAMPLE, 0., false, &mut arenas)?;
    assert_eq!(arenas.devices[0].snapshot_states().state_values(), &[h]);
    newton(n, &mut arenas, 1024. * h)?;
    assert_eq!(n.tral_stats.defect_wakes, 1);
    assert_eq!(
        arenas.devices[0].snapshot_states().state_values(),
        &[1024. * h]
    );
    assert_eq!(n.tral_stats.latent_hits, 1);
    Ok(())
}

#[test]
fn osdi_bypass_mixed_tiles_reuse_only_clean_same_stage_tangents() -> Result<()> {
    let (mut b, _) = quadratic(65)?;
    b.set_osdi_bypass(true);
    let c = b.build()?;
    let mut w = c.workspace.lock().unwrap();
    let n = w.native.as_mut().unwrap();
    n.set_workers(20);
    let mode = EvalMode {
        limit: true,
        ..EvalMode::SAMPLE
    };
    let v = 2f64.powi(-18);
    let h = 2f64.powi(-20);
    let mut x = [v; 65];
    n.eval(1., &x, mode, 0., true)?;
    assert_eq!(n.bypass_hits(), 0);
    for (i, value) in x.iter_mut().enumerate() {
        *value += if i % 3 == 0 { 4. * v } else { v };
    }
    n.eval(1., &x, mode, 0., true)?;
    assert_eq!(n.bypass_hits(), 43);
    for (i, &value) in x.iter().enumerate() {
        let tangent = if i % 3 == 0 { value } else { v };
        assert_eq!(n.f[i], value * 2f64.powi(-26));
        assert_eq!(n.q[i], h * tangent * (2. * value - tangent));
        assert_eq!(n.jq.get(i, i), 2. * h * tangent);
    }
    // Neither an identical unlimited request nor a residual-only chord
    // is a voltage hit. The unlimited law must include the missed v² term.
    let before = n.tral_stats.active_evals;
    for pass in [EvalMode::SAMPLE, EvalMode::SAMPLE, mode] {
        n.eval(1., &x, pass, 0., false)?;
        assert_eq!(n.bypass_hits(), 0);
        for (i, &value) in x.iter().enumerate() {
            assert_eq!(n.q[i], h * value * value);
        }
    }
    assert_eq!(n.tral_stats.active_evals - before, 3 * 65);
    n.eval(1., &x, mode, 0., true)?;
    assert_eq!(n.bypass_hits(), 65);
    // A retry at identical time and voltage still opens a new stage.
    assert!(n.pool.lock().unwrap().iteration_history().is_empty());
    n.eval(1., &x, mode, 0., true)?;
    assert_eq!(n.bypass_hits(), 0);
    n.eval(1., &x, mode, -0., true)?;
    assert_eq!(n.bypass_hits(), 0);
    n.eval(1., &x, EvalMode { init: true, ..mode }, -0., true)?;
    assert_eq!(n.bypass_hits(), 0);
    n.eval(2., &x, mode, -0., true)?;
    assert_eq!(n.bypass_hits(), 0);
    Ok(())
}

#[test]
fn osdi_bypass_keeps_condensation_and_chords() -> Result<()> {
    let mut b = tests::delayed_resistor("series2")?;
    b.set_osdi_bypass(true);
    super::super::condense::tests::devices(b, 256, 0)
}

#[test]
fn osdi_bypass_large_limiter_bank_uses_mapped_tiles() -> Result<()> {
    let mut b = tests::delayed_resistor("limiter")?;
    b.set_osdi_bypass(true);
    let p = b.node("p");
    let clock = b.node("clock");
    b.voltage(clock, GROUND, Source::Dc(1.));
    for _ in 0..640 {
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
    }
    let c = b.build()?;
    assert!(c.core.large_limiter_bank() && c.core.pure_osdi_transient);
    for workers in [1, 20] {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let (x, _) = c.stage(1., &[0.; 3], 1., &[0.; 3], &Backend::Sparse)?;
        assert_eq!(x[clock.0], 1.);
        assert!(c.tral.is_none());
        assert!(c.tral_stats().latent_hits >= 640);
        let w = c.workspace.lock().unwrap();
        assert!(w.jacobian_cache.is_none());
        assert_eq!(w.chords.modifiable, 1);
    }
    Ok(())
}
