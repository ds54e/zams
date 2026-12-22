//! Geometry selection and temperature handling for BSIM and TR-1um MOS1 cards.
use zams_solve::{linear::Backend, parse_netlist, Result, SpiceLine, SpiceTemplate};

#[test]
fn gf180mcu_and_bsim3v3_3_rebind_width_and_temperature_independently() -> Result<()> {
    let src = ".options scale=1u wnflag=1
         .step param width list 1 2 4
         .temp -40 27 125
         .model nmos_3p3.1 nmos level=54 lmin=.28u lmax=1u wmin=.5u wmax=2u
         .model nmos_3p3.2 nmos level=54 lmin=.28u lmax=1u wmin=2u wmax=4u
         .model pb.1 pmos level=8 version=3.3.0 lmin=.28u lmax=1u wmin=.5u wmax=2u \
         binunit=1 vtho=-.5 lvtho=.1 wvtho=.2 pvtho=.3
         .model pb.2 pmos level=53 version=3.3.0 lmin=.28u lmax=1u wmin=2u wmax=4u \
         binunit=2 vtho=-.6 lvtho=1e-7 wvtho=2e-7 pvtho=3e-13
         .subckt row d g
         Xn d g 0 0 gf180mcu_fd_pr__nfet_03v3 l=.5 w={width} nf=2
         Mp d g 0 0 pb l=.5 w={width} nf=2 dtemp={27-temp}
         .ends
         Xrow d g row";
    let cards = SpiceTemplate::from_lines(
        src.lines()
            .map(|line| SpiceLine {
                text: line.trim().into(),
                source: None,
            })
            .collect(),
    )?;
    // BSIM4 crosses the 2 um edge at total W=4, BSIM3 at W=2.
    // Visit the middle width again after the wide devices.
    for (row, nbin, pbin) in [(0, 1, 1), (1, 1, 2), (2, 2, 2), (1, 1, 2)] {
        for (offset, temp) in [-40, 27, 125].into_iter().enumerate() {
            let index = 3 * row + offset;
            for deck in [cards.point(index)?, cards.point_flat(index)?] {
                assert_eq!(deck.options["temp"], temp.to_string());
                let elements = deck.elements();
                assert_eq!(elements[0].args[0], format!("nmos_3p3%2e{nbin}"));
                let p = &elements[1].args;
                assert_eq!(p[0], format!("pb%2e{pbin}"));
                let width = ["1", "2", "4"][row];
                assert_eq!(p[1..8], ["l", ".5", "w", width, "nf", "2", "dtemp"]);
                assert_eq!(p[8], (27 - temp).to_string());
                let card = &deck.models[&p[0]];
                assert_eq!(card.strings, [("version".into(), "3.3.0".into())]);
                let values = if pbin == 1 {
                    [8., 1., -0.5, 0.1, 0.2, 0.3]
                } else {
                    [53., 2., -0.6, 1e-7, 2e-7, 3e-13]
                };
                let keys = ["level", "binunit", "vtho", "lvtho", "wvtho", "pvtho"];
                assert_eq!(
                    card.numeric,
                    keys.map(String::from)
                        .into_iter()
                        .zip(values)
                        .collect::<Vec<_>>()
                );
            }
        }
    }
    Ok(())
}

fn close(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() <= 2e-12 * expected.abs(),
        "{got:e} vs {expected:e}"
    );
}

#[test]
fn tr1um_drawn_bin_and_effective_channel_match_ngspice47() -> Result<()> {
    // ngspice-47, unbinned SI cards with L=1.2u W=4u. Each pair is
    // (-I(Vd), @m[gm]) in A and S, with the PMOS biases mirrored.
    for (temp, n, p) in [
        (
            -40,
            [1.397772092850943e-4, 4.081694140415203e-4],
            [-1.3313983425523195e-4, 3.983605114514346e-4],
        ),
        (27, [1.1475000001e-4, 3.06e-4], [-1.1475000001e-4, 3.06e-4]),
        (
            125,
            [9.616317754194521e-5, 2.2662930641500025e-4],
            [-1.0284157600563205e-4, 2.343668414990457e-4],
        ),
    ] {
        for (kind, sign, [id, gm]) in [("nmos", 1., n), ("pmos", -1., p)] {
            // Drawn L selects .2 before LD reduces the channel to 1 um.
            // Card TNOM must override the deck default for both polarities.
            let run = |workers, model: &str, local: &str| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* TR-1um drawn length boundary
                    .options scale=1u temp=27 tnom=50 gmin=1e-30
                    .model tr.1 {kind} level=1 lmin=.8u lmax=1.2u wmin=1u wmax=4u kp=10u
                    .model tr.2 {kind} level=1 lmin=1.2u lmax=2u wmin=1u wmax=4u
                    + tnom=27 vto={} kp=100u lambda=.02 tox=10n ld=.1u
                    Vd d 0 {sign}
                    Vg g 0 {} AC 1
                    M1 d g 0 0 {model} l=1.2 w=4 {local}",
                    sign * 0.45,
                    sign * 1.2
                ))?;
                c.set_osdi_workers(workers);
                let drain = c.branch("vd").unwrap().0;
                let x = c.dc(0., &Backend::Auto)?;
                close(-x[drain], id);
                let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e6).collect();
                let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                    close(-p.x[drain].re, gm);
                    p.x.iter()
                        .map(|z| (z.re.to_bits(), z.im.to_bits()))
                        .collect::<Vec<_>>()
                })?;
                Ok((x.into_iter().map(f64::to_bits).collect::<Vec<_>>(), ac))
            };
            let reference = run(1, "tr.2", &format!("temp={temp} dtemp=10"))?;
            for workers in [1, 20] {
                assert_eq!(
                    run(workers, "tr", &format!("dtemp={}", temp - 27))?,
                    reference
                );
            }
        }
    }
    Ok(())
}

#[test]
fn tr1um_width_bins_scale_mobility_from_the_selected_nominal_temperature() -> Result<()> {
    // In saturation with no leakage or channel-length modulation,
    // gm² / (2 |Id|) isolates beta even as the threshold moves with T.
    for (width, mobility, nominal) in [(1, 400., 0.), (2, 600., 50.), (4, 600., 50.)] {
        for temp in [-40, 0, 50, 125] {
            let run = |workers| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* TR-1um mobility
                     .options scale=1u temp=0 tnom=0 gmin=1e-30
                     .model tr.1 nmos level=1 lmin=1u lmax=2u wmin=1u wmax=2u
                     + u0=400 tox=10n ld=.1u vto=.45 is=0
                     .model tr.2 nmos level=1 lmin=1u lmax=2u wmin=2u wmax=4u
                     + uo=600 tox=10n ld=.1u vto=.45 is=0 tnom=50
                     Vd d 0 2
                     Vg g 0 1.2 AC 1
                     M1 d g 0 0 tr l=1.2 w={width} m=3 dtemp={temp}"
                ))?;
                c.set_osdi_workers(workers);
                let drain = c.branch("vd").unwrap().0;
                let id = -c.dc(0., &Backend::Auto)?[drain];
                assert!(id.is_finite() && id > 0.);
                let ratio = (f64::from(temp) + 273.15) / (nominal + 273.15);
                let cox = 3.9 * 8.854214871e-12 / 10e-9;
                let beta = 3. * f64::from(width) * mobility * 1e-4 * cox / ratio.powf(1.5);
                let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e3).collect();
                let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                    let gm = -p.x[drain].re;
                    assert!(gm > 0.);
                    close(gm * gm / (2. * id), beta);
                    [gm, p.x[drain].im].map(f64::to_bits)
                })?;
                Ok((id.to_bits(), ac))
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn tr1um_noise_cannot_silently_return_only_the_load_resistor() -> Result<()> {
    let c = parse_netlist(
        "* TR-1um common source
         .model tr.1 pmos level=1 lmin=1u lmax=2u wmin=1u wmax=4u vto=-.5 kp=50u
         Vdd dd 0 -3
         Rd dd d 1k
         Vin g 0 -1 AC 1
         M1 d g 0 0 tr l=1u w=4u dtemp=-0.0",
    )?;
    let output = (c.node("d").unwrap(), zams_solve::GROUND);
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        for top_k in [0, 1] {
            let sweep =
                c.ranked_noise_sweep(&[1., 1e6], output, "vin", top_k, workers, &Backend::Auto)?;
            // In saturation gm = KP * W/L * (Vsg - |Vto|). Both the load
            // and the channel contribute white noise, even when unranked.
            let gm = 50e-6 * 4. * 0.5;
            let current_psd = 4. * 1.380649e-23 * 300.15 * (1e-3 + 2. / 3. * gm);
            for row in sweep {
                close(
                    row.point.output_psd,
                    current_psd / (1e-3_f64 + 1e-12).powi(2),
                );
                close(row.point.input_psd, current_psd / gm.powi(2));
                assert_eq!(row.contributors.len(), top_k);
            }
        }
    }
    Ok(())
}

#[test]
fn tr1um_valid_drawn_bin_rejects_invalid_channel_or_temperature() {
    for (ld, local, reason) in [
        (".5u", "", "MOS1 l must be finite and positive"),
        (".6u", "", "MOS1 l must be finite and positive"),
        (
            ".1u",
            "temp=-273.15",
            "instance temperature must exceed absolute zero",
        ),
        (
            ".1u",
            "dtemp=-301",
            "instance temperature must exceed absolute zero",
        ),
    ] {
        let err = parse_netlist(&format!(
            "* TR-1um invalid setup
            .options scale=1u temp=27
            .model tr.1 nmos level=1 ld={ld} lmin=1u lmax=2u wmin=1u wmax=4u
            M1 d g 0 0 tr l=1 w=4 {local}"
        ))
        .expect_err("invalid MOS1 setup")
        .to_string();
        assert!(err.contains("<input>:4") && err.contains(reason), "{err}");
    }
}

mod osdi_bypass {
    use super::*;
    use std::{path::PathBuf, sync::OnceLock};
    use zams_solve::{CircuitBuilder, Config, Method, Node, Simulator, Source, GROUND};

    // The fixture stamps I = G*v and Q = H*v². With a step H its missed
    // displacement current at the zero-bias tangent is exactly v².
    const H: f64 = 1. / 1048576.;
    const G: f64 = 1. / 67108864.;
    const V: f64 = 1. / 262144.;

    fn builder() -> Result<CircuitBuilder> {
        clocked_builder(H)
    }

    fn mock_builder(path: &std::path::Path) -> Result<CircuitBuilder> {
        let mut b = CircuitBuilder::new();
        // SAFETY: callers supply only the repository's two-terminal OSDI fixtures.
        unsafe { b.load_osdi_library(path)? };
        Ok(b)
    }

    fn quadratic_builder() -> Result<CircuitBuilder> {
        static MODEL: OnceLock<PathBuf> = OnceLock::new();
        mock_builder(MODEL.get_or_init(|| crate::mock_mos::compile_mock("quadratic")))
    }

    fn limiter_path() -> &'static std::path::Path {
        static MODEL: OnceLock<PathBuf> = OnceLock::new();
        MODEL.get_or_init(|| crate::mock_mos::compile_mock("limiter"))
    }

    fn limiter_builder() -> Result<CircuitBuilder> {
        mock_builder(limiter_path())
    }

    fn clocked_builder(h: f64) -> Result<CircuitBuilder> {
        let mut b = quadratic_builder()?;
        // Force a second Newton pass within each stage, even when the
        // independent quadratic device moves less than the update floor.
        let clock = b.node("clock");
        b.voltage(
            clock,
            GROUND,
            Source::Pwl(vec![(0., 0.), (h, 1.), (2. * h, 0.), (3. * h, 1.)]),
        );
        Ok(b)
    }

    fn config(osdi_workers: usize) -> Config {
        Config {
            osdi_workers,
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            adaptive: false,
            initial_step: H,
            max_step: H,
            ..Default::default()
        }
    }

    #[test]
    fn newton_tolerances_control_the_certified_radius() -> Result<()> {
        // The zero-bias intercept is fixed. At 1 V the radius grows
        // from 20 µV to its 35 µV cap as reltol increases.
        for (reltol, step, hit) in [
            (1e-4, 19e-6, true),
            (1e-4, 21e-6, false),
            (1e-3, 34e-6, true),
            (1e-3, 36e-6, false),
        ] {
            let mut b = builder()?;
            b.set_newton_tolerances(reltol, 1e-12, 1e-6)?;
            let p = b.node("p");
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            let branch = b.voltage(p, GROUND, Source::Pwl(vec![(0., 1.), (H, 1. + step)]));
            b.set_osdi_bypass(true);
            let circuit = b.build()?;
            assert!(circuit.osdi_bypass_config().is_none());
            assert_eq!(circuit.osdi_bypass_radius(), Some(10e-6));
            let mut sim = Simulator::new(circuit, config(1), vec![], true)?;
            sim.step(8. * H)?;
            let affine = G * (1. + step) + 2. * step;
            let expected = if hit { affine } else { affine + step * step };
            assert!(
                (-sim.x[branch.0] - expected).abs() < 1e-14,
                "{step} {expected} {}",
                -sim.x[branch.0]
            );
        }
        Ok(())
    }

    fn pulse(
        count: usize,
        workers: usize,
        enabled: Option<bool>,
    ) -> Result<(Simulator, Node, Node)> {
        let mut b = builder()?;
        let mut driven = GROUND;
        for i in 0..count {
            driven = b.node(&format!("p{i}"));
            b.add_osdi_instance("quadratic", &[], &[], &[], &[driven, GROUND], 27.)?;
            if i + 1 < count {
                b.resistor(driven, GROUND, 1.);
            }
        }
        let branch = b.voltage(
            driven,
            GROUND,
            Source::Pwl(vec![(0., 0.), (H, V), (2. * H, V), (3. * H, 0.)]),
        );
        if let Some(enabled) = enabled {
            b.set_osdi_bypass(enabled);
        }
        let sim = Simulator::new(b.build()?, config(workers), vec![], true)?;
        Ok((sim, driven, branch))
    }

    #[test]
    fn first_step_newton_bypass_wakes_on_exact_kcl_failure() -> Result<()> {
        // Exercise the process default and both explicit builder overrides.
        for setting in [None, Some(false), Some(true)] {
            let (mut sim, p, branch) = pulse(1, 1, setting)?;
            let enabled =
                setting.unwrap_or_else(|| std::env::var("ZAMS_OSDI_BYPASS").as_deref() == Ok("1"));
            sim.step(8. * H)?;
            // No accepted transient anchor existed at the start of this step.
            let work = sim.tral_stats();
            assert!(!sim.circuit.tral_enabled());
            // The affine hit fails KCL. After refresh, both the last
            // Newton stamp and the exact sample hit at the same bias.
            assert_eq!(work.latent_hits, 3 * u64::from(enabled));
            assert_eq!(work.certify_evals, u64::from(enabled));
            assert_eq!(work.defect_wakes, u64::from(enabled));
            assert_eq!(work.wake_events, u64::from(enabled));
            assert_eq!(sim.x[p.0], V);
            assert_eq!(sim.accepted_charge()[p.0], H * V * V);
            assert_eq!(sim.x[branch.0], -G * V - V * V);
        }
        Ok(())
    }

    #[test]
    fn opposite_terminal_motion_uses_the_full_branch_delta() -> Result<()> {
        // The radius sees 5.72 µV per terminal. The exact charge check
        // must still see the full 11.44 µV across the branch.
        let step = 1.5 * V;
        for abstol in [1e-15, 1e-12] {
            let mut b = builder()?;
            b.set_osdi_bypass(true);
            b.set_newton_tolerances(1e-4, abstol, 1e-6)?;
            let p = b.node("p");
            let n = b.node("n");
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, n], 27.)?;
            for (node, target) in [(p, step), (n, -step)] {
                b.voltage(node, GROUND, Source::Pwl(vec![(0., 0.), (H, target)]));
            }
            let mut sim = Simulator::new(b.build()?, config(1), vec![], true)?;
            sim.step(8. * H)?;
            assert_eq!(sim.tral_stats().defect_wakes, 1);
            let q = 4. * H * step * step;
            assert_eq!(sim.accepted_charge()[p.0], q);
            assert_eq!(sim.accepted_charge()[n.0], -q);
        }
        Ok(())
    }

    #[test]
    fn charge_defect_wakes_even_below_the_kcl_floor() -> Result<()> {
        let run = |enabled| -> Result<_> {
            let mut b = builder()?;
            let p = b.node("weak");
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            // At the affine root the missed current is 2^-44 A (< 1 pA),
            // but its correction through G is 2^-18 V (> 1 µV).
            let target = V / 16.;
            b.current(
                GROUND,
                p,
                Source::Pwl(vec![(0., 0.), (H, 0.), (2. * H, G * target)]),
            );
            b.set_osdi_bypass(enabled);
            let mut sim = Simulator::new(b.build()?, config(1), vec![], true)?;
            sim.step(8. * H)?;
            let before = sim.tral_stats();
            sim.step(8. * H)?;
            // An unchanged weak device may hit. Its zero-slope charge
            // tangent must be refreshed as soon as the weak node moves.
            if enabled {
                assert!(before.latent_hits > 0);
                // Only the first pass at the accepted zero bias can hit.
                assert_eq!(sim.tral_stats().latent_hits, before.latent_hits + 1);
            }
            let v = sim.x[p.0];
            assert!(0. < v && v < 0.75 * target);
            assert_eq!(sim.accepted_charge()[p.0], H * v * v);
            Ok(v.to_bits())
        };
        assert_eq!(run(true)?, run(false)?);
        Ok(())
    }

    #[test]
    fn nonzero_tangent_conserves_charge_and_skips_native_calls() -> Result<()> {
        let run = |enabled| -> Result<_> {
            let mut b = builder()?;
            let p = b.node("p");
            let n = b.node("n");
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, n], 27.)?;
            let dv = V / 16.;
            let branch = b.voltage(
                p,
                GROUND,
                Source::Pwl(vec![(0., V), (H, V), (2. * H, V + dv)]),
            );
            b.voltage(n, GROUND, Source::Dc(0.));
            b.set_osdi_bypass(enabled);
            let mut sim = Simulator::new(b.build()?, config(1), vec![], true)?;
            sim.step(8. * H)?;
            let start = sim.tral_stats();
            sim.step(8. * H)?;
            let work = sim.tral_stats();
            assert_eq!(work.defect_wakes, 0);
            let q = H * (V + dv) * (V + dv);
            assert_eq!(sim.accepted_charge()[p.0], q);
            assert_eq!(sim.accepted_charge()[n.0], -q);
            // Exact endpoint charge includes the quadratic remainder.
            // Its current is below abstol, so the affine update is admissible.
            let current = -sim.x[branch.0];
            if enabled {
                assert!(work.latent_hits > start.latent_hits);
                assert_eq!(current, G * (V + dv) + 2. * V * dv);
            }
            Ok((current, work.active_evals - start.active_evals))
        };
        let (exact, full) = run(false)?;
        let (affine, active) = run(true)?;
        assert!((exact - affine).abs() <= 1e-12);
        assert!(active < full);
        Ok(())
    }

    fn quiet_bank(workers: usize, setting: Option<bool>) -> Result<(Vec<u64>, u64, u64)> {
        let mut b = CircuitBuilder::new();
        // SAFETY: built from the repository's mock MOS descriptor.
        unsafe { b.load_osdi_library(crate::mock_mos::mock_mos())? };
        if let Some(on) = setting {
            b.set_osdi_bypass(on);
        }
        // Interleave rails to check ordered private sums across batches.
        let gates: [Node; 16] = std::array::from_fn(|i| {
            let gate = b.node(&format!("gate{i}"));
            b.voltage(gate, GROUND, Source::Dc(0.75));
            gate
        });
        let drain = b.node("drain");
        let supply = b.voltage(drain, GROUND, Source::Dc(0.125));
        for gate in gates.into_iter().cycle().take(1281) {
            b.add_osdi_instance("mos4", &[], &[], &[], &[drain, gate, GROUND, GROUND], 27.)?;
        }
        // A switching diode requires several Newton updates while the
        // MOS bank remains biased. Count the exact endpoint in the cost.
        let p = b.node("switch");
        b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (H, 1e-3)]));
        b.resistor(p, GROUND, 1000.);
        b.diode(p, GROUND, 1e-15, 0.025);
        let mut sim = Simulator::new(b.build()?, config(workers), vec![], true)?;
        let before = sim.tral_stats();
        let bits = sample(&mut sim)?;
        let after = sim.tral_stats();
        assert!(!sim.circuit.tral_enabled());
        let calls = after.active_evals - before.active_evals;
        let hits = after.latent_hits - before.latent_hits;
        assert_eq!(
            calls + hits,
            after.total_device_evals - before.total_device_evals
        );
        let per_device = sim.tral_arena_stats();
        assert_eq!(
            per_device.iter().map(|a| a.active_evals).sum::<u64>(),
            after.active_evals
        );
        assert_eq!(
            per_device.iter().map(|a| a.latent_hits).sum::<u64>(),
            after.latent_hits
        );
        // Independent DC current and exact transient KCL at the supply.
        let expected = 1281. * 0.01 * 0.125 * (0.75 - 0.4 - 0.0625);
        assert!((sim.x[supply.0] + expected).abs() < 1e-12);
        let flow = sim.circuit.flow(sim.time, &sim.x)?;
        assert!((flow[drain.0] + sim.accepted_qdot()[drain.0]).abs() < 1e-12);
        Ok((bits, calls, hits))
    }

    #[test]
    fn environment_and_builder_on_quiet_mos_bank() -> Result<()> {
        // Isolate environment changes from other concurrently running tests.
        const CHILD: &str = "ZAMS_TEST_BYPASS_CHILD";
        if std::env::var_os(CHILD).is_none() {
            for on in [false, true] {
                let mut child = std::process::Command::new(std::env::current_exe().unwrap());
                child
                    .args(["--exact", std::thread::current().name().unwrap()])
                    .env(CHILD, "1")
                    .env_remove("ZAMS_OSDI_BYPASS");
                if on {
                    child.env("ZAMS_OSDI_BYPASS", "1");
                }
                assert!(child.status().unwrap().success());
            }
            return Ok(());
        }
        let on = std::env::var_os("ZAMS_OSDI_BYPASS").is_some();
        let reference = quiet_bank(1, Some(false))?;
        let run = quiet_bank(1, None)?;
        assert_eq!(run, quiet_bank(20, None)?);
        assert_eq!(run, quiet_bank(1, Some(on))?);
        assert_eq!(reference.2, 0);
        if on {
            assert!(
                run.2 > run.1 && 2 * run.1 < reference.1,
                "active={} hits={} baseline={}",
                run.1,
                run.2,
                reference.1
            );
        } else {
            assert_eq!(run, reference);
        }
        Ok(())
    }

    fn sample(sim: &mut Simulator) -> Result<Vec<u64>> {
        sim.step(8. * H)?;
        Ok(std::iter::once(sim.trajectory_hash)
            .chain(
                sim.x
                    .iter()
                    .chain(sim.accepted_charge())
                    .chain(sim.accepted_qdot())
                    .map(|v| v.to_bits()),
            )
            .collect())
    }

    #[test]
    fn unchanged_bias_hits_from_iteration_zero_across_accepted_steps() -> Result<()> {
        for workers in [1, 4] {
            let (mut sim, p, _) = pulse(257, workers, Some(true))?;
            sample(&mut sim)?;
            let before = sim.tral_stats();
            sample(&mut sim)?;
            let after = sim.tral_stats();
            assert_eq!(sim.voltage(p), V);
            assert!(after.latent_hits > before.latent_hits);
            // Every device, including the partial batch, should hit on
            // the first Newton pass and on the exact endpoint sample.
            assert_eq!(after.active_evals, before.active_evals);
        }
        Ok(())
    }

    #[test]
    fn time_dependent_stamp_refreshes_at_unchanged_voltage() -> Result<()> {
        let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
        let path = crate::native::build_dir().join("time_dependent.osdi");
        crate::native::compile(&source, &path, &["-DTIME_DEPENDENT"]);
        let mut b = mock_builder(&path)?;
        b.set_osdi_bypass(true);
        let p = b.node("fixed");
        let branch = b.voltage(p, GROUND, Source::Dc(0.));
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut sim = Simulator::new(b.build()?, config(1), vec![], true)?;
        // This resistor adds t amperes in transient analysis. A hit on
        // the previous time's zero-bias tangent would freeze the current.
        for step in 1..=3 {
            let before = sim.tral_stats();
            sample(&mut sim)?;
            assert_eq!(sim.time, f64::from(step) * H);
            assert_eq!(sim.voltage(p), 0.);
            assert_eq!(sim.x[branch.0], -sim.time);
            assert!(sim.tral_stats().active_evals > before.active_evals);
        }
        Ok(())
    }

    #[test]
    fn delayed_current_and_time_only_charge_refresh_at_unchanged_bias() -> Result<()> {
        // Neither 0.3 descriptor advertises abstime. Both are quiet during
        // qualification and change at zero bias only after the second step.
        for (model, r, expected) in [
            ("time_resistor", 1024., -512. * H),
            ("time_charge", 1000., -1e-3),
        ] {
            let path = crate::mock_mos::compile_mock(model);
            let run = |workers, enabled| -> Result<_> {
                let mut b = mock_builder(&path)?;
                b.set_osdi_bypass(enabled);
                let p = b.node("out");
                b.add_osdi_instance("resistor", &[("r".into(), r)], &[], &[], &[p, GROUND], 27.)?;
                let cfg = Config {
                    initial_step: 1.,
                    max_step: 1.,
                    ..config(workers)
                };
                let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
                for step in 1..=3 {
                    let before = sim.tral_stats().active_evals;
                    sim.step(4.)?;
                    assert_eq!(sim.time, f64::from(step));
                    assert!(sim.tral_stats().active_evals > before);
                    let target = if step == 3 { expected } else { 0. };
                    assert!(
                        (sim.voltage(p) - target).abs() < 1e-15,
                        "{model} at step {step}"
                    );
                }
                Ok((
                    sim.trajectory_hash,
                    sim.voltage(p).to_bits(),
                    sim.accepted_charge()[p.0].to_bits(),
                ))
            };
            let reference = run(1, false)?;
            for workers in [1, 20] {
                assert_eq!(run(workers, true)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn replayable_limiter_keeps_tangents_only_on_forward_steps() -> Result<()> {
        let mut b = limiter_builder()?;
        b.set_osdi_bypass(true);
        // Force a second Newton pass while the limiter stays at V.
        let clock = b.node("clock");
        b.voltage(clock, GROUND, Source::Pwl(vec![(H, 0.), (2. * H, 1.)]));
        let p = b.node("p");
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        b.current(
            GROUND,
            p,
            Source::Pwl(vec![(0., V), (2. * H, V), (3. * H, 2. * V), (4. * H, V)]),
        );
        let mut sim = Simulator::new(b.build()?, config(1), vec![], true)?;
        sample(&mut sim)?;
        let saved = sim.snapshot()?;
        let before = sim.tral_stats();
        let forward = sample(&mut sim)?;
        let after = sim.tral_stats();
        // The first ENABLE_LIM pass refreshes the tangent after SAMPLE.
        // The second hits, then the unlimited SAMPLE must run natively.
        assert_eq!(after.active_evals - before.active_evals, 2);
        assert_eq!(after.latent_hits - before.latent_hits, 1);
        assert_eq!(after.certify_evals - before.certify_evals, 1);
        assert_eq!(sim.accepted_osdi_states(0).unwrap(), &[V]);
        sim.restore(&saved)?;
        let restored = sim.tral_stats();
        assert_eq!(sample(&mut sim)?, forward);
        assert_eq!(sim.tral_stats().active_evals - restored.active_evals, 2);
        // A round trip within the voltage radius can return to the original
        // tangent with the limiter still pointing at the intermediate bias.
        for expected in [2. * V, V] {
            sample(&mut sim)?;
            assert_eq!(sim.voltage(p), expected);
            assert_eq!(sim.accepted_osdi_states(0).unwrap(), &[expected]);
        }
        Ok(())
    }

    #[test]
    fn declined_sample_keeps_stationary_limiter_hits_zero_ulp() -> Result<()> {
        let run = |workers| -> Result<_> {
            let mut b = builder()?;
            // SAFETY: this is the repository's replayable limiter fixture.
            unsafe { b.load_osdi_library(limiter_path())? };
            b.set_osdi_bypass(true);
            // Stay below the direct Jacobian cache threshold so the quiet
            // limiters and the moving device share the inline bypass path.
            for i in 0..256 {
                let p = b.node(&format!("quiet{i}"));
                b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            let p = b.node("moving");
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (H, V)]));
            let mut sim = Simulator::new(b.build()?, config(workers), vec![], true)?;
            let before = sim.tral_arena_stats();
            let bits = sample(&mut sim)?;
            assert_eq!(sim.tral_stats().defect_wakes, 1);
            // Each limiter hits once before the decline and once on retry.
            // Both Newton refreshes and all three SAMPLE calls run natively.
            let after = sim.tral_arena_stats();
            for i in 0..256 {
                assert_eq!(after[i].latent_hits - before[i].latent_hits, 2);
                assert_eq!(after[i].active_evals - before[i].active_evals, 5);
                let state = sim.accepted_osdi_states(i).unwrap();
                assert_eq!(state.len(), 1);
                assert_eq!(state[0].to_bits(), 0.0_f64.to_bits());
            }
            Ok((bits, sim.tral_stats()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn declined_sample_restores_residual_history_without_prior_hits() -> Result<()> {
        for count in [1, 65] {
            let mut b = limiter_builder()?;
            b.set_osdi_bypass(true);
            // Admit the first update to the unlimited balance check. Its
            // current at the kink is wrong, forcing a second Newton stamp.
            b.set_newton_tolerances(1e-4, 1e-12, 0.01)?;
            let p = b.node("p");
            for _ in 0..count {
                b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            b.current(
                GROUND,
                p,
                Source::Pwl(vec![(0., 0.), (H, count as f64 * 1024. * V)]),
            );
            let mut sim = Simulator::new(b.build()?, config(4), vec![], true)?;
            // The limiter rejects a stamp at 1024*V unless the pre-sample
            // state was restored bit for bit, including its sign.
            std::sync::Arc::make_mut(&mut sim.x)[p.0] = -0.;
            let before = sim.tral_stats();
            sample(&mut sim)?;
            assert_eq!(sim.voltage(p), 1023.5 * V);
            assert_eq!(sim.tral_stats().latent_hits, before.latent_hits);
            assert_eq!(sim.accepted_osdi_states(0).unwrap(), &[1023.5 * V]);
        }
        Ok(())
    }

    #[test]
    fn weak_node_with_nonzero_charge_slope_stays_within_vntol() -> Result<()> {
        let run = |enabled| -> Result<_> {
            let h = 32. * H;
            let mut b = clocked_builder(h)?;
            let p = b.node("weak");
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            // At v=G the charge slope is nonzero. The affine error at
            // G+V is V²/32 < abstol, yet the root shifts by over 1 µV.
            let current = G * G + (G + 2. * G / 32.) * V;
            b.current(GROUND, p, Source::Pwl(vec![(0., G * G), (h, current)]));
            b.set_osdi_bypass(enabled);
            let mut cfg = config(1);
            cfg.initial_step = h;
            cfg.max_step = h;
            let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
            assert_eq!(sim.voltage(p), G);
            sim.step(8. * h)?;
            assert_eq!(sim.time, h);
            if enabled {
                // The charge slope permits bypass. The endpoint check must
                // reject the affine root even though its current passes KCL.
                let stats = sim.tral_stats();
                assert!(stats.latent_hits > 0 && stats.defect_wakes > 0);
            }
            Ok(sim.voltage(p))
        };
        let reference = run(false)?;
        assert!((reference - (G + V)).abs() > 1e-6);
        assert!((run(true)? - reference).abs() <= 1e-6);
        Ok(())
    }

    #[test]
    fn chord_residual_reuses_the_tangent_but_samples_the_exact_charge() -> Result<()> {
        for (count, drive) in [(1, V / 64.), (257, V / 64.), (1, V / 16.), (257, V / 16.)] {
            let mut b = quadratic_builder()?;
            b.set_osdi_bypass(true);
            let p = b.node("p");
            b.resistor(p, GROUND, 1.);
            b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (8. * H, drive)]));
            for _ in 0..count {
                b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            let mut cfg = config(4);
            cfg.method = Method::Gear2;
            cfg.chord_depth = 4;
            let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
            for _ in 0..5 {
                sample(&mut sim)?;
            }
            let before = sim.tral_stats();
            let timing = sim.circuit.newton_timing();
            sample(&mut sim)?;
            let after = sim.tral_stats();
            let now = sim.circuit.newton_timing();
            // The predictor hits in both cases. Even below 0.1 µV the
            // displaced endpoint must sample the native quadratic charge.
            assert_eq!(now.chord_solves, timing.chord_solves + 1);
            assert_eq!(now.osdi_newton_evals, timing.osdi_newton_evals);
            let v = sim.voltage(p);
            assert!(v > 0.);
            assert_eq!(v < 1e-7, drive == V / 64.);
            assert_eq!(after.latent_hits - before.latent_hits, count);
            assert_eq!(after.active_evals - before.active_evals, count);
            assert!((sim.accepted_charge()[p.0] / (count as f64 * H * v * v) - 1.).abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn separated_misses_share_one_native_batch_per_tile() -> Result<()> {
        // The batch switch is latched on first use. Isolate it from other tests.
        const CHILD: &str = "ZAMS_TEST_INDEXED_BATCH_CHILD";
        if std::env::var_os(CHILD).is_none() {
            let status = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact", std::thread::current().name().unwrap()])
                .env(CHILD, "1")
                .env("ZAMS_OSDI_BATCH", "1")
                .status()
                .unwrap();
            assert!(status.success());
            return Ok(());
        }
        let source =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_quadratic.c");
        let path = crate::native::build_dir().join("batch_probe.osdi");
        crate::native::compile(&source, &path, &["-DMOCK_BATCH", "-DBATCH_PROBE"]);
        let run = |workers, h, enabled| -> Result<_> {
            let mut b = mock_builder(&path)?;
            b.set_osdi_bypass(enabled);
            let pins: [Node; 16] = std::array::from_fn(|i| {
                let p = b.node(&format!("p{i}"));
                let v = if i % 4 == 1 {
                    (i + 1) as f64 / 1024.
                } else {
                    0.
                };
                b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (h, v)]));
                p
            });
            for p in pins.into_iter().cycle().take(20 * 64) {
                b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            let cfg = Config {
                initial_step: h,
                max_step: h,
                ..config(workers)
            };
            let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
            sim.step(2. * h)?;
            assert_eq!(sim.time, h);
            Ok((
                sim.trajectory_hash,
                sim.x
                    .iter()
                    .chain(sim.accepted_charge())
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>(),
            ))
        };
        // BATCH_PROBE reports STOP only for exactly four lanes at t=42,
        // and FINISH for a singleton at t=43. The misses are 1, 5, 9, 13.
        let err = run(1, 42., true).unwrap_err();
        assert!(err.to_string().contains("EvalFailed { flags: 8 }"), "{err}");
        let full = run(1, 43., false)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, 43., true)?, full);
        }
        Ok(())
    }

    #[test]
    fn mixed_bypass_one_and_four_workers_are_zero_ulp() -> Result<()> {
        let run = |workers| -> Result<_> {
            let (mut sim, _, _) = pulse(257, workers, Some(true))?;
            let bits = [sample(&mut sim)?, sample(&mut sim)?, sample(&mut sim)?];
            Ok((bits, sim.tral_stats()))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn parallel_bypass_and_snapshot_replay_are_zero_ulp() -> Result<()> {
        let run = |workers| -> Result<_> {
            // Include a partial color batch with the only moving device.
            let (mut sim, p, branch) = pulse(20 * 64 + 1, workers, Some(true))?;
            let start = sim.tral_arena_stats();
            let rise = sample(&mut sim)?;
            // The moving device declines the balance. Every quiet device
            // should retain its initial tangent through that retry.
            let rise_stats = sim.tral_arena_stats();
            for (a, b) in start.iter().zip(&rise_stats).take(20 * 64) {
                assert_eq!(b.active_evals - a.active_evals, 1);
            }
            let before = sim.tral_stats();
            let hold = sample(&mut sim)?;
            assert!(sim.tral_stats().latent_hits > before.latent_hits);
            assert_eq!(sim.tral_stats().defect_wakes, before.defect_wakes);
            assert_eq!(sim.x[branch.0], -G * V);
            assert_eq!(sim.accepted_qdot()[p.0 - 1].to_bits(), (-0.0_f64).to_bits());
            let saved = sim.snapshot()?;
            let fall = sample(&mut sim)?;
            assert_eq!(sim.x[p.0], 0.);
            assert_eq!(sim.x[branch.0], V * V);
            assert_eq!(sim.accepted_charge()[p.0], 0.);
            let work = sim.tral_stats();
            // Only the rise requires a defect retry. Returning to zero
            // forces a bitwise voltage check and an exact stamp on the fall.
            assert_eq!(work.defect_wakes, 1);
            assert!(work.latent_hits > before.latent_hits);
            sim.restore(&saved)?;
            assert_eq!(sample(&mut sim)?, fall);
            assert_eq!(sim.tral_stats().defect_wakes, work.defect_wakes);
            Ok(([rise, hold, fall], work, sim.tral_stats()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }
}
