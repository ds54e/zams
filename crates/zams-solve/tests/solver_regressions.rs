use zams_solve::{
    api::{AmsDriverHandle, AmsSignalId, Coupling},
    linear::Backend,
    *,
};

fn spice(text: &str) -> Result<Circuit> {
    unsafe { parse_spice_str(text, None)?.build_circuit() }
}

fn close(x: f64, want: f64, tol: f64) {
    assert!((x - want).abs() < tol, "{x:e} vs {want:e}");
}

#[test]
fn saturated_bjt_parallel_copies_preserve_area() -> Result<()> {
    for build in [spice as fn(&str) -> Result<Circuit>, parse_netlist] {
        let measure = |args: &str, workers| -> Result<_> {
            let c = build(&format!("* saturated\nVc c 0 .05 ac 1\nVb b 0 .7\nQ1 c b 0 qm {args}\n.model qm npn(is=1f br=2 cjc=3p tr=1n)"))?;
            c.set_osdi_workers(workers);
            let i = c.branch("vc").unwrap().0;
            let dc = c.dc(0., &Backend::Auto)?;
            let ac = c.map_ac_frequencies(&[1e6], None, workers, &Backend::Auto, |p| p.x[i])?;
            Ok((-dc[i], ac[0], c.bjt_white_noise(0, &dc).next().unwrap().2))
        };
        for area in ["", "area=1.5"] {
            let one = measure(area, 1)?;
            let args = format!("{area} m=4");
            let four = measure(&args, 1)?;
            assert_eq!(four, measure(&args, 20)?);
            if area.is_empty() {
                close(four.0, 1.7758362538053468e-3, 1e-13);
            }
            close(four.0, 4. * one.0, 1e-14);
            close((four.1 - one.1 * 4.).abs(), 0., 1e-14);
            close(four.2 / one.2, 4., 1e-12);
        }
    }
    Ok(())
}

#[test]
fn explicit_gmin_shunts_both_intrinsic_bjt_junctions() -> Result<()> {
    for build in [spice as fn(&str) -> Result<Circuit>, parse_netlist] {
        let c = build(
            "* leakage\nVc c 0 1\nRb b 0 100k\nQ1 c b 0 qm\n.model qm npn(is=1f)\n.options gmin=1u",
        )?;
        let b = c.node("b").unwrap().0;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            Ok(c.dc(0., &Backend::Auto)?[b])
        };
        close(run(1)?, 1. / 12., 1e-8);
        assert_eq!(run(1)?.to_bits(), run(20)?.to_bits());
    }
    Ok(())
}

#[test]
fn switch_default_roff_tracks_gmin_and_explicit_roff_wins() -> Result<()> {
    for build in [spice as fn(&str) -> Result<Circuit>, parse_netlist] {
        for form in ["conductance", "branch"] {
            let c = build(&format!(
                "* switches
Vctrl ctrl 0 0
Vs s 0 1
Vw w 0 1
Vx x 0 1
S1 s 0 ctrl 0 swm
W1 w 0 Vctrl csm
S2 x 0 ctrl 0 fixed
.model swm sw(vt=1)
.model csm csw(it=1)
.model fixed sw(vt=1 roff=2meg)
.options gmin=1u switch={form}"
            ))?;
            c.set_osdi_workers(1);
            let x = c.dc(0., &Backend::Auto)?;
            c.set_osdi_workers(20);
            assert_eq!(x, c.dc(0., &Backend::Auto)?);
            for (name, current) in [("vs", 1e-6), ("vw", 1e-6), ("vx", 0.5e-6)] {
                close(-x[c.branch(name).unwrap().0], current, 1e-16);
            }
        }
    }
    Ok(())
}

#[test]
fn prebound_current_switch_uses_deck_gmin() -> Result<()> {
    // A front end can bind W after building the base deck and omit ROFF.
    let deck = parse_spice_str(
        "* W control\nVctrl ctrl 0 0\nVs s 0 1\n.options gmin=1u",
        None,
    )?;
    for branch in [false, true] {
        let mut b = unsafe { deck.circuit_builder()? };
        let sw = Switch {
            p: b.node("s"),
            n: GROUND,
            control: Some((b.lookup_branch("vctrl")?, GROUND)),
            ron: 1.,
            roff: b.switch_roff(None),
            threshold: 1.,
            hysteresis: 0.,
            on: false,
        };
        if branch {
            b.branch_switch(sw);
        } else {
            b.switch(sw);
        }
        let c = b.build()?;
        close(
            c.dc(0., &Backend::Auto)?[c.branch("vs").unwrap().0],
            -1e-6,
            1e-16,
        );
    }
    Ok(())
}

#[test]
fn swept_current_retains_multiplicity_and_original_axis() -> Result<()> {
    let mut deck = parse_spice_str(
        "* current sweep\nI1 0 out 0 m=2\nR1 out 0 1k\nI2 0 out 0 m=3\n.dc i1 1m 2m 1m",
        None,
    )?;
    let sweep = deck.dc.clone().unwrap();
    let simple = parse_netlist("I1 0 out 1m m=2\nR1 out 0 1k")?;
    close(
        simple.dc_sweep(&sweep, &Backend::Auto)?[1].x[simple.node("out").unwrap().0],
        4.,
        1e-12,
    );
    let run = |workers| -> Result<_> {
        let mut c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        let i = c.node("out").unwrap().0;
        let points = c.dc_sweep(&sweep, &Backend::Auto)?;
        let mut result = vec![];
        for (p, v) in points.iter().zip([2., 4.]) {
            close(p.value, v / 2000., 1e-16);
            close(p.x[i], v, 1e-12);
            let x = c.operating_point(None, Some(("i1", p.value)), &Backend::Auto)?;
            assert_eq!(p.x[i], x[i]);
            result.push(x[i].to_bits());
        }
        let outer = DcSweep {
            source: "i2".into(),
            ..sweep.clone()
        };
        for p in c.dc_sweep_nested(&sweep, &outer, &Backend::Auto)? {
            close(p.x[i], 1000. * (2. * p.inner + 3. * p.outer), 1e-12);
            result.push(p.x[i].to_bits());
        }
        Ok(result)
    };
    assert_eq!(run(1)?, run(20)?);
    deck.set_dc_source("i1", 0.002)?;
    let c = unsafe { deck.build_circuit()? };
    close(
        c.dc(0., &Backend::Auto)?[c.node("out").unwrap().0],
        4.,
        1e-12,
    );
    Ok(())
}

#[test]
fn mos1_drain_bias_ac_derivative_matches_rebiased_phasor() -> Result<()> {
    let build = |vd| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        let branch = b.named_voltage("vd", d, GROUND, Source::Dc(vd), Complex64::default())?;
        b.record_sens_source("vd", None)?;
        b.named_voltage("vg", g, GROUND, Source::Dc(1.05), Complex64::new(1., 0.))?;
        b.mos1(Mos1::new(MosType::Nmos, d, g, GROUND, GROUND));
        Ok((b.build()?, branch))
    };
    let (c, branch) = build(0.3)?;
    let hz = [1e8; 24];
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let table = c.ac_sensitivity(&hz, (branch, GROUND), &Backend::Auto)?;
        let j = table
            .parameters
            .iter()
            .position(|(n, _)| n == "vd.dc")
            .unwrap();
        Ok(table
            .points
            .iter()
            .map(|p| p.derivatives[j])
            .collect::<Vec<_>>())
    };
    let actual = run(1)?;
    assert_eq!(actual, run(20)?);
    let phasor = |vd| -> Result<_> {
        let (c, i) = build(vd)?;
        Ok(c.map_ac_frequencies(&hz[..1], None, 1, &Backend::Auto, |p| p.x[i.0])?[0])
    };
    let h = 1e-6;
    let fd = (phasor(0.3 + h)? - phasor(0.3 - h)?) * (0.5 / h);
    close(fd.im, -12.41e-6, 5e-9);
    close(actual[0].re, fd.re, 1e-10);
    close(actual[0].im, fd.im, 1e-12);
    Ok(())
}

#[test]
fn resistive_pad_release_resolves_dense_voltage_and_falling_edge() -> Result<()> {
    const PS: f64 = 1e-12;
    for (method, coupling) in [
        (Method::SpiceTrap, Coupling::Sense),
        (Method::SpiceTrap, Coupling::Lumped),
        (Method::Gear2, Coupling::Pin4),
    ] {
        let run = |workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let dd = b.node("dd");
            let pad = b.node("pad");
            b.voltage(dd, GROUND, Source::Dc(1.));
            b.resistor(pad, GROUND, 200e3);
            let mut d = SsL2e::new(dd, pad, GROUND, 50., coupling);
            d.tfall = Some(1000. * PS);
            d.drive(0., Logic::High, 6, 6);
            let id = b.l2e(d);
            let guard = SsE2l::new(
                pad,
                Threshold::Absolute {
                    low: 0.5,
                    high: 0.5,
                },
                0,
                0,
                AmsDriverHandle {
                    net: AmsSignalId(0),
                    ordinal: 0,
                },
            );
            let mut sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    osdi_workers: workers,
                    initial_step: 10. * PS,
                    max_step: 100. * PS,
                    atol: 1e-6,
                    ..Default::default()
                },
                vec![guard],
                true,
            )?;
            sim.advance(5. * PS)?;
            sim.circuit.driver_mut(id).drive(5. * PS, Logic::Z, 6, 6);
            sim.jump()?;
            let mut voltage = None;
            let mut edges = vec![];
            let sample = 1004. * PS;
            while sim.time < 1006. * PS {
                let (step, events) = sim.step(1006. * PS)?;
                if step.start <= sample && step.end >= sample {
                    voltage =
                        Some(step.node_at(pad, (sample - step.start) / (step.end - step.start)));
                }
                edges.extend(
                    events
                        .into_iter()
                        .filter(|e| e.value == Logic::Low)
                        .map(|e| e.time / PS),
                );
            }
            assert_eq!(edges.len(), 1);
            Ok((voltage.unwrap(), edges[0]))
        };
        let result = run(1)?;
        assert_eq!(result, run(20)?);
        // gp = (1005 - t_ps) / (1000 * 50), gload = 1/200k.
        close(result.0, 0.8, 1e-4);
        close(result.1, 1004.75, 1e-3);
    }
    Ok(())
}
