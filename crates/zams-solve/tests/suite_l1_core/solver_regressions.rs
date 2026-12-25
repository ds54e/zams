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
                // Four 1 pS shunts each from collector to base and substrate.
                let leakage = 4. * 1e-12 * (0.05 - 0.7 + 0.05);
                close(four.0, 1.7758362538053468e-3 + leakage, 1e-13);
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
        // Keep exercising the non-integrable Meyer AC sensitivity path.
        let mut m = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
        m.xqc = 1.;
        b.mos1(m);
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

#[test]
fn parallel_diode_keeps_the_unit_reverse_law() -> Result<()> {
    for build in [spice as fn(&str) -> Result<Circuit>, parse_netlist] {
        let run = |instances, workers| -> Result<_> {
            let c = build(&format!(
                "* reverse leakage
.options gmin=0
V1 a 0 -.5 ac 1
.model dm d(is=100n tt=1n)
{instances}"
            ))?;
            c.set_osdi_workers(workers);
            let branch = c.branch("v1").unwrap().0;
            let dc = c.dc(0., &Backend::Auto)?;
            let ac =
                c.map_ac_frequencies(&[1e6], None, workers, &Backend::Auto, |p| p.x[branch])?[0];
            let q = c.charges(&dc)?[c.node("a").unwrap().0];
            Ok([dc[branch], ac.re, ac.im, q].map(f64::to_bits))
        };
        let pair = run("D1 a 0 dm\nD2 a 0 dm", 1)?;
        close(-f64::from_bits(pair[1]), 3.12e-14, 6e-16);
        for workers in [1, 20] {
            assert_eq!(run("D1 a 0 dm m=2", workers)?, pair);
        }
    }
    Ok(())
}

#[test]
fn spectre_mos1_junction_tracks_diode_temperature() -> Result<()> {
    for temp in [27, 125] {
        let c = parse_netlist(&format!(
            "simulator lang=spectre
opts options temp={temp} tnom=27
model dut mos1 cj=0.1 pb=.8 mj=.5 cox=0 cgdo=0 cgso=0 cgbo=0
M1 (d 0 s 0) dut ad=10p as=10p
simulator lang=spice
.model ref d(cjo=1p vj=.8 m=.5)
D1 0 a ref"
        ))?;
        let [d, s, a] = ["d", "s", "a"].map(|name| c.node(name).unwrap().0);
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let mut bits = vec![];
            for bias in [0., 0.5] {
                let mut x = c.initial();
                for i in [d, s, a] {
                    x[i] = bias;
                }
                let cap = c.ac_jacobians(0., &x)?.1;
                let q = c.charges(&x)?;
                for i in [d, s] {
                    close(cap.get(i, i), cap.get(a, a), 1e-26);
                    close(q[i], q[a], 1e-26);
                    bits.extend([cap.get(i, i).to_bits(), q[i].to_bits()]);
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn capacitor_uses_tnom_of_declaring_scope() -> Result<()> {
    let text = "* model defaults
.temp 77
.model plate c(cj=.1 tc1=.01)
.subckt library_cell p
.model sibling c(cj=.1 tc1=.01)
C1 p 0 sibling l=1u w=1u
.ends
.subckt cell a b d
.options tnom=77
Xlib d library_cell
.model local c(cj=.1 tc1=.01)
C1 a 0 plate l=1u w=1u
C2 b 0 local l=1u w=1u
.ends
X1 a b d cell
C3 c 0 plate l=1u w=1u";
    for build in [spice as fn(&str) -> Result<Circuit>, parse_netlist] {
        let c = build(text)?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let cap = c.ac_jacobians(0., &c.initial())?.1;
            let values = ["a", "b", "c", "d"].map(|name| {
                let i = c.node(name).unwrap().0;
                cap.get(i, i)
            });
            for (got, want) in values.into_iter().zip([150e-15, 100e-15, 150e-15, 150e-15]) {
                close(got, want, 1e-27);
            }
            Ok(values.map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn switch_requires_crossing_the_hysteresis_boundary() -> Result<()> {
    for (start, peak, next, on) in [
        (0., 1.25, 1., false),
        (0., 1.26, 1., true),
        (0., 1.25, 1.5, true),
        (2., 0.75, 1., true),
        (2., 0.74, 1., false),
        (2., 0.75, 0.5, false),
    ] {
        let c = spice(&format!(
            "* switch
Vctrl ctrl 0 PWL(0 {start} 1n {peak} 2n {next} 3n 1)
Vdd dd 0 1
R1 dd out 1k
S1 out 0 ctrl 0 swm
.model swm sw(vt=1 vh=.25 ron=1 roff=1meg)"
        ))?;
        let out = c.node("out").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    osdi_workers,
                    adaptive: false,
                    initial_step: 2e-9,
                    max_step: 2e-9,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            sim.advance(1e-9)?;
            if peak == 1.25 || peak == 0.75 {
                assert_eq!(sim.voltage(out) < 0.5, start > 1.);
            }
            sim.advance(3e-9)?;
            assert_eq!(sim.voltage(out) < 0.5, on, "peak={peak}, next={next}");
            Ok((sim.trajectory_hash, sim.voltage(out).to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn delayed_am_projects_the_jump_at_fixed_charge() -> Result<()> {
    let deck = parse_spice_str(
        "* delayed carrier
V1 in 0 AM(0 1 .5 1meg 5meg 200n 0 90)
R1 in out 1k
C1 out 0 100p
.tran 2n 210n",
        None,
    )?;
    let run = |method, osdi_workers| -> Result<_> {
        let c = unsafe { deck.build_circuit()? };
        let [input, out] = ["in", "out"].map(|s| c.node(s).unwrap());
        let td = c.next_break(0.).unwrap();
        let mut sim = Simulator::new(
            c,
            Config {
                method,
                osdi_workers,
                ..deck.transient_config()?
            },
            vec![],
            true,
        )?;
        while sim.time < td {
            let (step, _) = sim.step(210e-9)?;
            assert_eq!(step.node_at(input, 1.), 0.);
            assert_eq!(step.node_at(out, 1.), 0.);
        }
        assert_eq!(sim.time, td);
        assert_eq!(sim.voltage(input), 1.);
        assert_eq!(sim.voltage(out), 0.);
        sim.advance(210e-9)?;
        assert!((0.09..0.1).contains(&sim.voltage(out)));
        Ok((sim.trajectory_hash, sim.voltage(out).to_bits()))
    };
    for method in [
        Method::TrBdf2,
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
    ] {
        assert_eq!(run(method, 1)?, run(method, 20)?);
    }
    Ok(())
}

#[test]
fn trbdf2_am_mixer_white_noise_with_a_short_final_step() -> Result<()> {
    use zams_solve::floquet::{ForcedOrbit, NoiseReadout, NoiseSource, NoiseSpectrum, Shooting};
    struct Mixer([Node; 3]);
    impl DeviceEval for Mixer {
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
        fn noise_capability(&self) -> NoiseCapability {
            NoiseCapability::WhiteOnly
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(vec![])
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[0] = -p.x[1] * p.x[2];
            s.jf[1] = -p.x[2];
            s.jf[2] = -p.x[1];
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let [lo, input, out] = ["lo", "in", "out"].map(|s| b.node(s));
    let wave = AnalyticWaveform::parse("am", &[0., 1., 0.1, 1., 5., 0., 0., 30.], 1e-3, 1.)?;
    b.voltage(lo, GROUND, Source::Analytic(wave));
    b.resistor(input, GROUND, 1e3);
    let branch = b.dependent_voltage("Bmix", out, GROUND)?;
    b.device(Box::new(Mixer([branch, lo, input])));
    let c = b.build()?;
    let run = |method, osdi_workers| -> Result<_> {
        let h = (1. - 1e-10) / 256.;
        let sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method,
                osdi_workers,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1.,
                max_newton: 3,
                atol: 1e-10,
                rtol: 1e-8,
            },
        )?;
        // The mean square gain of this AM waveform is (1 + 0.1²/2)/2.
        let want = 4. * 1.380649e-23 * 300.15 * 1e3 * (1. + 0.1 * 0.1 / 2.) / 2.;
        let mut bits = vec![];
        for hz in [0., 0.375] {
            let psd = orbit.pnoise_devices(hz, out, NoiseReadout::TimeAverage)?;
            close(psd, want, want * 1e-8);
            let white = orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |_, _| {
                Ok(vec![NoiseSource::between(
                    input,
                    GROUND,
                    NoiseSpectrum::White(4. * 1.380649e-23 * 300.15 / 1e3),
                )])
            })?;
            close(white, want, want * 1e-8);
            bits.extend([psd.to_bits(), white.to_bits()]);
        }
        Ok(bits)
    };
    for method in [Method::BackwardEuler, Method::TrBdf2] {
        assert_eq!(run(method, 1)?, run(method, 20)?);
    }
    Ok(())
}

#[test]
fn trbdf2_uniform_noise_keeps_interval_averaging() -> Result<()> {
    use zams_solve::floquet::{ForcedOrbit, NoiseReadout, Shooting};

    let run = |text, h, max_step, hz, intervals: usize| -> Result<_> {
        let c = spice(text)?;
        let out = c.node("out").unwrap();
        let sim = Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                initial_step: h,
                max_step,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1.,
                max_newton: 10,
                atol: 1e-9,
                rtol: 1e-7,
            },
        )?;
        let mut previous = 0.;
        assert_eq!(orbit.samples().count(), intervals + 1);
        for (time, _) in orbit.samples().skip(1) {
            assert!(time - previous <= max_step);
            previous = time;
        }
        orbit.pnoise_devices(hz, out, NoiseReadout::TimeAverage)
    };

    // A memoryless transfer preserves the physical PSD on both exact
    // and rounded time grids, including mixed shot and flicker noise.
    let divider = "* driven divider
Vin in 0 SIN(0 1 1)
Rtop in out 1k
Rbot out 0 1k
.tran 0.25 1";
    let diode = "* stationary junction
.options gmin=0
I1 0 out 1m
D1 out 0 junction
.model junction d(is=1p kf=1e-20 af=1)
.tran 1m 1";
    let actual = [
        run(divider, 1. / 32., 1. / 32., 0.1, 32)?,
        run(diode, 1e-3, 1e-3 + f64::EPSILON, 0.1, 1000)?,
        run(diode, 1e-3, 1e-3 + f64::EPSILON, 0.2, 1000)?,
        // Without room for upward rounding the uniform mesh needs one more interval.
        run(diode, 1e-3, 1e-3, 0.1, 1001)?,
    ];
    let kt = 1.380649e-23 * 300.15;
    let q = 1.602176634e-19;
    let rd = (kt / q) / (1e-3 + 1e-12);
    let junction = |hz: f64| (2. * q * 1e-3 + 1e-23 / hz) * rd * rd;
    let expected = [4. * kt * 500., junction(0.1), junction(0.2), junction(0.1)];
    for (value, want) in actual.into_iter().zip(expected) {
        close(value, want, 1e-11 * want);
    }
    Ok(())
}

fn pulse_charge_jump(width: usize, height: usize, diode: bool) -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let branch = b.voltage(
        input,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 0.,
            rise: 1e-9,
            width: 1e-9,
            fall: 1e-9,
            period: 5e-9,
        }),
    );
    let nodes: Vec<_> = (0..width * height).map(|_| b.private_node()).collect();
    for (i, &node) in nodes.iter().enumerate() {
        if i == 0 {
            b.capacitor(input, node, 1e-12);
        } else if i % width != 0 {
            b.capacitor(nodes[i - 1], node, 1e-12);
        }
        b.capacitor(node, GROUND, 1e-9);
        if i >= width {
            b.capacitor(nodes[i - width], node, 1e-12);
        }
    }
    if diode {
        b.diode(nodes[0], GROUND, 1e-14, 0.026);
    }
    let c = b.build()?;
    // At the start of the falling edge the source changes slope, so
    // the branch current jumps while the precharged nodes retain voltage.
    let mut old = c.initial();
    old[input.0] = 1.;
    for (i, &node) in nodes.iter().enumerate() {
        old[node.0] = 0.13 / (i + 1) as f64;
    }
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let x = c.solve_consistent_ic_at_jump(2e-9, &old, &Backend::Auto)?;
        for &node in &nodes {
            close(x[node.0], old[node.0], 1e-10);
        }
        close(x[input.0], 1., 1e-12);
        // A 1 pF coupling capacitor feeds at least 1 nF to ground.
        // The effective capacitance lies between 1000/1001 pF and 1 pF.
        assert!((0.999e-3..1e-3).contains(&x[branch.0]));
        if height == 1 {
            // Reduce the series/shunt ladder from the far end, in pF.
            let load = (1..width).fold(1000., |c, _| 1000. + c / (1. + c));
            let leakage = if diode { 1e-14 * 5_f64.exp_m1() } else { 0. };
            close(x[branch.0], (1e-3 * load - leakage) / (1. + load), 1e-16);
        }
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn pulse_capacitive_ladders() {
    for stages in [4, 10, 33, 100] {
        for diode in [false, true] {
            pulse_charge_jump(stages, 1, diode)
                .unwrap_or_else(|e| panic!("{stages} stages, diode={diode}: {e}"));
        }
    }
}

#[test]
fn pulse_capacitive_grid() -> Result<()> {
    pulse_charge_jump(4, 4, false)
}
