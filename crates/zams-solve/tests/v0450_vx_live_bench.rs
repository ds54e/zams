// SPDX-License-Identifier: Apache-2.0
// Release timing includes startup, classification, stepping and observation.
// Build the same assembled circuit for VX and its monolithic reference.
mod live {
    use std::time::{Duration, Instant};
    use zams_solve::{
        Circuit, CircuitBuilder, Config, DenseStep, Method, Mos1, MosType, Node, PulseWaveform,
        ReducedPreset, Result, Simulator, Source, GROUND,
    };

    #[derive(Default)]
    pub(super) struct Run {
        pub wall: Duration,
        pub samples: Vec<Vec<f64>>,
        pub edges: Vec<Vec<(bool, f64)>>,
        pub(super) bits: Vec<u64>,
        pub(super) held_references: usize,
        pub(super) held_jacobians: usize,
        pub(super) skipped_loads: u64,
        pub(super) taylor_hits: u64,
        pub(super) requests: u64,
        pub(super) jacobian_passes: u64,
        pub(super) native: (usize, usize),
        pub(super) weak_pairs: usize,
        pub steps: usize,
        skipped: usize,
        wakes: usize,
        slow: usize,
        digital: usize,
        reflux: usize,
        lanes: usize,
        devices: usize,
        clamp_charge: f64,
        pub(super) fallback: Option<&'static str>,
    }

    impl Run {
        pub(super) fn rmse(&self, other: &Self, row: usize) -> f64 {
            assert!(!self.samples.is_empty());
            assert_eq!(self.samples.len(), other.samples.len());
            let sum: f64 = self
                .samples
                .iter()
                .zip(&other.samples)
                .map(|(a, b)| (a[row] - b[row]).powi(2))
                .sum();
            (sum / self.samples.len() as f64).sqrt()
        }
        pub(super) fn edge_error(&self, other: &Self, row: usize) -> f64 {
            let edges = &self.edges[row];
            assert_eq!(edges.len(), other.edges[row].len(), "row {row}");
            edges
                .iter()
                .zip(&other.edges[row])
                .map(|(&(a, x), &(b, y))| {
                    assert_eq!(a, b);
                    (x - y).abs()
                })
                .fold(0., f64::max)
        }
    }

    pub(super) struct Request<'a> {
        pub rows: &'a [Node],
        pub rail: Node,
        pub threshold: f64,
        pub stop: f64,
        pub grid: f64,
        pub all_bits: bool,
        pub strobe: Option<f64>,
    }

    pub(super) fn execute(c: Circuit, cfg: Config, vx: bool, req: &Request<'_>) -> Result<Run> {
        let mut run = Run {
            edges: vec![vec![]; req.rows.len()],
            ..Run::default()
        };
        let measure = |step: &DenseStep, run: &mut Run| {
            if req.all_bits {
                if run.steps == 0 {
                    run.bits.extend(step.first.iter().map(|v| v.to_bits()));
                }
                run.bits.extend([
                    step.method as u64,
                    step.start.to_bits(),
                    step.middle.to_bits(),
                    step.end.to_bits(),
                ]);
                run.bits.extend(
                    step.stage
                        .iter()
                        .chain(step.last.iter())
                        .map(|v| v.to_bits()),
                );
            }
            run.steps += 1;
            for (&node, list) in req.rows.iter().zip(&mut run.edges) {
                let a = step.first[node.0];
                let b = step.last[node.0];
                if (a >= req.threshold) != (b >= req.threshold) {
                    let (mut left, mut right) = (0., 1.);
                    for _ in 0..48 {
                        let u = 0.5 * (left + right);
                        if (step.node_at(node, u) >= req.threshold) == (a >= req.threshold) {
                            left = u;
                        } else {
                            right = u;
                        }
                    }
                    list.push((b > a, step.time_at(0.5 * (left + right))));
                }
            }
            loop {
                let t = run.samples.len() as f64 * req.grid;
                if t > step.end {
                    break;
                }
                let u = (t - step.start) / (step.end - step.start);
                let sample: Vec<_> = req.rows.iter().map(|&r| step.node_at(r, u)).collect();
                assert!(sample.iter().all(|v| v.is_finite()));
                run.samples.push(sample);
            }
        };
        let start = Instant::now();
        if vx {
            let mut driver = c.vx_transient(cfg, req.rail, req.rows)?;
            if let Some(time) = req.strobe {
                driver.add_strobe(req.rows[0], time, req.grid, req.grid)?;
            }
            let stats = driver.run(req.stop, |step| measure(step, &mut run))?;
            run.wall = start.elapsed();
            eprintln!("VX {stats:?}");
            assert_eq!(stats.steps, run.steps);
            assert_eq!(stats.imbalance, 0.);
            run.digital = stats.digital_partitions;
            run.held_references = stats.native_held_references;
            run.held_jacobians = stats.native_held_jacobians;
            run.skipped_loads = stats.native_skipped_jacobian_loads;
            run.taylor_hits = stats.native_taylor_hits;
            run.requests = stats.native_requests;
            run.jacobian_passes = stats.native_jacobian_passes;
            run.native = (stats.native_partitions, stats.native_devices);
            run.weak_pairs = stats.weak_pairs;
            run.slow = stats.slow_partitions;
            run.skipped = stats.skipped_device_steps;
            run.wakes = stats.wakes;
            run.reflux = stats.reflux_steps;
            run.lanes = stats.calibration_workers;
            run.devices = stats.devices;
            run.clamp_charge = stats.clamp_charge;
            run.fallback = stats.fallback;
        } else {
            let mut sim = Simulator::new(c, cfg, vec![], true)?;
            sim.with_mx_defect_governor(|s| -> Result<()> {
                while s.time < req.stop {
                    let (step, _) = s.step(req.stop)?;
                    measure(&step, &mut run);
                    s.recycle_step(step);
                }
                s.finish_transient()
            })?;
            run.wall = start.elapsed();
            run.requests = sim.tral_stats().total_device_evals;
            run.jacobian_passes = sim.circuit.newton_timing().osdi_newton_evals;
        }
        Ok(run)
    }

    const PS: f64 = 1e-12;
    const V: f64 = 1.2;

    fn pulse(low: f64, high: f64, start: f64, width: f64, period: f64) -> Source {
        Source::Pulse(PulseWaveform {
            lo: low,
            hi: high,
            delay: start * PS,
            rise: 12. * PS,
            fall: 12. * PS,
            width: width * PS,
            period: period * PS,
        })
    }

    fn mos(b: &mut CircuitBuilder, kind: MosType, pins: [Node; 4], width: f64) {
        let [d, g, s, bulk] = pins;
        let mut m = Mos1::new(kind, d, g, s, bulk);
        m.vth = 0.36;
        m.kp = if kind == MosType::Pmos { 60e-6 } else { 120e-6 };
        m.l = 0.18e-6;
        m.w = width * 1e-6;
        m.cox = 4e-3;
        m.cgdo = 5e-11;
        m.cgso = 5e-11;
        m.cj = 0.5e-15 * width;
        b.mos1(m);
    }

    fn inverter(b: &mut CircuitBuilder, vdd: Node, input: Node, output: Node) {
        mos(b, MosType::Pmos, [output, input, vdd, vdd], 2.);
        mos(b, MosType::Nmos, [output, input, GROUND, GROUND], 1.);
    }

    fn chain(b: &mut CircuitBuilder, vdd: Node, mut input: Node, lane: usize, len: usize) -> Node {
        for stage in 0..len {
            let output = b.node(&format!("buf{lane}_{stage}"));
            inverter(b, vdd, input, output);
            input = output;
        }
        input
    }

    fn supply(b: &mut CircuitBuilder) -> Node {
        let v = b.node("vdd");
        b.voltage(v, GROUND, Source::Dc(V));
        v
    }

    fn soc() -> Result<(Circuit, Vec<Node>)> {
        let mut b = CircuitBuilder::new();
        let vdd = supply(&mut b);
        let [a, mid, out] = ["in", "amp", "sense"].map(|s| b.node(s));
        b.voltage(a, GROUND, pulse(0.42, 0.68, 310., 380., 990.));
        b.resistor(vdd, mid, 5000.);
        b.capacitor(mid, GROUND, 38e-15);
        mos(&mut b, MosType::Nmos, [mid, a, GROUND, GROUND], 1.6);
        b.resistor(mid, out, 3300.);
        b.capacitor(out, GROUND, 24e-15);
        let mut rows = vec![out, mid];
        for lane in 0..16 {
            let input = b.node(&format!("select{lane}"));
            b.voltage(
                input,
                GROUND,
                pulse(0., V, 60. + lane as f64 * 98., 580., 3000.),
            );
            let y = chain(&mut b, vdd, input, lane, 16);
            b.capacitor(y, GROUND, 9e-15);
            // Every control path drives a real switch on the shared analog bus.
            let tap = b.node(&format!("tap{lane}"));
            mos(&mut b, MosType::Nmos, [tap, y, out, GROUND], 0.7);
            b.resistor(tap, GROUND, 80e3 + lane as f64 * 4e3);
            b.capacitor(tap, GROUND, 3e-15);
            rows.extend([input, y]);
        }
        Ok((b.build()?, rows))
    }

    // A common, edge-resolved maximum step isolates execution costs. Keep
    // the production reduced Newton flags, chord depths and preset selection.
    fn config(c: &mut Circuit, mx: bool, workers: usize, h: f64) -> Config {
        c.set_reduced_preset(Some(if mx {
            ReducedPreset::Mx {
                reference_max_step: 4. * h,
            }
        } else {
            ReducedPreset::Ax
        }));
        Config {
            method: if mx {
                Method::SpiceTrap
            } else {
                Method::TrBdf2
            },
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers: workers,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            errpreset: if mx {
                zams_solve::ErrPreset::Liberal
            } else {
                zams_solve::ErrPreset::Moderate
            },
            chord_depth: if mx { 2 } else { 3 },
            rtol: if mx { 2.5e-4 } else { 1e-4 },
            observe_trajectory_hash: false,
            ..Config::default()
        }
    }

    fn compare(c: &Circuit, req: &Request<'_>, h: f64) -> Result<(Run, Run, Run)> {
        let run = |mx, vx, workers| {
            let mut circuit = c.clone();
            let cfg = config(&mut circuit, mx, workers, h);
            execute(circuit, cfg, vx, req)
        };
        let mx = run(true, false, 1)?;
        let ax = run(false, false, 1)?;
        let vx = run(true, true, 1)?;
        // Wall-clock speedups are informational on shared CI runners.
        eprintln!(
            "mx {:?} ax {:?} vx {:?}, {:.3}x / {:.3}x, steps {} / {} / {}",
            mx.wall,
            ax.wall,
            vx.wall,
            mx.wall.as_secs_f64() / vx.wall.as_secs_f64(),
            ax.wall.as_secs_f64() / vx.wall.as_secs_f64(),
            mx.steps,
            ax.steps,
            vx.steps
        );
        for workers in [4, 8, 20] {
            let other = run(true, true, workers)?;
            assert_eq!(other.lanes, workers);
            assert!(vx.bits == other.bits, "{workers}T differs");
        }
        assert!(vx.skipped > 0 && vx.slow > 0 && vx.digital >= vx.slow);
        Ok((vx, mx, ax))
    }

    #[test]
    fn soc_live_control_and_analog() -> Result<()> {
        let (c, rows) = soc()?;
        let request = Request {
            rows: &rows,
            rail: c.node("vdd").unwrap(),
            threshold: V / 2.,
            stop: 2700. * PS,
            grid: PS,
            all_bits: true,
            strobe: None,
        };
        let (vx, mx, ax) = compare(&c, &request, PS)?;
        assert!(vx.devices >= 500);
        assert!(vx.clamp_charge > 0. && vx.wakes > 0);
        for reference in [&mx, &ax] {
            let mut worst = 0.0_f64;
            for i in (2..rows.len()).step_by(2) {
                assert_eq!(reference.edges[i].len(), reference.edges[i + 1].len());
                assert!(reference.edges[i].len() >= 2);
                assert_eq!(vx.edges[i + 1].len(), reference.edges[i + 1].len());
                assert_eq!(vx.edges[i].len(), reference.edges[i].len());
                for k in 0..reference.edges[i].len() {
                    let (polarity, t) = reference.edges[i + 1][k];
                    assert_eq!(polarity, vx.edges[i + 1][k].0);
                    assert_eq!(polarity, vx.edges[i][k].0);
                    let delay = t - reference.edges[i][k].1;
                    assert!(delay > 0.);
                    let actual = vx.edges[i + 1][k].1 - vx.edges[i][k].1;
                    worst = worst.max((actual - delay).abs() / delay);
                }
            }
            let rms = vx.rmse(reference, 0).max(vx.rmse(reference, 1));
            eprintln!(
                "SoC worst delay {:.6}% analog {:.6} mV",
                100. * worst,
                1e3 * rms
            );
            assert!(worst <= 0.02 && rms <= 5e-3);
        }
        Ok(())
    }

    #[test]
    fn sram_write_read_and_decoder() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let vdd = supply(&mut b);
        let [q, qb, bl, blb, sel, wr, wrb, pre, s, sb, tail] = [
            "q", "qb", "bl", "blb", "sel", "write", "writeb", "pre", "s", "sb", "tail",
        ]
        .map(|n| b.node(n));
        let pwl = |p: &[(f64, f64)]| Source::Pwl(p.iter().map(|&(t, v)| (t * PS, v)).collect());
        b.voltage(
            sel,
            GROUND,
            pwl(&[
                (0., V),
                (140., V),
                (152., 0.),
                (320., 0.),
                (332., V),
                (540., V),
                (552., 0.),
                (860., 0.),
                (872., V),
                (1040., V),
                (1052., 0.),
            ]),
        );
        b.voltage(wr, GROUND, pulse(0., V, 238., 420., 1800.));
        b.voltage(wrb, GROUND, pwl(&[(0., V), (216., V), (228., 0.)]));
        b.voltage(pre, GROUND, pulse(V, 0., 676., 135., 1800.));
        let [pbl, pblb] = ["pull_bl", "pull_blb"].map(|s| b.node(s));
        b.voltage(pbl, GROUND, pwl(&[(0., 0.), (216., 0.), (228., V)]));
        b.voltage(pblb, GROUND, pulse(V, 0., 238., 420., 1800.));
        mos(&mut b, MosType::Pmos, [bl, pbl, vdd, vdd], 10.);
        mos(&mut b, MosType::Pmos, [blb, pblb, vdd, vdd], 10.);
        let wl = chain(&mut b, vdd, sel, 0, 6);
        b.capacitor(wl, GROUND, 4e-15);
        for lane in 1..12 {
            let control = b.node(&format!("row{lane}"));
            b.voltage(control, GROUND, pulse(0., V, lane as f64 * 94., 60., 1800.));
            let wordline = chain(&mut b, vdd, control, lane, 6);
            b.capacitor(wordline, GROUND, 8e-15);
        }
        for (node, other, line, write, sense) in [(q, qb, bl, wr, s), (qb, q, blb, wrb, sb)] {
            mos(&mut b, MosType::Pmos, [node, other, vdd, vdd], 0.7);
            mos(&mut b, MosType::Nmos, [node, other, GROUND, GROUND], 3.);
            mos(&mut b, MosType::Nmos, [line, wl, node, GROUND], 1.6);
            b.capacitor(line, GROUND, 22e-15);
            b.resistor(line, vdd, 40e3);
            mos(&mut b, MosType::Nmos, [line, write, GROUND, GROUND], 12.);
            mos(&mut b, MosType::Pmos, [line, pre, vdd, vdd], 12.);
            b.resistor(vdd, sense, 6700.);
            b.capacitor(sense, GROUND, 5e-15);
            mos(&mut b, MosType::Nmos, [sense, line, tail, GROUND], 1.4);
        }
        b.resistor(tail, GROUND, 2800.);
        let c = b.build()?;
        let rows = [wl, q, qb, bl, blb, s, sb];
        let proof = c.vx_islands("vx", vdd, &[])?;
        assert!(proof.is_digital(c.node("buf0_1").unwrap()));
        assert!(rows.iter().all(|&n| !proof.is_digital(n)));
        let req = Request {
            rows: &rows,
            rail: vdd,
            stop: 1200. * PS,
            grid: PS,
            threshold: V / 2.,
            all_bits: true,
            strobe: None,
        };
        let (vx, mx, ax) = compare(&c, &req, PS)?;
        for reference in [&mx, &ax] {
            let rms = (1..7).map(|i| vx.rmse(reference, i)).fold(0., f64::max);
            eprintln!(
                "SRAM max RMSE {:.6} mV, WL {:.6} ps",
                rms * 1e3,
                vx.edge_error(reference, 0) / PS
            );
            assert!(rms <= 5e-3);
            assert!(vx.edge_error(reference, 0) < 2. * PS);
        }
        assert!(vx.samples[100][1] > 0.9 * V && vx.samples[100][2] < 0.1 * V);
        assert!(vx.samples[620][1] < 0.1 * V && vx.samples[620][2] > 0.9 * V);
        let read = &vx.samples[1030];
        assert!(read[3] + 0.1 < read[4] && read[5] > read[6]);
        assert!(vx.samples[1190][1] < 0.1 * V && vx.samples[1190][2] > 0.9 * V);
        Ok(())
    }

    const MODELS: &str = "
.model n nmos level=1 kp=250u vto=0.36 lambda=0.01 cgdo=50p cgso=50p
.model p pmos level=1 kp=170u vto=-0.36 lambda=0.01 cgdo=50p cgso=50p
";

    #[test]
    fn driven_nand_nor_and_loaded_buffer() -> Result<()> {
        // Unassisted stacks with a real charge state on the midpoint.
        // The extra inverters exercise both sleep and downstream wakeup.
        let net = format!(
            "{MODELS}
Vdd vdd 0 1.2
Va a 0 pulse(0 1.2 80p 12p 12p 560p 1n)
Vb b 0 pulse(0 1.2 160p 12p 12p 420p 1n)
Vc c 0 pulse(0 1.2 440p 12p 12p 240p 1n)
Vd d 0 pulse(0 1.2 790p 12p 12p 100p 1n)
Mp1 nand a vdd vdd p w=2u l=200n
Mp2 vdd b nand vdd p w=2u l=200n
Mn1 nand a nx 0 n w=2u l=200n
Mn2 nx b 0 0 n w=2u l=200n
Cnx nx 0 1f
Cnand nand 0 3f
Mn3 nor nand 0 0 n w=1u l=200n
Mn4 nor c 0 0 n w=1u l=200n
Mn5 nor d 0 0 n w=1u l=200n
Mp3 nor nand px vdd p w=4u l=200n
Mp4 px c py vdd p w=4u l=200n
Mp5 py d vdd vdd p w=4u l=200n
Cpx px vdd 1f
Cpy py 0 1f
Cnor nor 0 3f
Mp6 inv nor vdd vdd p w=2u l=200n
Mn6 inv nor 0 0 n w=1u l=200n
Cinv inv 0 4f
Mp7 out inv vdd vdd p w=2u l=200n
Mn7 out inv 0 0 n w=1u l=200n
Cout out 0 8f
"
        );
        let c = zams_solve::parse_netlist(&net)?;
        let rail = c.node("vdd").unwrap();
        let output = c.node("out").unwrap();
        let proof = c.vx_islands("vx", rail, &[output])?;
        for r in ["nand", "nor", "inv"] {
            assert!(proof.is_digital(c.node(r).unwrap()), "{r}");
        }
        assert_eq!(proof.digital().len(), 3);
        assert!(!proof.is_digital(output));
        let req = Request {
            rail,
            rows: &[output],
            threshold: V / 2.,
            stop: 960. * PS,
            grid: PS,
            all_bits: true,
            strobe: None,
        };
        let cfg = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: PS,
            max_step: PS,
            ..Config::default()
        };
        let exact = execute(c.clone(), cfg.clone(), false, &req)?;
        let vx = execute(c, cfg, true, &req)?;
        assert!(vx.skipped > 0 && vx.wakes > 0);
        assert_eq!(vx.edges[0].len(), 2);
        assert!(vx.samples[360][0] > 0.9 * V && vx.samples[550][0] < 0.1 * V);
        assert!(vx.edge_error(&exact, 0) < PS && vx.rmse(&exact, 0) < 5e-3);

        for (extra, blocked) in [
            ("Rtap nx 0 1k", "nand"),
            ("Mtap y px 0 0 n", "nor"),
            ("Ccross nor nand 1f", "nand"),
            ("Cbig nand 0 120f", "nand"),
            ("Creturn inv nx 1f", "inv"),
        ] {
            let c = zams_solve::parse_netlist(&format!("{net}{extra}"))?;
            let proof = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
            assert!(!proof.is_digital(c.node(blocked).unwrap()), "{extra}");
        }
        Ok(())
    }

    #[test]
    fn weak_pex_chain_holds_and_wakes_with_both_plates_live() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = supply(&mut b);
        let input = b.node("in");
        b.voltage(input, GROUND, pulse(0., V, 500., 2500., 6000.));
        let mut last = input;
        let mut taps = Vec::new();
        for i in 0..6 {
            let y = b.node(&format!("y{i}"));
            inverter(&mut b, rail, last, y);
            b.capacitor(y, GROUND, 16e-15);
            if i > 0 && i < 5 {
                b.capacitor(y, last, 1e-15);
            }
            taps.push(y);
            last = y;
        }
        let c = b.build()?;
        let proof = c.vx_islands("vx", rail, &[last])?;
        assert_eq!(proof.plan().cap_edges().len(), 4);
        assert_eq!(proof.weak_pairs(), 4);
        assert!(taps[..5].iter().all(|&row| proof.is_digital(row)));
        let request = Request {
            rail,
            rows: &[last],
            threshold: V / 2.,
            stop: 5000. * PS,
            grid: PS,
            all_bits: false,
            strobe: None,
        };
        let cfg = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: PS,
            max_step: PS,
            ..Config::default()
        };
        let exact = execute(c.clone(), cfg.clone(), false, &request)?;
        let vx = execute(c, cfg, true, &request)?;
        assert_eq!(vx.slow, 5);
        assert!(vx.skipped > 0 && vx.wakes > 0);
        assert_eq!(vx.edges[0].len(), 2);
        assert!(vx.edge_error(&exact, 0) < PS && vx.rmse(&exact, 0) < 5e-3);
        Ok(())
    }

    const RING: &str = "
M1 a z vdd vdd p w=2u l=200n
M2 a z 0 0 n w=1u l=200n
M3 b a vdd vdd p w=2u l=200n
M4 b a 0 0 n w=1u l=200n
M5 y b vdd vdd p w=2u l=200n
M6 y b 0 0 n w=1u l=200n
Cy y 0 12f
Ikick 0 y pulse(0 100u 5p 2p 2p 12p 2n)
";
    fn parity(net: &str, node: &str, strobe: Option<f64>) -> Result<Run> {
        let c = zams_solve::parse_netlist(&format!("{MODELS}\n{net}\n.tran 1p 800p\n"))?;
        let rail = c.node("vdd").unwrap();
        let req = Request {
            rows: &[c.node(node).unwrap()],
            rail,
            threshold: V / 2.,
            stop: 800. * PS,
            grid: PS,
            all_bits: true,
            strobe,
        };
        if strobe.is_none() && !net.contains("Vdd vdd 0 pwl") {
            assert!(
                c.vx_islands("vx", rail, &[])?.digital().is_empty(),
                "unguarded trap {net}"
            );
        }
        let cfg = Config {
            initial_step: PS,
            max_step: PS,
            adaptive: false,
            ..Config::default()
        };
        let exact = execute(c.clone(), cfg.clone(), false, &req)?;
        let guarded = execute(c, cfg, true, &req)?;
        assert!(
            exact.bits == guarded.bits,
            "{node} failed full-state parity"
        );
        assert_eq!(guarded.skipped, 0);
        assert_eq!(guarded.reflux, 0);
        assert!(guarded.fallback.is_some());
        Ok(guarded)
    }

    #[test]
    fn feedback_and_dynamic_traps() -> Result<()> {
        for feedback in [
            "Rfb y z 100",
            "Cfb y z 20f\nRbias z 0 1meg",
            "Mcap y z y 0 n\nRbias z 0 1meg",
            "Mbulk y vdd y z p\nRbias z 0 1meg",
            "Mgb vdd y 0 z n\nRbias z 0 1meg",
        ] {
            let run = parity(&format!("Vdd vdd 0 1.2\n{RING}{feedback}"), "y", None)?;
            assert_eq!((run.digital, run.slow), (0, 0), "{feedback}");
            if feedback.starts_with("Rfb") {
                assert!(run.edges[0].len() > 2);
            }
        }
        let input = "
Vdd vdd 0 1.2
Vclk clk 0 pulse(0 1.2 80p 10p 10p 120p 320p)
Vphi phi 0 pulse(1.2 0 80p 10p 10p 120p 320p)
";
        let contended = parity(
            &format!("{input}Mp y clk vdd vdd p\nMn y clk 0 0 n\nMextra y phi 0 0 n"),
            "y",
            None,
        )?;
        assert_eq!((contended.digital, contended.slow), (0, 0));
        let converter = "
Vin in 0 0.64
Vref ref 0 0.55
Mb boot phi vdd 0 n
Cboot boot clk 100f
Rbleed boot 0 10meg
Msamp sample boot in 0 n
Chold sample 0 35f
C0 sample clk 10f
C1 sample phi 20f
Rleak sample 0 10meg
Mtail tail clk 0 0 n w=3u l=200n
Mleft l sample tail 0 n
Mright r ref tail 0 n
Mreset1 qp clk vdd vdd p
Mreset2 qn clk vdd vdd p
Mpl qp qn vdd vdd p
Mpr qn qp vdd vdd p
Mnl qp qn l 0 n
Mnr qn qp r 0 n
Cl l 0 8f
Cr r 0 8f
Cqp qp 0 10f
Cqn qn 0 10f
Rtail tail 0 10meg
Rl l 0 10meg
Rr r 0 10meg
";
        let pump = "
Mp1 x vdd vdd 0 n
Mp2 y x x 0 n
Mp3 store y y 0 n
Cx x clk 25f
Cy y phi 25f
Co store 0 80f
Rout store 0 1meg
";
        for (net, out) in [(converter, "qp"), (pump, "store")] {
            let run = parity(&format!("{input}{net}"), out, None)?;
            assert_eq!((run.digital, run.slow), (0, 0));
            assert!(run
                .samples
                .iter()
                .any(|r| (r[0] - run.samples[0][0]).abs() > 0.01));
        }
        Ok(())
    }

    #[test]
    fn strobe_and_supply_droop() -> Result<()> {
        let path = "
Va input 0 pulse(0 1.2 100p 10p 10p 220p 600p)
Mp x input vdd vdd p
Mn x input 0 0 n
Mpo out x vdd vdd p
Mno out x 0 0 n
Cout out 0 8f
";
        let guarded = parity(&format!("Vdd vdd 0 1.2\n{path}"), "out", Some(160. * PS))?;
        assert_eq!(guarded.fallback, Some("strobe"));
        assert!(guarded.digital > 0 && guarded.wakes > 0);
        let droop = parity(
            &format!("Vdd vdd 0 pwl(0 1.2 180p 1.2 210p 0.9 330p 1.2)\n{path}"),
            "out",
            None,
        )?;
        assert_eq!(droop.fallback, Some("unfixed supply"));
        Ok(())
    }

    #[test]
    fn live_reflux_and_rollback() -> Result<()> {
        // Sense an unprobed driver through a unilateral transconductance.
        // The slow plate has its own shunt and charge. During a transition
        // the predicted boundary must be rejected before the callback.
        let mut b = CircuitBuilder::new();
        let vdd = supply(&mut b);
        let input = b.node("clock");
        b.voltage(input, GROUND, pulse(0., V, 110., 210., 700.));
        let driver = chain(&mut b, vdd, input, 0, 3);
        let plate = b.node("plate");
        b.vccs(GROUND, plate, driver, GROUND, 1e-4);
        b.resistor(plate, GROUND, 1e4);
        b.capacitor(plate, GROUND, 0.5e-12);
        let c = b.build()?;
        let cfg = Config {
            method: Method::BackwardEuler,
            initial_step: PS,
            max_step: PS,
            adaptive: false,
            ..Config::default()
        };
        let stop = 530. * PS;
        let run = c.clone().vx_transient(cfg.clone(), vdd, &[])?;
        let mut t = 0.;
        let mut samples = vec![];
        let stats = run.run(stop, |step| {
            assert_eq!(step.start, t);
            t = step.end;
            samples.push((t, step.last[plate.0]));
        })?;
        eprintln!("reflux {stats:?}");
        assert_eq!(t, stop);
        assert!(stats.reflux_steps > 0 && stats.transferred > 0.);
        assert_eq!(stats.imbalance, 0.);
        assert!(stats.wakes > 0 && stats.steps == samples.len());
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        let mut k = 0;
        let mut error = 0.0_f64;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            while k < samples.len() && samples[k].0 <= step.end {
                let (time, v) = samples[k];
                let u = (time - step.start) / (step.end - step.start);
                error = error.max((step.node_at(plate, u) - v).abs());
                k += 1;
            }
            sim.recycle_step(step);
        }
        assert_eq!(k, samples.len());
        eprintln!("reflux worst voltage {:.6} mV", error * 1e3);
        assert!(error < 1e-3);
        assert!(samples.iter().any(|&(_, v)| v < 1.17));
        Ok(())
    }

    #[test]
    fn adaptive_trbdf2_and_midrail_dwell() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let vdd = supply(&mut b);
        let input = b.node("enable");
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![
                (0., 0.),
                (95. * PS, 0.),
                (105. * PS, V / 2.),
                (139. * PS, V / 2.),
                (149. * PS, V),
                (450. * PS, V),
                (462. * PS, 0.),
            ]),
        );
        let output = chain(&mut b, vdd, input, 0, 8);
        b.capacitor(output, GROUND, 10e-15);
        let c = b.build()?;
        let rows = [input, output];
        let request = Request {
            rows: &rows,
            rail: vdd,
            stop: 840. * PS,
            grid: 0.5 * PS,
            threshold: 0.5 * V,
            all_bits: true,
            strobe: None,
        };
        let cfg = Config {
            initial_step: PS / 4.,
            max_step: 2. * PS,
            adaptive: true,
            ..Config::default()
        };
        let reference = Config {
            adaptive: false,
            max_step: PS / 4.,
            ..cfg.clone()
        };
        let exact = execute(c.clone(), reference, false, &request)?;
        let vx = execute(c, cfg, true, &request)?;
        assert!(vx.skipped > 0);
        assert!(vx.edges[1].len() >= 2);
        eprintln!(
            "adaptive TR-BDF2 edge {:.6} ps, RMSE {:.6} mV",
            vx.edge_error(&exact, 1) / PS,
            1e3 * vx.rmse(&exact, 1)
        );
        assert!(vx.edge_error(&exact, 1) < PS);
        assert!(vx.rmse(&exact, 1) < 5e-3);
        Ok(())
    }
}

// The solver has no dependency on the CLI or VAMS. Link a separate test
// executable against the workspace release libraries so the benchmark
// uses the real deck router, trusted model loader and PEX transforms.
// cargo test --offline --locked --release -p zams-solve --test v0450_vx_live_bench \
//     -- --ignored --exact sky130_b01 --nocapture
#[cfg(unix)]
#[test]
#[ignore = "requires trusted local SKY130 B01 and BSIM4 OSDI inputs"]
fn sky130_b01() {
    let script = r#"
if [[ ! -f "$HOME/zams-work/decks/b01_4conv.sp" || ! -f "$HOME/zams-work/osdi/osdi/bsim4_ecl.osdi" ]]; then
    echo "optional B01 inputs absent"
    exit 0
fi
work=$(mktemp -d "${TMPDIR:-/tmp}/zw.XXXXXXXX")
export TMPDIR="$work" CLAUDE_CODE_TMPDIR="$work"
trap 'rm -f -- "$work/sky"; rmdir -- "$work"' EXIT
export CARGO_INCREMENTAL=0 CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$HOME/zams-work/shared-target}"
cargo build --offline --locked --release --lib -p zams-cli -p zams-vams -p zams-solve -p zams-api -p zams-osdi
release="$CARGO_TARGET_DIR/release"
args=()
for k in cli api solve osdi vams; do
    args+=(--extern "zams_$k=$release/libzams_$k.rlib")
done
for dep in "$release"/deps "$release"/build/{cfg-if,libloading,zams-*}/*/out; do
    if [[ -d "$dep" ]]; then args+=(-L dependency="$dep"); fi
done
export CARGO_MANIFEST_DIR="$PWD/crates/zams-cli" CARGO_PKG_NAME=zams-cli CARGO_TARGET_TMPDIR="$work"
rustc --edition 2021 --test --crate-name vx_sky -C opt-level=3 "${args[@]}" - -o "$work/sky" <<'RS'
include!(concat!(env!("CARGO_MANIFEST_DIR"),"/tests/v015_b01_multirate_profile.rs"));
include!(concat!(env!("CARGO_MANIFEST_DIR"),"/../zams-solve/tests/v0450_vx_live_bench.rs"));
b01_live!();
RS
"$work/sky" --exact sky130_b01_live --nocapture
"#;
    let status = std::process::Command::new("bash")
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../.."))
        .args(["-eu", "-c", script])
        .status()
        .unwrap();
    assert!(status.success());
}

// SKY130's model router, folding, and PEX lumping live in the binary crate.
// Compile this fixture beside v015_b01_multirate_profile.rs to use those
// bindings and the same trusted library loader as the CLI.
#[allow(unused_macros)]
macro_rules! b01_live {
    () => {
        #[test]
        fn sky130_b01_live() -> Result<()> {
            use zams_solve::ReducedPreset;
            let root = PathBuf::from(env::var_os("HOME").unwrap()).join("zams-work");
            let path = root.join("decks/b01_4conv.sp");
            let osdi = root.join("osdi/osdi/bsim4_ecl.osdi");
            if !path.is_file() || !osdi.is_file() {
                eprintln!("optional B01 inputs absent");
                return Ok(());
            }
            // Protect the same pins we sample before MX can lump their coupling
            // capacitors, just as sim does for explicit voltage probes.
            let mut names: Vec<_> = (0..11).map(|i| format!("d{i}")).collect();
            names.extend(["dv", "xdut.cdacn/topn", "xdut.cdacp/topp"].map(String::from));
            let probes: Vec<_> = names.iter().cloned().map(deck::Probe::Voltage).collect();
            let run = |preset: &str, workers: usize, all_bits: bool| -> Result<_> {
                let wall = std::time::Instant::now();
                let mx = preset != "ax";
                let deck = if mx {
                    mx_deck_with_probes(&path, &osdi, &probes)?
                } else {
                    let flags = BTreeMap::from([
                        ("--osdi".into(), osdi.to_string_lossy().into_owned()),
                        ("--threads".into(), WORKERS.to_string()),
                    ]);
                    let (cards, parasitics) = deck::load_inputs(&path, &flags, false, Some("tran"))?;
                    let mut options = front::TransientOptions::new(true, None, WORKERS, parasitics.clone());
                    options.protect_outputs(&probes, false);
                    let mut plan = deck::DeckPlan::new(&cards, &flags, parasitics)?;
                    plan.template.enable_optimizations(options)?;
                    let mut d = plan.point(0, &plan.models)?;
                    d.options.insert("v_bypass".into(), "1e-6".into());
                    if let Some(network) = plan.template.take_optimizations(0)?.network {
                        d.parasitics = Some(std::sync::Arc::new(network));
                    }
                    d
                };
                let builder = deck.builder_with_drives(&mut BTreeMap::new())?;
                let mut c = deck.finish_circuit(builder)?;
                c.tighten_initial_dc();
                let (_, stop) = deck.tran.unwrap();
                assert_eq!(stop, B01_STOP);
                let mut cfg = deck.noise_config(&c, &BTreeMap::new(), stop)?;
                cfg.reduced_newton = true;
                cfg.reduced_step_control = true;
                cfg.step_ladder = true;
                cfg.chord_depth = if mx { 2 } else { 3 };
                cfg.osdi_workers = workers;
                cfg.observe_trajectory_hash = false;
                cfg.tral = None;
                c.set_reduced_preset(Some(if mx {
                    let reference_max_step = 4. * cfg.max_step;
                    cfg.max_step *= zams_api::env::ZamsEnv::from_env()?.max_step;
                    ReducedPreset::Mx { reference_max_step }
                } else {
                    ReducedPreset::Ax
                }));
                c.set_adapter_mode(if mx {
                    zams_api::AdapterMode::Mx
                } else {
                    zams_api::AdapterMode::Ax
                })?;
                let rail = c.node("vddd").unwrap();
                let rows: Vec<_> = names.iter().map(|name| c.node(name).unwrap()).collect();
                let plan = c.ccc_plan()?.stats();
                eprintln!("B01 {preset} {workers}T {plan:?}");
                if mx {
                    assert_eq!((plan.devices, plan.partitions), (1415, 340));
                }
                let grid = 12.5e-12;
                let output = live::execute(
                    c,
                    cfg,
                    preset == "vx",
                    &live::Request {
                        rows: &rows,
                        rail,
                        threshold: 0.9,
                        stop,
                        grid,
                        all_bits,
                        strobe: None,
                    },
                )?;
                let mut words = vec![];
                for cycle in 2..=5 {
                    let index = ((cycle as f64 * 195.3125e-9 - 1e-9) / grid).round() as usize;
                    let data = &output.samples[index];
                    assert!(data[11] > 0.9, "missing DV at cycle {cycle}");
                    let mut word = 0;
                    for i in 0..11 {
                        assert!(data[i] < 0.36 || data[i] > 1.44);
                        assert_eq!(
                            output.samples[index - 8][i] > 0.9,
                            output.samples[index + 8][i] > 0.9
                        );
                        word |= usize::from(data[i] > 0.9) << i;
                    }
                    words.push(word);
                }
                let elapsed = wall.elapsed();
                eprintln!(
                    "B01 {preset} {workers}T {:?} steps {} raw D10..D0 {words:?} DV {:?}",
                    output.wall, output.steps, output.edges[11]
                );
                eprintln!("B01 {preset} {workers}T device requests {} Jacobian passes {}",
                    output.requests,output.jacobian_passes);
                eprintln!("B01 {preset} {workers}T including deck load and decode {elapsed:?}");
                assert_eq!(words, [1093, 1231, 1364, 1487]);
                Ok((output, words))
            };
            // Time all presets with the same observations and no trace copies.
            let (mx, ref_codes) = run("mx",WORKERS,false)?;
            let (vx, codes) = run("vx",WORKERS,false)?;
            let (ax, ax_codes) = run("ax",WORKERS,false)?;
            // Reverse both comparisons to expose drift or a warm-cache advantage.
            let (ax2, _) = run("ax",WORKERS,false)?;
            let (vx2, _) = run("vx",WORKERS,false)?;
            let (mx2, _) = run("mx",WORKERS,false)?;
            for (first, second) in [(&mx,&mx2),(&vx,&vx2),(&ax,&ax2)] {
                assert!(first.samples == second.samples && first.edges == second.edges);
                assert_eq!(first.requests,second.requests);
                assert_eq!(first.jacobian_passes,second.jacobian_passes);
            }
            assert!(vx.native.0 >= 100 && vx.native.1 >= 300);
            assert!(vx.weak_pairs > 0);
            assert!(vx.held_jacobians > 0 && vx.held_jacobians <= vx.held_references);
            assert!(vx.skipped_loads >= vx.held_jacobians as u64);
            assert!(vx.skipped_loads <= vx.jacobian_passes * vx.native.1 as u64);
            assert!(vx.taylor_hits > 0 && vx.taylor_hits <= vx.requests);
            assert!(vx.requests < mx.requests);
            for (name, reference, second) in [("mx", &mx, &mx2), ("ax", &ax, &ax2)] {
                let worst = (0..12)
                    .map(|i| vx.edge_error(reference, i))
                    .fold(0., f64::max);
                eprintln!("B01 VX vs {name} speed {:.9}x max pin edge {:.12e} ps DV {:.12e} ps RMSE CDAC N/P/DV {:.12e}/{:.12e}/{:.12e} mV",
                    (reference.wall+second.wall).as_secs_f64()/(vx.wall+vx2.wall).as_secs_f64(),worst*1e12,
                    vx.edge_error(reference,11)*1e12,vx.rmse(reference,12)*1e3,vx.rmse(reference,13)*1e3,vx.rmse(reference,11)*1e3);
            }
            if vx.fallback.is_some() {
                assert!(mx.samples == vx.samples && mx.edges == vx.edges);
            }
            assert_eq!(codes, ref_codes);
            assert_eq!(codes, ax_codes);
            assert!(vx.fallback.is_none() && vx.held_references > 0);
            let (first, words) = run("vx",1,true)?;
            assert_eq!(words, codes);
            assert!(first.samples == vx.samples && first.edges == vx.edges);
            for workers in [4,8,WORKERS] {
                let (next, words) = run("vx",workers,true)?;
                assert_eq!(words, codes);
                assert!(first.bits == next.bits, "VX state mismatch at {workers}T");
                assert!(first.samples == next.samples && first.edges == next.edges);
                assert_eq!(first.held_references, next.held_references);
                assert_eq!(first.held_jacobians, next.held_jacobians);
                assert_eq!(first.skipped_loads, next.skipped_loads);
                assert_eq!(first.requests, next.requests);
                assert_eq!(first.taylor_hits, next.taylor_hits);
                eprintln!("B01 VX 1T == {workers}T, {} words, 0 ULP",first.bits.len());
            }
            Ok(())
        }
    }
}
