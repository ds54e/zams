//! Offline PEX benchmarks for the block Lanczos solver. Both need the
//! external deck generator and an optimized build.
mod tests {
    use super::super::tests::{check_bracket, compare};
    use super::super::*;
    use crate::{Circuit, Config, Method, PassiveSchur, Simulator};
    use std::hint::black_box;

    fn generated_deck(preset: &str) -> String {
        use std::{fs, process::Command};
        let dir = crate::native::temp_dir().join(format!(
            "lanczos3d-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        fs::create_dir(&dir).unwrap();
        let path = dir.join(format!("{preset}.sp"));
        let status = Command::new("python3")
            .arg("/tmp/gen_pex_bench.py")
            .args(["--preset", preset, "--out"])
            .arg(&path)
            .status()
            .unwrap();
        assert!(status.success());
        let deck = fs::read_to_string(&path).unwrap();
        fs::remove_file(path).unwrap();
        fs::remove_dir(dir).unwrap();
        deck
    }

    fn pex(preset: &str) -> Result<(Matrix, Matrix, usize)> {
        use std::collections::BTreeSet;
        let deck = generated_deck(preset);
        // Keep only passive cards and the numerical shunt option. The
        // generator uses one-line M and V cards, all terminals are named.
        let mut ports = BTreeSet::new();
        let mut rc = String::new();
        let mut mos = 0;
        for line in deck.lines() {
            if line.starts_with(['R', 'C']) || line.starts_with(".option ") {
                rc.push_str(line);
                rc.push('\n');
            } else if line.starts_with(['M', 'V']) {
                let active = line.starts_with('M');
                mos += usize::from(active);
                ports.extend(
                    line.split_whitespace()
                        .skip(1)
                        .take(if active { 4 } else { 2 }),
                );
            }
        }
        assert_eq!(mos, 64);
        ports.remove("0");
        let circuit = crate::parse_netlist(&rc)?;
        let p = ports.len();
        let dim = circuit.initial().len();
        let mut index = vec![usize::MAX; dim];
        for (j, port) in ports.into_iter().enumerate() {
            index[circuit.node(port).unwrap().0] = j;
        }
        let mut next = p;
        for i in &mut index {
            if *i == usize::MAX {
                *i = next;
                next += 1;
            }
        }
        let stamp = |triples: Vec<(usize, usize, f64)>| {
            let mut m = Matrix::new(dim);
            for (i, j, v) in triples {
                m.add(index[i], index[j], v);
            }
            m
        };
        let stamps = circuit.passive_linear_decomposition();
        Ok((stamp(stamps.g_lin), stamp(stamps.c_lin), p))
    }

    /// Requires /tmp/gen_pex_bench.py. Run with --release -- --ignored --nocapture.
    #[test]
    #[ignore = "real PEX decks and timed exact reference solves"]
    fn pex_release_benchmark() -> Result<()> {
        const HIGH: f64 = 1e13;
        const WORKERS: usize = 20;
        const RUNS: usize = 512;
        const TOL: f64 = 1e-6;
        // The large preset is 84*70*6 mesh nodes plus 64 internal
        // signal nodes, less 32 MOS taps promoted into the border.
        for (preset, n, blocks) in [("medium", 13_856, 8), ("large", 35_312, 12)] {
            let (g, c, p) = pex(preset)?;
            assert_eq!((g.dim() - p, p), (n, 67));
            let (gi, gb) = Border::split(&g, p)?;
            let (ci, cb) = Border::split(&c, p)?;
            let mut coupled = gi.clone();
            for i in 0..n {
                for &(j, x) in ci.row(i) {
                    coupled.add(i, j, HIGH * x);
                }
            }
            let shifted = Factor::new(&coupled)?;
            let shifted_nnz = shifted.plan.factor_nnz();
            let shifted_ms = shifted.numeric.as_secs_f64() * 1e3;
            let shifted_total = shifted.total.as_secs_f64() * 1e3;
            drop(shifted);
            let start = Instant::now();
            // The generated clock has a 100 ps transition. Use the
            // 0.5 / rise-time knee, independent of the BE k range.
            let band = || Band {
                k: 1e9..=HIGH,
                f_knee: 0.5 / 100e-12,
            };
            let mut m =
                BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, band(), TOL, blocks, WORKERS)?;
            let build = start.elapsed().as_secs_f64();
            let factor = &m.interior.factor;
            let ms = |t: Duration| t.as_secs_f64() * 1000.;
            let t = &m.times;
            let before = if preset == "medium" { 976. } else { 5793. };
            let other = build * 1000.
                - ms(t.validate
                    + t.cw
                    + factor.total
                    + t.dc
                    + t.moments
                    + t.solve
                    + t.spmm
                    + t.orthogonalize
                    + t.project
                    + t.eigen
                    + t.bounds
                    + t.band);
            eprintln!("{preset} before={before:.3}ms after={:.3}ms validate={:.3}ms CW={:.3}ms G_symbolic_setup={:.3}ms G_numeric={:.3}ms X0={:.3}ms DC_moments={:.3}ms Lanczos_solve={:.3}ms C_SpMM={:.3}ms reorth_QR_deflation={:.3}ms projection={:.3}ms eig={:.3}ms bounds={:.3}ms band={:.3}ms other={other:.3}ms",
            build*1e3,ms(t.validate),ms(t.cw),ms(factor.total-factor.numeric),ms(factor.numeric),ms(t.dc),ms(t.moments),ms(t.solve),ms(t.spmm),ms(t.orthogonalize),ms(t.project),ms(t.eigen),ms(t.bounds),ms(t.band));
            eprintln!("{preset} alpha_CW={:.8e} f_knee={:e}Hz j_omega_intervals={} j_omega_relative={:.6e} j_omega_CW_absolute={:.6e} k_endpoints_CW_absolute={:?}",
            m.interior.alpha,band().f_knee,m.ac.intervals,m.ac.relative,m.ac.cw,m.endpoint_cw);
            let nnz = factor.plan.factor_nnz();
            eprintln!("{preset} n={n} p={p} workers={WORKERS} numeric LDL G={:.3}ms G+kC={shifted_ms:.3}ms k={HIGH:e} L strict={nnz}/{shifted_nnz} including diagonal={}/{}",
                factor.numeric.as_secs_f64()*1e3,n+nnz,n+shifted_nnz);
            eprintln!(
                "{preset} including setup G={:.3}ms G+kC={shifted_total:.3}ms",
                factor.total.as_secs_f64() * 1e3
            );
            eprintln!("{preset} build={build:.6}s blocks={} rank={} band_relative_bound={:.6e} omitted_moment={:.6e}",
                m.blocks,m.q.len(),m.relative,m.bounds.moment);
            assert!(nnz < shifted_nnz && m.relative <= TOL);
            let mut exact = PassiveSchur::new(g, c, p, WORKERS)?;
            let mut worst = (HIGH, 0.);
            let grid: Vec<f64> = (0..=16).map(|i| 10_f64.powf(9. + i as f64 / 4.)).collect();
            for &k in &grid {
                let s = m.eval_schur(k)?;
                let reference = exact.h_red(k)?;
                let rel = compare(&s, reference);
                assert!(
                    rel <= m.relative && rel < TOL,
                    "{preset} k={k:e} error={rel:e}"
                );
                if rel > worst.1 {
                    worst = (k, rel);
                }
            }
            assert_eq!(exact.stats().cache_misses, grid.len() as u64);
            let audit = m.certify_port_admittance(worst.0)?;
            assert!(audit.relative <= TOL && worst.1 <= audit.relative);
            check_bracket(&m.eval_schur(worst.0)?, exact.h_red(worst.0)?, &audit)?;
            eprintln!("{preset} exact PassiveSchur samples={} max_relative_frobenius={:.6e} at k={:e} point_bound={:.6e}",
                grid.len(),worst.1,worst.0,audit.relative);
            drop(exact);

            let start = Instant::now();
            for i in 0..RUNS {
                black_box(m.eval_schur(black_box(grid[i % grid.len()]))?);
            }
            let schur = start.elapsed().as_secs_f64() / RUNS as f64;
            let endpoints = [vec![0.; p], (0..p).map(|i| i as f64 / p as f64).collect()];
            let start = Instant::now();
            for i in 0..RUNS {
                let k = grid[i % grid.len()];
                let old = &endpoints[i % 2];
                black_box(m.history_rhs(k, old)?);
                let step = m.step_modal_state(k, &endpoints[(i + 1) % 2], old)?;
                black_box(step);
            }
            let history = start.elapsed().as_secs_f64() / RUNS as f64;
            // Scenario only. The supplied profile measures 852 distinct
            // builds on medium. No large step count or non-Schur time
            // was supplied, so reuse BOTH medium assumptions explicitly.
            let projected = (73.74 - 70.73) + build + 852. * (schur + history);
            eprintln!("{preset} mean over {RUNS}: Schur={:.3}us history_rhs_and_update={:.3}us pair={:.3}us projected_852_pairs_plus_3.01s={projected:.4}s",schur*1e6,history*1e6,(schur+history)*1e6);

            // Repeat from DC outside the timing window. Compare every
            // scalar directly, including the sign of a floating-point zero.
            let trajectory = |mut model: BlockLanczosModalRc<'_>| -> Result<Vec<u64>> {
                model.state.fill(0.);
                model.state_error = None;
                model.energy = 0.;
                let mut values = model.modes.lambda.clone();
                values.extend([
                    model.relative,
                    model.interior.alpha,
                    model.ac.relative,
                    model.ac.cw,
                ]);
                values.extend(model.endpoint_cw);
                for (i, &k) in grid.iter().enumerate() {
                    let old = &endpoints[i % 2];
                    values.extend(model.eval_schur(k)?.into_iter().flatten());
                    values.extend(model.history_rhs(k, old)?);
                    values.push(model.step_modal_state(k, &endpoints[(i + 1) % 2], old)?);
                    values.extend(&model.state);
                    values.push(model.history_energy_bound());
                }
                Ok(values.into_iter().map(f64::to_bits).collect())
            };
            let reference = trajectory(m)?;
            for workers in [1, 4, 8] {
                let candidate =
                    BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, band(), TOL, blocks, workers)?;
                assert!(
                    trajectory(candidate)? == reference,
                    "{preset} {workers}T diverged"
                );
                eprintln!(
                    "{preset} {workers}T == {WORKERS}T at 0 ULP ({} values)",
                    reference.len()
                );
            }
        }
        Ok(())
    }

    // The safe reader uses built-in MOS1. Keep all 64 transistors, their
    // geometry, the taps, clock, ramp and every generated R/C/CC card.
    fn pex_cmos(preset: &str) -> Result<Circuit> {
        let deck = generated_deck(preset);
        let mut cards = String::from(
            ".model nch_pex nmos level=1 vto=0.42 kp=485u lambda=0.05 cgso=2e-10 cgdo=2e-10\n\
             .model pch_pex pmos level=1 vto=-0.44 kp=162u lambda=0.05 cgso=2e-10 cgdo=2e-10\n",
        );
        for line in deck.lines() {
            if line.starts_with(['R', 'C', 'V', 'M']) || line.starts_with(".option ") {
                cards.push_str(line);
                cards.push('\n');
            }
        }
        crate::parse_netlist(&cards)
    }

    #[derive(Default)]
    struct Trace {
        samples: Vec<[f64; 2]>,
        edges: [Vec<f64>; 2],
        bits: Vec<u64>,
    }

    impl Trace {
        fn compare(&self, reference: &Self) {
            assert_eq!(self.samples.len(), reference.samples.len());
            for (j, label) in ["clk_src", "out_0"].iter().enumerate() {
                let samples = self.samples.iter().zip(&reference.samples);
                let mse = samples.map(|(x, y)| (x[j] - y[j]).powi(2)).sum::<f64>()
                    / self.samples.len() as f64;
                let rmse = 1e3 * mse.sqrt();
                assert_eq!(self.edges[j].len(), reference.edges[j].len());
                assert_eq!(self.edges[j].len(), j + 1);
                let ps = self.edges[j]
                    .iter()
                    .zip(&reference.edges[j])
                    .map(|(x, y)| (x - y).abs() * 1e12)
                    .fold(0., f64::max);
                eprintln!("v({label}) 1ps RMSE={rmse:.6e}mV max 0.9V edge delta={ps:.6e}ps");
                assert!(rmse < 0.05 && ps < 0.1);
            }
        }
    }

    fn pex_run(preset: &str, stop: f64, workers: usize, modal: bool) -> Result<Trace> {
        let start = Instant::now();
        let mut c = pex_cmos(preset)?;
        if modal {
            // f_knee = 0.5 / 100 ps. Cover the half steps and source corners.
            c = c.with_block_lanczos_rc(1e9..=7e11, 5e9, 12, 1e-6);
        }
        let nodes = ["clk_src", "out_0"].map(|s| c.node(s).unwrap());
        // All supplies start at zero. Verify this operating point explicitly
        // on both paths and charge its construction to each wall time. No
        // prewarmed transient factors, projections or accepted steps.
        c.set_osdi_workers(workers);
        let bias = crate::DcopCache::new();
        let terms = crate::circuit::DcTerms {
            cold_init: true,
            waveform_bias: true,
            ..crate::circuit::DcTerms::CLEAN
        };
        bias.get_or_solve(&c, 0., terms, &crate::linear::Backend::Auto, || {
            let zero = c.initial();
            assert!(zero.iter().all(|&x| x == 0.));
            assert!(c.flow(0., &zero)?.iter().all(|&x| x == 0.));
            assert!(c.dc_balanced(0., &zero, terms)?);
            Ok(zero)
        })?;
        bias.attach(&mut c);
        // Same requested grid on both paths, ten points per input ramp.
        // Simulator still handles breakpoints, restarts and Gear history.
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::Gear2,
                reduced_newton: true,
                osdi_workers: workers,
                max_step: 1e-11,
                initial_step: 1e-11,
                rtol: 1e-4,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        assert_eq!(bias.hits(), 1);
        let mut trace = Trace::default();
        trace
            .bits
            .reserve(3 * sim.x.len() * (stop / 1e-11 + 10.) as usize);
        let tran = Instant::now();
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            trace
                .bits
                .extend([step.start, step.middle, step.end].map(f64::to_bits));
            trace.bits.extend(
                step.stage
                    .iter()
                    .chain(step.last.iter())
                    .chain(sim.accepted_charge())
                    .map(|x| x.to_bits()),
            );
            while trace.samples.len() as f64 * 1e-12 <= step.end {
                let u = (trace.samples.len() as f64 * 1e-12 - step.start) / (step.end - step.start);
                trace.samples.push(nodes.map(|n| step.node_at(n, u)));
            }
            for (edges, n) in trace.edges.iter_mut().zip(nodes) {
                let mut p = step.polynomial(n);
                p.c -= 0.9;
                for u in p.roots() {
                    if u > 0. {
                        edges.push(step.time_at(u));
                    }
                }
            }
        }
        trace.bits.push(sim.trajectory_hash);
        let elapsed = tran.elapsed();
        let wall = start.elapsed();
        let w = sim.circuit.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        let a = plan.assembler.as_ref().unwrap();
        let misses = a.stats().cache_misses;
        assert_eq!(
            plan.interior.len(),
            if preset == "medium" { 13856 } else { 35312 }
        );
        assert_eq!(w.timing.condense_fallbacks, 0);
        assert!(plan.dropped_caps.is_empty());
        eprintln!("{preset} modal={modal} {workers}T wall={wall:.6?} TRAN={elapsed:.6?} steps={} rejected={} exact_factors={misses} hash={:016x}",sim.stats.accepted,sim.stats.rejected,sim.trajectory_hash);
        if modal {
            let b = a.lanczos.as_ref().expect("unprojected PEX");
            assert_eq!(b.ports.len(), 67);
            assert!(b.audits >= sim.stats.accepted && b.worst_energy <= b.tolerance);
            assert_eq!(misses, 0);
            eprintln!(
                "rank={} alpha_CW={:.5e} audits={} max relative energy={:.5e} refinements={}",
                b.z.len(),
                b.alpha,
                b.audits,
                b.worst_energy,
                b.refinements
            );
        } else {
            assert!(misses > 0 && a.lanczos.is_none());
            trace.bits = Vec::new();
        }
        Ok(trace)
    }

    #[test]
    #[ignore = "release PEX transient, requires /tmp/gen_pex_bench.py"]
    fn pex_transient_release() -> Result<()> {
        for (preset, stop) in [("medium", 2e-9), ("large", 1.8e-9)] {
            let exact = pex_run(preset, stop, 20, false)?;
            let baseline = pex_run(preset, stop, 20, true)?;
            baseline.compare(&exact);
            for workers in [1, 4, 8] {
                let tr = pex_run(preset, stop, workers, true)?;
                assert_eq!(baseline.bits.len(), tr.bits.len());
                if let Some(i) = baseline.bits.iter().zip(&tr.bits).position(|(a, b)| a != b) {
                    panic!("{preset} {workers}T differs from 20T at word {i}");
                }
            }
            eprintln!(
                "{preset} 1/4/8/20T matched all {} words",
                baseline.bits.len()
            );
        }
        Ok(())
    }
}
