#[path = "../support/libm.rs"]
mod libm;
#[allow(dead_code)]
#[path = "../support/mock_mos.rs"]
mod mock_mos;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
use zams_solve::*;

#[test]
fn t2_interleaved_shared_rail() -> Result<()> {
    let libs = [
        mock_mos::compile_mock("resistor"),
        mock_mos::compile_mock("quadratic"),
    ];
    // Full flow, charge and both Jacobians before device grouping. The first
    // case is uncolored. The others cover 16/32/64-device reductions.
    for (count, expected) in [
        (23, 0x0649_47db_4e3f_a4d7),
        (113, 0x500b_4183_7cc2_b919),
        (257, 0xea0c_cdb6_7998_3c7b),
        (1281, 0xb218_3f7a_8ea4_d618),
    ] {
        let mut cards = String::from(
            "rail\n.model big resistor R=1e-20\n.model small resistor R=1\n.model cap quadratic\n",
        );
        // Preserve the rail/lo/hi matrix oracle and seven-card cycle
        // using canonical node names and fixed-width instance indices.
        for i in 0..count {
            let device = match i % 7 {
                0 => "a_rail b_lo big",
                3 => "a_rail c_hi big",
                1 | 5 => "a_rail b_lo cap",
                _ => "a_rail b_lo small",
            };
            cards.push_str(&format!("N{i:04} {device}\n"));
        }
        let mut deck = parse_spice_str(&(cards + ".end"), None)?;
        deck.libraries.extend(libs.clone());
        // SAFETY: both models are compiled from the in-tree C fixtures.
        let c = unsafe { deck.build_circuit()? };
        let mut x = c.initial();
        x[c.node("c_hi").unwrap().0] = 1.;
        x[c.node("b_lo").unwrap().0] = -1.;
        for workers in [1, 2, 4, 8, 20] {
            c.set_osdi_workers(workers);
            let mut digest = 0xcbf29ce484222325_u64;
            let mut add = |v: f64| digest = (digest ^ v.to_bits()).wrapping_mul(0x100000001b3);
            for rail in [0., 0.125, -0.5] {
                x[c.node("a_rail").unwrap().0] = rail;
                for v in c.flow(0., &x)?.into_iter().chain(c.charges(&x)?) {
                    add(v);
                }
                let (g, q) = c.transient_jacobians(0., &x)?;
                for m in [g, q] {
                    for i in 0..m.dim() {
                        for &(_, v) in m.row(i) {
                            add(v);
                        }
                    }
                }
            }
            assert_eq!(digest, expected, "{count} devices, {workers}T");
        }
    }
    // Keep this below the coloring threshold. Transient Newton with
    // limiting scatters Jf + k*Jq directly into the shared rail.
    let mut cards = String::from(
        "direct rail\n.model r resistor R=1k\n.model cap quadratic\nVin in 0 pwl(0 0.1 1u 0.2 2u 0.1)\n.tran 100n 2u\n",
    );
    for i in 0..10 {
        cards.push_str(&format!("Nr{i} in rail r\nNc{i} rail 0 cap\n"));
    }
    let mut deck = parse_spice_str(&(cards + ".end"), None)?;
    deck.libraries.extend(libs);
    for workers in [1, 2, 4, 8, 20] {
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        config.method = Method::Gear2;
        // SAFETY: both models are compiled from the in-tree C fixtures.
        let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)?;
        sim.advance(2e-6)?;
        assert_eq!(
            sim.trajectory_digest(),
            Some(0x2645_4851_f208_3f93),
            "{workers}T"
        );
    }
    Ok(())
}

#[test]
fn t1_mos1_width_and_symbols() {
    let inputs = [
        [0.2, 0.3, 0., 0.],
        [0.1, 1.3, 0., -0.1],
        [1., 1., 0., 0.01],
        [0., 1., 0.5, -0.2],
        [0., -0., 0., -0.],
        [-0., 1., 0., 0.],
        [f64::NAN, 0.5, 0., 0.],
        [0.2, f64::NAN, 0., 0.],
        [f64::from_bits(1), 0.7, -0., -f64::from_bits(1)],
        [0.1, -1., 1., 1.],
        [0.1, 0.45, 0., 0.],
        [0.1, 0.9, 0., 0.6],
        [f64::INFINITY, 1., 0., 0.],
        [f64::NEG_INFINITY, 1., f64::INFINITY, 0.],
        [f64::MAX, f64::MAX, -f64::MAX, 1.],
        [-1e270, 1e290, 1e200, f64::from_bits(0xfff8_0000_0000_1234)],
    ];
    let bits = |s: &LocalStamp| {
        s.f.iter()
            .chain(&s.q)
            .chain(&s.jf)
            .chain(&s.jq)
            .chain(&s.dq_dt)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    for tran in [false, true] {
        for tail in 0..=3 {
            let mut out = vec![LocalStamp::default(); inputs.len() + tail];
            let models: Vec<_> = (0..out.len())
                .map(|i| {
                    let mut m = Mos1::new(
                        if i % 5 == 4 {
                            MosType::Pmos
                        } else {
                            MosType::Nmos
                        },
                        Node(0),
                        Node(1),
                        Node(2),
                        Node(3),
                    );
                    m.gamma = if i % 3 == 0 { 0. } else { 0.3 };
                    m.xqc = 0.8;
                    m.w *= 1. + i as f64;
                    m
                })
                .collect();
            let mut lanes: Vec<_> = models
                .iter()
                .zip(&mut out)
                .enumerate()
                .map(|(i, (m, o))| (m, inputs[i % inputs.len()], o))
                .collect();
            Mos1::evaluate_batch(&mut lanes, tran);
            for (m, x, actual) in lanes {
                let mut scalar = LocalStamp::default();
                m.evaluate(
                    &EvalPoint {
                        x: &x,
                        time: 0.,
                        init_lim: false,
                        enable_lim: false,
                        tran,
                    },
                    &mut scalar,
                );
                assert_eq!(bits(actual), bits(&scalar), "{x:?}");
                for word in bits(actual) {
                    if f64::from_bits(word).is_nan() {
                        assert_eq!(word, f64::NAN.to_bits(), "{x:?}");
                    }
                }
            }
        }
    }
    #[cfg(target_os = "linux")]
    {
        let symbols = std::process::Command::new("nm")
            .arg("--defined-only")
            .arg(std::env::current_exe().unwrap())
            .output()
            .unwrap();
        assert!(symbols.status.success());
        assert!(!String::from_utf8_lossy(&symbols.stdout)
            .lines()
            .any(|l| matches!(
                l.split_whitespace().last(),
                Some("exp" | "log" | "expm1" | "log1p" | "pow")
            )));
    }
}

fn edge_deck() -> Result<SpiceDeck> {
    let mut deck = parse_spice_str(
        "high impedance sample
.model n offmos
N1 top clk 0 0 n
C1 top 0 20f
Vclk clk 0 pwl(0 0 10n 0.0004 10.1n 0.3 14n 0.3)
.tran 0.5n 14n 0 0.5n
.end",
        None,
    )?;
    deck.libraries.push(mock_mos::compile_mock("offmos"));
    Ok(deck)
}

fn edge_sim(deck: &SpiceDeck, method: Method, rtol: f64, on: bool) -> Result<Simulator> {
    let mut config = deck.transient_config()?;
    config.method = method;
    config.rtol = rtol;
    config.tral = on.then(TralConfig::default);
    // SAFETY: only the in-tree offmos fixture is loaded.
    let mut builder = unsafe { deck.circuit_builder()? };
    builder.set_newton_tolerances(rtol, 1e-12, 1e-6)?;
    Simulator::new(builder.build()?, config, vec![], true)
}

#[test]
fn t3_clock_edge() -> Result<()> {
    let deck = edge_deck()?;
    for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
        for tol in [1e-4, 3e-6, 1e-6] {
            let run = |on| -> Result<Vec<f64>> {
                let mut sim = edge_sim(&deck, method, tol, on)?;
                let top = sim.circuit.node("top").unwrap();
                let mut samples = Vec::new();
                let mut landed = false;
                while sim.time < 14e-9 {
                    let step = sim.step(14e-9)?.0;
                    if step.end == 10e-9 {
                        landed = true;
                        let exact = sim.circuit.charges_at(sim.time, &sim.x)?;
                        assert_eq!(
                            sim.accepted_charge()[top.0].to_bits(),
                            exact[top.0].to_bits()
                        );
                    }
                    while (samples.len() + 1) as f64 * 1e-11 <= step.end {
                        let t = (samples.len() + 1) as f64 * 1e-11;
                        samples.push(step.node_at(top, (t - step.start) / (step.end - step.start)));
                    }
                    assert!(sim.stats.accepted < 200 && sim.stats.rejected < 20);
                }
                assert!(landed, "missed clock corner");
                if on {
                    assert!(sim.tral_arena_stats()[0].latent_hits > 0);
                }
                Ok(samples)
            };
            let off = run(false)?;
            let on = run(true)?;
            assert_eq!(off.len(), on.len());
            assert!(off.len() >= 1399 && off.iter().chain(&on).all(|v| v.is_finite()));
            let peak = off
                .iter()
                .zip(on)
                .map(|(a, b)| (a - b).abs())
                .fold(0., f64::max);
            // Bound the error to reltol times 1% of the 300 mV swing.
            assert!(peak <= 0.003 * tol, "{method:?} {tol} {peak:e}");
        }
    }
    Ok(())
}

#[test]
fn t3_gear_high_z_plates() -> Result<()> {
    // Both high-Z plates see a clocked gate, a slowly moving gate
    // inside the latency radius, and a bank of bottom-plate capacitors.
    let mut cards = String::from(
        "coupled sample plates
.model n offmos
N1 topp clk 0 0 n
N2 topp p 0 0 n
N3 topn clk 0 0 n
N4 topn nslow 0 0 n
Cp topp 0 20f
Cn topn 0 22f
Cx topp topn 5f
Vclk clk 0 pwl(0 0 2n 0 3n 0.00004 3.1n 0.3 5n 0.3)
Vp p 0 pwl(0 0 5n 0.0004)
Vn nslow 0 pwl(0 0 5n -0.0004)
.tran 0.1n 5n 0 0.1n
",
    );
    for i in 0..17 {
        cards.push_str(&format!(
            "Vb{i} b{i} 0 0.9\nCbp{i} topp b{i} 1f\nCbn{i} topn b{i} 1f\n"
        ));
    }
    let mut deck = parse_spice_str(&(cards + ".end"), None)?;
    deck.libraries.push(mock_mos::compile_mock("offmos"));
    // At zero device bias these sixteen sub-ulp terms must survive the
    // large first contribution, before scaling the charge by 1/h.
    let sim = edge_sim(&deck, Method::Gear2, 1e-6, true)?;
    let c = &sim.circuit;
    let mut x = vec![0.; sim.x.len()];
    for i in 0..17 {
        x[c.node(&format!("b{i}")).unwrap().0] = if i == 0 { 1. } else { f64::EPSILON / 4. };
    }
    let q = c.charges_at(0., &x)?;
    for name in ["topp", "topn"] {
        assert_eq!(
            q[c.node(name).unwrap().0],
            -1e-15 * (1. + 4. * f64::EPSILON)
        );
    }
    for tol in [1e-6, 1.2e-6, 1.5e-6, 2e-6, 3e-6, 1e-4] {
        let run = |on| -> Result<Vec<f64>> {
            let mut sim = edge_sim(&deck, Method::Gear2, tol, on)?;
            let plates = ["topp", "topn"].map(|name| sim.circuit.node(name).unwrap());
            let mut samples = Vec::new();
            let mut next = 1;
            let mut checked = 0;
            while sim.time < 5e-9 {
                let step = sim.step(5e-9)?.0;
                if [2e-9, 3. * 1e-9, 3.1 * 1e-9]
                    .iter()
                    .any(|&t| step.start == t || step.end == t)
                {
                    let exact = sim.circuit.charges_at(step.end, &sim.x)?;
                    for plate in plates {
                        assert_eq!(
                            sim.accepted_charge()[plate.0].to_bits(),
                            exact[plate.0].to_bits(),
                            "{tol} {} {on}",
                            step.end
                        );
                    }
                    checked += 1;
                }
                while next <= 500 && next as f64 * 1e-11 <= step.end {
                    let t = next as f64 * 1e-11;
                    for plate in plates {
                        samples
                            .push(step.node_at(plate, (t - step.start) / (step.end - step.start)));
                    }
                    next += 1;
                }
                assert!(sim.stats.accepted < 500 && sim.stats.rejected < 30);
            }
            assert!(samples.iter().all(|v| v.is_finite()));
            assert_eq!(checked, 6);
            assert_eq!(samples.len(), 1000);
            if on {
                assert!(sim.tral_stats().latent_hits > 0);
            }
            Ok(samples)
        };
        let off = run(false)?;
        let on = run(true)?;
        let peak = off
            .iter()
            .zip(on)
            .map(|(a, b)| (a - b).abs())
            .fold(0., f64::max);
        assert!(peak <= 0.003 * tol, "{tol} {peak:e}");
    }
    Ok(())
}

#[test]
fn t4_corner_rollback_restart_and_fork() -> Result<()> {
    let deck = edge_deck()?;
    for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
        for tol in [1e-4, 3e-6, 1e-6] {
            check_corner_replay(&deck, method, tol)?;
        }
    }
    Ok(())
}

fn check_corner_replay(deck: &SpiceDeck, method: Method, tol: f64) -> Result<()> {
    let start = || edge_sim(deck, method, tol, true);
    let mut sim = start()?;
    // Approach the edge without making it the caller's stop. Save the
    // last pre-edge state, with dormant stamps in the accepted image.
    let stop = 14e-9;
    let edge = 10e-9;
    let before = loop {
        let cp = sim.checkpoint(b"hold")?;
        if sim.step(stop)?.0.end == edge {
            break cp;
        }
        assert!(sim.time < edge);
    };
    assert!(sim.tral_stats().latent_hits > 0);
    sim.advance(stop)?;
    let reference = sim.trajectory_digest().unwrap();
    let mut branch = sim.worker_clone(&before)?;
    // Export through a fresh worker to compare the entire image without
    // including work counters from speculative native evaluations.
    let image = |s: &Simulator| -> Result<Vec<u8>> {
        let mut bytes = Vec::new();
        s.worker_clone(&s.checkpoint(b"hold")?)?
            .save_analog(&mut bytes)?;
        Ok(bytes)
    };
    let accepted = image(&branch)?;
    let config = branch.config.clone();
    let stats = branch.stats.clone();
    // Make the proposed landing the smallest legal step and force LTE
    // failure. A failed trial must never install its exact wake candidates.
    branch.config.min_step = edge - branch.time;
    branch.config.rtol = 1e-18;
    branch.config.atol = 1e-30;
    branch.config.chgtol = Some(1e-40);
    let err = branch.step(stop).unwrap_err();
    assert!(err.to_string().contains("LTE"), "{err}");
    assert_eq!(branch.time, before.time());
    branch.config = config;
    branch.stats = stats;
    let mut rejected = Vec::new();
    branch.save_analog(&mut rejected)?;
    assert_eq!(
        accepted,
        image(&branch)?,
        "accepted image including packed anchors changed"
    );
    let mut disk = start()?;
    disk.restart_analog(&rejected[..])?;
    let mut fork = branch.worker_clone(&branch.checkpoint(b"retry")?)?;
    for run in [&mut branch, &mut fork, &mut disk] {
        run.advance(stop)?;
        assert_eq!(run.trajectory_digest(), Some(reference));
    }
    Ok(())
}

#[path = "../support/dc_cells.rs"]
mod dc_cells;
use linear::Backend;

// SRAM hold, with an idealized steep but smooth inverter transfer curve.
// Equal access devices and a symmetric DC path keep ordinary cold starts
// on the switching boundary. The two storage nodes share one feedback SCC.
struct Inverter([Node; 2]);
impl DeviceEval for Inverter {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let y = (1e12 * (p.x[1] - 0.51)).tanh();
        s.f[0] = 1e-3 * (p.x[0] - 0.5 + 0.5 * y);
        s.jf[0] = 1e-3;
        s.jf[1] = 0.5e9 * (1. - y * y);
        EvalFlags::default()
    }
}
fn cell(cap: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [q, wl, qb] = ["q", "wl", "qb"].map(|s| b.node(s));
    b.voltage(wl, GROUND, Source::Dc(0.));
    for (x, y, c) in [(q, qb, 1e-14), (qb, q, cap)] {
        b.device(Box::new(Inverter([x, y])));
        b.capacitor(x, GROUND, c);
        b.mos1(Mos1::new(MosType::Nmos, x, wl, GROUND, GROUND));
    }
    b.build()
}

#[test]
fn t5_portfolio_and_latch() -> Result<()> {
    // Exact v0.18.0 fingerprints across 200 cold operating points.
    // Only the bandgap digest differs between glibc 2.34 and 2.39.
    let bandgap = if libm::legacy_hypot() {
        0x8306_85ef_b1c9_a7ca
    } else {
        0x3272_d388_895e_87fd
    };
    for (family, golden) in [
        bandgap,
        0xe696_9653_73ec_b5ba,
        0x734b_f981_0581_830c,
        0x0075_e1ef_442c_8589,
    ]
    .into_iter()
    .enumerate()
    {
        let mut digest = 0u64;
        for corner in 0..50 {
            let build = || {
                if family == 0 {
                    dc_cells::bandgap(corner)
                } else {
                    dc_cells::transistor_cell(family, corner, None)
                }
            };
            let solve = |ptc, scc| -> Result<_> {
                let mut c = build()?;
                c.set_implicit_ptc(ptc);
                c.set_latch_scc(scc);
                let x = c.dc(0., &Backend::Auto)?;
                let stats = c.dc_stats();
                Ok((
                    x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                    stats.stage,
                    stats.portfolio_index,
                ))
            };
            let base = solve(false, false)?;
            assert_eq!(base, solve(true, true)?, "family {family} corner {corner}");
            for word in base
                .0
                .into_iter()
                .chain([base.1 as u64, base.2.unwrap_or(99) as u64])
            {
                digest = (digest ^ word).wrapping_mul(0x100000001b3);
            }
        }
        if cfg!(all(
            target_os = "linux",
            target_arch = "x86_64",
            target_env = "gnu"
        )) {
            assert_eq!(digest, golden, "family {family}");
        }
    }
    use incremental_cache::{PrefixCacheKey, PrefixInputs};
    let mut prefixes = std::collections::HashSet::new();
    let mut cache = DcopCache::new();
    let mut c = dc_cells::bandgap(0)?;
    for (ptc, scc) in [(false, false), (true, false), (true, true), (false, true)] {
        c.set_implicit_ptc(ptc);
        c.set_latch_scc(scc);
        let sim = Simulator::new(c.clone(), Config::default(), vec![], true)?;
        assert!(prefixes.insert(PrefixCacheKey::compute(&sim, 0., &PrefixInputs::default())?));
        for _ in 0..2 {
            cache.dc(&c, 0., &Backend::Auto)?;
        }
    }
    assert_eq!((cache.hits(), cache.misses()), (4, 4));

    for (ptc, scc, cap, stage) in [
        (false, true, 1e-14, 8),
        (true, true, 1e-14, 8),
        // A 0.1% storage mismatch breaks symmetry in implicit pseudo-time.
        // A larger mismatch lets the existing Rosenbrock lane win first.
        (true, false, 1.001e-14, 7),
    ] {
        let mut c = cell(cap)?;
        let failure = c.dc(0., &Backend::Auto).unwrap_err();
        assert!(failure.to_string().contains("portfolio exhausted"));
        assert!(c.dc_stats().candidates.iter().all(|l| l.attempts > 0));
        c.set_implicit_ptc(ptc);
        c.set_latch_scc(scc);
        let x = c.dc(0., &Backend::Auto)?;
        assert_eq!(c.dc_stats().stage, stage);
        assert!(c.dc_stats().portfolio_index.is_none());
        let [q, qb] = ["q", "qb"].map(|n| c.node(n).unwrap().0);
        assert!((x[q] - x[qb]).abs() > 0.99, "{x:?}");
        assert!(c.dc_residual(0., &x)?.iter().all(|r| r.abs() < 1e-12));
        let j = c.jacobians(0., &x)?.0;
        assert!(j.get(q, q) > 0. && j.get(qb, qb) > 0.);
        assert!(j.get(q, q) * j.get(qb, qb) > j.get(q, qb) * j.get(qb, q));
    }
    Ok(())
}
