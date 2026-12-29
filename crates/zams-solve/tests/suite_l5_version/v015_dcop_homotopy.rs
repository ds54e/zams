use zams_solve::{
    linear::{Backend, Matrix},
    parse_netlist, Circuit, CircuitBuilder, Config, DcopCache, DeviceEval, EvalFlags, EvalPoint,
    LocalStamp, Node, Result, Simulator, Source, Switch, GROUND,
};

struct ActiveLoad([Node; 2]);

impl DeviceEval for ActiveLoad {
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        Some(u64::from_le_bytes(*b"load-v01"))
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
        let [x, rail] = [p.x[0], p.x[1]];
        let overdrive = (rail * (1. - 8. * rail) - x).max(0.);
        stamp.f[0] = 1e-6 * rail * overdrive * overdrive;
        stamp.jf[0] = -2e-6 * rail * overdrive;
        stamp.jf[1] = 1e-6 * overdrive * (overdrive + 2. * rail * (1. - 16. * rail));
        EvalFlags::default()
    }
}

fn active_load() -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let rail = b.node("rail");
    b.voltage(rail, GROUND, Source::Dc(1.));
    b.current(GROUND, x, Source::Dc(1e-6));
    b.device(Box::new(ActiveLoad([x, rail])));
    b.build()
}

fn bits(x: &[f64]) -> Vec<u64> {
    x.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn circuit_nested_recovery() -> Result<()> {
    // The active load is off at zero rail (singular tangent) and at
    // full rail from a cold seed. A small positive rail turns it on.
    // Its conducting solution is x = rail * (1 - 8 * rail) - 1.
    let mut reference = None;
    for workers in [1, 4] {
        let c = active_load()?;
        c.set_osdi_workers(workers);
        let mut cache = DcopCache::new();
        let x = cache.dc(&c, 0., &Backend::Auto)?;
        let stats = c.dc_stats();
        assert_eq!(stats.stage, 6);
        assert!(stats.portfolio_index.is_none());
        assert!(stats.candidates.iter().all(|lane| lane.attempts > 0));
        assert!(stats.steps.cutbacks > 0);
        assert!(stats.steps.sources > 1 && stats.steps.gmin > 0);
        assert_eq!(x[1], 1.);
        assert!((x[0] + 8.).abs() < 1e-10, "{x:?}");
        assert!(c.dc_residual(0., &x)?.iter().all(|v| v.abs() < 1e-14));
        assert_eq!(bits(&cache.dc(&c, 0., &Backend::Auto)?), bits(&x));
        assert_eq!(cache.hits(), 1);
        for settle in [false, true] {
            let mut standard = active_load()?;
            standard.set_osdi_workers(workers);
            let actual = if settle {
                standard.operating_point(None, None, &Backend::Auto)?
            } else {
                standard.dc(0., &Backend::Auto)?
            };
            assert_eq!(bits(&actual), bits(&x));
            assert_eq!(standard.dc_stats().stage, 6);
            assert_eq!(standard.dc_stats().steps, stats.steps);
        }
        let result = (bits(&x), stats.steps);
        assert_eq!(reference.get_or_insert_with(|| result.clone()), &result);
    }
    Ok(())
}

fn matrix_bits(m: &Matrix) -> Vec<Vec<(usize, u64)>> {
    (0..m.dim())
        .map(|i| m.row(i).iter().map(|(j, v)| (*j, v.to_bits())).collect())
        .collect()
}

const DIODE: &str = "V1 in 0 1.2\nR1 in out 1k\nD1 out 0 dm\n.model dm d(is=1e-14)\nC1 out 0 1p";

#[test]
fn circuit_shared_bias_matches_cold_op_small_signal_and_transient() -> Result<()> {
    let mut reference = None;
    for workers in [1, 4] {
        let mut cache = DcopCache::new();
        let build = || -> Result<Circuit> {
            let c = parse_netlist(DIODE)?;
            c.set_osdi_workers(workers);
            Ok(c)
        };
        let backend = Backend::Sparse;
        let mut c = build()?;
        let expected = build()?.dc(0., &backend)?;
        assert_eq!(
            reference.get_or_insert_with(|| bits(&expected)),
            &bits(&expected)
        );
        let mut op = cache.operating_point(&mut c, None, &backend)?;
        assert_eq!(bits(&op), bits(&expected));
        assert_eq!(c.dc_stats().stage, 0);
        assert!(c
            .dc_stats()
            .candidates
            .iter()
            .all(|lane| lane.attempts == 0));
        let calls = c.sparse_calls();
        op.fill(f64::NAN);
        assert_eq!(bits(&cache.dc(&c, 0., &backend)?), bits(&expected));
        let (g, q) = cache.ac_jacobians(&c, &backend)?;
        let cold = build()?;
        let (cold_g, cold_q) = cold.ac_jacobians(0., &cold.dc(0., &backend)?)?;
        assert_eq!(matrix_bits(&g), matrix_bits(&cold_g));
        assert_eq!(matrix_bits(&q), matrix_bits(&cold_q));
        let noise = |c: &Circuit, x: &[f64]| {
            Ok(c.diode_white_noise(0, x)
                .map(|(p, n, power)| (p, n, power.to_bits()))
                .collect::<Vec<_>>())
        };
        let cached_noise = cache.with_bias(&c, &backend, noise)?;
        assert!(!cached_noise.is_empty());
        assert_eq!(cached_noise, noise(&cold, &expected)?);
        let config = Config {
            backend: backend.clone(),
            osdi_workers: workers,
            ..Default::default()
        };
        let cold_tran = Simulator::new(build()?, config, vec![], true)?;
        assert_eq!(
            bits(&cache.initial_dc(&mut c, &backend)?),
            bits(&cold_tran.x)
        );
        assert_eq!((cache.hits(), cache.misses()), (4, 1));
        assert_eq!(calls, c.sparse_calls());
    }
    Ok(())
}

#[test]
fn circuit_invalidate_parameters_temperature_topology_and_solver_controls() -> Result<()> {
    for workers in [1, 4] {
        for text in [
            format!("{DIODE}\n.temp 85"),
            DIODE.replace("1k", "2k"),
            DIODE.replace("1.2", "0.9"),
            DIODE.replace("1e-14", "4e-14"),
            format!("{DIODE}\n.options gmin=1e-9"),
            format!("{DIODE}\n.options abstol=1e-14"),
            format!("{DIODE}\nR2 out 0 3k"),
        ] {
            let mut cache = DcopCache::new();
            let baseline = parse_netlist(DIODE)?;
            baseline.set_osdi_workers(workers);
            cache.dc(&baseline, 0., &Backend::Auto)?;
            let c = parse_netlist(&text)?;
            let cold = parse_netlist(&text)?;
            c.set_osdi_workers(workers);
            cold.set_osdi_workers(workers);
            let expected = bits(&cold.dc(0., &Backend::Auto)?);
            for _ in 0..2 {
                assert_eq!(bits(&cache.dc(&c, 0., &Backend::Auto)?), expected);
            }
            assert_eq!((cache.hits(), cache.misses()), (1, 2));
        }
    }
    Ok(())
}

#[test]
fn switched_nodeset_seeds_only_the_cold_point_1971() -> Result<()> {
    let mut c = parse_netlist(
        "Vdd vdd 0 5
S1 vdd q q 0 sw
Rl q 0 1k
.model sw sw(vt=2.5 vh=0.5 ron=10 roff=1g)
.nodeset v(q)=5",
    )?;
    let q = c.node("q").unwrap().0;
    let backend = Backend::Auto;
    let mut cache = DcopCache::new();
    // Fixed-position DC must leave the switch open. Settling the cached
    // OP must close it, then release the hint to the resistor divider.
    let low = cache.dc(&c, 0., &backend)?[q];
    assert!(low < 1e-5);
    let sweep = c.dc_sweep_values("Vdd", &[5., 0., 5.], &backend)?;
    let mut startup = c.clone();
    let high = cache.operating_point(&mut c, None, &backend)?[q];
    assert!((high - 5. * 1000. / 1010.).abs() < 1e-9);
    assert_eq!(c.switch_state_snapshot(), [true]);
    assert_eq!(cache.initial_dc(&mut startup, &backend)?[q], high);
    assert_eq!(startup.switch_state_snapshot(), [true]);
    assert_eq!(sweep[0].x[q], high);
    assert_eq!(sweep[1].x[q], 0.);
    assert_eq!(sweep[2].x[q], low);
    Ok(())
}

#[test]
fn circuit_named_bias_time_corner_and_switch_changes() -> Result<()> {
    let mut cache = DcopCache::default();
    let mut c = parse_netlist(DIODE)?;
    for v in [0., -0., 0.9, 0.9_f64.next_up()] {
        let bias = Some(("v1", v));
        let expected = parse_netlist(DIODE)?.operating_point(None, bias, &Backend::Auto)?;
        for _ in 0..2 {
            assert_eq!(
                bits(&cache.operating_point(&mut c, bias, &Backend::Auto)?),
                bits(&expected)
            );
        }
    }
    assert_eq!((cache.hits(), cache.misses()), (4, 4));
    let mut b = CircuitBuilder::new();
    let n = b.node("x");
    b.current(GROUND, n, Source::Pwl(vec![(0., 1.), (1., 2.)]));
    b.switch(Switch {
        p: n,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 10.,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut c = b.build()?;
    assert_eq!(cache.dc(&c, 0., &Backend::Auto)?, [10.]);
    assert_eq!(cache.dc(&c, 1., &Backend::Auto)?, [20.]);
    c.switch_mut(0).on = true;
    assert_eq!(cache.dc(&c, 1., &Backend::Auto)?, [2.]);
    c.switch_mut(0).ron = 2.;
    assert_eq!(cache.dc(&c, 1., &Backend::Auto)?, [4.]);
    for corner in ["slow", "slow", "fast"] {
        cache.set_context(corner.as_bytes());
        assert_eq!(cache.dc(&c, 1., &Backend::Auto)?, [4.]);
    }
    assert_eq!((cache.hits(), cache.misses()), (5, 10));
    Ok(())
}

#[test]
fn circuit_clamps_and_opaque_callbacks_do_not_reuse_op() -> Result<()> {
    let mut c = parse_netlist("V1 in 0 1\nR1 in out 1k\nC1 out 0 1p\n.ic v(out)=0.25")?;
    let mut cache = DcopCache::new();
    let out = c.node("out").unwrap().0;
    assert_eq!(cache.dc(&c, 0., &Backend::Auto)?[out], 1.);
    assert_eq!(cache.initial_dc(&mut c, &Backend::Auto)?[out], 0.25);
    let mut b = CircuitBuilder::new();
    let n = b.node("x");
    b.resistor(n, GROUND, 1.);
    b.smooth_current(GROUND, n, |_| (1., 0.));
    let c = b.build()?;
    for _ in 0..2 {
        assert_eq!(cache.dc(&c, 0., &Backend::Auto)?, [1.]);
    }
    assert_eq!((cache.hits(), cache.misses()), (0, 4));
    Ok(())
}

#[test]
fn circuit_sparse_parallel_bias_reuses_without_factorization() -> Result<()> {
    // Independent loads provide enough rows for parallel sparse LU.
    let build = |workers| -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        for i in 0..1024 {
            let input = b.private_node();
            let out = b.private_node();
            b.current(GROUND, input, Source::Dc(1.2e-3 + (i % 7) as f64 * 1e-4));
            b.resistor(input, GROUND, 1e3);
            b.resistor(input, out, 500.);
            b.diode(out, GROUND, 1e-14, 0.026);
        }
        let c = b.build()?;
        c.set_osdi_workers(workers);
        Ok(c)
    };
    let mut cache = DcopCache::new();
    let mut reference = None;
    for workers in [1, 4] {
        let expected = bits(&build(workers)?.dc(0., &Backend::Sparse)?);
        assert_eq!(reference.get_or_insert_with(|| expected.clone()), &expected);
        let c = build(workers)?;
        assert_eq!(bits(&cache.dc(&c, 0., &Backend::Sparse)?), expected);
        let mut worker = c.worker_clone()?;
        assert_eq!(
            bits(&cache.operating_point(&mut worker, None, &Backend::Sparse)?),
            expected
        );
        assert_eq!(worker.sparse_calls(), (0, 0));
    }
    assert_eq!((cache.hits(), cache.misses()), (2, 2));
    Ok(())
}

struct Square([Node; 1]);
impl DeviceEval for Square {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        Some(u64::from_le_bytes(*b"square01"))
    }
    fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
        stamp.f[0] = p.x[0] * p.x[0] - 1.;
        stamp.jf[0] = 2. * p.x[0];
        EvalFlags::default()
    }
}

#[test]
fn circuit_preserve_gmin_winner_and_reject_partial_ramp() -> Result<()> {
    let build = |current| -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        b.device(Box::new(Square([x])));
        b.current(x, GROUND, Source::Dc(current));
        b.build()
    };
    for workers in [1, 4] {
        let c = build(0.)?;
        c.set_osdi_workers(workers);
        let cold = build(0.)?;
        cold.set_osdi_workers(workers);
        let expected = cold.dc(0., &Backend::Auto)?;
        let x = c.dc_with_homotopy(0., &Backend::Auto)?;
        assert_eq!(bits(&x), bits(&expected));
        assert_eq!(c.dc_stats().portfolio_index, Some(0));
        assert_eq!(c.dc_stats().stage, 1);
        assert_eq!(c.dc_stats().iterations, cold.dc_stats().iterations);
        // x^2 = 1 - 2 alpha has real roots only up to half strength.
        let impossible = build(2.)?;
        impossible.set_osdi_workers(workers);
        let mut cache = DcopCache::new();
        for _ in 0..2 {
            let err = cache.dc(&impossible, 0., &Backend::Auto).unwrap_err();
            assert!(err.to_string().contains("DC portfolio exhausted"), "{err}");
            assert!(impossible.dc_stats().portfolio_index.is_none());
        }
        assert_eq!((cache.hits(), cache.misses()), (0, 2));
    }
    Ok(())
}

#[test]
fn circuit_waveform_start_and_live_driver_invalidate_cached_sources() -> Result<()> {
    use zams_solve::{api::Coupling, Logic, SsL2e};

    let mut cache = DcopCache::new();
    let text = "V1 rail 0 DC 2 PWL(0 1 1n 1)\nR1 rail 0 1k";
    let mut c = parse_netlist(text)?;
    let rail = c.node("rail").unwrap();
    assert_eq!(cache.dc(&c, 0., &Backend::Auto)?[rail.0], 2.);
    let initial = cache.initial_dc(&mut c, &Backend::Auto)?;
    assert_eq!(initial[rail.0], 1.);
    let cold = Simulator::new(parse_netlist(text)?, Config::default(), vec![], true)?;
    assert_eq!(bits(&initial), bits(&cold.x));
    assert_eq!((cache.hits(), cache.misses()), (0, 2));

    let mut b = CircuitBuilder::new();
    let rail = b.node("supply");
    let pad = b.node("pad");
    b.voltage(rail, GROUND, Source::Dc(1.));
    b.resistor(pad, GROUND, 50.);
    let driver = b.l2e(SsL2e::new(rail, pad, GROUND, 50., Coupling::Lumped));
    let mut c = b.build()?;
    for (logic, expected) in [(Logic::High, 0.5), (Logic::Low, 0.)] {
        c.driver_mut(driver).drive(0., logic, 6, 6);
        let actual = cache.dc(&c, 0., &Backend::Auto)?;
        assert_eq!(actual[pad.0], expected);
        assert_eq!(
            bits(&actual),
            bits(&c.worker_clone()?.dc(0., &Backend::Auto)?)
        );
    }
    assert_eq!((cache.hits(), cache.misses()), (0, 4));
    Ok(())
}
