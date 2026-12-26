//! Build this target in release mode on 405dff43 and keep the test executable.
//! Set CCC_BASELINE to that executable for alternating, same-host measurements.
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_ccc_multirate_activity_turbo -- --ignored --nocapture
use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Matrix, parse_spice_str, CccPlan, Circuit, CircuitBuilder, Mos1, MosType, Result,
    Source, GROUND,
};

#[path = "support/dc_cells.rs"]
mod dc_cells;
#[path = "support/mock_mos.rs"]
mod mock_mos;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

const TOL: f64 = 1. / 1024.;
const COSTS: [f64; 5] = [12., 4., 6., 2., 4.];

fn cell(family: usize, workers: usize) -> Result<Circuit> {
    // Use the shared SRAM and differential latch topologies with the repository's MOS fixture.
    let mut deck = parse_spice_str(
        "CCC cells\n.model sg13g2_lv_nmos_psp mos4\n.model sg13g2_lv_pmos_psp mos4",
        None,
    )?;
    deck.libraries.push(mock_mos::mock_mos().into());
    let c = dc_cells::transistor_cell(family, 24, Some(&deck))?;
    c.set_osdi_workers(workers);
    Ok(c)
}

// A one-way fast source feeds N parallel unit RC loads. Condense each window
// with backward Euler and return the linear dense output used by the VX port.
fn bank<const N: usize>(workers: usize, windows: usize, check: bool) -> Result<(u128, Vec<u64>)> {
    let mut b = CircuitBuilder::new();
    let [x, clk, vdd] = ["drive", "clk", "vdd"].map(|s| b.node(s));
    b.voltage(vdd, GROUND, Source::Dc(1.));
    b.voltage(clk, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    for (kind, rail) in [(MosType::Nmos, GROUND), (MosType::Pmos, vdd)] {
        b.mos1(Mos1::new(kind, x, clk, rail, rail));
    }
    let loads: [_; N] = std::array::from_fn(|j| {
        let y = b.node(&format!("load{j}"));
        b.resistor(y, GROUND, 1.);
        b.capacitor(y, GROUND, 1.);
        b.vccs(GROUND, y, x, GROUND, (j + 1) as f64);
        y
    });
    let mut ctl = b.build()?.ccc_multirate("vx", &[x], &loads, N, &[])?;
    ctl.configure(1, workers, 0., 1.)?;
    let dt = 1. / 1024.;
    let grids = [4, 8, 2, 1].map(|n| {
        let h = n as f64 * dt;
        let mut a = Matrix::new(N + 1);
        a.add(0, 0, 1.);
        for j in 1..=N {
            a.add(j, 0, -h * j as f64);
            a.add(j, j, 1. + h);
        }
        (n, h, a)
    });
    let mut v = [0.; N];
    let mut reference = [0.; N];
    let mut bits = Vec::new();
    let start = Instant::now();
    for m in 0..windows {
        let (n, h, a) = &grids[m % grids.len()];
        let input = |k: usize| {
            if m < 4 {
                0.
            } else {
                (1 + (m + k) % 17) as f64 / 32.
            }
        };
        let report = ctl.step(
            &mut v,
            *h,
            a,
            |state, fast| {
                fast.delta_q.fill(0.);
                for (j, mean) in fast.slow_mean.iter_mut().enumerate() {
                    *mean = input(0) * (j + 1) as f64;
                }
                for k in 0..*n {
                    let current: [_; N] = std::array::from_fn(|j| input(k) * (j + 1) as f64);
                    fast.push(dt, 1., &current, state)?;
                }
                Ok(())
            },
            |state, rhs, slow| {
                slow.lte = 0.;
                for j in 0..N {
                    slow.c.add(j, j, 1.);
                    slow.g.add(j, j, 1.);
                    let old = state[j];
                    let dv = (rhs[j] - h * old) / (1. + h);
                    state[j] += dv;
                    slow.received[j] = dv + h * state[j];
                    for (k, row) in slow.boundary.iter_mut().enumerate() {
                        let u = (k + 1) as f64 / *n as f64;
                        row[j] = old + (state[j] - old) * u;
                    }
                    if check {
                        let charge: f64 = (0..*n).map(|k| dt * input(k) * (j + 1) as f64).sum();
                        assert_eq!(rhs[j].to_bits(), charge.to_bits());
                        let end = (reference[j] + charge) / (1. + h);
                        for (k, row) in slow.boundary.iter().enumerate() {
                            let u = (k + 1) as f64 / *n as f64;
                            let expected = reference[j] * (1. - u) + end * u;
                            assert!((row[j] - expected).abs() < 1e-10);
                            bits.push(row[j].to_bits());
                        }
                        reference[j] = end;
                    }
                }
                Ok(())
            },
            |_, _| Ok(()),
        )?;
        assert!(
            report.compound && report.rejected.is_none(),
            "window {m} {report:?}"
        );
        if check {
            bits.extend(v.map(f64::to_bits));
            bits.extend(
                [
                    report.accepted_h,
                    report.coupling.unwrap(),
                    report.transferred,
                    report.imbalance,
                    report.e_gamma,
                    report.prediction_error,
                    report.limit,
                ]
                .map(f64::to_bits),
            );
        }
        black_box(report);
    }
    let ns = start.elapsed().as_nanos();
    bits.extend(v.map(f64::to_bits));
    Ok((ns, bits))
}

fn activity(workers: usize, steps: usize) -> Result<([u128; 2], String)> {
    let c = cell(1, workers)?;
    let [q, qb] = ["q", "qb"].map(|s| c.node(s).unwrap().0);
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), TOL)?;
    let frames: Vec<_> = (0..256)
        .map(|k| {
            let mut v = c.initial();
            v[q] = f64::from(k >= 128);
            v[qb] = (k as f64 * 0.01).exp() * 1e-4;
            v
        })
        .collect();
    let time = |k: usize| (k + k / 3) as f64;
    let start = Instant::now();
    for k in 0..=steps {
        p.observe(time(k), &frames[k % frames.len()])?;
    }
    let observe = start.elapsed().as_nanos();
    let start = Instant::now();
    let r = p.evaluate_multirate_gate(7., COSTS)?;
    let analyze = start.elapsed().as_nanos();
    assert_eq!((r.nominal.domain_count, r.half.domain_count), (2, 1));
    if steps == 512 {
        // Recompute the full four-point stencil on this platform. The SRAM
        // partitions have equal weight and merge only at the half threshold.
        let (mut separate, mut merged) = (4., 2.);
        for k in 3..=steps {
            let [a, b, c, d] = [k - 3, k - 2, k - 1, k].map(time);
            let [left, right] = [q, qb].map(|row| {
                let [w, x, y, z] = [k - 3, k - 2, k - 1, k].map(|i| frames[i % frames.len()][row]);
                let m = (y - x) / (c - b);
                let first = (m - (x - w) / (b - a)) / (c - a);
                let last = ((z - y) / (d - c) - m) / (d - b);
                let h = d - c;
                let mut defect = ((last - first) / (d - a)).abs() * h * h * h;
                let mut rate = 1_f64;
                while rate > 1. / 1024. && defect * 8. <= TOL {
                    defect *= 8.;
                    rate /= 2.;
                }
                rate
            });
            separate += left + right;
            merged += left.max(right);
        }
        assert_eq!(r.nominal.fractions.other, separate / (2 * steps) as f64);
        assert_eq!(r.half.fractions.other, merged / steps as f64);
    }
    Ok(([observe, analyze], r.canonical_json()))
}

#[test]
fn waveform_and_activity_zero_ulp() -> Result<()> {
    let reference = bank::<8>(1, 64, true)?.1;
    let scalar = bank::<1>(1, 64, true)?.1;
    let replay = activity(1, 512)?.1;
    for workers in [1, 4, 8] {
        assert_eq!(scalar, bank::<1>(workers, 64, true)?.1);
        assert_eq!(reference, bank::<8>(workers, 64, true)?.1);
        assert_eq!(replay, activity(workers, 512)?.1);
    }
    Ok(())
}

#[test]
fn exact_dyadic_thresholds() -> Result<()> {
    let c = cell(2, 1)?;
    let plan = c.ccc_plan()?;
    let caps = c.linear_capacitances();
    let q = c.node("q").unwrap().0;
    for defect in [
        f64::from_bits(3),
        f64::MIN_POSITIVE,
        1.5 * 2_f64.powi(-50),
        2_f64.powi(900),
    ] {
        for j in 1..=10 {
            let boundary = defect * f64::from(1 << (3 * j));
            for (tol, exponent) in [
                (boundary.next_down(), j - 1),
                (boundary, j),
                (boundary.next_up(), j),
            ] {
                let mut profile = plan.activity_profile(&c, &caps, tol)?;
                let mut v = c.initial();
                v[q] = 0.;
                for t in [0., 1., 2.] {
                    profile.observe(t, &v)?;
                }
                // At unit spacing the stencil [0, 0, 0, 6d] gives LTE d.
                v[q] = 6. * defect;
                profile.observe(3., &v)?;
                let r = profile.analyze_activity(0., 7., COSTS)?;
                assert_eq!(r.fractions.other, (2. + 2_f64.powi(-exponent)) / 3.);
            }
        }
    }
    Ok(())
}

#[test]
fn dormant_startup_and_first_edge() -> Result<()> {
    let empty = dc_cells::bandgap(0)?;
    assert!(empty
        .ccc_plan()?
        .activity_profile(&empty, &empty.linear_capacitances(), TOL)
        .is_err());
    let latch = cell(2, 1)?;
    let mut single =
        latch
            .ccc_plan()?
            .activity_profile(&latch, &latch.linear_capacitances(), TOL)?;
    let x = latch.initial();
    // Both endpoints are finite but their difference overflows. A rejected
    // interval must leave the previous time and the startup history intact.
    let mut extreme =
        latch
            .ccc_plan()?
            .activity_profile(&latch, &latch.linear_capacitances(), TOL)?;
    extreme.observe(-f64::MAX, &x)?;
    assert!(extreme.observe(f64::MAX, &x).is_err());
    assert!(extreme.cluster_domains(0.).is_err());
    extreme.observe(0., &x)?;
    assert_eq!(extreme.cluster_domains(0.)?, [0]);
    single.observe(0., &x)?;
    assert!(single.cluster_domains(0.).is_err());
    for t in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(single.observe(t, &x).is_err());
    }
    for k in 1..=64 {
        single.observe(k as f64, &x)?;
    }
    assert_eq!(single.cluster_domains(0.)?, [0]);
    let quiet = (2. + 62. / 1024.) / 64.;
    assert_eq!(
        single.analyze_activity(0., 7., COSTS)?.fractions.eval,
        quiet
    );

    let c = cell(1, 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), TOL)?;
    let mut v = c.initial();
    let [q, wl] = ["q", "wl"].map(|s| c.node(s).unwrap().0);
    p.observe(0., &v)?;
    v[wl] = 1.;
    v[q] = TOL;
    p.observe(1., &v)?;
    assert_eq!(p.cluster_domains(0.)?, [0, 1]);
    v[q] = f64::NAN;
    assert!(p.observe(2., &v).is_err());
    v[q] = 1.;
    p.observe(2., &v)?;
    assert_eq!(p.cluster_domains(0.)?, [0, 0]);
    for k in 3..=100 {
        p.observe(k as f64, &v)?;
    }
    assert_eq!(p.cluster_domains(CccPlan::TAU_VIOL)?, [0, 1]);
    assert_eq!(p.cluster_domains(CccPlan::TAU_VIOL / 2.)?, [0, 0]);
    Ok(())
}

#[test]
fn invalid_steps_and_retry_do_not_leak_window_data() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [x, y] = ["x", "y"].map(|s| b.node(s));
    for r in [x, y] {
        b.resistor(r, GROUND, 1.);
    }
    let c = b.build()?;
    assert!(c.ccc_multirate("vx", &[], &[y], 1, &[]).is_err());
    assert!(c.ccc_multirate("vx", &[x], &[], 0, &[]).is_err());
    let mut ctl = c.ccc_multirate("vx", &[x], &[y], 1, &[])?;
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.);
    a.add(1, 1, 1.);
    let mut state = 0.;
    let invalid = [0., -0., -1., f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
    for h in invalid {
        assert!(ctl
            .step(
                &mut state,
                h,
                &a,
                |_, _| unreachable!(),
                |_, _, _| unreachable!(),
                |_, _| unreachable!()
            )
            .is_err());
    }
    for k in 0..=10 {
        let report = ctl.step(
            &mut state,
            1.,
            &a,
            |s, w| {
                assert!(matches!(k, 0 | 1 | 10));
                assert!(w.delta_q[0].is_nan() && w.slow_mean[0].is_nan());
                for h in invalid {
                    assert!(w.push(h, 1., &[0.], &[0.]).is_err());
                }
                assert!(w.push(1., 1., &[f64::NAN], &[0.]).is_err());
                assert!(w.push(1., 1., &[0.], &[]).is_err());
                *s += 1.;
                w.delta_q.fill(0.);
                w.slow_mean.fill(0.);
                w.push(1., 1., &[0.], &[0.])
            },
            |_, _, w| {
                assert_eq!(w.boundary.len(), 1);
                assert!(w.received[0].is_nan() && w.boundary[0][0].is_nan() && w.lte.is_nan());
                assert_eq!((w.c.nnz(), w.g.nnz()), (0, 0));
                w.c.add(0, 0, 1.);
                w.received[0] = 0.;
                if k != 1 {
                    w.boundary[0][0] = 0.;
                }
                w.lte = 0.;
                Ok(())
            },
            |s, h| {
                assert_eq!(*s, 1.);
                assert_eq!(h, if k == 1 { 0.5 } else { 1. });
                Ok(())
            },
        )?;
        assert_eq!(report.compound, k == 0 || k == 10);
        assert_eq!(report.rejected.is_some(), k == 1);
    }
    assert_eq!(state, 2.);
    // A one-way matrix still needs both diagonal pivots, even on a
    // subnormal step where a rejected attempt has no representable retry.
    a.add(1, 1, -1.);
    assert!(ctl
        .step(
            &mut state,
            f64::from_bits(1),
            &a,
            |_, _| unreachable!(),
            |_, _, _| unreachable!(),
            |_, _| unreachable!()
        )
        .is_err());
    assert_eq!(state, 2.);
    Ok(())
}

fn sample(binary: &Path) -> ([u128; 4], String) {
    let result = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env_remove("CCC_BASELINE")
        .env("CCC_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = String::from_utf8(result.stdout).unwrap();
    let line = text
        .split_once("CCC_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let mut fields = line.splitn(5, ' ');
    (
        std::array::from_fn(|_| fields.next().unwrap().parse().unwrap()),
        fields.next().unwrap().to_owned(),
    )
}

#[test]
#[ignore = "paired release benchmark against 405dff43"]
fn paired_release() -> Result<()> {
    let Some(base) = std::env::var_os("CCC_BASELINE") else {
        let (port, one) = bank::<1>(1, 100_000, false)?;
        let (bank_ns, many) = bank::<8>(1, 10_000, false)?;
        let ([observe, analyze], json) = activity(1, 1 << 20)?;
        if std::env::var_os("CCC_SAMPLE").is_some() {
            let trace = bank::<8>(1, 64, true)?.1;
            let scalar = bank::<1>(1, 64, true)?.1;
            println!("CCC_SAMPLE {port} {bank_ns} {observe} {analyze} {one:?} {many:?} {json} {trace:?} {scalar:?}");
        } else {
            println!(
                "1T ms, 1 port / 8 ports / observe / analyze {:?}",
                [port, bank_ns, observe, analyze].map(|ns| ns as f64 / 1e6)
            );
        }
        return Ok(());
    };
    let current = std::env::current_exe().unwrap();
    let mut times = Vec::new();
    for round in 0..7 {
        let (before, after) = if round % 2 == 0 {
            (sample(Path::new(&base)), sample(&current))
        } else {
            let candidate = sample(&current);
            (sample(Path::new(&base)), candidate)
        };
        assert_eq!(before.1, after.1);
        let totals = |[one, eight, observe, analyze]: [u128; 4]| {
            [
                one,
                eight,
                observe,
                analyze,
                one + eight,
                observe + analyze,
                one + eight + observe + analyze,
            ]
        };
        times.push((totals(before.0), totals(after.0)));
    }
    for (i, label) in [
        "multirate 1 port",
        "multirate 8 ports",
        "observe",
        "analyze",
        "multirate total",
        "activity total",
        "combined",
    ]
    .iter()
    .enumerate()
    {
        times.sort_by(|(a, b), (c, d)| (a[i] * d[i]).cmp(&(b[i] * c[i])));
        let (a, b) = times[3];
        println!(
            "{label} 1T median pair of 7, baseline {:.6} ms, optimized {:.6} ms, {:.3}×",
            a[i] as f64 / 1e6,
            b[i] as f64 / 1e6,
            a[i] as f64 / b[i] as f64
        );
    }
    Ok(())
}
