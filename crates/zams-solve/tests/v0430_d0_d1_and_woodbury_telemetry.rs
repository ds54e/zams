//! Real transient replays and shadow measurements on extracted RC meshes.
//! Reference runs are local to the test process and share no solver state.
use zams_solve::{
    api::AdapterMode,
    determinism_cert::{
        certify, CertRun, CertVerdict, CertViolation, DeterminismClass::*, IsaTier, Preset,
    },
    linear::{Csc, Matrix},
    sparse_lu::{
        woodbury_telemetry::{WoodburyGateDecision::*, WoodburyTier::*, *},
        CscPattern, GpLu, SparseLuBackend,
    },
    CircuitBuilder, Config, ErrPreset, Method, Mos1, MosType, Node, ReducedPreset, Result,
    Simulator, Source, TralConfig, GROUND,
};

const RELTOL: f64 = 1e-4;
const PS: f64 = 1e-12;
const VDD: f64 = 1.2;
const THREADS: [usize; 3] = [1, 4, 8];

fn inverter(b: &mut CircuitBuilder, vdd: Node, gate: Node, drain: Node) {
    for (kind, source, width, kp) in [
        (MosType::Nmos, GROUND, 2e-6, 180e-6),
        (MosType::Pmos, vdd, 4e-6, 90e-6),
    ] {
        b.mos1(Mos1 {
            w: width,
            l: 0.18e-6,
            vth: 0.34,
            kp,
            cox: 5e-3,
            ..Mos1::new(kind, drain, gate, source, source)
        });
    }
}

struct Trace {
    preset: Preset,
    threads: usize,
    accepted: Vec<u64>,
    times: Vec<f64>,
    wave: Vec<f64>,
    falling_edge: f64,
}

impl Trace {
    fn run<'a>(&'a self, binary_id: &'a str) -> CertRun<'a> {
        CertRun {
            preset: self.preset,
            threads: self.threads,
            binary_id,
            isa: IsaTier::compiled(),
            times: &self.times,
            waveform: &self.wave,
            spec_seconds: self.falling_edge,
        }
    }
}

fn chain(stages: usize, fingers: usize, preset: Preset, threads: usize) -> Result<Trace> {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    let mut out = b.node("in");
    b.voltage(vdd, GROUND, Source::Dc(VDD));
    b.voltage(
        out,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (80. * PS, 0.),
            (180. * PS, VDD),
            (900. * PS, VDD),
            (1000. * PS, 0.),
        ]),
    );
    for i in 0..stages {
        let drain = b.node(&format!("drain{i}"));
        // Scale the RC load with drive strength to preserve the time constants.
        for _ in 0..fingers {
            inverter(&mut b, vdd, out, drain);
        }
        out = b.node(&format!("tap{i}"));
        b.resistor(drain, out, (180. + 10. * i as f64) / fingers as f64);
        b.capacitor(out, GROUND, (12. + i as f64) * 1e-15 * fingers as f64);
    }
    // Mirror sim's preset expansion for built-in MOS1 and explicit RC.
    let max_step = if fingers > 1 { 3. * PS } else { 0.5 * PS };
    let mut cfg = Config {
        method: Method::SpiceTrap,
        osdi_workers: threads,
        max_step,
        initial_step: max_step / 100.,
        rtol: RELTOL,
        atol: 1e-6,
        reduced_newton: preset != Preset::Cx,
        reduced_step_control: preset != Preset::Cx,
        step_ladder: preset != Preset::Cx,
        ..Config::default()
    };
    let (adapter, policy) = match preset {
        Preset::Cx => (AdapterMode::Off, None),
        Preset::Ax => {
            cfg.chord_depth = 3;
            (AdapterMode::Ax, Some(ReducedPreset::Ax))
        }
        Preset::Mx => {
            cfg.rtol = 2.5e-4;
            cfg.errpreset = ErrPreset::Liberal;
            cfg.tral = Some(TralConfig {
                rho_v: 2.5e-4,
                certify: true,
                ..Default::default()
            });
            let reference_max_step = 4. * cfg.max_step;
            cfg.max_step *= 6.;
            (
                AdapterMode::Mx,
                Some(ReducedPreset::Mx { reference_max_step }),
            )
        }
    };
    b.set_newton_tolerances(cfg.rtol, 1e-12, cfg.atol)?;
    let mut c = b.build()?;
    c.set_adapter_mode(adapter)?;
    c.set_reduced_preset(policy);
    if preset == Preset::Mx {
        c.tighten_initial_dc();
    }
    assert!(c.traits().nl_charge && c.traits().nl_static);
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    let mut accepted = Vec::new();
    let mut wave = vec![sim.x[out.0]];
    let mut edge = None;
    let samples = if fingers > 1 { 450 } else { 1700 };
    let times: Vec<_> = (0..=samples).map(|i| i as f64 * PS).collect();
    let stop = *times.last().unwrap();
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        assert!(step.end > step.start && sim.x.iter().all(|v| v.is_finite()));
        accepted.extend([step.start, step.middle, step.end].map(f64::to_bits));
        accepted.extend(
            step.stage
                .iter()
                .chain(&*sim.x)
                .chain(sim.accepted_charge())
                .map(|x| x.to_bits()),
        );
        // Measure the edge on accepted steps, independently of the print grid.
        let (a, b) = (step.first[out.0], step.last[out.0]);
        if a > VDD / 2. && b <= VDD / 2. && edge.is_none() {
            edge = Some(step.time_at((a - VDD / 2.) / (a - b)));
        }
        while wave.len() < times.len() && times[wave.len()] <= step.end {
            let u = (times[wave.len()] - step.start) / (step.end - step.start);
            wave.push(step.node_at(out, u));
        }
        sim.recycle_step(step);
    }
    sim.finish_transient()?;
    assert_eq!(wave.len(), times.len());
    assert!(wave[0] > 1.1 && wave[450] < 0.1);
    if fingers == 1 {
        assert!(wave[800] < 0.1 && wave[1700] > 1.1);
    }
    Ok(Trace {
        preset,
        threads,
        accepted,
        times,
        wave,
        falling_edge: edge.expect("missing falling edge"),
    })
}

#[test]
fn nonlinear_mos_rc_d0_and_d1_replay() -> Result<()> {
    let exe = std::env::current_exe().unwrap();
    let binary = exe.to_string_lossy();
    // The last case has 2,052 channels, enough for all eight 256-channel lanes.
    for (stages, fingers) in [(3, 1), (5, 1), (3, 342)] {
        let reference = chain(stages, fingers, Preset::Cx, 1)?;
        for preset in [Preset::Cx, Preset::Ax, Preset::Mx] {
            let [one, four, eight] = THREADS.map(|n| chain(stages, fingers, preset, n));
            let traces = [one?, four?, eight?];
            for t in &traces {
                assert!(
                    t.accepted == traces[0].accepted,
                    "{preset:?} {}T mesh/state mismatch",
                    t.threads
                );
                if preset == Preset::Cx {
                    assert!(t.accepted == reference.accepted);
                }
            }
            let runs = traces.each_ref().map(|t| t.run(&binary));
            if preset == Preset::Mx {
                assert_eq!(
                    certify(D2BoundedBudget, &runs, &[reference.run(&binary)], RELTOL).verdict,
                    CertVerdict::Fail(vec![CertViolation::UnsupportedClass])
                );
                for r in &runs {
                    assert_eq!(r.spec_seconds.to_bits(), runs[0].spec_seconds.to_bits());
                    assert!(r
                        .waveform
                        .iter()
                        .zip(runs[0].waveform)
                        .all(|(a, b)| a.to_bits() == b.to_bits()));
                }
                continue;
            }
            let class = if preset == Preset::Cx {
                D0StrictZeroUlp
            } else {
                D1SameBinaryCrossThread
            };
            let report = certify(class, &runs, &[reference.run(&binary)], RELTOL);
            eprintln!("{stages} stages {fingers} fingers {preset:?} {report:?}");
            assert_eq!(
                report.verdict,
                CertVerdict::Pass,
                "{stages} stages {fingers} fingers {preset:?} {report:?}"
            );
            assert_eq!(report.max_ulp_diff, 0);
        }
    }
    Ok(())
}

const H: f64 = 1. / (1_u64 << 41) as f64;

fn epoch_key(k: f64) -> WoodburyEpochKey {
    WoodburyEpochKey {
        lu_instance_id: 1,
        factor_gen: 1,
        topo_gen: 1,
        k_bits: k.to_bits(),
        order: 1,
        gmin_bits: 1e-12_f64.to_bits(),
        temp_bits: 300.15_f64.to_bits(),
    }
}

// CMOS driver, distributed resistive sheets and lateral and vertical coupling.
fn pex(side: usize, layers: usize) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [vdd, input, gate, drain] = ["vdd", "in", "gate", "drain"].map(|s| b.node(s));
    b.voltage(vdd, GROUND, Source::Dc(VDD));
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., 0.55), (16. * H, 0.551)]),
    );
    b.resistor(input, gate, 120.);
    b.capacitor(gate, GROUND, 2e-15);
    inverter(&mut b, vdd, gate, drain);
    let plane = side * side;
    let grid: Vec<_> = (0..layers * plane)
        .map(|i| b.node(&format!("x{i}")))
        .collect();
    b.resistor(drain, grid[0], 35.);
    for (i, &v) in grid.iter().enumerate() {
        b.capacitor(v, GROUND, (1 + i % 4) as f64 * 1e-15);
        for (stride, count) in [(1, side), (side, side), (plane, layers)] {
            if !(i / stride).is_multiple_of(count) {
                let w = grid[i - stride];
                b.resistor(v, w, 30. + (i % 7) as f64);
                b.capacitor(v, w, 0.5e-15);
            }
        }
    }
    Simulator::new(
        b.build()?,
        Config {
            method: Method::BackwardEuler,
            initial_step: H,
            max_step: H,
            step_ladder: true,
            ..Config::default()
        },
        vec![],
        true,
    )
}

// An independent row-major oracle, including values scattered to other columns.
fn diff(a: &Matrix, b: &Matrix) -> Vec<usize> {
    let row = |m: &Matrix, i| {
        m.row(i)
            .iter()
            .map(|&(j, v)| (j, v.to_bits()))
            .collect::<Vec<_>>()
    };
    (0..a.dim()).filter(|&i| row(a, i) != row(b, i)).collect()
}

#[test]
fn actual_2d_and_3d_pex_epochs_and_solve_error() -> Result<()> {
    for (side, layers) in [(8, 1), (4, 4), (20, 3)] {
        let mut sim = pex(side, layers)?;
        let mut control = pex(side, layers)?;
        let mut shadow = WoodburyShadowTelemetry::default();
        let mut stamps = Vec::new();
        let stop = 12. * H;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            let (other, _) = control.step(stop)?;
            assert_eq!(step.end.to_bits(), other.end.to_bits());
            assert!(sim
                .x
                .iter()
                .zip(&*control.x)
                .all(|(x, y)| x.to_bits() == y.to_bits()));
            assert_eq!(step.method, Method::BackwardEuler);
            let k = 1. / (step.end - step.start);
            let (mut a, q) = sim.circuit.transient_jacobians(sim.time, &sim.x)?;
            for i in 0..q.dim() {
                for &(j, c) in q.row(i) {
                    a.add(i, j, k * c);
                }
            }
            stamps.push((epoch_key(k), a));
            sim.recycle_step(step);
            control.recycle_step(other);
        }
        sim.finish_transient()?;
        control.finish_transient()?;
        assert_eq!(sim.trajectory_digest(), control.trajectory_digest());
        let base = &stamps[0].1;
        let pattern = CscPattern::from_matrix(base)?.pattern;
        let n = pattern.n;
        assert_eq!(n, side * side * layers + 6);
        let mut lu = GpLu::analyze(&pattern)?;
        lu.factor(&Csc::from(base).values)?;
        let stats = lu.stats();
        let fill = stats.nnz_l + stats.nnz_u;
        assert!(
            fill > base.nnz() * 2,
            "{n} unknowns, fill={fill} nnz={}",
            base.nnz()
        );
        let x: Vec<_> = (0..n).map(|i| (1 + i % 13) as f64).collect();
        let b = base.product(&x);
        let mut solution = b.clone();
        lu.solve(&mut solution, &mut vec![0.; n]);
        assert!(componentwise_backward_error(base, &solution, &b) < 1e-13);

        let mut union = std::collections::BTreeSet::new();
        let mut sum_r = 0;
        let mut start = 0;
        let mut repeats = 0;
        for (i, (key, a)) in stamps.iter().enumerate() {
            if *key != stamps[start].0 {
                start = i;
                union.clear();
                sum_r = 0;
            } else if i > 0 {
                repeats += 1;
            }
            let csc = Csc::from(a);
            assert_eq!(csc.offsets, pattern.col_ptr);
            assert_eq!(csc.row_indices, pattern.row_idx);
            let rows = diff(&stamps[start].1, a);
            let changed = diff(&stamps[i.saturating_sub(1).max(start)].1, a);
            union.extend(rows.iter().copied());
            sum_r += rows.len();
            let obs = shadow.observe(*key, &pattern, &csc.values, &[&rows, &changed], None)?;
            assert_eq!(obs.changed_rows, changed);
            assert_eq!(obs.rows, rows);
            assert_eq!(obs.epoch.m, i - start + 1);
            assert_eq!(obs.epoch.r_union, union.len());
            assert_eq!(
                obs.epoch.beta,
                sum_r as f64 / ((i - start + 1) * union.len().max(1)) as f64
            );
            assert_eq!(obs.epoch.flip_ratio(), None);
            assert_eq!(
                obs.constant_k_fraction,
                (i > 0).then(|| repeats as f64 / i as f64)
            );
            if i == start {
                assert!(obs.rows.is_empty());
                continue;
            }
            let r = rows.len();
            assert!((1..=4).contains(&r));
            assert_eq!(obs.step_beta, r as f64 / union.len() as f64);
            assert!((0.5..=1.).contains(&obs.eta.unwrap()));
            let rho = obs.rho.unwrap();
            assert!((1. / n as f64..=1.).contains(&rho));
            let spec = obs.spectrum.unwrap();
            assert!(spec.condition_1.is_finite() && spec.condition_1 > 0.99);
            assert!(spec.cluster_radius > 0. && spec.cluster_radius.is_finite());
            if n == 70 {
                assert_eq!(select_tier(n, r, rho, 8 << 20, fill * 8), TierCFullY);
            } else {
                let half = (8. * rho * n as f64 * r as f64).ceil() as usize;
                assert_eq!(
                    select_tier(n, r, rho, 2 * half, fill * 8),
                    TierAPrimeHalfSplit
                );
                assert_eq!(
                    select_tier(n, r, rho, 2 * half - 1, fill * 8),
                    TierBMemoryless
                );
            }
        }
        assert!(repeats > 0, "no constant-k epoch for {n} unknowns");
    }
    Ok(())
}

#[test]
fn certificates_reject_mismatched_provenance_missing_runs_and_bad_samples() {
    use CertViolation::*;
    let cx = CertRun {
        preset: Preset::Cx,
        threads: 1,
        binary_id: "cx-reference",
        isa: IsaTier::Scalar,
        times: &[0., 1.],
        waveform: &[0., 0.],
        spec_seconds: 0.,
    };
    let ax = THREADS.map(|threads| CertRun {
        threads,
        preset: Preset::Ax,
        isa: IsaTier::Avx2,
        binary_id: "ax-candidate",
        ..cx
    });
    let check = |runs: &[CertRun], refs: &[CertRun], tol| {
        certify(D1SameBinaryCrossThread, runs, refs, tol).verdict
    };
    assert_eq!(check(&ax, &[cx], RELTOL), CertVerdict::Pass);
    assert_eq!(
        check(&ax, &[], RELTOL),
        CertVerdict::Fail(vec![MissingReference])
    );
    assert_eq!(
        check(&[], &[cx], RELTOL),
        CertVerdict::Fail(vec![InvalidThreadSet])
    );
    assert_eq!(
        check(&ax, &[ax[0]], RELTOL),
        CertVerdict::Fail(vec![WrongPreset])
    );
    for tol in [f64::NAN, 0., -1., f64::INFINITY, f64::MAX] {
        assert_eq!(
            check(&ax, &[cx], tol),
            CertVerdict::Fail(vec![InvalidTolerance])
        );
    }
    let last = ax[2];
    for (run, violation) in [
        (
            CertRun {
                binary_id: "different",
                ..last
            },
            ProvenanceMismatch,
        ),
        (
            CertRun {
                isa: IsaTier::Avx2Fma,
                ..last
            },
            ProvenanceMismatch,
        ),
        (CertRun { threads: 4, ..last }, InvalidThreadSet),
        (
            CertRun {
                preset: Preset::Mx,
                ..last
            },
            WrongPreset,
        ),
        (
            CertRun {
                waveform: &[f64::NAN, 0.],
                ..last
            },
            InvalidRun,
        ),
        (
            CertRun {
                spec_seconds: f64::INFINITY,
                ..last
            },
            InvalidRun,
        ),
        (
            CertRun {
                times: &[1., 1.],
                ..last
            },
            InvalidRun,
        ),
        (
            CertRun {
                waveform: &[1.],
                ..last
            },
            InvalidRun,
        ),
        (
            CertRun {
                times: &[],
                waveform: &[],
                ..last
            },
            InvalidRun,
        ),
        (
            CertRun {
                waveform: &[0., -0.],
                ..last
            },
            BitMismatch,
        ),
        (
            CertRun {
                spec_seconds: -0.,
                ..last
            },
            BitMismatch,
        ),
    ] {
        let verdict = check(&[ax[0], ax[1], run], &[cx], RELTOL);
        assert_eq!(verdict, CertVerdict::Fail(vec![violation]));
    }
    let mut bad = cx;
    bad.times = &[0., 1.5];
    assert_eq!(
        check(&ax, &[bad], RELTOL),
        CertVerdict::Fail(vec![GridMismatch])
    );
    let nonzero = ax.map(|r| CertRun {
        waveform: &[1e-300, 0.],
        ..r
    });
    assert_eq!(
        check(&nonzero, &[cx], RELTOL),
        CertVerdict::Fail(vec![WaveformBudget])
    );
}

#[test]
fn epoch_beta_survives_empty_and_full_final_updates() -> Result<()> {
    let a = CscPattern {
        n: 2,
        col_ptr: vec![0, 1, 2],
        row_idx: vec![0, 1],
    };
    let key = epoch_key(1.);
    let base = [1., 1.];
    let full = [2., 2.];
    let replay = |third, last: [f64; 2]| -> Result<_> {
        let mut observer = WoodburyShadowTelemetry::default();
        for values in [base, [2., 1.], third] {
            observer.observe(key, &a, &values, &[], None)?;
        }
        observer.observe(key, &a, &last, &[], epoch(2.).measurements)
    };
    let idle = replay(full, base)?;
    let busy = replay(base, full)?;
    assert!(idle.rows.is_empty());
    assert_eq!(idle.step_beta, 0.);
    assert_eq!(busy.rows, [0, 1]);
    assert_eq!(busy.step_beta, 1.);

    // Both orders touch three rows in total over four stamps and two distinct rows.
    let beta = 3. / (4. * 2.);
    let ratio = 8. / (2. / beta + 1.);
    for e in [idle.epoch, busy.epoch] {
        assert_eq!((e.m, e.r_union), (4, 2));
        assert_eq!(e.beta, beta);
        assert_eq!(e.flip_ratio(), Some(ratio));
    }
    assert_eq!(
        bootstrap_p10(
            &[circuit("a", &[idle.epoch]), circuit("b", &[busy.epoch])],
            1
        ),
        Some(ratio)
    );
    Ok(())
}

#[test]
fn frozen_union_occupancy_spectrum_and_every_epoch_boundary() -> Result<()> {
    let a = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let mut observer = WoodburyShadowTelemetry::default();
    let base = [1., 0., 0., 1.];
    let key = epoch_key(1.);
    let first = observer.observe(key, &a, &base, &[], None)?;
    assert_eq!(first.epoch.m, 1);
    assert_eq!(first.epoch.beta, 0.);
    assert_eq!(first.eta, None);
    assert_eq!(corner_occupancy(&[&[], &[]]), None);
    assert_eq!(corner_occupancy(&[&[0, 0, 1], &[1, 2], &[]]), Some(4. / 9.));
    let obs = observer.observe(key, &a, &[0., 1., 2., 3.], &[&[0], &[1]], None)?;
    assert_eq!(obs.eta, Some(0.5));
    assert_eq!(obs.rows, [0, 1]);
    assert_eq!(obs.rho, Some(0.5));
    let spec = obs.spectrum.unwrap();
    assert_eq!(spec.condition_1, 10.);
    assert_eq!(spec.cluster_radius, 4.);
    let obs = observer.observe(key, &a, &[0., 0., 0., 1.], &[], None)?;
    assert_eq!(obs.changed_rows, [0, 1]);
    assert_eq!(obs.rows, [0]);
    assert_eq!(obs.epoch.beta, 0.5);
    assert_eq!(obs.epoch.r_union, 2);
    assert!(obs.spectrum.unwrap().condition_1.is_infinite());
    let obs = observer.observe(key, &a, &base, &[], None)?;
    assert_eq!(obs.changed_rows, [0]);
    assert!(obs.rows.is_empty());
    assert_eq!(obs.epoch.r_union, 2);
    assert_eq!(obs.epoch.m, 4);
    let mut moved = a.clone();
    moved.row_idx.swap(0, 1);
    assert!(observer.observe(key, &moved, &base, &[], None).is_err());
    assert_eq!(observer.observe(key, &a, &base, &[], None)?.epoch.m, 5);
    let mut invalid = a.clone();
    invalid.row_idx[0] = a.n;
    for (pattern, values) in [(&invalid, base), (&a, [0.; 4]), (&a, [f64::NAN; 4])] {
        assert!(observer
            .observe(epoch_key(2.), pattern, &values, &[], None)
            .is_err());
        let fresh = observer.observe(key, &a, &base, &[], None)?;
        assert_eq!(
            (fresh.epoch.m, fresh.epoch.r_union, fresh.epoch.beta),
            (1, 0, 0.)
        );
        assert!(fresh.changed_rows.is_empty());
    }
    for changed in [
        WoodburyEpochKey {
            lu_instance_id: 2,
            ..key
        },
        WoodburyEpochKey {
            factor_gen: 2,
            ..key
        },
        WoodburyEpochKey { topo_gen: 2, ..key },
        WoodburyEpochKey { order: 2, ..key },
        WoodburyEpochKey {
            gmin_bits: key.gmin_bits + 1,
            ..key
        },
        WoodburyEpochKey {
            temp_bits: key.temp_bits + 1,
            ..key
        },
        epoch_key(2.),
    ] {
        for k in [changed, key] {
            let obs = observer.observe(k, &a, &base, &[], None)?;
            assert_eq!(obs.key, k);
            assert_eq!(obs.epoch.m, 1);
            assert_eq!(obs.epoch.r_union, 0);
            assert!(obs.changed_rows.is_empty());
        }
    }
    let obs = observer.observe(key, &a, &base, &[], None)?;
    assert_eq!(obs.constant_k_fraction, Some(17. / 19.));
    let summary = observer.circuit_telemetry("ladder", &[], 0.);
    assert_eq!(summary.constant_k_transitions, 17);
    assert_eq!(summary.total_transitions, 19);
    Ok(())
}

#[test]
fn selector_rank_and_cache_boundaries_and_componentwise_error() {
    let full = 8 * 70 * 32;
    assert_eq!(select_tier(70, 0, 0., 2 * full, 2 * full), DirectRefactor);
    assert_eq!(select_tier(70, 32, 1., 2 * full, 2 * full), TierCFullY);
    assert_eq!(
        select_tier(70, 33, 0.01, usize::MAX, usize::MAX),
        DirectRefactor
    );
    for (l3, lu) in [(2 * full - 1, 2 * full), (2 * full, 2 * full - 1)] {
        assert_eq!(select_tier(70, 32, 0.25, l3, lu), TierAPrimeHalfSplit);
        assert_eq!(select_tier(70, 32, 1., l3, lu), TierBMemoryless);
    }
    let half_split = 8 * 1_000_000 * 16 / 8;
    assert_eq!(
        select_tier(1_000_000, 16, 0.125, 2 * half_split, 1 << 30),
        TierAPrimeHalfSplit
    );
    assert_eq!(
        select_tier(1_000_000, 16, 0.125, 2 * half_split - 1, 1 << 30),
        TierBMemoryless
    );
    assert_eq!(
        select_tier(usize::MAX, 32, 1., usize::MAX, usize::MAX),
        TierBMemoryless
    );
    let mut a = Matrix::new(2);
    a.add(0, 0, 2.);
    a.add(0, 1, -1.);
    a.add(1, 1, 1e-20);
    assert_eq!(
        componentwise_backward_error(&a, &[2., 2.], &[2., 2e-20]),
        0.
    );
    let omega = componentwise_backward_error(&a, &[2., 2.], &[2., 1e-20]);
    assert!((omega - 1. / 3.).abs() < 1e-15);
    assert!(componentwise_backward_error(&a, &[2., 2.], &[f64::NAN, 1.]).is_infinite());
}

// Construct an epoch with G exactly equal to g, including the two adjacent
// representable values on either side of the promotion threshold.
fn epoch(g: f64) -> WoodburyEpoch {
    WoodburyEpoch {
        m: 2,
        beta: 1.,
        r_union: 1,
        measurements: Some(WoodburyMeasurements {
            k_bar: 5.,
            kappa_k: g / 4.,
            sigma_v: 0.,
            n_s: 2,
            c_s: 1.,
            c_solve: 2.,
        }),
    }
}

fn circuit<'a>(id: &'a str, epochs: &'a [WoodburyEpoch]) -> CircuitTelemetry<'a> {
    CircuitTelemetry {
        id,
        epochs,
        constant_k_transitions: 9 * epochs.len(),
        total_transitions: 10 * epochs.len(),
        max_regression: 0.02,
    }
}

#[test]
fn flip_ratio_and_bootstrap_resample_whole_circuits_reproducibly() {
    let p = WoodburyMeasurements {
        k_bar: 3.,
        kappa_k: 0.875,
        sigma_v: 0.125,
        n_s: 4,
        c_s: 0.5,
        c_solve: 1.,
    };
    let e = WoodburyEpoch {
        m: 12,
        r_union: 3,
        beta: 0.5,
        measurements: Some(p),
    };
    assert_eq!(p.cost_ratio(), Some(0.5));
    assert_eq!(e.flip_ratio(), Some(2.25));
    let slow = [epoch(0.), epoch(2.)];
    let much_more_frequent = [epoch(4.); 500];
    let b = [epoch(2.)];
    let c = [epoch(3.)];
    let mut group = [
        circuit("a", &slow),
        circuit("b", &b),
        circuit("c", &c),
        circuit("d", &much_more_frequent),
    ];
    // The circuit means are 1,2,3,4. The discrete p10 of four iid draws
    // is 7/4. Flattening the epochs would instead give nearly 4.
    for workers in THREADS {
        assert_eq!(bootstrap_p10(&group, workers), Some(1.75));
        assert_eq!(woodbury_gate(&group, workers), PromoteL2WFirst);
        group.reverse();
    }
    let pair = [circuit("a", &slow), circuit("d", &much_more_frequent)];
    assert_eq!(bootstrap_p10(&pair, 4), Some(1.));
    assert_eq!(woodbury_gate(&pair, 4), KeepL2KFirst);
}

#[test]
fn gate_pools_valid_transition_counts_across_all_circuits() {
    let epochs = [epoch(2.)];
    let a = circuit("a", &epochs); // 9 of 10 transitions have constant k.
    let b = |constant_k_transitions, total_transitions| CircuitTelemetry {
        constant_k_transitions,
        total_transitions,
        ..circuit("b", &epochs)
    };
    // At 80 of 100 the unweighted mean of the two fractions exceeds 80%.
    for (counts, expected) in [
        (b(70, 90), KeepL2KFirst),
        (b(71, 90), KeepL2KFirst),
        (b(72, 90), PromoteL2WFirst),
        // The extra constant transition in a must count even at this scale.
        (b(usize::MAX / 5 * 4 - 1, usize::MAX), KeepL2KFirst),
        (b(usize::MAX / 5 * 4, usize::MAX), PromoteL2WFirst),
        (b(0, 0), KeepL2KFirst),
        (b(1, 0), KeepL2KFirst),
        (b(2, 1), KeepL2KFirst),
    ] {
        assert_eq!(woodbury_gate(&[a, counts], 1), expected);
        assert_eq!(woodbury_gate(&[counts, a], 1), expected);
    }
}

#[test]
fn promotion_requires_all_three_gates_and_complete_telemetry() {
    assert_eq!(WoodburyGateDecision::default(), KeepL2KFirst);
    for g in [1.3_f64.next_down(), 1.3, 1.3_f64.next_up()] {
        let epochs = [epoch(g)];
        let pair = [circuit("a", &epochs), circuit("b", &epochs)];
        assert_eq!(bootstrap_p10(&pair, 1), Some(g));
        let decision = woodbury_gate(&pair, 1);
        assert_eq!(
            decision,
            if g > 1.3 {
                PromoteL2WFirst
            } else {
                KeepL2KFirst
            }
        );
    }
    let good = epoch(2.);
    let data = [good];
    let a = circuit("a", &data);
    let b = circuit("b", &data);
    for max_regression in [0.02_f64.next_up(), 0.05, f64::NAN, f64::INFINITY] {
        assert_eq!(
            woodbury_gate(
                &[
                    a,
                    CircuitTelemetry {
                        max_regression,
                        ..b
                    }
                ],
                1
            ),
            KeepL2KFirst
        );
    }
    for circuits in [
        &[][..],
        &[a],
        &[a, a],
        &[a, circuit("b", &[])],
        &[a, circuit("", &data)],
    ] {
        assert_eq!(woodbury_gate(circuits, 1), KeepL2KFirst);
    }
    assert_eq!(woodbury_gate(&[a, b], 0), KeepL2KFirst);
    let p = good.measurements.unwrap();
    for invalid in [
        WoodburyEpoch { m: 0, ..good },
        WoodburyEpoch { r_union: 0, ..good },
        WoodburyEpoch { beta: 0., ..good },
        WoodburyEpoch { beta: 1.01, ..good },
        WoodburyEpoch {
            measurements: None,
            ..good
        },
        WoodburyEpoch {
            measurements: Some(WoodburyMeasurements { c_solve: 0., ..p }),
            ..good
        },
        WoodburyEpoch {
            measurements: Some(WoodburyMeasurements {
                k_bar: f64::NAN,
                ..p
            }),
            ..good
        },
    ] {
        assert_eq!(invalid.flip_ratio(), None);
        assert_eq!(
            woodbury_gate(&[a, circuit("b", &[good, invalid])], 1),
            KeepL2KFirst
        );
    }
}

#[test]
fn pivoted_numeric_reach_and_large_rank_density() -> Result<()> {
    let a = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let mut observer = WoodburyShadowTelemetry::default();
    let key = epoch_key(1.);
    // Either ordering forces an off-diagonal pivot. Both unit RHS together
    // have three nonzeros after forward substitution. Doubling A gives S=2I.
    let base = [0.0625, 1., 1., 0.0625];
    observer.observe(key, &a, &base, &[], None)?;
    let obs = observer.observe(key, &a, &base.map(|v| 2. * v), &[], epoch(2.).measurements)?;
    assert_eq!(obs.rho, Some(0.75));
    assert!((obs.spectrum.unwrap().condition_1 - 1.).abs() < 1e-14);
    assert!((obs.spectrum.unwrap().cluster_radius - 1.).abs() < 1e-14);
    assert_eq!(obs.epoch.measurements.unwrap().cost_ratio(), Some(0.5));
    assert_eq!(obs.epoch.beta, 0.5);
    assert_eq!(obs.epoch.flip_ratio(), Some(4. / 5.));

    let a = CscPattern {
        n: 33,
        col_ptr: (0..=33).collect(),
        row_idx: (0..33).collect(),
    };
    let key = epoch_key(2.);
    observer.observe(key, &a, &[1.; 33], &[], None)?;
    let mut values = [2.; 33];
    let obs = observer.observe(key, &a, &values, &[], None)?;
    assert_eq!(obs.rho, Some(1. / 33.));
    assert!(obs.spectrum.is_none());
    values[32] = 1.;
    let obs = observer.observe(key, &a, &values, &[], None)?;
    assert_eq!(obs.spectrum.unwrap().condition_1, 1.);
    assert_eq!(obs.step_beta, 32. / 33.);
    assert_eq!(obs.epoch.beta, (33. + 32.) / (3. * 33.));
    Ok(())
}
