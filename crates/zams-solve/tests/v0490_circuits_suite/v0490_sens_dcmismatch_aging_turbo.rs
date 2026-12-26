//! Build this same target with --release --no-run on 405dff43 and save the test
//! executable. Set DC_AGING_BASELINE to its path on the same host, then run
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_circuits_suite -- v0490_sens_dcmismatch_aging_turbo:: --ignored --nocapture
//! The two executables exchange raw floating-point words, with no libm-specific golden data.

use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    aging::{BtiRecovery, Damage, HciLuckyElectron, StressLaw, ThermalHistory},
    linear::Backend,
    parse_netlist, Circuit, CircuitBuilder, DcMismatch, DcMismatchAxis, DcMismatchParameter,
    DenseStep, Method, Mos1, MosType, Node, Result, Source, GROUND,
};

type Axis = DcMismatchAxis<DcMismatchParameter>;

fn axis(name: &str, sigma: f64) -> Axis {
    Axis {
        parameter: DcMismatchParameter::Primitive(name.into()),
        sigma,
    }
}

// Drain current of a complementary bank. Alternate orientation and sweep W/L.
// Pelgrom coefficients are in card units times metres.
fn bank(n: usize, workers: usize, delta: (usize, f64)) -> Result<(Circuit, Node, Vec<Axis>)> {
    let mut b = CircuitBuilder::new();
    let [rail, gate, drain] = ["rail", "gate", "drain"].map(|name| b.node(name));
    b.voltage(rail, GROUND, Source::Dc(1.8));
    b.voltage(gate, GROUND, Source::Dc(0.94));
    let out = b.voltage(drain, GROUND, Source::Dc(0.82));
    let mut axes = Vec::new();
    for i in 0..n {
        let (kind, source, sign) = if i % 2 == 0 {
            (MosType::Nmos, GROUND, 1.)
        } else {
            (MosType::Pmos, rail, -1.)
        };
        let (d, s) = if i % 4 < 2 {
            (drain, source)
        } else {
            (source, drain)
        };
        let mut m = Mos1::new(kind, d, gate, s, source);
        m.w = (4 + i % 9) as f64 * 1e-6;
        m.l = (1 + i % 3) as f64 * 0.5e-6;
        m.vth = if i % 7 == 0 { 0.08 } else { 0.41 };
        if delta.0 == 2 * i {
            m.vth += sign * delta.1;
        }
        if delta.0 == 2 * i + 1 {
            m.kp += delta.1;
        }
        let area = m.w.sqrt() * m.l.sqrt();
        b.named_mos1(&format!("X.M{i}"), m);
        axes.push(axis(&format!("x.m{i}.VTH0"), 3e-9 / area));
        axes.push(axis(&format!("x.m{i}.kp"), 2e-12 / area));
    }
    let c = b.build()?;
    c.set_osdi_workers(workers);
    Ok((c, out, axes))
}

fn words(dc: &DcMismatch) -> Vec<u64> {
    [dc.output, dc.variance]
        .into_iter()
        .chain(
            dc.axes
                .iter()
                .flat_map(|p| [p.nominal, p.derivative, p.sensitivity, p.contribution]),
        )
        .map(f64::to_bits)
        .collect()
}

fn blocks(n: usize) -> Vec<Vec<f64>> {
    let mut r = vec![vec![0.; n]; n];
    for (i, row) in r.iter_mut().enumerate() {
        row[i] = 1.;
        row[i ^ 1] = if i % 4 < 2 { 0.375 } else { -0.5 };
    }
    r
}

fn law(hci: bool) -> StressLaw {
    StressLaw {
        a: 0.2,
        ea_ev: 0.025,
        gamma_per_v: 1.1,
        n: 0.5,
        voltage_v: [0., 2.],
        temperature_k: [250., 400.],
        current_a: hci.then_some([0., 0.1]),
    }
}

fn recovery() -> BtiRecovery {
    BtiRecovery {
        recovery_fraction: 0.4,
        recovery_beta: 2.,
        vth_stress_threshold_v: 0.5,
    }
}

fn lucky() -> HciLuckyElectron {
    HciLuckyElectron {
        a: 1.5,
        ea_ev: -0.02,
        b_field_v: 0.3,
        vdsat_v: 0.45,
        m_current: 1.25,
        n: 0.4,
        vds_v: [0., 2.],
        temperature_k: [250., 400.],
        current_a: [0., 0.1],
    }
}

fn trajectory(count: usize, phase: usize) -> (Vec<DenseStep>, ThermalHistory) {
    let x = |t: f64| {
        let a = (t + phase as f64) * 0.37;
        [
            0.87 + 0.61 * a.sin(),
            -0.01 + 0.003 * a.cos(),
            0.13 + 0.05 * a.sin(),
            8. + a.cos(),
        ]
    };
    let steps = (0..count)
        .map(|i| {
            let t = i as f64;
            DenseStep {
                start: t,
                end: t + 1.,
                middle: 0.6,
                first: x(t).into(),
                stage: x(t + 0.6).into(),
                last: x(t + 1.).into(),
                method: Method::TrBdf2,
            }
        })
        .collect();
    let samples = (0..=2 * count)
        .map(|i| {
            let t = i as f64 * 0.5;
            (t, 300. + x(t)[3])
        })
        .collect();
    (steps, ThermalHistory::Kelvin(samples))
}

fn age(steps: &[DenseStep], history: &ThermalHistory) -> Result<[u64; 8]> {
    let (bti, hci, le, rec) = (law(false), law(true), lucky(), recovery());
    let v = (Node(0), Node(2));
    let i = (Node(1), GROUND);
    let [mut a, mut b, mut c] = std::array::from_fn(|_| Damage::default());
    for step in steps {
        a.accept_bti(step, &bti, &rec, history, v)?;
        b.accept(step, &hci, history, v, Some(i))?;
        c.accept_lucky(step, &le, history, v, i)?;
    }
    let (da, sa) = a.lifetime_bti(1e6, bti.n, &rec)?;
    let (db, sb) = b.lifetime(1e6, hci.n)?;
    let (dc, sc) = c.lifetime(1e6, le.n)?;
    Ok([da, sa, a.stress_duty(), db, sb, dc, sc, c.stress_duty()].map(f64::to_bits))
}

const DIE: ThermalHistory = ThermalHistory::Die {
    rise: Node(3),
    ambient_k: 300.,
};

fn checked_bank(workers: usize, phase: usize) -> Result<Vec<u64>> {
    let (c, out, mut axes) = bank(16, workers, (phase * 2, phase as f64 * 0.01))?;
    // Include two independent draws for the same KP, and both geometry axes.
    axes.extend([
        axis("X.M5.lambda", 0.001),
        axis("x.m1.kp", 2e-6),
        axis("x.m9.w", 1e-8),
        axis("x.m9.l", 1e-9),
    ]);
    let probe = (out, GROUND);
    let dc = c.dc_mismatch(probe, &axes, None, &Backend::Sparse)?;
    let table = c.dc_sensitivity(probe, &Backend::Sparse)?;
    assert_eq!(dc.output.to_bits(), table.points[0].output.re.to_bits());
    let mut variance = 0.;
    for (axis, pt) in axes.iter().zip(&dc.axes) {
        let DcMismatchParameter::Primitive(name) = &axis.parameter else {
            unreachable!()
        };
        let j = table
            .parameters
            .iter()
            .position(|(key, _)| name.eq_ignore_ascii_case(key))
            .unwrap();
        let d = table.points[0].derivatives[j].re;
        let s = 0. + axis.sigma * d;
        assert_eq!(
            [pt.nominal, pt.derivative, pt.sensitivity, pt.contribution].map(f64::to_bits),
            [table.parameters[j].1, d, s, s * s].map(f64::to_bits)
        );
        variance += s * s;
    }
    assert_eq!(dc.variance.to_bits(), variance.to_bits());
    let mut bits = words(&dc);
    let r = blocks(axes.len());
    let correlated = c.dc_mismatch(probe, &axes, Some(&r), &Backend::Sparse)?;
    let mut expected = 0.;
    for (i, a) in correlated.axes.iter().enumerate() {
        let term = a.sensitivity * (a.sensitivity + r[i][i ^ 1] * dc.axes[i ^ 1].sensitivity);
        close(a.contribution, term);
        expected += term;
    }
    close(correlated.variance, expected);
    bits.extend(words(&correlated));
    Ok(bits)
}

// The extra knot after the step exercises ordinary interpolation even for a
// held bias. All three histories must give identical quadrature roundoff.
fn held_bias(phase: usize) -> Result<[u64; 8]> {
    let x = [
        0.35 + phase as f64 * 0.15,
        if phase == 4 { 0. } else { -0.01 },
        0.1,
        8.,
    ];
    let steps = [DenseStep {
        start: 0.,
        end: 1.,
        middle: 0.6,
        first: x.into(),
        stage: x.into(),
        last: x.into(),
        method: Method::TrBdf2,
    }];
    let reference = age(
        &steps,
        &ThermalHistory::Kelvin(vec![(0., 308.), (1., 308.), (2., 308.)]),
    )?;
    assert_eq!(
        reference,
        age(
            &steps,
            &ThermalHistory::Kelvin(vec![(0., 308.), (1., 308.)])
        )?
    );
    assert_eq!(reference, age(&steps, &DIE)?);
    Ok(reference)
}

// Keep each history chronological. Assign the same eight independent DC
// and stress cases to real worker threads and join in case order.
fn run(workers: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    std::thread::scope(|scope| -> Result<()> {
        let jobs: Vec<_> = (0..workers)
            .map(|j| {
                scope.spawn(move || -> Result<Vec<u64>> {
                    let mut results = Vec::new();
                    for phase in j * 8 / workers..(j + 1) * 8 / workers {
                        results.extend(checked_bank(workers, phase)?);
                        let (steps, thermal) = trajectory(36, phase);
                        results.extend(age(&steps, &thermal)?);
                        results.extend(age(&steps, &DIE)?);
                        results.extend(held_bias(phase)?);
                    }
                    Ok(results)
                })
            })
            .collect();
        for job in jobs {
            bits.extend(job.join().unwrap()?);
        }
        Ok(())
    })?;
    Ok(bits)
}

fn close(got: f64, expected: f64) {
    let error = ((got - expected) / expected).abs();
    assert!(
        error < 1e-9,
        "{got:e} vs {expected:e}, relative error {error:e}"
    );
}

#[test]
fn pelgrom_and_aging_zero_ulp() -> Result<()> {
    let reference = run(1)?;
    for workers in [4, 8] {
        assert_eq!(reference, run(workers)?, "{workers}T");
    }
    // Both signs of VTO, KP, reverse operation and the linear region.
    let (c, out, axes) = bank(4, 1, (0, 0.))?;
    let dc = c.dc_mismatch((out, GROUND), &axes, None, &Backend::Sparse)?;
    for (j, a) in dc.axes.iter().enumerate() {
        let solve = |delta| -> Result<f64> {
            let (mut c, out, _) = bank(4, 1, (j, delta))?;
            Ok(c.operating_point(None, None, &Backend::Sparse)?[out.0])
        };
        let h = if j % 2 == 0 { 1e-4 } else { 1e-6 };
        close(a.derivative, (solve(h)? - solve(-h)?) / (2. * h));
    }
    let empty = CircuitBuilder::new().build()?;
    assert!(empty
        .dc_mismatch::<DcMismatchParameter>((GROUND, GROUND), &[], None, &Backend::Sparse)
        .is_err());
    assert!(empty
        .dc_mismatch(
            (GROUND, GROUND),
            &[axis("M1.vth0", 0.)],
            None,
            &Backend::Sparse
        )
        .is_err());
    let div = parse_netlist("V1 in 0 2\nRtop in mid 1024\nRbot mid 0 1024")?;
    let pair = (div.node("mid").unwrap(), GROUND);
    let check = |sigma| {
        div.dc_mismatch(
            pair,
            &[
                axis("Rtop", sigma),
                axis("rBoT", sigma),
                axis("RTOP", sigma),
            ],
            None,
            &Backend::Sparse,
        )
    };
    for sigma in [-1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(check(sigma).is_err());
    }
    for sigma in [0., -0., 1.] {
        let dc = check(sigma)?;
        assert_eq!(dc.axes[0].derivative, -1. / 2048.);
        assert_eq!(dc.axes[1].derivative, 1. / 2048.);
        assert_eq!(dc.axes[2].derivative, dc.axes[0].derivative);
        assert!(dc.axes.iter().all(|a| a.contribution == dc.variance / 3.));
    }
    let cancel = div.dc_mismatch(
        pair,
        &[axis("rtop", 1.), axis("rbot", 1.)],
        Some(&[vec![1.; 2], vec![1.; 2]]),
        &Backend::Sparse,
    )?;
    assert_eq!(cancel.variance, 0.);
    assert!(cancel.axes.iter().all(|a| a.contribution == 0.));

    let mut step = DenseStep {
        start: 0.,
        end: 1.,
        middle: 0.5,
        first: [0., -0.01].into(),
        stage: vec![0.5, -0.01],
        last: [1., -0.01].into(),
        method: Method::TrBdf2,
    };
    let temp = ThermalHistory::Kelvin(vec![(0., 300.), (1., 300.)]);
    let (v, i) = ((Node(0), GROUND), (Node(1), GROUND));
    let (bti, hci, le, rec) = (law(false), law(true), lucky(), recovery());
    let mut d = Damage::default();
    assert!(d.lifetime(1., bti.n).is_err());
    let die = ThermalHistory::Die {
        rise: Node(1),
        ambient_k: 300.,
    };
    for t in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        step.end = t;
        assert!(d.accept_bti(&step, &bti, &rec, &die, v).is_err());
        assert_eq!(d.stress_duty(), 0.);
    }
    // An overflowing dose or a bad stencil must not consume the interval.
    step.end = f64::MAX;
    let large = StressLaw {
        a: 10.,
        ..law(false)
    };
    assert!(d.accept(&step, &large, &die, v, None).is_err());
    step.end = 1.;
    for middle in [0., 1., -1., f64::NAN, f64::INFINITY] {
        step.middle = middle;
        assert!(d.accept(&step, &bti, &temp, v, None).is_err());
    }
    step.middle = 0.5;
    let broken = DenseStep {
        stage: vec![],
        ..step.clone()
    };
    assert!(d.accept(&broken, &bti, &temp, v, None).is_err());
    for a in [0., -1., f64::NAN, f64::INFINITY] {
        let invalid = StressLaw { a, ..law(true) };
        assert!(d.accept(&step, &invalid, &temp, v, Some(i)).is_err());
    }
    d.accept_bti(&step, &bti, &rec, &temp, v)?;
    assert_eq!(d.stress_duty(), 0.5);
    let kt = 8.617333262145e-5 * 300.;
    let beta = bti.gamma_per_v / bti.n;
    let integral = (bti.a * (-bti.ea_ev / kt).exp()).powf(1. / bti.n)
        * (beta.exp() - (0.5 * beta).exp())
        / beta;
    let (dose, shift) = d.lifetime_bti(4., bti.n, &rec)?;
    close(dose, 4. * integral);
    close(shift, (4. * integral).sqrt() * 0.9);
    for t in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(d.lifetime(t, 0.5).is_err());
    }
    step.first = step.last.clone();
    step.stage[0] = 1.;
    let mut d = Damage::default();
    d.accept(&step, &hci, &temp, v, Some(i))?;
    close(
        d.lifetime(4., hci.n)?.1,
        hci.a * 0.01 * (hci.gamma_per_v - hci.ea_ev / kt).exp() * 4f64.powf(hci.n),
    );
    let mut d = Damage::default();
    d.accept_lucky(&step, &le, &temp, v, i)?;
    let rate = le.a
        * 0.01_f64.powf(le.m_current)
        * (-le.b_field_v / (1. - le.vdsat_v) - le.ea_ev / kt).exp();
    close(d.lifetime(4., le.n)?.1, (4. * rate).powf(le.n));
    Ok(())
}

const CASES: [&str; 4] = [
    "dc independent",
    "dc correlated",
    "aging Kelvin",
    "aging die",
];

fn measure() -> Result<([u128; 4], Vec<u64>)> {
    let mut bits = run(1)?;
    for workers in [4, 8] {
        assert_eq!(bits, run(workers)?);
    }
    let mut times = [0; 4];
    for (j, n, count) in [(0, 256, 32), (1, 64, 8)] {
        let (c, out, axes) = bank(n, 1, (0, 0.))?;
        let r = (j == 1).then(|| blocks(axes.len()));
        let solve = || c.dc_mismatch((out, GROUND), &axes, r.as_deref(), &Backend::Sparse);
        bits.extend(words(&solve()?));
        let start = Instant::now();
        for _ in 0..count {
            black_box(solve()?);
        }
        times[j] = start.elapsed().as_nanos();
    }
    let (steps, kelvin) = trajectory(2048, 0);
    for (j, history) in [(2, &kelvin), (3, &DIE)] {
        bits.extend(age(&steps, history)?);
        let start = Instant::now();
        for _ in 0..3 {
            black_box(age(&steps, history)?);
        }
        times[j] = start.elapsed().as_nanos();
    }
    Ok((times, bits))
}

fn sample(exe: &Path) -> ([u128; 4], String) {
    let out = Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_sens_dcmismatch_aging_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .env("DC_AGING_BASELINE", "")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let mut fields = stdout
        .split_once("SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .split_whitespace();
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (times, fields.next().unwrap().to_string())
}

#[test]
#[ignore = "paired release benchmark under flock -x /tmp/zams-bench.lock"]
fn paired_release_benchmark() -> Result<()> {
    let Some(base) = std::env::var_os("DC_AGING_BASELINE") else {
        let (times, _) = measure()?;
        for (name, ns) in CASES.into_iter().zip(times) {
            println!(
                "{name} {:.6} ms (set DC_AGING_BASELINE to compare)",
                ns as f64 / 1e6
            );
        }
        return Ok(());
    };
    if base.is_empty() {
        let ([a, b, c, d], bits) = measure()?;
        let data: String = bits.iter().map(|x| format!("{x:016x}")).collect();
        println!("SAMPLE {a} {b} {c} {d} {data}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let mut pairs: [Vec<_>; 4] = std::array::from_fn(|_| Vec::new());
    for round in 0..7 {
        let before = || sample(Path::new(&base));
        let after = || sample(&current);
        let (a, b) = if round % 2 == 0 {
            (before(), after())
        } else {
            let b = after();
            (before(), b)
        };
        assert_eq!(a.1.len(), b.1.len());
        for offset in (0..a.1.len()).step_by(16) {
            let word = offset..offset + 16;
            assert_eq!(
                &a.1[word.clone()],
                &b.1[word],
                "round {round}, word {}",
                offset / 16
            );
        }
        for (j, rows) in pairs.iter_mut().enumerate() {
            rows.push((a.0[j], b.0[j], a.0[j] as f64 / b.0[j] as f64));
        }
    }
    for (name, mut rows) in CASES.into_iter().zip(pairs) {
        rows.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (base, new, speedup) = rows[rows.len() / 2];
        println!(
            "{name} median of 7 pairs {base_ms:.6} ms -> {new_ms:.6} ms ({speedup:.3}×)",
            base_ms = base as f64 / 1e6,
            new_ms = new as f64 / 1e6
        );
    }
    Ok(())
}
