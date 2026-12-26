//! Build this test at 405dff43 with --release --no-run and save the executable.
//! Set HB_BASELINE to its path for paired --ignored --nocapture measurements.
//! Compare the actual words from the local builds, including signed zeros.
use std::{env, f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    parse_netlist, AnalyticWaveform, Circuit, CircuitBuilder, Complex64 as Z, DeviceEval,
    EvalFlags, EvalPoint, HarmonicBalance, LocalStamp, Node, QpHarmonicBalance, QpLattice, Result,
    SensitivityTable, Source, GROUND,
};

const F: f64 = 1e6;
const F2: f64 = 1.05e6;
const ORDER: QpLattice = QpLattice::Diamond { order: 7 };
const READOUTS: &[usize] = &[1, 0, 3, 2, 4, 1, 5];
const K: usize = 15;

fn close(actual: Z, expected: Z) {
    assert!(
        (actual - expected).abs() < 1e-9,
        "{actual:?} vs {expected:?}"
    );
}

fn words(z: &Z) -> [u64; 2] {
    assert!(z.is_finite());
    [z.re.to_bits(), z.im.to_bits()]
}

fn qp_words(qp: &QpHarmonicBalance) -> Vec<u64> {
    let mut bits = qp.frequencies_hz.map(f64::to_bits).to_vec();
    bits.extend(qp.fft_size.map(|n| n as u64));
    bits.push(qp.truncation_defect.to_bits());
    bits.extend(qp.indices.iter().flat_map(|&(a, b)| [a as u64, b as u64]));
    bits.extend(qp.harmonics.iter().flatten().flat_map(words));
    bits
}

fn table_words(table: &SensitivityTable) -> Vec<u64> {
    let mut bits = Vec::new();
    for (name, value) in &table.parameters {
        bits.push(name.len() as u64);
        bits.extend(name.bytes().map(u64::from));
        bits.push(value.to_bits());
    }
    for p in &table.points {
        assert_eq!(p.derivatives.len(), table.parameters.len());
        bits.push(p.frequency_hz.unwrap().to_bits());
        bits.extend(words(&p.output));
        bits.extend(p.derivatives.iter().flat_map(words));
    }
    bits
}

// Loaded RC ladder with both depletion charge and exponential flow.
fn ladder(workers: usize, amplitude: f64, two_tone: bool) -> Result<Circuit> {
    loaded_ladder(workers, amplitude, two_tone, 0.9)
}

fn loaded_ladder(workers: usize, amplitude: f64, two_tone: bool, vj: f64) -> Result<Circuit> {
    let mut deck = format!("V1 n0 ref SIN(0.32 {amplitude} {F} 0 0 27)\n");
    if two_tone {
        deck.push_str("V2 ref 0 SIN(0 0.004 1.05meg 0 0 63)\n");
    } else {
        deck.push_str("V2 ref 0 0\n");
    }
    for j in 1..=6 {
        deck.push_str(&format!("R{j} n{} n{j} 75\nC{j} n{j} 0 27p\n", j - 1));
    }
    deck.push_str(&format!(
        "D1 n6 0 dm\n.model dm D(IS=2e-12 CJO=35p VJ={vj} M=0.4)"
    ));
    let c = parse_netlist(&deck)?;
    c.set_osdi_workers(workers);
    Ok(c)
}

struct Mixer([Node; 2]);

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
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        (row, col) == (1, 0)
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[1] = -p.x[0].powi(3);
        s.jf[2] = -3. * p.x[0].powi(2);
        EvalFlags::default()
    }
}

// Cubic mixing followed by eight buffered first-order sections. The two
// stored IM3 coefficients exercise opposite signs of physical frequency.
fn mixer(workers: usize) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let mut out = b.node("mix");
    for (hz, peak) in [(F, 0.5), (F2, 0.25)] {
        let tone = AnalyticWaveform::parse("sin", &[0., peak, hz, 0., 0., 90.], 1e-9, 1.)?;
        b.current(GROUND, input, Source::Analytic(tone));
    }
    b.resistor(input, GROUND, 1.);
    b.device(Box::new(Mixer([input, out])));
    b.resistor(out, GROUND, 1.);
    for _ in 0..8 {
        let next = b.private_node();
        b.vccs(GROUND, next, out, GROUND, 0.01);
        b.resistor(next, GROUND, 100.);
        b.capacitor(next, GROUND, 100e-12);
        out = next;
    }
    let c = b.build()?;
    c.set_osdi_workers(workers);
    Ok((c, out))
}

// Time only the public calls. Fresh circuits keep stability caches out of the samples.
fn solve(workers: usize) -> Result<([u128; 2], Vec<u64>)> {
    let (c, out) = mixer(workers)?;
    let start = Instant::now();
    let qp = c.harmonic_balance_qp(F, F2, ORDER)?;
    let qp_ns = start.elapsed().as_nanos();
    for (a, b, v) in [(2, -1, 0.5 * 0.5 * 0.25), (1, -2, 0.5 * 0.25 * 0.25)] {
        let hz = f64::from(a) * F + f64::from(b) * F2;
        let mut expected = Z::new(0.375 * v, 0.);
        for _ in 0..8 {
            expected = expected / Z::new(1., TAU * hz * 1e-8);
        }
        close(qp.coefficient(a, b, out).unwrap(), expected);
    }
    assert!(qp.truncation_defect < 1e-9);
    let mut bits = qp_words(&qp);

    let c = ladder(workers, 0.025, false)?;
    let output = (c.node("n6").unwrap(), GROUND);
    let orbit = c.harmonic_balance(F, K)?;
    let start = Instant::now();
    let table = c.hb_sensitivities(&orbit, READOUTS, output)?;
    let sensitivity_ns = start.elapsed().as_nanos();
    bits.extend(orbit.harmonics.iter().flatten().flat_map(words));
    bits.extend(table_words(&table));
    Ok(([qp_ns, sensitivity_ns], bits))
}

fn regression(workers: usize) -> Result<Vec<u64>> {
    let (_, mut bits) = solve(workers)?;
    let (c, out) = mixer(workers)?;
    let certified = c.certify_qp_im3(F, F2, QpLattice::Diamond { order: 3 }, (out, GROUND))?;
    bits.extend(qp_words(certified.orbit()));
    bits.extend(certified.im3()?.map(f64::to_bits));
    let diode = ladder(workers, 0.005, true)?;
    let qp = diode.harmonic_balance_qp(F, F2, ORDER)?;
    assert!(
        qp.coefficient(2, -1, diode.node("n6").unwrap())
            .unwrap()
            .abs()
            > 1e-14
    );
    bits.extend(qp_words(&qp));
    let f2 = F * std::f64::consts::SQRT_2;
    for peak in [0.003, 0.] {
        let c = parse_netlist(&format!(
            "I1 0 out SIN(0 0.002 {F})\nI2 0 out SIN(0 {peak} {f2})\nR1 out 0 100\nC1 out 0 1n"
        ))?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap();
        let grid = QpLattice::Box {
            k1_max: 4,
            k2_max: 2,
        };
        let qp = c.harmonic_balance_qp(F, f2, grid)?;
        for &(a, b) in &qp.indices {
            let (hz, current) = match (a, b) {
                (1, 0) => (F, 0.002),
                (0, 1) => (f2, peak),
                _ => (0., 0.),
            };
            let expected = Z::new(0., -0.5 * current) / Z::new(0.01, TAU * hz * 1e-9);
            close(qp.coefficient(a, b, out).unwrap(), expected);
            close(qp.coefficient(-a, -b, out).unwrap(), expected.conj());
        }
        bits.extend(qp_words(&qp));
    }

    let c = ladder(workers, 0.025, false)?;
    let out = c.node("n6").unwrap();
    let orbit = c.harmonic_balance(F, K)?;
    let batch = c.hb_sensitivities(&orbit, READOUTS, (out, GROUND))?;
    let amplitude = batch
        .parameters
        .iter()
        .position(|(name, _)| name == "v1.amplitude")
        .unwrap();
    let delta = 1e-6;
    let perturb = |step| ladder(workers, 0.025 + step, false)?.harmonic_balance(F, K);
    let (plus, minus) = (perturb(delta)?, perturb(-delta)?);
    let junction = batch
        .parameters
        .iter()
        .position(|(name, _)| name == "d1.vj")
        .unwrap();
    let dv = 1e-5;
    let vary = |step| loaded_ladder(workers, 0.025, false, 0.9 + step)?.harmonic_balance(F, K);
    let (hi, lo) = (vary(dv)?, vary(-dv)?);
    assert_eq!(batch.points.len(), READOUTS.len());
    for (&h, point) in READOUTS.iter().zip(&batch.points) {
        let single = c.hb_sensitivity(&orbit, h, (out, GROUND))?;
        let p = &single.points[0];
        assert_eq!(batch.parameters, single.parameters);
        assert_eq!(point.frequency_hz, Some(h as f64 * F));
        assert_eq!(words(&point.output), words(&p.output));
        assert!(point
            .derivatives
            .iter()
            .map(words)
            .eq(p.derivatives.iter().map(words)));
        let fd = (plus.harmonics[h][out.0] - minus.harmonics[h][out.0]) * (0.5 / delta);
        close(point.derivatives[amplitude], fd);
        let fd = (hi.harmonics[h][out.0] - lo.harmonics[h][out.0]) * (0.5 / dv);
        close(point.derivatives[junction], fd);
    }
    Ok(bits)
}

#[test]
fn qp_and_adjoint_zero_ulp() -> Result<()> {
    let reference = regression(1)?;
    if env::var_os("HB_DUMP_WORDS").is_some() {
        println!("HB_WORDS {reference:x?}");
    }
    for workers in [4, 8] {
        assert_eq!(reference, regression(workers)?, "{workers}T");
    }
    if let Some(base) = env::var_os("HB_BASELINE") {
        let child = Command::new(base)
            .args(["--exact", "qp_and_adjoint_zero_ulp", "--nocapture"])
            .env_remove("HB_BASELINE")
            .env("HB_DUMP_WORDS", "1")
            .output()
            .unwrap();
        assert!(
            child.status.success(),
            "{}",
            String::from_utf8_lossy(&child.stderr)
        );
        let text = String::from_utf8(child.stdout).unwrap();
        let saved = text
            .split_once("HB_WORDS ")
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap();
        assert_eq!(saved, format!("{reference:x?}"));
    }
    Ok(())
}

#[test]
fn rejects_bad_tones_orders_and_sensitivities() -> Result<()> {
    let c = ladder(1, 0.025, false)?;
    for f2 in [0., -1., f64::NAN, f64::INFINITY, F, F.next_up(), 2. * F] {
        assert!(c.harmonic_balance_qp(F, f2, ORDER).is_err());
    }
    for grid in [
        QpLattice::Diamond { order: 0 },
        QpLattice::Box {
            k1_max: 1,
            k2_max: 0,
        },
    ] {
        assert!(c.harmonic_balance_qp(F, F2, grid).is_err());
    }
    assert!(c.harmonic_balance(F, 0).is_err());
    let node = c.node("n6").unwrap();
    let out = (node, GROUND);
    let mut hb = c.harmonic_balance(F, K)?;
    assert!(c
        .hb_mismatch(&hb, &[1], out, &[], &[[(0, 1.)]], None)
        .is_err());
    for hs in [&[][..], &[usize::MAX]] {
        assert!(c.hb_sensitivities(&hb, hs, out).is_err());
    }
    hb.harmonics[1][node.0].im = f64::NAN;
    assert!(c.hb_sensitivity(&hb, 1, out).is_err());
    hb.harmonics.truncate(1);
    assert!(c.hb_sensitivity(&hb, 0, out).is_err());
    hb.harmonics.clear();
    assert!(c.hb_sensitivity(&hb, 0, out).is_err());

    // A capacitor alone leaves the DC band singular.
    let floating = parse_netlist("I1 0 a SIN(0 1 1)\nC1 a 0 1")?;
    let orbit = HarmonicBalance {
        frequency_hz: 1.,
        fft_size: 16,
        harmonics: vec![vec![Z::default()]; 2],
    };
    assert!(floating
        .hb_sensitivity(&orbit, 1, (floating.node("a").unwrap(), GROUND))
        .is_err());

    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    b.resistor(a, GROUND, 10.);
    b.current(
        GROUND,
        a,
        Source::Analytic(AnalyticWaveform::parse("sin", &[0., 1., 1.], 1e-6, 1.)?),
    );
    let unnamed = b.build()?;
    let hb = unnamed.harmonic_balance(1., 1)?;
    let err = unnamed.hb_sensitivity(&hb, 1, (a, GROUND)).unwrap_err();
    assert!(err.to_string().contains("no supported named"));
    Ok(())
}

fn sample(exe: &Path, workers: usize) -> ([u128; 2], String) {
    let child = Command::new(exe)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("HB_SAMPLE_WORKERS", workers.to_string())
        .output()
        .unwrap();
    assert!(
        child.status.success(),
        "{}",
        String::from_utf8_lossy(&child.stderr)
    );
    let text = String::from_utf8(child.stdout).unwrap();
    let line = text
        .split_once("HB_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let mut fields = line.splitn(3, ' ');
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (times, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release() -> Result<()> {
    const RUNS: usize = 3;
    if let Ok(value) = env::var("HB_SAMPLE_WORKERS") {
        let workers = value.parse().unwrap();
        let (_, reference) = solve(workers)?;
        let mut ns = [0; 2];
        for _ in 0..RUNS {
            let (times, actual) = solve(workers)?;
            assert_eq!(reference, actual);
            for i in 0..2 {
                ns[i] += times[i];
            }
        }
        println!("HB_SAMPLE {} {} {reference:x?}", ns[0], ns[1]);
        return Ok(());
    }
    let current = env::current_exe().unwrap();
    let baseline = env::var_os("HB_BASELINE");
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut pairs = [Vec::new(), Vec::new()];
        for round in 0..7 {
            let Some(base) = &baseline else {
                let (ns, _) = sample(&current, workers);
                println!("{workers}T {RUNS} calls {ns:?} ns");
                break;
            };
            let mut runs = [Path::new(base), &current];
            if round % 2 == 1 {
                runs.reverse();
            }
            let mut pair = runs.map(|exe| {
                let (ns, bits) = sample(exe, workers);
                assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
                ns
            });
            if round % 2 == 1 {
                pair.reverse();
            }
            for (i, times) in pairs.iter_mut().enumerate() {
                times.push((pair[0][i], pair[1][i]));
            }
        }
        for (name, mut times) in ["QP", "HB sensitivity"].into_iter().zip(pairs) {
            if times.is_empty() {
                continue;
            }
            let ratio = |&(a, b): &(u128, u128)| a as f64 / b as f64;
            times.sort_by(|a, b| ratio(a).total_cmp(&ratio(b)));
            let pair = times[times.len() / 2];
            let ms = |ns: u128| ns as f64 / 1e6 / RUNS as f64;
            println!(
                "{name} {workers}T median speedup of 7 pairs: {:.6} -> {:.6} ms/call, {:.3}x",
                ms(pair.0),
                ms(pair.1),
                ratio(&pair)
            );
        }
    }
    Ok(())
}
