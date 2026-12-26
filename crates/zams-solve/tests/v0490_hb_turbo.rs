//! Build this target in release mode against 106c1645 first and save the test
//! executable. With HB_BASELINE set to its path, run the candidate with
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
//!     -p zams-solve --test v0490_hb_turbo -- --ignored --nocapture

use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    AnalyticWaveform, Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, DeviceEval, EvalFlags,
    EvalPoint, HbInputDiagnostic, HbNewtonDiagnostic, HbNewtonFailure, LocalStamp, Node, QpLattice,
    Result, Source, GROUND,
};

const LO: f64 = 1e9;
const RF: f64 = 1.05e9;
const MIX: QpLattice = QpLattice::Box {
    k1_max: 15,
    k2_max: 3,
};

#[derive(Clone, Copy, Debug)]
enum Case {
    Pa31,
    Lna15,
    Mixer,
}
const CASES: [Case; 3] = [Case::Pa31, Case::Lna15, Case::Mixer];

fn sine(dc: f64, peak: f64, hz: f64) -> Result<Source> {
    AnalyticWaveform::parse("sin", &[dc, peak, hz], 1e-12, 1.).map(Source::Analytic)
}

fn circuit(case: Case, workers: usize) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    match case {
        Case::Mixer => {
            // Balanced pair with opposite LO voltages and differential RF current.
            let ports = [b.node("p"), b.node("n")];
            for (p, sign) in ports.into_iter().zip([1., -1.]) {
                let drive = b.private_node();
                b.voltage(drive, GROUND, sine(0.35, sign * 0.04, LO)?);
                b.resistor(drive, p, 50.);
                b.diode(p, out, 1e-9, 0.026);
            }
            b.current(ports[0], ports[1], sine(0., 1e-5, RF)?);
            b.resistor(out, GROUND, 100.);
            b.capacitor(out, GROUND, 2e-12);
        }
        Case::Pa31 | Case::Lna15 => {
            let pa = matches!(case, Case::Pa31);
            let [rail, drive, base] = ["rail", "drive", "base"].map(|s| b.node(s));
            b.voltage(rail, GROUND, Source::Dc(2.5));
            b.voltage(
                drive,
                GROUND,
                sine(0.776, if pa { 0.07 } else { 0.003 }, LO)?,
            );
            b.resistor(drive, base, 50.);
            let mut model = BjtModel::default();
            for (key, value) in [
                ("is", 1e-16),
                ("bf", 130.),
                ("vaf", 60.),
                ("tf", 2e-12),
                ("cje", 65e-15),
                ("cjc", 25e-15),
                ("rb", 6.),
                ("rc", 2.),
            ] {
                model.set(key, value)?;
            }
            let cell = |b: &mut CircuitBuilder, c, base, e| -> Result<()> {
                let device = Bjt::with_prime_nodes(
                    BjtType::Npn,
                    [c, base, e, GROUND],
                    model,
                    300.15,
                    1.,
                    || b.private_node(),
                )?;
                b.bjt(device);
                Ok(())
            };
            // Four parallel output cells or a common-emitter / common-base cascode.
            let collector = b.private_node();
            for _ in 0..if pa { 4 } else { 1 } {
                let e = b.private_node();
                b.resistor(e, GROUND, if pa { 5. } else { 12. });
                cell(&mut b, collector, base, e)?;
            }
            if pa {
                b.resistor(rail, collector, 50.);
                b.resistor(collector, out, 0.3);
            } else {
                let bias = b.node("bias");
                b.voltage(bias, GROUND, Source::Dc(1.55));
                cell(&mut b, out, bias, collector)?;
                b.resistor(rail, out, 600.);
            }
            b.capacitor(out, GROUND, 250e-15);
        }
    }
    let c = b.build()?;
    c.set_osdi_workers(workers);
    Ok((c, out))
}

// Construct a fresh circuit to include cold stability checks. Time only the public solve.
fn solve(case: Case, workers: usize) -> Result<(u128, Vec<u64>)> {
    let (c, out) = circuit(case, workers)?;
    // Output baselines from 106c1645. Allow libm variation across platforms
    // (1 ppm in voltage, 1e-6 dB in level ratios). AC coefficients are half peak.
    let check_v = |name: &str, actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() <= 1e-6 * expected.abs(),
            "{case:?} {workers}T {name}: {actual} V, expected {expected} V"
        );
    };
    let check_db = |name: &str, ratio: f64, expected: f64| {
        let actual = 20. * ratio.log10();
        assert!(
            (actual - expected).abs() <= 1e-6,
            "{case:?} {workers}T {name}: {actual} dB, expected {expected} dB"
        );
    };
    let mut bits = Vec::new();
    let (ns, bands) = match case {
        Case::Mixer => {
            let start = Instant::now();
            let hb = c.harmonic_balance_qp(LO, RF, MIX)?;
            let ns = start.elapsed().as_nanos();
            assert_eq!(hb.fft_size, [64, 16]);
            assert_eq!(hb.harmonics.len(), 109);
            let peak = |a, b| 2. * hb.coefficient(a, b, out).unwrap().abs();
            let if_peak = peak(1, -1);
            check_v("DC", hb.harmonics[0][out.0].re, 0.0353601564);
            check_v("IF peak", if_peak, 9.67477082e-5);
            check_db("sum/IF", peak(1, 1) / if_peak, -4.57787814);
            check_db("2LO/IF", peak(2, 0) / if_peak, 27.98116168);
            assert!(hb.truncation_defect <= 1e-6);
            bits.extend(hb.frequencies_hz.map(f64::to_bits));
            bits.extend(hb.fft_size.map(|n| n as u64));
            bits.push(hb.truncation_defect.to_bits());
            for (a, b) in hb.indices {
                bits.extend([a as u64, b as u64]);
            }
            (ns, hb.harmonics)
        }
        Case::Pa31 | Case::Lna15 => {
            let (k, dc_v, peak_v, hd2_db, hd3_db) = if matches!(case, Case::Pa31) {
                (31, 2.18922463, 0.392055960, -11.71450084, -30.20461982)
            } else {
                (15, 2.05508237, 0.0263694450, -40.22406167, -96.41013805)
            };
            let start = Instant::now();
            let (hb, steps) = c.harmonic_balance_counted(LO, k)?;
            let ns = start.elapsed().as_nanos();
            assert_eq!(hb.harmonics.len(), k + 1);
            assert!(steps > 1);
            let peak = |h: usize| 2. * hb.harmonics[h][out.0].abs();
            let fundamental = peak(1);
            check_v("DC", hb.harmonics[0][out.0].re, dc_v);
            check_v("fundamental peak", fundamental, peak_v);
            check_db("HD2", peak(2) / fundamental, hd2_db);
            check_db("HD3", peak(3) / fundamental, hd3_db);
            bits.extend([hb.frequency_hz.to_bits(), hb.fft_size as u64, steps as u64]);
            (ns, hb.harmonics)
        }
    };
    for z in bands.iter().flatten() {
        assert!(z.is_finite());
        bits.extend([z.re.to_bits(), z.im.to_bits()]);
    }
    Ok((ns, bits))
}

// A finite, identically zero current with a broken off-bias derivative.
// The very first trial can satisfy KCL without ever factoring this slope.
struct InvalidSlope([Node; 1]);

impl DeviceEval for InvalidSlope {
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
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        if p.x[0] != 0. {
            s.jf[0] = f64::NAN;
        }
        EvalFlags::default()
    }
}

fn edge_cases(workers: usize) -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 50.);
    b.current(GROUND, p, sine(0., 0., LO)?);
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let reason = |err| HbInputDiagnostic::from_error(&err).unwrap();
    for k in [0, 32, usize::MAX] {
        assert_eq!(
            reason(c.harmonic_balance(LO, k).unwrap_err()),
            HbInputDiagnostic::InvalidHarmonics
        );
    }
    for order in [0, usize::MAX] {
        let lattice = QpLattice::Diamond { order };
        assert_eq!(
            reason(c.harmonic_balance_qp(LO, RF, lattice).unwrap_err()),
            HbInputDiagnostic::InvalidHarmonics
        );
    }
    assert_eq!(
        reason(c.harmonic_balance(LO, 31).unwrap_err()),
        HbInputDiagnostic::EmptyExcitation
    );
    assert_eq!(
        reason(c.harmonic_balance_qp(LO, RF, MIX).unwrap_err()),
        HbInputDiagnostic::EmptyExcitation
    );

    // K=31 includes an unforced, exactly singular LC block at 2*f0.
    let mut b = CircuitBuilder::new();
    let tank = b.node("tank");
    let f0 = 0.5 / TAU;
    b.inductor(tank, GROUND, 1.);
    b.capacitor(tank, GROUND, 1.);
    b.current(GROUND, tank, sine(0., 1., f0)?);
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let err = c.harmonic_balance(f0, 31).unwrap_err();
    assert!(
        err.to_string().contains("harmonic 2 preconditioner"),
        "{err}"
    );

    let mut b = CircuitBuilder::new();
    let p = b.node("junction");
    b.diode(p, GROUND, 1e-12, 0.025);
    b.current(GROUND, p, sine(0., 1e-3, LO)?);
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let error = c.harmonic_balance(LO, 15).unwrap_err();
    let d = HbNewtonDiagnostic::from_error(&error).unwrap();
    assert_eq!(d.reason, HbNewtonFailure::LineSearch);
    assert_eq!(d.iteration, 1);

    let mut b = CircuitBuilder::new();
    let p = b.node("bad_slope");
    b.voltage(p, GROUND, sine(0., 0.1, LO)?);
    b.device(Box::new(InvalidSlope([p])));
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let err = c.harmonic_balance(LO, 1).unwrap_err();
    assert!(
        err.to_string()
            .contains("non-finite harmonic balance Jacobian"),
        "{err}"
    );
    Ok(())
}

#[test]
fn hb_zero_ulp_and_edges() -> Result<()> {
    for case in CASES {
        let (_, reference) = solve(case, 1)?;
        // On the same build every output word must match the 1T solve exactly.
        for workers in [4, 8] {
            let (_, actual) = solve(case, workers)?;
            assert_eq!(actual.len(), reference.len());
            for (i, (a, b)) in actual.iter().zip(&reference).enumerate() {
                assert_eq!(a, b, "{case:?} {workers}T word {i}");
            }
        }
    }
    for workers in [1, 4, 8] {
        edge_cases(workers)?;
    }
    Ok(())
}

fn sample(binary: &Path, case: usize, workers: usize) -> (u128, String) {
    let run = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("HB_SAMPLE", format!("{case} {workers}"))
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let text = String::from_utf8(run.stdout).unwrap();
    let line = text.split_once("HB_NS ").unwrap().1.lines().next().unwrap();
    let (ns, words) = line.split_once(' ').unwrap();
    (ns.parse().unwrap(), words.into())
}

#[test]
#[ignore = "paired release benchmark against 106c1645"]
fn paired_release() -> Result<()> {
    if let Ok(request) = std::env::var("HB_SAMPLE") {
        let (i, workers) = request.split_once(' ').unwrap();
        let case = CASES[i.parse::<usize>().unwrap()];
        let workers = workers.parse().unwrap();
        let (_, reference) = solve(case, workers)?;
        let mut elapsed = 0;
        for _ in 0..3 {
            let (ns, words) = solve(case, workers)?;
            assert_eq!(words, reference);
            elapsed += ns;
        }
        println!("HB_NS {elapsed} {reference:x?}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let baseline =
        std::env::var_os("HB_BASELINE").expect("set HB_BASELINE to the 106c1645 test binary");
    for (i, case) in CASES.into_iter().enumerate() {
        let mut reference = None;
        for workers in [1, 4, 8] {
            let mut pairs = Vec::new();
            for k in 0..7 {
                let mut binaries = [Path::new(&baseline), &current];
                if k % 2 == 1 {
                    binaries.reverse();
                }
                let mut times = binaries.map(|exe| {
                    let (ns, bits) = sample(exe, i, workers);
                    assert_eq!(
                        &bits,
                        reference.get_or_insert_with(|| bits.clone()),
                        "{case:?} {workers}T"
                    );
                    ns
                });
                if k % 2 == 1 {
                    times.reverse();
                }
                let [before, after] = times;
                pairs.push((before as f64 / after as f64, before, after));
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            let (ratio, before, after) = pairs[pairs.len() / 2];
            println!("{case:?} {workers}T median of 7 pairs of 3 solves, 106c1645 {before} ns -> candidate {after} ns, {ratio:.3}x");
        }
    }
    Ok(())
}
