//! Build this same target with --release --no-run on 405dff43. Save its test
//! executable and set V0490_BASELINE to its absolute path for the paired run,
//! or save it as $CARGO_TARGET_DIR/release/v0490_adjoint_screening_breaks_ts64_405dff43.
//! Each pair measures projection + ranking, circuit build + successor queries,
//! and dense 64-port parsing + passivity, reciprocity and delay diagnostics.
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_adjoint_screening_breaks_ts64_turbo -- --ignored --nocapture

use std::{fmt::Write, hint::black_box, process::Command, time::Instant};
use zams_solve::{
    adjoint::{AdjointTape, RareEventGradient, RareEventScreen, TransientParameter, YieldLimit},
    api::Coupling,
    parse_netlist,
    passive::touchstone64::*,
    CircuitBuilder, Complex64 as C, Config, DcMismatchDerivative, Logic, PulseWaveform, Simulator,
    Source, SsL2e, GROUND,
};

fn ranked(screen: &RareEventScreen, bits: &mut Vec<u64>) {
    let mut draws: Vec<_> = screen.sensitivities().iter().copied().enumerate().collect();
    let sigma = draws.iter().fold(0_f64, |norm, &(_, s)| norm.hypot(s));
    assert_eq!(screen.sigma().to_bits(), sigma.to_bits());
    bits.extend([screen.nominal(), sigma].map(f64::to_bits));
    draws.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    for k in [0, 1, 2, 7, 32, draws.len() / 2, draws.len() - 1, usize::MAX] {
        let actual = screen.ranked_draws(k);
        assert_eq!(actual.len(), k.min(draws.len()));
        for ((i, x), &(j, y)) in actual.into_iter().zip(&draws) {
            assert_eq!((i, x.to_bits()), (j, y.to_bits()));
            bits.extend([i as u64, x.to_bits()]);
        }
    }
}

fn screening(workers: usize) -> Vec<u64> {
    let c =
        parse_netlist("* RC\nV1 in 0 DC 2\nR1 in out 1k\nR2 out 0 2k\nC1 out 0 1p\n.end").unwrap();
    let out = c.node("out").unwrap().0;
    let config = Config {
        adaptive: false,
        initial_step: 1e-10,
        max_step: 1e-10,
        osdi_workers: workers,
        ..Config::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true).unwrap();
    let tape = AdjointTape::record(&mut sim, 5e-10).unwrap();
    let mut w: Vec<_> = tape.samples().map(|(_, x)| vec![0.; x.len()]).collect();
    w.last_mut().unwrap()[out] = 1.;
    let params: Vec<_> = ["r1", "r2", "v1"]
        .into_iter()
        .cycle()
        .take(48)
        .map(|name| TransientParameter::Primitive(name.into()))
        .collect();
    let gradient = tape.rare_event_gradient(&w, &params, workers).unwrap();
    let mut draws = vec![
        vec![],
        vec![(2, -0.)],
        vec![(2, 1e16), (2, 0.125), (2, -1e16)],
    ];
    draws.extend((0..513).map(|i| vec![(i % 48, (i % 17) as f64 - 8.)]));
    let screen = tape
        .rare_event_screen(&w, &params, &draws, workers)
        .unwrap();
    let projected = gradient.project(&draws).unwrap();
    for ((draw, &s), &p) in draws
        .iter()
        .zip(screen.sensitivities())
        .zip(projected.sensitivities())
    {
        // Original compensated projection, including the empty column's -0.
        let (mut sum, mut low) = (-0., 0.);
        for &(i, load) in draw {
            let term = load * gradient.parameters()[i].derivative;
            let next = sum + term;
            let bb = next - sum;
            low += (sum - (next - bb)) + (term - bb);
            sum = next;
        }
        let expected = if low == 0. { sum } else { sum + low };
        assert_eq!(s.to_bits(), expected.to_bits());
        assert_eq!(p.to_bits(), expected.to_bits());
    }
    let mut bits = Vec::new();
    ranked(&screen, &mut bits);
    let limit = screen.nominal() + 3. * screen.sigma();
    let y = screen.estimate_yield(YieldLimit::Upper(limit)).unwrap();
    let b = screen.boundary(limit).unwrap();
    bits.extend(
        [
            y.margin_sigma,
            y.yield_probability,
            y.failure_probability,
            b.signed_sigma,
        ]
        .into_iter()
        .chain(b.shift)
        .map(f64::to_bits),
    );
    for v in [
        vec![1.; 301],
        (0..256).map(|i| i as f64).collect(),
        vec![1e-300, -1e-300, 1e300, -1e300, -0., 0., -0., 0.],
    ] {
        ranked(&RareEventScreen::new(0., v).unwrap(), &mut bits);
    }
    assert!(tape.rare_event_screen(&w, &params, &draws, 0).is_err());
    assert!(gradient.project(&[[(48, 0.)]]).is_err());
    assert!(gradient.project(&[[(0, f64::NAN)]]).is_err());
    bits
}

fn ramps(count: usize) -> CircuitBuilder {
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    b.resistor(pad, GROUND, 100.);
    for i in 0..count {
        let mut d = SsL2e::new(GROUND, pad, GROUND, 1e3, Coupling::Pin4);
        d.transition = if i % 4 == 0 { 0. } else { 0.25 };
        d.drive(((i * 7919) % 4096) as f64, Logic::High, 6, 6);
        b.l2e(d);
    }
    b
}

fn breaks(n: usize, bits: &mut Vec<u64>) {
    let mut c = ramps(n).build().unwrap();
    let times = [
        -0.,
        0.,
        0.,
        1.,
        f64::NAN,
        f64::NEG_INFINITY,
        f64::INFINITY,
        4.,
    ];
    for step in 0..24 {
        if n > 0 {
            let d = c.driver_mut(step % n);
            d.drive(times[step % times.len()], Logic::Low, 6, 6);
            d.transition = [0., 0.5, f64::INFINITY, f64::NAN][step / 3 % 4];
        }
        let endpoints: Vec<_> = (0..n).flat_map(|i| c.driver(i).breakpoints()).collect();
        for t in times
            .into_iter()
            .chain([-1., 1_f64.next_down(), 1_f64.next_up(), 4095.])
        {
            let expected = endpoints
                .iter()
                .copied()
                .filter(|&v| v > t)
                .min_by(f64::total_cmp);
            let actual = c.next_break(t).map(f64::to_bits);
            assert_eq!(actual, expected.map(f64::to_bits));
            bits.extend([u64::from(actual.is_some()), actual.unwrap_or_default()]);
        }
    }
}

fn clock_edges() {
    for period in [0., -1., f64::NAN, f64::INFINITY, 1.] {
        let mut b = ramps(1);
        let clk = b.node("clk");
        b.voltage(
            clk,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.,
                delay: 0.,
                rise: 0.25,
                fall: 0.25,
                width: 0.25,
                period,
            }),
        );
        b.current(
            clk,
            GROUND,
            Source::Pwl(vec![(0., 0.), (0.25, 0.), (0.25, 1.), (1., 0.)]),
        );
        if period == 1. {
            let c = b.build().unwrap();
            for i in 0..32 {
                let t = f64::from(i) * 0.25;
                assert_eq!(c.next_break(t.next_down()), Some(t));
                assert_eq!(c.next_break(t), Some(t + 0.25));
            }
        } else {
            assert!(b.build().is_err());
        }
    }
}

// Keep the release's scalar Gram product and two-sided Jacobi updates here.
// The reference uses the target's own hypot and sqrt, including at 64 ports.
fn reference_gain(s: &[C], n: usize) -> f64 {
    // Normalize before forming the Gram matrix to protect extreme finite inputs.
    let scale = s
        .iter()
        .fold(0f64, |m, z| m.max(z.re.abs()).max(z.im.abs()));
    if scale == 0. {
        return 0.;
    }
    let a: Vec<_> = s
        .iter()
        .map(|z| C::new(z.re / scale, z.im / scale))
        .collect();
    let mut h = vec![C::default(); n * n];
    let mut peak = 0f64;
    for p in 0..n {
        for q in p..n {
            let mut sum = C::default();
            for row in a.chunks_exact(n) {
                sum += row[p].conj() * row[q];
            }
            h[p * n + q] = sum;
            h[q * n + p] = sum.conj();
        }
        peak = peak.max(h[p * n + p].re);
    }
    let threshold = f64::EPSILON * peak;
    for _ in 0..64 {
        let mut changed = false;
        for p in 0..n {
            for q in p + 1..n {
                let b = h[p * n + q];
                let r = b.abs();
                if r <= threshold {
                    continue;
                }
                changed = true;
                // Unitary Jacobi rotation with phase b/|b| and |tan(theta)| <= 1.
                let d = (h[q * n + q].re - h[p * n + p].re) * 0.5;
                let t = r.copysign(d) / (d.abs() + d.hypot(r));
                let c = 1. / (1. + t * t).sqrt();
                let u = b * (c * t / r);
                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let x = h[k * n + p];
                    let y = h[k * n + q];
                    let xp = x * c - y * u.conj();
                    let yq = y * c + x * u;
                    h[k * n + p] = xp;
                    h[p * n + k] = xp.conj();
                    h[k * n + q] = yq;
                    h[q * n + k] = yq.conj();
                }
                h[p * n + p].re -= t * r;
                h[q * n + q].re += t * r;
                h[p * n + q] = C::default();
                h[q * n + p] = C::default();
            }
        }
        if !changed {
            break;
        }
    }
    let mut off_diag_sq = 0f64;
    for p in 0..n {
        for q in p + 1..n {
            off_diag_sq += h[p * n + q].abs().powi(2);
        }
    }
    let diag_sq = (0..n).fold(0f64, |s, i| s + h[i * n + i].re.powi(2));
    let rel_tol = (n as f64) * f64::EPSILON;
    if off_diag_sq > rel_tol * rel_tol * diag_sq.max(1e-300) {
        return scale * peak.sqrt();
    }
    let lambda = (0..n).fold(0f64, |m, i| m.max(h[i * n + i].re));
    scale * lambda.sqrt()
}

fn network(n: usize, points: usize) -> String {
    let mut text = format!("[Version] 2.0\n# MHz S ri\n[Number of Ports] {n}\n[Network Data]\n");
    let mut state = 423_u32;
    let mut draw = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        (i64::from(state >> 24) - 128) as f64 / 512.
    };
    for f in 0..points {
        write!(text, "{}", f * f).unwrap();
        for _ in 0..n {
            for _ in 0..n {
                write!(text, " {} {}", draw(), draw()).unwrap();
            }
            text.push('\n');
        }
    }
    text.push_str("[End]");
    text
}

fn diagnostics(data: &Touchstone) -> Vec<u64> {
    let p = check_passivity(data, 0.);
    let r = check_reciprocity(data, 0.);
    let c = check_causality_delay(data);
    let mut bits = vec![p.passive as u64, r.reciprocal as u64, c.causal as u64];
    bits.extend(
        [
            p.max_sigma,
            p.worst_freq_hz,
            r.max_asymmetry,
            r.worst_freq_hz,
            c.max_phase_advance_rad,
            c.max_phase_residual_rad,
            c.max_magnitude_step,
        ]
        .map(f64::to_bits),
    );
    bits.extend(
        p.violations
            .iter()
            .flat_map(|v| [v.freq_hz, v.sigma].map(f64::to_bits)),
    );
    bits
}

fn ports(n: usize, bits: &mut Vec<u64>) {
    let text = network(n, 3);
    let d = parse_touchstone(&text, Some(n)).unwrap();
    assert_eq!(d.ports(), n);
    assert_eq!(d.samples().len(), 3);
    let mut words = text
        .split_once("[Network Data]")
        .unwrap()
        .1
        .split_whitespace();
    let mut peak = 0.;
    let mut worst = 0.;
    let mut violations = vec![];
    for sample in d.samples() {
        let mut number = || words.next().unwrap().parse::<f64>().unwrap();
        assert_eq!(sample.freq_hz.to_bits(), (number() * 1e6).to_bits());
        assert_eq!(sample.s.len(), n * n);
        for z in &sample.s {
            assert_eq!(
                [z.re, z.im].map(f64::to_bits),
                [number(), number()].map(f64::to_bits)
            );
        }
        let gain = reference_gain(&sample.s, n);
        if gain > peak {
            peak = gain;
            worst = sample.freq_hz;
        }
        if gain > 1. {
            violations.push((sample.freq_hz.to_bits(), gain.to_bits()));
        }
    }
    let report = check_passivity(&d, 0.);
    assert_eq!(report.max_sigma.to_bits(), peak.to_bits());
    assert_eq!(report.worst_freq_hz.to_bits(), worst.to_bits());
    assert_eq!(report.passive, violations.is_empty());
    assert!(report
        .violations
        .iter()
        .map(|v| (v.freq_hz.to_bits(), v.sigma.to_bits()))
        .eq(violations));
    bits.extend(diagnostics(&d));
}

fn trace(workers: usize) -> Vec<u64> {
    let mut bits = screening(workers);
    // Each serial driver history and network owns a fixed result slot.
    let mut slots = [1, 2, 3, 7, 16, 31, 33, 64].map(|n| (n, Vec::new()));
    std::thread::scope(|scope| {
        for batch in slots.chunks_mut(8 / workers) {
            scope.spawn(move || {
                for (n, output) in batch {
                    breaks(*n - 1, output);
                    ports(*n, output);
                }
            });
        }
    });
    for (_, slot) in slots {
        bits.extend(slot);
    }
    bits
}

#[test]
fn same_machine_zero_ulp() {
    clock_edges();
    for n in [0, 65, usize::MAX] {
        assert_eq!(
            parse_touchstone("", Some(n)).unwrap_err().code,
            "INVALID_PORT_COUNT"
        );
        let text = format!("[Version] 2.0\n[Number of Ports] {n}");
        assert_eq!(
            parse_touchstone(&text, None).unwrap_err().code,
            "INVALID_PORT_COUNT"
        );
    }
    for n in 1..=64 {
        let text = format!("# Hz S RI\n-0{}", " 0 -0".repeat(n * n));
        let data = parse_touchstone(&text, Some(n)).unwrap();
        assert_eq!(data.samples()[0].s.len(), n * n);
        assert!(data.samples()[0]
            .s
            .iter()
            .all(|z| z.im.to_bits() == (-0_f64).to_bits()));
        assert_eq!(
            check_passivity(&data, 0.).max_sigma.to_bits(),
            0_f64.to_bits()
        );
    }
    let expected = trace(1);
    for workers in [4, 8] {
        let actual = trace(workers);
        assert_eq!(actual.len(), expected.len());
        for (i, (a, b)) in actual.iter().zip(&expected).enumerate() {
            assert_eq!(a, b, "{workers}T at word {i}");
        }
    }
}

fn time<T>(repeats: usize, mut run: impl FnMut() -> T) -> (u128, T) {
    let warmup = black_box(run());
    let start = Instant::now();
    for _ in 0..repeats {
        black_box(run());
    }
    (start.elapsed().as_nanos(), warmup)
}

fn profile() {
    let gradient = RareEventGradient::new(
        1.,
        (0..256)
            .map(|i| DcMismatchDerivative {
                nominal: 0.,
                derivative: f64::from(i - 103) / 317.,
            })
            .collect(),
    )
    .unwrap();
    let draws: Vec<_> = (0..65536)
        .map(|i| {
            [
                (i % 256, (i * 13 % 32749) as f64 / 32749.),
                ((i * 31) % 256, -0.5),
            ]
        })
        .collect();
    let (project, screen) = time(24, || gradient.project(black_box(&draws)).unwrap());
    let (rank, top) = time(24, || screen.ranked_draws(black_box(32)));
    let (build, c) = time(8, || ramps(black_box(8192)).build().unwrap());
    let queries: Vec<_> = (0..65536).map(|i| ((i * 7919) % 5120) as f64).collect();
    let (lookup, events) = time(8, || {
        queries
            .iter()
            .map(|&q| c.next_break(black_box(q)))
            .collect::<Vec<_>>()
    });
    let text = network(64, 3);
    let (parse, data) = time(6, || parse_touchstone(black_box(&text), None).unwrap());
    let (check, reports) = time(6, || diagnostics(black_box(&data)));

    // Exchange every word outside the timed regions, including the 1T regression.
    let mut bits = trace(1);
    bits.extend(screen.sensitivities().iter().map(|s| s.to_bits()));
    bits.extend(top.iter().flat_map(|&(i, x)| [i as u64, x.to_bits()]));
    bits.extend(
        events
            .iter()
            .flat_map(|e| [u64::from(e.is_some()), e.unwrap_or_default().to_bits()]),
    );
    bits.extend(reports);
    println!("TIMES {project} {rank} {build} {lookup} {parse} {check}\nWORDS {bits:x?}");
}

fn sample(exe: &std::path::Path) -> ([u128; 6], String) {
    let out = Command::new(exe)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("V0490_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let mut fields = text.split_once("TIMES ").unwrap().1.split_whitespace();
    let ns = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (
        ns,
        text.split_once("WORDS ")
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap()
            .to_owned(),
    )
}

#[test]
#[ignore = "paired release timings under /tmp/zams-bench.lock"]
fn paired_release() {
    if std::env::var_os("V0490_SAMPLE").is_some() {
        return profile();
    }
    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("V0490_BASELINE")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| {
            std::path::PathBuf::from(std::env::var_os("CARGO_TARGET_DIR").unwrap_or_default())
                .join("release/v0490_adjoint_screening_breaks_ts64_405dff43")
                .with_extension(std::env::consts::EXE_EXTENSION)
        });
    assert!(
        baseline.is_file(),
        "set V0490_BASELINE to this test executable built against 405dff43"
    );
    let mut pairs = Vec::new();
    for i in 0..7 {
        let (a, b) = if i % 2 == 0 {
            (sample(&baseline), sample(&current))
        } else {
            let b = sample(&current);
            (sample(&baseline), b)
        };
        assert!(a.1 == b.1, "405dff43 parity failed for pair {i}");
        pairs.push((a.0, b.0));
    }
    for (name, i) in [("screening", 0), ("driver_breaks", 2), ("touchstone64", 4)] {
        let ms = |v: u128| v as f64 * 1e-6;
        let total = |v: &[u128; 6]| ms(v[i] + v[i + 1]);
        pairs.sort_by(|(a, b), (c, d)| (total(a) / total(b)).total_cmp(&(total(c) / total(d))));
        let (a, b) = &pairs[pairs.len() / 2];
        println!("{name} median of 7 pairs 405dff43 {:.3} ms ({:.3} + {:.3}), candidate {:.3} ms ({:.3} + {:.3}), {:.3}×",
            total(a), ms(a[i]), ms(a[i+1]), total(b), ms(b[i]), ms(b[i+1]), total(a)/total(b));
    }
}
