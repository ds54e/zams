//! Build this target in release mode against 106c1645 first. Save the test
//! executable printed by cargo test --no-run outside the build tree. Then run
//! PZ_EMIR_BASELINE=/path/to/base cargo test --release -p zams-solve \
//!     --test v0490_pz_emir_turbo -- --ignored --nocapture
//! Without a baseline executable the ignored test prints standalone timings.
use std::{path::Path, process::Command, sync::Arc, time::Instant};
use zams_solve::{
    emir::WireTrace, fnv1a, parse_netlist, Circuit, CircuitBuilder, Config, DenseStep, Method,
    Node, PoleZero, Result, Simulator, Source, XfSource, FNV_OFFSET, GROUND,
};

#[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
#[path = "support/libm.rs"]
mod libm;

// Finite-gain feedback amplifier, loaded RC ladder and buffered all-pass
// sections. Repeated time constants must keep their full multiplicity.
fn amplifier(sections: usize) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let [input, drive, amp, fb] = ["in", "drive", "amp", "fb"].map(|s| b.node(s));
    b.named_voltage("vin", input, GROUND, Source::Dc(0.), Default::default())?;
    b.vcvs(drive, GROUND, input, fb, 100.);
    b.resistor(drive, amp, 1e3);
    b.capacitor(amp, GROUND, 10e-9);
    b.resistor(amp, fb, 9e3);
    b.resistor(fb, GROUND, 1e3);
    let mut tap = amp;
    for i in 1..=5 {
        let next = b.private_node();
        b.resistor(tap, next, 500.);
        b.capacitor(next, GROUND, i as f64 * 1e-10);
        tap = next;
    }
    let mut out = b.private_node();
    b.vcvs(out, GROUND, tap, GROUND, 1.);
    for i in 0..sections {
        let (x, next) = (b.private_node(), b.private_node());
        b.resistor(out, x, 1e3);
        b.capacitor(x, GROUND, (1. + (i % 7) as f64 * 0.125) * 1e-9);
        b.vcvs(next, out, x, out, 2.);
        out = next;
    }
    Ok((b.build()?, out))
}

fn solve(c: &Circuit, out: Node, workers: usize) -> Result<PoleZero> {
    c.pole_zero_with_workers(
        Some(XfSource::Voltage("vin".into())),
        (out, GROUND),
        workers,
    )
}

fn roots(pz: &PoleZero, sections: usize) -> Vec<u64> {
    assert_eq!(pz.poles.len(), sections + 6);
    assert_eq!(pz.zeros.len(), sections);
    assert!(pz.poles.iter().all(|p| p.is_finite() && p.re < 0.));
    assert!(pz.zeros.iter().all(|z| z.is_finite() && z.re > 0.));
    assert!(pz.zeros.windows(2).any(|p| p[0] == p[1]));
    assert!(pz.max_relative_error.unwrap() <= 1e-6);
    pz.poles
        .iter()
        .chain(&pz.zeros)
        .flat_map(|z| [z.re, z.im])
        .chain([pz.gain.unwrap(), pz.max_relative_error.unwrap()])
        .map(f64::to_bits)
        .collect()
}

struct Stress {
    traces: Vec<WireTrace>,
    steps: Vec<(DenseStep, Arc<[f64]>)>,
    pad: Node,
    stop: f64,
}

impl Stress {
    // A pulsed, bidirectional load behind a distributed RC supply network.
    fn new(workers: usize, wires: usize, count: usize) -> Result<Self> {
        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        b.voltage(pad, GROUND, Source::Dc(1.));
        let mut edges = Vec::new();
        let mut p = pad;
        for i in 0..wires {
            let n = b.private_node();
            let r = 0.1 + (i % 4) as f64 * 0.05;
            b.resistor(p, n, r);
            b.capacitor(n, GROUND, 10e-12);
            edges.push((p, n, r));
            p = n;
        }
        let h = 2_f64.powi(-35);
        let stop = h * count as f64;
        b.current(
            p,
            GROUND,
            Source::Pwl(vec![
                (0., 0.),
                (stop / 8., 0.025),
                (stop / 2., -0.02),
                (stop * 0.75, 0.03),
                (stop, 0.),
            ]),
        );
        let c = b.build()?;
        let traces = c.wire_traces(&edges);
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                initial_step: h,
                max_step: h,
                adaptive: false,
                osdi_workers: workers,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let mut steps = Vec::new();
        while sim.time < stop {
            let (step, _) = sim.step(sim.emir_step_limit(stop))?;
            steps.push((step, sim.x.clone()));
        }
        assert!(steps.len() >= count);
        Ok(Self {
            traces,
            steps,
            pad,
            stop,
        })
    }

    fn observe(&self, traces: &mut [WireTrace]) {
        for (step, right) in &self.steps {
            for t in &mut *traces {
                t.observe(step, right, self.pad);
            }
        }
    }

    fn bits(&self, traces: &[WireTrace]) -> Vec<u64> {
        let mut words = Vec::new();
        for t in traces {
            let (avg, rms) = t.moments(self.stop);
            assert!(avg.abs() <= rms && rms <= t.peak && t.peak > 0.);
            assert!(t.peak_time <= self.stop && t.drop_v > 0. && t.cancellation_a > 0.);
            words.extend(
                [avg, rms, t.peak, t.peak_time, t.drop_v, t.cancellation_a].map(f64::to_bits),
            );
        }
        words
    }
}

fn digest(words: &[u64]) -> u64 {
    words
        .iter()
        .fold(FNV_OFFSET, |h, w| fnv1a(h, &w.to_le_bytes()))
}

fn regression(workers: usize) -> Result<(Vec<u64>, Vec<u64>)> {
    let (c, out) = amplifier(12)?;
    let pz = roots(&solve(&c, out, workers)?, 12);
    let stress = Stress::new(workers, 24, 128)?;
    let mut traces = stress.traces.clone();
    let chunk = traces.len().div_ceil(workers);
    std::thread::scope(|scope| {
        for group in traces.chunks_mut(chunk) {
            scope.spawn(|| stress.observe(group));
        }
    });
    Ok((pz, stress.bits(&traces)))
}

fn edge_cases() -> Result<()> {
    // The reversed high-pass pencil has an exact double zero.
    let high_pass = parse_netlist("Vin in 0 0\nC1 in a 1p\nC2 a out 1p\nR1 a 0 1k\nR2 out 0 1k")?;
    let out = high_pass.node("out").unwrap();
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.resistor(x, GROUND, 0.25);
    b.capacitor(x, GROUND, f64::from_bits(1));
    let overflow = b.build()?;
    for workers in [1, 4, 8] {
        let pz = solve(&high_pass, out, workers)?;
        assert_eq!(pz.zeros, [zams_solve::Complex64::default(); 2]);
        assert!(solve(&high_pass, GROUND, workers).is_err());
        let err = overflow
            .pole_zero_with_workers(None, (x, GROUND), workers)
            .unwrap_err();
        assert!(err.to_string().contains("pole-zero"), "{err}");
    }

    let mut b = CircuitBuilder::new();
    let [p, n] = ["p", "n"].map(|s| b.node(s));
    b.resistor(p, n, 2.);
    b.resistor(n, GROUND, 1.);
    let c = b.build()?;
    let mut traces = c.wire_traces(&[(p, n, 2.), (p, n, 0.), (p, n, 2.)]);
    let flat = DenseStep {
        start: 0.,
        end: 1.,
        middle: 0.5,
        first: vec![1., 1.].into(),
        stage: vec![1., 1.],
        last: vec![1., 1.].into(),
        method: Method::Trapezoidal,
    };
    let empty = DenseStep {
        end: 0.,
        first: Arc::default(),
        stage: vec![],
        last: Arc::default(),
        ..flat.clone()
    };
    traces[0].observe(&empty, &[], GROUND);
    assert_eq!(zams_solve::emir::peak_voltage(&empty, &[], p, n), 0.);
    for duration in [0., -1., f64::INFINITY, f64::NAN] {
        let (avg, rms) = traces[0].moments(duration);
        assert!(avg.is_nan() && rms.is_nan());
    }
    traces[0].observe(&flat, &[], GROUND);
    assert_eq!(traces[0].moments(1.), (0., 0.));
    assert_eq!(traces[0].peak, 0.);
    assert_eq!(traces[0].drop_v, 1.);
    assert_eq!(traces[0].cancellation_a, f64::EPSILON);
    assert!(traces[1].peak.is_nan());
    traces[1].observe(&flat, &flat.last, GROUND);
    let (avg, rms) = traces[1].moments(1.);
    assert!(avg.is_nan() && rms.is_nan() && traces[1].peak.is_nan());
    assert!(traces[1].dc(&flat.last, GROUND).0.is_nan());
    // Only the settled limit jumps. It contributes to peak and drop, not area.
    traces[2].observe(&flat, &[1., 5.], GROUND);
    assert_eq!(traces[2].moments(1.), (0., 0.));
    assert_eq!(
        (traces[2].peak, traces[2].peak_time, traces[2].drop_v),
        (2., 1., 5.)
    );
    // A SPICE jumper with an explicit current row is measurable even at 0 Ω.
    let c = parse_netlist("Vin pad 0 1\nRlink pad bus 0\nRload bus 0 4")?;
    let pad = c.node("pad").unwrap();
    let mut jumper = c.wire_traces(&[(pad, c.node("bus").unwrap(), 0.)])[0];
    let sim = Simulator::new(c, Config::default(), vec![], true)?;
    let replay = sim.replay_peaks(0., |_, _| panic!("empty replay had a step"))?;
    assert_eq!(replay.steps, 0);
    assert!(!replay.capped);
    assert!(sim.replay_peaks(f64::NAN, |_, _| Ok(())).is_err());
    let dc = DenseStep {
        first: sim.x.clone(),
        stage: sim.x.to_vec(),
        last: sim.x.clone(),
        ..flat
    };
    jumper.observe(&dc, &sim.x, pad);
    assert_eq!(jumper.moments(1.), (0.25, 0.25));
    assert_eq!((jumper.peak, jumper.drop_v), (0.25, 0.));
    Ok(())
}

#[test]
fn pole_zero_and_emir_zero_ulp() -> Result<()> {
    let reference = regression(1)?;
    // x86-64 glibc 2.34. QR and the XF error depend on hypot.
    // Compare every word across worker counts on every platform.
    #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
    {
        if libm::legacy_hypot() {
            // Poles, zeros and gain still match 106c1645 bit for bit.
            // Pin the XF residual separately at ec7756b97 (8.5325e-14).
            let (&xf_error, roots_and_gain) = reference.0.split_last().unwrap();
            assert_eq!(digest(roots_and_gain), 0xca18_ae8e_81c0_1201);
            assert_eq!(xf_error, 0x3d38_0454_c9c8_194d);
        }
        assert_eq!(digest(&reference.1), 0x0310_8b50_8063_063c);
    }
    for workers in [4, 8] {
        assert_eq!(reference, regression(workers)?, "{workers}T");
    }
    edge_cases()
}

// Warm both paths and exclude circuit setup, transient generation and
// validation from the timers. Compare every output word across binaries.
fn batch() -> Result<([u64; 2], Vec<u64>)> {
    const SECTIONS: usize = 160;
    let (c, out) = amplifier(SECTIONS)?;
    let mut expected = roots(&solve(&c, out, 1)?, SECTIONS);
    let mut pz_ns = 0;
    for _ in 0..5 {
        let start = Instant::now();
        let pz = solve(&c, out, 1)?;
        pz_ns += start.elapsed().as_nanos() as u64;
        assert_eq!(expected, roots(&pz, SECTIONS));
    }

    let stress = Stress::new(1, 64, 256)?;
    let mut traces = stress.traces.clone();
    stress.observe(&mut traces);
    let moments = stress.bits(&traces);
    let mut emir_ns = 0;
    for _ in 0..64 {
        traces.copy_from_slice(&stress.traces);
        let start = Instant::now();
        stress.observe(&mut traces);
        emir_ns += start.elapsed().as_nanos() as u64;
        assert_eq!(moments, stress.bits(&traces));
    }
    expected.extend(moments);
    Ok(([pz_ns, emir_ns], expected))
}

fn sample(binary: &Path) -> ([u64; 2], String) {
    let output = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("PZ_EMIR_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text
        .split_once("PZ_EMIR_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .splitn(3, ' ');
    let ns = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (ns, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release timings"]
fn paired_release() -> Result<()> {
    if std::env::var_os("PZ_EMIR_SAMPLE").is_some() {
        let ([pz, emir], words) = batch()?;
        println!("PZ_EMIR_SAMPLE {pz} {emir} {words:016x?}");
        return Ok(());
    }
    let Some(base) = std::env::var_os("PZ_EMIR_BASELINE") else {
        let ([pz, emir], words) = batch()?;
        println!(
            "standalone 1T pole-zero {:.6} ms, EMIR {:.6} ms, output {:016x}",
            pz as f64 / 1e6,
            emir as f64 / 1e6,
            digest(&words)
        );
        return Ok(());
    };
    let current = std::env::current_exe().unwrap();
    let mut pairs = [Vec::new(), Vec::new()];
    for i in 0..7 {
        let mut binaries = [Path::new(&base), &current];
        binaries.rotate_left(i % 2);
        let mut results = binaries.map(sample);
        results.rotate_right(i % 2);
        let [(before, original), (after, optimized)] = results;
        assert_eq!(original, optimized);
        for j in 0..2 {
            pairs[j].push((before[j], after[j], before[j] as f64 / after[j] as f64));
        }
    }
    for (name, mut times) in ["pole-zero (5 solves)", "EMIR (64 passes, 64 wires)"]
        .into_iter()
        .zip(pairs)
    {
        times.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (before, after, speedup) = times[3];
        println!(
            "1T {name}, median of 7 pairs, baseline {:.6} ms, optimized {:.6} ms, {speedup:.3}×",
            before as f64 / 1e6,
            after as f64 / 1e6
        );
    }
    Ok(())
}
