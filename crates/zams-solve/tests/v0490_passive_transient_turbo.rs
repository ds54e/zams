//! Build this target in release mode on 405dff43 first. Save the test executable
//! printed by cargo test --no-run and point PASSIVE_BASELINE at its absolute path.
//! The regular test can also compare its entire trace with that executable.
//! Run paired timings on an idle host with
//! ```sh
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
//!     -p zams-solve --test v0490_passive_transient_turbo -- --ignored --nocapture
//! ```
use std::{path::Path, process::Command, sync::Arc, time::Instant};
use zams_solve::{
    fnv1a,
    passive::{ChannelId, Mode, PassiveModel, WaveState, MAX_PORTS},
    CircuitBuilder, Complex64 as C, Config, Method, Result, Simulator, Source, FNV_OFFSET, GROUND,
};

// Dense, nonsymmetric residues. Real poles alternate with conjugate pairs.
fn realization(n: usize, count: usize) -> (Vec<f64>, Vec<Mode>) {
    let entry = |k: usize| ((k * 17 + k / n * 3) % 31) as f64 - 15.;
    let direct = (0..n * n).map(|k| entry(k) / (128 * n) as f64).collect();
    let modes = (0..count)
        .map(|m| {
            let w = if m % 2 == 0 { 0. } else { (3 + m) as f64 };
            let scale = (128 * count * n) as f64;
            Mode {
                pole: C::new(-2. - m as f64, w),
                residue: (0..n * n)
                    .map(|k| {
                        C::new(
                            entry(k + m) / scale,
                            if w == 0. {
                                0.
                            } else {
                                entry(k + 3 * m) / scale
                            },
                        )
                    })
                    .collect(),
            }
        })
        .collect();
    (direct, modes)
}

fn model(n: usize, count: usize, delayed: bool) -> Result<Arc<PassiveModel>> {
    let (direct, modes) = realization(n, count);
    let delays = (0..n)
        .map(|j| if delayed { (j % 5) as f64 / 256. } else { 0. })
        .collect();
    Ok(Arc::new(PassiveModel::from_modes(delays, direct, modes)?))
}

fn inputs(n: usize) -> Vec<Vec<f64>> {
    (0..31)
        .map(|k| {
            (0..n)
                .map(|j| match (k * 7 + j * 11) % 31 {
                    0 => -0.,
                    1 => f64::from_bits(1),
                    v => (v as f64 - 16.) / 17.,
                })
                .collect()
        })
        .collect()
}

// Scalar, input-column-first midpoint reference. Keep the gain/bias split
// because evaluating a combined state first would round differently.
fn reference(n: usize, count: usize, drives: &[Vec<f64>], times: &[f64]) -> Vec<u64> {
    let (direct, modes) = realization(n, count);
    let mut x = vec![C::default(); count * n];
    let mut bits = vec![];
    let (mut t, mut energy) = (0., 0.);
    for (k, &end) in times.iter().enumerate() {
        let u = &drives[k % drives.len()];
        let h = end - t;
        let mut bias = vec![0.; n];
        let mut gain = direct.clone();
        let one = C::new(1., 0.);
        for (m, states) in modes.iter().zip(x.chunks_exact_mut(n)) {
            let inv = one / (one - m.pole * (0.5 * h));
            let force = inv * (-m.pole.re * 0.5 * h);
            let mult = if m.pole.im == 0. { 1. } else { 2. };
            for (j, state) in states.iter_mut().enumerate() {
                let base = *state * inv;
                *state = base * 2. - *state + (force * 2.) * u[j];
                for (i, b) in bias.iter_mut().enumerate() {
                    let r = m.residue[i * n + j];
                    *b += mult * (r * base).re;
                    gain[i * n + j] += mult * (r * force).re;
                }
            }
        }
        let y: Vec<_> = bias
            .iter()
            .zip(gain.chunks_exact(n))
            .map(|(&b, row)| row.iter().zip(u).fold(b, |a, (g, v)| a + g * v))
            .collect();
        energy += h * u.iter().zip(&y).map(|(a, b)| a * a - b * b).sum::<f64>();
        bits.extend(y.iter().map(|v| v.to_bits()));
        bits.push(energy.to_bits());
        t = end;
    }
    bits
}

fn trace(mut state: WaveState, n: usize, times: &[f64]) -> Result<Vec<u64>> {
    let drives = inputs(n);
    let mut bits = Vec::with_capacity((n + 1) * times.len());
    for (k, &end) in times.iter().enumerate() {
        let u = &drives[k % drives.len()];
        if k == 12 {
            let mut clean = state.clone();
            for bad in [state.time(), 0., f64::NAN, f64::INFINITY] {
                assert!(state.advance(bad, u).is_err());
            }
            assert!(state.advance(end, &u[1..]).is_err());
            for bad in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY, f64::MAX] {
                let mut invalid = u.clone();
                invalid[n - 1] = bad;
                assert!(state.advance(end, &invalid).is_err());
            }
            assert_eq!(clean.time().to_bits(), state.time().to_bits());
            assert_eq!(
                clean.supplied_energy().to_bits(),
                state.supplied_energy().to_bits()
            );
            let expected = clean.advance(end, u)?;
            let mut retry = state.clone();
            let y = retry.advance(end, u)?;
            assert!(y
                .iter()
                .zip(expected)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            // The speculative branch has appended a different future.
            retry.advance(end + 1., &drives[0])?;
        }
        let y = state.advance(end, u)?;
        assert_eq!(state.time().to_bits(), end.to_bits());
        assert!(state.supplied_energy() >= -1e-12);
        bits.extend(y.iter().map(|v| v.to_bits()));
        bits.push(state.supplied_energy().to_bits());
    }
    Ok(bits)
}

// A matched Norton source fixes the incident wave on the last port.
// Record the entire MNA solution, including all companion branch unknowns.
fn circuit(model: Arc<PassiveModel>, workers: usize) -> Result<(Simulator, ChannelId)> {
    let mut b = CircuitBuilder::new();
    let mut ports = vec![];
    for i in 0..model.ports() {
        let p = b.node(&format!("p{i}"));
        b.resistor(p, GROUND, 1.);
        ports.push((p, GROUND, 1.));
    }
    let drive = Source::Pwl(vec![(0., 0.), (0.25, 2.), (0.75, -1.), (1., 0.5)]);
    b.current(GROUND, ports.last().unwrap().0, drive);
    let id = b.passive_nport(&ports, model)?;
    let config = Config {
        initial_step: 1. / 64.,
        max_step: 1. / 64.,
        adaptive: false,
        method: Method::Trapezoidal,
        osdi_workers: workers,
        ..Default::default()
    };
    Ok((Simulator::new(b.build()?, config, vec![], true)?, id))
}

fn endpoints(sim: &mut Simulator, id: ChannelId, steps: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::with_capacity((sim.x.len() + 2) * steps);
    for _ in 0..steps {
        sim.step(sim.time + 1. / 64.)?;
        bits.push(sim.time.to_bits());
        bits.extend(sim.x.iter().map(|x| x.to_bits()));
        bits.push(sim.passive_channel_energy(id).to_bits());
    }
    Ok(bits)
}

fn compare(expected: &[u64], actual: &[u64]) {
    assert_eq!(expected.len(), actual.len());
    for (i, (a, b)) in expected.iter().zip(actual).enumerate() {
        assert_eq!(a, b, "word {i}");
    }
}

fn regression(
    workers: usize,
    cases: &[Arc<PassiveModel>],
    fit: &Arc<PassiveModel>,
) -> Result<Vec<u64>> {
    let mut traces = vec![Vec::new(); cases.len()];
    let times: Vec<_> = (1..=64)
        .map(|k| k as f64 / 64. + if k % 5 == 0 { 0.003 } else { 0. })
        .collect();
    // A trajectory is serial. Distribute independent trajectories in fixed order.
    std::thread::scope(|s| {
        let chunk = cases.len() / workers;
        for (models, out) in cases.chunks(chunk).zip(traces.chunks_mut(chunk)) {
            let times = &times;
            s.spawn(move || {
                for (model, trace_bits) in models.iter().zip(out) {
                    *trace_bits =
                        trace(WaveState::new(model.clone()), model.ports(), times).unwrap();
                }
            });
        }
    });
    if workers == 1 {
        for (bits, &(n, count, delayed)) in traces.iter().zip(&CASES) {
            if !delayed {
                compare(&reference(n, count, &inputs(n), &times), bits);
            }
        }
    }
    let mut bits: Vec<u64> = traces.into_iter().flatten().collect();
    // S21 = 0.5 / (1 + s/4). Compare with the continuous step response
    // averaged over each held interval, including the first.
    let h = 1. / 262144.;
    let mut state = WaveState::new(fit.clone());
    for k in 1..=256 {
        let start = state.time();
        let y = state.advance(k as f64 * h, &[1., 0.])?;
        let mean = 0.5 * (1. + (-4. * start).exp() * (-4. * h).exp_m1() / (4. * h));
        assert!(
            y[0].abs() < 1e-10 && (y[1] - mean).abs() < 1e-10,
            "{k}: {y:?} vs {mean}"
        );
        bits.extend(y.iter().map(|v| v.to_bits()));
        bits.push(state.supplied_energy().to_bits());
    }
    for i in [1, 3, 5] {
        let (mut sim, id) = circuit(cases[i].clone(), workers)?;
        bits.extend(endpoints(&mut sim, id, 12)?);
        let snap = sim.snapshot()?;
        let tail = endpoints(&mut sim, id, 72)?;
        sim.restore(&snap)?;
        compare(&tail, &endpoints(&mut sim, id, 72)?);
        bits.extend(tail);
    }
    Ok(bits)
}

const CASES: [(usize, usize, bool); 8] = [
    (1, 1, false),
    (4, 0, false),
    (MAX_PORTS, 0, false),
    (8, 6, false),
    (MAX_PORTS, 3, false),
    (4, 3, true),
    (17, 3, true),
    (MAX_PORTS, 0, true),
];

fn child(exe: &Path, test: &str, ignored: bool) -> String {
    let mut cmd = Command::new(exe);
    cmd.env_remove("PASSIVE_BASELINE")
        .env("PASSIVE_SAMPLE", "1")
        .args(["--exact", test, "--nocapture"]);
    if ignored {
        cmd.arg("--ignored");
    }
    let output = cmd.output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn passive_transient_zero_ulp() -> Result<()> {
    // Fit a reciprocal low-pass from a sampled two-port matrix.
    let hz: Vec<_> = (0..65).map(|k| k as f64 / 16.).collect();
    let data: Vec<_> = hz
        .iter()
        .flat_map(|&f| {
            let g = C::new(2., 0.) / C::new(4., std::f64::consts::TAU * f);
            [C::default(), g, g, C::default()]
        })
        .collect();
    let fit = Arc::new(PassiveModel::fit(2, &hz, &data, 1, Some(&[0., 0.]))?);
    assert_eq!(fit.pole_count(), 1);
    let cases = CASES
        .into_iter()
        .map(|(n, m, d)| model(n, m, d))
        .collect::<Result<Vec<_>>>()?;
    let serial = regression(1, &cases, &fit)?;
    for workers in [4, 8] {
        compare(&serial, &regression(workers, &cases, &fit)?);
    }
    if std::env::var_os("PASSIVE_SAMPLE").is_some() {
        println!("TRACE {serial:?}");
    } else if let Some(base) = std::env::var_os("PASSIVE_BASELINE") {
        let text = child(Path::new(&base), "passive_transient_zero_ulp", false);
        assert!(
            text.contains(&format!("TRACE {serial:?}")),
            "release trace differs"
        );
    }
    Ok(())
}

const BENCH: [(&str, usize, usize, bool, usize); 6] = [
    ("static-16", 16, 0, false, 40_000),
    ("modal-4", 4, 6, false, 50_000),
    ("modal-64", 64, 3, false, 1_000),
    ("varying-16", 16, 5, false, 10_000),
    ("delayed-16", 16, 4, true, 5_000),
    ("MNA-8", 8, 8, false, 2_000),
];

// Model construction, certification, initialization and checksums are untimed.
fn measure() -> Result<()> {
    for (name, n, modes, delayed, steps) in BENCH {
        let model = model(n, modes, delayed)?;
        let (ns, bits) = if name.starts_with("MNA") {
            let (mut sim, id) = circuit(model, 1)?;
            endpoints(&mut sim, id, 8)?;
            let start = Instant::now();
            let bits = endpoints(&mut sim, id, steps)?;
            (start.elapsed().as_nanos(), bits)
        } else {
            let drives = inputs(n);
            let mut state = WaveState::new(model);
            let mut bits = Vec::with_capacity((n + 1) * steps);
            let varying = name.starts_with("varying");
            let mut step = |k: usize| -> Result<_> {
                let h = if varying {
                    0.001 * (k % 17 + 1) as f64
                } else {
                    1. / 64.
                };
                let y = state.advance(state.time() + h, &drives[k % drives.len()])?;
                Ok((y, state.supplied_energy()))
            };
            for k in 0..8 {
                step(k)?;
            }
            let start = Instant::now();
            for k in 0..steps {
                let (y, energy) = step(k)?;
                bits.extend(y.iter().map(|v| v.to_bits()));
                bits.push(energy.to_bits());
            }
            (start.elapsed().as_nanos(), bits)
        };
        let hash = bits
            .iter()
            .fold(FNV_OFFSET, |h, v| fnv1a(h, &v.to_le_bytes()));
        println!("SAMPLE {name} {ns} {hash:016x}");
    }
    Ok(())
}

#[test]
#[ignore = "paired release timings under /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    let Some(base) = std::env::var_os("PASSIVE_BASELINE") else {
        return measure();
    };
    let current = std::env::current_exe().unwrap();
    let binaries = [Path::new(&base), &current];
    let mut samples = BENCH.map(|_| [Vec::new(), Vec::new()]);
    let mut checks = [None; BENCH.len()];
    for round in 0..5 {
        for side in [round % 2, 1 - round % 2] {
            let text = child(binaries[side], "paired_release", true);
            for (i, (name, ..)) in BENCH.iter().enumerate() {
                let (_, row) = text.split_once(&format!("SAMPLE {name} ")).unwrap();
                let mut fields = row.split_whitespace();
                samples[i][side].push(fields.next().unwrap().parse::<u64>().unwrap());
                let hash = u64::from_str_radix(fields.next().unwrap(), 16).unwrap();
                assert_eq!(*checks[i].get_or_insert(hash), hash, "{name} round {round}");
            }
        }
    }
    for ((name, _, _, _, steps), pair) in BENCH.into_iter().zip(samples) {
        let [base, new] = pair.map(|mut times| {
            times.sort_unstable();
            times[2] as f64 / 1e6
        });
        println!("{name} {steps} steps, median of 5: baseline {base:.6} ms, optimized {new:.6} ms, {:.3}×", base / new);
    }
    Ok(())
}
