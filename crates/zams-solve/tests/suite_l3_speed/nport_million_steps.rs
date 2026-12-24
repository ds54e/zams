use std::sync::Arc;
use zams_solve::{
    passive::{Mode, PassiveModel, WaveState},
    Complex64 as C,
};

// A lossless series LC termination with normalized Z0=L=C=1. The
// midpoint equations eliminate the reflected wave via v=2b-i.
struct Trajectory {
    load: usize,
    line: WaveState,
    current: f64,
    cap: f64,
    incident: f64,
    u: [f64; 2],
    bits: Vec<[u64; 2]>,
}

impl Trajectory {
    fn new(load: usize) -> Self {
        let model = PassiveModel::from_modes(
            vec![0.19, 0.21],
            vec![0., 0.9, 0.9, 0.],
            vec![Mode {
                pole: C::new(-2., 0.),
                residue: vec![C::default(), C::new(0.1, 0.), C::new(0.1, 0.), C::default()],
            }],
        )
        .unwrap();
        Self {
            load,
            line: WaveState::new(Arc::new(model)),
            current: 0.,
            cap: 0.,
            incident: 0.,
            u: [0.; 2],
            bits: Vec::with_capacity(1_000_000),
        }
    }
    fn run(&mut self, stop: usize) {
        let Self {
            load,
            line,
            current,
            cap,
            incident,
            u,
            bits,
        } = self;
        for k in bits.len()..stop {
            let end = line.time() + if k % 2 == 0 { 0.01 } else { 0.07 };
            let h = end - line.time();
            let y = line.advance(end, u).unwrap();
            *incident += h * (u[0] * u[0] + u[1] * u[1]);
            assert!(line.supplied_energy() >= -1e-12 * *incident);
            for b in &y {
                assert!(b.abs() < 4.);
            }
            bits.push([y[0].to_bits(), y[1].to_bits()]);
            u[0] = if k % 1000 < 8 { 1. } else { -0.9 * y[0] };
            u[1] = match load {
                0 => y[1],
                1 => -y[1],
                _ => {
                    let mid =
                        (*current + h * 0.5 * (2. * y[1] - *cap)) / (1. + h * 0.5 + h * h * 0.25);
                    *current = 2. * mid - *current;
                    *cap += h * mid;
                    y[1] - mid
                }
            };
        }
    }
}

// Pipeline the three independent terminations. Every worker advances a
// contiguous part of each trajectory, including the in-flight delay cells.
fn pipeline(workers: usize) -> Vec<Trajectory> {
    std::thread::scope(|scope| {
        let (input, mut rx) = std::sync::mpsc::channel::<Trajectory>();
        for i in 1..=workers {
            let (tx, next) = std::sync::mpsc::channel();
            scope.spawn(move || {
                for mut task in rx {
                    task.run(i * 1_000_000 / workers);
                    tx.send(task).unwrap();
                }
            });
            rx = next;
        }
        for load in 0..3 {
            input.send(Trajectory::new(load)).unwrap();
        }
        drop(input);
        rx.into_iter().collect()
    })
}

#[test]
fn open_short_lc_replay() {
    let reference = pipeline(1);
    assert_eq!(reference.len(), 3);
    for workers in 2..=20 {
        let traces = pipeline(workers);
        assert_eq!(traces.len(), 3);
        for (one, many) in reference.iter().zip(traces) {
            assert_eq!(
                one.line.supplied_energy().to_bits(),
                many.line.supplied_energy().to_bits()
            );
            assert!(
                one.bits == many.bits,
                "load {}, {workers} workers",
                one.load
            );
        }
    }
}

// Matched source, Z0=L=C=1. The source wave is Vs/2 irrespective of
// reflections. The load wave is (Vload - Iload)/2 with current into the load.
fn simulate(load: usize, workers: usize, mut sample: impl FnMut(usize, [u64; 5])) -> u64 {
    use zams_solve::{CircuitBuilder, Config, Method, PulseWaveform, Simulator, Source, GROUND};
    let model = PassiveModel::from_modes(
        vec![0.19, 0.21],
        vec![0., 0.9, 0.9, 0.],
        vec![Mode {
            pole: C::new(-2., 0.),
            residue: vec![C::default(), C::new(0.1, 0.), C::new(0.1, 0.), C::default()],
        }],
    )
    .unwrap();
    let mut b = CircuitBuilder::new();
    let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
    b.voltage(
        src,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 2.,
            delay: 0.,
            rise: 0.16,
            fall: 0.13,
            width: 0.47,
            period: 3.71,
        }),
    );
    b.resistor(src, tx, 1.);
    let branch = match load {
        0 => None,
        1 => Some(b.voltage(rx, GROUND, Source::Dc(0.))),
        _ => {
            let cap = b.node("capacitor");
            b.capacitor(cap, GROUND, 1.);
            Some(b.inductor(rx, cap, 1.))
        }
    };
    let id = b
        .passive_nport(&[(tx, GROUND, 1.), (rx, GROUND, 1.)], model.into())
        .unwrap();
    let mut sim = Simulator::new(
        b.build().unwrap(),
        Config {
            initial_step: 0.008,
            max_step: 0.008,
            adaptive: false,
            method: Method::Trapezoidal,
            osdi_workers: workers,
            ..Default::default()
        },
        vec![],
        true,
    )
    .unwrap();
    let mut seed = 0x9e3779b9_u32;
    let mut incident = 0.;
    let mut work = 0.;
    let mut old = [0.; 4];
    let mut peak = 0_f64;
    for k in 0..1_000_000 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let start = sim.time;
        sim.step(start + 0.0002 + 0.0078 * f64::from(seed) / f64::from(u32::MAX))
            .unwrap();
        let v = sim.voltage(rx);
        let i = branch.map_or(0., |p| sim.x[p.0]);
        let now = [sim.voltage(src), sim.voltage(tx), v, i];
        let [vs, vt, vr, il] = std::array::from_fn(|j| (old[j] + 2. * now[j]) / 3.);
        let h = sim.time - start;
        incident += h * 0.25 * (vs * vs + (vr - il).powi(2));
        work += h * (vt * (vs - vt) - vr * il);
        old = now;
        let energy = sim.passive_channel_energy(id);
        assert!(
            energy >= -1e-12 * incident && work >= -1e-12 * incident,
            "load {load}, step {k}: {energy} / {incident}"
        );
        assert!(sim.x.iter().all(|v| v.abs() < 4.));
        peak = peak.max((v + i).abs());
        sample(
            k,
            [sim.time, sim.voltage(tx), v, i, energy].map(f64::to_bits),
        );
    }
    assert!(peak > 1. && incident > 100.);
    assert!((work - sim.passive_channel_energy(id)).abs() <= 1e-12 * incident);
    sim.trajectory_digest().unwrap()
}

#[test]
fn simulator_open_short_lc_replay() {
    // Each run owns a complete MNA trajectory. Compare every accepted
    // sample to the serial run, including the current through a short.
    std::thread::scope(|scope| {
        for load in 0..3 {
            scope.spawn(move || {
                let mut reference = Vec::with_capacity(1_000_000);
                let digest = simulate(load, 1, |_, row| reference.push(row));
                std::thread::scope(|runs| {
                    for workers in 2..=20 {
                        let reference = &reference;
                        runs.spawn(move || {
                            let actual = simulate(load, workers, |k, row| {
                                assert_eq!(row, reference[k], "load {load}, step {k}, {workers}T")
                            });
                            assert_eq!(actual, digest);
                        });
                    }
                });
            });
        }
    });
}
