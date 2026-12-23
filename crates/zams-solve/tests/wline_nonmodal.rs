use std::f64::consts::TAU;
use zams_solve::{passive::RlgcLine, CircuitBuilder, Config, Result, Simulator, Source, GROUND};

fn coupled(m: usize) -> RlgcLine {
    let matrix = |d: f64, s: f64, c: f64| {
        (0..m * m)
            .map(|k| {
                if k / m == k % m {
                    d + s * (k % m) as f64
                } else {
                    c
                }
            })
            .collect()
    };
    RlgcLine {
        length: 0.1,
        l: matrix(250e-9, 6e-9, 18e-9),
        c: matrix(100e-12, 1e-12, -4e-12),
        r: matrix(12., 2., 1.),
        g: matrix(0.001, 0., 0.),
        rs: Some(matrix(1e-5, 1e-6, 1e-6)),
        gd: Some(matrix(1e-14, 0., 0.)),
    }
}

#[test]
fn coupled_inverse_transform_and_replay() -> Result<()> {
    for m in 2..=4 {
        let line = coupled(m);
        let mut b = CircuitBuilder::new();
        let ports: Vec<_> = (0..2 * m)
            .map(|k| (b.node(&format!("p{k}")), GROUND))
            .collect();
        let src = b.node("source");
        // Gaussian pulse and its transform on a 4 ns periodic window.
        let sigma = 45e-12;
        let center = 200e-12;
        let pulse = |t: f64| (-0.5 * ((t - center) / sigma).powi(2)).exp();
        b.voltage(
            src,
            GROUND,
            Source::Pwl(
                (0..=200)
                    .map(|k| {
                        let t = k as f64 * 2e-12;
                        (t, pulse(t))
                    })
                    .collect(),
            ),
        );
        for (k, &(p, _)) in ports.iter().enumerate() {
            b.resistor(p, if k == 0 { src } else { GROUND }, 50.);
        }
        line.transient_model(None)?.stamp(&mut b, &ports)?;
        let c = b.build()?;
        let simulator = |osdi_workers| {
            Simulator::new(
                c.clone(),
                Config {
                    osdi_workers,
                    adaptive: false,
                    initial_step: 2e-12,
                    max_step: 2e-12,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let mut sim = simulator(1)?;
        sim.advance(650e-12)?;
        let mut disk = vec![];
        sim.save_analog(&mut disk)?;
        let mut bits = vec![];
        for k in 0..=6 {
            let t = 650e-12 + k as f64 * 20e-12;
            if k > 0 {
                sim.advance(t)?;
            }
            bits.push((
                sim.trajectory_hash,
                sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            ));
            for (output, port) in ports.iter().enumerate().skip(m) {
                let mut reference = 0.;
                for j in 0..=90 {
                    let f = j as f64 / 4e-9;
                    let h = line.scattering(f, 50.)?[output * 2 * m];
                    let (sn, cs) = (TAU * f * (t - center)).sin_cos();
                    reference += (if j == 0 { 0.5 } else { 1. })
                        * (cs * h.re - sn * h.im)
                        * (-0.5 * (TAU * f * sigma).powi(2)).exp();
                }
                reference *= TAU.sqrt() * sigma / 4e-9;
                let v = sim.voltage(port.0);
                assert!(
                    (v - reference).abs() < 0.012,
                    "{m} {t:e} {v} vs {reference}"
                );
            }
        }
        for workers in 1..=20 {
            let mut s = simulator(workers)?;
            if workers == 1 {
                s.restart_analog(disk.as_slice())?;
            } else {
                s.advance(650e-12)?;
            }
            for (k, (hash, x)) in bits.iter().enumerate() {
                if k > 0 {
                    s.advance(650e-12 + k as f64 * 20e-12)?;
                }
                assert_eq!(s.trajectory_hash, *hash);
                assert!(s.x.iter().map(|v| v.to_bits()).eq(x.iter().copied()));
            }
        }
    }
    Ok(())
}

#[test]
fn ten_cm_25_gbps() -> Result<()> {
    let c=zams_solve::parse_netlist("V1 s 0 PULSE(0 1 0 10p 10p 30p 80p)\nRs s a 50\nO1 a 0 y 0 wire\nRl y 0 50\n.model wire LTRA(len=0.1 r=20 l=250n c=100p g=0.004 rs=10u gd=1e-14)")?;
    let y = c.node("y").unwrap();
    let mut sim = Simulator::new(
        c,
        Config {
            max_step: 1e-12,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(530e-12)?;
    assert!(sim.voltage(y) > 0.35);
    Ok(())
}

#[test]
fn coupled_25_gbps_sharp_edges() -> Result<()> {
    use zams_solve::PulseWaveform;
    let line = coupled(2);
    let ui = 40e-12;
    let window = 4e-9;
    // Invert seven alternating 1/0 pairs. Later bits cannot reach the
    // far end before 1 ns. Each one is a 40 ps rectangle convolved with
    // a unit-area edge rectangle. A matched source launches half a volt.
    let spectrum = (0..=12000)
        .map(|k| {
            let f = k as f64 / window;
            let s = line.scattering(f, 50.)?;
            let train = (0..7).fold(zams_solve::Complex64::default(), |acc, i| {
                let (sn, cs) = (-TAU * f * 2. * ui * i as f64).sin_cos();
                acc + zams_solve::Complex64::new(cs, sn)
            });
            Ok((TAU * f, [s[8] * train, s[12] * train]))
        })
        .collect::<Result<Vec<_>>>()?;
    let sinc = |x: f64| if x == 0. { 1. } else { x.sin() / x };
    for edge in [5e-12, 16e-12] {
        let mut b = CircuitBuilder::new();
        let ports: Vec<_> = (0..4).map(|k| (b.node(&format!("p{k}")), GROUND)).collect();
        let src = b.node("source");
        b.voltage(
            src,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.,
                delay: 0.,
                rise: edge,
                fall: edge,
                width: ui - edge,
                period: 2. * ui,
            }),
        );
        for (k, &(p, _)) in ports.iter().enumerate() {
            b.resistor(p, if k == 0 { src } else { GROUND }, 50.);
        }
        line.transient_model(None)?.stamp(&mut b, &ports)?;
        let cfg = zams_solve::parse_spice_str("edge test\nR1 x 0 50\n.tran 2p 1n\n.end", None)?
            .transient_config()?;
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut worst = 0_f64;
        let mut step = sim.step(1e-9)?.0;
        for k in 0..=4000 {
            let t = (k as f64 * 0.25e-12).min(1e-9);
            while step.end < t {
                step = sim.step(1e-9)?.0;
            }
            if t < 460e-12 && k % 8 != 0 {
                continue;
            }
            let u = (t - step.start) / (step.end - step.start);
            let mut reference = [0.; 2];
            for &(w, h) in &spectrum {
                let (sn, cs) = (w * (t - 0.5 * (ui + edge))).sin_cos();
                let a = if w == 0. {
                    0.5
                } else {
                    sinc(w * ui / 2.) * sinc(w * edge / 2.)
                };
                for j in 0..2 {
                    reference[j] += a * (cs * h[j].re - sn * h[j].im);
                }
            }
            for j in 0..2 {
                let v = step.node_at(ports[j + 2].0, u);
                let want = reference[j] * ui / window;
                worst = worst.max((v - want).abs());
            }
        }
        eprintln!("{edge:e} s edge, maximum error {worst:e} V");
        assert!(worst <= 0.005, "{edge:e} edge: {worst} V");
    }
    Ok(())
}
