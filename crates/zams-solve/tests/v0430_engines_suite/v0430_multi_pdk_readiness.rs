//! Synthetic PDK corners and end-to-end handoffs. All references are local to this run.
use zams_solve::{
    array_dormancy::{
        ArrayStep, Cell6T, DormancyArrayFx, DormancyConfig, BL, BLB, PINS, Q, QB, VDD, WL,
    },
    device::finfet_rf_simd::*,
    emir::amg::{Options as AmgOptions, SaAmg},
    envelope::{run_fixed_clock, FixedClock},
    linear::{Backend, Matrix},
    parse_netlist,
    sprim_rlc::Rlc,
    ticer::Branch,
    wide_touchstone::{self as ts, Parameter},
    Circuit, CircuitBuilder, Config, Mos1,
    MosType::{self, Nmos, Pmos},
    Result, Simulator, Source, GROUND,
};

#[track_caller]
fn replay<T: PartialEq>(run: impl Fn(usize) -> T) -> T {
    let one = run(1);
    for workers in [4, 8] {
        assert!(run(workers) == one, "diverged with {workers} workers");
    }
    one
}

fn bits(x: f64) -> u64 {
    assert!(x.is_finite());
    x.to_bits()
}

const DD: f64 = 1.2;
const READ_TIME: f64 = 20e-12;
const BL_CAP: f64 = 24e-15;

#[derive(Clone, Copy, Debug, PartialEq)]
struct Drive {
    vth: f64,
    ion: f64,
}

// Extract |Vt| at 1 µA by interpolation on a uniform |Vgs| sweep.
fn drive(currents: impl Iterator<Item = f64>, rail: f64) -> Drive {
    let id: Vec<_> = currents.collect();
    let i = id
        .windows(2)
        .position(|w| w[0] < 1e-6 && w[1] >= 1e-6)
        .expect("no rising 1 µA crossing");
    let fraction = (1e-6 - id[i]) / (id[i + 1] - id[i]);
    assert!(id[i..].windows(2).all(|w| w[0] < w[1]));
    Drive {
        vth: rail * (i as f64 + fraction) / (id.len() - 1) as f64,
        ion: *id.last().unwrap(),
    }
}

// Clamp an inverter at half supply. Separate the pull-up and pull-down by KCL.
fn cmos(temp: f64, speeds: [f64; 2]) -> [Drive; 2] {
    let [vn, vp] = speeds.map(|speed| 0.42 - 0.035 * speed);
    let [mn, mp] = speeds.map(|speed| 1. + 0.1 * speed);
    let c = parse_netlist(&format!(
        ".options temp={temp}
.model n nmos level=54 vth0={vn} k1=.53 k2=-.0186
.model p pmos level=54 vth0=-{vp} k1=.53 k2=-.0186
Vdd dd 0 {DD}
Vin in 0 0
Vclamp out 0 0.6
Mn out in 0 0 n l=180n w=1u mulu0={mn}
Mp out in dd dd p l=180n w=1u mulu0={mp}"
    ))
    .unwrap();
    assert!(c.osdi_model_info(0).is_none());
    let [supply, clamp] = ["vdd", "vclamp"].map(|s| c.branch(s).unwrap().0);
    let [gate, out] = ["in", "out"].map(|s| c.node(s).unwrap().0);
    let sweep: [_; 25] = std::array::from_fn(|i| [DD * i as f64 / 24.]);
    let rows = replay(|workers| {
        c.map_source_sweep(["vin"], &sweep, workers, |c, _| {
            let x = c.dc(0., &Backend::Sparse)?;
            let (g, q) = c.jacobians(0., &x)?;
            assert!(g.get(out, gate) > 0. && q.get(gate, gate) > 0.);
            let mut words: Vec<_> = x.iter().copied().map(bits).collect();
            for a in [g, q] {
                for i in 0..a.dim() {
                    words.extend((0..a.dim()).map(|j| bits(a.get(i, j))));
                }
            }
            let p = -x[supply];
            Ok((p - x[clamp], p, words))
        })
        .unwrap()
    });
    assert_eq!(rows.len(), sweep.len());
    [
        drive(rows.iter().map(|r| r.0), DD),
        drive(rows.iter().rev().map(|r| r.1), DD),
    ]
}

fn rf(temp: f64, polarity: MosType, speed: f64) -> [Drive; 2] {
    let temp_k = temp + 273.15;
    let sign = if polarity == Nmos { 1. } else { -1. };
    // These cores take mobility and flat-band/threshold at operating temperature.
    let dv = -0.035 * speed - 5e-4 * (temp - 27.);
    let mobility = (1. + 0.1 * speed) * (temp_k / 300.15).powf(-1.5);
    let fin = FinFetCmgParams {
        polarity,
        temp_k,
        l_eff: 7e-9,
        vth0: 0.28 + dv,
        u0: mobility * if sign > 0. { 0.025 } else { 0.013 },
        ..Default::default()
    };
    let psp = PspRfParams {
        polarity,
        temp_k,
        vfb: -0.75 + dv,
        u0: mobility * if sign > 0. { 0.045 } else { 0.018 },
        ..Default::default()
    };
    [
        linear_drive(sign, 0.75, |v, n| eval_finfet_bank(&fin, v, n)),
        linear_drive(sign, DD, |v, n| eval_psp_rf_bank(&psp, v, n)),
    ]
}

// Eight packs at low drain bias keep mobility observable even in the short fin.
fn linear_drive(
    sign: f64,
    rail: f64,
    bank: impl Fn(&[[f64; 4]], usize) -> Result<Vec<Evaluation>>,
) -> Drive {
    let step = sign * rail / 63.;
    let bias: [_; 64] = std::array::from_fn(|i| [0.05 * sign, step * i as f64, 0., 0.]);
    let (result, _) = replay(|n| {
        let rows = bank(&bias, n).unwrap();
        assert_eq!(rows.len(), bias.len());
        let mut words = Vec::new();
        for y in &rows {
            assert!(y.g[0][1] > 0. && y.c[1][1] > 0.);
            let extra = [y.psi[0], y.psi[1], y.gm2, y.gm3];
            words.extend([y.current, y.charge, extra].map(|v| v.map(bits)));
            words.extend(y.g.map(|row| row.map(bits)));
            words.extend(y.c.map(|row| row.map(bits)));
        }
        (drive(rows.iter().map(|y| sign * y.current[0]), rail), words)
    });
    result
}

#[test]
fn bsim4_7nm_finfet_and_psp103_pvt() {
    // TT, FF, SS, SF and FS in n/p order. Positive speed is fast.
    let corners = [[0., 0.], [1., 1.], [-1., -1.], [-1., 1.], [1., -1.]];
    let matrix = corners.map(|speeds| {
        [-40., 27., 125.].map(|temp| {
            let native = cmos(temp, speeds);
            [0, 1].map(|p| {
                let [fin, psp] = rf(temp, [Nmos, Pmos][p], speeds[p]);
                [native[p], fin, psp]
            })
        })
    });
    for (p, kind) in [Nmos, Pmos].into_iter().enumerate() {
        for (model, name) in ["BSIM4", "FinFET", "PSP"].into_iter().enumerate() {
            for corner in matrix {
                let [cold, room, hot] = corner.map(|t| t[p][model]);
                let context = || format!("{name} {kind:?} {cold:?} {room:?} {hot:?}");
                assert!(cold.vth > room.vth && room.vth > hot.vth, "{}", context());
                assert!(cold.ion > room.ion && room.ion > hot.ion, "{}", context());
            }
            for t in 0..3 {
                let [tt, ff, ss, sf, fs] = matrix.map(|c| c[t][p][model]);
                for (slow, fast) in [(ss, ff), if p == 0 { (sf, fs) } else { (fs, sf) }] {
                    let context = || format!("{name} {kind:?} {slow:?} {tt:?} {fast:?}");
                    assert!(slow.vth > tt.vth && tt.vth > fast.vth, "{}", context());
                    assert!(slow.ion < tt.ion && tt.ion < fast.ion, "{}", context());
                }
            }
        }
    }
}

#[test]
fn coupled_bus_to_passive_s16p() {
    use std::{f64::consts::TAU, fmt::Write};

    // Eight lines with unit current ports at both ends. BᵀX is impedance.
    const M: usize = 8 * 8;
    const N: usize = 2 * M + 8;
    let [mut g, mut c] = [N; 2].map(Matrix::new);
    let [mut l, mut e] = [M; 2].map(Matrix::new);
    let mut ports = vec![vec![0.; N]; 16];
    for (p, port) in ports.iter_mut().enumerate() {
        let i = p % 8 + (p / 8) * 2 * M;
        port[i] = 1.;
        g.add(i, i, 1. / 50.);
    }
    for i in 0..N {
        g.add(i, i, 1e-5);
        c.add(i, i, 7e-15);
        if i % 8 != 0 {
            c.add(i, i - 1, -1.5e-15);
            c.add(i - 1, i, -1.5e-15);
        }
    }
    for j in 0..M {
        let i = j + (j / 8) * 8;
        for (u, v) in [(i, i + 8), (i + 8, i)] {
            g.add(u, u, 2.5);
            g.add(u, v, -2.5);
        }
        e.add(j, i + 8, 1.);
        e.add(j, i + 16, -1.);
        l.add(j, j, 40e-12);
        if j % 8 != 0 {
            l.add(j - 1, j, 6e-12);
            l.add(j, j - 1, 6e-12);
        }
    }
    let bus = Rlc::new(g, c, l, e, ports).unwrap();
    let rom = bus.reduce(&[(0., 3)], 1e-11, 4).unwrap();
    assert!(rom.reduced().states() < bus.states());
    let hz = [0., 1e6, 50e6, 100e6, 250e6, 500e6, 1e9, 2e9];
    let omega = hz.map(|f| f * TAU);
    let cert = rom.certify(&bus, &omega, 1e-12).unwrap();
    assert!(cert.min_eig_g > 0. && cert.min_eig_c > 0. && cert.min_eig_l > 0.);
    assert!(
        cert.min_passivity_margin > 0. && cert.max_relative_error <= 1e-7,
        "{cert:?}"
    );

    // Keep DC as a passive control. Inject a 10% calibration error at AC.
    let mut data = String::from(
        "[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] 16\n\
        [Number of Frequencies] 8\n[Network Data]\n",
    );
    for (f, z) in hz.into_iter().zip(rom.sweep(&omega).unwrap()) {
        write!(data, "{f}").unwrap();
        let gain = if f == 0. { 1. } else { 1.1 };
        for s in ts::convert(&z, Parameter::Z, Parameter::S, &[50.; 16]).unwrap() {
            write!(data, " {} {}", s.re * gain, s.im * gain).unwrap();
        }
        data.push('\n');
    }
    data.push_str("[End]\n");
    let raw = ts::parse_touchstone(&data, Some(16)).unwrap();
    assert!(raw.samples().last().unwrap().s[1].abs() > 1e-4);
    assert_eq!(ts::audit_passivity(&raw, 1).unwrap().violation_count, 7);
    let fixed = replay(|n| ts::enforce_passivity(&raw, 1e-9, 1., n).unwrap());
    assert_eq!(fixed.network.samples()[0], raw.samples()[0]);
    let after = ts::audit_passivity(&fixed.network, 8).unwrap();
    assert!(after.max_sigma > 1. - 2e-9 && after.max_sigma <= 1. + 1e-12);
    assert_eq!(after.violation_count, 0);
    assert!(after.max_reciprocity_defect < 1e-12);
}

// Use the last cycle's trough as the pad voltage for a short SRAM read.
fn buck_rail() -> Result<f64> {
    const T: f64 = 1. / 1_048_576.;
    let edge = T / 32.;
    let delay = T / 8.;
    let width = 15. * edge;
    let buck = parse_netlist(&format!(
        ".model n nmos level=1 vto=0.65 kp=200u
.model p pmos level=1 vto=-0.65 kp=200u
Vin in 0 2.8
Vgate gate 0 PULSE(2.8 0 {delay} {edge} {edge} {width} {T})
Mp sw gate in in p w=20m l=1u
Mn sw gate 0 0 n w=20m l=1u
L1 sw l 1u
Rw l out 65m
C1 out 0 4.7u
Rload out 0 1"
    ))?;
    let out = buck.node("out").unwrap();
    let cfg = Config {
        initial_step: T / 64.,
        max_step: T / 64.,
        adaptive: false,
        atol: 1e-11,
        rtol: 1e-8,
        ..Config::default()
    };
    let mut full = Simulator::new(buck, cfg, vec![], true)?;
    let plan = FixedClock {
        rtol: 1e-5,
        ..FixedClock::new(T, 128)
    };
    let env = run_fixed_clock(&full, plan).unwrap();
    assert!(env.strobes.len() < plan.cycles);
    for k in 0..plan.cycles {
        let stop = (k + 1) as f64 * T;
        let mut lo = full.voltage(out);
        let mut hi = lo;
        while full.time < stop {
            let (s, _) = full.step(stop)?;
            for x in [&s.first[..], &s.stage, &s.last, &full.x] {
                let v = x[out.0];
                assert!(v.is_finite());
                lo = lo.min(v);
                hi = hi.max(v);
            }
            full.recycle_step(s);
        }
        let ripple = env.ripple(k, out).unwrap();
        let error = (ripple / (hi - lo) - 1.).abs();
        assert!(
            hi > lo && error < 0.005,
            "cycle {k}, relative ripple error {error:e}"
        );
    }
    full.finish_transient()?;
    Ok(env.strobes.last().unwrap().range[out.0].0)
}

fn grid_drop(workers: usize) -> f64 {
    const N: u32 = 20 * 20;
    let mut edges = vec![(0, N, Branch { g: 10., c: 0. })];
    for i in 0..N {
        edges.push((i, N, Branch { g: 0., c: 1e-12 }));
        for stride in [1, 20] {
            if i >= stride && (stride == 20 || i % 20 != 0) {
                edges.push((i, i - stride, Branch { g: 5., c: 25e-15 }));
            }
        }
    }
    // Backward Euler in V - Vpad coordinates. Switch the remote bank on and off.
    let alpha = READ_TIME.recip();
    let mut grid = SaAmg::build(N as usize, edges, alpha, workers).unwrap();
    assert!(grid.prolongator(0).unwrap().nnz() > N as usize);
    let mut last = vec![0.; N as usize];
    let cfg = AmgOptions::default();
    let [idle, load, recovery] = [1e-6, 8e-3, 1e-6].map(|sink| {
        let mut rhs = vec![-1e-6; N as usize];
        *rhs.last_mut().unwrap() = -sink;
        let hist: Vec<_> = last.iter().map(|v| -alpha * v).collect();
        let s = grid.solve(&rhs, &hist, cfg).unwrap();
        assert!(s.relative_residual <= cfg.tol_r && s.relative_kcl <= cfg.tol_i);
        last = s.voltage;
        -*last.last().unwrap()
    });
    assert!(0. < idle && idle < recovery && recovery < load && load < 0.1);
    load
}

fn cell() -> Cell6T {
    let mos = PINS.map(|pins| {
        let (kind, width, kp) = match pins {
            [_, _, VDD, _] => (Pmos, 0.8, 90e-6),
            [_, WL, _, _] => (Nmos, 1.2, 180e-6),
            _ => (Nmos, 2., 180e-6),
        };
        Mos1 {
            w: width * 1e-6,
            l: 180e-9,
            vth: 0.34,
            kp,
            lambda: 0.04,
            cox: 3e-3,
            cj: width * 0.16e-15,
            ..Mos1::level1(kind, pins)
        }
    });
    Cell6T {
        mos,
        storage_cap: 5e-15,
    }
}

#[test]
fn buck_through_transient_grid_to_dormant_sram() -> Result<()> {
    // The array has an ideal supply, so hold the worst loaded voltage for one read.
    let rail = buck_rail()? - replay(grid_drop);
    assert!((1.05..1.35).contains(&rail));
    let bank = (0..8)
        .map(|c| (0..16).map(|r| (cell(), (c + r) % 2 == 1)).collect())
        .collect();
    let array = DormancyArrayFx::new(rail, BL_CAP, cell().mos[1].clone(), bank)?;
    let steps: Vec<_> = (1..=10)
        .map(|i| ArrayStep {
            dt: READ_TIME / 10.,
            precharge_n: rail,
            wordlines: [(0, rail * i.min(4) as f64 / 4.)].into(),
            ..Default::default()
        })
        .collect();
    let config = DormancyConfig {
        wake_i_tol: 1e-6,
        ..Default::default()
    };
    let read = replay(|n| array.run(&steps, config, n).unwrap());
    assert_eq!(read.columns.len(), 8);
    assert!(read.audit.dormant_fraction > 0.9 && read.audit.template_convolutions > 0);
    assert!(read.audit.max_accepted_kcl_defect <= config.wake_i_tol);
    for (c, wave) in read.columns.iter().enumerate() {
        let sample = wave.last().unwrap();
        let low = c % 2;
        assert!(sample.bitlines[1 - low] - sample.bitlines[low] > 0.075);
        let [(0, q)] = sample.active[..] else {
            panic!("expected only row 0 awake")
        };
        assert!(q[low] < 0.3 * rail && q[1 - low] > 0.9 * rail);
    }
    Ok(())
}

fn read_cell(offsets: &[f64]) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let nodes = ["q", "qb", "bl", "blb", "wl", "vdd"].map(|name| b.node(name));
    assert_eq!(nodes, [Q, QB, BL, BLB, WL, VDD]);
    b.voltage(VDD, GROUND, Source::Dc(DD));
    b.voltage(WL, GROUND, Source::Pwl(vec![(0., 0.), (8e-12, DD)]));
    for n in [BL, BLB] {
        b.resistor(n, VDD, 100e3);
        b.capacitor(n, GROUND, BL_CAP);
    }
    b.ic(QB, DD);
    b.nodeset("q", 0.);
    let latch = cell();
    for n in [Q, QB] {
        b.capacitor(n, GROUND, latch.storage_cap);
    }
    for (mut m, dv) in latch.mos.into_iter().zip(offsets) {
        m.vth += dv;
        b.mos1(m);
    }
    b.build()
}

#[test]
fn shared_grid_read_margins_order_audited_offset_tails() -> Result<()> {
    use zams_solve::batched_mc::{Options, ReferenceGrid, LANE};
    use zams_solve::high_sigma::{chi_survival, AuditConfig, EvalOutcome, Proposal};
    assert_eq!(LANE, 8);
    let cfg = Config {
        initial_step: 1e-13,
        max_step: 3e-13,
        rtol: 1e-5,
        atol: 1e-5,
        ..Default::default()
    };
    let grid = ReferenceGrid::capture(read_cell(&[0.; 6])?, cfg, READ_TIME)?;
    let ids: Vec<_> = (0..64).collect();
    let (mut margins, _) = replay(|workers| {
        let options = Options {
            workers,
            seed: 0x4306,
            ..Default::default()
        };
        let samples = grid.run(&ids, &[0.015; 6], options, read_cell).unwrap();
        assert_eq!(samples.len(), ids.len());
        let mut words = vec![];
        let mut signals = vec![];
        for (s, id) in samples.iter().zip(&ids) {
            assert_eq!(s.sample_id, *id);
            assert_eq!(s.waveform.len(), grid.times().len());
            assert!(s.bailout.is_none() && s.chord_solves >= 2 * (grid.times().len() - 1));
            words.push(s.chord_solves as u64);
            words.extend(s.waveform.iter().flatten().copied().map(bits));
            let x = s.waveform.last().unwrap();
            assert!(x[Q.0] < 0.3 * DD && x[QB.0] > 0.9 * DD);
            signals.push(x[BLB.0] - x[BL.0]);
        }
        (signals, words)
    });
    margins.sort_by(f64::total_cmp);

    // Exact conditional event given each cell's measured differential and
    // an independent Gaussian input offset of the sense amplifier.
    let tails = [margins[0], margins[32], margins[63]].map(|dv| {
        let sigma = 0.045;
        let z = dv / sigma;
        assert!((3.0..5.0).contains(&z), "sense threshold {z}σ");
        let mut p = Proposal::new(430, 1);
        p.centers.push(vec![z]);
        let (report, _) = replay(|workers| {
            let oracle = |x: &[f64]| EvalOutcome::Margin(sigma * x[0] - dv);
            let config = AuditConfig::new(10_000, workers);
            let audit = p.audited_estimate(config, oracle, None).unwrap();
            let probabilities = [audit.importance.estimate.p, audit.subset.estimate.p];
            (audit, probabilities.map(bits))
        });
        let a = report
            .verified_probability()
            .unwrap_or_else(|| panic!("{report:?}"));
        let b = report.subset.estimate.p;
        let exact = 0.5 * chi_survival(1, z);
        assert!(
            (a / exact - 1.).abs() < 0.1 && (b / exact - 1.).abs() < 0.35,
            "IS {a:e}, subset {b:e}, expected {exact:e}"
        );
        [a, b]
    });
    for i in 0..2 {
        assert!(tails[0][i] > tails[1][i] && tails[1][i] > tails[2][i]);
    }
    Ok(())
}
