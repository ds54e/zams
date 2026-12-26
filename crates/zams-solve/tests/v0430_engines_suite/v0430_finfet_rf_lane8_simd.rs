//! Independent bias perturbations, electrostatics and conservation checks.
//! Use --release -- --nocapture to see the untimed checks and the timings.
use std::{array::from_fn, hint::black_box, time::Instant};
use zams_solve::device::finfet_rf_simd::*;
use zams_solve::{MosType, Result};

type Bias = [f64; 4]; // D G S B
type Tile = [Lane8; 4];
const TYPES: [MosType; 2] = [MosType::Nmos, MosType::Pmos];
const K_Q: f64 = 1.380_649e-23 / 1.602_176_634e-19;

fn signed(v: Bias, kind: MosType) -> Bias {
    v.map(|x| if kind == MosType::Nmos { x } else { -x })
}

fn fin(kind: MosType) -> FinFetCmgParams {
    FinFetCmgParams {
        polarity: kind,
        u0: if kind == MosType::Nmos { 0.025 } else { 0.013 },
        ..Default::default()
    }
}
fn rf(kind: MosType) -> PspRfParams {
    PspRfParams {
        polarity: kind,
        u0: if kind == MosType::Nmos { 0.045 } else { 0.018 },
        ..Default::default()
    }
}

// Both families at cutoff, weak and moderate inversion, linear operation,
// saturation, reversed channel, and the zero drain-bias limit.
const POINTS: [Bias; 8] = [
    [0.35, -0.07, 0.02, -0.06],
    [0.27, 0.17, 0.01, -0.04],
    [0.20, 0.31, 0.03, -0.08],
    [0.41, 0.51, 0.02, -0.05],
    [0.09, 0.72, 0.03, -0.03],
    [0.70, 0.74, 0.01, -0.06],
    [-0.06, 0.64, 0.45, -0.12],
    [0.05, 0.59, 0.05, -0.04],
];

type Scalar<'a> = &'a dyn Fn(Bias) -> Evaluation;
fn models(mut check: impl FnMut(&str, MosType, Scalar<'_>, Scalar<'_>)) {
    for kind in TYPES {
        let f = FinFetCmgParams {
            cgdo: 0.,
            cgso: 0.,
            cjd: 0.,
            cjs: 0.,
            ..fin(kind)
        };
        let r = PspRfParams {
            cgdo: 0.,
            cgso: 0.,
            cjd: 0.,
            cjs: 0.,
            ..rf(kind)
        };
        check(
            "FinFET",
            kind,
            &|v| eval_finfet_scalar(&fin(kind), v).unwrap(),
            &|v| eval_finfet_scalar(&f, v).unwrap(),
        );
        check(
            "PSP",
            kind,
            &|v| eval_psp_rf_scalar(&rf(kind), v).unwrap(),
            &|v| eval_psp_rf_scalar(&r, v).unwrap(),
        );
    }
}

fn relative(a: f64, b: f64) -> f64 {
    assert!(a.is_finite() && b.is_finite());
    if a == b {
        0.
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

#[test]
fn all_terminal_jacobians_and_gate_distortion_derivatives() {
    models(|name, kind, eval, intrinsic| {
        let mut worst = 0.0_f64;
        for v in POINTS.map(|v| signed(v, kind)) {
            let at = eval(v);
            for j in 0..4 {
                // Eighth-order central difference. Subtract each pair first to
                // keep roundoff small even for the weak cross-capacitances.
                const H: f64 = 1. / 2048.;
                const W: [f64; 4] = [4. / 5., -1. / 5., 4. / 105., -1. / 280.];
                let pair = |i: usize, direction: f64| {
                    let mut b = v;
                    b[j] += direction * H * (i + 1) as f64;
                    let mut y = eval(b);
                    // The opposite terminal's junction and overlap are
                    // constant in this sweep. Remove that DC offset before
                    // differencing the tiny off-state channel charge.
                    if (j == 0 || j == 2) && v[1].abs() < 0.25 {
                        y.charge[2 - j] = intrinsic(b).charge[2 - j];
                    }
                    y
                };
                let samples: [_; 4] = from_fn(|i| (pair(i, 1.), pair(i, -1.)));
                let diff = |f: &dyn Fn(&Evaluation) -> f64| {
                    samples
                        .iter()
                        .zip(W)
                        .map(|((a, b), w)| w * (f(a) - f(b)))
                        .sum::<f64>()
                        / H
                };
                for i in 0..4 {
                    for (what, exact, fd) in [
                        ("G", at.g[i][j], diff(&|e| e.current[i])),
                        ("C", at.c[i][j], diff(&|e| e.charge[i])),
                    ] {
                        let err = relative(exact, fd);
                        worst = worst.max(err);
                        assert!(err < 1e-9, "{name} {kind:?} {v:?} {what}[{i},{j}] {exact:e} vs {fd:e}, relative {err:e}");
                    }
                }
                if j == 1 {
                    for (what, exact, fd) in [
                        ("gm2", at.gm2, diff(&|e| e.g[0][1])),
                        ("gm3", at.gm3, diff(&|e| e.gm2)),
                    ] {
                        let err = relative(exact, fd);
                        assert!(
                            err < 1e-8,
                            "{name} {kind:?} {v:?} {what} {exact:e} vs {fd:e}, relative {err:e}"
                        );
                    }
                }
            }
        }
        eprintln!("{name} {kind:?} max relative Jacobian error {worst:.3e}");
    });
}

fn conservation(y: &Evaluation) {
    assert_eq!(y.current.iter().sum::<f64>(), 0.);
    assert_eq!(y.charge.iter().sum::<f64>(), 0.);
    for matrix in [&y.g, &y.c] {
        for j in 0..4 {
            let sum = matrix[j].iter().sum::<f64>().abs();
            let scale = matrix[j].iter().map(|x| x.abs()).sum::<f64>();
            assert!(sum < 1e-14 && sum <= 8. * f64::EPSILON * scale);
            assert_eq!(matrix.iter().map(|row| row[j]).sum::<f64>(), 0.);
        }
    }
}

#[test]
fn ward_dutton_kcl_and_bias_translation() {
    models(|_, kind, eval, _| {
        for v in POINTS.map(|v| signed(v, kind)) {
            let y = eval(v);
            conservation(&y);
            let translated = eval(v.map(|x| x + 0.25));
            for i in 0..4 {
                assert!(relative(y.current[i], translated.current[i]) < 1e-12);
                assert!(relative(y.charge[i], translated.charge[i]) < 1e-12);
            }
            if v[0] != v[2] {
                assert!(y.current[0] * (v[0] - v[2]) > 0.);
            }
        }
    })
}

#[test]
fn gummel_symmetry_and_smooth_zero_bias_limit() {
    models(|name, kind, eval, _| {
        for gate in [0.15, 0.36, 0.68, 1.05] {
            let at = |v: f64| eval(signed([v, gate, -v, -0.09], kind));
            let zero = at(0.);
            assert_eq!(zero.current[0], 0.);
            assert_eq!([zero.g[0][1], zero.gm2, zero.gm3], [0.; 3]);
            assert!(zero.g[0][0] > 0.);
            for v in [1e-9, 1e-6, 1e-3, 0.015, 0.15, 0.45] {
                let (a, b) = (at(v), at(-v));
                assert_eq!(a.current[0], -b.current[0]);
                assert_eq!(a.g[0][1], -b.g[0][1]);
                assert_eq!(a.gm2, -b.gm2);
                assert_eq!(a.gm3, -b.gm3);
                assert_eq!(a.g[0][0], -b.g[0][2]);
                assert_eq!(a.charge[0], b.charge[2]);
            }
            let derivatives = |e: Evaluation| [e.g[0][1], e.g[0][0], e.gm2, e.gm3];
            // The directional slope is even. Its quadratic coefficient
            // tends to half the third derivative. An |Vds| knee would
            // instead double this estimate on every step halving.
            let cubic = |h: f64| {
                let e = at(h);
                (e.g[0][0] - e.g[0][2] - 2. * zero.g[0][0]) / (h * h)
            };
            assert!(relative(cubic(1e-4), cubic(5e-5)) < 1e-3);
            for sign in [-1., 1.] {
                let center = derivatives(zero);
                let far = derivatives(at(sign * 1e-5));
                let near = derivatives(at(sign * 1e-9));
                for j in 0..4 {
                    let delta = (near[j] - center[j]).abs();
                    let reference = (far[j] - center[j]).abs();
                    assert!(
                        delta <= 0.001 * reference + 1e-14 * center[j].abs(),
                        "{name} {kind:?} {gate} derivative {j}: {delta:e} / {reference:e}"
                    );
                }
            }
        }
    })
}

#[test]
fn psp_signed_surface_potential_equation_including_flat_band() {
    for kind in TYPES {
        for temp_k in [233., 300., 398.] {
            let p = PspRfParams { temp_k, ..rf(kind) };
            let t = K_Q * temp_k;
            for d in [-0.45, 0., 0.035, 0.7, 1.25] {
                let s = 0.;
                let dibl = p.eta0 * ((d * d + t * t).sqrt() - t);
                for over in [
                    -1.1, -0.2, -0.015, -1e-8, 0., 1e-8, 0.01, 0.4, 0.88, 1.3, 1.8, 2.1, 2.5,
                ] {
                    let g = p.vfb + over - dibl;
                    let y = eval_psp_rf_scalar(&p, signed([d, g, s, 0.], kind)).unwrap();
                    for (psi, vch) in y.psi.into_iter().zip([d, s]) {
                        assert!(psi * over >= -1e-29 && psi.abs() <= over.abs() + 1e-14);
                        let surface = t
                            * ((-psi / t).exp_m1()
                                + psi / t
                                + (-(2. * p.phi_f + vch) / t).exp()
                                    * ((psi / t).exp_m1() - psi / t));
                        let residual = (over - psi).powi(2) - p.gamma * p.gamma * surface;
                        assert!(
                            residual.abs() < 3e-14,
                            "{kind:?} {temp_k} {over} {vch} {psi}: {residual:e}"
                        );
                    }
                    conservation(&y);
                }
            }
        }
    }
}

fn compare(a: &Evaluation, b: &Evaluation) {
    let words = |e: &Evaluation| {
        let mut words = [0; 44];
        for (dest, x) in words.iter_mut().zip(
            e.current
                .iter()
                .chain(&e.charge)
                .chain(e.g.iter().flatten())
                .chain(e.c.iter().flatten())
                .chain(&e.psi)
                .chain([&e.gm2, &e.gm3]),
        ) {
            *dest = x.to_bits();
        }
        words
    };
    assert_eq!(words(a), words(b));
}

fn inputs(n: usize, kind: MosType) -> Vec<Bias> {
    (0..n)
        .map(|i| {
            let mut v = POINTS[i % 8];
            v[1] += (i / 8 % 1024) as f64 / 4096.;
            v[0] += ((i * 37) % 257) as f64 / 4096.;
            signed(v, kind)
        })
        .collect()
}

fn transpose(v: &[Bias]) -> Tile {
    from_fn(|j| from_fn(|i| v[i][j]))
}

fn parity(
    kind: MosType,
    scalar: impl Fn(Bias) -> Result<Evaluation>,
    packed: impl Fn(Tile) -> Result<Evaluation<Lane8>>,
    bank: impl Fn(&[Bias], usize) -> Result<Vec<Evaluation>>,
) {
    let v = inputs(8192 + 3, kind);
    let reference: Vec<_> = v.iter().map(|&x| scalar(x).unwrap()).collect();
    for (pack, expected) in v
        .as_chunks::<8>()
        .0
        .iter()
        .zip(reference.as_chunks::<8>().0)
    {
        let actual = packed(transpose(pack)).unwrap();
        for (i, e) in expected.iter().enumerate() {
            compare(&actual.lane(i), e);
        }
    }
    for threads in [1, 4, 8] {
        let result = bank(&v, threads).unwrap();
        assert_eq!(result.len(), v.len());
        for (a, e) in result.iter().zip(&reference) {
            compare(a, e);
        }
        assert!(bank(&[], threads).unwrap().is_empty());
    }
    assert!(bank(&v, 0).is_err());
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for j in 0..4 {
            let mut bad = v[..67].to_vec();
            bad[66][j] = x;
            assert!(scalar(bad[66]).is_err());
            assert!(packed(transpose(&bad[59..])).is_err());
            assert!(bank(&bad, 4).is_err());
        }
    }
}

#[test]
fn scalar_lane8_and_one_four_eight_workers_match_every_bit() {
    for kind in TYPES {
        let p = fin(kind);
        parity(
            kind,
            |v| eval_finfet_scalar(&p, v),
            |v| eval_finfet_lane8(&p, v),
            |v, n| eval_finfet_bank(&p, v, n),
        );
        let p = rf(kind);
        parity(
            kind,
            |v| eval_psp_rf_scalar(&p, v),
            |v| eval_psp_rf_lane8(&p, v),
            |v, n| eval_psp_rf_bank(&p, v, n),
        );
    }
}

#[test]
fn fail_closed_for_invalid_cards_and_overflow() {
    for x in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let f = FinFetCmgParams::default();
        for p in [
            FinFetCmgParams { nfin: x, ..f },
            FinFetCmgParams { hfin: x, ..f },
            FinFetCmgParams { tfin: x, ..f },
            FinFetCmgParams { l_eff: x, ..f },
            FinFetCmgParams { eot: x, ..f },
            FinFetCmgParams { temp_k: x, ..f },
            FinFetCmgParams { nfactor: x, ..f },
        ] {
            assert!(eval_finfet_scalar(&p, POINTS[0]).is_err());
            assert!(eval_finfet_lane8(&p, transpose(&POINTS)).is_err());
            assert!(eval_finfet_bank(&p, &[], 4).is_err());
        }
        let r = PspRfParams::default();
        for p in [
            PspRfParams { w_eff: x, ..r },
            PspRfParams { l_eff: x, ..r },
            PspRfParams { eot: x, ..r },
            PspRfParams { temp_k: x, ..r },
            PspRfParams { gamma: x, ..r },
            PspRfParams { vsat: x, ..r },
        ] {
            assert!(eval_psp_rf_scalar(&p, POINTS[0]).is_err());
            assert!(eval_psp_rf_lane8(&p, transpose(&POINTS)).is_err());
            assert!(eval_psp_rf_bank(&p, &[], 4).is_err());
        }
    }
    let v = [f64::MAX, 0., -f64::MAX, 0.];
    assert!(eval_finfet_scalar(&FinFetCmgParams::default(), v).is_err());
    assert!(eval_psp_rf_scalar(&PspRfParams::default(), v).is_err());
}

// Time only the public evaluation calls, with the same biases and all
// returned words consumed. Elapsed time is diagnostic, never a CI gate.
#[test]
fn single_core_throughput_8192() {
    if cfg!(debug_assertions) {
        return;
    }
    let devices = inputs(8192, MosType::Nmos);
    let tiles: Vec<_> = devices
        .as_chunks::<8>()
        .0
        .iter()
        .map(|pack| transpose(pack))
        .collect();
    assert_eq!(tiles.len(), 1024);
    let measure = |name: &str,
                   scalar: &dyn Fn(Bias) -> Evaluation,
                   packed: &dyn Fn(Tile) -> Evaluation<Lane8>| {
        let run = |lanes: bool| {
            let start = Instant::now();
            if lanes {
                for &v in &tiles {
                    black_box(packed(black_box(v)));
                }
            } else {
                for &v in &devices {
                    black_box(scalar(black_box(v)));
                }
            }
            start.elapsed().as_secs_f64() * 1e9 / devices.len() as f64
        };
        run(false);
        run(true);
        let rounds: [[_; 2]; 9] = from_fn(|i| {
            let first = i % 2 == 0;
            let (a, b) = (run(first), run(!first));
            if first {
                [b, a]
            } else {
                [a, b]
            }
        });
        let [a, b] = [0, 1].map(|j| {
            let mut times = rounds.map(|pair| pair[j]);
            times.sort_by(f64::total_cmp);
            times[4]
        });
        eprintln!(
            "{name} 8192 devices, median ns/device scalar {a:.2} Lane8 {b:.2}, {:.2}x",
            a / b
        );
    };
    let f = fin(MosType::Nmos);
    measure("FinFET", &|v| eval_finfet_scalar(&f, v).unwrap(), &|v| {
        eval_finfet_lane8(&f, v).unwrap()
    });
    let p = rf(MosType::Nmos);
    measure("PSP", &|v| eval_psp_rf_scalar(&p, v).unwrap(), &|v| {
        eval_psp_rf_lane8(&p, v).unwrap()
    });
}

#[test]
fn current_increases_through_pinch_off_and_fin_count_scales_the_channel() {
    models(|name, kind, eval, _| {
        for gate in [0.2, 0.5, 0.7, 0.9, 1.1] {
            let mut last = 0.;
            for k in 1..=120 {
                let v = signed([k as f64 / 100., gate, 0., 0.], kind);
                let y = eval(v);
                let current = y.current[0].abs();
                assert!(current > last && y.g[0][0] > 0., "{name} {kind:?} {v:?}");
                last = current;
            }
        }
    });
    let p = FinFetCmgParams::default();
    let twice = FinFetCmgParams {
        nfin: 2. * p.nfin,
        cjd: 2. * p.cjd,
        cjs: 2. * p.cjs,
        ..p
    };
    for v in POINTS {
        let a = eval_finfet_scalar(&p, v).unwrap();
        let b = eval_finfet_scalar(&twice, v).unwrap();
        assert_eq!(a.current.map(|x| x * 2.), b.current);
        assert_eq!(a.charge.map(|x| x * 2.), b.charge);
    }
}

// Independently integrate the Ward–Dutton moment along the channel. The
// endpoints are in volts and the charge density is -Cox*m(z).
fn moment(a: f64, b: f64, nt: f64) -> f64 {
    const STEPS: usize = 8192;
    (0..=STEPS)
        .map(|i| {
            let z = i as f64 / STEPS as f64;
            let m = (z * (a + nt).powi(2) + (1. - z) * (b + nt).powi(2)).sqrt() - nt;
            let weight = if i == 0 || i == STEPS {
                1.
            } else if i % 2 == 0 {
                2.
            } else {
                4.
            };
            weight * z * m
        })
        .sum::<f64>()
        / (3. * STEPS as f64)
}

#[test]
fn terminal_charges_match_numerical_ward_dutton_moments() {
    let f = FinFetCmgParams {
        cgdo: 0.,
        cgso: 0.,
        cjd: 0.,
        cjs: 0.,
        ..Default::default()
    };
    let p = PspRfParams {
        cgdo: 0.,
        cgso: 0.,
        cjd: 0.,
        cjs: 0.,
        ..Default::default()
    };
    let oxide = |w: f64, l: f64, eot: f64| 3.9 * 8.854_187_812_8e-12 * w * l / eot;
    let cf = oxide(f.nfin * (2. * f.hfin + f.tfin), f.l_eff, f.eot);
    let cp = oxide(p.w_eff, p.l_eff, p.eot);
    for v in [
        [0.08, 0.9, 0., 0.],
        [0.65, 0.85, 0., 0.],
        [0.02, 0.78, 0.5, 0.],
    ] {
        let [d, g, s, _] = v;
        let yf = eval_finfet_scalar(&f, v).unwrap();
        let yp = eval_psp_rf_scalar(&p, v).unwrap();
        let t = K_Q * f.temp_k;
        let nt = f.nfactor * t;
        let gate = g + f.eta0 * (((d - s).powi(2) + t * t).sqrt() - t);
        let fin_sheet = [d, s].map(|ch| {
            let z = (gate - f.vth0 - f.nfactor * ch) / nt;
            let (mut lo, mut hi) = (0.0_f64, 1. + z.max(0.));
            for _ in 0..96 {
                let w = (lo + hi) * 0.5;
                if w + w.ln() > z {
                    hi = w;
                } else {
                    lo = w;
                }
            }
            nt * (lo + hi) * 0.5
        });
        let t = K_Q * p.temp_k;
        let rf_sheet = from_fn(|i| {
            let psi = yp.psi[i];
            let bulk = psi + t * (-psi / t).exp();
            let free = t * ((psi - 2. * p.phi_f - [d, s][i]) / t).exp();
            p.gamma * ((bulk + free).sqrt() - bulk.sqrt())
        });
        for (y, [md, ms], thermal, cap) in [(yf, fin_sheet, nt, cf), (yp, rf_sheet, t, cp)] {
            assert!(relative(-y.charge[0], cap * moment(md, ms, thermal)) < 1e-9);
            assert!(relative(-y.charge[2], cap * moment(ms, md, thermal)) < 1e-9);
        }
    }
}
