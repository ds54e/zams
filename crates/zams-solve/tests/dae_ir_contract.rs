//! Check the IR against the shipped physical equations at identical biases.
//! A small cell permits checking every matrix coordinate, including zeros.
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::path::Path;
use zams_solve::dae_ir::{
    adjoint, Assembly, Bsim4, Builder, Capacitor, Circuit, DaeEvalContract as At, Diode, Entry,
    EvalMode, GenericAssembler, LevelOne, Mos1Param, ParamId, Resistor, GROUND, PERMANENT_SHUNT_S,
};
use zams_solve::linear::{Backend, Matrix, SparseFactor};
use zams_solve::Complex64 as Z;
use zams_solve::{self as z, DeviceEval, Mos1, MosType, Node, Result};

type Ir = Circuit<GenericAssembler>;
const X: [f64; 3] = [0.375, 0.875, 0.0625];
const P: [f64; 5] = [1024., 300., 1. / (1_u64 << 46) as f64, 4e-13, 1.2];
const HZ: [f64; 2] = [10., 1e9];

fn shipped(loads: usize, native: Option<&Path>) -> Result<z::Circuit> {
    shipped_with_instances(loads, native, 1)
}

fn shipped_with_instances(
    loads: usize,
    native: Option<&Path>,
    instances: usize,
) -> Result<z::Circuit> {
    let mut b = z::parse_spice_str("IR cell\n.options gmin=0", None)?.builtin_builder()?;
    let [d, g, s] = ["d", "g", "s"].map(|name| b.node(name));
    assert_eq!([d, g, s], [Node(0), Node(1), Node(2)]);
    b.resistor(d, z::GROUND, P[0]);
    b.resistor(s, z::GROUND, P[0]);
    for _ in 0..loads {
        b.resistor(g, z::GROUND, P[0]);
        b.capacitor(g, z::GROUND, P[2]);
    }
    b.diode_model(
        d,
        z::GROUND,
        z::DiodeModel {
            isat: P[3],
            vt: P[4] * 0.02585,
            ..Default::default()
        },
    )?;
    let mut m = Mos1::new(MosType::Nmos, d, g, s, z::GROUND);
    m.gmin = 0.;
    m.gamma = 0.32;
    m.kf = 1e-29;
    b.named_mos1("m1", m);
    if let Some(path) = native {
        add_bsim4(&mut b, path, [d, g, s], instances)?;
    }
    b.build()
}

fn add_bsim4(
    b: &mut z::CircuitBuilder,
    path: &Path,
    [d, g, s]: [Node; 3],
    instances: usize,
) -> Result<()> {
    const SHA: &str = "7bcbd269ec9af017b128abdbecc70da8cdbaab7a36d632fdfc02d9a0fdeff8cd";
    // SAFETY: the loader verifies the Stage 2 Berkeley adapter image before dlopen.
    unsafe { b.load_osdi_library_with_sha256(path, Some(SHA))? };
    for _ in 0..instances {
        b.add_osdi_instance(
            "bsim4_ecl",
            &[
                ("type".into(), 1.),
                ("vth0".into(), 0.45),
                ("k1".into(), 0.53),
                ("k2".into(), -0.0186),
                ("tnoimod".into(), 0.),
                ("fnoimod".into(), 0.),
                ("kf".into(), 1e-27),
            ],
            &[],
            &[("w".into(), 2e-6), ("l".into(), 0.5e-6)],
            &[d, g, s, z::GROUND],
            27.,
        )?;
    }
    Ok(())
}

fn bind(reference: &z::Circuit, loads: usize, workers: usize) -> Result<Ir> {
    bind_at_vto(reference, loads, workers, 0.)
}

fn bind_at_vto(reference: &z::Circuit, loads: usize, workers: usize, delta: f64) -> Result<Ir> {
    let mut b = Builder::new(X.len(), P.len(), workers);
    let load = |i| Resistor {
        pins: [i, GROUND],
        resistance: 0,
        kelvin: 1,
    };
    b.push(load(0));
    b.push(load(2));
    for _ in 0..loads {
        b.push(load(1));
        b.push(Capacitor {
            pins: [1, GROUND],
            capacitance: 2,
            cubic: 0.,
        });
    }
    b.push(Diode {
        pins: [0, GROUND],
        saturation: 3,
        ideality: 4,
        kf: 0.,
        af: 1.,
    });
    // Q takes the MOS1 term before native charge. C takes it last.
    let mut m = reference.mos1_instance("m1").unwrap().clone();
    m.vth += delta;
    b.push_with_capacitance_rank(LevelOne::new(m), usize::MAX);
    if reference.osdi_model_info(0).is_some() {
        b.push(Bsim4::new(reference.osdi_probe_arena(0)?));
    }
    Ok(b.build())
}

fn compare(reference: &z::Circuit, loads: usize) -> Result<()> {
    for workers in [1, 4, 8] {
        let mut ir = bind(reference, loads, workers)?;
        assert_eq!(ir.assembly_threads(), if loads == 1 { 1 } else { workers });
        // Reuse the same slots through forward, reverse and cutoff biases.
        for x in [X, [X[2], X[1], X[0]], [X[0], 0.125, X[2]]] {
            let check = |a: &Assembly, key, expected: f64| {
                let v = a.get(key);
                assert!(v.is_finite());
                assert_eq!(
                    v.to_bits(),
                    expected.to_bits(),
                    "{workers}T {key:?} at {x:?}, got {v:e}, expected {expected:e}"
                );
            };
            let f = reference.dc_residual(0., &x)?;
            let q = reference.charges(&x)?;
            let (j, c) = reference.ac_jacobians(0., &x)?;
            let clean = ir.assemble(At::new(EvalMode::CleanAudit, &x, &P));
            assert!(!clean.limited);
            for row in 0..X.len() {
                check(clean, Entry::F(row), f[row]);
                check(clean, Entry::Q(row), q[row]);
            }
            let ac = ir.assemble(At::new(EvalMode::Ac, &x, &P));
            assert!(!ac.limited);
            for row in 0..X.len() {
                for col in 0..X.len() {
                    check(ac, Entry::J(row, col), j.get(row, col));
                    check(ac, Entry::C(row, col), c.get(row, col));
                }
            }
        }
    }
    Ok(())
}

// Independently score the current and charge derivatives on every row.
// The direction moves all three terminals, including the body-effect bias.
fn directional(ir: &mut Ir) {
    let dx = [0.6, -1.6, -0.25];
    let a = ir.assemble(At::new(EvalMode::Ac, &X, &P));
    let product = |entry: fn(usize, usize) -> Entry| -> [f64; 3] {
        std::array::from_fn(|i| {
            dx.iter()
                .enumerate()
                .map(|(j, d)| d * a.get(entry(i, j)))
                .sum()
        })
    };
    let derivatives = [product(Entry::J), product(Entry::C)];
    let mut sample = |h: f64| -> [[f64; 3]; 2] {
        let x: [f64; 3] = std::array::from_fn(|i| X[i] + h * dx[i]);
        let a = ir.assemble(At::new(EvalMode::CleanAudit, &x, &P));
        assert!(!a.limited);
        [
            std::array::from_fn(|i| a.get(Entry::F(i))),
            std::array::from_fn(|i| a.get(Entry::Q(i))),
        ]
    };
    for h in [1e-5, 1e-6] {
        let (lo, hi) = (sample(-h), sample(h));
        for (k, name) in ["F", "Q"].into_iter().enumerate() {
            for (i, &d) in derivatives[k].iter().enumerate() {
                let fd = (hi[k][i] - lo[k][i]) / (2. * h);
                assert!(
                    d != 0. && (fd - d).abs() <= 1e-6 * d.abs(),
                    "{name}[{i}] h={h}: {fd} vs {d}"
                );
            }
        }
    }
}

// Each additional gate load contributes two instances. With 4096 loads,
// even the smallest of eight partitions reaches the 1024-device threshold.
fn exercise_cell(native: Option<&Path>) -> Result<()> {
    for loads in [1, 4096] {
        let reference = shipped(loads, native)?;
        compare(&reference, loads)?;
        if loads == 1 {
            directional(&mut bind(&reference, loads, 4)?);
            if native.is_some() {
                assert_eq!(reference.osdi_model_info(0).unwrap().name, "bsim4_ecl");
                bsim4_noise(&reference)?;
            }
        }
    }
    Ok(())
}

#[test]
fn r_c_d_mos1_match_shipped_bits_and_directions() -> Result<()> {
    exercise_cell(None)
}

#[test]
fn mos1_channel_includes_thermal_and_flicker() -> Result<()> {
    let reference = shipped(1, None)?;
    let m = reference.mos1_instance("m1").unwrap();
    let local = [X[0], X[1], X[2], 0.];
    let thermal = m.white_noise_sources(&local)?[0].2;
    let law = m.flicker_noise_sources(&local)?[0].2;
    assert!(thermal > 0. && law.pwr > 0. && law.exp == 1.);
    let mut ir = bind(&reference, 1, 1)?;
    for hz in HZ {
        let a = ir.assemble(At::noise(&X, &P, hz));
        assert_eq!(a.get(Entry::Noise(0, 2)), thermal + law.pwr / hz);
    }
    Ok(())
}

// Read the descriptor's individual sources before the IR groups them by
// terminal pair. Only channel thermal and flicker share the drain-source pair.
fn bsim4_noise(reference: &z::Circuit) -> Result<()> {
    let mut probe = reference.osdi_probe_arena(0)?;
    let local: Vec<_> = probe
        .scatter()
        .local_to_external
        .iter()
        .map(|&i| X[i as usize])
        .collect();
    let tape = probe.noise_tape(&local, &HZ).unwrap();
    let source = |kind| {
        tape.sources()
            .iter()
            .position(|(name, p, n)| name == kind && (*p, *n) == (0, 2))
            .unwrap()
    };
    let thermal = source("thermal");
    let flicker = source("flicker");
    let mut b = Builder::<GenericAssembler>::new(X.len(), 0, 1);
    b.push(Bsim4::new(reference.osdi_probe_arena(0)?));
    let mut ir = b.build();
    for (i, hz) in HZ.into_iter().enumerate() {
        let psd = tape.densities(i).unwrap();
        assert!(psd[thermal] > 0. && psd[flicker] > 0.);
        let a = ir.assemble(At::noise(&X, &[], hz));
        assert_eq!(a.get(Entry::Noise(0, 2)), psd[thermal] + psd[flicker]);
    }
    assert!(tape.densities(0).unwrap()[flicker] > tape.densities(1).unwrap()[flicker]);
    Ok(())
}

#[test]
fn mixed_bsim4_cell_matches_shipped_on_caller_and_workers() -> Result<()> {
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if osdi_dir::configured_dir().is_none() && !path.try_exists().unwrap() {
        eprintln!("BSIM4 test skipped, set ZAMS_OSDI_DIR to the Stage 2 bundle");
        return Ok(());
    }
    exercise_cell(Some(&path))
}

type Column = (Vec<f64>, Vec<f64>);

fn sample(ir: &mut Ir, x: &[f64], p: &[f64]) -> Column {
    let a = ir.assemble(At::new(EvalMode::CleanAudit, x, p));
    let rows = |key: fn(usize) -> Entry| (0..x.len()).map(|i| a.get(key(i))).collect();
    (rows(Entry::F), rows(Entry::Q))
}

// Score both laws independently, including a relative test so tiny Q
// derivatives cannot pass by returning zero. Halving h divides O(h²)
// truncation error by four. Affine responses hit roundoff immediately.
fn check_column(id: ParamId, scale: f64, dp: Column, mut eval: impl FnMut(f64) -> Column) {
    assert!(dp.0.iter().chain(&dp.1).any(|&v| v != 0.));
    let errors = [
        1e-2,
        5e-3,
        2.5e-3,
        1.25e-3,
        6.25e-4,
        3.125e-4,
        1.5625e-4,
        7.8125e-5,
        3.90625e-5,
        1.953125e-5,
    ]
    .map(|step| {
        let h = scale * step;
        let (lo, hi) = (eval(-h), eval(h));
        [(&dp.0, lo.0, hi.0), (&dp.1, lo.1, hi.1)].map(|(analytic, lo, hi)| {
            let mut norm = 0_f64;
            let mut err = 0_f64;
            for ((&d, a), b) in analytic.iter().zip(lo).zip(hi) {
                let fd = (b - a) / (2. * h);
                assert!(d.is_finite() && fd.is_finite());
                norm = norm.max(d.abs());
                err = err.max((d - fd).abs());
            }
            if norm == 0. {
                assert_eq!(err, 0.);
            }
            err / norm.clamp(f64::MIN_POSITIVE, 1.)
        })
    });
    for k in 0..2 {
        let e = errors.map(|pair| pair[k]);
        assert!(
            e.windows(2).any(|w| w[0].max(w[1]) <= 1e-10)
                || e.windows(3)
                    .any(|w| w[2] <= 1e-6
                        && w.windows(2).all(|p| (3.5..4.5).contains(&(p[0] / p[1])))),
            "{id:?} law {k}: {e:?}"
        );
    }
}

#[test]
fn shared_parameter_columns_converge_and_preserve_pending_trial() -> Result<()> {
    let x = [0.19, 0.065];
    let p = [4., 315., 0.7, 0.01, 1.2];
    let pins = [0, 1];
    let mut b = Builder::new(2, p.len(), 1);
    b.push(Resistor {
        pins,
        resistance: 0,
        kelvin: 1,
    });
    b.push(Capacitor {
        pins,
        capacitance: 2,
        cubic: 0.6,
    });
    b.push(Diode {
        pins,
        saturation: 3,
        ideality: 4,
        kf: 0.,
        af: 1.,
    });
    let mut ir = b.build();
    let at = At::new(EvalMode::Dc, &x, &p);
    assert!(ir.assemble(at).limited);
    for (i, &scale) in p.iter().enumerate() {
        let id = ParamId::Shared(i);
        check_column(id, scale, ir.assemble_dp(at, id)?, |delta| {
            let mut q = p;
            q[i] += delta;
            sample(&mut ir, &x, &q)
        });
    }
    assert!(ir.assemble_dp(at, ParamId::Shared(p.len())).is_err());
    assert!(ir
        .assemble_dp(
            at,
            ParamId::Mos1 {
                path: 0,
                parameter: Mos1Param::W
            }
        )
        .is_err());
    ir.accept();
    assert_eq!(ir.snapshot().biases(), [0., 0., 0.1]);
    Ok(())
}

#[test]
fn mos1_parameter_columns_include_intrinsic_and_overlap_charge() -> Result<()> {
    use Mos1Param::*;
    for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
        let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
        m.gamma = 0.32;
        m.gmin = 0.;
        m.multiplier = 2.5;
        let cell = |model| {
            let mut b = Builder::new(4, 0, 1);
            b.push(LevelOne::new(model));
            b.build()
        };
        let mut ir = cell(m.clone());
        for v in [[0.22, 1., 0.05, -0.1], [0.05, 0.8, 0.52, -0.1]] {
            let x = v.map(|v| v * sign);
            let at = At::new(EvalMode::CleanAudit, &x, &[]);
            for (parameter, scale) in [(W, m.w), (L, m.l), (Kp, m.kp), (Vto, m.vth)] {
                let id = ParamId::Mos1 { path: 0, parameter };
                check_column(id, scale, ir.assemble_dp(at, id)?, |delta| {
                    let mut probe = m.clone();
                    match parameter {
                        W => probe.w += delta,
                        L => probe.l += delta,
                        Kp => probe.kp += delta,
                        Vto => probe.vth += sign * delta,
                    }
                    sample(&mut cell(probe), &x, &[])
                });
            }
        }
    }
    Ok(())
}

#[test]
fn derivative_gather_is_bit_identical_on_real_workers() -> Result<()> {
    let mut baseline = None;
    for workers in [1, 4, 8] {
        let mut b = Builder::new(X.len(), P.len(), workers);
        for i in 0..8192 {
            let pins = [i % 3, (i / 7) % 3];
            match i % 5 {
                0 => b.push(Diode {
                    pins,
                    saturation: 3,
                    ideality: 4,
                    kf: 0.,
                    af: 1.,
                }),
                1 | 2 => b.push(Capacitor {
                    pins,
                    capacitance: 2,
                    cubic: 0.1,
                }),
                _ => b.push(Resistor {
                    pins,
                    resistance: 0,
                    kelvin: 1,
                }),
            }
        }
        let m = Mos1::new(MosType::Nmos, Node(0), Node(1), Node(2), z::GROUND);
        b.push(LevelOne::new(m));
        let mut ir = b.build();
        assert_eq!(ir.assembly_threads(), workers);
        let at = At::new(EvalMode::CleanAudit, &X, &P);
        let mut words = Vec::new();
        for id in (0..P.len()).map(ParamId::Shared).chain(
            [Mos1Param::W, Mos1Param::L, Mos1Param::Kp, Mos1Param::Vto].map(|parameter| {
                ParamId::Mos1 {
                    path: 8192,
                    parameter,
                }
            }),
        ) {
            let (f, q) = ir.assemble_dp(at, id)?;
            assert!(f.iter().chain(&q).any(|&v| v != 0.));
            words.extend(f.into_iter().chain(q).map(f64::to_bits));
        }
        assert_eq!(&words, baseline.get_or_insert_with(|| words.clone()));
    }
    Ok(())
}

fn operating_point(ir: &mut Ir) -> Result<([f64; 3], SparseFactor)> {
    let mut x = [0.; 3];
    let drive = [4.5e-4, 9.0e-4, 0.];
    for _ in 0..32 {
        let at = At::new(EvalMode::CleanAudit, &x, &P);
        assert_eq!(at.shunt_s().to_bits(), 0);
        let a = ir.assemble(at);
        let mut j = Matrix::new(3);
        let mut r = [0.; 3];
        for i in 0..3 {
            r[i] = at.kcl(i, a.get(Entry::F(i)), drive[i]);
            for k in 0..3 {
                j.add(i, k, a.get(Entry::J(i, k)));
            }
        }
        let mut lu = SparseFactor::analyze(&j)?;
        lu.factor(&j)?;
        if r.iter().all(|v| v.abs() < 5e-19) {
            return Ok((x, lu));
        }
        lu.solve(&mut r, &mut [0.; 3]);
        for (v, d) in x.iter_mut().zip(r) {
            *v -= d;
        }
    }
    panic!("unlimited DC solve did not converge")
}

fn duality(reference: &z::Circuit) -> Result<()> {
    assert_eq!(PERMANENT_SHUNT_S.to_bits(), 0);
    let mut ir = bind(reference, 1, 4)?;
    let (x, lu) = operating_point(&mut ir)?;
    let at = At::new(EvalMode::CleanAudit, &x, &P);
    let id = ParamId::Mos1 {
        path: 5,
        parameter: Mos1Param::Vto,
    };
    let (df, _) = ir.assemble_dp(at, id)?;
    let c = [0.75, -0.125, -0.5];
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(u, v)| u * v).sum::<f64>();
    let mut dx: Vec<_> = df.iter().map(|d| -d).collect();
    lu.solve(&mut dx, &mut [0.; 3]);
    let forward = dot(&c, &dx);
    let dual = adjoint::dc(&lu, ir.assemble(at), &c)?;
    let adjoint = dual.project(&df)?;
    assert!(dual.project(&df[..2]).is_err());
    let ac = ir.assemble(At::new(EvalMode::Ac, &x, &P));
    let ac_lu = factor(&adjoint::ac_matrix(ac, 10.)?)?;
    let zero = [Z::default(); 3];
    let Err(e) = adjoint::ac(&ac_lu, &mut ir, &P, 10., &zero, &zero) else {
        panic!("accepted nonlinear AC bias dependence");
    };
    assert!(e.to_string().contains("affine"));
    assert!(forward.abs() > 0.01 && (forward - adjoint).abs() <= 1e-10);
    // Rebuild and converge from zero at each endpoint, keeping drive fixed.
    let objective = |delta| -> Result<f64> {
        let mut probe = bind_at_vto(reference, 1, 1, delta)?;
        Ok(dot(&c, &operating_point(&mut probe)?.0))
    };
    let h = 1e-5;
    let fd = (objective(h)? - objective(-h)?) / (2. * h);
    assert!((fd - adjoint).abs() <= 1e-10, "{fd} vs {adjoint}");
    Ok(())
}

#[test]
fn forward_adjoint_and_resolved_dc_agree() -> Result<()> {
    duality(&shipped(1, None)?)?;
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if osdi_dir::configured_dir().is_some() || path.try_exists().unwrap() {
        duality(&shipped(1, Some(&path))?)?;
    }
    Ok(())
}

#[test]
fn square_law_shared_columns_match_centered_differences() -> Result<()> {
    let x = [0.48, 1., 0.1, 0.];
    let p = [0.02, 0.36, 1e-12];
    let mut b = Builder::new(x.len(), p.len(), 1);
    b.push(z::dae_ir::Mosfet {
        pins: [0, 1, 2, 3],
        beta: 0,
        threshold: 1,
        cox: 2,
    });
    let mut ir = b.build();
    for (i, &scale) in p.iter().enumerate() {
        let id = ParamId::Shared(i);
        let at = At::new(EvalMode::CleanAudit, &x, &p);
        check_column(id, scale, ir.assemble_dp(at, id)?, |delta| {
            let mut probe = p;
            probe[i] += delta;
            sample(&mut ir, &x, &probe)
        });
    }
    Ok(())
}

fn compare_lowering(c: &z::Circuit, time: f64, biases: &[&[f64]]) -> Result<()> {
    use z::dae_ir::lower::{try_lower_circuit, try_lower_circuit_at};
    for workers in [1, 4, 8] {
        let mut ir = if time == 0. {
            try_lower_circuit(c, workers)?
        } else {
            try_lower_circuit_at(c, workers, time)?
        };
        for &x in biases {
            let f = c.dc_residual(time, x)?;
            let q = c.charges_at(time, x)?;
            let (j, cap) = c.ac_jacobians(time, x)?;
            let check = |a: &Assembly, key, expected: f64| {
                let v = a.get(key);
                assert!(v.is_finite());
                assert_eq!(
                    v.to_bits(),
                    expected.to_bits(),
                    "{workers}T {key:?} at {x:?}: {v:e} vs {expected:e}"
                );
            };
            let at = At::new(EvalMode::CleanAudit, x, &[]);
            let a = ir.assemble(at);
            assert!(!a.limited);
            assert!(a.entries().windows(2).all(|pair| pair[0].0 < pair[1].0));
            for i in 0..x.len() {
                check(a, Entry::F(i), f[i]);
                check(a, Entry::Q(i), q[i]);
            }
            let a = ir.assemble(At::new(EvalMode::Ac, x, &[]));
            for i in 0..x.len() {
                for k in 0..x.len() {
                    check(a, Entry::J(i, k), j.get(i, k));
                    check(a, Entry::C(i, k), cap.get(i, k));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn lower_builder_circuit_keeps_drives_ties_and_signed_zeros() -> Result<()> {
    use z::dae_ir::lower::try_lower_circuit;
    let mut b = z::CircuitBuilder::new();
    let [a, bias, d, s] = ["a", "bias", "d", "s"].map(|name| b.node(name));
    for n in [a, bias, d, s] {
        b.resistor(n, z::GROUND, 1300.);
    }
    b.current(
        z::GROUND,
        bias,
        z::Source::Pwl(vec![(0., 0.0007), (1., 0.001)]),
    );
    b.current(bias, d, z::Source::Dc(1e-5));
    b.resistor(bias, d, 1100.);
    b.resistor(d, bias, 2400.);
    b.capacitor(bias, d, 1.3e-13);
    b.capacitor(d, bias, 2.1e-14);
    b.capacitor(s, z::GROUND, 1.7e-12);
    b.diode_with_capacitance(
        d,
        s,
        1e-13,
        0.026,
        z::DiodeCapacitance::new(1.7e-14, 0.8, 0.5, 0.5, 4e-11)?,
    );
    let mut m = Mos1::new(MosType::Nmos, d, bias, s, s);
    m.gmin = 0.;
    b.named_mos1("m1", m);
    let c = b.build()?;
    let x = [-0., 0.9, 0.35, 0.03];
    assert_eq!(c.charges(&x)?[a.0].to_bits(), (-0.0_f64).to_bits());
    for t in [0., 0.25] {
        compare_lowering(&c, t, &[&x, &[0., 0.6, 0.03, 0.31], &[0.; 4]])?;
    }
    let mut ir = try_lower_circuit(&c, 1)?;
    let id = ir.mos1_parameter(0, Mos1Param::Vto).unwrap();
    let (df, dq) = ir.assemble_dp(At::new(EvalMode::CleanAudit, &x, &[]), id)?;
    assert!(df[d.0] != 0. && dq[bias.0] != 0.);
    Ok(())
}

#[test]
fn lower_lexical_jacobian_and_builtin_bsim4() -> Result<()> {
    let deck = "shared slots
.options gmin=0
Rz a 0 3100
D1 a 0 1p 0.026
Ra a 0 1300
C1 a 0 1p
I1 0 a 0.01";
    let c = z::parse_spice_str(deck, None)?.builtin_builder()?.build()?;
    compare_lowering(&c, 0., &[&[0.381], &[-0.]])?;

    let mut b = z::parse_spice_str("built-in\n.options gmin=0", None)?.builtin_builder()?;
    b.set_native_bsim4(true);
    let [d, g, s] = ["d", "g", "s"].map(|n| b.node(n));
    for v in [d, g, s] {
        b.resistor(v, z::GROUND, 1024.);
    }
    b.current(z::GROUND, g, z::Source::Dc(0.001));
    b.add_osdi_instance(
        "nmos",
        &[
            ("level".into(), 54.),
            ("vth0".into(), 0.45),
            ("k1".into(), 0.53),
            ("k2".into(), -0.0186),
        ],
        &[],
        &[("w".into(), 2e-6), ("l".into(), 0.5e-6)],
        &[d, g, s, z::GROUND],
        27.,
    )?;
    let c = b.build()?;
    let mut x = c.initial();
    x[..3].copy_from_slice(&X);
    let mut ir = z::dae_ir::lower::try_lower_circuit(&c, 1)?;
    let Err(e) = ir.try_noise(&x, 10.) else {
        panic!("missing BSIM4 noise")
    };
    assert!(e.to_string().contains("bsim4_ecl.osdi"));
    let Err(e) = ir.ac_linearization(&x) else {
        panic!("missing BSIM4 mixed derivatives")
    };
    assert!(e.to_string().contains("unsupported AC derivatives"));
    compare_lowering(&c, 0., &[&x])
}

#[test]
fn lower_osdi_bsim4_matches_shipped_bits() -> Result<()> {
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if osdi_dir::configured_dir().is_none() && !path.try_exists().unwrap() {
        eprintln!("BSIM4 test skipped, set ZAMS_OSDI_DIR to the Stage 2 bundle");
        return Ok(());
    }
    let biases: &[&[f64]] = &[&X, &[X[2], X[1], X[0]], &[0.; 3]];
    compare_lowering(&shipped(1, Some(&path))?, 0., biases)?;
    // Multiple shared native terminals require a separate native subtotal.
    // Enough resistors to actually start all eight assembly workers.
    let large = shipped_with_instances(8192, Some(&path), 3)?;
    assert_eq!(
        z::dae_ir::lower::try_lower_circuit(&large, 8)?.assembly_threads(),
        8
    );
    compare_lowering(&large, 0., biases)
}

#[test]
fn lower_rejects_unported_devices_explicitly() -> Result<()> {
    for expected in ["switch", "DeviceEval"] {
        let mut b = z::CircuitBuilder::new();
        let a = b.node("a");
        b.resistor(a, z::GROUND, 100.);
        match expected {
            "switch" => {
                b.switch(z::Switch {
                    p: a,
                    n: z::GROUND,
                    control: Some((a, z::GROUND)),
                    ron: 1.,
                    roff: 1e9,
                    threshold: 1.,
                    hysteresis: 0.1,
                    on: false,
                });
            }
            _ => {
                b.nonlinear_capacitor(z::NonlinearCapacitor {
                    terminals: [a, z::GROUND],
                    c0: 1e-12,
                    beta: 1e-14,
                });
            }
        }
        let c = b.build()?;
        let Err(e) = z::dae_ir::lower::try_lower_circuit(&c, 4) else {
            panic!("dropped {expected}")
        };
        assert!(e.to_string().contains(expected), "{e}");
    }
    Ok(())
}

#[test]
fn mna_parameter_columns_and_kvl_signs() -> Result<()> {
    use z::dae_ir::{Inductor, Vccs, Vcvs, VoltageSource};
    let x = [0.7, -0.2, 0.31, 0.032, -0.4, 0.07];
    let p = [1.2, 0.3, 0.01, -2.];
    let mut b = Builder::new(x.len(), p.len(), 1);
    b.push(VoltageSource {
        pins: [0, GROUND],
        branch: 3,
        voltage: 0,
    });
    b.push(Inductor {
        pins: [0, 1],
        branch: 4,
        inductance: 1,
    });
    b.push(Vccs {
        pins: [1, 2],
        control: [0, 2],
        gain: 2,
    });
    b.push(Vcvs {
        pins: [2, GROUND],
        control: [1, 0],
        branch: 5,
        gain: 3,
    });
    let mut ir: Ir = b.build();
    let at = At::new(EvalMode::CleanAudit, &x, &p);
    let a = ir.assemble(at);
    assert_eq!(a.get(Entry::F(0)), x[3] + x[4]);
    assert_eq!(a.get(Entry::F(1)), -x[4] + p[2] * (x[0] - x[2]));
    assert_eq!(a.get(Entry::F(3)), x[0] - p[0]);
    assert_eq!(a.get(Entry::F(4)), x[0] - x[1]);
    assert_eq!(a.get(Entry::F(5)), x[2] - p[3] * (x[1] - x[0]));
    assert_eq!(a.get(Entry::Q(4)), -p[1] * x[4]);
    assert_eq!(a.get(Entry::C(4, 4)), -p[1]);
    assert_eq!(a.get(Entry::Qp(4, 1)), -x[4]);
    for (i, &scale) in p.iter().enumerate() {
        let id = ParamId::Shared(i);
        check_column(id, scale, ir.assemble_dp(at, id)?, |delta| {
            let mut probe = p;
            probe[i] += delta;
            sample(&mut ir, &x, &probe)
        });
    }
    Ok(())
}

fn mna_cell(native: Option<&Path>) -> Result<z::Circuit> {
    let mut b = z::parse_spice_str("MNA cell\n.options gmin=0", None)?.builtin_builder()?;
    let [d, g, s, rail] = ["d", "g", "s", "rail"].map(|v| b.node(v));
    b.named_voltage("vin", rail, z::GROUND, z::Source::Dc(0.5), Z::new(1., 0.))?;
    assert_eq!(b.inductor(rail, d, 2.7e-6), Node(5));
    b.vcvs(g, z::GROUND, rail, z::GROUND, 1.8);
    b.vccs(s, z::GROUND, d, s, -1.5e-4);
    b.capacitor(d, s, 2.5e-12);
    b.named_spice_resistor("rs", s, z::GROUND, 680., Some(345.))?;
    b.set_resistor_noise(
        &[(
            "rs".into(),
            z::ResistorNoise {
                enabled: true,
                kf: 1.7e-19,
                af: 1.1,
                ef: 0.9,
                copies: 2.,
            },
        )]
        .into(),
    )?;
    // Parallel contributors reach the eight-worker threshold. Keep these
    // on a separate pair from channel and junction noise.
    for _ in 0..8192 {
        b.resistor(d, z::GROUND, 1.3e8);
    }
    b.diode_model(
        d,
        s,
        z::DiodeModel {
            isat: 4e-13,
            vt: 0.031,
            kf: 2.3e-16,
            af: 1.2,
            ..Default::default()
        },
    )?;
    let mut m = Mos1::new(MosType::Nmos, d, g, s, z::GROUND);
    m.gmin = 0.;
    m.kf = 1e-29;
    b.named_mos1("m1", m);
    if let Some(path) = native {
        add_bsim4(&mut b, path, [d, g, s], 1)?;
    }
    b.build()
}

fn factor(matrix: &Matrix) -> Result<SparseFactor> {
    let mut lu = SparseFactor::analyze(matrix)?;
    lu.factor(matrix)?;
    Ok(lu)
}

fn check_mna_cell(native: Option<&Path>) -> Result<()> {
    let c = mna_cell(native)?;
    let op = c.inspect_operating_point(&Backend::Auto)?;
    let x = op.bias();
    assert_eq!(x.len(), 7);
    compare_lowering(
        &c,
        0.,
        &[x, &[0.; 7], &[-0., 0.82, 0.4, -0., 0.003, -0.021, 0.1]],
    )?;
    let grid = [10., 100., 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9];
    let reference = c.noise_sweep(&grid, (Node(2), z::GROUND), "vin", &Backend::Auto)?;
    assert_eq!(reference.len(), grid.len());
    let mut baseline = None;
    for workers in [1, 4, 8] {
        let mut ir = z::dae_ir::lower::try_lower_circuit(&c, workers)?;
        assert_eq!(ir.assembly_threads(), workers);
        let id = ir.inductor_parameter(0).unwrap();
        let at = At::new(EvalMode::Ac, x, &[]);
        let (df, dq) = ir.assemble_dp(at, id)?;
        assert!(df.iter().all(|&v| v == 0.));
        assert_ne!(x[5], 0.);
        assert_eq!(dq, [0., 0., 0., 0., 0., -x[5], 0.]);
        let mut words = Vec::new();
        let mut peak = 0_f64;
        for (&hz, expected) in grid.iter().zip(&reference) {
            let lu = factor(&adjoint::ac_matrix(ir.assemble(at), hz)?)?;
            let mut selector = vec![Z::default(); x.len()];
            selector[2].re = 1.;
            let h = adjoint::ac_transpose(&lu, &selector)?;
            let noise = ir.assemble(At::noise(x, &[], hz));
            let psd = noise.output_psd(|i| h[i]);
            // Circuit projects each source individually, whereas the IR
            // sums parallel spectra before applying the squared gain.
            let input = psd / h[4].norm2(); // unit excitation on Vin's KVL row
            for (value, target) in [(psd, expected.output_psd), (input, expected.input_psd)] {
                let rel = (value / target - 1.).abs();
                assert!(
                    target > 0. && rel <= 1e-12,
                    "{hz} Hz: {value:e} vs {target:e}, relative {rel:e}"
                );
                peak = peak.max(rel);
                words.push(value.to_bits());
            }
            words.extend(noise.entries().iter().map(|(_, v)| v.to_bits()));
        }
        eprintln!(
            "{workers}T BSIM4={} max relative input/output PSD error {peak:e}",
            native.is_some()
        );
        assert_eq!(&words, baseline.get_or_insert_with(|| words.clone()));
    }
    Ok(())
}

#[test]
fn lowered_mna_and_noise_match_shipped_across_decades() -> Result<()> {
    check_mna_cell(None)?;
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if osdi_dir::configured_dir().is_some() || path.try_exists().unwrap() {
        check_mna_cell(Some(&path))?;
    }
    Ok(())
}

#[test]
fn lower_lexical_mna_keeps_branch_order_and_voltage_bias() -> Result<()> {
    let c = z::parse_spice_str(
        "branch order
.options gmin=0
V1 in 0 DC 0.73 PWL(0 0 1 1)
L1 in mid 2u
R1 mid 0 1370
C1 mid 0 0.7n
G1 mid 0 out mid 0.001
E1 out 0 in mid 2
D1 mid 0 1p 0.027",
        None,
    )?
    .builtin_builder()?
    .build()?;
    let x = [0.35, -0.02, 0.31, 0.018, 0.53, -0.008];
    compare_lowering(&c, 0.25, &[&x, &[-0.; 6]])?;
    let mut ir = z::dae_ir::lower::try_lower_circuit_at(&c, 1, 0.25)?;
    let v = c.branch("v1").unwrap().0;
    let input = x[c.node("in").unwrap().0];
    for (mode, drive) in [(EvalMode::Dc, 0.73), (EvalMode::Tran, 0.25)] {
        assert_eq!(
            ir.assemble(At::new(mode, &x, &[])).get(Entry::F(v)),
            input - drive
        );
    }
    Ok(())
}

fn jacobian(a: &Assembly, n: usize) -> Matrix {
    let mut j = Matrix::new(n);
    for &(key, value) in a.entries() {
        if let Entry::J(i, k) = key {
            j.add(i, k, value);
        }
    }
    j
}

const PARAMS: usize = 100;

// Use a connected mesh with distributed drive and readout. Every shared
// parameter affects many rows, including the common temperature and the
// gain of a one-way coupling. The mesh is large enough to time a backsolve.
fn dc_mesh(workers: usize, side: usize) -> Ir {
    let mut b = Builder::new(side * side, PARAMS, workers);
    for i in 0..side * side {
        let link = |j, k| Resistor {
            pins: [i, j],
            resistance: (3 * i + k) % 98,
            kelvin: 98,
        };
        b.push(link(GROUND, 0));
        if i % side != 0 {
            b.push(link(i - 1, 1));
        }
        if i >= side {
            b.push(link(i - side, 2));
            b.push(z::dae_ir::Vccs {
                pins: [i, GROUND],
                control: [i - side, GROUND],
                gain: 99,
            });
        }
    }
    b.build()
}

// Compare paired wall times on the same numeric LU. The primal is just
// one backsolve, excluding assembly and factorization on both sides.
fn time_dc(lu: &SparseFactor, a: &Assembly, c: &[f64]) -> Result<()> {
    use std::{hint::black_box, time::Instant};
    const REPS: usize = 8;
    let primal = || {
        let start = Instant::now();
        for _ in 0..REPS {
            let mut rhs = black_box(c).to_vec();
            lu.solve(&mut rhs, &mut vec![0.; c.len()]);
            black_box(rhs);
        }
        start.elapsed().as_secs_f64()
    };
    let dual = || -> Result<f64> {
        let start = Instant::now();
        for _ in 0..REPS {
            black_box(adjoint::dc(lu, a, black_box(c))?);
        }
        Ok(start.elapsed().as_secs_f64())
    };
    primal();
    dual()?;
    let mut times = Vec::new();
    for i in 0..21 {
        let (p, d) = if i % 2 == 0 {
            (primal(), dual()?)
        } else {
            let d = dual()?;
            (primal(), d)
        };
        times.push((d / p, p, d));
    }
    times.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (ratio, p, d) = times[times.len() / 2];
    let us = 1e6 / REPS as f64;
    eprintln!(
        "P=100 DC paired median {ratio:.4}x (primal {:.2} us, adjoint {:.2} us)",
        p * us,
        d * us
    );
    assert!(ratio <= 2., "adjoint/primal {ratio}");
    Ok(())
}

#[test]
fn hundred_parameter_dc_one_transpose_matches_all_forward_solves() -> Result<()> {
    // A 96x96 mesh keeps each single solve above timer noise even with
    // both factors and the sparse Fp columns resident in cache.
    let side = 96;
    let n = side * side;
    let mut p: [f64; PARAMS] = std::array::from_fn(|i| 1.2 + 0.01 * i as f64);
    p[98] = 317.;
    p[99] = 0.037;
    let drive: Vec<_> = (0..n).map(|i| 0.1 + (i * 37 % 113) as f64 / 113.).collect();
    let c: Vec<_> = (0..n)
        .map(|i| (1. + (i * 23 % 53) as f64) / (53. * n as f64))
        .collect();
    let mut baseline = None;
    for workers in [1, 4, 8] {
        let mut ir = dc_mesh(workers, side);
        assert_eq!(ir.assembly_threads(), workers);
        let zero = vec![0.; n];
        let a = ir.assemble(At::new(EvalMode::CleanAudit, &zero, &p));
        let lu = factor(&jacobian(a, n))?;
        let mut x = drive.clone();
        let mut work = vec![0.; n];
        lu.solve(&mut x, &mut work);
        let a = ir.assemble(At::new(EvalMode::CleanAudit, &x, &p));
        for (i, &v) in drive.iter().enumerate() {
            assert!((a.get(Entry::F(i)) - v).abs() < 1e-12);
        }
        let dual = adjoint::dc(&lu, a, &c)?;
        assert_eq!(dual.gradient.len(), PARAMS);
        let mut peak = 0_f64;
        let mut dx = vec![0.; n];
        for (k, &s) in dual.gradient.iter().enumerate() {
            dx.fill(0.);
            for &(key, v) in a.entries() {
                if let Entry::Fp(row, col) = key {
                    if col == k {
                        dx[row] = -v;
                    }
                }
            }
            lu.solve(&mut dx, &mut work);
            let fwd: f64 = dx.iter().zip(&c).map(|(v, w)| v * w).sum();
            assert!(
                s.abs() > 1e-12 && (s - fwd).abs() <= 1e-10,
                "p{k} {s} vs {fwd}"
            );
            peak = peak.max((s - fwd).abs());
        }
        let bits: Vec<_> = dual.gradient.iter().map(|s| s.to_bits()).collect();
        assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
        eprintln!("{workers}T P=100 DC peak duality error {peak:e}");
        if workers == 1 {
            time_dc(&lu, a, &c)?;
        }
        assert_eq!(lu.stats().factor_calls, 1);
    }
    Ok(())
}

// A complex drive and readout on a nonsymmetric MNA system exercise both
// conjugations of the real-block transpose. The first six parameters are
// DC voltage, L, transconductance, voltage gain, C and temperature.
const AC_HZ: f64 = 0.41;
const COPIES: usize = 88;
const READOUT: [Z; 6] = [
    Z::new(0., 0.),
    Z::new(0.7, -0.5),
    Z::new(-0.2, 0.3),
    Z::new(0., 0.),
    Z::new(0.1, 0.21),
    Z::new(-0.3, 0.1),
];

fn ac_cell(workers: usize) -> Ir {
    use z::dae_ir::{Inductor, Vccs, Vcvs, VoltageSource};
    let mut b = Builder::new(6, PARAMS, workers);
    b.push(VoltageSource {
        pins: [0, GROUND],
        branch: 3,
        voltage: 0,
    });
    b.push(Inductor {
        pins: [0, 1],
        branch: 4,
        inductance: 1,
    });
    b.push(Vccs {
        pins: [1, GROUND],
        control: [2, GROUND],
        gain: 2,
    });
    b.push(Vcvs {
        pins: [2, GROUND],
        control: [1, 0],
        gain: 3,
        branch: 5,
    });
    b.push(Capacitor {
        pins: [1, GROUND],
        capacitance: 4,
        cubic: 0.,
    });
    for _ in 0..COPIES {
        for resistance in 6..PARAMS {
            b.push(Resistor {
                pins: [1, 2],
                resistance,
                kelvin: 5,
            });
        }
    }
    b.build()
}

fn ac_solve(lu: &SparseFactor, rhs: [Z; 6]) -> [Z; 6] {
    let mut v = [0.; 12];
    for (i, z) in rhs.iter().enumerate() {
        v[i] = z.re;
        v[i + 6] = z.im;
    }
    lu.solve(&mut v, &mut [0.; 12]);
    std::array::from_fn(|i| Z::new(v[i], v[i + 6]))
}

fn ac_primal(ir: &mut Ir, p: &[f64]) -> Result<(SparseFactor, [Z; 6])> {
    let a = ir.assemble(At::new(EvalMode::Ac, &[0.; 6], p));
    let lu = factor(&adjoint::ac_matrix(a, AC_HZ)?)?;
    let mut rhs = [Z::default(); 6];
    rhs[3] = Z::new(0.7, -0.49);
    let x = ac_solve(&lu, rhs);
    Ok((lu, x))
}

fn readout(v: [Z; 6]) -> Z {
    v.iter()
        .zip(READOUT)
        .fold(Z::default(), |sum, (&x, c)| sum + c * x)
}

// Independent forward RHS -A_p x from the branch equations. Changing the
// DC voltage leaves the small-signal drive fixed, so parameter 0 is silent.
fn ac_rhs(k: usize, p: &[f64], x: &[Z; 6]) -> [Z; 6] {
    let jw = Z::new(0., std::f64::consts::TAU * AC_HZ);
    let mut rhs = [Z::default(); 6];
    match k {
        0 => {}
        1 => rhs[4] = jw * x[4],
        2 => rhs[1] -= x[2],
        3 => rhs[5] = x[1] - x[0],
        4 => rhs[1] -= jw * x[1],
        _ => {
            let t = 1. + 0.0039 * (p[5] - 300.);
            let slope = if k == 5 {
                p[6..].iter().map(|r| 0.0039 / (t * t * r)).sum()
            } else {
                1. / (t * p[k] * p[k])
            };
            let current = (x[1] - x[2]) * (COPIES as f64 * slope);
            rhs[1] += current;
            rhs[2] -= current;
        }
    }
    rhs
}

#[test]
fn hundred_parameter_ac_matches_forward_and_resolved_differences() -> Result<()> {
    let mut p: [f64; PARAMS] = std::array::from_fn(|i| 7800. + 13. * i as f64);
    p[..6].copy_from_slice(&[0.78, 0.35, 0.12, -0.33, 0.17, 314.]);
    let mut baseline = None;
    for workers in [1, 4, 8] {
        let mut ir = ac_cell(workers);
        assert_eq!(ir.assembly_threads(), workers);
        let (lu, x) = ac_primal(&mut ir, &p)?;
        let dual = adjoint::ac(&lu, &mut ir, &p, AC_HZ, &x, &READOUT)?;
        assert_eq!(dual.gradient.len(), PARAMS);
        let mut peak = 0_f64;
        let mut fd_peak = 0_f64;
        for (k, &s) in dual.gradient.iter().enumerate() {
            let fwd = readout(ac_solve(&lu, ac_rhs(k, &p, &x)));
            let err = (s - fwd).abs();
            assert!(err <= 1e-10, "{k}: {s:?} vs {fwd:?}");
            peak = peak.max(err);
            if k == 0 {
                assert_eq!(s.abs(), 0.);
            } else {
                assert!(s.abs() > 1e-9);
            }
            if workers == 1 {
                let mut sample = |delta: f64| -> Result<Z> {
                    let mut probe = p;
                    probe[k] += delta;
                    Ok(readout(ac_primal(&mut ir, &probe)?.1))
                };
                let h = 1e-5 * p[k].abs();
                let fd = (sample(h)? - sample(-h)?) * (0.5 / h);
                let error = (fd - s).abs();
                assert!(error <= 1e-6 * s.abs().min(1.), "p{k} {fd:?} vs {s:?}");
                fd_peak = fd_peak.max(error);
            }
        }
        let bits: Vec<_> = dual
            .gradient
            .iter()
            .flat_map(|v| [v.re.to_bits(), v.im.to_bits()])
            .collect();
        assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
        eprintln!("{workers}T P=100 AC peak duality error {peak:e}");
        if workers == 1 {
            eprintln!("P=100 AC peak central difference error {fd_peak:e}");
        }
        assert_eq!(lu.stats().factor_calls, 1);
    }
    Ok(())
}

#[test]
fn lowered_rl_adjoint_matches_complex_divider() -> Result<()> {
    let (r, l) = (3., 0.27);
    let mut b = z::CircuitBuilder::new();
    let input = b.node("in");
    let output = b.node("out");
    let v = b.voltage(input, z::GROUND, z::Source::Dc(0.6));
    b.inductor(input, output, l);
    b.resistor(output, z::GROUND, r);
    let circuit = b.build()?;
    let mut ir = z::dae_ir::lower::try_lower_circuit(&circuit, 1)?;
    let a = ir.assemble(At::new(EvalMode::Ac, &[0.; 4], &[]));
    assert!(adjoint::ac_matrix(a, 0.).is_err());
    let lu = factor(&adjoint::ac_matrix(a, AC_HZ)?)?;
    let mut rhs = [0.; 8];
    rhs[v.0] = 1.;
    lu.solve(&mut rhs, &mut [0.; 8]);
    let x: [Z; 4] = std::array::from_fn(|i| Z::new(rhs[i], rhs[i + 4]));
    let mut c = [Z::default(); 4];
    c[output.0].re = 1.;
    let dual = ir.ac_adjoint(&lu, AC_HZ, &x, &c)?;
    let w = std::f64::consts::TAU * AC_HZ;
    let z = Z::new(r, w * l);
    let expected = Z::new(0., -w * r) / (z * z);
    assert_eq!(dual.gradient.len(), 1);
    assert!((dual.gradient[0] - expected).abs() < 1e-12);
    Ok(())
}

#[test]
fn mutual_flux_and_current_controls_have_signed_parameter_columns() -> Result<()> {
    use z::dae_ir::{Cccs, Ccvs, Inductor, MutualInductance};
    let p = [0.25, 1., -0.5, 1.75, -3.];
    let x = [0.31, -0.23, 0.17, 0.021, -0.17, -0.1];
    let mut b = Builder::new(x.len(), p.len(), 1);
    for inductance in 0..2 {
        b.push(Inductor {
            pins: [inductance, GROUND],
            branch: 3 + inductance,
            inductance,
        });
    }
    b.push(MutualInductance {
        branches: [3, 4],
        inductances: [0, 1],
        coupling: 2,
    });
    b.push(Cccs {
        pins: [1, 2],
        control: 3,
        gain: 3,
    });
    b.push(Ccvs {
        pins: [2, 0],
        branch: 5,
        control: 4,
        gain: 4,
    });
    let mut ir: Ir = b.build();
    let at = At::new(EvalMode::Ac, &x, &p);
    let a = ir.assemble(at);
    assert_eq!(a.get(Entry::C(3, 4)), 0.25);
    assert_eq!(a.get(Entry::C(4, 3)), 0.25);
    assert_eq!(a.get(Entry::Q(3)), -p[0] * x[3] + 0.25 * x[4]);
    assert_eq!(a.get(Entry::Q(4)), -p[1] * x[4] + 0.25 * x[3]);
    assert_eq!(a.get(Entry::F(2)), -p[3] * x[3] + x[5]);
    assert_eq!(a.get(Entry::F(5)), x[2] - x[0] - p[4] * x[4]);
    assert_eq!(a.get(Entry::J(2, 3)), -p[3]);
    assert_eq!(a.get(Entry::J(5, 4)), -p[4]);
    for (i, &scale) in p.iter().enumerate() {
        let id = ParamId::Shared(i);
        check_column(id, scale, ir.assemble_dp(at, id)?, |delta| {
            let mut probe = p;
            probe[i] += delta;
            sample(&mut ir, &x, &probe)
        });
    }
    Ok(())
}

#[test]
fn lower_k_f_h_matches_every_shipped_bit_on_real_workers() -> Result<()> {
    use z::dae_ir::lower::try_lower_circuit;
    for k in [-0.625, 0., 0.75] {
        let mut b = z::CircuitBuilder::new();
        let [input, mid, out, sense] = ["in", "mid", "out", "sense"].map(|n| b.node(n));
        let drive = b.voltage(input, z::GROUND, z::Source::Dc(0.75));
        let primary = b.named_inductor("l1", input, mid, 4e-6)?;
        let secondary = b.named_inductor("l2", out, z::GROUND, 9e-6)?;
        b.mutual_inductance("k1", (primary, secondary), (4e-6, 9e-6), k);
        b.vccs(out, mid, drive, z::GROUND, -1.5);
        b.vcvs(sense, z::GROUND, drive, z::GROUND, 2.75);
        b.resistor(mid, z::GROUND, 47.);
        b.resistor(sense, out, 125.);
        for _ in 0..4096 {
            b.resistor(mid, z::GROUND, 8.15e8);
        }
        let c = b.build()?;
        let x = [0.71, -0.12, -0.02, 0.019, 0.18, 0.035, -0.003, 0.021];
        compare_lowering(&c, 0., &[&x, &[0.; 8], &[-0.; 8]])?;
        let [i, j] = ["l1", "l2"].map(|name| c.branch(name).unwrap().0);
        let mut baseline = None;
        for workers in [1, 4, 8] {
            let mut ir = try_lower_circuit(&c, workers)?;
            assert_eq!(ir.assembly_threads(), workers);
            let at = At::new(EvalMode::Ac, &x, &[]);
            let a = ir.assemble(at);
            let m = k * 0.002 * 0.003;
            assert_eq!(a.get(Entry::C(i, j)), -m);
            assert_eq!(a.get(Entry::C(j, i)), -m);
            let bits: Vec<_> = a
                .entries()
                .iter()
                .map(|&(entry, v)| (entry, v.to_bits()))
                .collect();
            assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
            assert!(ir.inductor_parameter(2).is_none());
            assert!(ir.mutual_parameter(1).is_none());
            for (id, slope, di, dj) in [
                (ir.inductor_parameter(0), -0.5 * m / 4e-6, -x[i], 0.),
                (ir.inductor_parameter(1), -0.5 * m / 9e-6, 0., -x[j]),
                (ir.mutual_parameter(0), -6e-6, 0., 0.),
            ] {
                let (_, dq) = ir.assemble_dp(at, id.unwrap())?;
                assert_eq!(dq[i], di + slope * x[j]);
                assert_eq!(dq[j], dj + slope * x[i]);
            }
        }
    }
    Ok(())
}

// Source-degenerated common source. A forward-biased diode and Rbias
// set Vg. The load puts the channel in triode so both gm and the intrinsic
// Ward-Dutton charge partition move with bias.
const AMP_HZ: f64 = 2.5e9;
// Rbias, Rd, Rs, T, Is, n, Vdd, Cout per plate, W, L, signed Vto, Kp.
const AMP: [f64; 12] = [
    17e3, 5100., 250., 300., 2e-15, 1.2, 1.2, 3e-18, 21e-6, 1e-6, 0.4, 4e-4,
];

fn amplifier(workers: usize, p: &[f64], side: usize) -> Ir {
    let split = p.len() - 4;
    let mut b = Builder::new(5 + side * side, split, workers);
    b.push(z::dae_ir::VoltageSource {
        pins: [3, GROUND],
        branch: 4,
        voltage: 6,
    });
    let resistor = |pins, resistance| Resistor {
        pins,
        resistance,
        kelvin: 3,
    };
    b.push(resistor([1, 3], 0));
    b.push(resistor([0, 3], 1));
    b.push(resistor([2, GROUND], 2));
    b.push(Diode {
        pins: [1, GROUND],
        saturation: 4,
        ideality: 5,
        kf: 0.,
        af: 1.,
    });
    let mut m = Mos1::new(MosType::Nmos, Node(0), Node(1), Node(2), z::GROUND);
    m.gmin = 0.;
    m.gamma = 0.32;
    m.w = p[split];
    m.l = p[split + 1];
    m.vth = p[split + 2];
    m.kp = p[split + 3];
    b.push(LevelOne::new(m));
    if side == 0 {
        for _ in 0..8192 {
            b.push(Capacitor {
                pins: [0, GROUND],
                capacitance: 7,
                cubic: 0.,
            });
        }
    } else {
        // Distributed RC load for the hundred-parameter solve benchmark.
        // Couple one corner to the amplifier and read the opposite corner.
        for i in 0..side * side {
            let row = i + 5;
            let link = |j, k| resistor([row, j], 8 + (3 * i + k) % (split - 8));
            if i == 0 {
                b.push(link(0, 0));
            }
            if i % side != 0 {
                b.push(link(row - 1, 1));
            }
            if i >= side {
                b.push(link(row - side, 2));
            }
            b.push(Capacitor {
                pins: [row, GROUND],
                capacitance: 7,
                cubic: 0.,
            });
        }
    }
    b.build()
}

struct AmpPoint {
    dc: SparseFactor,
    ac: SparseFactor,
    bias: Vec<f64>,
    x: Vec<Z>,
    residual: f64,
    gm: f64,
    cgs: f64,
}

fn amp_point(ir: &mut Ir, p: &[f64]) -> Result<AmpPoint> {
    let n = ir.dim();
    let mut bias = vec![0.2; n];
    bias[1..5].copy_from_slice(&[0.73, 0.05, 1.2, -0.00025]);
    for _ in 0..20 {
        let at = At::new(EvalMode::CleanAudit, &bias, p);
        assert_eq!(at.shunt_s().to_bits(), 0.0_f64.to_bits());
        let a = ir.assemble(at);
        assert!(!a.limited);
        let mut r: Vec<_> = (0..n).map(|i| a.get(Entry::F(i))).collect();
        assert!(r.iter().all(|v| v.is_finite()));
        let dc = factor(&jacobian(a, n))?;
        let mut residual = r.iter().map(|v| v.abs()).fold(0., f64::max);
        if residual > 2e-17 {
            dc.solve(&mut r, &mut vec![0.; n]);
            for (v, d) in bias.iter_mut().zip(r) {
                *v -= d;
            }
            continue;
        }
        let a = ir.assemble(At::new(EvalMode::Ac, &bias, p));
        let gm = a.get(Entry::J(0, 1));
        let cgs = -a.get(Entry::C(1, 2));
        let matrix = adjoint::ac_matrix(a, AMP_HZ)?;
        let ac = factor(&matrix)?;
        let mut drive = vec![0.; 2 * n];
        drive[1] = 0.001;
        drive[n + 1] = -0.0002;
        let mut rhs = drive.clone();
        ac.solve(&mut rhs, &mut vec![0.; 2 * n]);
        for (lhs, b) in matrix.product(&rhs).into_iter().zip(drive) {
            assert!((lhs - b).abs() <= 1e-12);
            residual = residual.max((lhs - b).abs());
        }
        let x = (0..n).map(|i| Z::new(rhs[i], rhs[i + n])).collect();
        return Ok(AmpPoint {
            dc,
            ac,
            bias,
            x,
            residual,
            gm,
            cgs,
        });
    }
    panic!("amplifier DC failed to converge")
}

fn complex_bits(values: &[Z]) -> impl Iterator<Item = u64> + '_ {
    values.iter().flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
}

// Compare the entire complex directional solution as well as the readout.
fn check_ac_direction(fwd: &[Z], lo: &AmpPoint, hi: &AmpPoint, h: f64) -> f64 {
    let mut norm = 0_f64;
    let mut peak = 0_f64;
    for ((&d, &a), &b) in fwd.iter().zip(&lo.x).zip(&hi.x) {
        norm = norm.max(d.abs());
        peak = peak.max((d - (b - a) / (2. * h)).abs());
    }
    assert!(
        norm > 0. && peak <= 1e-6 * norm,
        "Jv error {peak:e}, norm {norm:e}"
    );
    peak / norm
}

#[test]
fn nonlinear_ac_includes_dc_bias_in_gain_and_gate_charge() -> Result<()> {
    assert_eq!(PERMANENT_SHUNT_S.to_bits(), 0);
    let mut baseline = None;
    for workers in [1, 4, 8] {
        let mut ir = amplifier(workers, &AMP, 0);
        assert_eq!(ir.assembly_threads(), workers);
        let point = amp_point(&mut ir, &AMP[..8])?;
        let AmpPoint {
            dc, ac, bias, x, ..
        } = &point;
        let mut c = [Z::default(); 5];
        c[0].re = 1.;
        assert!(adjoint::ac(ac, &mut ir, &AMP[..8], AMP_HZ, x, &c).is_err());
        let lin = adjoint::AcLinearization::new(&mut ir, bias, &AMP[..8])?;
        assert_eq!(
            &lin.parameters()[8..],
            &[Mos1Param::W, Mos1Param::L, Mos1Param::Vto, Mos1Param::Kp]
                .map(|parameter| ParamId::Mos1 { path: 5, parameter })
        );
        let dual = lin.adjoint(dc, ac, AMP_HZ, x, &c)?;
        let mut bits: Vec<_> = bias.iter().map(|v| v.to_bits()).collect();
        for v in [
            x,
            &dual.lambda_ac,
            &dual.lambda_dc,
            &dual.direct,
            &dual.gradient,
        ] {
            bits.extend(complex_bits(v));
        }
        let mut peak = 0_f64;
        let mut peak_fd = 0_f64;
        let mut residual = point.residual;
        let mut witness = f64::INFINITY;
        // Parameter-scaled directions put Is, geometry and resistance on
        // comparable scales. Test each column and one dense direction.
        for k in 0..=AMP.len() {
            let direction: [f64; 12] = std::array::from_fn(|i| {
                if k == AMP.len() {
                    AMP[i] * ((i * 7 % 13) as f64 - 6.) / 7.
                } else if k == i {
                    AMP[i]
                } else {
                    0.
                }
            });
            let fwd = lin.forward(dc, ac, AMP_HZ, x, &direction)?;
            let dot = dual
                .gradient
                .iter()
                .zip(direction)
                .fold(Z::default(), |s, (&d, v)| s + d * v);
            assert!(dot.abs() > 1e-7, "inactive direction {k}");
            let err = (dot - fwd[0]).abs() / dot.abs();
            assert!(err <= 1e-10, "{k}: {dot:?} vs {:?}, {err:e}", fwd[0]);
            peak = peak.max(err);
            bits.extend(complex_bits(&fwd));
            let solve = |h: f64| {
                let p: [f64; 12] = std::array::from_fn(|i| AMP[i] + h * direction[i]);
                amp_point(&mut amplifier(workers, &p, 0), &p[..8])
            };
            let h = 2e-6;
            let (lo, hi) = (solve(-h)?, solve(h)?);
            residual = residual.max(lo.residual).max(hi.residual);
            let fd = (hi.x[0] - lo.x[0]) / (2. * h);
            let err = (fd - dot).abs() / dot.abs();
            assert!(err <= 1e-6, "{k}: {fd:?} vs {dot:?}, {err:e}");
            peak_fd = peak_fd.max(err).max(check_ac_direction(&fwd, &lo, &hi, h));
            bits.extend(complex_bits(&[fd]));
            if matches!(k, 0 | 4 | 8..=11) {
                let shift = (dot - dual.direct[k] * AMP[k]).abs() / dot.abs();
                assert!(shift > 0.05, "fixed bias missed only {shift:e} for {k}");
                assert!((hi.bias[0] - lo.bias[0]).abs() > 1e-10);
                assert!((hi.gm - lo.gm).abs() > 1e-13);
                assert!((hi.cgs - lo.cgs).abs() > 1e-24);
                witness = witness.min(shift);
            }
        }
        assert_eq!(dual.direct[6], Z::default());
        assert_eq!(dc.stats().factor_calls, 1);
        assert_eq!(ac.stats().factor_calls, 1);
        assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
        eprintln!("{workers}T nonlinear AC relative duality {peak:e}, central FD {peak_fd:e}, min bias fraction {witness:e}, max residual {residual:e}");
    }
    Ok(())
}

#[test]
fn hundred_parameter_nonlinear_ac_reuses_both_primal_factors() -> Result<()> {
    use std::{hint::black_box, time::Instant};
    let mut p: [f64; PARAMS] = std::array::from_fn(|i| 800. + 3. * i as f64);
    p[..8].copy_from_slice(&AMP[..8]);
    p[96..].copy_from_slice(&AMP[8..]);
    let mut ir = amplifier(1, &p, 48);
    let at = &p[..96];
    let AmpPoint {
        dc,
        ac,
        bias,
        x,
        residual,
        ..
    } = amp_point(&mut ir, at)?;
    let n = ir.dim();
    let mut c = vec![Z::default(); n];
    c[n - 1] = Z::new(0.7, -0.4);
    let lin = adjoint::AcLinearization::new(&mut ir, &bias, at)?;
    assert_eq!(lin.parameters().len(), PARAMS);
    let dual = lin.adjoint(&dc, &ac, AMP_HZ, &x, &c)?;
    let v: [f64; PARAMS] = std::array::from_fn(|i| p[i] * ((i * 17 % 101) as f64 - 50.) / 51.);
    let jv = lin.forward(&dc, &ac, AMP_HZ, &x, &v)?;
    let dot = dual
        .gradient
        .iter()
        .zip(v)
        .fold(Z::default(), |s, (&d, v)| s + d * v);
    assert!((dot - c[n - 1] * jv[n - 1]).abs() <= 1e-10);
    let resolve = |step: f64| {
        let q: [f64; PARAMS] = std::array::from_fn(|i| p[i] + step * v[i]);
        amp_point(&mut amplifier(1, &q, 48), &q[..96])
    };
    let h = 2e-5;
    let (lo, hi) = (resolve(-h)?, resolve(h)?);
    let fd = check_ac_direction(&jv, &lo, &hi, h);
    let residual = residual.max(lo.residual).max(hi.residual);
    let mut direction = [0.; PARAMS];
    let mut peak = 0_f64;
    let mut sweeps = Vec::new();
    for _ in 0..3 {
        let start = Instant::now();
        for (k, &scale) in p.iter().enumerate() {
            direction[k] = scale;
            let fwd = lin.forward(&dc, &ac, AMP_HZ, &x, black_box(&direction))?;
            direction[k] = 0.;
            let s = dual.gradient[k] * scale;
            let err = (s - c[n - 1] * fwd[n - 1]).abs();
            assert!(s.abs() > 1e-10 && err <= 1e-10, "{k}: {s:?}, error {err:e}");
            peak = peak.max(err);
        }
        sweeps.push(start.elapsed().as_secs_f64());
    }
    sweeps.sort_by(f64::total_cmp);

    // Time one DC and one AC backsolve in each arm, after numeric binding.
    // The adjoint arm also forms the coupling RHS and every parameter product.
    let mut rhs = vec![0.; 2 * n];
    rhs[1] = 0.001;
    rhs[1 + n] = -0.0002;
    let primal = || {
        let start = Instant::now();
        for _ in 0..4 {
            let mut work = vec![0.; 2 * n];
            let mut b = black_box(&bias).clone();
            dc.solve(&mut b, &mut work[..n]);
            black_box(b);
            let mut b = black_box(&rhs).clone();
            ac.solve(&mut b, &mut work);
            black_box(b);
        }
        start.elapsed().as_secs_f64() / 4.
    };
    let adj = || -> Result<f64> {
        let start = Instant::now();
        for _ in 0..4 {
            black_box(lin.adjoint(&dc, &ac, AMP_HZ, black_box(&x), black_box(&c))?);
        }
        Ok(start.elapsed().as_secs_f64() / 4.)
    };
    let mut pairs = Vec::new();
    for i in 0..21 {
        let (p, a) = if i % 2 == 0 {
            (primal(), adj()?)
        } else {
            let a = adj()?;
            (primal(), a)
        };
        pairs.push((a / p, a, p));
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (ratio, adj, primal) = pairs[10];
    let fwd = sweeps[1];
    eprintln!("P=100 nonlinear AC duality {peak:e}, directional FD {fd:e}, residual {residual:e}, paired {ratio:.4}x primal, {:.4}% forward (primal {:.1} us, adjoint {:.1} us, forward {:.1} us)",100.*adj/fwd,1e6*primal,1e6*adj,1e6*fwd);
    assert!(ratio <= 2. && adj <= 0.25 * fwd);
    assert_eq!(dc.stats().factor_calls, 1);
    assert_eq!(ac.stats().factor_calls, 1);
    Ok(())
}

#[test]
fn lowered_nonlinear_ac_keeps_mos1_columns_and_rejects_bad_bias() -> Result<()> {
    let c = shipped(1, None)?;
    let mut lifted = z::dae_ir::lower::try_lower_circuit(&c, 1)?;
    let mut ir = bind(&c, 1, 1)?;
    let (bias, dc) = operating_point(&mut ir)?;
    let hz = 1e9;
    let a = ir.assemble(At::new(EvalMode::Ac, &bias, &P));
    let ac = factor(&adjoint::ac_matrix(a, hz)?)?;
    let mut rhs = [0., 1e-3, 0., 0., 0., 0.];
    ac.solve(&mut rhs, &mut [0.; 6]);
    let x: [Z; 3] = std::array::from_fn(|i| Z::new(rhs[i], rhs[3 + i]));
    let read = [Z::new(0.7, 0.2), Z::default(), Z::new(-0.2, 0.)];
    let direct =
        adjoint::AcLinearization::new(&mut ir, &bias, &P)?.adjoint(&dc, &ac, hz, &x, &read)?;
    let lin = lifted.ac_linearization(&bias)?;
    let frozen = lin.adjoint(&dc, &ac, hz, &x, &read)?;
    assert_eq!(lin.parameters().len(), 4);
    for (i, &g) in frozen.gradient.iter().enumerate() {
        let target = direct.gradient[P.len() + i];
        assert!(target.abs() > 0. && (g - target).abs() <= 1e-10 * target.abs());
    }
    assert!(lin.adjoint(&ac, &dc, hz, &x, &read).is_err());
    assert!(lin.forward(&dc, &ac, hz, &x, &[0.; 3]).is_err());
    assert!(lifted.ac_linearization(&[0., 1., 0.]).is_err());
    assert!(lifted.ac_linearization(&[0., f64::NAN, 0.]).is_err());
    Ok(())
}

#[test]
fn complex_dc_transpose_respects_block_couplings_and_sparse_selectors() -> Result<()> {
    // Nonsymmetric blocks with one-way couplings and unequal scales.
    // Exceed the LU's sparse-solve threshold and exercise both sparse
    // and dense right-hand sides on the same numeric factors.
    const N: usize = 600;
    let mut a = Matrix::new(N);
    for i in (0..N).step_by(3) {
        for (r, c, v) in [
            (0, 0, 1e-5),
            (0, 1, 1.),
            (1, 1, 1e3),
            (1, 2, -2.),
            (2, 0, 0.3),
            (2, 2, 2.),
        ] {
            a.add(i + r, i + c, v);
        }
        if i % 6 == 0 {
            a.add(i + 1, i + 5, 0.97);
        }
    }
    let lu = factor(&a)?;
    for i in [0, 1, 2, 297, 302, N - 1, N] {
        let mut b = [Z::default(); N];
        if i == N {
            b.fill(Z::new(-1., 0.75));
        } else {
            b[i].re = 1.;
            b[N - 1 - i].im = -0.75;
        }
        let mut re = b.map(|z| z.re);
        let mut im = b.map(|z| z.im);
        lu.solve_transpose(&mut re, &mut [0.; N]);
        lu.solve_transpose(&mut im, &mut [0.; N]);
        lu.solve_transpose_complex(&mut b, &mut [Z::default(); N]);
        for j in 0..N {
            assert_eq!(b[j], Z::new(re[j], im[j]));
        }
    }
    Ok(())
}
