//! The two paths share device cards and the sparse linear algebra library.
//! F1 gets no operating point, matrix, step, transfer or noise result from zams.
use super::deck::*;
use f1_dae_ir::{Assembler, Circuit, DaeEvalContract as At, Entry, EvalMode};
use zams_solve::{
    Complex64, Config, Method, Node, Result, Simulator,
    linear::{Backend, Matrix, SparseFactor},
};

#[derive(Default)]
pub struct Trace {
    pub dc: Vec<f64>,
    pub ac: Vec<f64>,
    pub tran: Vec<f64>,
    pub output: Vec<f64>,
    pub input: Vec<f64>,
}

impl Trace {
    pub fn check(&self, other: &Self, exact: bool) {
        for (name, a, b, tol, relative) in [
            ("DC V", &self.dc, &other.dc, 2e-12, false),
            ("AC ohm", &self.ac, &other.ac, 5e-9, false),
            ("TRAN V", &self.tran, &other.tran, 2e-12, false),
            ("Noise out rel", &self.output, &other.output, 5e-11, true),
            ("Noise in rel", &self.input, &other.input, 5e-11, true),
        ] {
            assert_eq!(a.len(), b.len());
            assert!(!a.is_empty());
            let mut max = 0.0_f64;
            let mut same = 0;
            for (i, (&x, &y)) in a.iter().zip(b).enumerate() {
                assert!(x.is_finite() && y.is_finite());
                if relative {
                    assert!(x > 0. && y > 0.);
                }
                if x.to_bits() == y.to_bits() {
                    same += 1;
                }
                if exact {
                    assert_eq!(x.to_bits(), y.to_bits(), "{name}[{i}] {x:?} vs {y:?}");
                }
                let err = (x - y).abs() / if relative { x.abs() } else { 1. };
                assert!(err <= tol, "{name}[{i}] {x:?} vs {y:?}, error {err:e}");
                max = max.max(err);
            }
            if !exact {
                println!("{name}: max {max:.9e} ({same}/{} identical)", a.len());
            }
        }
        assert!(
            self.tran
                .iter()
                .skip(OUT)
                .step_by(DIM)
                .any(|&v| (v - self.dc[OUT]).abs() > 1e-3)
        );
        assert!(self.output[0] > 5. * self.output[1]);
    }
}

pub fn shipped(deck: &Deck, workers: usize) -> Result<Trace> {
    let c = &deck.reference;
    c.set_osdi_workers(workers);
    let mut trace = Trace {
        dc: c.dc(0., &Backend::Sparse)?,
        ..Default::default()
    };
    let ac = c.map_ac_frequencies(&HZ, None, workers, &Backend::Sparse, |point| point)?;
    let noise = c.noise_sweep_with_workers(
        &HZ,
        (Node(OUT), zams_solve::GROUND),
        "iin",
        workers,
        &Backend::Sparse,
    )?;
    for (i, hz) in HZ.into_iter().enumerate() {
        assert_eq!(ac[i].frequency_hz, hz);
        assert_eq!(noise[i].frequency_hz, hz);
        trace.ac.extend(ac[i].x.iter().flat_map(|z| [z.re, z.im]));
        trace.output.push(noise[i].output_psd);
        trace.input.push(noise[i].input_psd);
    }
    let config = Config {
        backend: Backend::Sparse,
        method: Method::BackwardEuler,
        osdi_workers: workers,
        adaptive: false,
        initial_step: H,
        max_step: H,
        ..Config::default()
    };
    let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
    for k in 1..=STEPS {
        let end = k as f64 * H;
        let (step, _) = sim.step(end)?;
        assert_eq!(step.method, Method::BackwardEuler);
        assert_eq!(step.end, end);
        trace.tran.extend_from_slice(&step.last);
    }
    Ok(trace)
}

// Matrix::add elides exact zeros. Re-analyze when a device changing
// operating region changes the ordered pattern or invalidates a pivot.
#[derive(Default)]
struct Factor(Option<SparseFactor>);

impl Factor {
    fn load(&mut self, a: &Matrix) -> Result<&SparseFactor> {
        if self.0.as_mut().is_none_or(|f| f.factor(a).is_err()) {
            let mut f = SparseFactor::analyze(a)?;
            f.factor(a)?;
            self.0 = Some(f);
        }
        Ok(self.0.as_ref().unwrap())
    }
}

fn newton<A: Assembler>(
    factor: &mut Factor,
    c: &mut Circuit<A>,
    mut x: Vec<f64>,
    drive: f64,
    previous: Option<&[f64]>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let mode = if previous.is_some() {
        EvalMode::Tran
    } else {
        EvalMode::Dc
    };
    let k = if previous.is_some() { H.recip() } else { 0. };
    for _ in 0..64 {
        let a = c.assemble(At::new(mode, &x, &P));
        if a.limited {
            c.accept();
            continue;
        }
        let mut r = vec![0.; DIM];
        let mut q = vec![0.; DIM];
        let mut jac = Matrix::new(DIM);
        for &(key, v) in a.entries() {
            match key {
                Entry::F(i) => r[i] = v,
                Entry::Q(i) => q[i] = v,
                Entry::J(i, j) => jac.add(i, j, v),
                Entry::C(i, j) => jac.add(i, j, k * v),
                _ => {}
            }
        }
        c.accept();
        r[INPUT] -= drive;
        r[VDD] -= SUPPLY;
        if let Some(old) = previous {
            for i in 0..DIM {
                r[i] += k * (q[i] - old[i]);
            }
        }
        if r.iter().all(|v| v.abs() < 1e-15) {
            return Ok((x, q));
        }
        let mut dx = r;
        factor.load(&jac)?.solve(&mut dx, &mut vec![0.; DIM]);
        let damping = 0.1 / dx.iter().fold(0.1_f64, |m, v| m.max(v.abs()));
        for (v, d) in x.iter_mut().zip(dx) {
            *v -= damping * d;
        }
    }
    panic!("F1 {mode:?} did not converge");
}

pub fn f1<A: Assembler>(deck: &Deck, c: &mut Circuit<A>) -> Result<Trace> {
    let mut factor = Factor::default();
    let (bias, mut q) = newton(&mut factor, c, vec![0.; DIM], deck.drive.value(0.), None)?;
    let mut trace = Trace {
        dc: bias,
        ..Default::default()
    };
    small_signal(c, &mut trace)?;
    let mut x = trace.dc.clone();
    for i in 1..=STEPS {
        (x, q) = newton(&mut factor, c, x, deck.drive.value(i as f64 * H), Some(&q))?;
        trace.tran.extend_from_slice(&x);
    }
    Ok(trace)
}

fn small_signal<A: Assembler>(c: &mut Circuit<A>, trace: &mut Trace) -> Result<()> {
    let mut ac_factor = Factor::default();
    for hz in HZ {
        let a = c.assemble(At::new(EvalMode::Ac, &trace.dc, &P));
        let omega = std::f64::consts::TAU * hz;
        // Real block form of J + j omega C. Reuse its factor for the
        // transpose solve. The second half of that result is -Im(z).
        let mut matrix = Matrix::new(2 * DIM);
        for &(key, v) in a.entries() {
            match key {
                Entry::J(i, j) => {
                    matrix.add(i, j, v);
                    matrix.add(i + DIM, j + DIM, v);
                }
                Entry::C(i, j) => {
                    matrix.add(i, j + DIM, -omega * v);
                    matrix.add(i + DIM, j, omega * v);
                }
                _ => {}
            }
        }
        let factor = ac_factor.load(&matrix)?;
        let mut ac = vec![0.; 2 * DIM];
        let mut work = vec![0.; 2 * DIM];
        ac[INPUT] = 1.;
        factor.solve(&mut ac, &mut work);
        trace.ac.extend((0..DIM).flat_map(|i| [ac[i], ac[i + DIM]]));
        let mut adjoint = vec![0.; 2 * DIM];
        adjoint[OUT] = 1.;
        factor.solve_transpose(&mut adjoint, &mut work);
        let noise = c.assemble(At::noise(&trace.dc, &P, hz));
        let psd = noise.output_psd(|i| Complex64::new(adjoint[i], -adjoint[i + DIM]));
        trace.output.push(psd);
        trace
            .input
            .push(psd / Complex64::new(ac[OUT], ac[OUT + DIM]).norm2());
    }
    Ok(())
}

/// Eliminate Newton stopping differences by re-stamping both paths at
/// exactly the same bias. Check both sparsity directions, including zeros.
pub fn audit(deck: &Deck, shipped: &Trace) -> Result<()> {
    let x = &shipped.dc;
    let c = &deck.reference;
    let mut ir = deck.bind::<f1_dae_ir::GenericAssembler>(1)?;
    let a = ir.assemble(At::new(EvalMode::CleanAudit, x, &P));
    assert!(!a.limited);
    let r = c.dc_residual(0., x)?;
    println!("dc input residual {:e}", r[INPUT]);
    let q = c.charges(x)?;
    let mut max = [0.0_f64; 4];
    let mut same = [0; 4];
    let mut total = [0; 4];
    let mut check = |k: usize, u: f64, v: f64| {
        assert!(u.is_finite() && v.is_finite());
        max[k] = max[k].max((u - v).abs());
        same[k] += usize::from(u.to_bits() == v.to_bits());
        total[k] += 1;
    };
    for i in 0..DIM {
        let drive = match i {
            INPUT => deck.drive.value(0.),
            VDD => SUPPLY,
            _ => 0.,
        };
        check(0, r[i], a.get(Entry::F(i)) - drive);
        check(1, q[i], a.get(Entry::Q(i)));
    }
    let (j, c) = c.ac_jacobians(0., x)?;
    let a = ir.assemble(At::new(EvalMode::Ac, x, &P));
    for (k, matrix) in [(2, &j), (3, &c)] {
        for i in 0..DIM {
            for &(col, v) in matrix.row(i) {
                let key = if k == 2 {
                    Entry::J(i, col)
                } else {
                    Entry::C(i, col)
                };
                check(k, v, a.get(key));
            }
        }
    }
    for &(key, v) in a.entries() {
        match key {
            Entry::J(i, k) => assert_eq!(j.get(i, k).to_bits(), v.to_bits()),
            Entry::C(i, k) => assert_eq!(c.get(i, k).to_bits(), v.to_bits()),
            _ => {}
        }
    }
    println!("fixed bias F/Q/J/C: {max:?}, identical {same:?} / {total:?}");
    assert_eq!(same, total);
    directional(&mut ir, x, &j, &c);

    // Check that each model family actually contributes at the output.
    let ranked = deck.reference.ranked_noise_sweep(
        &HZ[..1],
        (Node(OUT), zams_solve::GROUND),
        "iin",
        usize::MAX,
        1,
        &Backend::Sparse,
    )?;
    let sources = &ranked[0].contributors;
    for (label, model, kind) in [
        ("R thermal", "resistor[", ""),
        ("D shot + flicker", "diode[", ""),
        ("MOS1 thermal", "device[", ".source"),
        ("MOS1 flicker", "device[", ".flicker"),
        ("BSIM4 thermal", "osdi[", ".thermal"),
        ("BSIM4 flicker", "osdi[", ".flicker"),
    ] {
        let contribution: f64 = sources
            .iter()
            .filter(|(label, _)| label.starts_with(model) && label.contains(kind))
            .map(|(_, value)| value)
            .sum();
        println!("10 Hz {label} {contribution:e} V²/Hz");
        assert!(contribution > 0.);
    }

    // Only this diagnostic holds the two DC points equal.
    let mut fixed = Trace {
        dc: x.clone(),
        ..Default::default()
    };
    small_signal(&mut ir, &mut fixed)?;
    for (name, a, b, relative, tolerance) in [
        ("AC", &shipped.ac, &fixed.ac, false, 1e-8),
        ("output PSD", &shipped.output, &fixed.output, true, 1e-10),
        ("input PSD", &shipped.input, &fixed.input, true, 1e-10),
    ] {
        assert_eq!(a.len(), b.len());
        assert!(b.iter().all(|v| v.is_finite()));
        let max = a
            .iter()
            .zip(b)
            .map(|(&s, &v)| (s - v).abs() / if relative { s.abs() } else { 1. })
            .fold(0.0, f64::max);
        println!("fixed bias {name} max {max:e}");
        assert!(max < tolerance);
    }
    Ok(())
}

// Perturb every drain, gate and source together. Compare F1's centered
// differences with products of the bit-checked shipped J and C matrices.
fn directional(ir: &mut Circuit<f1_dae_ir::GenericAssembler>, x: &[f64], j: &Matrix, c: &Matrix) {
    let mut dx = vec![0.; DIM];
    for cell in dx[3..].as_chunks_mut::<3>().0 {
        *cell = [0.6, -1.6, -0.25];
    }
    type Row = fn(usize) -> Entry;
    for (name, row, tangent) in [("F", Entry::F as Row, j), ("Q", Entry::Q as Row, c)] {
        let product = tangent.product(&dx);
        let mut sample = |h: f64| {
            let at: Vec<_> = x.iter().zip(&dx).map(|(&v, &d)| v + h * d).collect();
            let a = ir.assemble(At::new(EvalMode::CleanAudit, &at, &P));
            (0..DIM).map(|i| a.get(row(i))).collect::<Vec<_>>()
        };
        let errors = [3e-3, 3e-4, 3e-5].map(|h| {
            let (lo, hi) = (sample(-h), sample(h));
            let (mut defect, mut norm) = (0.0_f64, 0.0_f64);
            for i in 0..DIM {
                let fd = (hi[i] - lo[i]) / (2. * h);
                assert!(fd.is_finite() && product[i].is_finite());
                defect = defect.max((fd - product[i]).abs());
                norm = norm.max(fd.abs()).max(product[i].abs());
            }
            defect / norm
        });
        println!("array {name} FD: {errors:?}");
        assert!(
            errors[2] <= 1e-6
                && errors
                    .windows(2)
                    .all(|p| (1.8..=2.2).contains(&(p[0] / p[1]).log10()))
        );
    }
}
