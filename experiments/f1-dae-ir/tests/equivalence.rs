//! Same binary, same equations, two dispatch engines. Dense elimination
//! is confined to this small verification harness.
use f1_dae_ir::{
    Assembler, Assembly, Builder, Circuit, DaeEvalContract, Entry, EvalMode, GenericAssembler,
    LegacyMatchAssembler,
    fixture::{Models, PARAMS, cell},
};
use std::array::from_fn;

type State = [f64; 4];

#[derive(Default)]
struct Trace {
    modes: Vec<(EvalMode, bool)>,
    stamps: Vec<(Entry, u64)>,
    states: Vec<u64>,
    biases: Vec<u64>,
}

fn bits(v: f64) -> u64 {
    assert!(v.is_finite());
    v.to_bits()
}

impl Trace {
    fn record(&mut self, mode: EvalMode, a: &Assembly) {
        self.modes.push((mode, a.limited));
        self.stamps
            .extend(a.entries().iter().map(|&(k, v)| (k, bits(v))));
    }

    fn check(&self, other: &Self) {
        assert_eq!(self.modes, other.modes);
        assert_eq!(self.stamps, other.stamps);
        assert_eq!(self.states, other.states);
        assert_eq!(self.biases, other.biases);
    }
}

fn solve<const N: usize>(matrix: [[f64; N]; N], rhs: [f64; N]) -> [f64; N] {
    let (mut a, mut b) = (matrix, rhs);
    for k in 0..N {
        let pivot = (k..N)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        a.swap(k, pivot);
        b.swap(k, pivot);
        assert!(a[k][k].abs() > 1e-18);
        for i in k + 1..N {
            let factor = a[i][k] / a[k][k];
            for j in k + 1..N {
                a[i][j] -= factor * a[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    for i in (0..N).rev() {
        for j in i + 1..N {
            b[i] -= a[i][j] * b[j];
        }
        b[i] /= a[i][i];
    }
    for (row, r) in matrix.iter().zip(rhs) {
        let check: f64 = row.iter().zip(b).map(|(a, x)| a * x).sum();
        let scale = r.abs() + row.iter().zip(b).map(|(a, x)| (a * x).abs()).sum::<f64>();
        assert!((check - r).abs() <= 32.0 * f64::EPSILON * scale);
    }
    b
}

fn newton<A: Assembler>(
    circuit: &mut Circuit<A>,
    trace: &mut Trace,
    mut x: State,
    drive: State,
    previous: Option<State>,
) -> (State, State) {
    let (mode, k) = if previous.is_some() {
        (EvalMode::Tran, 1.0 / 0.4e-9)
    } else {
        (EvalMode::Dc, 0.0)
    };
    let old = previous.unwrap_or_default();
    for _ in 0..64 {
        let at = DaeEvalContract::new(mode, &x, &PARAMS);
        let a = circuit.assemble(at);
        trace.record(mode, a);
        // Advance the junction bias in bounded steps. Never certify a
        // clipped residual, or use its Jacobian at the unconstrained x.
        if a.limited {
            circuit.accept();
            continue;
        }
        let residual = |a: &Assembly, point: DaeEvalContract<'_>| -> State {
            from_fn(|i| {
                let flow = a.get(Entry::F(i)) + k * (a.get(Entry::Q(i)) - old[i]);
                point.kcl(i, flow, drive[i])
            })
        };
        let r = residual(a, at);
        if r.iter().all(|v| v.abs() < 1e-15) {
            let q = from_fn(|i| a.get(Entry::Q(i)));
            circuit.accept();
            let clean = DaeEvalContract::new(EvalMode::CleanAudit, &x, &PARAMS);
            let audit = circuit.assemble(clean);
            trace.record(EvalMode::CleanAudit, audit);
            assert!(!audit.limited);
            assert_eq!(residual(audit, clean).map(bits), r.map(bits));
            trace.states.extend(x.map(bits));
            trace
                .biases
                .extend(circuit.snapshot().biases().iter().copied().map(bits));
            return (x, q);
        }
        let tangent = from_fn(|i| {
            from_fn(|j| at.tangent(i, j, a.get(Entry::J(i, j)) + k * a.get(Entry::C(i, j))))
        });
        let delta = solve(tangent, r);
        circuit.accept();
        let damping = 0.25 / delta.iter().fold(0.25_f64, |peak, d| peak.max(d.abs()));
        x = from_fn(|i| x[i] - damping * delta[i]);
    }
    panic!("Newton failed at {x:?}");
}

fn sweep<A: Models>(workers: usize) -> Trace {
    let mut builder = Builder::<A>::new(4, PARAMS.len(), workers);
    cell(&mut builder, 0);
    let mut c = builder.build();
    let mut trace = Trace::default();
    let mut drive = [0.7e-3, 0.5e-3, 0., -0.06e-3];
    let (bias, mut q) = newton(&mut c, &mut trace, [0.; 4], drive, None);
    assert!(trace.modes.iter().any(|&(_, limited)| limited));
    assert!(bias[0] > 0.2 && bias[1] > 0.7 && bias[2] > 0.0 && bias[3] < 0.0);

    // Real block form of (J + i omega C) z = b at the solved bias.
    for hz in [1.0e6, 1.0e8, 1.0e9] {
        let a = c.assemble(DaeEvalContract::new(EvalMode::Ac, &bias, &PARAMS));
        trace.record(EvalMode::Ac, a);
        assert!(!a.limited);
        let omega = std::f64::consts::TAU * hz;
        let mut matrix = [[0.0; 8]; 8];
        for i in 0..4 {
            for j in 0..4 {
                let g = a.get(Entry::J(i, j));
                let b = omega * a.get(Entry::C(i, j));
                matrix[i][j] = g;
                matrix[i + 4][j + 4] = g;
                matrix[i][j + 4] = -b;
                matrix[i + 4][j] = b;
            }
        }
        let z = solve(matrix, [0., 1e-5, 0., 0., 0., 0., 0., 0.]);
        assert!(z[0].abs() > 1e-8 && z[4].abs() > 1e-8);
        trace.states.extend(z.map(bits));

        let adjoint = solve(
            from_fn(|i| from_fn(|j| matrix[j][i])),
            [1., 0., 0., 0., 0., 0., 0., 0.],
        );
        let noise = c.assemble(DaeEvalContract::noise(&bias, &PARAMS, hz));
        trace.record(EvalMode::Noise, noise);
        let psd = noise.output_psd(|i| zams_solve::Complex64::new(adjoint[i], -adjoint[i + 4]));
        assert!(psd > 0.0 && !noise.limited);
        trace.states.push(bits(psd));
    }

    // Backward Euler with a current pulse, then a return to the bias drive.
    let mut x = bias;
    for step in 0..12 {
        drive[1] = if step < 6 { 0.22e-3 } else { 0.5e-3 };
        let start = c.snapshot();
        let next = newton(&mut c, &mut trace, x, drive, Some(q));
        if step == 0 {
            // Reject a whole converged step, including its Newton history.
            c.restore(&start);
            let retry = newton(&mut c, &mut trace, x, drive, Some(q));
            assert_eq!(next.0.map(bits), retry.0.map(bits));
            assert_eq!(next.1.map(bits), retry.1.map(bits));
        }
        assert_ne!(next.0.map(bits), x.map(bits));
        (x, q) = next;
    }
    trace
}

#[test]
fn same_binary_dc_ac_tran_at_zero_ulp() {
    let reference = sweep::<LegacyMatchAssembler>(1);
    for workers in [1, 4, 8] {
        reference.check(&sweep::<GenericAssembler>(workers));
        if workers > 1 {
            reference.check(&sweep::<LegacyMatchAssembler>(workers));
        }
    }
    println!(
        "0 ULP, both engines at 1T/4T/8T, per run: {} assemblies, {} F/Q/J/C/Fp/Qp/Noise entries, {} solved scalars, {} snapshot scalars",
        reference.modes.len(),
        reference.stamps.len(),
        reference.states.len(),
        reference.biases.len()
    );
}
