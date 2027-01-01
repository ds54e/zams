//! Centered directional differences at fixed, unlimited biases. Score F
//! and Q independently so a large KCL term cannot hide charge errors.
use f1_dae_ir::{
    Builder, Capacitor, Circuit, DaeDevice, DaeEvalContract, Diode, Entry, EvalMode,
    GenericAssembler, Law, Mosfet, Resistor,
    fixture::{PARAMS, cell},
};
use std::array::from_fn;

const H: [f64; 6] = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8];

#[derive(Debug, Clone, Copy)]
enum Gate {
    Floor,
    Quadratic,
}

#[derive(Default)]
struct Results {
    floor: Vec<f64>,
    quadratic: Vec<f64>,
}

impl Results {
    fn check(&mut self, name: &str, gate: Gate, errors: [f64; 6]) {
        assert!(errors.iter().all(|e| e.is_finite()));
        println!(
            "{name} {gate:?} {}",
            errors.map(|e| format!("{e:.3e}")).join(" ")
        );
        match gate {
            Gate::Floor => {
                // Require two consecutive samples at the roundoff floor.
                let best = errors
                    .windows(2)
                    .map(|p| p[0].max(p[1]))
                    .fold(f64::INFINITY, f64::min);
                assert!(best <= 1e-10, "{name} {errors:?}");
                self.floor.push(best);
            }
            Gate::Quadratic => {
                let w = errors
                    .windows(3)
                    .find(|w| {
                        w[2] <= 1e-6
                            && w.windows(2)
                                .all(|p| (1.8..=2.2).contains(&(p[0] / p[1]).log10()))
                    })
                    .unwrap_or_else(|| panic!("no quadratic window for {name} {errors:?}"));
                self.quadratic.push(w[2]);
            }
        }
    }
}

struct Probe<const N: usize, const P: usize> {
    circuit: Circuit<GenericAssembler>,
    x: [f64; N],
    p: [f64; P],
}

impl<const N: usize, const P: usize> Probe<N, P> {
    fn new(device: impl DaeDevice, x: [f64; N], p: [f64; P]) -> Self {
        let mut b = Builder::new(N, P, 1);
        b.push(device);
        Self {
            circuit: b.build(),
            x,
            p,
        }
    }

    fn direction(
        &mut self,
        results: &mut Results,
        name: &str,
        law: Law,
        dx: [f64; N],
        dp: [f64; P],
        gate: Gate,
    ) {
        use Entry::*;
        type Column = fn(usize, usize) -> Entry;
        type Row = fn(usize) -> Entry;
        let (residual, jac, param): (Row, Column, Column) = match law {
            Law::Flow => (F, J, Fp),
            Law::Charge => (Q, C, Qp),
        };
        let a = self
            .circuit
            .assemble(DaeEvalContract::new(EvalMode::CleanAudit, &self.x, &self.p));
        let product: [f64; N] = from_fn(|i| {
            let state: f64 = dx
                .iter()
                .enumerate()
                .map(|(j, d)| a.get(jac(i, j)) * d)
                .sum();
            let params: f64 = dp
                .iter()
                .enumerate()
                .map(|(j, d)| a.get(param(i, j)) * d)
                .sum();
            state + params
        });
        assert!(product.iter().any(|v| *v != 0.0), "vacuous {name}");
        let mut sample = |h: f64| -> [f64; N] {
            let x: [f64; N] = from_fn(|i| self.x[i] + h * dx[i]);
            let p: [f64; P] = from_fn(|i| self.p[i] + h * dp[i]);
            let a = self
                .circuit
                .assemble(DaeEvalContract::new(EvalMode::CleanAudit, &x, &p));
            assert!(!a.limited);
            from_fn(|i| a.get(residual(i)))
        };
        let errors = H.map(|h| {
            let (lo, hi) = (sample(-h), sample(h));
            let (mut defect, mut norm) = (0_f64, 0_f64);
            for i in 0..N {
                let fd = (hi[i] - lo[i]) / (2.0 * h);
                assert!(fd.is_finite() && product[i].is_finite());
                norm = norm.max(product[i].abs()).max(fd.abs());
                defect = defect.max((product[i] - fd).abs());
            }
            defect / norm
        });
        results.check(name, gate, errors);
    }
}

#[test]
fn directional_fd() {
    use Gate::*;
    use Law::*;
    let mut results = Results::default();
    let r = &mut results;
    let pins = [0, 1];
    let mut resistor = Probe::new(
        Resistor {
            pins,
            resistance: 0,
            kelvin: 1,
        },
        [0.7, 0.1],
        [820., 315.],
    );
    resistor.direction(r, "R/F/x", Flow, [1., -0.8], [0.; 2], Floor);
    resistor.direction(r, "R/F/R", Flow, [0.; 2], [1200., 0.], Quadratic);
    resistor.direction(r, "R/F/T", Flow, [0.; 2], [0., 300.], Quadratic);

    for (cubic, gate) in [(0., Floor), (0.6, Quadratic)] {
        let mut cap = Probe::new(
            Capacitor {
                pins,
                capacitance: 0,
                cubic,
            },
            [0.65, -0.1],
            [1.3e-12],
        );
        cap.direction(r, "C/Q/x", Charge, [1.6, -1.2], [0.], gate);
        cap.direction(r, "C/Q/C", Charge, [0.; 2], [1.3e-12], Floor);
    }

    let mut diode = Probe::new(
        Diode {
            pins,
            saturation: 0,
            ideality: 1,
            kf: 2e-15,
            af: 1.2,
        },
        [0.46, 0.06],
        [7e-10, 1.2],
    );
    diode.direction(r, "D/F/x", Flow, [0.6, -0.2], [0.; 2], Quadratic);
    diode.direction(r, "D/F/Is", Flow, [0.; 2], [7e-10, 0.], Floor);
    diode.direction(r, "D/F/n", Flow, [0.; 2], [0., 1.2], Quadratic);

    let m = Mosfet {
        pins: [0, 1, 2, 3],
        beta: 0,
        threshold: 1,
        cox: 2,
    };
    for (region, x) in [
        ("triode", [0.25, 1.04, 0.07, -0.16]),
        ("reverse", [0.07, 1.04, 0.25, -0.16]),
        ("saturation", [0.85, 0.91, 0.07, -0.16]),
    ] {
        let mut mos = Probe::new(m, x, [1.7e-3, 0.32, 2.2e-12]);
        // Resolve cubic truncation above roundoff for three samples of h.
        // Each displacement stays within 10 mV of the selected bias.
        for (i, dx) in [
            [5., 10., -3., 1.],
            [-4., 8., 2., -1.],
            [3., -8., -2., 2.],
            [-3., -9., 2., 3.],
        ]
        .into_iter()
        .enumerate()
        {
            mos.direction(
                r,
                &format!("M/{region}/F/x{i}"),
                Flow,
                dx,
                [0.; 3],
                Quadratic,
            );
            mos.direction(
                r,
                &format!("M/{region}/Q/x{i}"),
                Charge,
                dx,
                [0.; 3],
                Quadratic,
            );
        }
        mos.direction(r, "M/F/beta", Flow, [0.; 4], [1.7e-3, 0., 0.], Floor);
        mos.direction(r, "M/F/Vth", Flow, [0.; 4], [0., 0.7, 0.], Floor);
        mos.direction(r, "M/Q/Cox", Charge, [0.; 4], [0., 0., 2.2e-12], Floor);
    }

    let mut builder = Builder::new(4, PARAMS.len(), 1);
    cell(&mut builder, 0);
    let mut all = Probe {
        circuit: builder.build(),
        x: [0.48, 0.95, 0.06, -0.05],
        p: PARAMS,
    };
    let dx = [0.6, -1.6, -0.25, 0.25];
    all.direction(r, "cell/F/x", Flow, dx, [0.; 12], Quadratic);
    all.direction(r, "cell/Q/x", Charge, dx, [0.; 12], Quadratic);
    all.direction(r, "cell/F/p", Flow, [0.; 4], PARAMS, Quadratic);
    all.direction(r, "cell/Q/p", Charge, [0.; 4], PARAMS, Floor);
    for (label, list) in [("floor", &r.floor), ("quadratic", &r.quadratic)] {
        println!(
            "{label}: {} checks, worst qualifying error {:.6e}",
            list.len(),
            list.iter().copied().fold(0.0, f64::max)
        );
    }
}
