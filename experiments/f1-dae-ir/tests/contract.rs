use f1_dae_ir::{
    Assembly, Binder, Branch, Builder, Capacitor, DaeDevice, DaeEvalContract, Diode, Entry,
    EvalMode, GROUND, GenericAssembler, Law, Mosfet, PERMANENT_SHUNT_S, Resistor, Stamp,
};

fn words(a: &Assembly) -> Vec<(Entry, u64)> {
    a.entries().iter().map(|&(k, v)| (k, v.to_bits())).collect()
}

#[test]
fn clean_audit_cannot_limit_perturb_or_commit_a_trial() {
    for threads in [1, 4, 8] {
        let mut b = Builder::<GenericAssembler>::new(2, 2, threads);
        b.push(Diode {
            pins: [0, GROUND],
            saturation: 0,
            ideality: 1,
        });
        let mut c = b.build();
        let x = [0.51, 0.75];
        let p = [7e-10, 1.2];
        let step = DaeEvalContract::dc_step(&x, &p, 0.25, 1e-5);
        assert!(step.enable_lim());
        assert_eq!(step.shunt_s(), 1e-5);
        let clipped = c.assemble(step);
        assert!(clipped.limited);
        assert_eq!(
            step.kcl(1, clipped.get(Entry::F(1)), 4.0),
            1e-5 * x[1] - 1.0
        );
        assert_eq!(step.tangent(1, 1, clipped.get(Entry::J(1, 1))), 1e-5);
        assert_eq!(step.tangent(1, 0, clipped.get(Entry::J(1, 0))), 0.0);
        let first = words(clipped);

        let clean = DaeEvalContract::new(EvalMode::CleanAudit, &x, &p);
        assert!(!clean.enable_lim());
        assert_eq!(clean.shunt_s().to_bits(), 0);
        assert_eq!(PERMANENT_SHUNT_S.to_bits(), 0);
        let true_bias = c.assemble(clean);
        assert!(!true_bias.limited);
        assert!(true_bias.get(Entry::F(0)) > 1e-3);
        // No numerical return on the unused node.
        assert_eq!(true_bias.get(Entry::F(1)).to_bits(), 0);
        assert_eq!(true_bias.get(Entry::J(1, 1)).to_bits(), 0);
        assert_eq!(clean.kcl(1, true_bias.get(Entry::F(1)), 4.0), -4.0);
        assert_eq!(
            clean.tangent(1, 1, true_bias.get(Entry::J(1, 1))).to_bits(),
            0
        );
        let unlimited = words(true_bias);
        assert_ne!(unlimited, first);
        assert_eq!(c.snapshot().biases(), [0.0]);
        c.accept();
        assert_eq!(c.snapshot().biases(), [0.1]);

        let saved = c.snapshot();
        let tran = DaeEvalContract::new(EvalMode::Tran, &x, &p);
        let trial = words(c.assemble(tran));
        assert_ne!(trial, first);
        c.rollback();
        assert_eq!(c.snapshot().biases(), [0.1]);
        assert_eq!(words(c.assemble(tran)), trial);
        c.accept();
        assert_eq!(c.snapshot().biases(), [0.2]);
        assert_eq!(words(c.assemble(clean)), unlimited);
        c.restore(&saved);
        assert_eq!(words(c.assemble(tran)), trial);
        assert_eq!(
            words(c.assemble(DaeEvalContract::new(EvalMode::Ac, &x, &p))),
            unlimited
        );
    }
}

#[test]
fn mos_masks_are_exact_and_survive_cutoff() {
    use Entry::*;
    let mut b = Builder::<GenericAssembler>::new(4, 3, 1);
    b.push(Mosfet {
        pins: [0, 1, 2, 3],
        beta: 0,
        threshold: 1,
        cox: 2,
    });
    let mut c = b.build();
    let p = [1.7e-3, 0.32, 2.2e-12];
    let mut mask = Vec::new();
    for row in 0..4 {
        if row == 0 || row == 2 {
            mask.extend([F(row), Fp(row, 0), Fp(row, 1)]);
            mask.extend((0..4).map(|col| J(row, col)));
        }
        mask.extend([Q(row), Qp(row, 2)]);
        for col in 0..4 {
            if row == 1 || col == 1 || row == col {
                mask.push(C(row, col));
            }
        }
    }
    mask.sort();
    for gate in [0.95, 0.1] {
        let x = [0.5, gate, 0.05, -0.1];
        let a = c.assemble(DaeEvalContract::new(EvalMode::CleanAudit, &x, &p));
        assert_eq!(a.entries().iter().map(|e| e.0).collect::<Vec<_>>(), mask);
        assert_eq!(a.get(F(0)), -a.get(F(2)));
        assert_eq!(a.get(F(0)) > 0.0, gate > 0.32);
        assert!((0..4).map(|i| a.get(Q(i))).sum::<f64>().abs() < 1e-27);
        for col in 0..4 {
            assert_eq!(a.get(J(0, col)), -a.get(J(2, col)));
            assert!((0..4).map(|i| a.get(C(i, col))).sum::<f64>().abs() < 1e-27);
        }
        if gate == 0.1 {
            for &(entry, v) in a.entries() {
                if matches!(entry, F(_) | J(..) | Fp(..)) {
                    assert_eq!(v.to_bits(), 0);
                }
            }
        }
    }
}

#[test]
fn tied_pins_ground_and_signed_quads() {
    use Entry::*;
    let mut b = Builder::<GenericAssembler>::new(2, 3, 4);
    b.push(Resistor {
        pins: [0, 1],
        resistance: 0,
        kelvin: 1,
    });
    b.push(Capacitor {
        pins: [0, 0],
        capacitance: 2,
        cubic: 0.6,
    });
    b.push(Capacitor {
        pins: [GROUND, 1],
        capacitance: 2,
        cubic: 0.0,
    });
    let mut c = b.build();
    let a = c.assemble(DaeEvalContract::new(
        EvalMode::CleanAudit,
        &[0.75, 0.25],
        &[4., 300., 0.5],
    ));
    let expected = [
        (F(0), 0.125),
        (F(1), -0.125),
        (Q(0), 0.0),
        (Q(1), 0.125),
        (J(0, 0), 0.25),
        (J(0, 1), -0.25),
        (J(1, 0), -0.25),
        (J(1, 1), 0.25),
        (C(0, 0), 0.0),
        (C(1, 1), 0.5),
        (Fp(0, 0), -0.03125),
        (Fp(0, 1), -0.125 * 0.0039),
        (Fp(1, 0), 0.03125),
        (Fp(1, 1), 0.125 * 0.0039),
        (Qp(0, 2), 0.0),
        (Qp(1, 2), 0.25),
    ];
    assert_eq!(words(a), expected.map(|(k, v): (_, f64)| (k, v.to_bits())));
}

// A test-only flux row on a branch unknown. No changes to the engine.
struct Flux(f64);

impl DaeDevice for Flux {
    type Slots = Branch<1, 1>;
    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(Law::Charge, [0, GROUND], [0], [0])
    }
    fn eval(&self, h: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let l = self.0 * at.p[0];
        out.put(*h, l * at.x[0], [l], [self.0 * at.x[0]]);
    }
}

#[test]
fn path_order_survives_round_robin_partition_and_batching() {
    // In worker order 1e20 + 1 - 1e20 loses the unit. Path order keeps it.
    for threads in [1, 4, 8] {
        let mut b = Builder::<GenericAssembler>::new(1, 1, threads);
        b.push(Flux(1e20));
        b.push(Flux(-1e20));
        for _ in 2..8 {
            b.push(Flux(0.0));
        }
        b.push(Flux(1.0));
        let mut c = b.build();
        let a = c.assemble(DaeEvalContract::new(EvalMode::CleanAudit, &[2.0], &[0.5]));
        assert_eq!(
            a.entries(),
            [
                (Entry::Q(0), 1.0),
                (Entry::C(0, 0), 0.5),
                (Entry::Qp(0, 0), 2.0)
            ]
        );
    }
}
