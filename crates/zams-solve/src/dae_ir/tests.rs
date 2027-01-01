use super::*;
use std::{
    collections::HashSet,
    sync::{Arc, Mutex},
    thread::{self, ThreadId},
};

const P: [f64; 5] = [820., 315., 1.3e-12, 7e-10, 1.2];
const X: [f64; 2] = [0.46, 0.06];
const R: Resistor = Resistor {
    pins: [0, GROUND],
    resistance: 0,
    kelvin: 1,
};
const C: Capacitor = Capacitor {
    pins: [0, 1],
    capacitance: 2,
    cubic: 0.6,
};
const D: Diode = Diode {
    pins: [0, 1],
    saturation: 3,
    ideality: 4,
    kf: 2e-15,
    af: 1.,
};

fn cell() -> Circuit<GenericAssembler> {
    let mut b = Builder::new(X.len(), P.len(), 1);
    b.push(R);
    b.push(C);
    b.push(D);
    b.build()
}

fn bits(a: &Assembly) -> Vec<(Entry, u64)> {
    a.entries()
        .iter()
        .map(|&(entry, value)| {
            assert!(value.is_finite(), "{entry:?}");
            (entry, value.to_bits())
        })
        .collect()
}

#[test]
fn audit_and_noise_preserve_the_pending_limited_trial() {
    let mut ir = cell();
    let step = DaeEvalContract::dc_step(&X, &P, 0.25, 1e-5);
    assert!(ir.assemble(step).limited);
    let at = DaeEvalContract::new(EvalMode::CleanAudit, &X, &P);
    assert!(!at.enable_lim());
    assert_eq!(PERMANENT_SHUNT_S.to_bits(), 0.0_f64.to_bits());
    assert_eq!(at.shunt_s().to_bits(), 0);
    assert_eq!(at.kcl(0, 0.5, 4.), -3.5);
    assert_eq!(at.tangent(0, 0, 0.).to_bits(), 0);

    let clean = ir.assemble(at);
    assert!(!clean.limited);
    let current = -clean.get(Entry::F(1));
    let expected = P[3] * crate::detmath::expm1((X[0] - X[1]) / (P[4] * 0.02585));
    assert_eq!(current.to_bits(), expected.to_bits());
    let unlimited = bits(clean);
    for hz in [10., 1e9] {
        let noise = ir.assemble(DaeEvalContract::noise(&X, &P, hz));
        assert!(!noise.limited);
        let shot = 2. * 1.602176634e-19 * current;
        let flicker = D.kf * current / hz;
        let thermal = 4. * 1.380649e-23 * P[1] / R.ohms(&P);
        assert_eq!(noise.entries().len(), 2);
        assert_eq!(noise.get(Entry::Noise(0, 1)), shot + flicker);
        assert_eq!(noise.get(Entry::Noise(0, GROUND)), thermal);
    }
    assert_eq!(ir.snapshot().biases(), [0.; 3]);
    ir.accept();
    let saved = ir.snapshot();
    assert_eq!(saved.biases(), [0., 0., 0.1]);
    let tran = DaeEvalContract::new(EvalMode::Tran, &X, &P);
    let trial = bits(ir.assemble(tran));
    ir.rollback();
    assert_eq!(ir.snapshot().biases(), saved.biases());
    assert_eq!(bits(ir.assemble(tran)), trial);
    ir.accept();
    assert_eq!(ir.snapshot().biases(), [0., 0., 0.2]);
    assert_eq!(bits(ir.assemble(at)), unlimited);
    ir.restore(&saved);
    assert_eq!(bits(ir.assemble(tran)), trial);
}

#[test]
fn flow_and_charge_include_parameter_directions() {
    let mut ir = cell();
    let dp = [1200., -150., 1e-12, 5e-10, 0.6];
    let at = ir.assemble(DaeEvalContract::new(EvalMode::CleanAudit, &X, &P));
    let product = |entry: fn(usize, usize) -> Entry| {
        dp.iter()
            .enumerate()
            .map(|(j, d)| d * at.get(entry(0, j)))
            .sum::<f64>()
    };
    let derivatives = [product(Entry::Fp), product(Entry::Qp)];
    let mut sample = |h: f64| {
        let p: [f64; 5] = std::array::from_fn(|i| P[i] + h * dp[i]);
        let a = ir.assemble(DaeEvalContract::new(EvalMode::CleanAudit, &X, &p));
        [a.get(Entry::F(0)), a.get(Entry::Q(0))]
    };
    for h in [1e-5, 1e-6] {
        let (lo, hi) = (sample(-h), sample(h));
        for (i, d) in derivatives.into_iter().enumerate() {
            let fd = (hi[i] - lo[i]) / (2. * h);
            assert!(d != 0. && (fd - d).abs() <= 1e-8 * d.abs(), "{fd} vs {d}");
        }
    }
}

// One observer per partition verifies which threads actually evaluated it.
struct Observer(Arc<Mutex<HashSet<ThreadId>>>);

impl DeviceIr for Observer {
    type Slots = ();
    fn bind(&self, _: &mut Binder<'_>) {}
    fn eval(&self, _: &(), _: DaeEvalContract<'_>, _: &mut Stamp<'_>) {
        self.0.lock().unwrap().insert(thread::current().id());
    }
}

#[test]
fn caller_and_parallel_partitions_preserve_all_stamp_bits() {
    for (count, parallel) in [(1044, false), (8192, true)] {
        let mut baseline = None;
        for workers in [1, 4, 8] {
            let ids = Arc::new(Mutex::new(HashSet::new()));
            let mut b = Builder::<GenericAssembler>::new(X.len(), P.len(), workers);
            for _ in 0..8 {
                b.push(Observer(ids.clone()));
            }
            // Shared destinations across batches and partitions make the
            // result sensitive to rounding in any intermediate partial sum.
            for i in 8..count {
                match i % 3 {
                    0 => b.push(R),
                    1 => b.push(C),
                    _ => b.push(D),
                }
            }
            let mut ir = b.build();
            let active = if parallel { workers } else { 1 };
            assert_eq!(ir.assembly_threads(), active);
            let clipped = ir.assemble(DaeEvalContract::new(EvalMode::Dc, &X, &P));
            assert!(clipped.limited);
            let dc = bits(clipped);
            {
                let seen = ids.lock().unwrap();
                assert!(seen.contains(&thread::current().id()));
                assert_eq!(seen.len(), active);
            }
            let clean = bits(ir.assemble(DaeEvalContract::new(EvalMode::CleanAudit, &X, &P)));
            let noise = bits(ir.assemble(DaeEvalContract::noise(&X, &P, 10.)));
            ir.accept();
            let biases: Vec<_> = ir.snapshot().biases().iter().map(|v| v.to_bits()).collect();
            let run = (dc, clean, noise, biases);
            if let Some(serial) = &baseline {
                assert_eq!(&run, serial, "{count} devices, {workers} partitions");
            } else {
                baseline = Some(run);
            }
        }
    }
}
