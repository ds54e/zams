//! Compare the original 106c1645 lookup and Hermite contraction to the live
//! solver using the same screened, immutable vertices. The optional target
//! digest also covers fitting, terminal assembly and the certification cost.
//!
//! After building the release test, run the timing separately with
//! `flock -x /tmp/zams-gate.lock flock -x /tmp/zams-host.lock taskset -c 0-3`
//! followed by the test executable and `v0490_surrogate_turbo:: --ignored --nocapture`.
#![forbid(unsafe_code)]

use std::{hint::black_box, time::Instant};
use zams_solve::LocalStamp;

type Bias = [f64; 3];
type Sample = [[f64; 4]; 6]; // Id, Ib, Qg, Qd, Qs, Qb and their three derivatives
type Vertex = [[f64; 5]; 8];

fn axes() -> [Vec<f64>; 3] {
    [
        vec![-0.5, -0.125, 0., 0.25, 0.625, 0.875, 1.25, 1.75],
        vec![0., 0.125, 0.375, 1.],
        vec![-0.75, -0.25, 0.5],
    ]
}

const LIMITS: [f64; 4] = [2e-4, 2e-3, 2e-16, 2e-15];
const H: f64 = 1e-10;
const TOL: f64 = 1e-3;

fn pins([g, d, b]: Bias) -> [f64; 9] {
    [d, g, 0., b, d, 0., b, 0.03125, d - 0.0625]
}

// Reversible intrinsic channel in midpoint coordinates, asymmetric junctions
// and seven access conductances. The exact oracle never reads the table.
fn oracle(x: [f64; 9]) -> LocalStamp {
    let mut stamp = LocalStamp::default();
    stamp.clear(9);
    let [g, d, b] = [1, 4, 6].map(|j| x[j] - x[5]);
    let u = g - 0.5 * d;
    let v = b - 0.5 * d;
    let field = |scale: f64, value: f64, du: f64, dd: f64, dv: f64| {
        [value, du, dd - 0.5 * (du + dv), dv].map(|z| scale * z)
    };
    let channel = |y: &mut [f64], j: &mut [f64], row: usize, [value, dg, dd, db]: [f64; 4]| {
        y[row] += value;
        y[5] -= value;
        for (col, slope) in [(1, dg), (4, dd), (6, db)] {
            j[row * 9 + col] += slope;
            j[row * 9 + 5] -= slope;
            j[5 * 9 + col] -= slope;
            j[5 * 9 + 5] += slope;
        }
    };
    let a = 1. + 0.5 * u * u + 0.2 * v + 0.1 * u * v;
    let odd = field(
        1e-3,
        d * (a + 0.2 * d * d),
        d * (u + 0.1 * v),
        a + 0.6 * d * d,
        d * (0.2 + 0.1 * u),
    );
    let body = field(1e-6, v * (1. + d * d), 0., 2. * d * v, 1. + d * d);
    let drain = std::array::from_fn(|i| odd[i] - 0.5 * body[i]);
    channel(&mut stamp.f, &mut stamp.jf, 4, drain);
    channel(&mut stamp.f, &mut stamp.jf, 6, body);
    let qg = field(1e-15, 2. * u + 0.25 * d * d + 0.3 * v, 2., 0.5 * d, 0.3);
    let qd = field(
        1e-15,
        -0.7 * u + 0.1 * v + d * (0.2 + 0.1 * u),
        -0.7 + 0.1 * d,
        0.2 + 0.1 * u,
        0.1,
    );
    let qb = field(
        1e-15,
        -0.6 * u - 0.25 * d * d - 0.5 * v,
        -0.6,
        -0.5 * d,
        -0.5,
    );
    for (row, q) in [(1, qg), (4, qd), (6, qb)] {
        channel(&mut stamp.q, &mut stamp.jq, row, q);
    }
    for (a, z, scale) in [
        (0, 4, 1.),
        (2, 5, 1.5),
        (6, 7, 0.02),
        (6, 8, 0.03),
        (3, 6, 0.04),
        (3, 7, 0.05),
        (3, 8, 0.06),
        (7, 5, 1e-6),
        (8, 4, 3e-6),
    ] {
        let v = x[a] - x[z];
        let (i, g, tau) = if a >= 7 {
            (scale * v * (1. + v * v), scale * (1. + 3. * v * v), 1e-10)
        } else {
            (scale * v, scale, 0.)
        };
        for (r, sign) in [(a, 1.), (z, -1.)] {
            stamp.f[r] += sign * i;
            stamp.q[r] += sign * tau * i;
            stamp.jf[9 * r + a] += sign * g;
            stamp.jf[9 * r + z] -= sign * g;
            stamp.jq[9 * r + a] += sign * tau * g;
            stamp.jq[9 * r + z] -= sign * tau * g;
        }
    }
    stamp
}

// A 30 KiB table, with interior, seam and reversed drain queries.
fn stream() -> Vec<Bias> {
    (0..512)
        .map(|i| {
            let g = 0.1 + ((i * 73) % 151) as f64 / 100.;
            let d = ((i * 37) % 101) as f64 / 100.;
            let b = -0.5 + ((i * 31) % 81) as f64 / 100.;
            if i % 2 == 0 {
                [g, d, b]
            } else {
                [g - d, -d, b - d]
            }
        })
        .collect()
}

// Frozen scalar reference from in/v0410_wave9. Borrow the table storage so
// the two timings have identical data placement. Keep lookup, weights,
// summation order, orientation and finite checks independent of the candidate.
mod baseline {
    use super::{Bias, Sample, Vertex};

    pub struct Table<'a> {
        pub axes: &'a [Vec<f64>; 3],
        pub vertices: &'a [Vertex],
        pub usable: &'a [[bool; 2]],
    }

    #[derive(Clone, Copy)]
    struct Field {
        value: f64,
        gradient: Bias,
    }

    #[derive(Clone, Copy)]
    struct DevicePoint {
        id: Field,
        ib: Field,
        q: [Field; 4],
    }

    impl DevicePoint {
        fn finite(&self) -> bool {
            [&self.id, &self.ib]
                .into_iter()
                .chain(&self.q)
                .all(|f| f.value.is_finite() && f.gradient.iter().all(|v| v.is_finite()))
        }
    }

    type Lanes = [f64; 5];
    type Weights = [f64; 4];
    const G: usize = 1;
    const D: usize = 2;
    const B: usize = 4;

    #[derive(Clone, Copy)]
    struct Basis {
        value: Weights,
        derivative: Weights,
    }

    impl Basis {
        #[inline]
        fn new(lo: f64, hi: f64, x: f64) -> Self {
            let h = hi - lo;
            let t = (x - lo) / h;
            let s = 1. - t;
            let v = t * t * (1. + 2. * s);
            let dv = 6. * t * s / h;
            Self {
                value: [1. - v, h * t * s * s, v, -h * t * t * s],
                derivative: [-dv, s * (1. - 3. * t), dv, t * (3. * t - 2.)],
            }
        }
    }

    #[inline]
    fn blend(w: Weights, a: Lanes, da: Lanes, b: Lanes, db: Lanes) -> Lanes {
        std::array::from_fn(|i| (w[0] * a[i] + w[1] * da[i]) + (w[2] * b[i] + w[3] * db[i]))
    }

    #[inline]
    fn contract(w: Weights, row: [Lanes; 4]) -> Lanes {
        blend(w, row[0], row[1], row[2], row[3])
    }

    #[inline]
    fn shift(d: f64, drains: &[f64]) -> (f64, f64) {
        let width = drains[1];
        if d >= width || drains[0] > 0. {
            return (0., 0.);
        }
        let t = d / width;
        (
            0.5 * d * (1. - t) * (1. - t),
            0.5 * (1. - t) * (1. - 3. * t),
        )
    }

    impl Table<'_> {
        #[inline]
        fn cell(&self, [g, d, b]: [usize; 3]) -> usize {
            g + (self.axes[0].len() - 1) * (d + (self.axes[1].len() - 1) * b)
        }

        #[inline]
        pub fn eval(&self, bias: Bias) -> Option<Sample> {
            let DevicePoint {
                id,
                ib,
                q: [g, d, s, b],
            } = self.point(bias)?;
            Some([id, ib, g, d, s, b].map(|f| {
                let [g, d, b] = f.gradient;
                [f.value, g, d, b]
            }))
        }
        #[inline]
        fn point(&self, bias: Bias) -> Option<DevicePoint> {
            let (index, x, reverse) = self.locate(bias)?;
            let point = self.interpolate(index, x, reverse);
            point.finite().then_some(point)
        }

        #[inline]
        fn locate(&self, [g, d, b]: Bias) -> Option<([usize; 3], Bias, bool)> {
            let reverse = d < 0.;
            let offset = d.min(0.) + shift(d.abs(), &self.axes[1]).0;
            let x = [g - offset, d.abs(), b - offset];
            let mut index = [0; 3];
            for (i, a) in self.axes.iter().enumerate() {
                if !(a[0] <= x[i] && x[i] <= a[a.len() - 1]) {
                    return None;
                }
                index[i] = a[1..a.len() - 1].partition_point(|&v| v <= x[i]);
            }
            if !self.usable[self.cell(index)][usize::from(reverse)] {
                return None;
            }
            Some((index, x, reverse))
        }

        #[inline]
        fn interpolate(&self, index: [usize; 3], x: Bias, reverse: bool) -> DevicePoint {
            let [g, d, b] = std::array::from_fn(|i| {
                let j = index[i];
                Basis::new(self.axes[i][j], self.axes[i][j + 1], x[i])
            });
            let ng = self.axes[0].len();
            let plane = ng * self.axes[1].len();
            let start = index[0] + ng * index[1] + plane * index[2];
            let mut values = [[0.; 5]; 4];
            let mut dg = values;
            let mut dd = values;
            for k in 0..4 {
                let mut row = [[0.; 5]; 4];
                let mut gradient = row;
                for j in 0..4 {
                    let i = start + (k / 2) * plane + (j / 2) * ng;
                    let [a, z] = self.vertices[i..i + 2].first_chunk::<2>().unwrap();
                    let m = (k % 2) * B + (j % 2) * D;
                    row[j] = blend(g.value, a[m], a[m | G], z[m], z[m | G]);
                    gradient[j] = blend(g.derivative, a[m], a[m | G], z[m], z[m | G]);
                }
                values[k] = contract(d.value, row);
                dg[k] = contract(d.value, gradient);
                dd[k] = contract(d.derivative, row);
            }
            let value = contract(b.value, values);
            let gate = contract(b.value, dg);
            let drain = contract(b.value, dd);
            let bulk = contract(b.derivative, values);
            let sign = if reverse { -1. } else { 1. };
            let slope = shift(x[1], &self.axes[1]).1;
            let reference = if reverse { 1. - slope } else { slope };
            let field = |i: usize, factor: f64| Field {
                value: factor * value[i],
                gradient: [
                    factor * gate[i],
                    factor * (sign * drain[i] - reference * (gate[i] + bulk[i])),
                    factor * bulk[i],
                ],
            };
            let odd = field(0, sign);
            let ib = field(4, 1.);
            let id = Field {
                value: odd.value - 0.5 * ib.value,
                gradient: std::array::from_fn(|i| odd.gradient[i] - 0.5 * ib.gradient[i]),
            };
            let qg = field(1, 1.);
            let qd = field(if reverse { 3 } else { 2 }, 1.);
            let qs = field(if reverse { 2 } else { 3 }, 1.);
            let qb = Field {
                value: -(qg.value + qd.value + qs.value),
                gradient: std::array::from_fn(|j| {
                    -(qg.gradient[j] + qd.gradient[j] + qs.gradient[j])
                }),
            };
            DevicePoint {
                id,
                ib,
                q: [qg, qd, qs, qb],
            }
        }
    }
}

fn bits(point: Sample) -> [[u64; 4]; 6] {
    point.map(|f| f.map(f64::to_bits))
}

// 106c1645 rounded outwards on every row before reducing by max.
fn cost(table: &LocalStamp, exact: &LocalStamp, predicted: &LocalStamp, sleep: f64) -> f64 {
    let delta = |x: &[f64], y: &[f64]| {
        x.iter()
            .zip(y)
            .map(|(a, b)| (a - b).abs().next_up())
            .fold(0., f64::max)
    };
    let discrepancy = |s: &LocalStamp| {
        (delta(&s.f, &table.f) + (H.recip() * delta(&s.q, &table.q)).next_up()).next_up()
    };
    (sleep.max(discrepancy(predicted)) + discrepancy(exact)).next_up()
}

#[test]
fn zero_ulp_interpolation_boundaries_and_exact_residuals() {
    let probe =
        LocalStamp::surrogate_probe(axes(), vec![-2., -0.5, 0., 0.25, 1.], LIMITS, 96, |x| {
            Some(oracle(x))
        })
        .unwrap();
    let (axes, vertices, usable) = probe.grid();
    assert!(usable.iter().all(|side| *side == [true; 2]));
    let reference = baseline::Table {
        axes,
        vertices,
        usable,
    };
    let mut cases: Vec<_> = stream().into_iter().map(|x| (x, true)).collect();
    for &g in &axes[0] {
        for &d in &axes[1] {
            for &b in &axes[2] {
                cases.extend([([g, d, b], true), ([g - d, -d, b - d], true)]);
            }
        }
    }
    for i in 0..3 {
        for invalid in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY, f64::MAX] {
            let mut x = [0.25, 0.25, -0.25];
            x[i] = invalid;
            cases.push((x, false));
        }
    }
    for (g, ok) in [
        ((-0.5_f64).next_down(), false),
        ((-0.5_f64).next_up(), true),
        (1.75_f64.next_down(), true),
        (1.75_f64.next_up(), false),
    ] {
        cases.push(([g, 0., 0.], ok));
    }
    for sign in [-1., 1.] {
        for d in [
            0.,
            f64::from_bits(1),
            0.125_f64.next_down(),
            0.125_f64.next_up(),
            1_f64.next_down(),
            1_f64.next_up(),
        ] {
            let d = sign * d;
            cases.push(([0.5 + d.min(0.), d, -0.25 + d.min(0.)], d.abs() <= 1.));
        }
    }
    cases.extend([
        ([0., 0., (-0.75_f64).next_down()], false),
        ([0., 0., 0.5_f64.next_up()], false),
        ([f64::MAX, -f64::MAX, 0.], false),
    ]);

    let evaluate = |&(bias, valid): &(Bias, bool)| {
        let fit = probe.eval(bias);
        assert_eq!(fit.is_some(), valid, "{bias:?}");
        assert_eq!(fit.map(bits), reference.eval(bias).map(bits), "{bias:?}");
        let mut table = LocalStamp::default();
        let x = pins(bias);
        let radius = probe.stamp(x, &mut table);
        let Some(point) = fit else {
            assert!(radius.is_none());
            return Vec::new();
        };
        let mut exact = oracle(x);
        let mut predicted = table.clone();
        predicted.f[2] += 3e-8;
        predicted.q[4] -= 2e-18;
        let sleep = 4e-8;
        let check = |exact: &LocalStamp, predicted: &LocalStamp| {
            probe.certify(x, H, exact, predicted, sleep, TOL)
        };
        let accepted = check(&exact, &predicted).unwrap();
        assert_eq!(
            accepted.to_bits(),
            cost(&table, &exact, &predicted, sleep).to_bits()
        );
        exact.q[8] += TOL * H;
        assert!(check(&exact, &predicted).is_none());
        predicted.f[1] += TOL;
        assert!(check(&table, &predicted).is_none());
        let mut words = vec![radius.unwrap().to_bits(), accepted.to_bits()];
        words.extend(bits(point).into_iter().flatten());
        for v in [&table.f, &table.q, &table.jf, &table.jq] {
            words.extend(v.iter().map(|v| v.to_bits()));
        }
        words
    };
    let run = |workers: usize| {
        std::thread::scope(|scope| {
            let jobs: Vec<_> = cases
                .chunks(cases.len().div_ceil(workers))
                .map(|chunk| scope.spawn(move || chunk.iter().map(evaluate).collect::<Vec<_>>()))
                .collect();
            assert_eq!(jobs.len(), workers);
            jobs.into_iter()
                .flat_map(|job| job.join().unwrap())
                .collect::<Vec<_>>()
        })
    };
    let serial = run(1);
    // Recorded with the original 106c1645 fit and bridge. The direct
    // comparisons above and across workers run on every target.
    #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
    {
        let digest = serial
            .iter()
            .flatten()
            .fold(0xcbf29ce484222325_u64, |hash, word| {
                (hash ^ word).wrapping_mul(0x100000001b3)
            });
        assert_eq!(digest, 0x39da_e3b0_236a_0990);
    }
    for workers in [4, 8] {
        let parallel = run(workers);
        assert_eq!(serial.len(), parallel.len());
        for (i, (a, b)) in serial.iter().zip(parallel).enumerate() {
            assert_eq!(a, &b, "{workers} threads at case {i}");
        }
    }

    // Only the interval index is clamped. An outer face is usable for
    // prediction, but cannot certify a positive-radius sleep cube.
    let mut table = LocalStamp::default();
    let mut x = pins([1.75, 1., 0.5]);
    assert_eq!(probe.stamp(x, &mut table), Some(0.));
    x = pins([0.75, 0.25, -0.125]);
    assert!(probe.stamp(x, &mut table).unwrap() > 0.);
    x[7] = 1.;
    assert_eq!(probe.stamp(x, &mut table), Some(0.));
    x[7] = 1_f64.next_up();
    assert!(probe.stamp(x, &mut table).is_none());
    x[7] = -2.;
    assert_eq!(probe.stamp(x, &mut table), Some(0.));

    // The zero-current external drain row lets us place the rounded total
    // exactly on the inclusive budget and then one representable step above.
    let check = |s: &LocalStamp| probe.certify(x, H, s, &table, 0., TOL);
    let mut exact = table.clone();
    assert_eq!(table.f[0], 0.);
    let limit = (0.1 * TOL).next_down();
    exact.f[0] = limit.next_down().next_down().next_down();
    assert_eq!(check(&exact).unwrap().to_bits(), limit.to_bits());
    exact.f[0] = exact.f[0].next_up();
    assert!(check(&exact).is_none());
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for field in 0..4 {
            let mut broken = table.clone();
            [&mut broken.f, &mut broken.q, &mut broken.jf, &mut broken.jq][field][0] = bad;
            assert!(check(&broken).is_none());
            assert!(probe.certify(x, H, &table, &broken, 0., TOL).is_none());
        }
        assert!(probe.certify(x, bad, &table, &table, 0., TOL).is_none());
        assert!(probe.certify(x, H, &table, &table, bad, TOL).is_none());
        assert!(probe.certify(x, H, &table, &table, 0., bad).is_none());
    }
    let mut bad = table.clone();
    bad.jq.pop();
    assert!(check(&bad).is_none());
    bad = table.clone();
    bad.dq_dt = vec![0.; 9];
    assert!(check(&bad).is_none());

    // Screen only the high forward drain cell. At a shared knot the cell
    // to the right owns the query, even when its neighbor passed screening.
    let hole = LocalStamp::surrogate_probe(axes.clone(), vec![-2., 1.], LIMITS, 96, |x| {
        let mut stamp = oracle(x);
        if x[4] == 0.6875 {
            stamp.jf[0] = f64::NAN;
        }
        Some(stamp)
    })
    .unwrap();
    assert!(hole.eval([0.5, 0.375_f64.next_down(), 0.]).is_some());
    assert!(hole.eval([0.5, 0.375, 0.]).is_none());
    assert!(hole.eval([0.5, 0.375_f64.next_up(), 0.]).is_none());
    assert!(hole.eval([0.125, -0.375, -0.375]).is_some());
    let y = pins([0.5, 0.375, 0.]);
    assert!(hole.certify(y, H, &table, &table, 0., TOL).is_none());
}

#[test]
#[ignore = "paired release microbenchmark, run under both host locks"]
fn paired_surrogate_release() {
    let probe =
        LocalStamp::surrogate_probe(axes(), vec![-2., -0.5, 0., 0.25, 1.], LIMITS, 96, |x| {
            Some(oracle(x))
        })
        .unwrap();
    let (axes, vertices, usable) = probe.grid();
    let reference = baseline::Table {
        axes,
        vertices,
        usable,
    };
    let inputs = stream();
    for &bias in &inputs {
        assert_eq!(
            bits(reference.eval(bias).unwrap()),
            bits(probe.eval(bias).unwrap())
        );
    }

    const PASSES: usize = 512;
    const PAIRS: usize = 11;
    fn time(inputs: &[Bias], evaluate: impl Fn(Bias) -> Option<Sample>) -> f64 {
        let start = Instant::now();
        for _ in 0..PASSES {
            for &bias in inputs {
                black_box(evaluate(black_box(bias)).unwrap());
            }
        }
        start.elapsed().as_secs_f64() * 1e9 / (PASSES * inputs.len()) as f64
    }

    let before = || time(&inputs, |x| reference.eval(x));
    let after = || time(&inputs, |x| probe.eval(x));
    // Warm both kernels, then alternate the order to reduce clock bias.
    black_box((before(), after()));
    let mut baseline = [0.; PAIRS];
    let mut optimized = [0.; PAIRS];
    let mut ratios = [0.; PAIRS];
    for i in 0..PAIRS {
        if i % 2 == 0 {
            baseline[i] = before();
            optimized[i] = after();
        } else {
            optimized[i] = after();
            baseline[i] = before();
        }
        ratios[i] = baseline[i] / optimized[i];
    }
    let median = |mut runs: [f64; PAIRS]| {
        runs.sort_by(f64::total_cmp);
        runs[PAIRS / 2]
    };
    println!("Hermite lookup, currents, charges and Jacobians, {PAIRS} pairs of {} evaluations, medians 106c1645 {:.3} ns/eval, optimized {:.3} ns/eval, paired {:.3}×",
        PASSES*inputs.len(),median(baseline),median(optimized),median(ratios));
}
