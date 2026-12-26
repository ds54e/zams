//! Same-process comparison with the scalar kernels in 405dff43. Run the
//! release test executable under the two benchmark locks with
//! `v0490_waveform_tral_turbo:: --ignored --nocapture --test-threads=1`.
//! No second checkout or PDK needed.
#![forbid(unsafe_code)]

use std::{f64::consts::TAU, hint::black_box, sync::Arc, thread, time::Instant};
use zams_osdi::{InstanceEvalOutput, ScatterMap};
use zams_solve::{
    tral::{Anchor, Gauge},
    AnalyticWaveform, Complex64, PulseWaveform, Result, Source,
};

const MX_RADIUS: f64 = 2.5e-4;
const TOL: [f64; 3] = [1e-4, 1e-12, 1e-8];

fn close(value: f64, expected: f64) {
    assert!((value - expected).abs() < 1e-11, "{value} vs {expected}");
}

fn table(n: usize) -> Source {
    let mut points = Vec::new();
    for i in 0..n {
        let t = i as f64 / n as f64;
        points.push((t, (39. * t).sin()));
        if i % 53 == 0 {
            points.push((t, -0.));
        }
    }
    Source::Pwl(points)
}

fn edge_cases() -> Result<()> {
    for points in [
        vec![],
        vec![(1., 0.), (0., 1.)],
        vec![(-1., 1.)],
        vec![(0., 1.), (1., f64::NAN)],
        vec![(f64::INFINITY, 0.)],
        vec![(f64::NAN, 1.)],
    ] {
        assert!(Source::Pwl(points).resample_into(&[0.], &mut [0.]).is_err());
    }
    let one = Source::Pwl(vec![(0.25, -0.)]);
    one.resample_into(&[], &mut [])?;
    let mut values = [1.; 3];
    one.resample_into(&[f64::MAX, 0.25, -1.], &mut values)?;
    assert_eq!(values.map(f64::to_bits), [(-0_f64).to_bits(); 3]);
    assert!(one.resample_into(&[0.], &mut []).is_err());
    let jump = Source::Pwl(vec![(1., -1.), (2., 1.), (2., 4.), (2., -0.), (3., -0.)]);
    let times = [-1., 1.5, 2., 2., 5., 1.25, 2.5, 1., 2_f64.next_down()];
    let mut values = [0.; 9];
    jump.resample_into(&times, &mut values)?;
    for (t, v) in times.into_iter().zip(values) {
        assert_eq!(v.to_bits(), jump.value(t).to_bits(), "t={t}");
    }
    close(values[1], 0.);
    assert_eq!(values[2].to_bits(), (-0.0_f64).to_bits());
    let mut bins = [Complex64::default(); 4];
    jump.prepare_fft_input(1., 1., &[0.5, 1.], &mut bins[..2])?;
    assert_eq!(bins[0].re, -0.5);
    assert_eq!(bins[1].re.to_bits(), (-0.0_f64).to_bits());
    assert!(one.prepare_fft_input(0., 1., &[1.; 2], &mut bins).is_err());
    for count in [0, 1, 3] {
        assert!(one
            .prepare_fft_input(0., 1., &[1.; 4][..count], &mut bins[..count])
            .is_err());
    }
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(jump.resample_into(&[bad], &mut [0.]).is_err());
        assert!(Source::Dc(bad).resample_into(&[0.], &mut [0.]).is_err());
        assert!(one.prepare_fft_input(0., 1., &[bad; 4], &mut bins).is_err());
        assert!(AnalyticWaveform::parse("sin", &[0., bad], 1., 2.).is_err());
        let mut pulse = PulseWaveform::from_spice(&[0., 1.], 0.1, 1.)?;
        pulse.hi = bad;
        assert!(Source::Pulse(pulse)
            .resample_into(&[0.], &mut [0.])
            .is_err());
    }
    for (start, step) in [(0., 0.), (1., -1.), (1e20, 1.), (0., f64::MAX)] {
        assert!(jump
            .prepare_fft_input(start, step, &[1.; 4], &mut bins)
            .is_err());
    }
    let overflow = Source::Pwl(vec![(0., -f64::MAX), (1., f64::MAX)]);
    assert!(overflow.resample_into(&[0.5], &mut [0.]).is_err());
    Ok(())
}

fn waveform_bits(workers: usize) -> Result<Vec<u64>> {
    let step = 1. / 4096.;
    let times: Vec<_> = (0..4096).map(|i| i as f64 * step).collect();
    let weights: Vec<_> = times.iter().map(|t| 0.5 - 0.5 * (TAU * t).cos()).collect();
    let mut sources = vec![table(997)];
    for (name, args, expected) in [
        ("SIN", &[2., 3., 1., 0.125, 0., 45.][..], 5.),
        (
            "sin",
            &[2., 3., 1., 0.125, 2., 45.],
            2. + 3. * (-0.25_f64).exp(),
        ),
        (
            "exp",
            &[1., 3., 0.05, 0.1, 0.2, 0.05],
            1. + 2. * ((-1_f64).exp() - (-2_f64).exp()),
        ),
        ("am", &[2., 3., 0.5, 1., 4., 0.125, 45., 30.], 0.25),
        (
            "sffm",
            &[2., 3., 4., 0.7, 1., 0.125, 45., 30.],
            2. + 3. * (TAU / 2. + TAU / 12. + 0.7).sin(),
        ),
    ] {
        let source = Source::Analytic(AnalyticWaveform::parse(name, args, step, 1.)?);
        close(source.value(0.25), expected);
        sources.push(source);
    }
    let mut bits = Vec::new();
    for source in &sources {
        let mut values = vec![0.; times.len()];
        let mut bins = vec![Complex64::default(); times.len()];
        thread::scope(|s| {
            let n = times.len() / workers;
            for (((ts, w), vs), zs) in times
                .chunks(n)
                .zip(weights.chunks(n))
                .zip(values.chunks_mut(n))
                .zip(bins.chunks_mut(n))
            {
                s.spawn(move || {
                    source.resample_into(ts, vs).unwrap();
                    source.prepare_fft_input(ts[0], step, w, zs).unwrap();
                });
            }
        });
        for (i, (&v, z)) in values.iter().zip(bins).enumerate() {
            let scalar = source.value(times[i]);
            assert_eq!(v.to_bits(), scalar.to_bits(), "sample {i}");
            assert_eq!(z.re.to_bits(), (scalar * weights[i]).to_bits());
            assert_eq!(z.im.to_bits(), 0);
            bits.extend([v.to_bits(), z.re.to_bits()]);
        }
    }
    Ok(bits)
}

// Differential conductances and charges with a shared common mode, skipped
// zero terms and a separate flow row. Perturbing one term breaks the gauge.
struct Device {
    local: Vec<f64>,
    f: Vec<f64>,
    q: Vec<f64>,
    jr: Vec<f64>,
    jq: Vec<f64>,
    scatter: ScatterMap,
    slots: Vec<(usize, usize)>,
    charges: Vec<(usize, usize)>,
    names: Vec<String>,
    rows: Vec<usize>,
    flow: Vec<bool>,
}

impl Device {
    fn new(n: usize, grounded: bool) -> Self {
        let rows: Vec<_> = (0..n).collect();
        let mut names: Vec<_> = rows.iter().map(usize::to_string).collect();
        names[1] = "SOURCE".into();
        let mut flow = vec![false; n];
        flow[n - 1] = true;
        let mut scatter = ScatterMap::default();
        let (mut jr, mut jq, mut charges) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..n {
            let g = (i + 1) as f64 * 1.13e-4;
            let c = (i + 1) as f64 * 2.1e-14;
            for (col, r, q) in [
                (i % (n - 1), g, c),
                (n - 1, -0., 0.),
                ((i + 1) % (n - 1), -g, -c),
            ] {
                let k = jr.len();
                if i % 3 != 1 {
                    charges.push((k, charges.len()));
                }
                scatter.jacobian.push((i as u32, col as u32));
                jr.push(r);
                jq.push(q);
            }
        }
        if grounded {
            jr[0] *= 2.;
        }
        Self {
            local: rows.iter().map(|&i| 0.3 + i as f64 * 0.025).collect(),
            f: rows.iter().map(|&i| i as f64 * 1.1e-6).collect(),
            q: rows.iter().map(|&i| -(i as f64) * 1.7e-15).collect(),
            slots: (0..jr.len()).map(|k| (k, k / 2)).collect(),
            jr,
            jq,
            scatter,
            charges,
            names,
            rows,
            flow,
        }
    }

    fn output(&self) -> InstanceEvalOutput<'_> {
        InstanceEvalOutput {
            scatter: &self.scatter,
            f: &self.f,
            q: &self.q,
            jr: &self.jr,
            jq: &self.jq,
            lim_rhs_resist: &[],
            lim_rhs_react: &[],
            limited: false,
            bound_step: Some(1e-6),
        }
    }
}

// Apply the same operations to the frozen and live kernels. Keep the output
// order independent of the worker partition, including the decision to wake.
fn tral_trace(d: &Device, release: bool, repetitions: usize, record: bool) -> Vec<u64> {
    let n = d.rows.len();
    let mut bits = Vec::new();
    let mut delta = vec![0.; n];
    let mut values = Vec::with_capacity(n);
    let mut x = d.local.clone();
    let mut output = d.output();
    let mut changed = d.jr.clone();
    changed[1] = f64::from_bits(1);
    macro_rules! run {
        ($anchor:ty, $gauge:ty) => {{
            let gauge = <$gauge>::new(&d.rows[..n - 1], &d.names).unwrap();
            for iteration in 0..repetitions {
                let a = <$anchor>::capture(
                    black_box(&d.local),
                    Some(&gauge),
                    &d.slots,
                    &d.charges,
                    black_box(&output),
                    1,
                    0.,
                );
                let matches = a.matches_stamp(&d.slots, black_box(&output));
                assert!(matches);
                if record {
                    output.jr = &changed;
                    assert!(!a.matches_stamp(&d.slots, &output));
                    output.jr = &d.jr;
                }
                for j in 0..12 {
                    let k = [0., 1e5, -2e8, 1e12][(iteration + j) % 4];
                    let ceiling = if j % 3 == 0 { MX_RADIUS } else { 1e-3 };
                    let radius = a.calibrated_radius(black_box(ceiling), TOL, black_box(k));
                    let shift = if j % 4 == 1 { 0.75 } else { 0. };
                    for (i, v) in x.iter_mut().enumerate() {
                        *v = d.local[i] + if d.flow[i] { 0. } else { shift };
                    }
                    x[0] += [0., 0.25, -0.5, 2.][j / 3] * radius;
                    let inside =
                        a.in_region(black_box(&x), &d.rows, &d.flow, &mut delta, true, radius);
                    if record {
                        bits.extend([radius.to_bits(), u64::from(inside)]);
                    }
                    if inside {
                        a.affine(&delta, &mut values);
                        black_box(&values);
                        if record {
                            bits.extend(
                                delta
                                    .iter()
                                    .chain(values.iter().flatten())
                                    .map(|v| v.to_bits()),
                            );
                        }
                    }
                }
            }
        }};
    }
    if release {
        run!(reference::Anchor, reference::Gauge);
    } else {
        run!(Anchor, Gauge);
    }
    bits
}

fn tral_bits(devices: &[Device], workers: usize) -> Vec<u64> {
    thread::scope(|s| {
        let handles: Vec<_> = devices
            .chunks(devices.len() / workers)
            .map(|part| {
                s.spawn(move || {
                    part.iter()
                        .flat_map(|d| tral_trace(d, false, 4, true))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().unwrap())
            .collect()
    })
}

#[test]
fn waveform_tral_same_machine_parity() -> Result<()> {
    edge_cases()?;
    // Exercise both sides of the stack scratch limit and an invalid gauge.
    let devices: Vec<_> = [3, 4, 5, 8, 9, 16, 17, 33]
        .into_iter()
        .flat_map(|n| [Device::new(n, false), Device::new(n, true)])
        .collect();
    let reference: Vec<_> = devices
        .iter()
        .flat_map(|d| tral_trace(d, true, 4, true))
        .collect();
    let one = waveform_bits(1)?;
    for workers in [1, 4, 8] {
        assert_eq!(reference, tral_bits(&devices, workers));
        if workers > 1 {
            assert_eq!(one, waveform_bits(workers)?);
        }
    }

    let d = Device::new(4, false);
    assert!(Gauge::new(&[1, 4], &d.names).is_none());
    let gauge = Gauge::new(&[0, 1, 2], &d.names);
    let a = Anchor::capture(
        &d.local,
        gauge.as_ref(),
        &d.slots,
        &d.charges,
        &d.output(),
        1,
        0.,
    );
    let mut x = d.local.clone();
    let mut truncated = d.output();
    truncated.q = &d.q[..3];
    assert!(!a.matches_stamp(&d.slots, &truncated));
    truncated = d.output();
    truncated.f = &d.f[..3];
    assert!(!a.matches_stamp(&d.slots, &truncated));
    let mut delta = [0.; 4];
    x[0] += 1. / 4096.;
    assert!(a.in_region(&x, &d.rows, &d.flow, &mut delta, true, 1. / 4096.));
    let mut values = Vec::new();
    a.affine(&delta, &mut values);
    close(values[0][0], d.f[0] + d.jr[0] / 4096.);
    assert_eq!(values[0][1].to_bits(), (d.q[0] + d.jq[0] / 4096.).to_bits());
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        x[0] = bad;
        assert!(!a.in_region(&x, &d.rows, &d.flow, &mut [], false, 1.));
    }
    Ok(())
}

fn paired(name: &str, mut work: impl FnMut(bool)) {
    let mut sample = |release| {
        let start = Instant::now();
        work(release);
        start.elapsed().as_nanos()
    };
    let mut pairs = Vec::new();
    for i in 0..10 {
        let (a, b) = if i % 2 == 0 {
            (sample(true), sample(false))
        } else {
            let b = sample(false);
            (sample(true), b)
        };
        if i > 0 {
            pairs.push((a as f64 / b as f64, a, b));
        }
    }
    pairs.sort_by(|x, y| x.0.total_cmp(&y.0));
    let (speedup, a, b) = pairs[4];
    println!(
        "{name} median of 9 pairs: {:.6} ms -> {:.6} ms ({speedup:.3}x)",
        a as f64 / 1e6,
        b as f64 / 1e6
    );
}

#[test]
#[ignore = "paired release benchmark, run under both locks on CPUs 0-3"]
fn paired_release_benchmark() -> Result<()> {
    let source = table(16384);
    let times: Vec<_> = (0..65536).map(|i| i as f64 / 65536.).collect();
    let mut values = vec![0.; times.len()];
    let scalar: Vec<_> = times.iter().map(|&t| source.value(t).to_bits()).collect();
    source.resample_into(&times, &mut values)?;
    assert!(values.iter().map(|v| v.to_bits()).eq(scalar));
    paired("waveform PWL", |release| {
        for _ in 0..32 {
            if release {
                for (v, &t) in values.iter_mut().zip(black_box(&times)) {
                    *v = source.value(t);
                }
            } else {
                source
                    .resample_into(black_box(&times), &mut values)
                    .unwrap();
            }
            black_box(&values);
        }
    });

    let weights: Vec<_> = times.iter().map(|t| 0.5 - 0.5 * (TAU * t).cos()).collect();
    let mut bins = vec![Complex64::default(); times.len()];
    let step = 1. / times.len() as f64;
    source.prepare_fft_input(0., step, &weights, &mut bins)?;
    for (i, z) in bins.iter().enumerate() {
        assert_eq!(z.re.to_bits(), (values[i] * weights[i]).to_bits());
        assert_eq!(z.im.to_bits(), 0);
    }
    paired("waveform PWL + Hann FFT input", |release| {
        for _ in 0..32 {
            if release {
                for (i, (z, &w)) in bins.iter_mut().zip(black_box(&weights)).enumerate() {
                    *z = Complex64::new(source.value(i as f64 * step) * w, 0.);
                }
            } else {
                source
                    .prepare_fft_input(0., step, black_box(&weights), &mut bins)
                    .unwrap();
            }
            black_box(&bins);
        }
    });

    let d = Device::new(9, false);
    assert_eq!(
        tral_trace(&d, true, 4, true),
        tral_trace(&d, false, 4, true)
    );
    paired("TRAL capture + 12 trials", |release| {
        black_box(tral_trace(&d, release, 60_000, false));
    });
    Ok(())
}

// Frozen 405dff43 kernels, including the original reduction order and heap
// scratch. Keeping this local also lets CI compare every output without git.
// The checkpoint metadata is retained for the same object layout.
#[allow(dead_code)]
mod reference {
    use super::{Arc, MX_RADIUS};
    #[derive(Debug)]
    pub(crate) struct Gauge {
        potential: Vec<bool>,
        reference: usize,
    }

    impl Gauge {
        pub(crate) fn new(slots: &[usize], names: &[String]) -> Option<Arc<Self>> {
            let &first = slots.first()?;
            let reference = slots
                .iter()
                .copied()
                .find(|&i| {
                    ["s", "source", "bulk", "b"]
                        .iter()
                        .any(|name| names[i].eq_ignore_ascii_case(name))
                })
                .unwrap_or(first);
            Some(Arc::new(Self {
                potential: (0..names.len()).map(|i| slots.contains(&i)).collect(),
                reference,
            }))
        }

        fn is_null_direction(&self, terms: &[Term]) -> bool {
            let mut sums = vec![[0.; 4]; self.potential.len()];
            for t in terms.iter().filter(|t| self.potential[t.col]) {
                let row = &mut sums[t.row];
                row[0] += t.jr;
                row[1] += t.jr.abs();
                row[2] += t.jq;
                row[3] += t.jq.abs();
            }
            sums.iter().all(|&[r, r_norm, q, q_norm]| {
                r.abs() <= 128. * f64::EPSILON * r_norm && q.abs() <= 128. * f64::EPSILON * q_norm
            })
        }
    }

    #[derive(Debug)]
    pub(crate) struct Anchor {
        pub(crate) step: u64,
        pub(crate) gmin: f64,
        pub(crate) bound: Option<f64>,
        gauge: Option<Arc<Gauge>>,
        pub(crate) rows: Vec<[f64; 3]>, // local voltage, resistive and reactive residual
        pub(crate) terms: Vec<Term>,
        intercept: Vec<[f64; 2]>,
    }

    #[derive(Debug)]
    pub(crate) struct Term {
        row: usize,
        col: usize,
        pub(crate) jr: f64,
        pub(crate) jq: f64,
        pub(crate) static_slot: usize,
        pub(crate) charge_slot: Option<usize>,
    }

    impl Anchor {
        pub(crate) fn matches_stamp(
            &self,
            static_slots: &[(usize, usize)],
            out: &zams_osdi::InstanceEvalOutput<'_>,
        ) -> bool {
            !out.limited
                && self.bound == out.bound_step
                && self
                    .rows
                    .iter()
                    .zip(out.f)
                    .zip(out.q)
                    .all(|((row, &f), &q)| {
                        row[1].to_bits() == f.to_bits() && row[2].to_bits() == q.to_bits()
                    })
                && self
                    .terms
                    .iter()
                    .map(|t| (t.static_slot, t.jr.to_bits(), t.jq.to_bits()))
                    .eq(static_slots.iter().filter_map(|&(k, slot)| {
                        let (g, c) = (out.jr[k], out.jq[k]);
                        (g != 0. || c != 0.).then_some((slot, g.to_bits(), c.to_bits()))
                    }))
        }

        pub(crate) fn calibrated_radius(&self, ceiling: f64, tolerances: [f64; 3], k: f64) -> f64 {
            let [reltol, abstol, vntol] = tolerances;
            let mut scale = 0.0_f64;
            let mut magnitude = [0.0_f64; 2];
            let mut offset = [0.0_f64; 2];
            let mut stage_ratio = 1.0_f64;
            for (i, (&[mut v, f, q], intercept)) in
                self.rows.iter().zip(&self.intercept).enumerate()
            {
                if let Some(g) = self.gauge.as_ref().filter(|g| g.potential[i]) {
                    v -= self.rows[g.reference][0];
                }
                scale = scale.max(v.abs());
                if ceiling == MX_RADIUS {
                    let defect = (intercept[0] + k * intercept[1]).abs();
                    let budget = abstol + reltol * f.abs();
                    if defect > budget {
                        stage_ratio = stage_ratio.min(budget / defect);
                    }
                }
                for (j, value) in [f, q].into_iter().enumerate() {
                    magnitude[j] = magnitude[j].max(value.abs());
                    offset[j] = offset[j].max(intercept[j].abs());
                }
            }
            if scale <= ceiling {
                return ceiling;
            }
            let mut radius = ceiling;
            for (value, intercept) in magnitude.into_iter().zip(offset) {
                if intercept > reltol * value {
                    let estimate = scale * (reltol * value / intercept).sqrt();
                    radius = radius.min(estimate.max(vntol));
                }
            }
            radius = radius.max(0.5 * ceiling);
            if stage_ratio < 1. {
                radius = radius.min((scale * stage_ratio.sqrt()).max(vntol));
            }
            let dynamic = k.abs() * offset[1];
            let budget = abstol + reltol * magnitude[0];
            if dynamic > budget {
                let estimate = scale * (budget / dynamic).sqrt();
                radius = radius.min(estimate.max(vntol));
            }
            radius
        }

        pub(crate) fn in_region(
            &self,
            x: &[f64],
            rows: &[usize],
            is_flow: &[bool],
            delta: &mut [f64],
            store_delta: bool,
            radius: f64,
        ) -> bool {
            let common = self
                .gauge
                .as_ref()
                .map_or(0., |g| x[rows[g.reference]] - self.rows[g.reference][0]);
            let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
            for (i, &row) in rows.iter().enumerate() {
                let mut dv = x[row] - self.rows[i][0];
                if self.gauge.as_ref().is_some_and(|g| g.potential[i]) {
                    dv -= common;
                }
                if !dv.is_finite() || dv.abs() > radius {
                    return false;
                }
                if !is_flow[i] {
                    lo = lo.min(dv);
                    hi = hi.max(dv);
                }
                if store_delta {
                    delta[i] = dv;
                }
            }
            hi - lo <= radius
        }

        pub(crate) fn affine(&self, delta: &[f64], values: &mut Vec<[f64; 2]>) {
            values.clear();
            values.extend(self.rows.iter().map(|&[_, f, q]| [f, q]));
            if delta.iter().any(|&dv| dv != 0.) {
                for term in &self.terms {
                    let dv = delta[term.col];
                    let row = &mut values[term.row];
                    row[0] += term.jr * dv;
                    row[1] += term.jq * dv;
                }
            }
        }

        pub(crate) fn capture(
            local: &[f64],
            gauge: Option<&Arc<Gauge>>,
            static_slots: &[(usize, usize)],
            charge_slots: &[(usize, usize)],
            out: &zams_osdi::InstanceEvalOutput<'_>,
            step: u64,
            gmin: f64,
        ) -> Self {
            let rows = local
                .iter()
                .zip(out.f)
                .zip(out.q)
                .map(|((&v, &f), &q)| [v, f, q])
                .collect();
            let mut charges = charge_slots.iter().peekable();
            let mut terms = Vec::with_capacity(static_slots.len());
            let mut intercept: Vec<_> = out.f.iter().zip(out.q).map(|(&f, &q)| [-f, -q]).collect();
            for &(k, static_slot) in static_slots {
                let charge_slot = charges.next_if(|&&(j, _)| j == k).map(|&(_, slot)| slot);
                let (row, col) = out.scatter.jacobian[k];
                if out.jr[k] != 0. || out.jq[k] != 0. {
                    let offset = &mut intercept[row as usize];
                    offset[0] += out.jr[k] * local[col as usize];
                    if charge_slot.is_some() {
                        offset[1] += out.jq[k] * local[col as usize];
                    }
                    terms.push(Term {
                        row: row as usize,
                        col: col as usize,
                        jr: out.jr[k],
                        jq: out.jq[k],
                        static_slot,
                        charge_slot,
                    });
                }
            }
            Self {
                step,
                gmin,
                bound: out.bound_step,
                gauge: gauge.filter(|g| g.is_null_direction(&terms)).cloned(),
                rows,
                terms,
                intercept,
            }
        }
    }
}
