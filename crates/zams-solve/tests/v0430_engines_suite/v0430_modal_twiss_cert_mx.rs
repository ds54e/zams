//! Run the release test executable under the shared two-lock gate.
//! `flock -x /tmp/zams-gate.lock flock -x /tmp/zams-host.lock
//! taskset -c 0-3 "$test" v0430_modal_twiss_cert_mx:: --ignored --nocapture --test-threads=1`
use std::fmt::Write;
use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend, parse_netlist, AcDispatchKind, Circuit, Complex64 as Z, Node, NoisePoint,
    ReducedPreset, Result, GROUND,
};

const MX: Option<ReducedPreset> = Some(ReducedPreset::Mx {
    reference_max_step: 1e-10,
});
const GM: &str = "G1 out 0 in 0 0.0009765625";
const BSIM: &str = ".model n nmos level=54 vth0=.5 k1=.53 k2=-.0186
M1 out in 0 0 n w=1.1u l=160n";

// Two moving load contacts on a four-layer RC mesh. A transconductance
// makes the full MNA unsymmetric even though the mesh is reciprocal.
fn mesh(side: usize, stage: &str, extra: &str) -> String {
    let mut deck = format!(
        "Vdd supply 0 1.8
Rs supply rail 64
Vload rail dd 0
Vin in 0 0.68 ac 2 37
Rload out dd 1024
Cload out 0 30f
{stage}
{extra}\n"
    );
    let plane = side * side;
    for i in 0..4 * plane {
        let (x, y, z) = (i % side, i / side % side, i / plane);
        writeln!(deck, "Cg{i} a{i} 0 {}e-18", 210 + 17 * (i % 7)).unwrap();
        for (coord, stride) in [(x, 1), (y, side), (z, plane)] {
            if coord > 0 {
                let j = i - stride;
                let r = if stride == plane { 256 } else { 512 };
                writeln!(deck, "R{i}_{j} a{i} a{j} {r}\nC{i}_{j} a{i} a{j} 0.12f").unwrap();
            }
        }
        if x % 8 == 3 && y % 8 == 3 && (z == 0 || z == 3) {
            let pin = if z == 0 { "dd" } else { "out" };
            writeln!(deck, "Rt{i} {pin} a{i} 512\nCt{i} {pin} a{i} 0.25f").unwrap();
        }
    }
    deck
}

fn ac(c: &Circuit, grid: &[f64], workers: usize, out: Node) -> Result<Vec<Z>> {
    c.map_ac_frequencies_ref(grid, Some("vin"), workers, &Backend::Auto, |p| p.x[out.0])
}

fn noise(c: &Circuit, grid: &[f64], workers: usize, out: Node) -> Result<Vec<NoisePoint>> {
    c.noise_sweep_with_workers(grid, (out, GROUND), "vin", workers, &Backend::Auto)
}

fn ac_bits(points: &[Z]) -> Vec<[u64; 2]> {
    points
        .iter()
        .map(|z| [z.re.to_bits(), z.im.to_bits()])
        .collect()
}

fn noise_bits(points: &[NoisePoint]) -> Vec<[u64; 3]> {
    points
        .iter()
        .map(|p| {
            [
                p.frequency_hz.to_bits(),
                p.input_psd.to_bits(),
                p.output_psd.to_bits(),
            ]
        })
        .collect()
}

fn grid(n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| 10_f64.powf(1. + 8. * i as f64 / (n - 1) as f64))
        .collect()
}

fn compare(ac_ref: &[Z], a: &[Z], noise_ref: &[NoisePoint], n: &[NoisePoint]) {
    assert_eq!(a.len(), ac_ref.len());
    assert_eq!(n.len(), noise_ref.len());
    for (&x, &y) in ac_ref.iter().zip(a) {
        assert!((x - y).abs() <= 1e-8 * x.abs(), "{x:?} vs {y:?}");
    }
    for (x, y) in noise_ref.iter().zip(n) {
        assert_eq!(x.frequency_hz.to_bits(), y.frequency_hz.to_bits());
        for (u, v) in [(x.output_psd, y.output_psd), (x.input_psd, y.input_psd)] {
            assert!(u > 0. && (v / u - 1.).abs() <= 1e-8, "{x:?} vs {y:?}");
        }
    }
}

fn certified_mesh(stage: &str) -> Result<()> {
    let mut c = parse_netlist(&mesh(8, stage, ""))?;
    let out = c.node("out").unwrap();
    let mut grid = grid(43);
    grid.extend([100., 1e9, 100.]);
    let direct = ac(&c, &grid, 1, out)?;
    let total = if stage == BSIM {
        // The built-in level 54 evaluator supplies G and C, but requires the
        // Berkeley adapter for actual device PSDs. Check its adjoint below.
        assert!(noise(&c, &grid, 1, out)
            .unwrap_err()
            .to_string()
            .contains("bsim4_ecl"));
        Vec::new()
    } else {
        c.ranked_noise_sweep(&grid, (out, GROUND), "vin", 0, 1, &Backend::Auto)?
            .into_iter()
            .map(|p| p.point)
            .collect()
    };
    let mut golden = None;
    for workers in [1, 4, 8] {
        // Compare local binary64 results, independent of platform libm.
        for preset in [None, Some(ReducedPreset::Ax)] {
            c.set_reduced_preset(preset);
            let a =
                c.map_ac_with_report(&grid, Some("vin"), workers, &Backend::Auto, |p| p.x[out.0])?;
            assert_eq!((a.interior_rows, a.modes, a.fallback_count), (0, 0, 0));
            assert_eq!(ac_bits(&a.points), ac_bits(&direct));
            if stage != BSIM {
                let n = c.noise_sweep_with_report(
                    &grid,
                    (out, GROUND),
                    "vin",
                    workers,
                    &Backend::Auto,
                )?;
                assert_eq!((n.interior_rows, n.modes, n.fallback_count), (0, 0, 0));
                assert_eq!(noise_bits(&n.points), noise_bits(&total));
            }
        }
        c.set_reduced_preset(MX);
        let a = c.map_ac_with_report(&grid, Some("vin"), workers, &Backend::Auto, |p| {
            (p.frequency_hz.to_bits(), ac_bits(&p.x))
        })?;
        assert_eq!((a.interior_rows, a.fallback_count), (256, 0));
        assert!((1..256).contains(&a.modes));
        assert!(a.worst_primal_residual > 0. && a.worst_primal_residual <= 1e-9);
        let selected =
            c.modal_ac_sweep(&grid, (out, GROUND), Some("vin"), workers, &Backend::Auto)?;
        assert_eq!((selected.interior_rows, selected.fallback_count), (256, 0));
        assert_eq!(
            selected.worst_primal_residual.to_bits(),
            a.worst_primal_residual.to_bits()
        );
        let adjoint = selected.worst_adjoint_residual;
        assert!(adjoint > 0. && adjoint <= 1e-9);
        let output = ac(&c, &grid, workers, out)?;
        assert_eq!(ac_bits(&output), ac_bits(&selected.points));
        assert_eq!(a.points.len(), grid.len());
        for ((bits, x), (&hz, z)) in a.points.iter().zip(grid.iter().zip(ac_bits(&output))) {
            assert_eq!(*bits, hz.to_bits());
            assert_eq!(x[out.0], z);
        }
        let psd = if stage != BSIM {
            let n =
                c.noise_sweep_with_report(&grid, (out, GROUND), "vin", workers, &Backend::Auto)?;
            assert_eq!(
                (n.interior_rows, n.modes, n.fallback_count),
                (256, a.modes, 0)
            );
            assert_eq!(n.worst_adjoint_residual.to_bits(), adjoint.to_bits());
            assert_eq!(
                n.worst_primal_residual.to_bits(),
                a.worst_primal_residual.to_bits()
            );
            assert_eq!(
                noise_bits(&n.points),
                noise_bits(&noise(&c, &grid, workers, out)?)
            );
            n.points
        } else {
            assert!(noise(&c, &grid, workers, out)
                .unwrap_err()
                .to_string()
                .contains("bsim4_ecl"));
            Vec::new()
        };
        compare(&direct, &output, &total, &psd);
        let sample = (
            a.points,
            noise_bits(&psd),
            a.worst_primal_residual.to_bits(),
            adjoint.to_bits(),
        );
        if let Some(first) = &golden {
            assert_eq!(first, &sample, "{workers}T");
        } else {
            golden = Some(sample);
        }
    }
    Ok(())
}

fn non_affine() -> Result<()> {
    let hz = [1e6, 50e6, 125e6, 1e6];
    for line in [
        "T1 out 0 far 0 z0=50 td=1n",
        "O1 out 0 far 0 w\n.model w ltra(len=1 r=10 l=250n g=2m c=100p rs=10u gd=1e-14)",
    ] {
        let mut c = parse_netlist(&mesh(8, GM, &format!("{line}\nRl far 0 1024")))?;
        let out = c.node("out").unwrap();
        let direct = ac(&c, &hz, 1, out)?;
        let total = noise(&c, &hz, 1, out)?;
        c.set_reduced_preset(MX);
        let a = c.map_ac_with_report(&hz, Some("vin"), 4, &Backend::Auto, |p| p.x[out.0])?;
        let n = c.noise_sweep_with_report(&hz, (out, GROUND), "vin", 4, &Backend::Auto)?;
        assert_eq!((a.interior_rows, a.modes, a.fallback_count), (0, 0, 0));
        assert_eq!((n.interior_rows, n.modes, n.fallback_count), (0, 0, 0));
        assert_eq!(ac_bits(&a.points), ac_bits(&direct));
        assert_eq!(noise_bits(&n.points), noise_bits(&total));
    }
    Ok(())
}

fn local_retry() -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    // The weakly coupled ladder has a tiny last-row current. At 100 MHz
    // its lifted KCL error is large relative to that current. Drive it
    // only in the primal solve, with no return path to the output.
    let mut ladder = String::from("R0 t0 0 1k\nC0 t0 0 1f\n");
    for i in 1..=6 {
        let j = i - 1;
        writeln!(
            ladder,
            "Rs{i} t{j} t{i} 100k\nCs{i} t{j} t{i} 1f\nR{i} t{i} 0 1k"
        )
        .unwrap();
    }
    let mut c = parse_netlist(&mesh(8, GM, &format!("Gtap t0 0 in 0 1m\n{ladder}")))?;
    let out = c.node("out").unwrap();
    let grid = [10., 1., 1e8, 100., 1.];
    let direct = ac(&c, &grid, 1, out)?;
    c.set_reduced_preset(MX);
    let mut previous = None;
    for workers in [1, 4, 8] {
        let calls = AtomicUsize::new(0);
        let a = c.map_ac_with_report(&grid, Some("vin"), workers, &Backend::Auto, |p| {
            calls.fetch_add(1, Ordering::Relaxed);
            p.x[out.0]
        })?;
        assert_eq!(calls.into_inner(), grid.len());
        assert_eq!((a.interior_rows, a.fallback_count), (262, 1));
        assert!(a.worst_primal_residual > 0. && a.worst_primal_residual <= 1e-9);
        let bits = ac_bits(&a.points);
        assert_eq!(bits[2], ac_bits(&direct)[2]);
        assert_eq!(bits[1], bits[4]);
        compare(&direct, &a.points, &[], &[]);
        if let Some(first) = previous.replace(bits.clone()) {
            assert_eq!(bits, first);
        }
    }

    // Now only the output adjoint drives the ladder. Selected AC checks
    // the same transpose residual as noise, without the PSD checks.
    let mut c = parse_netlist(&mesh(8, GM, &format!("Gtap out 0 t0 0 1m\n{ladder}")))?;
    let out = c.node("out").unwrap();
    let direct = noise(&c, &grid, 1, out)?;
    c.set_reduced_preset(MX);
    let mut previous = None;
    for workers in [1, 4, 8] {
        let a =
            c.map_ac_with_report(&grid, Some("vin"), workers, &Backend::Auto, |p| p.x[out.0])?;
        assert_eq!((a.interior_rows, a.fallback_count), (262, 0));
        let selected =
            c.modal_ac_sweep(&grid, (out, GROUND), Some("vin"), workers, &Backend::Auto)?;
        assert_eq!((selected.interior_rows, selected.fallback_count), (262, 1));
        let n = c.noise_sweep_with_report(&grid, (out, GROUND), "vin", workers, &Backend::Auto)?;
        assert_eq!((n.interior_rows, n.fallback_count), (262, 1));
        assert!(n.worst_adjoint_residual > 0. && n.worst_adjoint_residual <= 1e-9);
        let bits = noise_bits(&n.points);
        assert_eq!(bits[2], noise_bits(&direct)[2]);
        compare(&[], &[], &direct, &n.points);
        if let Some(first) = previous.replace(bits.clone()) {
            assert_eq!(bits, first);
        }
    }
    Ok(())
}

// On this reciprocal one-port, the unit-current AC solution is also
// the output adjoint. Restamp every branch independently from the deck
// parameters and compare Twiss noise with the driving-point impedance.
fn reciprocal_star() -> Result<()> {
    use zams_solve::{CircuitBuilder, Source};
    let mut b = CircuitBuilder::new();
    let port = b.node("out");
    let one = Z::new(1., 0.);
    b.named_current("drive", GROUND, port, Source::Dc(0.), one)?;
    b.resistor(port, GROUND, 1024.);
    let mut leaves = Vec::new();
    for i in 0..96 {
        let leaf = b.private_node();
        let cap = (1 + i % 4) as f64 * 1e-15;
        b.resistor(port, leaf, 1024.);
        b.capacitor(leaf, GROUND, cap);
        leaves.push((leaf, cap));
    }
    let mut c = b.build()?;
    c.set_reduced_preset(MX);
    let grid = [10., 1e5, 1e7, 1e8];
    let a = c.map_ac_with_report(&grid, None, 4, &Backend::Auto, |p| std::mem::take(&mut p.x))?;
    let n = c.noise_sweep_with_report(&grid, (port, GROUND), "drive", 4, &Backend::Auto)?;
    assert_eq!((a.interior_rows, n.interior_rows), (96, 96));
    assert_eq!((a.fallback_count, n.fallback_count), (0, 0));
    let g = 1. / 1024.;
    for ((x, psd), hz) in a.points.iter().zip(n.points).zip(grid) {
        let v = x[port.0];
        let mut current = v * g;
        let mut denom = 1. + 97. * g * v.abs();
        let mut worst = 0_f64;
        for &(leaf, cap) in &leaves {
            let y = Z::new(g, std::f64::consts::TAU * hz * cap);
            current += (v - x[leaf.0]) * g;
            denom += g * x[leaf.0].abs();
            let defect = y * x[leaf.0] - v * g;
            worst = worst.max(defect.abs() / (y.abs() * x[leaf.0].abs() + g * v.abs()));
        }
        let residual = worst.max((current - one).abs() / denom);
        assert!(residual <= 1e-9, "{hz} Hz, residual {residual:e}");
        let expected = 4. * 1.380649e-23 * 300.15 * v.re;
        assert!((psd.output_psd / expected - 1.).abs() < 1e-8);
    }
    Ok(())
}

#[test]
fn preset_dispatch_and_full_residuals() -> Result<()> {
    for stage in [GM, "Rin in out 1024", BSIM] {
        certified_mesh(stage)?;
    }
    reciprocal_star()?;
    non_affine()?;
    local_retry()
}

struct Run {
    ac: Vec<Z>,
    noise: Vec<NoisePoint>,
    times: [Duration; 3],
}

fn timed(c: &Circuit, out: Node, grid: &[f64], mx: bool) -> Result<Run> {
    let start = Instant::now();
    let a = c.map_ac_with_report(grid, Some("vin"), 4, &Backend::Auto, |p| p.x[out.0])?;
    let split = Instant::now();
    let n = c.noise_sweep_with_report(grid, (out, GROUND), "vin", 4, &Backend::Auto)?;
    let end = Instant::now();
    let times = [split - start, end - split, end - start];
    assert_eq!((a.fallback_count, n.fallback_count), (0, 0));
    if mx {
        assert_eq!((a.interior_rows, n.interior_rows), (4096, 4096));
        assert!(a.worst_primal_residual > 0. && a.worst_primal_residual <= 1e-9);
        assert!(n.worst_adjoint_residual > 0. && n.worst_adjoint_residual <= 1e-9);
        assert_eq!(
            n.worst_primal_residual.to_bits(),
            a.worst_primal_residual.to_bits()
        );
        eprintln!(
            "{} modes, LU retries AC={} noise={}, worst primal={:.6e} adjoint={:.6e}",
            a.modes,
            a.fallback_count,
            n.fallback_count,
            a.worst_primal_residual,
            n.worst_adjoint_residual
        );
    } else {
        assert_eq!((a.interior_rows, n.interior_rows), (0, 0));
    }
    Ok(Run {
        ac: a.points,
        noise: n.points,
        times,
    })
}

#[test]
#[ignore = "paired release benchmark under the two locks on CPUs 0-3"]
fn paired_release_ac_and_twiss() -> Result<()> {
    // Identical grids, bias, projections and worker count. Each timed call
    // includes DC, stamping, all setup, certification and any direct retries.
    let cx = parse_netlist(&mesh(32, GM, ""))?;
    assert_eq!(cx.ac_dispatch_kind(&Backend::Auto)?, AcDispatchKind::Lu);
    let out = cx.node("out").unwrap();
    let mut mx = cx.clone();
    mx.set_reduced_preset(MX);
    let grid = grid(161);
    let mut ratios = [[0.; 5]; 3];
    for pair in 0..=5 {
        let direct = || timed(&cx, out, &grid, false);
        let reduced = || timed(&mx, out, &grid, true);
        let (d, m) = if pair % 2 == 0 {
            (direct()?, reduced()?)
        } else {
            let m = reduced()?;
            (direct()?, m)
        };
        compare(&d.ac, &m.ac, &d.noise, &m.noise);
        // Warm both paths before starting the five pairs.
        if pair == 0 {
            continue;
        }
        for (i, label) in ["AC", "noise", "combined"].iter().enumerate() {
            let lu = d.times[i].as_secs_f64();
            let certified = m.times[i].as_secs_f64();
            ratios[i][pair - 1] = lu / certified;
            eprintln!(
                "{pair} {label} LU={lu:.9}s mx={certified:.9}s speedup={:.6}×",
                lu / certified
            );
        }
    }
    let [a, n, both] = ratios.map(|mut samples| {
        samples.sort_by(f64::total_cmp);
        samples[2]
    });
    eprintln!("4T, 4096 interior rows, {} frequencies, median of 5 paired speedups: AC={a:.6}× noise={n:.6}× combined={both:.6}×",grid.len());
    Ok(())
}
