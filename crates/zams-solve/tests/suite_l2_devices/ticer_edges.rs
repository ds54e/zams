#![forbid(unsafe_code)]

use zams_solve::linear::{self, Backend, Matrix, SparseFactor};
use zams_solve::passive::RcStamp;
use zams_solve::ticer::{reduce, Branch, Edge, Reduction};

fn edge(i: u32, j: u32, g: f64, c: f64) -> Edge {
    (i, j, Branch { g, c })
}

fn reduce_both(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: u32,
    fmax: f64,
    rtol: f64,
) -> [Reduction; 2] {
    let [a, b] = [1, 20]
        .map(|threads| reduce(nodes, input, ports, Some(ground), fmax, rtol, threads).unwrap());
    assert_eq!(
        (a.eliminated, a.block_eliminated, a.original, a.reduced),
        (b.eliminated, b.block_eliminated, b.original, b.reduced)
    );
    let bits = |&(i, j, b): &Edge| (i, j, b.g.to_bits(), b.c.to_bits());
    assert_eq!(a.edges.len(), b.edges.len());
    for (left, right) in a.edges.iter().zip(&b.edges) {
        assert_eq!(bits(left), bits(right));
        let branch = left.2;
        assert!(branch.g.is_finite() && branch.g >= 0.);
        assert!(branch.c.is_finite() && branch.c >= 0.);
    }
    let delta = |(f, d, r): (f64, f64, f64)| [f, d, r].map(f64::to_bits);
    assert_eq!(a.delta_y.map(delta), b.delta_y.map(delta));
    for ((hz, abs, rel), factor) in a.delta_y.into_iter().zip([0.001, 0.01, 0.1, 1.]) {
        assert_eq!(hz, fmax * factor);
        assert!(abs.is_finite() && abs >= 0.);
        assert!(rel.is_finite() && rel >= 0.);
    }
    [a, b]
}

fn assert_same_stamp(a: &Matrix, b: &Matrix) {
    assert_eq!(a.dim(), b.dim());
    for i in 0..a.dim() {
        let bits = |&(j, v): &(usize, f64)| (j, v.to_bits());
        assert!(
            a.row(i).iter().map(bits).eq(b.row(i).iter().map(bits)),
            "1T vs 20T stamp mismatch at row {i}"
        );
    }
}

fn stamp_with_unused_clamped(nodes: usize, edges: &[Edge], fixed: &[u32]) -> RcStamp {
    let mut clamped = vec![true; nodes];
    for &(i, j, _) in edges {
        clamped[i as usize] = false;
        clamped[j as usize] = false;
    }
    for &i in fixed {
        clamped[i as usize] = true;
    }
    let clamps: Vec<_> = (0..nodes as u32).filter(|&i| clamped[i as usize]).collect();
    RcStamp::new(nodes, edges, &clamps).unwrap()
}

fn assert_same_voltages(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (i, (&x, &y)) in a.iter().zip(b).enumerate() {
        assert!(x.is_finite(), "node {i}: {x} V");
        assert_eq!(x.to_bits(), y.to_bits(), "node {i}: 1T {x} V vs 20T {y} V");
    }
}

#[test]
fn exact_mode_preserves_a_one_ulp_mismatch_in_time_constants() {
    let next = f64::from_bits(1f64.to_bits() + 1);
    for workers in [1, 20] {
        let input = [edge(2, 1, 1., 1.), edge(0, 2, 1., next)];
        let r = reduce(3, &input, &[1], Some(0), 1., 0., workers).unwrap();
        assert_eq!(r.eliminated, 0);
        assert_eq!(r.edges, input);
        assert_eq!(r.original, r.reduced);
        assert_eq!(r.delta_y, [0.001, 0.01, 0.1, 1.].map(|hz| (hz, 0., 0.)));
    }
}

#[test]
fn parallel_spokes_merge_across_blocks_in_exact_mode() {
    let mut input = Vec::new();
    // Each series pair contributes g/2 with common C/G = 1.
    // Reversed parallel edges split the first arm into G and C.
    // The first block contributes 1 and each later block adds half an ULP.
    // In block order each tie rounds back to 1. Batching small terms changes it.
    for block in 0..20 {
        let k = 1024 * block + 2;
        let g = if block == 0 { 2. } else { f64::EPSILON };
        input.extend([edge(1, k, g, 0.), edge(k, 1, 0., g), edge(k, 0, g, g)]);
    }
    let run = |workers| reduce(20 * 1024, &input, &[1], Some(0), 1., 0., workers).unwrap();
    let serial = run(1);
    let parallel = run(20);
    for r in [&serial, &parallel] {
        assert_eq!(r.block_eliminated, 20);
        assert_eq!(r.eliminated, 20);
        assert_eq!(r.edges, [edge(0, 1, 1., 1.)]);
        assert_eq!(r.original.pivots, 20);
        assert_eq!(r.reduced.pivots, 0);
    }
    assert_eq!(serial.original, parallel.original);
    assert_eq!(serial.reduced, parallel.reduced);
    let bits = |(hz, abs, rel): (f64, f64, f64)| (hz.to_bits(), abs.to_bits(), rel.to_bits());
    assert_eq!(serial.delta_y.map(bits), parallel.delta_y.map(bits));
}

#[test]
fn reversed_parallel_branches_reject_accumulation_overflow() {
    for b in [Branch { g: f64::MAX, c: 0. }, Branch { g: 0., c: f64::MAX }] {
        let err = reduce(2, &[(0, 1, b), (1, 0, b)], &[1], Some(0), 1., 0., 1).unwrap_err();
        assert!(
            err.to_string().contains("parallel RC value overflow"),
            "{err}"
        );
    }
}

// Two resistive sheets, with different horizontal and vertical metal,
// distributed wire capacitance and decoupling between supply and return.
fn power_grid(width: u32, height: u32, taps: &[u32]) -> Vec<Edge> {
    let sheet = width * height;
    let mut edges = Vec::new();
    for rail in [0, sheet] {
        for cell in 0..sheet {
            let i = rail + cell;
            let g = 20. + f64::from(i % 7);
            if cell % width != 0 {
                edges.push(edge(i, i - 1, g, g * 1e-11));
            }
            if cell >= width {
                edges.push(edge(i - width, i, 0.75 * g, g * 1e-11));
            }
        }
    }
    for &tap in taps {
        edges.push(edge(tap, sheet + tap, 0., 2e-9));
    }
    edges
}

#[test]
fn loaded_vdd_vss_mesh_matches_unreduced_dc_and_ticer_bounds() {
    use zams_solve::{voltage, CircuitBuilder, Source, GROUND};

    const WIDTH: u32 = 16;
    const HEIGHT: u32 = 320;
    const SHEET: u32 = WIDTH * HEIGHT;
    const N: usize = 2 * SHEET as usize;
    let taps = [WIDTH * 73 + 7, WIDTH * 197, SHEET - 1];
    let input = power_grid(WIDTH, HEIGHT, &taps);
    let mut ports = vec![0];
    let mut rhs = vec![0.; N];
    rhs[0] = 1.;
    // Independent full MNA reference, with no eliminated or shorted nodes.
    let mut builder = CircuitBuilder::new();
    let nodes: Vec<_> = (0..2 * SHEET)
        .map(|i| {
            if i == SHEET {
                GROUND
            } else {
                builder.node(&format!("p{i}"))
            }
        })
        .collect();
    builder.voltage(nodes[0], GROUND, Source::Dc(1.));
    for &(i, j, b) in &input {
        let (p, n) = (nodes[i as usize], nodes[j as usize]);
        if b.g > 0. {
            builder.resistor(p, n, b.g.recip());
        }
        builder.capacitor(p, n, b.c);
    }
    for (&tap, amps) in taps.iter().zip([0.018, 0.031, 0.025]) {
        let (p, n) = (tap as usize, (tap + SHEET) as usize);
        ports.extend([tap, tap + SHEET]);
        rhs[p] = -amps;
        rhs[n] = amps;
        builder.current(nodes[p], nodes[n], Source::Dc(amps));
    }
    let full = builder.build().unwrap().dc(0., &Backend::Sparse).unwrap();
    let reference = |i: usize| voltage(&full, nodes[i]);
    let [a, b] = reduce_both(N, &input, &ports, SHEET, 1e7, 1e-6);
    assert!(a.block_eliminated > N / 4);
    for ((hz, abs, rel), expected) in a.delta_y.into_iter().zip([1e4, 1e5, 1e6, 1e7]) {
        assert_eq!(hz, expected);
        assert!(abs.is_finite() && (0.0..=1e-6).contains(&rel));
    }
    assert!(a.delta_y[3].2 > 1e-12);
    let mut active = vec![false; N];
    for &(i, j, _) in &a.edges {
        active[i as usize] = true;
        active[j as usize] = true;
    }
    let mut clamps = vec![0, SHEET];
    clamps.extend((0..2 * SHEET).filter(|&i| !active[i as usize]));
    let [mut serial, mut parallel] = [&a, &b].map(|r| RcStamp::new(N, &r.edges, &clamps).unwrap());
    let left = serial.stamp(0., 1).unwrap();
    let right = parallel.stamp(0., 20).unwrap();
    assert_same_stamp(left, right);
    let solve = |matrix, num_workers| {
        let backend = Backend::Schur {
            border: ports.iter().map(|&p| p as usize).collect(),
            num_workers,
        };
        linear::solve(matrix, &rhs, &backend).unwrap().0
    };
    let x = solve(left, 1);
    let y = solve(right, 20);
    assert_same_voltages(&x, &y);
    let (sparse, _) = linear::solve(right, &rhs, &Backend::Sparse).unwrap();
    for (i, &live) in active.iter().enumerate() {
        if live {
            assert!((x[i] - reference(i)).abs() <= 1e-3, "node {i}");
            assert!((sparse[i] - reference(i)).abs() <= 1e-3, "node {i}");
        }
    }
    // Scan the entire reference sheet. Clamped holes in the reduced mesh
    // are unused IDs, so only intact rail pairs can report a physical drop.
    let mut full_peak = 0.0_f64;
    let mut reduced_peak = 0.0_f64;
    for p in 0..SHEET as usize {
        let n = p + SHEET as usize;
        let drop = 1. - (reference(p) - reference(n));
        assert!(drop.is_finite());
        full_peak = full_peak.max(drop);
        if active[p] && active[n] {
            let reduced = 1. - (x[p] - x[n]);
            assert!((drop - reduced).abs() <= 1e-3, "cell {p}");
            reduced_peak = reduced_peak.max(reduced);
        }
    }
    assert!(full_peak > 0.01);
    assert!(
        (full_peak - reduced_peak).abs() <= 1e-3,
        "peak IR drop: full {full_peak} V, reduced {reduced_peak} V"
    );
    for tap in taps {
        let (p, n) = (tap as usize, (tap + SHEET) as usize);
        assert!(active[p] && active[n]);
        assert!(reference(p) < 0.999 && reference(n) > 0.001);
        let drop = 1. - (reference(p) - reference(n));
        assert!((drop - (1. - (sparse[p] - sparse[n]))).abs() <= 1e-3);
    }
}

#[test]
fn hundred_thousand_node_rc_mesh_stamps_match_at_one_and_twenty_workers() {
    let input = power_grid(250, 200, &[101, 49999]);
    let mut rc = RcStamp::new(100_000, &input, &[0, 50_000]).unwrap();
    for alpha in [0., 1e10] {
        let a = rc.stamp(alpha, 1).unwrap();
        let expected: Vec<_> = (0..a.dim())
            .flat_map(|i| a.row(i).iter().map(|&(j, v)| (j, v.to_bits())))
            .collect();
        let b = rc.stamp(alpha, 20).unwrap();
        assert_eq!(b.nnz(), expected.len());
        assert!((0..b.dim())
            .flat_map(|i| b.row(i).iter().map(|&(j, v)| (j, v.to_bits())))
            .eq(expected));
        assert_eq!(b.row(0), &[(0, 1.)]);
        // Horizontal metal, vertical metal and inter-rail decoupling.
        assert!((b.get(101, 100) + 23. * (1. + alpha * 1e-11)).abs() < 1e-13);
        assert!((b.get(101, 351) + 21. * (0.75 + alpha * 1e-11)).abs() < 1e-13);
        assert_eq!(b.get(101, 50_101), -alpha * 2e-9);
    }
}

// Backward Euler from zero initial voltage. Assemble C v(previous) / dt
// directly from the branches, including both ends of each mutual capacitor.
// The stimulus sets clamp voltages and adds current injections at live taps.
fn pulse_response(
    nodes: usize,
    networks: [&[Edge]; 2],
    fixed: &[u32],
    dt: f64,
    steps: usize,
    drive: impl Fn(usize, &mut [f64]),
) -> Vec<Vec<f64>> {
    let [mut left, mut right] =
        networks.map(|edges| stamp_with_unused_clamped(nodes, edges, fixed));
    let a = left.stamp(dt.recip(), 1).unwrap();
    let b = right.stamp(dt.recip(), 20).unwrap();
    assert_same_stamp(a, b);
    let run = |edges: &[Edge], stage: &Matrix| {
        let mut lu = SparseFactor::analyze(stage).unwrap();
        lu.factor(stage).unwrap();
        let mut work = vec![0.; nodes];
        let mut trace = Vec::with_capacity(steps);
        let mut previous = vec![0.; nodes];
        for step in 0..steps {
            let mut rhs = vec![0.; nodes];
            for &(i, j, b) in edges {
                let (p, n) = (i as usize, j as usize);
                let history = b.c / dt * (previous[p] - previous[n]);
                rhs[p] += history;
                rhs[n] -= history;
            }
            for &i in fixed {
                rhs[i as usize] = 0.;
            }
            drive(step, &mut rhs);
            lu.solve(&mut rhs, &mut work);
            previous.copy_from_slice(&rhs);
            trace.push(rhs);
        }
        trace
    };
    let serial = run(networks[0], a);
    let parallel = run(networks[1], b);
    for (a, b) in serial.iter().zip(&parallel) {
        assert_same_voltages(a, b);
    }
    serial
}

#[test]
fn coupled_rc_bus_far_end_crosstalk_matches_modes_and_unreduced_pulse() {
    // Two identical lines. Each section has two half-resistors, a shunt
    // capacitance on each wire and a capacitor between the two wires.
    const SECTIONS: u32 = 1024;
    const END: u32 = 4 * SECTIONS + 1;
    const N: usize = END as usize + 2;
    const R: f64 = 0.5;
    const C: f64 = 1e-15;
    const MUTUAL: f64 = 1e-15;
    const DT: f64 = 125e-12;
    let mut input = Vec::new();
    for k in 1..=SECTIONS {
        let tap = 4 * k + 1;
        for i in [tap, tap + 1] {
            input.push(edge(i - 4, i - 2, 2. / R, 0.));
            input.push(edge(i - 2, i, 2. / R, 0.));
            input.push(edge(i, 0, 0., C));
        }
        input.push(edge(tap, tap + 1, 0., MUTUAL));
    }
    let [a, b] = reduce_both(N, &input, &[1, 2, END, END + 1], 0, 1e9, 0.);
    assert_eq!(a.eliminated, 2 * SECTIONS as usize);
    assert!(a.delta_y.iter().all(|&(_, _, rel)| rel <= 1e-9));
    let pulse = |networks| {
        pulse_response(N, networks, &[0, 1, 2], DT, 64, |step, rhs| {
            rhs[1] = if step < 32 { 1. } else { 0. };
        })
    };
    let full = pulse([&input, &input]);
    let reduced = pulse([&a.edges, &b.edges]);
    let (aggressor, victim) = (END as usize, END as usize + 1);

    // First step from rest: sum and difference modes are open-ended
    // ladders with C and C + 2 Cm. The ladder recurrence has roots
    // exp(±gamma) and its open end satisfies v[N+1] = v[N].
    let transfer = |cap: f64| {
        let gamma = (1. + R * cap / (2. * DT)).acosh();
        (0.5 * gamma).cosh() / ((f64::from(SECTIONS) + 0.5) * gamma).cosh()
    };
    let common = transfer(C);
    let differential = transfer(C + 2. * MUTUAL);
    assert!((full[0][aggressor] - 0.5 * (common + differential)).abs() < 1e-9);
    assert!((full[0][victim] - 0.5 * (common - differential)).abs() < 1e-9);

    let mut high = 0.0_f64;
    let mut low = 0.0_f64;
    for (step, (x, y)) in full.iter().zip(&reduced).enumerate() {
        for i in [aggressor, victim] {
            assert!((x[i] - y[i]).abs() < 1e-8, "step {step}, node {i}");
        }
        if step < 32 {
            high = high.max(y[victim]);
        } else {
            low = low.min(y[victim]);
        }
    }
    assert!(high > 0.1 && low < -0.1, "victim swing {low}..{high} V");
}

#[test]
fn pulsed_vdd_vss_grid_peak_ir_drop_with_distributed_decoupling() {
    const WIDTH: u32 = 12;
    const HEIGHT: u32 = 128;
    const SHEET: u32 = WIDTH * HEIGHT;
    const N: usize = 2 * SHEET as usize;
    let taps = [WIDTH * 32 + 1, WIDTH * 65 + 10, WIDTH * 100, SHEET - 1];
    let input = power_grid(WIDTH, HEIGHT, &taps);
    let mut ports = vec![0];
    for tap in taps {
        ports.extend([tap, tap + SHEET]);
    }
    let [a, b] = reduce_both(N, &input, &ports, SHEET, 1e8, 1e-5);
    assert!(a.block_eliminated > N / 4);
    assert!(a.delta_y.iter().all(|&(_, _, rel)| rel <= 1e-5));

    // Voltages are deviations from the unloaded rails. Stagger the loads
    // so the peak must be found across both location and time.
    let pulse = |networks| {
        pulse_response(N, networks, &[0, SHEET], 1e-9, 48, |step, rhs| {
            for (k, &tap) in taps.iter().enumerate() {
                if (4 * k..4 * k + 16).contains(&step) {
                    rhs[tap as usize] -= 0.025;
                    rhs[(tap + SHEET) as usize] += 0.025;
                }
            }
        })
    };
    let full = pulse([&input, &input]);
    let reduced = pulse([&a.edges, &b.edges]);
    let mut full_peak = 0.0_f64;
    let mut reduced_peak = 0.0_f64;
    for (step, (x, y)) in full.iter().zip(&reduced).enumerate() {
        for tap in taps {
            let drop = |v: &[f64]| v[(tap + SHEET) as usize] - v[tap as usize];
            full_peak = full_peak.max(drop(x));
            reduced_peak = reduced_peak.max(drop(y));
            assert!((drop(x) - drop(y)).abs() <= 1e-3, "step {step}, tap {tap}");
        }
    }
    assert!(full_peak > 0.01);
    assert!(
        (full_peak - reduced_peak).abs() <= 1e-3,
        "peak IR drop: full {full_peak} V, reduced {reduced_peak} V"
    );
}

#[test]
fn disconnected_islands_preserve_independent_port_responses() {
    // Grounded path, floating two-port, unused ID 6 and a portless loop.
    let input = [
        edge(0, 3, 2., 0.),
        edge(3, 1, 2., 0.),
        edge(2, 4, 4., 4e-12),
        edge(4, 5, 4., 4e-12),
        edge(7, 8, 1., 0.),
        edge(8, 9, 1., 0.),
        edge(9, 7, 1., 0.),
    ];
    let [a, b] = reduce_both(10, &input, &[1, 2, 5], 0, 1e8, 0.);
    assert_eq!(a.edges, [edge(0, 1, 1., 0.), edge(2, 5, 2., 2e-12)]);
    // Give the floating pair its own reference. Changing that potential
    // must shift both voltages equally and leave the grounded path alone.
    for bias in [0., 0.75] {
        let mut rhs = [0.; 10];
        rhs[1] = 0.25;
        rhs[2] = bias;
        rhs[5] = -0.125;
        let solve = |edges: &[Edge], threads| {
            let mut rc = stamp_with_unused_clamped(10, edges, &[0, 2, 7]);
            let matrix = rc.stamp(1e12, threads).unwrap();
            linear::solve(matrix, &rhs, &Backend::Sparse).unwrap().0
        };
        let full = solve(&input, 1);
        let x = solve(&a.edges, 1);
        let y = solve(&b.edges, 20);
        assert_same_voltages(&x, &y);
        for v in [&full, &x] {
            assert!((v[1] - 0.25).abs() < 1e-14);
            assert!((v[2] - bias).abs() < 1e-14);
            assert!((v[5] - (bias - 0.125 / 4.)).abs() < 1e-14);
        }
    }
}

#[test]
fn zero_cap_resistor_paths_are_scale_independent_across_twenty_blocks() {
    // Each block contributes one ohm in parallel between shared ports.
    const BLOCK: u32 = 1024;
    const PORT: u32 = 20 * BLOCK;
    const GROUND: u32 = PORT + 1;
    const N: usize = GROUND as usize + 1;
    let mut input = Vec::new();
    for start in (0..PORT).step_by(BLOCK as usize) {
        let mut prev = PORT;
        for next in (start..start + BLOCK).chain([GROUND]) {
            input.push(edge(prev, next, f64::from(BLOCK + 1), 0.));
            prev = next;
        }
    }
    let [a, b] = reduce_both(N, &input, &[PORT], GROUND, 1e12, 0.);
    assert_eq!(a.block_eliminated, PORT as usize);
    assert_eq!(a.edges.len(), 1);
    let (p, n, branch) = a.edges[0];
    assert_eq!((p, n), (PORT, GROUND));
    assert!((branch.g - 20.).abs() < 1e-11);
    assert_eq!(branch.c, 0.);
    let [first, ..] = a.delta_y;
    for (hz, abs, rel) in a.delta_y {
        assert!(hz.is_finite() && rel <= 1e-9);
        assert_eq!(
            (abs.to_bits(), rel.to_bits()),
            (first.1.to_bits(), first.2.to_bits())
        );
    }

    for (left, right) in [(&input, &input), (&a.edges, &b.edges)] {
        let [mut serial, mut parallel] =
            [left, right].map(|edges| stamp_with_unused_clamped(N, edges, &[GROUND]));
        let dc = serial.stamp(0., 1).unwrap();
        for alpha in [0., 1e12, f64::MAX] {
            assert_same_stamp(dc, parallel.stamp(alpha, 20).unwrap());
        }
    }
}

#[test]
fn stiff_1e9_rc_ratio_retains_slow_pivot_and_matches_loaded_dividers() {
    // Two identical arms per divider feed a purely resistive load. Their
    // time constants are 1 ps and 1 ms. Only the fast midpoint qualifies.
    let input = [
        edge(1, 4, 2., 2e-12),
        edge(4, 2, 2., 2e-12),
        edge(2, 0, 1., 0.),
        edge(1, 5, 2e-3, 2e-6),
        edge(5, 3, 2e-3, 2e-6),
        edge(3, 0, 1e-3, 0.),
    ];
    let [a, b] = reduce_both(6, &input, &[1, 2, 3], 0, 1e9, 1e-9);
    assert_eq!(a.eliminated, 1);
    assert!(a.edges.iter().all(|&(i, j, _)| i != 4 && j != 4));
    assert!(a.edges.iter().any(|&(i, j, _)| i == 5 || j == 5));
    assert!(a.delta_y.iter().all(|&(_, _, rel)| rel <= 1e-9));
    let mut full = RcStamp::new(6, &input, &[0, 1]).unwrap();
    let [mut serial, mut parallel] =
        [&a, &b].map(|r| RcStamp::new(6, &r.edges, &[0, 1, 4]).unwrap());
    let solve = |matrix: &Matrix| {
        linear::solve(matrix, &[0., 1., 0., 0., 0., 0.], &Backend::Sparse)
            .unwrap()
            .0
    };
    for alpha in [0., 1e3, 1e7, 1e12, 0.] {
        let reference = solve(full.stamp(alpha, 1).unwrap());
        let left = serial.stamp(alpha, 1).unwrap();
        let right = parallel.stamp(alpha, 20).unwrap();
        assert_same_stamp(left, right);
        let x = solve(left);
        assert_same_voltages(&x, &solve(right));
        for (i, tau) in [(2, 1e-12), (3, 1e-3)] {
            let expected = (1. + alpha * tau) / (2. + alpha * tau);
            for v in [&reference, &x] {
                assert!((v[i] - expected).abs() < 1e-12, "node {i}, alpha {alpha}");
            }
        }
    }
}

#[test]
fn negative_zero_survives_parallel_merge_export_and_dc_restamp() {
    let input = [
        edge(1, 0, 1., -0.),
        edge(0, 1, 2., -0.),
        edge(3, 2, -0., 0.25),
        edge(2, 3, -0., 0.25),
        edge(3, 4, 0., 0.5),
        edge(0, 5, 2., 0.),
        edge(5, 6, 2., 0.),
    ];
    let [a, b] = reduce_both(7, &input, &[1, 2, 3, 4, 6], 0, 1., 0.);
    assert_eq!(a.eliminated, 1);
    let negative = (-0.0_f64).to_bits();
    let positive = 0.0_f64.to_bits();
    for (r, threads) in [(&a, 1), (&b, 20)] {
        assert_eq!(r.edges.len(), 4);
        assert_eq!(r.edges[0], edge(0, 1, 3., -0.));
        assert_eq!(r.edges[0].2.c.to_bits(), negative);
        assert_eq!(r.edges[2], edge(2, 3, -0., 0.5));
        assert_eq!(r.edges[2].2.g.to_bits(), negative);
        let mut rc = RcStamp::new(7, &r.edges, &[0, 5]).unwrap();
        for alpha in [0., -0.] {
            let stage = rc.stamp(8., threads).unwrap();
            assert_eq!(stage.get(2, 3), -4.);
            assert_eq!(stage.get(3, 4), -4.);
            let dc = rc.stamp(alpha, threads).unwrap();
            assert_eq!(dc.get(2, 2).to_bits(), negative);
            assert_eq!(dc.get(2, 3).to_bits(), positive);
            assert_eq!(dc.get(3, 4).to_bits(), negative);
            assert_eq!(dc.get(4, 3).to_bits(), negative);
        }
    }
}
