//! Capacitive and RC extraction with shared control lines and local plate coupling.
use zams_solve::{
    linear::Backend,
    profiling::{Stage, StageTimings},
    CircuitBuilder, Config, Method, Mos1, MosType, Result, Simulator, Source, GROUND,
};

const BITS: usize = 11;
const N: usize = 1 << BITS;
const H: f64 = 1. / (1u64 << 36) as f64;

#[test]
fn fast_solve_checkpoint_policy() -> Result<()> {
    use zams_solve::SparseLuMode;
    // The retired process-wide fast-solve override no longer selects a
    // policy. Exchange images between two explicit sparse LU policies.
    let full = std::env::var_os(CHECKPOINT_PARENT).is_some();
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    b.current(GROUND, input, Source::Pwl(vec![(0., 0.), (4. * H, 1e-4)]));
    b.diode(input, GROUND, 1e-14, 0.026);
    let mut prev = input;
    for _ in 0..128 {
        let node = b.private_node();
        b.resistor(prev, node, 100.);
        b.capacitor(node, GROUND, 3e-15);
        prev = node;
    }
    let config = Config {
        backend: Backend::Sparse,
        sparse_lu_mode: if full {
            SparseLuMode::FullFactorPerStage
        } else {
            SparseLuMode::CrossStageRefactor
        },
        adaptive: false,
        initial_step: H,
        max_step: H,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    sim.advance(H)?;
    let cp = sim.checkpoint(&[])?;
    let expected = if full {
        0x8150_b588_419d_cde1
    } else {
        0xb917_0b49_1c5c_4f3f
    };
    assert_eq!(cp.static_params_hash(), expected);

    let mut image = Vec::new();
    sim.save_analog(&mut image)?;
    let mut worker = sim.worker_clone(&cp)?;
    assert_eq!(
        worker.checkpoint(&[])?.static_params_hash(),
        cp.static_params_hash()
    );
    sim.advance(2. * H)?;
    worker.advance(2. * H)?;
    assert_eq!(sim.trajectory_hash, worker.trajectory_hash);
    assert!(sim
        .x
        .iter()
        .map(|v| v.to_bits())
        .eq(worker.x.iter().map(|v| v.to_bits())));

    let other = exchange_checkpoint(&image);
    let err = sim.restart_analog(&other[..]).unwrap_err();
    assert!(
        err.to_string()
            .contains("circuit or configuration mismatch"),
        "{err}"
    );
    assert_eq!(sim.time.to_bits(), (2. * H).to_bits());
    sim.restart_analog(&image[..])?;
    assert_eq!(sim.time.to_bits(), cp.time().to_bits());
    Ok(())
}

const CHECKPOINT_PARENT: &str = "CHECKPOINT_TEST_PARENT_PID";

// Run this test under the opposite policy without mutating the test runner's
// environment. Each process must reject the other's disk image.
fn exchange_checkpoint(image: &[u8]) -> Vec<u8> {
    use std::{env, fs, process::Command};

    let parent = env::var(CHECKPOINT_PARENT)
        .ok()
        .map(|id| id.parse::<u32>().unwrap());
    let id = parent.unwrap_or_else(std::process::id);
    let path = env::temp_dir().join(format!("fast-solve-{id}.ckp"));
    if parent.is_some() {
        let other = fs::read(&path).unwrap();
        fs::write(path, image).unwrap();
        other
    } else {
        fs::write(&path, image).unwrap();
        let mut cmd = Command::new(env::current_exe().unwrap());
        cmd.args(["--exact", std::thread::current().name().unwrap()])
            .env(CHECKPOINT_PARENT, id.to_string());
        let output = cmd.output().unwrap();
        let other = fs::read(&path).unwrap();
        fs::remove_file(path).unwrap();
        assert!(output.status.success(), "{output:?}");
        other
    }
}

#[test]
fn switched_array_sparse_transient() -> Result<()> {
    switched_array(false)
}

#[test]
fn switched_array_rc_mos_transient() -> Result<()> {
    switched_array(true)
}

fn switched_array(resistive: bool) -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("clk");
    b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.7), (8. * H, 1.1)]));
    let plates: Vec<_> = (0..N).map(|_| b.private_node()).collect();
    for (bit, &p) in plates[..BITS].iter().enumerate() {
        b.current(
            GROUND,
            p,
            Source::Pwl(vec![(0., 0.), (8. * H, 1e-5 * (bit + 1) as f64)]),
        );
    }
    for (i, &p) in plates.iter().enumerate() {
        b.mos1(Mos1::new(MosType::Nmos, p, gate, GROUND, GROUND));
        b.capacitor(p, GROUND, 3e-15);
        if resistive {
            b.resistor(p, plates[(i + 1) % N], 16_000.);
        }
        for offset in [1, 2, 4, 8] {
            b.capacitor(p, plates[(i + offset) % N], 2e-16);
        }
        if i >= BITS {
            // Binary-weighted loading of the eleven bit lines.
            let bit = i.trailing_zeros() as usize;
            b.capacitor(plates[bit], p, 7e-16);
        }
    }
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            osdi_workers: workers,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut trace = Vec::new();
        let mut timings = StageTimings::default();
        let calls = sim.circuit.sparse_calls();
        for step in 1..=4 {
            let old = sim.accepted_charge().to_vec();
            timings.measure(|| sim.advance(step as f64 * H))?;
            assert_eq!(sim.stats.accepted, step);
            let m = sim.stats.last_linear;
            assert!(!m.sparse_fallback);
            assert!((10 * N..20 * N).contains(&m.structural_nnz), "{m:?}");
            assert!(m.factor_nnz < 8 * m.structural_nnz, "{m:?}");
            for ((q, prev), flow) in sim
                .accepted_charge()
                .iter()
                .zip(old)
                .zip(sim.accepted_qdot())
            {
                let residual = (q - prev) / H - flow;
                assert!(residual.abs() < 1e-10, "KCL residual {residual} A");
            }
            // Compare the reused unlimited stamp against fresh device samples.
            let q = sim.circuit.charges_at(sim.time, &sim.x)?;
            let f = sim.circuit.flow(sim.time, &sim.x)?;
            for (i, (&charge, &flow)) in q.iter().zip(&f).enumerate() {
                assert_eq!(charge.to_bits(), sim.accepted_charge()[i].to_bits());
                assert_eq!((-flow).to_bits(), sim.accepted_qdot()[i].to_bits());
            }
            trace.push(sim.trajectory_hash);
            for field in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()] {
                assert!(field.iter().all(|v| v.is_finite()));
                trace.extend(field.iter().map(|v| v.to_bits()));
            }
        }
        let (full, updates) = sim.circuit.sparse_calls();
        eprintln!(
            "{workers}T RC={resistive} Solve_s={:.9} trajectory={:016x} {timings:?} {:?} LU {} full {} updates",
            timings.elapsed(Stage::Solve).as_secs_f64(),
            sim.trajectory_hash,
            sim.stats.last_linear,
            full - calls.0,
            updates - calls.1
        );
        assert!(updates > calls.1 && full - calls.0 < sim.stats.accepted);
        assert!(sim.voltage(plates[BITS - 1]) > 1e-3);
        let (g, c) = sim.circuit.transient_jacobians(sim.time, &sim.x)?;
        let p = plates[100].0;
        assert_eq!(c.get(p, plates[101].0), -2e-16);
        assert!(g.get(p, p) > 0. && c.get(p, p) > 3e-15);
        for matrix in [g, c] {
            for i in 0..matrix.dim() {
                trace.extend(matrix.row(i).iter().map(|e| e.1.to_bits()));
            }
        }
        Ok(trace)
    };
    let serial = run(1)?;
    let parallel = run(20)?;
    assert!(serial == parallel, "1T and 20T transient traces differ");
    Ok(())
}

// A floating array stores only differences. With these tiny steps on a
// one-volt common mode even a few ulps of diagonal rounding dominate Q.
#[test]
fn floating_array_rejects_common_mode_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let top = b.private_node();
    let plates: Vec<_> = (0..N).map(|_| b.private_node()).collect();
    // Ground the common mode resistively. No capacitor touches ground.
    b.resistor(top, GROUND, 1000.);
    b.current(GROUND, top, Source::Dc(1e-3));
    let unit = 1.3e-15;
    for (i, &p) in plates.iter().enumerate().rev() {
        b.capacitor(top, p, unit);
        for offset in [1, 3, 5, 7] {
            b.capacitor(p, plates[(i + offset) % N], 2e-16);
        }
    }
    let c = b.build()?;
    let delta = 16. * f64::EPSILON;
    let mut x = vec![1.; N + 1];
    assert!(c.charges(&x)?.iter().all(|&q| q == 0.));
    x[top.0] += delta;
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let q = c.charges(&x)?;
        let expected = unit * delta;
        assert_eq!(q[top.0], N as f64 * expected);
        for p in &plates {
            assert_eq!(q[p.0], -expected);
        }
        let (_, jac) = c.transient_jacobians(0., &x)?;
        assert_eq!(jac.get(top.0, top.0), (0..N).fold(0., |c, _| c + unit));
        assert_eq!(jac.nnz(), 11 * N + 1);
        let mut incompatible = q.clone();
        incompatible[top.0] *= 1.1;
        let err = c
            .jump_with_charge(0., &x, &incompatible, &Backend::Sparse)
            .unwrap_err();
        assert!(err.to_string().contains("inconsistent floating"));
        Ok(q.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

// A dense coupling block exceeds the bounded LU scatter cache. Its
// differential eigenvalue is C_ground + n * C_pair, independent of row.
#[test]
fn dense_coupling_refactors_at_changed_step_size() -> Result<()> {
    const WIDTH: usize = 160;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..WIDTH).map(|_| b.private_node()).collect();
    let ground = 4e-15;
    let pair = 3e-16;
    for (i, &p) in nodes.iter().enumerate() {
        b.capacitor(p, GROUND, ground);
        for &n in &nodes[..i] {
            b.capacitor(n, p, pair);
        }
    }
    let drive = 1e-5;
    b.current(nodes[1], nodes[0], Source::Dc(drive));
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            osdi_workers: workers,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
        let mut bits = Vec::new();
        for t in [H, 1.5 * H, 2. * H, 3. * H] {
            sim.advance(t)?;
            let expected = drive * t / (ground + WIDTH as f64 * pair);
            for (i, &v) in sim.x.iter().enumerate() {
                let sign = match i {
                    0 => 1.,
                    1 => -1.,
                    _ => 0.,
                };
                assert!((v - sign * expected).abs() < 1e-12 * expected);
                bits.push(v.to_bits());
                bits.push(sim.accepted_charge()[i].to_bits());
            }
        }
        assert!(sim.circuit.sparse_calls().1 > 0);
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn large_c_only_ring_integrates_differential_mode() -> Result<()> {
    differential_ring(false)
}

#[test]
fn large_rc_ring_integrates_differential_mode() -> Result<()> {
    differential_ring(true)
}

// Alternating drives excite one mode of the ring. Each node sees Cground
// + 4*Cpair. Supply the resistive current as a ramp so the exact trajectory
// in both circuits is Q(t) = ±drive*t, including at the internal TR stage.
fn differential_ring(resistive: bool) -> Result<()> {
    const COUNT: usize = 8198;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..COUNT).map(|_| b.private_node()).collect();
    let ground = 3.1e-15;
    let pair = 4.7e-16;
    let drive = 1.25e-6;
    let cap = ground + 4. * pair;
    let resistance = 16_000.;
    let source = if resistive {
        let end = 4. * H;
        let loss = 4. * drive * end / (cap * resistance);
        Source::Pwl(vec![(0., drive), (end, drive + loss)])
    } else {
        Source::Dc(drive)
    };
    for (i, &p) in nodes.iter().enumerate() {
        b.capacitor(p, GROUND, ground);
        let next = nodes[(i + 1) % COUNT];
        b.capacitor(next, p, pair);
        if resistive {
            b.resistor(next, p, resistance);
        }
        if i % 2 == 0 {
            b.current(next, p, source.clone());
        }
    }
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            backend: Backend::Sparse,
            osdi_workers,
            adaptive: false,
            initial_step: H,
            max_step: H,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
        let mut bits = Vec::new();
        for t in [H, 2. * H, 2.5 * H, 3.5 * H] {
            let (step, _) = sim.step(t)?;
            assert_eq!(step.end, t);
            for (i, &v) in sim.x.iter().enumerate() {
                let current = if i % 2 == 0 { drive } else { -drive };
                let q = current * t;
                let expected = q / cap;
                let mid = current * step.time_at(step.middle) / cap;
                assert!((step.stage[i] - mid).abs() < 1e-12 * mid.abs());
                assert!((v - expected).abs() < 1e-12 * expected.abs());
                assert!((sim.accepted_charge()[i] - q).abs() < 1e-12 * q.abs());
                assert!((sim.accepted_qdot()[i] - current).abs() < 1e-12 * drive);
            }
            for field in [
                &step.stage[..],
                &sim.x,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                bits.extend(field.iter().map(|v| v.to_bits()));
            }
            bits.push(sim.trajectory_hash);
        }
        Ok(bits)
    };
    assert!(run(1)? == run(20)?);
    Ok(())
}

fn in_fast_solver_process() -> bool {
    use std::{env, process::Command};

    // Select the solver when the workspace is built without changing the
    // environment of other tests in this process.
    if env::var("ZAMS_FAST_SOLVE").as_deref() != Ok("1") {
        let output = Command::new(env::current_exe().unwrap())
            .args([
                "--exact",
                std::thread::current().name().unwrap(),
                "--nocapture",
            ])
            .env("ZAMS_FAST_SOLVE", "1")
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        return false;
    }
    true
}

#[test]
fn fast_condensed_singular_dense_block_is_rejected() -> Result<()> {
    if !in_fast_solver_process() {
        return Ok(());
    }
    check_singular_dense_block(&["-DCOUPLING=0x1p-25"])
}

#[test]
fn fast_condensed_cancellation_inside_dense_dot_product_is_rejected() -> Result<()> {
    if !in_fast_solver_process() {
        return Ok(());
    }
    // With a = 0 there is no outer subtraction to trigger a warning.
    // The entire apparent pivot b = 2^-53 comes from -(49 * (1/49) - 1).
    check_singular_dense_block(&["-DCOUPLING=0"])
}

#[test]
fn fast_condensed_forward_substitution_cancellation_is_rejected() -> Result<()> {
    if !in_fast_solver_process() {
        return Ok(());
    }
    // L[1,0] = 1/49. Forward substitution leaves 1 - (1/49)*49
    // in X[1], so a single product creates a false -2^-53 pivot.
    check_singular_dense_block(&["-DFORWARD"])
}

fn check_singular_dense_block(flags: &[&str]) -> Result<()> {
    let dir = crate::native::build_dir();
    let source = dir.join("singular.c");
    let library = dir.join("singular.osdi");
    std::fs::write(
        &source,
        r#"
#define MODEL_NAME "singular"
#define N 5
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"
static char *node_names[] = {"p", "q", "i1", "i2", "i3"};
static OsdiParamOpvar params[] = {PARAM("amps", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    const double b = 0x1p-53;
#ifdef FORWARD
    const double g[N][N] = {
        {49,  0, 0, 49, 0},
        { 1,  1, 0,  1, 0},
        { 0,  0, 1,  0, 0},
        { 0,  1, 0,  0, 0},
        { 0,  0, 0,  0, b},
    };
#else
    // Row 4 = row 1 - row 2 + a * row 3. Rounding leaves (b,b).
    const double a = COUPLING;
    const double g[N][N] = {
        {49,  0, 0, 1, 0},
        { 0,  1, 0, 1, 0},
        { 0,  0, 1, 1, 0},
        {49, -1, a, a, 0},
        { 0,  0, 0, 0, b},
    };
#endif
    // OSDI numbers terminals first. Keep p grounded through t = 1.
    const int node[N] = {2, 3, 4, 0, 1};
    for (int r = 0; r < N; r++) {
        for (int c = 0; c < N; c++) {
            int row = node[r], col = node[c];
            double v = g[r][c] + (row == 0 && col == 0 && s->abstime <= 1);
            i->g[row*N + col] = v;
            i->f[row] += v * s->prev_solve[i->mapping[col]];
        }
    }
    return 0;
}
#include "descriptor.h"
"#,
    )
    .unwrap();
    crate::native::compile(&source, &library, flags);
    let mut b = CircuitBuilder::new();
    // SAFETY: built above using the in-tree OSDI fixture headers.
    unsafe { b.load_osdi_library(library)? };
    let terminals = [b.node("p"), b.node("q")];
    b.add_osdi_instance("singular", &[], &[], &[], &terminals, 27.)?;
    // Meet the condensation minimum only with all three private rows.
    for _ in 0..509 {
        let node = b.private_node();
        b.resistor(node, GROUND, 1.);
    }
    let circuit = b.build()?;
    // Exercise both a fresh reduction and a fixed-step boundary refresh.
    for osdi_workers in [1, 20] {
        for h in [2., 1.] {
            let config = Config {
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                condense: true,
                osdi_workers,
                tral: None,
                initial_step: h,
                min_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            if h == 1. {
                sim.advance(1.)?;
                assert_eq!(sim.circuit.newton_timing().condensed_rows, 512);
            }
            let before = sim.circuit.newton_timing().condense_fallbacks;
            let err = sim.advance(2.).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
            assert!(sim.circuit.newton_timing().condense_fallbacks > before);
            assert_eq!(sim.time, 2. - h);
        }
    }
    Ok(())
}

#[test]
fn fast_condensed_defects_keep_the_tangent() -> Result<()> {
    if !in_fast_solver_process() {
        return Ok(());
    }
    const STEPS: u64 = 8;
    let mut b = CircuitBuilder::new();
    // SAFETY: built from the in-tree OSDI resistor fixture.
    unsafe { b.load_osdi_library(crate::mock_mos::compile_mock("tnom"))? };
    let input = b.node("in");
    let idle = b.node("idle");
    for node in [input, idle] {
        b.add_osdi_instance("resistor", &[], &[], &[], &[node, GROUND], 27.)?;
    }
    let drive = 2_f64.powi(-16);
    b.voltage(
        input,
        GROUND,
        Source::Pwl(
            (0..=STEPS)
                .map(|i| (i as f64 * H, (i % 2) as f64 * drive))
                .collect(),
        ),
    );
    for _ in 0..1024 {
        let plate = b.private_node();
        b.resistor(input, plate, 1024.);
        b.capacitor(plate, GROUND, H / 1024.);
    }
    // Eliminating the open spur leaves a resolved diagonal below the
    // strict cancellation threshold. A strict defect recheck would
    // discard the tangent on every step, even with zero current here.
    let weak = b.node("weak");
    let spur = b.private_node();
    b.current(GROUND, weak, Source::Dc(0.));
    b.resistor(weak, spur, 1.);
    b.resistor(weak, idle, 2_f64.powi(28));
    b.resistor(weak, GROUND, 2_f64.powi(28));
    let circuit = b.build()?;
    let run = |condense, osdi_workers| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            condense,
            tral: None,
            osdi_workers,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let before = sim.circuit.newton_timing();
        let calls = sim.circuit.sparse_calls();
        let mut trace = Vec::new();
        for step in 1..=STEPS {
            sim.advance(step as f64 * H)?;
            assert_eq!(sim.stats.accepted, step);
            assert_eq!(sim.accepted_qdot()[idle.0].to_bits(), (-0_f64).to_bits());
            trace.extend(
                sim.x
                    .iter()
                    .chain(sim.accepted_charge())
                    .chain(sim.accepted_qdot())
                    .map(|v| v.to_bits()),
            );
        }
        let after = sim.circuit.newton_timing();
        let (full, updates) = sim.circuit.sparse_calls();
        assert_eq!(after.condensed_rows, if condense { 1025 } else { 0 });
        assert_eq!(after.condense_fallbacks, before.condense_fallbacks);
        let chords = after.chord_solves - before.chord_solves;
        let iterations = after.newton_iters_total() - before.newton_iters_total();
        assert_eq!((chords, iterations), (STEPS, STEPS));
        assert!(full - calls.0 <= 1, "full factors: {}", full - calls.0);
        assert_eq!(full - calls.0 + updates - calls.1, 1);
        Ok((trace, sim.trajectory_hash))
    };
    let reference = run(false, 1)?;
    let serial = run(true, 1)?;
    for workers in [4, 20] {
        assert!(
            serial == run(true, workers)?,
            "condensed traces differ with {workers} workers"
        );
    }
    assert!(
        serial.0 == reference.0,
        "condensation changed the dyadic solution"
    );
    Ok(())
}

#[test]
fn fast_two_stage_ring_matches_full_solve() -> Result<()> {
    if !in_fast_solver_process() {
        return Ok(());
    }
    let mut b = CircuitBuilder::new();
    // SAFETY: built from the in-tree two-contact OSDI fixture.
    unsafe { b.load_osdi_library(crate::mock_mos::compile_mock("series2"))? };
    let input = b.node("in");
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (4. * H, 0.0001)]));
    let ring: Vec<_> = (0..1025).map(|_| b.private_node()).collect();
    // Each spur disappears in the first pass, exposing the ring for the
    // second. Several blocks contribute to each shared separator.
    for (i, &node) in ring.iter().enumerate() {
        let spur = b.private_node();
        b.resistor(node, ring[(i + 1) % ring.len()], 4096.);
        b.resistor(node, spur, 1024.);
        b.resistor(spur, GROUND, 2048.);
        b.capacitor(spur, GROUND, H / 1024.);
        if i % 8 == 0 {
            b.add_osdi_instance("series", &[], &[], &[], &[input, node], 25.)?;
        }
    }
    let circuit = b.build()?;
    let run = |condense, osdi_workers| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            condense,
            tral: None,
            osdi_workers,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let before = sim.circuit.newton_timing();
        let mut trace = Vec::new();
        for step in 1..=4 {
            sim.advance(step as f64 * H)?;
            trace.extend(sim.x.iter().map(|v| v.to_bits()));
        }
        assert!(sim.voltage(ring[0]) > 0.);
        let after = sim.circuit.newton_timing();
        if condense {
            assert!(after.condensed_rows > ring.len() + 2 * ring.len().div_ceil(8));
            assert_eq!(after.condense_fallbacks, before.condense_fallbacks);
            assert!(after.chord_solves > before.chord_solves);
        }
        Ok((trace, sim.trajectory_hash))
    };
    let serial = run(true, 1)?;
    for workers in [4, 20] {
        assert!(
            serial == run(true, workers)?,
            "two-stage traces differ with {workers} workers"
        );
    }
    let reference = run(false, 1)?;
    assert_eq!(serial.0.len(), reference.0.len());
    for (v, expected) in serial.0.into_iter().zip(reference.0) {
        assert!((f64::from_bits(v) - f64::from_bits(expected)).abs() < 1e-15);
    }
    Ok(())
}
