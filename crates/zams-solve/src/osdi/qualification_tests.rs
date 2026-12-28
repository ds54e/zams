use super::mock_fixture::mock_mos;
use super::*;

// Exercise the loader, configured card and worker rebuild without OpenVAF.
// The resistor fixture supplies the ordinary ABI callbacks and parameter map.
fn reactive_fixture(law: &str) -> Result<CircuitBuilder> {
    let dir = crate::native::build_dir();
    let source = dir.join("reactive.c");
    std::fs::write(
        &source,
        r#"
#define CUSTOM_DESCRIPTORS
#ifndef JUNCTION
#define CONTRACT_DELAY
#endif
#include "mock_resistor.c"

static uint32_t stamp(void *h, void *inst, void *model, OsdiSimInfo *s) {
    Instance *i = inst;
    Model *m = model;
    eval(h, inst, model, s);
    double v[N];
    for (int k=0; k<N; ++k) v[k] = s->prev_solve[i->mapping[k]];
#ifdef JUNCTION
    double x = v[0]-v[1];
    if (m->scale == 4 || m->scale == 5) {
        double f = m->scale == 4 ? -sqrt(-x) : log(x-0.2);
        double g = m->scale == 4 ? 0.5/sqrt(-x) : 1./(x-0.2);
        branch(i->f, i->g, 0, 1, 1e-3*f-i->op, 1e-3*g-m->scale/m->r);
        return 0;
    }
    double root = sqrt(1. - x/0.7);
    branch(i->q, i->c, 0, 1, -1.4e-12*root, 1e-12/root);
    if (m->scale == 2) i->c[0] += 1e-9;
    if (m->scale == 3) i->f[0] = NAN;
#elif defined(VOLTAGE)
    // V(p) <+ scale*tanh(10*V(n)), with branch current in slot 2.
    branch(i->f, i->g, 0, 1, -i->op, -m->scale/m->r);
    double y = tanh(10.*v[1]);
    i->f[0] = v[2]; i->g[2] = 1.;
    i->f[2] = v[0]-m->scale*y;
    i->g[2*N] = 1.; i->g[2*N+1] = -10.*m->scale*(1.-y*y);
    i->f[3] = v[3]; i->g[3*N+3] = 1.;
#elif defined(POLE) || defined(TRANSFER)
    branch(i->f, i->g, 0, 1, -i->op, -m->scale/m->r);
    branch(i->f, i->g, 0, 2, 1e-3*(v[0]-v[2]), 1e-3);
    branch(i->f, i->g, 2, 1, 1e-3*(v[2]-v[1]), 1e-3);
    i->q[2] = 1e-9*v[2]; i->c[2*N+2] = 1e-9;
    i->q[0] = 50e-12*v[0]; i->c[0] = m->scale*50e-12;
#ifdef TRANSFER
    i->q[1] = -i->q[0]; i->c[N] = -50e-12;
#endif
    i->f[3] = v[3]; i->g[3*N+3] = 1.;
#else
    // Private output x follows idt(en*(0.3-x), 0.3).
    i->f[2] = v[2]-v[3]; i->g[2*N+2] = 1.; i->g[2*N+3] = -1.;
    if (s->flags & (ANALYSIS_IC | ANALYSIS_DC)) {
        i->f[3] = v[3]-0.3; i->g[3*N+3] = 1.; i->q[3] = 0.3;
    } else {
        double en = m->scale == 2 || (m->scale == 4 && v[0] > 1.) ? 1e-6 : 0.;
        i->f[3] = en*(v[2]-0.3); i->g[3*N+2] = en;
        i->q[3] = v[3]; i->c[3*N+3] = 1.;
    }
    if (m->scale == 3) { i->f[0] += v[2]; i->g[2] += 1.; }
#endif
    return 0;
}
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=OSDI_VERSION_MINOR_CURR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS=1;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[1];
MOCK_INIT(descriptor_init) {
    OsdiDescriptor d = make_descriptor();
    d.name = "reactive";
    d.eval = stamp;
#ifdef VOLTAGE
    nodes[2].is_flow = true;
    nodes[2].units = "A";
    nodes[2].residual_units = "V";
    for (int k=0; k<NN; ++k)
        if (k != 2*N+1) jac[k].flags |= JACOBIAN_ENTRY_RESIST_CONST;
#else
#ifdef JUNCTION
    int entries[] = {0, 1, 2, 3};
#elif defined(POLE)
    int entries[] = {0, 2*N+2};
#elif defined(TRANSFER)
    int entries[] = {0, N, 2*N+2};
#else
    nodes[3].name = "implicit_equation_0";
    nodes[3].units = nodes[3].residual_units = "";
    int entries[] = {3*N+3};
#endif
    for (size_t j=0; j<sizeof(entries)/sizeof(*entries); ++j) {
        int k = entries[j];
        jac[k].react_ptr_off = OFF(jq)+sizeof(double*)*k;
        jac[k].flags |= JACOBIAN_ENTRY_REACT;
    }
#endif
    OSDI_DESCRIPTORS[0] = d;
}
"#,
    )
    .unwrap();
    let path = dir.join("reactive.osdi");
    crate::native::compile(&source, &path, &[law]);
    super::tests::with_osdi_fixture(CircuitBuilder::new(), &path)
}

fn add_reactive(b: &mut CircuitBuilder, p: Node, scale: f64) -> Result<()> {
    let card = [("scale".into(), scale)];
    b.add_osdi_instance("reactive", &card, &[], &[], &[p, GROUND], 27.)
}

#[test]
fn trap_sine_voltage_contribution_keeps_the_rc_time_scale() -> Result<()> {
    use crate::{AnalyticWaveform, Config, Method, Simulator};
    for scale in [1., 30.] {
        let mut b = reactive_fixture("-DVOLTAGE")?;
        b.set_osdi_bypass(false);
        let [a, i, o] = ["a", "i", "o"].map(|name| b.node(name));
        let sine = AnalyticWaveform::parse("sin", &[0., 0.1, 1e6], 5e-9, 2e-6)?;
        b.voltage(a, GROUND, Source::Analytic(sine));
        b.resistor(a, i, 1e3);
        b.capacitor(i, GROUND, 1e-10);
        b.resistor(o, GROUND, 1e3);
        b.add_osdi_instance(
            "reactive",
            &[("scale".into(), scale)],
            &[],
            &[],
            &[o, i],
            27.,
        )?;
        let c = b.build()?;
        assert_eq!(c.passive_linear_decomposition().active.controlled_sources, 1);
        let branch = c.osdi_node(0, "y").unwrap();
        assert!(c.is_osdi_flow_unknown(branch.0));
        assert_eq!(c.osdi_node_name(branch.0), Some("y"));
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                osdi_workers,
                initial_step: 5e-11,
                max_step: 5e-9,
                tral: Some(Default::default()),
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
            while sim.time < 2e-6 {
                sim.step(2e-6)?;
                assert!(sim.stats.accepted < 800);
            }
            let v = sim.voltage(o);
            // At two periods the RC startup term is down by exp(-20).
            let wrc = std::f64::consts::TAU * 0.1;
            let expected = (-wrc / (1. + wrc * wrc)).tanh();
            assert!((v / scale - expected).abs() < 5e-5);
            assert!((v + 1e3 * sim.voltage(branch)).abs() < 1e-12);
            Ok((sim.trajectory_hash, sim.stats.accepted, v.to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn reverse_junction_retries_only_undefined_probes() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(-2.));
    for (scale, why) in [(2., "ChargeNotConserved"), (3., "NonFiniteStamp")] {
        let err = add_reactive(&mut b, p, scale).unwrap_err();
        assert!(err.to_string().contains(why), "{err}");
    }
    b.add_osdi_instance("reactive", &[], &[], &[], &[p, GROUND], 27.)?;
    let c = b.build()?;
    let capacitance = 1e-12 / (1.0_f64 + 2. / 0.7).sqrt();
    for worker in [c.worker_clone()?, c] {
        let x = worker.dc(0., &Backend::Auto)?;
        let (_, q) = worker.ac_jacobians(0., &x)?;
        assert_eq!(q.get(p.0, p.0), capacitance);
    }
    Ok(())
}

#[test]
fn jacobian_probes_find_both_one_sided_domains() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    for (scale, voltage, expected) in [(4., -2., -2_f64.sqrt()), (5., 2., 1.8_f64.ln())] {
        add_reactive(&mut b, p, scale)?;
        let arena = b.arenas.last_mut().unwrap();
        let out = arena
            .eval(&[voltage], 0., abi::ANALYSIS_DC)
            .map_err(native_error)?;
        assert!((out.f[0] - 1e-3 * expected).abs() < 1e-17);
    }
    Ok(())
}

#[test]
fn implicit_ground_keeps_terminal_and_private_storage() -> Result<()> {
    let mut b = reactive_fixture("-DPOLE")?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(1.));
    let err = add_reactive(&mut b, p, 2.).unwrap_err();
    assert!(err.to_string().contains("dQ/dV"), "{err}");
    b.add_osdi_instance("reactive", &[], &[], &[], &[p, GROUND], 27.)?;
    let c = b.build()?;
    let x = c.dc(0., &Backend::Auto)?;
    let (_, q) = c.ac_jacobians(0., &x)?;
    let rows = c.core.layouts[0].rows();
    assert_eq!(x[rows[1]], 0.5);
    assert_eq!(q.get(p.0, p.0), 50e-12);
    assert_eq!(q.get(rows[1], rows[1]), 1e-9);
    Ok(())
}

#[test]
fn controlled_charge_return_is_still_checked_alongside_a_shunt() -> Result<()> {
    let mut b = reactive_fixture("-DTRANSFER")?;
    let p = b.node("p");
    add_reactive(&mut b, p, 1.)?;
    let err = add_reactive(&mut b, p, 2.).unwrap_err();
    assert!(err.to_string().contains("ChargeNotConserved"), "{err}");
    Ok(())
}

#[test]
fn idle_integral_preserves_ic_in_hb_and_shooting() -> Result<()> {
    use crate::floquet::{ForcedOrbit, Shooting};
    use crate::{AnalyticWaveform, Config, Simulator};
    let mut b = reactive_fixture("-DINTEGRAL")?;
    let [a, o] = ["a", "o"].map(|name| b.node(name));
    let wave = AnalyticWaveform::parse("sin", &[0.5, 0.1, 1e6], 1e-8, 1e-6)?;
    b.voltage(a, GROUND, Source::Analytic(wave));
    b.resistor(a, o, 1e3);
    b.capacitor(o, GROUND, 10e-12);
    b.add_osdi_instance("reactive", &[], &[], &[], &[o, GROUND], 27.)?;
    let c = b.build()?;
    let state = c.core.layouts[0].rows()[2];
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            osdi_workers,
            adaptive: false,
            initial_step: 1e-8,
            max_step: 1e-8,
            ..Default::default()
        };
        let sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
        let hb = sim.harmonic_balance(1e6, 5)?;
        let expected = 0.05 / (1. + (std::f64::consts::TAU * 0.005).powi(2)).sqrt();
        assert!((hb.harmonics[0][state].re - 0.3).abs() < 1e-12);
        assert!((hb.harmonics[0][o.0].re - 0.25).abs() < 1e-12);
        assert!((2. * hb.harmonics[1][o.0].abs() - expected).abs() < 1e-12);
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1e-6,
                max_newton: 8,
                atol: 1e-10,
                rtol: 1e-6,
            },
        )?;
        orbit.require_stable()?;
        Ok(hb
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn weak_or_observable_integrals_keep_their_dynamic_row() -> Result<()> {
    let mut b = reactive_fixture("-DINTEGRAL")?;
    let p = b.node("p");
    // Weak feedback, observable private output, then feedback enabled only
    // outside all setup probes. The instantaneous input is zero in each.
    for scale in [2., 3., 4.] {
        add_reactive(&mut b, p, scale)?;
        let arena = b.arenas.last_mut().unwrap();
        let bias = [2., 0.3, 0.7];
        let out = arena
            .eval_dae_with_gmin(&bias, 0., abi::ANALYSIS_TRAN, 1e-12, true)
            .map_err(native_error)?;
        assert_eq!(out.jq[15], 1.);
        assert_eq!(out.jr[15], 0.);
        let residual = arena
            .eval_dae_with_gmin(&bias, 0., abi::ANALYSIS_TRAN, 1e-12, false)
            .map_err(native_error)?;
        assert_eq!((residual.f[2], residual.q[2]), (0., 0.7));
    }
    Ok(())
}

#[test]
fn psp103_nqs_hb_matches_transient_with_four_unused_integrals() -> Result<()> {
    let path = crate::osdi_dir::osdi_dir().join("osdi/psp103_nqs.osdi");
    if crate::osdi_dir::configured_dir().is_none() && !path.is_file() {
        return Ok(());
    }
    let mut b = super::tests::with_osdi_fixture(CircuitBuilder::new(), &path)?;
    let [vdd, d, g, drive] = ["vdd", "d", "g", "drive"].map(|name| b.node(name));
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    b.resistor(vdd, d, 1e3);
    b.capacitor(d, GROUND, 50e-15);
    b.add_osdi_instance(
        "pspnqs103va",
        &[("type".into(), 1.), ("swnqs".into(), 5.)],
        &[],
        &[("w".into(), 2e-6), ("l".into(), 1e-6)],
        &[d, g, GROUND, GROUND],
        27.,
    )?;
    b.resistor(drive, g, 50.);
    let wave = crate::AnalyticWaveform::parse("sin", &[0.8, 0.05, 1e8], 20e-12, 40e-9)?;
    b.voltage(drive, GROUND, Source::Analytic(wave));
    let hb = b.build()?.harmonic_balance(1e8, 9)?;
    // Fourier coefficients of the last period of the 40 ns transient.
    assert!((hb.harmonics[0][d.0].re - 1.08149360066).abs() < 1e-7);
    assert!((2. * hb.harmonics[1][d.0].abs() - 0.022207272).abs() < 1e-8);
    Ok(())
}

fn qualification_evals(arena: &mut OsdiArena) -> Result<u64> {
    let entry = arena.snapshot();
    arena
        .eval(&vec![0.; arena.active_nodes()], 0., abi::ANALYSIS_DC)
        .map_err(native_error)?;
    let callbacks = arena.snapshot().epoch() - 1;
    arena.restore(&entry).map_err(native_error)?;
    Ok(callbacks)
}

#[test]
fn sweep_and_worker_share_certificates_and_witness_each_arena() -> Result<()> {
    let mut deck = crate::parse_spice_str(
        "mismatch sweep\n.model dut mos4\nM1 d g 0 0 dut delvto=0.01\nM2 d g 0 0 dut delvto=0.02",
        None,
    )?;
    deck.libraries.push(mock_mos().into());
    let mut cache = DeckModelCache::default();
    let mut first = unsafe { deck.circuit_builder_cached(&mut cache)? };
    assert!(qualification_evals(&mut first.arenas[0])? > 1);
    assert!(qualification_evals(&mut first.arenas[1])? > 1);
    let mut next = unsafe { deck.circuit_builder_cached(&mut cache)? };
    assert_eq!(next.arenas.len(), first.arenas.len());
    for (cached, full) in next.arenas.iter_mut().zip(&first.arenas) {
        assert_eq!(qualification_evals(cached)?, 1);
        assert_eq!(cached.purity_report(), full.purity_report());
    }
    let circuit = next.build()?;
    let worker = circuit.worker_clone_with_recipe(&[(0, "delvto", 0.03)])?;
    let workspace = worker.workspace.lock().unwrap();
    let mut pool = workspace.native.as_ref().unwrap().pool.lock().unwrap();
    assert!(qualification_evals(&mut pool.devices[0])? > 1);
    assert_eq!(qualification_evals(&mut pool.devices[1])?, 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and archived 1,000-MOS deck"]
fn psp103_pelgrom_build_speedup() -> Result<()> {
    let path = crate::osdi_dir::osdi_dir().join("oracle/decks/psp103_1kmos_chain.sp");
    let deck = crate::parse_spice_str(&crate::archived_deck::read_deck(&path), path.parent())?;
    let nominal = unsafe { deck.build_circuit()? };
    assert_eq!(nominal.core.recipes.len(), 1000);
    // Compare both polarities with full K5 at both ends of the audited
    // threshold range. Larger offsets still require individual qualification.
    for (base, _) in nominal.core.recipes.iter().take(2) {
        for offset in [-0.05, 0.05, 0.051] {
            let mut recipe = base.clone();
            let (_, v) = recipe
                .instance
                .iter_mut()
                .find(|(name, _)| name.eq_ignore_ascii_case("delvto"))
                .unwrap();
            *v = offset;
            let mut cached = recipe.build()?;
            assert_eq!(qualification_evals(&mut cached)? == 1, offset <= 0.05);
            recipe.certificates = Default::default();
            let full = recipe.build()?;
            assert!(cached.purity_report().max_col_sum.is_finite());
            assert_eq!(cached.purity_report(), full.purity_report());
        }
    }
    measure_pelgrom_builds(nominal, |round| round + 1, 1)
}

#[test]
fn pelgrom_certificate_build_speedup() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(mock_mos())? };
    let gate = builder.node("g");
    for i in 0..1024 {
        let drain = builder.node(&format!("d{}", i / 8));
        builder.add_osdi_instance("mos4", &[], &[], &[], &[drain, gate, GROUND, GROUND], 27.)?;
    }
    // The exact-card build lasts only a few milliseconds. Time a batch of
    // fresh workers over a comparable interval to one fully qualified build.
    measure_pelgrom_builds(builder.build()?, |_| 0, 15)
}

// Building a worker is single-threaded. On a busy runner one scheduling
// delay can exceed the entire cached build, even for the median sample.
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
fn build_clock() -> Duration {
    const CLOCK_THREAD_CPUTIME_ID: i32 = 3;
    #[repr(C)]
    struct Timespec {
        sec: i64,
        nsec: i64,
    }
    unsafe extern "C" {
        fn clock_gettime(clock: i32, time: *mut Timespec) -> i32;
    }
    let mut time = Timespec { sec: 0, nsec: 0 };
    // SAFETY: time is writable and matches the 64-bit Linux timespec ABI.
    let rc = unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut time) };
    assert_eq!(rc, 0, "clock_gettime: {}", std::io::Error::last_os_error());
    Duration::new(time.sec as u64, time.nsec as u32)
}

// Wait for concurrent tests to finish. Each one keeps a thread alive, so only
// this test and the harness remain at the end. The wait is bounded.
fn wait_for_sibling_tests() {
    #[cfg(target_os = "linux")]
    for _ in 0..1200 {
        if std::fs::read_dir("/proc/self/task").unwrap().count() <= 2 {
            return;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    #[cfg(not(target_os = "linux"))]
    std::thread::sleep(Duration::from_secs(10));
}

fn measure_pelgrom_builds(
    nominal: Circuit,
    draw: impl Fn(u64) -> u64,
    cached_builds: u32,
) -> Result<()> {
    #[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
    let build_clock = {
        let epoch = std::time::Instant::now();
        move || epoch.elapsed()
    };
    let count = nominal.core.recipes.len();
    let specs: Vec<_> = (0..count)
        .map(|instance| PelgromParameter {
            instance,
            parameter: "delvto",
            coefficient: 1e-9,
        })
        .collect();
    // Seed draw zero. The pinned PSP benchmark times five unseen draws.
    // The arbitrary native fixture only qualifies for exact-card reuse.
    PelgromMismatch::new(&nominal, &specs)?.worker(2718, 0)?;
    let measure = |cached: bool, trial| -> Result<Duration> {
        let mut template = nominal.clone();
        if !cached {
            // Private empty cache per device forces a full qualification
            // on every draw. Library, model and topology sharing are identical.
            let core = Arc::make_mut(&mut template.core);
            for (recipe, _) in Arc::make_mut(&mut core.recipes) {
                recipe.certificates = Default::default();
            }
        }
        let plan = PelgromMismatch::new(&template, &specs)?;
        let builds = if cached { cached_builds } else { 1 };
        // Take the median within each batch and across all five paired trials.
        let mut elapsed = Vec::with_capacity(builds as usize);
        for _ in 0..builds {
            let start = build_clock();
            let worker = plan.worker(2718, draw(trial))?;
            elapsed.push(build_clock() - start);
            std::hint::black_box(worker);
        }
        elapsed.sort_unstable();
        Ok(elapsed[elapsed.len() / 2])
    };
    // Cache and memory contention inflates even thread CPU time, mostly for the
    // cached build. Repeat a missed round up to twice, after concurrent tests
    // finish. Compare the fastest median of each side, so a slowed full build
    // cannot raise the ratio.
    let (mut best_full, mut best_cached) = (Duration::MAX, Duration::MAX);
    let mut speedup = 0.;
    for round in 1..=3 {
        let (mut full, mut cached) = (Vec::new(), Vec::new());
        for trial in 0..5 {
            if trial % 2 == 0 {
                cached.push(measure(true, trial)?);
                full.push(measure(false, trial)?);
            } else {
                full.push(measure(false, trial)?);
                cached.push(measure(true, trial)?);
            }
        }
        full.sort();
        cached.sort();
        best_full = best_full.min(full[2]);
        best_cached = best_cached.min(cached[2]);
        speedup = best_full.as_secs_f64() / best_cached.as_secs_f64();
        println!(
            "{count}-device Pelgrom worker build medians (draws {first}..={last}, round {round}): full {:?}, cached {:?}, best {speedup:.1}x",
            full[2], cached[2], first=draw(0), last=draw(4)
        );
        if speedup >= 15. {
            break;
        }
        if round < 3 {
            wait_for_sibling_tests();
        }
    }
    assert!(speedup >= 15., "build speedup {speedup:.1}x");
    Ok(())
}

#[test]
fn saturated_deck_cache_builds_uncached_libraries_and_model_cards() -> Result<()> {
    let mut cache = DeckModelCache::default();
    let mut builder = CircuitBuilder::new();
    let library = unsafe { OsdiLibrary::load(mock_mos()) }.map_err(native_error)?;
    for i in 0..MAX_LIBRARY_PATHS {
        cache
            .libraries
            .insert(format!("cached-{i}").into(), library.clone());
    }
    unsafe {
        cache.attach(&mut builder, mock_mos())?;
    }
    assert_eq!(cache.libraries.len(), MAX_LIBRARY_PATHS);
    let gate = builder.node("g");
    let pins = [gate, gate, GROUND, GROUND];
    for i in 0..=MAX_MODEL_CARDS {
        builder.add_osdi_instance(
            "mos4",
            &[("w".into(), (1 + i) as f64 * 1e-6)],
            &[],
            &[],
            &pins,
            27.,
        )?;
    }
    assert_eq!(cache.models.lock().unwrap().len(), MAX_MODEL_CARDS);
    assert_eq!(builder.arenas.len(), MAX_MODEL_CARDS + 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi SG13G2 PSP103 library and model cards"]
fn sg13g2_psp103_residual_bypass() -> Result<()> {
    use std::fmt::Write;

    // Twenty independent batches of 64 devices with a shared supply reduction.
    const PAIRS: usize = 640;
    let dir = crate::osdi_dir::osdi_dir();
    let mut deck = format!(
        "SG13G2 residual comparison\n.include {}\npre_osdi {}\n",
        dir.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod")
            .display(),
        dir.join("osdi/psp103.osdi").display()
    );
    for i in 0..PAIRS {
        writeln!(
            deck,
            "Mp{i} d{i} g{i} vdd vdd sg13g2_lv_pmos_psp w=1u l=0.13u"
        )
        .unwrap();
        writeln!(
            deck,
            "Mn{i} d{i} g{i} 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u"
        )
        .unwrap();
    }
    let deck = crate::parse_spice_str(&deck, None)?;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.core.recipes.len(), 2 * PAIRS);
    assert!(c
        .core
        .recipes
        .iter()
        .all(|(r, _)| r.library.is_pinned_psp103(&r.model)));
    let mut points = vec![c.initial(); 8];
    for (step, x) in points.iter_mut().enumerate() {
        x[c.node("vdd").unwrap().0] = 1.2;
        for i in 0..PAIRS {
            x[c.node(&format!("g{i}")).unwrap().0] = ((i + 7 * step) % 25) as f64 * 0.05;
            x[c.node(&format!("d{i}")).unwrap().0] = ((3 * i + step) % 13) as f64 * 0.1;
        }
    }

    let mut w = c.workspace.lock().unwrap();
    let n = w.native.as_mut().unwrap();
    assert!(n.colors.is_some());
    let residual_bits = |n: &Native| {
        [&n.f, &n.q, &n.lr, &n.lq, &n.local_charge, &n.current_scale]
            .into_iter()
            .flatten()
            .map(|v| {
                assert!(v.is_finite());
                v.to_bits()
            })
            .chain([n.limited as u64, n.bound_step.to_bits()])
            .collect::<Vec<_>>()
    };
    let jacobian_bits = |n: &Native| {
        n.jr.iter()
            .chain(&n.jq_csc)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    let mode = EvalMode::SAMPLE;
    let gmin = c.core.gmin;
    for (step, x) in points.iter().enumerate() {
        let t = step as f64 * 1e-12;
        n.set_workers(1);
        n.eval(t, x, mode, gmin, true)?;
        let expected = residual_bits(n);
        let jac = jacobian_bits(n);
        assert!(n.f.iter().any(|v| *v != 0.) && n.q.iter().any(|v| *v != 0.));
        for workers in [1, 20] {
            n.set_workers(workers);
            // Seed different Jacobians and prevent a whole-point cache hit.
            n.eval(t, &points[(step + 1) % points.len()], mode, gmin, true)?;
            let previous = jacobian_bits(n);
            assert_ne!(previous, jac);
            n.eval(t, x, mode, gmin, false)?;
            assert!(!n.has_jacobian);
            assert_eq!(residual_bits(n), expected);
            assert_eq!(jacobian_bits(n), previous);
            n.eval(t, x, mode, gmin, true)?;
            assert!(n.has_jacobian);
            assert_eq!(residual_bits(n), expected);
            assert_eq!(jacobian_bits(n), jac);
        }
    }

    // Alternate order and time only uncached assembly, excluding setup and comparisons.
    n.set_workers(1);
    let mut times = [Vec::new(), Vec::new()];
    for round in 0..9 {
        for jac in [round % 2 == 0, round % 2 != 0] {
            let start = Instant::now();
            for (i, x) in points.iter().cycle().take(24).enumerate() {
                n.eval(i as f64 * 1e-12, x, mode, gmin, jac)?;
            }
            times[jac as usize].push(start.elapsed() / 24);
        }
    }
    let [residual, full] = times.map(|mut samples| {
        samples.sort_unstable();
        samples[4]
    });
    println!(
        "SG13G2 PSP103 1T medians for {} devices, full {full:?}, residual {residual:?}, {:.3}x",
        n.devices.len(),
        full.as_secs_f64() / residual.as_secs_f64()
    );
    Ok(())
}

#[test]
fn psp103_chain_stamps_match_bitwise_across_workers() -> Result<()> {
    // Reproduce the PSP chain's shared rail and adjacent stages with the
    // charge-bearing mock so rebinding is exercised without a PDK.
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(mock_mos())? };
    let vdd = builder.node("vdd");
    let nodes: Vec<_> = (0..=500).map(|i| builder.node(&format!("n{i}"))).collect();
    for pair in nodes.windows(2) {
        for rail in [vdd, GROUND] {
            builder.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[],
                &[pair[1], pair[0], rail, rail],
                27.,
            )?;
        }
    }
    let c = builder.build()?;
    let mut x = c.initial();
    x[vdd.0] = 1.2;
    for (i, node) in nodes.iter().enumerate() {
        x[node.0] = (i % 25) as f64 * 0.05;
    }
    let run = |workers| -> Result<_> {
        let worker = c.worker_clone()?;
        let mut w = worker.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        assert_eq!(n.devices.len(), 1000);
        assert!(n.colors.is_some());
        n.set_workers(workers);
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        // Rebind from split to combined loaders, repeat at the same bias
        // to exercise chord reuse, then return to split Jacobians.
        let mut bits = Vec::new();
        for form in [
            StampForm::Absolute,
            StampForm::TransientDelta(5e10),
            StampForm::TransientDelta(5e10),
            StampForm::Absolute,
        ] {
            n.eval_stamp(1e-9, &x, mode, c.core.gmin, true, &mut arenas, form)?;
            assert_eq!(
                n.combined_jacobian,
                matches!(form, StampForm::TransientDelta(_))
            );
            for v in [
                &n.f,
                &n.q,
                &n.lr,
                &n.lq,
                &n.current_scale,
                &n.local_charge,
                &n.jr,
                &n.jq_csc,
            ]
            .into_iter()
            .flatten()
            {
                assert!(v.is_finite());
                bits.push(v.to_bits());
            }
            bits.extend([n.limited as u64, n.bound_step.to_bits()]);
        }
        Ok(bits)
    };
    let reference = run(1)?;
    let parallel = run(20)?;
    assert_eq!(reference.len(), parallel.len());
    for (i, (a, b)) in reference.iter().zip(&parallel).enumerate() {
        assert_eq!(a, b, "mock MOS chain stamp mismatch at word {i}");
    }
    Ok(())
}
