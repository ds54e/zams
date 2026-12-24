#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/temp_library.rs"]
mod temp_library;
use temp_library::TempLibrary;
#[path = "../support/archived_deck.rs"]
mod archived_deck;
#[path = "../support/json.rs"]
mod json;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/tier2.rs"]
mod tier2;

#[path = "../support/psp_chain.rs"]
mod psp_chain;

use std::{process::Command, sync::Mutex, time::Instant};
use zams_solve::*;

// Keep the PDK gates off one another's timing cores.
static BENCH: Mutex<()> = Mutex::new(());

fn source(name: &str) -> String {
    archived_deck::read_deck(&osdi_dir::osdi_dir().join(format!("oracle/decks/{name}.sp")))
}
fn deck(name: &str) -> SpiceDeck {
    parse_spice_str(
        &source(name),
        Some(&osdi_dir::osdi_dir().join("oracle/decks")),
    )
    .unwrap()
}
fn golden(name: &str) -> json::Json {
    json::parse(
        &std::fs::read_to_string(osdi_dir::osdi_dir().join(format!("oracle/golden/{name}.json")))
            .unwrap(),
    )
}
fn simulator(d: &SpiceDeck, on: bool) -> Simulator {
    let mut cfg = d.transient_config().unwrap();
    cfg.osdi_workers = 1;
    cfg.tral = on.then(TralConfig::default);
    assert_eq!(cfg.method, Method::SpiceTrap);
    Simulator::new(unsafe { d.build_circuit() }.unwrap(), cfg, vec![], true).unwrap()
}

#[derive(Default)]
struct Edges {
    rise: Vec<f64>,
    fall: Vec<f64>,
}
impl Edges {
    fn observe(&mut self, step: &DenseStep, node: Node) {
        let a = step.first[node.0];
        let b = step.last[node.0];
        let list = if a < 0.6 && b >= 0.6 {
            &mut self.rise
        } else if a > 0.6 && b <= 0.6 {
            &mut self.fall
        } else {
            return;
        };
        list.push(step.start + (step.end - step.start) * (0.6 - a) / (b - a));
    }
}
fn chain_run(d: &SpiceDeck, on: bool, workers: usize, trace: &mut Vec<u64>) -> (f64, [f64; 2]) {
    let start = Instant::now();
    let mut cfg = d.transient_config().unwrap();
    cfg.osdi_workers = workers;
    cfg.tral = on.then(TralConfig::default);
    cfg.sparse_lu_mode = SparseLuMode::CrossStageRefactor;
    assert_eq!(cfg.method, Method::SpiceTrap);
    let mut sim = Simulator::new(unsafe { d.build_circuit() }.unwrap(), cfg, vec![], true).unwrap();
    let (input, output) = (
        sim.circuit.node("n0").unwrap(),
        sim.circuit.node("n500").unwrap(),
    );
    let (mut a, mut b) = (Edges::default(), Edges::default());
    let stop = d.tran.unwrap().1;
    assert!((stop - 45e-9).abs() <= f64::EPSILON * stop);
    while sim.time < stop {
        let (s, _) = sim.step(stop).unwrap();
        trace.extend([s.middle.to_bits(), s.end.to_bits()]);
        trace.extend(s.stage.iter().chain(s.last.iter()).map(|v| v.to_bits()));
        a.observe(&s, input);
        b.observe(&s, output);
    }
    let wall = start.elapsed().as_secs_f64();
    let stats = sim.tral_stats();
    let delays = [b.rise[0] - a.rise[0], b.fall[0] - a.fall[0]];
    println!(
        "1k MOS {workers}T TRAL={on} wall={wall:.9}s delays={delays:?} accepted={} rejected={} {stats:?}",
        sim.stats.accepted, sim.stats.rejected
    );
    if on {
        assert!(stats.active_evals > 0 && stats.latent_hits > 0 && stats.wake_events > 0);
        assert_eq!(
            stats.total_device_evals,
            stats.active_evals + stats.latent_hits
        );
        println!(
            "TRAL latent hit rate {:.9}%",
            100. * stats.latent_hits as f64 / stats.total_device_evals as f64
        );
    }
    (wall, delays)
}
fn live_klu() -> f64 {
    let dir = osdi_dir::osdi_dir();
    let input = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("kt6_klu_{}.sp", std::process::id()));
    // ngspice-47 treats quotes on pre_osdi arguments as filename bytes.
    let deck = source("psp103_1kmos_chain")
        .lines()
        .map(|line| {
            if let Some(file) = line.strip_prefix("pre_osdi ") {
                format!("pre_osdi {}", file.trim_matches('"'))
            } else if line == ".control" {
                ".control\nset num_threads=1".into()
            } else {
                line.replace(".option ", ".option klu ")
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    std::fs::write(&input, deck).unwrap();
    let binary = dir.join("local/bin/ngspice");
    let version = Command::new(&binary).arg("--version").output().unwrap();
    assert!(String::from_utf8_lossy(&version.stdout).contains("ngspice-47"));
    let start = Instant::now();
    let out = Command::new(binary)
        .env("OMP_NUM_THREADS", "1")
        .env("TMPDIR", env!("CARGO_TARGET_TMPDIR"))
        .arg("-n")
        .arg("-b")
        .arg(&input)
        .output()
        .unwrap();
    let elapsed = start.elapsed().as_secs_f64();
    std::fs::remove_file(&input).unwrap();
    let log = String::from_utf8_lossy(&out.stdout);
    assert!(
        out.status.success()
            && log.contains("Using KLU as Direct Linear Solver")
            && log.contains("No. of Data Rows")
            && !String::from_utf8_lossy(&out.stderr).contains("aborted"),
        "{log} {}",
        String::from_utf8_lossy(&out.stderr)
    );
    elapsed
}
fn median(mut a: [f64; 3]) -> f64 {
    a.sort_by(f64::total_cmp);
    a[1]
}

#[test]
fn archived_paths_follow_the_bundle_across_hosts() {
    let dir = native::build_dir();
    let deck = dir.join("example.sp");
    std::fs::write(
        &deck,
        r#".include "/source/third_party/osdi/one model.inc"
pre_osdi "C:\checkout\third_party\osdi\model.osdi"
.include relative/third_party/osdi/local.inc
"#,
    )
    .unwrap();
    let root = std::path::absolute(osdi_dir::osdi_dir()).unwrap();
    assert_eq!(
        archived_deck::read_deck(&deck),
        format!(
            ".include \"{}\"\npre_osdi \"{}\"\n.include relative/third_party/osdi/local.inc\n",
            root.join("one model.inc").display(),
            root.join("model.osdi").display()
        )
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn tier2_rejects_missing_bundle() {
    tier2::assert_missing_bundle_fails("kt6_tral_exact::tier2_gate1_chain");
}

// Keep the manual --ignored benchmark and opt in at runtime for release CI.
#[test]
fn tier2_gate1_chain() {
    if tier2::required() {
        gate1_chain();
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn gate1_chain() {
    tier2::check_bundle(
        &osdi_dir::osdi_dir(),
        &[
            "local/bin/ngspice",
            "osdi/psp103.osdi",
            "oracle/decks/psp103_1kmos_chain.sp",
            "oracle/models/ihp_sg13g2_lv_flat_tt.mod",
            "oracle/golden/psp103_1kmos_bench.json",
        ],
    );
    let _lock = BENCH.lock().unwrap_or_else(|e| e.into_inner());
    let d = deck("psp103_1kmos_chain");
    let g = golden("psp103_1kmos_bench");
    let reference = &g["waveform_reference"];
    assert!(
        (reference["time_s"].at(reference["time_s"].array().len() - 1) - d.tran.unwrap().1).abs()
            < 1e-20
    );
    let mut on = [0.; 3];
    let mut live = [0.; 3];
    let mut off = [0.; 3];
    let mut traces = [Vec::new(), Vec::new()];
    let mut measured = None;
    for i in 0..3 {
        let delays;
        for t in &mut traces {
            t.clear();
        }
        let off_delays;
        (off[i], off_delays) = chain_run(&d, false, 1, &mut traces[0]);
        live[i] = live_klu();
        println!("ngspice-47 KLU 1T {:.9}s", live[i]);
        (on[i], delays) = chain_run(&d, true, 1, &mut traces[1]);
        for (x, y) in delays.into_iter().zip(off_delays) {
            assert!((x / y - 1.).abs() <= 0.005);
        }
        assert_eq!(*measured.get_or_insert(delays), delays);
        for (v, key) in delays
            .into_iter()
            .zip(["t_prop_500_rise_s", "t_prop_500_fall_s"])
        {
            let e = v / reference[key].number() - 1.;
            println!("{key} error={:.9}%", 100. * e);
            assert!(e.abs() < 0.001);
        }
    }
    for (on, expected) in [false, true].into_iter().zip(traces) {
        let mut actual = Vec::new();
        chain_run(&d, on, 20, &mut actual);
        assert!(expected == actual, "1T/20T trajectory mismatch TRAL={on}");
    }
    let (off, on, klu) = (median(off), median(on), median(live));
    println!("1T median / KLU off={} on={}", off / klu, on / klu);
    assert!(off / klu <= 0.90 && on / klu <= 0.50);
    if !cfg!(debug_assertions) {
        assert!(on <= 10.0, "TRAL ON 1T median {on:.3}s exceeds 10s");
        assert!(off <= 28.0, "TRAL OFF 1T median {off:.3}s exceeds 28s");
    }
    let [rise, fall] = measured.unwrap();
    println!(
        "TIER2 check=gate1_chain workers=1,20 trajectory_equal=true rise_s={rise:e} fall_s={fall:e} off_s={off:.6} on_s={on:.6} klu_s={klu:.6} off_ratio={:.6} on_ratio={:.6}",
        off / klu, on / klu
    );
}

fn compile_capacitor(case: &str, source: &[u8]) -> TempLibrary {
    // cl.exe requires a source file rather than C piped through stdin.
    let so = TempLibrary::new(case);
    let input = so.with_extension("c");
    std::fs::write(&input, source).unwrap();
    native::compile(&input, &so, &[]);
    std::fs::remove_file(input).unwrap();
    so
}

fn capacitor(case: &str, law: &str) -> TempLibrary {
    let source = r#"
#define MODEL_NAME "capacitor"
#define N 2
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"
static char *node_names[]={"p","n"};
static OsdiParamOpvar params[]={PARAM("q",PARA_KIND_OPVAR,PARA_TY_REAL)};
static void *access_param(void *i,void *m,uint32_t id,uint32_t flags){return &((Instance*)i)->op;}
static void configure(Model *m,OsdiInitInfo *out){}
static void initialize(Instance *i,Model *m){}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *s){
    CHARGE_LAW
    return 0;
}
#include "descriptor.h"
"#;
    compile_capacitor(case, source.replace("CHARGE_LAW", law).as_bytes())
}

fn quadratic_capacitor(case: &str) -> TempLibrary {
    capacitor(
        case,
        r#"
    double v=fmax(0.,s->prev_solve[i->mapping[0]]-s->prev_solve[i->mapping[1]]);
    branch(i->q,i->c,0,1,0x1p-12*v*v,0x1p-11*v);
"#,
    )
}

#[test]
fn delayed_charge_with_a_voltage_derivative_wakes_tral() -> Result<()> {
    let so = capacitor(
        "delayed",
        r#"
    double v=s->prev_solve[i->mapping[0]]-s->prev_solve[i->mapping[1]];
    double t=fmax(s->abstime-2.,0.);
    branch(i->q,i->c,0,1,1e-9*v+1e-6*t*t*t,1e-9);
"#,
    );
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(&so)? };
    let out = b.node("out");
    b.resistor(out, GROUND, 1e3);
    b.add_osdi_instance("capacitor", &[], &[], &[], &[out, GROUND], 27.)?;
    let circuit = b.build()?;
    let run = |osdi_workers, tral| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 0.01,
            max_step: 0.01,
            osdi_workers,
            tral,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        while sim.time < 4. {
            sim.step(4.)?;
            // The 1 us RC time constant barely shifts -R dQ/dt. Check
            // intermediate steps too, before the forced final sync.
            let expected = -3e-3 * (sim.time - 2.).max(0.).powi(2);
            let v = sim.voltage(out);
            assert!(
                (v - expected).abs() < 1e-6,
                "t={} {v} vs {expected}",
                sim.time
            );
        }
        let v = sim.voltage(out);
        Ok((v.to_bits(), sim.trajectory_hash))
    };
    let reference = run(1, None)?;
    for workers in [1, 20] {
        assert_eq!(run(workers, Some(TralConfig::default()))?, reference);
    }
    Ok(())
}

#[test]
fn delayed_capacitance_changes_the_slope_at_zero_bias() -> Result<()> {
    let so = capacitor(
        "switched",
        r#"
    double v=s->prev_solve[i->mapping[0]]-s->prev_solve[i->mapping[1]];
    double cap=s->abstime>2. ? 0x1p-12 : 0.;
    branch(i->q,i->c,0,1,cap*v,cap);
"#,
    );
    let h = 0.125;
    let dv = 2f64.powi(-12);
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(&so)? };
    let p = b.node("p");
    b.voltage(
        p,
        GROUND,
        Source::Pwl(vec![(0., 0.), (2., 0.), (2. + 2. * h, 2. * dv)]),
    );
    b.add_osdi_instance("capacitor", &[], &[], &[], &[p, GROUND], 27.)?;
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers,
            tral: Some(TralConfig::default()),
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        // At the anchor Q(0,t) stays zero. The first ramp step stays
        // inside the voltage radius and precedes the final sync.
        while sim.time <= 2. {
            sim.step(3.)?;
        }
        assert_eq!(sim.time, 2. + h);
        assert_eq!(sim.accepted_charge()[p.0], 2f64.powi(-12) * dv);
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn opposite_terminal_motion_wakes_at_the_branch_voltage_radius() {
    let so = quadratic_capacitor("differential");
    let h = 2f64.powi(-30);
    let dv = 2f64.powi(-13);
    for incremental in [None, Some(false), Some(true)] {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(&so) }.unwrap();
        let p = b.node("p");
        let n = b.node("n");
        for (node, slope) in [(p, dv), (n, -dv)] {
            b.voltage(
                node,
                GROUND,
                Source::Pwl(vec![(0., 0.), (4. * h, 4. * slope)]),
            );
        }
        b.add_osdi_instance("capacitor", &[], &[], &[], &[p, n], 27.)
            .unwrap();
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: h,
            max_step: h,
            tral: incremental.map(|enable_incremental_scatter| TralConfig {
                rho_v: 1.5 * dv,
                enable_incremental_scatter,
                ..Default::default()
            }),
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build().unwrap(), config, vec![], true).unwrap();
        // On the second step each terminal is in range of its anchor, but
        // the voltage across the capacitor has changed by twice that amount.
        for step in 1..=3 {
            sim.step(4. * h).unwrap();
            let q = 2f64.powi(-12) * (2. * dv * f64::from(step)).powi(2);
            assert_eq!(
                sim.accepted_charge()[p.0],
                q,
                "step {step}, scatter {incremental:?}"
            );
            assert_eq!(sim.accepted_charge()[n.0], -q);
        }
    }
}

#[test]
fn gear_lte_retry_refreshes_affine_charge() -> Result<()> {
    let so = quadratic_capacitor("gear_retry");
    let run = |osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(&so)? };
        let gate = b.node("gate");
        let h = 1e-9;
        let dv = 1e-8;
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.), (256. * h, 256. * dv)]),
        );
        b.add_osdi_instance("capacitor", &[], &[], &[], &[gate, GROUND], 27.)?;
        // A separate current ramp forces the fourth step to retry while
        // the quadratic capacitor is still inside its affine trust region.
        let pad = b.node("pad");
        b.resistor(pad, GROUND, 1e3);
        b.capacitor(pad, GROUND, 1e-12);
        b.smooth_current(GROUND, pad, move |t| {
            let u = (t / h - 3.).max(0.);
            (1e-3 * u * u, 2e-3 * u / h)
        });
        let config = Config {
            method: Method::Gear2,
            initial_step: h,
            max_step: h,
            tral: Some(TralConfig::default()),
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        for _ in 0..3 {
            sim.step(10. * h)?;
        }
        assert!(sim.tral_stats().latent_hits > 0);
        assert_eq!(sim.stats.rejected, 0);
        sim.step(10. * h)?;
        assert!(sim.stats.lte_rejected > 0);
        let v = sim.voltage(gate);
        assert_eq!(sim.accepted_charge()[gate.0], 2f64.powi(-12) * v * v);
        Ok((sim.trajectory_hash, sim.stats.lte_rejected))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn affine_charge_wakes_at_age_radius_and_final_sync() {
    let so = quadratic_capacitor("grounded");
    let dv = 2f64.powi(-13);
    let c = 2f64.powi(-12);
    let h = 2f64.powi(-30);
    for (rho, age, incremental) in [(2. * dv, 64, true), (4. * dv, 2, true), (4. * dv, 2, false)] {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(&so) }.unwrap();
        let p = b.node("p");
        b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (8. * h, 8. * dv)]));
        b.add_osdi_instance("capacitor", &[], &[], &[], &[p, GROUND], 27.)
            .unwrap();
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: h,
            max_step: h,
            tral: Some(TralConfig {
                rho_v: rho,
                max_latent_steps: age,
                enable_incremental_scatter: incremental,
                certify: false,
            }),
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build().unwrap(), config, vec![], true).unwrap();
        let end = 6. * h;
        let mut prev = 0.;
        let mut integrated = 0.;
        for n in 1..=6 {
            sim.step(end).unwrap();
            let v = n as f64 * dv;
            let anchor = match n {
                2 | 3 => dv,
                5 => 4. * dv,
                _ => v,
            };
            let q = sim.accepted_charge()[p.0];
            assert_eq!(q, c * (anchor * anchor + 2. * anchor * (v - anchor)));
            integrated += q - prev;
            prev = q;
        }
        assert_eq!(integrated, c * (6. * dv).powi(2));
        let s = sim.circuit.tral_stats();
        assert!(s.latent_hits > 0 && s.wake_events >= 2);
    }
    // Start just below the quadratic branch. At the first anchor (v=0)
    // the affine q and C both vanish. A raw dormant-to-true charge stencil
    // would reject the fourth step. True q on that stencil is quadratic in
    // time, so its third divided difference is exactly zero.
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(&so) }.unwrap();
    let p = builder.node("p");
    builder.voltage(p, GROUND, Source::Pwl(vec![(0., -dv), (8. * h, 7. * dv)]));
    builder
        .add_osdi_instance("capacitor", &[], &[], &[], &[p, GROUND], 27.)
        .unwrap();
    let config = Config {
        method: Method::SpiceTrap,
        // Place the first anchor at v=0 while keeping adaptive LTE active.
        min_step: h,
        initial_step: h,
        max_step: h,
        tral: Some(TralConfig {
            max_latent_steps: 2,
            ..Default::default()
        }),
        ..Default::default()
    };
    let mut sim = Simulator::new(builder.build().unwrap(), config, vec![], true).unwrap();
    sim.advance(4. * h).unwrap();
    assert_eq!(sim.stats.accepted, 4);
    assert_eq!(sim.stats.rejected, 0);
    assert_eq!(sim.accepted_charge()[p.0], 9. * c * dv * dv);
}

fn check_charge() {
    let d = deck("psp103_inv_tran");
    let mut sim = simulator(&d, true);
    let initial = sim.accepted_charge().to_vec();
    let mut integral = vec![0.; initial.len()];
    let mut worst = 0f64;
    let stop = d.tran.unwrap().1;
    while sim.time < stop {
        let previous = sim.accepted_qdot().to_vec();
        let (s, _) = sim.step(stop).unwrap();
        for (i, total) in integral.iter_mut().enumerate() {
            let current = sim.accepted_qdot()[i];
            let rate = if s.method == Method::BackwardEuler {
                current
            } else {
                0.5 * (current + previous[i])
            };
            *total += (s.end - s.start) * rate;
            let delta = sim.accepted_charge()[i] - initial[i];
            let defect = (delta - *total).abs();
            assert!(defect <= 1e-15 + 1e-3 * delta.abs().max(total.abs()));
            worst = worst.max(defect);
        }
    }
    let truth = sim.circuit.charges_at(stop, &sim.x).unwrap();
    assert_eq!(truth, sim.accepted_charge());
    assert!(sim.circuit.tral_stats().wake_events > 0);
    println!(
        "PSP inverter worst integrated charge defect {:.12} fC",
        worst * 1e15
    );
}

fn replay(d: &SpiceDeck, depth: usize, workers: usize) -> (u64, u64) {
    use zams_solve::{api::*, benchmarks::VpiSolverAdapter};
    let mut builder = unsafe { d.circuit_builder() }.unwrap();
    let out = builder.node("n1");
    let rail = builder.node("vdd");
    let mut driver = SsL2e::new(rail, out, GROUND, 1200., Coupling::Pin4);
    driver.drive(0., Logic::Z, 6, 6);
    builder.l2e(driver);
    let guard = SsE2l::new(
        out,
        Threshold::Absolute {
            low: 0.45,
            high: 0.75,
        },
        1,
        1,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    );
    let cfg = Config {
        osdi_workers: workers,
        tral: Some(TralConfig::default()),
        ..d.transient_config().unwrap()
    };
    let sim = Simulator::new(builder.build().unwrap(), cfg, vec![guard], true).unwrap();
    let mut bridge = AnalogSolverBridge::new(sim, 1e-12, 1024).unwrap();
    bridge.bind_input(0, 0).unwrap();
    bridge.set_speculation_depth(depth);
    assert_eq!(bridge.speculation_depth(), depth);
    let mut a = VpiSolverAdapter::new(bridge, [1]);
    let t = PhysTime::at(SvTick(260));
    let end = PhysTime::at(SvTick(900));
    let events = a.step_to(t).unwrap();
    assert!(!events.is_empty());
    a.seal_at(SvTick(260), t).unwrap();
    a.bridge_mut().certify(t, end, 0, &[99]).unwrap();
    assert!(a.bridge().simulator().time > 260e-12);
    a.bridge_mut().invalidate(1, &[0]).unwrap();
    a.put_digital(
        t,
        &[BoundaryChange {
            slot: 0,
            value: AmsValue::scalar_1(),
            strength: vec![(6, 6)],
            forced_bits: vec![],
        }],
    )
    .unwrap();
    a.step_to(end).unwrap();
    a.seal_at(SvTick(900), end).unwrap();
    let b = a.bridge();
    assert!(b.metrics().rollback_count > 0 && b.metrics().d2a_changes > 0);
    assert!(
        b.simulator().stats.lte_rejected > 0 && b.simulator().circuit.tral_stats().latent_hits > 0
    );
    let pair = (b.committed_trajectory_hash(), b.event_hash());
    println!(
        "128 MOS depth={depth} workers={workers} trajectory={:016x} events={:016x}",
        pair.0, pair.1
    );
    pair
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn gate2_charge_and_rollback() {
    let _lock = BENCH.lock().unwrap_or_else(|e| e.into_inner());
    check_charge();
    let chain = source("psp103_1kmos_chain")
        .lines()
        .filter(|line| {
            let name = line.split_whitespace().next().unwrap_or("");
            ["Nmp", "Nmn", "C"]
                .iter()
                .find_map(|p| name.strip_prefix(p)?.parse::<usize>().ok())
                .is_none_or(|i| i < 64)
        })
        .collect::<Vec<_>>()
        .join("\n");
    let d = parse_spice_str(&chain, None).unwrap();
    assert_eq!(
        d.elements()
            .iter()
            .filter(|e| matches!(e.kind, 'm' | 'n'))
            .count(),
        128
    );
    let mut reference = None;
    for workers in [1, 4] {
        for depth in [1, 8, 64] {
            let hashes = replay(&d, depth, workers);
            assert_eq!(*reference.get_or_insert(hashes), hashes);
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn gate3_ring11() {
    let _lock = BENCH.lock().unwrap_or_else(|e| e.into_inner());
    let d = deck("psp103_ring11_tt_27c");
    let g = golden("psp103_ring11_pvt");
    let target = g["pvt_matrix"]
        .array()
        .iter()
        .find(|p| p["corner"].string() == "tt" && p["temperature_c"].number() == 27.)
        .unwrap()["f_osc_hz_reltol_1e4"]
        .number();
    let mut off_times = [0.; 3];
    let mut on_times = [0.; 3];
    for (off_wall, on_wall) in off_times.iter_mut().zip(&mut on_times) {
        for (on, result) in [(false, off_wall), (true, on_wall)] {
            let start = Instant::now();
            let mut sim = simulator(&d, on);
            let node = sim.circuit.node("n0").unwrap();
            let mut edges = Edges::default();
            let stop = d.tran.unwrap().1;
            while sim.time < stop {
                edges.observe(&sim.step(stop).unwrap().0, node);
            }
            let wall = start.elapsed().as_secs_f64();
            *result = wall;
            let hz = (edges.rise.len() - 3) as f64 / (edges.rise.last().unwrap() - edges.rise[2]);
            let ppm = 1e6 * (hz / target - 1.);
            println!("Ring11 TRAL={on} wall={wall:.9}s frequency={hz:.6}Hz golden={target:.6}Hz error={ppm:.6}ppm");
            assert!(ppm.abs() <= 2000.);
        }
    }
    let ratio = median(on_times) / median(off_times);
    println!("Ring11 median ratio {ratio:.9}");
    assert!(ratio <= 1.05);
}

struct ScalingRun {
    #[cfg(target_os = "linux")]
    build_dc_s: f64,
    #[cfg(target_os = "linux")]
    peak_kib: u64,
    trajectory: u64,
    wall_s: f64,
    crossing_s: f64,
    delay_s: f64,
    end_v: Vec<f64>,
    waveform: Vec<f64>,
}

fn scaling_run(
    deck: &SpiceDeck,
    stages: usize,
    workers: usize,
    tral: bool,
    sparse_lu_mode: SparseLuMode,
    mut observe: impl FnMut(f64, &[f64]),
) -> ScalingRun {
    const STOP: f64 = 1e-9;
    const SAMPLES: usize = 200;
    let mut config = Config {
        sparse_lu_mode,
        osdi_workers: workers,
        tral: tral.then(TralConfig::default),
        ..deck.transient_config().unwrap()
    };
    if stages == 12500 {
        // The 25k full-factor reference hits the Newton limit with the
        // archived 0.2 ps startup. Both modes use the same 2 ps first step.
        config.initial_step = 2e-12;
    }
    assert_eq!(config.method, Method::SpiceTrap);
    let start = Instant::now();
    let mut sim = Simulator::new(
        unsafe { deck.build_circuit() }.unwrap(),
        config,
        vec![],
        true,
    )
    .unwrap();
    let build_dc_s = start.elapsed().as_secs_f64();
    observe(sim.time, &sim.x);
    let dc = sim.circuit.dc_stats();
    println!("build+DC={build_dc_s:.6}s winner={:?}", dc.portfolio_index);
    for (index, stats) in dc
        .candidates
        .iter()
        .enumerate()
        .filter(|(_, s)| s.attempts > 0)
    {
        println!("candidate {index}: {stats:?}");
    }
    let input = sim.circuit.node("n0").unwrap();
    // The launch edge reaches n10 during the profile's 1 ns window.
    let tap = sim.circuit.node("n10").unwrap();
    let nodes: Vec<_> = (0..=stages)
        .map(|i| sim.circuit.node(&format!("n{i}")).unwrap())
        .collect();
    let (mut launch, mut arrival) = (Edges::default(), Edges::default());
    let mut waveform = Vec::with_capacity(SAMPLES);
    let before = sim.tral_stats();
    let timing = sim.circuit.newton_timing();
    let (factors, refactors) = sim.circuit.sparse_calls();
    let start = Instant::now();
    while sim.time < STOP {
        let (step, _) = sim.step(STOP).unwrap_or_else(|e| {
            panic!(
                "{sparse_lu_mode:?} at t={:.12e} after {} accepts and {} rejects: {e:?}",
                sim.time, sim.stats.accepted, sim.stats.rejected
            )
        });
        observe(step.middle, &step.stage);
        observe(step.end, &step.last);
        launch.observe(&step, input);
        arrival.observe(&step, tap);
        while waveform.len() < SAMPLES {
            let time = STOP * ((waveform.len() + 1) as f64 / SAMPLES as f64);
            if time > step.end {
                break;
            }
            waveform.push(step.node_at(tap, (time - step.start) / (step.end - step.start)));
        }
    }
    let wall_s = start.elapsed().as_secs_f64();
    assert_eq!(waveform.len(), SAMPLES);
    let [crossing_s] = arrival.rise[..] else {
        panic!("expected a single n10 rising edge")
    };
    let [launch_s] = launch.rise[..] else {
        panic!("expected a single launch edge")
    };
    let delay_s = crossing_s - launch_s;
    assert!(delay_s > 0.);
    // Counters and wall time both cover only the 1 ns transient.
    let after_timing = sim.circuit.newton_timing();
    let lu_time = (after_timing.lu_factor_time - timing.lu_factor_time)
        + (after_timing.lu_refactor_time - timing.lu_refactor_time);
    let (after_factors, after_refactors) = sim.circuit.sparse_calls();
    println!(
        "numeric LU {lu_time:?}, {} full factors, {} refactors",
        after_factors - factors,
        after_refactors - refactors
    );
    let stats = if tral {
        let after = sim.tral_stats();
        TralStats {
            active_evals: after.active_evals - before.active_evals,
            total_device_evals: after.total_device_evals - before.total_device_evals,
            latent_hits: after.latent_hits - before.latent_hits,
            wake_events: after.wake_events - before.wake_events,
            certify_evals: after.certify_evals - before.certify_evals,
            defect_wakes: after.defect_wakes - before.defect_wakes,
        }
    } else {
        // Without TRAL every native assembly pass evaluates every MOS.
        let passes = (after_timing.osdi_newton_evals - timing.osdi_newton_evals)
            + (after_timing.osdi_residual_evals - timing.osdi_residual_evals);
        TralStats {
            total_device_evals: passes * (2 * stages) as u64,
            active_evals: passes * (2 * stages) as u64,
            ..Default::default()
        }
    };
    #[cfg(target_os = "linux")]
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    #[cfg(target_os = "linux")]
    let hwm = status
        .lines()
        .find_map(|s| s.strip_prefix("VmHWM:"))
        .unwrap()
        .trim();
    #[cfg(not(target_os = "linux"))]
    let hwm = "unavailable";
    println!("{} MOS {workers}T {sparse_lu_mode:?} TRAL={tral} transient={wall_s:.9}s n10_cross={crossing_s:.12e}s delay={delay_s:.12e}s n{stages}={:.12e}V process_VmHWM={hwm}", 2*stages, sim.voltage(nodes[stages]));
    assert_eq!(
        stats.total_device_evals,
        stats.active_evals + stats.latent_hits
    );
    assert!(stats.active_evals > 0);
    if tral {
        assert!(stats.latent_hits > 0 && stats.wake_events > 0);
    }
    println!(
        "skip={:.9}% {stats:?}",
        100. * stats.latent_hits as f64 / stats.total_device_evals as f64
    );
    ScalingRun {
        #[cfg(target_os = "linux")]
        build_dc_s,
        #[cfg(target_os = "linux")]
        peak_kib: hwm.strip_suffix(" kB").unwrap().parse().unwrap(),
        trajectory: sim.trajectory_hash,
        wall_s,
        crossing_s,
        delay_s,
        end_v: nodes.iter().map(|&n| sim.voltage(n)).collect(),
        waveform,
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn gate_10k_mos_scaling() {
    let _lock = BENCH.lock().unwrap_or_else(|e| e.into_inner());
    let deck = psp_chain::chain(5000);
    assert_eq!(
        deck.elements()
            .iter()
            .filter(|e| matches!(e.kind, 'n' | 'm'))
            .count(),
        10_000
    );
    // Alternate order and take three-run medians, as in the 1k gate.
    let mut runs = [Vec::new(), Vec::new()];
    for round in 0..3 {
        for i in [round % 2, 1 - round % 2] {
            runs[i].push(scaling_run(
                &deck,
                5000,
                1,
                i == 0,
                SparseLuMode::FullFactorPerStage,
                |_, _| (),
            ));
        }
    }
    let [on, off] = runs.each_mut().map(|r| {
        r.sort_by(|a, b| a.wall_s.total_cmp(&b.wall_s));
        &r[1]
    });
    let four = scaling_run(
        &deck,
        5000,
        4,
        true,
        SparseLuMode::FullFactorPerStage,
        |_, _| (),
    );
    assert_eq!(four.crossing_s.to_bits(), on.crossing_s.to_bits());
    assert_eq!(four.delay_s.to_bits(), on.delay_s.to_bits());
    assert!(four
        .end_v
        .iter()
        .zip(&on.end_v)
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    let delay_error = (on.delay_s / off.delay_s - 1.).abs();
    let voltage_error = on
        .waveform
        .iter()
        .zip(&off.waveform)
        .chain(on.end_v.iter().zip(&off.end_v))
        .map(|(a, b)| (a - b).abs() / 1.2)
        .fold(0., f64::max);
    let speedup = off.wall_s / on.wall_s;
    println!("4T bit-identical final voltages and crossing; 1T median on={:.9}s off={:.9}s speedup={speedup:.9}x delay_error={:.9}% peak_voltage_error={:.9}% of 1.2 V", on.wall_s, off.wall_s, 100.*delay_error, 100.*voltage_error);
    assert!(delay_error <= 0.005 && voltage_error <= 0.005);
    assert!(speedup >= 2.5);
}

#[cfg(target_os = "linux")]
#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn gate_10k_mos_dc_workers() {
    use std::fs::{self, File};
    use std::io::{BufWriter, Write};
    const WORKERS: &str = "ZAMS_TEST_10K_DC_WORKERS";
    const TRACE: &str = "ZAMS_TEST_10K_DC_TRACE";

    if let Ok(workers) = std::env::var(WORKERS) {
        let mut trace = BufWriter::new(File::create_new(std::env::var_os(TRACE).unwrap()).unwrap());
        let run = scaling_run(
            &psp_chain::chain(5000),
            5000,
            workers.parse().unwrap(),
            true,
            SparseLuMode::FullFactorPerStage,
            |time, state| {
                for value in std::iter::once(&time).chain(state) {
                    trace.write_all(&value.to_le_bytes()).unwrap();
                }
            },
        );
        trace.flush().unwrap();
        println!("DC_GATE {} {}", run.build_dc_s, run.peak_kib);
        return;
    }

    // VmHWM is a process lifetime peak. Compare trace bytes in the parent so
    // retaining the reference trajectory doesn't affect any child's measurement.
    let _lock = BENCH.lock().unwrap_or_else(|e| e.into_inner());
    let trace_path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("10k-dc-{}.trace", std::process::id()));
    let mut reference = None;
    for workers in [1, 4, 20] {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "kt6_tral_exact::gate_10k_mos_dc_workers",
                "--ignored",
                "--nocapture",
            ])
            .env(WORKERS, workers.to_string())
            .env(TRACE, &trace_path)
            .output()
            .unwrap();
        let trace = fs::read(&trace_path);
        if trace.is_ok() {
            fs::remove_file(&trace_path).unwrap();
        }
        let stdout = String::from_utf8(output.stdout).unwrap();
        print!("{stdout}");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let (seconds, kib) = stdout
            .lines()
            .find_map(|s| s.strip_prefix("DC_GATE "))
            .unwrap()
            .split_once(' ')
            .unwrap();
        let seconds: f64 = seconds.parse().unwrap();
        let kib: u64 = kib.parse().unwrap();
        let trace = trace.unwrap();
        if workers == 1 {
            reference = Some((seconds, kib, trace));
            continue;
        }
        let (serial_s, serial_kib, serial_trace) = reference.as_ref().unwrap();
        assert!(
            trace == *serial_trace,
            "{workers}T OP or trajectory differs"
        );
        assert!(
            10 * kib <= 13 * *serial_kib,
            "{workers}T VmHWM {kib} vs {serial_kib} KiB"
        );
        if workers == 4 {
            assert!(
                seconds <= 15. && seconds <= 1.25 * *serial_s,
                "4T build+DC {seconds} vs 1T {serial_s} seconds"
            );
        }
    }
}

#[test]
#[ignore = "release 1T benchmark requiring third_party/osdi"]
fn cross_stage_10k_mos() {
    compare_lu_modes(5000);
}

#[test]
#[ignore = "release 1T benchmark requiring third_party/osdi"]
fn cross_stage_25k_mos() {
    compare_lu_modes(12500);
}

fn compare_lu_modes(stages: usize) {
    let _lock = BENCH.lock().unwrap_or_else(|e| e.into_inner());
    let deck = psp_chain::chain(stages);
    let mut times = [[0.; 3]; 2];
    let mut reference = None;
    let [full_times, cross_times] = &mut times;
    for (round, (full, cross)) in full_times.iter_mut().zip(cross_times).enumerate() {
        let mut pair = [
            (SparseLuMode::FullFactorPerStage, full),
            (SparseLuMode::CrossStageRefactor, cross),
        ];
        if round % 2 == 1 {
            pair.reverse();
        }
        for (mode, time) in pair {
            let run = scaling_run(&deck, stages, 1, true, mode, |_, _| ());
            assert_eq!(*reference.get_or_insert(run.trajectory), run.trajectory);
            *time = run.wall_s;
        }
    }
    let [full, cross] = times.map(median);
    println!(
        "{} MOS 1T median full={full:.6}s cross={cross:.6}s speedup={:.4}x",
        stages * 2,
        full / cross
    );
    assert!(cross < full);
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn psp_common_mode_droop() {
    let base = osdi_dir::osdi_dir();
    let net = format!(
        "Common-mode droop\n.include {}\npre_osdi {}\nVdd vdd 0 PWL(0 1 32n 0.92)\nVds d vdd -0.125\nVgs g vdd -0.75\nM1 d g vdd vdd sg13g2_lv_pmos_psp w=1u l=0.13u\n.tran 1n 32n\n.end",
        base.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod").display(),
        base.join("osdi/psp103.osdi").display()
    );
    let deck = parse_spice_str(&net, None).unwrap();
    let mut cfg = deck.transient_config().unwrap();
    cfg.initial_step = 1e-9;
    cfg.max_step = 1e-9;
    cfg.adaptive = false;
    cfg.method = Method::BackwardEuler;
    cfg.tral = Some(TralConfig::default());
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    let rail = circuit.node("vdd").unwrap();
    let mut sim = Simulator::new(circuit, cfg, vec![], true).unwrap();
    let before = sim.tral_stats();
    sim.advance(32e-9).unwrap();
    assert!((sim.voltage(rail) - 0.92).abs() < 1e-14);
    let after = sim.tral_stats();
    let hits = after.latent_hits - before.latent_hits;
    let total = after.total_device_evals - before.total_device_evals;
    println!("PSP103 80 mV droop: {hits}/{total} latent hits");
    assert!(100 * hits >= 82 * total && total > 0);
}

#[test]
#[ignore = "requires third_party/osdi PSP103 toolchain"]
fn disk_restart_with_latent_native_anchors() {
    let d = deck("psp103_inv_tran");
    let mut sim = simulator(&d, true);
    let mut restored = simulator(&d, true);
    let stop = d.tran.unwrap().1;
    while sim.time < 0.32 * stop {
        sim.step(stop).unwrap();
    }
    assert!(sim.tral_stats().latent_hits > 0);
    let mut image = Vec::new();
    sim.save_analog(&mut image).unwrap();
    restored.restart_analog(image.as_slice()).unwrap();
    while sim.time < stop {
        sim.step(stop).unwrap();
        restored.step(stop).unwrap();
        assert_eq!(sim.trajectory_hash, restored.trajectory_hash);
        assert_eq!(sim.tral_stats(), restored.tral_stats());
    }
}

fn state_bits(s: &Simulator) -> Vec<u64> {
    s.x.iter()
        .chain(s.accepted_charge().iter())
        .map(|v| v.to_bits())
        .collect()
}

#[test]
fn portable_checkpoint_preserves_a_hundred_four_terminal_anchors() -> Result<()> {
    let so = compile_capacitor(
        "dense",
        br#"
#define MODEL_NAME "cap4"
#define N 4
#define T 4
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"
static char *node_names[]={"a","b","c","d"};
static OsdiParamOpvar params[]={PARAM("q",PARA_KIND_OPVAR,PARA_TY_REAL)};
static void *access_param(void *i,void *m,uint32_t id,uint32_t flags){return &((Instance*)i)->op;}
static void configure(Model *m,OsdiInitInfo *out){}
static void initialize(Instance *i,Model *m){}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *s){
    for(int p=0;p<N;p++) for(int q=p+1;q<N;q++){
        double v=s->prev_solve[i->mapping[p]]-s->prev_solve[i->mapping[q]];
        branch(i->q,i->c,p,q,1e-15*v+1e-16*v*v,1e-15+2e-16*v);
    }
    return 0;
}
#include "descriptor.h"
"#,
    );
    let run = |workers, tral| -> Result<_> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(&so)? };
        let vin = b.node("vin");
        b.voltage(vin, GROUND, Source::Pwl(vec![(0., 0.), (10e-9, 1.)]));
        for k in 0..100 {
            let nodes = [0, 1, 2].map(|j| b.node(&format!("n{k}_{j}")));
            for &x in &nodes {
                b.resistor(x, GROUND, 1e3);
            }
            b.resistor(vin, nodes[0], 1e3);
            b.add_osdi_instance(
                "cap4",
                &[],
                &[],
                &[],
                &[nodes[0], nodes[1], nodes[2], GROUND],
                27.,
            )?;
        }
        let cfg = Config {
            osdi_workers: workers,
            method: Method::SpiceTrap,
            adaptive: false,
            initial_step: 1e-9,
            max_step: 1e-9,
            tral: Some(tral),
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        sim.step(1e-9)?;
        assert_eq!(sim.time, 1e-9);
        let cp = sim.checkpoint(&[])?;
        eprintln!(
            "{workers}T with 100 four-terminal devices: {} bytes",
            cp.size_bytes()
        );
        assert!(cp.size_bytes() < 70 * 1024);
        let mut replay = sim.worker_clone(&cp)?;
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        let mut restart = sim.worker_clone(&cp)?;
        restart.restart_analog(disk.as_slice())?;
        let mut trace = vec![];
        while sim.time < 8e-9 {
            sim.step(8e-9)?;
            replay.step(8e-9)?;
            restart.step(8e-9)?;
            assert_eq!(state_bits(&sim), state_bits(&replay));
            assert_eq!(state_bits(&sim), state_bits(&restart));
            assert_eq!(sim.trajectory_hash, replay.trajectory_hash);
            trace.push((sim.time.to_bits(), state_bits(&sim)));
        }
        if tral.rho_v > 0.05 {
            assert!(replay.tral_stats().latent_hits > 0 && replay.tral_stats().wake_events > 0);
        }
        Ok(trace)
    };
    // Also allow several latent steps, so losing the anchors on restore
    // would change the very next charge and the subsequent wake schedule.
    for tral in [
        TralConfig::default(),
        TralConfig {
            rho_v: 0.12,
            ..Default::default()
        },
    ] {
        assert_eq!(run(1, tral)?, run(20, tral)?);
    }
    Ok(())
}

#[test]
fn portable_checkpoint_psp100() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    let inputs = [
        "osdi/psp103.osdi",
        "oracle/decks/psp103_1kmos_chain.sp",
        "oracle/models/ihp_sg13g2_lv_flat_tt.mod",
    ];
    tier2::check_bundle(&root, &inputs);
    if !inputs.iter().all(|p| root.join(p).is_file()) {
        return Ok(());
    }
    // Keep the first 50 complementary pairs and the original transient card.
    let src = source("psp103_1kmos_chain");
    let (head, tail) = src.split_once("Nmp50 ").unwrap();
    let (_, control) = tail.split_once(".control").unwrap();
    let deck = parse_spice_str(
        &format!("{head}.control{control}"),
        Some(&root.join("oracle/decks")),
    )?;
    assert_eq!(
        deck.elements().iter().filter(|e| e.kind == 'n').count(),
        100
    );
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            tral: Some(TralConfig::default()),
            ..deck.transient_config()?
        };
        let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)?;
        let mut trace = vec![];
        for t in [1e-12, 125e-12, 240e-12, 500e-12, 900e-12] {
            sim.advance(t)?;
            let cp = sim.checkpoint(&[])?;
            eprintln!("100 PSP103 devices at {t} s: {} bytes", cp.size_bytes());
            assert!(cp.size_bytes() < 100 * 1024);
            let mut replay = sim.worker_clone(&cp)?;
            for _ in 0..5 {
                sim.step(1e-9)?;
                replay.step(1e-9)?;
                assert_eq!(sim.trajectory_hash, replay.trajectory_hash);
                let state = state_bits(&sim);
                assert_eq!(state, state_bits(&replay));
                trace.extend(state);
                trace.push(sim.trajectory_hash);
            }
        }
        Ok(trace)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn psp_inverter_uses_chord_checks_and_replays_the_edge() -> Result<()> {
    if osdi_dir::configured_dir().is_none() && !osdi_dir::osdi_dir().exists() {
        return Ok(());
    }
    let d = deck("psp103_inv_tran");
    let run = |workers| -> Result<_> {
        let c = unsafe { d.build_circuit()? };
        let out = c.node("out").unwrap();
        let mut config = d.transient_config()?;
        config.max_step = 0.25e-12;
        config.osdi_workers = workers;
        config.tral = Some(TralConfig::default());
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.advance(90e-12)?;
        assert!(sim.voltage(out) > 1.1);
        assert!(sim.tral_stats().latent_hits > 0);
        let saved = sim.snapshot()?;
        let edge = |s: &mut Simulator| -> Result<_> {
            let before = s.circuit.newton_timing();
            let mut bits = Vec::new();
            while s.time < 250e-12 {
                let (step, _) = s.step(250e-12)?;
                bits.push(step.end.to_bits());
                bits.extend(
                    step.last
                        .iter()
                        .chain(s.accepted_charge())
                        .map(|v| v.to_bits()),
                );
            }
            assert!(s.voltage(out) < 0.1);
            assert!(s.circuit.newton_timing().chord_solves > before.chord_solves);
            Ok(bits)
        };
        let bits = edge(&mut sim)?;
        sim.restore(&saved)?;
        assert!(bits == edge(&mut sim)?);
        Ok(bits)
    };
    assert!(run(1)? == run(20)?);
    Ok(())
}
