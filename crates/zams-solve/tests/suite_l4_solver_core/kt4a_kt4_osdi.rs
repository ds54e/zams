#[path = "../support/archived_deck.rs"]
mod archived_deck;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/tier2.rs"]
mod tier2;
use osdi_dir::osdi_dir;
use std::path::PathBuf;
use zams_solve::*;

fn oracle() -> PathBuf {
    static CHECK: std::sync::Once = std::sync::Once::new();
    CHECK.call_once(|| {
        tier2::check_bundle(
            &osdi_dir(),
            &[
                "osdi/psp103.osdi",
                "oracle/models/ihp_sg13g2_lv_flat_tt.mod",
                "oracle/osdi/mos1_smoke.osdi",
                "oracle/osdi/diode_lim.osdi",
                "oracle/decks/mos1_inv_tran.sp",
                "oracle/decks/psp103_inv_tran.sp",
                "oracle/decks/psp103_ring11_tt_27c.sp",
                "oracle/decks/diode_lim_tran.sp",
            ],
        );
    });
    osdi_dir().join("oracle")
}
fn deck(name: &str) -> SpiceDeck {
    let path = oracle().join("decks").join(format!("{name}.sp"));
    parse_spice_str(&archived_deck::read_deck(&path), path.parent()).unwrap()
}
fn simulator(d: &SpiceDeck) -> Simulator {
    Simulator::new(
        unsafe { d.build_circuit() }.unwrap(),
        d.transient_config().unwrap(),
        vec![],
        true,
    )
    .unwrap()
}
#[test]
fn sg13g2_four_providers_bind_aliases_and_replay_in_deck_order() -> Result<()> {
    let dir = osdi_dir().join("osdi");
    let paths =
        ["psp103", "r3_cmc", "mosvar", "vbic_1p3"].map(|file| dir.join(format!("{file}.osdi")));
    if let Some(missing) = paths.iter().find(|p| !p.is_file()) {
        eprintln!("Skipping mixed SG13G2 test, missing {}", missing.display());
        return Ok(());
    }
    let mut deck = parse_spice_str(
        "mixed OSDI
Vd d 0 1
Vg g 0 0.8
.model mn PsP103 type=1
.model rr R3_CMC rsh=100
.model var MOSVAR
.model q1 vbic type=1
N1 d g 0 0 mn w=1u l=340n nf=1
N2 d 0 0 0 rr w=1u l=2u dtemp=2
N3 d 0 0 var w=4u l=600n trise=2
N4 d g 0 0 q1 dtemp=2",
        None,
    )?;
    let mut cache = DeckModelCache::default();
    let mut reference = None;
    deck.libraries.extend(paths);
    for _ in 0..2 {
        // SAFETY: The configured bundle supplies trusted OpenVAF libraries.
        let builder = unsafe { deck.circuit_builder_cached(&mut cache)? };
        let c = builder.build()?;
        for (i, name) in ["PSP103VA", "r3_cmc", "mosvar", "vbic13_4t"]
            .into_iter()
            .enumerate()
        {
            let info = c.osdi_model_info(i).unwrap();
            assert_eq!(info.name, name);
            assert_eq!(info.version, zams_osdi::AbiVersion::V0_4);
        }
        for workers in [1, 4, 8] {
            let worker = c.worker_clone()?;
            worker.set_osdi_workers(workers);
            let bias = worker.dc(0., &linear::Backend::Sparse)?;
            assert!(bias[worker.branch("vd").unwrap().0] < -1e-6);
            assert!(bias.iter().all(|v| v.is_finite()));
            let bits: Vec<_> = bias.into_iter().map(f64::to_bits).collect();
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        deck.libraries.reverse();
    }
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_psp103_inverter_valgrind_target() {
    let d = deck("psp103_inv_tran");
    let mut s = simulator(&d);
    s.advance(d.tran.unwrap().1).unwrap();
    assert!(s.voltage(s.circuit.node("out").unwrap()) < 0.6);
}

fn crossings(v0: f64, v1: f64, t0: f64, t1: f64, rise: &mut Vec<f64>, fall: &mut Vec<f64>) {
    let out = if v0 < 0.6 && v1 >= 0.6 {
        rise
    } else if v0 > 0.6 && v1 <= 0.6 {
        fall
    } else {
        return;
    };
    out.push(t0 + (t1 - t0) * (0.6 - v0) / (v1 - v0));
}
// Keep complete inverter stages from the archived 500-stage deck.
fn shortened_chain(stages: usize, stop: f64) -> SpiceDeck {
    let path = oracle().join("decks/psp103_1kmos_chain.sp");
    let source = archived_deck::read_deck(&path);
    let lines = source
        .lines()
        .filter(|line| {
            let name = line.split_whitespace().next().unwrap_or("");
            let stage = ["Nmp", "Nmn", "C"]
                .iter()
                .find_map(|prefix| name.strip_prefix(prefix)?.parse::<usize>().ok());
            stage.is_none_or(|n| n < stages)
        })
        .collect::<Vec<_>>()
        .join("\n");
    let mut d = parse_spice_str(&lines, path.parent()).unwrap();
    d.tran.as_mut().unwrap().1 = stop;
    d
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4_psp103_128mos_parallel_parity_valgrind_target() {
    use zams_solve::{api::*, benchmarks::VpiSolverAdapter};
    let d = shortened_chain(64, 200e-12);
    let run = |workers| {
        let mut config = d.transient_config().unwrap();
        config.method = Method::TrBdf2;
        config.osdi_workers = workers;
        let c = unsafe { d.build_circuit() }.unwrap();
        let guard = SsE2l::new(
            c.node("n1").unwrap(),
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
        let sim = Simulator::new(c, config, vec![guard], true).unwrap();
        let bridge = AnalogSolverBridge::new(sim, 1e-12, 1024).unwrap();
        let mut adapter = VpiSolverAdapter::new(bridge, [1]);
        let end = PhysTime::at(SvTick(200));
        let events = adapter.step_to(end).unwrap();
        assert!(!events.is_empty());
        adapter.seal_at(SvTick(200), end).unwrap();
        let bridge = adapter.bridge();
        assert_eq!(event_log_hash(&events), bridge.event_hash());
        (bridge.committed_trajectory_hash(), bridge.event_hash())
    };
    assert_eq!(run(1), run(4));
}

fn live_klu_time(path: &std::path::Path) -> f64 {
    let start = std::time::Instant::now();
    let result = std::process::Command::new(oracle().join("../local/bin/ngspice"))
        .arg("-b")
        .arg(path)
        .output()
        .unwrap();
    let wall = start.elapsed().as_secs_f64();
    let stdout = String::from_utf8_lossy(&result.stdout);
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        result.status.success()
            && stdout.contains("Using KLU as Direct Linear Solver")
            && stdout.contains("No. of Data Rows")
            && !stderr.contains("aborted"),
        "ngspice KLU transient failed: {stdout} {stderr}"
    );
    for line in stdout.lines().filter(|line| {
        [
            "Accepted timepoints =",
            "Rejected timepoints =",
            "Transient iterations =",
        ]
        .iter()
        .any(|key| line.starts_with(key))
    }) {
        println!("live KLU {line}");
    }
    wall
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4_psp103_1kmos_chain_benchmark() {
    let g = golden("psp103_1kmos_bench");
    let debug = cfg!(debug_assertions);
    let d = if debug {
        shortened_chain(20, 2e-9)
    } else {
        deck("psp103_1kmos_chain")
    };
    let run = |method: Option<Method>, workers: usize| {
        let start = std::time::Instant::now();
        let mut config = d.transient_config().unwrap();
        if let Some(m) = method {
            config.method = m;
        }
        let active_method = config.method;
        config.osdi_workers = workers;
        assert_eq!(config.trtol, None);
        let mut s =
            Simulator::new(unsafe { d.build_circuit() }.unwrap(), config, vec![], true).unwrap();
        let input = s.circuit.node("n0").unwrap();
        let output = s.circuit.node(if debug { "n20" } else { "n500" }).unwrap();
        let (mut ir, mut iff, mut or, mut of) = (vec![], vec![], vec![], vec![]);
        let stop = d.tran.unwrap().1;
        while s.time < stop {
            let (step, _) = s.step(stop).unwrap();
            for (n, r, f) in [(input, &mut ir, &mut iff), (output, &mut or, &mut of)] {
                crossings(step.first[n.0], step.last[n.0], step.start, step.end, r, f);
            }
        }
        let wall = start.elapsed().as_secs_f64();
        let timing = s.circuit.newton_timing();
        let label = if debug {
            format!("20-stage {active_method:?} smoke")
        } else if workers == 1 {
            format!("1k-MOS {active_method:?} 1T")
        } else {
            format!("1k-MOS {active_method:?} 4-worker reference (non-gate)")
        };
        println!("{label} wall={wall:.9}s osdi_workers={workers} accepted={} rejected={} Newton={} avg={:.4} p99={} Newton evals={} residual evals={} eval={:.6}s factor={:.6}s refactor={:.6}s solve={:.6}s",
            s.stats.accepted, s.stats.rejected, timing.newton_iters_total(), timing.newton_iters_avg(), timing.newton_iters_p99(),
            timing.osdi_newton_evals, timing.osdi_residual_evals, timing.osdi_eval_time.as_secs_f64(),
            timing.lu_factor_time.as_secs_f64(), timing.lu_refactor_time.as_secs_f64(), timing.lu_solve_time.as_secs_f64());
        let rise = or[0] - ir[0];
        let fall = if debug { None } else { Some(of[0] - iff[0]) };
        if let Some(fall) = fall {
            for (delay, key) in [(rise, "t_prop_500_rise_s"), (fall, "t_prop_500_fall_s")] {
                let error = delay / g["waveform_reference"][key].number() - 1.;
                println!(
                    "stage-500 {active_method:?} {key}={:.9} ns error={:+.7}%",
                    delay * 1e9,
                    error * 100.
                );
                assert!(error.abs() <= 0.01);
            }
        }
        (
            wall,
            (
                rise.to_bits(),
                fall.map(f64::to_bits),
                s.voltage(output).to_bits(),
            ),
        )
    };
    if debug {
        run(None, 1);
        run(Some(Method::TrBdf2), 1);
        return;
    }
    let source = archived_deck::read_deck(&oracle().join("decks/psp103_1kmos_chain.sp"));
    let klu = source
        .lines()
        .map(|line| {
            if line.starts_with(".option ") {
                format!("{line} klu")
            } else {
                line.into()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("target")
        .join(format!("psp103_klu_{}.sp", std::process::id()));
    std::fs::write(&path, klu + "\n").unwrap();
    let mut xezim = [0.; 3];
    let mut ngspice = [0.; 3];
    let mut reference = None;
    // Apples-to-apples 1T benchmark using the deck's native `.option method=trap`
    // (same 1-stage integration order and tolerances as single-threaded ngspice-47 KLU).
    for i in 0..3 {
        let (wall, bits) = run(None, 1);
        assert_eq!(*reference.get_or_insert(bits), bits);
        xezim[i] = wall;
        ngspice[i] = live_klu_time(&path);
        println!(
            "pair {} Xezim SpiceTrap 1T {:.9}s live ngspice-47 KLU {:.9}s",
            i + 1,
            wall,
            ngspice[i]
        );
    }
    std::fs::remove_file(path).unwrap();
    xezim.sort_by(f64::total_cmp);
    ngspice.sort_by(f64::total_cmp);
    let median = xezim[1];
    let live = ngspice[1];
    let archived = g["t_ngspice_klu_s"].number();
    println!("1T median {median:.9}s live KLU median {live:.9}s live ratio {:.9} archived KLU ratio {:.9} archived SPARSE ratio {:.9}",
        median / live, median / archived, median / g["t_ngspice_baseline_s"].number());
    assert_eq!(Some(run(None, 4).1), reference);
    // Verify 2-stage TrBdf2 (trtol=None -> 1.0) stage-500 propagation delay accuracy <= 1%.
    run(Some(Method::TrBdf2), 4);
    assert!(
        median <= 2. * live && median <= 2. * archived,
        "1T median {median}s, live KLU {live}s, archived KLU {archived}s"
    );
}

#[path = "../support/json.rs"]
mod json;
use json::Json;
fn golden(name: &str) -> Json {
    json::parse(&std::fs::read_to_string(oracle().join(format!("golden/{name}.json"))).unwrap())
}

fn dc_gates(model: &str, corner: &str, temp: i32, data: &Json) -> (f64, f64) {
    let mut worst_v = 0f64;
    let mut worst_i = 0f64;
    for sweep in ["nmos_vgs", "nmos_vds", "pmos_vsg", "inv_vtc", "diode_nmos"] {
        if model == "mos1" && sweep == "diode_nmos" {
            continue;
        }
        let path = oracle().join(format!("decks/{model}_dc_{sweep}.sp"));
        let src =
            archived_deck::read_deck(&path).replace("flat_tt.mod", &format!("flat_{corner}.mod"));
        let mut d = parse_spice_str(&src, path.parent()).unwrap();
        d.options.insert("temp".into(), temp.to_string());
        let dc = d.dc.as_ref().unwrap();
        let g = &data[sweep];
        let c = unsafe { d.build_circuit() }.unwrap();
        let points = c.dc_sweep(dc, &linear::Backend::Auto).unwrap();
        assert_eq!(points.len(), 101);
        for (i, point) in points.iter().enumerate() {
            let x = &point.x;
            assert!(x.iter().all(|v| v.is_finite()));
            let signals: &[(&str, &str, f64)] = match sweep {
                "inv_vtc" => &[("i_vdd_a", "vdd", 1.)],
                "diode_nmos" => &[
                    ("i_dg_a", "vdg", -1.),
                    ("i_s_a", "vs", -1.),
                    ("i_b_a", "vb", -1.),
                ],
                _ => &[
                    ("i_d_a", "vd", -1.),
                    ("i_g_a", "vg", -1.),
                    ("i_s_a", "vs", -1.),
                    ("i_b_a", "vb", -1.),
                ],
            };
            let signal = &dc.source[1..];
            let bias = if sweep == "inv_vtc" {
                "v_in_v"
            } else {
                "bias_v"
            };
            for (node, key) in [(signal, bias), ("out", "v_out_v")] {
                if node == "out" && sweep != "inv_vtc" {
                    continue;
                }
                let expected = g[key].at(i);
                let err = (x[c.node(node).unwrap().0] - expected).abs();
                worst_v = worst_v.max(err);
                assert!(
                    err <= 1e-5,
                    "{model} {corner} {temp} {sweep} {i} voltage error {err:e}"
                );
            }
            for &(key, src, sign) in signals {
                let expected = g[key].at(i);
                let err = (x[c.branch(src).unwrap().0] * sign - expected).abs();
                worst_i = worst_i.max(err);
                assert!(
                    err <= 1e-12 + 0.005 * expected.abs(),
                    "{model} {corner} {temp} {sweep} {i} {key} expected {expected:e} error {err:e}"
                );
            }
        }
    }
    println!("{model} {corner} {temp} DC max V {worst_v:.10e} I {worst_i:.10e}");
    (worst_v, worst_i)
}
fn jacobian(model: &str, separate_series_nodes: bool) {
    let path = oracle().join(format!("decks/{model}_dc_nmos_vgs.sp"));
    let mut src = archived_deck::read_deck(&path);
    if separate_series_nodes {
        src = src.replace("delvto=0", "nrd=1 nrs=1 delvto=0");
    }
    let mut d = parse_spice_str(&src, path.parent()).unwrap();
    if separate_series_nodes {
        // Retain distinct DI and SI rows as well as testing the deck's
        // zero-resistance topology, where both collapse onto external pins.
        for (key, value) in &mut d.models.get_mut("sg13g2_lv_nmos_psp").unwrap().numeric {
            if matches!(key.as_str(), "rsh" | "rshd") {
                *value = 10.;
            }
        }
    }
    d.set_dc_source("vg", 0.8).unwrap();
    let c = unsafe { d.build_circuit() }.unwrap();
    let x = c.dc(0., &linear::Backend::Auto).unwrap();
    let (jf, jq) = c.jacobians(0., &x).unwrap();
    let mut ef = 0f64;
    let mut ef_full = 0f64;
    let mut eq = 0f64;
    let mut noise = std::collections::BTreeMap::new();
    for j in 0..x.len() {
        let is_flow = c.is_osdi_flow_unknown(j);
        let h = 2e-6;
        let mut hi = x.clone();
        let mut lo = x.clone();
        hi[j] += h;
        lo[j] -= h;
        let fhi = c.dc_residual(0., &hi).unwrap();
        let flo = c.dc_residual(0., &lo).unwrap();
        let qhi = c.charges(&hi).unwrap();
        let qlo = c.charges(&lo).unwrap();
        for i in 0..x.len() {
            let f_fd = (fhi[i] - flo[i]) / (2. * h);
            let f_ex = jf.get(i, j);
            let f_err = (f_fd - f_ex).abs() / f_fd.abs().max(f_ex.abs()).max(1e-10);
            assert!(f_err.is_finite());
            ef_full = ef_full.max(f_err);
            if is_flow && f_err > 1e-3 {
                // PSP103_module.include:1947 emits a small-signal correlated white_noise
                // transfer Jacobian wrt flow(NOII) while DC/tran large-signal f_fd == 0.
                assert_eq!(model, "psp103");
                assert_eq!(f_fd, 0.0);
                assert_eq!(c.osdi_node_name(j), Some("flow(NOII)"));
                assert_eq!(x[j], 0.);
                let row = ["DI", "SI"]
                    .into_iter()
                    .find(|name| c.osdi_node(0, name) == Some(Node(i)))
                    .expect("noise transfer must terminate on DI or SI");
                if separate_series_nodes {
                    assert_eq!(c.osdi_node_name(i), Some(row));
                }
                assert!(noise.insert(row, f_ex).is_none());
            } else {
                ef = ef.max(f_err);
            }
            let q_fd = (qhi[i] - qlo[i]) / (2. * h);
            let q_ex = jq.get(i, j);
            let q_err = (q_fd - q_ex).abs() / q_fd.abs().max(q_ex.abs()).max(1e-19);
            assert!(q_err.is_finite());
            eq = eq.max(q_err);
        }
    }
    if model == "psp103" {
        assert_eq!(noise.len(), 2);
        let expected = if separate_series_nodes {
            0.0837074407
        } else {
            0.0836687037
        };
        assert!(noise["DI"] > 0. && noise["SI"] < 0.);
        assert_eq!(noise["DI"], -noise["SI"]);
        assert!((noise["DI"] - expected).abs() <= 1e-5);
        println!(
            "flow(NOII) separate_series_nodes={separate_series_nodes} x=0 FD=0 analytic {noise:?}"
        );
    }
    let flow_noise_entries = noise.len();
    println!(
        "{model} FD Jf_electrical={ef:.8e} Jf_full={ef_full:.8e} (is_flow_noise_entries={flow_noise_entries}) Jq={eq:.8e}"
    );
    assert!(ef <= 1e-3 && eq <= 1e-3);
}

fn inverter(model: &str, method: Method) {
    let trace = if model == "mos1" {
        "mos1_tran"
    } else {
        "psp103_inv_tran"
    };
    if method == Method::TrBdf2 {
        let data = golden(&format!("{trace}_0p5ps"));
        compare_inverter(
            &format!("{model}_inv_tran"),
            method,
            &data["reltol_1e4"],
            2e-3,
        );
        compare_inverter(
            &format!("{model}_inv_tran_0p5ps"),
            method,
            &data["reltol_1e4"],
            50e-6,
        );
    } else {
        compare_inverter(
            &format!("{model}_inv_tran"),
            method,
            &golden(trace)["reltol_1e4"],
            2e-3,
        );
    }
}

fn compare_inverter(name: &str, method: Method, g: &Json, voltage_limit: f64) {
    let d = deck(name);
    let mut config = d.transient_config().unwrap();
    assert_eq!(config.trtol, None);
    config.method = method;
    let mut s =
        Simulator::new(unsafe { d.build_circuit() }.unwrap(), config, vec![], true).unwrap();
    let out = s.circuit.node("out").unwrap();
    let mut index = 0;
    let mut diff = 0f64;
    let mut rise = vec![];
    let mut fall = vec![];
    let input = s.circuit.node("in").unwrap();
    let (mut input_rise, mut input_fall) = (vec![], vec![]);
    let mut balance = 0f64;
    let initial = s.accepted_charge().to_vec();
    let mut integral = vec![0.; initial.len()];
    let mut previous_rate = vec![0.; initial.len()];
    let mut previous_h = 0.;
    let stop = d.tran.unwrap().1;
    while s.time < stop {
        let previous = s.accepted_qdot().to_vec();
        let (step, _) = s.step(stop).unwrap();
        let h = step.end - step.start;
        let mid_flow = if method == Method::TrBdf2 {
            s.circuit.flow(step.time_at(GAMMA), &step.stage).unwrap()
        } else {
            vec![]
        };
        for (i, total) in integral.iter_mut().enumerate() {
            let derivative = match step.method {
                Method::BackwardEuler => s.accepted_qdot()[i],
                Method::SpiceTrap => 0.5 * (previous[i] + s.accepted_qdot()[i]),
                // SpiceTrap can damp ringing with a variable-step BDF2 step.
                // Recover the mean charge rate from the endpoint derivative
                // and the independently integrated preceding interval.
                Method::Gear2 => {
                    assert!(previous_h > 0.);
                    let weight = h / (h + previous_h);
                    (s.accepted_qdot()[i] + weight * previous_rate[i]) / (1. + weight)
                }
                Method::TrBdf2 => {
                    let w = 1. / (2. * (2. - GAMMA));
                    w * (previous[i] - mid_flow[i]) + (1. - 2. * w) * s.accepted_qdot()[i]
                }
                m => panic!("unexpected inverter deck method {m:?}"),
            };
            previous_rate[i] = derivative;
            *total += h * derivative;
            let defect = (s.accepted_charge()[i] - initial[i] - *total).abs();
            assert!(defect.is_finite());
            balance = balance.max(defect);
        }
        previous_h = h;
        crossings(
            step.first[out.0],
            step.last[out.0],
            step.start,
            step.end,
            &mut rise,
            &mut fall,
        );
        crossings(
            step.first[input.0],
            step.last[input.0],
            step.start,
            step.end,
            &mut input_rise,
            &mut input_fall,
        );
        while index < g["time_s"].array().len() && g["time_s"].at(index) <= step.end {
            let u = (g["time_s"].at(index) - step.start) / h;
            let actual = step.node_at(out, u);
            assert!(actual.is_finite());
            let err = actual - g["v_out_v"].at(index);
            diff = diff.max(err.abs());
            index += 1;
        }
    }
    let tf = fall[0] - input_rise[0];
    let tr = rise[0] - input_fall[0];
    println!("{name} {method:?} inverter max {diff:.9e} V fall {:.6} ps rise {:.6} ps charge residual {balance:.8e} C rejected {}",tf*1e12,tr*1e12,s.stats.rejected);
    assert_eq!(index, g["time_s"].array().len());
    assert!(balance <= 1e-15);
    for (measured, k) in [(tf, "t_fall_s"), (tr, "t_rise_s")] {
        assert!((measured - g[k].number()).abs() <= 2e-12f64.max(0.01 * g[k].number()));
    }
    assert!(
        diff <= voltage_limit,
        "{name} {method:?} peak Vout error {diff:.12e} V (limit {voltage_limit:e} V)"
    );
}
#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_mos1_smoke_dc_tran_and_jacobian() {
    let dc = golden("mos1_dc");
    for t in [-40, 27, 125] {
        dc_gates("mos1", "tt", t, &dc["by_temp_c"][&t.to_string()]);
    }
    jacobian("mos1", false);
    inverter("mos1", Method::SpiceTrap);
    rollback("mos1_inv_tran", "out");
}
#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_psp103_dc_tran_jacobian_and_rollback() {
    let g = golden("psp103_dc");
    for t in [-40, 27, 125] {
        dc_gates("psp103", "tt", t, &g["tt_by_temp_c"][&t.to_string()]);
    }
    for c in ["ss", "ff"] {
        dc_gates("psp103", c, 27, &g["corners_27c"][c]);
    }
    inverter("psp103", Method::SpiceTrap);
    rollback("psp103_inv_tran", "out");
    jacobian("psp103", false);
    jacobian("psp103", true);
}
#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4_psp103_ring11_all_9_pvt_and_rollback() {
    let g = golden("psp103_ring11_pvt");
    let mut passed = true;
    for p in g["pvt_matrix"].array() {
        let name = std::path::Path::new(p["deck_path"].string())
            .file_stem()
            .unwrap()
            .to_str()
            .unwrap();
        let d = deck(name);
        for method in [Method::SpiceTrap, Method::TrBdf2] {
            if method == Method::TrBdf2
                && (p["corner"].string() != "tt" || p["temperature_c"].number() != 27.)
            {
                continue;
            }
            let mut s = simulator(&d);
            s.config.method = method;
            assert_eq!(s.config.trtol, None);
            let node = s.circuit.node("n0").unwrap();
            let mut rise = vec![];
            let mut fall = vec![];
            while s.time < d.tran.unwrap().1 {
                let (step, _) = s.step(d.tran.unwrap().1).unwrap();
                crossings(
                    step.first[node.0],
                    step.last[node.0],
                    step.start,
                    step.end,
                    &mut rise,
                    &mut fall,
                );
            }
            let hz = (rise.len() - 3) as f64 / (rise.last().unwrap() - rise[2]);
            let target = p["f_osc_hz_reltol_1e4"].number();
            let ppm = (hz / target - 1.) * 1e6;
            let stats = s.circuit.newton_timing();
            println!(
                "ring {method:?} {} {} {:.9} {:.9} GHz {ppm} ppm {:.4}/{} steps {} rejected {}",
                p["corner"].string(),
                p["temperature_c"].number(),
                hz / 1e9,
                target / 1e9,
                stats.newton_iters_avg(),
                stats.newton_iters_p99(),
                s.stats.accepted,
                s.stats.rejected
            );
            passed &= ppm.abs() <= 2000.
                && stats.newton_iters_avg() <= 5.
                && stats.newton_iters_p99() <= 30;
        }
    }
    assert!(passed);
    rollback("psp103_ring11_tt_27c", "n0");
}

#[test]
fn tier2_rejects_missing_bundle() {
    tier2::assert_missing_bundle_fails("kt4a_kt4_osdi::tier2_rollback");
}

#[test]
fn tier2_rollback() {
    if tier2::required() {
        rollback("mos1_inv_tran", "out");
        rollback("psp103_inv_tran", "out");
        rollback("psp103_ring11_tt_27c", "n0");
        rollback("diode_lim_tran", "a");
    }
}

// Exercise an input edit after certification has run beyond the sealed tick.
fn rollback(name: &str, node: &str) -> (u64, u64, Option<u64>) {
    use zams_solve::{api::*, benchmarks::VpiSolverAdapter};
    let run = |depth, osdi_workers| {
        let d = deck(name);
        let mut b = unsafe { d.circuit_builder() }.unwrap();
        let out = b.node(node);
        let rail = b.node(if name == "diode_lim_tran" {
            "in"
        } else {
            "vdd"
        });
        let mut driver = SsL2e::new(rail, out, GROUND, 1200., Coupling::Pin4);
        driver.drive(0., Logic::Z, 6, 6);
        b.l2e(driver);
        let guard = SsE2l::new(
            out,
            Threshold::Absolute {
                low: if name == "diode_lim_tran" { 0.25 } else { 0.45 },
                high: if name == "diode_lim_tran" { 0.4 } else { 0.75 },
            },
            1,
            1,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        );
        let c = b.build().unwrap();
        let cfg = Config {
            osdi_workers,
            initial_step: 80e-12,
            max_step: 80e-12,
            rtol: 1e-5,
            method: Method::TrBdf2,
            ..d.transient_config().unwrap()
        };
        let s = Simulator::new(c, cfg, vec![guard], true).unwrap();
        let mut bridge = AnalogSolverBridge::new(s, 1e-12, 1024).unwrap();
        bridge.bind_input(0, 0).unwrap();
        bridge.set_speculation_depth(depth);
        let mut a = VpiSolverAdapter::new(bridge, [1]);
        let t = PhysTime::at(SvTick(260));
        let end = PhysTime::at(SvTick(900));
        a.step_to(t).unwrap();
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
        assert!(
            b.metrics().rollback_count > 0
                && b.metrics().d2a_changes > 0
                && b.simulator().stats.lte_rejected > 0
        );
        let state = if name == "diode_lim_tran" {
            let states = b.simulator().accepted_osdi_states(0).unwrap();
            assert_eq!(states.len(), 1);
            Some(states[0].to_bits())
        } else {
            None
        };
        let h = (b.committed_trajectory_hash(), b.event_hash(), state);
        println!(
            "TIER2 check=rollback deck={name} depth={depth} workers={osdi_workers} trajectory={:016x} events={:016x} state={} rollbacks={} d2a_changes={} lte_rejected={}",
            h.0,
            h.1,
            state.map_or_else(|| "none".into(), |bits| format!("{bits:016x}")),
            b.metrics().rollback_count,
            b.metrics().d2a_changes,
            b.simulator().stats.lte_rejected
        );
        h
    };
    let h = run(1, 1);
    for (d, workers) in [(8, 1), (64, 1), (1, 20), (8, 20), (64, 20)] {
        assert_eq!(h, run(d, workers));
    }
    h
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_diode_lim_valgrind_target() {
    let d = deck("diode_lim_tran");
    let data = golden("diode_lim_oracle");
    let g = &data["tran_pulse"]["reltol_1e4"];
    for method in [Method::SpiceTrap, Method::TrBdf2] {
        let mut s = simulator(&d);
        s.config.method = method;
        let a = s.circuit.node("a").unwrap();
        let input = s.circuit.node("in").unwrap();
        let vin = s.circuit.branch("vin").unwrap();
        let stop = d.tran.unwrap().1;
        let mut worst = 0f64;
        let mut kcl = 0f64;
        let mut charge_defect = 0f64;
        let mut i = 0;
        while s.time < stop {
            let q0 = s.accepted_charge()[a.0];
            let d0 = s.accepted_qdot()[a.0];
            let (step, _) = s.step(stop).unwrap();
            let de = s.accepted_qdot()[a.0];
            let rate = match step.method {
                Method::BackwardEuler => de,
                Method::SpiceTrap => 0.5 * (d0 + de),
                Method::TrBdf2 => {
                    let dm = -s.circuit.flow(step.time_at(GAMMA), &step.stage).unwrap()[a.0];
                    let w = 1. / (2. * (2. - GAMMA));
                    w * (d0 + dm) + (1. - 2. * w) * de
                }
                _ => unreachable!(),
            };
            charge_defect = charge_defect
                .max((s.accepted_charge()[a.0] - q0 - (step.end - step.start) * rate).abs());
            let residual = s.x[vin.0] + (s.x[input.0] - s.x[a.0]) / 1000.;
            kcl = kcl.max(residual.abs());
            while i < g["time_s"].array().len() && g["time_s"].at(i) <= step.end {
                let u = (g["time_s"].at(i) - step.start) / (step.end - step.start);
                let err = step.node_at(a, u) - g["v_a_v"].at(i);
                worst = worst.max(err.abs());
                i += 1;
            }
        }
        assert_eq!(i, g["time_s"].array().len());
        println!("diode_lim {method:?} samples {i} max V {worst:.12e} source KCL {kcl:.12e} A anode charge defect {charge_defect:.12e} C");
        assert!(worst <= 2e-3 && kcl <= 1e-12 && charge_defect <= 1e-18);
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_diode_lim_dc_and_rollback() {
    let data = golden("diode_lim_oracle");
    let g = &data["dc_sweep"];
    let mut d = deck("diode_lim_dc");
    let mut prev = None;
    let mut worst_v = 0f64;
    let mut worst_i = 0f64;
    for i in 0..101 {
        d.set_dc_source("vin", g["v_in_v"].at(i)).unwrap();
        let c = unsafe { d.build_circuit() }.unwrap();
        let x = match &prev {
            Some(guess) => c.dc_op(0., Vec::as_slice(guess), &linear::Backend::Auto),
            None => c.dc(0., &linear::Backend::Auto),
        }
        .unwrap();
        let ev = (x[c.node("a").unwrap().0] - g["v_a_v"].at(i)).abs();
        let ei = (-x[c.branch("vin").unwrap().0] - g["i_d_a"].at(i)).abs();
        assert!(ev <= 1e-5 && ei <= 1e-12 + 0.005 * g["i_d_a"].at(i).abs());
        worst_v = worst_v.max(ev);
        worst_i = worst_i.max(ei);
        prev = Some(x);
    }
    println!("diode_lim DC 101 points max V {worst_v:.12e} I {worst_i:.12e}");
    rollback("diode_lim_tran", "a");
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_mos1_trbdf2_inverter() {
    inverter("mos1", Method::TrBdf2);
}
#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt4a_psp103_trbdf2_inverter() {
    inverter("psp103", Method::TrBdf2);
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn fused_psp103_chain_load_and_parity() {
    let path = oracle().join("decks/psp103_1kmos_chain.sp");
    let source = archived_deck::read_deck(&path).replace("tran 20p 45n", "tran 20p 1n");
    println!("PSP103 chain");
    compare_load(&source, &path);

    // Drive a bank of diode clamps through independent RC branches. The
    // coupling capacitors also exercise off-diagonal reactive scatter.
    let mut loads = String::from(".model clamp D(IS=1e-14)\n");
    use std::fmt::Write;
    for i in 1..=2048 {
        writeln!(
            loads,
            "R{i} n0 p{i} 1k\nD{i} p{i} 0 clamp\nCp{i} p{i} 0 10f"
        )
        .unwrap();
        if i > 1 {
            writeln!(loads, "Cx{i} p{i} p{} 1f", i - 1).unwrap();
        }
    }
    let (head, rest) = source.split_once("Nmp0 ").unwrap();
    let (stage, _) = rest.split_once("Nmp1 ").unwrap();
    let (_, control) = rest.split_once(".control").unwrap();
    println!("PSP103 inverter with 2048 diode clamps");
    compare_load(
        &format!("{head}Nmp0 {stage}{loads}.control{control}"),
        &path,
    );
}

fn compare_load(source: &str, path: &std::path::Path) {
    use profiling::{Stage, StageTimings};
    let d = parse_spice_str(source, path.parent()).unwrap();
    let stop = d.tran.unwrap().1;
    assert_eq!(stop, 1e-9);
    let run = |workers| {
        let mut config = d.transient_config().unwrap();
        config.osdi_workers = workers;
        let mut sim =
            Simulator::new(unsafe { d.build_circuit() }.unwrap(), config, vec![], true).unwrap();
        let before = sim.circuit.newton_timing();
        let mut timings = StageTimings::default();
        timings.measure(|| sim.advance(stop)).unwrap();
        let after = sim.circuit.newton_timing();
        let passes = after.osdi_newton_evals - before.osdi_newton_evals;
        assert!(passes > 0);
        let load = timings.elapsed(Stage::Eval)
            + timings.elapsed(Stage::Scatter)
            + timings.elapsed(Stage::Assembly);
        println!("{workers}T transient load {load:?}, {passes} Newton and {} residual evaluations, scatter {:?}, assembly {:?}",
            after.osdi_residual_evals - before.osdi_residual_evals, timings.elapsed(Stage::Scatter), timings.elapsed(Stage::Assembly));
        let bits = sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        ((sim.trajectory_hash, bits), load.as_secs_f64())
    };
    let (reference, load) = run(1);
    assert_eq!(reference, run(20).0);
    let klu = source
        .lines()
        .map(|line| {
            if let Some(model) = line.strip_prefix("pre_osdi ") {
                format!("pre_osdi {}", model.trim_matches('"'))
            } else if line == ".control" {
                ".control\nset num_threads=1".into()
            } else {
                line.replace(".option ", ".option klu ")
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let input = std::env::temp_dir().join(format!("psp103-load-{}.sp", std::process::id()));
    std::fs::write(&input, klu + "\n").unwrap();
    let result = std::process::Command::new(oracle().join("../local/bin/ngspice"))
        .env("OMP_NUM_THREADS", "1")
        .arg("-b")
        .arg(&input)
        .output()
        .unwrap();
    std::fs::remove_file(input).unwrap();
    let stdout = String::from_utf8_lossy(&result.stdout);
    assert!(
        result.status.success()
            && stdout.contains("Using KLU as Direct Linear Solver")
            && stdout.contains("No. of Data Rows")
            && !String::from_utf8_lossy(&result.stderr).contains("aborted")
    );
    let live: f64 = stdout
        .lines()
        .find_map(|s| s.strip_prefix("Transient load time = "))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    assert!(live > 0.);
    println!(
        "ngspice KLU transient load {live}s, 1T load ratio {:.4}",
        load / live
    );
}
