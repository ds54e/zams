//! Regenerate the reference from the workspace root with the installed IHP PDK:
//! G1_S0_VERDICT="$PWD/crates/zams-solve/tests/reference/g1_s0_verdict.json" \
//! cargo test --release --offline -p zams-solve --test g1_s0 -- --ignored --nocapture
#[path = "../support/g1_s0/charges.rs"]
mod charges;
#[path = "../support/g1_s0/decision.rs"]
mod decision;
use decision::{gate, json, passes};
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/g1_s0/verdict_path.rs"]
mod verdict_path;

use charges::Channels;
use std::{error::Error, fmt::Write};
use zams_solve::{parse_spice_str, Method, Simulator};

const LEVELS: usize = 7;
const WINDOW: usize = 1 << (LEVELS - 1);

struct Sample {
    time: f64,
    q: Vec<f64>,
    method: Method,
}

#[derive(Clone, Copy)]
struct Tolerance {
    reltol: f64,
    abstol: f64,
    trtol: f64,
}

// Same nonuniform divided differences and tolerance as the SpiceTrap/Gear2
// charge controller. Recompute both the defect and tolerance at each stride.
fn error_ratio(q: [f64; 4], h: [f64; 3], method: Method, tol: Tolerance) -> f64 {
    let d: [f64; 3] = std::array::from_fn(|i| (q[i + 1] - q[i]) / h[i]);
    let dd1 = (d[1] - d[0]) / (h[1] + h[0]);
    let dd0 = (d[2] - d[1]) / (h[2] + h[1]);
    let ddd = (dd0 - dd1).abs() / h.iter().sum::<f64>();
    let defect = match method {
        Method::BackwardEuler => 0.5 * h[2] * dd0.abs(),
        Method::Gear2 => h[2] * (h[2] + h[1]) * ddd,
        Method::SpiceTrap => h[2].powi(2) * ddd / 12.,
        _ => unreachable!(),
    };
    let current_tol = tol.abstol + tol.reltol * d[2].abs().max(d[1].abs());
    let charge_tol = tol.reltol * q[3].abs().max(q[2].abs()).max(1e-14) / h[2];
    defect / (tol.trtol * current_tol.max(charge_tol))
}

#[derive(Default)]
struct Row {
    // Per stride, number of endpoints with err <= 0.1, (0.1,1], or > 1.
    bins: [[usize; 3]; LEVELS],
    // Number of fine steps charged to each assigned dyadic stride.
    levels: [usize; LEVELS],
}

struct Totals {
    rows: Vec<Row>,
    fine_work: usize,
    device_work: usize,
    unshielded_work: usize,
}

// A full-system prediction, subcycles for refined devices, and one endpoint
// correction for slower devices. Work is ideal, equally weighted PSP calls.
fn work(steps: usize, level: usize) -> usize {
    let stride = 1 << level;
    let subcycle_updates = if stride < steps {
        steps.div_ceil(stride)
    } else {
        0
    };
    1 + subcycle_updates + usize::from(level > 0)
}

// Choose the coarsest stride whose stencil and every finer stencil pass
// throughout this window. Missing history and a failed fine stencil fall back
// to single-rate work. Keep partial final windows in the accounting.
fn window_levels(
    samples: &[Sample],
    window: std::ops::Range<usize>,
    rows: &mut [Row],
    channel_rows: &[usize],
    tolerance: Tolerance,
) -> (Vec<usize>, Vec<usize>) {
    let mut channel_levels = vec![LEVELS - 1; channel_rows.len()];
    let mut row_peak = vec![0_f64; rows.len()];
    for ell in 0..LEVELS {
        let stride = 1 << ell;
        let complete = window.start >= 3 * stride && stride <= window.len();
        for k in window.start.max(3 * stride)..window.end {
            // Check every phase so short pulses cannot hide between endpoints.
            let points = [k - 3 * stride, k - 2 * stride, k - stride, k].map(|i| &samples[i]);
            let h = std::array::from_fn(|i| points[i + 1].time - points[i].time);
            row_peak.fill(0.);
            for (j, &r) in channel_rows.iter().enumerate() {
                let err = error_ratio(points.map(|p| p.q[j]), h, points[3].method, tolerance);
                assert!(err.is_finite());
                row_peak[r] = row_peak[r].max(err);
                if err > 1. {
                    channel_levels[j] = channel_levels[j].min(ell.saturating_sub(1));
                }
            }
            for (row, &err) in rows.iter_mut().zip(&row_peak) {
                row.bins[ell][usize::from(err > 0.1) + usize::from(err > 1.)] += 1;
            }
        }
        if !complete {
            for level in &mut channel_levels {
                *level = (*level).min(ell.saturating_sub(1));
            }
        }
    }
    let mut levels = vec![LEVELS - 1; rows.len()];
    for (&r, &level) in channel_rows.iter().zip(&channel_levels) {
        levels[r] = levels[r].min(level);
    }
    (levels, channel_levels)
}

fn histogram(samples: &[Sample], c: &Channels, tolerance: Tolerance) -> Totals {
    let mut totals = Totals {
        rows: (0..c.names.len()).map(|_| Row::default()).collect(),
        fine_work: 0,
        device_work: 0,
        unshielded_work: 0,
    };
    let rail = c.names.iter().position(|n| n == "vdd").unwrap();
    for start in (1..samples.len()).step_by(WINDOW) {
        let end = (start + WINDOW).min(samples.len());
        let steps = end - start;
        let (mut levels, local_levels) =
            window_levels(samples, start..end, &mut totals.rows, &c.rows, tolerance);
        // A voltage constraint and its KCL row must be solved together.
        for &(node, branch) in &c.voltage_constraints {
            levels[branch] = levels[node].min(levels[branch]);
            levels[node] = levels[branch];
        }
        for (row, &level) in totals.rows.iter_mut().zip(&levels) {
            row.levels[level] += steps;
        }
        let mut local = c.names.len();
        for device in c.device_rows() {
            let mut ordinary = LEVELS - 1;
            let mut shielded = LEVELS - 1;
            for &r in device {
                ordinary = ordinary.min(levels[r]);
                // A shared VDD's aggregate LTE need not force every attached
                // device fast; still require that device's own rail q to pass.
                shielded = shielded.min(if r == rail {
                    local_levels[local]
                } else {
                    levels[r]
                });
                local += 1;
            }
            totals.fine_work += steps;
            totals.device_work += work(steps, shielded);
            totals.unshielded_work += work(steps, ordinary);
        }
    }
    totals
}

fn measure(
    name: &str,
    src: &str,
    probe: &str,
    secondary: &str,
) -> Result<(String, bool), Box<dyn Error>> {
    let deck = parse_spice_str(src, Some(&osdi_dir::osdi_dir()))?;
    let (_, stop) = deck.tran.unwrap();
    let cfg = deck.transient_config()?;
    let tol = Tolerance {
        reltol: cfg.rtol,
        abstol: deck.options["abstol"].parse()?,
        trtol: cfg.trtol.unwrap(),
    };
    // The fixtures load only the pinned PSP103 descriptor.
    let mut sim = Simulator::new(unsafe { deck.build_circuit() }?, cfg.clone(), vec![], true)
        .map_err(|e| format!("{name} operating point: {e}"))?;
    let mut channels = Channels::new(&deck, &sim)?;
    let monitored = sim.circuit.node(probe).unwrap();
    let second = sim.circuit.node(secondary).unwrap();
    let bank_output = "xbank0.xm0.out";
    let bank_probe = if name == "PLL" {
        Some(
            sim.circuit
                .node(bank_output)
                .expect("first current mirror output"),
        )
    } else {
        None
    };
    let rail = sim.circuit.node("vdd").unwrap();
    let mut rail_range = [sim.voltage(rail); 2];
    let mut bank_range = [bank_probe.map_or(0., |node| sim.voltage(node)); 2];
    let mut lo = sim.voltage(second);
    let mut hi = lo;
    let mut edge_values = Vec::new();
    let mut samples = vec![Sample {
        time: 0.,
        q: channels.sample(&sim)?,
        method: Method::BackwardEuler,
    }];
    while sim.time < stop {
        let (step, _) = sim
            .step(stop)
            .map_err(|e| format!("{name} transient at {:.16e} s: {e}", sim.time))?;
        if step.first[monitored.0] < 0.6 && step.last[monitored.0] >= 0.6 {
            let fraction = (0.6 - step.first[monitored.0])
                / (step.last[monitored.0] - step.first[monitored.0]);
            edge_values.push(step.node_at(second, fraction));
        }
        hi = hi.max(sim.voltage(second));
        lo = lo.min(sim.voltage(second));
        if let Some(node) = bank_probe {
            for (range, v) in [
                (&mut rail_range, sim.voltage(rail)),
                (&mut bank_range, sim.voltage(node)),
            ] {
                range[0] = range[0].min(v);
                range[1] = range[1].max(v);
            }
        }
        samples.push(Sample {
            time: sim.time,
            q: channels.sample(&sim)?,
            method: step.method,
        });
    }
    let crossings = edge_values.len();
    assert!(
        crossings >= 3 && hi - lo > 0.01,
        "{name}: {crossings} rising edges, {secondary} range [{lo}, {hi}]"
    );
    // Sample the SC output at the same clock phase to distinguish actual
    // accumulation from periodic feedthrough. Check buck delivery after startup.
    if name == "SC integrator" {
        assert!(edge_values[0] - edge_values[crossings - 1] > 0.003);
    }
    if name == "DC-DC" {
        assert!((0.3..0.8).contains(&sim.voltage(second)));
    }
    let mut bank_report = String::new();
    if bank_probe.is_some() {
        let reference_periods = stop / 650e-12;
        assert!((crossings as f64 - reference_periods).abs() < 2.);
        let bank = deck
            .elements()
            .iter()
            .filter(|e| e.kind == 'n' && e.name.starts_with("xbank"))
            .count();
        let fast = channels.device_rows().count() - bank;
        assert_eq!((fast, bank), (15, 512));
        let rail_span = rail_range[1] - rail_range[0];
        let bank_span = bank_range[1] - bank_range[0];
        assert!(
            rail_span > 1e-4 && bank_span > 0.01,
            "rail {rail_range:?}, bank {bank_range:?}"
        );
        let rail_cap: f64 = deck
            .elements()
            .iter()
            .find(|e| e.name == "crail")
            .unwrap()
            .args[0]
            .parse()?;
        write!(
            bank_report,
            r#"
      "experiment":"G1-S0-REAL","pll_psp103_instances":{fast},"slow_bank_psp103_instances":{bank},"rail_cap_f":{rail_cap:e},
      "rail_span_v":{rail_span},"bank_probe":"{bank_output}","bank_span_v":{bank_span},"#
        )?;
    }
    let steps = samples.len() - 1;
    assert!(steps > 3 * WINDOW);
    let totals = histogram(&samples, &channels, tol);
    let fast = totals.rows.iter().map(|r| r.levels[0]).sum::<usize>() as f64
        / (steps * totals.rows.len()) as f64;
    let gain = totals.fine_work as f64 / totals.device_work as f64;
    let unshielded_gain = totals.fine_work as f64 / totals.unshielded_work as f64;
    let passed = passes(fast, gain);
    eprintln!(
        "{name}: {steps} accepted steps, fast-row ratio {fast:.4}, G_pred {gain:.4}, pass {passed}"
    );
    let mut report = format!(
        r#"    {{
      "deck":"{name}","passed":{passed},"accepted_steps":{steps},"stop_s":{stop:e},"trajectory_hash":"{:016x}",
      "psp103_instances":{},"probe":"{probe}","rising_edges":{crossings},"secondary":"{secondary}","secondary_span_v":{},{bank_report}
      "fast_row_ratio":{fast},"G_pred":{gain},"G_pred_unshielded":{unshielded_gain},
      "fine_device_updates":{},"predicted_device_updates":{},"unshielded_device_updates":{},
      "rows":["#,
        sim.trajectory_hash,
        channels.device_rows().count(),
        hi - lo,
        totals.fine_work,
        totals.device_work,
        totals.unshielded_work
    );
    for (i, row) in totals.rows.iter().enumerate() {
        assert_eq!(row.levels.iter().sum::<usize>(), steps);
        for (ell, bins) in row.bins.iter().enumerate() {
            assert_eq!(bins.iter().sum::<usize>(), samples.len() - 3 * (1 << ell));
        }
        if i > 0 {
            report.push(',');
        }
        write!(
            report,
            r#"
      {{"name":"{}","lte_bins_by_ell":{:?},"fine_steps_by_ell":{:?}}}"#,
            channels.names[i], row.bins, row.levels
        )?;
    }
    report.push_str("\n    ]}");
    Ok((report, passed))
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and IHP TT model card"]
fn psp103_lte_histogram_gate() -> Result<(), Box<dyn Error>> {
    let decks = [
        (
            "PLL",
            include_str!("../support/g1_s0/pll.sp"),
            "osc",
            "ctrl",
        ),
        (
            "DC-DC",
            include_str!("../support/g1_s0/dc_dc.sp"),
            "sw",
            "out",
        ),
        (
            "SC integrator",
            include_str!("../support/g1_s0/sc_integrator.sp"),
            "phi2",
            "out",
        ),
    ];
    let mut reports = vec![];
    let mut results = [false; 3];
    for (i, (name, src, probe, second)) in decks.into_iter().enumerate() {
        let (report, pass) = measure(name, src, probe, second)?;
        reports.push(report);
        results[i] = pass;
    }
    let report = format!(
        r#"{{
  "gate":"G1-S0","passed":{},"passing_decks":{},
  "criteria":{{"max_fast_row_ratio":0.2,"min_G_pred":5,"require_PLL":true,"min_passing_decks":2}},
  "macro_window_accepted_steps":{WINDOW},"stride_unit":"accepted single-rate steps",
  "strides":[1,2,4,8,16,32,64],"lte_bins":["<=0.1","(0.1,1]",">1"],
  "fast_row_ratio_basis":"stride-one MNA row-steps / all MNA row-steps",
  "G_pred_basis":"fine / ideal rail-shielded PSP103 evaluation counts, including macro prediction and slow correction",
  "decks":[
{}
  ]
}}
"#,
        gate(&results),
        results.iter().filter(|p| **p).count(),
        reports.join(",\n")
    );
    let path = verdict_path::verdict_path(std::env::temp_dir().join("g1_s0_verdict.json"));
    // Publish only once every deck completed. A negative verdict is valid data.
    let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
    std::fs::write(&tmp, report)?;
    std::fs::rename(tmp, &path)?;
    eprintln!("G1-S0 verdict at {}", path.display());
    Ok(())
}

#[test]
fn reference_verdict_matches_the_measured_decks() {
    let contents = include_str!("../reference/g1_s0_verdict.json");
    let report = json::parse(contents);
    let decks = report["decks"].array();
    assert_eq!(decks.len(), 3);
    let results = ["PLL", "DC-DC", "SC integrator"].map(|name| {
        let deck = decks.iter().find(|d| d["deck"].string() == name).unwrap();
        let pass = passes(deck["fast_row_ratio"].number(), deck["G_pred"].number());
        assert!(
            matches!(
                (&deck["passed"], pass),
                (json::Json::True, true) | (json::Json::False, false)
            ),
            "{name}"
        );
        pass
    });
    assert_eq!(decision::permits_g1(contents), gate(&results));
    assert_eq!(
        report["passing_decks"].number(),
        results.iter().filter(|p| **p).count() as f64
    );
    assert!(matches!(
        (&report["passed"], gate(&results)),
        (json::Json::True, true) | (json::Json::False, false)
    ));
}

#[test]
fn reference_contains_the_coupled_pll_measurement() {
    let report = json::parse(include_str!("../reference/g1_s0_verdict.json"));
    let pll = report["decks"]
        .array()
        .iter()
        .find(|d| d["deck"].string() == "PLL")
        .unwrap();
    assert_eq!(pll["experiment"].string(), "G1-S0-REAL");
    let bank = pll["slow_bank_psp103_instances"].number();
    assert!((500.0..=1000.0).contains(&bank));
    assert_eq!(pll["pll_psp103_instances"].number(), 15.);
    assert_eq!(pll["psp103_instances"].number(), 15. + bank);
    let steps = pll["accepted_steps"].number();
    let fine = steps * (15. + bank);
    assert_eq!(fine, pll["fine_device_updates"].number());
    assert_eq!(
        fine / pll["predicted_device_updates"].number(),
        pll["G_pred"].number()
    );
    for name in [pll["probe"].string(), "vdd", pll["bank_probe"].string()] {
        let row = pll["rows"]
            .array()
            .iter()
            .find(|r| r["name"].string() == name)
            .unwrap();
        let bins = row["lte_bins_by_ell"].array();
        assert_eq!(bins.len(), LEVELS);
        for (ell, counts) in bins.iter().enumerate() {
            let stride = (1 << ell) as f64;
            assert_eq!(report["strides"].at(ell), stride);
            assert_eq!(counts.array().len(), 3);
            assert_eq!(
                counts.array().iter().map(json::Json::number).sum::<f64>(),
                steps + 1. - 3. * stride
            );
        }
    }
}

#[test]
fn tier2_solver_step_sets_a_runner_temp_verdict() {
    let path =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.github/workflows/ci.yml");
    let workflow = match std::fs::read_to_string(&path) {
        Ok(workflow) => workflow,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("Skipping Tier 2 workflow check ({} absent)", path.display());
            return;
        }
        Err(e) => panic!("Cannot read {}: {e}", path.display()),
    };
    let step = workflow
        .split("      - ")
        .find(|step| step.contains("cd crates/zams-solve") && step.contains("--ignored"))
        .expect("Tier 2 ignored solver tests");
    assert!(step
        .lines()
        .any(|line| line.trim() == "G1_S0_VERDICT: ${{ runner.temp }}/g1_s0_verdict.json"));
}

#[test]
fn nonuniform_stencil_and_gate_boundaries() {
    let tol = Tolerance {
        reltol: 0.,
        abstol: 1.,
        trtol: 1.,
    };
    let t = [0., 1., 3., 7.];
    let h = [1., 2., 4.];
    assert_eq!(error_ratio(t.map(|v| v * v), h, Method::SpiceTrap, tol), 0.);
    let cubic = t.map(|v| v * v * v);
    assert_eq!(error_ratio(cubic, h, Method::SpiceTrap, tol), 16. / 12.);
    assert_eq!(error_ratio(cubic, h, Method::Gear2, tol), 24.);
    assert!(passes(0.2, 5.));
    assert!(!passes(0.201, 5.) && !passes(0.2, 4.99));
    assert!(
        gate(&[true, false, true]) && !gate(&[false, true, true]) && !gate(&[true, false, false])
    );
}

#[test]
fn dyadic_histogram_preserves_the_finest_failed_stencil() {
    let tol = Tolerance {
        reltol: 0.,
        abstol: 1.,
        trtol: 1.,
    };
    let samples: Vec<_> = (0..=4 * WINDOW)
        .map(|k| {
            let time = k as f64;
            let ripple = if k % 2 == 0 { 20. } else { -20. };
            // The two local charges on row 1 cancel after assembly. A stride
            // of two also aliases both to constants.
            Sample {
                time,
                q: vec![time.powi(3), ripple, -ripple, 1.],
                method: Method::SpiceTrap,
            }
        })
        .collect();
    let mut rows: [Row; 3] = Default::default();
    let (levels, _) = window_levels(
        &samples,
        3 * WINDOW + 1..4 * WINDOW + 1,
        &mut rows,
        &[0, 1, 1, 2],
        tol,
    );
    assert_eq!(levels, vec![1, 0, 6]);
    assert_eq!(rows[0].bins[2], [0, 0, WINDOW]);
    assert_eq!(rows[1].bins[0], [0, 0, WINDOW]);
    assert_eq!(rows[1].bins[1], [WINDOW, 0, 0]);
    assert_eq!(rows[2].bins[6], [WINDOW, 0, 0]);
    assert_eq!(
        [work(WINDOW, 0), work(WINDOW, 1), work(WINDOW, 6)],
        [65, 34, 2]
    );
}
