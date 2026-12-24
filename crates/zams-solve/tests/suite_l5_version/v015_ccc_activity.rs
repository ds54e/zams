#[path = "../../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod berkeley;
#[path = "../support/mock_mos.rs"]
mod mock_mos;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::{fs, path::Path, sync::Arc};
use zams_solve::{
    parse_spice_lines, CccPlan, Circuit, CircuitBuilder, ReducedPreset, Result, Simulator,
    SourceLine, SpiceDeck, SpiceLine, GROUND,
};

const FIXED: f64 = 7.;
const STAGES: [f64; 5] = [12., 4., 6., 2., 4.];
const TAU_VIOL: f64 = CccPlan::TAU_VIOL;

fn builder() -> Result<CircuitBuilder> {
    let mut b = CircuitBuilder::new();
    // SAFETY: built from the repository's trusted MOS fixture.
    unsafe { b.load_osdi_library(mock_mos::mock_mos())? };
    Ok(b)
}

fn pair(caps: &[f64], workers: usize) -> Result<Circuit> {
    let mut b = builder()?;
    let [a, b_rc] = ["a", "rc"].map(|name| b.node(name));
    for row in [a, b_rc] {
        b.add_osdi_instance("mos4", &[], &[], &[], &[row, GROUND, GROUND, GROUND], 27.)?;
        b.capacitor(row, GROUND, 1e-12);
    }
    b.resistor(b_rc, GROUND, 1e8);
    for &cap in caps {
        b.capacitor(b_rc, a, cap);
    }
    let circuit = b.build()?;
    circuit.set_osdi_workers(workers);
    let plan = circuit.ccc_plan()?;
    assert_eq!(plan.stats().partitions, 2);
    assert_eq!(plan.cap_edges().len(), caps.len());
    Ok(circuit)
}

fn switching() -> impl Iterator<Item = (f64, [f64; 2])> {
    (0..=512).map(|k| {
        let t = k as f64 * 1e-9;
        (t, [(k % 2) as f64, (-t / 1e-4).exp()])
    })
}

#[test]
fn ccc_weak_coupling_go_and_deterministic_json() -> Result<()> {
    let c = pair(&[1e-17], 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
    for (time, volts) in switching() {
        p.observe(time, &volts)?;
    }
    assert_eq!(p.cluster_domains(TAU_VIOL)?, [0, 1]);
    let r = p.evaluate_multirate_gate(FIXED, STAGES)?;
    assert_eq!(r.raw_ccc_count, 2);
    assert_eq!(r.half.domain_count, 2);
    assert_eq!(r.nominal.largest_domain_share, 0.4);
    let quiet = (2. + 510. / 1024.) / 512.;
    let a = (1. + quiet) / 2.;
    let f = r.nominal.fractions;
    assert!(f.eval < 0.51);
    assert_eq!([f.eval, f.assembly, f.solve, f.lte, f.other], [a; 5]);
    assert_eq!(r.nominal.t_mr, 7. + 1.15 * 28. * a);
    assert_eq!(r.verdict.as_str(), "Go");
    let json = r.canonical_json();
    let scenario = concat!(
        r#""clustered_domain_count":2,"largest_domain_share":0.4,"#,
        r#""A_eval":0.5024394989013672,"A_assembly":0.5024394989013672,"#,
        r#""A_solve":0.5024394989013672,"A_lte":0.5024394989013672,"#,
        r#""A_other":0.5024394989013672,"T_MR":23.178551864624023"#
    );
    assert_eq!(
        json,
        format!(
            r#"{{"raw_ccc_count":2,"nominal":{{"tau_viol":0.01,{scenario}}},"half":{{"tau_viol":0.005,{scenario}}},"verdict":"Go"}}"#
        )
    );
    for workers in [1, 12, 20] {
        let c = pair(&[1e-17], workers)?;
        let mut replay = c
            .ccc_plan()?
            .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
        for (time, volts) in switching() {
            replay.observe(time, &volts)?;
        }
        let repeat = replay.evaluate_multirate_gate(FIXED, STAGES)?;
        assert_eq!(json.as_bytes(), repeat.canonical_json().as_bytes());
    }
    Ok(())
}

#[test]
fn ccc_tight_coupling_no_go() -> Result<()> {
    let c = pair(&[1e-12], 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
    for (time, volts) in switching() {
        p.observe(time, &volts)?;
    }
    assert_eq!(p.cluster_domains(TAU_VIOL)?, [0, 0]);
    // Keep the projection below the runtime cutoff to isolate the share veto.
    let r = p.evaluate_multirate_gate(FIXED / 2., STAGES.map(|t| t / 2.))?;
    assert!(r.nominal.t_mr < 24.6);
    assert_eq!(r.nominal.domain_count, 1);
    assert_eq!(r.nominal.fractions.eval, 1.);
    assert!(r.nominal.largest_domain_share > 0.60);
    assert_eq!(r.verdict.as_str(), "NoGo");
    Ok(())
}

#[test]
fn ccc_hold_upper_boundary_is_inclusive() -> Result<()> {
    let c = pair(&[1e-17], 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
    for (time, volts) in switching() {
        p.observe(time, &volts)?;
    }
    let variable = p.analyze_activity(TAU_VIOL, FIXED, STAGES)?.t_mr - FIXED;
    let fixed = 29.57 - variable;
    let r = p.evaluate_multirate_gate(fixed, STAGES)?;
    assert_eq!(r.nominal.t_mr, 29.57);
    assert_eq!(r.verdict.as_str(), "Hold");
    assert_eq!(
        p.evaluate_multirate_gate(fixed + 1e-6, STAGES)?
            .verdict
            .as_str(),
        "NoGo"
    );
    Ok(())
}

#[test]
fn ccc_parallel_plates_one_violation_strict_sweep() -> Result<()> {
    // Each stamp alone is sub-threshold. Both plates move on one interval.
    let c = pair(&[6e-16, 6e-16], 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
    p.observe(0., &[0., 0.])?;
    for k in 1..=100 {
        p.observe(k as f64, &[1., 1.])?;
    }
    let report = p.evaluate_multirate_gate(FIXED, STAGES)?;
    assert_eq!(report.nominal.domain_count, 2);
    assert_eq!(report.half.domain_count, 1);
    assert_eq!(report.half.largest_domain_share, 0.8);
    for k in 101..=200 {
        p.observe(k as f64, &[1., 1.])?;
    }
    assert_eq!(p.cluster_domains(0.005)?, [0, 1]);
    Ok(())
}

#[test]
fn ccc_half_threshold_can_block_go() -> Result<()> {
    let c = pair(&[5e-15], 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
    // Only the first transition disturbs the held plate by over 1 mV.
    // The smaller transitions still require a full-rate local solve.
    p.observe(0., &[1., 0.])?;
    for k in 1..=160 {
        p.observe(k as f64, &[0.1 * (k % 2) as f64, 0.])?;
    }
    let report = p.evaluate_multirate_gate(FIXED, STAGES)?;
    assert!(report.nominal.t_mr <= 35. / 1.5);
    assert_eq!(report.nominal.domain_count, 2);
    assert_eq!(report.half.domain_count, 1);
    assert!(report.half.t_mr > 29.57);
    assert_eq!(report.verdict.as_str(), "Hold");
    Ok(())
}

#[test]
fn ccc_stage_weights_distinguish_devices_from_voltage_rows() -> Result<()> {
    let mut b = builder()?;
    let [a, x] = ["a", "x"].map(|name| b.node(name));
    for row in [a, a, x] {
        b.add_osdi_instance("mos4", &[], &[], &[], &[row, GROUND, GROUND, GROUND], 27.)?;
    }
    let c = b.build()?;
    let mut p = c.ccc_plan()?.activity_profile(&c, &[0.; 2], 1e-3)?;
    for k in 0..=16 {
        p.observe(k as f64, &[(k % 2) as f64, 0.])?;
    }
    let f = p.analyze_activity(TAU_VIOL, FIXED, STAGES)?.fractions;
    let quiet = (2. + 14. / 1024.) / 16.;
    assert_eq!(f.eval, (2. + quiet) / 3.);
    assert_eq!(f.lte, (1. + quiet) / 2.);
    assert_eq!(f.other, f.lte);
    Ok(())
}

#[test]
fn ccc_gate_and_bulk_wake_transitively() -> Result<()> {
    let mut b = builder()?;
    let [a, x, y] = ["a", "x", "y"].map(|name| b.node(name));
    for pins in [
        [a, GROUND, GROUND, GROUND],
        [x, a, GROUND, GROUND],
        [y, GROUND, GROUND, x],
    ] {
        b.add_osdi_instance("mos4", &[], &[], &[], &pins, 27.)?;
    }
    let c = b.build()?;
    let mut p = c.ccc_plan()?.activity_profile(&c, &[0.; 3], 1e-3)?;
    p.observe(0., &[0.; 3])?;
    p.observe(1., &[0., 0., 1.])?;
    assert_eq!(p.cluster_domains(TAU_VIOL)?, [0, 1, 2]);
    p.observe(2., &[1., 0., 1.])?;
    assert_eq!(p.cluster_domains(TAU_VIOL)?, [0, 0, 1]);
    p.observe(3., &[1., 1., 1.])?;
    assert_eq!(p.cluster_domains(TAU_VIOL)?, [0, 0, 0]);
    Ok(())
}

#[test]
fn ccc_nonuniform_cubic_and_quadratic() -> Result<()> {
    let c = pair(&[], 1)?;
    let mut p = c
        .ccc_plan()?
        .activity_profile(&c, &c.linear_capacitances(), 1e-3)?;
    assert!(p.cluster_domains(TAU_VIOL).is_err());
    for t in [0_f64, 1., 3., 4.] {
        p.observe(t, &[t.powi(3) / 65536., t.powi(2)])?;
    }
    assert!(p.observe(4., &[0.; 2]).is_err());
    assert!(p.observe(5., &[0., f64::NAN]).is_err());
    // Last h=1, cubic DD3=2^-16 permits 4x but not 8x. Quadratic permits 1024x.
    assert_eq!(
        p.analyze_activity(TAU_VIOL, FIXED, STAGES)?.fractions.lte,
        (4. + 0.25 + 1. / 1024.) / 6.
    );
    Ok(())
}

type B01Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

// Like zams-cli's cards::physical_card, strip comments on each physical
// line, before joining '+' continuations. Keep quoted paths and PEX names.
fn b01_card<'a>(raw: &'a str, previous: &str) -> &'a str {
    let raw = raw.trim();
    if !raw.contains([';', '$']) {
        return raw;
    }
    let header = if raw.starts_with('+') { previous } else { raw };
    let cmd = header.split_whitespace().next().unwrap_or_default();
    let dollar_comment = [
        ".include", ".inc", ".lib", ".endl", ".ends", ".global", ".param", ".params", ".func",
        ".control", ".endc",
    ]
    .iter()
    .any(|name| cmd.eq_ignore_ascii_case(name));
    let mut quote = None;
    for (i, c) in raw.char_indices() {
        if let Some(q) = quote {
            if c == q {
                quote = None;
            }
        } else if matches!(c, '\'' | '"') {
            quote = Some(c);
        } else if c == ';'
            || c == '$'
                && (i == 0 || raw[..i].ends_with(char::is_whitespace))
                && (dollar_comment
                    || i + 1 == raw.len()
                    || raw[i + 1..].starts_with(char::is_whitespace))
        {
            return raw[..i].trim_end();
        }
    }
    raw
}

// The solver's file reader only handles ';'. Feed the same front-end
// parser as zams-cli::front::parse_spice_cards, including nested PDK files.
fn parse_b01(path: &Path) -> B01Result<SpiceDeck> {
    fn read(
        path: &Path,
        section: Option<&str>,
        depth: usize,
        cards: &mut Vec<SpiceLine>,
    ) -> B01Result<()> {
        if depth > 128 {
            return Err(format!("{}: include nesting exceeds 128", path.display()).into());
        }
        let src = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let file: Arc<Path> = path.into();
        let mut lines = Vec::<SpiceLine>::new();
        let mut active = section.is_none();
        let mut closed = false;
        for (i, raw) in src.lines().enumerate().skip(usize::from(depth == 0)) {
            let text = b01_card(raw, lines.last().map_or("", |l| &l.text));
            if text.is_empty() || text.starts_with('*') {
                continue;
            }
            let (cmd, args) = text.split_once(char::is_whitespace).unwrap_or((text, ""));
            if let Some(corner) = section {
                if !active {
                    active = cmd.eq_ignore_ascii_case(".lib")
                        && args.trim().eq_ignore_ascii_case(corner);
                    continue;
                }
                if cmd.eq_ignore_ascii_case(".endl") {
                    closed = true;
                    break;
                }
            }
            if cmd.eq_ignore_ascii_case(".end") {
                break;
            }
            if let Some(rest) = text.strip_prefix('+') {
                let last = lines.last_mut().ok_or_else(|| {
                    format!("{}:{}: unexpected continuation", path.display(), i + 1)
                })?;
                last.text.push(' ');
                last.text.push_str(rest.trim());
            } else {
                lines.push(SpiceLine {
                    text: text.into(),
                    source: Some(SourceLine {
                        file: file.clone(),
                        line: i + 1,
                    }),
                });
            }
        }
        if let Some(corner) = section.filter(|_| !closed) {
            let missing = if active { ".endl for" } else { ".lib section" };
            return Err(format!("{}: missing {missing} {corner}", path.display()).into());
        }
        for line in lines {
            let (cmd, args) = line
                .text
                .split_once(char::is_whitespace)
                .unwrap_or((&line.text, ""));
            let (name, corner) = match cmd.to_ascii_lowercase().as_str() {
                ".include" | ".inc" => (args, None),
                ".lib" => {
                    let (file, corner) = args
                        .rsplit_once(char::is_whitespace)
                        .ok_or("expected .lib file section")?;
                    (file, Some(corner))
                }
                _ => {
                    cards.push(line);
                    continue;
                }
            };
            let child = path.with_file_name(name.trim().trim_matches(['\'', '"']));
            read(&child, corner, depth + 1, cards)?;
        }
        Ok(())
    }
    let mut cards = Vec::new();
    read(path, None, 0, &mut cards)?;
    Ok(parse_spice_lines(cards)?)
}

#[test]
fn b01_sky130_inline_comments() -> B01Result<()> {
    let dir = native::build_dir();
    fs::create_dir(dir.join("models"))?;
    let deck = dir.join("b01.sp");
    fs::write(&deck, "B01\n.lib 'models/sky130.lib' TT\n.end\n")?;
    fs::write(
        dir.join("models/sky130.lib"),
        ".lib ss\n.include missing\n.endl\n.lib tt\n.include 'r+c $ lin.spice' $ model\n.endl\n",
    )?;
    fs::write(
        dir.join("models/r+c $ lin.spice"),
        ".param\n+ camimc=2e-15 $ Units: farad/micrometer^2\n+ cpmimc=0.19e-15 $Units\n",
    )?;
    let parsed = parse_b01(&deck)?;
    assert_eq!(parsed.parameters["camimc"], 2e-15);
    assert_eq!(parsed.parameters["cpmimc"], 0.19e-15);
    assert_eq!(
        b01_card("M1 d$1 g 0 0 n $mfactor=2 $ note", ""),
        "M1 d$1 g 0 0 n $mfactor=2"
    );
    fs::remove_dir_all(dir)?;
    Ok(())
}

// Set ZAMS_B01_DECK to override the worker's deck location and
// ZAMS_B01_THREADS=6 for the six-P-core baseline (default 12). Use --release
// --test v015_ccc_activity -- --ignored real_b01_multirate_go_nogo_report --nocapture.
#[test]
#[ignore = "requires third_party/osdi and the full B01 four-conversion PEX deck"]
fn real_b01_multirate_go_nogo_report() -> B01Result<()> {
    use std::{env, path::PathBuf};
    let (workers, t0) = match env::var("ZAMS_B01_THREADS").as_deref() {
        Ok("12") | Err(env::VarError::NotPresent) => (12, 40.53),
        Ok("6") => (6, 39.18),
        _ => return Err("ZAMS_B01_THREADS must be 6 or 12".into()),
    };
    let path = env::var_os("ZAMS_B01_DECK")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            PathBuf::from(env::var_os("HOME").unwrap()).join("zams-work/decks/b01_4conv.sp")
        });
    let mut deck = parse_b01(&path)?;
    let (_, stop) = deck.tran.expect("B01 .tran");
    assert!(stop >= 976.5625e-9);
    let lib = env::var_os("ZAMS_BSIM4_OSDI")
        .map(PathBuf::from)
        .or_else(berkeley::library)
        .expect("trusted Berkeley BSIM4 OSDI");
    deck.libraries = vec![lib];
    // Use the MX integration settings while retaining the full PEX topology.
    deck.options.insert("method".into(), "trap".into());
    deck.options.insert("errpreset".into(), "liberal".into());
    deck.options.insert("v_bypass".into(), "1e-4".into());
    let rtol = deck.transient_config()?.rtol.max(2.5e-4);
    deck.options.insert("reltol".into(), rtol.to_string());
    // SAFETY: only the worker's trusted BSIM4 build or pinned offline library.
    let mut circuit = unsafe { deck.build_circuit()? };
    assert_eq!(circuit.osdi_model_info(0).unwrap().name, "bsim4_ecl");
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    config.reduced_newton = true;
    config.reduced_step_control = true;
    config.step_ladder = true;
    config.chord_depth = 2;
    circuit.tighten_initial_dc();
    circuit.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 4. * config.max_step,
    }));
    config.max_step *= 6.;
    let mut profile =
        circuit
            .ccc_plan()?
            .activity_profile(&circuit, &circuit.linear_capacitances(), 1e-3)?;
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    profile.observe(sim.time, &sim.x)?;
    while sim.time < stop {
        sim.step(stop)?;
        profile.observe(sim.time, &sim.x)?;
    }
    // Post-W5 measurements give wall times only. Keep deck and DC fixed
    // and use the frozen 12T profile (e18fa24c850030c4) for stage weights.
    // Scatter belongs to assembly and both LU phases to solve.
    let fixed = 0.579821942 + 3.864221706;
    let weights = [
        28.096787966,
        8.268143972 + 2.079781299,
        0.140271762 + 3.182294325 + 7.843304094,
        1.713822931,
        7.019311167,
    ];
    let scale = (t0 - fixed) / weights.iter().sum::<f64>();
    let stages = weights.map(|weight| weight * scale);
    let report = profile.evaluate_multirate_gate(fixed, stages)?;
    eprintln!("B01 {workers}T post-W5 T_0 = {t0} s");
    println!("{}", report.canonical_json());
    Ok(())
}
