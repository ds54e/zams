//! Run the large qualification on its own for a process-wide peak RSS.
//! cargo test --release -p zams-cli --bin zams pdk rc::pex::qualify_100k -- --exact --nocapture
#[path = "../../../zams-solve/tests/support/pex_mesh.rs"]
mod pex_mesh;

use super::{CircuitBuilder, Network, Result};
use pex_mesh::Mesh;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

fn parsed(mesh: &Mesh) -> Result<CircuitBuilder> {
    let temp = crate::Scratch::new()?;
    let path = temp.0.join("mesh.dspf");
    let mut out = BufWriter::new(File::create(&path)?);
    writeln!(out, "*|DSPF 1.0\n*|GROUND_NET VSS\n.SUBCKT mesh bus:0 VSS")?;
    let total: f64 = mesh.capacitors.iter().map(|&(_, _, c)| c).sum();
    writeln!(out, "*|NET BUS {total:e}\n*|P (BUS:0 B 0 0 0)")?;
    for (i, &(a, b, r)) in mesh.resistors.iter().enumerate() {
        writeln!(out, "R{i} BUS:{a} bus:{b} {r:e}")?;
    }
    for (i, &(a, b, c)) in mesh.capacitors.iter().enumerate() {
        if b == mesh.nodes {
            writeln!(out, "C{i} bus:{a} VSS {c:e}")?;
        } else {
            writeln!(out, "C{i} bus:{a} bus:{b} {c:e}")?;
        }
    }
    writeln!(out, ".ENDS")?;
    out.flush()?;
    let net = Network::load(&path)?;
    assert_eq!(net.names.len(), mesh.nodes as usize + 1);
    assert_eq!(net.names["0"], mesh.nodes);
    assert_eq!(net.formal_ports, Some(vec![0, mesh.nodes]));
    for (kind, parsed, expected) in [
        ("R", &net.resistors, &mesh.resistors),
        ("C", &net.capacitors, &mesh.capacitors),
    ] {
        assert_eq!(parsed.len(), expected.len());
        for (i, (actual, original)) in parsed.iter().zip(expected).enumerate() {
            assert_eq!(actual, original, "DSPF {kind}{i}");
        }
    }
    let mut builder = CircuitBuilder::new();
    net.stamp(&mut builder)?;
    Ok(builder)
}

fn compare(nodes: u32) -> Result<()> {
    let mesh = Mesh::new(nodes);
    eprintln!(
        "PEX nodes={nodes} resistors={} capacitors={}",
        mesh.resistors.len(),
        mesh.capacitors.len()
    );
    let mut reference = pex_mesh::Trace::default();
    mesh.qualify(mesh.synthetic(), "synthetic", &mut reference)?;
    mesh.qualify(parsed(&mesh)?, "DSPF", &mut reference)?;
    Ok(())
}

#[test]
fn dspf_matches_synthetic() -> Result<()> {
    compare(256)
}

#[cfg(not(debug_assertions))]
#[test]
fn qualify_100k() -> Result<()> {
    compare(102_400)?;
    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status")?;
        let peak = status
            .lines()
            .find_map(|line| line.strip_prefix("VmHWM:"))
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<usize>()?;
        eprintln!("VmHWM={peak} KiB");
        assert!((1..2 * 1024 * 1024).contains(&peak));
    }
    Ok(())
}

#[test]
#[cfg(target_os = "linux")]
fn elab_1m25_subckt_and_spef() -> Result<()> {
    use std::{collections::BTreeMap, sync::Arc, time::Instant};
    let large = std::env::var_os("M36_ELAB_CHILD").is_some();
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("ldo.sp");
    let spef = dir.0.join("wire.spef");
    std::fs::write(
        &path,
        "LDO\n.include top.inc\nVrail supply 0 1\nXldo supply out TOP\n.tran 1n 2n\n.end\n",
    )?;
    let mut inc = BufWriter::new(File::create(dir.0.join("top.inc"))?);
    writeln!(inc, ".subckt TOP in out\nRtop in n0 1")?;
    if !large {
        // Distinct conductance magnitudes expose reordered duplicate sums.
        writeln!(
            inc,
            "Ra n0 n1 1
Rb n0 n1 1e16
Rc n0 n1 1e16
Ca n0 0 1p
Cb n0 0 2e-28
Rexpr n1 n2 {{1+2}}"
        )?;
    }
    let count = if large { 624999 } else { 512 };
    for i in 0..count {
        writeln!(inc, "R{i} n{i} n{} 1k\nC{i} n{i} 0 2.4f", i + 1)?;
    }
    writeln!(inc, "Rout n{count} out 1\n.ends TOP")?;
    drop(inc);
    std::fs::write(&spef,"*SPEF\n*DIVIDER /\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET out 3\n*CAP\n1 out:1 3\n*RES\n1 out out:1 10\n*END\n")?;
    let start = Instant::now();
    let net = Arc::new(Network::load(&spef)?);
    let cards = crate::cards::Cards::load(&path)?;
    let flags = BTreeMap::new();
    let plan = crate::deck::DeckPlan::new(&cards, &flags, Some(net.clone()))?;
    let point = plan.point(0, &Default::default())?;
    let c = point.circuit()?;
    assert!(cards.lines.len() < 32);
    assert!(cards.full_lines.get().is_none());
    assert_eq!(point.node_name("XLDO.N0")?, "xldo.n0");
    assert!(c.node("out:1").is_some());
    assert!(c.node(&format!("xldo.n{count}")).is_some());
    if large {
        let elapsed = start.elapsed();
        let status = std::fs::read_to_string("/proc/self/status")?;
        let peak = status
            .lines()
            .find(|l| l.starts_with("VmHWM:"))
            .unwrap()
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse::<usize>()?;
        eprintln!("1.25M include + SPEF {elapsed:?}, peak {peak} KiB");
        assert!(elapsed.as_secs_f64() <= 30. && peak <= 2 * 1024 * 1024);
    } else {
        let flat = zams_solve::SpiceTemplate::from_file(&path)?.point_flat(0)?;
        let builder = point.builder_from(&flat)?;
        // builder_from already stamps the extraction.
        let reference = builder.build()?;
        for i in 0..=count {
            let name = format!("xldo.n{i}");
            assert_eq!(reference.node(&name), c.node(&name));
        }
        let bits = |m: zams_solve::linear::Matrix| {
            (0..m.dim())
                .map(|i| {
                    m.row(i)
                        .iter()
                        .map(|&(j, v)| (j, v.to_bits()))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let (g, q) = c.jacobians(0., &c.initial())?;
        let (rg, rq) = reference.jacobians(0., &reference.initial())?;
        assert_eq!(bits(g), bits(rg));
        assert_eq!(bits(q), bits(rq));
        let mut config = point.noise_config(&c, &flags, 2e-9)?;
        assert!(config.spd_ldlt);
        config.uic = true;
        let mut sim = zams_solve::Simulator::new(c, config, vec![], true)?;
        sim.step(1e-9)?;
        assert!(sim.circuit.ldlt_stats().0 > 0);
        assert!(std::process::Command::new(std::env::current_exe()?)
            .args(["elab_1m25_subckt_and_spef", "--nocapture"])
            .env("M36_ELAB_CHILD", "1")
            .status()?
            .success());
    }
    Ok(())
}

fn audiodac(w: usize, enabled: bool) -> Result<(zams_solve::Simulator, zams_solve::Node)> {
    use std::collections::BTreeMap;
    use zams_solve::{Config, Simulator};
    let spef = std::env::var("M36_AUDIODAC")?;
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../bench/real/stimuli/audiodac.sp");
    let flags = BTreeMap::new();
    let deck = crate::deck::load_transient_deck(&path, &flags)?;
    // The route stimulus has no cell instances. Stamp the standalone
    // network directly, leaving undriven neighbor pins unloaded.
    let mut builder = deck.builder()?;
    let network = Network::load(std::path::Path::new(&spef))?;
    network.stamp(&mut builder)?;
    let c = deck.finish_circuit(builder)?;
    let probe = c.node("clkbuf_0_clk_i:a").ok_or("missing receiver")?;
    let sim = Simulator::new(
        c,
        Config {
            spd_ldlt: enabled,
            osdi_workers: w,
            uic: true,
            // Use the stimulus's 10 ps grid for both backends. Fixed
            // coefficients exercise factor reuse between source edges.
            adaptive: false,
            initial_step: 1e-11,
            max_step: 1e-11,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    Ok((sim, probe))
}

#[test]
#[ignore = "requires the pinned rs2_audiodac_spef extraction"]
fn audiodac_histogram() -> Result<()> {
    let (mut sim, _) = audiodac(1, true)?;
    sim.step(1e-11)?;
    eprintln!(
        "audiodac hits, retries, widths 1..=32 {:?}",
        sim.circuit.ldlt_stats()
    );
    Ok(())
}

#[test]
#[ignore = "requires the pinned rs2_audiodac_spef extraction"]
fn audiodac_e2e_ab() -> Result<()> {
    use std::time::Instant;
    let mut ship = true;
    for w in [1, 20] {
        let mut times = [Vec::new(), Vec::new()];
        let mut reference = Vec::<f64>::new();
        for j in 0..3 {
            for mode in [j % 2, 1 - j % 2] {
                let start = Instant::now();
                let (mut sim, probe) = audiodac(w, mode == 1)?;
                let mut trace = Vec::new();
                while sim.time < 1e-9 {
                    let (step, _) = sim.step(1e-9)?;
                    while trace.len() < 100 {
                        let time = (trace.len() + 1) as f64 * 1e-11;
                        if time > step.end {
                            break;
                        }
                        trace.push(
                            step.node_at(probe, (time - step.start) / (step.end - step.start)),
                        );
                    }
                }
                assert_eq!(trace.len(), 100);
                assert!(trace.iter().any(|&v| v > 1.));
                let elapsed = start.elapsed().as_secs_f64();
                times[mode].push(elapsed);
                let t = sim.circuit.newton_timing();
                eprintln!("audiodac {w}T mode={mode} elapsed={elapsed} factor={:?} refactor={:?} solve={:?} ldlt={:?}",t.lu_factor_time,t.lu_refactor_time,t.lu_solve_time,sim.circuit.ldlt_stats());
                if reference.is_empty() {
                    reference = trace
                } else {
                    assert!(trace
                        .iter()
                        .zip(&reference)
                        .all(|(a, b)| (a - b).abs() <= 0.005));
                }
            }
        }
        let [lu, spd] = times.each_mut().map(|t| {
            t.sort_by(f64::total_cmp);
            t[1]
        });
        eprintln!("audiodac {w}T median speedup {}", lu / spd);
        ship &= lu / spd >= 1.7;
    }
    assert!(ship);
    Ok(())
}

#[test]
fn m36_stream_flat_include_lib_and_continuations() -> Result<()> {
    use crate::{cards::Cards, deck::DeckPlan};
    use std::collections::BTreeMap;
    use std::fmt::Write as _;

    let dir = crate::Scratch::new()?;
    let path = dir.0.join("flat.sp");
    let lib = dir.0.join("corner.lib");
    let run = |start: usize| {
        let mut text = String::new();
        for i in start..start + 150 {
            writeln!(
                text,
                " R{i} n{i} n{} 1k ; series\r\n C{i} n{} GND 2.4f\r",
                i + 1,
                i + 1
            )
            .unwrap();
        }
        text
    };
    std::fs::write(&path, format!("flat\n.param rv=10\nV1 n0 0 1\n{}.include other.inc\n.lib corner.lib TT\nRend n450 gnd\n* comment\n+ {{rv+1}}\n.tran 1n 2n uic\n.end\n",run(0)))?;
    std::fs::write(dir.0.join("other.inc"), run(150))?;
    let selected = format!(".lib unused\n{}.endl\n.lib tt\n{}", run(0), run(300));
    std::fs::write(&lib, format!("{selected}.endl\n"))?;
    let flags = BTreeMap::new();
    let simulate = |cards: &Cards| -> Result<_> {
        let plan = DeckPlan::new(cards, &flags, None)?;
        let point = plan.point(0, &Default::default())?;
        assert!(point.uic);
        let c = point.circuit()?;
        let mut config = point.noise_config(&c, &flags, 2e-9)?;
        config.uic = true;
        let mut sim = zams_solve::Simulator::new(c, config, vec![], true)?;
        sim.step(1e-9)?;
        Ok(sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>())
    };
    let load = || Cards::load_with_line_meters(&path, false, Some("tran"), false);
    let eager = || -> Result<Cards> {
        let mut cards = Cards {
            analysis: Some("tran".into()),
            ..Default::default()
        };
        Cards::load_root(&mut cards, &path, Some("tran"), None)?;
        Ok(cards)
    };
    let ordinary = eager()?;
    let reference = simulate(&ordinary)?;
    assert_eq!(ordinary.lines.len(), 904);
    for _ in 0..2 {
        let cards = load()?;
        assert_eq!(cards.rc_runs.len(), 3);
        assert!(cards.lines.len() < 16);
        assert_eq!(simulate(&cards)?, reference);
        assert!(cards.full_lines.get().is_none());
        assert!(cards
            .spice_lines()?
            .iter()
            .map(|l| (&l.text, &l.source))
            .eq(ordinary.lines.iter().map(|l| (&l.text, &l.source))));
    }
    // Eager CLI cards can still be packed by the solver. Grouped pins
    // force the ordinary device parser for an independent bit comparison.
    let mut unpacked = ordinary;
    for line in &mut unpacked.lines {
        if line.text.starts_with(['R', 'C']) {
            let mut fields = line.text.split_whitespace();
            let (cmd, p, n, value) = (
                fields.next().unwrap(),
                fields.next().unwrap(),
                fields.next().unwrap(),
                fields.next().unwrap(),
            );
            assert!(fields.next().is_none());
            line.text = format!("{cmd} ({p} {n}) {value}");
        }
    }
    assert_eq!(simulate(&unpacked)?, reference);

    // A continuation can also amend an otherwise complete literal.
    // In that case the normal parameter-aware path must see the change.
    let original = std::fs::read_to_string(&path)?;
    std::fs::write(
        &path,
        original.replace(".include", "* comment\n+ m=2\n.include"),
    )?;
    let continued = load()?;
    assert_eq!(simulate(&continued)?, simulate(&eager()?)?);
    assert!(continued
        .spice_lines()?
        .iter()
        .any(|line| line.text.ends_with("2.4f m=2")));
    std::fs::write(&path, original)?;

    // Duplicate inside a streamed library run, first declared in an include.
    std::fs::write(
        &lib,
        format!("{}.endl\n", selected.replace("C390 ", "c170 ")),
    )?;
    let diagnostic = |cards: &Cards| simulate(cards).unwrap_err().to_string();
    let message = diagnostic(&load()?);
    assert_eq!(message, diagnostic(&eager()?));
    assert!(
        message.contains("corner.lib:485") && message.contains("other.inc:42"),
        "{message}"
    );

    // A selected subcircuit must retain the instance site as well.
    std::fs::write(&path, "cell\nV1 n0 0 1\n.subckt mesh n0\n.include other.inc\n.lib corner.lib TT\n.ends\nX1 n0 mesh\n.tran 1n 2n uic\n.end\n")?;
    let message = diagnostic(&load()?);
    assert_eq!(message, diagnostic(&eager()?));
    assert!(
        message.contains("flat.sp:7") && message.contains("corner.lib:485"),
        "{message}"
    );
    Ok(())
}
