//! Release clamped DC initial conditions through the differentiated jump.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::fmt::Write;
use zams_solve::{linear::Backend, parse_netlist, parse_spice_str, Result, Simulator, SpiceDeck};

struct Run {
    digest: u64,
    rises_ps: Vec<f64>,
    last: f64,
    samples: Vec<f64>,
}

fn spice(cards: &str) -> Result<SpiceDeck> {
    parse_spice_str(cards, Some(&osdi_dir::osdi_dir()))
}

// The CLI extracts ic= before passing capacitor cards to the solver.
fn load_ic(cards: &str, volts: f64) -> Result<SpiceDeck> {
    let mut deck = spice(cards)?;
    deck.capacitor_ic.insert("cl".into(), volts);
    Ok(deck)
}

fn simulator(deck: &SpiceDeck, workers: usize, cold_start: bool) -> Result<(Simulator, f64, f64)> {
    let (interval, stop) = deck.tran.unwrap();
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    config.tral = None;
    if cold_start {
        config.uic = false;
    }
    let dc = !cold_start && !config.uic;
    // SAFETY: only built-ins, in-tree fixtures and trusted test bundle models.
    let sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], dc)?;
    Ok((sim, interval, stop))
}

fn simulate(deck: &SpiceDeck, workers: usize, node: &str, threshold: f64) -> Result<Run> {
    let (mut sim, interval, stop) = simulator(deck, workers, false)?;
    let probe = sim.circuit.node(node).unwrap();
    let a = probe.0;
    let count = (stop / interval).round() as usize;
    let mut samples = Vec::with_capacity(count);
    let mut rises_ps = vec![];
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        while samples.len() < count && ((samples.len() + 1) as f64 * interval).min(stop) <= step.end
        {
            let time = ((samples.len() + 1) as f64 * interval).min(stop);
            samples.push(step.node_at(probe, (time - step.start) / (step.end - step.start)));
        }
        let (v0, v1) = (step.first[a], step.last[a]);
        if v0 < threshold && v1 >= threshold {
            let fraction = (threshold - v0) / (v1 - v0);
            rises_ps.push((step.start + (step.end - step.start) * fraction) * 1e12);
        }
    }
    Ok(Run {
        digest: sim.trajectory_digest().unwrap(),
        rises_ps,
        last: sim.x[a],
        samples,
    })
}

fn deterministic(cards: &str, threshold: f64) -> Result<Run> {
    deterministic_probe(&spice(cards)?, "a", threshold, &[4, 8, 20])
}

fn deterministic_probe(
    deck: &SpiceDeck,
    node: &str,
    threshold: f64,
    other_workers: &[usize],
) -> Result<Run> {
    let reference = simulate(deck, 1, node, threshold)?;
    for &workers in other_workers {
        // The digest covers time and every state at every accepted step.
        let run = simulate(deck, workers, node, threshold)?;
        assert_eq!(reference.digest, run.digest, "{workers}T");
        assert!(
            reference
                .samples
                .iter()
                .map(|v| v.to_bits())
                .eq(run.samples.iter().map(|v| v.to_bits())),
            "{node} samples differ at {workers}T"
        );
    }
    Ok(reference)
}

fn check_ring(cards: &str, threshold: f64, expected_ps: f64) -> Result<()> {
    let run = deterministic(cards, threshold)?;
    let rises = run.rises_ps;
    assert!(rises.len() >= 4, "insufficient rising edges: {rises:?}");
    // Skip startup and check two consecutive settled periods against ngspice.
    for pair in rises.windows(2).rev().take(2) {
        let period = pair[1] - pair[0];
        assert!(
            (period - expected_ps).abs() < 0.5,
            "{period} ps vs {expected_ps} ps"
        );
    }
    Ok(())
}

fn available(files: &[&str]) -> bool {
    for name in files {
        let path = osdi_dir::osdi_dir().join(name);
        if !path.is_file() {
            eprintln!("skipping optional model, missing {}", path.display());
            return false;
        }
    }
    true
}

// The bundle's flattened mos_tt cards use the single-finger geometries below.
const IHP: &str = "oracle/models/ihp_sg13g2_lv_flat_tt.mod";
const PSP: &str = "osdi/psp103.osdi";

fn ihp(nodes: &str, startup: &str) -> String {
    ihp_deck(nodes, startup, ".tran 1p 1.2n 0 2p")
}

fn ihp_deck(nodes: &str, startup: &str, transient: &str) -> String {
    let mut cards = format!(
        "IHP SG13G2
.include {IHP}
pre_osdi {PSP}
.option reltol=1e-4
Vdd dd 0 1.2
{startup}
"
    );
    let mut gate = if nodes.len() == 1 {
        'i'
    } else {
        nodes.chars().last().unwrap()
    };
    for out in nodes.chars() {
        writeln!(cards, "Np{out} {out} {gate} dd dd sg13g2_lv_pmos_psp w=1u l=0.13u nf=1 mult=1 as=3.4e-13 ad=3.4e-13 ps=2.68u pd=2.68u ngcon=2").unwrap();
        writeln!(cards, "Nn{out} {out} {gate} 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2").unwrap();
        gate = out;
    }
    writeln!(cards, "{transient}\n.end").unwrap();
    cards
}

#[test]
fn ihp_inverter() -> Result<()> {
    if !available(&[IHP, PSP]) {
        return Ok(());
    }
    let cards = ihp(
        "a",
        "Vin i 0 pulse(0 1.2 100p 10p 10p 200p 2n)\n.ic v(a)=0\nCa a 0 5f",
    );
    let run = deterministic(&cards, 0.6)?;
    assert_eq!(run.rises_ps.len(), 2);
    assert!(run.rises_ps[0] < 100. && run.rises_ps[1] > 300. && run.last > 1.15);
    Ok(())
}

#[test]
fn ihp_ring3() -> Result<()> {
    if !available(&[IHP, PSP]) {
        return Ok(());
    }
    check_ring(&ihp("abc", ".ic v(a)=0"), 0.6, 158.9)
}

#[test]
fn ihp_ring5() -> Result<()> {
    if !available(&[IHP, PSP]) {
        return Ok(());
    }
    check_ring(&ihp("abcde", ".ic v(a)=0"), 0.6, 272.8)
}

#[test]
fn ihp_pulse_start_without_ic() -> Result<()> {
    if !available(&[IHP, PSP]) {
        return Ok(());
    }
    check_ring(
        &ihp("abc", "Ik a 0 PULSE(0 50u 10p 1p 1p 50p 1)"),
        0.6,
        158.9,
    )
}

fn sky130() -> Option<String> {
    let root = "pdk_models/sky130-models";
    let lod = format!("{root}/models/parameters/lod.spice");
    if !available(&["osdi/bsim4_ecl.osdi", &lod]) {
        return None;
    }
    let mut header = format!(
        "SKY130 ring
.include {lod}
pre_osdi osdi/bsim4_ecl.osdi
.option reltol=1e-4
Vdd dd 0 1.8
"
    );
    for fet in ["nfet_01v8", "pfet_01v8"] {
        let base = format!("{root}/cells/{fet}/sky130_fd_pr__{fet}__");
        if !available(&[&format!("{base}tt.pm3.spice")]) {
            return None;
        }
        for corner in ["tt", "mismatch"] {
            let path = format!("{base}{corner}.corner.spice");
            if !available(&[&path]) {
                return None;
            }
            writeln!(header, ".include {path}").unwrap();
        }
    }
    Some(header)
}

fn inverter(cards: &mut String, out: &str, gate: &str) {
    writeln!(
        cards,
        "Xp{out} {out} {gate} dd dd sky130_fd_pr__pfet_01v8 w=2u l=0.15u"
    )
    .unwrap();
    writeln!(
        cards,
        "Xn{out} {out} {gate} 0 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u"
    )
    .unwrap();
}

fn sky_ring(header: &str, nodes: &str, startup: &str) -> String {
    let mut cards = header.to_string();
    for (gate, out) in nodes.chars().zip(nodes.chars().cycle().skip(1)) {
        inverter(&mut cards, &out.to_string(), &gate.to_string());
    }
    writeln!(cards, "{startup}\n.tran 2p 1n\n.end").unwrap();
    cards
}

#[test]
fn sky130_loaded_ring3() -> Result<()> {
    let Some(mut header) = sky130() else {
        return Ok(());
    };
    header.push_str(".ic v(a)=0\n");
    // Both orderings exercise cancellation, with different Markowitz pivots.
    for n_first in [true, false] {
        let mut cards = header.clone();
        for (out, gate) in [("a", "c"), ("b", "a"), ("c", "b")] {
            let n = format!("Xn{out} {out} {gate} 0 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u");
            let p = format!("Xp{out} {out} {gate} dd dd sky130_fd_pr__pfet_01v8 w=2u l=0.15u");
            let (first, second) = if n_first { (n, p) } else { (p, n) };
            writeln!(cards, "{first}\n{second}\nC{out} {out} 0 5f").unwrap();
        }
        cards.push_str(".tran 1p 1.2n 0 2p\n.end\n");
        check_ring(&cards, 0.9, 229.2)?;
    }
    Ok(())
}

// ngspice-47, reltol=1e-4. The fixtures store microvolts, linearly
// interpolated onto each deck's print grid, starting at the first interval.
fn waveform(deck: &SpiceDeck, node: &str, reference: &str, tolerance: f64) -> Result<()> {
    let run = deterministic_probe(deck, node, 0.9, &[4, 8])?;
    let expected = reference
        .split_whitespace()
        .map(|v| v.parse::<f64>().unwrap() * 1e-6);
    assert_eq!(run.samples.len(), expected.clone().count());
    let mut max_error = 0_f64;
    for (i, (v, target)) in run.samples.iter().zip(expected).enumerate() {
        max_error = max_error.max((v - target).abs());
        assert!(
            (v - target).abs() <= tolerance,
            "{node} at sample {}: {v} V vs {target} V",
            i + 1
        );
    }
    eprintln!(
        "{node} max error {max_error:e} V, 1T/4T/8T digest {:016x}",
        run.digest
    );
    Ok(())
}

fn period(cards: &str, expected: f64) -> Result<f64> {
    let rises = deterministic_probe(&spice(cards)?, "a", 0.9, &[4, 8])?.rises_ps;
    assert!(rises.len() >= 3, "insufficient rising edges: {rises:?}");
    let settled = (rises.last().unwrap() - rises[1]) / (rises.len() - 2) as f64;
    assert!(
        (settled - expected).abs() < 0.5,
        "{settled} ps vs {expected} ps"
    );
    Ok(settled)
}

fn capless(nodes: &str, expected: f64) -> Result<()> {
    let Some(header) = sky130() else {
        return Ok(());
    };
    let ic = period(&sky_ring(&header, nodes, ".ic v(a)=0"), expected)?;
    let kick = period(
        &sky_ring(&header, nodes, "Ik a 0 PULSE(0 50u 10p 1p 1p 50p 1)"),
        expected,
    )?;
    assert!((ic - kick).abs() < 1e-4 * kick, "{ic} ps vs kick {kick} ps");
    Ok(())
}

#[test]
fn b2_capless_ring3() -> Result<()> {
    capless("abc", 118.25)
}

#[test]
fn b2_capless_ring5() -> Result<()> {
    capless("abcde", 202.16)
}

#[test]
fn b2_capless_ring7() -> Result<()> {
    capless("abcdefg", 283.28)
}

fn latch() -> Option<String> {
    let mut cards = sky130()?;
    inverter(&mut cards, "qb", "q");
    inverter(&mut cards, "q", "qb");
    Some(cards)
}

#[test]
fn b2_sram() -> Result<()> {
    let Some(mut cards) = latch() else {
        return Ok(());
    };
    cards.push_str(
        "XA0 bl wl q 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u
XA1 blb wl qb 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u
Vwl wl 0 PULSE(0 1.8 50p 10p 10p 200p 1n)
Cb bl 0 5f
Cbb blb 0 5f
.ic v(q)=0 v(qb)=1.8 v(bl)=1.8 v(blb)=1.8
.tran 2p 500p
.end\n",
    );
    waveform(
        &spice(&cards)?,
        "bl",
        include_str!("../support/ng47_sky_sram.txt"),
        5e-3,
    )
}

fn nand(cards: &mut String, out: &str, gate: &str) {
    writeln!(
        cards,
        "XPna {out} {gate} dd dd sky130_fd_pr__pfet_01v8 w=2u l=0.15u
XPnb {out} en dd dd sky130_fd_pr__pfet_01v8 w=2u l=0.15u
XNna {out} {gate} x 0 sky130_fd_pr__nfet_01v8 w=2u l=0.15u
XNnb x en 0 0 sky130_fd_pr__nfet_01v8 w=2u l=0.15u"
    )
    .unwrap();
}

#[test]
fn b2_nand_ring() -> Result<()> {
    let Some(mut cards) = sky130() else {
        return Ok(());
    };
    cards.push_str("Ven en 0 1.8\n");
    nand(&mut cards, "b", "a");
    inverter(&mut cards, "c", "b");
    inverter(&mut cards, "a", "c");
    cards.push_str(".ic v(a)=0\n.tran 2p 1n\n.end\n");
    period(&cards, 128.86)?;
    Ok(())
}

#[test]
fn b2_weak_caps() -> Result<()> {
    let Some(header) = sky130() else {
        return Ok(());
    };
    for (cap, expected) in [("1e-18", 118.27), ("1e-20", 118.25), ("1e-22", 118.25)] {
        let start = format!(".ic v(a)=0\nCa a 0 {cap}\nCb b 0 {cap}\nCc c 0 {cap}");
        period(&sky_ring(&header, "abc", &start), expected)?;
    }
    Ok(())
}

#[test]
fn c1_coupled_ring() -> Result<()> {
    let Some(header) = sky130() else {
        return Ok(());
    };
    period(&sky_ring(&header, "abc", ".ic v(a)=0\nCc a b 1f"), 138.82)?;
    Ok(())
}

#[test]
fn c1_latch() -> Result<()> {
    let Some(mut cards) = latch() else {
        return Ok(());
    };
    cards.push_str(".ic v(q)=0.95 v(qb)=0.85\n.tran 1p 300p\n.end\n");
    waveform(
        &spice(&cards)?,
        "q",
        include_str!("../support/ng47_sky_latch.txt"),
        1e-3,
    )
}

#[test]
fn c1_ihp_ring_uic() -> Result<()> {
    if !available(&[IHP, PSP]) {
        return Ok(());
    }
    let cards = ihp_deck(
        "bca",
        "",
        "Ca a 0 5f
Cb b 0 5f
Cc c 0 5f
.ic v(a)=0 v(b)=1.2 v(c)=0 v(dd)=1.2
.tran 0.5p 400p uic",
    );
    // ngspice-47, same .ic and transient grid with uic omitted.
    waveform(
        &spice(&cards)?,
        "a",
        include_str!("../support/ng47_ihp_ring3cap_dc.txt"),
        1e-3,
    )
}

fn discharge() -> Option<String> {
    let mut cards = sky130()?;
    cards.push_str(
        "XA out g 0 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u
Vg g 0 1.8
Cl out 0 100f
.tran 10p 2n uic
.end\n",
    );
    Some(cards)
}

#[test]
fn c2_discharge_uic() -> Result<()> {
    let Some(cards) = discharge() else {
        return Ok(());
    };
    waveform(
        &load_ic(&cards, 1.8)?,
        "out",
        include_str!("../support/ng47_sky_dis_uic.txt"),
        0.5e-3,
    )
}

// Exercise the OSDI solver path even without a PDK installation.
fn passive_uic(cards: &str, volts: f64) -> Result<SpiceDeck> {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    let library = native::build_dir().join("resistor.osdi");
    native::compile(&source, &library, &[]);
    let mut deck = load_ic(cards, volts)?;
    deck.libraries.push(library);
    Ok(deck)
}

#[test]
fn c2_lc_tank_uic_preserves_late_amplitude() -> Result<()> {
    let deck = passive_uic(
        "5 GHz tank
.model rm resistor r=1g
Nr a 0 rm
L1 a 0 1n
Cl a 0 1.013212p
.option reltol=1e-5
.tran 100n 300n uic
.end",
        0.3,
    )?;
    let (mut sim, _, stop) = simulator(&deck, 1, false)?;
    let a = sim.circuit.node("a").unwrap();
    // The print grid aliases the oscillation. Measure accepted endpoints.
    let mut peak = 0_f64;
    while sim.time < stop {
        sim.step(stop)?;
        if sim.time >= 200e-9 {
            peak = peak.max(sim.voltage(a).abs());
        }
    }
    eprintln!("late tank amplitude {peak} V");
    assert!(peak >= 0.295, "late tank amplitude {peak} V");
    Ok(())
}

#[test]
fn c2_passive_rc_uic_obeys_lte_with_unrelated_osdi() -> Result<()> {
    let deck = passive_uic(
        "RC discharge
.model rm resistor r=1g
Nr spare 0 rm
R1 a 0 1k
Cl a 0 1p
.option method=be
.tran 1n 1n uic
.end",
        1.,
    )?;
    let mut config = deck.transient_config()?;
    config.initial_step = 1e-9;
    config.rtol = 1e-10;
    config.atol = 1e-12;
    // SAFETY: the resistor is compiled from the in-tree test fixture.
    let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], false)?;
    sim.advance(1e-9)?;
    let v = sim.voltage(sim.circuit.node("a").unwrap());
    eprintln!("RC at 1 ns {v} V");
    assert!((v - (-1_f64).exp()).abs() < 1e-3, "RC at 1 ns: {v} V");
    Ok(())
}

#[test]
fn c2_coarse_sky130_latch_uic_resolves() -> Result<()> {
    let Some(mut cards) = latch() else {
        return Ok(());
    };
    cards.push_str("Cq q 0 5f\nCqb qb 0 5f\n.tran 100n 2u uic\n.end\n");
    let mut deck = spice(&cards)?;
    deck.capacitor_ic.insert("cq".into(), 1.);
    deck.capacitor_ic.insert("cqb".into(), 0.8);
    let run = deterministic_probe(&deck, "q", 0.9, &[4, 8])?;
    eprintln!("latch Q at 2 us {} V", run.last);
    assert!((run.last - 1.8).abs() < 1e-3, "Q = {} V", run.last);
    Ok(())
}

#[test]
fn c2_api_cold_start_does_not_escape() -> Result<()> {
    let Some(cards) = discharge() else {
        return Ok(());
    };
    let deck = load_ic(&cards, 1.8)?;
    // Both starts project the same capacitor IC without DC. Only explicit
    // UIC returns to the first converged step after crossing the threshold.
    for workers in [1, 4, 8] {
        let (mut cold, _, stop) = simulator(&deck, workers, true)?;
        let (mut uic, _, _) = simulator(&deck, workers, false)?;
        assert!(!cold.config.uic && uic.config.uic);
        let first = cold.config.initial_step.min(cold.config.max_step);
        cold.step(stop)?;
        uic.step(stop)?;
        assert!(cold.time < first / 4096.);
        assert_eq!(uic.time, first);
    }
    Ok(())
}

#[test]
#[ignore = "inverter uic still hits the Newton limit after accepting a tiny step inside the access-resistance layer"]
fn c2_inverter_uic() -> Result<()> {
    let Some(mut cards) = sky130() else {
        return Ok(());
    };
    inverter(&mut cards, "out", "in");
    cards.push_str("Vin in 0 0\nCl out 0 5f\n.tran 2p 200p uic\n.end\n");
    waveform(
        &load_ic(&cards, 0.)?,
        "out",
        include_str!("../support/ng47_sky_inv_uic.txt"),
        2e-3,
    )
}

#[test]
fn corner_nand_trbdf2() -> Result<()> {
    let Some(mut cards) = sky130() else {
        return Ok(());
    };
    cards.push_str(
        ".option method=trbdf2
Vin in 0 PULSE(0 1.8 50p 10p 10p 200p 500p)
Ven en 0 PULSE(0 1.8 20p 10p 10p 700p 2n)\n",
    );
    nand(&mut cards, "y", "in");
    cards.push_str(".tran 2p 1n\n.end\n");
    let run = deterministic_probe(&spice(&cards)?, "y", 0.9, &[4, 8])?;
    assert!(!run.rises_ps.is_empty());
    Ok(())
}

#[test]
fn builtin_inverter_without_ic() -> Result<()> {
    let cards = "MOS1 inverter
Vdd dd 0 1.2
Vin in 0 pulse(1.2 0 10p 1p 1p 1n 2n)
.model n nmos level=1 vto=0.4 kp=200u
.model p pmos level=1 vto=-0.4 kp=100u
Mn a in 0 0 n w=2u l=1u
Mp a in dd dd p w=4u l=1u
Ca a 0 5f
.tran 1p 300p
.end\n";
    let run = deterministic(cards, 0.6)?;
    assert!(run.last > 1.15);
    // Captured before either fallback was introduced (36573f10).
    #[cfg(all(target_os = "linux", target_arch = "x86_64", target_env = "gnu"))]
    assert_eq!(run.digest, 0x5efd_c223_ed84_4d8d);
    Ok(())
}

#[test]
fn tiny_capacitance_drives_the_same_buffer_current_across_the_markowitz_cutoff() -> Result<()> {
    // At zero charge the 1 mΩ shunt carries no current. The entire 1 µA
    // charges Ca, and the unity-gain buffer must charge Cb at the same rate.
    for n in [3, 33] {
        let mut cards =
            String::from("I1 0 a 1u\nRa a 0 1m\nCa a 0 1e-16\nEbuf b 0 a 0 1\nCb b 0 1e-16\n");
        // Independent shunts put the larger [x, x'] system above 64 columns.
        for i in 3..n {
            writeln!(cards, "R{i} x{i} 0 1k").unwrap();
        }
        let circuit = parse_netlist(&cards)?;
        let x = circuit.initial();
        assert_eq!(x.len(), n);
        let state = circuit.jump_with_charge(0., &x, &vec![0.; n], &Backend::Auto)?;
        let branch = circuit.branch("ebuf").unwrap();
        assert_eq!(state[branch.0], -1e-6);
    }
    Ok(())
}

#[test]
fn differentiated_jump_reports_incompatible_charge_without_empty_source_column() -> Result<()> {
    let circuit = parse_netlist("Vdd a 0 1\nCa a 0 1p")?;
    let x = circuit.initial();
    let charge = vec![0.; x.len()];
    let err = circuit
        .jump_with_charge(0., &x, &charge, &Backend::Auto)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("incompatible charge and algebraic constraints"),
        "{err}"
    );
    assert!(
        !err.contains("columns [") && !err.contains("i(vdd)"),
        "{err}"
    );
    Ok(())
}

#[test]
fn capless_ring_adjoint_reports_unsupported_jump() -> Result<()> {
    use zams_api::AmsError::FloatingChargeGroupAdjoint;
    use zams_solve::adjoint::{AdjointTape, CellError, CellTape};

    let root = "pdk_models/sky130-models";
    let lod = format!("{root}/models/parameters/lod.spice");
    if !available(&["osdi/bsim4_ecl.osdi", &lod]) {
        return Ok(());
    }
    let mut cards = format!("Capless ring\n.include {lod}\npre_osdi osdi/bsim4_ecl.osdi\n.option reltol=1e-4\nVdd dd 0 1.8\n");
    for fet in ["nfet_01v8", "pfet_01v8"] {
        let base = format!("{root}/cells/{fet}/sky130_fd_pr__{fet}__");
        if !available(&[&format!("{base}tt.pm3.spice")]) {
            return Ok(());
        }
        for corner in ["tt", "mismatch"] {
            let path = format!("{base}{corner}.corner.spice");
            if !available(&[&path]) {
                return Ok(());
            }
            writeln!(cards, ".include {path}").unwrap();
        }
    }
    for (out, gate) in [("b", "a"), ("c", "b"), ("a", "c")] {
        writeln!(
            cards,
            "Xp{out} {out} {gate} dd dd sky130_fd_pr__pfet_01v8 w=2u l=0.15u"
        )
        .unwrap();
        writeln!(
            cards,
            "Xn{out} {out} {gate} 0 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u"
        )
        .unwrap();
    }
    cards.push_str(".ic v(a)=0\n.tran 2p 1n\n.end\n");
    let deck = parse_spice_str(&cards, Some(&osdi_dir::osdi_dir()))?;
    // SAFETY: only libraries in the trusted optional model bundle.
    let circuit = unsafe { deck.build_circuit()? };
    let mut sim = Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
    // Explicitly release the clamp, as the CLI does before recording.
    sim.jump()?;
    assert_eq!(
        AdjointTape::record(&mut sim, 2e-12).err(),
        Some(FloatingChargeGroupAdjoint)
    );
    assert_eq!(
        CellTape::record(&mut sim, 2e-12, &[], |_, _| vec![]).err(),
        Some(CellError::Solver(FloatingChargeGroupAdjoint))
    );
    Ok(())
}
