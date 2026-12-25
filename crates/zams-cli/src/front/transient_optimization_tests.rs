use super::*;

fn point(
    text: &str,
    probes: &[crate::deck::Probe],
    rc: bool,
) -> Result<(SpiceDeck, OptimizationStats)> {
    optimized_point(text, probes, true, rc)
}

fn optimized_point(
    text: &str,
    probes: &[crate::deck::Probe],
    fold: bool,
    rc: bool,
) -> Result<(SpiceDeck, OptimizationStats)> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("fold.sp");
    std::fs::write(&path, format!("fold\n{text}\n.tran 1n 10n\n.end\n"))?;
    let cards = Cards::load(&path)?;
    let mut template = Template::new(&cards, 0)?;
    let mut opts = TransientOptions::new(fold, rc.then_some(1e9), 1, None);
    opts.protect_outputs(probes, false);
    template.enable_optimizations(opts)?;
    let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
    Ok((deck, template.take_optimizations(0)?))
}

fn mx_point(text: &str, probes: &[crate::deck::Probe]) -> Result<(SpiceDeck, OptimizationStats)> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("mx.sp");
    std::fs::write(&path, format!("mx\n{text}\n.tran 1n 10n\n.end\n"))?;
    let cards = Cards::load(&path)?;
    let mut template = Template::new(&cards, 0)?;
    let mut opts = TransientOptions::new(true, Some(1e10), 1, None);
    opts.enable_mx_lumping(true, false);
    opts.protect_outputs(probes, false);
    template.enable_optimizations(opts)?;
    let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
    Ok((deck, template.take_optimizations(0)?))
}

#[test]
fn mx_lumping_requires_explicit_preset_and_reduced_newton() {
    // Folding and an explicit --rc-fmax alone also describe ax.
    let mut options = TransientOptions::new(true, Some(1e10), 1, None);
    assert!(!options.lump_caps);
    options.enable_mx_lumping(false, true);
    assert!(!options.lump_caps && !options.profile_lumping);
    options.enable_mx_lumping(true, true);
    assert!(options.lump_caps && options.profile_lumping);
}

#[test]
fn mx_lumping_preserves_probes_mim_sensitive_and_floating_nodes() -> Result<()> {
    let mut text = String::from(
        ".model nch nmos level=1\nMa a 0 0 0 nch l=150n\nCa a 0 10p\n.save v(saved)\n",
    );
    for n in [
        "out", "saved", "vTopp3", "vTopn3", "mycomp", "big", "plate", "small",
    ] {
        let value = if n == "big" { "20f" } else { "2f" };
        writeln!(
            text,
            "M{n} {n} 0 0 0 nch l=0.15u\nCg{n} {n} 0 10p\nCedge{n} a {n} {value}"
        )
        .unwrap();
    }
    text.push_str(".subckt cap_mim p n\nC1 p n 10p\n.ends\nX1 plate 0 cap_mim\n");
    // Both terminals must stay in the deck so TICER cannot move the
    // passives into a separate stamping network before inspection.
    text.push_str(
        "Ifloat floated 0 0\nIguard island 0 0\nRf floated island 1\nCf floated 0 1p\nCedgex floated a 1f\n",
    );
    let (deck, stats) = mx_point(&text, &[crate::deck::Probe::parse("v(out)")?])?;
    assert_eq!(stats.eliminated, 0);
    assert_eq!(stats.lumped_caps, 1);
    assert!(!deck.elements().iter().any(|e| e.name == "cedgesmall"));
    for n in [
        "out", "saved", "vtopp3", "vtopn3", "mycomp", "big", "plate", "x",
    ] {
        assert!(deck
            .elements()
            .iter()
            .any(|e| e.name == format!("cedge{n}")));
    }
    Ok(())
}

#[test]
fn mx_lumping_cmos_channels_exclude_gates_bulk_and_weak_storage() -> Result<()> {
    let chain = ".model nch nmos level=1
.model pch pmos level=1
Vdd rail 0 1
Vin input 0 0
Mn1 a input 0 0 nch l=150n
Mp1 a input rail rail pch l=150n
Mn2 b a 0 0 nch l=150n
Mp2 b a rail rail pch l=150n
Ca a 0 1p
Cb b 0 1p
Cdust a b 1f";
    // No extracted resistors are needed to reach either inverter output.
    let (deck, stats) = mx_point(chain, &[])?;
    assert_eq!(stats.lumped_caps, 1);
    assert_eq!(stats.eliminated, 0);
    assert!(stats.network.is_none());
    assert_eq!(
        deck.elements()
            .iter()
            .filter(|e| e.name.starts_with("cmxlump"))
            .count(),
        2
    );
    assert!(!deck.elements().iter().any(|e| e.name == "cdust"));

    let sky = SKY.replace("l=1u", "l=0.15u");
    let mut text =
        format!("{chain}\n{sky}\nVs s 0 0\nCd d 0 1p\nCsky d a 1f\nCg g 0 1p\nCgate g a 1f\n");
    text.push_str(
        "Mstore a floating 0 bulk nch l=150n\nRweak stored 0 1e12\nRlimit driven 0 1e8\n",
    );
    for node in ["floating", "bulk", "stored", "driven"] {
        writeln!(
            text,
            "M{node} b {node} 0 0 nch l=150n\nCload{node} {node} 0 1p\nC{node} {node} a 1f"
        )
        .unwrap();
    }
    let (deck, stats) = mx_point(&text, &[])?;
    assert_eq!(stats.lumped_caps, 2);
    let has = |name| deck.elements().iter().any(|e| e.name == name);
    assert!(!has("cdust") && !has("csky"));
    for name in ["cgate", "cfloating", "cbulk", "cstored", "cdriven"] {
        assert!(has(name), "{name}");
    }
    Ok(())
}

#[test]
fn mx_lumping_reduces_sky130_cmos_dust_with_zero_pex_edges() -> Result<()> {
    // Two inverter outputs with 0.4 fF each of gate-drain overlap.
    // PEX rounds some edges to zero and omits the MOS pin loads.
    let text = ".option scale=1u
.subckt sky130_fd_pr__nfet_01v8 d g s b w=1 l=0.15
Mn d g s b nch w={w} l={l}
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u cgdo=2e-10
.ends
.subckt sky130_fd_pr__pfet_01v8 d g s b w=1 l=0.15
Mp d g s b pch w={w} l={l}
.model pch.1 pmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u cgdo=2e-10
.ends
Vdd rail 0 1.8
Xna a 0 0 0 sky130_fd_pr__nfet_01v8
Xpa a 0 rail rail sky130_fd_pr__pfet_01v8
Xnb b 0 0 0 sky130_fd_pr__nfet_01v8
Xpb b 0 rail rail sky130_fd_pr__pfet_01v8
Czero a b 0
Cdust a b 0.01f";
    let (deck, stats) = mx_point(text, &[])?;
    assert_eq!((stats.coupling_caps, stats.lumped_caps), (1, 1));
    assert!(!deck.elements().iter().any(|e| e.name == "cdust"));
    for node in ["a", "b"] {
        assert!(deck.elements().iter().any(|e| {
            e.name.starts_with("cmxlump")
                && e.nodes == [node, "0"]
                && crate::expr::scalar(&e.args[0]).is_ok_and(|c| (c - 1e-17).abs() < 1e-30)
        }));
    }
    for guarded in [
        text.replace("0.01f", "0.013f"),
        text.replace("cgdo=2e-10", "cgdo=0"),
        text.replace(" b ", " analog/cmp "),
        text.replace(" b ", " analog/out "),
    ] {
        assert_eq!(mx_point(&guarded, &[])?.1.lumped_caps, 0);
    }
    assert_eq!(
        mx_point(text, &[crate::deck::Probe::parse("v(a)")?])?
            .1
            .lumped_caps,
        0
    );
    Ok(())
}

#[test]
fn mx_lumping_uses_strict_cmos_budget_for_long_inverters() -> Result<()> {
    let text = ".model n nmos level=1
.model p pmos level=1
Vdd rail 0 1
Mn a in 0 0 n l=0.5u
Mp a in rail rail p l=0.5u
Mn2 b a 0 0 n l=150n
Mp2 b a rail rail p l=150n
Ca a 0 991f
Cb b 0 990f
Cedge a b 10f";
    assert_eq!(mx_point(text, &[])?.1.lumped_caps, 0);
    let below = text.replace("990f", "991f");
    assert_eq!(mx_point(&below, &[])?.1.lumped_caps, 1);
    let mixed = below.replace("Mp a in", "Mp a bias");
    assert_eq!(mx_point(&mixed, &[])?.1.lumped_caps, 0);
    Ok(())
}

#[test]
fn mx_lumping_requires_less_than_one_percent_at_both_ends() -> Result<()> {
    let text = "Va a 0 1
Vb b 0 0
Vc c 0 0
Ca a 0 2p
Cb b 0 990f
Cc c 0 991f
Climit a b 10f
Cbelow a c 10f";
    // Voltage source pins are analog even for edges below the old 1% limit.
    let (deck, stats) = mx_point(text, &[])?;
    assert_eq!(stats.lumped_caps, 0);
    for name in ["climit", "cbelow"] {
        assert!(deck.elements().iter().any(|e| e.name == name));
    }
    Ok(())
}

#[test]
fn mx_lumping_requires_only_minimum_length_pins_at_both_ends() -> Result<()> {
    let src = ".model nch nmos level=1
.option scale=1u
Ma a 0 0 0 nch l=0.15
Mb b a 0 0 nch l=0.15
Ca a 0 97f
Cb b 0 97f
Cedge a b 3f";
    assert_eq!(mx_point(src, &[])?.1.lumped_caps, 1);
    for pin in ["a", "b"] {
        let above = src.replace(&format!("{pin} 0 97f"), &format!("{pin} 0 96f"));
        assert_eq!(mx_point(&above, &[])?.1.lumped_caps, 0);
    }
    for extra in [
        "Mlong a 0 0 0 nch l=0.16",
        "Munknown b 0 0 0 nch",
        "Mlong x b 0 0 nch l=0.15001",
        "Vbias a 0 1",
        "Ianalog b 0 1u",
        "Ranalog a 0 1k",
        "Cmim b 0 1p",
        ".subckt cap_mim p n\nC1 p n 10p\n.ends\nX1 b 0 cap_mim",
    ] {
        assert_eq!(
            mx_point(&format!("{src}\n{extra}"), &[])?.1.lumped_caps,
            0,
            "{extra}"
        );
    }
    for probe in ["v(a)", "v(b)", "i(ma)", "i(cedge)"] {
        assert_eq!(
            mx_point(src, &[crate::deck::Probe::parse(probe)?])?
                .1
                .lumped_caps,
            0,
            "{probe}"
        );
    }
    Ok(())
}

#[test]
fn mx_lumping_respects_both_budgets_and_scoped_multiplicity() -> Result<()> {
    // With m=2, five edges use 40 of 270 fF at a. A sixth exceeds 15%.
    let mut text = String::from(".model nch nmos level=1\n.subckt dust p n\nCc (p,n) 4f\n.ends\nMa a 0 0 0 nch l=150n\nCa a 0 222f\n");
    for i in 0..6 {
        writeln!(
            text,
            "M{i} b{i} 0 0 0 nch l=150n\nCg{i} b{i} 0 1p\nX{i} a b{i} dust m=2"
        )
        .unwrap();
    }
    text.push_str("Rmid other mid 1\nRend mid 0 1\nCend mid 0 1e-18\n");
    let (deck, stats) = mx_point(&text, &[])?;
    assert_eq!((stats.coupling_caps, stats.lumped_caps), (6, 5));
    let mut shunts = BTreeMap::new();
    for e in deck
        .elements()
        .iter()
        .filter(|e| e.name.contains("cmxlump"))
    {
        assert_eq!(e.nodes[1], "0");
        shunts.insert(e.nodes[0].clone(), crate::expr::scalar(&e.args[0])?);
    }
    assert_eq!(shunts.len(), 6);
    assert!((shunts["a"] - 40e-15).abs() < 1e-28);
    for i in 0..5 {
        assert!((shunts[&format!("b{i}")] - 8e-15).abs() < 1e-28);
    }
    Ok(())
}

const CAPS: &str = ".subckt cap_mim p n w=1 dtemp=0 temp=27 init=0
Cunit p a {w*1p} ic={init}
Rvia a n 10
.ends
X1 in 0 cap_mim w={1+1} m=2
X2 in 0 cap_mim w=2 m=3";

#[test]
fn mim_protection_respects_component_boundaries_and_printed_paths() -> Result<()> {
    use crate::deck::Probe;
    for (instance, canonical) in [("x1", "x1"), ("x.1", "x%2e1"), ("x%1", "x%251")] {
        let src = CAPS.replace("X1 ", &format!("{instance} "));
        let nearby = [
            Probe::Voltage(format!("{canonical}-aux")),
            Probe::Voltage(format!("{instance}0.a")),
            Probe::Current("x10.cunit".into()),
        ];
        assert_eq!(point(&src, &nearby, false)?.1.caps, 1);
        for observed in [
            Probe::Voltage(canonical.into()),
            Probe::Voltage(format!("{canonical}.a")),
            Probe::Voltage(format!("{instance}.a")),
            Probe::Current(format!("{instance}.cunit")),
        ] {
            let mut probes = nearby.to_vec();
            probes.push(observed);
            assert_eq!(point(&src, &probes, false)?.1.caps, 0);
        }
    }
    Ok(())
}

#[test]
fn static_merge_mim_comma_ground_is_not_a_series_junction() -> Result<()> {
    let src = ".subckt cap_mim p n
R1 0, p 1000
R2 0, n 1000
C1 p n 1p
.ends
V1 in 0 1
X1 in out cap_mim
X2 in out cap_mim";
    let (deck, stats) = point(src, &[], false)?;
    assert_eq!(stats.caps, 1);
    assert!(deck.libraries.is_empty());
    // Only built-in passive elements and one DC source.
    let mut circuit = unsafe { deck.build_circuit()? };
    let op = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
    assert_eq!(op[circuit.node("out").unwrap().0], 0.);
    let tapped = src.replace("0,", "mid,").replace("C1 p n", "C1 mid, n");
    assert_eq!(point(&tapped, &[], false)?.0.elements().len(), 4);
    Ok(())
}

#[test]
fn parallel_caps_use_flat_terminals_and_apply_multiplicity_once() -> Result<()> {
    let src = ".subckt load p n unit=1p
C1 (p,n) unit
.ends
V1 in 0 1
X1 in 0 load m=2
C2 in 0 3p
C3 0 in 1p
C4 in 0 5p ic=0
C5 in 0 7p";
    let probe = crate::deck::Probe::parse("i(c5)")?;
    for rc in [false, true] {
        let (deck, stats) = point(src, std::slice::from_ref(&probe), rc)?;
        assert_eq!((stats.parallel_caps, stats.floating_stubs), (2, 0));
        let caps: Vec<_> = deck.elements().iter().filter(|e| e.kind == 'c').collect();
        assert_eq!(caps.len(), 3);
        assert_eq!(caps[0].name, "x1.c1");
        assert!((crate::expr::scalar(&caps[0].args[0])? - 6e-12).abs() < 1e-26);
        assert_eq!(caps[1].name, "c4");
        assert_eq!(caps[2].name, "c5");
    }
    Ok(())
}

#[test]
fn floating_cap_prune_requires_one_branch_and_no_observer() -> Result<()> {
    let src = ".subckt cell p
Cport p 0 1p
.ends
V1 in 0 1
X1 tap cell
Cdead in stub 1p
Cdead2 in stub 2p
Csave in saved 1p
.save v(saved)
Cprobe in seen 1p
Cinit in init 1p ic=1
Cweak in weak 1p
Rweak weak 0 1e15
Cleft in mid 1p
Cright mid 0 1p
Crail in 0 1p";
    let probe = crate::deck::Probe::parse("v(seen)")?;
    for rc in [false, true] {
        let (deck, stats) = point(src, std::slice::from_ref(&probe), rc)?;
        assert_eq!((stats.parallel_caps, stats.floating_stubs), (1, 1));
        assert_eq!(deck.elements().len(), 10);
        assert!(deck.elements().iter().all(|e| !e.name.starts_with("cdead")));
    }
    let (deck, stats) = optimized_point(src, &[probe], false, true)?;
    assert_eq!((stats.parallel_caps, stats.floating_stubs), (0, 0));
    assert_eq!(deck.elements().len(), 12);
    Ok(())
}

#[test]
fn cx_prunes_only_exact_floating_cap_stubs() -> Result<()> {
    // cx (fold off) keeps parallel caps, MOS cards, probed, IC and
    // current-observed stubs. Only an unobserved degree-one leaf goes.
    let src = ".model nch nmos level=1
V1 in 0 1
Ma in in 0 0 nch l=150n
Mb in in 0 0 nch l=150n
Cpar1 in 0 1p
Cpar2 in 0 2p
Cdead in stub 1p
Cseen in seen 1p
Cinit in init 1p ic=1
Ccur in cur 1p
Cleft in mid 1p
Cright mid 0 1p";
    let probes = [
        crate::deck::Probe::parse("v(seen)")?,
        crate::deck::Probe::parse("i(ccur)")?,
    ];
    let (deck, stats) = optimized_point(src, &probes, false, false)?;
    assert_eq!(
        (
            stats.caps,
            stats.mos,
            stats.parallel_caps,
            stats.floating_stubs
        ),
        (0, 0, 0, 1)
    );
    let names: Vec<_> = deck.elements().iter().map(|e| e.name.as_str()).collect();
    assert_eq!(
        names,
        ["v1", "ma", "mb", "cpar1", "cpar2", "cseen", "cinit", "ccur", "cleft", "cright"]
    );
    // An .ic card keeps every stub, as in the folding presets.
    let (deck, stats) = optimized_point(&format!("{src}\n.ic v(stub)=0"), &probes, false, false)?;
    assert_eq!(stats.floating_stubs, 0);
    assert!(deck.elements().iter().any(|e| e.name == "cdead"));
    Ok(())
}

#[test]
fn cx_keeps_cap_stubs_with_numerical_shunts() -> Result<()> {
    for (option, pruned) in [("rshunt=1G", 0), ("cshunt=1f", 0), ("cshunt=0", 1)] {
        let src = format!("V1 in 0 1\nC1 in tap 1p\n.option {option}");
        let (deck, stats) = optimized_point(&src, &[], false, false)?;
        assert_eq!(stats.floating_stubs, pruned, "{option}");
        assert_eq!(deck.elements().len(), 2 - pruned, "{option}");
    }
    Ok(())
}

#[test]
fn cx_respects_monitors_and_scoped_mismatch() -> Result<()> {
    for guard in [
        ".soa v(tap) 1",
        ".assert v(tap) max=1",
        ".subckt cell a mc_mm_switch=1\nR1 a 0 1k\n.ends\nX1 in cell",
    ] {
        let src = format!("V1 in 0 1\nC1 in tap 1p\n{guard}");
        let (deck, stats) = optimized_point(&src, &[], false, false)?;
        assert_eq!(stats.floating_stubs, 0, "{guard}");
        assert!(deck.elements().iter().any(|e| e.name == "c1"), "{guard}");
    }
    Ok(())
}

#[test]
fn floating_cap_prune_preserves_declared_and_measured_nodes() -> Result<()> {
    for guard in [
        ".ic v(tap)=1",
        ".nodeset v(tap)=1",
        ".global tap",
        ".meas tran sample find v(tap) at=1n",
        ".four 1G v(tap)",
        ".soa v(tap) 1",
        "B1 out 0 v={v(tap)}",
    ] {
        let src = format!("V1 in 0 1\nC1 in tap 1p\n{guard}");
        let (deck, stats) = point(&src, &[], false)?;
        assert_eq!(stats.floating_stubs, 0, "{guard}");
        assert!(deck.elements().iter().any(|e| e.name == "c1"), "{guard}");
    }
    Ok(())
}

#[test]
fn protected_nodes_match_escaped_and_printed_names_in_pruning_and_ticer() -> Result<()> {
    use crate::deck::Probe;
    let src = "V1 in 0 1
.subckt cell p n
R1 p tap.x 10
R2 tap.x n 10
C1 p side%v 1f
.ends
X1 in out cell
Cload out 0 1p";
    let (_, unobserved) = point(src, &[], true)?;
    assert_eq!((unobserved.floating_stubs, unobserved.eliminated), (1, 1));
    for (tap, side) in [("tap.x", "side%v"), ("tap%2ex", "side%25v")] {
        let probes = [tap, side].map(|n| Probe::Voltage(format!("x1.{n}")));
        let (deck, observed) = point(src, &probes, true)?;
        assert_eq!((observed.floating_stubs, observed.eliminated), (0, 0));
        assert_eq!(deck.elements().len(), 5);
    }
    Ok(())
}

#[test]
fn inline_ticer_uses_merged_caps_and_omits_pruned_stubs() -> Result<()> {
    let src = "V1 in 0 1
R1 in a 10
R2 a out 10
C1 out 0 1p
C2 out 0 2p
C3 out dangling 1p";
    let probe = crate::deck::Probe::parse("v(out)")?;
    let (deck, stats) = point(src, &[probe], true)?;
    assert_eq!((stats.parallel_caps, stats.floating_stubs), (1, 1));
    assert_eq!(stats.eliminated, 1);
    assert_eq!(deck.elements().len(), 1);
    let mut net = Vec::new();
    stats.network.unwrap().write_spice(&mut net)?;
    let net = String::from_utf8(net)?;
    assert!(!net.contains("dangling"));
    let cap = net.lines().find(|line| line.starts_with('C')).unwrap();
    assert!((mim_branch(cap).unwrap().3 - 3e-12).abs() < 1e-26);
    Ok(())
}

fn assert_same_layout(a: &SpiceDeck, b: &SpiceDeck) {
    assert!(a.same_non_element_state(b));
    assert_eq!(a.instance_cells, b.instance_cells);
    assert_eq!(a.elements().len(), b.elements().len());
    for (x, y) in a.elements().iter().zip(b.elements()) {
        assert_eq!(x.name, y.name);
        assert_eq!(x.kind, y.kind);
        assert_eq!(x.nodes, y.nodes);
        assert_eq!(x.args, y.args);
        assert_eq!(x.multiplier.to_bits(), y.multiplier.to_bits());
        assert_eq!(x.location, y.location);
    }
}

#[test]
fn sharing_leaf_definitions_preserves_private_names_pins_values_and_origins() -> Result<()> {
    let mut layout = BoundLayout::default();
    let mut lines = Vec::new();
    for i in 0..257 {
        let id = format!("__zams_instance_{i}");
        layout.paths.insert(id.clone(), format!("x{i}"));
        let pins = if i == 1 { "n p" } else { "p n" };
        let cap = if i == 2 { "2.5p" } else { "1.25p" };
        let factor = if i == 4 { " m=2" } else { "" };
        for text in [
            format!("x{i} a{i} b{i} {id}{factor}"),
            format!(".subckt {id} {pins}"),
            "r1 p tap 50".into(),
            format!("c1 tap n {cap}"),
            format!(".ends {id}"),
        ] {
            let source = (i == 3 && text.starts_with('c')).then(|| SourceLine {
                file: Path::new("other.sp").into(),
                line: 9,
            });
            lines.push(SpiceLine { text, source });
        }
    }
    let full = parse_spice_lines(lines.clone())?;
    let shared = layout.parse_layout(lines, |lines| {
        let definitions = lines
            .iter()
            .filter(|l| l.text.starts_with(".subckt "))
            .count();
        assert_eq!(definitions, 5);
        Ok(parse_spice_lines(lines)?)
    })?;
    assert_same_layout(&full, &shared);
    Ok(())
}

#[test]
fn large_inline_reduction_matches_serial_with_and_without_elimination() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("parallel.sp");
    let mut text = String::from("RC\nV1 in 0 1\nR1 in tap 10\nR2 tap out 10\nC1 out 0 2p\n");
    for i in 0..PARALLEL_LAYOUT_MIN {
        writeln!(text, "Rload{i} in 0 1e4")?;
    }
    // The coupling is replaced by two shunts at the same original line.
    // Check their order and scope even if the tentative parse is discarded.
    text.push_str(
        ".model nch nmos level=1
.subckt bank p
Ma a p 0 0 nch l=150n
Mb b p 0 0 nch l=150n
Ca a 0 10p
Cb b 0 10p
Cedge a b 1f
.ends
X1 in bank
",
    );
    text.push_str(".tran 1n 10n\n.end\n");
    std::fs::write(&path, text)?;
    let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
    let bind = |workers, probes: &[crate::deck::Probe]| -> Result<_> {
        let mut template = Template::new(&cards, 0)?;
        let mut opts = TransientOptions::new(true, Some(1e9), workers, None);
        opts.enable_mx_lumping(true, false);
        opts.protect_outputs(probes, false);
        template.enable_optimizations(opts)?;
        let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
        Ok((deck, template.take_optimizations(0)?))
    };
    let mut probes = vec![crate::deck::Probe::Voltage("out".into())];
    for eliminated in [1, 0] {
        let (serial, a) = bind(1, &probes)?;
        let (parallel, b) = bind(4, &probes)?;
        assert_eq!((a.eliminated, b.eliminated), (eliminated, eliminated));
        assert_eq!((a.lumped_caps, b.lumped_caps), (1, 1));
        assert_eq!(a.branches, b.branches);
        if eliminated == 0 {
            assert!(a.network.is_none() && b.network.is_none());
            assert_eq!(serial.elements().len(), PARALLEL_LAYOUT_MIN + 10);
        } else {
            assert!(a.network.unwrap().same_stamps(&b.network.unwrap()));
            assert_eq!(serial.elements().len(), 5);
        }
        assert_same_layout(&serial, &parallel);
        // Protecting the sole interior node forces TICER to keep the
        // original deck, including every individual resistor.
        probes.push(crate::deck::Probe::Voltage("tap".into()));
    }
    Ok(())
}

#[test]
fn static_merge_mim_scales_plate_via_and_storage_together() -> Result<()> {
    let src = ".subckt sky130_fd_pr__cap_mim_m3_1 p n w=2
Cplate p a {w*1p} m=2
Rplate a b 0.125 m=2
Rvia n b 0.0625
.ends
X1 in 0 sky130_fd_pr__cap_mim_m3_1 m=128
X2 in 0 sky130_fd_pr__cap_mim_m3_1 m=384";
    let (deck, stats) = point(src, &[], false)?;
    assert_eq!((stats.cap_count, stats.caps), (2, 1));
    let [cap, series] = deck.elements() else {
        panic!("expected a series RC pair")
    };
    assert_eq!(cap.nodes, ["in", "x1.a"]);
    assert_eq!(series.nodes, ["x1.a", "0"]);
    assert_eq!(crate::expr::scalar(&cap.args[0])?, 4e-12 * 512.);
    assert_eq!(
        crate::expr::scalar(&series.args[0])?,
        (0.125 / 2. + 0.0625) / 512.
    );

    let (deck, stats) = point(&src.replace("Rvia", "Ctap b n 1p\nRvia"), &[], false)?;
    assert_eq!(stats.caps, 1);
    assert_eq!(deck.elements().len(), 4);
    for i in [1, 3] {
        assert_eq!(
            crate::expr::scalar(&deck.elements()[i].args[0])?,
            0.0625 / 512.
        );
    }
    let (_, stats) = point(src, &[crate::deck::Probe::parse("v(x1.b)")?], false)?;
    assert_eq!(stats.caps, 0);
    Ok(())
}

#[test]
fn static_merge_elides_shorted_mim_before_grouping() -> Result<()> {
    let src = ".subckt sky130_fd_pr__cap_mim_m3_1 p n
Cplate p a 2p
Rplate a b 0.031
Rvia n b 0.016
.ends
X1 VSS vss sky130_fd_pr__cap_mim_m3_1 m=644
X2 vss vss sky130_fd_pr__cap_mim_m3_1 m=644
Xload out vss sky130_fd_pr__cap_mim_m3_1";
    for rc in [false, true] {
        let (deck, stats) = point(src, &[], rc)?;
        assert_eq!((stats.cap_count, stats.caps), (3, 2));
        assert_eq!(deck.elements().len(), 3);
        assert!(deck.elements().iter().all(|e| e.name.starts_with("xload.")));
    }
    let probe = crate::deck::Probe::parse("v(x1.a)")?;
    let (deck, stats) = point(src, &[probe], false)?;
    assert_eq!(stats.caps, 1);
    assert_eq!(deck.elements().len(), 6);
    Ok(())
}

#[test]
fn static_merge_preserves_shorted_mim_with_third_terminal() -> Result<()> {
    for rail in ["0", "bias"] {
        let src = format!(
            ".global bias
.subckt cap_mim p n
Cplate p a 2p
Rvia a n 1
Cside a {rail} 1p
.ends
X1 vss vss cap_mim"
        );
        let (deck, stats) = point(&src, &[], false)?;
        assert_eq!(stats.caps, 0);
        assert_eq!(deck.elements().len(), 3);
    }
    Ok(())
}

const SKY: &str = ".subckt sky130_fd_pr__nfet_01v8 d g s b w=1u l=1u nf=1 mult=1 ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 sc=0 temp=27
Mcore d g s b nch w={w} l={l} nf={nf} ad={ad} as={as} pd={pd} ps={ps} sa={sa} sb={sb} sd={sd} sc={sc} temp={temp} m={mult}
.model nch.1 nmos lmin=0 lmax=2u wmin=0 wmax=2u
+ level=54 vth0=0.4
.model nch.2 nmos lmin=0 lmax=2u wmin=2u wmax=4u
+ level=54 vth0=0.5
.ends
X1 d g s 0 sky130_fd_pr__nfet_01v8 w={0.5u+0.5u} mult=2
X2 d g s 0 sky130_fd_pr__nfet_01v8 w=1u mult=3";

#[test]
fn static_merge_sky130_resolved_bin_and_copies() -> Result<()> {
    let (deck, stats) = point(SKY, &[], false)?;
    assert_eq!(stats.mos, 1);
    assert_eq!(deck.elements().len(), 1);
    let args = &deck.elements()[0].args;
    assert_eq!(&args[args.len() - 2], "m");
    assert_eq!(crate::expr::scalar(args.last().unwrap())?, 5.);
    let inherited = SKY
        .replace(" m={mult}", "")
        .replace(" mult=2", " m=2")
        .replace(" mult=3", " m=3");
    let (deck, stats) = point(&inherited, &[], false)?;
    assert_eq!(stats.mos, 1);
    assert_eq!(
        crate::expr::scalar(deck.elements()[0].args.last().unwrap())?,
        5.
    );
    Ok(())
}

#[test]
fn sibling_mos_replay_keeps_caller_values_and_private_folding_keys() -> Result<()> {
    // Both banks call the same lexical leaf with identical arguments.
    // Its W is inherited from the bank. The unused tag still distinguishes
    // otherwise identical devices for folding after model hoisting.
    let src = ".subckt sky130_leaf d g s b tag=0
M1 d g s b nch w={width} l=1u
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=4u
.ends
.subckt bank d g width=1u
X1 d g 0 0 sky130_leaf tag=1
X2 d g 0 0 sky130_leaf tag=1
X3 d g 0 0 sky130_leaf tag=2
.ends
Xleft a gate bank width=1u
Xright b gate bank width=2u";
    let (deck, stats) = point(src, &[], false)?;
    assert_eq!(stats.mos, 2);
    let elements = deck.elements();
    assert_eq!(elements.len(), 4);
    for (i, element) in elements.iter().enumerate() {
        let (bank, width) = if i < 2 {
            ("xleft", 1e-6_f64)
        } else {
            ("xright", 2e-6_f64)
        };
        assert_eq!(
            element.name,
            format!("{bank}.x{}.m1", if i % 2 == 0 { 1 } else { 3 })
        );
        let param = |name| {
            element.args[1..]
                .as_chunks::<2>()
                .0
                .iter()
                .find(|kv| kv[0] == name)
                .map(|kv| crate::expr::scalar(&kv[1]))
                .transpose()
        };
        assert_eq!(param("w")?.unwrap().to_bits(), width.to_bits());
        assert_eq!(param("m")?.unwrap_or(1.), if i % 2 == 0 { 2. } else { 1. });
    }
    Ok(())
}

#[test]
fn static_merge_sky130_checks_only_selected_bin_dependencies() -> Result<()> {
    let src = SKY
        .replace("nch", "sky130_fd_pr__nfet_01v8__model")
        .replace("mult=3", "mult=2")
        .replace("vth0=0.5", "vth0={0.5*mult}");
    assert_eq!(point(&src, &[], false)?.1.mos, 1);
    let selected = src
        .replace("wmin=2u", "wmin=0")
        .replace("wmax=2u", "wmax=0.5u");
    assert_eq!(point(&selected, &[], false)?.1.mos, 0);
    Ok(())
}

#[test]
fn static_merge_sky130_nominal_mismatch_terms_only() -> Result<()> {
    // The PDK leaves mult in the bin's mismatch formula even at TT.
    // It is a model input, not a second primitive multiplier.
    let src = SKY
        .replace("nch", "sky130_fd_pr__nfet_01v8__model")
        .replace(" m={mult}", "")
        .replace("mult=3", "mult=2")
        .replace(
            "vth0=0.4",
            "vth0={0.4+vth0_slope_spectre*(0.1/sqrt(l*w*mult))}",
        );
    let nominal = format!(".param vth0_slope_spectre=0\n{src}");
    let (deck, stats) = point(&nominal, &[], false)?;
    assert_eq!(stats.mos, 1);
    assert_eq!(
        crate::expr::scalar(deck.elements()[0].args.last().unwrap())?,
        2.
    );
    for guarded in [
        nominal.replace("spectre=0", "spectre=1"),
        nominal.replace("0.4+", "0.4*mult+"),
        nominal.replace("level=54 vth0=", "level=54 tox={1n*mult} vth0="),
    ] {
        assert_eq!(point(&guarded, &[], false)?.1.mos, 0, "{guarded}");
    }
    Ok(())
}

#[test]
fn static_merge_sky130_rejects_dependencies_and_observations() -> Result<()> {
    for change in [
        "w=3u", "l=0.5u", "nf=2", "ad=1p", "as=1p", "pd=1u", "ps=1u", "sa=1u", "sb=1u", "sd=1u",
        "sc=1u", "temp=28",
    ] {
        let src = SKY.replace("w=1u mult=3", &format!("{change} mult=3"));
        assert_eq!(point(&src, &[], false)?.1.mos, 0, "{change}");
    }
    for src in [
        SKY.replace("X2 d g s", "X2 s g d"),
        SKY.replace("m={mult}", "m={2*mult}"),
        SKY.replace("w={w}", "w={w*mult/mult}"),
        SKY.replace("vth0=0.4", "vth0={0.4+mult}")
            .replace("mult=3", "mult=2"),
        format!("{SKY}\n.param mc_mm_switch=1"),
        format!("{SKY}\nV1 g 0 1\n.noise v(d) v1 dec 2 1 1k"),
        format!("{SKY}\n.save @x2.mcore[id]"),
    ] {
        assert_eq!(point(&src, &[], false)?.1.mos, 0, "{src}");
    }
    for probe in ["i(x1)", "i(x2.mcore)"] {
        assert_eq!(
            point(SKY, &[crate::deck::Probe::parse(probe)?], false)?
                .1
                .mos,
            0
        );
    }
    let dotted = SKY.replace("X1 ", "X.1 ");
    for (current, folded) in [("x.1", 0), ("x.1.mcore", 0), ("x.10", 1), ("x.1.m", 1)] {
        let probe = crate::deck::Probe::Current(current.into());
        assert_eq!(point(&dotted, &[probe], false)?.1.mos, folded, "{current}");
    }
    Ok(())
}

#[test]
fn static_merge_preserves_order_all_params_and_series_network() -> Result<()> {
    let src = format!(
        "{CAPS}
X3 0 in cap_mim w=2
X4 in 0 cap_mim w=2 dtemp=1
X5 in 0 cap_mim w=2 temp=28
X6 in 0 cap_mim w=2 init=1
X7 in 0 cap_mim w=3"
    );
    let (deck, stats) = point(&src, &[], false)?;
    assert_eq!((stats.cap_count, stats.caps), (7, 1));
    assert_eq!(deck.elements().len(), 12);
    assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 1e-11);
    assert_eq!(crate::expr::scalar(&deck.elements()[1].args[0])?, 2.);
    Ok(())
}

#[test]
fn static_merge_skips_mismatch_noise_ic_sensitivity_and_probes() -> Result<()> {
    for guard in [
        ".param MC_MM_SWITCH={2-1}",
        ".ic v(in)=1",
        ".sens v(in)",
        ".noise v(in) v1 dec 2 1 1k",
        ".trannoise fmax=1G",
        ".pnoise v(in) dec 2 1 1k",
        ".save @x2.cunit[i]",
        ".probe i(x1.rvia)",
        ".save v(in)\n+ i(x2.rvia)",
        ".option savecurrents",
    ] {
        let src = format!("V1 in 0 1\n{CAPS}\n{guard}");
        assert_eq!(point(&src, &[], false)?.1.caps, 0, "{guard}");
    }
    for probe in ["i(x2.rvia)", "v(x1.a)"] {
        assert_eq!(
            point(CAPS, &[crate::deck::Probe::parse(probe)?], false)?
                .1
                .caps,
            0
        );
    }
    let dependent = CAPS
        .replace("w=1 dtemp", "mult=1 w=1 dtemp")
        .replace("w*1p", "w*1p*mult");
    assert_eq!(point(&dependent, &[], false)?.1.caps, 0);
    Ok(())
}

#[test]
fn static_merge_mos_compares_fingers_model_and_bias() -> Result<()> {
    let src = ".model nch nmos level=1
.model other nmos level=1
M1 d g 0 0 nch w=1u l=2u m=2
M2 d g 0 0 nch l={1u+1u} w=1u m=3
M3 d g 0 0 nch w=1u l=2u nf=2
M4 d g 0 0 nch w=1u l=2u dtemp=1
M5 d g 0 0 other w=1u l=2u
M6 0 g d 0 nch w=1u l=2u";
    let (deck, stats) = point(src, &[], false)?;
    assert_eq!(stats.mos, 1);
    let args = &deck.elements()[0].args;
    assert_eq!(crate::expr::scalar(&args[args.len() - 1])?, 5.);
    assert_eq!(
        point(src, &[crate::deck::Probe::parse("i(m1)")?], false)?
            .1
            .mos,
        0
    );
    let (multi, stats) = point(&src.replace(" m=", " mult="), &[], false)?;
    assert_eq!(stats.mos, 1);
    let args = &multi.elements()[0].args;
    assert_eq!(args[args.len() - 2], "m");
    assert_eq!(crate::expr::scalar(args.last().unwrap())?, 5.);
    let wrapper = ".model nch nmos level=1
.subckt fet d g mult=1
M1 d g 0 0 nch w={mult*1u}
.ends
X1 d g fet
X2 d g fet";
    assert_eq!(point(wrapper, &[], false)?.1.mos, 0);
    let arbitrary = ".model custom generic_device
M1 d g 0 0 custom
M2 d g 0 0 custom";
    assert_eq!(point(arbitrary, &[], false)?.1.mos, 0);
    Ok(())
}

#[test]
fn inline_ticer_combines_unannotated_extraction_and_host_passives() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("host.sp");
    let dspf = dir.0.join("net.dspf");
    std::fs::write(
        &path,
        "host\nV1 in 0 1\nR1 in a 10\nR2 a tap 10\nCload out 0 1p\n.tran 1n 10n",
    )?;
    std::fs::write(&dspf, ".subckt rc tap out\nR3 tap b 10\nR4 b out 10\n.ends")?;
    let cards = Cards::load(&path)?;
    let rc = Arc::new(crate::rc::Network::load(&dspf)?);
    assert!(!rc.needs_binding());
    let mut template = Template::new(&cards, 0)?;
    template.enable_optimizations(TransientOptions::new(false, Some(1e9), 1, Some(rc)))?;
    let deck = template.elaborate(0, &mut cards.inputs.clone())?.0;
    let stats = template.take_optimizations(0)?;
    assert_eq!(deck.elements().len(), 1);
    assert_eq!((stats.eliminated, stats.branches), (2, (5, 3)));
    assert_eq!(stats.network.unwrap().resistances().count(), 2);
    Ok(())
}

#[test]
fn inline_ticer_preserves_device_ports_and_requested_nodes() -> Result<()> {
    let src = ".model nch nmos level=1
.subckt cap_mim p n
Cunit p n 1p
.ends
V1 in 0 1
R1 in mid 10
R2 mid tap 10
R3 tap gate 10
R4 gate held 10
R5 held mim 10
R6 mim 0 10
M1 in gate 0 0 nch
X1 mim 0 cap_mim
.ic v(held)=1";
    let probe = crate::deck::Probe::parse("v(tap)")?;
    let (_, stats) = point(src, &[probe], true)?;
    assert_eq!(stats.eliminated, 1);
    let rc = stats.network.unwrap();
    let nodes: BTreeSet<_> = rc.resistances().flat_map(|(a, b, _)| [a, b]).collect();
    assert_eq!(
        nodes,
        BTreeSet::from(["in", "tap", "gate", "held", "mim", "0"])
    );
    Ok(())
}
