use super::*;
use crate::{CircuitBuilder, Config, Method, Simulator, Source};

fn builder() -> Result<CircuitBuilder> {
    fixture_builder(crate::mock_fixture::mock_mos())
}

fn fixture_builder(path:&std::path::Path)->Result<CircuitBuilder>{
    let mut b = CircuitBuilder::new();
    // SAFETY: compiled from the repository's trusted MOS test fixture.
    unsafe { b.load_osdi_library(path)? };
    b.set_osdi_bypass(false);
    Ok(b)
}

fn mos(b: &mut CircuitBuilder, pins: [Node; 4], rd: f64) -> Result<()> {
    b.add_osdi_instance("mos4", &[], &[], &[("rd".into(), rd)], &pins, 27.)
}

#[test]
fn cmg_thermal_partition()->Result<()> {
    let mut b=fixture_builder(&crate::mock_fixture::compile_mock("family"))?;
    let [d,g,t]=["d","g","t"].map(|name|b.node(name));
    b.add_osdi_instance("bsimcmg_va",&[("shmod".into(),1.)],&[],&[],&[d,g,GROUND,GROUND,t],27.)?;
    let plan=b.build()?.ccc_plan()?;
    assert_eq!(plan.stats().fallback_devices,0);
    assert_eq!(plan.boundary(plan.partitions()[0].id()),[d,g,t]);
    Ok(())
}

#[test]
fn hv_substrate_is_a_separate_bulk_control() -> Result<()> {
    let mut b = fixture_builder(&crate::mock_fixture::compile_mock("hv6"))?;
    let [d, g, sub, t] = ["d", "g", "sub", "temp"].map(|name| b.node(name));
    for pins in [[sub, g, GROUND, GROUND, GROUND, GROUND], [d, g, GROUND, GROUND, sub, t]] {
        b.add_osdi_instance("hisimhv_va", &[("shmod".into(), 1.)], &[], &[], &pins, 27.)?;
    }
    let plan = b.build()?.ccc_plan()?;
    let [p, q] = [0, 1].map(|i| plan.partitions()[i].id());
    assert_eq!(plan.stats().fallback_devices, 0);
    assert_eq!(plan.boundary(q), [d, g, sub, t]);
    assert_eq!(plan.bulk_edges(), [(p, q)]);
    Ok(())
}

#[test]
fn sd_chain_unions_transitively() -> Result<()> {
    let mut b = builder()?;
    let [a, x, y, z] = ["a", "x", "y", "z"].map(|n| b.node(n));
    for (d, s) in [(a, x), (y, z), (x, y)] {
        mos(&mut b, [d, GROUND, s, GROUND], 10.)?;
    }
    let c = b.build()?;
    let plan = c.ccc_plan()?;
    assert_eq!(plan.arena_partition_ids(), [0, 0, 0]);
    assert_eq!(plan.stats().max_size, 3);
    assert!(c.initial().len() > 4);
    assert_eq!(plan.boundary(plan.partitions()[0].id()), [a, x, y, z]);
    Ok(())
}

#[test]
fn gate_bulk_cap_do_not_union() -> Result<()> {
    let mut b = builder()?;
    let [a, x, y, z] = ["a", "x", "y", "z"].map(|n| b.node(n));
    for pins in [
        [a, a, GROUND, GROUND],
        [x, a, GROUND, y],
        [y, z, GROUND, GROUND],
        [x, a, GROUND, y],
    ] {
        mos(&mut b, pins, 0.)?;
    }
    b.capacitor(a, GROUND, 1.);
    b.capacitor(y, x, 2.);
    b.capacitor(x, y, 3.);
    b.capacitor(z, a, 4.);
    let plan = b.build()?.ccc_plan()?;
    assert_eq!(plan.arena_partition_ids(), [0, 1, 2, 1]);
    let [p, q, r] = [0, 1, 2].map(|i| plan.partitions()[i].id());
    assert_eq!(plan.gate_edges(), [(p, q)]);
    assert_eq!(plan.bulk_edges(), [(r, q)]);
    assert_eq!(plan.boundary(q), [a, x, y]);
    assert_eq!(plan.boundary(r), [y, z]);
    assert_eq!(
        plan.cap_edges(),
        [1, 2].map(|capacitor| CapEdge {
            a: q,
            b: r,
            capacitor
        })
    );
    assert_eq!(plan.stats().cap_pairs, 1);
    Ok(())
}

#[test]
fn dc_rail_cut_and_veto() -> Result<()> {
    let mut b = builder()?;
    let [dc, timed, controlled, competing] =
        ["dc", "timed", "controlled", "competing"].map(|n| b.node(n));
    b.voltage(GROUND, dc, Source::Dc(-1.));
    b.voltage(timed, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    b.vcvs(controlled, GROUND, timed, GROUND, 2.);
    b.voltage(competing, GROUND, Source::Dc(1.));
    b.voltage(GROUND, competing, Source::Dc(-1.));
    for rail in [dc, timed, controlled, competing] {
        for i in 0..2 {
            let local = b.node(&format!("d{}_{}", rail.0, i));
            mos(&mut b, [local, GROUND, rail, dc], 0.)?;
        }
    }
    let plan = b.build()?.ccc_plan()?;
    assert_eq!(plan.arena_partition_ids(), [0, 1, 2, 2, 3, 3, 4, 4]);
    assert_eq!(plan.stats().fallback_devices, 0);
    Ok(())
}

#[test]
fn mos_permuted_tied_ground_pins() -> Result<()> {
    // A four-cycle distinguishes the inverse permutation from the forward one.
    let native=[13,abi::GROUND,9,13];
    assert_eq!(dgsb(&native,[3,0,1,2]),[Node(13),Node(13),GROUND,Node(9)]);
    let mut b = builder()?;
    let [d, g] = ["d", "g"].map(|n| b.node(n));
    mos(&mut b, [d, g, d, GROUND], 0.)?;
    mos(&mut b, [g, g, GROUND, d], 10.)?;
    let c = b.build()?;
    let plan = c.ccc_plan()?;
    assert_eq!(plan.arena_partition_ids(), [0, 1]);
    let [a, b] = [0, 1].map(|i| plan.partitions()[i].id());
    assert_eq!(plan.boundary(a), [d, g]);
    assert_eq!(plan.boundary(b), [d, g]);
    assert_eq!(plan.gate_edges(), [(b, a)]);
    assert_eq!(plan.bulk_edges(), [(a, b)]);
    Ok(())
}

#[test]
fn unsupported_and_rail_only_active() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    // SAFETY: the same trusted fixture as in builder().
    unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
    let [a, rail] = ["a", "rail"].map(|n| b.node(n));
    b.voltage(rail, GROUND, Source::Dc(1.));
    mos(&mut b, [a, rail, GROUND, GROUND], 0.)?;
    for _ in 0..2 {
        mos(&mut b, [rail, a, GROUND, rail], 0.)?;
        b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 27.)?;
    }
    let plan = b.build()?.ccc_plan()?;
    assert_eq!(plan.arena_partition_ids(), [0, 1, 2, 3, 4]);
    for (i, p) in plan.partitions().iter().enumerate() {
        assert_eq!(p.eligible(), i == 0);
        assert_eq!(plan.devices(p.id()), [i as u32]);
    }
    let stats = plan.stats();
    assert_eq!(stats.fallback_devices, 4);
    assert_eq!(stats.unsupported_devices, 2);
    assert_eq!(stats.rail_only_devices, 2);
    assert_eq!(stats.gate_edges, 2);
    Ok(())
}

fn interleaved() -> Result<Circuit> {
    let mut b = builder()?;
    let [a, x, y, z] = ["a", "x", "y", "z"].map(|n| b.node(n));
    for (d, s) in [(a, GROUND), (x, GROUND), (y, GROUND), (x, z), (a, y)] {
        mos(&mut b, [d, x, s, GROUND], 0.)?;
    }
    b.capacitor(a, x, 1.);
    b.capacitor(y, a, 2.);
    b.build()
}

#[test]
fn packed_order_is_bijection() -> Result<()> {
    let empty = CircuitBuilder::new().build()?.ccc_plan()?;
    assert!(empty.order().is_empty());
    assert_eq!(empty.stats().mean_size(), 0.);
    let plan = interleaved()?.ccc_plan()?;
    assert_eq!(plan.order(), [0, 2, 4, 1, 3]);
    let mut offset = 0;
    for (i, p) in plan.partitions().iter().enumerate() {
        assert_eq!(p.id().index(), i);
        let devices = plan.devices(p.id());
        assert!(devices.is_sorted());
        assert_eq!(p.device_range(), offset..offset + devices.len());
        for &arena in devices {
            assert_eq!(plan.arena_partition_ids()[arena as usize], i);
        }
        offset += devices.len();
    }
    assert_eq!(offset, plan.order().len());
    for (i, &slot) in plan.inverse().iter().enumerate() {
        assert_eq!(plan.order()[slot as usize] as usize, i);
    }
    Ok(())
}

#[test]
fn union_order_independent() -> Result<()> {
    let c = interleaved()?;
    let mut pins: Vec<_> = c.core.recipes.iter().map(|(r, _)| r.ccc_pins()).collect();
    let cut = vec![false; c.initial().len()];
    let reverse = |pins: &[Pins]| {
        Channels::connect(&cut, pins, (0..pins.len()).rev()).pack(pins, &c.core.capacitors)
    };
    let plan = c.ccc_plan()?;
    assert_eq!(plan, reverse(&pins)?);
    assert_eq!(plan.stats().cap_crossings, 1);
    let channels = Channels::connect(&cut, &pins, 0..pins.len());
    assert_ne!(plan.fingerprint(), channels.pack(&pins, &[])?.fingerprint());
    // Preserve membership and change only the identity of a tied input.
    let Pins::Mos(ref mut nodes) = pins[0] else {
        unreachable!()
    };
    nodes[3] = nodes[0];
    assert_ne!(plan.fingerprint(), reverse(&pins)?.fingerprint());
    Ok(())
}

#[test]
fn ccc_activity_matches_arena_totals() -> Result<()> {
    let mut b = builder()?;
    let [a, x, g] = ["a", "x", "g"].map(|n| b.node(n));
    for (d, gate) in [(a, g), (x, GROUND), (a, GROUND)] {
        mos(&mut b, [d, gate, GROUND, GROUND], 0.)?;
    }
    let mut c = b.build()?;
    c.configure_tral(Some(Default::default()));
    c.begin_tral(None, 0., false);
    c.charges_at(0., &[0.; 3])?;
    let anchor = c.finish_tral().unwrap();
    c.begin_tral(Some(&anchor), 0.5, false);
    let before = c.tral_arena_stats();
    let plan = c.ccc_plan()?;
    assert_eq!(before, c.tral_arena_stats());
    let x = [0., 0., 0.1];
    c.charges_at(0.5, &x)?;
    let activity =
        |before: &[_]| c.tral_block_activity_stats(before, Some(plan.arena_partition_ids()));
    let blocks = activity(&before)?;
    assert_eq!(blocks.len(), 2);
    let after = c.tral_arena_stats();
    for (p, stats) in plan.partitions().iter().zip(blocks) {
        assert_eq!(stats.block, p.id().index());
        let mut active = 0;
        let mut latent = 0;
        for &arena in plan.devices(p.id()) {
            let i = arena as usize;
            if after[i].latent_hits > before[i].latent_hits {
                latent += 1;
            } else if after[i].active_evals > before[i].active_evals {
                active += 1;
            }
        }
        assert_eq!(
            (stats.active, stats.latent, stats.idle),
            (active, latent, 0)
        );
        assert_eq!(active + latent, p.device_range().len());
    }
    c.charges_at(0.5, &x)?;
    let idle = activity(&after)?;
    assert_eq!((idle[0].idle, idle[1].idle), (2, 1));
    c.finish_tral();
    Ok(())
}

fn driven_bank(count: usize) -> Result<Circuit> {
    let mut b = builder()?;
    let [gate, supply, a, x] = ["gate", "supply", "a", "x"].map(|n| b.node(n));
    b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.5), (1., 0.95)]));
    b.voltage(supply, GROUND, Source::Dc(1.));
    for n in [a, x] {
        b.resistor(supply, n, 80.);
        b.capacitor(n, GROUND, 0.002);
    }
    b.capacitor(x, a, 0.001);
    for i in 0..count {
        let (d, g) = if i % 2 == 0 { (a, gate) } else { (x, a) };
        mos(
            &mut b,
            [d, g, GROUND, GROUND],
            if i % 3 == 0 { 12. } else { 0. },
        )?;
    }
    b.build()
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn ccc_reduced_stamp_zero_ulp() -> Result<()> {
    let run = |inspect| -> Result<_> {
        let mut c = driven_bank(6)?;
        c.reduced_newton = true;
        let mut guess = c.initial();
        let mut history = guess.clone();
        let mut trace = Vec::new();
        for t in [0., 0.1, 0.2] {
            if inspect {
                assert_eq!(c.ccc_plan()?.order(), [0, 2, 4, 1, 3, 5]);
            }
            let (x, _) = c.reduced_stage(t, &guess, 10., &history)?.unwrap();
            let q = c.charges_at(t, &x)?;
            let w = c.workspace.lock().unwrap();
            let reduced = w.reduced.as_ref().unwrap();
            assert!(!reduced.private_x.is_empty());
            assert!(!reduced.values.is_empty());
            trace.push((
                bits(&reduced.rhs),
                bits(&reduced.values),
                bits(&reduced.private_x),
                bits(&x),
                bits(&q),
            ));
            history = q.iter().map(|v| 10. * v).collect();
            guess = x;
        }
        Ok(trace)
    };
    assert_eq!(run(false)?, run(true)?);
    Ok(())
}

fn check_workers(c: &Circuit) -> Result<()> {
    let plan = c.ccc_plan()?;
    for workers in [1, 6, 12, 20] {
        c.set_osdi_workers(workers);
        for _ in 0..2 {
            let other = c.ccc_plan()?;
            assert_eq!(plan.fingerprint(), other.fingerprint(), "{workers}T");
            assert_eq!(plan, other);
        }
    }
    Ok(())
}

fn check_snapshot(c: Circuit) -> Result<()> {
    let h = 2_f64.powi(-8);
    let config = Config {
        method: Method::Gear2,
        adaptive: false,
        initial_step: h,
        max_step: h,
        reduced_newton: true,
        observe_trajectory_hash: true,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true)?;
    sim.advance(h)?;
    let plan = sim.circuit.ccc_plan()?;
    let mark = sim.snapshot()?;
    let advance = |sim: &mut Simulator| -> Result<_> {
        let mut trace = Vec::new();
        for i in 2..=4 {
            sim.advance(i as f64 * h)?;
            trace.push((
                sim.trajectory_hash,
                bits(&sim.x),
                bits(sim.accepted_charge()),
                bits(sim.accepted_qdot()),
            ));
        }
        Ok(trace)
    };
    let live = advance(&mut sim)?;
    sim.restore(&mark)?;
    assert_eq!(plan, sim.circuit.ccc_plan()?);
    assert_eq!(live, advance(&mut sim)?);
    Ok(())
}

#[test]
fn ccc_worker_determinism_and_snapshot_restore() -> Result<()> {
    check_workers(&driven_bank(193)?)?;
    check_snapshot(driven_bank(6)?)
}

// Optional external fixture: set ZAMS_B01_PEX to FromScratch's verify/pex_c.spice.
// Use the folded pin topology with the repository's mock device laws. Each raw
// PEX record gets the same weight, even the records printed as 0 that a runtime
// deck would discard. Weak shunts give the mock network a unique DC point.
fn b01_topology(path: std::ffi::OsString) -> Result<Circuit> {
    let source = std::fs::read_to_string(path).unwrap();
    let mut b = builder()?;
    let mut seen = std::collections::BTreeSet::new();
    let mut rows = std::collections::BTreeSet::new();
    let mut node = |b: &mut CircuitBuilder, name: &str| {
        if name == "VSS" {
            return GROUND;
        }
        let n = b.node(name);
        if rows.insert(n) {
            b.resistor(n, GROUND, 1e3);
        }
        n
    };
    for name in ["VDDA", "VDDD", "VREFP"] {
        let rail = node(&mut b, name);
        b.voltage(rail, GROUND, Source::Dc(0.1));
    }
    let clk = node(&mut b, "CLK");
    b.voltage(clk, GROUND, Source::Pwl(vec![(0., 0.), (1., 0.1)]));
    for line in source.lines() {
        if line.starts_with('X') && line.contains("fet") {
            let (_, card) = line.split_once(' ').unwrap();
            if seen.insert(card) {
                let mut names = card.split_whitespace();
                let pins = std::array::from_fn(|_| node(&mut b, names.next().unwrap()));
                mos(&mut b, pins, 0.)?;
            }
        } else if line.starts_with('C') {
            let mut names = line.split_whitespace().skip(1);
            let [a, bottom] = std::array::from_fn(|_| node(&mut b, names.next().unwrap()));
            b.capacitor(a, bottom, 1e-15);
        }
    }
    b.build()
}

#[test]
fn b01_ccc_worker_determinism() -> Result<()> {
    let Some(path) = crate::solve_env::test_input("ZAMS_B01_PEX") else {
        return Ok(());
    };
    let c = b01_topology(path)?;
    let stats = c.ccc_plan()?.stats();
    assert_eq!(
        (stats.devices, stats.partitions, stats.max_size),
        (1415, 340, 14)
    );
    assert_eq!(stats.fallback_devices, 0);
    assert_eq!(
        stats.sizes,
        [
            (2, 185),
            (4, 55),
            (6, 26),
            (8, 38),
            (10, 34),
            (11, 1),
            (14, 1)
        ]
        .into()
    );
    assert_eq!(stats.gate_edges, 623);
    assert_eq!((stats.cap_crossings, stats.cap_pairs), (10455, 7584));
    check_workers(&c)
}

#[test]
fn b01_ccc_snapshot_restore() -> Result<()> {
    let Some(path) = crate::solve_env::test_input("ZAMS_B01_PEX") else {
        return Ok(());
    };
    check_snapshot(b01_topology(path)?)
}
