//! 10,000 live edits across three topologies, each checked against a cold build.
//! Switches and custom devices disqualify passive reduction, so keep separate
//! live circuits for mixed models, discrete controls and reduced Newton.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use std::path::Path;
use zams_solve::{linear::Backend, *};

struct Square([Node; 2], f64);

impl DeviceEval for Square {
    fn behavioral_source(&self) -> Option<&str> {
        Some("B1")
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        // B1 out 0 I=gain*V(out)^2
        let v = p.x[0] - p.x[1];
        let i = self.1 * v * v;
        let g = 2. * self.1 * v;
        s.f.copy_from_slice(&[i, -i]);
        s.jf.copy_from_slice(&[g, -g, -g, g]);
        EvalFlags::default()
    }
}

fn add_behavior(deck: &SpiceDeck, b: &mut CircuitBuilder) -> Result<()> {
    let out = b.node("out");
    b.device(Box::new(Square([out, GROUND], deck.parameters["gain"])));
    Ok(())
}

const AXES: [(&str, f64, f64); 13] = [
    ("rv", 500., 1500.),
    ("cv", 1e-12, 4e-12),
    ("lv", 1e-8, 1e-7),
    ("supply", 0.4, 0.5),
    ("offset", 1e-6, 4e-6),
    ("leak", 1e-15, 5e-14),
    ("beta", 50., 180.),
    ("threshold", 0.2, 0.3),
    ("gain", 1e-5, 5e-5),
    ("rn", 1500., 3000.),
    ("sigma", 1e-12, 1e-10),
    ("corner", 0.8, 1.2),
    ("temp", -55., 150.),
];

fn cards(path: &Path, values: &[(&str, f64)]) -> String {
    let mut deck = format!("pre_osdi {}\n", path.display());
    for (name, value) in values {
        if *name == "temp" {
            deck.push_str(&format!(".temp {value}\n"));
        } else {
            deck.push_str(&format!(".param {name}={value}\n"));
        }
    }
    deck.push_str(
        "V1 in 0 DC {supply} AC 1
L1 in mid {lv}
R1 mid out {rv*corner}
R2 mid out 8k
C1 out 0 {cv}
I1 out 0 {offset}
I2 0 out PWL(0 0 1n 20u)
D1 out 0 dm
.model dm d(is={leak} cjo=1p)
M1 out in 0 0 nm w=2u l=1u
.model nm nmos(level=1 kp=80u vto={threshold})
Q1 in out 0 qm
.model qm npn(is=1e-16 bf={beta})
N1 out 0 native sigma={sigma}
.model native resistor(r={rn*corner})
N2 in 0 memory
.model memory resistor_2(r=1000)
",
    );
    deck
}

fn cold(path: &Path, values: &[(&str, f64)]) -> Result<Circuit> {
    let deck = parse_spice_str(&format!("cold\n{}", cards(path, values)), None)?;
    // SAFETY: the only library in this generated deck is the local C fixture.
    let mut b = unsafe { deck.circuit_builder()? };
    add_behavior(&deck, &mut b)?;
    b.build()
}

fn run(c: &mut Circuit) -> Result<Vec<u64>> {
    let mut bits = vec![];
    let mut record = |x: &[f64]| bits.extend(x.iter().map(|v| v.to_bits()));
    record(&c.dc(0., &Backend::Sparse)?);
    record(&c.operating_point(None, None, &Backend::Sparse)?);
    for point in c.dc_sweep_values("V1", &[0.41, 0.46], &Backend::Sparse)? {
        record(&point.x);
    }
    let ac = AcSweep {
        scale: AcScale::Lin,
        points: 2,
        start: 1e5,
        stop: 1e8,
    };
    for point in c.ac_sweep(&ac, &Backend::Sparse)? {
        for z in point.x {
            record(&[z.re, z.im]);
        }
    }
    let mut sim = Simulator::new(
        c.clone(),
        Config {
            initial_step: 1e-10,
            max_step: 1e-10,
            adaptive: false,
            method: Method::BackwardEuler,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    record(&sim.x);
    for _ in 0..2 {
        sim.step(2e-10)?;
        record(&[sim.time]);
        record(&sim.x);
        record(sim.accepted_charge());
        record(sim.accepted_qdot());
        record(sim.accepted_osdi_states(1).unwrap());
    }
    assert_eq!(sim.circuit.tral_arena_stats().len(), 2);
    *c = sim.circuit;
    Ok(bits)
}

#[test]
fn eight_thousand_mixed_model_edits_match_cold_bits() -> Result<()> {
    let dir = native::build_dir();
    let path = dir.join("reset.osdi");
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &path,
        &[
            "-DSTRIDE=400",
            "-DSIGMA_PROBE",
            "-DSTEP_PROBE",
            "-DACCEPT_PROBE",
            "-DACCEPT_STATE",
            "-DNO_NOISE",
        ],
    );
    let mut cache = DeckModelCache::default();
    // SAFETY: the fixture is compiled above from the checked-in ABI implementation.
    let lib = unsafe { zams_osdi::OsdiLibrary::load(&path) }.unwrap();
    cache.register_library(&path, &lib);
    let mut values = AXES.map(|(key, lo, hi)| (key, (lo + hi) / 2.));
    let template = SpiceTemplate::from_lines(
        cards(&path, &values)
            .lines()
            .map(|s| SpiceLine {
                text: s.into(),
                source: None,
            })
            .collect(),
    )?;
    let mut live = cold(&path, &values)?;
    let mut seed = 0x2210_5eed_4123_9123u64;
    let mut seen = [0; AXES.len()];
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    let mut previous = run(&mut live)?;
    let mut changed = [false; AXES.len()];
    for iteration in 0..8_000 {
        let axis = (next() % AXES.len() as u64) as usize;
        let (key, lo, hi) = AXES[axis];
        let u = (next() >> 11) as f64 / ((1u64 << 53) as f64);
        values[axis].1 = match (key, seen[axis]) {
            ("temp", 0) => lo,
            ("temp", 1) => hi,
            _ => lo + u * (hi - lo),
        };
        seen[axis] += 1;
        let sibling = (iteration % 100 == 0).then(|| live.clone());
        let deck = template.point_with_parameters(0, &values)?;
        // SAFETY: the only native library is the registered local fixture.
        let mut b = unsafe { deck.circuit_builder_cached(&mut cache)? };
        add_behavior(&deck, &mut b)?;
        let expected = run(&mut cold(&path, &values)?)?;
        if key == "sigma" {
            let mut worker = live.worker_clone_with_recipe(&[(0, key, values[axis].1)])?;
            assert_eq!(run(&mut worker)?, expected, "recipe edit {iteration}");
        }
        live = b.restamp(live)?;
        assert_eq!(run(&mut live)?, expected, "edit {iteration} {key}");
        if iteration % 10 == 0 {
            assert_eq!(run(&mut live)?, expected, "rerun {iteration}");
            live.invalidate_caches()?;
            assert_eq!(run(&mut live)?, expected, "reset {iteration}");
        }
        changed[axis] |= previous != expected;
        if let Some(mut sibling) = sibling {
            assert_eq!(run(&mut sibling)?, previous, "sibling {iteration}");
            assert_eq!(sibling.tral_arena_stats().len(), 2);
        }
        previous = expected;
        let (models, reports) = cache.entry_counts();
        assert!(models <= 1024 && reports <= 1024);
    }
    for (index, (name, ..)) in AXES.iter().enumerate() {
        assert!(
            seen[index] > 500 && changed[index],
            "unexercised axis {name}"
        );
    }
    Ok(())
}

fn controls(high: bool, on: bool) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [rail, pad, out] = ["rail", "pad", "out"].map(|name| b.node(name));
    b.voltage(rail, GROUND, Source::Dc(1.));
    let mut d = SsL2e::new(rail, pad, GROUND, 50., api::Coupling::Pin4);
    d.drive(0., if high { Logic::High } else { Logic::Low }, 6, 6);
    b.l2e(d);
    b.resistor(pad, GROUND, 1000.);
    b.resistor(rail, out, 1000.);
    b.switch(Switch {
        p: out,
        n: GROUND,
        control: None,
        ron: 10.,
        roff: 1e6,
        threshold: 0.,
        hysteresis: 0.,
        on,
    });
    b.build()
}

fn trace(c: &mut Circuit, reduced: bool) -> Result<Vec<u64>> {
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let mut result = bits(&c.dc(0., &Backend::Sparse)?);
    let mut sim = Simulator::new(
        c.clone(),
        Config {
            backend: Backend::Sparse,
            reduced_newton: reduced,
            condense: reduced,
            initial_step: 1e-10,
            max_step: 1e-10,
            adaptive: false,
            method: Method::BackwardEuler,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    result.extend(bits(&sim.x));
    for _ in 0..3 {
        sim.step(1e-9)?;
        result.push(sim.time.to_bits());
        result.extend(bits(&sim.x));
        result.extend(bits(sim.accepted_charge()));
        result.extend(bits(sim.accepted_qdot()));
    }
    if reduced {
        let timing = sim.circuit.newton_timing();
        assert_eq!(timing.condensed_rows, 1);
        assert_eq!(timing.condense_fallbacks, 0);
        let (factor, refactor) = sim.circuit.sparse_calls();
        assert!(factor > 0 && refactor > 0, "inactive reduced LU");
        // Warm the shared parameter fingerprint alongside the workspace's
        // Schur and LU factors. A stale generation must fail the next edit.
        result.push(sim.checkpoint(&[])?.static_params_hash());
    }
    *c = sim.circuit;
    Ok(result)
}

#[test]
fn thousand_driver_and_switch_edits_after_transient_match_cold_bits() -> Result<()> {
    let (mut high, mut on) = (false, false);
    let mut live = controls(high, on)?;
    let mut previous = trace(&mut live, false)?;
    for i in 0..1000 {
        if i % 2 == 0 {
            high = !high;
            live.driver_mut(0)
                .drive(0., if high { Logic::High } else { Logic::Low }, 6, 6);
        } else {
            on = !on;
            live.switch_mut(0).on = on;
        }
        let expected = trace(&mut controls(high, on)?, false)?;
        assert_ne!(expected, previous);
        assert_eq!(trace(&mut live, false)?, expected, "control edit {i}");
        previous = expected;
    }
    Ok(())
}

#[test]
fn snapshot_restores_both_pending_and_completed_control_edits() -> Result<()> {
    let mut sim = Simulator::new(controls(false, false)?, Config::default(), vec![], true)?;
    sim.circuit.driver_mut(0).drive(0., Logic::High, 6, 6);
    sim.circuit.switch_mut(0).on = true;
    let mark = sim.snapshot()?;
    sim.circuit.driver_mut(0).drive(0., Logic::Low, 6, 6);
    sim.circuit.switch_mut(0).on = false;
    sim.restore(&mark)?;
    let expected = trace(&mut controls(true, true)?, false)?;
    let mut live = sim.circuit;
    assert_eq!(trace(&mut live, false)?, expected);
    live.invalidate_caches()?;
    assert_eq!(trace(&mut live, false)?, expected);
    Ok(())
}

fn ladder(r: f64, cap: f64) -> CircuitBuilder {
    let mut b = CircuitBuilder::new();
    let [a, mid, z] = ["in", "mid", "out"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Pwl(vec![(0., 1e-4), (1e-9, 2e-4)]));
    b.resistor(a, mid, 100.);
    b.resistor(mid, z, r);
    b.capacitor(mid, GROUND, cap);
    b.resistor(z, GROUND, 100.);
    b.diode(z, GROUND, 1e-12, 0.026);
    b
}

#[test]
fn thousand_live_passive_schur_edits_match_cold_bits() -> Result<()> {
    let (mut r, mut cap) = (100., 1e-12);
    let mut live = ladder(r, cap).build()?;
    let mut previous = trace(&mut live, true)?;
    for i in 0..1000 {
        if i % 2 == 0 {
            r = 50. + (i * 37 % 211) as f64;
        } else {
            cap = (1. + (i * 71 % 199) as f64 / 100.) * 1e-12;
        }
        live = ladder(r, cap).restamp(live)?;
        let expected = trace(&mut ladder(r, cap).build()?, true)?;
        // Exclude the fingerprint when checking numerical sensitivity.
        assert_ne!(
            &expected[..expected.len() - 1],
            &previous[..previous.len() - 1]
        );
        assert_eq!(trace(&mut live, true)?, expected, "passive edit {i}");
        previous = expected;
    }
    Ok(())
}

#[test]
fn restamp_retires_the_prescribed_plate_current() -> Result<()> {
    // Adaptive Trap caches the coefficient used to recover the source
    // current I = -C dV/dt. Reusing the old plate would return -1 mA.
    let plate = |cap| {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        b.capacitor(p, GROUND, cap);
        b
    };
    let step = |c| -> Result<_> {
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::SpiceTrap,
                adaptive: true,
                initial_step: 1e-11,
                max_step: 1e-11,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.step(1e-9)?;
        let bits = sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        Ok((sim.circuit, bits))
    };
    let (live, before) = step(plate(1e-12).build()?)?;
    let (_, after) = step(plate(4e-12).restamp(live)?)?;
    let (_, expected) = step(plate(4e-12).build()?)?;
    assert_ne!(before[1], expected[1]);
    assert_eq!(after, expected);
    Ok(())
}

#[test]
fn parallel_stamps_schur_and_ticer_follow_the_new_parameter_point() -> Result<()> {
    let source = ".param r=1k c=2p
V1 in 0 PWL(0 0 1n 1)
R1 in x 3k
R2 in x {r}
R3 x out 2k
C1 out 0 {c}
R4 out 0 4k";
    let template = SpiceTemplate::from_lines(
        source
            .lines()
            .map(|line| SpiceLine {
                text: line.into(),
                source: None,
            })
            .collect(),
    )?;
    let cache = DeckModelCache::default();
    let mut live = parse_netlist("R1 initial 0 1k")?;
    let trace = |c: &mut Circuit| -> Result<Vec<u64>> {
        let out = c.node("out").unwrap().0;
        let mut bits = vec![];
        // TICER is a standalone graph transform. Feed it the current R/C
        // coefficients with the reference node numbered after the MNA rows.
        let passive = c.passive_linear_decomposition();
        let ground = c.initial().len() as u32;
        let mid = c.node("x").unwrap().0;
        let mut edges = vec![];
        for (i, j, g) in passive.g_lin {
            bits.push(g.to_bits());
            if i < j {
                edges.push((i as u32, j as u32, ticer::Branch { g: -g, c: 0. }));
            }
        }
        edges.push((
            out as u32,
            ground,
            ticer::Branch {
                g: 1. / 4000.,
                c: passive.c_lin[0].2,
            },
        ));
        let ports = [c.node("in").unwrap().0 as u32, out as u32];
        let graph = ticer::reduce(
            ground as usize + 1,
            &edges,
            &ports,
            Some(ground),
            1e8,
            0.,
            1,
        )?;
        assert!(graph.eliminated > 0);
        for (_, _, edge) in graph.edges {
            bits.extend([edge.g.to_bits(), edge.c.to_bits()]);
        }
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                backend: Backend::Schur {
                    border: vec![mid],
                    num_workers: 1,
                },
                initial_step: 1e-10,
                max_step: 1e-10,
                adaptive: false,
                method: Method::BackwardEuler,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for _ in 0..4 {
            sim.step(1e-9)?;
            bits.extend(sim.x.iter().map(|x| x.to_bits()));
        }
        *c = sim.circuit;
        Ok(bits)
    };
    for (r, c) in [(1000., 2e-12), (3.125, 3e-12), (1e7, 7e-12), (1000., 2e-12)] {
        live.apply_parameters(&template, 0, &[("R", r), ("c", c)], &cache)?;
        let mut cold = parse_netlist(
            &source
                .split_once('\n')
                .unwrap()
                .1
                .replace("{r}", &r.to_string())
                .replace("{c}", &c.to_string()),
        )?;
        let expected = trace(&mut cold)?;
        assert_eq!(trace(&mut live)?, expected);
        let mut sibling = live.clone();
        assert!(live
            .apply_parameters(&template, 0, &[("temp", -300.)], &cache)
            .is_err());
        assert!(live
            .apply_parameters(&template, 0, &[("typo", r)], &cache)
            .is_err());
        assert_eq!(trace(&mut live)?, expected);
        sibling.invalidate_caches()?;
        assert_eq!(trace(&mut sibling)?, expected);
    }
    Ok(())
}
