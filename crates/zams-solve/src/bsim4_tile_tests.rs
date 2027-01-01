//! Eight unrelated transistors can share one SIMD tile. Packing must not
//! appear in the assembled sparsity pattern or in any analysis result.
use super::*;
use crate::{
    floquet::{ForcedOrbit, Shooting},
    parse_netlist, Config, Simulator,
};
use std::collections::BTreeSet;

const HZ: f64 = 1e8;

// Alternate polarities, so that both rails see every tile. Apart from the
// supply and the input no two stages have a node in common.
fn bank(stages: usize, body: bool, extra: &str) -> Result<Circuit> {
    let body = u8::from(body);
    let mut deck = format!(
        ".model n nmos level=54 rbodymod={body} tnoimod=1
.model p pmos level=54 vth0=-0.5 rbodymod={body} tnoimod=1
Vdd dd 0 1.8
Vin in 0 DC 0.9 AC 1 SIN(0.9 50m 100meg)
",
    );
    for i in 0..stages {
        let (model, rail, other) = if i % 2 == 0 {
            ("n", "0", "dd")
        } else {
            ("p", "dd", "0")
        };
        deck += &format!(
            "M{i} d{i} g{i} {rail} {rail} {model} w={}u l=0.18u
RG{i} in m{i} {}
CM{i} m{i} 0 1f
RH{i} m{i} g{i} 20
CG{i} g{i} 0 1f
RL{i} {other} d{i} {}k
CL{i} d{i} 0 2f
",
            1. + 0.05 * i as f64,
            100 + i,
            5 + i % 3,
        );
    }
    parse_netlist(&(deck + extra))
}

fn native_tiles(c: &Circuit) -> &[Arc<osdi::Bsim4Device>] {
    &c.core.bsim4_batches
}

fn bits(x: &[f64]) -> impl Iterator<Item = u64> + '_ {
    x.iter().map(|v| v.to_bits())
}

#[test]
fn packed_transistors_keep_individual_sparsity() -> Result<()> {
    let count = |stages| -> Result<_> {
        let c = bank(stages, true, "")?;
        let w = c.workspace.lock().unwrap();
        Ok(w.matrix.nnz())
    };
    // Each N/P pair adds the same number of entries, in full tiles, across
    // a tile boundary and in a partial last tile.
    let small = count(2)?;
    let pair = count(4)? - small;
    for stages in [8, 18, 32, 36, 64] {
        assert_eq!(count(stages)?, small + (stages / 2 - 1) * pair, "{stages}");
    }

    let c = bank(36, true, "")?;
    assert_eq!(native_tiles(&c).len(), 5);
    let w = c.workspace.lock().unwrap();
    let rails: BTreeSet<_> = ["dd", "in"].map(|s| c.node(s).unwrap()).into();
    let mut owner = BTreeMap::new();
    let mut allowed = BTreeSet::new();
    let mut stage = 0;
    for tile in native_tiles(&c) {
        for rows in tile.lane_nodes() {
            for &i in &rows {
                for &j in &rows {
                    allowed.insert((i, j));
                }
                if i != GROUND && !rails.contains(&i) {
                    assert!(owner.insert(i.0, stage).is_none_or(|s| s == stage));
                }
            }
            stage += 1;
        }
    }
    assert_eq!(stage, 36);
    let mut widest = 0;
    for (&i, stage) in &owner {
        let row = w.matrix.row(i);
        widest = widest.max(row.len());
        for (j, _) in row {
            assert!(owner.get(j).is_none_or(|s| s == stage), "({i}, {j})");
        }
    }
    // Nine transistor nodes at most, plus the gate resistor.
    assert!(widest <= 10, "{widest}");
    // The flow and charge slots cover their declared entries exactly.
    for (dev, d) in c.core.devices.iter().zip(&w.prepared) {
        let nodes = dev.0.nodes();
        for (k, (f, q)) in d.jf.iter().zip(&d.jq).enumerate() {
            let (r, c) = (k / nodes.len(), k % nodes.len());
            let live = nodes[r] != GROUND && nodes[c] != GROUND;
            assert_eq!(f.is_some(), live && dev.0.resist_entry(r, c));
            assert_eq!(q.is_some(), live && dev.0.charge_entry(r, c));
            if f.is_some() || q.is_some() {
                assert!(allowed.contains(&(nodes[r], nodes[c])));
            }
        }
    }
    Ok(())
}

// Sum the complete local stamps, including any derivative without a slot.
#[test]
fn masked_assembly_matches_complete_local_stamps() -> Result<()> {
    let c = bank(36, true, "")?;
    let n = c.core.init.len();
    for seed in 0..6 {
        let x: Vec<_> = (0..n)
            .map(|i| 1.8 * ((i * 7 + seed * 5) % 11) as f64 / 10.)
            .collect();
        let (g, cap) = c.jacobians(0., &x)?;
        let mut flow: Vec<Vec<f64>> = vec![vec![0.; n]; n];
        let mut charge = flow.clone();
        for i in 0..n {
            for &(j, v) in c.core.g.row(i) {
                flow[i][j] += v;
            }
            for &(j, v) in c.core.q.lin.row(i) {
                charge[i][j] += v;
            }
        }
        for dev in &c.core.devices {
            let nodes = dev.0.nodes();
            let (mut local, mut out) = (Vec::new(), LocalStamp::default());
            evaluate(&*dev.0, 0., &x, EvalMode::SAMPLE, &mut local, &mut out);
            for (r, &i) in nodes.iter().enumerate() {
                for (k, &j) in nodes.iter().enumerate() {
                    if i != GROUND && j != GROUND {
                        flow[i.0][j.0] += out.jf[r * nodes.len() + k];
                        charge[i.0][j.0] += out.jq[r * nodes.len() + k];
                    }
                }
            }
        }
        for (actual, expected) in [(&g, flow), (&cap, charge)] {
            for (i, row) in expected.iter().enumerate() {
                let scale = row.iter().map(|v| v.abs()).fold(0., f64::max);
                for (j, &v) in row.iter().enumerate() {
                    assert!((actual.get(i, j) - v).abs() <= 1e-14 * scale, "({i}, {j})");
                }
            }
        }
    }
    Ok(())
}

// A weakly returned floating capacitor. Its transient assembles charge into
// a projected matrix, which has only the charge pattern on device rows.
const FLOAT: &str = "CF fa fc 1f
RA fa 0 1g
RC fc d0 1k";

fn complex_bits<'a>(x: impl IntoIterator<Item = &'a crate::Complex64>) -> Vec<u64> {
    x.into_iter()
        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
        .collect()
}

fn repeats_across_workers(run: impl Fn(usize) -> Result<Vec<u64>>) -> Result<()> {
    let reference = run(1)?;
    for workers in [4, 8] {
        assert_eq!(run(workers)?, reference, "{workers}T");
    }
    Ok(())
}

#[test]
fn packed_transistors_repeat_dc_ac_and_transient_across_workers() -> Result<()> {
    for extra in ["", FLOAT] {
        let c = bank(36, true, extra)?;
        let projected = !extra.is_empty();
        assert_eq!(c.core.projects_transient(), projected);
        let out = ["d0", "d1", "d35"].map(|s| c.node(s).unwrap());
        repeats_across_workers(|workers| {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut trace: Vec<_> = bits(&c.dc(0., &Backend::Sparse)?).collect();
            let freq = [1e3, 1e8, 1e11];
            for z in c.map_ac_frequencies(&freq, None, workers, &Backend::Sparse, |p| {
                out.map(|n| p.x[n.0])
            })? {
                assert!(z.iter().all(|z| z.norm2() > 0.));
                trace.extend(complex_bits(&z));
            }
            let config = Config {
                osdi_workers: workers,
                backend: Backend::Sparse,
                max_step: 1e-10,
                ..Config::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            let start = sim.voltage(out[0]);
            let mut swing = 0_f64;
            for i in 1..=10 {
                sim.advance(i as f64 * 0.7e-9)?;
                swing = swing.max((sim.voltage(out[0]) - start).abs());
                trace.extend(bits(&sim.x));
            }
            assert!(swing > 0.01, "{swing}");
            trace.push(sim.trajectory_digest().unwrap());
            // Cover the projected matrix and the direct CSC scatter, which
            // bind their own slots, rather than the same path twice.
            let w = sim.circuit.workspace.lock().unwrap();
            assert_eq!(w.floating.is_some(), projected);
            assert_eq!(w.fused.is_some(), !projected);
            Ok(trace)
        })?;
    }
    Ok(())
}

#[test]
fn packed_transistors_repeat_periodic_analyses_across_workers() -> Result<()> {
    // One full tile and a single remaining transistor. The sideband systems
    // verify whole tiles within a work limit, so give them a shorter one.
    let c = bank(9, true, "")?;
    assert_eq!(native_tiles(&c).len(), 2);
    let small = bank(4, false, "")?;
    let out = c.node("d0").unwrap();
    let small_out = small.node("d0").unwrap();
    repeats_across_workers(|workers| {
        let (c, small) = (c.worker_clone()?, small.worker_clone()?);
        c.set_osdi_workers(workers);
        small.set_osdi_workers(workers);
        let hb = c.harmonic_balance(HZ, 9)?;
        let mut trace = complex_bits(hb.harmonics.iter().flatten());
        // These systems also serve noise. Folding through a native device is
        // covered with HB PNoise, as its model has no noise sources.
        let orbit = small.harmonic_balance(HZ, 9)?;
        let bands = small.hb_pac(&orbit, 1e6, &small.ac_rhs(Some("vin"))?)?;
        assert!(bands[9][small_out.0].norm2() > 0.);
        trace.extend(complex_bits(bands.iter().flatten()));
        let transfer = small.hb_pxf(&orbit, 1e6, (small_out, GROUND))?;
        trace.extend(complex_bits(transfer.points.iter().flat_map(|p| &p.gains)));
        let config = Config {
            osdi_workers: workers,
            backend: Backend::Sparse,
            adaptive: false,
            initial_step: 1e-10,
            max_step: 1e-10,
            ..Config::default()
        };
        let sim = Simulator::new(c, config, vec![], true)?;
        let cfg = Shooting {
            period: 1. / HZ,
            max_newton: 20,
            atol: 1e-9,
            rtol: 1e-7,
        };
        let orbit = ForcedOrbit::shoot(&sim, cfg)?;
        for (t, x) in orbit.samples() {
            trace.push(t.to_bits());
            trace.extend(bits(x));
        }
        // Both periodic solvers describe the same orbit.
        let (_, x) = orbit.samples().next().unwrap();
        let start = hb.harmonics[0][out.0].re
            + hb.harmonics[1..].iter().map(|h| 2. * h[out.0].re).sum::<f64>();
        assert!((x[out.0] - start).abs() < 1e-3, "{} {start}", x[out.0]);
        Ok(trace)
    })
}

// A transistor has the same bias alone as in a full tile.
#[test]
fn tile_neighbours_do_not_move_the_operating_point() -> Result<()> {
    let c = bank(36, true, "")?;
    let x = c.dc(0., &Backend::Sparse)?;
    let alone = bank(2, true, "")?;
    let y = alone.dc(0., &Backend::Sparse)?;
    for name in ["d0", "g0", "d1", "g1"] {
        let (a, b) = (x[c.node(name).unwrap().0], y[alone.node(name).unwrap().0]);
        assert!((a - b).abs() < 1e-9, "{name}: {a} {b}");
    }
    Ok(())
}
