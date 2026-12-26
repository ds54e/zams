use std::{fmt::Write as _, path::Path, time::Instant};
use zams_solve::{
    fnv1a, hash_state, parse_netlist, parse_spice_str,
    ticer::{self, Branch, Edge},
    Circuit, DeckModelCache, Method, Node, Simulator, SpiceTemplate, FNV_OFFSET, GROUND,
};

// Each lane has eleven series resistors, eleven shunts, two couplings
// and a MOS load. Use distinct subcircuits so a 50k-element run also
// tokenizes 50k physical device cards.
fn pex(cells: usize, lanes: usize) -> String {
    let mut deck = String::from(
        "* Hierarchical RC extraction\n\
         .model ndev nmos level=1 vto=0.43 kp=72u lambda=0.025\n\
         Vrail Supply 0 1.8\n\
         Vbias Bias 0 PWL(0 0.35 600p 1.3)\n",
    );
    for cell in 0..cells {
        writeln!(deck, ".subckt Bank{cell} Vdd In width=1.28u").unwrap();
        for lane in 0..lanes {
            let tap = |n: usize| format!("Net_{lane}:metal3_{n}");
            let mut prev = "Vdd".to_string();
            for seg in 1..=11 {
                let id = lane * 11 + seg;
                let node = tap(seg);
                let val = if seg == 1 {
                    "4.5k".to_string()
                } else {
                    format!("{}.{}", (id % 4) + 1, (cell + id * 57) % 997)
                };
                writeln!(
                    deck,
                    "R{id} {prev} {node} {val}\nC{id} {node} 0 {}.{}f",
                    1 + seg % 3,
                    (cell * 3 + id * 7) % 197
                )
                .unwrap();
                prev = node;
            }
            writeln!(
                deck,
                "Cc{lane} {} In 0.175f\nCx{lane} {} Net_{}:metal3_8 1.23f",
                tap(6),
                tap(4),
                (lane + 1) % lanes
            )
            .unwrap();
        }
        for lane in 0..lanes {
            writeln!(
                deck,
                "M{lane} Net_{lane}:metal3_11 In 0 0 ndev\n+ w={{width*1.25}} l=0.18u"
            )
            .unwrap();
        }
        writeln!(deck, ".ends Bank{cell}\nX{cell} Supply Bias Bank{cell}").unwrap();
    }
    deck.push_str(".tran 10p 500p\n.end\n");
    deck
}

// Every resistor here is between non-ground nodes. Take its one upper
// off-diagonal conductance and append the actual ordered capacitor stamps.
// Keep both driven nodes and every MOS drain fixed during reduction.
fn rc(c: &Circuit) -> (usize, Vec<Edge>, Vec<u32>) {
    let gnd = c.initial().len();
    let id = |n: Node| if n == GROUND { gnd as u32 } else { n.0 as u32 };
    let mut edges = Vec::new();
    for (i, j, g) in c.passive_linear_decomposition().g_lin {
        if i < j {
            edges.push((i as u32, j as u32, Branch { g: -g, c: 0. }));
        }
    }
    for &(p, n, c) in c.fixed_capacitors() {
        edges.push((id(p), id(n), Branch { g: 0., c }));
    }
    let mut ports = vec![id(c.node("supply").unwrap()), id(c.node("bias").unwrap())];
    ports.extend(c.mos_models().map(|m| id(m.terminals[0])));
    (gnd, edges, ports)
}

fn edge_hash(edges: &[Edge]) -> u64 {
    edges.iter().fold(FNV_OFFSET, |h, &(p, n, b)| {
        let h = fnv1a(fnv1a(h, &p.to_le_bytes()), &n.to_le_bytes());
        hash_state(h, b.g, &[b.c])
    })
}

fn circuit_hash(c: &Circuit, edges: &[Edge]) -> u64 {
    let mut h = edge_hash(edges);
    for (name, node) in c.named_nodes() {
        h = fnv1a(fnv1a(h, name.as_bytes()), &(node.0 as u64).to_le_bytes());
    }
    for m in c.mos_models() {
        for n in m.terminals {
            h = fnv1a(h, &(n.0 as u64).to_le_bytes());
        }
        h = hash_state(h, m.vth, &[m.kp, m.lambda, m.w, m.l, m.multiplier]);
    }
    h
}

fn reduction_hash(r: &ticer::Reduction) -> u64 {
    let mut h = edge_hash(&r.edges);
    for (f, d, e) in r.delta_y {
        h = hash_state(h, f, &[d, e]);
    }
    hash_state(h, r.max_pivot_error, &[])
}

fn work(s: ticer::KronStats) -> (usize, usize, usize) {
    (s.pivots, s.nnz_lu, s.max_degree)
}

fn reduce(ground: usize, edges: &[Edge], ports: &[u32], threads: usize) -> ticer::Reduction {
    ticer::reduce(
        ground + 1,
        edges,
        ports,
        Some(ground as u32),
        1e8,
        0.01,
        threads,
    )
    .unwrap()
}

// Captured with this driver linked against 8f8bfa2fa9c6. Hash IEEE bits,
// including signed zeros, and traverse the actual MNA row and stamp order.
#[test]
fn hierarchical_pex_matches_release_bits() {
    // Even the small case exceeds the packed-card threshold.
    let text = pex(2, 6);
    let mut config = parse_spice_str(&text, None)
        .unwrap()
        .transient_config()
        .unwrap();
    config.method = Method::SpiceTrap;
    config.chgtol = Some(1e-14);
    config.rtol = 1e-3;
    let [exact_1t, exact_4t, exact_8t] = [1, 4, 8].map(|threads| {
        let c = parse_netlist(&text).unwrap();
        let (ground, edges, ports) = rc(&c);
        assert_eq!((c.named_nodes().count(), ground), (134, 136));
        assert_eq!(
            (
                edges.len(),
                c.fixed_capacitors().len(),
                c.mos_models().count()
            ),
            (288, 156, 12)
        );
        assert_eq!(circuit_hash(&c, &edges), 0x26ee_676e_3567_af27);
        let reduced = reduce(ground, &edges, &ports, threads);
        assert_eq!(
            (
                reduced.eliminated,
                reduced.block_eliminated,
                reduced.edges.len()
            ),
            (84, 84, 121)
        );
        assert_eq!(reduced.verification, ticer::Verification::Exact);
        assert_eq!(work(reduced.original), (120, 904, 9));
        assert_eq!(work(reduced.reduced), (36, 400, 9));
        let reduction = reduction_hash(&reduced);
        config.osdi_workers = threads;
        let mut sim = Simulator::new(c, config.clone(), vec![], true).unwrap();
        let initial = hash_state(FNV_OFFSET, sim.time, &sim.x);
        sim.advance(500e-12).unwrap();
        // Includes time and every unknown at every accepted step and jump.
        let trajectory = sim.trajectory_digest().expect("missing trajectory digest");
        (reduction, initial, trajectory)
    });
    assert_eq!(exact_4t, exact_1t);
    assert_eq!(exact_8t, exact_1t);

    // Cross the 512-port threshold so CI covers both serial and parallel
    // replays of the probe factors. No time limits are imposed here.
    let c = parse_netlist(&pex(52, 10)).unwrap();
    let (ground, edges, ports) = rc(&c);
    assert_eq!(circuit_hash(&c, &edges), 0xf7e6_5260_ddf4_1247);
    let [sampled_1t, sampled_4t, sampled_8t] = [1, 4, 8].map(|threads| {
        let r = reduce(ground, &edges, &ports, threads);
        assert_eq!(r.verification, ticer::Verification::Sampled16);
        assert_eq!(
            (r.eliminated, r.block_eliminated, r.edges.len()),
            (3640, 3636, 5201)
        );
        assert_eq!(work(r.original), (5200, 28808, 2));
        assert_eq!(work(r.reduced), (1560, 12168, 2));
        reduction_hash(&r)
    });
    assert_eq!(sampled_4t, sampled_1t);
    assert_eq!(sampled_8t, sampled_1t);

    // Platform math libraries can round hypot, powf and cbrt differently.
    #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
    {
        let (reduction, initial, trajectory) = exact_1t;
        assert_eq!(reduction, 0x886a_b137_3da1_3b2b);
        assert_eq!(initial, 0x8555_2764_bf0a_661a);
        assert_eq!(trajectory, 0x5f1d_bccd_fe9c_de74);
        assert_eq!(sampled_1t, 0xbd01_6b0b_cfde_0548);
    }
}

// Build this test at both revisions. Only the test driver is copied into
// a scratch export of 8f8bfa2fa9c6. Use the same release profile for both.
//   ref=$(mktemp -d)
//   git archive 8f8bfa2fa9c6 | tar -x -C "$ref"
//   cp crates/zams-solve/tests/v0480_startup_ticer_turbo.rs "$ref/crates/zams-solve/tests/"
//   (cd "$ref" && cargo test --offline --locked --release -p zams-solve \
//      --test v0480_startup_ticer_turbo --no-run)
//   cp <printed test executable> "$ref/reference"
//   V0480_BASELINE="$ref/reference" cargo test --offline --locked --release \
//      -p zams-solve --test v0480_startup_ticer_turbo -- --ignored --nocapture
#[test]
#[ignore = "paired release benchmark, requires the 8f8bfa2fa9c6 test executable"]
fn paired_startup() {
    use std::{env, fs, process::Command};
    if cfg!(debug_assertions) {
        panic!("use --release");
    }
    if let Some(deck) = env::var_os("V0480_SAMPLE") {
        let threads = env::var("V0480_THREADS").unwrap().parse().unwrap();
        sample(Path::new(&deck), threads);
        return;
    }
    let baseline = env::var_os("V0480_BASELINE").expect("build the reference test at 8f8bfa2fa9c6");
    let current = env::current_exe().unwrap();
    assert_ne!(fs::canonicalize(&baseline).unwrap(), current);
    let path = env::temp_dir().join(format!("v0480-{}.sp", std::process::id()));
    std::io::Write::write_all(
        &mut fs::File::create_new(&path).unwrap(),
        pex(200, 10).as_bytes(),
    )
    .unwrap();
    for workers in [1, 4, 8] {
        let run = |exe: &Path| {
            let output = Command::new(exe)
                .args(["--exact", "paired_startup", "--ignored", "--nocapture"])
                .env("V0480_SAMPLE", &path)
                .env("V0480_THREADS", workers.to_string())
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let out = String::from_utf8(output.stdout).unwrap();
            let ns = out.split_once("sample ").unwrap().1.lines().next().unwrap();
            ns.split_whitespace()
                .map(|n| n.parse::<f64>().unwrap() / 1e6)
                .collect::<Vec<_>>()
        };
        let mut pairs = Vec::new();
        for i in 0..10 {
            let pair = if i % 2 == 0 {
                (run(Path::new(&baseline)), run(&current))
            } else {
                let b = run(&current);
                (run(Path::new(&baseline)), b)
            };
            pairs.push(pair);
        }
        let median = |mut xs: Vec<f64>| {
            xs.sort_by(f64::total_cmp);
            (xs[4] + xs[5]) * 0.5
        };
        for (i, label) in [
            "parse",
            "elaborate+stamp",
            "assemble",
            "extract",
            "TICER",
            "total",
        ]
        .iter()
        .enumerate()
        {
            let a = median(pairs.iter().map(|(a, _)| a[i]).collect());
            let b = median(pairs.iter().map(|(_, b)| b[i]).collect());
            let saved = median(pairs.iter().map(|(a, b)| a[i] - b[i]).collect());
            let ratio = median(pairs.iter().map(|(a, b)| a[i] / b[i]).collect());
            let wins = pairs.iter().filter(|(a, b)| a[i] > b[i]).count();
            eprintln!("{workers}T {label:<16} 8f8bfa2fa9c6 {a:.3} ms  current {b:.3} ms  paired {ratio:.3}x  saved {saved:.3} ms  {wins}/10");
        }
    }
    fs::remove_file(path).unwrap();
}

fn sample(deck: &Path, threads: usize) {
    // The configuration hook runs after the last stamp, before builder.build().
    let mut c = parse_netlist("R1 init 0 1k").unwrap();
    let a = Instant::now();
    let template = SpiceTemplate::from_file(deck).unwrap();
    let b = Instant::now();
    let mut stamped = b;
    c.apply_parameters_with(&template, 0, &[], &DeckModelCache::default(), |_, _| {
        stamped = Instant::now();
        Ok(())
    })
    .unwrap();
    let d = Instant::now();
    let (ground, edges, ports) = rc(&c);
    let e = Instant::now();
    let reduced = reduce(ground, &edges, &ports, threads);
    let f = Instant::now();
    assert_eq!((c.named_nodes().count(), ground), (22002, 22004));
    assert_eq!((edges.len(), c.fixed_capacitors().len()), (48000, 26000));
    assert_eq!(c.mos_models().count(), 2000);
    assert_eq!(circuit_hash(&c, &edges), 0xc33d_85ee_ccaf_d840);
    assert_eq!(
        (
            reduced.eliminated,
            reduced.block_eliminated,
            reduced.edges.len()
        ),
        (14000, 13965, 20001)
    );
    assert_eq!(reduced.verification, ticer::Verification::Sampled16);
    assert_eq!(work(reduced.original), (20000, 110800, 2));
    assert_eq!(work(reduced.reduced), (6000, 46800, 2));
    assert_eq!(reduction_hash(&reduced), 0x83ce_0769_3258_9756);
    print!("sample");
    for t in [b - a, stamped - b, d - stamped, e - d, f - e, f - a] {
        print!(" {}", t.as_nanos());
    }
    println!();
}
