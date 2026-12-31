//! Build this test unchanged on 405dff43 with --release --no-run. Save the
//! executable at $CARGO_TARGET_DIR/tmp/v0490_bsim4_soa_405dff43 or set
//! BSIM4_BASELINE to its saved path. Use the same toolchain for both builds.
//! Run the candidate with --release --test v0490_bsim4_soa_turbo -- --ignored --nocapture.

use std::{array::from_fn, hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{fnv1a, parse_spice_str, FNV_OFFSET};

// Exercise the private kernel directly, without including solver/scatter time
// or adding a benchmark API. Supply the surrounding names used by its tests,
// recipe adapter and Schur helper.
#[path = "../src/osdi/bsim4_soa.rs"]
mod bsim4_soa;
// BSIM4 only needs detmath::sqrt, the correctly rounded IEEE primitive.
use std::primitive::f64 as detmath;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

struct ModelInputs {
    numeric: Vec<(String, u64)>,
    strings: Vec<(String, String)>,
}
struct ArenaRecipe {
    verified_bsim4: bool,
    model: String,
    terminals: Vec<u32>,
    inputs: ModelInputs,
    instance: Vec<(String, f64)>,
    temp_c: f64,
    tnom_c: Option<f64>,
}
mod linear {
    pub fn rank_threshold(n: usize) -> f64 {
        64. * n as f64 * f64::EPSILON
    }
}

use bsim4_soa::{qualify_bsim4_soa, Input, Lane1, Lane8, Params, SimdF64, Tile};

// Normalized Vgs, Vds, Vbs. Cutoff, subthreshold, linear, saturation,
// reverse, zero Vds, reverse breakdown bias and forward diode continuation.
// The qualified diomod=1 law continues through BV without an avalanche branch.
const EDGE: [[f64; 3]; 8] = [
    [-1.5, 1.3, -0.12],
    [0.35, 0.7, -0.08],
    [1.35, 0.05, 0.],
    [1.1, 1.4, -0.1],
    [0.85, -0.6, -0.75],
    [0.5, -0., -0.],
    [-0.25, 12.5, -0.25],
    [1.5, 0.7, 1.15],
];

fn fields(s: &str) -> Vec<(String, f64)> {
    s.split_whitespace()
        .map(|pair| {
            let (k, v) = pair.split_once('=').unwrap();
            (k.into(), v.parse().unwrap())
        })
        .collect()
}

fn card(kind: usize) -> Params<f64> {
    // Reuse the two complete SKY130 TT cards from the descriptor suite.
    let sky = |label| {
        include_str!("../src/osdi/bsim4_soa.rs")
            .split_once(label)
            .unwrap()
            .1
            .split('"')
            .nth(1)
            .unwrap()
    };
    let mut model = fields(match kind {
        0 => sky("const SKY_N:"),
        1 => sky("const SKY_P:"),
        2 => "level=54 vth0=.5 k1=.53 k2=-.0186",
        _ => "level=14 vth0=-.5 k1=.53 k2=-.0186 rbodymod=1 paramchk=0 mjs=1 mjsws=.5 jtss=1e-7",
    });
    model.push(("type".into(), polarity(kind)));
    let instance =
        fields("w=1.1e-6 l=1.6e-7 ad=2.3e-13 as=2.1e-13 pd=2.6e-6 ps=2.5e-6 nrd=2.25 nrs=1.75");
    qualify_bsim4_soa(&model, &instance, 27., None).unwrap()
}

fn polarity(kind: usize) -> f64 {
    if kind.is_multiple_of(2) {
        1.
    } else {
        -1.
    }
}

fn input(kind: usize, [gs, ds, bs]: [f64; 3]) -> Input {
    let v = [ds, gs, 0., bs, ds, 0., bs, bs - 0.007, bs + 0.009];
    Input {
        v: v.map(|x| polarity(kind) * x),
        prev: [0.; 12],
        gmin: 1e-12,
        limit: false,
        init: false,
    }
}

fn bits<V: SimdF64>(t: &Tile<V>, lane: usize) -> Vec<u64> {
    let limited = V::select(t.limited, V::one(), V::zero());
    t.current
        .iter()
        .chain(&t.charge)
        .chain(&t.next)
        .chain([&limited])
        .chain(t.g.iter().flatten())
        .chain(t.c.iter().flatten())
        .chain(&t.lr)
        .chain(&t.lq)
        .map(|x| {
            let value = x.lane(lane);
            assert!(value.is_finite(), "lane {lane} {value:e}");
            value.to_bits()
        })
        .collect()
}

fn digest(words: &[u64]) -> u64 {
    words
        .iter()
        .fold(FNV_OFFSET, |h, x| fnv1a(h, &x.to_le_bytes()))
}

fn evaluate(cards: &[Params<f64>], inputs: &[Input]) -> Vec<u64> {
    let mut t = Tile::<Lane8>::new(cards);
    t.eval_residual_batch(inputs);
    let probe = from_fn::<_, 8, _>(|i| bits(&t, i));
    t.eval_batch(inputs);
    let mut result = Vec::new();
    for (i, trial) in probe.iter().enumerate() {
        let full = bits(&t, i);
        assert_eq!(&trial[..31], &full[..31], "residual lane {i}");
        let j = if i < inputs.len() { i } else { 0 };
        let mut scalar = Tile::<Lane1>::new(&cards[j..=j]);
        scalar.eval_batch(&inputs[j..=j]);
        assert_eq!(full, bits(&scalar, 0), "scalar lane {i}");
        result.extend(full);
    }
    result
}

#[test]
fn lane8_edge_cases_are_bit_exact_across_workers() {
    let cards: [_; 4] = from_fn(card);
    let run = |workers: usize| {
        let mut groups = vec![Vec::new(); 16];
        std::thread::scope(|scope| {
            for (chunk, out) in groups.chunks_mut(16 / workers).enumerate() {
                let cards = &cards;
                scope.spawn(move || {
                    for (i, dest) in out.iter_mut().enumerate() {
                        let k = chunk * (16 / workers) + i;
                        let kind = |lane: usize| if k < 4 { k } else { (k + lane) % 4 };
                        let p: [_; 8] = from_fn(|j| cards[kind(j)]);
                        let x: [_; 8] = from_fn(|j| {
                            let mut x = input(kind(j), EDGE[(j + k / 4) % 8]);
                            if k >= 8 && j % 3 != 0 {
                                x.limit = true;
                                x.init = j == 1;
                                x.prev[3] = -0.4;
                                x.prev[11] = 0.55;
                            }
                            x
                        });
                        let n = if k < 8 { 8 } else { k - 7 };
                        *dest = evaluate(&p[..n], &x[..n]);
                    }
                });
            }
        });
        groups
    };
    let single = run(1);
    // All 211 slots per lane in 405dff43, including signed zeros and padding.
    #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
    assert_eq!(
        single.iter().map(|g| digest(g)).collect::<Vec<_>>(),
        [
            0xdebe_4810_7f08_1ec9,
            0xcc86_eee3_37d9_40d4,
            0x9676_11bb_fc6e_23f7,
            0xc17a_a1db_f733_7b3a,
            0x08b8_d8dc_143e_53d1,
            0xd042_c24b_d095_b5a3,
            0x3a11_ab44_da1e_8087,
            0xc989_b73f_ed8f_1b39,
            0x3089_725c_08f3_db15,
            0xbeb0_0081_868a_8fe7,
            0x68b3_a905_0c08_2f90,
            0x4a25_8819_da9d_55f0,
            0xc151_5512_6445_8c79,
            0x4774_90a0_4ada_33a1,
            0xd9a7_9d3a_1dff_60a1,
            0xd51a_efd9_1331_fd64,
        ]
    );
    for workers in [4, 8] {
        for (i, (a, b)) in single.iter().zip(run(workers)).enumerate() {
            assert_eq!(a, &b, "{workers} threads, tile {i}");
        }
    }
}

fn measure(full: bool) -> (f64, u64) {
    const REPEATS: usize = 8192;
    let mut points = EDGE;
    points[5..].copy_from_slice(&[[1.5, 0.7, -0.6], [1.8, 1.75, -0.3], [0.2, -0.35, -0.42]]);
    let mut cases: [_; 3] = from_fn(|kind| {
        (
            Tile::<Lane8>::new(&[card(kind); 8]),
            points.map(|v| input(kind, v)),
        )
    });
    let mut run = |n: usize| {
        for _ in 0..n {
            for (tile, x) in &mut cases {
                if full {
                    tile.eval_batch(black_box(x));
                } else {
                    tile.eval_residual_batch(black_box(x));
                }
                black_box(&*tile);
            }
        }
    };
    run(512);
    let start = Instant::now();
    run(REPEATS);
    let ns = start.elapsed().as_nanos() as f64 / (REPEATS * 8 * cases.len()) as f64;
    let words: Vec<_> = cases
        .iter()
        .flat_map(|(tile, _)| (0..8).flat_map(|i| bits(tile, i)))
        .collect();
    (ns, digest(&words))
}

fn sample(binary: &Path, mode: &str) -> (f64, u64) {
    let result = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("BSIM4_SAMPLE", mode)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let stdout = String::from_utf8(result.stdout).unwrap();
    let mut fields = stdout.split_once("SAMPLE ").unwrap().1.split_whitespace();
    (
        fields.next().unwrap().parse().unwrap(),
        fields.next().unwrap().parse().unwrap(),
    )
}

#[test]
#[ignore = "paired Lane8 release timings"]
fn paired_release() {
    if let Ok(mode) = std::env::var("BSIM4_SAMPLE") {
        let (ns, hash) = measure(mode == "full");
        println!("SAMPLE {ns} {hash}");
        return;
    }
    let base = std::env::var_os("BSIM4_BASELINE")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_TARGET_TMPDIR")).join("v0490_bsim4_soa_405dff43"));
    assert!(
        base.is_file(),
        "missing 405dff43 test executable at {}",
        base.display()
    );
    let current = std::env::current_exe().unwrap();
    for mode in ["residual", "full"] {
        let mut pairs = Vec::new();
        for i in 0..11 {
            let mut order = [Path::new(&base), &current];
            if i % 2 == 1 {
                order.reverse();
            }
            let mut pair = order.map(|path| sample(path, mode));
            if i % 2 == 1 {
                pair.reverse();
            }
            let [(a, before), (b, after)] = pair;
            assert_eq!(before, after, "{mode}");
            pairs.push((a / b, a, b));
        }
        pairs.sort_by(|x, y| x.0.total_cmp(&y.0));
        let wins = pairs.iter().filter(|p| p.0 > 1.).count();
        let (speedup, a, b) = pairs[pairs.len() / 2];
        println!("{mode}, median of 11 pairs, {wins} wins, 405dff43 {a:.3} -> candidate {b:.3} ns/dev ({speedup:.4}x)");
    }
}
