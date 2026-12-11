//! Compare point expansion after parsing the same 16,384-cell array. Run
//! `cargo bench -p zams-solve --bench hierarchy -- soa` or select `flat`.
//! For peak RSS, run the built benchmark under /usr/bin/time -v in each mode.
use std::{hint::black_box, time::Instant};
use zams_solve::{SpiceLine, SpiceTemplate};

fn main() {
    let mode = std::env::args()
        .skip(1)
        .find(|s| s != "--bench")
        .unwrap_or_else(|| "soa".into());
    let mut lines = Vec::new();
    let mut push = |text| lines.push(SpiceLine { text, source: None });
    push(".subckt cell input".into());
    for i in 0..8 {
        let left = if i == 0 {
            "input".into()
        } else {
            format!("n{}", i - 1)
        };
        push(format!("R{i} {left} n{i} 1k"));
        push(format!("C{i} n{i} 0 10p"));
    }
    push(".ends".into());
    for i in 0..16_384 {
        push(format!("X{i} rail cell"));
    }
    let template = SpiceTemplate::from_lines(lines).unwrap();
    let start = Instant::now();
    let deck = match mode.as_str() {
        "soa" => template.point(0),
        "flat" => template.point_flat(0),
        _ => panic!("expected soa or flat"),
    }
    .unwrap();
    black_box(&deck);
    println!(
        "{mode} expansion of 262144 primitives took {:?}",
        start.elapsed()
    );
}
