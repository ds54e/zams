//! Compare every binary SPICE3 sample, including signed zero and both AC quadratures.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    io::{BufRead, Read},
    process::Command,
};

const BASE: &str = "Diode bias
.param load=1k
V1 in 0 1 AC 1
R1 in out {load}
D1 out 0 dm
.model dm d(is=1e-14)
C1 out 0 10p";

#[derive(Debug, PartialEq)]
struct Plot {
    header: Vec<String>,
    samples: Vec<u64>,
}

fn run(analyses: &str, corners: &str) -> Vec<Plot> {
    let dir = test_dir::create("dcop-batch");
    fs::write(
        dir.join("bias.sp"),
        format!("{BASE}\n{analyses}\n{corners}\n.end\n"),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .env_remove("ZAMS_NGSPICE_COMPAT")
        .args(["bias.sp", "-r", "plots.raw"])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let raw = fs::read(dir.join("plots.raw")).unwrap();
    fs::remove_dir_all(dir).unwrap();

    let mut input = raw.as_slice();
    let mut plots = vec![];
    while !input.is_empty() {
        let mut header = vec![];
        loop {
            let mut line = String::new();
            assert_ne!(input.read_line(&mut line).unwrap(), 0);
            if line == "Binary:\n" {
                break;
            }
            // Titles contain the batch ordinal and dates may differ.
            if !line.starts_with("Title:") && !line.starts_with("Date:") {
                header.push(line);
            }
        }
        let count = |prefix| {
            header
                .iter()
                .find_map(|line| line.strip_prefix(prefix))
                .unwrap()
                .trim()
                .parse::<usize>()
                .unwrap()
        };
        let components = if header.iter().any(|s| s == "Flags: complex\n") {
            2
        } else {
            1
        };
        let words = count("No. Variables:") * count("No. Points:") * components;
        assert!(words > 0);
        let samples = (0..words)
            .map(|_| {
                let mut word = [0; 8];
                input.read_exact(&mut word).unwrap();
                u64::from_le_bytes(word)
            })
            .collect();
        plots.push(Plot { header, samples });
    }
    plots
}

#[test]
fn shared_op_ac_noise_and_dc_match_independent_runs_bit_for_bit() {
    let steps = [
        ".op",
        ".ac dec 3 1k 1g",
        ".noise v(out) V1 dec 3 1k 1g",
        ".dc V1 1 1.5 0.1",
        ".dc V1 0.25 1 0.25",
        ".op",
    ];
    let batch = run(&steps.join("\n"), "");
    assert_eq!(batch.len(), steps.len());
    for (plot, step) in batch.iter().zip(steps) {
        assert_eq!(std::slice::from_ref(plot), run(step, ""), "{step}");
    }
}

#[test]
fn alter_temperature_parameter_and_source_changes_rebias_each_analysis() {
    let corners =
        ".alter hotter\n.temp 85\n.alter load\n.param load=5k\n.alter lower\nV1 in 0 0.8 AC 1";
    let steps = [".op", ".ac lin 3 1k 3k", ".noise v(out) V1 lin 3 1k 3k"];
    let batch = run(&steps.join("\n"), corners);
    assert_eq!(batch.len(), 4 * steps.len());
    for (plots, step) in batch.as_chunks::<4>().0.iter().zip(steps) {
        assert_eq!(plots.as_slice(), run(step, corners), "{step}");
        for changed in &plots[1..] {
            assert_ne!(plots[0].samples, changed.samples, "{step}");
        }
    }
}
