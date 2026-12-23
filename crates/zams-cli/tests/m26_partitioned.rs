// SPDX-License-Identifier: Apache-2.0
//! Full-deck check including DC initialization, companion stamps and history.
use std::{fmt::Write, fs, process::Command, time::Instant};

#[test]
#[ignore = "large generated RC decks, run explicitly for solver qualification"]
fn rc_banks_have_identical_accepted_trajectories() {
    let dir = std::env::temp_dir().join(format!("zams-m26-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let path = dir.join("banks.sp");
    for n in [100_000, 200_000] {
        let mut deck = String::from("RC banks\nIin 0 rail PWL(0 1m 1n 1.01m)\nRbias rail 0 1\n");
        for i in 1..n {
            let from = if i % 128 == 1 {
                "rail".to_owned()
            } else {
                format!("n{}", i - 1)
            };
            writeln!(
                deck,
                "R{i} {from} n{i} 100\nC{i} n{i} 0 1p\nRg{i} n{i} 0 1k"
            )
            .unwrap();
        }
        deck.push_str(".tran 1p 4p 0 1p\n.end\n");
        fs::write(&path, deck).unwrap();
        let run = |threads: &str| {
            let start = Instant::now();
            let output = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args([
                    "sim",
                    "--netlist",
                    "banks.sp",
                    "--probe",
                    "v(n1)",
                    "--profile",
                    "--method",
                    "be",
                    "--threads",
                    threads,
                ])
                .output()
                .unwrap();
            let log = String::from_utf8(output.stderr).unwrap();
            assert!(output.status.success(), "{log}");
            let hash = log
                .split_whitespace()
                .find_map(|s| s.strip_prefix("trajectory_hash="))
                .unwrap();
            assert!(!hash.is_empty());
            assert!(!output.stdout.is_empty());
            eprintln!("{n} nodes {threads}T {:?} {hash}", start.elapsed());
            (hash.to_owned(), output.stdout)
        };
        assert_eq!(run("1"), run("8"));
    }
    fs::remove_dir_all(dir).unwrap();
}
