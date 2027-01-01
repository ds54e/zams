//! Operating point and source continuation regressions, including CLI entry paths.
use std::{fs, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

fn run(cards: &str, args: &[&str], code: i32) -> String {
    let dir = test_dir::create("dc-root");
    fs::write(dir.join("case.sp"), format!("* DC root\n{cards}\n.end\n")).unwrap();
    let mut reference = None;
    for threads in ["1", "4", "8"] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .args(["--threads", threads])
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(
            out.status.code(),
            Some(code),
            "{args:?} {threads}T {err}\n{cards}"
        );
        if code != 0 {
            assert!(err.contains("singular matrix block"), "{args:?} {err}");
        }
        let text = String::from_utf8(out.stdout).unwrap();
        if let Some(first) = &reference {
            assert_eq!(first, &text, "{args:?} {threads}T");
        } else {
            reference = Some(text);
        }
    }
    fs::remove_dir_all(dir).unwrap();
    reference.unwrap()
}

#[test]
fn isolated_supply_rank_is_independent_of_drive_and_other_blocks() {
    // Equal ground ties fix the common mode to zero. A zero DC RHS is
    // consistent even when the small-signal response has lost that mode.
    for (ties, code) in [("1e9", 0), ("1e14", 4), ("1e15", 4)] {
        for extra in ["", "Vd d 0 1\nRd d e 1k\nD1 e 0 dm\n.model dm d"] {
            for (drive, card, args) in [
                ("12", ".op", &["op", "case.sp"][..]),
                ("12", ".tran 1u 2u", &["sim", "case.sp", "--probe", "v(a)"]),
                (
                    "dc 0 ac 1",
                    ".ac lin 1 1k 1k",
                    &["ac", "case.sp", "--probe", "v(a)"],
                ),
                ("dc 0 ac 1", ".tf v(a) V1", &["case.sp"]),
                (
                    "dc 0 ac 1",
                    ".noise v(a) V1 lin 1 1k 1k",
                    &["noise", "case.sp", "--probe", "v(a)"],
                ),
                (
                    "dc 0 sin(0 12 1k)",
                    ".tran 10u 0.25m",
                    &[
                        "hb",
                        "--netlist",
                        "case.sp",
                        "--fund",
                        "1k",
                        "--harmonics",
                        "3",
                        "--probe",
                        "v(a)",
                    ],
                ),
            ] {
                let (r1, r2) = if card.starts_with(".ac") {
                    ("0.01", "0.07")
                } else {
                    ("0.1", "0.7")
                };
                run(&format!("V1 a b {drive}\nR1 a c {r1}\nR2 c b {r2}\nRa a 0 {ties}\nRb b 0 {ties}\n{extra}\n{card}"), args, code);
            }
        }
    }
}
