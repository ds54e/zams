use std::{fs, path::PathBuf, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        Self(test_dir::create("analysis"))
    }

    fn deck(&self, src: &str) {
        fs::write(self.0.join("case.sp"), src).unwrap();
    }

    // Numeric commands emit round-trip decimals. Compare every output byte,
    // including the signs of zeros and the order of the rows.
    fn run(&self, args: &[&str]) -> String {
        let mut reference = None;
        for threads in ["1", "4", "8"] {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.0)
                .args(args)
                .args(["--threads", threads])
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{args:?} {threads}T: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            let rows = String::from_utf8(out.stdout).unwrap();
            if let Some(expected) = &reference {
                assert_eq!(&rows, expected, "{args:?} {threads}T");
            } else {
                reference = Some(rows);
            }
        }
        reference.unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn alter_replaces_the_positional_controlled_source_gain() {
    let c = Case::new();
    for (card, edit, initial) in [
        ("E1 o 0 a 0 2", "e1 gain = 4", 2.),
        ("G1 0 o a 0 1m", "g1 gain = 2m", 1.),
        ("G1 0 o a 0 1m", "@g1[gain] = 2m", 1.),
        ("F1 0 o Vin 1", "f1 gain = 2", -1.),
        ("H1 o 0 Vin 1k", "h1 gain = 2k", -1.),
        ("G1 (0 o) (a 0) {1m * 1} m=3 td=0", "@g1[gain] = 2m", 3.),
        ("F1 0 o Vin m=2 {1 + 0}", "@f1[gain] = 2", -2.),
        ("H1 o 0 Vin {500 + 500}", "@h1[gain] = 2k", -1.),
    ] {
        c.deck(&format!("alter the gain\nVin a 0 1\nRin a 0 1k\n{card}\nRL o 0 1k\n.control\nop\nprint v(o)\nalter {edit}\nop\nprint v(o)\n.endc\n.end\n"));
        let rows = c.run(&["case.sp"]);
        let values: Vec<_> = rows
            .lines()
            .filter_map(|line| line.strip_prefix("v(o) = "))
            .map(|v| v.parse::<f64>().unwrap())
            .collect();
        assert_eq!(values, [initial, initial * 2.], "{card}");
    }
}
