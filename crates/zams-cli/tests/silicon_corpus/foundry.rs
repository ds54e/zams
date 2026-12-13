//! The same 30 topologies instantiated with each kit's original X devices.
use super::*;
include!("inventory.rs");

#[test]
fn offline_inventory() {
    for kit in &KITS {
        let cases = inventory(kit);
        for (mode, count) in [
            ("dc", 8),
            ("line", 2),
            ("ac", 6),
            ("noise", 4),
            ("tran", 9),
            ("ring", 1),
        ] {
            assert_eq!(cases.iter().filter(|c| c.mode == mode).count(), count);
        }
    }
}

impl Case {
    fn run(&self, b: &Bench, lib: &Path, oracle: bool, kit: &Kit) -> bool {
        let (cmd, header) = self.command();
        fs::write(
            b.0.join("dut.sp"),
            format!("{}.{}\n.end\n", self.body, self.analysis),
        )
        .unwrap();
        let probe = if cmd == "noise" { "" } else { "v(out)" };
        let run = |threads| b.cli_with(cmd, lib, probe, &["--threads", threads]);
        let one = run("1");
        let many = run("20");
        assert_eq!(one.status, many.status);
        // The CLI uses round-trippable binary64 decimals. Byte equality also checks
        // signed zero, the grid, column order and completeness of both runs.
        assert!(
            one.stdout == many.stdout && one.stderr == many.stderr,
            "1/20 thread mismatch"
        );
        if !one.status.success() {
            let error = String::from_utf8_lossy(&one.stderr);
            assert!(
                one.status.code() == Some(1)
                    && (error.contains("DC portfolio exhausted without a clean operating point")
                        || error.contains("Newton iteration limit")),
                "{error}"
            );
            eprintln!("nonconvergence: {error}");
            return false;
        }
        let rows = cli_rows(one, header);
        self.validate(&rows, kit).unwrap();
        if oracle && matches!(cmd, "dc" | "sim") {
            self.compare_voltage(b, lib, &rows);
        }
        true
    }

    fn compare_voltage(&self, b: &Bench, lib: &Path, rows: &[Vec<f64>]) {
        let transient = matches!(self.mode, "tran" | "ring");
        let linearize = if transient { "linearize v(out)\n" } else { "" };
        // ngspice loads PSP103 through OSDI and resolves SKY130 using native BSIM4.
        let preload = (lib == library("psp103")).then_some("psp103");
        b.reference(
            &self.body,
            preload,
            &format!("{}\n{linearize}wrdata wave.dat v(out)", self.analysis),
        );
        let reference = b.data("wave.dat", 2);
        let reference = if transient {
            assert_eq!(reference[0][0], 0.);
            &reference[1..]
        } else {
            &reference[..]
        };
        check_grid(reference, &self.grid).unwrap();
        let mut worst = 0.0_f64;
        for (actual, expected) in rows.iter().zip(reference) {
            let error = (actual[1] - expected[1]).abs();
            assert!(
                error <= VOLTAGE_LIMIT,
                "at {}: {} V vs {} V",
                actual[0],
                actual[1],
                expected[1]
            );
            worst = worst.max(error);
        }
        eprintln!("max error {worst:e} V");
    }
}

#[test]
fn sixty_open_pdk_circuits() {
    let Some(b) = Bench::models() else { return };
    let oracle = b.has_ngspice47();
    if !oracle {
        eprintln!("ngspice-47 unavailable, no voltage comparison");
    }
    b.sky130_index();
    let mut converged = 0;
    for (kit, lib) in KITS.iter().zip([library("psp103"), b.bsim4()]) {
        for case in inventory(kit) {
            eprintln!("{} {} {}", kit.name, case.mode, case.name);
            if case.run(&b, &lib, oracle, kit) {
                converged += 1;
            }
        }
    }
    eprintln!("{converged}/60 converged with 0 ULP at 1 and 20 threads");
    assert!(converged >= 57, "only {converged}/60 converged");
}
