//! Replay the v0.2.0 quick-start inputs and frozen output bytes with the realized step cap at both budgets.
use std::{fs, path::PathBuf, process::Command};

#[test]
fn analysis_envelopes_preserve_legacy_payloads() {
    for (command, legacy) in [
        (
            "dc --netlist analysis/rc.sp --probe v(out) --format json",
            "{\"columns\":[\"v(out)\"],\"rows\":[[2]\n]}\n",
        ),
        (
            "noise --netlist analysis/rc.sp --probe v(out) --source Vin --start 50 --stop 150 --points 3 --scale lin --format json",
            r#"{"columns":["frequency_hz","output_psd","input_psd"],"rows":[[50,0.000000000000000015087040664574975,0.000000000000000016576071894000006]
,[100,0.000000000000000011884327467077707,0.000000000000000016576071894]
,[150,0.000000000000000008778469756805893,0.000000000000000016576071894]
]}
"#,
        ),
        (
            "sim --netlist schema_v1/sweep.sp --probe v(out) --json-out -",
            r#"{"runs":[{"tstop":2e-12,"t_last":2e-12,"tral_enabled":true,"latent_hits":0,"active_evals":0,"step":0,"parameters":{"load":1e2},"measurements":{"vmax":5e-1}},{"tstop":2e-12,"t_last":2e-12,"tral_enabled":true,"latent_hits":0,"active_evals":0,"step":1,"parameters":{"load":3e2},"measurements":{"vmax":7.5e-1}}]}
"#,
        ),
    ] {
        let expected = legacy.replacen('{', "{\"schema_version\":1,", 1);
        for threads in ["1", "20"] {
            let run = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests"))
                .args(command.split_whitespace())
                .args(["--threads", threads])
                .output().unwrap();
            assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
            assert_eq!(String::from_utf8(run.stdout).unwrap(), expected, "{command}");
        }
    }
}

struct Sar(PathBuf);
impl Drop for Sar {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn legacy_and_v1_maps_replay_the_same_icarus_sar() {
    let path = std::env::temp_dir().join(format!("zams-v020-{}", std::process::id()));
    fs::create_dir(&path).unwrap();
    let dir = Sar(path);
    fs::write(dir.0.join("sar.cir"), include_str!("../cosim/sar.cir")).unwrap();
    fs::write(dir.0.join("sar.sv"), include_str!("../cosim/sar.sv")).unwrap();
    let original = include_str!("../cosim/map.json");
    let run = |field: &str, threads: &str| {
        fs::write(
            dir.0.join("map.json"),
            original.replacen('{', &format!("{{{field}"), 1),
        )
        .unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir.0)
            .args([
                "cosim",
                "--netlist",
                "sar.cir",
                "--sv",
                "sar.sv",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "--sv-backend",
                "icarus",
                "--sv-bin",
                "iverilog",
                "--threads",
                threads,
            ])
            .output()
            .unwrap()
    };
    let wave = dir.0.join("cosim.xwf2");
    let log = dir.0.join("cosim.events");
    for value in [
        "0",
        "2",
        "-1",
        "1.0",
        "1e0",
        "1.00000000000000001",
        "null",
        "true",
        "\"1\"",
        "[]",
        "{}",
        "1,\"schema_version\":1",
    ] {
        let out = run(&format!(r#""schema_version":{value},"#), "1");
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        assert!(out.stdout.is_empty() && !wave.exists() && !log.exists());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("schema_version"),
            "{out:?}"
        );
    }
    let mut baseline = None;
    for field in ["", r#""schema_version":1,"#] {
        for threads in ["1", "20"] {
            let out = run(field, threads);
            assert!(out.status.success(), "{out:?}");
            let stdout = String::from_utf8(out.stdout).unwrap();
            assert!(stdout.contains("SAR code 101"));
            assert!(stdout.contains("committed_trajectory_hash=c67bd01637ab2051"));
            assert!(stdout.contains("event_log_hash=f207b4db324a7827"));
            let bytes = (fs::read(&wave).unwrap(), fs::read(&log).unwrap());
            assert_eq!(
                zams_solve::fnv1a(zams_solve::FNV_OFFSET, &bytes.0),
                0x5e4c5a02ca587b64
            );
            assert_eq!(baseline.get_or_insert_with(|| bytes.clone()), &bytes);
            fs::remove_file(&wave).unwrap();
            fs::remove_file(&log).unwrap();
        }
    }
}
