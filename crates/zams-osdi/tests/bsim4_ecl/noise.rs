// SPDX-License-Identifier: Apache-2.0 OR MIT
use zams_osdi::{OsdiArena, Result};

pub(super) fn record(device: &mut OsdiArena, bias: &[f64], values: &mut Vec<f64>) -> Result<()> {
    let grid = [1., 1e3, 1e6];
    let tape = device.noise_tape(bias, &grid)?;
    let flicker = tape.model_flicker.unwrap();
    let reference = tape.densities(0).unwrap()[flicker];
    assert!(reference > 0.);
    for (i, hz) in grid.into_iter().enumerate() {
        let row = tape.densities(i).unwrap();
        assert!(row.iter().all(|&p| p >= 0.));
        assert!((row[flicker] * hz.powf(0.85) / reference - 1.).abs() < 1e-12);
        values.extend_from_slice(row);
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn bsim4_ecl_valgrind_memcheck() {
    use super::{berkeley, osdi_dir};
    use std::{env, io::ErrorKind, process::Command};

    let required = env::var("ZAMS_REQUIRE_VALGRIND").as_deref() == Ok("1");
    let Some(lib) = berkeley::library() else {
        assert!(!required, "Memcheck requires the offline OSDI bundle");
        return;
    };
    // A standalone host tests fd 1 and the raw load_noise callback, including
    // frequencies rejected by the safe Rust API before reaching native code.
    let host = lib.with_file_name("check_bsim4");
    let build = Command::new(env::var_os("CC").unwrap_or_else(|| "cc".into()))
        .args(["-std=c99", "-Wall", "-Wextra", "-Werror", "-I"])
        .arg(osdi_dir::osdi_dir())
        .arg("tests/bsim4_ecl/check.c")
        .arg(lib)
        .args(["-lm", "-o"])
        .arg(&host)
        .output()
        .unwrap();
    assert!(build.status.success(), "{build:?}");
    let output = Command::new("valgrind")
        .args([
            "--tool=memcheck",
            "--leak-check=full",
            "--errors-for-leak-kinds=definite",
            "--error-exitcode=97",
        ])
        .arg(&host)
        .output();
    let run = match output {
        Ok(run) => {
            let report = String::from_utf8_lossy(&run.stderr);
            assert!(report.contains("ERROR SUMMARY: 0 errors"), "{report}");
            assert!(
                report.contains("definitely lost: 0 bytes")
                    || report.contains("All heap blocks were freed"),
                "{report}"
            );
            run
        }
        Err(e) if e.kind() == ErrorKind::NotFound && !required => {
            eprintln!("Valgrind unavailable, running native checks directly");
            Command::new(host).output().unwrap()
        }
        Err(e) => panic!("Cannot run Valgrind: {e}"),
    };
    assert!(run.status.success(), "{run:?}");
    assert!(run.stdout.is_empty(), "BSIM4 wrote to stdout: {run:?}");
}
