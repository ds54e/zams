// SPDX-License-Identifier: Apache-2.0 OR MIT
use super::{berkeley, osdi_dir};
use std::{fs, io::ErrorKind, process::Command};
use zams_osdi::{OsdiLibrary, ParamScope, abi::ANALYSIS_DC};

#[test]
fn dc_sweep_matches_native_ngspice47() -> Result<(), Box<dyn std::error::Error>> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let dir = path.parent().unwrap();
    let oracle = osdi_dir::osdi_dir().join("local/bin/ngspice");
    let version = Command::new(&oracle).arg("--version").output()?;
    assert!(String::from_utf8_lossy(&version.stdout).contains("ngspice-47"));
    fs::write(
        dir.join("dc.cir"),
        "Berkeley OSDI parity
.model dut nmos level=54 version=4.8.3 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 0
M1 d g 0 0 dut w=2u l=0.5u
.control
set numdgt=17
dc Vg 0.5 1.5 0.1
wrdata dc.dat i(vd)
quit
.endc
.end
",
    )?;
    let run = Command::new(oracle)
        .current_dir(dir)
        .args(["-n", "-b", "dc.cir"])
        .output()?;
    assert!(run.status.success(), "{run:?}");
    let data = fs::read_to_string(dir.join("dc.dat"))?;
    assert_eq!(data.lines().count(), 11);
    let lib = unsafe { OsdiLibrary::load(path)? };
    let mut card = lib.instance("bsim4_ecl")?;
    for (name, value) in [("vth0", 0.55), ("k1", 0.53), ("k2", -0.0186)] {
        card.set_real_param(ParamScope::Model, name, value)?;
    }
    card.set_real_param(ParamScope::Instance, "w", 2e-6)?;
    card.set_real_param(ParamScope::Instance, "l", 0.5e-6)?;
    let mut a = card.setup(300.15, &[0, 1, 2, 3], 4)?;
    for row in data.lines() {
        let mut columns = row.split_whitespace();
        let gate = columns.next().unwrap().parse()?;
        let expected = -columns.next().unwrap().parse::<f64>()?;
        let id = a.eval(&[0.8, gate, 0., 0.], 0., ANALYSIS_DC)?.f[0];
        assert!(
            (id - expected).abs() < 1e-10 * expected.abs() + 1e-18,
            "Vg={gate}: {id} vs {expected}"
        );
    }
    Ok(())
}

#[test]
fn vacask_inverter_dc_and_tran() -> std::io::Result<()> {
    let Some(path) = berkeley::library() else {
        return Ok(());
    };
    let dir = path.parent().unwrap();
    fs::write(dir.join("inverter.sim"), include_str!("inverter.sim"))?;
    let run = Command::new("vacask")
        .current_dir(dir)
        .args(["-n", "1", "-b", "1", "-se", "-sp", "inverter.sim"])
        .output();
    let run = match run {
        Err(e) if e.kind() == ErrorKind::NotFound => {
            eprintln!("VACASK unavailable, skipping external host check");
            return Ok(());
        }
        other => other?,
    };
    assert!(run.status.success(), "{run:?}");
    for (file, target) in [("dc1.raw", 1.8), ("tran1.raw", 0.)] {
        let raw = fs::read_to_string(dir.join(file))?;
        let (header, data) = raw.split_once("Values:").unwrap();
        let vars = header
            .split_once("Variables:\n")
            .unwrap()
            .1
            .lines()
            .collect::<Vec<_>>();
        let out = vars
            .iter()
            .position(|s| s.split_whitespace().nth(1) == Some("out"))
            .unwrap();
        let values: Vec<f64> = data
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let rows = values.chunks_exact(vars.len() + 1);
        assert!(rows.remainder().is_empty() && values.iter().all(|v| v.is_finite()));
        if file == "tran1.raw" {
            assert!(rows.len() > 2);
            assert!((rows.clone().next().unwrap()[out + 1] - 1.8).abs() < 1e-5);
            assert!((rows.clone().next_back().unwrap()[1] - 3e-9).abs() < 1e-18);
        }
        assert!((rows.last().unwrap()[out + 1] - target).abs() < 1e-5);
    }
    Ok(())
}
