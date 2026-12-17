//! Event-mode sidecars for an SV top compiled by a Verilator cmd wrapper.
//! Compile zams_dpi.sv before the top and link zams_dpi.cpp. The top owns
//! settling and scheduling. One process serves one host session on stdio.
use super::{fs, width, Map, Path, SvTick, Tick};

pub(super) fn write(dir: &Path, map: &Map, stop: SvTick, quantum: Tick) -> std::io::Result<()> {
    let sv = include_str!("dpi.sv.in")
        .replace("@QUANTUM@", &quantum.fs().to_string())
        .replace("@STOP@", &stop.0.to_string());
    let cpp = include_str!("dpi.cpp.in")
        .replace("@QUANTUM@", &quantum.fs().to_string())
        .replace("@STOP@", &stop.0.to_string())
        .replace("@DRIVES@", &width(&map.d2a).to_string())
        .replace("@SENSES@", &width(&map.a2d).to_string())
        .replace("@SPLIT@", &(!map.io.is_empty()).to_string())
        .replace("@REAL_IN@", &map.a2d_real.len().to_string())
        .replace("@REAL_OUT@", &map.packed_drives().count().to_string())
        .replace("@ADC@", &map.adc.is_some().to_string());
    fs::write(dir.join("zams_dpi.sv"), sv)?;
    fs::write(dir.join("zams_dpi.cpp"), cpp)
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use crate::{cosim::transcript::Wire, Result, Scratch};
    use std::io::Write;
    use std::process::{Command, Stdio};

    fn fixture() -> Result<Scratch> {
        let dir = Scratch::new()?;
        let map = Map::parse(
            r#"{"d2a":[{"port":"d","nodes":["p","q"]}],"a2d":[{"port":"sense","node":"n"}]}"#,
        )?;
        write(&dir.0, &map, SvTick(4), Tick::Fs100)?;
        Ok(dir)
    }

    #[cfg(unix)]
    #[test]
    fn dpi_rejects_bad_frames_and_invalid_transitions() -> Result<()> {
        let dir = fixture()?;
        let mixed = dir.0.join("mixed");
        fs::create_dir(&mixed)?;
        let map = Map::parse(
            r#"{
                "io":[{"out":"o","oe":"e","in":"i","node":"p"}],
                "a2d_real":[{"port":"sense","node":"n"}],
                "d2a_real":[{"port":"drive","node":"a","r_ohm":10}],
                "adc_spectrum":{"code":"code","strobe":"ready","samples":64,"bin":15}
            }"#,
        )?;
        write(&mixed, &map, SvTick(4), Tick::Fs10)?;
        let status = Command::new("python3")
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/cosim/dpi_contract.py"
            ))
            .current_dir(&dir.0)
            .status()?;
        assert!(status.success());
        Ok(())
    }

    #[test]
    fn verilator_sv_top_replays_event_transcript() -> Result<()> {
        if let Err(e) = Command::new("verilator").arg("--version").output() {
            if e.kind() == std::io::ErrorKind::NotFound {
                return Ok(());
            }
            return Err(e.into());
        }
        let dir = fixture()?;
        let build = Command::new("verilator")
            .current_dir(&dir.0)
            .args(["--binary", "--top-module", "dpi_top", "zams_dpi.sv"])
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/cosim/dpi_top.sv"
            ))
            .arg("zams_dpi.cpp")
            .output()?;
        assert!(
            build.status.success(),
            "{}",
            String::from_utf8_lossy(&build.stderr)
        );
        let mut peer = Command::new(dir.0.join("obj_dir/Vdpi_top"))
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()?;
        let mut journal = Wire::default();
        journal.enable_renewals(false);
        let mut input = peer.stdin.take().unwrap();
        for (frame, reply) in [
            ("0", "1"),
            ("0 xz", "-2"),
            ("2 RENEW", "4"),
            ("2", "0"),
            ("2 01", "4"),
            ("4", "x"),
            ("4 10", "4"),
        ] {
            journal.record(frame, 1, reply)?;
            writeln!(input, "{reply}")?;
        }
        drop(input);
        let output = peer.wait_with_output()?;
        assert!(output.status.success());
        let stdout = std::str::from_utf8(&output.stdout)?;
        let mut lines = stdout
            .split_inclusive('\n')
            .filter(|s| s.starts_with("ZAMS_COSIM"));
        assert_eq!(lines.next(), Some("ZAMS_COSIM_RENEW_V1\n"));
        let mut replay = Wire::from_bytes(journal.bytes().to_vec());
        let mut driving = false;
        for line in lines {
            let frame = line
                .strip_prefix("ZAMS_COSIM ")
                .unwrap()
                .strip_suffix('\n')
                .unwrap();
            replay.verify(frame, 1, driving)?;
            if !frame.ends_with(" RENEW") {
                driving = !driving;
            }
        }
        assert!(replay.done() && !driving);
        Ok(())
    }
}
