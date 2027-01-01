//! Sidecars for user-supplied `sv-cmd` wrappers. A wrapper can ignore the
//! generated cosim.sv, compile zams_dpi.sv before an SV top of its own and
//! link zams_dpi.cpp. That top owns settling and scheduling. One process
//! serves one host session on stdio.
use super::{fs, vpi::DriveWord, width, Map, Path, SvTick, Tick};

pub(super) fn write(dir: &Path, map: &Map, stop: SvTick, quantum: Tick) -> std::io::Result<()> {
    let mut sv = include_str!("dpi.sv.in")
        .replace("@QUANTUM@", &quantum.fs().to_string())
        .replace("@STOP@", &stop.0.to_string());
    // The wrapped simulator may lack SV user-defined nettypes. Supply the same
    // packed resolver used by Icarus for io_real and d2a_real G/J bindings.
    if map.drive_words().any(|word| word == DriveWord::Conductance) {
        sv.push_str(include_str!("portable_norton.sv"));
    }
    // The bridge's 1fs timescale must not override a compilation-unit
    // timeprecision in the first user file.
    sv.push_str("\n`resetall\n");
    let cpp = include_str!("dpi.cpp.in")
        .replace("@OFFER@", &map.peer_offer(quantum))
        .replace("@DIGEST@", &super::layout_digest(&map.peer_offer(quantum)))
        .replace("@QUANTUM@", &quantum.fs().to_string())
        .replace("@STOP@", &stop.0.to_string())
        .replace("@DRIVES@", &width(&map.d2a).to_string())
        .replace("@SENSES@", &map.input_width().to_string())
        .replace("@SPLIT@", &(!map.io.is_empty()).to_string())
        .replace("@REAL_IN@", &map.a2d_real.len().to_string())
        .replace("@REAL_OUT@", &map.drive_words().count().to_string())
        .replace("@ADC@", &map.capture.is_some().to_string());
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
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","nodes":["p","q"]}],"a2d":[{"port":"sense","node":"n"}]}}}"#,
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
            r#"{"schema_version":3,"structure":{"ports":{
                "io":[{"out":"o","oe":"e","in":"i","node":"p"}],
                "a2d_real":[{"port":"sense","node":"n"}],
                "d2a_real":[{"port":"drive","node":"a","r_ohm":10}]},"captures":{"adc":{"code":"code","strobe":"ready"}}},"report":{"adc_spectrum":{"samples":64,"bin":15}}}"#,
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
        // Xezim compiles the package and links its C++ functions directly.
        // Use it as an sv-cmd wrapper would, without the generated harness.
        let Some(simulator) = crate::cosim::event_tests::xezim::binary() else {
            return Ok(());
        };
        let dir = fixture()?;
        let mut peer = Command::new(simulator)
            .current_dir(&dir.0)
            .env("XEZIM_CACHE_DIR", dir.0.join("cache"))
            .args(["-s", "dpi_top", "zams_dpi.sv"])
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/cosim/dpi_top.sv"
            ))
            .arg("zams_dpi.cpp")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()?;
        let mut journal = Wire::default();
        journal.enable_renewals();
        let mut input = peer.stdin.take().unwrap();
        let offer =
            "ZAMS_COSIM_RUNNER_V4 07 100 0 sense:I:L:1:0000000000000000 d:O:L:2:0000000000000000";
        writeln!(input, "{}", super::super::layout_digest(offer))?;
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
        assert_eq!(lines.next().unwrap().trim(), offer);
        assert!(lines
            .next()
            .unwrap()
            .contains(&super::super::layout_digest(offer)));
        assert_eq!(lines.next(), Some("ZAMS_COSIM_RENEW_V4\n"));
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
