//! Verilator DPI peer and sidecars for user-supplied command wrappers.
//! Compile zams_dpi.sv before the top and link zams_dpi.cpp. The top owns
//! settling and scheduling. One process serves one host session on stdio.
use super::{fs, vpi::DriveWord, width, Map, Path, SvTick, Tick};

use std::{ffi::OsString, path::PathBuf};

// Keep both preprocessing passes consistent with elaboration, including
// the warning policy for a command-line macro redefined by the source.
pub(super) const SV_FLAGS: &[&str] = &["--timing", "--assert", "--relative-includes", "-Wno-fatal"];

// Verilator puts user CFLAGS after its makefile optimization defaults.
const BUILD: &[&str] = &[
    "--verilate-jobs",
    "1",
    "--build-jobs",
    "6",
    "-CFLAGS",
    "-O1",
];

// Verilator stores the aval plane in the ordinary packed pins. A DUT can
// drive zams_dpi::drive_bval and consume zams_dpi::sense_bval in the same
// bit order (first mapped pin at bit 0). Opt in per input bit by driving
// sense_four_state. Keep rejecting X/Z on unadapted two-state inputs.
const PLANES: &str = r#"
    bit [@D@:0] drive_bval;
    bit [@A@:0] sense_bval, sense_four_state;
    bit before_open = 1;

    function automatic string decode_planes(input string payload, output bit [@A@:0] mask);
        int pos;
        for (int i = 0; i < $bits(sense_bval); i++) begin
            pos = $bits(sense_bval) - 1 - i;
            mask[i] = payload[pos] == "x" || payload[pos] == "z";
            if (mask[i] && sense_four_state[i])
                payload[pos] = payload[pos] == "x" ? "1" : "0";
        end
        return payload;
    endfunction

    function automatic string pack_planes(input string payload,
                                           input bit [@D@:0] mask,
                                           input int start);
        string result;
        int pos;
        result = payload;
        if (|mask) begin
            for (int i = 0; i < $bits(mask); i++) begin
                pos = start + $bits(mask) - 1 - i;
                if (mask[i]) result[pos] = result[pos] == "1" ? "x" : "z";
            end
        end
        return result;
    endfunction
"#;

// The harness formats all fields in one string. Overlay just the logic
// fields, sampling the mask at the same delta as each aval capture. Mask-only
// changes must also preempt event deadlines.
fn plane_harness(mut sv: String) -> crate::Result<String> {
    let split = sv.contains("before_reply = drives;");
    // Only edit the generated harness. Fail on template drift so a missing
    // capture cannot silently turn an X or Z into a known bit.
    let mut edit = |old: &str, new: &str| -> crate::Result<()> {
        let start = sv
            .find(old)
            .ok_or_else(|| format!("missing DPI harness fragment {old:?}"))?;
        sv.replace_range(start..start + old.len(), new);
        Ok(())
    };
    edit(
        "frame = zams_open(zams_tick($time));",
        "frame = zams_open(zams_tick($time));\n            frame = decode_planes(frame, reply_bval);",
    )?;
    edit(
        "senses = reply;",
        "{before_open, sense_bval, senses} = {1'b0, reply_bval, reply};",
    )?;
    edit(
        "assign changed = ",
        "assign changed = drive_bval != previous_bval || ",
    )?;
    edit(
        "            previous = ",
        "            previous_bval = drive_bval; previous = ",
    )?;
    edit("grant = zams_drive(", "grant = drive_planes(")?;
    let mut drive = String::from("payload = pack_planes(payload, drive_bval, 0);");
    if split {
        edit(
            "before_reply = drives;",
            "{before_bval, before_reply} = {drive_bval, drives};",
        )?;
        edit(
            "after_reply <= drives;",
            "{after_bval, after_reply} <= {drive_bval, drives};",
        )?;
        drive.push_str(
            r#"
            payload = pack_planes(payload, before_bval, $bits(drives) + 1);
            payload = pack_planes(payload, after_bval, 2 * ($bits(drives) + 1));"#,
        );
    }
    edit(
        "    string frame;",
        &format!(
            r#"
    bit [$bits(reply)-1:0] reply_bval;
    bit [$bits(drives)-1:0] previous_bval, before_bval, after_bval;
    function automatic longint drive_planes(input longint unsigned tick, input string payload);
        {drive}
        return zams_drive(tick, payload);
    endfunction
    string frame;"#
        ),
    )?;
    Ok(sv)
}

pub(super) fn build(
    compiler: &Path,
    dir: &Path,
    top: &str,
    sources: &[&Path],
    includes: &[OsString],
    lower_timing: bool,
) -> crate::Result<PathBuf> {
    fs::write(dir.join("main.cpp"), include_str!("dpi_main.cpp.in"))?;
    let wrapper = dir.join("cosim.sv");
    fs::write(&wrapper, plane_harness(fs::read_to_string(&wrapper)?)?)?;
    let package = dir.join("zams_dpi.sv");
    let mut files = vec![package.as_path()];
    files.extend_from_slice(sources);
    let timed = dir.join("timed.sv");
    if lower_timing {
        // Restore file-local defaults between sources in the combined timed.sv.
        // Includes still inherit their enclosing file's settings.
        let reset = dir.join("nettype.sv");
        fs::write(&reset, "`default_nettype wire\n/*verilator timing_on*/\n")?;
        // Include lowered pads and expanded headers in the timing pass.
        // Keep Verilator's line directives for diagnostics.
        let expanded = crate::env_compat::child_command(compiler)
            .arg("-E")
            .args(SV_FLAGS)
            .args(includes)
            .arg(&package)
            .args(sources.iter().flat_map(|&file| [reset.as_path(), file]))
            .output()
            .map_err(|e| crate::digital::start_error(compiler, e))?;
        if !expanded.status.success() {
            return Err(format!(
                "Verilator DPI preprocessing failed: {}",
                String::from_utf8_lossy(&expanded.stderr)
            )
            .into());
        }
        let src = String::from_utf8(expanded.stdout)?;
        if let Some(text) = super::ports::timing::lower(&src, top)? {
            fs::write(&timed, text)?;
            files = vec![&timed];
        }
    }
    // Inlining a delayed DUT into the 1 fs harness can rescale its delays
    // to the harness time unit (Verilator 5.020).
    let build = crate::env_compat::child_command(compiler)
        .args(["--cc", "--exe", "--build"])
        .args(SV_FLAGS)
        .args([
            "-fno-inline",
            "--top-module",
            top,
            // Using the first delay for every edge can turn a violation into a pass.
            "-Werror-RISEFALLDLY",
            "-Werror-USERERROR",
            "-Werror-USERFATAL",
            "--Mdir",
        ])
        .arg(dir.join("obj_dir"))
        .args(BUILD)
        .args(includes)
        .args(files)
        .arg(dir.join("main.cpp"))
        .output()
        .map_err(|e| crate::digital::start_error(compiler, e))?;
    if !build.status.success() {
        let diagnostics = String::from_utf8_lossy(&build.stderr);
        let message = format!("Verilator DPI compilation failed: {diagnostics}");
        if diagnostics.lines().any(|line| {
            line.starts_with("%Error-USERERROR:") || line.starts_with("%Error-USERFATAL:")
        }) {
            return Err(crate::outcome::execution(message));
        }
        return Err(message.into());
    }
    Ok(dir.join("obj_dir").join(format!("V{top}")))
}

pub(super) fn write(
    dir: &Path,
    map: &Map,
    stop: SvTick,
    quantum: Tick,
    period: u64,
) -> std::io::Result<()> {
    let planes = PLANES
        .replace("@D@", &width(&map.d2a).saturating_sub(1).to_string())
        .replace("@A@", &map.input_width().saturating_sub(1).to_string());
    let mut sv = include_str!("dpi.sv.in")
        .replace("endpackage", &format!("{planes}endpackage"))
        .replace("@QUANTUM@", &quantum.fs().to_string())
        .replace("@STOP@", &stop.0.to_string());
    // Verilator has no SV user-defined nettypes. Supply the same packed
    // resolver used by Icarus for io_real and d2a_real G/J bindings.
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
        .replace("@PERIOD@", &period.to_string())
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
#[path = "../../tests/cosim/verilator.rs"]
mod verilator;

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
        write(&dir.0, &map, SvTick(4), Tick::Fs100, 0)?;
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
        write(&mixed, &map, SvTick(4), Tick::Fs10, 0)?;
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
        if !verilator::available() {
            return Ok(());
        }
        let dir = fixture()?;
        let mut compiler = Command::new("verilator");
        verilator::configure(&mut compiler);
        let build = compiler
            .current_dir(&dir.0)
            .args(BUILD)
            .args([
                "--binary",
                "-Wno-fatal",
                "--top-module",
                "dpi_top",
                "zams_dpi.sv",
            ])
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
