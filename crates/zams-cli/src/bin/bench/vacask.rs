//! VACASK 0.3.4 subprocess and real point-major SPICE raw files.
use super::{env, fs, run, stdout, Output, Path, PathBuf, Result, Row, Work};

pub const NAME: &str = "VACASK 0.3.4";
const ARGS: [&str; 6] = ["-n", "1", "-b", "1", "-se", "-sp"];

fn pinned(banner: &str) -> bool {
    banner.lines().any(|line| {
        let line = line.trim().trim_end_matches('.');
        line.eq_ignore_ascii_case("This is vacask 0.3.4") || line.eq_ignore_ascii_case(NAME)
    })
}

pub fn executable(work: &Work) -> Result<Option<PathBuf>> {
    let Some(path) = super::corpus::executable("VACASK", &["vacask", "VACASK"]).or_else(|| {
        Some(zams_cli::env_compat::executable_path(
            PathBuf::from(env::var_os("HOME")?).join(".local/bin/vacask"),
        ))
    }) else {
        return Ok(None);
    };
    // 0.3.4 prints its banner with -h and rejects --version.
    let out = match work.command(&path).arg("-h").output() {
        Ok(out) => out,
        Err(e)
            if e.kind() == std::io::ErrorKind::NotFound
                && !path.exists()
                && env::var_os("VACASK").is_none_or(|value| value.is_empty()) =>
        {
            return Ok(None)
        }
        Err(e) => return Err(format!("starting VACASK at {}: {e}", path.display()).into()),
    };
    if !out.status.success()
        || !(pinned(&String::from_utf8_lossy(&out.stdout))
            || pinned(&String::from_utf8_lossy(&out.stderr)))
    {
        return Err(format!(
            "expected {NAME} at {}, banner probe returned {}: {}\n{}",
            path.display(),
            out.status,
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        )
        .into());
    }
    Ok(Some(path))
}

fn check(out: &Output) -> Result<()> {
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let lower = log.to_ascii_lowercase();
    if !out.status.success()
        || [
            "abort",
            "fatal",
            "error:",
            "analysis failed",
            "simulation failed",
        ]
        .iter()
        .any(|s| lower.contains(s))
    {
        return Err(format!("VACASK failed ({}): {log}", out.status).into());
    }
    Ok(())
}

// Exercise setup and first evaluation outside the timer. A present engine
// must pass the probe, including a clean process exit.
pub fn probe_ecl(work: &Work, exe: &Path, model: &str) -> Result<()> {
    let probe = format!(
        r#"ECL compatibility
load "./{model}"
model nmod bsim4_ecl type=1
model vs vsource
v1 (out 0) vs dc=1
m1 (out out 0 0) nmod l=0.15u w=1u
control
  abort always
  options rawfile="binary" reltol=1e-6 vntol=1e-9 abstol=1e-14 tran_method="trap"
  analysis probe op
endc
"#
    );
    fs::write(work.dir.join("probe.sim"), probe)?;
    let out = work.command(exe).args(ARGS).arg("probe.sim").output()?;
    check(&out).map_err(|e| format!("ECL compatibility probe: {e}").into())
}

pub fn simulate(
    work: &Work,
    exe: &Path,
    model: Option<&str>,
    tran: bool,
    grid: &[f64],
    row: &mut Row,
) -> Result<(Vec<Vec<f64>>, u128)> {
    // Conversion is outside the simulator timer. Only receipt-relative model
    // paths occur in the native deck, so its digest is host independent.
    let sim = stdout(
        work.cli(&["__bench-vacask", "dut.sp"])
            .args(model)
            .output()?,
    )?;
    row.input(&sim);
    fs::write(work.dir.join("dut.sim"), sim)?;
    let path = work.dir.join("trace.raw");
    fs::write(&path, [])?;
    let (out, ns) = run(work.command(exe).args(ARGS).arg("dut.sim"))?;
    check(&out)?;
    let samples = raw(&fs::read(path)?, if tran { "time" } else { "bias" })?;
    if !tran
        && (samples.len() != grid.len()
            || samples
                .iter()
                .zip(grid)
                .any(|([x, _], expected)| (x - expected).abs() > 1e-10 * expected.abs()))
    {
        return Err("incomplete or incorrect VACASK DC sweep".into());
    }
    Ok((resample(&samples, grid)?, ns))
}

pub(super) fn raw(bytes: &[u8], axis: &str) -> Result<Vec<[f64; 2]>> {
    let marker = b"\nBinary:\n";
    let at = bytes
        .windows(marker.len())
        .position(|w| w == marker)
        .ok_or("missing VACASK binary data")?;
    let header = std::str::from_utf8(&bytes[..at])?;
    let (fields, variables) = header
        .split_once("\nVariables:\n")
        .ok_or("missing variable list")?;
    let field = |key: &str| -> Result<&str> {
        let mut values = fields.lines().filter_map(|line| line.strip_prefix(key));
        let value = values.next().ok_or("missing raw header field")?;
        if values.next().is_some() {
            return Err("duplicate raw header field".into());
        }
        Ok(value.trim())
    };
    if field("Flags:")? != "real" {
        return Err("expected real VACASK vectors".into());
    }
    let points: usize = field("No. Points:")?.parse()?;
    let width: usize = field("No. Variables:")?.parse()?;
    let data = &bytes[at + marker.len()..];
    if points == 0
        || width < 2
        || points.checked_mul(width).and_then(|n| n.checked_mul(8)) != Some(data.len())
    {
        return Err("invalid VACASK data length".into());
    }
    let mut names = Vec::new();
    for line in variables.lines() {
        let mut fields = line.split_whitespace();
        let index: usize = fields.next().ok_or("missing index")?.parse()?;
        let name = fields.next().ok_or("missing vector name")?;
        let kind = fields.next().ok_or("missing vector type")?;
        if index != names.len()
            || fields.next().is_some()
            || !matches!(kind, "notype" | "time" | "voltage" | "current")
            || (matches!(name, "out" | "v(out)") && !matches!(kind, "voltage" | "notype"))
            || (name == axis
                && kind != "notype"
                && kind != if axis == "time" { "time" } else { "voltage" })
        {
            return Err("invalid VACASK variable".into());
        }
        names.push(name);
    }
    if names.len() != width {
        return Err("wrong VACASK variable count".into());
    }
    let column = |aliases: &[&str]| -> Result<usize> {
        let mut matches = names
            .iter()
            .enumerate()
            .filter(|(_, name)| aliases.contains(name));
        let (i, _) = matches.next().ok_or("missing VACASK vector")?;
        if matches.next().is_some() {
            return Err("ambiguous VACASK vector".into());
        }
        Ok(i)
    };
    let x = column(&[axis])?;
    let y = column(&["out", "v(out)"])?;
    let mut samples = Vec::with_capacity(points);
    for point in data.chunks_exact(width * 8) {
        let read = |i: usize| f64::from_ne_bytes(point[i * 8..i * 8 + 8].try_into().unwrap());
        if !(0..width).all(|i| read(i).is_finite()) {
            return Err("non-finite VACASK data".into());
        }
        samples.push([read(x), read(y)]);
    }
    Ok(samples)
}

// Both grids increase. Walk the adaptive steps once, allowing only endpoint
// rounding at the same relative tolerance as the corpus grid check.
fn resample(samples: &[[f64; 2]], grid: &[f64]) -> Result<Vec<Vec<f64>>> {
    if samples.len() < 2
        || grid.is_empty()
        || samples.windows(2).any(|w| w[0][0] >= w[1][0])
        || grid.windows(2).any(|w| w[0] >= w[1])
    {
        return Err("invalid VACASK sample grid".into());
    }
    let mut i = 1;
    grid.iter()
        .map(|&x| {
            while i + 1 < samples.len() && samples[i][0] < x {
                i += 1;
            }
            let [a, va] = samples[i - 1];
            let [b, vb] = samples[i];
            let tol = x.abs() * 1e-10;
            if !x.is_finite() || a - x > tol || x - b > tol {
                return Err("VACASK trace does not cover grid".into());
            }
            let v = if x <= a {
                va
            } else if x >= b {
                vb
            } else {
                va + (x - a) / (b - a) * (vb - va)
            };
            if !v.is_finite() {
                return Err("invalid VACASK interpolation".into());
            }
            Ok(vec![x, v])
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "Title: circuit\nFlags: real\nNo. Variables: 3\nNo. Points: 3    \nVariables:\n\t0\tv(out)\tvoltage\n\t1\ti\tcurrent\n\t2\ttime\tnotype\nBinary:\n";

    fn file(header: &str) -> Vec<u8> {
        let mut data = header.as_bytes().to_vec();
        for v in [1_f64, 10., 0., 3., 20., 1., -1., 30., 3.] {
            data.extend(v.to_ne_bytes());
        }
        data
    }

    #[test]
    fn adaptive_trace_selects_vectors_by_name_and_interpolates() -> Result<()> {
        let samples = raw(&file(HEADER), "time")?;
        assert_eq!(samples, [[0., 1.], [1., 3.], [3., -1.]]);
        let grid = [0., 0.5, 1., 1.25, 2., 3.];
        assert_eq!(
            resample(&samples, &grid)?,
            [
                [0., 1.],
                [0.5, 2.],
                [1., 3.],
                [1.25, 2.5],
                [2., 1.],
                [3., -1.]
            ]
        );
        let end = 3. + 1e-15;
        assert_eq!(resample(&samples, &[end])?, [[end, -1.]]);
        Ok(())
    }

    #[test]
    fn exact_length_rejects_even_whitespace_and_header_overflow() {
        let mut data = file(HEADER);
        let len = data.len();
        for n in 0..len {
            assert!(raw(&data[..n], "time").is_err(), "truncated at {n}");
        }
        data.push(b'\n');
        assert!(raw(&data, "time").is_err());
        data.extend(file(HEADER));
        assert!(raw(&data, "time").is_err());
        for key in ["Points", "Variables"] {
            for value in ["0", "1", "2", "4", "-1", "3.0", &usize::MAX.to_string()] {
                let bad = HEADER.replace(&format!("{key}: 3"), &format!("{key}: {value}"));
                assert!(raw(&file(&bad), "time").is_err(), "{key}={value}");
            }
        }
    }

    #[test]
    fn malformed_metadata_and_nonfinite_vectors_fail_closed() {
        for (from, to) in [
            ("Flags: real", ""),
            ("real", "complex"),
            ("real", "real unpadded"),
            ("Flags:", "Flags: real\nFlags:"),
            ("No. Points:", "No. Points: 3\nNo. Points:"),
            ("No. Variables:", "No. Vars:"),
            ("Variables:\n", "Values:\n"),
            ("Binary:", "Values:"),
            ("v(out)", "other"),
            ("voltage", "current"),
            ("time", "bias"),
            ("1\ti\tcurrent", "1\tout\tvoltage"),
            ("1\ti\tcurrent", "1\ttime\ttime"),
            ("1\ti\tcurrent\n", ""),
            ("2\ttime", "0\ttime"),
            ("notype", "notype extra"),
        ] {
            assert!(
                raw(&file(&HEADER.replace(from, to)), "time").is_err(),
                "{from} -> {to}"
            );
        }
        for column in 0..3 {
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut bytes = file(HEADER);
                let i = HEADER.len() + 8 * column;
                bytes[i..i + 8].copy_from_slice(&bad.to_ne_bytes());
                assert!(raw(&bytes, "time").is_err());
            }
        }
    }

    #[test]
    fn no_extrapolation_or_nonmonotone_axes() {
        let samples = [[0., 1.], [1., 2.]];
        for grid in [&[][..], &[-0.1], &[1.01], &[1., 0.], &[0., 0.], &[f64::NAN]] {
            assert!(resample(&samples, grid).is_err());
        }
        for end in [0., -1.] {
            assert!(resample(&[[0., 1.], [end, 0.]], &[0.]).is_err());
        }
        assert!(resample(&samples[..1], &[0.]).is_err());
        assert!(resample(&[[0., f64::MAX], [1., -f64::MAX]], &[0.5]).is_err());
    }

    #[test]
    fn exact_banner_version() {
        assert!(pinned("This is vacask 0.3.4.\nOther text"));
        assert!(pinned("VACASK 0.3.4"));
        for version in ["0.3.40", "0.3.3", "0.3.4-dev"] {
            assert!(!pinned(&format!("This is vacask {version}.")));
        }
        assert!(!pinned("/usr/local/vacask-0.3.4/vacask"));
    }

    #[cfg(unix)]
    #[test]
    fn ecl_probe_rejects_signals_and_fatal_setup() -> Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let dir = env::temp_dir().join(format!("zams-probe-test-{}", std::process::id()));
        fs::create_dir(&dir)?;
        let exe = dir.join("vacask");
        let work = Work {
            dir,
            zams: PathBuf::new(),
            phase_counters: false,
        };
        for failure in [
            "kill -SEGV $$",
            "kill -TERM $$",
            "echo 'Fatal error during setup' >&2; exit 1",
        ] {
            fs::write(&exe, format!("#!/bin/sh\nulimit -c 0\n{failure}\n"))?;
            fs::set_permissions(&exe, fs::Permissions::from_mode(0o700))?;
            let error = probe_ecl(&work, &exe, "bsim4_ecl.osdi").unwrap_err();
            assert!(
                error.to_string().contains("ECL compatibility probe"),
                "{error}"
            );
        }
        Ok(())
    }

    #[test]
    fn successful_exit_does_not_hide_abort_on_either_stream() {
        let mut out = Output {
            status: std::process::ExitStatus::default(),
            stdout: b"Running analysis 'trace'.".to_vec(),
            stderr: vec![],
        };
        assert!(check(&out).is_ok());
        #[cfg(unix)]
        for status in [11, 6, 1 << 8] {
            use std::os::unix::process::ExitStatusExt;
            out.status = std::process::ExitStatus::from_raw(status);
            assert!(check(&out).is_err());
        }
        out.status = std::process::ExitStatus::default();
        out.stderr = b"Analysis ABORTED.".to_vec();
        assert!(check(&out).is_err());
        out.stderr.clear();
        out.stdout = b"Fatal error during setup".to_vec();
        assert!(check(&out).is_err());
    }
}
