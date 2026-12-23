use super::Result;
use std::io::Write as _;
use std::{fs, process::Command};

// Check exactly the bytes to be published, including the IBIS basename.
// Never interpolate a caller path into Tcl.
pub fn validate(text: &str, ibis: bool, name: &str, strict: bool) -> Result<&'static str> {
    let stage = crate::Scratch::new()?;
    fs::write(stage.0.join(if ibis { name } else { "cell.lib" }), text)?;
    if !ibis {
        fs::write(
            stage.0.join("read.tcl"),
            "read_liberty cell.lib\nputs ZAMSCHAR_LOADED\nexit\n",
        )?;
    }
    let programs = if ibis {
        &["ibischk5"][..]
    } else {
        &["sta", "opensta"][..]
    };
    for &program in programs {
        let mut cmd = Command::new(program);
        cmd.current_dir(&stage.0);
        if ibis {
            cmd.arg(name);
        } else {
            cmd.args(["-no_init", "-exit", "read.tcl"]);
        }
        let output = match cmd.output() {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
            result => result?,
        };
        let log = format!(
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let diagnostic = log.lines().any(|line| {
            let line = line.to_ascii_lowercase();
            let line = line.trim();
            (line.contains("warning") || line.contains("error"))
                && !matches!(line, "errors : 0" | "warnings : 0" | "errors  : 0")
        });
        if !output.status.success()
            || diagnostic
            || !log.contains(if ibis {
                "File Passed"
            } else {
                "ZAMSCHAR_LOADED"
            })
        {
            return Err(format!("{program} rejected output\n{log}").into());
        }
        return Ok(program);
    }
    let missing = if ibis {
        "ibischk5"
    } else {
        "OpenSTA (sta or opensta)"
    };
    if strict {
        return Err(format!("required validator {missing} not found").into());
    }
    let _ = writeln!(
        std::io::stderr(),
        "char: {missing} unavailable, external validation skipped"
    );
    Ok("unavailable")
}
