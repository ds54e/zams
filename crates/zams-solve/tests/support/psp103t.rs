//! Locate the self-heating descriptor or build it from the installed PDK.
use std::{path::PathBuf, process::Command};

pub fn library() -> Result<PathBuf, Box<dyn std::error::Error>> {
    if let Some(path) = std::env::var_os("G1_PSP103T_OSDI") {
        return Ok(zams_api::clean_canonicalize(std::path::Path::new(&path))?);
    }
    let root = super::osdi_dir::osdi_dir();
    let bundled = root.join("osdi/psp103t.osdi");
    if bundled.try_exists()? {
        return Ok(zams_api::clean_canonicalize(&bundled)?);
    }
    let output = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("psp103t-{}.osdi", std::process::id()));
    let bundled_compiler = root
        .join("bin/openvaf-r")
        .with_extension(std::env::consts::EXE_EXTENSION);
    let compiler = if bundled_compiler.try_exists()? {
        bundled_compiler
    } else {
        "openvaf-r".into()
    };
    let status = Command::new(compiler)
        .arg(root.join("ihp_sg13g2/psp103/psp103t.va"))
        .arg("-o")
        .arg(&output)
        .status()?;
    if !status.success() {
        return Err(format!("compiling psp103t.va failed with {status}").into());
    }
    Ok(output)
}
