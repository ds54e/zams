//! Icarus and Xezim can silently drop elaboration system tasks. Let the
//! compiler select generate branches with the actual instance parameters.
use super::{boundary, hierarchy, tokens, Backend, DigitalBackend, Map, Result, Validated};

pub(super) fn check(
    backend: &Backend,
    top: &str,
    validated: &Validated,
    map: &Map,
    include_args: &[std::ffi::OsString],
    words: &[&str],
) -> Result<()> {
    if !words.iter().any(|w| matches!(*w, "$error" | "$fatal"))
        || hierarchy::elaboration_tasks(words).next().is_none()
    {
        return Ok(());
    }
    let mut compiler = match backend {
        Backend::Sv(DigitalBackend::Icarus(bin)) => {
            let mut cmd = crate::env_compat::child_command(bin);
            cmd.args(["-g2012", "-t", "null"]);
            cmd
        }
        Backend::Sv(DigitalBackend::Xezim(bin)) => {
            let mut cmd = crate::env_compat::child_command(bin);
            cmd.arg("--compile");
            cmd
        }
        _ => return Ok(()),
    };
    // Replace each task in a compile-only copy with a unique unresolved
    // instance. Only elaborated instances require a definition. Never run
    // the copy or change the source used for timing and harness compilation.
    let scratch = crate::Scratch::new()?;
    let mut files = validated.dut_sources(&scratch.0, map, false)?;
    if !validated.vhdl.is_empty() {
        compiler.arg("--ena-vhd");
        for (_, path) in &validated.vhdl {
            compiler.arg(path);
        }
        files.retain(|p| super::Language::of(p) == super::Language::Sv);
    }
    let src = super::preprocess(&files, backend, include_args, &scratch.0)?;
    let words = tokens(&src);
    let mut edits = Vec::new();
    let mut checks = Vec::new();
    for i in hierarchy::elaboration_tasks(&words) {
        let tail = &words[i..];
        let end = boundary(tail, &[";"]);
        let call = &tail[..end];
        let marker = format!("__zams_elaboration_error_{i}_");
        if end == tail.len() || src.contains(&marker) {
            return Err(crate::outcome::execution(format!(
                "cannot check elaboration task {}",
                call.join(" ")
            )));
        }
        super::lower::replace(&mut edits, call, format!("{marker} {marker}instance()"));
        checks.push((marker, call));
    }
    if checks.is_empty() {
        return Ok(());
    }
    let file = scratch.0.join("elaborate.sv");
    std::fs::write(&file, super::apply_edits(&src, edits)?)?;
    let is_icarus = matches!(backend, Backend::Sv(DigitalBackend::Icarus(_)));
    zams_cli::env_compat::set_child_temp_dir(
        &mut compiler,
        crate::compile::tool_path(&scratch.0).as_ref(),
    );
    compiler.args(["-s", top]).args(include_args);
    if !is_icarus {
        compiler
            .args(crate::digital::XEZIM_HARNESS_DEFINES)
            .arg("-o")
            .arg(crate::digital::sv_path(
                &scratch.0.join("check.xezbc"),
                false,
            ))
            .env("XEZIM_COV_DB", scratch.0.join("compile-coverage.json"))
            .env("XEZIM_CACHE_DIR", scratch.0.join("cache"));
    }
    let output = compiler
        .arg(crate::digital::sv_path(&file, is_icarus))
        .output()
        .map_err(|e| crate::digital::start_error(compiler.get_program().as_ref(), e))?;
    if !output.status.success() {
        let diagnostics = String::from_utf8_lossy(&output.stderr);
        for (marker, call) in checks {
            if diagnostics.contains(&marker) {
                return Err(crate::outcome::execution(format!(
                    "SV elaboration failed: {}",
                    call.join(" ")
                )));
            }
        }
        return Err(crate::outcome::execution(format!(
            "checking SV elaboration tasks: {diagnostics}"
        )));
    }
    Ok(())
}
