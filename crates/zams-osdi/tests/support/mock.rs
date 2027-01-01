#[path = "native.rs"]
mod native;
pub use native::build_dir;
#[allow(unused_imports)]
pub use native::{EXE_SUFFIX, temp_dir};
use std::path::Path;

pub fn compile(dir: &Path, source: &str, out: &str, flags: &[&str], shared: bool) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/osdi_mock")
        .join(source);
    let suffix = if shared {
        ".osdi"
    } else {
        std::env::consts::EXE_SUFFIX
    };
    native::compile(&source, &dir.join(format!("{out}{suffix}")), flags);
}

pub fn fingerprint(out: super::InstanceEvalOutput<'_>) -> Vec<u64> {
    [
        out.f,
        out.q,
        out.jr,
        out.jq,
        out.lim_rhs_resist,
        out.lim_rhs_react,
    ]
    .into_iter()
    .flatten()
    .map(|v| v.to_bits())
    .chain([
        out.limited as u64,
        out.bound_step.map_or(u64::MAX, f64::to_bits),
    ])
    .collect()
}
