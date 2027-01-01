use super::native;
use std::{
    path::{Path, PathBuf},
    sync::OnceLock,
};

pub fn mock_mos() -> &'static Path {
    static DSO: OnceLock<PathBuf> = OnceLock::new();
    DSO.get_or_init(|| compile_mock("mos4"))
}

pub fn compile_mock(model: &str) -> PathBuf {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = native::build_dir().join(format!("mock_{model}.osdi"));
    let mut flags = Vec::new();
    let interior;
    let source = match model {
        "step376" | "step400" => {
            flags.extend(["-DSTEP_PROBE", "-DACCEPT_PROBE", "-DDIRECT_VALUES"]);
            flags.push(if model == "step376" {
                "-DSTRIDE=376"
            } else {
                "-DSTRIDE=400"
            });
            root.join("../zams-osdi/tests/osdi_mock/mock_compat.c")
        }
        "hv6" => {
            flags.extend(["-DFAMILY=3", "-DHV6"]);
            root.join("../zams-osdi/tests/osdi_mock/mock_family.c")
        }
        "mx_bypass" => {
            flags.push("-DMX_BYPASS_FIXTURE");
            root.join("../zams-osdi/tests/osdi_mock/mock_mos4.c")
        }
        "bsim_cutoff" => {
            flags.push("-DCUTOFF_GMIN=1e-12");
            root.join("../zams-osdi/tests/osdi_mock/mock_bsim.c")
        }
        "tnom" => root.join("tests/support/mock_tnom.c"),
        "quadratic" | "offmos" => root.join(format!("tests/support/mock_{model}.c")),
        "limiter" => root.join("tests/support/mock_limiter.c"),
        "series2" | "series7" | "series9" => {
            interior = format!("-DINTERIOR={}", &model["series".len()..]);
            flags.push(interior.as_str());
            root.join("tests/support/mock_series.c")
        }
        _ => root.join(format!("../zams-osdi/tests/osdi_mock/mock_{model}.c")),
    };
    native::compile(&source, &output, &flags);
    output
}
