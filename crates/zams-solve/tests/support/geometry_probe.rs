use crate::native;
#[path = "temp_library.rs"]
mod temp_library;
use temp_library::TempLibrary;

pub fn geometry_probe(flag: Option<&str>) -> TempLibrary {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let lib = TempLibrary::new("geometry_probe");
    native::compile(
        &root.join("tests/support/geometry_probe.c"),
        &lib,
        flag.as_slice(),
    );
    lib
}
