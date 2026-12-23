//! Canonical ASCII offer, shared by generated harnesses and standalone runners.
//! No locale-dependent numbers. C is the exact IEEE 754 binary64 bit pattern.
use std::fmt::Write;
pub const VERSION: &str = "ZAMS_COSIM_RUNNER_V3";

pub fn offer(quantum_fs: u64, split: bool, inputs: &[String], outputs: &[String]) -> String {
    let mut line = format!("{VERSION} 07 {quantum_fs} {}", u8::from(split));
    for (dir, ports) in [("I", inputs), ("O", outputs)] {
        for spec in ports {
            let (name, kind) = spec.split_once(':').expect("validated port");
            let (ty, width, cap) = match kind {
                "real" => ("R", "64", "0000000000000000"),
                "norton_net" => ("N", "320", "0000000000000000"),
                k if k.starts_with("ee=") => ("N", "320", &k[3..]),
                width => ("L", width, "0000000000000000"),
            };
            write!(line, " {name}:{dir}:{ty}:{width}:{cap}").unwrap();
        }
    }
    line
}
