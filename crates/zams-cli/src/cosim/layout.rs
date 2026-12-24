//! Canonical ASCII offer, shared by generated harnesses and standalone runners.
//! No locale-dependent numbers. C is the exact IEEE 754 binary64 bit pattern.
use std::fmt::Write;
pub const VERSION: &str = "ZAMS_COSIM_RUNNER_V4";

pub fn offer(quantum_fs: u64, split: bool, inputs: &[String], outputs: &[String]) -> String {
    offer_with_islands(quantum_fs, split, inputs, outputs, false)
}

pub const OBSERVE: u8 = 0x20;
pub const SNAPSHOT: u8 = 0x40;
pub const MULTI_ISLAND: u8 = 0x10;

pub fn offer_with_islands(
    quantum_fs: u64,
    split: bool,
    inputs: &[String],
    outputs: &[String],
    multi_island: bool,
) -> String {
    let mask = if multi_island { 7 | MULTI_ISLAND } else { 7 };
    let mut line = format!("{VERSION} {mask:02x} {quantum_fs} {}", u8::from(split));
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

pub fn extensions(mut offer: String, paths: &[String], snapshot: bool) -> String {
    let start = VERSION.len() + 1;
    let mut mask = u8::from_str_radix(&offer[start..start + 2], 16).unwrap();
    if snapshot {
        mask |= SNAPSHOT
    }
    if !paths.is_empty() {
        mask |= OBSERVE
    }
    offer.replace_range(start..start + 2, &format!("{mask:02x}"));
    for (idx, path) in paths.iter().enumerate() {
        write!(offer, " #{idx}:").unwrap();
        for b in path.bytes() {
            write!(offer, "{b:02x}").unwrap();
        }
    }
    offer
}
