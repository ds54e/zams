//! Translate analysis identifiers used by the numerical fixtures to public CLI arguments.
pub fn args(name: &str) -> Vec<&str> {
    match name {
        "pvt" => vec!["study"],
        "gm-id" => vec!["dc", "--gm-id"],
        "tf" => vec!["dc", "--tf"],
        "xf" => vec!["ac", "--xf"],
        "pz" => vec!["ac", "--pz"],
        "soa" => vec!["sim", "--soa"],
        "pac" => vec!["pss", "--pac"],
        "pnoise" => vec!["pss", "--pnoise"],
        "acmatch" | "tranmatch" | "dcmatch" | "hbmatch" | "stbmatch" => {
            vec!["mismatch", name.trim_end_matches("match")]
        }
        "check-bin" | "rc" | "compile" => vec!["pdk", name],
        "zoom" | "four" | "fft" => vec!["wave", name],
        _ => vec![name],
    }
}
