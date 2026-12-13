//! Opt-in first-party checks. No foundry inputs, public Report or shared gate.
use super::{csv, fs, report::hash, stdout, Path, Result, Work};

const MANIFEST: &str = include_str!("tier-b/manifest.csv");

fn case(work: &Work, deck: &str, first: &str, last: &str) -> Result<(f64, f64)> {
    fs::write(work.dir.join("predictive.sp"), deck)?;
    let out = work
        .cli(&[
            "sim",
            "--netlist",
            "predictive.sp",
            "--threads",
            "1",
            "--probe",
            "v(out)",
        ])
        .output()?;
    let data = csv(&stdout(out)?, "time_s,v(out)")?;
    if data.len() != 200
        || data
            .iter()
            .enumerate()
            .any(|(i, r)| (r[0] - (i + 1) as f64 * 1e-11).abs() > 1e-20)
    {
        return Err("invalid predictive grid".into());
    }
    let levels = (data[79][1], data[199][1]);
    for (v, expected) in [(levels.0, first), (levels.1, last)] {
        let correct = match expected {
            "low" => v <= 0.1,
            "high" => v >= 0.9,
            _ => false,
        };
        if !correct {
            return Err(format!("{v} V, expected {expected}").into());
        }
    }
    Ok(levels)
}

pub fn benchmark(out: &Path) -> Result<()> {
    let work = Work::new()?;
    let mut cases = Vec::new();
    for line in MANIFEST.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        let [name, first, last] = fields[..] else {
            return Err("malformed predictive manifest".into());
        };
        let deck = match name {
            "inv.sp" => include_str!("tier-b/inv.sp"),
            "sram6t.sp" => include_str!("tier-b/sram6t.sp"),
            _ => return Err("unknown predictive deck".into()),
        };
        let result = match case(&work, deck, first, last) {
            Ok((a, b)) => format!(r#""state":"pass","v_800ps":{a},"v_2000ps":{b}"#),
            Err(e) => {
                eprintln!("Tier-B {name}: {e}");
                r#""state":"fail""#.into()
            }
        };
        cases.push(format!(
            r#"{{"name":"{name}","input_sha256":"{}",{result}}}"#,
            hash(deck)
        ));
    }
    fs::create_dir_all(out)?;
    fs::write(out.join("manifest.csv"), MANIFEST)?;
    let json = format!(
        r#"{{
  "tier":"Tier-B", "scope":"first-party zero-silicon predictive", "gating":false,
  "cases":[
    {}
  ]
}}
"#,
        cases.join(",\n    ")
    );
    fs::write(out.join("predictive.json"), json)?;
    eprintln!(
        "Tier-B first-party zero-silicon predictive results (non-gating) in {}",
        out.display()
    );
    Ok(())
}
