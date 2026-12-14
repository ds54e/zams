//! Probability and deterministic counterexample for a clocked comparator + Rust SAR.
mod deck;

use crate::{
    ng_readout, ngspice47, number, osdi_dir, output_path, parse_flags, quoted, Result, Scratch,
};
use deck::Experiment;
use std::{collections::BTreeMap, fs, path::Path};
use zams_solve::{
    prove::{Probability, ProveConfig, ProveReport, QualifiedEstimate},
    sar_zoom::SarZoomConfig,
};

const HELP: &str = "\
Usage: zams prove (--netlist FILE | --demo) --out-witness FILE [OPTIONS]

Run a clocked comparator with the Rust SAR and estimate P(any unresolved or wrong bit).
The two grounded, top-level voltage sources are replaced by matched 1 kOhm SAR drives.
The deck supplies the comparator, reset clock and transient step. Its clock must repeat
for the conversion. Each trial has an independent Gaussian differential offset from
split until the next cycle. The early drive has zero offset. Zams uses fixed-step
backward Euler by default. With --white-noise-seed, Zams uses SpiceTrap for the
probability estimate and keeps backward Euler for the deterministic witness.

  --sources VP,VN       Input source names (default Vvip,Vvin)
  --vdiff P,N           Comparator output nodes (default outp,outn)
  --bits N              SAR bits, 1..16 (default 2)
  --input VOLTS         Sampled input (default 0.90005)
  --vref VOLTS          SAR reference (default 1.2)
  --expected CODE       Expected unsigned conversion code (default ideal SAR code)
  --period SEC          Clock period (default 3e-9)
  --split SEC           Offset onset within each period (default 0.18e-9)
  --strobe SEC          Decision time within each period (default 1.5e-9)
  --rise SEC            Input slew duration (default 10e-12)
  --resolution VOLTS    Minimum resolved output magnitude (default 0.1)
  --sigma VOLTS         Differential aperture offset standard deviation (default 0.002)
                        Zero requires a failing nominal conversion
  --population N        Draws per estimator per independent run (default 16, minimum 2)
  --seed N              Estimator seed (default 739)
  --white-noise-seed N  Include device white noise in the probability estimate
  --osdi-dir DIR        Toolchain bundle for ngspice-47 and the --demo deck
  --json-out FILE       Also save the stdout JSON ProveReport

beta is the smallest bracketed adverse single-aperture offset in sigma units with
other offsets and device noise zero. The counterexample reports aperture_bit for
the injection and bit for the first failing strobe, which may occur later. The .sp
records the SAR prefix through that strobe. Both engines must reproduce the failure
before the outputs are published. A verified zero-offset failure does not establish
its probability under noise. With --sigma 0 and no device noise the failure is
deterministic and probability is reported as Exact, without a sampling ESS.";

struct Settings {
    sar: SarZoomConfig,
    input: f64,
    expected: u16,
    sources: [String; 2],
    outputs: [String; 2],
    period: f64,
    split: f64,
    strobe: f64,
    rise: f64,
    resolution: f64,
    sigma: f64,
    white_seed: Option<u64>,
}

impl Settings {
    fn parse(flags: &BTreeMap<String, String>) -> Result<Self> {
        let scalar = |key: &str, default| flags.get(key).map_or(Ok(default), |v| number(key, v));
        let pair = |key: &str, default: &str| -> Result<[String; 2]> {
            let value = flags.get(key).map(String::as_str).unwrap_or(default);
            let (p, n) = value
                .split_once(',')
                .ok_or_else(|| format!("{key} requires a pair"))?;
            let names = [p, n].map(|s| s.trim().to_ascii_lowercase());
            if names[0] == names[1]
                || names.iter().any(|s| {
                    s.is_empty()
                        || !s
                            .chars()
                            .all(|c| c.is_ascii_alphanumeric() || "_.$:#-%".contains(c))
                })
            {
                return Err(format!("invalid {key} pair").into());
            }
            Ok(names)
        };
        let bits = flags
            .get("--bits")
            .map_or(Ok(2), |v| crate::integer::<u8>(v))?;
        let sar = SarZoomConfig {
            n_bits: bits,
            always_zoom_lsb_bits: bits,
            vref_v: scalar("--vref", 1.2)?,
            ..Default::default()
        };
        sar.validate()?;
        let input = scalar("--input", 0.90005)?;
        let max_code = (1u32 << bits) - 1;
        let ideal = crate::ideal_sar_code(input, sar.vref_v, bits);
        let s = Self {
            sar,
            input,
            expected: flags
                .get("--expected")
                .map_or(Ok(ideal), |v| crate::integer(v))?,
            sources: pair("--sources", "vvip,vvin")?,
            outputs: pair("--vdiff", "outp,outn")?,
            period: scalar("--period", 3e-9)?,
            split: scalar("--split", 0.18e-9)?,
            strobe: scalar("--strobe", 1.5e-9)?,
            rise: scalar("--rise", 10e-12)?,
            resolution: scalar("--resolution", 0.1)?,
            sigma: scalar("--sigma", 0.002)?,
            white_seed: flags
                .get("--white-noise-seed")
                .map(|v| crate::integer(v))
                .transpose()?,
        };
        if !(0. < s.rise
            && s.rise < s.split
            && s.split + s.rise < s.strobe
            && s.strobe < s.period
            && s.time(usize::from(bits) - 1).is_finite()
            && s.resolution >= 0.
            && s.sigma >= 0.
            && u32::from(s.expected) <= max_code)
        {
            return Err(
                "invalid SAR timing, expected code, resolution or sigma (see prove --help)".into(),
            );
        }
        Ok(s)
    }

    fn high(&self, cycle: usize) -> bool {
        self.expected & (1 << (usize::from(self.sar.n_bits) - 1 - cycle)) != 0
    }
    fn sign(&self, cycle: usize) -> i32 {
        if self.high(cycle) {
            1
        } else {
            -1
        }
    }
    fn time(&self, cycle: usize) -> f64 {
        cycle as f64 * self.period + self.strobe
    }
}

struct Boundary {
    aperture: usize,
    direction: f64,
    cycle: usize,
    pass: f64,
    fail: f64,
}

fn estimate(e: QualifiedEstimate) -> String {
    let ci = e
        .ci95()
        .map_or("null".into(), |[lo, hi]| format!("[{lo:e},{hi:e}]"));
    format!(r#"{{"probability":{:e},"ci95":{ci}}}"#, e.probability())
}

fn probability(report: &ProveReport) -> String {
    match report.probability() {
        Probability::Withheld(reason) => format!(r#"{{"Withheld":"{reason:?}"}}"#),
        Probability::Qualified { mixture, splitting } => format!(
            r#"{{"Qualified":{{"mixture":{},"splitting":{}}}}}"#,
            estimate(mixture),
            estimate(splitting)
        ),
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--demo",
            "--out-witness",
            "--json-out",
            "--osdi-dir",
            "--sources",
            "--vdiff",
            "--input",
            "--bits",
            "--vref",
            "--expected",
            "--period",
            "--split",
            "--strobe",
            "--rise",
            "--resolution",
            "--sigma",
            "--seed",
            "--population",
            "--white-noise-seed",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let s = Settings::parse(&flags)?;
    let population = flags
        .get("--population")
        .map_or(Ok(16), |v| crate::integer::<usize>(v))?;
    let seed = flags
        .get("--seed")
        .map_or(Ok(739), |v| crate::integer::<u64>(v))?;
    if population < 2 || population.checked_mul(20).is_none() {
        return Err("invalid --population".into());
    }
    let bundle = flags.get("--osdi-dir").map(Path::new);
    let netlist = match (flags.get("--netlist"), flags.contains_key("--demo")) {
        (Some(path), false) => Path::new(path).to_owned(),
        (None, true) => osdi_dir(bundle)?.join("oracle/kt5/kt5_comp_sensitivity.sp"),
        _ => return Err("specify exactly one of --netlist and --demo".into()),
    };
    let witness = output_path(Path::new(
        flags.get("--out-witness").ok_or("missing --out-witness")?,
    ))?;
    let json = flags
        .get("--json-out")
        .map(|p| output_path(Path::new(p)))
        .transpose()?;
    let ex = Experiment::load(&netlist, &s, &witness, json.as_deref())?;
    let binary = ngspice47(bundle)?;
    if witness == binary || json.as_deref() == Some(&binary) {
        return Err("output would overwrite the ngspice oracle".into());
    }
    let (boundary, shifts) = ex.boundaries()?;
    let beta = boundary.pass + (boundary.fail - boundary.pass) * 0.5;
    // Replay slightly beyond the calibrated boundary to avoid a rounding-dependent verdict.
    let witness_sigma = if boundary.fail == 0. {
        0.
    } else {
        boundary.fail * 1.05 + 0.01
    };
    let offset = boundary.direction * witness_sigma;
    let aperture = boundary.aperture;
    let (cycle, mut fail) = ex.sample(aperture, offset, boundary.cycle)?;
    if cycle != boundary.cycle {
        // The larger witness can fail sooner. Verify the shortened deck too.
        let (first, signed) = ex.sample(aperture, offset, cycle)?;
        if first != cycle {
            return Err("Zams counterexample prefix changed after truncation".into());
        }
        fail = signed;
    }
    if fail > s.resolution {
        return Err("Zams counterexample did not reproduce the failing strobe".into());
    }
    let text = ex.render(aperture, offset, cycle)?;
    let scratch = Scratch::in_dir(witness.parent().ok_or("missing witness directory")?)?;
    let staged = scratch.0.join("counterexample.sp");
    if boundary.fail > 0. {
        fs::write(&staged, ex.render(aperture, 0., cycle)?)?;
        if ng_readout(&binary, &scratch.0, &staged, "prove_signed_v")? <= s.resolution {
            return Err("ngspice-47 nominal strobe disagrees with Zams".into());
        }
    }
    fs::write(&staged, text)?;
    let ng_fail = ng_readout(&binary, &scratch.0, &staged, "prove_signed_v")?;
    if ng_fail > s.resolution {
        return Err("ngspice-47 counterexample did not reproduce the failing strobe".into());
    }

    let nominal_failure = boundary.fail == 0.;
    // Undo the expected-bit sign before applying StrongArmSar's raw
    // outp - outn > 0 decision. A tie always decides low.
    let [raw, ng_raw] = [fail, ng_fail].map(|signed| signed * f64::from(s.sign(cycle)));
    if nominal_failure && (raw > 0.) != (ng_raw > 0.) {
        return Err(format!(
            "ngspice-47 nominal strobe polarity ({ng_raw:e} V) disagrees with Zams ({raw:e} V)"
        )
        .into());
    }
    let (tier, probability, ess) = if s.sigma == 0. && s.white_seed.is_none() {
        // Both engines reproduced the only possible trajectory. Two
        // point intervals at one cannot pass the statistical overlap gate.
        (
            zams_solve::prove::Tier::Verified,
            r#"{"Exact":1}"#.to_owned(),
            "null".to_owned(),
        )
    } else {
        let report = ex.probability(ProveConfig {
            seed,
            population,
            shifts,
        })?;
        (
            report.tier(),
            probability(&report),
            format!("{:e}", report.ess_fraction()),
        )
    };
    let white = if s.white_seed.is_some() {
        "SpiceTrap resistor thermal, supported OSDI-0.4 white KCL sources and the PSP103 igig/NOII projection where available"
    } else {
        "disabled"
    };
    let white_seed = s.white_seed.map_or("null".into(), |v| v.to_string());
    let result = format!(
        r#"{{{schema}
  "type":"ProveReport",
  "tier":"{tier:?}",
  "probability":{probability},
  "ess_fraction":{ess},
  "nominal_failure_verified":{nominal_failure},
  "beta":{beta:e},
  "beta_scope":"smallest single late-aperture adverse offset bracket, other noise zero",
  "beta_bracket":[{lo:e},{hi:e}],
  "noise_scope":{{
    "aperture":"independent Gaussian differential voltage per bit",
    "sigma_v":{sigma:e},
    "device_white_noise":"{white}",
    "white_noise_seed":{white_seed},
    "excluded":["static mismatch","1/f flicker","NQS noise","unregistered device noise sources"]
  }},
  "netlist":{netlist_path},
  "sources":[{vp},{vn}],"vdiff":[{p},{n}],
  "sar":{{"bits":{bits},"input_v":{input:e},"vref_v":{vref:e},"expected_code":{expected},
         "period_s":{period:e},"split_s":{split:e},"strobe_s":{strobe:e},"rise_s":{rise:e},"resolution_v":{res:e}}},
  "seed":{seed},"population":{population},
  "counterexample":{{"path":{path},"bit":{bit},"offset_sigma":{offset:e},"aperture_bit":{aperture_bit},"strobe_s":{at:e},
                    "xezim_signed_v":{fail:e},"ngspice_signed_v":{ng_fail:e},"oracle":"ngspice-47","ngspice_verified":true}}
}}
"#,
        schema = crate::JSON_V1_PREFIX,
        lo = boundary.pass,
        hi = boundary.fail,
        sigma = s.sigma,
        netlist_path = quoted(&netlist.canonicalize()?.to_string_lossy()),
        vp = quoted(&s.sources[0]),
        vn = quoted(&s.sources[1]),
        p = quoted(&s.outputs[0]),
        n = quoted(&s.outputs[1]),
        bits = s.sar.n_bits,
        input = s.input,
        vref = s.sar.vref_v,
        expected = s.expected,
        period = s.period,
        split = s.split,
        strobe = s.strobe,
        rise = s.rise,
        res = s.resolution,
        path = quoted(&witness.to_string_lossy()),
        bit = usize::from(s.sar.n_bits) - 1 - cycle,
        aperture_bit = usize::from(s.sar.n_bits) - 1 - aperture,
        at = s.time(cycle),
    );
    // Stage on each destination filesystem so readers see complete artifacts.
    let json_stage = json
        .as_ref()
        .map(|dest| -> Result<_> {
            let dir = Scratch::in_dir(dest.parent().ok_or("missing JSON directory")?)?;
            fs::write(dir.0.join("report.json"), &result)?;
            Ok(dir)
        })
        .transpose()?;
    fs::rename(staged, witness)?;
    if let (Some(dir), Some(dest)) = (json_stage, json) {
        fs::rename(dir.0.join("report.json"), dest)?;
    }
    print!("{result}");
    Ok(())
}

#[test]
fn prove_expected_preserves_decimal_code_edges_and_override() -> Result<()> {
    let mut flags = BTreeMap::from([
        ("--bits".into(), "4".into()),
        ("--vref".into(), "1.6".into()),
        ("--input".into(), "0.3".into()),
    ]);
    assert_eq!(Settings::parse(&flags)?.expected, 3);
    flags.insert("--input".into(), "300m".into());
    assert_eq!(Settings::parse(&flags)?.expected, 3);
    flags.insert("--expected".into(), "2".into());
    assert_eq!(Settings::parse(&flags)?.expected, 2);
    Ok(())
}
