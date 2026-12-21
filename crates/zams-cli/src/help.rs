//! Top-level command help and spelling suggestions.
use std::fmt::Write;

pub(crate) const RAW_HELP: &str = "SPICE3 raw output
  --raw-out FILE.raw    Write one plot per run in .step order (binary by default).
  --raw-ascii           Write an ASCII Values section. Requires --raw-out.
By default, record named node voltages and branch currents, or just branch
currents with .option savecurrents. Select signals with a comma-separated
list such as --probe 'v(out),i(Vin)'.";

struct Domain {
    name: &'static str,
    commands: &'static [(&'static str, &'static str)],
}

const DOMAINS: &[Domain] = &[
    Domain {
        name: "Circuit simulation",
        commands: &[
            (
                "sim",
                "Simulate a SPICE transient and print a probe waveform",
            ),
            ("tran", "Alias for sim"),
            (
                "dc",
                "Solve a SPICE operating point or independent-source sweep",
            ),
            ("op", "Tabulate native device operating-point variables"),
            (
                "gm-id",
                "Tabulate gm/|Id| over an independent-source DC sweep",
            ),
            (
                "ac",
                "Compute the small-signal response around the DC operating point",
            ),
            (
                "tf",
                "Report DC transfer gain and input and output resistances",
            ),
            (
                "xf",
                "Sweep complex gain from every independent source to a voltage output",
            ),
            ("pz", "Find small-signal poles and transfer zeros"),
            ("sens", "Tabulate DC and AC adjoint sensitivities"),
            (
                "noise",
                "Compute output and input-referred noise power spectra",
            ),
            (
                "stb",
                "Measure loop margins and periodic Floquet multipliers",
            ),
            (
                "soa",
                "Monitor peak absolute voltage or branch current during a transient",
            ),
        ],
    },
    Domain {
        name: "RF and periodic analysis",
        commands: &[
            (
                "pss",
                "Solve a forced or autonomous periodic steady-state orbit",
            ),
            (
                "pac",
                "Compute small-signal frequency conversion on a periodic orbit",
            ),
            (
                "pnoise",
                "Compute periodic white and flicker noise or autonomous oscillator phase noise",
            ),
            (
                "floquet",
                "Compute Bloch multipliers and verify clock-loop instability thresholds",
            ),
            (
                "hb",
                "Solve harmonic balance for a spectrum, PAC, PXF, or periodic noise",
            ),
            (
                "rf",
                "Extract RF compression and intercepts, or sweep load impedance and PAE",
            ),
            (
                "sp",
                "Compute RF scattering parameters, two-port noise figures and stability",
            ),
        ],
    },
    Domain {
        name: "Mixed-signal simulation",
        commands: &[
            (
                "cosim",
                "Run closed-loop analog and SystemVerilog simulation from a JSON pin map",
            ),
            (
                "rerun",
                "Replay edited SV against a checkpointed analog transient",
            ),
            (
                "forall",
                "Explore concrete AMS boundary assignments and tick policies",
            ),
            ("symbolic-x", "Alias for forall"),
        ],
    },
    Domain {
        name: "Variation and reliability",
        commands: &[
            (
                "pvt",
                "Run sim, upset or oscillator tuning curves across corner decks",
            ),
            (
                "mc",
                "Sample DC, transient, AC, HB or stability scalars across seeded trials",
            ),
            (
                "multiverse",
                "Sweep transient load steps from a shared checkpoint",
            ),
            (
                "acmatch",
                "Project complex AC mismatch from statistical draw sites",
            ),
            (
                "tranmatch",
                "Project crossing time and propagation delay mismatch",
            ),
            (
                "stbmatch",
                "Project bidirectional Tian stability margin mismatch",
            ),
            (
                "hbmatch",
                "Project harmonic and distortion mismatch from statistical draws",
            ),
            ("dcmatch", "Project DC mismatch from statistical draw sites"),
            ("upset", "Rank sensitivities and bracket a decision flip"),
            (
                "margin",
                "Find a mismatch-driven decision flip and write a SPICE witness",
            ),
            (
                "prove",
                "Estimate SAR decision risk and replay a counterexample in ngspice-47",
            ),
            (
                "rescue",
                "Synthesize and verify a bounded SAR sampling policy",
            ),
            ("dbeta", "Size a SAR for worst-decision reliability"),
            ("synthesize", "Alias for dbeta"),
        ],
    },
    Domain {
        name: "Models and diagnostics",
        commands: &[
            (
                "check",
                "Qualify transient waveforms against golden CSV and across thread counts",
            ),
            (
                "pdk",
                "Diagnose the PDK toolchain or install offline models",
            ),
            (
                "compile",
                "Compile Verilog-AMS to a native OSDI library and ams.toml",
            ),
            (
                "check-bin",
                "Compare native gm and charge across a deck geometry bin boundary",
            ),
            ("rc", "Inspect or reduce a DSPF/SPEF parasitic RC network"),
            (
                "why",
                "Explain structural singularities and conflicting ideal drivers",
            ),
            (
                "ledger",
                "Estimate transient measurement error and report device and time-window blame",
            ),
        ],
    },
    Domain {
        name: "Waveform analysis",
        commands: &[
            (
                "wave",
                "Measure, analyze, compare, or export indexed XWF2 recordings",
            ),
            (
                "zoom",
                "Query the minimum and maximum of a recorded XWF2 time window",
            ),
            ("four", "Integrate transient harmonics and report THD"),
            ("fft", "Compute the same harmonic table with a radix-2 FFT"),
        ],
    },
];

pub fn usage() -> String {
    let mut text = String::from(
        "Usage: zams COMMAND [OPTIONS]
Zams circuit and mixed-signal simulator
  -h, --help     Show this help
  -V, --version  Print the Zams version
",
    );
    for domain in DOMAINS {
        writeln!(text, "\n{}:", domain.name).unwrap();
        for (name, description) in domain.commands {
            writeln!(text, "  {name:<10} {description}").unwrap();
        }
    }
    text.push_str("\nRun zams COMMAND --help for arguments.\n\
        Use --raw-out FILE.raw with sim, dc or ac for SPICE3 binary output. Add --raw-ascii for text.");
    text
}

// Check these switches before any command can consume one as a filename,
// discard trailing arguments, or start work on a partial invocation.
pub fn validate(args: &[String]) -> crate::Result<()> {
    if args.len() > 1
        && args
            .iter()
            .any(|arg| matches!(arg.as_str(), "--version" | "-V"))
    {
        return Err("--version must be used alone".into());
    }
    let Some(index) = args
        .iter()
        .position(|arg| matches!(arg.as_str(), "--help" | "-h"))
    else {
        return Ok(());
    };
    let valid = match &args[..index] {
        [] | [_] => true,
        [cmd, mode] => match cmd.as_str() {
            // The command parser validates the requested subcommand.
            "wave" | "pdk" | "pvt" => !mode.starts_with('-'),
            "floquet" => !mode.starts_with('-') || mode == "--demo",
            "rescue" | "prove" | "multiverse" => mode == "--demo",
            "hb" => mode == "--envelope",
            _ => false,
        },
        [cmd, flag, value] => match (cmd.as_str(), flag.as_str()) {
            ("rf", "--engine") => value == "envlp",
            // Rescue callers can supply the required output path before
            // requesting help. Never interpret another switch as that path.
            ("rescue", "--out-rtl") => !value.starts_with('-'),
            _ => false,
        },
        _ => false,
    };
    if !valid || index + 1 != args.len() {
        return Err("use --help alone or after a command".into());
    }
    Ok(())
}

// All command names are ASCII. Count edits in the user's spelling by character.
fn edit_distance(input: &str, name: &str) -> usize {
    let mut row: Vec<_> = (0..=name.len()).collect();
    for ch in input.chars() {
        let mut diagonal = row[0];
        row[0] += 1;
        for (j, byte) in name.bytes().enumerate() {
            let above = row[j + 1];
            row[j + 1] = (diagonal + usize::from(ch != char::from(byte)))
                .min(row[j] + 1)
                .min(above + 1);
            diagonal = above;
        }
    }
    row[name.len()]
}

pub fn unknown(input: &str) -> String {
    let length = input.chars().count();
    let closest = DOMAINS
        .iter()
        .flat_map(|domain| domain.commands)
        .filter(|(name, _)| name.len().abs_diff(length) <= 2)
        .map(|&(name, _)| (edit_distance(input, name), name))
        .filter(|&(distance, _)| distance <= 2)
        .min();
    match closest {
        Some((_, name)) => {
            format!("unknown subcommand {input:?}. Did you mean '{name}'? (see --help)")
        }
        None => format!("unknown subcommand {input:?} (see --help)"),
    }
}
