//! Top-level command help and spelling suggestions.
use std::fmt::Write;

pub(crate) const RAW_ASCII_HELP: &str =
    "  --raw-ascii           Write ASCII Values instead of the default binary data. Requires --raw-out.";

pub(crate) const RAW_HELP: &str = "SPICE3 raw output
  --raw-out FILE.raw    Write one plot per run in .step order (binary by default).
  --raw-ascii           Write an ASCII Values section. Requires --raw-out.
By default, record named node voltages and branch currents, or just branch
currents with .option savecurrents. Select signals with a comma-separated
list such as --probe 'v(out),i(Vin)'.";

const COMMANDS: &[(&str, &str)] = &[
    ("demo", "Run a built-in RC transient and voltage divider"),
    ("sim", "Simulate a transient or check limits with --soa"),
    ("op", "Inspect device operating points"),
    ("dc", "Sweep DC bias or select --tf or --gm-id"),
    ("ac", "Sweep frequency or select --xf or --pz"),
    ("noise", "Compute input and output noise spectra"),
    ("stb", "Measure loop stability margins"),
    ("sens", "Compute adjoint sensitivities"),
    (
        "char",
        "Characterize transistor cells for Liberty NLDM, CCS and IBIS v5",
    ),
    (
        "emir",
        "Check PDN wire currents, voltage drops and self-heating",
    ),
    ("rf", "Analyze compression, intercepts and load pull"),
    ("hb", "Solve driven or autonomous harmonic balance"),
    ("sp", "Compute scattering parameters"),
    ("pss", "Find a periodic steady state"),
    ("pac", "Compute periodic small-signal conversion"),
    ("pnoise", "Compute periodic noise spectra"),
    ("xf", "Compute small-signal transfer functions"),
    ("pz", "Find poles and zeros"),
    ("cosim", "Run analog and digital simulation together"),
    ("mc", "Run seeded Monte Carlo trials"),
    ("mismatch", "Estimate mismatch for dc, ac, tran, stb or hb"),
    (
        "pvt",
        "Run simulations across process, voltage and temperature corners",
    ),
    ("check", "Check golden waveforms and determinism"),
    ("compat", "Check SPICE and Spectre dialect compatibility"),
    (
        "why",
        "Explain circuit faults or run live diagnostics with --live --json",
    ),
    (
        "wave",
        "Run wave summary, query, diff, export, four, fft or zoom on .zwf files",
    ),
    (
        "pdk",
        "Install, roll back or inspect models, run doctor, compile, check-bin or rc",
    ),
];

const INTERNAL: &[&str] = &[
    "tran",
    "gm-id",
    "tf",
    "soa",
    "acmatch",
    "tranmatch",
    "stbmatch",
    "hbmatch",
    "dcmatch",
    "compile",
    "check-bin",
    "rc",
    "zoom",
    "four",
    "fft",
];

pub fn usage() -> String {
    let mut text = String::from(
        "Usage: zams COMMAND [OPTIONS]
Usage: zams <deck.sp> [--json] [-o FILE]
Usage: zams -b [-r FILE.raw] <deck.sp>
Zams circuit and mixed-signal simulator
Run zams pss --poincare [--power-breakdown] --help for event shooting and cycle energy.
  --accuracy fast  Loose SPICE-class charge floor (chgtol=1e-14, trtol=7 on cx/ax, not for timing signoff)
  -h, --help     Show help
  -V, --version  Print the Zams version
",
    );
    for &(name, description) in COMMANDS {
        let group = match name {
            "demo" => Some("Circuit simulation"),
            "rf" => Some("RF analysis"),
            "cosim" => Some("Mixed-signal simulation"),
            "mc" => Some("Variation"),
            "check" => Some("Diagnostics"),
            "wave" => Some("Waveforms and models"),
            _ => None,
        };
        if let Some(group) = group {
            writeln!(text, "\n{group}:").unwrap();
        }
        writeln!(text, "  {name:<10} {description}").unwrap();
    }
    text.push_str("\nRun zams COMMAND --help for arguments.\n\
        Decks print summaries and measurements. Use -o/--out for raw, fst, zwf, vcd, csv or json.\n\
        With -b/--batch, -r overrides deck writes. The default is <deck-stem>.raw.\n\
        Use --raw-out FILE.raw with op, dc, sim, ac, noise, stb, sp, hb or non-cosim mc for SPICE3 binary output. Add --raw-ascii for text.");
    text
}

pub fn is_help(arg: &str) -> bool {
    matches!(arg, "--help" | "-h")
}

// Resolve the requested help topic before opening a deck or consuming an
// option value. Retain subcommands so their parsers can reject unknown modes.
pub fn normalize(args: &mut Vec<String>) -> crate::Result<()> {
    if args.len() > 1
        && args
            .iter()
            .any(|arg| matches!(arg.as_str(), "--version" | "-V"))
    {
        return Err("--version must be used alone".into());
    }
    if !args.iter().any(|a| is_help(a)) {
        return Ok(());
    }
    if args.first().is_some_and(|a| is_help(a)) && args.len() > 1 {
        args.remove(0);
        args.push("--help".into());
    }
    let Some((cmd, rest)) = args.split_first() else {
        return Ok(());
    };
    if is_help(cmd) {
        return Ok(());
    }
    // These commands have strict positional arguments.
    if matches!(cmd.as_str(), "__bench-vacask" | "compile") {
        if rest.len() != 1 || !is_help(&rest[0]) {
            return Err("use --help alone or after a command".into());
        }
        return Ok(());
    }
    let mut operands = rest
        .iter()
        .filter(|a| !is_help(a))
        .map(String::as_str)
        .peekable();
    let mut topic = vec![cmd.clone()];
    if matches!(cmd.as_str(), "wave" | "pdk" | "pvt" | "mismatch") {
        if let Some(mode) = operands.next_if(|s| !s.starts_with('-')) {
            topic.push(mode.into());
        }
    }
    while let Some(arg) = operands.next() {
        if mode(cmd, arg).is_some() || (cmd == "hb" && arg == "--envelope") {
            topic.push(arg.into());
        } else if arg == "--engine" && operands.peek() == Some(&"envlp") {
            topic.extend([arg.into(), operands.next().unwrap().into()]);
        } else if arg.starts_with('-') && !arg.contains('=') && !can_stand_alone(arg) {
            operands
                .next_if(|s| !s.starts_with("--"))
                .ok_or_else(|| format!("missing value for {arg}"))?;
        } else if cmd == "cosim" && !arg.starts_with('-') && !crate::batch_plan::deck_name(arg) {
            return Err("unknown --help topic (try --help map)".into());
        }
    }
    topic.push("--help".into());
    *args = topic;
    Ok(())
}

pub fn mode(command: &str, flag: &str) -> Option<&'static str> {
    match (command, flag) {
        ("sim", "--soa") => Some("soa"),
        ("dc", "--tf") => Some("tf"),
        ("dc", "--gm-id") => Some("gm-id"),
        ("ac", "--xf") => Some("xf"),
        ("ac", "--pz") => Some("pz"),
        _ => None,
    }
}

// Help can skip switches and analysis modes with optional operands.
fn can_stand_alone(flag: &str) -> bool {
    crate::sim::is_switch(flag)
        || matches!(
            flag,
            "--pac"
                | "--pxf"
                | "--pnoise"
                | "--nf"
                | "--blocker"
                | "--load-pull"
                | "--parallel-dc"
                | "--verbose"
                | "--verify-cold"
                | "--strict-external-check"
                | "--cold"
                | "--audit"
                | "--incremental"
                | "--raw-ascii"
                | "--json"
                | "--spef"
                | "--p1db"
                | "--poles-only"
                | "--hot-s"
                | "--mixed-mode"
                | "--sweep"
                | "--sp"
                | "--spectrum"
                | "--no-clobber"
                | "--no-wave"
                | "--profile"
                | "--phase-counters"
                | "--op-info"
                | "--islands"
                | "--envelope"
                | "--adaptive"
                | "--periodic"
                | "--flicker"
                | "--noise-flicker"
                | "--uic"
                | "--autonomous"
                | "--poincare"
                | "--power-breakdown"
                | "--cross-check"
                | "--verify-ngspice"
                | "--live"
                | "--no-prune"
        )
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
    let closest = COMMANDS
        .iter()
        .map(|&(name, _)| name)
        .chain(INTERNAL.iter().copied())
        .filter(|name| name.len().abs_diff(length) <= 2)
        .map(|name| (edit_distance(input, name), name))
        .filter(|&(distance, _)| distance <= 2)
        .min();
    match closest {
        Some((_, name)) => {
            format!("unknown subcommand {input:?}. Did you mean '{name}'? (see --help)")
        }
        None => format!("unknown subcommand {input:?} (see --help)"),
    }
}

pub const INSTALL: &str =
    "Usage: zams pdk install (--from-archive FILE | --url URL | --offline) (--sha256 HEX | --sums FILE --sig FILE) [--dest DIR] [--cache-dir DIR]
       zams pdk rollback [--dest DIR]
       zams pdk doctor [--format text|json] [--dest DIR]
       zams pdk install {sg13g2,sky130,gf180mcu,bsim4-ecl,vbic,asap7} [--from DIR]
Use a trusted archive digest. Install and doctor load native engines to verify the OSDI ABI.
Use --offline to reverify cached signatures with gpgv, or supply a trusted --sha256 digest.";
