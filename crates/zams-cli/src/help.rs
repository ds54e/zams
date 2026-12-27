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
    (
        "delta",
        "Re-simulate a SPICE edit with verified partition reuse",
    ),
    ("op", "Inspect device operating points"),
    ("dc", "Sweep DC bias or select --tf or --gm-id"),
    ("ac", "Sweep frequency or select --xf or --pz"),
    ("noise", "Compute input and output noise spectra"),
    ("stb", "Measure loop stability margins"),
    ("sens", "Compute adjoint sensitivities"),
    (
        "swcap",
        "Differentiate switched transients and CMOS charge transfer",
    ),
    (
        "char",
        "Characterize transistor cells for Liberty NLDM, CCS and IBIS v5",
    ),
    (
        "emir",
        "Check PDN wire currents, voltage drops and self-heating",
    ),
    ("rf", "Analyze compression, intercepts and load pull"),
    (
        "pss",
        "Solve periodic steady state or select --pac or --pnoise",
    ),
    ("hb", "Solve harmonic balance and sideband analyses"),
    ("sp", "Compute scattering parameters"),
    ("cosim", "Run analog and digital simulation together"),
    ("rpc", "Serve stateful JSON-RPC 2.0 over stdio"),
    ("mc", "Run seeded Monte Carlo trials"),
    ("mismatch", "Estimate mismatch for dc, ac, tran, stb or hb"),
    (
        "study",
        "Run corners, Monte Carlo campaigns or multi-test studies",
    ),
    ("opt", "Optimize SPICE parameters with adjoint gradients"),
    ("check", "Check golden waveforms and determinism"),
    ("compat", "Check SPICE and Spectre dialect compatibility"),
    (
        "why",
        "Explain circuit faults or run live diagnostics with --live --json",
    ),
    (
        "wave",
        "Run wave summary, query, diff, import, export, four, fft or zoom on .zwf files",
    ),
    (
        "pdk",
        "Install, roll back or inspect models, run doctor, compile, check-bin or rc",
    ),
];

pub const RETIRED: &[(&str, &str)] = &[
    ("pvt", "study"),
    ("gm-id", "dc --gm-id"),
    ("tf", "dc --tf"),
    ("xf", "ac --xf"),
    ("pz", "ac --pz"),
    ("soa", "sim --soa"),
    ("pac", "pss --pac"),
    ("pnoise", "pss --pnoise"),
    ("acmatch", "mismatch ac"),
    ("tranmatch", "mismatch tran"),
    ("stbmatch", "mismatch stb"),
    ("hbmatch", "mismatch hb"),
    ("dcmatch", "mismatch dc"),
    ("compile", "pdk compile"),
    ("check-bin", "pdk check-bin"),
    ("rc", "pdk rc"),
    ("zoom", "wave zoom"),
    ("four", "wave four"),
    ("fft", "wave fft"),
    ("wave slice", "wave query"),
];

// Grouped commands reuse analysis parsers named after the old commands.
// Always print the spelling a user can actually invoke.
pub fn invocation(parser: &str) -> &str {
    RETIRED
        .iter()
        .find_map(|&(old, public)| (old == parser).then_some(public))
        .unwrap_or(parser)
}

pub fn reject_retired(args: &[String]) -> crate::Result<()> {
    let Some(command) = args.first() else {
        return Ok(());
    };
    let name = if command == "wave" && args.get(1).is_some_and(|s| s == "slice") {
        "wave slice"
    } else {
        command
    };
    if let Some((_, replacement)) = RETIRED.iter().find(|(old, _)| *old == name) {
        return Err(format!("retired command {name:?}. Use zams {replacement} instead.").into());
    }
    Ok(())
}

pub fn usage() -> String {
    let mut text = String::from(
        "Usage: zams COMMAND [OPTIONS]
Usage: zams <deck.sp> [--json] [-o FILE] [--threads N] (1..20, default 1)
Usage: zams -b [-r FILE.raw] <deck.sp>
Zams circuit and mixed-signal simulator
Run zams pss --poincare [--power-breakdown] --help for event shooting and cycle energy.
  --accuracy fast  Loose SPICE-class charge floor (chgtol=1e-14, trtol=7 on cx/ax, not for timing signoff)
  --json         Emit one zams.result/2 document, except during an RPC session
  -h, --help     Show help
  -V, --version  Print the Zams version
",
    );
    for &(name, description) in COMMANDS {
        let group = match name {
            "demo" => Some("Circuit simulation"),
            "rf" => Some("RF analysis"),
            "cosim" => Some("Mixed-signal simulation and automation"),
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
        Decks print summaries and measurements. Repeat -o/--out for raw, fst, zwf, vcd, csv, npy or json.\n\
        With -b/--batch, -r overrides deck writes. The default is <deck-stem>.raw.\n\
        Use hb --autonomous --fund-band LO,HI --resonator Lm,Rm,Cm for a crystal or MEMS series arm.\n\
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
    if matches!(cmd.as_str(), "wave" | "pdk" | "study" | "mismatch") {
        if let Some(mode) = operands.next_if(|s| !s.starts_with('-')) {
            topic.push(mode.into());
        }
    }
    while let Some(arg) = operands.next() {
        if mode(cmd, arg).is_some() || (cmd == "hb" && arg == "--envelope") {
            topic.push(arg.into());
        } else if arg == "--engine" && operands.peek() == Some(&"envlp") {
            topic.extend([arg.into(), operands.next().unwrap().into()]);
        } else if arg.starts_with('-') && !arg.contains('=') && !can_stand_alone(cmd, arg) {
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
        ("pss", "--pac") => Some("pac"),
        ("pss", "--pnoise") => Some("pnoise"),
        ("sim", "--soa") => Some("soa"),
        ("dc", "--tf") => Some("tf"),
        ("dc", "--gm-id") => Some("gm-id"),
        ("ac", "--xf") => Some("xf"),
        ("ac", "--pz") => Some("pz"),
        _ => None,
    }
}

// Help can skip switches and analysis modes with optional operands.
fn can_stand_alone(command: &str, flag: &str) -> bool {
    (command == "rpc" && flag == "--stdio")
        || crate::sim::is_switch(flag)
        || matches!(
            flag,
            "--collapse-shorts"
                | "--pac"
                | "--pxf"
                | "--pnoise"
                | "--nf"
                | "--blocker"
                | "--load-pull"
                | "--parallel-dc"
                | "--auto-stop"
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
                | "--all-op"
                | "--loops"
                | "--tian"
                | "--fra"
                | "--flicker"
                | "--noise-flicker"
                | "--uic"
                | "--autonomous"
                | "--poincare"
                | "--power-breakdown"
                | "--major-carry-only"
                | "--cross-check"
                | "--verify-ngspice"
                | "--live"
                | "--no-prune"
                | "--bins"
                | "--tdnoise"
                | "--comparator"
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
        .chain(["tran"])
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

pub const SWCAP: &str = "Usage: zams swcap FILE.sp [--mode saltation|swcap] [OPTIONS]
  --netlist FILE        Alternative to the positional SPICE deck. Supply one .tran point.
  --set NAME=VALUE      Override a deck parameter before elaboration.
  --param NAME[,NAME...]  Select independent axes (repeatable, case insensitive).
  --threads N           Use 1..20 workers for reverse columns (default 1).
  --json                Write zams.result/2 with metrics and sensitivities in summary.
Rank by |parameter times derivative| for the selected objective. All values use SI units.
The single forward trajectory sets provenance. Column workers leave every byte unchanged.

Saltation (default)
  --objective 'v(out)'  Terminal voltage (default), event:N (1-based time) or duty:S1.
  --eps-grazing RATE    Minimum crossing speed in V/s (default 1e-7).
  --startup dc|charge   Use DC (default) or project charge and flux from .ic node
                        voltages and inductor ic= values. Omit .tran UIC.
Use voltage-controlled S devices with DC or continuous piecewise-linear drives.
Defaults include flattened R/C/L and S1.ron, S1.roff, S1.vt, S1.vh (omit zero VH).
Use method=trbdf2 (default), be or trap. Free steps use .tran TMAX
or TSTEP and move with isolated switch landings up to the next corner or stop.
Grazing, sliding, chattering and ambiguous landings have no reported derivative.

Switched capacitor (--mode swcap)
  --objective NAME      v_out_transfer (default), v_track_err, v_pedestal, gain,
                        gain_error, q_load, v_n_rms or total_error_rss.
  --steps-per-span N    Backward Euler subdivisions per clock span (1..65536, default 16).
Use a single inverting MOS1 stage. Names are free. Wire Vin through Rin to input,
Cs from cap to ground, Cf from sum to out and Cload from out to ground.
Use DC Vin, Vdd and Vcm = Vdd/2. Drive out via Rout from Eamp driver cm cm sum A
or use Gamp out cm sum cm {A/Rout} and return Rout to cm. Precharge input to Vin
and cap, sum and out to Vcm. Gain is (Vout - Vcm)/(Vin - Vcm) and q_load is
the charge delivered to Cload since precharge.
Connect two complementary MOS1 pairs with drains at cap, sources at input then sum,
N/P bodies at ground/Vdd, is=0 gmin=0 and common positive cox, cgdo, cgso.
Use PWL or PULSE gates from ground, PMOS clocks equal to Vdd minus NMOS clocks.
Track rises from zero at t=0 and falls at SampleTime. After dead time, transfer
rises at HoldTime and stays high through .tran TSTOP. Use equal swings and slews.
All stage axes are selected by default. Wn, Wp scale the track widths and all
linked widths. TransferRatio and DummyRatio scale both polarities relative to track.
The optional dummy has both ends at cap and reversed track clocks.
Other axes are Cs, Cf, Cload, Rin, Rout, Gain, Vin, Vdd, Ln, Lp, VtoN, VtoP,
KpN, KpP, LambdaN, LambdaP, Cox, Cgd, Cgs, ClockSwing, EdgeSlope, SampleTime,
HoldTime, TransferTime and Temperature (kelvin for sampling noise).";

pub const INSTALL: &str =
    "Usage: zams pdk install (--from-archive FILE | --url URL | --offline) (--sha256 HEX | --sums FILE --sig FILE) [--dest DIR] [--cache-dir DIR]
       zams pdk rollback [--dest DIR]
       zams pdk doctor [--format text|json] [--dest DIR]
       zams pdk install {sg13g2,sky130,gf180mcu,bsim4-ecl,vbic,asap7} [--from DIR]
       zams pdk install {sky130,gf180mcu,sg13g2} (--from-archive FILE | --offline) [--sha256 HEX]
Use a trusted digest. Host archives probe engines. Portable card archives load no code.
Use --offline to reverify cached signatures with gpgv, or supply a trusted --sha256 digest.";
