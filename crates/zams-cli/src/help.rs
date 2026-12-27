//! Top-level command help and spelling suggestions.
use std::fmt::Write;

pub const FOM: &str = "Usage: zams fom analog|ldo|comparator|sram|converter FILE.sp [OPTIONS]
Use a titled SPICE deck with built-in models. Values accept SPICE scales.
  --param NAME,...   Select physical parameters by flattened name (repeatable).
                     Defaults to all supported axes. MOS1 fields are .w, .l,
                     .vto (signed), .kp and .lambda at operating temperature.
  --threads N        1..20 workers for independent solves (default 1).
  --json             Write summary.mode and summary.metrics in zams.result/2.
Each metric ranks signed derivatives by descending |nominal * derivative|.
Tied extrema retain every active branch. Provenance records the single
reduction thread, independent of the worker budget.
Run zams fom MODE --help for the deck connections and measurement options.";

pub const FOM_ANALOG: &str = "zams fom analog FILE.sp [--freq HZ] [--reference V] [--band LO,HI]
  --input-pos Vp --input-neg Vn --vdd Vdd --vss Vss --output out
Use four distinct voltage sources and a single-ended output (defaults shown).
The self-contained deck may contain R, C, V, I and intrinsic MOS1 cards.
DC gain and offsets use a 0 V reference by default. Gain, CMRR and both PSRR
values use --freq (default DC). Select R, C or MOS1 parameters.
Add --band in Hz to measure UGF and phase margin for unity feedback with
the DC gain polarity removed. Bracket one falling crossing from the passband.";

pub const FOM_LDO: &str = "zams fom ldo FILE.sp [--supply Vin] [--load Iload] [--output out]
  --freq HZ,...          PSRR and output impedance (default 1k,1meg).
  --load-step T:A,...    Absolute seconds and additional load current per step
                         (default 10n:1m,20n:1m,30n:1m).
  --dropout VOUT,LO,HI   Solve Vin - VOUT at a fixed minimum output voltage.
                         Bracket the rising grounded supply crossing in volts.
  --loop-probe Vloop     Tian loop UGF, phase and gain margins. Orient a zero-V
                         probe from return to drive. Use --band LO,HI in Hz
                         (default 100,1g) spanning unity and -180 deg crossings.
Use R, C, conservative MOS1 and DC sources. The load sinks from output to
ground. Line and load slopes are signed. Select R, C, sources or MOS1 axes.
LDO also accepts .cox, .cgdo, .cgso and .cgbo for charge sensitivities.";

pub const FOM_COMPARATOR: &str =
    "zams fom comparator FILE.sp [--dt 1p] [--steps 115] [--threshold 0.26]
  --nodes vdd,clk,vp,vn,ip,in,op,on,dp,dn,tail   Node order and defaults.
  --bracket -0.12,0.12   Differential offset bracket in volts.
  --rise 70p             Rise time for a 0 V clock. Alternatively supply a
                         two-point PWL ramp from (0,0) to (rise,VDD).
Use a StrongARM cell with grounded voltage sources on vdd, clk, vp and vn.
Each side p/n has R from vp to ip, C from ip to dp and op, and grounded C
on ip, dp and op (swap p for n on the other side). Add grounded C on tail.
NMOS D/G/S triples are dp/ip/tail, dn/in/tail, op/on/dp, on/op/dn and
tail/clk/0. PMOS pull up op and on from opposite gates and reset op, on,
dp and dn from clk. Tie bodies to rails. Use channel-only MOS1.
Select MOS1, R, C, the supply source (including clock amplitude) or vcm
(shift both inputs equally).
Delay is relative to half clock. Kickback measures peak displacement of ip.";

pub const FOM_SRAM: &str = "zams fom sram FILE.sp [--points 129] [--nodes vdd,q,qb,wl,bl,blb]
Use a grounded VDD source and two cross-coupled channel-only MOS1 inverters
with bodies tied to rails. Access NMOS D/G/S/B are q/wl/bl/0 and qb/wl/blb/0.
WL, BL and BLB may have grounded DC rail sources. The solver drives these
ports for hold/read SNM, read current and falling-BL write margin.
Select MOS1 fields or the supply source. --nodes lists names in the order shown.";

pub const FOM_CONVERTER: &str =
    "zams fom converter FILE.sp [--kind dac|adc] [--output out] [--output-neg 0]
  --bits N      1..12 bits, inferred from binary sources V0,V1,... (LSB first).
  --high V      Logic high for binary drives (default 1 V, low 0 V).
  --drive SOURCE=LEVEL,...   Instead of binary drives, repeat for each DC
                             source with one level per code in ascending order.
Use a voltage-output MOS1/RC DAC (default) or ADC threshold ladder. Code 0 sets the
lower edge for ADC, codes 1..2^N-1 give increasing transition voltages.
INL and DNL use the endpoint fit. SINAD and ENOB integrate a full-scale
sine through the static staircase and exclude dynamic noise and jitter.
Select R, fixed DC sources or MOS1 axes. Digital drives stay fixed.
  --settle SUPPLY,INPUT,TRIGGER,START,TARGET,BAND
Also measure final band entry, slew and delay on the original single-ended
deck with a smooth input transition and .tran STEP STOP (fixed TR-BDF2).
Give the DC supply source, trigger node and four levels in volts. BAND is
the half-width around TARGET. Use R, MOS1 or supply parameters for this run.";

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
    (
        "fom",
        "analog|ldo|comparator|sram|converter FILE.sp [OPTIONS]",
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
            "fom" => Some("Run zams with a figure-of-merit mode to rank parameter sensitivities"),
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
    if matches!(cmd.as_str(), "wave" | "pdk" | "study" | "mismatch" | "fom") {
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

pub const INSTALL: &str =
    "Usage: zams pdk install (--from-archive FILE | --url URL | --offline) (--sha256 HEX | --sums FILE --sig FILE) [--dest DIR] [--cache-dir DIR]
       zams pdk rollback [--dest DIR]
       zams pdk doctor [--format text|json] [--dest DIR]
       zams pdk install {sg13g2,sky130,gf180mcu,bsim4-ecl,vbic,asap7} [--from DIR]
       zams pdk install {sky130,gf180mcu,sg13g2} (--from-archive FILE | --offline) [--sha256 HEX]
Use a trusted digest. Host archives probe engines. Portable card archives load no code.
Use --offline to reverify cached signatures with gpgv, or supply a trusted --sha256 digest.";
