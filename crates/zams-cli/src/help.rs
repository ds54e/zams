//! Top-level command help and spelling suggestions.
use std::fmt::Write;

pub(crate) const EMIR_PDN_HELP: &str =
    "  --pdn-solver direct|amg|ldlt  PDN wire solver (default direct). Choose separately from --solver.
                   AMG-PCG and LDLT require a grounded resistive grid with DC current sources
                   and ground-referenced voltage pads. A .tran must stay at DC equilibrium.
                   Each explicit mode uses one solve worker. --threads also sets the budget
                   for checking the scaled infinity-norm residual. certified covers the solve only.";

pub(crate) const EMIR_SENS: &str =
    "  --sens           Rank original wires by adjoint impact on worst IR drop and peak |I|
                   Linear RC from DC, no jumps. Use method=trbdf2 for interior peaks.
                   With --self-heating, include the hottest steady or transient rise.
                   --threads schedules independent adjoints, one worker per solve.
  --thermal-sens   Shorthand for --self-heating --sens (also supports direct grids)";

pub(crate) const DWR_HELP: &str = "Transient goal error (standalone audit)
  zams sim --dwr-audit DECK --probe 'v(out)' --dwr-tol VOLTS [OPTIONS]
  zams check --dwr DECK --probe 'v(out)' --dwr-tol VOLTS [OPTIONS]
  Use one terminal voltage v(NODE[,REF]) at tstop and a positive absolute tolerance.
  Start TR-BDF2 at DC bias on the finer of .tran tstep and tmax. Omit UIC,
  initial conditions, transient noise, behavioral resistors and sweeps.
  --dwr-max-rounds N   Limit adjoint solves, including the coarse mesh (default 12).
  --threads auto|N     Worker budget from 1 through 256 (default 1).
  --json               Report the audit in summary with provenance.threads set to null.
  eta_dwr estimates the correction to the refined voltage. Effectivity divides it
  by the change on a finer replay (null for zero change). Both the sum of absolute
  indicators and the replay difference must meet tolerance. This estimates time
  discretization error only. An uncertified path or exhausted budget exits 5.";

pub const FOM: &str = "Usage: zams fom analog|ldo|comparator|sram|converter FILE.sp [OPTIONS]
Use a titled SPICE deck with built-in models. Values accept SPICE scales.
  --param NAME,...   Select physical parameters by flattened name (repeatable).
                     Defaults to all supported axes. MOS1 fields are .w, .l,
                     .vto (signed), .kp and .lambda at operating temperature.
  --threads N        1..256 workers for independent solves (default 1).
  --json             Write summary.mode and summary.metrics in zams.result/3.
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
Use R, C, MOS1 (Meyer for tox, Ward–Dutton for cox) and DC sources.
The load sinks from output to ground. Line and load slopes are signed.
Select R, C, sources or MOS1 axes.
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

pub(crate) const COMPACT_SENS_HELP: &str =
    "  --compact bjt         DC voltage adjoint for level-one NPN/PNP, linear R/C/L and DC V/I.
                       Use --param np.is,np.bf,q1.area for shared model and instance derivatives.
  --compact osdi        Final voltage adjoint on the accepted .tran grid, including DC startup.
                       Use --osdi FILE and optionally --checkpoints N. Requires smooth replay.
                       Use --param m1.w,m1.l,nch.vth0 for geometry and explicit real model fields.
  Both modes take --probe 'V(out[,ref])' or .sens V(out[,ref]). No AC sweep or noise.
  Omit --param for all BJT axes or OSDI W/L. Request other geometry and multipliers by name.
  Read parameter, value, signed derivative and output_v with --format csv or --json.";

pub(crate) const RAW_HELP: &str = "SPICE3 raw output
  --raw-out FILE.raw    Write one plot per run in .step order (binary by default).
  --raw-ascii           Write an ASCII Values section. Requires --raw-out.
By default, record named node voltages and branch currents, or just branch
currents with .option savecurrents. Select signals with a comma-separated
list such as --probe 'v(out),i(Vin)'.";

pub(crate) const SENS_SCREENING_HELP: &str =
    "  --top-k N             Show the N largest |value * derivative| terms per transient point.
                       Break ties by ascending parameter name. DC and AC rank by derivative
                       magnitude. With --design, use one transient probe and only adjoint axes.
  --emit-ngspice DIR    For one transient point and a single-ended V(node), write four decks
                       and manifest.json in an existing writable directory. No overwrites.
                       Even without --top-k, output all rows in descending |value * derivative|
                       order, then by ascending name. --top-k limits only the displayed rows.
                       The first two values must be nonzero. Write the nominal deck, then
                       shift rank 1 by +1% and -1% of its magnitude and rank 2 by +1% of its own.
                       Use flat SPICE with scalar R/C/L, DC/PWL/PULSE/SIN sources and level-1
                       MOS devices. Use trap, gear or be and DC startup without .ic or UIC.
                       A single .temp or --temp is supported. Omit resistor temperatures,
                       .control, external models, frequency sweeps and --preset ax.
                       Run ngspice -b on each deck to measure the terminal voltage at tstop.";

const COMMANDS: &[(&str, &str)] = &[
    ("demo", "Run a built-in RC transient and voltage divider"),
    ("sim", "Simulate a transient or check limits with --soa"),
    (
        "delta",
        "Re-simulate a SPICE edit or rank ECO and extracted RC sensitivities",
    ),
    ("op", "Inspect device operating points"),
    ("dc", "Sweep DC bias or select --tf or --gm-id"),
    ("ac", "Sweep frequency or select --xf or --pz"),
    (
        "noise",
        "Compute noise spectra or use --sens for noise figure sensitivities",
    ),
    ("stb", "Measure loop stability margins"),
    (
        "eye",
        "Measure a fixed-clock NRZ eye and rank sensitivities on a SPICE deck",
    ),
    ("sens", "Compute adjoint sensitivities"),
    (
        "pmic",
        "Check PMIC limits or rank converter sensitivities with --sens",
    ),
    (
        "aging",
        "Compare fresh and aged devices or rank MOS1 sensitivities with --sens",
    ),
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
    (
        "osc",
        "Solve a free-running oscillator or rank frequency sensitivities with --sens",
    ),
    ("hb", "Solve harmonic balance and sideband analyses"),
    (
        "sp",
        "Compute scattering parameters or their sensitivities with --sens",
    ),
    ("cosim", "Run analog and digital simulation together"),
    ("rpc", "Serve stateful JSON-RPC 2.0 over stdio"),
    (
        "mc",
        "Run Monte Carlo trials, QMC or MLMC, or estimate rare failures with AIS or SORM",
    ),
    ("mismatch", "Estimate mismatch for dc, ac, tran, stb or hb"),
    (
        "study",
        "Run corners, Monte Carlo campaigns or multi-test studies",
    ),
    (
        "opt",
        "Optimize SPICE parameters with adjoint gradients, WCD, minimax PVT, Pareto or multifidelity",
    ),
    (
        "fom",
        "Rank parameter sensitivities for analog figures of merit",
    ),
    ("check", "Check golden waveforms and determinism"),
    (
        "cert",
        "Certify bit-exact transient repeatability across workers",
    ),
    ("compat", "Check SPICE and Spectre dialect compatibility"),
    (
        "why",
        "Explain faults with --live --json or compare ECO parasitics with why pex",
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

pub const EXPERT: &str = "Expert transient options (set customized to true)
  --sparse-lu-mode cross-stage|full|stale-lu-gmres
  --ordering-policy amd|auto-pex|nd
  --tral off|on             Always certified. vx requires off.
  --reduced-newton off|on   Leaves the preset step policy unchanged.";

// Migration hints only. Empty this table in v0.80.0.
pub const REPLACED_BY_ENTRIES: &[(&str, &str)] = &[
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
    ("tran", "sim"),
    ("six-sigma", "yield"),
    ("rom", "pdk rc"),
    ("reduce", "pdk rc"),
    ("campaign", "study mc"),
    ("zoom FILE.sp", "fork zoom"),
    ("--accuracy", "--errpreset"),
    ("--tral-certify", "--tral on"),
    ("--condense", "--preset"),
    ("--step-ladder", "--preset"),
    ("--chord-depth", "--preset"),
    ("--batch-mode", "automatic batching"),
    ("--restore", "--restart"),
    ("--checkpoint-in", "--restart"),
    ("--checkpoint-out", "--save-state"),
    ("--wave-format", "--wave-out FILE.zwf"),
    ("cosim --wave", "--wave-out FILE.zwf"),
    ("--json-out", "--json or -o FILE.json"),
    ("--format json", "--json or -o FILE.json"),
    ("xwf2", "zwf"),
    ("--workers", "--thread-set for cert or --jobs for mc"),
    ("--determinism-threads", "--thread-set"),
    ("--parallel-dc", "--threads"),
    ("--profile-phase0", "--profile"),
    ("--rc-fmax", "--preset mx"),
];

// Grouped commands reuse analysis parsers named after the old commands.
// Always print the spelling a user can actually invoke.
pub fn invocation(parser: &str) -> &str {
    REPLACED_BY_ENTRIES
        .iter()
        .find_map(|&(old, public)| (old == parser).then_some(public))
        .unwrap_or(parser)
}

pub fn validate_public(args: &[String]) -> crate::Result<()> {
    let args = &args[..args.iter().position(|a| a == "--").unwrap_or(args.len())];
    let mut words = args
        .iter()
        .map(String::as_str)
        .filter(|a| !matches!(*a, "--json" | "--ngspice-compat" | "--help" | "-h" | "help"));
    let Some(command) = words.next() else {
        return Ok(());
    };
    let sub = words.next().unwrap_or_default();
    let name = match (command, sub) {
        ("wave", "slice") => "wave slice",
        ("zoom", deck) if crate::deck_name(deck) => "zoom FILE.sp",
        _ => command,
    };
    let reject = |old: &str| {
        if let Some((_, new)) = REPLACED_BY_ENTRIES.iter().find(|(k, _)| *k == old) {
            return Err(crate::Exit::Usage.error(format!("{old} replaced_by {new}")));
        }
        Ok(())
    };
    reject(name)?;
    for (i, arg) in args.iter().enumerate() {
        let (key, inline) = arg
            .split_once('=')
            .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
        let value = inline.or_else(|| args.get(i + 1).map(String::as_str));
        match key {
            "--rc-fmax" if command == "sens" => (),
            "--format" if value == Some("json") => reject("--format json")?,
            "--wave" if command == "cosim" => reject("cosim --wave")?,
            "-o" | "--out" | "--wave-out"
                if value.is_some_and(|p| p.to_ascii_lowercase().ends_with(".xwf2")) =>
            {
                reject("xwf2")?
            }
            _ if key.starts_with("--") => reject(key)?,
            _ => (),
        }
    }
    Ok(())
}

#[test]
fn retired_flags_stop_at_builder_arguments() {
    let args = ["pdk", "build", "--", "--workers", "4"].map(String::from);
    validate_public(&args).unwrap();
    assert!(validate_public(&["pdk", "build", "--workers", "4"].map(String::from)).is_err());
}

pub const FORK_USAGE: &str =
    "Usage: zams fork campaign FILE.sp --at T --branch P=X[,Q=Y] ... [OPTIONS]
Usage: zams fork tree FILE.sp --at T --branch NODE=G,I ... --at T2 --branch NODE=G,I[,RELEASE] ... [OPTIONS]
Usage: zams fork zoom FILE.sp --from T --to END --step DT --probe 'v(OUT[,REF])' [OPTIONS]
Fork options include --probe, --threads N, --verify-cold and --json.
For SAR zoom add --inputs POS,NEG --vin V ... [--bits N] [--vref V] [--zoom-window V] [--lsb-bits N].";

pub fn usage() -> String {
    let mut text = format!(
        "Usage: zams COMMAND [OPTIONS]
Usage: zams <deck.sp> [--json] [-o FILE] [--threads N] (1..256, default 1)
Usage: zams -b [-r FILE.raw] <deck.sp>
Usage: zams yield FILE.sp --node NODE --vary NAME=SD [--lower V] [--upper V] [--target-sigma N]
{FORK_USAGE}
Zams circuit and mixed-signal simulator
Run zams yield --help for rare-event SPICE yield checks.
Run zams fork --help for checkpoint sweeps, cold verification and clocked SAR windows.
Run zams pss --poincare [--power-breakdown] --help for event shooting and cycle energy.
  --preset cx|ax|mx|vx  Select transient settings (default cx). See zams help expert.
  --json         Emit one zams.result/3 document, except during an RPC session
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
        In why pex ECO mode, residual = new_metric - replay_all_metric. Replay keeps the old pin bindings.\n\
        A missed --spec limit alone exits 0. A residual outside tolerance exits 5.\n\
        The command exits 2 for an unknown --spec name or for multiple .meas directives without --spec.\n\
        Unsupported .meas analyses, two-axis DC measurements and multi-point decks exit 3.\n\
        Use hb --autonomous --fund-band LO,HI --resonator Lm,Rm,Cm for a crystal or MEMS series arm.\n\
        Use --raw-out FILE.raw with op, dc, sim, ac, noise, stb, sp, hb or non-cosim mc for SPICE3 binary output. Add --raw-ascii for text.");
    text
}

pub const ROM: &str = "SPICE model order reduction
  zams pdk rc --netlist FILE.sp --method prima|pod-deim --order Q [OPTIONS]

Omitting --method selects the existing pdk rc modes above. For either method, start
the SPICE file with a title. Choose --order from 1 through the full dimension.
Use --threads 1..256 (default 1) for independent jobs. Each solve uses one
worker. Save the certificate with --json -o FILE.json.

PRIMA uses 1 to 64 distinct common-ground ports on a passive RC or RLC deck.
Remove all sources. Order counts MNA voltages and branch currents. Block
Arnoldi can stop early at an invariant subspace. The reduced conductance's
symmetric part and the storage matrix must be positive semidefinite.
Compare full and reduced port impedances at 121 log-spaced frequencies
from fmax/1e6 through --fmax (default .ac stop or 1G). The maximum relative
Frobenius error must meet --rtol (default 1e-4, may be tightened).
Passing reports include row-major g_r, c_r and b_r for
Z(s) = B_r^T (G_r + s C_r)^-1 B_r. The AC check covers the sampled points.

POD-DEIM uses accepted .tran snapshots of RC circuits with diodes or MOS1,
independent currents and grounded voltage sources. Order counts free node
voltages. Private device nodes and extra branch currents are unsupported.
The requested modes must capture at least 99.9% of the squared voltage norm.
Replay the drive on the accepted grid. Both the relative voltage L2 error
and relative DEIM current L2 error must meet --rtol (default 0.05).
JSON lists final voltages in state_nodes order, zero-based DEIM indices
and peak interpolation error in amperes. DEIM uses up to Q+1 modes.";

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
    if cmd == "why" && operands.next_if(|s| *s == "pex").is_some() {
        topic.push("pex".into());
    }
    if matches!(
        cmd.as_str(),
        "wave" | "pdk" | "study" | "mismatch" | "fork" | "fom"
    ) {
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
    matches!(
        (command, flag),
        ("rpc", "--stdio")
            | ("why", "--budget")
            | ("check", "--osdi-audit" | "--dwr")
            | ("char", "--power" | "--lvf")
            | ("ac", "--recycle")
            | ("study", "--prune" | "--soa")
            | ("sim" | "tran", "--dwr-audit")
            | ("pmic" | "aging" | "osc" | "sp" | "noise", "--sens")
            | (
                "emir",
                "--sens" | "--thermal-sens" | "--self-heating" | "--thermal-audit"
            )
            | ("delta", "--sens" | "--pex-sens")
    ) || matches!(
        flag,
        "--collapse-shorts"
            | "--pac"
            | "--pxf"
            | "--pnoise"
            | "--nf"
            | "--blocker"
            | "--load-pull"
            | "--auto-stop"
            | "--verbose"
            | "--verify-cold"
            | "--strict-external-check"
            | "--cold"
            | "--audit"
            | "--incremental"
            | "--raw-ascii"
            | "--strict-dc-float"
            | "--allow-negative-cap-clamp"
            | "--json"
            | "--spef"
            | "--p1db"
            | "--poles-only"
            | "--hot-s"
            | "--mixed-mode"
            | "--ngspice-compat"
            | "--sweep"
            | "--sp"
            | "--spectrum"
            | "--imd3"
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
            | "--align"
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
        .chain(["tran", "yield", "six-sigma"])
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
  --threads N           Use 1..256 workers for reverse columns (default 1).
  --json                Write zams.result/3 with metrics and sensitivities in summary.
Rank by |parameter times derivative| for the selected objective. All values use SI units.
The final forward trajectory sets provenance. Column workers leave every byte unchanged.

Saltation (default)
  --objective 'v(out)'  Terminal voltage (default), event:N (1-based time) or duty:S1.
                        Duty uses .tran TSTART (default 0) through TSTOP. Event
                        numbers and times include the startup interval.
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
  --steps-per-span N    Fix backward Euler subdivisions per clock span (1..65536).
By default, double from 16 until gain_error keeps its sign and changes by at most
1e-7 plus 0.5% of its magnitude. Exit 5 if still unsettled at 65536. The adjoint
uses the final mesh. An explicit N skips this convergence check.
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
       zams pdk build [bsim3] [--builder FILE] [-- ARGS...]
       zams pdk rollback [--dest DIR]
       zams pdk doctor [--format text | --json] [--dest DIR]
       zams pdk install {sg13g2,sg13cmos5l,sky130,gf180mcu,bsim4-ecl,vbic,asap7,tr1um} [--from DIR]
       zams pdk install {sky130,gf180mcu,sg13g2} (--from-archive FILE | --offline) [--sha256 HEX]
SG13CMOS5L (ihp-sg13cmos5l) uses psp103 and .lib sg13cmos5l mos_tt
or .include sg13cmos5l for the same corner (shuttle-unverified).
TR-1um uses .include tr1um (shuttle-unverified), bsim3v3 and bsim3v32.
Without --from, sg13cmos5l and tr1um fetch pinned cards and LICENSE using curl.
SKY130B selects sky130. GF180MCU-D and WaferSpace select gf180mcu.
Use a trusted digest. Host archives probe engines. Portable card archives load no code.
Use --offline to reverify cached signatures with gpgv, or supply a trusted --sha256 digest.";
