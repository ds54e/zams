mod analysis;
mod cards;
mod check;
mod check_bin;
mod compile;
mod cosim;
mod dbeta;
mod deck;
mod devices;
mod digital;
mod expr;
mod floquet;
mod forall;
mod four;
mod front;
mod help;
mod ledger;
mod margin;
mod measure;
mod mtline;
mod multiverse;
mod native;
mod pdk;
mod periodic;
mod prove;
mod pvt;
mod rc;
mod rerun;
mod rescue;
mod rf;
mod rows;
mod scaled;
mod sim;
mod soa;
mod spectre;
mod touchstone;
#[path = "bin/bench/vacask/deck.rs"]
mod vacask_deck;
mod wave;
mod why;

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::error::Error;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};

use zams_cli::env_compat::{self, osdi_dir};
use zams_cli::numeric::integer;
use zams_cli::{quote_json as quoted, JSON_V1_PREFIX};
use zams_solve::adjoint::AdjointTape;
use zams_solve::{parse_spice_str, Config, Method, Node, Simulator, Source, SpiceDeck, GROUND};

type Result<T> = std::result::Result<T, Box<dyn Error>>;
const FC: f64 = 1e-15;
const PS: f64 = 1e-12;
const UPSET_HELP: &str = "\
Usage: zams upset --netlist FILE --strobe SEC --vdiff NODE_P,NODE_N [OPTIONS]

Rank internal nodes by peak adjoint sensitivity and bracket a decision flip.
  --netlist FILE          Input SPICE deck
  --strobe SEC            Decision evaluation time
  --vdiff NODE_P,NODE_N   Measure v(NODE_P) - v(NODE_N)
  --tstop SEC             Simulation stop time (default: decision strobe)
  --adjoint-strobe SEC    Sensitivity evaluation time (default: decision strobe)
  --pulse-width SEC       Full triangular pulse width (default: 20e-12)
  --top-k N               Number of distinct nodes to report (default: 5)
  --threshold VOLTS       Bit is 1 when vdiff exceeds this value (default: 0)
  --out-witness FILE      Write runnable SPICE deck at 1.05 times the hit charge
  --json-out FILE         Write machine-readable results
  --osdi-dir DIR          Select the toolchain bundle for ngspice
  --verify-ngspice        Replay clean and witness decks and check both bits
  -h, --help              Show this help";

#[derive(Debug)]
struct Options {
    netlist: PathBuf,
    p: String,
    n: String,
    strobe: f64,
    stop: f64,
    adjoint: Option<f64>,
    width: f64,
    k: usize,
    threshold: f64,
    witness: Option<PathBuf>,
    json: Option<PathBuf>,
    verify: bool,
    osdi_dir: Option<PathBuf>,
}

fn number(flag: &str, value: &str) -> Result<f64> {
    expr::scalar(value)
        .map_err(|_| format!("{flag} requires a finite number, got {value:?}").into())
}

// Quantize the round-trip decimal voltages with integer division. A binary
// quotient can land on either side of a code edge, and adding an epsilon
// would promote genuine inputs just below the edge.
fn ideal_sar_code(input: f64, vref: f64, bits: u8) -> u16 {
    let levels = 1u32 << bits;
    if input <= 0. {
        return 0;
    }
    if input >= vref {
        return (levels - 1) as u16;
    }
    fn decimal(value: f64) -> (u128, i32) {
        let text = format!("{value:e}");
        let (mantissa, exponent) = text.split_once('e').unwrap();
        let digits = mantissa.replace('.', "");
        // The shortest binary64 round trip has at most 17 significant digits.
        let significand = digits.parse::<u128>().unwrap() * 10u128.pow(17 - digits.len() as u32);
        (significand, exponent.parse().unwrap())
    }
    let (vin, input_exp) = decimal(input);
    let (reference, ref_exp) = decimal(vref);
    let gap = (ref_exp - input_exp) as u32;
    if gap > 5 {
        return 0; // Below one LSB even at 16 bits.
    }
    ((vin << bits) / (reference * 10u128.pow(gap))) as u16
}

// Simulator output uses plain decimal fields, without SPICE scale suffixes.
fn sample_number(field: &str, value: &str) -> Result<f64> {
    value
        .parse::<f64>()
        .ok()
        .filter(|n| n.is_finite())
        .ok_or_else(|| format!("{field} requires a finite number, got {value:?}").into())
}

fn parse_flags(
    args: impl IntoIterator<Item = String>,
    allowed: &[&str],
) -> Result<Option<BTreeMap<String, String>>> {
    parse_flags_with(args, allowed, |_, _| false)
}

fn on_off(flags: &BTreeMap<String, String>, flag: &str) -> Result<Option<bool>> {
    match flags.get(flag).map(String::as_str) {
        None => Ok(None),
        Some("" | "on") => Ok(Some(true)),
        Some("off") => Ok(Some(false)),
        Some(value) => Err(format!("{flag} requires on or off, got {value:?}").into()),
    }
}

fn parse_flags_with(
    args: impl IntoIterator<Item = String>,
    allowed: &[&str],
    mut collect_repeated: impl FnMut(&str, &str) -> bool,
) -> Result<Option<BTreeMap<String, String>>> {
    let mut args = args.into_iter().peekable();
    let mut flags = BTreeMap::new();
    while let Some(flag) = args.next() {
        if matches!(flag.as_str(), "-h" | "--help") {
            return Ok(None);
        }
        if !allowed.contains(&flag.as_str()) {
            return Err(format!("unknown option {flag}").into());
        }
        if flag == "--islands" {
            args.next_if(|next| next == "report");
        }
        // These analysis modes accept an optional operand.
        let bare_mode = (sim::is_switch(&flag)
            || matches!(
                flag.as_str(),
                "--pac"
                    | "--pxf"
                    | "--pnoise"
                    | "--nf"
                    | "--blocker"
                    | "--load-pull"
                    | "--parallel-dc"
            ))
            && args
                .peek()
                .is_none_or(|next| next.starts_with("--") || next == "-h");
        let value = if bare_mode
            || matches!(
                flag.as_str(),
                "--raw-ascii"
                    | "--json"
                    | "--p1db"
                    | "--poles-only"
                    | "--hot-s"
                    | "--mixed-mode"
                    | "--sweep"
                    | "--sp"
                    | "--spectrum"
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
                    | "--cross-check"
                    | "--verify-ngspice"
                    | "--mc-2000"
                    | "--demo"
                    | "--live"
                    | "--no-prune"
            ) {
            String::new()
        } else {
            args.next()
                .filter(|s| !s.is_empty() && !s.starts_with("--") && s != "-h")
                .ok_or_else(|| format!("missing value for {flag}"))?
        };
        if flag == "--osdi" {
            let libraries = flags.entry(flag).or_insert_with(String::new);
            for path in value.split(',').map(str::trim) {
                if path.is_empty() {
                    return Err("empty path in --osdi".into());
                }
                if !libraries.is_empty() {
                    libraries.push(',');
                }
                libraries.push_str(path);
            }
        } else if !collect_repeated(&flag, &value) && flags.insert(flag.clone(), value).is_some() {
            return Err(format!("repeated option {flag}").into());
        }
    }
    Ok(Some(flags))
}

fn parse(args: impl IntoIterator<Item = String>) -> Result<Option<Options>> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--vdiff",
            "--strobe",
            "--tstop",
            "--adjoint-strobe",
            "--pulse-width",
            "--top-k",
            "--threshold",
            "--out-witness",
            "--json-out",
            "--verify-ngspice",
            "--osdi-dir",
        ],
    )?
    else {
        return Ok(None);
    };
    let verify = flags.contains_key("--verify-ngspice");
    let required = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
    let optional_num = |key: &str| flags.get(key).map(|v| number(key, v)).transpose();
    let strobe = number("--strobe", required("--strobe")?)?;
    let stop = optional_num("--tstop")?.unwrap_or(strobe);
    let adjoint = optional_num("--adjoint-strobe")?;
    let width = optional_num("--pulse-width")?.unwrap_or(20. * PS);
    let k = flags
        .get("--top-k")
        .map(|s| crate::integer::<usize>(s))
        .transpose()
        .map_err(|_| "--top-k requires a positive integer")?
        .unwrap_or(5);
    let (p, n) = required("--vdiff")?
        .split_once(',')
        .ok_or("--vdiff requires two comma-separated node names")?;
    let normalize = |s: &str| {
        if s.trim().eq_ignore_ascii_case("gnd") {
            "0".into()
        } else {
            s.trim().to_ascii_lowercase()
        }
    };
    let (p, n) = (normalize(p), normalize(n));
    if [&p, &n]
        .iter()
        .any(|s| s.is_empty() || s.contains([',', '\n', '\r']) || s.contains(char::is_whitespace))
        || p == n
    {
        return Err("--vdiff requires two distinct node names".into());
    }
    if k == 0
        || width <= 0.
        || width > adjoint.unwrap_or(strobe)
        || adjoint.unwrap_or(strobe) > strobe
        || stop < strobe
    {
        return Err(
            "require top-k > 0 and 0 < pulse-width <= adjoint-strobe <= strobe <= tstop".into(),
        );
    }
    Ok(Some(Options {
        netlist: required("--netlist")?.into(),
        p,
        n,
        strobe,
        stop,
        adjoint,
        width,
        k,
        threshold: optional_num("--threshold")?.unwrap_or(0.),
        witness: flags.get("--out-witness").map(Into::into),
        json: flags.get("--json-out").map(Into::into),
        verify,
        osdi_dir: flags.get("--osdi-dir").map(Into::into),
    }))
}

// Preserve the original model and instance cards, including relative includes
// nested in other files. Replace analysis/control cards with our exact readout.
fn inline_cards(path: &Path, inputs: &mut BTreeSet<PathBuf>, body: &mut String) -> Result<()> {
    render_cards(&cards::Cards::load(path)?, inputs, body, None, None)?;
    Ok(())
}

// Parse and replay the same selected library sections, including nested
// includes. The solver's file reader alone does not select .lib sections.
fn replay_cards(
    path: &Path,
    inputs: &mut BTreeSet<PathBuf>,
    body: &mut String,
) -> Result<SpiceDeck> {
    let cards = cards::Cards::load(path)?;
    let deck = front::parse_spice_cards(&cards)?;
    render_cards(&cards, inputs, body, None, None)?;
    Ok(deck)
}

// Resolve SIN's omitted or zero frequency before replacing the transient
// control. Keep the surrounding source card (including AC and phase) intact.
fn bind_sine_frequency(line: &mut String, hz: f64) -> Result<()> {
    let fields = front::table_fields(line)?;
    let Some(i) = fields
        .iter()
        .enumerate()
        .skip(3)
        .find_map(|(i, s)| s.eq_ignore_ascii_case("sin").then_some(i))
    else {
        return Ok(());
    };
    let args = &fields[i + 1..];
    let args = args.strip_prefix(&["("]).unwrap_or(args);
    let [_, amplitude, rest @ ..] = args else {
        return Ok(());
    };
    let offset = |s: &str| s.as_ptr() as usize - line.as_ptr() as usize;
    match rest.first() {
        None | Some(&")") => {
            line.insert_str(offset(amplitude) + amplitude.len(), &format!(" {hz:e}"))
        }
        Some(f) if f.eq_ignore_ascii_case("ac") => line.insert_str(offset(f), &format!("{hz:e} ")),
        Some(f) if expr::scalar(f).ok() == Some(0.) => {
            let start = offset(f);
            line.replace_range(start..start + f.len(), &format!("{hz:e}"));
        }
        _ => {}
    }
    Ok(())
}

fn render_cards(
    cards: &cards::Cards,
    inputs: &mut BTreeSet<PathBuf>,
    body: &mut String,
    scope: Option<&str>,
    sine_hz: Option<f64>,
) -> Result<usize> {
    let mut insertion = None;
    let mut definition = String::new();
    inputs.extend(cards.inputs.iter().cloned());
    writeln!(body, "{}", cards.title)?;
    // Resolve statistical expressions with the same trial-zero keys as
    // load_deck before ngspice can draw fresh values for each cold replay.
    let lines = if scope.is_some()
        || cards.rows.is_some()
        || cards.has_deferred_cards()
        || !cards.preloaded.bins.is_empty()
        || sine_hz.is_some()
        || cards.has_spice_draws()
    {
        front::Template::new(cards, 0)?.reference_at(
            0,
            cards,
            inputs,
            scope.map(|path| (path, &mut definition)),
        )?
    } else {
        cards.spice_lines()?.into()
    };
    for card in lines.iter() {
        let line = &card.text;
        let (cmd, args) = cards::split(line);
        if !matches!(
            cmd.to_ascii_lowercase().as_str(),
            ".tran"
                | ".dc"
                | ".tf"
                | ".xf"
                | ".pz"
                | ".op"
                | ".ac"
                | ".sens"
                | ".noise"
                | ".stb"
                | ".sp"
                | ".hb"
                | ".four"
                | ".meas"
                | ".measure"
                | "pre_osdi"
        ) {
            let mut rendered = cards.waves.render_reference(card)?;
            if let Some(hz) = sine_hz.filter(|_| cmd.starts_with(['v', 'V', 'i', 'I'])) {
                bind_sine_frequency(&mut rendered, hz)?;
            }
            writeln!(body, "{rendered}")?;
            if cmd.eq_ignore_ascii_case(".subckt") && cards::split(args).0 == definition {
                insertion = Some(body.len());
            }
        }
    }
    match scope {
        Some(path) => {
            insertion.ok_or_else(|| format!("cannot locate upset instance {path}").into())
        }
        None => Ok(body.len()),
    }
}

// Resolve the parent even for a destination that has not been created yet.
fn output_path(path: &Path) -> Result<PathBuf> {
    if path.exists() {
        return Ok(path.canonicalize()?);
    }
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    Ok(parent
        .canonicalize()?
        .join(path.file_name().ok_or("missing output filename")?))
}

// Undo escape_spice_name in reverse order so a literal "%2e" stays literal.
fn spice_spelling(name: &str) -> String {
    name.replace("%2e", ".").replace("%25", "%")
}

// A literal dot can occur in any component, including an instance name.
// Canonical paths take precedence. Only use a printed spelling if it
// identifies one path and no exact match exists anywhere in the deck.
fn spice_name<'a>(
    names: impl Iterator<Item = &'a String>,
    requested: &str,
) -> Result<Option<&'a str>> {
    let requested = requested.to_ascii_lowercase();
    let mut found = None;
    let mut ambiguous = false;
    for name in names {
        if name == &requested {
            return Ok(Some(name));
        }
        if ambiguous || !name.contains('%') {
            continue;
        }
        // A card inside a subcircuit has a canonical parent prefix
        // followed by a relative path. Any component of that path can
        // still use its literal spelling, including instance names.
        let suffix = name
            .split_inclusive('.')
            .try_fold(requested.as_str(), |rest, part| {
                rest.strip_prefix(part)
                    .or_else(|| rest.strip_prefix(&spice_spelling(part)))
            });
        if suffix == Some("") {
            ambiguous = found.is_some_and(|other| other != name.as_str());
            found = Some(name.as_str());
        }
    }
    if ambiguous {
        return Err(format!(
            "ambiguous SPICE name {requested}, escape literal dots with %2e and percent with %25"
        )
        .into());
    }
    Ok(found)
}

fn terminal<'a>(deck: &'a SpiceDeck, requested: &str) -> Result<Option<&'a str>> {
    if requested == "0" || requested.eq_ignore_ascii_case("gnd") {
        return Ok(Some("0"));
    }
    spice_name(deck.elements().iter().flat_map(|e| &e.nodes), requested)
}

// Extra stamps can add terminals that are absent from the primitive cards.
fn probe_name<'a>(deck: &'a SpiceDeck, name: &'a str) -> Result<&'a str> {
    if name.contains(['.', '%']) {
        Ok(terminal(deck, name)?.unwrap_or(name))
    } else {
        Ok(name)
    }
}

fn ng_voltage(name: &str) -> String {
    if name == "0" {
        "0".into()
    } else if name.contains('%') {
        format!(r#"v("{}")"#, spice_spelling(name))
    } else {
        format!("v({name})")
    }
}

struct Deck {
    body: String,
    control: String,
    insertion: usize,
    sine_hz: Option<f64>,
}

impl Deck {
    fn load(opts: &Options, cards: &cards::Cards) -> Result<Self> {
        let original = crate::front::parse_spice_cards(cards)?;
        crate::sim::noise::reject_unsupported(&original, "upset")?;
        if original
            .elements()
            .iter()
            .any(|e| e.name.eq_ignore_ascii_case("i_upset"))
        {
            return Err("netlist already defines I_upset".into());
        }
        // Resolve the finite-width pulse in both engines, respecting a finer
        // transient step requested by the source deck.
        let step = original.tran.map_or(opts.width / 10., |(dt, _)| dt);
        let max_step = if original.tran.is_some() {
            original.transient_config()?.max_step.min(opts.width / 10.)
        } else {
            step
        };
        let mut inputs = BTreeSet::new();
        let mut body = String::new();
        let sine_hz = original
            .tran
            .filter(|&(_, stop)| stop != opts.stop)
            .filter(|_| {
                original.elements().iter().any(|e| {
                    matches!(e.kind, 'v' | 'i')
                        && e.args.first().is_some_and(|wave| wave == "sin")
                        && e.args
                            .get(3)
                            .is_none_or(|f| expr::scalar(f).ok() == Some(0.))
                })
            })
            .map(|(_, stop)| stop.recip());
        let insertion = render_cards(cards, &mut inputs, &mut body, None, sine_hz)?;
        let mut control = String::from(".control\n");
        for lib in &original.libraries {
            let lib = lib
                .canonicalize()
                .map_err(|e| format!("OSDI library {}: {e}", lib.display()))?;
            // ngspice pre_osdi treats quotes as part of the library name.
            writeln!(control, "pre_osdi {}", ngspice_path(&lib))?;
            inputs.insert(lib);
        }
        for path in [&opts.witness, &opts.json].into_iter().flatten() {
            let dest = output_path(path)?;
            if !inputs.insert(dest) {
                return Err(format!(
                    "input and output paths must be distinct: {}",
                    path.display()
                )
                .into());
            }
        }
        writeln!(
            control,
            "set numdgt=17\ntran {step:e} {:e} 0 {max_step:e}",
            opts.stop
        )?;
        Ok(Self {
            body,
            control,
            insertion,
            sine_hz,
        })
    }

    fn add_readout(&mut self, opts: &Options) -> Result<()> {
        let control = &mut self.control;
        writeln!(
            control,
            "let upset_diff = {} - {}",
            ng_voltage(&opts.p),
            ng_voltage(&opts.n)
        )?;
        // ngspice FIND can exclude the final sample by a rounding unit.
        writeln!(
            control,
            "if abs(time[length(time)-1] - {:e}) <= {:e}",
            opts.stop,
            opts.stop * 1e-12
        )?;
        if opts.strobe == opts.stop {
            writeln!(control, "let upset_sample = upset_diff[length(time)-1]")?;
        } else {
            writeln!(
                control,
                "meas tran upset_sample find upset_diff at={:e}",
                opts.strobe
            )?;
        }
        control.push_str("print upset_sample\nend\n");
        Ok(())
    }
    fn injection_terminal(
        &mut self,
        cards: &cards::Cards,
        parsed: &SpiceDeck,
        name: &str,
    ) -> Result<String> {
        let Some((scope, local)) = name.rsplit_once('.') else {
            return Ok(spice_spelling(name));
        };
        let source_name = format!("{scope}.i_upset");
        if parsed.elements().iter().any(|e| e.name == source_name) {
            return Err(format!("netlist already defines {scope}.I_upset").into());
        }
        self.body.clear();
        self.insertion = render_cards(
            cards,
            &mut BTreeSet::new(),
            &mut self.body,
            Some(scope),
            self.sine_hz,
        )?;
        Ok(spice_spelling(local))
    }

    fn render(&self, source: &str) -> String {
        let (before, after) = self.body.split_at(self.insertion);
        format!(
            "{before}{source}\n{after}{}quit\n.endc\n.end\n",
            self.control
        )
    }
}

fn transient_builder(
    deck: &SpiceDeck,
    mesh_point: Option<f64>,
) -> Result<zams_solve::CircuitBuilder> {
    // User-supplied pre_osdi paths name trusted native model libraries.
    let mut builder = unsafe { deck.circuit_builder() }?;
    if let Some(t) = mesh_point {
        // A zero-current PWL corner lands the adjoint mesh exactly here,
        // even if earlier source breakpoints shifted the fixed-step grid.
        builder.current(GROUND, GROUND, Source::Pwl(vec![(0., 0.), (t, 0.)]));
    }
    Ok(builder)
}

fn simulator(deck: &SpiceDeck, config: Config, mesh_point: Option<f64>) -> Result<Simulator> {
    let builder = transient_builder(deck, mesh_point)?;
    Ok(Simulator::new(builder.build()?, config, vec![], true)?)
}

// Rebuilding a circuit with an injected source can change the order of its
// voltage unknowns. Keep the resolved SPICE names for replays and ngspice.
fn resolve_vdiff(sim: &Simulator, deck: &SpiceDeck, opts: &mut Options) -> Result<(Node, Node)> {
    let resolve = |name: &mut String| -> Result<Node> {
        *name = terminal(deck, name)?
            .ok_or_else(|| format!("unknown --vdiff node {name}"))?
            .to_owned();
        sim.circuit
            .node(name)
            .ok_or_else(|| format!("unknown --vdiff node {name}").into())
    };
    let pair = (resolve(&mut opts.p)?, resolve(&mut opts.n)?);
    if pair.0 == pair.1 {
        return Err("--vdiff requires two distinct nodes".into());
    }
    Ok(pair)
}

fn output_nodes(sim: &Simulator, opts: &Options) -> Result<(Node, Node)> {
    let find = |name: &str| {
        sim.circuit
            .node(name)
            .ok_or_else(|| format!("unknown --vdiff node {name}"))
    };
    Ok((find(&opts.p)?, find(&opts.n)?))
}

fn difference(sim: &Simulator, (p, n): (Node, Node)) -> Result<f64> {
    let v = sim.voltage(p) - sim.voltage(n);
    if !v.is_finite() {
        return Err("non-finite differential voltage".into());
    }
    Ok(v)
}

fn readout(deck: &SpiceDeck, opts: &Options) -> Result<f64> {
    let mut sim = simulator(deck, deck.transient_config()?, None)?;
    let nodes = output_nodes(&sim, opts)?;
    sample_decision(&mut sim, opts, nodes)
}

fn sample_decision(sim: &mut Simulator, opts: &Options, nodes: (Node, Node)) -> Result<f64> {
    sim.advance(opts.strobe)?;
    let v = difference(sim, nodes)?;
    if opts.stop > opts.strobe {
        sim.advance(opts.stop)?;
    }
    Ok(v)
}

#[derive(Debug)]
struct Peak {
    name: String,
    time: f64,
    lambda: f64,
    est_fc: f64,
}

fn profile(deck: &SpiceDeck, opts: &Options, at: f64, margin: f64) -> Result<Vec<Peak>> {
    let mut config = deck.transient_config()?;
    // Use equal-sized nominal steps to the sensitivity evaluation time.
    // Source breakpoints can still shorten individual steps.
    let half_steps = (at * 0.5 / config.max_step).ceil();
    let dt = at * 0.5 / half_steps;
    config.method = Method::BackwardEuler;
    config.adaptive = false;
    config.initial_step = dt;
    config.max_step = dt;
    // The last admissible center need not lie on the nominal grid. Ensure
    // adding the half-width back also passes the tape's endpoint check.
    let half = 0.5 * opts.width;
    let (mut last, remainder) = crate::measure::difference(at, half);
    if remainder < 0. {
        last = last.next_down();
    }
    let mut sim = simulator(deck, config, Some(last))?;
    let (p, n) = output_nodes(&sim, opts)?;
    let mut objective = vec![0.; sim.x.len()];
    if p != GROUND {
        objective[p.0] = 1.;
    }
    if n != GROUND {
        objective[n.0] = -1.;
    }
    let names: BTreeMap<_, _> = deck
        .elements()
        .iter()
        .flat_map(|e| &e.nodes)
        .filter_map(|s| sim.circuit.node(s).map(|node| (node, s)))
        .collect();
    let tape = AdjointTape::record(&mut sim, at)?;
    let mut heat = tape.backward(&objective)?;
    // backward reports V/C for a PWL hat spanning both adjacent intervals.
    // Backward Euler samples current only at the right endpoint, so its
    // injected charge is I * h for the step ending here. Convert before
    // ranking, or a short following step inflates the preceding peak.
    for step in &heat.steps {
        debug_assert_eq!(step.method, Method::BackwardEuler);
        let i = step.endpoint;
        let left = heat.samples[i - 1].time;
        let right = heat.samples[(i + 1).min(heat.samples.len() - 1)].time;
        let scale = 0.5 * (right - left) / step.h;
        for lambda in &mut heat.samples[i].lambda {
            *lambda *= scale;
        }
    }
    let mut peaks = Vec::new();
    for candidate in heat.top_node_peaks(
        &names.keys().copied().collect::<Vec<_>>(),
        opts.width,
        opts.k,
    )? {
        let est_fc = (margin / candidate.signed_lambda).abs() / FC;
        if !est_fc.is_finite() {
            return Err("non-finite predicted charge".into());
        }
        peaks.push(Peak {
            name: names[&candidate.node].clone(),
            time: candidate.t_inj,
            lambda: candidate.signed_lambda,
            est_fc,
        });
    }
    if peaks.is_empty() {
        return Err("no sensitive unclamped nodes can fit the requested pulse".into());
    }
    Ok(peaks)
}

impl Peak {
    fn source(&self, terminal: &str, width: f64, charge_fc: f64) -> String {
        let start = self.time - 0.5 * width;
        let initial = if start > 0. { "0 0 " } else { "" };
        // Positive I_upset flows out of the node. The adjoint convention is into it.
        format!(
            "I_upset {terminal} 0 PWL({initial}{start:.17e} 0 {:.17e} {:.17e} {:.17e} 0)",
            self.time,
            -2. * (charge_fc * FC) / width,
            self.time + 0.5 * width
        )
    }
}

// Keep an observed pass and failure along the same perturbation direction.
fn bracket(seed: f64, mut flips: impl FnMut(f64) -> Result<bool>) -> Result<(f64, f64)> {
    if flips(0.)? {
        return Err("the unperturbed replay already changes the decision".into());
    }
    let mut lo = 0.;
    let mut hi = if seed > 0. { seed } else { 1e-6 };
    for _ in 0..64 {
        if flips(hi)? {
            // Stop on relative bracket width even when the linear estimate
            // overshoots the actual transition by many orders of magnitude.
            while hi - lo > hi * 6e-8 {
                let mid = lo + (hi - lo) * 0.5;
                if mid == lo || mid == hi {
                    break;
                }
                if flips(mid)? {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            return Ok((lo, hi));
        }
        lo = hi;
        hi *= 2.;
        if !hi.is_finite() {
            break;
        }
    }
    Err("no decision flip bracketed along the selected perturbation".into())
}

struct Scratch(PathBuf);
impl Scratch {
    fn new() -> Result<Self> {
        Self::in_dir(&std::path::absolute(env::temp_dir())?)
    }

    fn in_dir(parent: &Path) -> Result<Self> {
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos();
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let id = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let path = parent.join(format!("zams-{}-{stamp}-{id}", std::process::id()));
        fs::create_dir(&path)?;
        Ok(Self(path.canonicalize()?))
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn ngspice47(dir: Option<&Path>) -> Result<PathBuf> {
    let binary = ngspice_binary(dir)?;
    let v = Command::new(&binary).arg("--version").output()?;
    if !v.status.success()
        || !String::from_utf8_lossy(&v.stdout)
            .split_whitespace()
            .any(|s| s == "ngspice-47")
    {
        return Err(format!("expected ngspice-47 at {}", binary.display()).into());
    }
    Ok(binary)
}

fn ng_readout(binary: &Path, dir: &Path, path: &Path, sample: &str) -> Result<f64> {
    Ok(ng_readouts(binary, dir, path, [sample])?[0])
}

fn ng_readouts<const N: usize>(
    binary: &Path,
    dir: &Path,
    path: &Path,
    samples: [&str; N],
) -> Result<[f64; N]> {
    let run = Command::new(binary)
        .current_dir(dir)
        .arg("-b")
        .arg(path.canonicalize()?)
        .output()
        .map_err(|e| format!("running {}: {e}", binary.display()))?;
    let log = String::from_utf8_lossy(&run.stdout);
    let failure = || {
        format!(
            "ngspice failed to measure {} in {} ({})\n{log}\n{}",
            samples.join(", "),
            path.display(),
            run.status,
            String::from_utf8_lossy(&run.stderr)
        )
    };
    if !run.status.success() {
        return Err(failure().into());
    }
    let mut values = [0.; N];
    for (value, sample) in values.iter_mut().zip(samples) {
        let (_, raw) = log
            .lines()
            .rev()
            .filter_map(|line| line.split_once('='))
            .find(|(key, _)| key.trim() == sample)
            .ok_or_else(&failure)?;
        *value = raw
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(&failure)?;
    }
    Ok(values)
}

// ngspice control lines use backslashes as escapes. Windows canonicalization
// also adds a verbatim prefix that belongs to the filesystem API.
fn ngspice_path(path: &Path) -> String {
    let path = path.to_string_lossy();
    if cfg!(windows) {
        ngspice_windows_path(&path)
    } else {
        path.into_owned()
    }
}

fn ngspice_windows_path(path: &str) -> String {
    if let Some(unc) = path.strip_prefix(r"\\?\UNC\") {
        return format!("//{}", unc.replace('\\', "/"));
    }
    path.strip_prefix(r"\\?\")
        .unwrap_or(path)
        .replace('\\', "/")
}

fn ngspice_binary(explicit: Option<&Path>) -> Result<PathBuf> {
    let bundled = env_compat::bundled_ngspice(&osdi_dir(explicit)?);
    if bundled.is_file() || explicit.is_some() || env_compat::OSDI_DIR.get().is_some() {
        return bundled
            .canonicalize()
            .map_err(|e| format!("ngspice {}: {e}", bundled.display()).into());
    }
    env::split_paths(&env::var_os("PATH").unwrap_or_default())
        .filter(|dir| dir.is_absolute())
        .map(|dir| env_compat::executable_path(dir.join("ngspice")))
        .find(|path| path.is_file())
        .ok_or_else(|| "cannot find ngspice in bundle or on PATH".into())
}

fn verify(opts: &Options, clean: &str, witness: &str, clean_bit: bool) -> Result<()> {
    let dir = Scratch::new()?;
    let binary = ngspice_binary(opts.osdi_dir.as_deref())?;
    let clean_path = dir.0.join("clean.sp");
    fs::write(&clean_path, clean)?;
    let witness_path = if let Some(path) = &opts.witness {
        path.clone()
    } else {
        let path = dir.0.join("witness.sp");
        fs::write(&path, witness)?;
        path
    };
    let a = ng_readout(&binary, &dir.0, &clean_path, "upset_sample")?;
    let b = ng_readout(&binary, &dir.0, &witness_path, "upset_sample")?;
    let bits = (a > opts.threshold, b > opts.threshold);
    println!(
        "ngspice   bit {} -> {}   vdiff {a:.9e} -> {b:.9e} V",
        u8::from(bits.0),
        u8::from(bits.1)
    );
    if bits != (clean_bit, !clean_bit) {
        return Err("ngspice clean/witness polarity disagrees with Zams".into());
    }
    Ok(())
}

struct Report {
    clean: f64,
    peaks: Vec<Peak>,
    miss: f64,
    hit: f64,
    witness: f64,
}

impl Report {
    fn json(&self, verified: Option<bool>) -> String {
        let best = &self.peaks[0];
        let rows: Vec<_> = self
            .peaks
            .iter()
            .enumerate()
            .map(|(i, peak)| {
                let rank = i + 1;
                let node = quoted(&peak.name);
                format!(
                    concat!(
                        "    {{\"rank\": {}, \"node\": {}, \"t_peak_s\": {:e}, ",
                        "\"lambda_v_per_c\": {:e}, \"predicted_q_est_fc\": {:e}}}"
                    ),
                    rank, node, peak.time, peak.lambda, peak.est_fc
                )
            })
            .collect();
        let verification = verified
            .map(|ok| format!(",\n  \"ngspice_verified\": {ok}"))
            .unwrap_or_default();
        format!(
            concat!(
                "{{{}\n  \"clean_vdiff\": {:e},\n",
                "  \"winner\": {{\"node\": {}, \"t_peak_s\": {:e}, ",
                "\"q_miss_fc\": {:e}, \"q_hit_fc\": {:e}, \"q_witness_fc\": {:e}}},\n",
                "  \"top_k\": [\n{}\n  ]{}\n}}\n"
            ),
            JSON_V1_PREFIX,
            self.clean,
            quoted(&best.name),
            best.time,
            self.miss,
            self.hit,
            self.witness,
            rows.join(",\n"),
            verification
        )
    }
}

fn upset(mut opts: Options) -> Result<()> {
    let cards = cards::Cards::load_with_line_meters(&opts.netlist, false, Some("tran"), false)?;
    let mut deck = Deck::load(&opts, &cards)?;
    let parsed = parse_spice_str(&deck.render(""), None)?;
    let mut sim = simulator(&parsed, parsed.transient_config()?, None)?;
    let nodes = resolve_vdiff(&sim, &parsed, &mut opts)?;
    deck.add_readout(&opts)?;
    let clean_deck = deck.render("");
    let clean = sample_decision(&mut sim, &opts, nodes)?;
    let at = opts.adjoint.unwrap_or(opts.strobe);
    let clean_bit = clean > opts.threshold;
    // Even when the sensitivity is sampled earlier, the charge must
    // overcome the clean margin at the decision strobe.
    let peaks = profile(&parsed, &opts, at, clean - opts.threshold)?;
    println!(
        "Decision {:.6} ps   adjoint {:.6} ps   clean vdiff {clean:.9e} V",
        opts.strobe / PS,
        at / PS
    );
    println!("Rank | Node           | t_peak (ps) | lambda (V/C) | est_Q (fC)");
    for (i, p) in peaks.iter().enumerate() {
        println!(
            "{:>4} | {:<14} | {:>11.5} | {:>12.5e} | {:.6e}",
            i + 1,
            p.name,
            p.time / PS,
            p.lambda,
            p.est_fc
        );
    }
    let best = &peaks[0];
    let direction = if clean_bit { -1. } else { 1. } * best.lambda.signum();
    let terminal = deck.injection_terminal(&cards, &parsed, &best.name)?;
    let trial_deck = |q| deck.render(&best.source(&terminal, opts.width, direction * q));
    let (miss, hit) = bracket(best.est_fc, |q| {
        let d = parse_spice_str(&trial_deck(q), None)?;
        Ok((readout(&d, &opts)? > opts.threshold) != clean_bit)
    })?;
    let witness = 1.05 * hit;
    let witness_deck = trial_deck(witness);
    let v = readout(&parse_spice_str(&witness_deck, None)?, &opts)?;
    if (v > opts.threshold) == clean_bit {
        return Err("1.05 times Q_hit failed witness replay".into());
    }
    println!("Q_miss {miss:.12} fC   Q_hit {hit:.12} fC   Q_witness {witness:.12} fC");
    println!(
        "Zams bit {} -> {}   vdiff {clean:.9e} -> {v:.9e} V",
        u8::from(clean_bit),
        u8::from(!clean_bit)
    );
    if let Some(path) = &opts.witness {
        fs::write(path, &witness_deck)?;
    }
    let verification = opts
        .verify
        .then(|| verify(&opts, &clean_deck, &witness_deck, clean_bit));
    if let Some(path) = &opts.json {
        let report = Report {
            clean,
            peaks,
            miss,
            hit,
            witness,
        };
        fs::write(path, report.json(verification.as_ref().map(|r| r.is_ok())))?;
    }
    verification.unwrap_or(Ok(()))
}

fn run() -> Result<()> {
    let args = env_compat::arguments()?;
    help::validate(&args)?;
    let mut args = args.into_iter();
    match args.next().as_deref() {
        // Private subprocess interface for the sibling zams-bench binary.
        Some("__bench-vacask") => {
            if args.as_slice().iter().any(|arg| arg.starts_with('-')) {
                return Err("expected benchmark deck and optional model paths".into());
            }
            if args.len() > 2 {
                return Err("unexpected argument after benchmark model".into());
            }
            vacask_deck::emit(&args.next().ok_or("missing deck")?, args.next())
        }
        Some("check") => check::run(args.collect()),
        Some("check-bin") => check_bin::run(args.collect()),
        Some("pdk") => pdk::run(args.collect()),
        Some("compile") => compile::run(args.collect()),
        Some("soa") => soa::run(args.collect()),
        Some(
            cmd @ ("hb" | "four" | "fft" | "dc" | "tf" | "xf" | "pz" | "ac" | "acmatch" | "dcmatch"
            | "hbmatch" | "tranmatch" | "stbmatch" | "sens" | "noise" | "stb" | "sp" | "rf"
            | "mc" | "op" | "gm-id"),
        ) => analysis::run(cmd, args.collect()),
        Some("multiverse") => multiverse::run(args.collect()),
        Some("forall" | "symbolic-x") => forall::run(args.collect()),
        Some("cosim") => cosim::run(args.collect()),
        Some("rerun") => rerun::run(args.collect()),
        Some("rescue") => rescue::run(args.collect()),
        Some("prove") => prove::run(args.collect()),
        Some("dbeta" | "synthesize") => dbeta::run(args.collect()),
        Some("margin") => margin::run(args.collect()),
        Some(cmd @ ("pss" | "pac" | "pnoise")) => periodic::run(cmd, args.collect()),
        Some("floquet") => floquet::run(args.collect()),
        Some("ledger") => ledger::run(args.collect()),
        Some("rc") => rc::run(args.collect()),
        Some("why") => why::run(args.collect()),
        Some("sim" | "tran") => sim::run(args.collect()),
        Some("wave") => wave::run(args.collect()),
        Some("zoom") => wave::zoom(args.collect()),
        Some("pvt") => pvt::run(args.collect()),
        Some("upset") => match parse(args)? {
            Some(opts) => upset(opts),
            None => {
                println!("{UPSET_HELP}");
                Ok(())
            }
        },
        None => Err("missing subcommand (see --help)".into()),
        Some("--version" | "-V") => {
            println!("zams {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        Some("--help" | "-h") => {
            println!("{}", help::usage());
            Ok(())
        }
        Some(cmd) => Err(help::unknown(cmd).into()),
    }
}

// A CLI process runs one command. Reserve stdout for the result writer
// before any worker can load a native model.
// OSDI display callbacks (and native stdio at process exit) then go to stderr.
#[cfg(unix)]
fn result_output() -> io::Result<std::fs::File> {
    use std::io::Write as _;
    use std::os::fd::{AsFd, AsRawFd};
    unsafe extern "C" {
        fn dup2(oldfd: i32, newfd: i32) -> i32;
    }
    let stdout = io::stdout();
    stdout.lock().flush()?;
    let result = stdout.as_fd().try_clone_to_owned()?;
    // SAFETY: both descriptors are live standard streams. dup2 atomically
    // replaces fd 1 while the owned duplicate keeps the result stream open.
    if unsafe { dup2(io::stderr().as_raw_fd(), stdout.as_raw_fd()) } == -1 {
        return Err(io::Error::last_os_error());
    }
    Ok(result.into())
}

#[cfg(not(unix))]
fn result_output() -> io::Result<io::Stdout> {
    Ok(io::stdout())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("zams: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ngspice_library_paths_preserve_native_filenames() {
        for (input, windows) in [
            (r"model kit\subdir/dev.osdi", "model kit/subdir/dev.osdi"),
            (r"C:\models\dev.osdi", "C:/models/dev.osdi"),
            (r"\\?\C:\models\dev.osdi", "C:/models/dev.osdi"),
            (r"\\host\share\dev.osdi", "//host/share/dev.osdi"),
            (r"\\?\UNC\host\share\dev.osdi", "//host/share/dev.osdi"),
        ] {
            assert_eq!(ngspice_windows_path(input), windows);
            let expected = if cfg!(windows) { windows } else { input };
            assert_eq!(ngspice_path(Path::new(input)), expected);
        }
    }

    #[test]
    fn cli_preserves_windows_paths_as_single_arguments() -> Result<()> {
        let netlist = r"C:\Design Files\回路.sp";
        let bundle = r"\\server\model kits\osdi";
        let report = r"\\?\D:\Run 1\result.json";
        let opts = parse(
            [
                "--netlist",
                netlist,
                "--vdiff",
                "out,gnd",
                "--strobe",
                "1e-9",
                "--osdi-dir",
                bundle,
                "--json-out",
                report,
            ]
            .map(String::from),
        )?
        .unwrap();
        assert_eq!(opts.netlist.as_os_str(), netlist);
        assert_eq!(opts.osdi_dir.unwrap().as_os_str(), bundle);
        assert_eq!(opts.json.unwrap().as_os_str(), report);
        Ok(())
    }

    #[test]
    fn multi_osdi_flags_preserve_order_and_reject_empty_paths() -> Result<()> {
        let parse =
            |args: &[&str]| parse_flags(args.iter().map(|s| s.to_string()), &["--osdi", "--probe"]);
        let flags = parse(&["--osdi", "z, a b", "--probe", "v(out)", "--osdi", "c,d"])?.unwrap();
        assert_eq!(flags["--osdi"], "z,a b,c,d");
        let drive = r"C:\Model Kit\a.osdi";
        let unc = r"\\host\share\b.osdi";
        let flags = parse(&["--osdi", drive, "--osdi", unc])?.unwrap();
        assert_eq!(flags["--osdi"], format!("{drive},{unc}"));
        for bad in [",a", "b,", "a, ,c", "a,,b"] {
            assert!(parse(&["--osdi", "first", "--osdi", bad]).is_err());
        }
        assert!(parse(&["--probe", "x", "--probe", "y"]).is_err());
        Ok(())
    }

    fn options(extra: &[&str]) -> Result<Options> {
        let args = [
            "--netlist",
            "a.sp",
            "--vdiff",
            "OUT,gnd",
            "--strobe",
            "1e-9",
        ];
        Ok(parse(args.iter().chain(extra).map(|s| s.to_string()))?.unwrap())
    }
    #[test]
    fn sar_decimal_edges_distinguish_adjacent_floats_at_every_width() {
        for bits in 1..=16 {
            let levels = 1u32 << bits;
            // Vref = levels * 100 uV. Decimal division can round down at
            // the boundary, but an epsilon would also promote next_down().
            let reference = f64::from(levels) / 10000.;
            for code in [1, levels / 2, levels - 1] {
                let edge = f64::from(code) / 10000.;
                assert_eq!(
                    ideal_sar_code(edge.next_down(), reference, bits),
                    (code - 1) as u16
                );
                assert_eq!(ideal_sar_code(edge, reference, bits), code as u16);
                assert_eq!(ideal_sar_code(edge.next_up(), reference, bits), code as u16);
            }
            assert_eq!(
                ideal_sar_code(reference, reference, bits),
                (levels - 1) as u16
            );
            assert_eq!(ideal_sar_code(f64::MIN_POSITIVE, reference, bits), 0);
        }
    }

    #[test]
    fn flags_and_defaults() {
        let o = options(&[]).unwrap();
        assert_eq!((&*o.p, &*o.n), ("out", "0"));
        assert_eq!(
            (o.strobe, o.stop, o.width, o.k, o.threshold),
            (1e-9, 1e-9, 20e-12, 5, 0.)
        );
        assert!(o.adjoint.is_none() && !o.verify);
        let o = options(&[
            "--verify-ngspice",
            "--adjoint-strobe",
            "4e-10",
            "--threshold",
            "-1.5",
            "--top-k",
            "2",
        ])
        .unwrap();
        assert!(o.verify);
        assert_eq!((o.adjoint, o.threshold, o.k), (Some(4e-10), -1.5, 2));
    }
    #[test]
    fn rejects_invalid_options() {
        for args in [
            &["--oops"][..],
            &["--pulse-width"],
            &["--tstop", "NaN"],
            &["--pulse-width", "0"],
            &["--top-k", "-2"],
            &["--top-k", "0"],
            &["--tstop", "1e-12"],
            &["--adjoint-strobe", "2e-9"],
            &["--threshold", "inf"],
            &["--strobe", "2"],
            &["--out-witness", "--verify-ngspice"],
        ] {
            assert!(options(args).is_err(), "{args:?}");
        }
        assert!(parse([]).is_err());
        assert!(parse(["-h"].map(String::from)).unwrap().is_none());
    }
    #[test]
    fn json_escaping_and_optional_verification() {
        assert_eq!(quoted("a\n\t\r\u{1}\"\\β"), r#""a\n\t\r\u0001\"\\β""#);
        let r = Report {
            clean: -1.,
            peaks: vec![Peak {
                name: "a\"b".into(),
                time: PS,
                lambda: -1e15,
                est_fc: 1.,
            }],
            miss: 0.99,
            hit: 1.,
            witness: 1.05,
        };
        assert!(r.json(Some(false)).contains("\"ngspice_verified\": false"));
        assert!(r.json(Some(true)).contains(r#""node": "a\"b""#));
        assert!(!r.json(None).contains("ngspice_verified"));
    }
}
