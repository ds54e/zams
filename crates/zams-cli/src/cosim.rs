//! Conservative event-driven and sampled pipe coupling of ordinary SV ports to the analog solver.
mod ac_stb;
mod adc;
mod backend;
use backend::Backend;
mod branch;
mod checkpoint;
mod dpi;
mod drift;
mod dtl;
#[cfg(all(test, unix))]
mod event_tests;
mod feedback;
mod filelist;
mod held;
pub(super) mod help;
mod ie_report;
mod incremental;
pub mod inproc;
mod io;
mod islands;
mod jitter;
use inproc::layout;
mod observe;
mod output;
mod pipe;
pub mod port_schema;
pub(crate) mod stim;
mod timing;
pub(crate) use islands::address;
mod map;
mod ports;
mod power;
mod profile;
mod project;
use project::{BackendId, HdlProject, InputBinding, Language};
use zams_cli::publish;
mod recording;
mod scalar;
use scalar::ScalarSink;
pub(crate) use scalar::{check_columns, qualified, scalar_matches};
mod controller;
pub(crate) mod rnm;
mod tick;
mod transcript;
mod vpi;
mod wire_batch;
use crate::{
    deck::{DeckPlan, LoadedDeck},
    digital::{
        drive_changes, open_sample, BoundaryRun, DigitalBackend, PeerEof, PeerOutput, PreparedSv,
        SV_FLAGS,
    },
    front::views::Config as ViewConfig,
    parse_flags_with_inputs, Result, Scratch,
};
use io::{PadActivity, Participant};
pub(crate) use map::Map;
use map::Port;
use output::new_output;
use profile::{Phase, Profile};
use rnm::Rnm;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    fs::{self, File},
    io::{BufWriter, Write},
    ops::RangeInclusive,
    path::{Path, PathBuf},
};
pub(crate) use tick::Tick;
use zams_api::*;
use zams_cli::{
    connect::{receiver, ConnectModuleBridge, LogicPin},
    oscillation::MAX_DELTAS,
    phase_counters::PhaseCounters,
    zwf,
};
use zams_solve::{fnv1a, AnalogSolverBridge, Logic, Node, SsL2e, FNV_OFFSET};
use zams_vams::connect::RailDrive;

const STEP_BUDGET: usize = 256;
const SV_TAG: &str = "ZAMS_COSIM";
const RUNNER_PREFIX: &str = "ZAMS_COSIM_RUNNER_";

#[derive(Debug)]
pub(crate) struct PeerStartError(String);

impl std::fmt::Display for PeerStartError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}
impl std::error::Error for PeerStartError {}

// seal_with_dense_groups charges four state vectors per dense span plus
// allocation and staging metadata. Include spare stage capacity and round
// the fixed charge up. Leave one endpoint span per island for OPEN.
fn dense_step_budget(dimensions: impl ExactSizeIterator<Item = usize>) -> Result<usize> {
    if dimensions.len() <= 1 {
        return Ok(STEP_BUDGET);
    }
    let mut remaining: usize = 64 * 1024 * 1024;
    let mut largest = 0;
    for dim in dimensions {
        let span = dim
            .saturating_mul(5 * size_of::<f64>())
            .saturating_add(1024);
        remaining = remaining.saturating_sub(span);
        largest = largest.max(span);
    }
    let steps = (remaining / largest).min(STEP_BUDGET);
    if steps == 0 {
        return Err(
            "multi-island dense recording cannot fit one step in the 64 MiB staging budget".into(),
        );
    }
    Ok(steps)
}

fn width(ports: &[Port]) -> usize {
    ports.iter().map(|port| port.nodes.len()).sum()
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Event,
    Sampled,
}

impl Mode {
    fn template(self) -> &'static str {
        match self {
            Self::Sampled => include_str!("cosim/harness.sv.in"),
            Self::Event => include_str!("cosim/event.sv.in"),
        }
    }
}

#[derive(Default)]
struct Connections {
    named: Vec<String>,
    bindings: String,
}

impl Connections {
    // Top ports use ordinary named associations. An analog leaf is already
    // instantiated by the design, so preserve its actuals and bind its formals.
    fn connect(&mut self, name: &str, signal: &str, drive: bool) {
        if !name.contains('.') {
            self.named.push(format!(".{name}({signal})"));
        } else if drive {
            writeln!(self.bindings, "assign {signal} = dut.{name};").unwrap();
        } else {
            writeln!(self.bindings, "assign dut.{name} = {signal};").unwrap();
        }
    }
}

enum RealPort {
    Input(usize),
    Output(usize),
}

impl RealPort {
    // The peer and event watcher always see binary64 words. Only the DUT
    // connection changes type. Use plain real variables here because Xezim
    // rejects wire real and Icarus cannot width-check a real with $bits.
    fn connect(
        self,
        name: Option<&str>,
        native: &BTreeSet<String>,
        connections: &mut Connections,
        decl: &mut String,
        checks: &mut String,
    ) -> String {
        let (role, index) = match self {
            Self::Input(i) => ("sense", i),
            Self::Output(i) => ("drive", i),
        };
        let bits = format!("real_{role}_{index}");
        match self {
            Self::Input(i) => writeln!(decl, "reg [63:0] {bits}, real_reply_{i};"),
            Self::Output(_) => writeln!(decl, "wire [63:0] {bits};"),
        }
        .unwrap();
        // norton_net inputs use the same reply words but connect via norton_host below.
        let Some(name) = name else { return bits };
        if !native.contains(name) {
            writeln!(
                checks,
                "if ($bits(dut.{name}) != 64) $fatal(1, \"width mismatch on port {name}\");"
            )
            .unwrap();
            connections.connect(name, &bits, matches!(self, Self::Output(_)));
            return bits;
        }
        let signal = format!("native_{role}_{index}");
        writeln!(decl, "real {signal};").unwrap();
        match self {
            // Xezim initializes a real to +0. On the first +0 sample,
            // change its sign bit and restore the exact word in the same
            // active process. Listeners wake once and see only the reply.
            Self::Input(_) => writeln!(
                decl,
                "`ifdef AMS_XEZIM
                always @({bits}) begin
                    if ($time == 0 && {bits} === 64'h0)
                        {signal} = $bitstoreal(64'h8000000000000000);
                    {signal} = $bitstoreal({bits});
                end
                `else
                assign {signal} = $bitstoreal({bits});
                `endif"
            ),
            Self::Output(_) => writeln!(decl, "assign {bits} = $realtobits({signal});"),
        }
        .unwrap();
        connections.connect(name, &signal, matches!(self, Self::Output(_)));
        bits
    }
}

impl Map {
    fn has_logic_bus(&self) -> bool {
        self.d2a.iter().chain(&self.a2d).any(|p| p.nodes.len() > 1)
    }

    fn logic_label(&self, port: &Port, bit: usize) -> String {
        // The protocol and node list are LSB first. A packed SV vector's
        // least significant bit is its right bound, in either direction.
        // Single-node bindings (including split pads declared [0:0])
        // retain their scalar names.
        if port.nodes.len() == 1 {
            return port.name.clone();
        }
        let bounds = self
            .design
            .get()
            .map_or(&self.fallback_ranges, |d| &d.ports.ranges);
        if let Some(&(left, right)) = bounds.get(&port.name) {
            let index = if left < right {
                right - bit as i128
            } else {
                right + bit as i128
            };
            format!("{}[{index}]", port.name)
        } else {
            format!("{}[{bit}]", port.name)
        }
    }

    fn peer_offer(&self, quantum: Tick) -> String {
        let logic = |ports: &[Port]| {
            ports
                .iter()
                .map(|p| format!("{}:{}", p.name, p.nodes.len()))
                .collect::<Vec<_>>()
        };
        let mut inputs = logic(&self.a2d);
        inputs.extend(self.host.iter().map(|p| p.spec()));
        inputs.extend(self.a2d_real.iter().map(|s| format!("{}:real", s.port)));
        let mut outputs = logic(&self.d2a);
        for d in &self.d2a_real {
            match &d.source {
                map::Source::Ee { names, cap, .. } => {
                    outputs.push(format!("{}:ee={:016x}", names.join(","), cap.to_bits()))
                }
                map::Source::Norton { g_port, j_port } => {
                    outputs.push(format!("{g_port},{j_port}:norton_net"))
                }
                source => outputs.extend(source.ports().map(|name| format!("{name}:real"))),
            }
        }
        if let Some(adc) = &self.capture {
            outputs.extend([
                format!("{}:1", adc.strobe),
                format!("{}:{}", adc.code, self.adc_width),
            ]);
        }
        let offer = if self.multi_island {
            layout::offer_with_islands(quantum.fs(), !self.io.is_empty(), &inputs, &outputs, true)
        } else {
            layout::offer(quantum.fs(), !self.io.is_empty(), &inputs, &outputs)
        };
        layout::extensions(offer, &self.observe_paths(), false)
    }
}
fn layout_digest(offer: &str) -> String {
    use zams_cli::pdk_install::{hex, sha256_bytes};
    hex(&sha256_bytes(offer.as_bytes()))
}

// Exercise the real nettype and resolution function once, without the DUT.
fn check_native_udn(backend: &DigitalBackend, dir: &Scratch) -> Result<()> {
    let package = dir.0.join("zams_norton_pkg.sv");
    let scratch = Scratch::new()?;
    let probe = scratch.0.join("norton_probe.sv");
    fs::write(&probe, include_str!("cosim/norton_probe.sv"))?;
    let runner = backend.prepare(scratch, "zams_norton_probe", &[&package, &probe], None)?;
    let output = runner.command(dir, true)?.output()?;
    if !output.status.success()
        || !String::from_utf8_lossy(&output.stdout)
            .lines()
            .any(|line| line == "zams-norton ok")
    {
        return Err(format!(
            "COSIM-UDN-BACKEND: norton_net resolution probe failed ({}): {}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    Ok(())
}

fn harness(
    map: &Map,
    top: &str,
    real: &BTreeSet<String>,
    stop: SvTick,
    template: &str,
    quantum: Tick,
    period: u64,
) -> String {
    let mut connections = Connections::default();
    if let Some(design) = map.design.get() {
        for (port, binding) in &design.project.bindings.0 {
            match binding {
                InputBinding::Open => connections.connect(port, "", false),
                InputBinding::Tie(value) => connections.connect(port, value, false),
                InputBinding::UseDefault | InputBinding::Connect => (),
            }
        }
    }
    let mut checks = String::new();
    for (ports, bus, drive) in [(&map.d2a, "drives", true), (&map.a2d, "senses", false)] {
        let mut offset = 0;
        for port in ports {
            let n = port.nodes.len();
            connections.connect(
                &port.name,
                &format!("{bus}[{}:{offset}]", offset + n - 1),
                drive,
            );
            writeln!(
                checks,
                "if ($bits(dut.{0}) != {n}) $fatal(1, \"width mismatch on port {0}\");",
                port.name
            )
            .unwrap();
            offset += n;
        }
    }
    let d = width(&map.d2a);
    map.connect_host(&mut connections, &mut checks);
    let a = map.input_width();
    let mut decl = String::new();
    // Validate every four-state power token before publishing it.
    let sense_read = if a != 0
        && template.contains("@SENSE_READ@")
        && map.power_domains.iter().any(|d| d.requires_four_state())
    {
        writeln!(decl, "reg [{}:0] sense_text; integer sense_i;", a * 8 - 1).unwrap();
        r#"if ($fscanf(stdin_fd, "%s@READ_FORMAT@", sense_text@READ_ARGS@) != @READ_COUNT@)
                $fatal(1, "cosim sense pipe closed");
            for (sense_i = 0; sense_i <= @SENSE_MSB@; sense_i = sense_i + 1)
                case (sense_text[8*sense_i +: 8])
                    "0": reply[sense_i] = 1'b0;
                    "1": reply[sense_i] = 1'b1;
                    "x": reply[sense_i] = 1'bx;
                    "z": reply[sense_i] = 1'bz;
                    default: $fatal(1, "invalid four-state sense");
                endcase"#
    } else {
        r#"if ($fscanf(stdin_fd, "%b@READ_FORMAT@", reply@READ_ARGS@) != @READ_COUNT@)
                $fatal(1, "cosim sense pipe closed");"#
    };
    let mut drive_args = String::new();
    let mut watched_signals = Vec::new();
    let mut read_args = String::new();
    let mut deliver = String::new();
    if map.portable_udn() {
        decl.push_str(
            "wire [63:0] canary_g, canary_j, cup, cdn, cc;
            __zams_ee_resolve #(2) charge_check({zams_norton_pkg::ee_supply(1,0.25,2.0,0.25),zams_norton_pkg::ee_abs(0,2.0,0.0,0.5)},cup,cdn,,,cc);
            __zams_norton_resolve #(6) canary({
                zams_norton_pkg::norton_thv(1, 2.0, 4.0),
                zams_norton_pkg::norton_thv(0, 1.0, 0.0),
                zams_norton_pkg::norton_isrc(1, -0.5),
                zams_norton_pkg::norton_isrc(1, 1e-12),
                zams_norton_pkg::norton_isrc(1, 1e16),
                zams_norton_pkg::norton_isrc(1, -1e16)}, canary_g, canary_j);\n",
        );
        checks
            .push_str("#0; if (cup !== $realtobits(0.125) || cdn !== $realtobits(0.375) || cc !== $realtobits(0.75) || canary_g !== $realtobits(0.25) || canary_j !== $realtobits(1e-12))");
        checks.push_str(
            r#"
                $fatal(1, "COSIM-UDN-BACKEND: norton_net resolution failed");
        "#,
        );
    } else if map.udn != 0 {
        decl.push_str("import zams_norton_pkg::*;\n");
        // Native resolution was checked separately. Keep the startup delta
        // and the same readiness frame before the first exchange.
        checks.push_str("#0;\n");
    }
    if map.udn != 0 {
        checks.push_str(
            r#"
            `ifndef ZAMS_VPI
            $display("\nZAMS_COSIM_UDN_V4");
            `endif
        "#,
        );
    }
    for (i, name) in map.packed_drives().enumerate() {
        let wire =
            RealPort::Output(i).connect(Some(name), real, &mut connections, &mut decl, &mut checks);
        write!(drive_args, ", {wire}").unwrap();
        watched_signals.push(wire);
    }
    for i in 0..map.a2d_real.len() {
        let name = map.packed_senses().get(i).map(|p| p.port.as_str());
        let sense =
            RealPort::Input(i).connect(name, real, &mut connections, &mut decl, &mut checks);
        write!(read_args, ", real_reply_{i}").unwrap();
        writeln!(deliver, "{sense} = real_reply_{i};").unwrap();
    }
    for (k, port) in map.udn_ports().iter().enumerate() {
        let i = map.packed_senses().len() + k;
        let ee = matches!(
            map.d2a_real[map.d2a_real.len() - map.udn + k].source,
            map::Source::Ee { .. }
        );
        let fields: &[&str] = if ee {
            &["up", "down", "G", "J", "C"]
        } else {
            &["G", "J"]
        };
        if map.portable_udn() {
            let (base, index) = port
                .port
                .split_once('[')
                .map_or((port.port.as_str(), "0"), |(base, index)| {
                    (base, index.trim_end_matches(']'))
                });
            let pin = format!("__zams_norton_{base}_{index}");
            connections.named.push(format!(".{pin}_v(real_sense_{i})"));
            for field in fields {
                let field = field.to_ascii_lowercase();
                let wire = format!("real_drive_{}", watched_signals.len());
                writeln!(decl, "wire [63:0] {wire};").unwrap();
                connections.named.push(format!(".{pin}_{field}({wire})"));
                write!(drive_args, ", {wire}").unwrap();
                watched_signals.push(wire);
            }
            continue;
        }
        let pad = if let Some((base, element)) = port.port.split_once('[') {
            let index = element.trim_end_matches(']');
            connections
                .named
                .push(format!(".__zams_{base}_{index}(real_sense_{i})"));
            format!("dut.{}", port.port)
        } else {
            let pad = format!("ee_pad_{k}");
            let ty = if ee { "EEnet" } else { "norton_net" };
            connections.named.push(format!(".{}({pad})", port.port));
            writeln!(
                decl,
                "{ty} {pad}; assign {pad} = norton_host($bitstoreal(real_sense_{i}));"
            )
            .unwrap();
            pad
        };
        // Poison the settled wire sample on a malformed contribution, missing
        // host or duplicate host. Avoid reporting transient initialization Xs.
        for field in fields {
            let wire = format!("real_drive_{}", watched_signals.len());
            writeln!(decl, "wire [63:0] {wire} = ({pad}.role === NORTON_HOST) ? $realtobits({pad}.{field}) : 64'h7ff8000000000000;").unwrap();
            write!(drive_args, ", {wire}").unwrap();
            watched_signals.push(wire);
        }
    }
    let real_count = watched_signals.len();
    let mut adc_args = String::new();
    if let Some(adc) = &map.capture {
        writeln!(decl, "wire adc_strobe = dut.{};", adc.strobe).unwrap();
        writeln!(
            checks,
            "if ($bits(dut.{}) != 1) $fatal(1, \"ADC strobe must be one bit\");",
            adc.strobe
        )
        .unwrap();
        writeln!(checks, "if ($bits(dut.{0}) < 1 || $bits(dut.{0}) > 53) $fatal(1, \"ADC code must be 1..53 bits\");", adc.code).unwrap();
        write!(adc_args, ", adc_strobe, dut.{}", adc.code).unwrap();
        watched_signals.push("adc_strobe".into());
    }
    let watched_width = d.max(1) + 64 * real_count + usize::from(map.capture.is_some());
    let watch = if watched_signals.is_empty() {
        "drives"
    } else {
        watched_signals.push("drives".into());
        writeln!(
            decl,
            "wire [{}:0] watched = {{{}}};",
            watched_width - 1,
            watched_signals.join(", ")
        )
        .unwrap();
        "watched"
    };
    let split_only = |sv| if map.io.is_empty() { "" } else { sv };
    let early_real = map.design.get().is_some_and(|d| d.early_real);
    template
        .replace("@OBSERVER@", &map.observer(real))
        .replace(
            "@OBS_FLUSH@",
            if map.rtl.is_empty() {
                ""
            } else {
                "obs_flush(tick);"
            },
        )
        .replace(
            "@OBS_DPI@",
            if map.rtl.is_empty() {
                ""
            } else {
                "obs_flush(zams_tick($time));"
            },
        )
        .replace(
            "@OPEN_DELAY@",
            if early_real {
                "if (tick != 0) #0;"
            } else {
                "#0;"
            },
        )
        .replace("@EARLY_REAL@", if early_real { "1" } else { "0" })
        .replace(
            "@DPI_BEFORE@",
            split_only("before_reply = drives; pre_nba = ~pre_nba;"),
        )
        .replace(
            "@DPI_AFTER@",
            split_only("always @(pre_nba) after_reply <= drives;"),
        )
        .replace(
            "@PRE_DECL@",
            split_only("reg [@DRIVE_MSB@:0] before_reply, after_reply; reg pre_nba = 0;"),
        )
        // Preserve the split-pad reply's position after the first NBA pass.
        // Later independent NBAs can still change the postponed drive sample.
        .replace(
            "@PRE_CAPTURE@",
            split_only("pre_nba <= ~pre_nba; @(pre_nba); #0; before_reply = drives;"),
        )
        // Keep the peer in this time slot for another NBA pass so DUT processes
        // awakened by the reply run before the harness advances to read its ACK.
        .replace(
            "@POST_CAPTURE@",
            split_only("#0; after_reply = drives; pre_nba <= ~pre_nba; @(pre_nba);"),
        )
        .replace("@CAPTURE_FORMAT@", split_only(" %b %b"))
        .replace("@CAPTURE_ARGS@", split_only(", before_reply, after_reply"))
        .replace("@REAL_DECL@", &decl)
        .replace("@WATCH@", watch)
        .replace("@WATCH_MSB@", &(watched_width - 1).to_string())
        .replace("@REAL_FORMAT@", &" %016x".repeat(real_count))
        .replace("@REAL_ARGS@", &drive_args)
        .replace(
            "@ADC_FORMAT@",
            if map.capture.is_some() { " %b %b" } else { "" },
        )
        .replace("@ADC_ARGS@", &adc_args)
        .replace("@SENSE_READ@", sense_read)
        .replace("@READ_FORMAT@", &" %h".repeat(map.a2d_real.len()))
        .replace("@READ_ARGS@", &read_args)
        .replace("@READ_COUNT@", &(1 + map.a2d_real.len()).to_string())
        // Let $bitstoreal settle before a same-tick logic edge wakes the DUT.
        .replace(
            "@REAL_SETTLE@",
            if !deliver.is_empty() && a != 0 {
                "#0;"
            } else {
                ""
            },
        )
        .replace("@REAL_DELIVER@", &deliver)
        .replace("@TOP@", top)
        .replace("@CONNECTIONS@", &connections.named.join(", "))
        .replace("@BINDINGS@", &connections.bindings)
        .replace("@CHECK_WIDTHS@", &checks)
        .replace("@DRIVE_MSB@", &d.saturating_sub(1).to_string())
        .replace("@SENSE_MSB@", &a.saturating_sub(1).to_string())
        .replace("@DRIVES@", if d == 0 { "1'b0" } else { "drives" })
        .replace("@OFFER@", &map.peer_offer(quantum))
        .replace("@DIGEST@", &layout_digest(&map.peer_offer(quantum)))
        .replace("@QUANTUM_FS@", &quantum.fs().to_string())
        .replace("@MAX_DELTAS@", &MAX_DELTAS.to_string())
        .replace("@STOP@", &stop.0.to_string())
        .replace("@PERIOD@", &period.to_string())
}

fn digit(bit: Logic) -> char {
    match bit {
        Logic::Low => '0',
        Logic::High => '1',
        Logic::X => 'x',
        Logic::Z => 'z',
    }
}

// Errors from building a sampled circuit or initializing its operating point.
#[derive(Debug)]
pub(crate) struct TrialCircuitError(String);

impl std::fmt::Display for TrialCircuitError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}
impl std::error::Error for TrialCircuitError {}

impl TrialCircuitError {
    // Simulator initialization also validates the step controller and device
    // noise capabilities. Propagate those errors from the nominal preflight.
    pub(crate) fn numerical(&self) -> bool {
        [
            "singular",
            "operating point",
            "did not settle",
            "behavioral resistance",
            "non-finite matrix",
            "non-finite CSC residual",
        ]
        .iter()
        .any(|msg| self.0.contains(msg))
    }
}

// Zero scale disables the solver's noise clock. Preserve the same cell
// boundaries for explicit quiet runs and the jitter companion. A pulse
// works unless the deck has its own corners near a cell boundary.
fn quiet_clock(
    deck: &LoadedDeck,
    cell: f64,
    stop: SvTick,
    quantum: Tick,
) -> Result<zams_solve::Source> {
    use zams_solve::{PulseWaveform, Source};

    let end = stop.0 as f64 * quantum.seconds();
    let circuit = deck.base_builder(&deck.base, None)?.build()?;
    // A pulse and a clock edge can differ by a few ulps yet project to
    // one bridge timestamp. Let the real source own such corners. Only
    // materialize the cell grid if we actually have to omit an edge.
    let resolution = quantum.seconds() / ONE_TICK as f64;
    let cells = (end / cell).ceil() as u64;
    let mark = |index: u64| (index as f64 * cell, 0.);
    let mut marks = Vec::new();
    let mut start = 0;
    let mut corner = circuit.next_break(0.);
    for index in 1..=cells {
        if corner.is_none() {
            break;
        }
        let time = mark(index).0;
        let tolerance = (8. * f64::EPSILON * time).max(resolution);
        if corner.is_some_and(|t| t < time - tolerance) {
            corner = circuit.next_break(time - tolerance);
        }
        if corner.is_some_and(|t| t <= time + tolerance) {
            marks.extend((start..index).map(mark));
            start = index + 1;
        }
    }
    if start > 0 {
        marks.extend((start..=cells).map(mark));
        return Ok(Source::Pwl(marks));
    }
    Ok(Source::Pulse(PulseWaveform {
        lo: 0.,
        hi: 0.,
        delay: 0.,
        rise: cell,
        width: 0.,
        fall: cell,
        period: 2. * cell,
    }))
}

struct Circuit<'a> {
    island_report: Vec<u8>,
    capture: bool,
    observe_sha256: String,
    recording: bool,
    scalars: ScalarSink<'a>,
    ac_stb: Option<Box<ac_stb::Snapshots>>,
    power: power::Monitor,
    rnm: Rnm,
    bridge: ConnectModuleBridge,
    resistances: Vec<crate::devices::resistance::Resistances>,
    producers: Vec<u32>,
    named_islands: bool,
    workers: usize,
    step_budget: usize,
    reservation_ticks: u64,
    slot_groups: Vec<usize>,
    cross_island_rollbacks: u64,
    noisy: bool,
    wave_start: recording::Start,
    wave_temperatures: Vec<(String, f64)>,
    voltages: Vec<(String, (usize, [Node; 2]))>,
    labels: Vec<String>,
    transfers: Vec<map::Transfer>,
    drives: Vec<Option<Logic>>,
    senses: Vec<Logic>,
    host: stim::Host,
    io: Vec<Participant>,
    pad_count: usize,
    quantum: Tick,
    detector: feedback::Detector,
    feedback_gap: RangeInclusive<u64>,
    generation: u64,
    sealed: SvTick,
}

impl<'a> Circuit<'a> {
    fn new(
        mut decks: Vec<(&str, &'a LoadedDeck, zams_solve::Config)>,
        map: &Map,
        stop: SvTick,
        mode: Mode,
        quantum: Tick,
        named_islands: bool,
        flags: &Flags,
    ) -> Result<Self> {
        let mut island_report = Vec::new();
        let wave_start = recording::Start::new(decks.iter().map(|(_, deck, _)| *deck), quantum)?;
        let wave_temperatures = recording::temperatures(&decks)?;
        let mut groups = decks
            .iter()
            .enumerate()
            .map(|(i, (name, deck, _))| islands::Island::new(name, deck, map, i.try_into()?))
            .collect::<Result<Vec<_>>>()?;
        let mut labels = Vec::new();
        let mut pads = Vec::new();
        let mut parameters = Vec::new();
        let mut transfers = Vec::new();
        let mut loads = BTreeMap::new();
        let n = width(&map.d2a);
        let mut receivers = rnm::Receivers::new();
        for islands::Pin {
            group,
            local,
            bit,
            port,
            dd,
            ss,
        } in islands::pins(&mut groups, map)?
        {
            let differential = if let Some((name, low, high)) = &port.differential {
                Some(zams_solve::Threshold::Differential {
                    reference: islands::local_node(&mut groups, group, name)?,
                    low: *low,
                    high: *high,
                })
            } else {
                None
            };
            let pad = groups[group].observe(local)?;
            // pins() orders the drive bits before all logic receivers.
            if pads.len() >= n && map.udn != 0 {
                receivers.entry((group, pad)).or_default().push(&port.name);
                if let Some(zams_solve::Threshold::Differential { reference, .. }) = differential {
                    receivers
                        .entry((group, reference))
                        .or_default()
                        .push(&port.name);
                }
            }
            let load = port.load();
            if (load.cap.is_some() || load.up.is_some() || load.down.is_some())
                && loads.insert((group, pad), (dd, ss, load)).is_some()
            {
                return Err(
                    format!("duplicate map load owner for pad {:?}", port.nodes[bit]).into(),
                );
            }
            pads.push((group, pad));
            transfers.push(port.electrical.transfer);
            parameters.push((&port.electrical, dd, ss, differential));
            labels.push(map.logic_label(port, bit));
        }
        let mut voltages = Vec::new();
        for label in &map.probes {
            let (p, n) = crate::deck::voltage_terminals(label)?;
            if let Some(n) = n {
                let (group, pair) = islands::voltage_pair(&groups, label, (p, Some(n)))?;
                groups[group].couplings.push(pair);
                voltages.push((format!("{p},{n}"), (group, pair)));
            } else {
                islands::observe(&mut groups, p, None)?;
            }
        }
        let (rnm, real_ports) = Rnm::build(map, &mut groups, labels.len(), receivers)?;
        for ((group, pad), (dd, ss, load)) in loads {
            let b = &mut groups[group].builder;
            if let Some(c) = load.cap.filter(|&c| c > 0.) {
                b.capacitor(pad, ss, c);
            }
            if let Some(r) = load.up {
                b.resistor(pad, dd, r);
            }
            if let Some(r) = load.down {
                b.resistor(pad, ss, r);
            }
        }
        let simple = n - 2 * map.io.len();
        let first_sense = pads.len() - n - map.io.len();
        let mut watched_nodes = BTreeMap::new();
        let mut io = Vec::new();
        for (i, &model) in map.io.iter().enumerate() {
            let out = simple + 2 * i;
            let next = watched_nodes.len();
            let pad = *watched_nodes.entry(pads[out]).or_insert(next);
            io.push(Participant::new(model, out, pad, first_sense + i));
        }
        let is_oe = |slot: usize| (simple..n).contains(&slot) && (slot - simple) % 2 == 1;
        let mut pins = Vec::new();
        let mut domains = vec![BTreeMap::new(); groups.len()];
        for (slot, &(group, pad)) in pads[..n].iter().enumerate() {
            if is_oe(slot) {
                continue; // OE controls the preceding output's driver.
            }
            if groups[group].rails.contains(&pad) {
                return Err("d2a cannot drive ground or a supply rail".into());
            }
            let (electrical, dd, ss, _) = parameters[slot];
            let e = &electrical.ie;
            let mut driver = SsL2e::new(dd, pad, ss, e.model.rhi, Coupling::Pin4);
            let domains = &mut domains[group];
            let next = domains.len();
            driver.domain = (*domains.entry((dd, ss)).or_insert(next)).try_into()?;
            driver.trise = (e.rise != 0.).then_some(e.rise);
            driver.tfall = (e.fall != 0.).then_some(e.fall);
            if e.rise > 0. && e.model.rz.is_finite() {
                // On an unloaded pad the rising conductance matches the
                // release leakage after only tr * Rhi / Rz. Allow LTE
                // cutbacks on that scale, down to one bridge time unit.
                let config = &mut decks[group].2;
                let scale = e.rise * (e.model.rhi / e.model.rz);
                let resolution = quantum.seconds() / ONE_TICK as f64;
                config.min_step = config.min_step.min((scale * config.rtol).max(resolution));
            }
            pins.push((
                group,
                slot,
                LogicPin::insert(
                    &mut groups[group].builder,
                    e.model,
                    driver,
                    RailDrive::Released,
                ),
            ));
        }
        for (i, &(group, pad)) in pads[n..].iter().enumerate() {
            let slot = n + i;
            let id = AmsDriverHandle {
                net: AmsSignalId(slot),
                ordinal: 0,
            };
            let (electrical, dd, ss, differential) = parameters[slot];
            let e = &electrical.ie;
            let mut guard = receiver(
                e.model,
                [dd, pad, ss],
                group.try_into()?,
                slot.try_into()?,
                id,
            );
            if let Some(threshold) = differential {
                guard.threshold = threshold;
            } else if electrical.strict_thresholds {
                // The guard compares pad minus trip voltage against ±epsilon_g.
                // The smallest positive f64 excludes only zero, even on live rails.
                guard.epsilon_g = 0.0_f64.next_up();
            }
            guard.policy = e.policy;
            guard.tx = e.tx;
            guard.tx_x = e.tx_x;
            guard.min_span = e.min_span;
            groups[group].guards.push(guard);
        }
        let host = stim::Host::new(map, &mut labels);
        let mut power = power::Monitor::bind(map, &groups, &labels, &pads, |s| parameters[s].1)
            .map_err(crate::outcome::input)?;
        let mut scalars = ScalarSink {
            // Raw trial rows preserve the four-state codes. Numeric reductions
            // must exclude X and Z from samples and limit checks.
            numeric_logic: flags.contains_key("--campaign")
                || flags.contains_key("--spec")
                || flags.get("--report").is_some_and(|mode| mode == "summary"),
            max_steps: vec![0.; groups.len()],
            timing: map
                .timing
                .iter()
                .map(|req| {
                    timing::Check::bind(req, quantum, |name| {
                        let slot = labels[..pads.len()]
                            .iter()
                            .position(|label| label == name)
                            .ok_or_else(|| format!("unknown timing check port {name:?}"))?;
                        let (group, pad) = pads[slot];
                        let (electrical, dd, ss, differential) = parameters[slot];
                        let e = &electrical.ie;
                        let (reference, rail, levels) = match differential {
                            Some(zams_solve::Threshold::Differential {
                                reference,
                                low,
                                high,
                            }) => (reference, None, [low, high]),
                            _ => (ss, Some(dd), [e.model.low_ratio, e.model.high_ratio]),
                        };
                        Ok(timing::Pin {
                            wire_only: is_oe(slot),
                            receiver: slot >= n,
                            transfer: transfers[slot],
                            group,
                            pad,
                            slot,
                            reference,
                            rail,
                            levels,
                        })
                    })
                })
                .collect::<Result<_>>()?,
            aperture_energy: map.adc_fom().then(adc::Energy::default),
            jitter: map
                .jitter
                .as_ref()
                .map(|j| jitter::Meter::bind(j, &groups, quantum, stop))
                .transpose()?,
            adc: map.adc.as_ref().map(adc::Aperture::new),
            probes: scalar::bind(flags.get("--probe"), &groups, &labels, &rnm)?,
            groups: Vec::new(),
            projections: Vec::new(),
            modulation_jumps: Vec::new(),
            four: Vec::new(),
        };
        let mut ac_stb = ac_stb::bind(flags, &mut groups, &scalars, map, stop, mode, quantum)?;
        if mode == Mode::Event {
            // Snapshots bind one drive-only Norton slot immediately after the wire ports.
            let first_guard = pads.len() + real_ports.len() + usize::from(ac_stb.is_some());
            power.watch_rails(&mut groups, first_guard)?;
        }
        let mut resistances = Vec::new();
        let mut senses = vec![Logic::X; pads.len() - n];
        let mut solver: Option<AnalogSolverBridge> = None;
        let mut noisy = false;
        // The checkpoint identity has already captured the host budget.
        let total = decks.first().map_or(1, |d| d.2.osdi_workers);
        let lanes = if named_islands {
            groups.len().min(total).max(1)
        } else {
            1
        };
        let mut prepared = Vec::with_capacity(groups.len());
        for (i, (mut group, (_, deck, mut config))) in groups.into_iter().zip(decks).enumerate() {
            config.osdi_workers /= lanes;
            for (name, pair) in group.observe_deck()? {
                voltages.push((name, (i, pair)));
            }
            let report_rows = flags
                .contains_key("--islands")
                .then(|| group.probes().collect::<Vec<_>>());
            voltages.extend(group.columns(i));
            // The bridge locates guard crossings on each dense step. Give it
            // the incoming limit too, so the chord ending at a carrier jump
            // cannot extend back into the quiet interval.
            let jumps = crate::measure::modulation_jumps(deck)?;
            if !jumps.is_empty() {
                group.builder.current(
                    zams_solve::GROUND,
                    zams_solve::GROUND,
                    zams_solve::Source::Pwl(jumps.iter().map(|td| (td.next_down(), 0.)).collect()),
                );
            }
            scalars.modulation_jumps.push(jumps);
            if let Some(fmax) = config.noise_fmax.filter(|_| config.noise_scale == 0.) {
                let cell = 0.5 / fmax;
                if cell < stop.0 as f64 * quantum.seconds() {
                    group.builder.current(
                        zams_solve::GROUND,
                        zams_solve::GROUND,
                        quiet_clock(deck, cell, stop, quantum)?,
                    );
                }
            }
            let mut circuit = group
                .builder
                .build()
                .map_err(|e| TrialCircuitError(e.to_string()))?;
            scalars.groups.push(
                crate::measure::start_deck(deck, "tran", &circuit)
                    .map_err(|e| TrialCircuitError(e.to_string()))?,
            );
            scalars.four.push(crate::sim::configure_measurements(
                deck,
                &circuit,
                quantum.measure_seconds(PhysTime::at(stop)),
                &mut config,
            )?);
            for (drive, &(owner, id)) in map
                .d2a_real
                .iter()
                .flat_map(|d| {
                    std::iter::repeat_n(
                        d,
                        if matches!(d.source, map::Source::Ee { .. }) {
                            3
                        } else {
                            1
                        },
                    )
                })
                .zip(&real_ports[map.a2d_real.len()..])
            {
                if owner == i {
                    if let Some((dc_g, dc_j)) = drive.dc {
                        AnalogSolverBridge::register_dc_drive(
                            &mut circuit,
                            id,
                            zams_solve::DcDrive::Norton { dc_g, dc_j },
                        )?;
                    }
                }
            }
            // A real port's initial Norton stamp may close the only DC path.
            deck.validate_feedback_dc(&mut circuit, 0.)
                .map_err(|e| TrialCircuitError(e.to_string()))?;
            if let Some(rows) = report_rows {
                let pairs: Vec<_> = scalars.groups[i]
                    .iter()
                    .flat_map(crate::measure::Reading::probe_pairs)
                    .chain(scalars.four[i].iter().map(crate::four::Reading::probe_pair))
                    .chain(scalars.probes.iter().filter_map(|(_, probe)| match probe {
                        scalar::Probe::Voltage(owner, pair) if *owner == i => Some(*pair),
                        _ => None,
                    }))
                    .chain(group.couplings)
                    .chain(scalars.timing.iter().filter_map(|check| check.pair(i)))
                    .chain(
                        scalars
                            .jitter
                            .iter()
                            .filter(|m| m.group == i)
                            .map(|m| m.nodes),
                    )
                    .collect();
                islands::report(
                    group.name,
                    &circuit,
                    deck,
                    rows,
                    &group.guards,
                    &pairs,
                    &mut island_report,
                )?;
            }
            if named_islands && circuit.traits().osdi && circuit.initial().len() > 32 {
                // Native sparse assembly can depend on a previously populated LU
                // cache. Use the rail-bordered solve at every stage, including
                // the first after a disk restore with fresh numerical scratch.
                let rail = group
                    .rails
                    .iter()
                    .find(|&&n| n != zams_solve::GROUND)
                    .map_or(0, |n| n.0);
                config.backend = zams_solve::linear::Backend::Schur {
                    border: vec![rail],
                    num_workers: config.osdi_workers,
                };
            }
            noisy |= config.noise_fmax.is_some();
            deck.validate_noise_config(&circuit, &config)?;
            let checks = deck.resistances(&circuit)?;
            prepared.push((deck, circuit, config, group.guards, checks));
        }
        // Bind every island's measurements before a numerical failure on one
        // die can interrupt initialization of the remaining groups.
        for (i, (deck, circuit, config, guards, checks)) in prepared.into_iter().enumerate() {
            let mut sim = checks.start(circuit, config, guards).map_err(|err| {
                let detail = err.to_string();
                if detail.contains("singular") || detail.contains("operating point") {
                    let nodes: Vec<_> = map.d2a_real.iter().flat_map(|d|std::iter::repeat_n(d,if matches!(d.source,map::Source::Ee{..}){3}else{1})).zip(&real_ports[map.a2d_real.len()..])
                        .filter(|(drive, (owner, _))| *owner == i && drive.dc.is_none_or(|(g, _)| g == 0.))
                        .map(|(drive, _)| drive.node.as_str()).collect();
                    if !nodes.is_empty() {
                        return TrialCircuitError(format!("{err}. COSIM-FLOATING-DC-NODE: check {nodes:?} for a floating DC node. \
                            Supply a DC path or configure dc_v or dc_g/dc_j with positive conductance."));
                    }
                }
                TrialCircuitError(detail)
            })?;
            crate::measure::track_terminals(&mut sim, &scalars.groups[i])?;
            scalars
                .projections
                .push(crate::measure::CommittedProjection::new(deck, &sim));
            for guard in sim.boundary_guards() {
                if power.guard(guard.slot) {
                    continue;
                }
                senses[guard.slot as usize - n] =
                    transfers[guard.slot as usize].apply(guard.state());
            }
            if let Some(solver) = &mut solver {
                solver.add_group(sim)?;
            } else {
                solver = Some(AnalogSolverBridge::new(
                    sim,
                    quantum.seconds(),
                    if mode == Mode::Event { 260 } else { 8 },
                )?);
            }

            resistances.push(checks);
        }
        let mut solver = solver.ok_or("missing analog deck")?;
        if lanes > 1 {
            solver.set_island_budget(total)?;
        }
        let mut step_budget = STEP_BUDGET;
        let mut reservation_ticks = u64::MAX;
        if mode == Mode::Event {
            let groups = 0..resistances.len();
            step_budget =
                dense_step_budget(groups.clone().map(|i| solver.group(i).unwrap().x.len()))?;
            let max_step = groups
                .map(|i| solver.group(i).unwrap().config.max_step)
                .fold(f64::INFINITY, f64::min);
            reservation_ticks =
                ((step_budget as f64 * max_step / quantum.seconds()).ceil() as u64).max(1);
            solver.set_speculation_depth(64);
            solver.set_post_crossing_prefetch(false);
        }
        if ac_stb.is_some()
            || !rnm.meters.is_empty()
            || mode == Mode::Event
            || wave_start.time > 0.
            || scalars.active()
            || resistances.iter().any(|r| !r.is_empty())
        {
            for i in 0..resistances.len() {
                solver.enable_dense_stream(i)?;
            }
        }
        // Logic and RNM changes use the same global slot numbering as the wire.
        let mut slot_groups = pads
            .iter()
            .map(|p| p.0)
            .chain(real_ports.iter().map(|p| p.0))
            .collect();
        rnm.bind(&mut solver, real_ports)?;
        if let Some(snapshots) = &mut ac_stb {
            snapshots.connect(&mut solver, &mut slot_groups)?;
        }
        let producers = (0..u32::try_from(resistances.len())?).collect::<Vec<_>>();
        if producers.len() > 1 {
            // A quiet group also spends steps covering a public reservation.
            for &group in &producers {
                solver.add_producer(group);
            }
        }
        solver.stop_at(PhysTime::at(stop))?;
        let mut bridge = ConnectModuleBridge::new(solver);
        for (group, slot, pin) in pins {
            bridge.bind_group_pin(group, slot.try_into()?, 0, pin)?;
        }
        voltages.sort_by(|a, b| a.0.cmp(&b.0));
        voltages.dedup();
        Ok(Self {
            island_report,
            capture: map.capture.is_some(),
            observe_sha256: map.observe_sha256.clone(),
            // Cold verification compares a complete private waveform even with --no-wave.
            recording: !flags.contains_key("--no-wave") || flags.contains_key("--verify-cold"),
            scalars,
            ac_stb,
            power,
            rnm,
            bridge,
            resistances,
            producers,
            named_islands,
            workers: total,
            step_budget,
            reservation_ticks,
            slot_groups,
            cross_island_rollbacks: 0,
            noisy,
            wave_start,
            wave_temperatures,
            voltages,
            host,
            labels,
            transfers,
            drives: vec![None; n],
            senses,
            io,
            pad_count: watched_nodes.len(),
            quantum,
            detector: feedback::Detector::default(),
            feedback_gap: if quantum == Tick::Ps && mode == Mode::Sampled {
                // The legacy sampled protocol counts consecutive full periods.
                map.sample_ps..=map.sample_ps
            } else {
                1..=quantum.per_ps()
            },
            generation: 0,
            sealed: SvTick(0),
        })
    }

    fn needs_dense(&self) -> bool {
        self.ac_stb.is_some()
            || !self.rnm.meters.is_empty()
            || self.scalars.active()
            || self.resistances.iter().any(|r| !r.is_empty())
    }

    fn sample_seal(&mut self) -> Result<()> {
        self.scalars
            .sample_seal(self.bridge.solver(), self.sealed, self.quantum)?;
        self.power.seal(
            self.bridge.solver(),
            self.sealed,
            self.quantum,
            &self.scalars.groups,
        )
    }

    fn schema(&self) -> Vec<String> {
        self.wave_temperatures
            .iter()
            .map(|(name, _)| name.clone())
            .chain(std::iter::once("time_s".into()))
            .chain(self.voltages.iter().map(|(name, _)| format!("v({name})")))
            .chain(self.labels.iter().map(|name| format!("d({name})")))
            .chain(self.rnm.columns())
            .collect()
    }

    fn voltage_columns(&self) -> std::ops::Range<usize> {
        let start = self.wave_temperatures.len() + 1;
        start..start + self.voltages.len()
    }

    fn wave_row(&self, time: f64) -> Vec<f64> {
        let mut row = Vec::with_capacity(self.voltage_columns().end + self.labels.len());
        row.extend(self.wave_temperatures.iter().map(|&(_, temp)| temp));
        row.push(time);
        row
    }

    fn observe(&mut self, events: &[AmsBoundaryEvent], log: &mut EventLog) -> Result<()> {
        for e in events {
            if self.power.guard(e.slot) {
                continue;
            }
            let slot = e.slot as usize;
            if let AmsValue::Norton { j, .. } = e.drive.value {
                self.rnm.observe(slot, j, e.at, log)?;
                continue;
            }
            let bit = self.transfers[slot].apply(Logic::from_value(&e.drive.value)?);
            if self.power.receive(slot, bit) {
                continue;
            }
            self.senses[slot - self.drives.len()] = bit;
            log.event(e.at, "a2d", &self.labels[slot], bit)?;
        }
        Ok(())
    }

    fn open(&mut self, tick: SvTick) -> Result<Vec<AmsBoundaryEvent>> {
        for (i, projection) in self.scalars.projections.iter_mut().enumerate() {
            if let Some(projection) = projection {
                projection.capture(
                    &self.bridge.solver().group(i).unwrap().circuit,
                    self.generation,
                )?;
            }
        }
        let mut events = open_sample(
            &mut self.bridge,
            PhysTime::at(self.sealed),
            tick,
            self.generation,
            &self.producers,
        )?;
        let before = events.len();
        events.retain(|e| !self.power.guard(e.slot));
        // A falling edge exactly on v_off still retains ON. Sample again
        // one quantum later to distinguish a crossing from a mere touch.
        self.power.edge = before != events.len();
        order_publications(&mut events);
        Ok(events)
    }

    // Save the preceding latches before OPEN publishes senses or DRIVE changes them.
    fn interval_row(&self, tick: SvTick, uniform: Option<u64>) -> Result<Option<Vec<f64>>> {
        if self.sealed == tick
            || (!self.needs_dense()
                && uniform.is_some_and(|p| {
                    let next = self.wave_start.rows_through(PhysTime::at(self.sealed), p);
                    self.wave_start.grid_at(next, p) >= PhysTime::at(tick)
                }))
        {
            return Ok(None);
        }
        let mut row = self.wave_row(0.);
        row.resize(self.voltage_columns().end, 0.);
        row.extend(self.drives.iter().map(|v| logic_number(v.unwrap())));
        row.extend(self.inputs().map(logic_number));
        for value in self.rnm.values() {
            row.push(value?);
        }
        Ok(Some(row))
    }

    fn sense_bits(&self, frame: &mut String) -> Result<()> {
        frame.clear();
        if self.senses.is_empty() && self.host.bits.is_empty() {
            frame.push('0');
        } else {
            frame.extend(self.inputs().rev().map(digit));
        }
        self.rnm.reply(frame)
    }

    fn drive(&mut self, tick: SvTick, frame: &str, log: &mut EventLog) -> Result<Settlement> {
        let before = (
            self.drives.clone(),
            self.io.clone(),
            self.rnm.clone(),
            self.generation,
        );
        // Stage log output with the latches. A failed settle must leave
        // neither an event nor a changed hash in the committed prefix.
        log.pending = Some(String::new());
        let result = self.drive_batch(tick, frame, log);
        let pending = log.pending.take().unwrap();
        if result.is_err() {
            (self.drives, self.io, self.rnm, self.generation) = before;
        } else if !pending.is_empty() {
            log.append(&pending)?;
        }
        result
    }
    fn drive_batch(&mut self, tick: SvTick, frame: &str, log: &mut EventLog) -> Result<Settlement> {
        let at = PhysTime::at(tick);
        let mut fields = frame.split(' ');
        let bits = fields.next().unwrap();
        let bits = if self.drives.is_empty() {
            bits.strip_prefix('0')
                .ok_or("invalid empty drive placeholder")?
        } else {
            bits
        };
        let effective = self.power.drive(bits, &self.senses, &self.host.bits)?;
        let first = tick.0 == 0 && !self.drives.is_empty() && self.drives[0].is_none();
        let mut changes = drive_changes(&mut self.drives, &effective)?;
        for change in &mut changes {
            let slot = change.slot as usize;
            let bit = self.drives[slot].unwrap();
            if let map::Transfer::Invert = self.transfers[slot] {
                change.value = self.transfers[slot].apply(bit).value();
            }
            log.event(at, "d2a", &self.labels[slot], bit)?;
        }
        let mut activity = vec![PadActivity::default(); self.pad_count];
        if let Some(first) = self.io.first() {
            changes.retain(|c| (c.slot as usize) < first.out);
            let mut capture = || -> Result<&[u8]> {
                let word = fields.next().ok_or("missing split-pad drive capture")?;
                if word.len() != bits.len() || !word.bytes().all(|b| b"01xz".contains(&b)) {
                    return Err("invalid split-pad drive capture".into());
                }
                Ok(word.as_bytes())
            };
            let before = capture()?;
            let after = capture()?;
            for pin in &mut self.io {
                if let Some(change) = pin.change(&self.drives).map_err(|e| {
                    format!(
                        "{} at {}: {e}",
                        self.labels[pin.out + 1],
                        self.quantum.display(tick.0)
                    )
                })? {
                    let end = bits.len() - pin.out;
                    let pair = end - 2..end;
                    let immediate = &after[pair.clone()];
                    let responded =
                        immediate != &before[pair.clone()] && immediate == &bits.as_bytes()[pair];
                    activity[pin.pad].drive_changed(responded);
                    changes.push(change);
                }
            }
        }
        self.rnm.drive(&mut fields, at, log, &mut changes)?;
        if fields.next().is_some() {
            return Err("unexpected fields in cosim drive frame".into());
        }
        let released = if first {
            // OPEN has already exposed the released senses. Re-bias only
            // when the DUT cannot have used them to compute its first word.
            let open_loop =
                self.senses.is_empty() && self.rnm.meters.is_empty() && !self.power.active();
            self.bridge.initialize_logic_dc(&changes, open_loop)?
        } else {
            Vec::new()
        };
        self.generation = self
            .generation
            .checked_add(u64::from(!changes.is_empty()))
            .ok_or("cosim generation overflow")?;
        let feedback = self
            .io
            .iter()
            .map(|pin| (activity[pin.pad], self.senses[pin.receiver.sense]))
            .collect();
        if let Some(snapshots) = &mut self.ac_stb {
            snapshots.land(tick, &self.slot_groups, &mut changes);
        }
        let mut events = self.settle_islands(at, &changes)?;
        if !changes.is_empty() {
            // At a deadband boundary the first outgoing interval can decide
            // a real crossing at this very tick.
            if self.noisy || self.power.watches_rails() || !self.rnm.meters.is_empty() {
                events.extend(self.bridge.drain_settled(at)?);
                order_publications(&mut events);
            }
            // The peer first sees any earlier crossings recovered by
            // replay at settlement. Preserve their order before relabeling.
            for event in &mut events {
                event.at = at;
            }
        }
        // The OPEN reply is now on the SV inputs. The DRIVE frame carries the
        // settled outputs of that same exchange, before any analog corrections.
        self.sample_wires(tick)?;
        let deliver_next = self.power.edge || !events.is_empty();
        self.observe(&events, log)?;
        if !released.is_empty() {
            let active: Vec<_> = released
                .iter()
                .map(|&i| self.labels[i as usize].as_str())
                .collect();
            eprintln!(
                "warning: COSIM-DC-RELEASED: logic pins {} were released during DC. \
                 Time-zero drives preserve the resulting charge and flux. \
                 Use a matching pull-up, pull-down or .ic to set the initial state.",
                active.join(", ")
            );
        }
        Ok(Settlement {
            deliver_next,
            feedback,
        })
    }

    fn sample_wires(&mut self, tick: SvTick) -> Result<()> {
        for check in &mut self.scalars.timing {
            check.wire(tick, &self.drives, &self.senses)?;
        }
        self.power.wire(&self.drives, &self.senses, &self.host.bits);
        Ok(())
    }

    fn settle_islands(
        &mut self,
        at: PhysTime,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>> {
        if self.producers.len() == 1 {
            return Ok(self.bridge.settle(at, self.generation, changes)?);
        }
        // Only groups receiving an electrical edit may discard lookahead.
        // Keep before/after counters for all the other groups.
        let rollbacks = |bridge: &ConnectModuleBridge, i| {
            bridge.solver().group_metrics(i).unwrap().rollback_count
        };
        let mut untouched: Vec<_> = (0..self.producers.len())
            .map(|i| Some(rollbacks(&self.bridge, i)))
            .collect();
        for change in changes {
            untouched[self.slot_groups[change.slot as usize]] = None;
        }
        let events = self.bridge.settle(at, self.generation, changes)?;
        for (i, before) in untouched.into_iter().enumerate() {
            if let Some(before) = before {
                self.cross_island_rollbacks += rollbacks(&self.bridge, i) - before;
            }
        }
        Ok(events)
    }

    fn check_feedback(&mut self, tick: SvTick, result: &Settlement) -> Result<()> {
        let ee = self.rnm.check_feedback(tick.0, *self.feedback_gap.end())?;
        for (pin, &(activity, before)) in self.io.iter_mut().zip(&result.feedback) {
            let watch = &mut pin.receiver;
            if watch.sealed(
                tick,
                &self.feedback_gap,
                activity,
                before,
                self.senses[watch.sense],
            ) {
                let name = &self.labels[self.drives.len() + watch.sense];
                let time = self.quantum.display(tick.0);
                let values = format!("{}{}", digit(before), digit(self.senses[watch.sense]));
                let detail = zams_cli::oscillation::detail(&time, 0, [(name.as_str(), values)]);
                return Err(format!(
                    "COSIM-OSC: {name} at {time} after sustained feedback (maximum interval {})\n{detail}",
                    self.quantum.display(*self.feedback_gap.end())
                )
                .into());
            }
        }
        self.check_recurrence(tick, result, ee)
    }

    fn poll(&mut self, cap: SvTick, depth: usize) -> std::result::Result<Certification, AmsError> {
        let saved = self.bridge.solver().speculation_depth();
        self.bridge.solver_mut().set_speculation_depth(depth);
        let result = self.bridge.negotiate(Some(cap), self.generation);
        self.bridge.solver_mut().set_speculation_depth(saved);
        result
    }

    // Look ahead without publishing a crossing. Only open() consumes an
    // interval, after the digital peer has actually reached its upper bound.
    fn reserve(
        &mut self,
        limit: SvTick,
        cause: Cause,
        private: Option<(u64, usize)>,
    ) -> Result<Grant> {
        let deadline = self
            .power
            .deadline(self.sealed.0, self.quantum)
            .into_iter()
            .chain(self.ac_stb.as_ref().and_then(|s| s.next()))
            .min();
        let (limit, cause) = match deadline {
            Some(due) if due < limit => (due, Cause::Sample),
            _ => (limit, cause),
        };
        let solver = self.bridge.solver();
        let mut cap = limit.min(SvTick(self.sealed.0.saturating_add(self.reservation_ticks)));
        let depth = self.bridge.solver().speculation_depth();
        // Each accepted count belongs to its own sealed anchor.
        let quantum = self.quantum;
        let frontier = |solver: &AnalogSolverBridge| {
            let groups = solver.lookahead_frontier();
            if groups.len() == 1 {
                // Preserve the wire deadline of older single-deck checkpoints.
                let tick = (solver.simulator().time / quantum.seconds()).floor() as u64;
                return (tick, groups.map(|(_, ahead)| ahead).sum());
            }
            groups.fold((u64::MAX, 0u64), |(through, steps), (at, ahead)| {
                (
                    through.min((at.0 >> 64) as u64),
                    steps.saturating_add(ahead),
                )
            })
        };
        let mut slice_start = frontier(solver).1;
        let public =
            |cap: SvTick| Grant::new(cap, if cap == limit { cause } else { Cause::Budget });
        // Keep the public anchor and budget across slices. A sub-tick slice
        // must continue locally until it can prove a later whole tick clear.
        let slice = private.map_or(self.step_budget, |(_, steps)| steps.min(self.step_budget));
        let earliest = SvTick(private.map_or(self.sealed.0, |(last, _)| last) + 1);
        loop {
            // Cached speculative steps and regenerated steps spend the same budget.
            let (floor, ahead) = frontier(self.bridge.solver());
            let remaining = (self.step_budget as u64).saturating_sub(ahead);
            if remaining == 0 {
                cap = cap.min(SvTick(floor).max(earliest));
                if cap == earliest {
                    return Ok(public(cap));
                }
            }
            let poll = depth.min(slice).min(remaining.max(1) as usize);
            let mut result = self.poll(cap, poll);
            if let (Ok(Certification::Pending), Some((last, _))) = (&result, private) {
                let (floor, ahead) = frontier(self.bridge.solver());
                if slice < self.step_budget && ahead.saturating_sub(slice_start) >= slice as u64 {
                    slice_start = ahead;
                    // negotiate(k+1) covers k and the outgoing step at a corner.
                    // Probe inside the explored mesh, without consuming events.
                    let k = floor.saturating_sub(1).min(cap.0 - 1);
                    if k > last {
                        result = self.poll(SvTick(k + 1), poll);
                        if matches!(result, Ok(Certification::Clear(_))) {
                            return Ok(Grant::new(SvTick(k), Cause::Private));
                        }
                    }
                }
            }
            match result {
                Err(AmsError::LookaheadFailed { before, .. }) => {
                    return Ok(Grant::new(
                        retry_deadline(before, cap, earliest),
                        Cause::Retry,
                    ));
                }
                Err(e) => return Err(e.into()),
                Ok(Certification::Pending) => continue,
                Ok(Certification::Clear(_)) => return Ok(public(cap)),
                Ok(Certification::Earliest(batch)) => {
                    let at = batch.first().ok_or("empty negotiated crossing batch")?.at;
                    // Senses at an integer tick include crossings through that
                    // instant. A prediction in (n, n+1) is first visible at n+1.
                    let tick = at.0.div_ceil(ONE_TICK);
                    return Ok(Grant::new(
                        SvTick(u64::try_from(tick)?).max(earliest),
                        Cause::Crossing,
                    ));
                }
            }
        }
    }

    fn seal(&mut self, tick: SvTick) -> Result<()> {
        let at = PhysTime::at(tick);
        // A zero-length interval has no dense segment to supply its left
        // limit. Read it before the seal replaces the initialization state.
        if tick.0 == 0 {
            for (i, readings) in self.scalars.groups.iter_mut().enumerate() {
                if readings.is_empty() {
                    continue;
                }
                let probes: Vec<_> = readings
                    .iter()
                    .flat_map(crate::measure::Reading::probe_pairs)
                    .flatten()
                    .collect();
                if let Some(state) = self.bridge.solver().initial_measurement_state(i, &probes)? {
                    let sim = self
                        .bridge
                        .solver()
                        .group(i)
                        .ok_or("unknown measurement group")?;
                    crate::measure::sample_at(readings, &sim.circuit, 0., &state)?;
                }
            }
        }
        self.bridge.seal(tick, at)?;
        for (i, checks) in self.resistances.iter().enumerate() {
            checks.check_sample(tick.0 as f64 * self.quantum.seconds(), |node| {
                Ok(self.bridge.solver().group_voltage_at(i, at, node)?)
            })?;
        }
        self.rnm.latch_drift(Some(tick.0 == 0));
        self.sealed = tick;
        self.sample_seal()
    }

    fn record(
        &self,
        wave: &mut zwf::Writer<File>,
        session: &Session,
        before: Option<Vec<f64>>,
    ) -> Result<()> {
        let tick = self.sealed;
        let at = PhysTime::at(tick);
        if at < self.wave_start.at {
            return Ok(());
        }
        let time = if at == self.wave_start.at {
            self.wave_start.time
        } else {
            if !session.adaptive && !tick.0.is_multiple_of(session.period) && tick != session.stop {
                return Ok(());
            }
            match session.mode {
                Mode::Event => wave_seconds(tick.0, self.quantum)?,
                Mode::Sampled => tick.0 as f64 * self.quantum.seconds(),
            }
        };
        let mut row = self.wave_row(time);
        for &(_, (group, [p, n])) in &self.voltages {
            let solver = self.bridge.solver();
            row.push(
                solver.group_voltage_at(group, at, p)? - solver.group_voltage_at(group, at, n)?,
            );
        }
        row.extend(
            self.drives
                .iter()
                .map(|v| v.unwrap())
                .chain(self.inputs())
                .map(logic_number),
        );
        for value in self.rnm.values() {
            row.push(value?);
        }
        // Preserve both sides of a step at the same time. A capacitive pad
        // can stay continuous while its digital driver changes immediately.
        let signals = self.voltage_columns().start;
        if let Some(mut left) = before.filter(|left| left[signals..] != row[signals..]) {
            left[self.wave_temperatures.len()] = time;
            wave.row(&left)?;
        }
        wave.row(&row)?;
        Ok(())
    }
}

fn logic_number(v: Logic) -> f64 {
    match v {
        Logic::Low => 0.,
        Logic::High => 1.,
        Logic::X => 2.,
        Logic::Z => 3.,
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Cause {
    Stim,
    Startup,
    Digital,
    Crossing,
    Delivery,
    Budget,
    Retry,
    Sample,
    Stop,
    Private,
    Replay,
}

#[derive(Clone, Copy)]
struct Grant {
    tick: u64,
    cause: Cause,
}

impl Grant {
    fn new(tick: SvTick, cause: Cause) -> Self {
        Self {
            tick: tick.0,
            cause,
        }
    }

    fn ack(self, frame: &mut String) -> &str {
        frame.clear();
        if self.cause == Cause::Private {
            frame.push('-');
        }
        write!(frame, "{}", self.tick).unwrap();
        frame
    }
}

// OPEN may combine certified crossings with same-tick publications. A
// shortened step can likewise add earlier corrections at settlement.
// Order by original physical time, partition, slot and sequence before
// relabeling corrections or updating latches, logs and dense rows.
fn order_publications(events: &mut [AmsBoundaryEvent]) {
    events.sort();
}

struct Settlement {
    deliver_next: bool,
    feedback: Vec<(PadActivity, Logic)>,
}

struct EventLog {
    pending: Option<String>,
    out: Option<BufWriter<File>>,
    hash: u64,
}
impl EventLog {
    fn event(&mut self, time: PhysTime, direction: &str, label: &str, bit: Logic) -> Result<()> {
        self.write(time, direction, label, digit(bit))
    }

    fn write(
        &mut self,
        time: PhysTime,
        direction: &str,
        label: &str,
        value: impl std::fmt::Display,
    ) -> Result<()> {
        let line = format!(
            "{}.{:016x}\t{direction}\t{label}\t{value}\n",
            time.0 >> 64,
            time.0 as u64
        );
        self.append(&line)
    }

    fn append(&mut self, line: &str) -> Result<()> {
        if let Some(pending) = &mut self.pending {
            pending.push_str(line);
            return Ok(());
        }
        if let Some(out) = &mut self.out {
            out.write_all(line.as_bytes())?;
        }
        self.hash = fnv1a(self.hash, line.as_bytes());
        Ok(())
    }
}

// A failure can end the explored prefix between two ticks or at the sealed
// boundary itself. The peer must advance beyond its most recent renewal.
fn retry_deadline(before: PhysTime, cap: SvTick, earliest: SvTick) -> SvTick {
    let floor = SvTick((before.0 / ONE_TICK) as u64);
    floor.clamp(earliest, cap)
}

fn wave_seconds(tick: u64, quantum: Tick) -> Result<f64> {
    let time = tick as f64 * quantum.seconds();
    // Multiplication by the quantum can alias adjacent integers even before
    // the tick itself stops being exactly representable in binary64.
    if tick > 1 << 53
        || tick >= 1 << 51
            && (time == (tick - 1) as f64 * quantum.seconds()
                || time == (tick + 1) as f64 * quantum.seconds())
    {
        return Err("cosim XWF2 timestamp precision loss".into());
    }
    Ok(time)
}

fn next_tick(tick: u64, period: u64, stop: u64, quantum: Tick) -> Result<Option<u64>> {
    if tick == stop {
        return Ok(None);
    }
    let next = tick.saturating_add(period).min(stop);
    if next as f64 * quantum.seconds() <= tick as f64 * quantum.seconds() {
        return Err("cosim sample times must be strictly increasing in XWF2".into());
    }
    Ok(Some(next))
}

#[derive(Debug)]
struct ClosedReply(String);

impl std::fmt::Display for ClosedReply {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "SV stopped before exchange at {}: digital peer closed stdin",
            self.0
        )
    }
}
impl std::error::Error for ClosedReply {}

fn send_reply(pipe: &mut impl Write, value: &str, tick: u64, quantum: Tick) -> Result<()> {
    match writeln!(pipe, "{value}").and_then(|()| pipe.flush()) {
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => {
            Err(ClosedReply(quantum.display(tick)).into())
        }
        result => Ok(result?),
    }
}

fn configure(
    deck: &LoadedDeck,
    flags: &BTreeMap<String, String>,
    end: f64,
) -> Result<zams_solve::Config> {
    let workers = ac_stb::transient_workers(flags)?;
    let mut config = deck.transient_noise_settings(flags, end)?;
    config.policy_inputs = crate::sim::deck_policy_inputs(deck)?;
    config.osdi_workers = workers;
    if let Some(step) = flags.get("--max-step") {
        let value = step.strip_suffix('s').unwrap_or(step);
        let numeric = value.trim_end_matches(|c: char| c.is_ascii_alphabetic());
        if !matches!(&value[numeric.len()..], "" | "m" | "u" | "n" | "p" | "f") {
            return Err(format!("--max-step expects seconds, got {step:?}").into());
        }
        config.max_step = crate::expr::scalar(value).map_err(|e| format!("--max-step: {e}"))?;
        if config.max_step < config.min_step {
            return Err(format!("--max-step must be >= {:e} seconds", config.min_step).into());
        }
    }
    crate::solver_options::Surface::Cosim
        .resolve(flags)?
        .configure_cosim(deck, &mut config);
    Ok(config)
}

const DECK_FLAGS: [&str; 10] = [
    "--set",
    "--temp",
    "--config",
    "--osdi",
    "--parasitics",
    "--dspf",
    "--collapse-shorts",
    "--param-seed",
    "--variation",
    "--noise-fmax",
];
type Flags = BTreeMap<String, String>;

// Repeated definitions share a flag entry through standalone and sweep paths.
// NUL cannot occur in an argv element, including quoted macro values.
fn add_defines(flags: &mut Flags, definitions: Vec<String>) -> Result<()> {
    for value in &definitions {
        filelist::validate_define(value)?;
    }
    if !definitions.is_empty() {
        flags.insert("--define".into(), definitions.join("\0"));
    }
    Ok(())
}

// Generated SV can be large. Keep the same per-file limit for source scans,
// header discovery and the preprocessed file passed to the port parser.
fn read_sv(path: &Path) -> std::io::Result<String> {
    crate::source_text::read_input_text(path, crate::source_text::MAX_DATA_BYTES)
}

// Edge and dependency scans also accept non-UTF-8 comments.
fn read_sv_bytes(path: &Path) -> std::io::Result<Vec<u8>> {
    crate::source_text::read_bounded_regular_file(path, crate::source_text::MAX_DATA_BYTES)
        .map_err(|e| std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
}

struct SvDesign {
    project: HdlProject,
    early_real: bool,
    include_args: Vec<std::ffi::OsString>,
    ports: ports::Validated,
}

fn compile_project(
    flags: &Flags,
    include_dirs: &[PathBuf],
    backend: &Backend,
) -> Result<(HdlProject, Vec<std::ffi::OsString>)> {
    let mut project = HdlProject::read(flags, include_dirs)?;
    project.validate(backend.id())?;
    if project.has(Language::Vhdl) && !project.has(Language::Sv) {
        return Err(crate::outcome::input(
            "COSIM-HDL-TOP: Xezim mixed-language cosim requires an SV top and VHDL dependencies",
        ));
    }
    if project.units.is_empty() {
        return Err("missing --sv source or nonempty -f filelist".into());
    }
    for unit in &mut project.units {
        let path = &mut unit.path;
        *path =
            zams_api::clean_canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?;
    }
    for path in project
        .units
        .iter_mut()
        .map(|u| &mut u.path)
        .chain(&mut project.includes)
    {
        let tool_path = crate::compile::tool_path(path);
        if tool_path.as_os_str() != path.as_os_str() {
            *path = tool_path.into_owned();
        }
    }
    if !matches!(backend, Backend::Sv(DigitalBackend::Cmd(_))) {
        let sources = project.paths(Language::Sv);
        filelist::add_source_dirs(&mut project.includes, &sources);
    }
    let mut include_args = backend.include_args(&project.includes)?;
    if matches!(backend, Backend::Sv(DigitalBackend::Cmd(_))) {
        crate::digital::engine_args(flags, &mut include_args);
    }
    if matches!(backend, Backend::Verilator(_)) && project.defines.len() > 1 {
        // Verilator diagnoses repeated -D names even before port discovery.
        // Keep the last value in filelist-then-CLI order for both passes.
        let mut seen = BTreeSet::new();
        project.defines.reverse();
        project
            .defines
            .retain(|d| seen.insert(d.split('=').next().unwrap().to_owned()));
        project.defines.reverse();
    }
    for mut define in project.defines.iter().cloned() {
        if matches!(backend, Backend::Sv(DigitalBackend::Cmd(_))) {
            return Err("filelist defines require icarus, xezim or verilator".into());
        }
        // Xezim and Verilator expand a bare name to an empty token list.
        // Normalize it for both port preprocessing and compilation.
        if !define.contains('=') {
            define.push_str("=1");
        }
        if matches!(backend, Backend::Verilator(_)) {
            include_args.push(format!("-D{define}").into());
        } else {
            include_args.extend(["-D".into(), define.into()]);
        }
    }
    Ok((project, include_args))
}

fn ie_for_scope(
    config: &crate::front::views::Config,
    scope: &str,
) -> zams_cli::cosim_config::IeCard {
    // The wildcard denotes global defaults, outside the design root's hierarchy.
    if scope == "*" {
        config.default_ie
    } else {
        config.ie_for(scope)
    }
}

fn read_map(
    flags: &Flags,
    include_dirs: &[PathBuf],
    load: impl FnOnce(&Map, &Path, bool) -> Result<BTreeMap<String, map::DeckBinding>>,
) -> Result<Map> {
    let path = flags.get("--connect").ok_or("missing --connect")?;
    let config_path = flags.get("--config").map(Path::new);
    let config = config_path
        .map(|file| {
            crate::source_text::read_bounded_regular_string(
                file,
                crate::source_text::MAX_CONFIG_BYTES,
            )
            .map_err(|e| format!("{}: {e}", file.display()))
        })
        .transpose()?;
    let connect = zams_api::clean_canonicalize(Path::new(path))?;
    let dir = connect.parent().unwrap();
    let map_text =
        crate::source_text::read_input_text(&connect, crate::source_text::MAX_CONFIG_BYTES)?;
    Map::elaborate_with(
        &map_text,
        dir,
        config.as_deref(),
        config_path,
        flags,
        include_dirs,
        |map, needs_ie| load(map, dir, needs_ie),
    )
    .map_err(|e| crate::outcome::context(connect.display().to_string(), e))
}

pub(crate) type NodeProbe = Box<dyn Fn(&str) -> Result<bool>>;

pub(crate) trait ProjectInputs {
    fn inputs(&self) -> &BTreeSet<PathBuf>;
}

impl ProjectInputs for LoadedDeck {
    fn inputs(&self) -> &BTreeSet<PathBuf> {
        &self.inputs
    }
}

impl<R> ProjectInputs for (crate::cards::Cards, R) {
    fn inputs(&self) -> &BTreeSet<PathBuf> {
        &self.0.inputs
    }
}

// Both standalone and batch runs must use the IE cards returned by the
// same deck load that selected the analog views, including embedded amsd.
pub(crate) fn read_project<T: ProjectInputs>(
    flags: &Flags,
    include_dirs: &[PathBuf],
    deck_flags: &Flags,
    mut load: impl FnMut(
        &str,
        &Path,
        crate::deck::Inputs,
        &Map,
        bool,
    ) -> Result<(T, Option<ViewConfig>, Option<NodeProbe>)>,
) -> Result<(Map, Vec<(String, T)>)> {
    let mut inputs = Vec::new();
    let map = read_map(flags, include_dirs, |map, dir, needs_ie| {
        let mut decks = BTreeMap::new();
        let paths = islands::paths(flags.get("--netlist"), dir, map, deck_flags)?;
        let needs_probe = needs_ie && paths.len() > 1;
        let mut unmatched = deck_flags
            .get("--set")
            .filter(|_| !map.islands.is_empty())
            .into_iter()
            .flat_map(|s| s.split('\0'))
            .filter_map(|s| s.split_once('='))
            .filter(|(key, _)| !key.contains('.'))
            .map(|(key, _)| key.trim().to_ascii_lowercase())
            .collect::<BTreeSet<_>>();
        let sampled = flags.get("--source").filter(|_| {
            flags
                .get("--analysis")
                .is_some_and(|analysis| analysis == "cosim")
        });
        let single = paths.len() == 1;
        for (name, path) in paths {
            // Both SPICE and Spectre must lower a sampled waveform before
            // building the deck. Preserve both possible readings of a dotted
            // name until islands::address can check the actual sources.
            let mut candidates = Vec::new();
            if let Some(source) = sampled {
                if name.is_empty() || single {
                    candidates.push(source.as_str());
                }
                if let Some((island, local)) = source.split_once('.') {
                    if island == name {
                        candidates.push(local);
                    }
                }
            }
            let mut cards =
                islands::load_inputs(&name, &path, map, deck_flags, &mut unmatched, &candidates)?;
            cards.0.draw_island.clone_from(&name);
            let (input, config, has_node) = load(&name, &path, cards, map, needs_probe)?;
            decks.insert(
                name.clone(),
                map::DeckBinding {
                    config,
                    has_node,
                    projects: input
                        .inputs()
                        .iter()
                        .filter(|p| p.ends_with("Veryl.toml"))
                        .cloned()
                        .collect(),
                },
            );
            inputs.push((name, input));
        }
        if let Some(name) = unmatched.first() {
            return Err(format!("unknown --set parameter {name:?}").into());
        }
        Ok(decks)
    })?;
    Ok((map, inputs))
}

fn standalone(flags: &Flags, include_dirs: &[PathBuf]) -> Result<(Map, Vec<(String, LoadedDeck)>)> {
    let deck_flags = deck_flags(flags);
    read_project(
        flags,
        include_dirs,
        &deck_flags,
        |island, _, (cards, rc), map, needs_probe| {
            let plan = DeckPlan::new(&cards, &deck_flags, rc)?;
            if plan.template.point_count() != 1 {
                return Err(
                    "this command requires a single deck point; use cosim --sweep for scalar results"
                        .into(),
                );
            }
            let deck = plan.point_for_run(0, 0, &plan.models)?;
            let probe = if needs_probe {
                Some(deck.node_probe(island, |name, builder| {
                    map.bind_drivers(name, builder, 0)?;
                    Ok(())
                })?)
            } else {
                None
            };
            Ok((deck, cards.cosim_config, probe))
        },
    )
}

pub(crate) fn deck_flags(flags: &Flags) -> Flags {
    DECK_FLAGS
        .into_iter()
        .filter_map(|k| flags.get(k).map(|v| (k.to_owned(), v.clone())))
        .collect()
}

fn prepare_decks(
    decks: &mut [(String, LoadedDeck)],
    map: &Map,
) -> Result<(f64, Vec<map::Snapshot>)> {
    for (_, deck) in decks.iter() {
        crate::soa::reject_cosim_assertions(deck)?;
    }
    let snapshots = map.add_rail_measures(decks)?;
    let tran = decks
        .iter()
        .find_map(|(_, deck)| deck.tran)
        .ok_or("cosim requires a transient stop time")?;
    for (name, deck) in decks {
        if deck.uic {
            return Err("cosim requires DC initialization and does not support UIC".into());
        }
        map.attach_laws(name, deck);
        if deck.tran.get_or_insert(tran).1 != tran.1 {
            return Err(format!("island {name:?} has a different transient stop time").into());
        }
    }
    Ok((tran.1, snapshots))
}

fn input_role(arg: &str) -> Result<&'static str> {
    let path = Path::new(arg);
    if path.file_name().is_some_and(|name| name == "Veryl.toml") {
        return Ok("--veryl");
    }
    match path.extension().and_then(|ext| ext.to_str()) {
        Some("sp" | "cir" | "scs" | "spice") => Ok("--netlist"),
        Some("sv" | "v") => Ok("--sv"),
        _ if Language::of(path) == Language::Vhdl => Ok("vhdl"),
        Some("veryl") => Ok("--veryl"),
        Some("f") => Ok("-f"),
        None => Err(format!(
            "unknown option {arg} (expected an input file with a supported extension)"
        )
        .into()),
        _ => Err(format!(
            "unknown positional input extension for {arg:?}, use --netlist, --sv, --veryl or -f"
        )
        .into()),
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let mut args: Vec<_> = args
        .into_iter()
        .flat_map(|arg| {
            let attached = (arg.len() > 2 && (arg.starts_with("-I") || arg.starts_with("-D")))
                .then(|| arg[2..].to_owned());
            let flag = if attached.is_some() {
                arg[..2].to_owned()
            } else {
                arg
            };
            std::iter::once(flag).chain(attached)
        })
        .collect();
    if args.iter().any(|arg| arg == "--ie-report") {
        // Standalone reports take a positional CONFIG. In a map report every
        // option except --ie-report takes one value.
        if args.iter().any(|arg| arg == "--connect") {
            let mut report = Vec::new();
            let mut value = false;
            for arg in args {
                if !value && !arg.starts_with('-') {
                    report.push(input_role(&arg)?.to_owned());
                }
                value = !value && arg.starts_with('-') && arg != "--ie-report";
                report.push(arg);
            }
            args = report;
        }
        crate::outcome::phase(crate::Exit::Input);
        return ie_report::run(&args, &mut crate::outcome::stdout());
    }
    const INCLUDE_FLAGS: &[&str] = &["--sv-include", "--include-dir", "-I"];
    let mut options = vec![
        "--no-wave",
        "--no-clobber",
        "--vcd",
        "--fst",
        "--sweep",
        "--tick",
        "--mode",
        "--sync",
        "--wire-format",
        "--netlist",
        "--sv",
        "--veryl",
        "-f",
        "--top",
        "--connect",
        "--wave-out",
        "--event-log",
        "--observe",
        "--observe-out",
        "--wave-grid",
        "--max-step",
        "--noise-fmin",
        "--noise-seed",
        "--noise-flicker",
        "--noise-scale",
        "--profile",
        "--islands",
        "--probe",
        "--actimes",
        "--stbtimes",
        "--vcd-out",
        "--fst-out",
        "--min-pulse-ps",
        "--threads",
        "--branch-stim",
        "--held-drive",
        "--restart",
        "--incremental",
        "--incremental-dir",
        "--prefix-time",
        "--verify-cold",
        "--verify-timing",
    ];
    options.extend(crate::solver_options::transient_flags(
        crate::solver_options::Surface::Cosim,
    ));
    options.extend(DECK_FLAGS);
    options.extend(SV_FLAGS);
    options.extend(INCLUDE_FLAGS);
    options.extend(["-D", "--define"]);

    let mut definitions = Vec::new();
    let mut observe = Vec::new();
    let save = checkpoint::save_option(&mut args)?;
    let mut include_dirs = Vec::new();
    let args = args.into_iter().flat_map(|arg| {
        let switch = matches!(
            arg.as_str(),
            "--incremental" | "--verify-cold" | "--verify-timing" | "--held-drive"
        );
        std::iter::once(arg).chain(switch.then(|| "on".to_owned()))
    });
    let Some(mut flags) = parse_flags_with_inputs(
        args,
        &options,
        |flag, value| {
            if flag == "--observe" {
                observe.push(value.to_owned());
                return true;
            }
            if matches!(flag, "-D" | "--define") {
                definitions.push(value.to_owned());
                return true;
            }
            if INCLUDE_FLAGS.contains(&flag) {
                include_dirs.push(PathBuf::from(value));
                return true;
            }
            false
        },
        input_role,
    )?
    else {
        writeln!(crate::outcome::stdout(), "{}", help::USAGE)?;
        return Ok(());
    };
    if !observe.is_empty() {
        flags.insert("--observe".into(), observe.join(","));
        if !flags.contains_key("--no-wave") && !flags.contains_key("--sweep") {
            flags
                .entry("--observe-out".into())
                .or_insert_with(|| "cosim.observe".into());
        }
    }
    add_defines(&mut flags, definitions)?;
    ac_stb::validate(&flags, save.is_some())?;
    stim::validate(&flags, save.is_some())?;
    held::validate(&flags, save.is_some())?;
    incremental::validate(&flags, save.is_some())?;
    for (alias, key) in [("--vcd", "--vcd-out"), ("--fst", "--fst-out")] {
        if let Some(path) = flags.remove(alias) {
            if flags.insert(key.into(), path).is_some() {
                return Err(format!("choose one of {alias} and {key}").into());
            }
        }
    }
    if flags.contains_key("--no-wave") {
        if save.is_some() {
            return Err(
                "--no-wave conflicts with --save-at, checkpoints require recording prefixes".into(),
            );
        }
        for key in [
            "--wave-out",
            "--wave-grid",
            "--event-log",
            "--observe-out",
            "--vcd-out",
            "--fst-out",
            "--min-pulse-ps",
        ] {
            if flags.contains_key(key) {
                return Err(format!("--no-wave conflicts with {key}").into());
            }
        }
    }
    if flags.contains_key("--sweep") {
        if save.is_some() {
            return Err("--save-at is incompatible with scalar-only --sweep".into());
        }
        for key in [
            "--wave-out",
            "--wave-grid",
            "--event-log",
            "--observe-out",
            "--vcd-out",
            "--fst-out",
            "--min-pulse-ps",
            "--restart",
            "--profile",
            "--islands",
        ] {
            if flags.contains_key(key) {
                return Err(format!("{key} is incompatible with scalar-only --sweep").into());
            }
        }
        return crate::analysis::cosim_sweep(&flags, &include_dirs);
    }
    let profile = Profile::new(flags.contains_key("--profile"));
    let clock = Clock::from_flags(&flags)?;
    if !flags.contains_key("--connect") && !flags.contains_key("--config") {
        return Err("missing --connect".into());
    }
    crate::outcome::phase(crate::Exit::Input);
    // Protect explicit inputs and HDL dependencies before parsing a deck
    // that may itself start with a binary recording signature.
    let files = if flags.contains_key("--no-wave") {
        None
    } else {
        Some(output::Recordings::new(
            &flags,
            save.as_ref(),
            clock.quantum,
            &include_dirs,
        )?)
    };
    let (map, mut decks) = standalone(&flags, &include_dirs)?;
    if let Some(files) = &files {
        files.check_decks(&decks)?;
    }
    let (end, snapshots) = prepare_decks(&mut decks, &map)?;
    let mut session = Session::new(&flags, map, end, clock)?;
    session.snapshots = snapshots.into();
    check_columns(&session.scalar_labels(&decks, &flags))?;
    if files.is_some() {
        session.check_wave_grid(&decks)?;
    }
    let mut recording = CliRecording::new(&flags, save, profile, &session, files)?;
    let incremental = flags.contains_key("--incremental");
    let saving = recording.save.is_some() || incremental;
    let trial = session.bind_with_steps(&decks, &flags, saving, 0, None, Some(&include_dirs))?;
    if saving || trial.replay.is_some() {
        let peer = branch::Peer::new(&session, &flags, &include_dirs)?;
        if let Some(image) = &trial.replay {
            peer.verify(&image.cut)?;
        }
        recording.peer = Some(peer);
    }
    let mut scalars = if incremental {
        incremental::run(&session, trial, &flags, &include_dirs, recording)?
    } else {
        stim::run(&session, &flags, &include_dirs, trial, &mut recording)?
    };
    let (project, backend) = session.project(&flags, &include_dirs)?;
    let table = project.bindings.json();
    if crate::outcome::json() {
        crate::outcome::field("input_bindings", table);
        crate::outcome::field("digital_backend", crate::quoted(backend.name()));
        crate::outcome::field("sample_region", crate::quoted("settled"));
    } else {
        writeln!(crate::outcome::stdout(), "input_bindings={table}")?;
    }
    crate::outcome::field(
        "structure_sha256",
        crate::quoted(&session.map.structure_sha256),
    );
    crate::outcome::field("observe_sha256", crate::quoted(&session.map.observe_sha256));
    if flags.contains_key("--verify-timing") {
        let mut fine = flags.clone();
        fine.remove("--restart");
        let peer = session.prepare_sv(&fine, &include_dirs)?;
        session.verify_timing(&decks, &fine, &peer, &mut scalars)?;
        if !crate::outcome::json() {
            for check in scalars.timing_checks() {
                if let Some(uncertainty) = check.uncertainty {
                    writeln!(
                        crate::outcome::stdout(),
                        "{}_uncertainty_s = {uncertainty:.17e}",
                        check.name
                    )?;
                }
            }
        }
    }
    scalars.verdicts(None);
    let mut spectra = Vec::new();
    for spectrum in &scalars.four {
        if let Some(result) = spectrum.report(crate::outcome::json())? {
            spectra.push(result);
        }
    }
    if crate::outcome::json() {
        let values = scalars
            .values
            .iter()
            .map(|(name, v)| format!("{}:{}", crate::quoted(name), crate::json_number(*v)))
            .collect::<Vec<_>>()
            .join(",");
        let four = if spectra.is_empty() {
            String::new()
        } else {
            format!(r#","four":[{}]"#, spectra.join(","))
        };
        writeln!(
            crate::outcome::stdout(),
            r#"{{"runs":[{{"results":{{{values}}}{four}}}]}}"#
        )?;
        Ok(())
    } else {
        write_scalars(&mut crate::outcome::stdout(), scalars.values)
    }
}

fn write_scalars(out: &mut impl Write, values: Vec<(String, Option<f64>)>) -> Result<()> {
    for (label, value) in values {
        match value {
            Some(v) => writeln!(out, "{label} = {v:.17e}")?,
            None => writeln!(out, "{label} = unresolved")?,
        }
    }
    Ok(())
}

pub(crate) struct Clock {
    pub(crate) quantum: Tick,
    vpi: bool,
}

impl Clock {
    pub(crate) fn from_flags(flags: &Flags) -> Result<Self> {
        controller::validate(flags)?;
        let quantum = Tick::parse(flags.get("--tick").map_or("1ps", String::as_str))?;
        // V4 controllers have their own framed transport, with no SV ACK
        // delay. SV command wrappers still run the generated harness.
        let framed = controller::requested(flags);
        let default_sync = if (quantum == Tick::Fs1 || flags.contains_key("--observe"))
            && !framed
            && (flags.contains_key("--sv") || flags.contains_key("-f"))
        {
            "auto"
        } else {
            "sv"
        };
        let vpi = match flags
            .get("--sync")
            .map(String::as_str)
            .unwrap_or(default_sync)
        {
            "auto" | "vpi" if framed => false,
            "sv" => false,
            sync @ ("auto" | "vpi") => {
                let controller = !flags.contains_key("--sv")
                    && !flags.contains_key("-f")
                    && !flags.contains_key("--digital-backend");
                // Both candidates for automatic SV selection support VPI.
                // Discovery belongs to the project, after parsing its map.
                let pipe_only = controller
                    || matches!(
                        flags.get("--digital-backend").map(String::as_str),
                        Some("sv-cmd" | "verilator")
                    );
                if sync == "vpi" {
                    if pipe_only {
                        return Err(
                            "--sync vpi does not support cmd, Verilator or external controllers"
                                .into(),
                        );
                    }
                    if !cfg!(unix) {
                        return Err("--sync vpi requires Unix".into());
                    }
                }
                cfg!(unix) && !pipe_only
            }
            _ => return Err("--sync requires sv, vpi or auto".into()),
        };
        if quantum == Tick::Fs1 && !vpi && !framed {
            return Err("--tick 1fs requires --sync vpi or auto with VPI support. The --sync sv ACK delay races the next exchange in the IEEE 1800 Active region".into());
        }
        Ok(Self { quantum, vpi })
    }
}

/// Immutable boundary mapping and clock shared by independent trials.
#[derive(Clone)]
pub(crate) struct Session {
    map: std::sync::Arc<Map>,
    snapshots: std::sync::Arc<[map::Snapshot]>,
    pub(crate) end: f64,
    stop: SvTick,
    period: u64,
    quantum: Tick,
    mode: Mode,
    vpi: bool,
    adaptive: bool,
    sweep: bool,
}

impl Session {
    fn backend_id(&self, flags: &Flags) -> Result<BackendId> {
        match &self.map.controller {
            Some(ctrl) => Ok(ctrl.backend),
            None => Ok(self.map.sv_backend(flags)?.id()),
        }
    }

    fn project(&self, flags: &Flags, includes: &[PathBuf]) -> Result<(&HdlProject, BackendId)> {
        if let Some(ctrl) = &self.map.controller {
            Ok((&ctrl.project, ctrl.backend))
        } else {
            Ok((
                &self.inspect_sv(flags, includes)?.project,
                self.map.sv_backend(flags)?.id(),
            ))
        }
    }
}

impl Session {
    pub(crate) fn new(flags: &Flags, mut map: Map, end: f64, clock: Clock) -> Result<Self> {
        if flags.contains_key("--verify-timing")
            && (map.timing.is_empty() || map.timing_max_step.is_none())
        {
            return Err("--verify-timing requires checks and structure.timing_max_step_ps".into());
        }
        let mode = match flags.get("--mode").map(String::as_str).unwrap_or("event") {
            "event" => Mode::Event,
            "sampled" => Mode::Sampled,
            name => {
                return Err(
                    format!("unknown cosim mode {name:?} (expected event or sampled)").into(),
                )
            }
        };
        let Clock { quantum, mut vpi } = clock;
        // Map-only observers retain their existing SV synchronization policy.
        if !map.rtl.is_empty() && vpi && !flags.contains_key("--observe") {
            if quantum == Tick::Fs1 {
                return Err("RTL observation requires --sync sv and is incompatible with --tick 1fs (requires VPI)".into());
            }
            if flags.get("--sync").is_some_and(|s| s == "vpi") {
                return Err("RTL observation requires --sync sv".into());
            }
            vpi = false;
        }
        if map.udn != 0 && map.controller.is_none() {
            let backend = map.sv_backend(flags)?;
            // Xezim 0.12.0 re-resolves native nets on every exchange.
            // Keep native SV available only for an explicit opt-in.
            let xezim = matches!(backend, Backend::Sv(DigitalBackend::Xezim(_)));
            let portable = match backend {
                Backend::Sv(DigitalBackend::Icarus(_)) | Backend::Verilator(_) => true,
                _ => map.portable_udn.unwrap_or(xezim),
            };
            if !portable && flags.get("--sync").is_some_and(|s| s == "auto") && quantum != Tick::Fs1
            {
                vpi = false;
            }
            // Native UDNs can still read as zero over VPI in Xezim 0.12.0.
            map.portable_udn = Some(portable || (vpi && xezim));
        }
        if map.capture.is_some() && mode == Mode::Sampled {
            return Err("adc_spectrum requires --mode event to observe every strobe edge".into());
        }
        let adaptive = match flags.get("--wave-grid").map(String::as_str) {
            None => mode == Mode::Event,
            Some("uniform") => false,
            Some("adaptive") => true,
            _ => return Err("--wave-grid requires uniform or adaptive".into()),
        };
        if adaptive && mode == Mode::Sampled {
            return Err("adaptive wave grid requires event mode".into());
        }
        let period = map
            .sample_ps
            .checked_mul(quantum.per_ps())
            .ok_or("sample_ps exceeds tick range")?;
        let mut session = Self {
            map: map.into(),
            snapshots: Default::default(),
            end,
            stop: SvTick(0),
            period,
            quantum,
            mode,
            vpi,
            adaptive,
            sweep: flags.contains_key("--sweep"),
        };
        session.set_end(end)?;
        Ok(session)
    }

    pub(crate) fn for_decks(&self, decks: &mut [(String, LoadedDeck)]) -> Result<Self> {
        let (end, snapshots) = prepare_decks(decks, &self.map)?;
        if decks.iter().any(|(_, deck)| !deck.four.is_empty()) {
            return Err(crate::outcome::input(
                ".four is unsupported in scalar-only cosim trials",
            ));
        }
        let mut session = self.clone();
        session.snapshots = snapshots.into();
        if session.end != end {
            session.set_end(end)?;
        }
        Ok(session)
    }

    fn set_end(&mut self, end: f64) -> Result<()> {
        let stop = SvTick(
            self.quantum
                .nearest_tick(end)
                .ok_or("invalid transient stop or time exceeds the 64-bit tick range")?,
        );
        // Keep the entire run in the guaranteed binary64 round-trip range,
        // including sampled mode and retimed sweep/Monte Carlo trials.
        if self.quantum == Tick::Fs1 && stop.0 >= 1 << 51 {
            return Err(
                "cosim XWF2 timestamp precision loss: --tick 1fs requires a stop < 2^51 fs".into(),
            );
        }
        if self.mode == Mode::Event {
            wave_seconds(stop.0, self.quantum)?;
        }
        if stop.0 > u64::MAX / self.quantum.fs()
            || (stop.0 as f64 * self.quantum.seconds() - end).abs() > 8. * f64::EPSILON * end
        {
            return Err(
                "transient stop must be a whole number of selected ticks representable at 1 fs precision".into(),
            );
        }
        self.stop = stop;
        self.end = end;
        Ok(())
    }

    fn check_wave_grid(&self, decks: &[(String, LoadedDeck)]) -> Result<()> {
        if !self.adaptive {
            let start = recording::Start::new(decks.iter().map(|(_, deck)| deck), self.quantum)?;
            let rows = start.rows_through(PhysTime::at(self.stop), self.period)
                + u64::from(!self.stop.0.is_multiple_of(self.period));
            if rows > 10_000_000 {
                let min_ps = self
                    .stop
                    .0
                    .saturating_sub((start.at.0 >> 64) as u64)
                    .div_ceil(9_999_999)
                    .div_ceil(self.quantum.per_ps());
                return Err(format!(
                "uniform wave grid requires {rows} rows (limit 10,000,000). Set sample_ps to at least {min_ps} or use --mode event --wave-grid adaptive"
            ).into());
            }
        }
        Ok(())
    }

    pub(crate) fn stop_fs(&self) -> u64 {
        self.stop.0 * self.quantum.fs()
    }

    #[cfg(unix)]
    fn vpi_schema(&self) -> crate::digital::vpi_protocol::Schema {
        let map = &self.map;
        crate::digital::vpi_protocol::Schema {
            event: self.mode == Mode::Event,
            drives: width(&map.d2a),
            split: !map.io.is_empty(),
            real_out: map.d2a_real.iter().flat_map(|p| p.source.ports()).count(),
            adc: map.capture.is_some(),
            observe: !map.rtl.is_empty(),
        }
    }

    // Bind probes to the same preprocessed declarations as the harness,
    // including the nominal validation pass before the first MC trial.
    pub(crate) fn prepare_vector_labels(&self, flags: &Flags, includes: &[PathBuf]) -> Result<()> {
        if self.map.controller.is_none() && self.map.has_logic_bus() {
            self.inspect_sv(flags, includes)?;
        }
        Ok(())
    }

    fn inspect_sv(&self, flags: &Flags, include_dirs: &[PathBuf]) -> Result<&SvDesign> {
        if let Some(design) = self.map.design.get() {
            return Ok(design);
        }
        let backend = self.map.sv_backend(flags)?;
        let top = flags.get("--top").ok_or("missing --top")?;
        map::identifier(top)?;
        let (mut project, include_args) = compile_project(flags, include_dirs, &backend)?;
        let (ports, include_args) =
            ports::validate(&mut project, top, &self.map, &backend, include_args)?;
        // Xezim and Verilator run real-sensitive processes on their first
        // settle. Icarus needs a delta to arm the DUT before changing the word.
        let early_real = matches!(
            backend,
            Backend::Sv(DigitalBackend::Xezim(_)) | Backend::Verilator(_)
        ) && self
            .map
            .packed_senses()
            .iter()
            .any(|p| ports.real.contains(&p.port));
        Ok(self.map.design.get_or_init(|| SvDesign {
            project,
            early_real,
            include_args,
            ports,
        }))
    }

    /// Bind the actual peer toolchain as well as the ordered HDL project.
    pub(crate) fn study_inputs(&self, flags: &Flags) -> Result<(Vec<PathBuf>, Option<String>)> {
        use zams_cli::cosim_config::reader::Json;

        let controller = self.map.controller.as_ref();
        let manifest = controller.and_then(|c| c.veryl_manifest());
        let mut inputs = output::digital_inputs(flags, &[], manifest.as_deref())?;
        inputs.retain(|p| p.is_file());
        inputs.extend(HdlProject::read(flags, &[])?.filelists);
        let connect = zams_api::clean_canonicalize(Path::new(&flags["--connect"]))?;
        let dir = connect.parent().ok_or("missing connect map directory")?;
        let read =
            |p: &Path| crate::source_text::read_input_text(p, crate::source_text::MAX_CONFIG_BYTES);
        let map = read(&connect)?;
        let fields = map::schema::parse(&map)?.fields;
        if let Some(src) = fields.get("connectmodules") {
            inputs.extend(Json::new(src, "connectmodules").array(|j| Ok(dir.join(j.string()?)))?);
        }
        if let Some(src) = fields.get("vams") {
            Json::new(src, "vams").array(|j| {
                j.object(|key, j| {
                    let value = j.string()?;
                    if matches!(key, "typed" | "driver") {
                        inputs.insert(dir.join(value));
                    }
                    Ok(())
                })
            })?;
        }
        if let Some(config) = flags.get("--config").map(Path::new) {
            let views = crate::front::views::parse_file(&read(config)?, config)?;
            inputs.extend(views.module_inputs().cloned());
        }

        // Unlike map paths, the simulator opens runtime files in its working
        // directory. Inspect active tokens, including preprocessed headers.
        let top = flags.get("--top").map(String::as_str);
        let mut reads = |words: &[&str], top: Option<&str>| -> Result<()> {
            for (task, path) in ports::readmem::study_memories(words, top)? {
                let path = std::env::current_dir()?.join(path);
                if !path.is_file() {
                    return Err(format!("missing {task} file: {}", path.display()).into());
                }
                inputs.insert(path);
            }
            Ok(())
        };
        let mut sv_sha256 = None;
        let program = if let Some(ctrl) = controller {
            let texts = ports::read_sources(&HdlProject::read(flags, &[])?.paths(Language::Sv))?;
            let words: Vec<_> = texts.iter().flat_map(|src| ports::tokens(src)).collect();
            // The controller receives raw sources. An unexpanded macro can
            // override a filename even when its guarded default is empty.
            let top = top.filter(|_| !ports::needs_preprocessing(&words));
            if words.windows(3).any(|w| w == ["`", "include", "`"]) {
                return Err("study requires a literal `include path for raw SV controllers".into());
            }
            reads(&words, top)?;
            ctrl.program.clone()
        } else {
            let backend = self.map.sv_backend(flags)?;
            let (project, args) = compile_project(flags, &[], &backend)?;
            ports::inspect_sources(&project, &backend, args, |_, words, _| {
                reads(words, top)?;
                // A macro can choose a header whose path never occurs in
                // the raw include directive. Bind the active compilation
                // unit, excluding comments with temporary source paths.
                sv_sha256 = Some(crate::compile::digest(words.join("\0").as_bytes())?);
                Ok(())
            })?;
            match backend {
                Backend::Sv(DigitalBackend::Icarus(bin)) => {
                    inputs.insert(
                        crate::digital::vvp_sibling(&bin)
                            .or_else(|| crate::digital::on_path("vvp"))
                            .ok_or("missing vvp")?,
                    );
                    bin
                }
                Backend::Sv(DigitalBackend::Xezim(bin) | DigitalBackend::Cmd(bin))
                | Backend::Verilator(bin) => bin,
            }
        };
        let bin = if program.components().count() == 1 {
            crate::digital::on_path(program.to_str().ok_or("invalid runner path")?)
                .ok_or("missing digital runner")?
        } else {
            program
        };
        inputs.insert(bin);
        Ok((inputs.into_iter().collect(), sv_sha256))
    }

    pub(crate) fn prepare_sv(&self, flags: &Flags, include_dirs: &[PathBuf]) -> Result<PreparedSv> {
        let Self {
            ref map,
            stop,
            mode,
            quantum,
            period,
            ..
        } = *self;
        if let Some(controller) = &map.controller {
            return controller.prepare(self);
        }
        let backend = self.map.sv_backend(flags)?;
        let design = self.inspect_sv(flags, include_dirs)?;
        let top = &design.project.top.name;
        let include_args = design.include_args.clone();
        let ports::Validated {
            check_timescales,
            real,
            ..
        } = &design.ports;
        let verilator = matches!(backend, Backend::Verilator(_));
        if verilator && !map.rtl.is_empty() {
            crate::outcome::field(
                "observe_logic",
                crate::quoted("two-state (Verilator, X/Z unavailable)"),
            );
        }
        let vpi_template;
        let template = if verilator {
            include_str!("cosim/dpi_harness.sv.in")
        } else if self.vpi && !map.rtl.is_empty() {
            // The shim alone owns observations. Leave no SV callbacks or
            // ACK-delay flushes in the VPI harness.
            vpi_template = mode
                .template()
                .replace("@OBSERVER@", "")
                .replace("@OBS_FLUSH@", "");
            &vpi_template
        } else {
            mode.template()
        };
        let mut sv = harness(map, top, real, stop, template, quantum, period);
        if verilator && map.udn != 0 {
            // DPI requests arrive after initial combinational evaluation.
            // Verilator has no inactive #0 region.
            sv = sv.replace("#0; if (cup", "if (cup");
        }
        let (dir, vpi, sv) = if self.vpi {
            #[cfg(unix)]
            {
                use crate::digital::vpi;
                let Backend::Sv(backend) = &backend else {
                    return Err("--sync vpi does not support Verilator".into());
                };
                let dir = vpi::private_dir()?;
                let schema = self.vpi_schema();
                if schema.observe {
                    map.write_observer(&dir.0)?;
                }
                let lib = vpi::compile(
                    &dir,
                    backend,
                    &[
                        format!("-DOFFER=\"{}\"", map.peer_offer(quantum)),
                        format!("-DDIGEST=\"{}\"", layout_digest(&map.peer_offer(quantum))),
                        format!("-DEVENT={}", u8::from(schema.event)),
                        format!("-DMAX_DELTAS={MAX_DELTAS}"),
                        map.capture.as_ref().map_or_else(
                            || "-UADC_CODE".into(),
                            |adc| format!("-DADC_CODE=\"zams_cosim_harness.dut.{}\"", adc.code),
                        ),
                        format!("-DQUANTUM={}", quantum.fs()),
                        format!("-DDRIVES={}", schema.drives),
                        format!("-DSENSES={}", map.input_width()),
                        format!("-DSPLIT={}", u8::from(schema.split)),
                        format!("-DREAL_IN={}", map.a2d_real.len()),
                        format!("-DREAL_OUT={}", schema.real_out),
                        format!(
                            "-DOBS_WIDTH={}",
                            if schema.observe {
                                port_schema::PortSchema::MAX_WIDTH
                            } else {
                                0
                            }
                        ),
                    ],
                )?;
                (dir, Some((lib, schema)), format!("`define ZAMS_VPI\n{sv}"))
            }
            #[cfg(not(unix))]
            return Err("--sync vpi requires Unix".into());
        } else {
            (Scratch::new()?, None, sv)
        };
        // An SV-top command wrapper can compile these siblings instead of
        // cosim.sv. Keep the existing command argument list unchanged.
        if verilator
            || (matches!(backend, Backend::Sv(DigitalBackend::Cmd(_)))
                && mode == Mode::Event
                && map.udn == 0)
        {
            dpi::write(
                &dir.0,
                map,
                stop,
                quantum,
                if mode == Mode::Sampled { period } else { 0 },
            )?;
        }
        let wrapper = dir.0.join("cosim.sv");
        fs::write(&wrapper, sv)?;
        let files = design.ports.dut_sources(&dir.0, map, verilator)?;
        let mut sources: Vec<_> = files.iter().map(PathBuf::as_path).collect();
        sources.push(&wrapper);
        let harness_top = "zams_cosim_harness";
        let backend = match backend {
            Backend::Sv(backend) => backend,
            Backend::Verilator(compiler) => {
                let program = dpi::build(
                    &compiler,
                    &dir.0,
                    harness_top,
                    &sources,
                    &include_args,
                    design.ports.dpi_timing,
                )?;
                return backend::peer(dir, program, harness_top, Vec::new(), self.stop_fs());
            }
        };
        if map.udn != 0 && !map.portable_udn() {
            check_native_udn(&backend, &dir)?;
        }
        let prepared = backend.prepare(
            dir,
            harness_top,
            &sources,
            Some(BoundaryRun {
                stop_fs: self.stop_fs(),
                check_timescales: check_timescales.clone(),
                vhdl: design.project.has(Language::Vhdl),
                include_args,
                vpi,
            }),
        );
        if map.portable_udn() {
            prepared
                .map_err(|e| format!("COSIM-UDN-BACKEND: compiling lowered norton_net: {e}").into())
        } else {
            prepared
        }
    }

    /// Run a fresh trial against a previously compiled peer. Scalar workers pass None.
    pub(crate) fn run(
        &self,
        runner: &PreparedSv,
        mut trial: Trial<'_>,
        recording: Option<&mut CliRecording>,
    ) -> Result<TrialResult> {
        trial
            .circuit
            .power
            .check_peer(&self.map, recording.as_ref().is_some_and(|r| r.held_drive))?;
        if recording.is_some() {
            crate::outcome::phase(crate::Exit::Exec);
        }
        let mut floor = None;
        if let Some(circuit) = trial.floor.take() {
            let companion = Trial {
                circuit,
                decks: trial.decks,
                count_phases: trial.count_phases,
                key: String::new(),
                replay: None,
                floor: None,
            };
            floor = Some(exchange(self, runner, companion, None, true)?);
        }
        let mut result = exchange(self, runner, trial, recording, false)?;
        let floor = floor.and_then(|quiet| {
            if let (Some(counts), Some(other)) = (&mut result.counters, quiet.counters) {
                counts.merge(other);
            }
            quiet.jitter
        });
        let start = result.values.len();
        if let Some(measured) = &result.jitter {
            result
                .values
                .extend(measured.report(floor.as_ref().unwrap_or(measured)));
        }
        result.unresolved(start..result.values.len(), !self.map.report_only);
        Ok(result)
    }

    /// Refine this corner's accepted mesh without replacing its scalars or hashes.
    pub(crate) fn verify_timing(
        &self,
        decks: &[(String, LoadedDeck)],
        flags: &Flags,
        runner: &PreparedSv,
        coarse: &mut TrialResult,
    ) -> Result<()> {
        let trial = self.bind_with_steps(decks, flags, false, 0, Some(&coarse.max_steps), None)?;
        let reference = self.run(runner, trial, None)?;
        // The same bound map emits timing limits in declaration order on both runs.
        if coarse.timing_count != reference.timing_count {
            return Err("timing check count changed at half step".into());
        }
        for (check, other) in coarse.checks.iter_mut().zip(reference.timing_checks()) {
            if check.name != other.name || check.kind != other.kind {
                return Err(format!("missing timing check {} at half step", check.name).into());
            }
            if let Some((a, b)) = check.margin.zip(other.margin) {
                // We report the coarse slack. At half step its leading error is
                // 2x the change for Euler and 4/3x for second order. As in EM/IR,
                // allow extra room for moving extrema and timestamp roundoff.
                let uncertainty = 4. * (a - b).abs() + 64. * f64::EPSILON * self.end;
                check.uncertainty = Some(uncertainty);
                if a.abs() <= uncertainty {
                    check.exit = crate::Exit::Inconclusive;
                    check.reason = Some("slack within timing uncertainty".into());
                }
            } else if check.margin != other.margin || check.exit != other.exit {
                check.exit = crate::Exit::Inconclusive;
                check.reason = Some("capture changed at half step".into());
            }
        }
        Ok(())
    }
}

enum RecordingMode {
    Publish,
    Stage(Option<Vec<u8>>),
    Verify,
}

pub(crate) struct CliRecording {
    held_drive: bool,
    peer: Option<branch::Peer>,
    requested: bool,
    files: Option<output::Recordings>,
    save: Option<checkpoint::Save>,
    profile: Option<Profile>,
    mode: RecordingMode,
}

impl CliRecording {
    fn new(
        flags: &Flags,
        mut save: Option<checkpoint::Save>,
        profile: Profile,
        session: &Session,
        files: Option<output::Recordings>,
    ) -> Result<Self> {
        let quantum = session.quantum;
        let stop = session.stop;
        if let Some(save) = &mut save {
            save.target = match save.seconds {
                Some(t) => quantum
                    .decimal_tick(t)
                    .ok_or("--save-at requires a whole tick in range")?,
                None => stop.0,
            };
            if save.target > stop.0 {
                return Err("--save-at exceeds transient stop".into());
            }
        }
        Ok(Self {
            held_drive: flags.contains_key("--held-drive"),
            peer: None,
            requested: files.is_some(),
            files,
            save,
            profile: Some(profile),
            mode: if flags.contains_key("--incremental") {
                RecordingMode::Stage(flags.contains_key("--verify-cold").then(Vec::new))
            } else {
                RecordingMode::Publish
            },
        })
    }
}

#[derive(Debug, PartialEq)]
pub(crate) struct TrialResult {
    pub unresolved_scalars: bool,
    max_steps: Vec<f64>,
    timing_count: usize,
    four: Vec<crate::four::Spectrum>,
    pub checks: Vec<crate::outcome::Check>,
    pub counters: Option<PhaseCounters>,
    jitter: Option<jitter::Statistics>,
    pub values: Vec<(String, Option<f64>)>,
    pub trajectory_hash: u64,
    pub event_hash: u64,
}

impl TrialResult {
    pub(crate) fn timing_checks(&self) -> &[crate::outcome::Check] {
        &self.checks[..self.timing_count]
    }

    pub(crate) fn verdicts(&self, point: Option<usize>) {
        for mut check in self.checks.iter().cloned() {
            check.point = point;
            if check.exit != crate::Exit::Ok {
                let prefix = point.map_or_else(String::new, |p| format!("cosim sweep point {p}: "));
                let _ = writeln!(
                    std::io::stderr(),
                    "{prefix}{}: {}{}",
                    check.name,
                    check.exit.status(true),
                    if check.binding { "" } else { " (report only)" }
                );
            }
            crate::outcome::check(check);
        }
    }
    fn unresolved(&mut self, range: std::ops::Range<usize>, binding: bool) {
        for (name, value) in &self.values[range] {
            if value.is_none() {
                self.unresolved_scalars |= binding;
                let mut check =
                    crate::outcome::Check::new(name, "measurement", crate::Exit::Inconclusive);
                check.binding = binding;
                self.checks.push(check);
            }
        }
    }
}

pub(crate) struct Trial<'a> {
    count_phases: bool,
    floor: Option<Circuit<'a>>,
    decks: &'a [(String, LoadedDeck)],
    circuit: Circuit<'a>,
    key: String,
    replay: Option<checkpoint::Replay>,
}

impl Trial<'_> {
    pub(crate) fn uncertainty_labels(&self) -> impl Iterator<Item = String> + '_ {
        self.circuit
            .scalars
            .timing
            .iter()
            .flat_map(timing::Check::uncertainty_labels)
    }
}

impl Session {
    pub(crate) fn bind<'a>(
        &self,
        decks: &'a [(String, LoadedDeck)],
        flags: &Flags,
        save: bool,
        run: u64,
    ) -> Result<Trial<'a>> {
        self.bind_with_steps(decks, flags, save, run, None, None)
    }

    fn bind_with_steps<'a>(
        &self,
        decks: &'a [(String, LoadedDeck)],
        flags: &Flags,
        save: bool,
        run: u64,
        coarse_steps: Option<&[f64]>,
        includes: Option<&[PathBuf]>,
    ) -> Result<Trial<'a>> {
        let Self {
            ref map,
            end,
            quantum,
            stop,
            mode,
            adaptive,
            ..
        } = *self;
        if save {
            map.check_save()?;
        }
        let replay = flags
            .get("--restart")
            .map(|path| checkpoint::Replay::load(Path::new(path)))
            .transpose()?;
        let named_islands = !map.islands.is_empty();
        let mut inputs = Vec::new();
        let mut keys = Vec::new();
        for (name, deck) in decks {
            if (save || replay.is_some()) && !deck.four.is_empty() {
                return Err(crate::outcome::input(
                    ".four is unsupported with cosim checkpoints or incremental replay",
                ));
            }
            let mut config = configure(deck, flags, end)?;
            if let Some(cap) = map.timing_max_step {
                config.max_step = config.max_step.min(cap);
            }
            if let Some(steps) = coarse_steps {
                // The longest step can be in a quiet interval. Also refine
                // startup, the sqrt(reltol) ramp bound and the adaptive LTE
                // budget (a cubic local defect falls eightfold at half step).
                let used = steps[inputs.len()];
                if used > 0. {
                    config.max_step = config.max_step.min(used);
                }
                config.max_step *= 0.5;
                if config.max_step < config.min_step {
                    return Err(
                        "--verify-timing would require a step below the solver minimum".into(),
                    );
                }
                config.initial_step = (0.5 * config.initial_step).max(config.min_step);
                config.rtol *= 0.25;
                // Use the stricter default of 1 for both restart and history
                // steps. SpiceTrap otherwise relaxes the latter to 7.
                config.trtol = Some(config.trtol.unwrap_or(1.) * 0.125);
            }
            crate::sim::noise::seed_trial(&mut config, run);
            if named_islands {
                config.white_noise_seed = config
                    .white_noise_seed
                    .map(|base| islands::noise_seed(base, name));
            }
            if save || replay.is_some() {
                keys.push(checkpoint::identity(
                    deck,
                    &map.structure_sha256,
                    mode,
                    adaptive,
                    &config,
                    quantum.fs(),
                    flags,
                )?);
            }
            inputs.push((name.as_str(), deck, config));
        }
        let key = match keys.len() {
            n if named_islands && n > 0 => {
                // Ordered fixed-width digests bind each island to its parsed map
                // declaration. Version the named stream and native solve policy.
                crate::compile::digest(format!("named-islands-1\n{}", keys.concat()).as_bytes())?
            }
            0 => String::new(),
            1 => keys.pop().unwrap(),
            _ => crate::compile::digest(keys.concat().as_bytes())?,
        };
        let key = jitter::checkpoint_key(key, map.jitter.is_some(), replay.as_ref())?;
        if let Some(prefix) = &replay {
            prefix.check_identity(
                &key,
                (!flags.contains_key("--no-wave")).then_some(map.observe_sha256.as_str()),
            )?;
            prefix.cut.check_backend(self.backend_id(flags)?)?;
        }
        // Vector inspection may invoke the SV preprocessor. Validate the checkpoint
        // first, but resolve packed ranges before Circuit::new builds bit labels.
        if let Some(includes) = includes {
            self.prepare_vector_labels(flags, includes)?;
        }
        let start = |inputs| -> Result<_> {
            let mut circuit = Circuit::new(inputs, map, stop, mode, quantum, named_islands, flags)?;
            circuit
                .power
                .bind_snapshots(
                    &self.snapshots,
                    &circuit.scalars.groups,
                    if mode == Mode::Sampled {
                        self.period.saturating_mul(quantum.fs())
                    } else {
                        quantum.fs()
                    },
                    self.stop_fs(),
                )
                .map_err(crate::outcome::input)?;
            Ok(circuit)
        };
        let mut floor = if map.jitter.is_some()
            && inputs
                .iter()
                .any(|(_, _, c)| c.noise_fmax.is_some() && c.noise_scale != 0.)
        {
            let mut quiet = inputs.clone();
            for (_, _, config) in &mut quiet {
                // The bridge keeps the noise clock and its history restarts at zero gain.
                config.noise_scale = 0.;
            }
            Some(start(quiet)?)
        } else {
            None
        };
        let mut circuit = start(inputs)?;
        if circuit.power.needs_proof() {
            if let Some(includes) = includes {
                if map.controller.is_none() {
                    self.inspect_sv(flags, includes)?;
                }
                circuit
                    .power
                    .check_peer(map, flags.contains_key("--held-drive"))?;
            }
        }
        stim::bind(self, flags, replay.as_ref(), &mut circuit, floor.as_mut())?;
        Ok(Trial {
            count_phases: flags.contains_key("--phase-counters"),
            floor,
            decks,
            circuit,
            key,
            replay,
        })
    }
}

fn exchange(
    session: &Session,
    runner: &PreparedSv,
    trial: Trial,
    mut recording: Option<&mut CliRecording>,
    floor_only: bool,
) -> Result<TrialResult> {
    let Session {
        ref map,
        stop,
        period,
        quantum,
        mode,
        adaptive,
        ..
    } = *session;
    let mut profile = recording
        .as_mut()
        .and_then(|r| r.profile.take())
        .unwrap_or_else(|| Profile::new(false));
    let mut save = recording.as_mut().and_then(|r| r.save.take());
    let Trial {
        decks,
        mut circuit,
        key,
        mut replay,
        ..
    } = trial;
    let mut cut = replay.as_ref().map(|r| r.cut.clone());
    circuit.power.recording(save.is_some());
    let starts = trial.count_phases.then(|| {
        (0..decks.len())
            .map(|i| crate::sim::TransientStart::capture(circuit.bridge.solver().group(i).unwrap()))
            .collect::<Vec<_>>()
    });
    let files = recording.as_ref().and_then(|r| r.files.as_ref());
    let wave_file = files.map(output::Recordings::wave);
    let event_file = files.map(output::Recordings::events);
    let mut observations = observe::Log::new(map, files.and_then(output::Recordings::observe))
        .map_err(crate::outcome::output)?;
    let mut wave = wave_file
        .as_ref()
        .map(|p| {
            let file = File::options()
                .create(true)
                .truncate(true)
                .write(true)
                .read(true)
                .open(p)?;
            zwf::Writer::new(file, &circuit.schema())
        })
        .transpose()?;
    let mut log = EventLog {
        pending: None,
        out: event_file
            .as_ref()
            .map(File::create)
            .transpose()?
            .map(BufWriter::new),
        hash: FNV_OFFSET,
    };
    let mut discard = std::io::sink();
    let mut stdout = crate::outcome::stdout();
    let mut stderr = std::io::stderr();
    // Keep each attempt private so a divergent replay cannot leak output
    // into the retry, and a failed cold check never reports staged hashes.
    let mut staged = Vec::new();
    let out: &mut dyn Write = match recording.as_ref().map(|r| &r.mode) {
        Some(RecordingMode::Stage(Some(_))) => &mut staged,
        // Only the scalar report belongs in the JSON command body. DUT
        // bytes and optional island/profile reports can have any syntax.
        Some(RecordingMode::Publish | RecordingMode::Stage(None)) if crate::outcome::json() => {
            &mut stderr
        }
        Some(RecordingMode::Publish | RecordingMode::Stage(_)) => &mut stdout,
        Some(RecordingMode::Verify) | None => &mut discard,
    };
    out.write_all(&std::mem::take(&mut circuit.island_report))?;
    if replay.is_none() {
        if quantum != Tick::Ps {
            log.append(&format!("#tick_fs={}\n", quantum.fs()))?;
        }
        for (i, &bit) in circuit.senses.iter().enumerate() {
            if circuit.power.receive(circuit.drives.len() + i, bit) {
                continue;
            }
            log.event(
                PhysTime(0),
                "a2d",
                &circuit.labels[circuit.drives.len() + i],
                bit,
            )?;
        }
    }
    // An OPEN may preempt the reservation. Its postponed drive frame must
    // then match that exact tick. None denotes the final ACK.
    let mut allowed = Some(0..=0);
    let mut awaiting_drives = false;
    let mut awaiting_cut_obs = false;
    let uniform = (!adaptive).then_some(period);
    if circuit.producers.len() > 1 {
        if let Some(period) = uniform {
            // Bound the complete public interval, including private renewals.
            circuit.reservation_ticks = circuit
                .reservation_ticks
                .min(recording::uniform_window(circuit.voltages.len(), period));
        }
    }
    let mut interval: Option<(Vec<f64>, Vec<AmsBoundaryEvent>)> = None;
    let mut peak_history = circuit.bridge.solver().max_history_len();
    let mut ipc_exchanges = 0_u64;
    let mut pending_blank: &[u8] = b"";
    let mut advertised = false;
    // A zero-delay controller cannot preempt a grant. Its explicit event
    // protocol accepts only public deadlines, so service private renewals
    // locally through the same checked journal path as an SV peer.
    let external = map.controller.is_some();
    let zero_delay = external && mode == Mode::Event;
    let mut renewable = zero_delay && replay.as_ref().is_none_or(|p| p.wire.renewals());
    if renewable {
        if let Some(save) = &mut save {
            save.wire.enable_renewals();
        }
    }
    let pending_renewal = std::cell::Cell::new(None);
    let defer = |ack: &str| -> Result<bool> {
        if zero_delay {
            if let Some(deadline) = ack.strip_prefix('-') {
                pending_renewal.set(Some(deadline.parse::<u64>()?));
                return Ok(true);
            }
        }
        Ok(false)
    };
    let mut slice = STEP_BUDGET;
    let mut grant = Grant::new(SvTick(0), Cause::Startup);
    let mut causes = BTreeMap::<Cause, u64>::new();
    let mut private_renewals = 0_u64;
    profile.switch(Phase::SvWaitIo);
    let offer = map.peer_offer(quantum);
    let digest = layout_digest(&offer);
    let mut handshake = if external { 2 } else { 0 };
    let limit = if map.rtl.is_empty() {
        session.frame_limit().max(offer.len() + 2).max(100)
    } else {
        64 * 1024 * 1024
    };
    let scalar_only = recording.is_none();
    let mute = session.vpi && replay.is_some();
    let mut need_canary = map.udn != 0 && !session.vpi;
    let mut answer = String::with_capacity(map.input_width().max(21));
    let mut xezim_revision = false;
    let mut messages = pipe::DutMessages::new(runner, scalar_only);
    // Incremental mode may discard a mismatched journal and retry cold.
    // A transport failure during the same replay must remain fatal.
    let divergence = |e: Box<dyn std::error::Error>| -> Box<dyn std::error::Error> {
        if e.is::<checkpoint::RestoreError>() || e.is::<jitter::SpecMismatch>() {
            e
        } else {
            checkpoint::RestoreError::Diverged(e.to_string()).into()
        }
    };
    let mut recent = Vec::<String>::new();
    let mut handle = |output: PeerOutput, reply: &mut Option<Box<dyn Write>>| -> Result<()> {
        let mut dut = |bytes: &[u8], whole_line: bool| -> Result<()> {
            // Compiled Xezim images print engine messages even in quiet
            // mode. Only a git line immediately after the banner belongs
            // to the engine. Pass arbitrary DUT bytes through unchanged.
            if runner.xezim && whole_line {
                let line = bytes.trim_ascii_end();
                let revision = std::mem::take(&mut xezim_revision);
                if line.starts_with(b"=== xezim ") && line.ends_with(b" ===") {
                    xezim_revision = true;
                    return Ok(());
                }
                if (revision && line.starts_with(b"git "))
                    || (line.starts_with(b"Simulation finished at time ")
                        && line.ends_with(b" ($finish called)"))
                {
                    return Ok(());
                }
            }
            if replay.is_some() {
                // A single flipped bit in a replay tag can leave the peer
                // waiting for stdin. Check the original bytes, never a tail.
                let tag = b"ZAMS_COSIM ";
                if whole_line
                    && bytes.get(..tag.len()).is_some_and(|prefix| {
                        prefix
                            .iter()
                            .zip(tag)
                            .map(|(a, b)| (a ^ b).count_ones())
                            .sum::<u32>()
                            == 1
                    })
                    && bytes.get(tag.len()).is_some_and(u8::is_ascii_digit)
                {
                    return Err("damaged SV frame header".into());
                }
                return messages.observe_replay(bytes);
            }
            // Generated frames start with a newline to terminate $write.
            // Suppress just that separator, preserving DUT line endings.
            out.write_all(pending_blank)?;
            pending_blank = match bytes {
                b"\n" if whole_line => b"\n",
                b"\r\n" if whole_line => b"\r\n",
                _ => {
                    out.write_all(bytes)?;
                    messages.observe(bytes)?;
                    b""
                }
            };
            Ok(())
        };
        let raw = match output {
            PeerOutput::Line(raw) => raw,
            PeerOutput::Text(line) => return dut(line, true),
            PeerOutput::Chunk(bytes) => return dut(bytes, false),
        };
        let line = crate::digital::line_body(raw);
        let ending = if cfg!(windows) && raw.ends_with('\n') {
            1
        } else {
            raw.len() - line.len()
        };
        if let Some(obs) = line.strip_prefix("ZAMS_COSIM_OBS ") {
            if session.vpi {
                if let Some(time) = obs.strip_prefix("INCOMPLETE ") {
                    return Err(format!("incomplete final VPI observation at {time} fs").into());
                }
                if let Some(schema) = obs.strip_prefix("SCHEMA ") {
                    if handshake != 2 || observations.schema.is_some() {
                        return Err("unexpected VPI observation schema".into());
                    }
                    observations.schema = Some(map.resolve_observer(schema)?);
                    return Ok(());
                }
            }
            pending_blank = b"";
            observations.frame(obs, quantum.fs())?;
            if awaiting_cut_obs {
                return Err(held::Detached.into());
            }
            return Ok(());
        }
        if awaiting_cut_obs {
            return Err("missing final OBS frame".into());
        }
        if line.starts_with(RUNNER_PREFIX) {
            controller::check_protocol(line.as_bytes())?;
            if handshake == 0 && line == offer {
                let pipe = reply.as_mut().ok_or("cosim handshake pipe closed")?;
                writeln!(pipe, "{digest}")?;
                pipe.flush()?;
                handshake = 1;
            } else if handshake == 1 && line.strip_prefix("ZAMS_COSIM_RUNNER_V4 ") == Some(&digest)
            {
                handshake = 2;
            } else {
                return Err("runner protocol mismatch: expected V4 layout and digest".into());
            }
            pending_blank = b"";
            return Ok(());
        }
        if session.vpi && !map.rtl.is_empty() && observations.schema.is_none() {
            return Err("missing VPI observation startup schema".into());
        }
        if session.vpi && raw.len() > session.frame_limit() {
            return Err("SV protocol line exceeds frame size limit".into());
        }
        if need_canary && line == "ZAMS_COSIM_UDN_V4" {
            need_canary = false;
            pending_blank = b"";
            return Ok(());
        }
        if handshake != 2 {
            return Err("runner protocol mismatch before first Sense".into());
        }
        if let Some(bits) = line
            .strip_prefix(SV_TAG)
            .and_then(|s| s.strip_prefix("_OSC "))
        {
            if recent.len() >= 4
                || bits.len() != width(&map.d2a).max(1)
                || !bits.bytes().all(|b| b"01xz".contains(&b))
            {
                return Err("invalid oscillation sample".into());
            }
            recent.push(bits.into());
            pending_blank = b"";
            return Ok(());
        }
        if !recent.is_empty() && (recent.len() != 4 || !line.ends_with(" UNSETTLED")) {
            return Err("expected UNSETTLED after oscillation samples".into());
        }
        if line == "ZAMS_COSIM_RENEW_V4" {
            if mode != Mode::Event || advertised || awaiting_drives || ipc_exchanges != 0 {
                return Err("unexpected cosim renewal advertisement".into());
            }
            advertised = true;
            renewable = replay.as_ref().is_none_or(|p| p.wire.renewals());
            if renewable && !zero_delay {
                if let Some(save) = &mut save {
                    save.wire.enable_renewals();
                }
            }
            pending_blank = b"";
            return Ok(());
        }
        let Some(frame) = line.strip_prefix("ZAMS_COSIM ") else {
            return Err("invalid SV protocol frame header".into());
        };
        pending_blank = b"";
        // Verilator primes real inputs in the first idle eval. The resolver
        // can only be checked after that eval settles, before the first DRIVE.
        if need_canary
            && !(frame == "0"
                && !awaiting_drives
                && ipc_exchanges == 0
                && !runner.xezim
                && map.design.get().is_some_and(|d| d.early_real))
        {
            return Err("unexpected cosim frame".into());
        }
        let (time, drives) = frame
            .split_once(' ')
            .map_or((frame, None), |(t, b)| (t, Some(b)));
        if time.is_empty() || !time.bytes().all(|b| b.is_ascii_digit()) {
            return Err("invalid SV protocol tick (expected unsigned decimal SV tick)".into());
        }
        let tick: u64 = time.parse()?;
        let renewal = drives == Some("RENEW");
        let witness = if let Some(prefix) = &mut replay {
            if prefix.wire.renewals() && !renewable {
                return Err("missing cosim renewal advertisement".into());
            }
            if !external && !renewal {
                let split = !map.io.is_empty();
                let adc = map.capture.is_some();
                let words = map.drive_words().count() + 1 + 2 * (split as usize + adc as usize);
                if drives.is_some() != awaiting_drives
                    || drives.is_some_and(|s| s.split(' ').count() != words)
                {
                    return Err("invalid replay frame layout".into());
                }
                controller::validate_frame(frame, width(&map.d2a), split, adc)?;
            }
            let expected = prefix.wire.verify(frame, ending, awaiting_drives);
            Some(expected.map_err(divergence)?)
        } else {
            None
        };
        if drives.is_none() {
            observations.open(tick)?;
        } else if session.vpi && observations.pending() && drives != Some("UNSETTLED") {
            return Err("missing settled VPI OBS frame before DRIVE".into());
        }
        // Validate live ordering before sampling the ADC or changing any
        // latches. A replayed prefix has already been checked by the journal.
        if witness.is_none() && !renewal {
            let early_osc = drives == Some("UNSETTLED");
            if !allowed.as_ref().is_some_and(|range| range.contains(&tick))
                || (drives.is_some() != awaiting_drives && !early_osc)
            {
                let expected = if awaiting_drives { "DRIVE" } else { "OPEN" };
                return Err(format!(
                    "unexpected cosim frame {frame:?}, expected {expected}, allowed ticks {allowed:?}"
                ).into());
            }
        }
        // Rebuild the aperture from the replayed DRIVE prefix as well. The
        // checkpoint transcript verifies the original frame, including the ADC.
        let drives = match (&map.capture, drives) {
            (Some(_), Some(bits)) if awaiting_drives && !renewal && bits != "UNSETTLED" => {
                let (pins, strobe, code) = adc::split_frame(bits)?;
                if !floor_only {
                    if let Some(adc) = &mut circuit.scalars.adc {
                        adc.observe(tick, strobe, code)?;
                    }
                }
                Some(pins)
            }
            _ => drives,
        };
        if let (Some(prefix), Some(answer)) = (&replay, &witness) {
            if !prefix.wire.done() {
                if external && !awaiting_drives && !renewal {
                    controller::validate_senses(answer, map.input_width())?;
                }
                if !(awaiting_drives || renewal) || !defer(answer)? {
                    session.send_replay_reply(
                        reply.as_mut().ok_or("cosim pipe closed")?,
                        answer,
                        tick,
                        awaiting_drives || renewal,
                    )?;
                }
                if let Some(save) = &mut save {
                    save.wire.record(frame, ending, answer)?;
                }
                if renewal {
                    private_renewals += 1;
                } else {
                    if awaiting_drives {
                        ipc_exchanges += 1;
                        *causes.entry(Cause::Replay).or_default() += 1;
                    }
                    awaiting_drives = !awaiting_drives;
                }
                return Ok(());
            }
            if !awaiting_drives {
                return Err("checkpoint ends at OPEN".into());
            }
        }
        let pipe = reply.as_mut().ok_or("cosim pipe closed")?;
        if renewal {
            if !renewable || awaiting_drives || grant.cause != Cause::Private || tick != grant.tick
            {
                return Err(format!("unexpected private renewal at tick {tick}").into());
            }
            profile.switch(Phase::AnalogReserve);
            slice = (slice * 2).min(STEP_BUDGET);
            grant = circuit.reserve(stop, Cause::Stop, Some((tick, slice)))?;
            profile.switch(Phase::SvWaitIo);
            grant = circuit.host.clamp(tick, grant);
            let ack = grant.ack(&mut answer);
            if let Some(save) = &mut save {
                save.wire.record(frame, ending, ack)?;
            }
            private_renewals += 1;
            // A drive in a later delta of this same time slot is a public OPEN.
            allowed = Some(tick..=grant.tick);
            if !defer(ack)? {
                send_reply(pipe, ack, tick, quantum)?;
            }
            return Ok(());
        }
        if let Some(bits) = drives {
            if bits == "UNSETTLED" {
                let time = quantum.display(tick);
                let width = width(&map.d2a);
                let samples = circuit.labels[..width]
                    .iter()
                    .enumerate()
                    .map(|(i, label)| {
                        let values = recent
                            .iter()
                            .map(|bits| bits.as_bytes()[width - 1 - i] as char)
                            .collect();
                        (label.as_str(), values)
                    });
                let detail = zams_cli::oscillation::detail(&time, MAX_DELTAS, samples);
                return Err(
                    format!("COSIM-OSC: cosim drives did not settle at {time}\n{detail}").into(),
                );
            }
            let deliver_next = if let Some(prefix) = &mut replay {
                if save.as_ref().is_some_and(|s| s.target < tick) {
                    return Err("--save-at precedes the restored boundary".into());
                }
                let grid = (!adaptive).then_some((period, stop));
                if let Some(writer) = &mut wave {
                    prefix
                        .install(&mut circuit, tick, grid, writer, &mut log)
                        .map_err(divergence)?
                } else {
                    // Replay validates both prefixes and restores the event hash.
                    // Its File-based writers are needed only during installation.
                    let null = File::options().write(true).open(if cfg!(windows) {
                        "NUL"
                    } else {
                        "/dev/null"
                    })?;
                    let mut sink = zwf::Writer::new(null.try_clone()?, &circuit.schema())?;
                    log.out = Some(BufWriter::new(null));
                    let deliver = prefix.install(&mut circuit, tick, grid, &mut sink, &mut log)?;
                    log.out = None;
                    deliver
                }
            } else {
                profile.switch(Phase::AnalogSettle);
                let result = circuit.drive(SvTick(tick), bits, &mut log)?;
                profile.switch(Phase::GridSealRecord);
                if let (Mode::Event, Some(period), Some(writer)) = (mode, uniform, wave.as_mut()) {
                    circuit.revise_uniform(writer, period)?;
                }
                peak_history = peak_history.max(circuit.bridge.solver().max_history_len());
                let before = if let Some((row, events)) = interval.take() {
                    circuit.commit_interval(SvTick(tick), &events, row, wave.as_mut(), uniform)?
                } else {
                    None
                };
                circuit.seal(SvTick(tick))?;
                circuit.check_feedback(SvTick(tick), &result)?;
                ac_stb::Snapshots::capture(&mut circuit, SvTick(tick))?;
                if let Some(wave) = &mut wave {
                    circuit.record(wave, session, before)?;
                }
                result.deliver_next
            };
            if replay.is_some() && recording.as_ref().is_some_and(|r| r.held_drive) {
                replay = None;
                allowed = None;
                ipc_exchanges += 1;
                // The SV strobe precedes OBS, while DPI sends OBS first.
                // Drain the cut's observation without granting another tick.
                if observations.pending() {
                    awaiting_cut_obs = true;
                    return Ok(());
                }
                return Err(held::Detached.into());
            }
            let staged = save
                .as_ref()
                .filter(|s| tick >= s.target)
                .map(|s| {
                    cut = Some(
                        recording
                            .as_ref()
                            .and_then(|r| r.peer.as_ref())
                            .ok_or("missing checkpoint peer")?
                            .cut(s.target, &circuit)?,
                    );
                    checkpoint::Staged::capture(&s.path, &key, &circuit, deliver_next, log.hash)
                        .map_err(crate::outcome::output)
                })
                .transpose()?;
            let deadline = match mode {
                Mode::Sampled => next_tick(tick, period, stop.0, quantum)?.map(|end| {
                    Grant::new(
                        SvTick(end),
                        if end == stop.0 {
                            Cause::Stop
                        } else {
                            Cause::Sample
                        },
                    )
                }),
                Mode::Event if tick == stop.0 => None,
                Mode::Event => {
                    let cap = if deliver_next { SvTick(tick + 1) } else { stop };
                    profile.switch(Phase::AnalogReserve);
                    let cause = if deliver_next {
                        Cause::Delivery
                    } else {
                        Cause::Stop
                    };
                    // After the first rollback, give the peer a short opportunity
                    // to preempt. Each uninterrupted renewal doubles that window.
                    // A sealed checkpoint contains the rollback counter, so the
                    // first grant after restore uses exactly the cold-run budget.
                    slice = if circuit.bridge.solver().metrics().rollback_count > 0 {
                        8
                    } else {
                        STEP_BUDGET
                    };
                    Some(circuit.reserve(cap, cause, renewable.then_some((tick, slice)))?)
                }
            };
            profile.switch(Phase::SvWaitIo);
            if let Some(expected) = witness {
                *causes.entry(Cause::Replay).or_default() += 1;
                stim::verify(deadline, mode, stop, &expected, tick, quantum)?;
            }
            let deadline = deadline.map(|g| circuit.host.clamp(tick, g));
            let ack = stim::ack(deadline, mode, stop, &mut answer);
            if let Some(save) = &mut save {
                save.wire.record(frame, ending, ack)?;
            }
            if let Some(staged) = staged {
                circuit.power.recording(false);
                staged
                    .publish_branch(
                        &save.take().unwrap(),
                        checkpoint::Recordings {
                            wave: wave.as_mut().ok_or("missing checkpoint wave")?,
                            log: &mut log,
                            wave_path: wave_file
                                .as_deref()
                                .ok_or("missing checkpoint wave path")?,
                            event_path: event_file
                                .as_deref()
                                .ok_or("missing checkpoint event path")?,
                        },
                        &cut.as_ref().ok_or("missing cut")?.encode(),
                    )
                    .map_err(crate::outcome::output)?;
                if recording
                    .as_ref()
                    .is_some_and(|r| matches!(r.mode, RecordingMode::Publish))
                {
                    let _ = writeln!(
                        std::io::stderr(),
                        "saved cosim checkpoint at {}",
                        quantum.display(tick)
                    );
                }
            }
            // The cut marker belongs only on the live VPI socket, never in the journal.
            if mute && replay.is_some() {
                pipe.write_all(b"!")?;
            }
            if !defer(ack)? {
                send_reply(pipe, ack, tick, quantum)?;
            }
            replay = None;
            ipc_exchanges += 1;
            allowed = deadline.map(|next| {
                grant = next;
                match mode {
                    Mode::Event => tick + 1..=next.tick,
                    Mode::Sampled => next.tick..=next.tick,
                }
            });
            if allowed.is_none() {
                reply.take();
            }
        } else {
            let cause = if tick != grant.tick || grant.cause == Cause::Private {
                Cause::Digital
            } else {
                grant.cause
            };
            *causes.entry(cause).or_default() += 1;
            profile.switch(Phase::AnalogOpen);
            let events = circuit.open(SvTick(tick))?;
            peak_history = peak_history.max(circuit.bridge.solver().max_history_len());
            let row = if wave.is_some() {
                circuit.interval_row(SvTick(tick), uniform)?
            } else {
                (circuit.sealed.0 != tick && circuit.needs_dense()).then(Vec::new)
            };
            circuit.observe(&events, &mut log)?;
            interval = row.map(|row| (row, events));
            profile.switch(Phase::SvWaitIo);
            circuit.host.open(tick, &mut log)?;
            circuit.power.open(
                circuit.bridge.solver(),
                SvTick(tick),
                quantum,
                &mut circuit.senses,
                &circuit.host.bits,
                &mut log,
            )?;
            circuit.sense_bits(&mut answer)?;
            circuit.rnm.latch_drift(None);
            if external {
                controller::validate_senses(&answer, map.input_width())?;
            }
            if let Some(save) = &mut save {
                save.wire.record(frame, ending, &answer)?;
            }
            send_reply(pipe, &answer, tick, quantum)?;
            allowed = Some(tick..=tick);
        }
        awaiting_drives = !awaiting_drives;
        Ok(())
    };
    let result = if session.vpi {
        #[cfg(unix)]
        {
            let peer = vpi::Peer::start(runner, scalar_only, mute)?;
            let frames = vpi::Frames::new();
            let result = peer.exchange(&frames, session.vpi_schema(), limit, handle);
            frames.finish(result, awaiting_drives)
        }
        #[cfg(not(unix))]
        return Err("--sync vpi requires Unix".into());
    } else {
        let drive_width = width(&map.d2a);
        let mut renewal = String::with_capacity(40);
        // Keep stdin open until the peer has stopped at the cut. In
        // particular, a DPI peer waiting for a grant treats EOF as a
        // truncated reply. Sending a grant would run HDL past the cut.
        let mut held_reply = None;
        pipe::exchange(runner, scalar_only, session, limit, |output, reply| {
            if external
                && !matches!(&output,PeerOutput::Line(line) if line.starts_with("ZAMS_COSIM_OBS "))
            {
                controller::validate_frame(
                    output.controller_frame()?,
                    drive_width,
                    !map.io.is_empty(),
                    map.capture.is_some(),
                )?;
            }
            handle(output, reply).inspect_err(|error| {
                if error.is::<held::Detached>() {
                    held_reply = reply.take();
                }
            })?;
            while let Some(tick) = pending_renewal.take() {
                renewal.clear();
                writeln!(renewal, "ZAMS_COSIM {tick} RENEW")?;
                handle(PeerOutput::Line(&renewal), reply)?;
            }
            Ok(())
        })
    };
    if result.is_err() {
        messages.report_failure();
    }
    let result = match result {
        Err(e) if e.is::<held::Detached>() => {
            held::advance(session, &mut circuit, wave.as_mut(), &mut log)
        }
        other => other,
    };
    if need_canary {
        return Err(format!(
            "COSIM-UDN-BACKEND: missing norton_net runtime canary ({})",
            result
                .err()
                .map_or_else(|| "SV exited".to_owned(), |e| e.to_string())
        )
        .into());
    }
    if replay.is_some() {
        let error = result
            .err()
            .unwrap_or_else(|| "SV stopped before the checkpoint".into());
        // An explicit restore has incompatible input. An incremental run
        // can discard the prefix without changing the execution phase.
        if error.is::<jitter::SpecMismatch>() {
            let mismatch = checkpoint::RestoreError::Diverged(error.to_string());
            return match recording.as_ref().map(|r| &r.mode) {
                Some(RecordingMode::Stage(_)) => Err(mismatch.into()),
                _ => Err(crate::outcome::input(mismatch)),
            };
        }
        if error.is::<checkpoint::RestoreError>() {
            return Err(error);
        }
        return Err(crate::outcome::execution(divergence(error)));
    }
    // Only the scheduler knows the outstanding deadline. Preserve both
    // that context and the transport's typed error for callers.
    let finished: Result<TrialResult> = (|| {
        result.map_err(|mut error| {
            if !map.rtl.is_empty() && ipc_exchanges == 0 {
                return crate::outcome::input(format!("observation elaboration: {error}"));
            }
            // vvp can exit between a frame and our reply. The same failed
            // die can surface at the write or the next read, at different
            // exchange times. Store one stable diagnostic for trial replay.
            // A standalone sweep reports the peer failure and deadline.
            if scalar_only
                && !session.sweep
                && runner.is_icarus_harness()
                && (error.is::<ClosedReply>() || error.is::<PeerEof>())
            {
                return "Icarus stopped before completing the exchange".into();
            }
            if let (Some(range), Some(eof)) = (&allowed, error.downcast_mut::<PeerEof>()) {
                eof.at = Some(quantum.display(*range.end()));
            }
            error
        })?;
        out.write_all(pending_blank)?;
        if let Some(range) = allowed {
            return Err(format!(
                "SV stopped before exchange at {}",
                quantum.display(*range.end())
            )
            .into());
        }
        profile.switch(Phase::GridSealRecord);
        circuit.bridge.solver_mut().finish_transient()?;
        observations.finish()?;
        for check in &mut circuit.scalars.timing {
            check.finish();
        }
        let mut checks: Vec<_> = circuit
            .scalars
            .timing
            .iter()
            .flat_map(|t| t.verdicts(quantum))
            .collect();
        let timing_count = checks.len();
        // Timing columns include unrequested limits and quiet captures.
        // Only the check verdict can distinguish them from unfinished checks.
        let unresolved_scalars = checks
            .iter()
            .any(|c| c.binding && c.exit == crate::Exit::Inconclusive);
        circuit.power.report(&mut checks, map.report_only, out)?;
        if let Some(snapshots) = circuit.ac_stb.take().filter(|_| recording.is_some()) {
            snapshots.report(&mut checks, out)?;
        }
        drift::report(
            map,
            &circuit.rnm.meters,
            &mut checks,
            recording.is_some().then_some(&mut *out),
        )?;
        if observations.overflow {
            let mut check = crate::outcome::Check::new(
                "observe_overflow",
                "observe",
                crate::Exit::Inconclusive,
            );
            check.reason = Some("more than 65536 raw observations in a frame".into());
            checks.push(check);
        }
        let mut four = Vec::new();
        if !floor_only {
            for ((island, _), readings) in
                decks.iter().zip(std::mem::take(&mut circuit.scalars.four))
            {
                for reading in readings {
                    let mut spectrum = reading.finish_committed()?;
                    spectrum.label = qualified(island, &spectrum.label);
                    four.push(spectrum);
                }
            }
        }
        let mut scalars = TrialResult {
            unresolved_scalars,
            max_steps: std::mem::take(&mut circuit.scalars.max_steps),
            timing_count,
            four,
            checks,
            counters: starts.map(|starts| {
                let mut counts = PhaseCounters::default();
                for (i, start) in starts.into_iter().enumerate() {
                    counts.merge(start.counts(circuit.bridge.solver().group(i).unwrap()));
                }
                counts
            }),
            jitter: circuit.scalars.jitter.take().map(|meter| meter.stats),
            values: if floor_only {
                Vec::new()
            } else {
                ScalarSink::finish(&mut circuit, map.adc_fom(), decks)?
            },
            trajectory_hash: circuit.bridge.solver().committed_trajectory_hash(),
            event_hash: log.hash,
        };
        if !floor_only {
            scalars.unresolved(
                0..scalars.values.len() - 4 * circuit.scalars.timing.len(),
                true,
            );
        }
        Ok(scalars)
    })();
    let Some(recording) = recording else {
        return finished;
    };
    if recording.files.is_some()
        && (finished.is_ok() || circuit.sealed.0 > 0)
        && !matches!(
            finished
                .as_ref()
                .err()
                .and_then(|e| e.downcast_ref::<checkpoint::RestoreError>()),
            Some(checkpoint::RestoreError::Diverged(_))
        )
    {
        wave.ok_or("missing recording wave")?
            .finish()
            .map_err(crate::outcome::output)?;
        log.out
            .take()
            .ok_or("missing event log")?
            .flush()
            .map_err(crate::outcome::output)?;
        if recording.requested
            && (matches!(recording.mode, RecordingMode::Publish)
                || (finished.is_err() && matches!(recording.mode, RecordingMode::Stage(_))))
        {
            recording
                .files
                .take()
                .unwrap()
                .publish_prefix(finished.is_ok())?;
        }
    }
    let scalars = finished?;
    if !map.rtl.is_empty() {
        let hash = format!("{:016x}", observations.hash);
        if crate::outcome::json() {
            crate::outcome::field("observe_log_hash", crate::quoted(&hash));
        } else {
            writeln!(out, "observe_log_hash={hash}")?;
        }
    }
    let lte_rejections = (0..decks.len())
        .map(|i| circuit.bridge.solver().group(i).unwrap().stats.lte_rejected)
        .sum();
    profile.report(out, lte_rejections)?;
    circuit.host.report(&causes, out)?;
    if let Some(cut) = cut {
        cut.report(circuit.bridge.solver().metrics().rollback_count, out)?;
    }
    if crate::outcome::json() && !matches!(recording.mode, RecordingMode::Verify) {
        // Use the committed bridge history, excluding speculative rollbacks.
        for i in 0..decks.len() {
            let group = circuit.bridge.solver().group(i).unwrap();
            let policy = crate::sim::report_policy(
                &group.circuit.resolved_policy(&group.config)?,
                false,
                0,
            )?;
            let mut observed = crate::sim::determinism(group);
            observed.thread_count = Some(circuit.workers);
            observed.trajectory_hash = Some(format!("{:016x}", scalars.trajectory_hash));
            crate::outcome::report().observe(Some(policy), observed);
        }
        if !circuit.scalars.timing.is_empty() {
            let details = circuit
                .scalars
                .timing
                .iter()
                .map(|t| t.details(quantum, map.worst))
                .collect::<Vec<_>>()
                .join(",");
            crate::outcome::field("timing", format!("[{details}]"));
        }
        let metrics = circuit.bridge.solver().metrics();
        for (name, value) in [
            ("ipc_exchanges", ipc_exchanges),
            ("peak_history", peak_history as u64),
            ("rollback_count", metrics.rollback_count),
            ("committed_steps", metrics.committed_steps),
            ("wasted_steps", metrics.wasted_steps),
            ("replayed_steps", metrics.replayed_steps),
        ] {
            crate::outcome::field(name, value.to_string());
        }
        crate::outcome::field(
            "committed_trajectory_hash",
            crate::quoted(&format!("{:016x}", scalars.trajectory_hash)),
        );
        crate::outcome::field(
            "event_log_hash",
            crate::quoted(&format!("{:016x}", scalars.event_hash)),
        );
        if let RecordingMode::Stage(Some(buffer)) = &mut recording.mode {
            *buffer = staged;
        }
        return Ok(scalars);
    }
    if map.udn != 0 {
        let mut audit = zams_solve::Conservation::default();
        for i in 0..decks.len() {
            let stats = circuit.bridge.solver().group(i).unwrap().conservation_stats;
            audit.intervals += stats.intervals;
            audit.r_v = audit.r_v.max(stats.r_v);
            audit.r_i = audit.r_i.max(stats.r_i);
            audit.r_q = audit.r_q.max(stats.r_q);
            audit.r_e = audit.r_e.max(stats.r_e);
        }
        writeln!(out, "conservation_intervals={}", audit.intervals)?;
        writeln!(out, "conservation_r_v={:e}", audit.r_v)?;
        writeln!(out, "conservation_r_i={:e}", audit.r_i)?;
        writeln!(out, "conservation_r_q={:e}", audit.r_q)?;
        writeln!(out, "conservation_r_e={:e}", audit.r_e)?;
    }
    let metrics = circuit.bridge.solver().metrics();
    writeln!(out, "rollback_count={}", metrics.rollback_count)?;
    if !map.islands.is_empty() {
        for (i, (name, _)) in decks.iter().enumerate() {
            let group = circuit.bridge.solver().group_metrics(i).unwrap();
            writeln!(
                out,
                "island[{name}].accepted_steps={}",
                group.accepted_steps
            )?;
            writeln!(
                out,
                "island[{name}].rollback_count={}",
                group.rollback_count
            )?;
        }
        writeln!(
            out,
            "cross_island_rollbacks={}",
            circuit.cross_island_rollbacks
        )?;
    }
    writeln!(
        out,
        "mesh_evictions={}",
        circuit.bridge.solver().mesh_evictions()
    )?;
    writeln!(out, "peak_history={peak_history}")?;
    writeln!(out, "wasted_steps={}", metrics.wasted_steps)?;
    writeln!(out, "ipc_exchanges={ipc_exchanges}")?;
    writeln!(out, "private_renewals={private_renewals}")?;
    writeln!(out, "committed_steps={}", metrics.committed_steps)?;
    writeln!(out, "replayed_steps={}", metrics.replayed_steps)?;
    for cause in [
        Cause::Startup,
        Cause::Digital,
        Cause::Crossing,
        Cause::Delivery,
        Cause::Budget,
        Cause::Retry,
        Cause::Sample,
        Cause::Stop,
        Cause::Replay,
    ] {
        writeln!(
            out,
            "exchanges_{}={}",
            format!("{cause:?}").to_lowercase(),
            causes.get(&cause).unwrap_or(&0)
        )?;
    }
    writeln!(
        out,
        "committed_trajectory_hash={:016x}",
        scalars.trajectory_hash
    )?;
    writeln!(out, "event_log_hash={:016x}", scalars.event_hash)?;
    if let RecordingMode::Stage(Some(buffer)) = &mut recording.mode {
        *buffer = staged;
    }
    Ok(scalars)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAR_MAP: &str = r#"{"schema_version":3,"structure":{"captures":{"adc":{"code":"d","strobe":"dv"}}},"report":{"adc_spectrum":{"samples":256,"bin":31}}}"#;

    #[test]
    fn verilator_uses_the_last_definition_of_each_macro() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("project.f");
        fs::write(&path, "+define+CODE=2+code=3+FLAG=0 -f defaults.f dut.sv")?;
        fs::write(dir.0.join("defaults.f"), "-DW=1 -DW=2 +define+EMPTY")?;
        fs::write(dir.0.join("dut.sv"), "module dut; endmodule")?;
        let mut flags = Flags::from([("-f".into(), path.display().to_string())]);
        add_defines(
            &mut flags,
            ["CODE=4", "FLAG", "CODE=5", "EMPTY=", "EXPR=a==b"]
                .map(String::from)
                .into(),
        )?;
        let backend = Backend::Verilator("verilator".into());
        let (_, args) = compile_project(&flags, &[], &backend)?;
        let defines: Vec<_> = args
            .iter()
            .filter_map(|arg| arg.to_str()?.strip_prefix("-D"))
            .collect();
        assert_eq!(
            defines,
            ["code=3", "W=2", "FLAG=1", "CODE=5", "EMPTY=", "EXPR=a==b"]
        );
        Ok(())
    }

    #[test]
    fn trannoise_cosim_resolves_flicker_from_flags_and_cards() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("rc.sp");
        for (card, flag, expected) in [
            ("", false, false),
            ("", true, true),
            (" flicker=no", false, false),
            (" flicker=yes", false, true),
        ] {
            fs::write(
                &path,
                format!("RC\nR1 out 0 1k\nC1 out 0 1p\n.tran 1n 8n\n.trannoise fmax=500meg{card}"),
            )?;
            let mut flags = Flags::new();
            if flag {
                flags.insert("--noise-flicker".into(), String::new());
            }
            let deck = crate::deck::load_cosim_deck(&path, &flags)?;
            let config = configure(&deck, &flags, 8e-9)?;
            assert_eq!(config.noise_fmax, Some(500e6));
            assert_eq!(config.noise_flicker, expected);
        }
        Ok(())
    }

    #[test]
    fn embedded_ie_follows_the_analog_island_without_external_config() -> Result<()> {
        let dir = Scratch::new()?;
        for (name, rhi) in [("core", 60), ("io", 90)] {
            fs::write(
                dir.0.join(format!("{name}.scs")),
                format!("simulator lang=spectre\nR1 (p 0) resistor r=1k\namsd {{ ie rhi={rhi} }}\nrun tran stop=10p"),
            )?;
        }
        let connect = dir.0.join("map.json");
        let flags = Flags::from([("--connect".into(), connect.display().to_string())]);
        fs::write(
            &connect,
            r#"{"schema_version":3,"structure":{"islands":{"core":"core.scs","io":"io.scs"},"ports":{
                "d2a":[{"port":"a","node":"io.p"},{"port":"b","island":"core","node":"p"}]}}}"#,
        )?;
        let (map, _) = standalone(&flags, &[])?;
        assert_eq!(map.d2a[0].electrical.ie.model.rhi, 90.);
        assert_eq!(map.d2a[1].electrical.ie.model.rhi, 60.);

        fs::write(
            &connect,
            r#"{"schema_version":3,"structure":{"islands":{"core":"core.scs","io":"io.scs"},"ports":{
                "d2a":[{"port":"bus","nodes":["io.p","core.p"]}]}}}"#,
        )?;
        let err = standalone(&flags, &[])
            .err()
            .expect("one vector needs one IE model");
        assert!(
            err.to_string()
                .contains("bus spans islands with different IE cards"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn cosim_config_reaches_map_and_deck_view_selection() -> Result<()> {
        let dir = Scratch::new()?;
        let config = dir.0.join("views.cfg");
        let connect = dir.0.join("map.json");
        fs::write(
            dir.0.join("die.sp"),
            "views\n.subckt cell p\nR1 p 0 10\n.ends\n.subckt cell__rtl p\nR1 p 0 42\n.ends\nX1 out cell\n.tran 1n 2n\n.end",
        )?;
        fs::write(
            &connect,
            r#"{"schema_version":3,"structure":{"islands":{"die":"die.sp"},"ports":{"a2d":[{"port":"rx","node":"die.out"}]}}}"#,
        )?;
        let flags = Flags::from([
            ("--config".into(), config.display().to_string()),
            ("--connect".into(), connect.display().to_string()),
        ]);
        for (src, resistance) in [
            (
                "config c; design chip; instance chip.X1 use work.rtl; endconfig",
                42.,
            ),
            (
                r#"{"views":{"X1":{"view":"osdi","fallback":"spice"}}}"#,
                10.,
            ),
        ] {
            fs::write(&config, src)?;
            let (_, decks) = standalone(&flags, &[])?;
            let deck = &decks[0].1;
            assert!(deck
                .inputs
                .contains(&zams_api::clean_canonicalize(&config)?));
            assert_eq!(
                crate::expr::scalar(&deck.elements()[0].args[0])?,
                resistance
            );
        }
        Ok(())
    }

    #[test]
    fn sky130_sar_fft_256_event_frame_golden() -> Result<()> {
        let map = Map::parse(SAR_MAP)?;
        let mut aperture = adc::Aperture::new(map.adc.as_ref().unwrap());
        for i in 0..256 {
            // Synthetic 11-bit bus with folded HD5, a larger unrelated spur
            // at bin 7 and a Nyquist component with single-sided weight.
            let t = std::f64::consts::TAU * i as f64 / 256.;
            let code = (1024.
                + 910. * (31. * t + 0.1).sin()
                + 9. * (155. * t).cos()
                + 13. * (7. * t).sin()
                + if i % 2 == 0 { 4. } else { -4. })
            .floor() as u16;
            let frame = format!("01 1 {code:011b}");
            let (pins, dv, bits) = adc::split_frame(&frame)?;
            assert_eq!(pins, "01");
            aperture.observe(4 * i, "0", "x")?;
            aperture.observe(4 * i + 1, dv, bits)?;
            aperture.observe(4 * i + 2, "1", "x")?;
        }
        // Independent direct DFT of the integer codes with HD2..5 at
        // bins 62, 93, 124 and 101. DC is excluded from the noise power.
        let expected = [
            ("adc_enob", 5.466297097436),
            ("adc_sinad_db", 34.667108526562),
            ("adc_sfdr_dbc", 36.877461074321),
            ("adc_thd_dbc", -40.116791150501),
        ];
        let values = aperture.finish_with_fom(false, None, 1024)?;
        assert_eq!(values.len(), expected.len());
        for ((label, value), (name, reference)) in values.into_iter().zip(expected) {
            assert_eq!(label, name);
            let actual = value.unwrap();
            assert!(
                (actual - reference).abs() < 1e-9,
                "{label}: {actual} vs {reference}"
            );
        }
        Ok(())
    }

    #[test]
    fn sky130_sar_fft_256_incomplete_aperture_golden() -> Result<()> {
        let map = Map::parse(SAR_MAP)?;
        let mut aperture = adc::Aperture::new(map.adc.as_ref().unwrap());
        for i in 0..255 {
            aperture.observe(2 * i, "0", "x")?;
            aperture.observe(2 * i + 1, "1", "10000000000")?;
        }
        assert_eq!(
            aperture
                .finish_with_fom(false, None, 512)
                .unwrap_err()
                .to_string(),
            "incomplete ADC aperture: collected 255 of 256 samples"
        );
        Ok(())
    }

    #[test]
    fn cosim_cli_scalar_output_golden() -> Result<()> {
        let mut out = Vec::new();
        write_scalars(
            &mut out,
            vec![
                ("v(out)".into(), Some(0.125)),
                ("adc_enob".into(), None),
                ("adc_thd_dbc".into(), Some(-40.5)),
            ],
        )?;
        assert_eq!(
            String::from_utf8(out)?,
            concat!(
                "v(out) = 1.25000000000000000e-1\n",
                "adc_enob = unresolved\n",
                "adc_thd_dbc = -4.05000000000000000e1\n",
            )
        );
        Ok(())
    }

    #[test]
    fn cosim_cli_option_errors_golden() {
        for (args, expected) in [
            (["--format", "json"], "unknown option --format"),
            (["--sync", "bad"], "--sync requires sv, vpi or auto"),
        ] {
            assert_eq!(
                run(args.map(String::from).into()).unwrap_err().to_string(),
                expected
            );
        }
    }

    #[test]
    fn wrapper_converts_native_real_only_at_the_dut_boundary() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
            "a2d_real":[{"port":"sense","node":"a"}],
            "d2a_real":[{"port":"drive","r_port":"resistance","node":"b"}]
        }}}"#,
        )?;
        let real = BTreeSet::from(["sense".into(), "drive".into()]);
        for mode in [Mode::Sampled, Mode::Event] {
            let sv = harness(
                &map,
                "model",
                &real,
                SvTick(10),
                mode.template(),
                Tick::Ps,
                1,
            );
            assert!(sv.contains("assign native_sense_0 = $bitstoreal(real_sense_0);"));
            assert!(sv.contains("assign real_drive_0 = $realtobits(native_drive_0);"));
            assert!(sv.contains(".drive(native_drive_0)"));
            assert!(sv.contains(".sense(native_sense_0)"));
            assert!(sv.contains(".resistance(real_drive_1)"));
            assert!(!sv.contains("native_drive_1"));
            assert!(!sv.contains("$bits(dut.drive)"));
            assert!(sv.contains("$bits(dut.resistance)"));
        }
        Ok(())
    }

    #[cfg(not(unix))]
    #[test]
    fn auto_uses_sv_and_explicit_vpi_reports_unsupported() -> Result<()> {
        let mut flags = Flags::from([
            ("--sync".into(), "auto".into()),
            ("--digital-backend".into(), "icarus".into()),
        ]);
        assert!(!Clock::from_flags(&flags)?.vpi);
        flags.insert("--sync".into(), "vpi".into());
        let Err(error) = Clock::from_flags(&flags) else {
            panic!("accepted Unix-only VPI");
        };
        assert_eq!(error.to_string(), "--sync vpi requires Unix");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn auto_restore_uses_only_the_immediate_sync_header() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("image");
        let flags = Flags::from([
            ("--sync".into(), "auto".into()),
            ("--digital-backend".into(), "icarus".into()),
            ("--restart".into(), file.to_string_lossy().into_owned()),
        ]);
        // CKP5 never selects a transport. Auto depends only on the current session.
        fs::write(&file, b"ZAMSCOSIMCKP5")?;
        assert!(Clock::from_flags(&flags)?.vpi);
        fs::write(&file, b"ZAMSCOSIMCKP5sync=sv\n")?;
        assert!(Clock::from_flags(&flags)?.vpi);
        Ok(())
    }

    fn test_island<'a>(deck: &'a LoadedDeck, map: &Map) -> Result<Circuit<'a>> {
        Circuit::new(
            vec![("die", deck, deck.transient_config()?)],
            map,
            SvTick(8),
            Mode::Event,
            Tick::Ps,
            true,
            &Flags::from([("--islands".into(), "report".into())]),
        )
    }

    #[test]
    fn typed_feedback_sees_initial_real_drive() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("loop.sp");
        fs::write(
            &file,
            "feedback\nIbias a 0 0\nRctrl ctrl 0 1\n.tran 1p 8p\n.end",
        )?;
        fs::write(
            dir.0.join("law.va"),
            "module m(inout electrical a,ctrl); analog I(a) <+ V(ctrl)*idt(V(a)); endmodule",
        )?;
        let source = r#"{"schema_version":3,"structure":{"islands":{"die":"loop.sp"},
            "vams":[{"island":"die","typed":"law.va","top":"m"}],"ports":{
            "d2a_real":[{"node":"ctrl","port":"v","r_ohm":1,"dc_v":1}]}}}"#;
        let mut deck = crate::deck::load_cosim_deck(&file, &Flags::new())?;
        let map = Map::parse_at(source, &dir.0)?;
        map.attach_laws("die", &mut deck);
        test_island(&deck, &map)?;
        let released = Map::parse_at(&source.replace(r#","dc_v":1"#, ""), &dir.0)?;
        let err = test_island(&deck, &released).err().unwrap();
        assert!(err.to_string().contains("closed-loop idt"), "{err}");
        Ok(())
    }

    #[test]
    fn drivers_have_private_nets_and_distinct_slots_per_island() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("die.sp");
        fs::write(
            &file,
            "locals\nVdd vdd 0 1\nRtmp tmp 0 1\nRa a 0 1\nRb b 0 1\n.tran 1p 8p\n.end",
        )?;
        for out in ["a", "b"] {
            fs::write(
                dir.0.join(format!("{out}.va")),
                format!(
                    "module m(output electrical {out}); electrical tmp; integer k;
                 analog begin V(tmp) <+ transition(1);
                 @(cross(V(tmp)-0.5)) k=1;
                 V({out}) <+ transition(k); end endmodule"
                ),
            )?;
        }
        let map = Map::parse_at(
            r#"{"schema_version":3,"structure":{"islands":{"die":"die.sp"},
            "vams":[{"island":"die","driver":"a.va","module":"m"},
                    {"island":"die","driver":"b.va","module":"m"}],"ports":{
            "a2d":[{"port":"sense","node":"a"}]}}}"#,
            &dir.0,
        )?;
        let deck = crate::deck::load_cosim_deck(&file, &Flags::new())?;
        let group = islands::Island::new("die", &deck, &map, 3)?;
        let guards = &group.guards;
        assert_ne!(guards[0].pad, guards[1].pad);
        for (i, g) in guards.iter().enumerate() {
            assert_ne!(Some(g.pad), group.builder.probe_node("tmp"));
            assert_eq!((g.part, g.slot, g.driver.net.0), (3, i as u32, i));
            assert_eq!(group.couplings[i][0], g.pad);
        }
        let report = String::from_utf8(test_island(&deck, &map)?.island_report)?;
        assert!(report.contains("islands[die] components=3 "), "{report}");
        Ok(())
    }

    #[test]
    fn timing_joins_physical_pads_but_oe_only_tracks_the_wire() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("die.sp");
        fs::write(
            &file,
            "timing\nVdd vdd 0 1\nRa a 0 1k\nRb b 0 1k\nRp pad 0 1k\n.tran 1p 8p\n.end",
        )?;
        let deck = crate::deck::load_cosim_deck(&file, &Flags::new())?;
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"data","node":"a"},{"port":"clk","node":"b"}],
            "io":[{"out":"o","oe":"enable","in":"sense","node":"pad"}]}},"checks":{
            "setup_hold":[{"name":"rx","data":"data","clock":"clk"},
                             {"name":"tx","data":"enable","clock":"clk","setup_ps":0,"hold_ps":0}]}}"#,
        )?;
        let mut c = test_island(&deck, &map)?;
        let report = String::from_utf8(c.island_report)?;
        assert!(
            report
                .lines()
                .any(|l| l.contains("v(a)") && l.contains("v(b)") && !l.contains("v(pad)")),
            "{report}"
        );
        let check = &mut c.scalars.timing[1];
        assert_eq!(check.pair(0), None);
        use Logic::{High, Low};
        for (tick, oe, clk) in [
            (0, Low, Low),
            (1, High, Low),
            (3, High, High),
            (4, Low, High),
        ] {
            check.wire(SvTick(tick), &[Some(Low), Some(oe)], &[Low, clk, Low])?;
        }
        let slack: Vec<_> = check.report(Tick::Ps).map(|(_, v)| v).collect();
        assert_eq!(slack, [None, None, Some(2e-12), Some(1e-12)]);
        let checks = check.verdicts(Tick::Ps);
        assert_eq!(checks.len(), 2);
        assert!(checks
            .iter()
            .all(|c| c.exit == crate::Exit::Ok && c.name.contains("wire")));
        // The pad pair must wait for its analog seal before another DRIVE
        // or a checkpoint can consume the timing history.
        let pads = &mut c.scalars.timing[0];
        pads.wire(SvTick(0), &[Some(Low); 2], &[Low; 3])?;
        assert!(pads.wire(SvTick(1), &[Some(Low); 2], &[High; 3]).is_err());
        assert!(pads.save(&mut Vec::new()).is_err());
        Ok(())
    }

    #[test]
    fn multi_island_step_budget_fits_dense_staging() -> Result<()> {
        assert_eq!(dense_step_budget([32, 4].into_iter())?, STEP_BUDGET);
        for dims in [[16_384, 16_384], [128, 32_768]] {
            let steps = dense_step_budget(dims.into_iter())?;
            assert!((1..STEP_BUDGET).contains(&steps));
            let span_bytes = dims.map(|n| 4 * n * size_of::<f64>() + 1024);
            assert!(
                steps * span_bytes.iter().max().unwrap() + span_bytes.iter().sum::<usize>()
                    <= 64 * 1024 * 1024
            );
        }
        assert!(dense_step_budget([usize::MAX, 1].into_iter()).is_err());
        assert_eq!(dense_step_budget([usize::MAX].into_iter())?, STEP_BUDGET);
        Ok(())
    }

    #[test]
    fn failed_event_publish_restores_or_removes_wave() -> Result<()> {
        for existing in [true, false] {
            let dir = Scratch::new()?;
            let wave = dir.0.join("recording");
            let events = dir.0.join("transitions");
            let flags = Flags::from([
                ("--wave-out".into(), wave.display().to_string()),
                ("--event-log".into(), events.display().to_string()),
            ]);
            let files = output::Recordings::new(&flags, None, Tick::Ps, &[])?;
            fs::write(files.wave(), b"new wave")?;
            fs::write(files.events(), b"new events")?;
            if existing {
                fs::write(&wave, b"previous wave")?;
            }
            // An intervening directory at the second destination fails publication.
            fs::create_dir(&events)?;
            assert!(files.publish().is_err());
            if existing {
                assert_eq!(fs::read(wave)?, b"previous wave");
            } else {
                assert!(!wave.exists());
            }
            assert!(events.is_dir());
        }
        Ok(())
    }

    #[test]
    fn event_link_failure_leaves_the_published_wave_path_untouched() -> Result<()> {
        let dir = Scratch::new()?;
        let stage = Scratch::in_dir(&dir.0)?;
        let wave = dir.0.join("wave");
        let events = dir.0.join("events");
        let w = stage.0.join("wave");
        fs::write(&w, b"recording")?;
        publish::create_no_clobber(&w, &wave)?;
        let log = output::Output::new(output::Format::Events, events.to_str().unwrap(), false)?;
        // Interleave a competing writer between the two publications.
        let replacement = stage.0.join("replacement");
        fs::write(&replacement, b"other writer")?;
        fs::rename(replacement, &wave)?;
        fs::write(&events, b"other events")?;
        fs::write(log.file(), b"our events")?;
        let err = log.publish_after_wave(&wave).unwrap_err();
        assert!(err.to_string().contains("wave published"));
        assert_eq!(fs::read(wave)?, b"other writer");
        assert_eq!(fs::read(events)?, b"other events");
        Ok(())
    }

    #[test]
    fn failed_lookahead_deadline_stays_within_the_cap_and_advances() {
        let earliest = SvTick(5);
        let cap = SvTick(10);
        for (tick, frac, expected) in [(4, 0, 5), (4, u64::MAX, 5), (8, u64::MAX, 8), (12, 0, 10)] {
            let before = PhysTime::from_tick_and_frac(tick, frac);
            assert_eq!(retry_deadline(before, cap, earliest), SvTick(expected));
        }
        // The peer renewed at 8, while the analog seal is still at 4.
        let before = PhysTime::from_tick_and_frac(8, u64::MAX);
        assert_eq!(retry_deadline(before, cap, SvTick(9)), SvTick(9));
    }

    #[test]
    fn timestamps_round_once_to_the_nearest_even_tick() {
        let q = Tick::Fs1;
        for tick in [2_251_799_813_684_833, 2_251_799_813_684_834, (1 << 51) - 1] {
            assert_eq!(q.nearest_tick(wave_seconds(tick, q).unwrap()), Some(tick));
        }
        // 10^15 / 2^16 = 15258789062.5 exactly.
        assert_eq!(q.nearest_tick(1. / 65536.), Some(15_258_789_062));
        assert_eq!(q.nearest_tick(3. / 65536.), Some(45_776_367_188));
        assert_eq!(q.nearest_tick(f64::from_bits(1)), Some(0));
        for invalid in [-1e-18, f64::NAN, f64::INFINITY, 18447., f64::MAX] {
            assert_eq!(q.nearest_tick(invalid), None);
        }
    }

    #[test]
    fn final_tick_must_remain_distinct_in_the_recording() {
        let t = 1 << 53;
        for tick in [t, t + 1, t + 2] {
            assert!(wave_seconds(tick, Tick::Fs10).is_err());
        }
        assert!(next_tick(t, 4, t + 1, Tick::Ps).is_err());
        assert_eq!(next_tick(t, 4, t + 2, Tick::Ps).unwrap(), Some(t + 2));
        assert_eq!(next_tick(t, 4, t, Tick::Ps).unwrap(), None);
    }
}
