pub(super) const USAGE: &str =
    "Usage: zams cosim deck.sp dut.sv --top MODULE --connect MAP.json [OPTIONS]
       zams cosim --ie-report CONFIG | --ie-report --connect MAP.json [--format table | --json]
       zams cosim --help map    Show the connection-map schema and examples

Inputs (mix positional files and flags, one per role)
  --netlist FILE              .sp, .cir, .scs or .spice, optional for mapped islands
  --sv FILE, -f PROJECT.f     .sv or .v source after any .f filelist
  --veryl FILE                .veryl or Veryl.toml, or specify a directory by flag
  -I DIR, --sv-include DIR    SV include directory (repeatable, also --include-dir)
  -D NAME[=VALUE], --define NAME[=VALUE]    Define a macro (repeatable)
  --config CONFIG             JSON, amsd or IEEE view and interface-element settings

Digital simulation
  --digital-backend icarus|xezim|verilator|celox|cmd|sv-cmd
                              Defaults to Xezim or Icarus for SV, Celox for Veryl or mixed designs
                              Xezim requires 0.12.0+. Use sv-cmd for an SV harness wrapper
                              Verilator is deprecated. Removal is planned for v0.83.0,
                              subject to qualification. Use celox, xezim, or icarus.
  --digital-bin PATH          Compiler or runner (also ZAMS_DIGITAL_BIN)
  --digital-engine interp|jit|auto    Celox or cmd execution engine
  --wire-format hex|binary-batch     Default hex. Binary batches require V4 stdio
                                     and are forwarded to Celox or cmd
  --runner-a2d LIST           Ordered controller input bindings
  --runner-d2a LIST           Ordered controller output bindings
  --mode event|sampled        Event-driven (default) or fixed-period exchanges
  --sync sv|vpi|auto          Default sv, auto at 1fs or with --observe. VPI requires Unix and cc
  --tick 1ps|100fs|10fs|1fs   Exchange quantum (default 1ps, 1fs uses VPI or runner V4)

Recordings and results
  --json                          Emit one zams.result/3 document on stdout
                                  Send DUT text, island reports and profiles to stderr
  -o FILE, --out FILE             Repeat for .zwf, .events, .fst, .vcd or .json
  --wave-out FILE                 ZWF waveform (default cosim.zwf)
  --event-log FILE                Transitions (default cosim.events)
  --wave-grid adaptive|uniform    Default adaptive in event mode, uniform in sampled
  --observe [NAME=]PATH,...       Record settled DUT signals by relative path (repeatable)
  --observe-out FILE.observe      Separate RTL log (default cosim.observe with --observe)
  --verify-timing                 Rerun with smaller steps and tighter local error control
  --vcd-out FILE, --vcd FILE      Merged voltages and transitions in VCD
  --fst-out FILE, --fst FILE      Same trace in binary FST
  --no-clobber                    Refuse existing files. By default, a successful
                                  run atomically replaces each matching recording
  --no-wave                       Keep stdout, probes and hashes. Conflicts with
                                  recording options, --min-pulse-ps and --save-at
  --probe LIST                    Final v(node[,ref]), d(port), r(port) and .meas tran
  --min-pulse-ps WIDTH            Reject shorter completed boundary pulses
  --save-state FILE               Save a new checkpoint (default at stop)
  --save-at TIME                  Save at or after a time with units, e.g. 2ns
  --restart FILE                  Resume from a saved checkpoint
  --branch-stim FILE              Replay #zams.dtl/1 host inputs after the actual cut (or zero)
  --held-drive                    With --restart, hold digital drives through analog stop
  --incremental                   Reuse a verified coupled prefix (single run)
  --incremental-dir DIR           Cache directory (default .zams/cosim)
  --prefix-time SEC               First sealed boundary at or after SEC (default halfway)
  --verify-cold                   Compare trajectory, recordings and scalars at 0 ULP

Analog simulation and reporting
  --actimes T1,T2,...          Run .ac at settled digital exchanges with a voltage --probe
  --stbtimes T1,T2,...         Run .stb at settled digital exchanges with a zero-volt probe
                               Each list takes up to 64 strictly increasing exchange times
  --set NAME=VALUE[,VALUE...]   Override a SPICE parameter (repeatable)
                 Use ISLAND.NAME for one island, NAME for all matching islands.
  --temp C[,C...]               Override SPICE temperature in degrees Celsius
  --sweep [--json]               Scalar results at each deck corner
  --islands [report]  --profile  --threads N (1..256)
  --max-step SEC  --errpreset liberal|moderate|conservative
  --noise-fmax HZ  --noise-fmin HZ  --noise-flicker  --noise-seed N  --noise-scale GAIN
  --osdi FILE (repeatable)  --param-seed N  --variation all|process|mismatch
  --parasitics FILE             Add DSPF or SPEF RC to a single analog deck
  --dspf FILE                   Replace one matching cell with its DSPF devices and RC
  --collapse-shorts             Collapse eligible sub-microohm extraction taps";

pub(crate) const MAP: &str = r#"Connection-map schema for zams cosim --connect MAP.json

Set schema_version to 3, or 4 to add snapshots and power_domains. For example
  {"schema_version":3,"structure":{"settings":{"vdd":"dd"},"sample_ps":1,
   "ports":{"d2a":[{"port":"dac","nodes":["b0","b1"]}],
            "a2d":[{"port":"cmp","node":"out"}]}},"observe":{"probes":["out","V(b0,b1)"]}}

Put port arrays in structure.ports and electrical defaults in structure.settings.
Keep islands, domains, rules, connectmodules, power_rails, vams, auto_connect,
instance, portable_udn, sample_ps and timing_max_step_ps under structure.
Use observe.probes for analog nodes and observe.rtl for an array of {name,path}.
Paths are relative to the DUT. Observations never schedule exchanges.
Use checks.rnm_drift with {port,max_v} to bound peak absolute DUT voltage error.
Use checks.setup_hold, checks.pulse ({name,signal,high_ps,low_ps}) and
checks.non_overlap ({name,a,b,non_overlap_ps}). Report options belong in report
(worst up to 5, report_only, jitter, adc_spectrum).

Decks, timing and scope
  islands        Object mapping island names to deck paths relative to MAP.json.
                 Decks share a transient stop. Qualify nodes as island.node or set
                 island on a binding. Keep differential probes within one island.
  vams           Array of {island, typed, top} or {island, driver, module} entries.
  sample_ps      Positive integer sample period in ps (default 1). Also sets the
                 uniform waveform grid. Uniform recordings allow 10,000,000 rows.
  probes         Array of nodes or V(node,ref) differences for the waveform.
  instance       Override the --top scope for the map or a logic binding.

Port arrays
  host           Digital input with port, width and MSB-first init string (0/1/x/z).
  d2a, a2d       Bind DUT outputs to analog drives and DUT inputs to receivers.
                 Use port and either node or nodes (LSB first). Port paths are
                 relative to --top, including real and inferred bindings.
  acmi           Infer logic, real, Norton or EEnet crossings from --sv/-f and --top.
                 Real outputs use the IE high resistance unless r_ohm is set.
                 An empty ANSI leaf such as module rc(input vin, output vout);
                 endmodule can stand in for analog hardware. For instance u_rc,
                 stub inputs drive analog nodes and outputs receive their values.
                 Celox supports direct scalar stubs with named connections
                 in a single SV source. Veryl requires top-level ports.
                 {"acmi":[{"port":"u_rc.vin","node":"in"},
                          {"port":"u_rc.vout","node":"out"}]}
  io, inout      Use port and node for a scalar ANSI inout wire driven with
                 assign pad = en ? data : 1'bz. Reads see the analog receiver.
                 Use out, oe, in and node for a split pad in io or acmi.
                 drive = push_pull|open_drain, oe_polarity = high|low,
                 x_enable = uncertain|drive|release|fatal.

Interface elements (IE)
  domains        Object mapping names to {vdd, vss} rails (also vdd_node, vss_node).
                 With vsup=auto, explicit rails win, then the nearest enclosing
                 instance domain, short instance name, island or unique compatible
                 domain. Set domain or both rails to disambiguate. Defaults are
                 vdd and 0 without domains.
  rules          Object mapping names to IE settings. Select with rule on a pin.
                 IE settings cascade from * through ancestors to the instance,
                 then module, map defaults, rule and pin.
  Settings       vdd, vss, domain, rhi, rlo, rz (ohms), low_ratio, high_ratio,
                 min_span_v, tr_ps, trise_ps, tfall_ps, tx_ps, tx_x_ps, x_policy
                 (snap|x), ref_node, vdiff_low, vdiff_high and connectmodule.
                 tx_ps delays receiver transitions. A nonzero tx_x_ps overrides
                 it for transitions to X. Neither key is valid on a d2a pin.
  Pin loads      c_pad_f, pull_up_ohm and pull_down_ohm.
  connectmodules Array of map-relative Verilog-AMS paths. Select a connectmodule
                 by name. For L2E and E2L, vsup (or vdd) sets the high rail unless
                 overridden by the map. L2E also accepts a fixed vss. Unspecified
                 rails default to live vdd and ground.
                 rout, rhi, rlo and rz use ohms. Transition times use seconds.
                 analog V(a) <+ transition(!d, 0, 1e-12, 2e-12);
                 analog begin if (V(a) < 0.3) q = 0; if (V(a) > 0.7) q = 1; end

Real and resolved nets
  d2a_real       Use node with port and r_ohm, port and r_port, or g_port and
                 j_port. Optional return (default ground), tr_ps, dc_v with
                 dc_r_ohm or fixed resistance, or dc_g and dc_j.
  a2d_real       Use port and node. Observation fields include ref_node, delta_abs,
                 delta_rel, levels, direction (rise|fall|both) and slope.
  io_real        Split real or packed [63:0] IEEE-754 ports. Use v_in (sense_port)
                 with v_out and r_ohm or r_out, or with g_out and j_out.
                 Also accepts the drive and observation fields above.
  EEnet          Use ee_abs(en,V,R,C) or ee_supply(en,alpha,R,C) on io_udn or acmi.
                 C is a fixed literal in farads, including during Hi-Z.
                 Runner V4 verifies quantum, ports and layout SHA-256 before Sense.
  io_udn         Use port with node or nodes for norton_net [0:N-1], N <= 256.
                 Celox accepts one direct scalar driver per pad in one SV file.
                 Celox V4 carriers use g_port and j_port, with optional
                 port for sensed voltage. Use packed 64-bit ports in Veryl.
  portable_udn   Icarus lowers direct norton_thv and norton_isrc assignments and
                 .V, .G, .J reads. Xezim lowers by default and always with VPI.
                 Set false for native Xezim nettypes with --sync sv.

Measurements
  jitter         Object with node and period_ps for period, c2c and TIE RMS and
                 matched floors. Optional ref_node, threshold_v, edge (rising or
                 falling), start_ps and stop_ps.
  adc_spectrum   Event-mode report with samples and coherent odd bin. Set code and
                 strobe in structure.captures.adc.
                 Optional signed, harmonics, osr and window (rectangular or hann).
  power_rails    Array of {name, node, branch} with optional ref_node and island.
                 Measures delivered charge, energy and average power. Combine with
                 adc_spectrum for aperture-matched Walden and Schreier FoM.
  snapshots      MAP v4. Array of {t, probes} under structure with increasing t in
                 seconds. Reports each voltage as the measurement v(node)@t.
  power_domains  MAP v4. Root array of {rail} naming live supply nodes that DUT outputs
                 cannot drive. Bare rail declarations add no checks.
                 To monitor a rail, set deck parameters using its local name. For vdd
                   .param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8
                   .param cosim_power_vdd__v_rec=0.65 cosim_power_vdd__por_rst_n=-1
                 Passive monitors require three thresholds in volts, v_off < v_on and
                 v_off <= v_rec <= v_on. Optional fields with the same prefix include
                 ramp_fs and t_min_dwell_fs (default 0), max_brownouts (default count
                 only) and por_PORT for each scalar reset. Use consecutive release
                 stages from 1, negative for active low. Cold start requires v >= v_on
                 for ramp_fs, then releases POR over ramp_fs. In ON, v < v_off asserts
                 reset and counts one brownout. Recovery ramps again when v >= v_rec
                 and t_min_dwell_fs has elapsed since brownout entry.
                 Each committed exchange and whole-fs rail snapshot checks the reset.
                 Snapshots use held logic and the same voltage pair. For a non-ground
                 return, probe v(rail,return).
                 Passive checks add no exchanges. Use sampled mode or snapshots
                 to cover dips between events. GHDL and NVC use V4 cmd runners.
                 Expect ON at stop. report_only makes these checks informational.
                 For active isolation, list scalar crossings on the source rail, e.g.
                   {"rail":"vdd","four_state":true,"isolation":[
                     {"port":"data","iso_en":"iso","clamp":0,"dwell_fs":1000},
                     {"port":"hold","iso_en":"iso","clamp":"latch"}]}
                 Active-high iso_en selects 0, 1 or the last transparent powered bit.
                 Optional dwell_fs qualifies both enable edges. A2d crossings need
                 a2d or host enables. D2a crossings can also use a d2a enable.
                 For a shared enable use "isolation":"iso" with deck parameters
                 clamp_PORT=0|1|2 (2 means latch) and optional iso_dwell_fs under
                 the same cosim_power_vdd__ prefix. A port-only entry {"port":"q"}
                 is unisolated. With four_state=true, every other scalar d2a
                 output supplied by this rail is also treated as unisolated.
                 Before ON, an inactive clamp forces X and fails isolation. Unknown
                 enables or latch values give X and INCONCLUSIVE. Violations bind
                 even in report_only. Use four-state scalar top ports on Icarus or
                 Xezim, or explicit per-bit DPI masks on Verilator. No cmd peers.
                 Verilator needs sense_four_state plus a read of sense_bval for
                 each input. Drive each output mask bit from a scalar input
                 (optionally inverted) or a bit of zams_dpi::sense_bval.
                 MAP hysteresis_v (V) widens both thresholds outwards by that
                 amount. Current hysteresis is unsupported. Deck parameter
                 cosim_power_vdd__dwell_fs qualifies both rail edges. These options
                 and active crossings default v_rec to v_on. Active crossings sample
                 at OPEN before DRIVE. Event mode watches rail thresholds and
                 dwell deadlines at tick resolution, with a sample_ps heartbeat.
                 Active rail snapshots must align with the tick. Sampled mode
                 resolves transitions and snapshots on the sample grid or stop.
                 Add cosim_power_vdd__sky130=1 for a binding SKY130 check. Map scalar
                 a2d VPWR/VPB to the rail, VGND/VNB to its return, and d2a power_canary
                 to a direct sky130_fd_sc_ cell output in a flat SV netlist. Use named
                 connections, constant canary inputs (e.g. 1'b1) and a monitored reset.
                 Use four-state scalar terminals. The canary must follow VPWR through
                 live ON and BROWNOUT samples. For SKY130 power-good models, compile
                 with -DUSE_POWER_PINS and set cosim_power_vdd__sky130_off_x=1 to
                 expect X while unpowered. Verilator requires this X response.
                 Connect a second output on the same cell directly to the canary's
                 drive_bval bit via a scalar wire. Use one wire or 1-bit literal per
                 drive in the mask. Unknown supply pins or resets cannot pass.
  setup_hold     Array of {name, data, clock} with optional setup_ps, hold_ps, clock_edge
                 and data_edge (rising|falling|both). Reports physical and
                 wire-visible slack on mapped bits. Limits bind unless report_only is true.

Inspect bindings with zams cosim --ie-report --connect MAP.json --sv dut.sv --top MODULE.
See docs/cosim.md for electrical parameters and worked examples."#;
