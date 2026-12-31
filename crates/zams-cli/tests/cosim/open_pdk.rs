//! Two members of the four-design, three-view SPICE-top matrix.
//! Keep design and PDK includes external. Only the bench, adapters and peers
//! live here. pre_osdi lets --ie-report elaborate the very same deck as cosim.
use super::{checkpoint::parity, column, edges, json, success, xezim, Bench};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::PathBuf,
};
use zams_osdi::OsdiLibrary;

struct Design {
    deck: &'static str,
    instance: &'static str,
    input_v: f64,
    output_v: f64,
    inputs: &'static [(&'static str, &'static str)],
    // Port, transistor-level output, and the adapter's private drive node.
    outputs: &'static [(&'static str, &'static str, &'static str)],
    peers: [&'static str; 3],
    probe: &'static str,
    cut: &'static str,
    check: fn(&Bench, &[f64]),
}

const SAR: Design = Design {
    deck: include_str!("open_pdk/sky130_sar.sp"),
    instance: "top.Xdut.Xadc.xreset",
    input_v: 1.8,
    output_v: 1.8,
    inputs: &[("clk", "clk"), ("track_b", "xdut.xadc.trka_b")],
    outputs: &[(
        "reset_gate",
        "xdut.xadc.reset_gate",
        "xdut.xadc.xreset.drive",
    )],
    peers: [
        "module peer(input wire clk, track_b, reset_gate); endmodule",
        "module peer(input wire clk, track_b, output wire reset_gate);
             assign reset_gate = track_b;
         endmodule",
        "module peer(input wire clk, track_b, output real reset_gate);
             always @* reset_gate = track_b ? 1.65 : 0.0;
         endmodule",
    ],
    probe: "xdut.xadc.top_p",
    cut: "50",
    check: |b, top| {
        let log = b.bytes("cold.events");
        let clk = edges(&log, "clk");
        assert!(
            matches!(clk.as_slice(), [(rise, 1), (fall, 0)] if *rise < 100. && *fall > 300.),
            "{clk:?}"
        );
        assert!(matches!(edges(&log, "track_b").as_slice(), [(t, 1)] if *t > 350. && *t < 550.));
        // The positive CDAC top plate charges as the reset switch conducts.
        assert_eq!(top.len(), 66);
        assert!(
            top[0].abs() < 0.01 && (0.5..1.8).contains(&top[65]),
            "{top:?}"
        );
        let gate = column(&mut b.wave("cold.zwf"), "v(xdut.xadc.reset_gate)");
        assert!(gate[0].abs() < 0.01 && gate[65] > 1.1, "{gate:?}");
    },
};

const PAD: Design = Design {
    deck: include_str!("open_pdk/sg13g2_sstl2.sp"),
    instance: "top.Xdut.XDATA",
    input_v: 1.2,
    output_v: 2.5,
    inputs: &[("din", "din")],
    outputs: &[
        ("hi", "xdut.data_h", "xdut.xdata.drive_h"),
        ("lo", "xdut.data_l", "xdut.xdata.drive_l"),
    ],
    peers: [
        "module peer(input wire din, hi, lo); endmodule",
        "module peer(input wire din, output wire hi, lo);
             assign hi = din;
             assign lo = ~din;
         endmodule",
        "module peer(input wire din, output real hi, output real lo);
             always @* begin
                 hi = din ? 2.35 : 0.15;
                 lo = din ? 0.15 : 2.35;
             end
         endmodule",
    ],
    probe: "dq",
    cut: "200",
    check: |b, dq| {
        let data = edges(&b.bytes("cold.events"), "din");
        assert!(
            matches!(data.as_slice(), [(rise, 1), (fall, 0)] if *rise > 200. && *fall > 2300.),
            "{data:?}"
        );
        // The pad starts at VREF until the mixed drivers settle. Sample
        // the low, high and low portions of the pulse on the 10 ps grid.
        assert_eq!(dq.len(), 401);
        let levels = [dq[40], dq[200], dq[400]];
        assert!(
            levels[0] < 1.0 && levels[1] > 1.6 && levels[2] < 0.9,
            "DQ at 0.4, 2 and 4 ns: {levels:?}"
        );
    },
};

const VIEWS: [(&str, &str); 3] = [("spice", "E2L"), ("rtl", "L2E"), ("svrnm", "R2E")];

impl Design {
    fn bench(&self) -> Bench {
        let root = zams_api::clean_canonicalize(&PathBuf::from(
            env::var_os("ZAMS_TIER3_DIR").expect("set ZAMS_TIER3_DIR"),
        ))
        .unwrap();
        let osdi = zams_api::clean_canonicalize(
            &zams_cli::env_compat::osdi_dir(None).unwrap().join("osdi"),
        )
        .unwrap();
        let deck = self
            .deck
            .replace("@PDK@", "@TIER3@/pdks/sky130A-ext2b")
            .replace(
                "@SAR@",
                "@TIER3@/snapshots/vibe-tapeout-sky130-sar/fromscratch-va",
            )
            .replace("@TIER3@", root.to_str().unwrap())
            .replace("@OSDI@", osdi.to_str().unwrap());
        let b = Bench::new();
        b.put("dut.sp", &deck);
        b
    }

    fn configure(&self, b: &Bench, index: usize) {
        let (view, kind) = VIEWS[index];
        let instance = self.instance;
        let parent = instance.rsplit_once('.').unwrap().0;
        b.put("dut.sv", self.peers[index]);
        b.put(
            "views.json",
            &format!(
                r#"{{
            "views":{{"{instance}":"{view}"}},
            "ie_cards":{{"{parent}":{{"vsup":{}}},"{instance}":{{"vsup":{},"tr_ps":20}}}}
        }}"#,
                self.input_v, self.output_v
            ),
        );
        let config = success(b.run(&["cosim", "--ie-report", "views.json", "--format", "json"]));
        let config = json::parse(&config);
        let bindings: Vec<_> = config["instances"]
            .array()
            .iter()
            .filter(|row| row["instance"].string() != "*")
            .map(|row| (row["instance"].string(), row["view"].string()))
            .collect();
        assert_eq!(bindings, [(parent, "spice"), (instance, view)]);

        // Let ACMI infer directions and disciplines from the selected peer.
        // Only the all-SPICE observer reads the subblock's output directly.
        let mut pins = Vec::new();
        let mut probes = vec![self.probe];
        for &(port, node) in self.inputs {
            pins.push(format!(
                r#"{{"port":"{port}","node":"{node}","instance":"{parent}"}}"#
            ));
        }
        for &(port, out, drive) in self.outputs {
            let node = if view == "spice" {
                out
            } else {
                probes.push(out);
                drive
            };
            let r = if view == "svrnm" {
                r#","r_ohm":150"#
            } else {
                ""
            };
            pins.push(format!(
                r#"{{"port":"{port}","node":"{node}","instance":"{instance}"{r}}}"#
            ));
        }
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"sample_ps":10,"ports":{{"acmi":[{}]}}}},"observe":{{"probes":{probes:?}}}}}"#,
                pins.join(",")
            ),
        );

        let report = success(b.cosim_top(
            "dut.sp",
            "peer",
            &[
                "--config",
                "views.json",
                "--sv-backend",
                "icarus",
                "--ie-report",
                "--format",
                "json",
            ],
        ));
        let doc = json::parse(&report);
        assert_eq!(doc["schema_version"].number(), 1.);
        let rows = doc["boundaries"].array();
        assert_eq!(rows.len(), pins.len(), "{report}");
        let expected = self
            .inputs
            .iter()
            .map(|&(port, node)| ("E2L", port, node, parent))
            .chain(self.outputs.iter().map(|&(port, out, drive)| {
                (
                    kind,
                    port,
                    if kind == "E2L" { out } else { drive },
                    instance,
                )
            }));
        // The report groups L2E before E2L and R2E after it.
        for boundary in expected {
            let row = rows
                .iter()
                .find(|row| row["port"].string() == boundary.1)
                .unwrap_or_else(|| panic!("missing {} in {report}", boundary.1));
            assert_eq!(
                (
                    row["kind"].string(),
                    row["port"].string(),
                    row["node"].string(),
                    row["instance"].string()
                ),
                boundary,
                "{view}: {report}"
            );
            if boundary.0 == "R2E" {
                assert_eq!(row["r_ohm"].number(), 150.);
            } else {
                assert_eq!(
                    row["vsup"].number(),
                    if boundary.3 == parent {
                        self.input_v
                    } else {
                        self.output_v
                    }
                );
            }
        }
    }
}

// Read one file or section name, keeping spaces and comment markers in quotes.
fn deck_arg(args: &str) -> (&str, &str) {
    let (arg, rest) = match args.chars().next() {
        Some(quote @ ('"' | '\'')) => args[1..].split_once(quote).expect("unclosed deck argument"),
        _ => args.split_at(
            args.find(|c: char| c.is_whitespace() || c == ';')
                .unwrap_or(args.len()),
        ),
    };
    let rest = rest.trim_start();
    if rest.starts_with(['$', ';']) || rest.starts_with("//") {
        (arg, "")
    } else {
        (arg, rest)
    }
}

// Follow the fixture's SPICE includes relative to each declaring file.
// Only dut.sp has a title. The first line of an include can be a device.
fn deck_hashes(b: &Bench) -> BTreeMap<PathBuf, String> {
    let top = zams_api::clean_canonicalize(&b.0.join("dut.sp")).unwrap();
    let mut pending = vec![(top.clone(), None::<String>)];
    // A file has one digest, but each selected section has its own dependencies.
    let mut visited = BTreeSet::new();
    let mut hashes = BTreeMap::new();
    while let Some(target) = pending.pop() {
        if !visited.insert(target.clone()) {
            continue;
        }
        let (path, selected) = target;
        let bytes = fs::read(&path).unwrap();
        let source = String::from_utf8_lossy(&bytes);
        let mut section = None;
        let mut found = selected.is_none();
        let lines = source.trim_start_matches('\u{feff}').lines().enumerate();
        for (i, line) in lines.skip(usize::from(path == top && selected.is_none())) {
            let line = line.trim();
            let code = line.split("//").next().unwrap_or(line).trim();
            let (cmd, args) = code.split_once(char::is_whitespace).unwrap_or((code, ""));
            let args = args.trim_start();
            if cmd.eq_ignore_ascii_case(".endl") {
                section = None;
                continue;
            }
            // One argument declares a section. Two select one in another file.
            let library = cmd.eq_ignore_ascii_case(".lib").then(|| deck_arg(args));
            if let Some((name, "")) = library {
                section = Some(name.to_ascii_lowercase());
                found |= section == selected;
                continue;
            }
            if section != selected {
                continue;
            }
            assert!(
                !line.starts_with(['E', 'e', 'B', 'b', 'G', 'g', 'H', 'h']),
                "{}:{}: prohibited source {line}",
                path.display(),
                i + 1
            );
            let (file, corner) = if let Some((file, tail)) = library {
                (file, Some(deck_arg(tail).0.to_ascii_lowercase()))
            } else if cmd.eq_ignore_ascii_case(".include")
                || cmd.eq_ignore_ascii_case(".inc")
                || (cmd.eq_ignore_ascii_case("include") && args.starts_with(['"', '\'']))
            {
                (deck_arg(args).0, None)
            } else {
                continue;
            };
            let child = path.parent().unwrap().join(file);
            let child = zams_api::clean_canonicalize(&child)
                .unwrap_or_else(|e| panic!("{}: {e}", child.display()));
            pending.push((child, corner));
        }
        assert!(
            found,
            "{}: missing .lib section {selected:?}",
            path.display()
        );
        hashes
            .entry(path)
            .or_insert_with_key(|path| OsdiLibrary::file_sha256(path).unwrap());
    }
    hashes
}

#[test]
fn deck_hashes_track_nested_relative_includes() {
    let b = Bench::new();
    fs::create_dir(b.0.join("cells")).unwrap();
    b.put("dut.sp", "Guard test\n.include \"cells/top.spice\"\n.end");
    b.put("cells/top.spice", ".INC 'load.inc'");
    b.put("cells/load.inc", "R1 out 0 1k");
    let original = deck_hashes(&b);
    assert_eq!(original.len(), 3);
    b.put("cells/load.inc", "R1 out 0 2k");
    assert_ne!(deck_hashes(&b), original);
}

#[test]
#[should_panic(expected = "prohibited source g1")]
fn deck_hashes_reject_active_first_card_in_include() {
    let b = Bench::new();
    b.put("dut.sp", "Guard test\n.include load.spice\n.end");
    b.put("load.spice", "  g1 out 0 in 0 1");
    deck_hashes(&b);
}

#[test]
fn deck_hashes_track_selected_library_sections_and_nested_includes() {
    let b = Bench::new();
    fs::create_dir(b.0.join("kit models")).unwrap();
    b.put(
        "dut.sp",
        "Guard test\n.LiB 'kit models/cornerMOSlv.lib' MOS_tt $ nominal\n.end",
    );
    b.put(
        "kit models/cornerMOSlv.lib",
        ".LIB mos_ss\nBbad out 0 v=1\n.include missing.inc\n.ENDL mos_ss\n\
         .LIB mos_tt $ typical\n.lib devices.lib \"Base\"\n.ENDL MOS_TT\n\
         .lib devices.lib unused",
    );
    b.put(
        "kit models/devices.lib",
        ".lib base\n.inc load.inc\n.lib ./devices.lib extra\n.endl\n\
         .lib extra\ninclude 'bias.inc'\n.endl extra\n\
         .lib unused\nEbad out 0 in 0 1\n.endl",
    );
    b.put("kit models/load.inc", "R1 out 0 1k");
    b.put("kit models/bias.inc", "R2 in 0 2k");
    let original = deck_hashes(&b);
    assert_eq!(original.len(), 5);
    let bias = zams_api::clean_canonicalize(&b.0.join("kit models/bias.inc")).unwrap();
    b.put("kit models/bias.inc", "R2 in 0 3k");
    assert_ne!(deck_hashes(&b)[&bias], original[&bias]);
}

#[test]
#[should_panic(expected = "prohibited source Hbad")]
fn deck_hashes_reject_prohibited_source_in_nested_library_section() {
    let b = Bench::new();
    b.put("dut.sp", "Guard test\n.lib corners.lib tt\n.end");
    b.put("corners.lib", ".lib tt\n.lib 'devices.lib' nominal\n.endl");
    b.put("devices.lib", ".lib nominal\nHbad out 0 Vsense 1\n.endl");
    deck_hashes(&b);
}

#[test]
#[should_panic(expected = "missing .lib section")]
fn deck_hashes_reject_missing_library_section() {
    let b = Bench::new();
    b.put("dut.sp", "Guard test\n.lib corners.lib tt\n.end");
    b.put("corners.lib", ".lib ss\n.endl");
    deck_hashes(&b);
}

fn matrix(design: Design, checkpoint: bool) {
    assert_eq!(env::var("ZAMS_REQUIRE_XEZIM").as_deref(), Ok("1"));
    env::var_os("XEZIM_BIN").expect("set XEZIM_BIN for cross-backend replay");
    let xezim = xezim::binary().expect("required Xezim executable");
    let b = design.bench();
    let original = deck_hashes(&b);
    let peers = [("icarus", "iverilog"), ("xezim", xezim.to_str().unwrap())];
    let mut outputs: Vec<(&str, Vec<f64>)> = Vec::new();
    for (index, (view, _)) in VIEWS.into_iter().enumerate() {
        eprintln!("{} {view} deck SHA-256 {original:?}", design.instance);
        design.configure(&b, index);
        assert_eq!(deck_hashes(&b), original, "{view}");
        let run = |id: &str, (backend, bin): (&str, &str), threads: &str, extra: &[&str]| {
            let options = [
                "--config",
                "views.json",
                "--mode",
                "event",
                "--sync",
                "vpi",
                "--wave-grid",
                "uniform",
                "--errpreset",
                "liberal",
                "--threads",
                threads,
                "--sv-backend",
                backend,
                "--sv-bin",
                bin,
            ];
            let stdout = b.recording("dut.sp", "peer", id, &[&options[..], extra].concat());
            assert_eq!(deck_hashes(&b), original, "{view} {id}");
            stdout
        };
        let cold = run("cold", peers[0], "1", &[]);
        let trace = column(&mut b.wave("cold.zwf"), &format!("v({})", design.probe));
        assert!(trace.iter().all(|v| v.is_finite()));
        (design.check)(&b, &trace);
        for (other, previous) in &outputs {
            assert_eq!(trace.len(), previous.len());
            assert!(
                trace
                    .iter()
                    .zip(previous)
                    .any(|(v, w)| (v - w).abs() > 1e-3),
                "{}: {view} and {other} agree within 1 mV",
                design.probe
            );
        }
        outputs.push((view, trace));

        // parity compares the entire lossless XWF2 and event log plus the
        // committed trajectory, covering every sample at 0 ULP.
        for threads in ["1", "20"] {
            for (i, writer) in peers.into_iter().enumerate() {
                let tag = format!("{view}-{}-{threads}", writer.0);
                if !checkpoint {
                    if i != 0 || threads != "1" {
                        parity(&b, &tag, &run(&tag, writer, threads, &[]), &cold);
                    }
                    continue;
                }
                let image = format!("{tag}.ckpt");
                let saved = run(
                    &tag,
                    writer,
                    threads,
                    &[
                        "--save-at",
                        &format!("{}ps", design.cut),
                        "--save-state",
                        &image,
                    ],
                );
                parity(&b, &tag, &saved, &cold);
                assert!(b.bytes(&image).starts_with(b"ZAMSCOSIMCKP4sync=vpi\n"));
                let reader = peers[1 - i];
                let id = format!("{tag}-on-{}", reader.0);
                let resumed = run(&id, reader, threads, &["--restart", &image]);
                parity(&b, &id, &resumed, &cold);
                let count = |key| {
                    resumed
                        .lines()
                        .find_map(|line| line.strip_prefix(key))
                        .unwrap()
                        .parse::<usize>()
                        .unwrap()
                };
                let replay = count("exchanges_replay=");
                assert!(
                    replay > 0 && replay + 1 < count("ipc_exchanges="),
                    "{id}: {resumed}"
                );
            }
        }
        // The shared parity helper expects cold.* and cosim refuses to
        // overwrite a recording. Retain each reference under its view.
        for ext in ["events", "xwf2"] {
            std::fs::rename(
                b.0.join(format!("cold.{ext}")),
                b.0.join(format!("{view}-cold.{ext}")),
            )
            .unwrap();
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi, ZAMS_TIER3_DIR, Icarus and Xezim"]
fn sky130_sar_11bit_three_views_zero_ulp() {
    matrix(SAR, false);
}

#[test]
#[ignore = "requires third_party/osdi, ZAMS_TIER3_DIR, Icarus and Xezim"]
fn sg13g2_sstl2_dq_three_views_zero_ulp() {
    matrix(PAD, false);
}

#[test]
#[ignore = "requires third_party/osdi, ZAMS_TIER3_DIR, Icarus and Xezim"]
fn sky130_sar_11bit_three_views_bidirectional_checkpoint() {
    matrix(SAR, true);
}

#[test]
#[ignore = "requires third_party/osdi, ZAMS_TIER3_DIR, Icarus and Xezim"]
fn sg13g2_sstl2_dq_three_views_bidirectional_checkpoint() {
    matrix(PAD, true);
}
