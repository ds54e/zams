//! Exercise the deck loader, view selection and real co-simulation together.
//! The sibling adapters use distinct loads so every selected view is observable.
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

#[path = "../spice_top_views/hierarchies.rs"]
mod hierarchies;
#[path = "../spice_top_views/islands.rs"]
mod islands;
#[allow(unused_imports)]
use crate::test_dir;
#[allow(unused_imports)]
use crate::xezim;

struct Project(PathBuf);

const ICARUS: [&str; 2] = ["icarus", "iverilog"];

impl Drop for Project {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Project {
    fn new(deck: &str) -> Self {
        let project = Self(test_dir::create("spice top views"));
        project.write("dut.sp", deck);
        project.write(
            "dut.sv",
            "`timescale 1ps/1fs
module dut(output reg drive);
initial begin drive=0; #5 drive=1; end
endmodule",
        );
        project.write(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
        );
        project
    }

    fn write(&self, path: &str, data: &str) {
        fs::write(self.0.join(path), data).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        self.run_with_sources(["--sv", "dut.sv"], args)
    }

    fn run_with_sources(&self, sources: [&str; 2], args: &[&str]) -> Output {
        self.run_with_backend(sources, ICARUS, args)
    }

    fn run_with_backend(&self, sources: [&str; 2], backend: [&str; 2], args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(["cosim", "--netlist", "dut.sp"])
            .args(sources)
            .args([
                "--top",
                "dut",
                "--digital-backend",
                backend[0],
                "--digital-bin",
                backend[1],
                "--connect",
                "map.json",
                "--config",
                "views.cfg",
            ])
            .args(args)
            .output()
            .unwrap()
    }

    fn record(&self, sources: [&str; 2], tag: &str, args: &[&str]) -> Recording {
        self.record_with_backend(sources, ICARUS, tag, args)
    }

    fn record_with_backend(
        &self,
        sources: [&str; 2],
        backend: [&str; 2],
        tag: &str,
        args: &[&str],
    ) -> Recording {
        let wave = format!("{tag}.zwf");
        let events = format!("{tag}.events");
        let flags = ["--wave-out", &wave, "--event-log", &events];
        let out = self.run_with_backend(sources, backend, &[args, &flags].concat());
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let stdout = success(out);
        let wave = fs::read(self.0.join(wave)).unwrap();
        let events = fs::read(self.0.join(events)).unwrap();
        assert!(!wave.is_empty() && !events.is_empty(), "{tag}");
        Recording {
            stdout,
            stderr,
            wave,
            events,
        }
    }
}

struct Recording {
    stdout: String,
    stderr: String,
    wave: Vec<u8>,
    events: Vec<u8>,
}

impl Recording {
    fn volts(&self, node: &str) -> f64 {
        let prefix = format!("v({node}) = ");
        self.stdout
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap_or_else(|| panic!("missing {prefix} in {}", self.stdout))
            .parse()
            .unwrap()
    }

    fn trajectory(&self) -> &str {
        self.stdout
            .lines()
            .find_map(|line| line.strip_prefix("committed_trajectory_hash="))
            .unwrap()
    }

    fn assert_matches(&self, reference: &Self, tag: &str) {
        assert!(self.wave == reference.wave, "{tag}: waveform changed");
        assert!(self.events == reference.events, "{tag}: events changed");
        assert_eq!(self.trajectory(), reference.trajectory(), "{tag}");
    }
}

fn success(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn fails(out: Output, reasons: &[&str]) {
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "expected failure for {reasons:?}");
    for reason in reasons {
        assert!(err.contains(reason), "missing {reason:?} in {err}");
    }
}

const SPICE: &str = "nested view selection
.subckt leaf p
R1 p 0 1k
.ends
.subckt leaf__osdi p
R1 p 0 2k
.ends
.subckt leaf__svrnm p
R1 p 0 3k
.ends
.subckt leaf__rtl p
R1 p 0 4k
.ends
.subckt spare p
R1 p 0 5k
.ends
.subckt bank p sel=1
.if sel
Xinner p leaf
.else
Xinner p spare
.endif
.ends
Xa a bank
Xb b bank
Xc c bank
Xd d bank
Xe e bank sel=0
Ra pad a 1k
Rb pad b 1k
Rc pad c 1k
Rd pad d 1k
Re pad e 1k
Vdd vdd 0 1
.tran 1p 30p
.end";

const SPECTRE: &str = "simulator lang=spectre
subckt leaf (p)
R1 (p 0) resistor r=1k
ends
subckt leaf__osdi (p)
R1 (p 0) resistor r=2k
ends
subckt leaf__svrnm (p)
R1 (p 0) resistor r=3k
ends
subckt leaf__rtl (p)
R1 (p 0) resistor r=4k
ends
subckt spare (p)
R1 (p 0) resistor r=5k
ends
subckt bank (p) sel=1
if (sel) { Xinner (p) leaf } else { Xinner (p) spare }
ends
Xa (a) bank
Xb (b) bank
Xc (c) bank
Xd (d) bank
Xe (e) bank sel=0
Ra (pad a) resistor r=1k
Rb (pad b) resistor r=1k
Rc (pad c) resistor r=1k
Rd (pad d) resistor r=1k
Re (pad e) resistor r=1k
Vdd (vdd 0) vsource dc=1
run tran step=1p stop=30p";

const IEEE: &str = "config c; design lib.Chip;
    instance Chip.Xa.Xinner use spice;
    cell lib.leaf use osdi;
    instance Chip.Xc.Xinner use models.svrnm;
    instance Chip.Xd.Xinner liblist rtl spice;
    default liblist rtl spice;
endconfig : c";
const AMSD: &str = r#"amsd {
    config inst=Xa.Xinner view=spice
    config inst=top.Xb.Xinner view=osdi
    config instance="Xc.Xinner" use=svrnm
    config inst=Xd.Xinner view=rtl
    config inst=top.Xe.Xinner view=rtl fallback=spice
}"#;

#[test]
fn nested_spice_and_spectre_view_matrix_zero_ulp_at_1_and_20_threads() {
    for deck in [SPICE, SPECTRE] {
        let project = Project::new(deck);
        let mut reference = None;
        for (format, config) in [("ieee", IEEE), ("amsd", AMSD)] {
            project.write("views.cfg", config);
            for threads in ["1", "20"] {
                let tag = format!("{format}-{threads}");
                let run = project.record(
                    ["--sv", "dut.sv"],
                    &tag,
                    &[
                        "--threads",
                        threads,
                        "--probe",
                        "v(pad),v(a),v(b),v(c),v(d),v(e),d(drive)",
                    ],
                );
                if config == AMSD {
                    assert!(
                        run.stderr.contains("top.Xe.Xinner")
                            && run.stderr.contains("falling back to spice"),
                        "{}",
                        run.stderr
                    );
                }
                let pad = run.volts("pad");
                assert!(pad > 0.8, "{}", run.stdout);
                for (node, load) in [("a", 1.), ("b", 2.), ("c", 3.), ("d", 4.), ("e", 5.)] {
                    assert!(
                        (run.volts(node) / pad - load / (1. + load)).abs() < 1e-10,
                        "{node}: {}",
                        run.stdout
                    );
                }
                if let Some(expected) = &reference {
                    run.assert_matches(expected, &tag);
                } else {
                    reference = Some(run);
                }
            }
        }
        assert_eq!(fs::read_to_string(project.0.join("dut.sp")).unwrap(), deck);
    }
}

#[test]
fn guarded_spectre_binding_requires_exactly_one_active_call() {
    let project = Project::new(&SPECTRE.replace(" else { Xinner (p) spare }", ""));
    project.write("views.cfg", AMSD);
    fails(
        project.run(&[]),
        &["unmatched instance path", "top.Xe.Xinner"],
    );
    project.write(
        "dut.sp",
        &SPECTRE.replace(" else { Xinner (p) spare }", "\nXinner (p) spare"),
    );
    fails(
        project.run(&[]),
        &["duplicate subcircuit instance", "first defined at"],
    );
}

#[test]
fn guarded_fallback_cannot_hide_an_invalid_adapter_or_another_missing_view() {
    for deck in [SPICE, SPECTRE] {
        let project = Project::new(deck);
        project.write("views.cfg", &AMSD.replace(" fallback=spice", ""));
        fails(
            project.run(&[]),
            &["top.Xe.Xinner", "spare__rtl", "no implicit spice fallback"],
        );
        project.write(
            "views.cfg",
            &AMSD.replace("Xd.Xinner view=rtl", "Xd.Xinner view=rtl fallback=spice"),
        );
        project.write(
            "dut.sp",
            &deck
                .replace("leaf__rtl p", "leaf__rtl q")
                .replace("leaf__rtl (p)", "leaf__rtl (q)"),
        );
        fails(
            project.run(&[]),
            &["Xd.Xinner", "leaf__rtl", "pin mismatch"],
        );
    }
}

#[test]
fn veryl_uses_nearest_call_site_project_and_tracks_checkpoint_inputs() {
    const MANIFEST: &str = "[project]\nname='ctrl'\nversion='1.0.0'\n";
    const SOURCE: &str = "pub module Leaf (P: input bit,) {}";
    for (deck, include) in [
        (
            "nested Veryl
.include \"ip/bank.inc\"
Xbank pad bank
Vdd vdd 0 1
.tran 1p 30p
.end",
            ".subckt bank p
Xinner p leaf
.ends
.subckt leaf p
R1 p 0 1k
.ends
.subckt leaf__veryl p
R1 p 0 2k
.ends",
        ),
        (
            "simulator lang=spectre
include \"ip/bank.inc\"
Xbank (pad) bank
Vdd (vdd 0) vsource dc=1
run tran step=1p stop=30p",
            "subckt bank (p) sel=1
if (sel) { Xinner (p) leaf }
ends
subckt leaf (p)
R1 (p 0) resistor r=1k
ends
subckt leaf__veryl (p)
R1 (p 0) resistor r=2k
ends",
        ),
    ] {
        let project = Project::new(deck);
        fs::create_dir(project.0.join("ip")).unwrap();
        project.write("ip/bank.inc", include);
        project.write("Veryl.toml", "invalid outer project");
        project.write("ip/Veryl.toml", MANIFEST);
        project.write("ip/ctrl.veryl", SOURCE);
        project.write(
            "views.cfg",
            "amsd { config inst=Xbank.Xinner view=veryl fallback=spice }",
        );
        // The checkpoint format binds the worker count. Keep it fixed while
        // changing one project input at a time.
        success(project.run(&[
            "--save-at",
            "5ps",
            "--save-state",
            "image",
            "--wave-out",
            "saved.zwf",
            "--event-log",
            "saved.events",
        ]));
        let restore = [
            "--restart",
            "image",
            "--wave-out",
            "resumed.zwf",
            "--event-log",
            "resumed.events",
        ];
        success(project.run(&restore));
        for ext in ["zwf", "events"] {
            let saved = fs::read(project.0.join(format!("saved.{ext}"))).unwrap();
            let resumed = fs::read(project.0.join(format!("resumed.{ext}"))).unwrap();
            assert!(
                !saved.is_empty() && saved == resumed,
                "{ext} differs after restore"
            );
        }
        for (file, original) in [("ip/ctrl.veryl", SOURCE), ("ip/Veryl.toml", MANIFEST)] {
            project.write(file, &format!("{original}\n"));
            fails(
                project.run(&["--restart", "image"]),
                &["checkpoint format or configuration mismatch"],
            );
            project.write(file, original);
        }
        project.write("ip/Veryl.toml", "[project]\nversion='bad'");
        fails(
            project.run(&[]),
            &[
                "Xbank.Xinner",
                "leaf__veryl",
                "Veryl.toml",
                "project.version",
            ],
        );
        project.write(
            "views.cfg",
            "config c; design chip; default liblist spice veryl; endconfig",
        );
        success(project.run(&[]));
    }
}

#[test]
fn unavailable_parent_reports_view_before_unselected_spice_dependencies() {
    for call in ["Xbank pad bank", ".if 1\nXbank pad bank\n.endif"] {
        let project = Project::new(&format!(
            "missing implementation
.subckt bank p
Xchild p missing_dependency
.ends
{call}
Vdd vdd 0 1
.tran 1p 30p
.end"
        ));
        project.write(
            "views.cfg",
            "config c; design chip; instance chip.Xbank use rtl;
             instance chip.Xbank.Xchild use osdi; endconfig",
        );
        fails(
            project.run(&[]),
            &["chip.Xbank", "bank__rtl", "no implicit spice fallback"],
        );
        // With explicit fallback the original body is now reachable.
        project.write(
            "views.cfg",
            "amsd { config inst=Xbank view=rtl fallback=spice }",
        );
        fails(project.run(&[]), &["missing_dependency"]);
    }
}

#[test]
fn embedded_amsd_overrides_ieee_cell_rule_per_spectre_sweep_point() {
    let deck = SPECTRE
        .replace("Xa (a) bank", "parameters pick=1\nXa (a) bank sel=pick")
        .replace(
            "run tran",
            "amsd { config inst=Xa.Xinner view=rtl fallback=spice }
simulator lang=spice
.step param pick list 1 0 1
simulator lang=spectre
run tran",
        );
    let project = Project::new(&deck);
    project.write(
        "views.cfg",
        "config c; design work.Chip; cell leaf use osdi; endconfig",
    );
    let mut reference = None;
    for threads in ["1", "20"] {
        let csv = success(project.run(&[
            "--sweep",
            "--threads",
            threads,
            "--probe",
            "v(pad),v(a),v(b)",
        ]));
        let mut rows = csv.lines();
        let header: Vec<_> = rows.next().unwrap().split(',').collect();
        let column = |name| header.iter().position(|&field| field == name).unwrap();
        for expected in [4., 5., 4.] {
            let fields: Vec<_> = rows.next().unwrap().split(',').collect();
            let volts = |name| fields[column(name)].parse::<f64>().unwrap();
            let pad = volts("v(pad)");
            assert!(
                (volts("v(a)") / pad - expected / (expected + 1.)).abs() < 1e-10,
                "{csv}"
            );
            assert!((volts("v(b)") / pad - 2. / 3.).abs() < 1e-10, "{csv}");
        }
        assert!(rows.next().is_none());
        if let Some(first) = reference {
            assert_eq!(first, csv);
        }
        reference = Some(csv);
    }
}

#[test]
fn strict_spectre_view_skips_unselected_parent_even_with_other_swaps() {
    let project = Project::new(
        "simulator lang=spectre
subckt bank (p)
broken (p) missing_dependency
ends
subckt load (p)
R1 (p 0) resistor r=1k
ends
subckt load__osdi (p)
R1 (p 0) resistor r=2k
ends
B (pad) bank
L (pad) load
Vdd (vdd 0) vsource dc=1
run tran step=1p stop=30p",
    );
    for extra in ["", "cell load use osdi;"] {
        project.write(
            "views.cfg",
            &format!("config c; design chip; instance chip.B use rtl; {extra} endconfig"),
        );
        fails(
            project.run(&[]),
            &[
                "dut.sp:11",
                "chip.B",
                "bank__rtl",
                "no implicit spice fallback",
            ],
        );
    }
    project.write(
        "views.cfg",
        "amsd { config inst=B view=rtl fallback=spice }",
    );
    fails(project.run(&[]), &["missing_dependency"]);
}

#[test]
fn mixed_language_guards_bind_per_call_with_nested_filelists_and_veryl() {
    let deck = r#"simulator lang=spectre
subckt leaf (p)
R1 (p 0) resistor r=1k
ends
subckt leaf__veryl (p)
R1 (p 0) resistor r=2k
ends
subckt spare (p)
R1 (p 0) resistor r=3k
ends
simulator lang=spice
.include "analog ip/bank.inc"
simulator lang=spectre
A (a) bank
B (b) bank sel=0
C (c) bank
Ra (pad a) resistor r=1k
Rb (pad b) resistor r=1k
Rc (pad c) resistor r=1k
Vdd (vdd 0) vsource dc=1
run tran step=1p stop=30p
amsd { config inst=B.Xinner view=veryl fallback=spice }"#;
    let project = Project::new(deck);
    fs::create_dir_all(project.0.join("analog ip/src")).unwrap();
    project.write(
        "analog ip/bank.inc",
        r#".subckt bank p sel=1
.if 0
.include "missing.inc"
.elseif sel
.if sel == 1
Xinner p leaf
.else
Xinner p absent
.endif
.else
Xinner p spare
.endif
.ends"#,
    );
    project.write("Veryl.toml", "invalid outer project");
    project.write(
        "analog ip/Veryl.toml",
        "[project]\nname='ip'\nauthors=[\n 'Team #1', # owner\n]\nversion='1.0.0'",
    );
    project.write(
        "analog ip/src/control.veryl",
        "pub module Leaf (P: input bit,) {}",
    );
    project.write(
        "views.cfg",
        "config c; design work.Chip;
        instance Chip.C.Xinner use spice;
        cell work.leaf liblist osdi veryl spice;
        endconfig : c",
    );
    fs::create_dir_all(project.0.join("rtl lists/include dir")).unwrap();
    project.write("project.f", "\u{feff}-f \"rtl lists/design.f\"\r\n");
    project.write(
        "rtl lists/design.f",
        "+incdir+\"include dir\" +define+ENABLE\n\"top #1.sv\" // comment",
    );
    project.write(
        "rtl lists/top #1.sv",
        "`ifdef ENABLE\n`include \"driver.svh\"\n`endif\n",
    );
    fs::copy(
        project.0.join("dut.sv"),
        project.0.join("rtl lists/include dir/driver.svh"),
    )
    .unwrap();
    let run = |name: &str| {
        project.run_with_sources(
            ["-f", "project.f"],
            &[
                "--probe",
                "v(pad),v(a),v(b),v(c)",
                "--wave-out",
                &format!("{name}.zwf"),
                "--event-log",
                &format!("{name}.events"),
            ],
        )
    };
    let out = run("selected");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("B.Xinner")
            && stderr.contains("spare__veryl")
            && stderr.contains("falling back to spice"),
        "{stderr}"
    );
    let stdout = success(out);
    let volts = |node: &str| {
        let prefix = format!("v({node}) = ");
        stdout
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    for (node, load) in [("a", 2.), ("b", 3.), ("c", 1.)] {
        assert!(
            (volts(node) / volts("pad") - load / (load + 1.)).abs() < 1e-10,
            "{stdout}"
        );
    }
    project.write(
        "analog ip/src/control.veryl",
        "module leaf (q: input bit) {}",
    );
    fails(
        run("mismatch"),
        &[
            "bank.inc:6",
            "Chip.A.Xinner",
            "leaf__veryl",
            "control.veryl:1",
            "pin mismatch",
        ],
    );
    project.write(
        "views.cfg",
        "config c; design Chip; instance Chip.B.Xinner liblist rtl spice; endconfig",
    );
    fails(run("conflict"), &["duplicate view", "B.Xinner"]);
    project.write(
        "views.cfg",
        "config c; design Chip; default liblist spice veryl; endconfig",
    );
    success(run("spice"));
    project.write("rtl lists/design.f", "-f ../project.f");
    fails(run("cycle"), &["project.f:1", "design.f:1", "recursive"]);
}

#[test]
fn guarded_veryl_uses_public_spectre_pins_even_when_ground_alias_collides() {
    let project = Project::new(
        "simulator lang=spectre
subckt leaf (P GND __zams_formal_gnd)
R1 (P GND) resistor r=1k
ends
subckt leaf__veryl (P GND __zams_formal_gnd)
R1 (P GND) resistor r=2k
ends
subckt stage (p) sel=1
if (sel) { load (p 0 0) leaf }
ends
A (pad) stage
Vdd (vdd 0) vsource dc=1
run tran step=1p stop=30p",
    );
    project.write(
        "views.cfg",
        "amsd { config inst=top.A.load view=veryl fallback=spice }",
    );
    project.write("Veryl.toml", "[project]\nname='ip'\nversion='1.0.0'");
    let source = "pub module Leaf (P: input bit, GND: input bit, __zams_formal_gnd: input bit,) {}";
    project.write("leaf.veryl", source);
    success(project.run(&["--wave-out", "good.zwf", "--event-log", "good.events"]));
    project.write("leaf.veryl", &source.replace("GND", "wrong"));
    fails(
        project.run(&[]),
        &[
            "top.A.load",
            "leaf__veryl",
            "pin mismatch",
            r#"["p", "gnd", "__zams_formal_gnd"]"#,
        ],
    );
}

#[test]
fn swapped_spectre_parent_evaluates_mixed_spice_function_per_call() {
    let deck = SPECTRE.replace(
        "if (sel) { Xinner (p) leaf } else { Xinner (p) spare }",
        "unused (p) missing_dependency
ends
subckt bank__rtl (p) sel=1
simulator lang=spice
.if enabled(sel)
Xinner p leaf
.else
Xinner p spare
.endif
.func enabled(n) {n > 0}
simulator lang=spectre",
    );
    let project = Project::new(&deck);
    project.write(
        "views.cfg",
        &IEEE.replace("default liblist", "cell bank use rtl; default liblist"),
    );
    let out = success(project.run(&["--probe", "v(pad),v(b),v(e)"]));
    let volts = |node: &str| {
        let prefix = format!("v({node}) = ");
        out.lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert!((volts("b") / volts("pad") - 2. / 3.).abs() < 1e-10, "{out}");
    assert!((volts("e") / volts("pad") - 5. / 6.).abs() < 1e-10, "{out}");
}

#[test]
fn nested_filelist_and_guarded_includes_resolve_local_veryl_views() {
    let project = Project::new(
        r#"simulator lang=spectre
subckt bank (p) sel=1
if (sel) {
    include "analog ip/block.scs"
} else {
    R1 (p 0) resistor r=1k
}
ends
A (pad) bank
B (spare) bank sel=0
Vdd (vdd 0) vsource dc=1
run tran step=1p stop=30p"#,
    );
    fs::create_dir_all(project.0.join("analog ip/inner")).unwrap();
    project.write(
        "analog ip/block.scs",
        r#"simulator lang=spectre
mid (p) stage
subckt stage (p) enabled=1
    if (enabled) {
        include "inner/leaf.scs"
    }
    subckt leaf (p)
        R1 (p 0) resistor r=1k
    ends
    subckt leaf__veryl (p)
        R1 (p 0) resistor r=2k
    ends
ends"#,
    );
    project.write(
        "analog ip/inner/leaf.scs",
        "simulator lang=spectre\nbit (p) leaf",
    );
    project.write("analog ip/Veryl.toml", "invalid outer manifest");
    let manifest = "analog ip/inner/Veryl.toml";
    project.write(manifest, "[project]\nname='ip'\nversion='0.6.1'");
    let source = "analog ip/inner/control.veryl";
    project.write(source, "pub module Leaf (P: input bit) {}");
    project.write(
        "views.cfg",
        "config c; design work.Chip; instance Chip.A.mid.bit liblist veryl spice; endconfig",
    );
    fs::create_dir_all(project.0.join("rtl lists/sub")).unwrap();
    project.write(
        "project.f",
        "\u{feff}# design\r\n-f \"rtl lists/wrapper.f\"\r\n",
    );
    project.write("rtl lists/wrapper.f", "// sources\n-f sub/driver.f");
    project.write(
        "rtl lists/sub/driver.f",
        "+define+DRIVER -I ../..\n\"top #1.sv\"",
    );
    project.write(
        "rtl lists/sub/top #1.sv",
        "`ifdef DRIVER\n`include \"dut.sv\"\n`endif\n",
    );
    let sources = ["-f", "project.f"];
    let probes = ["--probe", "v(pad)"];
    let selected = project.record(sources, "selected", &probes);
    let direct = project.record(["--sv", "dut.sv"], "direct", &probes);
    selected.assert_matches(&direct, "nested filelist");
    let run = || {
        project.run_with_sources(
            sources,
            &["--wave-out", "invalid.zwf", "--event-log", "invalid.events"],
        )
    };
    project.write(source, "pub module Leaf (Q: input bit) {}");
    fails(
        run(),
        &[
            "leaf.scs:2",
            "Chip.A.mid.bit",
            "leaf__veryl",
            "control.veryl:1",
            "pin mismatch",
        ],
    );
    project.write(
        source,
        "module Leaf (P: input logic) {}\n\nmodule LEAF (\n P: input bit,\n) {\n}",
    );
    fails(
        run(),
        &[
            "leaf.scs:2",
            "Chip.A.mid.bit",
            "leaf__veryl",
            "Veryl.toml",
            "control.veryl:3: duplicate module",
            "control.veryl:1",
        ],
    );
    project.write(manifest, "# local\n[project]\nname='ip'");
    fails(
        run(),
        &[
            "leaf.scs:2",
            "Chip.A.mid.bit",
            "Veryl.toml line 2: missing project.version",
        ],
    );
    project.write(manifest, "[project]\nname='ip'\nversion='bad'");
    fails(
        run(),
        &[
            "leaf.scs:2",
            "Chip.A.mid.bit",
            "Veryl.toml",
            "line 3",
            "project.version",
        ],
    );
    project.write(
        "views.cfg",
        "config c; design work.Chip; default liblist spice veryl; endconfig",
    );
    let original = project.record(sources, "original", &probes);
    assert!(selected.volts("pad") > original.volts("pad"));
    for (bad, reason) in [
        ("-f ../../project.f", "recursive"),
        ("-I +define+DRIVER", "missing operand for -I"),
        ("+define+DRIVER+BAD-NAME", "expected a simple SV identifier"),
        ("\"top #1.sv", "unterminated quote"),
    ] {
        project.write("rtl lists/sub/driver.f", &format!("// header\n\n{bad}"));
        fails(
            run(),
            &["project.f:2:", "wrapper.f:2:", "driver.f:3:", reason],
        );
    }
}

#[test]
fn veryl_references_bind_relative_to_the_config_and_validate_the_selected_top() {
    let p = Project::new(
        "divider
.subckt cell a b
R1 a b 3k
.ends
.subckt cell__veryl a b
R1 a b 1k
.ends
X1 pad 0 cell
Vdd vdd 0 1
.tran 1p 30p
.end",
    );
    fs::create_dir_all(p.0.join("cfg/rtl")).unwrap();
    p.write(
        "cfg/rtl/Veryl.toml",
        "[project]\nname='demo'\nversion='0.6.1'",
    );
    let mut index = 0;
    let mut run = |config: &str| {
        index += 1;
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&p.0)
            .args([
                "cosim",
                "--netlist",
                "dut.sp",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
                "--digital-backend",
                "icarus",
                "--digital-bin",
                "iverilog",
                "--connect",
                "map.json",
                "--mode",
                "sampled",
                "--probe",
                "v(pad)",
                "--config",
                config,
                "--wave-out",
                &format!("run{index}.zwf"),
                "--event-log",
                &format!("run{index}.events"),
            ])
            .output()
            .unwrap()
    };
    for config in [
        r#"{"views":{"X1":{"project":"rtl/Veryl.toml","top":"Controller"}}}"#,
        r#"amsd { config inst=top.X1 view="veryl" project="rtl" top=Controller }"#,
    ] {
        p.write("cfg/views.cfg", config);
        p.write(
            "cfg/rtl/ctrl.veryl",
            "pub module Controller(A: input logic<8>, b: output bit) {}",
        );
        let selected = success(run("cfg/views.cfg"));
        assert!(selected.contains("v(pad)"), "{selected}");
        for (body, reason) in [
            ("module Other {}", "missing Veryl module Controller"),
            (
                "module Controller(b: output logic,a: input bit) {}",
                "pin mismatch",
            ),
            (
                "module Controller(a: input logic<0>,b: output bit) {}",
                "positive literal width",
            ),
        ] {
            p.write("cfg/rtl/ctrl.veryl", body);
            let out = run("cfg/views.cfg");
            let err = String::from_utf8_lossy(&out.stderr);
            for expected in ["X1", "cell__veryl", "Veryl.toml", reason] {
                assert!(!out.status.success() && err.contains(expected), "{err}");
            }
        }
    }
    p.write(
        "cfg/rtl/ctrl.veryl",
        "module Cell(a: input logic,b: output bit) {}",
    );
    success(run("cfg/rtl/Veryl.toml"));
    p.write("cfg/rtl/ctrl.veryl", "module Other {}");
    fails(
        run("cfg/rtl/Veryl.toml"),
        &["Veryl.toml", "missing Veryl module cell", "Other"],
    );
    p.write(
        "cfg/views.cfg",
        r#"amsd { config inst=X1 view=veryl project="rtl/missing/Veryl.toml" }"#,
    );
    let out = run("cfg/views.cfg");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.replace('\\', "/").contains("rtl/missing/Veryl.toml"),
        "{err}"
    );
}

#[test]
fn amsd_drive_solves_the_loaded_pad_and_tracks_the_library_on_restore() {
    let project = Project::new("loaded pad\nRload pad 0 100\n.tran 1p 30p\n.end");
    let library = "connectmodule tx(input logic d, output electrical a);
        parameter real vsup=1, vlo=0, vhi=vsup, tr=1p, tf=tr*2, r_on=50;
        analog V(a) <+ transition(d ? vhi : vlo, 0, tr, tf);
        endconnectmodule";
    project.write("tx.vams", library);
    project.write(
        "views.cfg",
        r#"amsd {
        ie source="tx.vams" connectmodule=tx vsup=2V r_on=25Ohm tr=2ps
    }"#,
    );
    let run = project.record(
        ["--sv", "dut.sv"],
        "saved",
        &[
            "--mode",
            "sampled",
            "--probe",
            "v(pad)",
            "--save-at",
            "6ps",
            "--save-state",
            "image",
        ],
    );
    assert!(
        run.stderr.contains("saved cosim checkpoint at 6 ps"),
        "{}",
        run.stderr
    );
    // High at 2 V through 25 ohms drives the grounded 100 ohm load.
    assert!((run.volts("pad") - 1.6).abs() < 1e-9, "{}", run.stdout);
    let replay = project.record(
        ["--sv", "dut.sv"],
        "resumed",
        &[
            "--mode",
            "sampled",
            "--probe",
            "v(pad)",
            "--restart",
            "image",
        ],
    );
    replay.assert_matches(&run, "mid-ramp restore");
    project.write("tx.vams", &format!("{library}\n"));
    fails(
        project.run(&[
            "--mode",
            "sampled",
            "--probe",
            "v(pad)",
            "--restart",
            "image",
        ]),
        &["checkpoint format or configuration mismatch"],
    );
}

#[test]
fn included_amsd_resolves_project_and_source_beside_the_child() {
    let p = Project::new(
        r#"simulator lang=spectre
include "sub/child.scs"
subckt cell (p)
Rload (p 0) resistor r=300
ends cell
subckt cell__veryl (p)
Rload (p 0) resistor r=100
ends cell__veryl
X1 (pad) cell
run tran stop=30p"#,
    );
    p.write("views.cfg", "{}");
    fs::create_dir_all(p.0.join("sub/rtl")).unwrap();
    p.write(
        "sub/child.scs",
        r#"amsd {
            config inst=X1 project="rtl" top=Controller
            ie source="tx.vams" connectmodule=tx
        }"#,
    );
    p.write(
        "sub/rtl/Veryl.toml",
        "[project]\nname='demo'\nversion='0.6.1'",
    );
    p.write("sub/rtl/ctrl.veryl", "module Controller(p: input logic) {}");
    p.write(
        "sub/tx.vams",
        "connectmodule tx(input logic d, output electrical a);
            parameter real vsup=2, r_on=25;
            analog V(a) <+ transition(d ? vsup : 0, 0, 1p);
        endconnectmodule",
    );
    let run = p.record(
        ["--sv", "dut.sv"],
        "child",
        &["--mode", "sampled", "--probe", "v(pad)"],
    );
    // Both the 25 ohm driver and the selected 100 ohm load affect this voltage.
    assert!((run.volts("pad") - 1.6).abs() < 1e-9, "{}", run.stdout);
}

#[test]
fn embedded_veryl_project_selects_the_adapter_relative_to_the_deck() {
    let p = Project::new("unused\n.end");
    fs::create_dir_all(p.0.join("deck/rtl")).unwrap();
    p.write(
        "deck/rtl/Veryl.toml",
        "[project]\nname='demo'\nversion='0.6.1'",
    );
    p.write(
        "deck/rtl/ctrl.veryl",
        "pub module Controller(A: input logic<8>, b: output bit) {}",
    );
    let run = |binding: &str| {
        p.write(
            "deck/embedded.scs",
            &format!(
                "simulator lang=spectre
subckt cell (a b)
R1 (a b) resistor r=3k
ends cell
subckt cell__veryl (a b)
R1 (a b) resistor r=1k
ends cell__veryl
V1 (in 0) vsource dc=2
X1 (in out) cell
Rload (out 0) resistor r=1k
amsd {{ config inst=X1 {binding} }}"
            ),
        );
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&p.0)
            .args(["dc", "--netlist", "deck/embedded.scs", "--probe", "v(out)"])
            .output()
            .unwrap()
    };
    assert_eq!(success(run("view=spice")).trim(), "v(out)\n0.5");
    assert_eq!(
        success(run(r#"view="veryl" project="rtl" top=Controller"#)).trim(),
        "v(out)\n1"
    );
    fails(run("view=veryl top=bad.name"), &["X1", "invalid Veryl top"]);
    fails(run("view=rtl project=rtl"), &["X1", "require view=veryl"]);
    fails(
        run("view=veryl top=Controller"),
        &["X1", "no Veryl.toml found"],
    );
}
