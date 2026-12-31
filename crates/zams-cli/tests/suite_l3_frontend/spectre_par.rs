//! Exercise Spectre card translation through the same CLI as the reference decks.
#[path = "../support/analysis_command.rs"]
mod analysis_command;
#[path = "drop_in.rs"]
mod drop_in;

use std::fs;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

fn run(command: &str, deck: &str, args: &[&str]) -> Output {
    run_with_extension(command, deck, "sp", args)
}

fn run_with_extension(command: &str, deck: &str, extension: &str, args: &[&str]) -> Output {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let path = std::env::temp_dir().join(format!(
        "spectre-par-{}-{}.{extension}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    fs::write(&path, deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(analysis_command::args(command))
        .args(["--netlist"])
        .arg(&path)
        .args(args)
        .output()
        .unwrap();
    fs::remove_file(path).unwrap();
    output
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn spectre_spice_resistor_wrapper_can_share_its_model_name() {
    let model = ".model RND r rsh=100";
    let cell = ".subckt rnd a b l=10 w=1\nR0 a b rnd w={w} l={l}\n.ends";
    for (first, last) in [(cell, model), (model, cell)] {
        for load in ["X1 a out rnd", "R1 a out 1k"] {
            let deck = format!(
                "simulator lang=spectre
V1 (a 0) vsource dc=1
simulator lang=spice
{first}
{last}
{load}
R2 out 0 1k"
            );
            let out = success(run_with_extension(
                "dc",
                &deck,
                "scs",
                &["--probe", "v(out)"],
            ));
            assert_eq!(out, "v(out)\n0.5\n");
        }
    }
}

#[test]
fn sampled_hierarchy_respects_local_model_shadowing_outer_cell() {
    let deck = "simulator lang=spectre
subckt load (a b)
r (a b) resistor r=1k
ends
subckt stage (p)
d1 (p 0) load
model load diode is=1p
ends
bias (out 0) vsource dc=max(0.45,0)
dut (out) stage";
    let current = |text| success(run("dc", text, &["--probe", "i(bias)"]));
    let reference = deck.replace("max(0.45,0)", "0.45");
    assert_eq!(current(deck), current(&reference));
    assert_eq!(
        current(deck),
        current(&deck.replace("subckt load", "subckt unused"))
    );
}

#[test]
fn sampled_hierarchy_selects_local_model_or_outer_cell_per_instance() {
    let deck = "simulator lang=spectre
subckt load (a b)
r (a b) resistor r=1k
ends
subckt stage (p) flag=1
d1 (p 0) load
if (flag) { model load diode is=1p }
ends
bias (out 0) vsource dc=0.45
dut (out) stage flag=0
other (aux 0) vsource dc=0.45
active (aux) stage";
    let current = |text: &str, probe| {
        let csv = success(run("dc", text, &["--probe", probe]));
        csv.lines().nth(1).unwrap().parse::<f64>().unwrap()
    };
    let bias = current(deck, "i(bias)");
    assert!((bias + 0.45 / 1000.).abs() < 1e-12, "{bias}");
    let reference = deck.replace(
        "if (flag) { model load diode is=1p }",
        "model load diode is=1p",
    );
    assert_eq!(current(deck, "i(other)"), current(&reference, "i(other)"));
}

#[test]
fn mismatch_width_follows_parallel_instance_count() {
    let deck = "simulator lang=spectre
statistics { mismatch { vary dr dist=gauss std=10 } }
subckt cell (p) dr=0
r (p 0) resistor r=1000+dr
ends
dut (out) cell m=4
drive (0 out) isource dc=4m";
    let csv = success(run("dcmatch", deck, &["--probe", "v(out)"]));
    let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(row[0], "\"mismatch.dut.dr\"");
    assert!((row[1].parse::<f64>().unwrap() - 1.).abs() < 1e-9, "{csv}");
    assert!(
        (row[3].parse::<f64>().unwrap() - 0.005).abs() < 1e-10,
        "{csv}"
    );
    let single = deck.replace("m=4", "m=1").replace("dc=4m", "dc=1m");
    for (mode, scale) in [("mismatch", 0.5), ("process", 1.)] {
        let values = |text: &str| {
            samples(&mc(
                &text.replace("mismatch", mode),
                "v(out)",
                mode,
                "8",
                "1",
            ))
        };
        for (one, four) in values(&single).into_iter().zip(values(deck)) {
            assert!(((four - 1.) - scale * (one - 1.)).abs() < 1e-12);
        }
    }
}

#[test]
fn mos1_threshold_mismatch_reaches_dc_ac_and_transient_readouts() {
    let deck = "simulator lang=spectre
parameters vt=.45
statistics { mismatch { vary vt dist=gauss std=.01 } }
source (gate 0) vsource dc=.8 mag=1
supply (rail 0) vsource dc=1
load (rail out) resistor r=2k
model nch nmos vto=vt kp=.0001 lambda=0
device (out gate 0 0) nch w=2u l=1u
resp ac freq=1k";
    let check = |command, text, args: &[&str], expected: f64| {
        let csv = success(run(
            command,
            text,
            &[&["--probe", "v(out)"][..], args].concat(),
        ));
        let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        let value = |i: usize| row[i].parse::<f64>().unwrap();
        assert!((value(4) / expected - 1.).abs() < 1e-4, "{csv}");
        let sigma = if command == "acmatch" { 10 } else { 3 };
        assert!((value(sigma) / expected.abs() - 1.).abs() < 1e-4, "{csv}");
    };
    // Saturation gives Vout = 1 - 0.2 (Vg - Vt)^2. AC gain is its gate slope.
    check("dcmatch", deck, &[], 0.0014);
    check("acmatch", deck, &[], 0.004);
    // The gate draw has a solver axis. Perfect correlation with the
    // threshold draw should cancel both sensitivities in the total spread.
    let correlated = deck
        .replace("parameters vt=.45", "parameters vt=.45 vg=.8")
        .replace("dc=.8", "dc=vg")
        .replace(
            "std=.01 }",
            "std=.01 vary vg dist=gauss std=.01 correlate param=[vg vt] cc=1 }",
        );
    for (cmd, sigma) in [("dcmatch", 3), ("acmatch", 10)] {
        let report = deterministic(cmd, &correlated, &["--probe", "v(out)"]);
        assert_eq!(report.lines().count(), 3);
        for line in report.lines().skip(1) {
            let row: Vec<_> = line.split(',').collect();
            assert!(row[4].parse::<f64>().unwrap().abs() > 0.001, "{report}");
            assert!(row[sigma].parse::<f64>().unwrap() < 1e-8, "{report}");
        }
    }
    // With a 0.1 V/ns ramp, a +10 mV threshold shift delays the edge by 100 ps.
    let ramp = deck
        .replace("dc=.8 mag=1", "type=pwl wave=[0 0 10n 1]")
        .replace("resp ac freq=1k", "time tran stop=10n maxstep=50p");
    check("tranmatch", &ramp, &["--threshold", ".9755"], 1e-10);
}

#[test]
fn mismatch_shared_by_filter_and_mixed_language_resistor_follows_dc_sweep() {
    let deck = "simulator lang=spectre
parameters k=2
statistics { mismatch { vary k dist=gauss std=.01 } }
drive (in 0) vsource dc=1
amp (out 0 in 0) svcvs numer=[1] denom=[1 1u] gain=k
scan dc dev=drive start=1 stop=2 step=1
simulator lang=spice
R1 out 0 R={1000+k}";
    let csv = deterministic("dcmatch", deck, &["--probe", "i(amp)"]);
    assert_eq!(csv.lines().count(), 3);
    for line in csv.lines().skip(1) {
        let row: Vec<_> = line.split(',').collect();
        let value = |i: usize| row[i].parse::<f64>().unwrap();
        // I = -Vin * k / (1000 + k).
        assert!(
            (value(5) + value(0) * 10. / 1002_f64.powi(2)).abs() < 1e-12,
            "{csv}"
        );
    }
}

#[test]
fn diode_model_matches_native_breakdown_and_charge() {
    let spectre = "simulator lang=spectre
parameters r=25Ohm
V1 (a 0) vsource dc=-5.6 mag=1
junction (a 0) clamp
model clamp diode (is=1pA rs=r bv=5.6V ibv=1mA cj0=2pF pb=.8V mj=.4)
scan dc dev=V1 start=-5.6 stop=-5.5 lin=2
resp ac freq=2MHz";
    let spice = "reference
V1 a 0 DC -5.6 AC 1
D1 a 0 clamp
.model clamp D(IS=1p RS=25 BV=5.6 IBV=1m CJO=2p VJ=.8 M=.4)
.dc V1 -5.6 -5.5 {(-5.5+5.6)/2}
.ac lin 1 2meg 2meg";
    for cmd in ["dc", "ac"] {
        let args = ["--probe", "i(v1)"];
        assert_eq!(
            success(run(cmd, spectre, &args)),
            success(run(cmd, spice, &args))
        );
    }
}

#[test]
fn included_diode_accepts_rs_alone_and_locates_unknown_parameters() {
    let model = std::env::temp_dir().join(format!("spectre-par-model-{}.scs", std::process::id()));
    let deck = format!(
        "simulator lang=spectre\ninclude \"{}\" section=tt\nV1 (a 0) vsource dc=.7\njunction (a 0) clamp",
        model.display()
    );
    let reference = "reference\nV1 a 0 .7\nD1 a 0 clamp\n.model clamp D(RS=1)";
    let write_model = |param| {
        let library = format!(
            "library lib\nsection tt\n// comment\nmodel clamp diode {param}=1\nendsection tt\nendlibrary"
        );
        fs::write(&model, library).unwrap();
    };
    write_model("rs");
    let args = ["--probe", "i(v1)"];
    let valid = run("dc", &deck, &args);
    write_model("rs99");
    let invalid = run("dc", &deck, &args);
    let model_canon = zams_api::clean_canonicalize(&model).unwrap();
    fs::remove_file(&model).unwrap();

    assert_eq!(success(valid), success(run("dc", reference, &args)));
    let err = String::from_utf8(invalid.stderr).unwrap();
    assert!(!invalid.status.success());
    assert!(
        err.contains(&format!("{}:4:", model_canon.display())) && err.contains("rs99"),
        "{err}"
    );
}

#[test]
fn four_reports_public_spectre_current_names() {
    let deck = "simulator lang=spectre
drive (out 0) vsource type=sine ampl=1 freq=1k mag=1
load (out 0) resistor r=1k
simulator lang=spice
.tran 10u 1m
.four 1k I(Drive)";
    for cmd in ["four", "fft"] {
        let csv = success(run(cmd, deck, &["--harmonics", "1"]));
        assert!(
            csv.contains("i(drive)") && !csv.contains("v__drive"),
            "{csv}"
        );
    }
    let output = run("sim", deck, &["--json-out", "-"]);
    let log = String::from_utf8_lossy(&output.stderr);
    assert!(
        log.contains(".four i(drive) at") && !log.contains("v__drive"),
        "{log}"
    );
    let json = success(output);
    assert!(
        json.contains("i(drive)") && !json.contains("v__drive"),
        "{json}"
    );
}

#[test]
fn tf_aliases_bind_voltage_and_branch_outputs() {
    let spectre = "simulator lang=spectre
drive (in 0) vsource dc=1 mag=1
sense (in mid) vsource dc=0 mag=0
load (mid out) resistor r=1k
bottom (out 0) resistor r=3k";
    let spice = "reference
Vdrive in 0 1
Vsense in mid 0
R1 mid out 1k
R2 out 0 3k";
    for (card, reference) in [
        ("gain (in out) tf iprobe=drive", "v(in,out)"),
        ("gain tf output=V(out) input=drive", "v(out)"),
        ("gain tf oprobe=sense iprobe=drive", "i(Vsense)"),
        ("gain tf output=I(sense) input=drive", "i(Vsense)"),
    ] {
        assert_eq!(
            success(run("tf", &format!("{spectre}\n{card}"), &[])),
            success(run("tf", &format!("{spice}\n.tf {reference} Vdrive"), &[]))
        );
    }
}

#[test]
fn quoted_analysis_probes_match_bare_names_and_expressions() {
    let circuit = "simulator lang=spectre
drive (in 0) vsource dc=1 mag=1
loop_probe (in mid) iprobe
load (mid out) resistor r=1k
bottom (out 0) resistor r=2k";
    for (cmd, card) in [
        ("tf", r#"gain tf output="V(out)" input="drive""#),
        ("tf", r#"gain tf oprobe="loop_probe" iprobe="drive""#),
        (
            "noise",
            r#"n noise output="V(out,0)" iprobe="drive" freq=1k"#,
        ),
        ("stb", r#"s stb probe="loop_probe" freq=1k"#),
    ] {
        let quoted = format!("{circuit}\n{card}");
        assert_eq!(
            success(run(cmd, &quoted, &[])),
            success(run(cmd, &quoted.replace('"', ""), &[])),
            "{card}"
        );
    }
}

#[test]
fn linear_grid_binds_local_counts_and_keeps_the_inner_axis_fastest() {
    let spectre = "simulator lang=spectre
parameters n=9
inst (out) dc n=2
subckt dc (out) n=1
drive (in 0) vsource dc=1 mag=1
load (0 out) isource dc=1 mag=0
path (in out) resistor r=2";
    let expected = "outer_value,inner_value,v(out)\n2,1,5\n2,0,4\n2,-1,3\n1,1,3\n1,0,2\n1,-1,1\n";
    for card in [
        "sw sweep dev=load param=dc start=2 stop=1 step=-1 {\nscan dc dev=drive start=1 stop=-1 lin=n\n}",
        "scan dc dev=drive start=1 stop=-1 lin=n dev2=load start2=2 stop2=1 lin2=n-1",
    ] {
        let deck = format!("{spectre}\n{card}\nends dc");
        assert_eq!(success(run("dc", &deck, &["--probe", "v(out)"])), expected);
    }
}

#[test]
fn spectre_sweeps_bind_embedded_spice_sources_case_insensitively() {
    for axis in ["start=0 stop=2 step=1", "values=[0 1 2]"] {
        let deck = format!(
            "simulator lang=spectre
simulator lang=spice
V1 out 0 1
simulator lang=spectre
s sweep dev=v1 {axis} {{
op1 dc
}}"
        );
        let csv = deterministic("dc", &deck, &["--probe", "v(out)"]);
        assert_eq!(
            csv.lines().skip(1).collect::<Vec<_>>(),
            ["0,0", "1,1", "2,2"]
        );
    }
}

#[test]
fn dc_override_replaces_spectre_device_values_once() {
    let deck = "simulator lang=spectre
vin (out 0) vsource dc=0
s sweep dev=vin param=dc values=[0 2 1] {
  op1 dc
}";
    let args = [
        "--probe", "v(out)", "--source", "vin", "--start", "3", "--stop", "4", "--step", "1",
    ];
    assert_eq!(
        success(run("dc", deck, &args)),
        "source_value,v(out)\n3,3\n4,4\n"
    );
}

#[test]
fn dc_accepts_a_linear_range_around_an_operating_point() {
    let circuit = "simulator lang=spectre\ndrive (out 0) vsource dc=1";
    for (card, rows) in [
        ("scan dc dev=drive stop=2 lin=2", "0,0\n1,1\n2,2\n"),
        (
            "outer sweep dev=drive center=1 span=2 lin=2 {\nbias dc\n}",
            "0,0\n1,1\n2,2\n",
        ),
        ("scan dc dev=drive center=1 lin=2", "1,1\n"),
    ] {
        assert_eq!(
            success(run(
                "dc",
                &format!("{circuit}\n{card}"),
                &["--probe", "v(out)"]
            )),
            format!("source_value,v(out)\n{rows}")
        );
    }
}

#[test]
fn invalid_grids_and_conflicting_diode_aliases_are_located() {
    for (card, message) in [
        ("model d1 diode cj0=1p cjo=2p", "duplicate"),
        (r#"scan dc dev=drive start=0 stop="wide" lin=2"#, "wide"),
        (
            "scan dc dev=drive start=1 stop=2 lin=n/2",
            "positive integer",
        ),
        ("scan dc dev=drive start=1 stop=2 step=.5 lin=2", "step"),
        (
            "scan dc dev=drive start=1 stop=2 lin=2 dev2=drive start2=2 stop2=1 lin2=1",
            "distinct",
        ),
    ] {
        let deck =
            format!("simulator lang=spectre\nparameters n=1\ndrive (out 0) vsource dc=1\n{card}");
        let out = run("dc", &deck, &["--probe", "v(out)"]);
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success() && err.contains(".sp:4:") && err.contains(message),
            "{err}"
        );
    }
}

#[test]
fn unused_subcircuit_dc_cannot_override_the_top_level_grid() {
    let top = "scan dc dev=drive start=0 stop=1 lin=2";
    let cell = "subckt unused (p)\nlocal (p 0) vsource dc=1\nsweep dc dev=local start=2 stop=9 lin=7\nends unused";
    for statements in [format!("{top}\n{cell}"), format!("{cell}\n{top}")] {
        let deck = format!("simulator lang=spectre\ndrive (out 0) vsource dc=1\n{statements}");
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out)"])),
            "source_value,v(out)\n0,0\n0.5,0.5\n1,1\n"
        );
    }
}

#[test]
fn explicit_step_replaces_a_previous_top_level_linear_grid() {
    // Regression: this used to silently replace the first grid.
    let src = "simulator lang=spectre
drive (out 0) vsource dc=1
first dc dev=drive start=0 stop=10 lin=2
last dc dev=drive start=3 stop=1 step=-1";
    assert_dc_error(src, 4, "duplicate dc analysis");
}

#[test]
fn duplicate_dc_analysis_is_located_for_both_sweep_orders() {
    let prefix = "simulator lang=spectre\ndrive (out 0) vsource dc=1";
    for last in ["dc", "dc dev=drive start=0 stop=2 step=1"] {
        assert_dc_error(
            &format!("{prefix}\nfirst dc\nsecond {last}"),
            4,
            "duplicate dc analysis",
        );
    }
    for last in ["step=1", "lin=3"] {
        let src = format!("{prefix}\nfirst dc dev=drive start=0 stop=2 step=1\nsecond dc dev=drive start=0 stop=3 {last}");
        assert_dc_error(&src, 4, "duplicate dc analysis");
        assert!(success(run(
            "dc",
            &format!("{} }}", src.replace("second dc", "if (0) { second dc")),
            &["--probe", "v(out)"]
        ))
        .contains("2,2"));
    }
}

#[test]
fn declared_masters_override_analysis_and_primitive_keywords() {
    let prefix = "simulator lang=spectre\ndrive (in 0) vsource dc=.5";
    let args = ["--probe", "i(drive)"];
    let reference = success(run(
        "dc",
        &format!("{prefix}\ndut (in 0) regular\nmodel regular diode is=2p"),
        &args,
    ));
    for master in [
        "pz", "dc", "ac", "tf", "noise", "xf", "tran", "diode", "port",
    ] {
        for pins in ["(in 0)", "in 0"] {
            let deck = format!("{prefix}\ndut {pins} {master}\nmodel {master} diode is=2p");
            assert_eq!(success(run("dc", &deck, &args)), reference, "{master}");
            let deck = format!("{prefix}\ndut {pins} {master}\nsubckt {master} (a b)\nload (a b) resistor r=1k\nends {master}");
            assert_eq!(
                success(run("dc", &deck, &args)),
                "i(drive)\n-0.0005\n",
                "{master}"
            );
        }
    }
}

#[test]
fn only_instantiated_local_dc_grids_can_bind_the_sweep() {
    let used = "subckt active (out)\ndrive (out 0) vsource dc=1\nscan dc dev=drive start=0 stop=2 lin=2\nends active";
    let unused = "subckt unused (out)\ndrive (out 0) vsource dc=1\nscan dc dev=drive start=3 stop=7 lin=2\nends unused";
    for cells in [format!("{used}\n{unused}"), format!("{unused}\n{used}")] {
        let src = format!("simulator lang=spectre\ninst (out) active\n{cells}");
        assert_eq!(
            success(run("dc", &src, &["--probe", "v(out)"])),
            "source_value,v(out)\n0,0\n1,1\n2,2\n"
        );
    }
}

#[test]
fn dc_annotations_preserve_the_sweep_and_operating_point_in_either_order() {
    for scan in [
        "scan dc dev=drive start=0 stop=1 lin=2",
        "subckt sweep (p)\nscan dc dev=drive start=0 stop=1 lin=2\ndrive (p 0) vsource dc=1\nends sweep\nx1 (out) sweep",
    ] {
        for cards in [format!("{scan}\nbias dc annotate=status"), format!("bias dc annotate=status\n{scan}")] {
            let supply = if scan.starts_with("subckt") { "" } else { "drive (out 0) vsource dc=1" };
            let src = format!("simulator lang=spectre\n{supply}\n{cards}");
            assert_eq!(success(run("dc", &src, &["--probe", "v(out)"])),
                "source_value,v(out)\n0,0\n0.5,0.5\n1,1\n");
        }
    }
}

fn mc(deck: &str, probe: &str, mode: &str, runs: &str, threads: &str) -> String {
    success(run(
        "mc",
        deck,
        &[
            "--probe",
            probe,
            "--variation",
            mode,
            "--runs",
            runs,
            "--seed",
            "42",
            "--threads",
            threads,
        ],
    ))
}

fn samples(csv: &str) -> Vec<f64> {
    csv.lines()
        .skip(1)
        .enumerate()
        .map(|(i, line)| {
            let (index, value) = line.split_once(',').unwrap();
            assert_eq!(index.parse::<usize>().unwrap(), i);
            value.parse().unwrap()
        })
        .collect()
}

#[test]
fn issue_1495_mixed_spice_arguments_and_defaults_replay_each_trial() {
    let xarg = "simulator lang=spectre
V1 (a 0) vsource dc=0.8
R2 (out 0) resistor r=1k
simulator lang=spice
X1 a out c rr=agauss(1k,100,1)
.subckt c a b rr=1k
R1 a b {rr}
.ends
";
    let header = xarg
        .replace(" c rr=agauss(1k,100,1)", " c")
        .replace(" rr=1k", " rr=agauss(1k,100,1)");
    let spice = format!(
        "* t\nV1 a 0 0.8\nR2 out 0 1k\n{}.end\n",
        xarg.split_once("lang=spice\n").unwrap().1
    );
    let mc = |deck: &str, ext, threads, extra: &[&str]| {
        let args = [
            "--runs",
            "200",
            "--seed",
            "2",
            "--probe",
            "v(out)",
            "--analysis",
            "dc",
            "--threads",
            threads,
        ];
        run_with_extension("mc", deck, ext, &[args.as_slice(), extra].concat())
    };
    let reference = success(mc(&spice, "sp", "1", &[]));
    assert_eq!(reference.lines().count(), 201);
    let limit = ["--spec", "v(out) > 0.39", "--min-yield", "90"];
    let summary = |deck: &str, ext, threads| {
        let out = mc(deck, ext, threads, &limit);
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let expected = summary(&spice, "sp", "1");
    let row: Vec<_> = expected.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(
        &row[..3],
        ["200", "0.40087880764075196", "0.02080449775854249"]
    );
    assert_eq!(&row[14..], ["132", "0.66", "90"]);
    let spice_only = spice.replace("* t", "simulator lang=spice");
    for deck in [xarg, &header, &spice_only] {
        for threads in ["1", "4"] {
            assert_eq!(summary(deck, "scs", threads), expected);
            assert_eq!(success(mc(deck, "scs", threads, &[])), reference);
        }
        let dc = success(run_with_extension(
            "dcmatch",
            deck,
            "scs",
            &["--probe", "v(out)"],
        ));
        let row: Vec<_> = dc.lines().nth(1).unwrap().split(',').collect();
        assert_eq!(row[0], "\"x1.rr.[0]\"");
        assert!(
            (row[3].parse::<f64>().unwrap() - 0.02).abs() < 1e-12,
            "{dc}"
        );
    }
}

#[test]
fn issue_1495_spice_calls_share_named_draws_and_sample_local_arguments_per_instance() {
    let deck = |arg, stats| {
        format!(
            "simulator lang=spectre
subckt cell (p) r=1k
R1 (p 0) resistor r=r
ends
{stats}
simulator lang=spice
I1 0 p 1m
I2 0 q 1m
X1 p cell {arg}
X2 q cell {arg}"
        )
    };
    let check = |text: &str, mode, shared| {
        let sample = |threads| mc(text, "v(p),v(q)", mode, "16", threads);
        let serial = sample("1");
        assert_eq!(serial, sample("4"));
        let rows: Vec<_> = serial
            .lines()
            .skip(1)
            .map(|line| {
                let (_, pair) = line.split_once(',').unwrap();
                let (p, q) = pair.split_once(',').unwrap();
                assert_eq!(p == q, shared, "{line}");
                (p, q)
            })
            .collect();
        assert_eq!(rows.len(), 16);
        assert_ne!(rows[0].0, rows[1].0);
        assert_ne!(rows[0].1, rows[1].1);
    };
    for arg in ["r=GaUsS(1k,0.1,1)", "r=1k m='agauss(1,0.1,1)'"] {
        check(&deck(arg, ""), "mismatch", false);
    }
    let named = deck("r=r0", "") + "\n.param r0=agauss(1k,100,1)";
    check(&named, "mismatch", true);
    let stats = deck(
        "",
        "statistics {
    process { vary r dist=gauss std=100 }
    mismatch { vary r dist=unif N=100 }
}",
    );
    check(&stats, "process", true);
    check(&stats, "mismatch", false);
}

#[test]
fn statistics_moments_and_worker_replay() {
    // N(0,1) conditioned on |Z| <= 2. For the lognormal, compute the
    // moments in output units: E[exp(tZ)] = exp(t²/2) *
    // (Phi(2-t)-Phi(-2-t))/(Phi(2)-Phi(-2)).
    for (law, nominal, expected_mean, expected_sigma, lo, hi) in [
        (
            "gauss std=width percent=yes",
            10.,
            10.,
            0.8796256610342398,
            8.,
            12.,
        ),
        (
            "lnorm std=0.1",
            2.,
            2.0077492242297263,
            0.1766953318837202,
            2. * (-0.2f64).exp(),
            2. * 0.2f64.exp(),
        ),
        (
            "unif N=10 percent=yes",
            20.,
            20.,
            2. / 3f64.sqrt(),
            18.,
            22.,
        ),
    ] {
        let deck = format!(
            "simulator lang=spectre
parameters p={nominal} width=10
statistics {{ process {{ vary p dist={law} }} truncate tr=2 }}
Source (out 0) vsource dc=p"
        );
        let serial = mc(&deck, "v(out)", "process", "1024", "1");
        assert_eq!(serial, mc(&deck, "v(out)", "process", "1024", "20"));
        let values = samples(&serial);
        assert_eq!(values.len(), 1024);
        assert!(values.iter().all(|v| (lo..=hi).contains(v)));
        let mean = values.iter().sum::<f64>() / 1024.;
        let sd = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / 1023.).sqrt();
        let mean_error = (mean - expected_mean) / expected_sigma;
        let std_error = sd / expected_sigma - 1.;
        eprintln!(
            "{law}: mean error {mean_error:.6} sigma, std error {:.3}%",
            100. * std_error
        );
        assert!(mean_error.abs() <= 0.05, "{law} mean {mean}");
        assert!(std_error.abs() <= 0.05, "{law} sd {sd}");
    }
}

#[test]
fn statistical_paths_and_shared_process() {
    // The name "arm.leaf" is one escaped component. It must not collide
    // with the leaf in the separately declared "arm" hierarchy.
    let pre = "simulator lang=spectre
statistics { process { vary dv dist=gauss std=1 } mismatch { vary dv dist=gauss std=1 } }
parameters dv=0
subckt cell (p)
parameters local=dv
drive (p 0) vsource dc=local
ends
subckt pair (P)
leaf (P) cell
load (P 0) resistor r=1000
ends";
    let deck = format!("{pre}\nArm (a) pair\nArm.Leaf (b) cell");
    let reordered = format!("{pre}\nArm.Leaf (b) cell\nArm (a) pair");
    let get = |deck: &str, p, mode| samples(&mc(deck, p, mode, "32", "1"));
    let process = get(&deck, "v(a)", "process");
    assert_eq!(process, get(&deck, "v(b)", "process"));
    let ma = get(&deck, "v(a)", "mismatch");
    let mb = get(&deck, "v(b)", "mismatch");
    assert_ne!(ma, mb);
    assert_eq!(ma, get(&reordered, "v(a)", "mismatch"));
    assert_eq!(mb, get(&reordered, "v(b)", "mismatch"));
    let all = get(&deck, "v(a)", "all");
    assert_eq!(
        all,
        process
            .iter()
            .zip(ma)
            .map(|(p, m)| p + m)
            .collect::<Vec<_>>()
    );
    assert_eq!(
        success(run("dc", &deck, &["--probe", "v(a)"]))
            .lines()
            .last()
            .unwrap()
            .split(',')
            .next_back(),
        Some("0")
    );
}

#[test]
fn matched_divider_forwards_process_and_draws_mismatch_per_instance() {
    let deck = "simulator lang=spectre
parameters r=1k
statistics { process { vary r dist=gauss std=5 percent=yes } mismatch { vary r dist=gauss std=2 percent=yes } }
subckt arm (p n) r=100
load (p n) resistor r=r
ends
subckt upper (p n) r=100
leg (p n) arm r=r
ends
drive (in 0) vsource dc=1
top (in mid) upper r=2k
bottom (mid 0) arm r=2k";
    // The reference supplies the same nominal directly at both leaves, with
    // identical paths and draw keys. The caller's local r shadows the global r.
    let reference = deck.replace("leg (p n) arm r=r", "leg (p n) arm r=2k");
    for mode in ["process", "mismatch", "all"] {
        let output = mc(deck, "v(mid)", mode, "16", "1");
        assert_eq!(output, mc(&reference, "v(mid)", mode, "16", "1"));
        let values = samples(&output);
        if mode == "process" {
            assert!(values.iter().all(|v| (v - 0.5).abs() < 1e-8));
        } else {
            assert!(values.iter().any(|v| (v - 0.5).abs() > 1e-3));
        }
    }
}

#[test]
fn explicit_variation_requires_statistics() {
    let deck = "simulator lang=spectre\ndrive (out 0) vsource dc=1";
    let args = [
        "--probe", "v(out)", "--runs", "1", "--source", "drive", "--mean", "1", "--sigma", "0",
    ];
    assert_eq!(
        success(run("mc", deck, &args)),
        "run,source_value,v(out)\n0,1,1\n"
    );
    for mode in ["all", "process", "mismatch"] {
        let out = run(
            "mc",
            deck,
            &[args.as_slice(), &["--variation", mode]].concat(),
        );
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr)
            .contains("--variation requires a Spectre statistics block"));
    }
}

#[test]
fn statistics_rejects_correlation_and_invalid_options() {
    for (body, diagnostic) in [
        ("correlate param=[p q] cc=0.2", "correlate"),
        ("process { correlate param=[p q] cc=0.2 }", "correlate"),
        ("process { vary p dist=gauss std=1 vary q dist=gauss std=1 vary r dist=gauss std=1 } correlate param=[p q r] cc=-0.8", "non-PSD"),
        ("mismatch { vary p dist=gauss std=1 } correlate dev=[a b] cc=2", "non-PSD"),
        ("process { vary p dist=unif N=1 vary q dist=gauss std=1 } correlate param=[q p] cc=.2", "gauss or lnorm"),
        ("process { vary p dist=bogus std=2 }", "dist="),
        ("process { vary p dist=unif std=2 }", "requires n"),
        (
            "mismatch { vary p dist=gauss std=2 percent=maybe }",
            "percent",
        ),
        (
            "process { vary p dist=gauss std=1 } truncate tr=0",
            "truncation",
        ),
    ] {
        let deck=format!("simulator lang=spectre\nstatistics {{ {body} }}\nparameters p=1\nV1 (n 0) vsource dc=p");
        let output = run("mc", &deck, &["--probe", "v(n)", "--runs", "1"]);
        let err = String::from_utf8(output.stderr).unwrap();
        assert!(
            !output.status.success() && err.contains(":2:") && err.contains(diagnostic),
            "{err}"
        );
    }
}

#[test]
fn statistics_sweep_and_local_truncation() {
    // Vary the swept nominal, with a local truncation expression declared
    // after the vary card. The global cutoff is deliberately much larger.
    let deck = "simulator lang=spectre
parameters p=100 lim=0.1
statistics {
  mismatch { vary p dist=gauss std=10 percent=yes
             truncate tr=lim }
  truncate tr=3
}
subckt cell (pout)
out (pout 0) vsource dc=p
ends
unit (sample) cell
simulator lang=spice
.step param p list 10 20";
    let csv = mc(deck, "v(sample)", "mismatch", "32", "1");
    assert_eq!(csv, mc(deck, "v(sample)", "mismatch", "32", "20"));
    let rows = csv
        .lines()
        .skip(1)
        .map(|l| {
            l.split(',')
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 64);
    for (lo, hi) in rows[..32].iter().zip(&rows[32..]) {
        assert_eq!((lo[0], hi[0]), (10., 20.));
        assert_ne!(lo[2], 10.);
        assert!((lo[2] - 10.).abs() <= 0.1);
        assert_eq!(2. * lo[2], hi[2]);
    }
}

#[test]
fn statistics_percent_uses_the_process_sample_as_mismatch_center() {
    let deck = "simulator lang=spectre
statistics { process { vary r dist=unif N=2 } mismatch { vary r dist=unif N=10 percent=yes } }
subckt cell (out) r=10
drive (out 0) vsource dc=r
ends
A (out) cell";
    let get = |mode| samples(&mc(deck, "v(out)", mode, "24", "1"));
    let all = get("all");
    let process = get("process");
    let mismatch = get("mismatch");
    for ((a, p), m) in all.into_iter().zip(process).zip(mismatch) {
        assert!((a - p * m / 10.).abs() < 5e-15);
    }
    let default = success(run(
        "mc",
        deck,
        &["--probe", "v(out)", "--seed", "42", "--runs", "24"],
    ));
    assert_eq!(samples(&default), get("all"));
    let bad = run(
        "mc",
        deck,
        &["--probe", "v(out)", "--runs", "1", "--variation", "both"],
    );
    assert!(!bad.status.success());
    assert!(String::from_utf8(bad.stderr)
        .unwrap()
        .contains("--variation"));
}

#[test]
fn renamed_call_arguments_exclude_parent_mismatch_and_expressions_receive_process_variation() {
    let deck = "simulator lang=spectre
parameters r_nom=1000
statistics { process { vary r_nom dist=gauss std=50 } mismatch { vary r_nom dist=gauss std=20 } }
subckt arm (p n) r_val=10
load (p n) resistor r=r_val
ends
drive (in 0) vsource dc=1
top (in mid) arm r_val=r_nom
bottom (mid 0) resistor r=1000";
    // r_val has no law of its own. Both spellings receive r_nom's sample.
    let expected = deck.replace("r_val=r_nom", "r_val=1*r_nom");
    for mode in ["all", "mismatch", "process"] {
        let csv = mc(deck, "v(mid)", mode, "8", "1");
        assert_eq!(csv, mc(&expected, "v(mid)", mode, "8", "1"));
        assert!(samples(&csv).iter().any(|&v| v != 0.5));
    }
    let direct = deck
        .replace("r_val", "r_nom")
        .replace("arm r_nom=r_nom", "arm r_nom=1000");
    let expression = direct.replace("arm r_nom=1000", "arm r_nom=1000+0*r_nom");
    assert_eq!(
        mc(&expression, "v(mid)", "process", "8", "1"),
        mc(&direct, "v(mid)", "process", "8", "1")
    );
}

#[test]
fn issue_1165_bare_arguments_share_the_parent_sample_with_the_child() {
    let ratio = include_str!("../../../../tests/fixtures/issues/1165/ratio.scs");
    let reference = ratio.replace("ohms=r", "ohms=1*r");
    let expected = mc(&reference, "v(out)", "mismatch", "16", "1");
    assert!(samples(&expected).iter().all(|&v| (v - 0.5).abs() < 1e-14));
    let mismatch = |text: &str| success(run("dcmatch", text, &["--probe", "v(out)"]));
    let zero = mismatch(&reference);
    assert!(zero
        .lines()
        .skip(1)
        .all(|row| row.split(',').nth(3) == Some("0")));
    for rhs in ["r", "(r)", "{r}", "+r", "rr"] {
        let deck = ratio
            .replace("parameters r=1k", "parameters r=1k rr=r")
            .replace("ohms=r", &format!("ohms={rhs}"));
        assert_eq!(
            mc(&deck, "v(out)", "mismatch", "16", "4"),
            expected,
            "{rhs}"
        );
        assert_eq!(mismatch(&deck), zero, "{rhs}");
    }
    let circuit = ratio.replace("vsource dc=1", "vsource dc=1 mag=1");
    for (mode, card) in [
        ("dc", "op1 dc"),
        ("ac", "a ac freq=1k"),
        ("tran", "t tran step=1n stop=2n"),
    ] {
        let deck = circuit.replace("op1 dc", card);
        let output = success(run(
            "mc",
            &deck,
            &[
                "--analysis",
                mode,
                "--runs",
                "4",
                "--seed",
                "1",
                "--threads",
                "1",
                "--probe",
                "v(out)",
            ],
        ));
        assert_eq!(
            output,
            "run,status,v(out)\n0,ok,0.5\n1,ok,0.5\n2,ok,0.5\n3,ok,0.5\n"
        );
    }

    let vt = include_str!("../../../../tests/fixtures/issues/1165/vt.scs");
    let reference = vt.replace("shift=dvt", "shift=dvt*1");
    let output = mc(vt, "v(g)", "mismatch", "32", "1");
    assert_eq!(output, mc(&reference, "v(g)", "mismatch", "32", "4"));
    assert!(samples(&output).windows(2).any(|p| p[0] != p[1]));
    let report = success(run("dcmatch", vt, &["--probe", "v(g)"]));
    let sigma = report
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(3)
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((sigma - 0.005).abs() < 1e-10, "{report}");
}

#[test]
fn call_argument_aliases_use_process_only_dependencies() {
    let direct = "simulator lang=spectre
parameters r_nom=1000
statistics { process { vary r_nom dist=gauss std=50 } mismatch { vary r_nom dist=gauss std=20 } }
subckt arm (p n) r_val=1
load (p n) resistor r=r_val
ends
drive (in 0) vsource dc=1
top (in mid) arm r_val=2*r_nom
bottom (mid 0) resistor r=1000";
    let indirect = direct
        .replace(
            "parameters r_nom=1000",
            "parameters twice=2*alias alias=r_nom r_nom=1000",
        )
        .replace("r_val=2*r_nom", "r_val=twice");
    // A device-only expression may be singular at the process nominal yet
    // defined after mismatch sampling. Calls that never read it still work.
    let observed = format!("{direct}\nmonitor (nom 0) vsource dc=r_nom");
    let process = samples(&mc(&observed, "v(nom)", "process", "1", "1"))[0];
    let device_only = observed.replace(
        "parameters r_nom=1000",
        &format!("parameters r_nom=1000 local=1/(r_nom-{process})"),
    );
    assert_eq!(
        mc(&device_only, "v(mid)", "all", "1", "1"),
        mc(&observed, "v(mid)", "all", "1", "1")
    );
    for mode in ["all", "mismatch", "process"] {
        assert_eq!(
            mc(&indirect, "v(mid)", mode, "8", "1"),
            mc(direct, "v(mid)", mode, "8", "1")
        );
    }
}

fn correlation_deck(mode: &str, rho: f64, reversed: bool) -> String {
    let (vary, selector, circuit) = match mode {
        "process" => {
            let p = "vary p dist=gauss std=1";
            let q = "vary q dist=lnorm std=.5";
            let (vary, selector) = if reversed {
                (format!("{q} {p}"), "param=[q p]")
            } else {
                (format!("{p} {q}"), "param=[p q]")
            };
            let circuit = "P1 (a 0) vsource dc=p\nQ1 (b 0) vsource dc=q";
            (vary, selector, circuit.to_owned())
        }
        "mismatch" => {
            let (selector, calls) = if reversed {
                ("dev=[right left]", "Right (b) leg\nLeft (a) leg")
            } else {
                ("dev=[left right]", "Left (a) leg\nRight (b) leg")
            };
            let circuit = format!("subckt leg (out)\nQ1 (out 0) vsource dc=q\nends\n{calls}");
            ("vary q dist=lnorm std=.5".to_owned(), selector, circuit)
        }
        _ => unreachable!(),
    };
    let law = format!("{mode} {{ {vary} }}");
    let correlate = format!("correlate {selector} cc={rho}");
    let stats = if reversed {
        format!("{correlate} {law}")
    } else {
        format!("{law} {correlate}")
    };
    format!("simulator lang=spectre\nparameters p=0 q=1\nstatistics {{ {stats} }}\n{circuit}")
}

#[test]
fn correlation_worker_and_declaration_replay() {
    for rho in [-0.8, 0.0, 0.8] {
        for mode in ["process", "mismatch"] {
            let decks = [false, true].map(|reversed| correlation_deck(mode, rho, reversed));
            for probe in ["v(a)", "v(b)"] {
                let serial = mc(&decks[0], probe, mode, "64", "1");
                assert_eq!(samples(&serial).len(), 64);
                for (deck, workers) in [(&decks[0], "20"), (&decks[1], "1"), (&decks[1], "20")] {
                    assert_eq!(serial, mc(deck, probe, mode, "64", workers));
                }
            }
        }
    }
}

#[test]
fn near_singular_correlation_preserves_positive_variance() {
    let deck = "simulator lang=spectre
parameters a=0 b=0 c=0
statistics { process {
 vary a dist=gauss std=1
 vary b dist=gauss std=1
 vary c dist=gauss std=1
 correlate param=[a b] cc=.5
 correlate param=[a c] cc=.5
 correlate param=[b c] cc=.999999999999999
 truncate tr=-1
} }
Source (out 0) vsource dc=b-c";
    let serial = mc(deck, "v(out)", "process", "4096", "1");
    assert_eq!(serial, mc(deck, "v(out)", "process", "4096", "4"));
    let values = samples(&serial);
    let variance = values.iter().map(|x| x * x).sum::<f64>() / values.len() as f64;
    // Var(b - c) = 2(1 - rho_bc), independent of the correlations with a.
    let expected = 2. * (1. - 0.999999999999999);
    assert!((variance / expected - 1.).abs() < 0.1, "{variance:e}");
}

#[test]
fn singular_correlation_keeps_the_zero_sum_constraint() {
    // Five unit-variance draws with every pair at -1/4 have zero sum.
    let deck = "simulator lang=spectre
parameters a=0 b=0 c=0 d=0 e=0
statistics {
  process { vary a dist=gauss std=1 vary b dist=gauss std=1
            vary c dist=gauss std=1 vary d dist=gauss std=1 vary e dist=gauss std=1 }
  correlate param=[a b c d e] cc=-.25
}
sum (out 0) vsource dc=a+b+c+d+e";
    let csv = mc(deck, "v(out)", "process", "32", "1");
    assert!(samples(&csv).iter().all(|v| v.abs() < 1e-14), "{csv}");
    let bad = deck.replace("-.25", "-.250001");
    let out = run("mc", &bad, &["--probe", "v(out)", "--runs", "2"]);
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("non-PSD"));
}

#[test]
fn correlated_cutoff_uses_declarations_selected_by_statistical_guard() {
    let deck = "simulator lang=spectre
parameters cut=.1
statistics {
  mismatch { vary gate dist=gauss std=.01 }
  mismatch { vary a dist=gauss std=1 vary b dist=gauss std=1
             truncate tr=cut correlate param=[a b] cc=.5 }
}
subckt cell (p) gate=1 a=0 b=0
if (gate > 0) { parameters cut=4 }
Va (p 0) vsource dc=a
ends cell
X1 (out) cell";
    let correlated_guard = deck
        .replace("std=.01 }\n  mismatch {", "std=.01")
        .replace("[a b]", "[gate a b]");
    for deck in [deck, &correlated_guard] {
        for mode in ["mismatch", "process"] {
            let scoped = deck.replace("mismatch", mode);
            let expected = mc(&scoped.replace("tr=cut", "tr=4"), "v(out)", mode, "16", "1");
            assert!(samples(&expected).iter().any(|v| v.abs() > 0.1));
            assert_eq!(mc(&scoped, "v(out)", mode, "16", "1"), expected);
        }
    }
}

#[test]
fn correlated_mismatch_uses_local_expression_cutoff_for_absent_member() {
    let deck = "simulator lang=spectre
parameters base=4
statistics {
  mismatch { vary a dist=gauss std=1 }
  mismatch { vary b dist=gauss std=1 truncate tr=(limit/2) correlate param=[a b] cc=-1 }
}
subckt first (p) a=0 base=1
parameters limit=base/2
Va (p 0) vsource dc=a
ends first
subckt second (p) b=0 limit=2
Vb (p 0) vsource dc=b
ends second
A1 (out) first
B1 (other) second";
    let literal = deck.replace("(limit/2)", ".25");
    let expected = mc(&literal, "v(out)", "mismatch", "32", "1");
    assert!(samples(&expected).iter().all(|v| v.abs() <= 0.25));
    assert_eq!(mc(deck, "v(out)", "mismatch", "32", "4"), expected);
    let argument = deck
        .replace("a=0 base=1", "a=0 base=2")
        .replace("A1 (out) first", "A1 (out) first base=1");
    assert_eq!(mc(&argument, "v(out)", "mismatch", "32", "4"), expected);
}

#[test]
fn correlated_mismatch_constant_cutoff_applies_to_the_whole_vector() {
    // Only one coordinate is used in each cell. The other coordinate's
    // constant cutoff must still constrain the joint draw.
    let deck = "simulator lang=spectre
statistics {
  mismatch { vary a dist=gauss std=1 }
  mismatch { vary b dist=gauss std=1 truncate tr=0.5 correlate param=[a b] cc=1 }
}
subckt first (p) a=0
Va (p 0) vsource dc=a
ends first
subckt second (p) b=0
Vb (p 0) vsource dc=b
ends second
A1 (out) first
B1 (other) second";
    let literal = mc(deck, "v(out)", "mismatch", "32", "1");
    assert!(samples(&literal).iter().all(|v| v.abs() <= 0.5));
    let grouped = deck.replace("tr=0.5", "tr=(0.5)");
    assert_eq!(literal, mc(&grouped, "v(out)", "mismatch", "32", "1"));
}

#[test]
fn correlate_accepts_comma_separated_parameters() {
    let deck = "simulator lang=spectre
parameters a=0 b=0
statistics { process { vary a dist=gauss std=1 vary b dist=gauss std=1 }
             correlate param=[a b] cc=min(.5,1) }
V1 (out 0) vsource dc=a+b";
    let draw = |deck: &str| mc(deck, "v(out)", "process", "8", "1");
    let expected = draw(deck);
    for list in ["[a, b]", "[a,b]"] {
        assert_eq!(draw(&deck.replace("[a b]", list)), expected);
    }
    for list in ["[a,,b]", "[a,b,A]"] {
        let invalid = deck.replace("[a b]", list);
        let result = run("mc", &invalid, &["--probe", "v(out)", "--runs", "1"]);
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("correlate param"));
    }
}

#[test]
fn matched_devices_reject_together_at_their_local_limits() {
    // The second member can invalidate a candidate already used by the first.
    // At cc=-1 the accepted pair must have exactly opposite deviations.
    let body = "simulator lang=spectre
parameters rho=-1
statistics { correlate dev=[A B] param=[x] cc=rho }
statistics { mismatch { vary x dist=gauss std=1 vary y dist=gauss std=1 truncate tr=t } }
subckt leg (p q) x=0 y=0 t=1
sx (p 0) vsource dc=x
sy (q 0) vsource dc=y
ends";
    let a = "A (ax ay) leg t=2";
    let b = "B (bx by) leg t=.2";
    let forward = format!("{body}\n{a}\n{b}");
    let reverse = format!("{body}\n{b}\n{a}");
    let get = |deck, probe, workers| mc(deck, probe, "mismatch", "128", workers);
    let ax = get(&forward, "v(ax)", "1");
    assert_eq!(ax, get(&reverse, "v(ax)", "256"));
    let bx = get(&forward, "v(bx)", "20");
    assert_eq!(bx, get(&reverse, "v(bx)", "1"));
    for (a, b) in samples(&ax).into_iter().zip(samples(&bx)) {
        assert_eq!(a, -b);
        assert!(a.abs() <= 0.2);
    }
    let independent = forward.replace("correlate dev=[A B] param=[x] cc=rho", "");
    for probe in ["v(ay)", "v(by)"] {
        assert_eq!(get(&forward, probe, "1"), get(&independent, probe, "20"));
    }
    let out = run(
        "mc",
        &forward,
        &["--probe", "v(ax)", "--runs", "1", "--threads", "257"],
    );
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("--threads"));
    let missing = forward.replace("[A B]", "[A missing]");
    let out = run("mc", &missing, &["--probe", "v(ax)", "--runs", "1"]);
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("correlate dev=missing"));
}

#[test]
fn scalar_statistics_preserve_historical_draws() {
    let deck = "simulator lang=spectre
parameters p=2 q=3 r=4
statistics { process { vary p dist=gauss std=1 vary q dist=lnorm std=.3 vary r dist=unif N=1 } mismatch { vary p dist=lnorm std=.2 } truncate tr=1 }
subckt cell (pin)
source (pin 0) vsource dc=p+q+r
ends
unit (out) cell";
    assert_eq!(
        mc(deck, "v(out)", "all", "4", "1"),
        "run,v(out)\n0,7.367624898266135\n1,8.256530323305444\n2,7.981775158506658\n3,7.56613953945384\n"
    );
}

#[test]
fn correlated_process_coefficients_follow_the_sweep() {
    let deck = "simulator lang=spectre
parameters rho=.5 x=0 y=0
statistics { process { vary x dist=gauss std=1 vary y dist=gauss std=1 } correlate param=[x y] cc=rho }
drive (out 0) vsource dc=x+y
simulator lang=spice
.step param rho list -1 1";
    let csv = mc(deck, "v(out)", "process", "8", "1");
    for line in csv.lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields[2] == "0", fields[0] == "-1");
    }
}

#[test]
fn overlapping_correlations_accept_singular_psd_and_reject_inconsistent_null_rows() {
    let deck = "simulator lang=spectre
parameters a=0 b=0 c=0
statistics { process { vary a dist=gauss std=1 vary b dist=gauss std=1 vary c dist=gauss std=1 }
correlate param=[a b] cc=1
correlate param=[b c] cc=.5
correlate param=[a c] cc=.5 }
source (out 0) vsource dc=a-b";
    assert!(samples(&mc(deck, "v(out)", "process", "32", "1"))
        .iter()
        .all(|&x| x == 0.));
    let bad = deck.replace("param=[a c] cc=.5", "param=[a c] cc=.6");
    let out = run("mc", &bad, &["--probe", "v(out)", "--runs", "1"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("non-PSD"));
}

#[test]
fn parameter_vectors_are_shared_for_process_and_local_for_mismatch() {
    let deck = "simulator lang=spectre
parameters p=0 q=0
statistics { process { vary p dist=gauss std=1 vary q dist=gauss std=1 }
             correlate param=[p q] cc=1
             mismatch { vary p dist=gauss std=1 vary q dist=gauss std=1 correlate param=[p q] cc=1 } }
simulator lang=spice
.subckt cell a b
vp a 0 p
vq b 0 q
.ends
x1 ap aq cell
x2 bp bq cell";
    for mode in ["process", "mismatch", "all"] {
        let get = |node| samples(&mc(deck, node, mode, "32", "1"));
        let a = get("v(ap)");
        let b = get("v(bp)");
        assert_eq!(a, get("v(aq)"));
        assert_eq!(b, get("v(bq)"));
        assert_eq!(a == b, mode == "process");
    }
}

#[test]
fn laplace_spectre_gain_semantics_and_hierarchical_branch() {
    let base = "simulator lang=spectre
stim (in 0) vsource dc=1 mag=1
subckt filter (out in)
parameters t=1m k=1
amp (out 0 in 0) MASTER numer=[2 3m] denom=[4 t] GAIN
ends filter
stage (out in) filter t=4m k=3
load (out 0) resistor r=2
sweep ac values=[0 1234]";
    for (option, factor) in [("gain=k", 6.), ("gainfactor=k", 3.), ("", 2.)] {
        for (master, probe, sign) in [
            ("svcvs", "v(out)", 1.),
            ("svcvs", "i(stage.amp)", -0.5),
            ("svccs", "v(out)", -2.),
        ] {
            let deck = base.replace("MASTER", master).replace("GAIN", option);
            let result = success(run("ac", &deck, &["--probe", probe]));
            for row in result.lines().skip(1) {
                use zams_solve::Complex64 as Z;
                let v: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
                let w = std::f64::consts::TAU * v[0];
                let want = Z::new(2., 3e-3 * w) / Z::new(4., 4e-3 * w) * (factor * sign);
                assert!(
                    (Z::new(v[1], v[2]) - want).abs() < 1e-9,
                    "{master} {option} {row}"
                );
            }
        }
    }
    let invalid = base
        .replace("MASTER", "svcvs")
        .replace("GAIN", "gain=1 gainfactor=1");
    let out = run("ac", &invalid, &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && out.stdout.is_empty()
            && err.contains(":5:")
            && err.contains("mutually exclusive"),
        "{err}"
    );
}

#[test]
fn laplace_origin_zero_and_mixed_language_coefficients() {
    let deck = "simulator lang=spectre
drive (in 0) vsource dc=2 mag=1
subckt cell (p in)
parameters t=4u
hf (p 0 in 0) svcvs numer=[0 t] denom=[4 t] gain=-3
ends cell
stage (out in) cell
sweep ac values=[0 1M]";
    let mixed = deck.replace(
        "hf (p 0 in 0) svcvs numer=[0 t] denom=[4 t] gain=-3",
        "simulator lang=spice\nEh p 0 in 0 LAPLACE (0,{-3*t}) / (4,{t})\nsimulator lang=spectre",
    );
    let args = ["--probe", "v(out)"];
    let csv = success(run("ac", deck, &args));
    assert_eq!(csv, success(run("ac", &mixed, &args)));
    let v: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let s = zams_solve::Complex64::new(0., std::f64::consts::TAU * 4.);
    let h = s * (-3.) / (zams_solve::Complex64::new(4., 0.) + s);
    assert!((zams_solve::Complex64::new(v[1], v[2]) - h).abs() < 1e-9);
}

#[test]
fn laplace_comma_delimited_terminals_and_expressions() {
    let deck = "simulator lang=spectre
parameters t=1u
Vin (in 0) vsource mag=1
amp (out,0,in,0) MASTER numer=[1, t / 2] denom=[4, 2 * t]
load (out 0) resistor r=2
sweep ac values=[0 1M]";
    for master in ["svcvs", "svccs"] {
        let deck = deck.replace("MASTER", master);
        let reference = deck
            .replace("(out,0,in,0)", "(out 0 in 0)")
            .replace("[1, t / 2]", "[1 0.5u]")
            .replace("[4, 2 * t]", "[4 2u]");
        let args = ["--probe", "v(out)"];
        assert_eq!(
            success(run("ac", &deck, &args)),
            success(run("ac", &reference, &args))
        );
    }
}

#[test]
fn mixed_language_laplace_rejects_td_at_source_card() {
    for law in ["TD=5p LAPLACE in 0 1 / 1,1u", "in 0 LAPLACE 1 / 1,1u TD=5p"] {
        let deck = format!("simulator lang=spectre\nVin (in 0) vsource mag=1\nsimulator lang=spice\nEf out 0 {law}\nsimulator lang=spectre\nsweep ac freq=1M");
        let out = run("ac", &deck, &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && err.contains(":4:")
                && err.contains("TD on LAPLACE is unsupported"),
            "{err}"
        );
    }
}

#[test]
fn correlated_rows_match_every_sample_of_six_manually_expanded_analyses() {
    let circuit = "drive (in 0) vsource dc=bias mag=bias
sense (in p) iprobe
load (p out) resistor r=rload
bottom (out 0) resistor r=2k
cap (out 0) capacitor c=1n";
    let probe = &["--probe", "v(out)"][..];
    let rows = [(2, 3000), (1, 1000), (2, 3000)];
    for (cmd, card, args) in [
        ("dc", "d dc dev=drive start=0 stop=bias lin=2", probe),
        ("sim", "t tran step=1n stop=bias*2n", probe),
        ("ac", "a ac values=[1k rload]", probe),
        ("noise", "n (out 0) noise freq=rload iprobe=drive", &[]),
        ("stb", "s stb probe=sense freq=rload", &[]),
        ("sp", "s sp ports=[p1 p2] freq=rload donoise=no", &[]),
    ] {
        let circuit = if cmd == "sp" {
            "p1 (p 0) port num=1 r=50\np2 (out 0) port num=2 r=bias*50\nload (p out) resistor r=rload"
        } else {
            circuit
        };
        let base = format!("simulator lang=spectre\nparameters bias=42 rload=5k\n{circuit}");
        let deck = format!("{base}\nsw sweep paramset=corners {{\n{card}\n}}\ncorners paramset {{\nbias rload\n2 3k\n1 1k\n2 3k\n}}");
        let mut expected = Vec::new();
        for (i, (bias, r)) in rows.iter().enumerate() {
            let manual = format!(
                "simulator lang=spectre\nparameters bias={bias} rload={r}\n{circuit}\n{card}"
            );
            let output = success(run(cmd, &manual, args));
            let mut lines = output.lines();
            let header = lines.next().unwrap();
            if i == 0 {
                expected.push(format!("corners,bias,rload,{header}"));
            }
            for line in lines {
                let coords = if cmd == "sim" {
                    format!("{:.17e},{:.17e},{:.17e}", i as f64, *bias as f64, *r as f64)
                } else {
                    format!("{i},{bias},{r}")
                };
                expected.push(format!("{coords},{line}"));
            }
        }
        let native_card = match cmd {
            "dc" => ".dc Vdrive 0 {bias} {bias/2}",
            "sim" => ".tran 1n {bias*2n}",
            "ac" => ".ac lin 2 1k {rload}",
            "noise" => ".noise V(out) Vdrive lin 1 {rload} {rload}",
            "stb" => ".stb Vsense lin 1 {rload} {rload}",
            "sp" => ".sp lin 1 {rload} {rload} 0",
            _ => unreachable!(),
        };
        let native_circuit = if cmd == "sp" {
            "P1 p 0 port=1 z0=50\nP2 out 0 port=2 z0={bias*50}\nRload p out {rload}"
        } else {
            "Vdrive in 0 DC {bias} AC {bias}\nVsense in p 0\nRload p out {rload}\nRbottom out 0 2k\nCout out 0 1n"
        };
        let hspice = format!("row test\n{native_circuit}\n{native_card} SWEEP DATA=corners\n.DATA corners\n+ bias rload\n2 3k\n1 1k\n2 3k\n.ENDDATA");
        for source in [deck, hspice] {
            let mut serial = None;
            for threads in ["1", "20"] {
                let mut args = args.to_vec();
                args.extend(["--threads", threads]);
                let output = run(cmd, &source, &args);
                if let Some(log) = serial.as_ref() {
                    assert_eq!(log, &output.stderr);
                } else {
                    serial = Some(output.stderr.clone());
                }
                assert_eq!(
                    success(output).trim_end(),
                    expected.join("\n"),
                    "{cmd} {threads}"
                );
            }
        }
    }
}

#[test]
fn hspice_data_preserves_named_rows_duplicates_and_inner_steps() {
    let deck = "data test
.param bias=42 load=1
V1 a 0 {bias}
R1 a out {load}
R2 out 0 {bottom}
.step bottom list 1k 2k
.DC DATA = pairs
.DATA PAIRS Bias Load
+ 2 1k
1 2k
+ 2 1k
.ENDDATA";
    let args = ["--probe", "v(out)"];
    let base = "reference\nV1 a 0 {bias}\nR1 a out {load}\nR2 out 0 {bottom}";
    let mut expected = vec![String::from("pairs,bias,load,bottom,v(out)")];
    for (i, (bias, load)) in [(2, 1000), (1, 2000), (2, 1000)].into_iter().enumerate() {
        for bottom in [1000, 2000] {
            let manual = format!("{base}\n.param bias={bias} load={load} bottom={bottom}\n.op");
            let out = success(run("dc", &manual, &args));
            expected.push(format!(
                "{i},{bias},{load},{bottom},{}",
                out.lines().nth(1).unwrap()
            ));
        }
    }
    for t in ["1", "20"] {
        let out = success(run("dc", deck, &["--probe", "v(out)", "--threads", t]));
        assert_eq!(out.trim_end(), expected.join("\n"));
    }
}

#[test]
fn scalar_spectre_log_sweeps_anchor_density_at_start() {
    let deck = |range: &str| {
        format!(
            "simulator lang=spectre
parameters bias=1
drive (out 0) vsource dc=bias
load (out 0) resistor r=1k
sw sweep param=bias {range} {{
 op1 dc
}}"
        )
    };
    for (range, expected) in [
        ("start=5 stop=1 oct=1", &[5., 2.5, 1.25][..]),
        ("start=5 stop=0.1 dec=1", &[5., 0.5]),
        ("start=5 stop=0.05 dec=1", &[5., 0.5, 0.05]),
        ("start=5 stop=4 oct=1", &[5.]),
        (
            "start=4 stop=1 oct=2",
            &[4., 8_f64.sqrt(), 2., 2_f64.sqrt(), 1.],
        ),
        ("start=10 stop=0.5 dec=2", &[10., 10_f64.sqrt(), 1.]),
        ("start=5 stop=5 dec=2", &[5.]),
        ("start=1 stop=5 oct=1", &[1., 2., 4.]),
        ("start=1 stop=100 dec=1", &[1., 10., 100.]),
        ("start=5 stop=1 log=2", &[5., 5_f64.sqrt(), 1.]),
    ] {
        let csv = success(run("dc", &deck(range), &["--probe", "v(out)"]));
        let mut rows = csv.lines();
        assert_eq!(rows.next(), Some("bias,v(out)"));
        assert_eq!(rows.clone().count(), expected.len(), "{range}: {csv}");
        for (row, &want) in rows.zip(expected) {
            let (bias, out) = row.split_once(',').unwrap();
            for value in [bias, out] {
                let value: f64 = value.parse().unwrap();
                assert!((value / want - 1.).abs() < 1e-14, "{range}: {row}");
            }
        }
    }
    for (range, error) in [
        ("start=0 stop=5 oct=1", "positive endpoints"),
        ("start=5 stop=-1 dec=1", "positive endpoints"),
        ("start=5 stop=1 oct=0", "positive integer"),
        ("start=5 stop=1 dec=1.5", "positive integer"),
    ] {
        assert_dc_error(&deck(range), 5, error);
    }
}

#[test]
fn issue_1513_spectre_dc_steps_a_variable_or_temperature_inside_a_sweep() {
    let deck = "simulator lang=spectre
parameters r=1k v=0
v1 (in 0) vsource dc=v
r1 (in o) resistor r=r
r2 (o 0) resistor r=1k
sw sweep param=r values=[1k 3k] {
  d dc param=v start=0 stop=1 step=0.5
}";
    let probe = ["--probe", "v(o)"];
    assert_eq!(
        deterministic("dc", deck, &probe),
        "r,v,v(o)\n1000,0,0\n1000,0.5,0.25\n1000,1,0.5\n3000,0,0\n3000,0.5,0.125\n3000,1,0.25\n"
    );

    // Make the temperature visible in the divider as well as the row labels.
    let temp = deck.replace("dc=v", "dc=temper").replace(
        "param=v start=0 stop=1 step=0.5",
        "param=temp start=0 stop=100 step=50",
    );
    assert_eq!(
        deterministic("dc", &temp, &probe),
        "r,temp,v(o)\n1000,0,0\n1000,50,25\n1000,100,50\n3000,0,0\n3000,50,12.5\n3000,100,25\n"
    );
}

#[test]
fn nested_spectre_pvt_sweeps_follow_declared_cartesian_order() {
    let circuit = "simulator lang=spectre
parameters vdd=1 gain=1 ambient=temper
drive (out 0) vsource dc=ambient+vdd*gain
tc sweep param=temp values=[85 -40] {
  rail sweep param=vdd values=[2 1] {";
    let probe = ["--probe", "v(out)"];
    let two = format!("{circuit}\n    bias dc\n  }}\n}}");
    let csv = "temp,vdd,v(out)\n85,2,87\n85,1,86\n-40,2,-38\n-40,1,-39\n";
    assert_eq!(deterministic("dc", &two, &probe), csv);

    let three = two.replace(
        "bias dc",
        "trim sweep param=gain start=3 stop=1 step=-1 restart=no {\n      bias dc\n    }",
    );
    let mut expected = String::from("temp,vdd,gain,v(out)\n");
    for temp in [85, -40] {
        for vdd in [2, 1] {
            for gain in [3, 2, 1] {
                expected.push_str(&format!("{temp},{vdd},{gain},{}\n", temp + vdd * gain));
            }
        }
    }
    for threads in ["1", "4", "8"] {
        let out = run(
            "dc",
            &three,
            &[
                "--probe",
                "v(out)",
                "--threads",
                threads,
                "--parallel-dc",
                "on",
            ],
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("deck_workers=1 "),
            "{out:?}"
        );
        assert_eq!(success(out), expected);
    }
    let inline = two.replace("bias dc", "bias dc param=gain values=[3 2 1]");
    assert_eq!(deterministic("dc", &inline, &probe), expected);
}

#[test]
fn nested_spectre_corner_table_rebinds_devices_and_preserves_row_indices() {
    let deck = "simulator lang=spectre
parameters gain=1 offset=0
corners paramset {
  gain offset
  2 1
  3 4
}
drive (in 0) vsource dc=0
marker (out 0) vsource dc=gain+offset
tc sweep param=temp values=[27 85] {
  process sweep paramset=corners {
    supply sweep dev=drive param=dc values=[1 0] {
      bias dc
    }
  }
}";
    let mut expected = String::from("temp,corners,gain,offset,drive_dc,v(in),v(out)\n");
    for temp in [27, 85] {
        for (index, gain, offset) in [(0, 2, 1), (1, 3, 4)] {
            for v in [1, 0] {
                expected.push_str(&format!(
                    "{temp},{index},{gain},{offset},{v},{v},{}\n",
                    gain + offset
                ));
            }
        }
    }
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(in),v(out)"]),
        expected
    );
}

const SWITCH: &str = "simulator lang=spectre
parameters level=0
gate (ctrl 0) vsource dc=level
simulator lang=spice
Vrail rail 0 1
Sload rail out ctrl 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
Rload out 0 1k
simulator lang=spectre
save out";

fn switch_states(csv: &str) -> Vec<bool> {
    csv.lines()
        .skip(1)
        .map(|row| row.rsplit(',').next().unwrap().parse::<f64>().unwrap() > 0.5)
        .collect()
}

fn compare_switch_sweeps(analysis: &str, sweep: &str, expected: &[bool]) {
    let deck = format!("{SWITCH}\n{sweep}");
    let csv = deterministic(analysis, &deck, &[]);
    assert_eq!(switch_states(&csv), expected, "{csv}");
    let mc = deterministic(
        "mc",
        &deck,
        &[
            "--probe",
            "v(out)",
            "--analysis",
            analysis,
            "--runs",
            "2",
            "--firstrun",
            "51",
        ],
    );
    let mut trials = mc.lines();
    let (columns, status) = if analysis == "dc" {
        ("run,status,v(out)", ",ok")
    } else {
        ("run,v(out)", "")
    };
    let columns = csv.lines().next().unwrap().replace("v(out)", columns);
    assert_eq!(trials.next(), Some(columns.as_str()));
    for row in csv.lines().skip(1) {
        let (prefix, value) = row.split_at(row.rfind(',').map_or(0, |i| i + 1));
        for i in [50, 51] {
            assert_eq!(
                trials.next().unwrap(),
                format!("{prefix}{i}{status},{value}")
            );
        }
    }
    assert!(trials.next().is_none());
}

#[test]
fn nested_spectre_parameters_and_tables_start_cold_in_dc_and_op() {
    let sweep = "tc sweep param=temp values=[27 85] {
  sw sweep param=level values=[1 0.5] {
    operating dc
  }
}";
    let table = sweep.replace("param=level values=[1 0.5]", "paramset=points")
        + "\npoints paramset {\n  level\n  1\n  0.5\n}";
    for analysis in ["dc", "op"] {
        for deck in [sweep, &table] {
            compare_switch_sweeps(analysis, deck, &[true, false, true, false]);
        }
    }
}

#[test]
fn nested_spectre_curves_continue_only_in_dc_and_replay_per_trial() {
    for sweep in [
        "tc sweep param=temp values=[27 85] {
  operating dc param=level values=[0.5 1 0.5]
}",
        "tc sweep param=temp values=[27 85] {
  sw sweep dev=gate values=[0.5 1 0.5] {
    operating dc
  }
}",
    ] {
        compare_switch_sweeps("dc", sweep, &[false, true, true, false, true, true]);
        compare_switch_sweeps("op", sweep, &[false, true, false, false, true, false]);
    }
}

#[test]
fn spectre_inline_parameter_replay_follows_each_spice_corner() {
    let scan = "operating dc param=level values=[1 0.5]";
    compare_switch_sweeps("dc", scan, &[true, true]);
    // A standalone inline scan leaves OP at the nominal parameter value.
    compare_switch_sweeps("op", scan, &[false]);
    let sweep = format!(
        "parameters load=0
simulator lang=spice
.step param load list 1 2
simulator lang=spectre
tc sweep param=temp values=[27 85] {{
  {scan}
}}"
    );
    compare_switch_sweeps("dc", &sweep, &[true; 8]);
}

#[test]
fn nested_spectre_inline_parameter_replay_keeps_the_trial_source_draw() {
    let circuit = SWITCH
        .replace("gate (ctrl 0)", "gate (ctrl offset)")
        .replace("Vrail", "Voffset offset 0 0\nVrail");
    let deck = format!(
        "{circuit}
tc sweep param=temp values=[27 85] {{
  operating dc param=level values=[0.6 0.4]
}}"
    );
    let mc = deterministic(
        "mc",
        &deck,
        &[
            "--analysis",
            "dc",
            "--probe",
            "v(out)",
            "--runs",
            "2",
            "--firstrun",
            "51",
            "--source",
            "Voffset",
            "--mean",
            "0.2",
            "--sigma",
            "0.1",
        ],
    );
    // The first bias straddles the 0.7 V turn-on threshold across trials.
    // The second is inside the hysteresis band for both draws.
    for (trial, on) in [(50, false), (51, true)] {
        let rows: Vec<_> = mc.lines().skip(1).skip(trial - 50).step_by(2).collect();
        let offset = rows[0].split(',').nth(3).unwrap();
        let direct = deck.replace("Voffset offset 0 0", &format!("Voffset offset 0 {offset}"));
        let dc = deterministic("dc", &direct, &[]);
        assert_eq!(switch_states(&dc), [on; 4]);
        let expected = dc
            .lines()
            .skip(1)
            .map(|row| {
                let (corner, value) = row.rsplit_once(',').unwrap();
                format!("{corner},{trial},{offset},ok,{value}")
            })
            .collect::<Vec<_>>();
        assert_eq!(rows, expected);
    }
}

#[test]
fn nested_spectre_explicit_restart_continues_op_and_rejects_cold_mc() {
    let deck = format!(
        "{SWITCH}
tc sweep param=temp values=[27 85] {{
  sw sweep param=level values=[0.5 1 0.5] restart=no {{
    operating dc
  }}
}}"
    );
    let dc = deterministic("dc", &deck, &[]);
    assert_eq!(switch_states(&dc), [false, true, true, false, true, true]);
    assert_eq!(dc, deterministic("op", &deck, &[]));
    for analysis in ["dc", "op"] {
        let out = run(
            "mc",
            &deck,
            &["--analysis", analysis, "--probe", "v(out)", "--runs", "1"],
        );
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("restart=no"));
    }
}

#[test]
fn nested_spectre_transfer_curves_have_private_bias_history() {
    for (range, samples) in [
        ("start=0.5 stop=1 step=0.5", [("0.5", false), ("1", true)]),
        ("start=1 stop=0.5 step=-0.5", [("1", true), ("0.5", true)]),
    ] {
        let deck = format!(
            "{SWITCH}
tc sweep param=temp values=[27 85] {{
  sw sweep param=level values=[0 1] {{
    transfer dc dev=gate {range}
  }}
}}"
        );
        let dc = deterministic("dc", &deck, &["--probe", "v(out)"]);
        let mc = deterministic(
            "mc",
            &deck,
            &["--analysis", "dc", "--probe", "v(out)", "--runs", "1"],
        );
        let mut rows = dc.lines();
        let mut trials = mc.lines();
        assert_eq!(rows.next(), Some("temp,level,source_value,v(out)"));
        assert_eq!(trials.next(), Some("temp,level,run,status,v(out)"));
        for corner in ["27,0", "27,1", "85,0", "85,1"] {
            for (index, (bias, on)) in samples.into_iter().enumerate() {
                let (point, value) = rows.next().unwrap().rsplit_once(',').unwrap();
                assert_eq!(point, format!("{corner},{bias}"));
                assert_eq!(value.parse::<f64>().unwrap() > 0.5, on, "{dc}");
                if index == 1 {
                    assert_eq!(trials.next().unwrap(), format!("{corner},0,ok,{value}"));
                }
            }
        }
        assert!(rows.next().is_none() && trials.next().is_none());
    }
}

#[test]
fn nested_spectre_restart_no_carries_switch_history_in_list_order() {
    compare_switch_sweeps(
        "dc",
        "tc sweep param=temp values=[27 85] {
  sw sweep dev=gate values=[1 0.5 0 0.5] restart=no {
    operating dc
  }
}",
        &[true, true, false, false, true, true, false, false],
    );
}

#[test]
fn nested_spectre_restart_no_starts_each_outer_row_cold() {
    // At 0.5 V a fresh switch is off, but one carried from 1 V stays on.
    compare_switch_sweeps(
        "dc",
        "tc sweep param=temp values=[27 85] {
  sw sweep dev=gate values=[0.5 1] restart=no {
    operating dc
  }
}",
        &[false, true, false, true],
    );
}

#[test]
fn spectre_restart_no_replays_a_single_descending_source_range() {
    compare_switch_sweeps(
        "dc",
        "sw sweep dev=gate start=1 stop=0 step=-0.5 restart=no {
  operating dc
}",
        &[true, true, false],
    );
}

#[test]
fn spectre_restart_no_rejects_mc_without_source_replay() {
    let deck = "simulator lang=spectre
parameters level=0
gate (out 0) vsource dc=level
sw sweep param=level values=[1 0.5] restart=no {
  operating dc
}";
    for (text, analysis) in [
        (deck.to_owned(), "dc"),
        (deck.replace("param=level", "dev=gate"), "op"),
    ] {
        let out = run(
            "mc",
            &text,
            &["--analysis", analysis, "--probe", "v(out)", "--runs", "1"],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(out.stdout.is_empty());
        assert!(
            err.contains(".sp:4:") && err.contains("restart=no"),
            "{err}"
        );
    }
}

#[test]
fn nested_spectre_restart_no_rejects_interleaved_spice_corners() {
    let deck = "simulator lang=spectre
parameters p=1
gate (out 0) vsource dc=0
simulator lang=spice
.step param p list 1 2
simulator lang=spectre
tc sweep param=temp values=[27 85] {
  sw sweep dev=gate values=[1 0.5] restart=no {
    operating dc
  }
}";
    let message = "restart=no cannot continue across interleaved SPICE sweep points";
    assert_dc_error(deck, 8, message);
    let out = run(
        "mc",
        deck,
        &["--analysis", "dc", "--probe", "v(out)", "--runs", "1"],
    );
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains(message));

    // At depth one DC owns a whole source curve at each SPICE corner,
    // while OP would silently lose the continuation between source rows.
    let single = deck.replace("tc sweep param=temp values=[27 85] {\n", "");
    let single = single.strip_suffix("\n}").unwrap();
    let out = run("op", single, &[]);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains(message));
    assert_eq!(
        deterministic("dc", single, &["--probe", "v(out)"]),
        "p,gate_dc,v(out)\n1,1,1\n1,0.5,0.5\n2,1,1\n2,0.5,0.5\n"
    );
}

#[test]
fn nested_spectre_grids_reject_outer_row_dependencies() {
    let base = "simulator lang=spectre
parameters vdd=1 gain=2 mid=vdd/2 derived=mid+1 ambient=temper
vin (out 0) vsource dc=0";
    let rail = "param=vdd values=[1 2]";
    for (outer, inner, key) in [
        (rail, "dev=vin start=0 stop=vdd step=1", "vdd"),
        (rail, "param=gain start=derived stop=3 step=1", "vdd"),
        (rail, "dev=vin start=0 stop=2 step=mid", "vdd"),
        (rail, "param=gain values=[1 derived]", "vdd"),
        (rail, "dev=vin start=0 stop=2 lin=vdd", "vdd"),
        (
            "param=temp values=[27 85]",
            "dev=vin values=[temper]",
            "temper",
        ),
        (
            "param=temp values=[27 85]",
            "param=gain start=0 stop=ambient",
            "temper",
        ),
        ("paramset=corners", "dev=vin start=0 stop=derived", "vdd"),
        ("paramset=corners", "dev=vin values=[gain]", "gain"),
    ] {
        let deck = format!("{base}\na sweep {outer} {{\nb sweep {inner} {{\nbias dc\n}}\n}}\ncorners paramset {{\ngain vdd\n2 1\n3 2\n}}");
        assert_dc_error(
            &deck,
            5,
            &format!("inner sweep grid depends on row parameter {key}"),
        );
    }
    let message = "inner sweep grid depends on row parameter vdd";
    for scan in ["start=0 stop=vdd step=1", "values=[1 derived]"] {
        let deck = format!("{base}\na sweep {rail} {{\nbias dc param=gain {scan}\n}}");
        assert_dc_error(&deck, 5, message);
    }
    let table = format!("{base}\na sweep {rail} {{\nb sweep paramset=points {{\nbias dc\n}}\n}}\npoints paramset {{\ngain\nderived\n}}");
    assert_dc_error(&table, 11, message);
}

#[test]
fn nested_spectre_sweeps_reject_cycles_bad_blocks_and_large_products() {
    let base = "simulator lang=spectre\nparameters x=1 y=2\ndrive (out 0) vsource dc=x+y";
    let outer = format!("{base}\na sweep param=x values=[1 2] {{");
    for (body, line, why) in [
        (
            "a sweep param=y values=[1] {\nop1 dc\n}\n}",
            5,
            "cyclic nested sweep",
        ),
        (
            "b sweep param=X values=[1] {\nop1 dc\n}\n}",
            5,
            "cyclic nested sweep",
        ),
        (
            "b sweep param=y values=[1] {\n}\n}",
            5,
            "empty Spectre sweep",
        ),
        (
            "b sweep param=y values=[1] {\nop1 dc",
            5,
            "missing closing brace",
        ),
        (
            "b sweep param=y values=[1] {\nop1 dc\n}",
            4,
            "missing closing brace",
        ),
        (
            "b sweep param=y values=[1] {\ninvalid\n}\n}",
            6,
            "expected dc",
        ),
        (
            "b sweep param=y values=[1] restart=yes {\nop1 dc\n}\n}",
            5,
            "restart=no",
        ),
    ] {
        assert_dc_error(&format!("{outer}\n{body}"), line, why);
    }
    let large = format!("{base}\na sweep param=x start=0 stop=1000 step=1 {{\nb sweep param=y start=1 stop=1000 step=1 {{\nop1 dc\n}}\n}}");
    assert_dc_error(&large, 5, "point limit");
    let mut deep = base.to_owned();
    for i in 0..17 {
        deep.push_str(&format!("\ns{i} sweep param=p{i} values=[0] {{"));
    }
    deep.push_str("\nop1 dc");
    deep.push_str(&"\n}".repeat(17));
    assert_dc_error(&deep, 20, "depth limit");
}

#[test]
fn scalar_spectre_sweeps_are_local_to_the_selected_analysis() {
    let deck = "simulator lang=spectre
parameters bias=5 n=2
drive (out 0) vsource dc=bias mag=1
sw sweep param=bias start=n stop=0 lin=n {
 op1 dc
}
other sweep dev=drive param=mag values=[3 1] {
 a ac freq=1k
}";
    let dc = success(run("dc", deck, &["--probe", "v(out)"]));
    assert_eq!(dc, "bias,v(out)\n2,2\n1,1\n0,0\n");
    let ac = success(run("ac", deck, &["--probe", "v(out)"]));
    for (line, mag) in ac.lines().skip(1).zip([3, 1]) {
        let manual =
            format!("simulator lang=spectre\ndrive (out 0) vsource dc=5 mag={mag}\na ac freq=1k");
        let reference = success(run("ac", &manual, &["--probe", "v(out)"]));
        assert_eq!(line, format!("{mag},{}", reference.lines().nth(1).unwrap()));
    }
    assert_eq!(ac.lines().count(), 3);
}

fn assert_dc_error(deck: &str, line: usize, message: &str) {
    let out = run("dc", deck, &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && out.stdout.is_empty()
            && err.contains(&format!(".sp:{line}:"))
            && err.contains(message),
        "{err}"
    );
}

#[test]
fn spectre_ground_is_checked_before_pin_lowering() {
    for card in [
        "load (out,gnd) resistor r=1k",
        "load out Gnd resistor r=1k",
        "load out out 0 GND nf w=1u l=1u\nmodel nf nmos",
        "load (out gnd) port r=50",
        "load out gnd divider\nsubckt divider (p n)\nr (p n) resistor r=1k\nends",
    ] {
        let deck = format!("simulator lang=spectre\ndrive (out 0) vsource dc=1\n{card}");
        assert_dc_error(&deck, 3, "ground");
    }
    for (declaration, name) in [
        ("global vss vdd", "vss"),
        ("global gnd", "gnd"),
        ("global GND vdd", "GND"),
        ("global 0 gnd", "gnd"),
    ] {
        let deck = format!("simulator lang=spectre\n{declaration}\ndrive (out 0) vsource dc=1");
        assert_dc_error(&deck, 2, name);
    }
}

#[test]
fn spectre_ground_checks_preserve_selected_instance_locations() {
    for pins in ["(out Gnd)", "out Gnd"] {
        let deck = format!(
            "simulator lang=spectre
drive (out 0) vsource dc=max(1,0)
dut {pins} load
subckt load (p n)
r (p n) resistor r=1k
ends"
        );
        assert_dc_error(&deck, 3, "Gnd");
    }
    for pins in ["(p Gnd)", "p Gnd"] {
        for value in ["1", "max(1,0)"] {
            let deck = format!(
                "simulator lang=spectre
subckt load {pins}
r (p Gnd) resistor r=1k
ends
drive (in 0) vsource dc={value}
dut (in out) load
sink (out 0) resistor r=1k"
            );
            let csv = success(run("dc", &deck, &["--probe", "v(out)"]));
            assert_eq!(csv.lines().nth(1).unwrap().parse::<f64>().unwrap(), 0.5);
        }
    }
    let deck = "simulator lang=spectre
subckt load (p) flag=0
if (flag) { r (p gnd) resistor r=1k }
else { r (p 0) resistor r=1k }
ends
drive (out 0) vsource dc=1
dut (out) load";
    success(run("dc", deck, &["--probe", "v(out)"]));
    assert_dc_error(&format!("{deck} flag=1"), 3, "gnd");
}

#[test]
fn row_errors_report_the_offending_physical_line() {
    for (deck, line, needle) in [
        (
            "simulator lang=spectre\nchange altergroup {\n}",
            2,
            "empty Spectre altergroup",
        ),
        (
            "simulator lang=spectre\nparameters a=0 b=0\nx paramset {\na b\n1 2\n3\n}",
            6,
            "expected 2 table values",
        ),
        (
            "bad table\n.data batch a b\n+ 1 2\n+ nan 2\n.enddata\n.dc data=batch",
            4,
            "invalid a value",
        ),
        ("bad table\n.dc data=missing", 2, "unknown .data table"),
    ] {
        assert_dc_error(deck, line, needle);
    }
}

#[test]
fn inactive_data_references_leave_the_nominal_operating_point() {
    let base = "lexical data\n.param bias=7\nV1 out 0 {bias}\nR1 out 0 1k\n.op";
    for inactive in [
        ".if (0)\n.dc data=corners\n.endif",
        ".subckt unused p\n.dc data=corners\n.ends",
        ".if (1)\n.if (0)\n.dc data=corners\n.endif\n.endif",
    ] {
        let deck = format!("{base}\n{inactive}\n.data corners bias\n2\n3\n.enddata");
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out)"])),
            "v(out)\n7\n"
        );
    }
}

#[test]
fn row_axes_cannot_escape_their_lexical_scope() {
    for (deck, line, message) in [
        ("scope\n.dc Vdrive 1 2 1 sweep data=corners\n.data corners supply\n1\n.enddata\n.alter other\n.dc Vdrive 2 4 1", 7, "replacing a .data analysis in an .alter case"),
        ("scope\n.dc data=corners\n.if (0)\n.data corners supply\n1\n.enddata\n.endif", 2, "unknown .data table corners"),
        ("scope\n.if (1)\n.dc data=corners\n.endif\n.data corners supply\n1\n.enddata", 3, "unconditional top level"),
        ("simulator lang=spectre\nparameters supply=1\nsubckt unused p\ncorners paramset {\nsupply\n2\n}\nends unused\ns sweep paramset=corners {\nop1 dc\n}", 9, "unknown paramset corners"),
    ] {
        assert_dc_error(deck, line, message);
    }
}

#[test]
fn row_dependent_inner_steps_fail_before_emitting_nominal_values() {
    for expr in ["bias", "alias"] {
        for (deck, line) in [
            (format!("inner sweep\n.param bias=1 alias={{bias*2}}\nV1 out 0 {{load}}\n.step param load list {{{expr}}}\n.dc data=corners\n.data corners bias\n2\n3\n.enddata"), 4),
            (format!("simulator lang=spectre\nparameters bias=1 alias=bias*2\ndrive (out 0) vsource dc=load\nsimulator lang=spice\n.step param load list {{{expr}}}\nsimulator lang=spectre\ns sweep param=bias values=[2 3] {{\nop1 dc\n}}"), 5),
        ] {
            assert_dc_error(&deck, line, "inner sweep grid depends on row parameter bias");
        }
    }
}

#[test]
fn spectre_sweep_targets_require_top_level_parameters() {
    let base = "simulator lang=spectre\nparameters supply=1\nsubckt cell p\nparameters localbias=5\nr (p 0) resistor r=localbias\nends cell\ndrive (out 0) vsource dc=supply";
    for bad in ["suply", "localbias"] {
        for (cards, line) in [
            (format!("s sweep param={bad} values=[1 2] {{\nop1 dc\n}}"), 8),
            (format!("batch paramset {{\n{bad} temp\n2 50\n}}\ns sweep paramset=batch {{\nop1 dc\n}}"), 9),
        ] {
            assert_dc_error(&format!("{base}\n{cards}"), line, &format!("unknown top-level sweep parameter {bad}"));
        }
    }
}

#[test]
fn spectre_top_level_sweep_uses_the_global_paramset_when_a_local_name_matches() {
    let deck = "simulator lang=spectre
parameters supply=5
drive (out 0) vsource dc=supply
subckt unused p
corners paramset {
supply
99
}
ends unused
s sweep paramset=corners {
op1 dc
}
corners paramset {
supply
2
3
}";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "corners,supply,v(out)\n0,2,2\n1,3,3\n"
    );
}

#[test]
fn inner_steps_resolve_effective_temperature_before_materializing_the_grid() {
    let deck = |temperature: &str, expr: &str| {
        format!(
            "temperature grid
.param bias=1
.step param load list {{{expr}}}
{temperature}
V1 out 0 {{load}}
.dc data=corners
.data corners bias
2
3
.enddata"
        )
    };
    for (temperature, expr) in [
        (".option temp={bias}", "temper"),
        (".temp {bias}", "temper"),
        (".temp {bias}", "temp"),
        (".param ambient={bias*2}\n.options temp={ambient}", "temper"),
    ] {
        assert_dc_error(
            &deck(temperature, expr),
            3,
            "inner sweep grid depends on row parameter bias",
        );
    }
    assert_dc_error(
        &deck(".if (bias == 3)\n.option temp=41\n.endif", "temper"),
        3,
        "inner sweep grid depends on row-selected temperature",
    );
    assert_eq!(
        success(run(
            "dc",
            &deck(".if (bias >= 2)\n.temp 41\n.endif", "temp"),
            &["--probe", "v(out)"]
        )),
        "corners,bias,load,v(out)\n0,2,41,41\n1,3,41,41\n"
    );
    for temperature in [
        ".option temp={bias}\n.options temp=41",
        ".temp 41",
        ".param temper=41\n.temp 55\n.temp {temper}",
        ".if (bias >= 2)\n.option temp=41\n.endif",
    ] {
        assert_eq!(
            success(run(
                "dc",
                &deck(temperature, "temper"),
                &["--probe", "v(out)"]
            )),
            "corners,bias,load,v(out)\n0,2,41,41\n1,3,41,41\n"
        );
    }
}

#[test]
fn step_selected_temperature_must_match_the_temperature_used_for_the_axis() {
    for name in ["temper", "temp"] {
        let deck = format!(
            "temperature grid
.param choose=0 derived={{{name}+1}}
.step param load list {{derived}}
.step param choose list 0 1
.if (choose == 1)
.temp 51
.else
.temp 27
.endif
V1 out 0 {{load}}
.op"
        );
        assert_dc_error(&deck, 3, "sweep axis depends on .step-selected temperature");
        let same = deck.replace(".temp 51", ".temp 27");
        assert_eq!(
            success(run("dc", &same, &["--probe", "v(out)"])),
            "load,choose,v(out)\n28,0,28\n28,1,28\n"
        );
    }
}

#[test]
fn unconditional_temperature_must_match_the_grid_at_each_point() {
    let deck = "temperature grid
.param choose=27
.option temp={choose}
.step param load list {temper}
.step param choose list 27 51
.if (1)
V1 out 0 {load}
.endif
.op";
    assert_dc_error(
        deck,
        4,
        "sweep axis depends on .step-selected temperature (temper)",
    );
    let default_temper = deck
        .replace(".option temp={choose}", ".param alias={temper}")
        .replace("list {temper}", "list {alias}")
        .replace(".step param choose list 27 51", ".temp 27 51");
    assert_dc_error(
        &default_temper,
        4,
        "sweep axis depends on .step-selected temperature (temper)",
    );
    let constant = deck.replace("temp={choose}", "temp={choose-choose+27}");
    assert_eq!(
        success(run("dc", &constant, &["--probe", "v(out)"])),
        "load,choose,v(out)\n27,27,27\n27,51,27\n"
    );
}

#[test]
fn mixed_language_inner_step_follows_temperature_to_the_row_parameter() {
    let deck = "simulator lang=spectre\nparameters bias=1\nsimulator lang=spice\n.step param load list {temper}\n.option temp={bias}\nsimulator lang=spectre\ns sweep param=bias values=[2 3] {\nop1 dc\n}";
    assert_dc_error(deck, 4, "inner sweep grid depends on row parameter bias");
    let replaced = deck.replace(".option temp", ".temp 65\n.option temp");
    assert_dc_error(
        &replaced,
        4,
        "inner sweep grid depends on row parameter bias",
    );
}

#[test]
fn mixed_spectre_inner_grid_uses_the_last_temperature_in_source_order() {
    for (cards, expected) in [
        (".temp 65\n.options temp=55", 55),
        (".options temp=55\n.temp 65", 65),
        (
            ".temp 65\nsimulator lang=spectre\nsetup options temp=55",
            55,
        ),
    ] {
        let deck = format!(
            "simulator lang=spectre\nparameters bias=1 x=1\nsimulator lang=spice\n\
             .step param x list {{temper}}\nV1 out 0 {{x}}\nV2 t 0 {{temp}}\n{cards}\n\
             simulator lang=spectre\ns sweep param=bias values=[2 3] {{\nop1 dc\n}}"
        );
        let row = format!("{expected},{expected},{expected}");
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out),v(t)"])),
            format!("bias,x,v(out),v(t)\n2,{row}\n3,{row}\n"),
            "{cards}"
        );
    }
}

#[test]
fn alter_replacements_of_data_analyses_follow_conditional_selection() {
    let base = "conditional alter\nV1 out 0 {bias}\n.dc data=corners\n.data corners bias\n2\n3\n.enddata\n.alter other";
    let deck = format!("{base}\n.if (0)\n.dc V1 1 2 1\n.op\n.endif");
    assert_eq!(
        success(run("dc", &deck, &["--probe", "v(out)"])),
        "alter,corners,bias,v(out)\n0,0,2,2\n0,1,3,3\n1,0,2,2\n1,1,3,3\n"
    );
    for cmd in [".op", ".dc V1 1 2 1"] {
        let deck = format!("{base}\n.if (bias == 3)\n{cmd}\n.endif");
        assert_dc_error(&deck, 10, "replacing a .data analysis in an .alter case");
    }
}

#[test]
fn local_tables_must_close_before_the_enclosing_scope() {
    for (open, close) in [(".subckt unused p", ".ENDS unused"), (".if (0)", ".endif")] {
        let deck = format!("unclosed data\n{open}\n.data local bias\n1\n{close}\n.data corners bias\n2\n.enddata\n.dc data=corners");
        assert_dc_error(&deck, 3, "missing .enddata");
    }
    for close in [
        "ends unused",
        "simulator lang=spice\n.ENDS unused\nsimulator lang=spectre",
    ] {
        let deck = format!("simulator lang=spectre\nparameters bias=1\nsubckt unused p\nlocal paramset {{\nbias\n1\n{close}\ncorners paramset {{\nbias\n2\n}}\ns sweep paramset=corners {{\nop1 dc\n}}");
        assert_dc_error(&deck, 4, "unclosed paramset local");
    }
}

#[test]
fn issue_1918_spectre_alter_and_sweep_bind_top_level_spice_devices() {
    let deck = "simulator lang=spectre
parameters scaleR=3k
simulator lang=spice
V1 in 0 DC 1 AC 2
R1 in out 1k
R2 out 0 1k
.subckt unused p
R2 p 0 1
R3 p 0 1
.ends
simulator lang=spectre";
    let dc = |src: &str| success(run("dc", src, &["--probe", "v(out)"]));
    let alter = format!(
        "{deck}
d1 dc
a1 alter dev=r2 param=r value=scaleR
d2 dc
a2 alter dev=V1 param=dc value=2
d3 dc"
    );
    assert_eq!(dc(&alter), "alter,v(out)\n0,0.5\n1,0.75\n2,1.5\n");
    let sweep = format!(
        "{deck}
sw sweep dev=R2 param=r values=[1k 3k] {{
d dc
}}"
    );
    assert_eq!(dc(&sweep), "r2_r,v(out)\n1000,0.5\n3000,0.75\n");
    let source = format!(
        "{deck}
sw sweep dev=V1 param=DC values=[1 2] {{
d dc
}}"
    );
    assert_eq!(dc(&source), "v1_dc,v(out)\n1,0.5\n2,1\n");
    assert_dc_error(
        &source.replace("DC 1 AC 2", "DC="),
        4,
        "missing DC source value",
    );
    assert_dc_error(
        &format!("{deck}\na alter dev=r3 param=r value=1k"),
        12,
        "unknown top-level alter target r3",
    );
}

#[test]
fn issue_1471_spice_resistor_sweeps_in_scs_keep_the_model_and_require_a_value() {
    for analysis in [".step R1 list 1k 2k\n.op", ".dc R1 1k 2k 1k"] {
        let deck = format!(
            "simulator lang=spice
.options temp=77
V1 in 0 1
R1 in y 1k rm
R9 y 0 1k
.model RM r tc1=10m rsh=100
{analysis}"
        );
        let dc = |s: &str| run_with_extension("dc", s, "scs", &["--probe", "v(y)"]);
        let geometry = dc(&deck.replace("1k rm", "rm l=10u w=1u"));
        assert_eq!(geometry.status.code(), Some(3), "{geometry:?}");
        assert!(geometry.stdout.is_empty());
        let err = String::from_utf8_lossy(&geometry.stderr);
        assert!(
            err.contains("cannot .step geometry-derived value of r1"),
            "{err}"
        );
        let bare = deck
            .replace("1k rm", "rm")
            .replace(".model", ".param rm=1k\n.model");
        assert_eq!(
            success(dc(&bare)),
            "r1,v(y)\n1000,0.5\n2000,0.3333333333333333\n"
        );
        for nominal in ["1k rm", "rm 1k", "rm r=1k"] {
            let csv = success(dc(&deck.replace("1k rm", nominal)));
            assert_eq!(csv, "r1,v(y)\n1000,0.4\n2000,0.25\n");
        }
    }
}

#[test]
fn issue_1471_spectre_alter_keeps_the_spice_model_when_assigning_resistance() {
    for instance in ["rm 1k", "rm r=1k", "rm l=10u w=1u"] {
        let deck = format!(
            "simulator lang=spice
.options temp=77
V1 in 0 1
R1 in y {instance}
R9 y 0 1k
.model RM r tc1=10m rsh=100
simulator lang=spectre
d1 dc
a1 alter dev=R1 param=r value=2k
d2 dc"
        );
        let csv = success(run_with_extension("dc", &deck, "scs", &["--probe", "v(y)"]));
        // Ten squares at 100 ohms give the same 1k nominal as the explicit
        // cards. The model's 50% temperature increase applies to both runs.
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), 2, "{csv}");
        for (row, (case, expected)) in rows.iter().zip([("0", 0.4), ("1", 0.25)]) {
            let (index, volts) = row.split_once(',').unwrap();
            assert_eq!(index, case);
            assert!(
                (volts.parse::<f64>().unwrap() - expected).abs() < 1e-14,
                "{csv}"
            );
        }
        let sweep = deck.replace(
            "d1 dc\na1 alter dev=R1 param=r value=2k\nd2 dc",
            "sw sweep dev=R1 param=r values=[1k 2k] {\nd1 dc\n}",
        );
        let csv = success(run_with_extension(
            "dc",
            &sweep,
            "scs",
            &["--probe", "v(y)"],
        ));
        assert_eq!(csv, "r1_r,v(y)\n1000,0.4\n2000,0.25\n");
    }
}

#[test]
fn issue_1471_spectre_capacitor_override_retains_the_model_temperature_factor() {
    let deck = "simulator lang=spice
.options temp=77
V1 in 0 dc 0 ac 1
C1 in 0 cm
.model cm c cap=1n tc1=10m
simulator lang=spectre
d1 ac freq=1k
a1 alter dev=C1 param=c value=2n
d2 ac freq=1k";
    let stepped = |instance: &str| {
        let (circuit, _) = deck.split_once("simulator lang=spectre").unwrap();
        let circuit = circuit.replace("C1 in 0 cm", &format!("C1 in 0 {instance}"));
        format!("{circuit}.step C1 list 1n 2n\n.ac lin 1 1k 1k")
    };
    for input in [
        deck.to_owned(),
        deck.replace(
            ".model cm c cap=1n",
            "simulator lang=spectre\nmodel cm capacitor c=1n",
        ),
        stepped("cm 1n"),
        stepped("cm cap=1n"),
    ] {
        let csv = success(run_with_extension(
            "ac",
            &input,
            "scs",
            &["--probe", "i(v1)"],
        ));
        let currents: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|row| row.split(',').nth(3).unwrap().parse::<f64>().unwrap())
            .collect();
        assert_eq!(currents.len(), 2, "{csv}");
        for (current, cap) in currents.into_iter().zip([1e-9, 2e-9]) {
            let expected = -std::f64::consts::TAU * 1e3 * cap * 1.5;
            assert!((current - expected).abs() < 1e-16, "{csv}");
        }
    }
}

#[test]
fn issue_1473_spectre_tran_distinguishes_start_from_outputstart() {
    let deck = "simulator lang=spectre
R1 (a 0) resistor r=1k
C1 (a 0) capacitor c=1n
ic a=1
t1 tran start=1u stop=2u step=0.5u";
    let sim = |s: &str| run_with_extension("sim", s, "scs", &["--probe", "v(a)"]);
    let symbolic = deck
        .replace("ic a=1", "parameters tstart=0\nic a=1")
        .replace("start=1u", "start=tstart");
    for bad in [sim(deck), sim(&symbolic)] {
        assert_eq!(bad.status.code(), Some(3), "{bad:?}");
        assert!(bad.stdout.is_empty());
        let err = String::from_utf8_lossy(&bad.stderr);
        assert!(
            err.contains("tran start") && err.contains("outputstart"),
            "{err}"
        );
    }
    let zero = success(sim(&deck.replace("start=1u", "start=0")));
    assert_eq!(zero, success(sim(&deck.replace("start=1u", ""))));
    let delayed = success(sim(&deck.replace("start=", "outputstart=")));
    // Standalone sim queries start at the first positive print time.
    // A deck recording (-o) would also include the t=0 initial state.
    let times = |csv: &str| {
        let mut rows = csv.lines();
        assert_eq!(rows.next(), Some("time_s,v(a)"));
        rows.map(|row| row.split_once(',').unwrap().0.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(times(&zero), [0.5e-6, 1e-6, 1.5e-6, 2e-6]);
    assert_eq!(times(&delayed), [1e-6, 1.5e-6, 2e-6]);
    // Delaying output must preserve every time and voltage byte from 1 us on.
    assert!(
        delayed.lines().skip(1).eq(zero.lines().skip(2)),
        "{zero}\n{delayed}"
    );
}

#[test]
fn issue_1474_spectre_pulse_and_prbs_default_edges_follow_the_source_timing() {
    let wave = |source: &str| {
        let deck = format!(
            "simulator lang=spectre
parameters cycle=100n
V1 (a 0) vsource {source}
C1 (a sense) capacitor c=1p
VM (sense 0) vsource dc=0
t1 tran stop=100n step=0.25n maxstep=0.25n"
        );
        success(run_with_extension(
            "sim",
            &deck,
            "scs",
            &["--probe", "v(a),i(vm)"],
        ))
    };
    let check = |source: &str, expected: &str| {
        let actual = wave(source);
        assert_eq!(actual.lines().count(), expected.lines().count(), "{source}");
        for (row, reference) in actual.lines().zip(expected.lines()) {
            assert_eq!(row, reference, "{source}");
        }
    };
    for extra in ["", "dc=0"] {
        let pulse = format!("type=pulse val0=0 val1=1 delay=10n width=20n period=cycle {extra}");
        let explicit = wave(&format!("{pulse} rise=10n fall=10n"));
        check(&format!("{pulse} rise=10n"), &explicit);
        check(&format!("{pulse} fall=10n"), &explicit);
        check(&pulse, &wave(&format!("{pulse} rise=1n fall=1n")));
    }
    let prbs = "type=prbs period=10n order=7 val0=0 val1=1";
    check(prbs, &wave(&format!("{prbs} rise=1n fall=1n")));
    check(
        &format!("{prbs} fall=2n"),
        &wave(&format!("{prbs} rise=2n fall=2n")),
    );
}

#[test]
fn issue_1918_spice_alter_and_sweep_preserve_the_positional_resistor_model() {
    let deck = "simulator lang=spice
V1 in 0 1
R1 in out 1k rmod
R2 out 0 1k
.model rmod R(TC1=0.01)
.temp 127
simulator lang=spectre";
    for analysis in [
        "d1 dc\na1 alter dev=R1 param=r value=2k\nd2 dc",
        "s1 sweep dev=R1 param=r values=[1k 2k] {\nd1 dc\n}",
    ] {
        let src = format!("{deck}\n{analysis}");
        let dc = |text, threads| {
            success(run(
                "dc",
                text,
                &["--probe", "v(out)", "--threads", threads],
            ))
        };
        let csv = dc(&src, "1");
        assert_eq!(csv, dc(&src, "4"));
        let explicit = src.replace("1k rmod", "500 + 500 tc1=0.01");
        assert_eq!(csv, dc(&explicit, "1"));
        // At 100 degrees above TNOM, TC1 doubles both nominal resistances.
        let volts: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
            .collect();
        assert_eq!(volts.len(), 2, "{csv}");
        assert!((volts[0] - 1. / 3.).abs() < 1e-14, "{csv}");
        assert!((volts[1] - 0.2).abs() < 1e-14, "{csv}");
    }
}

#[test]
fn issue_1918_spice_voltage_port_sweeps_keep_the_series_impedance() {
    for options in ["portnum 1 z0 50", "portnum=1 z0=50", "AC 2 portnum 1 z0 50"] {
        let deck = format!(
            "simulator lang=spice
V1 out 0 DC 3 {options}
R1 out 0 50
simulator lang=spectre
sw sweep dev=V1 param=dc values=[1 2] {{
d dc
}}"
        );
        // A matched load sees half of the open-circuit drive.
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out)"])),
            "v1_dc,v(out)\n1,0.5\n2,1\n",
            "{options}"
        );
    }
}

#[test]
fn issue_1918_spice_device_overrides_keep_modifiers_and_spectre_scales() {
    let deck = "simulator lang=spice
I1 0 out 2u
R1 out 0 R=1meg m=2
simulator lang=spectre
d dc
a alter dev=R1 param=r value=(4MOhm / 2)
b alter dev=i1 param=dc value=3uA";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "alter,v(out)\n0,1\n1,2\n2,3\n"
    );
}

#[test]
fn mixed_spice_model_alter_matches_case_insensitively() {
    let deck = "simulator lang=spectre
simulator lang=spice
V1 a 0 .7
D1 a 0 dmod
.MODEL DMOD D(IS=1p RS=1)
simulator lang=spectre
op1 dc
raise alter mod=dmod param=rs value=100";
    let current = |src: &str| success(run("dc", src, &["--probe", "i(v1)"]));
    let expected = current(&deck.replace(".MODEL DMOD", ".model dmod"));
    let values: Vec<_> = expected
        .lines()
        .skip(1)
        .map(|l| l.split_once(',').unwrap().1)
        .collect();
    assert_eq!(values.len(), 2);
    assert_ne!(values[0], values[1]);
    assert_eq!(current(deck), expected);
}

#[test]
fn spectre_alter_keeps_spice_model_and_patch_units_distinct() {
    let deck = "simulator lang=spectre
simulator lang=spice
V1 a 0 .7
D1 a 0 clamp
.model clamp D(IS=1p RS=1M)
simulator lang=spectre
op1 dc
keep alter mod=clamp param=is value=1pA
raise alter mod=clamp param=rs value=1M
expr alter mod=clamp param=rs value=(2MOhm / 2)
lower alter mod=clamp param=rs value=1m";
    let current = |rs| {
        let reference =
            format!("reference\nV1 a 0 .7\nD1 a 0 clamp\n.model clamp D(IS=1p RS={rs})");
        let csv = success(run("dc", &reference, &["--probe", "i(v1)"]));
        csv.lines().nth(1).unwrap().to_owned()
    };
    let milli = current("1m");
    let mega = current("1meg");
    assert_ne!(milli, mega);
    for threads in ["1", "20"] {
        assert_eq!(
            success(run("dc", deck, &["--probe", "i(v1)", "--threads", threads])),
            format!("alter,i(v1)\n0,{milli}\n1,{milli}\n2,{mega}\n3,{mega}\n4,{milli}\n")
        );
    }
}

#[test]
fn altergroup_and_scalar_alters_retain_prior_changes() {
    let base = |bias, r, dc, is, n, temp| {
        format!(
            "simulator lang=spectre
parameters bias={bias} load={r}
setup options temp={temp} tnom=27
drive (in 0) vsource dc={dc} mag=1
series (in out) resistor r=load
junction (out 0) clamp
model clamp diode is={is} n={n}
op1 dc
gain ac freq=10k"
        )
    };
    let manual = [
        base(1, 100, "bias", "1p", 1, 27),
        base(2, 100, "bias", "1p", 1, 27),
        base(2, 500, "bias+1", "5p", 1, 75),
        base(2, 500, "bias+1", "5p", 2, 75),
        base(2, 500, "bias+2", "5p", 2, 75),
        base(2, 500, "bias+2", "5p", 2, -20),
        base(2, 500, "bias+2", "3p", 1, -20),
    ];
    let deck = format!(
        "{}
raise alter param=bias value=2
loadChange altergroup {{
parameters load=500
drive (in 0) vsource dc=bias+1
model clamp diode is=5p
t options temp=75
}}
emission alter mod=clamp param=n value=2
raiseAgain alter dev=drive param=dc value=bias+2
cold alter param=temp value=-20
resetModel altergroup {{
model clamp diode is=3p
}}",
        manual[0]
    );
    for (cmd, probe) in [("dc", "v(out)"), ("dc", "i(drive)"), ("ac", "v(out)")] {
        let args = ["--probe", probe];
        let mut expected = String::new();
        for (i, standalone) in manual.iter().enumerate() {
            let single = success(run(cmd, standalone, &args));
            let (header, data) = single.trim_end().split_once('\n').unwrap();
            if i == 0 {
                expected = format!("alter,{header}\n");
            }
            expected.push_str(&format!("{i},{data}\n"));
        }
        for threads in ["1", "20"] {
            assert_eq!(
                success(run(cmd, &deck, &["--probe", probe, "--threads", threads])),
                expected
            );
        }
    }
}

#[test]
fn selected_sections_replace_exact_flattened_spans() {
    let dir = std::env::temp_dir().join(format!("spectre-alter-spans-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let lib = dir.join("lib.scs");
    #[cfg(unix)]
    let alias = dir.join("alias.scs");
    #[cfg(not(unix))]
    let alias = dir.join(".").join("lib.scs");
    fs::write(dir.join("shared.scs"), "parameters shared=7").unwrap();
    fs::write(
        dir.join("tt.scs"),
        "parameters tt_only=2 k=40\ninclude \"shared.scs\"\nparameters section_value=3",
    )
    .unwrap();
    fs::write(&lib, "section tt\ninclude \"tt.scs\"\nendsection\nsection ff\nparameters k=51 section_value=9\nendsection\nsection empty\nendsection\nsection bad\nsubckt swap (p)\nends swap\nendsection").unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink(&lib, &alias).unwrap();
    let include = |file: &std::path::Path, section| {
        format!("include \"{}\" section={section}", file.display())
    };
    let deck = format!(
        "simulator lang=spectre
include \"{}\"
parameters k=1 section_value=4
{}
parameters k=99
drive (out 0) vsource dc=shared+k+section_value
one altergroup {{
{}
}}
two altergroup {{
{}
}}
three altergroup {{
{}
}}",
        dir.join("shared.scs").display(),
        include(&lib, "tt"),
        include(&alias, "ff"),
        include(&lib, "empty"),
        include(&alias, "tt")
    );
    let args = ["--probe", "v(out)"];
    assert_eq!(
        success(run("dc", &deck, &args)),
        "alter,v(out)\n0,109\n1,115\n2,110\n3,109\n"
    );
    let err = |deck: &str, needle: &str| {
        let out = run("dc", deck, &args);
        let msg = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && out.stdout.is_empty() && msg.contains(needle),
            "{msg}"
        );
    };
    err(
        &deck.replace("dc=shared+k+section_value", "dc=tt_only"),
        "tt_only",
    );
    let lib_canon = zams_api::clean_canonicalize(&lib).unwrap();
    err(
        &deck.replace("section=ff", "section=bad"),
        &format!("{}:10:", lib_canon.display()),
    );
    err(
        &deck.replacen("section=tt", "section=bad", 1),
        &format!("{}:10:", lib_canon.display()),
    );
    err(
        &deck.replace("section=ff", "section=absent"),
        "missing section absent",
    );
    err(
        &deck.replace("parameters k=99", &include(&alias, "empty")),
        "ambiguous section ownership",
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn altergroup_analyses_use_their_lexical_epoch_and_grid() {
    let deck = "simulator lang=spectre
parameters v=1
drive (out 0) vsource dc=v mag=v
nominal dc dev=drive start=v stop=v lin=1
fast alter param=v value=2
response ac freq=(2k)
slow alter param=v value=3
scan dc dev=drive start=v stop=v+1 lin=2";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "alter,source_value,v(out)\n0,1,1\n2,3,3\n2,3.5,3.5\n2,4,4\n"
    );
    let ac = success(run("ac", deck, &["--probe", "v(out)"]));
    assert_eq!(ac.lines().count(), 2);
    assert!(ac.lines().nth(1).unwrap().starts_with("1,2000,2,"), "{ac}");
}

#[test]
fn alter_reselects_conditional_analyses_before_filtering() {
    let deck = "simulator lang=spectre
parameters load=1k
drive (out 0) vsource dc=1 mag=1
r (out 0) resistor r=load
first ac freq=1k
change alter param=load value=3k
bias dc
if (load > 2k) { second ac freq=2k }";
    let ac = success(run("ac", deck, &["--probe", "v(out)"]));
    let rows: Vec<_> = ac.lines().skip(1).collect();
    assert_eq!(rows.len(), 2, "{ac}");
    assert!(rows[0].starts_with("0,1000,1,"), "{ac}");
    assert!(rows[1].starts_with("1,2000,1,"), "{ac}");
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "alter,v(out)\n1,1\n"
    );
    let disabled = deck.replace("load > 2k", "load < 2k");
    let ac = success(run("ac", &disabled, &["--probe", "v(out)"]));
    assert_eq!(ac.lines().skip(1).collect::<Vec<_>>(), &rows[..1]);
    let missing = disabled.replace("first ac freq=1k", "");
    let result = run("ac", &missing, &["--probe", "v(out)"]);
    assert!(!result.status.success() && result.stdout.is_empty());
    assert!(String::from_utf8_lossy(&result.stderr).contains("no matching analysis"));
}

#[test]
fn alter_schedules_spice_four_with_its_transient() {
    let deck = "simulator lang=spectre
parameters f=1k
drive (out 0) vsource type=sine ampl=1 freq=f
first tran stop=2m maxstep=1u
simulator lang=spice
.four 1k v(out)
simulator lang=spectre
change alter param=f value=2k
second tran stop=1m maxstep=1u
simulator lang=spice
.FOUR 2k v(out)";
    let inherited = deck.replace("second tran stop=1m maxstep=1u", "");
    for source in [deck, &inherited] {
        let json = success(run("sim", source, &["--json-out", "-"]));
        let frequencies: Vec<_> = json
            .split(r#""fundamental_hz":"#)
            .skip(1)
            .map(|s| s.split(',').next().unwrap())
            .collect();
        assert_eq!(frequencies, ["1000", "2000"], "{json}");
    }
}

#[test]
fn alter_epochs_keep_spice_xf_instance_and_schedule_control_commands() {
    let deck = "simulator lang=spectre
parameters unused=1
simulator lang=spice
V1 in 0 1
R1 in out 1k
.subckt loadcell a b
Rload a b 1k
.ends
XF out 0 loadcell
.control
op
.endc
simulator lang=spectre
change alter param=unused value=2
simulator lang=spice
.OP";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "alter,v(out)\n0,0.5\n1,0.5\n"
    );
}

#[test]
fn selected_section_analyses_run_in_the_base_epoch() {
    let lib = std::env::temp_dir().join(format!("spectre-epoch-{}.scs", std::process::id()));
    fs::write(
        &lib,
        "section tt
parameters(gain=1)
base ac freq=1k
baseSweep sweep param=gain values=[2 3] {
op1 dc
}
endsection
section ff
parameters gain=4
endsection",
    )
    .unwrap();
    let deck = format!(
        "simulator lang=spectre
include \"{0}\" section=tt
drive (out 0) vsource dc=gain mag=gain
change altergroup {{
include \"{0}\" section=ff
}}
corner dc",
        lib.display()
    );
    let args = ["--probe", "v(out)"];
    assert_eq!(
        success(run("dc", &deck, &args)),
        "alter,gain,v(out)\n0,2,2\n0,3,3\n1,,4\n"
    );
    let ac = success(run("ac", &deck, &args));
    assert_eq!(ac.lines().count(), 2, "{ac}");
    assert!(ac.lines().nth(1).unwrap().starts_with("0,1000,1,"), "{ac}");
    fs::remove_file(lib).unwrap();
}

#[test]
fn parenthesized_parameter_overrides_belong_to_the_selected_section() {
    let lib = std::env::temp_dir().join(format!("spectre-grouped-{}.scs", std::process::id()));
    for separator in ["", " "] {
        fs::write(&lib, format!("section tt\nparameters{separator}(a=1 b=2)\nendsection\nsection ff\nparameters(a=3 b=4)\nendsection")).unwrap();
        let deck = format!(
            "simulator lang=spectre
include \"{0}\" section=tt
drive (out 0) vsource dc=a+b
scalar alter param=a value=10
group altergroup {{
parameters(b=20)
}}
switch altergroup {{
include \"{0}\" section=ff
}}",
            lib.display()
        );
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out)"])),
            "alter,v(out)\n0,3\n1,12\n2,30\n3,7\n"
        );
    }
    fs::remove_file(lib).unwrap();
}

#[test]
fn altergroup_topology_and_scope_errors_precede_output() {
    let base = "simulator lang=spectre\nparameters v=1\ndrive (out 0) vsource dc=v\n";
    for (change, line, message) in [
        ("a altergroup {\nsubckt x (out)\nends\n}", 5, "subckt"),
        (
            "a altergroup {\ndrive (0 out) vsource dc=2\n}",
            5,
            "topology",
        ),
        (
            "a altergroup {\ndrive (out 0) resistor r=4\n}",
            5,
            "topology",
        ),
        (
            "a altergroup {\nextra (out 0) resistor r=4\n}",
            5,
            "unknown top-level",
        ),
        ("a altergroup {\nb altergroup {\n}\n}", 5, "nested"),
        ("a altergroup {\nsweep ac freq=2k\n}", 5, "analyses"),
        ("a altergroup {\nparameters v=2", 4, "unclosed"),
        (
            "a altergroup {\nparameters a = = 1\n}",
            5,
            "invalid parameter assignment",
        ),
        (
            "x sweep param=v values=[1] {\na alter param=v value=2\n}",
            5,
            "top level",
        ),
        (
            "subckt cell (out)\na altergroup {\nparameters v=2\n}\nends",
            5,
            "top level",
        ),
        ("a alter param=absent value=2", 4, "unknown top-level"),
        (
            "a alter dev=absent param=dc value=2",
            4,
            "unknown top-level",
        ),
    ] {
        assert_dc_error(&format!("{base}{change}"), line, message);
    }
}

#[test]
fn spice_alter_rebuilds_step_operands_from_each_selected_scope() {
    for header in ["cases", "simulator lang=spice"] {
        let deck = format!(
            "{header}
.param mode=0 n=1 twice={{2*n}}
.if mode
.param n=3
.endif
.step param x list {{twice}} {{n}}
V1 out 0 {{x+n}}
.alter selected
.param mode=1
.alter direct
.param mode=1 n=4
.step PARAM,X,LIST,{{n+1}}
.alter original"
        );
        assert_eq!(
            deterministic("dc", &deck, &["--probe", "v(out)"]),
            "alter,x,v(out)\n0,2,3\n0,1,2\n1,6,9\n1,3,6\n2,5,9\n3,2,3\n3,1,2\n"
        );
    }
}

#[test]
fn mixed_step_ranges_keep_declaration_order_across_workers() {
    let deck = "simulator lang=spice
.step param z list 2 1
.step lin param a 1 0 -1
.step dec param m 1 10 1
V1 out 0 {100*z+10*a+m}";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(out)"]),
        "z,a,m,v(out)\n2,1,1,211\n2,1,10,220\n2,0,1,201\n2,0,10,210\n\
         1,1,1,111\n1,1,10,120\n1,0,1,101\n1,0,10,110\n"
    );
    assert_dc_error(&deck.replace("1 0 -1", "1 0 1"), 3, ".step a: empty range");
}

#[test]
fn spice_alter_nested_step_lists_use_current_outer_and_epoch_parameters() {
    let deck = "cases
.param offset=1
.step param x list 0 1
.if x
.param n={offset+2}
.else
.param n={offset}
.endif
.step param y list {n} {n+x}
V1 out 0 {y}
.alter changed
.param offset=5
.alter original";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(out)"]),
        "alter,x,y,v(out)\n0,0,1,1\n0,0,1,1\n0,1,3,3\n0,1,4,4\n1,0,5,5\n1,0,5,5\n1,1,7,7\n1,1,8,8\n2,0,1,1\n2,0,1,1\n2,1,3,3\n2,1,4,4\n"
    );
}

#[test]
fn spice_alter_step_replacement_keeps_source_and_parameter_bindings_separate() {
    let deck = "cases
.param vdrive=9
Vdrive in 0 5
V1 out in {vdrive}
.step Vdrive,LIST,1,2
.alter parameter
.step PARAM vDRIVE list 3
.alter source again";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(out)"]),
        "alter,vdrive,v(out)\n0,1,10\n0,2,11\n1,3,8\n2,1,10\n2,2,11\n"
    );
}

#[test]
fn spice_alter_step_cannot_reuse_parameters_from_another_point_or_row() {
    assert_dc_error(
        "cases
.param y=0
V1 out 0 1
.alter guarded
.step param x list 0 1
.if x==0
.param n=2
.endif
.step param y list {n}",
        9,
        "undefined parameter n",
    );
    assert_dc_error(
        "cases
V1 out 0 {y}
.param n=1
.step param y list {n}
.dc data=batch
.data batch x
0
1
.enddata
.alter guarded
.if x
.param n=2
.endif",
        4,
        "inner sweep grid depends on row-selected parameters",
    );
}

#[test]
fn alter_grid_errors_identify_the_offending_directive_before_output() {
    for (cards, line, message) in [
        (
            ".if 0\n.AlTeR nested\n.endif",
            4,
            ".alter requires the top level",
        ),
        (
            ".subckt cell p\n.alter nested\n.ends",
            4,
            ".alter requires the top level",
        ),
        (
            ".alter bad\n.if 1\n.step x list 1\n.endif",
            5,
            ".step requires the top level",
        ),
        (
            ".alter bad\n.subckt cell p\n.step x list 1\n.ends",
            5,
            ".step requires the top level",
        ),
        (".alter bad\n.SWEEP x 1 2 1", 4, "unsupported .sweep"),
        (
            ".step param ALTER list 1\n.alter bad",
            3,
            "alter sweep axis",
        ),
        (
            ".alter bad\n.STEP LIN Param Alter 1 2 1",
            4,
            "alter sweep axis",
        ),
        (
            ".alter bad\n.step x list 1\n.step PARAM X list 2",
            5,
            "duplicate sweep axis x",
        ),
        (
            ".dc data=batch\n.data batch x\n1\n.enddata\n.alter bad\n.step param X list 2",
            8,
            "duplicate sweep axis x",
        ),
        (
            ".dc data=batch\n.data batch alter\n1\n.enddata\n.alter bad",
            4,
            "alter sweep axis",
        ),
    ] {
        assert_dc_error(&format!("cases\nV1 out 0 1\n{cards}"), line, message);
    }
}

#[test]
fn spectre_alter_grid_errors_keep_the_original_card_location() {
    let base =
        "simulator lang=spectre\nparameters bias=1 alter=0\ndrive (out 0) vsource dc=bias\nbase dc";
    for (cards, line, message) in [
        ("change alter param=bias value=2\ns sweep param=alter values=[1] {\nrun dc\n}", 6, "alter sweep axis"),
        ("simulator lang=spice\n.step param Alter list 1\nsimulator lang=spectre\nchange alter param=bias value=2", 6, "alter sweep axis"),
        ("change alter param=bias value=2\nsimulator lang=spice\n.step param x list 1", 7, ".step must precede Spectre alter"),
        ("simulator lang=spice\n.step param BIAS list 1\nsimulator lang=spectre\nchange alter param=bias value=2\ns sweep param=bias values=[2] {\nrun dc\n}", 6, "duplicate sweep axis bias"),
        ("change altergroup {\ns sweep param=bias values=[2] {\nrun dc\n}\n}", 6, "outside altergroup"),
        ("change alter param=bias value=2\n.sweep x 1 2 1", 6, "unsupported .sweep"),
        ("simulator lang=spice\n.alter mixed", 6, "unsupported .alter in a Spectre deck"),
        ("change alter param=bias value=2\ns sweep param=bias values=[1] {\ninner sweep param=bias values=[2] {\nother ac freq=1k\n}\n}", 7, "nested sweep"),
        ("change alter param=bias value=2\ns sweep param=bias values=[1] {\n}", 6, "empty Spectre sweep"),
    ] {
        assert_dc_error(&format!("{base}\n{cards}"), line, message);
    }
}

#[test]
fn spectre_alter_inherited_sweep_rebinds_aliases_and_inner_steps() {
    let deck = "simulator lang=spectre
parameters n=1 bias=9 twice=n*2
drive (out 0) vsource dc=bias+x
simulator lang=spice
.step param x list {n} {twice}
simulator lang=spectre
s sweep param=bias values=[n twice] {
 run dc
}
raise alter param=n value=3
reset altergroup {
 parameters n=1
}";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(out)"]),
        "alter,bias,x,v(out)\n0,1,1,2\n0,1,2,3\n0,2,1,3\n0,2,2,4\n1,3,3,6\n1,3,6,9\n1,6,3,9\n1,6,6,12\n2,1,1,2\n2,1,2,3\n2,2,1,3\n2,2,2,4\n"
    );
}

#[test]
fn altergroup_wraps_row_sweeps_with_epoch_local_defaults() {
    let deck = "simulator lang=spectre
parameters bias=1 n=2
drive (out 0) vsource dc=bias mag=1
nominal sweep param=bias values=[n n] {
op1 dc
}
next alter param=n value=3
gain (out 0) tf iprobe=drive
second sweep param=bias values=[n 0] {
op2 dc
}";
    let expected = "alter,bias,v(out)\n0,2,2\n0,2,2\n1,3,3\n1,0,0\n";
    for threads in ["1", "20"] {
        assert_eq!(
            success(run(
                "dc",
                deck,
                &["--probe", "v(out)", "--threads", threads]
            )),
            expected
        );
    }
    // The TF card belongs to epoch 1 even though the DC sweeps have four points.
    let tf = success(run("tf", deck, &[]));
    assert_eq!(tf.lines().count(), 2, "{tf}");
    assert!(tf.lines().nth(1).unwrap().starts_with("1,"), "{tf}");
}

#[test]
fn alter_epochs_schedule_terminal_prefixed_xf() {
    let deck = "simulator lang=spectre
parameters r=1k
drive (in 0) vsource dc=1
link (in out) resistor r=r
load (out 0) resistor r=1k
base dc
corner alter param=r value=3k
transfer (out 0) xf freq=2k";
    let expected = success(run("xf", deck, &[]));
    assert!(
        expected.lines().nth(1).unwrap().starts_with("1,2000,"),
        "{expected}"
    );
    for pins in ["out", "out 0"] {
        let ungrouped = deck.replace("transfer (out 0)", &format!("transfer {pins}"));
        assert_eq!(success(run("xf", &ungrouped, &[])), expected);
    }
}

#[test]
fn frequency_keywords_are_valid_terminals_and_cell_names_in_alter_epochs() {
    let deck = "simulator lang=spectre
parameters bias=1
V1 (ac 0) vsource dc=bias
R1 ac noise resistor r=1k
R2 noise sp resistor r=1k
R3 sp stb resistor r=1k
R4 stb xf resistor r=1k
X1 (xf 0) xf
subckt xf(a b)
R5 (a b) resistor r=1k
ends xf
base dc
change alter param=bias value=2
next dc";
    let args = ["--probe", "v(xf)"];
    let reference = deck
        .replace("X1 (xf 0) xf", "X1 (xf 0) loadcell")
        .replace("subckt xf", "subckt loadcell")
        .replace("ends xf", "ends loadcell")
        .replace("ac noise", "(ac noise)")
        .replace("noise sp", "(noise sp)")
        .replace("sp stb", "(sp stb)")
        .replace("stb xf", "(stb xf)");
    assert_eq!(
        success(run("dc", deck, &args)),
        success(run("dc", &reference, &args))
    );
}

#[test]
fn forward_declared_tf_cell_persists_across_alter_epochs() {
    let deck = "simulator lang=spectre
parameters bias=1
drive (in 0) vsource dc=bias
src (in out) resistor r=1k
X1 (out 0) tf
subckt tf(a b)
load (a b) resistor r=1k
ends tf
base dc
change alter param=bias value=2
next dc";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "alter,v(out)\n0,0.5\n1,1\n"
    );
}

fn deterministic(command: &str, deck: &str, flags: &[&str]) -> String {
    let solve = |n| success(run(command, deck, &[flags, &["--threads", n]].concat()));
    let serial = solve("1");
    assert_eq!(serial, solve("20"));
    serial
}

#[test]
fn structural_selection_precedes_includes_and_declarations() {
    let deck = r#"simulator lang=spectre
if (2*3 < 6) {
  include "never-open.scs"
} else if ((1M > 2k) && (3m == 0.003)) {
  if (0) { drive (a 0) vsource dc=10 }
  else { drive (a 0) vsource dc=3 }
}
else {
  drive (a 0) vsource dc=1
}
if (1)
{
  R1 (a 0) resistor r=1k
}"#;
    let probe = ["--probe", "v(a)"];
    assert_eq!(deterministic("dc", deck, &probe), "v(a)\n3\n");
    for expr in ["v(a)", "time", "unknown", "1/0"] {
        let bad = run("dc", &deck.replace("2*3 < 6", expr), &probe);
        let err = String::from_utf8_lossy(&bad.stderr);
        assert!(
            !bad.status.success() && err.contains(":2:") && err.contains("constant"),
            "{err}"
        );
    }
    for syntax in ["if (1) {", "else { }", "if (1) {} else {} else {}"] {
        let bad = run(
            "dc",
            &format!("{deck}\nR2 (a 0) resistor r=2k\n{syntax}"),
            &probe,
        );
        assert!(!bad.status.success());
    }
}

#[test]
fn inline_primary_path_and_mismatch_draws() {
    let deck = "simulator lang=spectre
statistics { mismatch { vary dr dist=gauss std=1 } }
inline subckt unit (p n) dr=0 scale=1
  parasitic (p a) resistor r=100
  unit (a n) resistor r=900+scale*dr
ends unit
subckt pair (p o)
  hi (p o) unit scale=10
  lo (o 0) unit scale=20
ends
bias (rail 0) vsource dc=1
dut (rail out) pair
read out dcmatch";
    let report = deterministic("dcmatch", deck, &[]);
    assert!(
        report.contains("mismatch.dut.hi.dr") && report.contains("mismatch.dut.lo.dr"),
        "{report}"
    );
    assert_eq!(
        report,
        deterministic("dcmatch", &deck.replace("inline ", ""), &[])
    );
    let bad = run("dcmatch", &deck.replace("unit (a n)", "wrong (a n)"), &[]);
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("primary"));

    let source = "simulator lang=spectre
inline subckt bias (p n)
  bias (p n) vsource dc=1
  shunt (p n) resistor r=1k
ends
supply (rail 0) bias";
    assert_eq!(
        deterministic("dc", source, &["--probe", "i(supply)"]),
        "i(supply)\n-0.001\n"
    );
}

#[test]
fn inline_operating_point_selects_primary_and_preserves_auxiliary() {
    let library = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .join("osdi/psp103.osdi");
    if !library.is_file() {
        return;
    }
    let deck = "simulator lang=spectre
statistics { mismatch { vary dw dist=gauss std=1n } }
model nch psp103
inline subckt fet (d g s b) width=1u dw=0
  aux (d g s b) nch w=1u l=1u
  fet (d g s b) nch w=width+dw l=1u
ends fet
subckt cell (d g)
  m1 (d g 0 0) fet width=2u
ends
x (d g) cell
vg (g 0) vsource dc=1 mag=1
vd (dd 0) vsource dc=1
rl (dd d) resistor r=1k
match d dcmatch
acm d acmatch freq=1k";
    let args = ["--osdi", library.to_str().unwrap()];
    for command in ["dcmatch", "acmatch"] {
        let report = deterministic(command, deck, &args);
        assert!(report.contains(r#""mismatch.x.m1.dw""#), "{report}");
        let positional = deck.replace("m1 (d g 0 0)", "m1 d g 0 0");
        assert_eq!(report, deterministic(command, &positional, &args));
    }
    let op = deterministic("op", deck, &args);
    assert!(
        op.contains("\"x.m1.aux\"") && op.contains("\"x.m1\""),
        "{op}"
    );
    let selected = deterministic("op", deck, &[&args[..], &["--instance", "x.m1"]].concat());
    assert_eq!(selected.lines().count(), 2);
    assert_eq!(
        selected.lines().nth(1),
        op.lines().find(|r| r.starts_with("\"x.m1\""))
    );
}

#[test]
fn native_pz_resolves_hierarchical_outputs_relative_to_card_scope() {
    let stage = "simulator lang=spectre
subckt stage (in)
  r (in mid) resistor r=1k
  c (mid 0) capacitor c=1u
ends";
    let body = "excite (in 0) vsource dc=1
i1 (in) stage";
    let card = "roots (i1.mid 0) pz iprobe=excite";
    let reference = deterministic(
        "pz",
        &format!("{stage}\n{body}"),
        &["--source", "excite", "--probe", "v(i1.mid)"],
    );
    for deck in [
        format!("{stage}\n{body}\n{card}"),
        format!("{stage}\n{body}\nload (literal.mid 0) resistor r=1k\n{card}"),
        format!("{stage}\nsubckt wrap (in)\n{body}\n{card}\nends\nx (a) wrap"),
    ] {
        assert_eq!(deterministic("pz", &deck, &[]), reference);
    }
    // A physical load on i1.mid doubles the pole frequency.
    let loaded = format!("{stage}\n{body}\nload (i1.mid 0) resistor r=1k\n{card}");
    let pole = deterministic("pz", &loaded, &[]);
    let real: f64 = pole
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap()
        .parse()
        .unwrap();
    assert!((real + 2000.).abs() < 1e-8, "{pole}");
}

#[test]
fn native_pz_uses_scoped_terminals_and_source() {
    let base = "simulator lang=spectre
subckt stage (pin)
  excite (in 0) vsource dc=1 mag=1
  r (in pin) resistor r=1k
  c (pin 0) capacitor c=1u
  CARD
ends
x (out) stage";
    let reference = deterministic(
        "pz",
        "RC\nVin in 0 1\nR1 in out 1k\nC1 out 0 1u\n.pz V(out) Vin",
        &[],
    );
    for card in [
        "roots (pin 0) pz iprobe=excite annotate=status",
        "roots pin pz input=excite",
        "roots pz output=V(pin,0) iprobe=excite",
    ] {
        assert_eq!(
            deterministic("pz", &base.replace("CARD", card), &[]),
            reference
        );
    }
    let poles = base.replace("CARD", "roots (pin 0) pz");
    let inverted = base.replace("CARD", "roots (0 pin) pz iprobe=excite");
    assert_ne!(deterministic("pz", &inverted, &[]), reference);
    assert_eq!(
        deterministic("pz", &inverted, &["--probe", "v(out)"]),
        reference
    );
    assert_eq!(
        deterministic("pz", &poles, &["--source", "x.excite"]),
        reference
    );
    assert_eq!(
        deterministic("pz", &poles, &[]),
        deterministic("pz", &base.replace("CARD", ""), &[])
    );
    for card in [
        "p pin pz iprobe=missing",
        "p pin pz junk=1",
        "p pin pz\nq pin pz",
    ] {
        assert!(!run("pz", &base.replace("CARD", card), &[]).status.success());
    }
}

#[test]
fn hb_engine_prefers_pnoise_and_retains_hbnoise_fallback() {
    let base = "Noise\nV1 a 0 sin(0 1 1)\nR1 a b 1k\nR2 a c 2k\n.hb 1 3";
    let hb = ".hbnoise v(b) lin 2 0.1 0.2";
    let pn = ".pnoise v(c) lin 3 0.2 0.4";
    let both = format!("{base}\n{hb}\n{pn}");
    let noise = |deck: &str| deterministic("pnoise", deck, &["--engine", "hb"]);
    let expected = noise(&format!("{base}\n{pn}"));
    let fallback = noise(&format!("{base}\n{hb}"));
    assert_ne!(expected, fallback);
    assert_eq!(noise(&both), expected);
    assert_eq!(deterministic("hb", &both, &[]), fallback);

    let spectre = "simulator lang=spectre
V1 (a 0) vsource type=sine ampl=1 freq=1
R1 (a b) resistor r=1k
R2 (a c) resistor r=2k
h hb fund=1 harms=3
pn (c 0) pnoise values=[0.2 0.27 0.4]";
    let both = format!("{spectre}\nhn (b 0) hbnoise values=[0.1 0.2]");
    assert_eq!(noise(&both), noise(spectre));
    assert!(noise(&both).contains("\n0.27,"));
}

#[test]
fn parameterized_structural_arms_are_lazy_and_respect_quotes_and_braces() {
    let deck = r#"simulator lang=spectre
parameters (choice=base*2 base=1M)
if (0) { if (undef) { include "never}opened.scs" } }
if (choice < 1M) {
    if (undef) { bogus "}" }
} else if (({choice} == 2M) && (base > 1m)) {
    parameters v=3
    if (v == 3) { drive (out 0) vsource dc={v+{1}} }
} else if (undef) {
    include "never{//opened.scs"
} else { drive (out 0) vsource dc=0 }
load (out 0) resistor r=1k"#;
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "v(out)\n4\n"
    );
    assert_dc_error(&deck.replace("if (0)", "if (1)"), 3, "undef");
}

#[test]
fn conditional_inline_primary_is_checked_per_call_with_nested_cells() {
    let deck = "simulator lang=spectre
parameters pick=0
inline subckt bias (p n) pick=1
  inline subckt load (a b) mode=0
    if (mode) { load (a b) resistor r=1k } else { load (a b) resistor r=2k }
  ends load
  if (pick > 0) {
    bias (p n) vsource dc=3
  } else if (pick == 0) {
    if (0) { if (undef) { bias (p n) vsource dc=8 } }
    bias (p n) vsource dc=1
  } else { bias (p n) vsource dc=2 }
  shunt (p n) load mode=pick
ends bias
s1 (one 0) bias
s2 (two 0) bias pick=pick";
    let args = ["--probe", "i(s1)"];
    assert_eq!(success(run("dc", deck, &args)), "i(s1)\n-0.003\n");
    assert_eq!(
        success(run("dc", deck, &["--probe", "i(s2)"])),
        "i(s2)\n-0.0005\n"
    );
    for (replacement, error) in [
        ("other (p n) vsource dc=1", "requires a primary"),
        (
            "bias (p n) vsource dc=1\nbias (p n) vsource dc=2",
            "duplicate inline primary",
        ),
    ] {
        let bad = run(
            "dc",
            &deck.replace("bias (p n) vsource dc=1", replacement),
            &args,
        );
        let err = String::from_utf8_lossy(&bad.stderr);
        assert!(!bad.status.success() && err.contains(error), "{err}");
    }
}

#[test]
fn ordinary_subckt_if_uses_local_and_inherited_parameters() {
    let deck = "simulator lang=spectre
parameters threshold=1M
subckt if (p) setting=2M
  parameters level=setting/2
  if (level >= threshold) { src (p 0) vsource dc=3 }
  else { src (p 0) vsource dc=1 }
ends if
hi (a) if
lo (b) if setting=1m";
    assert_eq!(success(run("dc", deck, &["--probe", "v(a)"])), "v(a)\n3\n");
    assert_eq!(success(run("dc", deck, &["--probe", "v(b)"])), "v(b)\n1\n");
}

const MATCH_DIVIDER: &str = "simulator lang=spectre
statistics { mismatch { vary dr dist=gauss std=1 } }
subckt leg (p n) dr=0
res (p n) resistor r=1000+4*dr
ends
bias (rail 0) vsource dc=4
upper (rail out) leg
lower (out 0) resistor r=1k";

#[test]
fn mixed_statistics_deck_uses_the_last_temperature_in_source_order() {
    let deck = "simulator lang=spectre
parameters bias=1
statistics { process { vary bias dist=gauss std=0.1 } }
simulator lang=spice
.temp 65
.options temp=55
V1 out 0 {temper}
I1 0 r 1m
R1 r 0 1k tc1=.01
.op";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out),v(r)"])),
        "v(out),v(r)\n55,1.28\n"
    );
}

#[test]
fn mixed_statistics_temperature_order_is_local_to_each_cell() {
    let deck = "simulator lang=spectre
parameters bias=1
statistics { process { vary bias dist=gauss std=0.1 } }
simulator lang=spice
.subckt cell a b
.temp 65
.options temp=55
V1 a 0 {temper}
I1 0 b 1m
R1 b 0 1k tc1=.01
.ends
X1 out r cell
.op";
    assert_eq!(
        temperature_dc(deck, "v(out),v(r)"),
        "v(out),v(r)\n55,1.28\n"
    );
}

#[test]
fn mixed_statistics_cell_temp_leaves_the_root_at_27() {
    let deck = "simulator lang=spectre
parameters bias=1
statistics { process { vary bias dist=gauss std=0.1 } }
simulator lang=spice
.subckt cell a
.temp 55
.ends
X1 b cell
I1 0 b 1m
R1 b 0 1k tc1=.01
.op";
    let redundant = deck.replace(".temp 55", ".temp 55\n.options temp=55");
    for text in [deck, &redundant] {
        assert_eq!(temperature_dc(text, "v(b)"), "v(b)\n1\n", "{text}");
    }
}

#[test]
fn guarded_mixed_statistics_preserve_spice_process_draws() {
    let deck = "simulator lang=spectre
parameters bias=1
statistics { process { vary bias dist=gauss std=0.1 } }
simulator lang=spice
V1 out 0 {bias}
.op";
    let guarded = deck.replace(
        "V1 out 0 {bias}",
        ".if bias > 0\nV1 out 0 {bias}\n.else\nV1 out 0 0\n.endif",
    );
    let expected = mc(deck, "v(out)", "process", "8", "1");
    for threads in ["1", "4"] {
        assert_eq!(mc(&guarded, "v(out)", "process", "8", threads), expected);
    }
}

#[test]
fn statistics_width_uses_operating_temperature() {
    let deck = "simulator lang=spectre
parameters bias=1
setup options temp=85
statistics { process { vary bias dist=gauss std=temper*1m } }
drive (out 0) vsource dc=bias";
    let draws = |src: &str| mc(src, "v(out)", "process", "8", "2");
    assert_eq!(draws(deck), draws(&deck.replace("temper*1m", "85m")));
    let swept = format!("{deck}\ncorners sweep param=temp values=[45 65] {{\n op1 dc\n}}");
    let reference = |t| draws(&deck.replace("temper*1m", &format!("{t}m")));
    let expected = [45, 65]
        .into_iter()
        .flat_map(|t| {
            reference(t)
                .lines()
                .skip(1)
                .map(|line| format!("{t},{line}"))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(draws(&swept).lines().skip(1).collect::<Vec<_>>(), expected);
}

#[test]
fn expanded_temperature_sweep_overrides_spice_options_in_dc_and_ac() {
    // #432: min() forces hierarchy expansion. A later SPICE temp assignment
    // used to reset the 77 degree row while leaving its label unchanged.
    let deck = "simulator lang=spectre
parameters bias=0.5
simulator lang=spice
.options temp=27 tnom=27 gmin=1p reltol=1e-8 abstol=1e-16
simulator lang=spectre
V1 (p 0) vsource dc=min(bias,0.55) mag=1
D1 (p 0) dj
model dj diode is=1e-14 n=1
sw sweep param=temp values=[27 77] {
  op1 dc
  gain ac freq=1k
}";
    let plain = deck.replace("min(bias,0.55)", "bias");
    for (cmd, column, currents) in [
        ("dc", 1, [-2.48561e-6, -114.49e-6]),
        ("ac", 2, [-9.60996e-5, -3.7943e-3]),
    ] {
        let report = |text| success(run(cmd, text, &["--probe", "i(v1)"]));
        let csv = report(deck);
        assert_eq!(csv, report(&plain), "{cmd}");
        let mut rows = csv.lines().skip(1);
        for (temp, expected) in ["27", "77"].into_iter().zip(currents) {
            let row = rows.next().unwrap();
            assert_eq!(row.split(',').next(), Some(temp));
            let actual: f64 = row.split(',').nth(column).unwrap().parse().unwrap();
            assert!((actual / expected - 1.).abs() < 1e-4, "{csv}");
        }
        assert_eq!(rows.next(), None);
    }
}

#[test]
fn sampled_temperature_supersedes_options_without_losing_tnom() {
    let circuit = MATCH_DIVIDER.replace(
        "lower (out 0) resistor r=1k",
        "lower (out 0) clamp\nmodel clamp diode is=1p n=1",
    );
    let temperatures = [-10, 85];
    let swept = format!(
        "{circuit}
setup options temp=27 tnom=45
again options temp=30
corners sweep param=temp values=[-10 85] {{
 op1 dc
}}"
    );
    let mixed = swept.replace(
        "setup options temp=27 tnom=45\nagain options temp=30",
        "simulator lang=spice\n.options TEMP=27 tnom=45\n.option temp=30\nsimulator lang=spectre",
    );
    for command in ["mc", "dcmatch"] {
        let report = |deck: &str| match command {
            "mc" => mc(deck, "v(out)", "mismatch", "2", "2"),
            _ => success(run(command, deck, &["--probe", "v(out)"])),
        };
        let mut expected = Vec::new();
        for t in temperatures {
            let manual = report(&format!(
                "{circuit}\nsetup options temp={t} tnom=45\nop1 dc"
            ));
            expected.extend(manual.lines().skip(1).map(|line| format!("{t},{line}")));
        }
        let output = report(&swept);
        assert_eq!(report(&mixed), output, "{command}");
        if command == "mc" {
            for threads in ["1", "20"] {
                assert_eq!(mc(&mixed, "v(out)", "mismatch", "2", threads), output);
            }
        }
        assert!(output.starts_with("temp,"), "{output}");
        assert_eq!(
            output.lines().skip(1).collect::<Vec<_>>(),
            expected,
            "{command}"
        );
    }
}

#[test]
fn dcmatch_skips_spice_mos1_in_osdi_instance_order() {
    let library = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .join("osdi/psp103.osdi");
    if !library.is_file() {
        return;
    }
    let deck = "simulator lang=spectre
model simple mos1 type=n
model nch psp103
statistics { mismatch { vary dw dist=gauss std=1n } }
subckt cell (d g) dw=0
  device (d g 0 0) nch w=1u+dw l=1u
ends cell
vg (g 0) vsource dc=1
vd (d 0) vsource dc=1
simulator lang=spice
Mfixed g g 0 0 simple w=1u l=1u
simulator lang=spectre
x (d g) cell
other (g g 0 0) nch w=1u l=1u";
    let report = |deck: &str| {
        success(run(
            "dcmatch",
            deck,
            &["--probe", "i(vd)", "--osdi", library.to_str().unwrap()],
        ))
    };
    let reference = report(&deck.replace("Mfixed g g 0 0 simple w=1u l=1u", ""));
    let sensitivity: f64 = reference
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap();
    assert!(sensitivity.abs() > 0., "{reference}");
    assert_eq!(report(deck), reference);
    assert_eq!(
        report(&deck.replace("mos1 type=n", "mos1 type=p")),
        reference
    );
}

#[test]
fn dcmatch_uses_every_native_dc_bias_for_nominal_and_sensitivity() {
    let report = |card: &str| {
        deterministic(
            "dcmatch",
            &format!("{MATCH_DIVIDER}\n{card}"),
            &["--probe", "v(out)"],
        )
    };
    let direct = report("scan dc dev=bias start=3 stop=1 step=-1");
    for card in [
        "s sweep dev=bias param=dc start=3 stop=1 step=-1 {\nop1 dc\n}",
        "scan dc dev=bias start=3 stop=1 lin=2",
    ] {
        assert_eq!(report(card), direct);
    }
    assert!(direct.starts_with("source_value,draw,nominal,"), "{direct}");
    assert_eq!(direct.lines().count(), 4);
    for (row, bias) in direct.lines().skip(1).zip([3., 2., 1.]) {
        let values: Vec<_> = row.split(',').collect();
        let value = |i: usize| values[i].parse::<f64>().unwrap();
        assert_eq!(value(0), bias);
        assert_eq!(value(2), bias / 2.);
        assert!((value(5) + bias * 0.001).abs() < 1e-12);
    }
    let explicit = report("s sweep dev=bias values=[3 2 1] {\nmatch out dcmatch\n}");
    assert_eq!(explicit, direct.replacen("source_value", "bias_dc", 1));
}

#[test]
fn mc_rejects_sampling_a_swept_device_but_allows_independent_sources() {
    let deck = "simulator lang=spectre
bias (rail 0) vsource dc=4
other (in 0) vsource dc=2
s sweep dev=bias param=dc values=[3 1] {
 op1 dc
}";
    for analysis in [&[][..], &["--analysis", "dc"][..]] {
        let sample = |name| {
            run(
                "mc",
                deck,
                &[
                    analysis,
                    &[
                        "--source", name, "--mean", "9", "--sigma", "0", "--probe", "v(rail)",
                        "--runs", "1",
                    ],
                ]
                .concat(),
            )
        };
        let bad = sample("BIAS");
        assert!(!bad.status.success() && bad.stdout.is_empty());
        assert!(String::from_utf8_lossy(&bad.stderr).contains("sweep axis"));
        let output = success(sample("other"));
        assert!(output.starts_with("bias_dc,"));
        let rows: Vec<_> = output.lines().skip(1).collect();
        assert_eq!(rows.len(), 2);
        for (row, expected) in rows.iter().zip(["3", "1"]) {
            assert_eq!(row.split(',').next(), Some(expected));
            assert_eq!(row.rsplit(',').next(), Some(expected));
        }
    }
}

#[test]
fn mixed_include_follows_the_instance_predicate() {
    let missing = format!("absent-{}.inc", std::process::id());
    for directive in [
        format!(".include {missing}"),
        format!(".INC \"{missing}\""),
        format!("include \"{missing}\""),
        format!("simulator lang=spectre\ninclude \"{missing}\"\nsimulator lang=spice"),
    ] {
        let deck = format!(
            "simulator lang=spectre
subckt cell (p) enabled=1
simulator lang=spice
.if enabled
{directive}
.else
V1 p 0 3
.endif
simulator lang=spectre
ends
dut (out) cell enabled=0"
        );
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out)"])),
            "v(out)\n3\n"
        );
        let line = if directive.starts_with("simulator") {
            6
        } else {
            5
        };
        assert_dc_error(&deck.replace("enabled=0", "enabled=1"), line, &missing);
    }
}

#[test]
fn mixed_include_keeps_nested_paths_and_instance_bindings() {
    let dir = format!("spectre-guard-{}", std::process::id());
    let root = std::env::temp_dir().join(&dir);
    fs::create_dir(&root).unwrap();
    fs::write(
        root.join("branch.inc"),
        ".if enabled == 2\n.include missing.inc\n.else\nsimulator lang=spectre\ninclude \"source.scs\" section=tt\nsimulator lang=spice\n.endif",
    )
    .unwrap();
    fs::write(
        root.join("source.scs"),
        "section tt\ndrive (p) bias voltage=level\nendsection",
    )
    .unwrap();
    let deck = format!(
        "simulator lang=spectre
subckt bias (p) voltage=0
source (p 0) vsource dc=voltage
ends
subckt cell (p) enabled=0 level=4
simulator lang=spice
.if 0
.include never.inc
.elseif enabled
.include \"{dir}/branch.inc\"
.else
V1 p 0 1
.endif
simulator lang=spectre
ends
a (off) cell
b (on) cell enabled=1 level=3"
    );
    let off = run("dc", &deck, &["--probe", "v(off)"]);
    let on = run("dc", &deck, &["--probe", "v(on)"]);
    fs::remove_dir_all(root).unwrap();
    assert_eq!(success(off), "v(off)\n1\n");
    assert_eq!(success(on), "v(on)\n3\n");
}

#[test]
fn mixed_spice_params_refreshes_structural_if_defaults() {
    let deck = "simulator lang=spectre
parameters gate=1
if (gate) { load (out 0) resistor r=1k }
simulator lang=spice
.PARAMS pick=1
simulator lang=spectre
if (pick) { drive (out 0) vsource dc=5 } else { drive (out 0) vsource dc=2 }
op1 dc";
    let voltage = |src: &str| success(run("dc", src, &["--probe", "v(out)"]));
    assert_eq!(voltage(deck), "v(out)\n5\n");
    assert_eq!(
        voltage(&deck.replace(".PARAMS pick=1", ".params pick=0")),
        "v(out)\n2\n"
    );
}

#[test]
fn structural_calls_on_one_line_keep_the_selected_terminals() {
    let deck = "simulator lang=spectre
subckt leg (a b)
 r (a b) resistor r=1k
ends
subckt sw (p q) sel=0
 if (sel) { arm (p q) leg } else { arm (q 0) leg }
ends
bias (in 0) vsource dc=2
a (in hi) sw sel=1
b (in lo) sw sel=0
load (hi 0) resistor r=1k
pull (in lo) resistor r=3k
op1 dc";
    let dc = |probe| success(run("dc", deck, &["--probe", probe]));
    assert_eq!(dc("v(hi)"), "v(hi)\n1\n");
    assert_eq!(dc("v(lo)"), "v(lo)\n0.5\n");
}

#[test]
fn structural_calls_reject_unknown_overrides() {
    let deck = "simulator lang=spectre
subckt cell (p)
 parameters ratio=1
 if (ratio > 1) { src (p 0) vsource dc=2 } else { src (p 0) vsource dc=1 }
ends
dut (out) cell rato=2
op1 dc";
    let probe = ["--probe", "v(out)"];
    assert_dc_error(deck, 6, "unknown parameter rato on cell");
    assert_eq!(
        success(run("dc", &deck.replace("rato", "ratio"), &probe)),
        "v(out)\n2\n"
    );
}

#[test]
fn structural_if_uses_the_same_process_draw_as_devices() {
    let deck = "simulator lang=spectre
parameters x=0 choice=2*x
statistics { process { vary x dist=gauss std=1 } }
observe (draw 0) vsource dc=x
if (choice > 0) { drive (out 0) vsource dc=1 } else { drive (out 0) vsource dc=-1 }
op1 dc";
    let draws = samples(&mc(deck, "v(draw)", "process", "32", "1"));
    let expected: Vec<_> = draws.iter().map(|x| x.signum()).collect();
    assert!(expected.contains(&1.) && expected.contains(&-1.));
    for mode in ["process", "all"] {
        assert_eq!(samples(&mc(deck, "v(out)", mode, "32", "4")), expected);
    }
    assert_eq!(
        samples(&mc(deck, "v(out)", "mismatch", "2", "1")),
        [-1., -1.]
    );

    // Both rows take the same nominal arm, but the draw reverses its
    // effect on the predicate when the sweep changes the polarity.
    let swept = deck
        .replace("choice=2*x", "polarity=1 choice=polarity*x")
        .replace(
            "op1 dc",
            "s sweep param=polarity values=[1 -1] {\nop1 dc\n}",
        );
    let csv = mc(&swept, "v(out)", "process", "32", "2");
    let outputs: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|line| line.rsplit_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(
        outputs,
        expected
            .iter()
            .copied()
            .chain(expected.iter().map(|x| -x))
            .collect::<Vec<_>>()
    );
}

#[test]
fn specialized_spectre_rejects_case_distinct_parameters() {
    for body in [
        "drive (out 0) vsource dc=max(VDD,0)",
        "if (VDD > 0) { drive (out 0) vsource dc=VDD }",
        "subckt stage (p)
if (VDD > 0) { drive (p 0) vsource dc=VDD }
ends
dut (out) stage",
    ] {
        let src = format!("simulator lang=spectre\nparameters VDD=1\nparameters vdd=2\n{body}");
        assert_dc_error(&src, 3, "case-distinct Spectre parameters VDD and vdd");
    }
    let inherited = "simulator lang=spectre
subckt stage (p) vdd=2
drive (p 0) vsource dc=max(VDD,0)
ends
parameters(VDD=1)
dut (out) stage";
    assert_dc_error(inherited, 2, "case-distinct Spectre parameters VDD and vdd");
}

#[test]
fn mixed_spectre_subcircuit_temperatures_bind_expressions_and_resistors() {
    let deck = "simulator lang=spectre
parameters bias=1
drive (out 0) vsource dc=max(bias,0)
simulator lang=spice
.options temp=125
.subckt cell a b tj=27
.options temp={tj}
V1 a 0 {temper}
I2 0 b 1m
R2 b 0 R=1k tc1=.01 dtemp=0
.ends
X1 a1 b1 cell tj=50
X2 a2 b2 cell tj=77
.op";
    // With a native cell header and no max(), only R= needs CLI replay.
    let native_cell = deck
        .replace("max(bias,0)", "bias")
        .replace(
            ".subckt cell a b tj=27",
            "simulator lang=spectre\nsubckt cell (a b) tj=27\nsimulator lang=spice",
        )
        .replace(
            ".ends",
            "simulator lang=spectre\nends\nsimulator lang=spice",
        );
    for text in [
        deck.to_owned(),
        native_cell,
        deck.replace(".options temp={tj}", ".temp {tj}"),
    ] {
        let solve = |threads| {
            success(run(
                "dc",
                &text,
                &["--probe", "v(a1),v(b1),v(a2),v(b2)", "--threads", threads],
            ))
        };
        let serial = solve("1");
        assert_eq!(serial, "v(a1),v(b1),v(a2),v(b2)\n50,1.23,77,1.5\n");
        assert_eq!(serial, solve("4"));
    }
}

#[test]
fn mixed_spectre_temperature_include_binds_in_the_calling_cell() {
    let dir = crate::test_dir::create("spectre-cell-temp");
    let file = dir.join("setting.inc");
    fs::write(&file, ".option temp={tj}").unwrap();
    let deck = format!(
        "simulator lang=spectre
setup options temp=125
subckt cell (a) tj=27
simulator lang=spice
.if tj > 27
.include \"{}\"
.endif
simulator lang=spectre
drive (a 0) vsource dc=max(temper,0)
ends
x1 (a1) cell tj=50
x2 (a2) cell",
        file.display()
    );
    let csv = success(run("dc", &deck, &["--probe", "v(a1),v(a2)"]));
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(csv, "v(a1),v(a2)\n50,125\n");
}

fn temperature_dc(deck: &str, probes: &str) -> String {
    let solve = |threads| success(run("dc", deck, &["--probe", probes, "--threads", threads]));
    let serial = solve("1");
    assert_eq!(serial, solve("4"), "{deck}");
    serial
}

#[test]
fn mixed_temper_sweep_reselects_temp_guards() {
    let deck = "simulator lang=spectre
setup options temp=42
simulator lang=spice
.if temp > 50
.param hot=1
.else
.param hot=0
.endif
simulator lang=spectre
drive (out 0) vsource dc=max(hot,0)
amb (t 0) vsource dc=temp
simulator lang=spice
.step param temper list 35 65
.op";
    for text in [
        deck,
        &deck.replace("max(hot,0)", "hot"),
        &deck.replace(".param hot=1", ".options temp=7\n.param hot=1"),
    ] {
        assert_eq!(
            temperature_dc(text, "v(out),v(t)"),
            "temper,v(out),v(t)\n35,0,35\n65,1,65\n"
        );
    }
    // The swept alias cannot select a declaration that disables that alias.
    for name in ["temper", "temp"] {
        let cycle = deck.replace(".param hot=1", &format!(".param hot=1 {name}=7"));
        assert_dc_error(&cycle, 5, &format!("conditional {name} declaration"));
    }
    // An explicit temp sweep still overrides a selected temp declaration.
    let explicit = deck
        .replace("param temper list", "param temp list")
        .replace(".param hot=1", ".param hot=1 temp=7");
    assert_eq!(
        temperature_dc(&explicit, "v(out),v(t)"),
        "temp,v(out),v(t)\n35,0,35\n65,1,65\n"
    );
}

#[test]
fn mixed_temper_expression_uses_ambient_with_authored_temp() {
    let deck = "simulator lang=spectre
setup options temp=125
parameters temp=7
load (0 b) isource dc=1m
simulator lang=spice
R1 b 0 {1k*(1+.01*(temper-27))}
.op";
    let guarded = deck
        .replace("R1 b", ".if temper > 100\nR1 b")
        .replace(".op", ".else\nR2 b 0 2k\n.endif\n.op");
    // Select the option during replay, after the initial defaults were bound.
    let selected = guarded
        .replace("setup options temp=125\n", "")
        .replace(".if temper", ".if 1\n.options temp=125\n.endif\n.if temper");
    for text in [deck, &guarded, &selected] {
        assert_eq!(temperature_dc(text, "v(b)"), "v(b)\n1.98\n", "{text}");
        // Make replay evaluate temper itself, as well as the SPICE resistor.
        let replay = text.replace("load (", "sense (a 0) vsource dc=max(temper,0)\nload (");
        assert_eq!(
            temperature_dc(&replay, "v(a),v(b)"),
            "v(a),v(b)\n125,1.98\n"
        );
    }
    let default = deck.replace("setup options temp=125\n", "");
    assert_eq!(temperature_dc(&default, "v(b)"), "v(b)\n1\n");
    let replay = default.replace("dc=1m", "dc=max(1m,0)");
    assert_eq!(temperature_dc(&replay, "v(b)"), "v(b)\n1\n");
}

#[test]
fn mixed_temper_sweep_preserves_a_declared_temp() {
    let deck = "simulator lang=spectre
setup options temp=42
parameters temp=7
sense (t 0) vsource dc=temp
load (0 b) isource dc=1m
simulator lang=spice
V1 a 0 {temper}
R1 b 0 1k tc1=.01
.step param temper list 27 125
.op";
    let replay = deck.replace("dc=temp", "dc=max(temp,0)");
    let guarded = replay
        .replace("V1 a", ".if temp == 7\nV1 a")
        .replace("R1 b", ".else\nV1 a 0 0\n.endif\nR1 b");
    for text in [deck, &replay, &guarded] {
        assert_eq!(
            temperature_dc(text, "v(t),v(a),v(b)"),
            "temper,v(t),v(a),v(b)\n27,7,27,1\n125,7,125,1.98\n",
            "{text}"
        );
    }
}

#[test]
fn spectre_declared_temp_does_not_set_the_device_temperature() {
    let deck = "simulator lang=spectre
setup options temp=125
parameters temp=7
load (0 b) isource dc=1m
simulator lang=spice
R1 b 0 R=1k tc1=.01
.op";
    assert_eq!(temperature_dc(deck, "v(b)"), "v(b)\n1.98\n");
    // max() forces full hierarchy replay. An option is allowed to read
    // an authored parameter even when both use the same name.
    for (settings, expected) in [
        ("setup options temp=125\nparameters temp=7", "7,1.98"),
        ("parameters temp=7\nsetup options temp=125", "7,1.98"),
        ("parameters temp=50\nsetup options temp=temp", "50,1.23"),
        (
            "simulator lang=spice\n.if 1\n.param temp=7\n.endif\nsimulator lang=spectre\nsetup options temp=125",
            "7,1.98",
        ),
        ("parameters temp=7", "7,1"),
    ] {
        let text = deck.replace(
            "setup options temp=125\nparameters temp=7",
            &format!("{settings}\nsense (t 0) vsource dc=max(temp,0)"),
        );
        assert_eq!(
            temperature_dc(&text, "v(t),v(b)"),
            format!("v(t),v(b)\n{expected}\n"),
            "{settings}"
        );
    }
}

#[test]
fn mixed_temperature_alias_follows_guards_and_replayed_includes() {
    let dir = crate::test_dir::create("spectre-temper");
    fs::write(dir.join("setting.scs"), "parameters temper=50").unwrap();
    let include = format!(
        "simulator lang=spectre\ninclude \"{}\"\nsimulator lang=spice",
        dir.join("setting.scs").display()
    );
    for declaration in [".param temper=50", &include] {
        let deck = format!(
            "simulator lang=spectre
setup options temp=42
simulator lang=spice
.if temp > 40
{declaration}
.endif
simulator lang=spectre
drive (out 0) vsource dc=max(temper,0)
amb (t 0) vsource dc=temp"
        );
        let read = |s: &str| success(run("dc", s, &["--probe", "v(out),v(t)"]));
        assert_eq!(read(&deck), "v(out),v(t)\n50,42\n");
        assert_eq!(
            read(&deck.replace("temp=42", "temp=35")),
            "v(out),v(t)\n35,35\n"
        );
        let sweep = format!("{deck}\ncorners sweep param=temp values=[27 77] {{\n op1 dc\n}}");
        assert_eq!(read(&sweep), "temp,v(out),v(t)\n27,27,27\n77,50,77\n");
        let reverse = format!("{deck}\nsimulator lang=spice\n.step param temper list 35 65\n.op");
        assert_eq!(read(&reverse), "temper,v(out),v(t)\n35,35,42\n65,65,42\n");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn spectre_temperature_sweep_preserves_a_declared_temper() {
    let circuit = "simulator lang=spectre
parameters temper=50
setup options temp=42
load (0 r) isource dc=1m
sense (r 0) resistor r=1k tc1=.01
amb (t 0) vsource dc=temp";
    for (sweep, expected) in [
        (
            "corners sweep param=temp values=[27 77] {\n op1 dc\n}",
            "temp,v(out),v(t),v(r)\n27,50,27,1\n77,50,77,1.5\n",
        ),
        (
            "simulator lang=spice\n.temp 27 77\n.op",
            "temp,v(out),v(t),v(r)\n27,50,27,1\n77,50,77,1.5\n",
        ),
        (
            "simulator lang=spice\n.temp 27 77\n.step param temper list 5 10\n.op",
            "temp,temper,v(out),v(t),v(r)\n27,5,5,27,1\n27,10,10,27,1\n77,5,5,77,1.5\n77,10,10,77,1.5\n",
        ),
    ] {
        // Check native lowering, hierarchy specialization and guard selection.
        for source in [
            "drive (out 0) vsource dc=temper",
            "drive (out 0) vsource dc=max(temper,0)",
            "if (temper < 60) { drive (out 0) vsource dc=temper }\nelse { drive (out 0) vsource dc=0 }",
        ] {
            let deck = format!("{circuit}\n{source}\n{sweep}");
            assert_eq!(
                success(run("dc", &deck, &["--probe", "v(out),v(t),v(r)"])),
                expected
            );
        }
    }
}

#[test]
fn inner_steps_may_read_a_spectre_temper_during_a_temp_sweep() {
    let circuit = "simulator lang=spectre
parameters temper=50 x=1
simulator lang=spice
V1 out 0 {temper}
V2 t 0 {temp}";
    for (axes, expected) in [
        (".step param x list {temper}\nsimulator lang=spectre\ns sweep param=temp values=[27 77] {\nop1 dc\n}",
         "temp,x,v(out),v(t)\n27,50,50,27\n77,50,50,77\n"),
        (".step temp list 27 77\n.step param x list 1\n.op",
         "temp,x,v(out),v(t)\n27,1,50,27\n77,1,50,77\n"),
    ] {
        let deck = format!("{circuit}\n{axes}");
        assert_eq!(success(run("dc", &deck, &["--probe", "v(out),v(t)"])), expected);
    }
}

#[test]
fn sweep_temperature_rebinds_temper_aliases() {
    let deck = "simulator lang=spectre
parameters ambient=temper
setup options temp=45
drive (out 0) vsource dc=ambient
corners sweep param=temp values=[-40 45 85] {
 op1 dc
}";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "temp,v(out)\n-40,-40\n45,45\n85,85\n"
    );
}

#[test]
fn issue_1387_structural_if_uses_final_unconditional_defaults() {
    for (early, guard, late) in [
        ("", "temp > 40", "opt options temp=50"),
        ("", "temper > 40", "opt options temp=50"),
        ("parameters hot=(temp>40)?1:0", "hot", "opt options temp=50"),
        ("parameters k=1", "k > 1.5", "parameters k=2"),
        ("", "k > 1.5", "parameters k=2"),
        (
            "parameters k=1\nif (1) { parameters k=2 }",
            "k > 1.5",
            "if (0) { parameters k=0 }\nsubckt cell (a b)\nparameters k=0\nends",
        ),
    ] {
        let deck = format!(
            "simulator lang=spectre
{early}
v1 (in 0) vsource dc=1
r1 (in out) resistor r=1k
if ({guard}) {{
  r2 (out 0) resistor r=3k
}} else {{
  r2 (out 0) resistor r=1k
}}
{late}
op1 dc"
        );
        let probe = ["--probe", "v(out)"];
        assert_eq!(
            deterministic("dc", &deck, &probe),
            "v(out)\n0.75\n",
            "{deck}"
        );
    }
}

#[test]
fn structural_if_tracks_operating_temperature() {
    let branch = "if (temper > 100) { drive (out 0) vsource dc=5 }
else { drive (out 0) vsource dc=2 }";
    let probe = ["--probe", "v(out)"];
    let dc = |body: &str| deterministic("dc", &format!("simulator lang=spectre\n{body}"), &probe);
    assert_eq!(
        dc(&format!(
            "setup options temp=125\n{branch}
s sweep param=temp values=[27 125 100] {{
 op1 dc
}}"
        )),
        "temp,v(out)\n27,2\n125,5\n100,2\n"
    );
    assert_eq!(
        dc(&format!(
            "{branch}\nop1 dc
hot alter param=temp value=125
cold alter param=temp value=27"
        )),
        "alter,v(out)\n0,2\n1,5\n2,2\n"
    );
    assert_eq!(
        dc(&format!(
            "if (temper < 30) {{ load (out 0) resistor r=1k }}
setup options temp=125
{branch}\nop1 dc"
        )),
        "v(out)\n5\n"
    );
}

#[test]
fn structural_list_coordinates_keep_alias_values_from_their_prefix() {
    for (prefix, expected) in [
        ("", "y,z,v(out)\n2,0,2\n2,1,2\n12,0,112\n12,1,112\n"),
        (
            ".step param x list 0\n",
            "x,y,z,v(out)\n0,2,0,2\n0,2,1,2\n0,12,0,112\n0,12,1,112\n",
        ),
    ] {
        let deck = format!(
            "simulator lang=spectre
parameters x=0 y=0 z=0
if (z) {{ parameters gain=20 }}
else {{ parameters gain=2 }}
if (y > 10) {{ drive (out 0) vsource dc=100+y }}
else {{ drive (out 0) vsource dc=y }}
simulator lang=spice
{prefix}.step param y list {{gain}} {{gain+10}}
.step param z list 0 1"
        );
        let csv = deterministic("dc", &deck, &["--probe", "v(out)"]);
        assert_eq!(csv, expected);
    }
}

#[test]
fn structural_source_and_dependent_lists_agree_across_threads() {
    let deck = "simulator lang=spectre
parameters vdd=3 y=0
Vdd (rail 0) vsource dc=5
if (vdd > 2 && y > 1) { drive (out 0) vsource dc=vdd+y }
else { drive (out 0) vsource dc=y }
simulator lang=spice
.step Vdd list 0.8 1
.step param x list 0 1
.step param y list {x} {x+1}";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(out)"]),
        "vdd,x,y,v(out)\n0.8,0,0,0\n0.8,0,1,1\n0.8,1,1,1\n0.8,1,2,5\n1,0,0,0\n1,0,1,1\n1,1,1,1\n1,1,2,5\n"
    );
}

#[test]
fn structural_if_rebinds_derived_parameters_for_each_sweep_row() {
    let deck = r#"simulator lang=spectre
parameters pick=0 mode=pick*2
if (mode == 2) {
  drive (out 0) vsource dc=10+pick
} else if (mode == 0) {
  drive (out 0) vsource dc=3
} else {
  if (mode < 0) { include "not-selected.scs" }
  drive (out 0) vsource dc=20+pick
}
load (out 0) resistor r=1k
s sweep param=pick values=[1 0 2 1 3] {
 op1 dc
}"#;
    let probe = ["--probe", "v(out)"];
    assert_eq!(
        deterministic("dc", deck, &probe),
        "pick,v(out)\n1,11\n0,3\n2,22\n1,11\n3,23\n"
    );
    let local = "simulator lang=spectre
parameters pick=0
subckt cell (y) choice=0
 if (choice) { drive (y 0) vsource dc=5 } else { drive (y 0) vsource dc=2 }
ends
dut (out) cell choice=pick
s sweep param=pick start=0 stop=1 step=1 {
 op1 dc
}";
    assert_eq!(
        deterministic("dc", local, &probe),
        "pick,v(out)\n0,2\n1,5\n"
    );
}

#[test]
fn structural_sweep_selects_the_sampled_circuit_for_each_trial() {
    let circuit = MATCH_DIVIDER.replace(
        "bias (rail 0) vsource dc=4",
        "parameters pick=0
if (pick) { bias (rail 0) vsource dc=4 }
else { bias (rail 0) vsource dc=2 }",
    );
    let swept = format!("{circuit}\ns sweep param=pick values=[0 1 0] {{\nop1 dc\n}}");
    for command in ["dcmatch", "mc"] {
        let report = |deck: &str| {
            if command == "mc" {
                mc(deck, "v(out)", "mismatch", "2", "2")
            } else {
                success(run(command, deck, &["--probe", "v(out)"]))
            }
        };
        let mut expected = Vec::new();
        for pick in [0, 1, 0] {
            let manual = report(&circuit.replace("pick=0", &format!("pick={pick}")));
            expected.extend(manual.lines().skip(1).map(|line| format!("{pick},{line}")));
        }
        assert_eq!(report(&swept).lines().skip(1).collect::<Vec<_>>(), expected);
    }
}

#[test]
fn specialized_native_calls_preserve_nested_m_and_declared_m() {
    let deck = "simulator lang=spectre
parameters copies=1
subckt leaf (p) m=1
 if (m == 2) { load (p 0) resistor r=m*1k }
ends
subckt unit (p)
 inner (p) leaf m=2
ends
subckt group (p)
 part (p) unit m=3
ends
drive (out 0) vsource dc=1
dut (out) group m=copies
s sweep param=copies values=[1 2] {
 op1 dc
}";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "i(drive)"]),
        "copies,i(drive)\n1,-0.0015\n2,-0.003\n"
    );
}

#[test]
fn structural_if_reselects_for_alters_and_their_sweep_rows() {
    let deck = "simulator lang=spectre
parameters pick=0 offset=0 mode=pick+offset
if (mode == 1) { drive (out 0) vsource dc=10 }
else { drive (out 0) vsource dc=20 }
s sweep param=pick values=[0 1] {
 op1 dc
}
flip alter param=offset value=1
restore altergroup {
 parameters offset=0
}";
    assert_eq!(
        deterministic("dc", deck, &["--probe", "v(out)"]),
        "alter,pick,v(out)\n0,0,20\n0,1,10\n1,0,10\n1,1,20\n2,0,20\n2,1,10\n"
    );
    let mixed = deck.replace(
        "s sweep param=pick values=[0 1] {\n op1 dc\n}",
        "simulator lang=spice\n.step param pick list 0 1\nsimulator lang=spectre\nop1 dc",
    );
    let result = run("dc", &mixed, &["--probe", "v(out)"]);
    assert!(!result.status.success() && result.stdout.is_empty());
    assert!(String::from_utf8_lossy(&result.stderr).contains(".step with structural if"));
}

#[test]
fn structural_if_reselects_without_a_sweep_and_rejects_changing_alter_plans() {
    let deck = "simulator lang=spectre
parameters pick=0
if (pick) { drive (out 0) vsource dc=3 }
else { drive (out 0) vsource dc=2 }
a dc
change alter param=pick value=1
b dc";
    let probe = ["--probe", "v(out)"];
    assert_eq!(
        deterministic("dc", deck, &probe),
        "alter,v(out)\n0,2\n1,3\n"
    );
    let changed = format!("{deck}\nif (pick) {{ reset alter param=pick value=0 }}");
    let result = run("dc", &changed, &probe);
    assert!(!result.status.success() && result.stdout.is_empty());
    assert!(String::from_utf8_lossy(&result.stderr).contains("alter schedule"));
}

#[test]
fn process_draw_follows_aliases_and_renamed_formals() {
    let direct = "simulator lang=spectre
parameters r=1k
statistics { process { vary r dist=gauss std=5 percent=yes } mismatch { vary r dist=gauss std=2 percent=yes } }
subckt arm (p n) r=100
load (p n) resistor r=r
ends
subckt upper (p n) pass=100
leg (p n) arm r=r
ends
drive (in 0) vsource dc=1
top (in out) upper pass=r
bottom (out 0) arm r=r";
    let alias = direct
        .replace("parameters r=1k", "parameters unit=r r=1k")
        .replace("leg (p n) arm r=r", "leg (p n) arm r=unit");
    let nested = alias
        .replace("pass=r", "pass=unit")
        .replace("pass=100", "pass=100\nparameters unit=next next=pass");
    // A fresh nominal shadows the outer alias. A compound expression, even
    // one with an identity operation, also receives the destination's draw.
    let shadowed = nested.replace("next=pass", "next=2k");
    let literal = direct.replace("leg (p n) arm r=r", "leg (p n) arm r=2k");
    let compound = nested.replace("next=pass", "next=pass+0");
    let arithmetic = direct.replace("leg (p n) arm r=r", "leg (p n) arm r=r+0");
    for mode in ["process", "mismatch", "all"] {
        let run = |deck, threads| mc(deck, "v(out)", mode, "2", threads);
        let reference = run(direct, "1");
        for deck in [&alias, &nested] {
            assert_eq!(run(deck, "1"), reference);
            assert_eq!(run(deck, "20"), reference);
        }
        assert_eq!(run(&shadowed, "20"), run(&literal, "1"));
        assert_eq!(run(&compound, "20"), run(&arithmetic, "1"));
        if mode == "process" {
            assert_eq!(samples(&reference), [0.5, 0.5]);
            assert_ne!(run(&compound, "1"), reference);
        } else {
            assert!(samples(&reference).iter().any(|&v| v != 0.5));
        }
    }
}

#[test]
fn device_sweeps_and_alters_accept_positional_and_mixed_headers() {
    let args = ["--probe", "v(out)"];
    let mut reference = None;
    for pins in ["(in out)", "in out"] {
        let base = format!(
            "simulator lang=spectre
drive in 0 vsource dc=1 mag=1
R1 {pins} resistor r=1k"
        );
        let divider = format!("{base}\nR2 out 0 resistor r=1k");
        assert_eq!(success(run("dc", &divider, &args)), "v(out)\n0.5\n");
        for change in [
            "step alter dev=R1 param=r value=3k",
            "step altergroup {\nR1 in out resistor r=3k\n}",
            "step altergroup {\nR1 (in,out) resistor r=3k\n}",
        ] {
            let deck = format!("{divider}\nbefore dc\n{change}\nafter dc");
            assert_eq!(
                success(run("dc", &deck, &args)),
                "alter,v(out)\n0,0.5\n1,0.25\n"
            );
        }
        let deck = format!(
            "{base}
C1 out 0 capacitor c=100n
sw sweep dev=R1 param=r values=[1k 10k] {{
response ac freq=1k
}}"
        );
        let csv = success(run("ac", &deck, &args));
        assert_eq!(csv.lines().count(), 3);
        for (row, r) in csv.lines().skip(1).zip([1000, 10000]) {
            let manual = format!("simulator lang=spectre\ndrive (in 0) vsource mag=1\nR1 (in out) resistor r={r}\nC1 (out 0) capacitor c=100n\nresponse ac freq=1k");
            let expected = success(run("ac", &manual, &args));
            assert_eq!(row, format!("{r},{}", expected.lines().nth(1).unwrap()));
        }
        assert_eq!(&csv, reference.get_or_insert_with(|| csv.clone()));
    }
}

#[test]
fn alter_epochs_distinguish_keyword_terminals_and_forward_masters() {
    for node in ["dc", "tran", "ac", "noise"] {
        for master in ["resistor", "leg", "pz"] {
            let cell = if master == "resistor" {
                String::new()
            } else {
                format!("subckt {master} (a b)\nparameters r=2k\ninner (a b) resistor r=r\nends {master}")
            };
            let base = format!(
                "simulator lang=spectre
source {node} 0 vsource dc=1
R1 {node} out {master} r=1k
R2 out 0 resistor r=1k
{cell}"
            );
            let deck = format!("{base}\nbefore dc\nstep alter dev=R1 param=r value=3k\nafter dc");
            assert_eq!(
                success(run("dc", &deck, &["--probe", "v(out)"])),
                "alter,v(out)\n0,0.5\n1,0.25\n"
            );
            let sweep = format!("{base}\ns sweep dev=R1 param=r values=[1k 3k] {{\nop1 dc\n}}");
            assert_eq!(
                success(run("dc", &sweep, &["--probe", "v(out)"])),
                "r1_r,v(out)\n1000,0.5\n3000,0.25\n"
            );
        }
    }
}

#[test]
fn positional_targets_require_same_connectivity_master_and_top_level() {
    let base = "simulator lang=spectre
drive in 0 vsource dc=1
R10 in out resistor r=1k
subckt leg (a b)
R1 a b resistor r=1k
ends leg
run dc";
    for (change, line, error) in [
        ("a altergroup {\nR10 out in resistor r=1k\n}", 9, "topology"),
        (
            "a altergroup {\nR10 in out capacitor c=1n\n}",
            9,
            "topology",
        ),
        (
            "a altergroup {\nrun out 0 noise start=1 stop=10\n}",
            9,
            "analyses",
        ),
        ("a alter dev=R1 param=r value=1k", 8, "unknown top-level"),
        ("a alter dev=run param=r value=1k", 8, "unknown top-level"),
        (
            "s sweep dev=R1 param=r values=[1k] {\nop1 dc\n}",
            8,
            "unknown sweep device",
        ),
        (
            "s sweep dev=run param=r values=[1k] {\nop1 dc\n}",
            8,
            "unknown sweep device",
        ),
    ] {
        assert_dc_error(&format!("{base}\n{change}"), line, error);
    }
}

#[test]
fn declared_ac_master_and_ac_analysis_coexist_in_alter_epochs() {
    let deck = "simulator lang=spectre
drive (in 0) vsource mag=1
R1 in out ac r=1k
subckt ac (a b)
parameters r=1k
inner (a b) resistor r=r
ends ac
R2 out 0 resistor r=1k
before ac freq=1k
step altergroup {
R1 (in out) ac r=3k
}
after ac freq=1k";
    let response = |threads| {
        success(run(
            "ac",
            deck,
            &["--probe", "v(out)", "--threads", threads],
        ))
    };
    let csv = response("1");
    assert_eq!(csv, response("20"));
    assert_eq!(
        csv.lines().skip(1).collect::<Vec<_>>(),
        ["0,1000,0.5,0,0.5,0", "1,1000,0.25,0,0.25,0"]
    );
}

#[test]
fn xf_selects_its_own_sweep_and_ignores_unrelated_dc_rows() {
    let base = "simulator lang=spectre
parameters load=1k
Vin (in 0) vsource dc=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=load";
    let xf = "transfer (out 0) xf freq=1k";
    let scan = "scan sweep param=load values=[2k 3k] {";
    let nominal = success(run("xf", &format!("{base}\n{xf}"), &[]));
    assert_eq!(
        success(run("xf", &format!("{base}\n{scan}\nop1 dc\n}}\n{xf}"), &[])),
        nominal
    );
    let swept = success(run("xf", &format!("{base}\n{scan}\n{xf}\n}}"), &[]));
    assert!(swept.starts_with("load,frequency_hz,"));
    assert_eq!(swept.lines().count(), 3);
    assert!(swept.lines().nth(1).unwrap().starts_with("2000,1000,"));
    assert!(swept.lines().nth(2).unwrap().starts_with("3000,1000,"));
}

#[test]
fn spectre_sweep_and_paramset_use_operating_temperature() {
    for options in [
        "setup options temp=ambient tnom=40",
        "simulator lang=spice\n.option temp={ambient}\nsimulator lang=spectre",
        "simulator lang=spice\n.temp 65\nsimulator lang=spectre",
    ] {
        for scan in [
            "scan sweep param=bias values=[temper next]",
            "scan sweep param=bias start=temper stop=next step=1",
            "points paramset {\nbias\ntemper\nnext\n}\nscan sweep paramset=points",
        ] {
            let deck = format!(
                "simulator lang=spectre
parameters bias=1 ambient=65 next=temper+1
V1 (x 0) vsource dc=bias
{scan} {{
op1 dc
}}
{options}"
            );
            let expected = if scan.starts_with("points") {
                "points,bias,v(x)\n0,65,65\n1,66,66\n"
            } else {
                "bias,v(x)\n65,65\n66,66\n"
            };
            assert_eq!(success(run("dc", &deck, &["--probe", "v(x)"])), expected);
        }
    }
}

#[test]
fn spice_scale_applies_to_spectre_mos_charge_and_keeps_model_parameters_unscaled() {
    // DC channel current alone would not expose a missing scale on both W and L.
    let deck = "simulator lang=spectre
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1 mag=1
subckt unit (d g) width=2
fet (d g 0 0) local w=width l=1
model local mos1 type=n vto=0.4 kp=200u cox=1 cgso=1m
ends
cell (d g) unit
simulator lang=spice
.options scale=1u
.ac lin 1 1meg 1meg";
    let reference = deck
        .replace("width=2", "width=2u")
        .replace("l=1\n", "l=1u\n")
        .replace(".options scale=1u", "");
    for (cmd, probe) in [("ac", "i(vg)"), ("dc", "i(vd)")] {
        let args = ["--probe", probe];
        assert_eq!(
            success(run(cmd, deck, &args)),
            success(run(cmd, &reference, &args))
        );
    }
    let bad = run(
        "dc",
        &deck.replace("scale=1u", "scale=-1"),
        &["--probe", "i(vd)"],
    );
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("scale"));
}

#[test]
fn tran_checks_annotation_without_changing_samples() {
    let deck = "simulator lang=spectre
V1 (in 0) vsource type=sine ampl=0.1 freq=1M
R1 (in out) resistor r=1k
C1 (out 0) capacitor c=1p
t1 tran step=1n stop=10n";
    let sim = |text: &str| run("sim", text, &["--probe", "v(out)"]);
    let reference = success(sim(deck));
    for mode in ["status", "no", "sweep", "steps", "iters", "detailed"] {
        assert_eq!(success(sim(&format!("{deck} annotate={mode}"))), reference);
    }
    let bad = sim(&format!("{deck} annotate=bogus"));
    assert_eq!(bad.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&bad.stderr).contains(":5: invalid annotate=bogus"));
}

#[test]
fn bsource_current_probes_follow_renamed_voltage_sources() {
    for options in [
        "mag=1",
        "pacmag=1",
        "type=sine ampl=1m freq=1k",
        "type=pulse val0=0 val1=1 period=1u width=0.5u",
    ] {
        let deck = format!(
            "simulator lang=spectre
drive (0 a) isource dc=1m
b1 (b 0) bsource v=i(sense)*1k
v__sense (other 0) vsource dc=0
sense (a 0) vsource dc=0 {options}
simulator lang=spice
B2 0 c I={{i(sense)}}
R2 c 0 1k"
        );
        let csv = success(run("dc", &deck, &["--probe", "v(b),v(c)"]));
        assert_eq!(csv, "v(b),v(c)\n1,1\n", "{options}");
    }
    let deck = "simulator lang=spectre
subckt cell (out)
sense (a 0) vsource dc=0 mag=1
r (a 0) resistor r=1k
b (0 out) bsource i=i(sense)
ends cell
x1 (out) cell
load (out 0) resistor r=1k
test ac freq=1k";
    let ac = |text: &str| success(run("ac", text, &["--probe", "v(out)"]));
    assert_eq!(ac(deck), ac(&deck.replace("sense", "vsense")));
}

#[test]
fn bsource_functions_evaluate_probes_for_voltage_and_current() {
    for (law, expected) in [
        ("max(v(in), 1)", 1.),
        ("min(v(in), 0.5)", 0.5),
        ("min(v(a), v(b))", 0.25),
        ("abs(v(in)-1)", 0.25),
        ("tanh(v(in)*5)", 3.75_f64.tanh()),
        ("pow(v(in), 2)", 0.5625),
        ("max(abs(v(in)-1), min(v(a, b), v(in)))", 0.75),
        ("min(2, 1) + MAX (V (in), 0.5) + pow(2, 2)", 5.75),
    ] {
        let deck = format!(
            "simulator lang=spectre
vin (in 0) vsource dc=0.75
va (a 0) vsource dc=1.5
vb (b 0) vsource dc=0.25
b1 (out 0) bsource v={law}
b2 (0 load) bsource i={law}
r (load 0) resistor r=1"
        );
        for probe in ["v(out)", "v(load)"] {
            let csv = success(run("dc", &deck, &["--probe", probe]));
            let value = csv.lines().nth(1).unwrap().parse::<f64>().unwrap();
            assert!((value - expected).abs() < 1e-12, "{law}: {csv}");
        }
    }
}

#[test]
fn bsource_probes_survive_sampling_and_parameter_sweeps() {
    // The resistor forces scalar binding even when the behavioral law is deferred.
    let deck = "simulator lang=spectre
parameters gain=2
V1 (1 0) vsource dc=0.5
R1 (1 0) resistor r=max(1, 2)
b1 (out 0) bsource v={max(v(1)*gain*1M, -I(V1)*1M)}
s sweep param=gain values=[0 1] {
run dc
}";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "gain,v(out)\n0,250000\n1,500000\n"
    );
}

#[test]
fn bsource_functions_keep_syntax_and_scalar_diagnostics() {
    for (card, error) in [
        (
            "b1 (out 0) bsource v=max(v(in), )",
            "expected expression near \")\"",
        ),
        (
            "b1 (out 0) bsource i=min(v(in), 1meg)",
            "unsupported Spectre scale factor meg",
        ),
        (
            "bsource (out 0) vsource dc=max(v(in), 1)",
            "expected constant expression",
        ),
    ] {
        assert_dc_error(
            &format!("simulator lang=spectre\nvin (in 0) vsource dc=1\n{card}"),
            3,
            error,
        );
    }
}

#[test]
fn binary_functions_bind_parameters_and_preserve_nested_coefficient_commas() {
    let deck = "simulator lang=spectre
parameters x=2 p=pow(2,3)
subckt amp (a) gain=1
out (a 0) vsource dc=pow(gain, 2)+min(x,3)
ends amp
X1 (n) amp gain=pow(2,x)
V1 (in 0) vsource dc=p
stage (out 0 in 0) svcvs numer=[pow(2, 3), pow(x, max(2, 3))] denom=[2,1] gainfactor=1
R1 (out 0) resistor r=1k
simulator lang=spice
.step param x list 2 3";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(n)"])),
        "x,v(n)\n2,18\n3,67\n"
    );
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "x,v(out)\n2,32\n3,32\n"
    );
    let ac = deck
        .replace("dc=p\n", "dc=p mag=1\n")
        .replace(".step param x list 2 3", ".ac lin 1 10 10");
    let reference = ac.replace("pow(2, 3), pow(x, max(2, 3))", "8 8");
    let args = ["--probe", "v(out)"];
    assert_eq!(
        success(run("ac", &ac, &args)),
        success(run("ac", &reference, &args))
    );
    let bad = run("dc", &deck.replace("pow(2,3)", "pow(2,3,4)"), &args);
    assert!(!bad.status.success());
}

#[test]
fn parameter_cutoff_matches_literal_for_jointly_truncated_gaussians() {
    // Eight simultaneous cutoffs make the first acceptable vector for this
    // seed fall beyond the expression-dependent elaboration retry budget.
    let deck = "simulator lang=spectre
parameters a=0 b=0 c=0 d=0 e=0 f=0 g=0 h=0 limit=0.5
statistics {
  process {
    vary a dist=gauss std=1 vary b dist=gauss std=1
    vary c dist=gauss std=1 vary d dist=gauss std=1
    vary e dist=gauss std=1 vary f dist=gauss std=1
    vary g dist=gauss std=1 vary h dist=gauss std=1
  }
  correlate param=[a b c d e f g h] cc=0.1
  truncate tr=limit
}
Source (out 0) vsource dc=a";
    let literal = deck.replace("tr=limit", "tr=0.5");
    let csv = mc(deck, "v(out)", "process", "4", "2");
    assert_eq!(csv, mc(&literal, "v(out)", "process", "4", "1"));
    let derived = deck.replace("limit=0.5", "limit=base/2 base=1");
    assert_eq!(csv, mc(&derived, "v(out)", "process", "4", "2"));
    // The cutoff depends on a varied parameter and must be evaluated
    // during replay. Its value still equals the literal for every draw.
    let late = deck.replace("limit=0.5", "limit=0.5+0*z z=0").replace(
        "process {",
        "process { vary z dist=gauss std=1 truncate tr=-1 } process {",
    );
    assert_eq!(csv, mc(&late, "v(out)", "process", "4", "2"));
    assert!(samples(&csv).iter().all(|x| x.abs() <= 0.5));
}

#[test]
fn process_cutoffs_follow_the_defining_scope_of_each_vector_member() {
    // The first draw happens at the top level, before b's tighter or
    // looser local cutoff is known. Each member must use its own limit.
    let deck = "simulator lang=spectre
parameters a=0 limit=.1
statistics {
  process { vary a dist=gauss std=1 truncate tr=limit }
  process { vary b dist=gauss std=1 truncate tr=limit }
  correlate param=[a b] cc=.1
}
subckt cell (p)
parameters b=0 limit=.5
Source (p 0) vsource dc=b
ends cell
stage (out) cell";
    for (outer, local) in [(".1", ".5"), (".5", ".1")] {
        let scoped = deck
            .replace("a=0 limit=.1", &format!("a=0 limit={outer}"))
            .replace("b=0 limit=.5", &format!("b=0 limit={local}"));
        let literal = scoped
            .replacen("tr=limit", &format!("tr={outer}"), 1)
            .replace("tr=limit", &format!("tr={local}"));
        let csv = mc(&scoped, "v(out)", "process", "8", "2");
        assert_eq!(csv, mc(&literal, "v(out)", "process", "8", "1"));
        assert!(samples(&csv)
            .iter()
            .all(|v| v.abs() <= local.parse().unwrap()));
    }
}

#[test]
fn duplicate_positional_instances_fail_before_model_aliasing() {
    for second in ["q1 in in 0 0 nf", "q1 (in in 0 0) nf"] {
        let deck = format!(
            "simulator lang=spectre
drive (in 0) vsource dc=1
Q1 in in 0 0 nf w=10u l=1u
{second} w=10u l=1u
model nf nmos level=1 vto=.3 kp=1m"
        );
        let output = run("dc", &deck, &["--probe", "i(drive)"]);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(
            err.contains(":4: duplicate Spectre instance q1") && err.contains("first defined at"),
            "{err}"
        );
    }
}

#[test]
fn xf_inherits_spectre_ac_sweeps_and_alter_epochs() {
    let divider = "simulator lang=spectre
parameters rr=2k
v1 (in 0) vsource dc=1 mag=1
r1 (in out) resistor r=1k
r2 (out 0) resistor r=rr";
    let ac = "a1 ac start=1k stop=1k lin=1";
    let sweep = format!("{divider}\ns1 sweep param=rr values=[1k 3k] {{\n{ac}\n}}");
    let alter = format!(
        "{}\n{ac}\nal alter param=rr value=3k\na2 ac freq=1k",
        divider.replace("rr=2k", "rr=1k")
    );
    for (deck, axis, values) in [(&sweep, "rr", [1000, 3000]), (&alter, "alter", [0, 1])] {
        for (args, hz) in [
            (&["--probe", "v(out)"][..], 1000),
            (&["--probe", "v(out)", "--start", "2k"], 2000),
        ] {
            let csv = success(run("xf", deck, args));
            assert!(csv.starts_with(&format!("{axis},frequency_hz,")), "{csv}");
            let rows: Vec<_> = csv.lines().skip(1).collect();
            assert_eq!(rows.len(), 2, "{csv}");
            for ((row, value), gain) in rows.iter().zip(values).zip([0.5, 0.75]) {
                assert!(row.starts_with(&format!("{value},{hz},")), "{csv}");
                assert!(row.contains(&format!("\"V/V\",{gain},0,")), "{csv}");
            }
        }
    }

    // A dedicated XF grid takes precedence over an unrelated AC axis.
    let own = format!("{sweep}\ngain (out 0) xf freq=3k");
    let csv = success(run("xf", &own, &[]));
    assert_eq!(csv.lines().count(), 2, "{csv}");
    assert!(csv.contains("\"V/V\",0.666666"), "{csv}");
}

#[test]
fn xf_resolves_relative_paths_even_with_a_literal_dotted_net() {
    let circuit = "simulator lang=spectre
subckt divider (p)
R1 (p mid) resistor r=1k
R2 (mid 0) resistor r=1k
ends divider
drive (in 0) vsource dc=1
stage (in) divider";
    let card = "gain (stage.mid 0) xf freq=1k";
    for extra in [
        "",
        "load (stage.mid 0) resistor r=1k\nother (literal.mid 0) resistor r=1k",
    ] {
        let gain = if extra.is_empty() { 0.5 } else { 1. / 3. };
        let deck = format!("{circuit}\n{extra}\n{card}\ng (stage.mid 0) tf iprobe=drive");
        let tf = success(run("tf", &deck, &[]));
        assert!(tf.contains(&format!("\n{gain},")), "{tf}");
        let expected = success(run("xf", &deck, &["--probe", "v(stage.mid)"]));
        assert!(
            expected.contains(&format!("\"V/V\",{gain},0,")),
            "{expected}"
        );
        assert_eq!(success(run("xf", &deck, &[])), expected);
        let named = deck.replace(card, "gain xf output=v(stage.mid) freq=1k");
        assert_eq!(success(run("xf", &named, &[])), expected);
        if !extra.is_empty() {
            let literal = deck.replace(card, "gain (literal%2emid 0) xf freq=1k");
            let xf = success(run("xf", &literal, &[]));
            assert!(xf.contains("\"V/V\",0,0,"), "{xf}");
        }
    }
    let nested = circuit.replace("stage (in) divider",
        "subckt outer (pin.ref)\nstage (pin.ref) divider\ngain (pin.ref stage.mid) xf freq=1k\nends outer\nx (in) outer");
    let xf = success(run("xf", &nested, &[]));
    assert!(xf.contains("\"V/V\",0.5,0,"), "{xf}");
    let mixed = format!("{circuit}\nsimulator lang=spice\n.xf V(stage.mid) lin 1 1k 1k");
    assert_eq!(success(run("xf", &mixed, &[])), xf);

    // Both pins are paths. Only a dot inside a path component is escaped.
    let differential = format!(
        "{circuit}
stage.b (tap) divider
Rtop (in tap) resistor r=2k
gain (stage.mid stage%2eb.mid) xf freq=1k
g (stage.mid stage%2eb.mid) tf iprobe=drive"
    );
    let xf = success(run("xf", &differential, &[]));
    assert!(xf.contains("\"V/V\",0.25,0,"), "{xf}");
    let tf = success(run("tf", &differential, &[]));
    assert!(tf.contains("\n0.25,"), "{tf}");
}

#[test]
fn mismatch_child_expression_with_process_law_uses_sampled_parent() {
    let deck = "simulator lang=spectre
statistics { process { vary ohms dist=gauss std=5 } mismatch { vary r dist=gauss std=10 } }
subckt load (p) ohms=1k
readout (p 0) vsource dc=ohms
ends load
subckt parent (p q) r=1k
monitor (p 0) vsource dc=2*r
child (q) load ohms=2*r
ends parent
dut (ref out) parent";
    let expected = samples(&mc(deck, "v(ref)", "mismatch", "8", "1"));
    assert!(expected.iter().any(|&v| v != 2000.));
    let child = |mode| samples(&mc(deck, "v(out)", mode, "8", "2"));
    assert_eq!(child("mismatch"), expected);
    // The child's independent, additive process draw still applies exactly once.
    let process = child("process");
    assert!(process.iter().any(|&v| v != 2000.));
    for ((both, p), parent) in child("all").into_iter().zip(process).zip(expected) {
        assert!((both - parent - (p - 2000.)).abs() < 1e-12);
    }
}

#[test]
fn nested_cell_inherits_enclosing_sample_of_process_parameter() {
    let deck = "simulator lang=spectre
statistics { process { vary bias dist=gauss std=0.1 } mismatch { vary dv dist=gauss std=0.02 } }
subckt parent (p q) dv=0
parameters bias=1+dv
subckt child (a)
readout (a 0) vsource dc=bias
ends child
monitor (p 0) vsource dc=bias
inner (q) child
ends parent
one (ref out) parent
two (ref2 out2) parent";
    for mode in ["mismatch", "all", "process"] {
        let get = |probe| samples(&mc(deck, probe, mode, "8", "1"));
        let first = get("v(ref)");
        let second = get("v(ref2)");
        assert_eq!(first == second, mode == "process");
        assert_eq!(get("v(out)"), first, "{mode}");
        assert_eq!(get("v(out2)"), second, "{mode}");
    }
}

#[test]
fn mismatch_child_expression_uses_the_callers_sample() {
    let deck = "simulator lang=spectre
statistics { process { vary r dist=gauss std=5 } mismatch { vary r dist=gauss std=10 percent=yes } }
subckt load (p n) ohms=1k
R2 (p n) resistor r=ohms
ends load
subckt divider (p q) r=1k
parameters twice=2*r
R1 (p q) resistor r=r
lower (q 0) load ohms=2*r
ends divider
Vsupply (in 0) vsource dc=1
dut (in out) divider";
    let alias = deck.replace("ohms=2*r", "ohms=twice");
    let mismatch_only = deck.replace("process { vary r dist=gauss std=5 }", "");
    for mode in ["mismatch", "all", "process"] {
        let csv = mc(deck, "v(out)", mode, "8", "1");
        if mode == "mismatch" {
            assert_eq!(csv, mc(&mismatch_only, "v(out)", mode, "8", "1"));
        }
        for value in samples(&csv) {
            assert!((value - 2. / 3.).abs() < 1e-12, "{mode}: {csv}");
        }
        assert_eq!(csv, mc(&alias, "v(out)", mode, "8", "2"));
        let currents = samples(&mc(deck, "i(vsupply)", mode, "8", "1"));
        assert!(currents.iter().any(|v| *v != currents[0]));
    }
}

#[test]
fn comma_only_statements_report_the_source_line_in_both_languages() {
    for (prefix, line) in [("", 2), ("simulator lang=spice\n", 3)] {
        for command in [",", ", ,"] {
            let src = format!("simulator lang=spectre\n{prefix}{command}\n");
            let output = run("dc", &src, &["--probe", "v(a)"]);
            let message = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(3), "{message}");
            assert!(
                message.contains(&format!(":{line}: expected a statement")),
                "{message}"
            );
        }
    }
}

#[test]
fn mtline_alter_replaces_loss_alias_instead_of_appending_a_second_matrix() {
    for (alias, key, loss) in [("rskin", "rs", "1m"), ("gdloss", "gd", "1p")] {
        for (model, master, target) in [
            ("", "mtline", "dev=wire"),
            ("model cable mtline", "cable", "dev=wire"),
            ("model cable mtline", "cable", "mod=cable"),
        ] {
            let simulate = |old, new| {
                let param = format!("{old}=[{loss}]");
                let (model_loss, instance_loss) = if target == "mod=cable" {
                    (param.as_str(), "")
                } else {
                    ("", param.as_str())
                };
                let src = format!(
                    "simulator lang=spectre
V1 (a 0) vsource mag=1
wire (a b 0 0) {master} len=0.1 l=[250n] c=[100p] {instance_loss}
{model} {model_loss}
R1 (b 0) resistor r=50
before ac freq=1M
change alter {target} param={new} value=0
after ac freq=1M"
                );
                success(run("ac", &src, &["--probe", "v(b)"]))
            };
            let reference = simulate(key, key);
            let rows: Vec<_> = reference
                .lines()
                .skip(1)
                .map(|row| row.split_once(',').unwrap().1)
                .collect();
            assert_eq!(rows.len(), 2);
            assert_ne!(rows[0], rows[1]);
            assert_eq!(simulate(alias, key), reference);
            assert_eq!(simulate(key, alias), reference);
        }
    }
}

#[test]
fn spectre_pow_in_source_and_second_order_filter_matches_literals() {
    let src = "simulator lang=spectre
parameters tau=1m
V1 (a 0) vsource dc=pow(2,3) mag=1
stage (b 0 a 0) svcvs numer=[1] denom=[1 2*tau pow(tau,2)]
R1 (b 0) resistor r=pow(10,3)
response ac freq=100";
    let literal = src
        .replace("pow(2,3)", "8")
        .replace("pow(10,3)", "1k")
        .replace("pow(tau,2)", "1u");
    for command in ["ac", "dc"] {
        let probe = ["--probe", "v(b)"];
        assert_eq!(
            success(run(command, src, &probe)),
            success(run(command, &literal, &probe))
        );
    }
}

#[test]
fn measurements_follow_the_active_language_for_scale_factors() {
    let deck = "simulator lang=spectre
parameters divisor=2
vin (in 0) vsource mag=1
load (in out) resistor r=1k
cap (out 0) capacitor c=1n
scan ac start=1m stop=1MHz dec=1
.meas ac upper find vm(out) at=1M
.MEASURE AC expr FIND VM(OUT) AT={2MHz/divisor}
.measure ac lower find vm(out) at=1m
simulator lang=spice
.meas ac spice find vm(out) at=1M";
    let output = run("ac", deck, &["--probe", "v(out)"]);
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    success(output);
    let value = |name: &str| {
        stderr
            .lines()
            .find_map(|line| line.strip_prefix(&format!("{name} = ")))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert!(
        (value("upper") - 1. / 1f64.hypot(std::f64::consts::TAU)).abs() < 1e-12,
        "{stderr}"
    );
    assert_eq!(value("expr"), value("upper"));
    assert_eq!(value("lower"), 1.);
    assert_eq!(value("spice"), value("lower"));
}

#[test]
fn spice_language_control_measurements_reach_the_dc_sweep() {
    let deck = "simulator lang=spice
.param target=0.5
V1 out 0 0
.control
dc V1 0 1 0.5
meas dc middle find v(out) at={target}
measure dc peak max v(out)
.endc";
    let output = run("dc", deck, &["--probe", "v(out)"]);
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    success(output);
    for (name, expected) in [("middle", 0.5), ("peak", 1.)] {
        let value = stderr
            .lines()
            .find_map(|line| line.strip_prefix(&format!("{name} = ")));
        assert_eq!(
            value.and_then(|v| v.parse::<f64>().ok()),
            Some(expected),
            "{stderr}"
        );
    }
}

#[test]
fn spice_language_control_transient_binds_measurements_per_corner() {
    let deck = "simulator lang=spice
.step param bias list 1 2
V1 out 0 {bias}
.control
tran 1n 4n
MEAS tran high max V(out)
measure tran sample find v(out) at=2n
.endc";
    let output = run("sim", deck, &["--json-out", "-"]);
    let log = String::from_utf8_lossy(&output.stderr).into_owned();
    success(output);
    for name in ["high", "sample"] {
        let values: Vec<f64> = log
            .lines()
            .filter_map(|line| line.strip_prefix(&format!("{name} = ")))
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(values, [1., 2.], "{log}");
    }
}

#[test]
fn spice_language_control_four_and_sp_match_direct_cards() {
    for (command, circuit, card) in [
        ("four", "V1 a 0 sin(0 1 1k)\n.tran 10u 1m", "four 1k v(a)"),
        ("sp", "P1 a 0\nR1 a 0 50", "sp lin 2 1k 2k"),
    ] {
        let base = format!("simulator lang=spice\n{circuit}");
        let control = format!("{base}\n.control\n{card}\n.endc");
        let direct = format!("{base}\n.{card}");
        let result = success(run(command, &control, &[]));
        assert!(result.lines().count() > 1);
        assert_eq!(result, success(run(command, &direct, &[])));
    }
}

#[test]
fn dcmatch_positional_subcircuit_keeps_instance_draws() {
    let deck = "simulator lang=spectre
statistics { mismatch { vary r dist=gauss std=10 } }
subckt leg (p n) r=1k
R1 (p n) resistor r=r
ends leg
bias (in 0) vsource dc=1
x1 in out leg
x2 out 0 leg
spread (out 0) dcmatch";
    let grouped = deck
        .replace("x1 in out", "x1 (in out)")
        .replace("x2 out 0", "x2 (out 0)");
    let output = success(run("dcmatch", deck, &[]));
    assert!(output.contains("x1") && output.contains("x2"), "{output}");
    assert_eq!(output, success(run("dcmatch", &grouped, &[])));
}

#[test]
fn dc_source_values_keep_switch_hysteresis_in_list_order() {
    let sweep = |axis: &str| {
        let deck = format!(
            "simulator lang=spectre
gate (ctrl 0) vsource dc=0
simulator lang=spice
Vrail rail 0 1
Sload rail out ctrl 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
Rload out 0 1k
simulator lang=spectre
s sweep dev=gate param=dc {axis} {{
  operating dc
}}"
        );
        let args = ["--probe", "v(out)", "--threads", "3"];
        let output = success(run("dc", &deck, &args));
        if axis.starts_with("values=") {
            let (circuit, _) = deck.split_once("s sweep").unwrap();
            let direct = format!("{circuit}operating dc dev=gate param=dc {axis}");
            assert_eq!(
                success(run("dc", &direct, &args)),
                output.replacen("gate_dc", "source_value", 1)
            );
        }
        output
            .lines()
            .skip(1)
            .map(|line| {
                let (x, y) = line.split_once(',').unwrap();
                (x.parse::<f64>().unwrap(), y.parse::<f64>().unwrap())
            })
            .collect::<Vec<_>>()
    };
    let descending = sweep("start=1 stop=0 step=-0.25");
    assert!(descending[2].1 > 0.99);
    assert_eq!(sweep("values=[1 0.75 0.5 0.25 0]"), descending);
    let looped = sweep("values=[1 0.5 0.5 0 0.5]");
    assert_eq!(
        looped,
        [
            descending[0],
            descending[2],
            descending[2],
            descending[4],
            (0.5, descending[4].1)
        ]
    );
}

#[test]
fn statistics_compact_and_multiline_syntax_have_identical_draws() {
    let circuit = "subckt cell (x y)
vp (x 0) vsource dc=p
vq (y 0) vsource dc=q
ends
unit (out other) cell";
    let source = |stats: &str| {
        format!("simulator lang=spectre\nparameters p=0 q=0 lim=0.5\n{stats}\n{circuit}")
    };
    let canonical = source(
        "statistics {
        process { vary p dist=gauss std=1 vary q dist=gauss std=1 }
        correlate param=[p q] cc=1
        mismatch { vary p dist=gauss std=1 vary q dist=gauss std=1
                   correlate param=[p q] cc=-1 truncate tr=lim }
        truncate tr=1
    }",
    );
    // Selectors can precede laws. A group cutoff overrides the block cutoff
    // regardless of its position. Commas in expressions are not list separators.
    let compact = source(
        "statistics{correlate cc=min(1, 2) param=[Q,p]} statistics{
        truncate 1
        mismatch{
            truncate tr = (1 / 2)
            correlate cc = -1 param = [ q,
                                       P ]
            vary q std = 1 dist = gauss vary p dist=gauss std=1}
        process{vary q dist=gauss std=1 vary p dist=gauss std=1}}",
    );
    let mut draws = Vec::new();
    for mode in ["process", "mismatch", "all"] {
        let serial = mc(&canonical, "v(out)", mode, "32", "1");
        assert_eq!(serial, mc(&compact, "v(out)", mode, "32", "4"));
        let p = samples(&serial);
        let q = samples(&mc(&compact, "v(other)", mode, "32", "1"));
        assert_eq!(p.len(), 32);
        assert_eq!(q.len(), 32);
        assert!(p.windows(2).any(|w| w[0] != w[1]));
        for (&x, &y) in p.iter().zip(&q) {
            if mode == "process" {
                assert_eq!(x.to_bits(), y.to_bits());
                assert!(x.abs() <= 1.);
            } else if mode == "mismatch" {
                assert_eq!(x.to_bits(), (-y).to_bits());
                assert!(x.abs() <= 0.5);
            }
        }
        draws.push(p);
    }
    for i in 0..32 {
        assert_eq!(draws[2][i].to_bits(), (draws[0][i] + draws[1][i]).to_bits());
    }
}

#[test]
fn malformed_statistics_report_the_statement_and_no_samples() {
    for (bad, detail) in [
        (
            "process { vary dist=gauss std=1 }",
            "expected vary parameter name",
        ),
        (
            "process { vary = dist=gauss std=1 }",
            "expected vary parameter name",
        ),
        (
            "process { vary P dist=gauss std=1 }",
            "duplicate process vary p",
        ),
        (
            "mismatch { vary q dist=gauss std=1 STD=2 }",
            "duplicate vary option",
        ),
        (
            "mismatch { vary q dist=gauss std=1 junk }",
            "invalid vary std",
        ),
        (
            "mismatch { vary q dist=unif N=1 std=1 }",
            "unsupported vary option std",
        ),
        ("process { correlate dev=[a b] cc=.1 }", "requires mismatch"),
        (
            "correlate param=[p q cc=.5",
            "expected ] in correlate param",
        ),
        ("correlate dev=[a b", "expected ] in correlate dev"),
        ("correlate param=[p,Q,q] cc=.5", "duplicate correlate param"),
        ("correlate dev=[a,] cc=.5", "empty correlate dev"),
        ("correlate param=[p q]", "correlate requires cc"),
        (
            "correlate param=[p q] cc=.5 cc=.4",
            "duplicate correlate option cc",
        ),
        ("correlate param=[p q] cc=.5 junk", "invalid correlate cc"),
        ("correlate param=[p q] cc=1.01", "outside [-1, 1]"),
        ("truncate tr=", "expected statistics option value"),
        ("truncate tr=1 truncate 2", "duplicate truncation"),
        ("truncate tr=(1-1)", "zero truncation"),
        ("truncate tr=1/0", "non-finite truncation"),
        ("truncate tr=1 extra", "invalid truncation"),
    ] {
        let deck = format!(
            "simulator lang=spectre
parameters p=0 q=0
statistics {{
process {{ vary p dist=gauss std=1 vary q dist=gauss std=1 }}
{bad}
}}
src (out 0) vsource dc=p"
        );
        let result = run("mc", &deck, &["--probe", "v(out)", "--runs", "2"]);
        let err = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && result.stdout.is_empty(),
            "{bad}: {err}"
        );
        assert!(
            err.contains(":5:") && err.contains(detail) && !err.contains("panicked"),
            "{bad}: {err}"
        );
    }
}

#[test]
fn nested_statistics_forward_sampled_dependencies_through_child_arguments() {
    let deck = "simulator lang=spectre
parameters rho=-1
statistics {
  process { vary bias dist=gauss std=1 vary offset dist=gauss std=1
            correlate param=[bias offset] cc=rho truncate tr=.75 }
  mismatch { vary dv dist=gauss std=1 truncate tr=limit }
  correlate dev=[left right] param=[dv] cc=rho
}
subckt pair (monitor direct derived) dv=0 limit=1
parameters bias=2*dv offset=0 alias=bias
subckt leaf (a b) forwarded=0 computed=0
first (a 0) vsource dc=forwarded
second (b 0) vsource dc=computed
ends leaf
probe (monitor 0) vsource dc=bias
inner (direct derived) leaf forwarded=alias computed=2*dv+offset
ends pair
left (l ld le) pair limit=2
right (r rd re) pair limit=.25";
    let reverse = deck.replace(
        "left (l ld le) pair limit=2\nright (r rd re) pair limit=.25",
        "right (r rd re) pair limit=.25\nleft (l ld le) pair limit=2",
    );
    for mode in ["process", "mismatch", "all"] {
        let get = |probe| {
            let trace = mc(deck, probe, mode, "32", "1");
            assert_eq!(trace, mc(deck, probe, mode, "32", "20"));
            assert_eq!(trace, mc(&reverse, probe, mode, "32", "20"));
            samples(&trace)
        };
        let left = get("v(l)");
        let right = get("v(r)");
        assert_eq!(left, get("v(ld)"));
        assert_eq!(right, get("v(rd)"));
        let derived = get("v(le)");
        assert!(left.windows(2).any(|w| w[0] != w[1]));
        for ((a, b), c) in left.into_iter().zip(right).zip(derived) {
            // a = process + 2*dv, b = process - 2*dv, c = 2*dv - process.
            assert_eq!(b, -c);
            assert!((a - b).abs() <= 1.);
            assert!((a + b).abs() <= 1.5);
            match mode {
                "process" => assert_eq!(a, b),
                "mismatch" => assert_eq!(a, -b),
                _ => (),
            }
        }
    }
}

#[test]
fn sensitivity_selects_explicit_epochs_and_falls_back_to_dc_for_probes() {
    let deck = "simulator lang=spectre
parameters bias=1
drive (out 0) vsource dc=bias
initial dc
a alter param=bias value=2
simulator lang=spice
.SENS V(out)
simulator lang=spectre
b alter param=bias value=3
final dc";
    let probe = ["--probe", "v(out)"];
    let explicit = deterministic("sens", deck, &[]);
    assert_eq!(explicit, deterministic("sens", deck, &probe));
    assert_eq!(
        explicit,
        "alter,parameter,value,derivative\n1,\"drive.dc\",2,1\n"
    );
    let implicit = deck.replace(".SENS V(out)", ".tran 1n 2n");
    assert_eq!(
        deterministic("sens", &implicit, &probe),
        "alter,parameter,value,derivative\n0,\"drive.dc\",1,1\n2,\"drive.dc\",3,1\n"
    );
    let swept = implicit.replace(
        "initial dc",
        "s sweep param=bias values=[4 5] {\ninitial dc\n}",
    );
    assert_eq!(
        deterministic(
            "sens",
            &swept.replace("final dc", "final ac freq=1k"),
            &probe
        ),
        "alter,bias,parameter,value,derivative\n0,4,\"drive.dc\",4,1\n0,5,\"drive.dc\",5,1\n"
    );
}

#[test]
fn sweep_binds_dc_argument_of_forward_declared_cells() {
    for (pins, master) in [
        ("out 0", "driver"),
        ("(out 0)", "vsource"),
        ("out 0", "isource"),
    ] {
        let deck = format!(
            "simulator lang=spectre
s sweep dev=X1 param=dc start=1 stop=3 lin=2 {{
op1 dc
}}
X1 {pins} {master} dc=9
subckt {master} (p n) dc=0
simulator lang=spice
Vinner p n {{2*dc}}
simulator lang=spectre
ends {master}"
        );
        let solve = |deck: &str| deterministic("dc", deck, &["--probe", "v(out)"]);
        let expected = "x1_dc,v(out)\n1,2\n2,4\n3,6\n";
        assert_eq!(solve(&deck), expected);
        assert_eq!(
            solve(&deck.replace("param=dc start=1 stop=3 lin=2", "values=[-0.0 2 2]")),
            "x1_dc,v(out)\n-0,0\n2,4\n2,4\n"
        );
    }
}

#[test]
fn structural_selection_uses_every_inner_coordinate() {
    let deck = "simulator lang=spectre
parameters pick=0 row=0 mode=pick+row
if (mode == 1) { drive (out 0) vsource dc=11 }
else { drive (out 0) vsource dc=22 }
simulator lang=spice
.step param pick list 0 1 0
simulator lang=spectre";
    let probe = ["--probe", "v(out)"];
    assert_eq!(
        deterministic("dc", &format!("{deck}\nop1 dc"), &probe),
        "pick,v(out)\n0,22\n1,11\n0,22\n"
    );
    assert_eq!(
        deterministic(
            "dc",
            &format!("{deck}\ns sweep param=row values=[0 1] {{\nop1 dc\n}}"),
            &probe
        ),
        "row,pick,v(out)\n0,0,22\n0,1,11\n0,0,22\n1,0,11\n1,1,22\n1,0,11\n"
    );
    let temperatures = deck
        .replace("mode == 1", "temper > 80 && pick == 1")
        .replace("0 1 0", "-0.0 1\n.temp 25 100");
    assert_eq!(
        deterministic("dc", &format!("{temperatures}\nop1 dc"), &probe),
        "pick,temp,v(out)\n-0,25,22\n-0,100,22\n1,25,22\n1,100,11\n"
    );
}

#[test]
fn issue_2045_direct_dc_rebinds_the_inline_instance_parameter() {
    let deck = "simulator lang=spectre
src (out 0) driver dc=0
load (out 0) resistor r=1k
inline subckt driver (p n) dc=0
  driver (p n) vsource dc=2*dc
ends driver";
    let curve =
        |card: &str| deterministic("dc", &format!("{deck}\n{card}"), &["--probe", "v(out)"]);
    for card in [
        "d1 dc dev=src param=dc start=0 stop=1 step=0.5",
        "d1 dc dev=src param=dc values=[0 0.5 1]",
        "simulator lang=spice\n.dc SRC 0 1 0.5",
    ] {
        assert_eq!(
            curve(card).lines().skip(1).collect::<Vec<_>>(),
            ["0,0", "0.5,1", "1,2"],
            "{card}"
        );
    }
    assert_eq!(
        curve("d1 dc dev=src values=[1 0.5 1]")
            .lines()
            .skip(1)
            .collect::<Vec<_>>(),
        ["1,2", "0.5,1", "1,2"]
    );
    // The declaration default alone exposes the argument. SPICE M is milli.
    let default = deck.replace(") driver dc=0", ") driver");
    assert_eq!(
        deterministic(
            "dc",
            &format!("{default}\nsimulator lang=spice\n.dc src 0 1M 0.5M"),
            &["--probe", "v(out)"]
        ),
        "src_dc,v(out)\n0,0\n0.0005,0.001\n0.001,0.002\n"
    );
}

#[test]
fn inline_dc_sweep_rebuilds_a_shunt_that_reads_the_source_parameter() {
    let deck = "simulator lang=spectre
inline subckt driver (p n) dc=1
driver (p n) vsource dc=dc
shunt (p n) resistor r=1000*dc
ends driver
drive (out 0) driver
sw sweep dev=drive param=dc values=[1 2 4] {
op1 dc
}";
    // Doubling the bias also doubles the resistance, keeping the current fixed.
    assert_eq!(
        deterministic("dc", deck, &["--probe", "i(drive)"]),
        "drive_dc,i(drive)\n1,-0.001\n2,-0.001\n4,-0.001\n"
    );
}

#[test]
fn dc_values_continue_inline_and_monte_carlo_switch_state() {
    let deck = "simulator lang=spectre
gate (ctrl 0) vsource dc=0
simulator lang=spice
Vrail rail 0 1
S1 rail out ctrl 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
R1 out 0 1k
simulator lang=spectre
sw sweep dev=gate param=dc values=[1 0.75 0.5 0 0.5] {
op1 dc
}";
    let inline = deck.replace(
        "gate (ctrl 0) vsource",
        "inline subckt driver (p n) dc=0
driver (p n) vsource dc=dc
ends driver
gate (ctrl 0) driver",
    );
    let args = ["--probe", "v(out)"];
    let reference = success(run("dc", deck, &args));
    assert_eq!(success(run("dc", &inline, &args)), reference);
    let explicit = inline.replace("dc=dc", "type=dc dc=dc");
    assert_eq!(success(run("dc", &explicit, &args)), reference);
    for text in [deck, &inline] {
        let csv = deterministic(
            "mc",
            text,
            &["--analysis", "dc", "--runs", "2", "--probe", "v(out)"],
        );
        let mut rows = csv.lines();
        assert_eq!(rows.next(), Some("gate_dc,run,status,v(out)"));
        for row in reference.lines().skip(1) {
            let (axis, value) = row.split_once(',').unwrap();
            for trial in 0..2 {
                assert_eq!(rows.next().unwrap(), format!("{axis},{trial},ok,{value}"));
            }
        }
        assert!(rows.next().is_none());
    }
}

#[test]
fn issue_2044_source_steps_follow_spectre_type_and_analysis() {
    let source = "simulator lang=spectre
input (in 0) vsource dc=1 mag=1
r1 (in out) resistor r=1k
r2 (out 0) resistor r=1k
simulator lang=spice
.op
.step input list 2 3";
    let wave = "type=sine ampl=0.5 freq=1M";
    for drive in ["mag=1", "phase=0", wave] {
        let deck = source.replace("mag=1", drive);
        assert_eq!(
            deterministic("dc", &deck, &["--probe", "v(out)"]),
            "input,v(out)\n2,1\n3,1.5\n"
        );
    }
    let current = "simulator lang=spectre
parameters vbias=7
vbias (0 out) isource dc=1m mag=1
r1 (out 0) resistor r=1k
copy (ref 0) vsource dc=vbias
simulator lang=spice
.op
.step vbias list 2m 3m";
    assert_eq!(
        deterministic("dc", current, &["--probe", "v(out),v(ref)"]),
        "vbias,v(out),v(ref)\n0.002,2,7\n0.003,3,7\n"
    );
    let tran = source.replace("mag=1", wave).replace(".op", ".tran 10n 1u");
    for name in ["v1", "input"] {
        let out = run("sim", &tran.replace("input", name), &[]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("cannot .step waveform source"));
    }
}

#[test]
fn mixed_step_list_uses_the_same_process_draw_as_the_sources() {
    let deck = "simulator lang=spectre
parameters base=1 supply=1
statistics { process { vary base dist=gauss std=0.1 } }
v1 (out 0) vsource dc=supply
v2 (ref 0) vsource dc=base
simulator lang=spice
.step param supply list {base} {base+0.15}
.end";
    let args = [
        "--analysis",
        "dc",
        "--runs",
        "2",
        "--probe",
        "v(out),v(ref)",
    ];
    let csv = deterministic("mc", deck, &args);
    let failing = deck.replace(".end", "R1 out 0 R={sqrt(1.05-base)}\n.end");
    let failed_report = |threads| {
        let flags = [&args[..], &["--threads", threads]].concat();
        let output = run("mc", &failing, &flags);
        assert_eq!(output.status.code(), Some(4), "{output:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("MC solver failures:"),
            "{output:?}"
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let failed = failed_report("1");
    assert_eq!(failed, failed_report("20"));
    assert!(failed.contains(",failed,"));
    let mut failed_rows = failed.lines();
    assert_eq!(failed_rows.next(), csv.lines().next());
    let mut rows = csv.lines();
    assert_eq!(rows.next(), Some("supply,run,status,v(out),v(ref)"));
    for delta in [0., 0.15] {
        for trial in 0..2 {
            let row = rows.next().unwrap();
            let fields: Vec<_> = row.split(',').collect();
            let base: f64 = fields[4].parse().unwrap();
            assert_ne!(base, 1.);
            assert_eq!(fields[1], trial.to_string());
            assert_eq!(fields[2], "ok");
            assert_eq!(fields[0].parse::<f64>().unwrap(), base + delta);
            assert_eq!(fields[3], fields[0]);
            let actual = failed_rows.next().unwrap();
            if base > 1.05 {
                assert_eq!(actual, format!("{},{trial},failed,,", fields[0]));
            } else {
                assert_eq!(actual, row);
            }
        }
    }
    assert!(rows.next().is_none());
    assert!(failed_rows.next().is_none());
}

#[test]
fn mixed_spice_soa_binds_the_point_limit() {
    let deck = "simulator lang=spectre
parameters vmax=0.5
V1 (out 0) vsource dc=1.0
R1 (out 0) resistor r=1k
t1 tran stop=2n step=1n
simulator lang=spice
.soa v(out) {vmax}";
    let violation = |out: Output| {
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let reference = violation(run(
        "soa",
        "control\nV1 out 0 1\nR1 out 0 1k\n.tran 1n 2n\n.soa v(out) 0.5\n.end",
        &[],
    ));
    assert!(reference.contains("\"violated\":true"));
    assert_eq!(violation(run("soa", deck, &[])), reference);
}

fn check_shared_current_pnoise(command: &str, flags: &[&str]) {
    let sources = "F1 o 0 vs 1000\nH1 ref 0 vs 1000";
    let spice = format!(
        "Shared current control
Vin a 0 sin(0 0.1 1meg)
R1 a s 1k
Vs s 0 0
R2 o 0 1
{sources}
.tran 10n 2u
.end"
    );
    let base = "simulator lang=spectre
vin (a 0) vsource type=sine ampl=0.1 freq=1M
r1 (a s) resistor r=1k
vs (s 0) vsource dc=0
r2 (o 0) resistor r=1
t1 tran stop=2u step=10n";
    let native = format!(
        "{base}
f1 (o 0) cccs probe=vs gain=1000
h1 (ref 0) ccvs probe=vs rm=1000"
    );
    let mixed = format!("{base}\nsimulator lang=spice\n{sources}");

    // R1 drives both outputs through I(Vs) with opposite signs. Its
    // differential noise power quadruples, while R2 adds just 1 ohm.
    let frequencies = "1k,2k,3k,4k,5k,6k,7k,8k";
    for (probe, ohms) in [("v(o)", 1001.), ("v(ref)", 1000.), ("v(o,ref)", 4001.)] {
        let noise = ["--pnoise", "--probe", probe, "--frequency", frequencies];
        let check = |deck: &str, extension| {
            let solve = |threads| {
                let args = [flags, &noise, &["--threads", threads]].concat();
                success(run_with_extension(command, deck, extension, &args))
            };
            let serial = solve("1");
            for threads in ["4", "8"] {
                assert_eq!(
                    solve(threads),
                    serial,
                    "{command} {probe} {threads}T\n{deck}"
                );
            }
            serial
        };
        let reference = check(&spice, "sp");
        for deck in [&native, &mixed] {
            assert_eq!(check(deck, "scs"), reference, "{command} {probe}\n{deck}");
        }
        let thermal = 4. * 1.380649e-23 * 300.15 * ohms;
        let rows = reference.lines().skip(1);
        assert_eq!(rows.clone().count(), frequencies.split(',').count());
        for row in rows {
            let psd: f64 = row.split(',').nth(1).unwrap().parse().unwrap();
            assert!(
                (psd / thermal - 1.).abs() < 1e-12,
                "{command} {probe} {row}"
            );
        }
    }
}

#[test]
fn issue_1285_pss_pnoise_with_cccs_and_ccvs() {
    check_shared_current_pnoise("pss", &["--period", "1u"]);
}

#[test]
fn issue_1285_hb_pnoise_with_cccs_and_ccvs() {
    check_shared_current_pnoise("hb", &["--fund", "1meg", "--harmonics", "3"]);
}

#[test]
fn mixed_spice_resistor_assignment_contributes_periodic_thermal_noise() {
    let deck = "simulator lang=spectre
parameters rval=1k
V1 (in 0) vsource type=sine ampl=0.1 freq=1M
C1 (out 0) capacitor c=1p
simulator lang=spice
R1 in out R={rval}
.tran 10n 1u
.end";
    for engine in [&[][..], &["--engine", "hb", "--harmonics", "5"]] {
        let args = [
            engine,
            &["--period", "1u", "--probe", "v(out)", "--frequency", "10k"],
        ]
        .concat();
        let density = |text: &str| {
            let csv = success(run("pnoise", text, &args));
            csv.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let reference = density(&deck.replace("R={rval}", "{rval}"));
        assert!((reference / 1.6576e-17 - 1.).abs() < 1e-4);
        assert!((density(deck) / reference - 1.).abs() < 1e-10);
    }
}

#[test]
fn mixed_spice_resistor_assignment_is_ranked_in_autonomous_pnoise() {
    let deck = "simulator lang=spectre
parameters rload=5k
L1 (tank 0) inductor l=10n
C1 (tank 0) capacitor c=10p
D1 (tank 0) dlim
D2 (0 tank) dlim
model dlim diode is=1e-12
simulator lang=spice
Istart 0 tank PWL(0 0 10p 20m 500p 20m 510p 0)
Gneg 0 tank tank 0 1m
Rtank tank 0 R={rload}
.tran 20p 60n
.end";
    let args = [
        "--autonomous",
        "--probe",
        "v(tank)",
        "--frequency",
        "10k",
        "--top-k",
        "3",
    ];
    let csv = success(run("pnoise", deck, &args));
    assert!(csv.contains("\"rtank\""), "{csv}");
    assert_eq!(
        csv,
        success(run("pnoise", &deck.replace("R={rload}", "{rload}"), &args))
    );
}

#[test]
fn explicit_spectre_view_fails_when_guarded_local_model_shadows_subcircuit() {
    let deck = "simulator lang=spectre
subckt load (a b)
r (a b) resistor r=1k
ends
subckt load__rtl (a b)
r (a b) resistor r=2k
ends
subckt stage (p) flag=1
d1 (p 0) load
if (flag) { model load diode is=1p }
ends
bias (out 0) vsource dc=0.45
dut (out) stage flag=0
other (aux 0) vsource dc=0.45
active (aux) stage
amsd { config inst=active.d1 view=rtl }";
    let out = run("dc", deck, &["--probe", "i(other)"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && stderr.contains("active.d1") && stderr.contains("local model"),
        "expected explicit view shadowing failure, got {out:?}"
    );
    // An explicit descendant binding under active.d1 must also fail when active.d1
    // resolves to the guarded local diode model.
    let nested = "simulator lang=spectre
subckt leaf (a b)
r (a b) resistor r=1k
ends
subckt leaf__rtl (a b)
r (a b) resistor r=2k
ends
subckt load (a b)
inner (a b) leaf
ends
subckt stage (p) flag=1
d1 (p 0) load
if (flag) { model load diode is=1p }
ends
bias (out 0) vsource dc=0.45
dut (out) stage flag=0
other (aux 0) vsource dc=0.45
active (aux) stage
amsd { config inst=active.d1.inner view=rtl }";
    let out = run("dc", nested, &["--probe", "i(other)"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && stderr.contains("active.d1") && stderr.contains("local model"),
        "expected descendant explicit view shadowing failure, got {out:?}"
    );
}

#[test]
fn deferred_include_binds_forward_local_subckt_and_caller_cell() {
    let dir = format!("spectre-local-{}", std::process::id());
    let root = std::env::temp_dir().join(&dir);
    fs::create_dir(&root).unwrap();
    fs::write(
        root.join("branch.scs"),
        "drive (p) local level=setting
subckt local (q) level=0
inner (q) bias voltage=max(level,1)
ends local",
    )
    .unwrap();
    let deck = format!(
        "simulator lang=spectre
subckt bias (p) voltage=0
source (p 0) vsource dc=voltage
ends bias
subckt stage (p) setting=0
simulator lang=spice
.if setting
simulator lang=spectre
include \"{dir}/branch.scs\"
simulator lang=spice
.else
Voff p 0 0
.endif
simulator lang=spectre
ends stage
a (hi) stage setting=3
b (lo) stage setting=0.5"
    );
    let hi = run("dc", &deck, &["--probe", "v(hi)"]);
    let lo = run("dc", &deck, &["--probe", "v(lo)"]);
    fs::remove_dir_all(root).unwrap();
    assert_eq!(success(hi), "v(hi)\n3\n");
    assert_eq!(success(lo), "v(lo)\n1\n");
}

#[test]
fn spectre_instance_rhs_uses_the_caller_while_spice_retains_sibling_bindings() {
    let src = include_str!("../../../../tests/fixtures/issues/1175/stage.scs");
    let dc = |deck: &str| success(run("dc", deck, &["--probe", "v(n),v(p)"]));
    for (args, expected) in [
        ("wn=wn*4 wp=wn*8", "4,8"),
        ("wp=wn*8 wn=wn*4", "4,8"),
        ("wn=wp wp=wn", "2,1"),
        ("wp=wn wn=wp", "2,1"),
        ("wn=wn*4 wp=2 m=wn", "4,2"),
    ] {
        let deck = src.replace("wn=wn*4 wp=wn*8", args);
        assert_eq!(dc(&deck), format!("v(n),v(p)\n{expected}\n"), "{args}");
    }
    let sweep = src.replace("op1 dc", "sw sweep param=wn values=[1 2] {\nop1 dc\n}");
    assert_eq!(dc(&sweep), "wn,v(n),v(p)\n1,4,8\n2,8,16\n");
    let nested = src.replace(
        "x1 (n p) stage wn=wn*4 wp=wn*8",
        "subckt parent (n p) wn=3
x1 (n p) stage wn=wn*4 wp=wn*8
ends parent
x0 (n p) parent wn=2",
    );
    assert_eq!(dc(&nested), "v(n),v(p)\n8,16\n");
    let mixed = src.replace(
        "x1 (n p) stage wn=wn*4 wp=wn*8",
        "simulator lang=spice
X1 n p stage wn={wn*4} wp={wn*8}
simulator lang=spectre",
    );
    assert_eq!(dc(&mixed), "v(n),v(p)\n4,32\n");
}

#[test]
fn spectre_instance_arguments_keep_written_order_through_overlays() {
    // a always reads the caller's z. Include the formal z in the output
    // separately so each overlay must still update its target.
    let src = "simulator lang=spectre
parameters z=9
subckt cell (p) a=0 z=0
drive (p 0) vsource dc=a+z
ends
u (out) cell z=3 a=z";
    let dc = |deck: &str| success(run("dc", deck, &["--probe", "v(out)"]));
    for deck in [src.to_owned(), src.replace("dc=a", "dc=max(a,0)")] {
        assert_eq!(dc(&deck), "v(out)\n12\n");
        assert_eq!(dc(&deck.replace("z=3 a=z", "a=z z=3")), "v(out)\n12\n");
        let bare = deck.replace(" z=3 a=z", "");
        assert_eq!(
            dc(&format!(
                "{bare}\nb altergroup {{\nu (out) cell z=5 a=z\n}}"
            )),
            "alter,v(out)\n0,0\n1,14\n"
        );
        assert_eq!(
            dc(&format!(
                "{deck}\nb alter dev=u param=z value=5\nc altergroup {{\nu (out) cell z=7\n}}"
            )),
            "alter,v(out)\n0,12\n1,14\n2,16\n"
        );
        assert_eq!(
            dc(&format!(
                "{deck}\ns sweep dev=u param=z values=[4 5] {{\nrun dc\n}}"
            )),
            "u_z,v(out)\n4,13\n5,14\n"
        );
    }
}

#[test]
fn spectre_sweep_vector_expressions_rebind_after_alter() {
    let deck = "simulator lang=spectre
parameters x=0 base=2
drive (out 0) vsource dc=x
s sweep param=x values=[base + 1, -2 base * 2] {
run dc
}
b alter param=base value=4";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "alter,x,v(out)\n0,3,3\n0,-2,-2\n0,4,4\n1,5,5\n1,-2,-2\n1,8,8\n"
    );
}

#[test]
fn issue_1988_lowered_terminals_share_literal_dots_with_native_devices() {
    for card in [
        "V1 (a_1 0) vsource dc=2 mag=1",
        "I1 0 a_1 isource dc=1m mag=1",
        "M1 (in in a_1 0) nm w=10u l=1u",
        "S1 (a_1 out in 0) relay vt1=0.1 vt2=1 ropen=1G rclosed=1",
        "T1 (a_1 0 out 0) tline z0=50 td=1n",
        "F1 (out 0 a_1 0) svcvs numer=[1] denom=[1 1u]",
        "L1 (a_1 out) inductor l=1u ic=0",
        "C1 (a_1 0) capacitor c=1p ic=1",
    ] {
        let deck = format!(
            "simulator lang=spectre
Vb (in 0) vsource dc=2
{card}
R1 (in a_1) resistor r=1k
R2 (a_1 0) resistor r=1k
R3 (out 0) resistor r=1k
model nm mos1 type=n vto=0.7 kp=100u
op1 dc"
        );
        let expected = success(run("op", &deck, &[])).replace("a_1", "a.1");
        let dotted = deck.replace("a_1", r"a\.1");
        assert_eq!(success(run("op", &dotted, &[])), expected, "{card}");
    }
}

#[test]
fn issue_1988_lowered_source_keeps_literal_dot_distinct_from_child_path() {
    let deck = r"simulator lang=spectre
subckt leaf (p)
R1 (p bit) resistor r=1k
R2 (bit 0) resistor r=1k
ends leaf
subckt stage (in)
q (in) leaf
V1 (q\.bit 0) vsource dc=2 mag=1
R3 (q\.bit out) resistor r=1k
R4 (out 0) resistor r=1k
ends stage
Vb (in 0) vsource dc=1
u (in) stage
op1 dc";
    assert_eq!(
        success(run(
            "dc",
            deck,
            &["--probe", "v(u.out),v(u.q.bit),v(u.q%2ebit)"]
        )),
        "v(u.out),v(u.q.bit),v(u.q%2ebit)\n1,0.5,2\n"
    );
}

#[test]
fn issue_1989_case_distinct_masters_are_diagnosed_across_lexical_scopes() {
    for (outer, local) in [
        ("model RM resistor r=3k", "model rm resistor r=1k"),
        (
            "subckt RM (a b)\nRa (a b) resistor r=3k\nends RM",
            "subckt rm (a b)\nRa (a b) resistor r=1k\nends rm",
        ),
    ] {
        let deck = format!(
            "simulator lang=spectre
subckt cell (a b)
{local}
R1 (a b) RM
ends cell
V1 (in 0) vsource dc=2
x1 (in out) cell
R2 (out 0) resistor r=1k
{outer}
op1 dc"
        );
        assert_dc_error(&deck, 3, "case-distinct Spectre masters RM and rm");
        let voltage = |s: &str| success(run("dc", s, &["--probe", "v(out)"]));
        assert_eq!(voltage(&deck.replace("rm", "rlocal")), "v(out)\n0.5\n");
        assert_eq!(voltage(&deck.replace("rm", "RM")), "v(out)\n1\n");
    }
}

#[test]
fn spectre_positional_pins_keep_case_before_spice_lowering() {
    assert_dc_error(
        "simulator lang=spectre\nsubckt Cell (p)\nv (p 0) vsource dc=max(0,1)\nends cell\nu (out) Cell",
        4,
        "expected ends Cell",
    );
    for card in [
        "drive out 0 vsource dc=2 mag=1",
        "drive out 0 vsource dc=2",
        "drive (out 0) vsource dc=2",
    ] {
        assert_dc_error(
            &format!("simulator lang=spectre\n{card}\nr (OUT 0) resistor r=1k"),
            3,
            "case-distinct Spectre nets",
        );
    }
    assert_dc_error(
        "simulator lang=spectre\nsubckt cell Out\ndrive out 0 vsource dc=1 mag=1\nends\nu (x) cell",
        3,
        "case-distinct Spectre nets",
    );
}

#[test]
fn spectre_comments_and_guarded_continuations_preserve_lexical_context() {
    let deck = r#"/* copyright
simulator lang=spice
*/
simulator /* units */ lang=spectre
* /* a star comment
parameters x=1M /* kilo */ / 1k // scaled
simulator lang=spice
.param y=1M
simulator lang=spectre // back
subckt cell (p) enable=1
if (enable) {
 drive (p 0) vsource \
   type=dc /* scaled */
 + dc=x*y
} else {
 drive (p 0) vsource dc=2
}
ends
u (out) cell"#;
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "v(out)\n1\n"
    );
    assert_dc_error(
        "simulator lang=spectre\nv (out 0) vsource dc=1\n/* open\nends",
        3,
        "unclosed block comment",
    );
}

#[test]
fn spectre_section_comments_and_language_switches_are_file_local() {
    let file = std::env::temp_dir().join(format!("spectre-comments-{}.scs", std::process::id()));
    fs::write(&file, "library test\n/* section tt\nendsection */\nsection tt\nparameters x=2 /* first */\nendsection tt\nsection ff\nsimulator lang=spice\n.param x=4\nsimulator lang=spectre\nendsection ff\nendlibrary").unwrap();
    let deck = format!(
        "simulator lang=spectre\ninclude \"{}\"\n+ section=tt\nparameters twice=x*2\nv (out 0) vsource dc=twice\nfast altergroup {{\ninclude \"{}\"\n+ section=ff\n}}",
        file.display(),
        file.display()
    );
    let with_control = deck.replace(
        "simulator lang=spectre",
        "simulator lang=spice\n.control\nrun\n.endc\nsimulator lang=spectre",
    );
    let outputs = [&deck, &with_control].map(|src| run("dc", src, &["--probe", "v(out)"]));
    fs::remove_file(file).unwrap();
    for output in outputs {
        assert_eq!(success(output), "alter,v(out)\n0,4\n1,8\n");
    }
}

#[test]
fn spectre_compact_source_sweep_uses_the_same_dc_axis() {
    let deck = "simulator lang=spectre
drive(out 0) vsource dc=1
s sweep dev=drive start=0 stop=2 step=1 {
run dc
}";
    let dc = |text| success(run("dc", text, &["--probe", "v(out)"]));
    assert_eq!(dc(deck), dc(&deck.replace("drive(", "drive (")));
}

#[test]
fn spectre_grouped_calls_and_passives_keep_parallel_copies() {
    let deck = "simulator lang=spectre
subckt cell (p) copies=1
load (p 0) resistor (r=1k m=copies)
ends
feed (0 out) isource dc=1m
u (out) cell (copies=2 m=2)";
    assert_eq!(
        success(run("dc", deck, &["--probe", "v(out)"])),
        "v(out)\n0.25\n"
    );
    assert_dc_error(
        "simulator lang=spectre\nv (out 0) vsource dc=1\nsubckt cell (p p)\nends",
        3,
        "duplicate formal pin",
    );
    assert_dc_error(
        "simulator lang=spectre\nv (out 0) vsource dc=1\ncap (out) capacitor c=1p ic=1",
        3,
        "requires two terminals",
    );
}

#[test]
fn spectre_invalid_units_do_not_merge_adjacent_literals_during_lowering() {
    for card in [
        "drive (out 0) vsource dc=1k.5 mag=1",
        "drive (out 0) vsource type=pwl wave=[0 1M2 1n 0]",
        "parameters bias=1mV2",
    ] {
        assert_dc_error(
            &format!("simulator lang=spectre\n{card}"),
            2,
            "invalid Spectre number",
        );
    }
}

#[test]
fn spectre_transient_parallel_copies_preserve_initial_conditions_and_waveform_timing() {
    let sim = |card: &str| {
        let deck = format!(
            "simulator lang=spectre
parameters copies=2 base=1m dt=1n
{card}
load (out 0) resistor r=1k
run tran step=0.1n stop=2n skipdc=yes"
        );
        success(run("sim", &deck, &["--probe", "v(out)"]))
    };
    for (parallel, equivalent) in [
        (
            "c (out 0) capacitor c=1p ic=1 m=copies",
            "c (out 0) capacitor c=2p ic=1",
        ),
        (
            "l (out 0) inductor l=2u ic=base m=copies",
            "l (out 0) inductor l=1u ic=2m",
        ),
        (
            "opts options temp=77 tnom=37\nc (out 0) capacitor c=1p ic=1 m=copies tc2=0.0004 tnom=27",
            "c (out 0) capacitor c=4p ic=1",
        ),
        (
            "opts options temp=77 tnom=27\nl (out 0) inductor l=2u ic=base m=copies tc1=0.02",
            "l (out 0) inductor l=2u ic=2m",
        ),
        (
            "i (0 out) isource type=pwl wave=[0 base 2 * dt 0] m=copies",
            "i (0 out) isource type=pwl wave=[0 2m 2n 0]",
        ),
        (
            "i (0 out) isource type=sine sinephase=90 ampl=base freq=1M m=copies",
            "i (0 out) isource type=sine sinephase=90 ampl=2m freq=1M",
        ),
        (
            "i (0 out) isource type=pulse val0=base val1=base*2 delay=dt rise=100p fall=100p period=4*dt width=dt m=copies",
            "i (0 out) isource type=pulse val0=2m val1=4m delay=1n rise=100p fall=100p period=4n width=1n",
        ),
    ] {
        assert_eq!(sim(parallel), sim(equivalent), "{parallel}");
    }
}

#[test]
fn spectre_nested_sections_and_excessive_include_depth_are_diagnostics() {
    assert_dc_error(
        "simulator lang=spectre\nsection tt\nsection ff\nendsection\nendsection",
        3,
        "invalid section",
    );
    let file = std::env::temp_dir().join(format!("spectre-depth-{}.scs", std::process::id()));
    let sections = (0..130)
        .map(|i| {
            format!(
                "section s{i}\ninclude \"{}\" section=s{}\nendsection\n",
                file.display(),
                i + 1
            )
        })
        .collect::<String>();
    fs::write(&file, sections).unwrap();
    let deck = format!(
        "simulator lang=spectre\ninclude \"{}\" section=s0",
        file.display()
    );
    let output = run("dc", &deck, &["--probe", "v(out)"]);
    fs::remove_file(file).unwrap();
    assert!(
        !output.status.success()
            && String::from_utf8_lossy(&output.stderr).contains("include depth exceeds")
    );
}

#[test]
fn spectre_ac_vector_expressions_use_the_same_grid_as_literals() {
    let ac = |values: &str| {
        let deck = format!("simulator lang=spectre\nparameters base=1k\nvin (out 0) vsource mag=1\nscan ac values=[{values}]");
        success(run("ac", &deck, &["--probe", "v(out)"]))
    };
    assert_eq!(ac("base + 1, 2 * base"), ac("1001 2k"));
}

#[test]
fn spectre_s4a_power_and_comparison_precedence() {
    let deck = "simulator lang=spectre
parameters a=2**3**2 b=-2**2 c=(2==1<1)
drive (out 0) vsource dc=a+b*10+c
op1 dc";
    let args = ["--probe", "v(out)"];
    let reference = success(run("dc", &deck.replace("a+b*10+c", "552"), &args));
    assert_eq!(success(run("dc", deck, &args)), reference);
    let spaced = deck.replace("**", " ** ").replace("==", " == ");
    assert_eq!(success(run("dc", &spaced, &args)), reference);
    // A source with AC fields takes the CLI's direct SPICE lowering path.
    let direct = deck.replace("a+b*10+c", "2**3**2+10*(-2**2)+(2==1<1) mag=1");
    assert_eq!(success(run("dc", &direct, &args)), reference);
}

#[test]
fn spectre_s4b_phase_alone_does_not_drive_ac() {
    let deck = "simulator lang=spectre
drive (out 0) vsource dc=0 phase=90
reference (isolated 0) vsource dc=0 mag=1
sweep1 ac freq=1k";
    let args = ["--probe", "v(out)"];
    let zero = deck.replace(" phase=90", "");
    assert_eq!(
        success(run("ac", deck, &args)),
        success(run("ac", &zero, &args))
    );
}

#[test]
fn issue_0920_alter_epochs_match_op_and_driven_pss() {
    let deck = include_str!("../../../../tests/fixtures/issues/0920/alter.scs");
    for text in [
        deck.to_owned(),
        deck.replace(
            "a1 alter param=rl value=3k",
            "a1 altergroup {\nparameters rl=3k\n}",
        ),
        deck.replace("op2 dc", "simulator lang=spice\n.op"),
    ] {
        let op = success(run("op", &text, &[]));
        assert_eq!(
            op,
            "alter,v(in),v(out),i(v1)\n0,1,0.5,-0.0005\n1,1,0.75,-0.00025\n"
        );
    }
    let hb = include_str!("../../../../tests/fixtures/issues/0920/hb.scs");
    let solve = |deck: &str| success(run("hb", deck, &["--probe", "v(out)"]));
    let out = solve(hb);
    assert_eq!(out, solve(&hb.replace(" pss ", " hb ")));
    assert!(out.contains("0,\"v(out)\",1000000,1,1000000,0.5,"));
    assert!(out.contains("1,\"v(out)\",1000000,1,1000000,0.75,"));
}

#[test]
fn issue_0942_spectre_temperatures_survive_expression_binding_and_guards() {
    let deck = include_str!("../../../../tests/fixtures/issues/0942/max.scs");
    for function in ["max", "min", "pow"] {
        let deck = deck.replace("max", function);
        let dc = |netlist: &str| success(run("dc", netlist, &[]));
        assert_eq!(dc(&deck), "v(t)\n0.077\n");
        assert_eq!(dc(&deck.replace("o1 options temp=77", "")), "v(t)\n0.027\n");
        let nominal = deck
            .replace("amb=temp", "amb=tnom")
            .replace("temp=77", "temp=77 tnom=42");
        assert_eq!(dc(&nominal), "v(t)\n0.042\n");
        assert_eq!(
            dc(&deck.replace("d1 dc", "s sweep param=temp values=[27 77] {\nd1 dc\n}")),
            "temp,v(t)\n27,0.027\n77,0.077\n"
        );
    }
    let deck = include_str!("../../../../tests/fixtures/issues/0942/if.scs");
    for condition in ["temp > 50", "amb > 50", "tnom == 27"] {
        let text = deck.replace(
            "if (temp > 50)",
            &format!("parameters amb=temp\nif ({condition})"),
        );
        assert_eq!(success(run("dc", &text, &[])), "v(t)\n0.5\n");
    }
    let text = deck
        .replace("temp=77", "temp=77 tnom=35")
        .replace("temp > 50", "tnom > 50");
    assert_eq!(success(run("dc", &text, &[])), "v(t)\n1\n");
}

#[test]
fn issue_0944_mixed_spice_axes_follow_each_spectre_trial() {
    let step = include_str!("../../../../tests/fixtures/issues/0944/step.scs");
    let temp = include_str!("../../../../tests/fixtures/issues/0944/temp.scs");
    let range = step.replace("list {base} {base+0.15}", "{base} {base+0.2} 0.2");
    for (deck, delta) in [(step, 0.15), (&range, 0.2), (temp, 0.)] {
        let probe = if delta == 0. {
            "v(c),v(b)"
        } else {
            "v(a),v(b)"
        };
        for analysis in ["op", "dc", "tran"] {
            let deck = if analysis == "tran" {
                deck.replace(".op", ".tran 1n 2n")
            } else {
                deck.to_owned()
            };
            let args = [
                "--analysis",
                analysis,
                "--runs",
                "2",
                "--seed",
                "5",
                "--probe",
                probe,
            ];
            let out = deterministic("mc", &deck, &args);
            let options = deck.replace(
                "simulator lang=spice",
                "o1 options temp=27\nsimulator lang=spice",
            );
            assert_eq!(out, success(run("mc", &options, &args)));
            let mut rows = out.lines().skip(1);
            let mut draws = [0.; 2];
            for index in 0..2 {
                for (run, draw) in draws.iter_mut().enumerate() {
                    let row: Vec<_> = rows.next().unwrap().split(',').collect();
                    assert_eq!(row[1], run.to_string());
                    let value: f64 = row[row.len() - 2].parse().unwrap();
                    let base: f64 = row.last().unwrap().parse().unwrap();
                    if index == 0 {
                        *draw = base;
                    }
                    assert_eq!(base, *draw);
                    let expected = if delta == 0. {
                        base * [50., 100.][index]
                    } else {
                        base + index as f64 * delta
                    };
                    assert!((value - expected).abs() < 1e-12, "{out}");
                    assert_eq!(row[0].parse::<f64>().unwrap(), value);
                }
            }
            assert_ne!(draws[0], draws[1]);
            assert!(rows.next().is_none());
        }
    }
}

#[test]
fn issue_1428_mc_measures_one_parameter_curve_per_corner() {
    let deck = "simulator lang=spectre
parameters vin=0 dr=0
statistics { mismatch { vary dr dist=gauss std=0.01 } }
V1 (in 0) vsource dc=vin
R1 (in out) resistor r=1k*(1+dr)
R2 (out 0) resistor r=1k
d1 dc param=vin start=0.5 stop=2 step=0.5";
    let args = ["--runs", "4", "--probe", "v(out)"];
    assert_eq!(
        success(run("mc", deck, &args)),
        success(run("mc", deck.split(" param=").next().unwrap(), &args))
    );
    let measured = format!("{deck}\nsimulator lang=spice\n.meas dc span pp v(out)");
    let grade = |deck| {
        let out = run(
            "mc",
            deck,
            &[
                "--analysis",
                "dc",
                "--runs",
                "4",
                "--spec",
                "span < 0.5",
                "--min-yield",
                "90",
            ],
        );
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    assert_eq!(
        grade(&measured),
        grade(&measured.replace("param=vin", "dev=V1"))
    );
}

#[test]
fn issue_1428_mismatch_parameter_curve_keeps_switch_history() {
    let deck = SWITCH
        .replace(
            "parameters level=0",
            "parameters level=0 dr=0\nstatistics { mismatch { vary dr dist=gauss std=0.01 } }",
        )
        .replace("Rload out 0 1k", "Rload out 0 {1k*(1+dr)}")
        + "\nbias dc param=level values=[0 1 0.5]";
    let rows = |deck| success(run("dcmatch", deck, &["--probe", "v(out)"]));
    let actual = rows(&deck);
    assert_eq!(actual.lines().count(), 4);
    assert_eq!(actual, rows(&deck.replace("param=level", "dev=gate")));
}

#[test]
fn issue_1428_paired_mismatch_keeps_switch_history_per_draw_and_sign() {
    // Both draws change a MOS1 threshold, forcing paired solves. At 0.7 V
    // only +a and -b turn on the switch. Each side must retain its state
    // on returning to 0.5 V, inside the hysteresis band.
    let deck = "simulator lang=spectre
parameters level=0 a=0 b=0
statistics { mismatch { vary a dist=gauss std=0.01 vary b dist=gauss std=0.01 } }
gate (ctrl bias) vsource dc=level
offset (bias 0) vsource dc=a-b
simulator lang=spice
Vrail rail 0 1
Sload rail out ctrl 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
Rload out 0 1k
simulator lang=spectre
model nch nmos vto=0.45+a+b kp=.0001 lambda=0
device (out rail 0 0) nch w=2u l=1u
bias dc param=level values=[0 0.7 0.5]";
    let rows = |deck: &str, threads| {
        success(run(
            "dcmatch",
            deck,
            &["--probe", "v(out)", "--threads", threads],
        ))
    };
    let reference = rows(&deck.replace("param=level", "dev=gate"), "1");
    let sensitivities: Vec<_> = reference
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(5).unwrap().parse::<f64>().unwrap())
        .collect();
    assert_eq!(sensitivities.len(), 6);
    assert!(
        sensitivities[4] > 490. && sensitivities[5] < -490.,
        "{reference}"
    );
    for threads in ["1", "4", "8"] {
        assert_eq!(rows(deck, threads), reference, "{threads} threads");
    }
}

#[test]
fn issue_1538_spectre_guards_binary_calls_in_instance_and_model_values() {
    let deck = "simulator lang=spectre
parameters x=0
v1 (a 0) vsource dc=1
r1 (a b) resistor r=1K
r2 (b c) resistor r=1K*(x>0 ? pow(x,-0.5) : 1)
v2 (c 0) vsource dc=x==0 ? 0 : min(ln(x),0)
op1 dc";
    let model = deck.replace("r2 (b c) resistor", "r2 (b c) rm\nmodel rm resistor");
    for input in [deck, &model] {
        let run_dc = |text: &str| success(run("dc", text, &["--probe", "v(b)"]));
        assert_eq!(run_dc(input), "v(b)\n0.5\n");
        assert_eq!(
            run_dc(&input.replace("pow(x,-0.5)", "max(1/x,2)")),
            "v(b)\n0.5\n"
        );
        for guard in [
            "if(x>0,pow(x,-1),1)",
            "1+(x && pow(x,-1))",
            "1 || pow(x,-1)",
        ] {
            assert_eq!(
                run_dc(&input.replace("x>0 ? pow(x,-0.5) : 1", guard)),
                "v(b)\n0.5\n"
            );
        }
        let active = input.replace("x=0", "x=4");
        assert_eq!(
            run_dc(&active),
            run_dc(&active.replace("pow(x,-0.5)", "0.5"))
        );
        let bad = run("op", &input.replace("x>0", "x>=0"), &[]);
        assert_eq!(bad.status.code(), Some(3), "{bad:?}");
    }
}

#[test]
fn issue_1538_conditional_source_keeps_independent_binary_calls() {
    let source = |dc, mag| {
        format!(
            "simulator lang=spectre
parameters x=0
V1 (a 0) vsource dc={dc} mag={mag}
R1 (a 0) resistor r=1K
ac1 ac start=1K stop=2K lin=2"
        )
    };
    let ac = |dc, mag| run("ac", &source(dc, mag), &["--probe", "v(a)"]);
    let expected = success(ac("1", "4"));
    for dc in [
        "1",
        "x==0 ? 1 : pow(x,-1)",
        "if(x==0,1,min(ln(x),0))",
        "1+(x && pow(x,-1))",
        "(1 || pow(x,-1))",
    ] {
        for mag in ["min(7,4,8)", "max(1,4,2)", "pow(-2,2)", "pow(-2,3)+12"] {
            assert_eq!(success(ac(dc, mag)), expected, "{dc} {mag}");
        }
        let invalid = ac(dc, "pow(-2,0.5)");
        assert_eq!(invalid.status.code(), Some(3), "{invalid:?}");
    }
}

#[test]
fn issue_1537_sampled_decks_never_default_unbound_agauss_to_the_mean() {
    let source = "simulator lang=spectre
V1 (in 0) vsource dc=1
Rtop (in out) resistor r=1K";
    let args = ["--probe", "v(out)"];
    // These expressions reach the native reader without a sampling key.
    // Even a second, valid SPICE draw must not hide a missing site.
    for load in [
        "R1 (out 0) resistor r=agauss(1000,100,1)",
        "simulator lang=spice\nR1 out 0 rm l=1 w=1\n.model rm r rsh={agauss(1000,100,1)}",
        "parameters rr=agauss(1000,100,1)\nR1 (out 0) resistor r=rr\nsimulator lang=spice\nRdraw out 0 {agauss(2k,100,1)}",
    ] {
        let deck = format!("{source}\n{load}");
        for output in [
            run("mc", &deck, &["--probe", "v(out)", "--runs", "4", "--seed", "42"]),
            run("dcmatch", &deck, &args),
        ] {
            assert_eq!(output.status.code(), Some(3), "{output:?}");
            assert!(String::from_utf8_lossy(&output.stderr).contains("sw_stat_mismatch"), "{output:?}");
        }
    }

    let sampled =
        format!("{source}\nsimulator lang=spice\n.param rr=agauss(1000,100,1)\nR1 out 0 {{rr}}");
    let draws = samples(&mc(&sampled, "v(out)", "mismatch", "4", "1"));
    assert_ne!(draws[0], draws[1]);
    let csv = success(run("dcmatch", &sampled, &args));
    let row = csv.lines().nth(1).unwrap();
    let sigma = row.split(',').nth(3).unwrap().parse::<f64>().unwrap();
    assert!((sigma - 0.025).abs() < 1e-10, "{csv}");
}
