//! Check the public CLI with small, self-contained foundry-style decks.
#![forbid(unsafe_code)]

use crate::cold_cli::Bench;
use std::fs;

const DC: &[&str] = &["dc", "--netlist", "top.scs", "--probe", "v(out)"];

fn deck(b: &Bench, src: &str) {
    fs::write(b.0.join("top.scs"), src).unwrap();
}

fn rejected(b: &Bench, site: &str, message: &str) {
    let output = b.run(DC, false);
    let error = std::str::from_utf8(&output.stderr).unwrap();
    assert_eq!(output.status.code(), Some(3), "{error}");
    assert!(output.stdout.is_empty(), "{output:?}");
    assert!(
        !error.contains("panicked") && !error.contains("<translated-spectre>"),
        "{error}"
    );
    assert!(
        error.contains(site) && error.contains(message),
        "expected {site} and {message}, got {error}"
    );
}

#[test]
fn mixed_languages_inline_cell_and_continuations_match_spice_byte_for_byte() {
    let b = Bench::new();
    deck(
        &b,
        r#"/* simulator lang=spice
           ends bogus */
simulator /* process */ lang = spectre
* unmatched comment markers here /* {
parameters unit=1k factor=(1M / 1k) \ // multiplication follows
  * 1m
inline subckt tap (p
+ n) // two terminals
parameters copies=1
tap (p n) resistor r=unit /* ohms */ * copies
ends tap
simulator lang=spice
.param supply=2000M ; milli in SPICE
V1 in 0 {supply}
R1 in out
+ 1k $ load
simulator lang=spectre /* ; // back to SI */ // keep the next line
cell (out 0) tap copies=factor
run dc
"#,
    );
    b.deck("V1 in 0 2\nR1 in out 1k\nR2 out 0 1k");
    let reference = b.ok(&["dc", "--netlist", "case.sp", "--probe", "v(out)"]);
    assert_eq!(reference, "v(out)\n1\n");
    for _ in 0..3 {
        assert_eq!(b.ok(DC), reference);
    }
}

#[test]
fn initial_condition_overrides_nodeset_with_both_locations() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre
parameters init=750m
load (out 0) resistor r=1k
store (out 0) capacitor c=1p
nodeset out=200m
ic out=init
run tran step=1n stop=2n skipdc=yes",
    );
    let trace = |file| b.run(&["sim", "--netlist", file, "--probe", "v(out)"], true);
    let output = trace("top.scs");
    let warning = std::str::from_utf8(&output.stderr).unwrap();
    for detail in ["top.scs:5:", "top.scs:6", ".ic=0.75 overrides .nodeset=0.2"] {
        assert!(warning.contains(detail), "{warning}");
    }
    b.deck("R1 out 0 1k\nC1 out 0 1p\n.ic V(out)=0.75\n.tran 1n 2n UIC");
    assert_eq!(output.stdout, trace("case.sp").stdout);
}

#[test]
fn positional_behavioral_pins_match_grouped_pins() {
    let b = Bench::new();
    for (pins, law, expected) in [
        ("p 0", "bsource v=max(v(b),0)*2", "1"),
        ("0 p", "bsource i=v(b)*1m", "0.5"),
        ("a p a 0", "relay vt1=0 vt2=1 rclosed=1k", "0.5"),
    ] {
        for terminals in [pins.to_owned(), format!("({pins})")] {
            deck(
                &b,
                &format!(
                    "simulator lang=spectre
drive (a 0) vsource dc=1
r1 (a b) resistor r=1k
r2 (b 0) resistor r=1k
subckt cell (a b p)
dut {terminals} {law}
ends cell
x (a b out) cell
load (out 0) resistor r=1k"
                ),
            );
            assert_eq!(b.ok(DC), format!("v(out)\n{expected}\n"));
        }
    }
}

#[test]
fn mtline_sweeps_replace_loss_aliases_on_instances_and_named_models() {
    let b = Bench::new();
    let ac = &["ac", "top.scs", "--probe", "v(out)"];
    for (master, model) in [("mtline", ""), ("cable", "model cable mtline")] {
        for (alias, key, value) in [("rskin", "rs", "1m"), ("gdloss", "gd", "1p")] {
            for (original, swept) in [(alias, key), (key, alias)] {
                let src = format!(
                    "simulator lang=spectre
drive (a 0) vsource mag=1
r1 (a in) resistor r=50
wire (in out 0 0) {master} len=0.5 l=[250n] c=[100p] {original}=[{value}]
{model}
r2 (out 0) resistor r=50
s sweep dev=wire param={swept} values=[0 {value}] {{
    response ac freq=1G
}}"
                );
                deck(&b, &src);
                let csv = b.ok(ac);
                deck(&b, &src.replacen(original, swept, 1));
                assert_eq!(csv, b.ok(ac));
                assert!(csv.starts_with(&format!("wire_{swept},")), "{csv}");
                deck(&b, &src.replace("len=0.5", &format!("len=0.5 {swept}=[0]")));
                assert!(b.error(ac).contains("duplicate mtline parameter"));
            }
        }
    }
}

#[test]
fn subcircuit_named_mtline_keeps_independent_loss_parameters() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre
subckt mtline (p) rs=0 rskin=0
drive (p 0) vsource dc=rs+rskin
ends mtline
u (out) mtline rs=1 rskin=2
s sweep dev=u param=rs values=[2 5] {
    bias dc
}",
    );
    assert_eq!(b.ok(DC), "u_rs,v(out)\n2,4\n5,7\n");
}

#[test]
fn compact_global_node_assignments_preserve_value_comparisons() {
    let b = Bench::new();
    let source = "simulator lang=spectre
global 0 vdd!
parameters k=2
r1 (vdd! 0) resistor r=1k
r2 (other 0) resistor r=1k
c (vdd! 0) capacitor c=1n
nodeset other=1 vdd!= 0.3
ic vdd!=(k!=1)*0.5 other=k!=1
tr tran stop=1u step=0.1u";
    let trace = |src| {
        deck(&b, src);
        b.run(&["sim", "top.scs", "--probe", "v(vdd!)"], true)
    };
    let compact = trace(source);
    let spaced = trace(&source.replace("vdd!=", "vdd! ="));
    assert_eq!(compact.stdout, spaced.stdout);
    assert!(String::from_utf8_lossy(&compact.stderr).contains(".ic=0.5 overrides .nodeset=0.3"));
}

#[test]
fn direct_transient_keeps_initial_conditions_and_saves_on_analysis_named_nets() {
    let b = Bench::new();
    for node in ["op", "dc", "ac", "sp", "tran", "noise", "pss"] {
        deck(
            &b,
            &format!(
                "simulator lang=spectre
drive (in 0) vsource dc=0
r (in {node}) resistor r=1k
c ({node} 0) capacitor c=1u
nodeset {node}=3
ic {node}=3
save {node}
tr tran stop=1m step=500u maxstep=1u"
            ),
        );
        b.ok(&["top.scs", "-o", "trace.csv"]);
        let csv = b.text("trace.csv");
        assert!(
            csv.starts_with(&format!("time_s,v({node})\n0,3\n")),
            "{csv}"
        );
        assert_eq!(csv.lines().count(), 4, "{csv}");
    }
}

#[test]
fn op_accepts_ade_report_options_and_only_unity_scalem() {
    let b = Bench::new();
    let circuit = "V1 (in 0) vsource dc=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=1k";
    let solver = "reltol=1e-3 vabstol=1e-6 iabstol=1e-12 temp=27 tnom=27 scale=1 gmin=1e-12";
    let ade = r#"psfversion="1.1.0" rforce=1 maxnotes=5 maxwarns=5 digits=5 cols=80 pivrel=1e-3 sensfile="../psf/sens.output" checklimitdest=psf"#;
    let input = |extra: &str| {
        format!("simulator lang=spectre\nsimulatorOptions options {solver} {extra}\n{circuit}")
    };
    deck(&b, &input(""));
    let expected = b.ok(&["op", "top.scs", "--threads", "1"]);
    deck(&b, &input(&format!("{ade} scalem=1.0")));
    b.ok(&["compat", "top.scs"]);
    for threads in ["1", "4", "8"] {
        assert_eq!(b.ok(&["op", "top.scs", "--threads", threads]), expected);
    }
    for bad in ["scalem=0.1", "scalem=2", "rseries=10"] {
        deck(&b, &input(&format!("{ade} {bad}")));
        let output = b.run(&["op", "top.scs"], false);
        let error = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(3), "{error}");
        assert!(output.stdout.is_empty());
        assert!(
            error.contains("top.scs:2:") && error.contains(bad.split('=').next().unwrap()),
            "{error}"
        );
    }
}

#[test]
fn compat_reports_independent_spectre_statement_failures() {
    let b = Bench::new();
    deck(
        &b,
        r#"simulator lang=spectre
drive (in 0) vsource dc=1
r (in out) resistor r=1k
c (out 0) capacitor c=1n
opts options reltol=1e-3 digits=5 maxnotes=5
dcOp dc write="spectre.dc" maxiters=150
tr tran stop=3u write="spectre.ic"
modelParameter info what=models where=rawfile"#,
    );
    let output = b.run(&["compat", "top.scs", "--json"], false);
    assert_eq!(output.status.code(), Some(3));
    let report = crate::json::parse(std::str::from_utf8(&output.stdout).unwrap());
    let summary = &report["summary"];
    assert_eq!(summary["unsupported_count"].number(), 3.);
    assert_eq!(summary["silent_ignores"].number(), 0.);
    let cards = summary["cards"].array();
    assert_eq!(cards.len(), 8);
    for card in &cards[..5] {
        assert_eq!(card["status"].string(), "supported");
    }
    for card in &cards[5..] {
        assert_eq!(card["status"].string(), "unsupported");
        assert!(!card["diagnostic"].string().is_empty());
        assert_ne!(card["suggestion"].string(), "No change required.");
    }
}

#[test]
fn compat_reports_bad_primitive_and_analysis_arguments_at_include_sites() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre
parameters x=2
drive (in 0) vsource dc=1 mag=1
include \"part.scs\"
subckt relay (p gnd)
r (p gnd) resistor r=1k
ends relay",
    );
    fs::write(
        b.0.join("part.scs"),
        "u (in 0) relay
load (in 0) resistor r=1k extra=1
n (in 0) noise iprobe=drive freq=1G
+ extra=1
save in
save v(*)
nodeset in=
ic in=1 missing
ic in=(x!=1)*0.5",
    )
    .unwrap();
    let output = b.run(&["compat", "top.scs"], false);
    let report = std::str::from_utf8(&output.stdout).unwrap();
    assert!(report.contains("part.scs:1 supported u"), "{report}");
    assert!(report.contains("part.scs:2 unsupported load"), "{report}");
    assert!(report.contains("part.scs:3 unsupported n"), "{report}");
    assert!(report.contains("part.scs:5 supported save"), "{report}");
    assert!(report.contains("part.scs:6 unsupported save"), "{report}");
    assert!(
        report.contains("part.scs:7 unsupported nodeset"),
        "{report}"
    );
    assert!(report.contains("part.scs:8 unsupported ic"), "{report}");
    assert!(report.contains("part.scs:9 supported ic"), "{report}");
    assert!(
        report.contains("5 unsupported, 0 silent ignores"),
        "{report}"
    );
}

#[test]
fn bare_options_is_a_no_op() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre
opts options
drive (out 0) vsource dc=1",
    );
    let output = b.run(DC, true);
    assert_eq!(output.stdout, b"v(out)\n1\n");
    assert!(output.stderr.is_empty(), "{output:?}");
}

#[test]
fn options_can_be_a_parameter_or_subcircuit_name() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre
parameters options = 2
subckt options (p)
drive (p 0) vsource dc=max(options,1)
ends options
u (out) options",
    );
    assert_eq!(b.ok(DC), "v(out)\n2\n");
}

#[test]
fn scalar_expressions_use_case_sensitive_scales_across_alter_epochs() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre
parameters base=1 small=1f/1e-15+1p/1e-12+1n/1e-9+1u/1e-6
+ large=1m/1e-3+1k/1e3+1M/1e6+1G/1e9+1T/1e12
drive (out 0) vsource dc=base*(small+large)
opts options save=selected temp=27
run dc
fast alter param=base value=2",
    );
    assert_eq!(b.ok(DC), "alter,v(out)\n0,9\n1,18\n");
}

#[test]
fn selected_section_and_quoted_relative_paths_keep_the_callers_language() {
    let b = Bench::new();
    fs::create_dir(b.0.join("pdk files")).unwrap();
    fs::write(
        b.0.join("pdk files/device [1]=a.scs"),
        "simulator lang=spice\n.param bias=2500M",
    )
    .unwrap();
    let library = b.0.join("pdk files/corners.scs");
    fs::write(
        &library,
        r#"library test
section ss
include "absent.scs"
endsection ss
section tt
include ".//device [1]=a.scs" /* section=ss */
endsection tt
endlibrary test"#,
    )
    .unwrap();
    let source = r#"simulator lang=spectre
include "pdk files/corners.scs" // keep this path
+ section = tt
drive (out 0) vsource dc=bias"#;
    deck(&b, source);
    assert_eq!(b.ok(DC), "v(out)\n2.5\n");
    deck(&b, &source.replace("= tt", "= ff"));
    rejected(&b, "top.scs:2:", "missing section ff");
    deck(&b, source);
    for (contents, site, detail) in [
        (
            "section tt\nparameters bias=1",
            "corners.scs:1:",
            "unclosed",
        ),
        ("section tt\nendsection ff", "corners.scs:2:", "endsection"),
        (
            "section tt\nendsection\nsection tt\nendsection",
            "corners.scs:3:",
            "duplicate section",
        ),
        (
            "section tt\nahdl_include \"model.va\"\nendsection",
            "corners.scs:2:",
            "ahdl_include",
        ),
    ] {
        fs::write(&library, contents).unwrap();
        rejected(&b, site, detail);
    }
}

const FIRST: &str = "lmin=0 lmax=3u wmin=0 wmax=edge vto=.4 kp=100u";
const SECOND: &str = "lmin=0 lmax=3u wmin=edge wmax=4u vto=.4 kp=300u";

#[test]
fn native_bin_blocks_select_both_sides_of_a_shared_edge_in_local_scope() {
    let b = Bench::new();
    let current = |models: &str, width: &str, master: &str| {
        deck(
            &b,
            &format!(
                "simulator lang=spectre
Vd (d 0) vsource dc=.2
Vg (g 0) vsource dc=1
cell (d g) transistor
subckt transistor (dr gate)
parameters edge=2u
fet (dr gate 0 0) {master} w={width} l=1u
{models}
ends transistor
op1 dc"
            ),
        );
        b.ok(&["dc", "--netlist", "top.scs", "--probe", "i(vd)"])
    };
    let numbered = format!("model nch.1 mos1 {FIRST}\nmodel nch.2 mos1 {SECOND}");
    let block = format!("model nch mos1 {{ // sizes\n1: {FIRST}\n2: {SECOND}\n}}");
    for (width, selected, other) in [("1u", "nch.1", "nch.2"), ("2u", "nch.2", "nch.1")] {
        let expected = current(&numbered, width, selected);
        assert_ne!(expected, current(&numbered, width, other));
        assert_eq!(current(&block, width, "nch"), expected);
        b.ok(&["compat", "top.scs"]);
        let compact = format!("model nch mos1 {{ 1: {FIRST} 2: {SECOND} }}");
        assert_eq!(current(&compact, width, "nch"), expected);
        let comparison = compact.replace("lmin=0", "lmin=edge < 1u");
        assert_eq!(current(&comparison, width, "nch"), expected);
        let conditional = compact.replace("lmin=0", "lmin=(edge>1u)? 0 : 2u");
        assert_eq!(current(&conditional, width, "nch"), expected);
        let grouped = compact.replacen("lmin=0", "lmin=(edge>1u)? (0):2u", 1);
        assert_eq!(current(&grouped, width, "nch"), expected);
        let continued = format!("model nch mos1 type=n\n{{\n1 : {FIRST}\n2:{SECOND}\n}}")
            .replace("wmax=edge", "wmax={2*1u}")
            .replace("vto=.4", "\\ // threshold\n vto=.4")
            .replace(" kp=", "\n+ kp=");
        assert_eq!(current(&continued, width, "nch"), expected);
    }
}

#[test]
fn altergroup_replaces_binned_sections_without_moving_the_following_devices() {
    let b = Bench::new();
    deck(
        &b,
        r#"simulator lang=spectre
parameters edge=2u
include "models.scs" section=tt
Vd (d 0) vsource dc=.2
Vg (g 0) vsource dc=1
fet (d g 0 0) nch w=2u l=1u
op1 dc
faster altergroup {
include "models.scs" section=ff
}"#,
    );
    let run = |models: &str| {
        let fast = models.replace("300u", "600u");
        fs::write(
            b.0.join("models.scs"),
            format!("section tt\n{models}\nendsection tt\nsection ff\n{fast}\nendsection ff"),
        )
        .unwrap();
        b.ok(&["dc", "--netlist", "top.scs", "--probe", "i(vd)"])
    };
    let reference = run(&format!(
        "model nch.1 mos1 {FIRST}\nmodel nch.2 mos1 {SECOND}"
    ));
    let currents: Vec<f64> = reference
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(currents.len(), 2);
    assert!((currents[0] + 60e-6).abs() < 1e-12 && (currents[1] + 120e-6).abs() < 1e-12);
    let conditional = SECOND
        .replace("kp=300u", "kp=300u * (edge > 1u ? 1 : 2)")
        .replace("vto=.4", "vto=edge > 1u ? .4 : .5");
    let block = format!("model nch mos1 {{\n1: {FIRST}\n2: {conditional}\n}}");
    assert_eq!(run(&block), reference);
    assert_eq!(run(&block.replace('\n', " ")), reference);
}

#[test]
fn malformed_models_report_the_bad_bin_or_the_unclosed_header() {
    let b = Bench::new();
    deck(
        &b,
        "simulator lang=spectre\nparameters edge=2u\ninclude \"models.scs\" section=tt\nV (out 0) vsource dc=1",
    );
    for (body, site, reason) in [
        ("1: lmin=0".to_owned(), "models.scs:2:", "unclosed"),
        ("}".to_owned(), "models.scs:2:", "empty"),
        (
            format!("1: {FIRST}\n1: {SECOND}\n}}"),
            "models.scs:4:",
            "duplicate",
        ),
        ("1: lmin=0 wmax=1u\n}".to_owned(), "models.scs:3:", "lmax"),
        (format!("one: {FIRST}\n}}"), "models.scs:3:", "bin"),
        (format!("1: {FIRST}\n}} bad"), "models.scs:4:", "brace"),
        (
            format!("1: {FIRST} junk\n}}"),
            "models.scs:3:",
            "expression",
        ),
        (format!("1: {FIRST} *\n}}"), "models.scs:3:", "expression"),
    ] {
        fs::write(
            b.0.join("models.scs"),
            format!("section tt\nmodel nch mos1 {{\n{body}\nendsection"),
        )
        .unwrap();
        rejected(&b, site, reason);
    }
}

#[test]
fn malformed_scopes_and_directives_fail_before_specialization() {
    let b = Bench::new();
    for (body, site, reason) in [
        ("ends stray", "top.scs:3:", "ends"),
        ("subckt (p)\nends", "top.scs:3:", "name"),
        ("subckt cell (p)", "top.scs:3:", "ends"),
        (
            "inline subckt cell (p)\ncell (p 0) resistor r=1k",
            "top.scs:3:",
            "ends",
        ),
        ("subckt Cell (p)\nends cell", "top.scs:4:", "ends Cell"),
        ("inline subckt x (p)\nends x", "top.scs:3:", "primary"),
        (
            "subckt x (p)\nahdl_include \"unavailable.va\"\nends",
            "top.scs:4:",
            "ahdl_include",
        ),
        ("subckt x (p)\nic p=\nends", "top.scs:4:", "missing"),
        (
            "subckt x (p)\nr (p 0) resistor r={1k\nends",
            "top.scs:4:",
            "unclosed",
        ),
        (
            "subckt Cell (p)\nsimulator lang=spice\n.ends other",
            "top.scs:5:",
            "Cell",
        ),
        (
            "subckt outer (p)\nsubckt inner (q)\nends outer",
            "top.scs:5:",
            "inner",
        ),
        ("}", "top.scs:3:", "brace"),
        (
            "s sweep param=x values=[0 1] {\nrun dc",
            "top.scs:3:",
            "closing brace",
        ),
        ("if (1) {", "top.scs:3:", "unclosed"),
        ("a altergroup {\nparameters x=1", "top.scs:3:", "unclosed"),
        ("/* unfinished", "top.scs:3:", "unclosed block comment"),
        ("parameters x=1 \\", "top.scs:3:", "dangling continuation"),
        ("include \"unclosed", "top.scs:3:", "unterminated quoted"),
        ("simulator lang=other", "top.scs:3:", "simulator"),
        ("bad options reltol=", "top.scs:3:", "reltol"),
        ("bad options temp=27 temp=42", "top.scs:3:", "duplicate"),
        ("nodeset out=", "top.scs:3:", "out"),
        ("ic out=", "top.scs:3:", "out"),
        ("nodeset out=[1", "top.scs:3:", "unclosed"),
        ("ic out=)", "top.scs:3:", "unmatched"),
        ("ic out=\"1", "top.scs:3:", "unclosed"),
        ("parameters x=1T1T", "top.scs:3:", "missing operator"),
        (
            "subckt c (p) width=1bad\nends c",
            "top.scs:3:",
            "scale factor",
        ),
    ] {
        deck(
            &b,
            &format!("simulator lang=spectre\ndrive (out 0) vsource dc=max(1,0)\n{body}"),
        );
        rejected(&b, site, reason);
    }
}

#[test]
fn escaped_initial_nodes_use_the_same_names_as_terminals_and_saves() {
    let b = Bench::new();
    for (node, public) in [(r"d\<0\>", "d<0>"), (r"d\-", "d-"), (r"d\+", "d+")] {
        for separator in ["=", " = "] {
            deck(
                &b,
                &format!(
                    r"simulator lang=spectre
parameters k=2
r1 ({node} 0) resistor r=1k
r2 (aux 0) resistor r=1k
c1 ({node} 0) capacitor c=1n
nodeset {node}{separator}0.3 aux=k>=1
ic aux=0 {node}{separator}(k>=1)*0.1
save {node}
tr tran stop=1u step=1u"
                ),
            );
            let run = b.run(&["top.scs", "-o", "trace.csv"], true);
            assert!(String::from_utf8_lossy(&run.stderr).contains(".ic=0.1 overrides .nodeset=0.3"));
            let csv = b.text("trace.csv");
            assert!(
                csv.starts_with(&format!("time_s,v({public})\n0,0.1\n")),
                "{csv}"
            );
        }
    }
}

#[test]
fn spectre_rf_and_power_reports_use_public_instance_names() {
    let b = Bench::new();
    let circuit = "simulator lang=spectre
drive (in 0) vsource type=sine dc=1 ampl=0.1 freq=10M mag=1
ser (in out) resistor r=1k
load (out 0) resistor r=3k
hold (out 0) capacitor c=1p";
    deck(&b, circuit);
    let noise = b.ok(&[
        "noise", "top.scs", "--probe", "v(out)", "--source", "drive", "--sens", "--start", "1meg",
    ]);
    deck(&b, &format!("{circuit}\nrf1 (out 0) port num=1 r=50"));
    let sp = b.ok(&["sp", "top.scs", "--sens", "--start", "1meg", "--json"]);
    for rows in [noise, sp] {
        assert!(
            rows.contains("\"drive.dc\"") && !rows.contains("v__drive"),
            "{rows}"
        );
    }
    deck(
        &b,
        &format!("{circuit}\ntr tran stop=100n step=1n maxstep=1n"),
    );
    let power = b.ok(&[
        "pss",
        "--poincare",
        "top.scs",
        "--period",
        "100n",
        "--power-breakdown",
    ]);
    assert!(power.contains("\ndrive,"), "{power}");
    deck(
        &b,
        "simulator lang=spectre
V1 (in 0) vsource dc=1 mag=1
R1 (in a) resistor r=50
W1 (a out 0 0) mtline len=0.3 r=[5] l=[250n] g=[1u] c=[100p]
R2 (out 0) resistor r=1k",
    );
    for [flag, value] in [["--top-k", "5"], ["--group-by", "instance"]] {
        let rows = b.ok(&[
            "noise", "top.scs", "--probe", "v(out)", "--source", "V1", "--start", "1meg", flag,
            value,
        ]);
        assert!(rows.contains("\"w1\"") && !rows.contains("n__w1"), "{rows}");
    }
}
