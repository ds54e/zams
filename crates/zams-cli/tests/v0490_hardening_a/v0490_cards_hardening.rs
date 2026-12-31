//! Exercise logical SPICE cards through the CLI.
#![forbid(unsafe_code)]

use crate::{cold_cli::Bench, json};
use std::fs;

const RC: &str = "Vin in 0 1 AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1p";

fn input_error(b: &Bench, args: &[&str], site: &str, reason: &str) -> json::Json {
    let out = b.command(args).arg("--json").output().unwrap();
    let log = String::from_utf8(out.stderr).unwrap();
    let text = String::from_utf8(out.stdout).unwrap();
    let deck = b.text("case.sp");
    assert_eq!(out.status.code(), Some(3), "{deck}\n{log}\n{text}");
    assert!(!log.contains("panicked"), "{log}");
    let report = json::parse(&text);
    assert_eq!(report["status"].string(), "ERROR");
    assert_eq!(report["exit_code"].number(), 3.);
    assert!(
        report["diagnostics"].array().iter().any(|d| {
            let message = d["message"].string();
            d["code"].string() == "INPUT" && message.contains(site) && message.contains(reason)
        }),
        "{deck}\n{text}"
    );
    if args.contains(&"failed.csv") {
        assert!(report["artifacts"].array().is_empty(), "{text}");
        assert!(!b.0.join("failed.csv").exists(), "{deck}");
    }
    report
}

fn reject(cases: &[(&str, &str)], suffix: &str) {
    let b = Bench::new();
    for (card, reason) in cases {
        b.deck(&format!("{RC}\n{card}{suffix}"));
        input_error(&b, &["case.sp", "-o", "failed.csv"], "case.sp:6:", reason);
    }
}

#[test]
fn issue_1581_scoped_saves_and_hb_readouts_rebind_globals() {
    let b = Bench::new();
    let cell = "V1 in 0 1\nV2 vg 0 0.7\nX1 in c\n.subckt c p\nR1 p m 1k\nR2 m vg 1k";
    b.deck(&format!(
        "{cell}\n.save v(vg) v(m)\n.ends\n.global vg\n.tran 10n 20n"
    ));
    b.ok(&["case.sp", "-o", "save.csv"]);
    let csv = b.text("save.csv");
    assert!(csv.contains("v(vg),v(x1.m)"), "{csv}");
    assert_eq!(csv.lines().nth(1).unwrap().split(',').nth(1), Some("0.7"));

    let tank = ".global vg\nV1 in 0 SIN(0 0.1 1meg)\nRg vg 0 1k\nX1 in c\n.subckt c p\nR1 p vg 1k\nC1 vg 0 100p\nD1 vg 0 dm";
    let card = ".hbnoise v(vg) lin 1 1k 1k";
    let tail = ".model dm d(is=1e-14)\n.hb 1meg 5";
    b.deck(&format!("{tank}\n{card}\n.ends\n{tail}"));
    let inside = b.ok(&["hb", "case.sp"]);
    b.deck(&format!("{tank}\n.ends\n{card}\n{tail}"));
    assert_eq!(inside, b.ok(&["hb", "case.sp"]));
}

#[test]
fn spice_instance_parameters_use_caller_scope_and_only_flat_ends_can_warn() {
    let b = Bench::new();
    let body = ".param w=2u l=1u
.option parhier=local
.subckt cell d w=1u l=2u
M1 d d 0 0 n w=w l=l// local geometry
.ends typo
.model n nmos level=1 vto=0.5 kp=1m // inline
V1 d 0 1
X1 d cell w=w l=l
.op";
    b.deck(body);
    let out = b.run(&["op", "case.sp"], true);
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(
        log.contains("warning:")
            && log.contains(".ends typo does not match .subckt cell")
            && log.contains("closing cell"),
        "{log}"
    );
    b.deck(
        &body
            .replace(".ends typo", ".ends cell")
            .replace("X1 d cell w=w l=l", "X1 d cell w=2u l=1u"),
    );
    assert_eq!(out.stdout, b.run(&["op", "case.sp"], true).stdout);
    b.deck(
        &body
            .replace(".subckt cell", ".subckt outer d\n.subckt cell")
            .replace(".ends typo", ".ends typo\n.ends outer"),
    );
    input_error(
        &b,
        &["op", "case.sp"],
        "case.sp:7:",
        ".ends typo does not match .subckt cell",
    );
    b.deck(&body.replace("w=2u", "w=w"));
    input_error(
        &b,
        &["op", "case.sp"],
        "case.sp:2:",
        ".param dependency cycle: w -> w",
    );
}

#[test]
fn transient_windows_require_complete_finite_operands() {
    reject(
        &[
            (".tran", "TSTEP TSTOP"),
            (".TrAn 1n", "TSTEP TSTOP"),
            (".tran 0 4n", "tstep"),
            (".tran -1n 4n", "tstep"),
            (".tran 1n -4n", "tstop"),
            (".tran 1n 0", "tstop"),
            (".tran NaN 4n", "non-finite"),
            (".tran 1n +Inf", "non-finite"),
            (".tran 1n 1e999", "non-finite"),
            (".tran 1n 4n -1n", "tstart"),
            (".tran 1n 4n 4n", "tstart"),
            (".tran 1n 4n 0 0", "tmax"),
            (".tran 1n 4n 0 -1p", "tmax"),
            (".tran 1n 4n 0 1p 2p", "invalid transient window"),
            (".tran 1n 4n uic UIC", "duplicate"),
            (".tran 1n {4n / 0}", "division by zero"),
            (".tran 1n {4n", "unclosed"),
            (".tran 1z 4n", "unknown SPICE suffix"),
            (".tran 1e+ 4n", "exponent"),
        ],
        "",
    );
}

#[test]
fn dc_and_ac_sweeps_check_both_axes_and_bounds() {
    reject(
        &[
            (".dc", "SOURCE"),
            (".dc Vin 0 1", "INCREMENT"),
            (".dc Vin LIST", "at least one"),
            (".dc Vin 0 1 0", "nonzero"),
            (".dc Vin 0 1 -1", "ascending"),
            (".dc Vin 1 0 1", "descending"),
            (".dc Vin 0 1 NaN", "non-finite"),
            (".dc Vin 0 Inf 1", "non-finite"),
            (".dc Vin 0 1 1 Vx 2 0 1", "descending"),
            (".dc Vin 0 1 1 VIN 0 1 1", "distinct"),
            (".dc Vin 0 1 1 extra", "INCREMENT"),
            (".ac", "COUNT START STOP"),
            (".ac dec 1 1", "COUNT START STOP"),
            (".ac log 1 1 10", "LIN"),
            (".ac lin 2 0 1k extra", "COUNT START STOP"),
            (".ac lin 0 1 10", "positive integer"),
            (".ac oct 1.5 1 10", "positive integer"),
            (".ac dec 2 0 10", "positive START"),
            (".ac lin 2 0 0", "positive"),
            (".ac lin 2 1 -1", "frequency"),
            (".ac lin 2 1 1e999", "non-finite"),
        ],
        "",
    );
}

#[test]
fn startup_options_and_step_errors_are_located() {
    reject(
        &[
            (".ic", "V(node)"),
            (".ic v(out,0)=1", "single-node"),
            (".ic v(out)=", "missing value"),
            (".IC v(out)=0 V(OUT)=1", "conflicting .ic"),
            (".ic v(out)=1e999", "non-finite"),
            (".nodeset", "V(node)"),
            (".nodeset v(out) 1", "missing '='"),
            (".nodeset v(out)=0,", "after ','"),
            (".nodeset v(out)=0 V(Out)=1", "conflicting .nodeset"),
            (".options", "expected at least one"),
            (".option reltol=", "missing expression"),
            (".options acct=", "missing expression"),
            (
                ".options reltol= abstol=1p",
                "missing expression for reltol",
            ),
            (".options reltol=NaN", "non-finite"),
            (".options badflag=1", "unknown .options"),
            (".options savecurrents=maybe", "boolean"),
            (".options parhier=local PARHIER=global", "duplicate"),
            (".temp", "at least one"),
            (".temp 25 -273.15", "absolute zero"),
            (".step", "missing .step"),
            (".step Vin list", "empty LIST"),
            (".step Vin 0 1 0", "nonzero"),
            (".step Vin 0 1 -1", "toward STOP"),
            (".step Vin 0 1 1 2", "START STOP INCREMENT"),
            (".step Vin 0 1 1e999", "non-finite"),
            (".step dec Vin 1 2 -1", "positive integer"),
        ],
        "\n.tran 1n 2n",
    );
}

#[test]
fn empty_fields_cannot_shift_a_limit_or_shorten_a_list() {
    reject(
        &[
            (".tran 1n,4n,,100p", ".tran"),
            (".tran ,1n 4n", ".tran"),
            (".dc Vin 0, ,1,1", ".dc"),
            (".ac LIN 2,0,1k,", ".ac"),
            (".noise v(out,0) Vin lin 2 1,,10", ".noise"),
            (".op ,", ".op"),
            (".sp lin 1 1,,2", ".sp"),
            (".sens v(out,0),,DC", ".sens"),
            (".tran 1n 4n monte=,1", "monte"),
            (".pss fund=1meg harms=,1", "harms"),
        ],
        "",
    );
    reject(
        &[
            (".temp 25,,75", ".temp"),
            (".step Vin list 0, ,1", ".step"),
            (".options reltol=,1m", "reltol"),
            (".option method=trap,,abstol=1p", ".option"),
        ],
        "\n.tran 1n 2n",
    );
}

#[test]
fn malformed_output_requests_cannot_hide_behind_valid_vectors() {
    reject(
        &[
            (".save", "at least one signal"),
            (".save tran", "at least one signal"),
            (".save v(out),,i(vin)", "empty probe"),
            (".save v(out)\n+ V(in,)", "reference node"),
            (".save v(out) @r1[[i]", ".save"),
            (".print tran v(out) lx1()", ".print"),
            (".probe v(out) @r1[]", ".probe"),
            (".save @m1..m[gm]", ".save"),
            (".probe v(out) i(vin,vin)", "exactly one branch"),
            (".probe v(out) =", ".probe"),
            (".probe v(out) ()", ".probe"),
            (".probe v(out) p()", ".probe"),
            (".probe v(out) vdb(out,)", ".probe"),
            (".probe v(out) custom(a,,b)", ".probe"),
            (".probe tran v(out) bogus", "unknown signal"),
            (".probe tran,", ".probe"),
            (".output_card .save v(out)", "reserved directive"),
            (".control_block", "reserved directive"),
        ],
        "\n.tran 1n 2n",
    );
    let b = Bench::new();
    b.deck(&format!("{RC}\n.probe v(out) @r1[]\n.tran 1n 2n"));
    input_error(
        &b,
        &["sim", "--netlist", "case.sp", "--probe", "v(out)"],
        "case.sp:6:",
        ".probe",
    );
}

#[test]
fn auxiliary_analyses_reject_missing_conflicting_or_extra_fields() {
    reject(
        &[
            (".op extra", ".op"),
            (".noise v(out,) Vin lin 2 1 10", "reference node"),
            (".noise v(out) Vin dec 2 0 10", "positive"),
            (
                ".noise v(out) Vin lin 2 1qHz 1MeGHz",
                "unknown SPICE suffix",
            ),
            (".noise v(out) Vin lin 2 1kHz 1MeGHzX", "invalid number"),
            (".sens v(out) ac lin 2 1kHz 1e999Hz", "finite"),
            (".pss fund=1meg", "harms"),
            (".pss harms= fund=1meg", "missing harms"),
            (".pss fund=1meg harms=1 HARMS=2", "duplicate harms"),
            (".tran 1n 2n monte=1 MONTE=2", "duplicate monte"),
            (".ac lin 2 0 1k sweep data=", "missing data"),
            (".hb 1meg 3 extra", ".hb"),
            (".hb -1 3", "positive fundamental"),
            (".pnoise v(out) lin 2 1", "count start stop"),
            (".pstb vp lin 2 1 10", ".pstb"),
            (".sp lin 1 1 2 mode=ss MODE=mm", "duplicate SP mode"),
            (".sens v(out) dc extra", ".sens"),
        ],
        "",
    );
    let b = Bench::new();
    for args in ["v(out) Vin extra", "v(out) Vin,"] {
        b.deck(&format!("{RC}\n.pz {args}"));
        input_error(&b, &["ac", "--pz", "case.sp"], "case.sp:6:", ".pz");
    }
}

#[test]
fn cached_includes_diagnose_the_first_physical_line_after_folding() {
    let b = Bench::new();
    b.deck("+ orphan\n.op");
    input_error(&b, &["case.sp"], "case.sp:2:", "unexpected continuation");
    b.deck(&format!("{RC}\n.include timing.inc"));
    fs::write(
        b.0.join("timing.inc"),
        "* timing\r\n.TRan 1n,4n,\r\n+ ,100p\r\n",
    )
    .unwrap();
    for _ in 0..2 {
        input_error(&b, &["case.sp"], "timing.inc:2:", ".tran");
    }
}

#[test]
fn malformed_alter_cases_cannot_publish_a_partial_batch() {
    let b = Bench::new();
    for (edits, site, reason) in [
        (".tran 1n,4n,,100p", "case.sp:8:", ".tran"),
        (
            ".step vin list 1 2\n.step VIN list 3 4",
            "case.sp:9:",
            "duplicate sweep axis",
        ),
    ] {
        b.deck(&format!("{RC}\n.tran 1n 3n\n.alter corner\n{edits}"));
        input_error(&b, &["case.sp", "-o", "failed.csv"], site, reason);
    }
}

#[test]
fn late_numeric_alter_failure_marks_completed_rows_incomplete() {
    let b = Bench::new();
    b.deck(&format!("{RC}\n.tran 1n 3n\n.alter corner\n.tran 1n 0"));
    // The batch contract retains completed rows if evaluation fails later.
    let report = input_error(&b, &["case.sp", "-o", "prefix.csv"], "case.sp:8:", "tstop");
    let artifacts = report["artifacts"].array();
    assert_eq!(artifacts.len(), 1);
    assert!(matches!(artifacts[0]["complete"], json::Json::False));
    let csv = b.text("prefix.csv");
    assert!(csv.starts_with("alter,time_s,"));
    assert_eq!(csv.lines().count(), 5);
    assert!(csv.lines().skip(1).all(|row| row.starts_with("0,")));
}

#[test]
fn selected_constant_branches_reject_empty_operands() {
    let b = Bench::new();
    b.deck(&format!("{RC}\n.if 1\n.tran 1n,4n,,100p\n.endif"));
    input_error(&b, &["sim", "--netlist", "case.sp"], "case.sp:7:", ".tran");
    b.deck(&format!(
        "{RC}\n.if 0\n.else\n.options reltol=,1m\n.endif\n.tran 1n 4n"
    ));
    input_error(&b, &["case.sp"], "case.sp:8:", ".options");
}

#[test]
fn parameter_guards_diagnose_selected_cards_at_any_sweep_point() {
    let b = Bench::new();
    let card = ".if enable\n.options reltol=,1m\n.endif\n.tran 1n 4n\n.save v(out)";
    b.deck(&format!("{RC}\n.param enable=0\n{card}"));
    let plain = b.ok(&["sim", "--netlist", "case.sp"]);
    assert!(plain.starts_with("time_s,"));
    b.deck(&format!("{RC}\n.param enable=1\n{card}"));
    input_error(
        &b,
        &["sim", "--netlist", "case.sp"],
        "case.sp:8:",
        ".options",
    );
    b.deck(&format!(
        "{RC}\n.param enable=0\n.step param enable list 0 1\n{card}"
    ));
    input_error(
        &b,
        &["case.sp", "-o", "failed.csv"],
        "case.sp:9:",
        ".options",
    );
}

#[test]
fn inactive_declarations_and_advisory_vendor_calls_do_not_change_selected_outputs() {
    let b = Bench::new();
    let run = |prefix| {
        b.deck(&format!("{RC}\n{prefix}\n.tran 1n 3n\n.save v(out)"));
        b.ok(&["sim", "--netlist", "case.sp"])
    };
    let plain = run("");
    let scoped = ".if 0
.options reltol=,1m
.tran 0 1n
.endif
.subckt unused a
.options
.ends
.probe tran p(r1) custom(in, out)
.save ac @r1[i]";
    assert_eq!(run(scoped), plain);
}

#[test]
fn dollar_nodes_survive_comments_and_continuations() {
    let b = Bench::new();
    let circuit = RC.replace("out", "$net");
    let run = |selection: &str| {
        b.deck(&format!("{circuit}\n.tran 1n 2n\n{selection}"));
        b.ok(&["sim", "--netlist", "case.sp"])
    };
    let expected = run(".save v($net) i(vin)");
    assert!(expected.starts_with("time_s,v($net),i(vin)\n"));
    for directive in [".save", ".print tran", ".probe tran"] {
        for label in ["v( $net )", "v(\n+ $net )"] {
            let selection = format!("{directive} {label} $voltage\n+ i(VIN) $current");
            assert_eq!(run(&selection), expected);
        }
    }
}

#[test]
fn folded_expressions_options_units_and_output_order_match_at_one_and_four_threads() {
    let b = Bench::new();
    let run = |cards: &str, threads| {
        b.deck(&format!("{RC}\n{cards}"));
        b.ok(&["sim", "--netlist", "case.sp", "--threads", threads])
    };
    let plain = ".options method=trap maxord=2 reltol=1e-4
.temp 27
.step Vin list 1 2
.ic v(out)=0
.nodeset v(out)=0
.tran 1n 4n 0 0.5n UIC
.save v(out) i(vin)
.print tran v(out,in)
.probe tran v(in)";
    let mixed = ".param delay=1Ns
.OpTiOnS MeThOd=GeAr, RELTOL=1e-3
+ mEtHoD=TrAp,MaXoRd=2, reltol=1E-4, TeMP=60
.TeMp 27
.StEp ViN LiSt 1V,2VolTs
.iC V(OUT)={max(0,0)}
.NoDeSeT v(Out)=0
.TrAn {delay},4Ns,
+ 0,500Ps UiC
.SaVe V(OUT) $first
+ I(VIN) $second
.PrInT TrAn V(Out,
* comment
+ In),v(Out)
.PrObE tRaN,v(IN) $node";
    let expected = run(plain, "1");
    assert!(expected.starts_with("vin,time_s,v(out),i(vin),\"v(out,in)\",v(in)\n"));
    assert_eq!(expected.lines().count(), 9);
    assert_eq!(run(mixed, "1"), expected);
    assert_eq!(run(mixed, "4"), expected);
}

fn batch_csv(b: &Bench, cards: &str, threads: &str) -> String {
    b.deck(&format!("{RC}\n{cards}"));
    b.run(&["case.sp", "--threads", threads, "-o", "wave.csv"], true);
    let csv = b.text("wave.csv");
    fs::remove_file(b.0.join("wave.csv")).unwrap();
    csv
}

#[test]
fn probe_aliases_preserve_signal_selection_and_validate_both_operands() {
    let b = Bench::new();
    let run = |card: &str| batch_csv(&b, &format!(".tran 1n 2n\n{card}"), "1");
    assert_eq!(
        run(".probe tran vout=par('v(out)*2')"),
        run(".probe tran par('v(out)*2')")
    );
    assert_eq!(run(".probe tran vout=v(out)"), run(".probe tran v(out)"));
    assert_eq!(
        run(".probe tran gain = par('v(out)*2') vout = v(out), i(vin)"),
        run(".probe tran v(out) i(vin)")
    );
    reject(
        &[
            (".probe tran vout=", "missing signal"),
            (".probe tran =v(out)", ".probe"),
            (".probe tran bad-name=v(out)", "invalid probe alias"),
            (".probe tran vout=v(out,)", "reference node"),
            (".probe tran vout=bogus", "unknown signal"),
        ],
        "\n.tran 1n 2n",
    );
}

#[test]
fn noise_frequency_scales_match_for_cards_and_control_commands() {
    let b = Bench::new();
    for (start, stop, reference) in [
        ("1gig", "5Gig", "1g 5g"),
        ("1gig * 1", "5Gig", "1g 5g"),
        ("1GHz", "5Tera", "1g 5t"),
        ("{0.5Gig * 2}", "5000000kohm", "1g 5g"),
    ] {
        let run = |range: &str, control: bool| {
            let command = format!("noise v(out,0) Vin lin 2 {range}");
            let card = if control {
                format!(".control\n{command}\n.endc")
            } else {
                format!(".{command}")
            };
            batch_csv(&b, &card, "1")
        };
        for control in [false, true] {
            assert_eq!(
                run(&format!("{start} {stop}"), control),
                run(reference, control)
            );
        }
    }
}

#[test]
fn noise_and_sensitivity_frequency_units_preserve_sweep_bytes() {
    let b = Bench::new();
    let plain = ".noise v(out,0) Vin lin 2 1k 1meg
.sens v(out) ac lin 2 1k 1meg";
    let units = ".NoIsE V(Out, 0) vIN LiN 2 1kHz 1mEgHz
.SeNs V(out) aC LIN 2 {500Hz * 2} 1MeGHz";
    let expected = batch_csv(&b, plain, "1");
    assert!(expected.starts_with("frequency_hz,output_psd,input_psd,real(vin.dc)"));
    assert_eq!(expected.lines().count(), 5);
    assert_eq!(batch_csv(&b, units, "1"), expected);
    assert_eq!(batch_csv(&b, units, "4"), expected);
}

#[test]
fn batch_alter_descending_dc_and_zero_hz_linear_ac_preserve_csv_bytes() {
    let b = Bench::new();
    let plain = ".op
.dc Vin 1 0 -0.5
.ac lin 2 0 1e6
.tran 1n 2n
.save v(out)
.alter second
.dc Vin 2 1 -0.5
.tran 2n 4n";
    let mixed = plain
        .replace("-0.5", "-500mV")
        .replace(".ac lin 2 0 1e6", ".Ac LiN 2 0hZ 1MeGHz")
        .replace(".alter", ".AlTeR");
    let expected = batch_csv(&b, plain, "1");
    assert_eq!(expected.lines().count(), 19);
    assert!(expected.contains("1,0.75,1.5,"));
    assert!(expected.contains(",,,1000000,"));
    assert_eq!(batch_csv(&b, &mixed, "1"), expected);
    assert_eq!(batch_csv(&b, &mixed, "4"), expected);
}

#[test]
fn probe_warns_for_each_omitted_call_and_keeps_wildcards() {
    let b = Bench::new();
    b.deck(&format!(
        "{RC}\n.tran 1n 2n\n.probe tran allv vr=par('v(in)-v(out)') p(r1)\n+ vv(in) @r1[p]"
    ));
    let out = b.run(&["case.sp", "-o", "wave.csv"], true);
    let log = String::from_utf8(out.stderr).unwrap();
    for call in ["par('v(in)-v(out)')", "p(r1)", "vv(in)"] {
        assert!(
            log.lines().any(|line| line.contains("case.sp:7:")
                && line.contains(".probe")
                && line.contains(call)),
            "{log}"
        );
    }
    assert!(b
        .text("wave.csv")
        .starts_with("time_s,v(in),v(out),@r1[p]\n"));
    b.deck(&format!("{RC}\n.tran 1n 2n\n.probe alli v(out)"));
    assert!(b
        .ok(&["sim", "--netlist", "case.sp"])
        .starts_with("time_s,i(vin),v(out)\n"));
}

#[test]
fn probe_inside_subcircuit_reports_the_ignored_card() {
    let b = Bench::new();
    b.deck("V1 x 0 1\nX1 x cell\n.subckt cell p\nR1 p 0 1k\n.probe v(p)\n.ends\n.op");
    let log = String::from_utf8(b.run(&["case.sp"], true).stderr).unwrap();
    assert!(
        log.contains("case.sp:6: ignoring .probe v(p) inside .subckt"),
        "{log}"
    );
}
