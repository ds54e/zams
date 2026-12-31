//! Integration tests for `zams-vams`:
//! disciplines, connectrules/connectmodules, RC filter, SAR ADC, CP-PLL, Norton/Bidir,
//! `ams.toml` round-trip, OpenVAF `.va` emission, and static lint diagnostics.

#[path = "vams_integration/openvaf_roundtrip.rs"]
mod openvaf_roundtrip;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;
#[path = "support/scratch.rs"]
mod scratch;

use zams_api::{AmsManifest, Coupling, Direction};
use zams_vams::{
    compile_vams, lint_source, parse_vams, AnalogElement, ElaborateOptions, LintConfig, Severity,
};

const STD_DISCIPLINES: &str = r#"
`timescale 1ns / 1ps

nature Voltage;
  units = "V";
  access = V;
  abstol = 1u;
endnature

nature Current;
  units = "A";
  access = I;
  abstol = 1p;
endnature

discipline electrical;
  potential Voltage;
  flow Current;
  domain continuous;
enddiscipline

discipline logic;
  domain discrete;
enddiscipline
"#;

#[test]
fn parse_standard_disciplines_and_connectrules() {
    let src = format!(
        r#"{STD_DISCIPLINES}
connectmodule L2E_cm(input logic d, output electrical a);
  parameter real vsup = 1.8;
  parameter real tr = 100p;
  parameter real tf = 100p;
  parameter real rout = 50.0;
  analog begin
    V(a) <+ transition(vsup, 0, tr, tf);
  end
endmodule
"#
    );
    // Accept both terminators, but never consume a missing or unrelated one.
    let standard = parse_vams(&src).unwrap();
    let legacy = parse_vams(&src.replace("endmodule", "endconnectmodule")).unwrap();
    assert_eq!(standard.items.len(), legacy.items.len());
    assert!(parse_vams(&src.replace("endmodule", "")).is_err());
    assert!(parse_vams(&src.replace("endmodule", "enddiscipline")).is_err());

    let valid = format!(
        r#"{STD_DISCIPLINES}
connectmodule L2E_cm(input logic d, output electrical a);
  parameter real vsup = 1.8;
  parameter real tr = 100p;
  parameter real tf = 100p;
  parameter real rout = 50.0;
  analog begin
    V(a) <+ transition(vsup, 0, tr, tf);
  end
endconnectmodule

connectmodule E2L_cm(input electrical a, output logic d);
  parameter real vsup = 1.8;
  parameter real vthi = 1.2;
  parameter real vtlo = 0.6;
  analog begin
    @(cross(V(a) - vthi, +1, 1p)) ;
  end
endconnectmodule

connectmodule Bidir_cm(inout logic d, inout electrical a);
  parameter real vsup = 1.8;
  parameter real vthi = 1.2;
  parameter real vtlo = 0.6;
  parameter real rout = 50.0;
  parameter real rz = 1G;
endconnectmodule

connectrules cr_1v8;
  connect L2E_cm merged #(.vsup(1.8), .rout(50.0)) (logic, electrical);
  connect E2L_cm merged #(.vsup(1.8), .vthi(1.2), .vtlo(0.6)) (electrical, logic);
  connect Bidir_cm merged #(.vsup(1.8)) (logic, electrical);
  resolve electrical;
endconnectrules
"#
    );
    let ast = parse_vams(&valid).expect("valid disciplines & connectrules should parse");
    let diags = lint_source(&ast, LintConfig::default());
    assert!(diags.is_empty(), "expected 0 lint diags, got: {diags:?}");
}

#[test]
fn emitted_analog_ports_follow_the_source_even_when_unused() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module cell(z, spare, a);
  inout z, spare, a;
  electrical a, z, spare, mid;
  analog begin
    I(mid, a) <+ 1;
    I(z, mid) <+ V(z, mid);
  end
endmodule"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default()).unwrap();
    let va = out.analog_ir.emit_openvaf_va();
    assert!(va.contains("module cell_analog(z, spare, a);"));
    assert!(va.contains("electrical mid;"));
    assert!(va.contains("I(mid, a) <+"));
}

#[test]
fn rc_filter_lowers_to_ir_and_emits_openvaf_va() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module rc_filter(inout electrical vin, inout electrical vout, inout electrical gnd);
  parameter real R = 1k;
  parameter real C = 10p;
  analog begin
    I(vin, vout) <+ V(vin, vout) / R;
    I(vout, gnd) <+ C * ddt(V(vout, gnd));
  end
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default()).expect("rc_filter should elaborate");
    assert_eq!(out.top_module, "rc_filter");
    assert_eq!(out.analog_ir.elements.len(), 2);

    assert!(out.analog_ir.elements.iter().any(|e| matches!(
        e,
        AnalogElement::Resistor { p, n, resistance, .. }
            if p == "vin" && n == "vout" && (*resistance - 1000.0).abs() < 1e-9
    )));
    assert!(out.analog_ir.elements.iter().any(|e| matches!(
        e,
        AnalogElement::Capacitor { p, n, capacitance, .. }
            if p == "vout" && n == "gnd" && (*capacitance - 1e-11).abs() < 1e-20
    )));

    let va = out.analog_ir.emit_openvaf_va();
    assert!(va.contains("`include \"disciplines.vams\""));
    assert!(va.contains("I(vin, vout) <+ (V(vin, vout) / R);"));
    assert!(va.contains("ddt(V(vout, gnd))"));

    let crlf = src.replace('\n', "\r\n");
    let windows = compile_vams(&crlf, &ElaborateOptions::default()).unwrap();
    assert_eq!(windows.analog_ir.emit_openvaf_va(), va);
}

#[test]
fn sar_adc_auto_connectmodule_and_ams_toml_roundtrip() {
    let src = format!(
        r#"{STD_DISCIPLINES}
connectmodule L2E_1v2(input logic d, output electrical a);
  parameter real vsup = 1.2;
  parameter real tr = 50p;
  parameter real tf = 50p;
  parameter real rout = 50.0;
endconnectmodule

connectmodule E2L_1v2(input electrical a, output logic d);
  parameter real vsup = 1.2;
  parameter real vthi = 0.8;
  parameter real vtlo = 0.4;
endconnectmodule

connectrules sar_cr;
  connect L2E_1v2 merged #(.vsup(1.2)) (logic, electrical);
  connect E2L_1v2 merged #(.vsup(1.2)) (electrical, logic);
endconnectrules

module sar_fsm(input logic cmp_out, output logic [9:0] dac_code);
endmodule

module sar_dac_cmp(input electrical [9:0] dac_in, output electrical cmp_v, inout electrical gnd);
  parameter real R_dac = 2k;
  parameter real C_dac = 1p;
  analog begin
    I(dac_in, cmp_v) <+ V(dac_in, cmp_v) / R_dac;
    I(cmp_v, gnd) <+ C_dac * ddt(V(cmp_v, gnd));
    @(cross(V(cmp_v) - 0.6, 0, 1p)) ;
  end
endmodule

module sar_adc_top;
  electrical gnd;
  wire [9:0] dac_bus;
  wire cmp_net;
  sar_fsm u_fsm(.cmp_out(cmp_net), .dac_code(dac_bus));
  sar_dac_cmp u_ana(.dac_in(dac_bus), .cmp_v(cmp_net), .gnd(gnd));
endmodule
"#
    );

    let out = compile_vams(&src, &ElaborateOptions::default()).expect("sar_adc_top should compile");
    assert_eq!(out.top_module, "sar_adc_top");
    assert_eq!(out.analog_ir.nodes, ["cmp_net", "dac_bus"]);
    assert_eq!(out.inserted_connectmodules.len(), 2);
    assert_eq!(out.manifest.boundaries.len(), 2);

    // Verify L2E on dac_bus (with bit_range 9:0) and E2L on cmp_net
    let l2e = out
        .manifest
        .boundaries
        .iter()
        .find(|b| b.hier_path == "sar_adc_top.dac_bus")
        .expect("dac_bus boundary");
    assert_eq!(l2e.direction, Direction::L2e);
    assert_eq!(l2e.bit_range, Some((9, 0)));
    assert_eq!(l2e.coupling, Coupling::Lumped);

    let e2l = out
        .manifest
        .boundaries
        .iter()
        .find(|b| b.hier_path == "sar_adc_top.cmp_net")
        .expect("cmp_net boundary");
    assert_eq!(e2l.direction, Direction::E2l);
    assert_eq!(e2l.coupling, Coupling::Lumped);

    // Round-trip ams.toml through zams-api AmsManifest::parse!
    let reparsed = AmsManifest::parse(&out.ams_toml).expect("emitted ams.toml must parse");
    assert_eq!(reparsed, out.manifest);
    assert_eq!(reparsed.content_hash(), out.manifest.content_hash());
}

#[test]
fn cp_pll_mixed_signal_hierarchy_and_norton_bidir_boundaries() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module pfd_dig(input logic fb_clk, output logic up, output logic dn);
endmodule

module cp_lpf_vco(
  input electrical up,
  input electrical dn,
  output electrical vco_out,
  inout electrical lpf_tap,
  inout electrical gnd
);
  parameter real R_lpf = 5k;
  parameter real C_lpf = 20p;
  analog begin
    I(up, lpf_tap) <+ V(up, lpf_tap) / R_lpf;
    I(lpf_tap, gnd) <+ C_lpf * ddt(V(lpf_tap, gnd));
    V(vco_out) <+ transition(1.2, 0, 20p, 20p);
    @(above(V(vco_out) - 0.6, 1p)) ;
  end
endmodule

module rnm_pdn_load(inout norton tap);
endmodule

module cp_pll_top;
  electrical gnd;
  wire up_net, dn_net, fb_net;
  electrical lpf_tap;
  pfd_dig u_pfd(.fb_clk(fb_net), .up(up_net), .dn(dn_net));
  cp_lpf_vco u_ana(.up(up_net), .dn(dn_net), .vco_out(fb_net), .lpf_tap(lpf_tap), .gnd(gnd));
  rnm_pdn_load u_rnm(.tap(lpf_tap));
endmodule
"#
    );

    let out = compile_vams(&src, &ElaborateOptions::default()).expect("cp_pll_top should compile");
    assert_eq!(out.manifest.boundaries.len(), 4);

    // Norton <-> electrical bidirectional boundary
    let norton_bnd = out
        .manifest
        .boundaries
        .iter()
        .find(|b| b.hier_path == "cp_pll_top.lpf_tap")
        .expect("norton lpf_tap boundary");
    assert_eq!(norton_bnd.direction, Direction::Bidir);

    // IR contains Transition and AboveEvent
    assert!(out
        .analog_ir
        .elements
        .iter()
        .any(|e| matches!(e, AnalogElement::Transition { .. })));
    assert!(out
        .analog_ir
        .elements
        .iter()
        .any(|e| matches!(e, AnalogElement::AboveEvent { .. })));

    let reparsed = AmsManifest::parse(&out.ams_toml).expect("cp_pll ams.toml must parse");
    assert_eq!(reparsed.content_hash(), out.manifest.content_hash());
}

#[test]
fn lint_rejects_unguarded_if_else_discontinuity_without_auto_injecting_cross() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module bad_cmp(input electrical vin, output electrical vout);
  analog begin
    if (V(vin) > 0.9)
      V(vout) <+ 1.8;
    else
      V(vout) <+ 0.0;
  end
endmodule
"#
    );
    let err = compile_vams(&src, &ElaborateOptions::default())
        .expect_err("unguarded if/else must fail lint");
    assert!(
        err.iter()
            .any(|d| d.code == "VAMS-L001" && d.severity == Severity::Error),
        "expected VAMS-L001 error, got: {err:?}"
    );

    // With strict_discontinuity = false, it emits a Warning and does NOT auto-inject CrossEvent
    let opts = ElaborateOptions {
        lint: LintConfig {
            strict_discontinuity: false,
        },
        ..Default::default()
    };
    let out = compile_vams(&src, &opts).expect("warning mode should elaborate");
    assert!(out
        .diagnostics
        .iter()
        .any(|d| d.code == "VAMS-L001" && d.severity == Severity::Warning));
    assert!(
        !out.analog_ir
            .elements
            .iter()
            .any(|e| matches!(e, AnalogElement::CrossEvent { .. })),
        "must NEVER auto-inject cross() per RFC-0001 §1"
    );
}

#[test]
fn lint_rejects_invalid_domain_units_and_missing_supply() {
    let src = r#"
nature BadNature;
  units = "";
  abstol = -1e-6;
endnature

discipline bad_disc;
  domain quantum;
enddiscipline

connectmodule BadCM(input logic d, output electrical a);
  parameter real vthi = 0.4;
  parameter real vtlo = 0.8;
  parameter real rout = -10.0;
endconnectmodule

connectrules bad_cr;
  connect Bidir_cm split (logic, electrical);
endconnectrules
"#;
    let ast = parse_vams(src).expect("should parse for semantic linting");
    let diags = lint_source(&ast, LintConfig::default());

    assert!(diags.iter().any(|d| d.code == "VAMS-L002"));
    assert!(diags.iter().any(|d| d.code == "VAMS-L003"));
    assert!(diags.iter().any(|d| d.code == "VAMS-L004"));
    assert!(diags
        .iter()
        .any(|d| d.code == "VAMS-L005" && d.severity == Severity::Warning));
}

#[test]
fn guarded_if_else_inside_cross_passes_lint() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module good_cmp(input electrical vin, output electrical vout);
  analog begin
    @(cross(V(vin) - 0.9, 0, 1p)) begin
      if (V(vin) > 0.9)
        V(vout) <+ 1.8;
      else
        V(vout) <+ 0.0;
    end
  end
endmodule
"#
    );
    let ast = parse_vams(&src).unwrap();
    assert!(lint_source(&ast, LintConfig::default()).is_empty());
    let errors = compile_vams(&src, &ElaborateOptions::default()).unwrap_err();
    assert_eq!(errors[0].code, "VAMS-ELAB006");
}

#[test]
fn guarded_if_else_with_sibling_above_passes_lint() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module good_above_cmp(input electrical vin, output electrical vout);
  analog begin
    @(above(V(vin) - 0.9, 1p)) ;
    if (V(vin) > 0.9)
      V(vout) <+ 1.8;
    else
      V(vout) <+ 0.0;
  end
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default())
        .expect("if/else with sibling @(above) must pass lint");
    assert!(out.diagnostics.is_empty());
}

#[test]
fn parameter_only_if_else_in_analog_is_not_flagged() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module param_branch(inout electrical a, inout electrical b);
  parameter real mode = 1.0;
  parameter real R = 1k;
  analog begin
    if (mode > 0.5)
      I(a, b) <+ V(a, b) / R;
    else
      I(a, b) <+ 0.0;
  end
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default())
        .expect("parameter-only if/else should not trigger VAMS-L001");
    assert!(out.diagnostics.is_empty());
}

#[test]
fn nested_hierarchical_connectmodule_insertion() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module dig_leaf(output logic dout, input logic din);
endmodule

module ana_leaf(input electrical ain, output electrical aout, inout electrical gnd);
  parameter real R = 500.0;
  analog begin
    I(ain, aout) <+ V(ain, aout) / R;
  end
endmodule

module sub_block(inout electrical gnd);
  wire n_l2e, n_e2l;
  dig_leaf u_d(.dout(n_l2e), .din(n_e2l));
  ana_leaf u_a(.ain(n_l2e), .aout(n_e2l), .gnd(gnd));
endmodule

module nested_top;
  electrical gnd;
  sub_block u_sub0(.gnd(gnd));
  sub_block u_sub1(.gnd(gnd));
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default()).expect("nested_top should compile");
    assert_eq!(out.manifest.boundaries.len(), 4);
    assert!(out
        .manifest
        .boundaries
        .iter()
        .any(|b| b.hier_path == "nested_top.u_sub0.n_l2e" && b.direction == Direction::L2e));
    assert!(out
        .manifest
        .boundaries
        .iter()
        .any(|b| b.hier_path == "nested_top.u_sub1.n_e2l" && b.direction == Direction::E2l));
    let reparsed = AmsManifest::parse(&out.ams_toml).expect("nested ams.toml round-trip");
    assert_eq!(reparsed.content_hash(), out.manifest.content_hash());
}

fn two_connectrules() -> String {
    format!(
        r#"{STD_DISCIPLINES}
connectmodule L2E_fast(input logic d, output electrical a);
  parameter real vsup = 1.8;
  parameter real rout = 100.0;
endconnectmodule

connectrules cr_low_v;
  connect L2E_fast merged #(.vsup(1.1), .rout(25.0)) (logic, electrical);
endconnectrules

connectrules cr_high_v;
  connect L2E_fast merged #(.vsup(3.3), .rout(40.0)) (logic, electrical);
endconnectrules

module drv(output logic y); endmodule
module rcv(input electrical a); endmodule
module top;
  wire sig;
  drv u0(.y(sig));
  rcv u1(.a(sig));
endmodule
"#
    )
}

#[test]
fn default_connectrules_follow_declaration_order() {
    // cr_low_v precedes the lexicographically smaller cr_high_v.
    let default = compile_vams(&two_connectrules(), &Default::default()).unwrap();
    assert_eq!(default.inserted_connectmodules.len(), 1);
    let params = &default.inserted_connectmodules[0].params;
    assert_eq!((params["vsup"], params["rout"]), (1.1, 25.0));
}

#[test]
fn connectrules_selection_and_parameter_override_precedence() {
    let src = two_connectrules();
    let opts = ElaborateOptions {
        connectrules: Some("cr_high_v".into()),
        ..Default::default()
    };
    let out = compile_vams(&src, &opts).expect("cr_high_v should elaborate");
    assert_eq!(out.inserted_connectmodules.len(), 1);
    let cm = &out.inserted_connectmodules[0];
    assert_eq!(cm.connectmodule, "L2E_fast");
    assert!((cm.params["vsup"] - 3.3).abs() < 1e-12);
    assert!((cm.params["rout"] - 40.0).abs() < 1e-12);
}

#[test]
fn electrical_net_rejects_wreal_monitor_and_logic_driver_in_either_order() {
    // #545: choosing the first discrete endpoint silently dropped one domain.
    let compile = |instances: &str| {
        let src = format!(
            "{STD_DISCIPLINES}
module monitor(input wreal x); endmodule
module driver(output logic y); endmodule
module load(inout electrical p);
  analog I(p) <+ V(p) / 1000.0;
endmodule
module top;
  electrical net1;
  {instances}
  load u_load(.p(net1));
endmodule"
        );
        // The single-endpoint cases leave the other module uninstantiated.
        compile_vams(
            &src,
            &ElaborateOptions {
                top_module: Some("top".into()),
                ..Default::default()
            },
        )
    };
    let monitor = "monitor u_mon(.x(net1));";
    let driver = "driver u_drv(.y(net1));";
    for instances in [format!("{monitor} {driver}"), format!("{driver} {monitor}")] {
        let errors = compile(&instances).unwrap_err();
        assert!(
            errors.iter().any(|d| d.code == "VAMS-L002"
                && d.message.contains("top.net1")
                && d.message.contains("logic")
                && d.message.contains("wreal")),
            "{errors:?}"
        );
    }
    for (instance, direction, coupling) in [
        (monitor, Direction::RealSense, Coupling::Sense),
        (driver, Direction::L2e, Coupling::Lumped),
    ] {
        let boundaries = compile(instance).unwrap().manifest.boundaries;
        assert_eq!(boundaries.len(), 1);
        assert_eq!(boundaries[0].hier_path, "top.net1");
        assert_eq!(boundaries[0].direction, direction);
        assert_eq!(boundaries[0].coupling, coupling);
    }
}

#[test]
fn wreal_to_electrical_inserts_real_sense_boundary() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module rnm_src(output wreal v_cmd); endmodule
module ana_load(input electrical v_in); endmodule
module wreal_top;
  wreal cmd;
  rnm_src u0(.v_cmd(cmd));
  ana_load u1(.v_in(cmd));
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default()).expect("wreal_top should elaborate");
    assert_eq!(out.manifest.boundaries.len(), 1);
    assert_eq!(out.manifest.boundaries[0].direction, Direction::RealSense);
    assert_eq!(out.manifest.boundaries[0].coupling, Coupling::Sense);
}

#[test]
fn pin4_coupling_option_propagates_to_manifest_and_toml() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module drv(output logic y); endmodule
module rcv(input electrical a); endmodule
module pin4_top;
  wire pad;
  drv u0(.y(pad));
  rcv u1(.a(pad));
endmodule
"#
    );
    let opts = ElaborateOptions {
        default_coupling: Coupling::Pin4,
        default_domain: Some("vdd_io".into()),
        ..Default::default()
    };
    let out = compile_vams(&src, &opts).expect("pin4_top should elaborate");
    assert_eq!(out.manifest.boundaries[0].coupling, Coupling::Pin4);
    assert_eq!(out.manifest.boundaries[0].domain.as_deref(), Some("vdd_io"));
    assert!(out.ams_toml.contains("coupling = \"pin4\""));
    let reparsed = AmsManifest::parse(&out.ams_toml).expect("pin4 ams.toml round-trip");
    assert_eq!(reparsed, out.manifest);
}

#[test]
fn full_disciplines_vams_subset_parses_cleanly() {
    let src = r#"
`timescale 1ns / 1fs

nature Voltage;
  units = "V";
  access = V;
  idt_nature = Flux;
  abstol = 1e-6;
endnature

nature Flux;
  units = "Wb";
  access = Phi;
  ddt_nature = Voltage;
  abstol = 1e-9;
endnature

nature Current;
  units = "A";
  access = I;
  idt_nature = Charge;
  abstol = 1e-12;
endnature

nature Charge;
  units = "coul";
  access = Q;
  ddt_nature = Current;
  abstol = 1e-14;
endnature

discipline electrical;
  potential Voltage;
  flow Current;
  domain continuous;
enddiscipline

discipline logic;
  domain discrete;
enddiscipline
"#;
    let ast = parse_vams(src).expect("full disciplines.vams subset should parse");
    assert_eq!(ast.items.len(), 6);
    assert!(lint_source(&ast, LintConfig::default()).is_empty());
}

#[test]
fn si_scale_suffixes_and_expression_precedence() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module scale_test(inout electrical a, inout electrical b);
  parameter real R1 = 1.5k + 500.0;
  parameter real C1 = 2.5p * 2.0;
  analog begin
    I(a, b) <+ V(a, b) / R1;
    I(a, b) <+ C1 * ddt(V(a, b));
  end
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default()).expect("scale_test should compile");
    assert!(out.analog_ir.elements.iter().any(|e| matches!(
        e,
        AnalogElement::Resistor { resistance, .. } if (*resistance - 2000.0).abs() < 1e-9
    )));
    assert!(out.analog_ir.elements.iter().any(|e| matches!(
        e,
        AnalogElement::Capacitor { capacitance, .. } if (*capacitance - 5e-12).abs() < 1e-20
    )));
}

#[test]
fn nonlinear_behavioral_contrib_lowers_and_emits_va() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module nl_diode(inout electrical p, inout electrical n);
  parameter real isat = 1e-14;
  parameter real vt = 0.02585;
  analog begin
    I(p, n) <+ isat * (limexp(V(p, n) / vt) - 1.0);
  end
endmodule
"#
    );
    let out = compile_vams(&src, &ElaborateOptions::default()).expect("nl_diode should compile");
    assert!(out
        .analog_ir
        .elements
        .iter()
        .any(|e| matches!(e, AnalogElement::BehavioralContrib { .. })));
    let va = out.analog_ir.emit_openvaf_va();
    assert!(va.contains("limexp"));
}

#[test]
fn adversarial_malformed_inputs_return_err_without_panicking() {
    let cases = [
        "/* unterminated comment",
        "module m; parameter real s = \"unterminated;",
        "module m(input electrical a; endmodule",
        "nature N; abstol = ; endnature",
        "discipline d; domain ; enddiscipline",
        "connectrules cr; connect ; endconnectrules",
        "module m; analog begin V(a) <+ ; end endmodule",
        "module m; analog begin @(unknown_evt(V(a))) ; end endmodule",
        "module m; @@@ $$$ ### endmodule",
        "`timescale bad_scale",
    ];
    for case in cases {
        assert!(
            parse_vams(case).is_err(),
            "malformed input should return Err cleanly: {case}"
        );
    }
}

#[test]
fn empty_file_elaboration_returns_clean_error() {
    let ast = parse_vams("").expect("empty file parses to empty SourceFile");
    let err = zams_vams::elaborate(&ast, &ElaborateOptions::default())
        .expect_err("empty file has no top module");
    assert!(err.iter().any(|d| d.code == "VAMS-ELAB001"));
}

#[test]
fn unknown_top_module_returns_clean_error() {
    let ast = parse_vams("module a; endmodule").expect("parse");
    let opts = ElaborateOptions {
        top_module: Some("nonexistent".into()),
        ..Default::default()
    };
    let err = zams_vams::elaborate(&ast, &opts).expect_err("missing top module");
    assert!(err.iter().any(|d| d.code == "VAMS-ELAB002"));
}

#[test]
fn unsupported_event_guards_report_the_event_token() {
    for (guard, name) in [
        ("timer(0, 1n)", "timer"),
        ("initial_step", "initial_step"),
        ("final_step", "final_step"),
    ] {
        let src = format!(
            "module m(output electrical p);\n  analog begin\n    @({guard}) V(p) <+ 1;\n  end\nendmodule"
        );
        let errors = compile_vams(&src, &ElaborateOptions::default()).unwrap_err();
        let diag = &errors[0];
        assert_eq!(
            (diag.code, diag.severity),
            ("VAMS-ELAB004", Severity::Error)
        );
        assert_eq!((diag.span.line, diag.span.col), (3, 7));
        assert_eq!(&src[diag.span.start..diag.span.end], name);
        assert!(diag.message.contains(name));
    }
}

#[test]
fn unsupported_analog_assignment_reports_the_variable_token() {
    let src = "module m(input electrical p);
  real sample;
  analog begin
    sample = V(p);
  end
endmodule";
    let errors = compile_vams(src, &ElaborateOptions::default()).unwrap_err();
    let diag = &errors[0];
    assert_eq!(
        (diag.code, diag.severity),
        ("VAMS-ELAB005", Severity::Error)
    );
    assert_eq!((diag.span.line, diag.span.col), (4, 5));
    assert_eq!(&src[diag.span.start..diag.span.end], "sample");
    assert!(diag.message.contains("sample"));
}

#[test]
fn unknown_child_instance_returns_clean_error() {
    let src = "module top; missing_mod u0(); endmodule";
    let err = compile_vams(src, &ElaborateOptions::default()).expect_err("missing child module");
    assert!(err.iter().any(|d| d.code == "VAMS-ELAB003"));
}

#[test]
fn instance_cycles_are_local_to_the_active_hierarchy() {
    let src = "module leaf; endmodule
               module valid; leaf left(); leaf right(); endmodule
               module recursive; recursive again(); endmodule";
    let mut opts = ElaborateOptions {
        top_module: Some("valid".into()),
        ..Default::default()
    };
    compile_vams(src, &opts).unwrap();
    zams_vams::compile_typed_vams(src, &opts).unwrap();

    opts.top_module = Some("recursive".into());
    for errors in [
        compile_vams(src, &opts).unwrap_err(),
        zams_vams::compile_typed_vams(src, &opts).unwrap_err(),
    ] {
        assert_eq!(errors[0].code, "VAMS-ELAB009");
        assert!(errors[0].message.contains("recursive -> recursive"));
    }
}

#[test]
fn unknown_discipline_on_port_rejected_by_lint() {
    let src = "module bad(input mystery_disc a); endmodule";
    let err = compile_vams(src, &ElaborateOptions::default()).expect_err("unknown discipline");
    assert!(err.iter().any(|d| d.code == "VAMS-L002"));
}

#[test]
fn connectmodule_with_vdd_le_vss_rejected_by_lint() {
    let src = r#"
connectmodule bad_sup(input logic d, output electrical a);
  parameter real vdd = 0.0;
  parameter real vss = 0.0;
endconnectmodule
"#;
    let ast = parse_vams(src).expect("parse");
    let diags = lint_source(&ast, LintConfig::default());
    assert!(diags.iter().any(|d| d.code == "VAMS-L004"));
}

fn openvaf_override(
    mut read: impl FnMut(&str) -> Option<std::ffi::OsString>,
) -> Option<std::path::PathBuf> {
    read("ZAMS_OPENVAF_BIN")
        .filter(|value| !value.is_empty())
        .map(Into::into)
}

#[test]
fn openvaf_override_prefers_nonempty_zams_setting() {
    for (configured, expected) in [
        (Some("compiler"), Some("compiler")),
        (Some(""), None),
        (None, None),
    ] {
        let selected = openvaf_override(|key| {
            assert_eq!(key, "ZAMS_OPENVAF_BIN");
            configured.map(Into::into)
        });
        assert_eq!(selected.as_deref(), expected.map(std::path::Path::new));
    }
}

#[test]
fn openvaf_override_preserves_windows_executable_paths() {
    for path in [
        r"C:\Program Files\OpenVAF\openvaf-r.exe",
        r"\\server\tool kit\openvaf-r.EXE",
    ] {
        let bin = openvaf_override(|key| (key == "ZAMS_OPENVAF_BIN").then(|| path.into()));
        assert_eq!(bin.unwrap().as_os_str(), path);
    }
}

#[test]
fn live_openvaf_r_va_to_osdi_roundtrip() {
    let src = format!(
        r#"{STD_DISCIPLINES}
module shunt #(parameter real resistance=1k)(inout electrical p, n);
  analog I(p,n) <+ $param_given(resistance) * V(p,n) / resistance;
endmodule
module rc_nl_stage(inout electrical p, inout electrical n);
  parameter real R = 1k;
  parameter real C = 10p;
  parameter integer copies = 2;
  for (genvar i=0; i<copies; i++) begin : lane
    shunt #(.resistance(R)) u(p,n);
  end
  analog begin
    I(p, n) <+ V(p, n) / R;
    I(p, n) <+ C * ddt(V(p, n));
    I(p, n) <+ 1e-6 * V(p, n) * V(p, n) * V(p, n);
  end
endmodule
"#
    );

    let ir = compile_vams(&src, &Default::default()).unwrap().analog_ir;
    assert_eq!(ir.nodes, ["p", "n"]);
    assert_eq!(ir.elements.len(), 5);
    let va = ir.emit_openvaf_va();
    for lane in 0..2 {
        let name = format!("rc$unl$ustage_lane$g{lane}_u");
        assert_eq!(ir.params[&format!("{name}_resistance")], 1000.);
        assert!(va.contains(&format!("branch (p, n) {name}_$b0;")), "{va}");
    }
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn live_openvaf_r_integer_helpers() {
    let src = "module integer_ops(inout electrical p);
        parameter integer N = -7, E = 3;
        integer n;
        analog begin
            n = 2147483647;
            n = n * (n * E);
            I(p) <+ V(p) * n;
            I(p) <+ V(p) * ((N ** E) / 2);
            I(p) <+ V(p) * (N / E);
            I(p) <+ V(p) * (N % E);
            I(p) <+ V(p) * (-(n + E) - N);
            I(p) <+ V(p) * (~(N ** E));
            I(p) <+ V(p) * (1 << (2 ** 32));
            I(p) <+ V(p) * (1 << (2 << E));
            I(p) <+ V(p) * (N >> (2 ** E));
            I(p) <+ V(p) * (N <<< (2 ** E));
            I(p) <+ V(p) * (N >>> (2 ** E));
            I(p) <+ V(p) * ((N >> E) << 1);
            I(p) <+ V(p) * (~((N >> E) & (3 | (2 >> E))));
            I(p) <+ V(p) * ((N >> E) ^ (2 ^~ (1 >> E)));
        end endmodule";
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    assert_eq!(ir.variables["n"], zams_vams::NumericKind::Integer);
    let va = ir.emit_openvaf_va();
    assert!(va.contains("real n;"), "{va}");
    assert!(
        va.contains("n = integer$uops_$iint(integer$uops_$imul0(n, integer$uops_$imul1(n, E)));"),
        "{va}"
    );
    compile_osdi_if_available(&ir.module_name, &va);
}

// Call only after checking the IR. A missing PATH fallback is optional, but
// an explicit compiler override or an installed compiler must work.
fn compile_osdi_if_available(module: &str, va_source: &str) {
    let name = format!("openvaf-r{}", std::env::consts::EXE_SUFFIX);
    let configured = openvaf_override(|key| std::env::var_os(key)).or_else(|| {
        let local = osdi_dir::osdi_dir().join("bin").join(&name);
        local.is_file().then_some(local)
    });
    let openvaf = configured
        .as_deref()
        .unwrap_or_else(|| std::path::Path::new(&name));
    let scratch = scratch::Scratch::new().expect("create OpenVAF temp dir");
    let tmp_dir = &scratch.0;
    let va_path = tmp_dir.join(format!("{module}.va"));
    let osdi_path = tmp_dir.join(format!("{module}.osdi"));
    std::fs::write(&va_path, va_source).expect("write .va");

    let status = std::process::Command::new(openvaf)
        .arg(&va_path)
        .arg("-o")
        .arg(&osdi_path)
        .output();

    let osdi_len = std::fs::metadata(&osdi_path).map(|m| m.len()).unwrap_or(0);
    if configured.is_none() && matches!(&status, Err(e) if e.kind() == std::io::ErrorKind::NotFound)
    {
        eprintln!("skipping OSDI compilation for {module}, openvaf-r is unavailable");
        return;
    }
    let status = status.unwrap_or_else(|e| panic!("failed to run {}: {e}", openvaf.display()));

    assert!(
        status.status.success(),
        "openvaf-r failed:\nstdout: {}\nstderr: {}\n.va:\n{}",
        String::from_utf8_lossy(&status.stdout),
        String::from_utf8_lossy(&status.stderr),
        va_source
    );
    assert!(
        osdi_len > 1024,
        "expected non-empty valid .osdi binary, got {osdi_len} bytes"
    );
}

#[test]
fn nested_if_emits_only_the_selected_contribution_and_declares_control_nodes() {
    let src = format!(
        "{STD_DISCIPLINES}
module gated(inout electrical ctrl, inout electrical out);
  parameter real threshold=0.5;
  analog begin
    @(cross(V(ctrl)-threshold,0));
    if (V(ctrl)>threshold)
      if (V(ctrl)>1.0) I(out)<+2.0;
      else I(out)<+1.0;
    else I(out)<+-1.0;
  end
endmodule"
    );
    let ir = compile_vams(&src, &ElaborateOptions::default())
        .unwrap()
        .analog_ir;
    assert_eq!(ir.nodes, ["ctrl", "out"]);
    let va = ir.emit_openvaf_va();
    assert!(va.contains("    if ((V(ctrl) > threshold)) begin\n      if ((V(ctrl) > 1e0)) begin\n        I(out) <+ 2e0;\n      end else begin\n        I(out) <+ 1e0;\n      end\n    end else begin\n      I(out) <+ (-1e0);\n    end"),"{va}");
}

#[test]
fn event_constants_follow_instance_parameters_and_survive_emission() {
    let source = "module leaf(input electrical p);
      parameter real DIR=1;
      analog begin
        @(cross(V(p), DIR, 2p, 0.25)) ;
        @(above(V(p), 3p, 0.5)) begin end
      end
    endmodule
    module top(input electrical p);
      parameter integer SIGN=1;
      leaf #(.DIR(-SIGN)) u(p);
    endmodule";
    let opts = ElaborateOptions {
        top_module: Some("top".into()),
        ..Default::default()
    };
    let out = compile_vams(source, &opts).unwrap();
    let va = out.analog_ir.emit_openvaf_va();
    assert!(matches!(
        out.analog_ir.elements[0],
        AnalogElement::CrossEvent { dir: -1, .. }
    ));
    assert!(va.contains("localparam real top_u_DIR = (-SIGN);"), "{va}");
    assert!(va.contains("branch (p) top_u_$b0;"), "{va}");
    assert!(
        va.contains("@(cross(V(top_u_$b0), top_u_DIR, 2e-12, 2.5e-1))"),
        "{va}"
    );
    assert!(va.contains("@(above(V(top_u_$b0), 3e-12, 5e-1))"), "{va}");
    for dir in ["2", "0.5", "V(p)", "1 / 0"] {
        let errors = compile_vams(&source.replace("-SIGN", dir), &opts).unwrap_err();
        assert!(
            errors.iter().any(|e| e.code == "VAMS-ELAB007"),
            "{errors:?}"
        );
    }
}

#[test]
fn ir_rejects_nonempty_guards_and_dynamic_timing_arguments() {
    for (stmt, code) in [
        ("@(cross(V(p))) V(p) <+ 1;", "VAMS-ELAB006"),
        ("@(above(V(p))) begin V(p) <+ 0; end", "VAMS-ELAB006"),
        ("@(cross(V(p), 1, V(p))) ;", "VAMS-ELAB007"),
        ("@(cross(V(p), 1, 1p, V(p))) ;", "VAMS-ELAB007"),
        ("@(above(V(p), V(p))) ;", "VAMS-ELAB007"),
        ("@(above(V(p), 1p, V(p))) ;", "VAMS-ELAB007"),
        ("V(p) <+ transition(1, V(p));", "VAMS-ELAB007"),
        ("I(p) <+ 2 * transition(1, V(p));", "VAMS-ELAB007"),
        ("V(p) <+ transition(1, 1p, V(p));", "VAMS-ELAB007"),
        ("V(p) <+ transition(1, 1p, 2p, V(p));", "VAMS-ELAB007"),
    ] {
        let src = format!("module top(inout electrical p); analog begin {stmt} end endmodule");
        let err = compile_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(err[0].code, code, "{stmt}: {err:?}");
    }
}

#[test]
fn standalone_ground_declaration_needs_no_discipline_declaration() {
    let src = "module load(inout electrical p);
        ground gnd;
        analog I(p,gnd) <+ V(p,gnd) / 1000.0;
    endmodule";
    let ast = parse_vams(src).unwrap();
    let [zams_vams::TopItem::Module(module)] = ast.items.as_slice() else {
        panic!("expected a single module");
    };
    assert!(module.nets[0].ground);
    assert_eq!(module.nets[0].discipline, "electrical");
    assert!(lint_source(&ast, LintConfig::default()).is_empty());
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    assert!(ir.internal_nodes.is_empty());
    let ir = zams_vams::compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), ["p"]);
    assert_eq!(ir.evaluate(&[2.]).unwrap().branches[0].f, 0.002);
}

#[test]
fn declared_ground_is_a_reference_in_both_lowerings() {
    for name in ["gnd", "vss"] {
        let src = format!(
            "module res(p);
            inout p;
            electrical p, {name};
            ground {name};
            analog I(p,{name}) <+ V(p,{name}) / 1000.0;
        endmodule"
        );
        let ir = zams_vams::compile_typed_vams(&src, &Default::default()).unwrap();
        assert_eq!(ir.nodes(), ["p"]);
        assert_eq!(ir.contributions()[0].negative, None);
        assert_eq!(ir.evaluate(&[1.]).unwrap().branches[0].f, 0.001);
        let ir = compile_vams(&src, &Default::default()).unwrap().analog_ir;
        assert!(ir.internal_nodes.is_empty());
        let va = ir.emit_openvaf_va();
        assert!(va.contains("I(p) <+") && va.contains("V(p)"), "{va}");
        assert!(!va.contains(name), "{va}");
    }
}

#[test]
fn emitted_ground_access_preserves_orientation_through_hierarchy() {
    let src = "module child(inout electrical p, n);
        analog begin
          I(p,n) <+ 1e-3 * V(p,n);
          I(n,p) <+ 2.0 * ddt(V(p,n));
          V(p,n) <+ 0.5;
        end
    endmodule
    module top(inout electrical a);
        child u1 (.p(0), .n(a));
        analog I(a, gnd) <+ V(a, GND) / 1000.0;
    endmodule";
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    assert!(ir.internal_nodes.is_empty(), "{ir:?}");
    let va = ir.emit_openvaf_va();
    for bad in ["I(0", "V(0", ", 0)", "top_gnd", "top_GND"] {
        assert!(!va.contains(bad), "{va}");
    }
    assert!(va.contains("branch (a) top_u1_$b0;"), "{va}");
    assert!(
        va.contains("I(top_u1_$b0) <+ -((1e-3 * (-V(top_u1_$b0))))"),
        "{va}"
    );
    assert!(
        va.contains("I(top_u1_$b0) <+ (2e0 * ddt((-V(top_u1_$b0))))"),
        "{va}"
    );
    assert!(va.contains("V(top_u1_$b0) <+ -(5e-1)"), "{va}");
}

#[test]
fn emitted_parameters_retain_overrides_and_local_dependencies() {
    let src = "module child(inout electrical p);
      parameter real x=1.0;
      analog I(p) <+ x;
    endmodule
    module top(inout electrical a);
      parameter real r_load=1000.0;
      parameter real c=1p;
      localparam real g=1.0/r_load;
      child #(.x(2.0*g)) u(a);
      analog begin
        I(a) <+ V(a)/r_load;
        I(a) <+ c*ddt(V(a));
        I(a) <+ g;
      end
    endmodule";
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    let va = ir.emit_openvaf_va();
    for expected in [
        "parameter real r_load = 1e3;",
        "localparam real g = (1e0 / r_load);",
        "localparam real top_u_x = (2e0 * g);",
        "V(a) / r_load",
        "c * ddt(V(a))",
        "I(a) <+ g;",
        "branch (a) top_u_$b0;",
        "I(top_u_$b0) <+ top_u_x;",
    ] {
        assert!(va.contains(expected), "missing {expected} in {va}");
    }
    assert!(
        !va.contains("parameter real g ") && !va.contains("top_r$uload"),
        "{va}"
    );
}

#[test]
fn directives_accept_comments_between_tokens_and_at_line_end() {
    let src = r#"`include /* builtin */ "disciplines.vams"/* ok */ // file
`timescale 1ns /* unit */ / 1ps // precision
module top; endmodule"#;
    let file = zams_vams::parse_vams(src).unwrap();
    assert_eq!(file.timescale.unwrap().precision_sec, 1e-12);
    assert_eq!(file.items.len(), 1);
    for bad in [
        "`include \"disciplines.vams\" /* ok */ extra",
        "`include \"disciplines.vams//bad\"",
        "`timescale 1ns/1ps /* unterminated",
    ] {
        assert!(zams_vams::parse_vams(bad).is_err(), "{bad}");
    }
}

#[test]
fn identical_voltage_terminals_require_zero_after_elaboration() {
    for src in [
        "module top; electrical vss; ground vss; analog V(vss) <+ 1.0; endmodule",
        "module top(inout electrical a); analog V(a,a) <+ -1; endmodule",
        "module leaf(inout electrical p,n); parameter real x=0; analog V(p,n) <+ x; endmodule
         module top; electrical vss; ground vss; leaf #(.x(2)) u(vss,0); endmodule",
    ] {
        let opts = Default::default();
        for errors in [
            compile_vams(src, &opts).unwrap_err(),
            zams_vams::compile_typed_vams(src, &opts).unwrap_err(),
        ] {
            assert_eq!(errors[0].code, "VAMS-ELAB008", "{errors:?}");
        }
    }
    let valid = "module top; electrical vss; ground vss;
                 analog begin V(vss) <+ 1-1; I(vss) <+ 1; end endmodule";
    compile_vams(valid, &Default::default()).unwrap();
    zams_vams::compile_typed_vams(valid, &Default::default()).unwrap();
}

#[test]
fn duplicate_connectmodules_cannot_silently_replace_a_bridge() {
    let src = "connectmodule bridge; endconnectmodule
  connectmodule bridge; endconnectmodule
module top; endmodule";
    for errors in [
        compile_vams(src, &Default::default()).unwrap_err(),
        zams_vams::compile_typed_vams(src, &Default::default()).unwrap_err(),
    ] {
        assert_eq!(errors[0].code, "VAMS-ELAB011");
        assert_eq!((errors[0].span.line, errors[0].span.col), (2, 3));
        assert!(errors[0]
            .message
            .contains("duplicate connectmodule 'bridge'"));
    }
}

#[test]
fn implicit_inout_directions_agree_for_endpoints_and_connectmodule_selection() {
    for ports in ["(logic d, electrical a);", "(d,a); logic d; electrical a;"] {
        let src = format!(
            "connectmodule pad{ports} parameter real vsup=2; endconnectmodule
             connectmodule drive(input logic d, output electrical a);
               parameter real vsup=2; endconnectmodule
             connectrules cr;
               connect pad split (logic,electrical);
               connect drive (logic,electrical);
             endconnectrules
             module cell(logic io, output logic tx); endmodule
             module top; electrical io, tx; cell u(io,tx); endmodule"
        );
        let out = compile_vams(&src, &Default::default()).unwrap();
        let cms = &out.inserted_connectmodules;
        assert_eq!(cms[0].direction, Direction::Bidir);
        assert_eq!(cms[0].connectmodule, "pad");
        assert_eq!(cms[1].direction, Direction::L2e);
        assert_eq!(cms[1].connectmodule, "drive");
        assert!(out.diagnostics.iter().any(|d| d.code == "VAMS-L005"));
    }
}

#[test]
fn bidirectional_rules_require_inout_ports_in_either_discipline_order() {
    let src = "connectmodule drive(input logic d, output electrical a);
        parameter real vsup = 1.2;
    endconnectmodule
    connectmodule sense(input electrical a, output logic d);
        parameter real vsup = 1.5;
    endconnectmodule
    connectmodule pad(inout logic d, inout electrical a, input logic en);
        parameter real rail = 2;
        parameter real vsup = rail;
        parameter real vthi = vsup * 0.75;
        parameter real vtlo = vsup * 0.25;
    endconnectmodule
    connectrules cr;
        connect drive (logic, electrical);
        connect sense (electrical, logic);
        connect pad #(.rail(3)) (electrical, logic);
    endconnectrules
    module dig(inout logic d, output logic y, input logic x); endmodule
    module top;
        electrical io, tx, rx;
        dig u(io, tx, rx);
    endmodule";
    for order in ["electrical, logic", "logic, electrical"] {
        let rule = format!("connect pad #(.rail(3)) ({order});");
        let src = src.replace("connect pad #(.rail(3)) (electrical, logic);", &rule);
        let out = compile_vams(&src, &Default::default()).unwrap();
        let cms = &out.inserted_connectmodules;
        assert_eq!(cms[0].direction, Direction::Bidir);
        assert_eq!(cms[0].connectmodule, "pad");
        assert_eq!(cms[0].params["vsup"], 3.);
        assert_eq!(cms[0].params["vthi"], 2.25);
        assert_eq!(cms[0].params["vtlo"], 0.75);
        assert_eq!(cms[1].connectmodule, "sense");
        assert_eq!(cms[2].connectmodule, "drive");
        let fallback = compile_vams(&src.replace(&rule, ""), &Default::default()).unwrap();
        assert_eq!(
            fallback.inserted_connectmodules[0].connectmodule,
            "Bidir_default"
        );
    }
}

#[test]
fn connectmodule_lint_checks_dependent_defaults_and_only_requires_logic_supplies() {
    let src = "connectmodule passive(inout norton d, inout electrical a);
        parameter real rout=10;
    endconnectmodule
    connectmodule bridge(d,a);
        input real d;
        output electrical a;
    endconnectmodule";
    assert!(lint_source(&parse_vams(src).unwrap(), Default::default()).is_empty());
    for params in [
        "",
        "parameter real vss=1; parameter real vdd=vss;",
        "parameter real vsup=1.8; parameter real rout=-vsup;",
        "parameter real vsup=2; parameter real vtlo=vsup/2; parameter real vthi=vtlo;",
    ] {
        let src = format!(
            "connectmodule drv(input logic d, output electrical a); {params} endconnectmodule"
        );
        let ds = lint_source(&parse_vams(&src).unwrap(), Default::default());
        assert!(ds.iter().any(|d| d.code == "VAMS-L004"), "{src}");
    }
}

#[test]
fn body_real_ports_infer_the_same_boundaries_as_ansi_real_ports() {
    let top = "module top; electrical a, b; monitor u(a,b); endmodule";
    let compile =
        |decl: &str| compile_vams(&format!("{decl} endmodule {top}"), &Default::default()).unwrap();
    let ansi = compile("module monitor(input real x, y);");
    let body = compile("module monitor(x,y); input real x, y;");
    assert_eq!(body.inserted_connectmodules, ansi.inserted_connectmodules);
    assert_eq!(body.inserted_connectmodules.len(), 2);
    assert!(body
        .inserted_connectmodules
        .iter()
        .all(|cm| cm.direction == Direction::RealSense));
}

#[test]
fn power_chains_group_left_unless_parenthesized() {
    let src = "module m(inout electrical a);
        parameter real k = 2.0 ** 3.0 ** 2.0;
        analog begin
            I(a) <+ k;
            I(a) <+ V(a) ** 3.0 ** 2.0;
            I(a) <+ 2.0 ** (3.0 ** 2.0);
        end
    endmodule";
    let ir = zams_vams::compile_typed_vams(src, &Default::default()).unwrap();
    let rows = ir.evaluate(&[2.]).unwrap().branches;
    assert_eq!([rows[0].f, rows[1].f, rows[2].f], [64., 64., 512.]);
    assert_eq!(rows[1].df_dv, [192.]);
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    assert_eq!(ir.params["k"], 64.);
    assert!(ir.emit_openvaf_va().contains("((V(a) ** 3e0) ** 2e0)"));
}

#[test]
fn grouped_parameters_preserve_types_and_symbolic_grounded_branches() {
    let src = "module load #(parameter real r_base=5, r_load=r_base/2,
                             parameter integer count=2)(inout electrical a);
        electrical gnd;
        localparam real scale=2.0 ** 3.0 ** 2.0, gain=scale/count;
        analog I(gnd,a) <+ gain*V(0,a)/r_load;
    endmodule";
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    assert_eq!(ir.params["r_load"], 2.5);
    assert_eq!(ir.params["gain"], 32.);
    assert!(ir.internal_nodes.is_empty());
    let va = ir.emit_openvaf_va();
    for expected in [
        "parameter real r_base = 5;",
        "parameter real r_load = (r_base / 2);",
        "localparam real gain = (scale / count);",
        "I(a) <+ -(((gain * (-V(a))) / r_load));",
    ] {
        assert!(va.contains(expected), "{va}");
    }
    let typed = zams_vams::compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(typed.evaluate(&[2.5]).unwrap().branches[0].f, -32.);
}

#[test]
fn connectrules_match_port_aliases_in_both_directions() {
    let src = "connectmodule pad(inout wire d, inout electrical a);
        parameter real rail=2.0;
        parameter real vsup=rail;
    endconnectmodule
    connectmodule driver(input logic d, output electrical a);
        parameter real vsup=1.2;
    endconnectmodule
    connectmodule monitor(d,a);
        input real d;
        output electrical a;
    endconnectmodule
    connectrules cr;
        connect pad #(.rail(3.0)) (logic,electrical);
        connect driver (logic,electrical);
        connect monitor (real,electrical);
    endconnectrules
    module digital(inout logic io, output logic tx, input real x); endmodule
    module top;
        electrical io, tx, x;
        digital u(io,tx,x);
    endmodule";
    let cms = compile_vams(src, &Default::default())
        .unwrap()
        .inserted_connectmodules;
    assert_eq!(cms[0].direction, Direction::Bidir);
    assert_eq!(cms[0].connectmodule, "pad");
    assert_eq!(cms[0].params["vsup"], 3.);
    assert_eq!(cms[1].connectmodule, "driver");
    assert_eq!(cms[2].connectmodule, "monitor");
}

#[test]
fn default_connectrules_select_first_module_even_when_last_alphabetically() {
    let src = "connectmodule slow(input logic d, output electrical a); parameter real vsup=1.8; endconnectmodule
        connectmodule fast(input logic d, output electrical a); parameter real vsup=1.8; endconnectmodule
        connectrules z; connect slow (logic,electrical); endconnectrules
        connectrules a; connect fast (logic,electrical); endconnectrules
        module driver(output logic y); endmodule
        module top(output electrical pad); driver u(pad); endmodule";
    for (selector, expected) in [(None, "slow"), (Some("a"), "fast")] {
        let opts = ElaborateOptions {
            connectrules: selector.map(str::to_owned),
            ..Default::default()
        };
        let out = compile_vams(src, &opts).unwrap();
        assert_eq!(out.inserted_connectmodules[0].connectmodule, expected);
    }
}

#[test]
fn parent_logic_ports_face_electrical_children_in_the_local_direction() {
    let src = "connectmodule drive(input logic d, output electrical a); parameter real vsup=1.8; endconnectmodule
        connectrules config; connect drive (logic,electrical); endconnectrules
        module analog_cell(input electrical a, output electrical b, inout electrical c); endmodule
        module top(input logic din, output logic dout, inout logic pad);
          analog_cell u(.a(din), .b(dout), .c(pad));
        endmodule";
    let out = compile_vams(src, &Default::default()).unwrap();
    assert_eq!(out.ams_toml.matches("[[boundary]]").count(), 3);
    assert_eq!(out.analog_ir.nodes, ["din", "dout", "pad"]);
    assert_eq!(out.inserted_connectmodules.len(), 3);
    for (net, direction, module) in [
        ("top.din", Direction::L2e, "drive"),
        ("top.dout", Direction::E2l, "E2L_default"),
        ("top.pad", Direction::Bidir, "Bidir_default"),
    ] {
        let cm = out
            .inserted_connectmodules
            .iter()
            .find(|cm| cm.net_hier_path == net)
            .unwrap();
        assert_eq!(cm.direction, direction);
        assert_eq!(cm.connectmodule, module);
        assert!(out
            .manifest
            .boundaries
            .iter()
            .any(|b| b.hier_path == net && b.direction == direction));
    }
}

#[test]
fn input_taps_do_not_turn_logic_fanout_into_a_bidirectional_bridge() {
    let src = "connectmodule drive(input logic d, output electrical a); parameter real vsup=1.8; endconnectmodule
        connectrules config; connect drive (logic,electrical); endconnectrules
        module load(input electrical x); endmodule
        module tap(input x); endmodule
        module top(input logic din);
          load u(din);
          tap monitor(din);
        endmodule";
    for port in ["input electrical x", "input x", "input logic x"] {
        let out = compile_vams(&src.replace("input x", port), &Default::default()).unwrap();
        assert_eq!(out.inserted_connectmodules.len(), 1);
        let cm = &out.inserted_connectmodules[0];
        assert_eq!(cm.net_hier_path, "top.din");
        assert_eq!(cm.direction, Direction::L2e, "{port}");
        assert_eq!(cm.connectmodule, "drive");
        assert_eq!(out.manifest.boundaries[0].direction, Direction::L2e);
    }
    let driven = src.replace("input electrical x", "inout electrical x");
    let out = compile_vams(&driven, &Default::default()).unwrap();
    assert_eq!(out.inserted_connectmodules[0].direction, Direction::Bidir);
    assert_eq!(
        out.inserted_connectmodules[0].connectmodule,
        "Bidir_default"
    );
}

#[test]
fn directionless_wrapper_does_not_create_a_return_path() {
    let src = "module load(input electrical x); endmodule
        module wrap(p); load u(p); endmodule
        module top(input logic din); wrap w(din); endmodule";
    for (direction, port, expected) in [
        ("input", "p", Direction::L2e),
        ("inout", "p", Direction::Bidir),
        ("input", "inout p", Direction::Bidir),
    ] {
        let out = compile_vams(
            &src.replace("wrap(p)", &format!("wrap({port})"))
                .replace("input logic", &format!("{direction} logic")),
            &Default::default(),
        )
        .unwrap();
        assert_eq!(out.inserted_connectmodules.len(), 1);
        assert_eq!(out.inserted_connectmodules[0].direction, expected);
        assert_eq!(out.manifest.boundaries[0].direction, expected);
    }
}

#[test]
fn logic_peers_determine_the_rule_inside_an_untyped_wrapper() {
    let src = "connectmodule drive(input logic d, output electrical a);
          parameter real vsup=1.8, rout=50;
        endconnectmodule
        connectrules cr; connect drive #(.rout(25)) (logic, electrical); endconnectrules
        module load(inout electrical x); analog I(x) <+ V(x)/1000.0; endmodule
        module wrap(p); load u(p); endmodule
        module drv(output logic y); endmodule
        module top; logic sig; wrap w0(.p(sig)); drv d0(sig); endmodule";
    for port in ["p", "inout p"] {
        let src = src.replace("wrap(p)", &format!("wrap({port})"));
        let out = compile_vams(&src, &Default::default()).unwrap();
        assert_eq!(out.manifest.boundaries.len(), 1);
        assert!(out.ams_toml.contains("direction = \"l2e\""));
        let cm = &out.inserted_connectmodules[0];
        assert_eq!(cm.connectmodule, "drive");
        assert_eq!(cm.params["rout"], 25.);
        let bad = src.replace("rout(25)", "vsup(-1)");
        let errors = compile_vams(&bad, &Default::default()).unwrap_err();
        assert!(errors.iter().any(|d| d.code == "VAMS-L004"), "{errors:?}");
        for (dir, expected) in [("input", Direction::E2l), ("inout", Direction::Bidir)] {
            let other = src.replace("output logic", &format!("{dir} logic"));
            let out = compile_vams(&other, &Default::default()).unwrap();
            assert_eq!(out.manifest.boundaries[0].direction, expected);
        }
        let tapped = src
            .replace("inout electrical x", "input electrical x")
            .replace(
                "module top;",
                "module tap(input logic x); endmodule module top;",
            )
            .replace("drv d0(sig);", "drv d0(sig); tap t(sig);");
        let out = compile_vams(&tapped, &Default::default()).unwrap();
        assert_eq!(out.inserted_connectmodules[0].connectmodule, "drive");
    }
}

#[test]
fn directionless_wrapper_preserves_the_electrical_ports_return_path() {
    let source = "module drv(output logic y); endmodule
        module tap(input logic x); endmodule
        module wrap(p); drv d(p); tap t(p); endmodule
        module top(input electrical a, output electrical b);
            wrap left(a); wrap right(b);
        endmodule";
    let out = compile_vams(source, &Default::default()).unwrap();
    let bridges = &out.inserted_connectmodules;
    assert_eq!(bridges.len(), 2);
    assert_eq!(bridges[0].direction, Direction::Bidir);
    assert_eq!(bridges[1].direction, Direction::L2e);
}

#[test]
fn nested_logic_aliases_match_direct_crossings_in_serial_and_parallel() {
    let compile = || {
        let mut results = Vec::new();
        for port in ["p", "inout p"] {
            for (load, expected) in [("inout", Direction::Bidir), ("input", Direction::L2e)] {
                let src = format!(
                    "module load({load} electrical x); analog I(x) <+ V(x)/1000.0; endmodule
                     module wrap({port}); load u(p); endmodule
                     module drv(output logic y); endmodule
                     module dwrap(inout p); drv u(p); endmodule
                     module tap(input logic x); endmodule
                     module outer(p); tap t0(p); wrap w0(p); endmodule
                     module opaque(inout p); endmodule
                     module outbuf(output logic y); wrap w0(.p(y)); drv d0(y); endmodule
                     module direct(output logic y); load w0(y); drv d0(y); endmodule
                     module top;
                        logic sig, nested, flat, partial, q, refq, rx, pad;
                        load l(flat); drv d(flat); tap t(flat);
                        wrap w0(.p(sig)); dwrap d0(.p(sig)); tap t0(sig);
                        dwrap d1(nested); outer w1(nested);
                        load l2(partial); tap t2(partial); dwrap d2(partial);
                        outbuf b0(q); direct b1(refq);
                        tap t3(rx); wrap w3(rx);
                        wrap w4(pad); tap t4(pad); opaque io(pad);
                     endmodule"
                );
                let out = compile_vams(&src, &Default::default()).unwrap();
                let paths = [
                    ("top.flat", expected),
                    ("top.w0.p", expected),
                    ("top.w1.w0.p", expected),
                    ("top.partial", expected),
                    ("top.b0.w0.p", expected),
                    ("top.b1.y", expected),
                    ("top.w3.p", Direction::E2l),
                    ("top.w4.p", Direction::Bidir),
                ];
                assert_eq!(out.manifest.boundaries.len(), paths.len());
                for (path, dir) in paths {
                    let b = out
                        .manifest
                        .boundaries
                        .iter()
                        .find(|b| b.hier_path == path)
                        .unwrap();
                    let cm = &out.inserted_connectmodules[b.partition as usize];
                    assert_eq!(b.direction, dir, "{path} in {src}");
                    assert_eq!(cm.net_hier_path, path);
                    assert_eq!(cm.direction, dir);
                }
                results.push((
                    out.ams_toml,
                    out.analog_ir.emit_openvaf_va(),
                    out.inserted_connectmodules,
                ));
            }
        }
        results
    };
    let serial = compile();
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..4).map(|_| scope.spawn(compile)).collect();
        for worker in workers {
            assert_eq!(serial, worker.join().unwrap());
        }
    });
}

#[test]
fn untyped_wrappers_inherit_each_instances_discipline_and_range() {
    // Two levels of untyped aliases separate the declared buses from the
    // crossings. Reusing each wrapper in the leaf's own domain adds no bridge.
    let src = "
        discipline sampled; domain discrete; enddiscipline
        discipline pin; potential Voltage; enddiscipline
        connectmodule send(input logic d, output electrical a);
            parameter real vsup=2, rout=40;
        endconnectmodule
        connectmodule readback(input electrical a, output logic d);
            parameter real vsup=2;
        endconnectmodule
        connectrules z_first;
            connect send #(.rout(12)) (logic,electrical);
            connect send #(.rout(13)) (logic,electrical);
            connect readback (electrical,logic);
        endconnectrules
        connectrules a_last;
            connect send #(.rout(24)) (logic,electrical);
        endconnectrules
        module analog_leaf(input electrical x, output electrical y); endmodule
        module digital_leaf(input logic x, output logic y); endmodule
        module analog_stage(x,y);
            input x; output y;
            analog_leaf u(.y(y),.x(x));
        endmodule
        module digital_stage(input x, output y);
            digital_leaf u(x,y);
        endmodule
        module wrapper(input a, output b, input c, output d);
            analog_stage ana(a,b);
            digital_stage dig(.x(c),.y(d));
        endmodule
        module top(input sampled [7:0] tx, output sampled rx,
                   input pin sense, output pin drive);
            wrapper cross_domain(tx,rx,sense,drive);
            wrapper same_domain(sense,drive,tx,rx);
        endmodule";
    for (selector, resistance, receiver) in [
        (None, 12_f64, "readback"),
        (Some("a_last"), 24., "E2L_default"),
    ] {
        let opts = ElaborateOptions {
            connectrules: selector.map(str::to_owned),
            ..Default::default()
        };
        let out = compile_vams(src, &opts).unwrap();
        assert_eq!(out.analog_ir.nodes, ["tx", "rx", "sense", "drive"]);
        assert!(out.analog_ir.internal_nodes.is_empty());
        assert_eq!(out.manifest.boundaries.len(), 4);
        assert_eq!(out.inserted_connectmodules.len(), 4);
        for (suffix, direction, range) in [
            ("ana.x", Direction::L2e, Some((7, 0))),
            ("ana.y", Direction::E2l, None),
            ("dig.x", Direction::E2l, None),
            ("dig.y", Direction::L2e, None),
        ] {
            let path = format!("top.cross_domain.{suffix}");
            let boundary = out
                .manifest
                .boundaries
                .iter()
                .find(|b| b.hier_path == path)
                .unwrap();
            assert_eq!((boundary.direction, boundary.bit_range), (direction, range));
            let cm = out
                .inserted_connectmodules
                .iter()
                .find(|cm| cm.net_hier_path == path)
                .unwrap();
            assert_eq!(cm.direction, direction);
            if direction == Direction::L2e {
                assert_eq!(cm.connectmodule, "send");
                assert_eq!(cm.logic_model.unwrap().rhi.to_bits(), resistance.to_bits());
            } else {
                assert_eq!(cm.connectmodule, receiver);
            }
        }
        assert_eq!(AmsManifest::parse(&out.ams_toml).unwrap(), out.manifest);
        let repeat = compile_vams(src, &opts).unwrap();
        assert_eq!(repeat.ams_toml, out.ams_toml);
        assert_eq!(repeat.inserted_connectmodules, out.inserted_connectmodules);
    }
    let missing = ElaborateOptions {
        connectrules: Some("typo".into()),
        ..Default::default()
    };
    let errors = compile_vams(src, &missing).unwrap_err();
    assert_eq!(errors[0].code, "VAMS-ELAB010");
    assert!(errors[0].message.contains("connectrules 'typo'"));
}

#[test]
fn diamond_expands_both_arms_and_reports_only_active_back_edges() {
    let src = "module load(input electrical a, output electrical b, inout electrical c); endmodule
        module shared; logic drive, sense, pad; load u(drive,sense,pad); endmodule
        module left; shared cell(); endmodule
        module right; shared cell(); endmodule
        module diamond; left l(); right r(); endmodule
        module alpha; beta enter(); endmodule
        module beta; gamma descend(); endmodule
        module gamma; alpha again(); endmodule
        module bad; diamond ok(); alpha cycle(); endmodule";
    let mut opts = ElaborateOptions {
        top_module: Some("diamond".into()),
        ..Default::default()
    };
    let out = compile_vams(src, &opts).unwrap();
    zams_vams::compile_typed_vams(src, &opts).unwrap();
    assert_eq!(out.manifest.boundaries.len(), 6);
    for arm in ["l", "r"] {
        for (net, dir) in [
            ("drive", Direction::L2e),
            ("sense", Direction::E2l),
            ("pad", Direction::Bidir),
        ] {
            let path = format!("diamond.{arm}.cell.{net}");
            assert!(out
                .manifest
                .boundaries
                .iter()
                .any(|b| b.hier_path == path && b.direction == dir));
            assert!(out.analog_ir.nodes.contains(&path.replace('.', "_")));
        }
    }
    assert_eq!(AmsManifest::parse(&out.ams_toml).unwrap(), out.manifest);
    opts.top_module = Some("bad".into());
    for errors in [
        compile_vams(src, &opts).unwrap_err(),
        zams_vams::compile_typed_vams(src, &opts).unwrap_err(),
    ] {
        assert_eq!(errors.len(), 1);
        let d = &errors[0];
        assert_eq!((d.code, d.severity), ("VAMS-ELAB009", Severity::Error));
        assert!(
            d.message
                .ends_with("'again': alpha -> beta -> gamma -> alpha"),
            "{d}"
        );
        assert_eq!(d.span.start, src.find("alpha again").unwrap());
    }
}

#[test]
fn nested_custom_disciplines_match_only_their_own_rules_in_source_order() {
    let src = "
        discipline pad; potential Level; enddiscipline
        nature Level; units = \"V\"; abstol = 1u; endnature
        discipline bitstream; domain discrete; enddiscipline
        discipline other; domain discrete; enddiscipline
        connectmodule drive(input bitstream d, output pad a);
            parameter real vsup=2, rout=50, rhi=rout/2, rlo=1;
            localparam real total=rhi+rlo;
        endconnectmodule
        connectrules z;
            connect drive #(.rout(30),.rlo(rhi+1)) (bitstream,pad);
            connect drive #(.rout(70)) (bitstream,pad);
            connect drive #(.rout(90)) (logic,electrical);
        endconnectrules
        connectrules a;
            connect drive #(.rout(60)) (logic,electrical);
            connect drive #(.rout(80)) (bitstream,pad);
        endconnectrules
        module load(input pad a); endmodule
        module stage(input x); load u(x); endmodule
        module wrap(input x); stage u(.x(x)); endmodule
        module top(input bitstream [3:0] tx, input other alt);
            wrap first(tx); wrap second(alt);
        endmodule";
    for (selector, expected) in [(None, [30., 90.]), (Some("a"), [60., 60.])] {
        let opts = ElaborateOptions {
            connectrules: selector.map(str::to_owned),
            ..Default::default()
        };
        let out = compile_vams(src, &opts).unwrap();
        assert_eq!(out.inserted_connectmodules.len(), 2);
        for (cm, rout) in out.inserted_connectmodules.iter().zip(expected) {
            assert_eq!(cm.direction, Direction::L2e);
            assert_eq!(cm.params["rout"], rout);
            assert_eq!(cm.params["rhi"], rout / 2.);
        }
        if selector.is_none() {
            let p = &out.inserted_connectmodules[0].params;
            assert_eq!((p["rlo"], p["total"]), (16., 31.));
        }
        let first = &out.manifest.boundaries[0];
        assert_eq!(first.hier_path, "top.first.u.x");
        assert_eq!(first.bit_range, Some((3, 0)));
        assert_eq!(AmsManifest::parse(&out.ams_toml).unwrap(), out.manifest);
    }
}

#[test]
fn integer_ranges_and_duplicate_bindings_fail_at_the_offending_declaration() {
    for (src, token, reason) in [
        ("module m; parameter real k=2; localparam k=3; endmodule", "localparam", "duplicate parameter"),
        ("module m; endmodule module top; m u(); m u(); endmodule", "m u", "duplicate instance"),
        ("module m; parameter integer k=2; endmodule module top; m #(.k(2147483648)) u(); endmodule", "2147483648", "32-bit"),
        ("connectmodule c; parameter integer k=0.5; endconnectmodule module m; endmodule", "0.5", "32-bit"),
        ("connectmodule c(input logic d,output electrical a); parameter integer k=1; parameter real vsup=2; endconnectmodule
          connectrules r; connect c #(.k(2147483648)) (logic,electrical); endconnectrules
          module load(input electrical a); endmodule module top(input logic d); load u(d); endmodule", "2147483648", "32-bit"),
        ("module m; localparam real k=1+sqrt(missing); endmodule","missing","cannot resolve"),
    ] {
        for ds in [
            compile_vams(src, &Default::default()).unwrap_err(),
            zams_vams::compile_typed_vams(src, &Default::default()).unwrap_err(),
        ] {
            let d = &ds[0];
            assert!(d.message.contains(reason), "{d}");
            assert_eq!(d.span.start, src.rfind(token).unwrap(), "{d}");
        }
    }
}

#[test]
fn both_lowerings_check_local_terminals_and_inherited_domains_before_flattening() {
    for (leaf, connection, reason) in [
        ("I(p) <+ V(typo)", "a", "undeclared"),
        ("I(typo,p) <+ 1", "a", "undeclared"),
        ("I(p) <+ V(gnd)", "a", "unconnected"),
        ("I(p) <+ 1", "d", "electrical"),
        ("I(gnd) <+ V(p)", "d,a", "electrical"),
    ] {
        let src = format!(
            "discipline bits; domain discrete; enddiscipline
            module leaf(inout p,gnd); analog {leaf}; endmodule
            module top(inout electrical a,typo,input bits d); leaf u({connection}); endmodule"
        );
        for ds in [
            compile_vams(&src, &Default::default()).unwrap_err(),
            zams_vams::compile_typed_vams(&src, &Default::default()).unwrap_err(),
        ] {
            assert_eq!(ds[0].span.line, 2);
            assert!(ds[0].message.contains(reason), "{ds:?}");
        }
    }
}

#[test]
fn stateful_codegen_checks_nested_calls_at_the_operand() {
    for (expr, token, reason) in [
        ("laplace_nd(V(p), {1}, {1,0})", "{1,0}", "denominator"),
        (
            "laplace_nd(V(p), {1,missing}, {1,2})",
            "missing",
            "constant",
        ),
        ("laplace_nd(V(p), {1}, {1}, 0)", "0", "positive"),
        ("absdelay(V(p), 1+sqrt(-1))", "sqrt", "time-independent"),
        ("absdelay(V(p), -1p)", "-", "nonnegative"),
        ("ddt()", "ddt", "ddt"),
        ("idt()", "idt", "idt"),
    ] {
        let src = format!("module m(inout electrical p);\nanalog I(p) <+ 2*({expr}); endmodule");
        for ds in [
            compile_vams(&src, &Default::default()).unwrap_err(),
            zams_vams::compile_typed_vams(&src, &Default::default()).unwrap_err(),
        ] {
            let d = &ds[0];
            assert!(d.message.contains(reason), "{d}");
            assert_eq!(&src[d.span.start..d.span.end], token, "{d}");
        }
    }
}

#[test]
fn parallel_nested_lowerings_preserve_parameter_kinds_and_drop_redundant_kvl() {
    let src = "nature Level; units=\"V\"; abstol=1u; endnature
        module leaf #(parameter integer n=1)(inout electrical p,q);
            localparam half=n/2, enabled=(0 && 1/0) || (half==3);
            localparam real k=enabled ? (half+sqrt(4))/2.0 : 1/0;
            electrical unused;
            analog begin
                V(unused,unused) <+ 0;
                V(p,q) <+ n-n;
                I(p) <+ laplace_nd(absdelay(V(q),half*1n), {k}, {1,half}, Level)
                        + k*ddt(V(p)) + idt(V(p));
            end
        endmodule
        module wrap #(parameter integer count=2)(inout x);
            leaf #(.n(count+1)) u(x,x);
        endmodule
        module top(inout electrical a);
            localparam integer base=3;
            wrap #(.count(base*2)) w(a);
        endmodule";
    let compile = || {
        let out = compile_vams(src, &Default::default()).unwrap();
        let va = out.analog_ir.emit_openvaf_va();
        assert_eq!(out.analog_ir.params["top_w_u_k"], 2.5);
        assert!(
            va.contains("localparam integer top_w_u_n = (top_w_count + 1);"),
            "{va}"
        );
        assert!(
            va.contains("'{top_w_u_k}, '{1, top_w_u_half}, 1e-6)"),
            "{va}"
        );
        assert!(!va.contains("V(a, a)") && !va.contains("unused"));
        let ir = zams_vams::compile_typed_vams(src, &Default::default()).unwrap();
        assert_eq!(ir.contributions().len(), 1);
        assert_eq!(ir.integrator_sites().len(), 1);
        assert_eq!(ir.delay_taps()[0].td, 3. * 1e-9);
        assert_eq!(ir.laplace_sites()[0].numerator, [2.5]);
        assert_eq!(ir.laplace_sites()[0].denominator, [1., 3.]);
        let (bound, nodes) = ir.clone().bind_laplace_sites(vec![()], |_| Ok(())).unwrap();
        assert_eq!(nodes.len(), 3);
        let (bound, _) = bound.bind_delay_taps(nodes, |_| Ok(((), ()))).unwrap();
        bound.validate_current_law().unwrap();
        let row = &bound.evaluate(&[2., 0., 4., 0., 1., 0.5]).unwrap().branches[0];
        assert_eq!((row.f, row.q, row.dq_dv[0]), (4.5, 5., 2.5));
        (va, out.ams_toml, ir.fingerprint(), bound.fingerprint())
    };
    let serial = compile();
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..6).map(|_| scope.spawn(compile)).collect();
        for worker in workers {
            assert_eq!(serial, worker.join().unwrap());
        }
    });
}

#[test]
fn deep_wrapper_expansion_preserves_analog_and_boundary_order() {
    use std::fmt::Write;
    let mut src = String::from(
        "module drive(output logic d); endmodule
        module w0(inout x);
            analog I(x) <+ 1;
            drive d(x);
        endmodule\n",
    );
    for level in 1..=512 {
        writeln!(
            src,
            "module w{level}(inout x); w{} u(x); endmodule",
            level - 1
        )
        .unwrap();
    }
    src.push_str(
        "module top(inout electrical a,b);
        analog I(b) <+ 2;
        w512 left(a); w0 right(b); drive d(a);
        endmodule",
    );
    let out = compile_vams(&src, &Default::default()).unwrap();
    let names = out
        .inserted_connectmodules
        .iter()
        .map(|cm| cm.net_hier_path.as_str())
        .collect::<Vec<_>>();
    let deep = format!("top.left{}.x", ".u".repeat(512));
    assert_eq!(names, [deep.as_str(), "top.right.x", "top.a"]);
    for boundary in out.manifest.boundaries {
        assert_eq!(boundary.hier_path, names[boundary.partition as usize]);
    }
    let ir = zams_vams::compile_typed_vams(&src, &Default::default()).unwrap();
    assert_eq!(ir.nodes(), ["b", "a"]);
    assert_eq!(
        ir.contributions()
            .iter()
            .map(|c| c.positive)
            .collect::<Vec<_>>(),
        [Some(0), Some(1), Some(0)]
    );
}

#[test]
fn emitted_operator_tolerances_resolve_natures_and_keep_parameter_references() {
    let src = "nature Sense; abstol=2p; endnature
        module leaf(inout electrical p);
            parameter real tol=3p;
            analog I(p) <+ ddt(V(p),Sense) + idt(V(p),0,0,tol);
        endmodule
        module top(inout electrical a); leaf u(a); endmodule";
    let va = compile_vams(src, &Default::default())
        .unwrap()
        .analog_ir
        .emit_openvaf_va();
    assert!(va.contains("branch (a) top_u_$b0;"), "{va}");
    assert!(
        va.contains("ddt(V(top_u_$b0), 2e-12) + idt(V(top_u_$b0), 0, 0, top_u_tol)"),
        "{va}"
    );
    for (expr, reason) in [
        ("ddt(V(p),0)", "positive"),
        ("idt(V(p),0,0,bad)", "unresolved"),
        ("absdelay(V(p),2n,1n)", "maxdelay"),
        ("V(p)*typo", "unresolved parameter"),
    ] {
        let bad = src.replace("ddt(V(p),Sense)", expr);
        let errors = compile_vams(&bad, &Default::default()).unwrap_err();
        assert!(errors[0].message.contains(reason), "{errors:?}");
    }
}

#[test]
fn named_branches_require_custom_accessors_even_when_direct_probes_accept_aliases() {
    for (roles, direct, accessor, reason) in [
        (
            "potential Level; flow Current;",
            "I(out) <+ V(pin)",
            "V",
            "potential nature 'Level' uses accessor ReadLevel",
        ),
        (
            "potential Voltage; flow Drain;",
            "I(pin) <+ V(out)",
            "I",
            "flow nature 'Drain' uses accessor ReadDrain",
        ),
    ] {
        let src = format!(
            "module top(inout pad pin, inout electrical out);
                branch (pin) path;
                analog {direct};
            endmodule
            discipline pad; {roles} enddiscipline
            nature Level; access=ReadLevel; endnature
            nature Drain; access=ReadDrain; endnature"
        );
        let opts = ElaborateOptions::default();
        compile_vams(&src, &opts).unwrap();
        zams_vams::compile_typed_vams(&src, &opts).unwrap();

        let named = src.replace(&format!("{accessor}(pin)"), &format!("{accessor}(path)"));
        for errors in [
            compile_vams(&named, &opts).unwrap_err(),
            zams_vams::compile_typed_vams(&named, &opts).unwrap_err(),
        ] {
            let error = &errors[0];
            assert_eq!(error.code, "VAMS-L002");
            assert_eq!(
                error.span.start,
                named.find(&format!("{accessor}(path)")).unwrap()
            );
            assert!(error.message.contains(reason), "{error}");
        }
    }
}
