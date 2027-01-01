//! Verilog-AMS subset frontend, auto-connectmodule elaborator, `AmsManifest` / `ams.toml`
//! generator, and lowered analog IR for zams.

mod analog;
pub mod ast;
pub mod connect;
pub mod elab;
pub mod ir;
pub mod lexer;
pub mod lint;
pub mod parser;
mod range;
pub mod typed;
pub mod veryl;
pub use veryl::{
    VerylCompilationPlan, VerylManifest, VerylModule, VerylPort, VerylProject, VerylRunnerContract,
};

pub use ast::{
    AccessKind, AnalogBlock, AnalogEvent, AnalogFor, AnalogStmt, BinaryOp, BitRange, BranchAccess,
    BranchDecl, ConnectMode, ConnectModuleDecl, ConnectRule, ConnectRulesDecl, ContinuousAssign,
    Diagnostic, DisciplineDecl, DomainKind, Expr, GenerateFor, InstanceDecl, ModuleDecl,
    NatureDecl, NetDecl, NumberLiteral, NumericKind, ParamConstraint, ParamDecl, ParamRange,
    PortConnection, PortDecl, PortDir, Severity, SourceFile, Span, Timescale, TopItem, UnaryOp,
};
pub use elab::{
    elaborate, emit_ams_toml, ElaborateOptions, ElaborationOutput, InsertedConnectModule,
};
pub use ir::{AnalogElement, AnalogIr};
pub use lexer::{tokenize, Token, TokenKind};
pub use lint::{lint_source, LintConfig};
pub use parser::{
    parse_config, parse_vams, ConfigAction, ConfigDecl, ConfigRule, ConfigSelector, InstanceUse,
};
pub use typed::constant::ParameterValues;
pub use typed::{LaplaceSite, LaplaceTolerance, TypedAnalogIr};

/// Compiles the analog contributions of the selected hierarchy for native evaluation.
/// A single argument to `V` or `I` may name a module-local `branch (p, n) b;`.
/// Its orientation is preserved when resolving the terminals for each instance.
/// Branch endpoints must resolve to a declared net, a connected port, or ground.
/// An omitted return terminal, numeric zero, and the SPICE ground name `gnd`
/// (case-insensitive) denote the reference. A child formal follows its actual
/// connection, including when that formal is named `gnd`.
/// Each unconditional `idt(u)` introduces an auxiliary input after the node voltages.
/// The DC equations must provide feedback for its state. This standalone entry point
/// checks the selected hierarchy assuming independently terminated external ports.
/// Unsupported expressions and analog statements produce source-located diagnostics.
///
/// ```
/// use zams_vams::compile_typed_vams;
/// let src = "module rc(inout electrical p); analog I(p) <+ V(p)/2 + 3*ddt(V(p)); endmodule";
/// let ir = compile_typed_vams(src, &Default::default()).unwrap();
/// let point = ir.evaluate(&[4.0]).unwrap();
/// let branch = &point.branches[0];
/// assert_eq!((branch.f, branch.q), (2.0, 12.0));
/// assert_eq!((&branch.df_dv[..], &branch.dq_dv[..]), (&[0.5][..], &[3.0][..]));
/// ```
pub fn compile_typed_vams(
    src: &str,
    opts: &ElaborateOptions,
) -> Result<TypedAnalogIr, Vec<Diagnostic>> {
    compile_typed(src, opts, false)
}

/// Compile a partition whose top-level terminals may be coupled by external
/// circuit elements. The binder must check the assembled DC Jacobian at the
/// operating point to verify that those elements actually close the loop.
pub fn compile_typed_vams_for_circuit(
    src: &str,
    opts: &ElaborateOptions,
) -> Result<TypedAnalogIr, Vec<Diagnostic>> {
    compile_typed(src, opts, true)
}

fn compile_typed(
    src: &str,
    opts: &ElaborateOptions,
    external_feedback: bool,
) -> Result<TypedAnalogIr, Vec<Diagnostic>> {
    let ast = parser::parse_typed_source(src)?;
    let mut typed = TypedAnalogIr::default();
    elab::elaborate_inner(&ast, opts, Some(&mut typed), None)?;
    typed.resolve_contribution_kinds().map_err(|d| vec![d])?;
    typed.validate_voltage_branches().map_err(|d| vec![d])?;
    // A jump in an integrator input can also make its DC slope vanish.
    // Diagnose the offending switch before analyzing the feedback loop.
    if opts.lint.strict_discontinuity {
        typed.validate_current_continuity().map_err(|d| vec![d])?;
    }
    typed.validate_constant_domains().map_err(|d| vec![d])?;
    typed
        .validate_dc_feedback(external_feedback)
        .map_err(|d| vec![d])?;
    Ok(typed)
}

/// Convenience entry point: lexes, parses, lints, and elaborates a Verilog-AMS source string.
pub fn compile_vams(
    src: &str,
    opts: &ElaborateOptions,
) -> Result<ElaborationOutput, Vec<Diagnostic>> {
    let ast = parse_vams(src)?;
    elaborate(&ast, opts)
}

/// Like [`compile_vams`], with source locations for features that can prevent
/// loading the generated OSDI library. Only the compiled descriptor determines
/// whether the compiler actually emitted an unsupported extension.
pub fn compile_vams_for_osdi(
    src: &str,
    opts: &ElaborateOptions,
) -> Result<ElaborationOutput, Vec<Diagnostic>> {
    let ast = parser::parse_osdi(src)?;
    let mut sites = std::collections::BTreeMap::new();
    let mut out = elab::elaborate_inner(&ast, opts, None, Some(&mut sites))?;
    for (feature, span) in sites {
        out.diagnostics.push(Diagnostic::warning(
            "VAMS-OSDI001",
            span,
            format!("zams cannot load an OSDI 0.5 descriptor that requires {feature}"),
        ));
    }
    Ok(out)
}

#[test]
fn osdi_warnings_follow_selected_hierarchy_and_leave_emission_unchanged() {
    let src = r#"
module unused(inout electrical p);
    analog I(p) <+ absdelay(V(p), 42p);
endmodule
module cell_a(inout electrical p);
    analog begin
        I(p) <+ 2*absdelay(V(p), 1p) + $abstime;
        $discontinuity(1);
    end
endmodule
module top(inout electrical p, inout electrical q);
    cell_a a(p);
    cell_a b(p);
    analog V(q) <+ transition(1,0,1p);
endmodule"#;
    let opts = ElaborateOptions {
        top_module: Some("top".into()),
        ..Default::default()
    };
    let plain = compile_vams(src, &opts).unwrap();
    let out = compile_vams_for_osdi(src, &opts).unwrap();
    assert_eq!(plain.analog_ir, out.analog_ir);
    let warnings: Vec<_> = out
        .diagnostics
        .iter()
        .filter(|d| d.code == "VAMS-OSDI001")
        .collect();
    assert_eq!(warnings.len(), 3);
    for (d, name) in warnings
        .iter()
        .zip(["absdelay", "$discontinuity", "transition"])
    {
        assert_eq!(d.severity, Severity::Warning);
        assert!(src[d.span.start..].starts_with(name), "{d}");
        assert!(d.message.contains(name.trim_start_matches('$')));
        assert!(d.message.contains("OSDI 0.5"));
    }
    assert_eq!(warnings[0].span.line, 7);
}

#[test]
fn osdi_noise_drives_are_private_per_call_and_shared_per_assignment() {
    let source = r#"`include "constants.vams"
module amp(inout electrical g,d,amp_$noise0);
  real w;
  analog begin
    w = white_noise(1e-18,"shared");
    I(g) <+ w;
    I(d) <+ w;
    I(d) <+ sqrt(2*`P_Q*abs(V(g))) * white_noise(1.0,"shot");
    I(d) <+ V(g) * flicker_noise(1e-16,1,"f");
    I(g) <+ white_noise(1e-20,"direct");
  end
endmodule"#;
    let ir = compile_vams_for_osdi(source, &Default::default())
        .unwrap()
        .analog_ir;
    assert_eq!(ir.internal_nodes.len(), 3);
    let va = ir.emit_openvaf_va();
    assert_eq!(va.matches("white_noise(").count(), 3);
    assert_eq!(va.matches("flicker_noise(").count(), 1);
    assert!(va.contains("I(g) <+ w;") && va.contains("I(d) <+ w;"));
    for node in &ir.internal_nodes {
        assert!(!ir.nodes.contains(node));
        assert_eq!(va.matches(&format!("I({node})")).count(), 1);
        assert_eq!(va.matches(&format!("V({node})")).count(), 2);
    }
}
