//! Exercise the same models through native evaluation and OpenVAF emission.
//! The frontend cannot read analog function definitions, so integer models
//! check the emitted helpers directly. Other models also re-import the VA.
use super::compile_osdi_if_available;
use zams_vams::{compile_typed_vams, compile_vams, AnalogIr, ElaborateOptions, TypedAnalogIr};

fn lower(src: &str, opts: &ElaborateOptions) -> (AnalogIr, TypedAnalogIr) {
    let out = compile_vams(src, opts).unwrap();
    assert!(out.inserted_connectmodules.is_empty());
    assert!(out.manifest.boundaries.is_empty());
    assert_eq!(out.analog_ir, compile_vams(src, opts).unwrap().analog_ir);
    let typed = compile_typed_vams(src, opts).unwrap();
    (out.analog_ir, typed)
}

fn check_currents(typed: &TypedAnalogIr, voltage: f64, expected: &[f64]) {
    let rows = typed.evaluate(&[voltage]).unwrap().branches;
    let values: Vec<_> = rows.iter().map(|row| row.f).collect();
    assert_eq!(values, expected, "V(p) = {voltage}");
    for row in rows {
        assert_eq!(row.df_dv, [0.]);
    }
}

#[test]
fn signed_arithmetic_preserves_integer_and_real_consumers() {
    let cases = [
        ("N/D", -2.),
        ("N%D", -1.),
        ("M/(-1)", -2147483648.),
        ("M%(-1)", 0.),
        ("(N**D)/2", -171.),
        ("(N**D)/2.0", -171.5),
        ("N/(N/D)", 3.),
        ("2**(D**2)", 512.),
        ("N**(-D)", 0.),
        ("(-1)**(-D)", -1.),
        ("0**0", 1.),
        ("wide/2", 0.),
        ("(3**40) & 1", 1.),
        ("(2**40)/2", 0.),
        ("(2**31)/2", -1073741824.),
        ("wide+N", -7.),
        ("(M-1)*D", 2147483645.),
    ];
    let mut src = String::from(
        "module arithmetic(inout electrical p);
        parameter integer N=-7, D=3, M=-2147483648;
        localparam integer quotient=N/D, remainder=N%D;
        localparam wide=2**32;
        analog begin\n",
    );
    for (expr, _) in cases {
        src.push_str(&format!("I(p) <+ {expr};\n"));
    }
    src.push_str("end endmodule");
    let (ir, typed) = lower(&src, &Default::default());
    assert_eq!(ir.params["quotient"], -2.);
    assert_eq!(ir.params["remainder"], -1.);
    assert_eq!(ir.params["wide"], 0.);
    let rows = typed.evaluate(&[0.]).unwrap().branches;
    assert_eq!(rows.len(), cases.len());
    for ((expr, expected), row) in cases.into_iter().zip(rows) {
        assert_eq!(row.f, expected, "{expr}");
    }
    let va = ir.emit_openvaf_va();
    for call in [
        "arithmetic_$idiv0(arithmetic_$ipow0(N, D), 2)",
        "(arithmetic_$ipow0(N, D) / 2e0)",
        "arithmetic_$idiv0(N, arithmetic_$idiv1(N, D))",
        "arithmetic_$ipow0(2, arithmetic_$ipow1(D, 2))",
        "arithmetic_$idiv0(wide, 2)",
        "arithmetic_$iadd0(wide, N)",
    ] {
        assert!(
            va.contains(&format!("I(p) <+ {call};")),
            "{call} missing in {va}"
        );
    }
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn constant_integer_powers_and_right_shifts_fold_in_parameter_defaults() {
    for (declaration, name, expected) in [
        ("localparam real k=2**3", "k", 8.),
        ("localparam wide=2**32", "wide", 0.),
        ("parameter integer k=3**40", "k", 689956897.),
        ("parameter real k=2**31", "k", -2147483648.),
        ("localparam integer k=(-1 >> 1)", "k", 2147483647.),
        ("localparam integer k=(-7 >>> 2)", "k", -2.),
    ] {
        let src = format!(
            "module defaults(inout electrical p);
             {declaration};
             analog I(p) <+ {name}; endmodule"
        );
        let (ir, typed) = lower(&src, &Default::default());
        check_currents(&typed, 0., &[expected]);
        let va = ir.emit_openvaf_va();
        assert!(va.contains(&format!(" {name} = {expected:e};")), "{va}");
        assert!(!va.contains("analog function"), "{va}");
        compile_osdi_if_available(&ir.module_name, &va);
    }
}

#[test]
fn parameter_dependent_integer_powers_compile_without_freezing_overrides() {
    for declaration in [
        "localparam integer",
        "parameter integer",
        "localparam real",
        "parameter real",
    ] {
        let src = format!(
            "module defaults(inout electrical p);
             parameter integer N=2;
             parameter integer M=3;
             {declaration} k=N**M;
             analog I(p) <+ k; endmodule"
        );
        let (ir, typed) = lower(&src, &Default::default());
        check_currents(&typed, 0., &[8.]);
        let va = ir.emit_openvaf_va();
        assert!(
            va.contains(&format!("{declaration} k = defaults_$iparam_pow0(N, M);")),
            "{va}"
        );
        assert!(!va.contains("while") && !va.contains("pow("), "{va}");
        compile_osdi_if_available(&ir.module_name, &va);
    }
}

#[test]
fn nested_parameter_powers_keep_separate_operands() {
    let src = "module chain(inout electrical p);
        parameter integer N=2, M=3;
        localparam real k=N**(M**N);
        analog I(p) <+ k; endmodule";
    let (ir, typed) = lower(src, &Default::default());
    check_currents(&typed, 0., &[512.]);
    let va = ir.emit_openvaf_va();
    assert!(
        va.contains("chain_$iparam_pow0(N, chain_$iparam_pow1(M, N))"),
        "{va}"
    );
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn logical_shift_of_parameter_power_keeps_the_sign_bit_as_data() {
    let src = "module shifted(inout electrical p);
        parameter integer N=-2, M=3;
        localparam k=(N**M) >> 1;
        analog begin I(p) <+ k; I(p) <+ (N**M) >> 1; end endmodule";
    let (ir, typed) = lower(src, &Default::default());
    check_currents(&typed, 0., &[2147483644., 2147483644.]);
    let va = ir.emit_openvaf_va();
    assert!(
        va.contains("shifted_$iparam_shr0(shifted_$iparam_pow0(N, M), 1)"),
        "{va}"
    );
    assert!(
        va.contains("shifted_$ishr0(shifted_$ipow0(N, M), 1)"),
        "{va}"
    );
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn shift_counts_preserve_sign_and_word_boundaries() {
    let src = "module shifts(inout electrical p);
        parameter integer N=-8;
        integer count;
        analog begin
            count=V(p);
            I(p) <+ N << count;
            I(p) <+ N <<< count;
            I(p) <+ N >> count;
            I(p) <+ N >>> count;
            I(p) <+ N >> (2**32);
            I(p) <+ N >>> (2**32);
        end endmodule";
    let mut opts = ElaborateOptions::default();
    opts.lint.strict_discontinuity = false;
    let (ir, typed) = lower(src, &opts);
    for (count, left, logical, signed) in [
        (0., -8., -8., -8.),
        (1., -16., 2147483644., -4.),
        (2.5, -64., 536870911., -1.),
        (31., 0., 1., -1.),
        (32., 0., 0., -1.),
        (33., 0., 0., -1.),
    ] {
        // The integer expression 2**32 wraps to a zero shift count.
        check_currents(&typed, count, &[left, left, logical, signed, -8., -8.]);
    }
    let err = typed.evaluate(&[-0.5]).unwrap_err();
    assert_eq!(err.code, "VAMS-EVAL002");
    assert!(err.message.contains("negative shift count"), "{err}");
    let va = ir.emit_openvaf_va();
    assert_eq!(va.matches("shifts_$ishl0(N, count)").count(), 2);
    assert!(
        va.contains("shifts_$ishr0(N, shifts_$ipow0(2, 32))"),
        "{va}"
    );
    assert!(
        va.contains("shifts_$iashr0(N, shifts_$ipow0(2, 32))"),
        "{va}"
    );
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn shift_and_bitwise_guards_propagate_nan_and_infinity() {
    // Select one failing operand at a time. A zero mask or an over-wide
    // shift must not silently turn a domain error into a valid word.
    let src = "module guards(inout electrical p);
        analog begin
            I(p) <+ (7 << (V(p)==1 ? -1 : 1)) & 0;
            I(p) <+ 0 | (((V(p)==2 ? 0 : -2) ** (V(p)==2 ? -1 : 1)) >>> 1);
            I(p) <+ (7 >> (0 ** (V(p)==3 ? -1 : 0))) ^ 1;
            I(p) <+ ~((1 / (V(p)==4 ? 0 : 1)) <<< 2);
            I(p) <+ ((V(p)==5 ? 0 : 2) ** (V(p)==5 ? -1 : 3)) ^~ 7;
            I(p) <+ 0 & (1 % (V(p)==6 ? 0 : 2));
        end endmodule";
    let mut opts = ElaborateOptions::default();
    opts.lint.strict_discontinuity = false;
    let (ir, typed) = lower(src, &opts);
    check_currents(&typed, 0., &[0., -1., 2., -5., -16., 0.]);
    for selector in 1..=6 {
        let err = typed.evaluate(&[selector as f64]).unwrap_err();
        assert_eq!(err.code, "VAMS-EVAL002", "{selector}: {err}");
        assert_eq!(err.span.line, selector + 2, "{err}");
    }

    // OpenVAF's ordered != returns false on NaN. Check the negated
    // equality on *both* real inputs before any integer conversion.
    let va = ir.emit_openvaf_va();
    let helper = |name: &str| {
        let header = format!("analog function real guards_$i{name};");
        let mut declarations = ir
            .parameter_declarations
            .iter()
            .filter(|d| d.starts_with(&header));
        let body = declarations
            .next()
            .unwrap_or_else(|| panic!("missing {header} in {va}"));
        assert!(declarations.next().is_none(), "duplicate {header} in {va}");
        body
    };
    assert!(
        va.contains("low = abs(x) - abs(x) == 0.0 ? x : 0.0;"),
        "{va}"
    );
    for name in ["div0", "mod1"] {
        let body = helper(name);
        assert!(
            body.contains(
                "!(abs(x) - abs(x) == 0.0 && abs(y) - abs(y) == 0.0 && divisor != 0.0) ? (0.0 / 0.0) :"
            ),
            "{body}"
        );
    }
    for name in ["shl0", "ashr1", "shr0"] {
        let body = helper(name);
        assert!(
            body.contains("bits = (count >= 0 && count < 32) ? count : 0;"),
            "{body}"
        );
        assert!(
            body.contains("!(abs(raw_value) - abs(raw_value) == 0.0 &&")
                && body.contains("abs(count) - abs(count) == 0.0 && count >= 0) ? (0.0 / 0.0) :"),
            "{body}"
        );
    }
    for (name, op) in [("and0", "&"), ("or0", "|"), ("xor0", "^"), ("xnor0", "^~")] {
        let body = helper(name);
        assert!(
            body.contains("!(abs(x) - abs(x) == 0.0 && abs(y) - abs(y) == 0.0) ? (0.0 / 0.0) :"),
            "{body}"
        );
        assert!(
            body.contains(&format!("guards_$iword(x) {op} guards_$iword(y)")),
            "{body}"
        );
    }
    compile_osdi_if_available(&ir.module_name, &va);
}

fn check_reimport(typed: &TypedAnalogIr, va: &str, bias: &[f64]) {
    let flat = compile_typed_vams(va, &Default::default()).unwrap();
    assert_eq!(flat.nodes(), typed.nodes(), "{va}");
    assert_eq!(flat.contributions().len(), typed.contributions().len());
    for (actual, expected) in flat.contributions().iter().zip(typed.contributions()) {
        assert_eq!(
            (actual.kind, actual.positive, actual.negative),
            (expected.kind, expected.positive, expected.negative),
            "{va}"
        );
    }
    assert_eq!(
        flat.evaluate(bias).unwrap(),
        typed.evaluate(bias).unwrap(),
        "{va}"
    );
}

#[test]
fn flattened_ddx_keeps_voltage_orientation_and_current_branch_identity() {
    let src = "module leaf(inout electrical p,n,o);
            branch (p,n) sense;
            analog begin
                V(sense) <+ 0;
                I(o) <+ ddx(V(p,n), V(n,p));
                I(o) <+ ddx(V(p), V(0,p));
                I(o) <+ ddx(I(sense), I(sense));
            end
        endmodule
        module top(inout electrical a,b,out);
            leaf u(a,b,out);
        endmodule";
    let ir = compile_vams(src, &Default::default()).unwrap().analog_ir;
    let va = ir.emit_openvaf_va();
    for expr in [
        "(-ddx(V(top_u_$b1), V(a, b)))",
        "(-ddx(V(top_u_$b2), V(a)))",
        "ddx(I(top_u_sense), I(top_u_sense))",
    ] {
        assert!(va.contains(expr), "missing {expr} in {va}");
    }
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn flattened_instances_keep_distinct_nodes_branches_and_overrides() {
    // The instance paths a_b and a.b would collide if joined verbatim.
    let src = "module leaf #(parameter real gain=1)(inout electrical p,n);
            electrical mid;
            branch (p,mid) path;
            analog begin
                I(path) <+ gain*V(path);
                I(mid,n) <+ ddt(V(mid,n));
            end
        endmodule
        module wrap #(parameter real scale=1)(inout electrical x,y);
            leaf #(.gain(2*scale)) b(.n(x), .p(y));
        endmodule
        module bank(inout electrical hi,lo);
            parameter real k=3;
            leaf #(.gain(k)) a_b(hi,lo);
            wrap #(.scale(k+1)) a(hi,lo);
        endmodule";
    let (ir, typed) = lower(src, &Default::default());
    assert_eq!(ir.nodes, ["hi", "lo"]);
    assert_eq!(ir.internal_nodes, ["bank_a$ub_mid", "bank_a_b_mid"]);
    assert_eq!(ir.branches.len(), 4);
    for (prefix, p, n, gain) in [("bank_a$ub", "hi", "lo", 3.), ("bank_a_b", "lo", "hi", 8.)] {
        let mid = format!("{prefix}_mid");
        assert_eq!(ir.params[&format!("{prefix}_gain")], gain);
        assert_eq!(
            ir.branches[&format!("{prefix}_path")],
            (p.into(), mid.clone())
        );
        assert_eq!(ir.branches[&format!("{prefix}_$b0")], (mid, n.into()));
    }
    let va = ir.emit_openvaf_va();
    assert_eq!(va.matches("module ").count(), 1);
    assert!(
        va.contains("localparam real bank_a_b_gain = (2 * bank_a_scale);"),
        "{va}"
    );
    assert_eq!(typed.nodes(), ["hi", "bank_a$ub_mid", "lo", "bank_a_b_mid"]);
    let bias = [5., 3., 1., 2.];
    let rows = typed.evaluate(&bias).unwrap().branches;
    assert_eq!(
        [rows[0].f, rows[1].q, rows[2].f, rows[3].q],
        [6., 2., -8., -3.]
    );
    check_reimport(&typed, &va, &bias);
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn custom_discipline_aliases_emit_electrical_ports_and_probes() {
    let src = "module aliases(inout pad a, inout sense b, inout sensor c, inout sink d);
            sense a;
            branch (a,b) path;
            analog begin
                I(path) <+ 2*V(path);
                I(d) <+ V(c);
            end
        endmodule
        discipline pad; domain continuous; potential Voltage; flow Current; enddiscipline
        discipline sense; flow Current; potential Voltage; enddiscipline
        discipline sensor; potential Level; flow Current; enddiscipline
        discipline sink; potential Voltage; flow Drain; enddiscipline
        nature Level; access=ReadLevel; endnature
        nature Drain; access=ReadDrain; endnature";
    let (ir, typed) = lower(src, &Default::default());
    assert_eq!(ir.nodes, ["a", "b", "c", "d"]);
    assert!(ir.internal_nodes.is_empty());
    assert_eq!(ir.branches["path"], ("a".into(), "b".into()));
    let va = ir.emit_openvaf_va();
    for line in [
        "electrical a, b, c, d;",
        "branch (a, b) path;",
        "I(path) <+ (2 * V(path));",
        "I(d) <+ V(c);",
    ] {
        assert!(va.contains(line), "missing {line} in {va}");
    }
    assert_eq!(typed.nodes(), ["a", "b", "d", "c"]);
    let bias = [3., 1., 0., -2.];
    let rows = typed.evaluate(&bias).unwrap().branches;
    assert_eq!([rows[0].f, rows[1].f], [4., -2.]);
    check_reimport(&typed, &va, &bias);
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn incompatible_discipline_aliases_fail_before_flattening() {
    for binding in [
        "potential Voltage; flow Charge;",
        "potential Voltage;",
        "potential Current; flow Voltage;",
        "domain discrete;",
    ] {
        let src = format!(
            "discipline pad; potential Voltage; flow Current; enddiscipline
            discipline other; {binding} enddiscipline
            module top(inout pad p, inout other n);
                branch (p,n) path;
                analog I(path) <+ V(path);
            endmodule"
        );
        let opts = Default::default();
        for errors in [
            compile_vams(&src, &opts).unwrap_err(),
            compile_typed_vams(&src, &opts).unwrap_err(),
        ] {
            assert!(
                errors.iter().any(|d| d.code == "VAMS-L002"
                    && d.span.start == src.find("n) path").unwrap()
                    && d.message.contains("mismatched disciplines")),
                "{binding}: {errors:?}"
            );
        }
    }
}

#[test]
fn noise_labels_preserve_utf8_and_verilog_escapes() {
    let src = r#"module noise_labels(inout electrical p);
        analog I(p) <+ white_noise(1e-12, "µΩ é \"sense\" \\");
        endmodule"#;
    let opts = ElaborateOptions::default();
    let (ir, typed) = lower(src, &opts);
    let va = ir.emit_openvaf_va();
    let imported = compile_typed_vams(&va, &opts).unwrap();
    for model in [&typed, &imported] {
        assert_eq!(
            model.noise_rows()[0].label.as_deref(),
            Some("µΩ e\u{301} \"sense\" \\")
        );
    }
    compile_osdi_if_available(&ir.module_name, &va);
}

#[test]
fn integer_assignment_rounds_before_signed_word_wrap() {
    let src = "module quantizer(inout electrical p);
        integer sample;
        analog begin
            sample = V(p);
            I(p) <+ sample;
            I(p) <+ sample / 2.0;
        end endmodule";
    let mut opts = ElaborateOptions::default();
    opts.lint.strict_discontinuity = false;
    let (ir, typed) = lower(src, &opts);
    // Adding 0.5 before truncation would round this neighbor up to one.
    let below_half = f64::from_bits(0.5_f64.to_bits() - 1);
    for (bias, sample) in [
        (below_half, 0.),
        (-below_half, 0.),
        (0.5, 1.),
        (-0.5, -1.),
        (2147483647.5, -2147483648.),
        (-2147483648.5, 2147483647.),
    ] {
        check_currents(&typed, bias, &[sample, sample / 2.]);
    }
    let va = ir.emit_openvaf_va();
    assert!(va.contains("sample = quantizer_$iint(V(p));"), "{va}");
    assert!(va.contains("magnitude - whole >= 0.5"), "{va}");
    assert!(va.contains("I(p) <+ (sample / 2e0);"), "{va}");
    compile_osdi_if_available(&ir.module_name, &va);
}
