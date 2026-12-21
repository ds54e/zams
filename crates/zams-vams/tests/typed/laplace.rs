use super::{close, compile, AccessKind, TypedAnalogIr};
use zams_vams::{
    compile_typed_vams, compile_typed_vams_for_circuit, tokenize, typed::Capabilities,
    LaplaceTolerance, TokenKind,
};

#[test]
fn butterworth_notch_and_allpass_normalize_in_all_four_forms() {
    // The root lists deliberately separate conjugates. Frequencies are scaled
    // away from unity to distinguish (1-s/r) from the monic factor (s-r).
    let poles = "{-0.7653668647301796,1.8477590650225735,
        -1.8477590650225735,-0.7653668647301796,
        -0.7653668647301796,-1.8477590650225735,
        -1.8477590650225735,0.7653668647301796}";
    for (zeros, poles, n, d, numerator, denominator) in [
        (
            "",
            poles,
            "'{1}",
            "{1,1.3065629648763766,0.8535533905932737,0.32664074121909414,0.0625}",
            &[1.][..],
            &[
                1.,
                1.3065629648763766,
                0.8535533905932737,
                0.32664074121909414,
                0.0625,
            ][..],
        ),
        (
            "'{0,2,0,-2}",
            "{-1,2,-1,-2}",
            "{1,0,0.25}",
            "'{1,0.4,0.2}",
            &[1., 0., 0.25],
            &[1., 0.4, 0.2],
        ),
        (
            "{2,0}",
            "'{-2,0}",
            "{1,-0.5}",
            "{1,0.5}",
            &[1., -0.5],
            &[1., 0.5],
        ),
    ] {
        for (form, num, den) in [
            ("nd", n, d),
            ("zp", zeros, poles),
            ("np", n, poles),
            ("zd", zeros, d),
        ] {
            let ir = compile(&format!("I(a) <+ laplace_{form}(V(b), {num}, {den});"));
            let [site] = ir.laplace_sites() else {
                panic!("expected one {form} site")
            };
            for (coeff, oracle) in [
                (&site.numerator, numerator),
                (&site.denominator, denominator),
            ] {
                assert_eq!(coeff.len(), oracle.len());
                for (&actual, &expected) in coeff.iter().zip(oracle) {
                    close(actual, expected, 8. * f64::EPSILON * expected.abs());
                }
            }
            assert_eq!(ir.integrator_sites().len(), 0);
            assert_eq!(
                ir.capabilities().bits(),
                Capabilities::LAPLACE | Capabilities::CHECKPOINT
            );
            for err in [
                ir.validate_current_law().unwrap_err(),
                ir.evaluate(&[0.; 2]).unwrap_err(),
            ] {
                assert!(err.message.contains("unbound Laplace"));
                assert_eq!(err.span, site.span);
            }
        }
    }
}

#[test]
fn laplace_site_wiring_uses_instance_parameters_and_nested_input_registers() {
    let src = "module leaf(inout electrical p,n);
        parameter real k=1;
        analog I(p,n) <+ 2*laplace_zd(laplace_np(V(p,n), '{k+1}, {-k,0}), '{0,0}, {1,k}, k*1n);
        endmodule
        module top(inout electrical p,n);
        leaf #(.k(2)) a(p,n);
        leaf #(.k(4)) b(n,p);
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert_eq!(ir.laplace_sites().len(), 4);
    for ([inner, outer], k) in ir.laplace_sites().as_chunks::<2>().0.iter().zip([2., 4.]) {
        assert_eq!(inner.numerator, [k + 1.]);
        assert_eq!(inner.denominator, [1., 1. / k]);
        assert_eq!(inner.output, outer.input);
        assert_eq!(outer.numerator, [0., 1.]);
        assert_eq!(outer.denominator, [1., k]);
        assert_eq!(outer.tolerance, Some(LaplaceTolerance::Absolute(k * 1e-9)));
        assert_eq!(&src[inner.span.start..inner.span.end], "laplace_np");
    }
    let tokens = tokenize("'{1}, {1}").unwrap();
    assert_eq!(
        (tokens[0].kind.clone(), tokens[0].span.end),
        (TokenKind::ApostropheLBrace, 2)
    );
    assert_eq!(tokens[4].kind, TokenKind::LBrace);
}

#[test]
fn laplace_rejections_are_source_located() {
    for (rhs, diagnostic, token) in [
        ("laplace_nd(V(a), 1)", "expected laplace_nd", "laplace_nd"),
        ("laplace_nd(V(a), 1, {1})", "constant array", "1"),
        ("laplace_zp(V(a), {}, {-1})", "real, imaginary", "{-1}"),
        (
            "laplace_np(V(a), {1}, {-1,2,-1,2})",
            "conjugate",
            "{-1,2,-1,2}",
        ),
        ("laplace_zp(V(a), {1,1}, {-1,-1})", "conjugate", "{1,1}"),
        ("laplace_nd(V(a), {1,2}, {1})", "degree exceeds", "{1,2}"),
        ("laplace_nd(V(a), {}, {1})", "empty", "{}"),
        ("laplace_nd(V(a), {1}, {})", "empty", "{}"),
        ("laplace_nd(V(a), {1}, {0})", "zero highest", "{0}"),
        ("laplace_nd(V(a), {1}, {1,0})", "zero highest", "{1,0}"),
        (
            "laplace_nd(V(a), {1}, {0,0,1})",
            "one origin pole",
            "{0,0,1}",
        ),
        (
            "laplace_zp(V(a), {}, {0,0,-1,0,0,0})",
            "one origin pole",
            "{0,0,-1,0,0,0}",
        ),
        (
            "laplace_np(V(a), {1}, {-1e-200,1e-200,-1e-200,-1e-200})",
            "unrepresentable",
            "{-1e-200,1e-200,-1e-200,-1e-200}",
        ),
        (
            "laplace_nd(V(a), {V(a)}, {1})",
            "finite Laplace constant",
            "V",
        ),
        (
            "laplace_nd(V(a), {1}, {1/0})",
            "finite Laplace constant",
            "/",
        ),
        (
            "laplace_nd(V(a), {1 ? 2 : V(b)}, {1})",
            "finite Laplace constant",
            "V",
        ),
        ("laplace_nd(V(a), {1}, {1}, 0)", "positive", "0"),
        (
            "laplace_nd(V(a), {1}, {1}, V(b))",
            "finite Laplace constant",
            "V",
        ),
        (
            "V(b) ? laplace_zd(V(a), {}, {1}) : 0",
            "conditional",
            "laplace_zd",
        ),
        ("0 && laplace_zp(V(a), {}, {})", "conditional", "laplace_zp"),
        ("ddx(laplace_np(V(a), {1}, {}), V(a))", "ddx", "laplace_np"),
        (
            "white_noise(laplace_nd(V(a), {1}, {1}))",
            "noise power",
            "laplace_nd",
        ),
        ("laplace_nd(ddt(V(b)), {1}, {1})", "ddt", "ddt"),
        (
            "laplace_nd(V(a), {1}, {1,1,1,1,1,1,1,1,1,1})",
            "degree is 8",
            "{1,1,1,1,1,1,1,1,1,1}",
        ),
    ] {
        let src = format!("module m(inout electrical a,b); analog I(a) <+ {rhs}; endmodule");
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert!(err.message.contains(diagnostic), "{rhs}: {err}");
        assert_eq!(&src[err.span.start..err.span.end], token, "{rhs}");
    }
}

#[test]
fn laplace_conjugate_tolerance_is_relative_to_root_magnitude() {
    for scale in [1e-60, 1., 1e60] {
        for (ulps, valid) in [(90., true), (91., false)] {
            // |r| = sqrt(2)*scale, so the cutoff on this axis is ~90.51 eps.
            let partner = scale * (1. + ulps * f64::EPSILON);
            let src = format!(
                "module m(inout electrical a); analog I(a) <+
                laplace_zp(V(a), {{}}, {{-{scale:e},{scale:e},-{scale:e},-{partner:e}}}); endmodule"
            );
            assert_eq!(
                compile_typed_vams(&src, &Default::default()).is_ok(),
                valid,
                "{src}"
            );
        }
    }
}

#[test]
fn laplace_origin_pole_requires_dc_feedback_without_allocating_an_idt_state() {
    let ir = compile("I(a) <+ laplace_np(V(a), {2}, {0,0,-2,0});");
    assert_eq!(ir.laplace_sites()[0].denominator, [0., 1., 0.5]);
    assert_eq!(ir.integrator_sites().len(), 0);
    let src =
        "module m(inout electrical a,b); analog I(a) <+ laplace_nd(V(b), {2}, {0,1}); endmodule";
    let err = &compile_typed_vams(src, &Default::default()).unwrap_err()[0];
    assert!(err.message.contains("DC-singular Laplace"));
    let external = compile_typed_vams_for_circuit(src, &Default::default()).unwrap();
    assert!(external.validate_current_law().is_err());
    bind(external).validate_current_law().unwrap();
}

fn bind(ir: TypedAnalogIr) -> TypedAnalogIr {
    let nodes = vec![(); ir.nodes().len()];
    ir.bind_laplace_sites(nodes, |_| Ok(())).unwrap().0
}

#[test]
fn bound_nested_current_reads_outputs_and_stamps_negative_inputs() {
    let ir = compile("I(b,a) <+ 3*laplace_nd(laplace_nd(V(a,b), {1}, {1,1}), {2}, {1,2});");
    let spans: Vec<_> = ir.laplace_sites().iter().map(|s| s.span).collect();
    let mut calls = Vec::new();
    let (bound, nodes) = ir
        .bind_laplace_sites(vec![51, 37], |span| {
            calls.push(span);
            Ok(100 + calls.len())
        })
        .unwrap();
    assert_eq!(calls, [spans[0], spans[0], spans[1], spans[1]]);
    assert_eq!(nodes, [51, 37, 101, 102, 103, 104]);
    assert_eq!(
        bound.capabilities().bits(),
        Capabilities::LAPLACE | Capabilities::CHECKPOINT
    );
    bound.validate_current_law().unwrap();
    let (bound, again) = bound
        .bind_laplace_sites(nodes.clone(), |_| panic!("reallocated"))
        .unwrap();
    assert_eq!(again, nodes);
    let rows = bound.contributions();
    assert_eq!(
        rows.iter()
            .map(|r| (r.positive, r.negative))
            .collect::<Vec<_>>(),
        [(Some(0), Some(1)), (Some(2), None), (Some(4), None)]
    );
    let values = bound.evaluate(&[7., 11., 20., 5., 30., 13.]).unwrap();
    let [output, inner, outer] = values.branches.as_slice() else {
        panic!("expected three rows")
    };
    assert_eq!((output.f, inner.f, outer.f), (39., -4., -5.));
    assert_eq!(output.df_dv, [0., 0., 0., 0., 0., 3.]);
    assert_eq!(inner.df_dv, [1., -1., 0., 0., 0., 0.]);
    assert_eq!(outer.df_dv, [0., 0., 0., -1., 0., 0.]);
}

#[test]
fn kind_changes_reset_only_the_affected_instance_and_named_branch() {
    let src = "module leaf(inout electrical p,n);
        branch (p,n) drive, load;
        analog begin
            I(drive) <+ white_noise(1) + ddt(V(p,n));
            I(load) <+ 2;
            V(drive) <+ 3;
            I(p,n) <+ 4;
            V(n,p) <+ 5;
        end
        analog begin
            I(drive) <+ 6;
            I(n,p) <+ 7;
            I(p,n) <+ 8;
        end
        endmodule
        module top(inout electrical a,b);
            leaf x(a,b);
            leaf y(b,a);
            analog V(a,b) <+ 9;
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    assert!(ir.noise_rows().is_empty());
    assert!(!ir.capabilities().contains(Capabilities::DDT));
    let values = ir.evaluate(&[1., 2.]).unwrap();
    let rows: Vec<_> = ir
        .contributions()
        .iter()
        .zip(values.branches)
        .map(|(r, v)| (r.kind, r.positive, v.f))
        .collect();
    use AccessKind::{Current, Voltage};
    assert_eq!(
        rows,
        [
            (Voltage, Some(0), 9.),
            (Current, Some(0), 2.),
            (Current, Some(0), 6.),
            (Current, Some(1), 7.),
            (Current, Some(0), 8.),
            (Current, Some(1), 2.),
            (Current, Some(1), 6.),
            (Current, Some(0), 7.),
            (Current, Some(1), 8.),
        ]
    );
}

#[test]
fn source_kind_is_resolved_before_voltage_and_origin_pole_checks() {
    let ir = bind(compile(
        "if (V(b)) V(a) <+ 1;
         I(a) <+ laplace_nd(V(a), {1}, {0,1});",
    ));
    ir.validate_current_law().unwrap();
    assert_eq!(ir.nodes().len(), 4);
    assert_eq!(ir.contributions().len(), 2);
    let ir = bind(compile(
        "V(a) <+ 1; I(a) <+ 2; V(a) <+ 3; V(a) <+ 4;
         I(b) <+ laplace_nd(V(a), {1}, {1});",
    ));
    let values = ir.evaluate(&[7., 0., 0., 0., 1.]).unwrap();
    let mut kvl = 0.;
    for (row, value) in ir.contributions().iter().zip(values.branches) {
        if row.positive == Some(4) {
            kvl += value.f;
        }
        if row.negative == Some(4) {
            kvl -= value.f;
        }
    }
    assert_eq!(kvl, 0.);
}

#[test]
fn parallel_named_branches_keep_independent_voltage_constraints() {
    let circuit = |laws: &str| {
        let src = format!(
            "module m(inout electrical p);
            branch (p) a;
            branch (p) b;
            analog begin
                {laws}
                I(p) <+ laplace_nd(V(p), {{1}}, {{1,1}});
            end endmodule"
        );
        bind(compile_typed_vams_for_circuit(&src, &Default::default()).unwrap())
    };
    let residual = |ir: TypedAnalogIr, x: &[f64]| {
        ir.validate_current_law().unwrap();
        assert_eq!(ir.nodes().len(), x.len());
        let mut f = vec![0.; x.len()];
        for (row, value) in ir
            .contributions()
            .iter()
            .zip(ir.evaluate(x).unwrap().branches)
        {
            if let Some(p) = row.positive {
                f[p] += value.f;
            }
            if let Some(n) = row.negative {
                f[n] -= value.f;
            }
        }
        f
    };
    // At 3 V neither constraint is satisfied. Both branch currents enter KCL.
    let ir = circuit("V(a) <+ 1; V(b) <+ 2;");
    assert_eq!(residual(ir, &[3., 0., 0., 4., 5.]), [9., -3., 0., 2., 1.]);
    let ir = circuit(
        "if (V(p) > 0) begin V(a) <+ 1; V(b) <+ 2; end
         else begin V(b) <+ 2; V(a) <+ 1; end",
    );
    assert_eq!(residual(ir, &[-1., 0., 0., 4., 5.]), [9., 1., 0., -2., -3.]);
    let ir = circuit("V(a) <+ 1; V(a) <+ 2;");
    assert_eq!(residual(ir, &[3., 0., 0., 4.]), [4., -3., 0., 0.]);
    let ir = circuit("I(a) <+ 1; I(b) <+ 2;");
    assert_eq!(residual(ir, &[3., 0., 0.]), [3., -3., 0.]);
}

#[test]
fn voltage_branches_are_local_to_each_filter_instance() {
    let src = "module filter(inout electrical out, a);
        analog V(out) <+ laplace_nd(V(a), {1}, {1,1});
        analog V(out) <+ 1;
        endmodule
        module top(inout electrical out, a, b);
        filter first(out, a);
        filter second(out, b);
        endmodule";
    let ir = bind(compile_typed_vams_for_circuit(src, &Default::default()).unwrap());
    // Three terminals, two launch/output pairs and two independent KVL rows.
    assert_eq!(ir.nodes().len(), 9);
    let values = ir.evaluate(&[10., 1., 2., 0., 3., 0., 4., 5., 6.]).unwrap();
    let mut residual = [0.; 9];
    for (row, value) in ir.contributions().iter().zip(values.branches) {
        if let Some(p) = row.positive {
            residual[p] += value.f;
        }
        if let Some(n) = row.negative {
            residual[n] -= value.f;
        }
    }
    assert_eq!(residual[0], 11.);
    // Each instance adds its own offset to its own filter output.
    assert_eq!(&residual[7..], &[6., 5.]);
}

#[test]
fn voltage_contributions_share_one_oriented_kvl_equation() {
    let ir = bind(compile(
        "V(a,b) <+ laplace_nd(V(c), {1}, {1,1});
        V(b,a) <+ 2*V(c) + ddt(V(b,a));",
    ));
    ir.validate_current_law().unwrap();
    assert_eq!(
        ir.capabilities().bits(),
        Capabilities::LAPLACE | Capabilities::CHECKPOINT | Capabilities::DDT
    );
    // Voltages a, b, c, launch, output and branch current (b -> a).
    let x = [11., 7., 2., 19., 5., 3.];
    let value = ir.evaluate(&x).unwrap();
    let mut f = [0.; 6];
    let mut q = [0.; 6];
    let mut df = [[0.; 6]; 6];
    let mut dq = [[0.; 6]; 6];
    for (r, v) in ir.contributions().iter().zip(value.branches) {
        assert_eq!(r.kind, AccessKind::Current);
        for (node, sign) in [(r.positive, 1.), (r.negative, -1.)] {
            if let Some(i) = node {
                f[i] += sign * v.f;
                q[i] += sign * v.q;
                for j in 0..x.len() {
                    df[i][j] += sign * v.df_dv[j];
                    dq[i][j] += sign * v.dq_dv[j];
                }
            }
        }
    }
    // KVL: (b-a) + output - 2*c - ddt(b-a).
    assert_eq!(f, [-3., 3., 0., -2., 0., -3.]);
    assert_eq!(q, [0., 0., 0., 0., 0., 4.]);
    assert_eq!(df[0][5], -1.);
    assert_eq!(df[1][5], 1.);
    assert_eq!(df[5], [-1., 1., -2., 0., 1., 0.]);
    assert_eq!(dq[5], [1., -1., 0., 0., 0., 0.]);
}

#[test]
fn laplace_fingerprints_bind_coefficients_and_preserve_both_existing_formats() {
    // Captured on the parent revision using the same device module.
    for (expr, current, legacy) in [
        ("V(a)", 0x3cfff675c4ec4d8c, 0x58676391c60eef36),
        (
            "ddt(V(a)) + absdelay(V(a), 1)",
            0xd9d57633d58f93e4,
            0x3906d5f5cee4ae82,
        ),
        ("idt(V(a))", 0x3136beeed611b189, 0xffb92d689d0e5a99),
        (
            "white_noise(1) + limexp(V(a))",
            0xdf0d3120cd89ddc1,
            0x622688287d5a5bbb,
        ),
    ] {
        let ir = compile(&format!("I(a) <+ {expr};"));
        let debug = format!("{ir:?}");
        let pretty = format!("{ir:#?}");
        let caps = ir.capabilities();
        let nodes = ir.nodes().to_vec();
        let (ir, mapped) = ir
            .bind_laplace_sites(nodes.clone(), |_| panic!("unexpected allocation"))
            .unwrap();
        assert_eq!(mapped, nodes);
        assert_eq!(ir.capabilities(), caps);
        assert_eq!(format!("{ir:?}"), debug);
        assert_eq!(format!("{ir:#?}"), pretty);
        assert_eq!(
            (ir.fingerprint(), ir.legacy_fingerprint()),
            (current, legacy)
        );
    }
    let hash = |s| {
        let ir = compile(s);
        let unbound = (ir.fingerprint(), ir.legacy_fingerprint());
        let bound = bind(ir);
        let hashes = (bound.fingerprint(), bound.legacy_fingerprint());
        assert_ne!(unbound.0, hashes.0);
        assert_ne!(unbound.1, hashes.1);
        assert_eq!(bound.laplace_sites().len(), 1);
        [unbound.0, unbound.1, hashes.0, hashes.1]
    };
    let base = hash("I(a) <+ laplace_zp(V(a),{}, {-2,0,-4,0});");
    assert_eq!(
        base,
        hash("I(a) <+  laplace_nd(V(a), '{1}, '{1,0.75,0.125});")
    );
    assert_eq!(base, hash("I(a) <+ laplace_zp(V(a),, {-4,0,-2,0});"));
    for changed in [
        "I(a) <+ laplace_nd(V(a), {1}, {1,0.75,0.12500000000000003});",
        "I(a) <+ laplace_nd(V(a), {2}, {1,0.75,0.125});",
        "I(a) <+ laplace_nd(V(b), {1}, {1,0.75,0.125});",
        "I(a) <+ laplace_nd(V(a), {1}, {1,0.75,0.125}, 1n);",
    ] {
        for (original, changed) in base.into_iter().zip(hash(changed)) {
            assert_ne!(original, changed);
        }
    }
}

#[test]
fn laplace_order_eight_and_nature_tolerances() {
    let src = "nature Sense; abstol=12p; endnature
      module m(inout electrical a); analog begin
        I(a) <+ laplace_np(V(a), {1 ? sqrt(4) : 1/0,0,0}, {-1,0,-1,0,-1,0,-1,0,-1,0,-1,0,-1,0,-1,0}, Sense);
        I(a) <+ laplace_nd(V(a), {1}, {1}, Current);
      end endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    let sites = ir.laplace_sites();
    assert_eq!(sites[0].numerator, [2.]);
    assert_eq!(
        sites[0].denominator,
        [1., 8., 28., 56., 70., 56., 28., 8., 1.]
    );
    assert_eq!(sites[0].tolerance, Some(LaplaceTolerance::Absolute(12e-12)));
    assert_eq!(
        sites[1].tolerance,
        Some(LaplaceTolerance::Nature("Current".into()))
    );
}

#[test]
fn singular_second_origin_pole_reports_its_own_span() {
    let src = "module m(inout electrical a,b); analog begin
        I(a) <+ laplace_nd(V(a), {1}, {0,1});
        I(b) <+ laplace_nd(0, {2}, {0,1});
    end endmodule";
    let err = &compile_typed_vams(src, &Default::default()).unwrap_err()[0];
    assert!(err.message.contains("origin pole"), "{err}");
    assert_eq!(err.span.start, src.rfind("laplace_nd").unwrap());
}

#[test]
fn singular_idt_with_closed_origin_pole_reports_idt_span() {
    let src = "module m(inout electrical a,b); analog begin
        I(a) <+ laplace_nd(V(a), {1}, {0,1});
        I(b) <+ idt(0);
    end endmodule";
    let err = &compile_typed_vams(src, &Default::default()).unwrap_err()[0];
    assert!(err.message.contains("DC-singular idt"), "{err}");
    assert_eq!(err.span.start, src.find("idt").unwrap());
}

#[test]
fn constant_guards_allocate_only_selected_voltage_branches() {
    for (en, statement, enabled) in [
        (0, "if (en) V(out) <+ 1; else I(out) <+ 0;", false),
        (1, "if (en) V(out) <+ 1; else I(out) <+ 0;", true),
        (0, "if (en) V(out) <+ 1;", false),
        (1, "if (en) V(out) <+ 1;", true),
        (1, "if (en) begin if (en/2) V(out) <+ 1; end", false),
        (1, "if (en/2.0) V(out) <+ 1;", true),
        (0, "if (en && 1/0) V(out) <+ 1;", false),
        (0, "if (en) begin if (V(inp)) V(out) <+ 1; end", false),
        (0, "if (!en && sqrt(4)==2) V(out) <+ 1;", true),
        (0, "if (en) V(unused) <+ limexp(V(unused));", false),
    ] {
        for filter in ["out", "sink"] {
            let src = format!(
                "module m(inout electrical out,inp,unused);
            parameter integer en={en};
            branch (out) sink;
            analog begin
                I({filter}) <+ laplace_nd(V(inp), {{500u}}, {{1,1}});
                {statement}
            end endmodule"
            );
            let ir = compile_typed_vams(&src, &Default::default()).unwrap();
            assert_eq!(ir.nodes(), ["out", "inp"]);
            assert_eq!(
                ir.capabilities().bits(),
                Capabilities::LAPLACE | Capabilities::CHECKPOINT
            );
            let (ir, nodes) = ir.bind_laplace_sites(vec![(); 2], |_| Ok(())).unwrap();
            ir.validate_current_law().unwrap();
            assert_eq!(nodes.len(), 4 + usize::from(enabled), "{statement}");
            // At DC, 1 V in gives a 500 uA sink. The 1 kOhm pull-up
            // balances that current at 0.5 V unless the buffer drives 1 V.
            let x = [0.5, 1., 1., 500e-6, 0.25];
            let values = ir.evaluate(&x[..nodes.len()]).unwrap();
            let mut residual = vec![0.; nodes.len()];
            for (row, value) in ir.contributions().iter().zip(values.branches) {
                if let Some(i) = row.positive {
                    residual[i] += value.f;
                }
                if let Some(i) = row.negative {
                    residual[i] -= value.f;
                }
            }
            residual[0] += (x[0] - x[1]) / 1000.;
            residual[2] += x[2]; // Solver's launch diagonal.
            if enabled && filter == "out" {
                // The voltage drive supersedes the implicit current sink. Only
                // the branch current and external pull-up remain in output KCL.
                assert_eq!(residual, [0.2495, 0., 0., 0., -0.5]);
            } else if enabled {
                assert_eq!(residual, [0.25, 0., 0., 0., -0.5]);
            } else {
                assert_eq!(residual, [0.; 4]);
            }
        }
    }
}

#[test]
fn runtime_voltage_joins_preserve_orientation_sums_and_kvl_jacobians() {
    let ir = bind(compile(
        "I(a,b) <+ laplace_nd(V(c), {1}, {1});
        if (V(c)>0) begin
            V(a,b) <+ 1 + V(c);
            V(b,a) <+ -V(c);
        end else V(b,a) <+ -1 + 3*V(c);",
    ));
    ir.validate_current_law().unwrap();
    assert_eq!(ir.nodes().len(), 6);
    // Canonical KVL is b-a + (1+2*c) for c>0 and b-a + (1-3*c) otherwise.
    for (c, expected, slope) in [(2., 1., 2.), (-2., 3., -3.)] {
        let values = ir.evaluate(&[11., 7., c, 0., 0., 3.]).unwrap();
        let mut kvl = 0.;
        let mut jac = [0.; 6];
        for (row, value) in ir.contributions().iter().zip(values.branches) {
            let sign = f64::from(row.positive == Some(5)) - f64::from(row.negative == Some(5));
            kvl += sign * value.f;
            for (slope, d) in jac.iter_mut().zip(value.df_dv) {
                *slope += sign * d;
            }
        }
        assert_eq!(kvl, expected);
        assert_eq!(jac, [-1., 1., slope, 0., 0., 0.]);
    }

    // A separate unconditional term keeps this branch present even with no else.
    let ir = bind(compile(
        "I(a) <+ laplace_nd(V(c), {1}, {1});
        if (V(c)>0) V(a,b) <+ V(c);
        V(b,a) <+ 0;",
    ));
    ir.validate_current_law().unwrap();
    assert_eq!(ir.nodes().len(), 6);
}

#[test]
fn path_dependent_voltage_activation_is_rejected_before_binding() {
    for stmt in [
        "if (V(a)) V(b) <+ 0;",
        "if (V(a)) I(b) <+ 0; else V(b) <+ 1;",
        "if (V(a)) V(b) <+ 1; else V(b,c) <+ 1;",
        "if (V(a)) begin if (V(c)) V(b) <+ 1; end else V(b) <+ 2;",
        "if ($temperature>310) V(b) <+ 1;",
    ] {
        let src = format!(
            "module m(inout electrical a,b,c); analog begin
            I(b) <+ laplace_nd(V(a), {{1}}, {{1,1}});
            {stmt}
            end endmodule"
        );
        let err = &compile_typed_vams_for_circuit(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(err.code, "VAMS-TYPE001");
        assert!(err.message.contains("voltage source"), "{err}");
        assert_eq!(err.span.start, src.find("V(b").unwrap());
    }
}

#[test]
fn laplace_coefficients_and_tolerance_use_parameter_kinds() {
    let src = "module m(inout electrical p);
        parameter integer count=5;
        localparam k=count/2;
        parameter real gain=count;
        analog I(p) <+ laplace_nd(V(p), {k, -count/2, (count+2)/2},
            {gain/2, count/2e0, 0 ? 1/0 : count/2000m}, (count/2)*1n);
        endmodule";
    let ir = compile_typed_vams(src, &Default::default()).unwrap();
    let site = &ir.laplace_sites()[0];
    assert_eq!(site.numerator, [2., -2., 3.]);
    assert_eq!(site.denominator, [2.5; 3]);
    assert_eq!(site.tolerance, Some(LaplaceTolerance::Absolute(2e-9)));
}

#[test]
fn inactive_constant_arms_still_check_names_and_stateful_operators() {
    for (expr, expected) in [
        ("V(unknown)", "undeclared"),
        ("missing", "unresolved parameter"),
        ("laplace_nd(V(a), {1}, {1})", "conditional"),
        ("ddt(V(a))", "conditional"),
    ] {
        let src = format!(
            "module m(inout electrical a);
            analog if (1) I(a) <+ 1; else V(a) <+ {expr};
            endmodule"
        );
        let err = &compile_typed_vams(&src, &Default::default()).unwrap_err()[0];
        assert_eq!(err.code, "VAMS-TYPE001");
        assert!(err.message.contains(expected), "{err}");
        assert_eq!(err.span.start, src.find(expr).unwrap());
    }
}

#[test]
fn gain_folding_preserves_shared_filter_outputs_and_their_jacobians() {
    for filter in ["laplace_nd(V(a), {1}, {1,1})", "laplace_zp(V(a), , {-1,0})"] {
        let src = format!(
            "module m(inout electrical a,b); real x;
            analog begin
                x = {filter};
                I(a) <+ 2*x;
                I(b) <+ x + ddt(x);
            end endmodule"
        );
        let mut ir = compile_typed_vams(&src, &Default::default()).unwrap();
        ir.fold_laplace_gains();
        assert_eq!(ir.laplace_sites()[0].numerator, [1.]);
        let rows = bind(ir).evaluate(&[1., 0., 0., 3.]).unwrap().branches;
        assert_eq!((rows[0].f, rows[1].f, rows[1].q), (6., 3., 3.));
        assert_eq!(
            (rows[0].df_dv[3], rows[1].df_dv[3], rows[1].dq_dv[3]),
            (2., 1., 1.)
        );
    }
}
