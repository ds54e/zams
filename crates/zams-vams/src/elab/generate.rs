//! Bounded expansion of named generate-for blocks in a resolved module instance.

use super::*;

// Bound the total work across the hierarchy, including loops inside generated
// children. Count empty bodies too, so a huge empty loop never needs walking.
pub(crate) const MAX_GENERATED_ITEMS: i64 = 65_536;

// Repeated instantiation multiplies at every level, so a short acyclic source
// can describe billions of instances without any generate loop.
pub(super) const MAX_INSTANCES: usize = 1 << 20;

#[derive(Clone, Copy)]
pub(super) struct Iteration<'a> {
    block: &'a GenerateFor,
    index: i64,
}

impl Iteration<'_> {
    pub(super) fn hier(self, prefix: &str) -> String {
        format!("{prefix}.{}[{}]", self.block.label, self.index)
    }

    pub(super) fn flat(self, prefix: &str) -> String {
        // '$g' cannot occur inside an escaped path component.
        let label = qualified(prefix, &self.block.label);
        let index = self.index.to_string().replace('-', "n");
        format!("{label}$g{index}")
    }

    fn bind(self, params: &mut Parameters) {
        params.insert(
            self.block.genvar.clone(),
            Number::new(self.index as f64, NumericKind::Integer),
        );
    }
}

// Each flattened declaration gets an index in elaboration order. Edges point
// backwards, to earlier defaults in this instance or actuals in its caller.
#[derive(Default)]
pub(super) struct Structure {
    declarations: Vec<Declaration>,
}

struct Declaration {
    text: String,
    dependencies: Vec<usize>,
    public: bool,
    structural: bool,
}

impl Structure {
    pub(super) fn declare(
        &mut self,
        text: String,
        dependencies: Vec<usize>,
        public: bool,
    ) -> usize {
        let index = self.declarations.len();
        self.declarations.push(Declaration {
            text,
            dependencies,
            public,
            structural: false,
        });
        index
    }

    pub(super) fn mark_bounds(&mut self, module: &ModuleDecl, bindings: &Bindings<'_>) {
        for block in &module.analog_blocks {
            self.mark_analog_bounds(&block.body, bindings, None);
        }
        // Include zero-trip loops. A changed bound could make them nonempty.
        for block in &module.generate_loops {
            for expr in [&block.start, &block.limit, &block.step] {
                for index in dependencies(expr, bindings, &[]) {
                    self.declarations[index].structural = true;
                }
            }
            for analog in &block.analog_blocks {
                self.mark_analog_bounds(&analog.body, bindings, Some(&block.genvar));
            }
        }
    }

    fn mark_analog_bounds<'a>(
        &mut self,
        body: &'a AnalogStmt,
        bindings: &Bindings<'_>,
        genvar: Option<&'a str>,
    ) {
        // Bounds see the enclosing indices. The new index is in scope only
        // inside its body, so restore the enclosing depth at each sibling.
        let mut indices: Vec<_> = genvar.into_iter().collect();
        let mut pending = vec![(body, indices.len())];
        while let Some((stmt, depth)) = pending.pop() {
            indices.truncate(depth);
            match stmt {
                AnalogStmt::For(header) => {
                    for expr in [&header.start, &header.limit, &header.step] {
                        for index in dependencies(expr, bindings, &indices) {
                            self.declarations[index].structural = true;
                        }
                    }
                    indices.push(&header.index);
                    pending.push((&header.body, indices.len()));
                }
                AnalogStmt::Block { stmts, .. } => pending.extend(stmts.iter().map(|s| (s, depth))),
                AnalogStmt::If {
                    then_branch,
                    else_branch,
                    ..
                } => {
                    pending.push((then_branch, depth));
                    if let Some(otherwise) = else_branch {
                        pending.push((otherwise, depth));
                    }
                }
                AnalogStmt::Event { body, .. } => pending.push((body, depth)),
                _ => {}
            }
        }
    }

    pub(super) fn finish(mut self, osdi: bool) -> Vec<String> {
        for index in (0..self.declarations.len()).rev() {
            let (earlier, rest) = self.declarations.split_at_mut(index);
            let decl = &rest[0];
            if decl.structural {
                for &dependency in &decl.dependencies {
                    earlier[dependency].structural = true;
                }
            }
        }
        self.declarations
            .into_iter()
            .map(|decl| {
                // OpenVAF exposes even localparams as writable model inputs.
                // Keep the reason for freezing public inputs in the DSO itself.
                let keyword = if osdi && decl.public && decl.structural {
                    r#"(* desc="zams:structural-loop-bound" *) localparam"#
                } else if decl.public && !decl.structural {
                    "parameter"
                } else {
                    "localparam"
                };
                format!("{keyword} {}", decl.text)
            })
            .collect()
    }
}

pub(super) type Bindings<'a> = BTreeMap<&'a str, usize>;

pub(super) fn dependencies(expr: &Expr, bindings: &Bindings<'_>, indices: &[&str]) -> Vec<usize> {
    let mut result = Vec::new();
    if bindings.is_empty() {
        return result;
    }
    let mut pending = vec![expr];
    while let Some(expr) = pending.pop() {
        match expr {
            Expr::Ident(id, _) if !indices.contains(&id.as_str()) => {
                if let Some(&index) = bindings.get(id.as_str()) {
                    result.push(index);
                }
            }
            Expr::Unary { expr, .. } => pending.push(expr),
            Expr::Binary { lhs, rhs, .. } => pending.extend([lhs.as_ref(), rhs.as_ref()]),
            Expr::Ternary {
                cond,
                then_expr,
                else_expr,
                ..
            } => {
                pending.extend([cond.as_ref(), then_expr.as_ref(), else_expr.as_ref()]);
            }
            // An instance's override status is independent of its value.
            Expr::Call { name, args, .. } if name != "$param_given" => pending.extend(args),
            _ => {}
        }
    }
    result
}

fn integer(expr: &Expr, params: &Parameters, part: &str) -> Result<i64, Diagnostic> {
    let requirement = format!("generate-for {part} must be a constant 32-bit integer");
    let value = fold_constant(expr, params)
        .map_err(|err| err.diagnostic("VAMS-ELAB014", &requirement))?
        .value;
    if value.fract() != 0. || !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&value) {
        return Err(Diagnostic::error(
            "VAMS-ELAB014",
            expr.span(),
            format!("{requirement}, got {value}"),
        ));
    }
    Ok(value as i64)
}

pub(super) fn expand<'a>(
    module: &'a ModuleDecl,
    params: &Parameters,
    remaining: &mut i64,
) -> Result<Vec<Iteration<'a>>, Diagnostic> {
    let mut iterations = Vec::new();
    for block in &module.generate_loops {
        let start = integer(&block.start, params, "lower bound")?;
        let limit = integer(&block.limit, params, "upper bound")?;
        let step = integer(&block.step, params, "step")?;
        if step <= 0 {
            return Err(Diagnostic::error(
                "VAMS-ELAB015",
                block.step.span(),
                format!("generate-for step must be positive, got {step}"),
            ));
        }
        // Widen before subtraction and inclusive-end adjustment. Every emitted
        // index lies inside the original i32 range, even at i32::MAX.
        let width = (limit - start + i64::from(block.inclusive)).max(0);
        let count = (width + step - 1) / step;
        let items = (block.instances.len() + block.analog_blocks.len()).max(1) as i64;
        if count > *remaining / items {
            return Err(Diagnostic::error(
                "VAMS-ELAB018",
                block.limit.span(),
                format!(
                    "generate-for block '{}' exceeds the expansion limit of {MAX_GENERATED_ITEMS} generated items",
                    block.label
                ),
            ));
        }
        *remaining -= count * items;
        iterations.extend((0..count).map(|n| Iteration {
            block,
            index: start + n * step,
        }));
    }
    Ok(iterations)
}

// Merge ordinary declarations with the expanded bodies in source order.
// Compare against the loop's position so its iterations stay contiguous.
pub(super) fn items<'a: 'b, 'b, T>(
    ordinary: &'a [T],
    iterations: &'b [Iteration<'a>],
    body: impl Fn(&'a GenerateFor) -> &'a [T] + 'b,
    span: impl Fn(&T) -> Span + 'b,
) -> impl Iterator<Item = (&'a T, Option<Iteration<'a>>)> + 'b {
    let mut ordinary = ordinary.iter().peekable();
    let mut generated = iterations
        .iter()
        .flat_map(move |&it| body(it.block).iter().map(move |item| (item, it)))
        .peekable();
    std::iter::from_fn(move || {
        if let Some((_, it)) = generated.peek() {
            if ordinary
                .peek()
                .is_none_or(|item| span(item).start > it.block.span.start)
            {
                return generated.next().map(|(item, it)| (item, Some(it)));
            }
        }
        ordinary.next().map(|item| (item, None))
    })
}

impl<'a> EmitScope<'a> {
    pub(super) fn for_iteration(
        self,
        iteration: Option<Iteration<'a>>,
        params: &'a mut Parameters,
    ) -> Self {
        let Some(it) = iteration else { return self };
        params.clone_from(self.params);
        it.bind(params);
        Self {
            genvar: Some(&it.block.genvar),
            params,
            ..self
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{compile_typed_vams, compile_vams, AnalogElement, Severity, Span};

    fn check_currents(src: &str, expected: &[f64]) -> crate::AnalogIr {
        let opts = Default::default();
        let ir = compile_vams(src, &opts).unwrap().analog_ir;
        let currents: Vec<_> = ir
            .elements
            .iter()
            .map(|e| match e {
                AnalogElement::CurrentSource { current, .. } => *current,
                other => panic!("unexpected element {other:?}"),
            })
            .collect();
        assert_eq!(currents, expected);
        let typed = compile_typed_vams(src, &opts).unwrap();
        let point = typed.evaluate(&[0.]).unwrap();
        assert_eq!(
            point.branches.iter().map(|b| b.f).collect::<Vec<_>>(),
            expected
        );
        ir
    }

    #[test]
    fn osdi_marks_public_loop_dependencies_only() {
        let src = "module top(inout electrical p);
            parameter integer M=1, N=2*M;
            parameter real gu=1m;
            integer i;
            analog for(i=0; i<N; i=i+1) I(p) <+ gu*V(p);
        endmodule";
        let ir = crate::compile_vams_for_osdi(src, &Default::default())
            .unwrap()
            .analog_ir;
        let va = ir.emit_openvaf_va();
        let marker = r#"(* desc="zams:structural-loop-bound" *) localparam integer"#;
        assert_eq!(va.matches(marker).count(), 2, "{va}");
        for name in ["M", "N"] {
            assert!(va.contains(&format!("{marker} {name} = ")), "{va}");
        }
        assert!(va.contains("parameter real gu = "), "{va}");
    }

    #[test]
    fn generated_analog_bounds_respect_shadowed_indices() {
        let src = "module top(inout electrical p);
            parameter integer k=10, j=9, base=1, n=base+1, stride=1;
            for (genvar k=1; k<=2; k++) begin : lane
                analog begin
                    for (genvar j=0; j<k; j++)
                        for (genvar i=0; i<j; i++) I(p) <+ 1;
                    for (genvar j=0; j<n; j+=stride) I(p) <+ 2;
                end
            end
        endmodule";
        let va = crate::compile_vams_for_osdi(src, &Default::default())
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(va.contains("parameter integer k = 10;"), "{va}");
        assert!(va.contains("parameter integer j = 9;"), "{va}");
        for name in ["base", "n", "stride"] {
            assert!(
                va.contains(&format!("localparam integer {name} = ")),
                "{va}"
            );
        }
    }

    #[test]
    fn generate_bounds_freeze_only_their_dependencies_even_for_empty_loops() {
        let src = "module top #(parameter integer first=1, N=4, step=2, empty=0, gain=3)
                    (inout electrical p);
                for (genvar i=first; i<N; i+=step) begin : lane
                    analog I(p) <+ gain*i;
                end
                for (genvar j=0; j<empty; j++) begin : disabled
                    analog I(p) <+ 100;
                end
            endmodule";
        let ir = check_currents(src, &[3., 9.]);
        let va = ir.emit_openvaf_va();
        for name in ["first", "N", "step", "empty"] {
            assert!(
                va.contains(&format!("localparam integer {name} = ")),
                "{va}"
            );
        }
        assert!(va.contains("parameter integer gain = 3;"), "{va}");
        let wrapped =
            format!("{va}\nmodule test(inout electrical p); top_analog #(.N(8)) u(p); endmodule");
        let errors = compile_vams(&wrapped, &Default::default()).unwrap_err();
        assert!(
            errors
                .iter()
                .any(|d| d.message.contains("cannot override localparam N")),
            "{errors:?}"
        );
    }

    #[test]
    fn structural_dependencies_follow_overrides_across_instances_and_replace_defaults() {
        let src = "module bank #(parameter integer fallback=1, size=fallback)(inout electrical p);
                localparam integer limit=size+1;
                for (genvar i=1; i<limit; i++) begin : lane
                    analog I(p) <+ i;
                end
            endmodule
            module wrap #(parameter integer width=2, unused=1)(inout electrical p);
                bank #(.fallback(unused), .size(width+1)) b(p);
            endmodule
            module top #(parameter integer base=1, count=base+1, other=1)(inout electrical p);
                wrap #(.width(count), .unused(other)) w(p);
            endmodule";
        let ir = check_currents(src, &[1., 2., 3.]);
        let va = ir.emit_openvaf_va();
        for declaration in [
            "localparam integer base = 1;",
            "localparam integer count = (base + 1);",
            "parameter integer other = 1;",
            "localparam integer top_w_width = count;",
            "localparam integer top_w_b_size = (top_w_width + 1);",
        ] {
            assert!(va.contains(declaration), "{va}");
        }
    }

    #[test]
    fn generated_instances_use_overridden_bounds_and_distinct_indexed_paths() {
        let src = "module bank #(parameter integer size=1)(inout electrical p);
                localparam integer stride=2;
                genvar i;
                generate
                    for (i=1; i<=size; i=i+stride) begin : lane
                        cell #(.value(i+size)) u(p);
                    end
                endgenerate
            endmodule
            module top(inout electrical p);
                bank #(.size(5)) a(p);
                bank b(p);
            endmodule
            module cell #(parameter integer value=0)(inout electrical x);
                analog I(x) <+ value;
            endmodule";
        let ir = check_currents(src, &[6., 8., 10., 2.]);
        assert_eq!(ir.params["top_a_lane$g1_u_value"], 6.);
        assert_eq!(ir.params["top_a_lane$g3_u_value"], 8.);
        assert_eq!(ir.params["top_a_lane$g5_u_value"], 10.);
        assert!(ir
            .emit_openvaf_va()
            .contains("top_b_lane$g1_u_value = (1 + top_b_size)"));
    }

    #[test]
    fn generated_analog_blocks_preserve_order_and_exclusive_end() {
        let src = "module top(inout electrical p);
                analog I(p) <+ 7;
                for (genvar k=-1; k<4; k+=2) begin : odd
                    analog I(p) <+ k;
                end
                for (genvar k=2; k<2; k++) begin : empty
                    analog I(p) <+ 99;
                end
                analog I(p) <+ 8;
            endmodule";
        let ir = check_currents(src, &[7., -1., 1., 3., 8.]);
        assert!(
            matches!(&ir.elements[1], AnalogElement::CurrentSource { instance, rhs, .. }
            if instance == "top_odd$gn1" && rhs == "(-1)")
        );
    }

    #[test]
    fn negative_genvar_is_parenthesized_under_unary_minus() {
        let src = "module top(inout electrical p);
                for (genvar k=-1; k<=0; k++) begin : lane
                    analog I(p) <+ -k;
                end
            endmodule";
        let va = check_currents(src, &[1., 0.]).emit_openvaf_va();
        assert!(va.contains("I(p) <+ (-(-1));"), "{va}");
        assert!(!va.contains("--"), "{va}");
    }

    #[test]
    fn initially_false_loops_skip_instances_and_analog_blocks() {
        let src = "module top #(parameter integer N=1)(inout electrical p);
                genvar i;
                generate
                    for (i=1; i<=N-1; i=i+1) begin : middle
                        cell u(p);
                    end
                    for (i=5; i<2; i++) begin : empty
                        analog I(p) <+ 99;
                    end
                    for (i=1; i<=N; i++) begin : last
                        analog I(p) <+ i;
                    end
                endgenerate
            endmodule
            module cell(inout electrical p);
                analog I(p) <+ 42;
            endmodule";
        check_currents(src, &[1.]);
    }

    fn check_error(src: &str, code: &str, token: &str, reason: &str) {
        let start = src.rfind(token).unwrap();
        let before = &src[..start];
        let line = before.matches('\n').count() + 1;
        let col = before.rsplit('\n').next().unwrap().len() + 1;
        let opts = Default::default();
        for errors in [
            compile_vams(src, &opts).unwrap_err(),
            compile_typed_vams(src, &opts).unwrap_err(),
        ] {
            assert_eq!(errors.len(), 1, "{errors:?}");
            let d = &errors[0];
            assert_eq!((d.severity, d.code), (Severity::Error, code), "{d}");
            assert_eq!(
                d.span,
                Span::new(line, col, start, start + token.len()),
                "{d}"
            );
            assert!(d.message.contains(reason), "{d}");
        }
    }

    fn invalid_loop(header: &str, code: &str, token: &str, reason: &str) {
        let src = format!(
            "module top(input electrical p);
            genvar i;
            generate for ({header}) begin : lane
                analog I(p) <+ i;
            end endgenerate
        endmodule"
        );
        check_error(&src, code, token, reason);
    }

    #[test]
    fn inverted_bounds_identify_the_upper_bound() {
        invalid_loop(
            "i=5; i<2.5; i++",
            "VAMS-ELAB014",
            "2.5",
            "upper bound must be a constant 32-bit integer",
        );
    }

    #[test]
    fn initially_false_loops_still_require_a_positive_step() {
        invalid_loop("i=1; i<=0; i+=0", "VAMS-ELAB015", "0", "positive, got 0");
        invalid_loop("i=5; i<2; i--", "VAMS-ELAB015", "--", "positive, got -1");
    }

    #[test]
    fn empty_loop_does_not_increase_the_expansion_budget() {
        let src = "module top;
            for (genvar i=5; i<2; i++) begin : empty end
            for (genvar j=0; j<65537; j++) begin : oversized end
        endmodule";
        check_error(src, "VAMS-ELAB018", "65537", "expansion limit");
    }

    #[test]
    fn zero_step_is_rejected_even_when_folded() {
        invalid_loop("i=0; i<4; i=i", "VAMS-ELAB015", "i=i", "positive, got 0");
        invalid_loop("i=0; i<4; i=i+0", "VAMS-ELAB015", "0", "positive, got 0");
        invalid_loop("i=0; i<4; i+=(2-2)", "VAMS-ELAB015", "-", "positive, got 0");
    }

    #[test]
    fn step_is_checked_after_instance_overrides() {
        let src = "module top;
            bank #(.stride(0)) bad();
        endmodule
        module bank #(parameter integer stride=1);
            for (genvar i=0; i<4; i=i+stride) begin : lane end
        endmodule";
        check_error(src, "VAMS-ELAB015", "stride", "positive, got 0");
    }

    #[test]
    fn negative_steps_cannot_run_backwards() {
        for (update, token) in [
            ("i=i-1", "-"),
            ("i=i+(-2)", "-"),
            ("i-=3", "-="),
            ("i--", "--"),
        ] {
            let header = format!("i=0; i<4; {update}");
            invalid_loop(&header, "VAMS-ELAB015", token, "positive, got -");
        }
    }

    #[test]
    fn nonconstant_bounds_and_steps_point_at_the_offending_operand() {
        for (header, token, part) in [
            ("i=runtime; i<4; i++", "runtime", "lower bound"),
            ("i=0; i<N+1; i++", "N", "upper bound"),
            ("i=0; i<V(p); i++", "V", "upper bound"),
            ("i=0; i<4; i=i+delta", "delta", "step"),
            ("i=0; i<2.5; i++", "2.5", "upper bound"),
            ("i=0; i<2147483648; i++", "2147483648", "upper bound"),
        ] {
            invalid_loop(
                header,
                "VAMS-ELAB014",
                token,
                &format!("{part} must be a constant 32-bit integer"),
            );
        }
    }

    #[test]
    fn duplicate_labels_point_to_the_second_declaration_across_regions() {
        let src = "module top;
            generate for (genvar i=0; i<1; i++) begin : lane end endgenerate
            generate for (genvar j=0; j<2; j++) begin : lane end endgenerate
        endmodule";
        check_error(
            src,
            "VAMS-ELAB017",
            "lane",
            "duplicate generate block label 'lane'",
        );
    }

    #[test]
    fn extreme_bounds_use_wide_arithmetic_and_bounded_work() {
        invalid_loop(
            "i=-2147483648; i<=2147483647; i++",
            "VAMS-ELAB018",
            "2147483647",
            "expansion limit",
        );
        check_currents(
            "module top(inout electrical p);
            for (genvar i=2147483646; i<=2147483647; i++) begin : high
                analog I(p) <+ i;
            end
        endmodule",
            &[2147483646., 2147483647.],
        );
    }

    #[test]
    fn ordinary_instance_fanout_is_bounded_across_the_hierarchy() {
        // Each level doubles the instance count: 2^22 - 2 below the top.
        let levels = 21;
        let mut src = String::from("module m0; endmodule\n");
        for i in 1..=levels {
            let child = i - 1;
            src += &format!("module m{i}; m{child} a(); m{child} b(); endmodule\n");
        }
        let errors = compile_typed_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1, "{errors:?}");
        let d = &errors[0];
        assert_eq!((d.severity, d.code), (Severity::Error, "VAMS-ELAB018"));
        assert!(d.message.contains("1048576 module instances"), "{d}");
        // A shallower tree of the same shape stays within the budget.
        let opts = crate::ElaborateOptions {
            top_module: Some("m10".into()),
            ..Default::default()
        };
        compile_typed_vams(&src, &opts).unwrap();
    }

    #[test]
    fn generated_instances_participate_in_cycle_detection() {
        let src = "module top;
            for (genvar i=0; i<1; i++) begin : cycle
                top u();
            end
        endmodule";
        check_error(src, "VAMS-ELAB009", "top", "recursive module");
    }
}
