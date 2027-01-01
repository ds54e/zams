//! Per-evaluation scalar state. A read must see a write on every incoming path.
//! Expand counted loops here so the two backends see the same statement order.
use crate::ast::*;
use crate::typed::constant::{fold_constant, Parameters};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) type Variables = BTreeMap<String, NumericKind>;

pub(crate) fn variables(nets: &[NetDecl], ports: &[PortDecl]) -> Variables {
    let mut variables = Variables::new();
    for net in nets {
        let kind = match net.discipline.as_str() {
            "real" => NumericKind::Real,
            "integer" => NumericKind::Integer,
            _ => continue,
        };
        for name in &net.names {
            if !ports.iter().any(|p| p.name == *name) {
                variables.insert(name.clone(), kind);
            }
        }
    }
    variables
}

struct Flow<'a> {
    variables: &'a Variables,
    osdi: Option<&'a mut BTreeMap<&'static str, Span>>,
    assigned: BTreeSet<String>,
    reachable: bool,
    indices: BTreeMap<String, i32>,
    params: Option<&'a Parameters>,
    event_writes: BTreeSet<String>,
    remaining: &'a mut i64,
    first_write: Option<(String, Span)>,
    contributes: bool,
}

/// Only event assignments may supply a live-in value to the typed VM.
pub(crate) fn event_variables<'a>(
    blocks: impl IntoIterator<Item = &'a AnalogBlock>,
) -> BTreeSet<String> {
    let mut names = BTreeSet::new();
    let mut todo: Vec<_> = blocks.into_iter().map(|b| (&b.body, false)).collect();
    while let Some((stmt, event)) = todo.pop() {
        match stmt {
            AnalogStmt::Event { body, .. } => todo.push((body, true)),
            AnalogStmt::Block { stmts, .. } => todo.extend(stmts.iter().map(|s| (s, event))),
            AnalogStmt::If {
                then_branch,
                else_branch,
                ..
            } => {
                todo.push((then_branch, event));
                if let Some(b) = else_branch {
                    todo.push((b, event));
                }
            }
            AnalogStmt::For(header) => {
                // Expansion writes the failed-test value back to a declared
                // index, including when the loop executes zero times.
                if event && !header.local {
                    names.insert(header.index.clone());
                }
                todo.push((&header.body, event));
            }
            AnalogStmt::Assign { lhs, .. } if event => {
                names.insert(lhs.clone());
            }
            _ => {}
        }
    }
    names
}

pub(crate) fn prepare(
    persistent: &BTreeSet<String>,
    body: &mut AnalogStmt,
    variables: &Variables,
    params: Option<&Parameters>,
    remaining: &mut i64,
    osdi: Option<&mut BTreeMap<&'static str, Span>>,
) -> Result<(), Diagnostic> {
    let mut flow = Flow {
        osdi,
        variables,
        params,
        remaining,
        assigned: persistent.clone(),
        reachable: true,
        event_writes: BTreeSet::new(),
        indices: BTreeMap::new(),
        first_write: None,
        contributes: false,
    };
    flow.statement(body)?;
    if !flow.contributes {
        if let Some((name, span)) = flow
            .first_write
            .filter(|(name, _)| !persistent.contains(name))
        {
            return Err(Diagnostic::error(
                "VAMS-ELAB005",
                span,
                format!("assignment to '{name}' in an analog block without a contribution"),
            ));
        }
    }
    Ok(())
}

fn integer(value: i32, span: Span) -> Expr {
    // Keep -i from becoming a decrement token when i is negative.
    let number = |n| {
        Expr::Number(
            n,
            NumberLiteral {
                kind: NumericKind::Integer,
                span,
            },
        )
    };
    if value == i32::MIN {
        Expr::Binary {
            op: BinaryOp::Sub,
            lhs: Box::new(integer(-i32::MAX, span)),
            rhs: Box::new(number(1.)),
            span,
        }
    } else if value < 0 {
        Expr::Unary {
            op: UnaryOp::Neg,
            expr: Box::new(number(-f64::from(value))),
            span,
        }
    } else {
        number(f64::from(value))
    }
}

fn statement_count(stmt: &AnalogStmt) -> i64 {
    match stmt {
        AnalogStmt::Block { stmts, .. } => stmts.iter().map(statement_count).sum::<i64>().max(1),
        AnalogStmt::If {
            then_branch,
            else_branch,
            ..
        } => 1 + statement_count(then_branch) + else_branch.as_deref().map_or(0, statement_count),
        AnalogStmt::Event { body, .. } => 1 + statement_count(body),
        // Inner loops charge their own iterations against the same budget.
        _ => 1,
    }
}

impl Flow<'_> {
    fn read(&mut self, expr: &mut Expr) -> Result<(), Diagnostic> {
        self.operand(expr, self.reachable)
    }

    fn operand(&mut self, expr: &mut Expr, reachable: bool) -> Result<(), Diagnostic> {
        // Record the first reachable use per extension across the elaborated
        // hierarchy, including nested calls and expanded loop bodies.
        if let (true, Some(sites), Expr::Call { name, span, .. }) =
            (reachable, &mut self.osdi, &*expr)
        {
            let feature = match name.as_str() {
                "transition" => Some("transition"),
                "absdelay" => Some("absdelay"),
                "$discontinuity" => Some("discontinuity"),
                _ => None,
            };
            if let Some(feature) = feature {
                sites.entry(feature).or_insert(*span);
            }
        }
        match expr {
            Expr::Ident(name, span) => {
                if let Some(&value) = self.indices.get(name) {
                    *expr = integer(value, *span);
                } else if self.variables.contains_key(name) && !self.assigned.contains(name) {
                    // Preserve validation of dead arms without inventing a
                    // live-in register or an OpenVAF hidden-state read.
                    if !reachable {
                        *expr = Expr::Number(
                            0.,
                            NumberLiteral {
                                kind: self.variables[name],
                                span: *span,
                            },
                        );
                        return Ok(());
                    }
                    // Standalone lint warns about legacy driver live-ins.
                    // Typed event slots are already in the assigned set.
                    let report = if self.params.is_none() && self.event_writes.contains(name) {
                        Diagnostic::warning
                    } else {
                        Diagnostic::error
                    };
                    return Err(report("VAMS-L006", *span, format!(
                        "hidden state: analog variable '{name}' may be uninitialized (read before assignment); assign it on every path before use"
                    )));
                }
            }
            Expr::Call { args, .. } | Expr::Array(args, _) => {
                for arg in args {
                    self.operand(arg, reachable)?;
                }
            }
            Expr::Unary { expr, .. } => self.operand(expr, reachable)?,
            Expr::Binary { lhs, rhs, op, .. } => {
                self.operand(lhs, reachable)?;
                let skip = match op {
                    BinaryOp::And => crate::parser::eval_const_expr(lhs) == Some(0.),
                    BinaryOp::Or => crate::parser::eval_const_expr(lhs).is_some_and(|v| v != 0.),
                    _ => false,
                };
                self.operand(rhs, reachable && !skip)?;
            }
            Expr::Ternary {
                cond,
                then_expr,
                else_expr,
                ..
            } => {
                self.operand(cond, reachable)?;
                let test = crate::parser::eval_const_expr(cond);
                self.operand(then_expr, reachable && test != Some(0.))?;
                self.operand(else_expr, reachable && test.is_none_or(|v| v == 0.))?;
            }
            Expr::Number(..) | Expr::Branch(_) | Expr::StringLit(..) => {}
        }
        Ok(())
    }

    fn statement(&mut self, stmt: &mut AnalogStmt) -> Result<(), Diagnostic> {
        match stmt {
            AnalogStmt::Block { stmts, .. } => {
                for child in stmts {
                    self.statement(child)?;
                }
            }
            AnalogStmt::Assign { lhs, rhs, span } => {
                self.read(rhs)?;
                if !self.variables.contains_key(lhs) || self.indices.contains_key(lhs) {
                    return Err(Diagnostic::error("VAMS-ELAB005", *span,
                        format!("invalid analog assignment to '{lhs}': expected a writable real or integer variable")));
                }
                self.first_write.get_or_insert_with(|| (lhs.clone(), *span));
                self.assigned.insert(lhs.clone());
            }
            AnalogStmt::If {
                cond,
                then_branch,
                else_branch,
                ..
            } => {
                self.read(cond)?;
                let outer = self.reachable;
                let predicate = crate::parser::eval_const_expr(cond);
                let before = self.assigned.clone();
                self.reachable = outer && predicate != Some(0.);
                self.statement(then_branch)?;
                let yes = std::mem::replace(&mut self.assigned, before);
                self.reachable = outer && predicate.is_none_or(|v| v == 0.);
                if let Some(no) = else_branch {
                    self.statement(no)?;
                }
                self.reachable = outer;
                // Public model parameters can change after emission. Only
                // literal tests (including substituted indices) are immutable.
                match predicate {
                    Some(0.) => {}
                    Some(_) => self.assigned = yes,
                    None => self.assigned.retain(|name| yes.contains(name)),
                }
            }
            AnalogStmt::Event { event, body, .. } => {
                match event {
                    AnalogEvent::Cross {
                        expr,
                        dir,
                        time_tol,
                        expr_tol,
                        ..
                    } => {
                        self.read(expr)?;
                        for arg in [dir.as_deref_mut(), time_tol.as_mut(), expr_tol.as_mut()]
                            .into_iter()
                            .flatten()
                        {
                            self.read(arg)?;
                        }
                    }
                    AnalogEvent::Above {
                        expr,
                        time_tol,
                        expr_tol,
                        ..
                    } => {
                        self.read(expr)?;
                        for arg in [time_tol, expr_tol].into_iter().flatten() {
                            self.read(arg)?;
                        }
                    }
                    AnalogEvent::Timer { start, period, .. } => {
                        self.read(start)?;
                        if let Some(period) = period {
                            self.read(period)?;
                        }
                    }
                    AnalogEvent::InitialStep { .. } | AnalogEvent::FinalStep(_) => {}
                }
                if let Some(params) = self.params {
                    event.resolve_arguments(Some(params))?;
                }
                // Event bodies need not execute on the current evaluation.
                let before = self.assigned.clone();
                self.statement(body)?;
                if matches!(event, AnalogEvent::Cross { .. } | AnalogEvent::Above { .. }) {
                    self.event_writes
                        .extend(self.assigned.difference(&before).cloned());
                }
                self.assigned = before;
            }
            AnalogStmt::Contribute { rhs, .. } => {
                self.contributes = true;
                self.read(rhs)?;
            }
            AnalogStmt::SystemTask(call) => self.read(call)?,
            AnalogStmt::For(header) => *stmt = self.expand(header)?,
            AnalogStmt::Empty(_) => {}
        }
        Ok(())
    }

    fn bound(&mut self, expr: &mut Expr, part: &str) -> Result<i32, Diagnostic> {
        self.read(expr)?;
        let requirement = format!("analog for {part} must be a constant 32-bit integer");
        let empty = Parameters::new();
        let value = fold_constant(expr, self.params.unwrap_or(&empty))
            .map_err(|e| e.diagnostic("VAMS-ELAB014", &requirement))?
            .value;
        if value.fract() != 0. || !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&value) {
            return Err(Diagnostic::error("VAMS-ELAB014", expr.span(), requirement));
        }
        Ok(value as i32)
    }

    fn expand(&mut self, header: &mut AnalogFor) -> Result<AnalogStmt, Diagnostic> {
        let index = &header.index;
        let mut value = self.bound(&mut header.start, "initializer")?;
        let limit = self.bound(&mut header.limit, "limit")?;
        let step = self.bound(&mut header.step, "step")?;
        let ascending = match header.comparison {
            BinaryOp::Lt | BinaryOp::Le => true,
            BinaryOp::Gt | BinaryOp::Ge => false,
            _ => {
                return Err(Diagnostic::error(
                    "VAMS-ELAB014",
                    header.span,
                    "invalid analog for comparison",
                ))
            }
        };
        if step == 0 || (step > 0) != ascending {
            return Err(Diagnostic::error(
                "VAMS-ELAB015",
                header.step.span(),
                "analog for step must be nonzero and advance toward the limit",
            ));
        }
        // Widen before computing the signed distance and reject excessive
        // work before cloning any bodies.
        let inclusive = matches!(header.comparison, BinaryOp::Le | BinaryOp::Ge);
        let distance = i64::from(limit) - i64::from(value);
        let width = (if ascending { distance } else { -distance }) + i64::from(inclusive);
        let stride = i64::from(step).abs();
        let count = (width.max(0) + stride - 1) / stride;
        let items = statement_count(&header.body);
        if count > *self.remaining / items {
            return Err(Diagnostic::error(
                "VAMS-ELAB018",
                header.limit.span(),
                format!(
                    "analog for exceeds the expansion limit of {} generated items",
                    crate::elab::MAX_GENERATED_ITEMS
                ),
            ));
        }
        *self.remaining -= count * items;
        let mut stmts = Vec::new();
        for _ in 0..count {
            self.indices.insert(index.clone(), value);
            let mut body = header.body.clone();
            self.statement(&mut body)?;
            stmts.push(body);
            value = value.checked_add(step).ok_or_else(|| {
                Diagnostic::error(
                    "VAMS-ELAB015",
                    header.step.span(),
                    "analog for index overflows a 32-bit integer",
                )
            })?;
        }
        self.indices.remove(index);
        // A declared index retains the failed-test value, even on zero trips.
        if !header.local {
            self.assigned.insert(index.clone());
            stmts.push(AnalogStmt::Assign {
                lhs: index.clone(),
                rhs: integer(value, header.index_span),
                span: header.index_span,
            });
        }
        Ok(AnalogStmt::Block {
            stmts,
            span: header.span,
        })
    }
}

#[cfg(test)]
#[path = "../tests/support/scratch.rs"]
mod scratch;

#[cfg(test)]
mod tests {
    use crate::{
        compile_typed_vams, compile_vams, lint_source, parse_vams, ElaborateOptions, Severity,
    };
    use std::process::Command;

    fn source(body: &str) -> String {
        format!(
            "module model(inout electrical p);
          parameter integer mode=1;
          real x, y;
          integer i;
          analog begin
            {body}
          end
        endmodule"
        )
    }

    #[test]
    fn hidden_state_points_to_the_read_on_the_incomplete_path() {
        for marked in [
            "I(p) <+ |x;",
            "x = |x + V(p); I(p) <+ x;",
            "if (mode) x = 1; I(p) <+ |x;",
            "if (mode) x=1; else y=|x; I(p)<+1;",
            "if (mode) begin if (mode==1) x=1; end else x=0; I(p)<+|x;",
            "case(mode) 0, 1: x=2; endcase I(p)<+|x;",
            "case(mode) 1: ; default: x=2; endcase I(p)<+|x;",
            "for(i=1;i<1;i++) x=i; I(p)<+|x;",
            "for(i=0;i<2;i++) x=|x+i; I(p)<+x;",
            "if (|x>0) I(p)<+1;",
            "I(p)<+mode ? 0 : sin(-|x);",
            "@(cross(|x)) ; x=1; I(p)<+x;",
            "@(initial_step) x=1; I(p)<+|x;",
            "@(cross(V(p))) x=1; V(p)<+transition(|x, 0, 1p);",
            "case (|x) 1: I(p)<+1; default: ; endcase",
        ] {
            let marked = source(marked);
            let at = marked.find('|').unwrap();
            let src = marked.replace('|', "");
            let opts = Default::default();
            let mut cases = vec![compile_vams(&src, &opts).unwrap_err()];
            if marked.contains(") x=1;") && marked.contains("@(") {
                let ir = compile_typed_vams(&src, &opts).unwrap();
                assert_eq!(ir.slot_count(), 1);
            } else {
                cases.push(compile_typed_vams(&src, &opts).unwrap_err());
            }
            for errors in cases {
                let d = errors
                    .iter()
                    .find(|d| d.code == "VAMS-L006" && d.severity == Severity::Error)
                    .unwrap_or_else(|| panic!("{marked}: {errors:?}"));
                assert_eq!((d.span.start, d.span.end), (at, at + 1), "{marked}");
                assert!(
                    d.message.contains("hidden state")
                        && d.message.contains("'x'")
                        && d.message.contains("uninitialized")
                );
            }
        }
    }

    #[test]
    fn variables_are_local_to_each_evaluation_and_analog_block() {
        let src = source("x=1; I(p)<+x; end analog begin I(p)<+x;");
        let errors = lint_source(&parse_vams(&src).unwrap(), Default::default());
        assert_eq!(errors[0].span.start, src.rfind("x;").unwrap());
        for body in ["p=1;", "mode=2;", "missing=1;", "for (i=0;i<2;i++) i=0;"] {
            let src = source(&format!("{body} I(p)<+1;"));
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert!(
                errors[0].message.contains("assign") && errors[0].span.line == 6,
                "{errors:?}"
            );
        }
    }

    #[test]
    fn dead_reads_and_integer_assignment_conversion() {
        let src = source("i=2.5; x=(1 ? i/2 : y) + (0 && y) + (1 || y); I(p)<+x;");
        let opts = Default::default();
        let ir = compile_typed_vams(&src, &opts).unwrap();
        assert_eq!(ir.evaluate(&[0.]).unwrap().branches[0].f, 2.);
        let va = compile_vams(&src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(
            !va.split("analog begin").nth(1).unwrap().contains('y'),
            "{va}"
        );
    }

    #[test]
    fn conditional_reads_cannot_discard_a_local_charge() {
        let mut opts = ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        for body in [
            "I(p)<+(1 ? x : 0);",
            "I(p)<+(V(p)>0 ? 0 : x);",
            "I(p)<+(1 && x);",
            "if (V(p)>0) I(p)<+x;",
        ] {
            let src = source(&format!("x=ddt(V(p)); {body}"));
            let errors = compile_typed_vams(&src, &opts).unwrap_err();
            let d = errors
                .iter()
                .find(|d| d.severity == Severity::Error)
                .unwrap();
            assert_eq!(&src[d.span.start..d.span.end], "x", "{errors:?}");
            assert!(
                d.message.contains("conditional") && d.message.contains("ddt"),
                "{d}"
            );
        }
        let src = source("x=V(p)+ddt(V(p)); y=2*x; I(p)<+y;");
        let ir = compile_typed_vams(&src, &opts).unwrap();
        let row = &ir.evaluate(&[3.]).unwrap().branches[0];
        assert_eq!((row.f, row.q, row.df_dv[0], row.dq_dv[0]), (6., 6., 2., 2.));
    }

    #[test]
    fn integer_stores_round_then_wrap_on_both_integer_and_real_inputs() {
        let mut opts = ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let src = source(
            "i=V(p); I(p)<+i; I(p)<+i/2; I(p)<+~i;
                          i=2**31; I(p)<+i; i=(2**32)+7; I(p)<+i;",
        );
        let ir = compile_typed_vams(&src, &opts).unwrap();
        for (input, expected) in [
            (2.5, 3),
            (-2.5, -3),
            (0.49999999999999994, 0),
            (2147483647.5, i32::MIN),
            (-2147483648.5, i32::MAX),
            (4294967295., -1),
            (4503599627370497., 1),
        ] {
            let rows = ir.evaluate(&[input]).unwrap().branches;
            let values = [expected, expected / 2, !expected, i32::MIN, 7];
            assert_eq!(rows.len(), values.len());
            for (row, want) in rows.iter().zip(values) {
                assert_eq!(row.f, f64::from(want), "{input}");
                assert_eq!(row.df_dv, [0.]);
            }
        }
        let va = compile_vams(&src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        for fragment in [
            "real i;",
            "i = model_$iint(V(p));",
            "model_$idiv0(i, 2)",
            "model_$ixnor0(i, 0)",
            "i = model_$iint(model_$ipow0(2, 31));",
            "!(abs(x) - abs(x) == 0.0) ? (0.0 / 0.0)",
            "low >= 2147483648.0 ? low - 4294967296.0 : low",
        ] {
            assert!(va.contains(fragment), "{va}");
        }
        assert_eq!(va.matches("analog function real model_$iint;").count(), 1);
    }

    #[test]
    fn invalid_integer_stores_fail_on_the_active_path() {
        let mut opts = ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        for rhs in [
            "sqrt(V(p))",
            "1.0 / (V(p)+1.0)",
            "2.0 ** (V(p)<0 ? 1024 : 0)",
            "0 ** (V(p)<0 ? -1 : 0)",
        ] {
            let src = source(&format!("i={rhs}; I(p)<+i;"));
            let ir = compile_typed_vams(&src, &opts).unwrap();
            assert_eq!(ir.evaluate(&[-1.]).unwrap_err().code, "VAMS-EVAL002");
            assert_eq!(ir.evaluate(&[1.]).unwrap().branches[0].f, 1.);
            let va = compile_vams(&src, &opts)
                .unwrap()
                .analog_ir
                .emit_openvaf_va();
            assert!(va.contains("i = model_$iint("), "{va}");
        }
    }

    #[test]
    fn malformed_case_and_assignments_are_located() {
        for (body, token, reason) in [
            (
                "case(mode) default: ; default: ; endcase",
                "default",
                "duplicate default",
            ),
            ("case(mode) 1 x=0; endcase", "x", "after case label"),
            ("case(mode) endcase", "case", "empty"),
            ("x=;", ";", "right-hand side"),
        ] {
            let src = source(body);
            let d = &parse_vams(&src).unwrap_err()[0];
            assert!(d.message.contains(reason), "{d}");
            assert_eq!(&src[d.span.start..d.span.end], token);
        }
    }

    #[test]
    fn runtime_joins_select_values_and_jacobians_without_evaluating_inactive_arms() {
        let src = source(
            "x=V(p); y=2;
            if (x>0) begin y=sqrt(x); x=x+y; end
            else if (x<0) x=-x;
            I(p)<+x*y;",
        );
        let mut opts = ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let ir = compile_typed_vams(&src, &opts).unwrap();
        for (v, f, slope) in [(4., 12., 4.), (-4., 8., -2.), (0., 0., 2.)] {
            let row = &ir.evaluate(&[v]).unwrap().branches[0];
            assert_eq!((row.f, row.df_dv[0]), (f, slope));
        }
    }

    const CONTROL: &str = "x=0;
        for (i=0; i<=mode; i=i+1) begin
            case (i)
                default: x=x-1;
                0, 2: x=x+V(p);
                1: if (mode) x=2*x; else x=3;
            endcase
        end
        for (integer j=2; j>0; j--) x=x+j;
        I(p)<+x+i;";

    #[test]
    fn case_and_counted_loops_preserve_order_default_and_final_index() {
        let src = source(CONTROL);
        let opts = Default::default();
        let ir = compile_typed_vams(&src, &opts).unwrap();
        let point = ir.evaluate(&[4.]).unwrap();
        assert_eq!((point.branches[0].f, point.branches[0].df_dv[0]), (13., 2.));
        let va = compile_vams(&src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(
            va.contains("localparam integer mode = 1;") && va.contains("i = 2;"),
            "{va}"
        );
        assert!(!va.contains("case") && !va.contains("for ("), "{va}");
        let src = source("case (mode) 1, 2: x=5; 1: x=8; default: x=7; endcase I(p)<+x;");
        let ir = compile_typed_vams(&src, &opts).unwrap();
        assert_eq!(ir.evaluate(&[0.]).unwrap().branches[0].f, 5.);
    }

    #[test]
    fn iteration_conditions_and_parameter_overrides_control_initialization() {
        let leaf = "module leaf #(parameter integer n=2)(inout electrical p);
            real total;
            analog begin
                for (integer j=0; j<n; j++) begin
                    if (j==0) total=0; else total=total+1;
                    for (integer k=0; k<=j; k++) total=total+V(p);
                end
                I(p)<+total;
            end
        endmodule";
        let src = format!(
            "{leaf}
            module top(inout electrical p);
                leaf a(p); leaf #(.n(3)) b(p);
            endmodule"
        );
        let opts = Default::default();
        let ir = compile_typed_vams(&src, &opts).unwrap();
        let values = ir.evaluate(&[2.]).unwrap();
        assert_eq!((values.branches[0].f, values.branches[1].f), (7., 14.));
        let va = compile_vams(&src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(
            va.contains("real top_a_total;") && va.contains("real top_b_total;"),
            "{va}"
        );
        let empty = src.replace(".n(3)", ".n(0)");
        let errors = compile_vams(&empty, &opts).unwrap_err();
        assert_eq!(errors[0].code, "VAMS-L006");
        assert_eq!(
            errors[0].span.start,
            empty.find("total;\n            end").unwrap()
        );
    }

    #[test]
    fn event_drivers_warn_in_lint_and_fail_continuous_lowering() {
        let src = source("@(above(V(p))) i=1; V(p)<+transition(i, 0, 1p);");
        let warnings = lint_source(&parse_vams(&src).unwrap(), Default::default());
        assert_eq!(
            (warnings[0].code, warnings[0].severity),
            ("VAMS-L006", Severity::Warning)
        );
        let errors = compile_vams(&src, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1);
        assert_eq!(errors[0].severity, Severity::Error);
        assert_eq!(errors[0].span, warnings[0].span);
    }

    #[test]
    fn non_numeric_state_and_contribution_operands_are_located() {
        for body in [r#"x="bad"; I(p)<+x;"#, r#"I(p)<+ 1 + "bad";"#] {
            let src = source(body);
            let d = &compile_vams(&src, &Default::default()).unwrap_err()[0];
            assert_eq!(&src[d.span.start..d.span.end], r#""bad""#);
            assert!(d.message.contains("scalar"));
        }
    }

    #[test]
    fn analog_for_rejects_nonterminating_or_unbounded_expansions() {
        for (header, reason) in [
            ("i=0;i<5;i+=0", "nonzero"),
            ("i=1;i>=0;i++", "advance"),
            ("i=0;i<V(p);i++", "constant"),
            ("i=0;i<3.2;i++", "integer"),
            ("i=2147483647;i<=2147483647;i++", "overflow"),
            ("i=0;i<2147483647;i++", "expansion limit"),
            ("i=0;i<2;j++", "index 'i'"),
        ] {
            let src = source(&format!("for ({header}) I(p)<+i;"));
            let e = compile_vams(&src, &Default::default()).unwrap_err();
            assert!(
                e[0].message.contains(reason) && e[0].span.line == 6,
                "{header}: {e:?}"
            );
        }
    }

    #[test]
    fn compiler_scratch_dirs_are_absolute_and_isolated() -> std::io::Result<()> {
        let first = super::scratch::Scratch::new()?;
        let second = super::scratch::Scratch::new()?;
        let root = std::path::absolute(std::env::temp_dir())?;
        assert_eq!(first.0.parent(), Some(root.as_path()));
        assert_ne!(first.0, second.0);
        let input = first.0.join("model.va");
        std::fs::write(&input, "")?;
        drop(first);
        assert!(!input.try_exists()?);
        assert!(second.0.is_dir());
        Ok(())
    }

    #[test]
    fn live_openvaf_analog_control_flow() {
        let configured = std::env::var_os("ZAMS_OPENVAF_BIN").filter(|s| !s.is_empty());
        let fallback = format!("openvaf-r{}", std::env::consts::EXE_SUFFIX);
        let bin = configured.as_deref().unwrap_or(fallback.as_ref());
        let mut opts = ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let src = source(&format!(
            "{CONTROL}
            if (V(p)>0) y=V(p); else y=-V(p);
            i = V(p)>0;
            case (i) 0: y=y+2; 1: y=y+1; default: ; endcase
            for (genvar k=-2; k<=0; k++) y=y-k;
            I(p)<+y;
            i=V(p);
            I(p)<+i/2 + ~i;
            i=2**(V(p)>0 ? 1024 : 31);
            I(p)<+i;"
        ));
        let va = compile_vams(&src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        let scratch = super::scratch::Scratch::new().unwrap();
        let dir = &scratch.0;
        let input = dir.join("model.va");
        let output = dir.join("model.osdi");
        std::fs::write(&input, &va).unwrap();
        let result = Command::new(bin)
            .arg(&input)
            .arg("-o")
            .arg(&output)
            .output();
        let len = output.metadata().map_or(0, |m| m.len());
        if matches!(&result, Err(err) if err.kind() == std::io::ErrorKind::NotFound)
            && configured.is_none()
        {
            return;
        }
        let result = result.unwrap();
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            result.status.success()
                && len > 1024
                && !stderr.contains("LLVM ERROR")
                && !stderr.contains("hidden state")
                && !stderr.contains("syntax error"),
            "{stderr}\n{va}"
        );
    }
}
