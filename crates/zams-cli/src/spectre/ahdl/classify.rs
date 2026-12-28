//! Classification is a property of the whole translation unit. In particular,
//! discovering an event does not end the search for unsupported constructs.
use std::ops::Bound;
use zams_vams::{AnalogEvent, AnalogStmt, Expr, ModuleDecl, ParamRange, SourceFile, TopItem};

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(super) enum Class {
    OsdiCompatible,
    VamsEventDriven,
    Unsupported,
}
use Class::*;

fn expressions<'a>(exprs: impl IntoIterator<Item = &'a Expr>) -> Class {
    exprs
        .into_iter()
        .map(expression)
        .max()
        .unwrap_or(OsdiCompatible)
}

fn expression(expr: &Expr) -> Class {
    match expr {
        Expr::Number(..) | Expr::StringLit(..) | Expr::Ident(..) | Expr::Branch(_) => {
            OsdiCompatible
        }
        Expr::Array(items, _) => expressions(items),
        Expr::Unary { expr, .. } => expression(expr),
        Expr::Binary { lhs, rhs, .. } => expression(lhs).max(expression(rhs)),
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
            ..
        } => expression(cond)
            .max(expression(then_expr))
            .max(expression(else_expr)),
        Expr::Call { name, args, .. } => {
            let class = match name.as_str() {
                "transition" | "slew" | "absdelay" | "last_crossing" => VamsEventDriven,
                "abs" | "acos" | "acosh" | "asin" | "asinh" | "atan" | "atanh" | "atan2"
                | "ceil" | "cos" | "cosh" | "exp" | "floor" | "hypot" | "limexp" | "ln" | "log"
                | "max" | "min" | "pow" | "sin" | "sinh" | "sqrt" | "tan" | "tanh" | "ddt"
                | "ddx" | "idt" | "white_noise" | "flicker_noise" | "analysis" | "$abstime"
                | "$temperature" | "$vt" | "$mfactor" | "$simparam" | "$param_given"
                | "$port_connected" | "$bound_step" => OsdiCompatible,
                _ => Unsupported,
            };
            class.max(expressions(args))
        }
    }
}

fn event_args(event: &AnalogEvent) -> Class {
    match event {
        AnalogEvent::Cross {
            expr,
            dir,
            time_tol,
            expr_tol,
            ..
        } => expression(expr)
            .max(expressions(dir.as_deref()))
            .max(expressions(time_tol))
            .max(expressions(expr_tol)),
        AnalogEvent::Above {
            expr,
            time_tol,
            expr_tol,
            ..
        } => expression(expr)
            .max(expressions(time_tol))
            .max(expressions(expr_tol)),
        AnalogEvent::Timer { start, period, .. } => expression(start).max(expressions(period)),
        AnalogEvent::InitialStep { .. } | AnalogEvent::FinalStep(_) => OsdiCompatible,
    }
}

fn statement(stmt: &AnalogStmt) -> Class {
    match stmt {
        AnalogStmt::Empty(_) => OsdiCompatible,
        AnalogStmt::Block { stmts, .. } => {
            stmts.iter().map(statement).max().unwrap_or(OsdiCompatible)
        }
        AnalogStmt::For(loop_) => {
            expressions([&loop_.start, &loop_.limit, &loop_.step]).max(statement(&loop_.body))
        }
        AnalogStmt::Contribute { rhs, .. }
        | AnalogStmt::Assign { rhs, .. }
        | AnalogStmt::SystemTask(rhs) => expression(rhs),
        AnalogStmt::If {
            cond,
            then_branch,
            else_branch,
            ..
        } => expression(cond)
            .max(statement(then_branch))
            .max(else_branch.as_deref().map_or(OsdiCompatible, statement)),
        AnalogStmt::Event { event, body, .. } => {
            VamsEventDriven.max(event_args(event)).max(statement(body))
        }
    }
}

fn bound(value: &Bound<Expr>) -> Class {
    match value {
        Bound::Unbounded => OsdiCompatible,
        Bound::Included(expr) | Bound::Excluded(expr) => expression(expr),
    }
}

fn module(m: &ModuleDecl) -> Class {
    // The prebuilt descriptor represents one scalar electrical device.
    if !m.instances.is_empty()
        || !m.generate_loops.is_empty()
        || m.ports.iter().any(|p| {
            p.bit_range.is_some() || p.discipline.as_deref().is_some_and(|d| d != "electrical")
        })
        || m.nets.iter().any(|n| {
            n.bit_range.is_some()
                || !matches!(n.discipline.as_str(), "electrical" | "real" | "integer")
        })
    {
        return Unsupported;
    }
    let mut class = OsdiCompatible;
    for param in &m.params {
        class = class.max(expression(&param.default));
        for constraint in &param.constraints {
            class = class.max(match &constraint.range {
                ParamRange::Value(expr) => expression(expr),
                ParamRange::Interval { lower, upper } => bound(lower).max(bound(upper)),
            });
        }
    }
    for block in &m.analog_blocks {
        class = class.max(statement(&block.body));
    }
    class
}

pub(super) fn classify(ast: &SourceFile) -> Class {
    ast.items
        .iter()
        .map(|item| match item {
            TopItem::Module(m) => module(m),
            TopItem::Nature(_)
            | TopItem::Discipline(_)
            | TopItem::ConnectModule(_)
            | TopItem::ConnectRules(_) => Unsupported,
        })
        .max()
        .unwrap_or(Unsupported)
}
