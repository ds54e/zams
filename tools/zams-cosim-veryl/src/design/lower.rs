//! Adapt elaborated RTL before veryl-simulator 0.23 builds either engine.
//! Keep instance sharing, including distinct specializations of one module.
mod mux;

use std::collections::HashMap;
use std::sync::Arc;
use veryl_analyzer::ir::{
    ArrayLiteralItem, Component, Declaration, Expression, Factor, ForBound, FunctionCall,
    IfStatement, Module, Op, Statement, SystemFunctionKind, TypeKind, VarIndex, VarSelect,
};
use veryl_metadata::ResetType;
use veryl_parser::resource_table::StrId;
use veryl_simulator::ir::Value;

pub(super) fn prepare(air: &mut super::Ir, top: StrId, reset: ResetType, identity: &mut String) {
    let mut lower = Lower {
        reset,
        children: HashMap::new(),
        sync_low: false,
        signed: false,
        packed: false,
        mux: false,
        temps: mux::Temps::default(),
    };
    for component in &mut air.components {
        if let Component::Module(module) = component {
            if module.name == top {
                lower.module(module);
                break;
            }
        }
    }
    if lower.mux {
        identity.push_str("\nmerge-v2");
    }
    if lower.packed {
        identity.push_str("\nconcat-fields-v1");
    }
    if lower.signed {
        identity.push_str("\nsigned-operand-v1");
    }
    if lower.sync_low {
        identity.push_str("\nsync-low-v1");
    }
}

struct Lower {
    reset: ResetType,
    children: HashMap<*const Component, Arc<Component>>,
    sync_low: bool,
    signed: bool,
    packed: bool,
    mux: bool,
    temps: mux::Temps,
}

impl Lower {
    fn module(&mut self, module: &mut Module) {
        let parent = std::mem::replace(&mut self.temps, mux::Temps::new(module));
        let mut connections = Vec::new();
        for function in module.functions.values_mut() {
            for body in &mut function.functions {
                self.statements(&mut body.statements);
            }
        }
        for decl in &mut module.declarations {
            match decl {
                Declaration::Comb(comb) => self.statements(&mut comb.statements),
                Declaration::Inst(inst) => {
                    for input in &mut inst.inputs {
                        self.expr(&mut input.expr);
                        // A later input may depend on this instance's output.
                        // Let the scheduler order each input independently.
                        let pending = std::mem::take(&mut self.temps.pending);
                        if !pending.is_empty() {
                            connections.push(Declaration::new_comb(pending));
                        }
                    }
                    let key = Arc::as_ptr(&inst.component);
                    if let Some(child) = self.children.get(&key) {
                        inst.component = child.clone();
                    } else {
                        if let Component::Module(child) = Arc::make_mut(&mut inst.component) {
                            self.module(child);
                        }
                        self.children.insert(key, inst.component.clone());
                    }
                }
                Declaration::Ff(ff) => {
                    self.statements(&mut ff.statements);
                    let Some(reset) = &ff.reset else { continue };
                    let Some(net) = module.variables.get(&reset.id) else {
                        continue;
                    };
                    if net.r#type.kind == TypeKind::ResetSyncLow
                        || (net.r#type.kind == TypeKind::Reset && self.reset == ResetType::SyncLow)
                    {
                        self.sync_low |= sync_low(ff);
                    }
                }
                _ => {}
            }
        }
        module.declarations.extend(connections);
        std::mem::replace(&mut self.temps, parent).install(module);
    }

    fn statements(&mut self, body: &mut Vec<Statement>) {
        for mut statement in std::mem::take(body) {
            let start = self.temps.pending.len();
            match &mut statement {
                Statement::Assign(assign) => {
                    self.expr(&mut assign.expr);
                    for dst in &mut assign.dst {
                        self.indices(&mut dst.index, &mut dst.select);
                    }
                }
                Statement::If(branch) => {
                    self.expr(&mut branch.cond);
                    self.statements(&mut branch.true_side);
                    self.statements(&mut branch.false_side);
                }
                Statement::IfReset(branch) => {
                    self.statements(&mut branch.true_side);
                    self.statements(&mut branch.false_side);
                }
                Statement::Case(case) => {
                    self.expr(&mut case.case_target);
                    for arm in &mut case.arms {
                        self.statements(&mut arm.body);
                    }
                    self.statements(&mut case.default);
                }
                Statement::For(loop_) => {
                    let (lo, hi) = loop_.range.bounds_mut();
                    for bound in [lo, hi] {
                        if let ForBound::Expression(expr) = bound {
                            self.expr(expr);
                        }
                    }
                    self.statements(&mut loop_.body);
                }
                Statement::FunctionCall(call) => self.call(call),
                Statement::SystemFunctionCall(call) => self.system(&mut call.kind),
                _ => {}
            }
            body.extend(self.temps.pending.drain(start..));
            body.push(statement);
        }
    }

    fn indices(&mut self, index: &mut VarIndex, select: &mut VarSelect) {
        for e in index.expressions_mut().chain(&mut select.0) {
            self.expr(e);
        }
        if let Some((_, e)) = &mut select.1 {
            self.expr(e);
        }
    }

    fn call(&mut self, call: &mut FunctionCall) {
        for expr in call.inputs.values_mut() {
            self.expr(expr);
        }
    }

    fn system(&mut self, kind: &mut SystemFunctionKind) {
        use SystemFunctionKind::*;
        match kind {
            Signed(arg) => {
                self.expr(&mut arg.0);
                // The simulator stamps the sign on the operand, but its
                // store only extends leaves. Materialize the operand at
                // its self-determined width before applying the sign.
                self.signed |= materialize(&mut arg.0);
            }
            Unsigned(arg) | IsUnknown(arg) | Onehot(arg) => self.expr(&mut arg.0),
            Assert { cond, .. } => self.expr(&mut cond.0),
            _ => {}
        }
    }

    fn expr(&mut self, expr: &mut Expression) {
        use Expression::*;
        match expr {
            Term(factor) => match factor.as_mut() {
                Factor::Variable(_, index, select, _) => self.indices(index, select),
                Factor::FunctionCall(call) => self.call(call),
                Factor::SystemFunctionCall(call) => self.system(&mut call.kind),
                _ => {}
            },
            Unary(_, x, _) => self.expr(x),
            Binary(x, _, y, _) => {
                self.expr(x);
                self.expr(y);
            }
            Ternary(cond, yes, no, ct) => self.conditional(cond, yes, no, ct),
            Concatenation(items, _) => {
                for (value, _) in items {
                    self.expr(value);
                    // Cranelift ORs each element into the accumulator.
                    // A negative quotient or remainder can have set bits
                    // above the element. Bound it before packing or repeat.
                    self.packed |= materialize(value);
                }
            }
            StructConstructor(_, fields, _) => {
                for (_, value) in fields {
                    self.expr(value);
                }
            }
            ArrayLiteral(items, _) => {
                for item in items {
                    let (ArrayLiteralItem::Value(value, _) | ArrayLiteralItem::Defaul(value)) =
                        item;
                    self.expr(value);
                }
            }
        }
    }
}

// A width cast lowers to a Resize in both engines, preserving both planes.
fn materialize(expr: &mut Expression) -> bool {
    use Expression::*;
    if !matches!(expr, Binary(..) | Unary(..) | Ternary(..))
        || matches!(expr, Binary(_, Op::As, ..))
    {
        return false;
    }
    let ct = expr.comptime().clone();
    let Some(width) = ct.r#type.total_width().filter(|w| *w > 0) else {
        return false;
    };
    let size = Expression::create_value(Value::new(width as u64, 32, false), ct.token);
    let inner = std::mem::replace(
        expr,
        Expression::Term(Box::new(Factor::Unknown(Default::default()))),
    );
    *expr = Expression::Binary(Box::new(inner), Op::As, Box::new(size), Box::new(ct));
    true
}

// The simulator swaps the branches for a low reset and tests the raw
// net. X/Z then selects reset. A synchronous reset has no event of its
// own, so use an ordinary if (!rn) on the clock, keeping rn intact for
// other reads, including in the data arm.
fn sync_low(ff: &mut veryl_analyzer::ir::FfDeclaration) -> bool {
    let Some(Statement::IfReset(arms)) = ff.statements.first_mut() else {
        return false;
    };
    let Some(reset) = ff.reset.take() else {
        return false;
    };
    let mut bit = reset.comptime;
    bit.expr_context.width = 1;
    let read = Factor::Variable(reset.id, reset.index, reset.select, bit.clone());
    ff.statements[0] = Statement::If(IfStatement {
        cond: Expression::Unary(
            Op::LogicNot,
            Box::new(Expression::Term(Box::new(read))),
            Box::new(bit),
        ),
        true_side: std::mem::take(&mut arms.true_side),
        false_side: std::mem::take(&mut arms.false_side),
        token: arms.token,
    });
    true
}
