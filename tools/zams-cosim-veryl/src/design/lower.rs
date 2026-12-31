//! Adapt elaborated RTL before veryl-simulator 0.23 builds either engine.
//! Keep instance sharing, including distinct specializations of one module.
use std::collections::HashMap;
use std::sync::Arc;
use veryl_analyzer::ir::{
    Component, Declaration, Expression, Factor, IfStatement, Module, Op, Statement, TypeKind,
};
use veryl_metadata::ResetType;
use veryl_parser::resource_table::StrId;

pub(super) fn prepare(air: &mut super::Ir, top: StrId, reset: ResetType, identity: &mut String) {
    let mut lower = Lower {
        reset,
        children: HashMap::new(),
        changed: false,
    };
    for component in &mut air.components {
        if let Component::Module(module) = component {
            if module.name == top {
                lower.module(module);
                break;
            }
        }
    }
    if lower.changed {
        identity.push_str("\nsync-low-v1");
    }
}

struct Lower {
    reset: ResetType,
    children: HashMap<*const Component, Arc<Component>>,
    changed: bool,
}

impl Lower {
    fn module(&mut self, module: &mut Module) {
        for decl in &mut module.declarations {
            match decl {
                Declaration::Inst(inst) => {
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
                    let Some(reset) = &ff.reset else { continue };
                    let Some(net) = module.variables.get(&reset.id) else {
                        continue;
                    };
                    if net.r#type.kind == TypeKind::ResetSyncLow
                        || (net.r#type.kind == TypeKind::Reset && self.reset == ResetType::SyncLow)
                    {
                        self.changed |= sync_low(ff);
                    }
                }
                _ => {}
            }
        }
    }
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
