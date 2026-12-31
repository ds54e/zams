//! A procedural test takes its false arm for X/Z. A packed conditional
//! expression instead merges the two arms when neither c nor !c is true.
use super::{Expression, Factor, IfStatement, Lower, Module, Op, Statement, TypeKind, Value};
use veryl_analyzer::ir::{
    AssignDestination, AssignStatement, Comptime, Shape, Type, VarId, VarKind, VarPath, Variable,
};
use veryl_analyzer::symbol::Affiliation;

#[derive(Default)]
pub(super) struct Temps {
    last: VarId,
    locals: Vec<Variable>,
    pub pending: Vec<Statement>,
}

impl Temps {
    pub fn new(module: &Module) -> Self {
        Self {
            last: module
                .variables
                .keys()
                .chain(module.functions.keys())
                .chain(module.interface_members.keys())
                .copied()
                .max()
                .unwrap_or_default(),
            ..Default::default()
        }
    }

    pub fn install(self, module: &mut Module) {
        for var in self.locals {
            module.variables.insert(var.id, var);
        }
    }

    // Only duplicate plain reads and literals. Capturing computed operands
    // once keeps nested muxes linear and avoids repeating function calls.
    fn capture(&mut self, expr: &mut Expression) {
        if let Expression::Term(term) = expr {
            match term.as_ref() {
                Factor::Value(_) => return,
                Factor::Variable(_, i, s, _) if i.dimension() == 0 && s.is_empty() => return,
                _ => {}
            }
        }
        let ct = expr.comptime();
        let width = ct.expr_context.width;
        if width == 0 {
            return;
        }
        self.last.inc();
        let id = self.last;
        // An internal path cannot alias a user identifier or observation.
        let path = VarPath::new(format!("$mux_{id}").as_str().into());
        let mut ty = Type::new(TypeKind::Logic);
        ty.set_concrete_width(Shape::new(vec![Some(width)]));
        ty.signed = ct.expr_context.signed;
        let token = ct.token;
        self.locals.push(Variable::new(
            id,
            path.clone(),
            VarKind::Let,
            ty.clone(),
            vec![],
            Affiliation::StatementBlock,
            &token,
            1,
        ));
        let comptime = Comptime {
            r#type: ty,
            expr_context: ct.expr_context,
            token,
            ..Default::default()
        };
        let read = Factor::Variable(id, Default::default(), Default::default(), comptime.clone());
        let value = std::mem::replace(expr, Expression::Term(Box::new(read)));
        self.pending.push(Statement::Assign(AssignStatement {
            dst: vec![AssignDestination {
                id,
                path,
                index: Default::default(),
                select: Default::default(),
                comptime,
                token,
            }],
            hier_dst: None,
            width: Some(width),
            expr: value,
            token,
        }));
    }
}

impl Lower {
    // Keep calls in a skipped arm lazy. An unknown predicate skips neither.
    fn arm(&mut self, expr: &mut Expression, skip: &Expression) {
        let start = self.temps.pending.len();
        self.expr(expr);
        self.temps.capture(expr);
        if self.temps.pending.len() != start {
            let body = self.temps.pending.split_off(start);
            self.temps.pending.push(Statement::If(IfStatement {
                cond: skip.clone(),
                true_side: Vec::new(),
                false_side: body,
                token: expr.comptime().token,
            }));
        }
    }

    pub(super) fn conditional(
        &mut self,
        cond: &mut Expression,
        yes: &mut Expression,
        no: &mut Expression,
        ct: &Comptime,
    ) {
        self.expr(cond);
        let width = ct.expr_context.width;
        // The pre-delivery snapshot for a two-state port has no
        // physical X value. Keep its original initial selection.
        let two_state = matches!(cond, Expression::Term(f)
            if matches!(f.as_ref(), Factor::Variable(_, i, s, c)
                if i.dimension() == 0 && s.is_empty() && c.r#type.kind == TypeKind::Bit));
        if width == 0
            || two_state
            || !ct.r#type.kind.is_bit_sized()
            || !ct.r#type.array.is_empty()
            || cond.comptime().get_value().is_ok_and(|v| !v.is_xz())
        {
            self.expr(yes);
            self.expr(no);
            return;
        }
        self.mux = true;
        self.temps.capture(cond);
        let mut bit = Comptime::from_type(Type::new(TypeKind::Logic), ct.clock_domain, ct.token);
        bit.expr_context.width = 1;
        let inverted = Expression::Unary(Op::LogicNot, Box::new(cond.clone()), Box::new(bit));
        self.arm(yes, &inverted);
        self.arm(no, cond);

        let merged = merge(yes, no, ct);
        *no = Expression::Ternary(
            Box::new(inverted),
            Box::new(no.clone()),
            Box::new(merged),
            Box::new(ct.clone()),
        );
    }
}

fn merge(yes: &Expression, no: &Expression, ct: &Comptime) -> Expression {
    let width = ct.expr_context.width;
    // Use the same bitwise merge for every arm form. Only equal known
    // bits survive, so even Z/Z becomes X. Extend to the result width
    // before comparing bits, including inside a wider assignment.
    let binary = |a, op, b| Expression::Binary(Box::new(a), op, Box::new(b), Box::new(ct.clone()));
    let both = binary(yes.clone(), Op::BitAnd, no.clone());
    let either = binary(yes.clone(), Op::BitOr, no.clone());
    let unknown = Expression::create_value(Value::new_x(width, false), ct.token);
    binary(both, Op::BitOr, binary(either, Op::BitAnd, unknown))
}
