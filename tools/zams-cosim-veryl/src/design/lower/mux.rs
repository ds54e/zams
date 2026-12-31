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
    if let (Expression::Term(a), Expression::Term(b)) = (yes, no) {
        match (a.as_ref(), b.as_ref()) {
            (Factor::Variable(i, ai, sa, _), Factor::Variable(j, bi, sb, _))
                if i == j
                    && ai.dimension() == 0
                    && bi.dimension() == 0
                    && sa.is_empty()
                    && sb.is_empty() =>
            {
                return yes.clone()
            }
            // Merge literal planes directly. In particular two Z bits stay
            // Z, whereas bitwise arithmetic treats them as X.
            (Factor::Value(a), Factor::Value(b)) => {
                if let (Ok(a), Ok(b)) = (a.get_value(), b.get_value()) {
                    let signed = ct.expr_context.signed;
                    let a = a.expand(width, signed);
                    let b = b.expand(width, signed);
                    let (ap, am) = (a.payload(), a.mask_xz());
                    let (bp, bm) = (b.payload(), b.mask_xz());
                    let mask = (&*am | &*bm) | (&*ap ^ &*bp);
                    let common = &*ap & &*bp;
                    let payload = &common ^ (&common & (&*am ^ &*bm));
                    // Value reads complete little-endian u32 limbs.
                    let plane = |mut bytes: Vec<u8>| {
                        bytes.resize(width.div_ceil(32) * 4, 0);
                        bytes
                    };
                    let value = Value::from_le_bytes(
                        &plane(payload.to_bytes_le()),
                        &plane(mask.to_bytes_le()),
                        width,
                        signed,
                    );
                    let mut literal = Expression::create_value(value, ct.token);
                    literal.comptime_mut().expr_context = ct.expr_context;
                    return literal;
                }
            }
            _ => {}
        }
    }
    // Consensus per bit. Equal zeros and equal ones survive, and
    // every differing bit is X. Use the conditional's result context
    // so extension precedes the merge, even inside a wider assignment.
    let binary = |a, op, b| Expression::Binary(Box::new(a), op, Box::new(b), Box::new(ct.clone()));
    let both = binary(yes.clone(), Op::BitAnd, no.clone());
    let either = binary(yes.clone(), Op::BitOr, no.clone());
    let unknown = Expression::create_value(Value::new_x(width, false), ct.token);
    binary(both, Op::BitOr, binary(either, Op::BitAnd, unknown))
}
