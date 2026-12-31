// Celox 0.19 lowers real conditionals to the bitwise merge used for packed
// vectors. Once assigned to real storage the mask has already been lost.
use celox_sv_syntax::{
    BodyItemKind, DataDeclaration, DataTypeKind, Declarations, DimensionKind, Direction, ExprId,
    ExprKind, ForInitialization, LocalDeclaration, LoopSyntax, PackageBindingItemKind,
    ParameterKind, PortKind, SourceItemKind, StatementKind, Subroutine, SubroutineKind,
    SubroutinePort, TokenRange, TypeAliasTarget, TypeId, Unit, UnitKind,
};
use std::collections::HashMap;
use std::path::Path;
use std::rc::Rc;
use zams_cosim_runner_core::Result;

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum MuxType<'a> {
    Real,
    Parameter(&'a str),
}

// Only scalar results can use a helper. Keep aggregate types on their
// receivers so two unrelated fields with the same spelling never alias.
#[derive(Clone, Default, PartialEq, Eq)]
enum Value<'a> {
    Scalar(MuxType<'a>),
    Struct(Rc<HashMap<&'a str, Value<'a>>>),
    Interface(&'a str),
    Array(Rc<Value<'a>>),
    #[default]
    Other,
}

impl<'a> Value<'a> {
    const REAL: Self = Self::Scalar(MuxType::Real);

    fn array(mut self, dimensions: usize) -> Self {
        if matches!(self, Self::Other) {
            return self;
        }
        for _ in 0..dimensions {
            self = Self::Array(Rc::new(self));
        }
        self
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BindingKind {
    Variable,
    Constant,
    Function,
    PureFunction,
}
use BindingKind::*;

#[derive(Clone)]
struct Binding<'a> {
    value: Value<'a>,
    kind: BindingKind,
}

#[derive(Default)]
struct Scope<'a> {
    globals: HashMap<&'a str, Binding<'a>>,
    locals: HashMap<&'a str, Vec<(TokenRange, Binding<'a>)>>,
}

impl<'a> Scope<'a> {
    fn local(&self, name: &str, at: usize) -> Option<&(TokenRange, Binding<'a>)> {
        self.locals
            .get(name)?
            .iter()
            .filter(|(range, _)| range.range().contains(&at))
            .max_by_key(|(range, _)| range.start)
    }

    fn lookup(&self, name: &str, at: usize) -> Option<&Binding<'a>> {
        self.local(name, at)
            .map(|(_, b)| b)
            .or_else(|| self.globals.get(name))
    }

    fn import(
        &mut self,
        item: &'a PackageBindingItemKind,
        imports: &Imports<'a>,
        range: Option<TokenRange>,
    ) {
        let (package, name) = match item {
            PackageBindingItemKind::All => return,
            PackageBindingItemKind::Wildcard(pkg) => (pkg, None),
            PackageBindingItemKind::Named { package, name } => (package, Some(name.value())),
        };
        if let Some(pkg) = imports.packages.get(package.value()) {
            for (&key, b) in &pkg.globals {
                if name.is_none_or(|name| name == key) {
                    self.bind(range, key, b.value.clone(), b.kind);
                }
            }
        }
    }

    fn bind(
        &mut self,
        range: Option<TokenRange>,
        name: &'a str,
        value: Value<'a>,
        kind: BindingKind,
    ) {
        let binding = Binding { value, kind };
        if let Some(range) = range {
            self.locals.entry(name).or_default().push((range, binding));
        } else {
            self.globals.insert(name, binding);
        }
    }
}

#[derive(Default)]
struct Imports<'a> {
    packages: HashMap<&'a str, Scope<'a>>,
    interfaces: HashMap<&'a str, Scope<'a>>,
}

fn reference<'s, 'a>(
    tree: &Declarations,
    scope: &'s Scope<'a>,
    imports: &'s Imports<'a>,
    id: ExprId,
) -> Option<&'s Binding<'a>> {
    let expr = tree.expression(id);
    match &expr.kind {
        ExprKind::Name(n) => scope.lookup(n.value(), expr.tokens.start),
        ExprKind::Member {
            expression,
            separator,
            name,
        } if separator == "::" => {
            let ExprKind::Name(pkg) = &tree.expression(*expression).kind else {
                return None;
            };
            imports.packages.get(pkg.value())?.globals.get(name.value())
        }
        _ => None,
    }
}

fn formals(sub: &Subroutine) -> impl Iterator<Item = &SubroutinePort> {
    sub.ports
        .iter()
        .flatten()
        .chain(sub.port_declarations.iter().flat_map(|d| &d.ports))
}

fn declared_type<'a>(
    tree: &'a Declarations,
    scope: &Scope<'a>,
    imports: &Imports<'a>,
    id: TypeId,
) -> Value<'a> {
    let ty = tree.data_type(id);
    let value = match &ty.kind {
        DataTypeKind::Builtin(n) if matches!(n.as_str(), "real" | "realtime") => Value::REAL,
        DataTypeKind::Named(path) => match path.as_slice() {
            [name] => scope.lookup(name.name.value(), ty.tokens.start),
            [pkg, name] => imports
                .packages
                .get(pkg.name.value())
                .and_then(|p| p.globals.get(name.name.value())),
            _ => None,
        }
        .map(|b| b.value.clone())
        .unwrap_or_default(),
        DataTypeKind::Struct { fields, .. } => Value::Struct(Rc::new(
            fields
                .iter()
                .map(|f| {
                    let field = declared_type(tree, scope, imports, f.data_type);
                    (f.name.value(), field.array(f.dimensions.len()))
                })
                .collect(),
        )),
        _ => Value::Other,
    };
    value.array(ty.packed_dimensions.len())
}

fn bind_loop<'a>(
    tree: &'a Declarations,
    scope: &mut Scope<'a>,
    imports: &Imports<'a>,
    kind: &'a LoopSyntax,
    range: TokenRange,
) {
    match kind {
        LoopSyntax::For(header) => {
            if let Some(ForInitialization::Declarations(decls)) = &header.initialization {
                for d in decls {
                    let ty = declared_type(tree, scope, imports, d.data_type);
                    for v in &d.variables {
                        scope.bind(Some(range), v.name.value(), ty.clone(), Variable);
                    }
                }
            }
        }
        LoopSyntax::Foreach(header) => {
            for name in header.variables.iter().flatten() {
                scope.bind(Some(range), name.value(), Value::Other, Variable);
            }
        }
        _ => {}
    }
}

// The syntax tree retains omitted ANSI formal types. An unqualified
// continuation inherits the preceding type but has its own dimensions.
fn bind_formals<'a>(
    tree: &'a Declarations,
    scope: &mut Scope<'a>,
    imports: &Imports<'a>,
    sub: &'a Subroutine,
) {
    let mut inherited = Value::Other;
    for arg in formals(sub) {
        let ty = tree.data_type(arg.data_type);
        if arg.direction.is_some()
            || arg.variable
            || !matches!(ty.kind, DataTypeKind::Implicit)
            || ty.signed.is_some()
            || !ty.packed_dimensions.is_empty()
        {
            inherited = declared_type(tree, scope, imports, arg.data_type);
        }
        if let Some(name) = &arg.name {
            scope.bind(
                Some(sub.body_tokens),
                name.value(),
                inherited.clone().array(arg.dimensions.len()),
                Variable,
            );
        }
    }
}

// Record the end of the innermost lexical scope for each declaration.
// Arenas contain nested blocks and their parents in parser allocation order.
fn scope_ends(tree: &Declarations) -> Vec<usize> {
    let mut ends = vec![usize::MAX; tree.tokens.len()];
    let mut mark = |range: TokenRange| {
        for end in &mut ends[range.range()] {
            *end = (*end).min(range.end);
        }
    };
    for sub in &tree.subroutines {
        mark(sub.body_tokens);
    }
    for stmt in &tree.statements {
        if matches!(
            stmt.kind,
            StatementKind::Block { .. }
                | StatementKind::Parallel { .. }
                | StatementKind::Loop { .. }
        ) {
            mark(stmt.tokens);
        }
    }
    for item in &tree.body_items {
        if matches!(
            item.kind,
            BodyItemKind::Block { .. } | BodyItemKind::Loop { .. }
        ) {
            mark(item.tokens);
        }
    }
    ends
}

// Keep the declared type parameter through aliases and specializations. An
// instance can substitute an enum even when the default is real.
fn real_names<'a>(
    tree: &'a Declarations,
    unit: &'a Unit,
    imports: &Imports<'a>,
    ends: &[usize],
) -> Scope<'a> {
    let mut scope = Scope::default();
    let local = |start: usize| {
        let end = ends[start];
        (end < unit.tokens.end).then_some(TokenRange { start, end })
    };
    let in_unit = |start| unit.tokens.range().contains(&start);
    let statements = tree.statements.iter().filter(|s| in_unit(s.tokens.start));
    let locals = statements.clone().filter_map(|stmt| match &stmt.kind {
        StatementKind::Declaration(decl) => Some(decl),
        _ => None,
    });
    let file_imports = tree
        .source_items
        .iter()
        .take_while(|i| i.tokens.start < unit.tokens.start)
        .filter_map(|i| match i.kind {
            SourceItemKind::Declaration(id) => match tree.body_item(id).kind {
                BodyItemKind::PackageBinding(binding) => Some(binding),
                _ => None,
            },
            _ => None,
        });
    let local_imports = locals.clone().filter_map(|decl| match decl {
        LocalDeclaration::PackageBinding(id) => Some(*id),
        _ => None,
    });
    for id in file_imports
        .chain(unit.package_bindings.iter().copied())
        .chain(local_imports)
    {
        let binding = tree.package_binding(id);
        for item in &binding.items {
            scope.import(&item.kind, imports, local(binding.tokens.start));
        }
    }

    let local_parameters = locals.clone().filter_map(|d| match d {
        LocalDeclaration::Parameters(id) => Some(id),
        _ => None,
    });
    let parameters = unit.parameters.iter().flatten().chain(
        unit.parameter_declarations
            .iter()
            .chain(local_parameters)
            .flat_map(|&id| &tree.parameter_declaration(id).parameters),
    );
    for p in parameters.clone() {
        if let ParameterKind::Type { default } = p.kind {
            let value = if p.local {
                default
                    .map(|id| declared_type(tree, &scope, imports, id))
                    .unwrap_or_default()
            } else {
                Value::Scalar(MuxType::Parameter(&p.name.spelling))
            };
            scope.bind(local(p.tokens.start), p.name.value(), value, Constant);
        }
    }
    for item in &tree.body_items {
        if let BodyItemKind::Loop { variable, .. } = &item.kind {
            if in_unit(item.tokens.start) {
                scope.bind(Some(item.tokens), variable.value(), Value::Other, Constant);
            }
        }
    }
    let local_aliases = locals.clone().filter_map(|d| match d {
        LocalDeclaration::TypeAlias(id) => Some(id),
        _ => None,
    });
    for &id in unit.type_aliases.iter().chain(local_aliases) {
        let alias = tree.type_alias(id);
        if let TypeAliasTarget::DataType(ty) = alias.target {
            let value = declared_type(tree, &scope, imports, ty).array(alias.dimensions.len());
            scope.bind(
                local(alias.tokens.start),
                alias.name.value(),
                value,
                Constant,
            );
        }
    }
    for ty in tree.types.iter().filter(|t| in_unit(t.tokens.start)) {
        if let DataTypeKind::Enum { items, .. } = &ty.kind {
            for item in items {
                scope.bind(
                    local(ty.tokens.start),
                    item.name.value(),
                    Value::Other,
                    Constant,
                );
            }
        }
    }
    for port in &unit.ports {
        if let PortKind::Named(name) = &port.kind {
            let mut value = port
                .data_type
                .map(|t| declared_type(tree, &scope, imports, t))
                .unwrap_or_default();
            if port.direction.is_none() && matches!(value, Value::Other) {
                let interface = match port.data_type.map(|t| &tree.data_type(t).kind) {
                    Some(DataTypeKind::Interface { name, .. }) => name.as_ref(),
                    Some(DataTypeKind::Named(path)) => path.first().map(|p| &p.name),
                    _ => None,
                };
                if let Some(interface) =
                    interface.filter(|i| imports.interfaces.contains_key(i.value()))
                {
                    value = Value::Interface(interface.value());
                }
            }
            scope.bind(
                None,
                name.value(),
                value.array(port.dimensions.len()),
                Variable,
            );
        }
    }
    for &id in &unit.instantiations {
        let inst = tree.instantiation(id);
        if imports.interfaces.contains_key(inst.name.value()) {
            for i in &inst.instances {
                scope.bind(
                    local(inst.tokens.start),
                    i.name.value(),
                    Value::Interface(inst.name.value()).array(i.dimensions.len()),
                    Variable,
                );
            }
        }
    }
    let globals = unit
        .data_declarations
        .iter()
        .filter_map(|&id| match tree.data_declaration(id) {
            DataDeclaration::Variables(v) | DataDeclaration::Constructed(v) => Some(v),
            _ => None,
        });
    let variables = locals.filter_map(|decl| match decl {
        LocalDeclaration::Variables(v) | LocalDeclaration::Constructed(v) => Some(v),
        _ => None,
    });
    let nets = unit
        .net_declarations
        .iter()
        .map(|&id| tree.net_declaration(id));
    for (ty, vars) in globals
        .chain(variables)
        .map(|d| (d.data_type, &d.variables))
        .chain(nets.map(|d| (d.data_type, &d.variables)))
    {
        let value = declared_type(tree, &scope, imports, ty);
        for var in vars {
            scope.bind(
                local(var.tokens.start),
                var.name.value(),
                value.clone().array(var.dimensions.len()),
                Variable,
            );
        }
    }
    for stmt in statements {
        if let StatementKind::Loop { kind, .. } = &stmt.kind {
            bind_loop(tree, &mut scope, imports, kind, stmt.tokens);
        }
    }
    for &id in &unit.subroutines {
        let sub = tree.subroutine(id);
        let result = sub
            .return_type
            .map(|ty| declared_type(tree, &scope, imports, ty))
            .unwrap_or_default();
        scope.bind(local(sub.tokens.start), sub.name.value(), result, Function);
        bind_formals(tree, &mut scope, imports, sub);
    }
    // Infer untyped parameters from their initializer in declaration order.
    for p in parameters {
        if let ParameterKind::Value {
            data_type,
            default,
            ref dimensions,
        } = p.kind
        {
            let ty = tree.data_type(data_type);
            let candidate = |id| real_arm(tree, &scope, imports, id);
            let value = match ty.kind {
                DataTypeKind::Implicit
                    if ty.packed_dimensions.is_empty() && ty.signed.is_none() =>
                {
                    default.map(candidate).unwrap_or_default()
                }
                DataTypeKind::TypeOf(e) => candidate(e).array(ty.packed_dimensions.len()),
                _ => declared_type(tree, &scope, imports, data_type),
            };
            scope.bind(
                local(p.tokens.start),
                p.name.value(),
                value.array(dimensions.len()),
                Constant,
            );
        }
    }
    for &id in &unit.subroutines {
        let sub = tree.subroutine(id);
        if local(sub.tokens.start).is_none() && pure_function(tree, &scope, imports, sub) {
            scope.globals.get_mut(sub.name.value()).unwrap().kind = PureFunction;
        }
    }
    scope
}

fn real_function(name: &str) -> bool {
    [
        "$itor",
        "$bitstoreal",
        "$realtime",
        "$ln",
        "$log10",
        "$exp",
        "$sqrt",
        "$pow",
        "$floor",
        "$ceil",
        "$sin",
        "$cos",
        "$tan",
        "$asin",
        "$acos",
        "$atan",
        "$atan2",
        "$hypot",
        "$sinh",
        "$cosh",
        "$tanh",
        "$asinh",
        "$acosh",
        "$atanh",
    ]
    .contains(&name)
}

// Only follow operands that contribute to the value type. A selector, an
// array index, a function argument or a comparison can mention any real.
fn real_arm<'a>(
    tree: &'a Declarations,
    scope: &Scope<'a>,
    imports: &Imports<'a>,
    id: ExprId,
) -> Value<'a> {
    use ExprKind::*;
    let arm = |id| real_arm(tree, scope, imports, id);
    let expr = tree.expression(id);
    match &expr.kind {
        Literal(s) if !s.contains('\'') && !s.starts_with('"') && s.contains(['.', 'e', 'E']) => {
            Value::REAL
        }
        Name(n) if real_function(n.value()) => Value::REAL,
        Type(ty) => declared_type(tree, scope, imports, *ty),
        Group(e) | Call { expression: e, .. } | Cast { target: e, .. } => arm(*e),
        Select {
            expression,
            dimension,
        } if matches!(dimension.kind, DimensionKind::Index(_)) => match arm(*expression) {
            Value::Array(element) => (*element).clone(),
            _ => Value::Other,
        },
        // Integral arithmetic is context-sized. Passing it through a T
        // formal would truncate carries before the assignment sees them.
        Unary {
            operator,
            expression,
            ..
        } if matches!(operator.as_str(), "+" | "-") && matches!(arm(*expression), Value::REAL) => {
            Value::REAL
        }
        Binary {
            operator,
            left,
            right,
        } if matches!(operator.as_str(), "+" | "-" | "*" | "/" | "**")
            && (matches!(arm(*left), Value::REAL) || matches!(arm(*right), Value::REAL)) =>
        {
            Value::REAL
        }
        Conditional {
            then_expression,
            else_expression,
            ..
        } => match (arm(*then_expression), arm(*else_expression)) {
            (Value::REAL, _) | (_, Value::REAL) => Value::REAL,
            (Value::Scalar(a), Value::Scalar(b)) if a == b => Value::Scalar(a),
            _ => Value::Other,
        },
        Member {
            expression,
            name,
            separator,
        } if separator == "." => match arm(*expression) {
            Value::Struct(fields) => fields.get(name.value()).cloned().unwrap_or_default(),
            // A type parameter belongs to the interface's own scope.
            Value::Interface(interface) => imports
                .interfaces
                .get(interface)
                .and_then(|i| i.globals.get(name.value()))
                .filter(|b| matches!(b.value, Value::REAL))
                .map(|b| b.value.clone())
                .unwrap_or_default(),
            _ => Value::Other,
        },
        _ => reference(tree, scope, imports, id)
            .map(|b| b.value.clone())
            .unwrap_or_default(),
    }
}

// A package and its imports need not be in the same source file. Do not
// concatenate compilation units or expose names from unrelated modules.
pub(super) fn guard(texts: &mut [(String, &Path)], hash: &mut blake3::Hasher) -> Result<()> {
    if !texts.iter().any(|(text, _)| text.contains('?')) {
        return Ok(());
    }
    let mut trees = Vec::new();
    for (i, (text, path)) in texts.iter().enumerate() {
        if text.contains('?') || text.contains("package") || text.contains("interface") {
            let tree = Declarations::parse(text, path)?;
            let ends = scope_ends(&tree);
            trees.push((i, tree, ends));
        }
    }
    let mut imports = Imports::default();
    for (_, tree, ends) in &trees {
        for unit in tree.all_units().filter(|u| u.kind == UnitKind::Package) {
            imports
                .packages
                .insert(unit.name.value(), real_names(tree, unit, &imports, ends));
        }
    }
    for (_, tree, ends) in &trees {
        for unit in tree.all_units().filter(|u| u.kind == UnitKind::Interface) {
            imports
                .interfaces
                .insert(unit.name.value(), real_names(tree, unit, &imports, ends));
        }
    }
    for (i, tree, ends) in &trees {
        let text = &mut texts[*i].0;
        if let Some(guarded) = rewrite(text, tree, &imports, ends) {
            super::field(hash, guarded.as_bytes());
            *text = guarded;
        }
    }
    Ok(())
}

// Admit value expressions at runtime sites, leaving generate headers,
// overrides and dimensions to elaboration. A process may itself contain
// declarations with constant expressions, even inside a nested block.
pub(super) fn runtime_tokens(tree: &Declarations) -> Vec<bool> {
    let mut runtime = vec![false; tree.tokens.len()];
    for procedure in &tree.procedures {
        runtime[procedure.tokens.range()].fill(true);
    }
    let mut include = |tokens: TokenRange| runtime[tokens.range()].fill(true);
    for assign in &tree.assign_statements {
        for assignment in &assign.assignments {
            include(tree.expression(assignment.right).tokens);
        }
    }
    for instance in &tree.instantiations {
        for decl in &instance.instances {
            for port in &decl.connections {
                include(port.tokens);
            }
        }
    }
    let vars = tree.data_declarations.iter().filter_map(|d| match d {
        DataDeclaration::Variables(v) => Some(&v.variables),
        _ => None,
    });
    for var in vars
        .chain(tree.net_declarations.iter().map(|n| &n.variables))
        .flatten()
    {
        if let Some(value) = var.value {
            include(tree.expression(value).tokens);
        }
    }
    let exclude_declarations = |runtime: &mut [bool]| {
        for stmt in &tree.statements {
            if let StatementKind::Declaration(decl) = &stmt.kind {
                if !runtime[stmt.tokens.start] {
                    continue;
                }
                runtime[stmt.tokens.range()].fill(false);
                if let LocalDeclaration::Variables(v) = decl {
                    for id in v.variables.iter().filter_map(|v| v.value) {
                        runtime[tree.expression(id).tokens.range()].fill(true);
                    }
                }
            }
        }
        for ty in &tree.types {
            runtime[ty.tokens.range()].fill(false);
        }
    };
    exclude_declarations(&mut runtime);

    // A module function may serve both elaboration and simulation. Admit
    // only direct runtime calls. Calls inside other functions might also
    // be constant, and package functions can have callers in other files.
    if !tree.subroutines.is_empty() {
        let mut calls = HashMap::new();
        for expr in &tree.expressions {
            if let ExprKind::Call { expression, .. } = expr.kind {
                if let ExprKind::Name(n) = &tree.expression(expression).kind {
                    *calls.entry(n.value()).or_insert(true) &= runtime[expr.tokens.start];
                }
            }
        }
        for unit in tree.all_units().filter(|u| u.kind == UnitKind::Module) {
            for &id in &unit.subroutines {
                let sub = tree.subroutine(id);
                if calls.get(sub.name.value()) == Some(&true) {
                    runtime[sub.body_tokens.range()].fill(true);
                }
            }
        }
        exclude_declarations(&mut runtime);
    }
    runtime
}

fn pure_builtin(name: &str) -> bool {
    real_function(name)
        || matches!(
            name,
            "$clog2" | "$bits" | "$signed" | "$unsigned" | "$rtoi" | "$isunknown"
        )
}

fn constant(tree: &Declarations, scope: &Scope<'_>, imports: &Imports<'_>, id: ExprId) -> bool {
    use ExprKind::*;
    let kind = &tree.expression(id).kind;
    match kind {
        Literal(_) | Type(_) => true,
        Name(_) | Member { .. } => {
            reference(tree, scope, imports, id).is_some_and(|b| b.kind == Constant)
        }
        Call {
            expression,
            arguments,
        } => {
            matches!(&tree.expression(*expression).kind, Name(n) if pure_builtin(n.value()))
                && arguments.iter().all(|arg| {
                    arg.value
                        .is_some_and(|id| constant(tree, scope, imports, id))
                })
        }
        Assignment { .. } => false,
        _ => {
            let mut fixed = true;
            kind.map_expressions(|child| {
                fixed = fixed && constant(tree, scope, imports, child);
                child
            });
            fixed
        }
    }
}

// Evaluating both arms is safe only when a call cannot change state. Be
// conservative about unclassified statements, reference ports and calls.
// authored_statements includes the children of blocks and conditionals.
fn pure_function(
    tree: &Declarations,
    scope: &Scope<'_>,
    imports: &Imports<'_>,
    sub: &Subroutine,
) -> bool {
    let pure = |id| !has_effect(tree, scope, imports, id);
    if sub.kind != SubroutineKind::Function
        || sub.prototype
        || sub.lifetime.as_deref() != Some("automatic")
        || !sub.scope.is_empty()
        || !formals(sub).all(|p| {
            p.direction.is_none_or(|d| d == Direction::Input) && p.default.is_none_or(pure)
        })
    {
        return false;
    }
    sub.authored_statements.iter().all(|&id| {
        let stmt = tree.statement(id);
        match &stmt.kind {
            StatementKind::Empty | StatementKind::Block { .. } => true,
            StatementKind::Return(value) => value.is_none_or(pure),
            StatementKind::Conditional { branches, .. } => branches.iter().all(|branch| {
                branch
                    .predicate
                    .items
                    .iter()
                    .all(|p| p.pattern.is_none() && pure(p.expression))
            }),
            StatementKind::Declaration(LocalDeclaration::Variables(decl)) => {
                decl.lifetime.as_deref() != Some("static")
                    && decl.variables.iter().all(|v| v.value.is_none_or(pure))
            }
            StatementKind::Assignment {
                left,
                right,
                nonblocking: false,
                timing: None,
                ..
            } => {
                let ExprKind::Name(n) = &tree.expression(*left).kind else {
                    return false;
                };
                (n.value() == sub.name.value()
                    || scope
                        .local(n.value(), stmt.tokens.start)
                        .is_some_and(|(range, _)| range.start >= sub.body_tokens.start))
                    && pure(*right)
            }
            _ => false,
        }
    })
}

// A call evaluates both arguments. Keep the original lazy branches if an
// arm (including a nested selector) could have side effects.
fn has_effect(tree: &Declarations, scope: &Scope<'_>, imports: &Imports<'_>, id: ExprId) -> bool {
    use ExprKind::*;
    let kind = &tree.expression(id).kind;
    match kind {
        Assignment { .. } | RandomizeWith { .. } => return true,
        Unary { operator, .. } if matches!(operator.as_str(), "++" | "--") => return true,
        Call { expression, .. } => {
            if !matches!(&tree.expression(*expression).kind, Name(n) if pure_builtin(n.value()))
                && !reference(tree, scope, imports, *expression)
                    .is_some_and(|b| b.kind == PureFunction)
            {
                return true;
            }
        }
        Name(n) if n.value().starts_with('$') && !pure_builtin(n.value()) => return true,
        // A no-argument function can also be called without parentheses.
        Name(_) | Member { .. }
            if reference(tree, scope, imports, id).is_some_and(|b| b.kind == Function) =>
        {
            return true
        }
        _ => {}
    }
    let mut effect = false;
    kind.map_expressions(|child| {
        effect = effect || has_effect(tree, scope, imports, child);
        child
    });
    effect
}

fn rewrite(
    text: &str,
    tree: &Declarations,
    imports: &Imports<'_>,
    ends: &[usize],
) -> Option<String> {
    let runtime = runtime_tokens(tree);
    let mut prefix = "__zams_real_mux".to_owned();
    while text.contains(&prefix) {
        prefix.push('_');
    }
    let mut helpers = HashMap::new();
    let mut edits = Vec::new();
    let mut scopes = tree.all_units().map(|u| (u, None)).collect::<Vec<_>>();
    for (id, expr) in tree.expression_nodes() {
        let ExprKind::Conditional {
            condition,
            then_expression,
            else_expression,
        } = expr.kind
        else {
            continue;
        };
        if !runtime[tree.expression(condition).tokens.end] {
            continue;
        }
        let Some((unit, names)) = scopes
            .iter_mut()
            .rev()
            .find(|(u, _)| u.tokens.range().contains(&expr.tokens.start))
        else {
            continue;
        };
        let names = names.get_or_insert_with(|| real_names(tree, unit, imports, ends));
        let Value::Scalar(ty) = real_arm(tree, names, imports, id) else {
            continue;
        };
        if constant(tree, names, imports, condition)
            || has_effect(tree, names, imports, then_expression)
            || has_effect(tree, names, imports, else_expression)
        {
            continue;
        }

        // IEEE 1800-2017 11.4.11 preserves equal arms for an ambiguous
        // predicate. Reduce vectors such as 2'b1x to truth before passing
        // the selector once. A non-real specialization keeps the native
        // conditional and its four-state merge, including enum identity.
        let index = helpers.len();
        let helper = helpers.entry((unit.body.end, ty)).or_insert_with(|| {
            let name = format!("{prefix}_{index}");
            let (ty, guard, zero) = match ty {
                MuxType::Real => ("real", String::new(), "0.0".to_owned()),
                MuxType::Parameter(t) => (
                    t,
                    format!("type({t} ) == type(real) && "),
                    format!("{t} '(0)"),
                ),
            };
            let at = tree.tokens[unit.body.end - 1].origin.spelling.end;
            edits.push((
                at,
                at,
                format!(
                    " function automatic {ty} {name}(input logic inv, input {ty} a, b); \
                  if ({guard}$isunknown(inv) && real'(a) != real'(b)) {name} = {zero}; \
                  else {name} = inv ? b : a; endfunction "
                ),
            ));
            name
        });
        // Replace only the two operators, retaining comments, line numbers
        // and nested rewrites. The generated source grows linearly.
        let start = tree.tokens[expr.tokens.start].origin.spelling.start;
        let end = tree.tokens[expr.tokens.end - 1].origin.spelling.end;
        edits.push((start, start, format!("{helper}(!(")));
        for (operand, op) in [(condition, "?"), (then_expression, ":")] {
            let next = tree.expression(operand).tokens.end;
            let token = tree.tokens[next..expr.tokens.end]
                .iter()
                .find(|t| t.text == op)?;
            let span = token.origin.spelling;
            edits.push((span.start, span.end, " ), (".to_owned()));
        }
        edits.push((end, end, " ))".to_owned()));
    }
    if edits.is_empty() {
        return None;
    }
    edits.sort_by_key(|e| e.0);
    let mut guarded = String::new();
    let mut from = 0;
    for (offset, end, insert) in edits {
        guarded.push_str(&text[from..offset]);
        guarded.push_str(&insert);
        from = end;
    }
    guarded.push_str(&text[from..]);
    Some(guarded)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn guarded(text: &str) -> String {
        let mut sources = [(text.into(), Path::new("scope.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        sources.into_iter().next().unwrap().0
    }

    #[test]
    fn bus_muxes_are_byte_for_byte_unchanged() {
        let fixture = include_str!("../../tests/hdl/boundary.sv");
        let start = fixture.find("module Bus(").unwrap();
        let end = start + fixture[start..].find("endmodule").unwrap() + "endmodule".len();
        let bus = &fixture[start..end];
        assert_eq!(guarded(bus), bus);
    }

    #[test]
    fn formals_and_nested_blocks_shadow_only_within_their_scope() {
        let out = guarded(
            r#"
module Scopes(input logic sel, input real a, b, input logic [63:0] u, v);
    function automatic logic [63:0] pick(input logic [63:0] a, b);
        return sel ? a : b;
    endfunction
    function automatic real level(input real u, v);
        return sel ? v : 0;
    endfunction
    real r, s, t;
    logic [63:0] d, e, f, g;
    assign d = pick(u, v);
    assign r = level(a, b);
    always_comb begin
        logic [63:0] a, b;
        e = sel ? a : b;
        begin
            real u, v;
            s = sel ? u : v;
        end
        f = sel ? u : v;
    end
    always_comb begin
        t = sel ? a : b;
        g = sel ? u : v;
    end
endmodule"#,
        );
        assert!(out.contains("return sel ? a : b;"));
        assert!(out.contains("return __zams_real_mux"));
        assert!(out.contains("e = sel ? a : b;"));
        assert_eq!(out.matches("= sel ? u : v;").count(), 2);
        assert!(out.contains("s = __zams_real_mux"));
        assert!(out.contains("t = __zams_real_mux"));
    }

    #[test]
    fn same_named_struct_fields_follow_the_receivers_declared_type() {
        let out = guarded(
            r#"
package samples;
    typedef struct { real val; } analog_t;
endpackage
module Fields(input logic sel);
    typedef struct packed { logic [63:0] val; } word_t;
    typedef struct { samples::analog_t sample; word_t bits; } pair_t;
    pair_t p, q;
    samples::analog_t a, b;
    word_t c, d;
    real x, y;
    logic [63:0] u, v;
    assign x = sel ? a.val : b.val;
    assign y = sel ? p.sample.val : q.sample.val;
    assign u = sel ? c.val : d.val;
    assign v = sel ? p.bits.val : q.bits.val;
endmodule"#,
        );
        assert_eq!(out.matches("= __zams_real_mux").count(), 2);
        assert!(out.contains("sel ? c.val : d.val"));
        assert!(out.contains("sel ? p.bits.val : q.bits.val"));
    }

    #[test]
    fn only_exact_parameter_arms_use_the_specialized_helper() {
        let text = r#"
module Widths #(parameter type T = logic [7:0])
              (input logic sel, input T a, b, input T [3:0] x, y);
    typedef T alias_t;
    typedef T row_t [4];
    alias_t l, r;
    row_t s, t, z;
    T u [4], v [4], w [4];
    T [3:0] wide;
    logic [8:0] sum, neg, mixed;
    logic bit_y;
    logic [3:0] part_y;
    assign sum = sel ? a - b : a + b;
    assign neg = sel ? -a : +b;
    assign mixed = sel ? a : b + a;
    assign bit_y = sel ? a[0] : b[0];
    assign part_y = sel ? a[7:4] : b[3:0];
    assign wide = sel ? x : y;
    assign z = sel ? s : t;
    assign w = sel ? u : v;
    assign l = sel ? (a) : r;
endmodule"#;
        let out = guarded(text);
        assert_eq!(out.matches("= __zams_real_mux").count(), 1);
        assert!(out.contains("assign l = __zams_real_mux"));
        assert!(out.contains("function automatic T __zams_real_mux"));
        let digital = text.replace("assign l = sel ? (a) : r;", "");
        assert_eq!(guarded(&digital), digital);
    }

    #[test]
    fn pure_automatic_calls_are_guarded_but_external_writes_remain_lazy() {
        let out = guarded(
            r#"
module Gains(input logic en, input real vin);
    real state, a, b, c, d, e, f;
    function automatic real gain(input real v);
        gain = 2.0 * v;
    endfunction
    function automatic real update(input real v);
        if (en) state = v;
        return v;
    endfunction
    function automatic real store(inout real v);
        v = 2.0;
        return v;
    endfunction
    function automatic real history(input real v);
        static real last;
        last = v + last;
        return last;
    endfunction
    function automatic real random_gain(input real v);
        return $urandom() * v;
    endfunction
    assign a = en ? gain(vin) : 0.0;
    assign b = en ? update(vin) : 0.0;
    assign c = en ? store(state) : 0.0;
    assign d = en ? history(vin) : 0.0;
    assign e = en ? gain(update(vin)) : 0.0;
    assign f = en ? random_gain(vin) : 0.0;
endmodule"#,
        );
        assert!(out.contains("assign a = __zams_real_mux"));
        assert_eq!(out.matches("= en ?").count(), 5);
    }

    #[test]
    fn only_real_values_in_the_current_scope_trigger_a_guard() {
        let other = "module Other(input real OFF, PUMP, HOLD); endmodule";
        let controller = r#"
module Controller #(parameter WIDTH = 4) (input logic en, input real vfb, vref);
    typedef enum logic [1:0] { OFF, PUMP, HOLD } mode;
    mode next;
    localparam mode FIRST = OFF;
    logic [WIDTH-1:0] cnt;
    localparam int AW = (WIDTH > 1) ? $clog2(WIDTH) : 1;
    always_comb next = !en ? FIRST : (cnt == WIDTH-1) ? PUMP : HOLD;
    wire ready = en ? (vfb < vref) : $isunknown(cnt);
    wire done = en ? cnt == WIDTH-1 : 0;
    wire [31:0] code = en ? $rtoi(vfb) : $clog2(WIDTH);
endmodule"#;
        let text = format!("{other}\n{controller}");
        let mut sources = [(text.clone(), Path::new("controller.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        assert_eq!(sources[0].0, text);
    }

    #[test]
    fn enum_defaults_and_constant_parameter_expressions_stay_unchanged() {
        let text = r#"
module Controller(input logic en, output logic mode);
    typedef enum logic { OFF, ON } state;
    parameter FIRST = OFF;
    assign mode = en ? ON : FIRST;
endmodule
module Sizes #(parameter DEPTH = 4, parameter WIDTH = DEPTH > 1 ? DEPTH : 1);
    localparam int N = (DEPTH > 1) ? DEPTH : 1;
    parameter real R = DEPTH ? (WIDTH ? 0.1 : 0.2) : 0.3;
    function automatic int size();
        localparam int S = DEPTH ? DEPTH : 1;
        return S;
    endfunction
endmodule"#;
        let mut sources = [(text.into(), Path::new("parameters.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        assert_eq!(sources[0].0, text);
    }

    #[test]
    fn elaboration_expressions_and_constant_selectors_stay_unchanged() {
        let text = r#"
module Amp #(parameter real GAIN = 1.0) (output real y);
    assign y = GAIN;
endmodule
module Sizes #(parameter DEPTH = 4, parameter MODE = 1) (input real a, b);
    function automatic real level(input logic enable);
        return enable ? 0.75 : 0.25;
    endfunction
    localparam int N = DEPTH;
    localparam real BIAS = level(MODE);
    logic [(DEPTH > 1 ? DEPTH : 1)-1:0] q;
    logic mem [0:(N > 1 ? N : 1)-1];
    real gain, x, y;
    Amp #(.GAIN(MODE ? 2.0 : 1.0)) u_amp (.y(gain));
    assign x = ($clog2(N) > 1 && MODE) ? a : b;
    assign y = 1'b0 ? a : b;
    generate
        if ((MODE ? 2.0 : 1.0) > BIAS) begin : active
            for (genvar i = 0; i < (MODE ? N : 1); i++) begin : cells
                real v;
                localparam int INDEX = i;
                assign v = (INDEX == 0 || i == N-1) ? a : b;
            end
        end
    endgenerate
endmodule"#;
        let mut sources = [(text.into(), Path::new("sizes.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        assert_eq!(sources[0].0, text);
    }

    #[test]
    fn runtime_functions_and_connections_are_distinct_from_constant_calls() {
        let text = r#"
module Top #(parameter MODE = 1) (input logic sel, input real a, b);
    function automatic real level(input logic enable);
        return enable ? 0.75 : 0.25;
    endfunction
    function automatic real pick(input logic en, input real l, r);
        return en ? l : r;
    endfunction
    real y;
    Amp #(.GAIN(level(MODE) > 0.5 ? 2.0 : 1.0)) u_amp (sel ? a : b, y);
    always_comb begin
        localparam real BIAS = level(MODE);
        localparam int N = MODE;
        real v = sel ? a : b;
        v = N ? pick(sel, a, b) : level(sel);
    end
endmodule"#;
        let mut sources = [(text.into(), Path::new("calls.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        let out = &sources[0].0;
        assert!(out.contains("return enable ? 0.75 : 0.25;"));
        assert!(out.contains(".GAIN(level(MODE) > 0.5 ? 2.0 : 1.0)"));
        assert!(out.contains("v = N ? pick(sel, a, b) : level(sel);"));
        assert!(out.contains("return __zams_real_mux"));
        assert!(out.contains("u_amp (__zams_real_mux"));
        assert!(out.contains("real v = __zams_real_mux"));
    }

    #[test]
    fn enum_casts_and_chained_defaults_are_not_real() {
        let text = r#"
module Controller(input logic en, output logic mode);
    typedef enum logic { OFF, ON } state;
    parameter FIRST = state'(1);
    parameter RESET = FIRST;
    assign mode = en ? RESET : FIRST;
endmodule"#;
        let mut sources = [(text.into(), Path::new("controller.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        assert_eq!(sources[0].0, text);
    }

    #[test]
    fn side_effecting_selectors_are_evaluated_once_even_in_nested_muxes() {
        let text = r#"
module Dither(input logic sel, output real dither);
    int count;
    function automatic logic advance();
        count++;
        return count[0];
    endfunction
    always_comb begin
        dither = $urandom_range(1) ? 0.5 : -0.5;
        dither = sel ? (advance() ? 1.0 : 2.0) : 0.0;
        dither = (count++ > 0) ? 1.0 : 0.0;
        dither = (--count) ? 1.0 : 0.0;
        dither = (count += 1) ? 1.0 : 0.0;
    end
endmodule"#;
        let mut sources = [(text.into(), Path::new("dither.sv"))];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        for effect in [
            "$urandom_range",
            "advance()",
            "count++",
            "--count",
            "count +=",
        ] {
            assert_eq!(
                sources[0].0.matches(effect).count(),
                text.matches(effect).count(),
                "{effect}"
            );
        }
    }

    #[test]
    fn file_imports_and_interface_members_follow_the_declared_receiver() {
        let mut sources = [
            (
                "package levels; parameter real HI = 0.9, LO = 0.8; endpackage
              interface Probe; real v; endinterface
              interface Flag; logic v; endinterface"
                    .into(),
                Path::new("types.sv"),
            ),
            (
                r#"import levels::*;
module Read(input logic sel, Probe p, q, Flag s, t);
    real a, b;
    logic c;
    assign a = sel ? HI : LO;
    assign b = sel ? p.v : q.v;
    assign c = sel ? s.v : t.v;
endmodule"#
                    .into(),
                Path::new("read.sv"),
            ),
        ];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        assert_eq!(sources[1].0.matches("= __zams_real_mux").count(), 2);
        assert!(sources[1].0.contains("sel ? s.v : t.v"));
    }

    #[test]
    fn real_fields_imports_and_function_results_are_guarded() {
        let mut sources = [
            (
                "package levels; parameter real HI = 0.9, LO = 0.8; typedef struct { real val; } item; endpackage".into(),
                Path::new("levels.sv"),
            ),
            (
                r#"module Data(input logic sel);
    import levels::*;
    typedef struct { real v; } sample_t;
    sample_t a, b;
    real x, y, z;
    assign x = sel ? a.v : b.v;
    assign y = sel ? HI : LO;
    assign z = sel ? $itor(1) : $sqrt(2);
endmodule
module Named #(parameter type T = real) (input logic sel, input T l, r);
    import levels::item;
    item s, t;
    real x, y;
    assign x = sel ? s.val : t.val;
    assign y = sel ? l : r;
endmodule"#
                    .into(),
                Path::new("mux.sv"),
            ),
        ];
        guard(&mut sources, &mut blake3::Hasher::new()).unwrap();
        assert_eq!(sources[1].0.matches("= __zams_real_mux").count(), 5);
    }
}
