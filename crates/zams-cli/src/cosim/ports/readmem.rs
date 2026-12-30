//! Resolve study file reads from the preprocessed HDL. Follow only string
//! literals and direct parameter references, never a procedural initializer.
use super::{
    after_parameters, boundary,
    hierarchy::{module_items, module_parts, modules, Words},
    instance_follows,
    inventory::literal_path,
    sky130::fields,
    sv_name, BTreeMap, BTreeSet, PathBuf, Result,
};

struct Parameter<'a> {
    default: Words<'a>,
    position: Option<usize>,
}

// Count every overridable formal, including non-string parameters before the
// filename. Packed types can truncate a literal, so do not interpret those.
fn parameter<'a>(decl: Words<'a>, name: &str) -> Option<Parameter<'a>> {
    let (header, _, body) = module_parts(decl).ok()?;
    let header = header.strip_suffix(&[")"]).and_then(|list| {
        let start = list.windows(2).position(|w| w == ["#", "("])?;
        Some(&list[start + 2..])
    });
    let items = module_items(body).filter_map(|i| {
        let item = &body[i..];
        matches!(item[0], "parameter" | "localparam").then(|| &item[..boundary(item, &[";"])])
    });
    let mut position = 0;
    for list in header.into_iter().chain(items) {
        let mut local = false;
        let mut string = true;
        for field in fields(list) {
            let field = match field {
                [kind @ ("parameter" | "localparam"), rest @ ..] => {
                    local = *kind == "localparam";
                    string = true;
                    rest
                }
                _ => field,
            };
            let index = super::declared_index(field)?;
            if index != 0 {
                string = field[..index] == ["string"];
            }
            if sv_name(field[index]) == name {
                let default = field[index + 1..].strip_prefix(&["="])?;
                return string.then_some(Parameter {
                    default,
                    position: (!local).then_some(position),
                });
            }
            position += usize::from(!local);
        }
    }
    None
}

// Require a single declaration. A block-local variable or task argument can
// otherwise hide the module parameter at a read or a forwarded override.
fn unambiguous(decl: Words<'_>, name: &str) -> bool {
    let mut declarations = 0;
    let mut i = 0;
    while i < decl.len() {
        let rest = &decl[i..];
        // An instance's named and positional arguments are expressions.
        // Unlike the module header, they cannot declare a shadowing name.
        if rest[0] == "#" && instance_follows(rest) {
            i = decl.len() - after_parameters(rest).len();
            continue;
        }
        // References in conditions and system-task arguments (including
        // repeated displays of the path) cannot declare a local variable.
        if let [call, "(", args @ ..] = rest {
            if *call == "if" || call.starts_with('$') {
                i += 2 + boundary(args, &[")"]);
                continue;
            }
        }
        if sv_name(rest[0]) == name && !matches!(&decl[..i], [.., "." | "="]) {
            declarations += 1;
        }
        i += 1;
    }
    declarations == 1
}

fn actual<'a>(args: Words<'a>, name: &str, position: usize) -> Option<Words<'a>> {
    if !args.starts_with(&["."]) {
        return Some(fields(args).nth(position).unwrap_or_default());
    }
    let mut value = None;
    for field in fields(args) {
        let [".", formal, "(", expr @ .., ")"] = field else {
            return None;
        };
        if sv_name(formal) == name && value.replace(expr).is_some() {
            return None;
        }
    }
    Some(value.unwrap_or_default())
}

struct Design<'a> {
    top: &'a str,
    modules: BTreeMap<&'a str, Option<Words<'a>>>,
    instances: BTreeMap<&'a str, Vec<(&'a str, Words<'a>)>>,
}

impl<'a> Design<'a> {
    fn new(words: Words<'a>, top: &'a str) -> Option<Self> {
        let mut design = Self {
            top,
            modules: modules(words),
            instances: BTreeMap::new(),
        };
        let mut owner = None;
        for (i, &word) in words.iter().enumerate() {
            let rest = &words[i + 1..];
            match word {
                // These can override a parameter outside its lexical parent.
                "defparam" | "bind" => return None,
                "module" | "macromodule" if owner.is_some() => return None,
                "module" | "macromodule" => owner = Some(module_name(rest)?),
                "endmodule" => owner = None,
                _ if design.modules.contains_key(sv_name(word)) => {
                    let args = match rest {
                        ["#", "(", args @ ..] => &args[..boundary(args, &[")"])],
                        ["#", ..] => return None,
                        _ => &[][..],
                    };
                    if !instance_follows(rest) {
                        continue;
                    }
                    design
                        .instances
                        .entry(sv_name(word))
                        .or_default()
                        .push((owner?, args));
                }
                _ => (),
            }
        }
        Some(design)
    }

    // Follow each possible binding back to its declaring scope. Separate
    // instances can contribute different files, or use the default alongside
    // an override. A nonconstant override must never fall back to the default.
    fn paths(&self, module: &'a str, name: &'a str) -> Option<BTreeSet<PathBuf>> {
        let mut paths = BTreeSet::new();
        let mut pending = vec![(module, name)];
        let mut seen = BTreeSet::new();
        while let Some((owner, name)) = pending.pop() {
            if !seen.insert((owner, name)) {
                continue;
            }
            let decl = self.modules.get(owner).copied().flatten()?;
            let param = parameter(decl, name)?;
            if !unambiguous(decl, name) {
                return None;
            }
            let mut add = |scope, expr: Words<'a>| {
                let [value] = expr else { return None };
                if let Some(path) = literal_path(value) {
                    paths.insert(path);
                } else {
                    pending.push((scope, sv_name(value)));
                }
                Some(())
            };
            let mut use_default = owner == self.top || param.position.is_none();
            if let Some(index) = param.position {
                let instances = self.instances.get(owner).map_or(&[][..], Vec::as_slice);
                if instances.is_empty() && !use_default {
                    return None;
                }
                for &(parent, args) in instances {
                    let expr = actual(args, name, index)?;
                    if expr.is_empty() {
                        use_default = true;
                    } else {
                        add(parent, expr)?;
                    }
                }
            }
            if use_default {
                add(owner, param.default)?;
            }
        }
        (!paths.is_empty()).then_some(paths)
    }
}

fn module_name(words: Words<'_>) -> Option<&str> {
    match words {
        ["static" | "automatic", name, ..] | [name, ..] => Some(sv_name(name)),
        _ => None,
    }
}

// Find the end of one guarded statement or generate block. A guard
// stops applying at its matching end, even if another load follows it.
fn after_statement(mut words: Words<'_>) -> Option<Words<'_>> {
    words = words.strip_prefix(&["initial"]).unwrap_or(words);
    if words.starts_with(&["#"]) {
        words = after_parameters(words);
    }
    if !words.starts_with(&["begin"]) {
        // A nested if may own the following else. Only consume a simple
        // statement here, leaving ambiguous control flow unresolved.
        let end = boundary(words, &[";", "if", "begin", "end", "endmodule"]);
        return words[end..].strip_prefix(&[";"]);
    }
    let mut depth = 0;
    for (i, &word) in words.iter().enumerate() {
        match word {
            "begin" => depth += 1,
            "end" => {
                depth -= 1;
                if depth == 0 {
                    return Some(match &words[i + 1..] {
                        [":", _, rest @ ..] => rest,
                        rest => rest,
                    });
                }
            }
            _ => (),
        }
    }
    None
}

// Evaluate only the empty binding of the actual filename parameter.
// Nonempty overrides still contribute their files to the resume identity.
fn inactive_when_empty(words: Words<'_>, call: usize, name: &str) -> bool {
    for i in (0..call).rev() {
        if words[i] == "module" || words[i] == "macromodule" {
            break;
        }
        let ["if", "(", rest @ ..] = &words[i..] else {
            continue;
        };
        let (guard, branch) = match rest {
            [guard, ")", body @ ..] | [guard, "!", "=", "\"\"", ")", body @ ..] => (guard, body),
            [guard, "=", "=", "\"\"", ")", body @ ..] => {
                let Some(["else", other @ ..]) = after_statement(body) else {
                    continue;
                };
                (guard, other)
            }
            _ => continue,
        };
        let remaining = words.len() - call;
        if sv_name(guard) == name
            && remaining <= branch.len()
            && after_statement(branch).is_some_and(|tail| tail.len() < remaining)
        {
            return true;
        }
    }
    false
}

// The one-argument form opens an output. A w+ stream truncates the file
// before any reads, whereas r and a+ streams can consume existing data.
pub(in crate::cosim) fn fopen_reads(args: &[&str]) -> Result<bool> {
    const INVALID_MODE: &str = "study requires a literal $fopen mode";
    let args = args.strip_prefix(&["("]).ok_or(INVALID_MODE)?;
    // A computed filename can contain commas inside calls or concatenations.
    let mode = match args.split_at(boundary(args, &[",", ")"])) {
        ([], _) => None,
        (_, [")", ..]) => return Ok(false),
        (_, [",", mode, ")", ..]) => super::inventory::literal_string(mode),
        _ => None,
    };
    match mode.as_deref() {
        Some("r" | "rb" | "r+" | "r+b" | "rb+" | "a+" | "a+b" | "ab+") => Ok(true),
        Some("w" | "wb" | "w+" | "w+b" | "wb+" | "a" | "ab") => Ok(false),
        _ => Err(INVALID_MODE.into()),
    }
}

pub(in crate::cosim) fn study_memories<'a>(
    words: Words<'a>,
    top: Option<&'a str>,
) -> Result<BTreeSet<(&'a str, PathBuf)>> {
    let mut paths = BTreeSet::new();
    let design = std::cell::LazyCell::new(|| top.and_then(|top| Design::new(words, top)));
    let mut owner = None;
    for (i, &task) in words.iter().enumerate() {
        let rest = &words[i + 1..];
        match task {
            "module" | "macromodule" => owner = module_name(rest),
            "endmodule" => owner = None,
            "$fopen" if !fopen_reads(rest)? => continue,
            "$readmemh" | "$readmemb" | "$fopen" => {
                let unresolved =
                    || format!("study requires a statically resolved {task} file path");
                let ["(", arg, ",", ..] = rest else {
                    return Err(unresolved().into());
                };
                if let Some(path) = literal_path(arg) {
                    paths.insert((task, path));
                    continue;
                }
                let files = owner
                    .and_then(|owner| design.as_ref()?.paths(owner, sv_name(arg)))
                    .ok_or_else(unresolved)?;
                for path in files {
                    if !path.as_os_str().is_empty() || !inactive_when_empty(words, i, sv_name(arg))
                    {
                        paths.insert((task, path));
                    }
                }
            }
            _ => (),
        }
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::super::tokens;
    use super::*;

    #[test]
    fn fopen_mode_follows_the_entire_filename_expression() -> Result<()> {
        for (args, reads) in [
            (r#"({name, ".log"});"#, false),
            (r#"($sformatf("%0d", id), "wb+")"#, false),
            (r#"({prefix[7:0], $sformatf("%0d,%0d", i, j)}, "a+")"#, true),
        ] {
            assert_eq!(fopen_reads(&tokens(args))?, reads, "{args}");
        }
        for args in ["()", "(file,)", "(file, mode)", r#"(file, "w", extra)"#] {
            assert!(fopen_reads(&tokens(args)).is_err(), "{args}");
        }
        Ok(())
    }

    #[test]
    fn memory_bindings_include_each_instance_and_forwarded_parameter() -> Result<()> {
        let words = tokens(
            r#"
            module top #(parameter string FILE="one.bin");
                localparam SECOND = "two.bin";
                rom #(.FILE(FILE)) a();
                rom #(2, "three.bin") b();
                rom #(2, SECOND) c();
                rom d();
            endmodule
            module rom #(parameter int N=1, parameter FILE="default.bin");
                initial $readmemb(FILE, mem);
            endmodule
        "#,
        );
        let files = study_memories(&words, Some("top"))?;
        assert_eq!(
            files,
            ["one.bin", "two.bin", "three.bin", "default.bin"]
                .map(|p| ("$readmemb", PathBuf::from(p)))
                .into()
        );
        Ok(())
    }

    #[test]
    fn empty_guard_only_skips_the_inactive_instance() -> Result<()> {
        let words = tokens(
            r#"
            module rom #(parameter INIT="");
                integer fd;
                initial if (INIT != "") fd = $fopen(INIT, "r");
                initial if (INIT != "") begin $readmemh(INIT, mem); end
            endmodule
            module top;
                rom a();
                rom #(.INIT("active.hex")) b();
            endmodule
        "#,
        );
        assert_eq!(
            study_memories(&words, Some("top"))?,
            BTreeSet::from([
                ("$fopen", "active.hex".into()),
                ("$readmemh", "active.hex".into()),
            ])
        );
        Ok(())
    }

    #[test]
    fn memory_guards_are_local_to_their_branch_and_binding() -> Result<()> {
        let src = r#"module rom #(parameter FILE="");
            generate if (FILE != "") begin : g
                initial begin $display("load %s", FILE); $readmemh(FILE,mem); end
            end endgenerate
            initial if (FILE == "") begin k=0; end else $readmemb(FILE,mem);
        endmodule
        module top; rom a(); rom #(.FILE("data.hex")) b(); endmodule"#;
        assert_eq!(
            study_memories(&tokens(src), Some("top"))?,
            BTreeSet::from([
                ("$readmemh", "data.hex".into()),
                ("$readmemb", "data.hex".into()),
            ])
        );
        for prefix in [
            "if (FILE) k=0;",
            "if (FILE) k=0; else",
            r#"if (FILE == "") if (OTHER) k=0; else"#,
            "if (OTHER)",
        ] {
            let sv = format!(
                r#"module top #(parameter FILE="");
                   initial begin {prefix} $readmemh(FILE,mem); end endmodule"#
            );
            assert_eq!(
                study_memories(&tokens(&sv), Some("top"))?,
                BTreeSet::from([("$readmemh", PathBuf::new())])
            );
        }
        Ok(())
    }

    #[test]
    fn unparenthesized_override_cannot_hide_behind_a_default_instance() {
        let words = tokens(
            r#"module rom #(parameter FILE="default.hex");
                initial $readmemh(FILE, mem);
            endmodule
            module top;
                rom u0();
                rom #ROM_B u1();
            endmodule"#,
        );
        assert!(study_memories(&words, Some("top")).is_err());
    }

    #[test]
    fn ambiguous_bindings_never_use_a_convenient_default() {
        for source in [
            r#"module top; rom a(); rom #(.FILE({"a", ".hex"})) b(); endmodule"#,
            r#"module top; rom a(); defparam a.FILE="b.hex"; endmodule"#,
            r#"module top; string FILE="other.hex"; rom #(.FILE(FILE)) a(); endmodule"#,
            r#"module top #(parameter FILE="a.hex");
                initial begin string FILE; $readmemh(FILE,mem); end
                rom a(); endmodule"#,
        ] {
            let sv = format!(
                r#"{source}
                module rom #(parameter FILE="default.hex");
                    initial $readmemh(FILE,mem);
                endmodule"#
            );
            let error = study_memories(&tokens(&sv), Some("top")).unwrap_err();
            assert!(error.to_string().contains("statically resolved $readmemh"));
        }
    }
}
