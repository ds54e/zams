"""Git snapshots, Cargo targets and Rust module traversal for workspace checks."""

import ast
from dataclasses import dataclass
import hashlib
import os
from pathlib import Path
import re
import subprocess


def git(*args):
    return subprocess.check_output(["git", *args])


def resolve(ref):
    return git("rev-parse", "--verify", "--end-of-options", ref + "^{commit}").decode().strip()


def snapshots(base, *, cached=False):
    """Map repository paths to a Git revision, or None for working-tree reads.

    Share unchanged files between snapshots. Use the entire repository so
    literal includes work across crate boundaries and with any file suffix.
    """
    def paths(*args):
        return {Path(p) for p in os.fsdecode(git(*args)).split("\0")[:-1]}

    old = paths("ls-tree", "-r", "--name-only", "-z", base)
    changed = paths("diff", "--name-only", "--no-renames", "-z", base, "--")
    if cached:
        # Read index blobs for staged changes and for unstaged edits that
        # would otherwise mask the index. Share only clean working files.
        changed |= paths("diff", "--cached", "--name-only", "--no-renames", "-z", base, "--")
        before = {p: base if p in changed else None for p in old}
        after = {p: ":0" if p in changed else None for p in paths("ls-files", "--cached", "-z")}
        return before, after
    others = paths("ls-files", "--others", "--exclude-standard", "-z")
    before = {p: base if p in changed else None for p in old}
    after = {p: None for p in old | changed | others if p.is_file()}
    return before, after


def read_source(path, revision=None):
    if revision:
        return git("show", f"{revision}:{path.as_posix()}").decode()
    if path.resolve() != Path.cwd() / path:
        raise ValueError(f"{path}: symlinked Rust source")
    return path.read_text(encoding="utf-8")


def join(directory, name):
    return Path(os.path.normpath(directory / name))


@dataclass(frozen=True)
class Target:
    package: str
    root_kind: str
    root_path: Path
    default_target: bool
    test_enabled: bool
    harness_enabled: bool


def cargo_targets(directory, manifest, files, kinds=("lib", "bin", "test", "bench", "example")):
    """Discover Cargo targets, including explicit overrides of auto-discovery."""
    package = manifest["package"]

    def target(kind, path, spec):
        return Target(package["name"], kind, path, not spec.get("required-features"),
                      spec.get("test", kind in ("lib", "bin", "test")), spec.get("harness", True))

    for kind in kinds:
        if kind == "lib":
            targets = [manifest["lib"]] if "lib" in manifest else []
            defaults = {"lib": directory / "src/lib.rs"}
            auto = package.get("autolib", True)
        else:
            targets = manifest.get(kind, [])
            plural = "benches" if kind == "bench" else kind + "s"
            folder = directory / ("src/bin" if kind == "bin" else plural)
            defaults = {}
            for path in files:
                if path.parent == folder and path.suffix == ".rs":
                    defaults[path.stem] = path
                elif path.parent.parent == folder and path.name == "main.rs":
                    defaults[path.parent.name] = path
            if kind == "bin" and directory / "src/main.rs" in files:
                defaults[package["name"]] = directory / "src/main.rs"
            auto = package.get("auto" + plural, True)
        for spec in targets:
            name = "lib" if kind == "lib" else spec.get("name")
            path = defaults.pop(name, None)
            if "path" in spec:
                path = join(directory, spec["path"])
            if path is not None:
                # An explicit bin named differently from the package can
                # still own src/main.rs. Do not invent a second default bin.
                defaults = {k: v for k, v in defaults.items() if v != path}
                yield target(kind, path, spec)
        if auto:
            for path in sorted(defaults.values()):
                if path in files:
                    yield target(kind, path, {})


def target_roots(directory, manifest, files, kinds=("lib", "bin", "test", "bench", "example")):
    return {t.root_path for t in cargo_targets(directory, manifest, files, kinds)}


# Preserve literal spelling (including braces and spaces) as one token. A
# lifetime such as 'a must not consume the next apostrophe as a closing quote.
TOKEN = re.compile(r"""
    //[^\n]* | /\*
  | [bc]?r(?P<hash>\#*)".*?"(?P=hash) | [bc]?"(?:[^"\\]|\\.)*"
  | b?'(?:[^'\\\n]|\\(?:x[0-9a-fA-F]{2}|u\{[\da-fA-F_]+\}|.))'
  | (?:r\#)?\w+ | '[a-zA-Z_]\w*
  | :: | -> | => | \.\.= | \.\. | == | != | <= | >= | && | \|\| | << | >> | [-+*/%&|^]=
  | \S
""", re.VERBOSE | re.DOTALL)
COMMENT = re.compile(r"/\*|\*/")


def tokens(text):
    """Discard whitespace, line comments and arbitrarily nested block comments."""
    pos = 0
    while match := TOKEN.search(text, pos):
        pos = match.end()
        if match[0] == "/*":
            depth = 1
            while depth:
                mark = COMMENT.search(text, pos)
                if not mark:
                    raise ValueError("unterminated Rust block comment")
                depth += 1 if mark[0] == "/*" else -1
                pos = mark.end()
        elif not match[0].startswith("//"):
            yield match[0]


def group_end(items, start):
    """Index just after the balanced (), [] or {} group at start."""
    pairs = {"(": ")", "[": "]", "{": "}"}
    closing = [pairs[items[start]]]
    for i in range(start + 1, len(items)):
        token = items[i]
        if token in pairs:
            closing.append(pairs[token])
        elif token in (")", "]", "}"):
            if token != closing.pop():
                raise ValueError("mismatched Rust delimiters")
            if not closing:
                return i + 1
    raise ValueError("unterminated Rust group")


def literal(value):
    if value.startswith("r"):
        return value.split('"', 1)[1].rsplit('"', 1)[0]
    try:
        return ast.literal_eval(value)
    except SyntaxError as error:
        raise ValueError(f"unsupported Rust literal {value}") from error


@dataclass(frozen=True)
class Reference:
    candidates: tuple
    directory: Path
    attributes: tuple
    include: bool = False
    top_level: bool = False


@dataclass(frozen=True)
class TestFunction:
    modules: tuple
    name: str
    inherited: tuple
    attributes: tuple
    body: str
    body_tokens: tuple = ()


def scan_source(path, module_dir, source, collect_tests=True, *, keep_bodies=False):
    """Keep local test templates and edges separate from their caller's cfg.

    By default a child of foo.rs lives in foo/. A path attribute outside
    inline modules and a literal include are relative to the file itself.
    """
    edges, tests = [], []
    if not ("mod" in source or "include" in source or (collect_tests and "test" in source)):
        return edges, tests
    items = list(tokens(source))
    stack = []
    path_dir = path.parent
    modules, inherited = (), ()
    attrs = []
    i = 0
    while i < len(items):
        token = items[i]
        if token == "#":
            inner = items[i+1:i+2] == ["!"]
            start = i + 2 if inner else i + 1
            if items[start:start+1] == ["["]:
                end = group_end(items, start)
                attribute = tuple(items[start+1:end-1])
                if inner:
                    inherited += (attribute,)
                else:
                    attrs.append(attribute)
                i = end
                continue
        if token == "pub" and items[i+1:i+2] == ["("]:
            i = group_end(items, i+1)
            continue
        # A leading path such as ::core:: must not consume an include's cfg.
        if attrs and (token == "::" or items[i+1:i+2] == ["::"]):
            i += 1
            continue
        if token in ("pub", "unsafe", "async", "const", "extern") or (
                i and items[i-1] == "extern" and token.startswith('"')):
            i += 1
            continue
        if token == "mod" and items[i+2:i+3] in (["{"], [";"]):
            name = items[i+1]
            override = next((literal(a[2]) for a in attrs if a[:2] == ("path", "=")), None)
            target = (join(path_dir, override) if override is not None
                      else module_dir / name.removeprefix("r#"))
            if items[i+2] == "{":
                stack.append((modules, inherited, module_dir, path_dir))
                modules += (name,)
                inherited += tuple(attrs)
                module_dir = path_dir = target
            elif override is not None:
                edges.append(Reference((target,), target.parent, inherited + tuple(attrs)))
            else:
                edges.append(Reference((target.with_suffix(".rs"), target / "mod.rs"),
                                       target, inherited + tuple(attrs)))
            i += 2
        elif token.removeprefix("r#") == "include" and items[i+1:i+2] == ["!"] and items[i+2] in ("(", "[", "{"):
            end = group_end(items, i+2)
            args = items[i+3:end-1]
            if args and args[1:] in ([], [","]) and re.match(r'(?:r#*)?"', args[0]):
                target = join(path.parent, literal(args[0]))
                edges.append(Reference((target,), target.parent, inherited + tuple(attrs),
                                       include=True, top_level=not stack))
            i = end - 1
        elif token == "{":
            stack.append((modules, inherited, module_dir, path_dir))
        elif token == "}":
            if not stack:
                raise ValueError(f"{path}: unexpected closing brace")
            modules, inherited, module_dir, path_dir = stack.pop()
        elif collect_tests and token == "fn" and ("test",) in attrs:
            name = items[i+1]
            if name == "$":
                name += items[i+2]
            start = items.index("{", i+2)
            end = group_end(items, start)
            # Keep 'a b' distinct from 'ab' and preserve quoted data verbatim.
            digest = hashlib.sha256("\0".join(items[start:end]).encode()).hexdigest()
            body = tuple(items[start:end]) if keep_bodies else ()
            tests.append(TestFunction(modules, name, inherited, tuple(attrs), digest, body))
        attrs.clear()
        i += 1
    if stack:
        raise ValueError(f"{path}: unclosed Rust block")
    return edges, tests


class ModuleGraph:
    """Parse each file once per resolution context across both snapshots."""

    def __init__(self, *, collect_tests=False):
        self.collect_tests = collect_tests
        self.cache = {}

    def walk(self, files, roots):
        for path, inherited, tests, _ in self.routes(files, roots):
            yield path, inherited, tests

    def routes(self, files, roots):
        """Keep the incoming edges for provenance, even on cached subtrees."""
        pending = [(path, roots[path], (), ()) for path in sorted(roots)]
        visited = set()
        while pending:
            path, directory, inherited, parents = pending.pop()
            if path not in files:
                continue
            if any(p == path for p, _ in parents):
                raise ValueError(f"{path}: circular Rust module reference")
            # Census counts each source once. The ledger needs every route
            # to a test, including repeated uses with different cfg guards.
            key = path, directory, files[path]
            if not self.collect_tests and key in visited:
                continue
            visited.add(key)
            if key not in self.cache:
                self.cache[key] = scan_source(path, directory, read_source(path, files[path]),
                                              self.collect_tests)
            edges, tests = self.cache[key]
            yield path, inherited, tests, parents
            for edge in edges:
                children = [child for child in edge.candidates if child in files]
                if len(children) > 1:
                    raise ValueError(f"{path}: ambiguous module {edge.directory}")
                if children:
                    pending.append((children[0], edge.directory, inherited + edge.attributes,
                                    parents + ((path, edge),)))


def use_leaves(tree, prefix=()):
    """Expand a Rust use tree into (full path, binding) pairs."""
    i = 0
    while i < len(tree):
        word = tree[i]
        if word == "{":
            end = group_end(tree, i)
            if end != len(tree):
                raise ValueError("unexpected suffix on grouped use")
            start = i = i + 1
            while i < end:
                if tree[i] == "{":
                    i = group_end(tree, i)
                    continue
                if tree[i] in (",", "}") and start < i:
                    yield from use_leaves(tree[start:i], prefix)
                if tree[i] == ",":
                    start = i + 1
                i += 1
            return
        if word == "as":
            if i + 2 != len(tree):
                raise ValueError("unsupported import alias")
            yield prefix, tree[i + 1]
            return
        if word != "::" and not (prefix and word == "self"):
            prefix += (word,)
        i += 1
    yield prefix, prefix[-1]


def declarations(items, *, exports=False):
    """Yield item heads and braced contents without descending into other scopes."""
    i = 0
    while i < len(items):
        start = i
        while items[i:i+1] == ("#",):
            i = group_end(items, i + 2 if items[i+1] == "!" else i + 1)
        attrs = items[start:i]
        visible = not exports or items[i:i+1] == ("pub",)
        if items[i:i+1] == ("pub",):
            i += 1
            if items[i] == "(":
                i = group_end(items, i)
        start = i
        while i < len(items):
            if items[i] == ";":
                if visible:
                    yield attrs, items[start:i], ()
                i += 1
                break
            if items[i] in ("(", "[", "{"):
                end = group_end(items, i)
                if items[i] == "{" and items[start] != "use":
                    if visible:
                        yield attrs, items[start:i], items[i+1:end-1]
                    i = end
                    break
                i = end
            else:
                i += 1
        else:
            if start != i:
                raise ValueError("unrecognized Rust item")


# The two namespaces are independent. In particular a module called osdi_dir
# cannot shadow a function called osdi_dir imported through a glob.
TYPE, VALUE = "type", "value"
PRELUDE = set("""
    bool char str i8 i16 i32 i64 i128 isize u8 u16 u32 u64 u128 usize f32 f64
    std core alloc AsMut AsRef Box Clone Copy Default DoubleEndedIterator Drop Eq
    ExactSizeIterator Extend Fn FnMut FnOnce From FromIterator Into IntoIterator
    Iterator Option Ord PartialEq PartialOrd Result Send Sized String Sync ToOwned
    ToString TryFrom TryInto Unpin Vec
""".split())
PRELUDE_VALUES = {"drop", "Some", "None", "Ok", "Err", "size_of", "size_of_val", "align_of", "align_of_val"}
STD_ITEMS = {
    "std::collections::HashSet": TYPE, "std::collections::HashMap": TYPE,
    "std::collections::BTreeMap": TYPE, "std::collections::BTreeSet": TYPE,
    "std::path::Path": TYPE, "std::path::PathBuf": TYPE, "std::process::Command": TYPE,
    "std::fs": TYPE, "std::env": TYPE, "std::io": TYPE,
}


def bindings(head):
    if not head:
        return
    while head[0] in ("async", "unsafe") or head[:2] == ("const", "fn"):
        head = head[1:]
    kind = head[0]
    if kind in ("mod", "type", "enum", "struct", "union", "trait"):
        yield TYPE, head[1]
        if kind == "struct" and ("(" in head or len(head) == 2):
            yield VALUE, head[1]
    elif kind in ("fn", "const", "static"):
        yield VALUE, head[2] if head[1] == "mut" else head[1]
    elif kind != "impl":
        raise ValueError(f"unresolved item {kind}")


class WrapperCheck:
    """Resolve names in the old snapshot. Unknown syntax cannot justify a loss."""

    def __init__(self, files, libraries, dependencies, destinations=None):
        self.destinations = destinations or {}
        self.files = files
        self.libraries = libraries
        self.dependencies = dependencies
        self.cache = {}

    def source(self, path):
        if path not in self.cache:
            self.cache[path] = tuple(t.removeprefix("r#") for t in
                                     tokens(read_source(path, self.files[path])))
        return self.cache[path]

    def lookup(self, scope, directory, path, seen=(), origin=None):
        """Follow modules, enum variants and named reexports, never infer a trait's kind."""
        if origin is None:
            origin = (scope, directory)
        key = (id(scope), tuple(path))
        if not path or key in seen or len(seen) > 64:
            raise ValueError("ambiguous import")
        seen += (key,)
        first, *rest = path
        if first in self.libraries:
            root = self.libraries[first]
            if "*" in rest and root != self.package_lib:
                raise ValueError("external glob")
            return self.lookup(self.source(root), root.parent, rest, seen)
        if first == "std":
            return {STD_ITEMS["::".join(path)]}
        if first == "crate":
            return self.lookup(*origin, rest, seen, origin)
        if first == "self":
            return self.lookup(scope, directory, rest, seen, origin)
        if first == "*":
            return self.names(scope, directory, seen, origin=origin)
        found = []
        for attrs, head, body in declarations(scope):
            if not head:
                continue
            if head[0] == "use":
                for leaf, name in use_leaves(head[1:]):
                    if name == first:
                        found.append(self.lookup(scope, directory, [*leaf, *rest], seen, origin))
            elif len(head) > 1 and head[0] != "impl" and head[1] == first:
                if head[0] == "mod":
                    if not rest:
                        found.append({TYPE})
                        continue
                    child = directory / first
                    if not body:
                        if "path" in attrs:
                            raise ValueError("non-conventional module")
                        candidates = [p for p in (child.with_suffix(".rs"), child / "mod.rs")
                                      if p in self.files]
                        source, = candidates
                        body = self.source(source)
                    found.append(self.lookup(body, child, rest, seen, origin))
                elif head[0] == "enum" and len(rest) == 1:
                    if rest[0] == "*":
                        raise ValueError("unresolved enum glob")
                    if rest[0] in body:
                        found.append({TYPE, VALUE})
                elif not rest and head[0] in ("enum", "struct", "union", "const", "static", "fn"):
                    found.append({ns for ns, _ in bindings(head)})
                else:
                    raise ValueError("trait, alias or unresolved import")
        result, = found
        return result

    def names(self, scope, directory, seen=(), *, wrapper=False, origin=None, skip=()):
        result = set()
        local = {h[1] for _, h, _ in declarations(scope) if h and h[0] in ("struct", "enum")}
        for attrs, head, _ in declarations(scope, exports=bool(seen)):
            if not head or (wrapper and attrs and attrs in skip):
                continue
            if head[0] == "use":
                for leaf, name in use_leaves(head[1:]):
                    if wrapper:
                        if name == "_" or "*" in leaf:
                            raise ValueError("anonymous or glob import")
                        kinds = self.lookup(self.root + scope, self.directory, list(leaf))
                        result.update((kind, name) for kind in kinds)
                    elif name == "*":
                        result.update(self.lookup(scope, directory, list(leaf), seen, origin))
                    else:
                        try:
                            kinds = self.lookup(scope, directory, list(leaf), seen, origin)
                        except (KeyError, ValueError):
                            # Unknown *named* imports reserve both namespaces.
                            kinds = (TYPE, VALUE)
                        # A glob from a library reexporting its own crate::X
                        # cannot introduce a second binding for that same X.
                        if not (origin and origin[0] is self.outer and leaf == ("crate", name)):
                            result.update((kind, name) for kind in kinds)
            elif wrapper and head[0] == "impl":
                target = head[3:] if head[1:3] == ("Drop", "for") else head[1:]
                if len(target) != 1 or target[0] not in local:
                    raise ValueError("non-local or trait impl")
            elif wrapper and head[:2] == ("include", "!"):
                continue
            else:
                result.update(bindings(head))
        return result

    def check(self, wrapper, root, package, attributes):
        self.package_lib = self.libraries.get(package.replace("-", "_"))
        outer = self.outer = self.source(wrapper)
        self.root, self.directory = self.source(root), root.parent
        # Only the declaration scope of a top-level include can inject
        # names into the included code (including tests in child modules).
        skip = {("#", "[", "cfg", "(", "not", "(", *a[2:-1], ")", ")", "]")
                for a in attributes if a[:2] == ("cfg", "(")}
        # A cfg(not(P)) include also excludes a sibling guarded by cfg(P).
        skip.update(("#", "[", "cfg", "(", *a[4:-2], ")", "]") for a in attributes
                    if a[:4] == ("cfg", "(", "not", "(") and group_end(a, 3) == len(a) - 1)
        alias = self.self_alias(wrapper)
        if alias:
            # The self reference is retained in situ, never removed. Its
            # matching declaration and destination are checked in phase 2.
            head = ("extern", "crate", "self", "as", alias, ";")
            i = outer.index("extern")
            if outer[i:i+len(head)] != head:
                return False
            outer = outer[:i] + outer[i+len(head):]
        for items in (outer, self.root):
            if any(word in items for word in ("macro_rules", "macro_use", "global_allocator")):
                return False
            if any(items[i:i+2] == ("extern", "crate") for i in range(len(items))):
                return False
        # A sibling module's own imports do not enter the included root.
        # Require such scopes to survive verbatim if they contain imports,
        # impls or aliases. Do not try to prove equivalence of rewritten ones.
        retained = set()
        if wrapper in self.destinations:
            current = read_source(wrapper, self.destinations[wrapper])
            retained = set(declarations(tuple(t.removeprefix("r#") for t in tokens(current))))
        for item in declarations(outer):
            attrs, head, body = item
            if attrs in skip:
                continue
            if head and head[0] in ("trait", "type"):
                return False
            if item not in retained and {"use", "impl", "type", "trait"}.intersection(body):
                return False
        if outer.count("include") != 1:
            return False
        names = self.names(self.root, root.parent)
        names.update((TYPE, word) for word in PRELUDE | self.dependencies[package])
        names.update((VALUE, word) for word in PRELUDE_VALUES)
        return names.isdisjoint(self.names(outer, wrapper.parent, wrapper=True, skip=skip))

    def self_alias(self, path, *, unconditional=False):
        for name, lib in self.libraries.items():
            if path == lib:
                for attrs, head, _ in declarations(self.source(lib)):
                    if head == ("extern", "crate", "self", "as", name):
                        if not unconditional or not attrs:
                            return name
        return None
