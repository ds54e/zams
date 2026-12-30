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


def snapshots(base):
    """Map repository paths to a Git revision, or None for working-tree reads.

    Share unchanged files between snapshots. Use the entire repository so
    literal includes work across crate boundaries and with any file suffix.
    """
    def paths(*args):
        return {Path(p) for p in os.fsdecode(git(*args)).split("\0")[:-1]}

    old = paths("ls-tree", "-r", "--name-only", "-z", base)
    changed = paths("diff", "--name-only", "--no-renames", "-z", base, "--")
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


def target_roots(directory, manifest, files, kinds=("lib", "bin", "test", "bench", "example")):
    """Discover conventional and manifest-defined Cargo target roots."""
    package = manifest["package"]
    roots = set()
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
        for target in targets:
            name = "lib" if kind == "lib" else target.get("name")
            path = defaults.pop(name, None)
            if "path" in target:
                path = join(directory, target["path"])
            if path is not None:
                roots.add(path)
        if auto:
            roots.update(p for p in defaults.values() if p in files)
    return roots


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


@dataclass(frozen=True)
class TestFunction:
    modules: tuple
    name: str
    inherited: tuple
    attributes: tuple
    body: str


def scan_source(path, module_dir, source, collect_tests=True):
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
        elif token == "include" and items[i+1:i+2] == ["!"] and items[i+2] in ("(", "[", "{"):
            end = group_end(items, i+2)
            args = items[i+3:end-1]
            if args and args[1:] in ([], [","]) and re.match(r'(?:r#*)?"', args[0]):
                target = join(path.parent, literal(args[0]))
                edges.append(Reference((target,), target.parent, inherited + tuple(attrs)))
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
            tests.append(TestFunction(modules, name, inherited, tuple(attrs), digest))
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
        pending = [(path, roots[path], (), ()) for path in sorted(roots)]
        visited = set()
        while pending:
            path, directory, inherited, parents = pending.pop()
            if path not in files:
                continue
            if path in parents:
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
            yield path, inherited, tests
            for edge in edges:
                children = [child for child in edge.candidates if child in files]
                if len(children) > 1:
                    raise ValueError(f"{path}: ambiguous module {edge.directory}")
                if children:
                    pending.append((children[0], edge.directory, inherited + edge.attributes,
                                    parents + (path,)))
