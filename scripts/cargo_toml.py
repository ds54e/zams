"""Read Cargo TOML with a small fallback for Python 3.9 and 3.10."""

import json
import re

try:
    from tomllib import loads
except ImportError:
    loads = None


# Covers the manifests and lockfiles in this workspace. Reject unsupported
# syntax instead of silently skipping a section or a dependency.
TOKEN = re.compile(r"""[ \t\r]+|#[^\n]*|\n|"(?:[^"\\\n]|\\.)*"|'[^'\n]*'|[\w-]+|[][{}.,=]""")


def cargo_subset(text):
    pos = 0
    tokens = []
    while pos < len(text):
        match = TOKEN.match(text, pos)
        if not match:
            raise ValueError(f"unsupported TOML near {text[pos:pos + 30]!r}")
        pos = match.end()
        if match[0][0] not in " \t\r#":
            tokens.append(match[0])
    tokens.extend(["\n", ""])
    i = 0

    def take(expected=None):
        nonlocal i
        item = tokens[i]
        if not item or (expected is not None and item != expected):
            raise ValueError(f"expected {expected!r}, got {item!r} in Cargo TOML")
        i += 1
        return item

    def lines():
        while tokens[i] == "\n":
            take()

    def string(item):
        if item.startswith('"'):
            return json.loads(item)
        if item.startswith("'"):
            return item[1:-1]
        return item

    def key():
        names = [string(take())]
        while tokens[i] == ".":
            take()
            names.append(string(take()))
        return names

    def assign(table):
        *parents, name = key()
        for parent in parents:
            table = table.setdefault(parent, {})
        if name in table:
            raise ValueError(f"duplicate key {name}")
        take("=")
        table[name] = value()

    def value():
        item = take()
        if item in ("[", "{"):
            result, end = ([], "]") if item == "[" else ({}, "}")
            lines()
            while tokens[i] != end:
                if item == "[":
                    result.append(value())
                else:
                    assign(result)
                lines()
                if tokens[i] != end:
                    take(",")
                    lines()
            take(end)
            return result
        if item.startswith(("'", '"')):
            return string(item)
        if item in ("true", "false") or item.isdigit():
            return json.loads(item)
        raise ValueError(f"unsupported Cargo TOML value {item!r}")

    root = table = {}
    lines()
    while tokens[i]:
        if tokens[i] == "[":
            take()
            array = tokens[i] == "["
            if array:
                take()
            *parents, name = key()
            take("]")
            table = root
            for parent in parents:
                table = table.setdefault(parent, {})
                if isinstance(table, list):
                    table = table[-1]
            if array:
                take("]")
                entries = table.setdefault(name, [])
                table = {}
                entries.append(table)
            else:
                table = table.setdefault(name, {})
        else:
            assign(table)
        take("\n")
        lines()
    return root


def read_toml(path, text=None):
    try:
        return (loads or cargo_subset)(path.read_text(encoding="utf-8") if text is None else text)
    except (ValueError, TypeError, AttributeError, IndexError) as error:
        raise ValueError(f"{path}: {error}") from error
