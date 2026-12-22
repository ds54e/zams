#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent IEEE 1481 distributed RC reader. Values use the typical corner.

Nodes include ground when referenced. Pins are distinct port and instance
endpoints. Each net counts its own CAP records, including mutual capacitance
in full. The file graph and SPICE include count mirrored couplings once,
preserving parallel multiplicity. Totals are measured from branches, with the
declared D_NET capacitance reported separately. Names are SPICE case folded.
"""

import argparse
from collections import Counter
from dataclasses import dataclass, field
import json
import math
from pathlib import Path
import re
import sys


UNITS = {
    "*T_UNIT": {"S": 1, "NS": 1e-9, "PS": 1e-12, "FS": 1e-15},
    "*C_UNIT": {"F": 1, "NF": 1e-9, "PF": 1e-12, "FF": 1e-15},
    "*R_UNIT": {"OHM": 1, "KOHM": 1e3, "MOHM": 1e-3},
    "*L_UNIT": {"H": 1, "MH": 1e-3, "UH": 1e-6, "NH": 1e-9,
                "PH": 1e-12, "HENRY": 1, "MHENRY": 1e-3, "UHENRY": 1e-6},
}
NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
RC_VALUE = re.compile(rf"{NUMBER.pattern}(?::{NUMBER.pattern}:{NUMBER.pattern})?")
REFERENCE = re.compile(r"\*\d+")
NUMERIC_COMMENT = re.compile(r"/\*\d[^/\n]*?\*/")
PORT_ATTRIBUTES = {"*C": 2, "*L": 1, "*D": 1, "*S": 2}


def value(text, scale):
    parts = text.split(":")
    if len(parts) not in (1, 3) or not all(map(NUMBER.fullmatch, parts)):
        raise ValueError(f"invalid value {text}")
    numbers = [float(p) * scale for p in parts]
    if any(v < 0 or not math.isfinite(v) for v in numbers):
        raise ValueError(f"out of range {text}")
    return numbers[len(parts) // 2]


def tokens(source):
    """Keep physical line numbers for ambiguous numeric CAP endpoints."""
    i, line = 0, 1
    while i < len(source):
        if source[i].isspace():
            line += source[i] == "\n"
            i += 1
        elif source.startswith("//", i):
            i = source.find("\n", i)
            if i < 0:
                return
        elif source.startswith("/*", i):
            end = source.find("*/", i + 2)
            if end < 0:
                raise ValueError(f"unterminated comment at line {line}")
            line += source.count("\n", i, end)
            i = end + 2
        else:
            start, first, quoted = i, line, False
            while i < len(source):
                ch = source[i]
                if ch == "\\":
                    i += 2
                    if i > len(source):
                        raise ValueError("dangling escape")
                    continue
                if ch == '"':
                    quoted = not quoted
                if not quoted:
                    if ch.isspace() or source.startswith("//", i):
                        break
                    # A hierarchy can contain adjacent mapped names *1/*2.
                    if source.startswith("/*", i):
                        if not REFERENCE.match(source, i + 1) or NUMERIC_COMMENT.match(source, i):
                            break
                line += ch == "\n"
                i += 1
            if quoted:
                raise ValueError(f"unterminated quote at line {first}")
            yield source[start:i], first


def sections(source):
    key, args = None, []
    stream = tokens(source)
    for word, line in stream:
        # A port attribute can be followed by another bare port name.
        if key == "*PORTS" and word.upper() in PORT_ATTRIBUTES:
            for _ in range(PORT_ATTRIBUTES[word.upper()]):
                if next(stream, None) is None:
                    raise ValueError(f"incomplete port attribute at line {line}")
            continue
        if re.match(r"\*[A-Za-z_]", word):
            if key:
                yield key, args
            key, args = word.upper(), []
        elif not key:
            raise ValueError(f"expected a keyword at line {line}")
        else:
            args.append((word, line))
    if key:
        yield key, args


@dataclass
class Graph:
    pins: set = field(default_factory=set)
    resistors: list = field(default_factory=list)
    grounded: list = field(default_factory=list)
    mutual: Counter = field(default_factory=Counter)

    def edges(self):
        for a, b, x in self.resistors:
            yield "R", a, b, x
        for a, b, x in self.grounded:
            yield "C", a, b, x
        for a, b, x in self.mutual.elements():
            yield "C", a, b, x

    def summary(self):
        nodes = self.pins.union(node for _, a, b, _ in self.edges() for node in (a, b))
        return dict(node_count=len(nodes), res_count=len(self.resistors),
                    grounded_cap_count=len(self.grounded),
                    coupling_cap_count=sum(self.mutual.values()),
                    pin_count=len(self.pins), pins=sorted(self.pins),
                    total_c_farads=math.fsum(x for k, _, _, x in self.edges() if k == "C"),
                    total_r_ohms=math.fsum(x for _, _, x in self.resistors))


class Spef:
    def __init__(self):
        self.divider, self.delimiter, self.bus = "/", ":", "[]"
        self.names = {}
        self.units = {}
        self.graph = Graph()
        self.nets = {}

    def name(self, text):
        # Split only on unescaped separators. Keep literal bus subscripts
        # attached to mapped identifiers and never rescan substituted text.
        separators = re.escape(self.divider + self.delimiter)
        parts = re.split(rf"(?<!\\)([{separators}])", text)
        for i in range(0, len(parts), 2):
            part = parts[i]
            ref = REFERENCE.match(part)
            if ref:
                suffix = part[ref.end():]
                if suffix and suffix[0] not in self.bus + "\\":
                    raise ValueError(f"invalid mapped identifier {part}")
                parts[i] = self.names[ref[0]] + re.sub(r"\\(.)", r"\1", suffix)
            else:
                parts[i] = re.sub(r"\\(.)", r"\1", part)
        return "".join(parts).lower()

    def node(self, text):
        name = self.name(text)
        return "0" if name == "gnd" else name

    def branches(self, net, key, args):
        resistor = key == "*RES"
        scale = self.units["*R_UNIT" if resistor else "*C_UNIT"]
        i = 0
        while i < len(args):
            index, line = args[i]
            if not index.isdigit() or i + 2 >= len(args):
                raise ValueError(f"invalid {key} at line {line}")
            a = self.node(args[i + 1][0])
            third, end = args[i + 2]
            # A bare integer can be either a node or a grounded value.
            # Prefer a complete physical record when both are possible.
            pair = resistor or not RC_VALUE.fullmatch(third)
            if not pair and i + 3 < len(args):
                fourth, following = args[i + 3]
                pair = not fourth.isdigit() or i + 4 == len(args) or (
                    following == end and args[i + 4][0].isdigit()
                )
            b = self.node(third) if pair else "0"
            i += 4 if pair else 3
            x = value(args[i - 1][0], scale)
            edge = (*sorted((a, b)), x)
            if resistor:
                net.resistors.append(edge)
            elif "0" in (a, b):
                net.grounded.append(edge)
            else:
                net.mutual[edge] += 1

    def read(self, source):
        net = None
        for key, args in sections(source):
            words = [word for word, _ in args]
            if key in UNITS:
                multiplier, unit = words
                scale = value(multiplier, UNITS[key][unit.upper()])
                if key in self.units or not scale:
                    raise ValueError(f"invalid {key}")
                self.units[key] = scale
            elif key in ("*DIVIDER", "*DELIMITER", "*BUS_DELIMITER"):
                sep = "".join(words)
                if len(sep) not in ((1, 2) if key == "*BUS_DELIMITER" else (1,)):
                    raise ValueError(f"invalid {key}")
                if key == "*DIVIDER":
                    self.divider = sep
                elif key == "*DELIMITER":
                    self.delimiter = sep
                else:
                    self.bus = sep
            elif key == "*NAME_MAP":
                for i in range(0, len(words), 2):
                    ref = words[i]
                    if not REFERENCE.fullmatch(ref) or ref in self.names:
                        raise ValueError(f"invalid map entry {ref}")
                    self.names[ref] = self.name(words[i + 1])
            elif key == "*PORTS":
                for i in range(0, len(words), 2):
                    if words[i + 1].upper() not in ("I", "O", "B"):
                        raise ValueError("invalid port direction")
                    self.graph.pins.add(self.node(words[i]))
            elif key == "*D_NET":
                owner = self.name(words[0])
                if net is not None or owner in self.nets:
                    raise ValueError(f"nested or repeated net {owner}")
                declared = value(words[1], self.units.get("*C_UNIT", 1))
                net = Graph()
            elif key in ("*P", "*I"):
                if net is None or words[1].upper() not in ("I", "O", "B"):
                    raise ValueError(f"invalid connection {words}")
                net.pins.add(self.node(words[0]))
            elif key in ("*RES", "*CAP"):
                if net is None:
                    raise ValueError(f"orphan {key}")
                self.branches(net, key, args)
            elif key == "*END":
                if net is None:
                    raise ValueError("orphan *END")
                self.nets[owner] = dict(net.summary(), declared_c_farads=declared)
                self.graph.pins.update(net.pins)
                self.graph.resistors.extend(net.resistors)
                self.graph.grounded.extend(net.grounded)
                # Maximum multiplicity across owners, visiting only this net.
                for edge, count in net.mutual.items():
                    self.graph.mutual[edge] = max(count, self.graph.mutual[edge])
                net = None
            elif key not in ("*SPEF", "*DESIGN", "*DATE", "*VENDOR", "*PROGRAM",
                             "*VERSION", "*DESIGN_FLOW", "*POWER_NETS", "*GROUND_NETS",
                             "*CONN", "*C", "*L", "*D", "*S", "*N", "*V"):
                raise ValueError(f"unsupported section {key}")
        if net is not None or not self.nets:
            raise ValueError("expected complete *D_NET sections")

    def emit(self, spice):
        if spice:
            print("* Flat SPEF RC include (SI units)")
            for i, (kind, a, b, x) in enumerate(sorted(self.graph.edges()), 1):
                if any(c.isspace() for c in a + b):
                    raise ValueError("SPICE node contains whitespace")
                print(f"{kind}spef{i} {a} {b} {x:.17g}")
        else:
            report = dict(self.graph.summary(), net_count=len(self.nets), nets=self.nets)
            print(json.dumps(report, sort_keys=True, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spef", type=Path)
    parser.add_argument("--emit-spice", action="store_true", help="write a flat include to stdout")
    args = parser.parse_args()
    reader = Spef()
    try:
        reader.read(args.spef.read_text(encoding="utf-8"))
        reader.emit(args.emit_spice)
    except (ValueError, KeyError, IndexError, OSError) as exc:
        sys.exit(f"{args.spef}: {exc}")


if __name__ == "__main__":
    main()
