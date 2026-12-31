#!/usr/bin/env python3
"""Count physical .model declarations in pinned PDK trees, without expanding includes."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re


KITS = {"SKY130": "sky130A-ext2b", "GF180MCU": "gf180mcu-models", "SG13G2": "ihp-sg13g2-local"}
SELECTORS = ("rgateMod", "rdsMod", "dioMod")
FIELD = re.compile(r"\b(level|version|rgatemod|rdsmod|diomod)\s*=\s*([^\s,)]+)", re.I)
MODEL = re.compile(r"\.model\s+\S+\s+([\w.]+)", re.I)


def declarations(text):
    # Comments between continuation lines do not terminate a SPICE card.
    card = []
    for line in text.splitlines():
        line = re.split(r"\$|;|//", line, maxsplit=1)[0].strip()
        if not line or line.startswith("*"):
            continue
        if line.startswith("+"):
            if card:
                card.append(line[1:])
            continue
        if card:
            yield " ".join(card)
        card = [line] if MODEL.match(line) else []
    if card:
        yield " ".join(card)


def dispatch(token):
    # VERSION is lexical in SPICE. The first minor digit selects the family.
    if token == "omitted":
        return "default"
    release = token.strip("\"'")
    if not re.fullmatch(r"4(?:\.[0-8](?:[0-9]*|\.[0-9]+))?", release):
        return "reject"
    return "4.8.x" if release.startswith("4.8") else "warn"


def census(root):
    manifest = (root / "ledger.json").read_bytes()
    pins = json.loads(manifest)
    model_files = {p.relative_to(root).as_posix() for p in root.rglob("*")
                   if p.suffix.lower() in {".spice", ".ngspice", ".lib"}}
    if not model_files or not model_files.issubset(pins["files"]):
        raise ValueError(f"{root}: missing or unpinned model files")
    kinds, levels, versions, routes, joint, gates = (Counter() for _ in range(6))
    selectors = {key: Counter() for key in SELECTORS}
    rejected = []
    for path, digest in pins["files"].items():
        data = (root / path).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"{root / path}: digest mismatch")
        if path not in model_files:
            continue
        # All card keywords and numeric tokens are ASCII. Some comments
        # contain single-byte micro signs, so keep a byte-preserving decode.
        for line in declarations(data.decode("latin-1")):
            kind = MODEL.match(line)[1].lower()
            kinds[kind] += 1
            fields = {key.lower(): value for key, value in FIELD.findall(line)}
            if kind in ("nmos", "pmos"):
                level = float(fields.get("level", "1"))
                levels[f"{kind} {level:g}"] += 1
                if level not in (14, 54):
                    continue
            elif kind not in ("bsim4", "bsim4va", "bsim4_ecl"):
                continue
            version = fields.get("version", "omitted")
            versions[version] += 1
            route = dispatch(version)
            routes[route] += 1
            values = []
            for key, counts in selectors.items():
                raw = fields.get(key.lower())
                value = "omitted"
                if raw is not None:
                    number = float(raw)
                    if not number.is_integer():
                        raise ValueError(f"{path}: nonintegral {key}={raw}")
                    value = str(int(number))
                counts[value] += 1
                values.append(value)
            joint[(version, *values)] += 1
            # A matching triple is necessary but insufficient for native
            # setup. Do not count unexpanded PDK expressions as qualified.
            if route == "reject":
                gates["version_rejected"] += 1
                rejected.append({"file": path, "model": line.split()[1], "version": version})
            elif all(v in ("omitted", default) for v, default in zip(values, ("0", "0", "1"))):
                gates["selector_match"] += 1
            else:
                gates["descriptor_required"] += 1
    revision = pins["commit"]
    if "COMMIT_SHA.txt" in pins["files"]:
        revision = (root / "COMMIT_SHA.txt").read_text().strip()
    return {
        "tree": root.name, "commit": revision,
        "manifest_sha256": hashlib.sha256(manifest).hexdigest(),
        "verified_files": len(pins["files"]), "model_files": len(model_files),
        "model_types": kinds, "mos_levels": levels, "bsim4_cards": sum(versions.values()),
        "raw_version": versions, "version_omitted": versions["omitted"],
        "version_dispatch": {k: routes[k] for k in ("default", "warn", "4.8.x", "reject")},
        "selector_dispatch": {k: gates[k] for k in
                              ("selector_match", "descriptor_required", "version_rejected")},
        "rejected_versions": rejected,
        "selectors": selectors,
        "joint": [dict(zip(("version", *SELECTORS, "count"), (*key, n)))
                  for key, n in sorted(joint.items())],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="directory containing the pinned PDK trees")
    args = parser.parse_args()
    print(json.dumps({kit: census(args.root / name) for kit, name in KITS.items()}, indent=2))
