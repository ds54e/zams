# SPDX-License-Identifier: Apache-2.0
"""Strict replay inputs, SPICE read closure and ngspice-only freeze receipt.

A draft has schema replay.manifest/1, corpus_class, decks, optional reserve_pool
(same records), and, for blind RC1 only, auditor_attestation containing auditor
and off_host_custody=true. Each record requires id, org, repo, fork_root,
prior_zams_exposure (boolean), path, spdx, extraction_class and command.
Paths are relative to the corpus root. license_path defaults to LICENSE.
Optional overlay is a separate file with literal, independent V/I sources.
Spectre backslash continuations must start a new assignment on the next line.
sim/dc/ac/noise require points, start, stop for one linear grid and optionally
a RAW probe name (default v(out)).
op has one point. Supplied sha256 and norm_sha256 pins must match.

Quarantine is a nonempty array of selectors with org, repo and/or norm_sha256.
Selectors also check the original fork owner and repository. Any match stops
the entire operation before publication. No source names or diagnostics from
the corpus are interpolated into contract errors.
"""

from dataclasses import dataclass
from decimal import Decimal
import hashlib
import json
import math
import os
from pathlib import Path
import re
import secrets
import shlex
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[2]
BLIND = "open_pdk_blind_rc1"
DEV = "open_pdk_dev"
# Without an explicit identifier, require a recognizable grant or version
# heading for the declared license. The BSD grants also share a common stem.
LICENSE_MARKERS = {
    "Apache-2.0": r"\bapache license,? version 2\.0\b",
    "MIT": r"\bpermission is hereby granted,? free of charge\b",
    "BSD-2-Clause": r"\bredistribution and use in source and binary forms\b",
    "BSD-3-Clause": r"\bredistribution and use in source and binary forms\b",
    "ISC": r"\bpermission to use, copy, modify, and/or distribute this software for any purpose\b",
    "CC0-1.0": r"\bcc0 1\.0 universal\b",
}
SHA = re.compile(r"[0-9a-f]{64}")


class ContractError(ValueError):
    """Only fixed, non-identifying messages may be displayed."""


def require(condition, message="invalid replay contract"):
    if not condition:
        raise ContractError(message)


def keys(obj, required, optional=()):
    require(isinstance(obj, dict) and set(required) <= obj.keys() <= set(required) | set(optional),
            "missing or unknown JSON keys")


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON key")
        result[key] = value
    return result


def loads(data):
    return json.loads(data, object_pairs_hook=unique_keys, parse_constant=reject_constant)


def reject_constant(_):
    raise ContractError("nonfinite JSON value")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def checked(path):
    path = Path(path).absolute()
    require(".." not in path.parts and not any(p.is_symlink() for p in (path, *path.parents)),
            "unsafe path")
    return path


def read_json(path):
    return loads(checked(path).read_bytes())


def output_path(path, inputs=()):
    path = checked(path)
    require("docs" not in path.parts, "output under docs is forbidden")
    require(not path.exists() or (path.is_file() and path.stat().st_mode & 0o222 and all(
        not path.samefile(p) for p in inputs if p and p.exists())), "unsafe output")
    return path


def publish(path, report, *, frozen=False):
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if frozen:
        with path.open("x", encoding="utf-8") as stream:
            stream.write(data)
        path.chmod(0o400)
    else:
        stream = tempfile.NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8",
                                             delete=False)
        try:
            try:
                stream.write(data)
            finally:
                stream.close()
            os.replace(stream.name, path)
        except BaseException:
            Path(stream.name).unlink(missing_ok=True)
            raise


def quarantine(path):
    if path is None:
        return []
    entries = read_json(path)
    require(isinstance(entries, list) and entries, "invalid quarantine")
    for entry in entries:
        keys(entry, (), {"org", "repo", "norm_sha256"})
        require(entry and all(isinstance(s, str) and re.fullmatch(r"[\w.-]+(?:/[\w.-]+)?", s)
                              for s in entry.values()),
                "invalid quarantine")
        if "org" in entry:
            require("/" not in entry["org"], "invalid quarantine")
        if "norm_sha256" in entry:
            require(SHA.fullmatch(entry["norm_sha256"]), "invalid quarantine")
    return entries


def relative(name):
    require(isinstance(name, str) and name and not re.search(r'[\\:$%\x00-\x1f]', name),
            "unsafe corpus path")
    path = Path(name)
    require(path.parts and not path.is_absolute() and ".." not in path.parts, "unsafe corpus path")
    return path


SHUNT = re.compile(r"\b(rshunt|gshunt|cshunt|gmin|gmindc|rforce)\b")
INELIGIBLE = "INELIGIBLE_SHUNT"


def logical_lines(text, *, overlay=False):
    """Keep SPICE card boundaries unambiguous when folding Spectre assignments."""
    text = text.replace("\r\n", "\n")
    # splitlines() would turn embedded whitespace such as form-feed into a
    # new card, detaching option assignments from the directive being checked.
    require(not re.search(r"[\x00-\x08\x0b-\x1f\x7f-\x9f\u2028\u2029]", text), INELIGIBLE)
    current = ""
    continued = False
    has_backslash = False

    def finish():
        # Inspect the complete card, including any subsequent '+' lines.
        # Shunt assignments must reach the options branch in scan().
        if has_backslash and SHUNT.search(current.casefold()):
            head = current.split(maxsplit=1)[0].casefold()
            spectre = (head not in ("parameters", "subckt", "include", "source")
                       and re.match(r"(?:\w+\s+)?options\b", current, re.I))
            require(head.startswith(".opt") or spectre, INELIGIBLE)
        return current

    for line in text.split("\n"):
        line = line.strip()
        # A leading '*' after a backslash can be multiplication in Spectre.
        require(not (continued and line.startswith("*")), INELIGIBLE)
        if not line or line.startswith(("*", "//", ";")):
            continue
        line = re.split(r"//|;|\s+\$(?=\s|$)", line, 1)[0].strip()
        if continued:
            # A fresh SPICE directive (including an include) must never be
            # swallowed by a title, parameter declaration or other card.
            require(re.match(r"[a-z_]\w*\s*=", line, re.I), INELIGIBLE)
            current += " " + line
        elif line.startswith("+"):
            require(current, "orphan continuation")
            current += " " + line[1:].strip()
        else:
            if current:
                yield finish()
            current = line
            has_backslash = False
        continued = current.endswith("\\")
        if continued:
            require(not overlay, "invalid overlay")
            # Disallow an escape in the middle of a token, e.g. a split key.
            require(current.endswith((" \\", "\t\\")), INELIGIBLE)
            current = current[:-1].rstrip()
            has_backslash = True
    require(not continued, INELIGIBLE)
    if current:
        yield finish()


def normalized(text):
    lines = (" ".join(line.casefold().split()) for line in logical_lines(text))
    return sha256("\n".join(re.sub(r"\s*=\s*", "=", line) for line in lines).encode())


ASSIGN = re.compile(r"\b([a-z_]\w*)\s*=\s*(.*?)(?=[,\s]+[a-z_]\w*\s*=|$)")
SCALED = r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)(meg|[tgkmunpf])?"
NUMBER = re.compile(SCALED + r"(?:s|f|ohm)?")
SCALE = dict(t=12, g=9, meg=6, k=3, m=-3, u=-6, n=-9, p=-12, f=-15)


def independent_source(line):
    """Only literal DC/AC values and numeric, inline waveforms may drive an overlay."""
    parts = line.split(maxsplit=3)
    if len(parts) != 4 or parts[0] in ("include", "if", "inline"):
        return False
    name, pos, neg, value = parts
    if not name.startswith(("v", "i")) or not all(
            re.fullmatch(r"[\w./:+\[\]-]+", token) for token in (name, pos, neg)):
        return False
    literal = SCALED + "[av]?"
    ac = rf"ac\s+{literal}(?:\s+{literal})?"
    if re.fullmatch(rf"(?:dc\s+)?{literal}(?:\s+{ac})?|{ac}", value):
        return True
    waveform = re.fullmatch(r"(pulse|sin|exp|pwl)\s*\(([^()]*)\)", value)
    if not waveform:
        return False
    args = re.split(r"[\s,]+", waveform[2].strip())
    return all(re.fullmatch(SCALED + r"(?:[avs]|hz)?", arg) for arg in args)


def check_options(lines, params):
    for line in lines:
        for token in SHUNT.finditer(line):
            name = token[1]
            value = re.match(r"(?:\s*=\s*|\s+)(\{[^}]*\}|'[^']*'|[^\s,]+)(?=\s|,|$)",
                             line[token.end():])
            require(value, INELIGIBLE)
            require(not re.match(r"\s*[-+*/^]", line[token.end()+value.end():]), INELIGIBLE)
            expr = value[1].strip("{}' ")
            seen = set()
            while expr in params:
                require(expr not in seen, INELIGIBLE)
                seen.add(expr)
                expr = params[expr].strip("{}' ")
            if name == "rshunt" and expr in ("inf", "infinity"):
                continue
            number = NUMBER.fullmatch(expr)
            require(number, INELIGIBLE)
            n = Decimal(number[1])
            if name in ("gmin", "gmindc"):
                ceiling = Decimal(1).scaleb(-12 - SCALE.get(number[2], 0))
                require(0 <= n <= ceiling, INELIGIBLE)
            else:
                require(name in ("gshunt", "cshunt") and n == 0, INELIGIBLE)


def extraction_class(text):
    """Require extraction evidence as well as actual parasitic elements."""
    header = "\n".join(s for s in text.casefold().splitlines()
                       if s.lstrip().startswith(("*", "//")))
    if re.search(r"\blvs(?:[_ -]only)?\b", header):
        return "lvs_only"
    extracted = re.search(r"\b(?:pex|dspf|extracted|parasitics?|ext2spice)\b", header)
    devices = [line.casefold().split()[0] for line in logical_lines(text)
               if len(line.split()) >= 4]

    def parasitic(kind):
        return any(d.startswith(kind) and (extracted or re.match(r"^.(?:par|pex|seg)", d))
                   for d in devices)

    if parasitic("c"):
        return "real_rc_pex" if parasitic("r") else "real_c_pex"
    return "schematic_only"


class Closure:
    """Collect exact input bytes. Follow library calls only into selected sections."""

    def __init__(self, root):
        self.root = root
        self.files = {}
        self.visiting = set()
        self.params = {}
        self.names = set()
        self.options = []
        self.extractions = set()

    def read(self, rel):
        if rel not in self.files:
            path = checked(self.root / rel)
            require(path.is_file(), INELIGIBLE)
            self.files[rel] = path.read_bytes()
        return self.files[rel].decode()

    def scan(self, rel, section=None, control=False):
        key = rel, section
        require(key not in self.visiting, INELIGIBLE)
        self.visiting.add(key)
        active = None
        found = section is None
        control = control or rel.name.casefold() == ".spiceinit"
        text = self.read(rel)
        if section is None and not control:
            self.extractions.add(extraction_class(text))
        for source in logical_lines(text):
            line = source.casefold()
            head = line.split()[0]
            if head == ".lib" and len(line.split()) == 2:
                require(active is None, INELIGIBLE)
                active = line.split()[1]
                if active == section:
                    found = True
                continue
            if head == ".endl":
                require(active is not None, INELIGIBLE)
                active = None
                continue
            if active != section:
                continue
            require("$" not in line and not re.search(r"%\w+%", line), INELIGIBLE)
            if head in (".inc", ".include", ".incl", "include", ".lib", "source"):
                parts = shlex.split(source, posix=False)
                require(len(parts) in (2, 3), INELIGIBLE)
                target = relative(parts[1].strip("\"'"))
                selected = None
                if len(parts) == 3:
                    selected = parts[2].casefold()
                    require(head == ".lib" or (head == "include" and selected.startswith("section=")),
                            INELIGIBLE)
                    selected = selected.removeprefix("section=")
                self.scan(rel.parent / target, selected, control=head == "source")
            elif head in (".param", ".params", "parameters", ".subckt", "subckt"):
                for name, value in ASSIGN.findall(line):
                    self.names.add(name)
                    if head not in (".subckt", "subckt"):
                        # Do not silently resolve an ambiguous reference using
                        # the last declaration, e.g. across subcircuit scopes.
                        previous = self.params.get(name, value)
                        self.params[name] = value if previous == value else ""
            elif head == ".control":
                control = True
            elif head == ".endc":
                control = False
            elif control or head.startswith(".opt") or re.search(r"\boptions\b", line):
                self.options.append(line)
                if control and not head.startswith(".opt"):
                    require(head in {"set", "setoption", "option", "options", "run", "quit",
                                     "op", "tran", "dc", "ac", "print"}, INELIGIBLE)
            elif head in (".shell", ".osdi", ".hdl", ".verilog", ".load", ".pre_osdi"):
                raise ContractError(INELIGIBLE)
        require(found and active is None, INELIGIBLE)
        self.visiting.remove(key)

    def overlay(self, path):
        text = self.read(path)
        ended = False
        for source in logical_lines(text, overlay=True):
            line = source.casefold()
            directive = re.match(r"\.(tran|ac|dc|op|save|probe|meas|temp|param)\b|\.end$", line)
            require(not ended and (directive or independent_source(line))
                    and not SHUNT.search(line) and "$" not in line, "invalid overlay")
            ended = line == ".end"
            if line.startswith(".param"):
                names = {k for k, _ in ASSIGN.findall(line)}
                require(names and names.isdisjoint(self.names), "overlay parameter shadow")
                self.names.update(names)
        return text


@dataclass
class Deck:
    spec: dict
    files: dict
    root: Path | None

    def stage(self, directory):
        for rel, data in self.files.items():
            path = directory / rel
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        return directory / self.spec["path"]


REQUIRED = {"id", "org", "repo", "fork_root", "path", "prior_zams_exposure",
            "extraction_class", "spdx", "command"}
PINS = {"sha256", "norm_sha256", "read_closure_sha256"}


def check_license(spdx, text):
    plain = " ".join(text.casefold().split())
    require(not re.search(r"polyform|\bgeneral public licen[cs]e\b|\b[al]?gpl(?:v?\d+)?\b",
                          plain), "license mismatch")
    declared = re.findall(r"SPDX-License-Identifier:[ \t]*([^\r\n]*)", text, re.I)
    if declared:
        require(all(s.strip() == spdx for s in declared), "license mismatch")
    else:
        require(re.search(LICENSE_MARKERS[spdx], plain), "license mismatch")
        if spdx.startswith("BSD-"):
            third_clause = "endorse or promote" in plain
            require(third_clause == (spdx == "BSD-3-Clause"), "license mismatch")


def prepare(root, record, corpus, blocked):
    keys(record, REQUIRED, PINS | {"license_path", "overlay", "points", "start", "stop", "probe"})
    spec = record.copy()
    for key in ("id", "org", "repo", "fork_root"):
        require(isinstance(spec[key], str) and re.fullmatch(r"[\w./-]+", spec[key]))
    require(type(spec["prior_zams_exposure"]) is bool and
            (corpus == DEV or not spec["prior_zams_exposure"]), "prior exposure")
    require(spec["command"] in ("op", "sim", "dc", "ac", "noise"))
    if spec["command"] == "op":
        require(not {"start", "stop", "points"} & spec.keys())
    else:
        require(type(spec.get("points")) is int and spec["points"] >= 2)
        require(all(type(spec.get(k)) in (int, float) and math.isfinite(spec[k])
                    for k in ("start", "stop")) and spec["start"] != spec["stop"])
    if "probe" in spec:
        require(isinstance(spec["probe"], str) and spec["probe"])
    closure = Closure(root)
    rel = relative(spec["path"])
    text = closure.read(rel)
    norm = normalized(text)
    fork = spec["fork_root"]
    owner, _, project = fork.partition("/")
    values = {"org": [spec["org"], owner],
              "repo": [spec["repo"], spec["org"] + "/" + spec["repo"],
                       fork, project, spec["org"] + "/" + fork],
              "norm_sha256": [norm]}
    for entry in blocked:
        require(not any(value.casefold() in map(str.casefold, values[key])
                        for key, value in entry.items()), "quarantine match")
    require(spec["spdx"] in LICENSE_MARKERS, "disallowed SPDX")
    license_file = relative(spec.get("license_path", "LICENSE"))
    require(license_file.name.startswith("LICENSE") and checked(root / license_file).is_file(),
            "missing license")
    check_license(spec["spdx"], closure.read(license_file))
    closure.scan(rel)
    measured = next(kind for kind in ("real_rc_pex", "real_c_pex", "lvs_only", "schematic_only")
                    if kind in closure.extractions)
    require(measured == spec["extraction_class"], "extraction mismatch")
    for init in sorted({Path(".spiceinit"), rel.parent / ".spiceinit"}):
        if (root / init).exists() or (root / init).is_symlink():
            closure.scan(init)
    check_options(closure.options, closure.params)
    combined = text
    if "overlay" in spec:
        overlay = closure.overlay(relative(spec["overlay"]))
        # An optional final .end belongs to the combined deck, not each half.
        end = r"(?im)^[ \t]*\.end[ \t]*(?:(?:[;$]|//).*)?$"
        endings = list(re.finditer(end, text))
        require(len(endings) <= 1, "ambiguous overlay insertion")
        offset = endings[0].start() if endings else len(text)
        combined = (text[:offset] + "\n" + re.sub(end, "", overlay) + "\n"
                    + (text[offset:] if endings else ".end\n"))
    hashes = {str(path): sha256(data) for path, data in closure.files.items()}
    for key, value in (("norm_sha256", norm), ("sha256", hashes[str(rel)]),
                       ("read_closure_sha256", digest(hashes))):
        require(key not in spec or spec[key] == value, "input hash mismatch")
        spec[key] = value
    closure.files[rel] = combined.encode()
    return Deck(spec, closure.files, root)


def environment(directory, threads=1):
    return dict(HOME=str(directory), LC_ALL="C", PATH=os.defpath,
                RAYON_NUM_THREADS=str(threads), CARGO_INCREMENTAL="0")


def precheck(ngspice, deck):
    with tempfile.TemporaryDirectory() as tmp:
        cwd = Path(tmp) / "empty"
        cwd.mkdir()
        staging = Path(tmp) / "corpus"
        netlist = deck.stage(staging)
        result = subprocess.run([ngspice, "-n", "-b", "-r", "precheck.raw", netlist],
                                cwd=cwd, env=environment(cwd), timeout=60, capture_output=True)
        raw = cwd / "precheck.raw"
        stderr = result.stderr.replace(os.fsencode(staging), b"$CORPUS")
        stderr = stderr.replace(os.fsencode(deck.root), b"$CORPUS")
        require(result.returncode == 0 and raw.is_file() and not raw.is_symlink()
                and not re.search(rb"(?im)^\s*(?:fatal|error|.*simulation.*aborted)", stderr),
                "ngspice precheck failed")
        with raw.open("rb") as stream:
            header = stream.read(4096)
        plots = {"op": b"operating point", "sim": b"transient analysis",
                 "dc": b"dc transfer characteristic", "ac": b"ac analysis",
                 "noise": b"noise spectral density curves"}
        require(b"plotname: " + plots[deck.spec["command"]] in header.lower().splitlines()
                and re.search(rb"(?im)^No\. Points:\s*[1-9]\d*", header),
                "wrong or empty ngspice plot")
        return {"id": deck.spec["id"], "exit_code": 0, "raw_sha256": file_sha256(raw),
                "stderr_sha256": sha256(stderr)}


RECEIPT = {"manifest_sha256", "reserve_pool_sha256", "precheck_log", "ngspice_sha256",
           "read_closure_sha256", "heldout_salt", "heldout_commitment_sha256"}


def manifest(data, root, blocked, *, ngspice=None, output=None):
    """A missing ngspice argument selects read-only validation, never freeze."""
    freezing = ngspice is not None
    keys(data, {"schema", "corpus_class", "decks"} | (set() if freezing else RECEIPT),
         {"auditor_attestation", "reserve_pool", "frozen"})
    require(not re.search(r'"(?:synthetic_selftest|eligible_for_rev3_claim)"', json.dumps(data)),
            "reserved replay label")
    require(data["schema"] == "replay.manifest/1" and data.get("frozen", False) is (not freezing),
            "invalid freeze state")
    corpus = data["corpus_class"]
    require(corpus in (DEV, "open_pdk_heldout", BLIND))
    if corpus == BLIND:
        att = data.get("auditor_attestation")
        keys(att, {"auditor", "off_host_custody"})
        require(att["off_host_custody"] is True and isinstance(att["auditor"], str)
                and att["auditor"].strip(), "missing off-host custody")
    else:
        require("auditor_attestation" not in data)
    root = checked(root)
    require(root.is_dir())
    result = dict(data, frozen=True)
    require(isinstance(data["decks"], list) and data["decks"], "empty corpus")
    seen = {key: set() for key in ("id", "norm_sha256", "fork_root")}
    all_decks = []
    for group in ("decks", "reserve_pool"):
        records = data.get(group, [])
        require(isinstance(records, list))
        result[group] = []
        for record in records:
            deck = prepare(root, record, corpus, blocked)
            if output:
                require(output not in (root / path for path in deck.files), "output overlaps inputs")
            for key, values in seen.items():
                value = deck.spec[key].casefold()
                require(value not in values, "duplicate deck")
                values.add(value)
            all_decks.append(deck)
            result[group].append(deck.spec)
    result["reserve_pool_sha256"] = digest(result["reserve_pool"])
    result["read_closure_sha256"] = digest([d.spec["read_closure_sha256"] for d in all_decks])
    if freezing:
        result["ngspice_sha256"] = file_sha256(ngspice)
        result["precheck_log"] = [precheck(ngspice, d) for d in all_decks]
        require(result["ngspice_sha256"] == file_sha256(ngspice))
        result["heldout_salt"] = secrets.token_hex(32)
    require(SHA.fullmatch(result["heldout_salt"]) and SHA.fullmatch(result["ngspice_sha256"]))
    require(isinstance(result["precheck_log"], list))
    for entry, deck in zip(result["precheck_log"], all_decks, strict=True):
        keys(entry, {"id", "exit_code", "raw_sha256", "stderr_sha256"})
        require(entry["id"] == deck.spec["id"] and type(entry["exit_code"]) is int and
                entry["exit_code"] == 0 and SHA.fullmatch(entry["raw_sha256"])
                and SHA.fullmatch(entry["stderr_sha256"]), "invalid ngspice receipt")
    result["heldout_commitment_sha256"] = digest([result["heldout_salt"], result["decks"],
                                                 result["reserve_pool_sha256"]])
    result.pop("manifest_sha256", None)
    result["manifest_sha256"] = digest(result)
    require(freezing or digest(result) == digest(data), "invalid freeze receipt")
    return result, all_decks[:len(data["decks"])]
