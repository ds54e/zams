"""Offline benchmark rules shared by the documentation gate and its tests."""

import re
from urllib.parse import unquote


SEPARATION = (0, 77, 0)
POINTER = "Benchmarks: public cross-simulator benchmarks live in oss-spice-bench; see docs/benchmarks.md."

# Validate the whole SemVer, including nonempty suffix components. A release
# candidate follows the same benchmark policy as its eventual stable release.
_COMPONENT = r"(0|[1-9][0-9]*)"
_SUFFIX = r"[0-9A-Za-z-]+(?:\.[0-9A-Za-z-]+)*"
_VERSION = re.compile(rf"{_COMPONENT}\.{_COMPONENT}\.{_COMPONENT}(?:-({_SUFFIX}))?(?:\+{_SUFFIX})?")


def parse_version(version: str) -> tuple[int, int, int]:
    match = _VERSION.fullmatch(version)
    if not match or any(part.isdigit() and part.startswith("0") and len(part) > 1
                        for part in (match[4] or "").split(".")):
        raise ValueError(f"invalid semantic version {version!r}")
    return int(match[1]), int(match[2]), int(match[3])


def check_links(path: str, text: str) -> None:
    if re.search(r"\boss-spice-bench/+(?:tree|blob|releases)\b", unquote(text), re.I):
        raise ValueError(f"{path}: link only to the oss-spice-bench repository root")


_LEGACY = re.compile(r"##\s+Benchmarks\s*\(v0\.67\.0|\bNo\s+v\d+\.\d+\.\d+\S*\s+benchmark was run\b", re.I)
_GATE = r"F\d+(?:[- ](?:(?:performance|speedup) )?(?:threshold|gate|target))?"
_PASS = r"(?:met|meets?|pass(?:ed|es)?|clear(?:ed|s)?|exceed(?:ed|s)?)"
_GATE_PASS = re.compile(rf"\b(?:{_PASS} (?:the )?{_GATE}|{_GATE}:? (?:(?:was|is) )?{_PASS})\b", re.I)

_SPEED_CHANGE = r"faster|as fast|quicker|slower|speed[- ]?ups?|slow[- ]?downs?"
_RESOURCE = r"wall(?:[- ]?(?:time|clock))?|RSS|memory|RAM|run[- ]?time|elapsed|throughput|latency|performance|speed"
_PERFORMANCE = re.compile(rf"\b(?:{_SPEED_CHANGE}|{_RESOURCE})\b", re.I)
# Simulation time can also describe a circuit interval, so only gate ratios and percentages.
_COMPUTE_TIME = re.compile(r"\b(?:solver?|simulation|CPU|execution) time\b", re.I)
_COMPETITOR = re.compile(
    r"\b(?:ngspice|xyce|ltspice|hspice|pspice|qspice|spectre|qucs|competitors?|other simulators?)\b", re.I)
_COMPARISON = re.compile(
    rf"\b(?:{_SPEED_CHANGE}|outperform(?:s|ed)?|beats?|wins?|"
    rf"(?:less|more|lower|higher|better) (?:peak )?(?:{_RESOURCE}))\b", re.I)

_NUMBER = r"(?<![\w.])(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?"
# A multiplier ends at x or ×. Dimensions such as 11×11 and 2 x 2 do not.
_MULTIPLIER = re.compile(rf"{_NUMBER}\s*(?:[x×](?!\w|\s*\d)|times\b|:\s*\d+\b)", re.I)
_PERCENT = re.compile(rf"{_NUMBER}\s*(?:%|percent\b)", re.I)
# Unit case matters in a circuit description (S = siemens, s = seconds).
_MEMORY = re.compile(rf"{_NUMBER}\s*(?:[kKMGT]i?B|(?i:(?:kilo|mega|giga|kibi|mebi|gibi)bytes?))\b")
_TIME = re.compile(rf"{_NUMBER}\s*(?:ms|s|msec|secs?|milliseconds?|seconds?|m\d+s)\b")
# Short times and byte counts also appear as circuit and file format details.
_SCOPED_UNITS = re.compile(rf"{_NUMBER}\s*(?:[uµμnp]s|minutes?|min|hours?|B|bytes?)\b")
# A hold interval describes simulated time. Exempt only the duration attached
# to the hold, and only outside performance prose. Keep other times visible.
_HOLD = re.compile(
    rf"{_TIME.pattern}(?i:[ -](?:charge[ -])?hold\b)|"
    rf"(?i:\bhold(?:[ -](?:canary|time|interval|duration))?(?: (?:of|for|is|lasts|runs for))?[:=]? ){_TIME.pattern}")


def _check_claims(path: str, text: str) -> None:
    check_links(path, text)
    # Keep soft-wrapped comparisons together without coupling unrelated
    # sentences, list items or paragraphs to a nearby performance word.
    for part in re.split(r"(?<=[.!?;])\s+|\n\s*\n|\n(?=[ \t]*(?:[-+*] |#))", text):
        clause = " ".join(part.replace("`", "").replace("*", "").split())
        perf = _PERFORMANCE.search(clause)
        multiplier = _MULTIPLIER.search(clause)
        if _LEGACY.search(clause):
            reason = "legacy AWS benchmark text"
        elif _GATE_PASS.search(clause):
            reason = "benchmark gate result"
        elif _COMPETITOR.search(clause) and (_COMPARISON.search(clause) or multiplier):
            reason = "competitor performance comparison"
        elif (perf or _COMPUTE_TIME.search(clause)) and (multiplier or _PERCENT.search(clause)):
            reason = "performance ratio or percentage"
        elif _MEMORY.search(clause):
            reason = "absolute memory measurement"
        elif perf and _SCOPED_UNITS.search(clause):
            reason = "absolute performance measurement"
        elif _TIME.search(clause if perf else _HOLD.sub("", clause)):
            reason = "absolute time measurement"
        else:
            continue
        raise ValueError(f"{path}: {reason}: {clause[:160]}")


def check_release(ver_tuple: tuple[int, int, int], path: str, note: str, changelog: str) -> None:
    """Check the current note and each post-separation changelog section."""
    if ver_tuple < SEPARATION:
        check_links(path, note)
        return
    if note.splitlines().count(POINTER) != 1 or note.count(POINTER) != 1:
        raise ValueError(f"{path}: expected exactly one literal line: {POINTER}")
    _check_claims(path, note)
    # The changelog uses [X.Y.Z], vX.Y.Z and X.Y.Z headings. Split only at
    # release headings, so a nested benchmark heading stays in its release.
    sections = re.split(r"(?m)^## \[?v?(\d+\.\d+\.\d+[-+\w.]*)(?=\]|\s|$)", changelog)
    for version, body in zip(sections[1::2], sections[2::2]):
        if parse_version(version) >= SEPARATION:
            _check_claims(f"CHANGELOG.md v{version}", body)
