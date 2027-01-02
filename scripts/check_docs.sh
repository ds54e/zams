#!/usr/bin/env bash
# Documentation gate v3. Only the optional ZAMS_BIN checks run a simulator.
set -euo pipefail
unset CDPATH
export PYTHONUTF8=1

cd "$(dirname "$0")/.."

python3 - <<'PY'
import ast
import csv
import hashlib
import json
import math
import os
import posixpath
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path
from urllib.parse import unquote, urlsplit

from scripts.workspace_lock import check_lock, external_pins, member_dirs

if sys.version_info < (3, 9):
    sys.exit("check_docs needs Python 3.9 or newer")
from scripts import check_docs_bench_sep as bench
from scripts.check_workspace_dag import CURRENT, check_lock_edges

try:
    from tomllib import loads as parse_toml
except ModuleNotFoundError:
    # Python 3.9/3.10 need only the TOML subset in our Cargo and toolchain files.
    def parse_toml(text):
        root = table = {}
        # Strip comments outside quoted strings.
        lines = map(str.strip, re.sub(r'("(?:[^"\\]|\\.)*")|#.*', r'\1', text).splitlines())
        for line in lines:
            if not line:
                continue
            if line.startswith("[["):
                table = {}
                root.setdefault(line[2:-2], []).append(table)
            elif line.startswith("["):
                table = root
                for key in line[1:-1].split("."):
                    table = table.setdefault(key, {})
            else:
                key, value = map(str.strip, line.split("=", 1))
                while value.startswith("[") and not value.endswith("]"):
                    value += next(lines)
                *parents, key = key.split(".")
                dest = table
                for name in parents:
                    dest = dest.setdefault(name, {})
                # Inline tables use bare keys. Arrays allow a trailing comma.
                if value.startswith("{"):
                    value = re.sub(r'([{,]\s*)([\w-]+)\s*=', r'\1"\2":', value)
                dest[key] = json.loads(re.sub(r",\s*]$", "]", value))
        return root

def read(path):
    return Path(path).read_text(encoding="utf-8")

def fail(msg: str) -> None:
    print(f"check_docs FAIL: {msg}", file=sys.stderr)
    sys.exit(1)

# Generate the map reference from the shared parser's section table.
schema = Path("crates/zams-cli/src/cosim/map/schema.rs").read_text()
sections = ast.literal_eval("[" + schema.split(" = &[", 1)[1].split("];", 1)[0].replace("&[", "[") + "]")
table = ["| Section | Fields |", "| --- | --- |"]
for path, fields in sections:
    table.append(f"| `{path.replace('/', '.')}` | " + ", ".join(f"`{key}`" for key in fields) + " |")
reference = "\n".join(table)
if reference not in Path("docs/cosim-checks.md").read_text():
    fail("Update the connection map reference in docs/cosim-checks.md to match\n" + reference)

# G7. Release parity and the existing dependency, workflow and source checks.
workspace = parse_toml(read("Cargo.toml"))["workspace"]
cli = parse_toml(read("crates/zams-cli/Cargo.toml"))["package"]
package_version = cli["version"]
if package_version == {"workspace": True}:
    package_version = workspace["package"]["version"]
ver = read("VERSION")
try:
    ver_tuple = bench.parse_version(ver)
except ValueError as error:
    fail(f"VERSION: {error}")
if package_version != ver:
    fail(f"Cargo version {package_version} != VERSION {ver}")

# Check Zams package pins without changing independent bridge or dependency versions.
def check_lock_versions(path, packages=None):
    if not Path(path).is_file():
        fail(f"{path}: missing required lockfile")
    if packages is None:
        packages = parse_toml(read(path))["package"]
    versions = [p["version"] for p in packages if p["name"].startswith("zams-")]
    if set(versions) != {ver}:
        fail(f"{path}: expected Zams package versions {ver}, got {versions}")
    return packages

# Keep the root dependency budget independent of the optional runner workspaces.
try:
    directories = list(member_dirs(workspace))
    if (len(directories) != len(set(directories))
            or not {Path("crates") / name for name in CURRENT}.issubset(directories)):
        fail(f"Cargo.toml: expected workspace members {sorted(CURRENT)}")
    packages = check_lock()
    check_lock_edges(packages)
except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
    fail(str(error))
root_pins = external_pins(check_lock_versions("Cargo.lock", packages))
external = sorted(pin[:2] for pin in root_pins.elements())

for path in ("tools/zams-cosim-celox/Cargo.lock", "tools/zams-cosim-runner-core/Cargo.lock",
             "tools/zams-fair-bench/Cargo.lock"):
    check_lock_versions(path)

# Each external pin may occur at most as often as it does in the root lock.
bridge_lock = Path("tests_icarus_vpi/solver_bridge/Cargo.lock")
extra = external_pins(check_lock_versions(bridge_lock)) - root_pins
if extra:
    names = sorted({pin[0] for pin in extra})
    fail(f"{bridge_lock}: unexpected external crates {names} (duplicate or mismatched Cargo.lock pin)")

bridge_manifest = bridge_lock.with_name("Cargo.toml")
for crate, dep in parse_toml(read(bridge_manifest)).get("dependencies", {}).items():
    if not isinstance(dep, dict) or "path" not in dep:
        fail(f"{bridge_manifest}: expected a path dependency for {crate}")

# Apply the benchmark policy before the stable release pins, including for RCs.
notes = f".github/release-notes/v{ver}.md"
changelog = read("CHANGELOG.md")
try:
    bench.check_release(ver_tuple, notes, read(notes), changelog)
except (OSError, ValueError) as error:
    fail(str(error))

# The SAR ADC archive stays pinned independently of the current release.
sar_version = "0.67.0"
readme = read("README.md")
if "## Benchmarks" in readme:
    fail("README.md must not include a front-page Benchmarks section")
if re.search(r"\bv\d+\.\d+\.\d+\b", readme):
    fail("README.md must stay release-invariant (no pinned release versions)")
if re.search(r"^\|", readme, re.M):
    fail("README.md must not contain front-page tables")
if "signoff" in readme.lower():
    fail("README.md must not claim signoff")
if f"zams {ver}" not in open("docs/cli.md", encoding="utf-8").read():
    fail(f"docs/cli.md missing 'zams {ver}' parity")
if "developed in the open" in readme.lower():
    fail("README.md contains banned phrase 'developed in the open'")
if "1.100+" in readme:
    fail("README.md contains unsupported '1.100+' MSRV claim")

# Check the version printed on each CI platform.
public_ci_path = ".github/workflows/public-ci.yml"
if os.path.exists(public_ci_path):
    public_ci = open(public_ci_path, encoding="utf-8").read()
    expected_ver_check = f'"zams {ver}"'
    if expected_ver_check not in public_ci:
        fail(f"{public_ci_path} must verify {expected_ver_check} in the runner job")
    for binary in ("target/debug/zams", "target/release/zams", '"$(cygpath -m "$unpack/zams.exe")"'):
        if f'scripts/archive_smoke.py --zams {binary} --expected-sha "$GITHUB_SHA"' not in public_ci:
            fail(f"{public_ci_path} must check {binary} against VERSION and the build commit")
    stale_ver_checks = [m for m in re.findall(r'"zams ([0-9]+\.[0-9]+\.[0-9]+)"', public_ci) if m != ver]
    if stale_ver_checks:
        fail(f"{public_ci_path} contains stale version checks: {stale_ver_checks}")

# The release workflow derives its tag from the workspace instead of pinning a version.
if """printf '%s' "$workspace" | cmp - VERSION""" not in read(".github/workflows/release.yml"):
    fail("release.yml must compare the workspace version to VERSION")
# Match each release pin exactly, including both examples and defaults.
pins = {
    "scripts/check_release.sh": (r"^[ \t]*version=(.*)$", [ver]),
    ".github/actions/setup-zams/action.yml": (r"v\d+\.\d+\.\d+", [f"v{ver}"] * 2),
    ".github/workflows/osdi-archive.yml": (r"^ +default: (v\S+)$", [f"v{ver}"]),
    "scripts/build_osdi_archive.py": (r'--version(?: |", default=")([^"\s]+)', [f"v{ver}"] * 2),
    "scripts/tests/test_build_osdi_archive.py": (r"v\d+\.\d+\.\d+", [f"v{ver}"] * 4),
    # The independent ISA suite is version-free; archive CLI pins live above.
    "scripts/test_build_osdi_archive.py": (r"v\d+\.\d+\.\d+", []),
    "docs/cli.md": (r"(?:tag=|zams-|releases/tag/|version: )(v\d+\.\d+\.\d+)", [f"v{ver}"] * 4),
    "docs/cosim.md": (r"(?:setup-zams@|^ +version: )(\S+)", [f"v{ver}"] * 2),
}
for path, (pattern, expected) in pins.items():
    if re.findall(pattern, read(path), re.M) != expected:
        fail(f"{path}: expected release pins {expected}")

# Match names to versions, so a version mentioned for a different crate
# cannot satisfy a notice. The runners have independent manifests and locks.
notices = read("THIRD_PARTY_NOTICES.md")
listed = re.findall(r"^- \*\*`([^`]+)` \(`([^`]+)`\)\*\*", notices, re.M)
if sorted(listed) != external:
    fail(f"THIRD_PARTY_NOTICES.md: expected Cargo.lock dependencies {external}, found {listed}")

# The workspace has no explicit rust-version yet. CI and release builds
# pin its toolchain. Celox also declares the minimum in its own package.
defaults = set(re.findall(r'\brustup default ([\d.]+)', read(public_ci_path)))
if len(defaults) != 1:
    fail(f"{public_ci_path}: expected a single workspace Rust pin, got {defaults}")
rust = defaults.pop()
if workspace["package"].get("rust-version", rust) != rust:
    fail("workspace rust-version differs from public CI")
for member in member_dirs(workspace):
    msrv = parse_toml(read(f"{member}/Cargo.toml"))["package"].get("rust-version", rust)
    if msrv not in (rust, {"workspace": True}):
        fail(f"{member}: rust-version differs from public CI")

runner_pins = {}
celox_rust = None
for manifest in sorted(Path("tools").glob("*/Cargo.toml")):
    tool = parse_toml(read(manifest))
    pkg = tool["package"]
    if pkg["version"] != ver:
        fail(f"{manifest}: expected package version {ver}")
    toolchain = manifest.with_name("rust-toolchain.toml")
    tool_rust = pkg.get("rust-version", rust)
    if toolchain.exists() and parse_toml(read(toolchain))["toolchain"]["channel"] != tool_rust:
        fail(f"{toolchain}: expected Rust {tool_rust} from {manifest}")
    if pkg["name"] == "zams-cosim-celox":
        if not toolchain.exists() or "rust-version" not in pkg:
            fail(f"{manifest}: missing Celox toolchain pin")
        celox_rust = tool_rust
    elif tool_rust != rust:
        fail(f"{manifest}: expected Rust {rust}")
    locked = parse_toml(read(manifest.with_name("Cargo.lock")))["package"]
    for crate, dep in tool.get("dependencies", {}).items():
        if isinstance(dep, dict) and "path" in dep:
            continue
        req = dep["version"] if isinstance(dep, dict) else dep
        family = crate.split("-")[0]
        versions = [p["version"] for p in locked if p["name"] == crate and "source" in p]
        if len(versions) != 1:
            fail(f"{manifest}: expected one locked version of {crate}")
        version = versions[0]
        expected = version.split(".")[0] if crate == "blake3" else "=" + version
        if req != expected or runner_pins.setdefault(family, version) != version:
            fail(f"{manifest}: {crate} {req} disagrees with lock or {family} family pin ({expected})")

if not celox_rust or set(runner_pins) != {"celox", "veryl", "blake3"}:
    fail(f"Update runner dependency notices for {runner_pins}")
celox, veryl = runner_pins["celox"], runner_pins["veryl"]
for name, version in (("Veryl", veryl), ("Celox", f"`={celox}`"), ("BLAKE3", runner_pins["blake3"])):
    if not re.search(rf"\[{name}\]\([^)]+\) {re.escape(version)}(?!\.?\d)", notices):
        fail(f"THIRD_PARTY_NOTICES.md: expected {name} {version}")
for path, phrases in {
    "THIRD_PARTY_NOTICES.md": (f"Celox companion uses Rust {celox_rust}", f"Zams workspace uses Rust {rust}"),
    "docs/cosim.md": (f"Veryl `{veryl}` metadata",
                      f"Celox `{celox}` runner uses Rust {celox_rust}",
                      f"rustup toolchain install {rust} {celox_rust}", f"Celox pins Rust {celox_rust}"),
}.items():
    body = " ".join(read(path).split())
    for phrase in phrases:
        if not re.search(rf"\b{re.escape(phrase)}(?!\.?\d)\b", body):
            fail(f"{path}: missing {phrase}")
for path in ("docs/cosim.md", ".github/workflows/release.yml", "scripts/build_linux_release.sh"):
    for version, args in re.findall(r"cargo \+(\S+) (.+)", read(path)):
        if version != (celox_rust if re.search(r"\bzams-cosim-celox\b", args) else rust):
            fail(f"{path}: wrong toolchain for cargo +{version} {args}")

# Changelog parity, descending order and stale draft markers
headings = [legacy or dated for legacy, dated in re.findall(
    r'^## (?:\[(\d+\.\d+\.\d+)\]|v?(\d+\.\d+\.\d+) \(\d{4}-\d{2}-\d{2}\)$)', changelog, re.M)]
if not headings:
    fail("CHANGELOG.md has no stable release headings")
if headings[0] != ver:
    fail(f"CHANGELOG.md top heading [{headings[0]}] != VERSION {ver}")
parsed = [tuple(int(x) for x in h.split(".")) for h in headings]
for i in range(len(parsed) - 1):
    if parsed[i] <= parsed[i + 1]:
        fail(f"CHANGELOG.md headings not strictly descending: {headings}")
REQUIRED = set("""
0.84.0 0.83.0 0.82.0 0.81.1 0.81.0 0.80.0 0.79.0 0.78.0 0.77.1 0.77.0 0.76.0 0.75.0 0.74.0 0.73.0 0.72.0 0.71.0 0.70.0 0.69.0 0.68.1 0.68.0 0.67.0 0.66.0 0.65.0 0.64.0 0.63.0 0.62.0 0.61.0 0.60.0 0.59.0 0.58.1 0.58.0 0.44.0 0.43.0 0.42.0
0.41.0 0.40.0 0.39.0 0.38.0 0.37.0 0.36.0 0.35.0 0.34.0 0.33.0 0.32.0 0.31.1 0.31.0 0.30.0 0.28.0 0.26.0 0.24.0 0.23.0 0.22.0 0.21.0 0.20.0 0.19.0 0.18.0 0.17.0 0.16.0 0.15.2 0.15.1 0.15.0 0.14.0 0.13.0 0.12.0 0.11.0 0.10.0 0.9.0 0.8.0
0.7.0 0.6.2 0.6.1 0.6.0 0.5.2 0.5.1 0.5.0 0.4.3 0.4.2 0.4.1 0.4.0 0.3.0 0.2.0
""".split())
if REQUIRED != set(headings) or len(re.findall(r"^## ", changelog, re.M)) != len(headings):
    fail(f"expected all {len(REQUIRED)} releases through {ver} and only stable CHANGELOG headings")
for banned_cl in ("v0.3.0 (draft)", "in preparation", "still report 0.2.0"):
    if banned_cl in changelog or banned_cl in readme:
        fail(f"Stale draft phrase found in README/CHANGELOG: {banned_cl!r}")

# The changelog owns history. Only future versions belong on the roadmap.
roadmap = open("docs/roadmap.md", encoding="utf-8").read()
rm_vers = [tuple(map(int, v.split("."))) for v in
           re.findall(r'^#{2,6}[ \t]+.*?\bv?(\d+\.\d+\.\d+)\b', roadmap, re.M)]
if not rm_vers or any(v <= ver_tuple for v in rm_vers):
    fail(f"docs/roadmap.md must contain only future targets after v{ver}")

# G1. Check the public tree, including newly staged guides. The development
# checkout also tracks private audits. Public exports omit the allowlist.
allowlist = Path("scripts/public_allowlist.txt")
paths = read(allowlist).splitlines() if allowlist.exists() else []
tracked = set(subprocess.check_output(
    ["git", "--literal-pathspecs", "ls-files", "-z", "--error-unmatch", "--", *paths]
).decode().split("\0")) - {""}
for rel in ("docs/cli-help.txt", "docs/benchmarks.json", notes):
    if rel not in tracked:
        fail(f"missing tracked public reference: {rel}")
if {f for f in tracked if posixpath.basename(f) == "cli-help.txt"} != {"docs/cli-help.txt"}:
    fail("docs/cli-help.txt must be the only CLI help transcript")
docs = {f: read(f) for f in sorted(tracked) if f.endswith(".md") or f == "llms.txt"}
for rel in (notes, "docs/index.md", "llms.txt"):
    if not docs.get(rel, "").startswith(f"# Zams v{ver}\n"):
        fail(f"{rel}: expected heading for Zams v{ver}")
provenance = "docs/provenance.md"
reports = {"docs/status.md", "docs/subsystems.md"}
sealed = reports | {provenance}
history_page = "docs/benchmarks-history.md"
roots = {"README.md", "docs/README.md", "docs/index.md", "llms.txt", "AGENTS.md"}
# Release notes are mirrored from GitHub and linked from the release index.
# Only exact mirrors belong outside the inventory of active guides.
mirrors = {f for f in docs if f.startswith("docs/release-notes/")}
if f"docs/release-notes/v{ver}.md" not in mirrors:
    fail(f"missing release notes in docs for v{ver}")
for path in mirrors:
    original = ".github/" + path.removeprefix("docs/")
    if docs.get(original) != docs[path]:
        fail(f"{path} must match {original}")
pages = {f for f in docs if f.startswith("docs/")} - sealed - roots - mirrors - {"docs/CHANGELOG.md"}
active = roots | pages
examples = "crates/zams-cli/examples/"
checked_docs = set(docs) - reports
# History and sealed evidence may name retired interfaces. Keep the full
# document set for link and fragment checks.
current_docs = {rel: body for rel, body in docs.items()
                if rel not in sealed and rel not in mirrors and rel != "CHANGELOG.md"
                and not rel.startswith(".github/release-notes/")}
missing = (roots | sealed | {"CHANGELOG.md", "CONTRIBUTING.md", examples + "README.md"}) - docs.keys()
if missing:
    fail(f"missing tracked documents: {sorted(missing)}")
retired_tokens = re.compile(r"--plot-out\b|-in-v\d+|ZAMS_OSDI_BATCH\b|ZAMS_MX_\w*", re.I)
old_map = re.compile(
    r"\bmaps?\s+(?:schema\s+)?(?:versions?\s*|v)[12]\b|\bv[12]\s+(?:connection |pin )?maps?\b"
    r"|\bmaps?\s+(?:accepts?|supports?|allows?)\s+(?:schema\s+)?(?:versions?\s*|v)?[12]\b"
    r"|\b(?:maps?|pins\.json)\b[^.\n]{0,80}\bschema_version[`\" :=]+[12]\b", re.I
)
for rel, txt in current_docs.items():
    try:
        bench.check_links(rel, txt)
    except ValueError as error:
        fail(str(error))
    stale = retired_tokens.search(txt)
    if stale:
        fail(f"{rel}: retired token {stale[0]!r}")
    if old_map.search(txt) or (rel in ("docs/cosim.md", "docs/cosim-checks.md")
                              and re.search(r'"schema_version"\s*:\s*[12]\b', txt)):
        fail(f"{rel}: co-simulation accepts MAP v3 and v4 only")

for rel in sorted(checked_docs):
    txt = docs[rel]
    for section in re.split(r"(?m)(?=^#{1,6} )", txt):
        if re.search(r"\bscope\s+remains\s+open\b", section, re.I):
            targets = re.findall(r"\bv?(\d+\.\d+\.\d+)\b", section)
            if not targets or any(tuple(map(int, v.split("."))) <= ver_tuple for v in targets):
                fail(f"{rel}: open scope must refer to a future release")
    for bad in (
        "XEZIM" + "WF2", "89d6" + "170c9d33", "12a4" + "8cd2",
        "dot-worker-", "P2-01", "/" + "home/", "." + "farm/",
    ):
        if bad in txt:
            fail(f"Forbidden token {bad!r} in {rel}")

# Keep the retired Zams UDN vocabulary out of public docs and crate sources.
retired_udn = re.compile(
    r'EEstruct|EEresolv|EEDriver|EE2E|zams_ee_pkg|portable_ee|ee_thv|ee_isrc|ee_host'
)
# Existing test identifiers are part of the regression baseline. Only mask
# the identifier itself, so the signature, body and comments remain checked.
stable_tests = {
    "acmi_real_pairs_and_eenet_arrays_keep_physical_boundaries",
    "acmi_eenet_array_uses_independent_island_stamps",
    "cosim_fst_preserves_wire_and_eenet_pulses_between_xwf2_samples",
    "raw_wire_and_portable_eenet_are_bit_exact_across_backends_and_checkpoints",
    "portable_scalar_eenet_matches_packed_io_real_through_partial_and_full_release",
}

def check_udn(rel: str) -> None:
    historical = False
    with open(rel, encoding="utf-8", errors="replace") as src:
        for number, line in enumerate(src, 1):
            if rel == "CHANGELOG.md" and line.startswith("## "):
                version = re.match(r'## \[(\d+)\.(\d+)\.(\d+)\]', line)
                historical = version and tuple(map(int, version.groups())) <= (0, 11, 0)
            if historical or not retired_udn.search(line):
                continue
            if rel.endswith(".rs"):
                decl = re.match(r'\s*fn (\w+)\s*\(', line)
                if decl and decl[1] in stable_tests:
                    line = line[decl.end():]
            match = retired_udn.search(line)
            if match:
                fail(f"Retired UDN name {match[0]!r} in {rel}:{number}")

# Scan C adapters as well as Rust. Only ZamsEnv owns MX configuration.
retired_mx = re.compile(
    r'ZAMS_MX_(?:AFFINE_SCHUR|AFFINE_UV|CAL_GEAR|GEAR_FAST_PI|GEAR_FUSED|'
    r'CCC_EXACT_CAPS|DORMANT_UV|FAST_PI|FLOW_DC_PATTERN|GMIN_MEMORY|'
    r'LADDER_HYST|PRED_GEAR|PROACTIVE_DAMP|SOFT_CROSSING)\b'
)
raw_mx = re.compile(r'\b(?:env\s*::\s*var(?:_os)?|getenv)\s*\(\s*r?#*"ZAMS_MX_')
# Unit tests in production files exercise retired names. Mask only the
# indented body of each test module/function, preserving source line numbers.
test_item = re.compile(
    r'^(?P<indent>[ \t]*)#\[(?:cfg\(test\)|test)\]\s*'
    r'(?:mod|fn)\s+\w+[^\n{]*\{(?:[^\n]*\}$|[ \t]*\n.*?^(?P=indent)\})', re.M | re.S
)

def check_mx(rel: str) -> None:
    if (not rel.endswith((".rs", ".c")) or rel == "crates/zams-api/src/env.rs"
            or "/tests/" in rel or rel.endswith(("/tests.rs", "_tests.rs", "_test.rs", "_tests.c", "_test.c"))):
        return
    src = open(rel, encoding="utf-8").read()
    if "ZAMS_MX_" not in src:
        return
    if rel.endswith(".rs"):
        src = test_item.sub(lambda m: "\n" * m[0].count("\n"), src)
    for pattern, reason in [(retired_mx, "removed MX override"), (raw_mx, "raw MX lookup outside ZamsEnv")]:
        match = pattern.search(src)
        if match:
            line = src.count("\n", 0, match.start()) + 1
            fail(f"{rel}:{line}: {reason}: {match[0]}")

for rel in checked_docs:
    check_udn(rel)

# Index every example guide.
ex_readme = open("crates/zams-cli/examples/README.md", encoding="utf-8").read()
for fn in sorted(os.listdir("crates/zams-cli/examples")):
    if fn.endswith(".md") and fn != "README.md":
        if fn not in ex_readme:
            fail(f"Unindexed example guide in crates/zams-cli/examples/README.md: {fn}")

# Keep the fast path independent of files compiled into Rust.
allow = set(read("scripts/docs_only_paths.txt").splitlines())
if allow - tracked or allow & sealed or (active | {"CONTRIBUTING.md", "CHANGELOG.md", examples + "README.md"}) - allow:
    fail("docs_only_paths.txt contains missing/sealed paths or omits a guide")
include = re.compile(r'\binclude(?:_str|_bytes)?!\s*\(\s*"([^"]+)"')
sources = []
schema_id = re.compile(r"\bzams\.[\w.-]+/\d+\b")
known_schemas = set()
for rel in sorted(f for f in tracked if f.startswith(("crates/", "tools/"))):
    check_mx(rel)
    if rel != "crates/zams-cli/src/cosim/ports/legacy.rs" and rel not in checked_docs:
        check_udn(rel)
    if rel.endswith((".rs", ".c")):
        src = read(rel)
        if "/src/" in rel:
            # Standalone tools publish schemas but cannot supply CLI diagnostics.
            if rel.startswith("crates/"):
                sources.append(src)
            # Protocol constants also occur inside raw JSON and #... file headers.
            if rel.endswith(".rs") and "zams." in src:
                code = re.sub(r"(?m)^\s*//.*$", "", test_item.sub("", src))
                known_schemas.update(re.findall(r'"#?(' + schema_id.pattern + r')(?=["\s\\])', code))
        for target in include.findall(src):
            resolved = posixpath.normpath(posixpath.join(posixpath.dirname(rel), target))
            if resolved in allow:
                fail(f"Rust source {rel} includes docs-only file {resolved}")

help_text = read("docs/cli-help.txt")
for rel, body in {**current_docs, "docs/cli-help.txt": help_text}.items():
    unknown = set(schema_id.findall(body)) - known_schemas
    if unknown:
        fail(f"{rel}: schema IDs absent from crate source literals: {sorted(unknown)}")

for seal, base, files in [
    ("docs/status.sha256", "docs", {"status.md", "status.json", "timings.json"}),
    ("docs/subsystems.sha256", ".", {"docs/subsystems.md", "docs/subsystems.json"}),
]:
    for line in read(seal).splitlines():
        digest, sep, name = line.partition("  ")
        if not sep or name not in files:
            fail(f"{seal}: unexpected entry {line!r}")
        files.remove(name)
        if hashlib.sha256((Path(base) / name).read_bytes()).hexdigest() != digest:
            fail(f"{seal}: checksum mismatch for {name}")
    if files:
        fail(f"{seal}: missing {files}")

def anchors(body):
    result = set(re.findall(r"""<a\b[^>]*\bid=["']([^"']+)["']""", body, re.I))
    used = set()
    for title in re.findall(r"^ {0,3}#{1,6}[ \t]+(.+)$", body, re.M):
        title = re.sub(r"<[^>]+>|\]\([^)]*\)", "", title.strip().lower())
        # GitHub retains adjacent spaces when punctuation disappears.
        base = re.sub(r"[^\w -]", "", title).replace(" ", "-")
        slug, n = base, 0
        while slug in used:
            n += 1
            slug = f"{base}-{n}"
        used.add(slug)
    return result | used

fences = re.compile(r"^ {0,3}(`{3,}|~{3,})([^\n]*)\n(.*?)^ {0,3}\1[ \t]*$", re.M | re.S)
inline = re.compile(r"(?<!`)(`+)(?!`)(.+?)(?<!`)\1(?!`)", re.S)
prose = {f: re.sub(r"<!--.*?-->", "", fences.sub("", body), flags=re.S) for f, body in docs.items()}
ids = {f: anchors(body) for f, body in prose.items()}
directories = {p.as_posix() for f in tracked for p in Path(f).parents}

def links_in(body):
    # Inline links (including nested badge images), reference definitions and HTML.
    body = inline.sub("CODE", body)
    links = re.findall(r'\]\(\s*(<[^>]+>|(?:[^\s()]|\([^()\n]*\))+)', body)
    links += re.findall(r'^ {0,3}\[[^\]]+\]:\s*(<[^>]+>|\S+)', body, re.M)
    links += re.findall(r"""<(?:a|img)\b[^>]*\b(?:href|src)=["']([^"']+)["']""", body, re.I)
    return links

for rel, body in prose.items():
    for link in links_in(body):
        url = urlsplit(link.strip("<>"))
        if url.scheme or url.netloc:
            continue
        path, fragment = unquote(url.path), unquote(url.fragment)
        dest = posixpath.normpath(posixpath.join(posixpath.dirname(rel), path)) if path else rel
        if (dest not in tracked and dest not in directories) or not Path(dest).exists():
            fail(f"{rel}: broken link {link} -> {dest}")
        if dest in directories:
            dest = posixpath.normpath(dest + "/README.md")
        if fragment and fragment not in ids.get(dest, set()):
            lines = re.fullmatch(r"L(\d+)(?:-L(\d+))?", fragment)
            if not (lines and dest in tracked and 1 <= int(lines[1]) <= int(lines[2] or lines[1])
                    <= len(Path(dest).read_bytes().splitlines())):
                fail(f"{rel}: missing #{fragment} in {dest}")
    for wf in re.findall(r'actions/workflows/([^/]+\.ya?ml)/badge\.svg', body):
        name = ".github/workflows/" + wf
        if name not in tracked or not Path(name).is_file():
            fail(f"{rel}: missing workflow for badge {wf}")
        if Path("scripts/public_allowlist.txt").exists() and name not in read("scripts/public_allowlist.txt"):
            fail(f"{rel}: badge workflow outside public allowlist")
repo_url = "https://github.com/ds54e/zams"
required_badges = {
    repo_url + "/actions/workflows/public-ci.yml/badge.svg": repo_url + "/actions/workflows/public-ci.yml",
}
badges = [(src.split("?")[0], link) for src, link in
          re.findall(r"\[!\[[^\]]*\]\(([^)]+)\)\]\(([^)]+)\)", readme)]
if len(badges) != 1 or dict(badges) != required_badges or "img.shields.io" in readme:
    fail("README.md: expected only the Public CI badge linked to its workflow")

# G2. Preserve both sides of the permanent links from the sealed evidence.
for fragment, target in (("published-evidence", "benchmarks.md#published-evidence"),
                         ("base-toolchain", "pdk.md#base-toolchain")):
    anchor = f'<a id="{fragment}"></a>'
    rows = [line for line in prose[provenance].splitlines() if anchor in inline.sub("", line)]
    if len(rows) != 1 or links_in(rows[0]) != [target]:
        fail(f"{provenance}#{fragment} must link to {target}")

# The documentation index links directly to each sibling guide in order.
groups = {
    "Guides": ("cli checks netlists sweeps analyses rf sensitivity oscillators pmic emir "
               "sta-paths reliability pdk cosim cosim-checks integrations"),
    "Reference": "contract schemas limits",
    "Project & Evidence": "benchmarks benchmarks-history verification roadmap",
}
index = prose["docs/README.md"]
indexed = set()
for title, names in groups.items():
    expected = [f"{name}.md" for name in names.split()]
    indexed.update(f"docs/{name}" for name in expected)
    section = index.partition(f"\n## {title}\n")[2].split("\n## ", 1)[0]
    linked = links_in(section)
    if linked != expected:
        fail(f"docs/README.md: {title} should link directly to {expected}, found {linked}")
if indexed != pages:
    fail(f"docs/README.md: active page inventory mismatch: {sorted(pages ^ indexed)}")
siblings = [link for link in links_in(index) if "/" not in link and link.endswith(".md")]
if len(siblings) != len(pages):
    fail("docs/README.md: link to each sibling guide exactly once")

# G3. Only indexed Markdown pages count toward the guide limit. This excludes
# sealed status/subsystems reports, timings.json, cli-help.txt and changelogs.
# The benchmark archive retains its separate history budget.
for rel, cap in {"README.md": 40, "AGENTS.md": 30, "docs/README.md": 80, provenance: 15}.items():
    if len(docs[rel].splitlines()) > cap:
        fail(f"{rel}: exceeds {cap} lines")
for rel in sorted(pages | {"docs/README.md"}):
    size = Path(rel).stat().st_size
    cap_kib = {"docs/README.md": 8, history_page: 80}.get(rel, 32)
    if size > cap_kib * 1024:
        fail(f"{rel}: {size} bytes exceeds {cap_kib} KiB")
raw_root = "https://raw.githubusercontent.com/ds54e/zams/"
for page in ("docs/checks.md",):
    urls = re.findall(re.escape(raw_root) + r"[^\s)]*", docs[page])
    if not urls or any(not url.startswith(f"{raw_root}v{ver}/") for url in urls):
        fail(f"{page} must pin raw links to the package release tag")

# G4. Parse the frozen transcript, including separate help topics.
topics = dict(re.findall(r"^=== zams (.*?) \(exit=0\) ===\n(.*?)(?=\n=== |\Z)", help_text, re.M | re.S))
# Compare command names, descriptions and ordering without building the CLI
# in the docs-only job. The CLI help test also compares the complete output.
help_rs = open("crates/zams-cli/src/help.rs", encoding="utf-8").read()
commands = help_rs.split("const COMMANDS:", 1)[1].split("];", 1)[0]
rows = re.findall(r'\(\s*"([^"]+)",\s*"([^"]+)",?\s*\)', commands)
if not rows or [f"  {name:<10} {desc}" for name, desc in rows] != [
        line for line in topics["--help"].splitlines() if re.match(r"  [a-z]", line)]:
    fail("Refresh docs/cli-help.txt from zams --help")

primary = set(re.findall(r"^  ([a-z][a-z0-9-]*) +", topics["--help"], re.M))
if primary != {name for name, _ in rows} or any(f"{cmd} --help" not in topics for cmd in primary):
    fail("incomplete primary command help")
if "zams study equiv --pvt MANIFEST.json" not in topics["study --help"]:
    fail("study --help must expose PVT equivalence")
help_header = f"# Zams v{ver} Verbatim CLI Help (Generated from release binary)\n"
if not help_text.startswith(help_header) or topics["--version"] != f"zams {ver}\n":
    fail("CLI transcript version mismatch")

# Freeze the topic inventory even in the docs-only job. A flag belonging to
# another command (or a mention in a different mode) is not sufficient.
nested = {
    "ac": "--xf --pz", "dc": "--gm-id --tf", "pss": "--pac --pnoise", "sim": "--soa",
    "mismatch": "dc ac tran stb hb", "pdk": "install build compile doctor rc check-bin inspect",
    "study": "sim mc pss corner rfic equiv branches trim sram faults", "wave": "fft four zoom",
    "why": "pex",
}
expected = {"--version", "--help", "help expert", "cosim --help map", *(cmd + " --help" for cmd in primary)}
expected.update(f"{cmd} {mode} --help" for cmd, names in nested.items() for mode in names.split())
if topics.keys() != expected or len(topics) != help_text.count("=== zams "):
    fail(f"unexpected or duplicate help topics: {sorted(topics.keys() ^ expected)}")

# Commands advertise positional modes in usage alternatives, or in the
# indented wave command table. Do not infer modes from arbitrary prose.
modes = {}
for cmd in primary:
    section = topics[cmd + " --help"]
    alternatives = re.findall(rf"^(?:Usage: | *)zams {cmd} ([a-z][a-z0-9|-]*)(?=\s|$)", section, re.M)
    modes[cmd] = {m for word in alternatives for m in word.split("|")}
modes["wave"] = set(re.findall(r"^  ([a-z][\w-]*) +(?:FILE|--)", topics["wave --help"], re.M))
for cmd, names in nested.items():
    for name in names.split():
        if not name.startswith("-") and name not in modes[cmd]:
            fail(f"{cmd} --help does not advertise {name}")

long_flag = re.compile(r"(?<![\w-])--[A-Za-z0-9][\w-]*")
flags = {name: set(long_flag.findall(body)) for name, body in topics.items()}
if not {"--align", "--ttol"} <= flags["wave --help"]:
    fail("wave --help must expose diff alignment and timing tolerance")
all_flags = set.union(*flags.values())
global_flags = flags["--help"] & {"--json", "--out", "--help"}
short_flags = set(re.findall(r"(?<![\w-])-[A-Za-z](?![\w-])", help_text))
retired = re.compile(r"\bzams\s+(?:four|fft|compile|dcmatch|gm-id|soa|rc|check-bin|tf|xf|pz|pac|pnoise|zoom|acmatch|stbmatch|hbmatch|tranmatch|pvt|wave\s+slice)(?![\w.-])")
if retired.search(help_text):
    fail("docs/cli-help.txt advertises a retired invocation")

# Only external invocations can use another program's options. A few pages
# also describe standalone options belonging to a companion tool.
cli_docs = active | {"CONTRIBUTING.md", notes} | {f for f in docs if f.startswith(examples)}
external_tool = re.compile(
    r"(?:^|[\s/|])(?:ngspice|cargo|rustup|git|curl|tar|sha256sum|celox-cosim|zams-bench(?:\.sh)?|"
    r"check_cold_start_sandbox\.py|flight_diff\.py|pdk_diff\.py|setup_osdi_toolchain\.sh|check_char\.sh|stage\.py|prepare_bsim4_ecl\.py)(?=\s)"
)
peer_flags = {
    # Historical timing records describe the options on the measured binaries.
    "docs/benchmarks-history.md": {"--step-ladder","--accuracy"},
    "docs/benchmarks.md": {"--step-ladder"},
    "docs/cosim.md": {"--split", "--standalone", "--lang", "--sv-source"},
    "docs/contract.md": {"--protocol", "--stdio", "--quantum-fs", "--multi-island"},
    examples + "characterization.md": {"--sky130", "--sg13g2"},
}
deck = re.compile(r".+\.(?:sp|spice|cir|ckt|scs|net)$", re.I)
invocation_re = re.compile(r"(?:^|[|;&(])\s*(?:\$ )?(?:(?:time|env|\w+=\S+)\s+)*"
                           r"(?:\S*/)?zams(?:\.exe)?[ \t]+([^\s|;&][^|;&]*)")
prose_invocation = re.compile(r"(?<!\S)zams[ \t]+([a-z][^|;&]*)")

def check_invocation(rel, line, args):
    if args == "help expert" and args in topics:
        return
    if re.fullmatch(r"\d+\.\d+\.\d+", args):  # literal --version output
        return
    words = args.split()
    cmd = words[0]
    options = set(long_flag.findall(args))
    allowed = flags["--help"]
    if cmd in primary:
        mode = words[1] if len(words) > 1 else ""
        positional = cmd not in ("wave", "pdk", "study", "mismatch") and (
            deck.fullmatch(mode) or mode in ("DECK", "FILE", "<deck>"))
        if mode and not mode.startswith("-") and not positional and mode not in modes[cmd]:
            fail(f"{rel}: unknown {cmd} mode {mode!r} in {line}")
        allowed = flags[cmd + " --help"] | global_flags
        topic = f"{cmd} {mode} --help"
        if topic in flags:
            # Wave modes accept recordings as well as decks. The parent
            # table documents the recording flags even for a nested topic.
            if cmd == "wave":
                allowed |= flags[topic]
            else:
                allowed = flags[topic] | global_flags | {mode}
    elif cmd in ("COMMAND", "<cmd>"):
        allowed = all_flags
    elif not (deck.fullmatch(cmd) or cmd in ("DECK", "<deck>", "--version", "--help", "-V", "-h", "-b", "--batch")):
        fail(f"{rel}: unknown command {cmd!r} in {line}")
    unknown = options - allowed
    unknown.update(set(re.findall(r"(?:^|\s)(-[A-Za-z])(?=\s|$)", args)) - short_flags)
    if unknown:
        fail(f"{rel}: unknown {cmd} flag {sorted(unknown)} in {line}")

def shell_fences(rel):
    for block in fences.finditer(docs[rel]):
        if block[2].strip().lower() in ("bash", "sh", "shell", "console", "zsh"):
            yield block

def shell_blocks(rel):
    for block in shell_fences(rel):
        yield block[3].replace("\\\n", " ")

# The packaged examples README is frozen. Verify both sides of its single
# removed option instead of treating that option as a current sim flag.
frozen_example = "zams sim --netlist divider.sp --json-out -"
current_example = "zams sim --netlist divider.sp --json"

def check_example(rel, line):
    if rel == "crates/zams-cli/examples/README.md" and frozen_example in line:
        if '("--json-out", "--json or -o FILE.json")' not in help_rs:
            fail("missing migration for the packaged divider example")
        line = line.replace(frozen_example, current_example)
    # Check shell commands even in pipelines with external tools. In prose,
    # avoid mistaking tool arguments (e.g. cargo --bin zams) for commands.
    code = line.partition(" #")[0]
    calls = invocation_re.findall(code)
    for args in calls:
        check_invocation(rel, line, args)
    if rel not in cli_docs or external_tool.search(code):
        return
    if not calls:
        for args in prose_invocation.findall(code):
            check_invocation(rel, line, args)
    unknown = set(long_flag.findall(line)) - all_flags - peer_flags.get(rel, set())
    # The latest release notes can name removed flags in prose. Actual
    # invocations still pass through check_invocation above.
    if rel == notes:
        unknown = {flag for flag in unknown if not retired_tokens.search(flag)}
    if unknown:
        fail(f"{rel}: unknown flag {sorted(unknown)} in {line}")

for rel in sorted(checked_docs):
    body = docs[rel]
    match = retired.search(body.split("## [", 1)[0] if rel == "CHANGELOG.md" else body)
    if match:
        fail(f"{rel}: retired invocation {match[0]!r}")
    # Keep checking shell examples throughout the tree. In the active guides
    # include code spans, unlabelled fences, JSON and other literal formats.
    if rel in cli_docs:
        for _, code in inline.findall(prose[rel]):
            check_example(rel, code.replace("\n", " ").strip())
        for line in inline.sub("", prose[rel]).splitlines():
            if "--" in line or "zams " in line:
                check_example(rel, line.strip())
        blocks = (block.replace("\\\n", " ") for _, _, block in fences.findall(body))
    else:
        blocks = shell_blocks(rel)
    for block in blocks:
        for line in block.splitlines():
            check_example(rel, line.strip())

# G5. Match the diagnostic column, never the commands in the fix column.
table = docs["docs/limits.md"].split("\n\n")[1].splitlines()
if table[0] != "| Error substring | Cause | Exact fix |" or len(table) <= 2:
    fail("limits.md must start with the diagnostic table")
for row in table[2:]:
    cell = row.split("|")[1].strip()
    messages = re.findall(r"`([^`]+)`", cell)
    if not messages:
        fail(f"missing verbatim error in {row}")
    for message in messages:
        if not any(message in src for src in sources):
            fail(f"error absent from crates source: {message!r}")

# G6. Check each baseline separately. Missing measurements must stay null.
data = json.loads(read("docs/benchmarks.json"))
history = docs[history_page]
b01 = data["b01"]
ng = b01["ngspice_47_klu_s"]
# The release comparison series and its baseline stay fixed until it is rerun.
measured, baseline = data["version"], data["baseline"]
if (measured, baseline) != ("0.15.2", "0.15.1") or set(ng) != {"1", "6", "12"}:
    fail("benchmark baseline/version mismatch")
if (f"| Workload | v{baseline} | v{measured} | vs v{baseline} | Runs old/new | ngspice time and speedup |" not in history.splitlines()
        or f"Zams v{measured}," not in history):
    fail("benchmark labels disagree with benchmarks.json")

def ratio(value, baseline, elapsed):
    if baseline is None or elapsed is None:
        if value is not None:
            fail("ratio without a measurement")
        return "—"
    if not (0 < elapsed < math.inf and 0 < baseline < math.inf and abs(value - baseline / elapsed) <= 0.02):
        fail(f"incorrect speedup {value} for {baseline} / {elapsed}")
    return f"{value:.2f}×"

def duration(t):
    return f"{t:.3f} s" if t >= 1 else f"{t*1000:.2f} ms"

def require_row(cells, section=history, page=None):
    row = "| " + " | ".join(cells) + " |"
    if row not in section.splitlines():
        if page is None:
            page = history_page if section in history else "docs/benchmarks.md"
        fail(f"{page} expected {row}")

def benchmark_section(page, heading):
    _, found, rest = docs[page].partition(f"\n{heading}\n")
    if not found:
        fail(f"{page}: missing section {heading}")
    return heading + "\n" + rest.split(f"\n{heading.split()[0]} ", 1)[0]

def table_rows(section):
    return [[c.strip() for c in line.replace("**", "").replace("`", "").split("|")[1:-1]]
            for line in section.splitlines() if line.startswith("|") and not line.startswith("| ---")]

# These summaries supply millisecond timings and trajectory hashes without profiles.
summary_runs = {
    "0.39.0": ("zams-20261225T175610Z-ee16bb", "bsim4_ecl_v37_compact.osdi"),
    "0.40.0": ("zams-20261225T200754Z-2392d7", "bsim4_ecl_v40_bt_simd.osdi"),
}

# The v0.34.0 tables recorded wall times and speedups to nine decimal places.
def wall_median(label, name, run, count, evidence, rounded, reference=None, summary_only=False):
    times, median = run["wall_runs_s"], run["wall_median_s"]

    def recorded(value):
        return round(value, 9) if rounded else value

    precision = ".3f" if summary_only else ".9f" if rounded else ""
    if (len(times) != count or not all(0 < t < math.inf and t == recorded(t) for t in times)
            or (summary_only and any(t != round(t, 3) for t in times))
            or median != recorded(statistics.median(times))):
        fail(f"{label} {name}: incorrect wall runs or median")
    speedup = "Reference"
    if reference is not None:
        if run["wall_speedup"] != recorded(reference / median):
            fail(f"{label} {name}: incorrect wall speedup")
        speedup = format(run["wall_speedup"], ".2f" if summary_only else precision) + "×"
    runs = ", ".join(format(t, precision) for t in times)
    row = [label, name, runs, format(median, precision), speedup]
    if summary_only:
        row.append(f"`{run['trajectory_hash']}`")
    require_row(row, evidence)
    return median

def check_edges(label, deck, codes, evidence):
    reference = deck["ngspice"]["dv_edges_ns"]
    rows = [[label, str(code), str(t)] for code, t in zip(codes, reference)]
    for run in [deck["ngspice"], *deck["runs"]]:
        times = run["dv_edges_ns"]
        if (len(times) != len(codes) or not all(0 < t < deck["duration_ns"] for t in times)
                or any(a >= b for a, b in zip(times, times[1:]))):
            fail(f"{label}: invalid v(dv) edge times")
        if run is deck["ngspice"]:
            continue
        errors = [run["edge_error_ps"]] if len(codes) == 1 else run["edge_errors_ps"]
        if len(errors) != len(codes):
            fail(f"{label}: incorrect v(dv) edge count")
        for row, t, ref, delta in zip(rows, times, reference, errors):
            # The edge times were converted to ns separately from the subtraction.
            if not math.isclose(delta, (t - ref) * 1000, rel_tol=0, abs_tol=1e-9):
                fail(f"{label} {run['preset']}: wrong edge error for code {row[1]}")
            row.extend([str(t), str(delta).replace("-", "−")])
    for row in rows:
        require_row(row, evidence)

def check_profile(label, run, evidence, version):
    legacy = version == "0.34.0"
    preset = run["preset"]
    tran, edge, rmse = run["profiled_tran_s"], run["edge_error_ps"], run["rmse_mv"]
    full = label == "Full-RC"
    single_edge = len(run["codes"]) == 1
    if (not 0 < tran < math.inf or not 0 <= rmse < math.inf
            or not re.fullmatch("[0-9a-f]{16}", run["trajectory_hash"])
            or (edge is not None) != single_edge or (single_edge and not math.isfinite(edge))):
        fail(f"{label} {preset}: invalid profile or waveform evidence")
    recovered = "—"
    if full or not legacy:
        attempts, successes = run["interior_refine_attempts"], run["interior_refine_recovered"]
        # Modal Full-RC mx has no physical interiors to refine.
        needs_refinement = full and not (version in ("0.41.0", "0.42.0", "0.67.0") and preset == "mx")
        if successes != attempts or (attempts <= 0 if needs_refinement else attempts != 0):
            fail(f"{label} {preset}: unexpected reduced-Newton recovery")
        recovered = f"{successes}/{attempts}"
        # The older Full-RC mx profile did not report these two counters.
        expected = (None, None) if legacy and preset == "mx" else (True, 0)
        if (run["reduced_newton_active"], run["condense_fallbacks"]) != expected:
            fail(f"{label} {preset}: wrong reduced-Newton profile flags")
    require_row([label + " PEX", f"`{preset}`", f"{tran:.2f} s", recovered,
                 f"`{run['trajectory_hash']}`"], evidence)
    if legacy:
        require_row([label, preset, str(tran), "—" if edge is None else f"{edge:.9f}".replace("-", "−"),
                     f"{rmse:.9f}"], evidence)
    else:
        wall = run["profiled_wall_s"]
        stages = [run["breakdown"][key] for key in
                  ("eval_s", "assembly_s", "refactor_s", "solve_s", "lte_s", "other_s")]
        if not sum(stages) <= tran <= wall < math.inf or not all(t >= 0 for t in stages):
            fail(f"{label} {preset}: invalid profile timings")
        require_row([label, preset, str(wall), str(tran), str(rmse)], evidence)
        require_row([label, preset, *map(str, stages)], evidence)

def check_aws_summary(version, label, run, previous):
    # Retain the schema without inventing edge samples or recycling profiler data.
    fields = {"preset", "threads", "wall_runs_s", "wall_median_s", "wall_speedup",
              "speedup_vs_ng8t", "codes", "max_abs_edge_ps", "dv_rmse_mv", "rmse_mv", "trajectory_hash"}
    preset = run["preset"]
    if (run.keys() != previous.keys() or {k for k, v in run.items() if v is not None} != fields
            or run["threads"] != 8):
        fail(f"{label} {preset}: unexpected summary fields or thread count")
    measurements = ("trajectory_hash", "max_abs_edge_ps", "rmse_mv")
    if version == "0.40.0":
        # Both presets retained the v0.39.0 trajectory and waveform measurements.
        expected = tuple(previous[k] for k in measurements)
    elif preset == "ax":
        expected = (previous["trajectory_hash"], round(previous["max_abs_edge_ps"], 2),
                    round(previous["rmse_mv"], 2))
    else:
        expected = {"Full-RC": ("c128a2ccc69cbea1", 237.7, 41.37),
                    "C-only": ("9c987f79afae4ba0", 258.8, 46.06)}[label]
    if tuple(run[k] for k in measurements) != expected:
        fail(f"{label} {preset}: incorrect v{version} trajectory or waveform summary")

def check_aws_run(label, run, previous, evidence, unified, version):
    preset = run["preset"]
    # Keep the harness measurements and the schema v1 fields in agreement.
    delta, error = ("edge_delta_ps", "edge_error_ps") if len(run["codes"]) == 1 else ("edge_deltas_ps", "edge_errors_ps")
    if (run["speedup_vs_ng8t"] != run["wall_speedup"] or run[delta] != run[error]
            or run["dv_rmse_mv"] != run["rmse_mv"]):
        fail(f"{label} {preset}: inconsistent AWS measurements")
    if version in summary_runs:
        check_aws_summary(version, label, run, previous)
        return
    if version == "0.41.0":
        # v0.40.0 recorded rounded errors and hashes but no individual edges.
        if (label, preset) == ("Full-RC", "mx"):
            expected = ("d11d173ea0ed933d", 247.7, 45.48)
        else:
            expected = tuple(previous[k] for k in ("trajectory_hash", "max_abs_edge_ps", "rmse_mv"))
        observed = (run["trajectory_hash"], round(run["max_abs_edge_ps"], 1 if preset == "mx" else 2),
                    round(run["rmse_mv"], 2))
        if observed != expected:
            fail(f"{label} {preset}: incorrect v{version} trajectory or waveform measurements")
    elif version == "0.67.0":
        # Post-v0.42.0 solver updates changed hashes while preserving codes, edge errors and RMSE.
        if (round(run["max_abs_edge_ps"], 2) != round(previous["max_abs_edge_ps"], 2)
                or round(run["rmse_mv"], 3) != round(previous["rmse_mv"], 3)):
            fail(f"{label} {preset}: unexpected v{version} waveform delta vs v0.42.0")
    elif previous and any(run[key] != previous[key] for key in ("trajectory_hash", "dv_edges_ns", error, "rmse_mv")):
        fail(f"{label} {preset}: expected unchanged trajectory and waveform measurements")
    if unified and (run["threads"] != 8 or len(run["edge_errors_ps"]) != 5
                    or run["edge_error_ps"] is not None
                    or run["max_abs_edge_ps"] != max(map(abs, run["edge_errors_ps"]))):
        fail(f"{label} {preset}: invalid five-conversion waveform summary")
    for fields in (("accepted", "rejected", "newton_iterations", "osdi_residual_passes",
                    "chord_solves", "sparse_refactors"),
                   ("in_c_bypass_hits", "in_c_residual_bypass_hits", "in_c_jacobian_bypass_hits",
                    "in_c_cutoff_hits", "in_c_table_hits")):
        counts = [run[key] for key in fields]
        if not all(type(n) is int and n >= 0 for n in counts):
            fail(f"{label} {preset}: invalid profile counters")
        require_row([label, preset, *map(str, counts)], evidence)
    if run["in_c_bypass_hits"] != run["in_c_residual_bypass_hits"] + run["in_c_jacobian_bypass_hits"]:
        fail(f"{label} {preset}: incorrect BSIM4 bypass total")

def check_legacy_release_benchmarks(aws, overview):
    expected = ["| Extraction | Simulator (8T) | Wall | vs ngspice | Max edge Δ / RMSE |",
                "| --- | --- | ---: | ---: | ---: |"]
    reltol = f"(`reltol={aws['reltol']}`)"
    mx = f"(`reltol ≥ {aws['mx_reltol_min']}`, {aws['mx_ticer_ghz']} GHz TICER)"
    for label, deck in (("Full-RC", aws["full_rc"]), ("C-only", aws["c_only"])):
        ng = deck["ngspice"]["wall_median_s"]
        expected.append(f"| {label} | {aws['reference']} {reltol} | {ng:.2f} s | 1.0× | reference |")
        for run in deck["runs"]:
            preset, zams = run["preset"], run["wall_median_s"]
            settings = reltol if preset == "ax" else mx
            speedup = f"{run['wall_speedup']:.1f}"
            if f"{round(ng, 2) / round(zams, 2):.1f}" != speedup:
                fail(f"{notes}: {label} {preset} speedup disagrees with displayed wall times")
            expected.append(f"| {label} | Zams `{preset}` {settings} | {zams:.2f} s | {speedup}× | "
                            f"{run['max_abs_edge_ps']:.2f} ps / {run['rmse_mv']:.3f} mV |")

    release_summary = benchmark_section(notes, f"## Benchmarks (v{sar_version} AWS EC2 `c8a.2xlarge`)")
    if "\n".join(expected) not in release_summary:
        fail(f"{notes}: expected SAR ADC table matching benchmarks.json")
    anchor = f"docs/benchmarks.md#v{sar_version.replace('.', '')}-sky130-11-bit-sar-adc"
    if f"Zams v{sar_version}" not in release_summary:
        fail(f"{notes}: label the SAR ADC measurements with Zams v{sar_version}")
    for value in (aws["cpu"], aws["architecture"], "CPU only", "8 threads", "median of 3 fresh unprofiled runs",
                  f"](../../{anchor})",
                  str(aws["full_rc"]["ngspice"]["codes"]), str(aws["c_only"]["ngspice"]["codes"]),
                  f"reltol={aws['reltol']}", f"reltol >= {aws['mx_reltol_min']}",
                  f"{aws['mx_lte']} LTE", f"{aws['mx_ticer_ghz']} GHz TICER"):
        if value not in release_summary:
            fail(f"{notes}: missing AWS benchmark value {value}")
    for row in overview[1:]:
        for value in row[-2:]:
            if value not in release_summary:
                fail(f"{notes}: missing waveform measurement {value}")

def check_aws(aws, version, previous=None):
    legacy = version == "0.34.0"
    first_unified = version == "0.37.0"
    fresh_paired = version == "0.67.0"
    summary_only = version in summary_runs
    modal = version in ("0.41.0", "0.42.0", "0.67.0")
    unified = first_unified or version == "0.38.0" or modal or summary_only
    harness = version == "0.36.0" or unified
    current = version == sar_version
    if (aws["version"] != version or aws["threads"] != {"zams": 8, "ngspice": 8}
            or aws["wall_statistic"] != "unprofiled median" or not aws["cpu_only"]
            or aws["instance"] != "c8a.2xlarge" or aws["reference"] != "ngspice-47 KLU"
            or aws["reltol"] != "1e-4"):
        fail("AWS SAR ADC release, host or timing method mismatch")
    full, cap = aws["full_rc"], aws["c_only"]
    page = "docs/benchmarks.md" if current else history_page
    if not current:
        slug = f"v{version.replace('.', '')}-sky130-11-bit-sar-adc"
        link = f"[v{version}](#{slug})"
        require_row([link, str(len(full["ngspice"]["codes"])),
                     *(f"{r['wall_median_s']:.3f} s" for deck in (full, cap) for r in deck["runs"])])
    evidence = benchmark_section(page, f"## v{version} {aws['circuit']}")
    for value in (aws["build"], f"{aws['lto']} LTO", f"{full['nodes']:,} nodes",
                  f"{full['bsim4_osdi_devices']} BSIM4 OSDI devices", f"{full['duration_ns']} ns",
                  f"--step-ladder {full['step_ladder']}", f"{cap['conversions']} conversions",
                  f"{cap['duration_ns']} ns", str(cap["ngspice"]["codes"])):
        if value not in evidence:
            fail(f"{page} missing AWS measurement condition {value}")
    if not summary_only and any(value not in evidence for value in
                                ("reduced_newton_active=true", "condense_fallbacks=0")):
        fail(f"missing reduced-Newton profile flags for v{version}")
    if previous:
        release_notes = ".github/release-notes/v0.68.0.md" if fresh_paired else f".github/release-notes/v{version}.md"
        if unified:
            if summary_only:
                source, osdi = summary_runs[version]
            else:
                source = {"0.37.0": "v0370_rc1_5conv_official", "0.38.0": "v0380_clean_5conv_official",
                          "0.41.0": "v0410_clean_5conv_official", "0.42.0": "v0420-rc",
                          "0.67.0": "v0670-w1-official"}[version]
            if fresh_paired:
                if (aws["sources"] != {"zams": source, "full_rc_ngspice": source, "c_only_ngspice": source}
                        or not re.fullmatch("[0-9a-f]{40}", aws["source_commit"] or "")
                        or not re.fullmatch("[0-9a-f]{64}", aws["zams_sha256"] or "")
                        or not re.fullmatch("[0-9a-f]{64}", aws["tarball_sha256"] or "")
                        or aws["reported_version"] != f"zams {version}"
                        or any(f"`{aws[k]}`" not in evidence for k in ("run_id", "availability_zone", "source_commit", "zams_sha256", "tarball_sha256"))):
                    fail("incorrect v0.67.0 official paired benchmark provenance")
                det = aws.get("determinism_1t_vs_8t") or {}
                expected_hashes = {
                    "full_rc_ax": full["runs"][0]["trajectory_hash"],
                    "full_rc_mx": full["runs"][1]["trajectory_hash"],
                    "c_only_ax": cap["runs"][0]["trajectory_hash"],
                    "c_only_mx": cap["runs"][1]["trajectory_hash"],
                }
                if set(det) != set(expected_hashes) or not all(
                        v["zero_ulp_match"] and v["hash_1t"] == v["hash_8t"] == expected_hashes[k]
                        for k, v in det.items()):
                    fail("v0.67.0 missing verified 1T == 8T 0-ULP determinism hashes")
            else:
                if (aws["source_commit"] is not None or aws["sources"] != {
                        "zams": source,
                        "full_rc_ngspice": "v0370_5conv_unified_ngw1" if first_unified else "aws_sar_adc_v0370",
                        "c_only_ngspice": "aws_sar_adc_v0350"}
                        or (not summary_only and "summaries do not record the CLI source commit" not in evidence)
                        or f"`{source}`" not in evidence):
                    fail("incorrect unified benchmark provenance")
        elif (not re.fullmatch("[0-9a-f]{8}", aws["source_commit"])
              or f"`{aws['source_commit']}`" not in evidence):
            fail("missing AWS release candidate source commit")
        if summary_only:
            if (aws["run_id"] != source or aws["availability_zone"] != "ap-northeast-1a"
                    or f"`{aws['availability_zone']}`" not in evidence
                    or aws["osdi"] != osdi or aws["reported_version"] is not None
                    or "remain `null`" not in evidence):
                fail(f"incorrect v{version} run summary provenance")
        elif not fresh_paired and (aws["reported_version"] != f"zams {previous['version']}"
                or f"`{aws['reported_version']}`" not in evidence):
            fail("missing AWS release candidate provenance")
        header = f"| Extraction | Preset | v{previous['version']} | v{version} | Change |"
        if header not in evidence.splitlines() or header + " ngspice-47 KLU | Speedup |" not in docs[release_notes]:
            fail(f"incorrect comparison headers for v{version}")
    if harness and (not re.fullmatch("[0-9a-f]{64}", aws["osdi_sha256"])
                    or f"`{aws['osdi_sha256']}`" not in evidence
                    or (aws["mx_reltol_min"], aws["mx_lte"], aws["mx_ticer_ghz"]) != ("2.5e-4", "liberal", 10)):
        fail("incorrect AWS OSDI digest or mx settings")
    if unified:
        digest = "b6c8034fdcd9a804f6cdee922160ab7d254ab577c93d84fe3899c44c06482846"
        if version == "0.41.0":
            if (aws["run_id"] != "zams-20261225T234533Z-07200d" or aws["availability_zone"] != "ap-northeast-1a"
                    or aws["vcpus"] != 8 or "8 vCPUs" not in evidence
                    or aws["zams_sha256"] != "1976b985be41ae5238c7be1b7bc6496eb4e1d487dcecbc731c40646a0cbb8230"
                    or any(f"`{aws[k]}`" not in evidence for k in ("run_id", "availability_zone", "zams_sha256"))):
                fail("incorrect v0.41.0 AWS candidate provenance")
        if version == "0.42.0":
            if (aws["run_id"] != "zams-20261226T051835Z-1cb6f2" or aws["availability_zone"] != "ap-northeast-1a"
                    or aws["vcpus"] != 8 or "8 vCPUs" not in evidence or aws["zams_sha256"] is not None
                    or any(f"`{aws[k]}`" not in evidence for k in ("run_id", "availability_zone"))):
                fail("incorrect v0.42.0 AWS candidate provenance")
        if version == "0.40.0" or modal:
            digest = "ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358"
            if (aws["osdi"] != "bsim4_ecl_v40_bt_simd.osdi"
                    or aws["osdi_march"] != "x86-64" or aws["osdi_runtime_dispatch"] != ["AVX2", "AVX-512"]
                    or any(v not in evidence for v in ("--march x86-64", *aws["osdi_runtime_dispatch"]))):
                fail("incorrect portable BSIM4 build or dispatch targets")
        if aws["osdi_sha256"] != digest:
            fail("incorrect unified benchmark OSDI digest")
        for deck in (full, cap):
            if (deck["conversions"], deck["duration_ns"], deck["tran"]) != (5, 976.5625, ".tran 50p 976.5625n 0 50p"):
                fail("both current SAR ADC extractions must cover five conversions over 976.5625 ns")
        conditions = ["5 conversions over 976.6 ns", full["tran"], str(full["ngspice"]["codes"])]
        if first_unified:
            conditions.extend(["200 ns (1 conversion)", "976.5625 ns (5 conversions)",
                               "without a direct release-to-release percentage"])
        elif summary_only:
            conditions.extend([osdi, "displayed two-decimal medians", "0 ULP"])
        else:
            conditions.extend([aws["osdi"] if modal else "bsim4_ecl_v37_compact.osdi",
                               "unrounded Zams medians", "0 ULP"])
        for value in conditions:
            if value not in evidence:
                fail(f"missing unified duration or comparison caveat: {value}")
        if "4 conversions" in evidence:
            fail("current SAR ADC record still says four conversions")
        if first_unified and aws["interior_refinement_reference"] != {
                "source": "v0370_5conv_unified_ngw1", "full_rc_ax_attempts": 77757, "full_rc_mx_attempts": 29107}:
            fail("incorrect earlier five-conversion refinement reference")
        refinements = [1040, 0] if fresh_paired else ([994, 0] if modal else [994, 319])
        if not summary_only and [r["interior_refine_attempts"] for r in full["runs"]] != refinements:
            fail("incorrect official five-conversion refinement counts")

    overview = [["Extraction", "Preset", "ngspice-47 KLU (8T)", "Zams (8T)", "Speedup", "Codes",
                 "Max absolute v(dv) edge error" if unified else "v(dv) edge error", "RMSE"]]
    full_codes = [947, 1097, 1243, 1383, 1512] if unified else [947]
    for label, key, count, codes in (("Full-RC", "full_rc", 3, full_codes),
                                     ("C-only", "c_only", 3 if fresh_paired else 2, [951, 1093, 1231, 1364, 1487])):
        deck = aws[key]
        if deck["ngspice"]["codes"] != codes or [r["preset"] for r in deck["runs"]] != ["ax", "mx"]:
            fail(f"{label}: incorrect reference codes or presets")
        if harness and not fresh_paired and not (first_unified and key == "full_rc"):
            # Cached references retain their provenance, not synthetic reruns.
            source = aws["sources"][key + "_ngspice"] if unified else "aws_sar_adc_v0350"
            original = data[source]
            expected = {**original[key]["ngspice"], "cached_timing": True, "wall_runs_s": []}
            if unified:
                expected["timing_source"] = source
            if deck["ngspice"] != expected:
                fail(f"{label}: cached ngspice reference differs from {source}")
            reference = deck["ngspice"]["wall_median_s"]
            row = [label, "ngspice", f"Cached from v{original['version']}", str(reference), "Reference"]
            require_row(row + (["—"] if summary_only else []), evidence)
        else:
            if unified and not fresh_paired and (deck["ngspice"]["cached_timing"] is not False
                            or deck["ngspice"]["timing_source"] != "v0370_5conv_unified_ngw1"
                            or deck["ngspice"]["wall_runs_s"] != [531.803545135, 557.2886134299999, 545.3832747959998]):
                fail("Full-RC must retain the three freshly measured five-conversion ngspice timings")
            if fresh_paired and deck["ngspice"]["cached_timing"] is not False:
                fail(f"{label}: v0.67.0 must retain freshly measured ngspice runs")
            reference = wall_median(label, "ngspice", deck["ngspice"], count, evidence, legacy)
        for i, r in enumerate(deck["runs"]):
            preset = r["preset"]
            wall = wall_median(label, preset, r, 3, evidence, legacy, reference, summary_only)
            if r["codes"] != codes:
                fail(f"{label} {preset}: incorrect ADC codes")
            if not summary_only:
                check_profile(label, r, evidence, version)
            if harness:
                prior = None if first_unified else previous[key]["runs"][i]
                check_aws_run(label, r, prior, evidence, unified, version)
            edge, rmse = r["max_abs_edge_ps"] if unified else r["edge_error_ps"], r["rmse_mv"]
            edge_digits = 1 if (summary_only or version == "0.41.0") and preset == "mx" else 2
            wall_digits = 3 if modal else 2
            ref_digits = 3 if version in ("0.42.0", "0.67.0") else 2
            rmse_digits = 3 if version in ("0.42.0", "0.67.0") or (not summary_only and preset == "ax") else 2
            overview.append([label + " PEX", preset, f"{reference:.{ref_digits}f} s", f"{wall:.{wall_digits}f} s",
                             f"{r['wall_speedup']:.2f}×", f"{codes[0]} (exact)" if len(codes) == 1 else "5/5 exact",
                             "—" if edge is None else f"{edge:.{edge_digits}f} ps".replace("-", "−"),
                             f"{rmse:.{rmse_digits}f} mV"])
            if previous and not (first_unified and key == "full_rc"):
                old = previous[key]["runs"][i]["wall_median_s"]
                # Preserve the precision used for each published comparison.
                wall_ratio = wall / old if version == "0.38.0" or modal else round(wall, 2) / round(old, 2)
                change = 100 * (wall_ratio - 1)
                comparison = [label + " PEX", f"`{preset}`", f"{old:.{wall_digits}f} s", f"{wall:.{wall_digits}f} s",
                              f"{change:+.1f}%".replace("-", "−")]
                require_row(comparison, evidence)
                require_row([*comparison, f"{reference:.{ref_digits}f} s", f"{r['wall_speedup']:.2f}×"],
                            docs[release_notes], release_notes)
        if not legacy and not summary_only:
            check_edges(label, deck, codes, evidence)

    summary = evidence.split("\n### ", 1)[0]
    if table_rows(summary) != overview:
        fail(f"{page}: expected four v{version} SAR ADC rows matching benchmarks.json")
    conditions = ["3 unprofiled runs per case (2 for C-only ngspice)"]
    if fresh_paired:
        conditions = ["median of 3 fresh unprofiled runs",
                      f"reltol >= {aws['mx_reltol_min']}", f"{aws['mx_lte']} LTE", f"{aws['mx_ticer_ghz']} GHz TICER"]
    elif harness:
        conditions = ["median of 3 unprofiled runs", "3 Full-RC runs and 2 C-only runs",
                      f"reltol >= {aws['mx_reltol_min']}", f"{aws['mx_lte']} LTE", f"{aws['mx_ticer_ghz']} GHz TICER"]
    if current and ver_tuple < bench.SEPARATION:
        check_legacy_release_benchmarks(aws, overview)
    for value in (f"Zams v{version}", aws["circuit"], aws["platform"], aws["instance"], aws["cpu"],
                  aws["architecture"], "CPU only", "8 threads", f"reltol={aws['reltol']}", *conditions):
        if value not in summary:
            fail(f"{page}: missing AWS benchmark value {value}")

# Historical records are immutable, including their original conversion labels.
for key, expected in {
    "aws_sar_adc_v0340": "a6185e19327c9e4146970a765719109a088e47f8bb9a6dd81770bd6fcc43be69",
    "aws_sar_adc_v0350": "85dab5a9697b7cc737e7601ee63bdfd901b1de9eed0f297e86b1fe593849bd62",
    "aws_sar_adc_v0360": "8ab311b23568745bc0c08d6d1e42e6808fa324baf2185d866e7254dfecfada4d",
    "aws_sar_adc_v0370": "eeb20750e5860f3274801fb13bd732461f44b8145a3ad5fcbe6a032561475a1a",
    "aws_sar_adc_v0380": "f6d6c084e7f6d8ebb23676bee85c5afba58e2d0979288521dbc8f4d0e4b30670",
    "aws_sar_adc_v0390": "332c3f4d06c9acf0bdc21f0e9c109ec978214c6488a577ec385df41f7e9ece71",
    "aws_sar_adc_v0400": "4787e911d90ecc5f36fb5d0409ca897a2d23cafbee75e3f1aefa7d4e0530f61a",
    "aws_sar_adc_v0410": "499d015f79bc3d9e6566debeefe22e0aaf536eae55faac4225782ee42a875724",
    "aws_sar_adc_v0420": "f6869c52b6832e416d32df99e2bce701851e6f51d6485a46e09aa4a3fa14cf7e",
    "aws_sar_adc": "b975cd646586b27c509625b05f0dfa908356988a936fd63966b8d1d49203b7df",
}.items():
    payload = json.dumps(data[key], sort_keys=True, separators=(",", ":")).encode()
    if hashlib.sha256(payload).hexdigest() != expected:
        fail(f"{key}: archived measurements changed")

check_aws(data["aws_sar_adc_v0340"], "0.34.0")
check_aws(data["aws_sar_adc_v0350"], "0.35.0", data["aws_sar_adc_v0340"])
check_aws(data["aws_sar_adc_v0360"], "0.36.0", data["aws_sar_adc_v0350"])
check_aws(data["aws_sar_adc_v0370"], "0.37.0", data["aws_sar_adc_v0360"])
check_aws(data["aws_sar_adc_v0380"], "0.38.0", data["aws_sar_adc_v0370"])
check_aws(data["aws_sar_adc_v0390"], "0.39.0", data["aws_sar_adc_v0380"])
check_aws(data["aws_sar_adc_v0400"], "0.40.0", data["aws_sar_adc_v0390"])
check_aws(data["aws_sar_adc_v0410"], "0.41.0", data["aws_sar_adc_v0400"])
check_aws(data["aws_sar_adc_v0420"], "0.42.0", data["aws_sar_adc_v0410"])
check_aws(data["aws_sar_adc"], sar_version, data["aws_sar_adc_v0420"])

# Preserve the historical B01 and release comparison tables in the guide.
for count, wall in ng.items():
    if f"{count}T {wall} s" not in history:
        fail(f"ngspice {count}T reference mismatch")
runs = {(r["preset"], r["threads"]): r for r in b01["runs"]}
if len(b01["runs"]) != 8 or set(runs) != {(p, n) for p in ("ax", "mx") for n in (1, 6, 12, 20)}:
    fail("incomplete B01 table")
for (preset, n), r in runs.items():
    t = r["wall_s"]
    if (t is None) != ((preset, n) == ("ax", 20)):
        fail("B01 measurement coverage changed")
    require_row([preset, f"{n}T", f"{t:.2f} s" if t else "—",
                 ratio(r["vs_1t"], ng["1"], t), ratio(r["vs_same_threads"], ng.get(str(n)), t)])

pairs = data["comparisons"]
if len({p["workload"] for p in pairs}) != 16 or len(pairs) != 16:
    fail("expected 16 distinct successful release comparisons")
for p in pairs:
    old, new = p["old_s"], p["new_s"]
    count = "/".join(map(str, p["runs_old_new"]))
    expected = "1/5" if p["workload"].startswith("Multiplier") else (
        "1/3" if re.search("204,800|10,240", p["workload"]) else "5/5")
    if count != expected:
        fail(f"bad run count for {p['workload']}")
    other = ratio(p.get("vs_ngspice"), p.get("ngspice_s"), new)
    if other != "—":
        if p["ngspice_runs"] != 3:
            fail("ngspice needs three runs")
        other = duration(p["ngspice_s"]) + " · " + other
    require_row([p["workload"], duration(old), duration(new), ratio(p["speedup"], old, new), count, other])

# The earlier post-layout results used different thread counts.
post = data["post_layout"]
mesh, adc = post["rc_mesh"], post["sar_adc"]
zt, nt = (f"{post['threads'][name]}T" for name in ("zams", "ngspice"))
base = mesh["ngspice"]
expected_rows = [[f"ngspice-47 KLU, {nt}", f"{base['wall_s']:.2f} s", f"{base['tran_s']:.2f} s", "1.00×", "1.00×", "Reference"]]
for r in mesh["runs"]:
    expected_rows.append([f"Zams {r['preset']}, {zt}", f"{r['wall_s']:.2f} s", f"{r['tran_s']:.2f} s",
                          ratio(r["wall_speedup"], base["wall_s"], r["wall_s"]),
                          ratio(r["tran_speedup"], base["tran_s"], r["tran_s"]), f"{r['rmse_mv']:.3f} mV"])
for r in adc["runs"]:
    expected_rows.append([r["reltol"], f"{r['ngspice_s']:.2f} s", f"{r['wall_s']:.2f} s", f"{r['tran_s']:.2f} s",
                          ratio(r["wall_speedup"], r["ngspice_s"], r["wall_s"]),
                          ratio(r["tran_speedup"], r["ngspice_s"], r["tran_s"])])
edge = f"{adc['edge_error_ps']:.2f} ps".replace("-", "−")
section = benchmark_section(history_page, f"### v{post['version']} post-layout transients")
if [row for row in table_rows(section) if "×" in "".join(row)] != expected_rows:
    fail(f"{history_page} post-layout rows disagree with benchmarks.json")
for value in (f"Zams v{post['version']}", post["cpu"], str(adc["code"]), edge, f"{adc['rmse_mv']} mV"):
    if value not in section:
        fail(f"{history_page} missing post-layout value {value}")

q = data["qualification"]
if (q["primitive"], q["design"], q["passed"], q["total"], q["skips"], q["ulp"]) != (450, 270, 720, 720, 0, 0):
    fail("qualification totals changed")
for value in (b01["deck"], b01["cpu"], str(b01["codes"]), f"{b01['max_code_error_lsb']} LSB",
              f"{b01['within_preset_ulp']} ULP", f"v{q['version']}", f"{q['passed']}/{q['total']}"):
    if value not in history:
        fail(f"{history_page} missing benchmark value {value}")
if data["sealed"] != {"0.6.0": "docs/status.md", "0.5.2": "docs/subsystems.md"}:
    fail("historical report version mismatch")
for version, path in data["sealed"].items():
    if path not in reports or f"v{version}" not in docs["docs/benchmarks.md"]:
        fail(f"unexpected sealed report {path}")

# G7. Style checks apply only to the active user documentation.
for rel in active | {notes}:
    bad = re.search(r"\b(?:compliant|EX44|Lane\s+A|D2-B5|Qiita|KT-5b)\b|\bin\s+`?v\d+\.\d+", docs[rel], re.I)
    if bad:
        fail(f"{rel}: forbidden prose {bad[0]!r}")
print(f"check_docs v3 G1-G7 PASS (v{ver}, {len(headings)} versions, {len(pages)} active pages, {len(docs)} documents)")

# G8. Never run a Markdown block through a shell. Extract literal input files
# and pass the selected example arguments directly to the specified binary.
if not os.environ.get("ZAMS_BIN"):
    sys.exit(0)
binary = Path(os.environ["ZAMS_BIN"]).resolve()
if not binary.is_file() or not os.access(binary, os.X_OK):
    fail(f"ZAMS_BIN is not executable: {binary}")

def run(*args, code=0, exe=binary, env=os.environ):
    r = subprocess.run([exe, *args], cwd=work, text=True, capture_output=True,
                       timeout=60, env={**env, "ZAMS_BIN": binary.as_posix()})
    if r.returncode != code:
        fail(f"{args}: expected exit {code}, got {r.returncode}\n{r.stderr}\n{r.stdout[:400]}")
    return r.stdout

def literal_files(block):
    for name, delimiter, body in re.findall(
            r"^cat > ([\w.-]+) <<'(\w+)'\n(.*?)^\2$", block, re.M | re.S):
        (work / name).write_text(body, encoding="utf-8")

def invocation(block, prefix, env=os.environ):
    matches = []
    words = prefix.split()
    for line in block.splitlines():
        if re.match(r"^(?:\./)?zams(?=[ \t]|$)", line):
            args = shlex.split(line.rstrip(), comments=True)
            if args and args[-1] == "&&":
                args = args[:-1]
            args = args[1:]
            if args[:len(words)] == words:
                matches.append(args)
    if len(matches) != 1:
        fail(f"expected one quickstart invocation for {prefix}")
    return run(*matches[0], env=env)

def near(actual, target, tolerance, label):
    if not math.isclose(float(actual), target, abs_tol=tolerance):
        fail(f"{label}: expected {target} ± {tolerance}, got {actual}")

with tempfile.TemporaryDirectory(prefix="check-docs-") as tmp:
    work = Path(tmp)
    old_example = subprocess.run([binary, *frozen_example.split()[1:]], cwd=work, text=True,
                                 capture_output=True, timeout=60)
    if (old_example.returncode != 2 or old_example.stdout or
            old_example.stderr.splitlines() != ["zams: --json-out replaced_by --json or -o FILE.json"]):
        fail("expected one replacement hint for packaged divider example")
    divider = Path("crates/zams-cli/examples/divider.sp").resolve()
    updated = current_example.replace("divider.sp", str(divider))
    if json.loads(run(*updated.split()[1:]))["schema"] != "zams.result/3":
        fail("expected result/3 from the updated divider example")
    transcript = help_header
    for topic, saved in topics.items():
        output = run(*topic.split())
        if saved != output:
            fail(f"cli-help.txt differs from zams {topic}")
        transcript += f"\n=== zams {topic} (exit=0) ===\n{output}"
    if transcript != help_text:
        fail("unexpected transcript framing")

    demo = next(shell_fences("README.md"), None)
    if not demo:
        fail("README.md: missing Quickstart shell block")
    summary = invocation(demo[3], "demo")
    if "divider_v = 1.00000000e0" not in summary:
        fail("unexpected demo divider voltage")
    near(re.search(r"rc_at_1us_v = (\S+)", summary)[1], 0.63, 0.01, "demo RC voltage")
    near(re.search(r"rc_final_v = (\S+)", summary)[1], 1.0, 0.01, "demo RC final voltage")
    rc = next(b for b in shell_blocks("docs/netlists.md") if "cat > rc.sp " in b)
    literal_files(rc)
    invocation(rc, "sim ")
    voltage = next(csv.DictReader(invocation(rc, "wave query ").splitlines()))
    crossing = next(csv.DictReader(invocation(rc, "wave find ").splitlines()))
    near(voltage["time_s"], 1e-6, 1e-15, "sample time")
    near(voltage["v(out)"], 0.63, 0.01, "RC voltage")
    near(crossing["time_s"], 0.70e-6, 0.01e-6, "RC crossing")
    if "--cross 0.5" not in rc or crossing["direction"] != "rise":
        fail("expected a rising 0.5 V crossing")
    for cmd in ("demo", "rc.sp"):
        if json.loads(run(cmd, "--json"))["schema"] != "zams.result/3":
            fail(f"unexpected {cmd} schema")

    window = ["--probe", "v(out)", "--start", "10u", "--end", "11u"]
    run("wave", "query", "out.zwf", *window, code=3)
    if run("wave", "zoom", "--wave-in", "out.zwf", *window) != "samples,min,max\n0,,\n":
        fail("expected empty zoom bounds")

    clock = next(b for b in shell_blocks("docs/cli.md") if "--clock-period " in b)
    literal_files(clock)
    invocation(clock, "sim ")
    run("sim", "clock.sp", "--probe", "v(out)", "--wave-grid", "accepted", "--wave-out", "serial.zwf")
    if (work / "clock.zwf").read_bytes() != (work / "serial.zwf").read_bytes():
        fail("clock-window samples differ from serial stepping")

    # Run the inverter without any installed models or inherited provider settings.
    cold = {k: os.environ[k] for k in ("PATH", "SystemRoot", "PATHEXT", "TEMP", "TMP") if k in os.environ}
    (work / "home").mkdir()
    cold["HOME"] = str(work / "home")
    inverter = next(b for b in shell_blocks("docs/pdk.md") if "zams sim inverter.sp " in b)
    for level in (54, 14):
        literal_files(inverter.replace("level=54", f"level={level}"))
        measures = json.loads(invocation(inverter, "sim ", cold))["runs"][0]["measurements"]
        erc = json.loads(invocation(inverter, "check --erc ", cold))
        doctor = json.loads(invocation(inverter, "why convergence ", cold))
        if (not (measures["bottom"] < 0.1 and measures["peak"] > 1.7)
                or len(erc["checks"]) != 8 or any(c["status"] != "PASS" for c in erc["checks"])
                or not doctor["summary"]["converged"]):
            fail(f"expected a switching BSIM4 level {level} inverter with clean ERC and bias")

    bus = next(b for b in shell_blocks("docs/pdk.md") if "--subckt-out " in b)
    literal_files(bus)
    export = json.loads(invocation(bus, "pdk rc "))
    cert = export["summary"]
    if (export["status"] != "PASS" or cert["ports"] != ["near", "far"] or cert["order"] != 1
            or not cert["passive"] or not cert["reciprocal"] or cert["samples"] != 101
            or not 0 <= cert["relative_bound"] <= cert["rtol"] or cert["fmax_hz"] != 20e9):
        fail("expected a certified one-state two-port model through 20 GHz")
    for name, key in (("bus.subckt", "subckt_sha256"), ("bus.s2p", "touchstone_sha256")):
        if hashlib.sha256((work / name).read_bytes()).hexdigest() != cert[key]:
            fail(f"{name}: file digest differs from the RC certificate")
    print("Clock windows, built-in BSIM4 and passive RC export PASS")

    # Use the documented manifest for PASS, then change one input at a time.
    shutil.copy(examples + "divider.sp", work)
    shutil.copy(examples + "laplace_filter.sp", work)
    divider = next(shell_blocks("docs/netlists.md"))
    invocation(divider, "dc ")
    invocation(divider, "sim ")
    edges = list(csv.DictReader(invocation(divider, "wave find ").splitlines()))
    near(edges[-1]["time_s"], 3.5e-9, 1e-12, "divider last crossing")
    analyses = next(shell_blocks("docs/analyses.md"))
    points = json.loads(invocation(analyses, "dc "))["runs"][0]["table"]["rows"]
    if points[1:3] != [[2, 1], [2, 1]]:
        fail("expected repeated DC bias points")
    ac = list(csv.DictReader(invocation(analyses, "ac ").splitlines()))
    gain = next(r["magnitude"] for r in ac if math.isclose(float(r["frequency_hz"]), 1e6))
    near(gain, 0.157, 0.001, "filter gain")

    loop = next(b for b in shell_blocks("docs/schemas.md") if "--stbtimes " in b)
    literal_files(loop)
    snapshots = json.loads(invocation(loop, "sim "))["summary"]["stbtimes"]["snapshots"]
    if len(snapshots) != 2 or any(s["status"] != "PASS" or s["stb"]["rhp_poles"] != 0 for s in snapshots):
        fail("expected two stable loop snapshots")
    for snapshot in snapshots:
        near(snapshot["stb"]["gain_margin_db"], 6.02, 0.01, "frozen gain margin")
    rfic = next(b for b in shell_blocks("docs/schemas.md") if "zams study rfic " in b)
    fixtures = Path("crates/zams-cli/tests/rfic")
    (work / fixtures).mkdir(parents=True)
    for name in ("native.json", "native.inc", "pair.sp"):
        shutil.copy(fixtures / name, work / fixtures)
    study = json.loads(invocation(rfic, "study rfic "))
    if study["status"] != "PASS" or len(study["runs"]) != 6 or len(study["checks"]) != 16:
        fail("expected all RFIC tests and limits at both corners")

    center = next(b for b in shell_blocks("docs/schemas.md") if "zams study center " in b)
    literal_files(center)
    design = json.loads(invocation(center, "study center "))["summary"]["center"]["center"]
    if design["mode"] != "deck" or not design["improved"]:
        fail("expected a verified improvement across the divider corners")
    near(design["final"][0], 1000, 1e-5, "centered resistance")
    near(design["final_worst_margin"], 0.03, 1e-9, "centered worst margin")
    near(design["improvement"], 0.16875, 1e-9, "verified margin gain")

    manifest = json.loads(re.search(r"```json\n(.*?)```", docs["docs/checks.md"], re.S)[1])
    def check_manifest(code, status):
        (work / "cases.json").write_text(json.dumps(manifest))
        output = run("check", "--manifest", "cases.json", "--json", code=code)
        report = json.loads(output)
        if (report["schema"] != "zams.result/3" or report["exit_code"] != code
                or report["status"] != (status or "ERROR")
                or (status and report["checks"][0]["status"] != status)):
            fail(f"expected {status}: {output}")
    check_manifest(0, "PASS")
    manifest["schema_version"] = 1
    check_manifest(3, None)
    manifest["schema_version"] = 2
    manifest["cases"][0]["meas"] = [{"name": "sample", "min": 2}]
    check_manifest(1, "FAIL")
    manifest["cases"][0]["meas"] = [{"name": "missing", "min": 0}]
    check_manifest(5, "INCONCLUSIVE")

    pins = {"d2a": [{"port": "p", "node": "p"}]}
    for config, code in [(pins, 3), (dict(pins, schema_version=1), 3),
                         (dict(pins, schema_version=2, auto_connect=False), 3),
                         (dict(schema_version=3, structure=dict(ports=pins)), 0)]:
        (work / "pins.json").write_text(json.dumps(config))
        run("cosim", "--ie-report", "--connect", "pins.json", code=code)

    smoke = Path("tests/pdk_qual/tier_a_manifest.json").resolve()
    results = json.loads(run("check", "--manifest", smoke, "--thread-set", "1,4", "--json"))
    if results["summary"]["total"] != 18 or not all(c["status"] == "PASS" for c in results["checks"]):
        fail("offline smoke pack failed")
    launcher = work / "zams-ngspice"
    launcher.symlink_to(binary)
    run("-b", Path("examples/xschem/transient.spice").resolve(), exe=launcher)
    if not (work / "transient.raw").stat().st_size:
        fail("missing Xschem waveform")

    # Backend and foundry dependencies remain optional for binary-only users.
    if (binary.parent / "zams-xezim").exists() or shutil.which("xezim") or (
            shutil.which("iverilog") and shutil.which("vvp")):
        block = next(shell_blocks("docs/cosim.md"))
        literal_files(block)
        values = invocation(block, "cosim ")
        near(re.search(r"v\(pad\) = (\S+)", values)[1], 1.0, 1e-9, "Norton divider")
        print("Norton divider PASS")
        amp = next(b for b in shell_blocks("docs/cosim-checks.md") if "--stbtimes " in b)
        literal_files(amp)
        measurements = json.loads(invocation(amp, "cosim "))["summary"]
        for key in ("actimes", "stbtimes"):
            points = measurements[key]["snapshots"]
            if ([p["d2a"]["trim"] for p in points] != ["0", "1"]
                    or not all(p["settled"] and p["status"] == "PASS" for p in points)):
                fail(f"expected both settled trim states for {key}")
        expected = [(100.01, 6.02, 27.14), (83.34, 12.04, 67.60)]
        for i, (mv, gain, phase) in enumerate(expected):
            rows = measurements["actimes"]["snapshots"][i]["ac"]["rows"]
            stb = measurements["stbtimes"]["snapshots"][i]["stb"]
            if len(rows) != 41 or rows[0][0] != 1e6 or stb["rhp_poles"] != 0:
                fail("expected a complete AC sweep and stable closed loop")
            near(rows[0][1] * 1e3, mv, 0.01, "co-simulation AC magnitude at 1 MHz")
            near(stb["gain_margin_db"], gain, 0.01, "co-simulation gain margin")
            near(stb["phase_margin_deg"], phase, 0.01, "co-simulation phase margin")
        print("Co-simulation AC and STB PASS")
    else:
        print("Co-simulation examples skipped (no Xezim or Icarus)")
    if os.environ.get("ZAMS_OSDI_DIR"):
        model = Path(os.environ["ZAMS_OSDI_DIR"]) / "osdi/psp103.osdi"
        if model.is_file():
            run("pdk", "inspect", "--osdi", model)
            print("PSP103 inspection PASS")
print(f"check_docs v3 G8 PASS ({len(topics)} help topics, RC {voltage['v(out)']} V, "
      f"crossing {float(crossing['time_s'])*1e6:.6f} us, STB, RFIC, centering, check exits 0/1/3/5, maps, smoke and RAW)")
PY
