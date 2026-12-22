#!/usr/bin/env bash
# Automated documentation parity and seal verification gate for Zams.
set -euo pipefail
unset CDPATH

cd "$(dirname "$0")/.."

python3 - <<'PY'
import json, os, re, subprocess, sys

def fail(msg: str) -> None:
    print(f"check_docs FAIL: {msg}", file=sys.stderr)
    sys.exit(1)

def heading_slug(text: str) -> str:
    s = re.sub(r'<[^>]+>', '', text).strip().lower()
    s = re.sub(r'[^\w\s-]', '', s)
    s = re.sub(r'\s+', '-', s)
    return s

def extract_anchors(md_text: str) -> set[str]:
    anchors = set()
    counts: dict[str, int] = {}
    for line in md_text.splitlines():
        m = re.match(r'^#{1,6}\s+(.+?)\s*$', line)
        if m:
            base = heading_slug(m.group(1))
            n = counts.get(base, 0)
            counts[base] = n + 1
            anchors.add(base if n == 0 else f"{base}-{n}")
    for m in re.finditer(r'\bid="([^"]+)"', md_text):
        anchors.add(m.group(1))
    return anchors

# 1. Workspace version from crates/zams-cli/Cargo.toml (or Cargo.toml)
ver = None
for manifest in ("crates/zams-cli/Cargo.toml", "Cargo.toml"):
    if os.path.exists(manifest):
        txt = open(manifest, encoding="utf-8").read()
        m = re.search(r'^version\s*=\s*"([0-9]+\.[0-9]+\.[0-9]+)"', txt, re.M)
        if m:
            ver = m.group(1)
            break
if not ver:
    fail("Could not find package/workspace version in Cargo.toml")
ver_tuple = tuple(int(x) for x in ver.split("."))

# Keep the root dependency budget independent of the optional runner workspaces.
lock = open("Cargo.lock", encoding="utf-8").read()
packages = lock.split("[[package]]")[1:]
external = sorted(re.search(r'^name = "([^"]+)"', pkg, re.M)[1]
                  for pkg in packages if re.search(r'^source = ', pkg, re.M))
if len(lock.splitlines()) != 65 or not lock.endswith("\n") or external != ["cfg-if", "libloading", "windows-link"]:
    fail(f"Cargo.lock must have 65 lines and only cfg-if, libloading, windows-link (got {external})")

# 2. README.md parity
readme = open("README.md", encoding="utf-8").read()
if f"v{ver}" not in readme or f"zams {ver}" not in readme:
    fail(f"README.md missing v{ver} / 'zams {ver}' parity")
if "## Release scope" not in readme and 'id="release-scope"' not in readme:
    fail("README.md missing '#release-scope' anchor ('## Release scope' or id=\"release-scope\")")
if "developed in the open" in readme.lower():
    fail("README.md contains banned phrase 'developed in the open'")
if "1.100+" in readme:
    fail("README.md contains unsupported '1.100+' MSRV claim")

# 2b. Rust include_*! watchdog: no file in scripts/docs_only_paths.txt may be included by any .rs file under crates/
if os.path.exists("scripts/docs_only_paths.txt"):
    docs_only_files = [
        line.strip()
        for line in open("scripts/docs_only_paths.txt", encoding="utf-8").read().splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    inc_re = re.compile(r'\binclude(?:_str|_bytes)?!\s*\(\s*"([^"]+)"')
    for dirpath, _dirnames, filenames in os.walk("crates"):
        for fn in filenames:
            if not fn.endswith(".rs"):
                continue
            rs_path = os.path.join(dirpath, fn)
            rs_txt = open(rs_path, encoding="utf-8", errors="ignore").read()
            for inc_target in inc_re.findall(rs_txt):
                resolved = os.path.normpath(os.path.join(dirpath, inc_target))
                if resolved in docs_only_files:
                    fail(f"Rust source {rs_path} includes docs-only file {resolved}")

# 3. Workflow badge verification vs .github/workflows + allowlist
for wf in re.findall(r'actions/workflows/([A-Za-z0-9_.-]+\.ya?ml)/badge\.svg', readme):
    wf_path = os.path.join(".github/workflows", wf)
    if not os.path.exists(wf_path):
        fail(f"README.md workflow badge references missing file: {wf_path}")
    if os.path.exists("scripts/public_allowlist.txt"):
        allow = open("scripts/public_allowlist.txt", encoding="utf-8").read()
        if wf_path not in allow:
            fail(f"README.md workflow badge {wf_path} not in scripts/public_allowlist.txt")

# 4. setup-zams/action.yml and public-ci.yml parity
action_yml = open(".github/actions/setup-zams/action.yml", encoding="utf-8").read()
if f"v{ver}" not in action_yml:
    fail(f".github/actions/setup-zams/action.yml missing v{ver} example")
public_ci_path = ".github/workflows/public-ci.yml"
if os.path.exists(public_ci_path):
    public_ci = open(public_ci_path, encoding="utf-8").read()
    expected_ver_check = f'"zams {ver}"'
    if public_ci.count(expected_ver_check) < 3:
        fail(f"{public_ci_path} must verify {expected_ver_check} across Linux and Windows release smoke checks")
    stale_ver_checks = [m for m in re.findall(r'"zams ([0-9]+\.[0-9]+\.[0-9]+)"', public_ci) if m != ver]
    if stale_ver_checks:
        fail(f"{public_ci_path} contains stale version checks: {stale_ver_checks}")

# 5. CHANGELOG.md parity, descending order, monotonic stable versions, no stale draft markers
changelog = open("CHANGELOG.md", encoding="utf-8").read()
headings = re.findall(r'^## \[([0-9]+\.[0-9]+\.[0-9]+)\]', changelog, re.M)
if not headings:
    fail("CHANGELOG.md has no '## [X.Y.Z]' headings")
if headings[0] != ver:
    fail(f"CHANGELOG.md top heading [{headings[0]}] != Cargo.toml {ver}")
parsed = [tuple(int(x) for x in h.split(".")) for h in headings]
for i in range(len(parsed) - 1):
    if parsed[i] <= parsed[i + 1]:
        fail(f"CHANGELOG.md headings not strictly descending: {headings}")
required_versions = {"0.2.0", "0.3.0", "0.4.0", "0.4.1", "0.4.2", "0.4.3", "0.5.0", "0.5.1", "0.5.2", "0.6.0", "0.6.1", "0.6.2"}
missing = required_versions - set(headings)
if missing:
    fail(f"CHANGELOG.md missing required stable versions: {sorted(missing)}")
for banned_cl in ("v0.3.0 (draft)", "in preparation", "still report 0.2.0"):
    if banned_cl in changelog or banned_cl in readme:
        fail(f"Stale draft phrase found in README/CHANGELOG: {banned_cl!r}")

# 6. Roadmap target version > current version
roadmap = open("docs/roadmap.md", encoding="utf-8").read()
rm_vers = [tuple(int(x) for x in v.split(".")) for v in re.findall(r'## v([0-9]+\.[0-9]+\.[0-9]+)', roadmap)]
if not rm_vers or not any(v > ver_tuple for v in rm_vers):
    fail(f"docs/roadmap.md must contain at least one target version > v{ver}")

# 7. Reject stale wire-format tags, internal identifiers and local paths in public docs
checked_docs = [
    "README.md",
    "CHANGELOG.md",
    "CONTRIBUTING.md",
    "docs/roadmap.md",
    "docs/limits.md",
    "docs/integrations/xschem.md",
    "docs/cosim.md",
    "docs/pdk_qualification.md",
    "docs/incremental_ams.md",
    "docs/sens_checkpointed.md",
    "docs/provenance.md",
    "docs/subsystems.md",
    "crates/zams-cli/examples/README.md",
    "crates/zams-cli/examples/cosim.md",
    "crates/zams-solve/benches/ring_vco.md",
]
for rel in checked_docs:
    if not os.path.exists(rel):
        fail(f"Missing required doc: {rel}")
    txt = open(rel, encoding="utf-8").read()
    for bad in (
        "XEZIM" + "WF2", "89d6" + "170c9d33", "12a4" + "8cd2",
        "dot-worker-", "P2-01", "/" + "home/", "." + "farm/",
    ):
        if bad in txt:
            fail(f"Forbidden token {bad!r} in {rel}")

# 7b. Keep the retired Zams UDN vocabulary out of public docs and crate sources.
retired_udn = re.compile(
    r'EEnet|EEstruct|EEresolv|EEDriver|EE2E|zams_ee_pkg|portable_ee|ee_thv|ee_isrc|ee_host|_eenet_'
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
for root, dirs, files in os.walk("crates"):
    dirs[:] = [d for d in dirs if d != "target"]
    for name in files:
        rel = os.path.join(root, name).replace(os.sep, "/")
        check_mx(rel)
        if rel != "crates/zams-cli/src/cosim/ports/legacy.rs" and rel not in checked_docs:
            check_udn(rel)

# 8. All Markdown links AND HTML <a href="..."> links + #anchor fragments valid in checked_docs
md_link_re = re.compile(r'\[[^\]]+\]\(([^)]+)\)')
html_href_re = re.compile(r'<a\s+[^>]*href="([^"]+)"')
anchor_cache: dict[str, set[str]] = {}

def get_anchors(path: str) -> set[str]:
    if path not in anchor_cache:
        anchor_cache[path] = extract_anchors(open(path, encoding="utf-8").read())
    return anchor_cache[path]

for rel in checked_docs:
    base_dir = os.path.dirname(rel) or "."
    txt = open(rel, encoding="utf-8").read()
    targets = md_link_re.findall(txt) + html_href_re.findall(txt)
    for target in targets:
        if target.startswith(("http://", "https://", "mailto:")):
            continue
        if "#" in target:
            path_part, frag = target.split("#", 1)
        else:
            path_part, frag = target, ""
        resolved = rel if not path_part else os.path.normpath(os.path.join(base_dir, path_part))
        if not os.path.exists(resolved):
            fail(f"Broken relative link in {rel}: {target} -> {resolved}")
        if frag and resolved.endswith(".md"):
            if frag.lower() not in get_anchors(resolved):
                fail(f"Broken anchor in {rel}: {target} (missing #{frag} in {resolved})")

# 9. Zero unindexed crates/zams-cli/examples/*.md files
ex_readme = open("crates/zams-cli/examples/README.md", encoding="utf-8").read()
for fn in sorted(os.listdir("crates/zams-cli/examples")):
    if fn.endswith(".md") and fn != "README.md":
        if fn not in ex_readme:
            fail(f"Unindexed example guide in crates/zams-cli/examples/README.md: {fn}")

# 10. docs/status.sha256 seal intact
res = subprocess.run(["sha256sum", "-c", "--strict", "status.sha256"], cwd="docs", capture_output=True, text=True)
if res.returncode != 0:
    fail(f"docs/status.sha256 seal check failed:\n{res.stdout}\n{res.stderr}")

# The subsystem manifest uses repository-relative names. Require both entries
# so deleting a line cannot leave one report unchecked.
with open("docs/subsystems.sha256", encoding="ascii") as seal:
    entries = seal.read().splitlines()
if sorted(line[64:] for line in entries) != ["  docs/subsystems.json", "  docs/subsystems.md"]:
    fail("expected exactly the two subsystem reports in docs/subsystems.sha256")
res = subprocess.run(["sha256sum", "-c", "--strict", "docs/subsystems.sha256"], capture_output=True, text=True)
if res.returncode != 0:
    fail(f"docs/subsystems.sha256 seal check failed:\n{res.stdout}\n{res.stderr}")

print(f"check_docs PASS (v{ver}, {len(headings)} changelog versions, {len(checked_docs)} docs, HTML/anchor+badge+seal verified)")
PY
