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

# 2. README.md parity
readme = open("README.md", encoding="utf-8").read()
if f"v{ver}" not in readme or f"zams {ver}" not in readme:
    fail(f"README.md missing v{ver} / 'zams {ver}' parity")
if f"## What's new in {ver}" not in readme:
    fail(f"README.md missing '## What's new in {ver}' heading")
if "## Release scope" not in readme:
    fail("README.md missing '## Release scope' anchor")
if "developed in the open" in readme.lower():
    fail("README.md contains banned phrase 'developed in the open'")
if "1.100+" in readme:
    fail("README.md contains unsupported '1.100+' MSRV claim")

# 3. Badge verification: open-PDK count vs docs/status.json, workflow badge vs .github/workflows, Rust toolchain vs CI
status_data = json.load(open("docs/status.json", encoding="utf-8"))
tier_a = status_data.get("tier_a", {})
ta_pass = tier_a.get("passed")
ta_total = tier_a.get("total")
if isinstance(ta_pass, int) and isinstance(ta_total, int):
    if f"{ta_pass}/{ta_total}" not in readme and f"{ta_pass}%2F{ta_total}" not in readme:
        fail(f"README.md open-PDK badge count does not match docs/status.json tier_a ({ta_pass}/{ta_total})")

ci_yml = open(".github/workflows/public-ci.yml", encoding="utf-8").read()
ci_rust = re.search(r'rustup toolchain install ([0-9]+\.[0-9]+\.[0-9]+)', ci_yml)
if not ci_rust:
    fail("Could not extract Rust toolchain version from .github/workflows/public-ci.yml")
rust_ver = ci_rust.group(1)
if f"Rust-{rust_ver}" not in readme and f"Rust {rust_ver}" not in readme:
    fail(f"README.md Rust badge/version does not match Public CI ({rust_ver})")

for wf in re.findall(r'actions/workflows/([A-Za-z0-9_.-]+\.ya?ml)/badge\.svg', readme):
    wf_path = os.path.join(".github/workflows", wf)
    if not os.path.exists(wf_path):
        fail(f"README.md workflow badge references missing file: {wf_path}")
    if os.path.exists("scripts/public_allowlist.txt"):
        allow = open("scripts/public_allowlist.txt", encoding="utf-8").read()
        if wf_path not in allow:
            fail(f"README.md workflow badge {wf_path} not in scripts/public_allowlist.txt")

# 4. setup-zams/action.yml parity
action_yml = open(".github/actions/setup-zams/action.yml", encoding="utf-8").read()
if f"v{ver}" not in action_yml:
    fail(f".github/actions/setup-zams/action.yml missing v{ver} example")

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
required_versions = {"0.2.0", "0.3.0", "0.4.0", "0.4.1", "0.4.2", "0.4.3"}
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

# 7. Zero stale wire-format tags, non-public dev SHAs, or local-only paths in checked public docs
checked_docs = [
    "README.md",
    "CHANGELOG.md",
    "CONTRIBUTING.md",
    "docs/roadmap.md",
    "docs/limits.md",
    "docs/provenance.md",
    "crates/zams-cli/examples/README.md",
    "crates/zams-solve/benches/ring_vco.md",
]
for rel in checked_docs:
    if not os.path.exists(rel):
        fail(f"Missing required doc: {rel}")
    txt = open(rel, encoding="utf-8").read()
    for bad in ("XEZIM" + "WF2", "89d6" + "170c9d33", "/" + "home/", "." + "farm/"):
        if bad in txt:
            fail(f"Forbidden token {bad!r} in {rel}")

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

print(f"check_docs PASS (v{ver}, Rust {rust_ver}, {len(headings)} changelog versions, {len(checked_docs)} docs, HTML/anchor+badge+seal verified)")
PY
