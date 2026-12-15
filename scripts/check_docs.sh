#!/usr/bin/env bash
# Automated documentation parity and seal verification gate for Zams.
set -euo pipefail
unset CDPATH

cd "$(dirname "$0")/.."

python3 - <<'PY'
import os, re, subprocess, sys

def fail(msg: str) -> None:
    print(f"check_docs FAIL: {msg}", file=sys.stderr)
    sys.exit(1)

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
if "## Release scope" not in readme:
    fail("README.md missing '## Release scope' anchor")

# 3. setup-zams/action.yml parity
action_yml = open(".github/actions/setup-zams/action.yml", encoding="utf-8").read()
if f"v{ver}" not in action_yml:
    fail(f".github/actions/setup-zams/action.yml missing v{ver} example")

# 4. CHANGELOG.md parity, descending order, monotonic stable versions, no stale draft markers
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

# 5. Roadmap target version > current version
roadmap = open("docs/roadmap.md", encoding="utf-8").read()
rm_vers = [tuple(int(x) for x in v.split(".")) for v in re.findall(r'## v([0-9]+\.[0-9]+\.[0-9]+)', roadmap)]
if not rm_vers or not any(v > ver_tuple for v in rm_vers):
    fail(f"docs/roadmap.md must contain at least one target version > v{ver}")

# 6. Zero stale wire-format tags, non-public dev SHAs, or local-only paths in checked public docs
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

# 7. All relative Markdown links valid in checked_docs
link_re = re.compile(r'\[[^\]]+\]\(([^)]+)\)')
for rel in checked_docs:
    base_dir = os.path.dirname(rel) or "."
    txt = open(rel, encoding="utf-8").read()
    for target in link_re.findall(txt):
        if target.startswith(("http://", "https://", "mailto:", "#")):
            continue
        path_part = target.split("#", 1)[0]
        if not path_part:
            continue
        resolved = os.path.normpath(os.path.join(base_dir, path_part))
        if not os.path.exists(resolved):
            fail(f"Broken relative link in {rel}: {target} -> {resolved}")

# 8. Zero unindexed crates/zams-cli/examples/*.md files
ex_readme = open("crates/zams-cli/examples/README.md", encoding="utf-8").read()
for fn in sorted(os.listdir("crates/zams-cli/examples")):
    if fn.endswith(".md") and fn != "README.md":
        if fn not in ex_readme:
            fail(f"Unindexed example guide in crates/zams-cli/examples/README.md: {fn}")

# 9. docs/status.sha256 seal intact
res = subprocess.run(["sha256sum", "-c", "--strict", "status.sha256"], cwd="docs", capture_output=True, text=True)
if res.returncode != 0:
    fail(f"docs/status.sha256 seal check failed:\n{res.stdout}\n{res.stderr}")

print(f"check_docs PASS (v{ver}, {len(headings)} changelog versions, {len(checked_docs)} docs, status.sha256 sealed)")
PY
