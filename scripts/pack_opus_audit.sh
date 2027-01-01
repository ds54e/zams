#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
# Keep the entire packer in the hashed file. Requires Python 3.11+ and Git with --remerge-diff.
set -euo pipefail
exec python3 -I -B - "$0" "$@" <<'PY'
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib

PACKER = "scripts/pack_opus_audit.sh"
RUNNING = Path(sys.argv[1]).absolute()
CHECKS = ("scripts/check_invariants.sh", "scripts/check_workspace_dag.py",
          "scripts/check_test_migration_ledger.py", "scripts/check_docs.sh")
SCRIPTS = (PACKER, *CHECKS, "scripts/cargo_toml.py", "scripts/rust_source.py")
LINEAR = "crates/zams-solve/src/linear.rs"
SEALED = ("docs/status.*", "docs/timings.json", "docs/subsystems.*")
# Don't pass the caller's tokens, Git index, tracing or optional simulator to the checks.
ENV = {key: os.environ[key] for key in ("PATH", "HOME", "RUSTUP_HOME", "CARGO_HOME", "GNUPGHOME")
       if key in os.environ}
ENV.update(LC_ALL="C", TZ="UTC", GIT_NO_REPLACE_OBJECTS="1", PYTHONDONTWRITEBYTECODE="1")


def run(*cmd, cwd=None, check=True, combined=False):
    result = subprocess.run(cmd, cwd=cwd, env=ENV, stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT if combined else subprocess.PIPE)
    if check and result.returncode:
        raise ValueError(f"{cmd[0]} {cmd[1]} failed (exit {result.returncode})")
    return result


def git(*args, cwd=None):
    return run("git", *args, cwd=cwd).stdout


def sha(data):
    return hashlib.sha256(data).hexdigest()


def arguments():
    parser = argparse.ArgumentParser(prog=PACKER, allow_abbrev=False)
    for name in ("base", "head"):
        parser.add_argument("--" + name, required=True, metavar="COMMIT")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--t3-dir", type=Path)
    parser.add_argument("--manifest", metavar="REV:FILE")
    parser.add_argument("--signer-fingerprint", metavar="FP")
    args = parser.parse_args(sys.argv[2:])
    args.out = args.out.absolute()
    if args.t3_dir:
        args.t3_dir = args.t3_dir.absolute()
    os.chdir(git("rev-parse", "--show-toplevel").rstrip(b"\n"))
    if os.path.lexists(args.out):
        parser.error("--out already exists")
    if git("status", "--porcelain=v1", "--untracked-files=all", "--ignore-submodules=none"):
        parser.error("dirty working tree or index")
    for rev in (args.base, args.head):
        if (not re.fullmatch("[0-9a-fA-F]{40}", rev)
                or run("git", "cat-file", "-t", rev, check=False).stdout != b"commit\n"):
            parser.error("expected a full 40-hex commit SHA")
    args.base, args.head = args.base.lower(), args.head.lower()
    if run("git", "merge-base", "--is-ancestor", args.base, args.head, check=False).returncode:
        parser.error("--base is not an ancestor of --head")
    if args.manifest is not None or args.signer_fingerprint is not None:
        rev, _, path = (args.manifest or "").partition(":")
        if not (rev and path and args.signer_fingerprint):
            parser.error("supply --manifest REV:FILE and --signer-fingerprint together")
        # A local ref may have a different name in the disposable clone.
        commit = git("rev-parse", "--verify", "--end-of-options", rev + "^{commit}").decode().strip()
        args.manifest = commit + ":" + path
    return args


def script_hashes(rev):
    present = git("ls-tree", "-r", "--name-only", "-z", rev, "--", *SCRIPTS).decode().split("\0")
    return {path: sha(git("cat-file", "blob", f"{rev}:{path}")) if path in present else None
            for path in SCRIPTS}


def manifest(base, head):
    before, after = script_hashes(base), script_hashes(head)
    scripts = {}
    for path in SCRIPTS:
        if not after[path] and (path != PACKER or before[path]):
            raise ValueError(f"missing helper in head: {path}")
        status = "NEW" if not before[path] else "MATCH" if before[path] == after[path] else "CHANGED"
        scripts[path] = dict(base_sha256=before[path], head_sha256=after[path], status=status)
    # Historical ranges may predate the packer at both endpoints. Never substitute
    # a working-copy digest for a missing Git blob (represented by JSON null).
    versions = {"python": platform.python_version()}
    for tool in ("git", "bash", "cargo", "rustc", "reuse"):
        versions[tool] = (run(tool, "--version").stdout.decode().splitlines()[0]
                          if shutil.which(tool) else "not installed")
    return dict(base=base, head=head, base_tree=git("rev-parse", base + "^{tree}").decode().strip(),
                head_tree=git("rev-parse", head + "^{tree}").decode().strip(),
                timestamp=git("show", "-s", "--format=%cI", head).decode().strip(),
                timestamp_source="head committer", toolchain=versions, scripts=scripts,
                running_packer_sha256=sha(RUNNING.read_bytes()))


def jump_tail(rev):
    data = git("cat-file", "blob", f"{rev}:{LINEAR}")
    markers = list(re.finditer(rb"^pub\(crate\) enum JumpSolve \{$", data, re.M))
    if len(markers) != 1:
        raise ValueError("missing or ambiguous JumpSolve marker")
    return sha(data[markers[0].start():])


def lock(rev, label, report):
    data = git("cat-file", "blob", rev + ":Cargo.lock")
    lines = data.count(b"\n")
    packages = tomllib.loads(data.decode())["package"]
    pins = sorted((p["name"], p["version"], p["source"], p["checksum"])
                  for p in packages if "source" in p)
    # Each lift adds one package and the corresponding workspace edges.
    # Check each endpoint independently so pre-G1 snapshots stay auditable.
    internal = sorted(p["name"] for p in packages if "source" not in p)
    legacy = ["zams-api", "zams-cli", "zams-detmath", "zams-osdi", "zams-solve", "zams-vams"]
    rosters = {65: legacy, 70: sorted([*legacy, "zams-pattern"]),
               79: sorted([*legacy, "zams-pattern", "zams-lin"])}
    if internal != rosters.get(lines) or not data.endswith(b"\n") or len(pins) != 3:
        raise ValueError(f"{label} Cargo.lock must match the pre-G1 (65 lines), G1 (70 lines) or zams-lin (79 lines) "
                         "workspace and have 3 external pins")
    report.append(f"{label} Cargo.lock lines={lines} external-3={json.dumps(pins)}")
    return pins


def inventory(repo, rev, label, report):
    git("checkout", "--quiet", "--detach", rev, cwd=repo)
    metadata = json.loads(run("cargo", "metadata", "--offline", "--locked", "--no-deps",
                              "--format-version", "1", cwd=repo).stdout)
    report.append(f"{label} workspace: " + " ".join(sorted(p["name"] for p in metadata["packages"])))
    targets = set()
    for package in metadata["packages"]:
        name = package["name"]
        cargo = tomllib.loads(Path(package["manifest_path"]).read_text())
        for spec in cargo.get("test", []):
            targets.add(f"{name} [[test]] {json.dumps(spec, sort_keys=True)}")
        for t in package["targets"]:
            if "test" in t["kind"]:
                path = Path(t["src_path"]).relative_to(repo)
                targets.add(f"{name} {t['name']} {path} test={t['test']} "
                            f"required-features={t.get('required-features', [])}")
    return targets


def rust_delta(span, report):
    changes = git("diff", "--no-renames", "--no-ext-diff", "--no-textconv", "-U0", span, "--", "*.rs")
    report.append("Added Rust lines matching unsafe, target_feature or debug_assert*!")
    ignores = ["#[ignore] attribute delta"]
    for line in changes.decode(errors="replace").splitlines():
        if line.startswith("diff --git "):
            path = line
        elif line.startswith(("+", "-")) and not line.startswith(("+++ ", "--- ")):
            if re.search(r"#\s*\[\s*ignore\b|\bcfg_attr\b.*\bignore\b", line):
                ignores.append(f"{path} {line}")
            if line[0] == "+" and re.search(r"\b(?:unsafe|target_feature)\b|\bdebug_assert\w*\s*!", line):
                report.append(f"{path} {line}")
    return ignores


def checks(repo, args, scripts):
    extra = ["--manifest", args.manifest, "--signer-fingerprint", args.signer_fingerprint] if args.manifest else []
    commands = [(CHECKS[0], args.base), (CHECKS[1], "--base", args.base),
                (CHECKS[2], args.base, *extra), (CHECKS[3],)]
    if shutil.which("reuse"):
        commands.append(("reuse", "lint"))
    logs = []
    for cmd in commands:
        if cmd[0] != "reuse":
            path = repo / cmd[0]
            if path.is_symlink() or sha(path.read_bytes()) != scripts[cmd[0]]["head_sha256"]:
                raise ValueError(f"{cmd[0]} differs from head")
        result = run(*cmd, cwd=repo, check=False, combined=True)
        if result.returncode:
            raise ValueError(f"{cmd[0]} failed (exit {result.returncode})")
        logs.extend([f"\n$ {' '.join(cmd)}\n".encode(), result.stdout, f"exit={result.returncode}\n".encode()])
    if not shutil.which("reuse"):
        logs.append(b"\nreuse lint: not installed\n")
    if git("status", "--porcelain", "--untracked-files=all", cwd=repo):
        raise ValueError("checks modified the audit checkout")
    return b"".join(logs)


def t3_summary(root):
    if root is None:
        return b"No --t3-dir supplied.\n"
    if root.is_symlink() or not root.is_dir():
        raise ValueError("expected a directory for --t3-dir")
    rows = []
    for path in sorted(root.rglob("*")):
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError("expected only regular files in --t3-dir")
        if path.is_file():
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            rows.append(f"{digest}  {path.stat().st_size} bytes  {json.dumps(str(path.relative_to(root)))}")
    return (f"T3 files: {len(rows)}\n" + "".join(row + "\n" for row in rows)).encode()


def packet(args):
    base, head = args.base, args.head
    span = f"{base}..{head}"
    messages = git("log", "--format=%B", "-z", span)
    if re.search(rb"(?i)\b(?:fix(?:e[ds])?|close[ds]?|resolve[ds]?):?\s+"
                 rb"(?:[\w.-]+/[\w.-]+)?#\d+", messages):
        raise ValueError("GitHub auto-close keyword in commit message")
    files = {"t3_summary.txt": t3_summary(args.t3_dir)}
    report = []
    for label, paths in (("sealed docs", SEALED), ("README.md", ("README.md",))):
        code = run("git", "diff", "--exit-code", "--quiet", span, "--", *paths, check=False).returncode
        report.append(f"{label} git diff --exit-code: {code}")
        if code:
            raise ValueError(f"{label} changed")
    old, new = jump_tail(base), jump_tail(head)
    report.extend([f"base JumpSolve SHA-256: {old}", f"head JumpSolve SHA-256: {new}"])
    if old != new:
        raise ValueError("JumpSolve tail SHA-256 mismatch")
    if lock(base, "base", report) != lock(head, "head", report):
        raise ValueError("Cargo.lock external pins changed")
    info = manifest(base, head)
    delta = rust_delta(span, report)
    with tempfile.TemporaryDirectory() as tmp:
        # Helpers inspect HEAD, the index and working files. Always give them the
        # requested snapshot, without switching or registering the caller's refs.
        repo = Path(tmp).resolve() / "snapshot"
        git("clone", "--quiet", "--shared", "--no-checkout", "--", ".", str(repo))
        before = inventory(repo, base, "base", report)
        after = inventory(repo, head, "head", report)
        logs = checks(repo, args, info["scripts"])
    delta.append(f"[[test]] / integration binary inventory delta ({len(before)} -> {len(after)})")
    delta.extend("- " + t for t in sorted(before - after))
    delta.extend("+ " + t for t in sorted(after - before))
    # A fixture or tolerance may live anywhere. Keep every hunk and binary patch.
    delta.append("Full diff including test code, helpers, gates, tolerances and golden data\n")
    files["tests.delta"] = ("\n".join(delta) + "\n").encode() + git(
        "diff", "--no-renames", "--no-ext-diff", "--no-textconv", "--binary", span)
    files["MANIFEST.json"] = (json.dumps(info, indent=2, sort_keys=True) + "\n").encode()
    files["commits.txt"] = (git("log", "--format=%H %P | %an <%ae> | %s", span)
                            + b"\nGitHub auto-close keywords (subjects and bodies): 0\n")
    files["diffstat.txt"] = git("diff", "--stat", span)
    merges = git("rev-list", "--merges", span).decode().splitlines()
    files["remerge.diff"] = b"".join(git("show", "--remerge-diff", rev) for rev in merges)
    files["invariants.txt"] = ("\n".join(report) + "\n").encode() + logs
    files["SHA256SUMS"] = "".join(f"{sha(files[name])}  {name}\n" for name in sorted(files)).encode()
    return files


def main():
    args = arguments()
    files = packet(args)
    # Reserve the name exclusively, even if a competing invocation finished first.
    args.out.mkdir(mode=0o700, parents=True)
    try:
        for name, data in files.items():
            (args.out / name).write_bytes(data)
    except BaseException:
        shutil.rmtree(args.out)
        raise


try:
    main()
except (OSError, ValueError, KeyError) as error:
    sys.exit(f"{PACKER}: {error}")
PY
