#!/usr/bin/env python3
"""Run cargo test under a sterile CI-like environment to catch local-vs-CI drift.

Profiles:
  ubuntu      iverilog + verilator only (matches public-ci Linux)
  windows-sim iverilog only (matches public-ci Windows)

Lint mode (--lint-oracles) reports Command::new calls that name ngspice, sta,
opensta or verilator outside support/oracle.rs. Reviewed call sites with their
own guard are listed in REVIEWED. Add --strict to exit 1 on any other call.
"""
import argparse
from collections import Counter
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

REPO_ROOT = Path(__file__).resolve().parent.parent
CLI_TESTS = Path("crates/zams-cli/tests")

ORACLE_TOOLS = ("ngspice", "sta", "opensta", "verilator")
TOOL_RE = re.compile(r'Command::new\(\s*"(' + "|".join(ORACLE_TOOLS) + r')"\s*,?\s*\)')
# Not installed by public-ci test jobs.
BLOCKED_TOOLS = ORACLE_TOOLS + ("xezim", "zams-xezim")

# Exact number of direct calls in files that predate support/oracle.rs. Each
# is guarded in place or belongs to an #[ignore] test. Do not add entries.
REVIEWED = {
    "cosim/verilator.rs": 1,
    "suite_l10_dogfood/v0161_dogfood_r3_dc_tran_ac.rs": 1,
    "suite_l11_v017_v022/v017_op_xschem.rs": 1,
    "suite_l11_v017_v022/v0221_pdk_jfet_npy_interop.rs": 2,
    "suite_l3_frontend/drop_in.rs": 1,
    "suite_l4_cli/comparator.rs": 2,
    "suite_l5_core/front.rs": 2,
    "suite_l5_core/m43_openroad_paths.rs": 2,
    "suite_l6_pdk/pdk_certification.rs": 1,
    "suite_l6_pdk/v011_cli_issues.rs": 1,
    "suite_l9_v015_v016/v016_hbt_cert.rs": 2,
    "wave/raw.rs": 3,
}

PROFILES = {
    "ubuntu": {
        "desc": "Linux CI: iverilog + verilator only",
        "allow_bins": ["iverilog", "verilator"],
    },
    "windows-sim": {
        "desc": "Windows CI: iverilog only",
        "allow_bins": ["iverilog"],
    },
}


def lint_oracles(strict=False, tests=REPO_ROOT / CLI_TESTS, reviewed=None):
    """Report direct external-tool calls outside oracle.rs."""
    reviewed = REVIEWED if reviewed is None else reviewed
    found = Counter()
    calls = {}
    for path in sorted(tests.rglob("*.rs")):
        name = path.relative_to(tests).as_posix()
        if name == "support/oracle.rs":
            continue
        text = path.read_text(encoding="utf-8")
        for match in TOOL_RE.finditer(text):
            found[name] += 1
            line = text.count("\n", 0, match.start()) + 1
            calls.setdefault(name, []).append(f"{name}:{line}: {match[1]}")
    problems = []
    for name in sorted(set(found) | set(reviewed)):
        expected = reviewed.get(name, 0)
        if found[name] > expected:
            problems += [f"  {call} (reviewed calls in file: {expected})" for call in calls[name]]
        elif found[name] < expected:
            problems.append(f"  {name}: {found[name]} calls, lower REVIEWED from {expected}")
    if not problems:
        print(f"OK: no unreviewed external-tool calls ({sum(found.values())} reviewed).")
        return 0
    print(f"{'ERROR' if strict else 'WARNING'}: use support/oracle.rs for external tools:")
    print("\n".join(problems))
    return int(strict)


def tool_name(entry, windows):
    """Command name of a PATH entry, without the Windows executable suffix."""
    if not windows:
        return entry
    stem, ext = os.path.splitext(entry.lower())
    return stem if ext in (".exe", ".cmd", ".bat", ".com") else entry.lower()


def link(src, dst):
    try:
        os.symlink(src, dst)
    except OSError:
        # Windows needs a privilege for symlinks. DLLs sit beside programs.
        if os.path.isfile(src):
            shutil.copy2(src, dst)


def sterile_path(path, blocked, scratch, pathsep=os.pathsep, windows=os.name == "nt"):
    """Hide blocked tools without losing the other programs in their directory."""
    result = []
    for index, directory in enumerate(path.split(pathsep)):
        if not directory or not os.path.isdir(directory):
            continue
        try:
            entries = os.listdir(directory)
        except PermissionError:
            continue
        if not any(tool_name(entry, windows) in blocked for entry in entries):
            result.append(directory)
            continue
        overlay = os.path.join(scratch, f"path-{index}")
        os.makedirs(overlay)
        for entry in entries:
            if tool_name(entry, windows) not in blocked:
                link(os.path.join(os.path.abspath(directory), entry), os.path.join(overlay, entry))
        result.append(overlay)
    return pathsep.join(result)


def sterile_env(base, profile, scratch, home=None):
    """Return the CI-like environment. Resolve Cargo homes before moving HOME."""
    env = dict(base)
    home = Path(home) if home else Path.home()
    env["CARGO_HOME"] = base.get("CARGO_HOME") or str(home / ".cargo")
    env["RUSTUP_HOME"] = base.get("RUSTUP_HOME") or str(home / ".rustup")
    for key in base:
        name = key.upper()
        if (name.startswith(("ZAMS_", "XEZIM_")) or name == "THIRD_PARTY_OSDI"
                or re.fullmatch(r"XDG_\w+_HOME", name)):
            del env[key]
    env["CARGO_INCREMENTAL"] = "0"
    env["CI"] = "true"
    blocked = set(BLOCKED_TOOLS) - set(PROFILES[profile]["allow_bins"])
    env["PATH"] = sterile_path(base.get("PATH", ""), blocked, scratch)
    for name in ("home", "tmp"):
        os.makedirs(os.path.join(scratch, name))
    env["HOME"] = env["USERPROFILE"] = os.path.join(scratch, "home")
    env["TMPDIR"] = env["TMP"] = env["TEMP"] = os.path.join(scratch, "tmp")
    return env


def run_sterile(profile):
    """Run cargo test under a sterile environment matching the given CI profile."""
    print(f"Running sterile test: {PROFILES[profile]['desc']}")
    with tempfile.TemporaryDirectory(prefix="ci_mirror_") as scratch:
        env = sterile_env(os.environ, profile, scratch)
        # subprocess resolves the program on the parent PATH on Windows.
        cargo = shutil.which("cargo", path=env["PATH"])
        if not cargo:
            sys.exit("cargo not found on PATH")
        cmd = [cargo, "test", "--offline", "--locked", "--workspace", "--no-fail-fast"]
        print(f"$ {' '.join(cmd)}", flush=True)
        return subprocess.run(cmd, cwd=REPO_ROOT, env=env).returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--profile", choices=PROFILES, help="CI profile to simulate")
    mode.add_argument("--lint-oracles", action="store_true",
                      help="Check for unreviewed external-tool calls")
    parser.add_argument("--strict", action="store_true",
                        help="Exit 1 if --lint-oracles finds a problem")
    args = parser.parse_args()
    if args.strict and not args.lint_oracles:
        parser.error("--strict requires --lint-oracles")
    sys.exit(lint_oracles(args.strict) if args.lint_oracles else run_sterile(args.profile))


if __name__ == "__main__":
    main()
