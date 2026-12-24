#!/usr/bin/env python3
"""Run cargo test under a sterile CI-like environment to catch local-vs-CI drift.

Profiles:
  ubuntu      iverilog + verilator only (matches public-ci Linux)
  windows-sim iverilog only (matches public-ci Windows)

Lint mode (--lint-oracles) checks for unguarded Command::new("ngspice"|"sta"|"verilator")
outside support/oracle.rs.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
CLI_TESTS = REPO_ROOT / "crates" / "zams-cli" / "tests"
ORACLE_FILE = CLI_TESTS / "support" / "oracle.rs"

EXTERNAL_TOOLS = ["ngspice", "sta", "verilator"]
TOOL_RE = re.compile(
    r'Command::new\(\s*"(' + "|".join(EXTERNAL_TOOLS) + r')"\s*\)'
)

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


def lint_oracles() -> int:
    """Check for unguarded Command::new calls outside oracle.rs."""
    violations = []
    for root, _dirs, files in os.walk(CLI_TESTS):
        for fname in files:
            if not fname.endswith(".rs"):
                continue
            fpath = Path(root) / fname
            if fpath.resolve() == ORACLE_FILE.resolve():
                continue
            # Skip support/native.rs — compile-time tool, not runtime oracle
            if "support" in fpath.parts and fname == "native.rs":
                continue
            with open(fpath) as f:
                for lineno, line in enumerate(f, 1):
                    if TOOL_RE.search(line):
                        violations.append(f"  {fpath.relative_to(REPO_ROOT)}:{lineno}: {line.rstrip()}")
    if violations:
        print(f"WARNING: {len(violations)} unguarded external-tool call(s) outside oracle.rs:")
        for v in violations:
            print(v)
        print("\nConsider migrating to support/oracle.rs helpers.")
        return 0  # warning only — existing code not yet migrated
    else:
        print("OK: no unguarded external-tool calls outside oracle.rs.")
        return 0


def run_sterile(profile: str) -> int:
    """Run cargo test under a sterile environment matching the given CI profile."""
    cfg = PROFILES[profile]
    print(f"Running sterile test: {cfg['desc']}")

    # Build a minimal PATH with only allowed tools
    env = os.environ.copy()

    # Remove OSDI/external-tool env vars
    for key in list(env.keys()):
        if key.startswith("ZAMS_OSDI") or key.startswith("ZAMS_REQUIRE"):
            del env[key]
    env.pop("THIRD_PARTY_OSDI", None)

    # Use shared target dir
    env["CARGO_TARGET_DIR"] = os.path.expanduser("~/zams-work/shared-target")
    env["CARGO_INCREMENTAL"] = "0"

    with tempfile.TemporaryDirectory(prefix="ci_mirror_") as tmpdir:
        # Prevent blocked tools from being found without stripping entire
        # directories (which would also remove python3, cargo, etc.).
        path_dirs = env.get("PATH", "").split(":")
        blocked_basenames = set(EXTERNAL_TOOLS) - set(cfg["allow_bins"])
        sterile_path = []
        for d in path_dirs:
            has_blocked = any(os.path.isfile(os.path.join(d, b)) for b in blocked_basenames)
            if not has_blocked:
                sterile_path.append(d)
            else:
                overlay = os.path.join(tmpdir, "overlay-" + d.replace("/", "_"))
                os.makedirs(overlay, exist_ok=True)
                for entry in os.listdir(d):
                    if entry not in blocked_basenames:
                        src = os.path.join(d, entry)
                        dst = os.path.join(overlay, entry)
                        if not os.path.exists(dst):
                            os.symlink(src, dst)
                sterile_path.append(overlay)
        env["PATH"] = ":".join(sterile_path)
        env["HOME"] = tmpdir
        env["TMPDIR"] = tmpdir

        cmd = [
            "cargo", "test",
            "--offline", "--locked", "--workspace",
        ]
        print(f"$ {' '.join(cmd)}")
        result = subprocess.run(cmd, cwd=REPO_ROOT, env=env)
        return result.returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--profile", choices=PROFILES.keys(),
                        help="CI profile to simulate")
    parser.add_argument("--lint-oracles", action="store_true",
                        help="Check for unguarded external-tool calls")
    args = parser.parse_args()

    if args.lint_oracles:
        sys.exit(lint_oracles())
    elif args.profile:
        sys.exit(run_sterile(args.profile))
    else:
        parser.print_help()
        sys.exit(1)


if __name__ == "__main__":
    main()
