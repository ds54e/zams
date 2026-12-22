#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check Linux release executables and .osdi shared objects without running them."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys


LOADERS = {
    "Advanced Micro Devices X86-64": "/lib64/ld-linux-x86-64.so.2",
    "AArch64": "/lib/ld-linux-aarch64.so.1",
}


def check(path):
    if not path.is_file():
        raise ValueError("expected an ELF file")
    result = subprocess.run(
        ["readelf", "-W", "-h", "-l", "-d", "-V", "--", str(path)],
        env={**os.environ, "LC_ALL": "C"}, capture_output=True, text=True,
    )
    if result.returncode or result.stderr:
        raise ValueError(result.stderr.strip() or "readelf failed")
    elf = result.stdout
    machine = re.findall(r"^\s*Machine:\s*(.+)$", elf, re.M)
    if len(machine) != 1 or machine[0] not in LOADERS:
        raise ValueError("expected a single x86_64 or aarch64 ELF")
    if not re.search(r"^\s*DYNAMIC\s", elf, re.M) or "(SYMTAB)" not in elf:
        raise ValueError("missing dynamic segment or symbol table (static ELF?)")
    if re.search(r"musl|Shared library: \[libc\.so\]", elf, re.I):
        raise ValueError("musl is unsupported")
    if "(VERNEED)" in elf and "Version needs section" not in elf:
        raise ValueError("could not read ELF version requirements")

    # Read version names, including three-component versions such as 2.2.5.
    versions = set(re.findall(r"\bGLIBC_([.\w]+)", elf))
    for version in versions:
        if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)+", version):
            raise ValueError(f"unsupported GLIBC_{version}")
    maximum = max((tuple(map(int, v.split("."))) for v in versions), default=())
    label = "GLIBC_" + ".".join(map(str, maximum)) if maximum else "no GLIBC versions"
    if maximum > (2, 28, 0):
        raise ValueError(f"{label} exceeds GLIBC_2.28")

    interp = re.search(r"^\s*INTERP\s", elf, re.M)
    if path.suffix == ".osdi":
        # OpenVAF can leave resolution entirely to the host (no DT_NEEDED).
        if (not re.search(r"Type:\s+DYN\b", elf) or interp
                or re.search(r"\(FLAGS_1\).*\bPIE\b", elf)):
            raise ValueError("expected a dlopen-compatible shared object")
    else:
        loader = LOADERS[machine[0]]
        if not interp or f"Requesting program interpreter: {loader}]" not in elf:
            raise ValueError(f"expected PT_INTERP for {loader}")
        if "Shared library: [libc.so.6]" not in elf or not versions:
            raise ValueError("expected a versioned glibc dependency")
    return label


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    failed = False
    for path in parser.parse_args().files:
        try:
            print(f"{path}: dynamic, {check(path)} (limit GLIBC_2.28)")
        except (OSError, ValueError) as error:
            print(f"{path}: {error}", file=sys.stderr)
            failed = True
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
