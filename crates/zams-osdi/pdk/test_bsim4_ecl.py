# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Build the adapter and its independent AC oracle for the Rust unit tests."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from prepare_bsim4_ecl import HERE, build, host_march


def fixtures(root, dest):
    with tempfile.TemporaryDirectory(dir=dest) as directory:
        tmp = Path(directory)
        build(root, dest / "bsim4_ecl.osdi", tmp)
        source = HERE / "bsim4_ecl_parity.c"
        if os.name == "nt":
            command = [os.getenv("CC", "cl.exe"), "/nologo", "/std:c11", "/O2",
                       "/fp:precise", "/I", tmp, source, "/Fe:" + str(dest / "parity.exe")]
        else:
            # Exercise the native interpolation and the scalar oracle in one TU.
            arch = ["-mavx2"] if host_march() == "x86-64-v3" else []
            command = [os.getenv("CC", "cc"), "-std=c11", "-pthread", "-O3", "-ffp-contract=off",
                       "-fno-math-errno", *arch, "-I", tmp, source, "-lm", "-o", dest / "parity"]
        subprocess.run(command, cwd=tmp, check=True)


if __name__ == "__main__":
    fixtures(*map(Path, sys.argv[1:]))
