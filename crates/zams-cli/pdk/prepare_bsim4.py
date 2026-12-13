# SPDX-License-Identifier: Apache-2.0
"""Compatibility entry point for solver clients. Both builds use Berkeley BSIM4.

Use --sky130 for the CLI descriptor. The two-argument solver API retains
its original descriptor spelling for callers with explicit model names.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sky130", action="store_true")
    args = parser.parse_args()
    builder = HERE.parents[1] / "zams-osdi/pdk"
    dest = args.output.resolve()
    if dest.suffix != ".osdi" or dest == args.bundle.resolve() / "osdi/bsim4.osdi":
        parser.error("choose a separate .osdi output file")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        if not args.sky130:
            # Change only the public descriptor name in a private build tree.
            builder = shutil.copytree(builder, Path(tmp) / "pdk")
            wrapper = builder / "bsim4_ecl_osdi.c"
            code = wrapper.read_text()
            field = '.name="bsim4_ecl"'
            if code.count(field) != 1:
                raise ValueError("expected one Berkeley BSIM4 descriptor")
            wrapper.write_text(code.replace(field, '.name="bsim4va"'))
        subprocess.run([sys.executable, builder / "prepare_bsim4_ecl.py",
                        args.bundle, dest], check=True)
    print(dest)


if __name__ == "__main__":
    main()
