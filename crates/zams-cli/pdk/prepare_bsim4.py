# SPDX-License-Identifier: Apache-2.0
"""Build an OSDI for use with zams --osdi. Requires the pinned PDK bundle.

The junction adapter links the installed DSO. The Sky130 variant compiles the
bundle's BSIM4 VA with domains for the foundry coefficients. Both run through
the solver's ordinary OSDI qualification. No ngspice outputs enter either build.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

ARCHIVE = "e36c2a20488d8fe4a9111e04686d192ed603ecc5ee118709148718913e892f35"
SOURCE = "d1dad67afd5bf8a33ab6a1ce0d9683940cc3f7b88a784035cb5f6136c458d487"
HERE = Path(__file__).resolve().parent


def sky130_source(source):
    # At zero the forward quadratic still gives Q=0 and dQ/dV=Cj(0).
    for junction in ("bs", "bd"):
        zero = rf"if \(v{junction}_jct == 0\.0\)(?: begin)?\s+BSIM4q{junction} = 0\.0;\s+(?:end\s+)?else "
        source, count = re.subn(zero, "", source)
        assert count == 1, junction

    # These exponents occur only in the corresponding gate tunnelling law.
    for exponent, switch in (("nigbacc", "igbMod"), ("nigbinv", "igbMod"), ("nigc", "igcMod")):
        check = f"if (BSIM4{exponent} <= 0.0)"
        assert source.count(check) == 1
        source = source.replace(check, f"if (BSIM4{switch} && BSIM4{exponent} <= 0.0)")

    for line in (HERE / "sky130-bsim4-ranges.txt").read_text().splitlines():
        if line.startswith("#"):
            continue
        name, low, high = line.split()
        pattern = rf"(MPRcc\(\s*{name}\s*,[^,]*,[^,]*),[^,]*,[^,]*,"
        source, count = re.subn(pattern, rf"\g<1>,{low},{high},", source)
        assert count == 1, name
    # Apply the effective channel length only to the two flicker-noise terms.
    length = "(Leff - 2*lintnoi) * (Leff - 2*lintnoi)"
    for pattern, replacement in (
        (r"(?m)^([ \t]*)`MPRcc\(\s*ef\s*,",
         r'\1`MPRnb( lintnoi ,0.0 ,"m" ,"Flicker noise effective length offset")' + "\n" + r"\g<0>"),
        (r"(T2\s*=\s*1\.0e10\s*\*\s*here_Abulk\s*\*\s*BSIM4coxe\s*\*\s*)Leff\s*\*\s*Leff", r"\g<1>" + length),
        (r"(T7\s*=\s*1\.0e10\s*\*\s*)Leff\s*\*\s*Leff(?=\s*\*\s*Weff)", r"\g<1>" + length),
    ):
        source, count = re.subn(pattern, replacement, source)
        if count != 1:
            raise ValueError(f"expected one BSIM4 noise match for {pattern}, found {count}")
    return source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sky130", action="store_true")
    args = parser.parse_args()
    root = args.bundle.resolve()
    original = root / "osdi/bsim4.osdi"
    if hashlib.sha256(original.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError(f"BSIM4 archive SHA-256 mismatch: {original}")
    dest = args.output.resolve()
    if dest == original:
        parser.error("select an output path outside the installed model")
    with TemporaryDirectory(dir=dest.parent) as tmp:
        output = Path(tmp) / "bsim4.osdi"
        if args.sky130:
            src = root / "pdk_models/VA-Models/code/bsim4/vacode/bsim4.va"
            raw = src.read_bytes()
            if hashlib.sha256(raw).hexdigest() != SOURCE:
                raise ValueError(f"VA source SHA-256 mismatch in {src}")
            va = Path(tmp) / "bsim4.va"
            va.write_text(sky130_source(raw.decode()))
            subprocess.run([root / "bin/openvaf-r", "--target_cpu", "generic",
                            "-I", src.parent, "-o", output, va], check=True)
        else:
            subprocess.run(["cc", "-Wall", "-Wextra", "-Werror", "-O2", "-shared", "-fPIC",
                            "-I", root, "-DBSIM4_LIBRARY=" + json.dumps(str(original)),
                            HERE / "bsim4_junction.c", "-Wl,--no-as-needed", original,
                            "-ldl", "-o", output], check=True)
        output.replace(dest)
    print(dest)


if __name__ == "__main__":
    main()
