#!/usr/bin/env python3
"""Compare sheet resistances against ngspice-47, including alias order."""

import argparse
import json
import math
from pathlib import Path
import os
import shutil
import struct
import subprocess
import tempfile


WIDTHS = ("", "dw=1u", "narrow=0.5u", "narrow=0.5u dw=1u", "dw=1u narrow=0.5u")
LENGTHS = ("", "dlr=0.75u", "short=0.25u", "short=0.25u dlr=0.75u", "dlr=0.75u short=0.25u")
CASES = [f"{width} {length}".strip() for width in WIDTHS for length in LENGTHS]


def deck(temp):
    lines = ["Sheet geometry", f".temp {temp}"]
    for i, fields in enumerate(CASES):
        lines.extend([
            f".model film{i} r(rsh=100 tc1=0.001 tc2=1u tnom=27 {fields})",
            f"I{i} 0 a{i} 1m",
            f"R{i} a{i} 0 film{i} w=6u l=10u",
        ])
    return "\n".join(lines + [".op", ".end", ""])


def measure(directory, command):
    raw = directory / "bias.raw"
    raw.unlink(missing_ok=True)
    subprocess.run(command, cwd=directory, env={**os.environ, "HOME": str(directory)},
                   check=True, stdout=subprocess.DEVNULL)
    header, data = raw.read_bytes().split(b"Binary:\n", 1)
    names = [s.split()[1] for s in header.decode().split("Variables:\n")[1].splitlines()]
    values = dict(zip(names, struct.unpack(f"={len(names)}d", data)))
    return data, [values[f"v(a{i})"] * 1000 for i in range(len(CASES))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zams", default="zams")
    parser.add_argument("--ngspice", default="ngspice")
    args = parser.parse_args()
    ng, zams = [str(Path(shutil.which(exe) or exe).resolve()) for exe in (args.ngspice, args.zams)]
    if "ngspice-47" not in subprocess.check_output([ng, "-v"], text=True):
        parser.error("ngspice-47 is required")
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        for temp in (-40, 27, 125):
            (directory / "bias.sp").write_text(deck(temp))
            command = [zams, "op", "--netlist", "bias.sp", "--raw-out", "bias.raw"]
            baseline, actual = measure(directory, command + ["--threads", "1"])
            for workers in ("4", "8"):
                parallel, _ = measure(directory, command + ["--threads", workers])
                if baseline != parallel:
                    raise ValueError(f"{workers} workers changed the bias at {temp} C")
            for mode in ("plain", "hsa"):
                (directory / ".spiceinit").write_text("set ngbehavior=hsa\n" if mode == "hsa" else "")
                _, reference = measure(directory, [ng, "-b", "-r", "bias.raw", "bias.sp"])
                for fields, got, want in zip(CASES, actual, reference):
                    error = abs(got / want - 1)
                    if not math.isfinite(error) or error > 1e-9:
                        raise ValueError(f"{mode} {temp} C {fields!r}: {got} vs {want} ohms")
                    results.append(dict(mode=mode, temp_c=temp, fields=fields,
                                        zams_ohm=got, ngspice_ohm=want, relative_error=error))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
