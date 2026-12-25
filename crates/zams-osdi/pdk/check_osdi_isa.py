#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Verify Linux OSDI instruction sets without loading the models."""
import argparse
import os
from pathlib import Path
import re
import subprocess


# Only these private BSIM4 functions may raise the ISA. In particular, never
# grant an exception to a compiler clone, PLT entry or a similarly named model.
KERNEL = re.compile(
    r"(?:ax_(?:channel|collect|finish|bias|current|junctions|jacobian|interpolate|sky130_exp)"
    r"|zams_det_(?:exp|log))_(avx2|avx512)"
)
ISA = {"avx2": "generic64+avx2", "avx512": "generic64+avx2+avx512f+avx512vl"}
SYMBOL = re.compile(r"[0-9a-f]+ <(.+)>:")
INSTRUCTION = re.compile(r"\s*[0-9a-f]+:\s+(.+)")
OPCODE = re.compile(r"(?:(?:26|2e|36|3e|64|65|67)\s+)*(c4|c5|62)\b")
SVE = re.compile(r"\b[zp][0-9]+\b")


def check_vectors(tier, instructions):
    # Let binutils check the exact operand forms, including mask registers
    # and narrow EVEX encodings. Preserve EVEX even where GAS could select
    # an equivalent VEX instruction. Never link or run the result.
    code = "\n".join(instructions) + "\n"
    result = subprocess.run(["as", "--64", "-march=" + ISA[tier], "-o", os.devnull, "-"],
                            input=code, capture_output=True, text=True, env={**os.environ, "LC_ALL": "C"})
    if result.returncode or result.stderr:
        raise ValueError(f"exceeds {ISA[tier]}: {result.stderr[:500]}")


def check_disassembly(lines, march, dispatch):
    symbol = ""
    seen = False
    entries = set()
    vectors = {tier: [] for tier in ISA}
    for line in lines:
        if line.startswith("Disassembly of section"):
            symbol = ""
        if label := SYMBOL.fullmatch(line.strip()):
            symbol = label[1]
            entries.add(symbol)
            continue
        match = INSTRUCTION.fullmatch(line)
        if not match:
            continue
        seen = True
        body = match[1]
        if march == "armv8-a":
            if SVE.search(body.split("<", 1)[0]):
                raise ValueError(f"SVE in {symbol}: {line}")
            continue
        if "(bad)" in body or ".byte" in body:
            raise ValueError(f"undecoded instruction in {symbol}: {line}")
        prefix = OPCODE.match(body)
        if not prefix:
            continue
        kernel = KERNEL.fullmatch(symbol) if dispatch else None
        if not kernel:
            raise ValueError(f"VEX/EVEX outside dispatched kernels in {symbol}: {line}")
        tier = kernel[1]
        evex = prefix[1] == "62"
        if evex and tier == "avx2":
            raise ValueError(f"EVEX in {symbol}: {line}")
        asm = re.sub(r"^(?:[0-9a-f]{2}\s+)+", "", body).split("#", 1)[0].strip()
        if re.search(r"\bvfn?m(?:add|sub)", asm):
            raise ValueError(f"FMA in {symbol}: {line}")
        if not re.fullmatch(r"(?:\{evex\}\s+)?[vk][a-z0-9_]+[\w\s%{}$(),.*+-]*", asm):
            raise ValueError(f"unexpected vector instruction in {symbol}: {line}")
        if evex and not asm.startswith("{evex}"):
            asm = "{evex} " + asm
        vectors[tier].append(asm)
    if not seen:
        raise ValueError("no disassembly")
    if dispatch:
        for tier, instructions in vectors.items():
            if f"ax_channel_{tier}" not in entries or not instructions or (
                    tier == "avx512" and not any(op.startswith("{evex}") for op in instructions)):
                raise ValueError(f"missing dispatched {tier} kernel")
            check_vectors(tier, instructions)


def check(path, march, *, bsim4=False):
    dump = subprocess.run(["objdump", "-d", "-w", "--", path], capture_output=True,
                          text=True, env={**os.environ, "LC_ALL": "C"})
    if dump.returncode or dump.stderr:
        raise ValueError(dump.stderr.strip() or "objdump failed")
    check_disassembly(dump.stdout.splitlines(), march, bsim4 and march == "x86-64")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--march", choices=("x86-64", "armv8-a"), required=True)
    parser.add_argument("--bsim4", type=Path, help="BSIM4 adapter with runtime AX dispatch on x86-64")
    parser.add_argument("models", nargs="*", type=Path, help="strict baseline models")
    args = parser.parse_args()
    if not args.bsim4 and not args.models:
        parser.error("supply at least one model")
    for path in ([args.bsim4] if args.bsim4 else []) + args.models:
        try:
            check(path, args.march, bsim4=path == args.bsim4)
        except (OSError, ValueError) as error:
            parser.error(f"{path}: {error}")


if __name__ == "__main__":
    main()
