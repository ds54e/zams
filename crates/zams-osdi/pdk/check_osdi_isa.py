#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Check Linux OSDI models or a zams CLI ELF without executing them."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


# Only these private BSIM4 functions may raise the ISA. In particular, never
# grant an exception to a compiler clone, PLT entry or a similarly named model.
KERNEL = re.compile(
    r"(?:ax_(?:channel|collect|finish|bias|current|junctions|jacobian|interpolate|sky130_exp)"
    r"|zams_det_(?:exp|log))_(avx2|avx512)"
)
ISA = {"avx2": "generic64+avx2", "avx512": "generic64+avx2+avx512f+avx512vl"}
# ENDBR64 and NOTRACK are backwards-compatible on CPUs without CET.
V2 = "generic64+sse4.2+cx16+popcnt+ibt"
BASELINES = {"x86-64-v2": V2, "x86-64-v3": V2 + "+avx2+bmi+bmi2+f16c+movbe+lzcnt+xsave"}
SYMBOL = re.compile(r"[0-9a-f]+ <(.+)>:")
INSTRUCTION = re.compile(r"\s*[0-9a-f]+:\s+(.+)")
OPCODE = re.compile(r"(?:(?:26|2e|36|3e|64|65|66|67|f0|f2|f3)\s+)*(c4|c5|62|d5)\b")
# LLVM also emits f3 0f bc (tzcnt) as rep bsf on generic x86-64.
NON_V2 = re.compile(
    r"\b(?:[yz]mm\d+|(?:sha(?:1|256|512)|aes|pclmul|gf2p8)\w*"
    r"|(?:lzcnt|movbe|adcx|adox|rdrand|rdseed)[wlq]?|xsave(?:c|opt|s)(?:64)?)\b"
)
SVE = re.compile(r"\b[zp][0-9]+\b")


def check_instructions(isa, instructions):
    # Let binutils check the exact operand forms, including mask registers
    # and narrow EVEX encodings. Preserve EVEX even where GAS could select
    # an equivalent VEX instruction. Never link or run the result.
    code = "\n".join(instructions) + "\n"
    result = subprocess.run(["as", "--64", "-march=" + isa, "-o", os.devnull, "-"],
                            input=code, capture_output=True, text=True, env={**os.environ, "LC_ALL": "C"})
    if result.returncode or result.stderr:
        raise ValueError(f"exceeds {isa}: {result.stderr[:500]}")


def check_disassembly(lines, march, dispatch):
    if march in BASELINES:
        return check_binary_disassembly(lines, baseline=march, model=True)
    symbol = None
    seen = False
    entries = set()
    vectors = {tier: [] for tier in ISA}
    for raw in lines:
        line = raw.strip()
        if line.startswith("Disassembly of section") or line.endswith(">:"):
            label = SYMBOL.fullmatch(line)
            symbol = label[1] if label else None
            if symbol:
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
            if NON_V2.search(body.split("#", 1)[0].split("<", 1)[0]):
                raise ValueError(f"outside {march} in {symbol}: {line}")
            continue
        if prefix[1] == "d5":
            raise ValueError(f"REX2 in {symbol}: {line}")
        kernel = KERNEL.fullmatch(symbol) if dispatch and symbol else None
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
            check_instructions(ISA[tier], instructions)


def check(path, march, *, bsim4=False):
    dump = subprocess.run(["objdump", "-d", "-w", "--", path], capture_output=True,
                          text=True, env={**os.environ, "LC_ALL": "C"})
    if dump.returncode or dump.stderr:
        raise ValueError(dump.stderr.strip() or "objdump failed")
    check_disassembly(dump.stdout.splitlines(), march, bsim4 and march == "x86-64")


def rust_symbol(path):
    # GNU objdump versions differ in Rust demangling support. Match the raw
    # v0 name for a plain function, allowing only the crate hash to vary.
    parts = path.split("::")
    encoded = "".join(f"{len(part)}{part}" for part in parts)
    return re.compile("_RNv" + "Nt" * (len(parts) - 2) + "Cs[0-9A-Za-z]+_" + encoded)


# The same compile/sha256.rs is included by path in three other modules.
# Thin LTO may fold copies. The Rust runtime also dispatches scalar mul_add
# through two CPU-specific helpers. Neither exception permits packed AVX.
SHA256 = {(None, "sha256msg1"), (None, "sha256msg2"), (None, "sha256rnds2")}
FMA = "compiler_builtins::math::libm_math::arch::x86::fma::"
DISPATCH = {
    rust_symbol("zams::compile::sha256::compress_sha"): SHA256,
    rust_symbol("zams_cli::compile::sha256::compress_sha"): SHA256,
    rust_symbol("zams_osdi::library::sha256::compress_sha"): SHA256,
    rust_symbol("zams_solve::circuit::circuit_fork::sha256::compress_sha"): SHA256,
    rust_symbol("zams_solve::circuit::incremental_cache::sha256::compress_sha"): SHA256,
    rust_symbol(FMA + "fma_with_fma"): {("c4", "vfmadd213sd")},
    rust_symbol(FMA + "fma_with_fma4"): {("c4", "vfmaddsd")},
}
BINARY_INSTRUCTION = re.compile(r"\s*[0-9a-f]+:\s+((?:[0-9a-f]{2}\s+)+)(\S.*)")


def baseline_instruction(encoded, asm, baseline, symbol, line):
    # GAS may choose a narrower encoding when reassembling. Reject EVEX
    # even for 128-bit operands, and never admit a fused multiply-add.
    prefix = OPCODE.match(encoded)
    if prefix and (baseline == "x86-64-v2" or prefix[1] in ("62", "d5")):
        raise ValueError(f"outside {baseline} in {symbol}: {line}")
    if re.search(r"\bvfn?m(?:add|sub)", asm):
        raise ValueError(f"FMA outside {baseline} in {symbol}: {line}")
    # objdump prints absolute branch destinations as bare hexadecimal,
    # and spells out redundant alignment prefixes GAS cannot reassemble.
    if re.fullmatch(r"(?:j[a-z]+|callq?|loop[a-z]*)\s+[0-9a-f]+", asm):
        return "nop"
    if re.match(r"(?:data16 |cs )+nop[wql]?\b", asm):
        return "nop"
    if not re.fullmatch(r"[a-z][a-z0-9_]*[\w\s%$(),.:*+-]*", asm):
        raise ValueError(f"unexpected assembly in {symbol}: {line}")
    return asm


def check_batch(baseline, batch):
    try:
        check_instructions(BASELINES[baseline], (asm for asm, _, _ in batch))
    except ValueError as error:
        # Restore the original address and symbol from GAS's input line.
        match = re.search(r":(\d+): ", str(error))
        if match and 1 <= int(match[1]) <= len(batch):
            _, symbol, line = batch[int(match[1]) - 1]
            raise ValueError(f"outside {baseline} in {symbol}: {line} ({error})") from error
        raise


def check_binary_disassembly(lines, allow_symbols=(), baseline="x86-64-v2", *, model=False):
    symbol = None
    seen = 0
    elf = False
    batch = []
    for raw in lines:
        line = raw.strip()
        if line.endswith("file format elf64-x86-64"):
            elf = True
            symbol = None
            continue
        if line.startswith("Disassembly of section") or line.endswith(">:"):
            label = SYMBOL.fullmatch(line)
            symbol = label[1] if label else None
            continue
        match = BINARY_INSTRUCTION.fullmatch(line)
        if not match:
            if INSTRUCTION.fullmatch(line):
                raise ValueError(f"missing instruction bytes or assembly in {symbol}: {line}")
            continue
        seen += 1
        encoded, asm = match.groups()
        asm = asm.split("#", 1)[0].split("<", 1)[0].strip()
        if not asm or "(bad)" in asm or asm.startswith("."):
            raise ValueError(f"undecoded instruction in {symbol}: {line}")
        # Strict models and v3 binaries have no dispatch exceptions. Ask
        # GAS about scalar extensions as well as VEX (including BMI).
        if model or baseline == "x86-64-v3":
            op = baseline_instruction(encoded, asm, baseline, symbol, line)
            batch.append((op, symbol, line))
            if len(batch) == 16384:
                check_batch(baseline, batch)
                batch.clear()
            continue
        # Inspect the opcode at the instruction boundary, never an immediate
        # or displacement. Check legacy extensions by mnemonic, excluding
        # comments and branch target names.
        prefix = OPCODE.match(encoded)
        if not prefix and not NON_V2.search(asm):
            continue
        if symbol and symbol in allow_symbols:
            continue
        form = (prefix[1] if prefix else None, asm.split()[0])
        if symbol and any(pattern.fullmatch(symbol) and form in permitted for pattern, permitted in DISPATCH.items()):
            continue
        raise ValueError(f"outside x86-64-v2 in {symbol}: {line}")
    if not elf:
        raise ValueError("expected an x86-64 ELF")
    if not seen:
        raise ValueError("no disassembly")
    if batch:
        check_batch(baseline, batch)
    return seen


def check_binary(path, allow_symbols, baseline="x86-64-v2"):
    # A CLI dump can be hundreds of MB. Stream stdout and keep diagnostics
    # separate so an objdump error cannot masquerade as a successful scan.
    with tempfile.TemporaryFile(mode="w+") as errors, subprocess.Popen(
            ["objdump", "-d", "-w", "--", path], stdout=subprocess.PIPE,
            stderr=errors, text=True, env={**os.environ, "LC_ALL": "C"}) as dump:
        count = check_binary_disassembly(dump.stdout, allow_symbols, baseline)
        if dump.wait() or errors.tell():
            errors.seek(0)
            raise ValueError(errors.read(500).strip() or "objdump failed")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--march", choices=("x86-64", "armv8-a"))
    mode.add_argument("--binary", type=Path, help="check the zams CLI ELF for instructions outside the baseline")
    parser.add_argument("--baseline", choices=BASELINES,
                        help="audit the entire x86-64 image, including private kernels")
    parser.add_argument("--allow-symbol", action="append", default=[],
                        help="additional exact objdump symbol allowed in binary mode (repeatable)")
    parser.add_argument("--bsim4", type=Path, help="BSIM4 adapter with runtime AX dispatch on x86-64")
    parser.add_argument("models", nargs="*", type=Path, help="strict baseline models")
    args = parser.parse_args()
    if args.binary:
        if not args.baseline or args.bsim4 or args.models:
            parser.error("--binary requires --baseline and no OSDI models")
        if args.allow_symbol and args.baseline != "x86-64-v2":
            parser.error("--allow-symbol requires --binary with --baseline x86-64-v2")
        try:
            count = check_binary(args.binary, set(args.allow_symbol), args.baseline)
        except (OSError, ValueError) as error:
            parser.error(f"{args.binary}: {error}")
        print(f"PASS {args.binary} ({args.baseline}, {count} instructions)")
        return
    if args.allow_symbol:
        parser.error("--allow-symbol options require --binary")
    if bool(args.baseline) == bool(args.march):
        parser.error("supply exactly one of --march or --baseline")
    if not args.bsim4 and not args.models:
        parser.error("supply at least one model")
    for path in ([args.bsim4] if args.bsim4 else []) + args.models:
        try:
            check(path, args.march or args.baseline, bsim4=path == args.bsim4)
        except (OSError, ValueError) as error:
            parser.error(f"{path}: {error}")


if __name__ == "__main__":
    main()
