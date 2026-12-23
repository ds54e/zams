#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Verify the closed source tree before running compilers. Normalize loader metadata."""
import argparse
import hashlib
from pathlib import Path
import re
import struct
import subprocess

PINS = Path(__file__).with_name("osdi-inputs.sha256")
TARGETS = ("linux-x86_64", "linux-aarch64", "windows-x86_64", "aarch64-apple-darwin")


def required(target):
    compiler = "bin/openvaf-r" + (".exe" if target == "windows-x86_64" else "")
    return {"osdi.h", "tarballs/ngspice-47.tar.gz", "LICENSE", "NOTICE", compiler,
            "bsim3v3/bsim3v3.va", "ihp_sg13g2/psp103/psp103.va"}


def inventory(root, target):
    files = {}
    for path in sorted(root.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"symlink in source tree: {path}")
        if path.is_dir():
            continue
        name = path.relative_to(root).as_posix()
        if not path.is_file() or not re.fullmatch(r"[a-zA-Z0-9._/+-]+", name):
            raise ValueError(f"invalid source path: {path}")
        with path.open("rb") as stream:
            digest = hashlib.sha256()
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
            files[name] = digest.hexdigest()
    missing = required(target) - files.keys()
    if missing:
        raise ValueError(f"missing release inputs: {sorted(missing)}")
    return files


def pin_name(name, target):
    if name.startswith(("bin/", "lib/")) and target != "linux-x86_64":
        return f"{target}/{name}"
    return name


def verify(root, target):
    pins = {}
    release_pins = PINS.with_name("osdi-release-inputs.sha256")
    for line in PINS.read_text().splitlines() + release_pins.read_text().splitlines():
        if line.startswith("#"):
            continue
        digest, name = line.split("  ")
        if name in pins or not re.fullmatch("[0-9a-f]{64}", digest):
            raise ValueError(f"invalid or duplicate pin: {name}")
        pins[name] = digest
    files = inventory(root, target)
    for name in pins:
        if name.startswith(target + "/") and name.split("/", 1)[1] not in files:
            raise ValueError(f"missing release inputs: {name}")
        if name.startswith(("bsim3v3/", "ihp_sg13g2/psp103/")) and name not in files:
            raise ValueError(f"missing release inputs: {name}")
    for name, digest in files.items():
        key = pin_name(name, target)
        if pins.get(key) != digest:
            raise ValueError(f"unapproved release input: {key}")


def normalize_pe(data):
    pe, = struct.unpack_from("<I", data, 60)
    if data[pe:pe+6] != b"PE\0\0\x64\x86" or not struct.unpack_from("<H", data, pe+22)[0] & 0x2000:
        raise ValueError("expected x86-64 PE DLL")
    struct.pack_into("<I", data, pe+8, 0)
    count, size = struct.unpack_from("<H12xH", data, pe+6)
    opt = pe+24
    if struct.unpack_from("<H", data, opt)[0] != 0x20b or size < 168:
        raise ValueError("expected PE32+")
    # Export, resource and debug directory timestamps.
    for index in (0, 2, 6):
        rva, length = struct.unpack_from("<II", data, opt+112+8*index)
        if not rva:
            continue
        for i in range(count):
            base, span, start = struct.unpack_from("<III", data, opt+size+40*i+12)
            if base <= rva and rva+length <= base+span:
                if length < 8 or index == 6 and length % 28:
                    raise ValueError("invalid PE directory size")
                for offset in range(0, length, 28 if index == 6 else length):
                    struct.pack_into("<I", data, start+rva-base+offset+4, 0)
                break
        else:
            raise ValueError("invalid PE directory")


def normalize_macho(data):
    magic, cpu, _, kind, count, size = struct.unpack_from("<6I", data)
    if (magic, cpu, kind) != (0xfeedfacf, 0x0100000c, 6):
        raise ValueError("expected arm64 Mach-O dylib")
    pos = 32
    for _ in range(count):
        cmd, length = struct.unpack_from("<II", data, pos)
        if length < 8 or pos + length > min(len(data), 32+size):
            raise ValueError("invalid Mach-O load command")
        if cmd == 0x1b:
            if length != 24:
                raise ValueError("invalid LC_UUID")
            data[pos+8:pos+24] = bytes(16)
        pos += length


def normalize(root, target):
    for filename in ("bsim4_ecl.osdi", "psp103.osdi", "bsim3v3.osdi"):
        path = root / filename
        if target == "windows-x86_64":
            data = bytearray(path.read_bytes())
            normalize_pe(data)
            path.write_bytes(data)
        elif target == "aarch64-apple-darwin":
            data = bytearray(path.read_bytes())
            normalize_macho(data)
            path.write_bytes(data)
            # Changing a load command invalidates the linker ad hoc signature.
            subprocess.run(["codesign", "--force", "--sign", "-", "--timestamp=none",
                            "--identifier", filename, path], check=True)
            subprocess.run(["codesign", "--verify", path], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("verify", "normalize", "review"))
    parser.add_argument("root", type=Path)
    parser.add_argument("target", choices=TARGETS)
    args = parser.parse_args()
    if args.action == "review":
        for name, digest in inventory(args.root, args.target).items():
            print(f"{digest}  {pin_name(name, args.target)}")
    elif args.action == "verify":
        verify(args.root, args.target)
    else:
        normalize(args.root, args.target)
